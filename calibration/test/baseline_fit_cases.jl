@isdefined(cs_msg) || include(joinpath(@__DIR__, "baseline_fit_cases_setup.jl"))

# small_open's two regions under :law, a coupon on the foreign stock, labour growing 2%
const CS_DO = load_data(datadir("small_open"))
const CS_MO = build(CS_DO, ModelOptions(public_agents = :regional, baseline_scale = true))
const CS_YN = dynoff(n_periods = 4, nfa_interest = 0.02, nfa_feedback = :none, stock_path = :law,
                     nfa0 = 0.2 .* CS_DO.bhi_r .* [1.0, -1.0], lref = (r, t) -> 1.02^(t - 1),
                     sector_accounts = true)

"A regional stock over the region's nominal product."
cs_ratio(c, r) = readout_ratio(readout(:regional, c; region = r),
                               readout(:regional, :gdp_nominal; region = r))

"Each region's stock `c` over product held at its period-1 ratio, exact, in periods 2:T."
function cs_held(c, mm, dyn)
    res = run_dynamics(deepcopy(mm), dyn)
    R = length(mm.d.regions)
    b = reshape(getproperty(res.regional, c) ./ res.regional.gdp_nominal, R, :)[:, 1]
    return [Target(readout = cs_ratio(c, r), periods = 2:dyn.n_periods, values = b[i])
            for (i, r) in enumerate(mm.d.regions)]
end

const CS_TN = cs_held(:nfa, CS_MO, CS_YN)

@testset "the foreign stock over product held at its ratio by import prices" begin
    ins = [Instrument(driver = :pwm, region = r, across = :common, profile = :free,
                      prior_sd = 10.0) for r in CS_DO.regions]
    f = fit_baseline(cs_spec(ins, CS_TN), CS_MO, CS_YN)
    @test f.status === :converged && f.met
    # measured 3.6e-5 sd
    @test maximum(abs, f.targets.miss_sd) < 1e-4
    # the unfitted ratios drift off: 3.9e4 sd measured at period 4
    y0 = baseline_read(f.design, run_dynamics(deepcopy(CS_MO), baseline_dyn(f.design, CS_YN,
                                                                         zeros(6))), CS_MO, CS_YN)
    @test maximum(abs, (y0 .- f.targets.value) ./ f.targets.sd) > 1e4
    @test cs_rerun(f, CS_MO) == f.targets.fitted
end

const CS_STALL = "the solver stalls after 16 Jacobians, no step gaining at any damping; start \
    elsewhere, or set polish_tol down to 7.5e-9"
const CS_MISSED = cs_quote("exact targets missed: ") *
    join([cs_quote("\"nfa, $r / gdp_nominal, $r, period $t\" by ") * "-?[\\d.e+]+ sd"
          for r in CS_DO.regions for t in 2:4], ", ") *
    cs_quote("; widen the bounds, add an instrument or a segment (breaks, \
        profile = :free), or give the targets an sd; with no bound active they conflict or the \
        fit is local: start elsewhere to tell; " * "the fit kept is the least squares of their \
        misses over hard_sd, which outweigh every other row, so its other parameters are set \
        only to that sum's rounding")

@testset "export demand misses the foreign ratio; the fit stalls" begin
    ins = [Instrument(driver = :export_demand, region = :all, profile = :free, prior_sd = 10.0)]
    f = test_warns(() -> fit_baseline(cs_spec(ins, CS_TN; on_miss = :report), CS_MO, CS_YN),
                   Regex("^fit_baseline falls short: " * cs_quote(CS_STALL) * "\$"),
                   Regex("^fit_baseline falls short: $CS_MISSED\$"))
    # measured: 14 of its steps accepted, 201 runs, 1.6e4 sd off at most
    @test f.status === :stalled && !f.converged && count(f.trace.accepted) >= 1
    @test maximum(abs, f.targets.miss_sd) > 1e4
    m = cs_msg(() -> fit_baseline(cs_spec(ins, CS_TN), CS_MO, CS_YN))
    @test occursin(Regex("^fit_baseline falls short: " * cs_quote(CS_STALL) * "; $CS_MISSED; or \
                          set on_miss = :report to keep the fit\$"), m)
end

@testset "a parameter whose driver factor overflows, refused and not thrown" begin
    ins = [Instrument(driver = :export_demand, region = CS_DO.regions[1])]
    @test cs_msg(() -> fit_baseline(cs_spec(ins, CS_TN[1:1]), CS_MO, CS_YN; start = [710.0])) ==
          "fit_baseline: the run at the start is not usable: parameter \"export_demand #1, \
          RegionA, periods 2-4\" = 710.0 " *
          "takes the log of the export_demand factor on RegionA in period 2 to 710.0, whose \
          factor is not finite; give a start whose run solves every period"
end

@testset "an exact row fixing every column, damped to the solution" begin
    for sd in (1e-8, 1e-3)
        res(p) = ([(p[1]^3 - 1) / sd; p[1] / 10], true, nothing)
        out = _lm([0.05], res, (p, a, c) -> [3p[1]^2 / sd; 0.1;;], (p, r, a) -> (r, a);
                  G = zeros(0, 1), h = Float64[], ctl = (max_iter = 30, tol = 1e-8,
                  lambda0 = FIT_LAMBDA0, lambda_max = FIT_LAMBDA_MAX, central = false, exact = [1]))
        # measured 1.7e-9 and 2.8e-9
        @test abs(out.p[1] - 1) < 1e-8
    end
end

@testset "no driver holds the public debt over product under :deficit" begin
    dy = _with(CS_YN; nfa0 = 0.0, nfa_interest = 0.0, debt_accumulation = :deficit,
               debt0 = 0.3 .* CS_DO.bhi_r, debt_interest = 0.03, debt_feedback = :none)
    step(dy) = begin
        tg = cs_held(:debt, CS_MO, dy)
        ins = [Instrument(driver = :lref, region = r, prior_sd = 10.0) for r in CS_DO.regions]
        ds = baseline_design(cs_spec(ins, tg), CS_MO, dy)
        rd(p) = baseline_read(ds, run_dynamics(deepcopy(CS_MO), baseline_dyn(ds, dy, p)), CS_MO, dy)
        y0 = rd(zeros(2))
        J = reduce(hcat, [(rd([j == k ? 1e-4 : 0.0 for k in 1:2]) .-
                           rd([j == k ? -1e-4 : 0.0 for k in 1:2])) ./ 2e-4 for j in 1:2])
        J \ (ds.targets.value .- y0)
    end
    # the benchmark deficit stocks 14% of product a period: steps of 0.415 and 0.606 measured
    @test minimum(abs, step(dy)) > 0.3
    # stocking deviations only, a step of 0.003 holds it
    @test maximum(abs, step(_with(dy; debt_accumulation = :deviation))) < 0.01
end

# one sector's output cap on small_one_region, its labour productivity the instrument
const CS_D1 = load_data(datadir("small_one_region"))
const CS_S5 = CS_D1.sectors[5]
const CS_CAP = "cap:output[$CS_S5]"
const CS_M1 = build(CS_D1, ModelOptions(cap_sectors = :all, baseline_scale = true))
const CS_O5 = readout(:sectoral, :output; sector = CS_S5)
const CS_I5 = [Instrument(driver = :phil, sector = CS_S5, across = :common, prior_sd = 10.0)]
const CS_H = FIT_STEP_DEFAULT

"Three periods with the sector's cap at c2 in period 2 and c3 in period 3."
cs_caps(c2, c3) = dynoff(n_periods = 3,
                         caps = (s, t) -> s == CS_S5 ? (t == 2 ? c2 : t == 3 ? c3 : Inf) : Inf)

const CS_D5 = baseline_design(cs_spec(CS_I5, [Target(readout = CS_O5, periods = 2:3,
                                                     values = 1.0)]), CS_M1, cs_caps(Inf, Inf))

"The output readouts and the run bounds at p under `dy`."
function cs_out(p, dy)
    res = run_dynamics(deepcopy(CS_M1), baseline_dyn(CS_D5, dy, [p]); bounds = true)
    return baseline_read(CS_D5, res, CS_M1, dy), Set(zip(res.bounds.period, res.bounds.variable))
end

"The period-t cap at which a run at p sits on its switch: slack above it, binding below."
function cs_edge(p, t; other = Inf)
    lo, hi = 0.9, cs_out(p, cs_caps(Inf, Inf))[1][t - 1] + 1e-3
    for _ in 1:60
        m = (lo + hi) / 2
        (t, CS_CAP) in last(cs_out(p, t == 2 ? cs_caps(m, other) : cs_caps(other, m))) ?
            (lo = m) : (hi = m)
    end
    return hi
end

"Exact output targets at the values a run at p under `dy` reads."
cs_otg(p, dy) = [Target(readout = CS_O5, periods = 2:3, values = first(cs_out(p, dy)))]

@testset "a cap switching within the step of the solution, differenced on its side" begin
    ps = 0.01
    dy = cs_caps(cs_edge(ps + 0.3CS_H, 2), Inf)
    f = fit_baseline(cs_spec(CS_I5, cs_otg(ps, cs_caps(Inf, Inf))), CS_M1, dy)
    @test f.status === :converged && f.met
    k = f.kinks
    @test nrow(k) == 1 && (k.period[1], k.variable[1], k.bound[1], k.side[1]) ==
                          (2, CS_CAP, :upper, :one_sided)
    # the jump by hand: the one-sided slopes at the fit's step, 0.0733 measured, to rounding
    h, p = f.columns.step[1], f.p[1]
    y0, yf, yb = (first(cs_out(p + x, dy)) for x in (0.0, h, -h))
    sd = f.design.targets.sd
    sf, sb = (yf .- y0) ./ h, (y0 .- yb) ./ h
    jump = maximum(abs.(sf .- sb) ./ sd) / max(maximum(abs.(sf) ./ sd), maximum(abs.(sb) ./ sd))
    @test abs(k.jump[1] - jump) < 1e-12 && k.jump[1] > 0.05
    # the base side's second-order stencil: 1.4e-5 off the backward slope, 0.12 off the forward
    @test maximum(abs, f.jacobian[:, 1] .- sb) < 3e-5 < 0.1 < maximum(abs, f.jacobian[:, 1] .- sf)
end

@testset "a cap switching within the step of the start, the fit leaving it" begin
    dy = cs_caps(cs_edge(0.3CS_H, 2), Inf)
    tg = cs_otg(-0.01, cs_caps(Inf, Inf))
    # the start's own central columns, read by stopping there
    f1 = test_warns(() -> fit_baseline(cs_spec(CS_I5, tg; max_iter = 1, on_miss = :report),
                                       CS_M1, dy),
                    r"^fit_baseline falls short: the solver stops :max_iter after 1 of",
                    r"^fit_baseline falls short: exact targets missed: ")
    @test f1.p == [0.0] && f1.columns.side == [:one_sided]
    @test Tuple(f1.kinks[1, [:period, :variable, :bound]]) == (2, CS_CAP, :upper)
    f = fit_baseline(cs_spec(CS_I5, tg), CS_M1, dy)
    @test f.status === :converged && f.met && nrow(f.kinks) == 0 && f.columns.side == [:central]
end

const CS_BOTH = "parameter \"phil #1, periods 2-3\": a run bound switches on both sides of every \
    step tried, down to $(round(CS_H / 2^STEP_HALVINGS; sigdigits = 3)): $CS_CAP in period 2 \
    at its upper, " *
    "$CS_CAP in period 3 at its upper at the solution; fit with that bound away, " *
    "or set polish_tol down to 7.4e-9"

@testset "caps switching on both sides within the smallest step: the shortfall" begin
    ps, del = 0.01, CS_H / 1000
    c2 = cs_edge(ps + del, 2)
    dy = cs_caps(c2, cs_edge(ps - del, 3; other = c2))
    sp = cs_spec(CS_I5, cs_otg(ps, dy); on_miss = :report)
    f = test_warns(() -> fit_baseline(sp, CS_M1, dy),
                   Regex("^fit_baseline falls short: " * cs_quote(CS_BOTH) * "\$"))
    # each side's switch: period 2's cap binding forward, period 3's leaving it backward
    @test f.met && f.columns.status == [:kinked] && f.kinks.side == [:forward, :forward]
    @test only(f.columns.switched) == [(2, CS_CAP, :upper), (3, CS_CAP, :upper)]
    @test cs_msg(() -> fit_baseline(cs_spec(CS_I5, sp.targets), CS_M1, dy)) ==
          "fit_baseline falls short: $CS_BOTH; or set on_miss = :report to keep the fit"
end

# the unemployment floor on the same table, wint the instrument
const CS_MU = build(CS_D1, ModelOptions(ur_floor = 0.045, baseline_scale = true))
const CS_UR = "UR[$(only(CS_D1.regions))]"
const CS_IW = [Instrument(driver = :wint, region = only(CS_D1.regions), across = :common,
                          prior_sd = 10.0)]
# period 2's product is flat while the floor binds
const CS_G3 = [Target(readout = readout(:regional, :gdp; region = only(CS_D1.regions)),
                      periods = [3], values = 1.0)]
cs_udy(e) = dynoff(n_periods = 3, epsilon = (g, t) -> t == 2 ? e : 0.0)
const CS_DU = baseline_design(cs_spec(CS_IW, CS_G3; frame = :fitted), CS_MU, cs_udy(0.0))

"Period 3's product and the run bounds at p under `dy`."
function cs_uout(p, dy)
    res = run_dynamics(deepcopy(CS_MU), baseline_dyn(CS_DU, dy, [p]); bounds = true)
    return baseline_read(CS_DU, res, CS_MU, dy), Set(zip(res.bounds.period, res.bounds.variable))
end

"The period-2 epsilon at which a run at p sits on the floor's switch."
function cs_uedge(p)
    lo, hi = -0.3, 0.0
    for _ in 1:60
        m = (lo + hi) / 2
        (2, CS_UR) in last(cs_uout(p, cs_udy(m))) ? (lo = m) : (hi = m)
    end
    return lo
end

@testset "an unemployment floor switching within the step of the solution" begin
    ps = 0.01
    dy = cs_udy(cs_uedge(ps + 0.3CS_H))
    tg = [Target(readout = CS_G3[1].readout, periods = [3], values = first(cs_uout(ps, dy)))]
    f = fit_baseline(cs_spec(CS_IW, tg; frame = :fitted), CS_MU, dy)
    # measured: p off by 1.6e-15 in 22 runs
    @test f.status === :converged && f.met && abs(f.p[1] - ps) < 1e-9
    k = f.kinks
    @test f.columns.side == [:one_sided] && nrow(k) == 1 &&
          (k.period[1], k.variable[1], k.bound[1], k.side[1]) == (2, CS_UR, :lower, :one_sided)
    h, p = f.columns.step[1], f.p[1]
    y0, yf, yb = (first(cs_uout(p + x, dy)) for x in (0.0, h, -h))
    sf, sb = (yf .- y0) ./ h, (y0 .- yb) ./ h
    sd = f.design.targets.sd
    jump = maximum(abs.(sf .- sb) ./ sd) / max(maximum(abs.(sf) ./ sd), maximum(abs.(sb) ./ sd))
    # measured 6.9e-3, above noise_tol: a kink
    @test abs(k.jump[1] - jump) < 1e-12 && k.jump[1] > f.design.spec.noise_tol
    # measured 2.7e-5 off the backward slope, 7.0e-3 off the forward
    J = f.jacobian[1, 1]
    @test abs(J - sb[1]) / abs(sb[1]) < 1e-4 < 1e-3 < abs(J - sf[1]) / abs(sf[1])
end

# partial reallocation with hire faster than fire on example_small's sector labour varieties
const CS_DS = load_data(datadir("example_small"))
const CS_A = CS_DS.regions[1]
const CS_MC = build(CS_DS, ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5,
                                        baseline_scale = true))
const CS_YS = dynoff(n_periods = 4, labour_reallocation = :partial, hire_speed = 0.3,
                     fire_speed = 0.5)
const CS_IC = [Instrument(driver = :phil, region = CS_A, across = :common, prior_sd = 10.0)]
const CS_GA = readout(:regional, :gdp; region = CS_A)
# measured: every gap switches in periods 2 and 3 at the start's step, sorted
const CS_GAPS = [(t, "sign:labour_gap[$s]", :lower) for t in 2:3 for s in sort(CS_DS.sectors)]

@testset "every gap on its kink at a stationary baseline, crossed by product" begin
    tg = cs_targets(CS_IC, [CS_GA], [0.01], CS_MC, CS_YS)
    # the stationary run's gaps are exactly zero, so no sign row is on
    r0 = run_dynamics(deepcopy(CS_MC), CS_YS; bounds = true)
    @test !any(startswith("sign:labour_gap"), r0.bounds.variable)
    f = fit_baseline(cs_spec(CS_IC, tg), CS_MC, CS_YS)
    # measured: p off by 6.1e-12, no kink at the solution
    @test f.converged && f.met && abs(f.p[1] - 0.01) < 1e-10 && nrow(f.kinks) == 0
    sc = f.start_columns
    @test sc.status == [:ok] && only(sc.switched) === nothing && only(sc.crossed) == CS_GAPS
    # the sides agree within noise_tol: jump 3.3e-5 of the slope at the step 1e-5
    @test sc.jump[1] < 1e-4 < f.design.spec.noise_tol
    h, ds = sc.step[1], f.design
    y0, yf, yb = (cs_read(ds, CS_MC, CS_YS, [x]) for x in (0.0, h, -h))
    @test sc.slope_forward[1] == (yf .- y0) ./ h
    # the backward run the jump is read from; as built a crossed column stores nothing
    @test sc.slope_backward[1] == (y0 .- yb) ./ h
end

@testset "a sector's output bends at the gaps under unequal speeds, not equal ones" begin
    ro = readout(:sectoral, :output; sector = CS_DS.sectors[1])
    cols = map(((0.3, 0.5), (0.4, 0.4))) do (hs, fs)
        dy = _with(CS_YS; hire_speed = hs, fire_speed = fs)
        tg = cs_targets(CS_IC, [ro], [0.01], CS_MC, dy)
        cs_start(baseline_design(cs_spec(CS_IC, tg), CS_MC, dy), CS_MC, dy)[2]
    end
    # measured jump 2.5e-3 of the slope, above noise_tol 1e-3: a kink
    @test cols[1].status == [:kinked] && 2e-3 < cols[1].jump[1] < 5e-3 &&
          length(only(cols[1].switched)) == length(CS_GAPS)
    # hire and fire at one speed: no flag moves with the step
    @test cols[2].status == [:ok] && isnan(cols[2].jump[1]) && only(cols[2].switched) === nothing
end

@testset "every gap switching at once on one surface: a kink certified past three bounds" begin
    ro = readout(:sectoral, :output; sector = CS_DS.sectors[10])
    dy = _with(CS_YS; hire_speed = 0.05, fire_speed = 1.0)
    ins = [Instrument(driver = :phil, region = CS_A, across = :common, prior_sd = 0.05,
                      prior = 0.01)]
    ds = baseline_design(cs_spec(ins, [Target(readout = ro, periods = 2:4, values = 1.0,
                                              sd = 1.0)]), CS_MC, dy)
    h = 1e-4
    y0, yf, yb = (cs_read(ds, CS_MC, dy, [x]) for x in (0.0, h, -h))
    sf, sb = (yf .- y0) ./ h, (y0 .- yb) ./ h
    sd, g = 1e-3 .* abs.(y0), sqrt.(abs.(sf .* sb)) .* sign.(sf)
    # targets off the stationary run along the slopes, weighed against the prior's pull
    r, J = _bf_prior(ds, [0.0])
    c = -sum(r .* J[:, 1]) / (0.9 * sum(g .* sb ./ sd .^ 2) + 0.1 * sum(g .* sf ./ sd .^ 2))
    f = fit_baseline(cs_spec(ins, [Target(readout = ro, periods = 2:4, values = y0 .- c .* g,
                                          sd = sd)]), CS_MC, dy)
    k = f.kink
    # measured 9 Jacobians, 117 runs, p 6.3e-15: on the stationary run every gap is zero
    @test f.converged && isempty(f.shortfalls) && abs(f.p[1]) < 1e-12
    @test f.iterations <= 10 && f.evaluations <= 130
    # one bound's pieces from its slack, the other 35 on its surface or held on both pieces
    @test k.placed === :slack && k.bound in CS_GAPS && length(k.coincident) == 35
    @test Set([k.bound; k.coincident]) == Set(CS_GAPS) && nrow(f.kinks) == 36
end

@testset "on a growing baseline no gap sits on its kink" begin
    dy = _with(CS_YS; phil = (s, t) -> 1 + 0.01 * (findfirst(==(s), CS_DS.sectors) % 4) * (t - 1))
    r0 = run_dynamics(deepcopy(CS_MC), dy; bounds = true)
    # measured: 10 sectors' gaps negative in periods 2 and 3
    @test count(startswith("sign:labour_gap"), r0.bounds.variable) == 20
    tg = cs_targets(CS_IC, [CS_GA], [0.01], CS_MC, dy)
    for om in (:refuse, :report)
        f = fit_baseline(cs_spec(CS_IC, tg; on_miss = om), CS_MC, dy)
        @test f.converged && f.met && isempty(f.shortfalls) && nrow(f.kinks) == 0
        # measured 2.0e-13
        @test abs(f.p[1] - 0.01) < 1e-11
    end
end

@testset "a target no instrument moves, refused at the start by name" begin
    T = 3
    gw = readout(:regional, :gdp; region = :all)
    dy = dynoff(n_periods = T, caps = (s, t) -> s == CS_S5 && t >= 2 ? 0.9 : Inf)
    ins = [Instrument(driver = :phil, sector = CS_S5, across = :common)]
    pre = ": no instrument moves it, its slope on every parameter is zero within its noise; \
        instruments tried: \"phil #1\"; drop it, or instrument what moves it"
    # output at a binding cap, unframed: the scale index would move the cap with the sector
    tg = [cs_targets(ins, [gw], [0.01], CS_M1, dy; frame = :none);
          Target(readout = CS_O5, periods = 2:T, values = 0.9)]
    @test cs_msg(() -> fit_baseline(cs_spec(ins, tg; frame = :none), CS_M1, dy)) ==
          "target row \"output, $CS_S5, period 2\"$pre"
    flat = readout(res -> fill(2.5, nrow(res.agg)), "flat")
    tg = [tg[1]; Target(readout = flat, periods = 2:T, values = 2.5)]
    @test cs_msg(() -> fit_baseline(cs_spec(ins, tg; frame = :none), CS_M1, dy)) ==
          "target row \"flat, period 2\"$pre"
    # a target before every instrument's window: fixed for this design, not for the build
    iw = [Instrument(driver = :phil, sector = CS_S5, across = :common, periods = 3:4)]
    tw = [Target(readout = gw, periods = 2:4, values = 1.0)]
    @test cs_msg(() -> fit_baseline(cs_spec(iw, tw), CS_M1, dynoff(n_periods = 4))) ==
          "target row \"gdp, all regions, period 2\"$pre"
end

const CS_STOPS =
    r"^fit_baseline: the run at the start is not usable: period 2 ends [A-Z_]+; give a start whose run solves every period$"

@testset "a readout the start's run leaves undefined, refused by name" begin
    mw = build(CS_DS, ModelOptions(welfare = :saving, baseline_scale = true))
    # epsilon at -1 drives RegionA's saving below zero in period 2
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> r == CS_A && t == 2 ? -1.0 : 0.0)
    tg = [Target(readout = readout(:regional, :ev; region = CS_A), periods = 2:3, values = 1.0)]
    @test cs_msg(() -> fit_baseline(cs_spec(CS_IC, tg), mw, dy)) == "fit_baseline: the run at the \
        start is not usable: target row \"ev, $CS_A, period 2\" reads NaN; drop that target, or \
        read what the run defines there"
    # a target in period 3 of a start whose run stops in period 2
    m1 = build(CS_D1, ModelOptions(baseline_scale = true))
    ins = [Instrument(driver = :pwm, region = :all, across = :common)]
    tg = [Target(readout = readout(:regional, :gdp; region = :all), periods = [3], values = 1.0)]
    m = cs_msg(() -> fit_baseline(cs_spec(ins, tg), m1, dynoff(n_periods = 3,
                                  solve_continuation = :none); start = [log(1.2)]))
    @test occursin(CS_STOPS, m)
end

# loops combined, each at the fit's tolerance; several instruments at once
const CS_E = sum(CS_DS.co2)
const CS_LOOPS = [
    ("the ETS secant inside a balanced payroll budget",
     build(CS_DS, ModelOptions(baseline_scale = true, carbon = :ets, fiscal = :balanced,
                               fiscal_instrument = :payroll, payroll_tax = 0.2)),
     dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 0.97CS_E : 2CS_E, ets_rtol = ETS_RTOL_FIT,
            current_rtol = CURRENT_RTOL_FIT), CS_DS, [0.012, 0.006]),
    ("current-price budgets with a debt steer", CS_MO,
     DynOptions(n_periods = 4, debt_feedback = :path, debt0 = 1e-3 .* _agent_purchases(CS_MO),
                indexation = :current, current_rtol = CURRENT_RTOL_FIT), CS_DO, [0.012, -0.007])]

@testset "the start's noise check on $nm" for (nm, mm, dy, d, p) in CS_LOOPS
    A, B = d.regions[1], d.regions[2]
    ins = [Instrument(driver = :phil, region = A, across = :common, prior_sd = 10.0),
           Instrument(driver = :phik, region = B, across = :common, prior_sd = 10.0)]
    ros = [readout(:regional, :gdp; region = r) for r in (A, B)]
    tg = cs_targets(ins, ros, p, mm, dy)
    sp = cs_spec(ins, tg)
    _, cols, _ = cs_start(baseline_design(sp, mm, dy), mm, dy)
    # measured: 5.1e-10 and 2.4e-9 (ETS in the budget), 2.0e-9 and 1.4e-8 (steer)
    @test cols.status == [:ok, :ok] && maximum(cols.noise) < 3e-8
    f = fit_baseline(sp, mm, dy; start = p .+ 0.002)
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured: 2.1e-13 and 3.1e-13
    @test maximum(abs, f.p .- p) < 1e-11
end
