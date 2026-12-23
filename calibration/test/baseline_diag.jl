@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# a fit's diagnostics on example_small over four periods: identification, refits, contributions
const BD_D = load_data(datadir("example_small"))
const BD_R = BD_D.regions
const BD_MM = build(BD_D, ModelOptions(skills = true, baseline_scale = true))
const BD_DYN = dynoff(n_periods = 4)
const BD_G = [readout(:regional, :gdp; region = r) for r in BD_R]

"The refusal message of f, or nothing."
bd_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"Exact targets on readouts `ros` over periods 2:4, valued as a run of the design at p reads them."
function bd_targets(ins, ros, p; mm = BD_MM, dyn = BD_DYN, kw...)
    tg = [Target(readout = ro, periods = 2:4, values = 1.0) for ro in ros]
    ds = baseline_design(BaselineSpec(; instruments = ins, targets = tg, kw...), mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p)), mm, dyn)
    return [Target(readout = ro, periods = 2:4, values = y[3 * (i - 1) .+ (1:3)])
            for (i, ro) in enumerate(ros)]
end

"`s` whole, as a regex matching it literally."
bd_whole(s) = Regex("^" * replace(s, r"[\\^$.|?*+()\[\]{}]" => s"\\\0") * "\$")

"The readouts of a design at p, targets then watches, from a run of its own."
function bd_at(ds, p; mm = BD_MM, dyn = BD_DYN)
    res = run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p))
    return [baseline_read(ds, res, mm, dyn); _bl_watch_read(ds, res, mm)]
end

@testset "the response table: sign changes beyond noise, columns that move nothing" begin
    tg = DataFrame(name = ["a", "b"], sd = [1.0, 2.0])
    ds = (; names = ["x", "y", "z"], targets = tg)
    J0 = [1.0 -2.0 1e-9; 3.0 1.0 0.0]
    J1 = [-1.0 -2.0 -1e-9; 3.0 -0.5 0.0]
    N0 = fill(1e-6, 2, 3)
    N1 = copy(N0)
    df = _bd_response(ds, J0, J1, N0, N1, [1.0, 2.0, 3.0], [1.0, 4.0, 3.0])
    @test df.sign_change == [true, false, false, true, false, false]
    @test df.responds == [true, true, true, true, false, false]
    @test df.at_solution_sd ≈ [-1.0, 1.5, -8.0, -1.0, -3e-9, 0.0] && df.at_start_sd[3] == -4.0
    # within the noise of either end a sign is not told
    N1[2, 2] = 0.5
    @test !any(_bd_response(ds, J0, J1, N0, N1, ones(3), ones(3)).sign_change[3:4])
    # the bound holding a column is told only where it moves nothing
    @test _bd_response(ds, J0, J1, N0, N1, ones(3), ones(3), ["u", "v", "w"]).held_by ==
          ["", "", "", "", "w", "w"]
    # inert: resolved and within noise; a failed column's zero slopes are not inertness
    @test _bd_inert(DataFrame(status = [:ok, :ok, :zero]), J1, N1) == [false, false, true] &&
          _bd_inert(DataFrame(status = [:ok, :ok, :failed]), J1, N1) == [false, false, false]
end

@testset "the run bounds on a column's keys and periods" begin
    R = [0.0 0.0; 1.0 0.0; 2.0 0.0; 2.0 1.0]
    ds = (; pcols = [1:2], rows = [([1, 2], R)],
          blocks = [(; across = :each, n = 2, keys = [("RA",), ("RB",)], gof = [1, 2])])
    rb = DataFrame(period = [2, 3, 4, 3, 4], variable = ["UR[RA]", "UR[RA]", "UR[RA]",
                                                         "URS[(RB, s1)]", "URS[(RB, s1)]"],
                   bound = [:lower, :lower, :lower, :upper, :upper])
    @test _bd_held(ds, rb, 1) == "UR[RA] at its lower bound in periods 2-3"
    @test _bd_held(ds, rb, 2) == "URS[(RB, s1)] at its upper bound in period 4"
    @test _bd_held(ds, rb[1:4, :], 2) == ""
end

const BD_W = [Watch(readout(:regional, :consumption; region = BD_R[1]))]
const BD_IP = [Instrument(driver = :phil, region = r, across = :common, profile = :piecewise,
                          breaks = [3], prior_sd = 0.02) for r in BD_R]
const BD_PT = [0.004 * sin(k) for k in 1:9]

@testset "an identified design: every combination set by its targets, no shift refit" begin
    tg = bd_targets(BD_IP, BD_G, BD_PT[1:6])
    f = fit_baseline(BaselineSpec(instruments = BD_IP, targets = tg, watch = BD_W,
                                  sensitivity = :both), BD_MM, BD_DYN)
    @test f.status === :converged && f.met
    id = f.identification
    # measured: posterior over prior sd 4e-5 at most, a share of 1 to 2e-9
    @test maximum(id.parameters.posterior_over_prior) < 1e-4
    @test minimum(id.parameters.share) > 1 - 1e-8
    @test nrow(id.combinations) == 6 && minimum(id.combinations.share) > 1 - 1e-8
    @test id.singular_values == sort(id.combinations.singular_value; rev = true)
    sh = f.sensitivity.shift
    @test !any(sh.combinations.refit) && nrow(sh.refits) == 0
    @test all(isnan, sh.combinations.minus) && sh.combinations.first_order_range ==
          2 .* (1 .- sh.combinations.share)
    @test all(isnan, sh.parameters.low) && sh.parameters.first_high .- sh.parameters.fitted ==
          sh.parameters.fitted .- sh.parameters.first_low
    sc = f.sensitivity.scale
    @test all(sc.refits.usable) && sc.refits.factor == [0.1, 10.0]
    # measured 3.5e-8 of a prior sd between the tight and loose refits
    @test maximum(sc.parameters.spread) / 0.02 < 1e-7
    # the watch read on runs of its own, start and solution
    @test f.watch.name == ["consumption, $(BD_R[1]), period $t" for t in 2:4]
    @test f.watch.start == bd_at(f.design, f.design.p0)[10:12]
    @test f.watch.fitted == bd_at(f.design, f.p)[10:12]
    @test all(f.response.responds) && !any(f.response.sign_change)
    ct = f.contributions
    @test isempty(ct.notes) && ct.totals.name == [f.targets.name; f.watch.name]
    y0 = bd_at(f.design, zeros(6))
    @test ct.totals.total == bd_at(f.design, f.p) .- y0
    for (b, g) in enumerate(f.design.pcols)
        q = zeros(6)
        q[g] = f.p[g]
        a = ct.instruments[ct.instruments.instrument .== f.design.blocks[b].label, :]
        @test a.alone == bd_at(f.design, q) .- y0
    end
    alone = [sum(ct.instruments.alone[ct.instruments.name .== n]) for n in ct.totals.name]
    @test alone .+ ct.totals.interaction == ct.totals.total
    r = fit_report(f)
    @test r.kink === nothing && r.kink_normal === nothing
    # its levels fall within the value's rounding: no re-entry, no note
    @test !f.reentered && f.reentry === nothing &&
          !any(startswith("the noise at the solution fell"), r.notes)
    # measured drifts 2e-6 to 0.0165, RegionA's nfa_gdp the largest: none past the default
    @test nrow(r.flagged) == 0 && maximum(r.ratios.max_change) < f.design.spec.ratio_drift
    sp = BaselineSpec(; (n => (n === :ratio_drift ? 0.01 : getfield(f.design.spec, n))
                         for n in fieldnames(BaselineSpec))...)
    g = BaselineFit((n === :design ? _bd_with(f.design; spec = sp) : getfield(f, n)
                     for n in fieldnames(BaselineFit))...)
    @test fit_report(g).flagged[:, [:region, :measure]] ==
          DataFrame(region = BD_R[1], measure = :nfa_gdp)
    s = sprint(show, MIME"text/plain"(), f)
    @test occursin("\n  shift: no combination below share $WEAK_SHARE, no refit", s)
    @test count("\n  identified to share ", s) == 3
end

@testset "a collinear design: three free combinations, each refit both ways" begin
    ins = [BD_IP; [Instrument(driver = :lref, region = r, prior_sd = 0.02) for r in BD_R]]
    f = fit_baseline(BaselineSpec(instruments = ins, targets = bd_targets(ins, BD_G, BD_PT)),
                     BD_MM, BD_DYN)
    @test f.status === :converged && f.met
    id = f.identification
    cm = id.combinations
    # measured 8.3e-13 to 3.0e-10: a phil path and the region's lref offset to the targets
    @test maximum(cm.share[1:3]) < 1e-9 && minimum(cm.share[4:9]) > WEAK_SHARE
    # each parameter in one free combination of three equal loadings
    @test maximum(abs, id.parameters.share .- 2 / 3) < 1e-6
    @test maximum(abs, id.parameters.posterior_over_prior .- 1 / sqrt(3)) < 1e-6
    sh = f.sensitivity.shift
    c3 = sh.combinations[1:3, :]
    @test sh.combinations.refit == (1:9 .<= 3) && f.sensitivity.scale === nothing
    @test nrow(sh.refits) == 6 && all(sh.refits.usable) && all(==(1.0), sh.refits.shift)
    @test c3.shift_minus == c3.shift_plus == ones(3) && !any(c3.bound_limited)
    # a shift of one prior sd moves the combination by 1 - share: measured and first order agree
    @test maximum(abs, c3.range .- c3.first_order_range) < 1e-6
    @test all(c3.minus .< c3.fitted .< c3.plus)
    # the truth of each free combination, in prior sds, lies inside its range
    for r in eachrow(c3)
        v = cm.loadings[r.combination] ./ norm(cm.loadings[r.combination])
        @test r.minus <= dot(v, (BD_PT .- f.design.p0) ./ 0.02) <= r.plus
    end
    s = sprint(show, MIME"text/plain"(), f)
    lt = r"\n  shift: combination 1 from \S+ to \S+ prior sd, first order 2\.0, "
    @test occursin(Regex(lt.pattern * "linear at 1\\.0 and linear at 1\\.0 sd\n"), s)
end

@testset "one parameter set partly by its prior: the share against its closed form, by metric" begin
    B, sk = BD_R[2], BD_D.skills[1]
    ls = readout(:skill, :labour_scale; region = B, skill = sk)
    ins = [Instrument(driver = :lref, region = B, across = :common, prior_sd = 0.005)]
    tg = [Target(readout = ls, periods = 2:4, values = exp.(0.02 .* (1:3)), sd = 0.01)]
    for metric in (:log, :level)
        sp = BaselineSpec(; instruments = ins, targets = tg, metric, sensitivity = :scale)
        f = fit_baseline(sp, BD_MM, BD_DYN)
        p, k = f.p[1], 1:3
        # labour scale exp(k p) in period k + 1 against its sd; the prior on p, or on its steps
        a = sum(abs2, k .* exp.(k .* p) ./ 0.01)
        b = metric === :log ? 1 / 0.005^2 :
            sum(abs2, (k .* exp.(k .* p) .- (k .- 1) .* exp.((k .- 1) .* p)) ./ 0.005)
        # measured 3.9e-11 under :log, 5.7e-11 under :level
        @test abs(f.identification.combinations.share[1] - a / (a + b)) < 1e-10
        @test abs(f.identification.parameters.posterior_over_prior[1] - sqrt(b / (a + b))) < 1e-10
        sc = f.sensitivity.scale
        # at an intermediate share the balance moves the fit: measured 3.9 prior sds of spread
        @test all(sc.refits.usable) && sc.parameters.spread[1] > 3 * 0.005
        @test f.sensitivity.shift === nothing
    end
end

const BD_B, BD_SK = BD_R[2], BD_D.skills[1]
"The log labour scale of the first skill in the second region: linear in its lref trend."
bd_lin(res) = (s = res.skill; log.(s.labour_scale[(s.region .== BD_B) .& (s.skill .== BD_SK)]))
const BD_LS = readout(:skill, :labour_scale; region = BD_B, skill = BD_SK)
const BD_LT = [Target(readout = readout(bd_lin, "log scale"), periods = 2:4,
                      values = 0.02 .* (1:3), sd = 0.05)]
bd_lref(; kw...) = [Instrument(; driver = :lref, region = BD_B, across = :common, prior_sd = 0.005,
                               kw...)]

@testset "a linear design: one run confirms the first-order point; a bound limits it" begin
    f = fit_baseline(BaselineSpec(instruments = bd_lref(), targets = BD_LT), BD_MM, BD_DYN)
    sh = f.sensitivity.shift
    c = sh.combinations
    # measured share 0.1228: the targets carry little against the prior
    @test nrow(c) == 1 && 0.1 < c.share[1] < WEAK_SHARE && c.refit[1]
    # measured -8.5e-13
    @test abs(c.range[1] - c.first_order_range[1]) < 1e-11
    @test abs(sh.parameters.high[1] - sh.parameters.first_high[1]) < 1e-13
    @test abs(sh.parameters.low[1] - sh.parameters.first_low[1]) < 1e-13
    # tier (b): one run a side, the solver's ratio of actual to predicted change at 1, no refit
    rf = sh.refits
    @test rf.sign == [-1, 1] && rf.stage == [:run, :run] && all(rf.usable) && rf.runs == [1, 1]
    @test maximum(abs, rf.rho .- 1) < 1e-6 && c.tier_minus == c.tier_plus == [:linear]
    # no column's runs cross a run bound: no pieces
    cx = _bf_context(f.design, BD_MM, BD_DYN)
    e, _ = _bf_eval(cx, f.p, nothing)
    jh = _bf_jac(cx, _bf_cells(f.design, BD_MM), f.p, e, nothing, true, false)
    @test _bf_pieces(cx, jh, f.p, (; ev = e), f.noise.used ./ f.targets.sd) === nothing
    # an upper bound under the plus refit's mean: the refit runs under it, marked
    g = fit_baseline(BaselineSpec(instruments = bd_lref(upper = 0.005), targets = BD_LT), BD_MM,
                     BD_DYN)
    c = g.sensitivity.shift.combinations
    # measured 1.386 against 1.754 at first order
    @test c.bound_limited[1] && c.range[1] < c.first_order_range[1] - 0.3
    @test "combination 1: a shifted prior mean meets a bound or row, so its range is \
        bound-limited" in fit_report(g).notes
    fo = _bd_n(c.first_order_range[1])
    s = sprint(show, MIME"text/plain"(), g)
    @test occursin("first order $fo, $(c.tier_minus[1]) at $(c.shift_minus[1]) and \
        $(c.tier_plus[1]) at $(c.shift_plus[1]) sd, bound-limited\n", s)
end

@testset "a curved design: halved to a linear shift by default, refitted under :refit" begin
    # the labour scale exp(k p) against a target sd of 6 and a prior sd of 1: share 0.286
    tg = [Target(readout = BD_LS, periods = 2:4, values = exp.(0.02 .* (1:3)), sd = 6.0)]
    ins = [Instrument(driver = :lref, region = BD_B, across = :common, prior_sd = 1.0)]
    f = fit_baseline(BaselineSpec(instruments = ins, targets = tg), BD_MM, BD_DYN)
    c, rf = f.sensitivity.shift.combinations, f.sensitivity.shift.refits
    # measured: the plus run at 1 sd changes the objective by -1.41 of GN's, at 0.5 sd by 0.507
    @test rf.stage == fill(:run, 3) && rf.usable == [true, false, true] && rf.runs == ones(Int, 3)
    # 21 runs before a central Jacobian took the runs of a forward one at its point
    @test c.tier_plus == [:linear] && c.shift_plus == [0.5] && f.evaluations == 20
    # under :refit the plus side refits from its first-order point under the spec's limits
    g = fit_baseline(BaselineSpec(instruments = ins, targets = tg, shift_refit = :refit), BD_MM,
                     BD_DYN)
    c, rf = g.sensitivity.shift.combinations, g.sensitivity.shift.refits
    r = only(eachrow(rf[rf.stage .=== :refit, :]))
    # measured: 20 Jacobians, 54 runs; plus at 0.368 prior sd against 0.720 at first order
    @test r.status === :converged && r.usable && r.iterations <= g.design.spec.max_iter
    @test c.tier_plus == [:refit] && c.shift_plus == [1.0] && abs(c.plus[1] - 0.368) < 1e-3
    @test c.fitted[1] + (1 - c.share[1]) - c.plus[1] > 0.35
    # a max_iter below the refit's need stops it there; the shift halves to a linear one
    h = fit_baseline(BaselineSpec(instruments = ins, targets = tg, shift_refit = :refit,
                                  max_iter = 10), BD_MM, BD_DYN)
    c, rf = h.sensitivity.shift.combinations, h.sensitivity.shift.refits
    @test rf.status[rf.stage .=== :refit] == [:max_iter] && c.tier_plus == [:linear]
    @test c.shift_plus == [0.5]
end

@testset "a parameter on its bound is left out of the identification" begin
    ins = [Instrument(driver = :phil, region = BD_R[1], across = :common, prior_sd = 10.0,
                      upper = 0.005),
           Instrument(driver = :lref, region = BD_R[2], profile = :piecewise, breaks = [3],
                      prior_sd = 10.0)]
    tg = bd_targets(ins, BD_G[1:2], [0.012, -0.007, 0.004])
    sp = BaselineSpec(instruments = ins, targets = tg, on_miss = :report, uncertainty = :none)
    f = test_warns(() -> fit_baseline(sp, BD_MM, BD_DYN),
                   r"^fit_baseline falls short: exact targets missed: .+, with \"phil #1, periods 2-4\" on a bound; ")
    @test f.parameters.on_bound == [:upper, :none, :none] && f.sensitivity === nothing
    id = f.identification
    @test id.parameters.free == [false, true, true] && isnan(id.parameters.share[1])
    @test nrow(id.combinations) == 2 && all(x -> x[1] == 0, id.combinations.loadings)
end

@testset "the notes of a report, on a mimic of a fit" begin
    nz = DataFrame(name = ["a", "b"], start = [1e-9, 0.0], solution = [5e-9, 1e-9],
                   used = [1e-9, 1e-9], rounding = [1e-20, 1e-20])
    rs = DataFrame(parameter = ["x", "x", "y", "y", "z", "z"], target = repeat(["a", "b"], 3),
                   sign_change = [false, true, false, false, false, false],
                   responds = [true, true, false, false, false, false],
                   held_by = ["", "", "V[k] at its lower bound in periods 2-3", "", "", ""])
    rf = DataFrame(factor = [0.1, 10.0], usable = [true, false], shortfalls = ["", "why"])
    sc = (; refits = rf)
    cm = DataFrame(combination = [1, 2], tier_minus = [:linear, :cut],
                   tier_plus = [:unusable, :refit], bound_limited = [false, false])
    rs2 = DataFrame(combination = [1, 1, 2, 2], sign = [1, 1, -1, 1],
                    shortfalls = ["", "stalled", "no run", ""])
    rt = DataFrame(region = ["A", "A", "B"], measure = [:unemployment, :cpi, :unemployment],
                   max_change = [0.0133, 0.5, 0.002])
    ds = (; spec = BaselineSpec(instruments = Instrument[], targets = Target[]),
          names = ["x", "y", "z"], p0 = [0.0, 1.5, 0.0],
          blocks = [(; driver = :wint, keys = [("A",), ("C",)]),
                    (; driver = :phil, keys = [("B",)])], notes = String[])
    f = (; design = ds, noise = nz, p = [1.0, 2.0, 0.0], status = :converged,
         reentry = (; p = [1.0, 2.5, 0.0], status = :stalled), response = rs,
         columns = DataFrame(status = [:ok, :noisy, :failed], noise = [1e-4, 0.5, NaN],
                             step = fill(1e-5, 3)),
         start_columns = DataFrame(status = [:noisy, :noisy, :failed], noise = [0.2, 0.5, NaN],
                                   noise_tried = [[0.3, 0.2], [0.5], [NaN]],
                                   steps_tried = [[1e-5, 1e-4], [1e-5], [1e-5]]),
         growth = (; ratios = rt), kink = nothing,
         contributions = (; notes = ["c"]),
         sensitivity = (; shift = (; combinations = cm, refits = rs2), scale = sc),
         reference = nothing, draws = nothing)
    @test _bd_notes(f) == [
        "target row \"a\": its noise at the solution, 5.0e-9, is above NOISE_GAIN = $NOISE_GAIN \
         times the start's, 1.0e-9; its last digits are less sure than the fit's stop assumed",
        "the noise at the solution fell below the start's by more than NOISE_GAIN = $NOISE_GAIN, \
         so the solver went on at that level: p moved by 0.5 at most, status stalled to converged",
        "parameter \"x\": its slope on \"b\" changes sign from the start to the solution",
        "parameter \"y\" moves no target beyond its noise at the solution, so it is inert there \
         and ends 0.5 from its prior mean; the run holds V[k] at its lower bound in periods 2-3",
        "parameter \"z\" moves no target beyond its noise at the solution",
        "parameter \"x\" is unresolved at the start, its column's noise over its slope 0.3, 0.2 \
         at steps 1.0e-5, 0.0001, above noise_tol = $FIT_NOISE_TOL_DEFAULT, and resolved at the \
         solution at step 1.0e-5",
        "region \"A\": the growth verdict holds the laws given its fitted wage intercept and does \
         not judge that intercept; its unemployment changes by 0.0133 over the horizon", "c",
        "the refit with every prior_sd times 10.0 falls short: why",
        "combination 1: no shift of sign 1 is usable after $SHIFT_HALVINGS halvings, the last \
         ending unusable: stalled",
        "combination 2: no shift of sign -1 is usable after $SHIFT_HALVINGS halvings, the last \
         ending cut: no run"]
    # a re-entry that moved neither p nor the status is not told
    g = merge(f, (; reentry = (; p = [1.0, 2.0, 0.0], status = :converged), noise = nz[2:2, :]))
    @test _bd_notes(g) == _bd_notes(f)[3:end]
    @test _bd_notes(merge(g, (; reentry = nothing))) == _bd_notes(g)
    # the design's own notes lead
    @test _bd_notes(merge(g, (; design = merge(ds, (; notes = ["d"]))))) == ["d"; _bd_notes(g)]
    # a refit names the rows equal to its reference's by construction: exact ones alone
    tr = DataFrame(name = ["a", "b", "c"], exact = [true, false, true], equal = [true, true, false])
    @test last(_bd_notes(merge(g, (; reference = (; targets = tr))))) == "the refit meets 1 of 3 \
        target rows equal to its reference's by construction, being exact: \"a\"; an effect read \
        on them against the reference is zero by construction"
end

@testset "a watch: refused on a target's row, or on periods outside the run" begin
    tg = [Target(readout = BD_G[1], periods = 2:4, values = 1.0)]
    ins = [Instrument(driver = :lref, region = BD_R[1], prior_sd = 0.02)]
    m(w) = bd_msg(() -> baseline_design(BaselineSpec(instruments = ins, targets = tg, watch = w),
                                        BD_MM, BD_DYN))
    lab = BD_G[1].label
    @test m([Watch(BD_G[1]; periods = [4])]) == "watch \"$lab\": in period 4 it reads target row \
        \"$lab, period 4\", which the fit reports already; drop period 4 from the watch"
    @test m([Watch(BD_G[1]; periods = [1], label = "w")]) == "watch \"w\": period 1 is the \
        benchmark, data that no instrument moves; give periods from 2"
    @test m([Watch(BD_G[2]; periods = 2:5, label = "w")]) == "watch \"w\": period 5 lies beyond \
        the run's last period, n_periods = 4; give periods up to 4"
    @test m([Watch(BD_G[2]; periods = [3, 2], label = "w")]) == "watch \"w\": periods [3, 2] must \
        be unique and increasing; give each period once, in order"
    ds = baseline_design(BaselineSpec(instruments = ins, targets = tg,
                                      watch = [Watch(BD_G[2]; periods = [3], label = "w")]),
                         BD_MM, BD_DYN)
    @test ds.watch == DataFrame(watch = 1, label = "w", period = 3, name = "w, period 3")
    @test all(isnan, _bl_watch_read(ds, nothing, BD_MM))
end

const BD_D1 = load_data(datadir("small_one_region"))
const BD_S5 = BD_D1.sectors[5]
const BD_MC = build(BD_D1, ModelOptions(cap_sectors = :all))
const BD_YC = dynoff(n_periods = 3, caps = (s, t) -> s == BD_S5 && t >= 2 ? 1.01 : Inf)
const BD_TC = [Target(readout = readout(:sectoral, :output; sector = BD_S5), periods = 2:3,
                      values = 1.02)]
const BD_IC = Instrument(driver = :phil, sector = BD_S5, across = :common, prior_sd = 0.05)
const BD_CAP = "cap:output[$BD_S5]"

bd_kfit(ins) = test_warns(() -> fit_baseline(BaselineSpec(instruments = [ins], targets = BD_TC,
                                                           frame = :none, on_miss = :report,
                                                           uncertainty = :none), BD_MC, BD_YC),
                          (:info, bd_whole("fit_baseline: the fit converged on a kink, $BD_CAP in \
                           period 2 at its upper switching at the solution; fit.identification \
                           holds the piece with it active, fit.kink the other"));
                          allow = (r"^fit_baseline falls short: ", r"^frame = :none: "),
                          min_level = Test.Logging.Info)

@testset "a fit converged on a kink: its bound, normal, gains and both pieces" begin
    f = bd_kfit(BD_IC)
    @test f.status === :converged
    k = f.kink
    @test k.bound == (2, BD_CAP, :upper) && k.n == [1.0] && k.side == [1]
    # off the cap the output answers phil; on it, rounding: measured 2.5e-13, bound 400 times it
    @test only(f.identification.combinations.share) < 1e-10
    @test k.identification_off.combinations.share[1] > WEAK_SHARE
    @test fit_report(f).kink_normal == DataFrame(name = f.design.names, normal = [1.0])
    s = sprint(show, MIME"text/plain"(), f)
    @test occursin("\n  kink at the solution: $BD_CAP in period 2 at its upper, normal 1.0 \
        \"$(f.design.names[1])\", gain on piece A ", s)
    @test occursin(" on the piece where $BD_CAP is active: 1.0 \"$(f.design.names[1])\"", s)
    # measured gains of -0.0 each: told unsigned
    @test !any(signbit, k.gains) && occursin(", gain on piece A 0.0, on piece B 0.0, ", s)
    # its parameter puts the output on the cap: moving nothing on piece A, it is not inert
    @test !only(unique(f.response.responds)) && all(isempty, f.response.held_by) &&
          !any(x -> occursin("inert", x), fit_report(f).notes)
    # nor refused as inert: the fit ends as under inert = :drop
    g = bd_kfit(Instrument(driver = :phil, sector = BD_S5, across = :common, prior_sd = 0.05,
                           inert = :refuse))
    @test g.p == f.p && g.shortfalls == f.shortfalls
    # the pieces hand the solver a bound on their slope noise from the readouts' noise level
    c = _bf_context(f.design, BD_MC, BD_YC)
    e, _ = _bf_eval(c, f.p, nothing)
    jh = _bf_noise_at(c, _bf_jac(c, _bf_cells(f.design, BD_MC), f.p, e, nothing, true, false))
    # the pieces the record was built from: the slacks' or the columns'
    pc = _bf_pieces(c, jh, f.p, (; ev = e), f.noise.used ./ f.targets.sd;
                    surfaces = k.placed === :slack)
    @test pc.noise > 0 && pc.bound == k.bound && pc.side == [1]
    @test k.slope_noise == pc.noise && k.gap == pc.gap
    # measured: the crossing 5.4e-5 below the solution, within the step of 1e-4
    @test -jh.cols.step[1] < k.gap[1] < 0
end

"A number in [-1, 1] from x, the same for the same x: pseudo-noise for a readout."
bd_hash(x) = (y = sin(x) * 43758.5453; 2 * (y - floor(y)) - 1)
"The labour scale with noise of amp times the distance of its log growth from 0.02, over 0.02."
function bd_noisy(res; amp = 1e-3, from = 1)
    s = res.skill
    l = s.labour_scale[(s.region .== BD_B) .& (s.skill .== BD_SK)]
    a = amp * abs(log(l[2]) - 0.02) / 0.02 + 1e-12
    return [l[t] + (t >= from) * a * bd_hash(1e9 * log(l[2]) + t) for t in eachindex(l)]
end

@testset "noise that falls along the path: the re-entry moves the stop nearer the truth" begin
    # noisy in periods 3 and 4: resolved at 1e-3 at the start, noise over slope 0.39 there
    tg = [Target(readout = readout(r -> bd_noisy(r; amp = 1.5e-3, from = 3), "noisy scale"),
                 periods = 2:4, values = exp.(0.02 .* (1:3)))]
    ins = [Instrument(driver = :lref, region = BD_B, across = :common, prior_sd = 1.0)]
    f = fit_baseline(BaselineSpec(instruments = ins, targets = tg, noise_tol = 0.5,
                                  uncertainty = :none), BD_MM, BD_DYN)
    @test only(f.start_columns.step) == 1e-3 && f.start_columns.status == [:ok]
    @test f.reentered && all(f.noise.solution .* NOISE_GAIN .< f.noise.start)
    # measured: the stop at the start's level 2.3e-8 off the truth, the re-entry's 4.2e-10
    @test f.status === :converged && f.met && abs(f.p[1] - 0.02) < 1e-9
    @test abs(f.reentry.p[1] - 0.02) > 10 * abs(f.p[1] - 0.02) && f.reentry.p != f.p
    d = _bd_n(maximum(abs, f.p .- f.reentry.p))
    @test "the noise at the solution fell below the start's by more than NOISE_GAIN = \
        $NOISE_GAIN, so the solver went on at that level: p moved by $d at most, status \
        $(f.reentry.status) to converged" in fit_report(f).notes
end

@testset "noise that falls along the path: re-entered, a carried step stopping on the truth" begin
    tg = [Target(readout = readout(r -> bd_noisy(r; amp = 5e-4), "noisy scale"), periods = 2:4,
                 values = exp.(0.02 .* (1:3)))]
    ins = [Instrument(driver = :lref, region = BD_B, across = :common, prior_sd = 1.0)]
    f = fit_baseline(BaselineSpec(instruments = ins, targets = tg, noise_tol = 0.5,
                                  uncertainty = :none), BD_MM, BD_DYN)
    # measured: the start's level 1.9e-4 to 2.7e-4, the solution's 2.3e-7 at most
    @test f.reentered && all(f.noise.solution .* NOISE_GAIN .< f.noise.start)
    # resolved at 1e-3 at the start, each Jacobian differenced there: 5.2e-11 off, targets met
    @test f.status === :converged && f.met && abs(f.p[1] - 0.02) < 1e-9
    @test only(f.start_columns.step) == only(f.columns.step) == 1e-3
    # the stop before the re-entry already within 1e-9: p does not move, the report tells none
    @test abs(f.reentry.p[1] - 0.02) < 1e-9 && f.reentry.p == f.p
    @test !any(startswith("the noise at the solution fell"), fit_report(f).notes)
end

@testset "a wide prior: failed runs at the first-order point halve the shift, one run each" begin
    # a target sd of 100 against a prior sd of 10: share 0.123, a shift of 8.8 in the log growth
    tg = [Target(readout = readout(bd_lin, "log scale"), periods = 2:4, values = 0.02 .* (1:3),
                 sd = 100.0)]
    ins = [Instrument(driver = :lref, region = BD_B, across = :common, prior_sd = 10.0)]
    f = fit_baseline(BaselineSpec(instruments = ins, targets = tg), BD_MM, BD_DYN)
    c = f.sensitivity.shift.combinations
    rf = f.sensitivity.shift.refits
    # measured: usable at a quarter sd below and an eighth above, each failure one run
    @test c.shift_minus == [0.25] && c.shift_plus == [0.125]
    @test c.tier_minus == c.tier_plus == [:linear] && c.minus[1] < c.fitted[1] < c.plus[1]
    @test rf.stage == fill(:run, 7) && rf.runs == ones(Int, 7)
    @test rf.status == [:failed, :failed, :ok, :failed, :failed, :failed, :ok]
    @test all(startswith("its run at the first-order point is not usable: "),
              rf.shortfalls[rf.status .=== :failed])
end

@testset "a kink found but its surface not reached: the stall says how far" begin
    # the solver's result carries the distance; the text is built from it and the kinks met
    kk = DataFrame(variable = BD_CAP, period = 2, bound = :upper)
    tg = DataFrame(exact = [true], met = [true])
    c = (; ds = (; spec = BaselineSpec(instruments = Instrument[], targets = Target[])))
    sf = _bf_shortfalls(c, :stalled, (4, false, kk), tg, String[], String[], String[],
                        DataFrame(); unreached = 2.5e-7)
    pre = "the solver stalls after 4 Jacobians, no step gaining at any damping, its solution on \
        a run bound that switches: $BD_CAP in period 2 at its upper"
    # an exact target's kink under kink_pieces = :columns: the text names the slacks'
    post = "; fit with that bound away, or start elsewhere, or set kink_pieces = :slacks"
    far = ", its surface not reached within 2.5e-7 in the solver's scaled norm"
    @test last.(sf) == [pre * far * post]
    @test last.(_bf_shortfalls(c, :stalled, (4, false, kk), tg, String[], String[], String[],
                               DataFrame())) == [pre * post]
end

# RegionA's unemployment held on a floor of 0.045 by a wage intercept of 0.95 from period 2
const BD_MF = build(BD_D, ModelOptions(skills = true, baseline_scale = true, ur_floor = 0.045))
const BD_DF = _with(BD_DYN; wint = (r, k, t) -> r == BD_R[1] && t >= 2 ? 0.95 : 1.0)
bd_fs(inert; kw...) = BaselineSpec(; instruments = bd_if(inert), targets = BD_TF,
                                   frame = :fitted, uncertainty = :none, kw...)
bd_if(inert) = [Instrument(driver = :wint, region = BD_R[1:2], prior_sd = 0.05, inert = inert);
                [Instrument(driver = :phil, region = r, across = :common, prior_sd = 0.02)
                 for r in BD_R[1:2]]]
const BD_TF = [Target(readout = t.readout, periods = t.periods, values = t.values,
                      sd = 1e-4 .* t.values)
               for t in bd_targets(bd_if(:drop), BD_G[1:2], [0.0, 0.01, 0.01, -0.005];
                                   mm = BD_MF, dyn = BD_DF, frame = :fitted)]
const BD_HELD = "UR[$(BD_R[1])] at its lower bound in periods 2-4"

@testset "a wage intercept on a floored rate: inert at the start and the solution" begin
    # the default spec: on_miss = :refuse, inert = :drop
    f = fit_baseline(bd_fs(:drop), BD_MF, BD_DF)
    nm = f.design.names[1]
    # its column's noise 4.0e-7 of its prior's slope: resolved, inert; no shortfall at the end
    @test f.start_columns.status[1] === :ok && f.start_columns.steps_tried[1] == [1e-5] &&
          f.start_columns.noise[1] < 1e-5
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured 12 Jacobians and 98 runs; its prior holds it, measured 1.4e-11 off
    @test f.iterations <= 13 && f.evaluations <= 115 && abs(f.p[1]) < 1e-10
    @test f.response.held_by[f.response.parameter .== nm] == fill(BD_HELD, 6) &&
          all(isempty, f.response.held_by[f.response.parameter .!= nm])
    # judged by the data alone its start's column is noisy: 12 Jacobians and 104 runs
    g = fit_baseline(bd_fs(:drop; noise_over = :targets), BD_MF, BD_DF)
    @test g.start_columns.status[1] === :noisy && g.status === :converged && g.met &&
          isempty(g.shortfalls) && g.iterations == 12 && g.evaluations == 104
    n = filter(x -> startswith(x, "parameter") || startswith(x, "region"), fit_report(f).notes)
    # RegionA's unemployment changes by 0.005
    @test occursin(Regex("^parameter \"\\Q$nm\\E\" moves no target beyond its noise at the \
        solution, so it is inert there and ends -?\\d\\.\\d+e-\\d+ from its prior mean; the \
        run holds \\Q$BD_HELD\\E\$"), n[1])
    @test n[2] == "region \"$(BD_R[1])\": the growth verdict holds the laws given its fitted \
        wage intercept and does not judge that intercept; its unemployment changes by 0.005 \
        over the horizon"
    # under inert = :refuse the start refuses it, whatever on_miss is
    for om in (:refuse, :report)
        @test bd_msg(() -> fit_baseline(bd_fs(:refuse; on_miss = om), BD_MF, BD_DF)) ==
              "fit_baseline falls short: parameter \"$nm\": inert = :refuse, and it moves no \
              target beyond its noise at the start, where the run holds $BD_HELD; drop its key, \
              or lift that bound"
    end
end

@testset "a column unresolved at the start: refused there, else told as the solution has it" begin
    tg = [Target(readout = readout(bd_noisy, "noisy scale"), periods = 2:4,
                 values = exp.(0.02 .* (1:3)))]
    ins = [Instrument(driver = :lref, region = BD_B, across = :common, prior_sd = 1.0)]
    sp(nt, om) = BaselineSpec(instruments = ins, targets = tg, noise_tol = nt, on_miss = om,
                              uncertainty = :none)
    nm = "lref #1, periods 2-4"
    # measured: noise over slope 2.04, 1.82, 0.278 at the start, 0.0306 at the solution
    pre = "fit_baseline falls short: parameter \"$nm\": its column's noise over its slope is \
        2.04, 1.82, 0.278 at steps 1.0e-5, 0.0001, 0.001, above noise_tol = 0.1"
    @test startswith(bd_msg(() -> fit_baseline(sp(0.1, :refuse), BD_MM, BD_DYN)), pre * "; ")
    # resolved at the solution: a note, no shortfall
    f = fit_baseline(sp(0.1, :report), BD_MM, BD_DYN)
    @test f.met && isempty(f.shortfalls) && abs(f.p[1] - 0.02) < 1e-9
    @test "parameter \"$nm\" is unresolved at the start, its column's noise over its slope 2.04, \
        1.82, 0.278 at steps 1.0e-5, 0.0001, 0.001, above noise_tol = 0.1, and resolved at the \
        solution at step 1.0e-5" in fit_report(f).notes
    # unresolved there too: the shortfall carries the solution's numbers
    g = test_warns(() -> fit_baseline(sp(1e-3, :report), BD_MM, BD_DYN),
                   (:warn, bd_whole("fit_baseline falls short: parameter \"$nm\": its column's \
                    noise over its slope is 0.0306 at steps 1.0e-5, above noise_tol = 0.001 at the \
                    solution; " * "raise step, or set polish_tol down to 1.8e-7, or target a \
                    readout the parameter moves more")))
    @test g.met && length(g.shortfalls) == 1 &&
          !any(x -> occursin("is unresolved at the start", x), fit_report(g).notes)
end

@testset "keys dropped from a broad selection: the report lists each with its reason" begin
    # the island's RegionC buys from itself alone, so a column of another region has empty cells
    mi = build(load_data(datadir("small_island")),
               ModelOptions(cell_productivity = true, baseline_scale = true))
    S, Z = mi.d.sectors, mi.d.Z0
    j = findfirst(j -> 0 < count(>(0), Z[:, j]) < length(S), eachindex(S))
    gone = [(S[i], S[j]) for i in eachindex(S) if Z[i, j] == 0]
    ins = [Instrument(driver = :phic, input = :all, sector = S[j], across = :common,
                      prior_sd = 0.05)]
    g = readout(:regional, :gdp; region = "RegionC")
    y = only(bd_targets(ins, [g], [0.01]; mm = mi)).values
    tg = [Target(readout = g, periods = 2:4, values = y, sd = 1e-6 .* y)]
    f = fit_baseline(BaselineSpec(instruments = ins, targets = tg), mi, BD_DYN)
    # measured 5 Jacobians and 16 runs
    @test f.status === :converged && f.met && f.design.blocks[1].dropped == gone
    @test fit_report(f).dropped == DataFrame(instrument = "phic #1", keys = join.(gone, ", "),
                                             why = "no purchase of that input")
    s = split(sprint(show, MIME"text/plain"(), f), '\n')
    @test all(k -> "  dropped from \"phic #1\": $(join(k, ", ")), with no purchase of that input \
        in the benchmark" in s, gone) && length(gone) == 6
end

@testset "numbers in the report: three digits rounded in decimal" begin
    @test _bd_n(1.41e-22) == "1.41e-22" && _bd_n(1.4100000000000001e-22) == "1.41e-22"
    @test _bd_n(2.0) == "2.0" && _bd_n(-0.000123456) == "-0.000123" && _bd_n(3.25e6) == "3.25e6"
    @test _bd_n(NaN) == "NaN" && _bd_n(-Inf) == "-Inf" && _bd_n(0.0) == "0.0"
end

@testset "identification past the targets' rank: those combinations at share 0" begin
    Js, P = [1.0 2.0 0.0 1.0; 0.0 1.0 3.0 -1.0], Matrix(Diagonal([1.0, 2.0, 0.5, 1.0]))
    id = _bd_identify(["a", "b", "c", "d"], Js, P, Matrix(1.0I, 4, 4))
    cm = id.combinations
    @test cm.share[1:2] == cm.singular_value[1:2] == zeros(2) && all(>(0), cm.share[3:4])
    @test all(x -> norm(Js * x) < 1e-12 * norm(x), cm.loadings[1:2])
    # as many rows as parameters: every share from the slopes, as before
    J4 = [Js; 1.0 0.0 0.0 0.0; 0.0 0.0 1.0 1.0]
    id4 = _bd_identify(["a", "b", "c", "d"], J4, P, Matrix(1.0I, 4, 4))
    @test all(>(0), id4.combinations.share)
end

const BD_D1 = load_data(datadir("small_one_region"))
const BD_M1 = build(BD_D1, ModelOptions(baseline_scale = true))

@testset "more parameters than target rows: the rest set by the prior alone, no run" begin
    ins = [Instrument(driver = :phil, sector = s, across = :common, profile = :free)
           for s in BD_D1.sectors[1:2]]
    gi = readout_index(readout(:regional, :gdp; region = BD_D1.regions[1]))
    tg = [Target(readout = gi, periods = 2:3, values = [1.02, 1.02^2])]
    dyn = dynoff(n_periods = 3)
    f = fit_baseline(BaselineSpec(; instruments = ins, targets = tg), BD_M1, dyn)
    @test f.status === :converged && f.met
    cm = f.identification.combinations
    # two exact rows set two of the four combinations; the others at share 0, not rounding
    @test cm.share[1:2] == cm.singular_value[1:2] == zeros(2) && minimum(cm.share[3:4]) > 1 - 1e-6
    sh = f.sensitivity.shift
    c = sh.combinations
    @test nrow(sh.refits) == 0 && c.tier_minus[1:2] == c.tier_plus[1:2] == [:prior, :prior]
    @test c.shift_minus[1:2] == c.shift_plus[1:2] == ones(2) && !any(c.bound_limited)
    # one for one with the prior mean, a prior sd either way
    @test maximum(abs, [c.minus[1:2] .- c.fitted[1:2] .+ 1; c.plus[1:2] .- c.fitted[1:2] .- 1]) <
          1e-8
    @test c.first_order_range[1:2] == [2.0, 2.0] && all(isnan, sh.parameters.low)
    s = sprint(show, MIME"text/plain"(), f)
    @test !occursin("NaN", s) && count("\n  set by the prior alone: ", s) == 2 &&
          count("\n  identified to share ", s) == 1
    @test occursin("\n  shift: combination 1, set by the prior alone, from $(_bd_n(c.minus[1])) \
        to $(_bd_n(c.plus[1])) prior sd at first order, no run\n", s)
    nt = fit_report(f).notes
    @test "combinations 1, 2: set by the prior alone, past the 2 target rows; a shift of the prior \
        mean moves each one for one, its range read at first order without a run" in nt
    @test !any(x -> occursin("no shift of sign", x), nt)
    # the shift costs no run: the fit without it runs as many
    g = fit_baseline(BaselineSpec(; instruments = ins, targets = tg, uncertainty = :none), BD_M1,
                     dyn)
    @test g.p == f.p && g.evaluations == f.evaluations
end
