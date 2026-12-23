@isdefined(BA_I1) || include(joinpath(@__DIR__, "baseline_fit_accept_setup.jl"))

# frame = :fitted: unemployment paths met by the wage intercept, the growth check, inert columns
const FF_UA = readout(:regional, :unemployment; region = BA_A)
const FF_UB = readout(:regional, :unemployment; region = BA_B)
const FF_ROS = [FF_UA, FF_UB, BA_GA, BA_GB]
const FF_I = [Instrument(driver = :wint, region = [BA_A, BA_B], profile = :free, prior_sd = 0.05),
              Instrument(driver = :phil, region = BA_A, across = :common, prior_sd = 0.02),
              Instrument(driver = :phil, region = BA_B, across = :common, prior_sd = 0.02)]
# the truth: wint per period and region, then productivity per region
const FF_P = [0.02, -0.01, 0.015, -0.02, 0.01, 0.005, 0.01, -0.005]
const FF_Y = ba_reads(FF_I, FF_ROS, FF_P; frame = :fitted)
const FF_T = [Target(readout = r, periods = 2:4, values = y) for (r, y) in zip(FF_ROS, FF_Y)]

@testset "frame = :linked refuses the wage intercept and unemployment targets" begin
    @test ba_msg(() -> baseline_design(ba_spec(FF_I, FF_T), BA_MM, BA_DYN)) == "instrument \
        \"wint #1\": wint moves the wage intercept, which frame = :linked ties to the \
        unemployment frame; set frame = :fitted"
    @test ba_msg(() -> baseline_design(ba_spec(FF_I[2:3], FF_T), BA_MM, BA_DYN)) == "target \
        \"unemployment, RegionA\": it reads unemployment, which frame = :linked ties to the wage \
        intercept; set frame = :fitted"
end

const FF_F = ba_fit("frame fitted, unemployment exact",
                    ba_spec(FF_I, FF_T; frame = :fitted, ratio_drift = 0.01))

@testset "frame = :fitted: an unemployment path met by wint beside productivity" begin
    f = FF_F
    @test f.status === :converged && f.met && isempty(f.shortfalls) && all(f.targets.exact)
    # measured 6 Jacobians and 104 runs
    @test f.iterations <= 8 && f.evaluations <= 130
    # measured: p 1.7e-12 off the truth, the largest miss 4.9e-6 sd
    @test maximum(abs, f.p .- FF_P) < 1e-10
    @test maximum(abs, f.targets.miss_sd) < 1e-4
    # measured: the unemployment paths to 6.4e-14 in the rate, gdp to 4.9e-12 relative
    u = 1:6
    @test maximum(abs, f.targets.fitted[u] .- [FF_Y[1]; FF_Y[2]]) < 1e-12
    @test maximum(abs, f.targets.miss[7:12] ./ f.targets.value[7:12]) < 1e-10
    @test all(f.response.responds)
end

"The note on a region whose wage intercept the fit sets, its unemployment changing by u."
ff_region(r, u) = "region \"$r\": the growth verdict holds the laws given its fitted wage \
    intercept and does not judge that intercept; its unemployment changes by $u over the horizon"

const FF_CLOSED = "on a closed table under unequal regional growth the foreign positions ride \
    the world index, so each holds its ratio to the table's product, not to its region's"

@testset "the growth check on the fitted paths: the twins balance, the ratios drift" begin
    f = FF_F
    g = f.growth
    @test f.growth_refusal == "" && g.ok === true && g.balanced && g.balanced_expected
    @test nrow(g.laws) == 0 && g.notes == [FF_CLOSED]
    # the verdict runs balanced twins, the same on the unfitted paths: 3.1e-12 measured
    g0 = check_growth(BA_MM, BA_DYN)
    @test g0.ok === true && g0.columns.column == g.columns.column
    @test maximum(abs, coalesce.(g0.columns.deviation .- g.columns.deviation, 0.0)) < 1e-10
    # the ratios run the fitted paths
    rt = g.ratios
    ua = only(rt.last[(rt.region .== BA_A) .& (rt.measure .== :unemployment)])
    @test abs(ua - f.targets.fitted[3]) < 1e-12
    # past ratio_drift = 0.01: four of RegionA's ratios
    fl = fit_report(f).flagged
    @test fl.region == fill(BA_A, 4) &&
          fl.measure == [:net_exports_gdp, :nfa_gdp, :unemployment, :wage_efficiency]
    # measured: the largest change 0.0236, RegionA's nfa_gdp, so the default flags none
    @test 0.02 < maximum(rt.max_change) < RATIO_DRIFT_DEFAULT
    # the unjudged intercepts' notes only: a noise of 1.6e-15 against 3.4e-16 is rounding
    @test fit_report(f).notes == [ff_region(BA_A, "0.0133"), ff_region(BA_B, "0.00918")]
    @test !f.reentered
end

@testset "frame = :fitted: an unemployment path off the model's, met within its sd" begin
    off = [[0.002, 0.003, 0.004], [-0.001, -0.002, -0.003]]
    tg = [[Target(readout = FF_ROS[i], periods = 2:4, values = FF_Y[i] .+ off[i], sd = 1e-3)
           for i in 1:2]; FF_T[3:4]]
    f = ba_fit("frame fitted, unemployment off the model", ba_spec(FF_I, tg; frame = :fitted))
    @test f.status === :converged && f.met && all(f.targets.met)
    # measured 7 Jacobians, 121 runs; the largest miss 0.551 sd, RegionA in period 2
    @test f.iterations <= 9 && f.evaluations <= 150
    @test 0.4 < maximum(abs, f.targets.miss_sd) < 1
    # the priors leave part of the gap: 3.2e-3 to 5.3e-3 off the truth
    @test all(abs.(f.p[1:6] .- FF_P[1:6]) .> 1e-3)
end

# RegionA's unemployment held on a floor of 0.045 by a wage intercept of 0.95 from period 2
const FF_MF = build(BA_D, ModelOptions(; BA_OPTS..., ur_floor = 0.045))
const FF_DF = _with(BA_DYN; wint = (r, k, t) -> r == BA_A && t >= 2 ? 0.95 : 1.0)
const FF_PF = [0.0, 0.01, 0.01, -0.005]
const FF_HELD = "UR[$BA_A] at its lower bound in periods 2-4"
const FF_WA = "wint #1, $BA_A, periods 2-4"

"The design of the floored case: gdp targets read from a run of its truth, sd 1e-4 relative."
function ff_floored(inert)
    ins = [Instrument(; driver = :wint, region = [BA_A, BA_B], prior_sd = 0.05, inert),
           FF_I[2:3]...]
    ys = ba_reads(ins, [BA_GA, BA_GB], FF_PF; mm = FF_MF, dyn = FF_DF, frame = :fitted)
    tg = [Target(readout = r, periods = 2:4, values = y, sd = 1e-4 .* y)
          for (r, y) in zip([BA_GA, BA_GB], ys)]
    return ba_spec(ins, tg; frame = :fitted)
end

@testset "a wage intercept on a floored rate: the response table flags it inert" begin
    f = ba_fit("wint on a floored rate", ff_floored(:drop), FF_MF, FF_DF)
    # the design keeps the key, not knowing it inert
    @test f.design.blocks[1].keys == [(BA_A,), (BA_B,)] && isempty(f.design.blocks[1].dropped)
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured 12 Jacobians and 104 runs: the cost of a weak pair, wint B beside phil B on gdp alone
    @test f.iterations <= 14 && f.evaluations <= 130
    @test f.run_bounds == DataFrame(period = 2:4, variable = "UR[$BA_A]", bound = :lower)
    r = combine(groupby(f.response, :parameter, sort = false), :responds => only ∘ unique => :r)
    @test r.r == [false, true, true, true]
    @test f.response.held_by == [fill(FF_HELD, 6); fill("", 18)]
    # measured: slopes 8.4e-4 at most, RegionB's 1.9e6; the prior holds it at 0
    @test maximum(abs, f.jacobian[:, 1]) < 1e-2 && abs(f.p[1]) < 1e-10
    n = fit_report(f).notes
    # -2.01e-11 measured, matched by pattern: a rounding residue
    @test length(n) == 3 && occursin(Regex("^\\Qparameter \"$FF_WA\" moves no target beyond its \
        noise at the solution, so it is inert there and ends \\E-?\\d\\.\\d+e-\\d+\\Q from its \
        prior mean; the run holds $FF_HELD\\E\$"), n[1])
    @test n[2:3] == [ff_region(BA_A, "0.005"), ff_region(BA_B, "0.00933")]
end

@testset "a wage intercept on a floored rate under inert = :refuse: refused at the start" begin
    @test ba_msg(() -> fit_baseline(ff_floored(:refuse), FF_MF, FF_DF)) == "fit_baseline falls \
        short: parameter \"$FF_WA\": inert = :refuse, and it moves no target beyond its noise at \
        the start, where the run holds $FF_HELD; drop its key, or lift that bound"
end

"A default spec's fit of exact gdp targets on RegionA and RegionB, read at the truth p."
function ff_default(nm, ins, p)
    tg = [Target(readout = r, periods = 2:4, values = y)
          for (r, y) in zip([BA_GA, BA_GB], ba_reads(ins, [BA_GA, BA_GB], p))]
    return ba_fit(nm, BaselineSpec(instruments = ins, targets = tg))
end

@testset "an identified design: every parameter set by its targets, no shift run" begin
    ins = [Instrument(driver = :phil, region = r, across = :common, profile = :piecewise,
                      breaks = [3], prior_sd = 0.02) for r in (BA_A, BA_B)]
    p = [0.012, -0.004, -0.007, 0.003]
    f = ff_default("identified, default spec", ins, p)
    @test f.status === :converged && f.met
    # measured 5 Jacobians, 50 runs; p 3.3e-11 off the truth
    @test f.iterations <= 7 && f.evaluations <= 60 && maximum(abs, f.p .- p) < 1e-9
    id, sh = f.identification, f.sensitivity.shift
    # measured: posterior over prior sd 4.8e-5 at most, so each share within 2.3e-9 of one
    @test minimum(id.parameters.share) > 1 - 1e-8 && minimum(id.combinations.share) > 1 - 1e-8
    @test !any(sh.combinations.refit) && nrow(sh.refits) == 0
    @test occursin("\n  shift: no combination below share $WEAK_SHARE, no refit",
                   sprint(show, MIME"text/plain"(), f))
end

@testset "an unidentified design: the free combinations at share 0, two prior sd wide" begin
    ins = [[Instrument(driver = :phil, region = r, across = :common, prior_sd = 0.02)
            for r in (BA_A, BA_B)];
           [Instrument(driver = :lref, region = r, across = :common, prior_sd = 0.02)
            for r in (BA_A, BA_B)]]
    p = [0.012, -0.007, 0.004, 0.002]
    f = ff_default("collinear, default spec", ins, p)
    @test f.status === :converged && f.met
    # measured 5 Jacobians, 60 runs, 4 of them the shift's
    @test f.iterations <= 7 && f.evaluations <= 72
    cm, sh = f.identification.combinations, f.sensitivity.shift
    # measured shares 8.6e-12 and 6.0e-11: in each region productivity against labour
    @test maximum(cm.share[1:2]) < 1e-9 && minimum(cm.share[3:4]) > 1 - 1e-8
    @test all(l -> abs(l[1] + l[3]) < 1e-6 && abs(l[2] + l[4]) < 1e-6, cm.loadings[1:2])
    @test maximum(abs, f.identification.parameters.share .- 0.5) < 1e-6
    c = sh.combinations[1:2, :]
    @test sh.combinations.refit == [true, true, false, false] && nrow(sh.refits) == 4 &&
          all(sh.refits.usable) && sum(sh.refits.runs) == 4
    @test c.tier_minus == c.tier_plus == [:linear, :linear] &&
          c.shift_minus == c.shift_plus == ones(2)
    # a shift of one prior sd each way: two prior sd, measured to 1e-6 of its first order
    @test maximum(abs, c.range .- 2) < 1e-6 && maximum(abs, c.range .- c.first_order_range) < 1e-6
    # the truth in prior sd along each free combination, -0.214 and -0.368 measured, inside
    for r in eachrow(c)
        v = cm.loadings[r.combination] ./ norm(cm.loadings[r.combination])
        @test r.minus < dot(v, (p .- f.design.p0) ./ 0.02) < r.plus
    end
    s = sprint(show, MIME"text/plain"(), f)
    @test all(k -> occursin("\n  shift: combination $k from -1.0 to 1.0 prior sd, first order \
        2.0, linear at 1.0 and linear at 1.0 sd\n", s * "\n"), 1:2)
end

show(stdout, BA_COST; allrows = true, summary = false, eltypes = false)
println()
