@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# Monte Carlo on a fitted baseline: the drawn dyn map, held and refitted draws, dropped draws
const BM_D = load_data(datadir("example_small"))
const BM_A, BM_B = BM_D.regions[1], BM_D.regions[2]
const BM_OPTS = ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0)
const BM_MM = build(BM_D, BM_OPTS)
const BM_DYN = dynoff(n_periods = 3)
const BM_G = [readout(:regional, :gdp; region = r) for r in (BM_A, BM_B)]
# bounded, so a shock the factor cannot offset leaves the targets unmet
const BM_I = [Instrument(driver = :phil, region = r, across = :common, profile = :free,
                         prior_sd = 0.02, lower = -0.03, upper = 0.03) for r in (BM_A, BM_B)]
const BM_COST = DataFrame(case = String[], seconds = Float64[])
const BM_GAPS = DataFrame(case = String[], gap = Float64[])

"The refusal message of f, or nothing."
bm_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"f's value, its wall time entered in the cost table under `name`."
function bm_cost(f, name)
    t = time()
    x = f()
    push!(BM_COST, (name, round(time() - t; digits = 1)))
    return x
end

"Exact gdp targets in both regions over periods 2:3, read from a run of the design at p."
function bm_spec(p)
    tg = [Target(readout = g, periods = 2:3, values = 1.0) for g in BM_G]
    ds = baseline_design(BaselineSpec(; instruments = BM_I, targets = tg), BM_MM, BM_DYN)
    y = baseline_read(ds, run_dynamics(deepcopy(BM_MM), baseline_dyn(ds, BM_DYN, p)), BM_MM,
                      BM_DYN)
    return BaselineSpec(; instruments = BM_I, uncertainty = :none,
                        targets = [Target(readout = g, periods = 2:3, values = y[2i .+ (-1:0)])
                                   for (i, g) in enumerate(BM_G)])
end

const BM_F = bm_cost(() -> fit_baseline(bm_spec([0.01, 0.012, -0.005, 0.006]), BM_MM, BM_DYN),
                     "the fit")
const BM_POL = _with(BM_DYN; payroll_tax = (x, t) -> x == BM_A && t >= 2 ? 0.05 : 0.0)
const BM_KL = Dict{Symbol,Function}(:SIGMA_KL => rng -> 0.3 + rand(rng))

bm_sc(name, dyn, spec; n = 2, opts = BM_OPTS) =
    MCScenario(name = name, opts = opts, dyn = dyn, spec = spec, ndraws = n)
bm_run(sc...; seed = 1) = run_scenarios(BM_D, collect(MCScenario, sc); seed)

"Whether two results hold the same draws, panels, counts and baseline, bit for bit."
bm_same(a, b) = all(f -> isequal(getfield(a, f), getfield(b, f)),
                    (:draws, :regional, :skill, :sectoral, :n_ok, :n_truncated, :n_failed,
                     :baseline))

"The largest relative gap between two results' aggregate and regional panels."
function bm_gap(a, b, name)
    g = maximum(maximum(abs.(x[k] .- y[k]) ./ max.(abs.(y[k]), 1)) for (x, y) in
                ((a.draws, b.draws), (a.regional, b.regional)) for k in keys(x))
    push!(BM_GAPS, (name, g))
    return g
end

# draw i's first uniform, so a split of the draws is set ahead
bm_u(i; seed = 1) = rand(MersenneTwister(hash((seed, i))))

const BM_SEEN = Tuple{Bool,Float64}[]

"A drawn phil factor from period 2, recorded with whether the options carry the tax."
bm_map(rng) = (f = 0.97 + 0.06rand(rng);
               x -> (push!(BM_SEEN, (x.payroll_tax !== nothing, f));
                     _with(x; phil = (s, t) -> x.phil(s, t) * (t >= 2 ? f : 1.0))))

@testset "dyn_map: drawn last, on each scenario's own options" begin
    sp = MCSpec(elasticities = BM_KL)
    ref = bm_cost(() -> bm_run(bm_sc("a", BM_DYN, sp), bm_sc("b", BM_POL, sp)), "plain")
    # a map that draws and maps nothing leaves every stream as it was: bit for bit
    sm = MCSpec(elasticities = BM_KL, dyn_map = rng -> (rand(rng); identity))
    r = bm_run(bm_sc("a", BM_DYN, sm), bm_sc("b", BM_POL, sm))
    @test bm_same(r["a"], ref["a"]) && bm_same(r["b"], ref["b"]) && r["a"].baseline === nothing
    # one drawn factor per draw, the same in both scenarios whatever their own options
    empty!(BM_SEEN)
    sf = MCSpec(elasticities = BM_KL, dyn_map = bm_map)
    r = bm_run(bm_sc("a", BM_DYN, sf), bm_sc("b", BM_POL, sf))
    @test first.(BM_SEEN) == [false, true, false, true]
    f = last.(BM_SEEN)
    @test f[1] == f[2] && f[3] == f[4] && f[1] != f[3]
    @test mc_effect(r["b"], r["a"]).n == [2, 2, 2]
    @test r["a"].draws[:gdp][:, 3] != ref["a"].draws[:gdp][:, 3]
    # a wrong map refuses the run, as a wrong dyn does
    for (m, txt) in ((rng -> 1, "spec.dyn_map must return a function, not Int64"),
                     (rng -> (x -> 1), "spec.dyn_map's function must return DynOptions, not \
                      Int64"),
                     (rng -> (x -> _with(x; n_periods = 2)), "spec.dyn_map must keep n_periods \
                      = 3"))
        @test bm_msg(() -> bm_run(bm_sc("a", BM_DYN, MCSpec(dyn_map = m)))) == txt
    end
    @test bm_msg(() -> bm_run(bm_sc("a", BM_DYN, MCSpec(dyn = rng -> 1)))) ==
          "spec.dyn must return DynOptions, not Int64"
    @test bm_msg(() -> bm_run(bm_sc("a", BM_DYN, MCSpec(dyn = rng -> dynoff(n_periods = 2))))) ==
          "spec.dyn must keep n_periods = 3"
    # a map counts as a drawn dyn: measure = :draw is not refused for want of one
    @test bm_run(bm_sc("a", BM_DYN, MCSpec(measure = :draw, dyn_map = rng -> identity)))[
        "a"].n_ok == 2
end

@testset "held draws: the fitted paths held, the targets drift" begin
    f = BM_F
    @test f.status === :converged && f.met
    s0 = MCSpec(baseline = f)
    r = bm_cost(() -> bm_run(bm_sc("base", f.user, s0), bm_sc("pol", BM_POL, s0)), "held, none")
    b = r["base"].baseline
    @test b.scenario === :held && b.draw === :held && nrow(b.fits) == 0 && isempty(b.dropped)
    @test names(b.targets) == ["name", "period", "value", "sd", "exact"]
    # drawing nothing, the fit's solution run again: 0.0 measured
    @test b.readouts == repeat(f.targets.fitted', 2)
    dr = mc_drift(r["base"])
    @test dr.n == fill(2, 4) && dr.mean == dr.q50 == f.targets.fitted &&
          dr.worst == abs.(f.targets.miss) && all(<=(1), dr.worst_sd)
    @test names(dr) == ["name", "period", "value", "sd", "exact", "n", "mean", "q5", "q50", "q95",
                        "worst", "worst_sd"]
    # the policy on the held baseline moves the targets it was not fitted to
    @test maximum(mc_drift(r["pol"]).worst_sd) > 1e3
    # an elasticity draw moves them too: 107 to 245 sd in RegionA measured
    s1 = MCSpec(elasticities = BM_KL, baseline = f)
    r1 = bm_cost(() -> bm_run(bm_sc("base", f.user, s1), bm_sc("pol", BM_POL, s1)), "held, kl")
    d1 = mc_drift(r1["base"])
    @test all(>(10), d1.worst_sd[1:2]) && all(>(0), d1.worst_sd)
    e = mc_effect(r1["pol"], r1["base"]; vars = [:gdp])
    @test e.n == [2, 2, 2] && e.gdp_mean[1] == 0 && all(<(0), e.gdp_mean[2:3])
    # under a map the held options are made per draw; an identity map holds them as fitted
    si = MCSpec(elasticities = BM_KL, baseline = f, dyn_map = rng -> identity)
    ri = bm_run(bm_sc("base", f.user, si), bm_sc("pol", BM_POL, si))
    # 0.0 measured
    @test bm_gap(ri["base"], r1["base"], "held, identity map, base") == 0 &&
          bm_gap(ri["pol"], r1["pol"], "held, identity map, pol") == 0
    @test mc_drift(ri["base"]).worst ≈ d1.worst rtol = 1e-6
    @test bm_msg(() -> mc_drift(r1["base"]; probs = (0.5,)).q50) === nothing
    @test bm_msg(() -> mc_drift(bm_run(bm_sc("a", BM_DYN, MCSpec()))["a"])) == "mc_drift reads \
        the target rows of draws on a fitted baseline, and this result runs on none; give \
        MCSpec a baseline"
end

const BM_RH = MCSpec(elasticities = BM_KL, baseline = ScenarioBaseline(BM_F; draw = :refit))
const BM_RR = MCSpec(elasticities = BM_KL,
                     baseline = ScenarioBaseline(BM_F; scenario = :refit, draw = :refit))
const BM_R3 = [bm_sc("base", BM_F.user, BM_RH), bm_sc("copy", deepcopy(BM_F.user), BM_RH),
               bm_sc("pol", BM_POL, BM_RH), bm_sc("base_r", BM_F.user, BM_RR),
               bm_sc("pol_r", BM_POL, BM_RR)]
const BM_OUT3 = bm_cost(() -> bm_run(BM_R3...), "refit draws, two sets")

@testset "refit draws: the targets met in every draw" begin
    r = BM_OUT3
    b = r["base"].baseline
    @test b.draw === :refit && b.scenario === :held && isempty(b.dropped)
    @test b.fits.draw == [1, 2] && all(b.fits.converged) && all(b.fits.met) && !any(b.fits.short)
    @test all(<=(1), mc_drift(r["base"]).worst_sd)
    # the held scenarios of a draw share its one fit
    @test isequal(r["pol"].baseline.fits, b.fits) && isequal(r["copy"].baseline.fits, b.fits)
    # options equal in value, held on the draw's fit: the same panels, 0.0 measured
    @test bm_gap(r["copy"], r["base"], "refit, held copy of the base") == 0
    @test maximum(mc_drift(r["pol"]).worst_sd) > 1e3
    e = mc_effect(r["pol"], r["base"]; vars = [:gdp])
    @test e.n == [2, 2, 2] && all(<(0), e.gdp_mean[2:3])
    # each scenario refitted per draw meets the targets under the policy too
    for k in ("base_r", "pol_r")
        x = r[k].baseline
        @test x.scenario === :refit && all(x.fits.converged) && all(x.fits.met)
        @test all(<=(1), mc_drift(r[k]).worst_sd)
    end
    @test isequal(r["base_r"].baseline.readouts, b.readouts)
    e = mc_effect(r["pol_r"], r["base_r"]; vars = [:gdp], frame = :regional)
    g = maximum(abs, e.gdp_mean[(e.period .>= 2) .& (e.region .!= "RoW")])
    push!(BM_GAPS, ("refit, targeted gdp effect", g))
    # 3.4e-11 measured, inside the two fits' hard_sd
    @test g <= 2e-6
end

@testset "partition: a draw split across chunks gives the result bit for bit" begin
    s = _mc_setup(BM_D, BM_R3)
    sids = collect(eachindex(BM_R3))
    parts = bm_cost(() -> [_mc_chunk(u, BM_D, s.reps[1], s.scendict, 1, s.meas, s.bls)
                           for u in _partition_units(sids, fill(2, 5), 3)], "refit, 3 chunks")
    @test length(parts) == 3
    out = _mc_results(BM_D, s, _mc_merge!(Dict{Int,_ScenAcc}(), parts), 1)
    @test all(k -> bm_same(out[k], BM_OUT3[k]), keys(BM_OUT3))
end

"Scenarios `sc` of draws refitted per draw, their scenarios run by `mapper`: the results."
function bm_spread(sc, mapper; seed = 1)
    s = _mc_setup(BM_D, sc)
    joint = [k for k in eachindex(sc) if get(s.bls, k, (; draw = :held)).draw === :refit]
    token = (myid(), _MC_SPREAD_RUN[] += 1)
    ch = only(_partition_draws(joint, [sc[k].ndraws for k in joint], 1))
    acc = _mc_chunk(ch, BM_D, s.reps, s.gids, s.scendict, seed, s.meas, s.bls;
                    spread = _mc_spreader(token, BM_D, s, s.bls, mapper))
    @test any(k -> first(k) == token, keys(_MC_SPREAD))
    _mc_spread_drop!(token)
    return _mc_results(BM_D, s, acc, seed)
end

"Bytes `x` takes as a worker receives it."
bm_bytes(x) = (io = IOBuffer(); Distributed.Serialization.serialize(io, x); position(io))

@testset "scenarios_on = :workers: a draw's scenarios spread, bit for bit, in any order" begin
    jobs = Any[]
    r = bm_spread(BM_R3, (f, xs) -> (append!(jobs, xs); map(f, xs)))
    @test all(k -> bm_same(r[k], BM_OUT3[k]), keys(BM_OUT3))
    # the jobs run last first: none reads another's state
    rv = bm_spread(BM_R3, (f, xs) -> reverse(map(f, reverse(xs))))
    @test all(k -> bm_same(rv[k], BM_OUT3[k]), keys(BM_OUT3))
    @test isempty(_MC_SPREAD)
    # one job a scenario and draw, a draw's sent together; no model in it
    @test [(j.i, j.sid) for j in jobs] == [(i, k) for i in 1:2 for k in eachindex(BM_R3)]
    @test !any(j -> any(x -> x isa MacroModel, values(j)), jobs)
    # measured: a job is 0.019 of the model a worker would otherwise be sent
    jb, mb = maximum(bm_bytes, jobs), bm_bytes(BM_MM)
    push!(BM_GAPS, ("bytes of a spread job over a build's", jb / mb))
    @test jb < mb / 10
    lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
    m(; kw...) = bm_msg(() -> run_scenarios(BM_D, BM_R3; seed = 1, license = lic, kw...))
    @test m(scenarios_on = :here) == "scenarios_on = :here; pick :fit, which runs a refitted \
        draw's scenarios where it is fitted, or :workers, which spreads them over the workers"
    @test m(scenarios_on = :workers) == "scenarios_on = :workers spreads a refitted draw's \
        scenarios over the workers, and nworkers = 1 runs them here; set nworkers above 1, or \
        scenarios_on = :fit"
    @test m(scenarios_on = :workers, nworkers = 2) == "scenarios_on = :workers spreads the \
        scenarios of a draw fitted here, and refit_on = :workers fits each draw on a worker that \
        runs its scenarios too; set refit_on = :parent"
    @test bm_msg(() -> run_scenarios(BM_D, [bm_sc("held", BM_F.user, MCSpec(baseline = BM_F))];
                                     nworkers = 2, license = lic, refit_on = :parent,
                                     scenarios_on = :workers)) == "scenarios_on = :workers \
        spreads the scenarios of draws refitted per draw, and no scenario here refits its \
        baseline per draw; drop scenarios_on"
end

const BM_ML = ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0,
                           labour = LabourClosure(alpha = 0.2))

const BM_SP2 = MCSpec(elasticities = BM_KL,
                      baseline = ScenarioBaseline(BM_F; draw = :refit, changes = [:labour]))
"The scenarios of a set over two builds under spec `sp`: the fit's, and two on labour.alpha."
bm_two(sp) = (bm_sc("base", BM_F.user, sp), bm_sc("polB", BM_POL, sp; opts = BM_ML),
              bm_sc("baseB", BM_F.user, sp; opts = BM_ML))
const BM_OUT2 = bm_cost(() -> bm_run(bm_two(BM_SP2)...), "refit, another build")

@testset "refit draws: a held scenario on another build holds the draw's fit on the fit's" begin
    r = BM_OUT2
    b = r["base"].baseline
    @test all(b.fits.converged) && all(b.fits.met) && b.fits.draw == [1, 2]
    # one fit per draw, made on the fit's build and held by the other build's scenarios
    @test isequal(r["polB"].baseline.fits, b.fits) && isequal(r["baseB"].baseline.fits, b.fits)
    @test r["polB"].n_ok == 2 && r["baseB"].n_ok == 2 && isempty(r["polB"].baseline.dropped)
    @test mc_effect(r["polB"], r["base"]).n == [2, 2, 2]
    # the fit's own dyn on another build is held as any other: the build moves the targets
    @test r["baseB"].draws[:gdp] != r["base"].draws[:gdp]
end

"A map drawing nothing that counts its calls on the fit's own options in `n`."
bm_count(n) = rng -> (x -> (x === BM_F.user && (n[] += 1); x))

@testset "refit draws: each draw's fit made once, whichever builds its set spans" begin
    n = Ref(0)
    sp = MCSpec(elasticities = BM_KL, dyn_map = bm_count(n),
                baseline = ScenarioBaseline(BM_F; draw = :refit, changes = [:labour]))
    r = bm_cost(() -> bm_run(bm_two(sp)...), "refit, another build, counted")
    # per draw the map runs on the fit's options for its one fit and its two scenarios on them
    @test n[] == 2 * (1 + 2)
    @test all(k -> bm_same(r[k], BM_OUT2[k]), keys(r))
    # draws are dealt whole, in order: no draw's units on two chunks
    for (nd, k) in (([2, 3, 1], 2), ([3, 3], 4), ([1], 3), ([4, 2], 3))
        ch = _partition_draws(collect(eachindex(nd)), nd, k)
        @test reduce(vcat, ch) ==
              [(s, i) for i in 1:maximum(nd) for s in eachindex(nd) if i <= nd[s]]
        @test length(ch) == min(k, maximum(nd))
        @test allunique(reduce(vcat, [unique(last.(c)) for c in ch]))
    end
end

# the policy's fit fails where the map takes 10 per cent off RegionA's phil, past its bound
const BM_CUT = (s, t) -> t >= 2 && startswith(s, BM_A) ? 0.9 : 1.0
bm_fail(c) = MCSpec(baseline = ScenarioBaseline(BM_F; scenario = :refit, draw = :refit),
                    dyn_map = rng -> (u = rand(rng);
                                      x -> x.payroll_tax === nothing || u >= c ? x :
                                           _with(x; phil = (s, t) -> x.phil(s, t) *
                                                                     BM_CUT(s, t))))
const BM_US = [bm_u(i) for i in 1:3]
const BM_FAIL =
    r"^baseline Monte Carlo: 1 of 3 draws dropped from scenarios base, pol, a fit failing in each; first draw \d of scenario pol: fit_baseline falls short: .+$"

@testset "dropped draws: a failed fit drops the draw from its set" begin
    c = sort(BM_US)[1] + (sort(BM_US)[2] - sort(BM_US)[1]) / 2
    i = argmin(BM_US)
    sp = bm_fail(c)
    r = bm_cost(() -> test_warns(() -> bm_run(bm_sc("base", BM_F.user, sp; n = 3),
                                              bm_sc("pol", BM_POL, sp; n = 3)), BM_FAIL;
                                     allow = AUTO_EMISSIONS),
                "dropped, 3 draws")
    for k in ("base", "pol")
        x = r[k]
        @test x.baseline.dropped == [i] && x.n_failed == 1 && x.n_ok == 2
        @test all(isnan, x.draws[:gdp][i, :]) && !any(isnan, x.draws[:gdp][setdiff(1:3, i), :])
        @test all(isnan, x.regional[:gdp][i, :, :]) && all(isnan, x.baseline.readouts[i, :])
        @test all(==(2), x.sectoral.n)
    end
    @test only(r["pol"].baseline.fits.status[r["pol"].baseline.fits.draw .== i]) === :failed
    @test all(r["base"].baseline.fits.converged)
    @test mc_drift(r["base"]).n == fill(2, 4)
    # the pair is read on the draws both keep
    e = mc_effect(r["pol"], r["base"]; vars = [:gdp])
    @test e.n == [2, 2, 2] && all(isfinite, e.gdp_mean)
    # a set with every draw dropped is refused with the same text
    sa = bm_fail(2.0)
    m = bm_cost(() -> bm_msg(() -> bm_run(bm_sc("base", BM_F.user, sa; n = 1),
                                          bm_sc("pol", BM_POL, sa; n = 1))), "all dropped")
    @test startswith(m, "baseline Monte Carlo: every draw of scenario base is dropped, a fit \
        failing in each; first draw 1 of scenario pol: fit_baseline falls short: ")
end

@testset "on_miss = :report: a short fit is kept, and told once per scenario" begin
    fr = _bs_with(BM_F; design = _bd_with(BM_F.design;
                                          spec = _bs_spec(BM_F.design.spec; on_miss = :report)))
    i = argmin(BM_US[1:2])
    c = minimum(BM_US[1:2]) + abs(BM_US[1] - BM_US[2]) / 2
    sp = MCSpec(baseline = ScenarioBaseline(fr; scenario = :refit, draw = :refit),
                dyn_map = bm_fail(c).dyn_map)
    r = bm_cost(() -> test_warns(() -> bm_run(bm_sc("base", fr.user, sp),
                                              bm_sc("pol", BM_POL, sp)),
        r"^baseline Monte Carlo: 1 of 2 draws of scenario pol keep a fit short of its targets, as on_miss = :report allows; first draw \d: .+$";
        allow = AUTO_EMISSIONS),
        "report, 2 draws")
    x = r["pol"].baseline
    @test isempty(x.dropped) && x.fits.short == (1:2 .== i) && r["pol"].n_ok == 2
    @test !isempty(x.fits.why[i]) && isempty(x.fits.why[3 - i])
    @test maximum(abs.(x.readouts[i, :] .- x.targets.value) ./ x.targets.sd) > 1
    @test !any(r["base"].baseline.fits.short)
end

@testset "refusals before any draw" begin
    f = BM_F
    calls = Ref(0)
    tick = rng -> (calls[] += 1; identity)
    go(sc...) = bm_msg(() -> bm_run(sc...))
    @test go(bm_sc("a", f.user, MCSpec(baseline = f, dyn = rng -> f.user))) == "baseline Monte \
        Carlo: spec.dyn replaces every scenario's options, the fitted baseline's among them; draw \
        with dyn_map, which maps each scenario's own"
    @test go(bm_sc("a", f.user, MCSpec(baseline = 1))) ==
          "baseline = Int64; give a BaselineFit or a ScenarioBaseline"
    # an undeclared difference from the fit, in the options or the dyn
    ml = ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0,
                      labour = LabourClosure(alpha = 0.2))
    sp = MCSpec(baseline = f, dyn_map = tick)
    @test go(bm_sc("a", f.user, sp), bm_sc("b", BM_POL, sp; opts = ml)) ==
          "scenario baseline: ModelOptions labour.alpha differ from the fit's; " * "the fit \
          holds on the model and options it was made on: make the scenario on them, or name \
          the fields the scenario changes on purpose in changes, and expect the targets to drift"
    @test startswith(go(bm_sc("a", _with(BM_POL; gov_income_elasticity = 0.2), sp)),
                     "scenario baseline: DynOptions gov_income_elasticity differ from the fit's")
    # a measuring scenario under refit draws measures per draw
    nf = _with(BM_DYN; nfa_interest = 0.02)
    sm = MCSpec(baseline = ScenarioBaseline(f; draw = :refit, changes = [:nfa_interest]),
                dyn_map = tick)
    @test go(bm_sc("a", f.user, sm), bm_sc("n", nf, sm)) == "baseline Monte Carlo: scenario n \
        measures, and under draw = :refit each draw's fit runs under its own measurement on the \
        drawn model; set measure = :draw"
    # under refit draws, a held scenario's build whose frame data differ is refused as ever
    ms = ModelOptions(skills = false, baseline_scale = true, payroll_tax = 0.0)
    sk = MCSpec(baseline = ScenarioBaseline(f; draw = :refit, changes = [:skills]),
                dyn_map = tick)
    @test startswith(go(bm_sc("a", f.user, sk), bm_sc("b", BM_POL, sk; opts = ms)),
                     "scenario baseline: the frame reads l0s, wk of this build otherwise")
    @test calls[] == 0
end

@testset "refit draws fewer than the workers: a note that some stand idle" begin
    sc = [MCScenario(name = "a", ndraws = 2), MCScenario(name = "b", ndraws = 3),
          MCScenario(name = "c", ndraws = 9)]
    bl = Dict(1 => (; draw = :refit), 2 => (; draw = :refit), 3 => (; draw = :held))
    @test _mc_idle_note(sc, bl, :workers, 4) == "run_scenarios: 3 refitted draws on 4 workers \
        under refit_on = :workers fit each draw serially on one worker and leave 1 idle; " * "\
        refit_on = :parent fits the draws one by one, each fit's runs on every worker"
    @test all(isnothing, (_mc_idle_note(sc, bl, :parent, 4), _mc_idle_note(sc, bl, :workers, 3),
                          _mc_idle_note(sc, bl, :workers, 1),
                          _mc_idle_note(sc, Dict(3 => (; draw = :held)), :workers, 4)))
end

# Opt-in: spins up worker processes. JLMACRO_TEST_DISTRIBUTED=1.
if get(ENV, "JLMACRO_TEST_DISTRIBUTED", "") == "1"
    @testset "held draws on a baseline: distributed matches serial" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        s1 = MCSpec(elasticities = BM_KL, baseline = BM_F)
        sc = [bm_sc("base", BM_F.user, s1), bm_sc("pol", BM_POL, s1)]
        s = run_scenarios(BM_D, sc; nworkers = 1, seed = 4, license = lic)
        p = bm_cost(() -> run_scenarios(BM_D, sc; nworkers = 2, seed = 4, license = lic),
                    "held, 2 workers")
        @test all(k -> bm_same(s[k], p[k]), keys(s))
    end

    @testset "refit draws on a baseline: distributed matches serial" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        sc = [bm_sc("base", BM_F.user, BM_RH), bm_sc("pol", BM_POL, BM_RH)]
        s = run_scenarios(BM_D, sc; nworkers = 1, seed = 4, license = lic)
        p = bm_cost(() -> run_scenarios(BM_D, sc; nworkers = 2, seed = 4, license = lic),
                    "refit, 2 workers")
        @test all(k -> bm_same(s[k], p[k]), keys(s))
    end

    @testset "refit draws, their scenarios spread on the workers: distributed matches serial" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        p = bm_cost(() -> run_scenarios(BM_D, BM_R3; nworkers = 2, seed = 1, license = lic,
                                        refit_on = :parent, scenarios_on = :workers),
                    "refit, scenarios spread, 2 workers")
        @test all(k -> bm_same(BM_OUT3[k], p[k]), keys(BM_OUT3))
        # every process drops the builds it kept for the run
        @test all(w -> remotecall_fetch(() -> isempty(Main._MC_SPREAD), w), workers())
    end

    @testset "refit draws over two builds: distributed matches serial" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        p = bm_cost(() -> run_scenarios(BM_D, collect(MCScenario, bm_two(BM_SP2)); nworkers = 2,
                                        seed = 1, license = lic), "refit, another build, 2 workers")
        @test all(k -> bm_same(BM_OUT2[k], p[k]), keys(p))
    end

    @testset "refit draws fewer than real workers: the idle note, by refit_on and draws" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        idle(n, on) = first(Test.collect_test_logs() do
            run_scenarios(BM_D, [bm_sc("base", BM_F.user, BM_RH; n)]; nworkers = 2, seed = 4,
                          license = lic, refit_on = on)
        end)
        notes(logs) = [m for m in (string(l.message) for l in logs
                                   if l.level == Test.Logging.Info)
                       if occursin("refitted draws on", m)]
        @test notes(idle(1, :workers)) == ["run_scenarios: 1 refitted draws on 2 workers under \
            refit_on = :workers fit each draw serially on one worker and leave 1 idle; " * "\
            refit_on = :parent fits the draws one by one, each fit's runs on every worker"]
        @test isempty(notes(idle(1, :parent)))
        @test isempty(notes(idle(2, :workers)))
    end
end

show(stdout, BM_COST; allrows = true, summary = false, eltypes = false)
println()
show(stdout, BM_GAPS; allrows = true, summary = false, eltypes = false)
println()
for k in ("base", "pol_r")
    show(stdout, BM_OUT3[k].baseline.fits; summary = false, eltypes = false)
    println()
end
