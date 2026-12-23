# scenarios and Monte Carlo on other instruments' fits: baseline_mc_cases, baseline_mc_closures

@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const BC_COST = DataFrame(case = String[], what = String[], runs = Int[], seconds = Float64[])
const BC_INDEX = (:scale, :scale_pop, :kref)
const BC_KL = Dict{Symbol,Function}(:SIGMA_KL => rng -> 0.3 + rand(rng))

"A spec of exact targets: each readout of `ros` over periods 2:T, read from a run at p."
function bc_spec(ins, ros, p, mm, dyn; kw...)
    T = dyn.n_periods
    sp(tg) = BaselineSpec(; instruments = collect(Instrument, ins), targets = tg,
                          uncertainty = :none, kw...)
    ds = baseline_design(sp([Target(readout = ro, periods = 2:T, values = 1.0) for ro in ros]),
                         mm, dyn)
    m = baseline_measurements(ds, mm, dyn, p) === nothing ? nothing :
        baseline_record(ds, mm, dyn, p)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m),
                      mm, dyn)
    return sp([Target(readout = ro, periods = 2:T, values = y[(T - 1) * (i - 1) .+ (1:(T - 1))])
               for (i, ro) in enumerate(ros)])
end

"f's value, its runs and wall time entered under `case` and `what`."
function bc_cost(f, case, what; runs = x -> x.evaluations)
    t = time()
    x = f()
    push!(BC_COST, (case, what, runs(x), round(time() - t; digits = 1)))
    return x
end

"Every instrumented path of the fit and every scale index of `w`, periods 1:T."
function bc_paths(w, f, mm)
    T, R = f.design.n_periods, mm.d.regions
    return [[getfield(w, fl)(k..., t) for (fl, k) in f.design.paths for t in 1:T];
            [getfield(w, fl)(r, t) for fl in BC_INDEX for r in R for t in 1:T];
            [w.scale_external(t) for t in 1:T]]
end

"The fit's runs over every per-draw fit of a result."
bc_runs(r) = sum(r.baseline.fits.evaluations)

"Held and refitted scenarios, groups, Monte Carlo on fit `f` of `mm` (`d`, `o`) under p1, p2."
function bc_accept(name, f, d, o, mm, p1, p2; draws = (elasticities = BC_KL,), measure = :scenario,
                   logs = ())
    T = f.design.n_periods
    @test f.status === :converged && f.met && all(f.targets.exact)
    # held paths identical across a group of two policies
    g = baseline_group(f, mm, [("p1", p1), ("p2", p2)])
    a, b = last.(g.scenarios)
    @test bc_paths(a, f, mm) == bc_paths(b, f, mm) == bc_paths(apply_baseline(f, mm, p1), f, mm)
    # the held baseline gives the fit's fitted values back, bit for bit
    w = apply_baseline(f, mm, f.user)
    @test bc_paths(w, f, mm) == bc_paths(f.dyn, f, mm)
    @test baseline_read(f.design, run_dynamics(deepcopy(mm), w; measured = f.measured), mm,
                        f.user) == f.targets.fitted
    # a refit under the first policy meets every exact row
    r = bc_cost(() -> refit_baseline(f, mm, p1), name, "refit, policy")
    @test r.status === :converged && r.met && all(r.targets.met)
    @test all(r.reference.targets.equal)
    # Monte Carlo drawing nothing on the held baseline: the fitted values, 0.0 measured
    sc(n, dy, sp) = MCScenario(name = n, opts = o, dyn = dy, spec = sp, ndraws = 2)
    run(sp) = test_warns(() -> run_scenarios(d, [sc("base", f.user, sp), sc("pol", p1, sp)];
                                             seed = 1), logs...; allow = AUTO_EMISSIONS)
    h = bc_cost(() -> run(MCSpec(baseline = f)), name, "held draws, nothing drawn";
                runs = x -> 0)
    @test h["base"].baseline.readouts == repeat(f.targets.fitted', 2)
    @test h["base"].n_ok == h["pol"].n_ok == 2 && isempty(h["base"].baseline.dropped)
    # refitted per draw: every draw's fit met, the held policy on it, the pair kept
    sp = MCSpec(; draws..., measure, baseline = ScenarioBaseline(f; draw = :refit))
    x = bc_cost(() -> run(sp), name, "refit draws, 2 x 2"; runs = x -> bc_runs(x["base"]))
    bb = x["base"].baseline
    @test bb.fits.draw == [1, 2] && all(bb.fits.converged) && all(bb.fits.met) &&
          isempty(bb.dropped) && isempty(x["pol"].baseline.dropped)
    @test isequal(x["pol"].baseline.fits, bb.fits)
    @test all(<=(1), mc_drift(x["base"]).worst_sd)
    @test x["base"].n_ok == x["pol"].n_ok == 2
    e = mc_effect(x["pol"], x["base"]; vars = [:gdp])
    @test e.n == fill(2, T) && e.gdp_mean[1] == 0
    return (; r, h, x)
end

const BC_D = load_data(datadir("example_small"))
const BC_A, BC_B = BC_D.regions[1], BC_D.regions[2]
const BC_G = [readout(:regional, :gdp; region = r) for r in (BC_A, BC_B)]
"A capital productivity shock from period 2 in region r's sectors."
bc_pol(dy, r, v = 0.97) = _with(dy; phik = (s, t) -> t >= 2 && startswith(s, r) ? v : 1.0)

const BC_O = ModelOptions(skills = true, baseline_scale = true)
const BC_MM = build(BC_D, BC_O)
const BC_DYN = dynoff(n_periods = 3)
