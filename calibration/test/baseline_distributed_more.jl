@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(dv_pair) || include(joinpath(@__DIR__, "baseline_distributed_setup.jl"))
@isdefined(DV_MM) || include(joinpath(@__DIR__, "baseline_distributed_fit_setup.jl"))

# runs that refuse or stop inside a fit, made ahead: the failures the serial fit meets

"World product, raising by `stop` in a run whose last period passes `edge`."
dv_edge(stop, edge) = readout(let s = stop, e = edge
    res -> (g = collect(res.agg.gdp); g[end] > e && s(); g)
end, "world gdp, guarded")
const DV_YW = dv_targets(DV_I1, [dv_edge(() -> nothing, Inf)], [0.012, -0.007, 0.004])[1].values
"The forward-Jacobian fit beside world product guarded at `edge` by `stop`, its sd wide."
dv_edged(stop, edge) = BaselineSpec(instruments = DV_I1, uncertainty = :none,
    targets = [DV_T1; Target(readout = dv_edge(stop, edge), periods = 2:4, values = DV_YW,
                             sd = 1.0)])
# past the solution's last-period product two trials overshoot; above the start every column does
const DV_PAST, DV_ABOVE = 1.00153, 1.0 + 1e-9
const DV_REFUSES, DV_STOPS = () -> refuse("past the edge"), () -> stop_run("past the edge")

"The cases: name, spec, build, options, start."
const DV_EDGES = [
    ("trials whose runs refuse", dv_edged(DV_REFUSES, DV_PAST), DV_MM, DV_DYN, nothing),
    ("trials whose runs stop", dv_edged(DV_STOPS, DV_PAST), DV_MM, DV_DYN, nothing),
    ("columns whose runs refuse", dv_edged(DV_REFUSES, DV_ABOVE), DV_MM, DV_DYN, nothing),
    ("columns whose runs stop", dv_edged(DV_STOPS, DV_ABOVE), DV_MM, DV_DYN, nothing),
    ("drivers that refuse whatever the parameters",
     BaselineSpec(instruments = DV_I1, targets = DV_T1, uncertainty = :none), DV_MM,
     dynoff(n_periods = 4, phil = (s, t) -> t == 3 ? refuse("past the edge") : 1.0), nothing)]

@testset "made ahead in this process: $name" for (name, sp, mm, dy, st) in DV_EDGES
    f, g, ls, ld = dv_pair(name, sp, mm, dy; start = st)
    dv_check(f, g, ls, ld)
    if startswith(name, "trials whose runs")
        # the two overshooting trials fail, and the fit goes on past them
        @test count(isnan, f.trace.objective) == 2 && f.status === :converged && f.met
    elseif startswith(name, "drivers")
        # refused before any trial, as serially
        @test f isa String && occursin("past the edge", f)
    else
        @test startswith(f, "fit_baseline falls short: the solver stalls after 2 Jacobians, no \
            step gaining at any damping")
    end
end

# Monte Carlo refitted per draw: two sets drawing the model alike share each draw's fit
const DV_MO = ModelOptions(skills = true, baseline_scale = true)
# free in both regions, as many parameters as targets: met in every draw
const DV_IF = [Instrument(driver = :phil, region = r, across = :common, profile = :free,
                          prior_sd = 10.0) for r in (DV_A, DV_B)]
const DV_F = fit_baseline(BaselineSpec(instruments = DV_IF, uncertainty = :none,
                                       targets = dv_targets(DV_IF, [DV_GA, DV_GB],
                                                            [0.01, 0.012, 0.011, -0.005, 0.006,
                                                             -0.004])), DV_MM, DV_DYN)
const DV_KL = Dict{Symbol,Function}(:SIGMA_KL => rng -> 0.3 + rand(rng))
dv_set(kl = DV_KL) = MCSpec(elasticities = kl, baseline = ScenarioBaseline(DV_F; draw = :refit))
dv_sc(name, spec) = MCScenario(name = name, opts = DV_MO, dyn = DV_F.user, spec = spec, ndraws = 2)
"The fits table less its sharing columns."
dv_fits(r) = select(r.baseline.fits, Not([:shared, :from]))
const DV_KL2 = Dict{Symbol,Function}(:SIGMA_KL => rng -> 0.4 + rand(rng))
const DV_SETS = [dv_sc("a", dv_set()), dv_sc("b", dv_set()), dv_sc("c", dv_set(DV_KL2))]

@testset "two sets drawing alike share each draw's fit; a set drawing otherwise does not" begin
    r = run_scenarios(DV_D, DV_SETS; seed = 1)
    fa, fb, fc = (r[k].baseline.fits for k in ("a", "b", "c"))
    @test !any(fa.shared) && all(fb.shared) && fb.from == ["a", "a"] && !any(fc.shared)
    @test all(fa.converged) && all(fa.met) && all(fc.converged) && all(fc.met)
    # the set alone fits each draw itself, to the same fit bit for bit
    b = run_scenarios(DV_D, [DV_SETS[2]]; seed = 1)["b"]
    @test !any(b.baseline.fits.shared) && isequal(dv_fits(b), dv_fits(r["b"]))
    @test isequal(b.draws, r["b"].draws) && isequal(b.baseline.readouts, r["b"].baseline.readouts)
    @test isequal(r["a"].baseline.readouts, r["b"].baseline.readouts)
    @test dv_msg(() -> run_scenarios(DV_D, DV_SETS; refit_on = :here)) == "refit_on = :here; pick \
        :workers, which deals whole draws, or :parent, which fits each draw here with its runs on \
        workers, the faster where draws are few against workers"
end

# Opt-in: spins up worker processes. JLMACRO_TEST_DISTRIBUTED=1.
if get(ENV, "JLMACRO_TEST_DISTRIBUTED", "") == "1"
    @testset "on two workers: $name" for (name, sp, mm, dy, st) in DV_EDGES
        f, g, ls, ld = dv_pair(name, sp, mm, dy; how = :workers, nworkers = 2, start = st)
        dv_check(f, g, ls, ld; workers = 2)
    end

    @testset "sets sharing fits on two workers: the serial results, the note once" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        s = run_scenarios(DV_D, DV_SETS; seed = 1)
        p = test_warns(() -> run_scenarios(DV_D, DV_SETS; nworkers = 2, seed = 1, license = lic);
                       allow = AUTO_EMISSIONS[1:1])
        @test all(k -> isequal(s[k].draws, p[k].draws) &&
                       isequal(s[k].baseline, p[k].baseline), keys(s))
        # each draw fitted here, its runs on the workers
        o = run_scenarios(DV_D, DV_SETS; nworkers = 2, seed = 1, license = lic, refit_on = :parent)
        @test all(k -> isequal(s[k].draws, o[k].draws) &&
                       isequal(s[k].baseline, o[k].baseline), keys(s))
        sp = _bs_spec(DV_F.design.spec; evaluation = :distributed)
        fd = _bs_with(DV_F; design = _bd_with(DV_F.design; spec = sp))
        sd = [dv_sc(n, MCSpec(elasticities = DV_KL, baseline = ScenarioBaseline(fd; draw = :refit)))
              for n in ("a", "b")]
        q = test_warns(() -> run_scenarios(DV_D, sd; nworkers = 2, seed = 1, license = lic),
                       (:info, dv_whole("run_scenarios: the per-draw fits of a, b run \
                       serially, each on its draw's worker; evaluation = :distributed serves a \
                       fit run alone"));
                       allow = AUTO_EMISSIONS[1:1], min_level = Test.Logging.Info)
        @test isequal(q["a"].baseline.readouts, s["a"].baseline.readouts)
    end

    @testset "a group's refits side by side, a worker each: the serial fits, logs in turn" begin
        sp = BaselineSpec(instruments = DV_I1, targets = DV_T1, uncertainty = :none,
                          on_miss = :report, evaluation = :distributed, nworkers = 2)
        use = ScenarioBaseline(fit_baseline(sp, DV_MM, DV_DYN); scenario = :refit)
        sc = [(n, dynoff(n_periods = 4, phil = (s, t) -> 1.0 + a * t))
              for (n, a) in (("a", 0.001), ("b", 0.002), ("c", 0.003))]
        here(f) = task_local_storage(f, _DV_HERE, true)
        ls, s = Test.collect_test_logs(() -> here(() -> baseline_group(use, DV_MM, sc)))
        t = time()
        lp, p = Test.collect_test_logs(() -> baseline_group(use, DV_MM, sc))
        push!(DV_COST, ("three refits side by side", 0, 0.0, round(time() - t; digits = 1)))
        @test first.(s.scenarios) == first.(p.scenarios) == ["a", "b", "c"]
        @test all(n -> dv_eq(s.fits[n], p.fits[n]), ["a", "b", "c"])
        @test all(dv_eq(x[2], y[2]) for (x, y) in zip(s.scenarios, p.scenarios))
        @test dv_logs(ls) == dv_logs(lp) && !isempty(lp)
        @test all(n -> p.fits[n].distributed.worker in workers(), ["a", "b", "c"])
        @test sort(unique([p.fits[n].distributed.worker for n in ("a", "b", "c")])) ==
              sort(workers()[1:2])
        # an error raised here, in turn, after the logs of the refits before it
        bad = ("bad", dynoff(n_periods = 4, phil = (s, t) -> t == 3 ? refuse("past the edge") :
                                                              1.0))
        go() = dv_msg(() -> baseline_group(use, DV_MM, [sc[1], bad, sc[2]]))
        lm, m = Test.collect_test_logs(() -> here(go))
        lq, q = Test.collect_test_logs(go)
        @test m !== nothing && q == m && dv_logs(lq) == dv_logs(lm) && !isempty(lq)
    end
end

show(stdout, DV_COST; allrows = true, summary = false, eltypes = false)
println()
