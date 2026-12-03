@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "montecarlo serial driver" begin
    d = load_data(datadir("small_one_region"))
    dyn = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0)
    rspec = MCSpec(
        labour = rng -> real_wage_curve(beta = 0.05 + 0.15rand(rng)),
        elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + 1.5rand(rng)),
        dyn = rng -> (e = 0.1 + 0.2rand(rng);
                      dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? e : 0.0)))
    r1 = run_montecarlo(d, ModelOptions(), dyn, rspec, 4; seed = 1)
    r2 = run_montecarlo(d, ModelOptions(), dyn, rspec, 4; seed = 1)
    # Per-draw seeding is reproducible; the tolerance absorbs PATH residual noise.
    same(a, b) = all(((isnan(x) && isnan(y)) || isapprox(x, y; rtol = 1e-6))
                     for (x, y) in zip(a, b))
    @test same(r1.draws[:gdp], r2.draws[:gdp])
    @test same(r1.draws[:consumption], r2.draws[:consumption])
    @test r1.n_ok + r1.n_truncated + r1.n_failed == 4    # every draw accounted for
    # a draw outside the closure's ranges is refused alone, and in every draw it is the spec's
    bad_lab = MCSpec(labour = rng -> LabourClosure(alpha = 2.0))
    @test_throws r"every draw of scenario .* is refused.*labour alpha" run_montecarlo(d,
        ModelOptions(), dyn, bad_lab, 2; seed = 1)
    c = sum(rand(MersenneTwister(hash((1, i)))) for i in 1:2) / 2
    half = MCSpec(labour = rng -> rand(rng) < c ? LabourClosure(alpha = 2.0) :
                                  real_wage_curve(beta = 0.1))
    rf = @test_logs (:warn, r"^1 of 2 draws of scenario scenario are refused, draw \d+ with: labour alpha") run_montecarlo(
        d, ModelOptions(), dyn, half, 2; seed = 1)
    @test rf.n_failed == 1 && rf.n_ok + rf.n_truncated == 1
    # an error that is neither a refusal nor a failed draw is the code's, and stops the run
    @test_throws MethodError run_montecarlo(d, ModelOptions(), dyn,
        MCSpec(dyn = rng -> dynoff(n_periods = 3, phil = (s, t) -> t == 2 ? "x" : 1.0)), 1)
    # the recorded set follows run_dynamics, and both selectors are honoured
    @test issubset([:investment, :co2], keys(r1.draws))
    @test issubset(["investment_mean", "exports_q95"],
                   names(test_warns(() -> mc_bands(r1), r"^band undefined on a zero base: co2$")))
    @test names(mc_bands(r1; vars = [:gdp], probs = (0.1, 0.9))) ==
          ["period", "n", "gdp_mean", "gdp_q10", "gdp_q90"]
    @test mc_bands(r1).n == [4, 4, 4]
    # ev is a deviation already, so it differences, and the suffix says the units differ
    @test "ev_abs_mean" in names(mc_bands(r1)) && "ev_mean" ∉ names(mc_bands(r1))
    @test all(!isnan, mc_bands(r1).ev_abs_mean)
    @test mc_bands(r1; deviations = ()).ev_mean != mc_bands(r1).ev_abs_mean

    # `against` bands every draw on one reference path; unsampled draws sit on it
    flat = run_montecarlo(d, ModelOptions(), dyn, MCSpec(), 2; seed = 4)
    base = run_dynamics(build(d, ModelOptions()), dyn)
    @test all(isapprox(v, 0; atol = 1e-6)
              for v in mc_bands(flat; vars = [:gdp], against = base.agg).gdp_mean)

    # the regional frame bands every region, on the same draws and the same n
    rb = mc_bands(r1; frame = :regional)
    @test size(r1.regional[:cpi]) == (4, 3, length(d.regions))
    @test unique(rb.region) == d.regions && nrow(rb) == 3 * length(d.regions)
    @test issubset(["cpi_mean", "unemployment_pp_q95", "debt_abs_mean"], names(rb))
    @test "debt_mean" ∉ names(rb)          # a stock accumulated from zero differences
    # the rate differences in points, which is not its ratio band
    @test mc_bands(r1; frame = :regional, deviations = ()).unemployment_mean !=
          rb.unemployment_pp_mean
    @test rb.n == repeat([4, 4, 4], length(d.regions))

    mktempdir() do dir
        write_mc(dir, "x", mc_bands(r1))
        write_mc(dir, "x", rb; frame = :regional)
        @test isfile(joinpath(dir, "x_mc.arrow"))
        @test "ev_abs_mean" in names(DataFrame(Arrow.Table(joinpath(dir, "x_mc.arrow"))))
        @test "region" in names(DataFrame(Arrow.Table(joinpath(dir, "x_mcreg.arrow"))))
    end

    none = MCResult(Dict{Symbol,Matrix{Float64}}(), Dict{Symbol,Array{Float64,3}}(),
                    String[], Dict{Symbol,Array{Float64,3}}(), String[], DataFrame(), 0,
                    MCSpec(), 0, 0, 4)
    @test nrow(mc_bands(none)) == 0 && nrow(mc_effect(none, none)) == 0
    @test nrow(mc_bands(none; frame = :regional)) == 0
    @test nrow(mc_bands(none; frame = :skill)) == 0 && nrow(mc_bands(r1; frame = :skill)) == 0
    @test_throws Refusal mc_bands(r1; frame = :sectoral)

    # a spec that is wrong is wrong for every draw, so it surfaces instead of counting
    bad = MCSpec(elasticities = Dict{Symbol,Function}(:NOT_AN_ELASTICITY => rng -> 2.0))
    @test_throws Exception run_montecarlo(d, ModelOptions(), dyn, bad, 3; seed = 1)
    b = Dict(:SIGMA_KL => ([0.1, 0.2], [0.3, 0.4], [0.5, 0.9]))
    f = elasticity_bands(b)[:SIGMA_KL]
    @test f(MersenneTwister(1)) ≈ _band_q.(rand(MersenneTwister(1)), b[:SIGMA_KL]...)
    g = elasticity_bands(b; correlation = :independent)[:SIGMA_KL]
    @test g(MersenneTwister(1)) ≈ _band_q.(rand(MersenneTwister(1), 2), b[:SIGMA_KL]...)
    @test _band_q(0.5, 0.1, 0.3, 0.5) == 0.3 && _band_q(0.0, 0.1, 0.3, 0.5) == 0.1
    @test _band_q(1.0, 0.1, 0.3, 0.5) == 0.5 && _band_q(0.7, 0.2, 0.2, 0.2) == 0.2
    @test _band_q(0.5, 0.2, 0.4, 0.9) == 0.4 && _band_q(0.25, 0.2, 0.4, 0.9) ≈ 0.3   # asymmetric
    @test _band_q(0.75, 0.2, 0.4, 0.9) ≈ 0.65
    @test_throws Refusal elasticity_bands(b; correlation = :nope)
    mv = build(d, ModelOptions(esub_ne = :ces))   # so ESUB_CES acts
    set_elasticity!(mv, :ESUB_CES, collect(1.0:length(d.sectors)))
    @test value(mv.m[:ESUB_CES][d.sectors[end]]) == length(d.sectors)
    @test_throws Refusal set_elasticity!(mv, :ESUB_CES, [1.0])
    @test_throws Refusal set_elasticity!(mv, :ESUB_C, ones(length(d.sectors)))
    both = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 2.0),
                  elasticity_multipliers = Dict{Symbol,Function}(:ESUB_X => rng -> 1.0))
    @test_throws Refusal run_montecarlo(d, ModelOptions(), dyn, both, 1; seed = 1)
    # the import pair's elasticity is a parameter, so a draw reaches it
    shk = dynoff(n_periods = 2, pwm = (s, t) -> t >= 2 ? 1.05 : 1.0)
    imx = MCSpec(elasticity_multipliers =
                     Dict{Symbol,Function}(:ESUB_IMP => rng -> 0.5 + rand(rng)))
    ri = run_montecarlo(d, ModelOptions(esub_imp = 2.0), shk, imx, 2; seed = 1)
    @test ri.n_ok == 2 && any(ri.sectoral[ri.sectoral.period .== 2, :output_std] .> 0)

    opts = ModelOptions(labour = real_wage_curve(beta = 0.1))
    # the two draws' ur0 split at the midpoint of their second uniforms
    cu = sum((r = MersenneTwister(hash((3, i))); rand(r); rand(r)) for i in 1:2) / 2
    lw = rng -> LabourClosure(beta = 0.05 + 0.15rand(rng), sigma = 1,
                              ur0 = rand(rng) < cu ? 0.04 : 0.07)
    ru = run_montecarlo(d, opts, dyn, MCSpec(labour = lw), 2; seed = 3)
    # driver must not mutate the caller's closure, though a drawn ur0 builds afresh
    @test opts.labour.beta == 0.1 && opts.labour.ur0 == UR0_DEFAULT
    bu = [(r = MersenneTwister(hash((3, i))); (0.05 + 0.15rand(r), rand(r) < cu ? 0.04 : 0.07))
          for i in 1:2]
    @test ru.n_ok == 2 && abs(bu[1][2] - bu[2][2]) > 0.005
    # each draw opens on its own ur0, and solves as a fresh build of its closure
    @test ru.regional[:unemployment][:, 1, :] ≈ repeat(last.(bu), 1, length(d.regions)) atol = 1e-7
    lb = LabourClosure(beta = bu[1][1], sigma = 1, ur0 = bu[1][2])
    @test ru.draws[:gdp][1, :] ≈
          run_dynamics(build(d, ModelOptions(labour = lb)), dyn).agg.gdp rtol = 1e-6
    @test_throws r"every draw .* refused.*ur0 must lie" run_montecarlo(d, opts, dyn,
        MCSpec(labour = rng -> LabourClosure(ur0 = 1 + rand(rng))), 1)
end

@testset "run_scenarios serial (grouped multi-scenario)" begin
    d = load_data(datadir("small_one_region"))
    shock = (r, t) -> t == 2 ? 0.2 : 0.0
    sc = [
        MCScenario(name = "base", opts = ruleopts(), dyn = dynoff(n_periods = 3), ndraws = 3),
        MCScenario(name = "shock", opts = ruleopts(),
            dyn = dynoff(n_periods = 3, epsilon = shock, closure = Dict(d.regions[1] => :scarred)),
            spec = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng))),
            ndraws = 3),
        MCScenario(name = "klems", opts = ModelOptions(production = :klems, skills = true),
            dyn = dynoff(n_periods = 3), ndraws = 2),
    ]
    gids, reps = _group_scenarios(d, sc)
    @test gids == [1, 1, 2]        # base and shock share a build, klems distinct
    # options are grouped as resolved, so a defaulted option shares the build it resolves to
    rs = [MCScenario(name = n, opts = o, dyn = dynoff(n_periods = 3), ndraws = 1)
          for (n, o) in (("a", ModelOptions()), ("b", resolve_options(d, ModelOptions())),
                         ("c", ModelOptions(armington = :cell)))]
    @test first(_group_scenarios(d, rs)) == [1, 1, 2]
    res = run_scenarios(d, sc; seed = 5)
    @test Set(keys(res)) == Set(["base", "shock", "klems"])
    @test size(res["klems"].draws[:gdp]) == (2, 3)
    @test all(res[k].n_ok + res[k].n_truncated + res[k].n_failed == n
              for (k, n) in (("base", 3), ("shock", 3), ("klems", 2)))
    # base samples nothing, so its draws repeat
    @test all(res["base"].draws[:gdp][1, 3] ≈ res["base"].draws[:gdp][k, 3] for k in 2:3)
end

@testset "draws pair across scenarios" begin
    d = load_data(datadir("small_one_region"))
    spec = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng)))
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0,
                 closure = Dict(d.regions[1] => :scarred))
    b = MCScenario(name = "b", opts = ruleopts(), dyn = shk, spec = spec, ndraws = 3)
    both = run_scenarios(d, [MCScenario(name = "a", opts = ruleopts(), dyn = shk, spec = spec,
                                        ndraws = 3), b];
                         seed = 11)
    alone = run_scenarios(d, [b]; seed = 11)
    # the draw must not depend on the scenario's position, else mc_effect is unpaired
    @test all(isapprox(x, y; rtol = 1e-6)
              for (x, y) in zip(both["b"].draws[:consumption], alone["b"].draws[:consumption]))
    # and the drawn elasticity must bite, else the check above holds vacuously
    @test length(unique(round.(both["b"].draws[:consumption][:, 3], digits = 8))) == 3
    eff = mc_effect(both["a"], both["b"])
    @test all(isnan(v) || abs(v) < 1e-6 for c in names(eff)[3:end] for v in eff[!, c])
    # the same pairing region by region, the region column apart
    reff = mc_effect(both["a"], both["b"]; frame = :regional)
    @test unique(reff.region) == d.regions
    @test all(isnan(v) || abs(v) < 1e-6 for c in names(reff)[4:end] for v in reff[!, c])

    two = run_montecarlo(d, ruleopts(), shk, spec, 2; seed = 11)
    @test_throws Refusal mc_effect(both["a"], two)          # unequal ndraws
    other = run_montecarlo(d, ruleopts(), shk, spec, 3; seed = 12)
    @test_throws Refusal mc_effect(both["a"], other)        # unpaired seed
end

# Opt-in: spins up worker processes. JLMACRO_TEST_DISTRIBUTED=1.
if get(ENV, "JLMACRO_TEST_DISTRIBUTED", "") == "1"
    @testset "montecarlo distributed matches serial" begin
        d = load_data(datadir("small_one_region"))
        dyn = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0)
        spec = MCSpec(labour = rng -> real_wage_curve(beta = 0.05 + 0.15rand(rng)),
            elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + 1.5rand(rng)))
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        s = run_montecarlo(d, ModelOptions(), dyn, spec, 6; nworkers = 1, seed = 7, license = lic)
        p = run_montecarlo(d, ModelOptions(), dyn, spec, 6; nworkers = 2, seed = 7, license = lic)
        same(a, b) = all(((isnan(x) && isnan(y)) || isapprox(x, y; rtol = 1e-6))
                         for (x, y) in zip(a, b))
        @test same(s.draws[:gdp], p.draws[:gdp])
        @test same(s.draws[:consumption], p.draws[:consumption])
        @test (s.n_ok, s.n_truncated, s.n_failed) == (p.n_ok, p.n_truncated, p.n_failed)
    end

    @testset "run_scenarios distributed matches serial" begin
        d = load_data(datadir("small_one_region"))
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        shk = (r, t) -> t == 2 ? 0.2 : 0.0
        sc = [
            MCScenario(name = "base", dyn = dynoff(n_periods = 3), ndraws = 5),
            MCScenario(name = "shock", dyn = dynoff(n_periods = 3, epsilon = shk),
                spec = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng))),
                ndraws = 5),
            MCScenario(name = "klems", opts = ModelOptions(production = :klems, skills = true),
                dyn = dynoff(n_periods = 3), ndraws = 4),
        ]
        s = run_scenarios(d, sc; nworkers = 1, seed = 4, license = lic)
        p = run_scenarios(d, sc; nworkers = 2, seed = 4, license = lic)
        same(a, b) = all(((isnan(x) && isnan(y)) || isapprox(x, y; rtol = 1e-6))
                         for (x, y) in zip(a, b))
        for k in keys(s)
            @test same(s[k].draws[:gdp], p[k].draws[:gdp])
            @test same(s[k].draws[:consumption], p[k].draws[:consumption])
            @test (s[k].n_ok, s[k].n_truncated, s[k].n_failed) ==
                  (p[k].n_ok, p[k].n_truncated, p[k].n_failed)
        end
    end
end

@testset "run_group + compare_to_baseline" begin
    d = load_data(datadir("example_small"))
    out = run_group(d, ruleopts(),
        [("baseline", dynoff(n_periods = 4, agg_units = :level)),
         ("shock", cons_shock(d; agg_units = :level)),
         ("legacy", dynoff(n_periods = 4))])
    cmp = compare_to_baseline(out["shock"], out["baseline"])
    @test names(cmp) == ["period", "gdp", "consumption", "government", "investment",
                         "inventories_abs", "exports", "imports", "co2", "ev_abs"]
    @test cmp.gdp[1] ≈ 0.0 atol = 1e-8
    @test cmp.gdp[3] < 0.0
    @test !isnan(cmp.ev_abs[3]) && cmp.ev_abs[3] != 0   # ratioing ev would be NaN here
    # the default normalises each run by its own base, so there is no ratio to take
    @test_throws Refusal compare_to_baseline(out["legacy"], out["baseline"])
    # the regional frame is in levels either way, so it is compared under any units
    @test compare_to_baseline(out["legacy"], out["baseline"];
                              frame = :regional).gdp[3] ≈ 0 atol = 1e-12
end

@testset "run_group effect frames against a named reference" begin
    d = load_data(datadir("example_small"))
    R = length(d.regions)
    opts = ModelOptions(labour = real_wage_curve())
    shock = dynoff(n_periods = 4, agg_units = :level,
                   epsilon = (r, t) -> (r == d.regions[1] && t >= 2) ? 0.2 : 0.0)
    scen = [("baseline", dynoff(n_periods = 4, agg_units = :level)), ("shock", shock)]
    mktempdir() do dir
        out = run_group(d, opts, scen; reference = "baseline", resultsdir = dir)
        rd(f) = DataFrame(Arrow.Table(joinpath(dir, f)))
        b, s = out["baseline"], out["shock"]
        eff = rd("shock_effect_agg.arrow")
        # a level is a ratio less one, a deviation a difference, the reference is recorded
        @test isapprox(eff.gdp, s.agg.gdp ./ b.agg.gdp .- 1; atol = 1e-12)
        @test abs(eff.gdp[3]) > 1e-4
        @test isapprox(eff.ev_abs, s.agg.ev .- b.agg.ev; atol = 1e-12)
        @test all(eff.reference .== "baseline")
        @test !isfile(joinpath(dir, "baseline_effect_agg.arrow"))
        reff = rd("shock_effect_regional.arrow")
        @test unique(reff.region) == d.regions && nrow(reff) == 4R
        rows(df, r) = df[df.region .== r, :]
        for r in d.regions
            e, sr, br = rows(reff, r), rows(s.regional, r), rows(b.regional, r)
            @test isapprox(e.gdp, sr.gdp ./ br.gdp .- 1; atol = 1e-12)
            @test br.unemployment[3] ∉ (0, 1)
            @test e.unemployment_pp[3] ≈ sr.unemployment[3] - br.unemployment[3]
            r == d.regions[1] && @test sr.unemployment[3] != br.unemployment[3]
            @test sr.unemployment[3] == br.unemployment[3] || !isapprox(e.unemployment_pp[3],
                            sr.unemployment[3] / br.unemployment[3] - 1; rtol = 1e-3)
        end
        # the shocked region's effect is its own, not region 1's repeated
        @test rows(reff, d.regions[1]).gdp[3] != rows(reff, d.regions[2]).gdp[3]
    end
    # a Dict names each scenario's own reference, and :combined writes one file per frame
    mktempdir() do dir
        run_group(d, opts, scen; reference = Dict("shock" => "baseline"),
                  resultsdir = dir, layout = :combined)
        ea = DataFrame(Arrow.Table(joinpath(dir, "effect_agg.arrow")))
        @test unique(ea.scenario) == ["shock"] && all(ea.reference .== "baseline")
        @test nrow(ea) == 4 && !isfile(joinpath(dir, "shock_effect_agg.arrow"))
        @test isfile(joinpath(dir, "effect_regional.arrow"))
    end
    @test_throws Refusal run_group(d, opts, scen; reference = "nope")
    @test_throws Refusal run_group(d, opts, [("x_effect", dynoff(n_periods = 2))])
end

@testset "run_group :combined unions the status columns the runs measure" begin
    de = load_data(datadir("small_open"))
    y = DynOptions(n_periods = 3, debt_feedback = :path)
    scen = [("s", y), ("n", _with(y; debt_steer_offset = :none))]
    mktempdir() do dir
        out = run_group(de, ModelOptions(), scen; resultsdir = dir, frames = (:agg, :status),
                        layout = :combined)
        extra = ["steer_steps", "steer_gap", "steer_noise", "twin_status"]
        @test setdiff(names(out["s"].status), names(out["n"].status)) == extra
        st = DataFrame(Arrow.Table(joinpath(dir, "status.arrow")))
        @test nrow(st) == 6 && names(st) == ["scenario"; names(out["s"].status)]
        @test all(all(ismissing, st[st.scenario .== "n", c]) for c in extra)
        @test isequal(st[st.scenario .== "s", extra], out["s"].status[!, extra])
        @test nrow(DataFrame(Arrow.Table(joinpath(dir, "agg.arrow")))) == 6
        for (format, rd) in ((:csv, f -> CSV.read(f, DataFrame)),
                             (:arrow, f -> DataFrame(Arrow.Table(f))))
            write_results(dir, "u", (status = st,); format, frames = (:status,))
            u = rd(joinpath(dir, "u_status.$format"))
            @test names(u) == names(st) && all(ismissing, Matrix(u[u.scenario .== "n", extra]))
        end
        @test isequal(DataFrame(Arrow.Table(joinpath(dir, "u_status.arrow"))), st)
    end
end

@testset "the Armington band draws inside its bounds" begin
    d = load_data(datadir("example_big"))
    G = base_goods(d)
    ea(m, s) = [value(m.m[s][g, r]) for g in G, r in d.regions]
    opt(av) = ModelOptions(trade = :mrio, armington = :cell, armington_values = av)
    for av in (:mean, :product)
        mm = build(d, opt(av))
        a0, d0 = ea(mm, :ESUB_ARM), ea(mm, :ESUB_ARM_DM)
        lo, hi = av === :product ? (d.arm_sigma_m_lo, d.arm_sigma_m_hi) :
                 (fill(ESUB_ARM_LO, size(a0)), fill(ESUB_ARM_HI, size(a0)))
        for u in (0.0, 0.3, 0.8, 1.0)
            _arm_band!(mm, u)
            a = ea(mm, :ESUB_ARM)
            @test a ≈ 2 .* ea(mm, :ESUB_ARM_DM) rtol = 1e-14
            @test all(lo .* (1 - 1e-12) .<= a .<= hi .* (1 + 1e-12))
            u == 0.0 && @test a ≈ lo rtol = 1e-12
            u == 1.0 && @test a ≈ hi rtol = 1e-12
        end
        reset_model!(mm)
        @test ea(mm, :ESUB_ARM) == a0 && ea(mm, :ESUB_ARM_DM) == d0
    end
    dyn = dynoff(n_periods = 2, phil = (s, t) -> t == 2 && startswith(s, "RegionA") ? 0.95 : 1.0)
    mul = Dict{Symbol,Function}(:ESUB_ARM => rng -> 1.0)
    lev = Dict{Symbol,Function}(:ESUB_ARM_DM => rng -> 2.0)
    mc(o, s) = run_montecarlo(d, o, dyn, s, 1; seed = 2)
    @test_throws r"which the spec also draws" mc(opt(:mean),
        MCSpec(armington_band = :estimates, elasticity_multipliers = mul))
    @test_throws r"which the spec also draws" mc(opt(:mean),
        MCSpec(armington_band = :estimates, elasticities = lev))
    @test_throws Refusal mc(opt(:mean), MCSpec(armington_band = :nope))
    @test_throws r"builds no origin nest" mc(ModelOptions(trade = :mrio, armington = :none,
        public_agents = :regional), MCSpec(armington_band = :estimates))
    @test_throws r"builds no origin nest" resolve_options(d, ModelOptions(trade = :mrio,
        armington = :none, armington_values = :product))
    @test resolve_options(d, ModelOptions(trade = :mrio, armington = :none)).armington_values ===
          :mean
    @test_throws r"per-product values" mc(opt(:product), MCSpec(elasticities = lev))
    @test_throws r"per-sector values" mc(ModelOptions(trade = :mrio, production = :klems,
        klems_values = :sector), MCSpec(elasticities = Dict{Symbol,Function}(
            :SIGMA_KLE => rng -> 0.5)))
    # a level draw on a nest the build leaves out is named, not refused
    rh = @test_logs (:warn, r"^scenario \"scenario\" draws SIGMA_HM, whose nests its options do not build") mc(
        ModelOptions(trade = :mrio, production = :klems, klems_values = :sector),
        MCSpec(elasticities = Dict{Symbol,Function}(:SIGMA_HM => rng -> 0.5)))
    @test rh.n_ok == 1
    # a draw is checked whether or not its nest is built
    @test_throws r"needs length" mc(ModelOptions(trade = :mrio), MCSpec(elasticities =
        Dict{Symbol,Function}(:SIGMA_L => rng -> [1.0, 2.0])))
    @test_throws r"multiplier needs a number" mc(ModelOptions(trade = :mrio), MCSpec(
        elasticity_multipliers = Dict{Symbol,Function}(:SIGMA_L => rng -> [1.0])))
    @test_throws r"multiplier needs a number" mc(ModelOptions(trade = :mrio, skills = true),
        MCSpec(elasticity_multipliers = Dict{Symbol,Function}(:SIGMA_L => rng -> [1.0])))
    @test_throws MethodError mc(ModelOptions(trade = :mrio), MCSpec(elasticities =
        Dict{Symbol,Function}(:SIGMA_L => rng -> "x")))
end

@testset "the Armington band draws the externalised legs" begin
    d = load_data(datadir("big_open"))
    n = length(d.sectors)
    o = ModelOptions(public_agents = :regional, esub_x = 2.5,
                     esub_imp = [isodd(j) ? 1.5 : 0.0 for j in 1:n])
    mi = mi_sectors(d, o)
    @test any(mi) && !all(mi) && resolve_options(d, o).armington_values === :product
    legs = u -> (esub_imp = fill(_band_q(u, 0.5, 1.5, 4.0), n),
                 esub_x = _band_q(u, 1.0, 2.5, 6.0))
    mm = build(d, o)
    imp(m) = [value(m.m[:ESUB_IMP][s]) for s in d.sectors[mi]]
    i0, x0 = imp(mm), value(mm.m[:ESUB_X])
    for u in (0.0, 0.5, 1.0)
        _arm_band!(mm, u, legs)
        @test imp(mm) ≈ legs(u).esub_imp[mi] && value(mm.m[:ESUB_X]) ≈ legs(u).esub_x
        u == 0.5 && @test imp(mm) ≈ i0 && value(mm.m[:ESUB_X]) ≈ x0
    end
    dyn = dynoff(n_periods = 2, phil = (s, t) -> t == 2 && startswith(s, "RegionA") ? 0.95 : 1.0)
    mc(s) = run_montecarlo(d, o, dyn, s, 1; seed = 2)
    @test_throws r"armington_band = :none draws none" mc(MCSpec(armington_legs = legs))
    lx = Dict{Symbol,Function}(:ESUB_X => rng -> 2.0, :ESUB_IMP => rng -> 1.0)
    @test_throws r"which the spec also draws" mc(MCSpec(armington_band = :estimates,
        armington_legs = legs, elasticities = lx))
    sc(nm; kw...) = MCScenario(name = nm, opts = o, dyn = dyn, ndraws = 3,
                               spec = MCSpec(; armington_band = :estimates, kw...))
    res = run_scenarios(d, [sc("band"), sc("central"; armington_legs = u -> legs(0.5)),
                            sc("legs"; armington_legs = legs)]; seed = 2)
    r0 = res["band"]
    @test r0.n_ok == 3
    @test length(unique(round.(r0.draws[:exports][:, 2], digits = 10))) == 3
    # the legs at the band's centre are the build's, and elsewhere they bite
    @test res["central"].draws[:gdp] ≈ r0.draws[:gdp] rtol = 1e-9
    @test !isapprox(res["legs"].draws[:exports][:, 2], r0.draws[:exports][:, 2]; rtol = 1e-6)
end

@testset "a measurement refused in every draw is the specification's refusal" begin
    d2 = load_data(datadir("small_borrower"))
    o = ModelOptions()
    dyx = DynOptions(n_periods = 4, nfa_interest = 0.02, nfa_target_speed = 0.9)
    base = DynOptions(n_periods = 4, nfa_interest = 0.02, nfa_feedback_speed = 0.05)
    @test_throws r"every draw of scenario scenario.*no rate up to the whole stock" (
        run_montecarlo(d2, o, base, MCSpec(dyn = rng -> dyx), 2))
    # the draw is refused on the measurement's own refusal type, which prints as an error does
    @test_throws Refusal nfa_feedback_speeds(build(d2, resolve_options(d2, o)), dyx)
    @test sprint(showerror, Refusal("x")) == sprint(showerror, ErrorException("x"))
    # one draw refused and one solved, split at the midpoint of the draws' first uniforms
    c = sum(rand(MersenneTwister(hash((0, i)))) for i in 1:2) / 2
    res = test_warns(() -> run_montecarlo(d2, o, base, MCSpec(dyn = rng -> rand(rng) < c ? dyx : base), 2),
                     r"^1 of 2 draws of scenario scenario are refused, draw \d+ with: "; allow = AUTO_EMISSIONS)
    @test res.n_failed == 1 && res.n_ok == 1
    # measured on each drawn model, a refusal in every draw is likewise the specification's
    @test_throws r"every draw of scenario scenario" run_montecarlo(d2, o, dyx,
        MCSpec(measure = :draw), 2)
end

@testset "the rule takes the interest on the stocks into its target after the clip" begin
    dp = load_data(datadir("example_small"))
    R, r = length(dp.regions), 0.02
    rule = ruleopts(public_agents = :regional)
    x = 0.05 * minimum(dp.bhi_r)
    v = [x; zeros(R - 2); -x]
    kap = (1 .- dp.sav_rate_r) .* (1 - C_OTHER_COEF_DEFAULT)
    # the period-2 target is its budget over the gross-up and the period-1 consumer price
    function target(; kw...)
        mm = build(dp, rule)
        rg = run_dynamics(mm, dynoff(; n_periods = 2, nfa_interest = r, debt_interest = r,
            nfa_feedback = :none, debt_feedback = :none, kw...)).regional
        p1 = rg.consumer_price[rg.period .== 1]
        c = [value(mm.m[:CBUD][g]) for g in dp.regions] ./ (gross_up(dp) .* p1)
        return c, p1, maximum(rg.period)
    end
    ends = [1, R]
    for clip in (:capacity, :floor_only, :share)
        c0, p1, _ = target(; consumption_clip = clip)
        for sg in (1.0, -1.0)
            st = (; consumption_clip = clip, nfa0 = sg .* v, debt0 = sg .* v)
            cb, _, T = target(; st...)
            @test T == 2
            # creditor and debtor consume κ′y under every clip
            y = r .* sg .* v .* (1 .+ 1 ./ p1)
            @test all(isapprox.(cb[ends] .- c0[ends], kap[ends] .* y[ends]; rtol = 1e-10))
            clip === :capacity || continue
            cs, _, _ = target(; st..., interest_entry = :signal)
            dr, cr = sg > 0 ? (R, 1) : (1, R)
            # the clip binds on the debtor, so the forms agree: 2.2e-16 apart
            @test cs[dr] ≈ cb[dr] rtol = 1e-14
            # the signal passes (1 - ρ1)(1 - w) of the creditor's: 0.19987 and 0.19999
            @test (cs[cr] - c0[cr]) / (cb[cr] - c0[cr]) ≈
                  (1 - RHO1_DEFAULT) * (1 - CONSUMPTION_EXPECT_WEIGHT_DEFAULT) atol = 1e-3
        end
    end
    # a debtor whose interest takes the target below the floor is refused; frozen it consumes none
    X = 2 * sum(dp.cons0[:, 1]) / (r * kap[1])
    big = dynoff(n_periods = 2, nfa_interest = r, nfa_feedback = :none,
                 nfa0 = [-X; zeros(R - 2); X])
    @test_throws r"the interest on the stocks takes RegionA's" run_dynamics(build(dp, rule), big)
    @test nrow(run_dynamics(build(dp, rule), _with(big; closure = :frozen)).agg) == 2
    # the floor meets the spending and the interest together, so a positive one offsets the other
    @test _spend(1.0, -0.75, 0.5, 0.5, "RegionA", 2) == (0.75, 1.0)
    @test_throws r"the spending out of the foreign stock and the interest on the stocks take" _spend(
        1.0, -0.5, -0.25, 0.5, "RegionA", 2)
    sig = (; n_periods = 2, nfa_interest = r, interest_entry = :signal)
    po = ModelOptions(public_agents = :regional)
    @test_throws r"household = :propensity takes it" run_dynamics(build(dp, po), dynoff(; sig...))
    @test_throws r"household = :propensity takes it" run_montecarlo(dp, po, dynoff(; sig...),
                                                                    MCSpec(), 1)
    @test_throws r"there is none" run_dynamics(build(dp, rule),
                                               dynoff(n_periods = 2, interest_entry = :signal))
    @test_throws r"holds at base in every region" run_dynamics(build(dp, rule),
        dynoff(; sig..., nfa_feedback = :none, closure = :frozen))
    @test_throws r"unknown interest_entry" run_dynamics(build(dp, rule),
        dynoff(n_periods = 2, interest_entry = :wealth))
    # in the signal the foreign interest makes the measured rate follow the stock's sign
    @test_throws r"interest_entry = :budget" run_dynamics(build(dp, rule), dynoff(; sig...))
    @test_throws r"interest_entry = :budget" _check_options(rule, DynOptions(; sig...), dp)
    # nothing accrues in a single period, or on a zero debt the balanced closure holds
    @test_throws r"this run has one period" _check_options(rule,
                                                           _with(dynoff(; sig...); n_periods = 1), dp)
    bl = ruleopts(public_agents = :regional, fiscal = :balanced, fiscal_instrument = :lump_sum)
    nc = DynOptions(n_periods = 2, debt_interest = r, interest_entry = :signal)
    @test_throws r"pays no coupon" _check_options(bl, nc, dp)
    @test_throws r"pays no coupon" run_montecarlo(dp, bl, nc, MCSpec(), 1)
    @test _check_options(bl, _with(nc; gdef_path = (x, t) -> 1.0), dp) === nothing
end
