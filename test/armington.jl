@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

flows_near(a, b) = all(isapprox.(a, b; rtol = 1e-9))

@testset "armington degenerate single-region" begin
    d = load_data(datadir("small_one_region"))
    b = run_dynamics(build(d, ModelOptions(armington = :cell, production = :ces)),
                     dynoff(n_periods = 3))
    @test all(isapprox.(b.agg.gdp, 1.0; atol = 1e-6))
end

@testset "CET export transformation" begin
    d = load_data(datadir("example_small"))
    cet = ModelOptions(trade = :mrio, public_agents = :regional, export_transform = :cet)
    res = run_dynamics(build(d, cet), dynoff(n_periods = 3))
    @test all(isapprox.(res.agg.gdp, 1.0; atol = 1e-6))
    @test maximum(abs.(res.sectoral.output .- 1)) < 1e-6
    shk = dynoff(n_periods = 2,
                     phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    mm = build(d, cet)
    r2 = run_dynamics(mm, shk)
    prices(i) = [value(mm.m[:PDR][mm.cet.ix[(i, r)]]) for r in eachindex(d.regions)
                 if mm.cet.dest[i, r] > 0]
    # destination varieties break the law of one price; the world stays closed
    @test maximum(maximum(p) - minimum(p) for p in prices.(eachindex(d.sectors))) > 1e-3
    reg2 = r2.regional[r2.regional.period .== 2, :]
    @test abs(sum(reg2.exports) - sum(reg2.imports)) < 1e-6
    dex(o) = (rr = run_dynamics(build(d, o), shk).regional;
              rr[rr.period .== 2 .&& rr.region .== "RegionA", :exports][1])
    @test !isapprox(dex(ModelOptions(; trade = :mrio, public_agents = :regional,
                                     export_transform = :cet, esub_cet = 0.3)),
                    dex(ModelOptions(; trade = :mrio, public_agents = :regional,
                                     export_transform = :cet, esub_cet = 6.0)); rtol = 1e-4)
    for o in (ModelOptions(trade = :mrio, public_agents = :regional,
                           export_transform = :cet, armington = :region),
              ModelOptions(trade = :mrio, public_agents = :regional,
                           export_transform = :cet, armington = :cell))
        ro = run_dynamics(build(d, o), dynoff(n_periods = 2))
        @test all(isapprox.(ro.sectoral.output, 1.0; atol = 1e-6))
        @test all(isapprox.(ro.agg.gdp, 1.0; atol = 1e-6))
    end
    @test_throws Refusal build_model(d, ModelOptions(trade = :mrio,
        export_transform = :cet))                       # national public agents
    @test_throws Refusal build_model(load_data(datadir("small_one_region")),
        ModelOptions(export_transform = :cet))          # needs the closed MRIO
end

@testset "per-region LES lifts the armington, incidence and cet restrictions" begin
    dp = les_data(datadir("example_small"))
    n, R = length(dp.sectors), length(dp.regions)
    eps = (r, t) -> (r == "RegionA" && t == 2) ? 0.1 : 0.0
    for o in (ModelOptions(trade = :mrio, les = true, production = :ces,
                  armington = :region),
              ModelOptions(trade = :mrio, les = true, public_agents = :regional,
                  tax_incidence = :source_region),
              ModelOptions(trade = :mrio, les = true, public_agents = :regional,
                  export_transform = :cet))
        res = run_dynamics(build(dp, o), dynoff(n_periods = 2, epsilon = eps))
        @test all(isapprox.(res.sectoral.output[1:n], 1.0; atol = 1e-6))
        @test res.regional.consumption[R + 1] < res.regional.consumption[1]  # RegionA
        for t in 1:2   # per-region flows close world trade each period
            ix = (t - 1) * R .+ (1:R)
            @test sum(res.regional.exports[ix]) ≈ sum(res.regional.imports[ix]) rtol = 1e-6
            @test all(res.regional.exports[ix] .> 0)
        end
    end
    # les buys per-region cell composites under :cell
    @test build(dp, ModelOptions(trade = :mrio, les = true, armington = :cell,
        armington_scope = [:intermediate, :consumption])) isa MacroModel
end

@testset "armington origin nest" begin
    d = load_data(datadir("example_small"))
    @test maximum(d.base_of) < length(d.sectors)
    # national :quantity agents under the propensity pin no region's level, so :none is refused
    for f in (:auto, :none)
        @test_throws r"not locally unique" build(d, ModelOptions(trade = :mrio,
            production = :ces, armington = :none, depreciation_fund = f,
            national_allocation = :quantity))
    end
    base = build(d, ModelOptions(trade = :mrio, production = :ces, armington = :none,
                                 public_agents = :regional))
    arm = build(d, ModelOptions(trade = :mrio, production = :ces, armington = :cell))
    armp = build(d, ModelOptions(trade = :mrio, production = :ces, armington = :cell,
                                 public_agents = :regional))
    @test !_same_opts(base.opts, armp.opts)
    b = run_dynamics(arm, dynoff(n_periods = 3))
    @test all(isapprox.(b.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(b.agg.gdp, 1.0; atol = 1e-6))
    shk = dynoff(n_periods = 3, phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    reset_model!(arm)
    ra = run_dynamics(arm, shk)
    @test ra.agg.period == 1:3
    @test all(ra.status.status .== "LOCALLY_SOLVED")
    rows = Set(s for s in d.sectors if startswith(s, "RoW:"))
    rowout(res) = sum(res.sectoral[(res.sectoral.period .== 3) .&
                      in.(res.sectoral.sector, Ref(rows)), :output])
    @test rowout(run_dynamics(armp, shk)) > rowout(run_dynamics(base, shk))
end


@testset "esub_ne fixes the non-essential nest on both production paths" begin
    d = load_data(datadir("example_small"))
    nesub(mm) = unique(value(elasticity(mm.m[:Y][s], :ne)) for s in d.sectors)
    # regional agents admit the unnested :ces nest that national agents refuse
    bld(; armington = :none, kw...) = build(d, ModelOptions(; trade = :mrio, armington,
                                                            public_agents = :regional, kw...))
    cell = bld(armington = :cell)
    # the elasticity is the specification's, not the armington path's
    @test nesub(bld()) == nesub(cell) == [ESUB_LINEAR_DEFAULT]
    @test nesub(bld(esub_ne = :ces)) ==
          nesub(bld(armington = :cell, esub_ne = :ces)) == [ESUB_CES_DEFAULT]
    for (p, e) in ((:ces, ESUB_CES_DEFAULT), (:linear, ESUB_LINEAR_DEFAULT))
        @test nesub(bld(production = p)) == [e]
        @test nesub(bld(production = p, armington = :cell)) == [e]
    end
    rc = run_dynamics(cell, dynoff(n_periods = 1))
    @test all(isapprox.(rc.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rc.agg.gdp, 1.0; atol = 1e-6))
    @test_throws Refusal bld(esub_ne = :nope)
end

@testset "an elasticity on a nest the options do not build warns" begin
    d = load_data(datadir("example_small"))
    reg = (trade = :mrio, public_agents = :regional)
    for (kw, rx) in (((sigma_e = 0.5,), r"^sigma_e sets a KLEMS nest"),
                     ((sigma_m = 0.5,), r"^sigma_m sets a KLEMS nest"),
                     ((sigma_kle = 0.5,), r"^sigma_kle sets a KLEMS nest"),
                     ((trade = :mrio, production = :klems, sigma_klem = 0.5),
                      r"^sigma_klem .* klems_nesting = :nested"),
                     ((trade = :mrio, production = :klems, sigma_gen = 0.5),
                      r"^sigma_gen .* generation_nest = :technology"),
                     ((skills = true, sigma_hm = 0.5), r"^sigma_hm .* skill_nesting = :nested"),
                     ((sigma_l = 0.5,), r"^sigma_l .* skills = true"),
                     ((esub_ces = 0.5,), r"^esub_ces .* esub_ne = :linear"),
                     ((reg..., production = :ces, esub_linear = 0.5), r"^esub_linear"),
                     ((reg..., production = :leontief, esub_ces = 0.5), r"^esub_ces"))
        test_warns(() -> build(d, ModelOptions(; kw...)), rx; allow = AUTO_EMISSIONS)
    end
    quiet(; kw...) = (@test_logs min_level = Test.Logging.Warn build(d,
        ModelOptions(; household_emissions = :consumption, kw...)); nothing)
    quiet(trade = :mrio, production = :klems, sigma_e = 0.5, sigma_kle = 0.5)
    quiet(trade = :mrio, production = :klems, klems_nesting = :nested, sigma_klem = 0.5)
    quiet(esub_ne = :ces, esub_ces = 0.5)
    quiet(esub_linear = 0.5)
    quiet(sigma_e = SIGMA_E_DEFAULT)
    quiet(skills = true, skill_nesting = :nested, sigma_hm = 0.5, sigma_l = 0.5)
    mm = build(d, ModelOptions())
    @test_logs (:warn, r"^SIGMA_E sets a KLEMS nest") set_elasticity!(mm,
        :SIGMA_E, 0.5)
    @test_logs (:warn, r"^SIGMA_HM sets the nest of the later tiers") scale_elasticity!(
        mm, :SIGMA_HM, 1.2)
    @test_logs min_level = Test.Logging.Warn set_elasticity!(mm, :ESUB_LINEAR, 5.0)
end

@testset "armington elasticity keyed on (base good, buyer region)" begin
    d = load_data(datadir("example_small"))
    G = base_goods(d)
    @test G == ["g0", "g1", "g2", "g3", "g4", "g5"]
    grid() = fill(ESUB_ARM_DEFAULT, length(G), length(d.regions))
    E = grid(); E[1, 1] = 1.0; E[1, 2] = 20.0
    cell = build(d, ModelOptions(trade = :mrio, production = :ces, armington = :cell,
                                 armington_nesting = :flat, esub_arm = E))
    @test value(MPSGE.elasticity(cell.m[:Y]["RegionA:g0"], :arm1)) == 1.0
    @test value(MPSGE.elasticity(cell.m[:Y]["RegionB:g0"], :arm1)) == 20.0
    reg = build(d, ModelOptions(trade = :mrio, production = :ces,
                                armington = :region, esub_arm = E))
    rg = run_dynamics(reg, dynoff(n_periods = 2))
    @test all(isapprox.(rg.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rg.agg.gdp, 1.0; atol = 1e-6))
    shk = dynoff(n_periods = 2, phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    gdp(e) = run_dynamics(build(d, ModelOptions(trade = :mrio, production = :ces,
        armington = :region, esub_arm = e)), shk).agg.gdp[2]
    fr = grid(); fr[1, 2] = 20.0
    @test !isapprox(gdp(fr), gdp(grid()); rtol = 1e-9)
    agree = [ESUB_ARM_DEFAULT + d.base_of[i] for i in eachindex(d.sectors)]
    ra = run_dynamics(build(d, ModelOptions(trade = :mrio, production = :ces,
        armington = :region, esub_arm = agree)), dynoff(n_periods = 2))
    @test all(isapprox.(ra.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(ra.agg.gdp, 1.0; atol = 1e-6))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, armington = :region,
        esub_arm = [startswith(s, "RegionA:") ? 2.0 : 40.0 for s in d.sectors]))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, armington = :region,
        esub_arm = fill(ESUB_ARM_DEFAULT, 2, 2)))
end

@testset "consumption elasticity keyed per region" begin
    d = load_data(datadir("example_small"))
    E = [0.5, 2.0, 1.0]
    mm = build(d, ModelOptions(trade = :mrio, production = :ces, esub_c = E))
    @test [value(MPSGE.elasticity(mm.m[:CA][r], :s)) for r in d.regions] == E
    rb = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rb.agg.gdp, 1.0; atol = 1e-6))
    shk = dynoff(n_periods = 2,
                 phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    reset_model!(mm)
    # the elasticity acts on RegionA's composite, so the test reads it where it acts
    cde(res) = (rr = res.regional;
                rr[(rr.period .== 2) .& (rr.region .== "RegionA"), :consumption][1])
    het = cde(run_dynamics(mm, shk))
    uni = cde(run_dynamics(build(d, ModelOptions(trade = :mrio, production = :ces)),
                           shk))
    @test !isapprox(het, uni; rtol = 1e-6)
    set_elasticity!(mm, :ESUB_C, 3.0)
    @test all(value(mm.m[:ESUB_C][r]) == 3.0 for r in d.regions)
    scale_elasticity!(mm, :ESUB_C, 2.0)
    @test [value(mm.m[:ESUB_C][r]) for r in d.regions] == 2 .* E
    reset_model!(mm)
    @test [value(mm.m[:ESUB_C][r]) for r in d.regions] == E
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
                                                      esub_c = [1.0, 2.0]))
end

@testset "armington scope routes the public agents across origins" begin
    d = load_data(datadir("example_small"))
    S, ri = d.sectors, findfirst(==("RegionA"), d.regions)
    cd(a, c) = value(compensated_demand(a, c; depth = 0))
    # RegionA government's foreign-origin share, imputed through the composite when routed.
    function govforeign(mm)
        M = mm.m
        a = M[:GA]["RegionA"]
        q = zeros(length(S))
        if mm.opts.armington == :region && :government in arm_scope(mm.opts)
            for id in 1:length(M[:AC])
                isempty(MPSGE.netputs(a, M[:PCARM][id])) && continue
                w = cd(a, M[:PCARM][id]) / -cd(M[:AC][id], M[:PCARM][id])
                for i in eachindex(S)
                    isempty(MPSGE.netputs(M[:AC][id], M[:PD][S[i]])) && continue
                    q[i] += w * cd(M[:AC][id], M[:PD][S[i]])
                end
            end
        else
            for i in eachindex(S)
                d.gov_r[i, ri] > 0 && (q[i] = cd(a, M[:PD][S[i]]))
            end
        end
        return sum(q[d.region_of .!= ri]) / sum(q)
    end
    opt(sc) = ModelOptions(trade = :mrio, production = :ces, armington = :region,
                           public_agents = :regional, armington_scope = sc)
    shk = dynoff(n_periods = 2,
                     phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    @test arm_scope(ModelOptions(armington = :region)) == [:intermediate, :consumption]
    @test !_same_opts(opt([:intermediate, :consumption]),
                      opt([:intermediate, :consumption, :government]))
    gov = build(d, opt([:intermediate, :consumption, :government]))
    @test all(isapprox.(run_dynamics(gov, dynoff(n_periods = 1)).agg.gdp, 1.0;
                        atol = 1e-9))
    g0 = govforeign(gov)
    reset_model!(gov); run_dynamics(gov, shk)
    @test govforeign(gov) > g0 * 1.001       # RegionA output dearer: gov sources abroad
    base = build(d, opt([:intermediate, :consumption]))
    @test all(isapprox.(run_dynamics(base, dynoff(n_periods = 1)).agg.gdp, 1.0;
                        atol = 1e-9))
    n0 = govforeign(base)
    reset_model!(base); run_dynamics(base, shk)
    @test isapprox(govforeign(base), n0; rtol = 1e-9)   # Leontief on PD: frozen at base
    @test_throws Refusal build(d, opt([:nope]))
    # national agents buy the composites of the regions whose columns they buy in
    nat = build(d, ModelOptions(trade = :mrio, armington = :region,
                                armington_scope = [:intermediate, :government]))
    @test all(isapprox.(run_dynamics(nat, dynoff(n_periods = 1)).agg.gdp, 1.0; atol = 1e-9))
end

@testset "armington cell nests each buyer's own origins" begin
    d = load_data(datadir("example_small"))
    S, ri = d.sectors, findfirst(==("RegionA"), d.regions)
    # RegionA government's foreign-origin share, read straight off GA's own nest.
    function govforeign(mm)
        q = [d.gov_r[i, ri] > 0 ?
             value(compensated_demand(mm.m[:GA]["RegionA"], mm.m[:PD][S[i]]; depth = 0)) :
             0.0 for i in eachindex(S)]
        return sum(q[d.region_of .!= ri]) / sum(q)
    end
    @test arm_scope(ModelOptions(armington = :cell)) ==
          [:intermediate, :consumption, :government, :investment]
    gov = build(d, ModelOptions(trade = :mrio, production = :ces, armington = :cell,
        public_agents = :regional, armington_scope = [:intermediate, :government]))
    @test all(isapprox.(run_dynamics(gov, dynoff(n_periods = 1)).sectoral.output,
                        1.0; atol = 1e-6))
    g0 = govforeign(gov)
    # Its own benchmark mix, where the pooled composite rebases it to 16.8%.
    @test isapprox(g0, sum(d.gov_r[d.region_of .!= ri, ri]) / sum(d.gov_r[:, ri]);
                   rtol = 0.02)
    reset_model!(gov)
    run_dynamics(gov, dynoff(n_periods = 2,
        phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0))
    @test govforeign(gov) > g0 * 1.001     # RegionA output dearer: gov sources abroad
    # national agents nest per buying region; les buys the cell composites
    @test build(d, ModelOptions(trade = :mrio, armington = :cell,
        armington_scope = [:intermediate, :government])) isa MacroModel
    @test build(d, ModelOptions(trade = :mrio, armington = :cell,
        armington_scope = [:consumption], les = true)) isa MacroModel
end

@testset "armington tariff on the origin cells" begin
    d = load_data(datadir("example_small"))
    RegionB = [s for s in d.sectors if startswith(s, "RegionB:")]
    RegionA = findfirst(==("RegionA"), d.regions)
    # the duty is revenue on top of an anticipated deficit; :real would net it off
    kw = (trade = :mrio, armington = :region, armington_nesting = :flat,
          public_agents = :regional, production = :ces, deficit_closure = :anticipated)
    # RegionA's composite sourcing by origin, in base-price units.
    function sourcing(mm, pfx)
        M = mm.m; ar = mm.arm_r; tot = 0.0
        for id in eachindex(ar)
            ar[id] == RegionA || continue
            a = M[:AC][id]; lv = value(a)
            for s in d.sectors
                (startswith(s, pfx) && !isempty(MPSGE.netputs(a, M[:PD][s]))) || continue
                tot += value(compensated_demand(a, M[:PD][s]; depth = 0)) * lv
            end
        end
        return tot
    end
    src(mm) = [sourcing(mm, p) for p in ("RegionA:", "RegionB:", "RoW:")]
    govinc(mm) = [value(mm.m[:GOVT][r]) for r in d.regions]
    solve(mm) = solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
    zero_t = ModelOptions(; kw..., tariff = Dict((s, "RegionA") => 0.0 for s in RegionB))
    @test !_same_opts(ModelOptions(; kw...), zero_t)
    # A zero rate is a declared lever, and must leave the built model untouched.
    mm0 = build(d, ModelOptions(; kw...))
    r0 = run_dynamics(mm0, dynoff(n_periods = 1))
    mm = build(d, zero_t)
    r1 = run_dynamics(mm, dynoff(n_periods = 1))
    @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(r1.agg.gdp, 1.0; atol = 1e-6))
    @test isapprox(r1.sectoral.output, r0.sectoral.output; atol = 1e-9)
    @test isapprox(r1.sectoral.price, r0.sectoral.price; atol = 1e-9)
    base_src, base_gov = src(mm), govinc(mm)
    for s in RegionB
        set_value!(mm.m[:TARIFF][(s, "RegionA")], 0.2)
    end
    solve(mm)
    duty_src, duty_gov = src(mm), govinc(mm)
    @test duty_src[2] < 0.6 * base_src[2]              # RegionA sources away from RegionB
    @test duty_src[1] > base_src[1] && duty_src[3] > base_src[3]
    @test duty_gov[1] > base_gov[1]                    # the duty is revenue
    xr, mr, _ = trade_flows(mm, mm.arm_r, public_budgets(d, zero_t))
    @test sum(xr) ≈ sum(mr)                            # a closed MRIO stays closed
    @test isapprox(duty_gov[1] / base_gov[1], duty_gov[2] / base_gov[2]; rtol = 1e-6)
    reset_model!(mm); solve(mm)
    @test isapprox(src(mm), base_src; rtol = 1e-6)
    # The buying region raises the duty, so tax_incidence picks up the recipient.
    sopt(t) = ruleopts(; kw..., tax_incidence = :source_region,
                       tariff = Dict((s, "RegionA") => t for s in RegionB))
    sb = build(d, sopt(0.0)); solve(sb)
    sd = build(d, sopt(0.2)); solve(sd)
    gb, gd = govinc(sb), govinc(sd)
    @test gd[1] / gb[1] - 1 > 5 * abs(gd[2] / gb[2] - 1)   # RegionA alone collects
    # the :cell nests carry the same duty
    copt(t) = ModelOptions(trade = :mrio, armington = :cell,
                           public_agents = :regional, production = :ces,
                           tariff = Dict((s, "RegionA") => t for s in RegionB))
    csrc(mm) = sum(value(compensated_demand(mm.m[:Y][d.sectors[j]], mm.m[:PD][s];
                                            depth = 0)) * value(mm.m[:Y][d.sectors[j]])
                   for j in eachindex(d.sectors), s in RegionB
                   if d.region_of[j] == RegionA &&
                      d.Z0[findfirst(==(s), d.sectors), j] > 0)
    cz = build(d, copt(0.0)); solve(cz)
    cd2 = build(d, copt(0.2)); solve(cd2)
    @test csrc(cd2) < 0.7 * csrc(cz)
    # the duty as a driven instrument; receipts spent on top, or recycled into the rule
    path = (sn, rb, t) -> t >= 2 ? 0.2 : 0.0
    rs = run_dynamics(build(d, zero_t),
                      dynoff(n_periods = 3, indexation = :current, tariff = path))
    dei(res, t) = res.regional[res.regional.period .== t .&&
                               res.regional.region .== "RegionA", :imports][1]
    @test maximum(rs.agg.period) == 3
    @test dei(rs, 2) < 0.995 * dei(rs, 1)
    rr = run_dynamics(build(d, zero_t),
                      dynoff(n_periods = 3, indexation = :current, tariff = path,
                                 tariff_revenue = :recycle))
    # measured 1.9e-10
    @test all(isapprox.(rr.agg.government[2:3], 1.0; atol = 1e-8))
    @test rs.agg.government[3] > rr.agg.government[3] + 5e-4
    @test_throws Refusal run_dynamics(mm0, dynoff(tariff = path))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, armington = :none,
        tariff = Dict((RegionB[1], "RegionA") => 0.2)))          # no origin nest to levy it on
    @test_throws Refusal build(d, ModelOptions(; kw...,
        tariff = Dict(("RegionA:g0", "RegionA") => 0.2)))        # a duty on RegionA's own output
    @test_throws Refusal build(d, ModelOptions(; kw...,
        tariff = Dict(("XX:g0", "RegionA") => 0.2)))
end

@testset "armington :auto resolves on the data" begin
    dt = load_data(datadir("small_one_region"))
    auto = ModelOptions(armington = :auto, armington_nesting = :auto)
    rt = resolve_options(dt, auto)
    @test (rt.armington, rt.armington_nesting, rt.esub_arm) ==
          (:none, :flat, ESUB_ARM_DEFAULT)
    @test rt.labour === auto.labour
    @test _same_opts(rt, resolve_options(dt, ModelOptions()))
    @test _same_opts(build(dt, auto).opts, build(dt, ModelOptions()).opts)
    @test_throws ErrorException arm_scope(auto)
    @test_throws Refusal build_model(dt, ModelOptions(armington = :auto,
        armington_nesting = :two_level))
    @test_throws Refusal build_model(dt, ModelOptions(armington_nesting = :two_level))
    @test_throws Refusal build_model(dt, ModelOptions(esub_arm = :nope))
    @test_throws Refusal build_model(dt, ModelOptions(armington = :nope))
    @test_throws Refusal("unknown armington_scope entry :exports; pick from :intermediate, \
        :consumption, :government, :investment, :inventory") build_model(dt,
        ModelOptions(armington = :cell, armington_scope = [:intermediate, :exports]))
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, armington = :auto, armington_nesting = :auto))
    @test (mm.opts.armington, mm.opts.armington_nesting) == (:cell, :two_level)
    @test arm_scope(mm.opts) == [:intermediate, :consumption, :government, :investment]
    @test mm.opts.esub_arm == ESUB_ARM_DEFAULT
    @test resolve_options(d, mm.opts) === mm.opts
    scope(; kw...) = arm_scope(resolve_options(d, ModelOptions(; armington = :auto, kw...)))
    @test scope(les = true) == [:intermediate, :consumption, :government, :investment]
    @test scope(public_agents = :regional) ==
          [:intermediate, :consumption, :government, :investment]
    @test scope(armington_scope = [:intermediate]) == [:intermediate]
    @test arm_scope(resolve_options(d, ModelOptions(armington = :cell))) ==
          [:intermediate, :consumption, :government, :investment]
    # a defaulted esub_arm on the single level of a flat nest is the domestic-import one
    esub(; kw...) = resolve_options(d, ModelOptions(; kw...)).esub_arm
    @test esub(armington = :auto) == ESUB_ARM_DEFAULT
    @test esub(armington = :auto, armington_nesting = :flat) == ESUB_ARM_DM_DEFAULT
    @test esub(armington = :auto, armington_nesting = :flat, esub_arm_dm = 3.0) == 3.0
    @test esub(armington = :auto, esub_arm = 5.0) == 5.0
    @test esub(armington = :cell) == ESUB_ARM_DEFAULT
    @test all(isapprox.(run_dynamics(mm, dynoff(n_periods = 1)).sectoral.output, 1.0;
                        atol = 1e-6))
    mr = build(d, ModelOptions(trade = :mrio, armington = :auto, armington_nesting = :auto,
                               public_agents = :regional))
    @test all(isapprox.(run_dynamics(mr, dynoff(n_periods = 1)).sectoral.output, 1.0;
                        atol = 1e-6))
end

@testset "armington :auto replicates under every production form" begin
    for f in ["example_small", "example_big"]
        d = load_data(datadir(f))
        for p in (:leontief, :leontief_adapted, :ces, :linear, :klems)
            mm = build(d, ModelOptions(trade = :mrio, production = p, armington = :auto,
                                       armington_nesting = :auto))
            @test mm.opts.armington == :cell
            y = run_dynamics(mm, dynoff(n_periods = 1)).sectoral.output
            @test maximum(abs.(y .- 1)) < 1e-6
        end
    end
end

@testset "armington region composite composes with KLEMS" begin
    d = load_data(datadir("example_big"))
    reg = build(d, ModelOptions(trade = :mrio, production = :klems, skills = true,
                                armington = :region))
    b = run_dynamics(reg, dynoff(n_periods = 3))
    @test all(isapprox.(b.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(b.agg.gdp, 1.0; atol = 1e-6))
    @test !_same_opts(ModelOptions(trade = :mrio, armington = :cell),
                      ModelOptions(trade = :mrio, armington = :region))
end

@testset "armington cell composes with KLEMS (no silent override)" begin
    d = load_data(datadir("example_big"))
    cell = build(d, ModelOptions(trade = :mrio, production = :klems, skills = true,
                                 armington = :cell))
    b = run_dynamics(cell, dynoff(n_periods = 3))
    @test all(isapprox.(b.sectoral.output, 1.0; atol = 1e-6))   # KLEMS + origin nests replicate
    @test all(isapprox.(b.agg.gdp, 1.0; atol = 1e-6))
    # regional agents, since national ones refuse the unnested KLEMS build
    cell = build(d, ModelOptions(trade = :mrio, production = :klems, skills = true,
                                 armington = :cell, public_agents = :regional))
    klemsonly = build(d, ModelOptions(trade = :mrio, production = :klems, skills = true,
                                      armington = :none, public_agents = :regional))
    shk = dynoff(n_periods = 3, phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    rows = Set(s for s in d.sectors if startswith(s, "RoW:"))
    rowout(res) = sum(res.sectoral[(res.sectoral.period .== 3) .&
                      in.(res.sectoral.sector, Ref(rows)), :output])
    @test !isapprox(rowout(run_dynamics(cell, shk)), rowout(run_dynamics(klemsonly, shk));
                    rtol = 1e-4)
end

@testset "armington_parent places a cell nest on its value majority" begin
    d = load_data(datadir("example_big"))
    o(p) = ModelOptions(trade = :mrio, production = :leontief_adapted, armington = :cell,
                        armington_parent = p)
    function parents(mm)
        out = Dict{Tuple{String,String},String}()
        for s in d.sectors
            N = MPSGE.find_nodes(MPSGE.production(mm.m[:Y][s]); search = :input)
            for (k, v) in N
                occursin(r"^arm\d+$", string(k)) &&
                    (out[(s, string(k))] = string(MPSGE.name(v[1].parent)))
            end
        end
        return out
    end
    mf, mv = build(d, o(:first)), build(d, o(:value))
    pf, pv = parents(mf), parents(mv)
    @test keys(pf) == keys(pv)
    @test any(pf[k] != pv[k] for k in keys(pf))
    for mm in (mf, mv)
        y = run_dynamics(mm, dynoff(n_periods = 1)).sectoral.output
        @test maximum(abs.(y .- 1)) < 1e-6
    end
    @test_throws Refusal build_model(d, ModelOptions(trade = :mrio, armington = :none,
        armington_parent = :first))
    @test_throws Refusal build_model(d, ModelOptions(trade = :mrio, armington = :region,
        armington_parent = :first))
    @test_throws Refusal build_model(d, ModelOptions(trade = :mrio, armington = :cell,
        armington_scope = [:consumption], armington_parent = :first))
    @test_throws Refusal build_model(d, ModelOptions(trade = :mrio, armington = :cell,
        armington_parent = :nope))
end

@testset "per-product origin elasticities and per-sector KLEMS centrals" begin
    d = load_data(datadir("example_big"))
    dp = load_data(datadir("example_small"))
    G = base_goods(d)
    ro(dd; kw...) = resolve_options(dd, ModelOptions(; trade = :mrio, kw...))
    mm = build(d, ModelOptions(trade = :mrio, armington = :cell, armington_values = :product))
    ea = [value(mm.m[:ESUB_ARM][g, r]) for g in G, r in d.regions]
    ed = [value(mm.m[:ESUB_ARM_DM][g, r]) for g in G, r in d.regions]
    @test ea == d.arm_sigma_m
    @test ea ≈ 2 .* ed rtol = 1e-15
    # one value per base good and buyer, whatever the origin
    sd, _ = read_fixture(datadir("example_big"))
    row = Dict(String(s) => i for (i, s) in enumerate(sd.sector))
    @test all(sd[!, "arm_sigma_m_$r"][row[d.sectors[i]]] ≈ ea[d.base_of[i], ri]
              for i in eachindex(d.sectors), (ri, r) in enumerate(d.regions))
    @test resolve_options(d, mm.opts) === mm.opts
    @test maximum(abs.(run_dynamics(mm, dynoff(n_periods = 1)).sectoral.output .- 1)) <=
          1e-9
    @test ro(d; armington = :cell, armington_nesting = :flat,
             armington_values = :product).esub_arm == d.arm_sigma_m ./ 2
    @test ro(d; armington_values = :auto).armington_values === :product
    @test ro(d; armington_values = :auto, esub_arm = 5.0).armington_values === :mean
    @test ro(dp; armington_values = :auto).armington_values === :mean
    @test_throws r"drop them" ro(d; armington_values = :product, esub_arm = 5.0)
    @test_throws r"drop them" ro(d; armington_values = :product, esub_arm_dm = 2.0)
    @test_throws r"absent from this dataset" ro(dp; armington_values = :product)
    @test_throws Refusal ro(d; armington_values = :nope)

    mk = build(d, ModelOptions(trade = :mrio, production = :klems, klems_values = :sector))
    for (sym, v) in ((:SIGMA_KLE, d.sigma_kle_sector), (:SIGMA_KLEM, d.sigma_klem_sector),
                     (:SIGMA_HM, d.sigma_hm_sector))
        @test [value(mk.m[sym][s]) for s in d.sectors] == v
    end
    @test resolve_options(d, mk.opts) === mk.opts
    logs, _ = Test.collect_test_logs(() -> build(d, ModelOptions(trade = :mrio,
        production = :klems, klems_values = :sector)))
    @test !any(l -> occursin("inert", string(l.message)), logs)
    check_logs(logs)
    @test maximum(abs.(run_dynamics(mk, dynoff(n_periods = 1)).sectoral.output .- 1)) <=
          1e-9
    @test_throws r"drop them" ro(d; production = :klems, klems_values = :sector,
                                 sigma_kle = 0.5)
    @test_throws r"production = :klems" ro(d; klems_values = :sector)
    @test_throws r"absent from this dataset" ro(dp; production = :klems,
                                                klems_values = :sector)
    @test_throws Refusal ro(d; klems_values = :nope)
end

@testset "armington cell nests the national public agents per buying region" begin
    d = load_data(datadir("example_small"))
    S, n, R = d.sectors, length(d.sectors), length(d.regions)
    RegionA = findfirst(==("RegionA"), d.regions)
    sc = [:intermediate, :consumption, :government, :investment]
    nat(; kw...) = ModelOptions(; trade = :mrio, armington = :cell, armington_scope = sc,
                                national_allocation = :quantity, kw...)
    shk(ph = 0.9) = dynoff(n_periods = 2,
        phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? ph : 1.0)
    # foreign share of the national activity's purchases in RegionA's wrapper nests
    function forshare(mm, sym = :GA, v = d.gov_r)
        q = leg_matrix(national_legs(mm, sym, v), n, R)
        return sum(q[d.region_of .!= RegionA, RegionA]) / sum(q[:, RegionA])
    end
    mm = build(d, nat())
    r = run_dynamics(mm, dynoff(n_periods = 2))
    @test maximum(abs.(r.sectoral.output .- 1)) <= 1e-9
    q0 = national_cells(d.gov_r)
    @test sum(q0) ≈ sum(max.(vec(sum(d.gov_r, dims = 2)), 0.0))
    g0 = forshare(mm)
    @test g0 ≈ sum(q0[d.region_of .!= RegionA, RegionA]) / sum(q0[:, RegionA]) rtol = 1e-8
    reset_model!(mm); run_dynamics(mm, shk())
    g1 = forshare(mm)
    @test g1 > g0 * 1.001                     # RegionA output dearer: RegionA's nests source abroad
    reset_model!(mm)
    scale_elasticity!(mm, :ESUB_ARM, 2.0); scale_elasticity!(mm, :ESUB_ARM_DM, 2.0)
    run_dynamics(mm, shk())
    @test forshare(mm) > g1 * 1.001
    # at zero origin elasticities the nests are Leontief, as the unnested activity
    z = (esub_arm = 0.0, esub_arm_dm = 0.0)
    a = build(d, nat(; z...))
    b = build(d, ModelOptions(; trade = :mrio, armington = :cell,
                              armington_scope = [:intermediate, :consumption],
                              national_allocation = :quantity, z...))
    # the run notes the funds that outrun RegionB's capital income under the shock
    ra, rb = test_warns(() -> (run_dynamics(a, shk(0.95)), run_dynamics(b, shk(0.95))),
                        FUNDS_NOTE)
    @test maximum(abs.(ra.sectoral.output .- 1)) > 1e-4
    @test maximum(abs.(ra.sectoral.output .- rb.sectoral.output)) <= 1e-9
    @test maximum(abs.(ra.sectoral.price .- rb.sectoral.price)) <= 1e-9
    # a duty on a national-G cell is its rate on the purchase in the buyer's nest
    i = findfirst(k -> d.gov_r[k, RegionA] > 0 && d.region_of[k] != RegionA, eachindex(S))
    mt = build(d, ModelOptions(trade = :mrio, armington = :cell,
                               armington_scope = [:government],
                               tariff = Dict((S[i], "RegionA") => 0.2)))
    solve!(mt.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
    M, a = mt.m, mt.m[:GA]
    pur = value(M[:PD][S[i]]) * value(a) *
          sum(value(compensated_demand(N; depth = 0)) for N in MPSGE.netputs(a, M[:PD][S[i]])
              if natnest(d.base_of[i], "RegionA") in MPSGE.parent_name_chain(N))
    @test all(iszero, d.tg0)                  # no output wedge shares the revenue
    @test -value(MPSGE.tax_revenue(a, M[:GOVT])) ≈ 0.2 * pur rtol = 1e-8
    # a positive cell whose netted row is not positive routes nothing to levy
    g = copy(d.gov_r)
    g[i, d.region_of[i]] = -sum(g[i, x] for x in 1:R if x != d.region_of[i]) - 1.0
    @test g[i, RegionA] > 0 && national_cells(g)[i, RegionA] == 0
    @test_throws r"no origin nest" build(_with(d; gov_r = g), ModelOptions(trade = :mrio,
        armington = :cell, armington_scope = [:government],
        tariff = Dict((S[i], "RegionA") => 0.2)))
    # the national stock activity nests its netted rows per buying region too
    mn = build(d, ModelOptions(trade = :mrio, armington = :cell,
                               armington_scope = [:intermediate, :inventory]))
    @test maximum(abs.(run_dynamics(mn, dynoff(n_periods = 1)).sectoral.output .- 1)) <= 1e-9
    qn = leg_matrix(national_legs(mn, :NVA, d.invnt_r), n, R)
    @test qn ≈ national_cells(d.invnt_r) rtol = 1e-9
end

@testset "armington cell under les buys consumption-only origin composites" begin
    dl = les_data(datadir("example_small"))
    n, R = length(dl.sectors), length(dl.regions)
    RegionA = findfirst(==("RegionA"), dl.regions)
    mm = build(dl, ModelOptions(trade = :mrio, les = true, armington = :cell,
                                armington_scope = [:intermediate, :consumption]))
    @test !isempty(mm.arm_r)
    r = run_dynamics(mm, dynoff(n_periods = 1))
    @test maximum(abs.(r.sectoral.output .- 1)) <= 1e-9
    # the household goods' purchases, apportioned over origins, are the consumption rows
    buys! = _origin_flows(mm, Dict{Any,Vector{Any}}())
    y = zeros(n, R)
    for ((_, rr), k) in mm.ht
        buys!(view(y, :, rr), mm.m[:HT][k], value(mm.m[:HT][k]), rr)
    end
    @test maximum(abs.(y .- dl.cons0)) <= 1e-9 * maximum(dl.cons0)
    _, _, c0 = trade_flows(mm, mm.arm_r, nothing)
    reset_model!(mm)
    run_dynamics(mm, dynoff(n_periods = 2,
        phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0))
    _, _, c1 = trade_flows(mm, mm.arm_r, nothing)
    @test c1[RegionA, RegionA] <
          c0[RegionA, RegionA] * (1 - 1e-3)      # RegionA households source abroad
end

@testset "origin substitution refusal keys on production and the closure" begin
    d = load_data(datadir("example_small"))
    o(p, ne = :linear; kw...) = ModelOptions(; trade = :mrio, armington = :none,
                                             production = p, esub_ne = ne,
                                             national_allocation = :quantity, kw...)
    for p in (:ces, :klems, :leontief)
        @test_throws r"household = :rule" _check_origin_substitution(d, o(p))
    end
    @test_throws r"armington = :cell" _check_origin_substitution(d, o(:leontief_adapted, :ces))
    @test _check_origin_substitution(d, o(:leontief_adapted)) === nothing
    @test _check_origin_substitution(d, o(:linear)) === nothing
    @test _check_origin_substitution(d, o(:ces; public_agents = :regional)) === nothing
    @test _check_origin_substitution(d, o(:ces; household = :rule)) === nothing
    @test _check_origin_substitution(load_data(datadir("small_one_region")),
                                     o(:ces)) === nothing
    @test _check_origin_substitution(d, o(:ces; national_allocation = :value)) === nothing
    @test_throws r"national_allocation = :value" build(d, o(:ces))
end

@testset "armington = :region: the national agents buy each buying region's composites, $al" for
        al in (:quantity, :value)
    d = load_data(datadir("example_small"))
    S, n, R = d.sectors, length(d.sectors), length(d.regions)
    sc = [:intermediate, :consumption, :government, :investment, :inventory]
    mm = build(d, ModelOptions(; armington = :region, armington_scope = sc,
                               national_allocation = al))
    @test maximum(abs.(run_dynamics(mm, dynoff(n_periods = 2)).sectoral.output .- 1)) <= 1e-9
    # at the benchmark a region's legs sum to the netted cells the agent buys there
    for (sym, v) in ((:GA, d.gov_r), (:IA, d.inv_r), (:NVA, d.invnt_r))
        q = leg_matrix(national_legs(mm, sym, v), n, R)
        @test vec(sum(q, dims = 1)) ≈ vec(sum(national_cells(v), dims = 1)) rtol = 1e-9
    end
    reset_model!(mm)
    run_dynamics(mm, dynoff(n_periods = 2,
                            phil = (s, t) -> t >= 2 && startswith(s, "RegionA:") ? 0.9 : 1.0))
    M = mm.m
    # each origin's leg over the composite's own input of it: one ratio, the agent's share
    for (sym, v) in ((:GA, d.gov_r), (:IA, d.inv_r), (:NVA, d.invnt_r))
        legs, a = national_legs(mm, sym, v), M[sym]
        for id in eachindex(mm.arm_r)
            ac, c = M[:AC][id], M[:PCARM][id]
            isempty(MPSGE.netputs(a, c)) && continue
            is = [i for i in 1:n if !isempty(MPSGE.netputs(ac, M[:PD][S[i]]))]
            q = Dict(i => value(e) for (i, r, e) in legs if r == mm.arm_r[id])
            k = [q[i] / (cd_in(ac, M[:PD][S[i]]) * value(ac)) for i in is]
            @test maximum(abs.(k ./ k[1] .- 1)) <= 1e-12
            @test k[1] ≈ cd_in(a, c) * value(a) / (cd_out(ac, c) * value(ac)) rtol = 1e-12
        end
    end
end

@testset "on one region the national agents' origin nests are the regional ones: $arm, $al" for
        arm in (:cell, :region), al in (:quantity, :value)
    d = load_data(datadir("small_one_region"))
    sc = [:intermediate, :consumption, :government, :investment, :inventory]
    @test national_budgets(d).n > 0
    dy = dynoff(n_periods = 3, phil = (s, t) -> t >= 2 ? 1.05 : 1.0,
                epsilon = (r, t) -> t == 3 ? 0.05 : 0.0)
    o(pa) = ModelOptions(; armington = arm, armington_scope = sc, public_agents = pa,
                         (pa === :national ? (national_allocation = al,) : (;))...)
    a, b = (run_dynamics(build(d, o(pa)), dy) for pa in (:national, :regional))
    @test maximum(abs.(a.sectoral.output .- 1)) > 0.01
    # the regional frame leaves a national agent's columns empty; every other column agrees
    for (f, skip) in ((:sectoral, ()), (:agg, ()),
                      (:regional, ("government", "investment", "inventories")))
        x, y = getfield(a, f), getfield(b, f)
        for c in names(y)
            (c in skip || !(eltype(y[!, c]) <: Real)) && continue
            @test maximum(abs.(x[!, c] .- y[!, c]); init = 0.0) <=
                  1e-12 * max(maximum(abs, y[!, c]; init = 0.0), 1.0)
        end
    end
end

@testset "national_allocation = :value buys Cobb-Douglas over per-region blocks" begin
    d = load_data(datadir("example_small"))
    S, n, R = d.sectors, length(d.sectors), length(d.regions)
    val(; kw...) = ModelOptions(; national_allocation = :value, kw...)
    mx(r) = maximum(abs.(r.sectoral.output .- 1))
    de(v) = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? v : 1.0
    pm(mm, c) = (k = startswith.(S, c); sum(value(mm.m[:PD][s]) for s in S[k]) / count(k))
    for o in (val(), val(trade = :mrio))
        @test mx(run_dynamics(build(d, o), dynoff(n_periods = 2))) <= 1e-9
    end
    dl = les_data(datadir("example_small"))
    @test mx(run_dynamics(build(dl, val(trade = :mrio, les = true)),
                          dynoff(n_periods = 2))) <= 1e-9
    qty(; kw...) = ModelOptions(; national_allocation = :quantity, kw...)
    @test !haskey(MPSGE.object_dict(build(d, qty(trade = :mrio)).m), :ALPHA)
    # regional agents build no pool, so the non-default allocation is refused there
    @test_throws r"drop national_allocation" build(d, qty(public_agents = :regional))
    @test_throws unknown_value(:national_allocation, :nope) build(d, ModelOptions(
        national_allocation = :nope))
    @test haskey(MPSGE.object_dict(build(d, val(trade = :mrio, esub_g = [0.0, 0.0, 0.9],
                                                esub_i = [0.5, 0.0, 0.0])).m), :ALPHA)
    # the embodied total does not depend on how the national rows are attributed
    mv, mq = build(d, val(trade = :mrio)), build(d, qty(trade = :mrio))
    run_dynamics(mv, dynoff(n_periods = 1)); run_dynamics(mq, dynoff(n_periods = 1))
    @test sum(emissions_footprint(mv).fr) ≈ sum(emissions_footprint(mq).fr) rtol = 1e-9

    # the cases that fold under :quantity solve, on the benchmark's branch
    for mo in ((production = :ces, armington = :none),
               (production = :klems, armington = :none),
               (production = :leontief, armington = :none),
               (production = :ces, armington = :cell, esub_arm = 0.1, esub_arm_dm = 0.1),
               (production = :ces, armington = :region, esub_arm = 0.5, esub_arm_dm = 0.5))
        o = val(; trade = :mrio, mo...)
        mm = build(d, o)
        r = run_dynamics(mm, dynoff(n_periods = 2, phil = de(0.9),
                                    solve_continuation = :none))
        @test maximum(r.agg.period) == 2
        @test pm(mm, "RegionA:") / pm(mm, "RegionB:") > 1
        b = build(d, o)
        run_dynamics(b, dynoff(n_periods = 1))
        ps, xs = first.(b.base_params), all_variables(jump_model(b.m))
        p0, pt = [p.value for p in ps], [p.value for p in first.(mm.base_params)]
        ok = true
        for j in 1:8
            set_start_value.(xs, value.(xs))
            foreach((p, a, z) -> a == z || set_value!(p, a + (z - a) * j / 8), ps, p0, pt)
            MPSGE.update_internal_start_values!(b.m)
            ok &= _solve!(b.m, PeriodStat()) in (LOCALLY_SOLVED, OPTIMAL)
        end
        @test ok
        @test maximum(abs(value(b.m[:PD][s]) - value(mm.m[:PD][s])) for s in S) <= 1e-6
        # reindexed :cell shares leave RoW's capital income below its funds, which the run notes
        notes(lag) = lag === :lagged && mo.armington === :cell ? (FUNDS_NOTE,) : ()
        # benchmark shares settle in the period of a permanent shock; reindexed ones drift
        rat(lag) = (m = build(d, o);
                    s = test_warns(() -> run_dynamics(m, dynoff(n_periods = 12,
                        phil = de(0.99), block_shares = lag)), notes(lag)...).sectoral;
                    [sum(s.price[(s.period .== t) .& startswith.(s.sector, "RegionA:")]) /
                     sum(s.price[(s.period .== t) .& startswith.(s.sector, "RegionB:")])
                     for t in (3, 12)])
        pb, pl = rat(:benchmark), rat(:lagged)
        # benchmark shares move 5.5e-8 at most; reindexed 0.0300 at the least, under :region
        @test abs(pb[2] - pb[1]) <= 1e-7
        @test pl[2] - pl[1] > 0.029
    end

    # at zero origin elasticities the wrapped blocks are the unwrapped ones
    sc = [:intermediate, :consumption, :government, :investment]
    z = (trade = :mrio, armington = :cell, esub_arm = 0.0, esub_arm_dm = 0.0)
    a = build(d, val(; armington_scope = sc, z...))
    b = build(d, val(; armington_scope = [:intermediate, :consumption], z...))
    ra, rb = run_dynamics(a, dynoff(n_periods = 3, phil = de(0.95))),
             run_dynamics(b, dynoff(n_periods = 3, phil = de(0.95)))
    @test maximum(abs.(ra.sectoral.output .- 1)) > 1e-4
    @test maximum(abs.(ra.sectoral.output .- rb.sectoral.output)) <= 1e-9
    @test maximum(abs.(ra.sectoral.price .- rb.sectoral.price)) <= 1e-9
    @test all(value(a.m[:ALPHA][k, x]) == 1 for k in ("GA", "IA"), x in d.regions)
    # reindexed, the third period's shares stand on the block prices the second solved at
    a, a2 = build(d, val(; armington_scope = sc, z...)), build(d, val(; armington_scope = sc, z...))
    run_dynamics(a, dynoff(n_periods = 3, phil = de(0.95), block_shares = :lagged))
    run_dynamics(a2, dynoff(n_periods = 2, phil = de(0.95), block_shares = :lagged))
    for (sym, v) in ((:GA, d.gov_r), (:IA, d.inv_r))
        q = vec(sum(national_cells(v), dims = 1))
        k = findall(>(0), q)
        # no duty rides the blocks, so each unit cost is one at reference prices
        p = [value(MPSGE.unit_cost_function(a2.m[sym], blocknest(d.regions[x]))) for x in k]
        pbar = sum(p .* q[k]) / sum(q[k])
        @test all(isapprox(value(a.m[:ALPHA][string(sym), d.regions[x]]), p[j] / pbar;
                           rtol = 1e-12) for (j, x) in enumerate(k))
        @test any(!=(1), p)
    end

    mm = build(d, val(trade = :mrio))
    r1 = run_dynamics(mm, dynoff(n_periods = 3, phil = de(0.9), block_shares = :lagged))
    @test any(value(mm.m[:ALPHA][k, x]) != 1 for k in ("GA", "IA"), x in d.regions)
    reset_model!(mm)
    @test all(value(mm.m[:ALPHA][k, x]) == 1 for k in ("GA", "IA"), x in d.regions)
    r2 = run_dynamics(mm, dynoff(n_periods = 3, phil = de(0.9), block_shares = :lagged))
    @test_throws unknown_value(:block_shares, :nope) run_dynamics(mm,
        dynoff(n_periods = 2, block_shares = :nope))
    for o in (qty(trade = :mrio), ModelOptions(trade = :mrio, public_agents = :regional))
        @test_throws r"drop block_shares" run_dynamics(build(d, o),
            dynoff(n_periods = 2, block_shares = :lagged))
    end
    # one block per activity leaves nothing to reindex, refused before a run or a draw
    @test_throws r"single block" _check_options(ModelOptions(),
        DynOptions(block_shares = :lagged), load_data(datadir("small_one_region")))
    # the prior form's value (solver precision)
    @test isapprox(run_dynamics(build(d, ModelOptions(trade = :mrio)), DynOptions(n_periods = 6,
        phil = (s, t) -> t == 3 ? 1.02 : 1.0, block_shares = :lagged)).regional.nfa[end],
          860.8418401512317; rtol = 1e-6)
    # the benchmark shares hold every block's, the reindexed ones move: :current, capital, live
    alpha(mm) = [value(mm.m[:ALPHA][k, x]) for k in ("GA", "IA"), x in mm.d.regions]
    for (dd, o, kw) in ((d, val(trade = :mrio), (; indexation = :current)),
                        (d, val(trade = :mrio), (; capital_accum = true)),
                        (load_data(datadir("small_open")), val(), (;)))
        mb, ml = build(dd, o), build(dd, o)
        pb, pl = (run_dynamics(m, dynoff(; n_periods = 4, phil = de(0.9), block_shares = b,
                                         kw...)).sectoral.price
                  for (m, b) in ((mb, :benchmark), (ml, :lagged)))
        @test length(pb) == length(pl) && pb != pl
        @test all(==(1), alpha(mb)) && any(!=(1), alpha(ml))
    end
    # a draw that draws nothing reindexes as the direct run does, draw after draw
    mcl = run_montecarlo(d, val(trade = :mrio), dynoff(n_periods = 3, phil = de(0.9),
                         block_shares = :lagged), MCSpec(), 2)
    @test mcl.draws[:gdp][1, :] == mcl.draws[:gdp][2, :] == r1.agg.gdp
    @test r1.sectoral.output == r2.sectoral.output && r1.sectoral.price == r2.sectoral.price

    # a negative regional import leg is shared out over the positive ones, as a netted row is
    dx = load_data(datadir("small_open"))
    y = 1.5 * dx.m_g0[2]
    mg = dx.m_g0 .+ [y; -y; zeros(length(dx.m_g0) - 2)]
    ms = national_imports(mg)
    @test mg[2] < 0 && all(>=(0), ms) && isapprox(sum(ms), sum(mg); rtol = 1e-12)
    @test mx(run_dynamics(build(_with(dx; m_g0 = mg), val()), dynoff(n_periods = 2))) <=
          1e-9
end

@testset "armington cell nests the netted national rows of example_big" begin
    d = load_data(datadir("example_big"))
    @test any(any(>(0), d.inv_r[i, :]) && any(<(0), d.inv_r[i, :])
              for i in eachindex(d.sectors))
    mm = build(d, ModelOptions(trade = :mrio, armington = :cell,
        armington_scope = [:intermediate, :consumption, :government, :investment],
        national_allocation = :quantity))
    r = run_dynamics(mm, dynoff(n_periods = 2))
    @test maximum(abs.(r.sectoral.output .- 1)) <= 1e-9
    # at the benchmark the nests book the netted row as the unnested signed split does
    m0 = build(d, ModelOptions(trade = :mrio, armington = :cell,
        armington_scope = [:intermediate, :consumption], national_allocation = :quantity))
    run_dynamics(m0, dynoff(n_periods = 1))
    f(m; kw...) = trade_flows(m, m.arm_r, nothing; kw...)
    @test flows_near(f(mm)[1], f(m0)[1]) && flows_near(f(mm)[2], f(m0)[2])
    @test f(mm; destock_attribution = :origin)[1] != f(mm)[1]
end

@testset "national_allocation = :value blocks the netted rows of example_big" begin
    d = load_data(datadir("example_big"))
    f(m) = trade_flows(m, m.arm_r, nothing)
    for sc in ([:intermediate, :consumption, :government, :investment],
               [:intermediate, :consumption])
        mv = build(d, ModelOptions(trade = :mrio, armington = :cell, armington_scope = sc,
                                   national_allocation = :value))
        r = run_dynamics(mv, dynoff(n_periods = 2))
        @test maximum(abs.(r.sectoral.output .- 1)) <= 1e-9
        mq = build(d, ModelOptions(trade = :mrio, armington = :cell, armington_scope = sc,
                                   national_allocation = :quantity))
        run_dynamics(mq, dynoff(n_periods = 2))
        @test flows_near(f(mv)[1], f(mq)[1]) && flows_near(f(mv)[2], f(mq)[2])
    end
end
