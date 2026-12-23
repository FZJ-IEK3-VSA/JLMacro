@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "investment allocation and sectoral capital" begin
    dt = load_data(datadir("example_small"))
    s1 = dt.sectors[1]
    shk = (s, t) -> (s == s1 && t >= 2) ? 1.1 : 1.0
    ms = build(dt, ModelOptions(capital_market = :sectoral))
    rs = run_dynamics(ms, dynoff(n_periods = 2, phik = shk))
    @test all(isapprox.(rs.sectoral.output[1:length(dt.sectors)], 1.0; atol = 1e-8))
    pks = [value(ms.m[:PK][s]) for s in dt.sectors]
    @test maximum(pks) - minimum(pks) > 0.01       # rentals are sector-specific
    reset_model!(ms)
    r0 = run_dynamics(ms, dynoff(n_periods = 2))
    @test maximum(r0.agg.period) == 2
    @test all(isapprox.(r0.sectoral.output, 1.0; atol = 1e-8))

    d = load_data(datadir("example_small"))
    philDE = (s, t) -> (startswith(s, "RegionA") && t >= 2) ? 1.05 : 1.0
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    rb = run_dynamics(mm, dynoff(n_periods = 3, phil = philDE))
    reset_model!(mm)
    rr = run_dynamics(mm, dynoff(n_periods = 3, phil = philDE,
                                 investment_allocation = :returns))
    deinv(res) = (rf = res.regional; v = rf[rf.region .== "RegionA", :investment];
                  v ./ v[1])
    @test deinv(rr)[3] > deinv(rb)[3] + 0.02       # returns pull investment to RegionA
    pool(res, t) = sum(res.regional[res.regional.period .== t, :investment])
    @test pool(rr, 3) / pool(rr, 1) ≈ pool(rb, 3) / pool(rb, 1) atol = 1e-3
    reset_model!(mm)
    ru = run_dynamics(mm, dynoff(n_periods = 2, investment_allocation = :returns))
    rfu = ru.regional
    @test maximum(rfu.period) == 2
    @test all(isapprox.(rfu[rfu.period .== 2, :investment],
                        rfu[rfu.period .== 1, :investment]; rtol = 1e-6))
    # returns reallocation across regions contradicts per-region savings pools
    @test_throws Refusal run_dynamics(build(d, ModelOptions(trade = :mrio,
            public_agents = :regional, investment_pool = :regional)),
        dynoff(n_periods = 2, investment_allocation = :returns))

    # the keynesian pool is a thin residual: sane where budgets are repriced
    eps5 = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0
    reset_model!(mm)
    rk = run_dynamics(mm, dynoff(n_periods = 3, epsilon = eps5,
                                 investment_closure = :keynesian,
                                 investment_adj_speed = 0.5,
                                 indexation = :current))
    @test maximum(rk.agg.period) == 3
    @test all(abs.(rk.agg.investment .- 1) .< 0.05)

    ma = build(dt, ModelOptions(capital_market = :sectoral))
    ra = run_dynamics(ma, dynoff(n_periods = 4, phik = shk, capital_accum = true,
                                 investment_allocation = :returns))
    @test maximum(ra.agg.period) == 4
    @test value(ma.m[:KSCJ][s1]) < 0.999           # the low-rental sector sheds stock
    @test_throws Refusal run_dynamics(build(dt, ModelOptions()),
        dynoff(n_periods = 2, investment_allocation = :returns))
    @test_throws Refusal build(dt, ModelOptions(capital_market = :nope))

    # a capital transformation sits between the regional and the sector closures
    d3 = load_data(datadir("example_small"))
    sde = first(filter(startswith("RegionA"), d3.sectors))
    shk3 = (s, t) -> (s == sde && t >= 2) ? 1.1 : 1.0
    JDE = sectors_in(d3, findfirst(==("RegionA"), d3.regions))
    ne3 = length(d3.sectors)
    msec = build(d3, ModelOptions(trade = :mrio, capital_market = :sectoral))
    mcet = build(d3, ModelOptions(trade = :mrio, capital_market = :cet))
    r_sec = run_dynamics(msec, dynoff(n_periods = 2, phik = shk3))
    rc = run_dynamics(mcet, dynoff(n_periods = 2, phik = shk3))
    @test all(isapprox.(rc.sectoral.output[1:ne3], 1.0; atol = 1e-8))
    spread(mm, sym) = (v = [value(mm.m[sym][d3.sectors[j]]) for j in JDE];
                       maximum(v) - minimum(v))
    @test 1e-4 < spread(mcet, :PKJ) < spread(msec, :PK)
    # the regional rental is the transformation's revenue index, capital income its value
    th = d3.kd0[JDE] ./ sum(d3.kd0[JDE])
    vj = [value(mcet.m[:PKJ][d3.sectors[j]]) for j in JDE]
    @test value(mcet.m[:PK]["RegionA"]) ≈ sum(th .* vj .^ 2)^(1 / 2) rtol = 1e-6
    kbill = sum(vj[k] * value(compensated_demand(mcet.m[:Y][d3.sectors[j]],
                                                 mcet.m[:PKJ][d3.sectors[j]])) *
                value(mcet.m[:Y][d3.sectors[j]]) for (k, j) in enumerate(JDE))
    @test kbill ≈ _kinc(mcet, "RegionA") rtol = 1e-6
    # an elasticity the closure never reads warns, as the export elasticities do
    test_warns(() -> build(d3, ModelOptions(trade = :mrio, esub_cap_cet = 0.5)),
               r"^esub_cap_cet drives the capital transformation, which capital_market = ";
               allow = AUTO_EMISSIONS)
    # household_emissions set, as :auto warns on example_small
    @test_logs min_level = Test.Logging.Warn build(d3, ModelOptions(trade = :mrio,
        capital_market = :cet, esub_cap_cet = 0.5, household_emissions = :consumption))
    test_warns(() -> set_elasticity!(build(d3, ModelOptions(trade = :mrio)), :ESUB_CAP_CET, 0.5),
               r"^ESUB_CAP_CET drives the capital transformation, which capital_market = ";
               allow = AUTO_EMISSIONS)
    # at a zero elasticity the transformation is the sector closure
    reset_model!(mcet); set_elasticity!(mcet, :ESUB_CAP_CET, 0.0)
    r0c = run_dynamics(mcet, dynoff(n_periods = 2, phik = shk3))
    @test isapprox(r0c.sectoral.output, r_sec.sectoral.output; atol = 1e-6)
    @test isapprox([value(mcet.m[:PKJ][s]) for s in d3.sectors],
                   [value(msec.m[:PK][s]) for s in d3.sectors]; rtol = 1e-6)
    @test value(mcet.m[:PK]["RegionA"]) ≈ _pk(msec, "RegionA") rtol = 1e-6
    # a large one approaches the regional closure
    reset_model!(mcet); set_elasticity!(mcet, :ESUB_CAP_CET, 50.0)
    run_dynamics(mcet, dynoff(n_periods = 2, phik = shk3))
    @test spread(mcet, :PKJ) < 0.1 * spread(msec, :PK)
    # per region: RegionA reads its own zero, RegionB its large elasticity; no origin nest leaks it
    JFR = sectors_in(d3, findfirst(==("RegionB"), d3.regions))
    sfr(mm, sym) = (v = [value(mm.m[sym][d3.sectors[j]]) for j in JFR]; maximum(v) - minimum(v))
    arm0(cm) = build(d3, ModelOptions(trade = :mrio, capital_market = cm, armington = :none))
    ms0, mc0 = arm0(:sectoral), arm0(:cet)
    run_dynamics(ms0, dynoff(n_periods = 2, phik = shk3))
    for m in (mc0, mcet)
        set_value!(m.m[:ESUB_CAP_CET]["RegionA"], 0.0)
        set_value!(m.m[:ESUB_CAP_CET]["RegionB"], 50.0)
    end
    run_dynamics(mc0, dynoff(n_periods = 2, phik = shk3))
    @test isapprox([value(mc0.m[:PKJ][d3.sectors[j]]) for j in JDE],
                   [value(ms0.m[:PK][d3.sectors[j]]) for j in JDE]; rtol = 1e-4)
    @test sfr(ms0, :PK) > 1e-8 && sfr(mc0, :PKJ) < 0.1 * sfr(ms0, :PK)
    # accumulation splits the stock by returns and conserves the regional aggregate
    reset_model!(mcet)
    rk = run_dynamics(mcet, dynoff(n_periods = 4, phik = shk3, capital_accum = true,
                                   investment_allocation = :returns))
    @test maximum(rk.agg.period) == 4
    ks = [value(mcet.m[:KSCJ][d3.sectors[j]]) for j in JDE]
    @test !isapprox(ks[findfirst(==(sde), d3.sectors[JDE])], 1.0; atol = 1e-6)
    @test sum(d3.kd0[JDE] .* ks) ≈ sum(d3.kd0[JDE]) rtol = 1e-9
    W3 = Matrix{Float64}(I, 3, 3); W3[1, 3] = 0.2; W3[3, 3] = 0.8
    rw = run_dynamics(build(d3, ModelOptions(trade = :mrio, capital_market = :cet,
                                             capital_ownership = W3)), dynoff(n_periods = 2))
    @test all(isapprox.(rw.sectoral.output[1:ne3], 1.0; atol = 1e-8))
    # the sectoral split conserves the regional stock, so the benchmark-stock fund values it whole
    @test depreciation_fund_of(msec.opts, d3) === :benchmark
    @test haskey(MPSGE.object_dict(msec.m), :DEPB)
    reset_model!(msec)
    @test all(isapprox.(run_dynamics(msec, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-8))
    reset_model!(msec)
    rsr = run_dynamics(msec, dynoff(n_periods = 4, phik = shk3, capital_accum = true,
                                    investment_allocation = :returns))
    @test maximum(rsr.agg.period) == 4
    for ri in eachindex(d3.regions)
        J = [j for j in sectors_in(d3, ri) if d3.kd0[j] > 0]
        kj = [value(msec.m[:KSCJ][d3.sectors[j]]) for j in J]
        @test sum(d3.kd0[J] .* kj) ≈ sum(d3.kd0[J]) rtol = 1e-9
    end
    @test !isapprox(value(msec.m[:KSCJ][sde]), 1.0; atol = 1e-6)
end

@testset "fiscal closures" begin
    d = load_data(datadir("example_small"))
    eps5 = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0
    # RegionA's net production-tax base is negative, so a scaled :ty is refused there
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        public_agents = :regional, fiscal = :balanced, fiscal_instrument = :ty,
        tax_incidence = :source_region))
    for ins in (:ty, :tc, :lump_sum, :income_tax)
        # the stepped income-tax transfer is the rule's; the propensity solves its rate
        mm = build(d, (ins == :income_tax ? ruleopts : ModelOptions)(trade = :mrio,
                       public_agents = :regional, fiscal = :balanced, fiscal_instrument = ins,
                       fiscal_tax_form = :additive, tax_incidence = :source_region))
        res = run_dynamics(mm, dynoff(n_periods = 3, epsilon = eps5))
        rf = res.regional
        fc = ins in (:ty, :tc) ? :fiscal_scale :
             ins == :lump_sum ? :fiscal_lump_sum : :fiscal_rate
        @test maximum(res.agg.period) == 3
        for r in d.regions
            rows = rf[rf.region .== r, :]
            @test isapprox(rows[1, fc], ins in (:ty, :tc) ? 1.0 : 0.0; atol = 1e-6)
            # the deficit held, government delivered in real terms, per region
            @test isapprox(rows.government[2], rows.government[1]; rtol = 1e-6)
            @test isapprox(rows.government[3], rows.government[1]; rtol = 1e-6)
            # the lump sum is solved with the system, so it delivers at solver tolerance
            ins == :lump_sum &&
                @test isapprox(rows.government[3], rows.government[1]; rtol = 1e-9)
        end
        de = rf[rf.region .== "RegionA", :]
        @test de.consumption[2] < de.consumption[1]
        @test abs(de[3, fc] - de[1, fc]) > 1e-4
    end
    # one national instrument across regional budgets holds the sum, not each
    mn = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               fiscal = :balanced, fiscal_instrument = :ty,
                               fiscal_scope = :national))
    rn = run_dynamics(mn, dynoff(n_periods = 2, epsilon = eps5))
    f2 = rn.regional[rn.regional.period .== 2, :fiscal_scale]
    @test all(f2 .≈ f2[1])
    @test sum(rn.regional[rn.regional.period .== 2, :government]) ≈
          sum(rn.regional[rn.regional.period .== 1, :government]) rtol = 1e-6
    # :lagged passes the :require guard; the anchor scale does the work of a held deficit
    mg = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               fiscal = :balanced, fiscal_tax_form = :additive,
                               tax_incidence = :source_region))
    rg_ = run_dynamics(mg, DynOptions(n_periods = 2, epsilon = eps5))
    @test maximum(rg_.agg.period) == 2
    # :current composes: aux instruments keep the residual claimant on the closed table
    reset_model!(mg)
    ry = run_dynamics(mg, dynoff(n_periods = 3, epsilon = eps5,
                                 indexation = :current))
    for r in d.regions
        g = ry.regional[ry.regional.region .== r, :government]
        @test isapprox(g[3], g[1]; rtol = 1e-6)
    end
    mtc = build(d, ruleopts(trade = :mrio, public_agents = :regional,
                            fiscal = :balanced, fiscal_instrument = :tc,
                            tax_incidence = :source_region))
    rtc = run_dynamics(mtc, dynoff(n_periods = 3, epsilon = eps5,
                                   indexation = :current,
                                   current_residual = :consumption))
    @test maximum(rtc.agg.period) == 3
    for r in d.regions
        g = rtc.regional[rtc.regional.region .== r, :government]
        @test isapprox(g[3], g[1]; rtol = 1e-6)
    end
    # the divergent default pairing is refused with the fix named
    @test_throws Refusal run_dynamics(mtc,
        dynoff(n_periods = 2, indexation = :current))
    # the transfer is an auxiliary, so the current-price fixed point iterates budgets alone
    mlc = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                                fiscal = :balanced, fiscal_instrument = :lump_sum))
    rlc = run_dynamics(mlc, dynoff(n_periods = 3, epsilon = eps5,
                                   indexation = :current))
    @test all(rlc.status.fiscal_resid[2:end] .< 1e-6)
    @test all(rlc.status.budget_worst[2:end] .!= "TRF[RegionA]")
    for r in d.regions
        g = rlc.regional[rlc.regional.region .== r, :government]
        @test isapprox(g[3], g[1]; rtol = 1e-8)
    end
    # one national transfer holds the summed deficit, drawn by base rule income
    mnt = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                                fiscal = :balanced, fiscal_instrument = :lump_sum,
                                fiscal_scope = :national))
    rnt = run_dynamics(mnt, dynoff(n_periods = 2, epsilon = eps5))
    @test sum(rnt.regional[rnt.regional.period .== 2, :government]) ≈
          sum(rnt.regional[rnt.regional.period .== 1, :government]) rtol = 1e-9
    f2 = rnt.regional[rnt.regional.period .== 2, :fiscal_lump_sum]
    @test all(isapprox.(f2 ./ d.bhi_r, f2[1] / d.bhi_r[1]; rtol = 1e-9))
    @test abs(f2[1]) > 1e-6 * d.bhi_r[1]
    # the external-account single-agent closure delivers too
    dt = load_data(datadir("small_one_region_b"))
    mt = build(dt, ModelOptions(fiscal = :balanced, fiscal_instrument = :ty))
    rt = run_dynamics(mt, dynoff(n_periods = 3,
                                 epsilon = (r, t) -> t == 2 ? 0.05 : 0.0))
    @test all(isapprox.(rt.agg.government, 1.0; atol = 1e-6))
    @test abs(rt.regional.fiscal_scale[2] - 1) > 1e-3
    @test_throws Refusal build(dt, ModelOptions(fiscal = :balanced,
                                                       fiscal_scope = :regional))
    @test_throws Refusal run_dynamics(build(dt, ModelOptions()),
                                             dynoff(gdef_path = (r, t) -> 0.0))
end

@testset "public debt and net foreign asset stocks" begin
    dp = load_data(datadir("example_small"))
    R = length(dp.regions)
    row(t) = (t - 1) * R
    mp = build(dp, ModelOptions(trade = :mrio))
    bp = run_dynamics(mp, dynoff(n_periods = 2))
    @test "debt" in names(bp.regional) && "nfa" in names(bp.regional)
    @test "debt" ∉ names(bp.agg) && "nfa" ∉ names(bp.agg)
    @test all(abs.(bp.regional.debt) .< 1e-6 * dp.g0)
    @test all(abs.(bp.regional.nfa) .< 1e-6 * sum(dp.x0))

    eps5 = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0
    reset_model!(mp)
    rz = run_dynamics(mp, dynoff(n_periods = 4, epsilon = eps5))
    reset_model!(mp)
    rp = run_dynamics(mp, dynoff(n_periods = 4, epsilon = eps5, nfa_interest = 0.05,
                                 nfa_feedback = :none))
    rf = rp.regional
    # a zero stock earns nothing: the rate alone changes no equilibrium
    @test rp.agg.gdp[2] ≈ rz.agg.gdp[2] rtol = 1e-9
    tb1 = rf.exports[1:R] .- rf.imports[1:R]
    for t in 2:4
        dev = rf.exports[row(t) .+ (1:R)] .- rf.imports[row(t) .+ (1:R)] .- tb1
        prev = t == 2 ? zeros(R) : rf.nfa[row(t - 1) .+ (1:R)]
        # stock_t = (1 + i) stock_{t-1} + flow deviation_t, per region
        @test maximum(abs.(rf.nfa[row(t) .+ (1:R)] .- 1.05 .* prev .- dev)) <
              1e-8 * sum(dp.x0)
        # the closed table's flows are zero-sum, so the stocks sum to nothing
        @test abs(sum(rf.nfa[row(t) .+ (1:R)])) < 1e-8 * sum(rf.imports[row(t) .+ (1:R)])
    end
    @test maximum(abs.(rf.nfa[row(2) .+ (1:R)])) > 1e-6 * maximum(rf.imports[1:R])
    # returns on the period-start stock reach income from t = 3, with the stock's sign
    n2 = rf.nfa[row(2) .+ (1:R)]
    rm = argmax(abs.(n2))
    @test rf.income[row(2) .+ (1:R)] ≈ rz.regional.income[row(2) .+ (1:R)] rtol = 1e-6
    @test sign(rf.income[row(3) + rm] - rz.regional.income[row(3) + rm]) == sign(n2[rm])

    # debt-financed stimulus: a held deficit above benchmark accumulates and compounds
    dt = load_data(datadir("example_small"))
    D = 0.02 * dt.g0
    path = (r, t) -> dt.govdef0 + (t >= 2 ? D : 0.0)
    mt = build(dt, ModelOptions(fiscal = :balanced, fiscal_instrument = :ty))
    da(res) = res.regional.debt[res.regional.region .== dt.regions[1]]
    inc(res, t) = sum(res.regional.income[res.regional.period .== t])
    r0 = run_dynamics(mt, dynoff(n_periods = 4, gdef_path = path))
    reset_model!(mt)
    ri_ = run_dynamics(mt, dynoff(n_periods = 4, gdef_path = path,
                                  debt_interest = 0.05))
    @test maximum(r0.agg.period) == 4 && maximum(ri_.agg.period) == 4
    @test abs(da(r0)[1]) < 1e-9 * D && abs(da(ri_)[1]) < 1e-9 * D
    @test da(r0)[2:4] ≈ [D, 2D, 3D] rtol = 1e-9
    @test da(ri_)[2:4] ≈ [D, 2.05D, 1.05 * 2.05D + D] rtol = 1e-9
    @test all(diff(da(ri_)) .> 0)
    @test da(ri_)[4] > da(r0)[4]
    # the coupon on the outstanding stock is household income, deflated
    @test inc(ri_, 2) ≈ inc(r0, 2) rtol = 1e-6
    dinc = inc(ri_, 3) - inc(r0, 3)
    @test 0.2 * 0.05 * D < dinc < 5 * 0.05 * D

    # regional public agents: one stock per government, only the driven one moves
    mreg = build(dp, ModelOptions(trade = :mrio, public_agents = :regional,
                                  fiscal = :balanced, fiscal_tax_form = :additive,
                                  tax_incidence = :source_region))
    pbr = public_budgets(dp, mreg.opts)
    bench = Dict(r => pbr.gdef[k] - pbr.dg[k] for (k, r) in enumerate(dp.regions))
    de = findfirst(==("RegionA"), dp.regions)
    Dr = 0.02 * pbr.g[de]
    rr = run_dynamics(mreg, dynoff(n_periods = 3, debt_interest = 0.05,
        gdef_path = (r, t) -> bench[r] + ((r == "RegionA" && t >= 2) ? Dr : 0.0)))
    @test rr.regional.debt[R + de] ≈ Dr rtol = 1e-9
    @test rr.regional.debt[2R + de] ≈ 2.05 * Dr rtol = 1e-9
    for k in 1:R
        k == de || @test abs(rr.regional.debt[2R + k]) < 1e-9 * Dr
    end
    # the rate is per government agent; only the driven one carries a stock to pay on
    reset_model!(mreg)
    rv = run_dynamics(mreg, dynoff(n_periods = 3,
        debt_interest = [k == de ? 0.05 : 0.0 for k in 1:R],
        gdef_path = (r, t) -> bench[r] + ((r == "RegionA" && t >= 2) ? Dr : 0.0)))
    @test rv.regional.debt[2R + de] ≈ 2.05 * Dr rtol = 1e-9
    @test_throws Refusal run_dynamics(mreg, dynoff(n_periods = 2,
        debt_interest = [0.05, 0.0]))
    # the target speed is per agent too, so a faster government closes its own gap sooner
    sp(v) = (reset_model!(mreg);
             run_dynamics(mreg, dynoff(n_periods = 4, debt_target = (r, t) -> 0.0,
                                       debt_accumulation = :deficit,
                                       debt_target_speed = v)))
    s1 = sp(0.1)
    @test sp(fill(0.1, R)).regional.debt == s1.regional.debt
    sv = sp([k == de ? 0.25 : 0.1 for k in 1:R])
    @test maximum(sv.agg.period) == 4
    # the stock is a closed form in the speed, 1 + (1 - s) + (1 - s)^2 of the held deficit
    rat(k) = abs(sv.regional.debt[3R + k] / s1.regional.debt[3R + k])
    fr = findfirst(==("RegionB"), dp.regions)
    @test abs(s1.regional.debt[3R + de]) > 1e-9 * pbr.g[de]
    @test rat(de) < 0.88 && isapprox(rat(fr), 1.0; atol = 0.05)
    @test_throws Refusal sp([0.2, 0.2])
end

@testset "regional public agents ($tr)" for tr in (:external_pfx, :mrio)
    d = load_data(datadir("example_small"))
    nat = ModelOptions(trade = tr)
    reg = ModelOptions(trade = tr, public_agents = :regional)
    @test !_same_opts(nat, reg)
    pb = public_budgets(d, reg)
    @test sum(pb.g) ≈ d.g0 && sum(pb.i) ≈ d.i0
    # destocking is a supply no agent can buy, so every budget is its positive cells
    @test all(pb.n .> 0)
    @test sum(pb.n) ≈ sum(x for x in d.invnt_r if x > 0) + sum(d.m_n0)
    @test any(vec(sum(d.invnt_r, dims = 1)) .< 0)
    @test sum(pb.gdef) ≈ d.govdef0
    @test sum(public_budgets(d, ModelOptions(trade = tr, public_agents = :regional,
        tax_incidence = :source_region)).gdef) ≈ d.govdef0
    # per-sector, not aggregate: a world average has hidden a regional agent at 2x benchmark
    yout(o) = run_dynamics(build(d, o), dynoff(n_periods = 3)).sectoral.output
    @test all(isapprox.(yout(reg), 1.0; atol = 1e-6))
    @test all(isapprox.(yout(nat), 1.0; atol = 1e-6))
    @test_throws Refusal build(d, ModelOptions(trade = tr, tax_incidence = :source_region))
    @test_throws Refusal build(d, ModelOptions(trade = tr, investment_pool = :regional))
    @test_throws Refusal build(d, ModelOptions(trade = tr, gov_scaling = :regional))
end

# the propensity spends the income the purchase pays, so more of it leaks to the others
@testset "a regional government spends in its own region ($tag)" for (tag, opts, k) in
        (("rule", ruleopts(public_agents = :regional, armington = :none,
                           deficit_closure = :real), 20),
         ("propensity", ModelOptions(public_agents = :regional, armington = :none,
                                     deficit_closure = :real), 15),
         ("rule, origin nest", ruleopts(public_agents = :regional,
                                        deficit_closure = :real), 1),
         ("propensity, origin nest", ModelOptions(public_agents = :regional,
                                                  deficit_closure = :real), 1))
    d = load_data(datadir("example_small"))
    regout(mm, p) = sum(d.x0[j] * value(mm.m[:Y][d.sectors[j]])
                        for j in eachindex(d.sectors) if startswith(d.sectors[j], p))
    # run_dynamics rewrites GSC every period, so the real shock goes on the built model
    function govshock(rr)
        mm = build(d, opts)
        solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
        base = Dict(p => regout(mm, "$p:") for p in d.regions)
        set_value!(mm.m[:GSC][rr], 1.2)
        solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
        return Dict(p => regout(mm, "$p:") / base[p] - 1 for p in d.regions)
    end
    de = govshock("RegionA")
    fr = govshock("RegionB")
    @test abs(de["RegionA"]) > 1e-3                                    # the shock lands
    @test abs(de["RegionA"]) > k * max(abs(de["RegionB"]), abs(de["RoW"]))
    @test abs(fr["RegionB"]) > k * max(abs(fr["RegionA"]), abs(fr["RoW"]))
end

@testset "regional tax incidence, investment pool and government scaling" begin
    d = load_data(datadir("example_small"))
    reg = ModelOptions(public_agents = :regional)
    phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0
    # the incidence reaches spending only where the deficit is nominal
    ant(; kw...) = ModelOptions(; public_agents = :regional, deficit_closure = :anticipated,
                                kw...)
    # each option is inert unless the closure reading it is live
    cases = ((ant(tax_incidence = :source_region), ant(),
              dynoff(n_periods = 3, phil = phil)),
             (ModelOptions(public_agents = :regional, investment_pool = :regional), reg,
              dynoff(n_periods = 3, investment_closure = :keynesian, phil = phil)),
             (ModelOptions(public_agents = :regional, gov_scaling = :regional), reg,
              dynoff(n_periods = 3, gov_income_elasticity = 1.0, phil = phil)))
    decon(res) = res.regional[res.regional.region .== "RegionA", :consumption]
    for (o, base, shk) in cases
        @test !_same_opts(base, o)
        ro = run_dynamics(build(d, o), dynoff(n_periods = 3))
        @test all(isapprox.(ro.sectoral.output, 1.0; atol = 1e-6))
        @test all(isapprox.(ro.agg.gdp, 1.0; atol = 1e-6))
        @test !isapprox(decon(run_dynamics(build(d, o), shk)),
                        decon(run_dynamics(build(d, base), shk)); rtol = 1e-6)
    end
    # under the real closure the incidence moves the regional deficits alone
    ext = dynoff(n_periods = 3, phil = phil, report_detail = :extended)
    rs = run_dynamics(build(d, ModelOptions(public_agents = :regional,
                                            tax_incidence = :source_region)), ext)
    rn = run_dynamics(build(d, reg), ext)
    @test isapprox(decon(rs), decon(rn); rtol = 1e-9)
    @test !isapprox(rs.regional.deficit, rn.regional.deficit; rtol = 1e-6)
end

@testset "the scaled rules select their destocking base" begin
    d = load_data(datadir("example_small"))
    R, rof = length(d.regions), d.region_of
    # no bundled fixture destocks, so plant one of each by a transfer inside the row
    function plant!(v)
        best = (0.0, 0, 0, 0)          # release, good, holder, absorbing region
        for i in eachindex(d.sectors)
            ra = argmax(v[i, :])
            v[i, ra] > 0 || continue
            for rb in 1:R
                (rb == ra || rof[i] == rb || v[i, rb] < 0) && continue
                # a quarter of the budget keeps the netted base positive and readable
                q = min(0.5 * v[i, ra], 0.25 * sum(max.(v[:, rb], 0.0)))
                q > best[1] && (best = (q, i, rb, ra))
            end
        end
        q, i, rb, ra = best
        q > 0 || error("no row to plant a cross-region release in")
        dv = v[i, rb] + q
        v[i, rb] -= dv; v[i, ra] += dv
        return (rb, q, i)
    end
    rg, dg, ig = plant!(d.gov_r)
    rin, di, iv = plant!(d.inv_r)
    pb = public_budgets(d, ModelOptions(trade = :mrio, public_agents = :regional))
    @test pb.dg[rg] ≈ dg && pb.di[rin] ≈ di
    # the row identity itself, which the transfer is meant to preserve
    uses = vec(sum(d.Z0, dims = 2)) .+ vec(sum(d.cons0, dims = 2)) .+
           vec(sum(d.gov_r, dims = 2)) .+ vec(sum(d.inv_r, dims = 2)) .+
           vec(sum(d.invnt_r, dims = 2)) .+ d.exp0
    @test isapprox(uses, d.x0; rtol = 1e-9)
    col(res, r, c) = res.regional[res.regional.region .== d.regions[r], c]
    # the rule reads lagged income, so biting needs a sizeable shock and own-period pricing
    gy(; kw...) = dynoff(n_periods = 3, gov_income_elasticity = 2.0,
                         indexation = :current,
                         phil = (s, t) -> t >= 2 ? 0.9 : 1.0; kw...)
    iy(; kw...) = dynoff(n_periods = 3, investment_closure = :keynesian,
                         investment_adj_speed = 0.5,
                         epsilon = (r, t) -> (r == d.regions[1] && t >= 2) ? 0.05 : 0.0;
                         kw...)
    # destock_pricing selects the price the release is netted at
    rn = argmax(pb.dn)
    inn = argmin(d.invnt_r[:, rn])
    # regeneration guard; the holder must also stock, or it has no :inventories row
    @test pb.dn[rn] > 0 && pb.n[rn] > 0 && d.invnt_r[inn, rn] < 0
    ss = (d.sectors[ig], d.sectors[iv], d.sectors[inn])
    ps = (s, t) -> (t >= 2 && s in ss) ? 0.85 : 1.0
    cp(cr; kw...) = dynoff(n_periods = 2, indexation = :current, current_residual = cr,
                           phil = ps; kw...)
    tgt = (pb.g[rg] - dg, pb.i[rin] - di, pb.n[rn] - pb.dn[rn])
    deliv(res) = (col(res, rg, :government), col(res, rin, :investment),
                  col(res, rn, :inventories))
    lp(; kw...) = dynoff(n_periods = 3, phil = ps; kw...)
    # the pricing nets a nominal budget, which deficit_closure = :real replaces by a real target
    for hh in (:rule, :propensity)
        mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional, household = hh,
                                   deficit_closure = :anticipated))
        f(o) = (reset_model!(mm); run_dynamics(mm, o))
        r1 = f(dynoff(n_periods = 1))
        @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
        @test all(isapprox.(r1.agg.gdp, 1.0; atol = 1e-6))
        # the fork's runs at a looser budget tolerance
        gg = col(f(gy(current_rtol = 1e-6)), rg, :government)
        gn = col(f(gy(gov_scale_base = :net, current_rtol = 1e-6)), rg, :government)
        @test gg[1] ≈ gn[1]                    # the scale is one at the base year
        # the income response need not take the shock's sign, so the fork is read off dg (1 - sc)
        sc = (gg[3] + dg) / pb.g[rg]
        @test abs(sc - 1) > 1e-3
        @test isapprox(gn[3] - gg[3], dg * (1 - sc); rtol = 0.2)
        # the rule's pool reinvests all of a change in its saving, a loop that grows here
        fk(o) = hh === :propensity ? f(o) : test_warns(() -> f(_with(o; unstable_pool = :warn)),
            POOL_ROOT_WARN; allow = (r"^no positive benchmark saving in .+, left out of the",))
        hh === :rule && @test_throws POOL_ROOT_REFUSAL f(iy())
        ia = col(fk(iy()), rin, :investment)
        @test !isapprox(ia, col(fk(iy(investment_scale_base = :net)), rin, :investment);
                        rtol = 1e-6)
        # the propensity refuses a consumption residual, so investment takes it there
        cr, held = hh === :rule ? (:consumption, [1, 2, 3]) : (:investment, [1, 3])
        gI, iI, nI = deliv(f(cp(cr)))
        gM, iM, nM = deliv(f(cp(cr; destock_pricing = :market)))
        # both settings replicate at the base year, per region and per category
        @test all(isapprox.((gI[1], iI[1], nI[1]), tgt; rtol = 1e-6))
        @test all(isapprox.((gM[1], iM[1], nM[1]), tgt; rtol = 1e-6))
        # :market at own-period prices funds the rule target exactly
        @test all(isapprox.([gM[2], iM[2], nM[2]][held], [tgt...][held]; rtol = 1e-6))
        # materiality: the :index gap dwarfs that tolerance, so the line above cannot pass
        @test all(abs.([gI[2], iI[2], nI[2]] .- [tgt...])[held] .>
                  1e-3 .* [dg, di, pb.dn[rn]][held])
        # under :lagged the forks coincide while the lags are benchmark and part after
        rL0, rL = f(lp()), f(lp(destock_pricing = :market))
        for (cn, r_, sc_) in ((:government, rg, dg), (:investment, rin, di),
                              (:inventories, rn, pb.dn[rn]))
            a, b = col(rL0, r_, cn), col(rL, r_, cn)
            @test isapprox(b[2], a[2]; rtol = 1e-8)
            @test abs(b[3] - a[3]) > 1e-3 * sc_
        end
    end
    # under :real the government buys its net target, whichever price the release is netted at
    mr = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               deficit_closure = :real))
    fr(o) = (reset_model!(mr); run_dynamics(mr, o))
    gg = col(fr(gy()), rg, :government)
    gn = col(fr(gy(gov_scale_base = :net)), rg, :government)
    sc = (gg[3] + dg) / pb.g[rg]
    @test abs(sc - 1) > 1e-3
    @test isapprox(gn[3] - gg[3], dg * (1 - sc); rtol = 1e-9)
    for pr in (:index, :market)
        gv = col(fr(cp(:investment; destock_pricing = pr)), rg, :government)
        @test gv[2] ≈ tgt[1] rtol = 1e-9
    end

    # under :balanced the target reaches GSC, which pins the gross activity level
    mb = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               fiscal = :balanced, fiscal_tax_form = :additive,
                               tax_incidence = :source_region))
    fb(o) = (reset_model!(mb); run_dynamics(mb, o))
    gb(; kw...) = dynoff(n_periods = 3, gov_income_elasticity = 2.0,
                         phil = (s, t) -> t >= 2 ? 0.9 : 1.0; kw...)
    # gov_scaling is national, so only the destocking region's target is remapped
    gsc(r) = value(mb.m[:GSC][d.regions[r]])
    other = findfirst(r -> r != rg && pb.dg[r] == 0, 1:R)
    bn = col(fb(gb(gov_scale_base = :net)), rg, :government)[3]
    @test abs(gsc(other) - 1) > 1e-3                 # the rule has moved off the base
    @test gsc(rg) ≈ _govtarget(gb(gov_scale_base = :net), pb.g[rg], dg, gsc(other))
    @test !isapprox(gsc(rg), gsc(other); rtol = 1e-4)
    @test isapprox(bn, pb.g[rg] * gsc(rg) - dg; rtol = 1e-6)
    fb(gb())
    @test gsc(rg) ≈ gsc(other)                       # the gross base leaves it alone

    @test_throws Refusal fr(dynoff(n_periods = 1, gov_scale_base = :nope))
    @test_throws Refusal fr(dynoff(n_periods = 1, investment_scale_base = :nope))
    @test_throws Refusal fr(dynoff(n_periods = 1, destock_pricing = :nope))
end

@testset "the income-scaled rules replicate where the calibration carries a wedge" begin
    # the rules compare realised income to a base carrying the closure wedge, added back here
    d = load_data(datadir("example_small"))
    # the wedge must be material against the flatness tolerance, or a broken anchor passes
    @test maximum(d.wedge_r ./ d.bhi_r) > 1e-3
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               gov_scaling = :regional))
    f(o) = (reset_model!(mm); run_dynamics(mm, o).regional)
    flat(fr, c) = all(r -> (v = fr[fr.region .== r, c]; all(isapprox.(v, v[1];
                      rtol = 1e-6))), d.regions)
    @test flat(f(dynoff(n_periods = 3, gov_income_elasticity = 1.0)), :government)
    @test flat(f(dynoff(n_periods = 3, investment_closure = :keynesian)), :investment)
end

@testset "the base resolvers, which no fixture reaches on the government path" begin
    # no fixture destocks government, so that fork is arithmetic only; investment survives
    dy = dynoff()
    @test _invbase(dy, true, 10.0, 2.0, 1.5) ≈ 13.0       # :auto, gross per region
    @test _invbase(dy, false, 10.0, 2.0, 1.5) ≈ 12.0      # :auto, netted nationally
    @test _invbase(dynoff(investment_scale_base = :gross), false, 10.0, 2.0, 1.5) ≈ 13.0
    @test _invbase(dynoff(investment_scale_base = :net), true, 10.0, 2.0, 1.5) ≈ 12.0
    @test _govbase(dy, 10.0, 2.0, 1.5) ≈ 13.0
    @test _govbase(dynoff(gov_scale_base = :net), 10.0, 2.0, 1.5) ≈ 12.0
    @test _govtarget(dy, 10.0, 2.0, 1.5) ≈ 1.5
    gs = _govtarget(dynoff(gov_scale_base = :net), 10.0, 2.0, 1.5)
    @test 10 * gs - 2 ≈ (10 - 2) * 1.5                    # GSC delivers the net target
    @test _govtarget(dynoff(gov_scale_base = :net), 10.0, 0.0, 1.5) ≈ 1.5
    # funding nets the release at the index (:index) or at its own value in rel (:market)
    mk = dynoff(destock_pricing = :market)
    @test _govfund(dy, 1.1, 10.0, 2.0, 1.5, 99.0) ≈ 1.1 * (10 * 1.5 - 2)
    @test _govfund(mk, 1.1, 10.0, 2.0, 1.5, 2.4) ≈ 1.1 * 10 * 1.5 - 2.4
    @test _govfund(dynoff(destock_pricing = :market, gov_scale_base = :net),
                   1.1, 10.0, 2.0, 1.5, 2.4) ≈ 1.1 * ((10 - 2) * 1.5 + 2) - 2.4
    @test _invfund(mk, 1.1, true, 10.0, 2.0, 1.5, 2.4) ≈ 1.1 * 10 * 1.5 - 2.4
    @test _invfund(mk, 1.1, false, 10.0, 2.0, 1.5, 2.4) ≈
          1.1 * ((10 - 2) * 1.5 + 2) - 2.4
    @test _nbfund(dy, 1.1, 10.0, 2.0, 99.0) ≈ 1.1 * 8
    @test _nbfund(mk, 1.1, 10.0, 2.0, 2.4) ≈ 1.1 * 10 - 2.4
    # the guard tests the funded real base under :index, the gross target under :market
    @test _ibcheckq(dy, 5.0, 2.0) == 5.0
    @test _ibcheckq(mk, 5.0, 2.0) == 7.0
    @test_throws RunStop _check_ibud(_ibcheckq(dy, -1.0, 2.0), 2, "RegionA")
    @test _check_ibud(_ibcheckq(mk, -1.0, 2.0), 2, "RegionA") === nothing
    # GSC is a real activity target, so the pricing leaves it alone on either base
    @test _govtarget(mk, 10.0, 2.0, 1.5) == _govtarget(dy, 10.0, 2.0, 1.5)
    @test _govtarget(dynoff(destock_pricing = :market, gov_scale_base = :net),
                     10.0, 2.0, 1.5) ≈ gs
end

@testset "national inventory destocking under both pricings" begin
    d = load_data(datadir("example_small"))
    nb = national_budgets(d)
    net = vec(sum(d.invnt_r, dims = 2))
    ns = d.sectors[net .< 0]
    # a regeneration that loses the release would make the departure test vacuous
    @test nb.dn / d.n0 > 1e-3
    @test nb.n - nb.dn ≈ d.n0
    ps = (s, t) -> (t >= 2 && s in ns) ? 0.85 : 1.0
    # the only route to the !pub branch of relcells under :market; :consumption is rule-only
    for (hh, cr) in ((:rule, :consumption), (:propensity, :investment))
        mm = build(d, ModelOptions(trade = :mrio, household = hh))
        # the market identity holds at the converged fixed point, so keep current_rtol
        deliver(pr) = (reset_model!(mm);
            run_dynamics(mm, dynoff(n_periods = 2, indexation = :current,
                current_residual = cr, destock_pricing = pr, phil = ps)))
        mk, ix = deliver(:market), deliver(:index)
        @test all(isapprox.(mk.agg.inventories, 1.0; atol = 1e-6))
        @test isapprox(ix.agg.inventories[1], 1.0; atol = 1e-6)
        @test abs(ix.agg.inventories[2] - 1) > 1e-5
    end
end

@testset "the consumption-tax instrument clears the budget with the take split" begin
    ds = load_data(datadir("example_big"); consumer_tax_split = :final_use,
                   profit_income = :auto)
    mt = build(ds, ModelOptions(trade = :mrio, public_agents = :regional,
                                fiscal = :balanced, fiscal_instrument = :tc,
                                tax_incidence = :source_region))
    rt = run_dynamics(mt, dynoff(n_periods = 2,
                                 epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.05 : 0.0))
    for r in ds.regions
        g = rt.regional[rt.regional.region .== r, :government]
        @test isapprox(g[2], g[1]; rtol = 1e-6)
    end
    @test any(abs.(rt.regional.fiscal_scale[length(ds.regions) + 1:end] .- 1) .> 1e-6)
end

@testset "the additive production-tax instrument" begin
    d = load_data(datadir("example_small"))
    @test_throws Refusal build(d, ModelOptions(fiscal_tax_form = :nope))
    # the surcharge base is gross output, positive in every region
    ma = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               fiscal = :balanced, fiscal_tax_form = :additive,
                               tax_incidence = :source_region))
    rb = run_dynamics(ma, dynoff(n_periods = 2))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-6))   # replicates at FSC = 1
    @test all(isapprox.(rb.regional.fiscal_scale, 1.0; atol = 1e-6))
    reset_model!(ma)
    ra = run_dynamics(ma, dynoff(n_periods = 3,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0))
    for r in d.regions
        rows = ra.regional[ra.regional.region .== r, :]
        @test isapprox(rows.government[3], rows.government[1]; rtol = 1e-6)
    end
    # the instrument less one is the surcharge in rate points, so it stays small
    de = ra.regional[ra.regional.region .== "RegionA", :]
    @test 1e-4 < abs(de.fiscal_scale[3] - 1) < 0.2
end

@testset "the debt block: incidence, the anchor floor and a ratio target" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    dp = (r, t) -> 0.02 * d.g0 + (t >= 2 ? 0.01 * d.g0 : 0.0)
    # an opening stock for the coupon to compound, unsteered
    go(; kw...) = (reset_model!(mm); run_dynamics(mm,
        dynoff(n_periods = 4, debt_interest = 0.05, debt0 = 0.05 * d.g0, debt_feedback = :none,
               epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0; kw...)))
    a, b = go(), go(debt_interest_incidence = :government)
    @test all(a.regional.debt[1:length(d.regions)] .> 0)   # not a vacuous comparison
    # a paid coupon is borrowed and endowed, so delivery and the stock match unfunded
    @test a.regional.government ≈ b.regional.government rtol = 1e-9
    @test a.regional.debt ≈ b.regional.debt rtol = 1e-9
    @test a.regional.income ≈ b.regional.income rtol = 1e-9
    c = go(debt_interest_incidence = :government, indexation = :current)
    @test c.regional.debt ≈ go(indexation = :current).regional.debt rtol = 1e-5
    # a held deficit is the headline, so the coupon displaces purchases; delivery is pinned
    mb = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               fiscal = :balanced, fiscal_tax_form = :additive,
                               tax_incidence = :source_region))
    gb(; kw...) = (reset_model!(mb); run_dynamics(mb, dynoff(n_periods = 3,
        debt_interest = 0.05, debt0 = 0.05 * d.g0; kw...)))
    ga, gg = gb(), gb(debt_interest_incidence = :government)
    @test ga.regional.government ≈ gg.regional.government rtol = 1e-9
    R3 = ga.regional.period .== 3    # every government's own instrument raises its coupon
    @test all(abs.(ga.regional.fiscal_scale[R3] .- gg.regional.fiscal_scale[R3]) .> 1e-7)
    @test gg.regional.debt ≈ ga.regional.debt ./ 1.05 .^ (ga.regional.period .- 1) rtol = 1e-9
    @test all(isapprox.(go(debt_interest = 0.0).regional.debt,
                        go(debt_interest = 0.0,
                           debt_interest_incidence = :government).regional.debt;
                        atol = 1e-9))          # with no coupon the two coincide
    @test_throws Refusal go(debt_interest_incidence = :nope)
    # the anchor scale holds the level under :require; :strict declines it and the held deficit
    reset_model!(mb)
    @test maximum(run_dynamics(mb, DynOptions(n_periods = 2)).agg.period) == 2
    @test_throws Refusal run_dynamics(mb, DynOptions(n_periods = 2,
                                                            anchor = :strict))
    # the target steers a level stock towards a debt ratio, contracting each period
    reset_model!(mb)
    rt = run_dynamics(mb, DynOptions(n_periods = 4, anchor = :off,
        debt_target = (r, t) -> 0.0, debt_interest = 0.02,
        debt0 = 0.1 .* public_budgets(mb.d, mb.opts).g,
        debt_accumulation = :deficit, report_detail = :extended))
    @test maximum(rt.agg.period) == 4
    for k in 1:length(d.regions)
        dk = rt.regional.debt[k:length(d.regions):end]
        @test dk[2] ≈ 1.02 * dk[1] + rt.regional.deficit[length(d.regions) + k] rtol = 1e-9
        @test abs(dk[4] - dk[3]) < 0.6 * abs(dk[3] - dk[2]) < 0.36 * abs(dk[2] - dk[1])
    end
    @test_throws Refusal run_dynamics(mb, DynOptions(n_periods = 2, anchor = :off,
        debt_target = (r, t) -> 0.3, debt0 = 0.1 * d.g0))      # a deviation stock
    @test_throws Refusal run_dynamics(mb, DynOptions(n_periods = 2,
        debt_accumulation = :nope))
    @test_throws Refusal run_dynamics(mb, DynOptions(n_periods = 2,
        anchor = :off, debt_target = (r, t) -> 0.0, gdef_path = dp))
end

@testset "the direct-tax carve and the benefit outlay" begin
    de = load_data(datadir("example_big"); profit_income = :auto)
    base = ModelOptions(trade = :mrio, public_agents = :regional)
    carve = ModelOptions(trade = :mrio, public_agents = :regional,
                         income_tax = :data, benefit_share = 0.10)
    r0 = run_dynamics(build(de, base), dynoff(n_periods = 3))
    r1 = run_dynamics(build(de, carve), dynoff(n_periods = 3))
    # the carve is a recalibration, so the base year is untouched in every column
    @test maximum(abs.(r1.sectoral.output .- 1)) < 1e-9
    p1(r) = r.regional[r.regional.period .== 1, :]
    @test p1(r1).consumption ≈ p1(r0).consumption
    @test p1(r1).gdp ≈ p1(r0).gdp
    # the tax is in the accounts, so holding the rate leaves the baseline flat
    rd = run_dynamics(build(de, carve), dynoff(n_periods = 3, income_tax_rate = :data))
    for r in de.regions
        c = rd.regional[rd.regional.region .== r, :consumption]
        @test all(isapprox.(c, c[1]; rtol = 1e-6))
    end
    # revenue without expenditure puts a small government into surplus
    ty = income_tax_rates(de, carve)
    ch = findfirst(==("RegionC"), de.regions)
    @test ty[ch] * de.bhi_r[ch] > public_budgets(de, base).gdef[ch]
    @test all(fiscal_transfer0(de, base) .== 0)         # neither is on by default
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, income_tax = 1.5))
    @test_throws Refusal build(load_data(datadir("example_small")),
                                      ModelOptions(income_tax = :data))
end

@testset "reported revenue is what the instrument levies, under either tax form" begin
    d = load_data(datadir("small_one_region_b"))
    S = d.sectors
    @test !any(<(0), d.tax_floor0)          # no transfer, so the held floor scales the whole rate
    # a transfer on one taxed sector, tax0 and kd0 untouched, so the benchmark is the same
    j = findfirst(>(0), d.tax0)
    dh = _with(d; tax_floor0 = [i == j ? -0.5 * d.tax0[j] : 0.0 for i in eachindex(S)])
    go(dd, form, fl) = (mm = build(dd, ModelOptions(fiscal = :balanced, fiscal_instrument = :ty,
                                                    fiscal_tax_form = form, fiscal_tax_floor = fl));
                        (mm, run_dynamics(mm, dynoff(n_periods = 2, report_detail = :extended,
                                                     epsilon = (r, t) -> t >= 2 ? 0.1 : 0.0))))
    runs = Dict((dd === d, form) => go(dd, form, :held)
                for (dd, form) in ((d, :scale), (d, :additive), (dh, :scale)))
    for ((plain, form), (mm, r)) in runs
        dd = plain ? d : dh
        f = value(mm.m[:FSC])
        @test abs(f - 1) > 1e-4
        ty(i) = value(mm.m[:ty][S[i]])
        tf(i) = dd.tax_floor0[i] / dd.x0[i]
        eff(i) = form == :additive ? ty(i) + f - 1 :
                 dd.tax_floor0[i] < 0 ? ty(i) * f + tf(i) * (1 - f) : ty(i) * f
        levied = sum(eff(i) * pd_price(mm, i) * dd.x0[i] * value(mm.m[:Y][S[i]])
                     for i in eachindex(S)) + dd.tc0[1] * value(mm.m[:CBUD][dd.regions[1]])
        @test r.regional.tax_revenue[2] ≈ levied rtol = 1e-9
        # the model levies the reported rate on the transfer's sector
        lv = [value(MPSGE.tax(t)) for N in MPSGE.taxes(mm.m[:Y][S[j]], mm.m[:GOVT])
              for t in MPSGE.taxes(N) if N isa MPSGE.Output && MPSGE.tax_agent(t) == mm.m[:GOVT]]
        @test !isempty(lv) && all(isapprox.(lv, eff(j); rtol = 1e-12))
    end
    # scaling the transfer with the rate builds the model that has no transfer, bit for bit
    @test isequal(go(dh, :scale, :scaled)[2].regional, runs[(true, :scale)][2].regional)
    @test_throws unknown_value(:fiscal_tax_floor, :nope) build(d,
        ModelOptions(fiscal_tax_floor = :nope))
    @test_throws r"carries none" build(d, ModelOptions(fiscal = :balanced,
                                                      fiscal_tax_floor = :scaled))
end

@testset "the scaled :ty instrument holds the capital floor's transfer" begin
    d = load_data(datadir("example_big"))
    S = d.sectors
    # a transfer on the largest taxed sector, tax0 and kd0 untouched, so the benchmark is the same
    j = argmax(d.tax0)
    dh = _with(d; tax_floor0 = [i == j ? -0.5 * d.tax0[j] : 0.0 for i in eachindex(S)])
    k = findfirst(i -> i != j && dh.ty0[i] > 0, eachindex(S))
    mm = build(dh, ModelOptions(trade = :mrio, fiscal = :balanced))
    fv = MPSGE.get_variable(mm.m[:FSC])
    # the rates on the output legs with the instrument at 1.1, every parameter at its value
    rates(i) = [value(v -> v == fv ? 1.1 : fix_value(v), MPSGE.tax(t))
                for N in MPSGE.taxes(mm.m[:Y][S[i]], mm.m[:GOVT]) for t in MPSGE.taxes(N)
                if N isa MPSGE.Output && MPSGE.tax_agent(t) == mm.m[:GOVT]]
    tf = dh.tax_floor0[j] / dh.x0[j]
    @test !isempty(rates(j)) && all(isapprox.(rates(j), (dh.ty0[j] - tf) * 1.1 + tf; rtol = 1e-12))
    @test !isempty(rates(k)) && all(isapprox.(rates(k), dh.ty0[k] * 1.1; rtol = 1e-12))
    @test_throws r"builds no scaled :ty instrument" build(dh, ModelOptions(trade = :mrio,
        fiscal_tax_floor = :scaled))
    @test_throws r"builds no scaled :ty instrument" build(dh, ModelOptions(trade = :mrio,
        fiscal = :balanced, fiscal_tax_form = :additive, fiscal_tax_floor = :scaled))
    # observed rates all zero: refused when held, a negative net base when scaled with them
    dz = _with(dh; tax0 = dh.tax_floor0, ty0 = dh.tax_floor0 ./ dh.x0)
    @test_throws r"observed benchmark output-tax rates, all zero" build(dz,
        ModelOptions(trade = :mrio, fiscal = :balanced))
    @test_throws r"net base is not positive in the world" build(dz,
        ModelOptions(trade = :mrio, fiscal = :balanced, fiscal_tax_floor = :scaled))
end

@testset "the carves compose on one saving state and the transfer is netted current" begin
    d = load_data(datadir("example_small"))
    o = ModelOptions(payroll_tax = 0.1, income_tax = 0.2)
    m = build(d, o)
    ftx0 = fiscal_transfer0(m.d, o)
    lr = [sum(d.l0[sectors_in(d, i)]) for i in eachindex(d.regions)]
    kr = [sum(d.kd0[sectors_in(d, i)]) for i in eachindex(d.regions)]
    @test m.d.savinv0_r .- m.d.borrow0_r ≈ 0.9 .* lr .+ kr .- d.c0_r .- ftx0
    # the payroll take opens a wedge; the transfer taxes the carve's base, so no period-2 jump
    r = run_dynamics(m, dynoff(n_periods = 3))
    @test maximum(abs.(r.sectoral.output .- 1)) < 1e-8
    @test [value(m.m[:FTX][x]) for x in d.regions] ≈ ftx0 rtol = 1e-9
    # a rate step is netted off the anticipated deficit at its current value, not last period's
    ant(o) = o(income_tax = 0.2, deficit_closure = :anticipated)
    ma = build(d, ant(ruleopts))
    run_dynamics(ma, dynoff(n_periods = 2, income_tax_rate = 0.2))
    mb = build(d, ant(ruleopts))
    run_dynamics(mb, dynoff(n_periods = 2, income_tax_rate = 0.4))
    dftx = sum(value(mb.m[:FTX][x]) - value(ma.m[:FTX][x]) for x in d.regions)
    @test dftx > 0
    @test value(mb.m[:GDEF]) - value(ma.m[:GDEF]) ≈ -dftx rtol = 1e-9
    # under the propensity the step is netted as anticipated on last period's base
    pa = build(d, ant(ModelOptions))
    run_dynamics(pa, dynoff(n_periods = 1))
    v1 = [value(x) for x in pa.hh.bb]
    reset_model!(pa)
    run_dynamics(pa, dynoff(n_periods = 2, income_tax_rate = 0.2))
    pq = build(d, ant(ModelOptions))
    run_dynamics(pq, dynoff(n_periods = 2, income_tax_rate = 0.4))
    @test value(pq.m[:GDEF]) - value(pa.m[:GDEF]) ≈
          -0.2 * sum(pa.d.bhi_r .* v1 ./ pa.hh.b0) rtol = 1e-9
    # reported saving deducts the transfer
    r0 = run_dynamics(build(d, ModelOptions()), dynoff(n_periods = 1))
    m1 = build(d, ModelOptions(income_tax = 0.2))
    r1 = run_dynamics(m1, dynoff(n_periods = 1))
    @test r1.regional.savings[1] - r0.regional.savings[1] ≈
          -fiscal_transfer0(m1.d, m1.opts)[1]
end

@testset "all three carves compose on the shipped fixture: \
          saving, net foreign lending and replication" begin
    p = load_data(datadir("example_small"); profit_income = :auto)
    R = length(p.regions)
    W = Matrix{Float64}(I, R, R); W[1, R] = 0.2; W[R, R] = 0.8
    o3 = ModelOptions(trade = :mrio, public_agents = :regional, capital_ownership = W,
                      payroll_tax = 0.1, income_tax = 0.2)
    m3 = build(p, o3)
    lr = [sum(p.l0[sectors_in(p, i)]) for i in 1:R]
    kr = [sum(p.kd0[sectors_in(p, i)]) for i in 1:R]
    @test m3.d.savinv0_r .- m3.d.borrow0_r ≈
          0.9 .* lr .+ W * kr .- p.c0_r .- fiscal_transfer0(m3.d, o3)
    @test abs(sum(ca_benchmark(m3.d, o3))) < 1e-6 * sum(p.x0)
    r3 = run_dynamics(m3, dynoff(n_periods = 3))
    @test maximum(abs.(r3.sectoral.output .- 1)) < 1e-8
    @test [value(m3.m[:FTX][x]) for x in p.regions] ≈ fiscal_transfer0(m3.d, o3)
end

@testset "the realised deficit holds the net outlay at the rule" begin
    d = load_data(datadir("example_small"))
    o(c) = ModelOptions(income_tax = 0.2, deficit_closure = c)
    ma, mr = build(d, o(:anticipated)), build(d, o(:realised))
    flat = dynoff(n_periods = 3)
    ba, br = run_dynamics(ma, flat), run_dynamics(mr, flat)
    @test br.agg.gdp ≈ ba.agg.gdp rtol = 1e-8
    @test br.agg.government ≈ ba.agg.government rtol = 1e-8
    # a rate step on a moved base: the solved deficit delivers the rule, the anticipated one not
    rel(mm) = sum(value(mm.m[:PD][mm.d.sectors[i]]) * -g
                  for (i, g) in enumerate(vec(sum(mm.d.gov_r, dims = 2))) if g < 0; init = 0.0)
    outlay(mm) = value(mm.m[:PG]) * value(mm.m[:GA]) * national_budgets(mm.d).g - rel(mm)
    step = dynoff(n_periods = 2, income_tax_rate = 0.4, phil = (s, t) -> t >= 2 ? 1.05 : 1.0)
    reset_model!(ma); reset_model!(mr)
    run_dynamics(ma, step); run_dynamics(mr, step)
    @test outlay(mr) ≈ value(mr.m[:GRULE]) rtol = 1e-8
    @test abs(outlay(ma) / value(mr.m[:GRULE]) - 1) > 1e-4
    # the stock accumulates the solved deficit
    reset_model!(mr)
    rd = run_dynamics(mr, dynoff(n_periods = 3, debt0 = 1e5, debt_interest = 0.03,
                                 debt_accumulation = :deficit,
                                 phil = (s, t) -> t >= 2 ? 1.05 : 1.0))
    da = rd.regional.debt[rd.regional.region .== d.regions[1]]
    @test da[3] ≈ 1.03 * da[2] + value(mr.m[:GDEF]) rtol = 1e-9
    # regional agents under the active anchor: each outlay is the scaled rule
    dp = load_data(datadir("example_small"))
    epsde = DynOptions(n_periods = 3, epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0)
    mg = build(dp, ModelOptions(public_agents = :regional, deficit_closure = :realised))
    rg = run_dynamics(mg, epsde)
    @test maximum(rg.agg.period) == 3
    function rout(mm, ri, r)
        g = public_budgets(mm.d, mm.opts).g[ri]
        return value(mm.m[:PG][r]) * value(mm.m[:GA][r]) * g -
               sum(value(mm.m[:PD][mm.d.sectors[i]]) * -mm.d.gov_r[i, ri]
                   for i in eachindex(mm.d.sectors) if mm.d.gov_r[i, ri] < 0; init = 0.0)
    end
    for (ri, r) in enumerate(dp.regions)
        @test rout(mg, ri, r) ≈ value(mg.m[:ANC]) * value(mg.m[:GRULE][r]) rtol = 1e-8
    end
    # one national agent under the active anchor, whose scale has moved off one
    mn = build(dp, ModelOptions(deficit_closure = :realised))
    run_dynamics(mn, epsde)
    @test abs(value(mn.m[:ANC]) - 1) > 1e-3
    @test outlay(mn) ≈ value(mn.m[:ANC]) * value(mn.m[:GRULE]) rtol = 1e-8
    # a live external account pins the index, so each regional outlay is its rule unscaled
    dx = load_data(datadir("small_open"))
    mx = build(dx, ModelOptions(public_agents = :regional, deficit_closure = :realised))
    @test !haskey(MPSGE.object_dict(mx.m), :ANC)
    @test maximum(run_dynamics(mx, epsde).agg.period) == 3
    for (ri, r) in enumerate(dx.regions)
        @test rout(mx, ri, r) ≈ value(mx.m[:GRULE][r]) rtol = 1e-8
    end
    @test_throws r"fiscal = :balanced holds the deficit" build(d, ModelOptions(
        fiscal = :balanced, fiscal_instrument = :lump_sum, deficit_closure = :realised))
    @test_throws Refusal build(d, ModelOptions(deficit_closure = :nope))
end

@testset "the default realised deficit converges and iterates its rule at own prices" begin
    dp = load_data(datadir("example_small"))
    ms = build(dp, ModelOptions(public_agents = :regional))
    @test ms.opts.deficit_closure === :realised
    rs = run_dynamics(ms, DynOptions(n_periods = 30, capital_accum = true,
                                     phil = (s, t) -> t >= 3 ? 1.02 : 1.0))
    @test maximum(rs.agg.period) == 30
    @test all(diff(abs.(diff(rs.agg.gdp)[end-9:end])) .< 0)
    # the rule priced at the period's own prices funds the real target at the fixed point
    mc = build(dp, ModelOptions(public_agents = :regional))
    # the investment residual, so the government budget alone meets its real target
    cur = DynOptions(n_periods = 4, indexation = :current, phil = (s, t) -> t >= 2 ? 1.02 : 1.0,
                     epsilon = (r, t) -> t >= 3 ? 0.05 : 0.0, current_residual = :investment)
    rc = run_dynamics(mc, cur)
    @test all(rc.status.status .== "LOCALLY_SOLVED")
    @test all(rc.status.budget_resid[2:end] .< cur.current_rtol)
    @test all(isapprox.(rc.agg.government, 1.0; atol = 1e-7))
    pb = public_budgets(mc.d, mc.opts)
    for (ri, r) in enumerate(dp.regions)
        @test value(mc.m[:GRULE][r]) ≈ value(mc.m[:PG][r]) * (pb.g[ri] - pb.dg[ri]) rtol = 1e-7
    end
    rg = run_dynamics(build(dp, ModelOptions(public_agents = :regional)),
                      DynOptions(n_periods = 3, indexation = :current,
                                 current_residual = :government,
                                 phil = (s, t) -> t >= 2 ? 1.02 : 1.0))
    @test all(rg.status.budget_resid[2:end] .< cur.current_rtol)
end

@testset "the real deficit closure holds real spending" begin
    d = load_data(datadir("small_one_region"))
    @test deficit_closure_of(ModelOptions(deficit_closure = :auto)) === :realised
    @test deficit_closure_of(ModelOptions(deficit_closure = :auto, fiscal = :balanced)) ===
          :anticipated
    @test build(d, ModelOptions(deficit_closure = :auto)).opts.deficit_closure === :realised
    for c in (:real, :realised)
        @test_throws r"fiscal = :balanced holds the deficit" build(d, ModelOptions(
            fiscal = :balanced, fiscal_instrument = :lump_sum, deficit_closure = c))
    end
    @test_throws r"current_residual = :government" run_dynamics(
        build(d, ModelOptions(deficit_closure = :real)),
        dynoff(n_periods = 2, indexation = :current, current_residual = :government))
    # the paid coupon is borrowed, so real spending holds and the stock takes the deficit
    mr = build(d, ModelOptions(income_tax = 0.2, deficit_closure = :real))
    rd = run_dynamics(mr, dynoff(n_periods = 3, debt0 = 1e5, debt_interest = 0.03,
                                 debt_accumulation = :deficit,
                                 debt_interest_incidence = :government,
                                 phil = (s, t) -> t >= 2 ? 1.05 : 1.0))
    @test maximum(rd.agg.period) == 3
    @test all(isapprox.(rd.agg.government, 1.0; atol = 1e-8))
    @test sum(value(mr.m[:DINT][r]) for r in d.regions) ≈ 0.03 * rd.regional.debt[2] rtol = 1e-9
    @test rd.regional.debt[3] - rd.regional.debt[2] ≈ value(mr.m[:GDEF]) rtol = 1e-9
    # duty spent on top of real spending, lagged a period, or netted under :recycle
    zd = ModelOptions(esub_imp = 2.0, import_duty = Dict(s => 0.0 for s in d.sectors),
                      deficit_closure = :real)
    @test haskey(MPSGE.object_dict(build(d, zd).m), :GSPD)
    @test !haskey(MPSGE.object_dict(mr.m), :GSPD)
    path = (s, t) -> t >= 2 ? 0.2 : 0.0
    ms = build(d, zd)
    rs = run_dynamics(ms, dynoff(n_periods = 3, import_duty = path))
    rr = run_dynamics(build(d, zd), dynoff(n_periods = 3, import_duty = path,
                                           tariff_revenue = :recycle))
    @test all(isapprox.(rr.agg.government, 1.0; atol = 1e-8))
    @test rs.agg.government[2] ≈ 1.0 atol = 1e-8
    @test rs.agg.government[3] > rr.agg.government[3] + 5e-4
    @test value(ms.m[:GSPD]) > 0
    # a duty from the first period, to iterate the spent duty there
    dz = _start_run(build(d, zd), dynoff(n_periods = 2, import_duty = (s, t) -> 0.01))
    @test _period!(dz, 1) && all(>(0), dz.dutyrec)
    sc = dz.pub ? max.(dz.pb.g, 1e-9) : [max(dz.nb.g, 1e-9)]
    @test maximum(abs.(dz.dutyrec .- value.(dz.gspdvar.(1:dz.nagent))) ./ sc) <
          DynOptions().current_rtol
    d1 = copy(dz.dutyrec)
    @test _period!(dz, 2)
    @test value.(dz.gspdvar.(1:dz.nagent)) == d1
    rc = run_dynamics(build(d, zd), dynoff(n_periods = 3, import_duty = path,
                                           indexation = :current))
    @test maximum(rc.agg.period) == 3
    @test rc.agg.government[2] > 1 + 5e-4
end

@testset "benefit outlay sized on the unemployment rate" begin
    d = load_data(datadir("small_one_region"))
    u0, b = UR0_DEFAULT, 0.5
    eq = ruleopts(income_tax = 0.2, benefit_share = b * u0 / (1 - u0),
                  labour = fixed_nominal_wage())
    rp = ruleopts(income_tax = 0.2, benefit_share = b,
                  benefit_rule = :replacement, labour = fixed_nominal_wage())
    # a replacement rate b carves the same benchmark as the share b u0/(1 - u0)
    @test fiscal_transfer0(d, eq) == fiscal_transfer0(d, rp)
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0,
                 closure = Dict(d.regions[1] => :scarred))
    meq = build(d, eq); req = run_dynamics(meq, shk)
    mrp = build(d, rp); rrp = run_dynamics(mrp, shk)
    @test all(isapprox.(rrp.agg.gdp[1:2], req.agg.gdp[1:2]; rtol = 1e-9))
    # FTX first diverges at t3, by exactly the caseload term at t2's rate and wage
    r2 = rrp.regional[rrp.regional.period .== 2, :]
    u2, w2, e2 = r2.unemployment[1], r2.wage[1], r2.employment[1]
    @test u2 > u0
    dpred = b * (w2 * e2 * u2 / (1 - u2) - u0 / (1 - u0) * sum(d.l0))
    @test dpred > 0
    @test isapprox(value(meq.m[:FTX][d.regions[1]]) - value(mrp.m[:FTX][d.regions[1]]),
                   dpred; rtol = 1e-9)
    # the deficit rule nets the transfer at its current value, so real spending never steps
    @test isapprox(value(mrp.m[:GDEF]) - value(meq.m[:GDEF]), dpred; rtol = 1e-9)
    @test isapprox(rrp.agg.gdp[3], req.agg.gdp[3]; rtol = 1e-9)
    # a zero share leaves the rule inert
    z0 = run_dynamics(build(d, ruleopts()), shk)
    z1 = run_dynamics(build(d, ruleopts(benefit_rule = :replacement)), shk)
    @test isapprox(z1.agg.gdp, z0.agg.gdp; rtol = 1e-12)
    # a passive region's outlay stays at its benchmark carve
    d2 = load_data(datadir("example_small"))
    po = ModelOptions(income_tax = 0.2, benefit_share = b,
                      benefit_rule = :replacement,
                      behavioural_regions = ["RegionA"],
                      labour = fixed_nominal_wage())
    p2 = build(d2, po)
    run_dynamics(p2, dynoff(n_periods = 2))
    @test isapprox(value(p2.m[:FTX]["RegionB"]), fiscal_transfer0(d2, po)[2];
                   rtol = 1e-6)
    # under skills the outlay reads the exact lagged bill, its skill covariance included
    de = load_data(datadir("example_big"))
    so = ruleopts(trade = :mrio, skills = true, income_tax = 0.2, benefit_share = b,
                  benefit_rule = :replacement, labour = fixed_nominal_wage())
    cut = (r, k, t) -> (r == "RegionB" && k == "high" && t >= 2) ? 0.8 : 1.0
    m2 = build(de, so)
    run_dynamics(m2, dynoff(n_periods = 2, lref_skill = cut))
    e2, wb2 = _wage_emp(m2, "RegionB")
    @test !isapprox(wb2, wage_index(m2, "RegionB") * e2; rtol = 1e-6)
    fr = findfirst(==("RegionB"), de.regions)
    u2 = unemployment_rate(m2, "RegionB")
    pred = 0.2 * (rule_income(m2, "RegionB", dynoff())[1] + m2.d.wedge_r[fr]) *
           consumer_price(m2, "RegionB") - b * wb2 * u2 / (1 - u2)
    m3 = build(de, so)
    run_dynamics(m3, dynoff(n_periods = 3, lref_skill = cut))
    @test isapprox(value(m3.m[:FTX]["RegionB"]), pred; rtol = 1e-9)
    @test_throws Refusal build(d, ModelOptions(benefit_rule = :nope))
end

@testset "the consumption-tax instrument on per-region rates" begin
    de = load_data(datadir("example_big"))
    o(form) = ModelOptions(trade = :mrio, public_agents = :regional, fiscal = :balanced,
                           fiscal_instrument = :tc, fiscal_tax_form = form,
                           tax_incidence = :source_region)
    dz = load_data(fixture_with("example_big", md -> (foreach(k -> delete!(md, k),
        filter(startswith("consumer_taxes"), collect(keys(md))));
        md["consumer_taxes_total"] = "0.0")))
    @test_throws Refusal build(dz, o(:scale))    # a zero benchmark rate cannot scale
    ma = build(de, o(:additive))
    ra = run_dynamics(ma, dynoff(n_periods = 2,
        epsilon = (r, t) -> (t == 2 && r in ("RegionA", "RoW")) ? 0.1 : 0.0))
    ne = length(de.sectors)
    @test maximum(abs.(ra.sectoral.output[1:ne] .- 1)) < 1e-6
    for r in ("RegionA", "RoW")                        # the surcharge moves, on a zero rate too
        @test abs(value(ma.m[:FSC][r]) - 1) > 1e-4
    end
    for r in de.regions                                # the level delivered each period
        g = ra.regional[ra.regional.region .== r, :government]
        @test isapprox(g[2], g[1]; rtol = 1e-6)
    end
end

@testset "the capital-income wedge" begin
    d = load_data(datadir("example_small"))
    R = length(d.regions)
    iopt = (trade = :mrio, public_agents = :regional, tax_incidence = :source_region)
    t1(res, c) = res.regional[res.regional.period .== 1, c]
    kr = [sum(d.kd0[sectors_in(d, r)]) for r in 1:R]
    @test !_same_opts(ModelOptions(), ModelOptions(capital_tax = 0.0))
    mb = build(d, ModelOptions(; iopt...))
    mk = build(d, ModelOptions(; iopt..., capital_tax = 0.2))
    ext = dynoff(n_periods = 1, report_detail = :extended)
    rb, rk = run_dynamics(mb, ext), run_dynamics(mk, ext)
    @test maximum(abs.(rk.sectoral.output .- 1)) < 1e-8
    for (r, rr) in enumerate(d.regions)
        @test value(mb.m[:GDEF][rr]) - value(mk.m[:GDEF][rr]) ≈ 0.2 * kr[r] rtol = 1e-8
    end
    @test mk.d.kd0 == d.kd0 && mk.d.bhi_r == d.bhi_r
    @test mk.d.wedge_r ≈ d.wedge_r .+ 0.2 .* d.pish_r .* kr
    @test mk.d.savinv0_r .- mk.d.borrow0_r ≈ (d.savinv0_r .- d.borrow0_r) .- 0.2 .* kr
    @test t1(rk, :tax_revenue) .- t1(rb, :tax_revenue) ≈ 0.2 .* kr rtol = 1e-6
    @test t1(rk, :savings) ≈ t1(rb, :savings) .- 0.2 .* kr rtol = 1e-6   # the owner's whole take
    rrb = run_dynamics(build(d, ruleopts(; iopt...)), ext)
    rrk = run_dynamics(build(d, ruleopts(; iopt..., capital_tax = 0.2)), ext)
    @test t1(rrk, :savings) ≈
          t1(rrb, :savings) .- 0.2 .* d.pish_r .* kr rtol = 1e-6   # the rule's share
    drv = (r, t) -> t >= 2 ? 0.1 : 0.0
    rz = run_dynamics(build(d, ModelOptions(; iopt..., capital_tax = 0.0)),
                      dynoff(n_periods = 2, report_detail = :extended, capital_tax = drv))
    @test maximum(abs.(rz.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test all(rz.regional.rental[R+1:2R] .< rz.regional.rental[1:R])
    @test all(rz.regional.tax_revenue[R+1:2R] .> rz.regional.tax_revenue[1:R])
    rp = run_dynamics(build(d, ModelOptions(; iopt..., payroll_tax = 0.0)),
                      dynoff(n_periods = 2, payroll_tax = drv))
    ratio(res) = (res.regional.rental[R+1:2R] ./ res.regional.wage[R+1:2R]) ./
                 (res.regional.rental[1:R] ./ res.regional.wage[1:R])
    @test all(ratio(rz) .< 1) && all(ratio(rz) .< ratio(rp) .< 1.1)   # the wedges part the ratio
    @test all(rp.regional.employment[R+1:2R] .< rp.regional.employment[1:R])   # labour dearer
    @test_throws Refusal build(d, ModelOptions(capital_tax = 1.2))
    @test_throws Refusal build(d, ModelOptions(capital_tax = [0.1, 0.2]))
    @test_throws Refusal build(d, ModelOptions(capital_tax = :nope))
    @test_throws Refusal build(d, ModelOptions(capital_tax = :accounts))
    @test_throws Refusal run_dynamics(build(d, ModelOptions(; iopt...)),
                                             dynoff(n_periods = 2, capital_tax = drv))
    @test_throws Refusal run_dynamics(build(d, ModelOptions(; iopt..., capital_tax = 0.0)),
                                             dynoff(n_periods = 2,
                                                    capital_tax = (r, t) -> t >= 2 ? 1.0 : 0.0))
end

@testset "the capital wedge from the sector accounts" begin
    de = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts)
    R = length(de.regions); ri(n) = findfirst(==(n), de.regions)
    iopt = (trade = :mrio, public_agents = :regional, tax_incidence = :source_region)
    t1(res, c) = res.regional[res.regional.period .== 1, c]
    kd = [sum(de.kd0[sectors_in(de, r)]) for r in 1:R]
    tk = @test_logs((:warn,
                     r"^capital_tax = :accounts: no corporate income tax for RegionC, RoW,"),
                    capital_tax_rates(de, ModelOptions(capital_tax = :accounts)))
    @test tk[ri("RegionA")] ≈ 0.08005900013736174 rtol = 1e-12
    @test tk[ri("RegionB")] ≈ 0.0952029707166865 rtol = 1e-12
    @test tk[ri("RegionC")] == 0 && tk[ri("RoW")] == 0
    tl = capital_tax_rates(de, ModelOptions(capital_tax = :accounts_level))
    @test tl[ri("RegionA")] ≈ 0.05614512506227317 rtol = 1e-12
    @test tl[ri("RegionB")] ≈ 0.09889840573551113 rtol = 1e-12
    ict = findfirst(==(:corp_income_tax), ACCOUNT_ITEMS)
    for r in ("RegionA", "RegionB"); @test tl[ri(r)] * kd[ri(r)] ≈ de.accounts_r[ri(r), ict]; end
    ext = dynoff(n_periods = 1, report_detail = :extended)
    rb = run_dynamics(build(de, ModelOptions(; iopt...)), ext)
    ma = build(de, ModelOptions(; iopt..., capital_tax = :accounts))
    ra = run_dynamics(ma, ext)
    @test maximum(abs.(ra.sectoral.output .- 1)) < 1e-6
    @test t1(ra, :deficit) .- t1(rb, :deficit) ≈ -tk .* kd rtol = 1e-6
    W = Matrix{Float64}(I, R, R); W[ri("RegionB"), ri("RegionA")] = 0.2
    W[ri("RegionA"), ri("RegionA")] = 0.8
    ow = ModelOptions(; iopt..., capital_ownership = W)
    ok = ModelOptions(; iopt..., capital_ownership = W, capital_tax = :accounts)
    mo, mw = build(de, ok), build(de, ow)
    @test maximum(abs.(run_dynamics(mo, ext).sectoral.output .- 1)) < 1e-6
    run_dynamics(mw, ext)      # a solved deficit has no value before the solve
    dgdef = value(mw.m[:GDEF]["RegionA"]) - value(mo.m[:GDEF]["RegionA"])
    @test dgdef ≈ tk[ri("RegionA")] * kd[ri("RegionA")] rtol = 1e-8
    take = tk .* kd
    @test _saving0(mo.d)[ri("RegionB")] ≈
          _saving0(mw.d)[ri("RegionB")] - (W * take)[ri("RegionB")] rtol = 1e-9
    oc = ModelOptions(; iopt..., capital_tax = :accounts, corporate_account = :accounts)
    cr = corporate_rates(de, oc)
    c0 = corporate_rates(de, ModelOptions(corporate_account = :accounts))
    acc = [ri("RegionB"), ri("RegionA"), ri("RegionC")]
    @test cr.tc ≈
          max.(c0.tc .- tk, 0) ./ (1 .- tk)   # the wedge takes its rate off the corporate one
    @test cr.sc ≈ c0.sc && cr.pay[acc] ≈ (1 .- cr.tc .- c0.sc ./ (1 .- tk))[acc]
    @test (cr.pay .* (1 .- tk))[acc] ≈
          (1 .- c0.tc .- c0.sc)[acc]   # the corporate payout is unchanged
    cn = corporate_rates(de, ModelOptions(; iopt..., capital_tax = :accounts,
                                          corporate_account = :accounts,
                                          corporate_distribution = :net))
    n0 = corporate_rates(de, ModelOptions(corporate_account = :accounts,
                                          corporate_distribution = :net))
    @test cn.pay ≈ n0.pay ./ (1 .- tk) && cn.sc[acc] ≈ ((1 .- cn.tc .- cn.pay) .* (1 .- tk))[acc]
    mc = build(de, oc)
    rc = run_dynamics(mc, ext)
    @test maximum(abs.(rc.sectoral.output .- 1)) < 1e-6
    @test corporate_flows(de, oc).tax_src ≈ c0.kappa .* max.(c0.tc .- tk, 0) .* kd
    @test t1(rc, :tax_revenue) .- t1(rb, :tax_revenue) ≈
          take .+ corporate_flows(de, oc).tax_src rtol = 1e-6
    d2 = retax(de; tk_factor = 2.0)
    @test capital_tax_rates(d2, ModelOptions(capital_tax = :accounts)) ≈ 2 .* tk
    @test d2.pish_r ≈ de.pish_r
    @test_throws Refusal capital_tax_rates(retax(de; tk_factor = 20.0),
                                           ModelOptions(capital_tax = :accounts))
    @test capital_tax_rates(d2, ModelOptions(capital_tax = 0.1)) == fill(0.1, R)
end

@testset "the capital fiscal instrument" begin
    d = load_data(datadir("example_small"))
    R = length(d.regions)
    iopt = (trade = :mrio, public_agents = :regional, tax_incidence = :source_region)
    mi = build(d, ModelOptions(; iopt..., fiscal = :balanced, capital_tax = 0.0,
                               fiscal_instrument = :capital))
    r3 = run_dynamics(mi, dynoff(n_periods = 3, report_detail = :extended,
                                 epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0))
    @test all(abs.(r3.regional.fiscal_rate[1:R]) .< 1e-8)
    @test maximum(abs.(r3.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-6
    @test r3.regional.government[2R+1:3R] ≈ r3.regional.government[1:R] rtol = 1e-9
    de = findfirst(==("RegionA"), d.regions)
    @test abs(r3.regional.fiscal_rate[2R+de] - r3.regional.fiscal_rate[de]) > 1e-4
    m1 = build(d, ModelOptions(; iopt..., fiscal = :balanced, capital_tax = 0.0,
                               fiscal_instrument = :capital))
    run_dynamics(m1, dynoff(n_periods = 1,
                            warmstart = true))   # stamps the solved zero, then lifts it
    @test all(start_value(MPSGE.get_variable(m1.m[:TKX][r])) >= KTAX_START for r in d.regions)
    mn = build(d, ModelOptions(trade = :mrio, fiscal = :balanced, capital_tax = 0.0,
                               fiscal_instrument = :capital))
    rn = run_dynamics(mn, dynoff(n_periods = 2, report_detail = :extended,
                                 epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0))
    @test maximum(abs.(rn.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-6
    @test abs(rn.regional.fiscal_rate[R+1]) > 1e-6 &&
          rn.regional.fiscal_rate[R+1] ≈ rn.regional.fiscal_rate[2R] # one common wedge
    @test_throws Refusal build(d, ModelOptions(; iopt..., fiscal = :balanced,
                                               fiscal_instrument = :capital))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, public_agents = :regional,
        tax_incidence = :national_pool, fiscal = :balanced, fiscal_scope = :regional,
        capital_tax = 0.0, fiscal_instrument = :capital))
    @test_throws Refusal run_dynamics(mi, dynoff(n_periods = 2, capital_tax = (r, t) -> 0.1))
end

@testset "observed benefits and the take scaling of the direct tax" begin
    de = load_data(datadir("example_big"))
    carve = (trade = :mrio, income_tax = :data, payroll_tax = :data, capital_tax = :accounts)
    l0(d) = [sum(d.l0[sectors_in(d, ri)]) for ri in eachindex(d.regions)]
    mm = build(de, ModelOptions(; carve..., benefit_share = :data))
    m0 = build(de, ModelOptions(; carve..., benefit_share = 0.0))
    d, hh = mm.d, mm.hh
    live = .!isnan.(d.benefit_rate_r)
    @test (benefit_shares(d, mm.opts) .* (1 .- payroll_rates(d, mm.opts)))[live] ≈
          d.benefit_rate_r[live]
    xres(m) = _saving0(m.d) .- m.hh.dep0 .- m.hh.ret0
    # the carve returns the outlay D62·l0/D1 to household saving and moves nothing else
    @test (xres(mm) .- xres(m0))[live] ≈ (d.benefit_rate_r .* l0(d))[live] rtol = 1e-12
    @test hh.dep0 == m0.hh.dep0 && hh.ret0 == m0.hh.ret0
    for r in ("RegionB", "RegionA", "RegionC")
        ri = findfirst(==(r), d.regions)
        @test xres(m0)[ri] < xres(mm)[ri] && xres(mm)[ri] > 0
    end
    for hc in (:propensity, :rule), sc in (:disposable, :wage_bill)
        m = build(de, ModelOptions(; carve..., benefit_share = :data, household = hc,
                                   income_tax_scaling = sc))
        res = run_dynamics(m, dynoff(n_periods = 2, income_tax_rate = :data))
        @test maximum(abs.(res.sectoral.output .- 1)) <= 1e-9
        ty = income_tax_rates(m.d, m.opts)
        hc === :propensity && @test [value(m.m[:TYR][r]) for r in de.regions] ≈ ty rtol = 1e-12
        sc === :wage_bill && @test ty[live] ≈ (m.d.inc_tax_take_r .* l0(m.d) ./ m.d.bhi_r)[live]
    end
    auto(d; kw...) = resolve_options(d, ModelOptions(; benefit_share = :auto, kw...)).benefit_share
    @test auto(de; trade = :mrio, payroll_tax = :data) === :data
    @test auto(de; trade = :mrio) === 0.0
    @test auto(de; trade = :mrio, payroll_tax = :data, benefit_rule = :replacement) === 0.0
    @test auto(load_data(datadir("example_small"))) === 0.0
    fx = fixture_with("example_big", md -> delete!(md, "income_tax_take_rate_RegionB"))
    dn = load_data(fx)
    fr = findfirst(==("RegionB"), dn.regions)
    tw = @test_logs((:warn,
                     r"^income_tax_scaling = :wage_bill: no income-tax take for RegionB;"),
                    observed_income_tax(dn, ModelOptions(income_tax_scaling = :wage_bill)))
    @test tw[fr] == dn.inc_tax_rate_r[fr]
    @test_throws r"set a share" build(de, ModelOptions(; carve..., benefit_share = :data,
                                                      benefit_rule = :replacement))
    @test_throws r"absent from this dataset" benefit_shares(load_data(datadir("example_small")),
                                                            ModelOptions(benefit_share = :data))
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, benefit_share = :nope))
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, income_tax_scaling = :nope))
    @test_throws r"income_tax_scaling" run_dynamics(build(de, ModelOptions(trade = :mrio,
        income_tax_scaling = :disposable)), dynoff(n_periods = 2))
end

@testset "the debt steer holds each closure's stock at 1 - θ with capital fixed" begin
    d = load_data(datadir("example_small"))
    th = DEBT_FEEDBACK_SPEED_DEFAULT
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    reg, di = (; trade = :mrio, public_agents = :regional), (; debt_interest = 0.02)
    nat = (; trade = :mrio, national_allocation = :quantity)
    rul, ant = (; household = :rule), (; deficit_closure = :anticipated)
    flat(o; kw...) = run_cached(build(d, o), DynOptions(; n_periods = 40,
        capital_accum = false, phil = pulse, report_detail = :extended, kw...))
    # under :current a steered period's gap may end past its tolerance and noise
    gapnote =
        r"^period \d+: the debt steer's gap is \S+ of its tolerance after \d+ steps, its noise \S+$"
    held(o; kw...) = test_warns(() -> flat(o; debt_feedback = :path, kw...);
        allow = get(kw, :indexation, :lagged) === :current ? (gapnote, AUTO_EMISSIONS...) :
                AUTO_EMISSIONS)
    function rate(res)
        w = [sum(res.regional.debt[res.regional.period .== t]) for t in 20:40]
        return w[2:end] ./ w[1:(end - 1)]
    end
    # each region's stock over periods 20 to 40, one column a region
    stocks(res) = reduce(hcat, [res.regional.debt[res.regional.region .== r][20:40]
                                for r in unique(res.regional.region)])
    # rate and own-stock deviations, lagged and :current
    for (o, kw) in ((ModelOptions(; reg...), (;)), (ModelOptions(; nat...), (;)),
                    (ModelOptions(; reg..., ant...), (;)),
                    (ModelOptions(; reg..., deficit_closure = :real), (;)),
                    (ModelOptions(; reg..., rul...), (;)), (ModelOptions(; nat..., rul...), (;)),
                    (ModelOptions(; reg..., rul..., ant...), (;)),
                    (ModelOptions(; nat..., rul..., ant...), (;)),
                    (ModelOptions(; reg..., benefit_share = 0.3), (;)),
                    (ModelOptions(; nat..., benefit_share = 0.3), (;)),
                    (ModelOptions(; reg..., price_anchor = :none), (; anchor = :off)),
                    (ModelOptions(; reg..., rul..., price_anchor = :none), (; anchor = :off)),
                    (ModelOptions(; reg...), (; indexation = :current)))
        cur = get(kw, :indexation, :lagged) === :current
        rp = held(o; kw...)
        @test all(abs.(rate(rp) .- (1 - th)) .< (cur ? 1.3e-5 : 1.8e-8))
        S = stocks(rp)
        dev = maximum(abs.(S[2:end, :] .- (1 - th) .* S[1:(end - 1), :]); dims = 1) ./
              maximum(abs, S; dims = 1)
        @test all(dev .< (cur ? 1.7e-4 : 1.7e-8))
        uc = flat(o; debt_feedback = :none, di..., kw...)
        sc = held(o; di..., kw...)
        # the coupon's 7.91e-5 lagged, bound twice, and 3.37e-6 under :current, bound tenfold
        @test all(abs.(rate(sc) .- (rate(uc) .- th)) .< (cur ? 3.4e-5 : 1.6e-4))
    end
end

@testset "a fiscal scale through zero is told, and an output tax of the whole sale stops" begin
    d = load_data(datadir("example_small"))
    pc = 0.25 / maximum(d.co2 ./ d.x0)
    path(a) = (s, t) -> pc * a * (min(t, 8) - 1)
    num = raw"[-\d.e+]+"
    flip(i) = Regex("^period \\d+: the fiscal scale on :$i is -$num, so it reverses the sign " *
                    "of every benchmark rate it scales; fiscal_tax_form = :additive or " *
                    "fiscal_instrument = :lump_sum recycles without inverting them\$")
    o(; kw...) = ModelOptions(; trade = :mrio, carbon = :tax, fiscal = :balanced, kw...)
    # receipts above the net output-tax base invert the scale, then tax a whole sale
    mt = build(d, o())
    stopped = Regex("^period \\d+: the fiscal scale drives the effective output-tax rate of " *
        "\\S+ to $num, so its producer keeps nothing of the sale; fiscal_tax_form = :additive " *
        "or fiscal_instrument = :lump_sum recycles the receipts without it; trajectory " *
        "truncated at period 5\$")
    re = test_warns(() -> run_dynamics(mt, DynOptions(n_periods = 8, carbon_price = path(0.7))),
                    flip(:ty), stopped)
    @test maximum(re.agg.period) == 5
    @test re.status.status[end] == REFUSED_STATUS
    # a deficit path past the cap fails the solve short of the step, and the stop still says why
    mi = build(d, ModelOptions(trade = :mrio, depreciation_fund = :none, armington = :cell,
                               investment = :saving, fiscal = :balanced))
    gi = 2 * national_budgets(d).i
    rs = test_warns(() -> run_dynamics(mi, dynoff(n_periods = 2,
                                                  gdef_path = (r, t) -> t >= 2 ? gi : 0.0)),
                    r"^period 2: the parameter continuation reached 0\.75 of the step from",
                    Regex("^period 2: along the parameter continuation from period 1, at 0\\.75 " *
                          "of the step, the fiscal scale drives the effective output-tax rate " *
                          "of RegionB:g0 to $num, so its producer keeps nothing of the sale; .+; " *
                          "trajectory truncated at period 1\$"))
    @test rs.status.status[end] == REFUSED_STATUS
    # a surcharge recycles the same receipts without inverting a rate
    ma, mc = build(d, o(fiscal_tax_form = :additive)), build(d, o(fiscal_instrument = :tc))
    ra = test_warns(() -> run_dynamics(ma, DynOptions(n_periods = 8, carbon_price = path(0.7))))
    @test maximum(ra.agg.period) == 8
    rc = test_warns(() -> run_dynamics(mc, DynOptions(n_periods = 4, carbon_price = path(0.57))),
                    flip(:tc))
    @test maximum(rc.agg.period) == 4
end

@testset "the fixed points' current_rtol: slopes a fit can differentiate" begin
    d = load_data(datadir("example_small"))
    j, ne, T, h = argmax(d.x0), length(d.sectors), 4, 1e-4
    function outs(m0, y, x)
        r = run_dynamics(deepcopy(m0),
            _with(y; phil = (s, t) -> t >= 2 ? (t >= 3 ? 1.02 : 1.0) * (1 + x) : 1.0))
        return [r.agg.gdp[2:T]; r.sectoral.output[ne .* (1:(T - 1)) .+ j];
                r.agg.co2[2:T] ./ sum(d.co2)]
    end
    slope(m0, y) = (outs(m0, y, h) .- outs(m0, y, -h)) ./ (2h)
    # the stepped payroll instrument, and the current-price budgets; 1e-13 the tightest reached
    for (o, y, dflt) in ((ModelOptions(fiscal = :balanced, fiscal_instrument = :payroll,
                                       payroll_tax = 0.2), dynoff(n_periods = T), 1e-6),
                         (ModelOptions(), dynoff(n_periods = T, indexation = :current,
                                                 budget_accel = :vector), 1e-7))
        m0 = build(d, o)
        ref = slope(m0, _with(y; current_rtol = 1e-13))
        # measured 5.7e-10 and 5.9e-10 at the fit value; 1.1e-5 and 5.3e-7 at the default
        @test maximum(abs.(slope(m0, _with(y; current_rtol = CURRENT_RTOL_FIT)) .- ref)) < 1e-8
        @test maximum(abs.(slope(m0, y) .- ref)) > dflt
    end
end
