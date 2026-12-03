@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const NO_CORP_CFC = r"^the accounts carry no usable corporate capital consumption for RegionB, RegionA, RegionC,"
const CORP_NOTES = (r"^corporate_account = :accounts: no corporate surplus for RoW;",
                    r"^corporate_account = :accounts: a corporate item is missing for RegionC;")

@testset "the propensity replicates and holds a stationary baseline ($name)" for (name, les,
        opts, ropts) in (("small_one_region", false, ModelOptions(), ruleopts()),
                         ("example_small", false, ModelOptions(skills = true),
                          ruleopts(skills = true)),
                         ("example_small", true, ModelOptions(les = true), ruleopts(les = true)))
    d = load_data(datadir(name); les = les)
    res = run_dynamics(build(d, opts), dynoff(n_periods = 3))
    @test all(isapprox.(res.sectoral.output, 1.0; atol = 1e-6))
    for r in d.regions
        sub = res.regional[res.regional.region .== r, :]
        @test all(isapprox.(sub.consumption, sub.consumption[1]; rtol = 1e-6))
        @test all(isapprox.(sub.savings, sub.savings[1]; rtol = 1e-6))
    end
    # period one is the rule's in every column but the saving concept
    rr = run_dynamics(build(d, ropts), dynoff(n_periods = 1)).regional
    p1 = res.regional[res.regional.period .== 1, :]
    for c in (:gdp, :consumption, :employment, :wage, :cpi, :government, :investment,
              :exports, :imports, :ev)
        @test p1[!, c] ≈ rr[!, c] rtol = 1e-8 atol = 1e-6
    end
end

@testset "consumption is the propensity's share of disposable income, in the period" begin
    d = load_data(datadir("example_small"))
    # the identities below carry no depreciation fund
    mm = build(d, ModelOptions(depreciation_fund = :none))
    r = d.regions[1]
    res = run_dynamics(mm, dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0,
                                  phil = (s, t) -> t == 2 ? 1.03 : 1.0))
    M = mm.m
    # saving from factor income and transfers, not from the owner household's own row
    sav = _wage_emp(mm, r)[2] + _kinc(mm, r) + value(M[:DINT][r]) - value(M[:CBUD][r]) -
          value(M[:FTX][r]) - value(M[:TRF][r])
    @test sav ≈ value(M[:RA][r]) - d.borrow0_r[1] rtol = 1e-8
    s = value(M[:SPROP][r])
    @test value(M[:CBUD][r]) ≈
        (1 - 0.1) * (1 - s) * (value(M[:CBUD][r]) + sav) rtol = 1e-8
    s2 = res.regional[(res.regional.region .== r) .& (res.regional.period .== 2), :savings][1]
    @test s2 * consumer_price(mm, r) ≈ sav rtol = 1e-8
end

@testset "a foreign shock reaches consumption in the period it lands" begin
    d = load_data(datadir("small_open"))
    shk = dynoff(n_periods = 2, export_demand = (r, t) -> (r == d.regions[1] && t == 2) ?
                                                          0.8 : 1.0)
    cb(o) = (mm = build(d, o); run_dynamics(mm, shk);
             [value(mm.m[:CBUD][r]) for r in d.regions])
    prop, rule = cb(ModelOptions()), cb(ruleopts())
    @test abs(prop[1] / d.c0_r[1] - 1) > 1e-5
    @test rule ≈ d.c0_r rtol = 1e-8
end

@testset "the direct tax falls on current income, the benchmark take unchanged" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(income_tax = 0.2))
    r = d.regions[1]
    run_dynamics(mm, dynoff(n_periods = 1))
    @test value(mm.m[:FTX][r]) ≈ fiscal_transfer0(mm.d, mm.opts)[1] rtol = 1e-8
    reset_model!(mm)
    run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.05 : 1.0))
    base = value(mm.hh.bb[1])
    @test abs(base / mm.hh.b0[1] - 1) > 1e-3
    @test value(mm.m[:FTX][r]) ≈ 0.2 * d.bhi_r[1] / mm.hh.b0[1] * base rtol = 1e-8
end

@testset "a borrower's owner income runs negative and the balance holds" begin
    d = load_data(datadir("small_borrower"))
    @test d.borrow0_r[1] > 0
    # the balance below carries no depreciation fund
    mm = build(d, ModelOptions(depreciation_fund = :none))
    res = run_dynamics(mm, dynoff(n_periods = 3, nfa0 = [1e5, 0.0], nfa_interest = 0.02))
    @test nrow(res.agg) == 3
    # the opening stock alone moves the state, so the rate is read again at 2
    @test findall(!isnan, res.status.nfa_departure) == [2]
    ra = mm.m[:RA][d.regions[1]]
    @test value(ra) < 0
    @test MPSGE.consumer_income(ra) ≈ value(ra) rtol = 1e-8
    # a pure borrower spends its dissaving in real terms and the outside income whole
    p = consumer_price(mm, d.regions[1])
    @test value(ra) ≈ mm.d.borrow0_r[1] * (1 - p) - value(mm.m[:YXR][d.regions[1]]) * p rtol = 1e-6
end

@testset "the propensity under the foreign-saving levers and the anchors" begin
    d2 = load_data(datadir("small_borrower"))
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.1 : 0.0)
    rp = run_dynamics(build(d2, ModelOptions(external = fixed_foreign_savings(scope = :regional))),
                      shk)
    @test nrow(rp.agg) == 3
    dx = load_data(datadir("small_open"))
    mt = build(dx, ModelOptions(public_agents = :regional,
                                external = ExternalClosure(scope = :regional, target = :benchmark)))
    rt = run_dynamics(mt, dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0))
    @test nrow(rt.agg) == 3
    dp = load_data(datadir("example_small"))
    perm = (s, t) -> t >= 2 ? 0.9 : 1.0
    mc = build(dp, ModelOptions(trade = :mrio))
    rc = run_dynamics(mc, dynoff(n_periods = 4, phil = perm, indexation = :current))
    @test all(isapprox.(rc.agg.government, 1.0; atol = 1e-4))
    @test rc.agg.gdp[4] ≈ rc.agg.gdp[3] rtol = 1e-6
    mk = build(dp, ModelOptions(trade = :mrio, public_agents = :regional))
    rk = run_dynamics(mk, dynoff(n_periods = 3, investment_closure = :keynesian))
    @test all(isapprox.(rk.agg.investment, rk.agg.investment[1]; rtol = 1e-6))
    # the consumer-price repricing the rule's guard names is absent under the propensity
    mtc = test_warns(() -> build(dp, ModelOptions(trade = :mrio, public_agents = :regional,
                                                  fiscal = :balanced, fiscal_instrument = :tc)),
                     r"^a per-region tc instrument raises receipts that :national_pool splits";
                     allow = AUTO_EMISSIONS)
    rtc = run_dynamics(mtc, dynoff(n_periods = 3, indexation = :current,
                                   epsilon = (r, t) -> t >= 2 ? 0.05 : 0.0))
    @test maximum(rtc.status.budget_resid[2:end]) < 1e-6
    @test all(isapprox.(rtc.agg.government, 1.0; atol = 1e-6))
end

@testset "reset_model! reproduces a fresh build under the propensity ($les)" for les in
        (false, true)
    d = load_data(datadir("example_small"); les = les)
    dyn = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    reused = build(d, ModelOptions(les = les))
    run_dynamics(reused, dynoff(n_periods = 4))
    reset_model!(reused)
    rr = run_dynamics(reused, dyn)
    fr = run_dynamics(build(d, ModelOptions(les = les)), dyn)
    @test rr.agg.gdp ≈ fr.agg.gdp rtol = 1e-8
    @test rr.regional.consumption ≈ fr.regional.consumption rtol = 1e-8
end

@testset "the rule's options are refused under the propensity" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions())
    r1 = d.regions[1]
    for kw in ((closure = :scarred,), (closure = Dict(r1 => :frozen),), (rho1 = 0.3,),
               (consumption_expect_weight = 0.2,), (constrained_share = 0.2,),
               (consumption_clip = :share,), (benefits = 0.3,),
               (migration_demand = :scaled,), (current_residual = :consumption,),
               (xi = (r, t) -> t >= 2 ? 1.1 : 1.0,))
        @test_throws r"shape the consumption rule" run_dynamics(mm,
                                                               dynoff(; n_periods = 2, kw...))
    end
    # benefits reach the spending rule's income measure, so they stay open where it reads them
    @test nrow(run_dynamics(mm, dynoff(n_periods = 2, benefits = 0.3,
                                       gov_income_elasticity = -0.3)).agg) == 2
    spec = MCSpec(dyn = rng -> dynoff(n_periods = 2, rho1 = 0.2 + 0.1rand(rng)))
    @test_throws r"shape the consumption rule" run_montecarlo(d, ModelOptions(),
                                                              dynoff(n_periods = 2), spec, 2)
    @test_throws Refusal build(d, ModelOptions(household = :nope))
    @test_throws r"reads the saving propensity" build(d,
        ModelOptions(household = :rule, investment = :johansen))
    @test_throws r"les = false" build(d, ModelOptions(les_saving = :supernumerary))
    @test_throws r"reads the saving propensity" build(d,
        ModelOptions(welfare = :saving, household = :rule))
    @test_throws r"does not read" build(load_data(datadir("example_small");
        savings_rate_by_skill = [0.05, 0.1, 0.2]), ModelOptions(skills = true))
    dn = load_data(datadir("example_small"); c_other_coef = 0.2)
    @test_throws r"c_other_coef" build(dn, ModelOptions(household = :propensity))
    rn = run_dynamics(build(dn, ruleopts()), dynoff(n_periods = 2))
    @test all(isapprox.(rn.sectoral.output, 1.0; atol = 1e-6))
    de = load_data(datadir("example_big"))
    @test_throws r"already holds it" build(de, ModelOptions(trade = :mrio,
        corporate_account = :accounts, corporate_saving = :pool))
    for o in (ruleopts(propensity_source = :accounts),
              ruleopts(depreciation_fund = :rental),
              ruleopts(propensity_form = :affine),
              ruleopts(marginal_saving_rate = 0.2))
        @test_throws r"reads the saving propensity" build(d, o)
    end
    @test depreciation_fund_of(ruleopts(), load_data(datadir("example_small"))) === :none
end

@testset "constrained_share is refused where the rule does not read it" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ruleopts())
    for clip in (:capacity, :floor_only)
        @test_throws r"constrained_share .* consumption_clip = :share" run_dynamics(mm,
            dynoff(n_periods = 2, consumption_clip = clip, constrained_share = 0.2))
    end
    @test_throws r"closure = :frozen" run_dynamics(mm, dynoff(n_periods = 2,
        consumption_clip = :share, constrained_share = 0.2, closure = :frozen))
    @test nrow(run_dynamics(mm, dynoff(n_periods = 2, consumption_clip = :share,
        constrained_share = 0.2, closure = Dict(d.regions[1] => :frozen))).agg) == 2
end

@testset "the saving options are refused where they read nothing" begin
    d = load_data(datadir("example_small"))
    de = load_data(datadir("example_big"))
    @test_throws r"sector-account items" build(d, ModelOptions(propensity_source = :accounts))
    @test_throws r"needs marginal_saving_rate" build(d, ModelOptions(propensity_form = :affine))
    @test_throws r"under propensity_form = :affine" build(d,
        ModelOptions(marginal_saving_rate = 0.2))
    @test_throws r"needs length 3" build(d, ModelOptions(propensity_form = :affine,
                                                         marginal_saving_rate = [0.1]))
    @test_throws r"must lie in \[0, 1\)" build(d, ModelOptions(propensity_form = :affine,
                                                               marginal_saving_rate = 1.0))
    @test_throws r"calibrates the average rate" build(de, ModelOptions(
        propensity_form = :affine, marginal_saving_rate = 0.2, propensity_source = :accounts))
    @test_throws r"separates from the marginal one" build(d, ModelOptions(
        propensity_form = :affine, marginal_saving_rate = 0.2, welfare = :saving))
    @test_throws r"autonomous spending is negative" build(d, ModelOptions(
        propensity_form = :affine, marginal_saving_rate = 0.0))
    @test_throws r"needs size" build(d, ModelOptions(skills = true,
        saving_by_source = :by_skill, skill_saving_rates = [0.0 0.1 0.2; 0.1 0.1 0.1]))
    @test_throws r"must lie in \[0, 1\)" build(d, ModelOptions(skills = true,
        saving_by_source = :by_skill, skill_saving_rates = [-0.1, 0.1, 0.2]))
    @test_throws Refusal build(d, ModelOptions(propensity_form = :nope))
    @test_throws Refusal build(d, ModelOptions(propensity_source = :nope))
    @test_throws Refusal build(d, ModelOptions(depreciation_fund = :nope))
end

@testset "the depreciation fund resolves on the table and splits with the enterprise fund" begin
    de = load_data(datadir("example_big"))
    d = load_data(datadir("small_one_region"))
    @test build(de, ModelOptions(trade = :mrio)).hh.dfund === :benchmark
    @test (@test_logs min_level = Test.Logging.Warn build(d, ModelOptions())).hh.dfund === :none
    o = (trade = :mrio, corporate_account = :accounts)
    mo = build(de, ModelOptions(; o..., depreciation_fund = :replacement))
    me = build(de, ModelOptions(; o..., corporate_saving = :enterprise, corporate_cfc = :retention,
                                corporate_cfc_basis = :surplus))
    kappa = corporate_rates(me.d, me.opts).kappa
    @test me.hh.dfund === :benchmark
    @test all(0 .<= me.hh.fdep .<= 1) && all(me.hh.fdep[kappa .== 0] .== 1)
    # the corporate share of capital consumption is read on the accounts, which publish it
    at(k) = me.d.accounts_r[:, findfirst(==(k), ACCOUNT_ITEMS)]
    cfcsh = [sum(me.d.cfc0[sectors_in(me.d, x)]) / sum(me.d.kd0[sectors_in(me.d, x)])
             for x in eachindex(de.regions)]
    live = kappa .> 0
    @test all(isfinite, at(:corp_cfc)[live])
    @test me.hh.fdep[live] ≈
          clamp.(1 .- kappa .* at(:corp_cfc) ./ (at(:corp_gross_os) .* cfcsh), 0, 1)[live]
    @test me.hh.dep0 ≈ me.hh.fdep .* mo.hh.dep0 rtol = 1e-12
    @test all(me.hh.ret0[kappa .> 0] .> 0)
    mr = build(de, ModelOptions(; o..., public_agents = :regional,
                                corporate_saving = :enterprise,
                                depreciation_fund = :replacement))
    @test [value(mr.m[:DEPB][r]) for r in de.regions] ≈
          mr.hh.fdep .* [sum(de.cfc0[sectors_in(de, ri)]) for ri in eachindex(de.regions)]
    # accounts without corporate capital consumption leave the fund the unincorporated share
    dn = load_data(fixture_with("example_big",
        md -> foreach(r -> delete!(md, "corp_cfc_$r"), de.regions)))
    of = ModelOptions(; o..., corporate_saving = :enterprise, corporate_cfc = :retention)
    mf = test_warns(() -> build(dn, of), NO_CORP_CFC; allow = CORP_NOTES)
    @test mf.hh.fdep ≈ 1 .- corporate_rates(mf.d, mf.opts).kappa rtol = 1e-12
end

@testset "a borrower's propensity is affine and spends at most its income" begin
    d2 = load_data(datadir("small_borrower"))
    RA = d2.regions[1]
    ma = build(d2, ModelOptions())
    @test value(ma.m[:SPROP][RA]) == 0.0 && value(ma.m[:AUT][RA]) > 0
    @test value(ma.m[:AUT][d2.regions[2]]) == 0.0
    mx = build(d2, ModelOptions(propensity_form = :affine, marginal_saving_rate = [0.1, 0.8]))
    @test value(mx.m[:SPROP][RA]) == 0.1 && value(mx.m[:AUT][RA]) > 0
    res = run_dynamics(mx, dynoff(n_periods = 2))
    @test all(isapprox.(res.sectoral.output, 1.0; atol = 1e-6))
    # the average form reproduces the borrower's negative rate and warns of it
    mv = test_warns(() -> build(d2, ModelOptions(propensity_form = :average)),
                    r"^the propensity spends more than a whole unit of disposable income at the margin in RegionA$";
                    allow = AUTO_EMISSIONS)
    @test value(mv.m[:SPROP][RA]) < 0
end

@testset "the income-tax instrument is solved in the period" begin
    d = load_data(datadir("small_one_region"))
    o(; kw...) = ModelOptions(; income_tax = 0.2, fiscal = :balanced,
                              fiscal_instrument = :income_tax, kw...)
    cut = dynoff(n_periods = 3, gdef_path = (r, t) -> t >= 2 ? -0.5 * d.govdef0 : 0.0)
    rs = run_dynamics(build(d, o()), cut)
    @test all(==(0), rs.status.fiscal_iters)
    @test all(isapprox.(rs.agg.government, 1.0; atol = 1e-8))
    @test rs.regional.fiscal_rate[2] > 0.01
    rw = run_dynamics(build(d, o(labour = LabourClosure(wedge = :income_tax))), cut)
    # the wedge adds about 0.0074 to unemployment by the third period; about half is asserted
    @test rw.regional.unemployment[3] > rs.regional.unemployment[3] + 0.0035
    # the cap is on the rate the base carries, which exceeds the rate where the floor binds
    dp = load_data(datadir("example_small"))
    mc = build(dp, o())
    q = mc.d.bhi_r ./ mc.hh.b0
    qi = argmax(q)
    @test q[qi] > 1
    run_dynamics(mc, dynoff(n_periods = 1))
    set_value!(mc.m[:TYR][dp.regions[qi]], INCOME_TAX_CAP * (1 / q[qi] + 1) / 2)
    @test_throws r"to the cap" _check_period((mm = mc, M = mc.m, Rg = dp.regions, prop = true,
                                              fis_itr = true, fscope = :national), 2)
    # where the base carries the rate at one, the solved rate itself meets the cap
    qo = argmin(q)
    @test q[qo] ≈ 1 rtol = 1e-12
    set_value!(mc.m[:TYR][dp.regions[qi]], 0.2)
    set_value!(mc.m[:TYR][dp.regions[qo]], (INCOME_TAX_CAP + 1) / 2)
    @test_throws r"effective rate of RegionB to the cap" _check_period((mm = mc, M = mc.m,
        Rg = dp.regions, prop = true, fis_itr = true, fscope = :national), 2)
    # a cut needing a rate above the cap is refused; the run keeps the earlier periods
    raise(x) = x * sum(mc.d.bhi_r) / sum(mc.hh.b0)
    cutk(k) = dynoff(n_periods = 2, gdef_path = (r, t) -> mc.d.govdef0 - k * sum(mc.hh.b0),
                     income_spillover = (r, t) -> t >= 2 ? mc.hh.b0[findfirst(==(r), dp.regions)] :
                                                            0.0)
    hi = raise(INCOME_TAX_CAP * (1 / q[qi] + 1) / 2 - 0.2)
    @test (0.2 + hi * sum(mc.hh.b0) / sum(mc.d.bhi_r)) * q[qi] >= INCOME_TAX_CAP
    # the unanchored run says its level is free
    free(fix) = "; the run sets anchor = :off, so the price level of the lagged budget rules is " *
                "free to drift, and $fix holds it"
    drift = free("anchor = :require")
    capped = Regex("^period 2: the income tax drives the effective rate of \\S+ to the cap of " *
                   "[\\d.]+\\Q$drift\\E; trajectory truncated at period 1\$")
    mr = build(dp, o())
    rt = test_warns(() -> run_dynamics(mr, cutk(hi)), capped)
    @test rt.agg.period == [1]
    @test rt.status.period == [1, 2] && rt.status.status[2] == REFUSED_STATUS
    @test rt.status.status[1] != REFUSED_STATUS
    # a batch runs on past a refused scenario
    rg = test_warns(() -> run_group(dp, o(), [("cut", cutk(hi)), ("base", dynoff(n_periods = 2))]),
                    capped; allow = AUTO_EMISSIONS)
    @test rg["cut"].agg.period == [1] && rg["base"].agg.period == [1, 2]
    # a Monte Carlo draw the guard refuses fails, as its error did, and warns of no truncation
    rm = test_warns(() -> run_montecarlo(dp, o(), cutk(hi),
                                         MCSpec(tax = rng -> (ty = 1.0,)), 2; seed = 1);
                    allow = AUTO_EMISSIONS)
    @test rm.n_failed == 2 && rm.n_ok == 0
    # a copy of the run, as the measurements and `_fork_root` hold, throws the refusal itself
    cr = _start_run(build(dp, o()), cutk(hi); role = :copy)
    @test _period!(cr, 1) !== false
    own = Regex("^period 2: the income tax drives the effective rate of \\S+ to the cap of " *
                "[\\d.]+\\Q$drift\\E\$")
    @test_throws own _period!(cr, 2)
    # without the anchor scale the remedy names the setting that builds it
    nofix = Regex("^period 2: the income tax drives the effective rate of \\S+ to the cap of " *
                  "[\\d.]+\\Q$(free("price_anchor = :index with anchor = :require"))\\E; " *
                  "trajectory truncated at period 1\$")
    rn = test_warns(() -> run_dynamics(build(dp, o(price_anchor = :none)), cutk(hi)), nofix;
                    allow = AUTO_EMISSIONS)
    @test rn.agg.period == [1] && rn.status.status[2] == REFUSED_STATUS
    @test 0.25 * q[qi] < INCOME_TAX_CAP
    rk = run_dynamics(build(dp, o()), dynoff(n_periods = 2,
        gdef_path = (r, t) -> mc.d.govdef0 - raise(0.05) * sum(mc.hh.b0)))
    @test maximum(rk.agg.period) == 2
    @test all(isapprox.(rk.agg.government, 1.0; atol = 1e-8))
    # one national instrument, so every region carries the same solved rate
    f2 = rk.regional.fiscal_rate[rk.regional.period .== 2]
    @test f2[1] > 0 && all(isapprox.(f2, f2[1]; rtol = 1e-12))
end

@testset "the propensity's own guards" begin
    d2 = load_data(datadir("small_borrower"))
    dp = load_data(datadir("example_small"))
    # a benchmark rate at the cap on the household base, and a given one before the run
    @test_throws r"reaches the cap" build(dp, ModelOptions(income_tax = 0.995))
    mp = build(dp, ModelOptions())
    q = mp.d.bhi_r ./ mp.hh.b0
    @test maximum(q) > 1
    @test_throws r"reaches the cap" run_dynamics(mp, dynoff(n_periods = 2,
        income_tax_rate = INCOME_TAX_CAP * (1 / maximum(q) + 1) / 2))
    # a proportional scale cannot move a zero marginal rate
    @test_throws r"is not positive" build(d2, ModelOptions(investment = :johansen,
        public_agents = :regional, investment_pool = :regional,
        external = ExternalClosure(target = :benchmark)))
    @test_throws r"no region saves at a positive rate" build(d2, ModelOptions(skills = true,
        saving_by_source = :by_skill, skill_saving_rates = [0 0 0; 0.9 0.9 0.9],
        skill_saving_level = :absolute, investment = :johansen))
    # welfare = :saving refuses an affine region, the default borrower included
    @test_throws r"calibrates an affine" build(d2, ModelOptions(welfare = :saving))
    # RoW buys nothing here: without :mrio the lending row is singular
    mj = build(dp, ModelOptions(trade = :mrio, investment = :johansen,
                                johansen_scaling = :additive))
    # the additive shift may not carry a rate out of [0, 1): the run stops before that period
    outside = Regex("^period 2: the Johansen scale moves a saving rate of \\S+ to \\S+, " *
                    "outside \\[0, 1\\); trajectory truncated at period 1\$")
    rj = test_warns(() -> run_dynamics(mj, dynoff(n_periods = 2,
        epsilon = (r, t) -> t == 2 ? 0.9 : 0.0)), outside)
    @test rj.agg.period == [1] && rj.status.status[end] == REFUSED_STATUS
end

@testset "interest no agent pays is spent from saving; paid interest reaches income" begin
    d = load_data(datadir("small_one_region"))
    mm = build(d, ModelOptions())
    r = d.regions[1]
    run_dynamics(mm, dynoff(n_periods = 2, debt0 = 1e6, debt_interest = 0.03))
    @test value(mm.m[:YXN][r]) ≈ 0.03e6
    sav = value(mm.m[:RA][r]) - d.borrow0_r[1]
    s = value(mm.m[:SPROP][r])
    @test value(mm.m[:CBUD][r]) ≈ (1 - s) * (value(mm.m[:CBUD][r]) + sav + 0.03e6) rtol = 1e-8
    d2 = load_data(datadir("small_borrower"))
    stock = dynoff(n_periods = 2, nfa0 = [1e5, 0.0], nfa_interest = 0.02)
    mp = build(d2, ModelOptions(nfa_interest_incidence = :paid))
    run_dynamics(mp, stock)
    @test value(mp.m[:NFAI]["RegionA"]) ≈ 2000.0 rtol = 1e-7
    # the tenfold buffer and no lever on the world agent under fixed foreign saving
    @test value(mp.m[:ROW]) ≈ 11 * d2.xtot - 2000.0 rtol = 1e-7
    dp = load_data(datadir("example_small"))
    mc = build(dp, ModelOptions(trade = :mrio, public_agents = :regional,
                                tax_incidence = :source_region, nfa_interest_incidence = :paid))
    rc = run_dynamics(mc, dynoff(n_periods = 3, nfa_basis = :current_account,
                                 nfa0 = [1e5, -1e5, 0.0], nfa_interest = 0.02))
    @test nrow(rc.agg) == 3
    @test abs(sum(value(mc.m[:NFAI][x]) for x in dp.regions)) < 1e-6 * 2000
    @test_throws r"nfa_basis = :current_account" run_dynamics(mc,
        dynoff(n_periods = 2, nfa0 = [1e5, -1e5, 0.0], nfa_interest = 0.02))
end

@testset "the benefit outlay in the period and indexed" begin
    d = load_data(datadir("example_small"))
    r = d.regions[1]
    shk = dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0)
    for rule in (false, true)
        o = (rule ? ruleopts : ModelOptions)(income_tax = 0.2, benefit_share = 0.3,
            benefit_rule = :replacement, benefit_timing = :current)
        mm = build(d, o)
        run_dynamics(mm, dynoff(n_periods = 1))
        @test value(mm.m[:FTX][r]) ≈ fiscal_transfer0(mm.d, mm.opts)[1] rtol = 1e-8
        ben0 = 0.2 * d.bhi_r[1] - fiscal_transfer0(mm.d, mm.opts)[1]
        reset_model!(mm)
        run_dynamics(mm, shk)
        u = value(mm.m[:UR][r])
        # the outlay reads this period's caseload and wage bill, which moved off the benchmark
        @test value(mm.hh.ben[1]) ≈ 0.3 * u / (1 - u) * _wage_emp(mm, r)[2] rtol = 1e-8
        @test abs(value(mm.hh.ben[1]) / ben0 - 1) > 1e-3
    end
    mi = build(d, ModelOptions(benefit_share = 0.05, benefit_indexation = :cpi))
    run_dynamics(mi, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.05 : 1.0))
    l1 = sum(d.l0[sectors_in(d, 1)])
    @test value(mi.hh.ben[1]) ≈ 0.05 * l1 * consumer_price(mi, r) rtol = 1e-8
    @test_throws r"set benefit_rule = :replacement" build(d,
        ModelOptions(benefit_timing = :current))
    @test_throws r"set benefit_rule = :wage_bill" build(d,
        ModelOptions(benefit_rule = :replacement, benefit_indexation = :cpi))
end

@testset "the saving splits and the welfare measure replicate ($tag)" for (tag, name, les,
        opts) in (("depreciation", "example_big", false,
                   ModelOptions(trade = :mrio, depreciation_fund = :rental)),
                  ("replacement", "example_big", false,
                   ModelOptions(trade = :mrio, public_agents = :regional,
                                depreciation_fund = :replacement)),
                  ("enterprise", "example_big", false,
                   ModelOptions(trade = :mrio, corporate_account = :accounts,
                                corporate_saving = :enterprise, depreciation_fund = :none)),
                  ("auto", "example_small", false, ModelOptions()),
                  ("enterprise and depreciation", "example_big", false,
                   ModelOptions(trade = :mrio, corporate_account = :accounts,
                                corporate_saving = :enterprise, corporate_cfc = :retention)),
                  ("affine", "example_small", false, ModelOptions(propensity_form = :affine,
                   marginal_saving_rate = [0.8, 0.8, 0.7])),
                  ("eles", "example_small", true, ModelOptions(les = true,
                   les_saving = :supernumerary, welfare = :saving)),
                  ("tiers", "example_small", false, ModelOptions(skills = true,
                   saving_by_source = :by_skill,
                   skill_saving_rates = [0.05 0.1 0.2; 0.2 0.1 0.05; 0.1 0.1 0.1])),
                  ("corporate net saving", "example_big", false,
                   ModelOptions(trade = :mrio, corporate_account = :accounts,
                                corporate_saving = :enterprise, corporate_cfc = :replacement)),
                  ("welfare", "example_small", false, ModelOptions(welfare = :saving)))
    d = load_data(datadir(name); les = les)
    mm = build(d, opts)
    res = run_dynamics(mm, dynoff(n_periods = 3))
    @test all(isapprox.(res.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(res.agg.ev, 0.0; atol = 1e-4 * sum(d.c0_r)))
    reset_model!(mm)
    rs = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0))
    @test nrow(rs.agg) == 2
    @test isfinite(rs.agg.ev[2])
    @test rs.agg.ev[2] > 0
end

@testset "saving funds investment ($tag)" for (tag, name, opts) in
        (("national row", "small_one_region", ModelOptions(investment = :saving)),
         ("lending targets", "small_open",
          ModelOptions(investment = :saving, public_agents = :regional,
                       investment_pool = :regional, external = ExternalClosure(target = :benchmark))),
         ("closed peg", "example_small", ModelOptions(trade = :mrio, investment = :saving)),
         ("closed targets", "example_small", ModelOptions(trade = :mrio, investment = :saving,
          public_agents = :regional, investment_pool = :regional,
          external = ExternalClosure(target = :benchmark))),
         ("fixed rate", "small_one_region", ModelOptions(investment = :saving,
                                             external = fixed_real_exchange())),
         ("under the rule", "small_one_region", ruleopts(investment = :saving)))
    d = load_data(datadir(name))
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0)
    mm = build(d, opts)
    base = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(base.agg.investment, base.agg.investment[1]; rtol = 1e-6))
    reset_model!(mm)
    res = run_dynamics(mm, shk)
    @test res.agg.investment[2] > 1.01 * res.agg.investment[1]
    # a lending target holds net lending where the scale is paired with it
    if opts.external.target != :none
        held = opts.trade == :mrio ? d.regions[1:(end - 1)] : d.regions
        for r in held
            ri = findfirst(==(r), d.regions)
            @test value(mm.nl[ri]) ≈ value(mm.m[:CATGT][r]) rtol = 1e-6 atol = 1e-3
        end
    end
end

@testset "the saving propensity adjusts to fixed investment" begin
    d = load_data(datadir("small_one_region"))
    shk = dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0)
    mp = build(d, ModelOptions(investment = :johansen))
    rp = run_dynamics(mp, shk)
    @test all(isapprox.(rp.agg.gdp, 1.0; atol = 1e-6))
    @test value(mp.m[:PSC]) < 0.99
    ma = build(d, ModelOptions(investment = :johansen, johansen_scaling = :additive))
    ra = run_dynamics(ma, shk)
    @test ra.agg.gdp ≈ rp.agg.gdp rtol = 1e-6
    @test value(ma.m[:DPS]) < -0.01
    @test_throws r"set investment = :johansen" build(d,
        ModelOptions(johansen_scaling = :additive))
    @test_throws r"use investment_closure = :fixed" run_dynamics(mp,
        dynoff(n_periods = 2, investment_closure = :keynesian))
end

@testset "the propensity closure is homogeneous in the numeraire" begin
    d = load_data(datadir("small_one_region"))
    r = d.regions[1]
    # the realised rule is a nominal level, so the real deficit keeps the system homogeneous
    at(pfx) = (mm = build(d, ModelOptions(income_tax = 0.2, deficit_closure = :real));
               set_value!(mm.m[:YXR][r], 0.01 * d.c0_r[1]); set_value!(mm.m[:YXN][r], 1e3);
               fix(mm.m[:PFX], pfx); solve!(mm.m);
               ([value(mm.m[:Y][s]) for s in d.sectors], value(mm.m[:CBUD][r]),
                value(mm.m[:FTX][r]), value(mm.m[:PC][r])))
    y1, c1, f1, p1 = at(1.0)
    y2, c2, f2, p2 = at(2.0)
    @test maximum(abs.(y1 .- 1)) > 1e-4            # the outside income moves the solution
    @test y2 ≈ y1 rtol = 1e-8
    @test c2 ≈ c1 rtol = 1e-8
    @test f2 ≈ f1 rtol = 1e-8
    @test p2 ≈ 2 * p1 rtol = 1e-8
end

@testset "tier rates scale the propensity" begin
    d2 = load_data(datadir("small_borrower"))
    tier(sk; kw...) = ModelOptions(; skills = true, saving_by_source = :by_skill,
                                   skill_saving_rates = sk, skill_saving_level = :proportional, kw...)
    sp(m) = [value(m.m[:SPROP][r]) for r in d2.regions]
    mu = build(d2, ModelOptions(skills = true))
    mp = build(d2, tier([0.05 0.1 0.2; 0.2 0.1 0.05]))
    # the weights average one over benchmark tier income, so the propensity is the uniform one
    @test sp(mp) == sp(mu)
    @test [sum(mp.hh.tw[r] .* mp.hh.ykd0[r]) for r in 1:2] ≈ sum.(mp.hh.ykd0) rtol = 1e-12
    # the borrower's zero marginal rate leaves its tiers saving nothing
    @test sp(mp)[1] == 0 && all(iszero, _tier_rates(mp.opts, mp.hh, 1, sp(mp)[1]))
    shk = dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0)
    me = build(d2, tier([0.1, 0.1, 0.1]))
    run_dynamics(mu, shk)
    run_dynamics(me, shk)
    @test [value(me.m[:CBUD][r]) for r in d2.regions] ≈
          [value(mu.m[:CBUD][r]) for r in d2.regions] rtol = 1e-8
    # a labour gain raises welfare in every region, which absolute tier rates can reverse
    rp = run_dynamics(mp, shk).regional
    @test all(rp.ev[rp.period .== 2] .> 0)
    mb = build(d2, tier([0 0 0; 0.05 0.1 0.2]; skill_saving_level = :absolute))
    @test all(isapprox.(run_dynamics(mb, dynoff(n_periods = 3)).sectoral.output, 1.0; atol = 1e-6))
    reset_model!(mb)
    rb = run_dynamics(mb, shk).regional
    @test rb.ev[(rb.period .== 2) .& (rb.region .== "RegionB")][1] < 0
    # the tier rates follow the Johansen scale, and the recalibrated stock replicates
    d = load_data(datadir("small_one_region"))
    mj = build(d, ModelOptions(skills = true, saving_by_source = :by_skill,
        skill_saving_rates = [0.05, 0.1, 0.3], skill_saving_level = :proportional,
        investment = :johansen))
    rj = run_dynamics(mj, dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0))
    @test all(isapprox.(rj.agg.gdp, 1.0; atol = 1e-6)) && value(mj.m[:PSC]) < 0.99
    @test_throws r"set saving_by_source = :by_skill" build(d2,
        ModelOptions(skills = true, skill_saving_level = :absolute))
    @test_throws r"every tier of RegionA that earns has a zero rate" build(d2,
        tier([0 0 0; 0.05 0.1 0.2]))
    @test_throws r"differ by tier" build(d2, tier([0.05 0.1 0.2; 0.2 0.1 0.05];
        propensity_form = :average))
    @test_throws r"a tier rate of one or more" build(d2, tier([0.1 0.1 0.1; 0.9 0.001 0.001]))
    @test_throws r"a tier rate of one or more" build(d2, tier([0.1 0.1 0.1; 0.9 0.001 0.001];
        propensity_form = :affine, marginal_saving_rate = [0.5, 0.5]))
    @test_throws Refusal build(d2, tier([0.1, 0.1, 0.1]; skill_saving_level = :nope))
end

@testset "by-skill saving composes with capital accumulation on the shipped fixture" begin
    dp = load_data(datadir("example_small"))
    ma = build(dp, ModelOptions(skills = true, saving_by_source = :by_skill,
        skill_saving_rates = [0.05, 0.1, 0.3], skill_saving_level = :proportional))
    ra = run_dynamics(ma, dynoff(n_periods = 3, capital_accum = true))
    @test all(isapprox.(ra.sectoral.output, 1.0; atol = 1e-6))
    @test maximum(abs.([value(ma.m[:SPROP][r]) for r in dp.regions] .- ma.hh.sb)) > 1e-3
end

@testset "corporate capital consumption is saved at replacement cost" begin
    de = load_data(datadir("example_big"))
    R = length(de.regions)
    o = (trade = :mrio, corporate_account = :accounts, corporate_saving = :enterprise)
    mt = build(de, ModelOptions(; o..., corporate_cfc = :retention))
    mr = build(de, ModelOptions(; o..., corporate_cfc = :replacement))
    cfc = [sum(mr.d.cfc0[sectors_in(mr.d, x)]) for x in 1:R]
    sp(m) = [value(m.m[:SPROP][r]) for r in de.regions]
    # the fund takes the corporate part off the retention, so the two save the same at base
    @test all(mr.hh.fdep .== 1)
    @test mr.hh.dep0 .+ mr.hh.ret0 ≈ mt.hh.dep0 .+ mt.hh.ret0 rtol = 1e-12
    @test mr.hh.ret0 ≈ mt.hh.ret0 .- (1 .- mt.hh.fdep) .* cfc rtol = 1e-9
    @test sp(mr) ≈ sp(mt) rtol = 1e-12
    # net retention has the sign of corporate gross saving less cfc, negative for RegionC
    at(k) = de.accounts_r[:, findfirst(==(k), ACCOUNT_ITEMS)]
    live = mr.hh.ret0 .!= 0
    @test sign.(mr.hh.ret0[live]) == sign.(at(:corp_gross_saving) .- at(:corp_cfc))[live]
    @test mr.hh.ret0[findfirst(==("RegionC"), de.regions)] < 0
    # the replacement base moves the corporate part with the stock, and the propensity with it
    acc = dynoff(n_periods = 1, capital_accum = true)
    run_dynamics(mt, acc)
    run_dynamics(mr, acc)
    @test sp(mr) ≈ sp(mt) rtol = 1e-12
    @test maximum(abs.(sp(mt) .- mt.hh.sb)) > 1e-3
    # off the base the fund values corporate capital consumption at KSC PINV, retention at the rental
    reset_model!(mr)
    run_dynamics(mr, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0))
    pinv = value(mr.m[:PINV])
    ksc = [value(mr.m[:KSC][r]) for r in de.regions]
    kinc = [_kinc(mr, r) for r in de.regions]
    cr = corporate_rates(mr.d, mr.opts)
    @test abs(pinv - 1) > 1e-3
    @test [value(mr.hh.dep[x]) for x in 1:R] ≈ cfc .* ksc .* pinv rtol = 1e-9
    @test [value(mr.hh.ret[x]) for x in 1:R] ≈ cr.kappa .* (cr.sc .- mr.hh.ccr0) .* kinc rtol = 1e-9
    @test_throws r"set corporate_saving = :enterprise" build(de,
        ModelOptions(trade = :mrio, corporate_cfc = :retention))
    @test_throws r"set corporate_saving = :enterprise and a depreciation fund$" build(de,
        ModelOptions(; o..., depreciation_fund = :none, corporate_cfc = :retention))
    # a rental fund keeps corporate cfc in the retention, as :retention states
    rt = build(de, ModelOptions(; o..., depreciation_fund = :rental, corporate_cfc = :retention))
    rr = build(de, ModelOptions(; o..., depreciation_fund = :rental))
    @test rt.hh.dfund === rr.hh.dfund === :rental
    @test rt.hh.fdep == rr.hh.fdep == mt.hh.fdep && any(<(1), rt.hh.fdep)
    @test rt.hh.dep0 == rr.hh.dep0 && rt.hh.ret0 == rr.hh.ret0 && sp(rt) == sp(rr)
end

@testset "the observed household saving is read on the sector accounts" begin
    dk = load_data(datadir("example_big"))
    at(k) = dk.accounts_r[:, findfirst(==(k), ACCOUNT_ITEMS)]
    p3 = at(:hhnp_cons)
    live = isfinite.(p3)
    o(; kw...) = ModelOptions(; propensity_source = :accounts, kw...)
    xa = _observed_saving(dk, o())
    xd = _observed_saving(dk, o(observed_saving = :disposable))
    @test xa[live] ≈ (at(:hhnp_net_saving) ./ p3 .* dk.c0_r)[live] rtol = 1e-12
    @test xd[live] ≈ ((at(:hhnp_disp_income) .- p3) ./ p3 .* dk.c0_r)[live] rtol = 1e-12
    @test all(isnan, xa[.!live]) && all(isnan, xd[.!live])
    # the region the accounts omit keeps the residual source, and the benchmark replicates
    mm = @test_logs (:warn, r"^propensity_source = :accounts: no observed household saving for RoW,") build(dk,
        o())
    @test mm.hh.obs == live && mm.hh.xb[live] == xa[live]
    res = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(res.sectoral.output, 1.0; atol = 1e-6))
    @test_throws r"set propensity_source = :accounts" build(dk,
        ModelOptions(observed_saving = :disposable))
end

@testset "the residual fund rides the household base and replicates" begin
    mrio = (; trade = :mrio)
    ent = (; corporate_account = :accounts, corporate_saving = :enterprise)
    for (fx, lk, tr, regs) in (("example_big", (;), mrio, ("RegionB", "RegionA", "RegionC")),
                               ("big_open", (;), (;), ("RegionA", "RegionB")),
                               ("example_big", (; tax_shed = :proportional), mrio,
                                ("RegionB", "RegionA", "RegionC")))
        d = load_data(datadir(fx); lk...)
        for obsf in (:adjusted, :disposable), cs in ((;), ent)
            mm = build(d, ModelOptions(; tr..., cs..., propensity_source = :accounts,
                                       observed_saving = obsf))
            hh = mm.hh
            @test all(hh.obs[findfirst(==(r), d.regions)] for r in regs)
            z0 = ifelse.(hh.obs, _saving0(mm.d) .- hh.dep0 .- hh.ret0 .- hh.xb, 0.0)
            @test hh.zsh0 ≈ z0 ./ hh.b0 rtol = 1e-12 atol = 1e-14
            res = run_dynamics(mm, dynoff(n_periods = 2))
            @test maximum(abs.(res.sectoral.output .- 1)) < 1e-8
        end
    end
    dt = load_data(datadir("example_big"); tax_shed = :proportional)
    @test_throws r"RegionC take its whole owned rental" build(dt, ModelOptions(trade = :mrio,
        propensity_source = :accounts, residual_fund = :rental))
    @test_throws r"residual_fund chooses" build(dt, ModelOptions(trade = :mrio,
        residual_fund = :rental))
end

@testset "the corporate share of capital consumption splits the fund under :share" begin
    de = load_data(datadir("example_big"))
    at(k) = de.accounts_r[:, findfirst(==(k), ACCOUNT_ITEMS)]
    phi = at(:corp_cfc) ./ at(:tot_cfc)
    ch = findfirst(==("RegionC"), de.regions)
    o(; kw...) = ModelOptions(; trade = :mrio, corporate_saving = :enterprise,
                              corporate_cfc = :retention, kw...)
    for ca in (:accounts, :accounts_level)
        ms = build(de, o(corporate_account = ca, corporate_cfc_basis = :share))
        mu = build(de, o(corporate_account = ca, corporate_cfc_basis = :surplus))
        corp = corporate_rates(ms.d, ms.opts)
        live = corp.kappa .> 0
        @test (@test_logs min_level = Test.Logging.Warn _cfc_apart(ms.d, ms.opts, corp,
                                                                  ms.hh.dfund)) == ms.hh.fdep
        @test ms.hh.fdep[live] ≈ (1 .- phi)[live] rtol = 1e-12
        @test all(ms.hh.fdep[.!live] .== 1) && 0 < ms.hh.fdep[ch] < 1
        # the retention is the enterprise's under either basis; the fund moves with the split
        cfc = [sum(ms.d.cfc0[sectors_in(ms.d, x)]) for x in eachindex(de.regions)]
        @test ms.hh.ret0 ≈ mu.hh.ret0 rtol = 1e-12
        @test ms.hh.dep0 .- mu.hh.dep0 ≈ (ms.hh.fdep .- mu.hh.fdep) .* cfc rtol = 1e-9
        for m in (ms, mu)
            @test maximum(abs.(run_dynamics(m, dynoff(n_periods = 2)).sectoral.output .- 1)) <=
                  1e-9
        end
    end
    dn = load_data(fixture_with("example_big",
        md -> foreach(r -> delete!(md, "tot_cfc_$r"), de.regions)))
    of = o(corporate_account = :accounts, corporate_cfc_basis = :share)
    mf = test_warns(() -> build(dn, of), NO_CORP_CFC; allow = CORP_NOTES)
    @test mf.hh.fdep ≈ 1 .- corporate_rates(mf.d, mf.opts).kappa rtol = 1e-12
    dx = load_data(fixture_with("example_big", md -> md["tot_cfc_RegionB"] = repr(1.0)))
    @test_throws r"exceeds the economy's" build(dx, of)
    @test_throws r"corporate_cfc_basis" build(de, ModelOptions(trade = :mrio,
        corporate_account = :accounts, corporate_cfc_basis = :surplus))
    # under :replacement the basis sets the corporate capital consumption the enterprise nets
    rs = build(de, o(corporate_account = :accounts, corporate_cfc = :replacement,
                     corporate_cfc_basis = :surplus))
    rh = build(de, o(corporate_account = :accounts, corporate_cfc = :replacement))
    @test rs.hh.fdep == rh.hh.fdep == ones(length(de.regions))
    # the pair nets (1 - the retention form's non-corporate share) of the table's cfc share
    kap = corporate_rates(rh.d, rh.opts).kappa
    lv = kap .> 0
    sh = [_cfcsh(de, x) for x in eachindex(de.regions)]
    for (mr, b) in ((rs, :surplus), (rh, :share))
        fr = build(de, o(corporate_account = :accounts, corporate_cfc_basis = b)).hh.fdep
        @test mr.hh.ccr0[lv] ≈ ((1 .- fr) .* sh ./ kap)[lv] rtol = 1e-12
    end
    @test_throws Refusal build(de, o(corporate_account = :accounts,
        corporate_cfc_basis = :nope))
end

@testset "replacement fund on the benchmark stock" begin
    dp, de = load_data(datadir("example_small")), load_data(datadir("example_big"))
    b(; kw...) = ModelOptions(; trade = :mrio, depreciation_fund = :benchmark, kw...)
    # without accumulation the stock scale stays at one, so the two forms coincide
    sh = dynoff(n_periods = 4, phil = (s, t) -> t == 3 ? 1.02 : 1.0)
    ra = run_dynamics(build(dp, b()), sh)
    rr = run_dynamics(build(dp, b(depreciation_fund = :replacement)), sh)
    @test ra.agg.consumption ≈ rr.agg.consumption rtol = 1e-10
    @test ra.agg.investment ≈ rr.agg.investment rtol = 1e-10
    # each 0.001 above its reading
    for (mo, kw, m) in ((b(deficit_closure = :real),
                         (; debt_feedback_speed = DEBT_TARGET_SPEED_DEFAULT), 0.9646),
                        (b(), (;), 0.9696), (b(fiscal = :balanced), (;), 0.9675),
                        (b(investment = :saving), (;), 0.9837),
                        (b(), (; indexation = :current), 0.9696))
        lam, _ = capital_root(dp, mo; kw...)
        @test lam <= m + 0.001
    end
    # the regional root under either indexation
    for kw in ((;), (; indexation = :current))
        lam, _ = capital_root(de, ModelOptions(public_agents = :regional,
                                               depreciation_fund = :benchmark); kw...)
        @test lam <= 0.9707
    end
    # on the accumulated stock the fund reinvests depreciation: capital reads 1.0217, 0.012 above
    _, _, rx = capital_root(dp, b(depreciation_fund = :replacement, investment = :saving))
    @test dominant_root(rx; cols = (:capital,)) > 1.01
    for kw in ((;), (; indexation = :current))
        _, K, _ = capital_root(dp, b(); phil = (s, t) -> 1.0, T = 20, kw...)
        @test maximum(abs.(K ./ K[:, 1] .- 1)) < 1e-8
        _, K, _ = capital_root(dp, b(); phil = (s, t) -> t >= 3 ? 1.02 : 1.0, kw...)
        @test all(K[:, 40] .> K[:, 1])
        @test all(abs.(K[:, 40] .- K[:, 39]) .< abs.(K[:, 20] .- K[:, 19]))
    end
end

@testset "the fund rides the stock the held return moves" begin
    d = load_data(datadir("small_open"))
    S1 = Set(d.sectors[sectors_in(d, 1)])
    mr = build(d, ModelOptions(capital_supply = :return))
    mb = build(d, ModelOptions(capital_supply = :return, depreciation_fund = :benchmark))
    @test mr.hh.dfund === :replacement
    @test build(d, ModelOptions(capital_supply = :stock)).hh.dfund === :benchmark
    br = run_dynamics(mr, dynoff(n_periods = 1))
    @test maximum(abs.(br.sectoral.output .- 1)) <= 1e-8
    bb = run_dynamics(mb, dynoff(n_periods = 1))
    @test br.agg.consumption ≈ bb.agg.consumption rtol = 1e-10
    sh = dynoff(n_periods = 2, phik = (s, t) -> t >= 2 && s in S1 ? 1.1 : 1.0)
    reset_model!(mr)
    reset_model!(mb)
    run_dynamics(mr, sh)
    run_dynamics(mb, sh)
    @test abs(value(mr.m[:KSC][d.regions[1]]) - 1) > 1e-4
    dep(m) = _solved_value(m.hh.dep[1])
    @test abs(dep(mr) / dep(mb) - 1) > 1e-6
end

@testset "welfare on saving nets the funds at the benchmark" begin
    dp = load_data(datadir("example_small"))
    mw = build(dp, ModelOptions(welfare = :saving))
    @test mw.hh.dfund !== :none
    @test abs(run_dynamics(mw, dynoff(n_periods = 1)).agg.ev[1]) <= 1e-6 * sum(dp.c0_r)
end

@testset "a household with no income left is told why, on its last accepted period" begin
    d = load_data(datadir("example_small"))
    pc = 0.25 / maximum(d.co2 ./ d.x0)
    path(a) = (s, t) -> pc * a * (min(t, 8) - 1)
    num = raw"[-\d.e+]+"
    hint = "; depreciation_fund = :benchmark holds the depreciation fund at replacement cost " *
           "whatever the capital earns, and depreciation_fund = :rental scales it with " *
           "capital income"
    funds = Regex("^period \\d+: the funds RoW saves apart \\($num\\) exceed its owned capital " *
                  "income \\($num\\), so its other income pays for them\\Q$hint\\E\$")
    # the run keeps the accepted periods and ends on the refused one, whose message it returns
    function stop(m, t, re, dy = DynOptions(n_periods = 8, carbon_price = path(1.0)),
                  notes = (funds,))
        logs, r = Test.collect_test_logs(() -> run_dynamics(m, dy))
        tail = Regex(re * "; trajectory truncated at period $(t - 1)\$")
        check_logs(logs, notes..., tail)
        @test maximum(r.agg.period) == t - 1
        @test r.status.status[end] == REFUSED_STATUS
        return string(first(l.message for l in logs if occursin(tail, string(l.message))))
    end
    head(t) = "^period $t: the consuming household of RoW has no income left to spend; in " *
              "period $(t - 1), the last accepted, its income after direct tax was $num " *
              "against $num in funds saved apart"
    saved = "; RoW's carbon receipts \\($num\\) go to the government, whose realised deficit " *
            "saves them to fund investment rather than household income, and "
    lump = "fiscal = :balanced with fiscal_instrument = :lump_sum and deficit_closure = :auto " *
           "returns them to households"
    both = head(8) * "\\Q$hint\\E" * saved * "carbon_revenue = :household or " * lump
    # the receipts the government saves are named with the settings that return them
    e = stop(build(d, ModelOptions(trade = :mrio, carbon = :tax)), 8, both)
    # the amounts are period 7's, not the refused solve's
    m7 = build(d, ModelOptions(trade = :mrio, carbon = :tax))
    test_warns(() -> run_dynamics(m7, DynOptions(n_periods = 7, carbon_price = path(1.0))), funds)
    ri = findfirst(==("RoW"), d.regions)
    sig(x) = round(x; sigdigits = 4)
    f7 = sum(_solved_value(f[ri]) for f in (m7.hh.dep, m7.hh.ret, m7.hh.zf))
    @test occursin("was $(sig(value(m7.hh.yinc[ri]))) against $(sig(f7)) in funds", e)
    # regional governments save the receipts alike
    stop(build(d, ModelOptions(trade = :mrio, carbon = :tax, public_agents = :regional)), 8, both)
    # receipts the households already receive leave the fund alone in the message
    stop(build(d, ModelOptions(trade = :mrio, carbon = :tax, carbon_revenue = :household,
                               fiscal = :balanced, fiscal_instrument = :lump_sum)), 8,
         head(8) * "\\Q$hint\\E")
    # a cap that needs its receipts is not offered the rebate
    e0 = sum(d.co2)
    stop(build(d, ModelOptions(trade = :mrio, carbon = :ets, ets_clearing = :auxiliary)), 4,
         head(4) * "\\Q$hint\\E" * saved * lump,
         DynOptions(n_periods = 6, ets_cap = t -> e0 * max(0.03, 1 - 0.2 * (t - 1))))
    # a stop neither the fund nor the receipts account for names neither; no funds, no amount
    dc = _start_run(m7, DynOptions(n_periods = 2))
    dc.hhlast["RoW"] = (; t = 1, yinc = 3.0e7, funds = 1.5e7, dep = 1.5e7, rent = 3.0e7,
                        over = false, carb = 1.0e6)
    @test occursin(Regex(head(2) * "\$"), _no_income(dc, 2, ri, "RoW"))
    dc.hhlast["RoW"] = (; t = 1, yinc = 3.0e7, funds = 0.0, dep = 0.0, rent = 3.0e7,
                        over = false, carb = 0.0)
    @test endswith(_no_income(dc, 2, ri, "RoW"), "its income after direct tax was 3.0e7")
    # nor is the rebate offered where the cap prices the household's fuel
    mh = test_warns(() -> build(d, ModelOptions(trade = :mrio, carbon = :ets, carbon_hh = true,
                                                household_emissions = :fuel)),
                    r"^household_emissions = :fuel: fuel is under half of the household's purchases")
    dh = _start_run(mh, DynOptions(n_periods = 2, ets_cap = t -> e0))
    dh.hhlast["RoW"] = (; t = 1, yinc = 1.0e7, funds = 1.6e7, dep = 1.6e7, rent = 2.0e6,
                        over = true, carb = 2.0e7)
    @test occursin(Regex(head(2) * "\\Q$hint\\E" * saved * lump * "\$"),
                   _no_income(dh, 2, ri, "RoW"))
    # a fund that moves with capital income leaves the household its wages
    mr = build(d, ModelOptions(trade = :mrio, carbon = :tax, depreciation_fund = :rental))
    r = test_warns(() -> run_dynamics(mr, DynOptions(n_periods = 8, carbon_price = path(1.0))))
    @test maximum(r.agg.period) == 8
end
