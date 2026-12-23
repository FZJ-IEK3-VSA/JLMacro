@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const NO_CORP_CFC =
    r"^the accounts carry no usable corporate capital consumption for RegionB, RegionA, RegionC,"
const CORP_NOTES = (r"^corporate_account = :accounts: no corporate surplus for RoW;",
                    r"^corporate_account = :accounts: a corporate item is missing for RegionC;")

@testset "the propensity replicates and holds a stationary baseline ($name)" for (name, les,
        opts, ropts) in (("small_one_region", false, ModelOptions(), ruleopts()),
                         ("example_small", false, ModelOptions(skills = true),
                          ruleopts(skills = true)),
                         ("example_small", true, ModelOptions(les = true), ruleopts(les = true)))
    d = les ? les_data(datadir(name)) : load_data(datadir(name))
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
                                                  fiscal = :balanced, fiscal_instrument = :tc,
                                                  tax_incidence = :source_region));
                     allow = AUTO_EMISSIONS)
    rtc = run_dynamics(mtc, dynoff(n_periods = 3, indexation = :current,
                                   epsilon = (r, t) -> t >= 2 ? 0.05 : 0.0))
    @test maximum(rtc.status.budget_resid[2:end]) < 1e-6
    @test all(isapprox.(rtc.agg.government, 1.0; atol = 1e-6))
end

@testset "reset_model! reproduces a fresh build under the propensity ($les)" for les in
        (false, true)
    d = les ? les_data(datadir("example_small")) : load_data(datadir("example_small"))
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
                    r"^the propensity spends more than a whole unit of disposable income at the margin in RegionA$"
                    ; allow = AUTO_EMISSIONS)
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
    # no region's lever falls on its investor here
    nolev = (lsh = zeros(length(dp.regions)), invlev = r -> 0.0)
    @test_throws r"to the cap" _check_period((mm = mc, M = mc.m, Rg = dp.regions, prop = true,
                                              fis_itr = true, fscope = :national, nolev...), 2)
    # where the base carries the rate at one, the solved rate itself meets the cap
    qo = argmin(q)
    @test q[qo] ≈ 1 rtol = 1e-12
    set_value!(mc.m[:TYR][dp.regions[qi]], 0.2)
    set_value!(mc.m[:TYR][dp.regions[qo]], (INCOME_TAX_CAP + 1) / 2)
    @test_throws r"effective rate of RegionB to the cap" _check_period((mm = mc, M = mc.m,
        Rg = dp.regions, prop = true, fis_itr = true, fscope = :national, nolev...), 2)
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
    # welfare = :saving refuses the default borrower: its saving is not positive at base
    @test_throws Regex("^welfare = :saving weighs saving in a Cobb-Douglas measure, and the \
        household saving of RegionA is not positive at base\$") build(d2,
                                                                  ModelOptions(welfare = :saving))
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
    d = les ? les_data(datadir(name)) : load_data(datadir(name))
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
                       investment_pool = :regional,
                       external = ExternalClosure(target = :benchmark))),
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
                                   skill_saving_rates = sk, skill_saving_level = :proportional,
                                   kw...)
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
    # off the base the fund values corporate capital consumption at KSC PINV, retention at rental
    reset_model!(mr)
    run_dynamics(mr, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0))
    pinv = value(mr.m[:PINV])
    ksc = [value(mr.m[:KSC][r]) for r in de.regions]
    kinc = [_kinc(mr, r) for r in de.regions]
    cr = corporate_rates(mr.d, mr.opts)
    @test abs(pinv - 1) > 1e-3
    @test [value(mr.hh.dep[x]) for x in 1:R] ≈ cfc .* ksc .* pinv rtol = 1e-9
    @test [value(mr.hh.ret[x]) for x in 1:R] ≈ cr.kappa .* (cr.sc .- mr.hh.ccr0) .* kinc rtol = 1e-9
    @test_throws(
        r"^corporate_cfc needs an enterprise fund and a depreciation fund, and corporate_saving = :household with the depreciation fund :benchmark builds no such pair$",
        build(de, ModelOptions(trade = :mrio, corporate_cfc = :retention)))
    @test_throws(
        r"^corporate_cfc needs an enterprise fund and a depreciation fund, and corporate_saving = :enterprise with the depreciation fund :none builds no such pair$",
        build(de, ModelOptions(; o..., depreciation_fund = :none, corporate_cfc = :retention)))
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
    mm = @test_logs((:warn,
                     r"^propensity_source = :accounts: no observed household saving for RoW,"),
                    build(dk, o()))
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

@testset "welfare_basis = :per_head reads as :aggregate where every index is one" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(baseline_scale = true))
    ev(b) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3, welfare_basis = b,
        epsilon = (r, t) -> r == "RegionA" && t == 2 ? 0.1 : 0.0)).regional.ev)
    ea, ep = ev(:aggregate), ev(:per_head)
    @test maximum(abs, ea) > 1e3
    # at one head per head the reading divides by one: 0.0 measured, bit for bit
    @test ep == ea
end

@testset "welfare on saving is NaN where the household's saving is not positive" begin
    dp = load_data(datadir("example_small"))
    mw = build(dp, ModelOptions(welfare = :saving))
    # epsilon at -1 in RegionA's period two drives its saving below zero there only
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> r == "RegionA" && t == 2 ? -1.0 : 0.0)
    res = test_warns(() -> run_dynamics(mw, dy),
        r"^the household saving of RegionA is not positive, so welfare = :saving is undefined; its ev and the aggregate ev carry NaN in that period; welfare = :consumption defines them$")
    rg = res.regional
    nan = isnan.(rg.ev)
    @test nan == ((rg.region .== "RegionA") .& (rg.period .== 2))
    @test only(rg.savings[nan]) < 0 && all(>(0), rg.savings[.!nan])
    @test isnan.(res.agg.ev) == [false, true, false]
end

"The saving the welfare measure weighs in period t's row: the propensity's, less the funds."
function hh_saving(mm, row, ri)
    f = _solved_value(mm.hh.dep[ri]) + _solved_value(mm.hh.ret[ri]) + _solved_value(mm.hh.zf[ri])
    return row.savings * row.consumer_price - f
end

@testset "welfare = :saving under les: saving beside supernumerary spending, $inv" for (inv, o) in
        ((:budget, (;)), (:johansen, (trade = :mrio,)))
    d = les_data(datadir("example_small"))
    mm = build(d, ModelOptions(; les = true, les_saving = :supernumerary, welfare = :saving,
                               investment = inv, o...))
    gu = gross_up(d)
    res = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0,
                                  report_detail = :extended))
    h, rg = res.household, res.regional[res.regional.period .== 2, :]
    for (ri, r) in enumerate(d.regions)
        on = (d.cons0[:, ri] .- d.gamma0[:, ri]) .> 0
        q0 = gu[ri] .* (d.cons0[on, ri] .- d.gamma0[on, ri])
        g0, s0, x = gu[ri] * sum(d.gamma0[:, ri]), sum(q0), mm.hh.x[ri]
        m = s0 + x
        # the propensity on the supernumerary base is the utility's weight on saving
        @test mm.hh.sb[ri] ≈ x / m rtol = 1e-12
        @test d.c0_r[ri] ≈ g0 + s0 rtol = 1e-12
        hr = h[(h.period .== 2) .& (h.region .== r) .& in.(h.sector, Ref(d.sectors)), :]
        ix = [findfirst(==(s), d.sectors) for s in hr.sector]
        c, g = zeros(length(d.sectors)), zeros(length(d.sectors))
        c[ix], g[ix] = hr.consumption, hr.committed
        β = q0 ./ s0
        sup = prod((c[on] .- g[on]) .^ β) / prod(β .^ β)
        row = rg[rg.region .== r, :][1, :]
        sv = hh_saving(mm, row, ri) / value(mm.m[:PINV])
        ev = sum(g) - g0 + m * ((sup / s0)^(s0 / m) * (sv / x)^(x / m) - 1)
        @test abs(row.ev - ev) <= 1e-7 * d.c0_r[ri]
    end
end

@testset "welfare = :saving under investment = :johansen: the utility of the saving forced" begin
    d = load_data(datadir("small_one_region"))
    mm = build(d, ModelOptions(investment = :johansen, welfare = :saving))
    res = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.05 : 1.0))
    r = d.regions[1]
    row = res.regional[res.regional.period .== 2, :][1, :]
    c0, x = d.c0_r[1], mm.hh.x[1]
    m0 = c0 + x
    a = c0 / m0
    C, S = value(mm.m[:CA][r]) * c0, hh_saving(mm, row, 1) / value(mm.m[:PINV])
    U = (C / c0)^a * (S / x)^(1 - a)
    # the cheapest bundle at base prices reaching U, by golden section on its consumption
    f(c) = c + x * (U / (c / c0)^a)^(1 / (1 - a))
    lo, hi, φ = 0.5 * c0, 2.0 * c0, (sqrt(5) - 1) / 2
    for _ in 1:200
        u, v = hi - φ * (hi - lo), lo + φ * (hi - lo)
        f(u) < f(v) ? (hi = v) : (lo = u)
    end
    @test abs(row.ev - (f((lo + hi) / 2) - m0)) <= 1e-9 * m0
    # the closure moves the propensity off the weights, so ev falls short of real spending's change
    @test abs(value(mm.m[:PSC]) - 1) > 1e-3
    @test row.ev < C + S - m0 - 1e-6 * m0
end

"The cheapest spending at base prices reaching (c - cb)^(1 - σ) s^σ = U, by golden section on c."
function hh_affine_cost(U, cb, σ, c0)
    f(c) = c + (U / (c - cb)^(1 - σ))^(1 / σ)
    lo, hi, φ = cb + 1e-9 * c0, 3.0 * c0, (sqrt(5) - 1) / 2
    for _ in 1:300
        u, v = hi - φ * (hi - lo), lo + φ * (hi - lo)
        f(u) < f(v) ? (hi = v) : (lo = u)
    end
    return f((lo + hi) / 2)
end

@testset "welfare = :saving under an affine propensity: Stone-Geary past the committed, $name" for
        (name, data, o) in (("budget", "example_small", (;)),
                            ("johansen", "small_one_region", (investment = :johansen,)))
    d, σ = load_data(datadir(data)), 0.6
    mm = build(d, ModelOptions(; propensity_form = :affine, marginal_saving_rate = σ,
                               welfare = :saving, o...))
    res = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0))
    for (ri, r) in enumerate(d.regions)
        rows = res.regional[res.regional.region .== r, :]
        row = rows[2, :]
        c0, x = d.c0_r[ri], mm.hh.x[ri]
        # the committed part the marginal rate leaves of the benchmark: c0 + x = cb + x / σ
        cb = c0 + x - x / σ
        @test value(mm.m[:AUT][r]) * mm.hh.pcx0[ri] ≈ σ * cb rtol = 1e-12
        C, S = value(mm.m[:CA][r]) * c0, hh_saving(mm, row, ri) / value(mm.m[:PINV])
        m0 = c0 + x
        @test abs(rows[1, :ev]) <= 1e-9 * m0
        @test abs(row.ev - (hh_affine_cost((C - cb)^(1 - σ) * S^σ, cb, σ, c0) - m0)) <=
              1e-9 * m0
        name == "budget" || continue
        # on its own budget the demand is the utility's: spending past the committed over saving
        pc = value(mm.m[:PC][r])
        @test pc * (C - cb) / (value(mm.m[:PINV]) * S) ≈ (1 - σ) / σ rtol = 1e-9
    end
end

@testset "welfare = :saving under an affine propensity: NaN below the committed part" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(propensity_form = :affine, marginal_saving_rate = 0.6,
                               welfare = :saving))
    # epsilon at 0.9 cuts RegionA's period-two spending below its committed part, saving kept
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> r == "RegionA" && t == 2 ? 0.9 : 0.0)
    res = test_warns(() -> run_dynamics(mm, dy), Regex("^the consumption of RegionA does not \
        exceed its committed part, so welfare = :saving is undefined; its ev and the aggregate \
        ev carry NaN in that period; welfare = :consumption defines them\$"))
    rg = res.regional
    nan = isnan.(rg.ev)
    @test nan == ((rg.region .== "RegionA") .& (rg.period .== 2))
    @test all(>(0), rg.savings)
end

@testset "welfare = :saving under an affine propensity no utility gives is refused: $name" for
        (name, d, o, why, fix) in (
        ("les, index", les_data(datadir("example_small")),
         (les = true, les_saving = :supernumerary),
         "under les the affine propensity of RegionA prices its autonomous part as the consumption \
         basket and spends it at the marginal shares", "set autonomous_spending = :committed"),
        ("proportional tiers", load_data(datadir("example_small")),
         (skills = true, saving_by_source = :by_skill, skill_saving_rates = [0.5, 0.5, 0.5],
          skill_saving_level = :proportional),
         "under skill_saving_level = :proportional the affine propensity of RegionA calibrates \
         its autonomous part on the whole base, so no source owns it",
         "use skill_saving_level = :absolute"))
    @test_throws Regex("^welfare = :saving needs a utility the demand comes from, and $why; \
        $fix\$") build(d, ModelOptions(; propensity_form = :affine, marginal_saving_rate = 0.6,
                                        welfare = :saving, o...))
end

"The minimum of a unimodal `f` on [lo, hi], by golden section."
function hh_golden(f, lo, hi)
    φ = (sqrt(5) - 1) / 2
    for _ in 1:300
        u, v = hi - φ * (hi - lo), lo + φ * (hi - lo)
        f(u) < f(v) ? (hi = v) : (lo = u)
    end
    return f((lo + hi) / 2)
end

"Stone-Geary demand with saving at rate σ out of budget Y, committed bundle g, shares β."
hh_geary(p, Y, g, β, σ) = g .+ β .* (1 - σ) .* (Y - sum(p .* g)) ./ p

@testset "autonomous_spending: Slutsky symmetric under :committed, not under :index" begin
    # two goods committed at one each, marginal shares one half, rate 0.2, autonomous 1, budget 20
    γ, β, σ, a, Y, p = [1.0, 1.0], [0.5, 0.5], 0.2, 1.0, 20.0, [1.0, 2.0]
    com(p, Y) = hh_geary(p, Y, γ .+ β .* a / σ, β, σ)
    idx(p, Y) = γ .+ β .* ((1 - σ) * (Y - sum(p .* γ)) + a * sum(β .* p)) ./ p
    function slutsky(q)
        h = 1e-6
        dp(i, j) = (q([k == j ? p[k] + h : p[k] for k in 1:2], Y)[i] -
                    q([k == j ? p[k] - h : p[k] for k in 1:2], Y)[i]) / 2h
        dy(i) = (q(p, Y + h)[i] - q(p, Y - h)[i]) / 2h
        return dp(1, 2) + q(p, Y)[2] * dy(1), dp(2, 1) + q(p, Y)[1] * dy(2)
    end
    c12, c21 = slutsky(com)
    @test abs(c12 - c21) <= 1e-8
    i12, i21 = slutsky(idx)
    @test i12 ≈ 1.76 rtol = 1e-8
    @test i21 ≈ 1.635 rtol = 1e-8
    # on one basket both spend alike, at any prices
    @test sum(p .* com(p, Y)) ≈ sum(p .* idx(p, Y)) rtol = 1e-14
end

const HH_LESAFF = (les = true, les_saving = :supernumerary, propensity_form = :affine,
                   marginal_saving_rate = 0.6)

"Rows of a household frame `h` for region r at period t, over the dataset's goods."
hh_rows(h, d, r, t) = h[(h.period .== t) .& (h.region .== r) .& in.(h.sector, Ref(d.sectors)), :]

"Region k's committed autonomous composition: its LES marginal shares or its benchmark basket."
hh_bundle(d, k, b) = (q = b === :marginal_shares ? max.(d.cons0[:, k] .- d.gamma0[:, k], 0.0) :
                          d.cons0[:, k]; q ./ sum(q))

"Largest gap between the cross terms of the Slutsky matrix of demand `q` at (p, Y), relative."
function hh_slutsky_gap(q, p, Y)
    n, x = length(p), q(p, Y)
    dp(i, j) = (h = 1e-3 * p[j]; (q([k == j ? p[k] + h : p[k] for k in 1:n], Y)[i] -
                                  q([k == j ? p[k] - h : p[k] for k in 1:n], Y)[i]) / 2h)
    dy(i) = (h = 1e-3 * Y; (q(p, Y + h)[i] - q(p, Y - h)[i]) / 2h)
    s = [dp(i, j) + x[j] * dy(i) for i in 1:n, j in 1:n]
    return maximum(abs.(s .- s')) / maximum(abs.(s))
end

# a productivity shock that moves relative prices, so the committed and marginal parts part
const HH_PHIS = (s, t) -> t == 2 ? 1 + 0.03 * (sum(codeunits(s)) % 3) : 1.0

"The LES table with income elasticities apart, so marginal and budget shares differ."
hh_eta_data() = test_warns(() -> load_data(datadir("example_small"); les = true,
                                           eta_table = Dict("g$i" => 0.6 + 0.15i for i in 0:5));
                           allow = LOAD_NOTES)

@testset "autonomous_spending = :committed: Stone-Geary demand, ev its money metric, $b" for b in
        (:marginal_shares, :budget_shares)
    d, σ = hh_eta_data(), 0.6
    mc = build(d, ModelOptions(; HH_LESAFF..., autonomous_spending = :committed,
                               autonomous_bundle = b, welfare = :saving))
    mi = build(d, ModelOptions(; HH_LESAFF...))
    dy = dynoff(n_periods = 2, phil = HH_PHIS, report_detail = :extended)
    rc, ri = run_dynamics(mc, dy), run_dynamics(mi, dy)
    gu = gross_up(d)
    at(x, t) = x.household[x.household.period .== t, :]
    # the benchmark replicates, and the two forms meet at its prices
    @test maximum(abs.(rc.sectoral.output[rc.sectoral.period .== 1] .- 1)) <= 1e-9
    @test at(rc, 1).consumption ≈ at(ri, 1).consumption rtol = 1e-10
    # off them they part: the index form spends its autonomous part at the marginal shares
    @test maximum(abs.(at(rc, 2).consumption ./ at(ri, 2).consumption .- 1)) > 1e-6
    for (k, r) in enumerate(d.regions)
        h = hh_rows(rc.household, d, r, 2)
        ix = [findfirst(==(s), d.sectors) for s in h.sector]
        w = hh_bundle(d, k, b)[ix] .* value(mc.m[:AUT][r]) ./ σ
        # committed: the LES quantities and the autonomous spending over the rate, as the bundle
        @test h.committed ≈ gu[k] .* d.gamma0[ix, k] .+ w rtol = 1e-10
        # past it the benchmark's spending past both commitments gives the marginal shares
        q = gu[k] .* (d.cons0[ix, k] .- d.gamma0[ix, k]) .- w
        on = q .> 1e-12 * sum(abs, q)
        β = q[on] ./ sum(q[on])
        sp = h.price .* (h.consumption .- h.committed)
        @test sp[on] ./ sum(sp) ≈ β rtol = 1e-9
        # and saving against it at the rate's odds
        row = rc.regional[(rc.regional.period .== 2) .& (rc.regional.region .== r), :][1, :]
        S = hh_saving(mc, row, k)
        @test sum(sp) / S ≈ (1 - σ) / σ rtol = 1e-9
        # the cheapest spending at base prices reaching the period's utility
        sup = prod((h.consumption[on] .- h.committed[on]) .^ β) / prod(β .^ β)
        U = sup^(1 - σ) * (S / value(mc.m[:PINV]))^σ
        m0 = d.c0_r[k] + mc.hh.x[k]
        e = sum(h.committed) + hh_affine_cost(U, 0.0, σ, d.c0_r[k])
        @test abs(row.ev - (e - m0)) <= 1e-9 * m0
    end
end

# the benchmark fixes the committed total, not how the autonomous part divides among the goods
@testset "autonomous_bundle: one benchmark, two compositions, two demands off it" begin
    run(d, b) = run_dynamics(build(d, ModelOptions(; HH_LESAFF..., autonomous_bundle = b,
                                                   autonomous_spending = :committed)),
                             dynoff(n_periods = 2, phil = HH_PHIS, report_detail = :extended))
    c(x, t) = x.household.consumption[x.household.period .== t]
    # unit income elasticities make the marginal shares the budget shares: one composition
    du = les_data(datadir("example_small"))
    @test maximum(abs.(c(run(du, :marginal_shares), 2) ./ c(run(du, :budget_shares), 2) .- 1)) <=
          1e-10
    d = hh_eta_data()
    rm, rb = run(d, :marginal_shares), run(d, :budget_shares)
    @test c(rm, 1) ≈ c(rb, 1) rtol = 1e-10
    @test maximum(abs.(c(rm, 2) ./ c(rb, 2) .- 1)) > 1e-5
    # the marginal composition keeps the LES calibration's marginal shares
    for (k, r) in enumerate(d.regions)
        h = hh_rows(rm.household, d, r, 2)
        ix = [findfirst(==(s), d.sectors) for s in h.sector]
        sp = h.price .* (h.consumption .- h.committed)
        on = sp .> 0
        @test sp[on] ./ sum(sp) ≈ _les_marginal(d, k)[ix][on] rtol = 1e-9
    end
end

@testset "autonomous_spending = :committed under demand_shifters: $b, $cm" for (b, cm) in
        ((:marginal_shares, :rebased), (:budget_shares, :rebased), (:budget_shares, :fixed))
    d, σ, a = hh_eta_data(), 0.6, 1.02
    mm = build(d, ModelOptions(; HH_LESAFF..., demand_shifters = true, welfare = :saving,
                               autonomous_spending = :committed, autonomous_bundle = b))
    dy = dynoff(n_periods = 2, phil = HH_PHIS, report_detail = :extended, committed_marginal = cm,
                taste = (i, r, t) -> t >= 2 ? 0.8 + 0.2 * (sum(codeunits(i)) % 3) : 1.0,
                committed = (i, r, t) -> t >= 2 ? a : 1.0)
    res = run_dynamics(mm, dy)
    gu = gross_up(d)
    @test maximum(abs.(res.sectoral.output[res.sectoral.period .== 1] .- 1)) <= 1e-9
    @test maximum(abs.(res.regional.ev[res.regional.period .== 1])) <= 1e-7 * sum(d.c0_r)
    dm = demand_multipliers(mm, dy, 2)
    for (k, r) in enumerate(d.regions)
        h = hh_rows(res.household, d, r, 2)
        ix = [findfirst(==(s), d.sectors) for s in h.sector]
        x = dm[dm.region .== r, :]
        x = x[[findfirst(==(s), x.good) for s in h.sector], :]
        # the committed factor scales the autonomous bundle as it scales the LES quantity
        w = a .* hh_bundle(d, k, b)[ix] .* value(mm.m[:AUT][r]) ./ σ
        @test h.committed ≈ gu[k] .* x.committed .+ w rtol = 1e-10
        # past it the period's marginal shares, saving at the rate's odds
        sp = h.price .* (h.consumption .- h.committed)
        on = x.marginal_share .> 0
        β = x.marginal_share[on]
        @test sp[on] ./ sum(sp) ≈ β rtol = 1e-9
        row = res.regional[(res.regional.period .== 2) .& (res.regional.region .== r), :][1, :]
        S = hh_saving(mm, row, k)
        @test sum(sp) / S ≈ (1 - σ) / σ rtol = 1e-9
        # Stone-Geary on the period's preferences, so its Slutsky matrix is symmetric
        p, g, Y = h.price[on], h.committed[on], sum(h.price .* h.consumption) + S
        @test hh_geary(p, Y - sum(h.price[.!on] .* h.committed[.!on]), g, β, σ) ≈
              h.consumption[on] rtol = 1e-9
        @test hh_slutsky_gap((pp, y) -> hh_geary(pp, y, g, β, σ), p, Y) <= 1e-8
        # ev: the cheapest spending at base prices reaching the period's utility
        sup = prod((h.consumption[on] .- g) .^ β) / prod(β .^ β)
        U = sup^(1 - σ) * (S / value(mm.m[:PINV]))^σ
        m0 = d.c0_r[k] + mm.hh.x[k]
        e = sum(h.committed) + hh_affine_cost(U, 0.0, σ, d.c0_r[k])
        @test abs(row.ev - (e - m0)) <= 1e-9 * m0
    end
end

@testset "autonomous_spending = :committed: refusals, with the reason" begin
    dl, d = les_data(datadir("example_small")), load_data(datadir("example_small"))
    msg(dd, o) = try
        build(dd, ModelOptions(; o...)); nothing
    catch e
        e isa Refusal || rethrow(); e.msg
    end
    @test msg(d, (propensity_form = :affine, marginal_saving_rate = 0.6,
                  autonomous_spending = :committed)) == "autonomous_spending = :committed \
        commits fixed quantities beside the LES ones, and under les = false the autonomous \
        spending already buys a fixed quantity of the consumption composite; drop it"
    @test msg(dl, (les = true, autonomous_spending = :committed)) == "autonomous_spending = \
        :committed commits the affine propensity's autonomous spending over its marginal \
        rate; set propensity_form = :affine"
    @test msg(dl, (HH_LESAFF..., marginal_saving_rate = 0.0,
                   autonomous_spending = :committed)) == "autonomous_spending = :committed \
        commits the autonomous spending over the marginal saving rate, so the rate must be \
        positive"
    @test msg(dl, (HH_LESAFF..., autonomous_bundle = :budget_shares)) == "autonomous_bundle \
        composes the committed autonomous quantities, which autonomous_spending = :index does \
        not commit; set autonomous_spending = :committed"
    @test msg(dl, (HH_LESAFF..., autonomous_spending = :committed, autonomous_bundle = :nope)) ==
          "unknown autonomous_bundle :nope; pick from :marginal_shares, :budget_shares"
    # the benchmark basket commits a good beyond what its consumption leaves past the LES part
    @test msg(hh_eta_data(), (HH_LESAFF..., marginal_saving_rate = 0.8,
                              autonomous_spending = :committed,
                              autonomous_bundle = :budget_shares)) == "autonomous_bundle = \
        :budget_shares commits 3079.0 of RegionA:g0 in RegionA, all its benchmark consumption \
        past the LES committed quantity or more, " * "which leaves it no marginal share; use \
        autonomous_bundle = :marginal_shares or autonomous_spending = :index"
    @test msg(hh_eta_data(), (HH_LESAFF..., marginal_saving_rate = 0.8,
                              autonomous_spending = :committed)) === nothing
    @test msg(dl, (les = true, household = :rule, autonomous_spending = :committed)) ==
          "autonomous_spending reads the saving propensity, which household = :rule does not \
          build; set household = :propensity"
    @test msg(dl, (HH_LESAFF..., autonomous_spending = :nope)) == "unknown autonomous_spending \
        :nope; pick from :index, :committed"
end


@testset "welfare = :saving under growth: the committed part rides the scale index, $name" for
        (name, d, o) in (("affine", load_data(datadir("example_small")),
                          (propensity_form = :affine, marginal_saving_rate = 0.6)),
                         ("les, committed", les_data(datadir("example_small")),
                          (HH_LESAFF..., autonomous_spending = :committed)))
    # on the scale index the committed share holds on a balanced path, as committed_index = :scale
    σ, g, gu = 0.6, t -> 1.02^(t - 1), gross_up(d)
    mm = build(d, ModelOptions(; o..., welfare = :saving, baseline_scale = true))
    dc = _start_run(mm, dynoff(n_periods = 4, scale = (r, t) -> g(t), report_detail = :extended,
                               phil = (s, t) -> t >= 3 ? 1.03 : 1.0))
    for t in 1:4
        @test _period!(dc, t)
        for (k, r) in enumerate(d.regions)
            row = dc.reg[(dc.reg.period .== t) .& (dc.reg.region .== r), :][1, :]
            c0, x = d.c0_r[k], mm.hh.x[k]
            S = hh_saving(mm, row, k) / value(mm.m[:PINV])
            if mm.opts.les
                h = hh_rows(dc.hcell, d, r, t)
                ix = [findfirst(==(s), d.sectors) for s in h.sector]
                β = _les_marginal(d, k)[ix]
                on = β .> 0
                # the LES quantities ride population, one here; the autonomous ones the scale
                @test h.committed ≈ gu[k] .* d.gamma0[ix, k] .+ β .* mm.hh.autb[k] / σ * g(t) rtol =
                      1e-10
                sup = prod((h.consumption[on] .- h.committed[on]) .^ β[on]) / prod(β[on] .^ β[on])
                e = sum(h.committed) + hh_affine_cost(sup^(1 - σ) * S^σ, 0.0, σ, c0)
            else
                ct = (c0 + x - x / σ) * g(t)
                @test value(mm.m[:AUT][r]) * mm.hh.pcx0[k] / σ ≈ ct rtol = 1e-12
                C = value(mm.m[:CA][r]) * c0
                e = hh_affine_cost((C - ct)^(1 - σ) * S^σ, ct, σ, c0)
            end
            @test abs(row.ev - (e - c0 - x)) <= 1e-9 * (c0 + x)
        end
    end
end

const HH_TIERS = (skills = true, saving_by_source = :by_skill,
                  skill_saving_rates = [0.05, 0.1, 0.15], skill_saving_level = :absolute)

@testset "welfare = :saving by source: an earner per source, their measures summed, $name" for
        (name, d, o) in (
        ("average", load_data(datadir("example_small")), (;)),
        ("average, proportional", load_data(datadir("example_small")),
         (skill_saving_level = :proportional,)),
        ("affine", load_data(datadir("example_small")),
         (propensity_form = :affine, marginal_saving_rate = 0.97)),
        # a smaller committed part leaves the rest of the base a positive share
        ("les", les_data(datadir("example_small"); frisch = -1.2),
         (les = true, les_saving = :supernumerary, skill_saving_rates = [0.3, 0.3, 0.3])),
        ("les, committed", les_data(datadir("example_small"); frisch = -1.2),
         (HH_LESAFF..., skill_saving_rates = [0.3, 0.3, 0.3], autonomous_spending = :committed)))
    mm = build(d, ModelOptions(; HH_TIERS..., o..., welfare = :saving))
    res = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0))
    M, les, gu = mm.m, mm.opts.les, gross_up(d)
    aff = mm.opts.propensity_form === :affine
    pinv = value(M[:PINV])
    for (k, r) in enumerate(d.regions)
        row = res.regional[(res.regional.period .== 2) .& (res.regional.region .== r), :][1, :]
        hs = hh_saving(mm, row, k)
        hm = mm.hh
        yb = value(hm.yinc[k]) - _solved_value(hm.dep[k]) - _solved_value(hm.ret[k]) -
             _solved_value(hm.zf[k])
        y, c = value.(mm.hh.src[k].y), value.(mm.hh.src[k].c)
        s = value(M[:SPROP][r])
        # each tier spends at its own rate: given, or the propensity's scaled by its weight
        rk = _proportional(mm.opts) ? s .* mm.hh.tw[k] : _skill_rates(mm.opts, k)
        @test c ≈ (1 .- rk) .* y rtol = 1e-12
        p(i) = value(M[:PDH][mm.ht[(i, k)]])
        β = les ? _les_marginal(d, k) : Float64[]
        on = findall(>(0), β)
        g0 = les ? gu[k] * sum(d.gamma0[:, k]) : 0.0
        kb = les ? sum(p(i) * gu[k] * d.gamma0[i, k] for i in eachindex(d.sectors)
                       if d.gamma0[i, k] > 0) : 0.0
        au = aff ? value(M[:AUT][r]) : 0.0
        pa = les ? sum(β[i] * p(i) for i in on) : value(M[:PC][r])
        # the rest spends the committed, then by its propensity: the sources make up the budget
        crest = kb + (1 - s) * (yb - kb - sum(y)) + au * pa
        @test sum(c) + crest ≈ yb - hs rtol = 1e-12
        # each tier: Cobb-Douglas at its rate, its EV against the numerical Hicksian EV
        defl = les ? exp(sum(β[i] * log(p(i)) for i in on)) : value(M[:PC][r])
        y0 = mm.hh.ykd0[k]
        ev = [hh_affine_cost((c[j] / defl)^(1 - rk[j]) * ((y[j] - c[j]) / pinv)^rk[j], 0.0, rk[j],
                             (1 - rk[j]) * y0[j]) - y0[j] for j in eachindex(y)]
        # the rest: Stone-Geary past the LES and the autonomous committed parts
        C0, S0 = d.c0_r[k] - sum((1 .- rk) .* y0), mm.hh.x[k] - sum(rk .* y0)
        cb = aff ? C0 + S0 - S0 / s : g0
        ct = g0 + (aff ? au * mm.hh.pcx0[k] / s : 0.0)
        sup = (crest - kb - (aff ? au * pa / s : 0.0)) / defl
        w = S0 / (S0 + C0 - cb)
        sr = (hs - sum(y .- c)) / pinv
        push!(ev, ct + hh_affine_cost(sup^(1 - w) * sr^w, 0.0, w, C0) - C0 - S0)
        m0 = d.c0_r[k] + mm.hh.x[k]
        @test abs(row.ev - sum(ev)) <= 1e-9 * m0
    end
end

@testset "welfare = :saving by source: NaN where a source's saving is not positive" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(; HH_TIERS..., skill_saving_rates = [0.11, 0.11, 0.11],
                               welfare = :saving))
    # epsilon at -0.13 lifts spending past a tier's income at its rate, not the household's
    dy = dynoff(n_periods = 2, epsilon = (r, t) -> r == "RegionA" && t == 2 ? -0.13 : 0.0)
    why = "saves nothing or spends no more than its committed part"
    res = test_warns(() -> run_dynamics(mm, dy), Regex("^a source of RegionA $why, so welfare = \
        :saving is undefined; its ev and the aggregate ev carry NaN in that period; welfare = \
        :consumption defines them\$"))
    rg = res.regional
    @test isnan.(rg.ev) == ((rg.region .== "RegionA") .& (rg.period .== 2))
    @test all(>(0), rg.savings)
end

@testset "welfare = :saving under les with saving on all income is refused, with the reason" begin
    d = les_data(datadir("example_small"))
    @test_throws Regex("^welfare = :saving weighs saving in the utility the demand comes from, \
        and les_saving = :total, a fixed saving share beside Stone-Geary goods, comes from no \
        utility; set les_saving = :supernumerary\$") build(d, ModelOptions(les = true,
                                                                        welfare = :saving))
end

@testset "flow_budget = :apart is refused where no anchor scale meets the rule's flows" begin
    d = load_data(datadir("example_small"))
    why(o) = (try build(d, o); "" catch e; e isa Refusal || rethrow(); e.msg end)
    lead = "flow_budget = :apart keeps the consumption rule's flows out of the stocks apart from \
        the anchor scale on its lagged budget, and "
    @test why(ModelOptions(flow_budget = :apart)) == lead * "household = :propensity spends out \
        of the period's income, the stocks' flows in it, and keeps no lagged budget to scale; \
        drop it"
    @test why(ruleopts(flow_budget = :apart, price_anchor = :none)) == lead * "price_anchor = \
        :none builds no anchor scale, so the flows already keep their own value in the budget; \
        drop it"
    @test why(ruleopts(flow_budget = :apart, investment = :saving)) == lead * "this closure pins \
        a price index, so the build needs no anchor scale and the flows already keep their own \
        value in the budget; drop it"
    # there the rule's whole target is its budget, at the period's price: no scale to divide
    for o in (ruleopts(trade = :mrio, price_anchor = :none),
              ruleopts(trade = :mrio, investment = :saving))
        dc = _start_run(build(d, o), dynoff(n_periods = 1))
        @test !dc.cbsplit && !haskey(MPSGE.object_dict(dc.M), :ANC)
    end
end

@testset "a household with no income left is told why, on its last accepted period" begin
    d = load_data(datadir("example_small"))
    pc = 0.25 / maximum(d.co2 ./ d.x0)
    path(a) = (s, t) -> pc * a * (min(t, 8) - 1)
    num = raw"[-\d.e+]+"
    hint = "; depreciation_fund = :benchmark holds the fund at replacement cost, and :rental \
            scales it with capital income"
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
    # a cap pricing the household's fuel is offered the rebate, which it builds on that base
    mh = test_warns(() -> build(d, ModelOptions(trade = :mrio, carbon = :ets, carbon_hh = true,
                                                household_emissions = :fuel)),
                    r"^household_emissions = :fuel: fuel is under half of the household's purchases")
    dh = _start_run(mh, DynOptions(n_periods = 2, ets_cap = t -> e0))
    dh.hhlast["RoW"] = (; t = 1, yinc = 1.0e7, funds = 1.6e7, dep = 1.6e7, rent = 2.0e6,
                        over = true, carb = 2.0e7)
    @test occursin(Regex(head(2) * "\\Q$hint\\E" * saved * "carbon_revenue = :household or " *
                         lump * "\$"), _no_income(dh, 2, ri, "RoW"))
    # a fund that moves with capital income leaves the household its wages
    mr = build(d, ModelOptions(trade = :mrio, carbon = :tax, depreciation_fund = :rental))
    r = test_warns(() -> run_dynamics(mr, DynOptions(n_periods = 8, carbon_price = path(1.0))))
    @test maximum(r.agg.period) == 8
end

@testset "a per-region peg draws the carbon price's index gap from household spending" begin
    d = load_data(datadir("example_small"))
    cp = 0.5 * 0.25 / maximum(d.co2 ./ d.x0)
    function step2(scope)
        mm = build(d, ModelOptions(baseline_scale = true, carbon = :tax,
                                   external = fixed_foreign_savings(; scope)))
        dc = _start_run(mm, dynoff(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? cp : 0.0))
        @test _period!(dc, 1) && _period!(dc, 2)
        return mm, dc
    end
    gap(mm) = cpi_index(mm, "RegionA") / cpi_index(mm, "RoW") - 1
    # with no per-region lever the price moves RegionA's index against the residual's
    mn, _ = step2(:auto)
    @test gap(mn) ≈ 0.04579039196127632 rtol = 1e-6
    mm, dc = step2(:regional)
    r, pc = "RegionA", consumer_price(mm, "RegionA")
    @test abs(gap(mm)) < 1e-15
    # the levers sum to zero, the residual's household taking what the others give up
    lev = [dc.fsav(x) for x in d.regions]
    @test lev[1] < 0 && lev[2] < 0 && abs(sum(lev)) <= 1e-15 * lev[3]
    cb, fs = _cbud(mm, r), dc.fsav(r)
    @test fs / cb ≈ -0.5258116822635008 rtol = 1e-6
    # the propensity's budget leaves the lever out, and spending is that budget plus the lever
    hh = mm.hh
    y = _solved_value(hh.yinc[1])
    f = sum(_solved_value.((hh.dep[1], hh.ret[1], hh.zf[1])))
    @test abs(cb - (1 - value(mm.m[:SPROP][r])) * (y - f)) <= 1e-15 * cb
    @test dc.hhcarb(1) == 0.0
    row = only(eachrow(dc.reg[(dc.reg.period .== 2) .& (dc.reg.region .== r), :]))
    @test row.consumption * pc ≈ cb + fs rtol = 1e-15
    # the saving is the propensity's, so the recorded row misses income by the lever alone
    @test row.income - row.consumption - row.savings ≈ -fs / pc rtol = 1e-14
end

@testset "a household the per-region lever leaves no income is told the lever's share" begin
    d = load_data(datadir("example_small"))
    cp = 0.25 / maximum(d.co2 ./ d.x0)
    num = raw"([-\d.e+]+)"
    sig(x) = round(x; sigdigits = 4)
    for (f, t, y, fund) in ((1.0, 2, "3.652e6", "905500.0"), (0.75, 4, "2.741e6", "769700.0"))
        mm = build(d, ModelOptions(baseline_scale = true, carbon = :tax,
                                   external = fixed_foreign_savings(scope = :regional)))
        dc = _start_run(mm, dynoff(n_periods = t, carbon_price = (s, u) -> u >= 2 ? f * cp : 0.0))
        logs, ok = Test.collect_test_logs(() -> [_period!(dc, u) for u in 1:t])
        @test ok == [trues(t - 1); false]
        re = Regex("^period $t: the consuming household of RegionA has no income left to spend; " *
                   "in period $(t - 1), the last accepted, its income after direct tax was " *
                   "\\Q$y\\E against \\Q$fund\\E in funds saved apart; the per-region " *
                   "foreign-savings lever takes $num, $num times its consumption budget of " *
                   "$num, to hold its price index; a smaller shock avoids it; external " *
                   "scope = :auto pools the lever nationally and may avoid it too; the run " *
                   "sets anchor = :off, so the price level of the lagged budget rules is " *
                   "free to drift, and anchor = :require holds it; " *
                   "trajectory truncated at period $(t - 1)\$")
        m = match(re, string(only(logs).message))
        @test m !== nothing
        # the numbers are the refused solve's, which the model still holds
        fs, cb = dc.fsav("RegionA"), _cbud(mm, "RegionA")
        @test m.captures == string.(sig.([-fs, -fs / cb, cb]))
        @test -fs / cb > 1
    end
end

@testset "on a live external account the fixed rate's one national lever is named" begin
    d = load_data(datadir("small_open_island"))
    cp = 0.5 / maximum(d.co2 ./ d.x0)
    tax = dynoff(n_periods = 2, carbon_price = (s, u) -> u >= 2 ? cp : 0.0)
    xr(sc) = build(d, ModelOptions(baseline_scale = true, carbon = :tax,
                                   external = fixed_real_exchange(scope = sc)))
    dc = _start_run(xr(:regional), tax)
    logs, ok = Test.collect_test_logs(() -> [_period!(dc, u) for u in 1:2])
    @test ok == [true, false]
    msg = string.(getfield.(logs, :message))
    @test length(msg) == 2
    @test contains(msg[1], r"^period 2: the parameter continuation reached 0\.\d+ of the step")
    @test contains(msg[2], Regex("^period 2: the consuming household of RegionA has no " *
        "income left to spend: .+; the per-region foreign-savings lever takes .+ to hold its " *
        "price index; a smaller shock avoids it; external scope = :auto pools the lever " *
        "nationally and may avoid it too(; .+)?\$"))
    # the national lever carries the same tax with every household's income positive
    r = test_warns(() -> run_dynamics(xr(:auto), tax); allow = (FUNDS_NOTE, AUTO_EMISSIONS...))
    @test all(==("LOCALLY_SOLVED"), r.status.status)
    @test all(>(0), r.regional.income)
end

@testset "a world price past a household's income stops on the halved continuation" begin
    d = load_data(datadir("small_open"))
    # income 69813 at a price of 5000, none at 7000: past the finest split's first step at 1e6
    re = Regex("^period 2: the consuming household of RegionA has no income left to spend: " *
               "along the parameter continuation from period 1 its income falls to 0\\.0 at " *
               "0\\.008 of the step, on a line that reaches zero at 0\\.008; in period 1, the " *
               "last accepted, .+; trajectory truncated at period 1\$")
    pw = DynOptions(n_periods = 2, pwm = (s, t) -> s == "RegionA:g4" && t >= 2 ? 1e6 : 1.0)
    r = test_warns(() -> run_dynamics(build(d, ModelOptions(esub_imp = 1.0)), pw),
                   r"^period 2: the parameter continuation reached 0\.0625 of the step", re;
                   allow = (FUNDS_NOTE, AUTO_EMISSIONS...))
    @test r.status.status == ["LOCALLY_SOLVED", "REFUSED"] && nrow(r.agg) == 1
end

@testset "an investor the lever leaves nothing is stopped; released stocks count as income" begin
    sig(x) = round(x; sigdigits = 4)
    re =
    r"^period 2: the per-region foreign-savings lever of RegionA takes (\S+), more than its investment budget of (\S+), to hold its price index; external incidence = :household or a smaller shock avoids it(; .+)?; trajectory truncated at period 1$"
    function steps(d, f; inc = :investment)
        cp = f * 0.25 / maximum(d.co2 ./ d.x0)
        mm = build(d, ModelOptions(public_agents = :regional, baseline_scale = true, carbon = :tax,
                                   external = fixed_foreign_savings(scope = :regional,
                                                                    incidence = inc)))
        dc = _start_run(mm, dynoff(n_periods = 2, carbon_price = (s, u) -> u >= 2 ? cp : 0.0))
        logs, ok = Test.collect_test_logs(() -> [_period!(dc, u) for u in 1:2])
        return mm, dc, logs, ok
    end
    stopped(mm, dc, logs) = (m = match(re, string(only(logs).message));
        y = _endowment_value(mm.m[:INVEST]["RegionA"]); fs = dc.invlev("RegionA");
        m !== nothing && y <= 0 && m.captures[1:2] == string.(sig.([-fs, y - fs])))
    d = load_data(datadir("example_small"))
    # at 0.7 of the price the investor keeps 52640; at 0.75 the lever (1.537e6) passes 972500
    mm, dc, logs, ok = steps(d, 0.7)
    @test ok == [true, true] && isempty(logs)
    mm, dc, logs, ok = steps(d, 0.75)
    @test ok == [true, false] && stopped(mm, dc, logs)
    # at 0.73125 it keeps 8423 of a budget of 972500: a small income is a solved period
    mm, dc, logs, ok = steps(d, 0.73125)
    y = _endowment_value(mm.m[:INVEST]["RegionA"])
    @test ok == [true, true] && isempty(logs) && 0 < y < 0.01 * value(mm.m[:IBUD]["RegionA"])
    # RegionA releases 150000 of a good: lever past the budget, income still positive at 0.14
    i = argmax(d.inv_r[:, 1])
    d.invnt_r[i, 1] += d.inv_r[i, 1] + 1.5e5
    d.inv_r[i, 1] = -1.5e5
    mm, dc, logs, ok = steps(d, 0.14)
    M = mm.m
    fa, y = value(M[:FSAV]["RegionA"]), _endowment_value(M[:INVEST]["RegionA"])
    # measured: IBUD + lever -73364, income 72092 and spent whole
    @test ok == [true, true] && value(M[:IBUD]["RegionA"]) + fa < -5e4 && y > 5e4
    @test value(M[:INVEST]["RegionA"]) ≈ y rtol = 1e-12
    @test value(M[:PINV]["RegionA"]) * public_budgets(d, mm.opts).i[1] *
          value(M[:IA]["RegionA"]) ≈ y rtol = 1e-12
    # at 0.18 the lever (501200) passes the budget with the release (358800)
    mm, dc, logs, ok = steps(d, 0.18)
    @test ok == [true, false] && stopped(mm, dc, logs)
    # the household's stop reads its own part: 0.9 of RegionA's lever at a share of 0.1
    mm, dc, logs, ok = steps(load_data(datadir("example_small")), 1.0; inc = 0.1)
    m = match(r"the per-region foreign-savings lever takes ([-\d.e+]+), ",
              string(only(logs).message))
    @test ok == [true, false] && m.captures[1] == string(sig(-0.9 * dc.fsav("RegionA")))
end

@testset "the investor's part of the lever lets spending steer the foreign stocks" begin
    d = load_data(datadir("example_small"))
    msg(o, dy) = (try _check_nfa(o, dy, d); "" catch e; e isa Refusal ? e.msg : rethrow() end)
    o(inc) = ModelOptions(public_agents = :regional,
                          external = fixed_foreign_savings(scope = :regional, incidence = inc))
    dy(mu) = dynoff(n_periods = 8, nfa_interest = 0.03, nfa0 = [1e5, -1e5, 0.0],
                    nfa_feedback = mu === nothing ? :none : :consumption,
                    nfa_feedback_speed = something(mu, :measured))
    # all on the household the peg leaves the root at 1 + rate, so steering is refused
    @test msg(o(0.0), dy(1.0)) == "nfa_feedback = :consumption spends to steer the foreign \
        stocks, and the per-region foreign-saving lever under fixed saving leaves a root at 1 \
        + nfa_interest whatever is spent; set nfa_feedback = :none"
    # its rates leave A and B roots over one: small 1.019, 1.023; big 1.023, 1.019; 1.011 at share 1
    @test msg(o(0.5), dy(:import_share)) == "nfa_feedback_speed = :import_share reads the \
        import share of spending, which the peg under external incidence = 0.5 offsets but for \
        the gap between household and investor imports; give the rates"
    # :auto stays off under any share
    @test nfa_feedback_of(o(1.0), dy(nothing)) === :none
    @test nfa_feedback_of(o(1.0), _with(dy(nothing); nfa_feedback = :auto)) === :none
    ratio(inc, mu) = (g = run_dynamics(build(d, o(inc)), dy(mu)).regional;
        [(x = g.nfa[g.region .== r]; x[end] / x[end - 1]) for r in ("RegionA", "RegionB")])
    # measured last-period roots at 3 per cent: 1.028 unsteered, 0.963 and 0.997 at one
    @test all(>(1.02), ratio(0.5, nothing))
    @test all(<(1), ratio(0.5, 1.0))
    @test all(<(1), ratio(1.0, :measured))
    # the measured map's root at rates 0 and 1: share 1 1.0285, 0.9781; 0.5 1.0292, 1.0012
    rk(inc) = (m = _nfa_lags(build(d, o(inc)), dy(:measured));
        [maximum(abs, eigvals(m.companion(fill(k, 3)))) for k in (0.0, 1.0)])
    a1, a5 = rk(1.0), rk(0.5)
    @test a1[2] < 0.98 < a5[2]
    # the rate pulls the root by about the investor's share: 0.556 of the full share's pull
    @test 0.5 < (a5[1] - a5[2]) / (a1[1] - a1[2]) < 0.6
    # so below the full share the rate the target needs passes the whole stock in a period
    err(inc) = (try ratio(inc, :measured); "" catch e; e isa Refusal ? e.msg : rethrow() end)
    for inc in (0.5, :absorption)
        @test err(inc) == "under external incidence = $(repr(inc)) only the investor's part of \
            the lever steers, the household's offsetting its spending: no rate up to the whole \
            stock in a period brings the root to 0.98; give the rates"
    end
end

@testset "a region that saves nothing: its owner's results hold in any money unit" begin
    q(f) = test_warns(f; allow = (LOAD_NOTES..., AUTO_EMISSIONS..., FUNDS_NOTE))
    # the table's partial consumer-tax base, as it loads
    ld(; kw...) = test_warns(() -> load_data(datadir("small_borrower"); kw...),
                             r"^the consumer-tax take of RegionA is scaled up from a partial base by 1\.84$";
                             allow = LOAD_NOTES)
    d1, dk = ld(), ld(scale = 1000.0)
    @test d1.savinv0_r[1] == 0 && d1.borrow0_r[1] > 0
    r1 = q(() -> run_dynamics(build(d1, ModelOptions()), dynoff(n_periods = 2))).regional
    rk = q(() -> run_dynamics(build(dk, ModelOptions()), dynoff(n_periods = 2))).regional
    for c in (:cpi, :wage, :rental, :consumer_price, :output_price, :unemployment)
        @test rk[!, c] ≈ r1[!, c] rtol = 1e-7
    end
    for c in (:gdp, :income, :consumption, :savings, :exports, :imports)
        @test 1000 .* rk[!, c] ≈ r1[!, c] rtol = 1e-7
    end
end
