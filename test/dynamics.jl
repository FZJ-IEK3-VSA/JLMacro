@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "baseline stationary + accounting ($name)" for (name, opts) in
        (("small_one_region", ModelOptions()), ("small_borrower", ModelOptions(skills = true)))
    d = load_data(datadir(name))
    res = run_dynamics(build(d, opts), dynoff(n_periods = 3))
    @test nrow(res.agg) == 3
    @test all(isapprox.(res.agg.gdp, 1.0; atol = 1e-6))
    for r in unique(res.regional.region)
        sub = res.regional[res.regional.region .== r, :]
        @test all(isapprox.(sub.consumption, sub.consumption[1]; rtol = 1e-5))
        @test all(isapprox.(sub.employment, sub.employment[1]; rtol = 1e-5))
    end
end

@testset "consumption shock lowers GDP" begin
    d = load_data(datadir("example_small"))
    res = run_dynamics(build(d, ruleopts()), cons_shock(d))
    @test all(isapprox.(res.sectoral.output[1:length(d.sectors)], 1.0; atol = 1e-6))
    @test res.agg.gdp[3] < 1.0
    @test res.agg.consumption[3] < res.agg.consumption[1]
end

@testset "current-price indexation" begin
    perm = (s, t) -> t >= 2 ? 0.9 : 1.0
    d = load_data(datadir("example_small"))
    wp(res, t) = (p = res.sectoral[res.sectoral.period .== t, :price];
                  sum(d.x0 .* p) / sum(d.x0))
    # :value re-weights its blocks on lagged prices, so wages settle a period later
    mm = build(d, ModelOptions(trade = :mrio, national_allocation = :quantity))
    mc = run_dynamics(mm, dynoff(n_periods = 4, phil = perm, indexation = :current))
    @test maximum(mc.agg.period) == 4
    # anchored price level, government delivered, wages settled
    @test wp(mc, 4) ≈ wp(mc, 3) rtol = 1e-6
    @test all(isapprox.(mc.agg.government, 1.0; atol = 1e-4))
    for r in d.regions
        w = mc.regional[mc.regional.region .== r, :wage]
        @test w[4] ≈ w[3] rtol = 1e-6
    end
    reset_model!(mm)
    mr = run_dynamics(mm, dynoff(n_periods = 4, phil = perm, indexation = :current,
                                 current_rtol = 1e-4))
    @test all(isapprox.(mr.agg.government, 1.0; atol = 5e-4))
    @test maximum(abs.(mr.agg.gdp .- mc.agg.gdp)) < 1e-4
    @test_throws Refusal run_dynamics(mm, dynoff(indexation = :current,
                                                        current_rtol = 0.0))
    @test_throws Refusal run_dynamics(mm, dynoff(indexation = :flat))
    reset_model!(mm)
    ml = run_dynamics(mm, dynoff(n_periods = 3, phil = perm))
    @test wp(ml, 3) / wp(ml, 2) > 1.005     # the :lagged price level walks
    # relative pegs survive dynamics on the closed table and deliver the rules
    rr = run_dynamics(build(d, ModelOptions(trade = :mrio, external = fixed_real_exchange())),
                      dynoff(n_periods = 3, phil = perm, indexation = :current))
    @test maximum(rr.agg.period) == 3
    @test all(isapprox.(rr.agg.government, 1.0; atol = 5e-4))
    pr = run_dynamics(build(d, ModelOptions(trade = :mrio, public_agents = :regional)),
                      dynoff(n_periods = 4, phil = perm, indexation = :current,
                             current_rtol = 1e-5))
    @test maximum(pr.agg.period) == 4
    @test all(isapprox.(pr.agg.government, 1.0; atol = 1e-4))
    @test wp(pr, 4) ≈ wp(pr, 3) rtol = 1e-4
    # with an external anchor both indexations share a steady state
    dt = load_data(datadir("small_one_region"))
    mmt = build(dt, ModelOptions())
    tc = run_dynamics(mmt, dynoff(n_periods = 8, phil = perm, indexation = :current))
    reset_model!(mmt)
    tl = run_dynamics(mmt, dynoff(n_periods = 8, phil = perm))
    for c in (:gdp, :consumption, :wage)
        @test tc.regional[tc.regional.period .== 8, c][1] ≈
              tl.regional[tl.regional.period .== 8, c][1] rtol = 1e-3
    end
    @test tc.agg.government[8] ≈ 1.0 atol = 1e-6
    # the coupon in the rule deflates at the period's own price, not the lagged one
    D0 = 2 * dt.bhi_r[1]
    # unsteered
    dyc = dynoff(n_periods = 2, indexation = :current, current_rtol = 1e-10,
                 debt0 = D0, debt_interest = 0.05, debt_feedback = :none, phil = perm)
    mrt = build(dt, ruleopts())
    rc = run_dynamics(mrt, dyc)
    r1 = dt.regions[1]
    p2 = consumer_price(mrt, r1)
    @test abs(p2 - 1) > 1e-3
    @test rc.status.budget_resid[2] < 1e-8
    rule(x) = first(muellbauer(dt, dyc, r1, 2, sum(dt.cons0[:, 1]), dt.bhi_r[1]; interest = x))
    cobs = value(mrt.m[:CBUD][r1]) / (gross_up(dt)[1] * p2)
    @test cobs ≈ rule(0.05 * D0 / p2) rtol = 1e-8
    @test abs(cobs / rule(0.05 * D0) - 1) > 1e-5
    # in the signal, likewise
    mrs = build(dt, ruleopts())
    run_dynamics(mrs, _with(dyc; interest_entry = :signal))
    ps = consumer_price(mrs, r1)
    sig(x) = first(muellbauer(dt, dyc, r1, 2, sum(dt.cons0[:, 1]), dt.bhi_r[1]; extra_spill = x))
    csig = value(mrs.m[:CBUD][r1]) / (gross_up(dt)[1] * ps)
    @test csig ≈ sig(0.05 * D0 / ps) rtol = 1e-8
    @test abs(csig / sig(0.05 * D0) - 1) > 1e-5
end

@testset "the current-price residual stays at base value under a nominal wage curve" begin
    d = load_data(datadir("example_small"))
    nb = national_budgets(d)
    rtol = DynOptions().current_rtol
    # the wage curve alone pins no level once unemployment sits at its floor, so the residual holds
    for ph in (0.9, 0.95, 0.98)
        mm = build(d, ModelOptions(trade = :mrio, labour = nominal_wage_curve()))
        dy = DynOptions(n_periods = 3, indexation = :current, phil = (s, t) -> t >= 2 ? ph : 1.0)
        r = run_dynamics(mm, dy)
        @test nrow(r.agg) == 3
        @test all(r.status.budget_resid[2:end] .< rtol)
        @test value(mm.m[:IBUD]) ≈ _invbase(dy, false, nb.i, nb.di, 1.0) rtol = 1e-12
    end
end

@testset "elasticities are live resettable parameters" begin
    d = load_data(datadir("small_one_region"))
    shock = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    mm = build(d, ModelOptions())
    draw(sym, v) = (reset_model!(mm); set_value!(mm.m[sym], v); run_dynamics(mm, shock))
    lo = draw(:ESUB_X, 1.5).agg.exports[2]
    hi = draw(:ESUB_X, 6.0).agg.exports[2]
    @test abs(hi - lo) > 1e3   # trade elasticity moves exports under a shock
    base1 = draw(:ESUB_X, 2.0).agg.exports[2]
    base2 = draw(:ESUB_X, 2.0).agg.exports[2]
    @test base1 ≈ base2               # reset-only sampling is repeatable
end

@testset "reset_model! reproduces a fresh build" begin
    d = load_data(datadir("small_one_region"))
    dyn = cons_shock(d)
    reused = build(d, ruleopts())
    run_dynamics(reused, dynoff(n_periods = 4))     # baseline first
    reset_model!(reused)
    rr = run_dynamics(reused, dyn)
    fr = run_dynamics(build(d, ruleopts()), dyn)
    @test rr.agg.gdp ≈ fr.agg.gdp
    @test rr.regional.consumption ≈ fr.regional.consumption
    @test rr.sectoral.output ≈ fr.sectoral.output
end

@testset "reset_model! reproduces a fresh build (les)" begin
    d = les_data(datadir("example_small"))
    dyn = cons_shock(d)
    reused = build(d, ruleopts(les = true))
    run_dynamics(reused, dynoff(n_periods = 4))
    reset_model!(reused)
    rr = run_dynamics(reused, dyn)
    fr = run_dynamics(build(d, ruleopts(les = true)), dyn)
    @test rr.agg.gdp ≈ fr.agg.gdp
    @test rr.regional.consumption ≈ fr.regional.consumption
end

@testset "warmstart matches cold solve" begin
    d = load_data(datadir("example_small"))
    mk(w) = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
        closure = Dict(d.regions[1] => :scarred), warmstart = w)
    cold = run_dynamics(build(d, ruleopts()), mk(false))
    warm = run_dynamics(build(d, ruleopts()), mk(true))
    @test cold.agg.gdp ≈ warm.agg.gdp
    @test cold.sectoral.output ≈ warm.sectoral.output
end

@testset "reset_model! restores the closure after set_labour!" begin
    d = load_data(datadir("example_small"))
    shock = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    mm = build(d, ModelOptions())
    base = run_dynamics(mm, shock).agg.gdp
    set_labour!(mm, phillips_real())      # divergent alpha/gamma
    reset_model!(mm)
    @test mm.opts.labour.alpha == mm.base_labour.alpha
    @test run_dynamics(mm, shock).agg.gdp ≈ base
end

@testset "the anchor scale holds the level where the closure pins no index" begin
    dp = load_data(datadir("example_small"))
    mm = build(dp, ModelOptions(trade = :mrio))
    @test run_dynamics(mm, DynOptions(n_periods = 2)).agg.gdp ≈ [1.0, 1.0]
    # a continued run with the scale idle folds the rule the last one split back into the deficit
    ma = build(dp, ModelOptions(trade = :mrio, deficit_closure = :anticipated))
    @test run_dynamics(ma, DynOptions(n_periods = 2)).agg.gdp ≈ [1.0, 1.0]
    @test run_dynamics(ma, DynOptions(n_periods = 2, anchor = :off)).agg.gdp ≈ [1.0, 1.0]
    @test_throws r"anchor = :strict" run_dynamics(mm, DynOptions(n_periods = 2,
                                                                 anchor = :strict))
    # a closed table's levers peg relative indices only, so the scale holds the level
    reg = build(dp, ModelOptions(trade = :mrio,
                                 external = fixed_foreign_savings(scope = :regional)))
    @test run_dynamics(reg, DynOptions(n_periods = 2)).agg.gdp ≈ [1.0, 1.0]
    # a dead account prices no index, so its levers peg relative indices and the scale holds
    dead = ModelOptions(external = fixed_foreign_savings(scope = :regional))
    @test !index_pinned(dp, dead)
    @test haskey(MPSGE.object_dict(build(dp, dead).m), :ANC)
    wc = vec(sum(dp.cons0, dims = 2)) ./ sum(dp.cons0)
    widx(res, t) = sum(wc .* res.sectoral[res.sectoral.period .== t, :price])
    dshk(o, ix) = run_dynamics(build(dp, o), DynOptions(n_periods = 3, indexation = ix,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0))
    rl = dshk(dead, :lagged)
    @test maximum(rl.agg.period) == 3
    @test all(isapprox(widx(rl, t), 1.0; atol = 1e-8) for t in 1:3)
    # under own-period prices the residual budget sets the level, as on the closed table
    rc = dshk(dead, :current)
    @test maximum(rc.agg.period) == 3
    rx = dshk(ModelOptions(trade = :mrio, external = fixed_foreign_savings(scope = :regional)),
              :current)
    @test rc.sectoral.price ≈ rx.sectoral.price rtol = 1e-8
    # without the scale the guard refuses the closed table, a dead account and a closed lever
    for o in (ModelOptions(trade = :mrio, price_anchor = :none),
              ModelOptions(price_anchor = :none),
              ModelOptions(trade = :mrio, price_anchor = :none,
                           external = fixed_foreign_savings(scope = :regional)))
        m0 = build(dp, o)
        @test_throws r"price_anchor = :index" run_dynamics(m0, DynOptions(n_periods = 2))
        @test run_dynamics(m0, DynOptions(n_periods = 1)).agg.gdp ≈ [1.0]
    end
    @test_throws Refusal run_dynamics(mm, DynOptions(n_periods = 2,
        anchor = :nope))
    @test_throws Refusal build(dp, ModelOptions(price_anchor = :nope))
    # the rest-of-world agent of a dead account buys nothing, so its lever pegs nothing
    @test_throws r"buys nothing" build(dp, ModelOptions(external = fixed_real_exchange()))
    @test_throws r"buys nothing" build(dp, ModelOptions(investment = :saving))
    # a pinned nominal wage fixes the level, so the built scale stays idle
    mw = build(dp, ModelOptions(trade = :mrio, labour = fixed_nominal_wage()))
    rw = run_dynamics(mw, DynOptions(n_periods = 3, phil = (s, t) -> t >= 2 ? 0.9 : 1.0))
    @test maximum(rw.agg.period) == 3 && value(mw.m[:ANCW]) == 0.0
end

@testset "the anchor scale pins the world index through a transitory shock ($tag)" for
        (tag, o) in (("propensity", ModelOptions(public_agents = :regional)),
                     ("rule", ruleopts(public_agents = :regional)))
    de = load_data(datadir("example_big"))
    w = vec(sum(de.cons0, dims = 2)) ./ sum(de.cons0)
    widx(res, t) = sum(w .* res.sectoral[res.sectoral.period .== t, :price])
    shk(; kw...) = DynOptions(; n_periods = 8,
        delta = (r, t) -> (r == "RegionB" && 2 <= t <= 4) ? 0.15 : 0.0, kw...)
    mm = build(de, o)
    ra = run_dynamics(mm, shk())
    @test maximum(ra.agg.period) == 8
    @test all(isapprox(widx(ra, t), 1.0; atol = 1e-8) for t in 1:8)
    reset_model!(mm)
    ro = run_dynamics(mm, shk(anchor = :off))
    @test maximum(abs(widx(ro, t) - 1) for t in 1:8) > 1e-3
end

@testset "the anchor scale pins the regional indices under a closed fixed rate" begin
    dp = load_data(datadir("example_small"))
    mm = build(dp, ModelOptions(trade = :mrio, external = fixed_real_exchange()))
    res = run_dynamics(mm, DynOptions(n_periods = 4, phil = (s, t) -> t >= 2 ? 0.9 : 1.0))
    @test maximum(res.agg.period) == 4
    @test all(isapprox.(res.regional.cpi, 1.0; atol = 1e-8))
end

@testset "aggregate frame sums the regional flows" begin
    dp = load_data(datadir("example_small"))
    R = length(dp.regions)
    mm = build(dp, ModelOptions(trade = :mrio, public_agents = :regional))
    res = run_dynamics(mm, dynoff(n_periods = 2,
        epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.1 : 0.0))
    for t in 1:2
        ix = (t - 1) * R .+ (1:R)
        @test res.agg.consumption[t] ≈ sum(res.regional.consumption[ix]) rtol = 1e-8
        @test res.agg.exports[t] ≈ sum(res.regional.exports[ix]) rtol = 1e-8
        @test res.agg.exports[t] > 0
    end
end

@testset "welfare reporting" begin
    dp = load_data(datadir("example_small"))
    R = length(dp.regions)
    de = findfirst(==("RegionA"), dp.regions)
    philde = (s, t) -> (startswith(s, "RegionA") && t >= 2) ? 0.9 : 1.0
    mm = build(dp, ModelOptions(trade = :mrio))
    base = run_dynamics(mm, dynoff(n_periods = 2))
    @test "ev" in names(base.agg) && "ev" in names(base.regional)
    @test "ev" ∉ names(base.sectoral)
    for t in 1:2, ri in 1:R
        @test abs(base.regional.ev[(t - 1) * R + ri]) < 1e-6 * dp.c0_r[ri]
    end
    reset_model!(mm)
    sh = run_dynamics(mm, dynoff(n_periods = 3, phil = philde))
    evr = sh.regional.ev[2R + 1:3R]
    @test evr[de] < 0
    @test evr[de] > -0.3 * dp.c0_r[de]
    @test argmin(evr ./ dp.c0_r) == de     # the shocked region loses most
    @test sh.agg.ev[3] ≈ sum(evr) rtol = 1e-8
    # homothetic CES: EV reduces to the change in real consumption
    @test evr[de] ≈ sh.regional.consumption[2R + de] -
                    sh.regional.consumption[de] rtol = 1e-6

    dl = les_data(datadir("example_small"))
    ml = build(dl, ModelOptions(trade = :mrio, les = true))
    bl = run_dynamics(ml, dynoff(n_periods = 2))
    for t in 1:2, ri in 1:R
        @test abs(bl.regional.ev[(t - 1) * R + ri]) < 1e-6 * dl.c0_r[ri]
    end
    reset_model!(ml)
    sl = run_dynamics(ml, dynoff(n_periods = 3, phil = philde))
    @test sl.regional.ev[2R + de] < 0
    @test sl.regional.ev[2R + de] > -0.3 * dl.c0_r[de]

    # a pure income transfer moves EV one-for-one; the Muellbauer rule consumes only part of it
    dt = les_data(datadir("example_small"))
    mt = build(dt, ruleopts(les = true))
    ra(res) = res.regional[res.regional.region .== dt.regions[1], :]
    bt = ra(run_dynamics(mt, dynoff(n_periods = 3)))
    reset_model!(mt)
    X = 0.05 * dt.bhi_r[1]
    st = ra(run_dynamics(mt, dynoff(n_periods = 3,
        income_spillover = (r, t) -> r == dt.regions[1] && t >= 2 ? X : 0.0)))
    dev = st.ev[3] - bt.ev[3]
    dcon = st.consumption[3] - bt.consumption[3]
    @test abs(st.cpi[3] - 1) < 0.01
    @test 0 < dev < X
    @test dev ≈ dcon rtol = 1e-3
end

@testset "intermediate productivity, spillover, residual, depreciation, capital pool" begin
    dt = load_data(datadir("example_small"))
    m2 = build(dt, ModelOptions())
    b2 = run_dynamics(m2, dynoff(n_periods = 3))
    reset_model!(m2)
    p2 = run_dynamics(m2, dynoff(n_periods = 3, phim = (s, t) -> t >= 2 ? 1.05 : 1.0))
    @test p2.agg.gdp[3] > b2.agg.gdp[3] + 1e-4
    reset_model!(m2)
    s4 = run_dynamics(m2, dynoff(n_periods = 3,
        income_spillover = (r, t) -> t >= 2 ? 0.05 * dt.bhi_r[1] : 0.0))
    @test s4.agg.consumption[3] > b2.agg.consumption[3]

    dp = load_data(datadir("example_small"))
    n, R = length(dp.sectors), length(dp.regions)
    eps5 = (r, t) -> (r == "RegionA" && t == 2) ? 0.05 : 0.0
    # the consumption budget is the residual under the rule alone
    for (cr, o) in ((:consumption, ruleopts(trade = :mrio, public_agents = :regional)),
                    (:government, ModelOptions(trade = :mrio, public_agents = :regional,
                                               deficit_closure = :anticipated)))
        m3 = build(dp, o)
        ri_ = run_dynamics(m3, dynoff(n_periods = 2, indexation = :current, epsilon = eps5))
        reset_model!(m3)
        rc = run_dynamics(m3, dynoff(n_periods = 2, indexation = :current,
            current_residual = cr, epsilon = eps5))
        @test all(isapprox.(rc.sectoral.output[1:n], 1.0; atol = 1e-6))
        @test rc.agg.gdp[2] != ri_.agg.gdp[2]
    end
    @test_throws Refusal run_dynamics(build(dp, ModelOptions(trade = :mrio,
        public_agents = :regional)), dynoff(n_periods = 2, current_residual = :nope))

    de = load_data(datadir("example_big"))
    m5 = build(de, ModelOptions(trade = :mrio))
    r5 = run_dynamics(m5, dynoff(n_periods = 3, capital_accum = true,
        depreciation = :data, epsilon = (r, t) -> t == 2 ? 0.05 : 0.0))
    @test all(isapprox.(r5.sectoral.output[1:length(de.sectors)], 1.0; atol = 1e-6))
    @test_throws Refusal run_dynamics(build(load_data(datadir("small_one_region")), ModelOptions()),
        dynoff(n_periods = 2, capital_accum = true, depreciation = :data))

    m6 = build(dp, ModelOptions(trade = :mrio, capital_market = :national))
    b6 = run_dynamics(m6, dynoff(n_periods = 2, epsilon = eps5))
    @test all(isapprox.(b6.sectoral.output[1:n], 1.0; atol = 1e-6))
    rents = b6.regional.rental[R + 1:2R]
    @test all(rents .≈ rents[1])            # one pooled market, one rental
    m6r = build(dp, ModelOptions(trade = :mrio))
    b6r = run_dynamics(m6r, dynoff(n_periods = 2, epsilon = eps5))
    @test !all(b6r.regional.rental[R + 1:2R] .≈ b6r.regional.rental[R + 1])
    @test !_same_opts(ModelOptions(), ModelOptions(capital_market = :national))
    @test_throws Refusal build(dp, ModelOptions(capital_market = :nope))
end

@testset "sector labour paths, runtime caps, wealth, world prices, cell productivity" begin
    dt = load_data(datadir("small_one_region"))
    n = length(dt.sectors)
    s1 = dt.sectors[1]
    m1 = build(dt, ModelOptions(labour_mobility = :cet))
    r1 = run_dynamics(m1, dynoff(n_periods = 2,
        lref_sector = (s, t) -> (s == s1 && t == 2) ? 0.8 : 1.0))
    @test r1.sectoral.output[n + 1] < 0.999
    # the transform is level-preserving: a uniform scale is a no-op
    reset_model!(m1)
    ru = run_dynamics(m1, dynoff(n_periods = 2, lref_sector = (s, t) -> 0.9))
    @test all(isapprox.(ru.sectoral.output, 1.0; atol = 1e-6))
    @test_throws Refusal run_dynamics(build(dt, ModelOptions()),
        dynoff(n_periods = 2, lref_sector = (s, t) -> 0.9))

    m2 = build(dt, ModelOptions(cap_sectors = :all))
    s2 = dt.sectors[5]
    r2 = run_dynamics(m2, dynoff(n_periods = 2,
        caps = (s, t) -> (s == s2 && t == 2) ? 0.9 : Inf))
    @test r2.sectoral.output[n + 5] <= 0.9 + 1e-6
    @test_throws Refusal build(dt, ModelOptions(cap_sectors = :nope))

    m3 = build(dt, ruleopts())
    xi5 = (r, t) -> t >= 2 ? 1.05 : 1.0
    b3 = run_dynamics(m3, dynoff(n_periods = 4, xi = xi5))
    reset_model!(m3)
    w3 = run_dynamics(m3, dynoff(n_periods = 4, xi = xi5, wealth_mpc = 0.5))
    @test w3.agg.consumption[4] != b3.agg.consumption[4]

    reset_model!(m3)
    r4 = run_dynamics(m3, dynoff(n_periods = 2,
        pwm = (s, t) -> (s == s1 && t == 2) ? 1.2 : 1.0))
    @test r4.sectoral.output[n + 1] < 0.9999   # dearer imported inputs
    @test r4.sectoral.price[n + 1] > 1.0001
    reset_model!(m3)
    x4 = run_dynamics(m3, dynoff(n_periods = 2,
                                 export_demand = (r, t) -> t == 2 ? 1.1 : 1.0))
    @test x4.agg.exports[2] > 1.04 * x4.agg.exports[1]
    dp = load_data(datadir("example_small"))
    mp = build(dp, ModelOptions(trade = :mrio))
    @test_throws Refusal run_dynamics(mp, dynoff(n_periods = 2,
        pwm = (s, t) -> 1.1))
    @test_throws Refusal run_dynamics(mp, dynoff(n_periods = 2,
        export_demand = (r, t) -> 1.1))

    m5 = build(dt, ModelOptions(cell_productivity = true))
    (i5, j5) = first(m5.phic)[1]
    r5 = run_dynamics(m5, dynoff(n_periods = 2,
        phic = (i, s, t) -> (i == dt.sectors[i5] && s == dt.sectors[j5] && t == 2) ?
                            1.2 : 1.0))
    @test all(isapprox.(r5.sectoral.output[1:n], 1.0; atol = 1e-6))
    @test maximum(abs.(r5.sectoral.output[n + 1:2n] .- 1)) > 1e-6
    @test_throws Refusal run_dynamics(build(dt, ModelOptions()),
        dynoff(n_periods = 2, phic = (i, s, t) -> 1.1))
end

@testset "per-region gdp axes are live and selectable" begin
    d = load_data(datadir("example_small"))
    shk = dynoff(n_periods = 2, epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.2 : 0.0)
    dy(; kw...) = dynoff(n_periods = 2,
        epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.2 : 0.0; kw...)
    reg = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    g(o) = (reset_model!(reg); run_dynamics(reg, o).regional.gdp)
    base = g(dy())
    @test !isapprox(base, g(dy(gdp_side = :expenditure)); rtol = 1e-6)
    @test !isapprox(base, g(dy(gdp_valuation = :factor_cost)); rtol = 1e-6)
    # the deflator reaches gdp on the income side only, since the production volume has none
    inc = g(dy(gdp_side = :income))
    @test !isapprox(inc, g(dy(gdp_side = :income, gdp_deflator = :cpi_index)); rtol = 1e-6)
    @test !isapprox(inc, g(dy(gdp_side = :income, gdp_deflator = :output_price)); rtol = 1e-6)
    @test !isapprox(base, g(dy(tax_attribution = :producing)); rtol = 1e-6)
    @test_throws Refusal run_dynamics(reg, dy(gdp_side = :nope))
    # :expenditure has no G_r/I_r/N_r to add up without regional public agents.
    @test_throws Refusal run_dynamics(
        build(d, ModelOptions(trade = :mrio)), dy(gdp_side = :expenditure))
end

@testset "destock attribution moves the trade legs, not world product" begin
    d = load_data(datadir("example_small"))
    R, rof = length(d.regions), d.region_of
    # each region's cross-origin releases, less what others release of its own goods
    wedge = zeros(R)
    for i in eachindex(d.sectors), r in 1:R
        rof[i] == r && continue
        dv = -(min(d.gov_r[i, r], 0.0) + min(d.inv_r[i, r], 0.0) +
               min(d.invnt_r[i, r], 0.0))
        wedge[r] += dv; wedge[rof[i]] -= dv
    end
    @test maximum(abs.(wedge)) > 1.0            # the fixture exercises the fork
    reg = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    f(; kw...) = (reset_model!(reg);
                  run_dynamics(reg, dynoff(n_periods = 1; kw...)).regional)
    inc = f().gdp
    xa = f(gdp_side = :expenditure)
    xh = f(gdp_side = :expenditure, destock_attribution = :holder)
    # a regional agent's release is its own supply, so each region's spending is its product
    @test isapprox(xa.gdp, inc; rtol = 1e-12)
    @test xa.gdp == xh.gdp && xa.exports == xh.exports && xa.imports == xh.imports
    # :origin keeps the release out of the trade legs, which then miss it region by region
    xo = f(destock_attribution = :origin)
    @test isapprox((xo.exports .- xo.imports) .- (xa.exports .- xa.imports), -wedge;
                   rtol = 1e-4)
    @test isapprox(sum(xo.exports .- xo.imports), sum(xa.exports .- xa.imports); atol = 1e-6)
    @test_throws "set destock_attribution = :holder" f(gdp_side = :expenditure,
                                                         destock_attribution = :origin)
    # a national activity buys the netted row, so :holder falls back on the signed split
    nat = build(d, ModelOptions(trade = :mrio))
    gn(att) = (reset_model!(nat);
               run_dynamics(nat,
                   dynoff(n_periods = 1, destock_attribution = att)).regional.exports)
    @test isapprox(gn(:holder), gn(:auto); rtol = 1e-9)
    @test !isapprox(gn(:origin), gn(:auto); rtol = 1e-6)
    @test_throws Refusal run_dynamics(reg,
        dynoff(n_periods = 1, destock_attribution = :nope))
end

@testset "the regional signal survives what the world average hides" begin
    d = load_data(datadir("example_small"))
    shk = dynoff(n_periods = 2, phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    res = run_dynamics(build(d, ModelOptions(trade = :mrio,
        public_agents = :regional)), shk)
    de = res.regional[res.regional.region .== "RegionA", :gdp]
    world = res.agg.gdp
    @test abs(de[2] / de[1] - 1) > 5 * abs(world[2] / world[1] - 1)
end

@testset "the household closure is validated" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ruleopts())
    @test_throws Refusal run_dynamics(mm,
        dynoff(n_periods = 1, closure = Dict(d.regions[1] => :nonsense)))
    @test_throws Refusal run_dynamics(mm,
        dynoff(n_periods = 1, closure = Dict("Nowhere" => :scarred)))
    for ps in (["Nowhere" => :scarred, "Atlantis" => :scarred],
               ["Atlantis" => :scarred, "Nowhere" => :scarred])
        @test_throws(Refusal("closure names region Atlantis, absent from this dataset"),
                     run_dynamics(mm, dynoff(n_periods = 1, closure = Dict(ps))))
    end
    for c in (:return_to_base, :scarred, :frozen), form in (c, Dict(d.regions[1] => c))
        r = run_dynamics(mm, dynoff(n_periods = 1, closure = form))
        @test all(isapprox.(r.agg.gdp, 1.0; atol = 1e-7))
    end
end

@testset "the per-region transition scalars are inert when uniform" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    e = (r, t) -> t >= 2 ? 0.05 : 0.0
    cl = :scarred
    go(; kw...) = (reset_model!(mm);
                   run_dynamics(mm, dynoff(n_periods = 3, epsilon = e; kw...)))
    base = go(wealth_mpc = 0.0, gov_income_elasticity = 0.0)
    unif = go(wealth_mpc = zeros(3), gov_income_elasticity = zeros(3))
    @test base.agg.gdp == unif.agg.gdp          # a uniform vector is the scalar exactly
    @test base.regional.consumption == unif.regional.consumption
    cons(res, ri) = res.regional[res.regional.region .== d.regions[ri], :consumption]
    hw = go(wealth_mpc = [0.0, 0.0, 0.2], gov_income_elasticity = 0.0)
    @test cons(hw, 3)[2] == cons(base, 3)[2]    # excess saving accrues after the shock
    @test !isapprox(cons(hw, 3)[3], cons(base, 3)[3]; rtol = 1e-6)
    hg = go(wealth_mpc = 0.0, gov_income_elasticity = [0.0, 0.0, 0.5])
    @test !isapprox(hg.regional.government, base.regional.government; rtol = 1e-6)
    # the rule's own scalars, on the rule
    mr = build(d, ruleopts(trade = :mrio, public_agents = :regional))
    gr(; kw...) = (reset_model!(mr);
                   run_dynamics(mr, dynoff(n_periods = 3, epsilon = e, closure = cl; kw...)))
    rb = gr(rho1 = 0.6, wealth_mpc = 0.0, gov_income_elasticity = 0.0)
    @test rb.agg.gdp == gr(rho1 = fill(0.6, 3), wealth_mpc = zeros(3),
                           gov_income_elasticity = zeros(3)).agg.gdp
    # entry 3 has to reach region 3, which a broadcast of entry 1 would leave at base
    bfl = gr(consumption_clip = :floor_only, rho1 = 0.6, wealth_mpc = 0.0,
             gov_income_elasticity = 0.0)
    hr = gr(consumption_clip = :floor_only, rho1 = [0.6, 0.6, 0.9], wealth_mpc = 0.0,
            gov_income_elasticity = 0.0)
    @test !isapprox(cons(hr, 3)[3], cons(bfl, 3)[3]; rtol = 1e-6)
    # the expectations weight, read where the clip does not bind
    fl(; kw...) = gr(consumption_clip = :floor_only, rho1 = 0.6, wealth_mpc = 0.0,
                     gov_income_elasticity = 0.0; kw...)
    @test fl(consumption_expect_weight = fill(0.5, 3)).agg.gdp == bfl.agg.gdp
    @test !isapprox(cons(fl(consumption_expect_weight = [0.5, 0.5, 0.9]), 3)[3],
                    cons(bfl, 3)[3]; rtol = 1e-6)
    hx = fl(xi = (r, t) -> (r == d.regions[3] && t >= 2) ? 1.05 : 1.0)
    @test !isapprox(cons(hx, 3)[3], cons(bfl, 3)[3]; rtol = 1e-6)
    @test_throws Refusal gr(rho1 = [0.6, 0.6])
    # the habit weight and the constrained share are each a weight in [0, 1]
    @test_throws "rho1 = 1.5 weighs last period's consumption against this period's signals, \
        which take 1 - rho1; give each in [0, 1]" gr(rho1 = 1.5)
    @test_throws "rho1 = [0.6, 0.6, -0.1] weighs" gr(rho1 = [0.6, 0.6, -0.1])
    @test_throws "constrained_share = 1.2 is the share of households that consume their \
        resources; give each in [0, 1]" gr(consumption_clip = :share, constrained_share = 1.2)
    @test_throws "constrained_share = [0.5, NaN, 0.5] is" gr(consumption_clip = :share,
                                                            constrained_share = [0.5, NaN, 0.5])
    # the return sensitivity enters a national pool as the investment-weighted mean
    rt(v) = go(wealth_mpc = 0.0, gov_income_elasticity = 0.0,
               investment_closure = :returns, inv_return_elast = v)
    @test rt(fill(1.0, 3)).agg.gdp == rt(1.0).agg.gdp
    @test !isapprox(rt([1.0, 1.0, 3.0]).agg.investment[3], rt(1.0).agg.investment[3];
                    rtol = 1e-8)
    # a foreign rate per region is refused on the closed table, whose stocks sum to zero
    @test go(nfa_interest = fill(0.02, 3), nfa0 = [1.0, -1.0, 0.0]).agg.gdp ==
          go(nfa_interest = 0.02, nfa0 = [1.0, -1.0, 0.0]).agg.gdp
    @test_throws Refusal go(nfa_interest = [0.0, 0.0, 0.05])
    # the foreign return is on the lagged stock and is not deflated under the trade basis
    rg2 = go(nfa_interest = 0.02, nfa0 = [1.0, -1.0, 0.0], report_detail = :extended).regional
    t2 = rg2[rg2.period .== 2, :]
    @test isapprox(t2.gni .- t2.gdp, 0.02 .* [1.0, -1.0, 0.0]; atol = 1e-9)
    # the pool parameters index the pool; which pools save at base is the rule's
    mk = build(d, ruleopts(trade = :mrio, public_agents = :regional,
                           investment_pool = :regional))
    kd(; kw...) = dynoff(n_periods = 3, epsilon = e, closure = cl,
                         investment_closure = :keynesian; kw...)
    gk(; kw...) = (reset_model!(mk); run_dynamics(mk, kd(; kw...)))
    # the rule's loop through RegionB's pool grows, refused unless asked to run with its warning
    dead = r"^no positive benchmark saving in .+, left out of the keynesian pool"
    @test_throws POOL_ROOT_REFUSAL gk()
    # a marked shock moving investment fourfold in the periods read: roots 2.271 to 2.330
    mark(k; kw...) = as_baseline(kd(; epsilon = (r, t) -> t >= 2 ? k : 0.0,
                                    investment_adj_speed = 0.5, kw...))
    ks = (0.0, 0.001, 0.0025, 0.005, 0.01)
    ms = test_warns(() -> [_pool_root(mk, mark(k)) for k in ks]; allow = (dead,))
    @test issorted([m.root for m in ms]) && all(m -> abs(m.root - ms[1].root) < 0.1, ms)
    @test all(m -> m.n >= 5 && m.err < 0.05, ms)
    # each within its error of a displaced investment scale's growth, measured under 0.004
    g = test_warns(() -> [pool_growth(mk, mark(k), m.n) for (k, m) in zip(ks, ms)]; allow = (dead,))
    @test all(abs.([m.root for m in ms] .- g) .<= [m.err for m in ms])
    # a shock that floors the investment target within four periods leaves the root unread
    test_warns(() -> (@test_throws POOL_ROOT_UNREAD_REFUSAL run_dynamics(deepcopy(mk),
                                                                        mark(-0.0025)));
               allow = (dead,))
    test_warns(() -> _pool_check(mk, mark(-0.0025; unstable_pool = :warn)),
               POOL_ROOT_UNREAD_WARN; allow = (dead,))
    # a fall clips RegionB's consumption at capacity, a regime whose slope the paths move: unread
    kn = (-0.0005, -0.001, -0.0015)
    mn = test_warns(() -> [_pool_root(mk, mark(k)) for k in kn]; allow = (dead,))
    @test all(m -> isnan(m.root) && m.from in (3, 4) &&
                   m.limits == ["the upper clip:consumption[RegionB]"], mn)
    @test mn[1].drift && mn[1].paths && mn[1].err > 0.05 * mn[1].reading
    gn = test_warns(() -> [pool_growth(mk, mark(k), m.n; from = m.from)
                           for (k, m) in zip(kn, mn)]; allow = (dead,))
    @test maximum(gn) - minimum(gn) > 0.05 * maximum(gn) && maximum(gn) < 0.85 * ms[1].root
    clip = " read from period (3|4) under the upper clip:consumption\\[RegionB\\]"
    test_warns(() -> _pool_check(mk, mark(-0.0005; unstable_pool = :warn)),
               Regex(replace(POOL_ROOT_UNREAD, r"a pool's investment.+$" => "") * "its reading \
                   on \\d+ periods" * clip * " at a probe of [\\d.e-]+ of the pool's saving is \
                   [\\d.]+ within [\\d.]+, past a twentieth of it: the paths move the loop's \
                   slope as they go; unstable_pool = :warn runs it unchecked\$"); allow = (dead,))
    test_warns(() -> _pool_check(mk, mark(-0.001; unstable_pool = :warn)),
               Regex(replace(POOL_ROOT_UNREAD, "( read from period \\d+ under .+)?" => clip) *
                     "unstable_pool = :warn runs it unchecked\$"); allow = (dead,))
    gw(; kw...) = test_warns(() -> gk(; unstable_pool = :warn, kw...), POOL_ROOT_WARN;
                             allow = (dead,))
    inv(res, ri) = res.regional[res.regional.region .== d.regions[ri], :investment]
    k0 = gw(investment_adj_speed = 0.5, investment_savings_ema = 0.5,
            investment_scale_growth_cap = 0.1)
    @test gw(investment_adj_speed = fill(0.5, 3), investment_savings_ema = fill(0.5, 3),
             investment_scale_growth_cap = fill(0.1, 3)).regional.investment ==
          k0.regional.investment
    # only RegionB's pool saves at base here, so entry 2 moves RegionB and entry 1 leaves it alone
    fr = findfirst(==("RegionB"), d.regions)
    @test !isapprox(inv(gw(investment_adj_speed = [0.5, 0.1, 0.5]), fr)[3],
                    inv(gw(investment_adj_speed = 0.5), fr)[3]; rtol = 1e-6)
    @test isapprox(inv(gw(investment_adj_speed = [0.1, 0.5, 0.5]), fr)[3],
                   inv(gw(investment_adj_speed = 0.5), fr)[3]; rtol = 1e-8)
    @test_throws Refusal gk(investment_adj_speed = [0.5, 0.5])
    @test_throws r"per investment pool" go(investment_closure = :keynesian,
                                           investment_adj_speed = fill(0.5, 3))
    @test_throws r"lies in \(0, 1\]" _check_options(mm.opts, dynoff(investment_adj_speed = 0.0), d)
    # the public-demand elasticities per region, one government and one investor refusing
    mg(; deficit_closure = :real, kw...) = run_dynamics(
        build(d, ModelOptions(; trade = :mrio, public_agents = :regional, deficit_closure,
                              kw...)),
        dynoff(n_periods = 3, epsilon = e))
    g0 = mg(esub_g = 0.0, esub_i = 0.0)
    @test isapprox(mg(esub_g = zeros(3), esub_i = zeros(3)).regional.government,
                   g0.regional.government; rtol = 1e-10)
    col(res, c) = res.regional[res.regional.region .== d.regions[3], c][3]
    # :real delivers the benchmark volume whatever the nest, so the entry shows under :anticipated
    @test isapprox(col(mg(esub_g = [0.0, 0.0, 0.9]), :government), col(g0, :government);
                   rtol = 1e-9)
    ga = mg(deficit_closure = :anticipated, esub_g = 0.0, esub_i = 0.0)
    @test !isapprox(col(mg(deficit_closure = :anticipated, esub_g = [0.0, 0.0, 0.9]), :government),
                    col(ga, :government); rtol = 1e-9)
    # the investor reads its own, so it is the investment column that moves
    @test !isapprox(col(mg(esub_i = [0.0, 0.0, 0.9]), :investment), col(g0, :investment);
                    rtol = 1e-9)
    # one national block per activity only under :quantity
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, national_allocation = :quantity,
                                                      esub_g = [0.0, 0.0, 0.9]))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, national_allocation = :quantity,
                                                      esub_i = [0.0, 0.0, 0.9]))
    # a vector of the wrong length is refused, on the region axis and on the agent axis
    @test_throws Refusal go(wealth_mpc = [0.1, 0.1])
    @test_throws Refusal run_dynamics(mm,
        dynoff(n_periods = 2, capital_accum = true, depreciation = [0.05, 0.05]))
    mn = build(d, ModelOptions(trade = :mrio))
    @test_throws Refusal run_dynamics(mn, dynoff(n_periods = 2, debt0 = zeros(3)))
end

@testset "a pool loop that explodes with no limit met reads its root from the benchmark" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ruleopts(baseline_scale = true))
    dy = dynoff(n_periods = 4, closure = :scarred, investment_closure = :keynesian)
    dead = r"^no positive benchmark saving in .+, left out of the keynesian pool"
    # the copy from displaced starts crosses RegionB's consumption clip, which the base sits on
    m = test_warns(() -> _pool_root(mm, dy); allow = (dead,))
    @test m.from == 2 && isempty(m.limits) && m.n >= 5 && m.root > 10 && m.err < 0.01
    @test abs(m.root - test_warns(() -> pool_growth(mm, dy, m.n); allow = (dead,))) <= m.err
    # the copies that fail to solve past the reading log nothing into the run's log
    test_warns(() -> (@test_throws POOL_ROOT_REFUSAL _pool_check(mm, dy)); allow = (dead,))
end

@testset "the run reports its own solver status" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio))
    r = run_dynamics(mm, dynoff(n_periods = 3, indexation = :current,
                                epsilon = (rr, t) -> t >= 2 ? 0.05 : 0.0))
    @test :status in propertynames(r)
    @test r.status.period == r.agg.period            # one row per attempted period
    @test all(r.status.status .== "LOCALLY_SOLVED")
    @test all(r.status.solves .>= 1)
    # the current-price loop reports what it achieved, and against what
    @test all(isnan.(r.status.budget_resid[1:1]))    # period 1 runs no fixed point
    @test all(r.status.budget_resid[2:end] .< 1e-6)
    @test all(!isempty, r.status.budget_worst[2:end])
    @test all(r.status.budget_iters[2:end] .>= 1)
    # Aitken on the vector or per component, or plain steps; each still converges
    for acc in (:vector, :rows, :none)
        reset_model!(mm)
        ra = run_dynamics(mm, dynoff(n_periods = 3, indexation = :current, budget_accel = acc,
                                     epsilon = (rr, t) -> t >= 2 ? 0.05 : 0.0))
        @test all(ra.status.budget_resid[2:end] .< 1e-6)
    end
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 2, indexation = :current,
                                                        budget_accel = :nope))
    # Anderson by default: 7 solves a period against Aitken's 12, ending nearer the fixed point
    ya(acc, rt = DynOptions().current_rtol) = dynoff(n_periods = 4, indexation = :current,
        phil = (s, t) -> t >= 2 ? 0.9 : 1.0, budget_accel = acc, current_rtol = rt)
    mo = ModelOptions(trade = :mrio, public_agents = :regional)
    an, ai, tight = (run_dynamics(build(d, mo), y) for y in
                     (ya(:anderson), ya(:vector), ya(:anderson, 1e-13)))
    @test DynOptions().budget_accel === :anderson
    @test an.status.solves == [1, 7, 7, 7] && ai.status.solves == [1, 10, 12, 12]
    @test all(an.status.budget_resid[2:end] .< DynOptions().current_rtol)
    # from the tight run, relative to the column's largest: nfa 1.1e-9 against 6.4e-8
    off(r, c) = maximum(abs, r.regional[!, c] .- tight.regional[!, c]) /
                maximum(abs, tight.regional[!, c])
    @test off(an, :nfa) < 2e-9 < off(ai, :nfa) && off(an, :consumption) < off(ai, :consumption)
    # a truncated run leaves the failing period as the last row, not as silence
    reset_model!(mm)
    lagged = run_dynamics(mm, dynoff(n_periods = 2))
    @test nrow(lagged.status) == maximum(lagged.agg.period)
    @test all(isnan.(lagged.status.budget_resid))    # no fixed point under :lagged
end

@testset "a budget step on a near-collinear history stays bounded by the plain step" begin
    # the second difference is the first's to 1e-12: the old solve stepped 1e12 times the plain
    dx, df, fs = [1.0 2.0; 0.0 0.0; 1.0 0.0], [1.0 1.0; 0.0 1e-12; 0.0 0.0], [0.0, 1e-7, 1e-7]
    @test maximum(abs, fs .- (dx .+ df) * (qr(df, ColumnNorm()) \ fs)) > 1e11 * maximum(abs, fs)
    @test _anderson_step(dx, df, fs, 1e-8) ≈ fs rtol = 1e-12
    # well posed differences that ask for a step far past the plain one are scaled to the cap
    dx, df, fs = [1.0 0.0; 0.0 1.0; 0.0 0.0], [1e-6 0.0; 0.0 2e-6; 0.0 0.0], [1e-7, -1e-7, 1e-8]
    s = _anderson_step(dx, df, fs, 1e-8)
    @test maximum(abs, s) ≈ BUDGET_STEP_CAP * maximum(abs, fs) rtol = 1e-12
    @test _anderson_step(dx, df, fs, 1.0) === nothing
    @test 1 - 1 / BUDGET_STEP_CAP == 0.95
end

@testset "a mixed budget step whose solve fails is taken again as the plain step" begin
    d = load_data(datadir("example_small"))
    mo = ModelOptions(trade = :mrio, national_allocation = :quantity)
    dy = dynoff(n_periods = 3, phil = (s, t) -> t >= 2 ? 0.9 : 1.0, indexation = :current)
    ref = run_dynamics(build(d, mo), dy)
    mm = build(d, mo)
    jm = jump_model(mm.m)
    prev, calls = jm.optimize_hook, Ref(0)
    # the loop's second solve is its first mixed step; it ends in an error, unsolved
    jm.optimize_hook = function (m; kw...)
        any(f -> occursin("_current_budgets!", string(f.func)), stacktrace()) &&
            (calls[] += 1) == 2 || return prev(m; kw...)
        backend(m).ext[:solution] = PATHSolver.Solution(PATHSolver.MCP_Error,
            fill(NaN, num_variables(m)), PATHSolver.Information())
        m.is_model_dirty = false
        return
    end
    r = run_dynamics(mm, dy)
    @test calls[] > 2 && nrow(r.status) == 3 && all(r.status.status .== "LOCALLY_SOLVED")
    @test r.status.solves[2] == ref.status.solves[2] + 2
    @test all(r.status.budget_resid[2:end] .< dy.current_rtol)
    @test maximum(abs, r.regional.consumption ./ ref.regional.consumption .- 1) < 1e-9
end

@testset "the aggregate frame reports on its own axes and units" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    e = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3, epsilon = e; kw...)))
    leg = go()
    @test leg.agg.gdp[1] == 1.0                       # :legacy indexes gdp alone
    @test leg.agg.consumption[1] != 1.0
    # the regional basis honours gdp_side, which the expenditure aggregate cannot
    inc = go(agg_gdp_basis = :regional, gdp_side = :income, agg_units = :level)
    exp_ = go(agg_gdp_basis = :regional, gdp_side = :expenditure, agg_units = :level)
    @test !isapprox(inc.agg.gdp[2], exp_.agg.gdp[2]; rtol = 1e-6)
    @test isapprox(exp_.agg.gdp[1], sum(exp_.regional[exp_.regional.period .== 1, :gdp]);
                   rtol = 1e-9)
    # :level closes the expenditure identity the legacy mix cannot state
    lv = go(agg_units = :level, agg_gdp_basis = :regional, gdp_side = :expenditure)
    a = lv.agg
    @test isapprox(a.gdp, a.consumption .+ a.government .+ a.investment .+
                          a.inventories .+ a.exports .- a.imports; rtol = 1e-6)
    ix = go(agg_units = :index)
    @test all(isapprox.(ix.agg.consumption[1], 1.0; atol = 1e-12))
    @test ix.agg.ev == leg.agg.ev                     # a deviation is not indexed
    @test_throws Refusal go(agg_units = :nope)
end

@testset "the aggregate volumes sum to gdp on the spending side only, and say so" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    e = (r, t) -> (r == "RegionA" && t >= 2) ? 0.2 : 0.0
    gap(; kw...) = (reset_model!(mm);
                    a = run_dynamics(mm, dynoff(n_periods = 2, epsilon = e, agg_units = :level;
                                                kw...)).agg;
                    maximum(abs.(a.consumption .+ a.government .+ a.investment .+ a.inventories .+
                                 a.exports .- a.imports .- a.gdp) ./ a.gdp))
    note(; kw...) = readout_note(readout(:agg, :consumption), mm,
                                 dynoff(n_periods = 2, agg_units = :level; kw...))
    # the production side's fixed-base value added is not consumption over the consumer price
    @test gap() > 1e-7
    @test endswith(note(), "the parts do not sum to gdp, which sums the regions' production-side \
        product, while they deflate consumption by the consumer price; agg_gdp_basis = \
        :expenditure_market sums them")
    @test gap(gdp_index = :chained) > 1e-7
    @test occursin("which chain-links the world's production-side flows",
                   note(gdp_index = :chained))
    for kw in ((agg_gdp_basis = :expenditure_market,),
               (agg_gdp_basis = :regional, gdp_side = :expenditure))
        @test gap(; kw...) <= 1e-12
        @test endswith(note(; kw...), "consumption, government, investment, inventories and \
            exports less imports sum to gdp")
    end
end

@testset "report_detail = :extended reports what the loop discards" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    std = run_dynamics(mm, dynoff(n_periods = 2))
    @test !(:tax_revenue in propertynames(std.regional))   # no column of NaNs
    reset_model!(mm)
    x = run_dynamics(mm, dynoff(n_periods = 2, report_detail = :extended))
    for c in (:tax_revenue, :deficit, :capital)
        @test c in propertynames(x.regional)
        @test all(isfinite, x.regional[!, c])
    end
    pb = public_budgets(d, mm.opts)
    t1 = x.regional[x.regional.period .== 1, :]
    @test isapprox(t1.tax_revenue, pb.g .- pb.gdef; rtol = 1e-6)
    @test all(t1.capital .== 1.0)                     # the stock is an index on its base
end

@testset "the capital stock has a declared base" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 4,
        capital_accum = true, phik = (s, t) -> t >= 2 ? 1.1 : 1.0; kw...)))
    # the default sets K0 = I0/delta, so the loading is delta and nothing moves
    @test go().agg.gdp == go(capital_base = :investment_ratio).agg.gdp
    # the perpetual-inventory stock is smaller, so a given investment loads more
    @test maximum(abs.(go().agg.gdp .-
        go(capital_base = :cfc, capital_growth = :none).agg.gdp)) > 1e-3
    @test maximum(abs.(go().agg.gdp .-
        go(capital_base = :rental, capital_growth = :none).agg.gdp)) > 1e-3
    @test_throws Refusal go(capital_base = :nope)
    @test_throws Refusal go(capital_growth = :nope)
    # the recursion needs a rate below one and a positive stock
    @test_throws Refusal go(depreciation = 1.5)
    @test_throws Refusal go(capital_base = [1e5, 0.0, 1e5])
    # measured on the growth path its own flows imply, an unshocked stock stays put
    flat(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3,
        capital_accum = true, report_detail = :extended; kw...)))
    for b in (:cfc, :rental)
        rf = flat(capital_base = b)
        @test all(isapprox.(rf.regional.capital, 1.0; rtol = 1e-6))
        @test all(isapprox.(rf.agg.gdp, 1.0; atol = 1e-6))
    end
    # the loading is each region's own investment over its own stock, whoever invests
    mn = build(d, ModelOptions(trade = :mrio))
    cap2(m) = (reset_model!(m); x = run_dynamics(m, dynoff(n_periods = 2,
        capital_accum = true, capital_base = :cfc, capital_growth = :none,
        report_detail = :extended)).regional; x[x.period .== 2, :capital])
    pbi = public_budgets(d, mm.opts)
    kl = [(pbi.i[ri] - pbi.di[ri]) * DEPRECIATION_DEFAULT / sum(d.cfc0[sectors_in(d, ri)])
          for ri in eachindex(d.regions)]
    k2 = cap2(mm)
    @test isapprox(k2, 1 .- DEPRECIATION_DEFAULT .+ kl; rtol = 1e-6)
    @test isapprox(cap2(mn), k2; rtol = 1e-6)
    # no shipped cell is released: derive one, its purchase moved to government on the row
    @test all(iszero, pbi.di)
    tb = Arrow.Table(datadir("example_small") * ".arrow")
    df = DataFrame(tb; copycols = true)
    dei = findall(==("RegionA"), String.(df.region))
    ic = dei[argmax(df.inv_RegionA[dei])]
    rel = 0.3 * sum(df.inv_RegionA[dei])
    df.gov_RegionA[ic] += df.inv_RegionA[ic] + rel
    df.inv_RegionA[ic] = -rel
    fx = joinpath(mktempdir(), "example_small_rel.arrow")
    Arrow.write(fx, df; metadata = Arrow.getmetadata(tb))
    dr = load_data(fx)
    @test maximum(abs.(dr.x0 .- d.x0) ./ d.x0) < 1e-10
    ide = findfirst(==("RegionA"), dr.regions)
    pbr = public_budgets(dr, mm.opts)
    @test pbr.di[ide] ≈ rel
    mr = build(dr, ruleopts(trade = :mrio, public_agents = :regional))
    mrd = build(dr, ModelOptions(trade = :mrio, public_agents = :regional))
    mrn = build(dr, ModelOptions(trade = :mrio))
    for (m, kw) in ((mr, (;)), (mrd, (;)), (mrn, (;)), (mr, (destock_pricing = :market,)),
                    (mrd, (destock_pricing = :market,)))
        reset_model!(m)
        @test maximum(abs.(run_dynamics(m, dynoff(n_periods = 2; kw...)).sectoral.output .-
                           1)) < 1e-8
    end
    cfcr = [sum(dr.cfc0[sectors_in(dr, ri)]) for ri in eachindex(dr.regions)]
    kr = cap2(mr)
    @test isapprox(kr, 1 .- DEPRECIATION_DEFAULT .+ (pbr.i .- pbr.di) .* DEPRECIATION_DEFAULT ./
                       cfcr; rtol = 1e-6)
    @test abs(kr[ide] - (1 - DEPRECIATION_DEFAULT + pbr.i[ide] * DEPRECIATION_DEFAULT /
                         cfcr[ide])) > 1e-3
    @test isapprox(cap2(mrn), kr; rtol = 1e-6)
    @test isapprox(cap2(mrd), kr; rtol = 1e-6)
    # a shocked third period pins the release outside the loading
    for m in (mr, mrd)
        reset_model!(m)
        x3 = run_dynamics(m, dynoff(n_periods = 3, capital_accum = true, capital_base = :cfc,
            capital_growth = :none, report_detail = :extended,
            phik = (s, t) -> t >= 2 ? 1.1 : 1.0))
        rde = x3.regional[x3.regional.region .== "RegionA", :]
        ia2 = (rde.investment[2] + pbr.di[ide]) / pbr.i[ide]
        @test abs(ia2 - 1) > 1e-3
        @test rde.capital[3] ≈ (1 - DEPRECIATION_DEFAULT) * rde.capital[2] +
            (pbr.i[ide] * ia2 - pbr.di[ide]) * DEPRECIATION_DEFAULT / cfcr[ide] rtol = 1e-6
    end
    # the current-price fixed point re-funds the release at its own prices
    reset_model!(mr)
    xc = run_dynamics(mr, dynoff(n_periods = 2, indexation = :current,
                                 current_residual = :consumption))
    @test xc.status.budget_resid[2] < 1e-6
    reset_model!(mrd)
    xd = run_dynamics(mrd, dynoff(n_periods = 2, indexation = :current,
                                  phik = (s, t) -> t >= 2 ? 1.1 : 1.0))
    @test xd.status.budget_resid[2] < 1e-6
    # capital consumption over the stock, and the stock from it, define each other
    @test_throws Refusal go(capital_base = :cfc, depreciation = :data)
    # the data rate is a rate once the user cost divides the flow ratio
    de = load_data(datadir("example_big"))
    md = build(de, ModelOptions(trade = :mrio))
    rd = run_dynamics(md, dynoff(n_periods = 2, capital_accum = true,
                                 depreciation = :data))
    @test maximum(rd.agg.period) == 2
    @test all(isapprox.(rd.sectoral.output[1:length(de.sectors)], 1.0; atol = 1e-6))
end

@testset "the returns and output rules replicate, then move their own quantity" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    pb = public_budgets(d, mm.opts)
    rn = argmax(pb.n)
    @test pb.n[rn] > 0                    # else the frame carries no inventory row
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3; kw...)))
    for kw in ((investment_closure = :returns,), (inventory_rule = :output,))
        @test maximum(abs.(go(; kw...).sectoral.output .- 1)) < 1e-6
    end
    ss = d.sectors[[startswith(s, d.regions[rn]) for s in d.sectors]]
    k = (s, t) -> (t >= 2 && s in ss) ? 1.1 : 1.0
    col(r, c) = r.regional[r.regional.region .== d.regions[rn], c][3]
    # the bar is relative, the fixed point's own residual being 1e-8 of a 1e6 quantity
    moved(a, b, c) = abs(col(a, c) - col(b, c)) > 1e-3 * abs(col(b, c))
    base = go(phik = k)
    @test moved(go(phik = k, investment_closure = :returns), base, :investment)
    # the inventory scale survives the current-price fixed point, which rewrites NBUD
    for (ix, ref) in ((:lagged, base), (:current, go(phik = k, indexation = :current)))
        @test moved(go(phik = k, inventory_rule = :output, indexation = ix), ref,
                    :inventories)
    end
end

@testset "the return closure replicates, holds the return and prices the stock's upkeep" begin
    d = load_data(datadir("example_small"))
    r1 = d.regions[1]
    S1 = Set(d.sectors[sectors_in(d, 1)])
    shock = (phik = (s, t) -> t >= 2 && s in S1 ? 1.1 : 1.0,
             epsilon = (r, t) -> r == r1 && t >= 2 ? 0.05 : 0.0)
    base = (trade = :mrio, capital_supply = :return)
    cases = ((:regional, :steady_state, (public_agents = :regional,)),
             (:regional, :rule, (public_agents = :regional,)),
             (:national, :steady_state, (;)),
             (:cet, :steady_state, (public_agents = :regional,)))
    for (mk, ri, kw) in cases
        mm = build(d, ModelOptions(; base..., capital_market = mk, return_investment = ri, kw...))
        go(; k...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3,
                                                               report_detail = :extended; k...)))
        M, pub = mm.m, mm.opts.public_agents === :regional
        pk(r) = mk === :national ? value(M[:PK]) : value(M[:PK][r])
        pinv(r) = pub ? value(M[:PINV][r]) : value(M[:PINV])
        held(r) = abs(value(M[:RET][r]) * pinv(r) - pk(r))
        b = go()
        @test maximum(abs.(b.sectoral.output .- 1)) <= 1e-8
        @test all(isapprox.(b.regional.capital, 1.0; atol = 1e-8))
        s = go(; shock...)
        @test maximum(s.regional.period) == 3
        for r in d.regions
            @test held(r) <= 1e-8
        end
        @test maximum(abs.(s.regional.capital .- 1)) > 1e-4
        ksc = [value(M[:KSC][r]) for r in d.regions]
        pb = public_budgets(d, mm.opts)
        net = pb.i .- pb.di
        if mk === :national
            @test_throws r"common across regions" go(return_path = (r, t) ->
                r == r1 && t >= 2 ? 1.02 : 1.0)
            nb = national_budgets(d)
            @test maximum(ksc) - minimum(ksc) <= 1e-10
            om = net ./ sum(net)
            @test abs(value(M[:IA]) - (nb.di + (nb.i - nb.di) * sum(om .* ksc)) / nb.i) <=
                  1e-8
        elseif ri === :steady_state
            for (k, r) in enumerate(d.regions)
                @test abs(value(M[:IA][r]) - (net[k] * ksc[k] + pb.di[k]) / pb.i[k]) <= 1e-8
            end
            rx = [findfirst(==(x), d.regions) for x in s.regional.region]
            @test all(isapprox.(s.regional.investment, net[rx] .* s.regional.capital;
                                rtol = 1e-8))
        end
        mk === :regional && ri === :steady_state || continue
        # a higher return sheds stock in the region that holds it
        p = go(return_path = (r, t) -> r == r1 && t >= 2 ? 1.02 : 1.0)
        @test maximum(p.regional.period) == 3
        @test abs(1.02 * pinv(r1) - pk(r1)) <= 1e-8
        @test p.regional.capital[(p.regional.region .== r1) .& (p.regional.period .== 3)][1] <
              1 - 1e-5
        @test_throws r"carries no stock" go(capital_accum = true)
        @test_throws r"set investment_closure = :fixed" go(investment_closure = :returns)
        @test_throws r"would move across regions" go(investment_allocation = :returns)
        @test_throws r"return_path" go(return_path = (r, t) -> t >= 2 ? 0.0 : 1.0)
        @test_throws r"base-valued residual is the investment budget" go(indexation = :current,
            current_residual = :investment)
    end
    @test_throws r"set capital_supply = :return" build(d,
        ModelOptions(trade = :mrio, return_investment = :rule))
    @test_throws r"set capital_market = :regional" build(d,
        ModelOptions(; base..., capital_market = :sectoral))
    @test_throws r"sets it from saving" build(d, ModelOptions(; base..., public_agents = :regional,
                                               investment = :saving))
    dz = deepcopy(d)
    dz.kd0[sectors_in(dz, 1)] .= 0.0
    @test_throws r"hosts no capital" build(dz, ModelOptions(; base...))
end

@testset "replacement investment replicates and accumulates to the held return's stock" begin
    d = load_data(datadir("example_small"))
    r1 = d.regions[1]
    S1 = Set(d.sectors[sectors_in(d, 1)])
    shock = (phik = (s, t) -> t >= 2 && s in S1 ? 1.1 : 1.0,
             epsilon = (r, t) -> r == r1 && t >= 2 ? 0.05 : 0.0)
    base = (trade = :mrio, public_agents = :regional, investment_pool = :regional,
            fiscal = :balanced, fiscal_instrument = :lump_sum)
    acc = (capital_accum = true, capital_base = :cfc, depreciation = 0.2,
           inv_return_elast = 1.6, report_detail = :extended)
    T = 12
    mm = build(d, ModelOptions(; base..., return_investment = :replacement))
    b = run_dynamics(mm, dynoff(; n_periods = 3, acc..., investment_adj_speed = 0.75))
    @test maximum(abs.(b.sectoral.output .- 1)) <= 1e-8
    @test all(isapprox.(b.regional.capital, 1.0; atol = 1e-8))
    @test all(r -> isapprox(value(mm.m[:IXL][r]), 1.0; atol = 1e-8), d.regions)
    reset_model!(mm)
    s = run_dynamics(mm, dynoff(; n_periods = T, acc..., shock...))
    M, pb = mm.m, public_budgets(d, mm.opts)
    net = pb.i .- pb.di
    for (ri, r) in enumerate(d.regions)
        rt = (value(M[:PK][r]) / value(M[:PINV][r]))^acc.inv_return_elast
        @test abs(value(M[:IA][r]) -
                  (net[ri] * value(M[:KSC][r]) * rt + pb.di[ri]) / pb.i[ri]) <= 1e-8
        x = s.regional[s.regional.region .== r, :]
        kl = acc.depreciation / sum(d.cfc0[sectors_in(d, ri)])
        gf = 1 - acc.depreciation + net[ri] * kl
        @test x.capital[3:T] .* gf ≈ (1 - acc.depreciation) .* x.capital[2:T-1] .+
            x.investment[2:T-1] .* kl rtol = 1e-6
    end
    reset_model!(mm)
    fx = run_dynamics(mm, dynoff(; n_periods = 2, merge(acc, (capital_accum = false,))...,
                                 shock...))
    p2(x) = x.sectoral.output[x.sectoral.period .== 2]
    @test maximum(abs.(p2(s) .- p2(fx))) <= 1e-8
    fr = run_dynamics(build(d, ModelOptions(; base..., capital_supply = :return)),
                      dynoff(; n_periods = 4, report_detail = :extended, shock...))
    k(x, t) = x.regional.capital[(x.regional.region .== r1) .& (x.regional.period .== t)][1]
    gap(t) = abs(k(s, t) - k(fr, 4))
    @test gap(2) > 1e-4
    @test maximum(gap, T-4:T) <= 0.05 * gap(2)
    # the lagged rate closes the share lam of its gap to the period's return
    TL, lam = 15, 0.75
    reset_model!(mm)
    sl = run_dynamics(mm, dynoff(; n_periods = TL, acc..., investment_adj_speed = lam, shock...))
    for (ri, r) in enumerate(d.regions)
        x = sl.regional[sl.regional.region .== r, :]
        xl = x.investment[TL-1] / (net[ri] * x.capital[TL-1])
        st = (value(M[:PK][r]) / value(M[:PINV][r]))^acc.inv_return_elast
        @test value(M[:IXL][r]) ≈ (1 - lam) * xl + lam * st rtol = 1e-6
        @test abs(value(M[:IA][r]) -
                  (net[ri] * value(M[:KSC][r]) * value(M[:IXL][r]) + pb.di[ri]) / pb.i[ri]) <=
                  1e-8
    end
    gapl(t) = abs(k(sl, t) - k(fr, 4))
    @test maximum(gapl, TL-4:TL) <= 0.05 * gapl(2)
    rep = (; base..., return_investment = :replacement)
    @test_throws r"set capital_supply = :stock" build(d, ModelOptions(; rep...,
                                                                      capital_supply = :return))
    @test_throws r"capital_market = :regional or :cet" build(d, ModelOptions(; rep...,
                                                             capital_market = :national))
    @test_throws r"public_agents = :regional and" build(d,
        ModelOptions(trade = :mrio, return_investment = :replacement))
    dz = deepcopy(d)
    dz.inv_r[:, 1] .= -abs.(dz.inv_r[:, 1])
    dz.m_i0[1] = 0.0
    @test_throws r"not positive at base" build(dz, ModelOptions(; rep...))
    chk(; kw...) = _check_options(mm.opts, dynoff(; merge(acc, values(kw))...), d)
    @test_throws r"set capital_growth = :balanced" chk(capital_growth = :none,
                                                       capital_base = :rental)
    @test_throws r"set investment_closure = :fixed" chk(investment_closure = :returns)
    @test_throws r"set it non-negative" chk(inv_return_elast = -1.0)
    @test_throws r"lies in \(0, 1\]" chk(investment_adj_speed = 0.0)
    @test_throws r"lies in \(0, 1\]" chk(investment_adj_speed = 1.5)
    @test chk(capital_accum = false) === nothing
    @test chk(capital_base = :investment_ratio, capital_growth = :none) === nothing
end

@testset "a demand shift leaves prices at a held return under fixed nominal wages" begin
    d = load_data(datadir("small_open"))
    dy = dynoff(n_periods = 3, report_detail = :extended,
                epsilon = (r, t) -> r == d.regions[1] && t >= 2 ? 0.05 : 0.0)
    held(lc) = run_dynamics(build(d, ModelOptions(capital_supply = :return, labour = lc)), dy)
    fnw, frw = held(fixed_nominal_wage()), held(fixed_real_wage())
    g = fnw.regional
    @test maximum(abs.(g.consumer_price .- 1)) <= 1e-8
    @test maximum(abs.(g.output_price .- 1)) <= 1e-8
    @test maximum(abs.(g.employment[g.period .== 3] ./ g.employment[g.period .== 1] .- 1)) >
          1e-3
    @test all(isapprox.(g.employment, frw.regional.employment; rtol = 1e-8))
    # the bar sits over an order below the move a held stock makes
    ms = build(d, ModelOptions(labour = fixed_nominal_wage()))
    st = run_dynamics(ms, dy)
    @test maximum(abs.(st.regional.consumer_price .- 1)) > 5e-4
    @test_throws r"return_path holds the return" run_dynamics(ms,
        dynoff(n_periods = 3, return_path = (r, t) -> 1.0))
end

@testset "capital income can accrue abroad" begin
    d = load_data(datadir("example_small"); profit_income = :auto)
    R = length(d.regions)
    go(W) = run_dynamics(build(d, ModelOptions(trade = :mrio, public_agents = :regional,
        capital_ownership = W)), dynoff(n_periods = 2, report_detail = :extended))
    dom, eye = go(:domestic), go(Matrix{Float64}(I, R, R))
    @test dom.agg.gdp == eye.agg.gdp          # the identity matrix is the domestic case
    @test dom.regional.gni == eye.regional.gni
    @test dom.regional.gni ≈ dom.regional.gdp  # nothing accrues abroad by default
    W = Matrix{Float64}(I, R, R); W[1, R] = 0.2; W[R, R] = 0.8
    sp = go(W)
    @test maximum(abs.(sp.sectoral.output .- 1)) < 1e-8   # replicates in every period
    # the carve recomputes the household scalars on received income, at each source's share
    oo = ModelOptions(trade = :mrio, public_agents = :regional, capital_ownership = W)
    md = build(d, oo)
    @test (1 .- md.d.sav_rate_r) .* (1 - C_OTHER_COEF_DEFAULT) .* md.d.bhi_r ≈
          [sum(md.d.cons0[:, i]) for i in 1:R]
    @test md.d.sav_rate_r[1] != d.sav_rate_r[1]
    @test isapprox(md.d.sav_rate_r[2], d.sav_rate_r[2]; rtol = 1e-12)
    @test md.d.pish_r == d.pish_r && !any(md.d.sav_rate_given)
    dy1 = dynoff(n_periods = 1)
    run_dynamics(md, dy1)
    @test all(isapprox(rule_income(md, r, dy1)[1], md.d.bhi_r[i] - md.d.wedge_r[i];
                       rtol = 1e-9) for (i, r) in enumerate(d.regions))
    # a given rate holds, and income derives from it as at load
    de = load_data(datadir("example_big"); savings_source = :data, profit_income = :auto)
    Re = length(de.regions)
    We = Matrix{Float64}(I, Re, Re); We[1, Re] = 0.2; We[Re, Re] = 0.8
    me = build(de, ruleopts(trade = :mrio, public_agents = :regional,
                            capital_ownership = We))
    @test me.d.sav_rate_given == [true, true, true, false]
    @test me.d.sav_rate_r[1:3] == de.sav_rate_r[1:3] && me.d.bhi_r[1:3] == de.bhi_r[1:3]
    @test me.d.wedge_r[1] != de.wedge_r[1]
    # the alternative holds income and rate on every source and moves the wedge
    mw = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               capital_ownership = W, ownership_anchor = :wedge))
    @test mw.d.sav_rate_r == d.sav_rate_r && mw.d.bhi_r == d.bhi_r && mw.d.wedge_r[1] < 0
    rw = run_dynamics(mw, dynoff(n_periods = 3))
    @test maximum(abs.(rw.sectoral.output .- 1)) < 1e-8
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, capital_ownership = W,
                                                      ownership_anchor = :nope))
    t1 = sp.regional[sp.regional.period .== 1, :]
    @test isapprox(sum(t1.gni), sum(t1.gdp); atol = 1e-6)   # property income nets to zero
    @test t1.gni[1] > t1.gdp[1] && t1.gni[R] < t1.gdp[R]
    @test all(t1.net_product .< t1.gdp)        # capital consumption is a real deduction
    @test_throws Refusal go(fill(0.5, R, R))            # columns must sum to one
    @test_throws Refusal go(Matrix{Float64}(I, R - 1, R - 1))
    # the transfer form composes with every capital market
    on = run_dynamics(build(d, ModelOptions(trade = :mrio, public_agents = :regional,
        capital_market = :national, capital_ownership = W)),
        dynoff(n_periods = 1, report_detail = :extended))
    @test maximum(abs.(on.sectoral.output .- 1)) < 1e-8
    @test isapprox(on.regional.gni .- on.regional.gdp, t1.gni .- t1.gdp; atol = 1e-8)
    os = run_dynamics(build(d, ModelOptions(trade = :mrio, public_agents = :regional,
        capital_market = :sectoral, capital_ownership = W)), dynoff(n_periods = 1))
    @test maximum(abs.(os.sectoral.output .- 1)) < 1e-8
end

@testset "the corporate tax reaches the source government and the retention is saved" begin
    d = load_data(datadir("example_big"); profit_income = :accounts)
    R = length(d.regions); ri(n) = findfirst(==(n), d.regions)
    base = (trade = :mrio, public_agents = :regional, tax_incidence = :source_region)
    oo = ruleopts(; base...)
    oc = ruleopts(; base..., corporate_account = :accounts)
    f = corporate_flows(d, oc)
    ps = corporate_share(d, oc, corporate_rates(d, oc))
    mc = build(d, oc)
    dy1 = dynoff(n_periods = 1, report_detail = :extended)
    rc = run_dynamics(mc, dy1)
    @test maximum(abs.(rc.sectoral.output .- 1)) < 1e-8
    for r in ("RegionB", "RegionA")
        @test value(mc.m[:CTX][r]) ≈ f.tax_src[ri(r)] rtol = 1e-8
    end
    @test "RegionC" ∉ axes(mc.m[:CTX])[1]
    rb = run_dynamics(build(d, oo), dy1)
    t1(res, c) = res.regional[res.regional.period .== 1, c]
    @test isapprox(t1(rc, :tax_revenue) .- t1(rb, :tax_revenue), f.tax_src; rtol = 1e-6)
    @test isapprox(t1(rc, :deficit) .- t1(rb, :deficit), -f.tax_src; rtol = 1e-6)
    for r in ("RegionB", "RegionA", "RegionC")
        i = ri(r); kd = sum(d.kd0[sectors_in(d, i)])
        @test t1(rb, :income)[i] - t1(rc, :income)[i] ≈ (d.pish_r[i] - ps[i]) * kd rtol = 1e-6
    end
    @test t1(rc, :income)[ri("RegionC")] >
          t1(rb, :income)[ri("RegionC")]   # the unpublished tax joins the payout
    mw = build(d, ModelOptions(; base..., corporate_account = :accounts, ownership_anchor = :wedge))
    @test maximum(abs.(run_dynamics(mw, dy1).sectoral.output .- 1)) < 1e-8
    for o in (ModelOptions(trade = :mrio,
                           corporate_account = :accounts),   # the default agents and incidence
              ModelOptions(trade = :mrio, public_agents = :regional, corporate_account = :accounts))
        rd = run_dynamics(build(d, o), dy1)
        @test maximum(abs.(rd.sectoral.output .- 1)) < 1e-8
        rd0 = run_dynamics(build(d, ModelOptions(trade = :mrio, public_agents = o.public_agents)),
                           dy1)
        rows = o.public_agents == :regional ? (1:R) : (1:1)   # one national government reports once
        @test sum(t1(rd, :tax_revenue)[rows]) - sum(t1(rd0, :tax_revenue)[rows]) ≈
              sum(f.tax_src) rtol = 1e-6
    end
    # the rule's pool loop grows here, so the run is asked for with its warning
    key(o) = test_warns(() -> run_dynamics(build(d, o), dynoff(n_periods = 3,
        investment_closure = :keynesian, investment_adj_speed = 0.5, unstable_pool = :warn,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0)), POOL_ROOT_WARN;
        allow = (r"^no positive benchmark saving in .+, left out of the keynesian pool",
                 r"^corporate_account = :accounts: ")).agg.investment
    op = ruleopts(; base..., corporate_account = :accounts, corporate_saving = :pool)
    @test abs(key(op)[3] - key(oc)[3]) > 1e-6
    W = Matrix{Float64}(I, R, R); W[ri("RegionB"), ri("RegionA")] = 0.2
    W[ri("RegionA"), ri("RegionA")] = 0.8
    shock = dynoff(n_periods = 2, report_detail = :extended,
                   epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0)
    ow = ruleopts(; base..., corporate_account = :accounts, capital_ownership = W,
                  payroll_tax = 0.1)
    mo = build(d, ow)
    ro = run_dynamics(mo, shock)
    @test maximum(abs.(ro.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test 0.95 * f.tax_src[ri("RegionA")] < value(mo.m[:CTX]["RegionA"]) <
          f.tax_src[ri("RegionA")]   # the shock lowers the base
    fw = corporate_flows(d, ow)
    @test fw.tax[ri("RegionB")] ≈ f.tax[ri("RegionB")] + 0.2 * f.tax_src[ri("RegionA")]
    @test t1(ro, :income) ≈ (mo.d.bhi_r .- mo.d.wedge_r) rtol = 1e-6
    orr = ruleopts(; base..., corporate_account = :accounts, capital_ownership = W,
                   corporate_tax_basis = :residence)
    mr = build(d, orr)
    rr = run_dynamics(mr, shock)
    @test maximum(abs.(rr.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test t1(rr, :income) ≈ (mr.d.bhi_r .- mr.d.wedge_r) rtol = 1e-6
    @test t1(rr, :deficit)[ri("RegionB")] - t1(rb, :deficit)[ri("RegionB")] ≈
          -corporate_flows(d, orr).tax[ri("RegionB")] rtol = 1e-6
    # the propensity reads the same receipts and deficits
    od = ModelOptions(; base..., corporate_account = :accounts)
    md = build(d, od)
    rd = run_dynamics(md, dy1)
    rdb = run_dynamics(build(d, ModelOptions(; base...)), dy1)
    @test maximum(abs.(rd.sectoral.output .- 1)) < 1e-8
    for r in ("RegionB", "RegionA")
        @test value(md.m[:CTX][r]) ≈ f.tax_src[ri(r)] rtol = 1e-8
    end
    @test isapprox(t1(rd, :tax_revenue) .- t1(rdb, :tax_revenue), f.tax_src; rtol = 1e-6)
    @test isapprox(t1(rd, :deficit) .- t1(rdb, :deficit), -f.tax_src; rtol = 1e-6)
    mdo = build(d, ModelOptions(; base..., corporate_account = :accounts, capital_ownership = W,
                                payroll_tax = 0.1))
    rdo = run_dynamics(mdo, shock)
    @test maximum(abs.(rdo.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test 0.95 * f.tax_src[ri("RegionA")] < value(mdo.m[:CTX]["RegionA"]) < f.tax_src[ri("RegionA")]
    rdr = run_dynamics(build(d, ModelOptions(; base..., corporate_account = :accounts,
        capital_ownership = W, corporate_tax_basis = :residence)), shock)
    @test maximum(abs.(rdr.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test t1(rdr, :deficit)[ri("RegionB")] - t1(rdb, :deficit)[ri("RegionB")] ≈
          -corporate_flows(d, orr).tax[ri("RegionB")] rtol = 1e-6
    @test_throws Refusal build(d, ModelOptions(; base..., corporate_saving = :pool))
    @test_throws Refusal build(d, ModelOptions(; base..., corporate_account = :accounts,
        corporate_saving = :pool, ownership_anchor = :wedge))
end

@testset "new capital can be owned by its financiers" begin
    d = load_data(datadir("example_small"); profit_income = :auto)
    R = length(d.regions)
    W = Matrix{Float64}(I, R, R); W[1, R] = 0.2; W[R, R] = 0.8
    shock = (s, t) -> (startswith(s, "RegionA") && t >= 2) ? 0.9 : 1.0
    mk(; kw...) = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
        capital_ownership = W, new_capital_ownership = :saving,
        new_capital_financing = :saving_share; kw...))
    dy(; kw...) = dynoff(n_periods = 3, capital_accum = true, phil = shock,
                         report_detail = :extended; kw...)
    own(m) = [value(m.m[:OWN][a, b]) for a in d.regions, b in d.regions]
    # a regional pool credits the host, so the foreign stake in RoW's stock is diluted
    mr = mk(investment_pool = :regional)
    run_dynamics(mr, dy())
    o3 = own(mr)
    @test all(isapprox.(sum(o3, dims = 1), 1.0; atol = 1e-12))
    reset_model!(mr)
    run_dynamics(mr, dy(n_periods = 2))
    o2 = own(mr)
    @test 0.2 > o2[1, R] > o3[1, R]
    # a national pool credits its savers, the largest of which takes a stake everywhere
    mn = mk(investment_pool = :national, tax_incidence = :source_region)
    rn = run_dynamics(mn, dy(nfa_basis = :current_account))
    on = own(mn)
    @test all(isapprox.(sum(on, dims = 1), 1.0; atol = 1e-12))
    reg = rn.regional
    t1 = reg[reg.period .== 1, :]
    top = argmax(t1.savings .* t1.consumer_price)
    @test all(on[top, x] > W[top, x] for x in 1:R if x != top)
    zerosum(rr) = for t in 1:3
        rt = rr[rr.period .== t, :]
        scale = 1e-6 * sum(abs.(rt.gdp))
        @test abs(sum(rt.consumer_price .* (rt.gni .- rt.gdp))) < scale
        @test abs(sum(rt.nfa)) < scale
    end
    zerosum(reg)
    # a binding cap pays rents to the owner household, which the net-lending row carries
    mc = mk(investment_pool = :national, tax_incidence = :source_region, cap_sectors = :all)
    cap = (s, t) -> (s == "RegionA:g1" && t >= 2) ? 0.98 : Inf
    rc = run_dynamics(mc, dy(nfa_basis = :current_account, phil = (s, t) -> 1.0, caps = cap))
    @test value(mc.m[:RATION]["RegionA:g1"]) > 1e-6
    zerosum(rc.regional)
    # the benchmark is not stationary in ownership, since one region saves; the stock stays zero-sum
    for pool in (:regional, :national)
        ms = mk(investment_pool = pool, tax_incidence = :source_region)
        rs = run_dynamics(ms, dy(nfa_basis = :current_account, phil = (s, t) -> 1.0))
        zerosum(rs.regional)
    end
    mb = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               capital_ownership = W, tax_incidence = :source_region))
    rb = run_dynamics(mb, dynoff(n_periods = 3, nfa_basis = :current_account))
    @test all(abs.(rb.regional.nfa) .< 1e-8)
    mi = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               tax_incidence = :source_region))
    for basis in (:trade, :current_account)
        @test all(abs.(run_dynamics(mi, dynoff(n_periods = 2, nfa_basis = basis)).regional.nfa)
                  .< 1e-8)
    end
    # the identity is a valid start, and a national public agent imputes the regional addition
    md = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               new_capital_ownership = :saving,
                               new_capital_financing = :saving_share))
    run_dynamics(md, dy(n_periods = 2))
    od = own(md)
    @test all(isapprox.(sum(od, dims = 1), 1.0; atol = 1e-12)) &&
          any(od[top, x] > 0 for x in 1:R if x != top)
    # anchored, a stake moves only once shares have moved, so the third period shows it
    ma = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               new_capital_ownership = :saving))
    run_dynamics(ma, dy())
    oa = own(ma)
    @test all(isapprox.(sum(oa, dims = 1), 1.0; atol = 1e-12)) &&
          any(oa[top, x] > 0 for x in 1:R if x != top)
    mg = build(d, ruleopts(trade = :mrio, capital_ownership = W,
                           new_capital_ownership = :saving))
    @test maximum(abs.(run_dynamics(mg, dy(n_periods = 2, phil = (s, t) -> 1.0)).sectoral.output
                       .- 1)) < 1e-8
    # under the propensity a held matrix is stationary, and saving shares it does not match move it
    flat = dy(n_periods = 2, phil = (s, t) -> 1.0)
    mph = build(d, ModelOptions(trade = :mrio, capital_ownership = W))
    @test maximum(abs.(run_dynamics(mph, flat).sectoral.output .- 1)) < 1e-8
    mps = build(d, ModelOptions(trade = :mrio, capital_ownership = W,
                                new_capital_ownership = :saving,
                                new_capital_financing = :saving_share))
    @test maximum(abs.(run_dynamics(mps, flat).sectoral.output .- 1)) > 1e-4
    mpa = build(d, ModelOptions(trade = :mrio, capital_ownership = W,
                                new_capital_ownership = :saving))
    @test maximum(abs.(run_dynamics(mpa, flat).sectoral.output .- 1)) < 1e-8
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, new_capital_ownership = :nope))
    @test_throws Refusal run_dynamics(mk(), dynoff(n_periods = 1, phil = shock))
    @test_throws Refusal run_dynamics(mk(investment_pool = :regional),
                                             dy(investment_allocation = :returns))
    @test_throws Refusal run_dynamics(mb, dynoff(n_periods = 1, nfa_interest = 0.01))
    @test_throws Refusal run_dynamics(build(d, ModelOptions(trade = :mrio,
        capital_ownership = W)), dynoff(n_periods = 1, nfa_basis = :current_account))
    @test_throws Refusal run_dynamics(build(d, ModelOptions(trade = :mrio,
        public_agents = :regional)), dynoff(n_periods = 1, nfa_basis = :current_account))
    @test_throws Refusal run_dynamics(mb, dynoff(n_periods = 1, nfa_basis = :nope))
end

@testset "the measurements' copies hold capital with its ownership and equity flow" begin
    dp = load_data(datadir("example_small"))
    o = (; trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
         tax_incidence = :source_region)
    os, ob = ModelOptions(; o..., new_capital_ownership = :saving), ModelOptions(; o...)
    dy = DynOptions(n_periods = 40, capital_accum = true, nfa_interest = 0.02,
                    nfa_basis = :current_account, debt_interest = 0.02)
    # saving-owned capital reads the fixed-ownership rate, 0.062098; capital alone held, 0.065092
    ms = _measured_speeds(build(dp, os), dy)
    @test abs(ms[1] - 0.062098) <= 5e-7
    @test abs(_measured_speeds(build(dp, ob), dy)[1] - ms[1]) <= 1e-6
    @test abs(_measured_speeds(build(dp, os), _with(dy; measurement_hold = :capital))[1] -
              0.065092) <= 5e-7
    @test _check_options(ob, _with(dy; measurement_hold = :capital), dp) === nothing
    # the equity flow reaches no measurement where the foreign stock earns and spends nothing
    @test_throws r"measurement_hold sets what" _check_options(ob,
        _with(dy; nfa_interest = 0.0, measurement_hold = :capital), dp)
    @test_throws r"measurement_hold sets what" _check_options(os,
        _with(dy; capital_accum = false, measurement_hold = :capital), dp)
    @test_throws unknown_value(:measurement_hold, :shares) _check_options(os,
        _with(dy; measurement_hold = :shares), dp)
end

@testset "anchored financing holds the benchmark stakes" begin
    d = load_data(datadir("example_small"); profit_income = :auto)
    R = length(d.regions)
    W = Matrix{Float64}(I, R, R); W[1, R] = 0.2; W[R, R] = 0.8
    own(m) = [value(m.m[:OWN][a, b]) for a in d.regions, b in d.regions]
    dy(; kw...) = dynoff(n_periods = 3, capital_accum = true, report_detail = :extended; kw...)
    anc = (trade = :mrio, capital_ownership = W, new_capital_ownership = :saving,
           new_capital_financing = :anchored)
    # with no shock the matrix and the economy stay on the benchmark the saving shares miss
    ma = build(d, ModelOptions(; anc...))
    ra = run_dynamics(ma, dy())
    @test maximum(abs.(ra.sectoral.output .- 1)) < 1e-8
    @test maximum(abs.(own(ma) .- W)) < 1e-9
    shock = (s, t) -> (startswith(s, "RegionA") && t >= 2) ? 0.9 : 1.0
    for pool in (:regional, :national)
        m = build(d, ModelOptions(; anc..., public_agents = :regional, investment_pool = pool,
                                  tax_incidence = :source_region))
        reg = run_dynamics(m, dy(phil = shock, nfa_basis = :current_account)).regional
        o = own(m)
        @test all(isapprox.(sum(o, dims = 1), 1.0; atol = 1e-12)) && all(0 .<= o .<= 1)
        for t in 1:3
            rt = reg[reg.period .== t, :]
            scale = 1e-6 * sum(abs.(rt.gdp))
            @test abs(sum(rt.consumer_price .* (rt.gni .- rt.gdp))) < scale
            @test abs(sum(rt.nfa)) < scale
        end
        pool === :national || continue
        # a saver whose share of the pool rose gains stakes, one whose share fell gives them up
        sh(t) = (v = max.(reg.savings[reg.period .== t] .* reg.consumer_price[reg.period .== t],
                          0.0); v ./ sum(v))
        dl = sh(2) .- sh(1)
        @test any(>(0), dl) && any(<(0), dl)
        for i in 1:R
            dl[i] > 0 && @test all(o[i, :] .>= W[i, :] .- 1e-12) && any(o[i, :] .> W[i, :])
            dl[i] < 0 && @test all(o[i, :] .<= W[i, :] .+ 1e-12) && any(o[i, :] .< W[i, :])
        end
    end
    @test_throws r"set new_capital_ownership = :saving" build(d,
        ModelOptions(trade = :mrio, new_capital_financing = :saving_share))
    @test_throws Refusal build(d, ModelOptions(; anc..., new_capital_financing = :nope))
end

@testset "the consumption rule clip and weight are selectable" begin
    d = load_data(datadir("example_small"); profit_income = :auto)
    mm = build(d, ruleopts(trade = :mrio, public_agents = :regional))
    e = (r, t) -> (r == "RegionA" && t >= 2) ? 0.15 : 0.0
    cl = Dict("RegionA" => :scarred)
    go(; kw...) = (reset_model!(mm); run_dynamics(mm,
        dynoff(n_periods = 4, epsilon = e, closure = cl; kw...)))
    dec(r) = r.regional[r.regional.region .== "RegionA", :consumption]
    # the upper clamp binds on a fall, so persistence cannot reach the path at all
    @test dec(go(rho1 = 0.6)) == dec(go(rho1 = 0.9))
    # without it persistence bites, which is what makes rho1 a parameter
    @test maximum(abs.(dec(go(consumption_clip = :floor_only, rho1 = 0.6)) .-
                       dec(go(consumption_clip = :floor_only, rho1 = 0.9)))) > 1.0
    # a constrained share sits between the two, and every variant replicates at the base
    for kw in ((), (consumption_clip = :floor_only,),
               (consumption_clip = :share, constrained_share = 0.4),
               (consumption_expect_weight = 0.0,))
        @test isapprox(dec(go(; kw...))[1], dec(go())[1]; rtol = 1e-9)
    end
    # the shipped share leaves room for persistence, which a share of one removes
    @test maximum(abs.(dec(go(consumption_clip = :share, rho1 = 0.6)) .-
                       dec(go(consumption_clip = :share, rho1 = 0.9)))) > 1.0
    @test dec(go(consumption_clip = :share, constrained_share = 1.0, rho1 = 0.6)) ==
          dec(go(consumption_clip = :share, constrained_share = 1.0, rho1 = 0.9))
    @test_throws Refusal go(consumption_clip = :nope)
    @test_throws Refusal go(consumption_expect_weight = 1.5)
end

# world product from the buyers' side: taxed final purchases, exports, releases, imports
function buyer_product(mm)
    d, M, S, Rg = mm.d, mm.m, mm.d.sectors, mm.d.regions
    n, R = length(S), length(Rg)
    cfg = resolved(d, mm.opts)
    fac = [sum(cd_in(M[:AC][id], c) for c in (_pdv(mm, i, mm.arm_r[id]) for i in 1:n)
               if c !== nothing) / cd_out(M[:AC][id], M[:PCARM][id])
           for id in eachindex(mm.arm_r)]
    goods(a, rb) = sum(cd_in(a, c) for c in (_pdv(mm, i, rb) for i in 1:n)
                       if c !== nothing) +
                   sum(cd_in(a, M[:PCARM][id]) * fac[id]
                       for id in eachindex(mm.arm_r) if mm.arm_r[id] == rb; init = 0.0)
    fx(a) = cfg.keep_external ? cd_in(a, M[:PFX]) : 0.0
    acts = mm.opts.les ? [(M[:HT][k], r, d.tc0[r]) for ((_, r), k) in mm.ht] :
                         [(M[:CA][Rg[r]], r, d.tc0[r]) for r in 1:R]
    if cfg.pub
        pb = public_budgets(d, mm.opts)
        for r in 1:R
            push!(acts, (M[:GA][Rg[r]], r, d.tg0[r]), (M[:IA][Rg[r]], r, d.ti0[r]))
            pb.n[r] > 0 && push!(acts, (M[:NVA][Rg[r]], r, 0.0))
        end
        rel = sum(sum(max.(-v, 0.0)) for v in (d.gov_r, d.inv_r, d.invnt_r))
    else
        nb = national_budgets(d)
        tg = sum(public_take(d.tg0, d.gov_r, d.m_g0)) / nb.g
        ti = sum(public_take(d.ti0, d.inv_r, d.m_i0)) / nb.i
        push!(acts, (M[:GA], 1, tg), (M[:IA], 1, ti))
        nb.n > 0 && push!(acts, (M[:NVA], 1, 0.0))
        rel = sum(sum(max.(-vec(sum(v, dims = 2)), 0.0))
                  for v in (d.gov_r, d.inv_r, d.invnt_r))
    end
    fin = sum((goods(a, r) + fx(a)) * value(a) / (1 - t0) for (a, r, t0) in acts)
    mfin = sum(fx(a) * value(a) for (a, _, _) in acts)
    miv = mi_sectors(d, mm.opts)
    mq = cfg.keep_external ? sum(d.imp0[j] * value(M[miv[j] ? :MIA : :Y][S[j]])
                                 for j in 1:n) : 0.0
    mv = cfg.keep_external ? sum(import_value(mm, miv, j) for j in 1:n) : 0.0
    x = cfg.keep_external ? sum(value(v) for v in values(row_exports(mm)); init = 0.0) :
        0.0
    return (q = fin + x - rel - mq - mfin, v = fin + x - rel - mv - mfin)
end
@testset "production gdp is a volume" begin
    d = load_data(datadir("example_small"))
    dl = les_data(datadir("example_small"))
    eps = (r, t) -> (r == "RegionA" && t >= 2) ? 0.1 : 0.0
    pr = (trade = :mrio, public_agents = :regional)
    world(res, t) = sum(res.regional[res.regional.period .== t, :gdp])
    for (dd, o) in ((d, ModelOptions(; pr...)),
                    (d, ModelOptions(; pr..., armington = :region)),
                    (d, ModelOptions(; pr..., armington = :cell,
                        armington_scope = [:intermediate, :consumption, :government,
                                           :investment])),
                    (d, ModelOptions(; pr..., export_transform = :cet)),
                    (dl, ModelOptions(; pr..., les = true)),
                    (d, ModelOptions(trade = :mrio)))
        mm = build(dd, o)
        res = run_dynamics(mm, dynoff(n_periods = 3, epsilon = eps, gdp_side = :production))
        @test maximum(abs.(res.sectoral.output .- 1)) > 1e-4    # the shock moves output
        # both sides read the same cleared markets, so the gap is PATH's residual
        @test world(res, 3) ≈ buyer_product(mm).q rtol = 1e-9
        # in the base year each region's volume is its income at unit prices
        for va in (:market, :factor_cost), ta in (:consuming, :producing)
            g(side) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 1,
                gdp_side = side, gdp_valuation = va, tax_attribution = ta)).regional.gdp)
            @test g(:production) ≈ g(:income) rtol = 1e-9
            o.public_agents === :regional && @test g(:expenditure) ≈ g(:income) rtol = 1e-9
        end
    end
    # an extra-system import is a quantity, so the world price moves income alone
    dt = load_data(datadir("small_one_region"))
    mt = build(dt, ruleopts())
    pw = (n_periods = 2, pwm = (s, t) -> (s == dt.sectors[1] && t == 2) ? 1.2 : 1.0)
    rt = run_dynamics(mt, dynoff(; pw..., gdp_side = :production))
    b = buyer_product(mt)
    @test rt.regional.gdp[2] ≈ b.q rtol = 1e-9
    @test !isapprox(rt.regional.gdp[2], b.v; rtol = 1e-4)
    reset_model!(mt)
    ri = run_dynamics(mt, dynoff(; pw..., gdp_side = :income))
    @test abs(ri.regional.gdp[2] / ri.regional.gdp[1] - 1) >
          10 * abs(rt.regional.gdp[2] / rt.regional.gdp[1] - 1)
    # the volume has no deflator, while national income still deflates its value terms
    R = length(d.regions)
    W = Matrix{Float64}(I, R, R); W[1, R] = 0.2; W[R, R] = 0.8
    mm = build(d, ModelOptions(; pr..., capital_ownership = W))
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3, epsilon = eps,
        report_detail = :extended; kw...)))
    pc = go(gdp_side = :production)
    pd = go(gdp_side = :production, gdp_deflator = :output_price)
    @test pc.regional.gdp == pd.regional.gdp
    @test !isapprox(pc.regional.gni, pd.regional.gni; rtol = 1e-6)
    # the default aggregate follows the regional measure
    lv = go(gdp_side = :production, agg_gdp_basis = :auto, agg_units = :level)
    @test lv.agg.gdp ≈ [world(lv, t) for t in 1:3] rtol = 1e-12
    ia = go(gdp_side = :income, agg_gdp_basis = :auto, agg_units = :level)
    @test ia.agg.gdp == go(gdp_side = :income, agg_gdp_basis = :expenditure_market,
                           agg_units = :level).agg.gdp
    # a chain from the replicated benchmark agrees until it links at moved prices
    shk = (s, t) -> (t == 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0
    pk = (gdp_side = :production, phil = shk, agg_gdp_basis = :auto, agg_units = :level)
    fb = go(; pk...)
    ch = go(; pk..., gdp_index = :chained)
    for t in 1:2
        @test ch.regional[ch.regional.period .== t, :gdp] ≈
              fb.regional[fb.regional.period .== t, :gdp] rtol = 1e-9
        @test ch.agg.gdp[t] ≈ fb.agg.gdp[t] rtol = 1e-9
    end
    @test !isapprox(ch.regional[ch.regional.period .== 3, :gdp],
                    fb.regional[fb.regional.period .== 3, :gdp]; rtol = 1e-6)
    @test !isapprox(ch.agg.gdp[3], fb.agg.gdp[3]; rtol = 1e-6)
    @test !isapprox(ch.agg.gdp[3], world(ch, 3); rtol = 1e-6)   # links do not add
    @test_throws Refusal go(gdp_side = :income, gdp_index = :chained)
    @test_throws Refusal go(gdp_side = :production, gdp_index = :chained,
                                   agg_gdp_basis = :regional)
    @test_throws Refusal go(gdp_index = :nope)
    @test_throws Refusal go(agg_gdp_basis = :nope)
end

@testset "net product deducts capital consumption at replacement cost" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3,
        report_detail = :extended, phik = (s, t) -> t >= 2 ? 1.1 : 1.0; kw...)).regional)
    cfc = [sum(d.cfc0[sectors_in(d, r)]) for r in eachindex(d.regions)]
    cc(x) = x.gdp .- x.net_product
    # the two forms coincide on the benchmark stock at benchmark prices
    for side in (:income, :production)
        a = go(gdp_side = side, capital_consumption = :rental)
        b = go(gdp_side = side)
        t1 = a.period .== 1
        @test cc(a)[t1] ≈ cc(b)[t1] rtol = 1e-9
        @test cc(b)[t1] ≈ cfc rtol = 1e-9
        @test !isapprox(cc(a), cc(b); rtol = 1e-6)
    end
    # under accumulation the base is the imputed stock's depreciation, priced at P^I
    pb = public_budgets(d, mm.opts)
    for side in (:income, :production)
        x = go(gdp_side = side, capital_consumption = :replacement, capital_accum = true)
        t3 = x.period .== 3
        ksc = [value(mm.m[:KSC][r]) for r in d.regions]
        pinv = [value(mm.m[:PINV][r]) for r in d.regions]
        pc = [consumer_price(mm, r) for r in d.regions]
        @test cc(x)[t3] ≈ (pb.i .- pb.di) .* ksc .*
                          (side === :production ? 1.0 : pinv ./ pc) rtol = 1e-9
    end
    @test_throws Refusal go(capital_consumption = :nope)
    dp = load_data(datadir("example_small"))
    dp.cfc0[sectors_in(dp, 1)] .= 0.0
    test_warns(r"^depreciation_fund = :auto finds no cfc0 for RegionA,",
               r"^capital_consumption = :replacement finds no cfc0 for RegionA,";
               allow = AUTO_EMISSIONS) do
        run_dynamics(build(dp, ModelOptions(trade = :mrio, public_agents = :regional)),
                     dynoff(n_periods = 1, report_detail = :extended,
                            capital_consumption = :replacement))
    end
end

@testset "own-period indexation under the anchor scale" begin
    dp = load_data(datadir("example_small"))
    rtol = DynOptions().current_rtol
    cur = (; indexation = :current, current_residual = :index)
    # each 0.001 above its reading
    for (h, fis, m) in ((:rule, :anticipated, 0.9845), (:rule, :balanced, 0.9929),
                        (:propensity, :anticipated, 0.9696), (:propensity, :balanced, 0.9675))
        mo = ModelOptions(; trade = :mrio, household = h,
                          depreciation_fund = h === :rule ? :auto : :benchmark,
                          (fis === :balanced ? (; fiscal = :balanced) : (;))...)
        lam, K, res = capital_root(dp, mo; cur...)
        @test lam <= m + 0.001
        @test all(res.status.budget_resid[2:end] .< rtol)
        _, K, res = capital_root(dp, mo; phil = (s, t) -> 1.0, T = 20, cur...)
        @test maximum(abs.(K ./ K[:, 1] .- 1)) < 1e-8
        @test all(res.status.budget_resid[2:end] .< rtol)
        rn = run_dynamics(build(dp, mo), DynOptions(; n_periods = 20, cur...,
                                                   phil = (s, t) -> t == 3 ? 1.02 : 1.0))
        @test size(rn.agg, 1) == 20
        @test all(rn.status.budget_resid[2:end] .< rtol)
    end
    # the investment residual invests the extra output of a larger stock: capital reads 1.1452
    _, _, rx = capital_root(dp, ruleopts(trade = :mrio); indexation = :current,
                            current_residual = :investment)
    @test dominant_root(rx; cols = (:capital,)) > 1.01
    ph = (s, t) -> t == 3 ? 1.02 : 1.0
    mi, ma = build(dp, ruleopts(trade = :mrio)), build(dp, ruleopts(trade = :mrio))
    ri = run_dynamics(mi, DynOptions(; n_periods = 6, phil = ph, cur...))
    ra = run_dynamics(ma, DynOptions(; n_periods = 6, phil = ph, indexation = :current,
                                     current_residual = :auto))
    # separate builds agree to solver precision
    @test all(isapprox.(ri.agg.investment, ra.agg.investment; rtol = 1e-9))
    @test value(mi.m[:ANCW]) == value(ma.m[:ANCW]) == 1.0
    mn = ruleopts(trade = :mrio, price_anchor = :none)
    @test_throws r"current_residual = :index" run_dynamics(build(dp, mn),
        DynOptions(; n_periods = 2, cur...))
    rv = run_dynamics(build(dp, mn), DynOptions(; n_periods = 6, phil = ph, indexation = :current,
                                                current_residual = :investment))
    mw = build(dp, mn)
    rw = run_dynamics(mw, DynOptions(; n_periods = 6, phil = ph, indexation = :current,
                                     current_residual = :auto))
    @test all(isapprox.(rv.agg.investment, rw.agg.investment; rtol = 1e-9))
    @test !haskey(MPSGE.object_dict(mw.m), :ANC) || value(mw.m[:ANCW]) == 0.0
    @test_throws r"current_residual = :index" run_dynamics(build(dp, ruleopts(trade = :mrio)),
        DynOptions(n_periods = 2, current_residual = :index))
    # the anchor scale holds the consumer price, so :tc needs no consumption residual
    rt = run_dynamics(build(dp, ruleopts(trade = :mrio, fiscal = :balanced,
                                         fiscal_instrument = :tc)),
                      DynOptions(n_periods = 8, indexation = :current, phil = ph))
    @test nrow(rt.agg) == 8 && all(rt.status.budget_resid[2:end] .< rtol)
    @test_throws r"fiscal_instrument = :tc" run_dynamics(build(dp, ruleopts(trade = :mrio,
        fiscal = :balanced, fiscal_instrument = :tc, price_anchor = :none)),
        DynOptions(n_periods = 2, indexation = :current))
end

@testset "the debt nets the benchmark deficit at the period's consumer prices" begin
    dp = load_data(datadir("example_small"))
    R, R1 = length(dp.regions), dp.regions[1]
    eps = (r, t) -> (r == R1 && 2 <= t <= 3) ? 0.2 : 0.0
    D(b) = reshape(run_dynamics(build(dp, ModelOptions(public_agents = :regional)),
        dynoff(n_periods = 60, epsilon = eps, debt_deviation_basis = b)).regional.debt, R, :)
    dr, dn = D(:real), D(:nominal)
    g = sum(public_budgets(dp, resolve_options(dp, ModelOptions(public_agents = :regional))).g)
    # the flows return to base, so the real basis settles and the nominal one drifts with the level
    @test maximum(abs.(dr[:, 60] .- dr[:, 40])) < 1e-8 * g
    @test maximum(abs.(dn[:, 60] .- dn[:, 40])) > 1e-4 * g
    @test_throws unknown_value(:debt_deviation_basis, :nope) run_dynamics(
        build(dp, ModelOptions()), dynoff(n_periods = 2, debt_deviation_basis = :nope))
end

@testset "the debt's deficit basis resolves on the fiscal closure" begin
    b(o, v) = debt_deviation_basis_of(o, DynOptions(debt_deviation_basis = v))
    @test b(ModelOptions(fiscal = :balanced), :auto) === :nominal
    @test b(ModelOptions(), :auto) === :real
    @test b(ModelOptions(fiscal = :balanced), :real) === :real
    @test b(ModelOptions(), :nominal) === :nominal
    # a money-held deficit path nets its money benchmark without a pin
    au = (; debt_deviation_basis = :auto)
    dt = load_data(datadir("example_small"))
    D = 0.02 * dt.g0
    path = (r, t) -> dt.govdef0 + (t >= 2 ? D : 0.0)
    mt = build(dt, ModelOptions(fiscal = :balanced, fiscal_instrument = :ty))
    da(res) = res.regional.debt[res.regional.region .== dt.regions[1]]
    r0 = run_dynamics(mt, dynoff(; n_periods = 4, gdef_path = path, au...))
    reset_model!(mt)
    ri = run_dynamics(mt, dynoff(; n_periods = 4, gdef_path = path, debt_interest = 0.05, au...))
    @test da(r0)[2:4] ≈ [D, 2D, 3D] rtol = 1e-9
    @test da(ri)[2:4] ≈ [D, 2.05D, 1.05 * 2.05D + D] rtol = 1e-9
    reset_model!(mt)
    @test run_dynamics(mt, dynoff(n_periods = 4, gdef_path = path,
                                  debt_deviation_basis = :nominal)).regional.debt ==
          r0.regional.debt
    dp = load_data(datadir("example_small"))
    R, de = length(dp.regions), findfirst(==("RegionA"), dp.regions)
    mreg = build(dp, ModelOptions(trade = :mrio, public_agents = :regional, fiscal = :balanced,
                                  fiscal_tax_form = :additive, tax_incidence = :source_region))
    pbr = public_budgets(dp, mreg.opts)
    bench = Dict(r => pbr.gdef[k] - pbr.dg[k] for (k, r) in enumerate(dp.regions))
    Dr = 0.02 * pbr.g[de]
    rr = run_dynamics(mreg, dynoff(; n_periods = 3, debt_interest = 0.05, au...,
        gdef_path = (r, t) -> bench[r] + ((r == "RegionA" && t >= 2) ? Dr : 0.0)))
    @test rr.regional.debt[R + de] ≈ Dr rtol = 1e-9
    @test rr.regional.debt[2R + de] ≈ 2.05 * Dr rtol = 1e-9
    gb(; kw...) = (reset_model!(mreg); run_dynamics(mreg, dynoff(; n_periods = 3,
        debt_interest = 0.05, debt0 = 0.05 * dp.g0, au..., kw...)))
    ga, gg = gb(), gb(debt_interest_incidence = :government)
    @test gg.regional.debt ≈ ga.regional.debt ./ 1.05 .^ (ga.regional.period .- 1) rtol = 1e-9
    # under a deficit rule the basis stays real
    eps = (r, t) -> (r == dp.regions[1] && 2 <= t <= 3) ? 0.2 : 0.0
    Dd(v) = run_dynamics(build(dp, ModelOptions(public_agents = :regional)),
        dynoff(n_periods = 6, epsilon = eps, debt_deviation_basis = v)).regional.debt
    @test Dd(:auto) == Dd(:real)
    # a stock carrying the whole deficit nets no benchmark, so a basis there is inert
    for v in (:real, :nominal)
        @test_throws r"drop debt_deviation_basis" run_dynamics(build(dp, ModelOptions()),
            dynoff(n_periods = 2, debt_accumulation = :deficit, debt_deviation_basis = v))
    end
end

@testset "migration that moves nobody is noted; an elasticity or an inflow moves people" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions())
    sh = dynoff(n_periods = 3, migration = :flow,
                epsilon = (r, t) -> r == d.regions[1] && t >= 2 ? 0.05 : 0.0)
    moved(dy) = run_dynamics(deepcopy(mm), dy).regional.mig_scale
    still = test_warns(Regex("^migration = :flow moves nobody: mig_wage_elast and mig_ur_elast \
                              are zero over its pool, and mig_inflow is zero; give one a value, \
                              or set migration = :none\$")) do
        moved(sh)
    end
    @test all(==(1), still)
    for dy in (_with(sh; mig_wage_elast = 0.5), _with(sh; mig_ur_elast = 0.5),
               _with(sh; mig_inflow = (r, t) -> r == d.regions[2] ? 0.01 : 0.0))
        @test any(!=(1), test_warns(() -> moved(dy)))
    end
end


@testset "a polish tolerance counts its polishes in the status frame; without it no column" begin
    d = load_data(datadir("example_small"))
    sh = cons_shock(d; T = 3)
    pol(tl; o = ruleopts(), dy = sh) = run_dynamics(build(d, o), _with(dy; polish_tol = tl))
    a = run_dynamics(build(d, ruleopts()), sh)
    @test "polishes" ∉ names(a.status)
    # every solved solve is polished once, its count of solves unchanged: gdp moves 1.2e-14
    b = pol(1e-7)
    @test names(b.status) == [names(a.status); "polishes"]
    @test b.status.solves == a.status.solves && b.status.polishes == b.status.solves
    @test maximum(abs, b.agg.gdp .- a.agg.gdp) <= 1e-13
    # a polish PATH cannot reach keeps the lower residual: its own, 1.5e-8 against 1.63e-8
    miss =
        r"^period 1: a solve polished at polish_tol = 1\.0e-30 ends SLOW_PROGRESS at a residual of [\d.e-]+, under its first solution's [\d.e-]+, so the polished point is kept; raise polish_tol$"
    under =
        r"^polish_tol = 1\.0e-30 is under the rounding floor of 8\.97e-8 that the largest value the run reaches, 1\.01e8, leaves in the solve's residuals, so its polishes there fail; raise polish_tol to 8\.97e-8 or above$"
    c = test_warns(() -> pol(1e-30), miss, under; allow = AUTO_EMISSIONS)
    # the polish, the first solution put back and the polished point taken up again
    @test c.status.polishes == 3 .* c.status.solves
    @test !isequal(c.agg, a.agg) && isapprox(c.agg.gdp, a.agg.gdp; rtol = 1e-12)
    # a steered run's twin takes the column too, from the same option
    y = DynOptions(n_periods = 3, debt_feedback = :path, phil = (s, t) -> t == 2 ? 1.02 : 1.0,
                   polish_tol = 1e-7)
    mm = build(d, ModelOptions())
    dc = _start_run(mm, y; measured = measurements(build(d, ModelOptions()), y))
    foreach(t -> _period!(dc, t), 1:3)
    tw = dc.steer_twin[].stat
    @test names(tw)[end] == "polishes" == names(dc.stat)[end]
    @test dc.stat.polishes == dc.stat.solves && tw.polishes == tw.solves
    # under :kept the run and its twin polish only the solve each period keeps
    yk = _with(y; polish_scope = :kept)
    dk = _start_run(build(d, ModelOptions()), yk;
                    measured = measurements(build(d, ModelOptions()), yk))
    foreach(t -> _period!(dk, t), 1:3)
    @test dk.stat.solves == [1, 1, 4] && dk.stat.polishes == [1, 1, 1]
    @test dk.steer_twin[].stat.polishes == [1, 1, 1]
    # a kept polish PATH cannot reach keeps the lower residual too
    ck = test_warns(() -> pol(1e-30; dy = _with(sh; polish_scope = :kept)), miss, under;
                    allow = AUTO_EMISSIONS)
    @test ck.status.polishes == [3, 3, 3]
    @test isequal(ck.agg, c.agg) && isequal(ck.regional, c.regional) &&
          isequal(ck.sectoral, c.sectoral)
end

@testset "a failed polish warns which point is kept, and the polished one's residual" begin
    st(r) = PeriodStat(polish_tol = 1e-9, polish_miss = "SLOW_PROGRESS", polish_res = r)
    note(r) = (_polish_note((; polwarn = Ref(false)), (; ps = st(r), t = 2), (; ps = st(r))); 0)
    first =
        r"^period 2: a solve polished at polish_tol = 1\.0e-9 ends SLOW_PROGRESS, so its first solution is kept, here and wherever the run's polish does not lower the residual; raise polish_tol$"
    polished =
        r"^period 2: a solve polished at polish_tol = 1\.0e-9 ends SLOW_PROGRESS at a residual of 1\.5e-8, under its first solution's 1\.63e-8, so the polished point is kept; raise polish_tol$"
    test_warns(() -> note((NaN, NaN)), first)
    test_warns(() -> note((1.5e-8, 1.634e-8)), polished)
    # the twin's miss is the period's where the run's own polishes all solved
    tw = (; ps = st((1.5e-8, 1.634e-8)))
    pp = (; ps = PeriodStat(polish_tol = 1e-9), t = 2)
    test_warns(() -> _polish_note((; polwarn = Ref(false)), pp, tw), polished)
    @test pp.ps.polish_res == (1.5e-8, 1.634e-8)
    # once between the runs sharing a report
    @test test_warns(() -> _polish_note((; polwarn = Ref(true)), (; ps = st((NaN, NaN)), t = 2),
                                        tw)) === nothing
end

"Run with and without the bound frame, the other frames equal bit for bit; the run with it."
function bf_run(mm, dy; kw...)
    off = run_dynamics(deepcopy(mm), dy; kw...)
    on = run_dynamics(mm, dy; kw..., bounds = true)
    @test keys(off) == (:agg, :regional, :sectoral, :skill, :status)
    @test keys(on) == (keys(off)..., :bounds)
    @test all(k -> isequal(off[k], on[k]), keys(off))
    @test names(on.bounds) == ["period", "variable", "bound"] &&
          eltype.(eachcol(on.bounds)) == [Int, String, Symbol]
    return on
end
bf_periods(b, v, side = :lower) = sort(b.period[(b.variable .== v) .& (b.bound .== side)])

@testset "bounds = true records the floor's variable where unemployment sits on the floor" begin
    boom = dynoff(n_periods = 3, epsilon = (r, t) -> r == "RegionA" && t >= 2 ? -0.3 : 0.0)
    d = load_data(datadir("small_one_region"))
    r = bf_run(build(d, ModelOptions(ur_floor = 0.045)), boom)
    u = r.regional.unemployment
    @test u[2:3] == [0.045, 0.045] && u[1] > 0.045
    @test bf_periods(r.bounds, "UR[RegionA]") == findall(==(0.045), u) == [2, 3]
    @test "UR[RegionA]" ∉ r.bounds.variable[r.bounds.bound .== :upper]
    # by tier, a cell is on its floor in exactly the periods its reported rate equals it
    ds = load_data(datadir("example_small"))
    rs = bf_run(build(ds, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                       ur_floor = 0.045)), boom)
    sk = rs.skill
    at = Set((p, "URS[$g,$k]") for (p, g, k, x) in
             zip(sk.period, sk.region, sk.skill, sk.unemployment) if x == 0.045)
    on = Set((p, v) for (p, v) in zip(rs.bounds.period, rs.bounds.variable)
             if startswith(v, "URS["))
    @test on == at && !isempty(at) && length(at) < 2 * 3 * length(ds.skills)
end

@testset "bounds = true records an output cap and an ETS cap in the periods they bind" begin
    d = load_data(datadir("small_one_region"))
    n, s5 = length(d.sectors), d.sectors[5]
    # the cap binds in one period, its rationing tax off zero there and the variable not listed
    r = bf_run(build(d, ModelOptions(cap_sectors = :all)),
               dynoff(n_periods = 3, caps = (s, t) -> (s == s5 && t == 2) ? 0.9 : Inf))
    @test isapprox(r.sectoral.output[n + 5], 0.9; atol = 1e-6)
    @test r.bounds[startswith.(r.bounds.variable, r"cap:|RATION"), :] ==
          DataFrame(period = [2], variable = ["cap:output[$s5]"], bound = [:upper])
    # the auxiliary permit price sits on zero while the cap is slack and leaves it once it binds
    de = load_data(datadir("example_big"); profit_income = :auto)
    E, ne = sum(de.co2), length(de.sectors)
    re = bf_run(build(de, ModelOptions(trade = :mrio, carbon = :ets, ets_clearing = :auxiliary)),
                dynoff(n_periods = 4, ets_cap = t -> t >= 3 ? 0.97E : 2E))
    emis(t) = sum(re.sectoral.co2[(t - 1) * ne .+ (1:ne)])
    @test all(0.97E < emis(t) < 2E for t in 1:2) &&
          all(isapprox(emis(t), 0.97E; rtol = 1e-9) for t in 3:4)
    @test re.bounds[startswith.(re.bounds.variable, r"cap:|ETSP"), :] ==
          DataFrame(period = [3, 4], variable = "cap:emissions", bound = :upper)
end

"A run's slack record, each row's signed distance, and the frame's rows, by (period, name, side)."
function bf_signed(r)
    sl = metadata(r.bounds, "slack")
    φ = Dict((x.period, x.variable, x.bound) => x.slack - x.multiplier - x.switch
             for x in eachrow(sl))
    return sl, φ, Set(zip(r.bounds.period, r.bounds.variable, r.bounds.bound))
end

@testset "bounds = true keeps each cap's and rate's slack and multiplier, signed at its flag" begin
    boom = dynoff(n_periods = 3, epsilon = (r, t) -> r == "RegionA" && t >= 2 ? -0.3 : 0.0)
    d = load_data(datadir("small_one_region"))
    r = bf_run(build(d, ModelOptions(ur_floor = 0.045)), boom)
    sl, φ, on = bf_signed(r)
    u = sl[(sl.variable .== "UR[RegionA]") .& (sl.bound .== :lower), :]
    # the rate's distance to its floor; on it, the wage curve's excess over the wage
    @test u.period == 1:3 && isapprox(u.slack, r.regional.unemployment .- 0.045; atol = 1e-12)
    @test all(==(0), u.slack[2:3]) && all(>(0), u.multiplier[2:3]) && u.slack[1] > 0
    @test all(k -> (φ[k] < 0) == (k in on), keys(φ))
    # each permit cap of the auxiliary clearing: cap less emissions over its base, its price
    de = load_data(datadir("example_small"))
    E = sum(de.co2)
    mb(; kw...) = test_warns(() -> build(de, ModelOptions(; carbon = :ets,
                                                           ets_clearing = :auxiliary, kw...));
                             allow = AUTO_EMISSIONS)
    re = bf_run(mb(),
                dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 0.97E : 10E))
    sl, φ, on = bf_signed(re)
    c = sl[sl.variable .== "cap:emissions", :]
    @test c.period == [2, 3] && all(isapprox.(c.slack, 0.0; atol = 1e-9)) &&
          all(>(0), c.multiplier) && all(==(-BOUND_ATOL), c.switch)
    @test all(k -> (φ[k] < 0) == (k in on), keys(φ))
    S = de.sectors
    ind = [s for s in S if !startswith(s, "RoW") && occursin(r":g[23]$", s)]
    oth = filter(s -> !startswith(s, "RoW") && !(s in ind), S)
    base(n) = sum(de.co2[indexin(n == "a" ? ind : oth, S)])
    segs = [EtsSegment("a"; sectors = ind), EtsSegment("b"; sectors = oth)]
    rg = run_dynamics(mb(; ets_segments = segs),
                      dynoff(n_periods = 3, ets_segment_cap = (n, t) ->
                                 (t >= 2 && n == "a" ? 0.97 : 10) * base(n)); bounds = true)
    sl, φ, on = bf_signed(rg)
    g = sl[startswith.(sl.variable, "cap:emissions["), :]
    @test sort(unique(g.variable)) == ["cap:emissions[a]", "cap:emissions[b]"]
    a, b = g[g.variable .== "cap:emissions[a]", :], g[g.variable .== "cap:emissions[b]", :]
    @test all(>(0), a.multiplier) && all(==(0), b.multiplier) && all(>(0), b.slack)
    @test all(k -> (φ[k] < 0) == (k in on), keys(φ))
    # a limit the run applies itself: its distance, no multiplier, switching at zero
    mc = build(de, ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5))
    dg = dynoff(n_periods = 4, labour_reallocation = :partial, hire_speed = 0.3,
                fire_speed = 0.5, phil = (s, t) -> 1 + 0.01 * (findfirst(==(s), S) % 4) * (t - 1))
    sl, φ, on = bf_signed(run_dynamics(mc, dg; bounds = true))
    gp = sl[startswith.(sl.variable, "sign:labour_gap"), :]
    # measured: ten sectors' gaps below zero in periods 2 and 3
    @test count(<(0), gp.slack) == 20 && all(==(0), gp.multiplier) && all(==(0), gp.switch)
    @test all(k -> (φ[k] < 0) == (k in on), keys(φ))
end

@testset "bounds = true records the periods a truncated run completed" begin
    d = load_data(datadir("small_one_region"))
    dy = dynoff(n_periods = 3, pwm = (s, t) -> t >= 2 ? 1.2 : 1.0, solve_continuation = :none)
    r = test_warns(() -> bf_run(build(d, ModelOptions()), dy),
                   r"^period 2: [A-Z_]+; trajectory truncated at period 1$")
    @test nrow(r.agg) == 1 && nrow(r.bounds) > 0 && unique(r.bounds.period) == [1]
end

@testset "bounds = true records the same rows on a replayed record; no copy or twin records" begin
    de = load_data(datadir("small_open"))
    ys = DynOptions(n_periods = 4, phil = (s, t) -> t >= 2 ? 1.02 : 1.0, debt_feedback = :path)
    rs = bf_run(build(de, ModelOptions()), ys)
    ms = measurements(build(de, ModelOptions()), ys)
    rec = merge(ms, (; record = run_record(rs, ms)))
    rr = bf_run(build(de, ModelOptions()), ys; measured = rec)
    @test nrow(rs.bounds) > 0 && rr.bounds == rs.bounds
    dc = _start_run(build(de, ModelOptions()), ys; measured = ms, bounds = true)
    @test dc.onbound isa DataFrame && dc.steer_twin[].onbound === nothing
end

"Step a run with the bound frame period by period, `f(dc, t)` read after each; the rows and reads."
function bf_steps(f, mm, dy)
    dc = _start_run(mm, dy; bounds = true)
    reads = [(_period!(dc, t); f(dc, t)) for t in 1:dy.n_periods]
    return dc.onbound, reads
end
bf_rows(b, v) = sort(b.period[b.variable .== v])

@testset "bounds = true records the secant's binding permit cap as the auxiliary's" begin
    de = load_data(datadir("example_big"); profit_income = :auto)
    E = sum(de.co2)
    dy = dynoff(n_periods = 5, ets_cap = t -> 3 <= t <= 4 ? 0.97E : 2E)
    go(m) = bf_run(build(de, ModelOptions(trade = :mrio, carbon = :ets, ets_clearing = m)), dy)
    rs, ra = go(:secant), go(:auxiliary)
    @test bf_periods(rs.bounds, "cap:emissions", :upper) ==
          bf_periods(ra.bounds, "cap:emissions", :upper) == [3, 4]
    @test "ETSP" ∉ rs.bounds.variable && "ETSP" ∉ ra.bounds.variable
end

@testset "bounds = true records the bound the ETS clearing leaves, not the first solve's" begin
    de = load_data(datadir("example_big"); profit_income = :auto)
    E, ne = sum(de.co2), length(de.sectors)
    # the largest emitter capped at 0.97, between its output priced (0.94) and unpriced (one)
    j = argmax(de.co2)
    s = de.sectors[j]
    o = ModelOptions(trade = :mrio, carbon = :ets, cap_sectors = [s])
    caps = (x, t) -> x == s && t == 2 ? 0.97 : Inf
    # unpriced, as the period's first solve is, the cap binds; priced, output falls below it
    r0 = bf_run(build(de, o), dynoff(; n_periods = 2, caps))
    @test isapprox(r0.sectoral.output[ne + j], 0.97; atol = 1e-6)
    @test bf_rows(r0.bounds, "cap:output[$s]") == [2] && "RATION[$s]" ∉ r0.bounds.variable
    r = bf_run(build(de, o), dynoff(; n_periods = 2, caps, ets_cap = t -> t >= 2 ? 0.97E : 2E))
    @test r.sectoral.output[ne + j] < 0.95 && r.status.solves[2] > 1
    @test isempty(bf_rows(r.bounds, "cap:output[$s]"))
end

@testset "bounds = true records the consumption rule's capacity clip" begin
    d = load_data(datadir("example_small"))
    bust = (; n_periods = 5, xi = (r, t) -> 2 <= t <= 3 ? 0.5 : 1.0)
    rc = bf_run(build(d, ruleopts()), dynoff(; bust...))
    rf = bf_run(build(d, ruleopts()), dynoff(; bust..., consumption_clip = :floor_only))
    # the clip moves the run from the first period it acts, and nothing before
    first_moved = findfirst(t -> rc.agg[t, :consumption] != rf.agg[t, :consumption], 1:5)
    @test all(bf_rows(rc.bounds, "clip:consumption[$r]") == [2, 3] for r in d.regions)
    @test first_moved == 2
    @test !any(startswith.(rf.bounds.variable, "clip:"))
    @test all(==(:upper), rc.bounds.bound[startswith.(rc.bounds.variable, "clip:")])
end

@testset "bounds = true records the investment scale's growth cap and its target's floor" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ruleopts(trade = :mrio, public_agents = :regional, investment_pool = :regional))
    dy(e) = dynoff(n_periods = 5, epsilon = (r, t) -> 2 <= t <= 3 ? e : 0.0,
                   investment_closure = :keynesian, investment_adj_speed = 0.5,
                   investment_savings_ema = 0.5, investment_scale_growth_cap = 0.01)
    # a saving surge runs the scale into its cap of one per cent a period
    b, isc = bf_steps((dc, t) -> copy(dc.inv_scale_prev), deepcopy(mm), dy(0.2))
    for p in eachindex(isc[1])
        at = [t for t in 2:5 if isc[t][p] == isc[t - 1][p] * 1.01]
        @test bf_rows(b, "cap:investment_scale[$p]") == at
    end
    @test !isempty(bf_rows(b, "cap:investment_scale[2]"))
    # a saving fall takes a pool's average saving below zero, and its target to its floor
    b, ema = bf_steps((dc, t) -> dc.pool_live .* dc.savings_ema, deepcopy(mm), dy(-0.2))
    for p in eachindex(ema[1])
        @test bf_rows(b, "floor:investment_target[$p]") == [t for t in 1:5 if ema[t][p] < 0]
    end
    @test !isempty(bf_rows(b, "floor:investment_target[2]"))
end

@testset "bounds = true records the sector labour drift's side of its kink" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5))
    dy = dynoff(n_periods = 5, labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5,
                phil = (s, t) -> (s == d.sectors[1] && 2 <= t <= 3) ? 1.2 : 1.0)
    # the gap each sector drifts on, where its hire and fire speeds differ
    gap(dc, j) = dc.hs[j] == dc.fs[j] ? nothing : _sector_gap(dc, d.regions[d.region_of[j]], j)
    b, g = bf_steps((dc, t) -> [gap(dc, j) for j in eachindex(d.sectors)], mm, dy)
    neg(x) = x !== nothing && x < 0
    for (j, s) in enumerate(d.sectors)
        @test bf_rows(b, "sign:labour_gap[$s]") == [t for t in 1:4 if neg(g[t][j])]
    end
    @test any(x -> x !== nothing && x > 0, reduce(vcat, g))
end

@testset "bounds = true records the capacity clip where the rule's value exceeds capacity" begin
    d = load_data(datadir("example_small"))
    dy = dynoff(n_periods = 5, xi = (r, t) -> 2 <= t <= 3 ? 0.5 : 1.0)
    share(x) = _with(dy; consumption_clip = :share, constrained_share = x)
    # the rule's target at the carrier's state under `dyv`; capacity is all of it consumed
    rule(dc, ri, r, t, dyv) = muellbauer(d, dyv, r, t, get(dc.Cpre, r, 0.0), get(dc.Yinc, r, 0.0),
        get(dc.wealth, r, 0.0); ty0 = dc.tyb[ri], dc.tyd, sc = dc.sc[ri], scp = dc.scp[ri],
        lag = dc.lagr[ri])[2]
    # the run's target (the frame's consumption is gross spending, so the carrier's is read)
    read(dc, t) = [(c = dc.C[r], rule = rule(dc, ri, r, t, dy),
                    cap = rule(dc, ri, r, t, share(1.0)), un = rule(dc, ri, r, t, share(0.0)))
                   for (ri, r) in enumerate(d.regions)]
    b, v = bf_steps(read, build(d, ruleopts()), dy)
    for (ri, r) in enumerate(d.regions)
        over = [t for t in 1:5 if v[t][ri].un > v[t][ri].cap]
        @test !isempty(over) && bf_rows(b, "clip:consumption[$r]") == over
        @test all(v[t][ri].c == v[t][ri].rule for t in 1:5)
        @test all(v[t][ri].c == v[t][ri].cap < v[t][ri].un for t in over)
    end
    @test all(==(:upper), b.bound[startswith.(b.variable, "clip:consumption")])
end

@testset "the rule's limits note their side, and kinks = nothing returns the same value" begin
    d = load_data(datadir("example_small"))
    r, bh, s, nu = d.regions[1], d.bhi_r[1], d.sav_rate_r[1], d.nu_r[1]
    bct = sum(d.cons0[:, 1])
    ex, sc = DynOptions(), DynOptions(closure = :scarred)
    function mb(dy; C = bct, Y = bh, kw...)
        k = Dict{String,Symbol}()
        v = muellbauer(d, dy, r, 2, C, Y; kinks = k, kw...)
        @test v == muellbauer(d, dy, r, 2, C, Y; kw...)
        return k, v[2]
    end
    n(q) = "floor:$q[$r]"
    @test isempty(mb(ex)[1]) && isempty(mb(sc)[1])
    # each floor alone moved; beyond it the target no longer moves with the input
    k, v = mb(sc; Y = -1e12)
    @test k[n("signal")] === :lower && v == mb(sc; Y = -2e12)[2]
    k, v = mb(ex; extra_spill = -1e12)
    @test k[n("capacity")] === :lower && !haskey(k, n("signal")) &&
          v == mb(ex; extra_spill = -2e12)[2]
    k, v = mb(DynOptions(xi = (r, t) -> 0.0))
    @test k[n("expected_capacity")] === :lower && v == mb(DynOptions(xi = (r, t) -> -1.0))[2]
    k, v = mb(sc; C = 0.0)
    @test k[n("habit")] === :lower && !haskey(k, n("signal")) && v == mb(sc; C = -1.0)[2]
    k, v = mb(DynOptions(closure = :scarred, xi = (r, t) -> 1e-6))
    @test k[n("expected_signal")] === :lower && !haskey(k, n("expected_capacity")) &&
          v == mb(DynOptions(closure = :scarred, xi = (r, t) -> 1e-7))[2]
    # capacity a millionth of the signal: under its floor, and the consumption floor capped by it
    k, v = mb(ex; extra_spill = -bh * (1 - 1e-6))
    @test k[n("current_signal")] === :lower && k["cap:consumption_floor[$r]"] === :upper &&
          !haskey(k, n("capacity"))
    @test v ≈ (1 - s) * (1 - nu) * bh * 1e-6 rtol = 1e-6
    # the tax rate capped below one
    k = Dict{String,Symbol}()
    @test _income_tax_rate(d, ex, 1, 0.2, 0.9; kinks = k) == INCOME_TAX_CAP ==
          _income_tax_rate(d, ex, 1, 0.2, 0.9)
    @test k == Dict("cap:income_tax[$r]" => :upper)
    k = Dict{String,Symbol}()
    @test _income_tax_rate(d, ex, 1, 0.2, 0.1; kinks = k) == 0.2 + 0.1 && isempty(k)
    # the wage wedge reads the capped rate
    mw = build(d, ruleopts(labour = LabourClosure(beta = 0, sigma = 1, wedge = :income_tax),
                           income_tax = 0.2))
    for (x, ty) in ((0.9, INCOME_TAX_CAP), (0.1, 0.2 + 0.1))
        k = Dict{String,Symbol}()
        _set_wedge!(mw, ex, 1, 0.2, x; kinks = k)
        @test value(mw.m[:TAXW][r]) == (1 - ty) / (1 - 0.2)
        @test k == (x == 0.9 ? Dict("cap:income_tax[$r]" => :upper) : Dict{String,Symbol}())
        _set_wedge!(mw, ex, 1, 0.2, x)
        @test value(mw.m[:TAXW][r]) == (1 - ty) / (1 - 0.2)
    end
    # rule income floored above zero where the levy outruns it
    mm = build(d, ruleopts())
    run_dynamics(mm, dynoff(n_periods = 1))
    k = Dict{String,Symbol}()
    y = rule_income(mm, r, ex; ctax = 1e15, kinks = k)
    @test y[1] == 1e-9 && y == rule_income(mm, r, ex; ctax = 1e15)
    @test k == Dict("floor:rule_income[$r]" => :lower)
    k = Dict{String,Symbol}()
    @test rule_income(mm, r, ex; kinks = k)[1] > 1e-9 && isempty(k)
end

@testset "each limit's record: a finite distance, positive inside, negative beyond its bound" begin
    d = load_data(datadir("example_small"))
    r, bh = d.regions[1], d.bhi_r[1]
    bct = sum(d.cons0[:, 1])
    ex, sc = DynOptions(), DynOptions(closure = :scarred)
    function mk(dy; C = bct, Y = bh, kw...)
        k = _Kinks()
        muellbauer(d, dy, r, 2, C, Y; kinks = k, kw...)
        return k
    end
    # inside: its distance only; beyond: flagged on the side its distance names
    function across(n, inside, beyond)
        a, b = inside.d[n], beyond.d[n]
        @test isfinite(a[2]) && a[2] > 0 && get(inside, n, nothing) === nothing
        @test isfinite(b[2]) && b[2] < 0 && get(beyond, n, nothing) === b[1]
    end
    n(q) = "floor:$q[$r]"
    xs(x) = DynOptions(closure = :scarred, xi = (_, _) -> x)
    across(n("signal"), mk(sc), mk(sc; Y = -1e12))
    across(n("capacity"), mk(ex), mk(ex; extra_spill = -1e12))
    across(n("expected_capacity"), mk(ex), mk(DynOptions(xi = (_, _) -> 0.0)))
    across(n("habit"), mk(sc), mk(sc; C = 0.0))
    across(n("expected_signal"), mk(sc), mk(xs(1e-6)))
    across(n("current_signal"), mk(ex), mk(ex; extra_spill = -bh * (1 - 1e-6)))
    across("cap:consumption_floor[$r]", mk(ex), mk(ex; extra_spill = -bh * (1 - 1e-6)))
    # the tax rate's cap
    tx(x) = (k = _Kinks(); _income_tax_rate(d, ex, 1, 0.2, x; kinks = k); k)
    across("cap:income_tax[$r]", tx(0.1), tx(0.9))
    # rule income's floor
    mm = build(d, ruleopts())
    run_dynamics(mm, dynoff(n_periods = 1))
    ri(; kw...) = (k = _Kinks(); rule_income(mm, r, ex; kinks = k, kw...); k)
    across(n("rule_income"), ri(), ri(ctax = 1e15))
    # the record's floors at 1e-9 on incomes, capital and rentals, through the helpers they call
    fl(q, x) = (c = _Carrier((; kinks = _Kinks())); _floored(c, x, 1e-9, q, r); c.kinks)
    for q in ("reported_taxed_income", "capital", "mean_rental", "rental_weights",
              "return_ratio")
        across(n(q), fl(q, 1.0), fl(q, 0.0))
    end
    tf(x) = (c = _Carrier((; kinks = _Kinks())); _taxed!(c, r, x); c.kinks)
    across(n("taxed_income"), tf(1.0), tf(0.0))
end

@testset "bounds = true records the sign of the anchored financing shares' change" begin
    d = load_data(datadir("example_small"))
    o = ModelOptions(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                     tax_incidence = :source_region, new_capital_ownership = :saving)
    dy = DynOptions(n_periods = 6, capital_accum = true, nfa_basis = :current_account,
                    phil = (s, t) -> t == 3 ? 1.02 : 1.0)
    dc = _start_run(build(d, o), dy; bounds = true)
    (; R, member, pool_of, inv_regional) = dc
    dl = Vector{Float64}[]
    for t in 1:6
        # each pool's financing shares on last period's positive saving, less the reference
        sv = copy(dc.savn_prev)
        _period!(dc, t)
        fw = inv_regional ? ones(R) : [member[ri] ? max(sv[ri], 0.0) : 0.0 for ri in 1:R]
        fsum = [sum(fw[x] for x in 1:R if pool_of(x) == pool_of(ri)) for ri in 1:R]
        push!(dl, [fsum[ri] > 0 ? fw[ri] / fsum[ri] : 0.0 for ri in 1:R] .- dc.fs0)
    end
    b = dc.onbound
    for (ri, r) in enumerate(d.regions)
        @test bf_rows(b, "sign:share_change[$r]") == [t for t in 1:6 if dl[t][ri] < 0]
    end
    @test count(startswith.(b.variable, "sign:share_change")) > 0 &&
          all(==(:lower), b.bound[startswith.(b.variable, "sign:share_change")])
end

@testset "bounds = true records a chained volume whose link is replaced" begin
    db = load_data(datadir("example_big"))
    dy = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
                phil = (s, t) -> t >= 2 && startswith(s, db.regions[1] * ":") ? 0.95 : 1.0,
                sector_accounts = true, gdp_index = :chained)
    coke = "RegionC:Coke oven and petroleum refinery"
    nan = Regex("^period 2: the sector accounts of $coke were not positive at last period's " *
                "own prices, so their volumes are NaN from here on; use gdp_index = :fixed_base\$")
    b, nom = test_warns(nan) do
        bf_steps((dc, t) -> (copy(dc.schain.van), copy(dc.schain.gon)), build(db, ModelOptions()),
                 dy)
    end
    # a link is the ratio where last period's output and value added are positive, beyond noise
    ratio(t, j) = let (va, go) = nom[t - 1]
        go[j] > 0 && va[j] > 1e-9 * go[j]
    end
    for (j, s) in enumerate(db.sectors)
        @test bf_rows(b, "clip:chain_link[$s]") == [t for t in 2:4 if !ratio(t, j)]
    end
    @test bf_rows(b, "clip:chain_link[$coke]") == [2, 3, 4]
    @test all(==(:lower), b.bound[startswith.(b.variable, "clip:chain_link")])
end

@testset "bounds = true records the spent duty stopped at its step cap" begin
    d = load_data(datadir("example_small"))
    o = ModelOptions(armington = :cell, tariff = Dict(("RegionB:g3", "RegionA") => 0.1),
                     deficit_closure = :real)
    # period one up to its seeded duty, at the least tolerance, which the default cap reaches
    function seeded(cap)
        dy = dynoff(n_periods = 2, current_rtol = nextfloat(0.0))
        dc = _start_run(build(d, o), dy; bounds = true)
        pp = _Carrier((; t = 1, ps = PeriodStat(polish_tol = NaN)))
        b = _neutral(dc)
        _set_scale!(dc, 1)
        _nfa_ref!(dc, 1)
        _drive_policy!(dc, pp)
        _shocked_first!(dc, pp, b)
        st = _seed_duty!(dc, pp, _solve_period!(dc, pp); cap)
        return dc.kinks, st
    end
    stop = r"^period 1: spent duty not converged, residual \S+ against current_rtol 5\.0e-324$"
    k, st = test_warns(() -> seeded(2), stop; allow = (AUTO_EMISSIONS[1],))
    @test k == Dict("steps:spent_duty" => :upper) && _solved(st)
    k, st = test_warns(() -> seeded(BUDGET_MAX_ITER); allow = (AUTO_EMISSIONS[1],))
    @test isempty(k) && _solved(st)
end

@testset "a finite output cap above the build's slack of ten is set as given" begin
    d = load_data(datadir("small_one_region"))
    mm = build(d, ModelOptions(cap_sectors = :all))
    dy = dynoff(n_periods = 3, phil = (s, t) -> t >= 2 ? 1.05 : 1.0)
    r0 = run_dynamics(deepcopy(mm), dy)
    r = run_dynamics(mm, _with(dy; caps = (s, t) -> 50.0))
    @test all(value(mm.m[:XCAP][s]) == 50.0 for s in d.sectors)
    @test all(k -> isequal(r0[k], r[k]), keys(r0))
end

@testset "a table whose largest value floors the solve at PATH's tolerance: refused at build" begin
    o = ModelOptions(skills = true, baseline_scale = true)
    # example_small's largest value is 1.01e8 at scale one; at 0.01 the residuals stall at 4e-6
    d = load_data(datadir("example_small"); scale = 0.01)
    refusal =
        r"^the table's largest value, 1\.01e10, leaves a rounding floor of up to 8\.97e-6 in the solve's residuals, at or above PATH's convergence tolerance 1\.0e-6; load the table with scale = 1\.0, which leaves room for tenfold growth$"
    @test_throws refusal build(d, o)
    # just under the threshold, 1.10e9 against 1.13e9, the table builds and its runs solve
    m = maximum(abs, load_data(datadir("example_small")).x0)
    du = load_data(datadir("example_small"); scale = m / 1.1e9)
    @test _round_floor(maximum(abs, du.x0)) < PATH_DEFAULT_TOLERANCE <
          _round_floor(maximum(abs, du.x0) * 1.03)
    r = run_dynamics(build(du, o), dynoff(n_periods = 3,
                     phil = (k, t) -> startswith(k, "RegionA") && t >= 2 ? 1 + 1e-5 : 1.0))
    @test nrow(r.agg) == 3 && all(==("LOCALLY_SOLVED"), r.status.status)
end

@testset "a run whose scale indices floor the solve at PATH's tolerance is refused at start" begin
    d = load_data(datadir("example_small"))
    o = ModelOptions(baseline_scale = true)
    grow(T) = (f = (r, t) -> 1.8^(t - 1);
               dynoff(n_periods = T, lref = f, scale = f, scale_pop = f, kref = f,
                      scale_external = t -> 1.8^(t - 1)))
    # five periods reach 1.06e9, under the threshold; a sixth takes it to 1.91e9
    @test _check_run_units(build(d, o), grow(5), :main) === nothing
    r = argmax(_largest(d))
    big = Regex("^period 6's scale index 18\\.9 takes $(d.regions[r])'s largest table value to " *
                "1\\.91e9, which leaves a rounding floor of up to 1\\.7e-6 in the solve's " *
                "residuals, at or above PATH's convergence tolerance 1\\.0e-6; load the table " *
                "with scale = 10\\.0\$")
    @test_throws big run_dynamics(build(d, o), grow(6))
    # at the scale it names the run solves
    res = run_dynamics(build(load_data(datadir("example_small"); scale = 10.0), o), grow(6))
    @test nrow(res.agg) == 6 && all(==("LOCALLY_SOLVED"), res.status.status)
end

@testset "a polish under the rounding floor is warned at the run's start, and none above it" begin
    d = load_data(datadir("example_small"))
    sh = cons_shock(d; T = 3)
    pol(tl) = run_dynamics(build(d, ruleopts()), _with(sh; polish_tol = tl))
    # the floor is 4 eps of 1.01e8, 8.97e-8: at 1e-9 the start warns and the polishes stall
    start =
        r"^polish_tol = 1\.0e-9 is under the rounding floor of 8\.97e-8 that the largest value the run reaches, 1\.01e8, leaves in the solve's residuals, so its polishes there fail; raise polish_tol, or load the table with scale = 100\.0$"
    miss =
        r"^period 1: a solve polished at polish_tol = 1\.0e-9 ends SLOW_PROGRESS at a residual of [\d.e-]+, under its first solution's [\d.e-]+, so the polished point is kept; raise polish_tol$"
    c = test_warns(() -> pol(1e-9), start, miss; allow = AUTO_EMISSIONS)
    @test c.status.polishes == 3 .* c.status.solves
    # at 1e-7 every polish succeeds, and nothing is warned
    b = test_warns(() -> pol(1e-7); allow = AUTO_EMISSIONS)
    @test b.status.polishes == b.status.solves
end

@testset "the polish floor warned is the rounding floor the run's units are refused at" begin
    d = load_data(datadir("example_small"))
    mm, sh = build(d, ruleopts()), cons_shock(d; T = 3)
    f = _round_floor(first(_largest_run(mm, sh)))
    note(p) = _polish_floor_note(mm, _with(sh; polish_tol = p))
    # under 4 eps of the reach, as above 0.47 eps of it, the start warns and names a scale
    under =
        r"^polish_tol = \S+ is under the rounding floor of 8\.97e-8 that the largest value the run reaches, 1\.01e8, leaves in the solve's residuals, so its polishes there fail; raise polish_tol, or load the table with scale = 10\.0$"
    for p in (0.99f, 0.2f)
        @test test_warns(() -> note(p), under) === true
    end
    @test test_warns(() -> note(f)) === false && test_warns(() -> note(1.01f)) === false
end

@testset "a run muted on the polish floor warns nothing of it and runs as the unmuted one" begin
    d = load_data(datadir("example_small"))
    dy = _with(cons_shock(d; T = 3); polish_tol = 1e-9)
    under =
        r"^polish_tol = 1\.0e-9 is under the rounding floor of 8\.97e-8 that the largest value the run reaches, 1\.01e8, leaves in the solve's residuals, so its polishes there fail; raise polish_tol, or load the table with scale = 100\.0$"
    miss =
        r"^period 1: a solve polished at polish_tol = 1\.0e-9 ends SLOW_PROGRESS at a residual of [\d.e-]+, under its first solution's [\d.e-]+, so the polished point is kept; raise polish_tol$"
    u = test_warns(() -> run_dynamics(build(d, ruleopts()), dy), under, miss;
                   allow = AUTO_EMISSIONS)
    m = test_warns(() -> _polish_muted(() -> run_dynamics(build(d, ruleopts()), dy)), miss;
                   allow = AUTO_EMISSIONS)
    @test keys(m) == keys(u) && all(k -> isequal(u[k], m[k]), keys(u))
    # the caller's one warning, for the reach it gives, and none muted
    mm = build(d, ruleopts())
    @test test_warns(() -> _polish_floor_note(mm, dy), under) === true
    @test test_warns(() -> _polish_muted(() -> _polish_floor_note(mm, dy))) === false
    @test _largest_run(mm, dy) == (maximum(abs, d.x0), 1, d.regions[argmax(_largest(d))], 1.0)
end

@testset "the lever's investment part adds to every investment rule: $inc" for inc in (
        :investment, 0.5)
    d = load_data(datadir("example_small"))
    cp = 0.25 * 0.25 / maximum(d.co2 ./ d.x0)
    o = ModelOptions(public_agents = :regional, baseline_scale = true, carbon = :tax,
                     external = fixed_foreign_savings(scope = :regional, incidence = inc))
    th = lever_shares(d, o)
    pbi = public_budgets(d, o).i
    for kw in ((;), (investment_closure = :keynesian,), (investment_closure = :returns,),
               (investment_allocation = :returns,), (capital_accum = true,))
        mm = build(d, o)
        r = run_dynamics(mm, dynoff(; n_periods = 3, report_detail = :extended,
                                    carbon_price = (s, t) -> t >= 2 ? cp : 0.0, kw...))
        @test nrow(r.agg) == 3
        M, g = mm.m, r.regional[r.regional.period .== 3, :]
        fa = value(M[:FSAV]["RegionA"])
        # measured: RegionA's lever 2.96e5 to 3.97e5, its budgets met to 1.7e-16 of it
        @test fa < -2.5e5
        @test abs(value(M[:INVEST]["RegionA"]) - value(M[:IBUD]["RegionA"]) - th[1] * fa) <=
              1e-13 * abs(fa)
        @test maximum(g.cpi) - minimum(g.cpi) <= 1e-14
        # the activity, and so the capital it builds, is what the budget and lever buy
        @test g.investment_volume[1] ≈ value(M[:INVEST]["RegionA"]) /
                                       (value(M[:PINV]["RegionA"]) * pbi[1]) rtol = 1e-13
    end
end

"Each region's new equity claims less its own new capital, at its investor's price, less its flow."
function equity_gap(dc, ow0, K0, t)
    (; R, Rg, ownw, K, depr, kgrow, kcar, kbase, M) = dc
    n = zeros(R, R)
    for x in 1:R
        den = (1 + kgrow[x]) * K[Rg[x]] / kcar[x]
        n[:, x] .= (ownw[:, x] .* den .- (1 - _perreg(depr, x)) * K0[Rg[x]] .* ow0[:, x]) .*
                   value(M[:PINV][Rg[x]]) .* kbase[x]
    end
    eq = dc.reg[dc.reg.period .== t, :equity_flow]
    return [sum(n[ri, :]) - sum(n[:, ri]) for ri in 1:R] .- eq, eq
end

@testset "what the investor's part buys is owned in debt or in equity, and both close" begin
    d = load_data(datadir("example_small"))
    cp = 0.25 * 0.25 / maximum(d.co2 ./ d.x0)
    flows = Dict()
    for (inc, fin) in ((:household, :debt), (:investment, :debt), (:investment, :equity),
                       (0.5, :debt), (0.5, :equity))
        o = ModelOptions(trade = :mrio, public_agents = :regional, tax_incidence = :source_region,
                         carbon = :tax, new_capital_ownership = :saving,
                         new_capital_financing = :saving_share,
                         external = fixed_foreign_savings(scope = :regional, incidence = inc,
                                                          financing = fin))
        mm = build(d, o)
        dc = _start_run(mm, dynoff(n_periods = 4, capital_accum = true, report_detail = :extended,
                                   nfa_basis = :current_account,
                                   carbon_price = (s, t) -> t >= 2 ? cp : 0.0))
        worst, scale = 0.0, 0.0
        for t in 1:4
            ow0, K0 = copy(dc.ownw), copy(dc.K)
            @test _period!(dc, t)
            g, eq = equity_gap(dc, ow0, K0, t)
            worst, scale = max(worst, maximum(abs, g)), max(scale, maximum(abs, eq))
        end
        # the claims each region gains net are what it pays for them: 7.5e-9 on flows of 9.3e5
        @test worst <= 1e-13 * scale
        flows[(inc, fin)] = scale
    end
    # equity sells the lever's capital to the pool's savers: flows of 9.3e5 against 3.8e5
    @test flows[(:investment, :equity)] > 2 * flows[(:investment, :debt)]
    @test flows[(0.5, :equity)] > flows[(0.5, :debt)]
end

@testset "an outflow booked as debt stops where it leaves its host a negative stake" begin
    d = load_data(datadir("example_small"))
    cp = 0.25 * 0.25 / maximum(d.co2 ./ d.x0)
    re =
    r"^period 4: under external financing = :debt the new capital of RegionA leaves RegionA a share of (\S+) in it; external financing = :equity or a smaller shock avoids it$"
    run(h, fin) = run_dynamics(build(d, ModelOptions(public_agents = :regional,
        baseline_scale = true, carbon = :tax, new_capital_ownership = :saving,
        capital_ownership = [h 0 0; (1 - h) / 2 1 0; (1 - h) / 2 0 1],
        external = fixed_foreign_savings(scope = :regional, incidence = :investment,
                                         financing = fin))),
        dynoff(n_periods = 4, capital_accum = true, carbon_price = (s, t) -> t >= 2 ? cp : 0.0))
    # RegionA lends 3.6e5 to 4.1e5 abroad; its own stake of 0.2 falls to 0.149 and holds
    @test nrow(run(0.2, :debt).agg) == 4
    # from 0.05 it would reach -0.0118 in period 4
    e = try run(0.05, :debt); nothing catch x; x end
    m = e isa RunStop ? match(re, e.msg) : nothing
    @test m !== nothing && parse(Float64, m[1]) < 0
    # in equity the outflow buys no stake of its host's, and the run holds
    @test nrow(run(0.05, :equity).agg) == 4
end

@testset "a share of a base holds in any money unit; a take on no base is refused" begin
    @test _per_base(3.0, 2.0, "x") == 1.5 && _per_base(1e-12, 2e-12, "x") == 0.5
    @test _per_base(-0.0, 0.0, "x") === -0.0 && _per_base(0.0, -1.0, "x") === 0.0
    @test isnan(_per_base(1.0, NaN, "x"))
    @test_throws "the take is 1.0 on a base of 0.0, which holds no rate in any unit; give the \
        base in the table, or a table that puts nothing on it" _per_base(1.0, 0.0, "the take")
    # the rule's target scales with the table's money unit, below one unit too
    d = load_data(datadir("example_small"))
    r, k, c0 = d.regions[1], 1e-7, sum(d.cons0[:, 1])
    dk = deepcopy(d)
    dk.cons0 .*= k; dk.bhi_r .*= k; dk.wedge_r .*= k
    @test sum(dk.cons0[:, 1]) < 1
    for dy in (DynOptions(), DynOptions(closure = :scarred))
        a = muellbauer(d, dy, r, 2, c0, d.bhi_r[1])
        b = muellbauer(dk, dy, r, 2, k * c0, k * d.bhi_r[1])
        @test b[1] ≈ k * a[1] rtol = 1e-12
        @test b[2] ≈ k * a[2] rtol = 1e-12
    end
    d0 = deepcopy(d)
    d0.cons0[:, 1] .= 0.0
    @test_throws "the household rule smooths the benchmark consumption of $r, which is 0.0; give \
        it a positive one, or set its closure to :frozen" muellbauer(d0, DynOptions(), r, 2, 1.0,
                                                                     1.0)
    @test muellbauer(d0, DynOptions(closure = :frozen), r, 2, 1.0, 1.0)[1] == 0
end

@testset "a period with no cap in force that reaches the build's slack says so" begin
    v = Dict(:r1 => 0.0, :r2 => 0.3, :p => 0.02, :q => 0.0)
    dc(; ets = nothing, K = 0, p = :p, caps = (s, t) -> Inf) =
        (M = Dict(:RATION => Dict("A:s1" => :r1, "A:s2" => :r2),
                  :ETSP => K == 0 ? p : Dict("x" => p)),
         dyn = (; caps, ets_cap = ets, ets_segment_cap = ets), seg = (K = K, names = ["x"]),
         capset = ["A:s1", "A:s2"], etsaux = true)
    run(c, t) = _slack_caps(c, t; val = x -> v[x])
    @test test_warns(() -> run(dc(), 2),
        r"^period 2: the output of A:s2, emissions reach the slack that stands, ten times the benchmark's, where no cap is in force, so a price of that limit clears them; give the period a cap$"
    ) == ["output of A:s2", "emissions"]
    @test test_warns(() -> run(dc(K = 1), 3),
        r"^period 3: the output of A:s2, emissions of segment x reach the slack that stands, ten times the benchmark's, where no cap is in force, so a price of that limit clears them; give the period a cap$"
    ) == ["output of A:s2", "emissions of segment x"]
    # a cap in force, or a slack not reached, says nothing
    @test isempty(run(dc(ets = t -> 1.0, p = :q, caps = (s, t) -> 2.0), 2))
    @test isempty(run(dc(p = :q, caps = (s, t) -> 2.0), 1))
end
