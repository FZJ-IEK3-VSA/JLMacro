@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "baseline stationary + accounting ($name)" for (name, opts) in
        (("tiny", ModelOptions()), ("tiny2", ModelOptions(skills = true)))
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
    d = load_data(datadir("tiny"))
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
    dt = load_data(datadir("tiny"))
    mmt = build(dt, ModelOptions())
    tc = run_dynamics(mmt, dynoff(n_periods = 8, phil = perm, indexation = :current))
    reset_model!(mmt)
    tl = run_dynamics(mmt, dynoff(n_periods = 8, phil = perm))
    for c in (:gdp, :consumption, :wage)
        hasfixture("tiny") && @test tc.regional[tc.regional.period .== 8, c][1] ≈
              tl.regional[tl.regional.period .== 8, c][1] rtol = 1e-3
    end
    @test tc.agg.government[8] ≈ 1.0 atol = 1e-6
    # the coupon in the rule deflates at the period's own price, not the lagged one
    D0 = 2 * dt.bhi_r[1]
    dyc = dynoff(n_periods = 2, indexation = :current, current_rtol = 1e-10,
                 debt0 = D0, debt_interest = 0.05, phil = perm)
    mrt = build(dt, ruleopts())
    rc = run_dynamics(mrt, dyc)
    r1 = dt.regions[1]
    p2 = consumer_price(mrt, r1)
    @test abs(p2 - 1) > 1e-3
    @test rc.status.budget_resid[2] < 1e-8
    rule(x) = first(muellbauer(dt, dyc, r1, 2, sum(dt.cons0[:, 1]), dt.bhi_r[1]; interest = x))
    cobs = value(mrt.m[:CBUD][r1]) / (gross_up(dt)[1] * p2)
    hasfixture("tiny") && @test cobs ≈ rule(0.05 * D0 / p2) rtol = 1e-8
    @test abs(cobs / rule(0.05 * D0) - 1) > 1e-5
    # in the signal, likewise
    mrs = build(dt, ruleopts())
    run_dynamics(mrs, _with(dyc; interest_entry = :signal))
    ps = consumer_price(mrs, r1)
    sig(x) = first(muellbauer(dt, dyc, r1, 2, sum(dt.cons0[:, 1]), dt.bhi_r[1]; extra_spill = x))
    csig = value(mrs.m[:CBUD][r1]) / (gross_up(dt)[1] * ps)
    hasfixture("tiny") && @test csig ≈ sig(0.05 * D0 / ps) rtol = 1e-8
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
    d = load_data(datadir("tiny"))
    shock = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    mm = build(d, ModelOptions())
    draw(sym, v) = (reset_model!(mm); set_value!(mm.m[sym], v); run_dynamics(mm, shock))
    lo = draw(:ESUB_X, 1.5).agg.exports[2]
    hi = draw(:ESUB_X, 6.0).agg.exports[2]
    hasfixture("tiny") && @test abs(hi - lo) > 1e3   # trade elasticity moves exports under a shock
    base1 = draw(:ESUB_X, 2.0).agg.exports[2]
    base2 = draw(:ESUB_X, 2.0).agg.exports[2]
    @test base1 ≈ base2               # reset-only sampling is repeatable
end

@testset "reset_model! reproduces a fresh build" begin
    d = load_data(datadir("tiny"))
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
    d = load_data(datadir("tiny"), les = true)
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
    d = load_data(datadir("tiny"))
    mk(w) = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
        closure = Dict(d.regions[1] => :scarred), warmstart = w)
    cold = run_dynamics(build(d, ruleopts()), mk(false))
    warm = run_dynamics(build(d, ruleopts()), mk(true))
    @test cold.agg.gdp ≈ warm.agg.gdp
    @test cold.sectoral.output ≈ warm.sectoral.output
end

@testset "reset_model! restores the closure after set_labour!" begin
    d = load_data(datadir("tiny"))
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
    @test rc.sectoral.price ≈ dshk(ModelOptions(trade = :mrio,
        external = fixed_foreign_savings(scope = :regional)), :current).sectoral.price rtol = 1e-8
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

    dl = load_data(datadir("example_small"), les = true)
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
    dt = load_data(datadir("tiny"), les = true)
    mt = build(dt, ruleopts(les = true))
    bt = run_dynamics(mt, dynoff(n_periods = 3))
    reset_model!(mt)
    X = 0.05 * dt.bhi_r[1]
    st = run_dynamics(mt, dynoff(n_periods = 3,
        income_spillover = (r, t) -> t >= 2 ? X : 0.0))
    dev = st.regional.ev[3] - bt.regional.ev[3]
    dcon = st.regional.consumption[3] - bt.regional.consumption[3]
    @test abs(st.regional.cpi[3] - 1) < 0.01
    hasfixture("tiny") && @test 0 < dev < X
    @test dev ≈ dcon rtol = 1e-3
end

@testset "intermediate productivity, spillover, residual, depreciation, capital pool" begin
    dt = load_data(datadir("tiny"))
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
    hasfixture("tiny") && @test_throws Refusal run_dynamics(build(dt, ModelOptions()),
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
    dt = load_data(datadir("tiny"))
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
    hasfixture("tiny") && @test r4.sectoral.output[n + 1] < 0.9999   # dearer imported inputs
    hasfixture("tiny") && @test r4.sectoral.price[n + 1] > 1.0001
    reset_model!(m3)
    x4 = run_dynamics(m3, dynoff(n_periods = 2,
                                 export_demand = (r, t) -> t == 2 ? 1.1 : 1.0))
    hasfixture("tiny") && @test x4.agg.exports[2] > 1.04 * x4.agg.exports[1]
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

if hasfixture("example_small")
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
        # the deflation wedge is zero at the base year, so the release is all that is left
        @test isapprox(xh.gdp, inc; rtol = 1e-6)
        @test isapprox(xa.gdp .- inc, -wedge; rtol = 1e-4)
        @test isapprox(sum(xa.exports .- xa.imports), sum(xh.exports .- xh.imports);
                       atol = 1e-6)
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
end

@testset "the household closure is validated" begin
    d = load_data(datadir("tiny"))
    mm = build(d, ruleopts())
    @test_throws Refusal run_dynamics(mm,
        dynoff(n_periods = 1, closure = Dict(d.regions[1] => :nonsense)))
    @test_throws Refusal run_dynamics(mm,
        dynoff(n_periods = 1, closure = Dict("Nowhere" => :scarred)))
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
    gk(; kw...) = (reset_model!(mk);
                   run_dynamics(mk, dynoff(n_periods = 3, epsilon = e, closure = cl,
                                           investment_closure = :keynesian; kw...)))
    inv(res, ri) = res.regional[res.regional.region .== d.regions[ri], :investment]
    k0 = gk(investment_adj_speed = 0.5, investment_savings_ema = 0.5,
            investment_scale_growth_cap = 0.1)
    @test gk(investment_adj_speed = fill(0.5, 3), investment_savings_ema = fill(0.5, 3),
             investment_scale_growth_cap = fill(0.1, 3)).regional.investment ==
          k0.regional.investment
    # only RegionB's pool saves at base here, so entry 2 moves RegionB and entry 1 leaves it alone
    fr = findfirst(==("RegionB"), d.regions)
    @test !isapprox(inv(gk(investment_adj_speed = [0.5, 0.1, 0.5]), fr)[3],
                    inv(gk(investment_adj_speed = 0.5), fr)[3]; rtol = 1e-6)
    @test isapprox(inv(gk(investment_adj_speed = [0.1, 0.5, 0.5]), fr)[3],
                   inv(gk(investment_adj_speed = 0.5), fr)[3]; rtol = 1e-8)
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
    # the extrapolation may be fitted per component or dropped; both still converge
    for acc in (:rows, :none)
        reset_model!(mm)
        ra = run_dynamics(mm, dynoff(n_periods = 3, indexation = :current, budget_accel = acc,
                                     epsilon = (rr, t) -> t >= 2 ? 0.05 : 0.0))
        @test all(ra.status.budget_resid[2:end] .< 1e-6)
    end
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 2, indexation = :current,
                                                        budget_accel = :nope))
    # a truncated run leaves the failing period as the last row, not as silence
    reset_model!(mm)
    lagged = run_dynamics(mm, dynoff(n_periods = 2))
    @test nrow(lagged.status) == maximum(lagged.agg.period)
    @test all(isnan.(lagged.status.budget_resid))    # no fixed point under :lagged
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
    fx = joinpath(mktempdir(), "prod_tiny_rel.arrow")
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
            @test abs(value(M[:IA]) - (nb.di + (nb.i - nb.di) * sum(om .* ksc)) / nb.i) <= 1e-8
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
                  (net[ri] * value(M[:KSC][r]) * value(M[:IXL][r]) + pb.di[ri]) / pb.i[ri]) <= 1e-8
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

hasfixture("prod_tiny_ext") && @testset "a demand shift leaves prices at a held return under fixed nominal wages" begin
    d = load_data(datadir("prod_tiny_ext"))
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
    for r in ("RegionB", "RegionA"); @test value(mc.m[:CTX][r]) ≈ f.tax_src[ri(r)] rtol = 1e-8; end
    @test "RegionC" ∉ axes(mc.m[:CTX])[1]
    rb = run_dynamics(build(d, oo), dy1)
    t1(res, c) = res.regional[res.regional.period .== 1, c]
    @test isapprox(t1(rc, :tax_revenue) .- t1(rb, :tax_revenue), f.tax_src; rtol = 1e-6)
    @test isapprox(t1(rc, :deficit) .- t1(rb, :deficit), -f.tax_src; rtol = 1e-6)
    for r in ("RegionB", "RegionA", "RegionC")
        i = ri(r); kd = sum(d.kd0[sectors_in(d, i)])
        @test t1(rb, :income)[i] - t1(rc, :income)[i] ≈ (d.pish_r[i] - ps[i]) * kd rtol = 1e-6
    end
    @test t1(rc, :income)[ri("RegionC")] > t1(rb, :income)[ri("RegionC")]   # the unpublished tax joins the payout
    mw = build(d, ModelOptions(; base..., corporate_account = :accounts, ownership_anchor = :wedge))
    @test maximum(abs.(run_dynamics(mw, dy1).sectoral.output .- 1)) < 1e-8
    for o in (ModelOptions(trade = :mrio, corporate_account = :accounts),   # the default agents and incidence
              ModelOptions(trade = :mrio, public_agents = :regional, corporate_account = :accounts))
        rd = run_dynamics(build(d, o), dy1)
        @test maximum(abs.(rd.sectoral.output .- 1)) < 1e-8
        rd0 = run_dynamics(build(d, ModelOptions(trade = :mrio, public_agents = o.public_agents)), dy1)
        rows = o.public_agents == :regional ? (1:R) : (1:1)   # one national government reports once
        @test sum(t1(rd, :tax_revenue)[rows]) - sum(t1(rd0, :tax_revenue)[rows]) ≈ sum(f.tax_src) rtol = 1e-6
    end
    key(o) = run_dynamics(build(d, o), dynoff(n_periods = 3, investment_closure = :keynesian,
        investment_adj_speed = 0.5, epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0)).agg.investment
    op = ruleopts(; base..., corporate_account = :accounts, corporate_saving = :pool)
    @test abs(key(op)[3] - key(oc)[3]) > 1e-6
    W = Matrix{Float64}(I, R, R); W[ri("RegionB"), ri("RegionA")] = 0.2; W[ri("RegionA"), ri("RegionA")] = 0.8
    shock = dynoff(n_periods = 2, report_detail = :extended,
                   epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0)
    ow = ruleopts(; base..., corporate_account = :accounts, capital_ownership = W, payroll_tax = 0.1)
    mo = build(d, ow)
    ro = run_dynamics(mo, shock)
    @test maximum(abs.(ro.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test 0.95 * f.tax_src[ri("RegionA")] < value(mo.m[:CTX]["RegionA"]) < f.tax_src[ri("RegionA")]   # the shock lowers the base
    fw = corporate_flows(d, ow)
    @test fw.tax[ri("RegionB")] ≈ f.tax[ri("RegionB")] + 0.2 * f.tax_src[ri("RegionA")]
    @test t1(ro, :income) ≈ (mo.d.bhi_r .- mo.d.wedge_r) rtol = 1e-6
    orr = ruleopts(; base..., corporate_account = :accounts, capital_ownership = W,
                   corporate_tax_basis = :residence)
    mr = build(d, orr)
    rr = run_dynamics(mr, shock)
    @test maximum(abs.(rr.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-8
    @test t1(rr, :income) ≈ (mr.d.bhi_r .- mr.d.wedge_r) rtol = 1e-6
    @test t1(rr, :deficit)[ri("RegionB")] - t1(rb, :deficit)[ri("RegionB")] ≈ -corporate_flows(d, orr).tax[ri("RegionB")] rtol = 1e-6
    # the propensity reads the same receipts and deficits
    od = ModelOptions(; base..., corporate_account = :accounts)
    md = build(d, od)
    rd = run_dynamics(md, dy1)
    rdb = run_dynamics(build(d, ModelOptions(; base...)), dy1)
    @test maximum(abs.(rd.sectoral.output .- 1)) < 1e-8
    for r in ("RegionB", "RegionA"); @test value(md.m[:CTX][r]) ≈ f.tax_src[ri(r)] rtol = 1e-8; end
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
    @test t1(rdr, :deficit)[ri("RegionB")] - t1(rdb, :deficit)[ri("RegionB")] ≈ -corporate_flows(d, orr).tax[ri("RegionB")] rtol = 1e-6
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
                               new_capital_ownership = :saving, new_capital_financing = :saving_share))
    run_dynamics(md, dy(n_periods = 2))
    od = own(md)
    @test all(isapprox.(sum(od, dims = 1), 1.0; atol = 1e-12)) && any(od[top, x] > 0 for x in 1:R if x != top)
    # anchored, a stake moves only once shares have moved, so the third period shows it
    ma = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               new_capital_ownership = :saving))
    run_dynamics(ma, dy())
    oa = own(ma)
    @test all(isapprox.(sum(oa, dims = 1), 1.0; atol = 1e-12)) && any(oa[top, x] > 0 for x in 1:R if x != top)
    mg = build(d, ruleopts(trade = :mrio, capital_ownership = W,
                           new_capital_ownership = :saving))
    @test maximum(abs.(run_dynamics(mg, dy(n_periods = 2, phil = (s, t) -> 1.0)).sectoral.output
                       .- 1)) < 1e-8
    # under the propensity a held matrix is stationary, and saving shares it does not match move it
    flat = dy(n_periods = 2, phil = (s, t) -> 1.0)
    mph = build(d, ModelOptions(trade = :mrio, capital_ownership = W))
    @test maximum(abs.(run_dynamics(mph, flat).sectoral.output .- 1)) < 1e-8
    mps = build(d, ModelOptions(trade = :mrio, capital_ownership = W,
                                new_capital_ownership = :saving, new_capital_financing = :saving_share))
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
    @test_throws r"unknown measurement_hold" _check_options(os,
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

if hasfixture("example_small")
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
        dl = load_data(datadir("example_small"), les = true)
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
            end
        end
        # an extra-system import is a quantity, so the world price moves income alone
        dt = load_data(datadir("tiny"))
        mt = build(dt, ruleopts())
        pw = (n_periods = 2, pwm = (s, t) -> (s == dt.sectors[1] && t == 2) ? 1.2 : 1.0)
        rt = run_dynamics(mt, dynoff(; pw..., gdp_side = :production))
        b = buyer_product(mt)
        hasfixture("tiny") && @test rt.regional.gdp[2] ≈ b.q rtol = 1e-9
        @test !isapprox(rt.regional.gdp[2], b.v; rtol = 1e-4)
        reset_model!(mt)
        ri = run_dynamics(mt, dynoff(; pw..., gdp_side = :income))
        hasfixture("tiny") && @test abs(ri.regional.gdp[2] / ri.regional.gdp[1] - 1) >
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
        @test_logs (:warn, r"finds no cfc0") match_mode = :any run_dynamics(
            build(dp, ModelOptions(trade = :mrio, public_agents = :regional)),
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
    # the anchor scale holds the consumer price, so :tc no longer needs the consumption residual
    rt = run_dynamics(build(dp, ruleopts(trade = :mrio, fiscal = :balanced, fiscal_instrument = :tc)),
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
    @test_throws r"unknown debt_deviation_basis" run_dynamics(build(dp, ModelOptions()),
        dynoff(n_periods = 2, debt_deviation_basis = :nope))
end

@testset "the debt's deficit basis resolves on the fiscal closure" begin
    b(o, v) = debt_deviation_basis_of(o, DynOptions(debt_deviation_basis = v))
    @test b(ModelOptions(fiscal = :balanced), :auto) === :nominal
    @test b(ModelOptions(), :auto) === :real
    @test b(ModelOptions(fiscal = :balanced), :real) === :real
    @test b(ModelOptions(), :nominal) === :nominal
    # a money-held deficit path nets its money benchmark without a pin
    au = (; debt_deviation_basis = :auto)
    dt = load_data(datadir("tiny"))
    D = 0.02 * dt.g0
    path = (r, t) -> dt.govdef0 + (t >= 2 ? D : 0.0)
    mt = build(dt, ModelOptions(fiscal = :balanced, fiscal_instrument = :ty))
    r0 = run_dynamics(mt, dynoff(; n_periods = 4, gdef_path = path, au...))
    reset_model!(mt)
    ri = run_dynamics(mt, dynoff(; n_periods = 4, gdef_path = path, debt_interest = 0.05, au...))
    hasfixture("tiny") && @test r0.regional.debt[2:4] ≈ [D, 2D, 3D] rtol = 1e-9
    hasfixture("tiny") && @test ri.regional.debt[2:4] ≈ [D, 2.05D, 1.05 * 2.05D + D] rtol = 1e-9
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
