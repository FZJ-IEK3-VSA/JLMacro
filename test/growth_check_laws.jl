@isdefined(OPEN) || include(joinpath(@__DIR__, "growth_check_setup.jl"))

# the four laws without a closed form are checked as bounds, on every growth path
const BOUND_PATHS = (("extensive", 1.01, 1.0), ("intensive", 1.0, 1.01), ("mixed", 1.01, 1.01))
const BOUND_DUTY = Dict(("RegionB:g3", "RegionA") => 0.1)
const BOUND_CAP = (ets_cap = t -> 0.95 * sum(DS.co2), ets_cap_index = :fixed)
const BOUND_FIT = (BOUND_CAP..., ets_rtol = ETS_RTOL_FIT)
const BOUND_FUEL = (r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel",
                    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs")

# name, data, options, drivers, the paths the law fires on, the law and its rows' verdicts
const BOUND_CELLS = [
    ("labour_index phillips_real", DS, (labour = phillips_real(),), (labour_index = :none,),
     2:3, :labour_index, [true, true]),
    ("labour_index real_wage_curve", DS, (labour = real_wage_curve(),),
     (labour_index = :none,), 2:3, :labour_index, [true, true]),
    ("labour_index fixed_real_wage", DS, (labour = fixed_real_wage(),),
     (labour_index = :none,), 2:3, :labour_index, [true, true]),
    ("labour_index fixed_nominal_wage", DS, (labour = fixed_nominal_wage(),),
     (labour_index = :none,), 2:3, :labour_index, [true, true]),
    ("labour_index fixed beside curves", DS, (labour = LabourClosure(beta = [0.0, 0.1, 0.1]),),
     (labour_index = :none,), 2:3, :labour_index, [true, true, true]),
    ("labour_index mixed closure", DS, (labour = LabourClosure(beta = [Inf, 0.1, 0.1]),),
     (labour_index = :none,), 2:3, :labour_index, [true, true]),
    ("labour_index by_skill", DS, (skills = true, labour_slack = :by_skill,
     labour = phillips_real()), (labour_index = :none,), 2:3, :labour_index, [true, true]),
    ("labour_index example_big", DB, (labour = phillips_real(),), (labour_index = :none,),
     2:2, :labour_index, [true, true]),
    ("scale_lags scarred", DS, (household = :rule,), (scale_lags = :raw, closure = :scarred),
     1:3, :scale_lags, [true]),
    ("scale_lags gov_income_elasticity", DS, (;), (scale_lags = :raw,
     gov_income_elasticity = 1.0), 1:3, :scale_lags, [true]),
    ("scale_lags anticipated regional", DS, (REG..., deficit_closure = :anticipated),
     (scale_lags = :raw,), 1:3, :scale_lags, [true]),
    ("scale_lags spent duty", DS, (armington = :cell, tariff = BOUND_DUTY,
     deficit_closure = :realised), (scale_lags = :raw,), 1:3, :scale_lags, [true]),
    ("scale_lags keynesian regional", DS, (REG..., investment_pool = :regional),
     (scale_lags = :raw, investment_closure = :keynesian), 1:3, :scale_lags, [true]),
    ("scale_lags inventory", DS, (;), (scale_lags = :raw, inventory_rule = :output), 1:3,
     :scale_lags, [true]),
    ("scale_lags debt_target", DS, BAL, (scale_lags = :raw, DT_SPEC...), 1:3, :scale_lags,
     [true]),
    ("scale_lags gdp_share", DS, (REG..., external = FFS(target = :gdp_share,
     scope = :regional)), (scale_lags = :raw,), 1:3, :scale_lags, [true]),
    ("scale_lags example_big scarred", DB, (household = :rule,), (scale_lags = :raw,
     closure = :scarred), 1:1, :scale_lags, [true]),
    ("committed fixed", DBL, (les = true,), (committed_index = :fixed,), 1:3, :committed_index,
     [true, true]),
    ("committed population", DBL, (les = true,), (committed_index = :population,), 2:3,
     :committed_index, [true, true]),
    ("committed fixed example_small", DSL, (les = true,), (committed_index = :fixed,), 1:3,
     :committed_index, [true, true]),
    ("ets household secant", DS, (carbon = :ets, carbon_hh = true), BOUND_FIT, 1:3,
     :ets_cap_index, [true]),
    ("ets fuel auxiliary", DS, (carbon = :ets, carbon_levy = :fuel, ets_clearing = :auxiliary),
     BOUND_CAP, 1:3, :ets_cap_index, [true]),
    ("ets ghg secant", DS, (carbon = :ets, carbon_basket = :ghg), BOUND_FIT, 1:3,
     :ets_cap_index, [true]),
    ("ets household example_big", DB, (carbon = :ets, carbon_hh = true),
     (ets_cap = t -> 0.95 * sum(DB.co2), ets_cap_index = :fixed, ets_rtol = ETS_RTOL_FIT), 1:1,
     :ets_cap_index, [true])]

@testset "check_growth: the law of $name on $(BOUND_PATHS[p][1]) growth" for
        (name, d, mo, dk, ps, law, v) in BOUND_CELLS, p in ps
    _, n, a = BOUND_PATHS[p]
    fuel = get(mo, :carbon_levy, :output) === :fuel ? BOUND_FUEL : ()
    c = test_warns(() -> cg(d, mo, dk; n, a, ratios = false), fuel...;
                   allow = (FUNDS_NOTE, AUTO_EMISSIONS...))
    rows = c.laws[c.laws.law .== law, :]
    @test isequal(rows.verified, v)
    @test all(r -> r.verified !== missing || !isempty(r.reason), eachrow(rows))
    # a bound is said to be one; the wage and lag laws have no identity
    @test all(in((:identity, :bound)), rows.form)
    # a fixed wage's rule is an identity, every other wage and lag law a bound
    fx = startswith.(rows.check, "fixed wages")
    law in (:labour_index, :scale_lags) && @test all(==(:bound), rows.form[.!fx])
    @test all(==(:identity), rows.form[fx])
    @test c.laws_verified !== false
end

@testset "check_growth: a bound fails on a run that breaks it" begin
    mm = cg_build(DS, (labour = phillips_real(),))
    dy = growth_frame(mm, dynoff(n_periods = 5, labour_index = :none, report_detail = :extended,
                                 phil = (s, t) -> 1.01^(t - 1)))
    res, rf = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), flat(dy))
    @test growth_labour_bound(mm, dy, res, rf)[1][1] == 0
    up, steep = deepcopy(res), deepcopy(res)
    # unemployment above the flat twin's, then past the curve's slope on the intercept's gap
    up.regional.unemployment .= rf.regional.unemployment .* 1.001
    @test growth_labour_bound(mm, dy, up, rf)[1][1] > 1e-4
    steep.regional.unemployment .= rf.regional.unemployment .*
                                   1.01 .^ (-20 .* (steep.regional.period .- 1))
    sl, tl = growth_labour_bound(mm, dy, steep, rf)[2:3]
    @test sl[1] > tl == 1
    # the run's own slope share is below one: prices take up part of the gap (0.985 measured)
    @test 0.98 < growth_labour_bound(mm, dy, res, rf)[2][1] < 1
    # a fixed rule holds its wage on the deflator, the curve's run does not
    mf = cg_build(DS, (labour = fixed_real_wage(),))
    rx = run_dynamics(deepcopy(mf), dy)
    cells = [(ri, 1) for ri in eachindex(DS.regions)]
    @test _gl_fixed_wage(mf, dy, rx, cells)[1] <= 1e-14
    @test _gl_fixed_wage(mf, dy, res, cells)[1] > 1e-3
    # at 5% productivity growth unemployment reaches its floor and the market lifts the wage
    d5 = growth_frame(mf, dynoff(n_periods = 5, labour_index = :none, report_detail = :extended,
                                 phil = (s, t) -> 1.05^(t - 1)))
    r5 = run_dynamics(deepcopy(mf), d5)
    @test any(==(UR_FLOOR), r5.regional.unemployment)
    @test _gl_fixed_wage(mf, d5, r5, cells)[1] <= 1e-14
    @test _gl_fixed_wage(mf, d5, r5, cells; atol = -1.0)[1] > 1e-3
    # lag readers: debt at half its path, lending turned round, investment ahead of its trend
    PAY = (BAL..., fiscal_instrument = :payroll, payroll_tax = 0.2)
    for (mo, dk, c) in ((BAL, (scale_lags = :raw, DT_SPEC...), :debt),
                        (PAY, (scale_lags = :raw, DT_SPEC...), :debt),
                        # prices fall faster than the index grows, so the volume ends ahead
                        (PAY, (scale_lags = :raw, investment_closure = :keynesian), :investment),
                        (BAL, (scale_lags = :raw, DT_SPEC..., debt_target_base = :target_holding,
                               anchor = :require), :holding),
                        ((REG..., external = FFS(target = :gdp_share, scope = :regional)),
                         (scale_lags = :raw,), :nfa))
        ml = cg_build(DS, mo)
        dl = growth_frame(ml, dynoff(; n_periods = 5, report_detail = :extended, dk...,
                                     sector_accounts = true, lref = (r, t) -> 1.01^(t - 1)))
        rl, fl = run_dynamics(deepcopy(ml), dl), run_dynamics(deepcopy(ml), flat(dl))
        # the target binds at period 2, at the bound to rounding
        @test all(r -> r[2] <= (c === :investment ? 1 + 1e-7 : 1),
                  growth_lag_bound(ml, dl, rl, fl; tol = 1e-7))
        sc = rl.regional.period .|> t -> 1.01^(t - 1)
        # the payroll surplus books a negative debt, which the target's growth law lifts
        mo === PAY && c === :debt && @test all(<(0), fl.regional.debt[fl.regional.period .> 1]) &&
                                           any(>(0), rl.regional.debt ./ sc .- fl.regional.debt)
        # debt off the path it books against the lag's sign by half of tol passes, by twice it fails
        for (k, ok) in ((0.5, true), (2.0, false))
            c === :debt || continue
            rw = deepcopy(rl)
            ref = _gl_debt_path(ml, dl, fl, 0, (ri, t) -> 1.01^(t - 1), 5)
            rw.regional.debt .= sc .* ref[rw.regional.period] .* (1 + sign(ref[2]) * k * 1e-7)
            @test all(r -> r[2] <= 1, growth_lag_bound(ml, dl, rw, fl; tol = 1e-7)) == ok
        end
        c in (:debt, :holding) ? (rl.regional.debt .*= 0.5) : c === :investment ?
            (rl.agg.investment[2:end] .*= 1.02) :
            (rl.regional.nfa .= 2 .* sc .* fl.regional.nfa .- rl.regional.nfa)
        @test all(r -> r[2] > 1, growth_lag_bound(ml, dl, rl, fl; tol = 1e-7))
    end
    # LES: one sector's output off its mix past the bound
    ml = cg_build(DBL, (les = true,))
    dl = growth_frame(ml, dynoff(n_periods = 5, committed_index = :fixed,
                                 lref = (r, t) -> 1.01^(t - 1)))
    rl, fl = run_dynamics(deepcopy(ml), dl), run_dynamics(deepcopy(ml), flat(dl))
    @test growth_mix_bound(ml, dl, rl, fl, 1e-7)[1] <= 1
    rl.sectoral.output[end] *= 1.05
    @test growth_mix_bound(ml, dl, rl, fl, 1e-7)[1] > 1
    # a carbon tax moves relative prices, 0.496 here: the spread bounds no drift, the LES does
    cp(s, t) = t >= 2 ? 0.25 / maximum(DSL.co2 ./ DSL.x0) : 0.0
    c = cg(DSL, (les = true, carbon = :tax), (committed_index = :fixed, carbon_price = cp);
           ratios = false)
    @test !any(startswith.(c.laws.check, "sectoral drift"))
    lw = c.laws[startswith.(c.laws.check, "LES spending over committed"), :]
    @test nrow(lw) == 2 && all(isequal(true), lw.verified) && maximum(lw.deviation) < 1e-14
    @test c.ok === true
    # the same law on a run's own frames, and broken by one good's consumption moved
    mc = cg_build(DSL, (les = true, carbon = :tax))
    dc = dynoff(n_periods = 4, report_detail = :extended, committed_index = :fixed,
                carbon_price = cp)
    rc = run_dynamics(mc, dc)
    @test occursin(PAIR_MIX, growth_mix_bound(mc, dc, rc, rc, 1e-7)[2])
    @test growth_les_residual(mc, rc)[1] < 1e-14
    # the cell frame's LES goods sum to the sectoral spending on them
    h = rc.household
    @test nrow(h) == 4 * length(mc.ht)
    tot(x, k) = sort!(combine(groupby(x, [:period, k]), [:price, :consumption, :committed] =>
                              ((p, c, g) -> sum(p .* (c .- g))) => :v), [:period, k]).v
    sx = innerjoin(combine(groupby(h, [:period, :sector]), [:price, :consumption] =>
                           ((p, c) -> sum(p .* c)) => :v), rc.sectoral; on = [:period, :sector])
    @test maximum(abs, sx.v .- sx.household_les_spending) <= 1e-12 * maximum(sx.v)
    # two goods traded between two regions: sector and region totals kept, every cell moved
    T, (ra, rb) = 4, DSL.regions[1:2]
    on(i, r) = findfirst((h.period .== T) .& (h.sector .== DSL.sectors[i]) .& (h.region .== r))
    i, j = [k for k in eachindex(DSL.sectors) if !any(isnothing, (on(k, ra), on(k, rb)))][1:2]
    b = deepcopy(rc)
    del = 1e-3 * sum(h.price[on(k, ra)] * h.consumption[on(k, ra)] for k in (i, j))
    for (k, sg) in ((on(i, ra), 1), (on(j, ra), -1), (on(i, rb), -1), (on(j, rb), 1))
        b.household.consumption[k] += sg * del / h.price[k]
    end
    # what a pooled law reads, by sector and by region, stays; each cell's share does not
    @test maximum(abs, tot(b.household, :sector) .- tot(h, :sector)) <= 1e-9 * del
    @test maximum(abs, tot(b.household, :region) .- tot(h, :region)) <= 1e-9 * del
    @test growth_les_residual(mc, b)[1] > 1e-6
    # a tenth of a percent on one cell's consumption alone
    b = deepcopy(rc)
    b.household.consumption[on(i, ra)] *= 1.001
    @test growth_les_residual(mc, b)[1] > 1e-6
    # the standard detail records no goods, so the law says where they are
    rs = run_dynamics(cg_build(DSL, (les = true, carbon = :tax)),
                      _with(dc; report_detail = :standard))
    @test isequal(growth_les_residual(mc, rs),
                  (missing, "the LES goods are recorded at report_detail = :extended"))
end

# each fixed wage form on its recursion, at 5% productivity growth where floors bind
const FIXED_FORMS = [
    ("persistence", DS, (labour = LabourClosure(alpha = 0.5, beta = 0, gamma = 0, sigma = 1),),
     (;)),
    ("expectations", DS, (labour = LabourClosure(alpha = 0.7, beta = 0, gamma = 0.5,
                                                 sigma = 0.3),), (;)),
    ("consumer_price under LES", DSL, (labour = LabourClosure(alpha = 0.5, beta = 0, sigma = 1,
                                                              deflator = :consumer_price),), (;)),
    ("wedge at a driven rate", DS, (labour = LabourClosure(beta = 0, sigma = 1,
     wedge = :income_tax), income_tax = 0.2), (income_tax_rate = 0.25,)),
    ("wedge with the instrument in the solve", DS, (labour = LabourClosure(beta = 0, sigma = 1,
     wedge = :income_tax), income_tax = 0.2, fiscal = :balanced, fiscal_instrument = :income_tax),
     (;)),
    ("by_skill", DS, (skills = true, labour_slack = :by_skill, labour = fixed_real_wage()), (;))]

"A run of a fixed wage form at productivity growth a, its labour unindexed, and its cells."
function fixed_run(d, mo, dk; a = 1.05)
    mm = build(d, ModelOptions(; baseline_scale = true, mo...))
    f = (r, t) -> a^(t - 1)
    dy = dynoff(; n_periods = 5, report_detail = :extended, labour_index = :none, phil = f,
                scale = f, kref = f, dk...)
    res = run_dynamics(mm, dy)
    return mm, dy, res, [(ri, ki) for (ri, ki, _) in _gl_unemployment(mm, res)]
end

@testset "check_growth: a fixed wage holds its recursion: $name" for (name, d, mo, dk) in
                                                                      FIXED_FORMS
    mm, dy, res, cells = fixed_run(d, mo, dk)
    # 4.4e-14 the most over the forms at 0.9 to 1.1 growth
    v, why = _gl_fixed_wage(mm, dy, res, cells)
    @test why == "" && v <= 1e-13
    # at 1% no floor binds: the recursion holds, and a wage a thousandth off it in one period fails
    mm, dy, res, cells = fixed_run(d, mo, dk; a = 1.01)
    @test _gl_fixed_wage(mm, dy, res, cells)[1] <= 1e-13
    fr = get(mo, :labour_slack, :pooled) === :by_skill ? res.skill : res.regional
    fr.wage[fr.period .== 3] .*= 0.999
    @test _gl_fixed_wage(mm, dy, res, cells)[1] > 5e-4
end

@testset "check_growth: a fixed wage with no recorded recursion says why" begin
    # under the household rule the wedge's rate is the loop's, the recorded one misses by 1.9e-5
    mo = (labour = LabourClosure(beta = 0, sigma = 1, wedge = :income_tax), income_tax = 0.2,
          household = :rule, fiscal = :balanced, fiscal_instrument = :income_tax)
    mm, dy, res, cells = fixed_run(DS, mo, (;); a = 1.01)
    v, why = _gl_fixed_wage(mm, dy, res, cells)
    @test v === missing && why == "the wedge carries the income-tax instrument's rate as the \
        budget loop last stepped it, which no frame records"
    tyb, rg = income_tax_rates(DS, mm.opts), res.regional
    z = [rg.wage[i] * (1 - tyb[ri] - rg.fiscal_rate[i] / 1.01) / (1 - tyb[ri]) / rg.cpi[i] - 1
         for (ri, r) in enumerate(DS.regions) for i in findall(rg.region .== r)[2:end]]
    @test maximum(abs, z) > 1e-5
    # floor_lag = :lifted lags a wage no frame records: 1.4e-2 off the recorded recursion
    d1 = test_warns(() -> load_data(datadir("small_one_region")), r"^consumer_tax = :auto: ",
                    r"^consumption_prices = :auto: "; allow = LOAD_NOTES)
    boom = dynoff(n_periods = 4, report_detail = :extended,
                  epsilon = (r, t) -> 2 <= t <= 3 ? -0.3 : 0.0)
    for lag in (:realised, :lifted)
        mm = build(d1, ModelOptions(ur_floor = 0.045, labour = LabourClosure(alpha = 0.5,
                   beta = 0, gamma = 0, sigma = 1, floor_lag = lag)))
        res = run_dynamics(mm, boom)
        rg = res.regional
        @test rg.unemployment[2:3] == [0.045, 0.045]
        z = rg.wage[4] / (rg.wage[3]^0.5 * rg.cpi[4]) - 1
        lag === :realised ? @test(abs(z) <= 1e-14) : @test(abs(z) > 1e-2)
        v, why = _gl_fixed_wage(mm, boom, res, [(1, 1)])
        @test v <= 1e-14 && why == (lag === :realised ? "" : "floor_lag = :lifted lags the \
            floor-lifted wage of every period after a floor binds, which no frame records")
    end
end

# each law's checker holds on a run that keeps the law and fails on one that breaks it
"A run of dy and of each of its variants on copies of mm, all marked as baselines where `mark`."
law_runs(mm, dy, vs...; mark = false) =
    [test_warns(() -> run_dynamics(deepcopy(mm), mark ? as_baseline(x) : x)) for x in (dy, vs...)]

@testset "check_growth: each law's checker fails on a run that breaks its law" begin
    # the levy at another speed than the rule read: 3.6e-17 against 2.0e-2
    o = ModelOptions(; baseline_scale = true, BAL...)
    mm = build(DS, o)
    dy = first(extensive(o, G; sector_accounts = true, DT_SPEC...))
    res, bad = law_runs(mm, dy, _with(dy; debt_target_speed = 0.3); mark = true)
    @test growth_levy_residual(mm, dy, res)[1] <= 1e-15
    @test growth_levy_residual(mm, dy, bad)[1] > 1e-2
    # the stock at another depreciation than the recursion read: 0 against 1.0e-3
    o = ModelOptions(baseline_scale = true)
    mm = build(DS, o)
    dy = first(extensive(o, G; cap = :accum, capital_growth = :none))
    res, bad = law_runs(mm, dy, _with(dy; depreciation = 0.08))
    @test growth_capital_residual(mm, dy, res)[1] <= 1e-15
    @test growth_capital_residual(mm, dy, bad)[1] > 5e-4
    # an output cap on the index, read as the fixed cap: 0 against 8.2e-2
    o = ModelOptions(baseline_scale = true, cap_sectors = [CAPPED])
    mm = build(DS, o)
    dy = first(extensive(o, G; caps = cap95, cap_index = :fixed))
    res, rf, bad = law_runs(mm, dy, flat(dy), _with(dy; cap_index = :output))
    @test growth_cap_residual(mm, dy, res, rf) <= 1e-15
    @test growth_cap_residual(mm, dy, bad, rf) > 5e-2
    # stocks: left open a departure neither erodes nor decays; on its level it misses the ratio
    for (mo, dk, sk, brk, f, lim) in
            (((;), (DI..., debt_feedback = :path, debt0 = D0), :debt, (debt_feedback = :none,),
              growth_erosion, 1.0),
             (REG, (NI..., nfa_feedback = :consumption, nfa0 = N0), :nfa,
              (nfa_feedback = :none,), growth_erosion, 1.0),
             ((;), (RB..., debt_feedback = :path, debt0 = D0), :debt,
              (stock_root_basis = :level,), growth_ratio_gap, 1e-12),
             ((;), (RB..., DI..., debt_feedback = :path, debt0 = D0), :debt,
              (stock_root_basis = :level,), growth_root_gap, 1e-7),
             (REG, (RB..., nfa_feedback = :consumption, nfa0 = N0), :nfa,
              (stock_root_basis = :level, nfa_feedback = :none, nfa_interest = 0.05),
              growth_decay_bound, 1.0))
        o = ModelOptions(; baseline_scale = true, mo...)
        mm = build(DS, o)
        dy = first(extensive(o, G; sector_accounts = true, dk...))
        res, rf, bad = law_runs(mm, dy, flat(dy), _with(dy; brk...); mark = true)
        bound = f in (growth_erosion, growth_decay_bound)
        bound ? (@test f(mm, dy, res, rf, sk) < lim) : (@test f(mm, dy, res, rf, sk) <= lim)
        @test f(mm, dy, bad, rf, sk) > (bound ? lim : 5e-3)
    end
end

# the debt_target gap over the index closes at 1 − θ on the ratio, (1 − θ)/G on the level
@testset "debt_target closes its gap at the basis's rate: $rb" for rb in (:ratio, :level)
    o = ModelOptions(; baseline_scale = true, BAL...)
    mm = build(DS, o)
    dy = first(extensive(o, G; sector_accounts = true, stock_root_basis = rb, DT_SPEC...))
    a, b = law_runs(mm, dy, _with(dy; debt0 = 1e-3 * D0); mark = true)
    s = G .^ (0:4)
    gap = (reshape(b.regional.debt, length(DS.regions), :)[1, :] .-
           reshape(a.regional.debt, length(DS.regions), :)[1, :]) ./ s
    th = DEBT_TARGET_SPEED_DEFAULT
    # two plain runs a small opening stock apart; later the target's product answers the stock
    @test gap[2] / gap[1] ≈ (rb === :ratio ? 1 - th : (1 - th) / G) rtol = 1e-13
    @test gap[3] / gap[2] < gap[2] / gap[1] - 1e-2
end

@testset "check_growth: scale_lags = :raw is noted only where a rule reads a lagged level" begin
    for (mo, dk, rd) in (((;), (;), String[]), ((household = :rule,), (;), String[]),
                         ((;), (investment_closure = :keynesian,), ["keynesian investment"]),
                         ((household = :rule,), (closure = :scarred,),
                          ["the scarred household rule"]))
        c = cg(DS, mo, (scale_lags = :raw, dk...); ratios = false)
        @test growth_lag_readers(cg_build(DS, mo), dynoff(; dk...)) == rd
        if isempty(rd)
            @test c.ok === true && isempty(c.notes)
        else
            # behind its trend within the index's growth, the reader's bound
            @test c.ok === true && !c.balanced && only(unique(c.laws.law)) === :scale_lags
            @test all(==(:bound), c.laws.form)
            @test endswith(only(c.notes), "fall behind their trend: $(only(rd))")
        end
    end
end

@testset "check_growth: the ratios of the user's own run" begin
    mm = cg_build(DS, (public_agents = :regional,))
    fr(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
    dy = dynoff(n_periods = 5, lref = fr, phil = (s, t) -> (startswith(s, "RegionB") ? 1.02 :
                                                            1.0)^(t - 1))
    c = check_growth(mm, dy)
    @test c.ok === true
    ud = _with(growth_frame(mm, dy); report_detail = :extended, sector_accounts = true,
               agg_units = :level)
    rg = run_dynamics(deepcopy(mm), ud).regional
    for r in DS.regions
        g = rg[rg.region .== r, :]
        sel(m) = c.ratios[(c.ratios.region .== r) .& (c.ratios.measure .== m), :]
        sc = [ud.scale(r, t) / ud.scale_pop(r, t) for t in 1:5]
        for (m, x) in ((:consumption_gdp, g.consumption ./ g.gdp),
                       (:debt_gdp, g.debt ./ g.gdp),
                       (:wage_efficiency, g.wage ./ sc),
                       (:labour_share, g.wage .* g.employment ./ g.gdp_nominal),
                       (:capital_output, g.capital ./ (g.gdp ./ g.gdp[1])))
            row = sel(m)
            @test nrow(row) == 1
            @test row.first[1] == x[1] && row.last[1] == x[end]
            @test row.max_change[1] == maximum(abs.(x .- x[1]))
        end
    end
    # region B's productivity grows, so its wage per head rises on the frame's index
    @test ud.scale("RegionB", 3) == 1.01^2 * 1.02^2 && ud.scale_pop("RegionB", 3) == 1.01^2
    @test !any(==("national"), c.ratios.region)
end

@testset "check_growth: the labour share is the income side's labour term, $name" for
        (name, mo, dk) in
        (("a payroll tax path", (payroll_tax = 0.1,),
          (payroll_tax = (r, t) -> 0.1 + 0.02 * (t - 1),)),
         ("the payroll instrument", (payroll_tax = 0.1, BAL..., fiscal_instrument = :payroll),
          (gdef_path = (r, t) -> (t > 1 ? 0.5 : 1.0) * DS.govdef0,)))
    mm = cg_build(DS, mo)
    dy = dynoff(; n_periods = 4, lref = (r, t) -> 1.01^(t - 1), dk...)
    c = check_growth(mm, dy)
    ud = _with(growth_frame(mm, dy); report_detail = :extended, sector_accounts = true,
               agg_units = :level)
    m = deepcopy(mm)
    rg = run_dynamics(m, ud).regional
    pf = 1 .- payroll_rates(DS, mm.opts)
    for (ri, r) in enumerate(DS.regions)
        g = rg[rg.region .== r, :]
        # the take-home bill and the core's payroll receipts on it, over the income side
        wb = g.wage[end] * g.employment[end]
        lab = pf[ri] * wb + value(m.m[:PTX][r]) * pf[ri] * wb
        row = c.ratios[(c.ratios.region .== r) .& (c.ratios.measure .== :labour_share), :]
        @test row.last[1] ≈ lab / g.gdp_nominal[end] rtol = 1e-12
        # the rate in force has left the build's, so the take-home bill alone misses the term
        @test abs(value(m.m[:PTX][r]) / (1 + value(m.m[:PTX][r])) - 0.1) > 1e-3
        @test abs(row.last[1] / (wb / g.gdp_nominal[end]) - 1) > 1e-3
    end
end

# ev counts the index on benchmark spending, c0_r in both demand systems, plus saving under :saving
@testset "ev on a balanced path is the index on benchmark spending: $name" for
        (name, d, mo, dk, kind) in
        (("composite extensive", DS, (;), (;), :extensive),
         ("les scale intensive", DBL, (les = true,), (committed_index = :scale,), :intensive),
         ("les population extensive", DBL, (les = true,), (committed_index = :population,),
          :extensive),
         ("welfare saving mixed", DS, (welfare = :saving,), (;), :mixed),
         [("per_head $k", DS, (;), (welfare_basis = :per_head,), k)
          for k in (:extensive, :intensive, :mixed)]...)
    o = ModelOptions(; baseline_scale = true, mo...)
    mm = build(d, o)
    dy, ix = kind === :extensive ? extensive(o, G; dk...) : kind === :intensive ?
             intensive(o, G; dk...) : mixed(o, 1.01, 1.015; dk...)
    res, rf = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), flat(dy))
    E, s = growth_ev_base(mm), ix.s.(1:5)
    # at the benchmark population ev gains income per head on its base
    ph = dy.welfare_basis === :per_head
    gf = ph ? s ./ ix.n.(1:5) : s
    sav = mo == (welfare = :saving,)
    for (ri, r) in enumerate(d.regions)
        @test E[r] == d.c0_r[ri] + (sav ? mm.hh.x[ri] : 0.0) == ev_base(mm, ri)
        # under LES the committed and supernumerary bases sum to the same spending
        mm.opts.les && @test gross_up(d)[ri] * sum(d.cons0[:, ri]) ≈ d.c0_r[ri] rtol = 1e-12
        e = gf .* reg(rf, :ev, r) .+ (gf .- 1) .* E[r]
        @test maximum(abs, reg(res, :ev, r) .- e) <= 1e-8 * E[r]
    end
    @test res.agg.ev ≈ gf .* rf.agg.ev .+ (gf .- 1) .* E[""] rtol = 1e-7 atol = 1e-12 * E[""]
    # the per-head reading is a cell of the matrix on each path
    ph && balanced("ev per_head $kind", build(d, o), dy, ix; ref = true)
end

@testset "check_growth: framed, or the ratios of the user's dyn unframed, $name" for
        (name, dk, mark) in (("framed", (;), false),
                             ("a user's scale", (scale = (r, t) -> 1.02^(t - 1),), false),
                             ("a marked dyn", (;), true))
    mm = cg_build(DS, (;))
    dy = dynoff(; n_periods = 4, dk...)
    c = check_growth(mm, mark ? as_baseline(dy) : dy)
    @test c.framed === (name == "framed") && c.ok === true && c.balanced
    if c.framed
        @test isempty(c.notes)
    else
        why = mark ? "growth frame: dyn is marked as a baseline" :
              "the growth frame sets scale from the driver paths"
        @test startswith(only(c.notes), "the ratios come from the user's dyn unframed, as the \
            growth frame refuses it: $why")
        # the verdicts read the grown run and its twin, never the user's
        @test isequal(c.columns, check_growth(cg_build(DS, (;)), dynoff(n_periods = 4);
                                              ratios = false).columns)
    end
end

@testset "check_growth refuses growth factors off the range its bounds are measured on" begin
    mm, dy = cg_build(DS, (;)), dynoff(n_periods = 3)
    pos = r"^check_growth: n = 0.0; give a positive, finite growth factor per period$"
    @test_throws pos check_growth(mm, dy; n = 0.0)
    off(s) = Regex("^check_growth: $s; its bounds are measured on growth factors from 0.5 to \
        1.5 per period; give one in that range\$")
    @test_throws off("a = 1.6") check_growth(mm, dy; a = 1.6)
    @test_throws off("n = 0.4") check_growth(mm, dy; n = 0.4)
    @test_throws off("n \\* a = 1.5625") check_growth(mm, dy; n = 1.25, a = 1.25)
end

# at five periods the lag bounds reach 0.97, the committed spread 0.54, the slope share 1 + 1e-9
const RANGE_ENDS = [
    ("erosion, shrinking", DS, (;), (DI..., debt_feedback = :path, debt0 = D0), 0.5, 1.0,
     "debt erosion against the flat twin", :bound, 0.5),
    ("erosion, growing", DS, (;), (DI..., debt_feedback = :path, debt0 = D0), 1.5, 1.0,
     "debt erosion against the flat twin", :bound, 1 / 1.5),
    ("erosion, index held", DS, (;), (DI..., debt_feedback = :path, debt0 = D0), 1.5, 1 / 1.5,
     "debt on its ratio, as the flat twin's", :identity, nothing),
    # the measured rate is read again in the same periods on both runs: 1.1e-13
    ("nfa, index held", DS, REG, (nfa_feedback = :consumption, nfa0 = N0), 1.5, 1 / 1.5,
     "nfa on its ratio, as the flat twin's", :identity, nothing),
    ("decay, shrinking", DS, REG, (RB..., nfa_feedback = :consumption, nfa0 = N0), 0.5, 1.0,
     "nfa decays over the index where the flat twin's level does", :bound, nothing),
    ("fixed permit cap, shrinking", DS, (carbon = :ets, carbon_levy = :fuel,
     ets_clearing = :auxiliary), BOUND_CAP, 1.0, 0.5, "recorded CO2 at or below the fixed cap",
     :bound, nothing),
    ("curve slope, fast growth", DS, (labour = phillips_real(),), (labour_index = :none,),
     1 / 1.5, 1.5, "by at most the intercept's gap over the curve's slope", :bound, nothing),
    ("curve slope beside the committed drift", DSL, (les = true, labour = phillips_real()),
     (labour_index = :none,), 1.0, 1.5, "by at most the intercept's gap over the curve's slope",
     :none, nothing),
    ("inventory lag, fast growth", DS, (;), (scale_lags = :raw, inventory_rule = :output), 1.5,
     1.0, "inventory_rule = :output off its trend on the lag's side, by at most the index's \
     growth", :bound, nothing)]

@testset "check_growth at the ends of its range: $name" for
        (name, d, mo, dk, n, a, check, form, dev) in RANGE_ENDS
    fuel = get(mo, :carbon_levy, :output) === :fuel ? BOUND_FUEL : ()
    c = test_warns(() -> cg(d, mo, dk; n, a, ratios = false), fuel...;
                   allow = (FUNDS_NOTE, AUTO_EMISSIONS...))
    r = only(eachrow(c.laws[c.laws.check .== check, :]))
    @test r.form === form
    if form === :none
        # the committed drift moves the basket: the mix reads the LES law, the slope no bound
        @test r.verified === missing && !isempty(r.reason)
        lw = c.laws[startswith.(c.laws.check, "LES spending over committed"), :]
        @test nrow(lw) == 2 && all(isequal(true), lw.verified)
        @test c.laws_verified === missing
    else
        @test r.verified === true && c.ok === true
        dev === nothing || @test r.deviation ≈ dev rtol = 1e-6
    end
    name == "inventory lag, fast growth" && @test r.deviation < 0.97
    startswith(name, "curve slope, fast") && @test r.deviation > 0.999
end

@testset "check_growth refuses a solved build, not a reset one" begin
    mm, dy = cg_build(DS, (;)), dynoff(n_periods = 2)
    c0 = check_growth(mm, dy; ratios = false)
    @test c0.ok === true
    msg =
        r"^check_growth runs copies of an unsolved build, and mm has been used since it was built or last reset; call reset_model!\(mm\) or build it afresh$"
    run_dynamics(mm, dy)
    @test_throws msg check_growth(mm, dy)
    # a reset build checks as the fresh one did, its copy too
    reset_model!(mm)
    @test isequal(check_growth(mm, dy; ratios = false), c0)
    @test isequal(check_growth(deepcopy(mm), dy; ratios = false), c0)
    run_dynamics(mm, dy)
    @test_throws msg check_growth(mm, dy)
end

@testset "check_growth: a truncating run" begin
    d = test_warns(() -> load_data(datadir("small_one_region")), r"^consumer_tax = :auto: ",
                   r"^consumption_prices = :auto: "; allow = LOAD_NOTES)
    mm = cg_build(d, (;))
    dy = dynoff(n_periods = 3, pwm = (s, t) -> t >= 2 ? 1.2 : 1.0, solve_continuation = :none)
    c = test_warns(() -> check_growth(mm, dy),
                   r"^period \d+: [A-Z_]+; trajectory truncated at period \d+$")
    @test c.ok === false
    # the shock stops the flat path and the user's, at the status named; the grown run solves on
    tr = r"^the flat twin truncates at period 1 of 3, as period 2 ends with status [A-Z_]+$"
    @test any(s -> occursin(tr, s), c.notes)
end

@testset "the frame builds the hand-written paths" begin
    o = ModelOptions(baseline_scale = true)
    mm = build(DS, o)
    one2 = (r, t) -> 1.0
    unset(dy) = _with(dy; scale = one2, scale_pop = one2, kref = one2, scale_external = t -> 1.0)
    drv(dy) = [[dy.scale(r, t) for r in DS.regions, t in 1:5];
               [dy.scale_pop(r, t) for r in DS.regions, t in 1:5];
               [dy.kref(r, t) for r in DS.regions, t in 1:5]; dy.scale_external.(1:5)']
    for (dy, _) in (extensive(o, G), intensive(o, G))
        fd = growth_frame(mm, unset(dy))
        @test drv(fd) == drv(dy)
        a, b = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), fd)
        @test all(isequal(getfield(a, f), getfield(b, f)) for f in keys(a))
    end
    # mixed growth: the frame's scale is n^(t-1) a^(t-1), the hand path (n a)^(t-1)
    dy, ix = mixed(o, 1.01, 1.015)
    fd = growth_frame(mm, unset(dy))
    @test drv(fd) ≈ drv(dy) rtol = 1e-15
    a, b = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), fd)
    @test isempty(growth_off_path(growth_deviations(b, ix, mm, fd)))
    @test maximum(abs, b.regional.gdp ./ a.regional.gdp .- 1) < 1e-12
end


@testset "pairwise growth: $(a[1]) with $(b[1]), anchor = :$anc" for (a, b) in PAIRS,
        anc in (:off, :require)
    check_pair(a, b; anchor = anc)
end

# the permit's imported carbon is in the importer's CO2, so the identity reads it
@testset "check_growth: a permit cap over imported carbon, $clr clearing" for
        clr in (:auxiliary, :secant)
    ne = length(OPEN.sectors)
    jm = findfirst(i -> OPEN.imp0[i] > 0 && OPEN.co2[i] > 0 && any(>(0), OPEN.Z0[:, i]), 1:ne)
    o = (REG..., esub_imp = 2.0, carbon = :ets, carbon_levy = :fuel, ets_clearing = clr,
         carbon_import_content = Dict(OPEN.sectors[jm] => 0.5 * OPEN.co2[jm] / OPEN.imp0[jm]))
    mm = test_warns(() -> cg_build(OPEN, o),
                    r"^carbon_levy = :fuel prices \S+ of benchmark emissions on the fuel legs;",
                    (:info, r"^no fuel account for "); allow = AUTO_EMISSIONS,
                    min_level = Test.Logging.Info)
    @test any(!iszero, import_carbon(OPEN, mm.opts))
    fit = clr === :secant ? (ets_rtol = ETS_RTOL_FIT,) : (;)
    dy = dynoff(; n_periods = 5, ets_cap = t -> 0.95 * sum(OPEN.co2), ets_cap_index = :fixed,
                fit...)
    c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = AUTO_EMISSIONS)
    @test c.laws.check == ["covered emissions at the fixed cap"] && c.laws.form == [:identity]
    @test c.ok === true && only(c.laws.deviation) <= (clr === :secant ? ETS_RTOL_FIT : 1e-14)
end

@testset "the growth frame refuses productivity drivers it cannot weigh" begin
    mm = build(DS, ModelOptions(baseline_scale = true))
    fd = _gf_data(mm)
    l0 = copy(fd.l0)
    l0[collect(fd.J[1])] .= 0.0
    dy(f) = dynoff(n_periods = 3, phil = f)
    frame(f) = _growth_frame(merge(fd, (; l0)), dy(f), :regions, :linked, String[], GF_NAMES)
    @test_throws Regex("^growth frame: period 2: region RegionA has no benchmark labour to weigh " *
                       "its phil by, and they differ; give them one path in that region\$") frame(
        (s, t) -> s == fd.sectors[first(fd.J[1])] ? 1.02 : 1.0)
    # one path in the region needs no weights, and is the index itself
    @test frame((s, t) -> startswith(s, "RegionA") ? 1.02 : 1.0).scale("RegionA", 2) == 1.02
end

# the status claims, on a frame written to each case
"A status frame of two periods, the second as `kw` sets it on a clean solved row."
function status_frame(; kw...)
    row = (period = 2, status = "LOCALLY_SOLVED", budget_iters = 3, budget_resid = 1e-12,
           fiscal_iters = 2, fiscal_resid = 1e-12, ets_iters = 4, ets_resid = 1e-13,
           steer_steps = 1, steer_gap = 0.5, steer_noise = NaN, twin_status = "LOCALLY_SOLVED",
           nfa_steps = 1, nfa_residual = 1e-6, nfa_departure = 1e-6, nfa_tol = 1e-5)
    one = merge(row, (period = 1, budget_iters = 0, budget_resid = NaN, fiscal_iters = 0,
                      fiscal_resid = NaN, ets_iters = 0, ets_resid = NaN, steer_steps = 0,
                      steer_gap = NaN, nfa_steps = 0, nfa_residual = NaN, nfa_departure = NaN))
    return DataFrame([one, merge(row, kw)])
end

@testset "status claims fail where a run fails them" begin
    dy = dynoff(ets_rtol = ETS_RTOL_FIT)
    claim(c; n = 1, kw...) = _status_claim(status_frame(; kw...), c, dy, n)
    cs = [c for (c, k) in GROWTH_CLASSES[:status] if k === :claim]
    # a clean run holds every claim, the benchmark's NaN rows due nowhere
    @test all(c -> claim(c) <= 1, cs)
    # a period solved to optimality is solved, as the run accepts it
    @test claim(:status; status = "OPTIMAL") == 0
    @test claim(:twin_status; twin_status = "OPTIMAL") == 0
    @test claim(:status; status = "INFEASIBLE") == Inf
    # a residual is due where its loop ran
    for (c, ic) in ((:budget_resid, :budget_iters), (:fiscal_resid, :fiscal_iters),
                    (:ets_resid, :ets_iters))
        @test claim(c; (c => NaN,)...) == Inf
        @test claim(c; (c => NaN, ic => 0)...) == 0
    end
    @test claim(:steer_gap; steer_gap = NaN) == Inf
    @test claim(:nfa_residual; nfa_residual = NaN) == Inf
    # at the standard detail no tolerance reads a residual, so a reading fails its claim
    @test _status_claim(select(status_frame(), Not(:nfa_tol)), :nfa_residual, dy, 1) == Inf
    # a loop at its cap fails unless its residual met the tolerance there
    @test claim(:budget_iters; budget_iters = BUDGET_MAX_ITER, budget_resid = 1e-3) == Inf
    @test claim(:budget_iters; budget_iters = BUDGET_MAX_ITER) == 1
    @test claim(:fiscal_iters; fiscal_iters = FISCAL_MAX_ITER - 1, fiscal_resid = 1e-3) == Inf
    # the secant's budget at the fit's tolerance is its own, past the default loop's
    nb = _ets_budget(ETS_RTOL_FIT)
    @test nb > ETS_MAX_ITER && claim(:ets_iters; ets_iters = ETS_MAX_ITER + 1) < 1
    @test claim(:ets_iters; ets_iters = nb, ets_resid = 1e-9) == Inf
    # the steer's cap follows its agents, and at it a gap within one tolerance and the noise is met
    sc1 = steer_max_steps(1)
    @test claim(:steer_steps; steer_steps = steer_max_steps(3) - 1, n = 3) < 1
    @test claim(:steer_steps; steer_steps = sc1, n = 1) == 1
    @test claim(:steer_steps; steer_steps = sc1, steer_gap = 1.5, n = 1) == Inf
    @test claim(:steer_steps; steer_steps = sc1, steer_gap = 1.5, steer_noise = 0.6, n = 1) == 1
    @test claim(:steer_steps; steer_steps = sc1, steer_gap = 1.7, steer_noise = 0.6, n = 1) == Inf
    # the foreign rate's cap is met where its residual is within the reading's tolerance
    @test claim(:nfa_steps; nfa_steps = NFA_READ_MAX_STEPS) == 1
    @test claim(:nfa_steps; nfa_steps = NFA_READ_MAX_STEPS, nfa_residual = -2e-5) == Inf
    @test _status_claim(select(status_frame(nfa_steps = NFA_READ_MAX_STEPS), Not(:nfa_tol)),
                        :nfa_steps, dy, 1) == Inf
end
