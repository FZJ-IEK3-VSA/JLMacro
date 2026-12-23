@isdefined(OPEN) || include(joinpath(@__DIR__, "growth_check_setup.jl"))

const PRESETS = (:fixed_nominal_wage, :fixed_real_wage, :nominal_wage_curve, :real_wage_curve,
                 :phillips_nominal, :phillips_real, :full_employment)

@testset "intensive growth is balanced: $name" for (name, mo) in
        [[(string(p), (labour = getfield(@__MODULE__, p)(),)) for p in PRESETS];
         ("skills by_skill slack", (skills = true, labour_slack = :by_skill));
         ("mixed closure", (labour = LabourClosure(beta = [Inf, 0.1, 0.1]),))]
    o = ModelOptions(; baseline_scale = true, mo...)
    dy, ix = intensive(o, G)
    res = balanced("intensive $name", build(DS, o), dy, ix)
    rg = res.regional
    for r in DS.regions
        @test rg.wage[rg.region .== r] ≈ G .^ (0:4) .* rg.wage[rg.region .== r][1] rtol = 1e-7
        e = rg.employment[rg.region .== r]
        @test e ≈ fill(e[1], 5) rtol = 1e-7
    end
end

# committed spending rides its index, so off extensive growth surplus income follows no one index
@testset "intensive growth under LES: committed_index = :$ci" for ci in (:scale, :population,
                                                                         :fixed)
    o = ModelOptions(; baseline_scale = true, les = true)
    dy, ix = intensive(o, G; committed_index = ci)
    mm = build(DSL, o)
    res = balanced("intensive les $ci", mm, dy, ix)
    w = GROWTH_WORST["intensive les $ci"]
    @test [c for (_, c, _) in growth_unindexed(w)] ==
          (ci === :scale ? Symbol[] : [:supernumerary_income])
    @test w[(:sectoral, :household_committed_spending)] < 1e-13
    # read on the scale, committed spending held on population or its level misses by 0.0762
    wq = growth_deviations(res, (ix..., over = Dict((:sectoral, :household_committed_spending) =>
                                                    :q)), mm, dy)
    @test (wq[(:sectoral, :household_committed_spending)] > 7e-2) == (ci !== :scale)
    ci === :scale && continue
    # check_growth reports the column unread, its law in force, and does not pass it
    c = cg(DSL, (les = true,), (committed_index = ci,); n = 1.0, a = G, ratios = false)
    r = only(eachrow(c.columns[c.columns.column .== :supernumerary_income, :]))
    @test r.class === :unindexed && !r.ok && r.deviation === missing
    @test r.reason == "supernumerary income is spending on the scale less committed spending \
        on committed_index = :$ci, which leaves the scale on this path, so it follows no one index"
    @test c.ok === true && !c.balanced && c.laws_verified === true
end

@testset "mixed growth, population and productivity, is balanced" begin
    o = ModelOptions(baseline_scale = true)
    dy, ix = mixed(o, 1.01, 1.015)
    res = balanced("mixed", build(DS, o), dy, ix)
    w = res.regional.wage[res.regional.region .== "RegionA"]
    @test w ≈ 1.015 .^ (0:4) .* w[1] rtol = 1e-7
end

@testset "labour_index = :none lets productivity growth move unemployment" begin
    o = ModelOptions(baseline_scale = true, labour = phillips_real())
    held, moved = (run_dynamics(build(DS, o), first(intensive(o, G; labour_index = li)))
                   for li in (:productivity, :none))
    for r in DS.regions
        u = reg(moved, :unemployment, r)
        # the curve's lagged wage lags productivity, so firms hire past the rate's base
        @test all(u[2:end] .< u[1] - 1e-3)
        @test reg(held, :unemployment, r) ≈ fill(u[1], 5) rtol = 1e-9
    end
end

@testset "scale_lags = :raw leaves a scarred household behind its trend" begin
    o = ModelOptions(baseline_scale = true, household = :rule)
    trend = G .^ (0:4)
    for (sl, dev) in ((:adjusted, 1e-9), (:raw, -1e-3))
        res = run_dynamics(build(DS, o), first(extensive(o, G; closure = :scarred,
                                                         scale_lags = sl)))
        for r in DS.regions
            c = reg(res, :consumption, r) ./ trend ./ reg(res, :consumption, r)[1] .- 1
            sl === :raw ? (@test all(c[2:end] .< dev)) : (@test maximum(abs, c) < dev)
        end
    end
end

"Each sector's output over its benchmark and the index, period T."
relout(res, d, s) = (n = length(d.sectors); res.sectoral.output[(end - n + 1):end] ./
                                            res.sectoral.output[1:n] ./ s)

@testset "committed quantities off the index drift the consumption mix" begin
    o = ModelOptions(baseline_scale = true, les = true)
    base = build(DBL, o)
    sc = G^4
    lr(ci; kw...) = relout(run_dynamics(deepcopy(base), first(extensive(o, G;
                                        committed_index = ci, kw...))), DBL, sc)
    spread(x) = maximum(x) - minimum(x)
    @test spread(lr(:population)) < 1e-9
    fx = lr(:fixed)
    @test spread(fx) > 1e-2
    # committed shares by sector: necessities lose ground as income outgrows the floor
    cs = [sum(DBL.cons0[j, :]) > 0 ? sum(DBL.gamma0[j, :]) / sum(DBL.cons0[j, :]) : NaN
          for j in eachindex(DBL.sectors)]
    ok = .!isnan.(cs)
    md = sort(cs[ok])[cld(count(ok), 2)]
    hi = ok .& (cs .> md)
    lo = ok .& (cs .<= md)
    @test sum(fx[hi]) / count(hi) < sum(fx[lo]) / count(lo) - 1e-3
    # population held, scale growing: :population commits what :fixed does, and the mix drifts
    oi = ModelOptions(baseline_scale = true, les = true)
    int(ci) = relout(run_dynamics(deepcopy(base), first(intensive(oi, G; committed_index = ci))),
                     DBL, sc)
    ip = int(:population)
    @test ip ≈ int(:fixed) rtol = 1e-10
    @test spread(ip) > 1e-2
    @test spread(int(:scale)) < 1e-9
end

@testset "cap_index = :fixed lets the cap bind harder each period" begin
    o = ModelOptions(baseline_scale = true, cap_sectors = [CAPPED])
    base = build(DS, o)
    jx, n = findfirst(==(CAPPED), DS.sectors), length(DS.sectors)
    rent = Float64[]
    for T in 3:5
        mm = deepcopy(base)
        dy = first(extensive(o, G; n_periods = T, caps = cap95, cap_index = :fixed))
        res = run_dynamics(mm, dy)
        push!(rent, value(mm.m[:RATION][CAPPED]))
        T == 5 && @test res.sectoral.output[jx:n:end][2:end] ≈ fill(0.95, 4) rtol = 1e-9
        # the check's reading: the capped output at its fixed cap, against the flat twin
        rf = run_dynamics(deepcopy(base), flat(dy))
        @test growth_cap_residual(base, dy, res, rf) <= 1e-9
    end
    @test all(diff(rent) .> 1e-3)
    mo = deepcopy(base)
    run_dynamics(mo, first(extensive(o, G; caps = cap95, cap_index = :output)))
    @test value(mo.m[:RATION][CAPPED]) < rent[end] - 1e-2
end

@testset "ets_cap_index = :fixed raises the permit price with the economy" begin
    for clr in (:secant, :auxiliary)
        o = ModelOptions(baseline_scale = true, carbon = :ets, ets_clearing = clr)
        base = build(DS, o)
        price(mm) = clr === :secant ? value(mm.m[:CTAX][DS.sectors[1]]) : value(mm.m[:ETSP])
        # the secant cleared to the fit's tolerance, so the price meets the matrix's
        fit = clr === :secant ? (ets_rtol = ETS_RTOL_FIT,) : (;)
        dk(ix, T) = first(extensive(o, G; n_periods = T, ets_cap = ets_cap95, ets_cap_index = ix,
                                    fit...))
        p(ix, T; f = identity) = (mm = deepcopy(base); run_dynamics(mm, f(dk(ix, T))); price(mm))
        pf = [p(:fixed, T) for T in 2:5]
        @test all(diff(pf) .> 0.05 * pf[1])
        # on the index the price is the flat economy's
        ps = p(:scale, 5)
        @test ps ≈ p(:scale, 5; f = flat) rtol = 1e-7
        @test pf[end] > 1.5 * ps
        # covered emissions at the fixed cap: the secant's tolerance, the solve's (2.4e-15) else
        dy = dk(:fixed, 5)
        res = run_dynamics(deepcopy(base), dy)
        @test growth_ets_residual(base, dy, res)[1] <= (clr === :secant ? dy.ets_rtol : 1e-14)
        # a cap that grows with the index breaks the fixed cap's law by its growth, 8.2e-2
        bad = run_dynamics(deepcopy(base), _with(dy; ets_cap_index = :scale))
        @test growth_ets_residual(base, dy, bad)[1] > 5e-2
    end
end

"Debt, NFA, GDP, the deficit and CPI weights of a stock-law run by period, its build and run."
function stock_run(sp; i = 0.03, j = 0.02, D0 = 0.2 * sum(DS.bhi_r),
                   N0 = 0.1 * DS.bhi_r[1] .* [1.0, -1.0, 0.0])
    o = ModelOptions(baseline_scale = true)
    mm = build(DS, o)
    dy = first(extensive(o, G; debt0 = D0, nfa0 = N0, debt_interest = i, nfa_interest = j,
                         debt_feedback = :none, nfa_feedback = :none, stock_path = sp))
    res = run_dynamics(deepcopy(mm), dy)
    m(c) = reshape(res.regional[!, c], length(DS.regions), :)
    cpi = m(:cpi)
    ap = vec(sum(DS.c0_r .* cpi ./ cpi[:, 1]; dims = 1)) ./ sum(DS.c0_r)
    return (D = m(:debt)[1, :], N = m(:nfa), Y = vec(sum(m(:gdp); dims = 1)),
            def = m(:deficit)[1, :], tb = m(:exports) .- m(:imports), ap, D0, N0, mm, dy, res)
end

@testset "stock laws on a balanced path" begin
    # unfunded incidences, no debt or NFA feedback, the trade basis: today's recursion
    s = G .^ (0:4)
    for sp in (:law, :constant_ratio)
        (; D, N, Y, def, tb, ap, D0, N0, mm, dy, res) = stock_run(sp)
        cr = sp === :constant_ratio
        @test D[1] == D0 && N[:, 1] == N0
        # the recursion written out: under :constant_ratio the coupon is on the departure only
        for t in 2:5
            dl = cr ? D[t - 1] - D0 * s[t - 1] : D[t - 1]
            dx = 1.03 * dl + (cr ? D0 * s[t] : 0.0) + def[t] - def[1] * ap[t] * s[t]
            @test abs(D[t] - dx) <= 1e-9 * Y[t]
            nl = cr ? N[:, t - 1] .- N0 .* s[t - 1] : N[:, t - 1]
            nx = 1.02 .* nl .+ (cr ? N0 .* s[t] : 0.0) .+ tb[:, t] .- tb[:, 1] .* s[t]
            @test maximum(abs, N[:, t] .- nx) <= 1e-9 * Y[t]
        end
        # the check's reading of the same recursion
        @test growth_stock_residual(mm, dy, res, :debt)[1] <= 1e-9
        @test growth_stock_residual(mm, dy, res, :nfa)[1] <= 1e-9
        # a stock off its recursion by a millionth of world GDP is read as off
        bad = deepcopy(res)
        p5 = bad.regional.period .== 5
        bad.regional.debt[p5] .+= 1e-6 * Y[end]
        bad.regional.nfa[p5] .+= 1e-6 * Y[end]
        @test growth_stock_residual(mm, dy, bad, :debt)[1] > 1e-7
        @test growth_stock_residual(mm, dy, bad, :nfa)[1] > 1e-7
        # on the law the coupon moves the deficit off its base; on the ratio no departure pays one
        e = abs(def[5] - def[1] * ap[5] * s[5])
        sp === :law ? (@test e > 1e-4 * abs(D[5])) : (@test e <= 1e-9 * abs(D[5]))
    end
    # without interest the flows stay on their bases and each law has its closed form
    (; D, N, Y, D0, N0) = stock_run(:law; i = 0.0, j = 0.0)
    @test D ≈ fill(D0, 5) rtol = 1e-9
    @test N ≈ N0 .* ones(5)' atol = 1e-9 * Y[1]
    (; D, N, Y, D0, N0) = stock_run(:constant_ratio; i = 0.0, j = 0.0)
    @test D ≈ D0 .* s rtol = 1e-9
    @test N ≈ N0 .* s' atol = 1e-9 * Y[1]
    @test D ./ Y ≈ fill(D[1] / Y[1], 5) rtol = 1e-9
end

@testset "unequal regional growth: $agents agents" for (agents, mo) in
        (("national", (;)), ("regional", REG))
    fr(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
    o = ModelOptions(; baseline_scale = true, mo...)
    mm = build(DS, o)
    res = test_warns(() -> run_dynamics(mm, dynoff(n_periods = 5, lref = fr, kref = fr,
        scale = fr, scale_pop = fr, scale_external = PW(1.01))))
    @test nrow(res.agg) == 5
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    rg = res.regional
    share = [sum(rg.gdp[(rg.period .== t) .& (rg.region .== "RegionA")]) /
             sum(rg.gdp[rg.period .== t]) for t in 1:5]
    @test all(diff(share) .> 0)
    for t in 1:5, c in (:consumption, :exports, :imports, :co2)
        @test res.agg[t, c] ≈ sum(rg[rg.period .== t, c]) rtol = 1e-9
    end
end

@testset "frozen copies hold the scale drivers" begin
    dy = DynOptions(scale = (r, t) -> 1.0 + t, scale_pop = (r, t) -> 2.0 + t,
                    scale_external = t -> 3.0 + t)
    fz = _frozen(dy, 3)
    @test fz.scale("RegionA", 7) == 4.0
    @test fz.scale_pop("RegionB", 9) == 5.0
    @test fz.scale_external(11) == 6.0
    @test _frozen(DynOptions(kref = (r, t) -> 1.0 + t), 3).kref("RegionA", 9) == 4.0
    @test all(in(DRIVER_FIELDS), (:scale, :scale_pop, :scale_external, :kref))
end

@testset "check_growth: balanced on $name, anchor = :$anc" for (name, d, mo) in
        (("the default build", DS, (;)), ("example_big", DB, (;)),
         ("full_employment", DS, (labour = full_employment(),))), anc in (:off, :require)
    c = cg(d, mo, (anchor = anc,))
    @test c.ok === true && c.balanced_expected && isempty(c.notes)
    # a column a frame gains is named here until it is given a class
    @test c.columns.column[c.columns.class .=== :unclassified] == Symbol[]
    @test all(c.columns.ok)
    @test issubset((:agg, :regional, :sectoral, :status), unique(c.columns.frame))
    @test maximum(skipmissing(c.columns.deviation)) < 1e-7
    # the scale at one: exactly where idle, to its solves' rounding where it acts
    @test c.anchor === nothing || abs(c.anchor - 1) <= (anc === :off ? 0.0 : 2e-13)
    # drivers at one: the user's run is flat
    @test nrow(c.ratios) > 0 && maximum(c.ratios.max_change) < 1e-9
end

const CG_NOTED = [
    ((labour = phillips_real(),), (labour_index = :none,), "labour_index = :none: the wage \
     rule is not per efficiency unit, so productivity growth moves unemployment"),
    ((household = :rule,), (closure = :scarred, scale_lags = :raw), "scale_lags = :raw: lagged \
     levels enter unscaled, so the rules that read them fall behind their trend: the scarred \
     household rule"),
    ((cap_sectors = [CAPPED],), (caps = cap95, cap_index = :fixed), "cap_index = :fixed: the \
     output cap holds its benchmark level, so it binds harder each period")]

@testset "check_growth: a law off the balanced path is noted" begin
    for (mo, dk, note) in CG_NOTED
        c = cg(DS, mo, dk; ratios = false)
        # off the path as its law states: each law's checks hold, so the verdict is true
        @test c.ok === true && c.laws_verified === true && !c.balanced && !c.balanced_expected
        @test c.notes == [note] && c.ratios === nothing
        @test !all(c.columns.ok)
    end
    # a broken frame: capital = :user with no kref path leaves the stock behind, on the user's
    c = cg(DS, (;); capital = :user)
    @test c.ok === true && c.notes == ["capital = :user: kref is the user's own path, and the \
        stock is balanced only where it follows scale"]
    bad = Set(zip(c.columns.frame[.!c.columns.ok], c.columns.column[.!c.columns.ok]))
    @test (:regional, :capital) in bad && (:regional, :rental) in bad
    # capital_growth = :none balances on one base only, and is checked against its period one
    kb = kbase_at(ModelOptions(; baseline_scale = true, REG...), 1.01^2, DEPRECIATION_DEFAULT)
    for (dk, bal) in (((;), false), ((capital_base = kb,), true))
        c = cg(DS, REG, (capital_accum = true, capital_growth = :none, dk...); ratios = false)
        @test c.ok === true && c.balanced === bal && !c.balanced_expected
        @test c.laws_verified === true
        @test c.notes == ["capital_growth = :none: the stock grows at g only on the base (i - di) \
            / (depreciation + g - 1), which no flat twin shares, so the run is checked against its \
            own period one"]
    end
    # with no growth the default base is the balanced one
    c = cg(DS, (;), (capital_accum = true, capital_growth = :none); n = 1.0, a = 1.0,
           ratios = false)
    @test c.ok === true && c.balanced_expected
    @test cg(DS, (;), (capital_accum = true,); ratios = false).ok === true
end

const SHOCK23 = (epsilon = (r, t) -> 2 <= t <= 3 ? 0.1 : 0.0,)

# data, options, drivers, keywords, and each law check's expected verdict and form in order
const CG_LAWS = [
    ("labour_index", DS, (labour = phillips_real(),), (labour_index = :none,), (;),
     [true, true], [:bound, :bound]),
    ("cap_index", DS, (cap_sectors = [CAPPED],), (caps = cap95, cap_index = :fixed), (;),
     [true], [:identity]),
    ("capital user", DS, (;), (;), (capital = :user,), [true], [:identity]),
    ("capital_growth national", DS, (;), (capital_accum = true, capital_growth = :none), (;),
     [true], [:identity]),
    ("capital_growth regional", DS, REG, (capital_accum = true, capital_growth = :none), (;),
     [true], [:identity]),
    ("ets secant", DS, (carbon = :ets,), (ets_cap = ets_cap95, ets_cap_index = :fixed), (;),
     [true], [:identity]),
    ("ets auxiliary", DS, (carbon = :ets, ets_clearing = :auxiliary),
     (ets_cap = ets_cap95, ets_cap_index = :fixed), (;), [true], [:identity]),
    ("committed fixed", DBL, (les = true,), (committed_index = :fixed,), (;), [true, true],
     [:identity, :bound]),
    ("interest", DS, (;), (debt0 = D0, nfa0 = N0, DI..., NI..., debt_feedback = :none,
     nfa_feedback = :none), (;), [true, true], [:identity, :identity]),
    ("interest paid by the government", DS, (;), (debt0 = D0, DI...,
     debt_interest_incidence = :government, debt_feedback = :none), (;), [true], [:identity]),
    ("interest on the current account", DS, SRC, (nfa_basis = :current_account, nfa0 = N0,
     NI..., nfa_feedback = :none), (;), [true], [:identity]),
    ("interest on a departure from the ratio", DS, (;), (CR..., debt0 = D0, DI...,
     debt_feedback = :none, SHOCK23...), (;), [true], [:identity]),
    ("displaced debt", DS, (;), (DI..., debt_feedback = :path, debt0 = D0), (;),
     [true, true, true], [:identity, :identity, :bound]),
    ("displaced debt on its ratio", DS, (;), (CR..., DI..., debt_feedback = :path, debt0 = D0),
     (;), [true, true], [:identity, :identity]),
    ("displaced debt departing its ratio", DS, (;), (CR..., debt_feedback = :path, debt0 = D0,
     SHOCK23...), (;), [true, true], [:identity, :bound]),
    ("displaced debt, ratio basis", DS, (;), (RB..., debt_feedback = :path, debt0 = D0), (;),
     [true, true], [:identity, :identity]),
    ("displaced debt with a coupon, ratio basis", DS, (;), (RB..., DI..., debt_feedback = :path,
     debt0 = D0), (;), [true, true, true], [:identity, :identity, :identity]),
    ("displaced nfa, ratio basis", DS, REG, (RB..., nfa_feedback = :consumption, nfa0 = N0),
     (;), [true, true], [:identity, :bound]),
    ("displaced nfa", DS, REG, (NI..., nfa_feedback = :consumption, nfa0 = N0), (;),
     [true, true, true], [:identity, :identity, :bound]),
    ("displaced nfa on its ratio", DS, REG, (CR..., NI..., nfa_feedback = :consumption,
     nfa0 = N0), (;), [true, true], [:identity, :identity]),
    ("debt_target national", DS, BAL, DT_SPEC, (;), [true, true], [:identity, :identity]),
    ("debt_target regional", DS, (; REG..., DT...), DT_SPEC, (;), [true, true],
     [:identity, :identity]),
    ("debt_target holding", DS, BAL, (DT_SPEC..., debt_target_base = :target_holding,
     anchor = :require), (;), [true, true], [:identity, :identity]),
    ("debt_target, ratio basis", DS, BAL, (; DT_SPEC..., RB...), (;), [true, true],
     [:identity, :identity]),
    ("debt_target holding, ratio basis", DS, BAL, (DT_SPEC..., RB...,
     debt_target_base = :target_holding, anchor = :require), (;), [true, true],
     [:identity, :identity]),
    ("external user", DS, (;), (;), (external = :user,), [true], [:identity])]

@testset "check_growth: each law in force is checked, $name, anchor = :$anc" for
        (name, d, mo, dk, kw, v, f) in CG_LAWS, anc in (:off, :require)
    # a cell that names its anchor keeps it
    c = cg(d, mo, (; anchor = anc, dk...); ratios = false, kw...)
    @test isequal(c.laws.verified, v) && c.laws.form == f
    @test all(r -> r.verified !== missing || !isempty(r.reason), eachrow(c.laws))
    @test isequal(c.laws_verified, all(isequal(true), v) ? true : missing)
    # balanced, or off the path as each law states
    @test isequal(c.ok, c.balanced || c.laws_verified === true ? true : missing)
    @test !c.balanced_expected && length(unique(c.laws.law)) == length(c.notes)
end

@testset "check_growth: the levy under an active anchor reads the anchor's level" begin
    mm = cg_build(DS, (DT..., fiscal_instrument = :lump_sum))
    c = check_growth(mm, DynOptions(; n_periods = 4, DT_SPEC...); ratios = false)
    @test isequal(c.laws.verified, [true, true]) && c.laws_verified === true && c.ok === true
    @test c.laws.check[2] == "debt_target levy" && c.laws.reason[2] == ""
    # the grown run the check reads: the anchor acts and its scale leaves one, to 1.078
    dy = growth_frame(mm, DynOptions(; n_periods = 4, DT_SPEC..., report_detail = :extended,
                                     sector_accounts = true, agg_units = :level,
                                     lref = (r, t) -> 1.01^(t - 1), phil = (s, t) -> 1.01^(t - 1)))
    m = deepcopy(mm)
    res = run_dynamics(m, dy)
    @test value(m.m[:ANCW]) == 1 && c.anchor == res.status.anchor_scale[end]
    @test maximum(abs, res.status.anchor_scale .- 1) > 5e-2
    # read at the anchor's level the levy holds (5.6e-17); read without it, it misses by 4.5e-3
    @test growth_levy_residual(mm, dy, res; anchored = true)[1] <= 1e-15
    @test growth_levy_residual(mm, dy, res)[1] > 1e-3
end

@testset "check_growth: labour_index = :none names the migration it moves" begin
    c = cg(DS, (labour = phillips_real(),), (labour_index = :none, migration = :flow,
           mig_wage_elast = 0.05, mig_ur_elast = 0.05); ratios = false)
    @test first(c.notes) == "labour_index = :none: the wage rule is not per efficiency unit, so \
        productivity growth moves unemployment, and persons migrate after the unemployment it \
        moves"
end

# an anchored solve accepted off its twin's anchor is named, and a polished one is not
@testset "check_growth points at an anchor solve that leaves its twin's" begin
    mo = (CA..., BAL..., fiscal_instrument = :ty)
    go(x...) = test_warns(() -> cg(accounts_data(), mo, (; anchor = :require, x...); T = 4,
                                   ratios = false), CORP...; allow = AUTO_EMISSIONS)
    c = go()
    @test c.ok === false && filter(x -> occursin(PAIR_ANCHOR_NOTE, x), c.notes) ==
        ["period 4: the anchor scale leaves its flat twin's by 5.05e-10, a solve accepted at the \
          solver's tolerance that moves nominal values off the path; polish_tol solves each \
          period again at a tighter one"]
    c = go(:polish_tol => 1e-7)
    @test c.ok === true && c.balanced && !any(x -> occursin(PAIR_ANCHOR_NOTE, x), c.notes)
    # past rounding: 4e-14 on a clean solve passes, 5.05e-10 does not
    st(x) = (status = DataFrame(period = 1:4, anchor_scale = [1.0, 1.0, 1.0, x]),)
    @test _gc_anchor_note(st(1 + 4e-14), st(1.0)) === nothing
    @test occursin(PAIR_ANCHOR_NOTE, _gc_anchor_note(st(1 + 5.05e-10), st(1.0)))
end

@testset "check_growth warns of a polish under the rounding floor once, for its largest reach" begin
    mo = (CA..., BAL..., fiscal_instrument = :ty)
    # heads and productivity at 1.01 over four periods take example_big's 1.04e8 to 1.11e8
    under =
        r"^polish_tol = 1\.0e-13 is under the rounding floor of 9\.85e-8 that the largest value the run reaches, 1\.11e8, leaves in the solve's residuals, so its polishes there fail; raise polish_tol, or load the table with scale = 1\.0e6$"
    logs, _ = Test.collect_test_logs() do
        cg(accounts_data(), mo, (; anchor = :require, polish_tol = 1e-13); T = 4, ratios = false)
    end
    miss =
        r"^period \d: a solve polished at polish_tol = 1\.0e-13 ends SLOW_PROGRESS at a residual of [\d.e-]+, under its first solution's [\d.e-]+, so the polished point is kept; raise polish_tol$"
    check_logs(logs, under, miss, CORP...; allow = AUTO_EMISSIONS)
    @test count(l -> occursin(under, string(l.message)), logs) == 1
end

@testset "check_growth names polish_tol where the columns off the path are within the solve" begin
    cols(dev, tl = 1e-9) = DataFrame(frame = [:regional, :sectoral], column = [:nfa, :price],
        class = [:stock, :p], deviation = Union{Missing,Float64}[dev, 1e-10],
        tolerance = Union{Missing,Float64}[tl, 1e-7], ok = [coalesce(dev <= tl, false), true],
        reason = ["", ""])
    mm, un = (d = (scale = 1.0,),), (polish_tol = nothing,)
    # an unpolished run's foreign stock 1.72e-8 off against 1e-9, at 4 eps of 1.11e8 under it
    @test _gc_solve_note(mm, un, cols(1.72e-8), 1.11e8) == "the columns off the path depart by \
        no more than the tolerance the runs are solved to, 1.0e-6, which can leave such \
        departures (the worst, regional nfa, by 1.72e-8 against 1.0e-9); " * "polish_tol = \
        1.0e-9 solves each period again at the check's tolerance, on the table loaded with \
        scale = 100.0, which puts its rounding floor under it"
    # a floor under the check's tolerance needs no scale; one no scale clears names the floor
    @test endswith(_gc_solve_note(mm, (polish_tol = 1e-7,), cols(5e-8), 1e3), "solved to, \
        1.0e-7, which can leave such departures (the worst, regional nfa, by 5.0e-8 against \
        1.0e-9); polish_tol = 1.0e-9 solves each period again at the check's tolerance")
    @test endswith(_gc_solve_note(mm, un, cols(1e-12, 1e-13), 2e3), "polish_tol = 1.78e-12 \
        solves each period again to the rounding floor the run's largest value leaves, above \
        the check's tolerance 1.0e-13")
    # past the solve's tolerance, under a polish as tight as the check, unread or passed: none
    @test _gc_solve_note(mm, un, cols(2e-6), 1.11e8) === nothing
    @test _gc_solve_note(mm, (polish_tol = 1e-9,), cols(1.72e-8), 1.11e8) === nothing
    @test _gc_solve_note(mm, un, cols(missing), 1.11e8) === nothing
    @test _gc_solve_note(mm, un, cols(1e-10), 1.11e8) === nothing
end

# the household's lever is zero without a policy and crosses zero by region under one
@testset "the lever's parts ride the scale on the budgets they land in: $inc" for inc in (
        0.5, :investment)
    o = ModelOptions(; REG..., baseline_scale = true, carbon = :tax,
                     external = FFS(scope = :regional, incidence = inc))
    mm = build(DS, o)
    for cap in (:kref, :accum)
        dy, ix = extensive(o, G; cap, carbon_price = (s, t) -> t >= 2 ? 0.1 * CP : 0.0)
        res, rf = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), flat(dy))
        w = growth_deviations(res, ix, mm, dy; ref = rf)
        @test isempty(growth_off_path(w))
        # measured 1.5e-13 at most on the investment's floor; the levers reach 1.9e5 to 2.8e5
        @test w[(:regional, :foreign_savings)] < 1e-12
        x = res.regional.foreign_savings
        @test maximum(abs, x) > 1e5
        (cap === :kref && inc === :investment) || continue
        # 1.5e-7 of the investor's budget is off the path on it, 7.2e-8 on consumption's
        g, k = res.regional, argmax(abs.(x))
        @test 1.5e-7 * abs(g.investment[k]) / max(abs(x[k]), abs(g.consumption[k])) < 1e-7
        b = deepcopy(res)
        b.regional.foreign_savings[k] += 1.5e-7 * abs(g.investment[k])
        @test growth_deviations(b, ix, mm, dy; ref = rf)[(:regional, :foreign_savings)] > 1e-7
        # where investment most passes the lever (135 times, RoW's), a bump read on investment
        q = [g.period[j] >= 2 ? abs(g.investment[j]) / abs(x[j]) : 0.0 for j in eachindex(x)]
        j = argmax(q)
        @test q[j] > 100
        b = deepcopy(res)
        b.regional.foreign_savings[j] += 1e-9 * abs(g.investment[j])
        # reads 1.0e-9; on the lever's own scale it would read 1.35e-7
        @test 5e-10 < growth_deviations(b, ix, mm, dy; ref = rf)[(:regional, :foreign_savings)] <
              2e-9
    end
end

@testset "the household's foreign-savings lever rides the scale: anchor $anchor" for
        anchor in (:off, :require)
    @test GROWTH_CLASSES[:regional][:foreign_savings] === :lever
    F = (external = FFS(scope = :regional),)
    cpr = (carbon_price = (s, t) -> t >= 2 ? 0.1 * CP : 0.0,)
    for (mo, dk, bound) in ((F, (;), 1e-8), ((F..., carbon = :tax), cpr, 1e-13))
        o = ModelOptions(; baseline_scale = true, mo...)
        mm = build(DS, o)
        dy, ix = extensive(o, G; anchor, dk...)
        res, rf = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), flat(dy))
        dev(r) = growth_deviations(r, ix, mm, dy; ref = rf)[(:regional, :foreign_savings)]
        # unlevered 0.0 here, 7.1e-9 on noise of 9.5e-8 at 1.01; levered 3.5e-14 at most
        @test dev(res) < bound
        x = res.regional.foreign_savings
        dk === (;) && continue
        @test any(<(-1e4), x) && any(>(1e4), x)
        b = deepcopy(res)
        b.regional.foreign_savings[argmax(abs.(x))] *= 1.001
        # a tenth of a percent on the largest lever, read on its region's budget
        @test dev(b) > 1e-6
    end
    # the real-exchange peg's lever solves to noise about its zero twin, past a value's floor
    o = ModelOptions(; baseline_scale = true, external = FRX(scope = :regional),
                     capital_market = :national)
    mm = build(DS, o)
    dy = growth_frame(mm, dynoff(; n_periods = 4, report_detail = :extended, anchor,
                                 lref = (r, t) -> 1.01^(t - 1), phil = (s, t) -> 1.01^(t - 1)))
    res, rf = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), flat(dy))
    devk(k) = growth_deviations(res, (s = t -> 1.01^(2t - 2), n = t -> 1.01^(t - 1),
                                     k = t -> 1.0, over = Dict((:regional, :foreign_savings) =>
                                                               k), law = _growth_law(dy)),
                               mm, dy; ref = rf)[(:regional, :foreign_savings)]
    @test maximum(abs, rf.regional.foreign_savings) == 0
    # 3.6e-6 of noise reads 3.6e-7 on a value's floor, 1.8e-12 on the region's budget
    @test 1e-6 < maximum(abs, res.regional.foreign_savings) < 1e-5
    @test devk(:q) > 1e-7 && devk(:lever) < 1e-11
end

# the lump sum is the fiscal loop's state, settled to current_rtol of government spending
@testset "a zero twin's column: solver noise passes, a mis-indexed level does not" begin
    o = ModelOptions(; baseline_scale = true, BAL..., fiscal_instrument = :lump_sum)
    mm = build(DS, o)
    dy, ix = extensive(o, G)
    res, rf = run_dynamics(deepcopy(mm), dy), run_dynamics(deepcopy(mm), flat(dy))
    c, rg = :fiscal_lump_sum, res.regional
    @test GROWTH_CLASSES[:regional][c] === :qloop
    dev(x) = (b = deepcopy(res); b.regional[!, c] .= x;
              growth_deviations(b, ix, mm, dy; ref = rf)[(:regional, c)])
    t = rg.period
    gv = dy.current_rtol .* res.agg.government[t] .* (dy.agg_units === :legacy ? mm.d.g0 : 1.0)
    # noise within the loop's resolution passes, three times it fails
    @test dev(0.5 .* gv .* (t .> 1)) <= 1e-7
    @test dev(3 .* gv .* (t .> 1)) > 1e-7
    # a millionth of benchmark GDP on the index's growth fails
    @test dev(1e-6 .* (G .^ (t .- 1) .- 1) .* rg.gdp[1]) > 1e-7
end
