@isdefined(GROWTH_CELLS) || include(joinpath(@__DIR__, "growth_setup.jl"))

@testset "extensive growth is balanced: $name" for (name, d, mo, dk, kind) in GROWTH_CELLS
    mm, dy, ix = cell_run(d, mo, dk, kind, G)
    res = balanced(name, mm, dy, ix; ref = kind in (:ref, :refacc))
    if name == "output cap"
        # the cap binds throughout, its output on the index
        @test value(mm.m[:RATION][CAPPED]) > 1e-3
        jx = findfirst(==(CAPPED), DS.sectors)
        out = res.sectoral.output[jx:length(DS.sectors):end]
        @test out[2:end] ≈ [0.95 * G^(t - 1) for t in 2:5] rtol = 1e-9
    end
end

# the matrix again under the default anchor = :require, and whether the scale acts
const ANCHOR_ACTS = Dict{String,Bool}()

@testset "extensive growth is balanced with the anchor on: $name" for (name, d, mo, dk, kind) in
        GROWTH_CELLS
    mm, dy, ix = cell_run(d, mo, (; dk..., anchor = :require), kind, G)
    ref = kind in (:ref, :refacc)
    m0 = ref ? deepcopy(mm) : nothing
    res = balanced("anchor $name", mm, dy, ix; ref)
    on = haskey(MPSGE.object_dict(mm.m), :ANCW) && value(mm.m[:ANCW]) > 0
    ANCHOR_ACTS[name] = on
    # a policy read against its twin moves the scale alike on both paths
    a0 = ref ? test_warns(() -> run_dynamics(m0, flat(dy))).status.anchor_scale : 1.0
    ref && @test maximum(abs, a0 .- 1) > 1e-4
    # acting, the scale stays on its twin's to its solves' rounding; idle, exactly
    @test maximum(abs, res.status.anchor_scale .- a0) <= (on ? 2e-13 : 0.0)
end

# idle where the table builds no scale, or where a nominal wage pins the price level itself
@testset "the anchor acts on every cell of the matrix but five" begin
    @test sort([n for (n, on) in ANCHOR_ACTS if !on]) ==
          ["frx regional", "investment johansen mrio", "investment saving mrio",
           "labour fixed_nominal_wage", "labour nominal_wage_curve"]
end

# a sample of the matrix on example_big; growth_big runs it whole
@testset "extensive growth on example_big: $name" for (name, d, mo, dk, kind) in
        filter(c -> c[1] in ("public regional", "rule scarred", "trade mrio"),
               growth_cells(DB, DBL))
    mm, dy, ix = cell_run(d, mo, dk, kind, G)
    balanced("big $name", mm, dy, ix)
end

# what each refused cell asks for, and the opening of the package's refusal
const REFUSED = [
    (DS, (propensity_form = :affine,), (;), :kref,
     r"^propensity_form = :affine needs marginal_saving_rate"),
    (DS, (propensity_form = :affine, marginal_saving_rate = 0.1), (;), :kref,
     r"^the marginal saving rate of region RegionA lies below its average rate"),
    (DS, (investment = :saving,), (;), :kref,
     r"^the rest-of-world agent buys nothing on this table, so a lending row"),
    (DS, (investment = :johansen,), (;), :kref,
     r"^the rest-of-world agent buys nothing on this table, so a lending row"),
    (DS, (external = FRX(),), (;), :kref,
     r"^the rest-of-world agent buys nothing on this table, so the lever pegs nothing"),
    (DS, (export_agents = :region,), (;), :kref,
     r"^export_agents = :region builds one rest-of-world agent per exporting region, and no "),
    (DB, (export_agents = :region,), (;), :kref,
     r"^export_agents = :region builds one rest-of-world agent per exporting region, and no "),
    (DS, (benefit_timing = :current,), (;), :kref,
     r"^benefit_timing = :current pays the benefit on the period's unemployment"),
    (DS, (new_capital_ownership = :saving,), (;), :kref,
     r"^new_capital_ownership = :saving allocates new capital, and capital_accum = false forms"),
    (DS, (household = :rule, depreciation_fund = :rental), (;), :kref,
     r"^depreciation_fund reads the saving propensity, which household = :rule does not build"),
    (DS, (propensity_source = :accounts,), (;), :kref,
     r"^propensity_source = :accounts reads the net saving and the final consumption of"),
    (DS, (capital_ownership = :data,), (;), :kref,
     r"^capital_ownership = :data needs an equity-income flow for every ordered pair of regions"),
    (DS, (armington_values = :product,), (;), :kref,
     r"^armington_values = :product reads the per-product origin elasticities, absent from"),
    (DS, BAL, (debt_target = (r, t) -> 0.0,), :kref,
     r"^debt_target steers the stock towards a ratio of nominal product, and debt_accumulation"),
    (DS, (;), (benefits = 0.3,), :kref,
     r"^benefits shape the consumption rule, which household = :propensity"),
    (DS, (external = FFS(target = :benchmark),), (;), :kref,
     r"^a net-foreign-lending target is cleared by a per-region FSAV lever"),
    (DS, (external = FFS(target = :gdp_share, scope = :regional),), (;), :kref,
     r"^the net-foreign-lending target nets each region's GDEF/IBUD/NBUD"),
    (DS, (;), (nfa_basis = :current_account,), :kref,
     r"^nfa_basis = :current_account reads each region's net-lending row"),
    (DS, REG, (nfa_basis = :current_account,), :kref,
     r"^nfa_basis = :current_account needs each government's take raised in its own"),
    (DS, (return_investment = :rule,), (;), :accum,
     r"^return_investment = :rule sets what the solved stock costs in investment"),
    (DS, (capital_supply = :return,), (;), :accum,
     r"^capital_supply = :return solves the stock within the period"),
    (DS, (capital_supply = :return, return_investment = :replacement), (;), :stock,
     r"^return_investment = :replacement moves investment with the given stock's"),
    (DS, (return_investment = :replacement,), (;), :accum,
     r"^return_investment = :replacement sets each region's investment on its own"),
    (DS, (gov_scaling = :regional,), (gov_income_elasticity = 1.0,), :kref,
     r"^tax_incidence, investment_pool and gov_scaling divide the public agents")]

@testset "combinations refused at the benchmark" begin
    for (d, mo, dk, kind, rx) in REFUSED
        @test_throws rx ((mm, dy, _) = cell_run(d, mo, dk, kind, G); run_dynamics(mm, dy))
    end
end

# a policy from period one: the benchmark is tested unshocked, and the shocked path is balanced
@testset "check_growth: a carbon tax from period one, anchor $anchor" for anchor in (:off, :require)
    dk = (anchor, carbon_price = (s, t) -> CP, carbon_price_hh = (r, t) -> CP)
    for (n, a) in ((1.01, 1.01), (G, 1.0), (1.0, G))
        c = cg(DS, (carbon = :tax, carbon_hh = true), dk; n, a, ratios = false)
        @test c.ok === true && c.balanced && c.balanced_expected && isempty(c.notes)
        @test isempty(c.laws) && maximum(skipmissing(c.columns.deviation)) < 1e-12
    end
end

# a factor multiplies its emitter's indexed base, so a path of factors keeps the path balanced
const EF_PATH = (emission_factor = (s, t) -> 0.99^(t - 1),
                 emission_factor_hh = (r, t) -> 0.98^(t - 1), gas_accounts = true,
                 emission_factor_gas = (s, g, t) -> g == "ch4" ? 0.97^(t - 1) : 1.0)
const EF_TAX = (carbon_price = (s, t) -> CP, carbon_price_hh = (r, t) -> CP)
const EF_CAPPED = (ets_cap = t -> 0.95 * sum(DS.co2), ets_cap_index = :scale)
const EF_GROWTH = [
    ("tax, household on consumption", (carbon = :tax, carbon_hh = true), EF_TAX),
    ("tax, household fuel", (carbon = :tax, carbon_hh = true, household_emissions = :fuel),
     EF_TAX),
    ("ets secant, household", (carbon = :ets, carbon_hh = true),
     (EF_CAPPED..., ets_rtol = ETS_RTOL_FIT)),
    ("ets auxiliary, fuel levy", (carbon = :ets, carbon_levy = :fuel, ets_clearing = :auxiliary),
     EF_CAPPED)]
const EF_WARNS = (r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel",
                  r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs",
r"^household_emissions = :fuel: fuel is under half", AUTO_EMISSIONS[1])

@testset "check_growth: emission factors on $name" for (name, mo, dk) in EF_GROWTH
    for (n, a) in ((1.01, 1.0), (1.0, 1.01), (1.01, 1.01))
        c = test_warns(() -> cg(DS, (; mo..., emission_factors = true), (; dk..., EF_PATH...); n, a,
                                ratios = false); allow = EF_WARNS)
        @test c.ok === true && c.balanced && c.balanced_expected && isempty(c.notes)
        # the secant's own residual and iterations are claims, read against their own bound
        dv = c.columns.deviation[c.columns.class .!== :claim]
        @test isempty(c.laws) && all(c.columns.ok) && maximum(skipmissing(dv)) < 1e-12
    end
end

# the shipped tables export nothing outside their regions; the open table's rest of the world buys
const OPEN = load_data(datadir("small_open"))

@testset "export_agents = :region on the open table: $kind growth" for kind in
        (:extensive, :intensive, :mixed)
    o = ModelOptions(baseline_scale = true, export_agents = :region)
    mm = test_warns(() -> build(OPEN, o), Regex("^household_emissions = :auto: this dataset " *
        "carries no household CO2 by row; household emissions follow total consumption\$"))
    # one rest-of-world agent for each region that exports
    xr = [r for (ri, r) in enumerate(OPEN.regions) if sum(OPEN.exp0[sectors_in(OPEN, ri)]) > 0]
    @test xr == OPEN.regions && mm.m[:ROW][xr[1]] !== mm.m[:ROW][xr[2]]
    dy, ix = kind === :extensive ? extensive(o, G) : kind === :intensive ? intensive(o, G) :
             mixed(o, 1.01, 1.015)
    balanced("export_agents region $kind", mm, dy, ix)
end

@testset "capital_growth = :none on the base consistent with g: $name agents" for (name, mo) in
        (("national", (;)), ("regional", REG))
    o = ModelOptions(; baseline_scale = true, mo...)
    dp = DEPRECIATION_DEFAULT
    dy, ix = extensive(o, G; cap = :accum, capital_growth = :none,
                       capital_base = kbase_at(o, G, dp))
    balanced("capital_growth none $name", build(DS, o), dy, ix)
    # on the default base the benchmark investment ratio replaces δ alone, so the stock lags
    dz, _ = extensive(o, G; cap = :accum, capital_growth = :none)
    mz = build(DS, o)
    rz = run_dynamics(mz, dz)
    rg = rz.regional
    # the recursion on each region's own investment volume, under either agents
    @test growth_capital_residual(mz, dz, rz)[1] <= 1e-12
    for r in DS.regions
        k = rg.capital[rg.region .== r] ./ G .^ (0:4)
        y = rg.gdp[rg.region .== r] ./ G .^ (0:4)
        @test k[2] ≈ 1 / G rtol = 1e-12
        @test all(diff(k) .< -1e-2) && k[5] < 0.93
        @test all(diff(y) .< -5e-3 * y[1])
    end
end

# each steering cell's largest first gap, for the reader
const STEER_FIRST = Dict{String,Float64}()
# a steer's largest first gap of its tolerance, about twice the measured
const FIRST_GAP_BOUND = Dict(
    "debt_feedback path" => 2e-4,                # 9.7e-5 measured
    "debt_feedback path regional" => 3e-7,       # 1.3e-7
    "debt_feedback path real" => 1e-9,           # 4.0e-10
    "debt_feedback path real regional" => 1e-9,  # 4.9e-10
    "debt_feedback path on the ratio" => 2e-4)   # 1.0e-4
"The largest first gap over the periods the steer guessed in, and that it guessed in one."
first_gap(g) = (f = filter(!isnan, g); @test !isempty(f); maximum(f; init = -Inf))

# name, options, drivers, capital, and kind: a zero stock, one on its ratio, or a twin control
const STOCK_CELLS = [
    ("debt_feedback path", (;), (DI..., debt_feedback = :path), :kref, :zero),
    ("debt_feedback path regional", REG, (DI..., debt_feedback = :path), :kref, :zero),
    ("debt_feedback none", (;), (DI..., debt_feedback = :none), :kref, :zero),
    ("debt_feedback path real", (deficit_closure = :real,), (debt_feedback = :path,), :accum,
     :zero),
    ("debt_feedback path real regional", (REG..., deficit_closure = :real),
     (debt_feedback = :path,), :accum, :zero),
    ("nfa_feedback consumption", REG, (NI..., nfa_feedback = :consumption), :kref, :zero),
    ("nfa_feedback none", REG, (NI..., nfa_feedback = :none), :kref, :zero),
    ("nfa_feedback consumption national", (;), (NI..., nfa_feedback = :consumption), :kref,
     :zero),
    ("debt0 on its ratio", (;), (CR..., debt0 = D0), :kref, :ratio),
    ("nfa0 on its ratio", REG, (CR..., nfa0 = N0), :kref, :ratio),
    ("debt0 unremunerated", (;), (debt0 = D0,), :kref, :twin),
    ("nfa0 unremunerated", REG, (nfa0 = N0, nfa_feedback = :none), :kref, :twin)]

@testset "stocks under growth: $name" for (name, mo, dk, cap, kind) in STOCK_CELLS
    o = ModelOptions(; baseline_scale = true, mo...)
    dy, ix = extensive(o, G; cap, dk...)
    # a zero stock's steer is measured on the marked baseline it runs on
    res = balanced("stock $name", build(DS, o), kind === :zero ? as_baseline(dy) : dy, ix;
                   ref = kind === :twin)
    st, rg = res.status, res.regional
    # a steer on a zero stock: its first guess within tolerance, polished in a step at most
    if kind === :zero && "steer_steps" in names(st)
        STEER_FIRST[name] = first_gap(st.steer_first_gap)
        @test STEER_FIRST[name] <= FIRST_GAP_BOUND[name]
        @test all(<=(1), st.steer_steps) && all(g -> isnan(g) || g <= 1, st.steer_gap)
    end
    kind === :zero && "nfa_steps" in names(st) && @test all(==(0), st.nfa_steps)
    if kind === :ratio
        for r in DS.regions
            sel = rg.region .== r
            for c in (:debt, :nfa)
                v = rg[sel, c] ./ rg.gdp[sel]
                @test v ≈ fill(v[1], 5) rtol = 1e-9 atol = 1e-12
            end
        end
    end
end

# displaced stocks: name, options, drivers, the stock, and the rule on it
const DT_HOLD = (debt_accumulation = :deficit, debt_target = (r, t) -> 0.05,
                 debt_target_base = :target_holding, anchor = :require)
const DISPLACED = [
    ("debt_feedback path displaced", (;), (DI..., debt_feedback = :path, debt0 = D0), :debt,
     :steer),
    ("debt_feedback path on the ratio", (;), (CR..., DI..., debt_feedback = :path, debt0 = D0),
     :debt, :ratio),
    ("debt_target zero", DT, (debt_accumulation = :deficit, debt_target = (r, t) -> 0.0), :debt,
     :target),
    ("debt_target moving", BAL, (debt_accumulation = :deficit,
     debt_target = (r, t) -> 0.01 * (t - 1)), :debt, :target),
    ("debt_target holding", DT, DT_HOLD, :debt, :target),
    ("nfa_feedback consumption displaced", REG, (NI..., nfa_feedback = :consumption,
     nfa0 = N0), :nfa, :consumption),
    ("nfa_feedback none displaced", REG, (NI..., nfa_feedback = :none, nfa0 = N0), :nfa, :none),
    ("nfa_feedback consumption on the ratio", REG, (CR..., NI..., nfa_feedback = :consumption,
     nfa0 = N0), :nfa, :ratio),
    # the three rules closing the gap over the index
    ("debt_feedback path, ratio basis", (;), (RB..., debt_feedback = :path, debt0 = D0), :debt,
     :basis),
    ("nfa_feedback consumption, ratio basis", REG, (RB..., nfa_feedback = :consumption,
     nfa0 = N0), :nfa, :basis),
    ("debt_target moving, ratio basis", BAL, (RB..., debt_accumulation = :deficit,
     debt_target = (r, t) -> 0.01 * (t - 1)), :debt, :target),
    ("debt_target holding, ratio basis", DT, (; RB..., DT_HOLD...), :debt, :target)]

# on a displaced stock the steer's first gap is second order in the displacement
const FIRST_GAP_DISPLACED = ("debt_feedback path displaced", "debt_feedback path, ratio basis")

@testset "displaced stocks under growth: $name" for (name, mo, dk, sk, fb) in DISPLACED
    o = ModelOptions(; baseline_scale = true, mo...)
    dy, _ = extensive(o, G; sector_accounts = true, dk...)
    mm = build(DS, o)
    # each run measures its rules' returns on itself, marked as a baseline
    res = test_warns(() -> run_dynamics(deepcopy(mm), as_baseline(dy)))
    rf = test_warns(() -> run_dynamics(deepcopy(mm), as_baseline(flat(dy))))
    @test all(==("LOCALLY_SOLVED"), [res.status.status; rf.status.status])
    if "steer_first_gap" in names(res.status)
        STEER_FIRST[name] = first_gap(res.status.steer_first_gap)
        fg = all(g -> isnan(g) || g <= 1, res.status.steer_first_gap)
        if name in FIRST_GAP_DISPLACED
            st, D = res.status, reshape(res.regional.debt, length(DS.regions), :)[1, :]
            th = DEBT_FEEDBACK_SPEED_DEFAULT
            @test all(t -> abs(only(st.steer_shift[t])) <= 1e-5 * th * abs(D[t - 1]), 2:nrow(st))
            @test all(<=(2), st.steer_steps) && all(g -> isnan(g) || g <= 1, st.steer_gap)
        else
            @test fg && STEER_FIRST[name] <= FIRST_GAP_BOUND[name]
        end
    end
    R, s = length(DS.regions), G .^ (0:4)
    m(x, c) = reshape(x.regional[!, c], R, :)
    Y = vec(sum(m(res, :gdp); dims = 1))
    X = sk === :debt ? m(res, :debt)[1:1, :] : m(res, :nfa)
    # the recursion written out: the flow past its base, the coupon on the departure under the ratio
    if sk === :debt
        i, def, cpi = _perreg(dy.debt_interest, 1), m(res, :deficit)[1, :], m(res, :cpi)
        ap = vec(sum(DS.c0_r .* cpi ./ cpi[:, 1]; dims = 1)) ./ sum(DS.c0_r)
        flow = permutedims(def .- (dy.debt_accumulation === :deficit ? 0.0 : def[1] .* ap .* s))
    else
        i, tb = dy.nfa_interest, m(res, :exports) .- m(res, :imports)
        flow = tb .- tb[:, 1] .* s'
    end
    x0 = dy.stock_path === :constant_ratio ? X[:, 1] : zero(X[:, 1])
    for t in 2:5
        e = (1 .+ i) .* (X[:, t - 1] .- x0 .* s[t - 1]) .+ x0 .* s[t] .+ flow[:, t]
        @test maximum(abs, X[:, t] .- e) <= 1e-9 * Y[t]
    end
    # the check's reading of the same recursion
    @test growth_stock_residual(mm, dy, res, sk)[1] <= 1e-9
    # a departure from the level erodes faster against growth than on the flat path
    erodes = fb in (:steer, :consumption, :none) || fb === :target &&
             dy.debt_target_base === :benchmark_offset && dy.stock_root_basis === :level
    rows = sk === :debt ? [1] : findall(!iszero, X[:, 1])
    if erodes
        # written out: the departure over the index behind the flat twin's, from its first flow
        Xf = sk === :debt ? m(rf, :debt)[1:1, :] : m(rf, :nfa)
        t0 = all(iszero, X[rows, 1]) ? 3 : 2
        for t in t0:5
            @test all(abs.(X[rows, t] ./ s[t] .- x0[rows]) .<
                      (1 - 5e-3) .* abs.(Xf[rows, t] .- x0[rows]))
        end
        @test growth_erosion(mm, dy, res, rf, sk) < 1 - 5e-3
    end
    rt = X[rows, :] ./ (sk === :debt ? Y' : m(res, :gdp)[rows, :])
    if fb === :ratio
        # on its ratio the stock stays there, its coupon paid on a departure it does not have
        @test X[rows, :] ./ s' ≈ repeat(X[rows, 1], 1, 5) rtol = 1e-9
    elseif fb === :basis && sk === :debt
        # over the index the steer closes the gap at the flat path's speed
        @test growth_ratio_gap(mm, dy, res, rf, sk) <= 1e-12
    elseif fb === :basis
        # the measured rate decays the stock over the index where the flat twin's level decays
        @test growth_decay_bound(mm, dy, res, rf, sk) < 1
    elseif fb in (:steer, :consumption)
        # each steers the stock to zero, its ratio falling period on period
        fb === :steer && @test all(g -> isnan(g) || g <= 1, res.status.steer_gap)
        @test all(diff(abs.(rt); dims = 2) .< -1e-3 .* abs.(rt[:, 1]))
    elseif fb === :target
        # the levy on the lagged stock against the target's share of last period's income
        th = DEBT_TARGET_SPEED_DEFAULT
        @test growth_levy_residual(mm, dy, res)[1] <= 1e-12
        hold = dy.debt_target_base === :target_holding
        if !hold && dy.stock_root_basis === :level
            # the stepped run's own levy and stock, against the frame the check reads
            dc = _start_run(deepcopy(mm), dy)
            for t in 1:5
                D, gp = dc.debt[1], sum(dc.gdpn_prev)
                test_warns(() -> _period!(dc, t))
                e = DS.govdef0 * s[t] - th * (D - dy.debt_target("", t) * gp * (t > 1 ? G : 1.0))
                @test value(dc.M[:GDEF]) ≈ e rtol = 1e-12
                @test dc.debt[1] ≈ X[1, t] rtol = 1e-12
                @test value(dc.M[:GDEF]) ≈ m(res, :deficit)[1, t] rtol = 1e-12
                t > 1 && @test gp ≈ sum(m(res, :gdp_nominal)[:, t - 1]) rtol = 1e-12
            end
        end
        if name == "debt_target zero"
            # the benchmark deficit holds the stock over the index at d*, approached at (1 − θ)/g
            ds, d = DS.govdef0 / (1 - (1 - th) / G), X[1, :] ./ s
            for t in 3:5
                @test abs(d[t] - ds) ≈ (1 - th) / G * abs(d[t - 1] - ds) rtol = 1e-9
            end
        elseif hold
            # the stock reaches the target share, its gap or its ratio's closing at 1 − θ
            yn = vec(sum(m(res, :gdp_nominal); dims = 1))
            gap = [X[1, t - 1] - 0.05 * yn[t - 1] * G for t in 2:5]
            gs = dy.stock_root_basis === :ratio ? gap ./ s[1:4] : gap
            # the levy moves the product it targets, by 3e-3 of the root over five periods
            @test all(r -> abs(r - (1 - th)) < 5e-3, gs[2:end] ./ gs[1:(end - 1)])
            @test abs(gap[end]) < 0.15 * 0.05 * yn[4] * G
        end
    end
end

# on a closed table under unequal growth the foreign claims ride the world index, and sum to zero
@testset "foreign claims on a closed table under unequal growth: $sp, $basis" for
        sp in (:law, :constant_ratio), basis in (:trade, :current_account)
    @test zero_sum(DS, ModelOptions(; baseline_scale = true, SRC...))
    o = ModelOptions(; baseline_scale = true, (basis === :trade ? REG : SRC)...)
    mm = build(DS, o)
    fr(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
    dy = dynoff(; n_periods = 5, report_detail = :extended, lref = fr, kref = fr, scale = fr,
                scale_pop = fr, scale_external = PW(1.01), nfa_basis = basis, nfa0 = N0,
                NI..., nfa_feedback = :none, stock_path = sp)
    res = test_warns(() -> run_dynamics(mm, dy))
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    N = reshape(res.regional.nfa, length(DS.regions), :)
    Y = vec(sum(reshape(res.regional.gdp, length(DS.regions), :); dims = 1))
    @test all(abs.(vec(sum(N; dims = 1))) .<= 1e-9 .* Y)
    @test growth_stock_residual(mm, dy, res, :nfa)[1] <= 1e-9
end


const SAVED = (r"^propensity_source = :accounts: no observed household saving for RoW,",)
const OWNED = (r"^more than half the capital income of RegionC accrues abroad$",)

# name, options, the build's notices, and the ways capital keeps pace
const ACCOUNT_CELLS = [
    ("corporate_account accounts", CA, CORP, (:kref, :accum)),
    ("corporate_account accounts_level", (corporate_account = :accounts_level,), CORP, (:kref,)),
    ("corporate_saving enterprise", (CA..., corporate_saving = :enterprise), CORP,
     (:kref, :accum)),
    ("corporate_distribution net", (CA..., corporate_distribution = :net), CORP, (:kref,)),
    ("corporate_tax_basis residence", (CA..., corporate_tax_basis = :residence), CORP,
     (:kref, :accum)),
    ("propensity_source accounts", (propensity_source = :accounts,), SAVED, (:kref, :accum)),
    ("residual_fund rental", (propensity_source = :accounts, residual_fund = :rental), SAVED,
     (:kref,)),
    ("capital_ownership data", (capital_ownership = :data,), OWNED, (:kref, :accum)),
    ("portfolio_income yield", (capital_ownership = :data, portfolio_income = :yield), OWNED,
     (:kref,))]

@testset "capital on the sector accounts is balanced: $name $cap" for (name, mo, rx, cap) in
        [(n, m, x, c) for (n, m, x, cs) in ACCOUNT_CELLS for c in cs]
    o = ModelOptions(; baseline_scale = true, mo...)
    dy, ix = extensive(o, G; cap)
    mm = test_warns(() -> build(ACCOUNTS, o), rx...)
    # the saving notice is calibration's alone; the others recur when the run reprices
    balanced("accounts $name $cap", mm, dy, ix; notes = rx === SAVED ? () : rx)
end

@testset "corporate pairings refused on the sector accounts" begin
    for (mo, rx) in (((corporate_saving = :pool,),
                      r"^corporate_saving = :pool adds the retention to a saving pool that"),
                     ((corporate_cfc = :retention,),
                      r"^corporate_cfc needs an enterprise fund and a depreciation fund"),
                     ((corporate_cfc_basis = :surplus,),
                      r"^corporate_cfc_basis sets the corporate share of capital consumption"))
        o = ModelOptions(; baseline_scale = true, CA..., mo...)
        @test_throws rx test_warns(() -> run_dynamics(build(ACCOUNTS, o),
                                                      first(extensive(o, G))))
    end
end

"Each region's capital consumption at replacement cost on its benchmark stock, as src's cfcb."
cfcb(d) = [sum(d.cfc0[sectors_in(d, ri)]) for ri in eachindex(d.regions)]

const STAND_IN = [("default", DS, (;), (;)), ("public regional", DS, REG, (;)),
                  ("rule", DS, (household = :rule,), (;)), ("example_big", DB, (;), (;)),
                  ("rental consumption", DS, (;), (capital_consumption = :rental,))]

@testset "phik stands in for the stock: $name" for (name, d, mo, dk) in STAND_IN
    o = ModelOptions(; baseline_scale = true, mo...)
    dy, ix = extensive(o, G; cap = :phik, dk...)
    rg = balanced("phik $name", build(d, o), dy, ix).regional
    for (ri, r) in enumerate(d.regions)
        sel = rg.region .== r
        x = rg.gdp[sel] .- rg.net_product[sel]
        # at rental the deduction is a share of the return; at replacement, cfcb times KSC
        e = dy.capital_consumption === :rental ? x[1] .* G .^ (0:4) : fill(cfcb(d)[ri], 5)
        @test x ≈ e rtol = 1e-7 atol = 1e-7 * rg.gdp[sel][1]
    end
end

@testset "phik stands in for the stock: intensive phillips_real" begin
    o = ModelOptions(baseline_scale = true, labour = phillips_real())
    dy, ix = intensive(o, G; cap = :phik)
    balanced("phik intensive phillips_real", build(DS, o), dy, ix)
end

@testset "investment_closure = :returns invests on the return phik raises" begin
    o = ModelOptions(baseline_scale = true)
    s = G .^ (0:4)
    inv(cap) = (a = run_dynamics(build(DS, o), first(extensive(o, G; cap,
                investment_closure = :returns))).agg; a.investment ./ s ./ a.investment[1])
    ph, kr = inv(:phik), inv(:kref)
    # the lagged return first moves investment in period three
    @test abs(ph[2] - 1) < 1e-9
    @test all(ph[3:end] .> 1 + 5e-3)
    @test all(diff(ph[2:end]) .> 1e-3)
    @test kr ≈ ones(5) rtol = 1e-7
end

@testset "kref states the capital stock" begin
    run2(mm; kw...) = run_dynamics(deepcopy(mm), dynoff(; n_periods = 2, kw...))
    k5 = (r, t) -> 1.05
    @test_throws r"^period 2: kref of RegionA is 0.0; a capital stock is positive and finite$" run2(
        build(DS, ModelOptions()); kref = (r, t) -> r == "RegionA" ? 0.0 : 1.0)
    @test_throws Regex("^kref states the capital stock, which capital_accum = true " *
                       "accumulates; set capital_accum = false\$") run2(
        build(DS, ModelOptions()); kref = k5, capital_accum = true)
    @test_throws Regex("^kref states the capital stock, which capital_supply = :return " *
                       "solves; set capital_supply = :stock\$") run2(
        build(DS, ModelOptions(capital_supply = :return)); kref = k5)
    ka(r, t) = r == "RegionA" && t >= 2 ? 1.05 : 1.0
    a = findfirst(==("RegionA"), DS.regions)
    for side in (:production, :income)
        mm = build(DS, ModelOptions())
        rg = test_warns(() -> run_dynamics(mm, dynoff(n_periods = 3, report_detail = :extended,
                                                      kref = ka, gdp_side = side))).regional
        sel = rg.region .== "RegionA"
        @test rg.capital[sel] == [1.0, 1.05, 1.05]
        @test all(==(1.0), rg.capital[.!sel])
        @test all(rg.rental[sel][2:3] .< rg.rental[sel][1] - 1e-3)
        @test all(rg.gdp[sel][2:3] .> (1 + 1e-3) * rg.gdp[sel][1])
        x = rg.gdp[sel] .- rg.net_product[sel]
        # cfcb times KSC, and off the production side times PINV over the deflator
        f = side === :production ? 1.0 : value(mm.m[:PINV]) / rg.consumer_price[sel][3]
        @test x[1] ≈ cfcb(DS)[a] rtol = 1e-10
        @test x[3] ≈ cfcb(DS)[a] * 1.05 * f rtol = 1e-10
        side === :production && @test x[2] ≈ cfcb(DS)[a] * 1.05 rtol = 1e-10
    end
end

const SHOCK = (epsilon = (r, t) -> 2 <= t <= 3 ? 0.1 : 0.0,
               phil = (s, t) -> t == 3 ? 0.98 : 1.0)
const NEUTRAL = [("default", DS, (;), (;)), ("rule", DS, (household = :rule,), (;)),
                 ("regional agents", DS, REG, (;)), ("les", DSL, (les = true,), (;)),
                 ("balanced", DS, BAL, (;)), ("capital_accum", DS, (;), (capital_accum = true,)),
                 ("carbon tax", DS, (carbon = :tax,), (carbon_price = cp2,))]

"Whether x and y agree to `tol` of the larger, or of a thousandth of the column's scale."
near(x, y, sc, tol) = isequal(x, y) || abs(x - y) <= tol * max(abs(x), abs(y), 1e-3 * sc)

@testset "baseline_scale at one reproduces the run built without it: $name" for
        (name, d, mo, dk) in NEUTRAL
    dy = dynoff(; n_periods = 5, report_detail = :extended, SHOCK..., dk...)
    a = run_dynamics(build(d, ModelOptions(; mo...)), dy)
    b = run_dynamics(build(d, ModelOptions(; baseline_scale = true, mo...)), dy)
    @test nrow(a.agg) == 5
    for (f, x) in pairs(a)
        y = getfield(b, f)
        @test names(x) == names(y) && nrow(x) == nrow(y)
        for c in names(x)
            if eltype(x[!, c]) <: Real
                sc = maximum(v -> isnan(v) ? 0.0 : abs(v), [x[!, c]; y[!, c]]; init = 0.0)
                # endowments written on the index solve to the same root within the last digits
                @test all(near.(x[!, c], y[!, c], sc, c == "ev" ? 1e-9 : 1e-11))
            else
                @test x[!, c] == y[!, c]
            end
        end
    end
end

@testset "kref at one is the run without it" begin
    dy = dynoff(; n_periods = 5, report_detail = :extended, SHOCK...)
    a = run_dynamics(build(DS, ModelOptions()), dy)
    # a path read in every period, at one within the horizon and off it past the horizon
    b = run_dynamics(build(DS, ModelOptions()), _with(dy; kref = (r, t) -> t > 5 ? 1.05 : 1.0))
    for (f, x) in pairs(a)
        y = getfield(b, f)
        @test names(x) == names(y)
        foreach(c -> (@test isequal(x[!, c], y[!, c])), names(x))
    end
    # the control: the same path off one in the last period moves the run
    c = run_dynamics(build(DS, ModelOptions()), _with(dy; kref = (r, t) -> t > 4 ? 1.05 : 1.0))
    early = a.regional.period .< 5
    @test isequal(a.regional.gdp[early], c.regional.gdp[early])
    @test abs(c.regional.gdp[end] / a.regional.gdp[end] - 1) > 1e-3
end

@testset "baseline_scale refusals" begin
    off = build(DS, ModelOptions())
    run2(mm; kw...) = run_dynamics(deepcopy(mm), dynoff(; n_periods = 2, kw...))
    gone = Regex("^scale, scale_pop and scale_external drive the scale parameters, which " *
                 "baseline_scale = false does not build")
    @test_throws gone run2(off; scale = (r, t) -> 1.01)
    @test_throws gone run2(off; scale_pop = (r, t) -> 1.01)
    @test_throws gone run2(off; scale_external = t -> 1.01)
    for (o, v) in ((:scale_lags, :raw), (:committed_index, :scale), (:stock_path, :constant_ratio),
                   (:labour_index, :none), (:cap_index, :fixed), (:ets_cap_index, :scale))
        rx = Regex("^$o sets how a rule follows the baseline's scale indices, which " *
                   "baseline_scale = false does not build")
        @test_throws rx run2(off; (o => v,)...)
        bad = Regex("^unknown $o :sideways; pick from $(join(repr.(OPTION_VALUES[o]), ", "))\$")
        @test_throws bad run2(off; (o => :sideways,)...)
        @test_throws bad run2(build(DS,
            ModelOptions(baseline_scale = true)); (o => :sideways,)...)
    end
    on = build(DS, ModelOptions(baseline_scale = true))
    @test_throws r"^scale_external scales the ROW account, which the closed :mrio table drops" run2(
        build(DS, ModelOptions(baseline_scale = true, trade = :mrio)); scale_external = t -> 1.01)
    pos = r"^period 2: scale and scale_pop of RegionA are .+; a scale index is positive and finite$"
    @test_throws pos run2(on; scale = (r, t) -> t == 2 ? 0.0 : 1.0)
    @test_throws pos run2(on; scale = (r, t) -> t == 2 ? -1.0 : 1.0)
    @test_throws pos run2(on; scale = (r, t) -> t == 2 ? NaN : 1.0)
    @test_throws pos run2(on; scale_pop = (r, t) -> t == 2 ? Inf : 1.0)
    ext = r"^period 2: scale_external is .+; a scale index is positive and finite$"
    @test_throws ext run2(on; scale_external = t -> 0.0)
    @test_throws ext run2(on; scale_external = t -> Inf)
    @test_throws r"^stock_path = :constant_ratio compounds only the debt's deviation" run2(on;
        stock_path = :constant_ratio, debt_accumulation = :deficit)
end
