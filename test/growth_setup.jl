# the growth matrix's paths, fixtures and cells, shared by growth.jl and growth_big.jl

@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const PW = x -> t -> x^(t - 1)
_ext(mo, x) = mo.trade === :mrio ? (;) : (scale_external = PW(x),)

"Extensive growth at g; capital keeps pace by kref, phik, its accumulated or its solved stock."
function extensive(mo, g; cap = :kref, kw...)
    f = (r, t) -> g^(t - 1)
    ks = cap === :kref ? (kref = f,) : cap === :phik ? (phik = f,) :
         cap === :accum ? (capital_accum = true,) : (;)
    dy = dynoff(; n_periods = 5, report_detail = :extended, lref = f, scale = f, scale_pop = f,
                ks..., _ext(mo, g)..., kw...)
    return dy, (s = PW(g), n = PW(g), k = PW(cap === :phik ? g : 1.0), over = _over(cap, dy),
                law = _growth_law(dy))
end

"Intensive growth at a: productivity, the stock (or phik) and the bases on a, population held."
function intensive(mo, a; cap = :kref, kw...)
    f = (r, t) -> a^(t - 1)
    dy = dynoff(; n_periods = 5, report_detail = :extended, phil = f, scale = f,
                (cap === :kref ? (kref = f,) : (phik = f,))..., _ext(mo, a)..., kw...)
    return dy, (s = PW(a), n = PW(1.0), k = PW(cap === :phik ? a : 1.0), over = _over(cap, dy),
                law = _growth_law(dy))
end

"Population n and productivity a, the stock on both."
function mixed(mo, n, a; kw...)
    dy = dynoff(; n_periods = 5, report_detail = :extended, lref = (r, t) -> n^(t - 1),
                scale_pop = (r, t) -> n^(t - 1), phil = (r, t) -> a^(t - 1),
                kref = (r, t) -> (n * a)^(t - 1), scale = (r, t) -> (n * a)^(t - 1),
                _ext(mo, n * a)..., kw...)
    return dy, (s = PW(n * a), n = PW(n), k = PW(1.0), over = Dict(), law = _growth_law(dy))
end

"Column classes the phik stand-in changes: replacement-cost consumption of a constant stock."
_over(cap, dy) = cap === :phik && dy.capital_consumption === :replacement ?
    Dict((:regional, :net_product) => :cfc_held) : Dict()

"The flat twin of a grown run: every index at one, the policy paths kept."
flat(dy) = _with(dy; lref = (r, t) -> 1.0, scale = (r, t) -> 1.0, scale_pop = (r, t) -> 1.0,
                 phik = (r, t) -> 1.0, phil = (r, t) -> 1.0, kref = (r, t) -> 1.0,
                 scale_external = t -> 1.0)

# each cell's worst deviation by column, for the reader of a failed run
const GROWTH_WORST = Dict{String,Any}()

"Run `dy` on mm (and its flat twin under `ref`) with its notices, asserting the balanced path."
function balanced(name, mm, dy, ix; ref = false, notes = ())
    m0 = ref ? deepcopy(mm) : nothing
    res = test_warns(() -> run_dynamics(mm, dy), notes...)
    rf = ref ? test_warns(() -> run_dynamics(m0, flat(dy)), notes...) : nothing
    @test nrow(res.agg) == dy.n_periods
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    # the anchor scale at one, or where a policy moves it, at its flat twin's
    @test _anc(mm) ≈ (ref ? _anc(m0) : 1.0) rtol = 1e-7
    w = growth_deviations(res, ix, mm, dy; ref = rf)
    GROWTH_WORST[name] = w
    @test isempty(growth_off_path(w))
    return res
end

const DS = load_data(datadir("example_small"))
const DB = load_data(datadir("example_big"))
const DBL = les_data(datadir("example_big"))
const DSL = les_data(datadir("example_small"))
const CP = 0.25 / maximum(DS.co2 ./ DS.x0)
const CAPPED = DS.sectors[argmax(DS.x0)]
const FFS, FRX = fixed_foreign_savings, fixed_real_exchange
const REG = (public_agents = :regional,)
const SRC = (public_agents = :regional, tax_incidence = :source_region)
const BAL = (fiscal = :balanced,)
cp2(s, t) = t >= 2 ? CP : 0.0
cph2(r, t) = t >= 2 ? CP : 0.0
ets_cap95(t) = 0.95 * sum(DS.co2)
cap95(s, t) = s == CAPPED ? 0.95 : Inf
const G = 1.02

"The one-at-a-time matrix on data `d`, LES on `dl`: name, data, options, drivers and kind."
function growth_cells(d, dl)
    cp = 0.25 / maximum(d.co2 ./ d.x0)
    cpx(s, t) = t >= 2 ? cp : 0.0
    cphx(r, t) = t >= 2 ? cp : 0.0
    capped = d.sectors[argmax(d.x0)]
    capx(s, t) = s == capped ? 0.95 : Inf
    etsx(t) = 0.95 * sum(d.co2)
    # energy goods named: two goods on example_small, the fuels of every region on example_big
    fuels = ("Coal and crude oil", "Natural gas", "Coke oven and petroleum refinery")
    eg = d === DS ? ["RegionA:g1", "RoW:g2"] :
         [s for s in d.sectors if any(f -> endswith(s, ":$f"), fuels)]
    @assert d === DS || length(eg) == length(fuels) * length(d.regions)
    # the first region (or skill) clears, the rest on a curve
    mixb = [Inf; fill(0.1, length(d.regions) - 1)]
    # taste weights 0.4, 1 and 1.6 across the goods, and committed quantities halved
    tst(i, r, t) = t >= 2 ? 0.4 + 0.6 * (sum(codeunits(i)) % 3) : 1.0
    cmt(i, r, t) = t >= 2 ? 0.5 : 1.0
    DSH = (demand_shifters = true,)
    # kind: capital on kref, accumulated, solved, or read against a twin
    return [
        ("default propensity", d, (;), (;), :kref),
        ("rule return_to_base", d, (household = :rule,), (closure = :return_to_base,), :kref),
        ("rule scarred", d, (household = :rule,), (closure = :scarred,), :kref),
        ("rule frozen", d, (household = :rule,), (closure = :frozen,), :kref),
        ("propensity affine", d, (propensity_form = :affine, marginal_saving_rate = 0.6), (;),
         :kref),
        ("les committed scale", dl, (les = true,), (committed_index = :scale,), :kref),
        ("les committed population", dl, (les = true,), (committed_index = :population,), :kref),
        ("demand_shifters neutral", d, DSH, (;), :kref),
        ("demand_shifters les neutral", dl, (DSH..., les = true), (;), :kref),
        ("taste", d, DSH, (taste = tst,), :ref),
        ("taste region composites", d, (DSH..., armington = :region), (taste = tst,), :ref),
        ("final mixes regional", d, (; DSH..., REG...),
         (investment_weight = tst, government_weight = tst), :ref),
        ("final mixes national", d, DSH, (investment_weight = tst, government_weight = tst), :ref),
        [("les taste committed $c", dl, (DSH..., les = true),
          (committed_index = c, taste = tst, committed = cmt), :ref)
         for c in (:scale, :population)]...,
        ("public national", d, (public_agents = :national,), (;), :kref),
        ("public regional", d, REG, (;), :kref),
        ("fiscal deficit", d, (fiscal = :deficit,), (;), :kref),
        ("balanced ty", d, (BAL..., fiscal_instrument = :ty), (;), :kref),
        ("balanced tc", d, (BAL..., fiscal_instrument = :tc), (;), :kref),
        ("balanced lump_sum", d, (BAL..., fiscal_instrument = :lump_sum), (;), :kref),
        ("balanced income_tax", d, (BAL..., fiscal_instrument = :income_tax, income_tax = 0.2),
         (;), :kref),
        ("balanced payroll", d, (BAL..., fiscal_instrument = :payroll, payroll_tax = 0.2), (;),
         :kref),
        ("balanced capital", d, (BAL..., fiscal_instrument = :capital, capital_tax = 0.2), (;),
         :kref),
        ("deficit_closure anticipated", d, (deficit_closure = :anticipated,), (;), :kref),
        ("deficit_closure realised", d, (deficit_closure = :realised,), (;), :kref),
        ("deficit_closure real", d, (deficit_closure = :real,), (;), :kref),
        ("deficit_closure real regional", d, (REG..., deficit_closure = :real), (;), :kref),
        ("gov elasticity national agent", d, (;), (gov_income_elasticity = 1.0,), :kref),
        ("gov_scaling national", d, (REG..., gov_scaling = :national),
         (gov_income_elasticity = 1.0,), :kref),
        ("gov_scaling regional", d, (REG..., gov_scaling = :regional),
         (gov_income_elasticity = 1.0,), :kref),
        ("gov_scale_base net", d, (;), (gov_income_elasticity = 1.0, gov_scale_base = :net), :kref),
        ("debt_interest national", d, (;), (debt_interest = 0.02,), :kref),
        ("debt_interest regional", d, REG, (debt_interest = 0.02,), :kref),
        ("investment fixed", d, (;), (investment_closure = :fixed,), :kref),
        ("investment keynesian", d, (;), (investment_closure = :keynesian,), :kref),
        ("investment keynesian smoothed", d, (;), (investment_closure = :keynesian,
         investment_savings_ema = 0.5, investment_adj_speed = 0.5), :kref),
        ("investment keynesian regional pool", d, (REG..., investment_pool = :regional),
         (investment_closure = :keynesian,), :kref),
        ("investment returns", d, (;), (investment_closure = :returns,), :kref),
        ("investment returns accum", d, (;), (investment_closure = :returns,), :accum),
        ("allocation returns", d, REG, (investment_allocation = :returns,), :kref),
        ("inventory output", d, (;), (inventory_rule = :output,), :kref),
        ("investment budget", d, (investment = :budget,), (;), :kref),
        ("investment saving mrio", d, (investment = :saving, trade = :mrio), (;), :kref),
        ("investment johansen mrio", d, (investment = :johansen, trade = :mrio), (;), :kref),
        ("accum regional", d, (capital_market = :regional,), (;), :accum),
        ("accum national", d, (capital_market = :national,), (;), :accum),
        ("accum sectoral", d, (capital_market = :sectoral,), (;), :accum),
        ("accum cet", d, (capital_market = :cet,), (;), :accum),
        ("accum replacement", d, (REG..., return_investment = :replacement), (;), :accum),
        ("supply return steady_state", d, (capital_supply = :return,), (;), :stock),
        ("supply return rule", d, (capital_supply = :return, return_investment = :rule), (;),
         :stock),
        ("indexation lagged", d, (;), (indexation = :lagged,), :kref),
        ("indexation current", d, (;), (indexation = :current,), :kref),
        ("indexation current regional", d, REG, (indexation = :current,), :kref),
        ("destock market", d, (;), (destock_pricing = :market,), :kref),
        ("block_shares lagged", d, (;), (block_shares = :lagged,), :kref),
        ("trade external_pfx", d, (trade = :external_pfx,), (;), :kref),
        ("trade mrio", d, (trade = :mrio,), (;), :kref),
        ("ffs none", d, (external = FFS(),), (;), :kref),
        ("ffs regional", d, (external = FFS(scope = :regional),), (;), :kref),
        ("frx regional", d, (external = FRX(scope = :regional),), (;), :kref),
        ("frx mrio", d, (trade = :mrio, external = FRX()), (;), :kref),
        ("ffs benchmark", d, (REG..., external = FFS(target = :benchmark, scope = :regional)),
         (;), :kref),
        ("ffs gdp_share", d, (REG..., external = FFS(target = :gdp_share, scope = :regional)),
         (;), :kref),
        ("frx benchmark", d, (REG..., external = FRX(target = :benchmark, scope = :regional)),
         (;), :kref),
        ("frx gdp_share", d, (REG..., external = FRX(target = :gdp_share, scope = :regional)),
         (;), :kref),
        ("frx gdp_share mrio", d, (REG..., trade = :mrio,
         external = FRX(target = :gdp_share, scope = :regional)), (;), :kref),
        ("nfa_basis trade", d, REG, (nfa_basis = :trade,), :kref),
        ("nfa_basis current_account", d, SRC, (nfa_basis = :current_account,), :kref),
        ("nfa_interest", d, (;), (nfa_interest = 0.02,), :kref),
        ("nfa_interest current_account", d, SRC, (nfa_basis = :current_account,
         nfa_interest = 0.02), :kref),
        [("labour $p", d, (labour = getfield(@__MODULE__, p)(),), (;), :kref)
         for p in (:fixed_nominal_wage, :fixed_real_wage, :nominal_wage_curve, :real_wage_curve,
                   :phillips_nominal, :phillips_real, :full_employment)]...,
        ("labour mixed closure", d, (labour = LabourClosure(beta = mixb),), (;), :kref),
        ("labour mixed closure by_skill", d, (skills = true, labour_slack = :by_skill,
         labour = LabourClosure(beta = [Inf; fill(0.1, length(d.skills) - 1)])), (;), :kref),
        ("skills regional slack", d, (skills = true, labour_slack = :regional), (;), :kref),
        ("skills by_skill slack", d, (skills = true, labour_slack = :by_skill), (;), :kref),
        ("participation elastic", d, (participation = :elastic,), (;), :kref),
        ("passive elastic", d, (passive_labour = :elastic, behavioural_regions = ["RegionA"]),
         (;), :kref),
        ("labour_mobility cet", d, (labour_mobility = :cet,), (;), :kref),
        ("migration flow", d, (;), (migration = :flow, mig_wage_elast = 0.05,
         mig_ur_elast = 0.05), :kref),
        ("benefit_timing current", d, (benefit_timing = :current, benefit_rule = :replacement),
         (;), :kref),
        ("benefit_indexation cpi", d, (benefit_indexation = :cpi,), (;), :kref),
        ("benefit_indexation cpi rule", d, (household = :rule, benefit_indexation = :cpi),
         (benefits = 0.3,), :kref),
        ("benefit_rule replacement", d, (benefit_rule = :replacement,), (;), :kref),
        ("benefits rule", d, (household = :rule,), (benefits = 0.3,), :kref),
        ("payroll_tax", d, (payroll_tax = 0.2,), (;), :kref),
        ("capital_tax", d, (capital_tax = 0.2,), (;), :kref),
        ("income_tax", d, (income_tax = 0.2,), (;), :kref),
        ("wealth_mpc", d, (household = :rule,), (wealth_mpc = 0.05,), :kref),
        ("carbon tax with household", d, (carbon = :tax, carbon_hh = true),
         (carbon_price = cpx, carbon_price_hh = cphx), :ref),
        ("ets secant", d, (carbon = :ets, ets_clearing = :secant),
         (ets_cap = etsx, ets_cap_index = :scale, ets_rtol = ETS_RTOL_FIT), :ref),
        ("ets auxiliary", d, (carbon = :ets, ets_clearing = :auxiliary),
         (ets_cap = etsx, ets_cap_index = :scale), :ref),
        ("output cap", d, (cap_sectors = [capped],), (caps = capx, cap_index = :output), :ref),
        ("example_big default", DB, (;), (;), :kref),
        ("sector accounts", d, (;),
         (sector_accounts = true, energy_goods = eg), :kref),
        ("sector accounts chained", d, (;), (sector_accounts = true, gdp_index = :chained), :kref),
        ("kref capital_market national", d, (capital_market = :national,), (;), :kref),
        ("kref capital_market sectoral", d, (capital_market = :sectoral,), (;), :kref),
        ("kref capital_market cet", d, (capital_market = :cet,), (;), :kref),
        ("capital_tax national market", d, (capital_tax = 0.2, capital_market = :national), (;),
         :kref),
        [("depreciation_fund $v", d, (depreciation_fund = v,), (;), :kref)
         for v in (:none, :rental, :replacement, :benchmark)]...,
        ("depreciation_fund replacement accum", d, (depreciation_fund = :replacement,), (;),
         :accum),
        ("depreciation_fund none rule", d, (household = :rule, depreciation_fund = :none), (;),
         :kref),
        ("ownership_anchor wedge", d, (ownership_anchor = :wedge,), (;), :kref),
        [("armington $a", d, (armington = a,), (;), :kref) for a in (:cell, :region, :none)]...,
        [("armington $a regional", d, (REG..., armington = a), (;), :kref)
         for a in (:cell, :region)]...,
        [("armington $a $n", d, (armington = a, armington_nesting = n), (;), :kref)
         for n in (:flat, :two_level) for a in (:cell, :region)]...,
        [("armington_scope $sc", d, (armington = :cell, armington_scope = [sc]), (;), :kref)
         for sc in (:intermediate, :consumption)]...,
        [("armington_scope $sc regional", d, (REG..., armington = :cell, armington_scope = [sc]),
          (;), :kref) for sc in (:government, :investment, :inventory)]...,
        ("armington_scope all regional", d, (REG..., armington = :cell, armington_scope =
         [:intermediate, :consumption, :government, :investment, :inventory]), (;), :kref),
        ("armington_values mean", d, (armington_values = :mean,), (;), :kref),
        ("esub_arm 4", d, (esub_arm = 4.0,), (;), :kref),
        ("esub_arm 4 cell", d, (armington = :cell, esub_arm = 4.0), (;), :kref),
        ("esub_arm 4 region, esub_arm_dm 2.5", d, (armington = :region, esub_arm = 4.0,
         esub_arm_dm = 2.5), (;), :kref),
        ("new capital owned by saving", d, (new_capital_ownership = :saving,), (;), :accum),
        # saving shares carry their own transition, so the flat twin is the base
        ("new capital financed by saving shares", d, (new_capital_ownership = :saving,
         new_capital_financing = :saving_share), (;), :refacc),
    ]
end

const GROWTH_CELLS = growth_cells(DS, DBL)

"A cell's build, run and indices at g; a :ref or :refacc cell is read against its flat twin."
function cell_run(d, mo, dk, kind, g)
    o = ModelOptions(; baseline_scale = true, mo...)
    cap = kind === :ref ? :kref : kind === :refacc ? :accum : kind === :stock ? :none : kind
    dy, ix = extensive(o, g; cap, dk...)
    return build(d, o), dy, ix
end

const CR = (stock_path = :constant_ratio,)

# the growth check: the frame's uniform path against its flat twin, the notes and the ratios
cg_build(d, mo) = build(d, ModelOptions(; baseline_scale = true, mo...))
"check_growth on a fresh build of `d` under `mo`, `T` periods of drivers `dk`."
cg(d, mo, dk = (;); T = 5, kw...) = check_growth(cg_build(d, mo), dynoff(; n_periods = T, dk...);
                                                 kw...)

const ACCOUNTS_BY_LES = Dict{Bool,Any}()
"example_big on its sector accounts, with LES where `les`, loaded once."
accounts_data(les = false) = get!(ACCOUNTS_BY_LES, les) do
    test_warns(() -> load_data(datadir("example_big"); les, consumption_prices = :basic,
                               profit_income = :accounts),
               r"^profit_income = :accounts: no usable sector accounts for RoW;",
               (les ? (LES_UNMATCHED,) : ())...; allow = LOAD_NOTES)
end
const ACCOUNTS = accounts_data()
const CORP = (r"^corporate_account = :accounts(_level)?: no corporate surplus for RoW;",
              r"^corporate_account = :accounts(_level)?: a corporate item is missing for RegionC;")
const CA = (corporate_account = :accounts,)

const PAIR_MIG = (migration = :flow, mig_wage_elast = 0.05, mig_ur_elast = 0.05)
const PAIR_DT = (debt_accumulation = :deficit, debt_target = (r, t) -> 0.01 * (t - 1))

# pairwise levels per option: law, whether it reads a lag, own dataset; data-scaled drivers take d
const PAIR_DIMS = [
    [("rule return_to_base", (household = :rule,), (;), nothing, false),
     ("rule scarred", (household = :rule,), (closure = :scarred,), nothing, true),
     ("rule frozen", (household = :rule,), (closure = :frozen,), nothing, false)],
    [("labour $p", (labour = getfield(@__MODULE__, p)(),), (;), nothing, false)
     for p in (:fixed_nominal_wage, :fixed_real_wage, :nominal_wage_curve, :real_wage_curve,
               :phillips_nominal, :phillips_real, :full_employment)],
    [("capital_accum", (;), (capital_accum = true,), nothing, false)],
    [("trade external_pfx", (trade = :external_pfx,), (;), nothing, false),
     ("trade mrio", (trade = :mrio,), (;), nothing, false)],
    [("investment keynesian", (;), (investment_closure = :keynesian,), nothing, true),
     ("investment returns", (;), (investment_closure = :returns,), nothing, false)],
    [("les $ci", (les = true,), (committed_index = ci,), ci === :scale ? nothing : :committed_index,
      false) for ci in (:scale, :population, :fixed)],
    [("public regional", REG, (;), nothing, false)],
    [("indexation $x", (;), (indexation = x,), nothing, false) for x in (:lagged, :current)],
    [("balanced ty", (BAL..., fiscal_instrument = :ty), (;), nothing, false),
     ("balanced lump_sum", (BAL..., fiscal_instrument = :lump_sum), (;), nothing, false),
     ("balanced payroll", (BAL..., fiscal_instrument = :payroll, payroll_tax = 0.2), (;),
      nothing, false)],
    [("benefit_indexation cpi", (benefit_indexation = :cpi,), (;), nothing, false)],
    [("participation elastic", (participation = :elastic,), (;), nothing, false)],
    [("stock_path constant_ratio", (;), CR, nothing, false)],
    [("scale_lags raw", (;), (scale_lags = :raw,), nothing, false)],
    [("carbon tax", (carbon = :tax,),
      d -> (carbon_price = (s, t) -> t >= 2 ? 0.25 / maximum(d.co2 ./ d.x0) : 0.0,), nothing,
      false),
     ("ets auxiliary", (carbon = :ets, ets_clearing = :auxiliary),
      d -> (ets_cap = t -> 0.95 * sum(d.co2), ets_cap_index = :scale), nothing, false)],
    [("ffs regional", (external = FFS(scope = :regional),), (;), nothing, false),
     ("frx regional", (external = FRX(scope = :regional),), (;), nothing, false)],
    [("capital_market $m", (capital_market = m,), (;), nothing, false) for m in (:national, :cet)],
    [("migration flow", (;), PAIR_MIG, nothing, false),
     ("migration flow per head", (;), (PAIR_MIG..., mig_wage_basis = :head), nothing, false)],
    [("welfare per_head", (;), (welfare_basis = :per_head,), nothing, false)],
    [("debt_target", BAL, PAIR_DT, :debt_target, true),
     ("debt_target ratio basis", BAL, (PAIR_DT..., stock_root_basis = :ratio), :debt_target, true),
     ("debt_target holding", BAL, (PAIR_DT..., debt_target_base = :target_holding,
      anchor = :require), :debt_target, true)],
    [("corporate accounts", CA, (;), nothing, false, :accounts)]]

const PAIR_SEED, PAIR_COUNT = 20261209, 30

"A seeded sample of `k` level pairs from distinct options, every level in one at least."
function sample_pairs(dims, k, seed)
    pool = [(dims[i][a], dims[j][b]) for i in eachindex(dims) for j in (i + 1):length(dims)
            for a in eachindex(dims[i]) for b in eachindex(dims[j])]
    x, out = UInt64(seed), eltype(pool)[]
    # a 64-bit linear congruential step, its high bits picking the next pair
    next() = (x = x * 0x5851f42d4c957f2d + 0x14057b7ef767814f; Int(x >> 33))
    for l in reduce(vcat, dims)
        any(p -> l in p, out) && continue
        ix = findall(p -> l in p, pool)
        push!(out, popat!(pool, ix[next() % length(ix) + 1]))
    end
    while length(out) < k && !isempty(pool)
        push!(out, popat!(pool, next() % length(pool) + 1))
    end
    return out
end

const PAIRS = sample_pairs(PAIR_DIMS, PAIR_COUNT, PAIR_SEED)

const PAIR_DTS = ("debt_target", "debt_target ratio basis", "debt_target holding")
const PAIR_POOLED_TY =
    r"^a per-region ty instrument needs its receipts kept in the region, which :national_pool does not do; set tax_incidence = :source_region or fiscal_scope = :national$"
const PAIR_POOLED_PAYROLL =
    r"^a per-region payroll instrument needs its receipts kept in the region, which :national_pool does not do; set tax_incidence = :source_region or fiscal_scope = :national$"
const PAIR_RATIO_DEFICIT = Regex("^stock_path = :constant_ratio compounds only the debt's \
    deviation from its opening ratio, and debt_accumulation = :deficit books the whole deficit; \
    set stock_path = :law\$")
const PAIR_PINNED = Regex("^the additive migration signal reads deflation as attraction where \
    the nominal wage is pinned, as in .+; set mig_signal = :harris_todaro, a positive beta or \
    sigma there, or mig_wage_elast = 0\$")

# example_small's rule leaves RegionA and RoW no benchmark saving to pool
const PAIR_DEAD_POOL =
    r"^no positive benchmark saving in .+, left out of the keynesian pool; a pool with no member keeps its investment scale at one$"
const PAIR_HOUSEHOLD_RULES = ("rule return_to_base", "rule scarred", "rule frozen")

# the pairs the package refuses, and its reason
const PAIR_REFUSED = Dict(
    (Set([r, "investment keynesian"]) => POOL_ROOT_REFUSAL for r in PAIR_HOUSEHOLD_RULES)...,
    Set(["public regional", "balanced payroll"]) => PAIR_POOLED_PAYROLL,
    Set(["public regional", "balanced ty"]) => PAIR_POOLED_TY,
    (Set(["public regional", x]) => PAIR_POOLED_TY for x in PAIR_DTS)...,
    (Set(["stock_path constant_ratio", x]) => PAIR_RATIO_DEFICIT for x in PAIR_DTS)...,
    (Set(["labour fixed_nominal_wage", x]) => PAIR_PINNED
     for x in ("migration flow", "migration flow per head"))...)

# carbon receipts past what the budget or debt path leaves to output taxes turn ty scale negative
const PAIR_NEG_SCALE =
    r"^period \d+: the fiscal scale on :ty is -[\d.]+, so it reverses the sign of every benchmark rate it scales; fiscal_tax_form = :additive or fiscal_instrument = :lump_sum recycles without inverting them$"
# the pairs whose runs raise a notice, which check_pair asserts
const PAIR_NOTES = Dict((Set(["carbon tax", x]) => (PAIR_NEG_SCALE,)
                         for x in ("balanced ty", PAIR_DTS...))...)
# the pairs with no balanced path: both runs stop, as the package's notice says
const PAIR_FAILS = Dict(Set(["carbon tax", "ffs regional"]) => (
    r"^period 2: the consuming household of RegionA has no income left to spend; in period 1, the last accepted, its income after direct tax was 3.652e6 against 905500.0 in funds saved apart(; .+)?; trajectory truncated at period 1$",))
# the mix bound's reason where the twin's prices move, and the pairs whose LES law reads instead
const PAIR_MIX =
    r"^the committed-share spread bounds the drift at benchmark relative prices, and the flat twin's producer prices move off them by up to [\d.e-]+; the LES demand system is the law there$"
const PAIR_LES_DEMAND = Set(Set([l, x]) for l in ("les population", "les fixed")
                            for x in ("carbon tax", "ets auxiliary", PAIR_DTS...))

# the polish an anchored pair needs; unpolished 1 + 5.05e-10 in period 4, 1.18e-14 at it
const PAIR_POLISH = Dict((Set(["balanced ty", "corporate accounts"]), :require) => 1e-7)
const PAIR_ANCHOR_NOTE =
    r"^period \d+: the anchor scale leaves its flat twin's by [\d.e-]+, a solve accepted at the solver's tolerance that moves nominal values off the path; polish_tol solves each period again at a tighter one$"

"Check one pair under `anchor`: refused as the package says, else its singles' laws, verified."
function check_pair(a, b; T = 4, anchor = :off)
    law = Set{Symbol}(x[4] for x in (a, b) if x[4] !== nothing)
    # a raw lag is a law only beside a level that reads one
    any(x -> x[1] == "scale_lags raw", (a, b)) && (a[5] || b[5]) && push!(law, :scale_lags)
    les = any(x -> haskey(x[2], :les), (a, b))
    acc = any(x -> length(x) > 5 && x[6] === :accounts, (a, b))
    d = acc ? accounts_data(les) : les ? DSL : DS
    dk(x) = x[3] isa Function ? x[3](d) : x[3]
    # the accounts' build names the margins it leaves at zero
    go(x...) = cg(d, (; a[2]..., b[2]...), (; anchor, dk(a)..., dk(b)..., x...); T,
                  ratios = false)
    k = Set([a[1], b[1]])
    fails = get(PAIR_FAILS, k, nothing)
    notes = (acc ? CORP : ())..., get(PAIR_NOTES, k, ())..., something(fails, ())...
    run(x...) = isempty(notes) ? go(x...) :
                test_warns(() -> go(x...), notes...; allow = AUTO_EMISSIONS)
    rx = get(PAIR_REFUSED, k, nothing)
    rx === nothing || return test_warns(() -> (@test_throws rx run());
                                        allow = (AUTO_EMISSIONS..., PAIR_DEAD_POOL))
    c = run()
    # a pair with no balanced path stops both runs, and the check says so
    fails === nothing || return @test c.ok === false && all(r -> r.reason == "a run did not \
        complete", eachrow(c.laws)) && any(startswith("the grown run truncates"), c.notes)
    @test Set(c.laws.law) == law
    # unpolished, the anchored solve leaves nominal stocks off the path and the note says why
    pt = get(PAIR_POLISH, (k, anchor), nothing)
    if pt !== nothing
        off = c.columns[.!c.columns.ok, :]
        @test c.ok === false && collect(zip(off.frame, off.column)) == [(:regional, :nfa)]
        @test count(x -> occursin(PAIR_ANCHOR_NOTE, x), c.notes) == 1
        c = run(:polish_tol => pt)
        @test c.balanced && !any(x -> occursin(PAIR_ANCHOR_NOTE, x), c.notes)
    end
    # a policy that moves relative prices reads the LES mix off its demand system, on both runs
    lw = c.laws[startswith.(c.laws.check, "LES spending over committed"), :]
    k in PAIR_LES_DEMAND && @test nrow(lw) == 2 && all(isequal(true), lw.verified)
    # balanced, or off the path only as its laws state, each law verified
    @test c.ok === true && c.laws_verified !== false
    c.ok === true || (GROWTH_WORST["pair $(a[1]) with $(b[1])"] = c.columns)
    return c
end

# the stocks, rates and drivers the growth files share
const D0, N0 = 0.2 * sum(DS.bhi_r), 0.1 * DS.bhi_r[1] .* [1.0, -1.0, 0.0]
const DI, NI = (debt_interest = 0.02,), (nfa_interest = 0.02,)
const DT = (BAL..., fiscal_instrument = :lump_sum)
const RB = (stock_root_basis = :ratio,)
"The base on which capital_growth = :none grows at g: net benchmark investment over δ + g − 1."
kbase_at(o, g, dp) = (pb = public_budgets(DS, o); (pb.i .- pb.di) ./ (dp + g - 1))
