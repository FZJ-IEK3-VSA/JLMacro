# Model and dynamics options.

"Wage-setting closure: PL = WINT P^sigma (UR/ur0)^(-beta), P set by `deflator`."
Base.@kwdef mutable struct LabourClosure
    alpha::Union{Float64,Vector{Float64},Matrix{Float64}} = 0.0   # Phillips persistence, 0..1
    beta::Union{Float64,Vector{Float64},Matrix{Float64}} = WAGE_BETA_DEFAULT   # unemployment response
    gamma::Union{Float64,Vector{Float64},Matrix{Float64}} = 0.0   # inflation expectations, 0..1
    sigma::Union{Float64,Vector{Float64},Matrix{Float64}} = 1.0   # money illusion: 0 nominal, 1 real
    ur0::Union{Float64,Vector{Float64},Matrix{Float64},Symbol} = UR0_DEFAULT
    deflator::Symbol = :cpi
    labour_axis::Symbol = :auto
    ur0_missing::Symbol = :default
    wedge::Symbol = :none            # :income_tax prices the net wage into the curve
    # :lifted lags the wage the period clears at with its floors lifted, where one binds
    floor_lag::Symbol = :realised
    LabourClosure(alpha, beta, gamma, sigma, ur0, deflator, labour_axis, ur0_missing,
                  wedge, floor_lag) =
        new(_lcv(alpha), _lcv(beta), _lcv(gamma), _lcv(sigma),
            ur0 isa Symbol ? ur0 : _lcv(ur0), deflator, labour_axis, ur0_missing, wedge,
            floor_lag)
end

"Normalise a wage-closure field, keeping an array an array."
_lcv(x) = x isa AbstractArray ? Float64.(x) : Float64(x)

fixed_nominal_wage() = LabourClosure(alpha = 0, beta = 0, gamma = 0, sigma = 0)
fixed_real_wage() = LabourClosure(alpha = 0, beta = 0, gamma = 0, sigma = 1)
nominal_wage_curve(; beta = WAGE_BETA_DEFAULT) =
    LabourClosure(alpha = 0, beta = beta, gamma = 0, sigma = 0)
real_wage_curve(; beta = WAGE_BETA_DEFAULT) =
    LabourClosure(alpha = 0, beta = beta, gamma = 0, sigma = 1)
phillips_nominal(; alpha = PHILLIPS_ALPHA_DEFAULT, beta = WAGE_BETA_DEFAULT) =
    LabourClosure(alpha = alpha, beta = beta, gamma = 0, sigma = 0)
phillips_real(; alpha = PHILLIPS_ALPHA_DEFAULT, beta = WAGE_BETA_DEFAULT) =
    LabourClosure(alpha = alpha, beta = beta, gamma = 1, sigma = 1)

"External closure: the balance rule, numeraire, and the FSAV lever's scope and target."
Base.@kwdef struct ExternalClosure
    balance::Symbol = :fixed_savings
    numeraire::Symbol = :cpi
    scope::Symbol = :auto
    residual::String = ""
    target::Symbol = :none
end

fixed_foreign_savings(; scope = :auto, residual = "", target = :none) =
    ExternalClosure(balance = :fixed_savings, scope = scope, residual = residual,
                    target = target)
fixed_real_exchange(; numeraire = :cpi, scope = :auto, residual = "", target = :none) =
    ExternalClosure(balance = :fixed_rer, numeraire = numeraire, scope = scope,
                    residual = residual, target = target)

Base.@kwdef struct ModelOptions
    production::Symbol = :leontief_adapted
    klems_nesting::Symbol = :flat             # :nested, materials against KLE
    klems_materials::Symbol = :labelled       # :all nests the residual too
    generation_nest::Symbol = :none           # :technology nests generators
    skill_nesting::Symbol = :flat             # :nested nests every tier after the first
    esub_ne::Symbol = :linear
    trade::Symbol = :external_pfx
    mrio_external::Symbol = :error
    armington::Symbol = :auto                 # :cell per buyer, :region a composite, :none
    # :auto, or the nested categories
    armington_scope::Union{Symbol,Vector{Symbol}} = :auto
    armington_nesting::Symbol = :auto         # :two_level wherever a nest is built, else :flat
    armington_parent::Symbol = :value         # :first parents a :cell nest on its first origin
    export_nesting::Symbol = :flat
    export_agents::Symbol = :world
    export_lever::Symbol = :share
    # ad-valorem duty per cell; needs armington != :none
    tariff::Dict{Tuple{String,String},Float64} = Dict{Tuple{String,String},Float64}()
    # extra-system import duty per sector; needs esub_imp > 0 there, under :klems a residual one
    import_duty::Dict{String,Float64} = Dict{String,Float64}()
    # kg of the basket per unit of benchmark import value, per importing sector
    carbon_import_content::Dict{String,Float64} = Dict{String,Float64}()
    export_transform::Symbol = :none
    esub_cet::Union{Float64,Vector{Float64},Matrix{Float64}} = ESUB_CET_DEFAULT
    carbon::Symbol = :none
    carbon_revenue::Symbol = :government
    ets_clearing::Symbol = :secant      # :auxiliary clears the ETS by a cap row, not a secant
    carbon_basket::Symbol = :co2
    carbon_levy::Symbol = :output
    gwp::NamedTuple{(:ch4, :n2o, :sf6, :hfc, :pfc),NTuple{5,Float64}} = GWP_DEFAULT
    # price co2_hh
    carbon_hh::Bool = false
    # :fuel on the purchases the household's CO2 rides, :consumption on total consumption
    household_emissions::Symbol = :auto
    # border-duty regions; needs armington != :none
    cbam_regions::Vector{String} = String[]
    # :none | :data | benchmark rate(s)
    payroll_tax::Union{Symbol,Float64,Vector{Float64}} = :none
    # :none | :accounts | :accounts_level | benchmark rate(s) on capital income
    capital_tax::Union{Symbol,Float64,Vector{Float64}} = :none
    # benchmark direct-tax rate on rule income, and the benefit outlay as a wage-bill share
    income_tax::Union{Symbol,Float64,Vector{Float64}} = :none
    benefit_share::Union{Symbol,Float64,Vector{Float64}} = :auto   # 0.0 returns no benefit
    income_tax_scaling::Symbol = :wage_bill    # :disposable takes the rate on disposable income
    # :replacement sizes the outlay on the unemployment rate
    benefit_rule::Symbol = :wage_bill
    capital_market::Symbol = :regional
    capital_supply::Symbol = :stock
    return_investment::Symbol = :steady_state  # :replacement tracks the stock's return
    capital_ownership::Union{Symbol,Matrix{Float64}} = :domestic
    portfolio_income::Symbol = :bilateral      # :yield spreads portfolio income at one yield
    ownership_anchor::Symbol = :recalibrate
    new_capital_ownership::Symbol = :benchmark
    new_capital_financing::Symbol = :anchored  # :saving_share owns it in shares of saving
    corporate_account::Symbol = :none          # :accounts | :accounts_level splits the incorporated share off
    corporate_distribution::Symbol = :residual # :net takes distributed income paid less received
    corporate_tax_basis::Symbol = :source      # :residence taxes received corporate income
    corporate_saving::Symbol = :household      # :pool pools the retention, :enterprise saves it apart
    corporate_cfc::Symbol = :replacement       # :retention saves corporate cfc in the retention
                                               # (a :rental fund always saves it in the retention)
    corporate_cfc_basis::Symbol = :share       # :surplus scales cfc by the corporate surplus
    price_anchor::Symbol = :index              # :none builds no scale on the lagged budgets
    deficit_closure::Symbol = :auto            # :realised under fiscal = :deficit, else :anticipated
    cell_productivity::Bool = false           # PHIC, driven by dyn.phic
    productivity_form::Symbol = :augmenting   # :quantity leaves the leg's reference price
    public_agents::Symbol = :national
    national_allocation::Symbol = :value      # :quantity, fixed quantities across regions
    fiscal::Symbol = :deficit
    fiscal_instrument::Symbol = :ty
    fiscal_tax_form::Symbol = :scale
    fiscal_tax_floor::Symbol = :held           # :scaled scales the floor's transfer with :ty
    fiscal_scope::Symbol = :auto
    tax_incidence::Symbol = :national_pool
    investment_pool::Symbol = :national
    gov_scaling::Symbol = :national
    skills::Bool = false
    labour_slack::Symbol = :regional
    # :none | :data | floor on UR or URS, per skill or (region, skill); NaN sets none
    ur_floor::Union{Symbol,Float64,Vector{Float64},Matrix{Float64}} = :none
    participation::Symbol = :fixed
    # scalar, per region, or per (region, skill) under :by_skill
    part_elasticity::Union{Float64,Vector{Float64},Matrix{Float64}} = PART_ELASTICITY_DEFAULT
    labour_mobility::Symbol = :perfect
    heads_basis::Symbol = :supply
    ur_aggregate::Symbol = :wage_bill          # :heads weights the tier rates by labour force
    benefit_aggregate::Symbol = :auto          # the benefit's tier weights; :auto follows ur_aggregate
    # scalar, or per (region, skill); a bare vector keys on `labour_axis`
    esub_lab_cet::Union{Float64,Vector{Float64},Matrix{Float64}} = ESUB_LAB_CET_DEFAULT
    esub_cap_cet::Union{Float64,Vector{Float64}} = ESUB_CAP_CET_DEFAULT
    # nothing = every region, else the named ones
    behavioural_regions::Union{Nothing,Vector{String}} = nothing
    passive_labour::Symbol = :fixed
    les::Bool = false
    household::Symbol = :propensity
    investment::Symbol = :budget
    johansen_scaling::Symbol = :proportional
    # :auto: replacement cost under the propensity, else none; :rental scales with capital income
    depreciation_fund::Symbol = :auto
    propensity_source::Symbol = :residual
    observed_saving::Symbol = :adjusted       # :disposable reads B6N less P3 in place of B8N
    residual_fund::Symbol = :income           # :rental carries it on the owned rental
    propensity_form::Symbol = :auto
    marginal_saving_rate::Union{Nothing,Float64,Vector{Float64}} = nothing
    les_saving::Symbol = :total
    saving_by_source::Symbol = :uniform
    # one rate per skill, or per (region, skill)
    skill_saving_rates::Union{Nothing,Vector{Float64},Matrix{Float64}} = nothing
    skill_saving_level::Symbol = :proportional # :absolute takes them as given
    welfare::Symbol = :consumption
    benefit_timing::Symbol = :lagged
    benefit_indexation::Symbol = :none
    nfa_interest_incidence::Symbol = :unfunded
    flow_budget::Symbol = :consumption
    labour::LabourClosure = LabourClosure()
    external::ExternalClosure = ExternalClosure()
    esub_ces::Union{Float64,Vector{Float64}} = ESUB_CES_DEFAULT     # scalar or per-sector
    esub_linear::Union{Float64,Vector{Float64}} = ESUB_LINEAR_DEFAULT
    sigma_e::Union{Float64,Vector{Float64}} = SIGMA_E_DEFAULT
    sigma_m::Union{Float64,Vector{Float64}} = SIGMA_M_DEFAULT
    sigma_kle::Union{Float64,Vector{Float64}} = SIGMA_KLE_DEFAULT
    sigma_klem::Union{Float64,Vector{Float64}} = SIGMA_KLEM_DEFAULT
    sigma_kl::Union{Float64,Vector{Float64}} = SIGMA_KL_DEFAULT
    sigma_l::Union{Float64,Vector{Float64}} = SIGMA_L_DEFAULT
    sigma_hm::Union{Float64,Vector{Float64}} = SIGMA_HM_DEFAULT
    sigma_gen::Union{Float64,Vector{Float64}} = SIGMA_GEN_DEFAULT
    esub_c::Union{Float64,Vector{Float64}} = ESUB_C_DEFAULT   # scalar or per-region
    esub_x::Union{Float64,Vector{Float64}} = ESUB_X_DEFAULT
    esub_xr::Union{Float64,Vector{Float64}} = ESUB_X_DEFAULT
    esub_g::Union{Float64,Vector{Float64}} = 0.0
    esub_i::Union{Float64,Vector{Float64}} = 0.0
    # imports against the domestic intermediates, the residual ones under :klems; 0 keeps the root
    esub_imp::Union{Float64,Vector{Float64}} = 0.0
    # scalar, per-sector, or (base good, region); :auto is resolved by resolve_options
    esub_arm::Union{Symbol,Float64,Vector{Float64},Matrix{Float64}} = :auto
    esub_arm_dm::Union{Float64,Vector{Float64},Matrix{Float64}} = ESUB_ARM_DM_DEFAULT
    armington_values::Symbol = :auto          # :mean, one pair for every good
    klems_values::Symbol = :pooled            # :sector per-sector KLE, KLEM and HM centrals
    cap_sectors::Union{Vector{String},Symbol} = String[]   # eligible sectors, or :all
end

"Armington categories carrying an origin nest; `:auto` is the per-mode default."
arm_scope(opts::ModelOptions) =
    opts.armington === :auto ? error("armington = :auto depends on the data; pass the \
        options through resolve_options first") :
    opts.armington_scope isa Vector ? opts.armington_scope :
    opts.armington_scope === :auto ?
        (opts.armington == :cell ? _auto_scope(opts) : [:intermediate, :consumption]) :
        refuse("unknown armington_scope $(opts.armington_scope)")

"Whether the national public activity of category `c` buys through per-region origin nests."
national_nested(opts::ModelOptions, c) =
    opts.public_agents == :national && opts.armington == :cell && c in arm_scope(opts)

"Whether the national public activity of category `c` buys through per-region blocks or nests."
national_blocks(opts::ModelOptions, c) =
    opts.public_agents == :national &&
    (opts.national_allocation === :value && c in (:government, :investment, :inventory) ||
     national_nested(opts, c))

"Whether consumption buys per-(good, region) origin composites: `:region`, or `:cell` under les."
consumption_composites(opts::ModelOptions) =
    (opts.armington == :region || (opts.armington == :cell && opts.les)) &&
    :consumption in arm_scope(opts)

"Scope an `armington = :auto` nest takes: every category the build can key on a buyer."
_auto_scope(opts::ModelOptions) = [:intermediate, :consumption, :government, :investment]

"`opts` with its data-dependent defaults made concrete; shares `labour`, idempotent."
function resolve_options(d::MacroData, opts::ModelOptions)
    check_option(opts.armington, :armington)
    check_option(opts.armington_nesting, :armington_nesting)
    auto = opts.armington === :auto
    arm = !auto ? opts.armington :
          maximum(d.base_of) < length(d.sectors) ? :cell : :none
    auto && arm === :none && opts.armington_nesting === :two_level &&
        refuse("armington = :auto builds no origin nest where every base good has one \
            origin, as here, so armington_nesting = :two_level has none to split; set \
            armington_nesting = :flat or :auto")
    nest = opts.armington_nesting !== :auto ? opts.armington_nesting :
           arm === :none ? :flat : :two_level
    scope = auto && arm === :cell && opts.armington_scope === :auto ?
        _auto_scope(opts) : opts.armington_scope
    ea = opts.esub_arm
    ea isa Symbol && ea !== :auto && refuse("unknown esub_arm $ea")
    ea === :auto && (ea = arm !== :none && nest === :flat ? opts.esub_arm_dm :
                          ESUB_ARM_DEFAULT)
    av, ea, ed = _arm_values(d, opts, arm, nest, ea)
    kle, klem, hm = _klems_values(d, opts)
    dcl = deficit_closure_of(opts)
    bs = benefit_share_of(d, opts)
    he = _hh_emissions(d, opts)
    (arm === opts.armington && nest === opts.armington_nesting &&
     scope === opts.armington_scope && ea === opts.esub_arm && ed === opts.esub_arm_dm &&
     av === opts.armington_values && kle === opts.sigma_kle && klem === opts.sigma_klem &&
     hm === opts.sigma_hm && dcl === opts.deficit_closure && bs === opts.benefit_share &&
     he === opts.household_emissions) &&
        return opts
    kw = (; (f => getfield(opts, f) for f in fieldnames(ModelOptions))...)
    return ModelOptions(; merge(kw, (armington = arm, armington_nesting = nest,
                                     armington_scope = scope, esub_arm = ea, esub_arm_dm = ed,
                                     armington_values = av, sigma_kle = kle, sigma_klem = klem,
                                     sigma_hm = hm, deficit_closure = dcl,
                                     benefit_share = bs, household_emissions = he))...)
end

"Resolved origin elasticities: `:product` writes (base good, region) matrices from the data."
function _arm_values(d::MacroData, opts::ModelOptions, arm, nest, ea)
    check_option(opts.armington_values, :armington_values)
    v = opts.armington_values
    arm === :none && v !== :auto && v !== :mean && refuse("armington_values = :$v sets origin \
        elasticities, and armington = :none builds no origin nest; set armington_values = :auto")
    arm === :none && return :mean, ea, opts.esub_arm_dm
    has = !any(isnan, d.arm_sigma_m)
    dflt = opts.esub_arm === :auto && opts.esub_arm_dm == ESUB_ARM_DM_DEFAULT
    v === :auto && (v = has && dflt ? :product : :mean)
    v === :mean && return v, ea, opts.esub_arm_dm
    has || refuse("armington_values = :product reads the per-product origin elasticities, \
        absent from this dataset; set armington_values = :mean")
    sd = d.arm_sigma_m ./ 2
    sa = arm !== :none && nest === :flat ? sd : d.arm_sigma_m
    opts.esub_arm isa Matrix && opts.esub_arm == sa && opts.esub_arm_dm == sd &&
        return v, opts.esub_arm, opts.esub_arm_dm
    dflt || refuse("armington_values = :product sets esub_arm and esub_arm_dm from the data, \
        and they are set here; drop them or set armington_values = :mean")
    return v, sa, sd
end

"Resolved KLE, KLEM and HM elasticities: `:sector` writes the per-sector centrals."
function _klems_values(d::MacroData, opts::ModelOptions)
    check_option(opts.klems_values, :klems_values)
    cur = (opts.sigma_kle, opts.sigma_klem, opts.sigma_hm)
    opts.klems_values === :pooled && return cur
    opts.production === :klems || refuse("klems_values = :sector sets the KLEMS nests, which \
        production = :$(opts.production) does not build; set production = :klems")
    col = (d.sigma_kle_sector, d.sigma_klem_sector, d.sigma_hm_sector)
    any(c -> any(isnan, c), col) && refuse("klems_values = :sector reads the per-sector \
        elasticities, absent from this dataset; set klems_values = :pooled")
    all(c isa Vector && c == x for (c, x) in zip(cur, col)) && return cur
    cur == (SIGMA_KLE_DEFAULT, SIGMA_KLEM_DEFAULT, SIGMA_HM_DEFAULT) ||
        refuse("klems_values = :sector sets sigma_kle, sigma_klem and sigma_hm from the data, \
            and they are set here; drop them or set klems_values = :pooled")
    return copy.(col)
end

"Resolved household emissions base: `:auto` takes fuel where its share is half or more everywhere."
function _hh_emissions(d::MacroData, opts::ModelOptions)
    check_option(opts.household_emissions, :household_emissions)
    v = opts.household_emissions
    has = any(>(0), d.hhco2)
    v === :fuel && !has && refuse("household_emissions = :fuel places household CO2 on the \
        fuel the household buys, and this dataset carries none by row; set \
        household_emissions = :consumption")
    v === :auto || return v
    low = has ? [r for (r, s) in zip(d.regions, hh_fuel_share(d)) if s < HH_FUEL_MAJORITY] :
          String[]
    has && isempty(low) && return :fuel
    has && @warn "household_emissions = :auto: fuel is under half of the household's \
        purchases of the goods carrying its CO2 in $(join(low, ", ")), so household \
        emissions follow total consumption; household_emissions = :fuel places them on \
        those goods" maxlog = 1
    !has && any(>(0), d.co2_hh) && @warn "household_emissions = :auto: this dataset carries no \
        household CO2 by row; household emissions follow total consumption" maxlog = 1
    return :consumption
end

"Resolved deficit closure: `:auto` solves the rule's net outlay under a deficit, else anticipates."
function deficit_closure_of(opts::ModelOptions)
    check_option(opts.deficit_closure, :deficit_closure)
    opts.deficit_closure === :auto || return opts.deficit_closure
    return opts.fiscal === :deficit ? :realised : :anticipated
end

"Resolved debt feedback: `:auto` steers a deviation stock that would otherwise compound."
function debt_feedback_of(opts::ModelOptions, dyn)
    check_option(dyn.debt_feedback, :debt_feedback)
    dyn.debt_feedback === :auto || return dyn.debt_feedback
    dyn.debt_accumulation === :deviation || return :none
    real = deficit_closure_of(opts) === :real && dyn.capital_accum && dyn.indexation === :lagged
    coupon = opts.fiscal === :deficit && any(!iszero, dyn.debt_interest) &&
             !(dyn.indexation === :current && dyn.current_residual === :government)
    return (real || coupon) && !any(dyn.debt_feedback_speed .<= dyn.debt_interest) ? :path :
           :none
end

"Resolved deficit basis of the debt: `:auto` nets a money-held deficit at base prices."
function debt_deviation_basis_of(opts::ModelOptions, dyn)
    check_option(dyn.debt_deviation_basis, :debt_deviation_basis)
    dyn.debt_deviation_basis === :auto || return dyn.debt_deviation_basis
    return opts.fiscal === :balanced ? :nominal : :real
end

"Resolved foreign-stock feedback: `:auto` spends on a remunerated stock where a budget takes it."
function nfa_feedback_of(opts::ModelOptions, dyn)
    check_option(dyn.nfa_feedback, :nfa_feedback)
    check_option(dyn.nfa_spending_entry, :nfa_spending_entry)
    dyn.nfa_feedback === :auto || return dyn.nfa_feedback
    # a per-region lever under fixed saving keeps a root at 1 + rate
    fixed = regional_fsav(opts) && opts.external.balance === :fixed_savings
    return any(!iszero, dyn.nfa_interest) && opts.external.target === :none && !fixed &&
           (opts.household === :propensity || dyn.nfa_spending_entry === :budget) ?
           :consumption : :none
end

"Speed of the foreign stocks' target root per region; `:debt_steer` takes the debt steer's."
function nfa_target_speed_of(opts::ModelOptions, dyn, R)
    v = dyn.nfa_target_speed
    v isa Symbol || return _region_vec(v, R)
    check_option(v, :nfa_target_speed)
    pub = opts.public_agents === :regional
    return [_perreg(dyn.debt_feedback_speed, pub ? ri : 1) for ri in 1:R]
end

"Resolved rate update: `:auto` reads the state on the own map and benchmark paths past two periods."
function nfa_rate_update_of(dyn)
    check_option(dyn.nfa_rate_update, :nfa_rate_update)
    dyn.nfa_rate_update === :auto || return dyn.nfa_rate_update
    return dyn.nfa_rate_map === :own && dyn.measurement_paths === :benchmark &&
           dyn.n_periods > 2 ? :state : :benchmark
end

Base.@kwdef struct DynOptions
    n_periods::Int = N_PERIODS_DEFAULT
    rho1::Union{Float64,Vector{Float64}} = RHO1_DEFAULT
    consumption_expect_weight::Union{Float64,Vector{Float64}} = CONSUMPTION_EXPECT_WEIGHT_DEFAULT
    consumption_clip::Symbol = :capacity
    constrained_share::Union{Float64,Vector{Float64}} = CONSTRAINED_SHARE_DEFAULT
    benefits::Union{Float64,Vector{Float64}} = BENEFITS_DEFAULT           # benefit share of wage income
    # rate, or :data
    income_tax_rate::Union{Nothing,Float64,Vector{Float64},Symbol} = nothing
    closure::Union{Symbol,Dict{String,Symbol}} = :return_to_base
    gov_income_elasticity::Union{Float64,Vector{Float64}} = 0.0
    gov_scale_base::Symbol = :gross
    investment_closure::Symbol = :fixed
    pool_members::Symbol = :positive           # regions summed into a national pool
    inventory_rule::Symbol = :fixed
    investment_allocation::Symbol = :fixed
    inv_return_elast::Union{Float64,Vector{Float64}} = INV_RETURN_ELAST_DEFAULT   # sensitivity of :returns
    investment_adj_speed::Union{Float64,Vector{Float64}} = 1.0
    investment_savings_ema::Union{Float64,Vector{Float64}} = 1.0
    investment_scale_growth_cap::Union{Nothing,Float64,Vector{Float64}} = nothing
    investment_scale_base::Symbol = :auto
    capital_accum::Bool = false
    capital_base::Union{Symbol,Float64,Vector{Float64}} = :investment_ratio
    capital_growth::Symbol = :balanced
    capital_user_cost::Union{Float64,Vector{Float64}} = CAPITAL_USER_COST_DEFAULT
    # scalar, per-region, or :data
    depreciation::Union{Float64,Vector{Float64},Symbol} = DEPRECIATION_DEFAULT
    current_residual::Symbol = :auto    # :index where the anchor scale can act, else :investment
    block_shares::Symbol = :benchmark   # :lagged reindexes on lagged block prices
    # fixed-point delivery tolerance
    current_rtol::Float64 = CURRENT_RTOL_DEFAULT
    budget_accel::Symbol = :vector
    warmstart::Bool = false                # seed each solve from the previous one
    solve_continuation::Symbol = :parameters
    gdp_side::Symbol = :production
    agg_gdp_basis::Symbol = :auto            # :auto follows gdp_side and gdp_index
    gdp_index::Symbol = :fixed_base          # read under gdp_side = :production
    agg_units::Symbol = :legacy
    report_detail::Symbol = :standard
    passive_unemployment::Symbol = :zero
    debt0::Union{Float64,Vector{Float64}} = 0.0
    debt_accumulation::Symbol = :deviation   # :deficit adds the whole deficit to the stock
    debt_deviation_basis::Symbol = :auto     # :nominal under a money-held deficit, else :real
    nfa0::Union{Float64,Vector{Float64}} = 0.0
    gdp_valuation::Symbol = :market
    gdp_deflator::Symbol = :consumer_price
    capital_consumption::Symbol = :replacement
    tax_attribution::Symbol = :consuming
    destock_attribution::Symbol = :auto
    destock_pricing::Symbol = :index
    indexation::Symbol = :lagged
    anchor::Symbol = :require
    debt_interest_incidence::Symbol = :unfunded
    debt_target::Union{Nothing,Function} = nothing
    debt_target_speed::Union{Float64,Vector{Float64}} = DEBT_TARGET_SPEED_DEFAULT
    debt_feedback::Symbol = :auto
    debt_feedback_speed::Union{Float64,Vector{Float64}} = DEBT_FEEDBACK_SPEED_DEFAULT
    debt_steer_offset::Symbol = :in_period
    measurement_paths::Symbol = :benchmark
    measurement_hold::Symbol = :assets
    nfa_feedback::Symbol = :auto
    nfa_feedback_speed::Union{Symbol,Float64,Vector{Float64}} = :measured
    nfa_spending_entry::Symbol = :budget   # :signal takes the spending in the rule's signal
    interest_entry::Symbol = :budget
    nfa_rate_weights::Symbol = :uniform
    nfa_rate_map::Symbol = :own
    nfa_target_speed::Union{Symbol,Float64,Vector{Float64}} = :debt_steer
    nfa_rate_update::Symbol = :auto
    tariff_revenue::Symbol = :spend
    migration::Symbol = :none
    mig_signal::Symbol = :additive
    migration_demand::Symbol = :none
    mig_regions::Union{Nothing,Vector{String}} = nothing   # nothing = all regions
    mig_wage_elast::Union{Float64,Vector{Float64}} = 0.0   # response to relative real wages
    mig_ur_elast::Union{Float64,Vector{Float64}} = 0.0     # response to relative unemployment
    mig_inflow::Function = (r, t) -> 0.0   # external net inflow rate
    labour_reallocation::Symbol = :instant
    hire_speed::Union{Float64,Vector{Float64}} = 0.0
    fire_speed::Union{Float64,Vector{Float64}} = 0.0

    xi::Function = (r, t) -> 1.0           # expectations path
    epsilon::Function = (r, t) -> 0.0      # consumption-shock intensity
    lref::Function = (r, t) -> 1.0         # labour supply reference (scale of base)
    lref_skill::Function = (r, k, t) -> 1.0  # per-skill, multiplying lref
    wint::Function = (r, k, t) -> 1.0        # scale on the wage intercept, per tier
    delta::Function = (r, t) -> 0.0        # labour disruption
    caps::Function = (s, t) -> Inf         # cap as share of base output
    # money per kg of the carbon_basket base
    carbon_price::Function = (s, t) -> 0.0
    # money per kg of household direct CO2; needs carbon_hh
    carbon_price_hh::Function = (r, t) -> 0.0
    # on the cbam_regions cells
    cbam_price::Function = t -> 0.0
    ets_cap::Union{Nothing,Function} = nothing   # cap in kg; needs carbon = :ets
    phil::Function = (s, t) -> 1.0         # labour productivity
    phils::Function = (s, k, t) -> 1.0     # per-skill, multiplying phil; needs skills
    phik::Function = (s, t) -> 1.0         # capital productivity
    phim::Function = (s, t) -> 1.0         # intermediate-input productivity
    # held return; needs capital_supply = :return
    return_path::Union{Nothing,Function} = nothing
    # needs cell_productivity
    phic::Function = (i, s, t) -> 1.0
    # needs labour_mobility = :cet
    lref_sector::Function = (s, t) -> 1.0
    pwm::Function = (s, t) -> 1.0          # needs the external account
    pfx::Function = t -> 1.0               # money price of foreign exchange, a change of units in the period it moves
    export_demand::Function = (r, t) -> 1.0   # needs the external account
    # addition to rule income, base prices
    income_spillover::Function = (r, t) -> 0.0
    wealth_mpc::Union{Float64,Vector{Float64}} = 0.0   # per unit of excess savings
    debt_interest::Union{Float64,Vector{Float64}} = 0.0    # per-period rate on public debt
    nfa_interest::Union{Float64,Vector{Float64}} = 0.0     # per-period rate on the NFA stocks
    nfa_basis::Symbol = :trade
    # needs external target = :path
    ca_path::Function = (r, t) -> 0.0
    # nothing = benchmark
    gdef_path::Union{Nothing,Function} = nothing
    # (origin sector, buying region, t) -> rate
    tariff::Union{Nothing,Function} = nothing
    # (importing sector, t) -> rate
    import_duty::Union{Nothing,Function} = nothing
    # (region, t) -> rate
    payroll_tax::Union{Nothing,Function} = nothing
    # (region, t) -> rate
    capital_tax::Union{Nothing,Function} = nothing
end

"Copy `dyn` with the named fields replaced."
function _with(dyn::DynOptions; kw...)
    all(hasfield(DynOptions, f) for f in keys(kw)) ||
        error("no DynOptions field among $(keys(kw))")
    return DynOptions(; (f => get(kw, f, getfield(dyn, f)) for f in fieldnames(DynOptions))...)
end

"Admissible values of every symbol-valued option."
const OPTION_VALUES = (
    production = (:leontief, :leontief_adapted, :ces, :linear, :klems),
    klems_nesting = (:flat, :nested),
    klems_materials = (:labelled, :all),
    generation_nest = (:none, :technology),
    skill_nesting = (:flat, :nested),
    esub_ne = (:linear, :ces),
    trade = (:external_pfx, :mrio),
    mrio_external = (:error, :internalise),
    armington = (:none, :cell, :region, :auto),
    armington_scope = (:intermediate, :consumption, :government, :investment, :inventory),
    armington_nesting = (:flat, :two_level, :auto),
    armington_parent = (:first, :value),
    productivity_form = (:quantity, :augmenting),
    export_nesting = (:flat, :region),
    export_agents = (:world, :region),
    export_lever = (:share, :own),
    export_transform = (:none, :cet),
    carbon = (:none, :tax, :ets),
    carbon_revenue = (:government, :household),
    ets_clearing = (:secant, :auxiliary),
    carbon_basket = (:co2, :ghg),
    carbon_levy = (:output, :fuel),
    household_emissions = (:auto, :fuel, :consumption),
    capital_market = (:regional, :national, :sectoral, :cet),
    capital_supply = (:stock, :return),
    return_investment = (:steady_state, :rule, :replacement),
    portfolio_income = (:bilateral, :yield),
    new_capital_ownership = (:benchmark, :saving),
    new_capital_financing = (:saving_share, :anchored),
    corporate_account = (:none, :accounts, :accounts_level),
    corporate_distribution = (:residual, :net),
    corporate_tax_basis = (:source, :residence),
    corporate_saving = (:household, :pool, :enterprise),
    corporate_cfc = (:retention, :replacement),
    price_anchor = (:index, :none),
    deficit_closure = (:anticipated, :realised, :real, :auto),
    ownership_anchor = (:recalibrate, :wedge),
    public_agents = (:national, :regional),
    national_allocation = (:quantity, :value),
    fiscal = (:deficit, :balanced),
    fiscal_instrument = (:ty, :tc, :lump_sum, :income_tax, :payroll, :capital),
    fiscal_tax_form = (:scale, :additive),
    fiscal_tax_floor = (:held, :scaled),
    benefit_rule = (:wage_bill, :replacement),
    fiscal_scope = (:auto, :regional, :national),
    tax_incidence = (:national_pool, :source_region),
    investment_pool = (:national, :regional),
    gov_scaling = (:national, :regional),
    labour_slack = (:regional, :by_skill),
    participation = (:fixed, :elastic, :by_skill),
    labour_mobility = (:perfect, :cet),
    labour_reallocation = (:instant, :partial),
    heads_basis = (:supply, :demand, :demand_billed),
    ur_aggregate = (:wage_bill, :heads),
    benefit_aggregate = (:auto, :wage_bill, :heads),
    ur0_missing = (:default, :error),
    passive_labour = (:fixed, :elastic),
    labour_deflator = (:cpi, :consumer_price),
    labour_axis = (:auto, :region, :skill),
    labour_wedge = (:none, :income_tax),
    labour_floor_lag = (:realised, :lifted),
    external_balance = (:fixed_savings, :fixed_rer),
    external_numeraire = (:cpi, :wage),
    external_scope = (:auto, :regional),
    external_target = (:none, :benchmark, :gdp_share, :path),
    closure = (:return_to_base, :scarred, :frozen),
    gov_scale_base = (:gross, :net),
    investment_closure = (:fixed, :keynesian, :returns),
    pool_members = (:positive, :all),
    inventory_rule = (:fixed, :output),
    investment_allocation = (:fixed, :returns),
    investment_scale_base = (:auto, :gross, :net),
    capital_base = (:investment_ratio, :cfc, :rental),
    capital_growth = (:balanced, :none),
    current_residual = (:investment, :consumption, :government, :index, :auto),
    block_shares = (:benchmark, :lagged),
    budget_accel = (:vector, :rows, :none),
    consumption_clip = (:capacity, :floor_only, :share),
    gdp_side = (:income, :expenditure, :production),
    agg_gdp_basis = (:expenditure_market, :regional, :auto),
    gdp_index = (:fixed_base, :chained),
    capital_consumption = (:rental, :replacement),
    agg_units = (:legacy, :level, :index),
    report_detail = (:standard, :extended),
    passive_unemployment = (:zero, :benchmark, :nan),
    gdp_valuation = (:market, :factor_cost),
    gdp_deflator = (:consumer_price, :cpi_index, :output_price),
    tax_attribution = (:consuming, :producing),
    destock_attribution = (:auto, :origin, :holder),
    destock_pricing = (:index, :market),
    indexation = (:lagged, :current),
    anchor = (:require, :strict, :off),
    debt_interest_incidence = (:unfunded, :government),
    debt_accumulation = (:deviation, :deficit),
    debt_deviation_basis = (:auto, :nominal, :real),
    debt_feedback = (:auto, :path, :none),
    debt_steer_offset = (:in_period, :none),
    measurement_paths = (:benchmark, :policies),
    measurement_hold = (:assets, :capital),
    nfa_feedback = (:auto, :consumption, :none),
    nfa_spending_entry = (:budget, :signal),
    interest_entry = (:budget, :signal),
    nfa_feedback_speed = (:measured, :import_share),
    nfa_rate_weights = (:uniform, :own_response),
    nfa_rate_map = (:own, :impact),
    nfa_target_speed = (:debt_steer,),
    nfa_rate_update = (:auto, :state, :regime, :benchmark),
    solve_continuation = (:none, :parameters),
    nfa_basis = (:trade, :current_account),
    tariff_revenue = (:spend, :recycle),
    migration = (:none, :flow, :by_skill),
    mig_signal = (:additive, :harris_todaro),
    migration_demand = (:none, :scaled),
    household = (:propensity, :rule),
    investment = (:budget, :saving, :johansen),
    johansen_scaling = (:proportional, :additive),
    depreciation_fund = (:auto, :none, :rental, :replacement, :benchmark),
    propensity_source = (:residual, :accounts),
    observed_saving = (:adjusted, :disposable),
    residual_fund = (:income, :rental),
    propensity_form = (:auto, :average, :affine),
    les_saving = (:total, :supernumerary),
    saving_by_source = (:uniform, :by_skill),
    skill_saving_level = (:absolute, :proportional),
    welfare = (:consumption, :saving),
    benefit_timing = (:lagged, :current),
    benefit_indexation = (:none, :cpi),
    nfa_interest_incidence = (:unfunded, :paid),
    flow_budget = (:consumption, :apart),
    benefit_share = (:auto, :data),
    income_tax_scaling = (:disposable, :wage_bill),
    corporate_cfc_basis = (:surplus, :share),
    armington_values = (:auto, :product, :mean),
    klems_values = (:pooled, :sector),
    armington_band = (:none, :estimates),
    measure = (:scenario, :draw),
    tax_floor = (:held, :scaled),
    self_employed_labour = (:excluded, :proportional),
    accounts_check = (:warn, :refuse),
)

"A setting refused before it runs, or a measurement refused on what it reads."
struct Refusal <: Exception
    msg::String
end
Base.showerror(io::IO, e::Refusal) = print(io, e.msg)
refuse(msg) = throw(Refusal(msg))

"Reject `v` unless `OPTION_VALUES[opt]` admits it."
check_option(v, opt::Symbol) = v in OPTION_VALUES[opt] || refuse("unknown $opt $v")

"Whether the stock sets investment."
_stock_investment(opts) = opts.capital_supply === :return ?
    opts.return_investment === :steady_state : opts.return_investment === :replacement

"Closure of `r`; a Dict falls back to the default."
household_closure(dyn, r) =
    dyn.closure isa Symbol ? dyn.closure : get(dyn.closure, r, :return_to_base)

"Reject a wage-setting closure outside the ranges of tab:wage."
function check_labour(lc::LabourClosure)
    all(x -> 0 <= x <= 1, lc.alpha) || refuse("labour alpha must lie in [0, 1]")
    all(>=(0), lc.beta) || refuse("labour beta must be non-negative")
    all(x -> 0 <= x <= 1, lc.gamma) || refuse("labour gamma must lie in [0, 1]")
    all(x -> 0 <= x <= 1, lc.sigma) || refuse("labour sigma must lie in [0, 1]")
    check_option(lc.floor_lag, :labour_floor_lag)
    return nothing
end

_perreg(x::AbstractVector, ri) = x[ri]
_perreg(x, ri) = x
