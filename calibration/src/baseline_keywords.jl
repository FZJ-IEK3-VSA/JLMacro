# Keyword defaults and admissible symbols of the calibration's functions configured by keyword.

"Default of each keyword of fit_baseline with a fixed one; license reads the environment."
const FIT_BASELINE_DEFAULTS = (start = nothing,)

const HINDCAST_DEFAULTS = (fit_on = nothing, prior = true, start = nothing)

const TARGETS_FROM_DATA_DEFAULTS = (period = 1, families = :default, deflator = nothing,
    path = :endpoint, sd = 0.0, sd_kind = :absolute, interpolated_sd = nothing,
    interpolated_sd_kind = nothing, valuation = :market, share_rows = :drop_largest,
    regions = :all, share_of = :gdp, level = :auto, tax_attribution = :consuming,
    origin_prices = nothing, origin_volumes = nothing, duty_take = nothing)
const TARGETS_FROM_DATA_VALUES = (families = (:default, keys(HISTORY_FAMILIES)...),
    path = (:endpoint, :geometric), sd_kind = BASELINE_VALUES.sd_kind,
    interpolated_sd_kind = BASELINE_VALUES.sd_kind, valuation = (:market, :factor_cost),
    share_rows = (:drop_largest, :all), regions = (:all,), share_of = (:gdp, :absorption),
    level = (:auto, :regional, :aggregate), tax_attribution = (:consuming, :producing))

const PRIOR_FROM_FIT_DEFAULTS = (dyn = nothing, rate = :mean, sd = :keep,
    sd_floor = HISTORY_SD_FLOOR, sd_scaling = :linear, periods = nothing, profile = nothing,
    breaks = Int[], period = 1, history_period = 1, source = :instrument, instruments = :all)
const PRIOR_FROM_FIT_VALUES = (rate = (:mean, :last, :trend), sd = (:keep, :spread),
    sd_scaling = (:linear, :sqrt), profile = BASELINE_VALUES.profile,
    source = (:instrument, :driver), instruments = (:all,))

const APPLY_BASELINE_DEFAULTS = (changes = Symbol[],)
"Defaults of refit_baseline; start is the fit's own parameters."
const REFIT_BASELINE_DEFAULTS = (changes = Symbol[], refit_uncertainty = :spec)
const REFIT_BASELINE_VALUES = (refit_uncertainty = BASELINE_VALUES.refit_uncertainty,)

const STRUCTURAL_DEFAULTS = (periods = nothing, gdp = nothing, shares = nothing,
    intensity = nothing, breaks = Int[], shares_by = :contrast, share_of = :value_added,
    sd = STRUCTURAL_SD, prior_sd = STRUCTURAL_PRIOR_SD)
const STRUCTURAL_VALUES = (shares_by = (:contrast, :taste, :use),
                           share_of = (:value_added, :gross_output))

"Defaults of forward_calibration; gdp has none, and BaselineSpec fields pass through."
const FORWARD_CALIBRATION_DEFAULTS = (periods = nothing, shares = nothing, mix = nothing,
    energy = nothing, energy_deflator = :none, segments = nothing, generation_cost = nothing,
    gdp_concept = :absorption, capital = :stated, closures = :strict, generators = :held,
    small_sectors = :held, max_fall = 0.0, weights = :unit, prior_sd = FORWARD_PRIOR_SD,
    segment_prior_sd = FORWARD_SEGMENT_PRIOR_SD, engine = :sequential, carriers = :productivity)
const FORWARD_CALIBRATION_VALUES = (
    energy_deflator = DEFLATOR_KEYS, gdp_concept = FC_GDP, capital = FC_CAPITAL,
    carriers = FC_CARRIERS,
    closures = (:strict, :any),
    generators = (:held, :fitted), small_sectors = (:held, :fitted),
    weights = BASELINE_VALUES.weights, engine = BASELINE_VALUES.engine)

"Defaults of forward_options; under a cap :auto takes the reference's levy, account and revenue."
const FORWARD_OPTIONS_DEFAULTS = (net_saving = :constant, world = :closed, carbon = :none,
    carbon_households = false, generation = false, aeei = false, capped = String[],
    segments = nothing, data = nothing, cbam_segment = "", free_allocation = :none,
    carbon_levy = :auto, permit_revenue = :auto, fuel_account = :auto,
    fuel_carbon = Dict{String,Float64}())
const FORWARD_OPTIONS_VALUES = (net_saving = FC_NET_SAVING, world = FC_WORLD,
    carbon = FC_CARBON, free_allocation = FC_FREE, carbon_levy = (:auto, FC_LEVY...),
    permit_revenue = (:auto, OPTION_VALUES.permit_revenue...),
    fuel_account = (:auto, OPTION_VALUES.fuel_account...))

const FORWARD_DYN_DEFAULTS = (capital = :stated, depreciation = FORWARD_DEPRECIATION,
    aeei = 0.0, generation = nothing, capped = String[], co2_price = nothing,
    co2_price_hh = nothing, ets_cap = nothing, segments = nothing, free_allocation = nothing)
const FORWARD_DYN_VALUES = (capital = FC_CAPITAL,)
const FORWARD_DEPARTURES_DEFAULTS = (capital = :stated, carriers = :productivity, energy = nothing)
const FORWARD_DEPARTURES_VALUES = (capital = FC_CAPITAL, carriers = FC_CARRIERS)

"Defaults of generation_mix; region, values and periods have none."
const GENERATION_MIX_DEFAULTS = (reference = :largest, cells = :sales, sd = 0.0,
    prior_sd = 1.0, profile = :free, deflator = :output_price, legs = :auto)
const GENERATION_MIX_VALUES = (reference = (:largest, :none), cells = (:sales, :purchases),
    profile = BASELINE_VALUES.profile,
    deflator = DEFLATOR_KEYS, legs = (:auto, :producers, :all))

const MC_DRIFT_DEFAULTS = (probs = (0.05, 0.5, 0.95),)
