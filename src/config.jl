# Labels, solver starts and bounds, licence; parameters: data/parameters.json.

using PATHSolver
import JSON

# courtesy licence to 2035-12-31; PATH_LICENSE_STRING overrides
const PATH_LICENSE = "1259252040&Courtesy&&&USR&GEN2035&5_1_2026&1000&PATH&GEN&31_12_2035&\
    0_0_0&6000&0_0"
set_path_license() = haskey(ENV, "PATH_LICENSE_STRING") ||
    PATHSolver.c_api_License_SetString(PATH_LICENSE)

const SKILLS = ["low", "med", "high"]   # fixture tiers; the model uses MacroData.skills
# hh_gross_os: household B2A3G incl. mixed income B3G
const ACCOUNT_ITEMS = (:hh_gross_os, :hh_mixed_income, :hh_dist_received, :tot_gross_os,
                       :corp_gross_os, :corp_income_tax, :corp_dist_paid,
                       :corp_dist_received, :corp_gross_saving, :corp_cfc, :tot_cfc,
                       :hhnp_net_saving, :hhnp_cons, :hhnp_disp_income, :tot_comp)
const TAX_SHED_AUTO = :accounts        # tax_shed :auto where accounts allow
const UR_FLOOR = 1e-4                     # solver floor on UR, URS, ur0
const FLOOR_BIND_ATOL = 1e-9              # a rate this near its floor is at it
const FLOOR_RESTORE_RTOL = 1e-9           # how far the floor re-solve may move it
const ETSP_START = 0.02                # permit-price start, off its zero bound
const KTAX_START = 0.01                # capital-instrument start, off a zero rate
const PATH_DEFAULT_TOLERANCE = 1e-6    # PATH's own convergence tolerance, which a polish restores
const POOL_ROOT_PERIODS = 40          # periods the keynesian pool's loop is read over
const CAPITAL_WEDGE_FLOOR = -0.5       # half the net rental: capital-income tax rate -1
const REFUSED_STATUS = "REFUSED"       # status of a period a guard refuses
const DRIFT_WARN_SHARE = 0.1           # gap under this share of the run's largest: spillover
const DRIFT_WARN_FLOOR = 1e-6          # a wage gap below this is noise
const DRIFT_GROWTH_RTOL = 1e-9         # slack in the unslowed-growth test
const DRIFT_STEP_RTOL = 1e-12          # a step this small against its value: rounding
const DRIFT_GAIN_READINGS = 4          # readings judged together
const DRIFT_GAIN_TOL = 0.05            # how far their geometric mean must exceed one
const DRIFT_GAIN_SHARE = 0.25          # the same against its region's largest
const EXTERNAL_RESIDUAL = "external"

const PARAMETERS_FILE = joinpath(dirname(@__DIR__), "data", "parameters.json")

# admissible ranges, each a test and what it admits
const _POSITIVE = (x -> isfinite(x) && x > 0, "a finite number above 0")
const _NONNEG = (x -> isfinite(x) && x >= 0, "a finite number of 0 or more")
const _COUNT = (x -> x >= 1, "a whole number of 1 or more")
const _UNIT = (x -> 0 < x < 1, "a number between 0 and 1")
const _SHARE = (x -> 0 < x <= 1, "a number above 0 and at most 1")
const _FACTOR = (x -> isfinite(x) && x >= 1, "a finite number of 1 or more")

# Schema; a key is its constant's name, lower case, less _DEFAULT; `T => range` checks a range.
const PARAMETER_SCHEMA = (
    production = (esub_linear = Float64, esub_ces = Float64, sigma_e = Float64,
                  sigma_m = Float64, sigma_kle = Float64, sigma_klem = Float64,
                  sigma_kl = Float64, sigma_l = Float64, sigma_hm = Float64,
                  sigma_gen = Float64),
    trade = (esub_x = Float64, esub_arm = Float64, esub_arm_lo = Float64, esub_arm_hi = Float64,
             esub_arm_dm = Float64, esub_cet = Float64, fx_endowment = Float64 => _POSITIVE),
    labour = (ur0 = Float64, wage_beta = Float64, phillips_alpha = Float64,
              part_elasticity = Float64, esub_lab_cet = Float64),
    capital = (depreciation = Float64, capital_user_cost = Float64,
               inv_return_elast = Float64, esub_cap_cet = Float64),
    household = (esub_c = Float64, frisch = Float64, c_other_coef = Float64,
                 benefits = Float64, rho1 = Float64, constrained_share = Float64,
                 consumption_expect_weight = Float64, cons_floor = Float64,
                 cons_floor_labour = Float64),
    fiscal = (anchor_deficit_floor = Float64, debt_target_speed = Float64,
              debt_feedback_speed = Float64),
    carbon = (gwp = (ch4 = Float64, n2o = Float64, sf6 = Float64, hfc = Float64,
                     pfc = Float64),
              fuel_coverage = Float64),
    calibration = (va_identity_tolerance = Float64, active_output_threshold = Float64,
                   mrio_external_tolerance = Float64, essential_score_threshold = Float64,
                   essential_coef_threshold = Float64, ras_max_iter = Int, ras_tol = Float64,
                   factor_market_floor = Float64),
    run = (n_periods = Int, solve_iteration_limit = Int, current_rtol = Float64,
           ets_max_iter = Int, ets_rtol = Float64, ets_warn_rtol = Float64,
           ets_rtol_fit = Float64, current_rtol_fit = Float64, fiscal_max_iter = Int,
           budget_max_iter = Int, steer_extra_steps = Int, nfa_read_max_steps = Int,
           ets_stall_steps = Int, replication_atol = Float64, bound_atol = Float64,
           zero_near = Float64 => _UNIT, cap_shut = Float64 => _UNIT,
           units_margin = Float64, scaled_value_min = Float64,
           continuation_steps = Vector{Int} => _COUNT, continuation_halvings = Int => _NONNEG),
    baseline = (fit_max_iter = Int => _COUNT, fit_tol = Float64 => _UNIT,
                fit_step = Float64 => _UNIT, fit_noise_tol = Float64 => _POSITIVE,
                fit_lambda0 = Float64 => _POSITIVE, fit_lambda_max = Float64 => _POSITIVE,
                fit_polish_gain = Float64 => _FACTOR,
                resolution_margin = Float64 => _POSITIVE, step_halvings = Int => _NONNEG,
                step_growth = Float64 => _FACTOR, zero_rounding = Float64 => _NONNEG,
                sensitivity_factor = Float64 => _FACTOR, ratio_drift = Float64 => _NONNEG,
                weak_share = Float64 => _SHARE, shift_halvings = Int => _NONNEG,
                slope_noise_sds = Float64 => _POSITIVE,
                hard_sd = Float64 => _POSITIVE, held_hard_sd = Float64 => _POSITIVE,
                sensitivity_shift = Float64 => _POSITIVE, kink_bounds = Int => _COUNT,
                noise_band = Float64 => _FACTOR, noise_scales = Vector{Float64} => _POSITIVE,
                n_draws = Int => _COUNT, draws_run = Int => _NONNEG, draw_sweeps = Int => _COUNT,
                draw_accept_floor = Float64 => _SHARE, draw_width_factor = Float64 => _FACTOR,
                draw_min_runs = Int => _COUNT, draw_rounding = Float64 => _NONNEG,
                draw_correct_steps = Int => _COUNT, history_sd_floor = Float64 => _POSITIVE,
                history_period_tol = Float64 => (x -> 0 <= x < 0.5, "from 0 to under 0.5"),
                structural_sd = Float64 => _POSITIVE, structural_prior_sd = Float64 => _POSITIVE,
                forward_depreciation = Float64 => _UNIT, forward_prior_sd = Float64 => _POSITIVE,
                forward_segment_prior_sd = Float64 => _POSITIVE,
                worker_memory = Float64 => _POSITIVE, parent_memory = Float64 => _NONNEG,
                anchor_rounding = Float64 => _NONNEG, history_origin_tol = Float64 => _NONNEG,
                base_replaces = Int => _COUNT),
    klems = (energy_patterns = Vector{String}, energy_exclude = Vector{String},
             materials_patterns = Vector{String}, materials_exclude = Vector{String}),
    les_sector_elasticities = Dict{String,Float64},
)

"Read `path` against the schema; a missing, unknown or mistyped entry errors."
load_parameters(path::AbstractString = PARAMETERS_FILE) =
    _schema_read(PARAMETER_SCHEMA, JSON.parsefile(path), "parameters")

function _schema_read(s::NamedTuple, x, at)
    x isa AbstractDict || error("$at: expected an object, got $(typeof(x))")
    extra = setdiff(keys(x), string.(keys(s)))
    isempty(extra) || error("$at: unknown keys $(join(sort(collect(extra)), ", "))")
    for k in keys(s)
        haskey(x, string(k)) || error("$at: missing key $k")
    end
    return NamedTuple{keys(s)}(Tuple(_schema_read(s[k], x[string(k)], "$at.$k") for k in keys(s)))
end
_schema_read(::Type{Float64}, x::Union{Int64,Float64}, at) = Float64(x)
_schema_read(::Type{Int}, x::Int64, at) = x
function _schema_read(::Type{Vector{String}}, x::AbstractVector, at)
    # klems_masks lower-cases labels: an upper-case pattern never matches
    all(p -> p isa String && p == lowercase(p), x) ||
        error("$at: every pattern must be a lower-case string")
    return collect(String, x)
end
_schema_read(::Type{Vector{Int}}, x::AbstractVector, at) =
    Int[_schema_read(Int, v, "$at[$i]") for (i, v) in enumerate(x)]
_schema_read(::Type{Vector{Float64}}, x::AbstractVector, at) =
    Float64[_schema_read(Float64, v, "$at[$i]") for (i, v) in enumerate(x)]
function _schema_read((T, (ok, what))::Pair, x, at)
    v = _schema_read(T, x, at)
    all(ok, v) || error("$at = $(repr(v)): give $what$(v isa AbstractVector ? " each" : "")")
    return v
end
_schema_read(::Type{Dict{String,Float64}}, x::AbstractDict, at) =
    Dict{String,Float64}(k => _schema_read(Float64, x[k], "$at.$k")
                         for k in sort!(collect(keys(x))))
_schema_read(T, x, at) = error("$at: expected $T, got $(typeof(x))")

const PARAMETERS = load_parameters()

# Elasticities, broadcast over the option's index set.
const ESUB_LINEAR_DEFAULT = PARAMETERS.production.esub_linear
const ESUB_CES_DEFAULT = PARAMETERS.production.esub_ces
const SIGMA_E_DEFAULT = PARAMETERS.production.sigma_e
const SIGMA_M_DEFAULT = PARAMETERS.production.sigma_m
const SIGMA_KLE_DEFAULT = PARAMETERS.production.sigma_kle
const SIGMA_KLEM_DEFAULT = PARAMETERS.production.sigma_klem
const SIGMA_KL_DEFAULT = PARAMETERS.production.sigma_kl
const SIGMA_L_DEFAULT = PARAMETERS.production.sigma_l
const SIGMA_HM_DEFAULT = PARAMETERS.production.sigma_hm     # skill_nesting = :nested
const SIGMA_GEN_DEFAULT = PARAMETERS.production.sigma_gen   # generation_nest = :technology

const ESUB_X_DEFAULT = PARAMETERS.trade.esub_x
# Armington: across origins of a good
const ESUB_ARM_DEFAULT = PARAMETERS.trade.esub_arm
# 90 per cent band of the origin elasticity, commodity mean
const ESUB_ARM_LO = PARAMETERS.trade.esub_arm_lo
const ESUB_ARM_HI = PARAMETERS.trade.esub_arm_hi
# Armington: domestic against import composite
const ESUB_ARM_DM_DEFAULT = PARAMETERS.trade.esub_arm_dm
# CET: across destinations of a good
const ESUB_CET_DEFAULT = PARAMETERS.trade.esub_cet
# the rest of the world's own demand for foreign exchange, per unit of its purchases from the system
const FX_ENDOWMENT = PARAMETERS.trade.fx_endowment

const UR0_DEFAULT = PARAMETERS.labour.ur0
const WAGE_BETA_DEFAULT = PARAMETERS.labour.wage_beta
const PHILLIPS_ALPHA_DEFAULT = PARAMETERS.labour.phillips_alpha
# to the real consumption wage
const PART_ELASTICITY_DEFAULT = PARAMETERS.labour.part_elasticity
# CET: labour across a region's sectors
const ESUB_LAB_CET_DEFAULT = PARAMETERS.labour.esub_lab_cet

# a period is a year; rates are annual
const DEPRECIATION_DEFAULT = PARAMETERS.capital.depreciation
const CAPITAL_USER_COST_DEFAULT = PARAMETERS.capital.capital_user_cost
const INV_RETURN_ELAST_DEFAULT = PARAMETERS.capital.inv_return_elast
# CET: GTAP sluggish-factor range 0.5 to 1 (GTAP-RD 2019)
const ESUB_CAP_CET_DEFAULT = PARAMETERS.capital.esub_cap_cet

const ESUB_C_DEFAULT = PARAMETERS.household.esub_c
const FRISCH_DEFAULT = PARAMETERS.household.frisch
const C_OTHER_COEF_DEFAULT = PARAMETERS.household.c_other_coef
const BENEFITS_DEFAULT = PARAMETERS.household.benefits
const RHO1_DEFAULT = PARAMETERS.household.rho1
const CONSTRAINED_SHARE_DEFAULT = PARAMETERS.household.constrained_share  # Campbell and Mankiw
const CONSUMPTION_EXPECT_WEIGHT_DEFAULT = PARAMETERS.household.consumption_expect_weight
const CONS_FLOOR = PARAMETERS.household.cons_floor
const CONS_FLOOR_LABOUR = PARAMETERS.household.cons_floor_labour

# held deficit, share of spending, that anchors
const ANCHOR_DEFICIT_FLOOR = PARAMETERS.fiscal.anchor_deficit_floor
const DEBT_TARGET_SPEED_DEFAULT = PARAMETERS.fiscal.debt_target_speed
# Bohn (1998): primary-surplus response to debt, both to GDP
const DEBT_FEEDBACK_SPEED_DEFAULT = PARAMETERS.fiscal.debt_feedback_speed

# AR6 GWP-100 weights for :ghg; hfc/pfc already kg CO2-eq in EXIOBASE
const GWP_DEFAULT = PARAMETERS.carbon.gwp
const FUEL_COVERAGE_DEFAULT = PARAMETERS.carbon.fuel_coverage

const VA_IDENTITY_TOLERANCE = PARAMETERS.calibration.va_identity_tolerance
# sectors under this output (fixture units) drop: empty MRIO cells
const ACTIVE_OUTPUT_THRESHOLD = PARAMETERS.calibration.active_output_threshold
# max external-account leak over gross output, :mrio
const MRIO_EXTERNAL_TOLERANCE = PARAMETERS.calibration.mrio_external_tolerance
const ESSENTIAL_SCORE_THRESHOLD = PARAMETERS.calibration.essential_score_threshold
const ESSENTIAL_COEF_THRESHOLD = PARAMETERS.calibration.essential_coef_threshold
const RAS_MAX_ITER = PARAMETERS.calibration.ras_max_iter
const RAS_TOL = PARAMETERS.calibration.ras_tol
const FACTOR_MARKET_FLOOR = PARAMETERS.calibration.factor_market_floor

const N_PERIODS_DEFAULT = PARAMETERS.run.n_periods
const SOLVE_ITERATION_LIMIT = PARAMETERS.run.solve_iteration_limit
const CURRENT_RTOL_DEFAULT = PARAMETERS.run.current_rtol
const ETS_MAX_ITER = PARAMETERS.run.ets_max_iter
const ETS_RTOL = PARAMETERS.run.ets_rtol
const ETS_WARN_RTOL = PARAMETERS.run.ets_warn_rtol
"ets_rtol for a fit: 20 to 100 times the secant's noise floor of some 1e-14."
const ETS_RTOL_FIT = PARAMETERS.run.ets_rtol_fit
"current_rtol for a fit: fixed points' slope error under 1e-7, floor some 1e-14."
const CURRENT_RTOL_FIT = PARAMETERS.run.current_rtol_fit
const FISCAL_MAX_ITER = PARAMETERS.run.fiscal_max_iter
const BUDGET_MAX_ITER = PARAMETERS.run.budget_max_iter
# readings took 3 steps at most, slopes 0.1-100 times off
const NFA_READ_MAX_STEPS = PARAMETERS.run.nfa_read_max_steps
# residual floors measured 0.47 to 3.1 eps of the largest value
const UNITS_MARGIN = PARAMETERS.run.units_margin
const SCALED_VALUE_MIN = PARAMETERS.run.scaled_value_min
# the splits of a failed period's step from the last solved one, tried in turn
const CONTINUATION_STEPS = Tuple(PARAMETERS.run.continuation_steps)
# the halvings of the finest split where none of its steps solves
const CONTINUATION_HALVINGS = PARAMETERS.run.continuation_halvings

# the baseline fit
const FIT_MAX_ITER_DEFAULT = PARAMETERS.baseline.fit_max_iter
const FIT_TOL_DEFAULT = PARAMETERS.baseline.fit_tol
const FIT_STEP_DEFAULT = PARAMETERS.baseline.fit_step
const FIT_NOISE_TOL_DEFAULT = PARAMETERS.baseline.fit_noise_tol
const FIT_LAMBDA0 = PARAMETERS.baseline.fit_lambda0
const FIT_LAMBDA_MAX = PARAMETERS.baseline.fit_lambda_max
# the gain a tighter polish_tol must bring to be advised
const FIT_POLISH_GAIN = PARAMETERS.baseline.fit_polish_gain
# h v at this many solver tolerances: a forward slope off by up to 1/margin; the noise check rules
const RESOLUTION_MARGIN = PARAMETERS.baseline.resolution_margin
const STEP_HALVINGS = PARAMETERS.baseline.step_halvings
const STEP_GROWTH = PARAMETERS.baseline.step_growth
const ZERO_ROUNDING = PARAMETERS.baseline.zero_rounding
const SENSITIVITY_FACTOR_DEFAULT = PARAMETERS.baseline.sensitivity_factor
const RATIO_DRIFT_DEFAULT = PARAMETERS.baseline.ratio_drift
const WEAK_SHARE = PARAMETERS.baseline.weak_share
const SHIFT_HALVINGS = PARAMETERS.baseline.shift_halvings
# few samples err safe: a small bound refuses a certificate; pieces come only where flags differ
const SLOPE_NOISE_SDS = PARAMETERS.baseline.slope_noise_sds
const HARD_SD_DEFAULT = PARAMETERS.baseline.hard_sd
const SENSITIVITY_SHIFT_DEFAULT = PARAMETERS.baseline.sensitivity_shift
const N_DRAWS_DEFAULT = PARAMETERS.baseline.n_draws
const DRAWS_RUN_DEFAULT = PARAMETERS.baseline.draws_run
const DRAW_SWEEPS_DEFAULT = PARAMETERS.baseline.draw_sweeps

# Label patterns, unprefixed, lower case; an exclusion beats a match.
const ENERGY_PATTERNS = PARAMETERS.klems.energy_patterns
const ENERGY_EXCLUDE = PARAMETERS.klems.energy_exclude
const MATERIALS_PATTERNS = PARAMETERS.klems.materials_patterns
const MATERIALS_EXCLUDE = PARAMETERS.klems.materials_exclude
const LES_SECTOR_ELASTICITIES = PARAMETERS.les_sector_elasticities

# Indexed elasticities; order fixes reset and Monte Carlo order.
const ELASTICITY_FIELDS = (
    (:ESUB_CES, :esub_ces, :sector), (:ESUB_LINEAR, :esub_linear, :sector),
    (:SIGMA_E, :sigma_e, :sector), (:SIGMA_M, :sigma_m, :sector),
    (:SIGMA_KLE, :sigma_kle, :sector), (:SIGMA_KLEM, :sigma_klem, :sector),
    (:SIGMA_KL, :sigma_kl, :sector),
    (:SIGMA_L, :sigma_l, :sector), (:SIGMA_HM, :sigma_hm, :sector),
    (:SIGMA_GEN, :sigma_gen, :sector), (:ESUB_ARM, :esub_arm, :good_region),
    (:ESUB_ARM_DM, :esub_arm_dm, :good_region), (:ESUB_CET, :esub_cet, :good_region),
    (:ESUB_C, :esub_c, :region), (:ESUB_XR, :esub_xr, :region),
    (:ESUB_XW, :esub_x, :region),
    (:ESUB_CAP_CET, :esub_cap_cet, :region),
    (:ESUB_IMP, :esub_imp, :import),
)

"Broadcast a scalar to `n` sectors, or check and copy a vector."
function expand_param(x::AbstractVector, n::Int)
    length(x) == n || refuse("per-sector parameter needs length $n, got $(length(x))")
    return collect(Float64, x)
end
expand_param(x::Real, n::Int) = fill(Float64(x), n)

"Broadcast a labour parameter to the skills, or check and copy a vector."
skill_param(x::Real, K::Int) = fill(Float64(x), K)
function skill_param(x::AbstractVector, K::Int)
    length(x) == K || refuse("per-skill labour parameter needs length $K, got $(length(x))")
    return collect(Float64, x)
end

"Broadcast an Armington spec onto (base good, buyer region)."
expand_arm(x::Real, goods::Vector{String}, base_of, R::Int) =
    fill(Float64(x), length(goods), R)
function expand_arm(x::AbstractMatrix, goods::Vector{String}, base_of, R::Int)
    size(x) == (length(goods), R) ||
        refuse("per-(good, region) esub_arm needs size $((length(goods), R)), got $(size(x))")
    return collect(Float64, x)
end
function expand_arm(x::AbstractVector, goods::Vector{String}, base_of, R::Int)
    v = expand_param(x, length(base_of))
    out = zeros(length(goods), R)
    for g in eachindex(goods)
        gv = [v[i] for i in eachindex(base_of) if base_of[i] == g]
        allequal(gv) || refuse("esub_arm is keyed on (base good, buyer region), but the \
            per-sector values for base good $(goods[g]) disagree across its origins \
            ($(join(unique(gv), ", "))); pass a $((length(goods), R)) matrix to set the \
            elasticity per buyer region")
        out[g, :] .= gv[1]
    end
    return out
end
