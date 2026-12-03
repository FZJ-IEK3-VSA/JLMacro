# Label sets, solver starts and bounds, licence; parameters are read from data/parameters.json.

using PATHSolver
import JSON

# PATH courtesy licence (any problem size, expires 2035-12-31); PATH_LICENSE_STRING overrides.
const PATH_LICENSE = "XXXXX"
set_path_license() = haskey(ENV, "PATH_LICENSE_STRING") ||
    PATHSolver.c_api_License_SetString(PATH_LICENSE)

const SKILLS = ["low", "med", "high"]   # the fixture's tiers; the model runs on MacroData.skills
# hh_gross_os is household B2A3G, mixed income (B3G) included
const ACCOUNT_ITEMS = (:hh_gross_os, :hh_mixed_income, :hh_dist_received, :tot_gross_os,
                       :corp_gross_os, :corp_income_tax, :corp_dist_paid,
                       :corp_dist_received, :corp_gross_saving, :corp_cfc, :tot_cfc,
                       :hhnp_net_saving, :hhnp_cons, :hhnp_disp_income, :tot_comp)
const TAX_SHED_AUTO = :accounts        # tax_shed = :auto where the accounts allow
const UR_FLOOR = 1e-4                     # solver floor on UR, URS and ur0
const FLOOR_BIND_ATOL = 1e-9              # how near its floor a rate counts as at it
const FLOOR_RESTORE_RTOL = 1e-9           # how far the re-solve at the floors may move the solution
const ETSP_START = 0.02                # permit-price start, off its zero bound
const KTAX_START = 0.01                # capital-instrument start, off a zero benchmark rate
const PATH_DEFAULT_TOLERANCE = 1e-6    # PATH's default
const CAPITAL_WEDGE_FLOOR = -0.5       # half the net rental, a capital-income tax rate of -1
const CONTINUATION_STEPS = (4, 16)
const REFUSED_STATUS = "REFUSED"       # the status of a period whose solution a guard refuses
const DRIFT_WARN_SHARE = 0.1           # a gap under this share of the run's largest is spillover
const DRIFT_WARN_FLOOR = 1e-6          # a sector wage gap below this is solver noise
const DRIFT_GROWTH_RTOL = 1e-9         # relative slack in the unslowed-growth test
const DRIFT_STEP_RTOL = 1e-12          # a path step under this share of its value is rounding
const DRIFT_GAIN_READINGS = 4          # consecutive readings of the drift's gain judged together
const DRIFT_GAIN_TOL = 0.05            # how far above one their geometric mean must be
const DRIFT_GAIN_SHARE = 0.25          # a gap under this share of its region's largest is spillover
const EXTERNAL_RESIDUAL = "external"
const FX_ENDOWMENT = 10

const PARAMETERS_FILE = joinpath(dirname(@__DIR__), "data", "parameters.json")

# Parameter file schema; a parameter key is its constant's name in lower case, less _DEFAULT.
const PARAMETER_SCHEMA = (
    production = (esub_linear = Float64, esub_ces = Float64, sigma_e = Float64,
                  sigma_m = Float64, sigma_kle = Float64, sigma_klem = Float64,
                  sigma_kl = Float64, sigma_l = Float64, sigma_hm = Float64,
                  sigma_gen = Float64),
    trade = (esub_x = Float64, esub_arm = Float64, esub_arm_lo = Float64, esub_arm_hi = Float64,
             esub_arm_dm = Float64, esub_cet = Float64),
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
                   essential_coef_threshold = Float64, ras_max_iter = Int, ras_tol = Float64),
    run = (n_periods = Int, solve_iteration_limit = Int, current_rtol = Float64,
           ets_max_iter = Int, ets_rtol = Float64, ets_warn_rtol = Float64,
           fiscal_max_iter = Int, budget_max_iter = Int),
    klems = (energy_patterns = Vector{String}, energy_exclude = Vector{String},
             materials_patterns = Vector{String}, materials_exclude = Vector{String}),
    les_sector_elasticities = Dict{String,Float64},
)

"Read `path` against PARAMETER_SCHEMA; a missing, unknown or mistyped entry is an error."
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
    # klems_masks lower-cases the labels only, so an upper-case pattern never matches
    all(p -> p isa String && p == lowercase(p), x) ||
        error("$at: every pattern must be a lower-case string")
    return collect(String, x)
end
_schema_read(::Type{Dict{String,Float64}}, x::AbstractDict, at) =
    Dict{String,Float64}(k => _schema_read(Float64, v, "$at.$k") for (k, v) in x)
_schema_read(T, x, at) = error("$at: expected $T, got $(typeof(x))")

const PARAMETERS = load_parameters()

# Elasticity defaults, broadcast to every element of the index set the option indexes on.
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
# Armington: substitution across origins of a good
const ESUB_ARM_DEFAULT = PARAMETERS.trade.esub_arm
# 90 per cent band of the origin elasticity, mean over commodities
const ESUB_ARM_LO = PARAMETERS.trade.esub_arm_lo
const ESUB_ARM_HI = PARAMETERS.trade.esub_arm_hi
# Armington: domestic against the import composite
const ESUB_ARM_DM_DEFAULT = PARAMETERS.trade.esub_arm_dm
# CET: transformation across destinations of a good
const ESUB_CET_DEFAULT = PARAMETERS.trade.esub_cet

const UR0_DEFAULT = PARAMETERS.labour.ur0
const WAGE_BETA_DEFAULT = PARAMETERS.labour.wage_beta
const PHILLIPS_ALPHA_DEFAULT = PARAMETERS.labour.phillips_alpha
# participation elasticity to the real consumption wage
const PART_ELASTICITY_DEFAULT = PARAMETERS.labour.part_elasticity
# CET: labour transformation across a region's sectors
const ESUB_LAB_CET_DEFAULT = PARAMETERS.labour.esub_lab_cet

# a period is a year, so every rate is annual
const DEPRECIATION_DEFAULT = PARAMETERS.capital.depreciation
const CAPITAL_USER_COST_DEFAULT = PARAMETERS.capital.capital_user_cost
const INV_RETURN_ELAST_DEFAULT = PARAMETERS.capital.inv_return_elast
# CET: the GTAP sluggish-factor range 0.5 to 1, per GTAP-RD 2019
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

# held deficit, as a share of spending, that anchors
const ANCHOR_DEFICIT_FLOOR = PARAMETERS.fiscal.anchor_deficit_floor
const DEBT_TARGET_SPEED_DEFAULT = PARAMETERS.fiscal.debt_target_speed
# Bohn (1998): primary-surplus response to debt, both over GDP
const DEBT_FEEDBACK_SPEED_DEFAULT = PARAMETERS.fiscal.debt_feedback_speed

# AR6 GWP-100 weights of the :ghg basket; hfc/pfc are already kg CO2-eq in EXIOBASE
const GWP_DEFAULT = PARAMETERS.carbon.gwp
const FUEL_COVERAGE_DEFAULT = PARAMETERS.carbon.fuel_coverage

const VA_IDENTITY_TOLERANCE = PARAMETERS.calibration.va_identity_tolerance
# sectors below this gross output, in fixture units, are dropped (empty MRIO cells)
const ACTIVE_OUTPUT_THRESHOLD = PARAMETERS.calibration.active_output_threshold
# max external-account leak (share of gross output) tolerated under :mrio
const MRIO_EXTERNAL_TOLERANCE = PARAMETERS.calibration.mrio_external_tolerance
const ESSENTIAL_SCORE_THRESHOLD = PARAMETERS.calibration.essential_score_threshold
const ESSENTIAL_COEF_THRESHOLD = PARAMETERS.calibration.essential_coef_threshold
const RAS_MAX_ITER = PARAMETERS.calibration.ras_max_iter
const RAS_TOL = PARAMETERS.calibration.ras_tol

const N_PERIODS_DEFAULT = PARAMETERS.run.n_periods
const SOLVE_ITERATION_LIMIT = PARAMETERS.run.solve_iteration_limit
const CURRENT_RTOL_DEFAULT = PARAMETERS.run.current_rtol
const ETS_MAX_ITER = PARAMETERS.run.ets_max_iter
const ETS_RTOL = PARAMETERS.run.ets_rtol
const ETS_WARN_RTOL = PARAMETERS.run.ets_warn_rtol
const FISCAL_MAX_ITER = PARAMETERS.run.fiscal_max_iter
const BUDGET_MAX_ITER = PARAMETERS.run.budget_max_iter

# KLEMS label patterns (region prefixes stripped, lower case); an exclusion overrides a match.
const ENERGY_PATTERNS = PARAMETERS.klems.energy_patterns
const ENERGY_EXCLUDE = PARAMETERS.klems.energy_exclude
const MATERIALS_PATTERNS = PARAMETERS.klems.materials_patterns
const MATERIALS_EXCLUDE = PARAMETERS.klems.materials_exclude
const LES_SECTOR_ELASTICITIES = PARAMETERS.les_sector_elasticities

# Indexed elasticity parameters; order fixes the reset and Monte Carlo iteration.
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

"Broadcast a scalar to `n` sectors, or validate and copy a per-sector vector."
function expand_param(x::AbstractVector, n::Int)
    length(x) == n || refuse("per-sector parameter needs length $n, got $(length(x))")
    return collect(Float64, x)
end
expand_param(x::Real, n::Int) = fill(Float64(x), n)

"Broadcast a labour-closure parameter to the skills, or validate and copy a per-skill vector."
skill_param(x::Real, K::Int) = fill(Float64(x), K)
function skill_param(x::AbstractVector, K::Int)
    length(x) == K || refuse("per-skill labour parameter needs length $K, got $(length(x))")
    return collect(Float64, x)
end

"Broadcast an Armington spec onto the (base good, buyer region) key."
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
