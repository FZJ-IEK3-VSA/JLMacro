# Keyword defaults and admissible symbols of the functions a user configures by keyword.

const DEFLATOR_KEYS = Tuple(sort!(collect(keys(READOUT_DEFLATORS))))

"Defaults of run_scenarios and run_montecarlo; license reads the environment."
const RUN_SCENARIOS_DEFAULTS = (nworkers = 1, seed = 0, refit_on = :workers, scenarios_on = :fit)
const RUN_SCENARIOS_VALUES = (refit_on = (:workers, :parent), scenarios_on = (:fit, :workers))

"The frames, the ev rule and the stalled draws' rule of the Monte Carlo readers."
const MC_VALUES = (frame = (:agg, :regional, :skill), ev_mismatch = (:refuse, :drop),
                   truncated = (:prefix, :dropped))
const MC_BANDS_DEFAULTS = (frame = :agg, probs = (0.05, 0.5, 0.95), vars = nothing,
    deviations = nothing, against = nothing, min_coverage = 0.0, ev_mismatch = :refuse,
    truncated = :prefix)
const MC_EFFECT_DEFAULTS = (frame = :agg, probs = (0.05, 0.5, 0.95), vars = nothing,
    deviations = nothing, min_coverage = 0.0, ev_mismatch = :refuse, truncated = :prefix)
const MC_SECTORAL_DEFAULTS = (truncated = :prefix,)
const ELASTICITY_BANDS_DEFAULTS = (correlation = :common,)
const ELASTICITY_BANDS_VALUES = (correlation = (:common, :independent),)

"Defaults of compare_to_baseline; deviations follow the frame."
const COMPARE_TO_BASELINE_DEFAULTS = (frame = :agg, ev_mismatch = :refuse)
"The files the writers take."
const WRITE_VALUES = (format = (:arrow, :csv), frames = (:agg, :regional, :sectoral, :skill,
                      :status), frame = (:agg, :regional, :skill))
const RUN_GROUP_VALUES = (format = WRITE_VALUES.format, frames = WRITE_VALUES.frames,
                          layout = (:scenario, :combined), ev_mismatch = MC_VALUES.ev_mismatch)
const RUN_GROUP_DEFAULTS = (resultsdir = nothing, report = nothing, reference = nothing,
    format = :arrow, frames = (:agg, :regional), layout = :scenario, baseline = nothing,
    ev_mismatch = :refuse)
const WRITE_RESULTS_DEFAULTS = (format = :arrow, frames = (:agg, :regional))
const WRITE_MC_DEFAULTS = (format = :arrow, frame = :agg)

const RETAX_DEFAULTS = (ty_factor = 1.0, tc_factor = 1.0, tc_form = :scale, profit = :level,
                        tk_factor = 1.0, tax_floor = :held)
const RETAX_VALUES = (tc_form = OPTION_VALUES.fiscal_tax_form, profit = OPTION_VALUES.profit,
                      tax_floor = OPTION_VALUES.tax_floor)

"The growth frame's sources of scale_external and kref, which check_growth reads too."
const GROWTH_FRAME_VALUES = (external = (:regions, :user), capital = (:linked, :user))
const GROWTH_FRAME_DEFAULTS = (external = :regions, capital = :linked, keep_kref = String[])
const CHECK_GROWTH_DEFAULTS = (n = 1.01, a = 1.01, external = :regions, capital = :linked,
                               tol = 1e-7, stock_tol = 1e-9, ratios = true)
const RUN_DYNAMICS_DEFAULTS = (measured = nothing, bounds = false)

"Defaults of the readouts' keywords; each takes label = nothing, the label it builds."
const READOUT_DEFAULTS = (region = nothing, sector = nothing, skill = nothing, label = nothing,
                          base = 1, deflator = :none, prices = :base, valuation = nothing,
                          basis = :origins)
const READOUT_VALUES = (deflator = DEFLATOR_KEYS,
                        prices = (:base, :current), valuation = (:basic, :purchasers),
                        basis = (:origins, :les_goods))
