# The calibration's structs and functions in option_help, described in calibration/options.json.

const CALIBRATION_OPTIONS_FILE = joinpath(dirname(@__DIR__), "options.json")

const _CALIBRATION_FILE_TYPES = (ScenarioBaseline,)
const _CALIBRATION_DOC_TYPES = (Instrument, Target, Watch, BaselineSpec, HistoryVector)
const _CALIBRATION_FUNCTIONS = (
    fit_baseline => (FIT_BASELINE_DEFAULTS, (;)), hindcast => (HINDCAST_DEFAULTS, (;)),
    prior_from_fit => (PRIOR_FROM_FIT_DEFAULTS, PRIOR_FROM_FIT_VALUES),
    targets_from_data => (TARGETS_FROM_DATA_DEFAULTS, TARGETS_FROM_DATA_VALUES),
    apply_baseline => (APPLY_BASELINE_DEFAULTS, (;)),
    refit_baseline => (REFIT_BASELINE_DEFAULTS, REFIT_BASELINE_VALUES),
    structural => (STRUCTURAL_DEFAULTS, STRUCTURAL_VALUES),
    forward_calibration => (FORWARD_CALIBRATION_DEFAULTS, FORWARD_CALIBRATION_VALUES),
    forward_options => (FORWARD_OPTIONS_DEFAULTS, FORWARD_OPTIONS_VALUES),
    forward_dyn => (FORWARD_DYN_DEFAULTS, FORWARD_DYN_VALUES),
    forward_departures => (FORWARD_DEPARTURES_DEFAULTS, FORWARD_DEPARTURES_VALUES),
    generation_mix => (GENERATION_MIX_DEFAULTS, GENERATION_MIX_VALUES),
    mc_drift => (MC_DRIFT_DEFAULTS, (;)),
)

const _CALIBRATION_VALUE_TABLES = Dict{Symbol,Any}(
    :ScenarioBaseline => (scenario = () -> BASELINE_VALUES.scenario_baseline,
                          draw = () -> BASELINE_VALUES.draw_baseline,
                          refit_uncertainty = () -> BASELINE_VALUES.refit_uncertainty),
    :Instrument => (driver = () -> keys(BASELINE_DRIVERS), across = () -> BASELINE_VALUES.across,
                    profile = () -> BASELINE_VALUES.profile, inert = () -> BASELINE_VALUES.inert,
                    prior_weights = () -> BASELINE_VALUES.weights,
                    weights = () -> BASELINE_VALUES.weights),
    :Target => (sd_kind = () -> BASELINE_VALUES.sd_kind,),
    :BaselineSpec => Dict{Symbol,Any}(f => (() -> BASELINE_VALUES[f])
                                      for f in keys(BASELINE_VALUES)))

const _CALIBRATION_SAMPLES = Dict{Symbol,Function}(
    :BaselineSpec => ro -> (BaselineSpec(instruments = Instrument[], targets = Target[]),
                            (:instruments, :targets)),
    :Instrument => ro -> (Instrument(driver = :phil), (:driver,)),
    :Target => ro -> (Target(readout = ro(), periods = 2:2, values = 0.0),
                      (:readout, :periods, :values)),
    :Watch => ro -> (Watch(ro()), (:readout,)))

"Enter the calibration's structs and functions in the option reference."
function _calibration_register!()
    append!(OPTION_FILE_TYPES, _CALIBRATION_FILE_TYPES)
    append!(OPTION_DOC_TYPES, _CALIBRATION_DOC_TYPES)
    append!(OPTION_FUNCTIONS, _CALIBRATION_FUNCTIONS)
    merge!(OPTION_DESCRIPTIONS, load_option_descriptions(CALIBRATION_OPTIONS_FILE;
        types = (_CALIBRATION_FILE_TYPES..., _CALIBRATION_DOC_TYPES...),
        functions = first.(_CALIBRATION_FUNCTIONS)))
    merge!(_HELP_VALUE_TABLES, _CALIBRATION_VALUE_TABLES)
    merge!(_HELP_SAMPLES, _CALIBRATION_SAMPLES)
    return
end
