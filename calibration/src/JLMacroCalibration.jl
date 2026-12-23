# The calibration as a module, compiled once and cached; calibration/bootstrap.jl loads it.

module JLMacroCalibration

import PrecompileTools

include(joinpath(dirname(dirname(@__DIR__)), "src", "bootstrap.jl"))

const CALIBRATION_FILES = ("baseline_spec.jl", "baseline_lsq.jl", "baseline_fit.jl",
                           "baseline_polish.jl", "baseline_diag.jl", "baseline_sequential.jl",
                           "baseline_draws.jl", "baseline_scenarios.jl", "baseline_mc.jl",
                           "baseline_distributed.jl", "baseline_presets.jl",
                           "baseline_history.jl", "baseline_keywords.jl",
                           "baseline_option_help.jl")

for f in CALIBRATION_FILES
    include(joinpath(@__DIR__, f))
end

const CALIBRATION_BOOTSTRAP = joinpath(dirname(@__DIR__), "bootstrap.jl")

function __init__()
    _calibration_register!()
    # a worker the model starts loads the calibration too; its own list the parent keeps
    myid() == 1 && push!(WORKER_EXTRA_FILES, CALIBRATION_BOOTSTRAP)
    return
end

PrecompileTools.@compile_workload begin
    Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(devnull)) do
        d = load_data(joinpath(dirname(dirname(@__DIR__)), "data", "example_small"))
        a, b = d.regions[1], d.regions[2]
        mm = build_model(d, ModelOptions(skills = true, baseline_scale = true))
        set_silent(mm.m)
        dy = DynOptions(n_periods = 3, anchor = :off)
        ins = [Instrument(driver = :phil, region = a, across = :common, prior_sd = 10.0),
               Instrument(driver = :lref, region = b, prior_sd = 10.0)]
        ros = [readout(:regional, :gdp; region = r) for r in (a, b)]
        free = [Instrument(driver = :phil, region = a, across = :common, profile = :free,
                           prior_sd = 10.0),
                Instrument(driver = :lref, region = b, profile = :free, prior_sd = 10.0)]
        sp(v; instruments = ins, kw...) = BaselineSpec(; instruments, uncertainty = :none, kw...,
                                    targets = [Target(readout = ro, periods = 2:3, values = x)
                                               for (ro, x) in zip(ros, v)])
        ds = baseline_design(sp((1.0, 1.0)), mm, dy)
        y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dy, [0.01, -0.005])),
                          mm, dy)
        v = (y[1:2], y[3:4])
        f = fit_baseline(sp(v), mm, dy)
        fit_baseline(sp(v; uncertainty = :sensitivity), mm, dy)
        fit_baseline(sp(v; instruments = free, engine = :sequential), mm, dy)
        run_dynamics(deepcopy(mm), apply_baseline(f, mm, dy))
        sprint(show, f)
    end
end

end
