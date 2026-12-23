# A calibration test file run by itself: the model's test setup, then the calibration sources.
@isdefined(datadir) || include(joinpath(dirname(dirname(@__DIR__)), "test", "setup.jl"))
@isdefined(fit_baseline) || include(joinpath(ROOT, "calibration", "bootstrap.jl"))
