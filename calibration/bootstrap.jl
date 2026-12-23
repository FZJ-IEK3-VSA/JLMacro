# Loads the calibration's module after the model's and brings its names into this module.

isdefined(@__MODULE__, :SRC_FILES) || include(joinpath(dirname(@__DIR__), "src", "bootstrap.jl"))

Base.identify_package("JLMacroCalibration") === nothing && push!(LOAD_PATH, @__DIR__)
import JLMacroCalibration

# imported, not used: a method defined here on a bare name extends the calibration's function
for n in names(JLMacroCalibration; all = true)
    (startswith(string(n), '#') || n in (:JLMacroCalibration, :eval, :include, :__init__)) &&
        continue
    Core.eval(@__MODULE__,
              Expr(:import, Expr(:(:), Expr(:., :JLMacroCalibration), Expr(:., n))))
end
