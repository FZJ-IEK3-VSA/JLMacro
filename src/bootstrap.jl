# Loads the model's module and brings every name it defines into the module including this.

using MPSGE, PATHSolver, JuMP, DataFrames, Arrow, CSV, LinearAlgebra, Random, Statistics,
      Distributed
import JSON, Serialization

Base.Experimental.@optlevel 0

Base.identify_package("JLMacro") === nothing && push!(LOAD_PATH, dirname(@__DIR__))
import JLMacro

# imported, not used: a method defined here on a bare name extends the package's function
for n in names(JLMacro; all = true)
    (startswith(string(n), '#') || n in (:JLMacro, :eval, :include, :__init__)) && continue
    Core.eval(@__MODULE__, Expr(:import, Expr(:(:), Expr(:., :JLMacro), Expr(:., n))))
end
