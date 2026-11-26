# Source load order. Every driver and the test suite includes this.

using MPSGE, PATHSolver, JuMP, DataFrames

Base.Experimental.@optlevel 0

const SRC_FILES = ("config.jl", "data.jl", "options.jl", "accounts.jl", "model.jl",
                   "build_spec.jl", "build_declare.jl", "build_terms.jl", "build_activities.jl",
                   "build_agents.jl", "household.jl", "report.jl", "dynamics.jl",
                   "dyn_setup.jl", "dyn_solve.jl", "dyn_record.jl", "scenarios.jl",
                   "montecarlo.jl")

for f in SRC_FILES
    include(joinpath(@__DIR__, f))
end

set_path_license()
