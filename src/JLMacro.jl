# The model as a package module, its compiled code cached; src/bootstrap.jl loads it.
module JLMacro

using MPSGE, PATHSolver, JuMP, DataFrames
import PrecompileTools

Base.Experimental.@optlevel 0

const SRC_FILES = ("config.jl", "data.jl", "ets_segments.jl", "ets_allocation.jl", "options.jl",
                   "accounts.jl", "model.jl", "resource.jl", "emissions.jl", "build_spec.jl",
                   "build_declare.jl",
                   "build_terms.jl", "build_activities.jl", "build_agents.jl", "household.jl",
                   "report.jl",
                   "dynamics.jl", "dyn_setup.jl", "dyn_solve.jl", "dyn_record.jl", "scenarios.jl",
                   "montecarlo.jl", "baseline.jl", "baseline_frame.jl", "keywords.jl",
                   "option_help.jl")

for f in SRC_FILES
    include(f)
end

# tables read into constants at load: an edit to either compiles the package again
include_dependency(PARAMETERS_FILE)
include_dependency(OPTIONS_FILE)

__init__() = set_path_license()

PrecompileTools.@compile_workload begin
    set_path_license()
    Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(devnull)) do
        small = joinpath(dirname(@__DIR__), "data", "example_small")
        d, dl = load_data(small), load_data(small; les = true)
        go(d, o, dy) = (mm = build_model(d, o); set_silent(mm.m); run_dynamics(mm, dy))
        go(d, ModelOptions(), DynOptions(n_periods = 3, report_detail = :extended))
        go(d, ModelOptions(trade = :mrio, public_agents = :regional, participation = :elastic),
           DynOptions(n_periods = 3, anchor = :off, migration = :flow, mig_wage_elast = 0.05))
        go(dl, ModelOptions(trade = :mrio, les = true, public_agents = :regional,
                            armington = :region, armington_nesting = :two_level,
                            export_transform = :cet),
           DynOptions(n_periods = 2, anchor = :off))
        go(d, ModelOptions(trade = :mrio, public_agents = :regional,
                            capital_market = :sectoral, household = :rule),
           DynOptions(n_periods = 2, anchor = :off, capital_accum = true,
                      investment_allocation = :returns, indexation = :current))
        go(d, ModelOptions(skills = true, baseline_scale = true, demand_shifters = true),
           DynOptions(n_periods = 2, anchor = :off))
    end
end

end
