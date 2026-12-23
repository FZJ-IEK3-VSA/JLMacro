@isdefined(cs_msg) || include(joinpath(@__DIR__, "baseline_fit_cases_setup.jl"))

# example_big on :mrio with per-cell productivity, three periods
const CS_DB = load_data(datadir("example_big"))
const CS_MB = build(CS_DB, ModelOptions(trade = :mrio, cell_productivity = true,
                                        baseline_scale = true))
const CS_YB = dynoff(n_periods = 3)
const CS_COAL = "RegionC:Coal and crude oil"
const CS_GC = readout(:regional, :gdp; region = "RegionC")
const CS_TC = [Target(readout = CS_GC, periods = 2:3, values = 1.0)]
const CS_IK = [Instrument(driver = :phik, sector = CS_COAL, prior_sd = 10.0)]
# RegionC's own fourth tier in its coal sector: 1.0e-3, the smallest such cell above 1e-3
const CS_IP = [Instrument(driver = :phic, input = "RegionC:g3", sector = CS_COAL, prior_sd = 10.0)]
# a polish that fails on example_big in every run measured, from 1e-8 to 1e-12
const CS_POL = 1e-9
const CS_FLOOR = "polish_tol = 1.0e-9 is under the rounding floor of 8.89e-8 that the largest \
    value the run reaches, 1.0e8, leaves in the solve's residuals, " *
    "so its polishes there fail; raise polish_tol, or load the table with scale = 100.0"
