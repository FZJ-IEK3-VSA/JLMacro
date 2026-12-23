@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# a build of example_small, its product readouts, and exact targets read off a run
const DV_D = load_data(datadir("example_small"))
const DV_A, DV_B = DV_D.regions[1], DV_D.regions[2]
const DV_MM = build(DV_D, ModelOptions(skills = true, baseline_scale = true))
const DV_DYN = dynoff(n_periods = 4)
const DV_GA = readout(:regional, :gdp; region = DV_A)
const DV_GB = readout(:regional, :gdp; region = DV_B)
const DV_I1 = [Instrument(driver = :phil, region = DV_A, across = :common, prior_sd = 10.0),
               Instrument(driver = :lref, region = DV_B, profile = :piecewise, breaks = [3],
                          prior_sd = 10.0)]

"Exact targets on readouts `ros` over periods 2:T, valued as a run at p reads them."
function dv_targets(ins, ros, p; mm = DV_MM, dyn = DV_DYN, measured = nothing, kw...)
    T = dyn.n_periods
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in ros]
    ds = baseline_design(BaselineSpec(; instruments = ins, targets = tg, uncertainty = :none,
                                      kw...), mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured), mm, dyn)
    return [Target(readout = ro, periods = 2:T, values = y[(T - 1) * (i - 1) .+ (1:(T - 1))])
            for (i, ro) in enumerate(ros)]
end

const DV_T1 = dv_targets(DV_I1, [DV_GA, DV_GB], [0.012, -0.007, 0.004])
