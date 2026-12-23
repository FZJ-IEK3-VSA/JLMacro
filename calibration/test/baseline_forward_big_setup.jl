@isdefined(FW_D) || include(joinpath(@__DIR__, "baseline_forward_setup.jl"))

# forward_calibration on the large table: product growth in every region, the sequential engine
const FB_D = load_data(datadir("example_big"))
const FB_MM = build(FB_D, ModelOptions(; forward_options()...))
const FB_R = FB_D.regions
const FB_T = 4
const FB_GDP = [r => 0.01 + 0.005 * k for (k, r) in enumerate(FB_R)]
const FB_DYN = forward_dyn(FB_MM, dynoff(n_periods = FB_T); gdp = FB_GDP)
const FB_CAP = [0.99, 0.97, 0.95]
# the preset's defaults under a cap: permits on each fuel input, its notices allowed
const FB_FUEL = (r"^carbon_levy = :fuel with production = \w+ prices the fuel of an essential leg",
                 r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs",
                 r"^fuel_account = :apportioned prices [\d.]+ of benchmark emissions on the fuel legs")

"Print testset `name`'s wall time since `t`, as it ends, so a long run shows each one."
fb_time(name, t) = (println(name, ": ", round(Int, time() - t), " s"); flush(stdout))

"The preset's fit `name` under permit cap `cap` on its defaults `o`, forward_dyn keywords `kw`."
function fb_cap_fit(name, o; cap = FB_CAP, kw...)
    m = test_warns(() -> build(FB_D, ModelOptions(; o...)); allow = FB_FUEL)
    @test (m.opts.carbon_levy, m.opts.permit_revenue) == (:fuel, :cap_share)
    dy = forward_dyn(m, dynoff(n_periods = FB_T); gdp = FB_GDP, ets_cap = cap, kw...)
    @test isempty(forward_departures(m, dy; gdp = FB_GDP))
    f = fw_fit(name, forward_calibration(m, dy; gdp = FB_GDP, uncertainty = :none), m, dy)
    fw_accept(f)
    return m, f
end
