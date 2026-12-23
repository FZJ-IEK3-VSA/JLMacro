@isdefined(FB_D) || include(joinpath(@__DIR__, "baseline_forward_big_setup.jl"))

# the preset on example_big with its small sectors fitted, noise read over the targets alone
const FB_COAL = "parameter \"productivity RegionC, RegionC:Coal and crude oil, periods 2-2\": "
const FB_NOISY = FB_COAL * "its column's noise over its slope is [\\d.]+ at steps [\\d.]+, \
    above noise_tol = 0\\.001 at the solution; raise step, or target a readout the parameter \
    moves more"

@testset "small sectors fitted, noise over the targets alone: met, one column's noise named" begin
    t = time()
    sp = forward_calibration(FB_MM, FB_DYN; gdp = FB_GDP, uncertainty = :none,
                             small_sectors = :fitted, noise_over = :targets, on_miss = :report)
    f = test_warns(() -> fw_fit("example_big, small sectors fitted", sp, FB_MM, FB_DYN),
                   Regex("^fit_baseline falls short: " * FB_NOISY * "\$"))
    @test f.status === :converged && f.met
    @test length(f.shortfalls) == 1 && occursin(Regex("^" * FB_NOISY * "\$"), only(f.shortfalls))
    # measured 27 Jacobians and 2374 runs
    @test f.iterations <= 35 && f.evaluations <= 3000
    fb_time("small sectors fitted, noise over the targets alone: met, one column's noise named", t)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
