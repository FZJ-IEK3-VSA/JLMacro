@isdefined(FB_D) || include(joinpath(@__DIR__, "baseline_forward_big_setup.jl"))

# the preset under a permit cap on example_big, its defaults: permits on each fuel input
@testset "the preset under a permit cap on example_big, permits auctioned" begin
    t = time()
    _, f = fb_cap_fit("example_big, permit cap", forward_options(carbon = :cap))
    println("forward_calibration on example_big under a permit cap, auctioned: \
        $(f.evaluations) runs, $(f.iterations) Jacobians")
    fb_time("the preset under a permit cap on example_big, permits auctioned", t)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
