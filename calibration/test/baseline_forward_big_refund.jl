@isdefined(FB_D) || include(joinpath(@__DIR__, "baseline_forward_big_setup.jl"))

# the preset under a permit cap on example_big with a share of each bill refunded
@testset "the preset under a permit cap on example_big, a share of each bill refunded" begin
    t = time()
    m, f = fb_cap_fit("example_big, permit cap, refunded",
                      forward_options(carbon = :cap, free_allocation = :refunded);
                      free_allocation = [r => [0.9, 0.6, 0.3] for r in FB_R])
    res = run_dynamics(deepcopy(m), f.dyn)
    # the fitted path stays under the cap, 0.962 to 0.975 of it as measured, its permit price zero
    e = _gc_covered(m, f.dyn, res)[2:FB_T] ./ (FB_CAP .* sum(FB_D.co2))
    @test all(e .<= 1 + 1e-6)
    pp = [maximum(res.sectoral.permit_price[res.sectoral.period .== u]) for u in 2:FB_T]
    @test all(iszero, pp[e .< 1 - 1e-6])
    fv = res.sectoral.free_value[res.sectoral.period .== 2]
    @test sum(fv) > 0
    println("forward_calibration on example_big under a permit cap, refunded: \
        $(f.evaluations) runs, $(f.iterations) Jacobians")
    fb_time("the preset under a permit cap on example_big, a share of each bill refunded", t)
end

# a cap under the fitted path's emissions: it binds in every period, its price above zero
const FB_TIGHT = [0.90, 0.87, 0.84]

@testset "the preset under a binding permit cap on example_big, a share of each bill refunded" begin
    t = time()
    m, f = fb_cap_fit("example_big, binding permit cap, refunded",
                      forward_options(carbon = :cap, free_allocation = :refunded);
                      cap = FB_TIGHT, free_allocation = [r => [0.9, 0.6, 0.3] for r in FB_R])
    # measured 27 Jacobians and 2155 runs in 3152 s, the worst miss 1.9e-8 sd, no kink
    @test f.kink === nothing && isempty(f.shortfalls)
    res = run_dynamics(deepcopy(m), f.dyn)
    # measured: covered emissions on the cap to 7e-15, the price 1.73e-8 to 1.96e-8
    e = _gc_covered(m, f.dyn, res)[2:FB_T] ./ (FB_TIGHT .* sum(FB_D.co2))
    @test all(x -> abs(x - 1) < 1e-9, e)
    pp = [maximum(res.sectoral.permit_price[res.sectoral.period .== u]) for u in 2:FB_T]
    @test all(>(0), pp)
    @test all(u -> sum(res.sectoral.free_value[res.sectoral.period .== u]) > 0, 2:FB_T)
    println("forward_calibration on example_big under a binding permit cap, refunded: \
        $(f.evaluations) runs, $(f.iterations) Jacobians")
    fb_time("the preset under a binding permit cap on example_big, a share of each bill refunded",
            t)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
