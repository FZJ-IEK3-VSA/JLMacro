@isdefined(FB_D) || include(joinpath(@__DIR__, "baseline_forward_big_setup.jl"))

# the preset on example_big: the sequential engine, and the joint engine on a reduced design
@testset "the preset meets its targets on example_big: the sequential engine" begin
    t = time()
    @test isempty(forward_departures(FB_MM, FB_DYN; gdp = FB_GDP))
    sp = forward_calibration(FB_MM, FB_DYN; gdp = FB_GDP, uncertainty = :none)
    f = fw_fit("example_big, every region", sp, FB_MM, FB_DYN)
    fw_accept(f)
    @test f.design.spec.engine === :sequential
    fw_labour(FB_MM, f.dyn)
    println("forward_calibration on example_big, sequential: $(length(f.p)) parameters, \
        $(nrow(f.targets)) rows, $(f.evaluations) runs, $(f.iterations) Jacobians, largest miss \
        $(maximum(abs, f.targets.miss_sd)) sd, largest fall $(fw_fall(f))")
    fb_time("the preset meets its targets on example_big: the sequential engine", t)
end

@testset "the joint engine on a reduced design of example_big" begin
    t = time()
    g = FB_GDP[1:1]
    dy = forward_dyn(FB_MM, dynoff(n_periods = 3); gdp = g)
    f = fw_fit("example_big, one region, joint",
               forward_calibration(FB_MM, dy; gdp = g, engine = :joint, uncertainty = :none),
               FB_MM, dy)
    fw_accept(f)
    fb_time("the joint engine on a reduced design of example_big", t)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
