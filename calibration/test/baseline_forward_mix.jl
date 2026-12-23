@isdefined(FW_MG) || include(joinpath(@__DIR__, "baseline_forward_more_setup.jl"))

# forward fits of the generation mix, the sequential engine against the held one

@testset "a forward fit of the generation mix: generators $g" for g in (:held, :fitted)
    f = fw_fit("mix, generators $g", fw_spec(mm = FW_MG, dyn = FW_DYG, mix = FW_MIX,
                                             generators = g, engine = :joint),
               FW_MG, FW_DYG)
    fw_accept(f)
    FW_JOINT["mix, generators $g"] = f
    w = "$FW_A:Production of electricity by wind"
    # held generators keep the user's productivity path
    g === :held && @test f.dyn.phil(w, 3) ≈ 1.03^2 rtol = 1e-14
    g === :fitted && @test f.dyn.phil(w, 3) >= 1.03^2 * (1 - 1e-14)
end

# the sequential engine: block by block, each target period from the last
@testset "the generation's cost held: a share left free, its row the cost's" begin
    mx = (region = FW_A, values = ["wind" => [0.22, 0.24]])
    sp = fw_spec(mm = FW_MG, dyn = FW_DYG, mix = mx, generation_cost = 1.0, engine = :joint)
    @test [i.label for i in sp.instruments[2:end]] == ["RegionA coal share", "RegionA wind share"]
    @test [t.readout.label for t in sp.targets[2:end]] ==
          ["share of wind in RegionA's generation, at base prices",
           "(unit cost of RegionA's generation), index on period 1"]
    P = "forward_calibration: "
    @test fw_msg(() -> fw_spec(mm = FW_MG, dyn = FW_DYG, generation_cost = 1.0)) == P *
          "generation_cost holds the cost of a mix's generation; give mix"
    @test fw_msg(() -> fw_spec(mm = FW_MG, dyn = FW_DYG, mix = FW_MIX,
                               generation_cost = 1.0)) == P * "generation_cost takes the \
        place of one technology's share, and the mix leaves none out; give the shares of every \
        technology but the reference, gas, and one other"
    f = fw_fit("generation cost held", sp, FW_MG, FW_DYG)
    fw_accept(f)
    u = only(filter(t -> startswith(t.readout.label, "(unit cost"), sp.targets)).readout
    res = run_dynamics(deepcopy(FW_MG), f.dyn)
    @test readout_values(u, res, FW_MG, f.dyn) ≈ ones(FW_T) rtol = 1e-5
    # the shares' own normalisation holds the cost at reference prices only
    j = FW_JOINT["mix, generators held"]
    v = readout_values(u, run_dynamics(deepcopy(FW_MG), j.dyn), FW_MG, j.dyn)
    println("generation's unit cost under the shares' normalisation alone: ", v)
    @test maximum(abs, v .- 1) > 1e-4
end

@testset "the sequential engine: $name" for (name, kw) in (
        ("mix, generators held", (mm = FW_MG, dyn = FW_DYG, mix = FW_MIX)),)
    fw_sequential(name, kw)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
