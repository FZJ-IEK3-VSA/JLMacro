@isdefined(FW_MG) || include(joinpath(@__DIR__, "baseline_forward_more_setup.jl"))

# the forward fit on the fuel base with the reference's refund and revenue shares

@testset "a forward fit on the fuel base with the reference's refund and revenue shares" begin
    m = test_warns(() -> build(FW_D, ModelOptions(; forward_options(carbon = :cap,
        free_allocation = :refunded, carbon_levy = :fuel, permit_revenue = :cap_share)...));
        allow = (AUTO_EMISSIONS..., FW_FUELN...))
    de = forward_dyn(m, FW_DYN0; gdp = FW_GDP, ets_cap = [0.98, 0.96],
                     free_allocation = [r => [0.9, 0.6] for r in FW_R])
    @test isempty(forward_departures(m, de; gdp = FW_GDP))
    f = fw_fit("fuel base, refunded", fw_spec(mm = m, dyn = de, engine = :joint), m, de)
    fw_accept(f)
    res = run_dynamics(deepcopy(m), f.dyn)
    @test _gc_covered(m, f.dyn, res)[2:3] ≈ [0.98, 0.96] .* FW_E0 rtol = 1e-6
    @test sum(res.sectoral.free_value) > 0
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
