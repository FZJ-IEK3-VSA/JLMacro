@isdefined(PB_D) || include(joinpath(@__DIR__, "baseline_policy_setup.jl"))

# scenarios and Monte Carlo on baselines fitted by emission factor and by the structural preset
@testset "a policy on a fitted baseline: $(nameof(setup))" for setup in (pb_emission, pb_structural)
    test_warns(() -> pb_check(setup()); allow = PB_ALLOW)
end

show(stdout, PB_COST; allrows = true, summary = false, eltypes = false)
println()
show(stdout, PB_DRIFT; allrows = true, summary = false, eltypes = false)
println()
