@isdefined(PB_D) || include(joinpath(@__DIR__, "baseline_policy_setup.jl"))

# a table with no trade outside the system: the bands of that trade have no base, and say so
const PB_CLOSED = r"^band undefined on a zero base: exports_nominal, imports_nominal$"

# scenarios and Monte Carlo on baselines fitted by taste, use and committed quantity
@testset "a policy on a fitted baseline: $(nameof(setup))" for setup in (pb_taste, pb_use,
                                                                      pb_committed)
    said = setup === pb_use ? (PB_CLOSED,) : ()
    test_warns(() -> pb_check(setup()), said...; allow = PB_ALLOW)
end

show(stdout, PB_COST; allrows = true, summary = false, eltypes = false)
println()
show(stdout, PB_DRIFT; allrows = true, summary = false, eltypes = false)
println()
