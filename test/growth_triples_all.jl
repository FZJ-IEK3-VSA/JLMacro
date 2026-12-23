@isdefined(TRIPLES) || include(joinpath(@__DIR__, "growth_triples_setup.jl"))

# every triple the default group's chained ones leave, once, anchor off
@testset "triple growth: $(join(first.(t), ", "))" for t in TRIPLES_OTHER
    check_triple(collect(t))
end
