@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

"Run with and without the bound frame, the other frames equal bit for bit; the run with it."
function bf_run(mm, dy; kw...)
    off = run_dynamics(deepcopy(mm), dy; kw...)
    on = run_dynamics(mm, dy; kw..., bounds = true)
    @test keys(off) == (:agg, :regional, :sectoral, :skill, :status)
    @test keys(on) == (keys(off)..., :bounds)
    @test all(k -> isequal(off[k], on[k]), keys(off))
    @test names(on.bounds) == ["period", "variable", "bound"] &&
          eltype.(eachcol(on.bounds)) == [Int, String, Symbol]
    return on
end

@testset "bounds = true lists a binding output cap by its limit, its switches as before" begin
    d = load_data(datadir("small_one_region"))
    s5 = d.sectors[5]
    mm = build(d, ModelOptions(cap_sectors = :all))
    # a productivity gain that takes the sector past a cap of 1.01 from period two
    dy(c) = dynoff(n_periods = 3, phil = (s, t) -> s == s5 && t >= 2 ? 1.05 : 1.0,
                   caps = (s, t) -> s == s5 && t >= 2 ? c : Inf)
    r, r0 = bf_run(deepcopy(mm), dy(1.01)), bf_run(mm, dy(Inf))
    @test r.sectoral.output[r.sectoral.sector .== s5] ≈ [1.0, 1.01, 1.01] atol = 1e-9
    @test all(>(1.01), r0.sectoral.output[r0.sectoral.sector .== s5][2:3])
    ucf = "ucf(Y[$(d.sectors[2])], :ne)"
    @test r.bounds == DataFrame(period = [1, 2, 2, 3, 3],
                                variable = [ucf, ucf, "cap:output[$s5]", ucf, "cap:output[$s5]"],
                                bound = [:lower, :lower, :upper, :lower, :upper])
    @test r0.bounds == DataFrame(period = 1:3, variable = ucf, bound = :lower)
    # the differences a fit's columns read are the periods the cap switches in
    flags(x) = Set(zip(x.bounds.period, x.bounds.variable, x.bounds.bound))
    @test _flag_diff(flags(r), flags(r0)) ==
          [(2, "cap:output[$s5]", :upper), (3, "cap:output[$s5]", :upper)]
end
