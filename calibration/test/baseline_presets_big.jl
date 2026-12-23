@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the structural preset on the large table: growth per region, shares and intensities of sectors
const BB_D = load_data(datadir("example_big"))
const BB_MM = build(BB_D, ModelOptions(trade = :mrio, production = :klems, baseline_scale = true,
                                       emission_factors = true))
const BB_T = 5
const BB_DYN = dynoff(n_periods = BB_T, sector_accounts = true)
const BB_R = BB_D.regions
# per region of the first three: the second and third sectors by value added, with labour
const BB_SH = reduce(vcat, map(1:3) do ri
    J = [j for j in sectors_in(BB_D, ri) if BB_D.l0[j] > 0]
    va = BB_D.l0[J] .+ BB_D.kd0[J]
    [BB_D.sectors[J[k]] => 0.1 for k in sortperm(va; rev = true)[2:3]]
end)
# per region of the first three: its two largest emitters
const BB_INT = reduce(vcat, map(1:3) do ri
    J = sectors_in(BB_D, ri)
    [BB_D.sectors[J[k]] => 0.1 for k in sortperm(BB_D.co2[J]; rev = true)[1:2]]
end)

"A parameter's generating value by its instrument: growth, contrasts, factors."
bb_true(n) = startswith(n, "growth") ? 0.015 :
             startswith(n, "share contrasts") ? 0.01 * (-1)^length(n) : -0.03

@testset "the preset meets its targets on example_big" begin
    sp = structural(BB_MM, BB_DYN; periods = 2:BB_T, gdp = [r => 1.0 for r in BB_R],
                    shares = BB_SH, intensity = BB_INT, breaks = [4])
    ds = baseline_design(sp, BB_MM, BB_DYN)
    @test isempty(ds.notes)
    y = baseline_read(ds, run_dynamics(deepcopy(BB_MM), baseline_dyn(ds, BB_DYN,
                                                                     bb_true.(ds.names))),
                      BB_MM, BB_DYN)
    k = BB_T - 1
    tg = [Target(readout = t.readout, periods = t.periods, values = y[(i - 1) * k .+ (1:k)],
                 sd = t.sd, sd_kind = t.sd_kind, label = t.label)
          for (i, t) in enumerate(sp.targets)]
    t0 = time()
    f = fit_baseline(_bs_spec(sp; targets = tg), BB_MM, BB_DYN)
    wall = time() - t0
    @test f.status === :converged && f.met
    @test all(f.targets.met) && maximum(abs, f.targets.miss_sd) <= 1
    @test all(>(0.99), f.identification.combinations.share)
    @test f.growth !== nothing && f.growth.ok === true
    @test fit_report(f) isa NamedTuple
    println("structural on example_big: $(length(f.p)) parameters, $(nrow(f.targets)) rows \
        ($(length(sp.targets)) targets: $(length(BB_R)) gdp, $(length(BB_SH)) shares, \
        $(length(BB_INT)) intensities), $(f.evaluations) runs, $(f.iterations) Jacobians, \
        largest miss $(maximum(abs, f.targets.miss_sd)) sd, smallest identified share \
        $(minimum(f.identification.combinations.share)), growth ok $(f.growth.ok), \
        recovery $(maximum(abs, f.p .- bb_true.(ds.names))), $(round(wall; digits = 1)) s")
end
