@isdefined(SQ_D) || include(joinpath(@__DIR__, "baseline_sequential_setup.jl"))

# a sequential fit carried to scenarios and Monte Carlo draws; its sensitivity by blocks
const SQ_F = sq_fit("free, exact per period", sq_spec(SQ_IF, SQ_TF; engine = :sequential))
const SQ_POL = _with(SQ_DYN; epsilon = (r, t) -> r == SQ_A && t >= 2 ? 0.05 : 0.0)

@testset "held and refitted: scenarios on a sequential fit" begin
    f = SQ_F
    @test f.status === :converged && f.met
    w = apply_baseline(f, SQ_MM, f.user)
    r = run_dynamics(deepcopy(SQ_MM), w; measured = f.measured)
    @test baseline_read(f.design, r, SQ_MM, f.user) == f.targets.fitted
    h = apply_baseline(f, SQ_MM, SQ_POL)
    @test all(t -> h.phil(SQ_D.sectors[1], t) == f.dyn.phil(SQ_D.sectors[1], t), 1:4)
    # a refit runs the fit's own engine, block by block
    x = sq_fit("refit under the policy", f.design.spec, SQ_MM, SQ_POL; start = f.p)
    g = refit_baseline(f, SQ_MM, SQ_POL)
    @test g.status === :converged && g.met && g.blocks !== nothing && nrow(g.blocks) == 3
    @test g.p == x.p && g.reference.p == f.p
    @test all(g.reference.targets.equal)
    gr = baseline_group(ScenarioBaseline(f; scenario = :refit), SQ_MM, [("pol", SQ_POL)])
    @test gr.fits["pol"].blocks !== nothing && gr.fits["pol"].p == g.p
end

const SQ_KL = Dict{Symbol,Function}(:SIGMA_KL => rng -> 0.3 + rand(rng))

@testset "Monte Carlo draws refitted on a sequential fit" begin
    sp = MCSpec(elasticities = SQ_KL, baseline = ScenarioBaseline(SQ_F; draw = :refit))
    sc = MCScenario(name = "base", opts = ModelOptions(; SQ_OPTS...), dyn = SQ_F.user,
                    spec = sp, ndraws = 2)
    t = time()
    r = run_scenarios(SQ_D, [sc]; seed = 1)["base"]
    push!(SQ_COST, ("two refitted draws", :sequential, 0, 0, round(time() - t; digits = 1)))
    b = r.baseline
    @test b.draw === :refit && b.fits.draw == [1, 2] && all(b.fits.converged) && all(b.fits.met)
    @test all(<=(1), mc_drift(r).worst_sd)
end

const SQ_FU = sq_fit("soft, sensitivity", BaselineSpec(
    instruments = sq_free(SQ_D; sd = 0.004), engine = :sequential, sensitivity = :both,
    targets = sq_reads(SQ_IF, [SQ_GA, SQ_GB], SQ_PF, 2:4; sd = 2e-4)))

@testset "sensitivity of a sequential fit: blocks moved in turn" begin
    f = SQ_FU
    @test f.status === :converged && f.sensitivity !== nothing
    sh, sc = f.sensitivity.shift, f.sensitivity.scale
    @test sh !== nothing && sc !== nothing
    @test nrow(sh.combinations) == 6 && nrow(f.identification.combinations) == 6
    # a weak combination's refits are sequential fits
    @test all(in((:converged, :max_iter, :stalled, :failed)), sh.refits.status)
    ds = f.design
    L = _sq_layout(ds)
    # a moved prior in the last block moves no earlier parameter
    P = _bf_prior(ds, f.p)[2]
    M = [f.jacobian ./ ds.targets.sd; P]
    d = zeros(6)
    d[L.blocks[3].cols] .= 1.0
    st = _sq_step(L, M, [zeros(6); -(P * d)])
    @test all(iszero, st[[L.blocks[1].cols; L.blocks[2].cols]]) &&
          all(!iszero, st[L.blocks[3].cols])
    d = zeros(6)
    d[L.blocks[1].cols] .= 1.0
    st = _sq_step(L, M, [zeros(6); -(P * d)])
    @test all(!iszero, st)
end

show(stdout, SQ_COST; allrows = true, summary = false, eltypes = false)
println()
