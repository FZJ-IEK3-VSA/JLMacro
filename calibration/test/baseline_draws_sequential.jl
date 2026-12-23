@isdefined(BU_MM) || include(joinpath(@__DIR__, "baseline_draws_setup.jl"))
@isdefined(FW_D) || include(joinpath(@__DIR__, "baseline_forward_setup.jl"))

# draws on a sequential fit: forward block by block, each block given the earlier blocks' draws
const BV_NAMES = ["a", "b", "c", "d", "e"]

"Spec sp with fields replaced."
bv_with(sp; kw...) = BaselineSpec(; (f => get(kw, f, getfield(sp, f))
                                     for f in fieldnames(BaselineSpec))...)
# three blocks of columns 1:2, 3, 4:5; each block's target rows read its own and earlier columns
const BV_L = (; nt = 8, blocks = [(; k = 1, periods = 2:2, cols = [1, 2], trows = [1, 2, 3],
                                   prows = [1, 2], grows = Int[]),
                                  (; k = 2, periods = 3:3, cols = [3], trows = [4, 5], prows = [3],
                                   grows = Int[]),
                                  (; k = 3, periods = 4:4, cols = [4, 5], trows = [6, 7, 8],
                                   prows = [4, 5], grows = Int[])])

"Target rows of BV_L: each block's on its own and earlier columns, the earlier ones times `low`."
function bv_rows(low)
    rng = MersenneTwister(11)
    J = zeros(8, 5)
    for b in BV_L.blocks
        J[b.trows, 1:maximum(b.cols)] = randn(rng, length(b.trows), maximum(b.cols))
        J[b.trows, 1:(minimum(b.cols) - 1)] .*= low
    end
    return [J; 0.5 * Matrix{Float64}(I, 5, 5)]
end

"The forward recursion's covariance: each block's least squares given the earlier blocks' draws."
function bv_closed(M, L = BV_L)
    np = size(M, 2)
    B, S = zeros(np, np), zeros(np, np)
    for b in L.blocks
        rows = [b.trows; L.nt .+ b.prows]
        e = 1:(minimum(b.cols) - 1)
        Ab = M[rows, b.cols]
        B[b.cols, e] = -(Ab' * Ab) \ (Ab' * M[rows, e])
        S[b.cols, b.cols] = inv(Ab' * Ab)
    end
    return (I - B) \ S / (I - B)'
end

"The chain of BV_L on rows M, no bounds unless given."
bv_chain(M; ex = falses(8), G = zeros(0, 5), h = Float64[], act = Bool[], L = BV_L,
         bounds = :hold) =
    _bu_chain(L, M, zeros(size(M, 1)), ex, G, h, act, zeros(5), Dict{Int,Any}(), bounds,
              BV_NAMES; named = true)

@testset "the forward chain against its closed form, and against the joint posterior" begin
    M = bv_rows(1.0)
    ch = bv_chain(M)
    S, Sj = bv_closed(M), inv(M' * M)
    @test norm(ch.cov - S) / norm(S) < 1e-12 && ch.centre == zeros(5) && ch.free == 5
    # the joint posterior is narrower: the forward recursion does not pool later rows
    @test norm(S - Sj) / norm(Sj) > 0.1
    X, used = _bu_all(ch, 5, 20000, :hold)
    @test used == 3 * 20000
    @test bu_gauss(X, zeros(5), S) && !bu_gauss(X, zeros(5), Sj)
    # with the earlier columns off the later rows, the chain is the joint posterior
    M0 = bv_rows(0.0)
    @test norm(bv_chain(M0).cov - inv(M0' * M0)) / norm(inv(M0' * M0)) < 1e-12
    # each block's answer to the earlier draws is the estimator's sequential step
    e = randn(MersenneTwister(4), 5)
    d = zeros(5)
    r = zeros(13)
    for (t, b) in zip(ch.parts, BV_L.blocks)
        d[t.cols] = t.K * d .+ e[t.cols]
        rows = [b.trows; 8 .+ b.prows]
        r[rows] = -M[rows, b.cols] * e[b.cols]
    end
    @test norm(_sq_step(BV_L, M, r) .- d) < 1e-12 * norm(d)
end

@testset "per block: an exact row, a row across blocks held, a refusal named by its block" begin
    # the second block's row 4 exact, at 1e6 times the others in its sd units
    M = bv_rows(1.0)
    M[4, :] .*= 1e6
    ex = falses(8)
    ex[4] = true
    ch = bv_chain(M; ex)
    @test size(ch.parts[2].s.Z, 2) == 0 && ch.free == 4
    X, _ = _bu_all(ch, 6, 5000, :hold)
    # measured: 9.3e-6 of the exact row's sd, the weighted rows' rounding
    @test maximum(abs, M[4, :]' * X) < 1e-4
    # held under :hold: a row reading the first and third blocks; an inactive bound on e
    G = [0.0 1.0 0.0 -1.0 0.0; 0.0 0.0 0.0 0.0 1.0]
    L = (; nt = 8, blocks = [BV_L.blocks[1:2]; merge(BV_L.blocks[3], (; grows = [1, 2]))])
    sd = sqrt(bv_closed(bv_rows(1.0))[5, 5])
    hc = bv_chain(bv_rows(1.0); G, h = [0.0, sd], act = [true, false], L)
    Y, used = _bu_all(hc, 7, 5000, :hold)
    @test maximum(abs, Y[2, :] .- Y[4, :]) < 1e-12 && all(Y[5, :] .<= sd) && used > 3 * 5000
    tc = bv_chain(bv_rows(1.0); G = [0.0 0.0 1.0 0.0 0.0], h = [-4.0],
                  act = [false], L = (; nt = 8, blocks = [BV_L.blocks[1];
                                                          merge(BV_L.blocks[2], (; grows = [1]));
                                                          BV_L.blocks[3]]), bounds = :truncate)
    msg = bu_msg(() -> _bu_all(tc, 1, 100, :truncate))
    @test startswith(msg, "fit_baseline, block 2, period 3: under draw_bounds = :truncate the \
        bounds and rows keep fewer than DRAW_ACCEPT_FLOOR = 0.05 of the attempts, ") &&
          endswith(msg, "; set draw_sampler = :gibbs, or widen the bounds")
end

# one block: GDP of each region in period 4, soft
const BV_I1 = [Instrument(driver = :phil, region = BU_A, across = :common, prior_sd = 0.02),
               Instrument(driver = :lref, region = BU_B, prior_sd = 0.02)]
const BV_T1 = [Target(readout = ro, periods = 4:4, values = 1.002 * y[3], sd = 1e-3 * y[3])
               for (ro, y) in zip([BU_GA, BU_GB], bu_reads(BV_I1, [BU_GA, BU_GB], [0.01, -0.005]))]
const BV_S1 = bu_spec(BV_I1, BV_T1; n_draws = 400, draws_run = 0, draw_seed = 2)
const BV_J1 = fit_baseline(BV_S1, BU_MM, BU_DYN)
const BV_Q1 = fit_baseline(bu_spec(BV_I1, BV_T1; n_draws = 400, draws_run = 0, draw_seed = 2,
                                   engine = :sequential), BU_MM, BU_DYN)

@testset "one block: the joint fit's draws" begin
    fj, fs = BV_J1, BV_Q1
    ds = fs.design
    L = _sq_layout(ds)
    @test length(L.blocks) == 1
    np, n = length(fs.p), nrow(ds.targets)
    rp, P = _bf_prior(ds, fs.p)
    G, h, _ = _bf_constraints(ds)
    act = _bf_active(G, h, fs.p)
    M, r = [fs.jacobian ./ ds.targets.sd; P], [randn(MersenneTwister(1), n); rp]
    Lj = (; nt = n, blocks = [(; k = 1, cols = collect(1:np), trows = collect(1:n),
                               prows = collect(axes(P, 1)), grows = collect(eachindex(h)))])
    a = _bu_chain(L, M, r, ds.targets.exact, G, h, act, fs.p, Dict{Int,Any}(), :hold, ds.names;
                  named = true)
    b = _bu_chain(Lj, M, r, ds.targets.exact, G, h, act, fs.p, Dict{Int,Any}(), :hold, ds.names)
    @test a.centre == b.centre && a.cov == b.cov
    @test first(_bu_all(a, 2, 400, :hold)) == first(_bu_all(b, 2, 400, :hold))
    # the two fits' solutions differ by the engines' rounding; their draws by as little
    d = maximum(abs, fs.draws.p .- fj.draws.p) / maximum(fj.draws.parameters.sd)
    @test d < 1e-4
    @test fs.draws.free == fj.draws.free == 2 && fs.draws.rejected == 0
end

# three blocks: per period, phil in A and lref in B; GDP of A exact, of B soft, at each period
const BV_I3 = [Instrument(driver = :phil, region = BU_A, across = :common, profile = :free,
                          prior_sd = 0.02),
               Instrument(driver = :lref, region = BU_B, profile = :free, prior_sd = 0.02)]
const BV_Y3 = bu_reads(BV_I3, [BU_GA, BU_GB], [0.012, -0.007, 0.004, 0.01, -0.003, 0.006])
const BV_T3 = [Target(readout = BU_GA, periods = 2:4, values = BV_Y3[1]),
               Target(readout = BU_GB, periods = 2:4, values = 1.002 .* BV_Y3[2],
                      sd = 1e-3 .* BV_Y3[2])]
bv_s3(; kw...) = bu_spec(BV_I3, BV_T3; engine = :sequential, draw_seed = 3, kw...)
const BV_F3 = fit_baseline(bv_s3(; draws_run = 20), BU_MM, BU_DYN)

@testset "three blocks on the model: draws, the exact rows, a seed, draw_dyn" begin
    f = BV_F3
    d = f.draws
    @test nrow(f.blocks) == 3 && isempty(d.skipped) && d.free == 3
    @test d.sampled == d.usable == 20 && d.leaving == 0
    @test !any(startswith("draws: the re-run draws miss"), fit_report(f).notes)
    # the exact rows to first order: measured 0.24 sd at most over the 20 runs
    @test d.miss_bound < 1 && maximum(d.sample.exact_miss_sd) == d.miss_bound
    @test d.distance_bound < 0.1
    ds = f.design
    tg = ds.targets
    J = f.jacobian ./ tg.sd
    # each block's exact row holds what it sets, given the earlier blocks' draws
    X = d.p .- f.p
    @test maximum(abs, J[tg.exact, :] * X) < 1e-3
    # seeded: the same draws again, none re-run
    g = fit_baseline(bv_s3(; draws_run = 0), BU_MM, BU_DYN)
    @test g.draws.p == d.p && g.draws.covariance == d.covariance
    # draw_dyn: a run of draw 5 reads what its re-run read
    y = baseline_read(ds, run_dynamics(deepcopy(BU_MM), draw_dyn(f, 5)), BU_MM, BU_DYN)
    @test maximum(abs, ((y .- tg.value) ./ tg.sd)[tg.exact]) ≈ d.sample.exact_miss_sd[5] rtol =
        1e-9
    h = fit_baseline(bv_s3(; draw_exact = :corrected, n_draws = 40), BU_MM, BU_DYN)
    c = h.draws
    @test c.sampled == 40 && c.usable >= 36 && c.miss_bound <= 1
    # a draw no step moves is the linear one, from its own stream
    k = c.sample.draw[c.sample.steps .== 0]
    @test !isempty(k) && c.p[:, k] == d.p[:, k]
end

@testset "forward_calibration with draws: an informative prior, each block's draws" begin
    # productivities that may fall 5 per cent a period, their prior sd 0.01
    sp = forward_calibration(FW_MM, FW_DYN; gdp = FW_GDP, uncertainty = :draws, prior_sd = 0.01,
                             max_fall = 0.05, n_draws = 200, draws_run = 5)
    f = fit_baseline(sp, FW_MM, FW_DYN)
    d = f.draws
    @test f.converged && nrow(f.blocks) == 2 && isempty(d.skipped) && size(d.p) == (12, 200)
    @test d.free == 10 && d.usable == d.sampled == 5
    # the exact rows at hard_sd: a draw a prior sd off misses them in second order, 1036 sd at most
    @test d.miss_bound > 1
    @test any(startswith("draws: 200 from the first-order posterior"), fit_report(f).notes)
    # corrected block by block, the first block's row before the second's
    c = fit_baseline(forward_calibration(FW_MM, FW_DYN; gdp = FW_GDP, uncertainty = :draws,
                                         prior_sd = 0.01, max_fall = 0.05, n_draws = 12,
                                         draws_run = 0, draw_exact = :corrected),
                     FW_MM, FW_DYN).draws
    @test c.usable >= 10 && c.miss_bound <= 1 && all(>(0), c.sample.steps[c.sample.usable])
    # the preset's design, monotone: six productivities a block within 0.01 to 0.8 sd of zero
    sp = forward_calibration(FW_MM, FW_DYN; gdp = FW_GDP, uncertainty = :draws, prior_sd = 0.05,
                             n_draws = 200, draws_run = 10)
    m = bu_msg(() -> fit_baseline(bv_with(sp; draw_sampler = :rejection), FW_MM, FW_DYN))
    @test startswith(m, "fit_baseline, block ") && occursin(": under draw_bounds = :hold the \
        bounds and rows keep fewer than DRAW_ACCEPT_FLOOR = 0.05 of the attempts", m) &&
          endswith(m, "; set draw_sampler = :gibbs, or widen the bounds")
    g = fit_baseline(sp, FW_MM, FW_DYN)
    d = g.draws
    G, h, _ = _bf_constraints(g.design)
    @test isempty(d.skipped) && d.sampler === :gibbs && d.free == 10 && d.rejected == 0
    @test maximum(G * d.p .- h) <= 1e-12 && d.usable == d.sampled == 10 && d.miss_bound > 1
    r = fit_report(g)
    @test "q95" in names(r.draws.parameters) && "q95" in names(r.draws.paths)
    @test any(startswith("draws: 200 from the first-order posterior"), r.notes)
    # the exact rows missed past their sd: the note says so and names the fixes, show carries it
    t = "draws: the re-run draws miss their exact rows by up to $(_bd_n(d.miss_bound)) sd, so \
        those rows no longer count as met; set draw_exact = :corrected, a run or more a draw, or \
        give the instruments a tighter prior_sd"
    @test t in r.notes && occursin("note: $t", sprint(show, MIME"text/plain"(), g))
    c = fit_baseline(bv_with(sp; n_draws = 12, draws_run = 0, draw_exact = :corrected), FW_MM,
                     FW_DYN).draws
    # measured on 40: every draw kept, the steps that left the monotone rows held by them
    @test c.usable == 12 && c.miss_bound <= 1 && maximum(G * c.p .- h) <= 1e-12
end

"The draws of spec sp fitted serially and through the distributed batch run here."
function bv_here(sp)
    f = fit_baseline(sp, BU_MM, BU_DYN)
    g = task_local_storage(() -> fit_baseline(bv_with(sp; evaluation = :distributed), BU_MM,
                                                BU_DYN), _DV_HERE, true)
    return f, g
end

@testset "the draws' runs through the distributed batch, run here: the serial draws" begin
    for kw in ((; n_draws = 60, draws_run = 12),
               (; n_draws = 12, draws_run = 0, draw_exact = :corrected))
        f, g = bv_here(bu_spec(bu_ins(), BU_TM; kw...))
        a, b = f.draws, g.draws
        @test a.sampled == b.sampled == 12 && a.usable == b.usable
        @test all(isequal(getfield(a, k), getfield(b, k)) for k in keys(a))
        @test f.evaluations == g.evaluations && f.p == g.p
    end
end
