@isdefined(BU_MM) || include(joinpath(@__DIR__, "baseline_draws_setup.jl"))

# conditional draws: the sampler, its options, the model's runs

@testset "draw options refused before any run" begin
    m(; kw...) = bu_msg(() -> baseline_design(bu_spec(bu_ins(), BU_TM; kw...), BU_MM, BU_DYN))
    @test m(n_draws = 0) == "baseline spec: n_draws = 0; give the number of draws, 1 or more"
    for k in (-1, 1001)
        @test m(draws_run = k) == "baseline spec: draws_run = $k; give the number of draws \
            re-run through the model, from 0 to n_draws = 1000"
    end
    for pr in ((0.5,), (0.9, 0.1), (0.0, 0.5), (0.5, 0.5))
        @test m(draw_probs = pr) == "baseline spec: draw_probs = $(repr(pr)); give two or more \
            quantile levels in (0, 1), increasing"
    end
    @test m(draw_exact = :exact) == "baseline spec: unknown draw_exact :exact; pick from \
        :linear, :corrected"
    @test m(draw_bounds = :cut) == "baseline spec: unknown draw_bounds :cut; pick from :hold, \
        :truncate"
    @test m(draws_run = 0, draw_probs = (0.025, 0.975)) === nothing
end

# four parameters, six rows, one exact row, the upper bound on the fourth active
const BU_SA = [1.0 0.2 0.0 0.3; 0.0 1.5 0.4 0.0; 0.3 0.0 0.8 0.1; 0.0 0.0 0.0 2.0;
               0.5 0.5 0.5 0.5; 0.0 0.1 0.0 1.0]
# the exact row in its sd units, at 1e6 times the others
const BU_SC = [1e6 1e6 0.0 0.0]
const BU_SG = [0.0 0.0 0.0 1.0; -1.0 0.0 0.0 0.0]
bu_synth(bounds; r = zeros(6), h = [0.0, 5.0], act = [true, false]) =
    _bu_sampler(BU_SA, r, BU_SC, BU_SG, h, act, zeros(4), nothing, bounds, ["a", "b", "c", "d"])

@testset "the sampler against its closed form: an exact row kept, a bound held" begin
    s = bu_synth(:hold)
    X, used = _bu_all(s, 7, 20000, :hold)
    @test used == 20000 && size(s.Z, 2) == 2
    # the exact row and the held bound hold, to rounding
    @test maximum(abs, BU_SC * X) < 1e-8 && maximum(abs, X[4, :]) < 1e-15
    S0 = bu_cov(BU_SC, BU_SA; H = BU_SG[1:1, :])
    @test norm(s.cov - S0) / norm(S0) < 1e-12
    @test bu_gauss(X, zeros(4), S0)
    Y, _ = _bu_all(s, 8, 20000, :hold)
    @test bu_gauss(Y, zeros(4), S0) && Y != X
    # each draw from a stream of its own, bit for bit
    @test X[:, 5] == first(_bu_all(s, 7, 5, :hold))[:, 5] &&
          X == first(_bu_all(s, 7, 20000, :hold))
    # :truncate holds nothing; a zero residual keeps the centre at p
    t = bu_synth(:truncate)
    @test size(t.Z, 2) == 3 && t.centre == zeros(4)
    S1 = bu_cov(BU_SC, BU_SA)
    X, used = _bu_all(t, 7, 20000, :truncate)
    @test norm(t.cov - S1) / norm(S1) < 1e-12 && used > 20000
end

@testset "under :truncate, a truncated normal about the minimiser with the bound released" begin
    # sd 1, the linear minimiser at 1, the bound p <= 0 active
    t = _bu_sampler([1.0;;], [-1.0], zeros(0, 1), [1.0;;], [0.0], [true], [0.0], nothing,
                    :truncate, ["a"])
    @test t.centre ≈ [1.0] && t.cov ≈ [1.0;;]
    n = 20000
    X, used = _bu_all(t, 3, n, :truncate)
    @test all(<=(0), X)
    φ = exp(-1 / 2) / sqrt(2π)
    # Φ(-1): the share kept
    Φ = 0.15865525393145707
    k = φ / Φ
    mt, vt = 1 - k, 1 + k - k^2
    # the mean, the variance, the share kept as a binomial
    @test abs(mean(X) - mt) < BU_Z * sqrt(vt / n)
    @test bu_sd(std(X), sqrt(vt), n)
    @test abs(n / used - Φ) < BU_Z * sqrt(Φ * (1 - Φ) / used)
    # held, the bound leaves nothing free: every draw is the solution
    hd = _bu_sampler([1.0;;], [-1.0], zeros(0, 1), [1.0;;], [0.0], [true], [0.0], nothing,
                     :hold, ["a"])
    @test size(hd.Z, 2) == 0 && first(_bu_all(hd, 3, 5, :hold)) == zeros(1, 5)
end

@testset "refused: an acceptance below the floor, a singular posterior" begin
    # the minimiser three sds past the bound: a share 1.3e-3 kept
    t = _bu_sampler([1.0;;], [-3.0], zeros(0, 1), [1.0;;], [0.0], [true], [0.0], nothing,
                    :truncate, ["a"])
    msg = bu_msg(() -> _bu_all(t, 1, 100, :truncate))
    @test startswith(msg, "fit_baseline: under draw_bounds = :truncate the bounds and rows keep \
        fewer than DRAW_ACCEPT_FLOOR = 0.05 of the attempts, ") &&
          endswith(msg, " draws in 2000; set draw_sampler = :gibbs, or widen the bounds")
    # held, two inactive bounds 0.01 sd either side of the solution
    s = _bu_sampler([1.0;;], [0.0], zeros(0, 1), [1.0; -1.0;;], [0.01, 0.01], [false, false],
                    [0.0], nothing, :hold, ["a"])
    @test occursin("; set draw_sampler = :gibbs, or widen the bounds",
                   bu_msg(() -> _bu_all(s, 1, 100, :hold)))
    # a parameter no row moves: its posterior has no spread to draw
    @test bu_msg(() -> _bu_sampler([1.0 0.0; 0.0 0.0], zeros(2), zeros(0, 2), zeros(0, 2),
                                   Float64[], Bool[], zeros(2), nothing, :hold, ["a", "b"])) ==
          "fit_baseline: the posterior is singular along a combination led by parameter \"b\", \
          which no target moves and no prior holds; give its instrument a smaller prior_sd, or \
          target a readout it moves"
end

"The standard normal's density."
bu_phi(x) = exp(-x^2 / 2) / sqrt(2π)

"Mean and variance of a standard normal within [a, b], a > 0 from the tail's continued fraction."
function bu_tmoments(a, b)
    if isinf(b) && a > 5
        # Q(a) / phi(a), the Mills ratio
        r = a
        for k in 60:-1:1
            r = a + k / r
        end
        m = r
    else
        m = (bu_phi(a) - bu_phi(b)) / (_bu_upper(a) - _bu_upper(b))
    end
    t = isinf(b) ? a * m : (a * bu_phi(a) - b * bu_phi(b)) / (_bu_upper(a) - _bu_upper(b))
    return m, 1 + t - m^2
end

"Moments of a correlated standard normal pair below (a1, a2), by quadrature over the first."
function bu_corner(ρ, a1, a2)
    s = sqrt(1 - ρ^2)
    x = range(-12, a1; length = 200001)
    w = fill(step(x) / 3, length(x))
    w[2:2:(end - 1)] .*= 4
    w[3:2:(end - 2)] .*= 2
    z = (a2 .- ρ .* x) ./ s
    F, f = _bu_upper.(-z), bu_phi.(z)
    g = w .* bu_phi.(x)
    P = sum(g .* F)
    m1, m2 = sum(g .* x .* F), sum(g .* (ρ .* x .* F .- s .* f))
    v1 = sum(g .* x .^ 2 .* F)
    v2 = sum(g .* ((ρ^2 .* x .^ 2 .+ s^2) .* F .- s .* (ρ .* x .+ a2) .* f))
    c = sum(g .* x .* (ρ .* x .* F .- s .* f))
    return [m1, m2] ./ P, [v1 c; c v2] ./ P .- [m1, m2] * [m1, m2]' ./ P^2
end

"Whether the two-sample Kolmogorov-Smirnov distance of x and y passes at 0.999."
function bu_ks(x, y)
    a, b = sort(x), sort(y)
    d = maximum(abs(searchsortedlast(a, t) / length(a) - searchsortedlast(b, t) / length(b))
                for t in [a; b])
    return d <= 1.949 * sqrt((length(a) + length(b)) / (length(a) * length(b)))
end

@testset "Gibbs: truncated normals against their moments, and rejection where it works" begin
    n = 20000
    # one coordinate: central, a tail, a far tail, beyond the erfc's range, a narrow tail slice
    for (a, b) in ((-1.0, 0.5), (2.0, 3.0), (5.0, Inf), (40.0, Inf), (-Inf, -6.0))
        x = [_bu_tn(MersenneTwister(hash((1, k))), a, b) for k in 1:n]
        m, v = isinf(a) ? bu_tmoments(-b, -a) .* (-1, 1) : bu_tmoments(a, b)
        @test all(a .<= x .<= b)
        @test abs(mean(x) - m) < BU_Z * sqrt(v / n) && bu_sd(std(x), sqrt(v), n)
    end
    x = [_bu_tn(MersenneTwister(hash((1, k))), 3.0, 3.0 + 1e-9) for k in 1:n]
    @test all(3.0 .<= x .<= 3.0 + 1e-9) && abs(mean(x) - 3.0 - 5e-10) < 1e-11
    # a corner: correlation 0.9, both coordinates' bounds 0.2 sd above the mean
    ρ = 0.9
    R = Matrix(cholesky(Symmetric(inv([1 ρ; ρ 1]))).U)
    s = _bu_sampler(R, zeros(2), zeros(0, 2), Matrix{Float64}(I, 2, 2), [0.2, 0.2],
                    [false, false], zeros(2), nothing, :hold, ["a", "b"])
    X, used = _bu_all(s, 4, n, :hold; sampler = :gibbs, sweeps = 20)
    @test used == n && all(X .<= 0.2)
    m, S = bu_corner(ρ, 0.2, 0.2)
    for i in 1:2
        @test abs(mean(X[i, :]) - m[i]) < BU_Z * std(X[i, :]) / sqrt(n)
        d = (X[i, :] .- mean(X[i, :])) .^ 2
        @test abs(mean(d) - S[i, i]) < BU_Z * std(d) / sqrt(n)
    end
    d = (X[1, :] .- mean(X[1, :])) .* (X[2, :] .- mean(X[2, :]))
    @test abs(mean(d) - S[1, 2]) < BU_Z * std(d) / sqrt(n)
    # each draw its own chain: the same whatever n is, and again
    @test X[:, 7] == first(_bu_all(s, 4, 7, :hold; sampler = :gibbs, sweeps = 20))[:, 7]
    # where rejection keeps most attempts, the two samplers agree in distribution
    t = bu_synth(:truncate)
    Xr, ur = _bu_all(t, 7, n, :truncate)
    Xg, ug = _bu_all(t, 8, n, :truncate; sampler = :gibbs, sweeps = 20)
    # measured: 40212 attempts
    @test n < ur < 3n && ug == n && maximum(BU_SG * Xg .- [0.0, 5.0]) <= 1e-12
    v = randn(MersenneTwister(2), 4)
    @test all(bu_ks(Xr[i, :], Xg[i, :]) for i in 1:4) && bu_ks(vec(v' * Xr), vec(v' * Xg))
    # no row on the block: Gibbs is rejection's draw, bit for bit
    o = bu_synth(:hold; act = [true, true])
    @test first(_bu_all(o, 3, 50, :hold; sampler = :gibbs)) == first(_bu_all(o, 3, 50, :hold))
    # rejection refused three sds past a bound; Gibbs draws from the nearest point that keeps it
    f = _bu_sampler([1.0;;], [-3.0], zeros(0, 1), [1.0;;], [0.0], [true], [0.0], nothing,
                    :truncate, ["a"])
    Y, _ = _bu_all(f, 1, n, :truncate; sampler = :gibbs, sweeps = 20)
    mt, vt = bu_tmoments(3.0, Inf)
    @test all(<=(0), Y) && abs(mean(Y) - 3 + mt) < BU_Z * sqrt(vt / n) &&
          bu_sd(std(Y), sqrt(vt), n)
end

const BU_SK = BU_D.skills[1]
"The log labour scale of the first skill in region B: linear in its lref trend."
bu_lin(res) = (s = res.skill; log.(s.labour_scale[(s.region .== BU_B) .& (s.skill .== BU_SK)]))
const BU_LT = [Target(readout = readout(bu_lin, "log scale"), periods = 2:4,
                      values = 0.02 .* (1:3), sd = 1e-3)]
const BU_LI = [Instrument(driver = :lref, region = BU_B, across = :common, prior_sd = 0.005)]
# consumption, mildly curved in the trend; a square about the targets' path, curved at its floor
const BU_LW = [Watch(readout(:regional, :consumption; region = BU_B)),
               Watch(readout(res -> 1e4 .* (bu_lin(res) .- 0.02 .* (0:3)) .^ 2, "curved"))]

@testset "one parameter: the band is the targets' sd through its slope; seeds reproduce" begin
    f = fit_baseline(bu_spec(BU_LI, BU_LT; watch = BU_LW, draws_run = 30), BU_MM, BU_DYN)
    d = f.draws
    @test f.status === :converged && isempty(d.skipped) && d.free == 1 && d.rejected == 0
    # the slope of log scale k p on p is k: precision 14/sd^2 from the targets, 1/0.005^2 prior
    a, b = sum(abs2, (1:3) ./ 1e-3), 1 / 0.005^2
    @test abs(d.parameters.sd[1] - 1 / sqrt(a + b)) < 1e-12
    # the targets' sd through the slope alone: within 0.15 per cent of it
    @test abs(d.parameters.sd[1] * sqrt(a) - 1) < 1.5e-3
    @test bu_sd(std(d.p), 1 / sqrt(a + b), 1000) &&
          abs(mean(d.p) - f.p[1]) < BU_Z / sqrt((a + b) * 1000)
    # a linear readout: the re-runs on the first order to 4.8e-12 sd
    @test d.sampled == d.usable == 30 && d.leaving == 0 && d.distance_bound < 1e-9
    @test isnan(d.miss_bound) && d.miss_level == 30 / 31 && d.runs == 30
    # a path's log factor in period k + 1 is k p: its quantiles are k times the parameter's
    pa = d.paths
    @test pa.period == 2:4 && maximum(abs, pa.q95 .- (1:3) .* d.parameters.q95) < 1e-15
    w = d.watch
    c, q = w[startswith.(w.name, "consumption"), :], w[startswith.(w.name, "curved"), :]
    # consumption: measured and first order on the same draws, within 0.1 per cent
    @test all(c.compared) && !any(c.flagged) && all(c.centre_inside)
    @test maximum(abs, c.width_ratio .- 1) < 1e-3
    # the square, flat at its floor: measured 3.5 times as wide
    @test all(q.flagged) && all(q.centre_inside) && all(>(2), q.width_ratio)
    nt = fit_report(f).notes
    @test "draws: 1000 from the first-order posterior, on a free subspace of dimension 1, seed 0, \
        by Gibbs, 20 sweeps a draw" in nt
    @test count(x -> startswith(x, "watch \"curved, period "), nt) == 3
    s = sprint(show, MIME"text/plain"(), f)
    @test occursin("\n  draws: 1000 of 1000 kept, 30 re-run, 0 leaving the regime; soft rows off \
        the first order by at most ", s)
    # the same seed draws the same, bit for bit, whatever is re-run; another seed differs
    g = fit_baseline(bu_spec(BU_LI, BU_LT; draws_run = 0), BU_MM, BU_DYN)
    @test g.p == f.p && g.draws.p == d.p && g.draws.sampled == 0
    @test "draws: none is re-run through the model (draws_run = 0), so the first-order reading \
        is not checked" in fit_report(g).notes
    # drawing leaves the fit as it is without: bit for bit, its own runs apart
    n = fit_baseline(bu_spec(BU_LI, BU_LT; watch = BU_LW, uncertainty = :none), BU_MM, BU_DYN)
    @test n.p == f.p && n.targets == f.targets && n.jacobian == f.jacobian && n.draws === nothing
    @test n.evaluations == f.evaluations - d.runs && fit_report(n).notes ==
          filter(x -> !startswith(x, r"draws: |watch \""), fit_report(f).notes)
    h = fit_baseline(bu_spec(BU_LI, BU_LT; draws_run = 0, draw_seed = 1), BU_MM, BU_DYN)
    @test h.draws.p != d.p && bu_sd(std(h.draws.p), 1 / sqrt(a + b), 1000)
    # draw_dyn's run reads what the sample read
    res = run_dynamics(deepcopy(BU_MM), draw_dyn(f, 2))
    y = baseline_read(f.design, res, BU_MM, BU_DYN)
    J = f.jacobian ./ f.targets.sd
    @test maximum(abs, (y .- f.targets.fitted) ./ f.targets.sd .- J * (d.p[:, 2] .- f.p)) ==
          d.sample.soft_distance[2]
    @test bu_msg(() -> draw_dyn(f, 1001)) == "draw_dyn: draw 1001; give a draw from 1 to 1000"
    sp = f.design.spec
    kd = copy(d.kept)
    kd[3] = false
    sm = copy(d.sample)
    sm.why[3] = "the run stops"
    x = _bs_with(f; draws = merge(d, (; kept = kd, sample = sm)))
    @test bu_msg(() -> draw_dyn(x, 3)) == "draw_dyn: draw 3 is dropped: the run stops; pick a \
        kept draw"
    @test bu_msg(() -> draw_dyn(n, 1)) == "draw_dyn: the fit has no draws under uncertainty = \
        :none; fit with uncertainty = :draws"
end

@testset "a fit that falls short under on_miss = :report gets no draws, and says why" begin
    ins = [Instrument(driver = :lref, region = BU_B, across = :common, prior_sd = 0.005,
                      upper = 0.01)]
    tg = [Target(readout = readout(bu_lin, "log scale"), periods = 2:4, values = 0.02 .* (1:3))]
    f = test_warns(() -> fit_baseline(bu_spec(ins, tg; on_miss = :report), BU_MM, BU_DYN),
                   r"^fit_baseline falls short: exact targets missed: ")
    d = f.draws
    @test startswith(d.skipped, "the fit falls short, so no posterior is drawn from: exact \
        targets missed: ") && size(d.p) == (0, 0) && nrow(d.sample) == 0
    @test "no draws: $(d.skipped)" in fit_report(f).notes
    @test !occursin("\n  draws:", sprint(show, MIME"text/plain"(), f))
    @test bu_msg(() -> draw_dyn(f, 1)) == "draw_dyn: the fit has no draws, $(d.skipped)"
end

const BU_FREE = fit_baseline(bu_spec(bu_ins(), BU_TM; watch = BU_W), BU_MM, BU_DYN)

@testset "an exact row and soft rows: the draws keep the row to second order" begin
    f, d = BU_FREE, BU_FREE.draws
    @test f.status === :converged && f.met && d.free == 2 && d.rejected == 0
    C, A = bu_rows(f)
    S0 = bu_cov(C, A)
    @test norm(d.covariance - S0) / norm(S0) < 1e-10 && bu_gauss(d.p, f.p, S0)
    # the exact row's miss on the re-runs, in its sd of 1e-6 of the value: measured 0.026
    @test d.usable == 20 && d.miss_bound < 0.1 && d.leaving == 0
    # the soft rows off their first order: measured 2.9e-3 sd
    @test d.distance_bound < 0.01
    @test !any(d.watch.flagged) && maximum(abs, d.watch.width_ratio .- 1) < 1e-3
end

@testset "an active bound: held under :hold, released and truncated under :truncate" begin
    f = fit_baseline(bu_spec(bu_ins(upper = 0.0035), BU_TM; draw_sampler = :rejection), BU_MM,
                     BU_DYN)
    d = f.draws
    @test f.met && f.parameters.on_bound == [:none, :none, :upper] && d.free == 1
    @test all(==(0.0035), d.p[3, :])
    C, A = bu_rows(f)
    S0 = bu_cov(C, A; H = [0.0 0.0 1.0])
    @test norm(d.covariance - S0) / norm(S0) < 1e-10 && bu_gauss(d.p, f.p, S0)
    # measured 8.1e-3 sd; the other segment's bound 4 sds off, never met
    @test d.usable == 20 && d.miss_bound < 0.05 && d.rejected == 0
    g = fit_baseline(bu_spec(bu_ins(upper = 0.0035), BU_TM; draw_bounds = :truncate,
                             draw_sampler = :rejection), BU_MM,
                     BU_DYN)
    e = g.draws
    @test g.p == f.p && e.free == 2 && all(<=(0.0035), e.p[3, :])
    # the minimiser with the bound released, to first order: the free fit, within 1e-3 sd
    @test maximum(abs, (e.centre .- BU_FREE.p) ./ sqrt.(diag(BU_FREE.draws.covariance))) < 1e-3
    # its covariance: the free fit's, at this solution's slopes; measured 2836 of 3836 rejected
    S1 = bu_cov(C, A)
    @test norm(e.covariance - S1) / norm(S1) < 1e-10 && 0.6 < e.rejected / e.attempts < 0.85
    @test "draws: the bounds and rows rejected $(e.rejected) of $(e.attempts) attempts, share \
        $(_bd_n(e.rejected / e.attempts)), under draw_bounds = :truncate" in fit_report(g).notes
    @test e.miss_bound < 0.05
    # a bound 5.4 sds under the released minimiser keeps too few draws
    m = bu_msg(() -> fit_baseline(bu_spec(bu_ins(upper = 0.0), BU_TM; draw_bounds = :truncate,
                                          draw_sampler = :rejection),
                                  BU_MM, BU_DYN))
    @test endswith(m, " draws in 20000; set draw_sampler = :gibbs, or widen the bounds")
end

# B's product at an sd of 2 per cent: the draws spread wide enough to miss the exact row
const BU_TL = [BU_TM[1]; Target(readout = BU_GB, periods = 2:4, values = 1.002 .* BU_YB,
                                sd = 2e-2 .* BU_YB)]

@testset "draw_exact = :corrected meets every exact row to hard_sd" begin
    f = fit_baseline(bu_spec(bu_ins(), BU_TL), BU_MM, BU_DYN)
    # the linear draws miss the exact row at second order: measured 8.3 sd
    @test f.draws.miss_bound > 2
    g = fit_baseline(bu_spec(bu_ins(), BU_TL; n_draws = 20, draw_exact = :corrected), BU_MM,
                     BU_DYN)
    d = g.draws
    @test g.p == f.p && d.sampled == d.usable == 20 && all(d.kept) && d.dropped == 0
    # every draw run, corrected in one step where its linear draw missed: measured 4 of 20
    @test d.miss_bound <= 1 && all(<=(1), d.sample.exact_miss_sd) && maximum(d.sample.steps) == 1
    @test d.runs == 20 + sum(d.sample.steps) && any(>(0), d.sample.steps)
    # the same seed's linear draws, moved only where corrected: by 0.15 posterior sd at most
    st, x = d.sample.steps .> 0, f.draws.p[:, 1:20]
    @test d.p[:, .!st] == x[:, .!st] && maximum(abs, (d.p .- x) ./ sqrt.(diag(d.covariance))) < 0.5
    res = run_dynamics(deepcopy(BU_MM), draw_dyn(g, 2))
    y = baseline_read(g.design, res, BU_MM, BU_DYN)
    @test abs(y[1] - g.targets.value[1]) / g.targets.sd[1] == d.sample.exact_miss_sd[2]
end

const BU_G3 = [readout(:regional, :gdp; region = r) for r in BU_D.regions]
# productivity on two segments and labour per region: each region's pair moves its product alike
const BU_IC = [[Instrument(driver = :phil, region = r, across = :common, profile = :piecewise,
                           breaks = [3], prior_sd = 0.02) for r in BU_D.regions];
               [Instrument(driver = :lref, region = r, prior_sd = 0.02) for r in BU_D.regions]]

@testset "an unidentified design: the free combinations drawn with the prior's spread" begin
    ys = bu_reads(BU_IC, BU_G3, [0.004 * sin(k) for k in 1:9])
    tg = [Target(readout = ro, periods = 2:4, values = y) for (ro, y) in zip(BU_G3, ys)]
    f = fit_baseline(bu_spec(BU_IC, tg; draws_run = 10), BU_MM, BU_DYN)
    d = f.draws
    cm = f.identification.combinations
    @test f.met && d.free == count(<(WEAK_SHARE), cm.share) == 3
    # the prior's covariance on the span of the combinations the targets leave free
    Z = Matrix(qr(reduce(hcat, cm.loadings[cm.share .< WEAK_SHARE])).Q)[:, 1:3]
    P = _bf_prior(f.design, f.p)[2]
    S0 = Z * inv(Z' * P' * P * Z) * Z'
    @test norm(d.covariance - S0) / norm(S0) < 1e-6 && bu_gauss(d.p, f.p, S0)
    # the exact rows, 1e-6 of their values, missed at second order on the re-runs
    @test d.usable == 10 && d.miss_bound < 1
end

const BU_D1 = load_data(datadir("small_one_region"))
const BU_S5, BU_S3 = BU_D1.sectors[5], BU_D1.sectors[3]
const BU_MC = build(BU_D1, ModelOptions(cap_sectors = :all))
const BU_YC = dynoff(n_periods = 3, caps = (s, t) -> s == BU_S5 && t == 2 ? 1.01 : Inf)
const BU_CAP = "cap:output[$BU_S5]"

@testset "a kink at the solution: drawn on the piece where the cap binds, leavers told" begin
    ins = [Instrument(driver = :phil, sector = s, across = :common, prior_sd = 0.05)
           for s in (BU_S5, BU_S3)]
    tg = [Target(readout = readout(:sectoral, :output; sector = BU_S5), periods = 2:2,
                 values = 1.02, sd = 0.005)]
    f = test_warns(() -> fit_baseline(bu_spec(ins, tg; frame = :none, draws_run = 40), BU_MC,
                                      BU_YC),
                   r"^frame = :none: no scale index follows the fitted paths; the growth check refuses the fitted paths",
                   (:info, bu_whole("fit_baseline: the fit converged on a kink, $BU_CAP in period \
                    2 at its upper switching at the solution; fit.identification holds the piece \
                    with it active, fit.kink the other")); min_level = Test.Logging.Info)
    d = f.draws
    @test f.status === :converged && isempty(f.shortfalls) && d.piece == [(2, BU_CAP, :upper)]
    # on that piece the output stays on its cap: nothing but the prior sets either parameter
    @test maximum(abs, d.parameters.sd .- 0.05) < 1e-6 && d.free == 2
    # measured 19 of 40 leave; stayers at 6.7e-10 sd from first order, leavers 7.7 sd off the cap
    @test 10 <= d.leaving <= 30 && d.usable == 40
    @test d.distance_stay < 1e-6 && d.distance_leave > 1
    @test "draws: $(d.leaving) of 40 usable runs leave the solution's run-bound regime; at most \
        soft-row distance $(_bd_n(d.distance_stay)) sd among those that stay, soft-row distance \
        $(_bd_n(d.distance_leave)) sd among those that leave" in fit_report(f).notes
    @test "draws: 1000 from the first-order posterior on the piece where $BU_CAP in period 2 is \
        at its upper, on a free subspace of dimension 2, seed 0, by Gibbs, 20 sweeps a draw" in
          fit_report(f).notes
    # the kink's pieces read at the solution three times, their runs made once: measured 127 runs
    @test f.evaluations <= 127
    # the pieces again at the same point and Jacobian: every run they read is kept on it
    c = _bf_context(f.design, BU_MC, BU_YC)
    ev = first(_bf_eval(c, f.p, nothing))
    jh = _bf_jac(c, _bf_cells(f.design, BU_MC), f.p, ev, nothing, true, false)
    lv = f.noise.used ./ c.sd
    pc = _bf_pieces(c, jh, f.p, (; ev), lv)
    n = c.runs[]
    @test pc !== nothing && isequal(_bf_pieces(c, jh, f.p, (; ev), lv), pc) && c.runs[] == n
end

@testset "a corner of two bounds: the watch slopes off its active piece are not told" begin
    Jw = [1.0 2.0 3.0]
    pc = (; on = BitMatrix([0 1 0 1; 0 0 1 1]), home = [true, false], side = [1 0; 0 0; 0 -1])
    @test isequal(_bu_wpiece(nothing, nothing, nothing, nothing, Jw, pc), [NaN 2.0 NaN])
    @test _bu_wpiece(nothing, nothing, nothing, nothing, Jw, merge(pc, (; home = [true, true]))) ==
          Jw
end

@testset "watch bands that agree to rounding are not flagged; one that disagrees is" begin
    ds = (; watch = (; name = ["rate", "at the edge", "past the edge", "off centre", "spread"]))
    n, pr = 10, (0.05, 0.5, 0.95)
    t = DRAW_ROUNDING
    # measured: the first four rows flat, the last spread where the first order is flat
    Wm = [fill(0.05, 1, n); ones(3, n); ones(1, n) .+ 1e-3 .* (1:n)']
    # first order: 3 eps off the run, 0.9 and 1.1 of the tolerance, outside, flat in the band
    W1 = [fill(0.05 + 2.1e-17, 1, n); fill(1 + 0.9t, 1, n); fill(1 + 1.1t, 1, n);
          fill(1.5, 1, n); fill(1.005, 1, n)]
    df = _bu_watch(ds, W1[:, 1], W1, Wm, W1, pr)
    @test df.centre_inside == [true, true, false, false, true]
    @test df.width_ratio[1:4] == ones(4) && isinf(df.width_ratio[5])
    @test all(df.compared) && df.flagged == [false, false, true, true, true]
    # spread bands: the centre a rounding past the measured q95 is inside it
    Wb = [0.9 .+ 0.02 .* (0:9)'; 0.9 .+ 0.02 .* (0:9)']
    q95 = quantile(Wb[1, :], 0.95)
    d2 = _bu_watch((; watch = (; name = ["a", "b"])), [q95 + 0.5t, q95 + 2t],
                   [fill(q95 + 0.5t, 1, n); fill(q95 + 2t, 1, n)], Wb, Wb, pr)
    @test d2.centre_inside == [true, false] && d2.flagged == [false, true]
    @test !any(_bu_watch(ds, W1[:, 1], W1, Wm, W1, pr; compared = false).flagged)
end

@testset "an exactly identified, all-exact design: the draws have nothing to vary" begin
    ins = [Instrument(driver = :phil, region = BU_A, across = :common, profile = :free)]
    tg = [Target(readout = readout_index(BU_GA), periods = 2:4, values = 1.02 .^ (1:3))]
    f = fit_baseline(bu_spec(ins, tg; watch = BU_W, n_draws = 200, draws_run = 10), BU_MM,
                     BU_DYN)
    d = f.draws
    @test f.status === :converged && f.met && isempty(d.skipped) && d.free == 0
    @test d.covariance == zeros(3, 3) && d.centre == f.p && all(==(f.p), eachcol(d.p))
    pa = d.parameters
    @test pa.sd == zeros(3) && pa.q5 == pa.q50 == pa.q95 == f.p &&
          isapprox(pa.mean, f.p; rtol = 1e-14)
    @test d.sampled == d.usable == d.runs == 0 && all(d.kept) && d.rejected == 0
    w = d.watch
    @test w.first_q5 == w.measured_q5 == w.measured_q95 == w.first_q95 == w.fitted
    @test w.width_ratio == ones(3) && all(w.centre_inside) && !any(w.compared) &&
          !any(w.flagged)
    nt = fit_report(f).notes
    @test "draws: the exact targets and the bounds and rows held set every parameter, so each \
        draw is the solution and the draws have nothing to vary" in nt
    @test "draws: none is re-run; the watch bands are the fitted readings, not compared" in nt
    @test !any(x -> startswith(x, "watch \"") || occursin("draws_run = 0", x), nt)
    @test draw_dyn(f, 7) isa DynOptions
    # a scenario baseline copied with a change: the fit shared, the rest as given
    sb = ScenarioBaseline(f; scenario = :refit)
    s2 = ScenarioBaseline(sb; draw = :refit)
    @test s2.fit === f && s2.scenario === s2.draw === :refit && sb.draw === :held
end
