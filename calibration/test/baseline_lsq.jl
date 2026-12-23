@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

using LinearAlgebra, Random

"An evaluation of the difference tests: readouts, whether usable, and the bounds it ran on."
lq_fe(y; ok = true, flags = Set{Tuple{Int,String,Symbol}}()) = FitEval(y, ok, flags,
                                                                       ok ? "" : "run failed")
"The error message of f, or nothing."
lq_msg(f) = try
    f(); nothing
catch e
    sprint(showerror, e)
end

"LSI by brute force: the best feasible point over every set of rows held as equalities."
function lq_brute(M, c, G, h)
    n, ng = size(M, 2), size(G, 1)
    bx, best = nothing, Inf
    for mask in 0:(2^ng - 1)
        S = [i for i in 1:ng if (mask >> (i - 1)) & 1 == 1]
        length(S) > n && continue
        x = -(M \ c)
        if !isempty(S)
            xp = pinv(G[S, :]) * h[S]
            norm(G[S, :] * xp - h[S]) <= 1e-9 * (1 + norm(h[S])) || continue
            N = nullspace(G[S, :])
            x = isempty(N) ? xp : xp + N * (-((M * N) \ (M * xp + c)))
        end
        all(G * x .<= h .+ 1e-9 .* (1 .+ abs.(h))) || continue
        o = norm(M * x + c)
        (bx === nothing || o < best - 1e-12 * (1 + best)) && ((bx, best) = (x, o))
    end
    return bx
end

"Stationarity and complementarity of (x, mu) for ½‖M x + c‖² under G x ≤ h, relative."
function lq_kkt(M, c, G, h, x, mu)
    sc = opnorm(M, Inf) * (opnorm(M, Inf) * norm(x, Inf) + norm(c, Inf)) + eps()
    st = norm(M' * (M * x + c) + G' * mu, Inf) / sc
    cp = isempty(mu) ? 0.0 : maximum(abs.(mu .* (G * x - h))) / (sc * (1 + norm(x, Inf)))
    return max(st, cp)
end

"A random small LSI, with duplicated, dependent or contradictory rows by turns."
function lq_small(rng)
    n = rand(rng, 2:4)
    m, ng = n + rand(rng, 0:3), rand(rng, 0:8)
    M, c, G, h = randn(rng, m, n), 3 .* randn(rng, m), randn(rng, ng, n), randn(rng, ng)
    ng >= 2 && rand(rng) < 0.3 && (G[end, :] = G[1, :]; h[end] = h[1])
    ng >= 3 && rand(rng) < 0.2 && (G[end - 1, :] = G[1, :] + G[2, :]; h[end - 1] = h[1] + h[2])
    ng >= 2 && rand(rng) < 0.15 && (G[2, :] = -G[1, :]; h[2] = -h[1] - 0.5)
    return M, c, G, h
end

"A feasible LSI of n columns, the last twenty rows weighing w, bounds, k rows, ten of each twice."
function lq_heavy(rng, n, k, w; dup = false)
    m = n + 60
    wt = [i > m - 20 ? w : 1.0 for i in 1:m]
    M, c = wt .* randn(rng, m, n), wt .* randn(rng, m)
    xf = -(M \ c) .+ randn(rng, n)
    Ar = randn(rng, k, n)
    G = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n); Ar]
    h = [xf .+ rand(rng, n); rand(rng, n) .- xf; Ar * xf .+ 0.5 .* abs.(randn(rng, k))]
    dup || return M, c, G, h
    return M, c, [G; G[[1:10; (2n + 1):(2n + 10)], :]], [h; h[[1:10; (2n + 1):(2n + 10)]]]
end

"LSI on the rows A held as equalities, in 256-bit arithmetic, and whether it is optimal there."
function lq_exact(M, c, G, h, A)
    setprecision(BigFloat, 256) do
        Mb, Gb, k = big.(M), big.(G[A, :]), length(A)
        s = [Mb' * Mb Gb'; Gb zeros(BigFloat, k, k)] \ [-Mb' * big.(c); big.(h[A])]
        x = s[1:size(M, 2)]
        tol = big(1e-30) * (1 + maximum(abs, s))
        Float64.(x), all(>=(-tol), s[(end - k + 1):end]) && all(big.(G) * x .<= big.(h) .+ tol)
    end
end

@testset "_lsi agrees with every active set enumerated" begin
    rng = MersenneTwister(1)
    worst, nin, agree = 0.0, 0, true
    for _ in 1:300
        M, c, G, h = lq_small(rng)
        s, bx = _lsi(M, c, G, h), lq_brute(M, c, G, h)
        agree &= s.feasible == (bx !== nothing)
        bx === nothing && (nin += 1; continue)
        s.feasible || continue
        worst = max(worst, norm(s.x - bx) / max(1, norm(bx)), lq_kkt(M, c, G, h, s.x, s.mu))
        agree &= all(>=(0), s.mu) && all(s.mu[G * s.x .< h .- 1e-9] .== 0)
    end
    @test agree
    @test nin >= 30
    @test worst <= 1e-13
    # the checks see a wrong point and a wrong multiplier
    M, c, G, h = [1.0 0; 0 1], [-2.0, -2], [1.0 0], [1.0]
    s = _lsi(M, c, G, h)
    @test s.x ≈ [1, 2] && s.mu ≈ [1]
    @test lq_kkt(M, c, G, h, s.x, [0.0]) > 0.1
    @test lq_brute(M, c, G, h) ≈ s.x && !(lq_brute(M, c, G, h) ≈ s.x .+ [1e-6, 0])
end

@testset "_lsi keeps its digits on rows weighted 1e6" begin
    worst, certified = 0.0, true
    # seed 11 needs a dependent row exchanged for one on its bound
    for (seed, n, k, dup) in [(1, 30, 30, false), (2, 50, 50, true), (11, 60, 150, false),
                              (26, 100, 300, false)]
        M, c, G, h = lq_heavy(MersenneTwister(seed), n, k, 1e6; dup)
        s = _lsi(M, c, G, h)
        xr, opt = lq_exact(M, c, G, h, findall(>(0), s.mu))
        certified &= s.feasible && opt
        worst = max(worst, norm(s.x - xr) / norm(xr))
    end
    @test certified
    @test worst <= 1e-13
end

@testset "_lsi without rows, with zero rows, duplicated rows and infeasible rows" begin
    rng = MersenneTwister(2)
    M, c = randn(rng, 8, 3), randn(rng, 8)
    x0 = -(qr(M) \ c)
    s = _lsi(M, c, zeros(0, 3), Float64[])
    @test s.feasible && s.mu == Float64[] && norm(s.x - x0) <= 1e-14 * norm(x0)
    s = _lsi(M, c, zeros(1, 3), [0.0])
    @test s.feasible && s.mu == [0.0] && norm(s.x - x0) <= 1e-14 * norm(x0)
    s = _lsi(M, c, zeros(1, 3), [-1.0])
    @test !s.feasible && all(isnan, s.x)
    # a bound given as a simple bound, as a row and as a scaled row: one row takes the multiplier
    u = x0[1] - 0.5
    G1, G3 = [1.0 0 0], [1.0 0 0; 1.0 0 0; 2.0 0 0]
    s1, s3 = _lsi(M, c, G1, [u]), _lsi(M, c, G3, [u, u, 2u])
    @test s3.feasible && norm(s3.x - s1.x) <= 1e-14 * norm(s1.x)
    @test count(>(0), s3.mu) == 1 && abs(s3.mu' * [1, 1, 2] - s1.mu[1]) <= 1e-14 * s1.mu[1]
    @test _lsi(M, c, [1.0 0 0; -1.0 0 0], [u, -u - 1e-3]).feasible == false
    @test lq_msg(() -> _lsi(M[:, [1, 1, 2]], c, G1[:, [1, 2, 3]], [u])) ==
          "_lsi needs M of full column rank; the caller must add rows that fix it"
    M, c, G, h = lq_heavy(MersenneTwister(1), 30, 30, 1e6)
    a, b = _lsi(M, c, G, h), _lsi(M, c, G, h)
    @test isequal(a.x, b.x) && isequal(a.mu, b.mu)
end

"Five unknowns under a 1e6 row, one bound through the free minimiser, another held off it."
function lq_degenerate(seed)
    rng = MersenneTwister(seed)
    M, c = [randn(rng, 6, 5); 1e6 .* randn(rng, 1, 5)], randn(rng, 7)
    xu = -(M \ c)
    j = rand(rng, 1:5)
    k = rand(rng, setdiff(1:5, j))
    h = [xu .+ rand(rng, 5); rand(rng, 5) .- xu]
    h[j], h[5 + k], h[k] = xu[j], -xu[k] - 0.1, xu[k] + 0.2
    return M, c, [Matrix(1.0I, 5, 5); -Matrix(1.0I, 5, 5)], h
end

@testset "_lsi ends where a dropped row is violated again, its multiplier zero to rounding" begin
    # seed 496 drops and adds one row in turn until the loop gives up
    worst = maximum(450:500) do seed
        M, c, G, h = lq_degenerate(seed)
        xb = lq_brute(M, c, G, h)
        norm(_lsi(M, c, G, h).x - xb) / norm(xb)
    end
    @test worst <= 1e-14
end

@testset "_nnls against enumerated passive sets" begin
    rng = MersenneTwister(3)
    worst, nonneg = 0.0, true
    for _ in 1:100
        E, f = randn(rng, 6, 4), randn(rng, 6)
        best = minimum(norm(E[:, S] * max.(E[:, S] \ f, 0) - f) for S in
                       [[j for j in 1:4 if (k >> (j - 1)) & 1 == 1] for k in 1:15]
                       if all(>(0), E[:, S] \ f); init = norm(f))
        x = _nnls(E, f)
        worst = max(worst, abs(norm(E * x - f) - best) / norm(f))
        nonneg &= all(>=(0), x)
    end
    @test nonneg && worst <= 1e-14
end

# differences: a smooth map, a kink at q1 = 1 that switches a bound, and failing regions
lq_f(q) = [sin(q[1]) + q[2]^2, exp(0.5q[1] * q[2]), q[1]^3 - q[2]]
lq_J(q) = [cos(q[1]) 2q[2]; 0.5q[2] * exp(0.5q[1] * q[2]) 0.5q[1] * exp(0.5q[1] * q[2]);
           3q[1]^2 -1]
const LQ_FLAG = Set([(2, "x", :upper)])
lq_kink(q) = lq_fe([q[1] <= 1 ? 2q[1] : 5q[1] - 3, q[1]^2, q[2]];
                   flags = q[1] > 1 ? LQ_FLAG : empty(LQ_FLAG))
lq_fd(f, p, h; central = false, noise = false, halvings = 3, hmin = 1e-12, kw...) =
    _fd_jacobian(q -> f(q), p, f(p), fill(h, length(p)); central, noise, halvings,
                 hmin = fill(hmin, length(p)), scale = ones(length(f(p).y)), growth = 10.0, kw...)

@testset "_fd_jacobian: forward and central error at the order of the step" begin
    p = [0.3, 0.7]
    for h in (1e-3, 1e-4)
        Jf, cf, nf = lq_fd(q -> lq_fe(lq_f(q)), p, h)
        Jc, cc, nc = lq_fd(q -> lq_fe(lq_f(q)), p, h; central = true)
        @test 0.5 <= maximum(abs.(Jf - lq_J(p))) / h <= 2
        @test 0.5 <= maximum(abs.(Jc - lq_J(p))) / h^2 <= 2
        @test cf.side == [:forward, :forward] && cc.side == [:central, :central]
        @test cf.status == [:ok, :ok] && (nf, nc) == (2, 4) && all(isnan, cf.noise)
    end
end

@testset "_fd_jacobian: a kink in the stencil gives the base side's slope" begin
    h = 1e-4
    J, cols, _ = lq_fd(lq_kink, [1 - h / 2, 0.0], h)
    @test cols.side[1] === :backward && cols.status[1] === :ok
    @test J[1, 1] ≈ 2 rtol = 1e-11
    @test cols.switched[1] == collect(LQ_FLAG)
    @test cols.jump[1] ≈ 1.5 / 3.5 rtol = 1e-6
    J, cols, _ = lq_fd(lq_kink, [1 + h / 2, 0.0], h)
    @test cols.side[1] === :forward && isnan(cols.jump[1])
    @test J[1, 1] ≈ 5 rtol = 1e-11
    J, cols, _ = lq_fd(lq_kink, [1 - h / 2, 0.0], h; central = true)
    @test cols.side[1] === :one_sided
    @test J[1, 1] ≈ 2 rtol = 1e-11
    @test abs(J[2, 1] - 2(1 - h / 2)) <= 1e-11 && cols.switched[1] == collect(LQ_FLAG)
    J, cols, _ = lq_fd(lq_kink, [1 + h / 2, 0.0], h; central = true)
    @test cols.side[1] === :one_sided
    @test J[1, 1] ≈ 5 rtol = 1e-11
    @test abs(J[2, 1] - 2(1 + h / 2)) <= 1e-11
    @test cols.side[2] === :central && cols.status[2] === :ok && J[:, 2] ≈ [0, 0, 1]
    # behind fails, and a bound switches between h and 2h ahead: the first-order forward slope
    p = [0.5, 0.0]
    ahead(q) = lq_fe([q[1]^2]; ok = q[1] >= p[1], flags = q[1] > p[1] + 1.5h ? LQ_FLAG :
                                                                empty(LQ_FLAG))
    J, cols, _ = lq_fd(ahead, p, h; central = true)
    @test cols.side[1] === :forward && cols.status[1] === :ok && isnan(cols.jump[1])
    @test abs(J[1, 1] - (2p[1] + h)) <= 1e-11
end

@testset "_fd_jacobian: kinks on both sides halve the step, then give up" begin
    h, p = 1e-4, [0.5, 0.0]
    band(w) = q -> lq_fe(q; flags = abs(q[1] - p[1]) > w ? LQ_FLAG : empty(LQ_FLAG))
    J, cols, nev = lq_fd(band(0.6h), p, h)
    @test cols.step[1] == h / 2 && cols.status[1] === :ok && cols.side[1] === :forward
    @test J[:, 1] ≈ [1, 0] && nev == 2 + 1 + 1
    J, cols, nev = lq_fd(band(0.0), p, h; halvings = 2)
    @test cols.status[1] === :kinked && cols.step[1] == h / 4 && J[:, 1] ≈ [1, 0]
    @test cols.switched[1] == collect(LQ_FLAG) && nev == 2 * 3 + 1
    @test cols.jump[1] ≈ 0 atol = 1e-12
    J, cols, _ = lq_fd(band(0.0), p, h; hmin = h / 2)
    @test cols.status[1] === :kinked && cols.step[1] == h / 2
    # different bounds on each side: their union, sorted; both one-sided slopes kept
    other = (1, "y", :lower)
    two(q) = lq_fe([q[1] < p[1] ? p[1] - q[1] : 3(q[1] - p[1])];
                   flags = q[1] > p[1] ? LQ_FLAG : q[1] < p[1] ? Set([other]) : empty(LQ_FLAG))
    J, cols, nev = lq_fd(two, p, h; halvings = 0)
    @test cols.status[1] === :kinked && cols.switched[1] == [other; collect(LQ_FLAG)]
    @test cols.slope_forward[1] ≈ [3] && cols.slope_backward[1] ≈ [-1] && nev == 2 + 3
    many = Set([(t, "x", :upper) for t in 1:6])
    J, cols, _ = lq_fd(q -> lq_fe([q[1]]; flags = q[1] > p[1] ? many : empty(many)), p, h;
                       central = true)
    @test cols.switched[1] == sort!(collect(many))
    J, cols, _ = lq_fd(q -> lq_fe(lq_f(q)), [0.3, 0.7], h)
    @test cols.slope_forward[1] == J[:, 1] && isnothing(cols.slope_backward[1])
    J, cols, _ = lq_fd(q -> lq_fe(lq_f(q)), [0.3, 0.7], h; central = true)
    @test (cols.slope_forward[1] .+ cols.slope_backward[1]) ./ 2 ≈ J[:, 1] rtol = 1e-12
end

"Slope 1 right of p, 1 − jump left, plus d·x³; bounds of rows 1:3 switch each side, by side."
function lq_cross(p, jump; d = 0.0)
    up, lo = Set([(t, "u", :upper) for t in 1:3]), Set([(t, "u", :lower) for t in 1:3])
    return q -> (x = q[1] - p[1];
                 lq_fe([(x >= 0 ? x : (1 - jump) * x) + d * x^3, q[2]];
                       flags = x > 0 ? up : x < 0 ? lo : empty(up)))
end

@testset "_fd_jacobian: switches without a jump in the slope are crossed, not kinks" begin
    h, p, tol = 1e-4, [0.5, 0.0], 1e-3
    J, cols, nev = lq_fd(lq_cross(p, 0.0), p, h; central = true, noise = true, noise_tol = tol)
    @test cols.status[1] === :ok && cols.side[1] === :central && J[:, 1] ≈ [1, 0]
    @test isnothing(cols.switched[1]) && cols.noise[1] < 1e-9 && cols.jump[1] < 1e-9
    @test cols.crossed[1] == sort!([(t, "u", b) for t in 1:3 for b in (:lower, :upper)])
    # forward asked, both sides were run: both one-sided slopes are stored
    J, cols, _ = lq_fd(lq_cross(p, 0.5tol), p, h; noise = true, noise_tol = tol)
    fw, bw = lq_cross(p, 0.5tol)(p .+ [h, 0]).y, lq_cross(p, 0.5tol)(p .- [h, 0]).y
    @test cols.status[1] === :ok && cols.side[1] === :forward
    hf, hb = (p[1] + h) - p[1], p[1] - (p[1] - h)
    @test cols.slope_forward[1] == fw ./ hf && cols.slope_backward[1] == -bw ./ hb
    # a switch on one side only keeps the clean side's slope, as before
    one(q) = lq_fe([q[1], q[2]]; flags = q[1] > p[1] ? LQ_FLAG : empty(LQ_FLAG))
    J, cols, _ = lq_fd(one, p, h; central = true, noise = true, noise_tol = tol)
    @test cols.side[1] === :one_sided && isnothing(cols.crossed[1])
    @test cols.switched[1] == collect(LQ_FLAG)
    # off without noise_tol: the switch is the kink it was
    J, cols, _ = lq_fd(lq_cross(p, 0.0), p, h; central = true)
    @test cols.status[1] === :kinked && isnothing(cols.crossed[1]) && length(cols.switched[1]) == 6
    # a jump of 0.8 tol is crossed, 1.2 tol a kink with its flags
    J, cols, _ = lq_fd(lq_cross(p, 0.8tol), p, h; central = true, noise = true, noise_tol = tol)
    @test cols.status[1] === :ok && isapprox(cols.jump[1], 0.8tol; rtol = 1e-6)
    @test cols.crossed[1] !== nothing
    J, cols, _ = lq_fd(lq_cross(p, 1.2tol), p, h; central = true, noise = true, noise_tol = tol)
    @test cols.status[1] === :kinked && isapprox(cols.jump[1], 1.2tol; rtol = 1e-6)
    @test isnothing(cols.crossed[1]) && length(cols.switched[1]) == 6
    # a jump of 1.5 tol within tol and the column's own noise of 0.9 tol is crossed
    hn = 1e-2
    J, cols, _ = lq_fd(lq_cross(p, 1.5tol; d = 0.9tol / (6hn^2)), p, hn; central = true,
                       noise = true, noise_tol = tol, halvings = 0)
    @test cols.status[1] === :ok && isapprox(cols.noise[1], 0.9tol; rtol = 1e-3)
    @test cols.crossed[1] !== nothing
    J, cols, _ = lq_fd(lq_cross(p, 1.5tol; d = 0.9tol / (6hn^2)), p, hn; central = true,
                       noise = false, noise_tol = tol, halvings = 0)
    @test cols.status[1] === :kinked
end

@testset "_fd_jacobian: failed runs and columns that move nothing" begin
    h, p = 1e-4, [0.5, 0.2]
    dead(q) = lq_fe([q[1], 2q[1]]; ok = q[1] == p[1])
    J, cols, nev = lq_fd(dead, p, h; halvings = 1)
    @test cols.status[1] === :failed && J[:, 1] == [0, 0] && isnothing(cols.switched[1])
    # a zero column is retried at 10h and 100h
    @test cols.status[2] === :zero && nev == 2 * 2 + 3 && cols.steps_tried[2] == [h, 10h, 100h]
    # below the model's resolution a column reads zero at h, its slope at 10h
    coarse(q) = lq_fe([1e-3 * round(q[1] / 1e-3), q[2]])
    J, cols, _ = lq_fd(coarse, p, h)
    @test cols.status[1] === :ok && cols.steps_tried[1] == [h, 10h] && J[1, 1] ≈ 1
    half(q) = lq_fe([q[1], 2q[1]]; ok = q[1] <= p[1])
    J, cols, _ = lq_fd(half, p, h; central = true)
    @test cols.side[1] === :one_sided
    @test J[:, 1] ≈ [1, 2] rtol = 1e-11
end

@testset "_fd_jacobian: measured noise, and steps retried" begin
    A = randn(MersenneTwister(3), 40, 2)
    noisy(s, seed) = q -> lq_fe(A * q .+ s .* (2 .* rand(MersenneTwister(hash((q, seed))), 40)
                                                .- 1))
    p, h, ratio = [0.4, -0.2], 1e-4, Float64[]
    for seed in 1:12
        J, cols, _ = lq_fd(noisy(1e-9, seed), p, h; noise = true, noise_tol = 1.0)
        act = [maximum(abs.(J[:, j] - A[:, j])) / maximum(abs.(J[:, j])) for j in 1:2]
        append!(ratio, cols.noise ./ act)
    end
    @test 1 / 3 <= minimum(ratio) && maximum(ratio) <= 3
    J, cols, _ = lq_fd(q -> lq_fe([q[1]^2 + 3q[2], q[1] * q[2]]), [0.7, 1.3], h; noise = true,
                       noise_tol = 1.0)
    @test maximum(cols.noise) <= 1e-11 && all(e -> length(e) == 2, cols.entry_noise)
    J, cols, nev = lq_fd(noisy(1e-9, 1), p, h; noise = true, noise_tol = 5e-6)
    @test cols.steps_tried[1] == [h, 10h] && cols.step[1] == 10h && cols.status[1] === :ok
    @test cols.noise[1] == cols.noise_tried[1][2] < 5e-6 < cols.noise_tried[1][1]
    # a cubic term makes the largest step's truncation noisier than the middle step's noise
    cubic = q -> (e = noisy(1e-9, 1)(q); lq_fe(e.y .+ (q[1] - p[1])^3))
    J, cols, _ = lq_fd(cubic, p, h; noise = true, noise_tol = 1e-12)
    @test cols.steps_tried[1] == [h, 10h, 100h] && cols.status[1] === :noisy
    @test cols.step[1] == 10h && cols.noise[1] == minimum(cols.noise_tried[1])
    # a bound that switches between 2h and 4h on either side leaves the noise unmeasured
    near(q) = lq_fe(A * q; flags = abs(q[1] - p[1]) > 3h ? LQ_FLAG : empty(LQ_FLAG))
    J, cols, _ = lq_fd(near, p, h; noise = true, noise_tol = 1.0)
    @test cols.status[1] === :ok && isnan(cols.noise[1]) && isnothing(cols.entry_noise[1])
    @test lq_msg(() -> lq_fd(noisy(1e-9, 1), p, h; noise = true)) ==
          "ArgumentError: noise = true needs noise_tol"
end

# a readout's sd read at 1.08 and 0.98 of itself over 600 columns, at 1.85 and 0.22 over three
const LQ_LEVEL_TOL = 0.15

@testset "_fd_level: each readout's noise sd, a median over the columns" begin
    m, n, sd = 3, 600, [1e-9, 1e-7, 0.0]
    f = q -> lq_fe(randn(MersenneTwister(3), m, n) * q .+ sd .* randn(MersenneTwister(hash(q)), m))
    _, cols, _ = lq_fd(f, zeros(n), 1e-4; noise = true, noise_tol = 1.0)
    lv = _fd_level(cols, m)
    @test all(abs.(lv[1:2] ./ sd[1:2] .- 1) .< LQ_LEVEL_TOL) && lv[3] == 0
    # unresolved columns give no sample, and no sample no level
    cols.status[2:end] .= :failed
    @test _fd_level(cols, m)[1:2] == cols.entry_noise[1][1:2] .* cols.step[1] ./ STENCIL_MEDIAN
    cols.status[1] = :zero
    @test _fd_level(cols, m) == zeros(m)
end

# LM: residual(p) -> (r, ok, aux); jacobian(p, aux, central); accepted(p, r, aux)
lq_keep(p, r, aux) = (r, aux)
# points offered ahead unless held, kept in a.offered (the first in a.first); the points asked
lq_with(ctl, a) = isempty(a) ? ctl :
    merge(ctl, (; ahead = (q, more) -> q in a.offered ||
                                       (push!(a.first, q); push!(a.offered, q);
                                        union!(a.offered, Iterators.take(more(), 2)))))
lq_asked(a, q) = isempty(a) || push!(a.asked, copy(q))
lq_offer() = (; first = Set{Vector{Float64}}(), offered = Set{Vector{Float64}}(),
              asked = Vector{Float64}[])
lq_ctl(; kw...) = merge((max_iter = 50, tol = 1e-12, lambda0 = 1e-3, lambda_max = 1e16,
                         central = false), (; kw...))
const LQ_T = 0:0.5:3
lq_exp(p) = p[1] .* exp.(p[2] .* LQ_T) .+ p[3]
lq_expJ(p) = [exp.(p[2] .* LQ_T) p[1] .* LQ_T .* exp.(p[2] .* LQ_T) ones(length(LQ_T))]
const LQ_PSTAR = [2.0, -0.7, 0.5]
const LQ_G, LQ_H = [Matrix(1.0I, 3, 3); -Matrix(1.0I, 3, 3)], fill(10.0, 6)

"A linear LSQ with bounds and a row, solved as LM on a Jacobian off by `err` unless central."
function lq_linear(; err = 1e-3, errc = 0.0, perm = 1:7, s = ones(4), p0 = zeros(4),
                   ctl = lq_ctl())
    rng = MersenneTwister(4)
    A, b, E = randn(rng, 12, 4), 3 .* randn(rng, 12), randn(rng, 12, 4)
    G = [Matrix(1.0I, 4, 4); -Matrix(1.0I, 2, 2) zeros(2, 2); 1.0 1 1 1]
    h = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 1.0]
    As, Es, Gs = A .* s', E .* s', G .* s'
    res = _lm(p0 ./ s, q -> (As * q - b, true, nothing),
              (q, aux, c) -> As .+ (c ? errc : err) .* Es, lq_keep; G = Gs[perm, :],
              h = h[perm], ctl)
    return res, A, b, G, h
end

@testset "_lm recovers a zero-residual fit" begin
    data = lq_exp(LQ_PSTAR)
    res = _lm([1.0, -0.2, 0.0], p -> (lq_exp(p) - data, true, nothing),
              (p, aux, c) -> lq_expJ(p), (p, r, aux) -> (r, :seen); G = LQ_G, h = LQ_H,
              ctl = lq_ctl())
    @test res.status === :converged && norm(res.p - LQ_PSTAR, Inf) <= 1e-12
    @test res.aux === :seen && res.mu == zeros(6) && res.kkt <= 1e-13
end

@testset "_lm under ctl.broyden: secants between difference Jacobians, every stop on one" begin
    data, at = lq_exp(LQ_PSTAR), Vector{Float64}[]
    go(b) = (empty!(at);
             _lm([1.0, -0.2, 0.0], p -> (lq_exp(p) - data, true, nothing),
                 (p, aux, c) -> (push!(at, copy(p)); lq_expJ(p)), lq_keep; G = LQ_G, h = LQ_H,
                 ctl = lq_ctl(; broyden = b)))
    a = go(nothing)
    na = length(at)
    b = go((x, y) -> true)
    @test b.status === :converged && norm(b.p - LQ_PSTAR, Inf) <= 1e-12
    # fewer difference Jacobians, the last at the stop
    @test length(at) < na && last(at) == b.p && b.J == lq_expJ(b.p)
    @test b.iterations > length(at)
    # runs never alike: no secant, the plain path bit for bit
    c = go((x, y) -> false)
    @test isequal(c.p, a.p) && isequal(c.trace, a.trace) && c.iterations == a.iterations
end

@testset "_lm reaches the constrained minimiser through a wrong forward Jacobian" begin
    res, A, b, G, h = lq_linear()
    xs = lq_brute(A, -b, G, h)
    @test res.status === :converged && norm(res.p - xs, Inf) <= 1e-9
    act = findall(>(0), res.mu)
    @test G[act, :] * res.p ≈ h[act] && length(act) >= 2
    mref = -(G[act, :]' \ (A' * (A * xs - b)))
    @test norm(res.mu[act] - mref, Inf) <= 1e-9 * norm(mref, Inf) && res.kkt <= 1e-8
    @test res.J == A && any(.!res.trace.central) && res.trace.central[end]
    @test all(G * res.p .<= h)
    # without the central endgame the same wrong Jacobian stops off the minimiser
    wrong, = lq_linear(; errc = 1e-3)
    @test wrong.status === :converged && norm(wrong.p - xs, Inf) > 1e-6
end

@testset "_lm: invariance to row order, parameter scale and start; repeated bit for bit" begin
    ref, = lq_linear()
    perm = [7, 3, 1, 6, 2, 5, 4]
    res, = lq_linear(; perm)
    @test norm(res.p - ref.p, Inf) <= 1e-13 && norm(res.mu - ref.mu[perm], Inf) <= 1e-9
    s = [1e3, 1e-2, 1.0, 1e1]
    res, = lq_linear(; s)
    @test norm(s .* res.p - ref.p, Inf) <= 1e-14 && nrow(res.trace) == nrow(ref.trace)
    large = ref.trace.step .> 1e-6
    @test res.trace.accepted == ref.trace.accepted && count(large) >= 3
    @test maximum(abs.(res.trace.step[large] ./ ref.trace.step[large] .- 1)) <= 1e-9
    res, = lq_linear(; p0 = [-0.4, 0.3, -0.5, 0.2])
    @test norm(res.p - ref.p, Inf) <= 1e-13
    again, = lq_linear()
    @test isequal(again.p, ref.p) && isequal(again.mu, ref.mu) && isequal(again.trace, ref.trace)
    @test !isequal(lq_linear(; p0 = [1e-9, 0, 0, 0])[1].trace, ref.trace)
end

@testset "_lm starts from points _lsi projected onto the rows" begin
    met = true
    for seed in 1:200
        rng = MersenneTwister(seed)
        n = rand(rng, 2:8)
        G = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n); randn(rng, 3, n)] .*
            rand(rng, [0.1, 1.0, 7.0], 2n + 3)
        xf = randn(rng, n)
        h, q0 = G * xf .+ rand(rng, 2n + 3), xf .+ 3 .* randn(rng, n)
        x = _lsi(Matrix(1.0I, n, n), -q0, G, h).x
        res = _lm(x, q -> (q - q0, true, nothing), (q, aux, c) -> Matrix(1.0I, n, n), lq_keep;
                  G, h, ctl = lq_ctl(central = true))
        met &= res.status === :converged && res.p == x
    end
    @test met
end

"LM on a random LSQ, a third of rows weighing w, forward Jacobian off by err; central count."
function lq_random(seed; w = 1.0, err = 0.0, exact = false, ex = :weighted, ahead = (;))
    rng = MersenneTwister(seed)
    n = rand(rng, 2:5)
    m, k = n + rand(rng, 1:6), rand(rng, 0:3)
    wt = [rand(rng) < 0.3 ? w : 1.0 for _ in 1:m]
    A, b = wt .* randn(rng, m, n), wt .* 3 .* randn(rng, m)
    lo, up, Ar = -rand(rng, n), rand(rng, n), randn(rng, k, n)
    G = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n); Ar]
    h = [up; -lo; abs.(randn(rng, k)) .* 0.3]
    rand(rng) < 0.3 && (G = [G; G[1:1, :]]; h = [h; h[1]])
    p0 = rand(rng) < 0.5 ? zeros(n) : _lsi(Matrix(1.0I, n, n), -[2up[1]; zeros(n - 1)], G, h).x
    Aw, nc = A .* (1 .+ err .* randn(MersenneTwister(seed), m, n)), Ref(0)
    ctl = lq_ctl(max_iter = 100, tol = 1e-10, exact_rows = ex)
    exact && (ctl = merge(ctl, (exact = findall(>(1), wt),)))
    res = _lm(p0, q -> (lq_asked(ahead, q); (A * q - b, true, nothing)),
              (q, aux, c) -> c ? (nc[] += 1; A) : Aw, lq_keep; G, h, ctl = lq_with(ctl, ahead))
    xs = _lsi(A, -b, G, h).x
    return res.status === :converged, norm(res.p - xs, Inf) / max(1, norm(xs, Inf)), res, nc[]
end

@testset "_lm on random constrained problems, weighted and on wrong forward Jacobians" begin
    for (w, err) in [(1.0, 1e-3), (1e6, 0.0), (1e6, 1e-6)]
        runs = [lq_random(seed; w, err) for seed in 1:150]
        @test all(first, runs)
        @test maximum(r -> r[2], runs) <= 1e-6
    end
    # seed 172 steps onto a bound crossed by rounding; seed 211 stalls on forward differences
    c172, e172 = lq_random(172; w = 1e6, err = 1e-6)
    c211, e211 = lq_random(211; w = 1e3, err = 1e-4)
    @test c172 && c211 && max(e172, e211) <= 1e-6
end

# Jacobians at worst on these rows: 27 to 39, and 6 to 9 with them marked exact
const LQ_CRAWL_JACOBIANS, LQ_EXACT_JACOBIANS = 40, 12
const LQ_SINE_SEED, LQ_SINE_FORWARD, LQ_SINE_CENTRAL = 271, 30, 3

@testset "_lm leaves forward differences that crawl on rows weighted 1e6" begin
    for err in (1e-5, 1e-4, 1e-3)
        runs = [lq_random(seed; w = 1e6, err) for seed in 1:60]
        @test all(first, runs) && maximum(r -> r[2], runs) <= 1e-6
        @test maximum(r -> r[3].iterations, runs) <= LQ_CRAWL_JACOBIANS
    end
    # exact forward Jacobians that only wait for the damping to fall take no probe
    @test all(seed -> lq_random(seed; w = 1e6)[4] == 1, 1:150)
    # marked exact, the heavy rows damp the light columns no more
    for err in (0.0, 1e-5, 1e-3)
        runs = [lq_random(seed; w = 1e6, err, exact = true) for seed in 1:60]
        @test all(first, runs) && maximum(r -> r[2], runs) <= 1e-6
        @test maximum(r -> r[3].iterations, runs) <= LQ_EXACT_JACOBIANS
    end
end

"LM with a row held as an equality by itself and three times its negative; nothing if infeasible."
function lq_pinned(seed)
    rng = MersenneTwister(seed)
    n = rand(rng, 2:5)
    m, k = n + rand(rng, 1:6), rand(rng, 1:3)
    wt = [rand(rng) < 0.3 ? 1e6 : 1.0 for _ in 1:m]
    A, b, Ar = wt .* randn(rng, m, n), wt .* 3 .* randn(rng, m), randn(rng, k, n)
    G = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n); Ar; -3.0 .* Ar[1:1, :]]
    hr = abs.(randn(rng, k)) .* 0.3
    h = [ones(2n); hr; -3.0 * hr[1]]
    s = _lsi(Matrix(1.0I, n, n), zeros(n), G, h)
    s.feasible || return nothing
    Aw = A .* (1 .+ 1e-6 .* randn(rng, m, n))
    res = _lm(s.x, q -> (A * q - b, true, nothing), (q, aux, c) -> c ? A : Aw, lq_keep; G, h,
              ctl = lq_ctl(max_iter = 100, tol = 1e-10))
    xs = _lsi(A, -b, G, h).x
    return res.status === :converged, norm(res.p - xs, Inf) / max(1, norm(xs, Inf))
end

@testset "_lm on rows pinned as equalities, whose slack rounding makes negative" begin
    runs = filter(!isnothing, [lq_pinned(seed) for seed in 1:40])
    @test length(runs) >= 30 && all(first, runs) && maximum(last, runs) <= 1e-6
end

"LM on a random LSQ with a sine term, a third of rows weighing w; Jacobians taken, by kind."
function lq_sine(seed; w = 1.0)
    rng = MersenneTwister(seed)
    n = rand(rng, 2:5)
    m, k = n + rand(rng, 1:6), rand(rng, 0:3)
    wt = [rand(rng) < 0.3 ? w : 1.0 for _ in 1:m]
    A, b = wt .* randn(rng, m, n), wt .* 3 .* randn(rng, m)
    lo, up, Ar = -rand(rng, n), rand(rng, n), randn(rng, k, n)
    G = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n); Ar]
    h = [up; -lo; abs.(randn(rng, k)) .* 0.3]
    B = randn(rng, m, n)
    kinds = Bool[]
    jac = (q, aux, c) -> (push!(kinds, c); A .+ 0.3 .* wt .* cos.(B * q) .* B)
    res = _lm(zeros(n), q -> (A * q .+ 0.3 .* wt .* sin.(B * q) .- b, true, nothing), jac, lq_keep;
              G, h, ctl = lq_ctl(max_iter = 100, tol = 1e-10))
    return res, count(.!kinds), count(kinds)
end

@testset "_lm keeps forward differences where a probe finds them as good as central ones" begin
    res, nf, nc = lq_sine(LQ_SINE_SEED)
    @test res.status === :converged && nf >= LQ_SINE_FORWARD && nc <= LQ_SINE_CENTRAL
end

"LM on a linear LSQ with noise sig·|b|, its central J off by errc; heavy rows exact, noise told."
function lq_noisy(seed, sig; w = 1.0, errc = 0.0, exact = false, told = false, ex = :weighted)
    rng = MersenneTwister(seed)
    n = rand(rng, 2:5)
    m = n + rand(rng, 2:6)
    wt = [rand(rng) < 0.3 ? w : 1.0 for _ in 1:m]
    A, b = wt .* randn(rng, m, n), wt .* 3 .* randn(rng, m)
    G, h = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n)], fill(5.0, 2n)
    Ac = A .* (1 .+ errc .* randn(rng, m, n))
    noise(q) = sig .* abs.(b) .* (2 .* rand(MersenneTwister(hash(q)), m) .- 1)
    ctl = lq_ctl(max_iter = 100, tol = 1e-10, exact = exact ? findall(==(w), wt) : Int[],
                 exact_rows = ex)
    # told its sd: uniform on ±sig·|b|
    told && (ctl = merge(ctl, (; noise = sig .* abs.(b) ./ sqrt(3))))
    res = _lm(zeros(n), q -> (A * q .- b .+ noise(q), true, nothing), (q, aux, c) -> Ac, lq_keep;
              G, h, ctl)
    f(q) = sum(abs2, A * q .- b)
    xs = _lsi(A, -b, G, h).x
    # the excess of ‖A p − b‖² over its minimum, against the noise the residual puts on it
    return res, (f(res.p) - f(xs)) / (2 * sqrt(f(xs)) * sig * norm(b) + (sig * norm(b))^2)
end

# excess at the floor measured at worst 1.6 noise levels; 15 of 20 wrong central runs stall
const LQ_NOISE_EXCESS, LQ_WRONG_STALLS = 2.0, 15
# told the noise, LM ends on a blind GN step: excess at worst 0.66 noise levels
const LQ_TOLD_EXCESS = 1.0
# told: medians as measured, worst 29
const LQ_TOLD_MEDIANS = [(1.0, 1e-6, false, 4), (1e6, 1e-9, false, 7), (1e6, 1e-9, true, 4),
                         (1e6, 1e-6, false, 5), (1e6, 1e-6, true, 4)]
const LQ_TOLD_JACOBIANS = 30
# untold, exact rows, sig 1e-6: one of 200 stalls, at excess 0.23 noise levels at worst
const LQ_UNTOLD_STALLS = 1

@testset "_lm converges at the noise floor of its residual, and stalls off it" begin
    for (w, sig) in [(1.0, 1e-6), (1e6, 1e-9), (1e6, 1e-6)]
        runs = [lq_noisy(seed, sig; w) for seed in 1:200]
        @test all(r -> r[1].status === :converged, runs)
        @test maximum(last, runs) <= LQ_NOISE_EXCESS
    end
    # a central Jacobian off by a third stalls where no noise explains it
    @test count(seed -> lq_noisy(seed, 0.0; errc = 0.3)[1].status === :stalled, 1:20) ==
          LQ_WRONG_STALLS
end

@testset "_lm told r's noise converges at the floor under exact rows as without them" begin
    # untold under exact rows: all and 199 of 200 converge (18 and 26 stalled on corrections)
    for sig in (1e-9, 1e-6)
        runs = [lq_noisy(seed, sig; w = 1e6, exact = true) for seed in 1:200]
        @test count(r -> r[1].status !== :converged, runs) <= LQ_UNTOLD_STALLS
        @test maximum(last, runs) <= LQ_NOISE_EXCESS
    end
    for (w, sig, exact, med) in LQ_TOLD_MEDIANS
        runs = [lq_noisy(seed, sig; w, exact, told = true) for seed in 1:200]
        @test all(r -> r[1].status === :converged, runs)
        @test maximum(last, runs) <= LQ_TOLD_EXCESS
        its = sort([r[1].iterations for r in runs])
        @test its[100] <= med && its[end] <= LQ_TOLD_JACOBIANS
    end
    @test_throws ArgumentError _lm([0.0], q -> (q, true, nothing), (q, aux, c) -> ones(1, 1),
                                   lq_keep; G = zeros(0, 1), h = Float64[],
                                   ctl = lq_ctl(noise = [1.0, 1.0]))
end

# hiss measured at 1.006 of the changes' root mean square, the worst case Σ 2|r|d at 7.3
const LQ_HISS_RMS = 0.1

@testset "_lm_hiss: the typical noise in ‖r‖² of an sd per row" begin
    rng = MersenneTwister(4)
    r, d = randn(rng, 100), 1e-3 .* rand(rng, 100)
    ch = [sum(abs2, r .+ d .* randn(rng, 100)) - sum(abs2, r) for _ in 1:4000]
    @test abs(_lm_hiss(r, d) / sqrt(sum(abs2, ch) / length(ch)) - 1) < LQ_HISS_RMS
end

"LM on a linear LSQ told noise sig, its forward J off by errf: the run, and p's error."
function lq_bias(seed, sig, errf, tol)
    rng = MersenneTwister(seed)
    A, b = randn(rng, 8, 3), 3 .* randn(rng, 8)
    Af = A .* (1 .+ errf .* randn(rng, 8, 3))
    noise(q) = sig .* randn(MersenneTwister(hash(q)), 8)
    res = _lm(zeros(3), q -> (A * q .- b .+ noise(q), true, nothing), (q, aux, c) -> c ? A : Af,
              lq_keep; G = zeros(0, 3), h = Float64[], ctl = lq_ctl(; tol, noise = fill(sig, 8)))
    return res, maximum(abs, res.p .- A \ b)
end

# worst error 1.2e-6 at the noise (1.3e-3 unstepped), 6.1e-9 at tol 1e-4 (2.5e-5 unstepped)
const LQ_BIAS_CENTRAL, LQ_BIAS_FORWARD = 3e-6, 2e-8

@testset "_lm told r's noise ends on blind GN steps, forward then central" begin
    @test maximum(s -> lq_bias(s, 1e-6, 0.05, 1e-10)[2], 1:100) <= LQ_BIAS_CENTRAL
    @test maximum(s -> lq_bias(s, 1e-12, 1e-9, 1e-4)[2], 1:100) <= LQ_BIAS_FORWARD
    # a forward step that loses past the noise is not kept: told 1e-6, from q = 1 + 8e-6
    res = _lm([1 + 8e-6], q -> ([q[1] - 1, 0.0], true, nothing),
              (q, aux, c) -> c ? [1.0; 0.0;;] : [-1.0; 1.0;;], lq_keep; G = zeros(0, 1),
              h = Float64[], ctl = lq_ctl(noise = [1e-6, 1e-6]))
    @test !res.trace.accepted[1] && res.trace.objective[1] > 8e-6^2
    @test abs(res.p[1] - 1) <= 1e-15 && res.iterations == 3
    # a central one that loses: GN misses r₂'s curvature, 101 times too long (loss 1.0e-4)
    r0 = [1e-5, 1 + 50 * 1e-10]
    res = _lm([1e-5], q -> ([q[1], 1 + 50 * q[1]^2], true, nothing),
              (q, aux, c) -> [1.0; 100 * q[1];;], lq_keep; G = zeros(0, 1), h = Float64[],
              ctl = lq_ctl(central = true, noise = [1e-6, 1e-6]))
    cap = dot(r0, r0) + NOISE_GAIN * _lm_hiss(r0, [1e-6, 1e-6])
    # J there judges it: LM goes on, back within the noise (1.1e-6 above the start, cap 8e-6)
    @test res.trace.lambda[1] == 0 && res.trace.objective[1] > cap && res.iterations > 1
    @test dot(res.r, res.r) <= cap
end

"LM, central, on r = [q, 1 + c q²] from u0, told 1e-6 per row; runs fail below q = fail."
function lq_curved(c, u0; fail = -Inf)
    return _lm([u0], q -> ([q[1], 1 + c * q[1]^2], q[1] > fail, nothing),
               (q, aux, cen) -> [1.0; 2c * q[1];;], lq_keep; G = zeros(0, 1), h = Float64[],
               ctl = lq_ctl(central = true, noise = [1e-6, 1e-6]))
end

@testset "_lm told: a stall where J held and no run failed is a noise end" begin
    # GN misses r₂'s curvature; each start lies within 4·hiss (8e-6) of the minimum at 0
    for (c, u0) in ((50.0, 1e-5), (5.0, 1e-4), (2.0, 3e-4), (20.0, 3e-5), (2.0, 1e-3))
        res = lq_curved(c, u0)
        @test res.status === :converged && dot(res.r, res.r) - 1 <= 8e-6
    end
    @test lq_curved(2.0, 1e-2).status === :converged
    # the long trials fail: a stall beside failing runs stays one
    @test lq_curved(2.0, 1e-3; fail = -2e-3).status === :stalled
    # J of the wrong sign holds at no length: told, the stall stays
    res = _lm([0.0], q -> ([q[1]^3 + q[1] - 2], true, nothing), (q, aux, c) -> [-3q[1]^2 - 1;;],
              lq_keep; G = zeros(0, 1), h = Float64[],
              ctl = lq_ctl(central = true, lambda_max = 1.0, noise = [1e-6]))
    @test res.status === :stalled
end

"LM, central, on q³ + q = 2 from 0: noise sig·hash(q, seed) past q = far; runs fail in (0, gap)."
function lq_cubic1(seed; sig = 0.0, gap = 0.0, far = -Inf, sign = 1, lambda_max = 1e16)
    noise(q) = q > far ? sig * (2 * rand(MersenneTwister(hash((q, seed)))) - 1) : 0.0
    res = q -> ([q[1]^3 + q[1] - 2 + noise(q[1])], !(0 < q[1] < gap), nothing)
    return _lm([0.0], res, (q, aux, c) -> [sign * (3q[1]^2 + 1);;], lq_keep; G = zeros(0, 1),
               h = Float64[], ctl = lq_ctl(; max_iter = 100, tol = 1e-10, central = true,
                                           lambda_max))
end

@testset "_lm reads noise only where it holds as the step shrinks" begin
    # the first trial, at 2, is worse; shorter ones fall in the gap and fail: no noise there
    res = lq_cubic1(1; gap = 1.5)
    @test res.status === :stalled && res.p == [0.0]
    # noise on the long trials only: the failures after them clear it
    @test all(seed -> lq_cubic1(seed; gap = 1.5, far = 1.5, sig = 1.0).status === :stalled, 1:20)
    # a Jacobian of the wrong sign: the unpredicted r falls with the step, so no noise
    @test lq_cubic1(1; sign = -1, lambda_max = 1.0).status === :stalled
    # nor where 2tanh(a q) = b saturates on the long trials a lambda_max leaves (12 if 0.9)
    for lambda_max in (1.0, 3.0, 10.0, 100.0, 1e4), a in (0.5, 1, 2, 4), b in (0.5, 1, 1.5)
        res = _lm([0.0], q -> ([2tanh(a * q[1]) - b], true, nothing),
                  (q, aux, c) -> [-2a * (1 - tanh(a * q[1])^2);;], lq_keep; G = zeros(0, 1),
                  h = Float64[], ctl = lq_ctl(; central = true, lambda_max))
        @test res.status === :stalled
    end
    for sig in (1e-9, 1e-6)
        runs = [lq_cubic1(seed; sig) for seed in 1:100]
        @test all(r -> r.status === :converged && abs(r.p[1] - 1) <= sig, runs)
    end
end

"LM on the exponential through `data` with the first two rows weighing w, from p0, and its kkt."
function lq_expfit(data; w = 1.0, h = LQ_H, p0 = [1.0, -0.2, 0.0])
    W = [i <= 2 ? w : 1.0 for i in eachindex(LQ_T)]
    res = _lm(p0, p -> (W .* (lq_exp(p) - data), true, nothing), (p, aux, c) -> W .* lq_expJ(p),
              lq_keep; G = LQ_G, h, ctl = lq_ctl())
    return res, _lm_kkt(W .* lq_expJ(p0), W .* (lq_exp(p0) - data), LQ_G, h, p0)[3]
end

# opt measured: 0.10 at a zero residual (rounding), 9e-8 and 4e-6 at fits, 0.91 off them
const LQ_OPT_ZERO, LQ_OPT_FIT, LQ_OPT_HEAVY, LQ_OPT_START = 0.2, 1e-7, 1e-5, 0.5

@testset "_lm's opt: the gradient's angle to each column, multipliers taken off" begin
    data = lq_exp(LQ_PSTAR)
    off = data .+ 0.1 .* sin.(eachindex(LQ_T))
    exact, start = lq_expfit(data)
    @test norm(exact.r) <= 1e-13 && exact.opt <= LQ_OPT_ZERO
    @test _lm_kkt(lq_expJ(LQ_PSTAR), zeros(length(LQ_T)), LQ_G, LQ_H, LQ_PSTAR)[3] == 0
    free, = lq_expfit(off)
    bound, = lq_expfit(off; h = [1.5; LQ_H[2:end]])
    @test bound.mu[1] > 0 && max(free.opt, bound.opt) <= LQ_OPT_FIT
    @test start >= LQ_OPT_START && lq_expfit(off; w = 1e6)[2] >= LQ_OPT_START
    for w in (1.0, 1e6)
        runs = [lq_random(seed; w)[3] for seed in 1:150]
        @test maximum(r -> r.opt, runs) <= (w == 1 ? LQ_OPT_FIT : LQ_OPT_HEAVY)
    end
end

"LM on the exponential, two random rows weighing 1e6 and marked exact; Jacobians off by err."
function lq_heavyexp(seed; err = 0.0, ex = :weighted)
    rng = MersenneTwister(seed)
    ps = LQ_PSTAR .+ 0.3 .* randn(rng, 3)
    data = lq_exp(ps) .+ 0.05 .* randn(rng, length(LQ_T))
    E = sort(randperm(rng, length(LQ_T))[1:2])
    W = [i in E ? 1e6 : 1.0 for i in eachindex(LQ_T)]
    p0 = ps .+ 0.5 .* randn(rng, 3)
    Em = 1 .+ err .* randn(rng, length(LQ_T), 3)
    jac = (p, aux, c) -> W .* lq_expJ(p) .* (c ? 1.0 : Em)
    return _lm(p0, p -> (W .* (lq_exp(p) - data), true, nothing), jac, lq_keep; G = LQ_G,
               h = LQ_H, ctl = lq_ctl(max_iter = 100, tol = 1e-10, exact = E, exact_rows = ex))
end

"LM on the map's shape: exp(a p) = t on a third as many rows as p, a prior off them, bounds."
function lq_realmap(seed; err = 0.0, ex = :weighted)
    rng = MersenneTwister(seed)
    n = rand(rng, 6:12)
    me = round(Int, n / 3)
    a, pt = 0.5 .* randn(rng, me, n), 2 .* rand(rng, n) .- 1
    t, pp = exp.(a * pt), pt .+ 0.5 .* randn(rng, n)
    In = Matrix(1.0I, n, n)
    bnd = findall(rand(rng, n) .< 1 / 3)
    G, h = [In[bnd, :]; -In[bnd, :]], fill(1.2, 2length(bnd))
    Em = 1 .+ err .* randn(rng, me + n, n)
    jac = (p, aux, c) -> [1e6 .* (exp.(a * p) ./ t) .* a; In] .* (c ? 1.0 : Em)
    res = q -> ([1e6 .* (exp.(a * q) .- t) ./ t; q .- pp], true, nothing)
    return _lm(_lsi(In, -pp, G, h).x, res, jac, lq_keep; G, h,
               ctl = lq_ctl(max_iter = 100, tol = 1e-10, exact = 1:me, exact_rows = ex))
end

# measured: exponential 400, 400, 399 converge, median 9 to 13; map worst 45, median 10
const LQ_EXP_MISSES, LQ_EXP_MEDIAN, LQ_MAP_JACOBIANS, LQ_MAP_MEDIAN = 2, 15, 50, 12

@testset "_lm under ctl.exact: no crawl along the heavy rows' manifold" begin
    for err in (0.0, 1e-5, 1e-3)
        runs = [lq_heavyexp(seed; err) for seed in 1:400]
        @test count(r -> r.status !== :converged, runs) <= (err < 1e-3 ? 0 : LQ_EXP_MISSES)
        @test sort([r.iterations for r in runs])[200] <= LQ_EXP_MEDIAN
        maps = [lq_realmap(seed; err) for seed in 1:400]
        @test all(r -> r.status === :converged, maps)
        @test maximum(r -> r.iterations, maps) <= LQ_MAP_JACOBIANS
        @test sort([r.iterations for r in maps])[200] <= LQ_MAP_MEDIAN
    end
end

"Linear LM with heavy rows marked exact that conflict, or want p₁ past its bound, by kind."
function lq_exactlin(seed, kind; err = 0.0, ex = :weighted)
    rng = MersenneTwister(seed)
    n = kind === :many ? 2 : rand(rng, 3:5)
    A, b = randn(rng, n + 4, n), 3 .* randn(rng, n + 4)
    a = randn(rng, n)
    Ae, be = kind === :conflict ? ([a'; a'], [1.0, 2.0]) :
             kind === :bound ? ([1.0 zeros(1, n - 1)], [2.0]) : (randn(rng, 3, n), randn(rng, 3))
    Aw, bw = [A; 1e6 .* Ae], [b; 1e6 .* be]
    G, h = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n)], ones(2n)
    Af = Aw .* (1 .+ err .* randn(rng, size(Aw)...))
    res = _lm(zeros(n), q -> (Aw * q - bw, true, nothing), (q, aux, c) -> c ? Aw : Af, lq_keep;
              G, h, ctl = lq_ctl(max_iter = 100, tol = 1e-10, exact = n + 4 .+ eachindex(be),
                                 exact_rows = ex))
    f(q) = sum(abs2, Aw * q - bw)
    # the exact rows' combination against the independent solve's and their own least squares
    xs, ls = _lsi(Aw, -bw, G, h).x, Ae \ be
    return res, norm(Ae * (res.p - xs), Inf), (f(res.p) - f(xs)) / f(xs),
           all(abs.(ls) .<= 1) ? norm(Ae * (res.p - ls), Inf) : NaN
end

# measured 1.7e-7 and 9e-15: rounding of ‖r‖² near 1e12 resolves exact rows to about 1e-7
const LQ_COMPROMISE_ROWS, LQ_COMPROMISE_GAIN = 1e-6, 1e-14

@testset "_lm under ctl.exact ends at the weighted compromise where exact rows cannot hold" begin
    for kind in (:conflict, :bound, :many), err in (0.0, 1e-5)
        runs = [lq_exactlin(seed, kind; err) for seed in 1:40]
        @test all(r -> r[1].status === :converged, runs)
        @test maximum(r -> r[2], runs) <= LQ_COMPROMISE_ROWS
        @test maximum(r -> abs(r[3]), runs) <= LQ_COMPROMISE_GAIN
    end
    # an exact row past its bound leaves the bound active, with its multiplier
    bound, = lq_exactlin(1, :bound)
    @test bound.p[1] ≈ 1 && bound.mu[1] > 0
    for E in ([1, 1], [2])
        @test_throws ArgumentError _lm([0.0], q -> (q, true, nothing), (q, aux, c) -> ones(1, 1),
                                       lq_keep; G = zeros(0, 1), h = Float64[],
                                       ctl = lq_ctl(exact = E))
    end
    # unit weights mark no row: an empty ctl.exact is the loop without it, bit for bit
    a, b = lq_random(17; err = 1e-4)[3], lq_random(17; err = 1e-4, exact = true)[3]
    @test a.p == b.p && a.trace == b.trace
end

"LM on p³ + p = 2 in two parameters and their sum, exact at 1e6; a prior at 1e-3."
function lq_cubic(; radius = Inf, ex = :weighted)
    res = q -> ([1e6 .* (q .^ 3 .+ q .- 2); 1e6 * (sum(q .^ 3 .+ q) - 4); 1e-3 .* (q .- 0.5)],
                maximum(abs, q) <= radius, nothing)
    jac = (q, aux, c) -> [1e6 .* Diagonal(3 .* q .^ 2 .+ 1); 1e6 .* (3 .* q' .^ 2 .+ 1);
                          1e-3 .* Matrix(1.0I, 2, 2)]
    return _lm(zeros(2), res, jac, lq_keep; G = zeros(0, 2), h = Float64[],
               ctl = lq_ctl(max_iter = 100, tol = 1e-10, exact = 1:3, exact_rows = ex))
end

@testset "_lm under as many exact rows as parameters shortens a rejected step" begin
    # the first step reaches p = 2 (past the radius, or worse); prior-scale damping needs λ ~ 1e18
    for radius in (1.5, Inf)
        res = lq_cubic(; radius)
        @test res.status === :converged && norm(res.p .- 1, Inf) <= 1e-9
        @test !res.trace.accepted[1] && res.trace.step[2] < res.trace.step[1]
    end
end

"Exact rows on pairs (a, b) alike but for 1e-6 C b, curved in a + b, a prior; runs fail off 0.05."
function lq_near(seed; kgen = true, err = 0.0, ex = :weighted)
    rng = MersenneTwister(seed)
    m = rand(rng, 2:4)
    n = 2m
    k = kgen ? n + rand(rng, 0:3) : rand(rng, (m + 1):(n - 1))
    A, B, C = randn(rng, k, m), randn(rng, k, m), randn(rng, k, m)
    f(p) = (z = p[1:m] .+ p[(m + 1):n]; A * z .+ 1e-6 .* (C * p[(m + 1):n]) .+ (B * z) .^ 2)
    Jf(p) = (z = p[1:m] .+ p[(m + 1):n]; K = A .+ 2 .* (B * z) .* B; [K K .+ 1e-6 .* C])
    t = f(0.004 .* randn(rng, n))
    Em = 1 .+ err .* randn(rng, k + n, n)
    jac = (q, aux, c) -> [1e6 .* Jf(q); Matrix(0.1I, n, n)] .* (c ? 1.0 : Em)
    res = q -> ([1e6 .* (f(q) .- t); q ./ 10], maximum(abs, q) <= 0.05, nothing)
    out = _lm(zeros(n), res, jac, lq_keep; G = zeros(0, n), h = Float64[],
              ctl = lq_ctl(max_iter = 100, tol = 1e-10, lambda_max = 1e6, exact = 1:k,
                           exact_rows = ex))
    return out, maximum(abs, f(out.p) .- t) / maximum(abs, t)
end

# measured: all 800 met, median 6 to 9, at most 3 of 200 unconverged; under Ĵ_E alone 1 to 26 met
const LQ_NEAR_MEDIAN, LQ_NEAR_STALLS = 10, 6

@testset "_lm under ctl.exact bounds the step along weak directions of the exact rows" begin
    for kgen in (true, false), err in (0.0, 1e-4)
        runs = [lq_near(seed; kgen, err) for seed in 1:200]
        @test all(r -> r[2] <= 1e-6, runs)
        @test sort([r[1].iterations for r in runs])[100] <= LQ_NEAR_MEDIAN
        @test count(r -> r[1].status !== :converged, runs) <= LQ_NEAR_STALLS
    end
end

"Exact rows on columns 1 and 2 alike but for 1e-3, curved, fewer than the parameters; a prior."
function lq_collinear(seed; err = 0.0, ex = :weighted)
    rng = MersenneTwister(seed)
    n = rand(rng, 4:8)
    k = n - rand(rng, 1:2)
    A, B = randn(rng, k, n), randn(rng, k, n)
    A[:, 2] = A[:, 1] .+ 1e-3 .* randn(rng, k)
    f(p) = A * p .+ (B * p) .^ 2
    t = f(0.004 .* randn(rng, n))
    Em = 1 .+ err .* randn(rng, k + n, n)
    jac = (q, aux, c) -> [1e6 .* (A .+ 2 .* (B * q) .* B); Matrix(0.1I, n, n)] .* (c ? 1.0 : Em)
    res = q -> ([1e6 .* (f(q) .- t); q ./ 10], maximum(abs, q) <= 0.05, nothing)
    out = _lm(zeros(n), res, jac, lq_keep; G = zeros(0, n), h = Float64[],
              ctl = lq_ctl(max_iter = 100, tol = 1e-10, lambda_max = 1e6, exact = 1:k,
                           exact_rows = ex))
    return out, maximum(abs, f(out.p) .- t) / maximum(abs, t)
end

# measured: medians 7 and 11, worst 22 and 28 (seeds 11 and 76); seed 116 takes 8 and 13
const LQ_COLLINEAR_MEDIANS, LQ_COLLINEAR_JACOBIANS = (7, 11), 90

@testset "_lm under fewer exact rows than parameters, two columns nearly alike" begin
    for (err, med) in zip((0.0, 1e-4), LQ_COLLINEAR_MEDIANS)
        runs = [lq_collinear(seed; err) for seed in 1:200]
        @test all(r -> r[1].status === :converged && r[2] <= 1e-6, runs)
        its = sort([r[1].iterations for r in runs])
        @test its[100] <= med && its[end] <= LQ_COLLINEAR_JACOBIANS
    end
end

"Rows J, r with E exact: the least ‖J_L x + r_L‖² + x′Cx with J_E x = −r_E."
function lq_held(J, r, E, L, C)
    x0, Z = -pinv(J[E, :]) * r[E], nullspace(J[E, :])
    H = Z' * (J[L, :]' * J[L, :] .+ C) * Z
    return x0 .- Z * (H \ (Z' * (J[L, :]' * (r[L] .+ J[L, :] * x0) .+ C * x0)))
end

@testset "_lm_cstep holds the exact rows and steps on their null space by the light rows" begin
    rng = MersenneTwister(5)
    J, r, E, L = randn(rng, 8, 5), randn(rng, 8), [1, 2], 3:8
    Dd, G0, g0 = 1 .+ rand(rng, 5), zeros(0, 5), Float64[]
    for C in (zeros(5, 5), (B = randn(rng, 5, 5); B' * B))
        x, pred, k = _lm_cstep(J, r, Dd, 1e-14, G0, g0, E, L, C)
        @test norm(J[E, :] * x .+ r[E]) <= 1e-12 * norm(r[E])
        @test norm(x .- lq_held(J, r, E, L, C)) <= 1e-9 * norm(x)
        @test k ≈ dot(x, C * x) && pred ≈ -(2 * dot(r, J * x) + sum(abs2, J * x) + k)
    end
    # curvature that leaves the reduced model not convex is dropped
    x0 = _lm_cstep(J, r, Dd, 1e-14, G0, g0, E, L, zeros(5, 5))
    xn = _lm_cstep(J, r, Dd, 1e-14, G0, g0, E, L, -1e3 .* Matrix(1.0I, 5, 5))
    @test xn[3] == 0 && xn[1] == x0[1]
    # a bound on the null space holds, the exact rows still met
    G, g = [0.0 0 0 0 1], [0.5 * lq_held(J, r, E, L, zeros(5, 5))[5]]
    G, g = g[1] < 0 ? (-G, -g) : (G, g)
    xb = _lm_cstep(J, r, Dd, 1e-14, G, g, E, L, zeros(5, 5))[1]
    @test G * xb <= g .+ 1e-12 && norm(J[E, :] * xb .+ r[E]) <= 1e-12 * norm(r[E])
end

@testset "_lm_sr1 meets its secant, and skips a pair whose miss is normal to its step" begin
    rng = MersenneTwister(6)
    C, s, y = (B = randn(rng, 4, 4); B + B'), randn(rng, 4), randn(rng, 4)
    C1 = _lm_sr1(C, s, y)
    @test C1 * s ≈ y && C1 == C1'
    v = nullspace(s')[:, 1]
    @test _lm_sr1(C, s, C * s .+ v) === C
end

# measured: collinear medians and worst (seed 116 takes 7 and 10)
const LQ_HELD_COLLINEAR = ((7, 13), (9, 16))
# measured: near medians 5 and 8, worst 9 and 12; exponential and map medians, map worst 22
const LQ_HELD_NEAR, LQ_HELD_EXP, LQ_HELD_MAP = (5, 8, 12), (8, 10, 12), (7, 8, 9, 22)
# measured: exact rows 2.4e-11 off the weighted fit, 5.5e-16 off their least squares
const LQ_HELD_ROWS, LQ_HELD_LS = 1e-10, 1e-15

@testset "_lm holding exact rows as equalities: met to rounding, no more Jacobians" begin
    for (err, (med, worst)) in zip((0.0, 1e-4), LQ_HELD_COLLINEAR)
        runs = [lq_collinear(seed; err, ex = :constrained) for seed in 1:200]
        @test all(r -> r[1].status === :converged && r[2] <= 1e-6, runs)
        its = sort([r[1].iterations for r in runs])
        @test its[100] <= med && its[end] <= worst
    end
    for kgen in (true, false), err in (0.0, 1e-4)
        runs = [lq_near(seed; kgen, err, ex = :constrained) for seed in 1:200]
        @test all(r -> r[1].status === :converged && r[2] <= 1e-6, runs)
        its = sort([r[1].iterations for r in runs])
        @test its[100] <= (err == 0 ? LQ_HELD_NEAR[1] : LQ_HELD_NEAR[2]) &&
              its[end] <= LQ_HELD_NEAR[3]
    end
    for (err, me, mm) in zip((0.0, 1e-5, 1e-3), LQ_HELD_EXP, LQ_HELD_MAP)
        runs = [lq_heavyexp(seed; err, ex = :constrained) for seed in 1:400]
        @test count(r -> r.status !== :converged, runs) <= (err < 1e-3 ? 0 : 1)
        @test sort([r.iterations for r in runs])[200] <= me
        maps = [lq_realmap(seed; err, ex = :constrained) for seed in 1:400]
        @test all(r -> r.status === :converged, maps)
        @test sort([r.iterations for r in maps])[200] <= mm
        @test maximum(r -> r.iterations, maps) <= LQ_HELD_MAP[4]
    end
    for kind in (:conflict, :bound, :many)
        runs = [lq_exactlin(seed, kind; ex = :constrained) for seed in 1:40]
        @test all(r -> r[1].status === :converged, runs)
        @test maximum(r -> r[2], runs) <= LQ_HELD_ROWS
        # three exact rows on two parameters, inside the box: their least squares to rounding
        kind === :many && @test maximum(filter(!isnan, last.(runs))) <= LQ_HELD_LS
        @test maximum(r -> abs(r[3]), runs) <= LQ_COMPROMISE_GAIN
    end
    for err in (0.0, 1e-5, 1e-3)
        runs = [lq_random(seed; w = 1e6, err, exact = true, ex = :constrained) for seed in 1:60]
        @test all(first, runs) && maximum(r -> r[2], runs) <= 1e-6
    end
    for sig in (1e-9, 1e-6)
        runs = [lq_noisy(seed, sig; w = 1e6, exact = true, ex = :constrained) for seed in 1:200]
        @test all(r -> r[1].status === :converged, runs)
        @test maximum(last, runs) <= LQ_NOISE_EXCESS
        runs = [lq_noisy(seed, sig; w = 1e6, exact = true, told = true, ex = :constrained)
                for seed in 1:200]
        @test all(r -> r[1].status === :converged, runs)
        @test maximum(last, runs) <= LQ_TOLD_EXCESS
    end
    for radius in (1.5, Inf)
        res = lq_cubic(; radius, ex = :constrained)
        @test res.status === :converged && norm(res.p .- 1, Inf) <= 1e-9
    end
end

@testset "_lm holding exact rows: none marked is the weighted loop bit for bit; its refusal" begin
    a, b = lq_random(17; err = 1e-4)[3], lq_random(17; err = 1e-4, ex = :constrained)[3]
    @test a.p == b.p && a.trace == b.trace
    # on rows weighted 1e6 both reach the independent solve's p
    for seed in 1:20
        _, ea, ra = lq_random(seed; w = 1e6, exact = true)
        _, eb, rb = lq_random(seed; w = 1e6, exact = true, ex = :constrained)
        @test max(ea, eb) <= 1e-6 && norm(ra.p .- rb.p, Inf) <= 2e-6 * max(1, norm(ra.p, Inf))
    end
    @test lq_msg(() -> _lm([0.0], q -> (q, true, nothing), (q, aux, c) -> ones(1, 1), lq_keep;
                           G = zeros(0, 1), h = Float64[],
                           ctl = lq_ctl(exact = [1], exact_rows = :held))) ==
          "ArgumentError: _lm needs ctl.exact_rows to be :weighted or :constrained"
end

@testset "_lm rejects trials that fail and still converges" begin
    res = _lm([-2.0], p -> ([exp(p[1]) - exp(0.5)], p[1] < 3, nothing),
              (p, aux, c) -> fill(exp(p[1]), 1, 1), lq_keep; G = zeros(0, 1), h = Float64[],
              ctl = lq_ctl(lambda0 = 1e-9))
    @test res.status === :converged && abs(res.p[1] - 0.5) <= 1e-14
    @test any(isnan, res.trace.objective) && !any(res.trace.accepted[isnan.(res.trace.objective)])
end

@testset "_lm: every status, and its refusals" begin
    data = lq_exp(LQ_PSTAR)
    f = p -> (lq_exp(p) - data, true, nothing)
    jac = (p, aux, c) -> lq_expJ(p)
    res = _lm([1.0, -0.2, 0.0], f, jac, lq_keep; G = LQ_G, h = LQ_H,
              ctl = lq_ctl(max_iter = 2, central = true))
    @test res.status === :max_iter && res.iterations == 2 && norm(res.p - LQ_PSTAR) > 1e-3
    p0 = [1.0, -0.2, 0.0]
    res = _lm(p0, p -> (lq_exp(p) - data, p == p0, nothing), jac, lq_keep; G = LQ_G, h = LQ_H,
              ctl = lq_ctl(lambda_max = 1e3))
    @test res.status === :stalled && res.p == p0 && !any(res.trace.accepted)
    @test res.trace.lambda[end] <= 1e3 && all(isnan, res.trace.objective)
    @test lq_msg(() -> _lm([20.0, 0, 0], f, jac, lq_keep; G = LQ_G, h = LQ_H, ctl = lq_ctl())) ==
          "ArgumentError: _lm needs a start that satisfies G p ≤ h; project it with _lsi"
    @test lq_msg(() -> _lm(p0, p -> (data, false, nothing), jac, lq_keep; G = LQ_G, h = LQ_H,
                           ctl = lq_ctl())) ==
          "ArgumentError: _lm needs a start whose residual is ok"
end

"A cap min(a′q, c) (max if floor) less t, rows M q − b, prior q/sd, noise sig; pieces by h."
function lq_capped(a, c, t, M, b, sd; floor = false, sig = 0.0, seed = 0, swap = false, h = 1e-5,
                   gap = false, curve = 0.0, ell = 1e-4, held = false, gapnoise = 0.0)
    n, jp = length(a), Ref{Any}(nothing)
    on(q) = floor ? a' * q < c : a' * q > c
    nz(q) = sig .* (2 .* rand(MersenneTwister(hash((q, seed))), length(b) + n + 1) .- 1)
    # the free piece bent by curve near the surface, its bend bounded by ell
    bend(z) = curve * ell^2 * (z / ell)^2 / (1 + (z / ell)^2)
    slope(z) = 1 + curve * 2z / (1 + (z / ell)^2)^2
    u(q) = on(q) ? c : curve == 0 ? a' * q : a' * q + bend(a' * q - c)
    res = q -> ([u(q) - t; M * q .- b; q ./ sd] .+ nz(q), true, on(q))
    JA, JB = [zeros(1, n); M; Matrix(I, n, n) ./ sd], [a'; M; Matrix(I, n, n) ./ sd]
    J1(q) = on(q) ? JA : curve == 0 ? JB : [slope(a' * q - c) * a'; JB[2:end, :]]
    # held: pieces only where the last central Jacobian was taken, as the fit's
    jac = (q, aux, cen) -> (cen && (jp[] = copy(q)); J1(q))
    # a run of step h crosses the surface: forward into A where a's sign says so
    s = floor ? -1 : 1
    side(q) = [abs(a' * q - c) <= abs(a[j]) * h ? s * Int(sign(a[j])) : 0 for j in 1:n]
    # each crossing column's distance to the surface, where asked; bent, two runs' line past it
    function cut(q, j)
        e = h * sign((c - a' * q) * a[j])
        x1, x2 = [i == j ? q[i] + e : q[i] for i in 1:n], [i == j ? q[i] + 2e : q[i] for i in 1:n]
        s0, s1 = on(q) ? 0.0 : slope(a' * q - c) * a[j], (u(x2) - u(x1)) / e
        return (u(x1) - s1 * e - u(q)) / (s0 - s1)
    end
    gn(q) = gapnoise == 0 ? 0.0 : gapnoise * randn(MersenneTwister(hash((q, seed, :gap))))
    dist(q, j) = (curve == 0 ? (c - a' * q) / a[j] : cut(q, j)) + gn(q)
    far(q) = gap ? (; gap = [k != 0 ? dist(q, j) : NaN for (j, k) in enumerate(side(q))]) : (;)
    # exact slopes: with one crossed run per column 34 of 100 oblique fits crawled to max_iter
    pieces = (q, aux, J) -> all(==(0), side(q)) || held && q != jp[] ? nothing : swap ?
                            (; JA = JB, JB = JA, side = -side(q), far(q)...) :
                            (; JA, JB, side = side(q), far(q)...)
    # the minimiser: the better of each piece's on its closed side
    pmin(G, g) = minimum([(sum(abs2, Mp * x .+ cp), x) for (Mp, cp, o) in
                          ((JA, [c - t; -b; zeros(n)], -s), (JB, [-t; -b; zeros(n)], s))
                          for x in [_lsi(Mp, cp, [G; o .* a'], [g; o * c]).x]])
    return res, jac, pieces, pmin
end

lq_kinkctl(pieces; kw...) = lq_ctl(; max_iter = 100, tol = 1e-8, lambda_max = 1e6,
                                   (pieces === nothing ? (;) : (; pieces))..., kw...)

"The capped fit of a seed whose minimiser is on the surface; told noise sig; pieces or not."
function lq_oblique(seed; floor = false, sig = 0.0, pieces = true, crossed = false, gap = false,
                    slope = 0.0, curve = 0.0, held = false, bisect = false, ahead = (;))
    rng = MersenneTwister(seed)
    n, m = rand(rng, 2:5), rand(rng, 1:4)
    a, M, b, sd = randn(rng, n), randn(rng, m, n), randn(rng, m), 1 + 2rand(rng)
    s, In = floor ? -1 : 1, Matrix(I, n, n) ./ sd
    # A's minimiser on B's side, B's (moving with t) on A's
    c = a' * ([M; In] \ [b; zeros(n)]) + s * (0.1 + rand(rng))
    q0, q1 = [a'; M; In] \ [0; b; zeros(n)], [a'; M; In] \ [1; b; zeros(n)]
    t = (c + s * (0.1 + rand(rng)) - a' * q0) / (a' * (q1 - q0))
    G, g = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n)], fill(50.0, 2n)
    res, jac, pc, pmin = lq_capped(a, c, t, M, b, sd; floor, sig, seed, gap, curve, held)
    calls, last, nr, offered = Ref(0), Ref{Any}(nothing), MersenneTwister(seed + 7777), Ref(false)
    # slopes off by slope times the column's norm per entry, told as each column's ε
    off(J) = J .+ slope .* [norm(J[:, j]) for j in 1:n]' .* randn(nr, size(J)...)
    ε = slope * sqrt(m + n + 1)
    pf = (q, aux, J) -> (k = pc(q, aux, J); slope == 0 || k === nothing ? k :
                         merge(k, (; JA = off(k.JA), JB = off(k.JB), noise = ε)))
    ctl = lq_kinkctl(pieces ? (q, aux, J) -> (calls[] += 1; last[] = pf(q, aux, J);
                                               offered[] |= last[] !== nothing; last[]) : nothing;
                     (sig > 0 ? (; noise = fill(sig / sqrt(3), m + n + 1)) : (;))...,
                     (crossed ? (; crossed = !=) : (;))...,
                     (bisect ? (; cross_floor = true) : (;))...)
    out = _lm(zeros(n), q -> (lq_asked(ahead, q); res(q)), jac, lq_keep; G, h = g,
              ctl = lq_with(ctl, ahead))
    fs, xs = pmin(G, g)
    clean = lq_capped(a, c, t, M, b, sd; floor, curve)[1]
    # the excess of the clean ‖r‖² over the minimum, in noise levels where told
    ex = sum(abs2, clean(out.p)[1]) - fs
    return out, norm(out.p - xs, Inf) / max(1, norm(xs, Inf)),
           sig > 0 ? ex / _lm_hiss(clean(xs)[1], fill(sig / sqrt(3), m + n + 1)) : ex / fs, calls[],
           last[] !== nothing && (last[].side .!= 0) == (a .!= 0), abs(a' * out.p - c) / norm(a),
           offered[]
end

# measured: one parameter 1.6e-8 and 1.4e-7 off its kink; oblique p 1.2e-6, ‖r‖² 4.5e-7 off
const LQ_KINK_Q, LQ_KINK_P, LQ_KINK_EXCESS = 3e-7, 2e-6, 1e-6

@testset "_lm: points offered ahead leave its path; steps past the first among those asked" begin
    for (run, k, kws) in ((lq_random, 3, [(; w = 1e6, err = 1e-6, exact = true),
                                          (; w = 1e6, exact = true, ex = :constrained)]),
                          (lq_oblique, 1, [(; crossed = true, bisect = true), (; crossed = true)]))
        for kw in kws
            past = 0
            for seed in 1:20
                a = lq_offer()
                o, z = run(seed; kw..., ahead = a)[k], run(seed; kw...)[k]
                @test o.p == z.p && isequal(o.trace, z.trace) && o.status === z.status
                past += count(q -> q in a.offered && !(q in a.first), a.asked)
            end
            @test past > 0
        end
    end
end

@testset "_lm ends converged on a kink its pieces certify, where it stalled without them" begin
    # min(q, 1) − 2 with a prior: the prior pulls back to the cap
    res, jac, pc, = lq_capped([1.0], 1.0, 2.0, zeros(0, 1), Float64[], 10.0)
    G, g = [1.0; -1.0;;], [10.0, 10.0]
    out = _lm([0.0], res, jac, lq_keep; G, h = g, ctl = lq_kinkctl(pc))
    @test out.status === :converged && abs(out.p[1] - 1) <= LQ_KINK_Q && out.kink.n == [1.0]
    @test out.kink.rank == 0 && all(<=(0), out.kink.gains)
    @test _lm([0.0], res, jac, lq_keep; G, h = g, ctl = lq_kinkctl(nothing)).status === :stalled
    # a penalised |q|: q − 0.5 and |q| + 1, its minimiser at 0
    ab = q -> ([q[1] - 0.5, abs(q[1]) + 1], true, nothing)
    ajac = (q, aux, c) -> [1.0; q[1] > 0 ? 1.0 : -1.0;;]
    apc = (q, aux, J) -> abs(q[1]) <= 1e-5 ? (; JA = [1.0; 1;;], JB = [1.0; -1;;], side = [1]) :
                         nothing
    out = _lm([1.0], ab, ajac, lq_keep; G, h = g, ctl = lq_kinkctl(apc))
    @test out.status === :converged && abs(out.p[1]) <= LQ_KINK_Q && out.kink !== nothing
    @test _lm([1.0], ab, ajac, lq_keep; G, h = g, ctl = lq_kinkctl(nothing)).status === :stalled
    # oblique surfaces in two to five parameters, caps and floors
    for floor in (false, true)
        runs = [lq_oblique(seed; floor) for seed in 1:100]
        @test all(r -> r[1].status === :converged && r[1].kink !== nothing, runs)
        @test maximum(r -> r[2], runs) <= LQ_KINK_P && maximum(r -> r[3], runs) <= LQ_KINK_EXCESS
        @test all(seed -> lq_oblique(seed; floor, pieces = false)[1].status === :stalled, 1:100)
    end
end

@testset "_lm steps on in the piece that gains, along the surface or off it" begin
    # from just inside A on the surface, only B gains: q₁ falls along the bound q₂ ≤ 0
    G, g = [0.0 1; 1 0; -1 0; 0 -1], [0.0, 5, 5, 5]
    for swap in (false, true)
        res, jac, pc, pmin = lq_capped([1.0, 1], 0.0, 0.49, Matrix(1.0I, 2, 2), [-0.5, -0.45], 1e3;
                                       swap)
        out = _lm([1e-12, 0], res, jac, lq_keep; G, h = g, ctl = lq_kinkctl(pc))
        @test out.status === :converged && out.kink === nothing
        @test norm(out.p - pmin(G, g)[2], Inf) <= 1e-8
        @test _lm([1e-12, 0], res, jac, lq_keep; G, h = g,
                  ctl = lq_kinkctl(nothing)).status === :stalled
    end
    # oblique fits: tangential steps on the surface, each fit two or more stalls on the kink
    for floor in (false, true)
        @test all(seed -> lq_oblique(seed; floor)[4] >= 2, 1:100)
    end
end

@testset "_lm: two surfaces, a wrong side or a rank above the noise leave the stall" begin
    # two caps meeting at the minimiser, offered as one surface: JA − JB of rank two
    a1, a2, In = [1.0, 0.3], [0.3, 1.0], Matrix(0.1I, 2, 2)
    res = q -> ([min(a1' * q, 1) - 2; min(a2' * q, 1) - 2; q ./ 10], true, nothing)
    jac = (q, aux, c) -> [a1' * q > 1 ? zeros(1, 2) : a1'; a2' * q > 1 ? zeros(1, 2) : a2'; In]
    JA, JB = [zeros(2, 2); In], [a1'; a2'; In]
    near(q) = min(abs(a1' * q - 1), abs(a2' * q - 1)) <= 1e-5
    G, g = [Matrix(1.0I, 2, 2); -Matrix(1.0I, 2, 2)], fill(10.0, 4)
    pc = (q, aux, J) -> near(q) ? (; JA, JB, side = [1, 1]) : nothing
    out = _lm(zeros(2), res, jac, lq_keep; G, h = g, ctl = lq_kinkctl(pc))
    @test out.status === :stalled && out.kink === nothing && norm(out.p .- 1 / 1.3, Inf) <= 1e-8
    # one cap on q₁ + q₂: crossing columns that disagree on the side, or a side flipped
    res, jac, pc, = lq_capped([1.0, 1], 1.0, 2.0, zeros(0, 2), Float64[], 10.0)
    for flip in ([1, -1], [-1, -1])
        wrong = (q, aux, J) -> (k = pc(q, aux, J);
                                k === nothing ? k : (; k.JA, k.JB, side = flip .* k.side))
        @test _lm(zeros(2), res, jac, lq_keep; G, h = g,
                  ctl = lq_kinkctl(wrong)).status === :stalled
    end
    # A's slopes off by 1e-6: rank one within the columns' noise if told it, else not
    E = 1e-6 .* randn(MersenneTwister(5), 3, 2)
    for (noise, st) in ((nothing, :stalled), (1e-3, :converged))
        off = (q, aux, J) -> (k = pc(q, aux, J); k === nothing ? k :
                              (; JA = k.JA .+ E, k.JB, k.side,
                               (noise === nothing ? (;) : (; noise))...))
        out = _lm(zeros(2), res, jac, lq_keep; G, h = g, ctl = lq_kinkctl(off))
        @test out.status === st
        st === :converged && @test 1e-7 <= out.kink.rank <= 1e-5
    end
end

# told 1e-7, 97 to 99 of 100 certified, each by the noise: median 1.2, worst 15.6 noise levels off
const LQ_KINK_TOLD, LQ_KINK_LEVELS = 95, 20.0

@testset "_lm told r's noise certifies a kink whose pieces gain within it" begin
    for floor in (false, true)
        runs = [lq_oblique(seed; floor, sig = 1e-7) for seed in 1:100]
        kinks = filter(r -> r[1].status === :converged && r[1].kink !== nothing, runs)
        @test length(kinks) >= LQ_KINK_TOLD && maximum(r -> r[3], kinks) <= LQ_KINK_LEVELS
        # every certificate needed the noise: a gain above the rounding floor
        @test all(r -> maximum(r[1].kink.gains) > GAIN_FLOOR * sum(abs2, r[1].r), kinks)
    end
end

# measured: told 1e-6, 6 and 4 ends off a kink (seed 25 28,000 levels) to 0; Jacobians 42 to 25
const LQ_CROSS_TOLD, LQ_CROSS_MEDIANS, LQ_CROSS_CAP = 90, (8, 12), 25

@testset "_lm bisects a crossed bound and ends no stall past it within the noise" begin
    bad = lq_oblique(25; sig = 1e-6)
    @test bad[1].status === :converged && bad[1].kink === nothing && bad[3] > 1e4
    @test lq_oblique(25; sig = 1e-6, crossed = true)[1].kink !== nothing
    # Jacobians: medians 15 and 20 before, at told 1e-6 and noise-free
    for floor in (false, true), (sig, med) in zip((1e-6, 0.0), LQ_CROSS_MEDIANS)
        runs = [lq_oblique(seed; floor, sig, crossed = true) for seed in 1:100]
        @test !any(r -> r[1].status === :converged && r[1].kink === nothing, runs)
        @test count(r -> r[1].kink !== nothing, runs) >= (sig > 0 ? LQ_CROSS_TOLD : 100)
        @test sort([r[1].iterations for r in runs])[50] <= med
    end
    res, jac, pc, = lq_capped([1.0], 1.0, 2.0, zeros(0, 1), Float64[], 10.0)
    out = _lm([0.0], res, jac, lq_keep; G = [1.0; -1.0;;], h = [10.0, 10.0],
              ctl = lq_ctl(; max_iter = 100, tol = 1e-10, pieces = pc, crossed = !=))
    @test out.status === :converged && out.kink !== nothing && out.iterations <= LQ_CROSS_CAP
end

# measured: noise-free excess 3.1e-7 to 1.0e-14; told 1e-8, worst 92 to 3.9 noise levels
const LQ_GAP_EXCESS, LQ_GAP_LEVELS = 2e-14, 5.0

@testset "_lm steps onto the surface its pieces place, and certifies there" begin
    for floor in (false, true), crossed in (false, true)
        runs = [lq_oblique(seed; floor, crossed, gap = true) for seed in 1:100]
        @test all(r -> r[1].kink !== nothing && r[3] <= LQ_GAP_EXCESS, runs)
        # on the surface every column the normal moves crosses on one side
        @test all(r -> r[5], runs)
        told = [lq_oblique(seed; floor, crossed, gap = true, sig = 1e-8) for seed in 1:100]
        @test all(r -> r[1].kink !== nothing && r[3] <= LQ_GAP_LEVELS, told)
    end
    # a gap 1e5 times too long the wrong way: the snap raises ‖r‖², so it is not kept
    res, jac, pc, = lq_capped([1.0], 1.0, 2.0, zeros(0, 1), Float64[], 10.0; gap = true)
    lie = (q, aux, J) -> (k = pc(q, aux, J); k === nothing ? k : merge(k, (; gap = -1e5 .* k.gap)))
    out = _lm([0.0], res, jac, lq_keep; G = [1.0; -1.0;;], h = [10.0, 10.0],
              ctl = lq_ctl(; max_iter = 100, tol = 1e-10, pieces = lie))
    snaps = filter(r -> r.lambda == 0 && isnan(r.gain), out.trace)
    @test nrow(snaps) == 1 && !any(snaps.accepted) && out.kink !== nothing
    @test abs(out.p[1] - 1) <= 4 * eps()
end

# measured at slope noise 1e-3: certified 99 and 98 of 100 (9 before), worst excess 1.1e-4
const LQ_SLOPE_CERT, LQ_SLOPE_EXCESS = 95, 2e-4

@testset "_lm certifies a kink whose pieces' slopes carry told noise" begin
    for floor in (false, true)
        runs = [lq_oblique(seed; floor, slope = 1e-3, crossed = true, gap = true) for seed in 1:100]
        kinks = filter(r -> r[1].kink !== nothing, runs)
        @test length(kinks) >= LQ_SLOPE_CERT && all(r -> r[3] <= LQ_SLOPE_EXCESS, kinks)
    end
end

# measured: 190 of 200 smooth central stalls offered such pieces; 186 to 190 false kinks before
@testset "_lm reports no kink where its pieces differ only within told slope noise" begin
    called = 0
    for seed in 1:100
        rng = MersenneTwister(seed)
        n = rand(rng, 2:5)
        m = n + rand(rng, 2:6)
        A, b = randn(rng, m, n), 3 .* randn(rng, m)
        G, h = [Matrix(1.0I, n, n); -Matrix(1.0I, n, n)], fill(5.0, 2n)
        res = q -> (A * q .- b .+ 1e-6 .* abs.(b) .* (2 .* rand(MersenneTwister(hash(q)), m) .- 1),
                    true, nothing)
        nr, cn = MersenneTwister(seed + 99), [norm(A[:, j]) for j in 1:n]'
        # each column off by exactly ε = 1e-3 of its norm: a bound, as the fit tells it
        off(J) = (E = randn(nr, m, n); J .+ 1e-3 .* E ./ [norm(E[:, j]) for j in 1:n]' .* cn)
        side = [1; zeros(Int, n - 1)]
        pc = (q, aux, J) -> (called += 1; (; JA = off(J), JB = off(J), side, noise = 1e-3))
        run(ctl) = _lm(zeros(n), res, (q, aux, c) -> A, lq_keep; G, h, ctl)
        with = run(lq_ctl(max_iter = 100, tol = 1e-10, central = true, pieces = pc))
        plain = run(lq_ctl(max_iter = 100, tol = 1e-10, central = true))
        @test with.kink === nothing && with.status === plain.status && with.p == plain.p
    end
    @test called >= 90
end

# measured, curve 3000: certified 96 and 100, worst 2.0e-9 off the surface (3.4e-7 without crossed)
const LQ_SNAP_CERT, LQ_SNAP_DIST, LQ_SNAP_EXCESS = 94, 5e-9, 3e-9
# measured unbent: 12,565 and 12,480 evaluations in 100 fits; 13,852 and 14,069 bisecting each
const LQ_SNAP_EVALS = 13_000

@testset "_lm under crossed brackets its snap's surface, and certifies only within it" begin
    for floor in (false, true)
        bent(crossed) = [lq_oblique(s; floor, crossed, gap = true, curve = 3e3) for s in 1:100]
        @test maximum(r -> r[6], bent(false)) > 1e-7
        runs = bent(true)
        kinks = filter(r -> r[1].kink !== nothing, runs)
        @test length(kinks) >= LQ_SNAP_CERT
        @test all(r -> r[6] <= LQ_SNAP_DIST && r[3] <= LQ_SNAP_EXCESS, kinks)
        # the rest stand stalled, the gap they could not close told
        @test all(r -> r[1].kink !== nothing || r[1].status === :stalled && r[1].unreached > 0,
                  runs)
        # a snap past the surface that gains is a step: kept, not bisected
        flat = [lq_oblique(s; floor, crossed = true, gap = true)[1] for s in 1:100]
        @test sum(o -> o.trace.evals[end], flat) <= LQ_SNAP_EVALS
    end
end

# measured: pieces only where a central Jacobian was taken, 20 of 20 1-D fits unrecorded
const LQ_LOST_JACOBIANS = 15
@testset "_lm after a snap its pieces cannot see: a fresh Jacobian, then its record" begin
    res, jac, pc, = lq_capped([1.0], 1.0, 2.0, zeros(0, 1), Float64[], 10.0; gap = true,
                              held = true)
    out = _lm([1.5], res, jac, lq_keep; G = [1.0; -1.0;;], h = [10.0, 10.0],
              ctl = lq_ctl(; max_iter = 100, tol = 1e-10, pieces = pc, crossed = !=))
    @test out.status === :converged && out.kink !== nothing && abs(out.p[1] - 1) <= 1e-12
    # gaps off by 1e-11 at each fresh Jacobian: within fr no snap again; worst 10 Jacobians, 31 else
    for seed in 1:20
        res, jac, pc, = lq_capped([1.0], 1.0, 2.0, zeros(0, 1), Float64[], 10.0; sig = 1e-8, seed,
                                  gap = true, held = true, gapnoise = 1e-11)
        o = _lm([1.5], res, jac, lq_keep; G = [1.0; -1.0;;], h = [10.0, 10.0],
                ctl = lq_ctl(; max_iter = 100, tol = 1e-10, pieces = pc, crossed = !=,
                             noise = fill(1e-8 / sqrt(3), 2)))
        @test o.kink !== nothing && o.iterations <= LQ_LOST_JACOBIANS
    end
    # a kink offered ends certified, stalled with its gap told, or not stalled: never neither
    neither(o) = o.status === :stalled && o.kink === nothing && o.unreached === nothing
    for held in (false, true), crossed in (false, true), gap in (false, true), sig in (0.0, 1e-6)
        runs = [lq_oblique(s; floor, sig, crossed, gap, held)
                for s in 1:100, floor in (false, true)]
        @test !any(r -> r[7] && neither(r[1]), runs)
    end
end

const LQ_BOUNDS2 = [(2, "x", :upper), (2, "y", :upper)]

"Caps min(a_b′q, c_b) on two rows, t past them, a prior q; the corner A′μ, μ > 0, minimises."
function lq_twocap(seed; h = 1e-5)
    rng = MersenneTwister(seed)
    A = randn(rng, 2, 2)
    qs = A' * (0.5 .+ rand(rng, 2))
    c = A * qs
    t = c .+ 3 .+ rand(rng, 2)
    on(q) = A * q .>= c
    res = q -> ([min.(A * q, c) .- t; q], true, on(q))
    Jp(o) = [A .* .!o; Matrix(1.0I, 2, 2)]
    jac = (q, aux, cen) -> Jp(on(q))
    # where a column's run of step h crosses bound b, its side; both: the four pieces
    function pieces(q, aux, J)
        d = c .- A * q
        side = [abs(d[b]) <= abs(A[b, j]) * h ? Int(sign(A[b, j])) : 0 for j in 1:2, b in 1:2]
        gap = [side[j, b] != 0 ? d[b] / A[b, j] : NaN for j in 1:2, b in 1:2]
        sw = [any(!=(0), side[:, b]) for b in 1:2]
        if all(sw)
            om = BitMatrix([(i >> (b - 1)) & 1 == 1 for b in 1:2, i in 0:3])
            return (; Js = [Jp(o) for o in eachcol(om)], on = om, side, gap, home = on(q),
                    noise = 0.0, bound = LQ_BOUNDS2)
        end
        b = findfirst(sw)
        b === nothing && return nothing
        oa, ob = copy(on(q)), copy(on(q))
        oa[b], ob[b] = true, false
        return (; JA = Jp(oa), JB = Jp(ob), side = side[:, b], gap = gap[:, b],
                bound = LQ_BOUNDS2[b])
    end
    return res, jac, pieces, A, c, qs
end

@testset "_lm certifies a corner where two bounds switch, its normals the caps' rows" begin
    G, g = [Matrix(1.0I, 2, 2); -Matrix(1.0I, 2, 2)], fill(50.0, 4)
    for seed in 1:20
        res, jac, pc, A, c, qs = lq_twocap(seed)
        ctl = lq_ctl(; max_iter = 100, tol = 1e-8, lambda_max = 1e6, pieces = pc, crossed = !=)
        out = _lm(qs, res, jac, lq_keep; G, h = g, ctl)
        k = out.kink
        @test out.status === :converged && haskey(k, :on) && size(k.n) == (2, 2)
        @test out.p == qs && maximum(k.gains) <= 1e-12 * sum(abs2, res(qs)[1])
        @test all(b -> abs(dot(k.n[:, b], A[b, :])) / norm(A[b, :]) > 1 - 1e-12, 1:2)
        # off the corner within h: the snap lands on both surfaces
        q = qs .+ 1e-7 .* randn(MersenneTwister(seed), 2)
        p2 = pc(q, nothing, nothing)
        N = A' ./ [norm(A[b, :]) for b in 1:2]'
        x = _lm_snap(p2, N, ones(2), false)
        @test norm(A * (q .+ x) .- c, Inf) <= 1e-12
    end
end

# measured from 0, bisected: median 6, worst 14; shortened: 11 to 100 Jacobians, 2 at max_iter
const LQ_CORNER_MEDIAN, LQ_CORNER_JACOBIANS = 6, 14

@testset "_lm with crossed trials bisected to the gains' floor reaches the corner from 0" begin
    G, g = [Matrix(1.0I, 2, 2); -Matrix(1.0I, 2, 2)], fill(50.0, 4)
    runs = map(1:20) do seed
        res, jac, pc, A, c, qs = lq_twocap(seed)
        ctl = lq_ctl(; max_iter = 100, tol = 1e-8, lambda_max = 1e6, pieces = pc, crossed = !=)
        o = _lm(zeros(2), res, jac, lq_keep; G, h = g, ctl)
        b = _lm(zeros(2), res, jac, lq_keep; G, h = g, ctl = merge(ctl, (; cross_floor = true)))
        (o, b, qs)
    end
    @test all(r -> r[2].status === :converged && haskey(r[2].kink, :on) &&
                   norm(r[2].p .- r[3], Inf) <= 1e-12, runs)
    its = sort([r[2].iterations for r in runs])
    @test its[10] <= LQ_CORNER_MEDIAN && its[end] <= LQ_CORNER_JACOBIANS
    @test sum(r -> r[2].iterations, runs) < sum(r -> r[1].iterations, runs)
    @test sum(r -> r[2].trace.evals[end], runs) < sum(r -> r[1].trace.evals[end], runs)
    # off: the shortened trials, bit for bit with the switch unset
    res, jac, pc, = lq_twocap(1)
    ctl = lq_ctl(; max_iter = 100, tol = 1e-8, lambda_max = 1e6, pieces = pc, crossed = !=)
    o = _lm(zeros(2), res, jac, lq_keep; G, h = g, ctl = merge(ctl, (; cross_floor = false)))
    @test o.p == runs[1][1].p && isequal(o.trace, runs[1][1].trace)
end

# measured: medians 12 to 5, worst 28 to 14; certified under told noise 85 and 88 of 100
const LQ_FLOOR_MEDIAN, LQ_FLOOR_JACOBIANS, LQ_FLOOR_TOLD = 5, 14, 85

@testset "_lm with crossed trials bisected: the kink families in fewer Jacobians" begin
    for floor in (false, true)
        rs = [lq_oblique(s; floor, crossed = true, gap = true, bisect = true)[1] for s in 1:100]
        @test all(o -> o.kink !== nothing, rs)
        its = sort([o.iterations for o in rs])
        @test its[50] <= LQ_FLOOR_MEDIAN && its[end] <= LQ_FLOOR_JACOBIANS
        rs = [lq_oblique(s; floor, crossed = true, sig = 1e-6, bisect = true)[1] for s in 1:100]
        @test count(o -> o.kink !== nothing, rs) >= LQ_FLOOR_TOLD
        @test !any(o -> o.status === :converged && o.kink === nothing, rs)
    end
end

"A surface x₁ = -ph between two pieces: off it the residual's slope +1 in x₁, on it -1."
lq_surface(ph, res) = (; Js = [[1.0 0.0; 0.0 1.0], [-1.0 0.0; 0.0 1.0]],
                       rs = [[1.0, 0.0], [1.0, 0.0]], cones = [[-1.0 0.0], [1.0 0.0]],
                       crhs = [[ph], [-ph]], noise = 0.0, normals = reshape([1.0, 0.0], 2, 1),
                       hess = [zeros(2, 2)], resolution = [res])

@testset "_lm_surfaces: each piece's gain in its region, a surface's resolution priced" begin
    D, G, s = ones(2), zeros(0, 2), zeros(0)
    # p on the surface: either piece's step leaves its region, so neither gains
    k = _lm_surfaces(lq_surface(0.0, 0.1), [1.0, 0.0], D, G, s)
    @test all(g -> abs(g) < 1e-12, k.gains) && k.n == [-1.0, 0.0]
    # each surface row's multiplier 2 times the resolution 0.1
    @test all(f -> isapprox(f, 0.2; atol = 1e-9), k.fake)
    # p 0.5 inside the piece on the bound: there it gains 1 - 0.5², off it the surface costs
    k = _lm_surfaces(lq_surface(-0.5, 0.0), [1.0, 0.0], D, G, s)
    @test k.gains[1] ≈ 0.75 && k.gains[2] ≈ -1.25 && k.crhs[1] == [0.5]
    @test k.Js[1] == [-1.0 0.0; 0.0 1.0] && k.fake == (0.0, 0.0)
end

@testset "_lm_held holds the exact rows and fits the light rows and C on their null space" begin
    rng = MersenneTwister(5)
    J, r, E, L = randn(rng, 8, 5), randn(rng, 8), [1, 2], 3:8
    D, G0, g0 = 1 .+ rand(rng, 5), zeros(0, 5), Float64[]
    for C in (zeros(5, 5), (B = randn(rng, 5, 5); B' * B))
        x, k = _lm_held(J, r, E, L, C, G0, g0, D)
        @test norm(J[E, :] * x .+ r[E]) <= 1e-12 * norm(r[E])
        @test norm(x .- lq_held(J, r, E, L, C)) <= 1e-9 * norm(x) && k ≈ dot(x, C * x)
    end
    # a bound on the null space holds, the exact rows still met
    x = lq_held(J, r, E, L, zeros(5, 5))
    G, g = sign(x[5]) .* [0.0 0 0 0 1], [0.5 * abs(x[5])]
    xb = first(_lm_held(J, r, E, L, zeros(5, 5), G, g, D))
    @test G * xb <= g .+ 1e-12 && norm(J[E, :] * xb .+ r[E]) <= 1e-12 * norm(r[E])
    # an empty region: nothing
    @test _lm_held(J, r, E, L, zeros(5, 5), [1.0 0 0 0 0; -1.0 0 0 0 0], [-1.0, -1.0], D) ===
          nothing
end

"An exact row x₁ = 0 beside light rows x₁ − 1 and x₂ − b; the surface x₂ = 0, or a cap on x₁."
function lq_heldsurf(; b = 0.0, cap = false, res = 0.0)
    Js = [[1.0 0.0; 1.0 0.0; 0.0 1.0] for _ in 1:2]
    cones = cap ? [[1.0 0.0], [-1.0 0.0]] : [[0.0 1.0], [0.0 -1.0]]
    return (; Js, rs = [[0.0, -1.0, -b], [0.0, -1.0, -b]], cones, crhs = [[0.0], [0.0]],
            noise = 0.0, normals = reshape(cap ? [-1.0, 0.0] : [0.0, -1.0], 2, 1),
            hess = [zeros(2, 2)], resolution = [res])
end

@testset "_lm_surfaces holding exact rows: gains and surface prices on their null space" begin
    D, G, s, r = ones(2), zeros(0, 2), zeros(0), [0.0, -1.0, -0.5]
    hs = (K, q, Gx, gx, Cx) -> _lm_held(K, q, [1], 2:3, Cx, Gx, gx, D)
    # held: x₁ stays 0, so only x₂ gains, on the side the light row pulls it to
    k = _lm_surfaces(lq_heldsurf(b = 0.5), r, D, G, s, hs; E = [1])
    @test k.gains[1] ≈ 0.25 && abs(k.gains[2]) < 1e-12
    # weighted: x₁ meets the exact and the light row halfway, gaining 0.5 more on either piece
    k = _lm_surfaces(lq_heldsurf(b = 0.5), r, D, G, s)
    @test k.gains[1] ≈ 0.75 && k.gains[2] ≈ 0.5
    # a cap on x₁, which the exact row holds anyway: it carries no multiplier, so no price
    r0 = [0.0, -1.0, 0.0]
    k = _lm_surfaces(lq_heldsurf(cap = true, res = 0.1), r0, D, G, s, hs; E = [1])
    @test all(g -> abs(g) < 1e-12, k.gains) && all(==(0), k.fake)
    # weighted: the light row presses x₁ on the cap, its multiplier 2, priced 2 × 0.1
    k = _lm_surfaces(lq_heldsurf(cap = true, res = 0.1), r0, D, G, s)
    @test any(f -> isapprox(f, 0.2; atol = 1e-9), k.fake)
end

"Two caps min(A q, c) − t, an exact row e′q = v weighted w and a prior q; its pieces at every q."
function lq_capexact(seed; w = 1e6, n = 3)
    rng = MersenneTwister(seed)
    A, e = randn(rng, 2, n), randn(rng, n)
    # the least prior on the corner where the exact row holds: q = A′μ + λe, μ > 0
    qs = A' * (0.5 .+ rand(rng, 2)) .+ randn(rng) .* e
    c, v = A * qs, dot(e, qs)
    t = c .+ 3 .+ rand(rng, 2)
    on(q) = A * q .> c
    resid(q, o) = [ifelse.(o, c, A * q) .- t; w * (dot(e, q) - v); q]
    res = q -> (resid(q, on(q)), true, on(q))
    Jp(o) = [A .* .!o; w .* e'; Matrix(1.0I, n, n)]
    jac = (q, aux, cen) -> Jp(on(q))
    om = BitMatrix([(i >> (b - 1)) & 1 == 1 for b in 1:2, i in 0:3])
    # each piece's model at q, its region by the signed distances c − A q
    function pieces(q, aux, J)
        φ = c .- A * q
        cones = [vcat([(o[b] ? -1.0 : 1.0) .* A[b:b, :] for b in 1:2]...) for o in eachcol(om)]
        return (; Js = [Jp(o) for o in eachcol(om)], rs = [resid(q, o) for o in eachcol(om)],
                cones, crhs = [[o[b] ? -φ[b] : φ[b] for b in 1:2] for o in eachcol(om)],
                noise = 0.0, normals = -Matrix(A'), hess = [zeros(n, n), zeros(n, n)],
                resolution = zeros(2), near = maximum(abs, φ) <= 1e-6, on = om, home = φ .< 0,
                side = [-Int(sign(-A[b, j])) for j in 1:n, b in 1:2],
                gap = [-φ[b] / -A[b, j] for j in 1:n, b in 1:2], bound = LQ_BOUNDS2)
    end
    return res, jac, pieces, qs
end

const LQ_CAPEXACT_DIST, LQ_CAPEXACT_MEDIAN, LQ_CAPEXACT_JACOBIANS = 1e-9, 5, 8

@testset "_lm certifies a corner of two caps beside an exact row, weighted and held" begin
    G, g = [Matrix(1.0I, 3, 3); -Matrix(1.0I, 3, 3)], fill(50.0, 6)
    for ex in (:weighted, :constrained)
        st = map(1:20) do seed
            res, jac, pc, qs = lq_capexact(seed)
            ctl = lq_ctl(; tol = 1e-8, lambda_max = 1e6, pieces = pc, surfaces = pc,
                         crossed = !=, exact = [3], exact_rows = ex)
            o = _lm(zeros(3), res, jac, lq_keep; G, h = g, ctl)
            (o.status, o.kink !== nothing && haskey(o.kink, :on) ? o.kink.bound : nothing,
             norm(o.p .- qs, Inf), o.iterations)
        end
        # measured: on the corner within 1.4e-11 and 2.6e-12; medians 4 and 5 Jacobians, max 7
        @test all(x -> x[1] === :converged && x[2] == LQ_BOUNDS2, st)
        @test maximum(x -> x[3], st) < LQ_CAPEXACT_DIST
        @test sort(last.(st))[10] <= LQ_CAPEXACT_MEDIAN &&
              maximum(last.(st)) <= LQ_CAPEXACT_JACOBIANS
    end
end

"k caps min(A q, c) − t pressed from above and a prior q; optimum A′μ on every cap, μ the press."
function lq_capmany(seed, k; flips = true, slack = 1.0)
    rng = MersenneTwister(seed)
    A, mu = randn(rng, k, k), 0.5 .+ rand(rng, k)
    qs = A' * mu
    c = A * qs
    t = c .+ mu .+ slack .* (0.5 .+ rand(rng, k))
    on(q) = A * q .> c
    resid(q, o) = [ifelse.(o, c, A * q) .- t; q]
    res = q -> (resid(q, on(q)), true, on(q))
    Jp(o) = [A .* .!o; Matrix(1.0I, k, k)]
    jac = (q, aux, cen) -> Jp(on(q))
    function pieces(q, aux, J)
        φ = c .- A * q
        home = φ .< 0
        om = flips ? BitMatrix([home [home .⊻ ((1:k) .== b) for b in 1:k]...]) :
             BitMatrix([(i >> (b - 1)) & 1 == 1 for b in 1:k, i in 0:(2^k - 1)])
        cones = [vcat([(o[b] ? -1.0 : 1.0) .* A[b:b, :] for b in 1:k]...) for o in eachcol(om)]
        pc = (; Js = [Jp(o) for o in eachcol(om)], rs = [resid(q, o) for o in eachcol(om)],
              cones, crhs = [[o[b] ? -φ[b] : φ[b] for b in 1:k] for o in eachcol(om)],
              noise = 0.0, normals = -Matrix(A'), hess = [zeros(k, k) for _ in 1:k],
              resolution = zeros(k), near = maximum(abs, φ) <= 1e-6, on = om, home,
              side = [-Int(sign(-A[b, j])) for j in 1:k, b in 1:k],
              gap = [-φ[b] / -A[b, j] for j in 1:k, b in 1:k], bound = collect(1:k))
        return flips ? merge(pc, (; active = k)) : pc
    end
    return res, jac, pieces, qs, 1 .- mu ./ (t .- c)
end

@testset "_lm past three caps: the active set's k + 1 pieces certify the corner" begin
    G, g = [Matrix(1.0I, 6, 6); -Matrix(1.0I, 6, 6)], fill(50.0, 12)
    for k in (4, 6), seed in 1:5
        res, jac, pc, qs, θ = lq_capmany(seed, k)
        Gk, gk = G[[1:k; 7:(6 + k)], 1:k], g[1:(2k)]
        o = _lm(zeros(k), res, jac, lq_keep; G = Gk, h = gk,
                ctl = lq_ctl(; tol = 1e-8, lambda_max = 1e6, pieces = pc, surfaces = pc,
                             crossed = !=))
        # the closed form: on every cap, its row's pull t − c shared 1 − θ off it, μ the press
        @test o.status === :converged && norm(o.p .- qs, Inf) < 1e-9
        @test o.kink.bound == 1:k && size(o.kink.on, 2) == k + 1
        @test o.kink.kkt.theta ≈ θ atol = 1e-6
    end
    # four caps enumerated: the same corner, its 2^k pieces against the active set's k + 1
    res, jac, pc, qs, _ = lq_capmany(1, 4; flips = false)
    o = _lm(zeros(4), res, jac, lq_keep; G = G[[1:4; 7:10], 1:4], h = g[1:8],
            ctl = lq_ctl(; tol = 1e-8, lambda_max = 1e6, pieces = pc, surfaces = pc,
                         crossed = !=))
    @test o.status === :converged && norm(o.p .- qs, Inf) < 1e-9 && size(o.kink.on, 2) == 16
    # the corner held where a press beyond its row's pull leaves it: no certificate there
    res, jac, pc, qs, θ = lq_capmany(2, 4; slack = -0.4)
    @test any(<(0), θ)
    D, r = ones(4), first(res(qs))
    kn = _lm_active(pc(qs, nothing, nothing), r, D, zeros(0, 4), zeros(0))
    @test kn.kkt.gain > 1e-6 && kn.kkt.residual > 1e-3
    # at the corner of the closed form: no gain, the shares in [0, 1]
    res, jac, pc, qs, θ = lq_capmany(2, 6)
    kn = _lm_active(pc(qs, nothing, nothing), first(res(qs)), ones(6), zeros(0, 6), zeros(0))
    @test kn.kkt.gain < 1e-16 && isapprox(kn.kkt.theta, θ; atol = 1e-9)
end
