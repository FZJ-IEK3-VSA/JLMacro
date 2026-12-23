# Baseline calibration, conditional draws: the fit's first-order posterior, sampled and re-run.

using LinearAlgebra, Random, Statistics

# the least share of attempts the bounds and rows may leave before the draws are refused
const DRAW_ACCEPT_FLOOR = PARAMETERS.baseline.draw_accept_floor
# a measured watch band wider or narrower than its first-order band by more is flagged
const DRAW_WIDTH_FACTOR = PARAMETERS.baseline.draw_width_factor
# usable re-runs a measured watch band needs before its width is compared
const DRAW_MIN_RUNS = PARAMETERS.baseline.draw_min_runs
# watch quantiles this near, over the larger of 1 and their size, agree to rounding
const DRAW_ROUNDING = PARAMETERS.baseline.draw_rounding
# Gauss-Newton steps a draw's exact rows may take under draw_exact = :corrected
const DRAW_CORRECT_STEPS = PARAMETERS.baseline.draw_correct_steps

"Refuse draw options a spec cannot hold."
function _bu_spec_checks(sp)
    sp.n_draws >= 1 || refuse("baseline spec: n_draws = $(sp.n_draws); give the number of \
        draws, 1 or more")
    sp.draw_sweeps >= 1 || refuse("baseline spec: draw_sweeps = $(sp.draw_sweeps); give the \
        Gibbs sweeps of each draw's chain, 1 or more")
    0 <= sp.draws_run <= sp.n_draws || refuse("baseline spec: draws_run = $(sp.draws_run); give \
        the number of draws re-run through the model, from 0 to n_draws = $(sp.n_draws)")
    pr = sp.draw_probs
    length(pr) >= 2 && all(x -> 0 < x < 1, pr) && issorted(pr) && allunique(pr) ||
        refuse("baseline spec: draw_probs = $(repr(pr)); give two or more quantile levels in \
            (0, 1), increasing")
    return nothing
end

"An orthonormal basis of the null space of the rows of M, each row taken at unit length."
function _bu_null(M, np)
    k = [i for i in axes(M, 1) if norm(M[i, :]) > 0]
    isempty(k) && return Matrix{Float64}(I, np, np)
    N = M[k, :] ./ norm.(eachrow(M[k, :]))
    F = svd(N; full = true)
    r = count(>(np * eps() * maximum(F.S)), F.S)
    return F.V[:, (r + 1):np]
end

"The quantile column name of level x: q5 for 0.05, q2.5 for 0.025."
_bu_q(x) = Symbol("q", replace(string(round(100x; digits = 4)), r"\.0$" => ""))

"Per row of X, a column per draw: the mean and the quantiles at probs, NaN left out, prefixed."
function _bu_bands(X, probs, pre = "")
    rows = [filter(!isnan, collect(r)) for r in eachrow(X)]
    df = DataFrame(Symbol(pre, "mean") => [isempty(r) ? NaN : mean(r) for r in rows])
    for x in probs
        df[!, Symbol(pre, _bu_q(x))] = [isempty(r) ? NaN : quantile(r, x) for r in rows]
    end
    return df
end

# A, r: soft and prior rows, residual; C: exact rows; G p <= h, act active; kn: kink or nothing
"The first-order posterior at p on the null space of C, the active rows held or released."
function _bu_sampler(A, r, C, G, h, act, p, kn, bounds, names; rc = zeros(size(C, 1)))
    np, nc = length(p), size(C, 1)
    hold = bounds === :hold
    Z = hold ? _bu_null(G[act, :], np) : Matrix{Float64}(I, np, np)
    M, rm = [C; A], [rc; r]
    if size(Z, 2) > 0
        F = svd(M * Z)
        if minimum(F.S) <= size(Z, 2) * eps() * maximum(F.S)
            v = Z * F.V[:, end]
            j = argmax(abs.(v))
            refuse("fit_baseline: the posterior is singular along a combination led by \
                parameter \"$(names[j])\", which no target moves and no prior holds; give its \
                instrument a smaller prior_sd, or target a readout it moves")
        end
        # the exact rows hold the combinations they set more than the rest does, as identified
        W = svd(F.U[1:nc, :]; full = true)
        sh = [W.S .^ 2; zeros(size(Z, 2) - length(W.S))]
        X = Z * F.V * Diagonal(1 ./ F.S) * W.V[:, sh .< WEAK_SHARE]
        Z = size(X, 2) == 0 ? X : Matrix(qr(X).Q)[:, 1:size(X, 2)]
    end
    nz = size(Z, 2)
    R = nz == 0 ? zeros(0, 0) : Matrix(qr(M * Z).R)
    u0 = zeros(nz)
    if !hold && nz > 0 && any(act)
        # the active rows' multipliers on the free subspace, the kink's taken beside them
        K = kn === nothing ? G[act, :] : [G[act, :]; kn']
        nu = -pinv(Z' * K') * (Z' * (M' * rm))
        u0 = (R' * R) \ (Z' * (G[act, :]' * nu[1:count(act)]))
    end
    Ri = nz == 0 ? zeros(0, 0) : inv(R)
    return (; centre = p .+ Z * u0, Z, R, cov = Z * (Ri * Ri') * Z', G, h,
            check = hold ? .!act : trues(length(h)))
end

"Sampler s as a chain of one block over all its columns."
function _bu_solo(s)
    n = size(s.Z, 1)
    t = (; b = nothing, cols = collect(1:n), s, K = zeros(n, n), rows = findall(s.check))
    return (; parts = [t], p = s.centre, G = s.G, h = s.h, centre = s.centre, cov = s.cov,
            free = size(s.Z, 2), rows = t.rows)
end

# Mb: the block's rows on its columns; Mr on all; Ga: its active rows, held under :hold
"A block's least-squares answer, linear in the other columns' move, its held rows kept."
function _bu_shift(Mb, Mr, Ga, cols, bounds, np)
    nb = length(cols)
    E = copy(Mr)
    E[:, cols] .= 0.0
    Gh = bounds === :hold ? Ga : zeros(0, np)
    Gb, Go = Gh[:, cols], copy(Gh)
    Go[:, cols] .= 0.0
    Zh = _bu_null(Gb, nb)
    X0 = size(Gh, 1) == 0 ? zeros(nb, np) : -pinv(Gb) * Go
    return X0 .- Zh * ((Mb * Zh) \ (E .+ Mb * X0))
end

# L: blocks with cols, trows, prows, grows; M, r: target rows, then prior rows; kns: kinks by block
"The forward chain of block posteriors over layout L, each block's exact rows and bounds its own."
function _bu_chain(L, M, r, ex, G, h, act, p, kns, bounds, names; named = false)
    np, nt = length(p), L.nt
    parts = NamedTuple[]
    for b in L.blocks
        isempty(b.cols) && continue
        rows = [b.trows; nt .+ b.prows]
        e = [ex[b.trows]; falses(length(b.prows))]
        Mb, rb = M[rows, b.cols], r[rows]
        o = setdiff(1:np, b.cols)
        ab = act[b.grows]
        s = try
            _bu_sampler(Mb[.!e, :], rb[.!e], Mb[e, :], G[b.grows, b.cols],
                        h[b.grows] .- G[b.grows, o] * p[o], ab, p[b.cols], get(kns, b.k, nothing),
                        bounds, names[b.cols]; rc = rb[e])
        catch x
            x isa Refusal && named || rethrow()
            refuse(_sq_in(b, x.msg))
        end
        K = _bu_shift(Mb, M[rows, :], G[b.grows[ab], :], b.cols, bounds, np)
        push!(parts, (; b = named ? b : nothing, b.cols, s, K, rows = b.grows[s.check], e, Mb,
                      ab, b.trows, b.grows))
    end
    length(parts) == 1 && only(parts).cols == 1:np &&
        return merge(_bu_solo(only(parts).s), (; parts, p, G, h, rows = only(parts).rows))
    # the chain's mean and covariance: each block's noise carried on through the later ones
    T, Σ, μ = zeros(np, np), zeros(np, np), copy(p)
    for t in parts
        T[t.cols, :] = t.K * T
        T[t.cols, t.cols] += I
        μ[t.cols] = t.s.centre .+ t.K * (μ .- p)
        Σ[t.cols, t.cols] = t.s.cov
    end
    return (; parts, p, G, h, centre = μ, cov = T * Σ * T',
            free = sum(t -> size(t.s.Z, 2), parts), rows = reduce(vcat, [t.rows for t in parts]))
end

"Each block's step meeting its own exact rows' miss, in time order: target rows and step on p."
function _bu_steps(ch, ex, G, bounds)
    np, out = length(ch.p), NamedTuple[]
    for t in ch.parts
        any(t.e) || continue
        S = zeros(np, count(t.e))
        A, C, nb = t.Mb[.!t.e, :], t.Mb[t.e, :], length(t.cols)
        S[t.cols, :] = _bu_corrector(A, C, G[t.grows, t.cols], t.ab, bounds, nb)
        # where that step leaves the bounds or rows: the least step in the metric that keeps them
        Zb = bounds === :hold ? _bu_null(G[t.grows[t.ab], t.cols], nb) :
             Matrix{Float64}(I, nb, nb)
        push!(out, (; rows = t.trows[ex[t.trows]], S, t.cols, Zb, MZ = [A; C] * Zb,
                    na = size(A, 1)))
    end
    return out
end

"The upper tail of the standard normal at x, from libm's erfc."
_bu_upper(x::Float64) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), x / sqrt(2.0))

# Acklam's rational start for the normal quantile: central, then tail coefficients
const BU_QA = (2.506628277459239, -30.66479806614716, 138.3577518672690, -275.9285104469687,
               220.9460984245205, -39.69683028665376)
const BU_QB = (1.0, -13.28068155288572, 66.80131188771972, -155.6989798598866,
               161.5858368580409, -54.47609879822406)
const BU_QC = (2.938163982698783, 4.374664141464968, -2.549732539343734, -2.400758277161838,
               -0.3223964580411365, -0.007784894002430293)
const BU_QD = (1.0, 3.754408661907416, 2.445134137142996, 0.3224671290700398,
               0.007784695709041462)

"The standard normal quantile of p, Acklam's start refined by a Halley step on the tail's erfc."
function _bu_qinv(p)
    p <= 0 && return -Inf
    p >= 1 && return Inf
    q = min(p, 1 - p)
    if q < 0.02425
        r = sqrt(-2 * log(q))
        x = evalpoly(r, BU_QC) / evalpoly(r, BU_QD)
    else
        r = q - 0.5
        x = r * evalpoly(r^2, BU_QA) / evalpoly(r^2, BU_QB)
    end
    u = (_bu_upper(-x) - q) * sqrt(2π) * exp(x^2 / 2)
    x -= u / (1 + x * u / 2)
    return p < 0.5 ? x : -x
end

# beyond it the upper tail underflows, and a draw there is taken from the tail's own shape
const BU_TAIL = 37.0

"A standard normal draw within [lo, hi] by inversion; in a narrow or far tail, x e^(-x^2/2) kept."
function _bu_tn(rng, lo, hi)
    lo + hi < 0 && return -_bu_tn(rng, -hi, -lo)
    if lo <= 0
        a, b = _bu_upper(-lo), _bu_upper(-hi)
        return clamp(_bu_qinv(a + rand(rng) * (b - a)), lo, hi)
    end
    a, b = _bu_upper(lo), _bu_upper(hi)
    lo < BU_TAIL && a - b > 1e-8 * a && return clamp(-_bu_qinv(b + rand(rng) * (a - b)), lo, hi)
    # the density's ratio to the proposal, lo / x, is at least lo / hi there
    while true
        x = sqrt(lo^2 - 2 * log1p(rand(rng) * expm1(-(hi^2 - lo^2) / 2)))
        rand(rng) * x <= lo && return min(x, hi)
    end
end

"Gibbs sweeps of a standard normal u under A u <= b, from 0 or the nearest point that keeps them."
function _bu_gibbs(rng, A, b, sweeps)
    m, nz = size(A)
    u = zeros(nz)
    if any(<(0), b)
        o = _lsi(Matrix{Float64}(I, nz, nz), zeros(nz), A, b)
        o.feasible || return nothing
        u = o.x
    end
    s = b .- A * u
    for _ in 1:sweeps, i in 1:nz
        lo, hi = -Inf, Inf
        for j in 1:m
            a = A[j, i]
            a == 0 && continue
            v = u[i] + s[j] / a
            a > 0 ? (hi = min(hi, v)) : (lo = max(lo, v))
        end
        w = lo < hi ? _bu_tn(rng, lo, hi) : clamp(u[i], hi, lo)
        s .-= view(A, :, i) .* (w - u[i])
        u[i] = w
    end
    return u
end

"n draws of seed under chain or sampler s: by rejection, refused below the floor, or by Gibbs."
function _bu_all(s, seed, n, bounds; sampler = :rejection, sweeps = 1)
    ch = haskey(s, :parts) ? s : _bu_solo(s)
    cap = ceil(Int, n / DRAW_ACCEPT_FLOOR)
    X, used = zeros(length(ch.p), n), zeros(Int, length(ch.parts))
    # under Gibbs, each block's whitened free subspace and its rows on it
    W = [t.s.Z / t.s.R for t in ch.parts]
    A = [ch.G[t.rows, t.cols] * w for (t, w) in zip(ch.parts, W)]
    for k in 1:n
        # draw k from its own stream, block by block in time order
        rng = MersenneTwister(hash((seed, k)))
        q = copy(ch.p)
        for (i, t) in enumerate(ch.parts)
            x = t.s.centre .+ t.K * (q .- ch.p)
            nz = size(t.s.Z, 2)
            if nz == 0
                q[t.cols], used[i] = x, used[i] + 1
                continue
            end
            Gc, hc, ok = ch.G[t.rows, :], ch.h[t.rows], false
            # with no row on the block, Gibbs draws as rejection does, from the same stream
            if sampler === :gibbs && !isempty(t.rows)
                q[t.cols] = x
                u = _bu_gibbs(rng, A[i], hc .- Gc * q, sweeps)
                msg = "fit_baseline: the bounds and rows leave no point of the posterior's free \
                    subspace at draw $k; set draw_bounds = :truncate, or widen the bounds"
                u === nothing && refuse(t.b === nothing ? msg : _sq_in(t.b, msg))
                q[t.cols], used[i] = x .+ W[i] * u, used[i] + 1
                continue
            end
            while !ok && used[i] < cap
                q[t.cols] = x .+ t.s.Z * (t.s.R \ randn(rng, nz))
                used[i] += 1
                ok = all(Gc * q .<= hc)
            end
            ok && continue
            msg = "fit_baseline: under draw_bounds = $(repr(bounds)) the bounds and rows keep \
                fewer than DRAW_ACCEPT_FLOOR = $DRAW_ACCEPT_FLOOR of the attempts, $(k - 1) \
                draws in $(used[i]); set draw_sampler = :gibbs, or widen the bounds"
            refuse(t.b === nothing ? msg : _sq_in(t.b, msg))
        end
        X[:, k] = q
    end
    return X, sum(used)
end

"The step on p that meets the exact rows' miss m, least in the posterior's metric, held rows kept."
function _bu_corrector(A, C, G, act, bounds, np)
    Zb = bounds === :hold ? _bu_null(G[act, :], np) : Matrix{Float64}(I, np, np)
    Rb = Matrix(qr(A * Zb).R)
    B = (C * Zb) / Rb
    return -Zb * (Rb \ pinv(B))
end

# per draw: the parameters it ends at, its last run's readings and flags, steps, why not usable
"Runs of the draws in `todo`, pairs of index and parameters, under `job`, each draw whole."
function _bu_batch(c, job, todo)
    # each draw's runs made ahead on the workers, its correction steps in turn, then taken here
    _dv_ahead!(c, [cw -> _bu_one(cw, job, q) for (_, q) in todo])
    return [_bu_one(c, job, q) for (_, q) in todo]
end

"One draw's run under `job`, with its exact rows corrected where the job holds a step."
function _bu_one(c, job, q)
    tg = c.ds.targets
    steps, taken = 0, zeros(Int, length(something(job.step, ())))
    while true
        # a draw is a baseline the bands report, its pool's loop checked as a run checks it
        e, a = _bf_eval(c, q, job.meas; pool = true)
        r = (; q, y = e.y, w = _bl_watch_read(c.ds, a.res, c.mm), flags = e.flags, ok = e.ok,
             why = e.why, steps)
        e.ok && job.step !== nothing || return r
        # the first block in time order whose exact rows are missed takes the step
        ms = [(e.y[st.rows] .- tg.value[st.rows]) ./ c.sd[st.rows] for st in job.step]
        j = findfirst(m -> !all(abs.(m) .<= 1), ms)
        j === nothing && return r
        m = ms[j]
        taken[j] == DRAW_CORRECT_STEPS && return merge(r, (; ok = false, why = "its exact rows \
            are still missed by up to $(_bd_n(maximum(abs, m))) sd after \
            DRAW_CORRECT_STEPS = $DRAW_CORRECT_STEPS steps"))
        st = job.step[j]
        q1 = q .+ st.S * m
        if !all(job.G * q1 .<= job.h)
            Gb = job.G[:, st.cols] * st.Zb
            o = _lsi(st.MZ, [zeros(st.na); m], Gb, job.h .- job.G * q)
            q1 = copy(q)
            q1[st.cols] .+= st.Zb * o.x
            o.feasible && all(job.G * q1 .<= job.h .+ 1e-12 .* (1 .+ abs.(job.h))) ||
                return merge(r, (; q = q1, ok = false, why = "a correcting step leaves the \
                    bounds or rows"))
        end
        q = q1
        steps += 1
        taken[j] += 1
    end
end

"Watch slopes on the piece where the kink's bounds are active, where the solution is off it."
function _bu_wpiece(c, jh, p, aux, Jw, pc)
    if haskey(pc, :on)
        all(pc.home) && return Jw
        # off a corner's active piece the runs read no watch slope: its crossing columns untold
        Jw = copy(Jw)
        Jw[:, vec(any(!=(0), pc.side; dims = 2))] .= NaN
        return Jw
    end
    pc.bound in aux.ev.flags && return Jw
    Jw = copy(Jw)
    for j in findall(!=(0), pc.side)
        q1, q2 = copy(p), copy(p)
        q1[j] += pc.side[j] * jh.cols.step[j]
        q2[j] += 2 * pc.side[j] * jh.cols.step[j]
        sd = get(jh, :seed, nothing)
        w1 = last(_bf_kept(c, jh.runs, p, q1, jh.m; seed = sd))
        w2 = last(_bf_kept(c, jh.runs, p, q2, jh.m; seed = sd))
        Jw[:, j] = (w2 .- w1) ./ (q2[j] - q1[j])
    end
    return Jw
end

"The largest of x, NaN where x is empty."
_bu_max(x) = isempty(x) ? NaN : maximum(x)

"The record of a fit with no draws, and why."
_bu_none(sp, why) = _bu_pack(sp, why, zeros(0, 0), Bool[], Float64[], zeros(0, 0), 0, (0, 0),
                             0, DataFrame(), DataFrame(), DataFrame(),
                             DataFrame(draw = Int[], usable = Bool[], regime_kept = Bool[],
                                       exact_miss_sd = Float64[], soft_distance = Float64[],
                                       steps = Int[], why = String[]), 0, nothing)

"The draws' record."
function _bu_pack(sp, why, X, kept, centre, cov, free, (attempts, rejected), runs, pars, paths,
                  watch, sm, leaving, piece)
    u = sm.usable
    st, lv = u .& sm.regime_kept, u .& .!sm.regime_kept
    g(col, b) = _bu_max(filter(!isnan, sm[b, col]))
    return (; skipped = why, seed = sp.draw_seed, sampler = sp.draw_sampler,
            sweeps = sp.draw_sweeps, exact = sp.draw_exact, bounds = sp.draw_bounds,
            probs = sp.draw_probs, p = X, kept, centre, covariance = cov, free, attempts,
            rejected, dropped = count(!, kept), runs, parameters = pars,
            paths, watch, sample = sm, sampled = nrow(sm), usable = count(u), leaving,
            miss_bound = g(:exact_miss_sd, u), miss_level = count(u) / (count(u) + 1),
            distance_bound = g(:soft_distance, u), miss_stay = g(:exact_miss_sd, st),
            miss_leave = g(:exact_miss_sd, lv), distance_stay = g(:soft_distance, st),
            distance_leave = g(:soft_distance, lv), piece)
end

"The width of each row's band of X between the outer levels of probs."
_bu_width(X, probs) = (B = _bu_bands(X, probs); B[!, end] .- B[!, 2])

# W1: first order on the kept draws; Wm, Ws: measured and first order on the usable runs' draws
"The watch bands, the measured against the first order on the same draws, to rounding."
function _bu_watch(ds, w, W1, Wm, Ws, probs; compared = size(Wm, 2) >= DRAW_MIN_RUNS)
    a, b = _bu_q(first(probs)), _bu_q(last(probs))
    f1, fm = _bu_bands(W1, probs, "first_"), _bu_bands(Wm, probs, "measured_")
    df = hcat(DataFrame(name = ds.watch.name, fitted = w), f1, fm)
    lo, hi, ctr = df[!, Symbol("measured_", a)], df[!, Symbol("measured_", b)], df.first_mean
    tol = DRAW_ROUNDING .* max.(1, abs.(lo), abs.(hi), abs.(ctr))
    wf, wm = _bu_width(Ws, probs), _bu_width(Wm, probs)
    df.width_ratio = [x <= t && y <= t ? 1.0 : y / x for (x, y, t) in zip(wf, wm, tol)]
    df.centre_inside = lo .- tol .<= ctr .<= hi .+ tol
    df.compared = fill(compared, nrow(df))
    df.flagged = df.compared .& (.!df.centre_inside .|
                                 .!(1 / DRAW_WIDTH_FACTOR .<= df.width_ratio .<= DRAW_WIDTH_FACTOR))
    return df
end

"A kink's pieces: the target rows' slopes where its bounds are active, and its bounds."
function _bu_piece(pc, n)
    JA = haskey(pc, :on) ? pc.Js[findfirst(all, eachcol(pc.on))] : pc.JA
    return JA[1:n, :], pc.bound isa Tuple ? [pc.bound] : collect(pc.bound)
end

"Kink pieces pc on columns cols of np, as on the full columns."
_bu_wide(pc, cols, np) = merge(pc, (; side = (s = zeros(Int, np, size(pc.side, 2));
                                         s[cols, :] = pc.side; ndims(pc.side) == 1 ? vec(s) : s)))

"The conditional draws at a fit's solution under its spec; nothing unless uncertainty = :draws."
function _bu_draws(c, out, jh, dx, w, (G, h, act), sf)
    ds, sp, tg = c.ds, c.ds.spec, c.ds.targets
    sp.uncertainty === :draws || return nothing
    isempty(sf) || return _bu_none(sp, "the fit falls short, so no posterior is drawn from: \
        $(join(last.(sf), "; "))")
    p, ev, n, np = out.p, out.aux.ev, nrow(tg), length(out.p)
    rp, P = _bf_prior(ds, p)
    Jt, Jw = jh.J ./ c.sd, _bf_wslopes(jh, w)
    sq = get(dx, :seq, nothing)
    L = sq !== nothing ? sq.L :
        (; nt = n, blocks = [(; k = 1, cols = collect(1:np), trows = collect(1:n),
                               prows = collect(axes(P, 1)), grows = collect(eachindex(h)))])
    # at a kink, the piece where its bounds are active, as the identification has it
    kns, piece = Dict{Int,Any}(), Tuple[]
    kinks = sq === nothing ?
            [(L.blocks[1], c, jh, out, dx.noise.used ./ c.sd)] :
            [(x.b, x.cb, x.r.jh, x.r.out, x.r.dx.noise.used ./ x.cb.sd)
             for x in sq.recs if x.kind === :fit]
    for (b, cb, jb, ob, lv) in kinks
        hasproperty(ob, :kink) && ob.kink !== nothing || continue
        pc = _bf_pieces(cb, jb, ob.p, ob.aux, lv; surfaces = hasproperty(ob.kink, :bound))
        pc === nothing && continue
        Jb, bd = _bu_piece(pc, length(b.trows))
        Jt[b.trows, b.cols] = Jb
        Jw = _bu_wpiece(c, jh, p, out.aux, Jw, sq === nothing ? pc : _bu_wide(pc, b.cols, np))
        kns[b.k] = ob.kink.n
        append!(piece, bd)
    end
    ex = tg.exact
    rt = (ev.y .- tg.value) ./ c.sd
    ch = _bu_chain(L, [Jt; P], [rt; rp], ex, G, h, act, p, kns, sp.draw_bounds, ds.names;
                   named = sq !== nothing)
    X, attempts = _bu_all(ch, sp.draw_seed, sp.n_draws, sp.draw_bounds; sampler = sp.draw_sampler,
                          sweeps = sp.draw_sweeps)
    cor = sp.draw_exact === :corrected
    st = cor ? _bu_steps(ch, ex, G, sp.draw_bounds) : []
    job = (; meas = out.aux.meas, G = G[ch.rows, :], h = h[ch.rows],
           step = isempty(st) ? nothing : st)
    # with no free direction every draw is the solution, which the fit has run already
    ks = ch.free == 0 ? Int[] : cor ? collect(1:sp.n_draws) : collect(1:sp.draws_run)
    n0 = c.runs[]
    rs = _bu_batch(c, job, [(k, X[:, k]) for k in ks])
    runs = c.runs[] - n0
    kept = trues(sp.n_draws)
    # the regime drawn: the solution's, the kink's bounds on where the solution sits off its piece
    rg = isempty(piece) || !(ev.flags isa AbstractSet) ? ev.flags : union(ev.flags, piece)
    # the exact rows' miss from their values; the soft rows' distance from the first order
    mx(r) = r.ok && any(ex) ? maximum(abs, (r.y[ex] .- tg.value[ex]) ./ c.sd[ex]) : NaN
    sx(r) = r.ok && !all(ex) ? maximum(abs, ((r.y .- ev.y) ./ c.sd .- Jt * (r.q .- p))[.!ex]) :
            NaN
    sm = DataFrame(draw = ks, usable = [r.ok for r in rs],
                   regime_kept = [r.ok && r.flags == rg for r in rs],
                   exact_miss_sd = mx.(rs), soft_distance = sx.(rs),
                   steps = [r.steps for r in rs], why = [r.why for r in rs])
    for (k, r) in zip(ks, rs)
        X[:, k] = r.q
        kept[k] = r.ok
    end
    Xk = X[:, kept]
    pars = hcat(DataFrame(name = ds.names, fitted = p, centre = ch.centre,
                          sd = sqrt.(max.(diag(ch.cov), 0.0))), _bu_bands(Xk, sp.draw_probs))
    V = zeros((ds.n_periods - 1) * length(ds.paths), size(Xk, 2))
    foreach(k -> V[:, k] = vec(_bl_logs(ds, Xk[:, k])[2:end, :]), axes(Xk, 2))
    paths = hcat(baseline_paths(ds, p), _bu_bands(V, sp.draw_probs))
    W1 = w .+ Jw * (Xk .- p)
    ok = filter(r -> r.ok, rs)
    Wm = zeros(length(w), length(ok))
    foreach(((k, r),) -> Wm[:, k] = r.w, enumerate(ok))
    Ws = w .+ Jw * (reduce(hcat, [r.q for r in ok]; init = zeros(np, 0)) .- p)
    ch.free == 0 && (W1 = Wm = Ws = reshape(w, :, 1))
    watch = _bu_watch(ds, w, W1, Wm, Ws, sp.draw_probs; compared = ch.free > 0 &&
                                                                    length(ok) >= DRAW_MIN_RUNS)
    lv = count(sm.usable .& .!sm.regime_kept)
    # each block draws once per draw: its rejections are its attempts beyond that
    return _bu_pack(sp, "", X, collect(kept), ch.centre, ch.cov, ch.free,
                    (attempts, attempts - sp.n_draws * length(ch.parts)), runs, pars, paths,
                    watch, sm, lv, isempty(piece) ? nothing : piece)
end

"The notes the draws add to a fit's report."
function _bu_notes(f)
    d = f.draws
    d === nothing && return String[]
    isempty(d.skipped) || return ["no draws: $(d.skipped)"]
    out = String[]
    pz = d.piece === nothing ? "" : " on the piece where " *
         join(["$v in period $t is at its $b" for (t, v, b) in d.piece], ", ")
    push!(out, "draws: $(size(d.p, 2)) from the first-order posterior$pz, on a free subspace of \
        dimension $(d.free), seed $(d.seed)$(d.sampler === :gibbs ? ", by Gibbs, $(d.sweeps) \
        sweeps a draw" : "")")
    d.rejected > 0 && push!(out, "draws: the bounds and rows rejected $(d.rejected) of \
        $(d.attempts) attempts, share $(_bd_n(d.rejected / d.attempts)), under draw_bounds = \
        $(repr(d.bounds))")
    if d.free == 0
        push!(out, "draws: the exact targets and the bounds and rows held set every parameter, \
            so each draw is the solution and the draws have nothing to vary")
        push!(out, "draws: none is re-run; the watch bands are the fitted readings, not compared")
    elseif d.sampled == 0
        push!(out, "draws: none is re-run through the model (draws_run = 0), so the first-order \
            reading is not checked")
    end
    d.exact === :linear && d.miss_bound > 1 && push!(out, "draws: the re-run draws miss their \
        exact rows by up to $(_bd_n(d.miss_bound)) sd, so those rows no longer count as met; set \
        draw_exact = :corrected, a run or more a draw, or give the instruments a tighter prior_sd")
    for r in eachrow(d.sample[.!d.sample.usable, :])
        push!(out, "draws: draw $(r.draw) is dropped: $(r.why)")
    end
    # each group's largest exact-row miss and soft-row distance, where the rows are there
    gp(m, s) = join(filter(!isempty, [isnan(m) ? "" : "exact-row miss $(_bd_n(m)) sd",
                                      isnan(s) ? "" : "soft-row distance $(_bd_n(s)) sd"]),
                    " and ")
    d.leaving > 0 && push!(out, "draws: $(d.leaving) of $(d.usable) usable runs leave the \
        solution's run-bound regime; at most $(gp(d.miss_stay, d.distance_stay)) among those \
        that stay, $(gp(d.miss_leave, d.distance_leave)) among those that leave")
    wt = d.watch
    if nrow(wt) > 0 && d.usable > 0 && !wt.compared[1]
        push!(out, "draws: the watch bands are not compared, $(d.usable) usable runs being \
            below DRAW_MIN_RUNS = $DRAW_MIN_RUNS")
    end
    for r in eachrow(wt[wt.flagged, :])
        push!(out, "watch \"$(r.name)\": its measured band does not agree with the first-order \
            one: centre $(r.centre_inside ? "inside" : "outside") it, width \
            $(_bd_n(r.width_ratio)) times the first order's, against DRAW_WIDTH_FACTOR = \
            $DRAW_WIDTH_FACTOR")
    end
    return out
end

"The draws in brief, for a fit's printed report."
function _bu_show(io, f)
    d = f.draws
    (d === nothing || !isempty(d.skipped)) && return
    ms = isnan(d.miss_bound) ? "" : "; exact rows missed by at most $(_bd_n(d.miss_bound)) sd"
    ds = isnan(d.distance_bound) ? "" : "; soft rows off the first order by at most \
        $(_bd_n(d.distance_bound)) sd"
    print(io, "\n  draws: $(count(d.kept)) of $(size(d.p, 2)) kept, $(d.sampled) re-run, \
        $(d.leaving) leaving the regime$ms$ds")
end

"DynOptions of draw k, for scenarios on a drawn baseline; draws hold the solution's measurement."
function draw_dyn(fit::BaselineFit, k::Integer)
    d = fit.draws
    d === nothing && refuse("draw_dyn: the fit has no draws under uncertainty = \
        $(repr(fit.design.spec.uncertainty)); fit with uncertainty = :draws")
    isempty(d.skipped) || refuse("draw_dyn: the fit has no draws, $(d.skipped)")
    n = size(d.p, 2)
    1 <= k <= n || refuse("draw_dyn: draw $k; give a draw from 1 to $n")
    i = findfirst(==(k), d.sample.draw)
    d.kept[k] || refuse("draw_dyn: draw $k is dropped: $(d.sample.why[i]); pick a kept draw")
    return baseline_dyn(fit.design, fit.user, d.p[:, k])
end
