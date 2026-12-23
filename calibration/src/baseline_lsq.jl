# Baseline calibration: constrained least squares, differences, LM.

using LinearAlgebra

"Cosine of a column to the residual above which NNLS frees it."
const NNLS_TOL = 1e-12
"NNLS steps allowed per column before it is declared cycling."
const NNLS_SWEEPS = 3
"Violation or negative multiplier, making an active set not optimal."
const LSI_FEAS_TOL = 1e-8
"Relative slack within which a row of G is active."
const ACTIVE_TOL = 1e-9
"Nielsen's floor on the damping's shrink factor on acceptance."
const NIELSEN_SHRINK = 1 / 3
"Nielsen's first growth of the damping on rejection, doubling per rejection."
const NIELSEN_GROWTH = 2.0
"Gain relative to ‖r‖² that rounding hides."
const GAIN_FLOOR = 1e-14
"Damping of the Gauss-Newton step, keeping it of full column rank."
const GN_DAMPING = 1e-20
"Ratio of scaled forward steps above which steps have not shrunk."
const SLOW_STEP = 0.9
"Forward steps in a row not shrinking, at held damping, before a probe."
const SLOW_STEPS = 2
"Nielsen factor from which an accepted step holds the damping."
const SLOW_DAMPING = 0.9
"Share of the central Gauss-Newton gain the forward step needs to stay."
const PROBE_GAIN = 0.9
"Power of the step below which unpredicted r falls too slowly for a smooth r."
const NOISE_FALL = 0.5
"Retries of a zero or noisy column, each at growth times the step."
const FD_RETRIES = 2
"Multiple of the noise in ‖r‖² within which a GN gain is past measuring."
const NOISE_GAIN = 4.0
"Gain ratio showing J held on a trial."
const MODEL_HELD = 0.5
"Gain ratio below which a step under exact rows gets a correction."
const SOC_GAIN = 0.75
"Corrections per step under exact rows."
const SOC_REPEATS = 8
"Multiple of the step a correction may move; a longer one follows noise."
const SOC_LENGTH = 100.0
"Damping rises made ahead."
const LADDER_AHEAD = 2
"Halvings of a rejected step that crossed a bound, finding its breakpoint."
const CROSS_HALVINGS = 8
"Halvings at most of a crossed trial bisected on to the gains' floor."
const CROSS_FLOOR_HALVINGS = 52
"Snaps onto a kink's surface, each from the point the last one kept."
const SNAP_ROUNDS = 2
"Floor of E's damping scales, as a share of the largest."
const EXACT_FLOOR = 1e-2
"Newton steps on held exact rows alone once the fit stops, while their miss halves."
const EXACT_CLOSES = 4
"Factor about noise_tol within which one stencil sample does not judge."
const NOISE_BAND = PARAMETERS.baseline.noise_band
"Further samples' steps, in the column's step."
const NOISE_SCALES = Tuple(PARAMETERS.baseline.noise_scales)
"Median of |noise| in _fd_noise's stencil over the readout's sd."
const STENCIL_MEDIAN = 0.6745 * sqrt(6.875)
"Cosine of a secant pair's miss to its step below which SR1 skips the pair."
const SR1_SKIP = 1e-8
"Least eigenvalue of the reduced model, over its largest, that keeps the curvature term."
const CURV_FLOOR = 1e-12

"One evaluation: readouts, whether usable, its active bounds, and why not."
struct FitEval
    y::Vector{Float64}
    ok::Bool
    flags::Any
    why::String
end

"LSQ on columns P of E by pivoted QR, and whether they are independent."
function _nnls_ls(E, P, f)
    isempty(P) && return (Float64[], true)
    F = qr(E[:, P], ColumnNorm())
    dg = abs.(diag(F.R))
    return F \ f, length(dg) == length(P) && dg[end] > maximum(size(E)) * eps() * dg[1]
end

"NNLS, min ‖E x − f‖ subject to x ≥ 0, by Lawson and Hanson."
function _nnls(E::AbstractMatrix, f::AbstractVector)
    k = size(E, 2)
    x, passive, skip = zeros(k), falses(k), falses(k)
    cn = [norm(view(E, :, j)) for j in 1:k]
    res, fn, steps = Vector{Float64}(f), norm(f), 0
    while true
        rn = norm(res)
        rn <= NNLS_TOL * fn && break
        w = E' * res
        cos = [passive[j] || skip[j] || cn[j] == 0 ? -Inf : w[j] / cn[j] for j in 1:k]
        t = argmax(cos)
        cos[t] > NNLS_TOL * rn || break
        passive[t] = true
        P = findall(passive)
        s, indep = _nnls_ls(E, P, f)
        # a dependent or non-positive entering column leaves again
        if !indep || s[findfirst(==(t), P)] <= 0
            passive[t], skip[t] = false, true
            continue
        end
        while any(<=(0), s)
            steps += 1
            steps > NNLS_SWEEPS * k && error("NNLS cycled on a system of $k columns; report it")
            neg = findall(<=(0), s)
            a = [x[P[i]] / (x[P[i]] - s[i]) for i in neg]
            amin, at = findmin(a)
            xP = x[P] .+ amin .* (s .- x[P])
            xP[neg[at]] = 0.0
            x[P] = max.(xP, 0.0)
            passive[P[xP .<= 0]] .= false
            P = findall(passive)
            s = _nnls_ls(E, P, f)[1]
        end
        x .= 0.0
        x[P] = s
        skip .= false
        res = f - E * x
    end
    return x
end

"Least squares under linear inequalities: min ‖M x + c‖ subject to G x ≤ h."
function _lsi(M, c, G, h)
    M, c, G, h = Matrix{Float64}(M), Vector{Float64}(c), Matrix{Float64}(G), Vector{Float64}(h)
    m, n = size(M)
    ng = size(G, 1)
    F = qr(M, ColumnNorm())
    R, piv = F.R, F.p
    m >= n && abs(R[n, n]) > max(m, n) * eps() * abs(R[1, 1]) ||
        error("_lsi needs M of full column rank; the caller must add rows that fix it")
    d = (F.Q' * c)[1:n]
    x0 = zeros(n)
    x0[piv] = UpperTriangular(R) \ -d
    mu = zeros(ng)
    ng == 0 && return (x = x0, mu, feasible = true)
    Gh = (LowerTriangular(R') \ G[:, piv]')'
    hh = h .+ Gh * d
    sn = [norm(view(Gh, i, :)) for i in 1:ng]
    live = findall(>(0), sn)
    any(i -> sn[i] == 0 && hh[i] < 0, 1:ng) && return (x = fill(NaN, n), mu, feasible = false)
    Gn, hn = Gh[live, :] ./ sn[live], hh[live] ./ sn[live]
    a = maximum(-, hn; init = 0.0)
    a == 0 && return (x = x0, mu, feasible = true)
    hs = hn ./ a
    E = [-Gn'; -hs']
    u = _nnls(E, [zeros(n); 1.0])
    rr = E * u
    rr[end] -= 1.0
    q = dot(rr, rr)
    xa = _lsi_on(M, c, G, h, live[u .> 0])
    xa === nothing || return (x = xa[1], mu = xa[2], feasible = true)
    _ldp_found(rr, q) &&
        error("_lsi found no optimal active rows from its NNLS solution; report it")
    return (x = fill(NaN, n), mu, feasible = false)
end

"Whether an LDP's NNLS residual r is a solution's: ‖r‖² = −r[end]."
_ldp_found(rr, q) = rr[end] < 0 && abs(q + rr[end]) <= -rr[end] / 2

"LSQ with rows A of G as equalities, by null space, and their multipliers."
function _lsi_eq(M, c, G, h, A)
    n, k = size(M, 2), length(A)
    k <= n || return nothing
    F = qr(G[A, :]')
    Rg = UpperTriangular(F.R)
    dg = abs.(diag(Rg))
    k == 0 || minimum(dg) > max(n, k) * eps() * maximum(dg) || return nothing
    Q = F.Q * Matrix(1.0I, n, n)
    Y, Z = Q[:, 1:k], Q[:, (k + 1):n]
    x = Y * (Rg' \ h[A])
    if k < n
        x .-= Z * (qr(M * Z, ColumnNorm()) \ (M * x .+ c))
    end
    return x, -(Rg \ (Y' * (M' * (M * x .+ c))))
end

"LSI from active rows A by single changes until optimal, else nothing."
function _lsi_on(M, c, G, h, A)
    A, held = copy(A), nothing
    for _ in 0:size(G, 1)
        s = _lsi_eq(M, c, G, h, A)
        s === nothing && return nothing
        x, muA = s
        v = (G * x .- h) ./ max.(abs.(h) .+ abs.(G) * abs.(x), floatmin())
        # rows in A hold as equalities
        v[A] .= -Inf
        j = isempty(muA) ? 0 : argmin(muA)
        if j > 0 && muA[j] < -LSI_FEAS_TOL * maximum(abs, muA)
            held = (A[j], x, muA, copy(A))
            deleteat!(A, j)
        elseif maximum(v; init = -Inf) > LSI_FEAS_TOL
            t = argmax(v)
            # the row just dropped is violated again: its multiplier is zero to rounding
            if held !== nothing && t == held[1]
                mu = zeros(size(G, 1))
                mu[held[4]] = max.(held[3], 0.0)
                return held[2], mu
            end
            if length(A) < size(M, 2) && _lsi_eq(M, c, G, h, [A; t]) !== nothing
                push!(A, t)
                continue
            end
            # t depends on rows in A: the first whose multiplier hits zero leaves
            al = qr(G[A, :]', ColumnNorm()) \ G[t, :]
            pos = findall(>(0), al)
            isempty(pos) && return nothing
            A[pos[argmin(muA[pos] ./ al[pos])]] = t
        else
            mu = zeros(size(G, 1))
            mu[A] = max.(muA, 0.0)
            return x, mu
        end
    end
    return nothing
end

"Flags that differ between two evaluations, sorted, where sets."
_flag_diff(a, b) = a isa AbstractSet && b isa AbstractSet ? sort!(collect(symdiff(a, b))) : nothing

"Largest scaled entry of a slope vector."
_smax(s, scale) = maximum(abs.(s) ./ scale; init = 0.0)

"One column of `_fd_jacobian` from step h."
function _fd_col(ev, e0, good, h, hmin, central, halvings, scale, cross = false)
    y0, hc = e0.y, h
    for k in 0:halvings
        ef, eb = ev(1, hc), central ? ev(-1, hc) : nothing
        gf = good(ef[1])
        if !central && !gf
            eb = ev(-1, hc)
        end
        gb = eb !== nothing && good(eb[1])
        sf = (ef[1].y .- y0) ./ ef[2]
        sb = eb === nothing ? nothing : (y0 .- eb[1].y) ./ eb[2]
        jump, sw = NaN, nothing
        if eb !== nothing && ef[1].ok && eb[1].ok && !(gf && gb)
            jump = _smax(sf .- sb, scale) / max(_smax(sf, scale), _smax(sb, scale))
            dfw, dbw = _flag_diff(ef[1].flags, e0.flags), _flag_diff(e0.flags, eb[1].flags)
            sw = gf ? dbw : gb ? dfw : dfw === nothing || dbw === nothing ?
                 something(dfw, dbw, Some(nothing)) : sort!(union(dfw, dbw))
            # switches on both sides: the caller judges the jump
            cross && !gf && !gb && return (sf, hc, :forward, :crossed, jump, sw, (sf, sb))
        end
        sides = (ef[1].ok ? sf : nothing, eb !== nothing && eb[1].ok ? sb : nothing)
        if gf || gb
            gf && gb && central && return ((ef[1].y .- eb[1].y) ./ (ef[2] + eb[2]),
                                           hc, :central, :ok, jump, sw, sides)
            sg = gf ? 1 : -1
            slope = gf ? sf : sb
            central || return (slope, hc, gf ? :forward : :backward, :ok, jump, sw, sides)
            e2 = ev(2sg, hc)
            good(e2[1]) || return (slope, hc, gf ? :forward : :backward, :ok, jump, sw, sides)
            a1, a2 = sg * (gf ? ef : eb)[2], sg * e2[2]
            y1 = (gf ? ef : eb)[1].y
            slope = -(a1 + a2) / (a1 * a2) .* y0 .+ a2 / (a1 * (a2 - a1)) .* y1 .-
                    a1 / (a2 * (a2 - a1)) .* e2[1].y
            return (slope, hc, :one_sided, :ok, jump, sw, sides)
        end
        last = k == halvings || hc / 2 < hmin
        if last
            st = eb !== nothing && ef[1].ok && eb[1].ok ? :kinked : :failed
            sw === nothing && ef[1].ok && (sw = _flag_diff(ef[1].flags, e0.flags))
            return (ef[1].ok ? sf : zeros(length(y0)), hc, :forward, st, jump, sw, sides)
        end
        hc /= 2
    end
end

"Stencil |noise| per readout at sg·u·hc, scaled to hc; or nothing."
function _fd_stencil(ev, y0, good, sg, hc, u = 1)
    hu = u == 1 ? hc : u * hc
    es = [ev(sg, hu), ev(2sg, hu), ev(4sg, hu)]
    all(e -> good(e[1]), es) || return nothing
    s1, s2, s4 = [sg .* (e[1].y .- y0) ./ e[2] for e in es]
    en = abs.(s4 .- s2 .- 2 .* (s2 .- s1))
    return u == 1 ? en : en .* u
end

"Median of v."
_fd_median(v) = (s = sort(v); k = length(s); (s[(k + 1) ÷ 2] + s[k ÷ 2 + 1]) / 2)

"A column's noise from slopes at h, 2h, 4h, over its slope or prior weight w; near tol, a median."
function _fd_noise(ev, y0, good, hc, slope, scale; tol = nothing, w = 0.0)
    ratio(en) = (top = _smax(en, scale); top == 0 ? 0.0 :
                 top / (w > 0 ? max(_smax(slope, scale), w) : _smax(slope, scale)))
    for sg in (1, -1)
        en = _fd_stencil(ev, y0, good, sg, hc)
        en === nothing && continue
        nz = ratio(en)
        (tol === nothing || !(tol / NOISE_BAND <= nz <= tol * NOISE_BAND)) && return (nz, en)
        ens = [[en]; [x for u in NOISE_SCALES for x in (_fd_stencil(ev, y0, good, sg, hc, u),)
                      if x !== nothing]]
        en = [_fd_median([e[i] for e in ens]) for i in eachindex(en)]
        return (ratio(en), en)
    end
    return (NaN, nothing)
end

"Where noise a/h plus truncation b h², fitted to noise ns at steps hs, is least, if within tol."
function _fd_aim(hs, ns, tol)
    k = sort!([i for i in eachindex(hs) if isfinite(ns[i]) && ns[i] > 0]; by = i -> hs[i])
    # the least noise between a shorter and a longer step: falling, then rising
    i = isempty(k) ? 0 : argmin(ns[k])
    1 < i < length(k) && hs[k[1]] < hs[k[i]] < hs[k[end]] || return nothing
    r = exp(sum(log, hs[k]) / length(k))
    x = hs[k] ./ r
    a, b = _nnls([1 ./ (x .* ns[k]) x .^ 2 ./ ns[k]], ones(length(k)))
    a > 0 && b > 0 || return nothing
    s = cbrt(a / 2b)
    return a / s + b * s^2 <= tol && x[1] < s < x[end] ? r * s : nothing
end

"Each readout's noise sd: a median over resolved columns."
function _fd_level(cols, m)
    use = [j for j in axes(cols, 1) if cols.status[j] in (:ok, :noisy) &&
                                      cols.entry_noise[j] !== nothing]
    return map(1:m) do i
        v = sort!(filter(isfinite, [cols.entry_noise[j][i] * cols.step[j] for j in use]))
        k = length(v)
        # no sample: no noise end
        k == 0 ? 0.0 : (v[(k + 1) ÷ 2] + v[k ÷ 2 + 1]) / 2 / STENCIL_MEDIAN
    end
end

"Jacobian of `f` at `p` by differences, a column per parameter; `prior` each one's prior weight."
function _fd_jacobian(f, p, e0::FitEval, h; central, hmin, scale, noise, halvings, growth,
                      noise_tol = nothing, prior = nothing)
    noise && noise_tol === nothing && throw(ArgumentError("noise = true needs noise_tol"))
    n, m = length(p), length(e0.y)
    J, nev = zeros(m, n), Ref(0)
    cols = DataFrame(step = Float64[], side = Symbol[], status = Symbol[], noise = Float64[],
                     jump = Float64[], switched = Any[], entry_noise = Any[],
                     steps_tried = Vector{Float64}[], noise_tried = Vector{Float64}[],
                     slope_forward = Any[], slope_backward = Any[], crossed = Any[])
    good(e) = e.ok && e.flags == e0.flags
    for j in 1:n
        runs = Dict{Tuple{Int,Float64},Tuple{FitEval,Float64}}()
        ev = function (k, s)
            haskey(runs, (k, s)) && return runs[(k, s)]
            q = Vector{Float64}(p)
            q[j] += k * s
            nev[] += 1
            runs[(k, s)] = (f(q), abs(q[j] - p[j]))
            return runs[(k, s)]
        end
        hj, tried, nt, best = h[j], Float64[], Float64[], nothing
        w = prior === nothing ? 0.0 : prior[j]
        flat(c) = c[4] === :ok && all(==(0), c[1])
        noisy(c, okay) = !noise || c[4] !== :ok ? (NaN, nothing) : flat(c) ? (0.0, zeros(m)) :
                         _fd_noise(ev, e0.y, okay, c[2], c[1], scale; tol = noise_tol, w)
        function measure(hj)
            c = _fd_col(ev, e0, good, hj, hmin[j], central, halvings, scale, noise_tol !== nothing)
            cr, okay = c[4] === :crossed ? (c[6], e -> e.ok) : (nothing, good)
            if cr !== nothing
                d = _fd_col(ev, e0, okay, c[2], hmin[j], central, halvings, scale)
                c = (d[1:4]..., c[5], nothing, c[7])
            end
            nz, en = noisy(c, okay)
            # a jump within noise_tol and the column's own noise over its slope is crossed
            s = _smax(c[1], scale)
            ns = isnan(nz) ? 0.0 : nz == 0 || w == 0 || s >= w ? nz : nz * w / s
            if cr !== nothing && !(c[5] <= noise_tol + ns)
                c = _fd_col(ev, e0, good, hj, hmin[j], central, halvings, scale)
                cr = nothing
                nz, en = noisy(c, good)
            end
            push!(tried, c[2])
            push!(nt, nz)
            # a clean, nonzero, less noisy retry is kept
            (best === nothing || c[4] === :ok && !flat(c) && (flat(best[1]) || nz < best[2])) &&
                (best = (c, nz, en, cr))
            return c, nz
        end
        for attempt in 0:FD_RETRIES
            c, nz = measure(hj)
            # zero or noisy: a longer step
            (flat(c) || c[4] === :ok && noise && nz > noise_tol) || break
            hj = growth * c[2]
        end
        # noisy at every step: the step its fitted noise and truncation put within noise_tol
        if noise && best[1][4] === :ok && !flat(best[1]) && best[2] > noise_tol
            ha = _fd_aim(tried, nt, noise_tol)
            ha === nothing || ha in tried || ha < hmin[j] || measure(ha)
        end
        (slope, step, side, st, jump, sw, (sf, sb)), nz, en, cr = best
        st === :ok && noise && nz > noise_tol && (st = :noisy)
        st in (:ok, :noisy) && all(==(0), slope) && (st = :zero)
        J[:, j] = slope
        push!(cols, (step, side, st, nz, jump, sw, en, tried, nt, sf, sb, cr))
    end
    return J, cols, nev[]
end

"LM column scale: the largest column norm of J seen, one while zero."
function _lm_scale(J, D)
    cn = [norm(view(J, :, j)) for j in 1:size(J, 2)]
    D === nothing && return [c == 0 ? 1.0 : c for c in cn]
    return max.(D, cn)
end

"Rows of G active at p, within ACTIVE_TOL."
_active_rows(G, h, p) = findall(i -> G[i, :]' * p >= h[i] - ACTIVE_TOL *
                                     (abs(h[i]) + sum(abs.(G[i, :] .* p))), 1:size(G, 1))

"Slack of the rows of G at p; a row crossed by rounding is on its bound."
_slack(G, h, p) = max.(h .- G * p, 0.0)

"The typical noise in ‖r‖² of an sd d per row: 2 r·δ and ‖δ‖²."
_lm_hiss(r, d) = 2 * norm(r .* d) + sum(abs2, d)

"Whether LM stops: the GN step, or its predicted gain, is small."
function _lm_stops(J, r, D, G, h, p, tol, cs = nothing)
    rr = dot(r, r)
    rr == 0 && return true
    x, pred = _lm_gn(J, r, D, G, h, p, cs)
    return norm(D .* x) <= tol * (norm(D .* p) + tol) || pred / rr <= max(tol^2, GAIN_FLOOR)
end

"The constrained Gauss-Newton step at p and its predicted gain; by `cs` where given."
function _lm_gn(J, r, D, G, h, p, cs = nothing)
    c = cs === nothing ? nothing : cs(J, r, GN_DAMPING, G, _slack(G, h, p))
    c === nothing || return c[1], c[2]
    s = _lsi([J; sqrt(GN_DAMPING) .* Diagonal(D)], [r; zeros(length(p))], G, _slack(G, h, p))
    Jd = J * s.x
    return s.x, -(2 * dot(r, Jd) + dot(Jd, Jd))
end

"Whether J's Gauss-Newton step gains under Jc as Jc's own does."
function _lm_probe(J, Jc, r, D, G, s, cs = nothing)
    n = size(J, 2)
    gain(x, k = 0.0) = -(2 * dot(r, Jc * x) + dot(Jc * x, Jc * x) + k)
    c = cs === nothing ? nothing : (cs(J, r, GN_DAMPING, G, s), cs(Jc, r, GN_DAMPING, G, s))
    c === nothing || any(isnothing, c) || return gain(c[1][1], c[1][3]) >= PROBE_GAIN * c[2][2]
    step(K) = _lsi([K; sqrt(GN_DAMPING) .* Diagonal(D)], [r; zeros(n)], G, s).x
    return gain(step(J)) >= PROBE_GAIN * gain(step(Jc))
end

"LM step damped on scale D, or on E's span and null space at light scale Dd."
function _lm_step(J, r, D, Dd, lam, G, g, E)
    n = size(J, 2)
    if !isempty(E)
        Jh = J ./ Dd'
        F = svd(Jh[E, :]; full = true)
        q = count(>(n * eps() * F.S[1]), F.S)
        # ‖Ĵ_E u‖ on E's span, floored; ‖u‖ off it
        M = [Diagonal(max.(F.S[1:q], EXACT_FLOOR * F.S[1])) * F.Vt[1:q, :]; F.Vt[(q + 1):n, :]]
        s = _lsi([Jh; sqrt(lam) .* M], [r; zeros(n)], G ./ Dd', g)
        s.feasible && return s.x ./ Dd
    end
    return _lsi([J; sqrt(lam) .* Diagonal(D)], [r; zeros(n)], G, g).x
end

"LM step holding exact rows E: E's damped step, then rows L on E's null space with curvature C."
function _lm_cstep(J, r, Dd, lam, G, g, E, L, C)
    n = size(J, 2)
    Jh, Gh = J ./ Dd', G ./ Dd'
    F = svd(Jh[E, :]; full = true)
    q = count(>(4 * (length(E) + n) * eps() * F.S[1]), F.S)
    # E's span damped as `_lm_step`'s; its null space held at zero, weighed past rounding
    fl = EXACT_FLOOR * F.S[1]
    M = [sqrt(lam) .* Diagonal(max.(F.S[1:q], fl)) * F.Vt[1:q, :];
         max(1.0, sqrt(lam) * fl) .* F.Vt[(q + 1):n, :]]
    s = _lsi([Jh[E, :]; M], [r[E]; zeros(n)], Gh, g)
    s.feasible || return nothing
    x, k = s.x, 0.0
    if q < n
        # the null space by the light rows and C
        Z, JL, Ch = F.V[:, (q + 1):n], Jh[L, :], C ./ (Dd * Dd')
        H0, a = Symmetric(Z' * (JL' * JL) * Z), Z' * (JL' * (r[L] .+ JL * x))
        H = Symmetric(H0 .+ Z' * Ch * Z)
        ev = eigen(H)
        # curvature that leaves the reduced model not convex is dropped
        keep = ev.values[1] > CURV_FLOOR * max(ev.values[end], 0.0)
        keep || (ev = eigen(H0))
        keep && (a = a .+ Z' * (Ch * x))
        w = max.(ev.values, 0.0) .+ lam
        t = _lsi(Diagonal(sqrt.(w)) * ev.vectors', (ev.vectors' * a) ./ sqrt.(w), Gh * Z,
                 max.(g .- Gh * x, 0.0))
        t.feasible || return nothing
        x = x .+ Z * t.x
        keep && (k = dot(x, Ch * x))
    end
    Jx = Jh * x
    return x ./ Dd, -(2 * dot(r, Jx) + dot(Jx, Jx) + k), k
end

"GN step in G x ≤ g holding rows E: E's least squares, then L and C on E's null space; x′Cx."
function _lm_held(J, r, E, L, C, G, g, D, l = GN_DAMPING)
    n, w = size(J, 2), max(norm(J[E, :]), floatmin())
    # E's rows on their own scale
    e = _lsi([J[E, :] ./ w; sqrt(l) .* Diagonal(D)], [r[E] ./ w; zeros(n)], G, g)
    e.feasible || return nothing
    x = e.x
    Z = nullspace(J[E, :] ./ D') ./ D
    if size(Z, 2) > 0
        R = _lm_root(C)
        M = [J[L, :] * Z; R * Z; sqrt(l) .* (D .* Z)]
        t = _lsi(M, [r[L] .+ J[L, :] * x; R * x; sqrt(l) .* (D .* x)], G * Z,
                 max.(g .- G * x, 0.0))
        t.feasible && (x = x .+ Z * t.x)
    end
    return x, dot(x, C * x)
end

"The exact rows' multipliers at p, against the light rows' gradient and G's active rows."
function _lm_mult(J, r, E, L, GA)
    K = [J[E, :]' GA']
    cn = [c == 0 ? 1.0 : c for c in (norm(view(K, :, j)) for j in axes(K, 2))]
    return -(pinv(K ./ cn') * (J[L, :]' * r[L]) ./ cn)[eachindex(E)]
end

"SR1 update of C by the pair (s, y), skipped where the miss is nearly normal to s."
function _lm_sr1(C, s, y)
    v = y .- C * s
    d = dot(v, s)
    abs(d) > SR1_SKIP * norm(s) * norm(v) || return C
    return Symmetric(C .+ (v * v') ./ d) |> Matrix
end

"Active-row multipliers, the gradient left, and its angle to the columns; E's as equalities."
function _lm_kkt(J, r, G, h, p, E = nothing, L = nothing)
    mu, A = zeros(size(G, 1)), _active_rows(G, h, p)
    g = E === nothing ? J' * r : J[L, :]' * r[L] .+ J[E, :]' * _lm_mult(J, r, E, L, G[A, :])
    isempty(A) || (mu[A] = _nnls(G[A, :]', -g))
    E === nothing || ((J, r) = (J[L, :], r[L]))
    v, nr = abs.(g .+ G' * mu), norm(r)
    # MINPACK's measure: entry over column norm times ‖r‖
    opt = maximum((v[j] == 0 ? 0.0 : v[j] / (norm(view(J, :, j)) * nr) for j in eachindex(v));
                  init = 0.0)
    return mu, maximum(v; init = 0.0), opt
end

"A kink's normal, rank ratio, each piece's GN gain under its cone row and its share of slope noise."
function _lm_kink(pc, r, D, G, s, cs = nothing)
    F, nu = svd((pc.JA .- pc.JB) ./ D'), get(pc, :noise, 0.0) * sqrt(length(D))
    # JA − JB = u n′, above the noise, but for two pieces each off by at most nu = ε √n
    rank = length(F.S) < 2 ? 0.0 : F.S[2] / F.S[1]
    F.S[1] > 2nu && (rank <= maximum(size(pc.JA)) * eps() || F.S[2] <= 2nu) || return nothing
    n, cross = D .* F.V[:, 1], findall(!=(0), pc.side)
    sg = sign.(n[cross]) .* pc.side[cross]
    # crossing columns agree on the side
    !isempty(cross) && all(==(sg[1]), sg) && sg[1] != 0 || return nothing
    n .*= sg[1] / norm(n)
    # A lies where n′d ≥ 0, B where n′d ≤ 0; slopes off by nu fake a gain up to 2 nu ‖r‖ ‖D d‖
    out = map(((pc.JA, -1.0), (pc.JB, 1.0))) do (Js, o)
        c = cs === nothing ? nothing : cs(Js, r, GN_DAMPING, [G; o .* n'], [s; 0.0])
        c === nothing || return (c[2], 2 * nu * norm(r) * norm(D .* c[1]))
        x = _lsi([Js; sqrt(GN_DAMPING) .* Diagonal(D)], [r; zeros(length(n))], [G; o .* n'],
                 [s; 0.0]).x
        Jd = Js * x
        (-(2 * dot(r, Jd) + dot(Jd, Jd)), 2 * nu * norm(r) * norm(D .* x))
    end
    return (; n, rank, gains = first.(out), fake = last.(out), Js = [pc.JA, pc.JB],
            cones = [-1.0 .* n', n'])
end

"A corner of k switching bounds: normals across each, each piece's GN gain under its k cones."
function _lm_corner(pc, r, D, G, s, cs = nothing)
    k, np, n = size(pc.on, 1), size(pc.on, 2), length(D)
    nu = get(pc, :noise, 0.0) * sqrt(n)
    at = Dict(pc.on[:, i] => i for i in 1:np)
    cones, N, rank = [zeros(k, n) for _ in 1:np], zeros(n, k), 0.0
    for i in 1:np, b in 1:k
        pc.on[b, i] || continue
        o = copy(pc.on[:, i])
        o[b] = false
        j = at[o]
        F = svd((pc.Js[i] .- pc.Js[j]) ./ D')
        rk = length(F.S) < 2 ? 0.0 : F.S[2] / F.S[1]
        F.S[1] > 2nu && (rk <= maximum(size(pc.Js[i])) * eps() || F.S[2] <= 2nu) ||
            return nothing
        v, cross = D .* F.V[:, 1], findall(!=(0), view(pc.side, :, b))
        sg = sign.(v[cross]) .* pc.side[cross, b]
        !isempty(cross) && all(==(sg[1]), sg) && sg[1] != 0 || return nothing
        v .*= sg[1] / norm(v)
        # the on piece where v′d ≥ 0
        cones[i][b, :], cones[j][b, :], rank = -v, v, max(rank, rk)
        (o == pc.home || pc.on[:, i] == pc.home) && (N[:, b] = v)
    end
    out = map(1:np) do i
        Gc, gc = [G; cones[i]], [s; zeros(k)]
        c = cs === nothing ? nothing : cs(pc.Js[i], r, GN_DAMPING, Gc, gc)
        x = c === nothing ? _lsi([pc.Js[i]; sqrt(GN_DAMPING) .* Diagonal(D)], [r; zeros(n)], Gc,
                                 gc).x : c[1]
        Jd = pc.Js[i] * x
        (c === nothing ? -(2 * dot(r, Jd) + dot(Jd, Jd)) : c[2], 2 * nu * norm(r) * norm(D .* x))
    end
    return (; n = N, rank, gains = first.(out), fake = last.(out), pc.Js, cones, pc.on)
end

"Pieces placed by linearised surfaces: each piece's GN gain in its region; rows E held by hs."
function _lm_surfaces(pc, r, D, G, s, hs = nothing; E = Int[])
    # one surface: piece 1 off its bound, piece 2 on it
    on = haskey(pc, :on) ? pc.on : BitMatrix([false true])
    k, np, n = size(on, 1), size(on, 2), length(D)
    nu = get(pc, :noise, 0.0) * sqrt(n)
    rr = dot(r, r)
    function solve(i, Cc)
        Gc, gc = [G; pc.cones[i]], [s; pc.crhs[i]]
        c = hs === nothing ? nothing : hs(pc.Js[i], pc.rs[i], Gc, gc, Cc)
        c === nothing || (m = pc.rs[i] .+ pc.Js[i] * c[1]; return c[1], rr - dot(m, m) - c[2], m)
        R = _lm_root(Cc)
        A = [pc.Js[i]; R; sqrt(GN_DAMPING) .* Diagonal(D)]
        o = _lsi(A, [pc.rs[i]; zeros(size(R, 1) + n)], Gc, gc)
        o.feasible || return zeros(n), -Inf, nothing
        x, m = o.x, pc.rs[i] .+ pc.Js[i] * o.x
        return x, rr - dot(m, m) - dot(x, Cc * x), m
    end
    curv = Matrix{Float64}[]
    res = get(pc, :resolution, zeros(k))
    out = map(1:np) do i
        x, gain, m = solve(i, zeros(n, n))
        Cc, held = zeros(n, n), 0.0
        # held surfaces' multipliers: their curvature, and their resolution's share of the gain
        act = m === nothing ? Int[] :
              findall(pc.cones[i] * x .>= pc.crhs[i] .- 1e-12 .* (1 .+ abs.(pc.crhs[i])))
        if !isempty(act)
            Ca, g = pc.cones[i][act, :], -2 .* (pc.Js[i]' * m)
            # E's multipliers drop out on its null space
            Z = isempty(E) ? nothing : nullspace(pc.Js[i][E, :])
            mu = Z === nothing ? _nnls(Ca', g) : _nnls((Ca * Z)', Z' * g)
            held = sum(mu .* res[act])
            if any(H -> any(!=(0), H), pc.hess)
                for (a, b) in enumerate(act)
                    Cc .+= (mu[a] / 2 * (on[b, i] ? 1.0 : -1.0)) .* pc.hess[b]
                end
                x, gain, _ = solve(i, Cc)
            end
        end
        push!(curv, Cc)
        (gain, 2 * nu * norm(r) * norm(D .* x) + held)
    end
    N = -pc.normals ./ [norm(view(pc.normals, :, b)) for b in 1:k]'
    gains, fake = first.(out), last.(out)
    k == 1 && return (; n = vec(N), rank = 0.0, gains = (gains[2], gains[1]),
                      fake = (fake[2], fake[1]), Js = pc.Js[[2, 1]], rs = pc.rs[[2, 1]],
                      cones = pc.cones[[2, 1]], crhs = pc.crhs[[2, 1]], curv = curv[[2, 1]])
    return (; n = N, rank = 0.0, gains, fake, pc.Js, pc.rs, pc.cones, pc.crhs, curv, on)
end

"Bounds switching with a kink, and the active set's gain bound."
_lm_more(pc, kn = (;)) = merge(pc !== nothing && haskey(pc, :coincident) ?
                               (; pc.bound, pc.coincident) : (;),
                               haskey(kn, :kkt) ? (; kn.kkt) : (;))

"Whether the active set's gain bound, if any, is within fl or its noise."
_lm_set(k, fl) = !haskey(k, :kkt) || k.kkt.gain <= max(fl, k.kkt.fake)

"Pieces across each of many surfaces, and the active set's bound on any gain at p."
function _lm_active(pc, r, D, G, s, hs = nothing; E = Int[])
    kn = _lm_surfaces(pc, r, D, G, s, hs; E)
    on, n, k = pc.on, length(D), size(pc.on, 1)
    # the corner the pieces are taken about: p's own, or one asked for
    hm = get(pc, :anchor, pc.home)
    ih = findfirst(==(hm), collect(eachcol(on)))
    L = setdiff(axes(r, 1), E)
    Jh, nu, nr = view(pc.Js[ih], L, :), get(pc, :noise, 0.0) * sqrt(n), norm(r)
    # D's units: home's gradient, each crossing's change of it
    a, C, off = (Jh' * pc.rs[ih][L]) ./ D, zeros(n, k), 0.0
    for b in 1:k
        i = findfirst(σ -> σ[b] != hm[b] && count(σ .!= hm) == 1, collect(eachcol(on)))
        C[:, b] = (view(pc.Js[i], L, :)' * pc.rs[i][L] .- Jh' * pc.rs[ih][L]) ./ D
        v = (hm[b] ? 1.0 : -1.0) .* pc.normals[:, b] ./ D
        v ./= norm(v)
        # a crossing lowering the slope past noise: a ridge
        β = dot(C[:, b], v)
        β < -2 * nu * nr && return merge(kn, (; kkt = (gain = Inf, fake = 0.0, theta = Float64[],
                                                       residual = Inf, ridge = b)))
        off += norm(C[:, b] .- β .* v)
    end
    # θ in [0, 1], μ ≥ 0 on held bounds, E's free
    A = findall(<=(ACTIVE_TOL), s)
    M = [C G[A, :]' ./ D (isempty(E) ? zeros(n, 0) : pc.Js[ih][E, :]' ./ D)]
    m, na = size(M, 2), length(A)
    Gc = [-Matrix(I, k, m); Matrix(I, k, m); zeros(na, k) -Matrix(I, na, na) zeros(na, m - k - na)]
    hc = [zeros(k); ones(k); zeros(na)]
    x = _lsi([M; sqrt(eps()) * max(norm(M), 1.0) * I], [a; zeros(m)], Gc, hc).x
    ε = norm(M * x .+ a)
    # pieces past the flips: zero in the hull of the pieces' own gradients, no sum assumed
    if size(on, 2) > k + 1
        np = size(on, 2)
        H = [reduce(hcat, [(view(pc.Js[i], L, :)' * pc.rs[i][L]) ./ D for i in 1:np]) M[:, k+1:end]]
        mh = size(H, 2)
        Gh = [-Matrix(I, np, mh); ones(1, np) zeros(1, mh - np); -ones(1, np) zeros(1, mh - np);
              zeros(na, np) -Matrix(I, na, na) zeros(na, mh - np - na)]
        y = _lsi([H; sqrt(eps()) * max(norm(H), 1.0) * I], zeros(n + mh), Gh,
                 [zeros(np); 1.0; -1.0; zeros(na)]).x
        norm(H * y) < ε + off && ((ε, off) = (norm(H * y), 0.0))
    end
    # a gain is at most (ε + off)²/σ², σ the prior rows' least
    sg = pc.active >= n ? minimum(svdvals(pc.Js[ih][(end - pc.active + 1):end, :] ./ D')) : 0.0
    gain, fake = sg > 0 ? ((ε + off)^2 / sg^2, (nu * nr * (1 + 4k))^2 / sg^2) : (Inf, 0.0)
    θ = [hm[b] ? 1 - x[b] : x[b] for b in 1:k]
    return merge(kn, (; kkt = (; gain, fake, theta = θ, residual = ε)))
end

"Rows R with R′R the curvature C clamped to its non-negative part; none where C is zero."
function _lm_root(C)
    any(!=(0), C) || return zeros(0, size(C, 1))
    F = eigen(Symmetric(C))
    return Diagonal(sqrt.(max.(F.values, 0.0))) * F.vectors'
end

"The least step in D's norm onto the k surfaces the columns' gaps place; by bound the median."
function _lm_snap(pc, N, D, med)
    m = zeros(size(N, 2))
    for b in axes(N, 2)
        c = findall(j -> pc.side[j, b] != 0 && isfinite(pc.gap[j, b]), axes(N, 1))
        l = length(c)
        l == 0 && return zeros(size(N, 1))
        nd = sort(N[c, b] .* pc.gap[c, b])
        m[b] = med ? (nd[(l + 1) ÷ 2] + nd[l ÷ 2 + 1]) / 2 : sum(nd) / l
    end
    W = N ./ D .^ 2
    return W * ((N' * W) \ m)
end

"Levenberg-Marquardt under bounds and linear inequalities; rows ctl.exact are heavy."
function _lm(p0, residual, jacobian, accepted; G, h, ctl)
    G, h, p = Matrix{Float64}(G), Vector{Float64}(h), Vector{Float64}(p0)
    n = length(p)
    all(G * p .<= h .+ ACTIVE_TOL .* (abs.(h) .+ abs.(G) * abs.(p))) ||
        throw(ArgumentError("_lm needs a start that satisfies G p ≤ h; project it with _lsi"))
    r, ok, aux = residual(p)
    ok || throw(ArgumentError("_lm needs a start whose residual is ok"))
    central, nev = ctl.central, 1
    E = haskey(ctl, :exact) ? collect(Int, ctl.exact) : Int[]
    allunique(E) && all(i -> 1 <= i <= length(r), E) ||
        throw(ArgumentError("_lm needs ctl.exact to hold distinct indices into the residual"))
    L = setdiff(eachindex(r), E)
    ex = haskey(ctl, :exact_rows) ? ctl.exact_rows : :weighted
    ex in (:weighted, :constrained) ||
        throw(ArgumentError("_lm needs ctl.exact_rows to be :weighted or :constrained"))
    # exact rows held: the Lagrangian's Σ rᵢ∇²rᵢ (L) + Σ λᵢ∇²rᵢ (E) learnt by SR1 in C
    con, C = ex === :constrained && !isempty(E), zeros(n, n)
    # crossed trials bisected to the gains' floor, in pieces too; an unreached kink stepped on
    cfl = get(ctl, :cross_floor, false)
    # points made ahead where a caller can
    pre(q, more) = haskey(ctl, :ahead) && ctl.ahead(q, more)
    cs = con ? (K, q, l, Gx, gx, Cx = nothing) ->
                   _lm_cstep(K, q, Dd, l, Gx, gx, E, L, Cx === nothing ? C : C .+ Cx) : nothing
    # a surfaces' piece's step holding E
    hstep = con ? (K, q, Gx, gx, Cx) -> _lm_held(K, q, E, L, C .+ Cx, Gx, gx, D) : nothing
    # the last Jacobian's point, J and kind
    base = nothing
    function learn(J, cen)
        con || return
        # far from E's surface no pair
        near = sum(abs2, view(r, E)) <= sum(abs2, view(r, L))
        if base !== nothing && base[3] == cen && base[1] != p && near
            w = copy(r)
            w[E] = _lm_mult(J, r, E, L, G[_active_rows(G, h, p), :])
            C = _lm_sr1(C, p .- base[1], (J .- base[2])' * w)
        end
        base = near ? (copy(p), J, cen) : nothing
    end
    # ctl.broyden: J moved by the secant of a step its runs are alike at; stops on differences
    upd, bro, sec = get(ctl, :broyden, nothing), false, nothing
    function redo()
        J, njac = jacobian(p, aux, central), njac + 1
        D, Dd = _lm_scale(J, D), _lm_scale(J[L, :], Dd)
        learn(J, central)
        bro = false
        empty!(noise)
    end
    corner(pc) = pc === nothing ? nothing : haskey(pc, :rs) ?
                 (haskey(pc, :active) ? _lm_active : _lm_surfaces)(pc, r, D, G, _slack(G, h, p),
                                                                   hstep; E = con ? E : Int[]) :
                 haskey(pc, :on) ?
                 _lm_corner(pc, r, D, G, _slack(G, h, p), cs) :
                 _lm_kink(pc, r, D, G, _slack(G, h, p), cs)
    kx(x, s) = s === nothing || s[3] == 0 ? 0.0 : dot(x, C * x)
    # a step in piece i of surfaces' pieces at damping l: its model at p, region and curvature
    function pstep(kn, i, l)
        Rc, rp = _lm_root(kn.curv[i]), kn.rs[i]
        Gk, gk = [G; kn.cones[i]], [_slack(G, h, p); kn.crhs[i]]
        hk = con ? _lm_held(kn.Js[i], rp, E, L, C .+ kn.curv[i], Gk, gk, D, l) : nothing
        sk = hk === nothing ? nothing :
             (hk[1], dot(rp, rp) - sum(abs2, rp .+ kn.Js[i] * hk[1]) - hk[2], hk[2])
        x = sk !== nothing ? sk[1] :
            _lm_step([kn.Js[i]; Rc], [rp; zeros(size(Rc, 1))], D, Dd, l, Gk, gk, E)
        Jd = kn.Js[i] * x
        pred = dot(r, r) - (sk === nothing ? sum(abs2, rp .+ Jd) + sum(abs2, Rc * x) :
                            dot(rp, rp) - sk[2])
        return x, pred, sk
    end
    d = haskey(ctl, :noise) ? collect(Float64, ctl.noise) : zeros(length(r))
    length(d) == length(r) || throw(ArgumentError("_lm needs ctl.noise to hold one entry per row"))
    # held exact rows: a row the runs leave unmoved, its Jacobian row zero, carries no noise
    still() = vec(all(==(0), J; dims = 2))
    hiss(r) = con ? (m = .!still(); _lm_hiss(r .* m, d .* m)) : _lm_hiss(r, d)
    heard = any(>(0), d)
    # a GN gain past measuring
    quiet(J) = heard && _lm_gn(J, r, D, G, h, p, cs)[2] <= NOISE_GAIN * hiss(r)
    stops(J) = _lm_stops(J, r, D, G, h, p, ctl.tol, cs)
    J, njac = jacobian(p, aux, central), 1
    D, Dd = _lm_scale(J, nothing), _lm_scale(J[L, :], nothing)
    learn(J, central)
    lam, nu, status, flat = Float64(ctl.lambda0), NIELSEN_GROWTH, :max_iter, false
    prev, slow, need, probe, noise = Inf, 0, SLOW_STEPS, false, NTuple{3,Float64}[]
    trace = DataFrame(objective = Float64[], lambda = Float64[], step = Float64[],
                      gain = Float64[], accepted = Bool[], central = Bool[], evals = Int[])
    # whether p came by a blind step; the kink a stall ended on
    blind, kink, unreached, lost = false, nothing, nothing, false
    # columns' pieces after the slacks' stall, or first under exact rows unless slacks' asked
    cols = !isempty(E) && haskey(ctl, :columns) && !get(ctl, :slack_first, false)
    # a crossed trial's breakpoint: the last point short of p + x
    function bisect(x, Jx, k, l, cen)
        lo, hi, kb, rs, auxs = 0.0, 1.0, 0, r, aux
        pm(a) = -(2 * a * dot(r, Jx) + a^2 * (dot(Jx, Jx) + k))
        fl = max(NOISE_GAIN * hiss(r), max(ctl.tol^2, GAIN_FLOOR) * dot(r, r))
        # on to the gains' floor: the model's gain over the bracket within it
        for t in 1:(cfl ? CROSS_FLOOR_HALVINGS : CROSS_HALVINGS)
            t > CROSS_HALVINGS && abs(pm(hi) - pm(lo)) <= fl && break
            a = (lo + hi) / 2
            pre(p .+ a .* x, () -> (p .+ b .* x for b in ((lo + a) / 2, (a + hi) / 2)))
            rb, okb, auxb = residual(p .+ a .* x)
            nev += 1
            short = okb && !ctl.crossed(aux, auxb)
            push!(trace, (okb ? dot(rb, rb) : NaN, l, a * norm(D .* x), NaN, false, cen, nev))
            short ? ((lo, kb, rs, auxs) = (a, nrow(trace), rb, auxb)) : (hi = a)
        end
        return lo, kb, rs, auxs, pm(lo)
    end
    # p's step at damping l
    function at(l)
        sm = con ? cs(J, r, l, G, _slack(G, h, p)) : nothing
        return p .+ (sm === nothing ? _lm_step(J, r, D, Dd, l, G, _slack(G, h, p), E) : sm[1])
    end
    # past damping l: its undamped step under E, then higher dampings
    function ladder(l, v)
        qs = isempty(E) || l <= GN_DAMPING ? Vector{Float64}[] : [at(GN_DAMPING)]
        for _ in 1:LADDER_AHEAD
            (l, v) = (l * v, 2v)
            l > ctl.lambda_max && break
            push!(qs, at(l))
        end
        return qs
    end
    while true
        bro && (!central && flat || stops(J) || quiet(J)) && redo()
        sec = nothing
        if !central && flat || stops(J) || quiet(J)
            if !central
                x, pg = _lm_gn(J, r, D, G, h, p, cs)
                # told noise, forward differences end on their GN step unless it loses
                if heard && any(!=(0), x)
                    rt, okt, auxt = residual(p .+ x)
                    nev += 1
                    keep = okt && dot(rt, rt) <= dot(r, r) + NOISE_GAIN * hiss(r)
                    push!(trace, (okt ? dot(rt, rt) : NaN, 0.0, norm(D .* x),
                                  okt ? -dot(rt .- r, rt .+ r) / pg : NaN, keep, false, nev))
                    if keep
                        p = p .+ x
                        r, aux = accepted(p, rt, auxt)
                    end
                end
                central, lam, nu = true, Float64(ctl.lambda0), NIELSEN_GROWTH
                J, njac = jacobian(p, aux, true), njac + 1
                D, Dd = _lm_scale(J, D), _lm_scale(J[L, :], Dd)
                learn(J, true)
            end
            stops(J) && (status = :converged; break)
            if quiet(J)
                (blind || njac >= ctl.max_iter) && (status = :converged; break)
                # a central GN gain past measuring: its step blind, J there judging
                x, pg = _lm_gn(J, r, D, G, h, p, cs)
                rt, okt, auxt = residual(p .+ x)
                nev += 1
                push!(trace, (okt ? dot(rt, rt) : NaN, 0.0, norm(D .* x),
                              okt ? -dot(rt .- r, rt .+ r) / pg : NaN, okt, true, nev))
                okt || (status = :converged; break)
                p, blind = p .+ x, true
                r, aux = accepted(p, rt, auxt)
                J, njac = jacobian(p, aux, true), njac + 1
                D, Dd = _lm_scale(J, D), _lm_scale(J[L, :], Dd)
                learn(J, true)
                continue
            end
        end
        if probe && !central
            probe, slow = false, 0
            Jc, njac = jacobian(p, aux, true), njac + 1
            D, Dd = _lm_scale(Jc, D), _lm_scale(Jc[L, :], Dd)
            # forward J stays while its GN step gains as the central one's
            _lm_probe(J, Jc, r, D, G, _slack(G, h, p), cs) ? (need *= 2) : (central = true)
            J = Jc
            learn(J, true)
        end
        njac >= ctl.max_iter && break
        told, loud, held, seen = false, false, false, false
        while true
            sm = con ? cs(J, r, lam, G, _slack(G, h, p)) : nothing
            x = sm === nothing ? _lm_step(J, r, D, Dd, lam, G, _slack(G, h, p), E) : sm[1]
            pt = p .+ x
            pre(pt, () -> ladder(lam, nu))
            rt, okt, auxt = residual(pt)
            nev += 1
            Jd = J * x
            pred = sm === nothing ? -(2 * dot(r, Jd) + dot(Jd, Jd)) : sm[2]
            rho = okt ? -dot(rt .- r, rt .+ r) / pred : NaN
            for _ in 1:(isempty(E) ? 0 : SOC_REPEATS)
                okt && pred > 0 && rho < SOC_GAIN || break
                # an undamped step on what the model missed
                e = rt .- r .- Jd
                sc = con ? _lm_cstep(J, e, Dd, GN_DAMPING, G, _slack(G, h, pt), E, L, zero(C)) :
                     nothing
                xc = sc === nothing ? _lm_step(J, e, D, Dd, GN_DAMPING, G, _slack(G, h, pt), E) :
                     sc[1]
                norm(D .* xc) <= SOC_LENGTH * norm(D .* x) || break
                pc = pt .+ xc
                rc, okc, auxc = residual(pc)
                nev += 1
                rhoc = okc ? -dot(rc .- r, rc .+ r) / pred : NaN
                okc && rhoc > rho || break
                pt, rt, auxt, rho = pc, rc, auxc, rhoc
            end
            # a gain within r's noise is no step: the damping grows
            acc = okt && pred > 0 && rho > 0 && rho * pred > hiss(r)
            # under E an accepted step tries the undamped one from p
            if acc && !isempty(E) && lam > GN_DAMPING
                sg = con ? cs(J, r, GN_DAMPING, G, _slack(G, h, p)) : nothing
                xg = sg === nothing ? _lm_step(J, r, D, Dd, GN_DAMPING, G, _slack(G, h, p), E) :
                     sg[1]
                rg, okg, auxg = residual(p .+ xg)
                nev += 1
                okg && dot(rg, rg) < dot(rt, rt) && ((pt, rt, auxt) = (p .+ xg, rg, auxg))
            end
            x = pt .- p
            push!(trace, (okt ? dot(rt, rt) : NaN, lam, norm(D .* x), rho, acc, central, nev))
            # a first rejected trial past a bound with slacks: the best piece's step, not halving
            if !acc && okt && !seen && haskey(ctl, :surfaces) && ctl.crossed(aux, auxt)
                ps = ctl.surfaces(p, aux, J)
                # columns place one surface; a fan goes to the slacks
                cols && ps !== nothing && ps.bound isa AbstractVector && (cols = false)
                ks = cols ? nothing : corner(ps)
                if ks !== nothing
                    xs, pq = pstep(ks, argmax(collect(ks.gains)), GN_DAMPING)
                    rq, okq, auxq = residual(p .+ xs)
                    nev += 1
                    gq = okq ? -dot(rq .- r, rq .+ r) / pq : NaN
                    aq = okq && pq > 0 && gq > 0 && gq * pq > hiss(r)
                    push!(trace, (okq ? dot(rq, rq) : NaN, GN_DAMPING, norm(D .* xs), gq, aq,
                                  central, nev))
                    aq && ((pt, rt, auxt, pred, x, rho) = (p .+ xs, rq, auxq, pq, xs, gq))
                    acc = aq
                end
            end
            # the first rejected trial past a bound: bisect for its breakpoint, keep the point short
            if !acc && okt && haskey(ctl, :crossed) && ctl.crossed(aux, auxt) && !seen
                seen = true
                lo, kb, rs, auxs, pb = bisect(x, J * x, kx(x, sm), lam, central)
                if kb > 0 && pb > 0 && -dot(rs .- r, rs .+ r) > hiss(r)
                    pt, rt, auxt, pred, x, acc = p .+ lo .* x, rs, auxs, pb, lo .* x, true
                    rho = -dot(rt .- r, rt .+ r) / pred
                    trace.gain[kb], trace.accepted[kb] = rho, true
                end
            end
            loud, held = loud || !okt, held || okt && rho >= MODEL_HELD
            if acc
                # a gain within rounding or tol² ends forward differences
                flat = rho * pred <= max(ctl.tol^2, GAIN_FLOOR) * dot(r, r)
                fac, st = max(NIELSEN_SHRINK, 1 - (2rho - 1)^3), norm(D .* x)
                # held damping, steps not shrinking or E: slow, a probe tests J
                slow = fac >= SLOW_DAMPING && (!isempty(E) || st > SLOW_STEP * prev) ? slow + 1 : 0
                prev = st
                probe = slow >= need
                # a shorter step keeps the stall's evidence
                isempty(noise) || st < noise[end][1] || empty!(noise)
                old = upd === nothing ? nothing : (pt .- p, rt .- r, aux)
                p, blind = pt, false
                r, aux = accepted(pt, rt, auxt)
                old !== nothing && r === rt && upd(old[3], aux) && (sec = old)
                lam *= fac
                nu = NIELSEN_GROWTH
                break
            end
            # a predicted gain hidden by rounding: lengthen the step
            if !told && okt && 0 <= pred <= GAIN_FLOOR * dot(r, r) && lam > GN_DAMPING
                lam *= NIELSEN_SHRINK
                continue
            end
            # evidence: step, unpredicted r, unpredicted ‖r‖²
            dr = okt ? abs(dot(rt, rt) - dot(r, r)) : 0.0
            dr > 0 && push!(noise, (norm(D .* x), norm(rt .- r .- J * x), max(dr - abs(pred), 0.0)))
            # a failed trial clears it
            okt || empty!(noise)
            # once a trial has told, damping only grows
            told = true
            lam *= nu
            nu *= 2
            if lam > ctl.lambda_max && bro
                redo()
                lam, nu, told = Float64(ctl.lambda0), NIELSEN_GROWTH, false
                loud, held = false, false
                continue
            end
            lam > ctl.lambda_max && (status = :stalled; break)
        end
        # a central stall on a kink: each piece's GN gain under its cone row
        stall = status === :stalled && central && haskey(ctl, :pieces)
        pieces(p, aux, J) = cols ? ctl.columns(p, aux, J) : ctl.pieces(p, aux, J)
        pc = stall ? pieces(p, aux, J) : nothing
        kn = corner(pc)
        # the surface off p by the columns' crossing distances: steps onto it, pieces there
        if kn !== nothing && haskey(pc, :gap) && !haskey(pc, :rs)
            cr, last, reach, rs, moved = haskey(ctl, :crossed), Inf, false, 0.0, false
            # under crossed the columns' median: a column bent over its runs misplaces its gap
            function snap(pc, kn)
                kn.n isa AbstractVector || return _lm_snap(pc, kn.n, D, cr)
                c = findall(j -> pc.side[j] != 0 && isfinite(pc.gap[j]), eachindex(kn.n))
                w, nd, l = kn.n ./ D .^ 2, sort(kn.n[c] .* pc.gap[c]), length(c)
                l == 0 && return zero(kn.n)
                md = cr ? (nd[(l + 1) ÷ 2] + nd[l ÷ 2 + 1]) / 2 : sum(kn.n[c] .* pc.gap[c]) / l
                return md / dot(kn.n, w) .* w
            end
            # the last point on p's side short of p + x, by crossed, kept as a snap
            function short(x, sx)
                lo, hi, kb, rb, auxb = 0.0, 1.0, 0, r, aux
                for _ in 1:CROSS_HALVINGS
                    a = (lo + hi) / 2
                    pre(p .+ a .* x, () -> (p .+ b .* x for b in ((lo + a) / 2, (a + hi) / 2)))
                    rq, okq, auxq = residual(p .+ a .* x)
                    nev += 1
                    s = okq && !ctl.crossed(aux, auxq)
                    push!(trace, (okq ? dot(rq, rq) : NaN, 0.0, a * sx, NaN, false, true, nev))
                    s ? ((lo, kb, rb, auxb) = (a, nrow(trace), rq, auxq)) : (hi = a)
                end
                keep = kb > 0 && dot(rb, rb) <= dot(r, r) + hiss(r)
                keep && (trace.accepted[kb] = true)
                return keep, lo, hi, rb, auxb
            end
            # p onto a kept point, pieces there; J stays: off by curvature times the step
            function onto(x, rt, auxt)
                p, moved = p .+ x, true
                r, aux = accepted(p, rt, auxt)
                pc = pieces(p, aux, J)
                kn = corner(pc)
            end
            for k in 1:(cr ? SNAP_ROUNDS : 1)
                x = snap(pc, kn)
                sx = norm(D .* x)
                # the resolution: the first snap's bisected, or where ‖r‖² moves within the floor
                fl = max(NOISE_GAIN * hiss(r), max(ctl.tol^2, GAIN_FLOOR) * dot(r, r))
                fr = fl / (2 * norm((J' * r) ./ D))
                k == 1 && (rs = max(sx / 2^CROSS_HALVINGS, fr))
                # on the surface to rounding, or in fr after a lost snap
                on = sx <= eps() * norm(D .* p) || cr && lost && sx <= fr
                reach = reach || on
                !on && sx < last && all(G * x .<= _slack(G, h, p)) || break
                rt, okt, auxt = residual(p .+ x)
                nev += 1
                tc = cr && okt && ctl.crossed(aux, auxt)
                keep = okt && dot(rt, rt) <= dot(r, r) + hiss(r)
                push!(trace, (okt ? dot(rt, rt) : NaN, 0.0, sx, NaN, keep, true, nev))
                if !keep && cr
                    keep, lo, hi, rt, auxt = short(x, sx)
                    x = lo .* x
                    # a crossed point bracketing the surface within the resolution
                    reach = reach || keep && (hi < 1 || tc) && (hi - lo) * sx <= rs
                end
                keep || break
                last = sx
                onto(x, rt, auxt)
                kn === nothing && break
            end
            # else a crossed point within the resolution or gap left, either way
            if cr && kn !== nothing && !reach
                w = (kn.n isa AbstractVector ? kn.n : vec(sum(kn.n; dims = 2))) ./ D .^ 2
                sx = max(rs, norm(D .* snap(pc, kn)))
                for o in (1.0, -1.0)
                    y = o * sx / norm(D .* w) .* w
                    all(G * y .<= _slack(G, h, p)) || continue
                    rt, okt, auxt = residual(p .+ y)
                    nev += 1
                    reach = okt && ctl.crossed(aux, auxt)
                    push!(trace, (okt ? dot(rt, rt) : NaN, 0.0, sx, NaN, false, true, nev))
                    reach || continue
                    keep, lo, hi, rt, auxt = short(y, sx)
                    keep && lo > 0 && onto(lo .* y, rt, auxt)
                    break
                end
                # a kink off its surface is no certificate: the stall stands, or a piece gains on
                reach || (unreached = sx; cfl || break)
            end
            # no pieces where kept: LM goes on
            if moved && kn === nothing
                status, lam, nu, lost = :max_iter, Float64(ctl.lambda0), NIELSEN_GROWTH, true
                empty!(noise)
            end
        end
        if kn !== nothing
            fl = max(NOISE_GAIN * hiss(r), max(ctl.tol^2, GAIN_FLOOR) * dot(r, r))
            over = kn.gains .- max.(fl, kn.fake)
            # surfaces' pieces name their bounds
            cert(kn, pc) = merge(kn.n isa AbstractVector ? (; kn.n, kn.gains, kn.rank) :
                                 (; kn.n, kn.gains, kn.rank, kn.on),
                                 haskey(kn, :rs) ? (; pc.bound) : (;), _lm_more(pc, kn))
            if all(<=(0), over) && _lm_set(kn, fl)
                unreached === nothing || break
                status, kink = :converged, cert(kn, pc)
                break
            end
            # an active set failing with no piece gaining: pieces about θ's corner, measured
            if haskey(kn, :kkt) && all(<=(0), over) && !isempty(kn.kkt.theta) &&
               haskey(ctl, :join)
                σ = kn.kkt.theta .>= 1 / 2
                pj = σ == get(pc, :anchor, pc.home) ? nothing : ctl.join(p, aux, J, σ)
                kj = pj === nothing || !haskey(pj, :anchor) ? nothing : corner(pj)
                if kj !== nothing
                    pc, kn = pj, kj
                    over = kn.gains .- max.(fl, kn.fake)
                    if all(<=(0), over) && _lm_set(kn, fl)
                        unreached === nothing || break
                        status, kink = :converged, cert(kn, pc)
                        break
                    end
                end
            end
            # LM in the piece that gains until a step is accepted
            i = argmax(over)
            # p's piece first: its slopes on p's side of each surface
            hm = haskey(kn, :on) ? get(pc, :home, nothing) : nothing
            ih = hm === nothing ? nothing : findfirst(==(hm), collect(eachcol(kn.on)))
            ih !== nothing && over[ih] > 0 && (i = ih)
            Js, Ck = kn.Js[i], kn.cones[i]
            # pieces placed by surfaces: the piece's own model at p, its region and curvature
            sf = haskey(kn, :rs)
            lk, nk, gn = Float64(ctl.lambda0), NIELSEN_GROWTH, cfl || sf
            while lk <= ctl.lambda_max
                # first the piece's GN step: within the piece its model holds
                gn && ((lk, gn) = (GN_DAMPING, false))
                Gk, gk = [G; Ck], [_slack(G, h, p); zeros(size(Ck, 1))]
                if sf
                    x, pred, sk = pstep(kn, i, lk)
                else
                    sk = con ? cs(Js, r, lk, Gk, gk) : nothing
                    x = sk !== nothing ? sk[1] : _lm_step(Js, r, D, Dd, lk, Gk, gk, E)
                end
                rt, okt, auxt = residual(p .+ x)
                nev += 1
                Jd = Js * x
                sf || (pred = sk === nothing ? -(2 * dot(r, Jd) + dot(Jd, Jd)) : sk[2])
                rho = okt ? -dot(rt .- r, rt .+ r) / pred : NaN
                acc = okt && pred > 0 && rho > 0 && rho * pred > hiss(r)
                push!(trace, (okt ? dot(rt, rt) : NaN, lk, norm(D .* x), rho, acc, true, nev))
                # a trial past a bound: its breakpoint in place of shrinking steps
                if cfl && !sf && !acc && okt && haskey(ctl, :crossed) && ctl.crossed(aux, auxt)
                    lo, kb, rs, auxs, pb = bisect(x, Jd, sk === nothing ? 0.0 : sk[3], lk, true)
                    if kb > 0 && pb > 0 && -dot(rs .- r, rs .+ r) > hiss(r)
                        x, rt, auxt, acc = lo .* x, rs, auxs, true
                        trace.gain[kb], trace.accepted[kb] = -dot(rt .- r, rt .+ r) / pb, true
                    end
                end
                if acc
                    p, blind, status, nu = p .+ x, false, :max_iter, NIELSEN_GROWTH
                    lam, unreached = lk == GN_DAMPING ? Float64(ctl.lambda0) : lk, nothing
                    r, aux = accepted(p, rt, auxt)
                    empty!(noise)
                    break
                end
                lk = lk == GN_DAMPING ? Float64(ctl.lambda0) : lk * nk
                lk == ctl.lambda0 || (nk *= 2)
            end
            # steps onto surfaces a column step near lost: through p, by slacks' or columns' pieces
            if sf && status === :stalled && get(pc, :near, false)
                kz = corner(merge(pc, (; crhs = zero.(pc.crhs), rs = fill(r, length(pc.rs)))))
                ok(k) = k !== nothing && all(<=(0), k.gains .- max.(fl, k.fake)) && _lm_set(k, fl)
                ok(kz) || !haskey(ctl, :columns) || (kz = corner(ctl.columns(p, aux, J)))
                if ok(kz)
                    status, kink = :converged, cert(kz, pc)
                    break
                end
            end
            if sf && status === :stalled && haskey(ctl, :columns)
                status, lam, nu, cols = :max_iter, Float64(ctl.lambda0), NIELSEN_GROWTH, true
                empty!(noise)
            end
        end
        # a central stall past a crossed bound is no noise: it stands
        status === :stalled && central && seen && break
        # a central stall: within the noise, its GN step blind once
        if status === :stalled && central
            x, pg = _lm_gn(J, r, D, G, h, p, cs)
            # the power of the step at which unpredicted r falls
            fall(a, b) = 0 < b[1] < a[1] && a[2] > 0 && b[2] > 0 ?
                         log(b[2] / a[2]) / log(b[1] / a[1]) : NOISE_FALL
            # a smooth r's falls as the step or faster
            k = length(noise)
            out = any(i -> fall(noise[i - 1], noise[i]) < NOISE_FALL, max(2, k - 1):k)
            nl = out ? max(noise[k - 1][3], noise[k][3]) : 0.0
            within = pg <= NOISE_GAIN * nl
            within && (blind || !heard || njac >= ctl.max_iter) && (status = :converged; break)
            # the Gauss-Newton step: blind within told noise, else kept if it gains
            rt, okt, auxt = residual(p .+ x)
            nev += 1
            gain = okt ? -dot(rt .- r, rt .+ r) : NaN
            push!(trace, (okt ? dot(rt, rt) : NaN, 0.0, norm(D .* x), gain / pg,
                          within ? okt : gain > 0, true, nev))
            # J held, gains under hiss at lengths ≤128× apart, no run failed: noise end
            ends = within || heard && !loud && held
            (within ? okt : gain > 0) || (ends && (status = :converged); break)
            p, blind = p .+ x, within
            r, aux = accepted(p, rt, auxt)
            status, lam, nu = :max_iter, GN_DAMPING, NIELSEN_GROWTH
            empty!(noise)
        end
        # a stall on forward differences moves to central ones
        if status === :stalled
            status, central, lam, nu = :max_iter, true, Float64(ctl.lambda0), NIELSEN_GROWTH
        end
        if sec === nothing
            J, njac = jacobian(p, aux, central), njac + 1
            D, Dd = _lm_scale(J, D), _lm_scale(J[L, :], Dd)
            learn(J, central)
            bro = false
        else
            J = J .+ ((sec[2] .- J * sec[1]) * sec[1]') ./ dot(sec[1], sec[1])
            njac, bro = njac + 1, true
            D, Dd = _lm_scale(J, D), _lm_scale(J[L, :], Dd)
        end
    end
    # held exact rows stepped on past the merit's stop, which light rows set
    moved = false
    for _ in 1:(con && status === :converged ? EXACT_CLOSES : 0)
        w = max(norm(J[E, :]), floatmin())
        e = _lsi([J[E, :] ./ w; sqrt(GN_DAMPING) .* Diagonal(D)], [r[E] ./ w; zeros(n)], G,
                 _slack(G, h, p))
        e.feasible && norm(D .* e.x) > ctl.tol * (norm(D .* p) + ctl.tol) || break
        rt, okt, auxt = residual(p .+ e.x)
        nev += 1
        keep = okt && norm(view(rt, E)) <= norm(view(r, E)) / 2
        push!(trace, (okt ? dot(rt, rt) : NaN, 0.0, norm(D .* e.x), NaN, keep, central, nev))
        keep || break
        p, moved = p .+ e.x, true
        r, aux = accepted(p, rt, auxt)
    end
    central && !moved && !bro || ((J, njac) = (jacobian(p, aux, true), njac + 1))
    # held exact rows end without a stall: a kink at the end certified on the whole residual
    if con && status === :converged && kink === nothing && haskey(ctl, :pieces)
        pc = cols && haskey(ctl, :columns) ? ctl.columns(p, aux, J) : ctl.pieces(p, aux, J)
        cs = nothing
        kn = corner(pc)
        fl = max(NOISE_GAIN * hiss(r), max(ctl.tol^2, GAIN_FLOOR) * dot(r, r))
        holds(k) = k !== nothing && all(<=(0), k.gains .- max.(fl, k.fake)) && _lm_set(k, fl)
        # surfaces near p: pieces through p, as at a stall
        if !holds(kn) && pc !== nothing && haskey(pc, :rs) && get(pc, :near, false)
            kn = corner(merge(pc, (; crhs = zero.(pc.crhs), rs = fill(r, length(pc.rs)))))
        end
        if holds(kn)
            kink = merge(kn.n isa AbstractVector ? (; kn.n, kn.gains, kn.rank) :
                         (; kn.n, kn.gains, kn.rank, kn.on), haskey(kn, :rs) ? (; pc.bound) : (;),
                         _lm_more(pc, kn))
        end
    end
    mu, kkt, opt = con ? _lm_kkt(J, r, G, h, p, E, L) : _lm_kkt(J, r, G, h, p)
    return (; p, r, aux, J, mu, kkt, opt, status, trace, iterations = njac, kink, unreached)
end
