# Baseline calibration, a fit's diagnostics: responses, identification, contributions, refits.

"An orthonormal basis of the free parameters: those in `held` on their bounds, rows C active."
function _bd_free(np, held, C)
    Id = Matrix{Float64}(I, np, np)
    size(C, 1) == 0 && return Id[:, setdiff(1:np, held)]
    F = svd([Id[held, :]; C]; full = true)
    r = count(>(np * eps() * maximum(F.S; init = 0.0)), F.S)
    return F.V[:, (r + 1):np]
end

"Whether row i of Z holds weight: a parameter the subspace frees."
_bd_frees(Z) = vec(sum(abs2, Z; dims = 2)) .> sqrt(eps())

"Per row of Z, the diagonal of Z (Z'A'AZ)^-1 Z', by the SVD of A Z, of full column rank."
function _bd_var(A, Z)
    size(Z, 2) == 0 && return fill(NaN, size(Z, 1))
    F = svd(A * Z)
    return vec(sum(abs2, Z * F.V ./ F.S'; dims = 2))
end

"The combination x scaled so its largest loading is one."
_bd_unit(x) = x ./ x[argmax(abs.(x))]

"Identification on the free subspace Z: generalised eigenpairs of (J./sd)'(J./sd) and P'P."
function _bd_identify(names, Js, P, Z)
    m, n = size(Js, 1), size(Z, 2)
    # baseline_design refuses a prior_sd that is not positive and finite, so P has full rank
    n == 0 || minimum(svdvals(P * Z)) > 0 || error("the prior rows are rank-deficient on Z")
    free = _bd_frees(Z)
    post, prior = _bd_var([Js; P], Z), _bd_var(P, Z)
    sh = [free[i] ? 1 - post[i] / prior[i] : NaN for i in eachindex(names)]
    ra = [free[i] ? sqrt(post[i] / prior[i]) : NaN for i in eachindex(names)]
    pars = DataFrame(name = names, free = free, share = sh, posterior_over_prior = ra)
    cmb = DataFrame(share = Float64[], singular_value = Float64[], loadings = Vector{Float64}[])
    if n > 0
        M = [Js; P] * Z
        F = svd(M)
        # the targets' block of M's range: its singular vectors split the targets from the prior
        U = svd(F.U[1:m, :]; full = true)
        # past the block's rank the targets move a combination by rounding alone: share 0
        r = count(>(max(m, n) * eps()), U.S)
        for (k, x) in enumerate(eachcol(Z * F.V * Diagonal(1 ./ F.S) * U.V))
            a, b = k <= r ? norm(Js * x) : 0.0, norm(P * x)
            push!(cmb, (a^2 / (a^2 + b^2), a / b, _bd_unit(x)))
        end
        sort!(cmb, :share)
    end
    return (; singular_values = sort(cmb.singular_value; rev = true), parameters = pars,
            combinations = cmb)
end

"Per target row and column, the noise of a slope: the stencil's, and its value's rounding over h."
function _bd_noise(cols, y, tv)
    N = zeros(length(y), nrow(cols))
    for j in axes(N, 2)
        en = cols.entry_noise[j]
        e = en === nothing ? zeros(length(y)) : coalesce.(replace(en, NaN => 0.0), 0.0)
        N[:, j] = e .+ ZERO_ROUNDING .* max.(abs.(y), abs.(tv)) ./ cols.step[j]
    end
    return N
end

"Whether each column moves some target beyond its noise N."
_bd_responds(J, N) = [any(i -> abs(J[i, j]) > N[i, j], axes(J, 1)) for j in axes(J, 2)]

"Columns inert at the solution: resolved there, and moving no target beyond their noise."
_bd_inert(cols, J, N) = .!_bd_responds(J, N) .& in.(cols.status, Ref((:ok, :noisy, :zero)))

"Columns crossing a certified kink: in a normal or a side of it; the kink line tells them."
_bd_crossing(k) = k === nothing ? false :
                  vec(any(abs.(k.n) .> 0; dims = 2)) .|
                  (hasproperty(k, :side) ? vec(any(k.side .!= 0; dims = 2)) : false)

"The bounds switching with a kink's at its point, as text."
_bd_along(pc) = haskey(pc, :coincident) ? ", with $(length(pc.coincident)) run bounds switching "*
    "with it there" : ""

"A run bound (period, variable, bound) as text; several joined by and."
_bd_bound(b::Tuple) = "$(b[2]) in period $(b[1]) at its $(b[3])"
_bd_bound(bs::AbstractVector) = join(_bd_bound.(bs), " and ")

"Periods as text: a run of them as first-last, else listed."
_bd_periods(ts) = length(ts) > 1 && ts == first(ts):last(ts) ? "periods $(first(ts))-$(last(ts))" :
                  "period$(length(ts) > 1 ? "s" : "") $(join(ts, ", "))"

"The run bounds in rb on column j's keys and periods, as text; empty where none is."
function _bd_held(ds, rb, j)
    b = findfirst(g -> j in g, ds.pcols)
    blk, i = ds.blocks[b], j - first(ds.pcols[b]) + 1
    ks = blk.across === :each ? blk.keys[blk.gof .== mod1(i, blk.n)] : blk.keys
    # the periods its path moves in: where its log factor changes
    ts = sort!(unique!([t for (cs, R) in ds.rows for (a, c) in enumerate(cs) if c == j
                        for t in 2:size(R, 1) if R[t, a] != R[t - 1, a]]))
    idx(v) = (m = match(r"\[(.*)\]$", v); m === nothing ? String[] :
              strip.(split(m[1], ","), Ref(['(', ')', '"', ' '])))
    on = [r for r in eachrow(rb) if r.period in ts && any(k -> any(in(idx(r.variable)), k), ks)]
    vb = unique([(r.variable, r.bound) for r in on])
    return join(["$v at its $bd bound in $(_bd_periods(sort([r.period for r in on
                                                            if (r.variable, r.bound) == (v, bd)])))"
                 for (v, bd) in vb], ", ")
end

"The response table: slopes at the start and the solution, in sd per prior sd, sign changes."
function _bd_response(ds, J0, J1, N0, N1, s0, s1, held = fill("", length(ds.names)))
    tg = ds.targets
    df = DataFrame(parameter = String[], target = String[], at_start = Float64[],
                   at_solution = Float64[], at_start_sd = Float64[], at_solution_sd = Float64[],
                   sign_change = Bool[], responds = Bool[], held_by = String[])
    # a column that moves no target beyond its noise at the solution: an inert instrument
    rs = _bd_responds(J1, N1)
    for j in eachindex(ds.names), i in axes(J1, 1)
        a, b = J0[i, j], J1[i, j]
        ch = sign(a) != sign(b) && abs(a) > N0[i, j] && abs(b) > N1[i, j]
        push!(df, (ds.names[j], tg.name[i], a, b, a * s0[j] / tg.sd[i], b * s1[j] / tg.sd[i],
                   ch, rs[j], rs[j] ? "" : held[j]))
    end
    return df
end

"Each instrument's contribution to the target rows and watches, from runs at parts of p."
function _bd_contributions(c, p, J, Jw, known, meas)
    ds = c.ds
    nr = nrow(ds.targets) + nrow(ds.watch)
    seen = Dict{Vector{Float64},Tuple{Vector{Float64},String}}(known)
    _dv_points!(c, [q for q in _dv_contrib_points(ds, p) if !haskey(seen, q)], meas)
    at(q) = get!(seen, q) do
        e, a = _bf_eval(c, q, meas)
        e.ok ? ([e.y; _bl_watch_read(ds, a.res, c.mm)], "") : (fill(NaN, nr), e.why)
    end
    names = [ds.targets.name; ds.watch.name]
    z = zeros(length(p))
    (y0, why), yp = at(z), first(at(p))
    notes = isempty(why) ? String[] : ["the run with no instrument is not usable: $why"]
    tab = DataFrame(instrument = String[], name = String[], linear = Float64[],
                    alone = Float64[], without = Float64[])
    alone = zeros(nr)
    for (b, blk) in enumerate(ds.blocks)
        g = ds.pcols[b]
        qa, qw = copy(z), copy(p)
        qa[g], qw[g] = p[g], zeros(length(g))
        (ya, wa), (yw, ww) = at(qa), at(qw)
        for (k, x) in (("alone", wa), ("without", ww))
            isempty(x) || push!(notes, "instrument \"$(blk.label)\": the run $k is not usable: $x")
        end
        lin = [J[:, g] * p[g]; Jw[:, g] * p[g]]
        alone .+= ya .- y0
        append!(tab, DataFrame(instrument = blk.label, name = names, linear = lin,
                               alone = ya .- y0, without = yp .- yw))
    end
    tot = DataFrame(name = names, total = yp .- y0, interaction = yp .- y0 .- alone)
    return (; instruments = tab, totals = tot, notes)
end

"The design ds with the fields in kw replaced."
_bd_with(ds; kw...) = BaselineDesign((get(kw, f, getfield(ds, f))
                                      for f in fieldnames(BaselineDesign))...)

"The design with every prior sd times k."
_bd_rescaled(ds, k) = _bd_with(ds; esd = ds.esd .* k)

"The design with its prior mean moved by d in the parameters."
_bd_shifted(ds, d) = _bd_with(ds; e0 = ds.e0 .+ ds.E * d, p0 = ds.p0 .+ d)


"The texts of a refit's shortfalls: its solver's stop and the exact targets it misses."
function _bd_short(c, o, y)
    tg = c.ds.targets
    tgt = DataFrame(name = tg.name, exact = tg.exact, met = abs.(y .- tg.value) .<= tg.sd,
                    miss_sd = (y .- tg.value) ./ tg.sd)
    kk = DataFrame(variable = String[], period = Int[], bound = Symbol[])
    return last.(_bf_shortfalls(c, o.status, (o.iterations, false, kk), tgt, String[], String[],
                                String[], DataFrame()))
end

"A refit under d2 from a point and its run, the solution by default: end, values, shortfalls."
function _bd_refit(c, d2, (cells, out, jh, meas, measures, level); from = nothing)
    haskey(c, :seq) && return c.seq.refit(c, d2, something(from, (out.p, out.aux)))
    c2 = _with(c, (; ds = d2))
    n0, tg = c.runs[], c.ds.targets
    q, a = something(from, (out.p, out.aux))
    o, _ = _bf_lm(c2, cells, q, (a.ev, a), a.meas, jh, meas, level, measures; close = false)
    y = o.aux.ev.y
    sf = _bd_short(c2, o, y)
    return (; o, y, w = _bl_watch_read(c.ds, o.aux.res, c.mm), sf, runs = c.runs[] - n0,
            met = all(abs.(y .- tg.value)[tg.exact] .<= tg.sd[tg.exact]))
end

"Warn that the refit `what` falls short, by its shortfalls sf."
_bd_warn(what, sf) = @warn "fit_baseline: the refit $what falls short: $(join(sf, "; ")); \
    fit.sensitivity marks its values not usable"

"Values under tight, fitted and loose priors, and their spread over the usable ones."
function _bd_spread(names, tight, fitted, loose, use)
    vs = hcat(use[1] ? tight : fill(NaN, length(fitted)), fitted,
              use[2] ? loose : fill(NaN, length(fitted)))
    sp = [(x = filter(!isnan, r); isempty(x) ? NaN : maximum(x) - minimum(x)) for r in eachrow(vs)]
    return DataFrame(name = names, tight = tight, fitted = fitted, loose = loose, spread = sp)
end

"Under :scale: how the balance of targets and priors moves the fit; narrow at shares 0 and 1."
function _bd_scale(c, args, w)
    ds, out = c.ds, args[2]
    k, tg = ds.spec.sensitivity_factor, ds.targets
    fits = DataFrame(refit = Symbol[], factor = Float64[], status = Symbol[], met = Bool[],
                     usable = Bool[], runs = Int[], iterations = Int[], shortfalls = String[])
    vals = Dict{Symbol,Any}()
    _dv_ahead!(c, [cw -> _bd_refit(cw, _bd_rescaled(cw.ds, f), args) for f in (1 / k, k)])
    for (nm, f) in ((:tight, 1 / k), (:loose, k))
        r = _bd_refit(c, _bd_rescaled(ds, f), args)
        isempty(r.sf) || _bd_warn("with every prior_sd times $f", r.sf)
        push!(fits, (nm, f, r.o.status, r.met, isempty(r.sf), r.runs, r.o.iterations,
                     join(r.sf, "; ")))
        vals[nm] = (r.o.p, r.y, r.w)
    end
    use = (fits.usable[1], fits.usable[2])
    t(i, names, x) = _bd_spread(names, vals[:tight][i], x, vals[:loose][i], use)
    return (; refits = fits, parameters = t(1, ds.names, out.p),
            targets = t(2, tg.name, out.aux.ev.y), watch = t(3, ds.watch.name, w))
end

"Per row: the fitted value, its range over the usable refits and the first-order one."
function _bd_envelope(names, x, ms, D)
    lo = [minimum([x[i]; [m[i] for m in ms]]) for i in eachindex(x)]
    hi = [maximum([x[i]; [m[i] for m in ms]]) for i in eachindex(x)]
    isempty(ms) && (lo .= NaN; hi .= NaN)
    d = isempty(D) ? zeros(length(x)) : vec(maximum(abs, reduce(hcat, D); dims = 2))
    return DataFrame(name = names, fitted = x, low = lo, high = hi, first_low = x .- d,
                     first_high = x .+ d)
end

"The Gauss-Newton step from the solution under the bounds, with the prior mean shifted to d2."
function _bd_gn(c, out, M, d2)
    G, h, _ = _bf_constraints(c.ds)
    r = _bf_resid(_with(c, (; ds = d2)), out.p, out.aux.ev)
    st = haskey(c, :seq) ? c.seq.step(M, r, G, _slack(G, h, out.p)) :
         _lsi(M, r, G, _slack(G, h, out.p)).x
    return st, r
end

"A side of a combination the prior alone sets: the first-order point, read without a run."
function _bd_prior_side(c, args, sg, dir)
    ds, out, x = c.ds, args[2], c.ds.spec.sensitivity_shift
    M = [args[3].J ./ c.sd; _bf_prior(ds, out.p)[2]]
    st, _ = _bd_gn(c, out, M, _bd_shifted(ds, sg * x .* dir))
    return (; tier = :prior, shift = x, p = out.p .+ st)
end

"One side of a weak combination: its first-order point, a run there, a refit from it, halving."
function _bd_side(c, args, (k, sg, dir), fits)
    ds, out, jh, level = c.ds, args[2], args[3], args[6]
    p, aux = out.p, out.aux
    M = [jh.J ./ c.sd; _bf_prior(ds, p)[2]]
    hiss(r) = _lm_hiss(r, [level; zeros(size(M, 1) - length(level))])
    x, tier, sf = ds.spec.sensitivity_shift, :cut, String[]
    for a in 0:SHIFT_HALVINGS
        d2 = _bd_shifted(ds, sg * x .* dir)
        c2 = _with(c, (; ds = d2))
        # the Gauss-Newton point of the shifted objective from the solution, under the bounds
        st, r = _bd_gn(c, out, M, d2)
        p1, n0 = p .+ st, c.runs[]
        e1, a1 = _bf_eval(c, p1, aux.meas)
        if !e1.ok
            sf = ["its run at the first-order point is not usable: $(e1.why)"]
            push!(fits, (k, sg, x, :run, :failed, NaN, false, c.runs[] - n0, 0, only(sf)))
            tier = :cut
        else
            pred = sum(abs2, r) - sum(abs2, r .+ M * st)
            act = sum(abs2, r) - sum(abs2, _bf_resid(c2, p1, e1))
            # the solver's measure: the predicted change held, or both lie within the hiss
            ok = pred > hiss(r) ? act / pred >= MODEL_HELD : abs(act - pred) <= hiss(r)
            push!(fits, (k, sg, x, :run, :ok, act / pred, ok, c.runs[] - n0, 0, ""))
            ok && return (; tier = :linear, shift = x, p = p1, y = e1.y,
                          w = _bl_watch_read(ds, a1.res, c.mm))
            sf = ["its run at the first-order point changes the objective by \
                  $(_bd_n(act / pred)) of the predicted change, below MODEL_HELD = $MODEL_HELD"]
            fits.shortfalls[end] = only(sf)
            tier = :unusable
            # a refit only where the spec asks for it, under the spec's own tol and max_iter
            if ds.spec.shift_refit === :refit
                a1x = (; ev = e1, meas = aux.meas, a1.recs, a1.res)
                q = _bd_refit(c, d2, args; from = (p1, a1x))
                u = q.o.status === :converged && q.met
                push!(fits, (k, sg, x, :refit, q.o.status, NaN, u, q.runs, q.o.iterations,
                             join(q.sf, "; ")))
                u && return (; tier = :refit, shift = x, q.o.p, q.y, q.w)
                isempty(q.sf) || (sf = q.sf)
            end
        end
        a == SHIFT_HALVINGS && @warn "fit_baseline: no shift of the prior mean along combination \
            $k of sign $sg is usable after $SHIFT_HALVINGS halvings: $(join(sf, "; ")); \
            fit.sensitivity marks its values not usable"
        x /= 2
    end
    return (; tier, shift = NaN, p = nothing, y = nothing, w = nothing)
end

"Under :shift: per weak combination and side, the prior mean moved along it, in tiers."
function _bd_shift(c, args, w, Jw, ident, s, (G, h, act))
    ds, out = c.ds, args[2]
    p, m, cm = out.p, ds.p0, ident.combinations
    comb = DataFrame(combination = Int[], share = Float64[], refit = Bool[], minus = Float64[],
                     fitted = Float64[], plus = Float64[], range = Float64[],
                     shift_minus = Float64[], shift_plus = Float64[], tier_minus = Symbol[],
                     tier_plus = Symbol[], first_order_range = Float64[], bound_limited = Bool[])
    fits = DataFrame(combination = Int[], sign = Int[], shift = Float64[], stage = Symbol[],
                     status = Symbol[], rho = Float64[], usable = Bool[], runs = Int[],
                     iterations = Int[], shortfalls = String[])
    ms, D = Any[], Vector{Float64}[]
    # a combination the prior alone sets moves one for one with its prior mean: no run checks it
    _dv_ahead!(c, [cw -> _bd_side(cw, args, x, similar(fits, 0))
                   for x in _dv_sides(cm[cm.share .!= 0, :], s)])
    for (k, r) in enumerate(eachrow(cm))
        # the combination as a unit vector in the prior's sd units z = (p - m) ./ s
        v = r.loadings ./ s
        v ./= norm(v)
        z(q) = dot(v, (q .- m) ./ s)
        # along a generalised eigenvector the fit moves (1 - share) of a shift of the prior mean
        isnan(r.share) || push!(D, haskey(c, :seq) ? c.seq.first(s .* v) :
                                   (1 - r.share) .* s .* v)
        weak = r.share < WEAK_SHARE
        mv, hs, ts, bl = [NaN, NaN], [NaN, NaN], [:none, :none], false
        for (i, sg) in enumerate(weak ? (-1, 1) : ())
            e = r.share == 0 ? _bd_prior_side(c, args, sg, s .* v) :
                _bd_side(c, args, (k, sg, s .* v), fits)
            ts[i] = e.tier
            e.p === nothing && continue
            # the shifted mean outside the bounds or rows, or a bound met that the fit is off
            d = sg * e.shift .* s .* v
            bl = bl || any(G * (m .+ d) .> h) || any(_bf_active(G, h, e.p) .& .!act)
            mv[i], hs[i] = z(e.p), e.shift
            # the envelope holds runs; a first-order side is in the first-order range
            e.tier === :prior || push!(ms, (e.p, e.y, e.w))
        end
        push!(comb, (k, r.share, weak, mv[1], z(p), mv[2], mv[2] - mv[1], hs[1], hs[2], ts[1],
                     ts[2], 2 * (1 - r.share), bl))
    end
    env(i, names, x, M) = _bd_envelope(names, x, [y[i] for y in ms], [M * d for d in D])
    np = length(p)
    return (; combinations = comb, refits = fits,
            parameters = env(1, ds.names, p, Matrix{Float64}(I, np, np)),
            targets = env(2, ds.targets.name, out.aux.ev.y, args[3].J),
            watch = env(3, ds.watch.name, w, Jw))
end

"The diagnostics at a fit's solution: responses, identification, contributions, refits, kink."
function _bd_diagnostics(c, out, p0, jh, dx, w, held, (G, h, act), meas, measures)
    ds, p, tg = c.ds, out.p, c.ds.targets
    Id = Matrix{Float64}(I, length(p), length(p))
    P1 = _bf_prior(ds, p)[2]
    s0, s1 = sqrt.(_bd_var(_bf_prior(ds, p0)[2], Id)), sqrt.(_bd_var(P1, Id))
    rb = _bf_run_bounds(out.aux.res, c.T)
    cr = _bd_crossing(out.kink) .& trues(length(p))
    response = _bd_response(ds, dx.J0, jh.J, _bd_noise(dx.scols, dx.e0.y, tg.value),
                            _bd_noise(jh.cols, out.aux.ev.y, tg.value), s0, s1,
                            [cr[j] ? "" : _bd_held(ds, rb, j) for j in eachindex(p)])
    # the rows of A are G's last
    Z = _bd_free(length(p), held, ds.A[act[(end - size(ds.A, 1) + 1):end], :])
    identification = _bd_identify(ds.names, jh.J ./ c.sd, P1, Z)
    known = Dict(p => ([out.aux.ev.y; w], ""))
    # the start's run counts where it ran under the solution's measurement
    dx.m0 === out.aux.meas &&
        (known[p0] = ([dx.e0.y; _bl_watch_read(ds, dx.a0.res, c.mm)], ""))
    Jw = _bf_wslopes(jh, w)
    contributions = _bd_contributions(c, p, jh.J, Jw, known, out.aux.meas)
    sp = ds.spec
    args = (dx.cells, out, jh, meas, measures, dx.noise.used ./ c.sd)
    on = sp.uncertainty === :sensitivity
    kink = hasproperty(out, :kink) ? out.kink : nothing
    pc = kink === nothing ? nothing :
         _bf_pieces(c, jh, p, out.aux, args[6]; surfaces = hasproperty(kink, :bound))
    if pc !== nothing && haskey(pc, :on)
        # the active set's pieces: the one with the most bounds active
        n, ia = nrow(tg), something(findfirst(all, eachcol(pc.on)),
                                    argmax(vec(sum(pc.on; dims = 1))))
        # the main table on the piece where every bound is active, the others in the kink record
        identification = _bd_identify(ds.names, pc.Js[ia][1:n, :], P1, Z)
        kink = merge(kink, (; gains = kink.gains .+ 0.0, pc.bound, pc.side, pc.gap,
                            slope_noise = pc.noise, placed = haskey(pc, :rs) ? :slack : :columns,
                            identification_off = [_bd_identify(ds.names, J[1:n, :], P1, Z)
                                                  for (i, J) in enumerate(pc.Js) if i != ia]))
        @info "fit_baseline: the fit converged on a kink, $(_bd_bound(pc.bound)) switching at \
            the solution$(_bd_along(pc)); fit.identification holds the piece with them all \
            active, fit.kink the others$(_ets_placed_hint(c.mm.opts, pc.bound, haskey(pc, :rs)))"
    elseif pc !== nothing
        n = nrow(tg)
        # the main table on the piece where the bound is active, the other in the kink record
        identification = _bd_identify(ds.names, pc.JA[1:n, :], P1, Z)
        # a gain of -0.0 is zero: stored and told unsigned
        kink = merge(kink, (; gains = kink.gains .+ 0.0, pc.bound, pc.side, pc.gap,
                            slope_noise = pc.noise, placed = haskey(pc, :rs) ? :slack : :columns,
                            identification_off = _bd_identify(ds.names, pc.JB[1:n, :], P1, Z)))
        t, v, b = pc.bound
        @info "fit_baseline: the fit converged on a kink, $v in period $t at its $b switching at \
            the solution$(_bd_along(pc)); fit.identification holds the piece with it active, \
            fit.kink the other\
            $(_ets_placed_hint(c.mm.opts, [pc.bound], haskey(pc, :rs)))"
    end
    sensitivity = on ? (; shift = sp.sensitivity === :scale ? nothing :
                              _bd_shift(c, args, w, Jw, identification, s1, (G, h, act)),
                        scale = sp.sensitivity === :shift ? nothing : _bd_scale(c, args, w)) :
                  nothing
    return (; response, identification, contributions, sensitivity, kink)
end

"The notes of a fit's report: noise, sign changes, inert columns, unusable runs and refits."
function _bd_notes(f)
    out = copy(f.design.notes)
    s = f.design.spec
    for r in eachrow(f.noise)
        s0, s1 = max(r.start, r.rounding), max(r.solution, r.rounding)
        r.start > 0 && s1 > NOISE_GAIN * s0 && push!(out, "target row \"$(r.name)\": \
            its noise at the solution, $(_bd_n(r.solution)), is above NOISE_GAIN = \
            $NOISE_GAIN times the start's, $(_bd_n(r.start)); its last digits are \
            less sure than the fit's stop assumed")
    end
    re = f.reentry
    # a re-entry that moved nothing is not told: its trigger fires on equal noise too
    re === nothing || re.p == f.p && re.status === f.status || push!(out, "the noise at the \
        solution fell below the start's by more than NOISE_GAIN = $NOISE_GAIN, so the solver went \
        on at that level: p moved by $(_bd_n(maximum(abs, f.p .- re.p))) at most, status \
        $(re.status) to $(f.status)")
    for r in eachrow(f.response[f.response.sign_change, :])
        push!(out, "parameter \"$(r.parameter)\": its slope on \"$(r.target)\" changes sign from \
            the start to the solution")
    end
    ds = f.design
    cr = _bd_crossing(f.kink) .& trues(length(ds.names))
    for nm in unique(f.response.parameter[.!f.response.responds])
        j = findfirst(==(nm), ds.names)
        # a column crossing the kink is told by the kink line, not as inert
        cr[j] && continue
        h = first(f.response.held_by[f.response.parameter .== nm])
        # resolved there: inert, held at its prior; failed or kinked: only its slopes are told
        f.columns.status[j] in (:ok, :noisy, :zero) || (push!(out, "parameter \"$nm\" moves \
            no target beyond its noise at the solution"); continue)
        push!(out, "parameter \"$nm\" moves no target beyond its noise at the solution, so it \
            is inert there and ends $(_bd_n(f.p[j] - ds.p0[j])) from its prior mean\
            $(isempty(h) ? "" : "; the run holds $h")")
    end
    nt, rsp = s.noise_tol, Set(f.response.parameter[f.response.responds])
    for (j, nm) in enumerate(ds.names)
        a, b = f.start_columns[j, :], f.columns[j, :]
        # unresolved at the start, resolved and responding at the solution: no shortfall
        a.status in (:noisy, :kinked, :failed) || a.status === :ok && isnan(a.noise) || continue
        b.status === :ok && !(b.noise > nt) && nm in rsp || continue
        why = a.status === :noisy ? "its column's noise over its slope \
              $(_bf_list(a.noise_tried)) at steps $(_bf_list(a.steps_tried)), above noise_tol = \
              $nt" : a.status === :kinked ? "a run bound switching on both sides of every step \
              tried" : a.status === :failed ? "its runs failing on both sides of every step \
              tried" : "its noise unmeasured"
        push!(out, "parameter \"$nm\" is unresolved at the start, $why, and resolved at the \
            solution at step $(_bd_n(b.step))")
    end
    g = f.growth
    if g !== nothing
        rt = g.ratios
        for r in unique(first(k) for b in ds.blocks if b.driver === :wint for k in b.keys)
            u = rt.max_change[(rt.region .== r) .& (rt.measure .== :unemployment)]
            length(u) == 1 && push!(out, "region \"$r\": the growth verdict holds the laws given \
                its fitted wage intercept and does not judge that intercept; its unemployment \
                changes by $(_bd_n(only(u))) over the horizon")
        end
    end
    append!(out, f.contributions.notes)
    sn = f.sensitivity
    if sn !== nothing && sn.scale !== nothing
        for r in eachrow(sn.scale.refits[.!sn.scale.refits.usable, :])
            push!(out, "the refit with every prior_sd times $(r.factor) falls short: \
                $(r.shortfalls)")
        end
    end
    if sn !== nothing && sn.shift !== nothing
        cm, rf = sn.shift.combinations, sn.shift.refits
        po = cm.combination[cm.tier_minus .=== :prior]
        isempty(po) || push!(out, "combination$(length(po) > 1 ? "s" : "") $(join(po, ", ")): \
            set by the prior alone, past the $(nrow(f.targets)) target rows; a shift of the prior \
            mean moves each one for one, its range read at first order without a run")
        for r in eachrow(cm), (sg, t) in ((-1, r.tier_minus), (1, r.tier_plus))
            t in (:cut, :unusable) || continue
            x = rf[(rf.combination .== r.combination) .& (rf.sign .== sg), :]
            push!(out, "combination $(r.combination): no shift of sign $sg is usable after \
                $SHIFT_HALVINGS halvings, the last ending $t: $(x.shortfalls[end])")
        end
        for r in eachrow(sn.shift.combinations[sn.shift.combinations.bound_limited, :])
            push!(out, "combination $(r.combination): a shifted prior mean meets a bound or \
                row, so its range is bound-limited")
        end
    end
    tg = f.reference === nothing ? nothing : f.reference.targets
    ex = tg === nothing ? String[] : tg.name[tg.exact .& tg.equal]
    isempty(ex) || push!(out, "the refit meets $(length(ex)) of $(nrow(tg)) target rows equal to \
        its reference's by construction, being exact: $(join(repr.(ex), ", ")); an effect read \
        on them against the reference is zero by construction")
    append!(out, _bu_notes(f))
    return out
end

"A fit's report: its tables, the growth ratios past ratio_drift, the dropped keys and notes."
function fit_report(f::BaselineFit)
    ds = f.design
    rt = f.growth === nothing ? nothing : f.growth.ratios
    flagged = rt === nothing ? nothing : rt[rt.max_change .> ds.spec.ratio_drift, :]
    dropped = DataFrame(instrument = String[], keys = String[], why = String[])
    for b in ds.blocks, (k, w) in zip(b.dropped, b.inert_why)
        push!(dropped, (b.label, join(k, ", "), w))
    end
    return (; f.status, f.targets, f.parameters, f.watch, f.response, f.identification,
            f.contributions, f.sensitivity, ratios = rt, flagged, f.kinks, f.kink,
            kink_normal = f.kink === nothing ? nothing : f.kink.n isa AbstractVector ?
                          DataFrame(name = ds.names, normal = f.kink.n) :
                          DataFrame([:name => ds.names; [Symbol("normal_$b") => f.kink.n[:, b]
                                                         for b in axes(f.kink.n, 2)]]),
            f.unreached, f.run_bounds, dropped, f.noise, f.reference, f.draws,
            notes = _bd_notes(f))
end

"Text of a number to three digits, rounded in decimal: 1.41e-22, not 1.4100000000000001e-22."
_bd_n(x) = string(isfinite(x) ? Float64(round(BigFloat(x); sigdigits = 3)) : x)

"The fit's report in brief: the status, the least identified combinations, flags and notes."
function Base.show(io::IO, ::MIME"text/plain", f::BaselineFit)
    show(io, f)
    r = fit_report(f)
    cm = r.identification.combinations
    on = r.kink === nothing || !hasproperty(r.kink, :bound) ? "" :
         r.kink.bound isa Tuple ? " on the piece where $(r.kink.bound[2]) is active" :
         " on the piece where $(join([b[2] for b in r.kink.bound], " and ")) are active"
    for k in 1:min(3, nrow(cm))
        x = cm.loadings[k]
        ld = join(["$(_bd_n(x[i])) \"$(f.design.names[i])\"" for i in sortperm(-abs.(x))
                   if abs(x[i]) >= 0.01], ", ")
        sk = cm.share[k]
        print(io, "\n  $(isnan(sk) ? "identified by nothing" : sk == 0 ? "set by the prior alone" :
                         "identified to share " * _bd_n(sk))$on: $ld")
    end
    for x in eachrow(something(r.flagged, DataFrame(region = String[])))
        print(io, "\n  growth ratio $(x.measure) of $(x.region) moves by $(_bd_n(x.max_change)), \
            past ratio_drift = $(f.design.spec.ratio_drift)")
    end
    for x in eachrow(r.kinks)
        print(io, "\n  kink: \"$(x.parameter)\" meets $(x.variable) in period $(x.period) at its \
            $(x.bound)")
    end
    if r.kink !== nothing
        x, g = r.kink.n, r.kink.gains
        nm(x) = join(["$(_bd_n(x[i])) \"$(f.design.names[i])\"" for i in sortperm(-abs.(x))
                      if abs(x[i]) >= 0.01], ", ")
        wh = hasproperty(r.kink, :bound) ? _bd_bound(r.kink.bound) : "a run bound"
        nz = hasproperty(r.kink, :slope_noise) ? ", certified within slope noise \
            $(_bd_n(r.kink.slope_noise))" : ""
        x isa AbstractVector && print(io, "\n  kink at the solution: $wh, normal $(nm(x)), gain \
            on piece A $(_bd_n(g[1])), on piece B $(_bd_n(g[2]))$nz")
        bs = hasproperty(r.kink, :bound) && x isa AbstractMatrix ? [b[2] for b in r.kink.bound] :
             string.(axes(x, 2))
        x isa AbstractMatrix && print(io, "\n  kink at the solution: $wh, normals \
            $(join(["$(nm(x[:, b])) to $(bs[b])" for b in axes(x, 2)], "; ")), gains on its \
            $(length(g)) pieces $(join(_bd_n.(g), ", "))$nz")
    end
    if r.unreached !== nothing
        kk = join(["$(x.variable) in period $(x.period) at its $(x.bound)"
                   for x in eachrow(r.kinks)], ", ")
        print(io, "\n  kink found, surface not reached: $kk, within $(_bd_n(r.unreached)) in the \
            solver's scaled norm")
    end
    for x in eachrow(r.dropped)
        print(io, "\n  dropped from \"$(x.instrument)\": $(x.keys), with $(x.why) in the benchmark")
    end
    sh = r.sensitivity === nothing ? nothing : r.sensitivity.shift
    if sh !== nothing
        cm = sh.combinations
        any(cm.refit) || print(io, "\n  shift: no combination below share $WEAK_SHARE, no refit")
        for x in eachrow(cm[cm.refit, :])
            bl = x.bound_limited ? ", bound-limited" : ""
            x.tier_minus === :prior && (print(io, "\n  shift: combination $(x.combination), set \
                by the prior alone, from $(_bd_n(x.minus)) to $(_bd_n(x.plus)) prior sd at first \
                order, no run$bl"); continue)
            print(io, "\n  shift: combination $(x.combination) from $(_bd_n(x.minus)) to \
                $(_bd_n(x.plus)) prior sd, first order $(_bd_n(x.first_order_range)), \
                $(x.tier_minus) at $(x.shift_minus) and $(x.tier_plus) at $(x.shift_plus) sd\
                $(x.bound_limited ? ", bound-limited" : "")")
        end
    end
    sc = r.sensitivity === nothing ? nothing : r.sensitivity.scale
    if sc !== nothing
        sp = sc.parameters
        for k in sortperm(-replace(sp.spread, NaN => -Inf))[1:min(3, nrow(sp))]
            print(io, "\n  scale: \"$(sp.name[k])\" from $(_bd_n(sp.tight[k])) to \
                $(_bd_n(sp.loose[k])), fitted $(_bd_n(sp.fitted[k]))")
        end
    end
    rf = r.reference
    if rf !== nothing
        tg, pa = rf.targets, rf.parameters
        print(io, "\n  refit: $(count(tg.exact .& tg.equal)) of $(nrow(tg)) target rows equal to \
            the reference by construction, $(count(tg.equal)) within their sd")
        sh = [ismissing(x) ? -Inf : abs(x) for x in pa.shift]
        for k in sortperm(-sh)[1:min(3, count(isfinite, sh))]
            print(io, "\n  refit: \"$(pa.parameter[k])\" shifts by $(_bd_n(pa.shift[k])) from \
                $(_bd_n(pa.base[k]))")
        end
    end
    _bu_show(io, f)
    foreach(n -> print(io, "\n  note: $n"), r.notes)
end
