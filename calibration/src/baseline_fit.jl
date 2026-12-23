# Baseline calibration, the joint estimator: the driver paths fitted to the targets under priors.

const CL = Base.CoreLogging

"A fitted baseline: parameters, targets, diagnostics at the solution, and the run that holds it."
struct BaselineFit
    design::BaselineDesign
    p::Vector{Float64}
    status::Symbol
    converged::Bool
    met::Bool
    shortfalls::Vector{String}
    objective::Float64
    iterations::Int
    evaluations::Int
    targets::DataFrame
    parameters::DataFrame
    rows::DataFrame
    jacobian::Matrix{Float64}
    kkt::Float64
    "The angle between the residual and the Jacobian's columns; noise at a rounding residual."
    optimality::Float64
    trace::DataFrame
    columns::DataFrame
    start_columns::DataFrame
    kinks::DataFrame
    run_bounds::DataFrame
    "Its runs' messages; count: times raised, those of held periods again in each run."
    logs::DataFrame
    "The options its runs used, with the fitted paths: a run of them reproduces the fit's."
    dyn::DynOptions
    measured::Union{Nothing,NamedTuple}
    growth::Union{Nothing,NamedTuple}
    growth_refusal::String
    start_jacobian::Matrix{Float64}
    watch::DataFrame
    noise::DataFrame
    reentered::Bool
    "The first stop's p and status where the solver went on at the solution's noise level."
    reentry::Union{Nothing,NamedTuple}
    response::DataFrame
    "Shares per parameter and combination; at a kink, on the piece where its bounds are active."
    identification::NamedTuple
    contributions::NamedTuple
    sensitivity::Union{Nothing,NamedTuple}
    "The kink certified at the solution, its bounds; gap: per column and bound, the distance to it."
    kink::Union{Nothing,NamedTuple}
    "Where a kink was found but its surface not: the distance left, in the solver's scaled norm."
    unreached::Union{Nothing,Float64}
    user::DynOptions
    print::NamedTuple
    reference::Union{Nothing,NamedTuple}
    "Under uncertainty = :draws: the draws, their bands, the re-run sample; else nothing."
    draws::Union{Nothing,NamedTuple}
    "Under :distributed: workers, batches, runs shipped and taken; a refit made beside: (; worker)."
    distributed::Union{Nothing,NamedTuple}
    "Under engine = :sequential: a row per block, its periods, parameters, targets, fit and cost."
    blocks::Union{Nothing,DataFrame}
    "Periods its runs solved, measuring runs too; under :distributed where each was made."
    period_solves::Int
end

"A logger that keeps every record its parent would take, for the fit's log table."
struct _FitLogger <: CL.AbstractLogger
    parent::CL.AbstractLogger
    recs::Vector{Any}
end
CL.min_enabled_level(l::_FitLogger) = CL.min_enabled_level(l.parent)
# an id of its own: a message shown up to its maxlog is still counted
CL.shouldlog(l::_FitLogger, level, mod, group, id) = CL.shouldlog(l.parent, level, mod, group, :fit)
CL.catch_exceptions(l::_FitLogger) = false
CL.handle_message(l::_FitLogger, level, msg, _module, group, id, file, line; kw...) =
    push!(l.recs, (; level, msg, _module, group, id, file, line, kw))

"Call f with every log record kept: its value and the records."
function _bf_logged(f)
    lg = _FitLogger(CL.current_logger(), Any[])
    return CL.with_logger(_Erased(f), lg), lg.recs
end

"c with x's fields set or added, as merge gives them, compiled here once."
function _with(c::NamedTuple, x::NamedTuple)
    ks, vs, kx = Symbol[], Any[], keys(x)
    for k in keys(c)
        push!(ks, k)
        push!(vs, k in kx ? getfield(x, k) : getfield(c, k))
    end
    for k in kx
        k in ks || (push!(ks, k); push!(vs, getfield(x, k)))
    end
    return NamedTuple{Tuple(ks)}(Tuple(vs))
end

"Emit records again, as they were logged."
_bf_emit(recs) = foreach(r -> CL.handle_message(CL.current_logger(), r.level, r.msg, r._module,
                                                 r.group, r.id, r.file, r.line; r.kw...), recs)

"Each target's sd as the fit weighs it: a held exact row's at most HELD_HARD_SD of its value."
function _bf_weights(ds)
    tg, sp = ds.targets, ds.spec
    sp.exact_rows === :constrained && sp.hard_sd > HELD_HARD_SD || return tg.sd
    return [e ? s * (HELD_HARD_SD / sp.hard_sd) : s for (s, e) in zip(tg.sd, tg.exact)]
end

"The fit's context: the design, the build, the runs counted and the logs of every run tallied."
_bf_context(ds, mm, dyn; pre = nothing) = (; ds, mm, dyn, T = ds.n_periods, sd = _bf_weights(ds),
    na = mm.opts.public_agents === :regional ? length(mm.d.regions) : 1, runs = Ref(0),
    periods = Ref(0), under = false, tally = Dict{Tuple{CL.LogLevel,String},Int}(),
    order = Tuple{CL.LogLevel,String}[], pre, slack = Dict{Vector{Float64},Dict}(),
    surf = Dict{Any,Any}())

"Count each record by level and message."
function _bf_tally!(c, recs)
    for r in recs
        k = (r.level, string(r.msg))
        haskey(c.tally, k) || push!(c.order, k)
        c.tally[k] = get(c.tally, k, 0) + 1
    end
end

"Why run `res` of `w` reading y is not usable, or the empty string; `skip`: columns not claimed."
function _bf_why(c, res, w, y; skip = ())
    st = res.status
    bad = findfirst(!in(SOLVED_STATUS), st.status)
    bad === nothing || return "period $(st.period[bad]) ends $(st.status[bad])"
    n = nrow(res.agg)
    n < c.T && return "the run truncates at period $n of $(c.T)"
    cls = GROWTH_CLASSES[:status]
    for col in Symbol.(names(st))
        col === :status || get(cls, col, :none) === :claim && !(col in skip) || continue
        x = _status_claim(st, col, w, c.na)
        x <= 1 || return "the status column $col reads $x of the bound it claims"
    end
    i = findfirst(!isfinite, y)
    i === nothing || return "target row \"$(c.ds.targets.name[i])\" reads $(y[i])"
    return ""
end

"Why p's driver factors are not all finite, naming the parameter most of the log is from; or \"\"."
function _bf_overflow(ds, p)
    L = _bl_logs(ds, p)
    # an additive path's increment is finite wherever p is
    k = findfirst(i -> !_bl_additive(ds, i[2]) && !isfinite(exp(L[i])), CartesianIndices(L))
    k === nothing && return ""
    t, j = Tuple(k)
    (f, key), (cols, R) = ds.paths[j], ds.rows[j]
    i = argmax(abs.(R[t, :] .* p[cols]))
    return "parameter \"$(ds.names[cols[i]])\" = $(p[cols[i]]) takes the log of the $f factor on \
        $(join(key, ", ")) in period $t to $(round(L[k]; sigdigits = 4)), whose factor is not \
        finite"
end

"The run of w at p under `measured`: by the context's own `go` where it has one, else in full."
_bf_go(c, p, w, measured) = haskey(c, :go) ? c.go(p, w, measured) : _bf_whole(c, w, measured)

"A whole run of w under m, its periods counted in c."
_bf_whole(c, w, m) = (res = _bl_run(c.mm, w, m, true); c.periods[] += nrow(res.status); res)

"A whole run of w under m, by c's `full` where it has one; counted in c."
_bf_full(c, w, m) = haskey(c, :full) ? c.full(w, m) : _bf_whole(c, w, m)

"The first period each column moves a driver path in, from 2."
function _bf_firsts(ds)
    f = fill(typemax(Int), length(ds.names))
    for (cols, R) in ds.rows, (i, j) in enumerate(cols)
        t = findfirst(!=(0), view(R, :, i))
        t === nothing || (f[j] = min(f[j], t))
    end
    return [t == typemax(Int) ? 2 : max(2, t) for t in f]
end

"c whose runs go on from runs held before the first period of each column's paths, once checked."
function _bf_layered(c; firsts = _bf_firsts(c.ds), S = nothing, forked = nothing)
    _sq_reads_ahead(c.ds, c.mm, c.dyn) && return c
    la, f = _sq_lookahead(c.mm, c.dyn), firsts
    ts = sort!(unique(f))
    K = [findall(==(t), f) for t in ts]
    st = [max(1, t - la) for t in ts]
    all(==(1), st) && return c
    S = something(S, _SqStates(st, [reduce(vcat, K[1:(k - 1)]; init = Int[])
                                    for k in eachindex(K)], Any[nothing for _ in K]))
    B, nb, forked = Ref{Any}(nothing), length(K), Ref{Any}(forked)
    moved(q, b, k) = view(q, K[k]) != view(b, K[k])
    # the block q's run goes on from; nothing where q is off the base in more than one block's
    function blk(q)
        b = B[]
        b === nothing && return nothing
        k = findfirst(i -> moved(q, b, i), 1:nb)
        k !== nothing && any(i -> moved(q, b, i), (k + 1):nb) && return nothing
        return something(k, nb)
    end
    function go(q, w, m)
        forked[] === false && return _bf_whole(c, w, m)
        k = blk(q)
        # its runs held for the next
        k === nothing && ((B[], k) = (copy(q), nb))
        res = _sq_whole(S, c, k, q, w, m)
        forked[] === nothing && (forked[] = _bf_forks(c, S, K, q, m))
        return res
    end
    full(w, m) = forked[] === false ? _bf_whole(c, w, m) : _sq_full(S, c, w, m)
    return _with(c, (; go, full, base = p -> (B[] = copy(p); nothing), forked,
                     lay = (; S, B, firsts)))
end

"Whether runs on from S's held runs at p equal whole ones, each block's columns moved."
function _bf_forks(c, S, K, p, m)
    cq, h = _with(c, (; periods = Ref(0))), c.ds.spec.step .* max.(1, abs.(p))
    return _dv_quiet() do
        all(eachindex(K)) do k
            S.starts[k] > 1 || return true
            q = copy(p)
            foreach(j -> q[j] += h[j], reduce(vcat, K[k:end]))
            w = baseline_dyn(c.ds, c.dyn, q)
            try
                _bf_same(_sq_whole(S, cq, k, q, w, m), _bl_run(c.mm, w, m, true))
            catch e
                e isa Refusal || e isa RunStop || rethrow()
                false
            end
        end
    end
end

"Whether two runs' frames and notes are equal bit for bit."
_bf_same(a, b) = keys(a) == keys(b) && all(keys(a)) do k
    x, y = a[k], b[k]
    isequal(x, y) && (!(x isa AbstractDataFrame) ||
                      isequal(metadata(x), metadata(y)) && isequal(colmetadata(x), colmetadata(y)))
end

"Name p the base of the runs about it, where c's runs go on from held runs."
_bf_based(c, p) = (haskey(c, :base) && c.base(p); nothing)

"The rule household's keynesian loop checked at p, named `at`, as a run there checks it."
function _bf_pool(c, p, at)
    _, recs = _bf_logged() do
        try
            _pool_check(c.mm, baseline_dyn(c.ds, c.dyn, p))
        catch e
            e isa Refusal || rethrow()
            refuse("fit_baseline: at $at, $(e.msg)")
        end
    end
    _bf_tally!(c, recs)
    _bf_emit(recs)
    return
end

"One evaluation at p under `measured`: a FitEval, the run and its logs; `pool` checks its loop."
function _bf_eval(c, p, measured; pool = false)
    why = _bf_overflow(c.ds, p)
    isempty(why) || return FitEval(fill(NaN, nrow(c.ds.targets)), false, nothing, why),
                           (; recs = Any[], res = nothing)
    # a run made ahead on a worker is taken as if made here
    r = _dv_eval(c, p, measured)
    r === nothing || return r
    c.runs[] += 1
    w = baseline_dyn(c.ds, c.dyn, p)
    nt = nrow(c.ds.targets)
    out, recs = _bf_logged() do
        try
            go() = _bf_go(c, p, w, measured)
            res = pool ? go() : _pool_root_held(go)
            y = baseline_read(c.ds, res, c.mm, c.dyn)
            res, y, ""
        catch e
            e isa Refusal || e isa RunStop || rethrow()
            nothing, fill(NaN, nt), "the run stops: $(sprint(showerror, e))"
        end
    end
    _bf_tally!(c, recs)
    res, y, why = out
    res === nothing && return FitEval(y, false, nothing, why), (; recs, res)
    # a replayed steer holds the recorded steps, so its gap is claimed on the recording run only
    rp = measured !== nothing && get(get(measured, :record, (;)), :steer, nothing) !== nothing
    why = _bf_why(c, res, w, y; skip = rp ? (:steer_gap, :steer_steps) : ())
    fl = hasproperty(res, :bounds) ?
         Set(zip(res.bounds.period, res.bounds.variable, res.bounds.bound)) : nothing
    sl = fl === nothing ? nothing : metadata(res.bounds, "slack", nothing)
    # zero where the flags switch
    haskey(c, :slack) && sl !== nothing && (c.slack[copy(p)] = Dict(
        (x.period, x.variable, x.bound) => x.slack - x.multiplier - x.switch
        for x in eachrow(sl)))
    return FitEval(y, isempty(why), fl, why), (; recs, res)
end

"The start's measurement refused before its run."
struct _Unmeasured
    e::Refusal
end

"The measurement at p by `meas`, checked on its recording run; at the start, its refusal raw."
function _bf_measure(c, p, meas; start = false)
    why = _bf_overflow(c.ds, p)
    isempty(why) || return nothing, why
    told = Any[]
    function taken()
        m, recs = _bf_logged() do
            try
                meas(c.ds, c.mm, c.dyn, p)
            catch e
                # the options' own measurement at the start refuses as it is
                start && meas === baseline_measurements && e isa Refusal || rethrow()
                e
            end
        end
        # kept in the run's records; the start's told too
        foreach(r -> CL.handle_message(CL.current_logger(), r.level, r.msg, r._module, r.group,
                                       r.id, r.file, r.line; r.kw...), recs)
        start && append!(told, recs)
        m isa Refusal && throw(_Unmeasured(m))
        return m
    end
    # a measuring run made ahead on a worker is taken as if made here
    n0 = c.periods[]
    out, recs = _dv_record(c, p, () -> _bf_logged() do
        try
            _pool_root_held(() -> _bl_record_run(c.ds, c.mm, c.dyn, p, taken(), true;
                                                 run = (_, w, m, _) -> _bf_full(c, w, m)))
        catch e
            e isa _Unmeasured && return e
            e isa Refusal || e isa RunStop || rethrow()
            nothing, "the run stops: $(sprint(showerror, e))"
        end
    end)
    _bf_emit(told)
    out isa _Unmeasured && throw(out.e)
    c.runs[] += 1
    _bf_tally!(c, recs)
    m, res = out
    m === nothing && return nothing, res
    c.periods[] == n0 && (c.periods[] += nrow(res.status))
    w = baseline_dyn(c.ds, c.dyn, p)
    return m, _bf_why(c, res, w, baseline_read(c.ds, res, c.mm, c.dyn))
end

"The prior block of the residual at p and its Jacobian, under the spec's metric."
function _bf_prior(ds, p)
    e = ds.E * p
    ds.spec.metric === :log && return (e .- ds.e0) ./ ds.esd, ds.E ./ ds.esd
    r, J = Float64[], Vector{Float64}[]
    for (b, blk) in enumerate(ds.blocks)
        o, S = first(ds.ecols[b]) - 1, eachindex(blk.segs)
        for k in (blk.across === :common ? (1:1) : blk.rep)
            gs = [_bl_gidx(blk, o, k, s) for s in S]
            # an additive path's own addition changes by its increment, in the row's unit
            if blk.form === :additive
                for (s, g) in enumerate(blk.segs), t in g
                    push!(r, (e[gs[s]] - ds.e0[gs[s]]) / ds.esd[gs[s]])
                    push!(J, ds.E[gs[s], :] ./ ds.esd[gs[s]])
                end
                continue
            end
            # the instrument's own factor on the key, and its change into period t
            F(x, t) = exp(sum(blk.N[t, s] * x[gs[s]] for s in S))
            dl(x, t) = F(x, t) - F(x, t - 1)
            for (s, g) in enumerate(blk.segs), t in g
                push!(r, (dl(e, t) - dl(ds.e0, t)) / ds.esd[gs[s]])
                de = zeros(length(e))
                for q in S
                    de[gs[q]] = (F(e, t) * blk.N[t, q] - F(e, t - 1) * blk.N[t - 1, q]) /
                                ds.esd[gs[s]]
                end
                push!(J, ds.E' * de)
            end
        end
    end
    return r, permutedims(reduce(hcat, J))
end

"The stacked residual at p from its evaluation: targets over their sd, then the prior."
_bf_resid(c, p, ev) = [(ev.y .- c.ds.targets.value) ./ c.sd; first(_bf_prior(c.ds, p))]

"A driver row's benchmark value at a path's key, the key given by name."
function _bf_cell(mm, f, key)
    d, row = mm.d, _bl_frow(f)
    at(v, x) = findfirst(==(x), v)
    kind = row.key
    ix = kind === :sector ? (at(d.sectors, key[1]),) :
         kind === :cell ? (at(d.sectors, key[1]), at(d.sectors, key[2])) :
         kind === :region ? (at(d.regions, key[1]),) :
         kind === :agent ? (key[1] == "" ? 0 : at(d.regions, key[1]),) :
         kind === :sector_skill ? (at(d.sectors, key[1]), at(d.skills, key[2])) :
         kind === :sector_gas ? (at(d.sectors, key[1]), at(EMISSION_GASES, key[2])) :
         kind === :household ? (at(d.sectors, key[1]), at(d.regions, key[2])) :
         kind in (:investment, :government) ?
             (at(d.sectors, key[1]), key[2] == "" ? 0 : at(d.regions, key[2])) :
         (at(d.regions, key[1]), at(d.skills, key[2]))
    return Float64(row.cell(mm, ix...))
end

"Per column: the largest cell its paths scale times the smallest move of its log factor; or Inf."
function _bf_cells(ds, mm)
    v = zeros(length(ds.names))
    for (j, (f, key)) in enumerate(ds.paths)
        cols, R = ds.rows[j]
        x = _bf_cell(mm, f, key)
        x > 0 || continue
        for (i, col) in enumerate(cols)
            dl = [abs(R[t, i]) for t in 2:size(R, 1) if R[t, i] != 0]
            isempty(dl) || (v[col] = max(v[col], x * minimum(dl)))
        end
    end
    # a column scaling no cell is resolved at any step
    return replace(v, 0.0 => Inf)
end

"Each column's step at p and its smallest: a cell must move by the margin over the tolerance."
function _bf_steps(c, cells, p)
    tol = _bf_tol(c.mm, baseline_dyn(c.ds, c.dyn, p))
    hmin = RESOLUTION_MARGIN * tol ./ cells
    return max.(c.ds.spec.step .* max.(1, abs.(p)), hmin), hmin
end

"Bounds and rows as G p <= h, with what each row is: (:upper | :lower, column) or (:row, i)."
function _bf_constraints(ds)
    np = length(ds.names)
    Id = Matrix{Float64}(I, np, np)
    up, lo = findall(isfinite, ds.upper), findall(isfinite, ds.lower)
    G = [Id[up, :]; -Id[lo, :]; ds.A]
    h = [ds.upper[up]; -ds.lower[lo]; ds.b]
    what = [[(:upper, j) for j in up]; [(:lower, j) for j in lo];
            [(:row, i) for i in 1:size(ds.A, 1)]]
    return G, h, what
end

"Rows of G p <= h that p meets with equality, to the rounding of their own evaluation."
_bf_active(G, h, p) = G * p .>= h .- 16 * length(p) * eps() .*
                                     max.(1, abs.(h), abs.(G) * abs.(p))

"Refuse an unusable build or start; the start."
function _bf_checks(ds, mm, start)
    _runs_fresh(mm) ||
        refuse("fit_baseline runs copies of an unsolved build, and mm has been used since it \
            was built or last reset; call reset_model!(mm) or build it afresh")
    np = length(ds.names)
    p = start === nothing ? copy(ds.p0) : start
    p isa AbstractVector{<:Real} && length(p) == np && all(isfinite, p) ||
        refuse("fit_baseline: start = $(repr(p)); give $np finite numbers, one per parameter")
    p = Float64.(p)
    G, h, _ = _bf_constraints(ds)
    all(G * p .<= h) && return p
    s = _lsi(Matrix{Float64}(I, np, np), -p, G, h)
    s.feasible || refuse("fit_baseline: no parameters meet the bounds and the rows together; widen \
        lower and upper, or drop monotone")
    return s.x
end

"The column table of a Jacobian, a row per parameter."
_bf_columns(ds, cols) = (df = DataFrame(cols); insertcols!(df, 1, :parameter => ds.names); df)

"Text of a list of steps."
_bf_list(x) = join(string.(round.(x; sigdigits = 3)), ", ")

"Whether column r's noise sd is above some target value's rounding, which a polish lowers."
function _bf_audible(ds, r)
    r.entry_noise === nothing && return true
    v = ds.targets.value
    return any(i -> r.entry_noise[i] * r.step / STENCIL_MEDIAN > ZERO_ROUNDING * abs(v[i]),
               eachindex(v))
end

"Texts of the columns a fit cannot resolve: noisy, unmeasured, kinked or failed; `at` where."
function _bf_unresolved(ds, cols, nt; at = "", pol = "")
    out = String[]
    for r in eachrow(cols)
        nm = "parameter \"$(r.parameter)\""
        if r.status === :noisy
            push!(out, "$nm: its column's noise over its slope is $(_bf_list(r.noise_tried)) \
                at steps $(_bf_list(r.steps_tried)), above noise_tol = $nt$at; raise \
                step$(_bf_audible(ds, r) ? pol : ""), or \
                target a readout the parameter moves more")
        elseif r.status === :kinked
            sw = r.switched === nothing ? "" : ": " * join(["$v in period $t at its $b"
                                                             for (t, v, b) in r.switched], ", ")
            push!(out, "$nm: a run bound switches on both sides of every step tried, down to \
                $(round(r.step; sigdigits = 3))$sw$at; fit with that bound away$pol")
        elseif r.status === :ok && isnan(r.noise)
            sw = isempty(something(r.switched, ())) ? "" :
                 ", " * join(["$v in period $t at its $b" for (t, v, b) in r.switched], ", ")
            push!(out, "$nm: its noise is unmeasured, a run bound switches on both sides within \
                four times its step $(round(r.step; sigdigits = 3))$sw; fit with that bound \
                away$pol")
        elseif r.status === :failed
            push!(out, "$nm: the runs about it fail on both sides of every step tried, down to \
                $(round(r.step; sigdigits = 3))$at; start nearer$pol")
        end
    end
    return out
end

"The solution's columns it cannot resolve: failed, kinked, or measured noisy past noise_tol."
function _bf_unresolved_at(cols, nt)
    x = cols[in.(cols.status, Ref((:kinked, :failed))) .| (cols.status .=== :ok) .&
             (cols.noise .> nt), :]
    # a noisy column at the solution is told by its one step and its noise there
    x.steps_tried, x.noise_tried = [[h] for h in x.step], [[v] for v in x.noise]
    x.status = replace(x.status, :ok => :noisy)
    return x
end

"The inert option of the instrument column j belongs to."
_bf_inert_of(ds, j) = ds.spec.instruments[findfirst(g -> j in g, ds.pcols)].inert

"The text of column j inert at `wh` under inert = :refuse, naming the run bounds in rb on it."
function _bf_inert_text(ds, rb, j, wh)
    h = _bd_held(ds, rb, j)
    return "parameter \"$(ds.names[j])\": inert = :refuse, and it moves no target beyond its \
        noise at $wh$(isempty(h) ? "; drop its key" : ", where the run holds $h; drop its key, \
        or lift that bound")"
end

"Refuse a column that moves no target, then, where every column is resolved, a row none moves."
function _bf_zero(c, cols, J, ev, h)
    ds = c.ds
    tg = ds.targets
    zc = findall(==(:zero), cols.status)
    for (b, blk) in enumerate(ds.blocks)
        z = intersect(zc, ds.pcols[b])
        isempty(z) && continue
        w = [first(blk.segs[1]), last(blk.segs[end])]
        refuse("instrument \"$(blk.label)\": its parameters $(join(repr.(ds.names[z]), ", ")) \
            move no target in periods $(join(unique(tg.period), ", ")) over its window \
            $(w[1])-$(w[2]); drop it, or target a readout it moves")
    end
    # a failed column has no slope and a noisy one none above its noise, so no row is judged
    any(in((:failed, :noisy)), cols.status) && return
    en = [x === nothing ? zeros(size(J, 1)) : coalesce.(replace(x, NaN => 0.0), 0.0)
          for x in cols.entry_noise]
    for i in axes(J, 1)
        rnd = ZERO_ROUNDING * max(abs(ev.y[i]), abs(tg.value[i]))
        all(j -> abs(J[i, j]) <= en[j][i] + rnd / h[j], axes(J, 2)) || continue
        refuse("target row \"$(tg.name[i])\": no instrument moves it, its slope on every \
            parameter is zero within its noise; instruments tried: \
            $(join([repr(b.label) for b in ds.blocks], ", ")); drop it, or instrument what \
            moves it")
    end
end

"The fit's shortfalls of each kind, as texts, and the moved rows of a measurement at the start."
function _bf_shortfalls(c, st, (iters, extra, kinks), tgt, unres, moved, onb, rb; pol = "",
                        unreached = nothing)
    out = Pair{Symbol,String}[]
    ex = extra ? ", and one central more to read the solution" : ""
    kk = unique(zip(kinks.variable, kinks.period, kinks.bound))
    sw = join(["$v in period $t at its $b" for (v, t, b) in kk], ", ")
    # columns certify up to KINK_BOUNDS surfaces, slack rows any
    many = length(kk) > KINK_BOUNDS ? ": past KINK_BOUNDS = $KINK_BOUNDS surfaces switching at \
        once only the bounds' slack rows certify a kink, by its active set, not the columns" : ""
    kp = hasproperty(c.ds.spec, :kink_pieces) && c.ds.spec.kink_pieces === :columns &&
         any(tgt.exact) && !isempty(kk) ? ", or set kink_pieces = :slacks" : ""
    st === :max_iter && push!(out, :status => "the solver stops :max_iter after $iters of \
        max_iter = $(c.ds.spec.max_iter) Jacobians$ex" * (isempty(kk) ?
        "; raise max_iter, or start nearer" : ", its end point on a run bound that switches: \
        $sw; raise max_iter, or fit with that bound away$kp$many"))
    # a stall on a bound that switches is a minimiser on a kink, which no step can certify
    st === :stalled && push!(out, :status => "the solver stalls after $iters Jacobians$ex, no \
        step gaining at any damping" * (isempty(kk) ? "; start elsewhere$pol" :
        ", its solution on a run bound that switches: $sw\
        $(unreached === nothing ? "" : ", its surface not reached within \
        $(round(unreached; sigdigits = 3)) in the solver's scaled norm"); fit with that bound \
        away, or start elsewhere$kp$many"))
    ms = tgt[tgt.exact .& .!tgt.met, :]
    if nrow(ms) > 0
        bnd = isempty(onb) ? "" : ", with $(join(repr.(onb), ", ")) on a bound"
        act = nrow(rb) == 0 ? "" : ", and run bounds active at the solution: \
            $(join(["$(r.variable) in period $(r.period) at its $(r.bound)" for r in eachrow(rb)],
                   ", "))"
        loc = isempty(bnd * act) ? "; with no bound active they conflict or the fit is local: \
            start elsewhere to tell" : ""
        con = hasproperty(c.ds.spec, :exact_rows) && c.ds.spec.exact_rows === :constrained
        kept = con ? "; the fit kept takes their least squares first and sets the rest within \
            what it leaves, then, where it converged, steps on the exact rows alone, up to \
            EXACT_CLOSES = $EXACT_CLOSES times, to the solves' precision" : "; the fit kept is \
            the least squares of their misses over hard_sd, which outweigh every other row, so \
            its other parameters are set only to that sum's rounding"
        push!(out, :targets => "exact targets missed: $(join(["\"$(r.name)\" by \
            $(round(r.miss_sd; sigdigits = 3)) sd" for r in eachrow(ms)], ", "))$bnd$act; \
            widen the bounds, add an instrument or a segment (breaks, profile = :free), \
            or give the targets an sd$loc$kept")
    end
    isempty(unres) || push!(out, :columns => join(unres, "; "))
    isempty(moved) || push!(out, :measurement => "measured again at the solution, target rows \
        move by more than their sd: $(join(moved, ", ")); set measurement = :per_iteration")
    return out
end

"Fit a baseline from `start` (the priors by default); the fit is local: start elsewhere to compare."
fit_baseline(spec::BaselineSpec, mm, dyn; start = FIT_BASELINE_DEFAULTS.start,
             license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)) =
    fit_baseline(baseline_design(spec, mm, dyn), mm, dyn; start, license)

fit_baseline(ds::BaselineDesign, mm, dyn; start = FIT_BASELINE_DEFAULTS.start,
             license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)) =
    _bf_fit(ds, mm, dyn, start, baseline_measurements; license)

"The fit, its measurements at p taken by `meas(ds, mm, dyn, p)`."
function _bf_fit(ds, mm, user, start, meas; license = PATH_LICENSE)
    sp = ds.spec
    p0 = _bf_checks(ds, mm, start)
    _bl_same_t(ds, user)
    why = _bf_overflow(ds, p0)
    isempty(why) || refuse("fit_baseline: the run at the start is not usable: $why; give a start \
        whose run solves every period")
    # told once: the fit's runs are silent
    told = _polish_floor_note(mm, baseline_dyn(ds, user, p0))
    dyn, under = _bf_dyn(ds, mm, user, p0)
    under && !told && _bf_floor_note(mm, baseline_dyn(ds, user, p0))
    c = _with(_bf_context(ds, mm, dyn; pre = _dv_open(ds, mm, dyn, license)), (; under))
    solve = sp.engine === :sequential ? _sq_solve : _bf_solve
    go() = (_bf_pool(c, p0, "the start"); solve(c, user, p0, meas))
    return _dv_within(() -> _polish_muted(go), c.pre)
end

"Columns' first steps: a step the last noise reading resolved, else the base step."
_bf_first(base, carry) = carry === nothing ? base : max.(base, carry)

"The Jacobian at p from ev under m, runs kept by column and value; `from`'s at p under m reused."
function _bf_jac(c, cells, p, ev, m, central, noise; carry = nothing, from = nothing)
    _bf_based(c, p)
    base, hmin = _bf_steps(c, cells, p)
    h = _bf_first(base, carry)
    seed = from === nothing ? nothing : _bf_seed(from)
    _dv_columns!(c, p, ev, m, h, hmin, central, noise, seed)
    runs = Dict{Tuple{Int,Float64},Tuple{FitEval,Vector{Float64}}}()
    f(q) = first(_bf_kept(c, runs, p, q, m; seed))
    J, cols, _ = _fd_jacobian(f, p, ev, h; central, hmin, scale = c.sd, noise,
                              halvings = STEP_HALVINGS, growth = STEP_GROWTH,
                              noise_tol = c.ds.spec.noise_tol, prior = _bf_weight(c, p))
    cols = _bf_columns(c.ds, cols)
    carry = noise ? _bf_carry(cols, base, c.ds.spec.noise_tol) : carry
    pts = from === nothing ? Dict{Vector{Float64},Any}() : something(get(from, :pts, nothing),
                                                                    Dict{Vector{Float64},Any}())
    return (; p = copy(p), central, J, cols, h, runs, ev, m, base, carry, seed, pts)
end

"Jacobian jh's runs and those it was given."
function _bf_seed(jh)
    s = get(jh, :seed, nothing)
    return s === nothing ? copy(jh.runs) : merge(s, jh.runs)
end

"jh if taken at p under m."
_bf_from(jh, p, m) = jh.p == p && jh.m === m ? jh : nothing

"Each column's largest entry in the prior's rows at p; zero under noise_over = :targets."
function _bf_weight(c, p)
    P = last(_bf_prior(c.ds, p))
    return c.ds.spec.noise_over === :stacked ? vec(maximum(abs, P; dims = 1)) : zeros(size(P, 2))
end

"Each column's step resolved past the rule's base step: ok, its noise within nt; else 0."
_bf_carry(cols, base, nt) = [s === :ok && x <= nt && h > b ? h : 0.0
                             for (s, x, h, b) in zip(cols.status, cols.noise, cols.step, base)]

"The evaluation at q, a step off p in one column, with its watches, kept in `runs`, or `seed`'s."
function _bf_kept(c, runs, p, q, m; seed = nothing)
    j = findfirst(q .!= p)
    r = j === nothing ? nothing : get(runs, (j, q[j]), nothing)
    r === nothing || return r
    r = j === nothing || seed === nothing ? nothing : get(seed, (j, q[j]), nothing)
    if r === nothing
        e, a = _bf_eval(c, q, m)
        r = (e, _bl_watch_read(c.ds, a.res, c.mm))
    end
    j === nothing || (runs[(j, q[j])] = r)
    return r
end

"`_bf_kept` on Jacobian jh's runs."
_bf_kept(c, jh, q) = _bf_kept(c, jh.runs, jh.p, q, jh.m; seed = get(jh, :seed, nothing))

"The evaluation at q under jh.m, kept on jh by point; a repeat restores its slacks."
function _bf_at(c, jh, q)
    d = get(jh, :pts, nothing)
    x = d === nothing ? nothing : get(d, q, nothing)
    sl = haskey(c, :slack)
    if x !== nothing
        sl && x[2] !== nothing && (c.slack[copy(q)] = x[2])
        return x[1]
    end
    s0 = sl ? get(c.slack, q, nothing) : nothing
    e = first(_bf_eval(c, q, jh.m))
    s1 = sl ? get(c.slack, q, nothing) : nothing
    d === nothing || (d[copy(q)] = (e, s1 === s0 ? nothing : s1))
    return e
end

"The run Jacobian jh kept for column j at p + k h, its own step; or nothing."
_bf_run(jh, j, k) = get(jh.runs, (j, jh.p[j] + k * jh.cols.step[j]), nothing)

"Jacobian jh with each resolved column's noise from its stencil at jh.p, the h run reused."
function _bf_noise_at(c, jh)
    _bf_based(c, jh.p)
    _dv_noise!(c, jh)
    cols, e0, nt, cr = copy(jh.cols), jh.ev, c.ds.spec.noise_tol, get(jh, :carry, nothing)
    wt = _bf_weight(c, jh.p)
    for j in axes(cols, 1)
        cols.status[j] in (:ok, :noisy) || continue
        if all(==(0), view(jh.J, :, j))
            cols.noise[j], cols.entry_noise[j] = 0.0, zeros(size(jh.J, 1))
            continue
        end
        ev = (k, s) -> (q = copy(jh.p); q[j] += k * s;
                        (first(_bf_kept(c, jh, q)), abs(q[j] - jh.p[j])))
        # a crossed column's runs may switch flags, as when it was differenced
        good = e -> e.ok && (cols.crossed[j] !== nothing || e.flags == e0.flags)
        cols.noise[j], cols.entry_noise[j] = _fd_noise(ev, e0.y, good, cols.step[j],
                                                       jh.J[:, j], c.sd; tol = nt, w = wt[j])
        # a carried column: the readouts' noise read at the base step, as without the carry
        (cr === nothing || cr[j] == 0 || cols.step[j] == jh.base[j]) && continue
        en = last(_fd_noise(ev, e0.y, good, jh.base[j], jh.J[:, j], c.sd))
        cols.entry_noise[j] = en === nothing ? en : en .* (jh.base[j] / cols.step[j])
    end
    # a carried step stays where this reading resolves it
    cr === nothing || (cr = ifelse.(cr .> 0, _bf_carry(cols, jh.base, nt), 0.0))
    return merge(jh, (; cols, carry = cr))
end

"Slopes of the watched results at jh.p, w read there: each column on the side its slope took."
function _bf_wslopes(jh, w)
    Jw = fill(NaN, length(w), length(jh.p))
    for j in axes(Jw, 2)
        jh.cols.status[j] === :ok || continue
        f, b = _bf_run(jh, j, 1), _bf_run(jh, j, -1)
        x = jh.p[j]
        df, db = (x + jh.cols.step[j]) - x, x - (x - jh.cols.step[j])
        sd = jh.cols.side[j]
        # a one-sided column took the side whose run kept the base's flags
        fw = f !== nothing && (sd === :forward || sd === :one_sided && f[1].flags == jh.ev.flags)
        Jw[:, j] = sd === :central && f !== nothing && b !== nothing ?
                   (f[2] .- b[2]) ./ (df + db) : fw ? (f[2] .- w) ./ df :
                   b !== nothing ? (w .- b[2]) ./ db : fill(NaN, length(w))
    end
    return Jw
end

"Surfaces switching at once whose 2^k pieces a kink certificate takes."
const KINK_BOUNDS = PARAMETERS.baseline.kink_bounds

"Times a base point outside its piece is placed again."
const BASE_REPLACES = PARAMETERS.baseline.base_replaces

"The columns whose runs switch a bound, and the bounds they switch."
function _bf_switched(jh)
    cols = jh.cols
    K = [j for j in axes(cols, 1) if cols.status[j] === :ok && !isnan(cols.jump[j]) &&
                                     cols.switched[j] !== nothing]
    sw = isempty(K) ? Tuple{Int,String,Symbol}[] :
         unique(reduce(vcat, [collect(cols.switched[j]) for j in K]))
    return K, sw
end

"Pieces at p from the slacks alone, on either differences."
function _bf_slack_pieces(c, jh, p, aux, level)
    jh.p == p && aux.ev.flags isa AbstractSet || return nothing
    _bf_based(c, p)
    return _bf_surfaces(c, jh, p, aux, level, _bf_switched(jh)[2])
end

"The two pieces of a kink at p: residual Jacobians where the one switching bound is on and off."
function _bf_pieces(c, jh, p, aux, level; surfaces = true, extra = nothing)
    jh.p == p && jh.central && aux.ev.flags isa AbstractSet || return nothing
    _bf_based(c, p)
    cols = jh.cols
    K, sw = _bf_switched(jh)
    # bounds whose slack the runs carry: their surfaces linearised, pieces based inside each
    sf = surfaces ? _bf_surfaces(c, jh, p, aux, level, sw; extra) : nothing
    sf === nothing || return sf
    isempty(K) && return nothing
    # bounds switching in the same columns: one surface
    gs = _bf_groups(cols, K, sw)
    sw, co = isempty(gs) ? (sw, sw) : (first.(gs), reduce(vcat, [g[2:end] for g in gs]))
    more(pc) = pc === nothing || isempty(co) ? pc : merge(pc, (; coincident = co, groups = gs))
    length(sw) <= KINK_BOUNDS && _dv_cross!(c, jh, p, aux, K, sw)
    length(sw) == 1 ||
        return length(sw) <= KINK_BOUNDS ? more(_bf_corner(c, jh, p, aux, level, K, sw, gs)) :
               nothing
    b = only(sw)
    side, gap = zeros(Int, length(p)), fill(NaN, length(p))
    JA, JB = copy(jh.J), copy(jh.J)
    for j in K
        l = _bf_line(jh, p, aux, j, sw)
        l === nothing && return nothing
        f, k, s, e1, q1, q2 = l.f, l.k, l.s, l.e1, l.q1, l.q2
        side[j] = b in f[1].flags ? 1 : -1
        # the crossed piece's slope from two runs past the surface, not the one crossed secant
        e2 = first(_bf_kept(c, jh, q2))
        e2.ok && e2.flags isa AbstractSet && (b in e2.flags) == (b in e1.flags) || return nothing
        all(e -> _bf_together(e, aux.ev, gs), (f[1], k[1], e1, e2)) || return nothing
        g = (e2.y .- e1.y) ./ (q2[j] - q1[j])
        b in e1.flags ? (JA[:, j] = g) : (JB[:, j] = g)
        # where the uncrossed piece through the run at p meets the crossed one, in sd units
        hs = s * cols.step[j]
        u = ((aux.ev.y .- (s == 1 ? k[1] : f[1]).y) ./ hs .- g) ./ c.sd
        v = (e1.y .- g .* hs .- aux.ev.y) ./ c.sd
        gap[j] = dot(u, u) > 0 ? dot(u, v) / dot(u, u) : NaN
    end
    P = _bf_prior(c.ds, p)[2]
    # a difference of two runs over h carries sqrt(2) times the readouts' noise sd over h
    nz = -Inf
    for j in K
        nz = max(nz, SLOPE_NOISE_SDS * sqrt(2) * norm(level) / cols.step[j] /
                     max(norm(JA[:, j] ./ c.sd), norm(JB[:, j] ./ c.sd)))
    end
    return more((; JA = [JA ./ c.sd; P], JB = [JB ./ c.sd; P], side, noise = nz, gap, bound = b))
end

"Bounds of sw by the columns of K whose runs switch them."
function _bf_groups(cols, K, sw)
    at(b) = [j for j in K if b in cols.switched[j]]
    return [[b for b in sw if at(b) == x] for x in unique(at.(sw))]
end

"Whether each group's bounds all keep, or all leave, their state at e0."
_bf_together(e, e0, gs) = e.flags isa AbstractSet &&
                          all(g -> allequal([(b in e.flags) != (b in e0.flags) for b in g]), gs)

"Column j's crossing line past bounds B."
function _bf_line(jh, p, aux, j, B)
    st(e) = [b in e.flags for b in B]
    f, k = _bf_run(jh, j, 1), _bf_run(jh, j, -1)
    (f === nothing || k === nothing) && return nothing
    home = st(aux.ev)
    (st(f[1]) == home) == (st(k[1]) == home) && return nothing
    s = st(f[1]) == home ? -1 : 1
    q1, q2 = copy(p), copy(p)
    q1[j] += s * jh.cols.step[j]
    q2[j] += 2s * jh.cols.step[j]
    return (; f, k, s, e1 = s == 1 ? f[1] : k[1], q1, q2, cross = st(s == 1 ? f[1] : k[1]),
            C = findall(st(s == 1 ? f[1] : k[1]) .!= home))
end

"Each run bound's signed distance at q: its slack off it, less its multiplier on it; or nothing."
_bf_phi(c, q) = haskey(c, :slack) ? get(c.slack, q, nothing) : nothing

_bf_home(pc, σ) = σ == pc.home && isempty(pc.sw) && all(abs(pc.φ0[b]) >= pc.mg[b] for b in pc.B)

function _bf_base(pc, σ)
    mg, B = pc.mg, pc.B
    t = [σ[i] ? -mg[B[i]] : mg[B[i]] for i in eachindex(B)] .- [pc.φ0[b] for b in B]
    return pc.p .+ pc.W * pc.Gm * (pc.M \ t)
end

"Piece σ's base point and run, placed again from its distances while they near their aims."
function _bf_placed(c, jh, pc, σ, q)
    e, B = _bf_at(c, jh, q), pc.B
    aim = [σ[i] ? -pc.mg[b] : pc.mg[b] for (i, b) in enumerate(B)]
    miss = norm(aim .- [pc.φ0[b] for b in B])
    for _ in 1:BASE_REPLACES
        _bf_in(e, B, σ) && return q, e
        φ = _bf_phi(c, q)
        (φ === nothing || !all(b -> haskey(φ, b), B)) && return nothing
        t = aim .- [φ[b] for b in B]
        # distances that do not follow: slopes under their noise
        norm(t) < miss || return nothing
        miss, q = norm(t), q .+ pc.W * pc.Gm * (pc.M \ t)
        _bf_within(pc.G, pc.hv, q) || return nothing
        e = _bf_at(c, jh, q)
    end
    return _bf_in(e, B, σ) ? (q, e) : nothing
end

_bf_within(G, h, q) = all(G * q .<= h .+ ACTIVE_TOL .* (abs.(h) .+ abs.(G) * abs.(q)))

_bf_in(e, B, σ) = e.ok && e.flags isa AbstractSet && [b in e.flags for b in B] == σ

_bf_col(q, h, j, o) = q .+ o * h[j] .* ((1:length(q)) .== j)

"B's bounds of independent slopes, sw's first."
function _bf_independent(B, sw, lin, h)
    keep = eltype(B)[]
    for b in [filter(in(sw), B); filter(!in(sw), B)]
        G = reduce(hcat, [lin[x] .* h for x in [keep; [b]]])
        rank(G' * G) == length(keep) + 1 && push!(keep, b)
    end
    return filter(in(keep), B)
end

"The pieces of the active set: home, then home crossed at each surface alone."
_bf_flips(home) = BitMatrix([home [home .⊻ ((1:length(home)) .== b) for b in eachindex(home)]...])

"Bounds of sw or near p on a surface of B: slopes parallel, zeros a column step apart."
function _bf_coincident(B, sw, lin, φ0, h)
    co = Dict{eltype(B),Vector{Tuple{eltype(B),Int}}}()
    for x in sort(collect(keys(lin)))
        x in B && continue
        gx = lin[x] .* h
        x in sw || abs(φ0[x]) <= norm(gx) || continue
        for b in B
            gb = lin[b] .* h
            cs = dot(gb, gx) / (norm(gb) * norm(gx))
            # a slope's rounding over a column step, on both bounds' slopes
            abs(cs) >= 1 - 4eps() * length(h) || continue
            abs(φ0[b] / norm(gb) - sign(cs) * φ0[x] / norm(gx)) <= 1 || continue
            push!(get!(co, b, Tuple{eltype(B),Int}[]), (x, Int(sign(cs))))
            break
        end
    end
    return co
end

"Whether bound x holds one state at every base point in qs, p not among them."
function _bf_held(c, qs, p, x)
    φs = [_bf_phi(c, q) for q in qs]
    all(q -> q != p, qs) && all(φ -> φ !== nothing && haskey(φ, x), φs) || return false
    return allequal(φ[x] < 0 for φ in φs)
end

"Whether bound x is on bound b's side at distances φ, s the sign of their slopes' ratio."
_bf_with(φ, b, x, s) = φ !== nothing && haskey(φ, x) && haskey(φ, b) &&
    (φ[x] < 0) == ((φ[b] < 0) == (s > 0))

"Pieces at p from the slacks of near bounds, each differenced past its surfaces."
function _bf_surfaces(c, jh, p, aux, level, sw; extra = nothing)
    φ0 = _bf_phi(c, p)
    φ0 === nothing && return nothing
    cols, n, h = jh.cols, length(p), jh.cols.step
    all(b -> haskey(φ0, b), sw) || return nothing
    # slopes from runs in p's piece, else on the bound's side, else across it
    ons(φ, bs) = φ !== nothing && all(b -> haskey(φ, b) && (φ[b] >= 0) == (φ0[b] >= 0), bs)
    lin = Dict{Any,Vector{Float64}}()
    for b in keys(φ0)
        g = zeros(n)
        for j in 1:n
            f, k = _bf_run(jh, j, 1), _bf_run(jh, j, -1)
            pf = f === nothing ? nothing : _bf_phi(c, p .+ h[j] .* ((1:n) .== j))
            pk = k === nothing ? nothing : _bf_phi(c, p .- h[j] .* ((1:n) .== j))
            bs = ons(pf, keys(φ0)) || ons(pk, keys(φ0)) ? keys(φ0) :
                 ons(pf, (b,)) || ons(pk, (b,)) ? (b,) : ()
            ia, iz = ons(pf, bs) && haskey(pf, b), ons(pk, bs) && haskey(pk, b)
            a, z = ia ? pf[b] : NaN, iz ? pk[b] : NaN
            g[j] = ia && iz ? (a - z) / 2h[j] : ia ? (a - φ0[b]) / h[j] :
                   iz ? (φ0[b] - z) / h[j] : NaN
        end
        all(isfinite, g) && any(!=(0), g) && (lin[b] = g)
    end
    all(b -> haskey(lin, b), sw) || return nothing
    r = _bf_resid(c, p, aux.ev)
    Jp = [jh.J ./ c.sd; _bf_prior(c.ds, p)[2]]
    x = -(Jp' * Jp + GN_DAMPING * I) \ (Jp' * r)
    # a margin per bound that a forward column step from a base point does not cross
    mg = Dict(b => 2 * sum(abs.(g) .* h) for (b, g) in lin)
    cross(b) = b in sw ? 0.0 : abs(φ0[b]) <= mg[b] ? 0.0 :
               (t = -φ0[b] / dot(lin[b], x); 0 < t <= 1 ? t : Inf)
    B = sort([b for b in keys(lin) if isfinite(cross(b))]; by = b -> (cross(b), b))
    isempty(B) && return nothing
    B = _bf_independent(B, sw, lin, h)
    # past KINK_BOUNDS surfaces: home and one piece across each
    act = length(B) > KINK_BOUNDS
    act || (B = B[1:min(end, KINK_BOUNDS)])
    co = _bf_coincident(B, sw, lin, φ0, h)
    k = length(B)
    Gm = reduce(hcat, [lin[b] for b in B])
    W = Diagonal(h .^ 2)
    M = Gm' * W * Gm
    rank(M) == k || return nothing
    home = [φ0[b] < 0 for b in B]
    on = act ? _bf_flips(home) : _bf_on(k)
    # pieces about another corner asked for: it and one across each surface from it
    ax = act && extra !== nothing && length(extra) == k
    ax && (on = BitMatrix(reduce(hcat, unique([collect(eachcol(on));
                                                collect(eachcol(_bf_flips(extra)))]))))
    P = _bf_prior(c.ds, p)[2]
    Js, qs, dirs = Matrix{Float64}[], Vector{Float64}[], Vector{Int}[]
    # the design's bounds and rows, a block's on its own columns
    Gc, hc, _ = _bf_constraints(c.ds)
    pc = (; p, h, W, Gm, M, mg, φ0, B, home, sw, G = Gc, hv = hc)
    _dv_bases!(c, pc, on, jh.m; held = get(jh, :pts, nothing))
    for σ in eachcol(on)
        if _bf_home(pc, σ)
            push!(Js, Jp)
            push!(qs, p)
            push!(dirs, ones(Int, n))
            continue
        end
        q = _bf_base(pc, σ)
        _bf_within(Gc, hc, q) || return nothing
        qe = _bf_placed(c, jh, pc, σ, q)
        qe === nothing && return nothing
        q, e = qe
        _dv_points!(c, [_bf_col(q, h, j, 1) for j in 1:n], jh.m; held = get(jh, :pts, nothing))
        J, dr = zeros(length(e.y), n), ones(Int, n)
        for j in 1:n
            # a forward step leaving the piece is taken backward
            for o in (1, -1)
                ej = _bf_at(c, jh, _bf_col(q, h, j, o))
                kept = _bf_in(ej, B, σ)
                kept || (o == 1 ? continue : return nothing)
                J[:, j], dr[j] = (ej.y .- e.y) ./ (o * h[j]), o
                break
            end
        end
        push!(Js, [J ./ c.sd; P])
        push!(qs, q)
        push!(dirs, dr)
    end
    # a bound off its surface's side at a piece's base point is not on that surface
    for (b, xs) in co
        filter!(((x, s),) -> _bf_held(c, qs, p, x) ||
                             all(q -> q == p || _bf_with(_bf_phi(c, q), b, x, s), qs), xs)
    end
    filter!(kv -> !isempty(kv[2]), co)
    # each surface placed from each side's nearest run; the two places' difference its resolution
    ih = findfirst(σ -> σ == home, collect(eachcol(on)))
    # bound b's signed distance's slope in piece i, from its base point's column runs
    function slope(i, b)
        qs[i] == p && return lin[b]
        φq = _bf_phi(c, qs[i])
        (φq === nothing || !haskey(φq, b)) && return nothing
        g = zeros(n)
        for j in 1:n
            φj = _bf_phi(c, qs[i] .+ dirs[i][j] * h[j] .* ((1:n) .== j))
            (φj === nothing || !haskey(φj, b)) && return nothing
            g[j] = (φj[b] - φq[b]) / (dirs[i][j] * h[j])
        end
        return any(!=(0), g) ? g : nothing
    end
    # bound b's run nearest its surface on side s, of its base points, p and p's column runs
    function nearest(b, s)
        zs = [(z, φz[b]) for (z, φz) in
              [(z, _bf_phi(c, z)) for z in [qs; [p];
               [p .+ o * h[j] .* ((1:n) .== j) for j in 1:n, o in (1, -1)
                if _bf_run(jh, j, o) !== nothing]]]
              if φz !== nothing && haskey(φz, b) && (φz[b] < 0) == s]
        return isempty(zs) ? nothing : zs[argmin([abs(v) for (_, v) in zs])]
    end
    ph, lg, res, zn = Dict{Any,Float64}(), Dict{Any,Vector{Float64}}(), zeros(k), Dict{Any,Any}()
    for (ib, b) in enumerate(B)
        ot = setdiff(1:k, ib)
        function place(s)
            g = slope(findfirst(σ -> σ[ib] == s && σ[ot] == home[ot], collect(eachcol(on))), b)
            zf = nearest(b, s)
            (g === nothing || zf === nothing) && return nothing
            zn[(b, s)] = zf
            z, φn = zf
            return g, φn + dot(g, p .- z), abs(φn) / norm(g)
        end
        so, sn = place(false), place(true)
        (so === nothing || sn === nothing) && return nothing
        (go, eo, d_o), (gn, en, dn) = so, sn
        en *= dot(go, gn) / dot(gn, gn)
        ph[b], lg[b], res[ib] = d_o <= dn ? eo : en, go, abs(eo - en)
    end
    Gm = reduce(hcat, [lg[b] for b in B])
    M = Gm' * W * Gm
    rank(M) == k || return nothing
    _bf_curvature!(c, p, lg, B)
    # each piece's region by its own slopes, from p's value or the nearest run on each side
    cones, crhs = Matrix{Float64}[], Vector{Float64}[]
    for (i, σ) in enumerate(eachcol(on))
        G, v = zeros(k, n), zeros(k)
        for (ib, b) in enumerate(B)
            g = slope(i, b)
            g === nothing && return nothing
            z, φn = σ[ib] == home[ib] ? (p, φ0[b]) : zn[(b, σ[ib])]
            o = σ[ib] ? 1.0 : -1.0
            G[ib, :], v[ib] = o .* g, -o * (φn + dot(g, p .- z))
        end
        push!(cones, G)
        push!(crhs, v)
    end
    # each piece's model at p: home's slopes onto the surfaces it crosses, its own past them
    rs = map(enumerate(eachcol(on))) do (i, σ)
        C = σ .!= home
        t = [C[i] ? -ph[B[i]] : 0.0 for i in 1:k]
        r .+ (Js[ih] .- Js[i]) * (any(C) ? W * Gm * (M \ t) : zeros(n))
    end
    # each column's way onto the bound, and its distance along the column to the surface
    side = [lg[B[i]][j] == 0 ? 0 : -Int(sign(lg[B[i]][j])) for j in 1:n, i in 1:k]
    gap = [lg[B[i]][j] == 0 ? NaN : -ph[B[i]] / lg[B[i]][j] for j in 1:n, i in 1:k]
    hess = [get(c.surf, b, (; H = zeros(n, n))).H for b in B]
    # a difference of two runs over h carries sqrt(2) times the readouts' noise sd over h
    ny = length(aux.ev.y)
    cn = [maximum(norm(view(J, 1:ny, j)) for J in Js) for j in 1:n]
    nz = maximum((SLOPE_NOISE_SDS * sqrt(2) * norm(level) / h[j] / cn[j] for j in 1:n
                  if cn[j] > 0); init = 0.0)
    # p within a column step of each surface
    near = all(abs(ph[b]) <= norm(lg[b] .* h) for b in B)
    out = (; Js, rs, cones, crhs, noise = nz, normals = Gm, hess, near, resolution = res)
    isempty(co) || (out = merge(out, (; coincident = [x for b in B for (x, _) in get(co, b, ())])))
    act && (out = merge(out, (; active = size(P, 1))))
    ax && (out = merge(out, (; anchor = BitVector(extra))))
    # one bound: as a kink's two pieces, A where it is active
    k == 1 && return merge(out, (; JA = Js[2], JB = Js[1], side = vec(side), gap = vec(gap),
                                bound = only(B)))
    return merge(out, (; on, home, side, gap, bound = B))
end

"Each surface's curvature by SR1 on its slack's slope as it changes between stalls."
function _bf_curvature!(c, p, lg, B)
    haskey(c, :surf) || return
    for b in B
        g, o = lg[b], get(c.surf, b, nothing)
        H = o === nothing ? zeros(length(p), length(p)) :
            o.p == p ? o.H : _lm_sr1(o.H, p .- o.p, g .- o.g)
        c.surf[b] = (; p = copy(p), g, H)
    end
    return
end

"The 2^k pieces at p where the k bounds B switch: each crossing column's slope from two runs in it."
function _bf_corner(c, jh, p, aux, level, K, B, gs = [[b] for b in B])
    cols, n, k = jh.cols, length(p), length(B)
    st(e) = [b in e.flags for b in B]
    home = st(aux.ev)
    side, gap, ln = zeros(Int, n, k), fill(NaN, n, k), Dict{Int,Any}()
    for j in K
        # one side keeps p's state, the other crosses the bounds C
        l = _bf_line(jh, p, aux, j, B)
        l === nothing && return nothing
        f, kk, s, e1, q1, q2, C = l.f, l.k, l.s, l.e1, l.q1, l.q2, l.C
        e2 = first(_bf_kept(c, jh, q2))
        e2.ok && e2.flags isa AbstractSet && st(e2) == st(e1) || return nothing
        all(e -> _bf_together(e, aux.ev, gs), (f[1], kk[1], e1, e2)) || return nothing
        g = (e2.y .- e1.y) ./ (q2[j] - q1[j])
        side[j, C] = [b in f[1].flags ? 1 : -1 for b in B[C]]
        hs = s * cols.step[j]
        u = ((aux.ev.y .- (s == 1 ? kk[1] : f[1]).y) ./ hs .- g) ./ c.sd
        v = (e1.y .- g .* hs .- aux.ev.y) ./ c.sd
        gap[j, C] .= dot(u, u) > 0 ? dot(u, v) / dot(u, u) : NaN
        ln[j] = merge(l, (; g, e2))
    end
    on = _bf_on(k)
    Js = Matrix{Float64}[]
    for σ in eachcol(on)
        Jσ = copy(jh.J)
        for j in K
            x = _bf_back(ln, K, j, σ, home, cols.step)
            x === :home && continue
            x === :cross && (Jσ[:, j] = ln[j].g; continue)
            x === nothing && return nothing
            q, i = x
            e = _bf_at(c, jh, q)
            C = ln[j].C
            e.ok && e.flags isa AbstractSet && st(e)[C] == σ[C] || return nothing
            _bf_together(e, aux.ev, gs) || return nothing
            Jσ[:, j] = (ln[K[i]].e2.y .- e.y) ./ (ln[K[i]].q2[j] - q[j])
        end
        push!(Js, Jσ)
    end
    P = _bf_prior(c.ds, p)[2]
    nz = -Inf
    for j in K
        a = -Inf
        for J in Js
            a = max(a, norm(J[:, j] ./ c.sd))
        end
        nz = max(nz, SLOPE_NOISE_SDS * sqrt(2) * norm(level) / cols.step[j] / a)
    end
    return (; Js = [[J ./ c.sd; P] for J in Js], on, side, noise = nz, gap, home, bound = B)
end

_bf_on(k) = BitMatrix([(i >> (b - 1)) & 1 == 1 for b in 1:k, i in 0:(2^k - 1)])

"Corner piece σ's column j: :home, :cross, (q, i) or nothing."
function _bf_back(ln, K, j, σ, home, step)
    l = ln[j]
    σ[l.C] == home[l.C] && return :home
    σ[l.C] == l.cross[l.C] && return :cross
    i = findfirst(i -> i != j && ln[i].cross[l.C] == σ[l.C], K)
    i === nothing && return nothing
    # from that run, back along column j, away from the bounds column j crosses
    q = copy(ln[K[i]].q2)
    q[j] -= l.s * step[j]
    return q, i
end

"Whether a run bound's state differs between the runs of two evaluations."
_bf_crossed(a, b) = a.ev.flags isa AbstractSet && b.ev.flags isa AbstractSet &&
                    a.ev.flags != b.ev.flags

"Same bounds, same measurement."
_bf_alike(a, b) = isequal(a.ev.flags, b.ev.flags) && a.meas === b.meas

"LM from p0, its run (e0, a0) under measurement m0 and Jacobian jh0 there; r's noise `level`."
function _bf_lm(c, cells, p0, (e0, a0), m0, jh0, meas, level, measures;
                central = c.ds.spec.jacobian === :central, close = true)
    ds, sp, nt = c.ds, c.ds.spec, nrow(c.ds.targets)
    cur, mat, held, fresh, given = Ref{Any}(m0), Ref(p0), Ref{Any}(jh0), Ref(true), Ref(true)
    carry = get(jh0, :carry, nothing)
    function jacobian(p, aux, cen)
        # the Jacobian given serves the first iteration
        reuse = fresh[] && p == jh0.p && aux.meas === m0 && (jh0.central || !cen)
        fresh[] = false
        reuse || (held[] = _bf_jac(c, cells, p, aux.ev, aux.meas, cen, false; carry,
                                   from = _bf_from(held[], p, aux.meas)))
        return [held[].J ./ c.sd; _bf_prior(ds, p)[2]]
    end
    function residual(p)
        # the run given at p0 is not run again
        if given[] && p == p0
            given[] = false
            return _bf_resid(c, p, e0), true, (; ev = e0, meas = m0, a0.recs, a0.res)
        end
        _dv_guess!(c, cells, p, cur[]; carry,
                   meas = measures && sp.measurement === :per_iteration ? meas : nothing)
        ev, a = _bf_eval(c, p, cur[])
        return ev.ok ? _bf_resid(c, p, ev) : fill(NaN, nt + length(_bf_prior(ds, p)[1])), ev.ok,
               (; ev, meas = cur[], a.recs, a.res)
    end
    function accepted(p, r, aux)
        measures && sp.measurement === :per_iteration && p != mat[] || return r, aux
        m, why = _bf_measure(c, p, meas)
        # the measuring run's replay at p repeats that run's check, so both refuse as one
        isempty(why) && _dv_guess!(c, cells, p, m; carry)
        ev, a = isempty(why) ? _bf_eval(c, p, m) : (FitEval(Float64[], false, nothing, why), (;))
        ev.ok || refuse("fit_baseline: the run that measures at an accepted iterate is not \
            usable: $(ev.why); set measurement = :start")
        cur[], mat[] = m, copy(p)
        return _bf_resid(c, p, ev), (; ev, meas = m, a.recs, a.res)
    end
    G, hv, _ = _bf_constraints(ds)
    out = _lm(p0, residual, jacobian, accepted; G, h = hv,
              ctl = (max_iter = sp.max_iter, tol = sp.tol, lambda0 = FIT_LAMBDA0,
                     lambda_max = FIT_LAMBDA_MAX, central, exact = findall(ds.targets.exact),
                     sp.exact_rows, cross_floor = sp.crossed_trials === :bisected,
                     slack_first = sp.kink_pieces === :slacks,
                     noise = [level; zeros(length(first(_bf_prior(ds, p0))))],
                     pieces = (p, aux, J) -> _bf_pieces(c, held[], p, aux, level),
                     surfaces = (p, aux, J) -> _bf_slack_pieces(c, held[], p, aux, level),
                     columns = (p, aux, J) -> _bf_pieces(c, held[], p, aux, level;
                                                         surfaces = false),
                     join = (p, aux, J, σ) -> _bf_pieces(c, held[], p, aux, level; extra = σ),
                     crossed = _bf_crossed, ahead = (q, more) -> _dv_next!(c, q, more, cur[]),
                     broyden = sp.jacobian_updates === :broyden ? _bf_alike : nothing))
    # the solution's own columns: the last central Jacobian, taken there; a refit needs none
    !close || held[].p == out.p && held[].central ||
        (held[] = _bf_jac(c, cells, out.p, out.aux.ev, out.aux.meas, true, false; carry,
                          from = _bf_from(held[], out.p, out.aux.meas)))
    return out, held[]
end

"The fit from a usable start p0 under context c: measurement, the start's Jacobian, LM, finish."
function _bf_solve(c, user, p0, meas)
    c = _bf_layered(c)
    s = _bf_core(c, p0, meas)
    return _bf_finish(c, user, s.out, p0, s.jh, _bf_constraints(c.ds), s.scols,
                      (s.measures, meas), s.dx)
end

"The solve from p0 up to its tables; `given`: whether it measures and its measurement at p0."
function _bf_core(c, p0, meas; given = nothing)
    ds, mm, dyn, sp = c.ds, c.mm, c.dyn, c.ds.spec
    nt = nrow(ds.targets)
    measures = given === nothing ? _bl_measures(ds, mm, dyn, p0) : given.measures
    m0 = given === nothing ? nothing : given.m
    if measures && given === nothing
        m0, why = _bf_measure(c, p0, meas; start = true)
        isempty(why) || refuse("fit_baseline: the run that measures at the start is not usable: \
            $why; give a start whose run solves every period")
    end
    e0, a0 = _bf_eval(c, p0, m0)
    e0.ok || refuse("fit_baseline: the run at the start is not usable: $(e0.why); \
        $(startswith(e0.why, "target row") ? "drop that target, or read what the run defines \
        there" : "give a start whose run solves every period")")
    cells = _bf_cells(ds, mm)
    jh0 = _bf_jac(c, cells, p0, e0, m0, false, true)
    scols = jh0.cols
    _bf_zero(c, scols, jh0.J, e0, jh0.h)
    # a column inert at the start is not unresolved: its instrument's inert option rules it
    nil = _bd_inert(scols, jh0.J, _bd_noise(scols, e0.y, ds.targets.value))
    for j in findall(nil)
        _bf_inert_of(ds, j) === :refuse && refuse("fit_baseline falls short: \
            $(_bf_inert_text(ds, _bf_run_bounds(a0.res, c.T), j, "the start"))")
    end
    pol0 = _bf_polish(c, p0)
    unres = _bf_unresolved(ds, scols[.!nil, :], sp.noise_tol; pol = pol0)
    # a column the start cannot resolve refuses before any iteration; the solution's are told
    sp.on_miss === :refuse && !isempty(unres) && refuse("fit_baseline falls short: \
        $(join(unres, "; ")); or set on_miss = :report to keep the fit")
    # r's noise per row, from the start's columns, not below the rounding of its value
    fl = eps() .* max.(abs.(e0.y), abs.(ds.targets.value))
    lev0 = max.(_fd_level(scols, nt), fl)
    out, jh = _bf_lm(c, cells, p0, (e0, a0), m0, jh0, meas, lev0 ./ c.sd, measures)
    jh = _bf_noise_at(c, jh)
    lev1 = _fd_level(jh.cols, nt)
    # levels compared above the value's rounding, which no noise end can doubt
    rd = ZERO_ROUNDING .* max.(abs.(e0.y), abs.(out.aux.ev.y), abs.(ds.targets.value))
    # a level past NOISE_GAIN under the start's: the stop heard noise that is not there
    used, re = lev0, any(i -> 0 < lev1[i] && NOISE_GAIN * max(lev1[i], rd[i]) <
                              max(lev0[i], rd[i]), 1:nt)
    if re
        used = [x > 0 ? max(x, f) : y for (x, y, f) in zip(lev1, lev0, fl)]
        stop1 = (; out.p, out.status)
        o2, j2 = _bf_lm(c, cells, out.p, (out.aux.ev, out.aux), out.aux.meas, jh, meas,
                        used ./ c.sd, measures; central = true)
        j2.p == jh.p || (j2 = _bf_noise_at(c, j2))
        # the Jacobian it was handed is counted once
        out = merge(o2, (; iterations = out.iterations + o2.iterations - 1,
                         trace = vcat(out.trace, o2.trace)))
        jh, lev1 = j2, _fd_level(j2.cols, nt)
    end
    noise = DataFrame(name = ds.targets.name, start = lev0, solution = lev1, used = used,
                      rounding = rd)
    dx = (; cells, J0 = jh0.J, scols, e0, a0, m0, noise, re, reentry = re ? stop1 : nothing)
    return (; out, jh, scols, measures, dx)
end

"The kinks a column met at the solution: one row per bound that switched within its step."
function _bf_kinks(ds, cols)
    df = DataFrame(parameter = String[], period = Int[], variable = String[], bound = Symbol[],
                   side = Symbol[], jump = Float64[])
    for (j, r) in enumerate(eachrow(cols))
        isnan(r.jump) && continue
        for (t, v, b) in something(r.switched, ())
            push!(df, (ds.names[j], t, v, b, r.side, r.jump))
        end
    end
    return df
end

"The run's bounds active at the solution, less those on their bound in every period."
function _bf_run_bounds(res, T)
    df = DataFrame(period = Int[], variable = String[], bound = Symbol[])
    (res === nothing || !hasproperty(res, :bounds)) && return df
    b = res.bounds
    n = Dict{Tuple{String,Symbol},Int}()
    foreach(r -> n[(r.variable, r.bound)] = get(n, (r.variable, r.bound), 0) + 1, eachrow(b))
    for r in eachrow(b)
        n[(r.variable, r.bound)] < T && push!(df, (r.period, r.variable, r.bound))
    end
    return df
end

"The fit at the solution: tables, shortfalls by on_miss, the measurement check, the growth check."
function _bf_finish(c, user, out, p0, jh, (G, hv, what), scols, (measures, meas), dx)
    ds, sp, tg = c.ds, c.ds.spec, c.ds.targets
    p, ev = out.p, out.aux.ev
    _bf_pool(c, p, "the fitted parameters")
    miss = ev.y .- tg.value
    met = abs.(miss) .<= tg.sd
    tgt = DataFrame(name = tg.name, label = tg.label, period = tg.period, value = tg.value,
                    fitted = ev.y, miss = miss, miss_sd = miss ./ tg.sd, sd = tg.sd,
                    exact = tg.exact, met = met)
    act = _bf_active(G, hv, p)
    mu = zeros(length(hv))
    length(out.mu) == length(hv) && (mu .= out.mu)
    on = fill(:none, length(p))
    mult = zeros(length(p))
    for (i, (k, j)) in enumerate(what)
        k === :row && continue
        act[i] && (on[j] = k)
        mult[j] += mu[i]
    end
    par = DataFrame(name = ds.names, value = p, start = p0, prior = ds.p0, lower = ds.lower,
                    upper = ds.upper, on_bound = on, multiplier = mult,
                    unit = reduce(vcat, [fill(b.unit, length(c)) for (b, c) in
                                         zip(ds.blocks, ds.pcols)]))
    ri = [i for (i, (k, _)) in enumerate(what) if k === :row && act[i]]
    rows = DataFrame(row = [what[i][2] for i in ri], value = (G * p)[ri], bound = hv[ri],
                     multiplier = mu[ri])
    onb = ds.names[on .!== :none]
    rb = _bf_run_bounds(out.aux.res, c.T)
    # under :start the solution is measured again, and a target that moves past its sd misses
    moved = String[]
    if measures && sp.measurement === :start
        m, why = _bf_measure(c, p, meas)
        e2 = isempty(why) ? first(_bf_eval(c, p, m)) : FitEval(ev.y, false, nothing, why)
        e2.ok || push!(moved, "none read, as the run fails: $(e2.why)")
        for i in eachindex(ev.y)
            d = abs(e2.y[i] - ev.y[i]) / tg.sd[i]
            e2.ok && d > 1 && push!(moved, "\"$(tg.name[i])\" by $(round(d; sigdigits = 3)) sd")
        end
    end
    # the closing central Jacobian a stop short of convergence takes beyond max_iter
    extra = out.status !== :converged && out.iterations > sp.max_iter
    pol = _bf_polish(c, p)
    # shortfalls tell the solution: a column inert there, or failed, kinked or noisy there
    cr = _bd_crossing(out.kink) .& trues(length(p))
    nil = _bd_inert(jh.cols, jh.J, _bd_noise(jh.cols, ev.y, tg.value)) .& .!cr
    # a column crossing the certified kink, measured or switching only its bounds, told by it
    kb = out.kink === nothing || !hasproperty(out.kink, :bound) ? () :
         out.kink.bound isa Tuple ? (out.kink.bound,) : Tuple(out.kink.bound)
    kb = out.kink === nothing || !hasproperty(out.kink, :coincident) ? kb :
         (kb..., out.kink.coincident...)
    sk = [s === :kinked && w !== nothing && !isempty(kb) && all(in(kb), w)
          for (s, w) in zip(jh.cols.status, jh.cols.switched)]
    by = nil .| cr .& ((jh.cols.status .=== :ok) .| sk)
    sol = _bf_unresolved(ds, _bf_unresolved_at(jh.cols[.!by, :], sp.noise_tol), sp.noise_tol;
                         at = " at the solution", pol)
    for j in findall(nil)
        _bf_inert_of(ds, j) === :refuse && push!(sol, _bf_inert_text(ds, rb, j, "the solution"))
    end
    kinks = _bf_kinks(ds, jh.cols)
    sf = _bf_shortfalls(c, out.status, (out.iterations - extra, extra, kinks), tgt, sol,
                        moved, onb, rb; pol, unreached = out.unreached)
    haskey(dx, :seq) && (sf = dx.seq.shortfalls(sf, sol))
    sp.on_miss === :refuse && !isempty(sf) && refuse("fit_baseline falls short: \
        $(join(last.(sf), "; ")); or set on_miss = :report to keep the fit")
    foreach(x -> @warn("fit_baseline falls short: $(x[2])"), sf)
    _bf_emit(out.aux.recs)
    w = _bl_scaled(ds, c.dyn, p)
    growth, why = try
        check_growth(c.mm, w; external = sp.frame_external, capital = sp.frame_capital), ""
    catch e
        e isa Refusal || rethrow()
        nothing, e.msg
    end
    none = sp.frame === :none ? "frame = :none: no scale index follows the fitted paths; " : ""
    isempty(why) || @warn "$(none)the growth check refuses the fitted paths, and \
        fit.growth_refusal holds why: $why"
    isempty(why) && !isempty(none) && @warn "$(none)fit.growth holds the growth check on them"
    w = _bl_watch_read(ds, out.aux.res, c.mm)
    watch = DataFrame(name = ds.watch.name, label = ds.watch.label, period = ds.watch.period,
                      start = _bl_watch_read(ds, dx.a0.res, c.mm), fitted = w)
    sq = get(dx, :seq, nothing)
    dg = (sq === nothing ? _bd_diagnostics : sq.diagnostics)(c, out, p0, jh, dx, w,
                                                              findall(on .!== :none),
                                                              (G, hv, act), meas, measures)
    dr = _bu_draws(c, out, jh, dx, w, (G, hv, act), sf)
    # no run after this
    logs = DataFrame(level = [k[1] for k in c.order], message = [k[2] for k in c.order],
                     count = [c.tally[k] for k in c.order])
    return BaselineFit(ds, p, out.status, out.status === :converged,
                       all(tgt.met[tgt.exact]) && isempty(moved), last.(sf), sum(abs2, out.r),
                       out.iterations, c.runs[], tgt, par, rows, jh.J, out.kkt, out.opt, out.trace,
                       jh.cols, scols, kinks, rb, logs, baseline_dyn(ds, _bf_ran(c, user), p),
                       out.aux.meas, growth, why, dx.J0, watch, dx.noise, dx.re, dx.reentry,
                       dg.response,
                       dg.identification, dg.contributions, dg.sensitivity, dg.kink,
                       out.unreached, user, baseline_print(c.mm, user), nothing, dr,
                       _dv_stats(c), sq === nothing ? nothing : sq.blocks, c.periods[])
end

"The fit in brief: status, iterations and runs, objective, targets met, parameters on bounds."
function Base.show(io::IO, f::BaselineFit)
    t = f.targets
    ob = f.parameters.name[f.parameters.on_bound .!== :none]
    print(io, "BaselineFit\n  status: $(f.status)\n  iterations: $(f.iterations), runs: \
        $(f.evaluations)\n  objective: $(f.objective)\n  targets met: $(count(t.met)) of \
        $(nrow(t))\n  exact targets met: $(count(t.met .& t.exact)) of $(count(t.exact))\n  \
        parameters on bounds: $(isempty(ob) ? "none" : join(repr.(ob), ", "))")
end
