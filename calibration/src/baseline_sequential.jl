# Baseline calibration, the sequential engine: the path fitted block by block between target dates.

"Refuse a sequential Jacobian option the spec's engine or uncertainty cannot take."
function _sq_spec_checks(spec)
    spec.sequential_jacobian === :full || spec.engine === :sequential ||
        refuse("baseline spec: sequential_jacobian = :blocks sets the sequential engine's \
            Jacobian, and engine = :joint; set engine = :sequential, or drop sequential_jacobian")
    spec.sequential_jacobian === :blocks && spec.uncertainty !== :none &&
        refuse("baseline spec: sequential_jacobian = :blocks measures no block's parameters on \
            a later block's targets, which uncertainty = $(repr(spec.uncertainty)) reads; set \
            sequential_jacobian = :full, or uncertainty = :none")
    return
end

"The design note of the sequential engine: what it fits, and where it differs from the joint."
_sq_note(spec) = spec.engine === :sequential ? ["engine = :sequential fits block by block between \
    the target dates, each block on its own targets and priors; " * "it equals the joint fit where \
    each block is exactly identified by exact targets, its objective otherwise not below the \
    joint fit's"] : String[]

"The latest period a readout reads at any period: an index's base, else none."
_sq_reach(ro) = max(ro.kind === :index ? ro.base : 0, maximum(_sq_reach, ro.parts; init = 0))

"Refuse instrument `ins` whose segment g crosses a target date."
function _sq_crossing(ins, blk, g, dates)
    w = first(blk.segs[1]):last(blk.segs[end])
    d = first(x for x in dates if first(g) <= x < last(g))
    br = sort!(unique([ins.breaks; [x + 1 for x in dates if first(w) <= x < last(w)]]))
    refuse("instrument \"$(blk.label)\": engine = :sequential fits block by block between the \
        target dates $(join(dates, ", ")), and its segment of periods $(first(g))-$(last(g)) \
        crosses the date $d; set profile = :free, or profile = :piecewise with breaks = $br")
end

"The dates and blocks of a design: per block its periods, columns, target, prior and G rows."
function _sq_layout(ds)
    tg, T, np = ds.targets, ds.n_periods, length(ds.names)
    # a row is fitted where the last period it reads is solved
    date = [max(tg.period[i], _sq_reach(ds.spec.targets[tg.target[i]].readout))
            for i in axes(tg, 1)]
    dates = sort!(unique(date))
    per = [(i == 1 ? 2 : dates[i - 1] + 1):dates[i] for i in eachindex(dates)]
    last(dates) < T && push!(per, (last(dates) + 1):T)
    at(t) = findfirst(r -> t in r, per)
    bk = zeros(Int, np)
    for (b, blk) in enumerate(ds.blocks)
        w = size(blk.Eb, 2) ÷ length(blk.segs)
        for (i, j) in enumerate(ds.pcols[b])
            g = blk.segs[(i - 1) ÷ w + 1]
            k = at(first(g))
            last(g) in per[k] || _sq_crossing(ds.spec.instruments[b], blk, g, dates)
            bk[j] = k
        end
    end
    # a prior row or a constraint belongs to the latest block it reads
    of(M) = [maximum((bk[j] for j in axes(M, 2) if M[i, j] != 0); init = 0) for i in axes(M, 1)]
    pb, gb = of(last(_bf_prior(ds, ds.p0))), of(first(_bf_constraints(ds)))
    blocks = [(; k, periods = per[k], cols = findall(==(k), bk),
               trows = findall(d -> d in per[k], date), prows = findall(==(k), pb),
               grows = findall(==(k), gb)) for k in eachindex(per)]
    return (; dates, blocks, nt = nrow(tg), np)
end

"Block b in words."
_sq_name(b) = "block $(b.k), $(_bd_periods(collect(b.periods)))"

"Blocks of a sequential fit as a design: the full design's columns, rows and constraints in them."
struct _SqBlock
    full::BaselineDesign
    spec::BaselineSpec
    n_periods::Int
    cols::Vector{Int}
    names::Vector{String}
    targets::DataFrame
    trows::Vector{Int}
    prows::Vector{Int}
    grows::Vector{Int}
    blocks::Vector{Any}
    pcols::Vector{Vector{Int}}
    base::Vector{Float64}
end

"Blocks ks of layout L as a design, other columns read from `base`."
function _sq_block(ds, L, ks, base)
    get(f) = sort!(reduce(vcat, [getfield(L.blocks[k], f) for k in ks]; init = Int[]))
    cols, trows = get(:cols), get(:trows)
    at = Dict(j => i for (i, j) in enumerate(cols))
    return _SqBlock(ds, ds.spec, ds.n_periods, cols, ds.names[cols], ds.targets[trows, :], trows,
                    get(:prows), get(:grows), ds.blocks,
                    [[at[j] for j in g if haskey(at, j)] for g in ds.pcols], base)
end

"The full parameters of a block's x."
_sq_embed(ds::_SqBlock, x) = (p = copy(ds.base); p[ds.cols] = x; p)

baseline_dyn(ds::_SqBlock, dyn, x) = baseline_dyn(ds.full, dyn, _sq_embed(ds, x))
baseline_measurements(ds::_SqBlock, mm, dyn, x) =
    baseline_measurements(ds.full, mm, dyn, _sq_embed(ds, x))
baseline_read(ds::_SqBlock, res, mm, dyn) = baseline_read(ds.full, res, mm, dyn)[ds.trows]
_bl_watch_read(ds::_SqBlock, res, mm) = _bl_watch_read(ds.full, res, mm)
_bf_overflow(ds::_SqBlock, x) = _bf_overflow(ds.full, _sq_embed(ds, x))
_bf_cells(ds::_SqBlock, mm) = _bf_cells(ds.full, mm)[ds.cols]
_bd_held(ds::_SqBlock, rb, j) = _bd_held(ds.full, rb, ds.cols[j])

"The block's prior rows and their slopes on its own columns, earlier blocks' values in them."
function _bf_prior(ds::_SqBlock, x)
    r, J = _bf_prior(ds.full, _sq_embed(ds, x))
    return r[ds.prows], J[ds.prows, ds.cols]
end

"The block's bounds and rows on its own columns, the other columns' values carried to h."
function _bf_constraints(ds::_SqBlock)
    G, h, what = _bf_constraints(ds.full)
    o = setdiff(axes(G, 2), ds.cols)
    at = Dict(j => i for (i, j) in enumerate(ds.cols))
    w = [k === :row ? (k, j) : (k, at[j]) for (k, j) in what[ds.grows]]
    return G[ds.grows, ds.cols], h[ds.grows] .- G[ds.grows, o] * ds.base[o], w
end

"A sequential fit's held runs: per block, a run stopped before its runs' start, and its records."
struct _SqStates
    starts::Vector{Int}
    pre::Vector{Vector{Int}}
    at::Vector{Any}
    # what copies of a held run share, and the held runs read for it: one unsolved, one solved
    shared::IdDict{Any,Any}
    read::Vector{Bool}
    # a run past period one and its measurement, for measurements that leave period one alone
    one::Vector{Any}
end

_SqStates(starts, pre, at) = _SqStates(starts, pre, at, IdDict{Any,Any}(), [false, false], Any[])
_SqStates(L, la) = _SqStates([max(1, first(b.periods) - la) for b in L.blocks],
                             [reduce(vcat, [a.cols for a in L.blocks[1:(k - 1)]]; init = Int[])
                              for k in eachindex(L.blocks)], Any[nothing for _ in L.blocks])

"Periods a block's runs solve again before its own: one where a record reads next period's drivers."
_sq_lookahead(mm, dyn) = dyn.migration !== :none || dyn.capital_growth === :balanced &&
    (dyn.capital_accum || mm.opts.new_capital_ownership === :saving) ? 1 : 0

"Whether a run's period solves read the next period's parameters."
_sq_reads_ahead(ds, mm, dyn) = resolved(mm.d, mm.opts).bal && dyn.debt_target !== nothing &&
    dyn.debt_target_base === :target_holding && dyn.scale_lags === :adjusted &&
    ds.spec.frame !== :none

"Refuse a run whose period solves read the next period's parameters."
function _sq_ahead(ds, mm, dyn)
    _sq_reads_ahead(ds, mm, dyn) || return
    refuse("engine = :sequential: debt_target's levy on the target holding reads next period's \
        scale index, which a later block sets; " * "set scale_lags = :raw, debt_target_base = \
        :benchmark_offset, or engine = :joint")
end

"Solve period t of run dc, counted in c; false where it fails."
function _sq_period!(c, dc, t)
    c.periods[] += 1
    try
        return _period!(dc, t)
    catch
        # a run stopped by an error still reports its drift read, and its twin's
        _drift_stop(dc)
        rethrow()
    end
end

"Run dc set to go on under w, its steer's twin too."
function _sq_swap!(dc, w)
    getfield(dc, :vals)[:dyn] = w
    tw = dc.steer_twin[]
    tw === nothing || (getfield(tw, :vals)[:dyn] = _twin_dyn(dc.mm, w))
    return dc
end

"Whether block k's held run serves point q under m."
_sq_held(S, k, q, m) = (x = S.at[k]; x !== nothing && x.m === m &&
                        view(x.p, S.pre[k]) == view(q, S.pre[k]))

"Into d, as their own: the argument vectors of x's nonlinear solver rows, which nothing alters."
function _sq_rows!(d, x)
    MOI = JuMP.MOI
    seen, todo = IdDict{Any,Nothing}(), Any[x]
    while !isempty(todo)
        y = pop!(todo)
        (isbitstype(typeof(y)) || y isa Union{Module,Type,Symbol,String}) && continue
        if ismutable(y)
            haskey(seen, y) && continue
            seen[y] = nothing
        end
        if y isa MOI.VectorNonlinearFunction
            d[y.rows] = y.rows
        elseif y isa MOI.ScalarNonlinearFunction
            d[y.args] = y.args
        elseif y isa DenseArray
            isbitstype(eltype(y)) && continue
            foreach(i -> isassigned(y, i) && push!(todo, y[i]), eachindex(y))
        elseif typeof(y) isa DataType
            foreach(i -> isdefined(y, i) && push!(todo, getfield(y, i)), 1:nfields(y))
        end
    end
    return d
end

"A copy of S's held run dc, its nonlinear solver rows shared: no run alters a row, it adds anew."
_sq_fork(S, dc) = Base.deepcopy_internal(dc, copy(S.shared))

"f(), its log records added to `recs` and told here."
function _sq_told(f, recs)
    n = length(recs)
    try
        return CL.with_logger(_Erased(f), _FitLogger(CL.current_logger(), recs))
    finally
        _dv_tell(recs[(n + 1):end])
    end
end

"Hold dc as block i's run; the first unsolved and the first solved held run give the rows shared."
function _sq_hold!(S, i, dc, q, m, recs)
    s = S.starts[i] > 1 ? 2 : 1
    S.read[s] || (_sq_rows!(S.shared, dc); S.read[s] = true)
    S.at[i] = (; dc = _sq_fork(S, dc), p = copy(q), m, ok = true, recs = copy(recs))
    return
end

"Block k's held run for point q under m, and where none served the run built, for its caller."
function _sq_state(S, c, k, q, w, m)
    # a run on from a held one raises that one's messages as its own
    _sq_held(S, k, q, m) && (_dv_tell(S.at[k].recs); return S.at[k], nothing)
    j = findlast(i -> _sq_held(S, i, q, m), 1:(k - 1))
    if j === nothing
        dc, t, recs = _sq_begun(S, c, w, m)
    else
        dc, t, recs = _sq_swap!(_sq_fork(S, S.at[j].dc), w), S.starts[j], copy(S.at[j].recs)
        _dv_tell(recs)
    end
    for i in (something(j, 0) + 1):k
        for u in t:(S.starts[i] - 1)
            _sq_told(() -> _sq_period!(c, dc, u), recs) || return (; dc, ok = false), nothing
            u == 1 && _sq_keep1!(S, dc, m, recs)
        end
        t = S.starts[i]
        _sq_hold!(S, i, dc, q, m, recs)
    end
    return S.at[k], dc
end

"Whether measurement m leaves period one as it is: no foreign rate set or replayed."
_sq_one(m) = m !== nothing && m.nfa === nothing && get(m, :fit, nothing) === nothing &&
    (r = get(m, :record, nothing); r === nothing || r.nfa === nothing)

"S's run past period one that a run under m goes on from, or nothing."
function _sq_past1(S, m)
    (isempty(S.one) || first(S.starts) < 2 || !_sq_one(m)) && return nothing
    x = S.one[1]
    return (x.m.steer === nothing) == (m.steer === nothing) ? x : nothing
end

"A new run of w under m, its next period and its records: past period one where S holds it."
function _sq_begun(S, c, w, m)
    x, recs = _sq_past1(S, m), Any[]
    x === nothing && return _sq_told(() -> _start_run(deepcopy(c.mm), w; measured = m,
                                                      bounds = true), recs), 1, recs
    _dv_tell(x.recs)
    # its measurement set as a new run sets it; period one reads none of it
    dc = _sq_swap!(_sq_fork(S, x.dc), w)
    delete!(getfield(dc, :vals), :measured)
    _measure!(dc, m)
    getfield(dc, :vals)[:replay] = _replay_of(dc, m)
    return dc, 2, copy(x.recs)
end

"Keep dc, past period one under m, where m leaves that period as it is."
function _sq_keep1!(S, dc, m, recs)
    _sq_one(m) && first(S.starts) >= 2 || return
    isempty(S.one) && push!(S.one, nothing)
    S.one[1] = (; dc = _sq_fork(S, dc), m, recs = copy(recs))
    return
end

"A whole run of w under m begun as `_sq_begun` begins it, counted in c: its frames."
function _sq_full(S, c, w, m)
    _check_pool_root((; c.mm, dyn = w, measured = m))
    dc, t, recs = _sq_begun(S, c, w, m)
    for u in t:c.T
        _sq_told(() -> _sq_period!(c, dc, u), recs) || break
        u == 1 && _sq_keep1!(S, dc, m, recs)
    end
    return _frames(dc)
end

"A whole run at q of w under m from block k's held run, its pool checked as a whole run's is."
function _sq_whole(S, c, k, q, w, m)
    _check_pool_root((; c.mm, dyn = w, measured = m))
    return only(_sq_points(S, c, k, c.T, [q], [w], m))
end

"Frames of points qs under options ws in block k and m, run from the block's held run to upto."
function _sq_points(S, c, k, upto, qs, ws, m)
    return map(zip(qs, ws)) do (q, w)
        x, dc = _sq_state(S, c, k, q, w, m)
        x.ok || return _frames(x.dc)
        _sq_own(c, dc === nothing ? _sq_fork(S, x.dc) : dc, w, S.starts[k], upto)
    end
end

"Run dc, a held run's copy, run on under w from period t to upto, counted in c: its frames."
function _sq_own(c, dc, w, t, upto)
    _sq_swap!(dc, w)
    for u in t:upto
        _sq_period!(c, dc, u) || break
    end
    return _frames(dc)
end

"A context on design dsb: c's build, counts and logs; runs from block kof(q)'s held run to upto."
function _sq_context(c, dsb, S, kof, upto)
    cb = _with(_bf_context(dsb, c.mm, c.dyn; pre = get(c, :pre, nothing)),
               (; T = upto, c.runs, c.periods, c.under, c.tally, c.order))
    go(x, w, m) = (q = _sq_embed(dsb, x); only(_sq_points(S, cb, kof(q), upto, [q], [w], m)))
    return _with(cb, (; go, S, kof, full = (w, m) -> _sq_full(S, c, w, m)))
end

"Message msg of a refusal in block b."
function _sq_in(b, msg)
    a = "fit_baseline falls short: "
    startswith(msg, a) && return "fit_baseline falls short in $(_sq_name(b)): " * chopprefix(msg, a)
    return "fit_baseline, $(_sq_name(b)): " * chopprefix(msg, "fit_baseline: ")
end

"A block's shortfalls at its solution, as the joint fit's at its own."
function _sq_short(cb, r)
    ds, sp, tg = cb.ds, cb.ds.spec, cb.ds.targets
    out, jh = r.out, r.jh
    ev, p = out.aux.ev, out.p
    tgt = DataFrame(name = tg.name, exact = tg.exact, met = abs.(ev.y .- tg.value) .<= tg.sd,
                    miss_sd = (ev.y .- tg.value) ./ tg.sd)
    G, hv, what = _bf_constraints(ds)
    act = _bf_active(G, hv, p)
    onb = unique([ds.names[j] for (i, (k, j)) in enumerate(what) if k !== :row && act[i]])
    rb = _bf_run_bounds(out.aux.res, cb.T)
    extra = out.status !== :converged && out.iterations > sp.max_iter
    pol = _bf_polish(cb, p)
    cr = _bd_crossing(out.kink) .& trues(length(p))
    nil = _bd_inert(jh.cols, jh.J, _bd_noise(jh.cols, ev.y, tg.value)) .& .!cr
    by = nil .| cr .& (jh.cols.status .=== :ok)
    sol = _bf_unresolved(ds, _bf_unresolved_at(jh.cols[.!by, :], sp.noise_tol), sp.noise_tol;
                         at = " at the solution", pol)
    for j in findall(nil)
        _bf_inert_of(ds, j) === :refuse && push!(sol, _bf_inert_text(ds, rb, j, "the solution"))
    end
    return _bf_shortfalls(cb, out.status, (out.iterations - extra, extra, _bf_kinks(ds, jh.cols)),
                          tgt, sol, String[], onb, rb; pol, unreached = out.unreached)
end

"A block without targets: its parameters at the prior's constrained minimiser, with no run."
function _sq_prior(dsb, x0)
    sp = dsb.spec
    G, h, _ = _bf_constraints(dsb)
    return _lm(x0, x -> (first(_bf_prior(dsb, x)), true, nothing),
               (x, _, _) -> last(_bf_prior(dsb, x)), (x, r, aux) -> (r, aux); G, h,
               ctl = (max_iter = sp.max_iter, tol = sp.tol, lambda0 = FIT_LAMBDA0,
                      lambda_max = FIT_LAMBDA_MAX, central = true))
end

"Fit the blocks of L in turn from p0, measurement m0 taken there: p, measurement, its point, rows."
function _sq_sweep(c, L, S, p0, meas, measures, m0)
    sp = c.ds.spec
    p, m, mp, recs = copy(p0), m0, copy(p0), NamedTuple[]
    for b in L.blocks
        if isempty(b.cols)
            isempty(b.trows) && continue
            i = first(b.trows)
            refuse("target row \"$(c.ds.targets.name[i])\": no parameter of its block, \
                $(_sq_name(b)), moves it, and engine = :sequential fits a block's targets by \
                its own parameters; give an instrument \
                $(_bd_periods(collect(b.periods))), or set engine = :joint")
        end
        dsb = _sq_block(c.ds, L, [b.k], p)
        r0, q0 = c.runs[], c.periods[]
        if isempty(b.trows)
            o = _sq_prior(dsb, p[b.cols])
            p[b.cols] = o.p
            sf = o.status === :converged ? Pair{Symbol,String}[] :
                 [:status => "its prior's minimiser stops $(repr(o.status)) after \
                  $(o.iterations) of max_iter = $(sp.max_iter); raise max_iter"]
            push!(recs, (; b, kind = :prior, o, sf, runs = 0, periods = 0))
            continue
        end
        cb = _sq_context(c, dsb, S, _ -> b.k, last(b.periods))
        r = try
            _bf_core(cb, p[b.cols], meas; given = (; measures, m))
        catch e
            e isa Refusal || rethrow()
            refuse(_sq_in(b, e.msg))
        end
        p[b.cols] = r.out.p
        r.out.aux.meas === m || (m = r.out.aux.meas; mp = copy(p))
        sf = _sq_short(cb, r)
        isempty(sf) || sp.on_miss === :report || refuse("fit_baseline falls short in \
            $(_sq_name(b)): $(join(last.(sf), "; ")); or set on_miss = :report to keep the fit")
        push!(recs, (; b, kind = :fit, r, sf, cb, runs = c.runs[] - r0,
                     periods = c.periods[] - q0))
    end
    return p, m, mp, recs
end

"A cols table's row for a column no target reads: a block's after the last target date."
_sq_none() = (step = NaN, side = :none, status = :prior, noise = NaN, jump = NaN,
              switched = nothing, entry_noise = nothing, steps_tried = Float64[],
              noise_tried = Float64[], slope_forward = nothing, slope_backward = nothing,
              crossed = nothing)

"A cols table of every column from block tables `parts` (cols, rows, table), its vectors nt long."
function _sq_cols(names, nt, parts)
    df = similar(parts[end][3], length(names))
    for (j, n) in enumerate(names)
        df[j, :] = merge((; parameter = n), _sq_none())
    end
    wide(v, rows) = v === nothing ? v : (y = fill(NaN, nt); y[rows] = v; y)
    for (cols, rows, t) in parts, (i, j) in enumerate(cols)
        df[j, :] = t[i, :]
        for f in (:entry_noise, :slope_forward, :slope_backward)
            df[j, f] = wide(t[i, f], rows)
        end
    end
    return df
end

"Runs of a Jacobian kept by block column, keyed by full column."
_sq_runs(cols, runs) = Dict((cols[j], v) => x for ((j, v), x) in runs)

"Status ranks, the worst last."
const SQ_STATUS = (:converged, :max_iter, :stalled)

"The sequential fit from a usable start p0: block by block, then one full run and the finish."
function _sq_solve(c, user, p0, meas)
    ds, mm, dyn, sp = c.ds, c.mm, c.dyn, c.ds.spec
    _sq_ahead(ds, mm, dyn)
    L = _sq_layout(ds)
    nt, np, T = L.nt, L.np, ds.n_periods
    la = _sq_lookahead(mm, dyn)
    S = _SqStates(L, la)
    # whole runs go on from block 1's held run, which serves every point
    c0 = c
    c = _with(c, (; go = (q, w, m) -> _sq_whole(S, c0, 1, q, w, m),
                  full = (w, m) -> _sq_full(S, c0, w, m)))
    measures = _bl_measures(ds, mm, dyn, p0)
    m0 = nothing
    if measures
        m0, why = _bf_measure(c, p0, meas; start = true)
        isempty(why) || refuse("fit_baseline: the run that measures at the start is not usable: \
            $why; give a start whose run solves every period")
    end
    e0, a0 = _bf_eval(c, p0, m0)
    e0.ok || refuse("fit_baseline: the run at the start is not usable: $(e0.why); \
        $(startswith(e0.why, "target row") ? "drop that target, or read what the run defines \
        there" : "give a start whose run solves every period")")
    p, m, mp, recs = _sq_sweep(c, L, S, p0, meas, measures, m0)
    if measures && sp.measurement === :per_iteration && p != mp
        m, why = _bf_measure(c, p, meas)
        isempty(why) || refuse("fit_baseline: the run that measures at the fitted parameters is \
            not usable: $why; set measurement = :start")
    end
    # the run reported: one full run at p, holding each block's run on its way
    nb = length(L.blocks)
    kof(q) = something(findfirst(b -> view(q, b.cols) != view(p, b.cols), L.blocks), nb)
    dF = _sq_block(ds, L, 1:nb, p)
    cF = _sq_context(c, dF, S, kof, T)
    ef, af = _bf_eval(cF, p, m)
    d = last(L.dates)
    ef.ok || refuse("fit_baseline: the run at the fitted parameters is not usable: $(ef.why); \
        $(d < T ? "the periods after the last target date, $d, follow their instruments' \
        priors alone; give priors whose run solves there, or end those windows at period $d" :
        "set measurement = :start")")
    fits = NamedTuple[x for x in recs if x.kind === :fit]
    tg = ds.targets
    drift = Dict(x.b.k => maximum(abs.(ef.y[x.b.trows] .- x.r.out.aux.ev.y) ./
                                  tg.sd[x.b.trows]) for x in fits)
    # exact rows met in their block and missed on the full run
    gone = [(i, (ef.y[i] - tg.value[i]) / tg.sd[i]) for x in fits
            for (a, i) in enumerate(x.b.trows) if tg.exact[i] &&
            abs(x.r.out.aux.ev.y[a] - tg.value[i]) <= tg.sd[i] &&
            abs(ef.y[i] - tg.value[i]) > tg.sd[i]]
    tc = [x.b.k for x in fits]
    before(b) = reduce(vcat, [a.trows for a in L.blocks[1:(b.k - 1)]]; init = Int[])
    if sp.sequential_jacobian === :full
        dJ = _sq_block(ds, L, tc, p)
        cJ = _sq_context(c, dJ, S, kof, T)
        x = p[dJ.cols]
        # each block's carried steps
        cy = zeros(np)
        foreach(f -> (k = get(f.r.jh, :carry, nothing); k === nothing || (cy[f.b.cols] = k)), fits)
        jh = _bf_jac(cJ, _bf_cells(dJ, mm), x, ef, m, true, false; carry = cy[dJ.cols])
        jh = _bf_noise_at(cJ, jh)
        J, h = zeros(nt, np), fill(NaN, np)
        J[dJ.trows, dJ.cols] = jh.J
        h[dJ.cols] = jh.h
        cols = _sq_cols(ds.names, nt, [(dJ.cols, dJ.trows, jh.cols)])
        runs = _sq_runs(dJ.cols, jh.runs)
    else
        # a later block's response unmeasured, an earlier one's none
        J, h, runs = fill(NaN, nt, np), fill(NaN, np), Dict{Tuple{Int,Float64},Any}()
        for x in fits
            b, bj = x.b, x.r.jh
            J[before(b), b.cols] .= 0.0
            J[b.trows, b.cols] = bj.J
            h[b.cols] = bj.h
            merge!(runs, _sq_runs(b.cols, bj.runs))
        end
        cols = _sq_cols(ds.names, nt, [(x.b.cols, x.b.trows, x.r.jh.cols) for x in fits])
    end
    J[:, reduce(vcat, [x.b.cols for x in recs if x.kind === :prior]; init = Int[])] .= 0.0
    jhF = (; p, central = true, J, cols, h, runs, ev = ef, m)
    J0 = fill(NaN, nt, np)
    for x in fits
        J0[before(x.b), x.b.cols] .= 0.0
        J0[x.b.trows, x.b.cols] = x.r.dx.J0
    end
    J0[:, reduce(vcat, [x.b.cols for x in recs if x.kind === :prior]; init = Int[])] .= 0.0
    scols = _sq_cols(ds.names, nt, [(x.b.cols, x.b.trows, x.r.scols) for x in fits])
    noise = DataFrame(name = tg.name, start = zeros(nt), solution = zeros(nt), used = zeros(nt),
                      rounding = zeros(nt))
    for x in fits
        noise[x.b.trows, :] = x.r.dx.noise
    end
    re = NamedTuple[x for x in fits if x.r.dx.re]
    reentry = isempty(re) ? nothing :
              (q = copy(p); q[re[1].b.cols] = re[1].r.dx.reentry.p;
               (; p = q, re[1].r.dx.reentry.status))
    G, hv, what = _bf_constraints(ds)
    mu = zeros(length(hv))
    for x in fits
        length(x.r.out.mu) == length(x.b.grows) && (mu[x.b.grows] = x.r.out.mu)
    end
    # each block's solver record, then their reductions
    os = Any[x.kind === :fit ? x.r.out : x.o for x in recs]
    st = SQ_STATUS[maximum([findfirst(==(o.status), SQ_STATUS) for o in os])]
    kn = NamedTuple[x for x in fits if x.r.out.kink !== nothing]
    kink = isempty(kn) ? nothing :
           (k1 = kn[1].r.out.kink; n = zeros(np, size(k1.n, 2)); n[kn[1].b.cols, :] = k1.n;
            merge(k1, (; n = k1.n isa AbstractVector ? vec(n) : n)))
    un = [x.r.out.unreached for x in fits if x.r.out.unreached !== nothing]
    trace = reduce(vcat, [insertcols!(copy(x.kind === :fit ? x.r.out.trace : x.o.trace), 1,
                                      :block => x.b.k) for x in recs])
    out = (; p, r = _bf_resid(c, p, ef), aux = (; ev = ef, meas = m, af.recs, af.res), J,
           mu, kkt = maximum([o.kkt for o in os]), opt = maximum([o.opt for o in os]), status = st,
           trace, iterations = sum(x -> x.r.out.iterations, fits; init = 0), kink,
           unreached = isempty(un) ? nothing : first(un))
    blocks = _sq_table(ds, recs, drift)
    sq = (; L, recs, la, blocks)
    lost = isempty(gone) ? Pair{Symbol,String}[] :
           [:targets => "exact targets met in their block miss on the full run at the fitted \
            parameters: $(join(["\"$(tg.name[i])\" by $(round(v; sigdigits = 3)) sd"
                                for (i, v) in gone], ", ")), the run reading them otherwise \
            than their block's runs; set engine = :joint, or give the targets an sd"]
    # the full Jacobian's columns unresolved at p, told as the joint fit tells its own
    full = sp.sequential_jacobian === :full
    seqx = (; sq..., shortfalls = (sf, sol) -> _sq_shortfalls(recs, lost, sf,
                                                              full ? sol : String[]),
            diagnostics = (a...) -> _sq_diagnostics(sq, a...))
    dx = (; cells = _bf_cells(ds, mm), J0, scols, e0, a0, m0, noise, re = !isempty(re), reentry,
          seq = seqx)
    return _bf_finish(c, user, out, p0, jhF, (G, hv, what), scols, (measures, meas), dx)
end

"The shortfalls: each block's, named; the full run's targets; full-Jacobian columns; measurement."
function _sq_shortfalls(recs, lost, sf, sol)
    bs = Pair{Symbol,String}[]
    for x in recs, (k, t) in x.sf
        push!(bs, k => "$(_sq_name(x.b)): $t")
    end
    new = [t for t in sol if !any(b -> occursin(first(split(t, "\": ")) * "\"", b[2]), bs)]
    cs = isempty(new) ? Pair{Symbol,String}[] : [:columns => join(new, "; ")]
    return Pair{Symbol,String}[bs; lost; cs; [x for x in sf if x[1] === :measurement]]
end

"The blocks' table: periods, parameters, targets, fit, Jacobians and cost of each."
function _sq_table(ds, recs, drift)
    df = DataFrame(block = Int[], periods = UnitRange{Int}[], kind = Symbol[],
                   parameters = Vector{String}[], targets = Vector{String}[], status = Symbol[],
                   converged = Bool[], shortfalls = Vector{String}[], objective = Float64[],
                   iterations = Int[], runs = Int[], period_solves = Int[],
                   jacobian = Matrix{Float64}[], start_jacobian = Matrix{Float64}[],
                   drift = Float64[])
    for x in recs
        b, f = x.b, x.kind === :fit
        o = f ? x.r.out : x.o
        push!(df, (b.k, b.periods, x.kind, ds.names[b.cols], ds.targets.name[b.trows], o.status,
                   o.status === :converged, last.(x.sf), sum(abs2, o.r),
                   f ? o.iterations : 0, x.runs, x.periods,
                   f ? x.r.jh.J : zeros(0, length(b.cols)),
                   f ? x.r.dx.J0 : zeros(0, length(b.cols)), f ? drift[b.k] : 0.0))
    end
    return df
end

"The sequential step on residual r and Jacobian M: each block's least squares in turn, G st <= s."
function _sq_step(L, M, r, G = nothing, s = nothing)
    st = zeros(size(M, 2))
    for b in L.blocks
        isempty(b.cols) && continue
        rows = [b.trows; L.nt .+ b.prows]
        rk = r[rows] .+ M[rows, :] * st
        st[b.cols] = G === nothing ? -(M[rows, b.cols] \ rk) :
                     _lsi(M[rows, b.cols], rk, G[b.grows, b.cols],
                          s[b.grows] .- G[b.grows, :] * st).x
    end
    return st
end

"A sequential refit of design d2 from (q, a): block by block, then one full run."
function _sq_refit(sq, c, d2, (q, a), (cells, out, jh, meas, measures, level))
    n0, tg, L = c.runs[], c.ds.targets, sq.L
    S = _SqStates(L, sq.la)
    p, m, mp, rank, it, sf = copy(q), a.meas, copy(q), 1, 0, String[]
    measured = measures && d2.spec.measurement === :per_iteration
    failed(why) = (; o = (; p, status = :failed, iterations = it, aux = a), y = a.ev.y,
                   w = _bl_watch_read(c.ds, a.res, c.mm), sf = [why], runs = c.runs[] - n0,
                   met = false)
    for x in sq.recs
        b = x.b
        dsb = _sq_block(d2, L, [b.k], p)
        if x.kind === :prior
            o = _sq_prior(dsb, p[b.cols])
            p[b.cols] = o.p
            rank = max(rank, findfirst(==(o.status), SQ_STATUS))
            continue
        end
        cb = _sq_context(c, dsb, S, _ -> b.k, last(b.periods))
        y = p[b.cols]
        ev, ax = _bf_eval(cb, y, m)
        ev.ok || return failed("$(_sq_name(b)): its run at the refit's start is not usable: \
            $(ev.why)")
        # the block's own Jacobian where nothing before it or in its measurement moved
        same = y == x.r.jh.p && m === x.r.jh.m && view(p, S.pre[b.k]) == view(out.p, S.pre[b.k])
        jh0 = same ? x.r.jh : _bf_jac(cb, cells[b.cols], y, ev, m,
                                      d2.spec.jacobian === :central, false;
                                      carry = get(x.r.jh, :carry, nothing))
        o, _ = _bf_lm(cb, cells[b.cols], y, (ev, ax), m, jh0, meas, level[b.trows], measures;
                      close = false)
        p[b.cols] = o.p
        o.aux.meas === m || (m = o.aux.meas; mp = copy(p))
        it += o.iterations
        rank = max(rank, findfirst(==(o.status), SQ_STATUS))
        append!(sf, ["$(_sq_name(b)): $t" for t in _bd_short(cb, o, o.aux.ev.y)])
    end
    if measured && p != mp
        m, why = _bf_measure(_with(c, (; ds = d2)), p, meas)
        isempty(why) || return failed("the run that measures at the refit's end is not usable: \
            $why")
    end
    ef, af = _bf_eval(_with(c, (; ds = d2)), p, m)
    ef.ok || return failed("the run at the refit's end is not usable: $(ef.why)")
    o = (; p, status = SQ_STATUS[rank], iterations = it,
         aux = (; ev = ef, meas = m, af.recs, af.res))
    return (; o, ef.y, w = _bl_watch_read(c.ds, af.res, c.mm), sf, runs = c.runs[] - n0,
            met = all(abs.(ef.y .- tg.value)[tg.exact] .<= tg.sd[tg.exact]))
end

"Identification of block x: its targets' slopes Js and prior P on its free subspace Z."
function _sq_identify(names, x, Js, P, Z)
    x.kind === :fit && return _bd_identify(names, Js, P, Z)
    # a block without targets is told by its prior alone
    free = _bd_frees(Z)
    pars = DataFrame(name = names, free = free, share = [f ? 0.0 : NaN for f in free],
                     posterior_over_prior = [f ? 1.0 : NaN for f in free])
    return (; singular_values = Float64[], parameters = pars,
            combinations = DataFrame(share = Float64[], singular_value = Float64[],
                                     loadings = Vector{Float64}[]))
end

"The diagnostics of a sequential fit: each block's identification, the joint fit's others."
function _sq_diagnostics(sq, c, out, p0, jh, dx, w, held, (G, h, act), meas, measures)
    ds, p, tg, L = c.ds, out.p, c.ds.targets, sq.L
    np, nt, nA = length(p), nrow(tg), size(ds.A, 1)
    Id = Matrix{Float64}(I, np, np)
    P1 = _bf_prior(ds, p)[2]
    s0, s1 = sqrt.(_bd_var(_bf_prior(ds, p0)[2], Id)), sqrt.(_bd_var(P1, Id))
    rb = _bf_run_bounds(out.aux.res, c.T)
    cr = _bd_crossing(out.kink) .& trues(np)
    response = _bd_response(ds, dx.J0, jh.J, _bd_noise(dx.scols, dx.e0.y, tg.value),
                            _bd_noise(jh.cols, out.aux.ev.y, tg.value), s0, s1,
                            [cr[j] ? "" : _bd_held(ds, rb, j) for j in eachindex(p)])
    pars = DataFrame(name = ds.names, free = falses(np), share = fill(NaN, np),
                     posterior_over_prior = fill(NaN, np))
    cmb = DataFrame(block = Int[], share = Float64[], singular_value = Float64[],
                    loadings = Vector{Float64}[])
    sv, kink = Float64[], nothing
    ng = length(h) - nA
    for x in sq.recs
        b = x.b
        hl = [i for (i, j) in enumerate(b.cols) if j in held]
        ar = [i for i in 1:nA if act[ng + i] && (ng + i) in b.grows]
        Z = _bd_free(length(b.cols), hl, ds.A[ar, b.cols])
        Js = jh.J[b.trows, b.cols] ./ c.sd[b.trows]
        pc = x.kind === :fit && x.r.out.kink !== nothing ?
             _bf_pieces(x.cb, x.r.jh, x.r.out.p, x.r.out.aux, x.r.dx.noise.used ./ x.cb.sd;
                        surfaces = hasproperty(x.r.out.kink, :bound)) :
             nothing
        Pb, nb = P1[b.prows, b.cols], length(b.trows)
        many = pc !== nothing && haskey(pc, :on)
        ia = many ? findfirst(all, eachcol(pc.on)) : 0
        # at a kink, the piece where its bounds are active, the others in the kink record
        id = _sq_identify(ds.names[b.cols], x, pc === nothing ? Js :
                          many ? pc.Js[ia][1:nb, :] : pc.JA[1:nb, :], Pb, Z)
        if pc !== nothing && kink === nothing
            full(v, z) = (u = fill(z, np, size(v, 2)); u[b.cols, :] = v;
                          ndims(v) == 1 ? vec(u) : u)
            off(J) = _bd_identify(ds.names[b.cols], J[1:nb, :], Pb, Z)
            kink = merge(out.kink, (; gains = x.r.out.kink.gains .+ 0.0, pc.bound,
                                    side = full(round.(Int, pc.side), 0), gap = full(pc.gap, NaN),
                                    slope_noise = pc.noise,
                                    identification_off = many ?
                                        [off(J) for (i, J) in enumerate(pc.Js) if i != ia] :
                                        off(pc.JB)))
            many ? @info("fit_baseline: the fit converged on a kink, $(_bd_bound(pc.bound)) \
                switching at the solution; fit.identification holds the piece with them all \
                active, fit.kink the others") :
            @info("fit_baseline: the fit converged on a kink, $(_bd_bound(pc.bound)) switching \
                at the solution; fit.identification holds the piece with it active, fit.kink \
                the other")
        end
        pars[b.cols, :] = id.parameters
        append!(sv, id.singular_values)
        for r in eachrow(id.combinations)
            v = zeros(np)
            v[b.cols] = r.loadings
            push!(cmb, (b.k, r.share, r.singular_value, v))
        end
    end
    identification = (; singular_values = sort(sv; rev = true), parameters = pars,
                      combinations = sort(cmb, :share))
    known = Dict(p => ([out.aux.ev.y; w], ""))
    dx.m0 === out.aux.meas &&
        (known[p0] = ([dx.e0.y; _bl_watch_read(ds, dx.a0.res, c.mm)], ""))
    Jw = _bf_wslopes(jh, w)
    contributions = _bd_contributions(c, p, jh.J, Jw, known, out.aux.meas)
    sp = ds.spec
    sp.uncertainty === :sensitivity ||
        return (; response, identification, contributions, sensitivity = nothing, kink)
    args = (dx.cells, out, jh, meas, measures, dx.noise.used ./ c.sd)
    M = [jh.J ./ c.sd; P1]
    # what a refit reads of the fit, light enough to send to a worker
    sq = (; L, sq.la, recs = [(; x.b, x.kind, r = x.kind === :fit ? (; x.r.jh) : nothing)
                              for x in sq.recs])
    cs = _with(c, (; seq = (; step = (Mx, r, Gx, s) -> _sq_step(L, Mx, r, Gx, s),
                            first = d -> _sq_step(L, M, [zeros(nt); -(P1 * d)]),
                            refit = (cx, d2, from) -> _sq_refit(sq, cx, d2, from, args))))
    sensitivity = (; shift = sp.sensitivity === :scale ? nothing :
                             _bd_shift(cs, args, w, Jw, identification, s1, (G, h, act)),
                   scale = sp.sensitivity === :shift ? nothing : _bd_scale(cs, args, w))
    return (; response, identification, contributions, sensitivity, kink)
end
