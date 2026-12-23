# Baseline calibration, distributed evaluation: the runs a fit knows ahead, made on workers.

using Distributed

"A worker's peak memory, bytes."
const WORKER_MEMORY = PARAMETERS.baseline.worker_memory
"Memory kept for the parent and the system, bytes."
const PARENT_MEMORY = PARAMETERS.baseline.parent_memory
"Seconds between looks for a worker's answer."
const WORKER_POLL = 0.05
"Task-local key of the distributed fit."
const _DV_KEY = :jlmacro_distributed_fit
"Task-local key: batches run in this process, on copies."
const _DV_HERE = :jlmacro_distributed_here

"Runs made ahead, by point, with their measurements; a sequential block's by point and block."
mutable struct _DVStore
    pool::Vector{Int}
    token::Tuple{Int,UInt64}
    ds::Any
    mm::Any
    dyn::Any
    runs::Dict{Vector{Float64},Vector{Any}}
    own::Dict{Any,Vector{Any}}
    meas::Dict{Any,Vector{Any}}
    speculate::Symbol
    pending::Vector{Any}
    batches::Int
    shipped::Int
    used::Int
    guessed::Int
    timeout::Union{Nothing,Float64}
end

"A chain's runs, in order, and the fit it runs for."
struct _DVRec
    list::Vector{Any}
    token::Tuple{Int,UInt64}
end

"A logger that takes every record and keeps none."
struct _DVAll <: CL.AbstractLogger end
CL.min_enabled_level(::_DVAll) = CL.BelowMinLevel
CL.shouldlog(::_DVAll, a...) = true
CL.catch_exceptions(::_DVAll) = false
CL.handle_message(::_DVAll, a...; kw...) = nothing

"A logger that keeps every record."
struct _DVKeep <: CL.AbstractLogger
    recs::Vector{Any}
end
CL.min_enabled_level(::_DVKeep) = CL.BelowMinLevel
CL.shouldlog(::_DVKeep, a...) = true
CL.catch_exceptions(::_DVKeep) = false
CL.handle_message(l::_DVKeep, level, msg, _module, group, id, file, line; kw...) =
    push!(l.recs, (; level, msg, _module, group, id, file, line, kw))

"A logger that keeps every record from level `min` up."
struct _DVAbove <: CL.AbstractLogger
    min::CL.LogLevel
    recs::Vector{Any}
end
CL.min_enabled_level(l::_DVAbove) = l.min
CL.shouldlog(::_DVAbove, a...) = true
CL.catch_exceptions(::_DVAbove) = false
CL.handle_message(l::_DVAbove, level, msg, _module, group, id, file, line; kw...) =
    push!(l.recs, (; level, msg, _module, group, id, file, line, kw))

const _DV_HELD = Dict{Tuple{Int,UInt64},Any}()
"On a worker, by fit: the sequential blocks' held runs, and the measurements seen."
const _DV_SQ = Dict{Any,Any}()
const _DV_MEAS = Dict{Tuple{Int,UInt64},Vector{Any}}()
"On a worker, by fit: the joint fit's held runs."
const _DV_LAYER = Dict{Tuple{Int,UInt64},Any}()

_dv_hold!(token, x) = (_DV_HELD[token] = x; nothing)

function _dv_drop!(token)
    delete!(_DV_HELD, token)
    delete!(_DV_MEAS, token)
    delete!(_DV_LAYER, token)
    filter!(x -> first(x[1]) != token, _DV_SQ)
    return nothing
end

"Workers to use: `asked` where positive, else sized from free memory."
function _dv_count(asked)
    asked > 0 && return asked
    free = floor(Int, (Sys.free_memory() - PARENT_MEMORY) / WORKER_MEMORY)
    return clamp(_dv_have() + free, 1, Sys.CPU_THREADS)
end

"Workers running now."
_dv_have() = nprocs() == 1 ? 0 : length(workers())

"The store of a distributed fit, or nothing."
function _dv_open(ds, mm, dyn, license)
    sp = ds.spec
    # a fit on a worker runs there alone
    sp.evaluation === :distributed && myid() == 1 || return nothing
    get(task_local_storage(), _DV_HERE, false) && return _dv_here(ds, mm, dyn)
    license === nothing && refuse("evaluation = :distributed needs the PATH licence on workers: \
        set ENV[\"PATH_LICENSE_STRING\"] or pass license=")
    n = _dv_count(sp.nworkers)
    _dv_have() < n && addprocs(n - _dv_have())
    _load_workers(license)
    pool = workers()[1:n]
    s = _DVStore(pool, (myid(), rand(UInt64)), ds, mm, dyn, Dict{Vector{Float64},Vector{Any}}(),
                 Dict{Any,Vector{Any}}(), Dict{Any,Vector{Any}}(), sp.speculate, Any[], 0, 0, 0,
                 0, sp.worker_timeout)
    held = (; ds, mm, dyn)
    try
        @sync for w in pool
            @async remotecall_wait(_dv_hold!, w, s.token, held)
        end
    catch e
        _dv_close(s)
        _dv_refuse(e, "the fit's design, build or options")
    end
    return s
end

"A store whose batches run here."
function _dv_here(ds, mm, dyn)
    s = _DVStore(Int[], (myid(), rand(UInt64)), ds, mm, dyn, Dict{Vector{Float64},Vector{Any}}(),
                 Dict{Any,Vector{Any}}(), Dict{Any,Vector{Any}}(), ds.spec.speculate, Any[], 0, 0,
                 0, 0, ds.spec.worker_timeout)
    _dv_hold!(s.token, deepcopy((; ds, mm, dyn)))
    return s
end

"Refuse what a worker lacks to take `what`; else throw."
function _dv_refuse(e, what)
    x = e isa CompositeException ? first(e.exceptions) : e
    x isa TaskFailedException && (x = x.task.exception)
    x isa RemoteException || throw(e)
    msg = sprint(showerror, x.captured.ex)
    occursin("UndefVarError", msg) || occursin("not defined", msg) || throw(e)
    refuse("evaluation = :distributed: a worker cannot take $what: $(first(split(msg, '\n'))); \
        define the functions the spec or options name on every worker with @everywhere, give \
        them as anonymous functions, or set evaluation = :serial")
end

"Free what the workers hold."
function _dv_close(s)
    s isa _DVStore || return
    _dv_settle!(s)
    isempty(s.pool) && return _dv_drop!(s.token)
    for w in s.pool
        w in workers() && remotecall_wait(_dv_drop!, w, s.token)
    end
end

"f under store s, freed after."
_dv_within(f, ::Nothing) = f()

function _dv_within(f, s::_DVStore)
    try
        return task_local_storage(f, _DV_KEY, s)
    finally
        _dv_close(s)
    end
end

"The distributed fit's record, or nothing."
_dv_stats(c) = (s = get(c, :pre, nothing); s isa _DVStore ?
    (workers = length(s.pool), speculate = s.speculate, batches = s.batches,
     shipped = s.shipped, taken = s.used, unused = s.shipped - s.used, guessed = s.guessed) :
    nothing)

"The records the current logger would take, those past their maxlog too."
function _dv_admit(recs)
    out = Any[]
    for r in recs
        lv = convert(CL.LogLevel, r.level)
        lv.level >= CL._min_enabled_level[] || continue
        lg = CL.current_logger_for_env(lv, r.group, r._module)
        lg === nothing || CL.shouldlog(lg, r.level, r._module, r.group, :fit) && push!(out, r)
    end
    return out
end

"Tell records here."
_dv_tell(recs) = foreach(r -> CL.handle_message(CL.current_logger(), r.level, r.msg, r._module,
                                                 r.group, r.id, r.file, r.line; r.kw...),
                         _dv_admit(recs))

_dv_same(a, b) = a === b || isequal(a, b)

"The run at p under m taken from the store, counted and logged; or nothing."
_dv_eval(c, p, m) = _dv_eval(get(c, :pre, nothing), c, p, m)
_dv_eval(::Nothing, c, p, m) = nothing

"A run's key in c: a block's by full parameters, block, end and rows."
_dv_key(c, p) = haskey(c, :kof) ?
    (q = _sq_embed(c.ds, p); (q, c.kof(q), c.T, c.ds.cols, c.ds.trows)) : copy(p)

"The store of runs keyed as in context c."
_dv_runs(s, c) = haskey(c, :kof) ? s.own : s.runs

"Entry under m of d's list at key k, taken out of d; or nothing."
function _dv_pop!(d, k, m)
    v = get(d, k, nothing)
    v === nothing && return nothing
    i = findfirst(x -> _dv_same(x[1], m), v)
    i === nothing && return nothing
    x = popat!(v, i)
    isempty(v) && delete!(d, k)
    return x
end

function _dv_eval(s::_DVStore, c, p, m)
    k = _dv_key(c, p)
    # taken where its held run is held here; else made here, building that run
    haskey(c, :kof) && !_sq_held(c.S, k[2], k[1], m) && return nothing
    x = _dv_pop!(_dv_runs(s, c), k, m)
    x === nothing && return nothing
    _, (e, a), dp, sl = x
    recs = _dv_admit(a.recs)
    c.runs[] += 1
    c.periods[] += dp
    _bf_tally!(c, recs)
    # the bounds' slacks the run carries, as a run here records them
    sl === nothing || !haskey(c, :slack) || (c.slack[copy(p)] = sl)
    s.used += 1
    return e, (; recs, a.res)
end

function _dv_eval(r::_DVRec, c, p, m)
    # its held run built first, unlogged and uncounted
    held = !haskey(c, :kof) || _dv_prebuild(r, c, p, m)
    n0 = c.periods[]
    out = _bf_eval(_with(c, (; pre = nothing)), p, m)
    sl = haskey(c, :slack) ? get(c.slack, p, nothing) : nothing
    held && push!(r.list, (haskey(c, :kof) ? :own : :run, _dv_key(c, p), m,
                           (out, c.periods[] - n0, sl)))
    return out
end

"On a worker: c's runs on from held runs about d's base, kept across chains where own."
function _dv_layer(c, d)
    t = c.pre.token
    lc = _bf_layered(c; d.firsts, S = d.own ? get(_DV_LAYER, t, nothing) : nothing,
                     forked = true)
    haskey(lc, :lay) && lc.lay.S.starts == d.starts || return c
    d.own && (_DV_LAYER[t] = lc.lay.S)
    lc.base(d.base)
    return _with(lc, (; go = (q, w, m) -> lc.go(q, w, _dv_intern(t, m))))
end

"On a worker: c's held run for p under m built, unlogged; whether held."
function _dv_prebuild(r, c, p, m)
    q, k = _dv_key(c, p)
    mi = _dv_intern(r.token, m)
    w = baseline_dyn(c.ds, c.dyn, p)
    _dv_quiet() do
        try
            _sq_state(c.S, _with(c, (; periods = Ref(0))), k, q, w, mi)
        catch e
            e isa Refusal || e isa RunStop || rethrow()
        end
    end
    return _sq_held(c.S, k, q, mi)
end

"The key of a measuring run at p in context c: a sequential block's by its full parameters."
_dv_mkey(c, p) =
    haskey(c, :kof) ? (_sq_embed(c.ds, p), c.ds.cols, c.ds.trows) : (p, nothing, nothing)

"The logged measuring run at p, by `run`: taken from the store, or recorded on a worker."
_dv_record(c, p, run) = _dv_record(get(c, :pre, nothing), c, p, run)
_dv_record(::Nothing, c, p, run) = run()

function _dv_record(s::_DVStore, c, p, run)
    # a guess under way at p is waited for
    _dv_settle!(s)
    x = _dv_pop!(s.meas, _dv_mkey(c, p), nothing)
    x === nothing && return run()
    s.used += 1
    (out, recs), dp = x[2], x[3]
    c.periods[] += dp
    return out, _dv_admit(recs)
end

function _dv_record(r::_DVRec, c, p, run)
    n0 = c.periods[]
    x = run()
    push!(r.list, (:meas, _dv_mkey(c, p), nothing, (x, c.periods[] - n0)))
    return x
end

"Whether s holds point q of context c under m."
_dv_has(s, c, q, m) = any(x -> _dv_same(x[1], m), get(_dv_runs(s, c), _dv_key(c, q), ()))

"On a worker: m, or the measurement equal to it seen before in this fit."
function _dv_intern(token, m)
    m === nothing && return m
    v = get!(() -> Any[], _DV_MEAS, token)
    i = findfirst(x -> isequal(x, m), v)
    i === nothing || return v[i]
    push!(v, m)
    return m
end

"On a worker: the sequential block context d describes, its held runs kept across chains."
function _dv_block(cw, d)
    t = cw.pre.token
    full = something(d.full, cw.ds)
    c = _with(cw, (; mm = something(d.mm, cw.mm), dyn = something(d.dyn, cw.dyn)))
    dsb = _SqBlock(full, full.spec, full.n_periods, d.cols, full.names[d.cols],
                   full.targets[d.trows, :], d.trows, d.prows, d.grows, full.blocks, d.pcols,
                   d.base)
    fresh() = _SqStates(d.starts, d.pre, Any[nothing for _ in d.starts])
    held = d.full === nothing && d.mm === nothing && d.dyn === nothing
    S = held ? get!(fresh, _DV_SQ, (t, d.starts, d.pre)) : fresh()
    cb = _sq_context(c, dsb, S, d.kof, d.upto)
    # held runs serve a measurement equal in value, as here they serve the same one
    return _with(cb, (; go = (x, w, m) -> cb.go(x, w, _dv_intern(t, m))))
end

"p moved by x in column j."
_dv_step(p, j, x) = (q = Vector{Float64}(p); q[j] += x; q)

"On a worker: the runs chain(c) makes."
function _dv_work(token, chain)
    h = _DV_HELD[token]
    r = _DVRec(Any[], token)
    c = _bf_context(h.ds, h.mm, h.dyn; pre = r)
    _dv_quiet() do
        _polish_muted(_Erased(() -> try
            chain(c)
        catch e
            # the serial code refuses on its own
            e isa Refusal || e isa RunStop || rethrow()
        end))
    end
    return r.list
end

"A call Base's code compiles for once, not per closure type."
struct _Erased <: Function
    f::Any
end
(x::_Erased)() = x.f()

"f() logging nothing."
_dv_quiet(f) = CL.with_logger(_Erased(f), _DVAll())

"Chains on c's design, build and options: a sequential block's rebuilt there from its parts."
function _dv_bind(s, c, chains)
    if haskey(c, :kof)
        b = c.ds
        d = (; full = b.full === s.ds ? nothing : b.full, mm = c.mm === s.mm ? nothing : c.mm,
             dyn = c.dyn === s.dyn ? nothing : c.dyn, b.cols, b.trows, b.prows, b.grows, b.pcols,
             b.base, c.kof, upto = c.T, c.S.starts, c.S.pre)
        return [cw -> ch(_dv_block(cw, d)) for ch in chains]
    end
    x = (c.ds === s.ds ? (;) : (; c.ds))
    # a sequential fit's refits, by its own steps
    haskey(c, :seq) && (x = merge(x, (; c.seq)))
    c.mm === s.mm || (x = merge(x, (; c.mm)))
    c.dyn === s.dyn || (x = merge(x, (; c.dyn)))
    # a joint fit's runs on from held runs about its base
    if haskey(c, :lay) && c.forked[] === true && c.lay.B[] !== nothing
        own = c.ds === s.ds && c.mm === s.mm && c.dyn === s.dyn
        d = (; base = copy(c.lay.B[]), own, c.lay.firsts, c.lay.S.starts)
        return [cw -> ch(_dv_layer(_with(cw, x), d)) for ch in chains]
    end
    isempty(x) && return chains
    return [cw -> ch(_with(cw, x)) for ch in chains]
end

"Each chain(context) on the workers, its runs kept for the serial code to take."
function _dv_ahead!(c, chains)
    s = get(c, :pre, nothing)
    s isa _DVStore && !isempty(chains) && _dv_live(s) || return nothing
    _dv_settle!(s)
    chains = _dv_bind(s, c, chains)
    s.batches += 1
    # a chain whose worker exits keeps nothing
    out = Any[Any[] for _ in chains]
    next = Ref(1)
    try
        isempty(s.pool) && (out .= [_dv_work(s.token, deepcopy(ch)) for ch in chains])
        @sync for w in s.pool
            @async while next[] <= length(chains)
                k = next[]
                next[] += 1
                out[k] = _dv_call(s, w, _dv_work, s.token, chains[k])
            end
        end
    catch e
        _dv_lost!(s, e) || _dv_refuse(e, "a batch of the fit's runs")
    end
    foreach(list -> _dv_keep!(s, list), out)
    return nothing
end

"Whether s makes runs ahead: on workers, or here on copies."
_dv_live(s) = !isempty(s.pool) || haskey(_DV_HELD, s.token)

"A worker late past worker_timeout t."
struct _DVLate <: Exception
    worker_id::Int
    t::Float64
end

"f(args...) on worker w, within worker_timeout."
_dv_call(s, w, f, args...) = s.timeout === nothing ? remotecall_fetch(f, w, args...) :
                             _dv_fetch(s, w, remotecall(f, w, args...))

"Worker w's answer r; late, w is interrupted and removed."
function _dv_fetch(s, w, r)
    t = s.timeout
    t === nothing || timedwait(() -> isready(r), t; pollint = WORKER_POLL) === :ok || begin
        interrupt(w)
        rmprocs(w; waitfor = 0)
        throw(_DVLate(w, t))
    end
    return fetch(r)
end

"Whether e is only workers exiting or late: if so they leave the pool."
function _dv_lost!(s, e)
    xs = e isa CompositeException ? e.exceptions : [e]
    xs = [x isa TaskFailedException ? x.task.exception : x for x in xs]
    all(x -> x isa Union{ProcessExitedException,_DVLate}, xs) || return false
    late = [x.worker_id for x in xs if x isa _DVLate]
    gone = filter(w -> !(w in workers()) || any(x -> x.worker_id == w, xs), s.pool)
    filter!(!in(gone), s.pool)
    n = length(s.pool)
    rest = "the fit goes on with $n worker$(n == 1 ? "" : "s"), its runs not made ahead made here"
    ex, lt = filter(!in(late), gone), filter(in(late), gone)
    isempty(ex) || @warn "evaluation = :distributed: worker $(join(ex, ", ")) exited; $rest"
    isempty(lt) || @warn "evaluation = :distributed: worker $(join(lt, ", ")) gave no answer \
        within worker_timeout = $(s.timeout) s and is removed; $rest"
    return true
end

"Keep a chain's runs."
function _dv_keep!(s, list)
    for (kind, k, m, x) in list
        push!(get!(() -> Any[], kind === :run ? s.runs : kind === :own ? s.own : s.meas, k),
              (m, x...))
        s.shipped += 1
    end
end

"Under speculate = :columns, trial point p's measuring run and replay, or Jacobian runs, begun."
function _dv_guess!(c, cells, p, m; meas = nothing, carry = nothing)
    s = get(c, :pre, nothing)
    s isa _DVStore && s.speculate === :columns && !isempty(s.pool) || return nothing
    return _dv_guessing!(s, c, cells, p, m, meas, carry)
end

"The guesses of `_dv_guess!`, begun."
function _dv_guessing!(s, c, cells, p, m, meas, carry)
    _dv_settle!(s; wait = false)
    if meas !== nothing
        haskey(s.meas, _dv_mkey(c, p)) && return nothing
        q = copy(p)
        chains = [cw -> ((mw, why) = _bf_measure(cw, q, meas); isempty(why) && _bf_eval(cw, q, mw);
                         nothing)]
    else
        h = _bf_first(first(_bf_steps(c, cells, p)), carry)
        sides = c.ds.spec.jacobian === :central ? (1, -1) : (1,)
        qs = Vector{Float64}[]
        for j in eachindex(p), k in sides
            q = _dv_step(p, j, k * h[j])
            _dv_has(s, c, q, m) || push!(qs, q)
        end
        chains = [cw -> _bf_eval(cw, q, m) for q in qs]
    end
    stop, next = Ref(false), Ref(1)
    ch = _dv_bind(s, c, chains)
    tasks = map(s.pool) do w
        @async while !stop[] && next[] <= length(ch)
            k = next[]
            next[] += 1
            list = _dv_call(s, w, _dv_work, s.token, ch[k])
            s.guessed += length(list)
            _dv_keep!(s, list)
        end
    end
    append!(s.pending, [(stop, t) for t in tasks])
    # each worker takes a point before the trial holds this process
    yield()
    return nothing
end

"Stop guesses; wait for runs under way."
function _dv_settle!(s; wait = true)
    foreach(x -> x[1][] = true, s.pending)
    wait || return
    try
        foreach(x -> Base.wait(x[2]), s.pending)
    catch e
        _dv_lost!(s, e) || _dv_refuse(e, "a guessed run")
    end
    empty!(s.pending)
end

"Chains of the Jacobian's columns held neither in the store nor in `seed`."
function _dv_columns!(c, p, ev, m, h, hmin, central, noise, seed = nothing)
    s = get(c, :pre, nothing)
    s isa _DVStore || return nothing
    # guesses under way are kept before what is held is read
    _dv_settle!(s)
    js = Int[]
    at(j, k) = seed !== nothing && haskey(seed, (j, _dv_step(p, j, k * h[j])[j]))
    for j in eachindex(p)
        _dv_has(s, c, _dv_step(p, j, h[j]), m) || at(j, 1) && (!central || at(j, -1)) ||
            push!(js, j)
    end
    sj(j) = seed === nothing ? nothing : filter(x -> first(x[1]) == j, seed)
    # central steps a side each where that fills the workers sooner
    w = length(s.pool)
    central && !noise && w > 1 && cld(2 * length(js), w) < 2 * cld(length(js), w) &&
        return _dv_points!(c, [_dv_step(p, j, k * h[j]) for j in js for k in (1, -1)
                               if !at(j, k)], m)
    _dv_ahead!(c, [cw -> _dv_column(cw, p, ev, m, h, hmin, central, noise, j, sd)
                   for j in js for sd in (sj(j),)])
end

"Column j of `_bf_jac` alone."
function _dv_column(c, p, ev, m, h, hmin, central, noise, j, seed = nothing)
    runs = Dict{Tuple{Int,Float64},Tuple{FitEval,Vector{Float64}}}()
    f(x) = first(_bf_kept(c, runs, p, (q = Vector{Float64}(p); q[j] = x[1]; q), m; seed))
    return _fd_jacobian(f, [p[j]], ev, [h[j]]; central, hmin = [hmin[j]], scale = c.sd, noise,
                        halvings = STEP_HALVINGS, growth = STEP_GROWTH,
                        noise_tol = c.ds.spec.noise_tol, prior = [_bf_weight(c, p)[j]])
end

"Chains of the noise stencils not held."
function _dv_noise!(c, jh)
    s = get(c, :pre, nothing)
    s isa _DVStore || return nothing
    _dv_settle!(s)
    cols = jh.cols
    # each column whose stencil the serial code reads, run there by that code
    js = [j for j in axes(cols, 1) if cols.status[j] in (:ok, :noisy) &&
              any(!=(0), view(jh.J, :, j))]
    _dv_ahead!(c, [cw -> _bf_noise_at(cw, _dv_only(jh, j)) for j in js])
end

"jh with column j alone."
function _dv_only(jh, j)
    cols = copy(jh.cols)
    cols.status = [k == j ? x : :aside for (k, x) in enumerate(cols.status)]
    sd = get(jh, :seed, nothing)
    sd === nothing || (sd = filter(x -> first(x[1]) == j, sd))
    return merge(jh, (; cols, runs = filter(x -> first(x[1]) == j, jh.runs), seed = sd,
                      pts = nothing))
end

"Chains of the points held neither in the store nor in `held`."
function _dv_points!(c, qs, m; held = nothing)
    s = get(c, :pre, nothing)
    s isa _DVStore || return nothing
    _dv_settle!(s)
    out = Vector{Float64}[]
    for q in qs
        _dv_has(s, c, q, m) || held !== nothing && haskey(held, q) || push!(out, q)
    end
    qs = unique(out)
    _dv_ahead!(c, [cw -> _bf_eval(cw, q, m) for q in qs])
end

"Unless held, point q with more()'s points, one a worker, side by side: the solver's likely next."
function _dv_next!(c, q, more, m)
    s = get(c, :pre, nothing)
    s isa _DVStore && _dv_live(s) && length(s.pool) != 1 || return nothing
    _dv_settle!(s)
    _dv_has(s, c, q, m) && return nothing
    # two here on copies
    n, qs = isempty(s.pool) ? 2 : length(s.pool), [q]
    for x in more()
        length(qs) < n || break
        x in qs || _dv_has(s, c, x, m) || push!(qs, x)
    end
    _dv_points!(c, qs, m)
end

"The runs `_bf_pieces` takes past bounds B: each column's second, a corner's back runs."
function _dv_cross!(c, jh, p, aux, K, B)
    get(c, :pre, nothing) isa _DVStore && aux.ev.flags isa AbstractSet || return nothing
    sets(j) = all(o -> (r = _bf_run(jh, j, o); r !== nothing && r[1].flags isa AbstractSet),
                  (1, -1))
    ln = Dict(j => _bf_line(jh, p, aux, j, B) for j in K if sets(j))
    sd = get(jh, :seed, nothing)
    qs = [l.q2 for (j, l) in ln if l !== nothing && !haskey(jh.runs, (j, l.q2[j])) &&
          (sd === nothing || !haskey(sd, (j, l.q2[j])))]
    # a corner's back runs, known from the lines alone
    if length(B) > 1 && length(ln) == length(K) && all(!isnothing, values(ln))
        home = [b in aux.ev.flags for b in B]
        append!(qs, [first(x) for σ in eachcol(_bf_on(length(B))) for j in K
                     for x in (_bf_back(ln, K, j, σ, home, jh.cols.step),) if x isa Tuple])
    end
    return _dv_points!(c, qs, jh.m; held = get(jh, :pts, nothing))
end

"Whether the run at q under m, in `held` or s, lies in piece σ of B; nothing if none is."
function _dv_in(s, c, q, m, B, σ; held = nothing)
    x = held === nothing ? nothing : get(held, q, nothing)
    x === nothing || return _bf_in(x[1], B, σ)
    v = get(_dv_runs(s, c), _dv_key(c, q), ())
    i = findfirst(x -> _dv_same(x[1], m), v)
    return i === nothing ? nothing : _bf_in(v[i][2][1], B, σ)
end

"The runs of `_bf_surfaces`' pieces pc not in `held`: base points, columns, backward ones."
function _dv_bases!(c, pc, on, m; held = nothing)
    s = get(c, :pre, nothing)
    s isa _DVStore || return nothing
    bs = Tuple{Any,Vector{Float64}}[]
    for σ in eachcol(on)
        _bf_home(pc, σ) && continue
        q = _bf_base(pc, σ)
        # the pieces stop at a base point out of bounds
        _bf_within(pc.G, pc.hv, q) || break
        push!(bs, (σ, q))
    end
    n = length(pc.p)
    _dv_points!(c, [x for (_, q) in bs for x in [[q]; [_bf_col(q, pc.h, j, 1) for j in 1:n]]], m;
                held)
    # backward runs where a forward one leaves its piece
    back = Vector{Float64}[]
    for (σ, q) in bs, j in 1:n
        _dv_in(s, c, q, m, pc.B, σ; held) === true &&
            _dv_in(s, c, _bf_col(q, pc.h, j, 1), m, pc.B, σ; held) === false &&
            push!(back, _bf_col(q, pc.h, j, -1))
    end
    return _dv_points!(c, back, m; held)
end

"The points `_bd_contributions` runs."
function _dv_contrib_points(ds, p)
    z = zeros(length(p))
    qs = [z, p]
    for g in ds.pcols
        qa, qw = copy(z), copy(p)
        qa[g], qw[g] = p[g], zeros(length(g))
        push!(qs, qa, qw)
    end
    return qs
end

"The flat twin started on a worker, or nothing."
function _dv_twin(mm, dy, what)
    s = get(task_local_storage(), _DV_KEY, nothing)
    s isa _DVStore && s.mm === mm && _dv_live(s) || return nothing
    isempty(s.pool) && return () -> _dv_twin_run(s.token, deepcopy(dy), what)
    w = first(s.pool)
    return (; s, w, f = remotecall(_dv_twin_run, w, s.token, dy, what), mm, dy, what)
end

"On a worker: the twin's run, error, refusal, records."
function _dv_twin_run(token, dy, what)
    k = _DVKeep(Any[])
    res, e2, ref = CL.with_logger(k) do
        _polish_muted() do
            try
                res, _, e2 = _gc_run(_DV_HELD[token].mm, dy, what)
                res, e2, nothing
            catch e
                e isa Refusal || rethrow()
                nothing, nothing, e
            end
        end
    end
    return res, e2, ref, k.recs
end

"The twin's run as `_gc_run` returns it."
function _dv_twin_take(f)
    x = f isa Function ? f() : try
        _dv_fetch(f.s, f.w, f.f)
    catch e
        # its worker gone, or lacking a function the run holds: made here
        e isa RemoteException || _dv_lost!(f.s, e) || rethrow()
        return _polish_muted(() -> _gc_run(f.mm, f.dy, f.what))
    end
    res, e2, ref, recs = x
    _dv_tell(recs)
    ref === nothing || throw(ref)
    return res, nothing, e2
end

# check_growth's twin
_gc_twin(mm::MacroModel, dy, what) = _dv_twin(mm, dy, what)
_gc_twin_take(f) = _dv_twin_take(f)

"The sides `_bd_shift` takes."
function _dv_sides(cm, s)
    out = Tuple{Int,Int,Vector{Float64}}[]
    for (k, r) in enumerate(eachrow(cm))
        r.share < WEAK_SHARE || continue
        v = r.loadings ./ s
        v ./= norm(v)
        foreach(sg -> push!(out, (k, sg, s .* v)), (-1, 1))
    end
    return out
end
