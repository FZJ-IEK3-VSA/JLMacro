# Recursive dynamics: one static equilibrium per period, parameters updated from the last.

using DataFrames
import Serialization

"Per-period solver diagnostics, one row of the status frame."
Base.@kwdef mutable struct PeriodStat
    solves::Int = 0
    budget_iters::Int = 0
    budget_resid::Float64 = NaN
    budget_worst::String = ""
    fiscal_iters::Int = 0
    fiscal_resid::Float64 = NaN
    ets_iters::Int = 0
    ets_resid::Float64 = NaN
    ets_worst::String = ""
    steer_steps::Int = 0
    steer_gap::Float64 = NaN
    steer_first_gap::Float64 = NaN
    steer_shift::Vector{Float64} = Float64[]
    steer_noise::Float64 = NaN
    twin_status::String = ""
    nfa_rate::Float64 = NaN
    polish_tol::Float64 = NaN
    polish_kept::Float64 = NaN      # the tolerance of the kept solve's polish alone
    polishes::Int = 0
    polish_miss::String = ""
    # at the first miss: the stalled polish's residual where it was kept, and the first's
    polish_res::Tuple{Float64,Float64} = (NaN, NaN)
end

"Lift the permit start off its zero bound, where PATH cannot move it."
function _lift_ets!(M)
    P = M[:ETSP]
    for x in (P isa MPSGE.ScalarAuxiliary ? (P,) : MPSGE.subvariables(P))
        v = MPSGE.get_variable(x)
        start_value(v) < 1e-6 && set_start_value(v, ETSP_START)
    end
    return
end

"Lift a stamped zero capital-wedge start to its offset, the permit-price hazard."
function _lift_kap!(vars)
    for x in vars
        v = MPSGE.get_variable(x)
        abs(start_value(v)) < 1e-6 && set_start_value(v, KTAX_START)
    end
    return
end

"The rounding floor PATH's residuals reach on values up to `x`: `c` eps of it."
_round_floor(x, c = UNITS_MARGIN) = c * eps() * x

"The power of ten above the scale at which values `x` at scale `s`, grown by `g`, floor at `tol`."
_clearing_scale(s, x, tol, g = 1.0) = 10.0^floor(log10(s * _round_floor(x) * g / tol) + 1)

"Each region's largest table value."
_largest(d) = [maximum(abs, d.x0[sectors_in(d, ri)]; init = 0.0) for ri in eachindex(d.regions)]

"Refuse a table whose largest value leaves the solve's rounding floor at PATH's tolerance."
function _check_units(d)
    m, tol = maximum(_largest(d)), PATH_DEFAULT_TOLERANCE
    _round_floor(m) < tol || refuse("the table's largest value, $(round(m; sigdigits = 3)), \
        leaves a rounding floor of up to $(round(_round_floor(m); sigdigits = 3)) in the \
        solve's residuals, at or above PATH's convergence tolerance $tol; load the table with \
        scale = $(_clearing_scale(d.scale, m, tol, 10.0)), which leaves room for tenfold growth")
    return
end

"The largest table value a run's scale indices reach: value, period, region and index."
function _largest_run(mm, dyn)
    d, m = mm.d, _largest(mm.d)
    top = (maximum(m), 1, d.regions[argmax(m)], 1.0)
    mm.opts.baseline_scale || return top
    for t in 2:dyn.n_periods, (ri, r) in enumerate(d.regions)
        s = Float64(dyn.scale(r, t))
        # an index refused as not positive or finite is refused in its period
        isfinite(s) && s > 0 && m[ri] * s > top[1] && (top = (m[ri] * s, t, r, s))
    end
    return top
end

"Refuse a run whose scale indices lift the rounding floor to PATH's tolerance; warn a polish."
function _check_run_units(mm, dyn, role)
    (x, t, r, s), tol, sd = _largest_run(mm, dyn), PATH_DEFAULT_TOLERANCE, mm.d.scale
    _round_floor(x) < tol || refuse("period $t's scale index $(round(s; sigdigits = 3)) takes \
        $r's largest table value to $(round(x; sigdigits = 3)), which leaves a rounding floor of \
        up to $(round(_round_floor(x); sigdigits = 3)) in the solve's residuals, at or above \
        PATH's convergence tolerance $tol; load the table with scale = \
        $(_clearing_scale(sd, x, tol))")
    role === :main && _polish_floor_note(mm, dyn, x)
    return
end

# runs of one call warn of the polish floor once
const _POLISH_MUTE = :jlmacro_polish_mute

"Call f with the runs inside it silent on the polish floor."
_polish_muted(f) = task_local_storage(f, _POLISH_MUTE, true)

"Warn, unless muted, of a polish_tol under the floor of the run's largest value x."
function _polish_floor_note(mm, dyn, x = first(_largest_run(mm, dyn)))
    p, f, sd = dyn.polish_tol, _round_floor(x), mm.d.scale
    muted = get(task_local_storage(), _POLISH_MUTE, false)
    (!muted && p !== nothing && p < f) || return false
    # a scale is named only where it leaves values of the size the tables are tested at
    sp = _clearing_scale(sd, x, p)
    fix = x * sd / sp >= SCALED_VALUE_MIN ? "polish_tol, or load the table with scale = $sp" :
          "polish_tol to $(round(f; sigdigits = 3)) or above"
    @warn "polish_tol = $p is under the rounding floor of $(round(f; sigdigits = 3)) that the \
        largest value the run reaches, $(round(x; sigdigits = 3)), leaves in the solve's \
        residuals, so its polishes there fail; raise $fix"
    return true
end

# PATH's wrapper parses a new evaluator each solve; the kept solve builds it once per row set
const _NL = JuMP.MOI.Nonlinear
const _NLAD = _NL.ReverseAD
const _PATH_KEEP = isdefined(PATHSolver, :Solution) && isdefined(PATHSolver, :Information) &&
                   fieldnames(PATHSolver.Solution) == (:status, :x, :info) &&
                   isdefined(_NLAD, :NLPEvaluator) && hasfield(_NLAD.NLPEvaluator, :last_x) &&
                   hasfield(JuMP.MOI.Nonlinear.Evaluator, :backend)

"Solve `jm` through the kept evaluator from now on, where PATH's types are those it reads."
function _keep_path!(jm)
    (_PATH_KEEP && jm.optimize_hook === nothing && backend(jm) isa PATHSolver.Optimizer) ||
        return
    set_optimize_hook(jm, _kept_optimize!)
    # held from the start, for copies made before a first solve
    get!(_KeptPath, jm.ext, :_path_ops)
    return
end

_path_x(f::JuMP.MOI.VariableIndex) = f
_path_x(f::Union{JuMP.MOI.ScalarAffineFunction,JuMP.MOI.ScalarQuadraticFunction}) =
    convert(JuMP.MOI.VariableIndex, f)
function _path_x(f::JuMP.MOI.ScalarNonlinearFunction)
    (f.head == :+ && length(f.args) == 1 && f.args[1] isa JuMP.MOI.VariableIndex) ||
        throw(ArgumentError("a complemented function that is not a single variable: $f"))
    return f.args[1]
end

"The complementarity rows of PATH's model `o`, or nothing where they are all linear."
function _path_key(o)
    MOI = JuMP.MOI
    ct = MOI.get(o, MOI.ListOfConstraintTypesPresent())
    ((MOI.VectorNonlinearFunction, MOI.Complements) in ct ||
     (MOI.VectorQuadraticFunction{Float64}, MOI.Complements) in ct) || return nothing
    # a changed row takes a new index, so the indices and the variable count name the set
    return (MOI.get(o, MOI.NumberOfVariables()), collect(keys(o.ext[:user_defined_functions])),
            [(F, S, MOI.get(o, MOI.ListOfConstraintIndices{F,S}())) for (F, S) in ct
             if S == MOI.Complements])
end

"The variables of `o`, the row each is complemented with and the rows' names."
function _path_rows(o, key)
    MOI = JuMP.MOI
    x = MOI.get(o, MOI.ListOfVariableIndices())
    f_map = Vector{MOI.ScalarNonlinearFunction}(undef, length(x))
    names = fill("", length(x))
    for (F, S, cis) in key[3], ci in cis
        f, s = MOI.get(o, MOI.ConstraintFunction(), ci), MOI.get(o, MOI.ConstraintSet(), ci)
        N = div(MOI.dimension(s), 2)
        sc = MOI.Utilities.scalarize(f)
        c_name = MOI.get(o, MOI.ConstraintName(), ci)
        for i in 1:N
            fi, xi = convert(MOI.ScalarNonlinearFunction, sc[i]), _path_x(sc[i+N])
            isassigned(f_map, xi.value) &&
                error("The variable $xi appears in more than one complementarity constraint.")
            f_map[xi.value] = fi
            names[xi.value] = N == 1 ? c_name : "$(c_name)[$i]"
        end
    end
    for i in eachindex(x)
        isassigned(f_map, i) || (f_map[i] = MOI.ScalarNonlinearFunction(:+, Any[0.0]))
    end
    return (; x, f_map, names)
end

"The evaluator, callbacks and row names of `o`, built as PATH's wrapper builds them per solve."
function _path_ops(o, key, rows = _path_rows(o, key))
    MOI = JuMP.MOI
    (; x, f_map, names) = rows
    nlp = MOI.Nonlinear.Model()
    for (attr, value) in o.ext[:user_defined_functions]
        MOI.Nonlinear.register_operator(nlp, attr.name, attr.arity, value...)
    end
    foreach(fi -> MOI.Nonlinear.add_constraint(nlp, fi, MOI.EqualTo(0.0)), f_map)
    ev = MOI.Nonlinear.Evaluator(nlp, MOI.Nonlinear.SparseReverseMode(), x)
    MOI.initialize(ev, [:Jac])
    js = MOI.jacobian_structure(ev)
    fwd = sortperm(js; by = reverse)
    cut = _PATH_SHARE ? _path_cuts(ev.backend) : nothing
    return _path_calls((; key, ev, js, fwd, ip = invperm(fwd), names, f_map, cut))
end

"A struct of type `T` from the tuple of its field values `v`, as deepcopy builds an immutable one."
_path_new(T, v) = ccall(:jl_new_structt, Any, (Any, Any), T, v)::T

"MOI's adjacency of `nodes`: each node's children, in order, as the column of its index."
function _path_adj(nodes, k = Int[])
    N = length(nodes)
    cp = zeros(Int, N + 1)
    cp[1] = 1
    @inbounds for y in nodes
        y.parent > 0 && (cp[y.parent+1] += 1)
    end
    cumsum!(cp, cp)
    rv = Vector{Int}(undef, cp[end] - 1)
    length(k) < N && resize!(k, N)
    copyto!(k, 1, cp, 1, N)
    @inbounds for (i, y) in enumerate(nodes)
        y.parent > 0 || continue
        rv[k[y.parent]] = i
        k[y.parent] += 1
    end
    return _NLAD.SparseArrays.SparseMatrixCSC(N, N, cp, rv, ones(Bool, length(rv)))
end

"Each ifelse whose condition reads no subexpression, by row; the conditions as one expression."
function _path_cuts(b)
    isif(y) = y.type == _NL.NODE_CALL_MULTIVARIATE && y.index == 6
    rows, span, at, vl, vs, kids = Int[], UnitRange{Int}[], Int[], UnitRange{Int}[], Int[],
                                   NTuple{2,Int}[]
    cn, cv = _NL.Node[], Float64[]
    for (r, f) in enumerate(b.constraints)
        n, k0 = f.nodes, length(at)
        for k in eachindex(n)
            @inbounds isif(n[k]) || continue
            a = f.adj.colptr[k]
            c, l, h = f.adj.rowval[a], f.adj.rowval[a+1], f.adj.rowval[a+2]
            # the condition's nodes follow it up to the next child: else the ifelse stays whole
            e = c
            while e < length(n) && n[e+1].parent >= c
                e += 1
            end
            e == l - 1 || continue
            m = view(n, c:e)
            any(y -> y.type in (_NL.NODE_SUBEXPRESSION, _NL.NODE_MOI_VARIABLE), m) && continue
            o, v0 = length(cn), length(vs)
            for (i, y) in enumerate(m)
                y.type == _NL.NODE_VALUE && push!(cv, f.const_values[y.index])
                y.type == _NL.NODE_VARIABLE && push!(vs, y.index)
                push!(cn, _NL.Node(y.type, y.type == _NL.NODE_VALUE ? length(cv) : y.index,
                                   i == 1 ? -1 : y.parent - c + 1 + o))
            end
            push!(at, o + 1)
            push!(vl, v0+1:length(vs))
            push!(kids, (l, h))
        end
        length(at) > k0 && (push!(rows, r); push!(span, k0+1:length(at)))
    end
    isempty(rows) && return nothing
    N = length(cn)
    cond = _path_new(_NLAD._SubexpressionStorage, (cn, _path_adj(cn), cv, zeros(N),
        zeros(N), zeros(N), Float64[], b.constraints[rows[1]].linearity))
    R = Tuple{Vector{_NL.Node},_NLAD.SparseArrays.SparseMatrixCSC{Bool,Int},Vector{Float64}}
    return (; rows, span, at, vl, vs, kids, cond,
            made = Dict{Tuple{Int,Vector{Int8}},Union{Nothing,R}}(), lk = ReentrantLock())
end

"Nodes `n` into `nodes`, each branch rooted at `ds` cut to a value; their count, 0 if not a tree."
function _path_drop!(nodes, at, n, ds)
    d, j, N = 1, 1, 0
    length(at) < length(n) && resize!(at, length(n))
    length(nodes) < length(n) && resize!(nodes, length(n))
    @inbounds while j <= length(n)
        y = n[j]
        p = y.parent
        # a node past a branch whose parent lies within it leaves the row whole
        p > 0 && at[p] == 0 && return 0
        while d <= length(ds) && ds[d] < j
            d += 1
        end
        stub = d <= length(ds) && ds[d] == j
        at[j] = N += 1
        nodes[N] = _NL.Node(stub ? _NL.NODE_VALUE : y.type, stub ? 1 : y.index, p < 0 ? p : at[p])
        s, j = j, j + 1
        # the branch's root stands as a value, the nodes below it fall
        while stub && j <= length(n) && n[j].parent >= s
            at[j] = 0
            j += 1
        end
    end
    return N
end

"Row `i` of `cut`, `f`, with the branches `q` leaves dead cut, as nodes and adjacency; or nothing."
function _path_made(f, cut, i, q, at, buf)
    ds = sort!([cut.kids[e][3-q[m]] for (m, e) in enumerate(cut.span[i]) if q[m] != 0])
    N = _path_drop!(buf, at, f.nodes, ds)
    N == 0 && return nothing
    nodes = buf[1:N]
    return (nodes, _path_adj(nodes, at), isempty(f.const_values) ? [0.0] : f.const_values)
end

"Row `f` with the branches `q` leaves dead each cut to a value, its structure and storage kept."
function _path_cut(f::T, cut, i, q, at, buf) where {T}
    lock(cut.lk)
    made = try
        haskey(cut.made, (i, q)) ? cut.made[(i, q)] :
        (cut.made[(i, q)] = _path_made(f, cut, i, q, at, buf))
    finally
        unlock(cut.lk)
    end
    made === nothing && return f
    nodes, adj, cv = made
    # fields in _PATH_ROWS order; the whole row's storage
    return _path_new(T, (nodes, adj, cv, f.forward_storage, f.partials_storage,
                         f.reverse_storage, f.grad_sparsity, f.hess_I, f.hess_J, f.rinfo,
                         f.seed_matrix, f.linearity, f.dependent_subexpressions))
end

"Per solve, at bounds `lo`, `up`: each cut row with the dead branch of a fixed condition cut."
function _path_live!(s, lo, up)
    (; ev, cut, live) = s
    b = ev.backend
    live.on[] = _PATH_SPLIT[] && _PATH_CUT[] && cut !== nothing
    live.on[] || return
    empty!(live.chk)
    empty!(live.chkx)
    # a condition out of its operators' domain at the bounds leaves every row whole
    live.on[] = try
        _NLAD._forward_eval(live.cond, b, lo)
        true
    catch e
        e isa DomainError || rethrow()
        false
    end
    live.on[] || return
    fs, q = live.cond.forward_storage, live.q
    for (i, r) in enumerate(cut.rows)
        resize!(q, length(cut.span[i]))
        for (m, e) in enumerate(cut.span[i])
            v = view(cut.vs, cut.vl[e])
            q[m] = all(j -> lo[j] == up[j], v) ? (fs[cut.at[e]] == 1 ? 1 : 2) : 0
            q[m] == 0 && continue
            append!(live.chk, v)
            append!(live.chkx, view(lo, v))
        end
        q == live.pick[i] && continue
        f = b.constraints[r]
        live.pick[i] = copy(q)
        live.rows[r] = any(!iszero, q) ? _path_cut(f, cut, i, live.pick[i], live.at, live.buf) : f
    end
    return
end

# PATH's callbacks, at Julia's own -O
module _PathHot

Base.Experimental.@optlevel 3
import ..JuMP
const _NLAD = JuMP.MOI.Nonlinear.ReverseAD

# a value without a Jacobian skips MOI's reverse pass
"MOI's forward pass at `x`, unless `x` is the last point; cut rows where `x` holds their bounds."
function forward!(b, live, x)
    b.last_x == x && return
    on = live.on[] && all(i -> x[live.chk[i]] == live.chkx[i], eachindex(live.chk))
    live.use[] = on ? live.rows : b.constraints
    for c in live.use[]
        _NLAD._forward_eval(c, b, x)
    end
    length(b.last_x) < length(x) && resize!(b.last_x, length(x))
    copyto!(b.last_x, x)
    return
end

function f!(b, live, f, x)
    forward!(b, live, x)
    rows = live.use[]
    for i in eachindex(rows)
        f[i] = rows[i].forward_storage[1]
    end
    return
end

"The rows' Jacobian at `x` into `J`, row by row."
function jac!(b, live, J, x)
    forward!(b, live, x)
    g, sv = b.jac_storage, b.subexpression_reverse_values
    o = 0
    for f in live.use[]
        gs = f.grad_sparsity
        for i in gs
            g[i] = 0.0
        end
        _NLAD._reverse_eval(f)
        _NLAD._extract_reverse_pass_inner(g, f, sv, 1.0)
        for k in eachindex(gs)
            J[o+k] = g[gs[k]]
        end
        o += length(gs)
    end
    return
end

"PATH's callbacks on `ev`."
function callbacks(ev, js, fwd, ip, live, split)
    b = ev.backend
    # PATH hands each solve new structure arrays, filled on its first Jacobian call
    filled = Ref(false)
    # the last Jacobian and its point: PATH asks again at one point
    jx, jd = fill(NaN, length(b.last_x)), zeros(length(js))
    Fc(::Cint, x::Vector{Cdouble}, f::Vector{Cdouble}) =
        (split[] ? f!(b, live, f, x) : JuMP.MOI.eval_constraint(ev, f, x); Cint(0))
    function Jc(::Cint, nnz::Cint, x::Vector{Cdouble}, col::Vector{Cint}, len::Vector{Cint},
                row::Vector{Cint}, data::Vector{Cdouble})
        if !filled[]
            k, lc = 1, 0
            len .= Cint(0)
            for p in fwd
                r, c = js[p]
                c != lc && ((col[c], lc) = (k, c))
                len[c] += 1
                row[k] = r
                k += 1
            end
            filled[] = true
            @assert (nnz == k - 1) || (nnz == k == 1)
        end
        if jx == x && length(data) == length(jd)
            copyto!(data, jd)
            return Cint(0)
        end
        J = view(data, ip)
        split[] ? jac!(b, live, J, x) : JuMP.MOI.eval_constraint_jacobian(ev, J, x)
        copyto!(jx, x)
        length(data) == length(jd) && copyto!(jd, data)
        return Cint(0)
    end
    return filled, jx, Fc, Jc
end

end

"Whether rows `a` and `b` are alike, node by node: alike rows parse to the same evaluator."
function _path_alike(a, b)
    SNF = JuMP.MOI.ScalarNonlinearFunction
    todo = Any[(a, b)]
    while !isempty(todo)
        x, y = pop!(todo)
        x === y && continue
        if x isa SNF
            (y isa SNF && x.head === y.head && length(x.args) == length(y.args)) ||
                return false
            x.args === y.args || append!(todo, zip(x.args, y.args))
        elseif y isa SNF
            return false
        elseif x isa Union{JuMP.MOI.ScalarAffineFunction,JuMP.MOI.ScalarQuadraticFunction}
            (typeof(x) === typeof(y) &&
             all(f -> isequal(getfield(x, f), getfield(y, f)), fieldnames(typeof(x)))) ||
                return false
        else
            (typeof(x) === typeof(y) && isequal(x, y)) || return false
        end
    end
    return true
end

"The callbacks PATH calls on the evaluator of `s`, with their own record of its structure arrays."
function _path_calls(s)
    (; ev, js, fwd, ip, cut) = s
    b = ev.backend
    # the rows a solve sweeps, those its cut conditions fix and the bounds they read
    live = (; on = Ref(false), rows = copy(b.constraints), use = Ref(b.constraints),
            pick = Vector{Int8}[Int8[] for _ in (cut === nothing ? () : cut.rows)], q = Int8[],
            cond = cut === nothing ? nothing : _path_row(cut.cond), chk = Int[], chkx = Float64[],
            at = Int[], buf = _NL.Node[])
    filled, jx, Fc, Jc = _PathHot.callbacks(ev, js, fwd, ip, live, _PATH_SPLIT)
    return (; s..., live, filled, jx, F = Fc, J = Jc, nnz = length(js))
end

# evaluations write a row's work storage, read the rest; other row types: the copy builds its own
const _PATH_WORK = (:forward_storage, :partials_storage, :reverse_storage, :partials_storage_ϵ,
                    :seed_matrix)
const _PATH_ROWS = (_FunctionStorage = (:nodes, :adj, :const_values, :forward_storage,
    :partials_storage, :reverse_storage, :grad_sparsity, :hess_I, :hess_J, :rinfo, :seed_matrix,
    :linearity, :dependent_subexpressions), _SubexpressionStorage = (:nodes, :adj, :const_values,
    :forward_storage, :partials_storage, :reverse_storage, :partials_storage_ϵ, :linearity))
const _PATH_SHARE = _PATH_KEEP && all(isdefined(_NLAD, T) && fieldnames(getfield(_NLAD, T)) == f
                                      for (T, f) in pairs(_PATH_ROWS))
# switches the tests turn: the split passes, else MOI's; the dead-branch cut within them
const _PATH_SPLIT = Ref(_PATH_SHARE &&
    all(f -> isdefined(_NLAD, f),
        (:_forward_eval, :_reverse_eval, :_extract_reverse_pass_inner)) &&
    all(f -> hasfield(_NLAD.NLPEvaluator, f), (:subexpression_reverse_values, :jac_storage)))
const _PATH_CUT = Ref(true)
# the evaluator's own parts an evaluation only reads; its other parts are copied
const _PATH_READ = (:model, :ordered_constraints, :data, :ordered_variables,
                    :subexpression_order, :subexpression_linearity, :hessian_sparsity)

"Row `y` with its own work storage, its other parts shared."
_path_row(y::T) where {T} =
    _path_new(T, Tuple(f in _PATH_WORK ? copy(getfield(y, f)) : getfield(y, f)
                       for f in fieldnames(T)))

"`ops` for a copy of its model: the parsed rows and their structure shared, the work storage own."
function _path_twin(ops)
    ev = ops.ev
    b = ev.backend
    d = IdDict{Any,Any}(v => map!(_path_row, similar(v), v)
                        for v in (b.constraints, b.subexpressions))
    for y in (ev, b), f in _PATH_READ
        hasfield(typeof(y), f) && isdefined(y, f) && (d[getfield(y, f)] = getfield(y, f))
    end
    return _path_calls((; ops.key, ev = Base.deepcopy_internal(ev, d), ops.js, ops.fwd,
                        ops.ip, ops.names, ops.f_map, ops.cut))
end

"Bounds, starting point and names of `o`'s variables, as PATHSolver reads them."
function _path_bounds(o)
    MOI = JuMP.MOI
    x = MOI.get(o, MOI.ListOfVariableIndices())
    lo, up, z = fill(-PATHSolver.INFINITY, length(x)), fill(PATHSolver.INFINITY, length(x)),
                fill(0.0, length(x))
    for (i, xi) in enumerate(x)
        l, u = MOI.Utilities.get_bounds(o, Float64, xi)
        lo[i], up[i] = l, u
        z[i] = something(MOI.get(o, MOI.VariablePrimalStart(), xi),
                         isfinite(l) ? l : isfinite(u) ? u : 0.0)
    end
    return lo, up, z, MOI.get.(o, MOI.VariableName(), x)
end

"A model's kept evaluator; a copy holds its source's, or the holder of a source with none."
mutable struct _KeptPath
    ops::Any
    from::Any
    left::Any
end
_KeptPath() = _KeptPath(nothing, nothing, nothing)
Base.deepcopy_internal(k::_KeptPath, d::IdDict) = get!(d, k) do
    _KeptPath(nothing, something(k.ops, k.from, k), nothing)
end
# a holder crosses processes empty
function Serialization.serialize(s::Serialization.AbstractSerializer, k::_KeptPath)
    Serialization.serialize_cycle(s, k) && return
    Serialization.serialize_type(s, _KeptPath, true)
    foreach(_ -> Serialization.serialize(s, nothing), 1:nfields(k))
    return
end

"The evaluator of `o`'s rows: the source's where the rows match, else built and left with it."
function _kept_build(o, key, kept, from)
    held = from isa _KeptPath
    # a solved model's copy holds its rows; rows built apart are compared
    src = held ? something(from.ops, from.left, Some(nothing)) : something(from, kept.left,
                                                                          Some(nothing))
    kept.left = nothing
    alike = _PATH_SHARE && src !== nothing && isempty(key[2]) && isequal(src.key, key)
    alike && src === from && return _path_twin(src)
    rows = _path_rows(o, key)
    alike && rows.names == src.names && all(splat(_path_alike), zip(rows.f_map, src.f_map)) &&
        return _path_twin(src)
    ops = _path_ops(o, key, rows)
    held && from.ops === nothing && from.left === nothing && (from.left = ops)
    return ops
end

"JuMP's solve hook: PATH on the kept evaluator; the wrapper's own solve for linear rows."
function _kept_optimize!(jm; kw...)
    o = backend(jm)
    key = isempty(kw) ? _path_key(o) : nothing
    key === nothing && return optimize!(jm; ignore_optimize_hook = true, kw...)
    kept = get!(_KeptPath, jm.ext, :_path_ops)::_KeptPath
    ops, from = kept.ops, kept.from
    kept.from = nothing
    if ops === nothing || !isequal(ops.key, key)
        ops = kept.ops = _kept_build(o, key, kept, from)
    end
    # each solve starts as from a new evaluator: no point cached, the structure unfilled
    fill!(ops.ev.backend.last_x, NaN)
    fill!(ops.jx, NaN)
    ops.filled[] = false
    o.ext[:solution] = nothing
    lo, up, z, names = _path_bounds(o)
    _path_live!(ops, lo, up)
    status, x, info = PATHSolver.solve_mcp(ops.F, ops.J, lo, up, z; nnz = ops.nnz,
        silent = o.ext[:silent], jacobian_structure_constant = true,
        jacobian_data_contiguous = true, variable_names = names, constraint_names = ops.names,
        [k => v for (k, v) in o.ext[:kwargs]]...)
    x === nothing && (x = fill(NaN, length(z)))
    info === nothing && (info = PATHSolver.Information())
    o.ext[:solution] = PATHSolver.Solution(status, x, info)
    jm.is_model_dirty = false
    return
end

"Solve, counting the call; the period loop's sole solve entry."
function _solve!(M, ps::PeriodStat; nms = "yes")
    _keep_path!(jump_model(M))
    solve!(M; cumulative_iteration_limit = SOLVE_ITERATION_LIMIT, nms)
    ps.solves += 1
    st = termination_status(jump_model(M))
    return isnan(ps.polish_tol) || !_solved(st) ? st : _polish!(M, ps, nms)
end

"PATH's residual at the end of `jm`'s last solve; NaN where none is recorded."
function _path_residual(jm)
    o = backend(jm)
    s = o isa PATHSolver.Optimizer ? get(o.ext, :solution, nothing) : nothing
    return s === nothing ? NaN : Float64(s.info.residual)
end

"Solve again at `ps.polish_tol`; where it fails, keep the lower residual of it and the first."
function _polish!(M, ps, nms)
    jm = jump_model(M)
    xs = all_variables(jm)
    x, x0 = value.(xs), start_value.(xs)
    set_start_value.(xs, x)
    set_attribute(jm, "convergence_tolerance", ps.polish_tol)
    solve!(M; cumulative_iteration_limit = SOLVE_ITERATION_LIMIT, nms)
    set_attribute(jm, "convergence_tolerance", PATH_DEFAULT_TOLERANCE)
    ps.polishes += 1
    sp = termination_status(jm)
    if !_solved(sp)
        miss, xp, rp = string(sp), value.(xs), _path_residual(jm)
        # from its own solution PATH stops at once, at the default tolerance and its residual
        function from(z)
            set_start_value.(xs, z)
            solve!(M; cumulative_iteration_limit = SOLVE_ITERATION_LIMIT, nms)
            ps.polishes += 1
            return termination_status(jm)
        end
        sp = from(x)
        r1 = _path_residual(jm)
        low = _solved(sp) && rp < r1
        low && !_solved(from(xp)) && (sp = from(x); low = false)
        isempty(ps.polish_miss) && ((ps.polish_miss, ps.polish_res) = (miss, low ? (rp, r1) :
                                                                       (NaN, NaN)))
    end
    # the starts as they were, so later solves start as an unpolished run's do
    set_start_value.(xs, x0)
    return sp
end

"Polish the solve a period keeps, where polish_scope = :kept leaves the others unpolished."
function _polish_kept!(M, ps, st)
    (isnan(ps.polish_kept) || !_solved(st)) && return st
    ps.polish_tol = ps.polish_kept
    sp = _polish!(M, ps, "yes")
    ps.polish_tol = NaN
    return sp
end

"Warn, once between the runs sharing a report, where a polish failed and a first solve was kept."
function _polish_note(dc, pp, ptw)
    (; ps, t) = pp
    isempty(ps.polish_miss) && ((ps.polish_miss, ps.polish_res) = (ptw.ps.polish_miss,
                                                                     ptw.ps.polish_res))
    (isempty(ps.polish_miss) || dc.polwarn[]) && return
    dc.polwarn[] = true
    tol = isnan(ps.polish_kept) ? ps.polish_tol : ps.polish_kept
    rp, r1 = round.(ps.polish_res; sigdigits = 3)
    isnan(rp) && (@warn "period $t: a solve polished at polish_tol = $tol ends \
        $(ps.polish_miss), so its first solution is kept, here and wherever the run's polish \
        does not lower the residual; raise polish_tol"; return)
    @warn "period $t: a solve polished at polish_tol = $tol ends $(ps.polish_miss) at a \
        residual of $rp, under its first solution's $r1, so the polished point is kept; raise \
        polish_tol"
    return
end

# a rate of one leaves no disposable income; a period capped below it records its kink
const INCOME_TAX_CAP = 0.99

"Observed (`tyd`) or set income-tax rate plus an endogenous wedge, capped below one."
function _income_tax_rate(d, dyn, ri, ty0 = 0.0, extra = 0.0; tyd = nothing, kinks = nothing)
    ty = dyn.income_tax_rate === nothing ? ty0 :
         dyn.income_tax_rate !== :data ? _perreg(dyn.income_tax_rate, ri) :
         !isnan(tyd[ri]) ? tyd[ri] :
         (@warn "income_tax_rate = :data: no observed rate for $(d.regions[ri]); \
             using zero" maxlog = 1; 0.0)
    extra == 0.0 && return ty
    _kink!(kinks, _side(ty + extra, -Inf, INCOME_TAX_CAP), "cap", "income_tax", d.regions[ri])
    return min(ty + extra, INCOME_TAX_CAP)
end

"Net-of-tax factor on the bargained wage, from the consumption rule's resolver."
function _set_wedge!(mm, dyn, ri, ty0, extra; tyd = nothing, kinks = nothing)
    mm.opts.labour.wedge === :income_tax || return
    r = mm.d.regions[ri]
    _behavioural(mm, r) || return
    ty = _income_tax_rate(mm.d, dyn, ri, ty0, extra; tyd, kinks)
    set_value!(mm.m[:TAXW][r], (1 - ty) / (1 - ty0))
    return
end

"Rule income in base-price units, employment and the wage bill, in wage-bill units."
function rule_income(mm, r, dyn; kinc = nothing, l0r = nothing, payf = nothing, own = nothing,
                     ctax = 0.0, kapf = nothing, bsc = 1.0, kinks = nothing)
    d = mm.d
    ri = findfirst(==(r), d.regions)
    emp, wagebill = _wage_emp(mm, r)
    # take-home share of the labour bill; profit received at each source's own share
    pf = payf === nothing ? 1 - payroll_rates(d, mm.opts)[ri] : payf[ri]
    W = own === nothing ? ownership_matrix(d, mm.opts) : own
    kf = kapf === nothing ? 1 .- capital_tax_rates(d, mm.opts) : kapf
    kv = kinc === nothing ? _kinc.(Ref(mm), d.regions, kf) : kinc
    profits = sum(W[ri, x] * d.pish_r[x] * kv[x] for x in eachindex(d.regions)) - ctax
    pc = consumer_price(mm, r)
    b = _perreg(dyn.benefits, ri)
    l0 = l0r === nothing ? sum(d.l0[sectors_in(d, ri)]) : l0r[ri]
    y = b * pf * l0 * bsc + ((1 - b) * pf * wagebill + profits) / pc
    _kink!(kinks, _side(y, 1e-9), "floor", "rule_income", r)
    return max(y, 1e-9), emp, wagebill
end

"Muellbauer consumption target with `spend` and `interest` added after the clip, and without."
function muellbauer(d, dyn, r, t, C_prev, Y_prev, W = 0.0; extra_ty = 0.0, extra_spill = 0.0,
                    ty0 = 0.0, tyd = nothing, spend = 0.0, interest = 0.0, sc = 1.0, scp = 1.0,
                    lag = 1.0, kinks = nothing)
    ri = findfirst(==(r), d.regions)
    c0 = sum(d.cons0[:, ri])
    bct = c0 * sc
    closure = household_closure(dyn, r)
    closure == :frozen && return _spend(bct, spend, 0.0, bct * CONS_FLOOR, r, t)
    c0 > 0 || refuse("the household rule smooths the benchmark consumption of $r, which is $c0; \
        give it a positive one, or set its closure to :frozen")
    s = d.sav_rate_r[ri]
    nu = d.nu_r[ri]
    ty = _income_tax_rate(d, dyn, ri, ty0, extra_ty; tyd, kinks)
    floor!(x, lo, q) = _kink!(kinks, _side(x, lo), "floor", q, r)
    # the benchmark rate is in the accounts; only the deviation moves the rule
    tyf = (1 - ty) / (1 - ty0)
    # lagged levels carried in by `lag`
    sig = closure == :scarred ? (Y_prev + d.wedge_r[ri] * scp) * lag :
          d.bhi_r[ri] * sc * dyn.xi(r, t)
    floor!(sig, 1e-9, "signal")
    signal = max(sig, 1e-9) + dyn.income_spillover(r, t) + extra_spill +
             _perreg(dyn.wealth_mpc, ri) * W
    kc, ke = signal * tyf, d.bhi_r[ri] * sc * dyn.xi(r, t) * tyf
    floor!(min(kc, (1 - s) * (1 - nu) * max(kc, 1e-9)), 1e-9, "capacity")
    floor!(min(ke, (1 - s) * (1 - nu) * max(ke, 1e-9)), 1e-9, "expected_capacity")
    kap_cur = max((1 - s) * (1 - nu) * max(kc, 1e-9), 1e-9)
    kap_exp = max((1 - s) * (1 - nu) * max(ke, 1e-9), 1e-9)
    closure == :scarred && floor!(C_prev * lag / bct, CONS_FLOOR, "habit")
    floor!(kap_cur / bct, max(CONS_FLOOR_LABOUR, 1e-9), "current_signal")
    floor!(kap_exp / bct, max(CONS_FLOOR, 1e-9), "expected_signal")
    logprev = closure == :scarred ? log(max(C_prev * lag / bct, CONS_FLOOR)) : 0.0
    logcur = log(max(kap_cur / bct, CONS_FLOOR_LABOUR, 1e-9))
    logexp = log(max(kap_exp / bct, CONS_FLOOR, 1e-9))
    rho1 = _perreg(dyn.rho1, ri); rho0 = 1 - rho1
    w = _perreg(dyn.consumption_expect_weight, ri)
    C = bct * exp(rho1 * logprev + rho0 * (1 - w) * logcur + rho0 * w * logexp)
    lo = min(bct * CONS_FLOOR, kap_cur)
    _kink!(kinks, _side(bct * CONS_FLOOR, -Inf, kap_cur), "cap", "consumption_floor", r)
    # interest passes at the rate capacity takes the signal
    yi = (1 - s) * (1 - nu) * tyf * interest
    clip(x, hi = Inf) = _kink!(kinks, _side(x, lo, hi), "clip", "consumption", r)
    dyn.consumption_clip === :capacity &&
        (clip(C, kap_cur); return _spend(clamp(C, lo, kap_cur), spend, yi, lo, r, t))
    dyn.consumption_clip === :floor_only &&
        (clip(C); return _spend(max(C, lo), spend, yi, lo, r, t))
    # a constrained share consumes its resources, the rest smooths
    lam = _perreg(dyn.constrained_share, ri)
    clip(lam * kap_cur + (1 - lam) * C)
    return _spend(max(lam * kap_cur + (1 - lam) * C, lo), spend, yi, lo, r, t)
end

"A stop the run makes on purpose."
struct RunStop <: Exception
    msg::String
end
Base.showerror(io::IO, e::RunStop) = print(io, e.msg)
stop_run(msg) = throw(RunStop(msg))

"Target `C` plus foreign-stock spending `sp` and interest `yi`, kept above `lo`."
function _spend(C, sp, yi, lo, r, t)
    x = C + sp + yi
    x >= lo && return x, C
    neg = [w for (w, v) in (("the spending out of the foreign stock", sp),
                            ("the interest on the stocks", yi)) if v < 0]
    fix = [f for (f, v) in (("lower nfa_feedback_speed", sp),
                            ("lower the interest or opening stocks", yi))
           if v < 0]
    stop_run("period $t: $(join(neg, " and ")) take$(length(neg) == 1 ? "s" : "") $r's \
        consumption target below the rule's floor; $(join(fix, "; "))")
end


"Net migration rates from relative real wages and unemployment, zero-sum over weights `lw`."
function _mig_rates(ew, eu, dyn, lw, wrl, url, u0)
    if dyn.mig_signal === :harris_todaro
        # expected real income: the unemployment channel has a theory-fixed weight
        h = wrl .* (1 .- url) ./ (1 .- u0)
        m = ew .* log.(h ./ (sum(lw .* h) / sum(lw)))
    else
        wref = sum(lw .* wrl) / sum(lw)
        urref = sum(lw .* url) / sum(lw)
        m = ew .* log.(wrl ./ wref) .- eu .* log.(url ./ urref)
    end
    m .-= sum(lw .* m) / sum(lw)
    return m
end

"Nominal funded budget of a scaled rule, in the period's prices."
_invbase(dyn, pub, gross, dstk, sc) =
    dyn.investment_scale_base === :net || (dyn.investment_scale_base === :auto && !pub) ?
        (gross - dstk) * sc : gross * sc - dstk
_govbase(dyn, gross, dstk, sc) =
    dyn.gov_scale_base === :net ? (gross - dstk) * sc : gross * sc - dstk
# GSC pins gross activity, so a netted target reaches it through the destock share
_govtarget(dyn, gross, dstk, sc) =
    dyn.gov_scale_base === :net && dstk != 0 ? sc + (1 - sc) * dstk / gross : sc

"Nominal funded budget from a real target, the release netted at `:index` or `:market`."
_fund(dyn, p, tmd, dstk, rel) =
    dyn.destock_pricing === :market ? p * (tmd + dstk) - rel : p * tmd
_govfund(dyn, p, gross, dstk, sc, rel) =
    _fund(dyn, p, _govbase(dyn, gross, dstk, sc), dstk, rel)
_invfund(dyn, p, pub, gross, dstk, sc, rel) =
    _fund(dyn, p, _invbase(dyn, pub, gross, dstk, sc), dstk, rel)
_nbfund(dyn, p, n, dn, rel) = _fund(dyn, p, n - dn, dn, rel)
# a net destocker's inventory budget is a negative remittance; no sign guard on NBUD

"Real quantity the investment guards test, by pricing convention."
_ibcheckq(dyn, tmd, dstk) = dyn.destock_pricing === :market ? tmd + dstk : tmd
# scaling a netted base needs it positive, which the gross rule never asks of the data
"Guard the funded investment base; only the `:returns` allocation refuses a zero one."
function _check_ibud(ib, t, who, inv_ret = false)
    inv_ret && ib <= 0 && stop_run("period $t: the :returns allocation drives $who's investment \
        budget non-positive; lower inv_return_elast, or raise the savings pool")
    ib < 0 && stop_run("period $t: $who's investment budget is negative ($ib); raise the savings \
        pool, cap the scale with investment_scale_growth_cap, or use investment_scale_base = :net")
    return nothing
end

function _check_netbase(opt, Rg, gross, dstk, netted)
    netted || return
    for ri in eachindex(gross)
        dstk[ri] > 0 || continue          # nothing released: the bases coincide
        gross[ri] > dstk[ri] || refuse("$opt = :net scales the base net of the destocked \
            supply, and $(Rg[ri]) releases $(dstk[ri]) against purchases of $(gross[ri]), \
            so there is no positive base to scale; use :gross")
    end
end

# ETS misses warned, once per report token
const _ETS_WARNED = WeakKeyDict{Base.RefValue{Bool},Base.RefValue{Bool}}()
const _POLISH_WARNED = WeakKeyDict{Base.RefValue{Bool},Base.RefValue{Bool}}()

"Set up a `role` run of `dyn` on mm; runs sharing `report` warn once."
function _start_run(mm::MacroModel, dyn::DynOptions; measured = nothing, capital_path = nothing,
                    debt_path = nothing, assets = true, role = :main, report = Ref(false),
                    truncate = true, nfa_ref = nothing, bounds = false, limits = bounds)
    tol = dyn.polish_tol
    tol === nothing || 0 < tol < PATH_DEFAULT_TOLERANCE || refuse("polish_tol = $tol; give a \
        tolerance in (0, $PATH_DEFAULT_TOLERANCE), under PATH's default convergence tolerance")
    dyn.polish_scope in OPTION_VALUES.polish_scope || refuse("unknown polish_scope \
        $(repr(dyn.polish_scope)); give :every, which polishes each solve, or :kept, which \
        polishes the solve a period keeps")
    tol === nothing && dyn.polish_scope === :kept && refuse("polish_scope = :kept chooses the \
        solves a polish_tol polishes, and polish_tol is nothing; give polish_tol, or leave \
        polish_scope = :every")
    _check_run_units(mm, dyn, role)
    # a run holding no path steers against a twin held on its record
    track = capital_path === nothing && debt_path === nothing && _steer_measured(mm.opts, dyn)
    track && measured !== nothing && measured.steer === nothing && refuse("the run steers its \
        debt, and the measurement given carries no steer return; give one from \
        measurements(mm, dyn), or set debt_steer_offset = :none")
    tmm = track ? _row_copies(mm, mm, 1)[1] : nothing
    track && (capital_path = Any[]; debt_path = Vector{Float64}[])
    _touch!(mm)
    dc = _Carrier((; mm, dyn, cfg = resolved(mm.d, mm.opts), d = mm.d, M = mm.m, capital_path,
                    debt_path, assets = Ref(assets), etsp = Ref(0.0), etsslope = Ref(NaN),
                    etswarn = get!(() -> Ref(false), _ETS_WARNED, report), role, report,
                    polwarn = get!(() -> Ref(false), _POLISH_WARNED, report),
                    truncate, nfa_ref, onbound = bounds ? _bound_frame() : nothing,
                    kinks = limits ? _Kinks() : nothing,
                    nfa_reread = bounds && _nfa_rereads(mm.opts, dyn, mm.d)))
    _extend!(dc, _dyn_options(dc))
    _extend!(dc, _dyn_regions(dc))
    _extend!(dc, _dyn_labour(dc))
    _extend!(dc, _dyn_public(dc))
    _extend!(dc, _dyn_allocation(dc))
    _extend!(dc, _dyn_households(dc))
    _extend!(dc, _dyn_scale(dc))
    _extend!(dc, _dyn_finance(dc))
    _extend!(dc, _dyn_receipts(dc))
    _extend!(dc, _dyn_carbon(dc))
    _extend!(dc, _dyn_segments(dc))
    _extend!(dc, _dyn_duties(dc))
    _extend!(dc, _dyn_indexation(dc))
    _extend!(dc, _dyn_capital(dc))
    _extend!(dc, _dyn_closure(dc))
    _extend!(dc, _dyn_anchor(dc))
    _extend!(dc, _dyn_fiscal_residual(dc))
    _extend!(dc, _dyn_lags(dc))
    _extend!(dc, _dyn_product(dc))
    _extend!(dc, _dyn_frames(dc))
    _extend!(dc, _dyn_resource(dc))
    m = _measure!(dc, measured)
    _extend!(dc, (; steer_twin = Ref{Any}(track && m.steer !== nothing ? _twin(dc, tmm) : nothing),
                  replay = _replay_of(dc, m)))
    return dc
end

"Solve and record period `t`, its steer stepped against the twin from period 2."
function _period!(dc, t)
    tw = dc.steer_twin[]
    # a replayed run takes each period's rate from its record
    rp = dc.replay
    if rp !== nothing && rp.nfa !== nothing
        dc.nfamu .= view(rp.nfa, :, t)
        rt = get(rp, :nfa_root, nothing)
        dc.nfa_root[] = rt === nothing ? NaN : rt[t]
        tw === nothing || (tw.nfamu .= dc.nfamu)
    end
    pol = something(dc.dyn.polish_tol, NaN)
    kept = dc.dyn.polish_scope === :kept
    stat() = PeriodStat(polish_tol = kept ? NaN : pol, polish_kept = kept ? pol : NaN)
    ptw = _Carrier((; t, ps = stat(), cpath = NamedTuple[], tpath = NamedTuple[]))
    stw = tw === nothing || t == 1 ? nothing : _twin!(dc, tw, ptw, t)
    pp = _Carrier((; t, ps = stat(), cpath = NamedTuple[], tpath = NamedTuple[]))
    pp.ps.nfa_rate = maximum(dc.nfamu; init = 0.0)
    stw === nothing || _solved(stw) || return _twin_failed!(dc, pp, stw)
    st = _period_solve!(dc, pp)
    # a replayed steer takes its steps from the record
    replayed = rp !== nothing && rp.steer !== nothing
    stw === nothing || st ∉ (LOCALLY_SOLVED, OPTIMAL) ||
        (replayed ? _steer_replayed!(dc, pp, tw) : (st = _steer_steps!(dc, pp, st, tw)))
    st = _polish_kept!(dc.M, pp.ps, st)
    stw === nothing || (pp.ps.twin_status = string(stw))
    _polish_note(dc, pp, ptw)
    ok = _period_record!(dc, pp, st)
    if ok && tw !== nothing
        # the twin is held on the run's period record
        if t == 1
            stw = _twin!(dc, tw, ptw, t)
            _solved(stw) || return _twin_failed!(dc, pp, stw)
            dc.stat[end, :twin_status] = string(stw)
        end
        _twin!(dc, tw, ptw, t, stw)
    end
    ok && dc.nfa_update[] && _nfa_reread!(dc, t)
    return ok
end

"Solve or record the twin's period; its refusal is the run's, and its error passes."
function _twin!(dc, tw, ptw, t, st = nothing)
    try
        st === nothing || return _period_record!(tw, ptw, st)
        return _polish_kept!(tw.M, ptw.ps, _period_solve!(tw, ptw))
    catch e
        e isa Refusal || rethrow()
        refuse("period $t: the steer's unsteered twin, against which its gap is read, stops \
            with: $(sprint(showerror, e)); set debt_steer_offset = :none")
    end
end

"Truncate the run where the twin does not solve, its status on the period's row."
function _twin_failed!(dc, pp, stw)
    (; t, ps) = pp
    if t == 1
        dc.stat[end, :twin_status] = string(stw)
    else
        # the run's period is unsolved, so the row carries the twin's status
        ps.twin_status = string(stw)
        dc.pushstat!(t, stw, ps)
    end
    _drift_stop(dc)
    @warn "period $t: the steer's unsteered twin, against which its gap is read, does not \
        solve ($stw); trajectory truncated at period $(max(t - 1, 1))"
    return false
end

"The period's drivers, update and solves."
function _period_solve!(dc, pp)
    (; etsp) = dc
    (; t) = pp
    b = t == 1 ? _neutral(dc) : nothing
    _set_scale!(dc, t)
    _nfa_ref!(dc, t)
    _drive_policy!(dc, pp)
    t == 1 && _extend!(pp, (; shocked = _shocked_first!(dc, pp, b)))
    t > 1 && _period_update!(dc, t)
    st = _solve_period!(dc, pp)
    st = _seed_duty!(dc, pp, st)
    st, etsp[] = _clear_ets!(dc, pp, st, etsp[])
    return _ets_reclear!(dc, pp, _closure_steps!(dc, pp, st))
end

"Parameters before period one's drivers, with the build's duties at zero."
function _neutral(dc)
    (; mm, pars, M) = dc
    o, od = mm.opts, MPSGE.object_dict(M)
    duty = [(haskey(od, :TARIFF) ? [M[:TARIFF][k] for k in keys(o.tariff)] : []);
            (haskey(od, :MDUTY) ? [M[:MDUTY][s] for s in keys(o.import_duty)] : [])]
    return [any(q -> q === p, duty) ? 0.0 : value(p) for p in pars]
end

"Whether period one departs from `b`; if so, `b` is tested first."
function _shocked_first!(dc, pp, b)
    (; pars, M) = dc
    v = value.(pars)
    isequal(v, b) && return false
    set_value!.(pars, b)
    _replicates(dc, _solve!(M, pp.ps))
    set_value!.(pars, v)
    return true
end

"Stop where the benchmark does not replicate."
function _replicates(dc, st)
    (; M, d, S) = dc
    _solved(st) || stop_run("benchmark does not replicate: $st")
    repl = sum(value(M[:Y][S[i]]) * d.x0[i] for i in eachindex(S)) / sum(d.x0)
    isapprox(repl, 1.0; atol = REPLICATION_ATOL) ||
        stop_run("benchmark does not replicate: aggregate output $repl")
    return nothing
end

"Warn where a period with no cap in force reaches the slack the build sets in the cap's place."
function _slack_caps(dc, t; val = value)
    (; M, dyn, seg) = dc
    off(x) = val(x) > BOUND_ATOL
    hit = ["output of $s" for s in dc.capset if !isfinite(dyn.caps(s, t)) && off(M[:RATION][s])]
    if dc.etsaux && seg.K == 0
        (dyn.ets_cap === nothing || t == 1) && off(M[:ETSP]) && push!(hit, "emissions")
    elseif dc.etsaux && (dyn.ets_segment_cap === nothing || t == 1)
        append!(hit, ["emissions of segment $n" for n in seg.names if off(M[:ETSP][n])])
    end
    isempty(hit) || @warn "period $t: the $(join(hit, ", ")) reach the slack that stands, ten \
        times the benchmark's, where no cap is in force, so a price of that limit clears them; \
        give the period a cap"
    return hit
end

"The stocks within ZERO_NEAR of zero a period started from, and the remedy; or ''."
function _stock_note(dc)
    # without accumulation kref states the stock
    low = [("of $r", dc.K[r]) for r in dc.Rg if dc.K[r] <= ZERO_NEAR]
    # a sector's stock is named where it parts from its region's
    reg(j) = dc.K[dc.Rg[dc.mm.d.region_of[j]]]
    dc.dyn.capital_accum && dc.splitk &&
        append!(low, [("of $(dc.S[j])", dc.KJ[j]) for j in eachindex(dc.KJ)
                      if dc.mm.d.kd0[j] > 0 && dc.KJ[j] <= ZERO_NEAR && dc.KJ[j] != reg(j)])
    isempty(low) && return ""
    fix = dc.dyn.capital_accum ? "raise investment or lower the depreciation rate" : "raise kref"
    return "; it starts from a capital stock all but exhausted, " *
           join(["$w at $x of its benchmark" for (w, x) in low], ", ") *
           ", too little for the sectors to operate at a scale the solve resolves; $fix"
end

"Activities and prices at zero whose rows do not evaluate."
_undefined_rows(M) =
    [X for X in [MPSGE.production_sectors(M); MPSGE.commodities(M)]
     if (v = MPSGE.get_variable(X); !is_fixed(v) && value(v) <= BOUND_ATOL &&
         !isfinite(value(MPSGE.constraint(X))))]

# drivers that close a sector: name, neutral value, whether a rise closes
const _CLOSING_DRIVERS = ((:phil, 1.0, false), (:phik, 1.0, false), (:phim, 1.0, false),
                          (:carbon_price, 0.0, true))

"The drivers that close sectors `shut` in period t, as a remedy, or nothing."
function _closing_fix(dc, t, shut)
    secs = [s for S in shut for s in dc.S if JuMP.name(MPSGE.get_variable(S)) == "Y[$s]"]
    fixes = String[]
    for (f, neutral, up) in _CLOSING_DRIVERS
        g, worse = getfield(dc.dyn, f), up ? (>) : (<)
        at = String[]
        for s in secs
            now = g(s, t)
            ref, when = t > 1 && worse(now, g(s, t - 1)) ? (g(s, t - 1), "in period $(t - 1)") :
                        (neutral, "at the benchmark")
            worse(now, ref) && push!(at, "of $s, $(round(now; sigdigits = 4)) against \
                $(round(ref; sigdigits = 4)) $when")
        end
        isempty(at) ||
            push!(fixes, "$(up ? "lower" : "raise") $f in period $t $(join(at, " and "))")
    end
    return isempty(fixes) ? nothing : join(fixes, "; ")
end

"A positive cap of period t that leaves goods only its sector buys priced at zero; or ''."
function _cap_note(dc, t)
    M = dc.M
    for s in dc.capset
        c = dc.dyn.caps(s, t)
        (isfinite(c) && c > 0) || continue
        free = [C for C in _sole_inputs(M, M[:Y][s]) if value(C) <= BOUND_ATOL]
        isempty(free) && continue
        one = length(free) == 1
        return "; the output cap of $s, $c of its benchmark, leaves \
            $(join(JuMP.name.(MPSGE.get_variable.(free)), ", ")), which only it buys, in such \
            excess that $(one ? "its price falls" : "their prices fall") to zero, " *
               "where the solve does not resolve the sector's cost; set the cap to zero, which \
            shuts the sector, or raise it"
    end
    return ""
end

"Why rows `bad` at zero do not evaluate in period t, and the remedy."
function _rows_cause(dc, t, bad)
    low = _stock_note(dc)
    isempty(low) || return low
    cap = _cap_note(dc, t)
    isempty(cap) || return cap
    M = dc.M
    # demand is a level times a power of the price: zero times infinity
    goods = [C for C in bad if C isa MPSGE.ScalarCommodity]
    shut = [S for S in MPSGE.production_sectors(M)
            if value(MPSGE.get_variable(S)) <= BOUND_ATOL && value(MPSGE.constraint(S)) > 0 &&
               any(C -> any(N -> N isa MPSGE.Input, MPSGE.netputs(S, C)), goods)]
    # else income over price, zero over zero
    if isempty(shut)
        poor = [JuMP.name(MPSGE.get_variable(H)) for H in MPSGE.consumers(M)
                if value(MPSGE.get_variable(H)) <= BOUND_ATOL &&
                   any(C -> MPSGE.is_demand(H, C), goods)]
        isempty(poor) && return "; period $t's shock drives them to zero: ease it"
        return "; $(join(poor, ", ")), which buy them, have no income, so their price falls to \
            zero, where a demand out of no income is undefined; ease period $t's shock to that \
            income"
    end
    who = join(JuMP.name.(MPSGE.get_variable.(shut)), ", ")
    one = length(shut) == 1
    act = something(_closing_fix(dc, t, shut), "ease what period $t does to the costs or the \
        output price of $who")
    return "; $who, $(one ? "which buys" : "which buy") them, $(one ? "closes" : "close"): \
        $(one ? "its cost exceeds its price" : "their costs exceed their prices") at any scale \
        even with them free, so their price falls to zero, where a closed activity's demand is \
        undefined; $act, so that $(one ? "it stays" : "they stay") open"
end

"Stop where a solved period leaves rows at zero undefined."
function _check_rows(dc, t)
    bad = _undefined_rows(dc.M)
    isempty(bad) && return
    stop_run("period $t: the solve ends" * _rows_note(dc, t, bad))
end

"Where rows `bad` at zero do not evaluate in period t, and why."
_rows_note(dc, t, bad) =
    " where the rows of $(join(JuMP.name.(MPSGE.get_variable.(bad)), ", ")) do not evaluate, \
    each at zero, so no equilibrium stands there" * _rows_cause(dc, t, bad)

"A failed period's undefined rows at zero, else its low stocks; or ''."
function _failed_note(dc, t)
    bad = _undefined_rows(dc.M)
    isempty(bad) || return _rows_note(dc, t, bad)
    low = _stock_note(dc)
    return isempty(low) ? _cap_note(dc, t) : low
end

"Period t's refusal by `check`, or nothing; `hint` adds the price level's drift."
function _refusal(dc, t, check = _check_period; hint = true)
    try
        hint ? _check_period_hinted(dc, t, check) : check(dc, t)
    catch e
        e isa RunStop || rethrow()
        return e.msg
    end
    return nothing
end

"Refuse period t by `check`: thrown where the run may not truncate, else on its row; whether so."
function _refused!(dc, t, check = _check_period; hint = true)
    if t == 1 || dc.role !== :main || !dc.truncate
        hint ? _check_period_hinted(dc, t, check) : check(dc, t)
        return false
    end
    msg = _refusal(dc, t, check; hint)
    msg === nothing && return false
    # the period stands refused on its row; the run keeps the earlier periods
    dc.stat[end, :status] = REFUSED_STATUS
    _drift_stop(dc)
    @warn "$msg; trajectory truncated at period $(t - 1)"
    return true
end

"Record the solved period and carry its state on; false where it failed."
function _period_record!(dc, pp, st)
    (; dyn, stamp!, snap!, pushstat!) = dc
    (; t, ps) = pp
    lags = st in (LOCALLY_SOLVED, OPTIMAL) ? _lifted_lags(dc, pp) : nothing
    _settle_transfer!(dc, pp)
    _settle_duty!(dc)
    if st ∉ (LOCALLY_SOLVED, OPTIMAL)
        pushstat!(t, st, ps)          # the failed period is a row, so it is legible
        note = _failed_note(dc, t)
        why = isempty(note) ? "$st" : "the solve ends $st$note"
        t == 1 && stop_run(pp.shocked ? "period 1: $why; the drivers move period one off the \
            benchmark, which replicates" : "benchmark does not replicate: $st")
        fails(dc, t) = (_check_spent(dc, t, pp.cpath); _check_taxed(dc, t, pp.tpath);
                        _check_purchases(dc, t))
        _refused!(dc, t, fails) && return false
        # a closed activity fails at any price level
        stated(dc, t) = stop_run("period $t: $why")
        !isempty(note) && _refused!(dc, t, stated; hint = false) && return false
        _drift_stop(dc)
        @warn "period $t: $st; trajectory truncated at period $(t - 1)"
        return false
    end
    _ets_gap!(dc, pp)
    pushstat!(t, st, ps)
    _check_rows(dc, t)
    _refused!(dc, t) && return false
    t == 1 && !pp.shocked && _replicates(dc, st)
    dc.onbound === nothing || _record_bounds!(dc, t)
    _slack_caps(dc, t)
    dyn.warmstart && stamp!()
    dyn.solve_continuation === :parameters && snap!()

    _extend!(pp, _aggregates(dc, pp))
    _roll_receipts!(dc)
    _extend!(pp, _trade_and_debt!(dc, pp))
    _extend!(pp, _product!(dc, pp))
    _extend!(pp, _period_stocks!(dc, pp))
    _extend!(pp, _sector_rows!(dc, pp))
    _extend!(pp, _regional_rows!(dc, pp))
    t == dyn.n_periods - 1 && _drift_report(dc)
    _evolve_ownership!(dc, pp)
    _hold_capital!(dc, pp)
    _hold_debt!(dc, pp)
    _roll_savings!(dc, pp)
    _migrate!(dc, pp)
    _push_agg!(dc, pp)
    _lift_lags!(dc, lags)
    dc.onbound === nothing || _record_kinks!(dc, t)
    return true
end

"The run's frames, aggregates in `agg_units`."
function _frames(dc)
    (; dyn, agg, reg, sect, skill, stat, hcell) = dc
    if dyn.agg_units === :legacy
        agg.gdp ./= agg.gdp[1]
    elseif dyn.agg_units === :index
        for c in propertynames(agg)
            c in (:period, :ev) && continue
            agg[1, c] == 0 || (agg[!, c] ./= agg[1, c])
        end
    end
    fr = (agg = agg, regional = reg, sectoral = sect, skill = skill, status = stat)
    hcell === nothing || (fr = merge(fr, (household = hcell,)))
    dc.fcell === nothing || (fr = merge(fr, (final = dc.fcell,)))
    dc.etsframe === nothing || (fr = merge(fr, (ets = dc.etsframe,)))
    dc.dutyframe === nothing || (fr = merge(fr, (duties = dc.dutyframe,)))
    # the preferences ev is weighed on, for comparisons across runs
    pr = _preference_record(dc.mm, dyn, nrow(agg))
    pr === nothing || foreach(f -> metadata!(getproperty(fr, f), "preferences", pr; style = :note),
                              (:agg, :regional, :skill))
    return dc.onbound === nothing ? fr : merge(fr, (bounds = dc.onbound,))
end

"Solve `dyn.n_periods` equilibria; `bounds` adds the frame of bounds and limits that bind."
run_dynamics(mm::MacroModel, dyn::DynOptions; measured = RUN_DYNAMICS_DEFAULTS.measured,
             bounds::Bool = RUN_DYNAMICS_DEFAULTS.bounds) =
    _run_dynamics(mm, dyn, measured, true; bounds)

"The run of `run_dynamics`; a refused period ends it where `truncate`, else throws."
function _run_dynamics(mm, dyn, measured, truncate; bounds = false)
    dc = _start_run(mm, dyn; measured, truncate, bounds)
    _check_pool_root(dc)
    for t in 1:dyn.n_periods
        ok = try
            _period!(dc, t)
        catch
            # a run stopped by an error still reports its drift read, and its twin's
            _drift_stop(dc)
            rethrow()
        end
        ok || break
    end
    return _frames(dc)
end
