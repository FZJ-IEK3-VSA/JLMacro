# Monte Carlo over the (scenario x draw) product, dealt by draw, one build slot per worker.

using Random, Statistics, Distributed, DataFrames

const _MC_SRC = @__DIR__
# later files each worker loads too; on a worker, those it has loaded
const WORKER_EXTRA_FILES = String[]

"What a Monte Carlo draw varies."
Base.@kwdef struct MCSpec
    "rng -> LabourClosure per draw; a drawn ur0 builds afresh, the default fields inherit."
    labour::Union{Nothing,Function} = nothing
    "Symbol => rng -> level, one value or one per sector; unset where no such nest is built."
    elasticities::Dict{Symbol,Function} =
        Dict{Symbol,Function}()   # sym => rng -> level, one value or one per sector
    "Symbol => rng -> factor scaling the per-sector base; unset where no nest."
    elasticity_multipliers::Dict{Symbol,Function} =
        Dict{Symbol,Function}()  # sym => rng -> factor scaling the per-sector base
    "rng -> DynOptions replacing the scenario's own, n_periods kept; nothing by default."
    dyn::Union{Nothing,Function} = nothing
    "rng -> (ty, tc, tk) factors; each draw a benchmark recalibrated by retax, built afresh."
    tax::Union{Nothing,Function} = nothing
    "How retax reads each draw's tc factor: :scale scales the take, :additive moves the rate."
    tc_form::Symbol = :scale
    "How retax carries profits across draws: :level holds the rule profit, :share its share."
    profit::Symbol = :level
    "In a ty draw, :held holds the capital floor's transfer; :scaled scales it with ty."
    tax_floor::Symbol = :held
    ":estimates draws the origin elasticities in their band, one quantile a draw; :none."
    armington_band::Symbol = :none
    "u -> (esub_imp, esub_x) at the band quantile u of armington_band; nothing."
    armington_legs::Union{Nothing,Function} =
        nothing  # u -> (esub_imp, esub_x) at the band quantile u of armington_band
    "Steer return and foreign rate: :scenario measures once a scenario; :draw every draw."
    measure::Symbol = :scenario
    "rng -> (DynOptions -> DynOptions), drawn last, on each scenario's own options."
    dyn_map::Union{Nothing,Function} = nothing
    "BaselineFit or ScenarioBaseline to run on; draw = :refit fits per draw and scenario."
    baseline::Any = nothing
end

"Quantile `u` of the two-piece uniform on [lo, hi] with median `c`."
_band_q(u, lo, c, hi) = u <= 0.5 ? lo + 2u * (c - lo) : c + (2u - 1) * (hi - c)

"Level draws inside each band of `klems_bands`: one quantile per draw, or one per sector."
function elasticity_bands(bands; correlation = ELASTICITY_BANDS_DEFAULTS.correlation)
    correlation in ELASTICITY_BANDS_VALUES.correlation || refuse("unknown correlation \
        $(repr(correlation)); pick from $(join(repr.(ELASTICITY_BANDS_VALUES.correlation), ", "))")
    return Dict{Symbol,Function}(s => (correlation === :common ?
        (rng -> _band_q.(rand(rng), lo, c, hi)) :
        (rng -> _band_q.(rand(rng, length(c)), lo, c, hi))) for (s, (lo, c, hi)) in bands)
end

"A Monte Carlo scenario."
Base.@kwdef struct MCScenario
    "Scenario name, keying its results."
    name::String
    "Model options; scenarios with equal resolved options share a build."
    opts::ModelOptions = ModelOptions()
    "Dynamic options of the scenario's runs."
    dyn::DynOptions = DynOptions()
    "What each draw samples; MCSpec() samples nothing."
    spec::MCSpec = MCSpec()
    "Draws of the scenario; draw i takes the same random stream in every scenario."
    ndraws::Int = 1
end

MCSpec(x::MCSpec; kw...) = _copy_of(x, kw)
MCScenario(x::MCScenario; kw...) = _copy_of(x, kw)
_own(x::Union{MCSpec,MCScenario}) = typeof(x)(x)

struct Welford
    n::Matrix{Int}
    mean::Matrix{Float64}
    M2::Matrix{Float64}
end
Welford(nsec::Int, T::Int) = Welford(zeros(Int, nsec, T), zeros(nsec, T), zeros(nsec, T))

function _fold!(w::Welford, x::AbstractMatrix)
    for i in eachindex(x)
        v = x[i]
        isnan(v) && continue
        w.n[i] += 1
        d = v - w.mean[i]
        w.mean[i] += d / w.n[i]
        w.M2[i] += d * (v - w.mean[i])
    end
    return w
end

function _merge(a::Welford, b::Welford)
    n = a.n .+ b.n
    delta = b.mean .- a.mean
    mean = copy(a.mean)
    M2 = a.M2 .+ b.M2
    for i in eachindex(n)
        n[i] == 0 && continue
        mean[i] = a.mean[i] + delta[i] * b.n[i] / n[i]
        M2[i] = a.M2[i] + b.M2[i] + delta[i]^2 * a.n[i] * b.n[i] / n[i]
    end
    Welford(n, mean, M2)
end

# deviations already or signed, so they difference where the rest ratio; columns take `_abs`
const AGG_DEVIATIONS = (:ev, :inventories)
# regional counterparts: signed flows, stocks accumulated from zero, and the rates in points
const REG_DEVIATIONS = (:ev, :savings, :inventories, :fiscal_lump_sum, :fiscal_scale,
                        :fiscal_rate, :debt, :nfa, :deficit, :unemployment)
const RATE_VARS = (:unemployment, :fiscal_rate)
const SKILL_DEVIATIONS = (:unemployment,)

struct MCResult
    draws::Dict{Symbol,Matrix{Float64}}   # aggregate => ndraws x T levels, NaN past a truncated run
    regional::Dict{Symbol,Array{Float64,3}}   # regional => ndraws x T x region, padded alike
    regions::Vector{String}       # region axis of `regional`
    skill::Dict{Symbol,Array{Float64,3}} # per-skill => ndraws x T x (region, skill), region-major
    skills::Vector{String}        # skill axis of `skill`
    sectoral::DataFrame           # sector, period, output_mean, output_std, n
    seed::Int                     # with `spec`, what makes two results pairwise comparable
    spec::MCSpec
    n_ok::Int                     # reached the full horizon
    n_truncated::Int              # converged a prefix then stalled (the prefix is kept)
    n_failed::Int                 # refused / a period refused or unsolved / no benchmark
    baseline::Union{Nothing,NamedTuple}   # targets, readouts, fits and dropped draws
    # draw => its run's preference record, where demand shifters move them off the benchmark
    preferences::Union{Nothing,Dict{Int,Any}}
    sectoral_complete::Union{Nothing,DataFrame}   # the same over full draws
end

MCResult(a::Vararg{Any,11}) = MCResult(a..., nothing, nothing, nothing)
MCResult(a::Vararg{Any,12}) = MCResult(a..., nothing, nothing)
MCResult(a::Vararg{Any,13}) = MCResult(a..., nothing)

"One draw's padded panels and the periods reached."
struct _Draw
    vars::Tuple
    agg::Matrix{Float64}
    rvars::Tuple
    reg::Array{Float64,3}
    skvars::Tuple
    skl::Array{Float64,3}
    sect::Matrix{Float64}
    n::Int
    pref::Any
end

"Whether `e` fails the draw alone: a refusal or a run stop; any other error is the code's."
_draw_fails(e) = e isa Refusal || e isa RunStop

"Apply one draw to a copy of `mm` and solve: a `_Draw`, `nothing` where it failed, or its refusal."
function _mc_draw!(mm, dyn::DynOptions, spec::MCSpec, rngseed, d = nothing,
                   opts = nothing; measured = nothing, slot = Ref{Any}(nothing), bl = nothing)
    p = _mc_prep(mm, dyn, spec, rngseed, d, opts; measured, slot, bl)
    return p isa NamedTuple ? _mc_solve(p, spec, dyn.n_periods, bl) : p
end

"A draw up to its run: the drawn model, its options and measurement; or why it ends there."
function _mc_prep(mm, dyn::DynOptions, spec::MCSpec, rngseed, d = nothing,
                  opts = nothing; measured = nothing, slot = Ref{Any}(nothing), bl = nothing)
    T = dyn.n_periods
    # sampled in one place, in the order that makes draw i reproducible across scenarios
    rng = MersenneTwister(rngseed)
    fac = spec.tax === nothing ? nothing : spec.tax(rng)
    lab = spec.labour === nothing ? nothing : deepcopy(spec.labour(rng))
    els = [s => spec.elasticities[s](rng)
           for s in sort(collect(keys(spec.elasticities)); by = String)]
    mul = [s => spec.elasticity_multipliers[s](rng)
           for s in sort(collect(keys(spec.elasticity_multipliers)); by = String)]
    dd = spec.dyn === nothing ? dyn : spec.dyn(rng)
    u = spec.armington_band === :estimates ? rand(rng) : nothing
    mp = spec.dyn_map === nothing ? nothing : spec.dyn_map(rng)
    dd isa DynOptions || refuse("spec.dyn must return DynOptions, not $(typeof(dd))")
    dd.n_periods == dyn.n_periods ||
        refuse("spec.dyn must keep n_periods = $(dyn.n_periods)")
    # a baseline refitted per draw maps its options after the build
    held = bl === nothing || bl.draw === :held
    held && mp !== nothing && (dd = _mc_map(mp, dd, T))
    held && mp !== nothing && (dd = _mc_held(bl, mm, dd))
    _check_options(mm.opts, dd, mm.d)
    if held && spec.measure === :scenario && measured === nothing
        # a drawn DynOptions is measured on the undrawn model under its own settings
        measured = try
            _measurements(mm, dd)
        catch e
            # a refusal fails the draw alone, a failed solve is a failed draw, the rest the code's
            _draw_fails(e) || rethrow()
            return e isa Refusal ? sprint(showerror, e) : nothing
        end
    end

    s = (; fac, lab, els, mul, u)
    mm = _mc_drawn(mm, spec, s, d, opts, slot)
    mm isa MacroModel || return mm
    fixed = false
    if !held
        x = _mc_refit(bl, mm, mp, rngseed, s)
        x === nothing && return nothing
        dd, fixed = x.dyn, x.fixed
        fixed && (measured = x.measured)
    end
    return (; mm, dd, measured, fixed, s)
end

"The run of a prepared draw `p`: a `_Draw`, `nothing` where it failed, or its refusal."
function _mc_solve(p, spec::MCSpec, T, bl)
    (; mm, dd, measured, fixed) = p
    if spec.measure === :draw && !fixed
        # measured on the drawn model before its run, so a refusal is told from a failed solve
        measured = try
            _measurements(mm, dd)
        catch e
            _draw_fails(e) || rethrow()
            return e isa Refusal ? sprint(showerror, e) : nothing
        end
    end

    # a guard the draw violates discards it, a refusal refuses it; any other error is the code's
    res = try
        _run_dynamics(mm, dd, measured, false)
    catch e
        _draw_fails(e) || rethrow()
        return e isa Refusal ? sprint(showerror, e) : nothing
    end
    vars = Tuple(c for c in propertynames(res.agg) if c !== :period)
    v = fill(NaN, T, length(vars))
    n = nrow(res.agg)
    n < T || _mc_read!(bl, res, mm, dd)
    for (k, s) in enumerate(vars)
        v[1:n, k] .= res.agg[!, s]
    end
    rvars = Tuple(c for c in propertynames(res.regional) if c !== :period && c !== :region)
    ridx = Dict(r => i for (i, r) in enumerate(mm.d.regions))
    rv = fill(NaN, T, length(rvars), length(mm.d.regions))
    for row in eachrow(res.regional), (k, s) in enumerate(rvars)
        rv[row.period, k, ridx[row.region]] = row[s]
    end
    skvars = isempty(res.skill) ? () :
             Tuple(c for c in propertynames(res.skill) if c ∉ (:period, :region, :skill))
    K = length(mm.d.skills)
    kidx = Dict(k => j for (j, k) in enumerate(mm.d.skills))
    skl = fill(NaN, T, length(skvars), K * length(mm.d.regions))
    for row in eachrow(res.skill), (k, s) in enumerate(skvars)
        skl[row.period, k, (ridx[row.region] - 1) * K + kidx[row.skill]] = row[s]
    end
    sect = fill(NaN, length(mm.d.sectors), T)
    sidx = Dict(s => i for (i, s) in enumerate(mm.d.sectors))
    for row in eachrow(res.sectoral)
        sect[sidx[row.sector], row.period] = row.output
    end
    return _Draw(vars, v, rvars, rv, skvars, skl, sect, n, _preferences(res.agg))
end

"A copy's first solve: each consumer started at its income, as MPSGE's row build starts it."
struct _FirstSolve
    M::Any
    prev::Any
end
function (h::_FirstSolve)(jm; kw...)
    jm.optimize_hook = h.prev
    # a reset build's incomes read from its starts
    o = backend(jm)
    o isa PATHSolver.Optimizer && (o.ext[:solution] = nothing)
    for c in MPSGE.demand_consumers(h.M)
        set_start_value(c, MPSGE.consumer_income(c))
    end
    h.prev === nothing && return optimize!(jm; ignore_optimize_hook = true, kw...)
    return h.prev(jm; kw...)
end

"An unsolved build made ready for copying: its rows, nest programs and evaluator built once."
function _ready!(mm)
    M = mm.m
    jm = jump_model(M)
    haskey(JuMP.object_dictionary(jm), :z_p) && return mm
    # the build's own starts kept: each copy sets its consumers' at its first solve
    cs = MPSGE.demand_consumers(M)
    x0 = [start_value(MPSGE.get_variable(c)) for c in cs]
    MPSGE.build_constraints!(M)
    foreach((c, x) -> set_start_value(MPSGE.get_variable(c), x), cs, x0)
    get!(() -> _nest_progs(M), jm.ext, :_nest_programs)
    kept = get(jm.ext, :_path_ops, nothing)
    if jm.optimize_hook === _kept_optimize! && kept isa _KeptPath && kept.ops === nothing
        o = backend(jm)
        key = _path_key(o)
        key === nothing || (kept.ops = _kept_build(o, key, kept, nothing))
    end
    jm.optimize_hook = _FirstSolve(M, jm.optimize_hook)
    return mm
end

"Draw `x` set on a copy of `mm`: the drawn model, `nothing` where its build fails, or its refusal."
function _mc_drawn(mm, spec, x, d, opts, slot)
    lab = x.lab === nothing ? nothing : deepcopy(x.lab)
    fac, els, mul, u = x.fac, x.els, x.mul, x.u
    if lab !== nothing
        # a drawn ur0 builds afresh; deflator, labour_axis, wedge, floor_lag, default ur0 inherit
        lab.ur0 == UR0_DEFAULT && (lab.ur0 = mm.opts.labour.ur0)
        lab.deflator == :cpi && (lab.deflator = mm.opts.labour.deflator)
        lab.labour_axis === :auto && (lab.labour_axis = mm.opts.labour.labour_axis)
        lab.wedge === :none && (lab.wedge = mm.opts.labour.wedge)
        lab.floor_lag === :realised && (lab.floor_lag = mm.opts.labour.floor_lag)
        # a draw outside the closure's ranges is refused alone
        try
            check_labour(lab)
            wage_clears(mm.d, mm.opts, lab.beta)
        catch e
            e isa Refusal || rethrow()
            return sprint(showerror, e)
        end
    end
    rebase = lab !== nothing && lab.ur0 != mm.opts.labour.ur0
    # a draw clearing other cells at beta = Inf builds afresh on its wage-curve fields
    clr = lab === nothing ? nothing : wage_clears(mm.d, mm.opts, lab.beta)
    remask = clr !== nothing && clr != wage_clears(mm.d, mm.opts)
    if fac === nothing && !rebase && !remask
        # no draw solves the worker's build, so none reaches another through its starts
        mm = deepcopy(_ready!(mm))
    else
        key = (fac === nothing ? nothing : (fac, spec.tc_form, spec.profit, spec.tax_floor),
               rebase ? lab.ur0 : nothing, remask ? clr : nothing)
        if slot[] === nothing || !isequal(first(slot[]), key)
            b = try
                o = deepcopy(opts)
                rebase && (o.labour.ur0 = lab.ur0)
                if remask
                    o.labour.alpha, o.labour.beta, o.labour.gamma, o.labour.sigma =
                        lab.alpha, lab.beta, lab.gamma, lab.sigma
                end
                m = build_model(fac === nothing ? d :
                                retax(d; ty_factor = get(fac, :ty, 1.0),
                                      tc_factor = get(fac, :tc, 1.0),
                                      tc_form = spec.tc_form, profit = spec.profit,
                                      tk_factor = get(fac, :tk, 1.0),
                                      tax_floor = spec.tax_floor), o)
                set_silent(m.m)
                m
            catch e
                _draw_fails(e) || rethrow()
                e isa Refusal ? sprint(showerror, e) : nothing
            end
            slot[] = (key, b)
        end
        b = last(slot[])
        b isa MacroModel || return b
        mm = deepcopy(_ready!(b))
    end
    lab === nothing || set_labour!(mm, lab)
    # every draw is checked, and set only where the build has its nest
    skip = _inert_symbols(mm.opts, [first.(els); first.(mul)])
    for (s, v) in els
        s in skip && !(v isa Real) && expand_param(v, length(mm.d.sectors))
    end
    for (s, v) in mul
        v isa Real || refuse("$s multiplier needs a number, got $(typeof(v))")
    end
    for (s, v) in els; s in skip || set_elasticity!(mm, s, v); end
    for (s, v) in mul; s in skip || scale_elasticity!(mm, s, v); end
    u === nothing || _arm_band!(mm, u, spec.armington_legs)
    return mm
end

"The drawn map `mp` on options `x`: DynOptions of `T` periods, refused otherwise as `dyn` is."
function _mc_map(mp, x, T)
    mp isa Function || refuse("spec.dyn_map must return a function, not $(typeof(mp))")
    y = mp(x)
    y isa DynOptions || refuse("spec.dyn_map's function must return DynOptions, not $(typeof(y))")
    y.n_periods == T || refuse("spec.dyn_map must keep n_periods = $T")
    return y
end

"Origin elasticities (per product or as one factor on the mean), ESUB_IMP and ESUB_X at quantile u."
function _arm_band!(mm, u, legs = nothing)
    d, o = mm.d, mm.opts
    flat = o.armington_nesting === :flat
    if o.armington_values in (:product, :filled)
        G = base_goods(d)
        f = _band_q(u, ESUB_ARM_LO, ESUB_ARM_DEFAULT, ESUB_ARM_HI) / ESUB_ARM_DEFAULT
        for (gi, g) in enumerate(G), (ri, r) in enumerate(d.regions)
            # a filled cell moves with the pooled pair's band, as under :mean
            if isnan(d.arm_sigma_m[gi, ri])
                set_value!(mm.m[:ESUB_ARM][g, r], o.esub_arm[gi, ri] * f)
                flat || set_value!(mm.m[:ESUB_ARM_DM][g, r], o.esub_arm_dm[gi, ri] * f)
                continue
            end
            s = _band_q(u, d.arm_sigma_m_lo[gi, ri], d.arm_sigma_m[gi, ri],
                        d.arm_sigma_m_hi[gi, ri])
            set_value!(mm.m[:ESUB_ARM][g, r], flat ? s / 2 : s)
            set_value!(mm.m[:ESUB_ARM_DM][g, r], s / 2)
        end
    else
        f = _band_q(u, ESUB_ARM_LO, ESUB_ARM_DEFAULT, ESUB_ARM_HI) / ESUB_ARM_DEFAULT
        scale_elasticity!(mm, :ESUB_ARM, f)
        flat || scale_elasticity!(mm, :ESUB_ARM_DM, f)
    end
    if legs !== nothing
        l = legs(u)
        set_elasticity!(mm, :ESUB_IMP, l.esub_imp .* mi_sectors(d, o))
        set_elasticity!(mm, :ESUB_X, l.esub_x)
    end
    return mm
end

mutable struct _ScenAcc
    vars::Tuple                   # aggregate names, taken from the first solved draw
    rvars::Tuple                  # regional names, likewise
    skvars::Tuple                 # per-skill names, likewise
    draws::Dict{Int,Matrix{Float64}}
    rdraws::Dict{Int,Array{Float64,3}}
    skdraws::Dict{Int,Array{Float64,3}}
    welford::Welford
    wfull::Welford
    nok::Int
    ntrunc::Int
    nref::Int                     # draws refused
    ref::Tuple{Int,String}        # the lowest such draw and its refusal, (0, "") before one
    # on a baseline: sector panels and periods reached, folded at assembly; readouts and fits
    sects::Dict{Int,Matrix{Float64}}
    ns::Dict{Int,Int}
    notes::Dict{Int,Any}
    prefs::Dict{Int,Any}          # preference records off the benchmark's, by draw
end
_ScenAcc(nsec::Int, T::Int) =
    _ScenAcc((), (), (), Dict{Int,Matrix{Float64}}(), Dict{Int,Array{Float64,3}}(),
             Dict{Int,Array{Float64,3}}(), Welford(nsec, T), Welford(nsec, T), 0, 0, 0, (0, ""),
             Dict{Int,Matrix{Float64}}(), Dict{Int,Int}(), Dict{Int,Any}(), Dict{Int,Any}())

function _merge_acc(a::_ScenAcc, b::_ScenAcc)
    merge!(a.draws, b.draws)
    merge!(a.rdraws, b.rdraws)
    merge!(a.skdraws, b.skdraws)
    return _ScenAcc(isempty(a.vars) ? b.vars : a.vars,
                    isempty(a.rvars) ? b.rvars : a.rvars,
                    isempty(a.skvars) ? b.skvars : a.skvars, a.draws, a.rdraws, a.skdraws,
                    _merge(a.welford, b.welford), _merge(a.wfull, b.wfull), a.nok + b.nok,
                    a.ntrunc + b.ntrunc,
                    a.nref + b.nref, (a.ref[1] == 0 || 0 < b.ref[1] < a.ref[1]) ? b.ref : a.ref,
                    merge!(a.sects, b.sects), merge!(a.ns, b.ns), merge!(a.notes, b.notes),
                    merge!(a.prefs, b.prefs))
end

"Fold the assigned (scenario id, draw) units of one build into per-scenario accumulators."
_mc_chunk(units, d::MacroData, opts::ModelOptions, scendict, seed::Int, meas,
          bls = Dict{Int,Any}(); spread = nothing) =
    _mc_chunk(units, d, [opts], Dict(k => 1 for k in keys(scendict)), scendict, seed, meas, bls;
              spread)

"Fold the units into per-scenario accumulators, scenario k on build `reps[gids[k]]`."
function _mc_chunk(units, d::MacroData, reps::Vector{ModelOptions}, gids, scendict, seed::Int,
                   meas, bls = Dict{Int,Any}(); spread = nothing)
    nsec = length(d.sectors)
    acc = Dict{Int,_ScenAcc}()
    # a group's build and its slot, made at its first unit
    mms = Dict{Int,Any}()
    # each baseline set's fit of the current draw, and the fit's own build where it differs
    cache, builds = Dict{Int,Any}(), Dict{Int,Any}()
    rows = Any[]
    for (k, (sid, i)) in enumerate(units)
        sc, g = scendict[sid], gids[sid]
        mm, slot = get!(mms, g) do
            m = build_model(d, deepcopy(reps[g]))
            set_silent(m.m)
            (m, Ref{Any}(nothing))
        end
        bl = get(bls, sid, nothing)
        bl === nothing ||
            (bl = merge(bl, (; note = Ref{Any}((fit = nothing, fail = "", y = nothing)), cache,
                             builds, d, sc.spec, g, sc.name)))
        if spread === nothing
            _mc_fold!(acc, nsec, sc, sid, i, bl,
                      _mc_draw!(mm, sc.dyn, sc.spec, hash((seed, i)), d, reps[g];
                                measured = get(meas, sid, nothing), slot, bl))
            continue
        end
        p = _mc_prep(mm, sc.dyn, sc.spec, hash((seed, i)), d, reps[g];
                     measured = get(meas, sid, nothing), slot, bl)
        push!(rows, (; sid, i, sc, bl, p = p isa NamedTuple ? _mc_job(sid, i, g, p, bl) : p))
        # a draw's runs go out together, once its last unit is prepared
        (k == length(units) || units[k + 1][2] != i) && _mc_spread!(acc, nsec, rows, spread)
    end
    return acc
end

"A prepared unit as a worker runs it: the draw, its options and measurement, no model."
_mc_job(sid, i, g, p, bl) = (; sid, i, g, p.s, p.dd, p.measured, p.fixed,
                             note = bl === nothing ? nothing : bl.note[])

"Run the jobs among `rows` by `spread`, then fold every row in its order; `rows` emptied."
function _mc_spread!(acc, nsec, rows, spread)
    jobs = [r.p for r in rows if r.p isa NamedTuple]
    outs, k = isempty(jobs) ? [] : spread(jobs), 0
    for r in rows
        dr = r.p
        if dr isa NamedTuple
            o = outs[k += 1]
            dr = o.dr
            r.bl === nothing || (r.bl.note[] = o.note)
        end
        _mc_fold!(acc, nsec, r.sc, r.sid, r.i, r.bl, dr)
    end
    return empty!(rows)
end

"Fold unit (sid, i)'s draw `dr`, a `_Draw`, `nothing` or a refusal, into its accumulator."
function _mc_fold!(acc, nsec, sc, sid, i, bl, dr)
    a = get!(() -> _ScenAcc(nsec, sc.dyn.n_periods), acc, sid)
    bl === nothing || (a.notes[i] = bl.note[])
    if dr isa String
        a.nref += 1
        (a.ref[1] == 0 || i < a.ref[1]) && (a.ref = (i, dr))
        return acc
    end
    if dr !== nothing
        isempty(a.vars) && (a.vars = dr.vars)
        isempty(a.rvars) && (a.rvars = dr.rvars)
        isempty(a.skvars) && (a.skvars = dr.skvars)
        a.draws[i] = dr.agg
        a.rdraws[i] = dr.reg
        a.skdraws[i] = dr.skl
        dr.pref === nothing || (a.prefs[i] = dr.pref)
        if bl === nothing
            _fold!(a.welford, dr.sect)
            dr.n == sc.dyn.n_periods && _fold!(a.wfull, dr.sect)
        else
            a.sects[i], a.ns[i] = dr.sect, dr.n
        end
    end
    n = dr === nothing ? 0 : dr.n
    n == sc.dyn.n_periods ? (a.nok += 1) : n > 0 && (a.ntrunc += 1)
    return acc
end

# each process's unsolved builds of the groups whose draws it runs, and their fits, by run
const _MC_SPREAD = Dict{Any,Any}()
const _MC_SPREAD_RUN = Ref(0)

"This process's build of group `g` for run `token`, and its slot."
_mc_kept(token, g, d, reps) = get!(_MC_SPREAD, (token, g)) do
    m = build_model(d, deepcopy(reps[g]))
    set_silent(m.m)
    (m, Ref{Any}(nothing))
end

"Job `job` run here: its draw set on this process's build of its group, then solved."
function _mc_spread_run(job, token, d, reps, scendict, bls)
    sc = scendict[job.sid]
    mm, slot = _mc_kept(token, job.g, d, reps)
    m = _mc_drawn(mm, sc.spec, job.s, d, reps[job.g], slot)
    bl = get(bls, job.sid, nothing)
    bl === nothing || (bl = merge(bl, (; note = Ref{Any}(job.note))))
    dr = m isa MacroModel ?
         _mc_solve((; mm = m, job.dd, job.measured, job.fixed), sc.spec, sc.dyn.n_periods, bl) : m
    return (; dr, note = bl === nothing ? nothing : bl.note[])
end

"The spread of run `token`: its jobs mapped by `mapper(f, jobs)`, in their order."
function _mc_spreader(token, d, s, bls, mapper)
    run1 = job -> _mc_spread_run(job, token, d, s.reps, s.scendict, bls)
    return jobs -> mapper(run1, jobs)
end

"Unit `(g, pairs)` of group `g` (0: refitted draws) run here: each pair's draw and note."
function _mc_unit(u, token, d, reps, gids, scendict, seed, meas, bls)
    g, pairs = u
    cache, builds = get!(() -> (Dict{Int,Any}(), Dict{Int,Any}()), _MC_SPREAD,
                         (token, (:fits, g)))
    return map(pairs) do (sid, i)
        sc, h = scendict[sid], gids[sid]
        mm, slot = _mc_kept(token, h, d, reps)
        bl = get(bls, sid, nothing)
        bl === nothing ||
            (bl = merge(bl, (; note = Ref{Any}((fit = nothing, fail = "", y = nothing)), cache,
                             builds, d, sc.spec, g = g == 0 ? h : 1, sc.name)))
        dr = _mc_draw!(mm, sc.dyn, sc.spec, hash((seed, i)), d, reps[h];
                       measured = get(meas, sid, nothing), slot, bl)
        (; sid, i, dr, note = bl === nothing ? nothing : bl.note[])
    end
end

"The units' `rows` folded in a serial run's order, so the split moves no result."
function _mc_fold_rows(d, s, rows)
    acc = Dict{Int,_ScenAcc}()
    for r in Iterators.flatten(rows)
        bl = get(s.bls, r.sid, nothing)
        _mc_fold!(acc, length(d.sectors), s.scendict[r.sid], r.sid, r.i,
                  bl === nothing ? nothing : (; note = Ref{Any}(r.note)), r.dr)
    end
    return acc
end

"Drop run `token`'s builds from this process."
_mc_spread_drop!(token) = (filter!(kv -> first(first(kv)) != token, _MC_SPREAD); nothing)

"`f(args...)` with a worker's error or exit dropped, so tidying up keeps the run's own outcome."
function _quietly(f, args...)
    try
        f(args...)
    catch e
        e isa RemoteException || e isa ProcessExitedException || e isa Base.IOError ||
            e isa EOFError || rethrow()
    end
    return nothing
end

"`pmap` over `pool`, a unit whose worker exits taken again by a worker left."
_pool_map(f, pool, xs) = pmap(f, pool, xs; retry_delays = zeros(length(pool)),
                              retry_check = (_, e) -> e isa ProcessExitedException)

"What a run on mm starts from: starts, fixed values, parameters."
function _group_state(mm)
    jm = jump_model(mm.m)
    xs = all_variables(jm)
    x0 = Dict{Any,Any}(x => start_value(x) for x in xs)
    # a first solve starts each consumer at its income
    if _runs_fresh(mm)
        o = backend(jm)
        s = o isa PATHSolver.Optimizer ? o.ext[:solution] : nothing
        s === nothing || (o.ext[:solution] = nothing)
        for c in MPSGE.demand_consumers(mm.m)
            x0[MPSGE.get_variable(c)] = Float64(MPSGE.consumer_income(c))
        end
        s === nothing || (o.ext[:solution] = s)
    end
    return ([x0[x] for x in xs], [is_fixed(x) ? fix_value(x) : NaN for x in xs],
            [p.value for p in parameters(mm.m)])
end

"On a worker: `sc` run in order on this process's build, each reset after it."
function _group_runs(token, d, opts, sc)
    CL = Base.CoreLogging
    mm, _ = CL.with_logger(() -> _mc_kept(token, 1, d, (opts,)), CL.NullLogger())
    s0, runs = _group_state(mm), Any[]
    for (_, dyn) in sc
        k = _KeptLogs(Any[])
        res, err = CL.with_logger(k) do
            try
                (run_dynamics(mm, dyn), nothing)
            catch e
                (nothing, e)
            end
        end
        push!(runs, (res, err, k.recs))
        err === nothing || break
        reset_model!(mm)
    end
    return (; runs, s0, s1 = _group_state(mm))
end

# Contiguous chunks of a draw-major list, so a draw spans and builds on at most two workers.
function _partition_units(sids, nd, k)
    units = [(s, i) for i in 1:maximum(nd; init = 0) for (s, n) in zip(sids, nd) if i <= n]
    b = round.(Int, range(0, length(units), length = min(k, length(units)) + 1))
    return [units[b[j]+1:b[j+1]] for j in 1:length(b)-1 if b[j+1] > b[j]]
end

# Draw-major units cut between draws, so a draw's fit is made once, on one worker.
function _partition_draws(sids, nd, k)
    n = maximum(nd; init = 0)
    b = round.(Int, range(0, n, length = min(k, n) + 1))
    return [[(s, i) for i in b[j]+1:b[j+1] for (s, m) in zip(sids, nd) if i <= m]
            for j in 1:length(b)-1 if b[j+1] > b[j]]
end

"Load the model, licence and later files on each worker at once."
function _load_workers(license)
    ts = [@async _load_worker(p, license) for p in workers()]
    Base.waitall(ts; throw = false)
    for t in ts
        istaskfailed(t) && throw(t.result)
    end
end

function _load_worker(p, license)
    if !remotecall_fetch(isdefined, p, Main, :_mc_chunk)
        remotecall_wait(Main.include, p, joinpath(_MC_SRC, "bootstrap.jl"))
        license === nothing || remotecall_wait(PATHSolver.c_api_License_SetString, p, license)
    end
    for f in WORKER_EXTRA_FILES
        remotecall_fetch(Core.eval, p, Main, :($f in WORKER_EXTRA_FILES)) && continue
        remotecall_wait(Main.include, p, f)
        remotecall_wait(Core.eval, p, Main, :(push!(WORKER_EXTRA_FILES, $f)))
    end
end

"Append `prefix`'s mean and `probs` quantiles across draws to `df`."
function _addbands!(df, mat::AbstractMatrix{Float64}, probs, prefix::String)
    cols = [Symbol(prefix, "_mean");
            [Symbol(prefix, "_q", Int(round(100p))) for p in probs]]
    for c in cols
        df[!, c] = fill(NaN, size(mat, 2))
    end
    for t in axes(mat, 2)
        col = filter(!isnan, @view mat[:, t])
        isempty(col) && continue
        df[t, cols[1]] = mean(col)
        for (j, p) in enumerate(probs)
            df[t, cols[j + 1]] = quantile(col, p)
        end
    end
    return df
end

"Per-draw relative change, on that draw's own benchmark period or on the same draw of `base`."
_pct(mat::AbstractMatrix{Float64}) =
    [(isnan(mat[i, t]) || isnan(mat[i, 1]) || mat[i, 1] == 0) ? NaN :
     mat[i, t] / mat[i, 1] - 1 for i in axes(mat, 1), t in axes(mat, 2)]

_pct(mat::AbstractMatrix{Float64}, base::AbstractMatrix{Float64}) =
    [(isnan(mat[i, t]) || isnan(base[i, t]) || base[i, t] == 0) ? NaN :
     mat[i, t] / base[i, t] - 1 for i in axes(mat, 1), t in axes(mat, 2)]

_pct(mat::AbstractMatrix{Float64}, base::AbstractVector) =
    [(isnan(mat[i, t]) || t > length(base) || base[t] == 0) ? NaN :
     mat[i, t] / base[t] - 1 for i in axes(mat, 1), t in axes(mat, 2)]

"The same as a difference, for a variable that is already a deviation."
_dif(mat::AbstractMatrix{Float64}) =
    [mat[i, t] - mat[i, 1] for i in axes(mat, 1), t in axes(mat, 2)]

_dif(mat::AbstractMatrix{Float64}, base::AbstractMatrix{Float64}) =
    [mat[i, t] - base[i, t] for i in axes(mat, 1), t in axes(mat, 2)]

_dif(mat::AbstractMatrix{Float64}, base::AbstractVector) =
    [t > length(base) ? NaN : mat[i, t] - base[t]
     for i in axes(mat, 1), t in axes(mat, 2)]

_prefix(s::Symbol, dev::Bool) = !dev ? String(s) : s in RATE_VARS ? "$(s)_pp" : "$(s)_abs"

"Name the variables whose whole band is undefined, which a positive `n` would hide."
function _warn_undefined(df, names)
    any(df.n .> 0) || return df
    dead = [n for n in names if all(isnan, df[!, Symbol(n, "_mean")])]
    isempty(dead) || @warn "band undefined on a zero base: $(join(dead, ", "))"
    return df
end

"True when two option sets build the same model, so scenarios can share a build."
function _same_opts(a::ModelOptions, b::ModelOptions)
    for f in fieldnames(ModelOptions)
        if f === :labour
            la, lb = a.labour, b.labour
            all(getfield(la, g) == getfield(lb, g) for g in fieldnames(LabourClosure)) ||
                return false
        elseif f === :external
            ea, eb = a.external, b.external
            all(getfield(ea, g) == getfield(eb, g) for g in fieldnames(ExternalClosure)) ||
                return false
        elseif f === :ur_floor
            # isequal: a NaN floor equals itself
            isequal(a.ur_floor, b.ur_floor) || return false
        else
            getfield(a, f) == getfield(b, f) || return false
        end
    end
    return true
end

"Assign each scenario a structure-group id, grouping equal resolved `ModelOptions`."
function _group_scenarios(d::MacroData, scenarios)
    reps = ModelOptions[]
    gids = Int[]
    for sc in scenarios
        ro = resolve_options(d, sc.opts)
        g = findfirst(o -> _same_opts(o, ro), reps)
        g === nothing && (push!(reps, ro); g = length(reps))
        push!(gids, g)
    end
    return gids, reps
end

"Assemble one scenario's accumulator into an `MCResult` of level draws."
function _assemble_scenario(sc::MCScenario, d::MacroData, acc::_ScenAcc, seed::Int,
                            base = nothing)
    T = sc.dyn.n_periods; nd = sc.ndraws
    lev = Dict(s => fill(NaN, nd, T) for s in acc.vars)
    for (i, v) in acc.draws, (k, s) in enumerate(acc.vars)
        lev[s][i, :] .= @view v[:, k]
    end
    rlev = Dict(s => fill(NaN, nd, T, length(d.regions)) for s in acc.rvars)
    for (i, v) in acc.rdraws, (k, s) in enumerate(acc.rvars)
        rlev[s][i, :, :] .= @view v[:, k, :]
    end
    sklev = Dict(s => fill(NaN, nd, T, length(d.skills) * length(d.regions)) for s in acc.skvars)
    for (i, v) in acc.skdraws, (k, s) in enumerate(acc.skvars)
        sklev[s][i, :, :] .= @view v[:, k, :]
    end

    return MCResult(lev, rlev, d.regions, sklev, d.skills, _sectoral(d, acc.welford, T), seed,
                    sc.spec, acc.nok, acc.ntrunc, nd - acc.nok - acc.ntrunc, base,
                    isempty(acc.prefs) ? nothing : acc.prefs, _sectoral(d, acc.wfull, T))
end

"The sector frame of the draws in `w`."
function _sectoral(d, w, T)
    sec = String[]; per = Int[]; sm = Float64[]; ss = Float64[]; sn = Int[]
    sdv = wstd(w)
    for j in eachindex(d.sectors), t in 1:T
        w.n[j, t] == 0 && continue
        push!(sec, d.sectors[j]); push!(per, t)
        push!(sm, w.mean[j, t]); push!(ss, sdv[j, t]); push!(sn, w.n[j, t])
    end
    return DataFrame(sector = sec, period = per, output_mean = sm, output_std = ss, n = sn)
end

# a fitted baseline's parts of a run; the calibration files add the methods
"Scenarios on a fitted baseline, checked and set once: the scenarios and their contexts by id."
function _mc_baselines(d, scenarios, gids, reps)
    any(sc -> sc.spec.baseline !== nothing, scenarios) && refuse("MCSpec.baseline runs the \
        draws on a fitted baseline, which the calibration makes; include \
        calibration/bootstrap.jl")
    return scenarios, Dict{Int,Any}()
end
_mc_held(::Nothing, mm, dd) = dd
function _mc_refit end
_mc_read!(::Nothing, res, mm, dd) = nothing
function _mc_parent end
function _mc_drops end
_mc_refold!(acc, sc, ::Nothing, drops, sid) = nothing

"The note where refitted draws are fewer than the `nw` workers under refit_on = :workers."
function _mc_idle_note(scenarios, bls, refit_on, nw)
    n = maximum((scenarios[k].ndraws for (k, b) in bls if b.draw === :refit); init = 0)
    refit_on === :workers && 0 < n < nw || return nothing
    return "run_scenarios: $n refitted draws on $nw workers under refit_on = :workers fit each \
        draw serially on one worker and leave $(nw - n) idle; " * "refit_on = :parent fits the \
        draws one by one, each fit's runs on every worker"
end

"Run every `(scenario, draw)` unit and return a `name => MCResult` dictionary."
function run_scenarios(d::MacroData, scenarios::Vector{MCScenario};
                       nworkers::Int = RUN_SCENARIOS_DEFAULTS.nworkers,
                       seed::Int = RUN_SCENARIOS_DEFAULTS.seed,
                       license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE),
                       refit_on::Symbol = RUN_SCENARIOS_DEFAULTS.refit_on,
                       scenarios_on::Symbol = RUN_SCENARIOS_DEFAULTS.scenarios_on)
    refit_on in RUN_SCENARIOS_VALUES.refit_on || refuse("refit_on = $(repr(refit_on)); pick \
        :workers, which deals whole draws, or :parent, which fits each draw here with its runs on \
        workers, the faster where draws are few against workers")
    scenarios_on in RUN_SCENARIOS_VALUES.scenarios_on || refuse("scenarios_on = \
        $(repr(scenarios_on)); pick :fit, which runs a refitted draw's scenarios where it is \
        fitted, or :workers, which spreads them over the workers")
    spread = scenarios_on === :workers
    spread && nworkers <= 1 && refuse("scenarios_on = :workers spreads a refitted draw's \
        scenarios over the workers, and nworkers = $nworkers runs them here; set nworkers above \
        1, or scenarios_on = :fit")
    spread && refit_on === :workers && refuse("scenarios_on = :workers spreads the scenarios of \
        a draw fitted here, and refit_on = :workers fits each draw on a worker that runs its \
        scenarios too; set refit_on = :parent")
    isempty(scenarios) && return Dict{String,MCResult}()
    allunique(sc.name for sc in scenarios) || refuse("scenario names must be unique")
    unset = Pair{String,Vector{Symbol}}[]
    for sc in scenarios
        sc.spec.tc_form in OPTION_VALUES.fiscal_tax_form ||
            refuse("unknown tc_form $(repr(sc.spec.tc_form)); pick from \
                $(join(repr.(OPTION_VALUES.fiscal_tax_form), ", "))")
        check_option(sc.spec.profit, :profit)
        check_option(sc.spec.tax_floor, :tax_floor)
        sc.spec.tax_floor === MCSpec().tax_floor || sc.spec.tax !== nothing || refuse("tax_floor \
            sets how a drawn ty factor treats the capital floor's transfer, and this scenario \
            draws no tax; drop it")
        sc.spec.tax_floor === MCSpec().tax_floor || any(<(0), d.tax_floor0) ||
            refuse("tax_floor = :$(sc.spec.tax_floor) scales the capital floor's transfer with \
                the production tax, and this dataset carries none; drop it")
        both = sort!(collect(intersect(keys(sc.spec.elasticities),
                                       keys(sc.spec.elasticity_multipliers))); by = String)
        isempty(both) || refuse("$(join(both, ", ")) drawn as a level and as a multiplier; the \
            multiplier rescales the base and discards the level draw")
        check_option(sc.spec.armington_band, :armington_band)
        arm = intersect((:ESUB_ARM, :ESUB_ARM_DM),
                        union(keys(sc.spec.elasticities), keys(sc.spec.elasticity_multipliers)))
        sc.spec.armington_band === :none || isempty(arm) || refuse("armington_band draws \
            $(join(arm, " and ")), which the spec also draws; drop one")
        sc.spec.armington_legs === nothing || sc.spec.armington_band !== :none ||
            refuse("armington_legs reads the band quantile, and armington_band = :none draws none")
        legs = intersect((:ESUB_IMP, :ESUB_X, :ESUB_XW),
                         union(keys(sc.spec.elasticities), keys(sc.spec.elasticity_multipliers)))
        sc.spec.armington_legs === nothing || isempty(legs) ||
            refuse("armington_legs sets $(join(legs, " and ")), which the spec also draws; \
                drop one")
        ro = resolve_options(d, sc.opts)
        sc.spec.armington_band === :none || ro.armington !== :none || refuse("armington_band draws \
            the origin elasticities, and armington = :none builds no origin nest")
        lev = intersect((:ESUB_ARM, :ESUB_ARM_DM), keys(sc.spec.elasticities))
        ro.armington_values in (:product, :filled) && !isempty(lev) && refuse("a level draw \
            of $(join(lev, " and ")) replaces the per-product values of armington_values = \
            :$(ro.armington_values) with one; draw a multiplier")
        inert = sort!(_inert_symbols(ro, union(keys(sc.spec.elasticities),
                                              keys(sc.spec.elasticity_multipliers))); by = String)
        kl = setdiff(intersect((:SIGMA_KLE, :SIGMA_KLEM, :SIGMA_HM), keys(sc.spec.elasticities)),
                     inert)
        ro.klems_values === :sector && !isempty(kl) && refuse("a level draw of \
            $(join(kl, ", ")) replaces the per-sector values of klems_values = :sector; draw \
            a multiplier")
        _check_options(sc.opts, sc.dyn, d)
        check_option(sc.spec.measure, :measure)
        sc.spec.measure === MCSpec().measure || sc.spec.dyn !== nothing ||
            sc.spec.dyn_map !== nothing || _steer_measured(ro, sc.dyn) ||
            _nfa_measured(ro, sc.dyn) || refuse("measure sets where the steer return and the \
            foreign rate are measured, and this scenario measures neither; drop it")
        isempty(inert) || push!(unset, sc.name => inert)
    end
    for (name, inert) in unset
        @warn "scenario \"$name\" draws $(join(inert, ", ")), whose nests its options do not \
            build; the draws are taken and not set" _id = (:mc_inert, name, Tuple(inert)) maxlog = 1
    end
    p = _mc_grouped(d, scenarios)
    # scenarios on a baseline refitted per draw run draw by draw over their builds together
    joint = [k for k in eachindex(scenarios) if get(p.bls, k, (; draw = :held)).draw === :refit]
    spread && isempty(joint) && refuse("scenarios_on = :workers spreads the scenarios of draws \
        refitted per draw, and no scenario here refits its baseline per draw; drop scenarios_on")
    if nworkers > 1
        license === nothing && refuse("distributed run needs the PATH licence on \
            workers: set ENV[\"PATH_LICENSE_STRING\"] or pass license=")
        nprocs() - 1 < nworkers && addprocs(nworkers - (nprocs() - 1))
        _load_workers(license)
        _mc_serial_fits(scenarios, p.bls, refit_on)
    end

    accs = Dict{Int,_ScenAcc}()
    nw = nworkers <= 1 ? 1 : length(workers())
    (idle = _mc_idle_note(scenarios, p.bls, refit_on, nw)) === nothing || @info idle
    token = (myid(), _MC_SPREAD_RUN[] += 1)
    pool = nworkers > 1 ? CachingPool(workers()) : nothing
    # the units the workers take as they free: one draw of a scenario, or a refitted draw
    dealt = Tuple{Int,Vector{Tuple{Int,Int}}}[]
    local s
    pre = Future[]
    try
        pool === nothing || (pre = _mc_prebuild(token, d, p, joint, nw))
        s = _mc_measure(d, p)
        _mc_settle(pre)
        for g in [0; eachindex(s.reps)]
            sids = g == 0 ? joint :
                   [k for k in eachindex(scenarios) if s.gids[k] == g && !(k in joint)]
            nd = [scenarios[k].ndraws for k in sids]
            # under refit_on = :parent the draws run here, each fit's runs on the workers
            par = g == 0 && refit_on === :parent && nworkers > 1
            units = g == 0 ? _partition_draws(sids, nd, 1) : _partition_units(sids, nd, 1)
            isempty(units) && continue
            if nworkers > 1 && !par
                append!(dealt, (g, u) for u in (g == 0 ? _partition_draws(sids, nd, maximum(nd)) :
                                                [[x] for x in only(units)]))
                continue
            end
            bls = par ? _mc_parent(s.bls, nw) : s.bls
            # a fitted draw's scenarios run on the workers, each rebuilding the draw it is sent
            sp = par && spread ?
                 _mc_spreader(token, d, s, bls, (f, xs) -> _pool_map(f, pool, xs)) : nothing
            _mc_merge!(accs, [g == 0 ? _mc_chunk(only(units), d, s.reps, s.gids, s.scendict, seed,
                                                 s.meas, bls; spread = sp) :
                              _mc_chunk(only(units), d, s.reps[g], s.scendict, seed, s.meas, bls)])
        end
        isempty(dealt) ||
            _mc_merge!(accs, [_mc_fold_rows(d, s,
                _pool_map(u -> _mc_unit(u, token, d, s.reps, s.gids, s.scendict, seed, s.meas,
                                        s.bls), pool, dealt))])
    finally
        _mc_settle(pre)
        pool === nothing ||
            foreach(p -> _quietly(remotecall_wait, _mc_spread_drop!, p, token), workers())
    end
    return _mc_results(d, s, accs, seed)
end

"Note per-draw fits asking evaluation = :distributed, run serially."
function _mc_serial_fits(scenarios, bls, refit_on)
    dv = sort!([scenarios[k].name for (k, b) in bls
                if b.draw === :refit && b.lean.evaluation === :distributed])
    isempty(dv) || refit_on === :parent || @info "run_scenarios: the per-draw fits of \
        $(join(dv, ", ")) run serially, each on its draw's worker; evaluation = \
        :distributed serves a fit run alone"
    return dv
end

"Group, set every baseline and measure each undrawn scenario: what the chunks read."
_mc_setup(d, scenarios) = _mc_measure(d, _mc_grouped(d, scenarios))

"The scenarios grouped and their baselines set."
function _mc_grouped(d, scenarios)
    gids, reps = _group_scenarios(d, scenarios)
    scenarios, bls = _mc_baselines(d, scenarios, gids, reps)
    return (; scendict = Dict(i => sc for (i, sc) in enumerate(scenarios)), gids, reps, bls)
end

"`p` with each undrawn scenario measured on a build no draw has solved."
function _mc_measure(d, p)
    (; scendict, gids, reps, bls) = p
    meas = Dict{Int,Any}()
    for g in eachindex(reps)
        mm = nothing
        for k in sort!(collect(keys(scendict)))
            sc = scendict[k]
            gids[k] == g && sc.spec.measure === :scenario && sc.spec.dyn === nothing &&
                sc.spec.dyn_map === nothing || continue
            bl = get(bls, k, nothing)
            if bl !== nothing && bl.draw === :held && bl.own
                # the fit's own dyn on its build runs as fitted, on the fit's measurement
                meas[k] = something(bl.fit.measured, (nfa = nothing, steer = nothing))
            elseif _steer_measured(reps[g], sc.dyn) || _nfa_measured(reps[g], sc.dyn)
                mm === nothing &&
                    (mm = build_model(d, deepcopy(reps[g])); set_silent(mm.m); _ready!(mm))
                meas[k] = _measurements(mm, sc.dyn)
            else
                meas[k] = (nfa = nothing, steer = nothing)
            end
        end
    end
    return (; scendict, gids, reps, meas, bls)
end

"Each worker's builds of its dealt groups, begun."
function _mc_prebuild(token, d, p, joint, nw)
    ks = [k for k in keys(p.scendict) if !(k in joint)]
    gs = [g for g in unique(p.gids[k] for k in ks)
          if sum(p.scendict[k].ndraws for k in ks if p.gids[k] == g) >= nw]
    return [remotecall(_mc_prebuilt, w, token, g, d, p.reps) for g in sort!(gs) for w in workers()]
end
_mc_prebuilt(token, g, d, reps) = (_mc_kept(token, g, d, reps); nothing)

"Wait for the builds; a failed one fails again in its group's first draw."
_mc_settle(pre) = foreach(f -> try fetch(f) catch end, pre)

"Merge the chunks' accumulators into `accs`, scenario by scenario."
function _mc_merge!(accs, parts)
    for part in parts, (sid, a) in part
        accs[sid] = haskey(accs, sid) ? _merge_acc(accs[sid], a) : a
    end
    return accs
end

"Each scenario's `MCResult` from its merged accumulator, draws a baseline's fits drop removed."
function _mc_results(d, s, accs, seed)
    out = Dict{String,MCResult}()
    drops = isempty(s.bls) ? nothing : _mc_drops(s.scendict, accs, s.bls)
    for (sid, sc) in sort!(collect(s.scendict); by = first)
        acc = get(accs, sid, _ScenAcc(length(d.sectors), sc.dyn.n_periods))
        acc.nref == sc.ndraws && refuse("every draw of scenario $(sc.name) is refused, so the \
            refusal is the specification's: $(acc.ref[2])")
        acc.nref > 0 && @warn "$(acc.nref) of $(sc.ndraws) draws of scenario $(sc.name) are \
            refused, draw $(acc.ref[1]) with: $(acc.ref[2])"
        bl = get(s.bls, sid, nothing)
        base = _mc_refold!(acc, sc, bl, drops, sid)
        out[sc.name] = _assemble_scenario(sc, d, acc, seed, base)
    end
    return out
end

"Draw `ndraws` sets from `spec` for a single scenario; a thin wrapper over `run_scenarios`."
function run_montecarlo(d::MacroData, opts::ModelOptions, dyn::DynOptions,
                        spec::MCSpec, ndraws::Int;
                        nworkers::Int = RUN_SCENARIOS_DEFAULTS.nworkers,
                        seed::Int = RUN_SCENARIOS_DEFAULTS.seed,
                        license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE),
                        refit_on::Symbol = RUN_SCENARIOS_DEFAULTS.refit_on,
                        scenarios_on::Symbol = RUN_SCENARIOS_DEFAULTS.scenarios_on)
    res = run_scenarios(d, [MCScenario("scenario", opts, dyn, spec, ndraws)];
                        nworkers = nworkers, seed = seed, license = license, refit_on,
                        scenarios_on)
    return res["scenario"]
end

# Levels are NaN only past a truncation, and a draw pads every column at the same period.
_coverage(res::MCResult) = res.draws[first(sort!(collect(keys(res.draws))))]

_bandframe(lev::AbstractMatrix{Float64}) =
    DataFrame(period = 1:size(lev, 2),
              n = [count(!isnan, @view lev[:, t]) for t in axes(lev, 2)])

_bandframe(a::AbstractMatrix{Float64}, b::AbstractMatrix{Float64}) =
    DataFrame(period = 1:size(a, 2),
              n = [count(i -> !isnan(a[i, t]) && !isnan(b[i, t]), axes(a, 1))
                   for t in axes(a, 2)])

"Draws that solved a prefix of the horizon and stalled."
_truncated(cov) = [i for i in axes(cov, 1) if !isnan(cov[i, 1]) && isnan(cov[i, end])]

"The draws `truncated` drops from the bands of `res` (and `ref`)."
function _drops(truncated, res, ref = nothing)
    truncated in MC_VALUES.truncated || refuse("truncated = $(repr(truncated)); give :prefix, \
        which keeps a truncated draw's periods in the bands, or :dropped, which drops it whole")
    truncated === :prefix && return Int[]
    a = isempty(res.draws) ? Int[] : _truncated(_coverage(res))
    return ref === nothing || isempty(ref.draws) ? a : union(a, _truncated(_coverage(ref)))
end

"Panels `src`, copied with the draws `cut` blanked."
_without(src, cut) = isempty(cut) ? src :
    Dict(k => (x = copy(v); selectdim(x, 1, cut) .= NaN; x) for (k, v) in src)
_without(m::AbstractMatrix, cut) = isempty(cut) ? m : (x = copy(m); x[cut, :] .= NaN; x)

"The draw panels `frame` bands: `:agg` aggregates, `:regional` per region, `:skill` per tier."
_source(res::MCResult, frame::Symbol) =
    frame === :agg ? res.draws : frame === :regional ? res.regional :
    frame === :skill ? res.skill : refuse("unknown frame $(repr(frame)); pick from \
        $(join(repr.(MC_VALUES.frame), ", "))")
_devs(frame::Symbol) = frame === :regional ? REG_DEVIATIONS :
                       frame === :skill ? SKILL_DEVIATIONS : AGG_DEVIATIONS

"The keyed axis of a panel frame, region alone or region by skill, region-major."
_axis(res::MCResult, frame::Symbol) = frame === :skill ?
    ([(r, k) for r in res.regions for k in res.skills], (:region, :skill)) :
    ([(r,) for r in res.regions], (:region,))
"Insert the key's columns after `period`."
_keyed!(df, key, cols) = insertcols!(df, 2, (c => key[j] for (j, c) in enumerate(cols))...)
"The rows of one key."
_pick(df, key, cols) = df[reduce(.&, (df[!, c] .== key[j] for (j, c) in enumerate(cols))), :]
"The band frame's columns with no rows, keyed as the frame would be."
_empty_bands(res, frame) = DataFrame(:period => Int[],
    (c => String[] for c in (frame === :agg ? () : _axis(res, frame)[2]))..., :n => Int[])

"Blank every band of a period whose surviving share falls below `mc`, and warn once."
function _refuse!(df, vars, deviations, probs, mc)
    n1 = isempty(df.n) ? 0 : df.n[1]
    thin = mc <= 0 || n1 == 0 ? Int[] : df.period[df.n ./ n1 .< mc]
    isempty(thin) || @warn "band refused below min_coverage in period(s) \
        $(join(thin, ", ")); $(df.n[end]) of $n1 draws reach the horizon"
    for t in thin, s in vars, c in [Symbol(_prefix(s, s in deviations), "_mean");
            [Symbol(_prefix(s, s in deviations), "_q", Int(round(100p))) for p in probs]]
        df[t, c] = NaN
    end
    return df
end

"One band frame over `vars`, each drawn from `matof(var)` against `refof(var)`."
function _bandset(matof, refof, vars, deviations, probs, cover, mc = 0.0)
    df = _bandframe(cover...)
    for s in vars
        dev = s in deviations
        b = refof === nothing ? () : (refof(s),)
        _addbands!(df, dev ? _dif(matof(s), b...) : _pct(matof(s), b...), probs,
                   _prefix(s, dev))
    end
    return _refuse!(df, vars, deviations, probs, mc)
end

"Bands of each variable's change on its first period or `against`; `truncated` treats stalls."
function mc_bands(res::MCResult; frame = MC_BANDS_DEFAULTS.frame, probs = MC_BANDS_DEFAULTS.probs,
                  vars = MC_BANDS_DEFAULTS.vars, deviations = MC_BANDS_DEFAULTS.deviations,
                  against = MC_BANDS_DEFAULTS.against,
                  min_coverage = MC_BANDS_DEFAULTS.min_coverage,
                  ev_mismatch = MC_BANDS_DEFAULTS.ev_mismatch,
                  truncated = MC_BANDS_DEFAULTS.truncated)
    cut = _drops(truncated, res)
    src = _without(_source(res, frame), cut)
    isempty(src) && return _empty_bands(res, frame)
    vs = vars === nothing ? sort!(collect(keys(src))) : vars
    against === nothing ||
        (vs = _mc_ev(vs, res, _preferences(against), "mc_bands against a run", ev_mismatch))
    dev = deviations === nothing ? _devs(frame) : deviations
    pref = [_prefix(s, s in dev) for s in vs]
    cover = (_without(_coverage(res), cut),)
    frame === :agg && return _warn_undefined(_bandset(s -> src[s],
        against === nothing ? nothing : (s -> against[!, s]), vs, dev, probs, cover,
        min_coverage), pref)
    ax, kc = _axis(res, frame)
    return _warn_undefined(reduce(vcat, [begin
        rows = against === nothing ? nothing : _pick(against, key, kc)
        _keyed!(_bandset(s -> view(src[s], :, :, k),
                         rows === nothing ? nothing : (s -> rows[!, s]),
                         vs, dev, probs, cover, min_coverage), key, kc)
    end for (k, key) in enumerate(ax)]), pref)
end

"A result's preference record of draw i, nothing on the benchmark's."
_draw_preferences(res::MCResult, i) =
    res.preferences === nothing ? nothing : get(res.preferences, i, nothing)
_draw_preferences(rec, i) = rec

"`vs` without :ev where draws of `res` and `ref` (a result or a record) differ in preferences."
function _mc_ev(vs, res, ref, what, ev_mismatch)
    nd, T = isempty(res.draws) ? (0, 0) : size(first(values(res.draws)))
    gap = :ev in vs ? unique(reduce(vcat, [_preference_gap(_draw_preferences(res, i),
                                                           _draw_preferences(ref, i), T)
                                           for i in 1:nd]; init = String[])) : String[]
    return _ev_mismatch(gap, what, ev_mismatch) ? filter(!=(:ev), vs) : vs
end

"Bands of `res` against the paired `ref`, one seed and spec; `truncated` treats stalled draws."
function mc_effect(res::MCResult, ref::MCResult; frame = MC_EFFECT_DEFAULTS.frame,
                   probs = MC_EFFECT_DEFAULTS.probs,
                   vars = MC_EFFECT_DEFAULTS.vars, deviations = MC_EFFECT_DEFAULTS.deviations,
                   min_coverage = MC_EFFECT_DEFAULTS.min_coverage,
                   ev_mismatch = MC_EFFECT_DEFAULTS.ev_mismatch,
                   truncated = MC_EFFECT_DEFAULTS.truncated)
    cut = _drops(truncated, res, ref)
    a, b = _without(_source(res, frame), cut), _without(_source(ref, frame), cut)
    res.seed == ref.seed && res.spec === ref.spec ||
        refuse("unpaired: mc_effect needs both scenarios drawn at one seed from the \
               same MCSpec object")
    (isempty(a) || isempty(b)) && return _empty_bands(res, frame)
    vs = vars === nothing ? sort!(collect(intersect(keys(a), keys(b)))) : vars
    vs = _mc_ev(vs, res, ref, "mc_effect", ev_mismatch)
    dev = deviations === nothing ? _devs(frame) : deviations
    pref = [_prefix(s, s in dev) for s in vs]
    all(size(a[s]) == size(b[s]) for s in vs) ||
        refuse("paired effect needs equal ndraws and n_periods in both scenarios")
    cover = (_without(_coverage(res), cut), _without(_coverage(ref), cut))
    frame === :agg && return _warn_undefined(
        _bandset(s -> a[s], s -> b[s], vs, dev, probs, cover, min_coverage), pref)
    ax, kc = _axis(res, frame)
    ax == _axis(ref, frame)[1] ||
        refuse("paired effect needs the same keys in both scenarios")
    return _warn_undefined(reduce(vcat, [_keyed!(
        _bandset(s -> view(a[s], :, :, k), s -> view(b[s], :, :, k),
                 vs, dev, probs, cover, min_coverage), key, kc)
        for (k, key) in enumerate(ax)]), pref)
end

"`res.sectoral`, or with `truncated = :dropped` over the draws reaching the horizon."
function mc_sectoral(res::MCResult; truncated = MC_SECTORAL_DEFAULTS.truncated)
    _drops(truncated, res)
    truncated === :prefix && return res.sectoral
    res.sectoral_complete === nothing && refuse("this result keeps no sector frame of the draws \
        that reach the horizon; run it again")
    return res.sectoral_complete
end

wstd(w::Welford) = [w.n[i] > 1 ? sqrt(w.M2[i] / (w.n[i] - 1)) : NaN
                    for i in CartesianIndices(w.n)]
