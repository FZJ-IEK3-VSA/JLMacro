# Monte Carlo over the (scenario x draw) product, dealt by draw, one build slot per worker.

using Random, Statistics, Distributed, DataFrames

const _MC_SRC = @__DIR__

Base.@kwdef struct MCSpec
    labour::Union{Nothing,Function} = nothing  # rng -> LabourClosure; a drawn ur0 builds afresh
    # drawn but not set where the scenario builds no such nest, as are the multipliers below
    elasticities::Dict{Symbol,Function} = Dict{Symbol,Function}()   # sym => rng -> level, one value or one per sector
    elasticity_multipliers::Dict{Symbol,Function} = Dict{Symbol,Function}()  # sym => rng -> factor scaling the per-sector base
    # rng -> DynOptions, replacing the scenario's own; keep n_periods
    dyn::Union{Nothing,Function} = nothing
    # rng -> (ty, tc, tk) factors; each draw a retax-recalibrated benchmark, fresh build
    tax::Union{Nothing,Function} = nothing
    tc_form::Symbol = :scale          # how retax reads every draw's tc factor
    profit::Symbol = :level           # how retax carries the profit share across draws
    tax_floor::Symbol = :held         # how retax treats the capital floor's transfer in a ty draw
    armington_band::Symbol = :none    # :estimates draws the origin elasticities in their band
    armington_legs::Union{Nothing,Function} = nothing  # u -> (esub_imp, esub_x) at the band quantile u of armington_band
    measure::Symbol = :scenario       # :draw measures the steer return and foreign rate per draw
end

"Quantile `u` of the two-piece uniform on [lo, hi] with median `c`."
_band_q(u, lo, c, hi) = u <= 0.5 ? lo + 2u * (c - lo) : c + (2u - 1) * (hi - c)

"Level draws inside each band of `klems_bands`: one quantile per draw, or one per sector."
function elasticity_bands(bands; correlation = :common)
    correlation in (:common, :independent) || refuse("unknown correlation $correlation")
    return Dict{Symbol,Function}(s => (correlation === :common ?
        (rng -> _band_q.(rand(rng), lo, c, hi)) :
        (rng -> _band_q.(rand(rng, length(c)), lo, c, hi))) for (s, (lo, c, hi)) in bands)
end

Base.@kwdef struct MCScenario
    name::String
    opts::ModelOptions = ModelOptions()
    dyn::DynOptions = DynOptions()
    spec::MCSpec = MCSpec()
    ndraws::Int = 1
end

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
    draws::Dict{Symbol,Matrix{Float64}}   # aggregate => ndraws x T levels, NaN beyond a truncated run
    regional::Dict{Symbol,Array{Float64,3}}   # regional => ndraws x T x region, padded alike
    regions::Vector{String}       # region axis of `regional`
    skill::Dict{Symbol,Array{Float64,3}} # per-skill => ndraws x T x (region, skill), region-major
    skills::Vector{String}        # skill axis of `skill`
    sectoral::DataFrame           # sector, period, output_mean, output_std, n
    seed::Int                     # with `spec`, what makes two results pairwise comparable
    spec::MCSpec
    n_ok::Int                     # reached the full horizon
    n_truncated::Int              # converged a prefix then stalled (the prefix is kept)
    n_failed::Int                 # threw / a period refused / did not replicate the benchmark
end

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
end

"Apply one draw to a copy of `mm` and solve: a `_Draw`, `nothing` where it failed, or its refusal."
function _mc_draw!(mm, dyn::DynOptions, spec::MCSpec, rngseed, d = nothing,
                   opts = nothing; measured = nothing, slot = Ref{Any}(nothing))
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
    dd.n_periods == dyn.n_periods ||
        refuse("spec.dyn must keep n_periods = $(dyn.n_periods)")
    _check_options(mm.opts, dd, mm.d)
    if spec.measure === :scenario && measured === nothing
        # a drawn DynOptions is measured on the undrawn model under its own settings
        measured = try
            _measurements(mm, dd)
        catch e
            # a refusal fails the draw alone, a failed solve is a failed draw, the rest the code's
            e isa Refusal && return sprint(showerror, e)
            e isa ErrorException || rethrow()
            return nothing
        end
    end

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
        catch e
            e isa Refusal || rethrow()
            return sprint(showerror, e)
        end
    end
    rebase = lab !== nothing && lab.ur0 != mm.opts.labour.ur0
    if fac === nothing && !rebase
        # no draw solves the worker's build, so none reaches another through its starts
        mm = deepcopy(mm)
    else
        key = (fac === nothing ? nothing : (fac, spec.tc_form, spec.profit, spec.tax_floor),
               rebase ? lab.ur0 : nothing)
        if slot[] === nothing || !isequal(first(slot[]), key)
            b = try
                o = deepcopy(opts)
                rebase && (o.labour.ur0 = lab.ur0)
                m = build_model(fac === nothing ? d :
                                retax(d; ty_factor = get(fac, :ty, 1.0),
                                      tc_factor = get(fac, :tc, 1.0),
                                      tc_form = spec.tc_form, profit = spec.profit,
                                      tk_factor = get(fac, :tk, 1.0),
                                      tax_floor = spec.tax_floor), o)
                set_silent(m.m)
                m
            catch e
                e isa Refusal || e isa ErrorException || rethrow()
                e isa Refusal ? sprint(showerror, e) : nothing
            end
            slot[] = (key, b)
        end
        b = last(slot[])
        b isa MacroModel || return b
        mm = deepcopy(b)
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
    if spec.measure === :draw
        # measured on the drawn model before its run, so a refusal is told from a failed solve
        measured = try
            _measurements(mm, dd)
        catch e
            e isa Refusal && return sprint(showerror, e)
            e isa ErrorException || rethrow()
            return nothing
        end
    end

    # a guard the draw violates discards it, a refusal refuses it; any other error is the code's
    res = try
        _run_dynamics(mm, dd, measured, false)
    catch e
        e isa Refusal && return sprint(showerror, e)
        e isa ErrorException || rethrow()
        return nothing
    end
    vars = Tuple(c for c in propertynames(res.agg) if c !== :period)
    v = fill(NaN, T, length(vars))
    n = nrow(res.agg)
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
    return _Draw(vars, v, rvars, rv, skvars, skl, sect, n)
end

"Origin elasticities (per product or as one factor on the mean), ESUB_IMP and ESUB_X at quantile u."
function _arm_band!(mm, u, legs = nothing)
    d, o = mm.d, mm.opts
    flat = o.armington_nesting === :flat
    if o.armington_values === :product
        G = base_goods(d)
        for (gi, g) in enumerate(G), (ri, r) in enumerate(d.regions)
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
    nok::Int
    ntrunc::Int
    nref::Int                     # draws refused
    ref::Tuple{Int,String}        # the lowest such draw and its refusal, (0, "") before one
end
_ScenAcc(nsec::Int, T::Int) =
    _ScenAcc((), (), (), Dict{Int,Matrix{Float64}}(), Dict{Int,Array{Float64,3}}(),
             Dict{Int,Array{Float64,3}}(), Welford(nsec, T), 0, 0, 0, (0, ""))

function _merge_acc(a::_ScenAcc, b::_ScenAcc)
    merge!(a.draws, b.draws)
    merge!(a.rdraws, b.rdraws)
    merge!(a.skdraws, b.skdraws)
    return _ScenAcc(isempty(a.vars) ? b.vars : a.vars,
                    isempty(a.rvars) ? b.rvars : a.rvars,
                    isempty(a.skvars) ? b.skvars : a.skvars, a.draws, a.rdraws, a.skdraws,
                    _merge(a.welford, b.welford), a.nok + b.nok, a.ntrunc + b.ntrunc,
                    a.nref + b.nref, (a.ref[1] == 0 || 0 < b.ref[1] < a.ref[1]) ? b.ref : a.ref)
end

"Fold the assigned (scenario id, draw) units into per-scenario accumulators."
function _mc_chunk(units, d::MacroData, opts::ModelOptions, scendict, seed::Int, meas)
    mm = build_model(d, deepcopy(opts))
    set_silent(mm.m)
    nsec = length(d.sectors)
    acc = Dict{Int,_ScenAcc}()
    slot = Ref{Any}(nothing)
    for (sid, i) in units
        sc = scendict[sid]
        dr = _mc_draw!(mm, sc.dyn, sc.spec, hash((seed, i)), d, opts;
                       measured = get(meas, sid, nothing), slot)
        a = get!(() -> _ScenAcc(nsec, sc.dyn.n_periods), acc, sid)
        if dr isa String
            a.nref += 1
            (a.ref[1] == 0 || i < a.ref[1]) && (a.ref = (i, dr))
            continue
        end
        if dr !== nothing
            isempty(a.vars) && (a.vars = dr.vars)
            isempty(a.rvars) && (a.rvars = dr.rvars)
            isempty(a.skvars) && (a.skvars = dr.skvars)
            a.draws[i] = dr.agg
            a.rdraws[i] = dr.reg
            a.skdraws[i] = dr.skl
            _fold!(a.welford, dr.sect)
        end
        n = dr === nothing ? 0 : dr.n
        n == sc.dyn.n_periods ? (a.nok += 1) : n > 0 && (a.ntrunc += 1)
    end
    return acc
end

# Contiguous chunks of a draw-major list, so a draw spans and builds on at most two workers.
function _partition_units(sids, nd, k)
    units = [(s, i) for i in 1:maximum(nd; init = 0) for (s, n) in zip(sids, nd) if i <= n]
    b = round.(Int, range(0, length(units), length = min(k, length(units)) + 1))
    return [units[b[j]+1:b[j+1]] for j in 1:length(b)-1 if b[j+1] > b[j]]
end

function _load_workers(license)
    root = _MC_SRC
    for p in workers()
        remotecall_fetch(isdefined, p, Main, :_mc_chunk) && continue
        Distributed.remotecall_wait(Core.eval, p, Main, :(using MPSGE, PATHSolver, JuMP))
        Distributed.remotecall_wait(Core.eval, p, Main, :(Base.Experimental.@optlevel 0))
        # workers solve only, so they skip scenarios.jl and its Arrow/CSV load
        for f in filter(!=("scenarios.jl"), collect(SRC_FILES))
            remotecall_wait(Main.include, p, joinpath(root, f))
        end
        license === nothing ||
            remotecall_wait(PATHSolver.c_api_License_SetString, p, license)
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
            all(getfield(la, g) == getfield(lb, g) for g in fieldnames(LabourClosure)) || return false
        elseif f === :external
            ea, eb = a.external, b.external
            all(getfield(ea, g) == getfield(eb, g) for g in fieldnames(ExternalClosure)) || return false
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
function _assemble_scenario(sc::MCScenario, d::MacroData, acc::_ScenAcc, seed::Int)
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

    sec = String[]; per = Int[]; sm = Float64[]; ss = Float64[]; sn = Int[]
    sdv = wstd(acc.welford)
    for j in eachindex(d.sectors), t in 1:T
        acc.welford.n[j, t] == 0 && continue
        push!(sec, d.sectors[j]); push!(per, t)
        push!(sm, acc.welford.mean[j, t]); push!(ss, sdv[j, t]); push!(sn, acc.welford.n[j, t])
    end
    sectoral = DataFrame(sector = sec, period = per, output_mean = sm, output_std = ss, n = sn)
    return MCResult(lev, rlev, d.regions, sklev, d.skills, sectoral, seed, sc.spec,
                    acc.nok, acc.ntrunc, nd - acc.nok - acc.ntrunc)
end

"Run every `(scenario, draw)` unit and return a `name => MCResult` dictionary."
function run_scenarios(d::MacroData, scenarios::Vector{MCScenario};
                       nworkers::Int = 1, seed::Int = 0,
                       license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
    isempty(scenarios) && return Dict{String,MCResult}()
    allunique(sc.name for sc in scenarios) || refuse("scenario names must be unique")
    unset = Pair{String,Vector{Symbol}}[]
    for sc in scenarios
        sc.spec.tc_form in (:scale, :additive) || refuse("unknown tc_form $(sc.spec.tc_form)")
        sc.spec.profit in (:level, :share) || refuse("unknown profit $(sc.spec.profit)")
        check_option(sc.spec.tax_floor, :tax_floor)
        sc.spec.tax_floor === MCSpec().tax_floor || sc.spec.tax !== nothing || refuse("tax_floor \
            sets how a drawn ty factor treats the capital floor's transfer, and this scenario \
            draws no tax; drop it")
        sc.spec.tax_floor === MCSpec().tax_floor || any(<(0), d.tax_floor0) ||
            refuse("tax_floor = :$(sc.spec.tax_floor) scales the capital floor's transfer with \
                the production tax, and this dataset carries none; drop it")
        both = intersect(keys(sc.spec.elasticities), keys(sc.spec.elasticity_multipliers))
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
            refuse("armington_legs sets $(join(legs, " and ")), which the spec also draws; drop one")
        ro = resolve_options(d, sc.opts)
        sc.spec.armington_band === :none || ro.armington !== :none || refuse("armington_band draws \
            the origin elasticities, and armington = :none builds no origin nest")
        lev = intersect((:ESUB_ARM, :ESUB_ARM_DM), keys(sc.spec.elasticities))
        ro.armington_values === :product && !isempty(lev) && refuse("a level draw of \
            $(join(lev, " and ")) replaces the per-product values of armington_values = \
            :product with one; draw a multiplier")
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
            _steer_measured(ro, sc.dyn) || _nfa_measured(ro, sc.dyn) || refuse("measure sets \
            where the steer return and the foreign rate are measured, and this scenario \
            measures neither; drop it")
        isempty(inert) || push!(unset, sc.name => inert)
    end
    for (name, inert) in unset
        @warn "scenario \"$name\" draws $(join(inert, ", ")), whose nests its options do not \
            build; the draws are taken and not set" _id = (:mc_inert, name, Tuple(inert)) maxlog = 1
    end
    scendict = Dict(i => sc for (i, sc) in enumerate(scenarios))
    gids, reps = _group_scenarios(d, scenarios)
    # each undrawn scenario measured once, on a build no draw has solved
    meas = Dict{Int,Any}()
    for g in eachindex(reps)
        mm = nothing
        for (k, sc) in enumerate(scenarios)
            gids[k] == g && sc.spec.measure === :scenario && sc.spec.dyn === nothing || continue
            if _steer_measured(reps[g], sc.dyn) || _nfa_measured(reps[g], sc.dyn)
                mm === nothing && (mm = build_model(d, deepcopy(reps[g])); set_silent(mm.m))
                meas[k] = _measurements(mm, sc.dyn)
            else
                meas[k] = (nfa = nothing, steer = nothing)
            end
        end
    end
    if nworkers > 1
        license === nothing && refuse("distributed run needs the PATH licence on \
            workers: set ENV[\"PATH_LICENSE_STRING\"] or pass license=")
        nprocs() - 1 < nworkers && addprocs(nworkers - (nprocs() - 1))
        _load_workers(license)
    end

    accs = Dict{Int,_ScenAcc}()
    for g in eachindex(reps)
        sids = [k for k in eachindex(scenarios) if gids[k] == g]
        units = _partition_units(sids, [scenarios[s].ndraws for s in sids],
                                 nworkers <= 1 ? 1 : length(workers()))
        isempty(units) && continue
        if nworkers <= 1
            parts = [_mc_chunk(only(units), d, reps[g], scendict, seed, meas)]
        else
            parts = pmap(ch -> _mc_chunk(ch, d, reps[g], scendict, seed, meas),
                         CachingPool(workers()), units)
        end
        for part in parts, (sid, a) in part
            accs[sid] = haskey(accs, sid) ? _merge_acc(accs[sid], a) : a
        end
    end

    out = Dict{String,MCResult}()
    for (sid, sc) in sort!(collect(scendict); by = first)
        acc = get(accs, sid, _ScenAcc(length(d.sectors), sc.dyn.n_periods))
        acc.nref == sc.ndraws && refuse("every draw of scenario $(sc.name) is refused, so the \
            refusal is the specification's: $(acc.ref[2])")
        acc.nref > 0 && @warn "$(acc.nref) of $(sc.ndraws) draws of scenario $(sc.name) are \
            refused, draw $(acc.ref[1]) with: $(acc.ref[2])"
        out[sc.name] = _assemble_scenario(sc, d, acc, seed)
    end
    return out
end

"Draw `ndraws` sets from `spec` for a single scenario; a thin wrapper over `run_scenarios`."
function run_montecarlo(d::MacroData, opts::ModelOptions, dyn::DynOptions,
                        spec::MCSpec, ndraws::Int;
                        nworkers::Int = 1, seed::Int = 0,
                        license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
    res = run_scenarios(d, [MCScenario("scenario", opts, dyn, spec, ndraws)];
                        nworkers = nworkers, seed = seed, license = license)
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

"The draw panels `frame` bands: `:agg` aggregates, `:regional` per region, `:skill` per tier."
_source(res::MCResult, frame::Symbol) =
    frame === :agg ? res.draws : frame === :regional ? res.regional :
    frame === :skill ? res.skill : refuse("unknown frame $frame")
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

"Bands across draws of each variable's change on its benchmark period, or on `against`."
function mc_bands(res::MCResult; frame = :agg, probs = (0.05, 0.5, 0.95),
                  vars = nothing, deviations = nothing, against = nothing,
                  min_coverage = 0.0)
    src = _source(res, frame)
    isempty(src) && return _empty_bands(res, frame)
    vs = vars === nothing ? sort!(collect(keys(src))) : vars
    dev = deviations === nothing ? _devs(frame) : deviations
    pref = [_prefix(s, s in dev) for s in vs]
    cover = (_coverage(res),)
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

"Bands across draws of `res` against the paired reference `ref`, one seed and one spec."
function mc_effect(res::MCResult, ref::MCResult; frame = :agg, probs = (0.05, 0.5, 0.95),
                   vars = nothing, deviations = nothing, min_coverage = 0.0)
    a, b = _source(res, frame), _source(ref, frame)
    res.seed == ref.seed && res.spec === ref.spec ||
        refuse("unpaired: mc_effect needs both scenarios drawn at one seed from the \
               same MCSpec object")
    (isempty(a) || isempty(b)) && return _empty_bands(res, frame)
    vs = vars === nothing ? sort!(collect(intersect(keys(a), keys(b)))) : vars
    dev = deviations === nothing ? _devs(frame) : deviations
    pref = [_prefix(s, s in dev) for s in vs]
    all(size(a[s]) == size(b[s]) for s in vs) ||
        refuse("paired effect needs equal ndraws and n_periods in both scenarios")
    cover = (_coverage(res), _coverage(ref))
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

wstd(w::Welford) = [w.n[i] > 1 ? sqrt(w.M2[i] / (w.n[i] - 1)) : NaN
                    for i in CartesianIndices(w.n)]
