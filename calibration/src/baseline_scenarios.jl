# Baseline calibration, scenarios: a fitted baseline held under a scenario's paths, or refitted.

"A content hash of `x`: numbers, strings and symbols by value, containers and structs by parts."
function _bs_hash(x, h::UInt)
    x isa Union{Number,AbstractString,Symbol,Char,Nothing,Missing} && return hash(x, h)
    x isa AbstractArray && return foldl((a, y) -> _bs_hash(y, a), x; init = hash(size(x), h))
    # a dict's pairs in no order
    x isa AbstractDict && return hash(reduce(xor, (_bs_hash(v, _bs_hash(k, zero(UInt)))
                                                   for (k, v) in x); init = zero(UInt)), h)
    x isa Union{Tuple,NamedTuple} && return foldl((a, y) -> _bs_hash(y, a), values(x);
                                                  init = hash(length(x), h))
    T = typeof(x)
    isstructtype(T) || return hash(x, h)
    return foldl((a, f) -> _bs_hash(getfield(x, f), a), fieldnames(T); init = hash(nameof(T), h))
end

# the DynOptions fields that are no path, n_periods among them
const BS_DYN_FIELDS = Tuple(f for f in fieldnames(DynOptions) if f !== :baseline_paths &&
                            !(fieldtype(DynOptions, f) in (Function, Union{Nothing,Function})))

"What a fit holds on: the dataset's content hash, the build's options, the dyn's non-path fields."
baseline_print(mm, user::DynOptions) =
    (data = _bs_hash(mm.d, zero(UInt)), opts = deepcopy(mm.opts),
     dyn = NamedTuple{BS_DYN_FIELDS}(deepcopy(Tuple(getfield(user, f) for f in BS_DYN_FIELDS))))

"The ModelOptions fields of `b` that differ from `a`'s: (field, name), a closure per sub-field."
function _bs_opts_diff(a::ModelOptions, b::ModelOptions)
    out = Tuple{Symbol,String}[]
    for f in fieldnames(ModelOptions)
        x, y = getfield(a, f), getfield(b, f)
        if x isa Union{LabourClosure,ExternalClosure}
            for g in fieldnames(typeof(x))
                isequal(getfield(x, g), getfield(y, g)) || push!(out, (f, "$f.$g"))
            end
        else
            isequal(x, y) || push!(out, (f, "$f"))
        end
    end
    return out
end

"Refuse a scenario `(mm, dyn)` the fit does not hold on, but for the fields named in `changes`."
function _bs_check(fit, mm, dyn, changes)
    pr, T = fit.print, fit.design.n_periods
    bad = String[]
    _bs_hash(mm.d, zero(UInt)) == pr.data || push!(bad, "its dataset differs from the fit's; \
        make it on the fit's tables, or fit on these")
    dyn.n_periods == T || push!(bad, "dyn runs $(dyn.n_periods) periods and the fit $T; give it \
        the fit's horizon")
    dyn.baseline_paths === nothing || push!(bad, "dyn is marked as a baseline; give the \
        scenario's own unmarked dyn")
    for c in changes
        c === :n_periods ? push!(bad, "changes names n_periods, which a scenario runs as the \
            fit; drop it") :
        c in fieldnames(ModelOptions) || c in BS_DYN_FIELDS || push!(bad, "changes names $c, \
            no field of ModelOptions nor a non-path field of DynOptions; name those only")
    end
    mo = unique([s for (f, s) in _bs_opts_diff(pr.opts, mm.opts) if !(f in changes)])
    dy = [String(f) for f in BS_DYN_FIELDS if f !== :n_periods && !(f in changes) &&
                                              !isequal(getfield(pr.dyn, f), getfield(dyn, f))]
    drift = [w for w in ("ModelOptions" => mo, "DynOptions" => dy) if !isempty(w[2])]
    isempty(drift) || push!(bad, "$(join(["$k $(join(v, ", "))" for (k, v) in drift], " and ")) \
        differ from the fit's; the fit holds on the model and options it was made on: make the \
        scenario on them, or name the fields the scenario changes on purpose in changes, and \
        expect the targets to drift")
    isempty(bad) || refuse("scenario baseline: " * join(bad, "; "))
    isempty(changes) && return
    for b in fit.design.blocks
        _bl_needs(b.driver, "instrument \"$(b.label)\": ", mm, dyn)
    end
end

"Refuse a scenario that moves a scale index its baseline's user owns: periods 1:T, every key."
function _bs_owned(fit, dyn)
    sp, fd, u, T = fit.design.spec, fit.design.frame.data, fit.user, fit.design.n_periods
    own = sp.frame === :none ? [:scale, :scale_pop] : Symbol[]
    (sp.frame === :none || sp.frame_external === :user || !fd.ext) && push!(own, :scale_external)
    for f in own, t in 1:T, key in (f === :scale_external ? [()] : [(r,) for r in fd.regions])
        a, b = getfield(dyn, f)(key..., t), getfield(u, f)(key..., t)
        isequal(a, b) || refuse("scenario baseline: the scenario gives $f\
            $(isempty(key) ? "" : " of $(only(key))") as $a in period $t, the baseline $b; a \
            scenario does not move a scale index: it is the baseline's normalisation; give it \
            as in the baseline")
    end
end

# a held scenario's refusals of the indices the frame sets: the baseline's are held
const BS_GF_NAMES = merge(BL_GF_NAMES, (
    scale = "leave scale and scale_pop at their defaults in the scenario; the baseline's index \
        is held",
    ext = "leave scale_external at its default in the scenario; the baseline's index is held"))

const BS_REFIT = "the baseline's indices were made on the fit's build and do not hold on this \
    one; fit the scenario with refit_baseline, or scenario = :refit, which makes its own frame"

"Refuse a build whose frame data differ from the fit's, under a frame: its indices do not hold."
function _bs_frame(fit, mm)
    fit.design.spec.frame === :none && return
    a, b = fit.design.frame.data, _gf_data(mm)
    bad = [String(k) for k in keys(a) if !isequal(a[k], b[k])]
    isempty(bad) || refuse("scenario baseline: the frame reads $(join(bad, ", ")) of this build \
        otherwise than of the fit's; " * BS_REFIT)
end

"`dyn` without the polish the fit's runs dropped."
_bs_polish(fit, dyn) = fit.dyn.polish_tol === nothing && fit.user.polish_tol !== nothing &&
                       isequal(dyn.polish_tol, fit.user.polish_tol) ? _bf_unpolished(dyn) : dyn

"The scenario `dyn` on build mm and the fit's baseline: fitted paths, the baseline's indices."
function _bs_held(fit, mm, dyn)
    ds, sp, p = fit.design, fit.design.spec, fit.p
    dyn = _bs_polish(fit, dyn)
    _bl_frame_rules(sp, dyn)
    _bs_owned(fit, dyn)
    w = _bl_scaled(ds, dyn, p)
    sp.frame === :none ||
        (w = _growth_frame(ds.frame.data, w, sp.frame_external, sp.frame_capital, ds.frame.keep,
                           BS_GF_NAMES; tables = _bl_scaled(ds, fit.user, p)))
    # a shift on a path of nothing reads the scenario build's level, in the run and in its mark
    m = fit.dyn.baseline_paths
    m = NamedTuple{keys(m)}(Tuple(g isa BaselineShift ? _bl_rebase(g, mm) : g for g in m))
    return _with(_bl_bind(w, mm); baseline_paths = m)
end

"The scenario `dyn` held on the fitted baseline, for `run_dynamics(mm, ...)`."
function apply_baseline(fit::BaselineFit, mm, dyn::DynOptions;
                        changes = copy(APPLY_BASELINE_DEFAULTS.changes))
    _bs_check(fit, mm, dyn, collect(Symbol, changes))
    _bs_frame(fit, mm)
    w = _bs_held(fit, mm, dyn)
    _check_options(mm.opts, w, mm.d)
    return w
end

"`spec` with the fields in kw replaced."
_bs_spec(spec::BaselineSpec; kw...) =
    BaselineSpec(; (f => get(kw, f, getfield(spec, f)) for f in fieldnames(BaselineSpec))...)

"`f` with the fields in kw replaced."
_bs_with(f::BaselineFit; kw...) =
    BaselineFit((get(kw, n, getfield(f, n)) for n in fieldnames(BaselineFit))...)

"The refit `r` beside its reference `fit`: target rows and parameters joined on name."
function _bs_reference(fit, r)
    a, b = fit.targets, r.targets
    ia = Dict(zip(a.name, 1:nrow(a)))
    at(v, n) = haskey(ia, n) ? v[ia[n]] : missing
    base = [at(a.fitted, n) for n in b.name]
    met = [coalesce(at(a.met, n), false) for n in b.name]
    # an exact row met by both fits is equal by construction; another within its sd
    eq = [b.exact[i] ? b.met[i] && met[i] : coalesce(abs(b.fitted[i] - base[i]) <= b.sd[i], false)
          for i in 1:nrow(b)]
    tg = DataFrame(name = b.name, period = b.period, value = b.value, sd = b.sd, exact = b.exact,
                   base = base, fitted = b.fitted, equal = eq)
    pa, pb = Dict(zip(fit.design.names, fit.p)), Dict(zip(r.design.names, r.p))
    nm = unique([r.design.names; fit.design.names])
    x, y = [get(pa, n, missing) for n in nm], [get(pb, n, missing) for n in nm]
    return (p = copy(fit.p), targets = tg,
            parameters = DataFrame(parameter = nm, base = x, fitted = y, shift = y .- x))
end

"The fit's spec fitted again on `(mm, dyn)` from `start`, its reference the fit; no model check."
function _bs_refit(fit, mm, dyn; spec = fit.design.spec, start = fit.p)
    ds = baseline_design(spec, mm, dyn)
    if start === fit.p && ds.names != fit.design.names
        at = Dict(zip(fit.design.names, fit.p))
        start = [get(at, n, x) for (n, x) in zip(ds.names, ds.p0)]
    end
    r = fit_baseline(ds, mm, dyn; start)
    return _bs_with(r; reference = _bs_reference(fit, r))
end

"A refit's spec: without uncertainty under :none."
_bs_lean(fit, ru) = ru === :none ? _bs_spec(fit.design.spec; uncertainty = :none) : fit.design.spec

"The scenario `dyn` fitted to the fit's targets afresh, a baseline of its own beside the fit."
function refit_baseline(fit::BaselineFit, mm, dyn::DynOptions;
                        changes = copy(REFIT_BASELINE_DEFAULTS.changes), start = fit.p,
                        refit_uncertainty = REFIT_BASELINE_DEFAULTS.refit_uncertainty)
    check_baseline_option(refit_uncertainty, :refit_uncertainty; pre = "refit_baseline: ")
    _bs_check(fit, mm, dyn, collect(Symbol, changes))
    return _bs_refit(fit, mm, dyn; start, spec = _bs_lean(fit, refit_uncertainty))
end

"How a fitted baseline is carried to scenarios and Monte Carlo draws."
Base.@kwdef struct ScenarioBaseline
    fit::BaselineFit
    scenario::Symbol = fit.design.spec.scenario_baseline
    draw::Symbol = fit.design.spec.draw_baseline
    changes::Vector{Symbol} = Symbol[]
    refit_uncertainty::Symbol = REFIT_BASELINE_DEFAULTS.refit_uncertainty
end

ScenarioBaseline(fit::BaselineFit; kw...) = ScenarioBaseline(; fit, kw...)
ScenarioBaseline(x::ScenarioBaseline; kw...) = _copy_of(x, kw)
_own(x::ScenarioBaseline) = ScenarioBaseline(x)

"A baseline option as a ScenarioBaseline, its values checked."
function _bs_use(x)
    x isa BaselineFit && (x = ScenarioBaseline(x))
    x isa ScenarioBaseline || refuse("baseline = $(typeof(x)); give a BaselineFit or a \
        ScenarioBaseline")
    check_baseline_option(x.scenario, :scenario_baseline; pre = "ScenarioBaseline: ")
    check_baseline_option(x.draw, :draw_baseline; pre = "ScenarioBaseline: ")
    check_baseline_option(x.refit_uncertainty, :refit_uncertainty; pre = "ScenarioBaseline: ")
    return x
end

"A checked scenario on the baseline of `use`: its dyn and the fit it runs on; the fit's own as is."
function _bs_go(use, mm, dyn)
    f = use.fit
    use.scenario === :held && _bs_frame(f, mm)
    # the fit's own dyn is the fit on the fit's own build only
    dyn === f.user && isempty(_bs_opts_diff(f.print.opts, mm.opts)) &&
        return (dyn = f.dyn, fit = f)
    if use.scenario === :held
        w = _bs_held(f, mm, dyn)
        _check_options(mm.opts, w, mm.d)
        return (dyn = w, fit = f)
    end
    r = _bs_refit(f, mm, dyn; spec = _bs_lean(f, use.refit_uncertainty))
    return (dyn = r.dyn, fit = r)
end

"A scenario on the baseline of `use`, held or refitted: its dyn and the fit it runs on."
function _bs_scenario(use, mm, dyn)
    use = _bs_use(use)
    _bs_check(use.fit, mm, dyn, use.changes)
    return _bs_go(use, mm, dyn)
end

"Workers for a group's refits: those up, or as many as the spec asks."
function _bs_workers(sp)
    myid() == 1 && !get(task_local_storage(), _DV_HERE, false) || return Int[]
    n = sp.evaluation === :distributed ? _dv_count(sp.nworkers) : _dv_have()
    _dv_have() < n && addprocs(n - _dv_have())
    n > 0 || return Int[]
    _load_workers(get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
    return workers()[1:n]
end

"On a worker: the refit or its error, and its logs from level lv."
function _bs_away(use, mm, dyn, lv)
    k = _DVAbove(lv, Any[])
    x = CL.with_logger(k) do
        try
            _bs_go(use, mm, dyn).fit
        catch e
            e
        end
    end
    return x, k.recs
end

"Refits `todo` (index, dyn) of `use` side by side, a worker each: by index, its fit or error, logs."
function _bs_side(use, mm, todo)
    out = Dict{Int,Any}()
    length(todo) > 1 || return out
    ws = _bs_workers(use.fit.design.spec)
    length(ws) > 1 || return out
    lv, next = CL.min_enabled_level(CL.current_logger()), Ref(1)
    @sync for w in ws
        @async while next[] <= length(todo)
            i, dyn = todo[next[]]
            next[] += 1
            try
                out[i] = (remotecall_fetch(_bs_away, w, use, mm, dyn, lv)..., w)
            catch e
                e isa RemoteException || e isa ProcessExitedException || rethrow()
            end
        end
    end
    return out
end

"A refit of `use` on (mm, dyn) made on a worker: its logs told here, its error raised here."
function _bs_took((r, recs, w), use, mm, dyn)
    _dv_tell(recs)
    r isa Exception && throw(r)
    # the caller's design and options in place of their copies, the paths made from them
    ds = baseline_design(_bs_lean(use.fit, use.refit_uncertainty), mm, dyn)
    r = _bs_with(r; design = ds, dyn = baseline_dyn(ds, dyn, r.p), user = dyn,
                 distributed = (; worker = w))
    return (dyn = r.dyn, fit = r)
end

"Scenarios `(name, dyn)` on a fitted baseline, every one checked first: their dyns and fits."
function baseline_group(baseline, mm, scenarios)
    use = _bs_use(baseline)
    foreach(((_, dyn),) -> _bs_check(use.fit, mm, dyn, use.changes), scenarios)
    f = use.fit
    # refits beside each other where workers are up; the fit's own dyn on its build is no refit
    own(dyn) = dyn === f.user && isempty(_bs_opts_diff(f.print.opts, mm.opts))
    todo = use.scenario === :refit ?
           [(i, dyn) for (i, (_, dyn)) in enumerate(scenarios) if !own(dyn)] : Tuple{Int,Any}[]
    side = _bs_side(use, mm, todo)
    out = Pair{String,DynOptions}[]
    fits = Dict{String,BaselineFit}()
    for (i, (name, dyn)) in enumerate(scenarios)
        s = haskey(side, i) ? _bs_took(side[i], use, mm, dyn) : _bs_go(use, mm, dyn)
        push!(out, String(name) => s.dyn)
        fits[String(name)] = s.fit
    end
    return (scenarios = out, fits)
end

# run_group's scenarios on a baseline
_group_baseline(baseline, mm::MacroModel, scenarios) = baseline_group(baseline, mm, scenarios)
