# Scenario driving. One build per ModelOptions group, reused across scenarios via reset_model!.

using Arrow, CSV, DataFrames

function _write_frame(dir, stem, df, format)
    format == :arrow ? Arrow.write(joinpath(dir, "$stem.arrow"), df; compress = :zstd) :
                       CSV.write(joinpath(dir, "$stem.csv"), df)
end

function write_results(dir, name, res; format = WRITE_RESULTS_DEFAULTS.format,
                       frames = WRITE_RESULTS_DEFAULTS.frames)
    _check_files(format, frames)
    for k in frames
        _write_frame(dir, "$(name)_$(k)", getproperty(res, k), format)
    end
end

"Write a `mc_bands`/`mc_effect` frame: aggregate, regional or by skill."
function write_mc(dir, name, bands; format = WRITE_MC_DEFAULTS.format,
                  frame = WRITE_MC_DEFAULTS.frame)
    _check_files(format, ())
    frame in WRITE_VALUES.frame || refuse("unknown frame $(repr(frame)); pick from \
        $(join(repr.(WRITE_VALUES.frame), ", "))")
    _write_frame(dir, frame === :regional ? "$(name)_mcreg" :
                      frame === :skill ? "$(name)_mcskill" : "$(name)_mc", bands, format)
end

"Refuse a file format or a frame the writers do not take."
function _check_files(format, frames)
    format in WRITE_VALUES.format || refuse("unknown format $(repr(format)); pick from \
        $(join(repr.(WRITE_VALUES.format), ", "))")
    bad = setdiff(collect(frames), WRITE_VALUES.frames)
    isempty(bad) || refuse("unknown frames $bad; pick from \
        $(join(repr.(WRITE_VALUES.frames), ", "))")
end

"Scenarios on a fitted baseline: the calibration files add the method on the model's build."
_group_baseline(baseline, mm, scenarios) = refuse("run_group: baseline runs the scenarios on a \
    fitted baseline, which the calibration makes; include calibration/bootstrap.jl")

"Run each `(name, dyn)` on one model built for `opts`, on a fitted `baseline` if one is given."
function run_group(d::MacroData, opts::ModelOptions, scenarios;
                   resultsdir = RUN_GROUP_DEFAULTS.resultsdir, report = RUN_GROUP_DEFAULTS.report,
                   reference = RUN_GROUP_DEFAULTS.reference, format = RUN_GROUP_DEFAULTS.format,
                   frames = RUN_GROUP_DEFAULTS.frames, layout = RUN_GROUP_DEFAULTS.layout,
                   baseline = RUN_GROUP_DEFAULTS.baseline,
                   ev_mismatch = RUN_GROUP_DEFAULTS.ev_mismatch)
    _check_files(format, frames)
    layout in RUN_GROUP_VALUES.layout || refuse("unknown layout $(repr(layout)); pick from \
        $(join(repr.(RUN_GROUP_VALUES.layout), ", "))")
    snames = String[first(sc) for sc in scenarios]
    any(n == "effect" || endswith(n, "_effect") for n in snames) &&
        refuse("_effect is a reserved scenario suffix")
    refs = _references(reference, snames)
    # a fitted baseline is set on this build, so its scenarios run here
    ws = baseline === nothing && length(scenarios) > 1 ? _gc_workers() : Int[]
    token = (myid(), _MC_SPREAD_RUN[] += 1)
    cs = length(ws) < 2 ? nothing : _group_spread(ws, token, d, opts, scenarios)
    out = Dict{String,Any}()
    try
        mm = build_model(d, opts)
        set_silent(mm.m)
        # held or refitted on the unsolved build, every scenario checked before any run
        baseline === nothing || (scenarios = _group_baseline(baseline, mm, scenarios).scenarios)
        runs = cs === nothing ? nothing : _group_take(cs, token, d, opts, scenarios)
        for (i, (name, dyn)) in enumerate(scenarios)
            res = runs === nothing ? (i == 1 || reset_model!(mm); run_dynamics(mm, dyn)) :
                  _group_told(runs[i])
            resultsdir === nothing || layout == :combined ||
                write_results(resultsdir, name, res; format, frames)
            report === nothing || report(name, res)
            out[name] = res
        end
    finally
        cs === nothing || _group_drop(cs, token)
    end
    if resultsdir !== nothing && layout == :combined
        for k in frames
            # runs can differ in status columns
            df = reduce(vcat, [insertcols(getproperty(out[name], k), 1, :scenario => name)
                               for (name, _) in scenarios];
                        cols = k === :status ? :union : :setequal)
            _write_frame(resultsdir, String(k), df, format)
        end
    end
    if resultsdir !== nothing && !isempty(refs)
        eff = Dict{Tuple{String,Symbol},DataFrame}()
        for (name, ref) in refs, k in intersect((:agg, :regional, :skill), frames)
            e = insertcols!(compare_to_baseline(out[name], out[ref]; frame = k, ev_mismatch),
                            :reference => ref)
            layout == :combined ? (eff[(name, k)] = e) :
                _write_frame(resultsdir, "$(name)_effect_$(k)", e, format)
        end
        for k in intersect((:agg, :regional, :skill), frames)
            layout == :combined || break
            _write_frame(resultsdir, "effect_$(k)",
                reduce(vcat, [insertcols(eff[(n, k)], 1, :scenario => n) for (n, _) in refs]),
                format)
        end
    end
    return out
end

"The scenarios started on workers `ws` in contiguous chunks, one chunk per worker."
function _group_spread(ws, token, d, opts, scenarios)
    n = length(scenarios)
    b = round.(Int, range(0, n, length = min(length(ws), n) + 1))
    return [(; w = ws[j], ix = b[j]+1:b[j+1],
             f = remotecall(_group_runs, ws[j], token, d, opts, scenarios[b[j]+1:b[j+1]]))
            for j in 1:length(b)-1]
end

"Each scenario's run, error and logs as one build makes them; nothing where a worker fails."
function _group_take(cs, token, d, opts, scenarios)
    got(f) = try
        fetch(f)
    catch e
        e isa RemoteException || e isa ProcessExitedException || rethrow()
        nothing
    end
    runs, prev, w = Any[], nothing, 0
    for c in cs
        r = got(c.f)
        # a run starts where the one before it left the build: a chunk started elsewhere runs again
        if r !== nothing && prev !== nothing && !isequal(prev.s1, r.s0)
            r = got(remotecall(_group_runs, w, token, d, opts, scenarios[c.ix]))
        else
            w = c.w
        end
        r === nothing && return nothing
        append!(runs, r.runs)
        last(r.runs)[2] === nothing || break
        prev = r
    end
    return runs
end

"A worker's run as the run here returns it: its logs told, its error raised."
function _group_told((res, err, recs))
    _tell_logs(recs)
    err === nothing || throw(err)
    return res
end

"Drop the workers' builds once their runs are done."
function _group_drop(cs, token)
    foreach(c -> _quietly(wait, c.f), cs)
    foreach(w -> _quietly(remotecall_wait, _mc_spread_drop!, w, token), unique(c.w for c in cs))
end

"`scenario => reference` pairs: one name references every other scenario, a Dict names each."
function _references(reference, snames)
    reference === nothing && return Pair{String,String}[]
    pairs = reference isa AbstractDict ? [String(k) => String(v) for (k, v) in reference] :
            [n => String(reference) for n in snames if n != reference]
    for (n, ref) in pairs
        n in snames || refuse("$n is not a scenario of the group")
        ref in snames || refuse("reference $ref for $n is not in the group")
        n == ref && refuse("$n cannot reference itself")
    end
    return sort(pairs; by = p -> findfirst(==(p.first), snames))
end

"Whether a result's aggregate frame carries levels; a frame with no status says nothing."
_agg_level(r) = !hasproperty(r, :status) || isempty(r.status) ||
                !hasproperty(r.status, :units) || r.status.units[1] == "level"

"Per-period deviation of a scenario from the baseline, the deterministic `mc_effect`."
function compare_to_baseline(res, baseline; frame = COMPARE_TO_BASELINE_DEFAULTS.frame,
                             deviations = _devs(frame),
                             ev_mismatch = COMPARE_TO_BASELINE_DEFAULTS.ev_mismatch)
    frame in MC_VALUES.frame || refuse("unknown frame $(repr(frame)); pick from \
        $(join(repr.(MC_VALUES.frame), ", "))")
    frame !== :agg || all(_agg_level, (res, baseline)) ||
        refuse("agg_units normalises the aggregate frame by each run's own base, so a \
            deviation across runs is not a ratio of quantities; set agg_units = :level")
    r0, b0 = getproperty(res, frame), getproperty(baseline, frame)
    propertynames(r0) == propertynames(b0) || refuse("frames carry different columns")
    # ev weighs each run on its own preferences, so it compares only where they agree
    gap = :ev in propertynames(r0) ? _preference_gap(_preferences(r0), _preferences(b0),
                                                     _common_periods(r0, b0)) : String[]
    if _ev_mismatch(gap, "compare_to_baseline", ev_mismatch)
        r0, b0 = select(r0, Not(:ev)), select(b0, Not(:ev))
    end
    frame === :agg && return _deviate(r0, b0, deviations)
    kc = frame === :skill ? (:region, :skill) : (:region,)
    keys_of(df) = unique(collect(zip((df[!, c] for c in kc)...)))
    isempty(r0) && return insertcols!(_deviate(r0, b0, deviations), 2,
                                      (c => String[] for c in kc)...)
    keys_of(r0) == keys_of(b0) || refuse("effect needs the same keys in both frames")
    # region-major, one block per key, where the level frame is period-major
    return reduce(vcat, [_keyed!(_deviate(_pick(r0, g, kc), _pick(b0, g, kc), deviations), g, kc)
                         for g in keys_of(b0)])
end

"The last period both frames record."
_common_periods(a, b) = min(maximum(a.period; init = 0), maximum(b.period; init = 0))

function _deviate(r0, b0, deviations)
    n = min(nrow(r0), nrow(b0))
    r, b = r0[1:n, :], b0[1:n, :]
    r.period == b.period || error("periods do not align")
    out = DataFrame(period = r.period)
    for s in propertynames(r)
        s in (:period, :region, :skill) && continue
        dev = s in deviations
        out[!, _prefix(s, dev)] = dev ? r[!, s] .- b[!, s] :
            Float64[b[i, s] == 0 ? NaN : r[i, s] / b[i, s] - 1 for i in 1:n]
    end
    return out
end
