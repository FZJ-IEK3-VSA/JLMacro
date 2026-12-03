# Scenario driving. One build per ModelOptions group, reused across scenarios via reset_model!.

using Arrow, CSV, DataFrames

function _write_frame(dir, stem, df, format)
    format == :arrow ? Arrow.write(joinpath(dir, "$stem.arrow"), df; compress = :zstd) :
                       CSV.write(joinpath(dir, "$stem.csv"), df)
end

function write_results(dir, name, res; format = :arrow, frames = (:agg, :regional))
    for k in frames
        _write_frame(dir, "$(name)_$(k)", getproperty(res, k), format)
    end
end

"Write a `mc_bands`/`mc_effect` frame: aggregate, regional or by skill."
write_mc(dir, name, bands; format = :arrow, frame = :agg) =
    _write_frame(dir, frame === :regional ? "$(name)_mcreg" :
                      frame === :skill ? "$(name)_mcskill" : "$(name)_mc", bands, format)

"Run each `(name, dyn)` on one model built for `opts`, returning a `name => res` dictionary."
function run_group(d::MacroData, opts::ModelOptions, scenarios;
                   resultsdir = nothing, report = nothing, reference = nothing,
                   format = :arrow, frames = (:agg, :regional), layout = :scenario)
    format in (:arrow, :csv) || refuse("unknown format $format")
    layout in (:scenario, :combined) || refuse("unknown layout $layout")
    bad = setdiff(collect(frames), [:agg, :regional, :sectoral, :skill, :status])
    isempty(bad) || refuse("unknown frames $bad")
    snames = String[first(sc) for sc in scenarios]
    any(n == "effect" || endswith(n, "_effect") for n in snames) &&
        refuse("_effect is a reserved scenario suffix")
    refs = _references(reference, snames)
    mm = build_model(d, opts)
    set_silent(mm.m)
    out = Dict{String,Any}()
    for (i, (name, dyn)) in enumerate(scenarios)
        i == 1 || reset_model!(mm)
        res = run_dynamics(mm, dyn)
        resultsdir === nothing || layout == :combined ||
            write_results(resultsdir, name, res; format, frames)
        report === nothing || report(name, res)
        out[name] = res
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
            e = insertcols!(compare_to_baseline(out[name], out[ref]; frame = k),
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
function compare_to_baseline(res, baseline; frame = :agg, deviations = _devs(frame))
    frame in (:agg, :regional, :skill) || refuse("unknown frame $frame")
    frame !== :agg || all(_agg_level, (res, baseline)) ||
        refuse("agg_units normalises the aggregate frame by each run's own base, so a \
            deviation across runs is not a ratio of quantities; set agg_units = :level")
    r0, b0 = getproperty(res, frame), getproperty(baseline, frame)
    propertynames(r0) == propertynames(b0) || refuse("frames carry different columns")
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
