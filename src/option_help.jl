# Field reference of the option, spec, result and dataset structs: option_help.

const OPTIONS_FILE = joinpath(dirname(@__DIR__), "data", "options.json")

# described in data/options.json, and by their field docstrings; the calibration adds its own
const OPTION_FILE_TYPES = Any[ModelOptions, DynOptions, LabourClosure, ExternalClosure]
const OPTION_DOC_TYPES = Any[EtsSegment, MCSpec, MCScenario, Readout, MacroData]
# functions the file describes: the defaults their signatures read, the symbols their checks read
const OPTION_FUNCTIONS = Any[
    load_data => (LOAD_DEFAULTS, nothing),
    run_scenarios => (RUN_SCENARIOS_DEFAULTS, RUN_SCENARIOS_VALUES),
    run_montecarlo => (RUN_SCENARIOS_DEFAULTS, RUN_SCENARIOS_VALUES),
    mc_bands => (MC_BANDS_DEFAULTS, MC_VALUES), mc_effect => (MC_EFFECT_DEFAULTS, MC_VALUES),
    mc_sectoral => (MC_SECTORAL_DEFAULTS, MC_VALUES),
    elasticity_bands => (ELASTICITY_BANDS_DEFAULTS, ELASTICITY_BANDS_VALUES),
    compare_to_baseline => (COMPARE_TO_BASELINE_DEFAULTS, MC_VALUES),
    run_group => (RUN_GROUP_DEFAULTS, RUN_GROUP_VALUES),
    write_results => (WRITE_RESULTS_DEFAULTS, WRITE_VALUES),
    write_mc => (WRITE_MC_DEFAULTS, WRITE_VALUES), retax => (RETAX_DEFAULTS, RETAX_VALUES),
    check_growth => (CHECK_GROWTH_DEFAULTS, GROWTH_FRAME_VALUES),
    growth_frame => (GROWTH_FRAME_DEFAULTS, GROWTH_FRAME_VALUES),
    run_dynamics => (RUN_DYNAMICS_DEFAULTS, (;)),
    (f => (READOUT_DEFAULTS, READOUT_VALUES) for f in (readout, readout_sum, readout_ratio,
        readout_share, readout_index, readout_price, readout_household_share,
        readout_final_share))...,
]
# what data/options.json describes: the model's own, before the calibration adds its own
const MODEL_OPTION_TYPES = (OPTION_FILE_TYPES..., OPTION_DOC_TYPES...)
const MODEL_OPTION_FUNCTIONS = Tuple(first.(OPTION_FUNCTIONS))

"The keywords of `f` in their order, a slurp as `kw`, and their declared types."
function _help_keywords(f)
    ms = [m for m in methods(f) if !isempty(Base.kwarg_decl(m)) &&
          Base.kwarg_decl(m) != [Symbol("...")]]
    isempty(ms) && error("$f takes no keyword")
    ks = Base.kwarg_decl(first(ms))
    all(m -> Base.kwarg_decl(m) == ks, ms) ||
        error("$f declares its keywords differently by method")
    ts = only(methods(Base.bodyfunction(first(ms)))).sig.parameters
    name(k) = endswith(string(k), "...") ? Symbol(chop(string(k); tail = 3)) : k
    return name.(ks), Dict(name(k) => ts[i + 1] for (i, k) in enumerate(ks))
end

"Read `path`: a description per field or keyword of `types` and `functions`."
function load_option_descriptions(path::AbstractString = OPTIONS_FILE;
                                  types = MODEL_OPTION_TYPES,
                                  functions = MODEL_OPTION_FUNCTIONS)
    x = JSON.parsefile(path)
    x isa AbstractDict || error("options: expected an object, got $(typeof(x))")
    tn = Dict{String,Any}(string(nameof(T)) => T for T in types)
    for f in functions
        tn[string(nameof(f))] = f
    end
    extra = sort!(collect(setdiff(keys(x), keys(tn))))
    isempty(extra) || error("options: $(join(extra, ", ")) is no struct or function the file \
        describes; give $(join(sort!(collect(keys(tn))), ", "))")
    out = Dict{Any,Dict{Symbol,String}}()
    for (n, T) in tn
        doc, fn = T in OPTION_DOC_TYPES, T isa Function
        haskey(x, n) || doc || error("options: missing $n")
        e = get(x, n, Dict{String,Any}())
        e isa AbstractDict || error("options.$n: expected an object, got $(typeof(e))")
        what, fs = fn ? ("keyword", first(_help_keywords(T))) : ("field", fieldnames(T))
        stale = sort!(collect(setdiff(keys(e), string.(fs))))
        isempty(stale) || error("options.$n: $n has no $what $(join(stale, ", "))")
        for f in fs
            haskey(e, string(f)) || doc || error("options.$n: missing $what $f")
            v = get(e, string(f), "-")
            v isa String && !isempty(strip(v)) ||
                error("options.$n.$f: give a non-empty description")
        end
        out[T] = Dict(Symbol(k) => v for (k, v) in e)
    end
    return out
end

const OPTION_DESCRIPTIONS = load_option_descriptions()

# the table each checked symbol field is validated against, where its name does not tell
const _HELP_VALUE_TABLES = Dict{Symbol,Any}(
    :LabourClosure => (deflator = () -> OPTION_VALUES.labour_deflator,
                       labour_axis = () -> OPTION_VALUES.labour_axis,
                       ur0_missing = () -> OPTION_VALUES.ur0_missing,
                       wedge = () -> OPTION_VALUES.labour_wedge,
                       floor_lag = () -> OPTION_VALUES.labour_floor_lag,
                       ur0 = () -> OPTION_VALUES.ur0),
    :ExternalClosure => (balance = () -> OPTION_VALUES.external_balance,
                         numeraire = () -> OPTION_VALUES.external_numeraire,
                         scope = () -> OPTION_VALUES.external_scope,
                         target = () -> OPTION_VALUES.external_target,
                         incidence = () -> OPTION_VALUES.external_incidence,
                         financing = () -> OPTION_VALUES.external_financing),
    :MCSpec => (tax_floor = () -> OPTION_VALUES.tax_floor,
                armington_band = () -> OPTION_VALUES.armington_band,
                measure = () -> OPTION_VALUES.measure,
                tc_form = () -> OPTION_VALUES.fiscal_tax_form,
                profit = () -> OPTION_VALUES.profit),
    :Readout => (frame = () -> READOUT_FRAMES,
                 deflator = () -> sort!(collect(keys(READOUT_DEFLATORS)))),
    :MacroData => (portfolio_income = () -> OPTION_VALUES.portfolio_income,
                   income_floor = () -> keys(INCOME_FLOOR_SAVING)),
    :load_data => (portfolio_income = () -> (:auto, OPTION_VALUES.portfolio_income...),
                   income_floor = () -> keys(INCOME_FLOOR_SAVING)),
)

"The admissible symbols of field `f` of `T`, from the table its check reads, or missing."
function _help_values(T, f)
    n, R = nameof(T), Base.unwrap_unionall(T)
    typeintersect(fieldtype(R, f), Symbol) === Union{} && return missing
    if n in (:ModelOptions, :DynOptions)
        e = Symbol(f, :_entry)
        haskey(OPTION_VALUES, f) || return missing
        return collect(Symbol, (OPTION_VALUES[f]..., get(OPTION_VALUES, e, ())...))
    end
    tab = get(get(_HELP_VALUE_TABLES, n, (;)), f, nothing)
    return tab === nothing ? missing : collect(Symbol, tab())
end

# by struct name, `ro -> (value, fields given)` for a struct with fields to give
const _HELP_SAMPLES = Dict{Symbol,Function}()

"A value of `T` built with every default, and the fields it had to be given."
function _help_sample(T)
    ro() = readout(res -> Float64[], "readout")
    n = nameof(T)
    n in (:ModelOptions, :DynOptions, :LabourClosure, :ExternalClosure, :MCSpec) &&
        return T(), ()
    n === :MCScenario && return MCScenario(name = ""), (:name,)
    n === :EtsSegment && return EtsSegment("segment"), (:name,)
    haskey(_HELP_SAMPLES, n) && return _HELP_SAMPLES[n](ro)
    return nothing, fieldnames(T)
end

"The field docstrings of `T`, by field."
function _help_docs(T)
    mod = parentmodule(T)
    m = get(Docs.meta(mod), Docs.Binding(mod, nameof(T)), nothing)
    m === nothing && return Dict{Symbol,Any}()
    return merge(Dict{Symbol,Any}(), (get(d.data, :fields, Dict()) for d in values(m.docs))...)
end

"How a default reads: its source text; a function as such; `(given)` where it has none."
_help_text(v) = ismissing(v) ? "(given)" : v isa Function ? "function" : repr(v)

"Fields of struct `T`: field, type, default and its text, admissible values, description."
function option_help(T::Type)
    U = Base.typename(T).wrapper
    known = (OPTION_FILE_TYPES..., OPTION_DOC_TYPES...)
    U in known || refuse("option_help describes $(join(nameof.(known), ", ")) and \
        $(join(nameof.(first.(OPTION_FUNCTIONS)), ", ")); $T is none of them, give one of those")
    R = Base.unwrap_unionall(U)
    file = OPTION_DESCRIPTIONS[U]
    docs = U in OPTION_DOC_TYPES ? _help_docs(U) : file
    x, given = _help_sample(U)
    fs = collect(fieldnames(R))
    more(f) = haskey(file, f) && U in OPTION_DOC_TYPES ? " " * file[f] : ""
    desc = [strip(string(get(docs, f, ""))) * more(f) for f in fs]
    gap = fs[isempty.(desc)]
    isempty(gap) || error("$(nameof(U)) carries no description of $(join(gap, ", "))")
    dv = Any[f in given ? missing : getfield(x, f) for f in fs]
    return DataFrame(field = fs, type = [string(fieldtype(R, f)) for f in fs], default = dv,
                     default_text = _help_text.(dv), values = [_help_values(U, f) for f in fs],
                     description = String.(desc))
end

"Keywords of function `f` as rows of a struct's fields: from the file and its defaults' table."
function option_help(f::Function)
    i = findfirst(x -> first(x) === f, OPTION_FUNCTIONS)
    i === nothing && refuse("option_help describes the keywords of \
        $(join(nameof.(first.(OPTION_FUNCTIONS)), ", ")); $f is none of them, give one of those")
    (dflt, vt), ds = last(OPTION_FUNCTIONS[i]), OPTION_DESCRIPTIONS[f]
    ks, ts = _help_keywords(f)
    tab = get(_HELP_VALUE_TABLES, nameof(f), (;))
    function vals(k)
        vt === nothing || return haskey(vt, k) ? collect(Symbol, vt[k]) : missing
        haskey(tab, k) && return collect(Symbol, tab[k]())
        typeintersect(ts[k], Symbol) === Union{} && return missing
        return haskey(OPTION_VALUES, k) ? collect(Symbol, OPTION_VALUES[k]) : missing
    end
    # a keyword with no fixed default: required, read from the environment or from an argument
    dv = Any[get(dflt, k, missing) for k in ks]
    return DataFrame(field = ks, type = [string(ts[k]) for k in ks], default = dv,
                     default_text = [ismissing(v) ? "" : _help_text(v) for v in dv],
                     values = [vals(k) for k in ks], description = [ds[k] for k in ks])
end

"The row of `field` in `option_help(T)`, or of keyword `field` in `option_help(f)`."
function option_help(T::Union{Type,Function}, field::Symbol)
    df = option_help(T)
    i = findfirst(==(field), df.field)
    if i === nothing
        what = T isa Function ? "keyword" : "field"
        near = [f for f in df.field if occursin(lowercase(string(field)), string(f))]
        refuse("option_help: $(nameof(T)) has no $what $field; " *
               (isempty(near) ? "" : "near it: $(join(near, ", ")); ") *
               "option_help($(nameof(T))) lists its $(what)s")
    end
    return df[i, :]
end
option_help(T::Union{Type,Function}, field::AbstractString) = option_help(T, Symbol(field))
