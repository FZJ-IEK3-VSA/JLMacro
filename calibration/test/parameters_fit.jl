@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

"Whether a and b hold equal values: structs field by field, containers element by element."
function opt_eq(a, b)
    a === b && return true
    typeof(a) == typeof(b) || return false
    a isa AbstractArray && return size(a) == size(b) && all(opt_eq(x, y) for (x, y) in zip(a, b))
    a isa AbstractDict && return keys(a) == keys(b) && all(opt_eq(a[k], b[k]) for k in keys(a))
    (a isa Function || !isstructtype(typeof(a)) || nfields(a) == 0) && return isequal(a, b)
    return all(opt_eq(getfield(a, i), getfield(b, i)) for i in 1:nfields(a))
end

"The refusal message of f, or nothing."
opt_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

@testset "the spec's defaults: the parameter file's values" begin
    sp = BaselineSpec(instruments = Instrument[], targets = Target[])
    @test PARAMETERS.baseline.fit_tol == FIT_TOL_DEFAULT == sp.tol
    @test SENSITIVITY_FACTOR_DEFAULT == PARAMETERS.baseline.sensitivity_factor == 10.0 ==
          sp.sensitivity_factor
    @test RATIO_DRIFT_DEFAULT == PARAMETERS.baseline.ratio_drift == 0.05 == sp.ratio_drift
    @test sp.uncertainty === :sensitivity && sp.sensitivity === :shift &&
          sp.sensitivity_shift == 1.0 && sp.shift_refit === :none
end

@testset "the calibration's options copied with changes: T(x; field = value), independent" begin
    ro = readout(:regional, :gdp; region = "R")
    ins = Instrument(driver = :phil, region = "R", breaks = [3], profile = :piecewise)
    tg = Target(readout = ro, periods = 2:3, values = [1.0, 1.1])
    w = Watch(ro; periods = 2:3)
    sp = BaselineSpec(instruments = [ins], targets = [tg], watch = [w])
    @test opt_eq(Instrument(ins), ins) && Instrument(ins; breaks = [2]).breaks == [2]
    @test Instrument(ins).breaks !== ins.breaks && Target(tg; sd = 0.1).sd == 0.1
    @test opt_eq(Watch(w), w) && Watch(w; label = "x").label == "x" && w.label === nothing
    s2 = BaselineSpec(sp; n_draws = 5)
    @test s2.n_draws == 5 && opt_eq(BaselineSpec(sp), sp) && s2.instruments !== sp.instruments
    @test opt_msg(() -> Target(tg; value = 1.0)) == "Target: no field value; give fields of \
        Target: readout, periods, values, sd, sd_kind, label, assumes"
end

"A copy of the parameter file with `block.key => value` edits, as its path."
function pm_file(edits::Pair...)
    p = JSON.parsefile(PARAMETERS_FILE; dicttype = Dict{String,Any})
    for (k, v) in edits
        b, key = split(k, ".")
        p[b][key] = v
    end
    path = joinpath(mktempdir(), "parameters.json")
    JSON.json(path, p)
    return path
end

"The source lines that set a constant from the parameter file, parsed."
const PM_DEFS = [Meta.parse(l) for p in [joinpath.(ROOT, "src", collect(SRC_FILES));
                                          filter(endswith(".jl"), readdir(joinpath(ROOT,
                                              "calibration", "src"); join = true))]
                 for l in eachline(p) if occursin(r"^const \w+ = .*\bPARAMETERS\.", l)]

"Set PARAMETERS to p and evaluate again each constant read from it whose value changes."
function pm_set!(p)
    Core.eval(JLMacro, :(const PARAMETERS = $p))
    for d in PM_DEFS
        # each constant lives in its module: the package's or the calibration's
        name = d.args[1].args[1]
        m = isdefined(JLMacro, name) ? JLMacro : JLMacroCalibration
        v = Core.eval(m, d.args[1].args[2])
        isequal(v, Base.invokelatest(getglobal, m, name)) || Core.eval(m, :(const $name = $v))
    end
end

"f(args...; kw...) under the constants the parameter file at `path` sets, then the package's."
function with_parameters(f, path, args...; kw...)
    old = PARAMETERS
    pm_set!(load_parameters(path))
    try
        return Base.invokelatest(f, args...; kw...)
    finally
        pm_set!(old)
    end
end

# the tunable numbers of the calibration: key and its value as the code held it before the file
const PM_BASELINE = (hard_sd = 1e-6, held_hard_sd = 1e-4, sensitivity_shift = 1.0,
                     kink_bounds = 3, noise_band = 10.0, noise_scales = (0.8, 0.9, 1.1, 1.2),
                     n_draws = 1000, draws_run = 20, draw_sweeps = 20, draw_accept_floor = 0.05,
                     draw_width_factor = 2.0, draw_min_runs = 10, draw_rounding = 1e-12,
                     draw_correct_steps = 10, history_sd_floor = 1e-3,
                     history_period_tol = 1e-9, structural_sd = 1e-3,
                     structural_prior_sd = 1.0, forward_depreciation = 0.06,
                     forward_prior_sd = 1.0, forward_segment_prior_sd = 1e6,
                     worker_memory = 4.4e9, parent_memory = 2e9, anchor_rounding = 1e-11,
                     history_origin_tol = 1e-6, base_replaces = 3)

@testset "the calibration's tunable numbers: the constants read from the file" begin
    # the file's values and its refusals by key are asserted with the model
    for (k, v) in pairs(PM_BASELINE)
        u = uppercase(string(k))
        c = getglobal(Main, Symbol(isdefined(Main, Symbol(u)) ? u : u * "_DEFAULT"))
        @test c === v && isequal(collect(PARAMETERS.baseline[k]), collect(v))
    end
    sp = BaselineSpec(instruments = Instrument[], targets = Target[])
    @test (sp.hard_sd, sp.sensitivity_shift, sp.n_draws, sp.draws_run, sp.draw_sweeps) ==
          (1e-6, 1.0, 1000, 20, 20)
end

@testset "a key changed in the parameter file changes what the calibration does" begin
    # library functions called afresh: a caller compiled before inlines the old constants
    no = (instruments = Instrument[], targets = Target[])
    sp = with_parameters(BaselineSpec, pm_file("baseline.n_draws" => 7,
                                               "baseline.hard_sd" => 1e-5); no...)
    @test (sp.n_draws, sp.hard_sd) == (7, 1e-5)
    # the base replaced at most base_replaces times
    read() = BASE_REPLACES
    @test with_parameters(read, pm_file("baseline.base_replaces" => 1)) == 1
    @test read() == 3
    # watch bands compared from draw_min_runs usable runs
    n, pr = 10, (0.05, 0.5, 0.95)
    w = ((; watch = (; name = ["a"])), [1.0], ones(1, n), ones(1, n), ones(1, n), pr)
    @test only(_bu_watch(w...).compared)
    @test !only(with_parameters(_bu_watch, pm_file("baseline.draw_min_runs" => n + 1),
                                w...).compared)
    # a later table between two periods, within history_period_tol of one
    @test startswith(opt_msg(() -> _hs_period("p: ", 10, 3)),
                     "p: years = 10 at period = 3 years a period puts")
    @test with_parameters(_hs_period, pm_file("baseline.history_period_tol" => 0.4),
                          "p: ", 10, 3) == 4
    # a segment prior sd away from the default, with no segments to price
    fc = ([], [], nothing, nothing, nothing, 2:3, 5.0)
    @test startswith(opt_msg(() -> _fc_segments!(fc...)),
                     "forward_calibration: segment_prior_sd sets the prior")
    @test with_parameters(_fc_segments!, pm_file("baseline.forward_segment_prior_sd" => 5.0),
                          fc...) === nothing
    # four run bounds switching at once: past kink_bounds by default
    c0 = (; ds = (; spec = (; max_iter = 30)))
    tg0 = DataFrame(name = String[], exact = Bool[], met = Bool[], miss_sd = Float64[])
    k4 = DataFrame(parameter = "a", period = 2, variable = ["cap:output[$v]" for v in 'P':'S'],
                   bound = :upper, side = :one_sided, jump = 1.0)
    kb = (c0, :max_iter, (16, false, k4), tg0, String[], String[], String[], DataFrame())
    @test endswith(only(last.(_bf_shortfalls(kb...))),
                   "past KINK_BOUNDS = 3 surfaces switching at once only the bounds' slack \
                    rows certify a kink, by its active set, not the columns")
    @test endswith(only(last.(with_parameters(_bf_shortfalls,
                                              pm_file("baseline.kink_bounds" => 4), kb...))),
                   "fit with that bound away")
    # a column's noise near noise_tol: one stencil and the further samples', each three runs
    k = Ref(0)
    ev(j, h) = (k[] += 1; (FitEval([j * h + (j == 1 && h == 1e-4 ? 5e-8 : 0.0)], true, nothing,
                                   ""), abs(j * h)))
    nz = (ev, [0.0], e -> true, 1e-4, [1.0], [1.0])
    _fd_noise(nz...; tol = 1e-3)
    @test k[] == 15
    k[] = 0
    with_parameters(_fd_noise, pm_file("baseline.noise_scales" => [0.9, 1.1]), nz...; tol = 1e-3)
    @test k[] == 9
    # workers sized from free memory and the memory a worker takes
    @test nprocs() == 1
    wk(m) = with_parameters(_dv_count, pm_file("baseline.worker_memory" => m,
                                               "baseline.parent_memory" => 0), 0)
    @test wk(1e300) == 1 && wk(1.0) == Sys.CPU_THREADS
    # the package's own values back
    now(k) = Base.invokelatest(getglobal, Main, k)
    @test all(d -> now(d.args[1].args[1]) === Core.eval(Main, d.args[1].args[2]), PM_DEFS)
    @test now(:PARAMETERS) === PARAMETERS && now(:N_DRAWS_DEFAULT) == 1000 &&
          now(:NOISE_SCALES) === (0.8, 0.9, 1.1, 1.2) && now(:HISTORY_PERIOD_TOL) == 1e-9
end

"The docstring of each documented field of T."
function field_docs(T)
    mod = parentmodule(T)
    m = get(Docs.meta(mod), Docs.Binding(mod, nameof(T)), nothing)
    m === nothing && return Dict{Symbol,Any}()
    return merge(Dict{Symbol,Any}(), (get(d.data, :fields, Dict()) for d in values(m.docs))...)
end

@testset "each field of the calibration's spec and result structs has a docstring" begin
    for T in (Instrument, Target, Watch, BaselineSpec, HistoryVector)
        d = field_docs(T)
        @test isempty([f for f in fieldnames(T) if isempty(strip(string(get(d, f, ""))))])
    end
end

"The calibration's descriptions read from `path`, as the calibration reads its file."
cal_descriptions(path = CALIBRATION_OPTIONS_FILE) = load_option_descriptions(path;
    types = (_CALIBRATION_FILE_TYPES..., _CALIBRATION_DOC_TYPES...),
    functions = first.(_CALIBRATION_FUNCTIONS))

@testset "option_help of the calibration's structs: from calibration/options.json" begin
    # the model's and the calibration's together; the model's entries are asserted with it
    all_types = (OPTION_FILE_TYPES..., OPTION_DOC_TYPES...)
    @test length(all_types) == 15
    cal_types = (_CALIBRATION_FILE_TYPES..., _CALIBRATION_DOC_TYPES...)
    @test issubset(cal_types, all_types) && issubset(MODEL_OPTION_TYPES, all_types)
    for T in cal_types
        h = option_help(T)
        @test h.field == collect(fieldnames(Base.unwrap_unionall(T)))
        @test isempty(h.field[isempty.(strip.(h.description))])
    end
    raw = JSON.parsefile(CALIBRATION_OPTIONS_FILE)
    named = [nameof.(_CALIBRATION_FILE_TYPES)..., nameof.(first.(_CALIBRATION_FUNCTIONS))...]
    @test issubset(string.(named), keys(raw))
    @test issubset(keys(raw), string.([named; nameof.(_CALIBRATION_DOC_TYPES)...]))
    for T in _CALIBRATION_FILE_TYPES
        @test sort(collect(keys(raw[string(nameof(T))]))) == sort(collect(string.(fieldnames(T))))
        @test option_help(T).description == [raw[string(nameof(T))][string(f)]
                                              for f in fieldnames(T)]
    end
    # a docstring struct's entry adds to the docstrings of the fields it names
    for T in _CALIBRATION_DOC_TYPES
        d, more = field_docs(T), get(raw, string(nameof(T)), Dict{String,Any}())
        @test issubset(keys(more), string.(fieldnames(T)))
        @test option_help(T).description == [strip(string(d[f])) *
                                              (haskey(more, string(f)) ? " " * more[string(f)] : "")
                                              for f in fieldnames(T)]
    end
    @test endswith(option_help(BaselineSpec, :engine).description, "Every instrument segment \
        must end at a target date.")
    @test startswith(option_help(BaselineSpec, :engine).description, ":joint fits every \
        instrument at once; :sequential block by block between target dates. A block is")
    @test option_help(BaselineSpec, :tol).default == FIT_TOL_DEFAULT
    @test option_help(Instrument, :profile).default === :trend
    @test option_help(Target, :sd_kind).default === :absolute
    @test all(ismissing, (option_help(BaselineSpec, :instruments).default,
                          option_help(Target, :readout).default,
                          option_help(ScenarioBaseline, :scenario).default))
    for T in _CALIBRATION_FILE_TYPES
        R = Base.unwrap_unionall(T)
        bare = [f for f in fieldnames(R) if fieldtype(R, f) !== Any &&
                typeintersect(fieldtype(R, f), Symbol) !== Union{} &&
                ismissing(option_help(T, f).values)]
        @test isempty(bare)
    end
    @test option_help(Instrument, :driver).values == collect(keys(BASELINE_DRIVERS))
    @test option_help(Instrument, :prior_weights).values == [:unit, :value, :value_added]
    @test option_help(BaselineSpec, :targets).default_text == "(given)"
    @test option_help(ScenarioBaseline, :draw).values == collect(BASELINE_VALUES.draw_baseline)
    @test option_help(BaselineSpec, :engine).values == [:joint, :sequential]
    @test option_help(Instrument, :inert).values == collect(BASELINE_VALUES.inert)
    off = [(nameof(T), r.field) for T in cal_types for r in eachrow(option_help(T))
           if r.default isa Symbol && !ismissing(r.values) && !(r.default in r.values)]
    @test isempty(off)
    @test option_help(HistoryVector{Float64}).field == [:items, :table]
    @test_throws "option_help describes ModelOptions, DynOptions" option_help(Int)
    function edited(f!)
        p = JSON.parsefile(CALIBRATION_OPTIONS_FILE; dicttype = Dict{String,Any})
        f!(p)
        path = joinpath(mktempdir(), "options.json")
        JSON.json(path, p)
        return path
    end
    @test merge(load_option_descriptions(), cal_descriptions()) == OPTION_DESCRIPTIONS
    @test_throws "options.BaselineSpec: BaselineSpec has no field engin" (
        cal_descriptions(edited(p -> p["BaselineSpec"]["engin"] = "a")))
    @test cal_descriptions(edited(p -> delete!(p, "BaselineSpec")))[BaselineSpec] ==
          Dict{Symbol,String}()
    @test_throws "options: missing ScenarioBaseline" cal_descriptions(
        edited(p -> delete!(p, "ScenarioBaseline")))
end

"The keywords whose default the lowered body of `m` reads from the global `tab` by name."
function kw_read_from(m, tab)
    ids = Set{String}()
    out = Symbol[]
    for l in split(string(Base.uncompressed_ir(m)), "\n")
        a = match(Regex("(%\\d+)\\s+= (\\w+\\.)*" * string(tab) * "\$"), l)
        a === nothing || push!(ids, a[1])
        g = match(r"getproperty\((%\d+), :(\w+)\)", l)
        g === nothing || g[1] in ids && push!(out, Symbol(g[2]))
    end
    return out
end

@testset "option_help of the calibration's keyword functions: complete, tables read" begin
    raw = JSON.parsefile(CALIBRATION_OPTIONS_FILE)
    tabname(t) = only(n for n in names(@__MODULE__; all = true, imported = true)
                      if endswith(string(n), "_DEFAULTS") && isdefined(@__MODULE__, n) &&
                         getfield(@__MODULE__, n) === t)
    # the model's functions, then the calibration's
    @test first.(OPTION_FUNCTIONS) ==
          [MODEL_OPTION_FUNCTIONS..., first.(_CALIBRATION_FUNCTIONS)...]
    for (f, (dflt, vt)) in _CALIBRATION_FUNCTIONS
        n = string(nameof(f))
        h = option_help(f)
        ks = first(_help_keywords(f))
        @test h.field == ks
        @test sort(collect(keys(raw[n]))) == sort(string.(ks))
        @test h.description == [raw[n][string(k)] for k in ks]
        # each table entry is shown as the default and read by the signature
        @test all(isequal(dflt[k], h.default[i]) for (i, k) in enumerate(ks) if haskey(dflt, k))
        @test all(ismissing(h.default[i]) && h.default_text[i] == ""
                  for (i, k) in enumerate(ks) if !haskey(dflt, k))
        ms = [m for m in methods(f) if !isempty(Base.kwarg_decl(m)) &&
              Base.kwarg_decl(m) != [Symbol("...")]]
        tab = tabname(dflt)
        for m in ms
            @test issubset(intersect(ks, keys(dflt)), kw_read_from(m, tab))
        end
        vt === nothing && continue
        @test all(h.values[i] == collect(Symbol, vt[k]) for (i, k) in enumerate(ks)
                  if haskey(vt, k))
        @test all(ismissing(h.values[i]) for (i, k) in enumerate(ks) if !haskey(vt, k))
        @test all(r -> !(r.default isa Symbol) || ismissing(r.values) || r.default in r.values,
                  eachrow(h))
    end
    # each table names only keywords of the functions that read it, of either part
    for i in 1:2, t in unique(getindex.(last.(_CALIBRATION_FUNCTIONS), i))
        t === nothing && continue
        fs = [f for (f, v) in OPTION_FUNCTIONS if v[i] === t]
        @test issubset(keys(t), union((first(_help_keywords(f)) for f in fs)...))
    end
    @test option_help(hindcast, :hold_out).default_text == ""
    @test ismissing(option_help(fit_baseline, :license).default)
    @test option_help(structural, :kw).description == raw["structural"]["kw"]
    @test option_help(forward_options, :carbon_levy).values == [:auto, FC_LEVY...]
    @test option_help(targets_from_data, :level).values == [:auto, :regional, :aggregate]
    @test_throws "options.mc_drift: missing keyword probs" cal_descriptions(
        let p = tempname() * ".json", x = JSON.parsefile(CALIBRATION_OPTIONS_FILE)
            delete!(x["mc_drift"], "probs")
            write(p, JSON.json(x))
            p
        end)
    # with the calibration loaded, a refusal lists its functions after the model's
    @test_throws "option_help describes the keywords of load_data, run_scenarios, " *
                 "run_montecarlo, mc_bands" option_help(print)
    @test_throws "readout_final_share, fit_baseline, hindcast, prior_from_fit" option_help(print)
    @test_throws "mc_drift; print is none of them, give one of those" option_help(print)
end

@testset "keyword symbols refused by the tables the calibration's checks read" begin
    msg(f) = try
        f(); ""
    catch e
        e isa Refusal || rethrow()
        e.msg
    end
    ov = FORWARD_OPTIONS_VALUES
    for k in keys(ov)
        @test msg(() -> forward_options(; (k => :x,)...)) == "forward_options: unknown $k :x; " *
                                                            "pick from $(join(repr.(ov[k]), ", "))"
    end
end

@testset "calibration/bootstrap.jl loads the calibration from a project that does not hold it" begin
    mktempdir() do dir
        p = filter(l -> !occursin(r"^(name|uuid|version) = ", l),
                   readlines(joinpath(ROOT, "Project.toml")))
        write(joinpath(dir, "Project.toml"), join(p, "\n"))
        m = replace(read(joinpath(ROOT, "Manifest.toml"), String),
                    r"\[\[deps\.JLMacro\]\]\n(.+\n)+\n" => "",
                    "path = \"..\"" => "path = \"$(dirname(ROOT))\"",
                    "path = \"../" => "path = \"$(dirname(ROOT))/")
        write(joinpath(dir, "Manifest.toml"), m)
        boot = joinpath(ROOT, "calibration", "bootstrap.jl")
        code = "include($(repr(boot))); " *
               "print(pathof(JLMacroCalibration), '|', fit_baseline isa Function)"
        out = read(`$(Base.julia_cmd()) --project=$dir -e $code`, String)
        @test out == joinpath(ROOT, "calibration", "src", "JLMacroCalibration.jl") * "|true"
    end
end
