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

@testset "the parameter file is read against its schema" begin
    function edited(f!)
        p = JSON.parsefile(PARAMETERS_FILE; dicttype = Dict{String,Any})
        f!(p)
        path = joinpath(mktempdir(), "parameters.json")
        JSON.json(path, p)
        return path
    end
    @test_throws "missing key frisch" load_parameters(edited(
        p -> delete!(p["household"], "frisch")))
    @test_throws ErrorException("parameters.household: unknown keys frisk") load_parameters(
        edited(p -> p["household"]["frisk"] = -3.0))
    @test_throws "expected Float64, got Bool" load_parameters(
        edited(p -> p["household"]["frisch"] = true))
    @test_throws "expected Int64, got Float64" load_parameters(
        edited(p -> p["run"]["n_periods"] = 20.0))
    @test_throws "missing key resolution_margin" load_parameters(edited(
        p -> delete!(p["baseline"], "resolution_margin")))
    @test_throws "expected Int64, got Float64" load_parameters(
        edited(p -> p["baseline"]["fit_max_iter"] = 30.0))
    # the spec's own defaults are asserted with the calibration
    @test PARAMETERS.baseline.fit_tol == FIT_TOL_DEFAULT
    @test_throws "missing key units_margin" load_parameters(edited(
        p -> delete!(p["run"], "units_margin")))
    @test_throws "expected Float64, got Bool" load_parameters(
        edited(p -> p["run"]["scaled_value_min"] = true))
    @test UNITS_MARGIN == PARAMETERS.run.units_margin == 4.0
    @test SCALED_VALUE_MIN == PARAMETERS.run.scaled_value_min == 100.0
    @test ZERO_NEAR == PARAMETERS.run.zero_near == 0.1
    @test CAP_SHUT == PARAMETERS.run.cap_shut == 1e-8
    @test FIT_POLISH_GAIN == PARAMETERS.baseline.fit_polish_gain == 2.0
    @test_throws "missing key fit_polish_gain" load_parameters(edited(
        p -> delete!(p["baseline"], "fit_polish_gain")))
    @test SENSITIVITY_FACTOR_DEFAULT == PARAMETERS.baseline.sensitivity_factor == 10.0
    @test RATIO_DRIFT_DEFAULT == PARAMETERS.baseline.ratio_drift == 0.05
    @test_throws "missing key sensitivity_factor" load_parameters(edited(
        p -> delete!(p["baseline"], "sensitivity_factor")))
    @test WEAK_SHARE == PARAMETERS.baseline.weak_share == 0.5
    @test_throws "missing key weak_share" load_parameters(edited(
        p -> delete!(p["baseline"], "weak_share")))
    @test SHIFT_HALVINGS == PARAMETERS.baseline.shift_halvings == 4
    @test SLOPE_NOISE_SDS == PARAMETERS.baseline.slope_noise_sds == 3.0
    @test_throws "missing key shift_halvings" load_parameters(edited(
        p -> delete!(p["baseline"], "shift_halvings")))
    @test_throws "missing key ratio_drift" load_parameters(edited(
        p -> delete!(p["baseline"], "ratio_drift")))
    @test_throws "lower-case" load_parameters(
        edited(p -> p["klems"]["energy_exclude"] = ["Biogas"]))
end

@testset "options copied with changes: T(x; field = value), independent of x" begin
    seg = EtsSegment("power"; sectors = ["s1"])
    mo = ModelOptions(skills = true, carbon = :ets, ets_segments = [seg],
                      tariff = Dict(("g", "R") => 0.1), labour = phillips_real())
    dy = DynOptions(n_periods = 4, sector_accounts = true, energy_goods = ["e"],
                    closure = Dict("R" => :fixed), carbon_price = (s, t) -> 0.1 * t)
    # no change: equal field by field, the keyword constructor's own values
    @test opt_eq(ModelOptions(mo), mo) && opt_eq(DynOptions(dy), dy)
    @test opt_eq(ModelOptions(ModelOptions()), ModelOptions()) &&
          opt_eq(DynOptions(DynOptions()), DynOptions())
    @test EtsSegment(seg) == seg && EtsSegment(seg; households = ["R"]).households == ["R"]
    # a change: as the keyword constructor builds it from the same fields
    m2 = ModelOptions(mo; carbon = :tax)
    @test m2.carbon === :tax && mo.carbon === :ets &&
          opt_eq(m2, ModelOptions(; (f => getfield(mo, f) for f in fieldnames(ModelOptions))...,
                                  carbon = :tax))
    f = (s, t) -> 0.2
    d2 = DynOptions(dy; carbon_price = f, n_periods = 6)
    @test d2.carbon_price === f && d2.n_periods == 6 && dy.n_periods == 4 && d2.sector_accounts
    # independent: containers and mutable fields copied, functions shared
    c = ModelOptions(mo)
    @test c.labour !== mo.labour && c.tariff !== mo.tariff && c.ets_segments !== mo.ets_segments
    c.labour.beta = 9.0
    push!(c.ets_segments, EtsSegment("other"))
    c.tariff[("h", "R")] = 0.2
    @test mo.labour.beta == phillips_real().beta && length(mo.ets_segments) == 1 &&
          length(mo.tariff) == 1
    e = DynOptions(dy)
    @test e.carbon_price === dy.carbon_price && e.energy_goods !== dy.energy_goods &&
          e.closure !== dy.closure
    # the keyword constructor's checks and conversions, the same
    @test_throws InexactError DynOptions(n_periods = 4.5)
    @test_throws InexactError DynOptions(dy; n_periods = 4.5)
    @test_throws MethodError ModelOptions(mo; skills = "yes")
    @test LabourClosure(mo.labour; alpha = 1).alpha === 1.0 &&
          ExternalClosure(mo.external; incidence = 1).incidence === 1.0
    # an unknown field is refused, naming the fields
    m = opt_msg(() -> DynOptions(dy; carbon_prise = f))
    @test startswith(m, "DynOptions: no field carbon_prise; give fields of DynOptions: \
        n_periods, rho1, ") && endswith(m, ", baseline_paths")
    @test opt_msg(() -> ModelOptions(mo; carbon = :tax, skils = true, labor = 1)) ==
          "ModelOptions: no field skils, labor; give fields of ModelOptions: \
          $(join(fieldnames(ModelOptions), ", "))"
    # Monte Carlo's options, nested options copied with them
    sc = MCScenario(name = "a", opts = mo, dyn = dy, spec = MCSpec(dyn = x -> x))
    s3 = MCScenario(sc; ndraws = 3)
    @test s3.ndraws == 3 && sc.ndraws == 1 && opt_eq(MCScenario(sc), sc)
    @test s3.opts.labour !== mo.labour && s3.spec.dyn === sc.spec.dyn
    @test opt_eq(MCSpec(sc.spec; measure = :draw), MCSpec(dyn = sc.spec.dyn, measure = :draw))
    # the internal form shares what it does not replace
    @test _with(dy; n_periods = 6).energy_goods === dy.energy_goods
end

@testset "a dataset copied with changes: MacroData(d; field = value)" begin
    # its loading notices are asserted where the loader is tested
    d = Test.Logging.with_logger(() -> load_data(datadir("example_small")),
                                 Test.Logging.NullLogger())
    @test opt_eq(MacroData(d), d) && MacroData(d).Z0 !== d.Z0
    x = 2 .* d.x0
    e = MacroData(d; x0 = x, l0 = d.l0 .* 2)
    @test e.x0 === x && e.l0 == 2 .* d.l0 && opt_eq(e.Z0, d.Z0) && d.x0 != x
    @test opt_eq(e, _with(d; x0 = x, l0 = e.l0))
    e.Z0[1, 1] = -1.0
    @test d.Z0[1, 1] != -1.0
    # regions regrouped: the per-region sector lists follow
    one = MacroData(d; regions = ["W"], region_of = ones(Int, length(d.sectors)))
    @test one.sectors_r == [collect(eachindex(d.sectors))]
    @test opt_msg(() -> MacroData(d; sectors_r = [[1]])) == "MacroData: sectors_r follows \
        region_of and regions; change those instead"
    @test startswith(opt_msg(() -> MacroData(d; x1 = x)), "MacroData: no field x1; give fields \
        of MacroData: sectors, regions, region_of, Z0, x0, ")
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

"The model's source lines that set a constant from the parameter file, parsed."
const PM_DEFS = [Meta.parse(l) for p in joinpath.(ROOT, "src", collect(SRC_FILES))
                 for l in eachline(p) if occursin(r"^const \w+ = .*\bPARAMETERS\.", l)]

"Set PARAMETERS to p and evaluate again each constant read from it whose value changes."
function pm_set!(p)
    Core.eval(JLMacro, :(const PARAMETERS = $p))
    for d in PM_DEFS
        name, v = d.args[1].args[1], Core.eval(JLMacro, d.args[1].args[2])
        isequal(v, Base.invokelatest(getglobal, JLMacro, name)) ||
            Core.eval(JLMacro, :(const $name = $v))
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

@testset "the calibration's tunable numbers: in the file, ranges refused by key" begin
    # the constants read from them are asserted with the calibration
    for (k, v) in pairs(PM_BASELINE)
        @test isequal(collect(PARAMETERS.baseline[k]), collect(v))
        @test_throws "parameters.baseline.$k = " load_parameters(pm_file("baseline.$k" =>
            v isa Tuple ? [-1] : -1))
        @test_throws "parameters.baseline.$k: expected" load_parameters(pm_file("baseline.$k" =>
            v isa Tuple ? true : "1"))
    end
    @test_throws "parameters.baseline.kink_bounds = 0: give a whole number of 1 or more" (
        load_parameters(pm_file("baseline.kink_bounds" => 0)))
    @test_throws "parameters.baseline.noise_scales = [0.9, 0.0]: give a finite number above 0 \
        each" load_parameters(pm_file("baseline.noise_scales" => [0.9, 0]))
    @test_throws "parameters.baseline.fit_tol = 1.5: give a number between 0 and 1" (
        load_parameters(pm_file("baseline.fit_tol" => 1.5)))
    @test_throws "parameters.baseline.draw_accept_floor = 0" load_parameters(
        pm_file("baseline.draw_accept_floor" => 0))
    @test load_parameters(pm_file("baseline.history_period_tol" => 0)).baseline ==
          merge(PARAMETERS.baseline, (; history_period_tol = 0.0))
end

@testset "the rest of the world's forex and the continuation's splits: read from the file" begin
    @test FX_ENDOWMENT === PARAMETERS.trade.fx_endowment === 10.0
    @test CONTINUATION_STEPS === Tuple(PARAMETERS.run.continuation_steps) === (4, 16)
    @test_throws "parameters.trade.fx_endowment = 0.0: give a finite number above 0" (
        load_parameters(pm_file("trade.fx_endowment" => 0)))
    @test_throws "parameters.run.continuation_steps = [4, 0]: give a whole number of 1 or more \
        each" load_parameters(pm_file("run.continuation_steps" => [4, 0]))
    @test_throws "parameters.run.continuation_steps[2]: expected Int" (
        load_parameters(pm_file("run.continuation_steps" => Any[4, 1.5])))
    read() = (FX_ENDOWMENT, CONTINUATION_STEPS)
    @test with_parameters(read, pm_file("trade.fx_endowment" => 5,
                                        "run.continuation_steps" => [2])) == (5.0, (2,))
    @test read() == (10.0, (4, 16))
end

@testset "a key changed in the parameter file changes what the code does" begin
    # an anchor scale 1e-10 off its twin's: past rounding by default
    st(x) = (; status = DataFrame(period = [1, 2], anchor_scale = [1.0, x]))
    an = (st(1 + 1e-10), st(1.0))
    @test startswith(_gc_anchor_note(an...),
                     "period 2: the anchor scale leaves its flat twin's by 1.0e-10")
    @test with_parameters(_gc_anchor_note, pm_file("baseline.anchor_rounding" => 1e-9),
                          an...) === nothing
    # the package's own values back
    now(k) = Base.invokelatest(getglobal, Main, k)
    @test all(d -> now(d.args[1].args[1]) === Core.eval(Main, d.args[1].args[2]), PM_DEFS)
    @test now(:PARAMETERS) === PARAMETERS && now(:N_DRAWS_DEFAULT) == 1000 &&
          now(:ANCHOR_ROUNDING) == 1e-11
end

"The docstring of each documented field of T."
function field_docs(T)
    mod = parentmodule(T)
    m = get(Docs.meta(mod), Docs.Binding(mod, nameof(T)), nothing)
    m === nothing && return Dict{Symbol,Any}()
    return merge(Dict{Symbol,Any}(), (get(d.data, :fields, Dict()) for d in values(m.docs))...)
end

@testset "each field of a spec, result or dataset struct has a docstring" begin
    for T in (EtsSegment, MCSpec, MCScenario, Readout, MacroData)
        d = field_docs(T)
        @test isempty([f for f in fieldnames(T) if isempty(strip(string(get(d, f, ""))))])
    end
end

@testset "option_help: each field described, its default and values from the source" begin
    # the model alone: its own tables, read from data/options.json
    all_types = (OPTION_FILE_TYPES..., OPTION_DOC_TYPES...)
    @test length(all_types) == 9 && all_types == MODEL_OPTION_TYPES
    for T in all_types
        h = option_help(T)
        @test h.field == collect(fieldnames(Base.unwrap_unionall(T)))
        @test isempty(h.field[isempty.(strip.(h.description))])
    end
    raw = JSON.parsefile(OPTIONS_FILE)
    named = [nameof.(OPTION_FILE_TYPES)..., nameof.(first.(OPTION_FUNCTIONS))...]
    @test issubset(string.(named), keys(raw))
    @test issubset(keys(raw), string.([named; nameof.(OPTION_DOC_TYPES)...]))
    for T in OPTION_FILE_TYPES
        @test sort(collect(keys(raw[string(nameof(T))]))) == sort(collect(string.(fieldnames(T))))
        @test option_help(T).description == [raw[string(nameof(T))][string(f)]
                                              for f in fieldnames(T)]
    end
    # a docstring struct's entry adds to the docstrings of the fields it names
    for T in OPTION_DOC_TYPES
        d, more = field_docs(T), get(raw, string(nameof(T)), Dict{String,Any}())
        @test issubset(keys(more), string.(fieldnames(T)))
        @test option_help(T).description == [strip(string(d[f])) *
                                              (haskey(more, string(f)) ? " " * more[string(f)] : "")
                                              for f in fieldnames(T)]
    end
    same(a, b) = a isa LabourClosure ? all(g -> isequal(getfield(a, g), getfield(b, g)),
                                           fieldnames(LabourClosure)) : isequal(a, b)
    for T in (ModelOptions, DynOptions, LabourClosure, ExternalClosure, MCSpec)
        x, h = T(), option_help(T)
        @test all(same(getfield(x, f), v) for (f, v) in zip(h.field, h.default))
    end
    @test option_help(DynOptions, :n_periods).default == N_PERIODS_DEFAULT
    @test option_help(ModelOptions, :production).default === :leontief_adapted
    @test option_help(LabourClosure, :beta).default == WAGE_BETA_DEFAULT
    @test ismissing(option_help(MacroData, :regions).default)
    for T in (ModelOptions, DynOptions), f in fieldnames(T)
        v = option_help(T, f).values
        sym = typeintersect(fieldtype(T, f), Symbol) !== Union{}
        @test isequal(v, sym && haskey(OPTION_VALUES, f) ?
            [OPTION_VALUES[f]..., get(OPTION_VALUES, Symbol(f, :_entry), ())...] : missing)
    end
    for T in (OPTION_FILE_TYPES..., MCSpec)
        R = Base.unwrap_unionall(T)
        bare = [f for f in fieldnames(R) if fieldtype(R, f) !== Any &&
                typeintersect(fieldtype(R, f), Symbol) !== Union{} &&
                ismissing(option_help(T, f).values)]
        @test isempty(bare)
    end
    @test option_help(ModelOptions, :armington_scope).values ==
          [:auto, :intermediate, :consumption, :government, :investment, :inventory]
    @test option_help(ModelOptions, :payroll_tax).values == [:none, :data]
    @test ismissing(option_help(DynOptions, :payroll_tax).values)
    @test option_help(LabourClosure, :ur0).values == [:data, :data_skill]
    @test option_help(MCSpec, :tc_form).values == collect(OPTION_VALUES.fiscal_tax_form)
    @test option_help(MacroData, :income_floor).values == [:basic, :own, :system, :gross]
    @test option_help(DynOptions, :debt_target).default_text == "nothing"
    @test option_help(ExternalClosure, :residual).default_text == "\"\""
    @test option_help(ModelOptions, :production).default_text == ":leontief_adapted"
    @test option_help(DynOptions, :xi).default_text == "function"
    @test option_help(LabourClosure, :wedge).values == collect(OPTION_VALUES.labour_wedge)
    @test option_help(ExternalClosure, :balance).values == [:fixed_savings, :fixed_rer]
    @test option_help(MCSpec, :measure).values == collect(OPTION_VALUES.measure)
    @test ismissing(option_help(DynOptions, :xi).values)
    off = [(nameof(T), r.field) for T in all_types for r in eachrow(option_help(T))
           if r.default isa Symbol && !ismissing(r.values) && !(r.default in r.values)]
    @test isempty(off)
    @test option_help(ModelOptions, "ets_allocation").field === :ets_allocation
    @test_throws "option_help describes ModelOptions, DynOptions" option_help(Int)
    @test_throws "ModelOptions has no field carbn; option_help(ModelOptions) lists its fields" (
        option_help(ModelOptions, :carbn))
    @test_throws "near it: ets_cap, ets_cap_index" option_help(DynOptions, :ets_ca)
    function edited(f!)
        p = JSON.parsefile(OPTIONS_FILE; dicttype = Dict{String,Any})
        f!(p)
        path = joinpath(mktempdir(), "options.json")
        JSON.json(path, p)
        return path
    end
    @test load_option_descriptions() == OPTION_DESCRIPTIONS
    @test_throws "options.ModelOptions: missing field carbon" load_option_descriptions(edited(
        p -> delete!(p["ModelOptions"], "carbon")))
    @test_throws "options.DynOptions: DynOptions has no field carbon_tax" (
        load_option_descriptions(edited(p -> p["DynOptions"]["carbon_tax"] = "a rate")))
    @test_throws "options.LabourClosure.beta: give a non-empty description" (
        load_option_descriptions(edited(p -> p["LabourClosure"]["beta"] = " ")))
    @test_throws "options.ExternalClosure.target: give a non-empty description" (
        load_option_descriptions(edited(p -> p["ExternalClosure"]["target"] = 1)))
    @test_throws "options: Wach is no struct or function the file describes" (
        load_option_descriptions(edited(p -> p["Wach"] = Dict{String,Any}())))
    @test_throws "options.load_data: missing keyword scale" load_option_descriptions(edited(
        p -> delete!(p["load_data"], "scale")))
    @test_throws "options.load_data: load_data has no keyword scales" (
        load_option_descriptions(edited(p -> p["load_data"]["scales"] = "a")))
    @test_throws "options.load_data.les: give a non-empty description" (
        load_option_descriptions(edited(p -> p["load_data"]["les"] = "")))
    @test_throws "options: missing ModelOptions" load_option_descriptions(
        edited(p -> delete!(p, "ModelOptions")))
end

@testset "option_help(load_data): each keyword, its default from the signature's table" begin
    raw = JSON.parsefile(OPTIONS_FILE)["load_data"]
    h = option_help(load_data)
    ks = Base.kwarg_decl(only(methods(load_data)))
    @test h.field == ks == collect(keys(LOAD_DEFAULTS))
    @test sort(collect(keys(raw))) == sort(string.(ks))
    @test h.description == [raw[string(k)] for k in ks]
    @test all(isequal(LOAD_DEFAULTS[k], v) for (k, v) in zip(h.field, h.default))
    @test option_help(load_data, :eta_table).default === LES_SECTOR_ELASTICITIES
    @test option_help(load_data, :c_other_coef).default == C_OTHER_COEF_DEFAULT
    @test option_help(load_data, :profit_income).default_text == ":residual"
    @test option_help(load_data, :skill_groups).default_text == "nothing"
    @test option_help(load_data, :consumer_tax_unreported).type == "Union{Real, Symbol}"
    @test option_help(load_data, "scale").type == "Real"
    # every keyword a symbol may take lists the values its check reads
    sym = [:profit_income, :savings_source, :consumer_tax, :consumption_prices,
           :consumer_tax_split, :consumer_tax_unreported, :tax_shed, :shed_excess, :tax_sellers,
           :factor_split, :accounts_foreign, :self_employed_labour, :accounts_check,
           :negative_exports, :reimport_user]
    @test all(k -> option_help(load_data, k).values == collect(OPTION_VALUES[k]), sym)
    @test option_help(load_data, :portfolio_income).values == [:auto, :bilateral, :yield]
    @test option_help(load_data, :income_floor).values == collect(keys(INCOME_FLOOR_SAVING))
    @test sort([r.field for r in eachrow(h) if !ismissing(r.values)]) ==
          sort([sym; :portfolio_income; :income_floor])
    @test all(r -> !(r.default isa Symbol) || r.default in r.values, eachrow(h))
    @test_throws "load_data has no keyword profit; near it: profit_income; \
        option_help(load_data) lists its keywords" option_help(load_data, :profit)
    # the model alone: its own functions; the calibration's follow where it is loaded
    @test_throws "option_help describes the keywords of load_data, run_scenarios, " *
                 "run_montecarlo, mc_bands" option_help(print)
    @test_throws "readout_final_share; print is none of them, give one of those" option_help(print)
    @test_throws "option_help describes ModelOptions" option_help(Int)
    # each refused by its table with its former text
    d = datadir("example_small")
    msg(k) = try
        load_data(d; (k => :x,)...); ""
    catch e
        e isa Refusal || rethrow()
        e.msg
    end
    @test all(k -> msg(k) == "unknown $k :x; pick from $(join(repr.(OPTION_VALUES[k]), ", "))",
             sym)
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

@testset "option_help of the keyword functions: complete, no stale entry, tables read" begin
    raw = JSON.parsefile(OPTIONS_FILE)
    tabname(t) = only(n for n in names(@__MODULE__; all = true, imported = true)
                      if endswith(string(n), "_DEFAULTS") && isdefined(@__MODULE__, n) &&
                         getfield(@__MODULE__, n) === t)
    @test first.(OPTION_FUNCTIONS) == collect(MODEL_OPTION_FUNCTIONS)
    for (f, (dflt, vt)) in OPTION_FUNCTIONS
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
    # each table names only keywords of the functions that read it
    for i in 1:2, t in unique(getindex.(last.(OPTION_FUNCTIONS), i))
        t === nothing && continue
        fs = [f for (f, v) in OPTION_FUNCTIONS if v[i] === t]
        @test issubset(keys(t), union((first(_help_keywords(f)) for f in fs)...))
    end
    @test option_help(run_scenarios, :refit_on).values == [:workers, :parent]
    @test option_help(run_scenarios, :refit_on).type == "Symbol"
    @test option_help(mc_bands, :truncated).values == [:prefix, :dropped]
    @test option_help(readout_price, :deflator).values == sort!(collect(keys(READOUT_DEFLATORS)))
    @test_throws "mc_bands has no keyword truncate; near it: truncated" (
        option_help(mc_bands, :truncate))
    @test_throws "options.mc_bands: missing keyword probs" load_option_descriptions(
        let p = tempname() * ".json", x = JSON.parsefile(OPTIONS_FILE)
            delete!(x["mc_bands"], "probs")
            write(p, JSON.json(x))
            p
        end)
end

@testset "keyword symbols refused by the tables their checks read" begin
    msg(f) = try
        f(); ""
    catch e
        e isa Refusal || rethrow()
        e.msg
    end
    @test msg(() -> elasticity_bands(Dict(); correlation = :x)) ==
          "unknown correlation :x; pick from :common, :independent"
    @test msg(() -> readout_household_share("r", "g"; basis = :x)) ==
          "readout_household_share: basis = :x; give :origins or :les_goods"
    @test msg(() -> readout_final_share(:government, "r", "g"; prices = :x)) ==
          "readout_final_share: prices = :x; give :base or :current"
    @test msg(() -> readout_household_share("r", "g"; prices = :current, valuation = :x)) ==
          "readout_household_share: valuation = :x; give :basic or :purchasers"
    # the writers refuse a format or frame they do not take, as run_group does
    dir = mktempdir()
    df = DataFrame(a = [1.0])
    @test msg(() -> write_mc(dir, "x", df; format = :xlsx)) ==
          "unknown format :xlsx; pick from :arrow, :csv"
    @test msg(() -> write_mc(dir, "x", df; frame = :sectoral)) ==
          "unknown frame :sectoral; pick from :agg, :regional, :skill"
    @test msg(() -> write_results(dir, "x", (agg = df,); format = :xlsx)) ==
          "unknown format :xlsx; pick from :arrow, :csv"
    @test msg(() -> write_results(dir, "x", (agg = df,); frames = (:agg, :x))) ==
          "unknown frames [:x]; pick from :agg, :regional, :sectoral, :skill, :status"
    @test isempty(readdir(dir))
    write_mc(dir, "x", df; frame = :skill)
    write_results(dir, "x", (agg = df,); frames = (:agg,), format = :csv)
    @test sort(readdir(dir)) == ["x_agg.csv", "x_mcskill.arrow"]
end

@testset "symbol values refused from the option tables, each with its own text" begin
    d = Test.Logging.with_logger(() -> load_data(datadir("example_small")),
                                 Test.Logging.NullLogger())
    msg(f) = try
        f(); ""
    catch e
        e isa Refusal || rethrow()
        e.msg
    end
    o(; kw...) = ModelOptions(; kw...)
    @test msg(() -> capital_tax_rates(d, o(capital_tax = :x))) ==
          "unknown capital_tax :x; pick from :none, :accounts, :accounts_level"
    @test msg(() -> payroll_rates(d, o(payroll_tax = :x))) ==
          "unknown payroll_tax :x; pick from :none, :data"
    @test msg(() -> income_tax_rates(d, o(income_tax = :x))) ==
          "unknown income_tax :x; pick from :none, :data"
    @test msg(() -> ur0_matrix(d, o(labour = LabourClosure(ur0 = :x)))) ==
          "unknown ur0 :x; pick from :data, :data_skill"
    @test msg(() -> ur_floor_matrix(d, o(ur_floor = :x))) ==
          "unknown ur_floor :x; pick from :none, :data"
    @test msg(() -> cap_sector_set(d, o(cap_sectors = :x))) ==
          "unknown cap_sectors :x; pick from :all"
    @test msg(() -> ownership_matrix(d, o(capital_ownership = :x))) ==
          "unknown capital_ownership :x; pick from :domestic, :data"
    @test msg(() -> resolve_options(d, o(esub_arm = :x))) == "unknown esub_arm :x; pick from :auto"
    @test msg(() -> arm_scope(o(armington = :cell, armington_scope = :x))) ==
          "unknown armington_scope :x; pick from :auto"
    @test arm_scope(o(armington = :cell)) == [:intermediate, :consumption, :government,
                                               :investment]
    @test msg(() -> retax(d; tc_form = :x)) == "unknown tc_form :x; pick from :scale, :additive"
    @test msg(() -> retax(d; profit = :x)) == "unknown profit :x; pick from :level, :share"
    @test msg(() -> load_data(datadir("example_small"); portfolio_income = :x)) ==
          "unknown portfolio_income :x; pick from :auto, :bilateral, :yield"
end
