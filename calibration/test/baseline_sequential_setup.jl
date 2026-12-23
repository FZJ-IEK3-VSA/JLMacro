@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the sequential engine's fixtures: a free path per period, exact or soft targets at each date
const SQ_D = load_data(datadir("example_small"))
const SQ_A, SQ_B = SQ_D.regions[1], SQ_D.regions[2]
const SQ_OPTS = (skills = true, baseline_scale = true)
const SQ_MM = build(SQ_D, ModelOptions(; SQ_OPTS...))
const SQ_DYN = dynoff(n_periods = 4)
const SQ_GA = readout(:regional, :gdp; region = SQ_A)
const SQ_GB = readout(:regional, :gdp; region = SQ_B)
const SQ_COST = DataFrame(fit = String[], engine = Symbol[], runs = Int[],
                          period_solves = Int[], seconds = Float64[])
"A free path per period: phil common in the first region, lref in the second."
sq_free(d; sd = 10.0, kw...) =
    [Instrument(; driver = :phil, region = d.regions[1], across = :common, profile = :free,
                prior_sd = sd, kw...),
     Instrument(; driver = :lref, region = d.regions[2], profile = :free, prior_sd = sd, kw...)]

const SQ_IF = sq_free(SQ_D)
const SQ_PF = [0.012, -0.007, 0.004, 0.01, -0.003, 0.006]
const SQ_DE = load_data(datadir("small_open"))
const SQ_ME = build(SQ_DE, ModelOptions(public_agents = :regional, baseline_scale = true))
const SQ_YE = DynOptions(n_periods = 4, debt_feedback = :path,
                         debt0 = 1e-3 .* _agent_purchases(SQ_ME))
const SQ_NOTE = "engine = :sequential fits block by block between the target dates, each block \
    on its own targets and priors; " * "it equals the joint fit where each block is exactly \
    identified by exact targets, its objective otherwise not below the joint fit's"

"The refusal message of f, or nothing."
sq_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A pattern matching the whole of text s, literally."
sq_whole(s) = Regex("^\\Q" * s * "\\E\$")

"A spec of no uncertainty with fields in kw."
sq_spec(ins, tg; kw...) = BaselineSpec(; instruments = collect(Instrument, ins),
                                       targets = collect(Target, tg), uncertainty = :none, kw...)

"A spec with fields replaced."
sq_with(sp; kw...) = BaselineSpec(; (f => get(kw, f, getfield(sp, f))
                                     for f in fieldnames(BaselineSpec))...)

"Targets on readouts `ros` over `periods`, valued as a run at p reads them; sd as given."
function sq_reads(ins, ros, p, periods; mm = SQ_MM, dyn = SQ_DYN, measured = nothing,
                  sd = nothing, kw...)
    tg = [Target(readout = ro, periods = periods, values = 1.0) for ro in ros]
    ds = baseline_design(sq_spec(ins, tg; kw...), mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured), mm,
                      dyn)
    n = length(periods)
    return [sd === nothing ?
            Target(readout = ro, periods = periods, values = y[n * (i - 1) .+ (1:n)]) :
            Target(readout = ro, periods = periods, values = y[n * (i - 1) .+ (1:n)],
                   sd = sd .* abs.(y[n * (i - 1) .+ (1:n)]))
            for (i, ro) in enumerate(ros)]
end

"A fit on (mm, dyn), its runs, period solves and wall time entered in the cost table."
function sq_fit(name, sp, mm = SQ_MM, dyn = SQ_DYN; kw...)
    t = time()
    f = fit_baseline(sp, mm, dyn; kw...)
    push!(SQ_COST, (name, sp.engine, f.evaluations, f.period_solves,
                    round(time() - t; digits = 1)))
    return f
end

"The fit `sp` under both engines: joint, then sequential."
sq_both(name, sp, a...; kw...) = (sq_fit(name, sp, a...; kw...),
                                  sq_fit(name, sq_with(sp; engine = :sequential), a...; kw...))

"The objective of design ds at p, from a run of its own under measurement m."
function sq_objective(ds, p, mm, dyn, m = nothing)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m),
                      mm, dyn)
    return sum(abs2, [(y .- ds.targets.value) ./ ds.targets.sd; _bf_prior(ds, p)[1]])
end

const SQ_TF = sq_reads(SQ_IF, [SQ_GA, SQ_GB], SQ_PF, 2:4)

"Whether two runs' frames are equal bit for bit."
sq_same(a, b) = keys(a) == keys(b) && all(k -> isequal(a[k], b[k]), keys(a))

"Whether runs held at each block's start and continued equal whole runs: at p, and later moved."
function sq_contract(mm, dyn; ins = sq_free(mm.d),
                     ros = [readout(:regional, :gdp; region = r) for r in mm.d.regions[1:2]])
    T = dyn.n_periods
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in ros]
    ds = baseline_design(sq_spec(ins, tg), mm, dyn)
    np = length(ds.names)
    p = [0.01 * sin(i) for i in 1:np]
    m = baseline_measurements(ds, mm, dyn, p) === nothing ? nothing :
        baseline_record(ds, mm, dyn, p)
    L = _sq_layout(ds)
    S = _SqStates(L, _sq_lookahead(mm, dyn))
    c = _bf_context(ds, mm, dyn)
    full(q) = run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, q); measured = m, bounds = true)
    ok = Bool[]
    for b in L.blocks[2:end]
        q = copy(p)
        later = reduce(vcat, [a.cols for a in L.blocks[b.k:end]])
        q[later] .+= 0.004
        for x in (p, q)
            got = only(_sq_points(S, c, b.k, T, [x], [baseline_dyn(ds, dyn, x)], m))
            push!(ok, sq_same(got, full(x)))
        end
    end
    _sq_one(m) || return ok
    # measured again at a moved point: whole runs and held ones go on from the run past period one
    q = p .+ 0.004
    m2 = baseline_record(ds, mm, dyn, q)
    w = baseline_dyn(ds, dyn, q)
    whole = run_dynamics(deepcopy(mm), w; measured = m2, bounds = true)
    n = c.periods[]
    push!(ok, sq_same(_sq_full(S, c, w, m2), whole) && c.periods[] - n == T - 1)
    push!(ok, sq_same(only(_sq_points(S, c, 2, T, [q], [w], m2)), whole))
    return ok
end
