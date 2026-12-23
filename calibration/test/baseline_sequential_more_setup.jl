@isdefined(SQ_D) || include(joinpath(@__DIR__, "baseline_sequential_setup.jl"))

# the sequential engine under measurement, shortfalls, kinks, rows, additive paths and frames
const SQ_MN = build(SQ_D, ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                                       baseline_scale = true))
const SQ_YN = DynOptions(n_periods = 4, nfa_interest = 0.02, nfa_feedback = :consumption,
                         nfa_rate_update = :state, nfa0 = 0.01 * SQ_D.bhi_r[1] .* [1.0, 0.0, -1.0])
const SQ_FALLS = "fit_baseline falls short: "

"f() under a log check whose falls-short warnings are its fits' shortfalls, whole, one each."
function sq_reported(f, required...; allow = (), min_level = Test.Logging.Warn)
    logs, v = Test.collect_test_logs(f; min_level)
    said = [SQ_FALLS * x for g in (v isa Tuple ? v : (v,)) for x in g.shortfalls]
    whole = Tuple(Regex("^\\Q" * x * "\\E\$") for x in unique(said))
    check_logs(logs, required...; allow = (allow..., whole...), min_level)
    @test sort!([string(r.message) for r in logs
                 if startswith(string(r.message), SQ_FALLS)]) == sort(said)
    return v
end

"Exact targets of a measured case: both regions' product and a stock at T, on its record at p."
function sq_measured(mm, dyn, stock, p)
    ins = sq_free(mm.d)
    T = dyn.n_periods
    st = readout(:regional, stock; region = mm.d.regions[1])
    ros = [readout(:regional, :gdp; region = r) for r in mm.d.regions[1:2]]
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in [ros; st]]
    ds = baseline_design(sq_spec(ins, tg), mm, dyn)
    m = baseline_record(ds, mm, dyn, p)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m),
                      mm, dyn)
    n = T - 1
    return ins, [Target(readout = ros[1], periods = 2:T, values = y[1:n]),
                 Target(readout = ros[2], periods = 2:T, values = y[n .+ (1:n)]),
                 Target(readout = st, periods = [T], values = y[end])]
end

"Readouts of a fit's design on a run of its returned dyn and measurement."
sq_rerun(f, mm) = baseline_read(f.design, run_dynamics(deepcopy(mm), f.dyn; measured = f.measured),
                                mm, f.dyn)
