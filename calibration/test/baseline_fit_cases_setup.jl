@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# hard cases of the joint estimator: stocks over product, small cells, kinks, refusals

"The refusal message of f, or nothing."
cs_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A spec of the built options: joint, serial, no uncertainty."
cs_spec(ins, tg; kw...) = BaselineSpec(; instruments = collect(Instrument, ins),
                                       targets = collect(Target, tg), uncertainty = :none, kw...)

"Readouts `ros` over periods 2:T as a run of the design at p reads them, as exact targets."
function cs_targets(ins, ros, p, mm, dyn; kw...)
    T = dyn.n_periods
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in ros]
    ds = baseline_design(cs_spec(ins, tg; kw...), mm, dyn)
    m = baseline_measurements(ds, mm, dyn, p) === nothing ? nothing :
        baseline_record(ds, mm, dyn, p)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m), mm,
                      dyn)
    return [Target(readout = ro, periods = 2:T, values = y[(T - 1) * (i - 1) .+ (1:(T - 1))])
            for (i, ro) in enumerate(ros)]
end

"The start's columns as the fit takes them: its steps, its measurement, its noise."
function cs_start(ds, mm, dyn)
    p = copy(ds.p0)
    c = _bf_context(ds, mm, first(_bf_dyn(ds, mm, dyn, p)))
    m = baseline_measurements(ds, mm, dyn, p) === nothing ? nothing :
        first(_bf_measure(c, p, baseline_measurements))
    e0 = first(_bf_eval(c, p, m))
    h, hmin = _bf_steps(c, _bf_cells(ds, mm), p)
    J, cols, _ = _fd_jacobian(q -> first(_bf_eval(c, q, m)), p, e0, h; central = false, hmin,
                              scale = c.sd, noise = true, halvings = STEP_HALVINGS,
                              growth = STEP_GROWTH, noise_tol = ds.spec.noise_tol)
    return J, cols, c.runs[]
end

"`s` as a regex matching it literally."
cs_quote(s) = replace(s, r"[\\^$.|?*+()\[\]{}]" => s"\\\0")

"Each design's run at p, read."
cs_read(ds, mm, dy, p) = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dy, p)),
                                       mm, dy)

"Readouts of a fit's design on a run of its returned dyn and measurement."
cs_rerun(f, mm) = baseline_read(f.design, run_dynamics(deepcopy(mm), f.dyn; measured = f.measured),
                                mm, f.dyn)
