@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(MB_DP) ||
    include(joinpath(@__DIR__, "..", "..", "test", "measurement_baseline_setup.jl"))

@testset "the calibration's baseline is marked and measured on itself" begin
    mm = build(MB_DP, MB_PAID)
    rA, rB = MB_DP.regions[1], MB_DP.regions[2]
    dyn = DynOptions(; MB_NF..., n_periods = 12)
    ins = [Instrument(driver = :phil, region = rA, across = :common),
           Instrument(driver = :lref, region = rB)]
    tg = Target(readout = readout(:regional, :gdp; region = rA), periods = 2:4, values = 1.0)
    ds = baseline_design(BaselineSpec(instruments = ins, targets = [tg]), mm, dyn)
    p = [0.012, 0.006]
    w = baseline_dyn(ds, dyn, p)
    @test _baseline_of(w) !== nothing &&
          all(getfield(w.baseline_paths, f) === getfield(w, f) for f in DRIVER_FIELDS)
    # a mark on the user's dyn is replaced by the baseline's own
    wm = baseline_dyn(ds, as_baseline(_with(dyn; epsilon = (r, t) -> 0.1)), p)
    @test isequal(wm.baseline_paths.scale(rA, 3), w.scale(rA, 3))
    # frame = :none marks the unframed baseline
    dn = baseline_design(BaselineSpec(instruments = ins, targets = [tg], frame = :none), mm, dyn)
    wn = baseline_dyn(dn, dyn, p)
    @test wn.baseline_paths.phil === wn.phil && wn.scale === dyn.scale
    m = baseline_measurements(ds, mm, dyn, p)
    # equal but for the companion's closure, compared at the rate
    mw = _measurements(deepcopy(mm), w)
    nocomp(x) = merge(x, (; fit = Base.structdiff(x.fit, (; comp = 0))))
    @test isequal(nocomp(m), nocomp(mw)) && isequal(m.fit.comp(m.nfa), mw.fit.comp(mw.nfa))
    @test mb_same(run_dynamics(deepcopy(mm), w; measured = m), run_dynamics(deepcopy(mm), w))
    @test baseline_measurements(ds, mm, _with(dyn; nfa_feedback = :none), p) === nothing
    # the calibration takes the record at an iterate, so the runs near it replay its readings
    dst = _with(dyn; nfa_rate_update = :state)
    rb = baseline_record(ds, mm, dst, p)
    ms = baseline_measurements(ds, mm, dst, p)
    w2 = baseline_dyn(ds, dst, p)
    rw = run_dynamics(deepcopy(mm), w2; measured = ms)
    # the record is the baseline run's own, read again at 3, and its replay that run's frames
    @test isequal(rb.record, run_record(rw, ms)) && isequal(rb.nfa, m.nfa) &&
          findall(!isnan, rw.status.nfa_departure) == [3] && !allequal(rb.record.nfa[1, :])
    rr = run_dynamics(deepcopy(mm), w2; measured = rb)
    @test all(isequal(getfield(rw, f), getfield(rr, f)) for f in (:agg, :regional, :sectoral))
    # a record taken on other drivers moves the stocks by 1.6e-5
    wo = _with(w2; phil = (s, t) -> w2.phil(s, t) * (t >= 3 ? 1.01 : 1.0))
    ro = run_dynamics(deepcopy(mm), w2; measured = merge(ms, (; record = run_record(
        run_dynamics(deepcopy(mm), wo; measured = ms), ms))))
    @test maximum(abs, ro.regional.nfa .- rw.regional.nfa) > 1e-6 * maximum(abs, rw.regional.nfa)
    # its roots on the baseline average the target within their spread, the stationary rate's not
    ms = _measurements(deepcopy(mm), dyn)
    rm, rs = (mb_step_roots(mm, w, x.nfa, m.fit) for x in (m, ms))
    @test mb_within(rm, m.fit)
    @test abs(sum(rs) / length(rs) - m.fit.target) > abs(sum(rm) / length(rm) - m.fit.target)
    # Monte Carlo measures a marked scenario on its baseline, once, on the undrawn model
    res = run_montecarlo(MB_DP, MB_PAID, w, MCSpec(), 1)
    R = length(MB_DP.regions)
    one = run_dynamics(deepcopy(mm), w; measured = m).regional
    @test res.regional[:nfa][1, :, :] == permutedims(reshape(one.nfa, R, :))
    st = run_dynamics(deepcopy(mm), w; measured = ms).regional
    @test res.regional[:nfa][1, :, :] != permutedims(reshape(st.nfa, R, :))
end
