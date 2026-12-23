@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(MB_DP) || include(joinpath(@__DIR__, "measurement_baseline_setup.jl"))

# the mark on a baseline: carried, refused, and what a scenario measures on it
@testset "the mark: every driver's path, carried and refused" begin
    fs = [f for f in fieldnames(DynOptions)
          if fieldtype(DynOptions, f) in (Function, Union{Nothing,Function})]
    # the targets the copies keep are no driver
    @test Set(fs) == Set((DRIVER_FIELDS..., :ca_path, :ca_share, :debt_target))
    dy = DynOptions(n_periods = 4, lref = (r, t) -> 1.02^(t - 1), epsilon = (r, t) -> 0.1)
    m = as_baseline(dy)
    @test keys(m.baseline_paths) == DRIVER_FIELDS
    @test all(getfield(m.baseline_paths, f) === getfield(dy, f) for f in DRIVER_FIELDS)
    @test DynOptions().baseline_paths === nothing
    # a scenario keeps the mark, and marking it again replaces it
    sc = _with(m; epsilon = (r, t) -> 0.3)
    @test sc.baseline_paths === m.baseline_paths
    @test as_baseline(sc).baseline_paths.epsilon === sc.epsilon
    # the copies take the mark's paths, the policy paths kept under :policies
    tx = (r, t) -> 0.1
    mp = _with(as_baseline(_with(dy; payroll_tax = tx)); epsilon = (r, t) -> 0.3,
               payroll_tax = (r, t) -> 0.2)
    k = _unshocked(mp)
    @test k[:epsilon] === dy.epsilon && k[:lref] === dy.lref && k[:payroll_tax] === tx
    @test _unshocked(_with(mp; measurement_paths = :policies))[:payroll_tax] === mp.payroll_tax
    # the secant's tolerance is kept where the copies clear the baseline's cap
    cap = t -> 1e9
    @test _unshocked(as_baseline(_with(dy; ets_cap = cap, ets_rtol = 1e-9)))[:ets_rtol] == 1e-9
    @test _unshocked(_with(dy; ets_cap = cap, ets_rtol = 1e-9))[:ets_rtol] == ETS_RTOL
    # a mark on the benchmark's own paths is no mark
    @test _baseline_of(as_baseline(DynOptions())) === nothing
    @test _baseline_of(m) === m.baseline_paths
    # refusals, each with its fix
    o = ModelOptions()
    fix = "mark the baseline with as_baseline(dyn)"
    bad = Base.structdiff(m.baseline_paths, NamedTuple{(:xi,)})
    @test mb_refuses(() -> _check_options(o, _with(dy; baseline_paths = bad), MB_DP), fix)
    swapped = merge((epsilon = dy.epsilon,), m.baseline_paths)
    @test mb_refuses(() -> _check_options(o, _with(dy; baseline_paths = swapped), MB_DP), fix)
    wrong = merge(m.baseline_paths, (lref = 1.0,))
    @test mb_refuses(() -> _check_options(o, _with(dy; baseline_paths = wrong), MB_DP),
                     "baseline_paths marks the paths a run departs from, one for each of the \
                      drivers xi, epsilon")
    mm = build(MB_DP, MB_PAID)
    @test mb_refuses(() -> growth_frame(mm, m), "growth frame: dyn is marked as a baseline, and \
        the frame sets scale indices its mark does not hold; frame the unmarked dyn, then mark \
        the result with as_baseline")
    # under a mark, measurement_paths reads only policy paths the scenario sets apart from it
    po = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                      payroll_tax = 0.0)
    pt = (r, t) -> t >= 2 ? 0.05 : 0.0
    pd = _with(DynOptions(; MB_NF..., n_periods = 4, nfa_rate_update = :benchmark);
               measurement_paths = :policies)
    @test mb_refuses(() -> _check_options(po, as_baseline(_with(pd; payroll_tax = pt)), MB_DP),
                     "measurement_paths sets whether the measurements' copies keep the policy \
                      paths, and no measurement here reads one; drop it")
    _check_options(po, _with(as_baseline(pd); payroll_tax = pt), MB_DP)
    _check_options(po, _with(pd; payroll_tax = pt), MB_DP)
end

@testset "a scenario on a marked baseline measures on the baseline" begin
    po = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                      baseline_scale = true, payroll_tax = 0.0)
    mm = build(MB_DP, po)
    bl = as_baseline(mb_uniform(mm, DynOptions(; MB_NF..., n_periods = 12)))
    mb = _measurements(deepcopy(mm), bl)
    # a payroll tax from period 2: the copies run the baseline, or it too under :policies
    sc = _with(bl; payroll_tax = (r, t) -> t >= 2 ? 0.05 : 0.0, nfa_rate_update = :benchmark)
    @test isequal(_measurements(deepcopy(mm), sc), mb)
    mp = _measurements(deepcopy(mm), _with(sc; measurement_paths = :policies))
    @test abs(mp.nfa[1] - mb.nfa[1]) > 10 * mb.fit.rerr / abs(mb.fit.slope)
end

@testset "the regime read again is the departure from the baseline" begin
    mm = build(MB_DP, MB_PAID)
    gr = mb_uniform(mm, DynOptions(; MB_NF..., n_periods = 10))
    bl = as_baseline(gr)
    # labour 10 % more productive than the baseline from period 3: settled in 4
    sc(b) = _with(b; phil = (s, t) -> b.phil(s, t) * (t >= 3 ? 1.1 : 1.0))
    meas = _measurements(deepcopy(mm), bl)
    for up in (:regime, :state)
        go(dy, m) = run_dynamics(deepcopy(mm), _with(dy; nfa_rate_update = up); measured = m)
        st = go(sc(bl), meas).status
        @test findall(!isnan, st.nfa_departure) == [4]
        @test iszero(diff(st.nfa_rate)[1:3]) && st.nfa_rate[5] != st.nfa_rate[4]
        up === :state && @test st.nfa_steps[4] >= 1 && abs(st.nfa_residual[4]) < 1e-5
        # on the baseline alone the departure is none, so nothing is read
        @test all(isnan, go(bl, meas).status.nfa_departure)
        # unmarked, the drivers settle over the index they grow on, so it is read in 4 too
        su = sc(gr)
        mu = _measurements(deepcopy(mm), _with(su; nfa_rate_update = up))
        @test findall(!isnan, go(su, mu).status.nfa_departure) == [4]
    end
    # a path written as the baseline plus a constant, or times one, departs alike each period
    b1, b2 = 1.0 + 1e-3 * 2.0^0.5, 1.0 + 1e-3 * 3.0^0.5
    for (g1, g2) in ((b1 * 1.1, b2 * 1.1), (b1 + 0.07, b2 + 0.07), (0.07, 0.07))
        x1, x2 = g1 == 0.07 ? (0.0, 0.0) : (b1, b2)
        @test _departs_alike(g1, x1, g2, x2)
    end
    @test !_departs_alike(b1 * 1.1, b1, b2 * 1.1 * (1 + 1e-9), b2)
    @test _departs_alike(1.0, 1.0, 2.0, 2.0) && !_departs_alike(1.0, 1.0, 2.0, 1.0)
    # a path set on one side only compares its own values
    @test _departs_alike(0.1, NaN, 0.1, NaN) && !_departs_alike(0.1, NaN, 0.2, NaN)
    # held at a period, copies continue the baseline and departure, past T at its last growth
    s1, r1 = MB_DP.sectors[1], MB_DP.regions[1]
    fz = _frozen(sc(bl), 4)
    @test fz.phil(s1, 6) == bl.phil(s1, 6) * (sc(bl).phil(s1, 4) / bl.phil(s1, 4))
    @test fz.lref(r1, 7) === bl.lref(r1, 7)
    @test fz.lref(r1, 14) ≈ bl.lref(r1, 10) * (bl.lref(r1, 10) / bl.lref(r1, 9))^4 rtol = 1e-14
    # a reading near the horizon: frozen tables stopped growth past it, a departure of 1.4e-4
    sl = _with(bl; phil = (s, t) -> bl.phil(s, t) * (s == s1 && t >= 7 ? 1.05 : 1.0),
               nfa_rate_update = :regime)
    dl = run_dynamics(deepcopy(mm), sl; measured = meas).status.nfa_departure
    @test findall(!isnan, dl) == [8] && abs(dl[8]) < 1e-6
    @test _frozen(sc(gr), 4).phil(s1, 6) == sc(gr).phil(s1, 4)
end

@testset "unmarked untouched, and a mark on the benchmark's paths is no mark" begin
    mm = build(MB_DP, MB_PAID)
    dy = DynOptions(; MB_NF..., n_periods = 12)
    mn = _measurements(deepcopy(mm), dy)
    @test isequal(_measurements(deepcopy(mm), as_baseline(dy)), mn)
    @test mb_same(run_dynamics(deepcopy(mm), as_baseline(dy); measured = mn),
                  run_dynamics(deepcopy(mm), dy; measured = mn))
    ms = build(MB_DE, ModelOptions(baseline_scale = true))
    ds = DynOptions(n_periods = 12, debt_feedback = :path)
    @test isequal(_measurements(deepcopy(ms), as_baseline(ds)), _measurements(deepcopy(ms), ds))
    # an unmarked growing run measures on the benchmark, as before the mark
    @test isequal(_measurements(deepcopy(mm), mb_uniform(mm, dy)), mn)
    # benchmark values written afresh engage the mark's probes, within the measurement's error
    one2 = (x, t) -> 1.0
    fresh = as_baseline(_with(dy; lref = one2, phil = one2, scale = one2))
    @test _baseline_of(fresh) !== nothing
    mf = _measurements(deepcopy(mm), fresh)
    @test abs(mf.nfa[1] - mn.nfa[1]) <= mn.fit.rerr / abs(mn.fit.slope)
end
