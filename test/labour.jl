@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "wage-setting closure regimes" begin
    d = load_data(datadir("example_small"))
    shock = dynoff(n_periods = 6, epsilon = (r, t) -> 2 <= t <= 4 ? 0.2 : 0.0)
    function regime(lc, notes...)
        base = run_dynamics(build(d, ModelOptions(labour = lc)), dynoff(n_periods = 4))
        @test all(isapprox.(base.agg.gdp, 1.0; atol = 1e-7))
        @test all(isapprox.(base.regional.unemployment, lc.ur0; atol = 1e-7))
        m = build(d, ModelOptions(labour = lc))
        test_warns(() -> run_dynamics(m, shock), notes...)
    end
    # the fixed nominal wage passes the shock to RegionB's capital income, below its funds
    fnw = regime(fixed_nominal_wage(), FUNDS_NOTE)
    rwc = regime(real_wage_curve())
    own(r, c) = r.regional[r.regional.region .== d.regions[1], c]
    empdrop(r) = 1 - minimum(own(r, :employment)) / own(r, :employment)[1]
    wagedrop(r) = 1 - minimum(own(r, :wage)) / own(r, :wage)[1]
    @test empdrop(fnw) > empdrop(rwc)      # fixed wage → adjustment on employment
    @test wagedrop(rwc) > wagedrop(fnw)    # wage curve → adjustment on the wage
    @test wagedrop(fnw) < 1e-6             # nominal wage truly fixed
end

@testset "sector labour shares drift at hire and fire speeds" begin
    d = load_data(datadir("example_small"))
    s1 = d.sectors[1]
    n = length(d.sectors)
    mm = build(d, ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5))
    go(; T = 6, kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = T; kw...)))
    lam(s) = value(mm.m[:LSCJ][s])
    shock = (s, t) -> (s == s1 && 2 <= t <= 3) ? 1.2 : 1.0
    ri = go(phil = shock)
    @test go(labour_reallocation = :partial, phil = shock).sectoral.output ≈ ri.sectoral.output
    # nonzero speeds leave the benchmark alone, since every sector wage equals the index
    rb = go(labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5)
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-8))
    @test all(isapprox(lam(s), 1.0; atol = 1e-10) for s in d.sectors)
    # under the shock the shares move, and return once it is withdrawn
    r4 = go(T = 4, labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5,
            phil = shock)
    l4 = lam(s1)
    # the converging overshoot as the shock ends is not reported
    r6 = @test_logs min_level = Test.Logging.Warn go(labour_reallocation = :partial,
        hire_speed = 0.3, fire_speed = 0.5, phil = shock)
    l6 = lam(s1)
    @test abs(log(l4)) > 1e-4 && abs(log(l6)) < abs(log(l4))
    @test !isapprox(r6.sectoral.output[3n + 1], ri.sectoral.output[3n + 1]; rtol = 1e-6)
    # hiring moves the sectors whose wage is above the index, firing those below
    go(T = 3, labour_reallocation = :partial, hire_speed = 0.5, fire_speed = 0.0, phil = shock)
    up = [s for s in d.sectors if lam(s) > 1 + 1e-9]
    @test !isempty(up) && all(lam(s) >= 1 - 1e-9 for s in d.sectors)
    go(T = 3, labour_reallocation = :partial, hire_speed = 0.0, fire_speed = 0.5, phil = shock)
    down = [s for s in d.sectors if lam(s) < 1 - 1e-9]
    @test !isempty(down) && all(lam(s) <= 1 + 1e-9 for s in d.sectors)
    @test isempty(intersect(up, down)) && (s1 in up) != (s1 in down)
    @test_throws Refusal go(labour_reallocation = :partial,
                                   hire_speed = fill(0.3, n - 1))
    @test_throws Refusal go(hire_speed = 0.3)
    @test_throws Refusal run_dynamics(build(d, ModelOptions()),
                                             dynoff(n_periods = 2, labour_reallocation = :partial))
    @test_logs (:warn, r"^hire or fire speed at or above twice the labour transformation") go(
        T = 2, labour_reallocation = :partial, hire_speed = 4.0)
    # each distinct set of fast sectors warns once
    lone = [i == 1 ? 4.0 : 0.3 for i in 1:n]
    logs, _ = Test.collect_test_logs() do
        foreach(h -> go(T = 2, labour_reallocation = :partial, hire_speed = h), (4.0, 4.0, lone))
    end
    check_logs(logs, r"^hire or fire speed at or above twice the labour transformation")
    @test length(logs) == 2 && logs[1].message != logs[2].message
    # at four times the elasticity the swings widen, and the run reports it
    @test_logs (:warn, r"^hire or fire speed at or above twice the labour transformation") (:warn,
        r"^the sector labour share drift of the run diverges: \d+ event\(s\) in \d+ sector\(s\), the first in RegionA:g0"
    ) go(T = 8, labour_reallocation = :partial, hire_speed = 4.0, fire_speed = 4.0, phil = shock)
    # gaps that grow or swing wider while the shock itself is still moving are not divergence
    ramp = (s, t) -> s == s1 && 2 <= t <= 6 ? 1.0 + 0.02 * (t - 1)^2 : 1.0
    @test_logs min_level = Test.Logging.Warn go(T = 12, labour_reallocation = :partial,
        hire_speed = 0.3, fire_speed = 0.5, phil = ramp)
    two = (s, t) -> s == s1 ? (t == 2 ? 1.03 : 5 <= t <= 6 ? 1.2 : 1.0) : 1.0
    @test_logs min_level = Test.Logging.Warn go(T = 12, labour_reallocation = :partial,
        hire_speed = 0.3, fire_speed = 0.5, phil = two)
    # moving paths: reported at fast speeds, not at slow ones nor for separated shocks
    fast_note = r"^hire or fire speed at or above twice the labour transformation"
    fast_drift = r"^the sector labour share drift of the run diverges: "
    ramp_on = (s, t) -> s == s1 ? 1.0 + 0.01 * (t - 1) : 1.0
    trend = (s, t) -> 1.01^(t - 1) * shock(s, t)
    knots = [1.0, 1.06, 1.10, 1.17, 1.21, 1.30, 1.33]
    knotted = (s, t) -> s == s1 ? (k = (t - 1) ÷ 5 + 1; f = ((t - 1) % 5) / 5;
                                   knots[k] + f * (knots[k + 1] - knots[k])) : 1.0
    noisy = (s, t) -> 1.015^(t - 1) *
                      (1 + 0.002 * sin(12.9898t + 78.233 * findfirst(==(s), d.sectors)))
    for (T, path) in ((12, ramp_on), (16, trend), (30, knotted), (20, noisy))
        @test_logs (:warn, fast_note) (:warn, fast_drift) go(T = T,
            labour_reallocation = :partial, hire_speed = 4.0, fire_speed = 4.0, phil = path)
        @test_logs min_level = Test.Logging.Warn go(T = T, labour_reallocation = :partial,
            hire_speed = 0.3, fire_speed = 0.5, phil = path)
    end
    three = (s, t) -> s == s1 ? (t == 2 ? 1.05 : t == 5 ? 1.10 : t == 8 ? 1.15 : 1.0) : 1.0
    @test_logs min_level = Test.Logging.Warn go(T = 14, labour_reallocation = :partial,
        hire_speed = 0.3, fire_speed = 0.5, phil = three)
    # one fast sector is reported beside slow ones elsewhere and a large gap the drift cannot move
    fastlast(x) = [j == n ? 4.0 : j == 1 ? x : 0.3 for j in 1:n]
    perm = (s, t) -> 1.01^(t - 1) * (s == s1 && t >= 2 ? 1.5 : 1.0)
    @test_logs (:warn, fast_note) (:warn, fast_drift) go(T = 30,
        labour_reallocation = :partial, hire_speed = fastlast(0.3), fire_speed = fastlast(0.3),
        phil = (s, t) -> 1.01^(t - 1))
    @test_logs (:warn, fast_note) (:warn, fast_drift) go(T = 30,
        labour_reallocation = :partial, hire_speed = fastlast(0.0), fire_speed = fastlast(0.0),
        phil = perm)
    # a drift that only hires, steered, is not reported at slow speeds
    logs, _ = Test.collect_test_logs(() -> go(T = 12, labour_reallocation = :partial,
        hire_speed = 0.3, fire_speed = 0.0, phil = trend, debt_feedback = :path,
        debt_interest = 0.02))
    check_logs(logs; allow = AUTO_EMISSIONS)
    # a small gap that reads its neighbours' drift is not reported at slow speeds
    d1 = load_data(datadir("small_one_region"))
    s1d = d1.sectors[1]
    m1 = build(d1, ruleopts(labour_mobility = :cet, esub_lab_cet = 1.5))
    @test_logs min_level = Test.Logging.Warn run_dynamics(m1, dynoff(n_periods = 7,
        labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5,
        phil = (s, t) -> s == s1d && 2 <= t <= 3 ? 1.2 : 1.0, pwm = (s, t) -> t >= 4 ? 1.6 : 1.0))
    # a carbon price that levels off is not reported at slow speeds under the default anchor
    mc = build(d, ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5, trade = :mrio,
                               carbon = :tax))
    pc = 0.0125 / maximum(d.co2 ./ d.x0)
    @test_logs min_level = Test.Logging.Warn run_dynamics(mc, DynOptions(n_periods = 16,
        labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5,
        carbon_price = (s, t) -> pc * (min(t, 8) - 1)))
    # a root's copies report no drift, and a period a guard refuses on them throws
    rc = _root_copy!(deepcopy(_start_run(mm, dynoff(n_periods = 2))), Any[], Any[],
                     dynoff(n_periods = 2), nothing)
    @test rc.role === :copy && rc.report[] && !rc.nfa_update[]
    # a run a guard stops reports the drift it read, and keeps the periods before the stop
    pf = 0.025 / maximum(d.co2 ./ d.x0)
    # a stop the receipts do not account for names only the fund
    num = raw"[-\d.e+]+"
    broke = Regex("^period 27: the consuming household of RoW has no income left to spend; " *
                  "in period 26, the last accepted, its income after direct tax was $num " *
                  "against $num in funds saved apart; depreciation_fund = :benchmark holds the " *
                  "fund at replacement cost, and :rental scales it with capital income; " *
                  "trajectory truncated at period 26\$")
    reset_model!(mc)
    rb = test_warns(() -> run_dynamics(mc, DynOptions(n_periods = 30,
        labour_reallocation = :partial, hire_speed = 4.0, fire_speed = 4.0,
        carbon_price = (s, t) -> pf * (min(t, 8) - 1))), fast_note, fast_drift, broke,
        FUNDS_NOTE)
    @test maximum(rb.agg.period) == 26
    @test rb.status.status[end] == REFUSED_STATUS
    # and so does a run an error stops
    stop = 12
    failing = (s, t) -> t >= stop ? error("the path fails at period $stop") : ramp_on(s, t)
    logs, _ = Test.collect_test_logs() do
        @test_throws Regex("the path fails at period $stop") go(T = 16,
            labour_reallocation = :partial, hire_speed = 4.0, fire_speed = 4.0, phil = failing)
    end
    check_logs(logs, fast_note, fast_drift)
    # a steered run names itself, its twin and its measurement copies, the copies once
    opts = ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5)
    fast(T; kw...) = dynoff(; n_periods = T, labour_reallocation = :partial, hire_speed = 4.0,
                            fire_speed = 4.0, phil = shock, kw...)
    steer = (; debt_feedback = :path, debt_interest = 0.02)
    logs, _ = Test.collect_test_logs(() -> run_dynamics(build(d, opts), fast(8; steer...)))
    said(re) = count(l -> l.level == Test.Logging.Warn && occursin(re, string(l.message)), logs)
    @test said(r"drift of the run diverges") == 1
    @test said(r"drift of the steering twin diverges") == 1
    @test said(r"drift of a measurement copy diverges") == 1
    drift(who) = Regex("^the sector labour share drift of $who diverges: ")
    fast_note = r"^hire or fire speed at or above twice the labour transformation"
    check_logs(logs, drift("the run"), drift("the steering twin"), drift("a measurement copy");
               allow = (AUTO_EMISSIONS..., fast_note))
    # a run stopped early reports its drift and its twin's
    function stopped(fail!; kw...)
        dc = _start_run(build(d, opts), fast(12; kw...))
        foreach(t -> _period!(dc, t), 1:7)
        return fail!(dc, _Carrier((; t = 8, ps = PeriodStat(), cpath = NamedTuple[],
                                    tpath = NamedTuple[])),
                     ITERATION_LIMIT)
    end
    noise = (AUTO_EMISSIONS..., fast_note, drift("a measurement copy"))
    test_warns(() -> stopped(_period_record!), drift("the run"),
               r"^period 8: ITERATION_LIMIT; trajectory truncated at period 7$"; allow = noise)
    test_warns(() -> stopped(_period_record!; steer...), drift("the run"),
               drift("the steering twin"),
               r"^period 8: ITERATION_LIMIT; trajectory truncated at period 7$"; allow = noise)
    test_warns(() -> stopped(_twin_failed!; steer...), drift("the run"),
               drift("the steering twin"),
               r"^period 8: the steer's unsteered twin, against which its gap is read, does not solve"
               ; allow = noise)
end

@testset "the share drift's divergence watch" begin
    # `moves` lists the periods where the exogenous paths change; `path` gives them instead
    function watch(gs; hs = 0.5, fs = 0.5, moves = (),
                   path = t -> [Float64(count(<=(t), moves))], w = _DriftWatch(1), j = 1)
        for (t, g) in enumerate(gs)
            _watch_drivers!(w, path(t), t)
            _watch_gap!(w, j, g, t, hs, fs)
        end
        return w
    end
    events(gs; kw...) = length(_drift_events(watch(gs; kw...)))
    # a hump rising while it slows, one sign flip as a shock ends, and a damped swing are quiet
    @test events([0, 0.01, 0.015, 0.017, 0.016, 0.012]) == 0
    @test events([0, -0.05, -0.04, 0.02, 0.018, 0.015]) == 0
    @test events([0, -0.05, 0.04, -0.03, 0.02, -0.01]) == 0
    # unslowed one-sign growth, linear included, and swings wider than their sign's last are events
    grow = [0, 0.01, 0.02, 0.04, 0.08]
    swing = [0, 0.01, -0.012, 0.014, -0.017, 0.02]
    @test events(grow) == 2
    @test events([0, 0.01, 0.02, 0.03, 0.04]) == 2
    @test events(swing) == 2
    # after a large swing, smaller swings that widen are judged against their own
    @test events([0, 0.05, -0.04, 0.01, -0.012, 0.014, -0.017, 0.02]) == 2
    # none where the gap's sign has no speed, or the gap is too small to read
    @test events(grow; hs = 0.0) == 0
    @test events(swing; hs = 0.0, fs = 0.0) == 0
    @test events(swing; fs = 0.0) == 1
    @test events(1e-6 .* grow) == 0
    # a hump whose rise first quickens is dropped once it turns
    @test events([0, 0.01, 0.025, 0.045, 0.05, 0.04, 0.02]) == 0
    # a gap that recovers after a dip is not growth
    @test events([0, 0.05, 0.04, 0.045, 0.046]) == 0
    # a swing is judged against one before it only where that one cleared the floor
    @test events([-1e-13, 0.05, 0.04, -0.01, -0.004, 0.001]) == 0
    @test events([0, 1e-7, -1e-7, 0.05, 0.03, -0.006, -0.002, 0.0008]) == 0
    @test events([0, 1e-4, -1e-4, 0.05, 0.03, -0.006, -0.002, 0.0008]) == 0
    # the floor is the run's largest gap, in any sector and at any period
    for gs in (0.1 .* grow, swing)
        w = _DriftWatch(2)
        _watch_gap!(w, 2, 1.0, 2, 0.5, 0.5)
        @test isempty(_drift_events(watch(gs; w)))
        w = watch(gs; w = _DriftWatch(2))
        @test !isempty(_drift_events(w))
        _watch_gap!(w, 2, 1.0, 9, 0.5, 0.5)
        @test isempty(_drift_events(w))
    end
    # neither rule reads across a change in the exogenous paths
    @test events(grow; moves = (5,)) == 1
    @test events(grow; moves = (4,)) == 0
    @test events(swing; moves = (4,)) == 0
    @test events([0, -0.0081, 0.0021, 0.0018, -0.0496, -0.0367, 0.0237, 0.02]) == 1
    @test events([0, -0.0081, 0.0021, 0.0018, -0.0496, -0.0367, 0.0237, 0.02];
                 moves = (2, 3, 5, 7)) == 0
    # gaps gs read at probe gain r; `still` holds the paths, else they move every period
    function probed(gs, r; hs = 0.5, fs = 0.5, still = false, read = t -> true)
        w = _DriftWatch(1)
        gain = r isa Number ? (t -> r) : r
        for (t, g) in enumerate(gs)
            w.probed = read(t) ? t : 0
            w.first[1], w.probe[1] = g, g - (gain(t) - 1) * (t > 1 ? gs[t - 1] : 0.0)
            _watch_drivers!(w, [still ? 0.0 : Float64(t)], t)
            _watch_gain!(w, 1, g, t, hs, fs)
            _watch_gap!(w, 1, g, t, hs, fs)
        end
        return length(_drift_events(w))
    end
    # gaps the drift carries with gain r a period, each forced by `step`
    ar(r, n; step = t -> 0.001) = foldl((g, t) -> push!(g, r * g[end] + step(t)), 2:n;
                                        init = [0.0])
    # a four-period mean gain past the margin is reported, in either sign
    @test probed(ar(-1.1, 12), -1.1) == 5
    @test probed(ar(1.1, 12), 1.1) == 6
    @test probed(ar(-1.06, 16), -1.06) == 7
    @test probed(ar(-1.04, 16), -1.04) == 0
    # a damped loop is not, though the paths force its gaps to swing ever wider
    @test probed(ar(-0.9, 16), -0.9) == 0
    @test probed(ar(0.9, 16), 0.9) == 0
    @test probed(ar(-0.7, 14; step = t -> 0.001 * t * (-1)^t), -0.7) == 0
    # gains of either sign compound over the window
    mixed(t) = iseven(t) ? -1.5 : 0.8
    gm = foldl((g, t) -> push!(g, mixed(t) * g[end] + 0.001), 2:12; init = [0.0])
    @test probed(gm, mixed) == 7
    @test probed(gm, t -> iseven(t) ? -1.1 : 0.8) == 0
    # a window is sized by its smallest gap, which must clear the run's floor
    @test probed([0, 0.001, -0.0011, 0.00121, -0.00133, 0.1, -0.11, 0.121, -0.133], -1.1) == 0
    # and so is the window's last
    @test probed([0, 0.1, -0.11, 0.12, -0.005, 0.0], -1.1) == 0
    # nor where the gap's sign has no speed, the gap is too small to read, or a reading is missing
    @test probed(ar(-1.1, 12), -1.1; fs = 0.0) == 0
    @test probed(1e-4 .* ar(-1.1, 12), -1.1) == 0
    @test probed(ar(-1.1, 12), -1.1; read = t -> isodd(t)) == 0
    # a gain that turns high in the last readings is judged on all four
    @test probed(ar(-1.1, 12), t -> t <= 9 ? -0.5 : -1.3) == 0
    # growth under still paths is an event whatever the probe's gain
    @test probed(grow, 0.9; still = true) == 2
    @test probed(grow, 1.2; still = true) == 2
    @test probed(grow, -3.0; still = true) == 2
    # a gap beside one five times its size in its region and period is spillover
    function beside(k, n; regions = (1, 1), still = false, nofire = false)
        w = _DriftWatch(2, 2)
        gs = (ar(-1.1, n), k .* (nofire ? -abs.(ar(-0.5, n)) : ar(-0.5, n)))
        for t in 1:n
            w.probed = t
            _watch_drivers!(w, [Float64(t)], t)
            for j in 1:2
                g, r = gs[j], j == 1 ? -1.1 : -0.5
                h = j == 2 && still ? 0.0 : 0.5
                f = j == 2 && (still || nofire) ? 0.0 : 0.5
                w.first[j], w.probe[j] = g[t], g[t] - (r - 1) * (t > 1 ? g[t - 1] : 0.0)
                _watch_gain!(w, j, g[t], t, h, f, regions[j])
                _watch_gap!(w, j, g[t], t, h, f)
            end
        end
        return length(_drift_events(w))
    end
    @test beside(5.0, 12) == 0
    @test beside(1.0, 12) == 5
    # nor beside one in another region (only the run's floor limits it) or one the drift never moves
    @test beside(5.0, 12; regions = (1, 2)) == 1
    @test beside(3.0, 12; still = true) == 5
    @test beside(30.0, 12; regions = (1, 2), still = true) == 5
    # a neighbour that only hires still counts
    @test beside(5.0, 12; nofire = true) == 0
    @test beside(30.0, 12; regions = (1, 2), nofire = true) == 0
    # a path that moves by rounding alone is still, one that moves to or from Inf is not
    @test events(grow; path = t -> [t < 3 ? Inf : 1.2]) == events(grow; moves = (3,))
    @test events(grow; path = t -> [0.3, 0.3 + (iseven(t) ? eps(0.3) : 0.0)]) == 2
    @test events(grow; path = t -> [0.3, 0.3 + (iseven(t) ? 1e-9 : 0.0)]) == 0
    # the report names the run and counts its events, once
    dc(role, report = Ref(false)) = (; partial = true, watch = watch(grow), role, report,
                                     S = ["s"])
    tw = dc(:twin)
    @test_logs (:warn,
        r"steering twin diverges: 2 event\(s\) in 1 sector\(s\), the first in s at period 4"
    ) _drift_report(tw)
    @test_logs _drift_report(tw)
    @test_logs (:warn, r"drift of the run diverges") _drift_report(dc(:main))
    # the copies of one measurement warn once between them, those of another again
    tok = Ref(false)
    @test_logs (:warn, r"drift of a measurement copy diverges") _drift_report(dc(:copy, tok))
    @test_logs _drift_report(dc(:copy, tok))
    @test_logs (:warn, r"drift of a measurement copy diverges") _drift_report(dc(:copy))
end

@testset "homogeneity of the within-period system" begin
    # WINT is degree zero, so within a period the criterion is sigma = 1 alone
    d = load_data(datadir("small_one_region"))
    # the realised rule is a nominal level, so the real deficit keeps the system homogeneous
    mm = build(d, ModelOptions(deficit_closure = :real))
    out() = [value(mm.m[:Y][s]) for s in d.sectors]
    function dev(lc)
        reset_model!(mm)
        set_labour!(mm, lc)
        run_dynamics(mm, dynoff(n_periods = 1))
        y0 = out()
        fix(mm.m[:PFX], 2.0)
        solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
        y1 = out()
        fix(mm.m[:PFX], 1.0)
        return maximum(abs.(y1 .- y0))
    end
    for lc in (LabourClosure(), real_wage_curve(), fixed_real_wage(), phillips_real())
        @test dev(lc) < 1e-8
    end
    for lc in (fixed_nominal_wage(), nominal_wage_curve(), phillips_nominal())
        @test dev(lc) > 1e-4
    end
    pn = phillips_nominal(alpha = 0.4)
    @test (pn.alpha, pn.beta, pn.gamma, pn.sigma) == (0.4, WAGE_BETA_DEFAULT, 0.0, 0.0)
    @test phillips_nominal().alpha == PHILLIPS_ALPHA_DEFAULT
    # value() reports the last solve, so the restore is proved by a fresh run
    reset_model!(mm)
    set_labour!(mm, LabourClosure())
    @test all(isapprox.(run_dynamics(mm, dynoff(n_periods = 1)).agg.gdp, 1.0; atol = 1e-7))
end

@testset "wage-intercept and exchange-price paths" begin
    d = load_data(datadir("small_borrower"))
    RA, RB = d.regions
    shift(x) = (r, k, t) -> r == RA && t >= 2 ? x : 1.0
    go(lc, dyn; kw...) = run_dynamics(build(d, ModelOptions(; labour = lc, kw...)), dyn)
    reg(res, r, c) = res.regional[res.regional.region .== r, c]
    at(res, f, t) = getproperty(res, f)[getproperty(res, f).period .== t, :]
    base = go(fixed_nominal_wage(), dynoff(n_periods = 3))
    up = go(fixed_nominal_wage(), dynoff(n_periods = 3, wint = shift(1.01)))
    @test all(isapprox.(reg(up, RA, :wage)[2:end], 1.01; rtol = 1e-8))
    @test all(isapprox.(reg(up, RB, :wage), 1.0; rtol = 1e-8))
    @test all(reg(up, RA, :employment)[2:end] .< reg(base, RA, :employment)[2:end])
    @test at(up, :regional, 1).employment == at(base, :regional, 1).employment
    @test at(up, :sectoral, 1).output == at(base, :sectoral, 1).output
    dl(res, b = base) = log(reg(res, RA, :employment)[2] / reg(b, RA, :employment)[2])
    up2 = go(fixed_nominal_wage(), dynoff(n_periods = 2, wint = shift(1.02)))
    dn = go(fixed_nominal_wage(), dynoff(n_periods = 2, wint = shift(0.99)))
    @test 1.8 < dl(up2) / dl(up) < 2.2
    @test dl(up) < 0 < dl(dn)
    big = go(fixed_nominal_wage(), dynoff(n_periods = 2, wint = shift(1.10)))
    @test maximum(big.regional.period) == 2
    @test big.status.solves[2] == 2
    @test isapprox(reg(big, RA, :wage)[2], 1.10; rtol = 1e-8)
    @test 9 < dl(big) / dl(up) < 11
    cb = go(nominal_wage_curve(), dynoff(n_periods = 2))
    cv = go(nominal_wage_curve(), dynoff(n_periods = 2, wint = shift(1.01)))
    @test 1 < reg(cv, RA, :wage)[2] / reg(cb, RA, :wage)[2] < 1.01
    @test dl(up) < dl(cv, cb) < 0

    # a change of units in the period of the shift; later lags reprice budgets held in forex
    mh = build(d, ModelOptions(labour = fixed_nominal_wage(), deficit_closure = :real))
    hrun(; kw...) = (reset_model!(mh); run_dynamics(mh, dynoff(; n_periods = 2, kw...)))
    lvl = t -> t >= 2 ? 1.01 : 1.0
    h0 = hrun()
    h1 = hrun(wint = (r, k, t) -> lvl(t), pfx = lvl)
    hp = hrun(pfx = lvl)
    @test fix_value(MPSGE.get_variable(reset_model!(mh).m[:PFX])) == 1.0
    emp(x) = at(x, :regional, 2).employment
    out(x) = at(x, :sectoral, 2).output
    @test maximum(abs.(emp(h1) ./ emp(h0) .- 1)) < 1e-6
    @test maximum(abs.(out(h1) .- out(h0))) < 1e-6
    @test maximum(abs.(out(hp) .- out(h0))) > 1e-4
    # the benchmark restores the exchange price a previous run moved
    @test isapprox(hrun().sectoral.output, h0.sectoral.output; atol = 1e-8)

    sk = ModelOptions(skills = true, labour_slack = :by_skill, labour = fixed_nominal_wage())
    k1 = d.skills[1]
    rs = run_dynamics(build(d, sk), dynoff(n_periods = 2,
        wint = (r, k, t) -> r == RA && k == k1 && t >= 2 ? 1.01 : 1.0))
    for x in eachrow(at(rs, :skill, 2))
        @test isapprox(x.wage, (x.region, x.skill) == (RA, k1) ? 1.01 : 1.0; rtol = 1e-8)
    end

    @test_throws r"one intercept" run_dynamics(build(d, ModelOptions()), dynoff(n_periods = 2,
        wint = (r, k, t) -> k == k1 && t >= 2 ? 1.01 : 1.0))
    @test_throws r"without a wage curve" run_dynamics(
        build(d, ModelOptions(behavioural_regions = [RA])),
        dynoff(n_periods = 2, wint = (r, k, t) -> r == RB && t >= 2 ? 1.01 : 1.0))
    @test_throws r"must be positive" run_dynamics(build(d, ModelOptions()),
        dynoff(n_periods = 2, pfx = t -> t >= 2 ? 0.0 : 1.0))
end

@testset "per-skill unemployment and wage curves" begin
    d = load_data(datadir("example_big"))
    Rg = d.regions
    mopt(; kw...) = ModelOptions(trade = :mrio, skills = true; kw...)
    heads0 = [sum(d.emp0_skill[sectors_in(d, r), :]) for r in eachindex(Rg)]
    cut = dynoff(n_periods = 3,
        lref_skill = (r, k, t) -> (r == "RegionB" && k == "low" && t >= 2) ? 0.9 : 1.0)
    pls(mm, r, k) = value(mm.m[:PLS][r, k])
    urs(mm, r, k) = value(mm.m[:URS][r, k])

    # the default path is untouched: skills alone still replicates, heads reported
    rb = run_dynamics(build(d, mopt()), dynoff(n_periods = 3))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-6))
    @test isapprox(rb.regional.heads[1:length(Rg)], heads0; rtol = 1e-6)
    rt = run_dynamics(build(load_data(datadir("small_one_region")), ModelOptions()),
                      dynoff(n_periods = 1))
    @test all(iszero, rt.regional.heads)    # the table carries no heads

    # :by_skill, zero shocks: replication, URS at ur0 per (region, skill)
    @test !_same_opts(mopt(), mopt(labour_slack = :by_skill))
    bys = build(d, mopt(labour_slack = :by_skill))
    rz = run_dynamics(bys, dynoff(n_periods = 3))
    @test all(isapprox.(rz.sectoral.output, 1.0; atol = 1e-6))
    for r in Rg, k in SKILLS
        @test isapprox(urs(bys, r, k), UR0_DEFAULT; atol = 1e-6)
    end
    @test isapprox(rz.regional.heads[1:length(Rg)], heads0; rtol = 1e-6)
    @test all(isapprox.(rz.regional.unemployment, UR0_DEFAULT; atol = 1e-6))

    # a low-skill supply cut in RegionB lands on (RegionB, low) and nowhere else
    reset_model!(bys)
    rc = run_dynamics(bys, cut)
    dlow = pls(bys, "RegionB", "low") - 1
    ulow = UR0_DEFAULT - urs(bys, "RegionB", "low")
    @test dlow > 0 && ulow > 0              # its own wage rises, its own slack tightens
    for r in Rg, k in SKILLS
        (r, k) == ("RegionB", "low") && continue
        @test abs(pls(bys, r, k) - 1) < 0.2 * dlow
        @test abs(urs(bys, r, k) - UR0_DEFAULT) < 0.2 * ulow
    end
    frh = rc.regional.heads[findfirst(==("RegionB"), Rg):length(Rg):end]
    @test frh[2] < 0.997 * frh[1]           # RegionB heads fall with the cut
    for (ri, r) in enumerate(Rg)
        r == "RegionB" && continue
        h = rc.regional.heads[ri:length(Rg):end]
        @test isapprox(h[3], h[1]; rtol = 1e-3)
    end

    # per-skill ur0/beta vectors act; the scalar forms are unchanged
    v = build(d, mopt(labour_slack = :by_skill,
                      labour = LabourClosure(ur0 = [0.03, 0.05, 0.08])))
    rv = run_dynamics(v, dynoff(n_periods = 2))
    @test all(isapprox.(rv.sectoral.output, 1.0; atol = 1e-6))
    for r in Rg
        @test isapprox([urs(v, r, k) for k in SKILLS], [0.03, 0.05, 0.08]; atol = 1e-6)
    end
    s2 = build(d, mopt(labour_slack = :by_skill,
                       labour = LabourClosure(beta = [0.1, 0.1, 0.1])))
    @test isapprox(run_dynamics(s2, cut).sectoral.output, rc.sectoral.output;
                   rtol = 1e-6)             # vector beta == broadcast scalar
    bh = build(d, mopt(labour_slack = :by_skill,
                       labour = LabourClosure(beta = [1.0, 0.1, 0.1])))
    run_dynamics(bh, cut)
    @test pls(bh, "RegionB", "low") > pls(bys, "RegionB", "low")   # steeper curve: more wage,
    @test abs(urs(bh, "RegionB", "low") - UR0_DEFAULT) <      # less unemployment movement
          0.5 * abs(urs(bys, "RegionB", "low") - UR0_DEFAULT)

    # error paths
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        labour_slack = :by_skill))          # per-skill slack with no skills
    @test_throws Refusal build(d, mopt(labour_slack = :nope))
    @test_throws Refusal build(d, mopt(labour_slack = :by_skill,
        labour = LabourClosure(ur0 = [0.05, 0.05])))     # bad vector length
    @test_throws Refusal build(d, mopt(       # length 3 against 4 regions
        labour = LabourClosure(beta = [0.1, 0.1, 0.1])))
    plain = build(d, ModelOptions(trade = :mrio))
    @test_throws Refusal run_dynamics(plain, dynoff(n_periods = 2,
        lref_skill = (r, k, t) -> t >= 2 ? 0.9 : 1.0))   # loud, not ignored

    # composes with regional public agents and the carbon tax
    comp = build(d, mopt(labour_slack = :by_skill, public_agents = :regional,
                         carbon = :tax))
    rcp = run_dynamics(comp, dynoff(n_periods = 3))
    @test all(isapprox.(rcp.sectoral.output, 1.0; atol = 1e-6))
end

@testset "per-region ur0 and the wage-setting deflator" begin
    dp = load_data(datadir("example_small"))
    u = [0.031, 0.084, 0.06]                       # RegionA, RegionB, RoW
    @test dp.regions == ["RegionA", "RegionB", "RoW"]

    # a per-region rate replicates and is what the frame reports
    mr = build(dp, ModelOptions(trade = :mrio, labour = LabourClosure(ur0 = u)))
    rr = run_dynamics(mr, dynoff(n_periods = 2))
    @test all(isapprox.(rr.sectoral.output, 1.0; atol = 1e-8))
    @test isapprox(rr.regional.unemployment[1:3], u; atol = 1e-7)
    @test !_same_opts(ModelOptions(trade = :mrio),
                      ModelOptions(trade = :mrio, labour = LabourClosure(ur0 = u)))

    # ur0 sizes the response: the same shock at a higher benchmark rate costs more jobs
    dt = load_data(datadir("small_one_region"))
    shock = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.6 : 0.0,
                   closure = Dict(dt.regions[1] => :scarred))
    loss(x) = (e = run_dynamics(build(dt, ruleopts(labour = LabourClosure(ur0 = x))),
                                shock).regional.employment; 1 - minimum(e) / e[1])
    @test loss(0.084) > 1.4 * loss(0.031)

    # a (region, skill) matrix keys both axes
    de = load_data(datadir("example_big"))
    U = repeat([0.08, 0.04, 0.05, 0.06], 1, 3) .* [1.4 1.0 0.7]
    mm = build(de, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                labour = LabourClosure(ur0 = U)))
    rm = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(rm.sectoral.output, 1.0; atol = 1e-6))
    for (ri, r) in enumerate(de.regions), (ki, k) in enumerate(SKILLS)
        @test isapprox(value(mm.m[:URS][r, k]), U[ri, ki]; atol = 1e-6)
    end
    # every tier sits on its own benchmark, so the reported heads match a flat run
    rf = run_dynamics(build(de, ModelOptions(trade = :mrio, skills = true,
                            labour_slack = :by_skill)), dynoff(n_periods = 2))
    @test isapprox(rm.regional.heads, rf.regional.heads; rtol = 1e-9)

    # the deflator: :consumer_price replicates, and is a distinct model
    mc = build(dp, ModelOptions(labour = LabourClosure(deflator = :consumer_price)))
    @test all(isapprox.(run_dynamics(mc, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-8))
    @test !_same_opts(ModelOptions(),
                      ModelOptions(labour = LabourClosure(deflator = :consumer_price)))

    # under les the consumer price is a third index again, and still replicates
    dl = les_data(datadir("example_small"))
    ml = build(dl, ModelOptions(les = true, labour = LabourClosure(deflator = :consumer_price)))
    @test all(isapprox.(run_dynamics(ml, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-8))

    # a VAT-financed consolidation reaches wage setting only under :consumer_price
    own(s, c) = s[s.region .== dp.regions[1], c]
    vat(defl) = (m = build(dp, ModelOptions(fiscal = :balanced, fiscal_instrument = :tc,
                                            labour = LabourClosure(deflator = defl)));
                 s = own(run_dynamics(m, dynoff(n_periods = 3,
                        gdef_path = (r, t) -> t >= 2 ? 0.0 : dp.govdef0)).regional, :unemployment);
                 s[end] - s[1])
    @test vat(:consumer_price) > 3 * abs(vat(:cpi))     # dearer basket, higher wage claims

    # the deflator also enters the wage-intercept recursion, which needs alpha > 0
    lag(defl) = run_dynamics(build(dp, ModelOptions(labour = LabourClosure(alpha = 0.5,
                                       gamma = 1.0, deflator = defl))),
                             dynoff(n_periods = 4,
                                    epsilon = (r, t) -> 2 <= t <= 3 ? 0.6 : 0.0)
                            ).regional.unemployment
    @test !isapprox(lag(:cpi), lag(:consumer_price); atol = 1e-6)

    # gamma reaches the model only through the lagged deflator, so it must move the path
    wint(g) = run_dynamics(build(dp, ModelOptions(labour = LabourClosure(alpha = 0.5,
                                   gamma = g, deflator = :consumer_price))),
                           dynoff(n_periods = 4,
                                  epsilon = (r, t) -> 2 <= t <= 3 ? 0.6 : 0.0)
                          ).regional.unemployment
    @test !isapprox(wint(0.0), wint(1.0); atol = 1e-6)

    # the frame carries both candidate deflators, so either wage curve can be reproduced
    rw = run_dynamics(build(dp, ModelOptions(labour = LabourClosure(
                                deflator = :consumer_price))),
                      dynoff(n_periods = 3,
                             epsilon = (r, t) -> t == 2 ? 0.6 : 0.0)).regional
    @test !isapprox(rw.consumer_price, rw.cpi; atol = 1e-6)

    # both are structural: a built model refuses either
    ms = build(dp, ModelOptions())
    @test_throws Refusal set_labour!(ms, LabourClosure(ur0 = 0.07))
    @test_throws Refusal set_labour!(ms, LabourClosure(deflator = :consumer_price))

    # :data reads the observed rate, and replicates on it
    @test isapprox(de.ur_rate_r[1:3], [0.073, 0.031, 0.041];
                   atol = 1e-9)  # RegionB, RegionA, RegionC
    @test isnan(de.ur_rate_r[4])                                           # RoW: none
    md = build(de, ModelOptions(trade = :mrio, labour = LabourClosure(ur0 = :data)))
    rd = run_dynamics(md, dynoff(n_periods = 2))
    @test all(isapprox.(rd.sectoral.output, 1.0; atol = 1e-6))
    @test isapprox(rd.regional.unemployment[1:3], de.ur_rate_r[1:3]; atol = 1e-7)
    @test isapprox(rd.regional.unemployment[4], UR0_DEFAULT; atol = 1e-7)   # falls back

    # :data keys regions, not skills, when the slack is split by skill
    ds = build(de, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                labour = LabourClosure(ur0 = :data)))
    run_dynamics(ds, dynoff(n_periods = 2))
    for (ri, r) in enumerate(de.regions), k in SKILLS
        want = isnan(de.ur_rate_r[ri]) ? UR0_DEFAULT : de.ur_rate_r[ri]
        @test isapprox(value(ds.m[:URS][r, k]), want; atol = 1e-6)
    end

    # error paths
    @test_throws Refusal build(dp, ModelOptions(labour = LabourClosure(ur0 = :data)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(ur0 = [0.05, 0.05])))     # per-region, wrong length
    @test_throws Refusal build(dp, ModelOptions(labour = LabourClosure(ur0 = 0.0)))
    @test_throws Refusal build(dp, ModelOptions(labour = LabourClosure(ur0 = 1.0)))
    @test_throws Refusal build(dp,
        ModelOptions(labour = LabourClosure(ur0 = :nonsense)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,   # wrong size
        labour = LabourClosure(ur0 = [0.05 0.05 0.05; 0.05 0.05 0.05])))
    @test_throws Refusal build(dp,
        ModelOptions(labour = LabourClosure(deflator = :nope)))
    for bad in (LabourClosure(alpha = -0.1), LabourClosure(alpha = 1.5),
                LabourClosure(beta = -0.1), LabourClosure(gamma = 2.0),
                LabourClosure(sigma = -1.0))
        @test_throws Refusal build(dp, ModelOptions(labour = bad))
        @test_throws Refusal set_labour!(ms, bad)
    end
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour_slack = :by_skill, skills = true,
        labour = LabourClosure(beta = [0.1, -0.1, 0.1])))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,   # skill columns
        labour = LabourClosure(ur0 = [0.03 0.05 0.08; 0.03 0.05 0.08; 0.03 0.05 0.08])))
end

@testset "labour market block" begin
    d1 = load_data(datadir("small_one_region"))
    d2 = load_data(datadir("small_open"))    # on example_small RoW takes RegionA's migrants
    r0 = d1.regions[1]
    RA, RB = d2.regions
    remp(res, r) = res.regional[res.regional.region .== r, :employment]
    eps1 = dynoff(n_periods = 3, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)

    # participation: a demand shock cuts the wage and labour force, so employment falls further
    @test !_same_opts(ModelOptions(), ModelOptions(participation = :elastic))
    mf = build(d1, ModelOptions())
    rf = run_dynamics(mf, eps1)
    mp = build(d1, ModelOptions(participation = :elastic))
    rp = run_dynamics(mp, dynoff(n_periods = 3))
    @test all(isapprox.(rp.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rp.agg.gdp, 1.0; atol = 1e-6))
    @test isapprox(value(mp.m[:PART][r0]), 1.0; atol = 1e-6)
    reset_model!(mp)
    re = run_dynamics(mp, eps1)
    @test value(mp.m[:PART][r0]) < 0.9997
    @test remp(re, r0)[end] < 0.9998 * remp(rf, r0)[end]
    # the shock ends at t = 3, so participation and employment recover in the fourth period
    p3 = value(mp.m[:PART][r0])
    eps4 = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    reset_model!(mp)
    r4 = run_dynamics(mp, eps4)
    @test p3 < value(mp.m[:PART][r0]) < 1 && remp(r4, r0)[4] > remp(r4, r0)[3]
    # the rule's lagged consumption carries the fall into the fourth period
    rfr = run_dynamics(build(d1, ruleopts()), eps4)
    mpr = build(d1, ruleopts(participation = :elastic))
    @test all(isapprox.(run_dynamics(mpr, dynoff(n_periods = 3)).sectoral.output, 1.0;
                        atol = 1e-6))
    reset_model!(mpr)
    rer = run_dynamics(mpr, eps4)
    @test value(mpr.m[:PART][r0]) < 0.9997
    @test remp(rer, r0)[end] < 0.9998 * remp(rfr, r0)[end]
    # per-tier participation: on one tier it is the regional form, and a tier shock moves its own
    dg = load_data(datadir("small_one_region"); skill_groups = ["all" => SKILLS])
    og(p) = ModelOptions(skills = true, participation = p)
    rge = run_dynamics(build(dg, og(:elastic)), eps1)
    rgk = run_dynamics(build(dg, og(:by_skill)), eps1)
    @test rgk.regional.employment ≈ rge.regional.employment rtol = 1e-10
    mk = build(d1, ModelOptions(skills = true, participation = :by_skill))
    partk(mm) = [value(mm.m[:PART][r0, k]) for k in d1.skills]
    rk = run_dynamics(mk, dynoff(n_periods = 3))
    @test all(isapprox.(rk.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(partk(mk), 1.0; atol = 1e-6))
    reset_model!(mk)
    run_dynamics(mk, dynoff(n_periods = 3,
        phils = (s, k, t) -> t >= 2 && k == d1.skills[end] ? 0.9 : 1.0))
    p = partk(mk)
    @test p[end] < 1 - 1e-3 && all(p[1:end-1] .> 1)

    # sectoral CET labour: one wage at benchmark, dispersed under a sector-specific shock
    @test !_same_opts(ModelOptions(), ModelOptions(labour_mobility = :cet))
    plj(mm) = [value(mm.m[:PLJ][i]) for i in 1:count(>(0), d1.l0)]
    mc = build(d1, ModelOptions(labour_mobility = :cet))
    rc = run_dynamics(mc, dynoff(n_periods = 3))
    @test all(isapprox.(rc.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rc.agg.gdp, 1.0; atol = 1e-6))
    @test all(isapprox.(plj(mc), 1.0; atol = 1e-6))
    sj = d1.sectors[argmax(d1.l0)]
    reset_model!(mc)
    rcs = run_dynamics(mc, dynoff(n_periods = 3,
        phil = (s, t) -> s == sj && t >= 2 ? 0.9 : 1.0))
    @test all(isapprox.(rcs.sectoral[rcs.sectoral.period .== 1, :output], 1.0;
                        atol = 1e-6))
    @test maximum(plj(mc)) - minimum(plj(mc)) > 0.01

    # flow migration: labour leaves the region whose wage falls; phil > 1 is the adverse shock
    sA = Set(d2.sectors[sectors_in(d2, 1)])
    philA = (s, t) -> s in sA && t >= 2 ? 1.1 : 1.0
    mig(np; kw...) = dynoff(; n_periods = np, migration = :flow,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05, kw...)
    m2 = build(d2, ModelOptions())
    rr = run_dynamics(m2, mig(3))
    @test all(isapprox.(rr.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rr.agg.gdp, 1.0; atol = 1e-6))
    reset_model!(m2)
    rn = run_dynamics(m2, dynoff(n_periods = 4, phil = philA))
    @test rn.regional[rn.regional.region .== RA, :wage][end] < 0.99   # the signal
    reset_model!(m2)
    rm = run_dynamics(m2, mig(4, phil = philA))
    @test remp(rm, RA)[end] < 0.995 * remp(rn, RA)[end]
    @test remp(rm, RB)[end] > 1.0005 * remp(rn, RB)[end]
    reset_model!(m2)   # inflow with zero elasticities is a legitimate path
    ri = run_dynamics(m2, dynoff(n_periods = 3, migration = :flow,
        mig_inflow = (r, t) -> r == RA && t >= 2 ? 0.02 : 0.0))
    @test remp(ri, RA)[end] > 1.01 * remp(ri, RA)[1]

    # per-skill migration on per-skill wages, composed with skills x sectoral CET
    ms = build(d2, ModelOptions(skills = true, labour_mobility = :cet))
    rs = run_dynamics(ms, dynoff(n_periods = 3, migration = :by_skill,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05))
    @test all(isapprox.(rs.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rs.agg.gdp, 1.0; atol = 1e-6))
    reset_model!(ms)
    bs0 = run_dynamics(ms, dynoff(n_periods = 4, phil = philA))
    reset_model!(ms)
    bs1 = run_dynamics(ms, dynoff(n_periods = 4, phil = philA,
        migration = :by_skill, mig_wage_elast = 0.05, mig_ur_elast = 0.05))
    @test remp(bs1, RA)[end] < 0.995 * remp(bs0, RA)[end]
    @test remp(bs1, RB)[end] > 1.0005 * remp(bs0, RB)[end]

    # error paths
    @test_throws Refusal run_dynamics(mf, dynoff(n_periods = 2,
        migration = :flow, mig_wage_elast = 1.0))       # one region
    @test_throws Refusal run_dynamics(m2, dynoff(n_periods = 2,
        migration = :by_skill, mig_wage_elast = 1.0))   # per-skill scales need skills
    @test_throws Refusal run_dynamics(m2, dynoff(n_periods = 2,
        migration = :nope))
    @test_throws Refusal build(d1, ModelOptions(participation = :nope))
    @test_throws Refusal build(d1, ModelOptions(part_elasticity = [0.1, 0.2]))
    @test_throws Refusal build(d1, ModelOptions(participation = :by_skill))   # needs skills
    @test_throws Refusal build(d1, ModelOptions(skills = true, participation = :by_skill,
                                                part_elasticity = ones(2, 2)))
    @test_throws Refusal build(d1, ModelOptions(skills = true, participation = :elastic,
                                                part_elasticity = ones(1, 3)))
    @test_throws Refusal build(d1, ModelOptions(labour_mobility = :nope))
end

@testset "labour mobility composes with KLEMS, the cell splice and regional public agents" begin
    dp = load_data(datadir("example_small"))
    for o in (ModelOptions(trade = :mrio, production = :klems, labour_mobility = :cet),
              ModelOptions(trade = :mrio, armington = :cell, labour_mobility = :cet),
              ModelOptions(trade = :mrio, participation = :elastic,
                           public_agents = :regional))
        r1 = run_dynamics(build(dp, o), dynoff(n_periods = 1))
        @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
    end
end

@testset "labour transformation elasticity keyed per (region, skill)" begin
    dp = load_data(datadir("example_small"))
    E = [0.5, 2.0, 1.0]
    mm = build(dp, ModelOptions(trade = :mrio, labour_mobility = :cet,
                                esub_lab_cet = E))
    # LTK is region-major, one tier without skills
    @test [value(MPSGE.elasticity(mm.m[:LT][i], :t)) for i in 1:3] == E
    rl = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(rl.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rl.agg.gdp, 1.0; atol = 1e-6))
    elm = [0.5 1.0 1.5; 2.0 2.5 3.0; 1.2 1.4 1.6]
    ms = build(dp, ModelOptions(trade = :mrio, skills = true, labour_mobility = :cet,
                                esub_lab_cet = elm))
    @test [value(MPSGE.elasticity(ms.m[:LT][i], :t)) for i in 1:9] == vec(elm')
    # a bare skill vector keys the tiers under labour_axis = :skill
    mk = build(dp, ModelOptions(trade = :mrio, skills = true, labour_mobility = :cet,
                                esub_lab_cet = [0.5, 1.0, 1.5],
                                labour = LabourClosure(labour_axis = :skill)))
    @test [value(MPSGE.elasticity(mk.m[:LT][i], :t)) for i in 1:9] ==
          repeat([0.5, 1.0, 1.5], 3)
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour_mobility = :cet, esub_lab_cet = [1.0, 2.0]))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour_mobility = :cet, esub_lab_cet = fill(1.5, 2, 2)))
end

@testset "migration pool scoped by mig_regions" begin
    dp = load_data(datadir("example_small"))
    mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve()))
    shk = (; epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0, anchor = :off)
    rs = run_dynamics(mm, dynoff(; n_periods = 3, migration = :flow,
        mig_regions = ["RegionA", "RegionB"], mig_wage_elast = 0.05, mig_ur_elast = 0.05,
        shk...))
    R = length(dp.regions)
    rowix = findfirst(==("RoW"), dp.regions)
    # the pool excludes RoW: its labour stock never moves
    @test all(rs.regional.mig_scale[rowix:R:end] .== 1.0)
    deix = findfirst(==("RegionA"), dp.regions)
    @test rs.regional.mig_scale[2R + deix] != 1.0
    reset_model!(mm)
    @test_throws Refusal run_dynamics(mm, dynoff(; n_periods = 2,
        migration = :flow, mig_regions = ["RegionA"], mig_wage_elast = 0.05, shk...))
    @test_throws Refusal run_dynamics(mm, dynoff(; n_periods = 2,
        migration = :flow, mig_regions = ["RegionA", "XX"], mig_wage_elast = 0.05, shk...))
    @test_throws Refusal run_dynamics(mm, dynoff(; n_periods = 2,
        mig_regions = ["RegionA", "RegionB"], shk...))
end

@testset "passive regions carry no labour-market apparatus" begin
    dp = load_data(datadir("example_small"))
    rowix = findfirst(==("RoW"), dp.regions)
    R = length(dp.regions)
    n = length(dp.sectors)
    eps = (r, t) -> (r == "RegionA" && t == 2) ? 0.05 : 0.0
    for pl in (:fixed, :elastic)
        mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve(),
            behavioural_regions = ["RegionA", "RegionB"], passive_labour = pl))
        @test_throws Exception mm.m[:UR]["RoW"]
        rp = run_dynamics(mm, dynoff(n_periods = 3, anchor = :off, epsilon = eps))
        @test all(isapprox.(rp.sectoral.output[1:n], 1.0; atol = 1e-6))
        @test all(rp.regional.unemployment[rowix:R:end] .== 0.0)
        emp = rp.regional.employment[rowix:R:end]
        pl == :fixed ? (@test emp[3] ≈ emp[1]) : (@test emp[3] != emp[1])
    end
    # a passive region's benchmark rate is reported wage-bill-weighted, like every other
    U = fill(0.05, R, 3); U[rowix, :] .= [0.02, 0.05, 0.11]
    mb = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
        behavioural_regions = ["RegionA", "RegionB"], labour = LabourClosure(ur0 = U)))
    rb = run_dynamics(mb, dynoff(n_periods = 1, passive_unemployment = :benchmark))
    wk = [sum(dp.l0_skill[sectors_in(dp, rowix), k]) for k in 1:3]
    @test rb.regional.unemployment[rowix] ≈ sum(wk .* U[rowix, :]) / sum(wk)
    @test !(rb.regional.unemployment[rowix] ≈ sum(U[rowix, :]) / 3)
    # the migration pool must not include a passive region
    mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve(),
        behavioural_regions = ["RegionA", "RegionB"]))
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 2,
        anchor = :off, migration = :flow, mig_regions = ["RegionA", "RoW"],
        mig_wage_elast = 0.05))
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 2,
        anchor = :off, migration = :flow, mig_wage_elast = 0.05))
    @test_throws Refusal build(dp, ModelOptions(behavioural_regions = String[]))
    @test_throws Refusal build(dp, ModelOptions(behavioural_regions = ["XX"]))
    @test_throws Refusal build(dp, ModelOptions(passive_labour = :nope))
end

@testset "observed income-tax rate and migration state" begin
    de = load_data(datadir("example_big"))
    me = build(de, ModelOptions(trade = :mrio))
    rd = run_dynamics(me, dynoff(n_periods = 2, income_tax_rate = :data,
        epsilon = (r, t) -> t == 2 ? 0.02 : 0.0))
    reset_model!(me)
    r0 = run_dynamics(me, dynoff(n_periods = 2,
        epsilon = (r, t) -> t == 2 ? 0.02 : 0.0))
    @test rd.agg.consumption[2] < r0.agg.consumption[2]   # the observed tax bites
    @test_throws Refusal run_dynamics(me, dynoff(n_periods = 2,
        income_tax_rate = :nope))
    @test_throws Refusal run_dynamics(me, dynoff(n_periods = 2,
        income_tax_rate = 1.5))
    dp = load_data(datadir("example_small"))
    @test_throws Refusal run_dynamics(build(dp, ModelOptions()),
        dynoff(n_periods = 2, income_tax_rate = :data))

    mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve()))
    rs = run_dynamics(mm, dynoff(n_periods = 3, migration = :flow,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0))
    # the compounded stock is reported, zero-sum over regions in persons
    @test "mig_scale" in names(rs.regional)
    lw = [sum(dp.emp0_skill[sectors_in(dp, ri), :]) / (1 - mm.u0[ri, 1])
          for ri in eachindex(dp.regions)]
    lf3 = rs.regional.mig_scale[2 * length(dp.regions) + 1:3 * length(dp.regions)]
    @test !all(lf3 .≈ 1.0)
    @test sum(lw .* lf3) ≈ sum(lw) rtol = 1e-6
    # an explosive elasticity errors loudly instead of crashing on log
    reset_model!(mm)
    @test_throws RunStop run_dynamics(mm, dynoff(n_periods = 6,
        migration = :flow, mig_wage_elast = 40.0, mig_ur_elast = 40.0,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.2 : 0.0))
end

@testset "migration conserves persons in the pool" begin
    d = load_data(datadir("example_small"))
    R, K = length(d.regions), length(SKILLS)
    U = [0.03 0.06 0.09; 0.08 0.05 0.04; 0.05 0.07 0.06]
    mm = build(d, ModelOptions(skills = true, labour_slack = :by_skill,
                               labour = LabourClosure(ur0 = U)))
    S1 = Set(d.sectors[sectors_in(d, 1)])
    dc = _start_run(mm, dynoff(n_periods = 3, migration = :by_skill,
        mig_signal = :harris_todaro, mig_wage_elast = 0.25,
        phil = (s, t) -> t >= 2 && s in S1 ? 1.05 : 1.0))
    for t in 1:3
        _period!(dc, t) || break
    end
    P = dc.pop_s
    @test maximum(abs.(P .- 1)) > 1e-6
    h = [sum(d.emp0_skill[sectors_in(d, ri), k]) for ri in 1:R, k in 1:K]
    n0 = h ./ (1 .- U)
    @test all(isapprox(sum(n0[:, k] .* P[:, k]), sum(n0[:, k]); rtol = 1e-10) for k in 1:K)
    @test !all(isapprox(sum(h[:, k] .* P[:, k]), sum(h[:, k]); rtol = 1e-10) for k in 1:K)
    @test_throws r"carries none" run_dynamics(build(load_data(datadir("small_borrower")),
                                                    ModelOptions()),
        dynoff(n_periods = 2, migration = :flow, mig_wage_elast = 0.05))
end

@testset "payroll-tax wedge" begin
    dt = load_data(datadir("small_one_region"))
    dp = load_data(datadir("example_small"))
    de = load_data(datadir("example_big"))
    r0 = dt.regions[1]

    # observed rates ride the schema metadata
    for (r, v) in (("RegionB", 0.32087), ("RegionA", 0.32065), ("RegionC", 0.11575))
        @test de.pay_tax_rate_r[findfirst(==(r), de.regions)] ≈ v atol = 1e-5
    end
    @test isnan(de.pay_tax_rate_r[findfirst(==("RoW"), de.regions)])
    @test all(isnan, dt.pay_tax_rate_r)
    @test !_same_opts(ModelOptions(), ModelOptions(payroll_tax = 0.0))

    # the default path is untouched
    m0 = build(dt, ruleopts())
    rb = run_dynamics(m0, dynoff(n_periods = 3))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-8))

    # a nonzero benchmark rate replicates; the take is carved out of the deficit
    mp = build(dt, ruleopts(payroll_tax = 0.2, deficit_closure = :anticipated))
    rp = run_dynamics(mp, dynoff(n_periods = 3))
    @test all(isapprox.(rp.sectoral.output, 1.0; atol = 1e-6))
    take = 0.2 * sum(dt.l0)
    @test value(m0.m[:GDEF]) - value(mp.m[:GDEF]) ≈ take rtol = 1e-8
    tyrev = sum(value(mp.m[:ty][s]) * value(mp.m[:PD][s]) * dt.x0[j] *
                value(mp.m[:Y][s]) for (j, s) in enumerate(dt.sectors))
    @test value(mp.m[:GOVT]) ≈ value(mp.m[:GDEF]) + tyrev +
          dt.tc0[1] * value(mp.m[:CBUD][r0]) + take rtol = 1e-8
    # rule income is take-home: labour income scaled, profits untouched
    @test rp.regional.income[1] / rb.regional.income[1] ≈
          (0.8 * sum(dt.l0) + dt.pish_r[1] * sum(dt.kd0)) /
          (sum(dt.l0) + dt.pish_r[1] * sum(dt.kd0)) rtol = 1e-6

    # an unchanged rate makes the receipts swap a no-op against a deficit priced off period 1
    reset_model!(mp)
    run_dynamics(mp, dynoff(n_periods = 2))
    gd = value(mp.m[:GDEF])
    reset_model!(mp)
    run_dynamics(mp, dynoff(n_periods = 2, lref = (r, t) -> t >= 2 ? 1.05 : 1.0))
    @test value(mp.m[:GDEF]) ≈ gd rtol = 1e-9

    # per-region: each government's deficit falls by its own region's take
    iopt = (trade = :mrio, public_agents = :regional, tax_incidence = :source_region)
    mb = build(dp, ModelOptions(; iopt...))
    mr = build(dp, ModelOptions(; iopt..., payroll_tax = 0.25))
    run_dynamics(mb, dynoff(n_periods = 3))
    rr = run_dynamics(mr, dynoff(n_periods = 3))
    @test all(isapprox.(rr.sectoral.output, 1.0; atol = 1e-6))
    for (ri, r) in enumerate(dp.regions)
        @test value(mb.m[:GDEF][r]) - value(mr.m[:GDEF][r]) ≈
              0.25 * sum(dp.l0[sectors_in(dp, ri)]) rtol = 1e-8
    end
    # without the anchor scale the guard still refuses the lagged unanchored closure
    @test_throws r"price_anchor = :index" run_dynamics(build(dp, ModelOptions(; iopt...,
        payroll_tax = 0.25, price_anchor = :none)), DynOptions(n_periods = 2))

    # :data carves each region's observed rate (RoW NaN -> 0); no benefits, so the wedge alone
    eb = build(de, ModelOptions(; iopt..., benefit_share = 0.0))
    ep = build(de, ModelOptions(; iopt..., payroll_tax = :data, benefit_share = 0.0))
    run_dynamics(eb, dynoff(n_periods = 3))
    re = run_dynamics(ep, dynoff(n_periods = 3))
    @test all(isapprox.(re.sectoral.output, 1.0; atol = 1e-6))
    for (ri, r) in enumerate(de.regions)
        rate = isnan(de.pay_tax_rate_r[ri]) ? 0.0 : de.pay_tax_rate_r[ri]
        @test value(eb.m[:GDEF][r]) - value(ep.m[:GDEF][r]) ≈
              rate * sum(de.l0[sectors_in(de, ri)]) atol = 1e-8 * sum(de.l0)
    end

    # the carve preserves an observed savings rate, the take moving the wedge
    dd = load_data(datadir("example_big"); savings_source = :data)
    ed = build(dd, ruleopts(; iopt..., payroll_tax = :data))
    @test ed.d.sav_rate_r == dd.sav_rate_r
    @test ed.d.bhi_r == dd.bhi_r
    rates = [isnan(x) ? 0.0 : x for x in dd.pay_tax_rate_r]
    @test any(rates .> 0)                    # a rate-free fixture would make this vacuous
    @test ed.d.wedge_r ≈ dd.wedge_r .+
          rates .* [sum(dd.l0[sectors_in(dd, ri)]) for ri in eachindex(dd.regions)]
    rd = run_dynamics(ed, dynoff(n_periods = 3))
    @test all(isapprox.(rd.sectoral.output, 1.0; atol = 1e-6))

    # a driven rate opens the wedge; receipts are anticipated
    mz = build(dt, ModelOptions(payroll_tax = 0.0))
    rz = run_dynamics(mz, dynoff(n_periods = 4,
        payroll_tax = (r, t) -> t >= 2 ? 0.1 : 0.0))
    @test maximum(rz.agg.period) == 4
    @test all(isapprox.(rz.sectoral.output[1:length(dt.sectors)], 1.0; atol = 1e-6))
    tau = value(mz.m[:PTX][r0])
    @test tau ≈ 0.1 / 0.9 rtol = 1e-12
    pl, cpi = value(mz.m[:PL][r0]), cpi_index(mz, r0)
    @test pl / cpi < 0.99                 # take-home wage falls in real terms
    @test pl * (1 + tau) / cpi > 1.01     # gross labour cost rises in real terms
    @test value(mz.m[:UR][r0]) > UR0_DEFAULT + 0.01
    @test rz.agg.government[2] < 1.02 && rz.agg.government[2] > 0.93
    rec = tau * pl * sum(dt.l0) * value(mz.m[:LSC][r0]) *
          (1 - value(mz.m[:UR][r0])) / (1 - UR0_DEFAULT)
    @test rec > 0                          # receipts reach the government
    @test value(mz.m[:GDEF]) < value(m0.m[:GDEF]) - 0.5 * rec

    # composes with the sector-wage CET transform
    mc = build(dt, ModelOptions(labour_mobility = :cet, payroll_tax = 0.2))
    rc = run_dynamics(mc, dynoff(n_periods = 2))
    @test all(isapprox.(rc.sectoral.output, 1.0; atol = 1e-6))

    # error paths
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        payroll_tax = :data))              # fixture carries no observed rates
    @test_throws Refusal run_dynamics(m0,
        dynoff(n_periods = 2, payroll_tax = (r, t) -> 0.1))   # no wedge built
    reset_model!(mz)
    @test_throws Refusal run_dynamics(mz,
        dynoff(n_periods = 2, payroll_tax = (r, t) -> 1.5))   # rate outside [0, 1)
    @test_throws Refusal build(dt, ModelOptions(payroll_tax = 1.2))
    @test_throws Refusal build(dt, ModelOptions(payroll_tax = [0.1, 0.2]))
    @test_throws Refusal build(dt, ModelOptions(payroll_tax = :nope))
end

@testset "the observed-rate substitutions announce themselves" begin
    de = load_data(datadir("example_big"))       # RoW carries none of the four rates
    iopt = (trade = :mrio, public_agents = :regional)
    @test_logs (:warn, r"^ur0 = :data: no observed rate for RoW;") begin
        build(de, ModelOptions(; iopt..., labour = LabourClosure(ur0 = :data)))
    end
    test_warns(r"^payroll_tax = :data: no observed rate for RoW;",
               r"^benefit_share = :data: no observed benefits for RoW;") do
        build(de, ModelOptions(; iopt..., payroll_tax = :data))
    end
    test_warns(r"^savings_source = :data: no observed rate for RoW;"; allow = LOAD_NOTES) do
        load_data(datadir("example_big"); savings_source = :data)
    end
    mi = build(de, ModelOptions(; iopt...))
    @test_logs (:warn, r"^income_tax_rate = :data: no observed rate for RoW;") begin
        run_dynamics(mi, dynoff(n_periods = 2, income_tax_rate = :data))
    end
end

@testset "ur0 = :data_skill takes the tier rate, then the regional rate, then the default" begin
    de = load_data(datadir("example_big"))
    @test de.regions == ["RegionB", "RegionA", "RegionC", "RoW"] && de.skills == SKILLS
    @test size(de.ur_rate_rk) == (4, 3) && all(isnan, de.ur_rate_rk)
    @test length(de.ur_floor_k) == 3 && all(isnan, de.ur_floor_k)
    df = load_data(fixture_with("example_big", md -> md["unemployment_floor_high"] = "0.009"))
    @test isnan(df.ur_floor_k[1]) && isnan(df.ur_floor_k[2]) && df.ur_floor_k[3] == 0.009
    lab(; kw...) = LabourClosure(; ur0 = :data_skill, kw...)
    sk = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill, labour = lab())
    M = [0.09 0.07 0.04; NaN 0.03 0.02; 0.05 0.04 0.03; NaN 0.06 NaN]
    dk = _with(de; ur_rate_rk = M)
    u = @test_logs (:warn, r"no tier rate for RegionA low; using the regional rate") (:warn,
        r"no observed rate for RoW low, RoW high; using UR0_DEFAULT") ur0_matrix(dk, sk)
    @test u ≈ [0.09 0.07 0.04; 0.031 0.03 0.02; 0.05 0.04 0.03; UR0_DEFAULT 0.06 UR0_DEFAULT]
    @test_throws r"ur0_missing = :error refuses the default" ur0_matrix(dk,
        ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                     labour = lab(ur0_missing = :error)))
    dr = _with(de; ur_rate_rk = [M[1:3, :]; 0.05 0.06 0.07])
    @test_logs (:warn, r"no tier rate for RegionA low") ur0_matrix(dr,
        ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                     labour = lab(ur0_missing = :error)))
    u0 = @test_logs (:warn, r"no tier rate for RegionB low") (:warn,
        r"no observed rate for RoW low, RoW med, RoW high") ur0_matrix(de, sk)
    @test u0 ≈ repeat(replace(de.ur_rate_r, NaN => UR0_DEFAULT), 1, 3)
    @test_throws r"needs observed unemployment rates" ur0_matrix(
        _with(de; ur_rate_r = fill(NaN, 4)), sk)
    reg = ModelOptions(trade = :mrio, labour = lab())
    full = [0.09 0.07 0.04; 0.04 0.03 0.02; 0.05 0.04 0.03; 0.05 0.06 0.07]
    @test_throws r"skill columns differ" ur0_matrix(_with(de; ur_rate_rk = full), reg)
    eq = repeat([0.05, 0.04, 0.03, 0.06], 1, 3)
    @test ur0_matrix(_with(de; ur_rate_rk = eq), reg) ≈ eq
    g = _group_rates([0.1 0.05 0.02; 0.08 NaN 0.03], [180.0 95.0 98.0; 10.0 10.0 0.0],
                     [[1, 2], [3]])
    @test size(g) == (2, 2) && g[1, 1] ≈ 25 / 300 && g[1, 2] ≈ 0.02
    @test isnan(g[2, 1]) && isnan(g[2, 2])
end

@testset "the unemployment rate is bounded above" begin
    dt = load_data(datadir("small_one_region"))
    dp = load_data(datadir("example_small"))
    ub(v) = upper_bound(MPSGE.get_variable(v))
    m1 = build(dt, ModelOptions())
    @test ub(m1.m[:UR][dt.regions[1]]) ≈ 1 - UR_FLOOR
    ms = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill))
    for r in dp.regions, k in SKILLS
        @test ub(ms.m[:URS][r, k]) ≈ 1 - UR_FLOOR
    end
    # the bound is a guard, not a live constraint
    r = run_dynamics(m1, dynoff(n_periods = 3, epsilon = (rr, t) -> t >= 2 ? 0.99 : 0.0))
    ur = r.regional.unemployment
    @test isapprox(ur[1], m1.u0[1, 1]; atol = 1e-6)   # the benchmark rate replicates
    @test maximum(ur) > 1.5 * ur[1]   # and the shock drives it well above
    @test maximum(ur) < 0.5 * (1 - UR_FLOOR)
end

@testset "labour_axis names the axis of a bare wage-closure vector" begin
    dp = load_data(datadir("example_small"))
    u = [0.03, 0.05, 0.08]
    opt(ax) = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                           labour = LabourClosure(ur0 = u, labour_axis = ax))
    # R equals the tier count here, so length alone cannot separate the two readings
    @test length(dp.regions) == length(dp.skills)
    ma, mr = build(dp, opt(:auto)), build(dp, opt(:region))
    @test all(allequal, eachcol(ma.u0))          # :auto follows labour_slack, so per skill
    @test all(allequal, eachrow(mr.u0))          # :region reads one rate per region
    @test ma.u0 != mr.u0
    @test isapprox(mr.u0[:, 1], u; atol = 1e-12)
    @test all(isapprox.(run_dynamics(mr, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    # the axis is baked into U0, so a built model refuses a change
    @test_throws Refusal set_labour!(mr, LabourClosure(ur0 = u, labour_axis = :skill))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(labour_axis = :nope)))
    # the same field governs a bare beta vector, so the curve can differ by region
    mb = build(dp, ModelOptions(trade = :mrio,
                                labour = LabourClosure(beta = [0.05, 0.10, 0.20])))
    for (i, r) in enumerate(dp.regions)
        @test value(mb.m[:BETA][r]) ≈ [0.05, 0.10, 0.20][i]
    end
    @test all(isapprox.(run_dynamics(mb, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    # a field the model reads once per region refuses skill variation, however keyed
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(beta = [0.05, 0.10, 0.20], labour_axis = :skill)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(beta = repeat([0.05 0.10 0.20], 3, 1))))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(alpha = [0.0, 0.5, 1.0], labour_axis = :skill)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(gamma = [0.0, 0.5, 1.0], labour_axis = :skill)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(sigma = [0.0, 0.5, 1.0], labour_axis = :skill)))
    # by skill each tier carries its own value
    ms = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                labour = LabourClosure(sigma = [0.0, 0.5, 1.0])))
    @test all(value(ms.m[:SIGMA][r, k]) == [0.0, 0.5, 1.0][ki]
              for r in dp.regions, (ki, k) in enumerate(SKILLS))
    # the intercept reads one value per region, so a skill-keyed one must survive R != 3
    de4 = load_data(datadir("example_big"))
    md = build(de4, ModelOptions(trade = :mrio,
        labour = LabourClosure(alpha = fill(0.5, 3), labour_axis = :skill)))
    @test all(isapprox.(run_dynamics(md, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    # keyed on the region, a per-skill beta and a per-region sigma both reach the curve
    B = [0.05 0.10 0.20; 0.06 0.12 0.24; 0.07 0.14 0.28]
    mh = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
        labour = LabourClosure(beta = B, sigma = [0.0, 0.5, 1.0], labour_axis = :region)))
    for (i, r) in enumerate(dp.regions), (ki, k) in enumerate(SKILLS)
        @test value(mh.m[:SIGMA][r, k]) == [0.0, 0.5, 1.0][i]
        @test value(mh.m[:BETA][r, k]) == B[i, ki]
    end
    # a refused closure leaves the model's options as they were
    mx = build(dp, ModelOptions(trade = :mrio, labour = LabourClosure(labour_axis = :skill)))
    @test_throws Refusal set_labour!(mx,
        LabourClosure(sigma = [0.0, 0.5, 1.0], labour_axis = :skill))
    @test mx.opts.labour.sigma == 1.0
end

@testset "the wage curve keys on the region" begin
    d = load_data(datadir("example_small"))
    e = (r, t) -> t >= 2 ? 0.20 : 0.0
    go(lc) = run_dynamics(build(d, ModelOptions(trade = :mrio, labour = lc)),
                          dynoff(n_periods = 3, epsilon = e))
    R = length(d.regions)
    base = go(real_wage_curve())
    unif = go(LabourClosure(alpha = zeros(R), beta = fill(0.1, R), gamma = zeros(R),
                            sigma = ones(R)))
    # a uniform vector is the scalar exactly, in every column
    @test base.agg.gdp == unif.agg.gdp
    @test base.regional.wage == unif.regional.wage
    # which region moves most is an equilibrium outcome, so the binding is on the parameter
    per = go(LabourClosure(alpha = zeros(R), beta = [0.02, 0.1, 0.5], gamma = zeros(R),
                           sigma = ones(R)))
    @test maximum(abs.(per.regional.wage .- base.regional.wage)) > 1e-4
    # alpha and gamma reach the intercept, sigma the deflator, all per region
    for lc in (LabourClosure(alpha = [0.0, 0.5, 1.0], beta = fill(0.1, R)),
               LabourClosure(beta = fill(0.1, R), sigma = [0.0, 0.5, 1.0]))
        @test maximum(abs.(go(lc).regional.wage .- base.regional.wage)) > 1e-3
    end
    @test_throws Refusal go(LabourClosure(beta = [0.1, 0.1]))   # wrong length
end

@testset "the migration signal, its guard, and demand following the stock" begin
    d = load_data(datadir("example_small"); profit_income = :auto)
    mig(; lc = real_wage_curve(), ew = 0.05, kw...) = run_dynamics(
        build(d, ruleopts(trade = :mrio, labour = lc)),
        dynoff(n_periods = 6, migration = :flow, mig_wage_elast = ew,
               epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.10 : 0.0; kw...))
    ms(r) = r.regional[r.regional.region .== "RegionA", :mig_scale]
    a = mig(mig_ur_elast = 0.05)
    # a vector is each region's own signal elasticity, spread evenly over the rest by demeaning
    @test ms(mig(ew = fill(0.05, 3), mig_ur_elast = 0.05)) == ms(a)
    @test ms(mig(mig_ur_elast = fill(0.05, 3))) == ms(a)
    v1 = mig(ew = [r == "RegionA" ? 0.05 : 0.0 for r in d.regions])
    msr(r, reg) = r.regional[r.regional.region .== reg, :mig_scale]
    oth = [reg for reg in d.regions if reg != "RegionA"]
    @test msr(v1, oth[1])[3] == msr(v1, oth[2])[3] != 1.0
    @test_throws Refusal mig(ew = [0.05, 0.05])
    b = mig(mig_signal = :harris_todaro)
    @test ms(a)[1] == 1.0 && ms(b)[1] == 1.0        # nobody has moved at the base year
    @test ms(a)[end] < 1.0 && ms(b)[end] < 1.0      # labour leaves the slump either way
    @test ms(b)[end] > ms(a)[end]      # the theory-fixed weight moves fewer people
    # the pinned nominal wage reads deflation as attraction, so the additive form is refused
    @test_throws Refusal mig(lc = fixed_nominal_wage())
    @test maximum(mig(lc = fixed_nominal_wage(), mig_signal = :harris_todaro).agg.period) == 6
    @test_throws Refusal mig(mig_signal = :harris_todaro, mig_ur_elast = 0.05)
    # demand follows the stock only where it is asked to
    n0, n1 = mig(mig_ur_elast = 0.05), mig(mig_ur_elast = 0.05, migration_demand = :scaled)
    dc(r) = r.regional[r.regional.region .== "RegionA", :consumption]
    @test dc(n0)[1] ≈ dc(n1)[1]                     # the base year is untouched
    @test dc(n1)[end] < dc(n0)[end]                 # fewer people, less consumption
    # the factor survives the current-price fixed point, which rewrites the budget
    c0 = mig(mig_ur_elast = 0.05, indexation = :current)
    c1 = mig(mig_ur_elast = 0.05, indexation = :current, migration_demand = :scaled)
    @test dc(c1)[end] < (1 - 1e-4) * dc(c0)[end]
    # the expected-income signal is silent at a base year whose rate differs by region and skill
    U = [0.03 0.05 0.08; 0.06 0.04 0.05; 0.05 0.07 0.04]
    mu = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                               labour = LabourClosure(ur0 = U)))
    ru = run_dynamics(mu, dynoff(n_periods = 3, migration = :flow, mig_wage_elast = 0.05,
                                 mig_signal = :harris_todaro))
    @test all(isapprox.(ru.regional.mig_scale, 1.0; atol = 1e-10))
    # by skill each migrating tier reads its own wage, so one pinned tier is refused
    lp = LabourClosure(beta = [0.0, 0.1, 0.1], sigma = 0.0, labour_axis = :skill)
    mp = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                               labour = lp))
    gp(; kw...) = (reset_model!(mp);
                   run_dynamics(mp, dynoff(n_periods = 2, mig_wage_elast = 0.05; kw...)))
    @test_throws Refusal gp(migration = :by_skill)
    @test maximum(gp(migration = :flow).agg.period) == 2      # the regional index is free
    @test maximum(gp(migration = :by_skill, mig_signal = :harris_todaro).agg.period) == 2
    mq = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                               labour = LabourClosure(beta = 0.1, sigma = 0.0)))
    @test maximum(run_dynamics(mq, dynoff(n_periods = 2, migration = :by_skill,
                                          mig_wage_elast = 0.05)).agg.period) == 2
end

@testset "heads can read labour demand rather than the regional scale" begin
    de = load_data(datadir("example_big"); profit_income = :auto)
    go(hb) = run_dynamics(build(de, ModelOptions(trade = :mrio, heads_basis = hb)),
        dynoff(n_periods = 2,
               phil = (s, t) -> (t >= 2 && startswith(s, "RegionA")) ? 1.1 : 1.0))
    dh(r) = r.regional[r.regional.region .== "RegionA", :heads]
    dw(r) = r.regional[r.regional.region .== "RegionA", :hours]
    rs, rd = go(:supply), go(:demand)
    hs, hd = dh(rs), dh(rd)
    @test hs[1] ≈ hd[1]                             # both are the benchmark head count
    @test hd[2] != hs[2]                            # only demand sees the reallocation
    # hours weight the sectors differently from heads, so the two do not move in proportion
    @test dw(rs)[1] ≈ dw(rd)[1]
    @test !isapprox(dw(rd)[2] / dw(rd)[1], hd[2] / hd[1]; rtol = 1e-8)
    # a tier with heads and no wage bill enters on supply; the prior form drops RegionA's refinery's
    rb = run_dynamics(build(de, ModelOptions(trade = :mrio, heads_basis = :demand_billed)),
                      dynoff(n_periods = 1))
    jr = findfirst(==("RegionA:Coke oven and petroleum refinery"), de.sectors)
    @test iszero(de.l0[jr]) && hs[1] ≈ dh(rb)[1] + sum(de.emp0_skill[jr, :])
    @test dw(rs)[1] ≈ dw(rb)[1] + sum(de.hours0_skill[jr, :])
    b1(r, c) = [r.regional[(r.regional.period .== 1) .& (r.regional.region .== x), c][1]
                for x in de.regions]
    ub(c) = [sum((sum(c[j, :]) for j in sectors_in(de, ri) if iszero(de.l0[j])); init = 0.0)
             for ri in eachindex(de.regions)]
    # in each region base heads and hours agree on either basis; the prior form drops unbilled tiers
    @test all(b1(rs, :heads) .≈ b1(rd, :heads)) && all(b1(rs, :hours) .≈ b1(rd, :hours))
    @test all(b1(rs, :heads) .≈ b1(rb, :heads) .+ ub(de.emp0_skill)) &&
          all(b1(rs, :hours) .≈ b1(rb, :hours) .+ ub(de.hours0_skill))
    # the labour netput carries the take-home bill, so a payroll wedge must not scale heads
    hp = run_dynamics(build(de, ModelOptions(trade = :mrio, heads_basis = :demand,
                                             payroll_tax = 0.2)), dynoff(n_periods = 1))
    J = sectors_in(de, findfirst(==("RegionA"), de.regions))
    @test dh(hp)[1] ≈ sum(de.emp0_skill[J, :])
    @test dw(hp)[1] ≈ sum(de.hours0_skill[J, :])
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        labour_mobility = :cet, heads_basis = :demand))
    @test_throws r"no such tier" build(load_data(datadir("small_one_region")),
        ModelOptions(heads_basis = :demand_billed))
    # the substitution can be refused rather than accepted
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        labour = LabourClosure(ur0 = :data, ur0_missing = :error)))
end

@testset "income-tax wedge in wage setting" begin
    d = load_data(datadir("example_small"))
    r1 = d.regions[1]
    at(s, c, t) = s.regional[(s.regional.region .== r1) .& (s.regional.period .== t), c][1]
    wl = LabourClosure(wedge = :income_tax)
    mw = build(d, ModelOptions(income_tax = 0.2, labour = wl))
    r0 = run_dynamics(mw, dynoff(n_periods = 2))
    # at the benchmark rate the wedge is unity and the benchmark replicates
    @test all(r0.agg.gdp .== 1.0) || all(isapprox.(r0.agg.gdp, 1.0; atol = 1e-6))
    @test value(mw.m[:TAXW][r1]) == 1.0
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0,
                 closure = Dict(r1 => :scarred))
    ra = run_dynamics(build(d, ruleopts(labour = wl)), shk)
    rb = run_dynamics(build(d, ruleopts()), shk)
    @test isapprox(ra.agg.gdp, rb.agg.gdp; rtol = 1e-9)   # no tax, no wedge
    # a rate above benchmark raises pre-tax wage claims and unemployment
    hike = dynoff(n_periods = 2, income_tax_rate = 0.3)
    mh = build(d, ModelOptions(income_tax = 0.2, labour = wl))
    rh = run_dynamics(mh, hike)
    rn = run_dynamics(build(d, ModelOptions(income_tax = 0.2)), hike)
    @test value(mh.m[:TAXW][r1]) == (1 - 0.3) / (1 - 0.2)
    @test at(rh, :unemployment, 2) > 1.5 * at(rn, :unemployment, 2)
    @test at(rh, :wage, 2) > at(rn, :wage, 2)
    # the fiscal income-tax instrument's implied rate reaches the wedge
    dt = load_data(datadir("small_one_region"))
    gshk(o) = run_dynamics(build(dt, o),
        dynoff(n_periods = 3, gdef_path = (r, t) -> t >= 2 ? -0.5 * dt.govdef0 : 0.0))
    co = ruleopts(income_tax = 0.2, fiscal = :balanced, fiscal_instrument = :income_tax)
    go = gshk(co)
    gw = gshk(ruleopts(income_tax = 0.2, fiscal = :balanced,
                       fiscal_instrument = :income_tax, labour = wl))
    @test at(gw, :unemployment, 3) > 1.1 * at(go, :unemployment, 3)
    @test_throws Refusal set_labour!(build(d, ModelOptions()), wl)
    @test_throws Refusal build(d, ModelOptions(labour = LabourClosure(wedge = :nope)))
end

@testset "labour augmentation can be skill-specific" begin
    d = load_data(datadir("example_big"); profit_income = :auto)
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional, skills = true,
                               labour_slack = :by_skill))
    de = (s, t) -> (startswith(s, "RegionA") && t >= 2) ? 1.1 : 1.0
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 2; kw...)))
    ratio(m) = value(m.m[:PLS]["RegionA", "high"]) / value(m.m[:PLS]["RegionA", "low"])
    gap(m) = value(m.m[:URS]["RegionA", "high"]) - value(m.m[:URS]["RegionA", "low"])
    go()
    r0, g0 = ratio(mm), gap(mm)
    # uniform tier augmentation is sector augmentation
    ra = go(phil = de)
    rb = go(phils = (s, k, t) -> de(s, t))
    for (fa, fb) in ((ra.regional, rb.regional), (ra.sectoral, rb.sectoral)), c in names(fa)
        eltype(fa[!, c]) <: Number || continue
        @test isapprox(fa[!, c], fb[!, c]; rtol = 1e-8)
    end
    rh = go(phils = (s, k, t) -> k == "high" ? de(s, t) : 1.0)
    @test maximum(abs.(rh.sectoral.output[rh.sectoral.period .== 1] .- 1)) < 1e-8
    @test abs(ratio(mm) - r0) > 1e-6 && abs(gap(mm) - g0) > 1e-6
    ms = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    @test_throws Refusal run_dynamics(ms, dynoff(n_periods = 2,
                                                        phils = (s, k, t) -> de(s, t)))
    @test_throws Refusal go(phik = (s, t) -> t >= 2 ? 0.0 : 1.0)
end

@testset "productivity_form sets how a productivity enters the leg" begin
    d = load_data(datadir("example_small"))
    fl, fk = 1.1, 0.95
    shk = dynoff(n_periods = 2, phil = (s, t) -> t >= 2 ? fl : 1.0,
                 phik = (s, t) -> t >= 2 ? fk : 1.0)
    for (form, e) in ((:augmenting, σ -> σ - 1), (:quantity, σ -> -1))
        mm = build(d, ModelOptions(productivity_form = form))
        run_dynamics(mm, shk)
        M = mm.m
        for (j, s) in enumerate(d.sectors)
            (d.l0[j] > 0 && d.kd0[j] > 0) || continue
            r = d.regions[d.region_of[j]]
            w, v = value(M[:PL][r]), value(M[:PK][r])
            σ = value(M[:SIGMA_KL][s])
            lk = cd_in(M[:Y][s], M[:PL][r]) / cd_in(M[:Y][s], M[:PK][r])
            @test isapprox(lk, d.l0[j] / d.kd0[j] * (fl / fk)^e(σ) * (v / w)^σ; rtol = 1e-8)
        end
    end
    @test_throws Refusal build_model(d, ModelOptions(productivity_form = :nope))
    # a Leontief leg's quantity ignores its reference price
    lo(f) = run_dynamics(build(d, ModelOptions(production = :leontief, productivity_form = f)),
                         dynoff(n_periods = 3, phim = (s, t) -> t >= 2 ? 1.05 : 1.0))
    ra, rq = lo(:augmenting), lo(:quantity)
    for (fa, fq) in ((ra.agg, rq.agg), (ra.regional, rq.regional), (ra.sectoral, rq.sectoral)),
        c in names(fa)
        eltype(fa[!, c]) <: Number || continue
        @test isapprox(fa[!, c], fq[!, c]; rtol = 1e-10)
    end
end

@testset "tier productivity under the augmenting form" begin
    d = load_data(datadir("example_big"))
    mm = build(d, ModelOptions(trade = :mrio, skills = true, productivity_form = :augmenting))
    fh = 1.1
    run_dynamics(mm, dynoff(n_periods = 2,
                            phils = (s, k, t) -> k == "high" && t >= 2 ? fh : 1.0))
    M, K = mm.m, d.skills
    h, l = findfirst(==("high"), K), findfirst(==("low"), K)
    for (j, s) in enumerate(d.sectors)
        (d.l0_skill[j, h] > 0 && d.l0_skill[j, l] > 0) || continue
        r = d.regions[d.region_of[j]]
        σ = value(M[:SIGMA_L][s])
        wh, wl = value(M[:PLS][r, "high"]), value(M[:PLS][r, "low"])
        q = cd_in(M[:Y][s], M[:PLS][r, "high"]) / cd_in(M[:Y][s], M[:PLS][r, "low"])
        @test isapprox(q, d.l0_skill[j, h] / d.l0_skill[j, l] * fh^(σ - 1) * (wl / wh)^σ;
                       rtol = 1e-8)
    end
end

@testset "the wage-setting arrangement can differ by tier" begin
    d = load_data(datadir("example_small"))
    R, K = length(d.regions), length(SKILLS)
    e = (r, t) -> t >= 2 ? 0.20 : 0.0
    mk(lc) = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                   labour = lc))
    go(m) = run_dynamics(m, dynoff(n_periods = 3, epsilon = e))
    tier(m, r) = [value(m.m[:PLS][r, k]) for k in SKILLS]
    r1 = d.regions[1]
    # a uniform matrix is the scalar exactly
    rs = go(mk(LabourClosure(alpha = 0.5, gamma = 0.5, sigma = 0.5)))
    rm = go(mk(LabourClosure(alpha = fill(0.5, R, K), gamma = fill(0.5, R, K),
                             sigma = fill(0.5, R, K))))
    @test rs.regional.wage == rm.regional.wage
    # under by-skill slack a bare vector keys on the tier, and each tier reads its own value
    m1 = mk(LabourClosure())
    go(m1)
    w1 = tier(m1, r1)
    mu = mk(LabourClosure(sigma = [0.0, 0.5, 1.0]))
    go(mu)
    wu = tier(mu, r1)
    # each tier's intercept is its own lagged wage and deflator at its own alpha and gamma
    al, ga = [0.0, 0.5, 0.9], [0.0, 0.5, 1.0]
    ma = mk(LabourClosure(alpha = al, gamma = ga))
    go(ma)
    wa = tier(ma, r1)
    @test abs(wa[3] / wa[1] - w1[3] / w1[1]) > 1e-6
    m2p = mk(LabourClosure(alpha = al, gamma = ga))
    run_dynamics(m2p, dynoff(n_periods = 2, epsilon = e))
    w2, p2 = tier(m2p, r1), wage_deflator(m2p, r1)
    @test all(isapprox(value(ma.m[:WINT][r1, k]), w2[ki]^al[ki] * p2^(-al[ki] * ga[ki]);
                       rtol = 1e-10) for (ki, k) in enumerate(SKILLS))
    mg = mk(LabourClosure(alpha = 0.5, gamma = [0.0, 0.5, 1.0]))
    go(mg)
    wg = tier(mg, r1)
    mru = mk(LabourClosure(alpha = 0.5, gamma = 0.5))
    go(mru)
    wr = tier(mru, r1)
    @test abs(wg[3] / wg[1] - wr[3] / wr[1]) > 1e-6
    # a non-uniform matrix keys on both axes
    S = repeat([0.0 0.5 1.0], R, 1); S[2, :] .= 1.0
    mm2 = mk(LabourClosure(sigma = S))
    @test all(value(mm2.m[:SIGMA][r, k]) == S[i, ki]
              for (i, r) in enumerate(d.regions), (ki, k) in enumerate(SKILLS))
    # the setter writes the tier parameters and the run reads them
    m2 = mk(LabourClosure())
    set_labour!(m2, LabourClosure(sigma = [0.0, 0.5, 1.0]))
    @test [value(m2.m[:SIGMA][r1, k]) for k in SKILLS] == [0.0, 0.5, 1.0]
    go(m2)
    @test tier(m2, r1) ≈ wu
    m3 = mk(LabourClosure())
    set_labour!(m3, LabourClosure(alpha = [0.0, 0.5, 0.9], gamma = [0.0, 0.5, 1.0]))
    go(m3)
    @test tier(m3, r1) ≈ wa
    @test_throws Refusal mk(LabourClosure(alpha = fill(0.5, R + 1, K)))
    # a pinned tier holds its money wage; flow migration reads the index, by-skill the tier
    mf = mk(LabourClosure(beta = 0.0, sigma = [0.0, 1.0, 1.0]))
    gf(; kw...) = (reset_model!(mf); run_dynamics(mf, dynoff(n_periods = 2, epsilon = e,
                                                           mig_wage_elast = 0.05; kw...)))
    gf(migration = :flow)
    wf = tier(mf, r1)
    @test isapprox(wf[1], 1.0; atol = 1e-8)
    @test isapprox(wf[2], wage_deflator(mf, r1); rtol = 1e-8)
    @test_throws Refusal gf(migration = :by_skill)
end

@testset "skill_groups sums the fixture tiers into named types" begin
    dd = datadir("example_big")
    d3 = load_data(dd)
    g = ["unskilled" => ["low", "med"], "skilled" => ["high"]]
    d2 = load_data(dd; skill_groups = g)
    @test d3.skills == SKILLS && d2.skills == ["unskilled", "skilled"]
    @test d2.l0_skill[:, 1] ≈ d3.l0_skill[:, 1] .+ d3.l0_skill[:, 2]
    @test d2.l0_skill[:, 2] ≈ d3.l0_skill[:, 3]
    @test vec(sum(d2.l0_skill, dims = 2)) ≈ d2.l0
    @test d2.emp0_skill[:, 1] ≈ d3.emp0_skill[:, 1] .+ d3.emp0_skill[:, 2]
    @test d2.hours0_skill[:, 2] ≈ d3.hours0_skill[:, 3]
    @test size(d2.ur_rate_rk) == (length(d2.regions), 2) && all(isnan, d2.ur_rate_rk)
    @test length(d2.ur_floor_k) == 2 && all(isnan, d2.ur_floor_k)
    fx = fixture_with("example_big", md -> merge!(md, Dict("unemployment_floor_low" => "0.044",
        "unemployment_floor_med" => "0.02", "unemployment_floor_high" => "0.009")))
    @test load_data(fx; skill_groups = g).ur_floor_k == [0.02, 0.009]
    fh = fixture_with("example_big", md -> merge!(md, Dict("unemployment_floor_low" => "0.044",
        "unemployment_floor_high" => "0.009")))
    gh = load_data(fh; skill_groups = g).ur_floor_k
    @test isnan(gh[1]) && gh[2] == 0.009
    d1 = load_data(dd; skill_groups = ["all" => ["low", "med", "high"]])
    @test size(d1.l0_skill) == (length(d1.sectors), 1) && vec(d1.l0_skill) ≈ d1.l0
    o = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill)
    m2 = build(d2, o)
    @test size(m2.u0, 2) == 2
    r1 = run_dynamics(build(d1, o), dynoff(n_periods = 1))          # one type is a one-leg nest
    @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
    @test nrow(r1.skill) == length(d1.regions)
    pt = datadir("example_small")
    dI = load_data(pt; skill_groups = [t => [t] for t in SKILLS])
    sh = dynoff(n_periods = 2, phils = (s, k, t) -> k == "high" && t >= 2 ? 1.1 : 1.0)
    rI, r3 = run_dynamics(build(dI, o), sh), run_dynamics(build(load_data(pt), o), sh)
    @test rI.skill.employment ≈ r3.skill.employment && rI.skill.wage ≈ r3.skill.wage
    @test rI.regional.heads ≈ r3.regional.heads && rI.agg.gdp ≈ r3.agg.gdp
    @test all(isapprox.(run_dynamics(m2, dynoff(n_periods = 2)).sectoral.output, 1.0; atol = 1e-6))
    mw = build(d2, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
        labour = LabourClosure(beta = fill(0.1, length(d2.regions), 2), ur0 = [0.06, 0.04],
                               labour_axis = :skill)))
    @test size(mw.u0) == (length(d2.regions), 2)
    @test all(mw.u0[:, 2] .≈ 0.04) && all(mw.u0[:, 1] .≈ 0.06)
    pls(m, r, k) = value(m.m[:PLS][r, k])
    base = run_dynamics(build(d2, o), dynoff(n_periods = 2))
    ms = build(d2, o)
    rs = run_dynamics(ms, dynoff(n_periods = 2,
                                 phils = (s, k, t) -> k == "skilled" && t >= 2 ? 1.1 : 1.0))
    @test !isapprox(rs.agg.gdp[2], base.agg.gdp[2]; rtol = 1e-6)
    @test !isapprox(pls(ms, d2.regions[1], "skilled"), pls(ms, d2.regions[1], "unskilled");
                    rtol = 1e-6)
    dsv = load_data(dd; skill_groups = g, savings_rate_by_skill = [0.1, 0.3])
    @test dsv.sav_rate_r ≈ load_data(dd; savings_rate_by_skill = [0.1, 0.1, 0.3]).sav_rate_r
    @test_throws Refusal load_data(dd; skill_groups = g,
                                          savings_rate_by_skill = [0.1, 0.2, 0.3])
    @test_throws Refusal load_data(dd; skill_groups = ["a" => ["low", "mid"],
                                                              "b" => ["med", "high"]])
    @test_throws Refusal load_data(dd; skill_groups = ["a" => ["low", "med"]])
    @test_throws Refusal load_data(dd; skill_groups = ["a" => ["low"],
                                                              "a" => ["med", "high"]])
end

@testset "per-skill reporting frame" begin
    de = load_data(datadir("example_big"))
    R = length(de.regions); K = length(de.skills)
    mm = build(de, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill))
    hs = de.sectors[sectors_in(de, findfirst(==("RegionA"), de.regions))]
    res = run_dynamics(mm, dynoff(n_periods = 3,
        phils = (s, k, t) -> (s in hs && k == "high" && t >= 2) ? 1.05 : 1.0))
    sk(t, r) = res.skill[(res.skill.period .== t) .& (res.skill.region .== r), :]
    @test nrow(res.skill) == 3 * K * R && res.skill.skill[1:K] == de.skills
    for t in 1:3, (ri, r) in enumerate(de.regions)
        row, J = sk(t, r), sectors_in(de, ri)
        rg = res.regional[(res.regional.period .== t) .& (res.regional.region .== r), :]
        wk = [sum(de.l0_skill[J, k]) for k in 1:K]
        @test sum(row.employment) ≈ rg.employment[1] rtol = 1e-12
        @test sum(row.heads) ≈ rg.heads[1] rtol = 1e-9
        @test sum(row.hours) ≈ rg.hours[1] rtol = 1e-9
        @test sum(row.wage .* wk) / sum(de.l0[J]) ≈ rg.wage[1] rtol = 1e-12
        @test sum(row.unemployment .* wk) / sum(wk) ≈ rg.unemployment[1] rtol = 1e-12
    end
    M = mm.m
    for r in de.regions, (ki, k) in enumerate(de.skills)     # the index, not the aggregate
        @test sk(3, r).unemployment[ki] ≈ value(M[:URS][r, k]) atol = 1e-12
        @test sk(3, r).labour_scale[ki] ≈ value(M[:LSC][r]) * value(M[:LSCS][r, k]) atol = 1e-12
    end
    ih = findfirst(==("high"), de.skills)
    rel(t, r) = sk(t, r).wage[ih] / sk(t, r).wage[1]
    dr(r) = abs(rel(2, r) / rel(1, r) - 1)
    @test dr("RegionA") > 1e-6 &&
          dr("RegionA") > dr("RegionB")   # the shocked tier's relative wage moves
    p3 = res.regional[res.regional.period .== 3, :output_price]
    @test all(isapprox.(res.regional.output_price[1:R], 1.0; atol = 1e-6))   # replication
    s3 = res.sectoral[res.sectoral.period .== 3, :price]
    wp(J) = sum(de.x0[J] .* s3[J]) / sum(de.x0[J])
    @test all(isapprox(p3[ri], wp(sectors_in(de, ri)); rtol = 1e-9) for ri in 1:R)
    @test !isapprox(p3[findfirst(==("RegionA"), de.regions)], 1.0; atol = 1e-6)
    rf = run_dynamics(build(de, ModelOptions(trade = :mrio)), dynoff(n_periods = 1))
    @test isempty(rf.skill) && names(rf.skill) == names(res.skill)
    ds = load_data(datadir("example_big"); skill_groups = ["u" => ["low", "med"], "s" => ["high"]])
    rspec = MCSpec(labour = rng -> LabourClosure(beta = 0.05 + 0.1 * rand(rng)))
    rs = run_scenarios(ds, [MCScenario(name = "s", opts = ModelOptions(trade = :mrio, skills = true,
        labour_slack = :by_skill), dyn = dynoff(n_periods = 2), spec = rspec, ndraws = 2)])["s"]
    bs = mc_bands(rs; frame = :skill)
    @test names(bs)[2:3] == ["region", "skill"] && nrow(bs) == 2 * 2 * length(ds.regions)
    @test "unemployment_pp_mean" in names(bs) && "wage_mean" in names(bs)
    ef = compare_to_baseline(res, res; frame = :skill)
    @test names(ef)[2:3] == ["region", "skill"] && nrow(ef) == nrow(res.skill) && all(ef.wage .== 0)
end

const UF_SKILL = (trade = :mrio, skills = true, labour_slack = :by_skill)
uf_boom() = dynoff(n_periods = 3, epsilon = (r, t) -> r == "RegionA" && t >= 2 ? -0.3 : 0.0)
uf_lb(v) = lower_bound(MPSGE.get_variable(v))
uf_vars(mm) = mm.opts.labour_slack == :by_skill ?
    [mm.m[:URS][r, k] for r in mm.d.regions if _behavioural(mm, r) for k in mm.d.skills] :
    [mm.m[:UR][r] for r in mm.d.regions if _behavioural(mm, r)]
"Wage-curve wage at the solved unemployment rate, per tier under :by_skill."
function uf_curve(mm, r)
    M, ri = mm.m, findfirst(==(r), mm.d.regions)
    mm.opts.labour_slack == :by_skill || return [value(M[:WINT][r]) *
        wage_deflator(mm, r)^value(M[:SIGMA][r]) *
        (value(M[:UR][r]) / mm.u0[ri, 1])^(-value(M[:BETA][r]))]
    return [value(M[:WINT][r, k]) * wage_deflator(mm, r)^value(M[:SIGMA][r, k]) *
            (value(M[:URS][r, k]) / mm.u0[ri, ki])^(-value(M[:BETA][r, k]))
            for (ki, k) in enumerate(mm.d.skills)]
end
uf_wage(mm, r) = mm.opts.labour_slack == :by_skill ?
    [value(mm.m[:PLS][r, k]) for k in mm.d.skills] : [value(mm.m[:PL][r])]
uf_same(a, b) = all(isequal(a[k], b[k]) for k in (:agg, :regional, :sectoral, :skill, :status))

@testset "ur_floor: a NaN floor is no floor, bit for bit" begin
    for (name, o) in (("small_one_region", (;)), ("example_small", UF_SKILL))
        d = load_data(datadir(name))
        R, K = length(d.regions), length(d.skills)
        ra = run_dynamics(build(d, ModelOptions(; o...)), uf_boom())
        for f in (NaN, fill(NaN, K), fill(NaN, R, K))
            mb = build(d, ModelOptions(; o..., ur_floor = f))
            @test all(v -> uf_lb(v) === UR_FLOOR, uf_vars(mb))
            @test uf_same(ra, run_dynamics(mb, uf_boom()))
            @test isempty(ur_floor_binds(mb, ra))
        end
        F = fill(NaN, R, K)
        @test _same_opts(ModelOptions(ur_floor = F), ModelOptions(ur_floor = copy(F)))
    end
end

@testset "ur_floor: the benchmark replicates, and a boom runs UR down to its floor" begin
    d = load_data(datadir("small_one_region"))
    r = only(d.regions)
    r0 = run_dynamics(build(d, ModelOptions()), uf_boom())
    @test minimum(r0.regional.unemployment) < 0.045
    mm = build(d, ModelOptions(ur_floor = 0.045))
    @test uf_lb(mm.m[:UR][r]) == 0.045
    res = run_dynamics(mm, uf_boom())
    u = res.regional.unemployment
    @test isapprox(u[1], mm.u0[1, 1]; atol = 1e-8)
    @test all(isapprox.(res.sectoral.output[res.sectoral.period .== 1], 1.0; atol = 1e-6))
    @test u[2:3] == [0.045, 0.045]
    @test only(uf_wage(mm, r)) > only(uf_curve(mm, r)) + 1e-4
    b = ur_floor_binds(mm, res)
    @test b.binds == [false, true, true] && all(b.floor .== 0.045)
    ds = load_data(datadir("example_small"))
    ms = build(ds, ModelOptions(; UF_SKILL..., ur_floor = 0.045))
    rs = run_dynamics(ms, uf_boom())
    @test all(isapprox.(rs.skill.unemployment[rs.skill.period .== 1], 0.05; atol = 1e-8))
    bs = ur_floor_binds(ms, rs)
    fin = bs[(bs.period .== 3) .& (bs.region .== "RegionA"), :]
    @test any(fin.binds) && !all(fin.binds) && all(bs.unemployment .>= 0.045)
    gap = uf_wage(ms, "RegionA") .- uf_curve(ms, "RegionA")
    @test all(gap[fin.binds] .> 1e-4) && all(abs.(gap[.!fin.binds]) .< 1e-9)
end

@testset "ur_floor refuses what it cannot bound" begin
    d = load_data(datadir("small_one_region"))
    bd(; kw...) = build(d, ModelOptions(; kw...))
    @test_throws r"^unknown ur_floor :frictional; pick from :none, :data$" bd(
        ur_floor = :frictional)
    @test_throws r"ur_floor must lie in \[0, 1\)" bd(ur_floor = 1.0)
    @test_throws r"ur_floor must lie in \[0, 1\)" bd(ur_floor = [-0.01, 0.0, 0.0])
    @test_throws r"needs length 3, got 2" bd(ur_floor = [0.01, 0.02])
    @test_throws r"needs size \(1, 3\), got \(2, 3\)" bd(ur_floor = fill(0.01, 2, 3))
    @test_throws r"ur_floor = :data needs tier floors" bd(ur_floor = :data)
    @test_throws r"ur_floor lies on or above ur0 in RegionA;" bd(ur_floor = UR0_DEFAULT)
    ds = load_data(datadir("example_small"))
    F = fill(NaN, length(ds.regions), 3); F[2, 2] = 0.06
    @test_throws r"ur_floor lies on or above ur0 in RegionB med;" build(ds,
        ModelOptions(; UF_SKILL..., ur_floor = F))
    t = fixture_with("example_big", md -> foreach(((k, f),) -> md["unemployment_floor_$k"] =
        repr(f), zip(SKILLS, (0.04, 0.02, 0.01))))
    dk = ModelOptions(; UF_SKILL..., labour = LabourClosure(ur0 = :data_skill),
                      ur_floor = :data)
    @test_throws r"ur_floor lies on or above ur0 in RegionA low;" build(load_data(t), dk)
    th = fixture_with("example_big", md -> md["unemployment_floor_high"] = "0.01")
    mh = test_warns(() -> build(load_data(th), dk), r"^ur_floor = :data: no floor for low, med;",
                    r"^ur0 = :data_skill: no tier rate for ",
                    r"^ur0 = :data_skill: no observed rate for RoW low, RoW med, RoW high;";
                    allow = LOAD_NOTES)
    @test all(uf_lb(mh.m[:URS][r, "high"]) == 0.01 for r in mh.d.regions)
    @test all(uf_lb(mh.m[:URS][r, "low"]) === UR_FLOOR for r in mh.d.regions)
end

@testset "ur_floor weighs a group's floors on labour forces, a region's at their highest" begin
    floors!(md) = foreach(((k, f),) -> md["unemployment_floor_$k"] = repr(f),
                          zip(SKILLS, (0.04, 0.02, 0.01)))
    t = fixture_with("example_big", floors!)
    d3 = load_data(t)
    R = length(d3.regions)
    @test d3.ur_floor_rk == repeat([0.04 0.02 0.01], R, 1)
    grp = ["low" => ["low"], "high" => ["med", "high"]]
    h(d, r, k) = sum(d.emp0_skill[sectors_in(d, r), k])
    dg = load_data(t; skill_groups = grp)
    @test dg.ur_floor_k == [0.04, 0.01]
    @test dg.ur_floor_rk[:, 1] == fill(0.04, R)
    @test all(dg.ur_floor_rk[r, 2] ≈ (0.02h(d3, r, 2) + 0.01h(d3, r, 3)) /
              (h(d3, r, 2) + h(d3, r, 3)) for r in 1:R)
    a = findfirst(==("RegionA"), d3.regions)
    tu = fixture_with("example_big", md -> (floors!(md); md["unemployment_rate_med_RegionA"] =
        "0.08"; md["unemployment_rate_high_RegionA"] = "0.02"))
    du = load_data(tu; skill_groups = grp)
    lf = [h(d3, a, 2) / 0.92, h(d3, a, 3) / 0.98]
    @test du.ur_floor_rk[a, 2] ≈ (0.02lf[1] + 0.01lf[2]) / sum(lf)
    @test du.ur_rate_rk[a, 2] ≈ (0.08lf[1] + 0.02lf[2]) / sum(lf)
    tm = fixture_with("example_big", md -> md["unemployment_floor_high"] = "0.01")
    dm = load_data(tm; skill_groups = grp)
    @test all(isnan, dm.ur_floor_rk) && isnan(dm.ur_floor_k[2])
    t1 = fixture_with("small_one_region", floors!)
    d1, g1 = load_data(t1), load_data(t1; skill_groups = grp)
    b = [sum(d1.l0_skill[:, k]) for k in 1:3]
    @test g1.ur_floor_rk[1, 2] ≈ (0.02b[2] + 0.01b[3]) / (b[2] + b[3])
    m1 = build(d1, ModelOptions(ur_floor = [0.01, NaN, 0.04]))
    @test uf_lb(m1.m[:UR]["RegionA"]) == 0.04
    de = load_data(datadir("example_small"))
    F = fill(NaN, length(de.regions), 3); F[1, :] = [0.04, 0.02, 0.01]
    me = build(de, ModelOptions(trade = :mrio, ur_floor = F))
    @test uf_lb(me.m[:UR]["RegionA"]) == 0.04
    @test all(uf_lb(me.m[:UR][r]) === UR_FLOOR for r in de.regions[2:end])
end

@testset "ur_floor leaves passive regions alone" begin
    d = load_data(datadir("example_small"))
    R, K = length(d.regions), length(d.skills)
    o = (; UF_SKILL..., behavioural_regions = [d.regions[1]])
    F = fill(NaN, R, K); F[2:end, :] .= 0.2                     # floors on the passive regions only
    m0, m1 = build(d, ModelOptions(; o...)), build(d, ModelOptions(; o..., ur_floor = F))
    @test m1.u0 == m0.u0 && benefit_ur0(m1.d, m1.opts) == benefit_ur0(m0.d, m0.opts)
    @test fiscal_transfer0(d, m1.opts) == fiscal_transfer0(d, m0.opts)
    @test all(v -> uf_lb(v) === UR_FLOOR, uf_vars(m1))
    r0, r1 = run_dynamics(m0, uf_boom()), run_dynamics(m1, uf_boom())
    @test uf_same(r0, r1) && isempty(ur_floor_binds(m1, r1))
    F[1, :] .= 0.045
    m2 = build(d, ModelOptions(; o..., ur_floor = F))
    @test all(uf_lb(v) == 0.045 for v in uf_vars(m2))
end

@testset "ur_floor refuses a Monte Carlo ur0 draw at or below the floor, draw by draw" begin
    d = load_data(datadir("small_one_region"))
    sc(lab) = MCScenario(name = "u", opts = ModelOptions(ur_floor = 0.045),
        dyn = dynoff(n_periods = 1), ndraws = 4, spec = MCSpec(labour = lab))
    uni(lo, w) = rng -> LabourClosure(ur0 = lo + w * rand(rng))
    @test_throws r"every draw of scenario u is refused.*ur_floor lies on or above"s run_scenarios(
        d, [sc(uni(0.03, 0.01))])
    # draws below the midpoint of the draws' first uniforms fall under the floor, the rest above
    us = [rand(MersenneTwister(hash((0, i)))) for i in 1:4]
    c = (minimum(us) + maximum(us)) / 2
    half = rng -> LabourClosure(ur0 = rand(rng) < c ? 0.04 : 0.06)
    res = @test_logs (:warn, Regex("^$(count(<(c), us)) of 4 draws of scenario u are refused, \
        draw $(findfirst(<(c), us)) with: .*ur_floor lies on or above", "s")) run_scenarios(d,
        [sc(half)])
    @test 0 < res["u"].n_ok < 4
    @test res["u"].n_ok == count(>=(c), us)
    @test run_scenarios(d, [sc(uni(0.05, 0.02))])["u"].n_ok == 4
end

@testset "floor_lag = :lifted lags the wage the period clears at with its floors lifted" begin
    d = load_data(datadir("small_one_region"))
    r = only(d.regions)
    lift(lc) = (l = deepcopy(lc); l.floor_lag = :lifted; l)
    boom(T; kw...) = dynoff(; n_periods = T, epsilon = (r, t) -> 2 <= t <= 3 ? -0.3 : 0.0, kw...)
    go(o; T = 4, kw...) = run_dynamics(build(d, ModelOptions(; o...)), boom(T; kw...))
    function wint3(o; kw...)
        mm = build(d, ModelOptions(; o...))
        run_dynamics(mm, boom(3; kw...))
        return value(mm.m[:WINT][r])
    end
    for lc in (phillips_nominal(), phillips_real())
        un = go((; labour = lc)).regional.unemployment
        re = go((; labour = lc, ur_floor = 0.045)).regional.unemployment
        li = go((; labour = lift(lc), ur_floor = 0.045)).regional.unemployment
        @test re[1:3] == li[1:3] && li[2:3] == [0.045, 0.045]
        # the realised lag carries the floor's wage into period 4; the lifted lag does not
        @test re[4] > un[4] + 2e-3
        @test abs(li[4] - un[4]) < 0.1 * (re[4] - un[4])
        @test isapprox(wint3((; labour = lift(lc), ur_floor = 0.045)), wint3((; labour = lc));
                       rtol = 1e-9)
        @test !isapprox(wint3((; labour = lc, ur_floor = 0.045)), wint3((; labour = lc));
                        rtol = 1e-3)
    end
    function endstate(o; kw...)
        mm = build(d, ModelOptions(; o..., ur_floor = 0.045))
        res = run_dynamics(mm, boom(2; kw...))
        xs = all_variables(jump_model(mm.m))
        (; res, x = value.(xs), s = start_value.(xs),
         f = [is_fixed(v) ? fix_value(v) : NaN for v in xs])
    end
    same_end(a, b) = a.x == b.x && a.s == b.s && isequal(a.f, b.f) &&
        all(isequal(a.res[k], b.res[k]) for k in (:agg, :regional, :sectoral, :skill))
    # after one binding period the model is where :realised leaves it, at two or more extra solves
    ends = map(lc -> endstate((; labour = lc)), (phillips_nominal(), lift(phillips_nominal())))
    @test same_end(ends...)
    @test ends[2].res.status.solves[1] == ends[1].res.status.solves[1]
    @test ends[2].res.status.solves[2] >= ends[1].res.status.solves[2] + 2
    # likewise where current-price budgets set the income-tax wedge after the period's last solve
    wedged(lc) = (l = deepcopy(lc); l.wedge = :income_tax; l)
    fisc = (; household = :rule, income_tax = 0.2, fiscal = :balanced,
            fiscal_instrument = :income_tax)
    ends = map(lc -> endstate((; fisc..., labour = wedged(lc)); indexation = :current),
               (phillips_nominal(), lift(phillips_nominal())))
    @test same_end(ends...)
    @test nrow(go((; fisc..., labour = wedged(lift(phillips_nominal())), ur_floor = 0.045);
                  indexation = :current).regional) == 4
    # the lifted lag is the unfloored one with capital accumulated and investment by returns
    ro = (; public_agents = :regional, capital_market = :sectoral)
    rd = (; capital_accum = true, investment_allocation = :returns)
    @test isapprox(wint3((; ro..., labour = lift(phillips_nominal()), ur_floor = 0.045); rd...),
                   wint3((; ro..., labour = phillips_nominal()); rd...); rtol = 1e-9)
    # a :replacement run with partial investment adjustment completes
    ro = (; return_investment = :replacement, public_agents = :regional, capital_market = :cet)
    @test nrow(go((; ro..., labour = lift(phillips_nominal()), ur_floor = 0.045);
                  investment_adj_speed = 0.5).regional) == 4
    # inert under alpha = 0 and where the floor never binds
    for (lc, f) in ((real_wage_curve(), 0.045), (phillips_nominal(), 0.01))
        @test uf_same(go((; labour = lc, ur_floor = f)), go((; labour = lift(lc), ur_floor = f)))
    end
    # by tier, every behavioural intercept after the binding period is the unfloored one
    ds = load_data(datadir("example_small"))
    m0 = build(ds, ModelOptions(; UF_SKILL..., labour = phillips_nominal()))
    run_dynamics(m0, uf_boom())
    m1 = build(ds, ModelOptions(; UF_SKILL..., labour = lift(phillips_nominal()), ur_floor = 0.045))
    b = ur_floor_binds(m1, run_dynamics(m1, uf_boom()))
    @test any(b.binds[b.period .== 2])
    @test all(isapprox(value(m1.m[:WINT][r, k]), value(m0.m[:WINT][r, k]); rtol = 1e-9)
              for r in ds.regions for k in ds.skills)
    # set_labour! switches it, reset_model! restores it, a drawn closure inherits it
    mm = build(d, ModelOptions(labour = phillips_nominal(), ur_floor = 0.045))
    set_labour!(mm, lift(phillips_nominal()))
    @test mm.opts.labour.floor_lag === :lifted
    reset_model!(mm)
    @test mm.opts.labour.floor_lag === :realised
    lo = ModelOptions(labour = lift(phillips_nominal()), ur_floor = 0.045)
    mc = run_montecarlo(d, lo, boom(4), MCSpec(labour = rng -> phillips_nominal()), 1; seed = 1)
    @test isapprox(vec(mc.draws[:gdp]), go((; labour = lo.labour, ur_floor = 0.045)).agg.gdp;
                   rtol = 1e-8)
    # refused where no behavioural cell carries a floor above the solver guard
    nofloor = r"floor_lag = :lifted re-solves .* no behavioural region here carries a floor above"
    @test_throws nofloor build(d, ModelOptions(labour = lift(phillips_real())))
    @test_throws nofloor set_labour!(build(d, ModelOptions(labour = phillips_real())),
                                     lift(phillips_real()))
    F = fill(NaN, length(ds.regions), length(ds.skills)); F[2:end, :] .= 0.02
    @test_throws nofloor build(ds, ModelOptions(; UF_SKILL...,
                                                behavioural_regions = [ds.regions[1]],
                                                ur_floor = F, labour = lift(phillips_real())))
    @test_throws nofloor build(d, ModelOptions(labour = lift(phillips_real()), ur_floor = 0.0))
    @test_throws r"^unknown labour_floor_lag :curve; pick from :realised, :lifted$" build(d,
        ModelOptions(labour = LabourClosure(floor_lag = :curve), ur_floor = 0.045))
end

@testset "aggregate unemployment weights" begin
    d = load_data(datadir("example_big"))
    u = [0.10, 0.06, 0.03]
    o(; kw...) = ModelOptions(; trade = :mrio, skills = true, labour_slack = :by_skill,
                              labour = LabourClosure(ur0 = u), kw...)
    R = length(d.regions)
    wb = benefit_ur0(d, o())
    @test wb == [(J = sectors_in(d, r); w = [sum(d.l0_skill[J, k]) for k in 1:3];
                  sum(w .* u) / max(sum(w), 1e-9)) for r in 1:R]
    @test ur_weights(d, o(), ur0_matrix(d, o())) ==
          [sum(d.l0_skill[sectors_in(d, r), k]) for r in 1:R, k in 1:3]
    dh = _with(d; emp0_skill = repeat((1 .- u)', length(d.sectors)))
    @test benefit_ur0(dh, o(ur_aggregate = :heads)) ≈ fill(sum(u) / 3, R) rtol = 1e-14
    @test benefit_ur0(dh, o()) == wb
    hb = benefit_ur0(d, o(ur_aggregate = :heads))
    @test hb[1] ≈ 0.047461012641597307 rtol = 1e-12
    @test hb[1] - wb[1] ≈ 0.000705746 rtol = 1e-5
    @test fiscal_transfer0(d, o(ur_aggregate = :heads, benefit_share = 0.3,
                                benefit_rule = :replacement))[1] -
          fiscal_transfer0(d, o(benefit_share = 0.3, benefit_rule = :replacement))[1] ≈
          -0.3 * sum(d.l0[sectors_in(d, 1)]) * (hb[1] / (1 - hb[1]) - wb[1] / (1 - wb[1]))
    d0 = _with(d; emp0_skill = zeros(size(d.emp0_skill)))
    z = @test_logs (:warn, r"no heads for RegionB, RegionA, RegionC, RoW") benefit_ur0(d0,
        o(ur_aggregate = :heads))
    @test z == wb
    e = copy(d.emp0_skill); e[sectors_in(d, 3), :] .= 0
    p = @test_logs (:warn, r"no heads for RegionC;") benefit_ur0(_with(d; emp0_skill = e),
        o(ur_aggregate = :heads))
    @test p[3] == wb[3] && p[[1, 2, 4]] == hb[[1, 2, 4]]
    lf = labour_force0(d, ur0_matrix(d, o()))
    e1 = copy(d.emp0_skill); e1[sectors_in(d, 3), 1] .= 0
    q = @test_logs (:warn, r"RegionC low carries a wage bill but no heads") benefit_ur0(
        _with(d; emp0_skill = e1), o(ur_aggregate = :heads))
    @test q[3] ≈ sum(lf[3, 2:3] .* u[2:3]) / sum(lf[3, 2:3]) rtol = 1e-14
    @test q[[1, 2, 4]] == hb[[1, 2, 4]]
    @test_throws r"^unknown ur_aggregate :nope; pick from :wage_bill, :heads$" build(d,
        o(ur_aggregate = :nope))
    msg = r"labour_slack = :by_skill, and :regional has one rate per region; drop it"
    @test_throws msg build(d, ModelOptions(trade = :mrio, ur_aggregate = :heads))
    for (agg, bagg) in ((:wage_bill, :auto), (:heads, :auto), (:heads, :wage_bill),
                        (:wage_bill, :heads))
        oo = o(ur_aggregate = agg, benefit_aggregate = bagg, income_tax = 0.2,
               benefit_share = 0.3, benefit_rule = :replacement, benefit_timing = :current)
        bf = _benefit_field(oo)
        mm = build(d, oo)
        run_dynamics(mm, dynoff(n_periods = 1))
        @test [unemployment_rate(mm, r) for r in d.regions] ≈ aggregate_ur0(d, oo) rtol = 1e-8
        @test [unemployment_rate(mm, r; field = bf) for r in d.regions] ≈
              benefit_ur0(d, oo) rtol = 1e-8
        @test value(mm.m[:FTX]["RegionB"]) ≈ fiscal_transfer0(d, oo)[1] rtol = 1e-8
        reset_model!(mm)
        run_dynamics(mm, dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0))
        ur = unemployment_rate(mm, "RegionB"; field = bf)
        @test abs(ur - benefit_ur0(d, oo)[1]) > 1e-6
        @test value(mm.hh.ben[1]) ≈ 0.3 * ur / (1 - ur) * _wage_emp(mm, "RegionB")[2] rtol = 1e-8
        reset_model!(mm)
        rf = run_dynamics(mm, dynoff(n_periods = 2, migration = :flow,
                                     mig_signal = :harris_todaro, mig_wage_elast = 0.5))
        emp(t) = rf.regional[rf.regional.period .== t, :employment]
        @test emp(2) ≈ emp(1) rtol = 1e-7
    end
    tr = fixture_with("example_big", md -> for r in ("RegionB", "RegionA", "RegionC", "RoW"),
                                              (t, x) in zip(SKILLS, u)
                                              md["unemployment_rate_$(t)_$r"] = repr(x) end)
    grp = ["low" => ["low"], "upper" => ["med", "high"]]
    ok = (; trade = :mrio, skills = true, labour_slack = :by_skill,
          labour = LabourClosure(ur0 = :data_skill), ur_aggregate = :heads)
    full, sub, og = load_data(tr), load_data(tr; skill_groups = grp), ModelOptions(; ok...)
    @test benefit_ur0(sub, og) ≈ benefit_ur0(full, og) rtol = 1e-12
end

@testset "benefit_aggregate weights the benefit apart from the reported rate" begin
    d = load_data(datadir("example_big"))
    u = [0.10, 0.06, 0.03]
    o(; kw...) = ModelOptions(; trade = :mrio, skills = true, labour_slack = :by_skill,
                              labour = LabourClosure(ur0 = u), income_tax = 0.2,
                              benefit_share = 0.3, benefit_rule = :replacement, kw...)
    wb, hb = benefit_ur0(d, o()), benefit_ur0(d, o(ur_aggregate = :heads))
    @test wb != hb
    for agg in (:wage_bill, :heads)
        @test benefit_ur0(d, o(ur_aggregate = agg)) == aggregate_ur0(d, o(ur_aggregate = agg))
        @test benefit_ur0(d, o(ur_aggregate = agg, benefit_aggregate = :wage_bill)) == wb
        @test benefit_ur0(d, o(ur_aggregate = agg, benefit_aggregate = :heads)) == hb
        @test aggregate_ur0(d, o(ur_aggregate = agg, benefit_aggregate = :wage_bill)) ==
              aggregate_ur0(d, o(ur_aggregate = agg))
    end
    @test fiscal_transfer0(d, o(ur_aggregate = :heads, benefit_aggregate = :wage_bill)) ==
          fiscal_transfer0(d, o())
    # under :auto the benefit's weights are the reported ones
    for oa in (o(), o(ur_aggregate = :heads))
        m = ur0_matrix(d, oa)
        @test ur_weights(d, oa, m; field = :benefit_aggregate) == ur_weights(d, oa, m)
        @test ur_weights(d, oa, m, 1; field = :benefit_aggregate) == ur_weights(d, oa, m, 1)
    end
    # the lagged outlay reads its rate on the benefit's weights, the report on its own
    ol = o(ur_aggregate = :heads, benefit_aggregate = :wage_bill)
    dc = _start_run(build(d, ol), dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0))
    @test [dc.ur_prev[r] for r in d.regions] == wb
    foreach(t -> _period!(dc, t), 1:2)
    ub = unemployment_rate(dc.mm, "RegionB"; field = _benefit_field(ol))
    @test dc.ur_prev["RegionB"] == ub && abs(ub - unemployment_rate(dc.mm, "RegionB")) > 1e-6
    @test_throws r"^unknown benefit_aggregate :nope; pick from :auto, :wage_bill, :heads$" build(d,
        o(benefit_aggregate = :nope))
    msg = r"benefit_aggregate weights the tier rates.*pays no such outlay; drop it"s
    @test_throws msg build(d, o(benefit_aggregate = :heads, benefit_rule = :wage_bill,
                                benefit_share = :auto))
    @test_throws msg build(d, ModelOptions(trade = :mrio, income_tax = 0.2, benefit_share = 0.3,
                                           benefit_rule = :replacement,
                                           benefit_aggregate = :wage_bill))
end

@testset "a behavioural region with no wage bill is refused" begin
    # RegionB's compensation booked as capital income, its heads kept or dropped
    nobill(heads) = load_data(fixture_with("example_small", md -> nothing; frame! = df -> begin
        m = df.region .== "RegionB"
        df.cap0[m] .+= df.l0[m]
        df.l0[m] .= 0.0
        foreach(t -> df[m, "l0_$t"] .= 0.0, SKILLS)
        heads || foreach(t -> df[m, "emp_$t"] .= 0.0, SKILLS)
    end))
    dh, d0 = nobill(true), nobill(false)
    b = findfirst(==("RegionB"), dh.regions)
    sk = (; trade = :mrio, skills = true)
    msg = r"no wage bill in RegionB, so no wage curve there clears a labour market"
    for (d, o) in ((d0, ModelOptions(trade = :mrio)), (d0, ruleopts(trade = :mrio)),
                   (d0, ruleopts(; sk...)), (d0, ruleopts(; sk..., labour_slack = :by_skill)),
                   (dh, ruleopts(; sk..., labour_slack = :by_skill, ur_aggregate = :heads)))
        @test_throws msg build(d, o)
    end
    # the head-count weights of the refused region are positive
    oh = ruleopts(; sk..., labour_slack = :by_skill, ur_aggregate = :heads)
    @test sum(ur_weights(dh, oh, ur0_matrix(dh, oh), b)) > 0
    # left passive, its benchmark rate is the plain tier mean in the benefit and the report
    for (d, agg) in ((d0, :wage_bill), (d0, :heads), (dh, :heads))
        o = ruleopts(; sk..., labour_slack = :by_skill, ur_aggregate = agg,
                     behavioural_regions = ["RegionA", "RoW"])
        mm = build(d, o)
        @test benefit_ur0(d, o)[b] ≈ 0.05 rtol = 1e-14
        @test unemployment_rate(mm, "RegionB"; passive = :benchmark) == benefit_ur0(d, o)[b]
    end
end

@testset "a behavioural tier with heads and no wage bill is refused under :by_skill" begin
    # RegionB's low-tier compensation booked to the middle tier, its heads kept
    d = load_data(fixture_with("example_small", md -> nothing; frame! = df -> begin
        m = df.region .== "RegionB"
        df.l0_med[m] .+= df.l0_low[m]
        df.l0_low[m] .= 0.0
    end))
    sk = (; trade = :mrio, skills = true)
    msg =
        r"no wage bill for the heads of RegionB low, so no wage curve there clears a labour market"
    for agg in (:wage_bill, :heads)
        @test_throws msg build(d, ruleopts(; sk..., labour_slack = :by_skill, ur_aggregate = agg))
    end
    # one regional curve prices the regional bill, and a passive region carries no curve
    @test build(d, ruleopts(; sk...)) isa MacroModel
    @test build(d, ruleopts(; sk..., labour_slack = :by_skill,
                            behavioural_regions = ["RegionA", "RoW"])) isa MacroModel
end

const FE_D = load_data(datadir("example_small"))
const FE_PC = 0.0125 / maximum(FE_D.co2 ./ FE_D.x0)
fe_lref(r, t) = r == "RegionA" && t >= 2 ? 1.05 : 1.0
# name, build options and drivers of each shock the labour tests apply
const FE_SHOCKS = [
    ("productivity", (;), (phil = (s, t) -> t >= 2 && startswith(s, "RegionA:") ? 0.95 : 1.0,)),
    ("labour supply", (;), (lref = fe_lref,)),
    ("demand", (;), (epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,)),
    ("income tax", (income_tax = 0.2,), (income_tax_rate = 0.3,)),
    ("carbon price", (carbon = :tax,), (carbon_price = (s, t) -> FE_PC * (t - 1),))]
"Region column c of a run, one row per period."
fe_reg(res, r, c) = res.regional[res.regional.region .== r, c]
"Benchmark wage bill of region index ri."
fe_l0(d, ri) = sum(d.l0[sectors_in(d, ri)])

@testset "full_employment holds the rate and clears the wage: $name" for (name, mo, dk) in
        FE_SHOCKS
    d = FE_D
    res = run_dynamics(build(d, ModelOptions(; labour = full_employment(), mo...)),
                       dynoff(; n_periods = 4, dk...))
    @test nrow(res.agg) == 4
    @test maximum(abs.(res.regional.unemployment .- UR0_DEFAULT)) <= 1e-10
    @test maximum(abs.(res.regional.wage .- 1)) > 1e-4
    lr = get(dk, :lref, (r, t) -> 1.0)
    for (ri, r) in enumerate(d.regions)
        # the labour force at the benchmark employment rate, all of it hired
        @test fe_reg(res, r, :employment) ≈ [fe_l0(d, ri) * lr(r, t) for t in 1:4] rtol = 1e-9
    end
end

@testset "full_employment: the wage is homogeneous, the curve's limit as beta grows" begin
    d1 = load_data(datadir("small_one_region"))
    mm = build(d1, ModelOptions(deficit_closure = :real, labour = full_employment()))
    run_dynamics(mm, dynoff(n_periods = 1))
    y0 = [value(mm.m[:Y][s]) for s in d1.sectors]
    pl0 = value(mm.m[:PL][d1.regions[1]])
    fix(mm.m[:PFX], 2.0)
    solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
    @test maximum(abs.([value(mm.m[:Y][s]) for s in d1.sectors] .- y0)) < 1e-8
    @test value(mm.m[:PL][d1.regions[1]]) ≈ 2 * pl0 rtol = 1e-8
    fix(mm.m[:PFX], 1.0)
    # the wage curve tends to the clearing wage as it steepens
    d = FE_D
    dy = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    fe = run_dynamics(build(d, ModelOptions(labour = full_employment())), dy)
    gap(B) = (r = run_dynamics(build(d, ModelOptions(labour = real_wage_curve(beta = B))), dy);
              (maximum(abs.(r.regional.wage .- fe.regional.wage)),
               maximum(abs.(r.regional.unemployment .- fe.regional.unemployment))))
    Bs = (10.0, 100.0, 1000.0, 10000.0)
    g = gap.(Bs)
    # both gaps fall as 1/beta, a decade tenfold, off by 0.062/beta measured, bound 0.1/beta
    for c in 1:2, i in 1:3
        @test abs(g[i][c] / g[i + 1][c] / 10 - 1) <= 0.1 / Bs[i]
    end
    @test g[4][1] < 1e-7 && g[4][2] < 1e-7
end

"Largest relative gap between a and b."
fe_gap(a, b) = maximum(abs.(a .- b) ./ abs.(b))
"Each region's sum of sector column c at period t."
fe_byreg(d, res, c, t) = (s = res.sectoral[res.sectoral.period .== t, :];
                          [sum(s[sectors_in(d, ri), c]) for ri in eachindex(d.regions)])
"Region column c at period t, in the dataset's region order."
fe_col(d, res, c, t) = (g = res.regional[res.regional.period .== t, :];
                        [g[g.region .== r, c][1] for r in d.regions])

@testset "full_employment: labour income and the GDP sides balance: $name" for (name, mo) in
        (("default", (;)), ("payroll tax", (payroll_tax = 0.2,)),
         ("public regional", (public_agents = :regional,)))
    d = FE_D
    mm = build(d, ModelOptions(; labour = full_employment(), mo...))
    dy = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
                phil = (s, t) -> t >= 2 && startswith(s, "RegionA:") ? 0.95 : 1.0,
                sector_accounts = true, gdp_valuation = :factor_cost)
    p = run_dynamics(mm, dy)
    # the sectors' take-home wage bill at the last solve, the household's labour endowment
    payf = 1 .- payroll_rates(d, mm.opts)
    for (ri, r) in enumerate(d.regions)
        pl = value(mm.m[:PL][r])
        paid = sum(_value(compensated_demand(mm.m[:Y][d.sectors[j]], mm.m[:PL][r]; depth = 0)) *
                   value(mm.m[:Y][d.sectors[j]]) for j in sectors_in(d, ri)) * pl / payf[ri]
        hh = pl * payf[ri] * fe_l0(d, ri) * value(mm.m[:LSC][r])
        @test abs(paid - (hh + (1 - payf[ri]) * paid)) <= 1e-9 * paid
        @test abs(paid - _wage_emp(mm, r)[2]) <= 1e-9 * paid
    end
    pub = mm.opts.public_agents === :regional
    i = (reset_model!(mm); run_dynamics(mm, _with(dy; gdp_side = :income)))
    e = pub ? (reset_model!(mm); run_dynamics(mm, _with(dy; gdp_side = :expenditure))) : nothing
    nom(x, t) = fe_col(d, x, :gdp, t) .* fe_col(d, x, :consumer_price, t)
    for t in 1:4
        gn = fe_col(d, p, :gdp_nominal, t)
        @test fe_gap(gn, nom(i, t)) <= 1e-10
        @test fe_gap(fe_byreg(d, p, :value_added_nominal, t), gn) <= 1e-10
        # the expenditure side is a volume, so it meets the others at benchmark prices
        e === nothing || t > 1 || @test fe_gap(fe_col(d, e, :gdp, t), nom(i, t)) <= 1e-10
        @test maximum(abs.(fe_col(d, p, :unemployment, t) .- UR0_DEFAULT)) <= 1e-10
    end
end

@testset "full_employment mixed with wage curves, by region and by tier" begin
    d = FE_D
    RA = d.regions[1]
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    res = run_dynamics(build(d, ModelOptions(labour = LabourClosure(beta = [Inf, 0.1, 0.1]))),
                       dy)
    for r in d.regions
        u = fe_reg(res, r, :unemployment)
        r == RA ? (@test maximum(abs.(u .- UR0_DEFAULT)) <= 1e-10) :
                  (@test maximum(abs.(u .- UR0_DEFAULT)) > 1e-4)
    end
    # a curve region keeps its passive alpha; set_labour! within the build's clearing cells
    mm = build(d, ModelOptions(labour = LabourClosure(alpha = [0.0, 0.5, 0.5],
                                                      beta = [Inf, 0.1, 0.1])))
    @test value(mm.m[:BETA][RA]) == 0.0
    set_labour!(mm, LabourClosure(beta = [Inf, 0.3, 0.2]))
    r2 = run_dynamics(mm, dy)
    @test maximum(abs.(fe_reg(r2, RA, :unemployment) .- UR0_DEFAULT)) <= 1e-10
    @test maximum(abs.(fe_reg(r2, d.regions[2], :unemployment) .- UR0_DEFAULT)) > 1e-4

    db = load_data(datadir("example_big"))
    sk(; kw...) = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill; kw...)
    cut = dynoff(n_periods = 3,
        lref_skill = (r, k, t) -> (r == "RegionB" && k == "low" && t >= 2) ? 0.9 : 1.0)
    urs(mm, r, k) = value(mm.m[:URS][r, k])
    pls(mm, r, k) = value(mm.m[:PLS][r, k])
    curve = build(db, sk())
    run_dynamics(curve, cut)
    # the low tier clears everywhere, the others keep their curve
    tier = build(db, sk(labour = LabourClosure(beta = [Inf, 0.1, 0.1])))
    rt = run_dynamics(tier, cut)
    @test all(abs(urs(tier, r, "low") - UR0_DEFAULT) <= 1e-10 for r in db.regions)
    @test abs(urs(tier, "RegionB", "med") - UR0_DEFAULT) > 1e-6
    @test pls(tier, "RegionB", "low") > pls(curve, "RegionB", "low")
    @test all(abs.(rt.skill.unemployment[rt.skill.skill .== "low"] .- UR0_DEFAULT) .<= 1e-10)
    # one cell clears
    B = fill(0.1, length(db.regions), length(db.skills))
    B[findfirst(==("RegionB"), db.regions), 1] = Inf
    cell = build(db, sk(labour = LabourClosure(beta = B)))
    run_dynamics(cell, cut)
    @test abs(urs(cell, "RegionB", "low") - UR0_DEFAULT) <= 1e-10
    @test abs(urs(cell, "RegionA", "low") - UR0_DEFAULT) > 1e-8
    @test abs(urs(cell, "RegionB", "med") - UR0_DEFAULT) > 1e-6
    # the clearing tier refuses a wint shift, the curve tiers take one
    shift(k0) = dynoff(n_periods = 2, wint = (r, k, t) -> r == "RegionB" && k == k0 && t >= 2 ?
                                                           1.01 : 1.0)
    @test_throws(
        r"^wint scales the wage intercept of RegionB low, where beta = Inf clears the wage at ur0 with no wage curve; set wint to 1 there or give beta a finite value$",
        run_dynamics((reset_model!(cell); cell), shift("low")))
    @test nrow(run_dynamics((reset_model!(cell); cell), shift("med")).agg) == 2
end

const FE_MIX = LabourClosure(beta = [Inf, 0.1, 0.1])
@testset "full_employment composes: $name" for (name, d, mo, dk) in (
        ("participation", FE_D, (participation = :elastic,), (;)),
        ("participation deflated by the consumer price", FE_D, (participation = :elastic,
         labour = LabourClosure(beta = Inf, deflator = :consumer_price)), (;)),
        ("participation by skill", load_data(datadir("example_big")),
         (trade = :mrio, skills = true, labour_slack = :by_skill, participation = :by_skill),
         (;)),
        ("payroll tax", FE_D, (payroll_tax = 0.2,), (payroll_tax = (r, t) -> t >= 2 ? 0.25 : 0.2,)),
        ("mixed income-tax wedge", FE_D, (income_tax = 0.2,
         labour = LabourClosure(beta = [Inf, 0.1, 0.1], wedge = :income_tax)),
         (income_tax_rate = 0.3,)),
        ("mixed ur_floor", FE_D, (ur_floor = 0.045, labour = FE_MIX),
         (epsilon = (r, t) -> t >= 2 ? -0.3 : 0.0,)),
        ("mixed deflator", FE_D, (labour = LabourClosure(beta = [Inf, 0.1, 0.1],
         deflator = :consumer_price),), (;)),
        ("passive fixed", FE_D, (behavioural_regions = ["RegionA", "RegionB"],), (;)),
        ("passive elastic", FE_D, (behavioural_regions = ["RegionA", "RegionB"],
         passive_labour = :elastic), (;)))
    o = ModelOptions(; labour = full_employment(), mo...)
    mm = build(d, o)
    res = run_dynamics(mm, dynoff(; n_periods = 3,
        epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0, dk...))
    @test nrow(res.agg) == 3
    # the clearing regions hold their rate; the curve regions of a mixed closure keep moving
    clr = [r for (ri, r) in enumerate(d.regions) if any(wage_clears(d, o)[ri, :])]
    rows = res.regional[in.(res.regional.region, Ref(clr)), :]
    @test maximum(abs.(rows.unemployment .- UR0_DEFAULT)) <= 1e-10
    @test maximum(abs.(res.regional.wage .- 1)) > 1e-4
    if o.participation === :elastic
        # employment is the labour force at the benchmark rate times participation
        for (ri, r) in enumerate(d.regions)
            @test fe_reg(res, r, :employment)[end] ≈
                  fe_l0(d, ri) * value(mm.m[:PART][r]) rtol = 1e-9
        end
        @test abs(value(mm.m[:PART][d.regions[1]]) - 1) > 1e-4
    end
    if o.ur_floor !== :none
        b = ur_floor_binds(mm, res)
        @test nrow(b) > 0 && !any(b.binds[in.(b.region, Ref(clr))])
    end
end

@testset "full_employment refusals" begin
    d = FE_D
    RA, RB = d.regions
    bd(lc; kw...) = build(d, ModelOptions(; labour = lc, kw...))
    alpha =
        r"^labour alpha persists a wage curve, and beta = Inf in RegionA clears the wage at ur0 with no curve to persist; set alpha = 0 there$"
    @test_throws alpha bd(LabourClosure(alpha = 0.5, beta = [Inf, 0.1, 0.1]))
    @test_throws r"beta = Inf in RegionA, RegionB, RoW clears" bd(LabourClosure(alpha = 0.5,
                                                                              beta = Inf))
    @test_throws(
        r"^labour sigma indexes a wage curve to prices, and beta = Inf in RegionA, RegionB, RoW clears the wage at ur0 with no curve to index; set sigma = 1 there$",
        bd(LabourClosure(beta = Inf, sigma = 0)))
    # a passive region's beta and alpha are read nowhere
    @test bd(LabourClosure(alpha = 0.5, beta = [Inf, 0.1, 0.1]);
             behavioural_regions = [RB, "RoW"]) isa MacroModel
    for b in (-1.0, NaN, [Inf, -0.1, 0.1])
        @test_throws r"^labour beta must be non-negative$" bd(LabourClosure(beta = b))
    end
    # the clearing cells are structural; within them set_labour! applies the same refusals
    structural =
        r"^the cells where beta = Inf clears the wage at ur0 are structural; rebuild to change them$"
    @test_throws structural set_labour!(bd(real_wage_curve()), full_employment())
    fe = bd(full_employment())
    @test_throws structural set_labour!(fe, real_wage_curve(beta = 1e6))
    @test_throws r"^labour alpha persists" set_labour!(fe, LabourClosure(alpha = 0.3, beta = Inf))
    @test set_labour!(fe, LabourClosure(beta = Inf)) === fe
    # wint has no intercept to scale where the wage clears
    @test_throws(
        r"^wint scales the wage intercept of RegionA, where beta = Inf clears the wage at ur0 with no wage curve; set wint to 1 there or give beta a finite value$",
        run_dynamics(fe, dynoff(n_periods = 2, wint = (r, k, t) -> r == RA && t >= 2 ? 1.01 : 1.0)))
    mx = bd(LabourClosure(beta = [Inf, 0.1, 0.1]))
    @test nrow(run_dynamics(mx, dynoff(n_periods = 2,
        wint = (r, k, t) -> r == RB && t >= 2 ? 1.01 : 1.0)).agg) == 2
    # floor_lag = :lifted has no floor to lift where every floored cell clears
    fe_f = fill(NaN, length(d.regions), length(d.skills))
    fe_f[1, :] .= 0.045
    lifted =
        r"^floor_lag = :lifted re-solves a period with its unemployment floors lifted, and each floored cell here clears its wage at ur0 under beta = Inf, where no floor binds; drop it$"
    @test_throws lifted bd(LabourClosure(alpha = [0.0, 0.5, 0.5], beta = [Inf, 0.1, 0.1],
                                         floor_lag = :lifted); ur_floor = fe_f)
    @test bd(LabourClosure(alpha = [0.0, 0.5, 0.5], beta = [Inf, 0.1, 0.1], floor_lag = :lifted);
             ur_floor = 0.045) isa MacroModel
end

@testset "full_employment refuses the settings only a wage curve reads" begin
    d = FE_D
    bd(lc; kw...) = build(d, ModelOptions(; labour = lc, kw...))
    @test_throws(
        r"^labour gamma sets the inflation expectations of a wage curve, and beta = Inf in RegionA clears the wage at ur0 with no curve to expect them; set gamma = 0 there$",
        bd(LabourClosure(beta = [Inf, 0.1, 0.1], gamma = 0.5)))
    @test bd(LabourClosure(beta = [0.1, Inf, Inf], gamma = [0.5, 0.0, 0.0])) isa MacroModel
    # where every behavioural cell clears, the global curve settings have no reader
    wedge =
        r"^wedge = :income_tax puts the net wage in the wage curve, and beta = Inf clears every behavioural cell at ur0 with no curve to read it; drop it, or give beta a finite value where the wedge should act$"
    floor =
        r"^ur_floor bounds the unemployment rate a wage curve moves, and beta = Inf holds every behavioural cell at ur0, above its floor; drop it, or give beta a finite value where the floor should act$"
    @test_throws wedge bd(LabourClosure(beta = Inf, wedge = :income_tax); income_tax = 0.2)
    @test_throws floor bd(full_employment(); ur_floor = 0.045)
    @test_throws floor bd(LabourClosure(beta = Inf, floor_lag = :lifted); ur_floor = 0.045)
    @test_throws floor bd(full_employment(); ur_floor = fill(NaN, 3))
    # a passive region carries no curve, so the behavioural ones decide
    @test_throws floor bd(LabourClosure(beta = [0.1, Inf, Inf]); ur_floor = 0.045,
                          behavioural_regions = ["RegionB", "RoW"])
    @test bd(LabourClosure(beta = [0.1, Inf, Inf]); ur_floor = 0.045) isa MacroModel
    # the deflator and the efficiency unit, read by participation and passive supply too
    dfl =
        r"^deflator = :consumer_price has no reader: beta = Inf clears every cell, and no participation, passive supply or migration signal is on; drop it$"
    fc = LabourClosure(beta = Inf, deflator = :consumer_price)
    @test_throws dfl run_dynamics(bd(fc), dynoff(n_periods = 2))
    @test nrow(run_dynamics(bd(fc; behavioural_regions = ["RegionA", "RegionB"],
                               passive_labour = :elastic), dynoff(n_periods = 2)).agg) == 2
    @test nrow(run_dynamics(bd(fc), dynoff(n_periods = 3, migration = :flow,
                                           mig_wage_elast = 0.05)).agg) == 3
    li =
        r"^labour_index = :none sets the efficiency unit of a wage curve, participation, elastic passive supply or migration's wage signal; beta = Inf clears all behavioural cells, and the rest are off; drop it$"
    fs = bd(full_employment(); baseline_scale = true)
    @test_throws li run_dynamics(fs, dynoff(n_periods = 2, labour_index = :none))
    # migration reads the wage per efficiency unit, so the index moves it: 9.7e-3 measured
    fr(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
    mig(li) = (reset_model!(fs); test_warns(() -> run_dynamics(fs, dynoff(n_periods = 3,
        migration = :flow, mig_wage_elast = 0.5, labour_index = li, scale = fr))).regional)
    @test maximum(abs, mig(:none).mig_scale .- mig(:productivity).mig_scale) > 5e-3
    @test_throws li run_dynamics(fs, dynoff(n_periods = 2, migration = :flow,
        mig_wage_elast = 0.5, mig_wage_basis = :head, labour_index = :none, scale = fr))
    for o in ((participation = :elastic,), (labour = FE_MIX,))
        m = build(d, ModelOptions(; labour = full_employment(), baseline_scale = true, o...))
        @test nrow(run_dynamics(m, dynoff(n_periods = 2, labour_index = :none)).agg) == 2
    end
    # the defaults of every other setting leave the preset building and running
    @test nrow(run_dynamics(bd(full_employment(); baseline_scale = true),
                            dynoff(n_periods = 2)).agg) == 2
end

@testset "full_employment in a Monte Carlo draw builds its own clearing cells" begin
    d = load_data(datadir("small_one_region"))
    dyn = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0)
    fe = run_dynamics(build(d, ModelOptions(labour = full_employment())), dyn)
    mc = run_montecarlo(d, ModelOptions(), dyn, MCSpec(labour = rng -> full_employment()), 2;
                        seed = 1)
    @test mc.n_ok == 2
    @test all(isapprox(mc.draws[:gdp][i, :], fe.agg.gdp; rtol = 1e-8) for i in 1:2)
    # draws that switch between clearing and a curve each solve on their own build
    sw = run_montecarlo(d, ModelOptions(), dyn, MCSpec(labour = rng -> rand(rng) < 0.5 ?
        full_employment() : real_wage_curve(beta = 0.1)), 4; seed = 1)
    @test sw.n_ok == 4
    # a clearing draw with a curve's persistence is refused alone
    bad = MCSpec(labour = rng -> LabourClosure(alpha = 0.5, beta = Inf))
    @test_throws r"every draw of scenario .* is refused.*labour alpha persists" run_montecarlo(d,
        ModelOptions(), dyn, bad, 2; seed = 1)
end
