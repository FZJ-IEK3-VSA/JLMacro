@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "the foreign stocks' roots coupled with capital or the steered debt" begin
    dp = load_data(datadir("example_small"))
    r = 0.02
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    nf = (; nfa_interest = r, nfa_feedback = :consumption)
    paid = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid)
    pc = ModelOptions(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                      tax_incidence = :source_region)
    rpaid = ruleopts(public_agents = :regional, nfa_interest_incidence = :paid)
    cab = (; nfa_basis = :current_account)
    # the roots at the measured rate are the subject, so the rate is held there
    pr40(dd, o; kw...) = run_cached(build(dd, o), DynOptions(; nf..., n_periods = 40,
        phil = pulse, report_detail = :extended, nfa_rate_update = :benchmark, kw...))
    # coupled with capital or the steered debt, the roots lie either side: 1e-4 of each reading
    cap, cpn = (; capital_accum = true), (; debt_interest = r)
    for (dd, o, kw, x) in ((dp, paid, cap, 0.976364), (dp, paid, cpn, 0.971252),
                           (dp, rpaid, cap, 0.984417), (dp, rpaid, cpn, 0.973047),
                           (dp, pc, (; cab..., cap...), 0.974094))
        @test abs(dominant_root(pr40(dd, o; kw...)) - x) <= 1e-4
    end
    # capital and the coupon together: 0.966082, the foreign column alone, less sure, 0.958136
    rb = pr40(dp, paid; cap..., cpn...)
    @test abs(dominant_root(rb) - 0.966082) <= 1e-4
    @test abs(dominant_root(rb; cols = (:nfa,)) - 0.958136) <= 1e-4
    # the steered rule's capital mode under a coupon: 0.987500, 0.001 above; capital alone 0.987940
    rr = ruleopts(trade = :mrio, public_agents = :regional)
    yr = DynOptions(n_periods = 40, capital_accum = true, phil = pulse, report_detail = :extended,
                    debt_feedback = :path, debt_interest = r)
    rs = run_cached(build(dp, rr), yr)
    @test dominant_root(rs) <= 0.9885
    @test abs(dominant_root(rs; cols = (:capital,)) - 0.987940) <= 1e-4
    @test dominant_root(run_cached(build(dp, rr), _with(yr; debt_feedback = :none))) > 1
end

@testset "a carbon tax whose receipts the government saves, read again at its regime" begin
    dp = load_data(datadir("example_small"))
    tgt = 1 + 0.02 - DEBT_FEEDBACK_SPEED_DEFAULT
    pcc = ModelOptions(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                       tax_incidence = :source_region, carbon = :tax)
    p = 0.03 * sum(dp.x0) / sum(carbon_out(dp, pcc))
    dl = DynOptions(n_periods = 40, nfa_interest = 0.02, nfa_feedback = :consumption,
                    nfa_basis = :current_account, carbon_price = (s, t) -> t >= 3 ? p : 0.0)
    m = cached_measurement(build(dp, pcc), dl)
    function upto(dy, T)
        dc = _start_run(build(dp, pcc), dy; measured = m)
        foreach(t -> _period!(dc, t), 1:T)
        return dc
    end
    # read again at 4 in 2 steps, 1.92e-5 below at 10, bound tenfold; held, 9.2972e-4 below
    c10 = upto(dl, 10)
    @test abs(own_root(c10) - tgt) <= 2e-4 && c10.stat.nfa_steps[4] >= 1
    @test abs(own_root(upto(_with(dl; nfa_rate_update = :benchmark), 10)) - tgt + 9.297e-4) <= 1e-6
    # a two-period tax reads twice, a ramp never, a tax from period one, a vector, at period 2
    reads(f) = findall(!isnan,
                       upto(_with(dl; n_periods = 8, carbon_price = f), 8).stat.nfa_departure)
    @test reads((s, t) -> 3 <= t <= 4 ? p : 0.0) == [4, 6]
    @test isempty(reads((s, t) -> t >= 3 ? p * (t - 2) / 10 : 0.0))
    v = fill(1e-3 * p, 8)
    @test reads((s, t) -> v[t]) == [2]
    # productivity applies from period 2, so held from period 1 it is the shock from 2, read at 3
    z = (s, t) -> 0.0
    pa, pb = (upto(_with(dl; n_periods = 8, carbon_price = z, phil = f), 3)
              for f in ((s, t) -> 1.1, (s, t) -> t >= 2 ? 1.1 : 1.0))
    @test findall(!isnan, pa.stat.nfa_departure) == [3]
    @test isequal(pa.stat, pb.stat) && isequal(pa.reg, pb.reg)
    # a pulse is read once the drivers settle again, at 5, and a stationary run reads nothing
    @test reads((s, t) -> t == 3 ? p : 0.0) == [5]
    qs, qr = (upto(_with(dl; n_periods = 8, carbon_price = z, nfa_rate_update = u), 8)
              for u in (:state, :regime))
    @test all(isnan, qs.stat.nfa_departure) && isequal(qs.reg, qr.reg) && isequal(qs.agg, qr.agg)
    # the prior form reads at 4 and takes one chord step, like the committed run: 6.3e-11 off
    cr = upto(_with(dl; nfa_rate_update = :regime), 10)
    @test isapprox(cr.reg.nfa[end], 788078.6109317094; rtol = 1e-10) &&
          "nfa_steps" ∉ names(cr.stat)
    steep(k) = _start_run(build(dp, pcc), _with(dl; n_periods = 5);
        measured = merge(m, (; fit = merge(m.fit, (; slope = k * m.fit.slope)))))
    # a slope a thousandfold too steep moves the root past its errors, so the secant ends the steps
    cw = steep(1e3)
    lw, _ = Test.collect_test_logs(() -> foreach(t -> _period!(cw, t), 1:4))
    @test !any(l -> occursin("outside the reading's error", l.message), lw)
    check_logs(lw)
    @test cw.stat.nfa_steps[4] == 2 && abs(cw.stat.nfa_residual[4]) < abs(cw.stat.nfa_departure[4])
    # a millionfold slope moves the root within its errors, so the reading ends held with a warning
    cw = steep(1e6)
    @test_logs((:warn,
                r"^period 4: the foreign rate read again leaves its own root \S+ from the target after 2 steps, outside the reading's error \S+$"),
               foreach(t -> _period!(cw, t), 1:4))
    @test cw.stat.nfa_steps[4] == 2 && cw.stat.nfa_residual[4] == cw.stat.nfa_departure[4] &&
          maximum(cw.nfamu) == cw.stat.nfa_rate[4]
    # the reading at 4 read again, at a cap or on a fit whose target one of its bounds decides
    inf = Test.Logging.Info
    function at4(mx; cap = NFA_READ_MAX_STEPS, bounds = false)
        dc = _start_run(build(dp, pcc), _with(dl; n_periods = 6, report_detail = :extended);
                        measured = mx, bounds)
        foreach(t -> _period!(dc, t), 1:3)
        dc.nfa_update[] = false
        _period!(dc, 4)
        dc.nfa_update[] = true
        lw, _ = Test.collect_test_logs(() -> _nfa_reread!(dc, 4; cap); min_level = inf)
        return dc, lw
    end
    claim(dc) = _status_claim(dc.stat, :nfa_residual, dl, 3)
    on(tg) = merge(m, (; fit = merge(m.fit, (; target = tg))))
    # capped at one step the root sits 1.7e-5 off, 68 errors, where the second step meets it
    c1, lw = at4(m; cap = 1)
    capped =
        r"^period 4: the foreign rate read again stopped at its cap of 1 step, its own root \S+ from the target, outside the reading's error \S+; raise nfa_read_max_steps in the parameters file$"
    check_logs(lw, capped; allow = AUTO_EMISSIONS, min_level = inf)
    @test c1.stat.nfa_steps[4] == 1 && abs(c1.stat.nfa_residual[4]) > c1.stat.nfa_tol[4] &&
          claim(c1) > 1
    # at a cap of two the last step meets the root: the cap neither warns nor fails the claim
    c2, lw = at4(m; cap = 2)
    check_logs(lw; allow = AUTO_EMISSIONS, min_level = inf)
    @test c2.stat.nfa_steps[4] == 2 && claim(c2) <= 1
    # a target of zero no rate reaches: held at the bound, every region spending its whole stock
    cu, lw = at4(on(0.0))
    bound =
        r"^period 4: the foreign rate read again reaches its bound, RegionA, RegionB, RoW spending the whole stock in a period, with the stock's own root \S+ against the target 0\.0; set a slower nfa_target_speed, or give the rates$"
    check_logs(lw, bound; allow = AUTO_EMISSIONS, min_level = inf)
    @test maximum(cu.nfamu) == 1 / maximum(m.fit.w) && claim(cu) > 1
    # a target above the unspent root: held at zero, met with a note, once in the run
    cl, lw = at4(on(1.05))
    held =
        r"^period 4: the foreign rate read again is held at zero, where the stock's own root \S+ is already below the target 1\.05; the target counts as met$"
    check_logs(lw, (:info, held); allow = AUTO_EMISSIONS, min_level = inf)
    @test all(iszero, cl.nfamu) && cl.stat.nfa_residual[4] == 0 && claim(cl) == 0
    x = cl.nfa ./ cl.xsc
    again() = first(Test.collect_test_logs(() -> _nfa_read!(cl, 4, cl.nfa_fit[], x, zero(x));
                                           min_level = inf))
    check_logs(again(); allow = AUTO_EMISSIONS, min_level = inf)
    cl.nfa_low[] = false
    check_logs(again(), (:info, held); allow = AUTO_EMISSIONS, min_level = inf)
    @test all(iszero, cl.nfamu)
    # period 5's record on the rate read at 4: each region's flag, and its root's distance
    function rec5(tg)
        dc, _ = at4(on(tg); bounds = true)
        q, x = dc.nfa_root[], maximum(dc.nfamu)
        _period!(dc, 5)
        sl = metadata(dc.onbound, "slack")
        r5(v) = filter(x -> x.period == 5 && startswith(x.variable, "clip:nfa_rate"), v)
        return dc, q, x, r5(dc.onbound), r5(sl)
    end
    top = argmax(m.fit.w)
    for (tg, side) in ((m.fit.target, nothing), (0.0, :upper), (1.05, :lower))
        dc, q, x, fl, sl = rec5(tg)
        @test nrow(sl) == length(dp.regions) && metadata(dc.onbound, "nfa_root")[5] == q
        d = sl.slack[findfirst(==("clip:nfa_rate[$(dp.regions[top])]"), sl.variable)]
        if side === nothing
            # met inside: the root is the rate, its distance positive, no flag
            @test q == x && 0 < q < 1 && d == min(q, 1 - q) && nrow(fl) == 0
        else
            # held at a bound: the secant's root beyond it, its distance negative on that side
            @test d < 0 && sl.bound[findfirst(==("clip:nfa_rate[$(dp.regions[top])]"),
                                              sl.variable)] === side
            @test side === :upper ? q > 1 && d == 1 - q : q < 0 && d == q
            @test "clip:nfa_rate[$(dp.regions[top])]" in fl.variable
        end
    end
    # on a path the bounds decide alike: the rate read by hand on the measured lags' companion
    comp = _nfa_lags(build(dp, pcc), dl).companion
    onpath(tg) = Test.collect_test_logs(; min_level = inf) do
        _rate_on_path(build(dp, pcc), _with(dl; n_periods = 12), m.nfa, on(tg).fit, comp)
    end
    lw, (mu, g) = onpath(1.05)
    pheld =
        r"^the foreign rate on its path is zero, where the stocks' roots average \S+, already below the target 1\.05; the target counts as met$"
    check_logs(lw, (:info, pheld); allow = AUTO_EMISSIONS, min_level = inf)
    @test all(iszero, mu) && !g.settled
    lw, (mu, g) = onpath(0.0)
    pbound =
        r"^the foreign rate on its path reaches its bound, RegionA, RegionB, RoW spending the whole stock in a period, with the stocks' roots averaging \S+ against the target 0\.0; set a slower nfa_target_speed, or give the rates$"
    check_logs(lw, pbound; allow = AUTO_EMISSIONS, min_level = inf)
    @test mu == (1 / maximum(m.fit.w)) .* m.fit.w && g.rerr > 0.4
    # a run at that rate reads it again at 4 on its path, held at the bound, and fails its claim
    cp, lw = at4(merge(m, (; nfa = mu, fit = g)))
    check_logs(lw, bound; allow = AUTO_EMISSIONS, min_level = inf)
    @test cp.stat.nfa_steps[4] == 0 && claim(cp) > 1
    # the held rate is the committed run's, bit for bit
    paid = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid)
    y8 = DynOptions(n_periods = 14, nfa_rate_update = :benchmark, nfa_interest = 0.02,
                    phil = (s, t) -> t >= 3 ? 1.1 : 1.0, report_detail = :extended)
    @test run_cached(build(dp, paid), y8).regional.nfa[end - 2] === -171918.25535749085
end
