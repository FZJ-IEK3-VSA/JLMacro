@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "measured spending out of the foreign stock sets its own root at the steer's" begin
    dp = load_data(datadir("example_small"))
    R, th, r = length(dp.regions), DEBT_FEEDBACK_SPEED_DEFAULT, 0.02
    tgt = 1 + r - th
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    nf = (; nfa_interest = r, nfa_feedback = :consumption)
    imp = (; nfa_rate_map = :impact)
    nfi = (; nf..., nfa_feedback_speed = :import_share)
    # the import share of consumption, every origin outside the region and the external one
    share(mc) = [(sum(dp.cons0[i, ri] for i in eachindex(dp.region_of)
                      if dp.region_of[i] != ri) + mc[ri]) / (sum(dp.cons0[:, ri]) + mc[ri])
                 for ri in 1:R]
    # the rate saved at the margin out of outside income
    speed(m, s, x = th) = (x - r .+ r .* (1 .- m .* (1 .- s))) ./ m
    open_ = ModelOptions(public_agents = :regional)
    mo = build(dp, open_)
    mu = speed(share(dp.m_c0), mo.hh.sb)
    @test nfa_feedback_speeds(mo, DynOptions(; nfi...)) ≈ mu rtol = 1e-12
    # a given target speed replaces the steer's
    @test nfa_feedback_speeds(mo, DynOptions(; nfi..., nfa_target_speed = 0.08)) ≈
          speed(share(dp.m_c0), mo.hh.sb, 0.08) rtol = 1e-12
    @test mo.hh.sb != dp.sav_rate_r
    @test nfa_feedback_speeds(build(dp, ruleopts(public_agents = :regional)),
                              DynOptions(; nfi...)) ≈
          speed(share(dp.m_c0), dp.sav_rate_r) rtol = 1e-12
    mc = build(dp, ModelOptions(trade = :mrio, public_agents = :regional))
    # spending out of wealth is no transfer, so a closed table keeps each region's rate
    @test isapprox(nfa_feedback_speeds(mc, DynOptions(; nfi...)),
                   speed(share(zeros(R)), mc.hh.sb); rtol = 1e-12)
    v = [0.1, 0.2, 0.1]
    @test nfa_feedback_speeds(mc, DynOptions(; nf..., nfa_feedback_speed = v)) == v
    @test_throws r"non-negative" nfa_feedback_speeds(mo,
        DynOptions(; nf..., nfa_feedback_speed = -0.1))
    @test_throws unknown_value(:nfa_feedback_speed, :fast) nfa_feedback_speeds(
        mo, DynOptions(; nf..., nfa_feedback_speed = :fast))
    @test nfa_feedback_of(open_, DynOptions(nfa_interest = r,
                                            nfa_feedback = :auto)) === :consumption
    @test nfa_feedback_of(open_, DynOptions(nfa_feedback = :auto)) === :none
    # example_small's external account is empty
    @test !external_live(dp)
    @test_throws r"sum to zero" run_dynamics(build(dp, open_),
        dynoff(n_periods = 2, nfa_interest = r, nfa0 = [1e5, 0.0, 0.0]))
    paid = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid)
    pc = ModelOptions(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                      tax_incidence = :source_region)
    cab = (; nfa_basis = :current_account)
    # measured on copies, the maps leave the model untouched
    d6 = DynOptions(n_periods = 6, nfa_interest = r, phil = pulse)
    mm6 = build(dp, paid)
    before = [p => value(p) for (p, _) in mm6.base_params]
    cached_maps(mm6, d6)
    @test all(value(p) == x for (p, x) in before)
    mpaid = _nfa_maps(build(dp, paid), DynOptions(; nf..., imp...))
    # the prior form settles below the impact root, each within 0.001 of its reading
    pf(o; kw...) = dominant_root(run_dynamics(build(dp, o), DynOptions(; n_periods = 40,
        nfa_interest = r, phil = pulse, report_detail = :extended, kw...)))
    @test abs(pf(paid; imp...) - 0.9624) <= 0.001
    @test abs(pf(pc; nfa_basis = :current_account, imp...) - 0.9615) <= 0.001
    d2 = load_data(datadir("small_borrower"))
    rpaid = ruleopts(public_agents = :regional, nfa_interest_incidence = :paid)
    rpc = ruleopts(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                   tax_incidence = :source_region)
    pr40(dd, o; kw...) = run_cached(build(dd, o), DynOptions(; nf..., n_periods = 40,
        phil = pulse, report_detail = :extended, kw...))
    cur = (; indexation = :current)
    # the own recursion, capital and debt held, has its root at the target: rate, floats, fit
    for (dd, o, kw, k, own, f) in ((dp, paid, (;), 0.056041, true, 6e-6),
                                   (dp, pc, cab, 0.064954, false, 3e-6),
                                   (dp, rpaid, (;), 0.035459, true, 2e-6),
                                   (dp, rpc, cab, 0.041943, false, 1.0e-5),
                                   (dp, paid, cur, 0.056297, false, 3.8e-5),
                                   (dp, ModelOptions(), (;), 0.064878, false, 2.5e-5),
                                   (dp, rpaid, cur, 0.035887, false, 2e-6))
        dl = DynOptions(; nf..., n_periods = 40, kw...)
        mm = build(dd, o)
        mk = _measured_speeds(mm, dl, cached_maps(mm, dl))
        @test allequal(mk) && abs(mk[1] - k) <= 1e-5
        # on adjacent floats to rounding, else within the 5e-7 the six-figure readings leave
        ro = maximum(abs, eigvals(cached_maps(mm, dl).companion(mk)))
        @test abs(ro - tgt) <= (own ? sqrt(eps()) : 5e-7)
        # with capital fixed and no steered coupon the stocks settle there, 5e-6 above each reading
        @test abs(dominant_root(pr40(dd, o; kw..., nfa_feedback_speed = mk)) - tgt) <= f + 5e-6
    end
    # the held rate's own root at 10, labour 10 % more productive from 3: 0.969954, 0.969866
    for (o, a, x, tol) in ((paid, 1.0, tgt, 2e-6), (paid, 1.1, 0.969954, 1e-5),
                           (rpaid, 1.1, 0.969866, 1e-5))
        dl = DynOptions(; nf..., n_periods = 40)
        mm = build(dp, o)
        mk = _measured_speeds(mm, dl, cached_maps(mm, dl))
        dc = _start_run(build(dp, o), _with(dl; nfa_feedback_speed = mk,
                                            phil = (s, t) -> t >= 3 ? a : 1.0))
        foreach(t -> _period!(dc, t), 1:10)
        @test abs(own_root(dc) - x) <= tol
    end
    # read again at 4 in 1 step: -4.47e-6 at 10 against -4.59e-5 held, bound tenfold
    dlr = DynOptions(; nf..., n_periods = 40, phil = (s, t) -> t >= 3 ? 1.1 : 1.0)
    dc = _start_run(build(dp, paid), dlr; measured = cached_measurement(build(dp, paid), dlr))
    logs, _ = Test.collect_test_logs(() -> foreach(t -> _period!(dc, t), 1:10))
    @test abs(own_root(dc) - tgt) <= 4.5e-5
    # the rate steps at the reading, ending within its error, and follows the stocks after it
    @test findall(!isnan, dc.stat.nfa_departure) == [4] && dc.stat.nfa_steps[4] >= 1 &&
          !any(l -> occursin("outside the reading's error", l.message), logs)
    check_logs(logs)
    @test iszero(diff(dc.stat.nfa_rate)[1:3]) && all(!iszero, diff(dc.stat.nfa_rate)[4:9])
    # read once the drivers settle again, at 5, within its error, a pulse runs as the held rate
    a6 = run_cached(build(dp, paid), d6)
    @test findall(!isnan, a6.status.nfa_departure) == [5] && a6.status.nfa_steps[5] == 0
    @test isequal(a6.regional,
                  run_cached(build(dp, paid), _with(d6; nfa_rate_update = :benchmark)).regional)
    @test nfa_rate_update_of(DynOptions()) === :state
    @test nfa_rate_update_of(DynOptions(nfa_rate_map = :impact)) === :benchmark
    @test nfa_rate_update_of(DynOptions(measurement_paths = :policies)) === :benchmark
    @test nfa_rate_update_of(DynOptions(n_periods = 2)) === :benchmark
    @test_throws r"nfa_rate_update sets when" _check_options(open_,
        DynOptions(nfa_rate_update = :regime), dp)
    @test_throws r"nfa_rate_update sets when" _check_options(open_,
        DynOptions(nfa_rate_update = :state), dp)
    @test_throws r"nfa_rate_update sets when" _check_options(paid,
        DynOptions(; nf..., nfa_feedback_speed = 0.1, nfa_rate_update = :benchmark), dp)
    @test_throws r"impact map's root" _check_options(paid,
        DynOptions(; nf..., imp..., nfa_rate_update = :regime), dp)
    @test_throws r"impact map's root" _check_options(paid,
        DynOptions(; nf..., imp..., nfa_rate_update = :state), dp)
    @test_throws r"under the run's policy paths" _check_options(paid, DynOptions(; nf...,
        nfa_rate_update = :regime, measurement_paths = :policies, payroll_tax = (r, t) -> 0.0), dp)
    @test_throws r"under the run's policy paths" _check_options(paid, DynOptions(; nf...,
        nfa_rate_update = :state, measurement_paths = :policies, payroll_tax = (r, t) -> 0.0), dp)
    @test_throws r"no such period" _check_options(paid,
        DynOptions(; nf..., n_periods = 2, nfa_rate_update = :state), dp)
    @test_throws unknown_value(:nfa_rate_update, :always) _check_options(paid,
        DynOptions(; nf..., nfa_rate_update = :always), dp)
    # the regime's drivers are every path the measurements' copies reset
    fs = [f for f in fieldnames(DynOptions)
          if fieldtype(DynOptions, f) in (Function, Union{Nothing,Function})]
    kd = _unshocked(DynOptions(; (f => (a...) -> 2.0 for f in fs)...))
    @test Set(DRIVER_FIELDS) == Set(f for f in fs if kd[f] === getfield(DynOptions(), f))
    # the drivers period one applies are those its policy step reads at period one
    ot = ModelOptions(esub_imp = 2.0, payroll_tax = 0.0, capital_tax = 0.0,
                      tariff = Dict(("RegionB:g3", "RegionA") => 0.0),
                      import_duty = Dict(s => 0.0 for s in d2.sectors))
    seen = Set{Symbol}()
    rec(f) = (g = something(getfield(DynOptions(), f), (a...) -> 0.0);
              (a...) -> (a[end] == 1 && push!(seen, f); g(a...)))
    dr = DynOptions(; (f => rec(f) for f in DRIVER_FIELDS
                     if f ∉ (:gdef_path, :gdef_share, :ets_cap, :ets_segment_cap, :ets_free,
                             :return_path))...)
    dcr = _start_run(build(d2, ot), dr)
    empty!(seen)
    _drive_policy!(dcr, _Carrier((; t = 1, ps = PeriodStat())))
    @test seen == Set(PERIOD_ONE_DRIVERS)
    # a run at the rate from the cached maps is the run that measures it, bit for bit
    @test isequal(a6.regional, run_dynamics(build(dp, paid), d6).regional)
    # the roots at the measured rate are the subject below, so the rate is held there
    held = (; nfa_rate_update = :benchmark)
    # small_borrower's second own root under the rule
    dr = DynOptions(; nf..., n_periods = 40)
    mr = build(d2, ruleopts())
    mkr = _measured_speeds(mr, dr, cached_maps(mr, dr))
    @test abs(sort(abs.(eigvals(cached_maps(mr, dr).companion(mkr))); rev = true)[2] - 0.942945) <=
          1e-5
    # the foreign column's root against the target
    @test abs(dominant_root(pr40(d2, ruleopts(); held...); cols = (:nfa,)) - tgt) <= 4.231e-4
    # a held debt leaves the rate unchanged under a steered coupon, bit for bit
    dl = DynOptions(; nf..., n_periods = 40)
    mp, dlr = build(dp, paid), _with(dl; debt_interest = r)
    @test _measured_speeds(mp, dlr, cached_maps(mp, dlr)) ==
          _measured_speeds(mp, dl, cached_maps(mp, dl))
    # a given target speed is delivered alike: 0.940015, the bisection to rounding
    d8 = _with(dl; nfa_target_speed = 0.08)
    mk8 = _measured_speeds(mp, d8, cached_maps(mp, d8))
    @test maximum(abs, eigvals(cached_maps(mp, d8).companion(mk8))) ≈ 0.94 atol = sqrt(eps())
    @test abs(dominant_root(pr40(dp, paid; nfa_target_speed = 0.08, held...)) - 0.94) <= 2e-5
    # over two periods the own recursion is the impact map, so the prior form is refused there
    @test_throws r"over two periods" _check_options(paid, DynOptions(; nf..., n_periods = 2,
                                                                     imp...), dp)
    @test_throws r"nfa_rate_map sets the map" _check_options(open_, DynOptions(; imp...), dp)
    @test_throws unknown_value(:nfa_rate_map, :system) _check_options(open_,
        DynOptions(nfa_interest = r, nfa_rate_map = :system), dp)
    @test_throws r"nfa_rate_map sets the map" run_dynamics(build(dp, open_),
        dynoff(; n_periods = 1, nfa_interest = r, imp...))
    # own-response weights reach the same root at other rates, under either map
    mw = nfa_feedback_speeds(build(dp, paid), DynOptions(; nf..., imp...,
                                                         nfa_rate_weights = :own_response))
    @test !allequal(mw)
    @test maximum(abs, eigvals(mpaid.impact(mw))) ≈ tgt atol = sqrt(eps())
    dlw = _with(dl; nfa_rate_weights = :own_response)
    mwo = _measured_speeds(mp, dlw, cached_maps(mp, dlw))
    @test !allequal(mwo)
    ro = maximum(abs, eigvals(cached_maps(mp, dl).companion(mwo)))
    @test ro ≈ tgt atol = sqrt(eps())
    @test_throws r"which this run does not measure" run_dynamics(build(dp, open_),
        dynoff(n_periods = 2, nfa_rate_weights = :own_response))
    # a single period applies no rate, so nothing is measured to weigh
    @test_throws r"which this run does not measure" run_dynamics(build(dp, open_),
        dynoff(n_periods = 1, nfa_interest = r, nfa_rate_weights = :own_response))
    # a foreign rate at the steer speed would place the target root at one or above
    grows = Regex("^nfa_feedback_speed = :measured needs a target speed above nfa_interest, or \
                   the stock compounds; raise debt_feedback_speed or nfa_target_speed, or give the \
                   rates\$")
    @test_throws grows _check_options(open_, DynOptions(nfa_interest = th), dp)
    # a target at the lowest root any rate reaches, at a whole stock, lies within that root's error
    rt(k) = maximum(abs, eigvals(mpaid.impact(fill(k, R))))
    @test_throws r"lowest root" nfa_feedback_speeds(build(dp, paid), DynOptions(; nf..., imp...,
        debt_feedback_speed = 1 + r - rt(1.0)))
    # the scan takes the first crossing, 0.18, where a deeper minimum at 1 lies beyond 0.55
    two(k) = k <= 0.4 ? 0.96 + 0.5 * abs(k - 0.2) : 1.06 - 0.6 * (k - 0.4)
    @test _first_scale(two, k -> 1e-4, 0.97, 1.0, 0.6, 1e-4) ≈ 0.18 atol = 1e-12
    @test_throws r"lowest root" _first_scale(k -> two(k) + 0.00995 * (k <= 0.4), k -> 1e-4,
        0.97, 1.0, 0.6, 1e-4)
    @test_throws r"no rate up to the whole stock" _first_scale(k -> 1.01 - 0.01k, k -> 1e-4,
        0.97, 1.0, 0.01, 1e-4)
    @test_throws r"agree exactly" _first_scale(two, k -> 0.0, 0.97, 1.0, 0.6, 0.0)
    @test_throws r"leaves the foreign stocks' map unchanged" _first_scale(k -> 1.01, k -> 1e-4,
        0.97, 1.0, 0.0, 1e-4)
    # a target speed nothing places, too slow or varying by region is refused, as is a freed θ
    @test_throws r"nfa_target_speed sets the root" _check_options(open_,
        DynOptions(nfa_target_speed = 0.08), dp)
    @test_throws r"nfa_target_speed sets the root" _check_options(paid, DynOptions(; nf...,
        nfa_feedback_speed = 0.1, nfa_target_speed = 0.08), dp)
    @test_throws r"must exceed nfa_interest" _check_options(paid, DynOptions(; nf...,
        nfa_target_speed = r), dp)
    @test_throws r"a rate varies by region" _check_options(paid, DynOptions(; nf...,
        nfa_target_speed = [0.08, 0.06, 0.08]), dp)
    @test_throws unknown_value(:nfa_target_speed, :fast) _check_options(paid,
        DynOptions(; nf..., nfa_target_speed = :fast), dp)
    @test_throws r"debt_feedback_speed sets the steer" _check_options(paid, DynOptions(; nf...,
        debt_feedback_speed = 0.1, nfa_target_speed = 0.08), dp)
    # the stocks' own settings are refused before a run and before a draw
    @test_throws r"rates must agree" _check_options(paid, DynOptions(nfa_interest = [r, 2r, r]), dp)
    @test_throws r"sum to zero" _check_options(paid, DynOptions(nfa_interest = r,
                                                                nfa0 = [1e5, 0.0, 0.0]), dp)
    @test_throws r"net-lending row" _check_options(ModelOptions(),
                                                   DynOptions(nfa_basis = :current_account), dp)
    @test_throws r"pools it" _check_options(open_, DynOptions(nfa_basis = :current_account), dp)
    @test_throws r"already remunerates" _check_options(ModelOptions(public_agents = :regional,
        new_capital_ownership = :saving), DynOptions(nfa_interest = r, capital_accum = true), dp)
    # a live account: the full map, the aggregate steerable
    @test external_live(d2)
    m2 = build(d2, ModelOptions())
    @test all(<(-sqrt(eps())), sum(cached_maps(m2, dr).J, dims = 1))
    # the prior form settles below the target there too
    @test dominant_root(run_dynamics(m2, DynOptions(; n_periods = 40, nfa_interest = r,
        phil = pulse, report_detail = :extended, imp...))) <= 0.9666
    # a per-region lever under fixed saving holds a root at 1 + r, so nothing is spent
    reg = ModelOptions(external = ExternalClosure(scope = :regional))
    @test nfa_feedback_of(reg, DynOptions(nfa_interest = r)) === :none
    @test_throws r"whatever is spent" run_dynamics(build(d2, reg),
        dynoff(n_periods = 2; nf...))
    # where it builds nothing, the signal placement is refused rather than advised
    @test_throws r"resolves to none here" run_dynamics(build(d2, ruleopts(external =
        ExternalClosure(scope = :regional))), dynoff(n_periods = 2, nfa_interest = r,
        nfa_spending_entry = :signal))
    @test_throws r"a rate varies by region" run_dynamics(build(d2, ModelOptions()),
        dynoff(n_periods = 2, nfa_interest = [r, 2r], nfa_feedback = :consumption))
    # under the rule
    rule = ruleopts(public_agents = :regional)
    @test nfa_feedback_of(rule, DynOptions(nfa_interest = r)) === :consumption
    @test nfa_feedback_of(rule, DynOptions(nfa_interest = r,
                                           nfa_spending_entry = :signal)) === :none
    test_warns(() -> run_dynamics(build(dp, rule), dynoff(n_periods = 2, nfa_interest = r,
                                                          nfa_spending_entry = :signal)),
               r"^nfa_feedback = :auto leaves the foreign stock unsteered under nfa_spending_entry = :signal"
               ; allow = AUTO_EMISSIONS)
    gr(fb; a = 1.02, kw...) = run_cached(build(dp, ruleopts(public_agents = :regional,
        nfa_interest_incidence = :paid)), DynOptions(; n_periods = 40, nfa_interest = r,
        phil = (s, t) -> t == 3 ? a : 1.0, report_detail = :extended, nfa_feedback = fb, kw...))
    # the prior placements, the interest's read with the spending's: 0.9510 and 0.9266 by sign
    sigi = (; nfa_spending_entry = :signal, interest_entry = :signal,
            nfa_feedback_speed = :import_share)
    @test dominant_root(gr(:consumption; sigi...)) <= 0.952
    @test dominant_root(gr(:consumption; a = 0.98, sigi...)) <= 0.928
    # unsteered 1.0050, and 1.0166 with the interest in the signal
    @test dominant_root(gr(:none)) > 1
    # in the target at the formula: 0.8300, 0.8300, 0.8479
    fi = (; nfa_feedback_speed = :import_share)
    up, down = dominant_root(gr(:auto; fi...)), dominant_root(gr(:auto; a = 0.98, fi...))
    @test up <= 0.832 && down <= 0.832
    @test abs(up - down) <= 1e-5    # 6.6e-6
    @test dominant_root(gr(:auto; closure = :frozen, fi...)) <= 0.849
    # at the measured rate, either sign and frozen: 0.970002, 0.969991, 0.970062, each +1e-5
    @test abs(dominant_root(gr(:auto; held...)) - tgt) <= 1.2e-5
    @test abs(dominant_root(gr(:auto; a = 0.98, held...)) - tgt) <= 1.9e-5
    @test abs(dominant_root(gr(:auto; closure = :frozen, held...)) - tgt) <= 7.2e-5
    # and for either sign of the stock: 0.970119 and 0.969973, 1.46e-4 apart, 1e-5 above each
    s5 = 0.05 * minimum(dp.bhi_r)
    kpos, kneg = (dominant_root(gr(:auto; a = 1.0, nfa0 = [x, 0.0, -x], held...))
                  for x in (s5, -s5))
    @test abs(kpos - tgt) <= 1.29e-4 && abs(kneg - tgt) <= 3.7e-5
    @test abs(kpos - kneg) <= 1.56e-4
    @test_throws r"household = :propensity spends it" run_dynamics(build(dp, open_),
        dynoff(n_periods = 2, nfa_interest = r, nfa_spending_entry = :signal))
    clip =
        r"^nfa_feedback_speed = :measured cannot read a signal that consumption_clip = :capacity damps one way, where nfa_spending_entry = :signal; set nfa_spending_entry = :budget, nfa_feedback_speed = :import_share, or give the rates$"
    @test_throws clip run_dynamics(build(dp, rule),
        dynoff(n_periods = 2, nfa_interest = r, nfa_feedback = :consumption,
               nfa_spending_entry = :signal))
    @test_throws r"reads in no region" run_dynamics(build(dp, rule), dynoff(n_periods = 2,
        nfa_interest = r, nfa_feedback = :consumption, nfa_spending_entry = :signal,
        nfa_feedback_speed = :import_share, closure = :frozen))
    @test_throws r"resolves to none here" run_dynamics(build(dp, rule),
        dynoff(n_periods = 2, nfa_feedback = :none, nfa_spending_entry = :signal))
    @test_throws unknown_value(:nfa_spending_entry, :wealth) run_dynamics(
        build(dp, rule), dynoff(n_periods = 2, nfa_spending_entry = :wealth))
    # a debtor spending a stock above (1 - CONS_FLOOR) of RegionA's consumption is refused
    @test (1 - CONS_FLOOR) * sum(dp.cons0[:, 1]) < 1e6
    @test_throws r"below the rule's floor" run_dynamics(build(dp, rule), dynoff(n_periods = 2,
        nfa_interest = r, nfa0 = [-1e6, 1e6, 0.0], nfa_feedback = :consumption,
        nfa_feedback_speed = 1.0))
    @test_throws clip run_montecarlo(dp, rule,
        dynoff(n_periods = 2, nfa_interest = r, nfa_feedback = :consumption,
               nfa_spending_entry = :signal), MCSpec(), 1)
    # the scarred signal's clip carries the sign, refused before a run and a draw, open to the rest
    sc = (; n_periods = 2, nfa_interest = r, closure = Dict(dp.regions[1] => :scarred))
    @test_throws r"scarred signal" run_dynamics(build(dp, rule), dynoff(; sc...))
    @test_throws r"scarred signal" _check_options(rule, DynOptions(; sc...), dp)
    @test_throws r"scarred signal" run_montecarlo(dp, rule, dynoff(; sc...), MCSpec(), 1)
    @test nrow(run_dynamics(build(dp, rule), dynoff(; sc...,
        nfa_feedback_speed = :import_share)).agg) == 2
    @test nrow(run_dynamics(build(dp, rule),
                            dynoff(; sc..., consumption_clip = :floor_only)).agg) == 2
    function mirror(; kw...)
        x = 1e-3 .* d2.bhi_r
        P, M = (reshape(run_cached(build(d2, ruleopts()), DynOptions(; n_periods = 20,
                    nfa_interest = 0.01, closure = :scarred, nfa0 = s .* x, kw...)).regional.nfa,
                        length(x), :) for s in (1.0, -1.0))
        return maximum(abs.(P .+ M)) / maximum(abs, P)
    end
    # a held rate leaves only the clip asymmetric
    @test mirror(; consumption_clip = :floor_only, held...) <= 5.8e-4
    @test abs(mirror(nfa_feedback_speed = :import_share) - 9.68e-2) <= 0.05 * 9.68e-2
    # the prior forms' exact values: the import-share rate, the impact map, the signal placements
    @test run_dynamics(build(dp, paid), DynOptions(n_periods = 8, nfa_interest = r, phil = pulse,
        nfa_feedback_speed = :import_share)).regional.nfa[end] == 464.33847088273615
    @test run_dynamics(build(dp, paid), DynOptions(n_periods = 8, nfa_interest = r, phil = pulse,
        nfa_rate_map = :impact)).regional.nfa[end] == -435.31181775638834
    sg8 = DynOptions(n_periods = 8, nfa_interest = r, phil = pulse, nfa_feedback = :consumption,
                     nfa_feedback_speed = :import_share)
    for (kw, x) in (((; nfa_spending_entry = :signal), -843.2190363807604),
                    ((; interest_entry = :signal), 806.6984078730457),
                    ((; nfa_spending_entry = :signal, interest_entry = :signal),
                     -1114.136381176766))
        # recorded with the flows in a column of their own, the form they were committed beside
        @test run_dynamics(build(dp, ruleopts(public_agents = :regional, flow_budget = :apart,
            nfa_interest_incidence = :paid)), _with(sg8; kw...)).regional.nfa[end] == x
    end
    # Monte Carlo measures once per scenario on the undrawn model, or again on every drawn one
    d2m, o2 = load_data(datadir("small_borrower")), ModelOptions()
    dm = DynOptions(n_periods = 5, nfa_interest = r, phil = pulse)
    sp(m) = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng)),
                   measure = m)
    mc(dy, m) = run_montecarlo(d2m, o2, dy, sp(m), 2; seed = 3)
    rs, rd = mc(dm, :scenario), mc(dm, :draw)
    @test rs.n_ok == rd.n_ok == 2
    mk = nfa_feedback_speeds(build(d2m, resolve_options(d2m, o2)), dm)
    # the undrawn rate given explicitly reproduces it bit for bit
    re = mc(_with(dm; nfa_feedback_speed = mk), :scenario)
    @test rs.regional[:nfa] == re.regional[:nfa]
    @test rs.regional[:nfa] != rd.regional[:nfa]
    # a draw runs on a copy of the worker's build, so it is the same whatever the worker solved
    mwk = build(d2m, resolve_options(d2m, o2))
    s0 = [start_value(v) for v in all_variables(jump_model(mwk.m))]
    dmw = _with(dm; warmstart = true)
    sw = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng)),
                dyn = rng -> _with(dmw; nfa_interest = 0.01 + 0.02 * rand(rng)))
    da = _mc_draw!(mwk, dmw, sw, hash((3, 2)), d2m, o2)
    _mc_draw!(mwk, dmw, sw, hash((3, 1)), d2m, o2)
    @test [start_value(v) for v in all_variables(jump_model(mwk.m))] == s0
    @test all(value(p) == x for (p, x) in mwk.base_params)
    @test isequal(_mc_draw!(mwk, dmw, sw, hash((3, 2)), d2m, o2).reg, da.reg)
    # with the steer and the rate measured, an empty draw is the direct run bit for bit
    rpm = ruleopts(public_agents = :regional, nfa_interest_incidence = :paid)
    dyb = DynOptions(n_periods = 4, capital_accum = true, phil = pulse, nfa_interest = r,
                     debt_interest = r)
    @test _steer_measured(rpm, dyb) && _nfa_measured(rpm, dyb)
    db = run_dynamics(build(dp, rpm), dyb).regional
    @test isequal(run_cached(build(dp, rpm), dyb).regional, db)
    for spec in (MCSpec(), MCSpec(measure = :draw), MCSpec(dyn = rng -> dyb))
        res = run_montecarlo(dp, rpm, dyb, spec, 1)
        @test all(res.regional[v][1, :, :] == permutedims(reshape(db[!, v], R, :))
                  for v in (:nfa, :debt))
    end
    @test_throws r"measures neither" run_montecarlo(d2m, o2, DynOptions(n_periods = 2),
                                                    MCSpec(measure = :draw), 1)
    @test_throws unknown_value(:measure, :never) run_montecarlo(d2m, o2, dm,
        MCSpec(measure = :never), 1)
    lend = ModelOptions(trade = :mrio, public_agents = :regional,
                        external = ExternalClosure(scope = :regional, target = :benchmark))
    @test nfa_feedback_of(lend, DynOptions(nfa_interest = r, nfa_feedback = :auto)) === :none
    @test_throws r"lending target" run_dynamics(build(dp, lend), dynoff(n_periods = 2; nf...))
    @test_throws r"nfa_feedback = :none does not build" run_dynamics(build(dp, open_),
        dynoff(n_periods = 2, nfa_feedback_speed = 0.1))
    @test_throws r"nfa_feedback = :none does not build" run_dynamics(build(dp, open_),
        dynoff(n_periods = 2, nfa_feedback_speed = :import_share))
    @test_throws unknown_value(:nfa_feedback, :wealth) run_dynamics(
        build(dp, open_), dynoff(n_periods = 2, nfa_feedback = :wealth))
    # under capital accumulation the prior form's fit reads the capital mode with the stock
    go(o, T, phil = pulse; kw...) = (mm = build(dp, o); (mm, run_cached(mm, DynOptions(;
        n_periods = T, capital_accum = true, phil, report_detail = :extended, nfa_interest = r,
        kw...))))
    _, rn = go(paid, 40; nfa_feedback = :none)
    @test dominant_root(rn) > 1
    _, r0 = go(paid, 100, (s, t) -> 1.0; nfa_feedback = :consumption)
    @test maximum(abs.(r0.sectoral.output .- 1)) <= 1e-8
    @test maximum(abs.(r0.regional.nfa)) <= 1e-8 * sum(dp.x0)
    ca = (; nfa_basis = :current_account, nfa_feedback = :consumption)
    _, rz = go(pc, 100, (s, t) -> 1.0; ca...)
    @test maximum(abs.(rz.sectoral.output .- 1)) <= 1e-8
    @test maximum(abs.(rz.regional.nfa)) <= 1e-8 * sum(dp.x0)
    # the propensity spends the unpaid return and the steer on last period's real stock
    d5 = DynOptions(n_periods = 5, capital_accum = true, phil = pulse, report_detail = :extended,
                    nfa_interest = r, nfa_feedback = :consumption)
    m5 = cached_measurement(build(dp, open_), d5)
    ra = run_dynamics(build(dp, open_), _with(d5; n_periods = 4); measured = m5)
    mb, rb = go(open_, 5; nfa_feedback = :consumption)
    F4 = ra.regional.nfa[ra.regional.period .== 4]
    m4 = rb.status.nfa_rate[end]
    @test maximum(abs.(F4)) > 1e-6 * sum(dp.x0)
    @test all(isapprox.([value(mb.m[:YXR][x]) for x in dp.regions], (r .+ m4) .* F4;
                        atol = 1e-12 * sum(dp.x0)))
end
