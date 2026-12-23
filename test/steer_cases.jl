@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "the steer meets its gap across agents, shocks, closures and draws" begin
    de, dp = load_data(datadir("small_open")), load_data(datadir("example_small"))
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    on, oreg = ModelOptions(), ModelOptions(public_agents = :regional)
    reg, di = (; trade = :mrio, public_agents = :regional), (; debt_interest = 0.02)
    y(ph; kw...) = DynOptions(; n_periods = 40, phil = ph, report_detail = :extended,
                              debt_feedback = :path, kw...)
    # per-agent speeds, opposite shocks, a reversal
    opp = (s, t) -> t >= 3 ? (startswith(s, "RegionA") ? 1.01 : 0.99) : 1.0
    rev = (s, t) -> 3 <= t <= 12 ? 0.9 : t >= 13 ? 1.1 : 1.0
    for (ph, kw, m) in ((pulse, (; debt_feedback_speed = [0.05, 0.2]), 1.2e-9),
                        (opp, (;), 1.5e-10), (rev, (;), 5.5e-11))
        dc = steered(build(de, oreg), y(ph; kw...))
        @test within(dc) && all(steer_miss(dc) .<= m)
        # the last step repeats the best gap, so no solve follows
        ph === opp && @test dc.stat.solves[2:end] == dc.stat.steer_steps[2:end] .+ 1
    end
    # the kinked return of a scarred region under the capacity clip
    sc = Dict(dp.regions[1] => :scarred)
    dip = (s, t) -> t == 3 ? 0.98 : 1.0
    dc = steered(build(dp, ruleopts(; reg...)), y(dip; di..., closure = sc))
    @test within(dc) && all(steer_miss(dc) .<= 9.7e-11)
    # real closure, coupon: 1.12e-10 of stock, tenfold; root 0.974696, 0.001 above; unsteered 1.0239
    ro = ModelOptions(; reg..., deficit_closure = :real)
    yr = y(pulse; capital_accum = true, di...)
    dc = steered(build(dp, ro), yr)
    @test within(dc) && all(steer_miss(dc) .<= 1.2e-9)
    @test dominant_root(_frames(dc)) <= 0.9757 && dominant_root(run_cached(build(dp, ro),
        _with(yr; debt_feedback = :none))) > 1
    # foreign stocks, read again during the run
    pe = ModelOptions(; reg..., nfa_interest_incidence = :paid, tax_incidence = :source_region)
    ye = y(pulse; capital_accum = true, nfa_interest = 0.02, nfa_basis = :current_account, di...)
    @test length(cached_measurement(build(dp, pe), ye).steer.err) == 39
    dc = steered(build(dp, pe), ye)
    @test within(dc) && all(steer_miss(dc) .<= 2.0e-10)
    # root 0.969156, 0.001 above
    @test dominant_root(_frames(dc)) <= 0.9702
    # halved steps: RegionA's stock 15 times its purchases and a flipped slope
    rd = ModelOptions(public_agents = :regional, deficit_closure = :real)
    yd = DynOptions(n_periods = 4, phil = pulse, debt_feedback = :path,
                    debt0 = [15 * public_budgets(de, rd).g[1], 0.0])
    md = cached_measurement(build(de, rd), yd)
    flip = (; md.nfa, steer = (; q = -md.steer.q, md.steer.err))
    dc = _start_run(build(de, rd), yd; measured = flip)
    foreach(t -> _period!(dc, t), 1:4)
    @test nrow(dc.agg) == 4 && within(dc)
    # a slope thirty times too flat: steps past the whole outlay halved unsolved, 8 steps a period
    g6 = public_budgets(de, oreg).g
    y6 = DynOptions(n_periods = 6, phil = (s, t) -> t == 6 ? 1.05 : (t >= 3 ? 0.98 : 1.0),
                    debt_feedback = :path, debt0 = [0.5 * g6[1], -0.5 * g6[2]])
    m6 = cached_measurement(build(de, oreg), y6)
    r6 = run_dynamics(build(de, oreg), y6;
                      measured = (; m6.nfa, steer = (; q = 30 .* m6.steer.q, m6.steer.err)))
    @test r6.status.steer_steps[2:end] == fill(8, 5)
    @test r6.status.solves[2:end] == r6.status.steer_steps[2:end] .+ 1
    @test all(r6.status.steer_gap[2:end] .<= 1)
    # under the price anchor the outlay is solved, so a step past it fails there and is halved
    oa = ModelOptions(trade = :mrio, deficit_closure = :realised, public_agents = :regional)
    ga = public_budgets(dp, oa).g
    ya = _with(y6; debt0 = [0.5 * ga[1], -0.5 * ga[2], 0.0])
    ma = cached_measurement(build(dp, oa), ya)
    ra = run_dynamics(build(dp, oa), ya;
                      measured = (; ma.nfa, steer = (; q = 30 .* ma.steer.q, ma.steer.err)))
    # measured: four failed solves a period, then 9 steps to the gap
    @test ra.status.steer_steps[2:end] == fill(9, 5) && ra.status.solves[2:end] == fill(14, 5)
    @test all(ra.status.steer_gap[2:end] .<= 1)
    # under flow_budget = :apart the rule's flows out of the stocks keep a column of their own
    rl = ruleopts(trade = :mrio, flow_budget = :apart)
    yx = DynOptions(; n_periods = 4, phil = pulse, nfa_interest = 0.02,
                    nfa_feedback = :consumption, nfa_feedback_speed = 0.05)
    dx = _start_run(build(dp, rl), yx)
    foreach(t -> _period!(dx, t), 1:3)
    pp = _Carrier((; t = 4, ps = PeriodStat()))
    _drive_policy!(dx, pp)
    _period_update!(dx, 4)
    M = dx.M
    for (ri, r) in enumerate(dp.regions)
        Ct, C = _rule_target(dx, ri, r, 4, dx.pcons[r], true)
        @test Ct != C
        @test value(M[:CBX][r]) ≈ (Ct - C) * dx.gu[ri] * dx.pcons[r] rtol = 1e-12
        @test value(M[:CBUD][r]) ≈ C * dx.gu[ri] * dx.pcons[r] rtol = 1e-12
    end
    @test _solve_period!(dx, pp) in (LOCALLY_SOLVED, OPTIMAL) && value(M[:ANC]) != 1
    @test all(_cbud(dx.mm, r) == value(M[:CBUD][r]) * value(M[:ANC]) + value(M[:CBX][r])
              for r in dp.regions)
    # by default they ride the consumption budget over the solved scale, with no column
    dz = _start_run(build(dp, ruleopts(trade = :mrio)), yx)
    foreach(t -> _period!(dz, t), 1:3)
    pz = _Carrier((; t = 4, ps = PeriodStat()))
    _drive_policy!(dz, pz)
    _period_update!(dz, 4)
    @test !haskey(MPSGE.object_dict(dz.M), :CBX)
    for (ri, r) in enumerate(dp.regions)
        Ct, C = _rule_target(dz, ri, r, 4, dz.pcons[r], true)
        @test dz.cbflow[ri] ≈ (Ct - C) * dz.gu[ri] * dz.pcons[r] rtol = 1e-12
        @test dz.cbrule[ri] ≈ C * dz.gu[ri] * dz.pcons[r] rtol = 1e-12
    end
    @test _flow_scale!(dz, pz, _solve_period!(dz, pz)) in (LOCALLY_SOLVED, OPTIMAL)
    @test all(isapprox(_cbud(dz.mm, r), dz.cbrule[ri] * value(dz.M[:ANC]) + dz.cbflow[ri];
                       rtol = 1e-12) for (ri, r) in enumerate(dp.regions))
    # its residual is on the status row; a re-solve that fails to lower it stops there, warned
    @test pz.ps.budget_resid < DynOptions().current_rtol && startswith(pz.ps.budget_worst, "CBUD[")
    y0 = _with(yx; current_rtol = 0.0)
    dl = _Carrier(merge(getfield(dz, :vals), Dict{Symbol,Any}(:dyn => y0)))
    sf = test_warns(() -> _flow_scale!(dl, pz, LOCALLY_SOLVED),
        r"^period 4: the rule's flows out of the stocks settle on the anchor scale only to \S+, above current_rtol = 0\.0; build with flow_budget = :apart, which carries them in a column of their own$")
    @test sf == LOCALLY_SOLVED
    @test pz.ps.budget_iters >= 2
    # without the column, the anchor scale is iterated each period
    dz = _start_run(build(dp, ruleopts(trade = :mrio)), yx)
    for t in 1:yx.n_periods
        @test _period!(dz, t)
        cb = [value(dz.M[:CBUD][dz.Rg[ri]]) for ri in eachindex(dp.regions)]
        tg = dz.cbrule .+ dz.cbflow ./ value(dz.M[:ANC])
        t > 1 && @test all(abs.(tg .- cb) .<= DynOptions().current_rtol .* max.(cb, dp.c0_r))
    end
    # settled at once in periods 2 and 3, and to 9.4e-13 by one re-solve in period 4
    @test isnan(dz.stat.budget_resid[1]) && dz.stat.budget_iters[2:end] == [1, 1, 2] &&
          all(dz.stat.budget_resid[2:end] .< 1e-12)
    @test any(!iszero, dz.cbflow)
    # with no flow the column is the forms' one difference, which :vector does not see
    ya = DynOptions(n_periods = 8, indexation = :current, phil = (s, t) -> t >= 3 ? 0.9 : 1.0)
    ra = (; trade = :mrio, public_agents = :regional)
    fa, fb = (run_dynamics(build(dp, ruleopts(; ra..., o...)), ya).regional
              for o in ((;), (; flow_budget = :apart)))
    @test names(fa) == names(fb) && fa.period == fb.period && fa.region == fb.region
    # largest gap over the column's largest magnitude 3.79e-15 (nfa); bound tenfold
    @test all(isequal(isnan.(fa[!, c]), isnan.(fb[!, c])) &&
              maximum(abs, filter(!isnan, fa[!, c] .- fb[!, c]); init = 0.0) <=
              3.8e-14 * maximum(abs, filter(!isnan, fa[!, c]); init = 0.0)
              for c in names(fa)[3:end])
    # under :rows, bit for bit; 29071.833522922127 before the capped refinery's residue was tax
    dx3 = load_data(datadir("example_big"))
    yw = DynOptions(n_periods = 6, indexation = :current, budget_accel = :rows,
                    phil = (s, t) -> t >= 3 ? 0.9 : 1.0)
    nfa6(o) = run_dynamics(build(dx3, ruleopts(; public_agents = :regional, o...)), yw).regional
    @test nfa6((;)).nfa[10] === 29071.8335229042
    @test_throws r"flow_budget = :apart" build(dp, ModelOptions(flow_budget = :apart))
    @test_throws r"flow_budget = :apart" _check_options(ModelOptions(flow_budget = :apart),
                                                        DynOptions(), dp)
    @test_throws unknown_value(:flow_budget, :column) _check_options(
        ruleopts(flow_budget = :column), DynOptions(), dp)
    # every draw steps from the undrawn measurement and is the direct run of its draw, bit for bit
    ym = DynOptions(n_periods = 6, phil = pulse, debt_feedback = :path)
    sp = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng)))
    res = run_montecarlo(de, on, ym, sp, 2; seed = 3)
    @test res.n_ok == 2
    for i in 1:2
        mm = build(de, on)
        set_elasticity!(mm, :ESUB_X, 1.5 + rand(MersenneTwister(hash((3, i)))))
        dc = _start_run(mm, ym; measured = cached_measurement(build(de, on), ym))
        foreach(t -> _period!(dc, t), 1:6)
        @test within(dc) && res.regional[:debt][i, :, :] == permutedims(reshape(dc.reg.debt, 2, :))
    end
    # a draw whose steps do not contract is refused alone
    ys = DynOptions(n_periods = 5, phil = (s, t) -> t >= 2 ? 1.02 : 1.0, debt_feedback = :path)
    mr = cached_measurement(build(de, oreg), ys)
    far = (; mr.nfa, steer = (; q = 1e3 .* mr.steer.q, mr.steer.err))
    @test occursin("do not contract", _mc_draw!(build(de, oreg), ys, sp, hash((3, 1)),
                                                de, oreg; measured = far))
end

@testset "the foreign rate read on the state follows the stocks between readings" begin
    d2 = load_data(datadir("small_open"))
    y2 = DynOptions(n_periods = 40, nfa_interest = 0.02, nfa_feedback = :consumption,
                    phil = (s, t) -> t >= 3 ? 1.1 : 1.0)
    m2 = cached_measurement(build(d2, ModelOptions()), y2)
    c2 = _start_run(build(d2, ModelOptions()), y2; measured = m2)
    ch = _start_run(build(d2, ModelOptions()), _with(y2; nfa_rate_update = :benchmark);
                    measured = m2)
    # the read rate lands nearer the target than the held one, at 10 and 30
    for (T, b) in ((10, 3.4e-5), (30, 9.0e-6))
        logs, _ = Test.collect_test_logs(() -> foreach(t -> _period!(c2, t), (nrow(c2.agg) + 1):T))
        @test !any(l -> occursin("outside the reading's error", l.message), logs)
        check_logs(logs)
        foreach(t -> _period!(ch, t), (nrow(ch.agg) + 1):T)
        (r, _), (h, _) = only(_fork_root(c2, m2.fit.order)), only(_fork_root(ch, m2.fit.order))
        @test abs(r - m2.fit.target) <= b
        @test abs(r - m2.fit.target) < 0.25 * abs(h - m2.fit.target)
    end
    @test findall(!isnan, c2.stat.nfa_departure) == [4, 23]
end

@testset "the foreign rate read again under a steer, own-period indexation and Monte Carlo" begin
    dp, d2 = load_data(datadir("example_small")), load_data(datadir("small_borrower"))
    # steered under own-period indexation with capital: read at 3 to 5, the twin at the run's rate
    pe = ModelOptions(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                      tax_incidence = :source_region)
    yc = DynOptions(n_periods = 6, capital_accum = true, indexation = :current,
                    debt_feedback = :path, debt_interest = 0.02, nfa_interest = 0.02,
                    nfa_basis = :current_account, phil = (s, t) -> 1.1)
    dc = steered(build(dp, pe), yc)
    @test within(dc) && findall(!isnan, dc.stat.nfa_departure) == [3, 4, 5]
    @test dc.stat.nfa_rate[4] < dc.stat.nfa_rate[3] && dc.steer_twin[].nfamu == dc.nfamu
    # a twin that fails at 4 truncates the run, and its row carries the rate read again at 3
    dt = _start_run(build(dp, pe), yc; measured = cached_measurement(build(dp, pe), yc))
    foreach(t -> _period!(dt, t), 1:3)
    set_attribute(jump_model(dt.steer_twin[].M), "major_iteration_limit", 0)
    _displace_starts!(dt.steer_twin[].M)
    ok = test_warns(() -> _period!(dt, 4),
                    r"^period 4: the steer's unsteered twin, against which its gap is read, does not solve",
                    r"^period 4: the parameter continuation reached ")
    @test !ok && dt.stat.twin_status[4] == "ITERATION_LIMIT"
    @test dt.stat.nfa_rate[4] == maximum(dt.nfamu) < dt.stat.nfa_rate[3]
    # a path given as a vector over the horizon is read at 3, the copies held within it
    o2, vv = ModelOptions(), [1.0, 1.1, 1.1, 1.1, 1.1]
    dm = DynOptions(n_periods = 5, nfa_interest = 0.02, phil = (s, t) -> vv[t])
    md = cached_measurement(build(d2, o2), dm)
    dv = _start_run(build(d2, o2), dm; measured = md)
    foreach(t -> _period!(dv, t), 1:5)
    @test findall(!isnan, dv.stat.nfa_departure) == [3]
    sp(ms) = MCSpec(elasticities = Dict{Symbol,Function}(:ESUB_X => rng -> 1.5 + rand(rng)),
                    measure = ms)
    @test all(run_montecarlo(d2, o2, dm, sp(ms), 2; seed = 3).n_ok == 2
              for ms in (:scenario, :draw))
    # a measurement given without its fit is refused, and a draw returns the refusal
    @test occursin("carries none", _mc_draw!(build(d2, o2), dm, sp(:scenario), hash((3, 1)), d2,
                                             o2; measured = (; md.nfa, steer = nothing)))
    # a zero rate, which no fixture measures, is stepped up on the uniform weights; held, zero
    paid = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid)
    tgt = 1 + 0.02 - DEBT_FEEDBACK_SPEED_DEFAULT
    dz = DynOptions(n_periods = 40, nfa_interest = 0.02, nfa_feedback = :consumption,
                    phil = (s, t) -> t >= 3 ? 1.1 : 1.0)
    mz = build(dp, paid)
    mp = cached_maps(mz, dz)
    fz = _rate_fit(mz, dz, mp, zeros(3))
    # the slope at zero is the forward difference over one spacing, not the central one
    rt(x) = maximum(abs, eigvals(mp.companion(x .* ones(3))))
    hz = mp.err / opnorm(mp.companion(ones(3)) .- mp.companion(zeros(3)))
    @test fz.w == ones(3) && fz.slope === (rt(hz) - rt(0.0)) / hz && fz.slope < 0
    zstart(up, f = fz) = _start_run(build(dp, paid), _with(dz; nfa_rate_update = up);
                                    measured = (; nfa = zeros(3), fit = f, steer = nothing))
    zero_run(up) = (dc = zstart(up); foreach(t -> _period!(dc, t), 1:10); dc)
    # a root that does not fall in the scale is refused only where the rate is read again
    @test_throws r"does not fall in the scale" zstart(:regime, merge(fz, (; slope = 0.0)))
    @test_throws r"does not fall in the scale" zstart(:state, merge(fz, (; slope = 0.0)))
    @test zstart(:benchmark, merge(fz, (; slope = 0.0))).nfa_fit[].slope == 0
    zr, zb = zero_run(:regime), zero_run(:benchmark)
    @test findall(!isnan, zr.stat.nfa_departure) == [4] && all(>(0), zr.nfamu)
    @test iszero(zb.nfamu)
    # one step from 3.69e-2 above, on the one-sided slope at zero, ends 1.89e-4 below at 10; tenfold
    @test abs(own_root(zr) - tgt) <= 1.9e-3
    zs = zero_run(:state)
    @test findall(!isnan, zs.stat.nfa_departure) == [4] && zs.stat.nfa_steps[4] >= 1 &&
          all(>(0), zs.nfamu)
    # under the default, -8.04e-6 at 10 after 3 steps; tenfold
    @test abs(own_root(zs) - tgt) <= 8.1e-5
end

@testset "the steer meets its gap where the unemployment floor binds" begin
    d = load_data(datadir("example_small"))
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    boom(x) = (r, t) -> r == "RegionA" && t >= 2 ? x : 0.0
    reg = (; trade = :mrio, public_agents = :regional)
    sk = (; reg..., skills = true, labour_slack = :by_skill)
    y(T, ep; kw...) = DynOptions(; n_periods = T, phil = pulse, epsilon = boom(ep),
                                 debt_feedback = :path, report_detail = :extended, kw...)
    lb(v) = lower_bound(MPSGE.get_variable(v))
    # the last period solved again at its steer from displaced starts, its floored cells below
    function below!(dc)
        M = dc.M
        xs = all_variables(jump_model(M))
        uv = [M[:URS][r, k] for r in d.regions for k in d.skills]
        x0, u0 = value.(xs), value.(uv)
        onb = [value(v) == lb(v) for v in uv]
        xb = copy(x0)
        for v in uv[onb]
            xb[findfirst(==(MPSGE.get_variable(v)), xs)] =
                lb(v) * (1 - 2 * sqrt(PATH_DEFAULT_TOLERANCE))
        end
        pp = _Carrier((; t = nrow(dc.agg), ps = PeriodStat()))
        st = _steer_solve!(dc, pp, copy(dc.steer), xb; displace = true)
        return (; st, n = count(onb), dx = maximum(abs.(value.(xs) .- x0) ./ max.(abs.(x0), 1.0)),
                du = maximum(abs.(value.(uv) .- u0)),
                exact = all(value(v) == lb(v) for v in uv[onb]))
    end
    mo = ModelOptions(; sk..., ur_floor = 0.045)
    dy = y(8, -0.3)
    dc = steered(build(d, mo), dy)
    b = ur_floor_binds(dc.mm, _frames(dc))
    @test within(dc) && all(steer_miss(dc) .<= 1.3e-11)
    @test count(b.binds) == 11 && all(b.unemployment .>= 0.045) &&
          all(b.unemployment[b.binds] .== 0.045)
    # the measurement runs unshocked, where a floor below ur0 never binds
    @test cached_measurement(build(d, mo), dy).steer.q ==
          cached_measurement(build(d, ModelOptions(; sk...)), dy).steer.q
    s = below!(dc)
    @test _solved(s.st) && s.n == 2 && s.exact && s.dx <= 6e-13 && s.du <= 2.2e-13
    # the real closure with capital re-solves to the solver's tolerance, floor or not
    mr = ModelOptions(; sk..., deficit_closure = :real, depreciation_fund = :none,
                      ur_floor = 0.045)
    dr = steered(build(d, mr), y(6, -0.6; capital_accum = true))
    @test within(dr) && count(ur_floor_binds(dr.mm, _frames(dr)).binds) == 12
    s = below!(dr)
    @test _solved(s.st) && s.n == 2 && s.exact && s.dx <= 3.4e-5 && s.du <= 1.2e-7
    # a policy path the measurement keeps drives its copies to the floor
    po = ModelOptions(; reg..., payroll_tax = 0.2, ur_floor = 0.045)
    yp = DynOptions(n_periods = 6, phil = pulse, debt_feedback = :path,
                    measurement_paths = :policies, report_detail = :extended,
                    payroll_tax = (r, t) -> r == "RegionA" && t >= 2 ? 0.0 : 0.2)
    dp = steered(build(d, po), yp)
    bp = ur_floor_binds(dp.mm, _frames(dp))
    @test within(dp) && all(steer_miss(dp) .<= 6.2e-12) && bp.period[bp.binds] == 2:6
    @test cached_measurement(build(d, po), yp).steer.q !=
          cached_measurement(build(d, ModelOptions(; reg..., payroll_tax = 0.2)), yp).steer.q
    # the foreign rate read again at 3 to 5, as unfloored, while the floor binds at 2 and 3
    pe = ModelOptions(; reg..., nfa_interest_incidence = :paid, tax_incidence = :source_region,
                      ur_floor = 0.045)
    ye = DynOptions(n_periods = 6, capital_accum = true, indexation = :current,
                    debt_feedback = :path, debt_interest = 0.02, nfa_interest = 0.02,
                    nfa_basis = :current_account, phil = (s, t) -> 1.1, epsilon = boom(-2.0),
                    report_detail = :extended)
    de = steered(build(d, pe), ye)
    be = ur_floor_binds(de.mm, _frames(de))
    @test within(de) && all(steer_miss(de) .<= 9.3e-12) && be.period[be.binds] == [2, 3]
    de0 = steered(build(d, ModelOptions(; reg..., nfa_interest_incidence = :paid,
                                        tax_incidence = :source_region)), ye)
    @test findall(!isnan, de.stat.nfa_departure) == findall(!isnan, de0.stat.nfa_departure) ==
          [3, 4, 5]
    # the data's floors run as the same scalar floor, bit for bit
    floors!(md) = foreach(k -> md["unemployment_floor_$k"] = "0.045", SKILLS)
    dd = load_data(fixture_with("example_small", floors!))
    yd = y(8, -0.6)
    rd, rs = (steered(build(dd, ModelOptions(; reg..., ur_floor = f)), yd) for f in (:data, 0.045))
    @test isequal(_frames(rd).regional, _frames(rs).regional) && within(rd) &&
          count(ur_floor_binds(rd.mm, _frames(rd)).binds) == 7
    # a floor within the displacement step of ur0 moves only the noise copy's reading
    mn, m0 = (cached_measurement(build(d, ModelOptions(; reg..., ur_floor = f)), yd)
              for f in (0.04997, :none))
    @test mn.steer.q == m0.steer.q
    @test steer_tolerance(build(d, ModelOptions(; reg...)), mn.steer) ≈
          steer_tolerance(build(d, ModelOptions(; reg...)), m0.steer) rtol = 2e-3
    @test within(steered(build(d, ModelOptions(; reg..., ur_floor = 0.04997)), yd))
    # Monte Carlo draws of ur0 above the floor all run, and only the draws at 0.05 rest on it
    us = [rand(MersenneTwister(hash((3, i)))) for i in 1:3]
    c = (minimum(us) + maximum(us)) / 2
    sp = MCSpec(labour = rng -> LabourClosure(ur0 = rand(rng) < c ? 0.05 : 0.06))
    mc = run_montecarlo(d, ModelOptions(; reg..., ur_floor = 0.045),
                        DynOptions(n_periods = 6, phil = pulse, epsilon = boom(-0.6),
                                   debt_feedback = :path), sp, 3; seed = 3)
    um = mc.regional[:unemployment]
    @test mc.n_ok == 3 && all(um .>= 0.045 - 1e-9) && any(abs.(um .- 0.045) .<= 1e-9)
    @test [any(abs.(um[i, :, :] .- 0.045) .<= 1e-9) for i in 1:3] == (us .< c)
end

@testset "polish_tol solves each solve again at a tighter tolerance, or keeps the first" begin
    d = test_warns(() -> load_data(datadir("example_big"); consumption_prices = :basic,
                                   profit_income = :accounts); allow = (ACCOUNT_NOTES...,
                                                                        AUTO_EMISSIONS...))
    o = ModelOptions(baseline_scale = true, fiscal = :balanced, fiscal_instrument = :ty,
                     corporate_account = :accounts)
    corp = (
        r"^corporate_account = :accounts: no corporate surplus for RoW; its household keeps the loaded profit share$",
        r"^corporate_account = :accounts: a corporate item is missing for RegionC; that margin is zero$")
    mm = test_warns(() -> build(d, o); allow = (corp..., AUTO_EMISSIONS...))
    fd, one2, one3 = _gf_data(mm), (x, t) -> 1.0, (x, k, t) -> 1.0
    # the grown run of check_growth on this cell, anchor required
    grown(pol) = _growth_frame(fd, _with(dynoff(; n_periods = 4, anchor = :require,
        polish_tol = pol); report_detail = :extended, sector_accounts = true, agg_units = :level,
        lref_skill = one3, phils = one3, scale = one2, scale_pop = one2, kref = one2,
        scale_external = t -> 1.0, lref = (r, t) -> 1.01^(t - 1), phil = (s, t) -> 1.01^(t - 1)),
        :regions, :linked, String[], GF_NAMES)
    run(pol, notes...) = test_warns(() -> run_dynamics(deepcopy(mm), grown(pol)), notes...;
                                    allow = (corp..., AUTO_EMISSIONS...))
    anc4(r) = abs(r.status.anchor_scale[end] - 1)
    nfa4(r) = maximum(abs, r.regional.nfa[r.regional.period .== 4])
    # PATH takes period 4 at a residual of 6.5e-7: the scale 5.05e-10 off, the stock 0.0146
    r0 = run(nothing)
    @test 5e-10 < anc4(r0) < 5.1e-10 && 0.0146 < nfa4(r0) < 0.0147
    # at 1e-7 every polish solves: 1.18e-14 and 5.1e-8, the solve counts unchanged
    r1 = run(1e-7)
    @test anc4(r1) <= 1e-13 && nfa4(r1) <= 1e-7 && r1.status.solves == r0.status.solves
    # under the residual floor a polish ends SLOW_PROGRESS, yet under the first residual
    kept(t, tol) = Regex("^period $t: a solve polished at polish_tol = \\Q$tol\\E ends " *
        "SLOW_PROGRESS at a residual of [\\d.e-]+, under its first solution's [\\d.e-]+, so " *
        "the polished point is kept; raise polish_tol\$")
    # under 4 eps of the grown largest value, 9.85e-8, the start warns
    under(tol, sc) = Regex("^polish_tol = \\Q$tol\\E is under the rounding floor of 9\\.85e-8 " *
        "that the largest value the run reaches, 1\\.11e8, leaves in the solve's residuals, so " *
        "its polishes there fail; raise polish_tol, or load the table with scale = \\Q$sc\\E\$")
    # the polished points: the scale 3.3e-15 and 6.0e-15 off, the stock 5.2e-3 and 4.7e-8
    for (t, tol, sc, nf) in ((2, 3e-8, 10.0, 0.006), (1, 1e-13, 1e6, 1e-7))
        r = run(tol, kept(t, tol), under(tol, sc))
        @test anc4(r) <= 1e-14 && nfa4(r) <= nf && r.status.solves == r0.status.solves
    end
    # absent and nothing are the same run, bit for bit
    ds = load_data(datadir("example_small"))
    ra, rn = (run_dynamics(build(ds, ModelOptions()), y) for y in
              (DynOptions(n_periods = 3), DynOptions(n_periods = 3, polish_tol = nothing)))
    @test all(isequal(ra[k], rn[k]) for k in (:agg, :regional, :sectoral, :status))
    # every polish failing keeps its point in a warm-started run through the ETS loop: 2.0e-12
    ye = DynOptions(n_periods = 4, warmstart = true, phil = (s, t) -> 1.01^(t - 1),
                    ets_cap = t -> 0.95 * sum(ds.co2))
    oe = ModelOptions(carbon = :ets)
    we = run_dynamics(build(ds, oe), ye)
    nil =
        r"^polish_tol = 1\.0e-30 is under the rounding floor of 8\.97e-8 that the largest value the run reaches, 1\.01e8, leaves in the solve's residuals, so its polishes there fail; raise polish_tol to 8\.97e-8 or above$"
    wp = test_warns(() -> run_dynamics(build(ds, oe), _with(ye; polish_tol = 1e-30)),
                    kept(1, 1e-30), nil; allow = AUTO_EMISSIONS)
    top(x) = maximum(abs, filter(isfinite, x); init = 0.0)
    @test all(top(wp[k][!, c] .- we[k][!, c]) <= 1e-11 * top(we[k][!, c])
              for k in (:agg, :regional, :sectoral) for c in names(we[k])
              if eltype(we[k][!, c]) <: Float64)
    @test wp.status.solves == we.status.solves == [1, 4, 5, 5]
    @test wp.status.polishes == [3, 12, 15, 14]
    # :kept polishes the solve each period keeps, the clearing's iterates left at PATH's default
    pe, pk = (run_dynamics(build(ds, oe), _with(ye; polish_tol = 1e-7, polish_scope = s))
              for s in (:every, :kept))
    @test pe.status.solves == pk.status.solves == [1, 4, 5, 5]
    @test pe.status.polishes == pe.status.solves && pk.status.polishes == [1, 1, 1, 1]
    # within 4.1e-12 of the column's largest, as the unpolished run is: 2.1e-12
    @test all(top(pk.regional[!, c] .- pe.regional[!, c]) <= 1e-11 * top(pe.regional[!, c])
              for c in names(pe.regional) if eltype(pe.regional[!, c]) <: Float64)
    for bad in (0.0, 1e-6)
        @test_throws Refusal("polish_tol = $bad; give a tolerance in (0, 1.0e-6), under \
            PATH's default convergence tolerance") run_dynamics(build(ds, ModelOptions()),
                                                               DynOptions(polish_tol = bad))
    end
    @test_throws Refusal("polish_scope = :kept chooses the solves a polish_tol polishes, and \
        polish_tol is nothing; give polish_tol, or leave polish_scope = :every") run_dynamics(
        build(ds, ModelOptions()), DynOptions(polish_scope = :kept))
    @test_throws Refusal("unknown polish_scope :some; give :every, which polishes each solve, \
        or :kept, which polishes the solve a period keeps") run_dynamics(
        build(ds, ModelOptions()), DynOptions(polish_scope = :some))
end
