@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(MB_DP) || include(joinpath(@__DIR__, "measurement_baseline_setup.jl"))

# the steer's return and the foreign roots, measured on plain runs about a baseline
@testset "a probe displaces the stock, which compounds, and spends only its departure" begin
    # under :constant_ratio an opening stock rode the index unearning: 0.0163 rooted it at 0.996
    mm = build(MB_DP, ModelOptions(public_agents = :regional, baseline_scale = true))
    dy = DynOptions(; MB_NF..., n_periods = 12, stock_path = :constant_ratio)
    m = _measurements(deepcopy(mm), dy)
    er = m.fit.rerr
    # 6.2e-7 against its error of 6.9e-7
    @test abs(mb_nfa_root(mm, dy, m.nfa, m.fit.order) - m.fit.target) <= er
    one2 = (x, t) -> 1.0
    mf = _measurements(deepcopy(mm), as_baseline(_with(dy; lref = one2)))
    @test abs(mf.nfa[1] - m.nfa[1]) <= er / abs(m.fit.slope)
    # the scenario's policy moves the copies' stocks: their spending once refused any rate
    po = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid, payroll_tax = 0.0)
    mp = build(MB_DP, po)
    dp = DynOptions(; MB_NF..., n_periods = 12, payroll_tax = (r, t) -> t >= 2 ? 0.05 : 0.0,
                    measurement_paths = :policies, nfa_rate_update = :benchmark)
    m = _measurements(deepcopy(mp), dp)
    # the lags never settle under the policy: the lags' own rate left roots 7e-6 off, by 2e-6
    @test m.fit.order == 11 && mb_within(mb_step_roots(mp, dp, m.nfa, m.fit), m.fit)
    ml = _measured_speeds(deepcopy(mp), dp)
    @test !mb_within(mb_step_roots(mp, dp, ml, m.fit), m.fit)
end

@testset "uniform growth: the steer's return as on the benchmark, the foreign rate not" begin
    for pa in (:national, :regional), ca in (false, true)
        mm = build(MB_DE, ModelOptions(public_agents = pa, baseline_scale = true))
        d0 = DynOptions(n_periods = 12, debt_feedback = :path, capital_accum = ca)
        m0 = _measurements(deepcopy(mm), d0)
        mg = _measurements(deepcopy(mm), as_baseline(mb_uniform(mm, d0)))
        # 3e-7 of the return, against its error of 1e-5
        @test opnorm(mg.steer.q - m0.steer.q) / opnorm(m0.steer.q) <=
              min(m0.steer.err[1], mg.steer.err[1])
    end
    # under national public agents the foreign rate holds within its error: 8e-7 against 1.7e-6
    for ca in (false, true)
        mm = build(MB_DP, ModelOptions(baseline_scale = true))
        d0 = DynOptions(; MB_NF..., n_periods = 12, capital_accum = ca)
        m0 = _measurements(deepcopy(mm), d0)
        mg = _measurements(deepcopy(mm), as_baseline(mb_uniform(mm, d0)))
        @test abs(mg.nfa[1] - m0.nfa[1]) <= min(m0.fit.rerr / abs(m0.fit.slope),
                                                mg.fit.rerr / abs(mg.fit.slope))
    end
    # regional and paid it moves 200 times its error; the plain runs side with the baseline's
    for ca in (false, true)
        mm = build(MB_DP, MB_PAID)
        d0 = DynOptions(; MB_NF..., n_periods = 12, capital_accum = ca)
        bl = as_baseline(mb_uniform(mm, d0))
        m0, mg = _measurements(deepcopy(mm), d0), _measurements(deepcopy(mm), bl)
        @test abs(mg.nfa[1] - m0.nfa[1]) > 100 * mg.fit.rerr / abs(mg.fit.slope)
        # capital and debt held as measured: 3.5e-7 of its error 4.0e-7 accumulating, else 5.8e-7
        K, tgt, er = mg.fit.order, mg.fit.target, mg.fit.rerr
        @test abs(mb_nfa_root(mm, bl, mg.nfa, K; hold = true) - tgt) <= er
        @test abs(mb_nfa_root(mm, bl, m0.nfa, K; hold = true) - tgt) > 100 * er
        @test abs(mb_nfa_root(mm, d0, m0.nfa, K; hold = true) - tgt) <= m0.fit.rerr
        # capital let respond couples its own root in, 8.1e-5 off: the coupled roots' file
        ca && @test abs(mb_nfa_root(mm, bl, mg.nfa, K) - tgt) > 100 * er
    end
end

@testset "a measured response on a fitted baseline is the plain runs' difference" begin
    # the steer's return moves 15 and 120 times its error, and the plain runs read the baseline's
    for pa in (:national, :regional)
        mm = build(MB_DE, ModelOptions(public_agents = pa, baseline_scale = true))
        d0 = DynOptions(n_periods = 8, debt_feedback = :path)
        bl = as_baseline(mb_structural(mm, d0))
        m0, mg = _measurements(deepcopy(mm), d0), _measurements(deepcopy(mm), bl)
        g = _agent_purchases(mm)
        R0 = mb_steer_return(mm, bl, sqrt(PATH_DEFAULT_TOLERANCE) .* g)
        @test opnorm(R0 + inv(mg.steer.q)) / opnorm(R0) <= mg.steer.err[1]
        @test opnorm(R0 + inv(m0.steer.q)) / opnorm(R0) > 10 * mg.steer.err[1]
        x = 1e-3 .* g
        st(m) = run_dynamics(deepcopy(mm), _with(bl; debt0 = pa === :regional ? x : x[1]);
                             measured = m).status
        sb, ss = st(mg), st((; mg.nfa, mg.fit, steer = m0.steer))
        # the first guess leaves 0.06 of the tolerance, against 0.7 and 8.6 on the stationary
        @test sb.steer_first_gap[2] < ss.steer_first_gap[2] / 5
        @test sb.steer_steps[2] < ss.steer_steps[2] && sum(sb.steer_steps) <= sum(ss.steer_steps)
    end
    # a response changing along the path: realised roots average the target, spread the error
    mm = build(MB_DP, MB_PAID)
    d0 = DynOptions(; MB_NF..., n_periods = 16)
    m0 = _measurements(deepcopy(mm), d0)
    local bl, mg
    for k in (1.0, 0.5)
        bl = as_baseline(mb_structural(mm, d0; k))
        mg = _measurements(deepcopy(mm), bl)
        @test mg.fit.order == 15 && mb_within(mb_step_roots(mm, bl, mg.nfa, mg.fit), mg.fit)
    end
    r0 = mb_step_roots(mm, bl, m0.nfa, mg.fit)
    @test abs(sum(r0) / length(r0) - mg.fit.target) > mg.fit.rerr
    # read again on the horizon left: realised roots there averaged 3.9e-5 off, 3e-8 once stepped
    sc = _with(bl; nfa0 = 0.01 * MB_DP.bhi_r[1] .* [1.0, 0.0, -1.0], nfa_rate_update = :state)
    st = run_dynamics(deepcopy(mm), sc; measured = mg).status
    t = findfirst(!isnan, st.nfa_departure)
    @test t == 2 && st.nfa_steps[t] >= 1
    rates = [st.nfa_rate[s] .* mg.fit.w ./ maximum(mg.fit.w) for s in 1:(t + 1)]
    ra = mb_step_roots(mm, sc, rates[t + 1], mg.fit; t, rates)
    @test abs(sum(ra) / length(ra) - mg.fit.target) < 1e-6 &&
          maximum(abs, ra .- mg.fit.target) <= mg.fit.rerr
    # with one period left after the reading no root is read on the path, which the run notes
    s3 = test_warns((:info, Regex("^period 2: the foreign rate is not read again on its path, \
                                    where fewer than two periods are left to read a root on; it \
                                    keeps its rate\$")); min_level = Test.Logging.Info) do
        run_dynamics(deepcopy(mm), _with(sc; n_periods = 3); measured = mg).status
    end
    @test all(isnan, s3.nfa_departure)
end

@testset "a run replays what its readings decided, so nearby runs are smooth" begin
    mm = build(MB_DP, ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid))
    dy = DynOptions(; MB_NF..., n_periods = 10, nfa_rate_update = :state,
                    nfa0 = 0.01 * MB_DP.bhi_r[1] .* [1.0, 0.0, -1.0])
    m = _measurements(deepcopy(mm), dy)
    r0 = run_dynamics(deepcopy(mm), dy; measured = m)
    mr = merge(m, (; record = run_record(r0, m)))
    @test size(mr.record.nfa) == (3, 10) && mr.record.steer === nothing
    # at the recording run's own drivers the replay reproduces its frames bit for bit
    r1 = run_dynamics(deepcopy(mm), dy; measured = mr)
    @test all(isequal(getfield(r0, f), getfield(r1, f)) for f in (:agg, :regional, :sectoral))
    # a scan 1e-4 apart: GDP, an output and the stocks in the last period, jumps beyond a quadratic
    function jumps(mx)
        Y = reduce(hcat, map(0:7) do i
            rg = run_dynamics(deepcopy(mm), _with(dy; phil = (s, t) -> 1 + 1e-4 * i);
                              measured = mx)
            g = rg.regional
            [g.gdp[g.period .== 10]; rg.sectoral.output[rg.sectoral.period .== 10][1];
             g.nfa[g.period .== 10]]
        end)
        jump(y) = (d = diff(diff(y)); X = [ones(length(d)) 1:length(d)];
                   maximum(abs, d .- X * (X \ d)) / maximum(abs, y))
        return maximum(jump(Y[r, :]) for r in 1:4), maximum(jump(Y[r, :]) for r in 5:7)
    end
    # unreplayed a reading moves: GDP jumps 3.8e-12, stocks 5.6e-8; replayed 6.1e-14 and 4.2e-11
    (yr, nr), (yp, np) = jumps(mr), jumps(m)
    @test yr < 1e-13 && nr < 1e-10
    @test yp > 1e-12 && np > 1e-8
    # a record that does not fit the run, or a run with nothing to record, is refused
    @test mb_refuses(() -> run_dynamics(deepcopy(mm), _with(dy; n_periods = 8); measured = mr),
                     "record it with run_record from a run of this model and horizon")
    plain = run_dynamics(deepcopy(mm), _with(dy; nfa_rate_update = :benchmark); measured = m)
    @test mb_refuses(() -> run_record(plain, m), "record a run under nfa_rate_update = :regime")
    @test mb_msg(() -> run_record(r0, nothing)) == "run_record carries the readings' scale on the \
        measured rate's weights, and the measurement given has no fit; give the run's own from \
        measurements(mm, dyn)"
    # the public measurement is the run's own, and nothing where the run measures nothing
    mp = measurements(deepcopy(mm), dy)
    @test isequal(mp.nfa, m.nfa) && isequal(mp.fit.w, m.fit.w)
    @test measurements(deepcopy(mm), DynOptions(n_periods = 2)) === nothing
end

@testset "a steered run's record replays its steps; another run's record does not" begin
    ms = build(MB_DE, ModelOptions(public_agents = :regional, baseline_scale = true))
    g = _agent_purchases(ms)
    ds = DynOptions(n_periods = 8, debt_feedback = :path, debt0 = 1e-3 .* g)
    m = _measurements(deepcopy(ms), ds)
    s0 = run_dynamics(deepcopy(ms), ds; measured = m)
    rec = run_record(s0, m)
    # each period's column is the shift its steps took, none in period one
    sh = s0.status.steer_shift
    @test rec.nfa === nothing && size(rec.steer) == (2, 8) && iszero(rec.steer[:, 1]) &&
          all(rec.steer[:, t] == sh[t] for t in 2:8) && all(>(0), s0.status.steer_steps[2:end])
    rel(a, b) = maximum(abs, a .- b) / maximum(abs, a)
    gap(x, y) = maximum(rel(x[k][!, c], y[k][!, c]) for k in (:agg, :regional)
                        for c in names(x[k]) if eltype(x[k][!, c]) <: Real)
    # one solve at the recorded steer, not the steps' warm starts: the frames agree to 5.9e-10
    s1 = run_dynamics(deepcopy(ms), ds; measured = merge(m, (; record = rec)))
    @test gap(s0, s1) < 1e-9 && all(iszero, s1.status.steer_steps)
    # the record of a run from twice the opening debt moves the debt by 1.0e-6
    s2 = run_dynamics(deepcopy(ms), _with(ds; debt0 = 2e-3 .* g); measured = m)
    sx = run_dynamics(deepcopy(ms), ds; measured = merge(m, (; record = run_record(s2, m))))
    @test rel(s0.regional.debt, sx.regional.debt) > 1e-7
end

@testset "the foreign roots' guards: a singular response, a region too weak to steer" begin
    # responses with no independent direction leave no one-step map to read a root from
    D = [1.0 0.0; 0.0 1.0; 0.5 0.0; 0.0 0.5]
    @test _step_roots(D, [1.0, 1.0], 2) ≈ [0.5]
    @test mb_msg(() -> _step_roots(zeros(4, 2), [1.0, 1.0], 2)) == "the foreign stocks' \
        responses to the probes are singular at step 1 of the reading, so no one-step map, and \
        no root, is read; give the rates, or set nfa_feedback = :none"
    # under own-response weights a region below the measurement's error is named, unsteered
    mm = build(MB_DP, MB_PAID)
    dy = DynOptions(; MB_NF..., n_periods = 4, nfa_rate_weights = :own_response)
    c(mu) = Diagonal([1.02 - 0.3 * mu[1], 0.9, 1.02 - 0.3 * mu[3]])
    maps(j) = (; J = Diagonal([-0.5, j, -0.5]), err = 1e-3, companion = c,
               companion2 = mu -> c(mu) .+ 1e-10, companionn = mu -> c(mu) .- 1e-10)
    rb = MB_DP.regions[2]
    w = test_warns(Regex("^nfa_rate_weights = :own_response leaves $rb unsteered: spending there \
                          lowers its own foreign stock by no more than the measurement's error; \
                          set nfa_rate_weights = :uniform to steer it\$")) do
        _measured_speeds(mm, dy, maps(-1e-4))
    end
    @test w[2] == 0 && w[1] == w[3] > 0
    @test test_warns(() -> _measured_speeds(mm, dy, maps(-0.5))) ≈ fill(w[1], 3)
end
