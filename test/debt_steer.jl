@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "the real deficit closure steers real spending on the debt" begin
    d = load_data(datadir("example_small"))
    R = length(d.regions)
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    perm = (s, t) -> t >= 3 ? 1.02 : 1.0
    for pa in (:national, :regional)
        mo = ModelOptions(; trade = :mrio, public_agents = pa, deficit_closure = :real,
                          depreciation_fund = :none,
                          (pa === :national ? (; national_allocation = :quantity) : (;))...)
        g = pa === :regional ? public_budgets(d, mo).g : [national_budgets(d).g]
        ag = pa === :regional ? (1:R) : (1:1)
        go(ph, T; kw...) = run_cached(build(d, mo), DynOptions(; n_periods = T,
            capital_accum = true, phil = ph, report_detail = :extended, kw...))
        D(res, t) = res.regional.debt[(t - 1) * R .+ ag]
        r0 = go((s, t) -> 1.0, 100; debt_feedback = :path, debt_feedback_speed = DEBT_TARGET_SPEED_DEFAULT)
        @test nrow(r0.agg) == 100
        @test maximum(abs.(r0.sectoral.output .- 1)) <= 1e-8
        @test maximum(abs.(r0.regional.debt)) <= 1e-8 * sum(g)
        # each 0.001 above its reading at 0.1, 0.5 and 1
        ms = pa === :national ? (0.9902, 0.9914, 0.9915) : (0.9901, 0.9914, 0.9915)
        for (th, m) in zip((0.1, DEBT_TARGET_SPEED_DEFAULT, 1.0), ms)
            rp = go(pulse, 40; debt_feedback = :path, debt_feedback_speed = th)
            @test nrow(rp.agg) == 40
            @test dominant_root(rp) <= m + 0.001
            @test sum(abs, D(rp, 40)) < sum(abs, D(rp, 20))
        end
        rq = go(perm, 40; debt_feedback = :path, debt_feedback_speed = DEBT_TARGET_SPEED_DEFAULT)
        @test nrow(rq.agg) == 40
        @test sum(abs, D(rq, 40) .- D(rq, 30)) < sum(abs, D(rq, 30) .- D(rq, 20))
        # unsteered, public saving compounds into investment: 1.0042
        rn = test_warns(() -> go(pulse, 40; debt_feedback = :none),
                        r"^deficit_closure = :real with capital_accum has no debt feedback";
                        allow = AUTO_EMISSIONS)
        @test dominant_root(rn) > 1
        # every period meets its gap against the twin within tolerance, as the status records
        dy10 = DynOptions(n_periods = 10, capital_accum = true, phil = pulse, debt_feedback = :path,
                          debt_feedback_speed = DEBT_TARGET_SPEED_DEFAULT)
        dc = _start_run(build(d, mo), dy10; measured = cached_measurement(build(d, mo), dy10))
        foreach(t -> _period!(dc, t), 1:9)
        pg = copy(dc.pg_lag)
        _period!(dc, 10)
        G = gap_ratio(dc)
        # largest gap over the own stock, national and regional
        @test within(dc) && all(steer_miss(dc) .<= (pa === :national ? 1.1e-11 : 2.4e-10))
        @test dc.stat.steer_gap[2:end] == vec(maximum(G; dims = 1))
        # the solved steer leaves real spending at period 9's government price
        gsc = [value(pa === :regional ? dc.M[:GSC][d.regions[i]] : dc.M[:GSC]) for i in ag]
        @test all(isapprox.(gsc, 1 .- dc.steer ./ (pg .* g); atol = 1e-12))
    end
    mo = ModelOptions(trade = :mrio, deficit_closure = :real)
    @test debt_feedback_of(mo, DynOptions(debt_feedback = :auto,
                                          capital_accum = true)) === :path
    @test debt_feedback_of(mo, DynOptions(debt_feedback = :auto)) === :none
    @test debt_feedback_of(mo, DynOptions(debt_feedback = :auto, capital_accum = true,
                                          indexation = :current)) === :none
    @test debt_feedback_of(mo, DynOptions(debt_feedback = :auto, capital_accum = true,
                                          debt_accumulation = :deficit)) === :none
    @test debt_feedback_of(ModelOptions(trade = :mrio), DynOptions(
        debt_feedback = :auto, capital_accum = true)) === :none
    @test_throws r"debt_accumulation = :deviation" run_dynamics(build(d, mo), dynoff(
        n_periods = 2, capital_accum = true, debt_feedback = :path,
        debt_accumulation = :deficit))
    @test nrow(run_dynamics(build(d, ModelOptions(trade = :mrio)), dynoff(n_periods = 2,
        capital_accum = true, debt_feedback = :path)).agg) == 2
    @test_throws r"debt_feedback_speed" run_dynamics(build(d, mo), dynoff(n_periods = 2,
        capital_accum = true, debt_feedback = :path,
        debt_feedback_speed = DEBT_TARGET_SPEED_DEFAULT, debt0 = 3 * national_budgets(d).g))
    @test_throws r"unknown debt_feedback" run_dynamics(build(d, mo), dynoff(n_periods = 2,
        debt_feedback = :steer))
end

@testset "the debt feedback steers each closure's deficit on the stock" begin
    d = load_data(datadir("example_small"))
    R = length(d.regions)
    th = DEBT_FEEDBACK_SPEED_DEFAULT
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    perm = (s, t) -> t >= 3 ? 1.02 : 1.0
    reg = (; trade = :mrio, public_agents = :regional)
    di = (; debt_interest = 0.02)
    go(mo, ph; T = 40, kw...) = run_cached(build(d, mo), DynOptions(; n_periods = T,
        capital_accum = true, phil = ph, report_detail = :extended, kw...))
    D(res, t) = res.regional.debt[res.regional.period .== t]
    # 0.001 above each reading, the first 0.959874; unsteered, a coupon compounds at 1.013 to 1.021
    for (o, kw, m) in ((ModelOptions(; reg...), (;), 0.9598), (ModelOptions(; reg...), di, 0.9664),
                       (ModelOptions(; reg..., deficit_closure = :anticipated), di, 0.9690),
                       (ModelOptions(; reg..., deficit_closure = :real), (;), 0.9657),
                       (ModelOptions(trade = :mrio, national_allocation = :quantity), di, 0.9658),
                       (ModelOptions(trade = :mrio, national_allocation = :value), di, 0.9657),
                       (ModelOptions(; reg...), (; di..., indexation = :current), 0.9706))
        rp = go(o, pulse; debt_feedback = :path, kw...)
        @test nrow(rp.agg) == 40
        @test dominant_root(rp) <= m + 0.001
        haskey(kw, :debt_interest) && @test dominant_root(rp) < 1 <
            dominant_root(go(o, pulse; debt_feedback = :none, kw...))
    end
    flat(o; kw...) = run_cached(build(d, o), DynOptions(; n_periods = 40,
        capital_accum = false, phil = pulse, report_detail = :extended, kw...))
    function rate(res)
        w = [sum(res.regional.debt[res.regional.period .== t]) for t in 20:40]
        return w[2:end] ./ w[1:(end - 1)]
    end
    # the rules' share of the purchases the anchor scale multiplies
    function shr(o)
        b = o.public_agents === :regional ? public_budgets(d, o) : national_budgets(d)
        g = sum(b.g .- b.dg)
        n = sum((b.n[k] - b.dn[k] for k in eachindex(b.n) if b.n[k] > 0); init = 0.0)
        return g / (g + sum(b.i .- b.di) + n)
    end
    nat = (; trade = :mrio, national_allocation = :quantity)
    rul, ant = (; household = :rule), (; deficit_closure = :anticipated)
    # every closure within tolerance
    for (o, m) in ((ModelOptions(; reg...), 1.1e-10), (ModelOptions(; reg..., ant...), 3.7e-13),
                   (ModelOptions(; reg..., rul...), 2.3e-11),
                   (ModelOptions(; reg..., rul..., ant...), 7.6e-14))
        dy = DynOptions(; n_periods = 12, capital_accum = true, phil = pulse,
                        debt_feedback = :path, di...)
        dc = steered(build(d, o), dy)
        @test within(dc) && all(steer_miss(dc) .<= m)
    end
    # under own-period indexation
    dc = steered(build(d, ModelOptions(; reg...)), DynOptions(; n_periods = 12, phil = pulse,
        capital_accum = true, debt_feedback = :path, indexation = :current, di...))
    @test within(dc) && all(steer_miss(dc) .<= 2.6e-9)
    # the prior form returns α to the rules: within 4.6e-4 of 1 - θ(1 - α)
    for o in (ModelOptions(; reg...), ModelOptions(; reg..., ant...), ModelOptions(; nat...))
        @test all(abs.(rate(flat(o; debt_feedback = :path, debt_steer_offset = :none)) .-
                       (1 - th * (1 - shr(o)))) .< 1e-3)
    end
    # the prior form's value (solver precision)
    @test isapprox(run_dynamics(build(d, ModelOptions(; reg...)), DynOptions(; n_periods = 8,
        phil = pulse, capital_accum = true, debt_feedback = :path, debt_steer_offset = :none,
        di...)).regional.debt[end], -41451.163711649366; rtol = 1e-6)
    de = load_data(datadir("small_open"))
    Rd = length(de.regions)
    on, oreg = ModelOptions(), ModelOptions(public_agents = :regional)
    # with a live external account the steered debt decays at the rate `wr`
    for (o, kw, wr, m) in ((on, (;), 0.95, 4.0e-11), (oreg, (;), 0.95, 7.3e-11),
                           (oreg, (; capital_accum = true), 0.94817, 9.3e-11))
        dc = steered(build(de, o), DynOptions(; n_periods = 40, phil = pulse,
                                              report_detail = :extended, debt_feedback = :path,
                                              kw...))
        @test within(dc) && all(steer_miss(dc) .<= m)
        w = vec(sum(reshape(dc.reg.debt, Rd, :)[1:length(dc.debt), :]; dims = 1))
        @test abs((w[40] / w[20])^(1 / 20) - wr) <= 1e-4
    end
    # unshocked, no step is taken and the run is the steer without its return, bit for bit
    y0 = DynOptions(n_periods = 12, report_detail = :extended, debt_feedback = :path)
    r0s = run_cached(build(de, on), y0)
    r0n = run_dynamics(build(de, on), _with(y0; debt_steer_offset = :none))
    @test isequal(r0s.regional, r0n.regional) && isequal(r0s.agg, r0n.agg)
    @test all(==(0), r0s.status.steer_steps) && "steer_steps" ∉ names(r0n.status)
    # a measurement over 40 periods serves 24 where the lags it keeps settle within 24
    dy24 = DynOptions(n_periods = 24, phil = pulse, report_detail = :extended,
                      debt_feedback = :path)
    @test measured_horizons(cached_measurement(build(de, on), _with(dy24; n_periods = 40)), 40)(24)
    @test isequal(run_cached(build(de, on), dy24).regional, run_dynamics(build(de, on), dy24).regional)
    # the steps correct a first slope of the wrong sign to within tolerance
    ys = DynOptions(n_periods = 5, phil = (s, t) -> t >= 2 ? 1.02 : 1.0, debt_feedback = :path)
    ms = cached_measurement(build(de, on), ys)
    wrong = (; ms.nfa, steer = (; q = -ms.steer.q, ms.steer.err))
    @test all(run_dynamics(build(de, on), ys; measured = wrong).status.steer_gap[2:end] .<= 1)
    # steps a thousand times too long raise the gap at every one, refused and named
    mr = cached_measurement(build(de, oreg), ys)
    far = (; mr.nfa, steer = (; q = 1e3 .* mr.steer.q, mr.steer.err))
    @test_throws r"period 3: every step .* do not contract" run_dynamics(build(de, oreg), ys;
                                                                        measured = far)
    # a tolerance below the solves' precision: a step leaves the gap unchanged above it, warned
    narrow = (; ms.nfa, steer = (; ms.steer.q, err = ms.steer.err .* 1e-9))
    rw = test_warns(() -> run_dynamics(build(de, on), ys; measured = narrow),
                    r"^period \d+: the debt steer's gap is \S+ of its tolerance after \d+ steps, the last leaving it unchanged, so the solves cannot resolve it";
                    allow = AUTO_EMISSIONS)
    up = rw.status.steer_gap .> 1
    @test any(up) && all(!isnan, rw.status.steer_noise[up])
    for dc in (:realised, :anticipated)
        o = ModelOptions(; reg..., deficit_closure = dc)
        rq = go(o, perm; debt_feedback = :path, di...)
        @test sum(abs, D(rq, 40) .- D(rq, 30)) < sum(abs, D(rq, 30) .- D(rq, 20))
        r0 = go(o, (s, t) -> 1.0; T = 100, debt_feedback = :path, di...)
        @test maximum(abs.(r0.sectoral.output .- 1)) <= 1e-8
        @test maximum(abs.(r0.regional.debt)) <= 1e-8 * sum(public_budgets(d, o).g)
    end
    # the solved steer is the outlay's departure from the rule, outside the anchor scale
    mo = ModelOptions(; reg...)
    dy = DynOptions(; n_periods = 10, capital_accum = true, phil = pulse, debt_feedback = :path,
                    di...)
    mb = build(d, mo)
    dc = steered(mb, dy)
    st = [value(mb.m[:GSTEER][r]) for r in d.regions]
    @test st == dc.steer
    @test maximum(abs.(st)) > 1e-6 * sum(public_budgets(d, mo).g)
    # the measurement runs on copies, so a measured model runs as a fresh one, bit for bit
    m1 = build(d, mo)
    _measurements(m1, dy)
    r1 = run_dynamics(m1, dy; measured = cached_measurement(build(d, mo), dy)).regional
    @test isequal(r1, run_dynamics(build(d, mo), dy).regional)
    out, rule = gov_outlay(mb)
    @test out ≈ rule .- st rtol = 1e-9
    @test !haskey(MPSGE.object_dict(build(d, ModelOptions(; reg...,
        deficit_closure = :anticipated)).m), :GSTEER)
    # :auto steers where the coupon compounds a deviation stock under a deficit rule
    ma = ModelOptions(trade = :mrio)
    @test debt_feedback_of(ma, DynOptions(; debt_feedback = :auto, di...)) === :path
    @test debt_feedback_of(ma, DynOptions(debt_feedback = :auto)) === :none
    @test debt_feedback_of(ModelOptions(trade = :mrio, fiscal = :balanced),
                           DynOptions(; debt_feedback = :auto, di...)) === :none
    @test debt_feedback_of(ma, DynOptions(; debt_feedback = :auto, di...,
                                          debt_accumulation = :deficit)) === :none
    @test debt_feedback_of(ma, DynOptions(; debt_feedback = :auto, di...,
        indexation = :current, current_residual = :government)) === :none
    @test debt_feedback_of(ma, DynOptions(; debt_feedback = :none, di...)) === :none
    # a coupon at the fiscal reaction leaves :auto nothing to steer
    @test debt_feedback_of(ma, DynOptions(debt_feedback = :auto, debt_interest = th)) === :none
    mm = build(d, ma)
    @test_logs (:warn, r"^the debt coupon reaches debt_feedback_speed, the fiscal reaction, so debt_feedback = :auto steers nothing and the debt is unbounded$") run_dynamics(mm,
        dynoff(n_periods = 2, debt_feedback = :auto, debt_interest = th))
    @test_throws r"fiscal = :balanced holds the deficit" run_dynamics(build(d,
        ModelOptions(trade = :mrio, fiscal = :balanced)), dynoff(n_periods = 2,
        debt_feedback = :path))
    @test_throws r"debt_accumulation = :deviation" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback = :path, debt_accumulation = :deficit))
    @test_throws r"which debt_feedback = :path steers" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback = :path, indexation = :current, current_residual = :government))
    @test_throws r"must exceed debt_interest" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback = :path, debt_interest = th))
    @test_throws r"debt_feedback_speed sets the steer" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback_speed = 0.1))
    @test_throws r"per government agent" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback = :path, debt_feedback_speed = fill(th, R)))
    @test_throws r"unknown debt_feedback" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback = :steer))
    @test_throws r"unknown debt_steer_offset" run_dynamics(mm, dynoff(n_periods = 2,
        debt_feedback = :path, debt_steer_offset = :steer))
    # the prior forms are refused where no steer acts, before a run and before a draw
    @test_throws r"no debt steer acts" run_dynamics(mm, dynoff(n_periods = 2,
        debt_steer_offset = :none))
    @test_throws r"no debt steer acts" _check_options(ma, DynOptions(debt_steer_offset = :none), d)
    @test_throws r"no debt steer acts" _check_options(ma, DynOptions(; n_periods = 1, di...,
                                                                     debt_steer_offset = :none), d)
    @test_throws r"fiscal = :balanced holds the deficit" _check_options(ModelOptions(
        trade = :mrio, fiscal = :balanced), DynOptions(debt_feedback = :path), d)
end
