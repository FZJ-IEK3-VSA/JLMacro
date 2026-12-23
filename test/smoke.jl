@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "combination smoke, per-region accounts" begin
    # per-region public accounts, the class of bug an aggregate guard leaves green
    function accounts(res, d)
        rf = res.regional
        for (ri, r) in enumerate(d.regions)
            t1 = rf[(rf.region .== r) .& (rf.period .== 1), :]
            @test isapprox(t1.government[1], sum(d.gov_r[:, ri]) + d.m_g0[ri];
                           rtol = 1e-4, atol = 1e-9)
            @test isapprox(t1.investment[1], sum(d.inv_r[:, ri]) + d.m_i0[ri];
                           rtol = 1e-4, atol = 1e-9)
            @test isapprox(t1.inventories[1], sum(d.invnt_r[:, ri]) + d.m_n0[ri];
                           rtol = 1e-4, atol = 1e-9)
        end
    end
    # an unshocked run must replicate the benchmark in every region and column
    function stable(res, d; rtol = 1e-5)
        rf = res.regional
        @test maximum(rf.period) > 1   # a truncated run must not pass vacuously
        for r in d.regions
            rows = rf[rf.region .== r, :]
            for c in (:gdp, :consumption, :government, :investment, :inventories,
                      :wage, :income)
                @test isapprox(rows[end, c], rows[1, c]; rtol = rtol, atol = 1e-9)
            end
        end
    end

    dp = load_data(datadir("example_small"))
    r1 = run_dynamics(build(dp, ModelOptions(trade = :mrio,
            public_agents = :regional, participation = :elastic)),
        dynoff(n_periods = 3, migration = :flow,
            mig_wage_elast = 0.05, mig_ur_elast = 0.05))
    accounts(r1, dp)
    stable(r1, dp)

    dl = les_data(datadir("example_small"))
    r2 = run_dynamics(build(dl, ModelOptions(trade = :mrio, les = true,
            public_agents = :regional, armington = :region,
            armington_nesting = :two_level, export_transform = :cet)),
        dynoff(n_periods = 2))
    accounts(r2, dl)
    stable(r2, dl)

    r3 = run_dynamics(build(dl, ModelOptions(trade = :mrio, les = true,
            capital_market = :national)), dynoff(n_periods = 2))
    stable(r3, dl)

    r7 = run_dynamics(build(dp, ModelOptions(trade = :mrio,
            public_agents = :regional, capital_market = :sectoral)),
        dynoff(n_periods = 2, capital_accum = true,
               investment_allocation = :returns))
    accounts(r7, dp)
    stable(r7, dp)

    # a benchmark payroll wedge survives regional agents and current-price budgets
    r8 = run_dynamics(build(dp, ModelOptions(trade = :mrio,
            public_agents = :regional, payroll_tax = 0.2)),
        dynoff(n_periods = 2, indexation = :current))
    accounts(r8, dp)
    stable(r8, dp)

    # carbon receipts reach regional budgets dynamically; without an origin nest every region abates
    de = load_data(datadir("example_big"))
    p = 0.25 / maximum(de.co2 ./ de.x0)
    m4 = build(de, ModelOptions(trade = :mrio, carbon = :tax, public_agents = :regional,
                                armington = :none))
    r4 = run_dynamics(m4, dynoff(n_periods = 3, carbon_price = (s, t) -> t >= 2 ? p : 0.0))
    accounts(r4, de)
    rf = r4.regional
    for r in de.regions
        rows = rf[rf.region .== r, :]
        @test rows.co2[2] < rows.co2[1]
    end
    # the realised deficit holds each outlay at its rule whatever the take
    @test all(isapprox.(gov_outlay(m4)...; rtol = 1e-8))

    # the origin nest, own-period budgets and regional agents together, as main.jl runs them
    mc = build(de, ModelOptions(trade = :mrio, public_agents = :regional,
        labour = real_wage_curve()))
    @test mc.opts.armington === :cell
    dc = DynOptions(n_periods = 3, indexation = :current, migration = :flow,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05,
        epsilon = (r, t) -> (r == de.regions[1] && t == 2) ? 0.05 : 0.0)
    rM = run_dynamics(mc, dc)
    @test maximum(rM.agg.period) == 3
    @test all(rM.status.status .== "LOCALLY_SOLVED")
    @test all(rM.status.budget_resid[2:end] .< dc.current_rtol)

    # equal-yield recycling moves the ty scales while every government delivers exactly
    r6 = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :tax,
            public_agents = :regional, fiscal = :balanced,
            fiscal_tax_form = :additive, tax_incidence = :source_region)),
        dynoff(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? p : 0.0))
    accounts(r6, de)
    rf6 = r6.regional
    for r in de.regions
        rows = rf6[rf6.region .== r, :]
        @test isapprox(rows.government[2], rows.government[1]; rtol = 1e-6)
        @test abs(rows.fiscal_scale[2] - rows.fiscal_scale[1]) > 1e-4
    end

    # the observed payroll rates ride every skill leg under per-skill slack
    r9 = run_dynamics(build(de, ModelOptions(trade = :mrio, skills = true,
            labour_slack = :by_skill, public_agents = :regional,
            payroll_tax = :data)),
        dynoff(n_periods = 2))
    accounts(r9, de)
    stable(r9, de)

    # the repricing after the secant moves emissions, so the cap is cleared again after it
    ne = length(de.sectors)
    r5 = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :ets)),
        dynoff(n_periods = 3, indexation = :current,
            ets_cap = t -> t >= 2 ? 0.995 * sum(de.co2) : sum(de.co2)))
    em = [sum(r5.sectoral.co2[(t - 1) * ne .+ (1:ne)]) for t in 2:3]
    @test all(abs.(em ./ (0.995 * sum(de.co2)) .- 1) .<= ETS_RTOL)
    @test r5.status.ets_resid[2:3] ≈ abs.(em ./ (0.995 * sum(de.co2)) .- 1) rtol = 1e-6
    # measured 1.0e-9
    @test all(isapprox.(r5.agg.government, 1.0; atol = 1e-7))

    # the GWP basket rides the ETS secant: the cap is in basket units and clears
    gopt = ModelOptions(trade = :mrio, carbon = :ets, carbon_basket = :ghg)
    cbB = carbon_base(de, gopt)
    capB = sum(cbB)
    rB = run_dynamics(build(de, gopt),
        dynoff(n_periods = 2, ets_cap = t -> t >= 2 ? 0.995 * capB : capB))
    emB = sum(cbB[j] * rB.sectoral.output[ne + j] for j in 1:ne)
    @test emB <= 0.995 * capB * (1 + 2e-4)

    # fixed household emissions inside the cap tighten the industry residual
    capH0 = sum(de.co2) + sum(de.co2_hh)
    rH = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :ets,
            carbon_hh = true, household_emissions = :consumption)),
        dynoff(n_periods = 2, ets_cap = t -> t >= 2 ? 0.995 * capH0 : capH0))
    indH = sum(rH.sectoral.co2[ne .+ (1:ne)])
    @test indH + sum(de.co2_hh) <= 0.995 * capH0 * (1 + 2e-4)
    @test indH < 0.999 * sum(de.co2)     # the whole cut lands on industry
    # on the fuel base the permit price reaches the households' fuel legs as well
    rF = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :ets, carbon_hh = true)),
        dynoff(n_periods = 2, ets_cap = t -> t >= 2 ? 0.995 * capH0 : capH0))
    indF = sum(rF.sectoral.co2[ne .+ (1:ne)])
    hhF = sum(rF.regional.co2[rF.regional.period .== 2]) - indF
    @test indF + hhF <= 0.995 * capH0 * (1 + 2e-4)
    @test hhF < sum(de.co2_hh)
    @test indF > indH          # households share the cut: 0.99571 of industry against 0.99437

    # the border duty's receipts recycle into the rule under :current
    pq = 0.05 / maximum(de.co2 ./ de.x0)
    rC = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :tax,
            armington = :region, production = :ces, public_agents = :regional,
            cbam_regions = ["RegionB", "RegionA", "RegionC"])),
        dynoff(n_periods = 2,
            carbon_price = (s, t) -> (t >= 2 && !startswith(s, "RoW:")) ? pq : 0.0,
            cbam_price = t -> t >= 2 ? pq : 0.0,
            tariff_revenue = :recycle, indexation = :current))
    @test maximum(rC.agg.period) == 2
    # measured 1.3e-9
    @test all(isapprox.(rC.agg.government, 1.0; atol = 1e-7))

    # carbon + balanced + payroll delivers through the :current fixed point
    rP = run_dynamics(build(de, ModelOptions(trade = :mrio,
            public_agents = :regional, tax_incidence = :source_region,
            fiscal = :balanced, fiscal_instrument = :payroll, payroll_tax = 0.2,
            carbon = :tax)),
        DynOptions(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? pq : 0.0,
                   indexation = :current, current_rtol = 1e-6))
    for r in de.regions
        rows = rP.regional[rP.regional.region .== r, :]
        @test isapprox(rows.government[2], rows.government[1]; rtol = 1e-4)
        @test rows.fiscal_rate[2] < 0.2
    end
end

@testset "the expression evaluator matches JuMP's bit for bit" begin
    nodes!(acc, N) = N isa MPSGE.Node ?
        (push!(acc, N); foreach(c -> nodes!(acc, c), N.children); acc) : acc
    nets!(acc, N) = N isa MPSGE.Netput ? push!(acc, N) :
        N isa MPSGE.Node ? (foreach(c -> nets!(acc, c), N.children); acc) : acc
    for (fx, o) in (("example_small", ModelOptions()), ("example_big", ModelOptions(trade = :mrio)))
        mm = build(load_data(datadir(fx)), o)
        run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 0.98 : 1.0))
        N, P = MPSGE.Node[], MPSGE.Netput[]
        for S in MPSGE.production_sectors(mm.m), tree in (MPSGE.production(S).input,
                                                           MPSGE.production(S).output)
            nodes!(N, tree); nets!(P, tree)
        end
        cost = filter(e -> e isa JuMP.GenericNonlinearExpr,
                      [MPSGE.unit_cost_function(n; depth = 1) for n in N])
        @test !isempty(cost)
        @test all(value(_resval, e) === _nl_eval(_resval, e) for e in cost)
        dem = [compensated_demand(n; depth = 0) for n in P]
        @test all(value(e) === _value(e) for e in dem)
        cfv = [[n.cost_function_virtual for n in N];
               [n.quantity_virtual for n in N
                if hasproperty(n, :quantity_virtual) && n.quantity_virtual !== nothing]]
        _cost_starts!(mm.m)
        a = start_value.(cfv)
        foreach(v -> set_start_value(v, 0.0), cfv)
        MPSGE.update_internal_start_values!(mm.m)
        @test a == start_value.(cfv)
        # the totals shared across a model's nests leave every tree as MPSGE builds it
        tree(a, b) = a isa JuMP.GenericNonlinearExpr ?
            b isa JuMP.GenericNonlinearExpr && a.head === b.head &&
            length(a.args) == length(b.args) && all(tree(x, y) for (x, y) in zip(a.args, b.args)) :
            a isa JuMP.AffExpr ? b isa JuMP.AffExpr && _same_aff(a, b) :
            typeof(a) === typeof(b) && isequal(a, b)
        p = jump_model(mm.m).ext[:_nest_programs]
        @test any(n -> !(MPSGE.elasticity(n) isa Real), p.nests)
        @test all(tree(p.q[i], MPSGE.base_quantity(n)) &&
                  tree(p.e[i], MPSGE.unit_cost_function(n; depth = 1))
                  for (i, n) in enumerate(p.nests))
    end
end

@testset "a log message that fails to build fails where it is raised" begin
    l = FileLogger(Test.Logging.current_logger(), Tuple{Test.Logging.LogLevel,Regex}[], Int[],
                   Dict{Tuple{String,Int,Test.Logging.LogLevel,String},Int}(), ReentrantLock())
    @test_throws ErrorException Test.Logging.with_logger(l) do
        @warn "a notice $(error("unbuilt"))"
    end
    @test isempty(l.unlisted)
end

@testset "the load notices pass whole, not on their opening words" begin
    passes(s) = any(p -> occursin(last(_log_pattern(p)), s), ACCOUNT_NOTES)
    took = "the consumer-tax take of RoW is scaled up from a partial base by 1.25"
    @test passes(took)
    @test !passes(took * "; the rest is dropped")
    @test !passes("production income is below the consumption floor in RegionA, so its \
                   budget is cut")
end

@testset "the kept PATH evaluator solves as the wrapper's own solve does" begin
    d = load_data(datadir("example_small"))
    dy = dynoff(n_periods = 4, phil = (s, t) -> t >= 2 ? 1.02 : 1.0)
    frames(r) = (r.agg, r.regional, r.sectoral)
    mk = build(d, ModelOptions(trade = :mrio))
    rk = test_warns(() -> run_dynamics(mk, dy))
    @test _PATH_KEEP && jump_model(mk.m).optimize_hook === _kept_optimize!
    # a hook of the caller's own stands, and the wrapper rebuilds its problem each solve
    mw = build(d, ModelOptions(trade = :mrio))
    own(jm; kw...) = optimize!(jm; ignore_optimize_hook = true, kw...)
    set_optimize_hook(jump_model(mw.m), own)
    rw = test_warns(() -> run_dynamics(mw, dy))
    @test jump_model(mw.m).optimize_hook === own
    @test all(isequal(a, b) for (a, b) in zip(frames(rk), frames(rw)))
    # copies share the rows' parsed structure, not the work storage: solved in turn, as alone
    optimize!(jump_model(mk.m))
    jms = jump_model.(getfield.((mk, deepcopy(mk), deepcopy(mk), deepcopy(mk)), :m))
    set_optimize_hook(jms[4], own)
    xs = all_variables.(jms)
    x0 = value.(xs[1])
    go(i, f) = (set_start_value.(xs[i], f .* x0); optimize!(jms[i]); value.(xs[i]))
    fs = (1.0, 1.01, 0.99)
    alone = [go(4, f) for f in fs]
    @test all(isequal(go(i, f), a) for _ in 1:2, (i, f, a) in zip(1:3, fs, alone))
    ev(i) = jms[i].ext[:_path_ops].ops.ev.backend
    @test ev(2).constraints[1].nodes === ev(1).constraints[1].nodes
    @test ev(2).last_x !== ev(3).last_x !== ev(1).last_x
    # the callbacks' values and Jacobian are MOI's own, bit for bit, and a repeat is the same
    ops = jms[2].ext[:_path_ops].ops
    xp, nr = 1.003 .* x0, length(ev(2).constraints)
    st = (zeros(Cint, length(xp)), zeros(Cint, length(xp)), zeros(Cint, ops.nnz))
    cb(xp) = (f = zeros(nr); ops.F(Cint(nr), xp, f); j = zeros(ops.nnz);
              ops.J(Cint(nr), Cint(ops.nnz), xp, st[1], st[2], st[3], j); (f, j))
    fk, jk = cb(xp)
    fill!(ev(2).last_x, NaN)
    fm, jm = zeros(nr), zeros(ops.nnz)
    JuMP.MOI.eval_constraint(ops.ev, fm, xp)
    JuMP.MOI.eval_constraint_jacobian(ops.ev, view(jm, ops.ip), xp)
    @test isequal(fk, fm) && isequal(jk, jm) && isequal(cb(xp), (fk, jk))
    # MOI's own passes, and the split passes with dead ifelse branches cut or whole, solve alike
    split = _PATH_SPLIT[]
    function turned(s, c)
        _PATH_SPLIT[], _PATH_CUT[] = s, c
        ops.live.use[] = empty(ev(2).constraints)
        try
            return (go(2, 1.01), ops.live.use[])
        finally
            _PATH_SPLIT[], _PATH_CUT[] = split, true
        end
    end
    moi, whole, cut = turned(false, true), turned(true, false), turned(true, true)
    @test split && all(isequal(first(r), alone[2]) for r in (moi, whole, cut))
    @test isempty(last(moi)) && last(whole) === ev(2).constraints && last(cut) === ops.live.rows
    @test any(length(a.nodes) < length(b.nodes) for (a, b) in zip(last(cut), ev(2).constraints))
    # at a solved point, its fixed variables at their bounds, the cut rows are the whole rows
    o2 = backend(jms[2])
    lo, up = _path_bounds(o2)
    function sweep(c)
        _PATH_CUT[] = c
        _path_live!(ops, lo, up)
        fill!(ev(2).last_x, NaN)
        fill!(ops.jx, NaN)
        r = cb(o2.ext[:solution].x)
        _PATH_CUT[] = true
        return (r, ops.live.use[])
    end
    (fc, uc), (fw, uw) = sweep(true), sweep(false)
    @test uc === ops.live.rows && uw === ev(2).constraints && isequal(fc, fw)
    # sent to another process, a model leaves its evaluator behind and builds its own alike
    io = IOBuffer()
    Serialization.serialize(io, mk)
    jr = jump_model(Serialization.deserialize(seekstart(io)).m)
    kr = jr.ext[:_path_ops]
    @test kr.ops === kr.from === kr.left === nothing
    xr = all_variables(jr)
    set_start_value.(xr, x0)
    optimize!(jr)
    @test isequal(value.(xr), alone[1]) && kr.ops !== nothing
    # copies of a model never solved: the first to solve leaves its evaluator to the next
    mu, mf = (build(d, ModelOptions(trade = :mrio)) for _ in 1:2)
    set_silent.((mu.m, mf.m))
    set_optimize_hook(jump_model(mf.m), own)
    cs = (deepcopy(mu), deepcopy(mu))
    foreach(c -> solve!(c.m), (cs..., mf))
    eu(c) = jump_model(c.m).ext[:_path_ops].ops.ev.backend
    @test eu(cs[2]).constraints[1].nodes === eu(cs[1]).constraints[1].nodes
    @test jump_model(mu.m).ext[:_path_ops].left.ev.backend === eu(cs[1])
    @test all(isequal(value.(all_variables(jump_model(c.m))),
                      value.(all_variables(jump_model(mf.m)))) for c in cs)
end

@testset "a reset build and a sent one run as the fresh build" begin
    ds, dop = load_data(datadir("example_small")), load_data(datadir("small_open"))
    frames(r) = [getfield(r, f) for f in (:agg, :regional, :sectoral, :status)]
    cap(f) = t -> t >= 2 ? f * sum(ds.co2) : sum(ds.co2)
    nf(r) = dynoff(n_periods = 4, nfa_interest = r, nfa0 = [1e5, -1e5, 0.0],
                   nfa_feedback = :consumption, nfa_feedback_speed = :measured)
    steered(; kw...) = DynOptions(; n_periods = 4, debt_feedback = :path, kw...)
    ext = ModelOptions(public_agents = :regional,
                       external = fixed_foreign_savings(scope = :regional, incidence = 1.0))
    # each run follows another on its build: steered, ETS, a measured foreign rate
    for (d, o, a, b) in ((dop, ModelOptions(), steered(phil = (s, t) -> t == 3 ? 1.05 : 1.0),
                          steered()),
                         (ds, ModelOptions(carbon = :ets),
                          dynoff(n_periods = 3, ets_cap = cap(0.99)),
                          dynoff(n_periods = 3, ets_cap = cap(0.97))),
                         (ds, ext, nf(0.02), nf(0.01)))
        mm, fresh = test_warns(() -> (build(d, o), build(d, o)); allow = AUTO_EMISSIONS)
        @test isequal(_group_state(mm), _group_state(fresh))
        run_dynamics(mm, b)
        reset_model!(mm)
        @test isequal(_group_state(mm), _group_state(fresh))
        io = IOBuffer()
        Serialization.serialize(io, fresh)
        sent = Serialization.deserialize(seekstart(io))
        rf = frames(run_dynamics(fresh, a))
        @test isequal(frames(run_dynamics(mm, a)), rf)
        @test isequal(frames(run_dynamics(sent, a)), rf)
    end
    # the tables of MPSGE and of the build keep their order through serialisation
    pulse, rep = (s, t) -> t == 3 ? 1.02 : 1.0, (report_detail = :extended,)
    for (o, y) in ((ModelOptions(les = true), dynoff(; n_periods = 4, phil = pulse, rep...)),
                   (ModelOptions(trade = :mrio, public_agents = :regional),
                    dynoff(; n_periods = 5, epsilon = (r, t) -> t >= 2 ? 0.05 : 0.0, rep...)))
        mm = test_warns(() -> build(ds, o); allow = AUTO_EMISSIONS)
        io = IOBuffer()
        Serialization.serialize(io, mm)
        sent = Serialization.deserialize(seekstart(io))
        @test isequal(frames(run_dynamics(sent, y)), frames(run_dynamics(mm, y)))
    end
end

@testset "a run stopped before its first solve leaves a build that runs fresh once reset" begin
    ds = load_data(datadir("example_small"))
    Rg, o = ds.regions, ModelOptions(payroll_tax = 0.0)
    frames(r) = [getfield(r, f) for f in (:agg, :regional, :sectoral, :status)]
    y = dynoff(n_periods = 3, payroll_tax = (r, t) -> t >= 2 ? 0.05 : 0.0)
    fresh = test_warns(() -> build(ds, o); allow = AUTO_EMISSIONS)
    rf = frames(run_dynamics(test_warns(() -> build(ds, o); allow = AUTO_EMISSIONS), y))
    refused = "check_growth runs copies of an unsolved build, and mm has been used since it \
        was built or last reset; call reset_model!(mm) or build it afresh"
    # refused in period one once a rate is written; a solve that throws on a bad PATH option
    bad = dynoff(n_periods = 3, payroll_tax = (r, t) -> r == Rg[1] ? 0.1 : 1.5)
    stop(mm) = @test_throws Refusal("period 1: payroll_tax rate 1.5 for $(Rg[2]) outside \
        [0, 1)") run_dynamics(mm, bad)
    function abort(mm)
        jm = jump_model(mm.m)
        set_attribute(jm, "jacobian_linear_elements", "none")
        @test_throws TypeError run_dynamics(mm, y)
        delete!(backend(jm).ext[:kwargs], :jacobian_linear_elements)
    end
    for f in (stop, abort)
        mm = test_warns(() -> build(ds, o); allow = AUTO_EMISSIONS)
        @test _runs_fresh(mm)
        f(mm)
        @test termination_status(jump_model(mm.m)) == JuMP.OPTIMIZE_NOT_CALLED
        @test !_runs_fresh(mm)
        @test_throws Refusal(refused) check_growth(mm, dynoff(n_periods = 3))
        reset_model!(mm)
        @test _runs_fresh(mm)
        @test isequal(_group_state(mm), _group_state(fresh))
        @test isequal(frames(run_dynamics(mm, y)), rf)
    end
end

@testset "a deep copy of a build, and a copy of it, run as the build" begin
    ds, dop = load_data(datadir("example_small")), load_data(datadir("small_open"))
    tables(r) = [getproperty(r, f) for f in propertynames(r) if getproperty(r, f) isa DataFrame]
    pulse, rep = (s, t) -> t == 3 ? 1.02 : 1.0, (report_detail = :extended,)
    cap = t -> t >= 2 ? 0.99 * sum(ds.co2) : sum(ds.co2)
    for (d, o, y) in ((ds, ModelOptions(les = true), dynoff(; n_periods = 4, phil = pulse, rep...)),
                      (ds, ModelOptions(trade = :mrio, public_agents = :regional),
                       dynoff(; n_periods = 5, epsilon = (r, t) -> t >= 2 ? 0.05 : 0.0, rep...)),
                      (ds, ModelOptions(carbon = :ets), dynoff(n_periods = 3, ets_cap = cap)),
                      (dop, ModelOptions(), DynOptions(; n_periods = 4, debt_feedback = :path,
                                                       phil = pulse, rep...)))
        mm = test_warns(() -> build(d, o); allow = AUTO_EMISSIONS)
        c1 = deepcopy(mm)
        c2 = deepcopy(c1)
        # the tables a run reads in order keep it through both copies
        order(m) = [string.(keys(x)) for x in [_ordered_dicts(m.m);
                                               _ordered_dicts(m.m, Val(:blocks)); _model_dicts(m)]]
        @test order(c2) == order(mm)
        r = tables(run_dynamics(mm, y))
        @test isequal(tables(run_dynamics(c1, y)), r)
        @test isequal(tables(run_dynamics(c2, y)), r)
    end
end

@testset "bootstrap.jl loads the package from a project that does not hold it" begin
    mktempdir() do dir
        # the package's dependencies alone: its own name and Manifest entry left out
        p = filter(l -> !occursin(r"^(name|uuid|version) = ", l),
                   readlines(joinpath(ROOT, "Project.toml")))
        write(joinpath(dir, "Project.toml"), join(p, "\n"))
        m = replace(read(joinpath(ROOT, "Manifest.toml"), String),
                    r"\[\[deps\.JLMacro\]\]\n(.+\n)+\n" => "",
                    "path = \"..\"" => "path = \"$(dirname(ROOT))\"",
                    "path = \"../" => "path = \"$(dirname(ROOT))/")
        write(joinpath(dir, "Manifest.toml"), m)
        boot = joinpath(ROOT, "src", "bootstrap.jl")
        code = "include($(repr(boot))); print(pathof(JLMacro), '|', build_model isa Function)"
        out = read(`$(Base.julia_cmd()) --project=$dir -e $code`, String)
        @test out == joinpath(ROOT, "src", "JLMacro.jl") * "|true"
    end
end
