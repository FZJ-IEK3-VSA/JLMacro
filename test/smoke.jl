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

    dl = load_data(datadir("example_small"), les = true)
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

    # the ETS secant runs before the current-price repricing; the cap must survive it
    ne = length(de.sectors)
    r5 = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :ets)),
        dynoff(n_periods = 3, indexation = :current,
            ets_cap = t -> t >= 2 ? 0.995 * sum(de.co2) : sum(de.co2)))
    em = [sum(r5.sectoral.co2[(t - 1) * ne .+ (1:ne)]) for t in 2:3]
    @test all(em .<= 0.995 * sum(de.co2) * (1 + 1e-3))
    @test all(isapprox.(r5.agg.government, 1.0; atol = 5e-3))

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
    @test all(isapprox.(rC.agg.government, 1.0; atol = 5e-3))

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
    end
end
