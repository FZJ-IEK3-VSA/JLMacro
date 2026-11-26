@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "carbon accounting and tax" begin
    d = load_data(datadir("example_big"))
    Rg, S = d.regions, d.sectors
    # untouched fixture: default options must replicate before anything carbon
    base = build(d, ModelOptions(trade = :mrio))
    rb = run_dynamics(base, dynoff(n_periods = 3))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-6))

    @test !_same_opts(ModelOptions(trade = :mrio), ModelOptions(trade = :mrio, carbon = :tax))
    @test !_same_opts(ModelOptions(trade = :mrio, carbon = :tax),
                      ModelOptions(trade = :mrio, carbon = :tax, carbon_revenue = :household))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, carbon = :nope))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        carbon_revenue = :household))               # recycling with no tax to recycle
    @test_throws Refusal run_dynamics(base,
        dynoff(n_periods = 1, carbon_price = (s, t) -> 1e-9))   # a path with no CTAX

    p = 0.25 / maximum(d.co2 ./ d.x0)               # max ad-valorem-equivalent rate 0.25
    path = (s, t) -> t >= 2 ? p : 0.0
    rec(mm, J) = sum(value(mm.m[:CTAX][S[j]]) * d.x0[j] *
                     value(mm.m[:Y][S[j]]) for j in J)
    tyrev(mm) = sum(value(mm.m[:ty][S[j]]) * value(mm.m[:PD][S[j]]) * d.x0[j] *
                    value(mm.m[:Y][S[j]]) for j in eachindex(S))

    # the realised deficit, with the anchor scale carried on the lagged rule where anticipated
    gdef(mm) = deficit_closure_of(mm.opts) === :anticipated ?
        value(mm.m[:ANC]) * value(mm.m[:GRULE]) + value(mm.m[:GDEF]) : value(mm.m[:GDEF])
    mg = build(d, ModelOptions(trade = :mrio, carbon = :tax))
    z = run_dynamics(mg, DynOptions(n_periods = 3))
    @test all(isapprox.(z.sectoral.output, 1.0; atol = 1e-6))   # zero CTAX replicates
    @test sum(z.sectoral[z.sectoral.period .== 1, :co2]) ≈ sum(d.co2) rtol = 1e-8
    @test sum(z.regional[z.regional.period .== 1, :co2]) ≈
          sum(d.co2) + sum(d.co2_hh) rtol = 1e-8
    @test z.agg.co2[1] ≈ sum(d.co2) + sum(d.co2_hh) rtol = 1e-8
    @test resolve_options(d, ModelOptions(trade = :mrio)).household_emissions === :fuel
    # the household and government term: the region's reported total less its sectors
    hhco2(res, ri, t) = (rt = res.regional; st = res.sectoral; J = Set(S[sectors_in(d, ri)]);
        rt[(rt.period .== t) .& (rt.region .== Rg[ri]), :co2][1] -
        sum(st[(st.period .== t) .& in.(st.sector, Ref(J)), :co2]))
    @test all(hhco2(z, ri, 1) ≈ d.co2_hh[ri] for ri in eachindex(Rg))   # replicates per region

    reset_model!(mg)
    rp = run_dynamics(mg, DynOptions(n_periods = 4, carbon_price = path))
    for ri in eachindex(Rg)   # per region, not the aggregate the guard watches
        J = sectors_in(d, ri); jr = J[argmax(d.co2[J] ./ d.x0[J])]
        @test value(mg.m[:CTAX][S[jr]]) ≈ p * d.co2[jr] / d.x0[jr]      # the levy is present
        sc(t) = sum(rp.sectoral[(rp.sectoral.period .== t) .&
                                in.(rp.sectoral.sector, Ref(Set(S[J]))), :co2])
        @test all(sc(t) < sc(1) for t in 2:4)                          # the taxed base falls
    end
    @test all(rp.agg.co2[2:4] .< 0.9 * rp.agg.co2[1])
    # household emissions follow the fuel legs, read independently off the solved activity
    hc = hh_content(d)
    for (ri, r) in enumerate(Rg)
        a = mg.m[:CA][r]
        q = sum(hc[i, ri] * value(compensated_demand(a, _pdv(mg, i, ri); depth = 0))
                for i in eachindex(S) if hc[i, ri] > 0) * value(a)
        @test hhco2(rp, ri, 4) ≈ q + gov_direct(d)[ri] * value(mg.m[:GA]) rtol = 1e-8
    end
    # the realised closure holds the outlay at its rule through the receipts; anticipated, no spike
    @test all(isapprox.(gov_outlay(mg)...; rtol = 1e-8))
    ra = run_dynamics(build(d, ModelOptions(trade = :mrio, carbon = :tax,
                                            deficit_closure = :anticipated)),
                      DynOptions(n_periods = 2, carbon_price = path))
    @test abs(ra.agg.government[2] - 1) < 0.05
    carb_g = rec(mg, eachindex(S))
    @test carb_g > 0.01 * sum(d.x0)
    # receipts reach the government inside the period: income = deficit + every tax
    @test value(mg.m[:GOVT]) ≈
          gdef(mg) + tyrev(mg) + carb_g +
          sum(d.tc0[ri] * value(mg.m[:CBUD][Rg[ri]]) for ri in eachindex(Rg)) rtol = 1e-8
    # the real closure holds real spending under the active anchor; the deficit takes receipts
    ro = ModelOptions(trade = :mrio, public_agents = :regional, carbon = :tax,
                      deficit_closure = :real)
    mr0, mr1 = build(d, ro), build(d, ro)
    run_dynamics(mr0, DynOptions(n_periods = 3))
    rr = run_dynamics(mr1, DynOptions(n_periods = 3, carbon_price = path))
    @test value(mr1.m[:ANCW]) == 1.0 && !haskey(MPSGE.object_dict(mr1.m), :GRULE)
    @test all(isapprox.(rr.agg.government, 1.0; atol = 1e-8))
    @test all(isapprox(value(mr1.m[:GA][r]), 1.0; atol = 1e-8) for r in Rg)
    gd(mm) = sum(value(mm.m[:GDEF][r]) for r in Rg)
    # other bases move with the levy, so the fall is at least half the carbon receipts
    @test gd(mr0) - gd(mr1) > 0.5 * rec(mr1, eachindex(S))

    # oversized receipts fail loudly instead of driving the rule's CBUD negative
    @test_throws ErrorException run_dynamics(build(d, ruleopts(trade = :mrio, carbon = :tax,
        carbon_revenue = :household)),
        dynoff(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? 1e6 : 0.0))
    mh = build(d, ModelOptions(trade = :mrio, carbon = :tax, carbon_revenue = :household))
    rh = run_dynamics(mh, DynOptions(n_periods = 4, carbon_price = path))
    @test all(isapprox.(rh.sectoral[rh.sectoral.period .== 1, :output], 1.0; atol = 1e-6))
    for (ri, r) in enumerate(Rg)   # each household is paid its own sectors' receipts
        @test value(mh.m[:HH][r]) - value(mh.m[:CBUD][r]) ≈
              rec(mh, sectors_in(d, ri)) rtol = 1e-6
        # and reported consumption spends CBUD plus exactly those receipts
        crl = rh.regional[(rh.regional.period .== 4) .& (rh.regional.region .== r),
                          :consumption][1]
        @test crl * consumer_price(mh, r) - value(mh.m[:CBUD][r]) ≈
              rec(mh, sectors_in(d, ri)) rtol = 1e-6
    end
    @test rh.agg.consumption[4] ≈
          sum((value(mh.m[:CBUD][r]) + rec(mh, sectors_in(d, findfirst(==(r), Rg)))) /
              consumer_price(mh, r) for r in Rg) rtol = 1e-8
    # the outlay is held on both routes: the rebate is consumed, the saved receipts invested
    @test all(isapprox.(gov_outlay(mh)...; rtol = 1e-8))
    @test rh.agg.consumption[4] > rp.agg.consumption[4]
    @test rp.agg.investment[4] > rh.agg.investment[4]
    # the government sees only the consumption tax the recycled spending pays
    @test value(mh.m[:GOVT]) ≈
          gdef(mh) + tyrev(mh) +
          sum(d.tc0[ri] * (value(mh.m[:CBUD][Rg[ri]]) + rec(mh, sectors_in(d, ri)))
              for ri in eachindex(Rg)) rtol = 1e-8
    # the fiscal rule nets receipts off the :government deficit and only that one
    @test gdef(mh) - gdef(mg) > 0.5 * carb_g

    for o in (ModelOptions(trade = :mrio, carbon = :tax, public_agents = :regional),
              ModelOptions(trade = :mrio, carbon = :tax, armington = :region,
                           production = :ces))
        r1 = run_dynamics(build(d, o), dynoff(n_periods = 1))
        @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
    end
end

@testset "the anchor scale holds the level through a carbon tax the government saves" begin
    d = load_data(datadir("example_small"))
    w = [sum(d.cons0[:, r]) for r in eachindex(d.regions)] ./ sum(d.cons0)
    widx(res, t) = sum(w .* res.regional[res.regional.period .== t, :cpi])
    p = 0.05 / maximum(d.co2 ./ d.x0)
    path = (s, t) -> t >= 2 ? p : 0.0
    # :value blocks contract at about 0.2 a period, too slowly for the stationarity check at t = 8
    mm = build(d, ModelOptions(trade = :mrio, carbon = :tax, national_allocation = :quantity))
    res = run_dynamics(mm, DynOptions(n_periods = 8, carbon_price = path))
    @test maximum(res.agg.period) == 8
    @test all(isapprox(widx(res, t), 1.0; atol = 1e-8) for t in 1:8)
    # after the step the path contracts onto a stationary state
    @test issorted(abs.(diff(res.agg.gdp))[1:5]; rev = true)
    out(t) = res.sectoral[res.sectoral.period .== t, :output]
    @test maximum(abs.(out(8) .- out(7))) < 1e-8
end

@testset "ETS permit market and the sampled tax structure" begin
    de = load_data(datadir("example_big"))
    ne = length(de.sectors)
    cap0 = sum(de.co2)
    m6 = build(de, ModelOptions(trade = :mrio, carbon = :ets))
    b6 = run_dynamics(m6, dynoff(n_periods = 2))
    @test all(isapprox.(b6.sectoral.output[1:ne], 1.0; atol = 1e-6))
    reset_model!(m6)
    r6 = run_dynamics(m6, dynoff(n_periods = 3,
        ets_cap = t -> t >= 2 ? 0.995 * cap0 : cap0))
    em = [sum(r6.sectoral.co2[(t - 1) * ne .+ (1:ne)]) for t in 1:3]
    @test em[2] <= 0.995 * cap0 * (1 + 2e-4)     # the cap clears, price positive
    @test maximum(value(m6.m[:CTAX][s]) for s in de.sectors) > 0
    @test_throws Refusal run_dynamics(build(de, ModelOptions(trade = :mrio)),
        dynoff(n_periods = 2, ets_cap = t -> cap0))
    dt = load_data(datadir("tiny"))
    hasfixture("tiny") && @test_throws Refusal build(dt, ModelOptions(carbon = :ets))  # no co2

    dr = retax(dt; ty_factor = 0.5, tc_factor = 1.3)
    @test sum(dr.tax0) ≈ 0.5 * sum(dt.tax0)
    @test sum(dr.kd0) ≈ sum(dt.kd0) + 0.5 * sum(dt.tax0)
    r7 = run_dynamics(build(dr, ModelOptions()), dynoff(n_periods = 2))
    @test all(isapprox.(r7.sectoral.output[1:length(dt.sectors)], 1.0; atol = 1e-6))
    @test_throws Refusal retax(dt; ty_factor = 1e6)
    # per-region factors: a scale on a zero take warns and stays at zero, the additive form moves
    Re = length(de.regions)
    dv = retax(de; tc_factor = [k == 1 ? 1.3 : 1.0 for k in 1:Re])
    @test dv.ctax0[1] ≈ 1.3 * de.ctax0[1] && dv.ctax0[2:end] == de.ctax0[2:end]
    d0 = load_data(fixture_with("example_big", md -> (foreach(k -> delete!(md, k),
        filter(startswith("consumer_taxes"), collect(keys(md))));
        md["consumer_taxes_total"] = "0.0")))
    @test all(iszero, d0.ctax0)
    @test_logs (:warn, r"zero consumer-tax take") match_mode = :any retax(d0; tc_factor = 1.3)
    da = retax(de; tc_factor = 1.02, tc_form = :additive)
    cb = [sum(de.cons0[:, r]) + de.m_c0[r] for r in 1:Re]
    # the rate is tax-inclusive, so the take it implies puts it back on the gross column
    @test da.tc0 ≈ de.tc0 .+ 0.02
    @test all(isapprox.(da.tc0, da.ctax0 ./ (cb .+ da.ctax0)))
    @test_throws Refusal retax(de; tc_factor = 2.0, tc_form = :additive)
    @test_throws Refusal retax(de; tc_factor = [1.0, 1.3])
    if hasfixture("tiny")
        mc = run_montecarlo(dt, ModelOptions(),
            dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0),
            MCSpec(tax = rng -> (ty = 0.4 + 1.0 * rand(rng), tc = [1.02]),
                   tc_form = :additive), 3)
        @test mc.n_ok == 3
        @test length(unique(round.(mc.draws[:gdp][:, 2], digits = 12))) > 1
    end
    # the transfer form is refused where it reads nothing
    @test_throws "unknown tax_floor" retax(dt; tax_floor = :nope)
    @test_throws r"carries none" retax(dt; ty_factor = 0.5, tax_floor = :scaled)
    @test_throws r"draws no tax" run_montecarlo(dt, ModelOptions(), dynoff(n_periods = 2),
        MCSpec(tax_floor = :scaled), 1)
    @test_throws r"carries none" run_montecarlo(dt, ModelOptions(), dynoff(n_periods = 2),
        MCSpec(tax = rng -> (ty = 0.5,), tax_floor = :scaled), 1)
    @test_throws "unknown tax_floor" run_montecarlo(dt, ModelOptions(), dynoff(n_periods = 2),
        MCSpec(tax = rng -> (ty = 0.5,), tax_floor = :nope), 1)
end

@testset "carbon basket prices the GWP-weighted gases" begin
    de = load_data(datadir("example_big"))
    S, Rg = de.sectors, de.regions
    ne = length(S)
    # one elasticity pair: per-product values let RegionC's emissions rise by leakage
    gopt = ModelOptions(trade = :mrio, carbon = :tax, carbon_basket = :ghg,
                        armington_values = :mean)
    @test !_same_opts(ModelOptions(trade = :mrio, carbon = :tax), gopt)
    cb = carbon_base(de, gopt)
    @test cb ≈ de.co2 .+ GWP_DEFAULT.ch4 .* de.ch4 .+ GWP_DEFAULT.n2o .* de.n2o .+
               GWP_DEFAULT.sf6 .* de.sf6 .+ GWP_DEFAULT.hfc .* de.hfc .+ GWP_DEFAULT.pfc .* de.pfc
    @test carbon_base(de, ModelOptions(trade = :mrio, carbon = :tax)) == de.co2
    wopt = ModelOptions(trade = :mrio, carbon = :tax, carbon_basket = :ghg,
        gwp = merge(GWP_DEFAULT, (ch4 = 0.0,)))
    @test sum(carbon_base(de, wopt)) < sum(cb)          # the weights are live

    p = 0.25 / maximum(de.co2 ./ de.x0)
    path = (s, t) -> t >= 2 ? p : 0.0
    mg = build(de, gopt)
    z = run_dynamics(mg, dynoff(n_periods = 2))
    @test all(isapprox.(z.sectoral.output, 1.0; atol = 1e-6))   # zero price replicates
    reset_model!(mg)
    rg_ = run_dynamics(mg, dynoff(n_periods = 2, carbon_price = path))
    jm = argmax(cb ./ de.x0)
    @test value(mg.m[:CTAX][S[jm]]) ≈ p * cb[jm] / de.x0[jm] rtol = 1e-10
    @test cb[jm] > de.co2[jm]              # the basket is the broader base
    for (ri, r) in enumerate(Rg)   # reported co2 stays fossil, and falls with its base everywhere
        c = rg_.regional[rg_.regional.region .== r, :co2]
        @test c[2] < c[1]
        J = Set(S[sectors_in(de, ri)])
        sc(t) = sum(rg_.sectoral[(rg_.sectoral.period .== t) .&
                                 in.(rg_.sectoral.sector, Ref(J)), :co2])
        @test sc(2) < sc(1)
    end
    @test rg_.agg.co2[2] < 0.99 * rg_.agg.co2[1]
    # same money price, broader base: the basket cuts fossil co2 harder
    mc = build(de, ModelOptions(trade = :mrio, carbon = :tax, armington_values = :mean))
    rc = run_dynamics(mc, dynoff(n_periods = 2, carbon_price = path))
    @test sum(rg_.regional[rg_.regional.period .== 2, :co2]) <
          0.999 * sum(rc.regional[rc.regional.period .== 2, :co2])

    @test_throws Refusal build(de, ModelOptions(trade = :mrio, carbon = :tax,
        carbon_basket = :nope))
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        carbon_basket = :ghg))                       # no instrument to price it
    hasfixture("tiny") && @test_throws Refusal build(load_data(datadir("tiny")),
        ModelOptions(carbon = :tax, carbon_basket = :ghg))   # no gas columns
end

@testset "household carbon levy" begin
    de = load_data(datadir("example_big"))
    Rg, S = de.regions, de.sectors
    R = length(Rg)
    cbase = (trade = :mrio, carbon = :tax, household_emissions = :consumption)
    @test !_same_opts(ModelOptions(; cbase...), ModelOptions(; cbase..., carbon_hh = true))
    @test !_same_opts(ModelOptions(trade = :mrio, carbon = :tax, carbon_hh = true),
                      ModelOptions(; cbase..., carbon_hh = true))
    mh = build(de, ModelOptions(; cbase..., carbon_hh = true))
    z = run_dynamics(mh, dynoff(n_periods = 2))
    @test all(isapprox.(z.sectoral.output, 1.0; atol = 1e-6))   # zero levy replicates
    # a price sized to bite every region; the quantity is fixed, the levy lump-sum
    ph = 0.02 / minimum(de.co2_hh[r] / sum(de.cons0[:, r]) for r in 1:R)
    reset_model!(mh)
    rh = run_dynamics(mh, dynoff(n_periods = 3,
        carbon_price_hh = (r, t) -> t >= 2 ? ph : 0.0))
    lev = ph .* de.co2_hh
    for (ri, r) in enumerate(Rg)
        @test value(mh.m[:CHH][r]) ≈ lev[ri] rtol = 1e-12
        s = rh.regional[rh.regional.region .== r, :savings]
        @test s[2] < s[1]                 # the levy is dissaving in every region
    end
    # the deduction reaches the rule (per-region consumption signs are GE outcomes)
    @test rh.agg.consumption[2] < 0.995 * rh.agg.consumption[1]
    # the prior form's value, on a fresh build (solver precision)
    @test isapprox(run_dynamics(build(de, ModelOptions(; cbase..., carbon_hh = true)), dynoff(n_periods = 3,
        carbon_price_hh = (r, t) -> t >= 2 ? ph : 0.0)).agg.co2[end], 3.596519363853594e13; rtol = 1e-6)
    # the levy physically reaches the government: income = deficit + taxes + levy
    tyrev = sum(value(mh.m[:ty][S[j]]) * value(mh.m[:PD][S[j]]) * de.x0[j] *
                value(mh.m[:Y][S[j]]) for j in eachindex(S))
    @test value(mh.m[:GOVT]) ≈
          value(mh.m[:GDEF]) + tyrev + sum(lev) +
          sum(de.tc0[ri] * value(mh.m[:CBUD][Rg[ri]]) for ri in eachindex(Rg)) rtol = 1e-8
    # the realised closure holds the outlay at its rule through the levy
    @test all(isapprox.(gov_outlay(mh)...; rtol = 1e-8))

    # on the fuel base the levy is specific on the household's fuel legs, at the same price
    hhco2(res, ri, t) = (rt = res.regional; st = res.sectoral; J = Set(S[sectors_in(de, ri)]);
        rt[(rt.period .== t) .& (rt.region .== Rg[ri]), :co2][1] -
        sum(st[(st.period .== t) .& in.(st.sector, Ref(J)), :co2]))
    legkg(mm) = [sum(k * value(q) for (k, q) in l; init = 0.0) for l in household_legs(mm)]
    receipts(mm, hk) = value(mm.m[:GDEF]) + ph * sum(hk) +
        sum(value(mm.m[:ty][S[j]]) * value(mm.m[:PD][S[j]]) * de.x0[j] * value(mm.m[:Y][S[j]])
            for j in eachindex(S)) +
        sum(de.tc0[ri] * value(mm.m[:CBUD][Rg[ri]]) for ri in eachindex(Rg))
    mf = build(de, ModelOptions(trade = :mrio, carbon = :tax, carbon_hh = true))
    @test all(isapprox.(run_dynamics(mf, dynoff(n_periods = 2)).sectoral.output, 1.0; atol = 1e-6))
    reset_model!(mf)
    rf = run_dynamics(mf, dynoff(n_periods = 3, carbon_price_hh = (r, t) -> t >= 2 ? ph : 0.0))
    hk = legkg(mf)
    for (ri, r) in enumerate(Rg)
        @test value(mf.m[:CHHP][r]) == ph
        # the report counts the levied base, and the price reaches it
        @test hhco2(rf, ri, 3) ≈ hk[ri] + gov_direct(de)[ri] * value(mf.m[:GA]) rtol = 1e-8
        @test hhco2(rf, ri, 3) < hhco2(rf, ri, 1)
    end
    # receipts are the price times the kilograms the report counts
    @test value(mf.m[:GOVT]) ≈ receipts(mf, hk) rtol = 1e-8
    @test all(isapprox.(gov_outlay(mf)...; rtol = 1e-8))
    # every origin of a base good carries one content, so switching origin moves no CO2
    hc = hh_content(de)
    @test all(allequal(hc[(de.base_of .== g) .& (de.cons0[:, r] .> 0), r])
              for g in unique(de.base_of), r in 1:R)
    # receipts are exact on origin composites and on bare varieties alike
    for ao in ((armington = :region, production = :ces), (armington = :none,))
        mr = build(de, ModelOptions(; trade = :mrio, carbon = :tax, carbon_hh = true, ao...))
        run_dynamics(mr, dynoff(n_periods = 2, carbon_price_hh = (r, t) -> t >= 2 ? ph : 0.0))
        @test value(mr.m[:GOVT]) ≈ receipts(mr, legkg(mr)) rtol = 1e-8
    end
    # prod_tiny's goods merge fuel with other products, so :auto stays on consumption, :fuel warns
    dp = load_data(datadir("example_small"))
    @test_logs (:warn, r"fuel is under half") match_mode = :any build(dp,
        ModelOptions(trade = :mrio, household_emissions = :fuel))
    @test (@test_logs (:warn, r"auto: .* in RegionA, RegionB, RoW, so") match_mode = :any resolve_options(
        dp, ModelOptions(trade = :mrio))).household_emissions === :consumption
    # one region at fuel alone leaves :auto on consumption, naming only the others
    fs = copy(dp.cons_fuel_sh); fs[:, findfirst(==("RegionB"), dp.regions)] .= 1.0
    @test (@test_logs (:warn, r"auto: .* in RegionA, RoW, so") match_mode = :any resolve_options(
        _with(dp; cons_fuel_sh = fs), ModelOptions(trade = :mrio))).household_emissions ===
          :consumption
    if hasfixture("prod_tiny_ext")
        dx = load_data(datadir("prod_tiny_ext"))
        @test (@test_logs (:warn, r"no household CO2 by row") match_mode = :any resolve_options(
            dx, ModelOptions())).household_emissions === :consumption
        @test_throws r"carries none by row" build(dx, ModelOptions(household_emissions = :fuel))
    end
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        household_emissions = :nope))

    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        carbon_hh = true))                           # no carbon price to charge
    hasfixture("tiny") && @test_throws Refusal build(load_data(datadir("tiny")),
        ModelOptions(carbon = :tax, carbon_hh = true))       # no co2_hh
    @test_throws Refusal run_dynamics(build(de, ModelOptions(trade = :mrio,
        carbon = :tax)), dynoff(n_periods = 2, carbon_price_hh = (r, t) -> 0.1))
    # the cap would count household fuel CO2 that no permit price reaches
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, carbon = :ets,
        carbon_hh = true, carbon_revenue = :household))
    for he in (:consumption, :fuel)                  # the rebate wash, and unbuilt on fuel
        @test_throws Refusal run_dynamics(build(de, ModelOptions(trade = :mrio,
            carbon = :tax, carbon_hh = true, carbon_revenue = :household,
            household_emissions = he)), dynoff(n_periods = 2, carbon_price_hh = (r, t) -> 0.1))
    end
end

@testset "carbon border adjustment" begin
    de = load_data(datadir("example_big"))
    S = de.sectors
    ne = length(S)
    coal = ["RegionB", "RegionA", "RegionC"]
    kw = (trade = :mrio, carbon = :tax, armington = :region, production = :ces)
    p = 0.25 / maximum(de.co2 ./ de.x0)
    @test !_same_opts(ModelOptions(; kw...), ModelOptions(; kw..., cbam_regions = coal))
    cells = cbam_cells(de, ModelOptions(; kw..., cbam_regions = coal))
    @test !isempty(cells)
    @test all(startswith(S[i], "RoW:") for (i, _) in cells)  # members are exempt
    mb = build(de, ModelOptions(; kw..., cbam_regions = coal))
    z = run_dynamics(mb, dynoff(n_periods = 2))
    @test all(isapprox.(z.sectoral.output, 1.0; atol = 1e-6))  # zero price replicates
    # a coalition-only carbon tax leaks emissions to RoW; the duty reverses it
    cp = (s, t) -> (t >= 2 && !startswith(s, "RoW:")) ? p : 0.0
    m0 = build(de, ModelOptions(; kw...))
    r0 = run_dynamics(m0, dynoff(n_periods = 2, carbon_price = cp))
    reset_model!(mb)
    rb = run_dynamics(mb, dynoff(n_periods = 2, carbon_price = cp,
                                 cbam_price = t -> t >= 2 ? p : 0.0))
    rowco2(res) = sum(res.sectoral.co2[ne + j] for j in 1:ne
                      if startswith(S[j], "RoW:"))
    base = sum(de.co2[j] for j in 1:ne if startswith(S[j], "RoW:"))
    @test rowco2(r0) > base                     # leakage without the duty
    @test rowco2(rb) < 0.999 * rowco2(r0)       # the duty pulls it back
    @test value(mb.m[:CBAMP]) ≈ p

    @test_throws Refusal build(de, ModelOptions(trade = :mrio, armington = :none,
        carbon = :tax, cbam_regions = coal))         # no origin nests to ride
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        armington = :region, production = :ces, cbam_regions = coal))  # no carbon price
    @test_throws Refusal build(de, ModelOptions(; kw...,
        cbam_regions = ["RegionB", "RegionA", "RegionC", "RoW"]))   # no outside origin left
    @test_throws Refusal build(de, ModelOptions(; kw..., cbam_regions = ["XX"]))
    @test_throws Refusal run_dynamics(build(de, ModelOptions(trade = :mrio,
        carbon = :tax)), dynoff(n_periods = 2, cbam_price = t -> 0.1))
end

@testset "payroll fiscal instrument recycles carbon receipts" begin
    de = load_data(datadir("example_big"))
    Rg, S = de.regions, de.sectors
    p = 0.05 / maximum(de.co2 ./ de.x0)
    path = (s, t) -> t >= 2 ? p : 0.0
    popts = ModelOptions(trade = :mrio, public_agents = :regional,
                         tax_incidence = :source_region, fiscal = :balanced,
                         fiscal_instrument = :payroll, payroll_tax = 0.2,
                         carbon = :tax)
    @test !_same_opts(popts, ModelOptions(trade = :mrio, public_agents = :regional,
        tax_incidence = :source_region, fiscal = :balanced, payroll_tax = 0.2,
        carbon = :tax))
    mp = build(de, popts)
    base = run_dynamics(mp, DynOptions(n_periods = 2, current_rtol = 1e-6))
    rfb = base.regional
    for r in Rg          # unshocked: benchmark rate, benchmark delivery
        rows = rfb[rfb.region .== r, :]
        @test rows.fiscal_rate[1] ≈ 0.2 atol = 1e-9
        @test isapprox(rows.government[2], rows.government[1]; rtol = 1e-5)
        @test abs(rows.fiscal_rate[2] - 0.2) < 1e-3
    end
    # receipts lower the payroll rate; each government still delivers, per region
    reset_model!(mp)
    rp = run_dynamics(mp, DynOptions(n_periods = 3, carbon_price = path,
                                     current_rtol = 1e-6))
    rf = rp.regional
    rec(ri) = sum(value(mp.m[:CTAX][S[j]]) * de.x0[j] *
                  value(mp.m[:Y][S[j]]) for j in sectors_in(de, ri))
    for (ri, r) in enumerate(Rg)
        rows = rf[rf.region .== r, :]
        @test rec(ri) > 0
        @test rows.fiscal_rate[3] < 0.2 - 1e-3
        @test isapprox(rows.government[2], rows.government[1]; rtol = 1e-4)
        @test isapprox(rows.government[3], rows.government[1]; rtol = 1e-4)
    end
    # double dividend: employment and the real wage beat :deficit spending, per region
    md = build(de, ModelOptions(trade = :mrio, public_agents = :regional,
                                tax_incidence = :source_region, carbon = :tax,
                                payroll_tax = 0.2))
    rd = run_dynamics(md, DynOptions(n_periods = 3, carbon_price = path))
    for r in Rg
        ep = rf[rf.region .== r, :employment][3]
        ed = rd.regional[rd.regional.region .== r, :employment][3]
        @test ep > 1.001 * ed
        wp = rf[rf.region .== r, :wage][3] / rf[rf.region .== r, :cpi][3]
        wd = rd.regional[rd.regional.region .== r, :wage][3] /
             rd.regional[rd.regional.region .== r, :cpi][3]
        @test wp > 1.001 * wd
    end
    # one national rate over the pooled incidence holds the summed deficit
    mn = build(de, ModelOptions(trade = :mrio, public_agents = :regional,
                                fiscal = :balanced, fiscal_instrument = :payroll,
                                fiscal_scope = :national, payroll_tax = 0.2,
                                carbon = :tax))
    rn = run_dynamics(mn, DynOptions(n_periods = 2, carbon_price = path,
                                     current_rtol = 1e-6))
    f2 = rn.regional[rn.regional.period .== 2, :fiscal_rate]
    @test all(f2 .≈ f2[1]) && f2[1] < 0.2
    @test sum(rn.regional[rn.regional.period .== 2, :government]) ≈
          sum(rn.regional[rn.regional.period .== 1, :government]) rtol = 1e-4

    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        fiscal = :balanced, fiscal_instrument = :payroll))   # no wedge built
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        public_agents = :regional, fiscal = :balanced,
        fiscal_instrument = :payroll, payroll_tax = 0.2))    # pooled per-region rates
    @test_throws Refusal run_dynamics(mp,
        DynOptions(n_periods = 2, payroll_tax = (r, t) -> 0.1))  # both drive PTX
end

@testset "the permit price can be an auxiliary paired with its cap" begin
    de = load_data(datadir("example_big"); profit_income = :auto)
    E = sum(de.co2); ne = length(de.sectors)
    go(mode) = (mm = build(de, ModelOptions(trade = :mrio, carbon = :ets,
                                            ets_clearing = mode));
                (mm, run_dynamics(mm, dynoff(n_periods = 3, report_detail = :extended,
                                             ets_cap = t -> t >= 2 ? 0.97E : 2E))))
    ms, rs = go(:secant)
    ma, ra = go(:auxiliary)
    emis(r, t) = sum(r.sectoral.co2[(t - 1) * ne .+ (1:ne)])
    @test maximum(ra.agg.period) == 3
    @test maximum(abs.(ra.sectoral.output[1:ne] .- 1)) < 1e-8      # a slack cap replicates
    # inside the equilibrium the cap holds exactly, not to the secant tolerance
    for t in 2:3
        @test isapprox(emis(ra, t), 0.97E; rtol = 1e-9)
        @test abs(emis(rs, t) / (0.97E) - 1) > abs(emis(ra, t) / (0.97E) - 1)
    end
    @test all(ra.status.solves .== 1)         # one solve a period, where the secant loops
    @test any(rs.status.solves .> 1)
    # under the destination transformation the row counts the legs the levy rides, exactly
    gc(mode) = run_dynamics(build(de, ModelOptions(trade = :mrio, public_agents = :regional,
                                carbon = :ets, ets_clearing = mode, export_transform = :cet)),
                            dynoff(n_periods = 3, report_detail = :extended,
                                   ets_cap = t -> t >= 2 ? 0.97E : 2E))
    rsc, rac = gc(:secant), gc(:auxiliary)
    for t in 2:3
        @test isapprox(emis(rac, t), 0.97E; rtol = 1e-9)
        @test abs(emis(rsc, t) / (0.97E) - 1) > abs(emis(rac, t) / (0.97E) - 1)
    end
    @test value(ma.m[:ETSP]) > 0              # the cap binds, so the permit has a price
    # the permit take is revenue under either clearing, so both net it once anticipated
    @test isapprox(ra.regional.tax_revenue, rs.regional.tax_revenue; rtol = 1e-3)
    @test isapprox(ra.agg.government[3], rs.agg.government[3]; rtol = 1e-3)
    # the cap is a quantity, like an output cap, so the base year ignores it
    reset_model!(ma)
    rb = run_dynamics(ma, dynoff(n_periods = 3, report_detail = :extended, warmstart = true,
                                 indexation = :current, ets_cap = t -> 0.97E))
    @test maximum(abs.(rb.sectoral.output[1:ne] .- 1)) < 1e-8
    # the slack base year stamps the permit start at zero, and it still lifts off
    @test isapprox(emis(rb, 3), 0.97E; rtol = 1e-9)
    # the lift acts on the bound alone; a solved small positive price is a warm start
    ev = MPSGE.get_variable(ma.m[:ETSP])
    for (s0, s1) in ((0.0, ETSP_START), (0.005, 0.005), (0.5, 0.5))
        set_start_value(ev, s0)
        _lift_ets!(ma.m)
        @test start_value(ev) == s1
    end
    # the cases the auxiliary cannot price are refused rather than approximated
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, carbon = :ets,
        ets_clearing = :auxiliary, carbon_hh = true))
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, carbon = :ets,
        ets_clearing = :auxiliary, carbon_revenue = :household))
    @test_throws Refusal build(de, ModelOptions(trade = :mrio, carbon = :tax,
        ets_clearing = :auxiliary))            # no cap to clear
end

@testset "consumption-based emissions close on the territorial total" begin
    de = load_data(datadir("example_big"))
    shk(d) = (sj = d.sectors[argmax(d.x0)];
              dynoff(n_periods = 2, report_detail = :extended,
                     phil = (s, t) -> s == sj && t >= 2 ? 0.9 : 1.0))
    gap(res, t) = (rt = res.regional[res.regional.period .== t, :];
                   sum(rt.co2_footprint) / sum(rt.co2) - 1)
    for o in (ModelOptions(trade = :mrio, armington = :none),
              ModelOptions(trade = :mrio, production = :ces, armington = :region,
                           armington_nesting = :two_level),
              ModelOptions(trade = :mrio, production = :ces, armington = :cell))
        res = run_dynamics(build(de, o), shk(de))
        @test abs(gap(res, 1)) < 1e-12
        @test abs(gap(res, 2)) < 1e-12
        # attribution moves emissions across regions without creating any
        r1 = res.regional[res.regional.period .== 1, :]
        @test maximum(abs.(r1.co2_footprint .- r1.co2)) > 0.01 * sum(r1.co2) / 4
    end
    # the les demand system routes household cells through per-variety activities
    dl = load_data(datadir("example_small"), les = true)
    rl = run_dynamics(build(dl, ModelOptions(trade = :mrio, les = true)), shk(dl))
    @test abs(gap(rl, 2)) < 1e-12
    l1 = rl.regional[rl.regional.period .== 1, :]
    @test maximum(abs.(l1.co2_footprint .- l1.co2)) > 0.01 * sum(l1.co2) / length(dl.regions)
    # destination varieties transform output, so the basis is the buyers' variety sums
    rc = run_dynamics(build(dl, ModelOptions(trade = :mrio, public_agents = :regional,
                                             export_transform = :cet)), shk(dl))
    @test abs(gap(rc, 2)) < 1e-12
end
hasfixture("prod_tiny_ext") && @testset "consumption-based emissions on the external path" begin
    shk(d) = (sj = d.sectors[argmax(d.x0)];
              dynoff(n_periods = 2, report_detail = :extended,
                     phil = (s, t) -> s == sj && t >= 2 ? 0.9 : 1.0))
    gap(res, t) = (rt = res.regional[res.regional.period .== t, :];
                   sum(rt.co2_footprint) / sum(rt.co2) - 1)
    # external path: the territorial gap is the embodied-export leg
    dx = load_data(datadir("prod_tiny_ext"))
    mx = build(dx, ModelOptions(public_agents = :regional))
    rx = run_dynamics(mx, shk(dx))
    fp = emissions_footprint(mx)
    terr = sum(dx.co2[j] * value(mx.m[:Y][dx.sectors[j]])
               for j in eachindex(dx.sectors))
    @test isapprox(sum(fp.fr) + fp.fext, terr; rtol = 1e-12)
    @test fp.fext > 0.1 * terr
    @test gap(rx, 2) < -0.05
    # a supplied content puts a sector's extra-system import leg on the fuel basis
    ne = length(dx.sectors)
    jm = findfirst(i -> dx.imp0[i] > 0 && dx.co2[i] > 0 && any(>(0), dx.Z0[:, i]), 1:ne)
    sm = dx.sectors[jm]
    cm = 0.5 * dx.co2[jm] / dx.imp0[jm]
    pm = 0.25 / maximum(dx.co2 ./ dx.x0)
    om = (; public_agents = :regional, esub_imp = 2.0, carbon = :tax, carbon_levy = :fuel)
    mc = build(dx, ModelOptions(; om..., carbon_import_content = Dict(sm => cm)))
    @test sum(carbon_out(dx, mc.opts)) + sum(import_carbon(dx, mc.opts)) ≈ sum(dx.co2)
    rcm = run_dynamics(mc, dynoff(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? pm : 0.0))
    @test all(isapprox.(rcm.sectoral.output[1:ne], 1.0; atol = 1e-8))
    @test sum(rcm.sectoral.co2[1:ne]) ≈ sum(dx.co2) rtol = 1e-9
    # the footprint closes on the reported total with the leg's carbon on the leg
    fpm = emissions_footprint(mc)
    @test isapprox(sum(fpm.fr) + fpm.fext, sum(rcm.sectoral.co2[ne + 1:2ne]); rtol = 1e-9)
    # the leg is dearer per unit of its carbon, so the levied sector imports less
    m0 = build(dx, ModelOptions(public_agents = :regional, esub_imp = 2.0, carbon = :tax))
    run_dynamics(m0, dynoff(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? pm : 0.0))
    @test value(mc.m[:MIA][sm]) < value(m0.m[:MIA][sm]) - 1e-6
    # under the cap the auxiliary row counts the leg exactly
    E = sum(dx.co2)
    me = build(dx, ModelOptions(; om..., carbon = :ets, ets_clearing = :auxiliary,
                                carbon_import_content = Dict(sm => cm)))
    rme = run_dynamics(me, dynoff(n_periods = 2, ets_cap = t -> t >= 2 ? 0.97E : 2E))
    @test isapprox(sum(rme.sectoral.co2[ne + 1:2ne]), 0.97E; rtol = 1e-9)
    # a content beyond the sector's residual, on an unnested leg or off the fuel basis is refused
    @test_throws Refusal build(dx, ModelOptions(; om...,
        carbon_import_content = Dict(sm => 3 * dx.co2[jm] / dx.imp0[jm])))
    @test_throws Refusal build(dx, ModelOptions(; om...,
                                                       carbon_import_content = Dict(sm => -cm)))
    @test_throws Refusal build(dx, ModelOptions(; om...,
                                                       carbon_import_content = Dict("nope" => cm)))
    @test_throws Refusal build(dx, ModelOptions(public_agents = :regional, carbon = :tax,
        carbon_levy = :fuel, carbon_import_content = Dict(sm => cm)))
    @test_throws Refusal build(dx, ModelOptions(public_agents = :regional, esub_imp = 2.0,
        carbon = :tax, carbon_import_content = Dict(sm => cm)))
    # the pooled national agents' import content moves no domestic emissions between regions
    fp_r(dd) = (mn = build(dd, ModelOptions(national_allocation = :quantity));
                run_dynamics(mn, shk(dd));
                emissions_footprint(mn).fr)
    dsw = load_data(datadir("prod_tiny_ext"))
    dsw.m_g0 .= reverse(dsw.m_g0); dsw.m_i0 .= reverse(dsw.m_i0)
    dsw.m_n0 .= reverse(dsw.m_n0)
    f0, f1 = fp_r(dx), fp_r(dsw)
    @test maximum(abs.(f0 .- f1)) < 1e-9 * sum(f0)
end

if hasfixture("exio3_klems")
    @testset "fuel-side carbon levy" begin
        d = load_data(datadir("exio3_klems"))
        S, Rg = d.sectors, d.regions
        n = length(S)
        ccarb = fuel_content(d)
        # the content is a property of the fuel row, so its buyers in one region share it
        function uniform(dd, cc)
            nd = length(dd.sectors)
            # a column scaled down to its measured emissions leaves the row's content
            free = [sum(dd.qcarb[:, j]) < dd.co2[j] * (1 - 1e-9) for j in 1:nd]
            same(i, r) = (J = [j for j in 1:nd if dd.region_of[j] == r && dd.Z0[i, j] > 0 &&
                               free[j]];
                          !any(cc[i, j] > 0 for j in J) ||
                          all(isapprox(cc[i, j], cc[i, J[1]]; rtol = 1e-9) for j in J))
            return all(same(i, r) for i in 1:nd, r in eachindex(dd.regions))
        end
        dt = load_data(datadir("example_big"))
        d3 = load_data(datadir("exio3"))            # ungrouped rows: one content per row
        @test uniform(d3, fuel_content(d3))
        fuels = ("Mining of coal and lignite", "Extraction of crude petroleum",
                 "Extraction of natural gas", "Extraction, liquefaction",
                 "Manufacture of coke oven", "Petroleum Refinery", "Manufacture of gas;")
        isf = [any(startswith(split(s, ":"; limit = 2)[2], f) for f in fuels) for s in d3.sectors]
        @test all(iszero, d3.hhco2[.!isf, :]) && all(>(0), vec(sum(d3.hhco2[isf, :], dims = 1)))
        @test all(==(1.0), hh_fuel_share(d3)) && all(>(0.9999), hh_fuel_share(d))
        # households burn briquettes bought on the coal row, so coal and coke share one content
        hc3 = hh_content(d3)
        kg(f, r) = maximum(hc3[startswith.(last.(split.(d3.sectors, ":"; limit = 2)), f), r])
        @test all(isapprox(kg(fuels[1], r), kg(fuels[5], r); rtol = 5e-3)
                  for r in 1:3)                     # measured 1.27e-3 at most (RegionC), bound 5e-3
        # the fit meets the column margin, so coverage is the placeable share of the measure
        cover(dd, r) = (m = dd.region_of .== findfirst(==(r), dd.regions);
                        sum(dd.qcarb[:, m]) / sum(dd.co2[m]))
        @test all(0.3 < cover(dt, r) < 1.0 for r in ("RegionA", "RegionB"))
        # a region whose publishing members buy under half its fuel stays on the output basis
        @test all(iszero(cover(dt, r)) for r in ("RegionC", "RoW"))
        # the floor is the loader's: at zero RoW carries its publishing members' rate, RegionC has none
        dv = load_data(datadir("example_big"); fuel_coverage = 0.0)
        @test cover(dv, "RoW") > 0.5 && iszero(cover(dv, "RegionC"))
        cols(dd, r) = dd.qcarb[:, dd.region_of .== findfirst(==(r), dd.regions)]
        @test all(cols(dv, r) ≈ cols(dt, r) for r in ("RegionB", "RegionA"))
        @test_throws Refusal load_data(datadir("example_big"); fuel_coverage = 2.0)
        @test all(vec(sum(d.qcarb, dims = 1)) .<= d.co2 .* (1 + 1e-9))
        # a kg is not money, so the account does not follow the monetary scale
        @test sum(load_data(datadir("exio3_klems"); scale = 1e3).qcarb) ≈ sum(d.qcarb)
        # a cut cell has no leg to price, so it carries no content
        dc = load_data(datadir("exio3_klems"); flow_cutoff = 1e-4)
        @test all(iszero, dc.qcarb[dc.Z0 .<= 0])
        of = ModelOptions(trade = :mrio, production = :klems, carbon = :tax,
                          carbon_levy = :fuel)
        @test sum(carbon_out(d, of)) + sum(d.qcarb) ≈ sum(d.co2)
        @test all(carbon_out(d, of) .>= -1e-9)
        og = ModelOptions(trade = :mrio, production = :klems, carbon = :tax,
                          carbon_levy = :fuel, carbon_basket = :ghg)
        @test all(carbon_out(d, og) .>= -1e-9)
        @test sum(carbon_out(d, og)) + sum(d.qcarb) ≈ sum(carbon_base(d, og))

        cells = [(i, j) for j in 1:n, i in 1:n if ccarb[i, j] > 0]
        tval(v) = v isa Real ? Float64(v) : value(v)
        legs(mm, i, j) = [N for N in MPSGE.netputs(mm.m[:Y][S[j]], mm.m[:PD][S[i]])
                          if N isa MPSGE.Input]
        legq(mm, i, j) = sum(value(compensated_demand(N; depth = 0))
                             for N in legs(mm, i, j); init = 0.0) * value(mm.m[:Y][S[j]])
        # receipts as MPSGE forms them: the leg's own rate on the leg's own value
        legrev(mm, i, j) = sum(tval(MPSGE.tax(t)) for N in legs(mm, i, j)
                               for t in MPSGE.taxes(N); init = 0.0) *
                           legq(mm, i, j) * value(mm.m[:PD][S[i]])
        mf = build(d, of)
        # a levied cell carries a tax whatever nest its label puts the leg in
        @test all(!isempty(legs(mf, i, j)) for (i, j) in cells)
        @test all(!isempty(MPSGE.taxes(N)) for (i, j) in cells for N in legs(mf, i, j))
        pco = 1e-7                             # EUR 100 per tonne, in M.EUR per kg
        path = (s, t) -> t >= 2 ? pco : 0.0
        r1 = run_dynamics(mf, dynoff(n_periods = 2))
        @test all(isapprox.(r1.agg.gdp, 1.0; atol = 1e-6))
        @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
        reset_model!(mf)
        run_dynamics(mf, dynoff(n_periods = 3, carbon_price = path))
        # prices have moved, so a rate on the purchase value would not give pco back
        @test maximum(abs(value(mf.m[:PD][S[i]]) - 1) for (i, j) in cells) > 1e-4
        @test all(isapprox(legrev(mf, i, j) / (ccarb[i, j] * legq(mf, i, j)), pco;
                           rtol = 1e-9) for (i, j) in cells)
        tyrev = sum(value(mf.m[:ty][S[j]]) * value(mf.m[:PD][S[j]]) * d.x0[j] *
                    value(mf.m[:Y][S[j]]) for j in 1:n)
        outrev = sum(value(mf.m[:CTAX][S[j]]) * d.x0[j] *
                     value(mf.m[:Y][S[j]]) for j in 1:n)
        fuelrev = sum(legrev(mf, i, j) for (i, j) in cells)
        @test fuelrev > 0
        @test value(mf.m[:GOVT]) ≈ value(mf.m[:GDEF]) + tyrev + outrev + fuelrev +
              sum(d.tc0[ri] * value(mf.m[:CBUD][Rg[ri]]) for ri in eachindex(Rg)) rtol = 1e-8

        # carbon_revenue = :household pays the fuel receipts to the buyer's household
        mh = build(d, ModelOptions(trade = :mrio, production = :klems, carbon = :tax,
                                   carbon_levy = :fuel, carbon_revenue = :household))
        hpay = [(MPSGE.tax_agent(t), mh.m[:HH][Rg[d.region_of[j]]])
                for (i, j) in cells for N in legs(mh, i, j) for t in MPSGE.taxes(N)]
        @test !isempty(hpay) && all(a == h for (a, h) in hpay)

        # the technique effect: the energy nest's elasticity is what moves the fuel share
        gas = findfirst(==("RegionA:Natural gas"), S)
        el = findfirst(==("RegionA:Production of electricity"), S)
        jg = argmax([min(d.Z0[gas, j], d.Z0[el, j]) for j in 1:n])
        # the CES quantity index of the flat origin nest holding the leg, one at the base
        function composite(mm, i, j)
            nd = only(unique(MPSGE.parent(N)[1] for N in legs(mm, i, j)))
            occursin(r"^arm\d+$", string(MPSGE.name(nd))) ||
                return legq(mm, i, j) / sum(value(MPSGE.base_quantity(N)) for N in legs(mm, i, j))
            kids = MPSGE.children(nd)
            th = [value(MPSGE.quantity(c)) for c in kids] ./ value(MPSGE.quantity(nd))
            q = [value(compensated_demand(c; depth = 0)) / value(MPSGE.base_quantity(c))
                 for c in kids]
            s = value(MPSGE.elasticity(nd)); ρ = (s - 1) / s
            return (s == 1 ? prod(q .^ th) : sum(th .* q .^ ρ)^(1 / ρ)) * value(mm.m[:Y][S[j]])
        end
        function moved(o)
            mm = build(d, o)
            run_dynamics(mm, dynoff(n_periods = 3, carbon_price = path))
            return composite(mm, gas, jg) / composite(mm, el, jg) - 1, mm
        end
        fo = (trade = :mrio, carbon = :tax, carbon_levy = :fuel, armington_nesting = :flat)
        # the sign is undetermined: electricity's own price rises with its fuel bill too
        @test abs(first(moved(ModelOptions(; fo..., production = :klems, sigma_e = 0.8)))) > 1e-3
        @test abs(first(moved(ModelOptions(; fo..., production = :klems, sigma_e = 0.0)))) < 1e-9
        # Leontief still prices the carbon, it just cannot move the ratio
        gap, ml = moved(ModelOptions(; fo..., production = :leontief))
        @test abs(gap) < 1e-9
        @test sum(legrev(ml, i, j) for (i, j) in cells) > 0

        # a cap met by substitution as well as by scale costs less contraction
        cap0 = sum(d.co2)
        capf = t -> t >= 2 ? 0.97 * cap0 : cap0
        function capped(o)
            r = run_dynamics(build(d, o), dynoff(n_periods = 3, ets_cap = capf))
            return r.agg.gdp[3], sum(r.sectoral[r.sectoral.period .== 3, :co2])
        end
        gout, eout = capped(ModelOptions(trade = :mrio, production = :klems,
                                         carbon = :ets))
        gfuel, efuel = capped(ModelOptions(trade = :mrio, production = :klems,
                                           carbon = :ets, carbon_levy = :fuel))
        gaux, eaux = capped(ModelOptions(trade = :mrio, production = :klems,
            carbon = :ets, carbon_levy = :fuel, ets_clearing = :auxiliary))
        @test all(e <= 0.97 * cap0 * (1 + 2e-4) for e in (eout, efuel, eaux))
        @test all(g > gout - 1e-6 for g in (gfuel, gaux))    # a margin never costs more

        # the extended frame closes the footprint on the territorial total, fuel legs and all
        reset_model!(mf)
        rex = run_dynamics(mf, dynoff(n_periods = 2, report_detail = :extended,
                                      carbon_price = path))
        gapx(t) = (rt = rex.regional[rex.regional.period .== t, :];
                   sum(rt.co2_footprint) / sum(rt.co2) - 1)
        @test abs(gapx(1)) < 1e-10 && abs(gapx(2)) < 1e-10

        @test !_same_opts(ModelOptions(trade = :mrio, carbon = :tax),
                          ModelOptions(trade = :mrio, carbon = :tax, carbon_levy = :fuel))
        @test_throws r"carries no qcarb columns" build(load_data(datadir("prod_tiny_ext")),
            ModelOptions(carbon = :tax, carbon_levy = :fuel))
        @test_throws Refusal build(d, ModelOptions(trade = :mrio,
            carbon_levy = :fuel))                        # no instrument to price with
        @test_throws Refusal build(d, ModelOptions(trade = :mrio, carbon = :tax,
            carbon_levy = :nope))
        @test_throws Refusal build(d, ModelOptions(trade = :mrio,
            production = :klems, carbon = :tax, carbon_levy = :fuel,
            armington = :region))
    end
end

hasfixture("prod_tiny_ext") && @testset "the measurements' copies run the benchmark regime of period one" begin
    de = load_data(datadir("prod_tiny_ext"))
    oe = ModelOptions(carbon = :ets)
    me = build(de, oe)
    E0 = sum(carbon_out(de, oe))
    dy = DynOptions(n_periods = 40, report_detail = :extended, debt_feedback = :path,
                    ets_cap = t -> t >= 3 ? 0.9 * E0 : 10 * E0)
    # the cap's step after period one enters no copy; kept, it moves the returns
    mb = _measurements(me, dy)
    @test mb.steer == _measurements(me, _with(dy; ets_cap = nothing)).steer
    @test _measurements(me, _with(dy; measurement_paths = :policies)).steer != mb.steer
    f, g = (r, t) -> 0.1, (r, t) -> 0.6
    k = _unshocked(DynOptions(ets_cap = t -> 1.0, tariff = (i, r, t) -> 0.1, ca_path = f,
                              debt_target = g))
    @test k[:ets_cap] === nothing && k[:tariff] === nothing
    @test k[:ca_path] === f && k[:debt_target] === g
    @test_throws r"measurement_paths sets whether" _check_options(oe,
        DynOptions(measurement_paths = :policies), de)
    @test_throws r"measurement_paths sets whether" _check_options(oe,
        _with(dy; ets_cap = nothing, measurement_paths = :policies), de)
    @test_throws r"unknown measurement_paths" _check_options(oe,
        _with(dy; measurement_paths = :scenario), de)
    # every gap within tolerance, the cap binding or not; at most 4.48e-12 of the stock, tenfold
    gr(y) = (dc = steered(build(de, oe), y); within(dc) && all(steer_miss(dc) .<= 4.5e-11))
    @test gr(dy)
    @test gr(_with(dy; ets_cap = t -> t >= 3 ? 0.99 * E0 : 10 * E0))
    @test gr(_with(dy; debt_interest = 0.02))
    # the cap lifting after period 6, and hovering at benchmark emissions under a moving shock
    @test gr(_with(dy; ets_cap = t -> 3 <= t <= 6 ? 0.9 * E0 : 10 * E0))
    @test gr(_with(dy; phil = (s, t) -> t >= 2 ? 1 + 0.02 * sin(1.3 * t) : 1.0,
                   ets_cap = t -> t >= 2 ? E0 : 10 * E0))
    # the steps clear from the price in force: a cap from k rising 2.5 per cent leads it to zero
    gn = national_budgets(de).g
    function permits(k, off)
        cap(t) = t >= k ? 0.9 * E0 * (1 + 0.025 * (t - k)) : 10 * E0
        y = DynOptions(; n_periods = k + 6, ets_cap = cap, phil = (s, t) -> t >= 3 ? 0.95 : 1.0,
                       debt_feedback = :path, debt0 = 0.05 * gn, debt_steer_offset = off)
        mm = build(de, oe)
        dc = _start_run(mm, y; measured = cached_measurement(mm, y))
        j = findfirst(>(0), dc.cbout)
        p, e, sl = Float64[], Float64[], Float64[]
        for t in 1:(k + 6)
            @test _period!(dc, t)
            push!(p, value(dc.M[:CTAX][dc.S[j]]) * dc.d.x0[j] / dc.cbout[j])
            push!(e, dc.emis() / cap(t))
            push!(sl, dc.etsslope[])
        end
        # each period's band, ETS_RTOL·cap over the slope of the period's last clearing
        return p, e, dc.stat.solves, ETS_RTOL .* cap.(1:(k + 6)) ./ abs.(sl)
    end
    for k in (8, 12)
        (ps, es, ns, ws), (pn, en, _, wn) = permits(k, :in_period), permits(k, :none)
        # binding four periods in both
        b = k:(k + 3)
        @test findall(>(0), ps) == findall(>(0), pn) == collect(b)
        # the steer moves the state, so the pair is bounded by both bands; 0.925 at k = 12, t = 14
        @test issorted(ps[b]; rev = true) && all(abs.(ps[b] .- pn[b]) .<= ws[b] .+ wn[b])
        @test all(abs.(es[b] .- 1) .<= ETS_RTOL) && all(es[(k + 4):end] .< 1)
        @test all(ns[b] .<= 11)
    end
    # a solve that fails within the clearing puts back the last price that solved, zero here
    dc = _start_run(build(de, oe), DynOptions(n_periods = 2, ets_cap = t -> 0.9 * E0))
    _period!(dc, 1)
    pp = _Carrier((; t = 2, ps = PeriodStat()))
    _drive_policy!(dc, pp)
    _period_update!(dc, 2)
    st = _solve_period!(dc, pp)
    set_attribute(jump_model(dc.M), "major_iteration_limit", 0)
    @test _clear_ets!(dc, pp, st, dc.etsp[]) == (ITERATION_LIMIT, 0.0)
    @test all(value(dc.M[:CTAX][s]) == 0 for s in dc.S)
end
