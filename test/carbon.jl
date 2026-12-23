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
    @test_throws RunStop run_dynamics(build(d, ruleopts(trade = :mrio, carbon = :tax,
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
    dt = load_data(datadir("small_one_region"))
    @test_throws Refusal build(dt, ModelOptions(carbon = :ets))  # no co2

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
    @test_logs((:warn,
                r"^tc_factor scales a zero consumer-tax take in RegionB, RegionA, RegionC, RoW,"),
               retax(d0; tc_factor = 1.3))
    da = retax(de; tc_factor = 1.02, tc_form = :additive)
    cb = [sum(de.cons0[:, r]) + de.m_c0[r] for r in 1:Re]
    # the rate is tax-inclusive, so the take it implies puts it back on the gross column
    @test da.tc0 ≈ de.tc0 .+ 0.02
    @test all(isapprox.(da.tc0, da.ctax0 ./ (cb .+ da.ctax0)))
    @test_throws Refusal retax(de; tc_factor = 2.0, tc_form = :additive)
    @test_throws Refusal retax(de; tc_factor = [1.0, 1.3])
    mc = run_montecarlo(dt, ModelOptions(),
        dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0),
        MCSpec(tax = rng -> (ty = 0.4 + 1.0 * rand(rng), tc = [1.02]),
               tc_form = :additive), 3)
    @test mc.n_ok == 3
    @test length(unique(round.(mc.draws[:gdp][:, 2], digits = 12))) > 1
    # the transfer form is refused where it reads nothing
    @test_throws unknown_value(:tax_floor, :nope) retax(dt; tax_floor = :nope)
    @test_throws r"carries none" retax(dt; ty_factor = 0.5, tax_floor = :scaled)
    @test_throws r"draws no tax" run_montecarlo(dt, ModelOptions(), dynoff(n_periods = 2),
        MCSpec(tax_floor = :scaled), 1)
    @test_throws r"carries none" run_montecarlo(dt, ModelOptions(), dynoff(n_periods = 2),
        MCSpec(tax = rng -> (ty = 0.5,), tax_floor = :scaled), 1)
    @test_throws unknown_value(:tax_floor, :nope) run_montecarlo(dt, ModelOptions(),
        dynoff(n_periods = 2), MCSpec(tax = rng -> (ty = 0.5,), tax_floor = :nope), 1)
    @test_throws Refusal("unknown tc_form :flat; pick from :scale, :additive") run_montecarlo(
        dt, ModelOptions(), dynoff(n_periods = 2), MCSpec(tc_form = :flat), 1)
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
    @test_throws Refusal build(load_data(datadir("small_one_region")),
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
    @test isapprox(run_dynamics(build(de, ModelOptions(; cbase..., carbon_hh = true)),
        dynoff(n_periods = 3, carbon_price_hh = (r, t) -> t >= 2 ? ph : 0.0)).agg.co2[end],
        3.596519363853594e13; rtol = 1e-6)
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
    # example_small's goods mix fuel with other products
    dp = load_data(datadir("example_small"))
    @test_logs (:warn, r"^household_emissions = :fuel: fuel is under half") build(dp,
        ModelOptions(trade = :mrio, household_emissions = :fuel))
    @test (@test_logs((:warn,
                       r"^household_emissions = :auto: .* in RegionA, RegionB, RoW, so"),
                      resolve_options(dp, ModelOptions(trade = :mrio)))).household_emissions ===
          :consumption
    # one region at fuel alone leaves :auto on consumption, naming only the others
    fs = copy(dp.cons_fuel_sh); fs[:, findfirst(==("RegionB"), dp.regions)] .= 1.0
    @test (@test_logs((:warn,
                       r"^household_emissions = :auto: .* in RegionA, RoW, so"),
                      resolve_options(_with(dp; cons_fuel_sh = fs),
                                      ModelOptions(trade = :mrio)))).household_emissions ===
          :consumption
    dx = load_data(datadir("small_open"))
    @test (@test_logs((:warn,
                       r"^household_emissions = :auto: this dataset carries no household CO2 by row"),
                      resolve_options(dx, ModelOptions()))).household_emissions === :consumption
    @test_throws r"carries none by row" build(dx, ModelOptions(household_emissions = :fuel))
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        household_emissions = :nope))

    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        carbon_hh = true))                           # no carbon price to charge
    @test_throws Refusal build(load_data(datadir("small_one_region")),
        ModelOptions(carbon = :tax, carbon_hh = true))       # no co2_hh
    @test_throws Refusal run_dynamics(build(de, ModelOptions(trade = :mrio,
        carbon = :tax)), dynoff(n_periods = 2, carbon_price_hh = (r, t) -> 0.1))
    # rebated, the cap's permit price still reaches the household's fuel
    mr = build(de, ModelOptions(trade = :mrio, carbon = :ets, carbon_hh = true,
                                carbon_revenue = :household, household_emissions = :fuel))
    @test haskey(MPSGE.object_dict(mr.m), :CHHP)
    # the rebate wash on the consumption base is refused at build; on the fuel base it runs
    @test_throws r"^carbon_hh with carbon_revenue = :household returns the household's levy" build(
        de, ModelOptions(trade = :mrio, carbon = :tax, carbon_hh = true,
                         carbon_revenue = :household, household_emissions = :consumption))
    hp = 0.02 * sum(de.cons0[:, 1]) / de.co2_hh[1]
    rf = run_dynamics(build(de, ModelOptions(trade = :mrio, carbon = :tax, carbon_hh = true,
                                             carbon_revenue = :household,
                                             household_emissions = :fuel)),
                      dynoff(n_periods = 2, carbon_price_hh = (r, t) -> t >= 2 ? hp : 0.0))
    @test nrow(rf.agg) == 2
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
    @test build(de, ModelOptions(trade = :mrio, carbon = :ets, ets_clearing = :auxiliary,
                                 carbon_hh = true, household_emissions = :fuel)) isa MacroModel
    @test_throws r"^ets_clearing = :auxiliary clears the cap by a row" build(de, ModelOptions(
        trade = :mrio, carbon = :ets, ets_clearing = :auxiliary, carbon_hh = true,
        household_emissions = :consumption))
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
    dl = les_data(datadir("example_small"))
    rl = run_dynamics(build(dl, ModelOptions(trade = :mrio, les = true)), shk(dl))
    @test abs(gap(rl, 2)) < 1e-12
    l1 = rl.regional[rl.regional.period .== 1, :]
    @test maximum(abs.(l1.co2_footprint .- l1.co2)) > 0.01 * sum(l1.co2) / length(dl.regions)
    # destination varieties transform output, so the basis is the buyers' variety sums
    rc = run_dynamics(build(dl, ModelOptions(trade = :mrio, public_agents = :regional,
                                             export_transform = :cet)), shk(dl))
    @test abs(gap(rc, 2)) < 1e-12
end
@testset "consumption-based emissions on the external path" begin
    shk(d) = (sj = d.sectors[argmax(d.x0)];
              dynoff(n_periods = 2, report_detail = :extended,
                     phil = (s, t) -> s == sj && t >= 2 ? 0.9 : 1.0))
    gap(res, t) = (rt = res.regional[res.regional.period .== t, :];
                   sum(rt.co2_footprint) / sum(rt.co2) - 1)
    # external path: the territorial gap is the embodied-export leg
    dx = load_data(datadir("small_open"))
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
    mc = test_warns(() -> build(dx, ModelOptions(; om..., carbon_import_content = Dict(sm => cm))),
                    r"^carbon_levy = :fuel prices \S+ of benchmark emissions on the fuel legs;",
                    (:info, r"^no fuel account for "); allow = AUTO_EMISSIONS,
                    min_level = Test.Logging.Info)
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
    for ps in (["zz" => cm, "nope" => cm], ["nope" => cm, "zz" => cm])
        @test_throws Refusal("carbon_import_content sector nope not in data") build(dx,
            ModelOptions(; om..., carbon_import_content = Dict(ps)))
    end
    @test_throws Refusal build(dx, ModelOptions(public_agents = :regional, carbon = :tax,
        carbon_levy = :fuel, carbon_import_content = Dict(sm => cm)))
    @test_throws Refusal build(dx, ModelOptions(public_agents = :regional, esub_imp = 2.0,
        carbon = :tax, carbon_import_content = Dict(sm => cm)))
    # the pooled national agents' import content moves no domestic emissions between regions
    fp_r(dd) = (mn = build(dd, ModelOptions(national_allocation = :quantity));
                run_dynamics(mn, shk(dd));
                emissions_footprint(mn).fr)
    dsw = load_data(datadir("small_open"))
    dsw.m_g0 .= reverse(dsw.m_g0); dsw.m_i0 .= reverse(dsw.m_i0)
    dsw.m_n0 .= reverse(dsw.m_n0)
    f0, f1 = fp_r(dx), fp_r(dsw)
    @test maximum(abs.(f0 .- f1)) < 1e-9 * sum(f0)
end

@testset "fuel-side carbon levy" begin
    d = load_data(datadir("example_big"))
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
    # the ungrouped table too: a row's buyers in one region share its content
    dg = load_data(datadir("big_ungrouped"); flow_cutoff = 1e-4)
    isfree(j) = sum(dg.qcarb[:, j]) < dg.co2[j] * (1 - 1e-9)
    nfree = count(isfree, eachindex(dg.sectors))
    @test nfree > length(dg.sectors) ÷ 2
    fc = fuel_content(dg)
    @test any(count(j -> dg.region_of[j] == r && fc[i, j] > 0 && isfree(j),
                    eachindex(dg.sectors)) >= 2
              for i in eachindex(dg.sectors), r in eachindex(dg.regions))
    @test uniform(dg, fc)
    @test all(iszero, d.hhco2[.!d.emask, :])
    @test all(>(0), vec(sum(d.hhco2[d.emask, :], dims = 1)))
    @test all(==(1.0), hh_fuel_share(dg)) && all(==(1.0), hh_fuel_share(d))
    # household content pools a good's origins
    hc = hh_content(dg)
    for f in ("Coal", "Coke"), r in eachindex(dg.regions)
        p = [i for (i, s) in enumerate(dg.sectors)
             if startswith(last(split(s, ":"; limit = 2)), f) && dg.cons0[i, r] > 0]
        k(i) = dg.hhco2[i, r] / dg.cons0[i, r]
        @test length(p) > 1 && all(isapprox(hc[i, r], hc[p[1], r]; rtol = 1e-9) for i in p) &&
              !all(isapprox(k(i), k(p[1]); rtol = 1e-9) for i in p)
    end
    # the fit meets the column margin, so coverage is the placeable share of the measure
    cover(dd, r) = (m = dd.region_of .== findfirst(==(r), dd.regions);
                    sum(dd.qcarb[:, m]) / sum(dd.co2[m]))
    @test all(0.3 < cover(d, r) < 1.0 for r in ("RegionA", "RegionB"))
    # a region whose publishing members buy under half its fuel stays on the output basis
    @test all(iszero(cover(d, r)) for r in ("RegionC", "RoW"))
    # the floor is the loader's: at zero RoW carries its publishing members' rate, RegionC has none
    dv = load_data(datadir("example_big"); fuel_coverage = 0.0)
    @test cover(dv, "RoW") > 0.5 && iszero(cover(dv, "RegionC"))
    cols(dd, r) = dd.qcarb[:, dd.region_of .== findfirst(==(r), dd.regions)]
    @test all(cols(dv, r) ≈ cols(d, r) for r in ("RegionB", "RegionA"))
    @test_throws Refusal load_data(datadir("example_big"); fuel_coverage = 2.0)
    @test all(vec(sum(d.qcarb, dims = 1)) .<= d.co2 .* (1 + 1e-9))
    # a kg is not money, so the account does not follow the monetary scale (10 folds no cell)
    @test sum(load_data(datadir("example_big"); scale = 10).qcarb) ≈ sum(d.qcarb)
    # a cut cell has no leg to price, so it carries no content
    dc = load_data(datadir("example_big"); flow_cutoff = 1e-4)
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
    el = findfirst(==("RegionA:Coke oven and petroleum refinery"), S)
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
    # sign undetermined
    @test abs(first(moved(ModelOptions(; fo..., production = :klems, sigma_e = 0.8)))) > 1e-3
    @test abs(first(moved(ModelOptions(; fo..., production = :klems, sigma_e = 0.0)))) < 1e-9
    # Leontief still prices the carbon, it just cannot move the ratio
    gap, ml = test_warns(() -> moved(ModelOptions(; fo..., production = :leontief)),
                         r"^carbon_levy = :fuel with production = leontief prices the fuel of an essential leg",
                         r"^carbon_levy = :fuel prices \S+ of benchmark emissions on the fuel legs;")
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
    @test_throws r"carries no qcarb columns" build(load_data(datadir("small_open")),
        ModelOptions(carbon = :tax, carbon_levy = :fuel))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        carbon_levy = :fuel))                        # no instrument to price with
    @test_throws Refusal build(d, ModelOptions(trade = :mrio, carbon = :tax,
        carbon_levy = :nope))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        production = :klems, carbon = :tax, carbon_levy = :fuel,
        armington = :region))
end

@testset "the measurements' copies run the benchmark regime of period one" begin
    de = load_data(datadir("small_open"))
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
    @test_throws unknown_value(:measurement_paths, :scenario) _check_options(oe,
        _with(dy; measurement_paths = :scenario), de)
    # every gap within tolerance, the cap binding or not
    gr(y) = (dc = steered(build(de, oe), y); within(dc) && all(steer_miss(dc) .<= 2.6e-11))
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

@testset "the secant's tolerance: default bit for bit, tight to the floor, differentiable" begin
    ds = load_data(datadir("example_small"))
    E = sum(ds.co2)
    T = 4
    cap = t -> t >= 2 ? E * (0.97 - 0.01 * (t - 2)) : 2E
    ms = build(ds, ModelOptions(carbon = :ets))
    ma = build(ds, ModelOptions(carbon = :ets, ets_clearing = :auxiliary))
    # the run's frames, each period's gap in the recorded state and its permit price per kg
    function ets_run(m0, dyn; measured = nothing)
        mm = deepcopy(m0)
        dc = _start_run(mm, dyn; measured)
        g, p = Float64[], Float64[]
        for t in 1:dyn.n_periods
            @test _period!(dc, t)
            push!(g, (dc.emis() - dyn.ets_cap(t)) / dyn.ets_cap(t))
            push!(p, mm.opts.ets_clearing === :auxiliary ? value(dc.M[:ETSP]) / dc.etsnrm :
                     dc.etsp[])
        end
        return _frames(dc), g, p
    end
    same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))
    dy(; kw...) = dynoff(; n_periods = T, ets_cap = cap,
                         phil = (s, t) -> t >= 3 ? 1.02 : 1.0, kw...)
    # the default is the stated tolerance, bit for bit
    f0, g0, p0 = ets_run(ms, dy())
    @test same(f0, first(ets_run(ms, dy(ets_rtol = ETS_RTOL))))
    @test all(abs.(g0[2:T]) .<= ETS_RTOL) && maximum(abs.(g0[2:T])) > 1e-6
    @test _ets_budget(ETS_RTOL) == ETS_MAX_ITER && _ets_budget(1e-3) == ETS_MAX_ITER
    @test _ets_budget(ETS_RTOL_FIT) == ETS_MAX_ITER + ETS_STALL_STEPS + 3
    # tight: each capped period to the tolerance, reported on the status frame
    ff, gf, pf = ets_run(ms, dy(ets_rtol = ETS_RTOL_FIT))
    @test all(abs.(gf[2:T]) .<= ETS_RTOL_FIT)
    @test all(ff.status.ets_resid[2:T] .<= ETS_RTOL_FIT)
    @test all(ff.status.ets_iters[2:T] .<= _ets_budget(ETS_RTOL_FIT))
    # against the auxiliary's exact cap: 1.5e-11 at the fit tolerance, 1.8e-3 at the default
    fa, _, pa = ets_run(ma, dy())
    gap(f) = max(maximum(abs.(f.agg.gdp .- fa.agg.gdp)),
                 maximum(abs.(f.sectoral.output .- fa.sectoral.output)))
    @test gap(ff) < 1e-9 && maximum(abs.(pf[2:T] ./ pa[2:T] .- 1)) < 1e-9
    @test gap(f0) > 1e-5 && maximum(abs.(p0[2:T] ./ pa[2:T] .- 1)) > 1e-4
    # finite-difference slopes of outputs normalised to one, on the cap level and on phil
    j = argmax(ds.x0)
    ne = length(ds.sectors)
    function outs(mm, tol, hc, hp)
        y = dy(; ets_cap = t -> cap(t) * (t >= 2 ? 1 + hc : 1.0),
               phil = (s, t) -> t >= 2 ? (t >= 3 ? 1.02 : 1.0) * (1 + hp) : 1.0,
               (mm === ma ? (;) : (ets_rtol = tol,))...)
        f, _, p = ets_run(mm, y)
        return [f.agg.gdp[2:T]; f.sectoral.output[ne .* (1:(T - 1)) .+ j];
                f.agg.co2[2:T] ./ E; p[2:T]]
    end
    h = 1e-4
    function slopes(mm, tol, drv)
        o(x) = outs(mm, tol, drv === :cap ? x : 0.0, drv === :phil ? x : 0.0)
        b, u, l = o(0.0), o(h), o(-h)
        sc = [ones(3(T - 1)); b[(3(T - 1) + 1):end]]   # the price over its own level
        return (u .- b) ./ h ./ sc, (u .- l) ./ (2h) ./ sc
    end
    for drv in (:cap, :phil)
        fwa, cea = slopes(ma, 0.0, drv)
        fwf, cef = slopes(ms, ETS_RTOL_FIT, drv)
        fwd, ced = slopes(ms, ETS_RTOL, drv)
        # measured at most 2e-8, on the price; the default misses by 3e-3 to 0.2
        @test maximum(abs.(fwf .- fwa)) < 1e-7 && maximum(abs.(cef .- cea)) < 1e-7
        @test maximum(abs.(fwd .- fwa)) > 1e-4 && maximum(abs.(ced .- cea)) > 1e-4
    end
    # below the solves' noise floor, some 2e-14 here, the best price stands and the run warns once
    fl = test_warns(() -> first(ets_run(ms, dy(ets_rtol = 1e-16))),
        r"^period 2: the ETS cap priced by the secant to the solves' noise floor is met only to \S+ in the run, above ets_rtol = 1\.0e-16; build with ets_clearing = :auxiliary, or raise ets_rtol to \S+$")
    @test all(fl.status.ets_resid[2:T] .< 1e-13)
    @test all(fl.status.ets_iters[2:T] .<= _ets_budget(1e-16))
    # a slack cap leaves the price at zero; a cap lifted puts it back to zero
    cl = t -> 2 <= t <= 3 ? 0.97E : 2E
    fs, gs, ps = ets_run(ms, dy(ets_cap = cl, ets_rtol = ETS_RTOL_FIT, n_periods = 5))
    @test all(abs.(gs[2:3]) .<= ETS_RTOL_FIT) && all(ps[2:3] .> 0)
    @test ps[1] == ps[4] == ps[5] == 0 && all(gs[[1, 4, 5]] .< 0)
    @test fs.status.ets_iters[4:5] == [0, 0]
    # the gap is recorded at a zero price too: the excess over the cap, none here
    @test fs.status.ets_resid[4:5] == [0.0, 0.0]
    @test all(ps[4:5] .== 0)
    # a closure's re-solves are cleared again at any tolerance; they drifted 1.1e-3 to 2.8e-3
    mp = build(ds, ModelOptions(carbon = :ets, fiscal = :balanced, fiscal_instrument = :payroll,
                                payroll_tax = 0.2))
    for tol in (ETS_RTOL, ETS_RTOL_FIT)
        fp, gp, _ = ets_run(mp, dy(ets_rtol = tol))
        @test all(abs.(gp[2:T]) .<= tol) &&
              isapprox(fp.status.ets_resid[2:T], abs.(gp[2:T]); rtol = 1e-9)
    end
    # the debt steer's held re-solves, each from the price in force
    dx = load_data(datadir("small_open"))
    oe = ModelOptions(carbon = :ets)
    E0 = sum(carbon_out(dx, oe))
    k = 8
    capo = t -> t >= k ? 0.9 * E0 * (1 + 0.025 * (t - k)) : 10 * E0
    yo = DynOptions(n_periods = k + 6, ets_cap = capo, phil = (s, t) -> t >= 3 ? 0.95 : 1.0,
                    debt_feedback = :path, debt0 = 0.05 * national_budgets(dx).g,
                    ets_rtol = ETS_RTOL_FIT)
    me = build(dx, oe)
    fo, go, po = ets_run(me, yo; measured = cached_measurement(me, yo))
    b = k:(k + 3)
    @test findall(>(0), po) == collect(b)
    @test all(abs.(go[b]) .<= ETS_RTOL_FIT) && all(fo.status.ets_resid[b] .<= ETS_RTOL_FIT)
    # the refusals, each with its fix
    rf(o, y) = (try
                    _check_options(o, y, dx)
                    ""
                catch e
                    e isa Refusal || rethrow()
                    sprint(showerror, e)
                end)
    yc = DynOptions(ets_cap = t -> E0)
    for v in (NaN, Inf, 0.0, -1e-6)
        @test occursin("and $v is none; give a positive number", rf(oe, _with(yc; ets_rtol = v)))
    end
    @test occursin("beyond ETS_WARN_RTOL = $ETS_WARN_RTOL, the gap at which the run warns that the \
        cap is missed; give at most that", rf(oe, _with(yc; ets_rtol = 2 * ETS_WARN_RTOL)))
    @test rf(oe, _with(yc; ets_rtol = ETS_WARN_RTOL)) == ""
    @test occursin("carbon = tax builds no permit price; drop it",
                   rf(ModelOptions(carbon = :tax), DynOptions(ets_rtol = ETS_RTOL_FIT)))
    @test occursin("ets_clearing = :auxiliary meets the cap inside the solve; drop it",
                   rf(ModelOptions(carbon = :ets, ets_clearing = :auxiliary),
                      _with(yc; ets_rtol = ETS_RTOL_FIT)))
    @test occursin("no ets_cap sets a cap to clear; drop it",
                   rf(oe, DynOptions(ets_rtol = ETS_RTOL_FIT)))
    # the measurements' copies drop the tolerance with the cap, and keep both under :policies
    @test _unshocked(_with(yc; ets_rtol = ETS_RTOL_FIT))[:ets_rtol] == ETS_RTOL
    @test _unshocked(_with(yc; ets_rtol = ETS_RTOL_FIT,
                           measurement_paths = :policies))[:ets_rtol] == ETS_RTOL_FIT
end

@testset "the cap is cleared again at the fit tolerance after the lifted lags' re-solves" begin
    d = load_data(datadir("example_small"))
    E0 = sum(d.co2)
    lc = phillips_nominal()
    lc.floor_lag = :lifted
    mm = build(d, ModelOptions(carbon = :ets, labour = lc, ur_floor = 0.045))
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> 2 <= t <= 3 ? -0.3 : 0.0,
                ets_cap = t -> t >= 2 ? 0.97 * E0 : 2 * E0, ets_rtol = ETS_RTOL_FIT)
    dc = _start_run(mm, dy)
    @test _period!(dc, 1)
    pp = _Carrier((; t = 2, ps = PeriodStat()))
    st = _period_solve!(dc, pp)
    @test _solved(st) && _ets_resid(dc, 2) <= ETS_RTOL_FIT
    # the state left off the cap, 4.2e-9, as a re-solve that moves it leaves it
    foreach(s -> set_value!(dc.M[:CTAX][s], value(dc.M[:CTAX][s]) * (1 + 1e-6)), dc.S)
    @test _solved(_solve!(dc.M, pp.ps)) && _ets_resid(dc, 2) > 1e-9
    # the floors bind, so the lags are lifted and the restored period cleared again: 7.9e-13
    @test _lifted_lags(dc, pp) !== nothing
    @test _ets_resid(dc, 2) <= ETS_RTOL_FIT
    # a payroll closure's steps undo 0.31 of each held clearing of a 30% cut
    yp = dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 0.7 * E0 : 2 * E0, ets_rtol = ETS_RTOL_FIT,
                phil = (s, t) -> t >= 3 ? 1.02 : 1.0)
    mp = build(d, ModelOptions(carbon = :ets, fiscal = :balanced, fiscal_instrument = :payroll,
                               payroll_tax = 0.2))
    # the secant through both meets it to 1.8e-16 in 79 solves; 12 held passes left 7.0e-8 in 153
    rp = run_dynamics(mp, yp)
    @test rp.status.ets_resid[2] <= ETS_RTOL_FIT && rp.status.solves[2] <= 80
    # period 3 steps from the price in force and its solution; a cold start stopped on SLOW_PROGRESS
    @test nrow(rp.agg) == 3 && rp.status.ets_resid[3] <= ETS_RTOL_FIT
    # runs that share a report warn once between them, naming the run
    tok = Ref(false)
    c1, c2 = (_start_run(deepcopy(mm), dy; role = :copy, report = tok) for _ in 1:2)
    @test c1.etswarn === c2.etswarn && _start_run(deepcopy(mm), dy).etswarn !== c1.etswarn
    test_warns(() -> (_ets_miss(c1, pp, "probed", 1e-9); _ets_miss(c2, pp, "probed", 1e-9)),
        r"^period 2: the ETS cap probed is met only to 1\.0e-9 in a measurement copy, above ets_rtol = 1\.0e-12; build with ets_clearing = :auxiliary, or raise ets_rtol to 1\.0e-9 where no fit differentiates the run, which refuses it above ETS_RTOL_FIT = \S+$")
    # where the build has no cap row, the advice is the tolerance alone
    @test _ets_advice(ModelOptions(carbon = :ets, carbon_hh = true), 1e-13) ==
          "raise ets_rtol to 1.0e-13"
end

@testset "the benchmark replicates to the measured bound; a policy from period one runs" begin
    d = load_data(datadir("example_small"))
    o = ModelOptions(carbon = :tax)
    out1(r) = sum(r.sectoral[r.sectoral.period .== 1, :output] .* d.x0) / sum(d.x0)
    cp(t0) = DynOptions(n_periods = 2, carbon_price = (s, t) -> t >= t0 ? 1e-12 : 0.0)
    # unshocked, period one is the test: one solve, 2.2e-16 off at most over 36 builds
    r0 = run_dynamics(build(d, o), cp(2))
    @test r0.status.solves[1] == 1 && abs(out1(r0) - 1) <= REPLICATION_ATOL
    # a price of 1e-12 from period one moves its output by 2.26e-7: the benchmark is solved first
    r1 = run_dynamics(build(d, o), cp(1))
    @test r1.status.solves[1] == 2 && 2.2e-7 < 1 - out1(r1) < 2.3e-7 && nrow(r1.agg) == 2
    # CTAX moved to 1e-6 after the build leaves the benchmark 1.5e-9 off, shocked or not
    for t0 in (2, 1)
        mm = build(d, o)
        set_value!(mm.m[:CTAX][d.sectors[1]], 1e-6)
        e = try
            run_dynamics(mm, cp(t0))
        catch err
            err
        end
        m = match(r"^benchmark does not replicate: aggregate output (\S+)$", sprint(showerror, e))
        @test e isa RunStop && m !== nothing && 1e-9 < 1 - parse(Float64, m[1]) < 2e-9
    end
    # the price closes the g1 sectors in period one, their fuel unpriced; 1e-6 keeps them open
    e = try
        run_dynamics(build(d, o), DynOptions(n_periods = 2, carbon_price = (s, t) -> 1e-4))
    catch err
        err
    end
    @test e isa RunStop && e.msg == "period 1: the solve ends SLOW_PROGRESS where the rows of \
        PD[RegionA:g0], PD[RegionB:g0], PD[RoW:g5] do not evaluate, each at zero, so no \
        equilibrium stands there; " *
        "Y[RegionA:g1], Y[RegionB:g1], which buy them, close: their costs exceed their prices \
        at any scale even with them free, so their price falls to zero, where a closed " *
        "activity's demand is undefined; lower carbon_price in period 1 of RegionA:g1, 0.0001 \
        against 0.0 at the benchmark and of RegionB:g1, 0.0001 against 0.0 at the benchmark, " *
        "so that they stay open; the drivers move period one off the benchmark, which replicates"
    @test all(==("LOCALLY_SOLVED"), run_dynamics(build(d, o), DynOptions(n_periods = 2,
        carbon_price = (s, t) -> 1e-6)).status.status)
    # a duty on the build is a shock too: the benchmark is solved without it, then period one
    to = ModelOptions(armington = :cell, tariff = Dict(("RegionB:g3", "RegionA") => 0.1),
                      deficit_closure = :realised)
    rt = run_dynamics(build(d, to), DynOptions(n_periods = 2))
    @test rt.status.solves[1] == 3 && 4.1e-5 < 1 - out1(rt) < 4.2e-5 && nrow(rt.agg) == 2
    # ty moved by 1e-6 after the build leaves the duty-free benchmark 1.5e-9 off
    mt = build(d, to)
    set_value!(mt.m[:ty][d.sectors[1]], value(mt.m[:ty][d.sectors[1]]) + 1e-6)
    e = try
        run_dynamics(mt, DynOptions(n_periods = 2))
    catch err
        err
    end
    m = match(r"^benchmark does not replicate: aggregate output (\S+)$", sprint(showerror, e))
    @test e isa RunStop && m !== nothing && 1e-9 < 1 - parse(Float64, m[1]) < 2e-9
    @test sprint(showerror, RunStop("x")) == sprint(showerror, ErrorException("x"))
end

# permit revenue by each region's share in the cap, and the household's carbon revenue
const PR_D = load_data(datadir("example_small"))
const PR_R, PR_S = PR_D.regions, PR_D.sectors
const PR_E = sum(PR_D.co2)
const PR_HHF = r"^household_emissions = :fuel: fuel is under half of the household's purchases"
const PR_REG = (public_agents = :regional,)
const PR_FUEL = (carbon_hh = true, household_emissions = :fuel)
# a household price of about two per cent of the first region's spending, a sector price
const PR_HP = 0.02 * sum(PR_D.cons0[:, 1]) / PR_D.co2_hh[1]
const PR_CP = 0.25 / maximum(PR_D.co2 ./ PR_D.x0)

"A build of the small table under `kw`, the household fuel notice asserted where it is on."
pr_build(; kw...) = get(kw, :household_emissions, :auto) === :fuel ?
    test_warns(() -> build(PR_D, ModelOptions(; kw...)), PR_HHF) :
    test_warns(() -> build(PR_D, ModelOptions(; kw...)); allow = AUTO_EMISSIONS)

"Three periods under a cap at `c` of benchmark CO2, the secant at 1e-10 where it clears."
pr_dyn(clr; c = 0.95, kw...) = dynoff(; n_periods = 3, sector_accounts = true,
                                      ets_cap = t -> c * PR_E,
                                      (clr === :secant ? (ets_rtol = 1e-10,) : (;))..., kw...)

"The run's context, each period's carbon receipts by region of agents `who`, and incomes."
function pr_steps(mm, dy; who = :GOVT)
    dc = _start_run(mm, dy)
    T, R = dy.n_periods, length(PR_R)
    rc, inc = zeros(T, R), zeros(T, R)
    # one government for the world has no receipts by region
    by = who === :HH || mm.opts.public_agents === :regional
    for t in 1:T
        @test _period!(dc, t)
        by && (rc[t, :] .= [carbon_receipts(mm.m, mm.m[who][r]) for r in PR_R])
        # a household's income in the solve less its budget and lever: its carbon revenue
        inc[t, :] .= [value(mm.m[:HH][r]) - _cbud(mm, r) - dc.hhlev(r) for r in PR_R]
    end
    return dc, rc, inc
end

"Each region's benchmark covered emissions, the households' with them where priced."
pr_cov(o) = [sum(carbon_base(PR_D, o)[sectors_in(PR_D, ri)]) +
             (o.carbon_hh ? hh_covered(PR_D, o)[ri] : 0.0) for ri in eachindex(PR_R)]

"The refusal or stop message of f, or the empty string."
pr_msg(f) = try
    f(); ""
catch e
    e isa Refusal || e isa RunStop || rethrow()
    e.msg
end

"Largest gap between two runs' frames, each column on its largest value."
pr_gap(a, b) = maximum(maximum(abs.(x[!, c] .- y[!, c])) / max(maximum(abs.(y[!, c])), 1.0)
                       for (x, y) in ((a.agg, b.agg), (a.regional, b.regional),
                                      (a.sectoral, b.sectoral))
                       for c in names(y) if eltype(y[!, c]) <: Float64)

@testset "permit revenue by the cap's shares, one cap: $clr, households $hh" for
        clr in (:auxiliary, :secant), hh in (false, true)
    o = (PR_REG..., carbon = :ets, ets_clearing = clr, permit_revenue = :cap_share,
         (hh ? PR_FUEL : (;))...)
    mm = pr_build(; o...)
    dc, rc, _ = pr_steps(mm, pr_dyn(clr))
    w = dc.permw.sec[1]
    cv = pr_cov(mm.opts)
    @test w ≈ cv ./ sum(cv) rtol = 1e-15
    @test all(x -> x === w, dc.permw.sec) && (hh ? all(x -> x === w, dc.permw.hh) :
                                                  all(isnothing, dc.permw.hh))
    tot = vec(sum(rc; dims = 2))
    @test tot[1] == 0 && all(tot[2:3] .> 0)
    # each government receives its share of every permit levy, each period
    @test maximum(abs.(rc .- tot .* w')) <= 1e-9 * maximum(tot)
    # the levies the run books: the sectors' and the households' fuel, which it pays by shares
    @test tot[3] ≈ dc.carbtax(1:length(PR_S)) + sum(dc.hlev, eachindex(PR_R)) rtol = 1e-9
    @test dc.permrecv() ≈ rc[3, :] rtol = 1e-9
    @test dc.carbsplit.(eachindex(PR_R)) ≈ rc[3, :] rtol = 1e-9
    hh && @test dc.emis() ≈ 0.95 * PR_E rtol = 1e-8
end

@testset "permit revenue by given shares, or to the households: $name" for (name, o, who) in (
        ("given shares", (PR_REG..., permit_shares = Dict(PR_R[1] => 0.5, PR_R[2] => 0.3,
                                                          PR_R[3] => 0.2)), :GOVT),
        ("given shares, normalised", (PR_REG..., permit_shares = Dict(PR_R[1] => 0.6,
                                                                      PR_R[3] => 0.4 + 5e-7)),
         :GOVT),
        ("households rebated", (carbon_revenue = :household,), :HH),
        ("households rebated, on their fuel", (carbon_revenue = :household, PR_FUEL...), :HH),
        ("households rebated, on their spending", (carbon_revenue = :household, carbon_hh = true,
                                                  household_emissions = :consumption), :HH),
        ("households rebated, regional governments", (PR_REG..., carbon_revenue = :household,
                                                      PR_FUEL...), :HH))
    mm = pr_build(; carbon = :ets, permit_revenue = :cap_share, o...)
    dc, rc, inc = pr_steps(mm, pr_dyn(:secant); who)
    w = dc.permw.sec[1]
    haskey(o, :permit_shares) &&
        @test w == [get(o.permit_shares, r, 0.0) for r in PR_R] ./ sum(values(o.permit_shares))
    haskey(o, :permit_shares) || @test w ≈ pr_cov(mm.opts) ./ sum(pr_cov(mm.opts)) rtol = 1e-15
    tot = vec(sum(rc; dims = 2))
    @test all(tot[2:3] .> 0)
    @test maximum(abs.(rc .- tot .* w')) <= 1e-9 * maximum(tot)
    if who === :HH
        # the households' revenue in the solve: their shares of the levies and the lump sums
        @test sum(dc.chh) > 0 || get(o, :household_emissions, :auto) !== :consumption
        @test maximum(abs.(inc[3, :] .- (tot[3] + sum(dc.chh)) .* w)) <= 1e-9 * tot[3]
        @test dc.hhcarb.(eachindex(PR_R)) ≈ inc[3, :] rtol = 1e-9
    end
end

@testset "shares as tax_incidence pools the levies: the levied run, both clearings" begin
    for clr in (:auxiliary, :secant)
        o = (PR_REG..., carbon = :ets, ets_clearing = clr)
        ml = pr_build(; o...)
        pb = public_budgets(PR_D, ml.opts)
        g = Dict(r => pb.g[ri] / sum(pb.g) for (ri, r) in enumerate(PR_R))
        mc = pr_build(; o..., permit_revenue = :cap_share, permit_shares = g)
        a, b = run_dynamics(ml, pr_dyn(clr)), run_dynamics(mc, pr_dyn(clr))
        @test pr_gap(b, a) <= 1e-9
    end
end

@testset "permit revenue by shares: refusals with their reasons" begin
    m(; kw...) = pr_msg(() -> build(PR_D, ModelOptions(; kw...)))
    cs = (carbon = :ets, permit_revenue = :cap_share)
    @test m(; carbon = :tax, permit_revenue = :cap_share) == "permit_revenue = :cap_share \
        divides the revenue of permits by each region's share in the cap, and carbon = :tax \
        sells none; a carbon " * "tax and the border duty keep their routing by tax_incidence; \
        set carbon = :ets"
    @test m(; cs...) == "permit_revenue = :cap_share pays each region's government its share \
        of the permit revenue, and public_agents = :national builds one government, which " *
        "receives it all; set public_agents = :regional, or carbon_revenue = :household to pay \
        the regions' households"
    @test m(; carbon = :ets, permit_shares = Dict(PR_R[1] => 1.0)) == "permit_shares divide the \
        permit revenue under permit_revenue = :cap_share, and :levied pays each levy where \
        tax_incidence routes it; drop them or set permit_revenue = :cap_share"
    @test m(; cs..., PR_REG..., permit_shares = Dict("Mars" => 1.0)) == "permit_shares: Mars is \
        not a region of the data"
    @test m(; cs..., PR_REG..., permit_shares = Dict(PR_R[1] => 1.5, PR_R[2] => -0.5)) ==
          "permit_shares gives $(PR_R[2]) the share -0.5; give a finite share at or above zero"
    @test m(; cs..., PR_REG..., permit_shares = Dict(PR_R[1] => NaN)) == "permit_shares gives \
        $(PR_R[1]) the share NaN; give a finite share at or above zero"
    @test m(; cs..., PR_REG..., permit_shares = Dict(PR_R[1] => 0.5, PR_R[2] => 0.4)) ==
          "permit_shares sum to 0.9; give shares summing to one within PERMIT_SHARE_TOL = \
          1.0e-6, which are then divided by their sum"
    @test m(; cs..., PR_REG..., permit_revenue = :pooled) ==
          "unknown permit_revenue :pooled; pick from :levied, :cap_share"
end

@testset "household levies newly built: check_growth balanced, $name" for (name, o, cl) in (
        ("tax fuel rebated", (carbon = :tax, carbon_revenue = :household), nothing),
        ("ets fuel rebated", (carbon = :ets, carbon_revenue = :household), :secant),
        ("government levied rebated", (carbon = :tax, carbon_revenue = :household,
                                       government_carbon = :levied), nothing),
        ("one cap row, households on fuel", (carbon = :ets,), :auxiliary))
    mm = pr_build(; o..., PR_FUEL..., baseline_scale = true,
                  (cl === nothing ? (;) : (ets_clearing = cl,))...)
    dy = cl === nothing ? dynoff(; n_periods = 4, carbon_price = (s, t) -> PR_CP,
                                 carbon_price_hh = (r, t) -> PR_HP) :
         dynoff(; n_periods = 4, ets_cap = t -> 0.95 * PR_E, ets_cap_index = :scale)
    c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = (FUNDS_NOTE,))
    @test c.ok === true && c.balanced && isempty(c.laws.law)
end

@testset "a household fuel levy rebated: priced, the household's revenue, $carbon" for
        carbon in (:tax, :ets)
    o = (carbon = carbon, carbon_revenue = :household, PR_FUEL...)
    tax = carbon === :tax
    dk(hp) = tax ? dynoff(; n_periods = 3, sector_accounts = true,
                          carbon_price = (s, t) -> t >= 2 ? PR_CP : 0.0,
                          carbon_price_hh = (r, t) -> t >= 2 ? hp : 0.0) : pr_dyn(:secant)
    mm = pr_build(; o...)
    if tax
        # at a zero household price the build is the rebate without the household's levy
        z = run_dynamics(mm, dk(0.0))
        n = run_dynamics(pr_build(; o..., carbon_hh = false), dk(0.0))
        @test pr_gap(z, n) <= 1e-10
        reset_model!(mm)
    end
    dc, rc, inc = pr_steps(mm, dk(PR_HP); who = :HH)
    @test all(dc.hhtax.(eachindex(PR_R)) .> 0)
    # each household receives its sectors' levy and its own, in the solve
    own = [dc.carbtax(sectors_in(PR_D, ri)) + dc.hlev(ri) for ri in eachindex(PR_R)]
    @test rc[3, :] ≈ own rtol = 1e-9
    @test maximum(abs.(inc[3, :] .- own)) <= 1e-9 * maximum(own)
    @test dc.hhcarb.(eachindex(PR_R)) ≈ own rtol = 1e-12
    tax || @test dc.emis() ≈ 0.95 * PR_E rtol = 1e-8
    if tax
        # the rebate leaves the price on the household's fuel, which it buys less of
        reset_model!(mm)
        z = run_dynamics(mm, dk(0.0))
        reset_model!(mm)
        p = run_dynamics(mm, dk(PR_HP))
        own3(r, ri) = (r.sectoral.period .== 3) .&
                      in.(r.sectoral.sector, Ref(PR_S[sectors_in(PR_D, ri)]))
        hk(r) = r.regional.co2[r.regional.period .== 3] .-
                [sum(r.sectoral.co2[own3(r, ri)]) for ri in eachindex(PR_R)]
        @test all(hk(p) .< hk(z))
    end
end

@testset "a household levy rebated on its spending: refused at build as a wash" begin
    @test pr_msg(() -> build(PR_D, ModelOptions(carbon = :tax, carbon_hh = true,
                                                carbon_revenue = :household,
                                                household_emissions = :consumption))) ==
          "carbon_hh with carbon_revenue = :household returns the household's levy to it, and on \
          household_emissions = :consumption the levy is a lump sum on emissions " * "that \
          follow total spending, so the rebate cancels it and no price or quantity moves; set \
          household_emissions = :fuel, where the household still turns from " * "priced fuel, \
          or carbon_revenue = :government"
end

@testset "the government's levy rebated: the household of its region receives it" begin
    o = (carbon = :tax, carbon_revenue = :household, PR_FUEL..., government_carbon = :levied)
    dk(hp) = dynoff(; n_periods = 3, sector_accounts = true,
                    carbon_price_hh = (r, t) -> t >= 2 ? hp : 0.0)
    mm = pr_build(; o...)
    z = run_dynamics(mm, dk(0.0))
    @test pr_gap(z, run_dynamics(pr_build(; o..., government_carbon = :allocated), dk(0.0))) <=
          1e-10
    reset_model!(mm)
    dc, rc, inc = pr_steps(mm, dk(PR_HP); who = :HH)
    gl = dc.govlev.(eachindex(PR_R))
    @test all(gl .> 0)
    own = [dc.hhtax(ri) + gl[ri] for ri in eachindex(PR_R)]
    @test rc[3, :] ≈ own rtol = 1e-9
    @test maximum(abs.(inc[3, :] .- own)) <= 1e-9 * maximum(own)
    @test dc.hhcarb.(eachindex(PR_R)) ≈ own rtol = 1e-12
end

@testset "one cap's row with the households on their fuel" begin
    o = (carbon = :ets, PR_FUEL...)
    ma = pr_build(; o..., ets_clearing = :auxiliary)
    # no cap: as without the households' term, to the solves' noise (2.3e-7 on welfare, stocks)
    @test pr_gap(run_dynamics(ma, dynoff(; n_periods = 3, sector_accounts = true)),
                 run_dynamics(pr_build(; o..., carbon_hh = false, ets_clearing = :auxiliary),
                              dynoff(; n_periods = 3, sector_accounts = true))) <= 1e-6
    reset_model!(ma)
    dc, _, _ = pr_steps(ma, pr_dyn(:auxiliary))
    @test dc.emis() ≈ 0.95 * PR_E rtol = 1e-8
    @test all(dc.hhtax.(eachindex(PR_R)) .> 0)
    # the household's fuel price is the cap row's permit price
    p = value(ma.m[:ETSP]) / dc.etsnrm
    @test all(dc.hhkgp(ri) == p for ri in eachindex(PR_R)) && p > 0
    reset_model!(ma)
    ra = run_dynamics(ma, pr_dyn(:auxiliary))
    rs = run_dynamics(pr_build(; o..., ets_clearing = :secant), pr_dyn(:secant))
    @test pr_gap(ra, rs) <= 1e-6
    @test pr_msg(() -> build(PR_D, ModelOptions(carbon = :ets, ets_clearing = :auxiliary,
                                                carbon_hh = true,
                                                household_emissions = :consumption))) ==
          "ets_clearing = :auxiliary clears the cap by a row, and the household's levy on \
          household_emissions = :consumption is a lump sum each period's budget sets " * "before \
          the solve, out of reach of a price found inside it; set household_emissions = :fuel \
          or ets_clearing = :secant"
end

# the fuel account apportioned: each sector's CO2 beyond its account on its fuel purchases
const FA_O = (carbon_levy = :fuel, fuel_account = :apportioned)
const FA_W = r"^fuel_account = :apportioned prices [\d.]+ of benchmark emissions on the fuel legs, "
const FA_LEON =
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg"
const FA_TAB = r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; "
"A build of `d` under `kw`, the apportioned account's notice asserted where it is on."
fa_build(d = PR_D; kw...) = get(kw, :fuel_account, :table) === :apportioned ?
    test_warns(() -> build(d, ModelOptions(; kw...)), FA_W; allow = (AUTO_EMISSIONS..., FA_LEON)) :
    test_warns(() -> build(d, ModelOptions(; kw...)); allow = (AUTO_EMISSIONS..., FA_LEON, FA_TAB))
"Each good's mean content over the table's account cells, NaN where it has none."
function fa_means(d)
    G = base_goods(d)
    num, den = zeros(length(G)), zeros(length(G))
    for c in findall(d.qcarb .> 0)
        num[d.base_of[c[1]]] += d.qcarb[c]
        den[d.base_of[c[1]]] += d.Z0[c]
    end
    return ifelse.(num .> 0, num ./ max.(den, eps()), NaN)
end
@testset "the apportioned fuel account: each sector's CO2 on its fuel legs, its total kept" begin
    d = PR_D
    o = ModelOptions(; carbon = :ets, FA_O...)
    @test fuel_account(d, ModelOptions(carbon = :ets, carbon_levy = :fuel)) === d.qcarb
    acc, w = fuel_account(d, o), fuel_weights(d, o)
    # the weights are the account's own contents per good, kg over benchmark purchase
    @test isequal(w, fa_means(d)) && count(!isnan, w) == 4
    cs = vec(sum(acc; dims = 1))
    @test all(fuel_buyers(d, o))
    @test maximum(abs.(cs .- d.co2) ./ d.co2) <= 1e-15
    @test all(acc .>= d.qcarb) && all(iszero, acc[d.Z0 .<= 0])
    @test sum(carbon_out(d, o)) + sum(acc) ≈ sum(carbon_base(d, o)) rtol = 1e-14
    # a column without an account takes its CO2 in proportion to content times purchase
    j = findfirst(j -> iszero(sum(d.qcarb[:, j])) && d.co2[j] > 0, eachindex(d.sectors))
    @test d.regions[d.region_of[j]] == "RoW"
    k = [i for i in eachindex(d.sectors) if !isnan(w[d.base_of[i]]) && d.Z0[i, j] > 0]
    r = acc[k, j] ./ (w[d.base_of[k]] .* d.Z0[k, j])
    @test maximum(r) / minimum(r) - 1 <= 1e-12
    @test sum(acc[:, j]) ≈ d.co2[j] rtol = 1e-15
    f = fuel_shares(d, o)
    @test f.table ≈ sum(d.qcarb) / sum(d.co2) rtol = 1e-14
    @test f.table + f.moved ≈ 1 rtol = 1e-14
    @test f.buyers == f.nofuel == f.gases == 0
    # the basket's other gases stay on output: the account carries CO2 alone
    og = ModelOptions(; carbon = :ets, carbon_basket = :ghg, FA_O...)
    g = fuel_shares(d, og)
    @test g.gases ≈ 1 - sum(d.co2) / sum(carbon_base(d, og)) rtol = 1e-12
    @test g.gases > 0.2
    @test carbon_out(d, og) ≈ carbon_base(d, og) .- d.co2 rtol = 1e-9
    # given weights: only their ratios within a column matter
    G = base_goods(d)
    wg = Dict(G[g] => 3 * w[g] for g in findall(!isnan, w))
    ow = ModelOptions(; carbon = :ets, FA_O..., fuel_carbon = wg)
    @test fuel_account(d, ow) ≈ acc rtol = 1e-14
    # a sector that buys no fuel good keeps its CO2 on output
    Z = copy(d.Z0)
    Z[[i for i in eachindex(d.sectors) if !isnan(w[d.base_of[i]])], j] .= 0.0
    dz = _with(d; Z0 = Z)
    fz = fuel_shares(dz, o)
    @test !fuel_buyers(dz, o)[j]
    @test fz.nofuel ≈ d.co2[j] / sum(d.co2) rtol = 1e-12
    @test sum(fuel_account(dz, o)[:, j]) == 0 && carbon_out(dz, o)[j] == d.co2[j]
end

@testset "the apportioned fuel account refused where it has no meaning" begin
    m(; kw...) = pr_msg(() -> build(PR_D, ModelOptions(; carbon = :tax, kw...)))
    @test m(fuel_account = :apportioned) == "fuel_account = :apportioned puts the CO2 the table's \
        fuel account misses on each sector's fuel purchases, which carbon_levy = :output does \
        not price; set carbon_levy = :fuel"
    @test m(carbon_levy = :fuel, fuel_carbon = Dict("g0" => 1.0)) == "fuel_carbon weighs the \
        fuel goods of fuel_account = :apportioned, and :table keeps the table's account; set \
        fuel_account = :apportioned, or drop fuel_carbon"
    @test m(; FA_O..., fuel_carbon = Dict("Mars" => 1.0)) == "fuel_carbon: Mars is not a good \
        of the data; name base goods, as g0"
    for ps in (["Venus" => 1.0, "Mars" => 1.0], ["Mars" => 1.0, "Venus" => 1.0])
        @test m(; FA_O..., fuel_carbon = Dict(ps)) == "fuel_carbon: Mars is not a good of the \
            data; name base goods, as g0"
    end
    for v in (-1.0, NaN, Inf)
        @test m(; FA_O..., fuel_carbon = Dict("g0" => v)) == "fuel_carbon gives g0 the weight \
            $v; give a finite weight at or above zero"
    end
    @test m(; FA_O..., fuel_carbon = Dict("g0" => 1.0, "g4" => 2.0)) == "fuel_carbon weighs the \
        fuel goods, and the table's account also has cells in g1, g2, g3; give each a weight, \
        or leave fuel_carbon empty for the account's own contents"
    @test m(carbon_levy = :fuel, fuel_account = :sideways) == "unknown fuel_account :sideways; \
        pick from :table, :apportioned"
    @test m(carbon = :none, fuel_account = :apportioned, carbon_levy = :fuel) ==
          "carbon_levy selects the base of the pricing instruments, and carbon = :none prices \
          none; set carbon = :tax or :ets"
    # a table with no account at all: apportioning needs the goods named
    dx = load_data(datadir("small_open"))
    @test pr_msg(() -> build(dx, ModelOptions(; carbon = :tax, FA_O...))) == "carbon_levy = \
        :fuel prices the carbon in each fuel purchase, and this dataset carries no qcarb \
        columns; use a fixture with the fuel account, or supply carbon_import_content"
    gx = base_goods(dx)[1]
    ox = ModelOptions(; carbon = :tax, FA_O..., fuel_carbon = Dict(gx => 1.0))
    @test fuel_shares(dx, ox).moved > 0.5
    # its import legs carry no content, so the fuel the apportioning loads on them is noted
    @test test_warns(() -> build(dx, ox), FA_W, Regex("^RegionA:g0, RegionA:g1, RegionA:g2 buy \
        levied fuel and also import the good from outside the system, which carries no \
        content\$"); allow = (AUTO_EMISSIONS..., FA_LEON)) isa MacroModel
end

@testset "the apportioned fuel account's notice: its shares, by cause" begin
    logs, _ = Test.collect_test_logs(() -> build(PR_D, ModelOptions(; carbon = :ets, FA_O...)))
    @test count(l -> occursin(FA_W, string(l.message)), logs) == 1
    @test only(string(l.message) for l in logs if occursin(FA_W, string(l.message))) ==
          "fuel_account = :apportioned prices 1.0 of benchmark emissions on the fuel legs, 0.018 \
          on the table's account " * "and 0.98 apportioned at each fuel good's content; on output \
          stay 0.0 in sectors that buy no fuel good"
    # the region whose account load_data dropped is served, so no region stays on output
    @test !any(l -> startswith(string(l.message), "no fuel account for"), logs)
    lg, _ = Test.collect_test_logs(() -> build(PR_D, ModelOptions(; carbon = :ets,
                                                                  carbon_basket = :ghg, FA_O...)))
    @test any(l -> string(l.message) == "fuel_account = :apportioned prices 0.73 of benchmark \
        emissions on the fuel legs, 0.013 on the table's account " * "and 0.72 apportioned at \
        each fuel good's content; on output stay 0.0 in sectors that buy no fuel good and 0.27 of \
        the basket's other gases", lg)
end

@testset "the apportioned fuel account priced: $name" for (name, o, dk) in (
        ("tax", (carbon = :tax,), (carbon_price = (s, t) -> t >= 2 ? PR_CP : 0.0,)),
        ("ets auxiliary", (carbon = :ets, ets_clearing = :auxiliary), (ets_cap = t -> 0.95PR_E,)),
        ("ets secant", (carbon = :ets,), (ets_cap = t -> 0.95PR_E, ets_rtol = 1e-10)),
        ("ets refunded", (carbon = :ets, ets_clearing = :auxiliary, ets_allocation = :refunded),
         (ets_cap = t -> 0.95PR_E, ets_free = (s, t) -> t >= 2 ? 0.5 : 0.0)))
    mm = fa_build(; o..., FA_O...)
    dy = dynoff(; n_periods = 3, sector_accounts = true, dk...)
    r = run_dynamics(mm, dy)
    # the benchmark's emissions accounts read the apportioned account, sector by sector
    @test r.sectoral.co2[r.sectoral.period .== 1] ≈ PR_D.co2 rtol = 1e-9
    haskey(dk, :ets_cap) && @test _gc_covered(mm, dy, r)[2:3] ≈ [0.95, 0.95] .* PR_E rtol = 1e-8
    # no price: the build without the account's move; the cap row's solves differ by 5.2e-7 on ev
    z = dynoff(; n_periods = 2, sector_accounts = true)
    @test pr_gap(run_dynamics(fa_build(; o..., FA_O...), z),
                 run_dynamics(fa_build(; o..., carbon_levy = :fuel), z)) <=
          (get(o, :ets_clearing, :secant) === :auxiliary ? 1e-6 : 1e-9)
end

@testset "a complete account: :apportioned is :table exactly, $name" for (name, o, dk) in (
        ("tax", (carbon = :tax,), (carbon_price = (s, t) -> t >= 2 ? PR_CP : 0.0,)),
        ("ets auxiliary", (carbon = :ets, ets_clearing = :auxiliary), (ets_cap = t -> 0.95PR_E,)))
    df = _with(PR_D; qcarb = fuel_account(PR_D, ModelOptions(; carbon = :tax, FA_O...)))
    @test fuel_account(df, ModelOptions(; carbon = :tax, FA_O...)) == df.qcarb
    mt = fa_build(df; o..., carbon_levy = :fuel)
    ma = fa_build(df; o..., FA_O...)
    @test sprint(show, mt.m) == sprint(show, ma.m)
    dy = dynoff(; n_periods = 3, sector_accounts = true, dk...)
    @test pr_gap(run_dynamics(mt, dy), run_dynamics(ma, dy)) == 0
end

@testset "part of a complete account deleted: the true contents give it back" begin
    d, w = PR_D, fa_means(PR_D)
    wi = [isnan(w[d.base_of[i]]) ? 0.0 : w[d.base_of[i]] for i in eachindex(d.sectors)]
    # a complete account in proportion to content times purchase in every column
    A = wi .* max.(d.Z0, 0.0)
    A .*= reshape(d.co2 ./ vec(sum(A; dims = 1)), 1, :)
    df = _with(d; qcarb = A)
    # the columns of RoW and of one sector of RegionA deleted
    B = copy(A)
    B[:, (d.region_of .== 3) .| (eachindex(d.sectors) .== 3)] .= 0.0
    dd = _with(d; qcarb = B)
    G = base_goods(d)
    oa = (FA_O..., fuel_carbon = Dict(G[g] => w[g] for g in findall(!isnan, w)))
    @test maximum(abs.(fuel_account(dd, ModelOptions(; carbon = :ets, oa...)) .- A)) <=
          1e-14 * maximum(A)
    for (o, dk) in (((carbon = :tax,), (carbon_price = (s, t) -> t >= 2 ? PR_CP : 0.0,)),
                    ((carbon = :ets, ets_clearing = :auxiliary), (ets_cap = t -> 0.95PR_E,)))
        dy = dynoff(; n_periods = 3, sector_accounts = true, dk...)
        g = pr_gap(run_dynamics(fa_build(dd; o..., oa...), dy),
                   run_dynamics(fa_build(df; o..., carbon_levy = :fuel), dy))
        println("$(o.carbon): the deleted account apportioned against the full one, $g")
        @test g <= 1e-9
    end
end

@testset "the apportioned fuel account: check_growth balanced under a cap" begin
    mm = fa_build(; carbon = :ets, ets_clearing = :auxiliary, baseline_scale = true, FA_O...)
    dy = dynoff(; n_periods = 4, ets_cap = t -> 0.95 * PR_E, ets_cap_index = :scale)
    c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = (FUNDS_NOTE,))
    @test c.ok === true && c.balanced && isempty(c.laws.law)
end
