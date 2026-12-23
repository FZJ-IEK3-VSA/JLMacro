@isdefined(FW_MG) || include(joinpath(@__DIR__, "baseline_forward_more_setup.jl"))

@testset "forward_options: each keyword's ModelOptions" begin
    o = forward_options()
    @test o.labour.beta == Inf && o.labour.alpha == 0 && o.labour.sigma == 1
    @test (o.participation, o.passive_labour, o.household, o.propensity_form, o.investment,
           o.investment_pool, o.public_agents) ==
          (:fixed, :fixed, :propensity, :average, :saving, :regional, :regional)
    @test o.baseline_scale && o.external.target === :path &&
          o.external.balance === :fixed_savings
    @test !haskey(o, :generation_nest) && !haskey(o, :cell_productivity) &&
          !haskey(o, :cap_sectors) && !haskey(o, :carbon) && o.trade === :mrio
    # the levy's base and the permit revenue are set only under a cap
    @test !haskey(o, :carbon_levy) && !haskey(o, :permit_revenue)
    @test !haskey(forward_options(world = :open), :trade)
    c = forward_options(carbon = :prices)
    @test (c.carbon, c.carbon_hh) == (:tax, false)
    @test !haskey(c, :carbon_levy) && !haskey(c, :permit_revenue)
    c = forward_options(carbon = :cap, carbon_households = true)
    @test (c.carbon, c.ets_clearing, c.carbon_hh) == (:ets, :auxiliary, true)
    # the reference's under a cap: permits on each fuel input, revenue by share in the cap
    @test (c.carbon_levy, c.permit_revenue) == (:fuel, :cap_share)
    @test forward_options(net_saving = :scaled).external.target === :benchmark
    g = forward_options(generation = true)
    @test (g.production, g.generation_nest, g.share_shifters) == (:klems, :technology, true)
    @test forward_options(aeei = true).cell_productivity
    @test forward_options(capped = ["RegionA:g1"]).cap_sectors == ["RegionA:g1"]
    P = "forward_options: "
    @test fw_msg(() -> forward_options(net_saving = :fixed)) == P * "unknown net_saving :fixed; \
        pick from :constant, :scaled"
    @test fw_msg(() -> forward_options(aeei = 1)) == P * "generation, aeei and carbon_households \
        are switches; give true or false"
    @test fw_msg(() -> forward_options(world = :flat)) == P * "unknown world :flat; pick from \
        :closed, :open"
    @test fw_msg(() -> forward_options(carbon = :tax)) == P * "unknown carbon :tax; pick from \
        :none, :prices, :cap"
    @test fw_msg(() -> forward_options(carbon_households = true)) == P * "carbon_households \
        prices the households' CO2, and carbon = :none prices none; set carbon = :prices or :cap"
    # an open world lends to the outside agent, and example_small's trades nothing
    @test fw_msg(() -> build(FW_D, ModelOptions(; forward_options(world = :open)...))) == "the \
        rest-of-world agent buys nothing on this table, so a lending row on the external account \
        is singular; set trade = :mrio, or external balance = :fixed_rer"
    @test fw_msg(() -> forward_options(capped = "RegionA:g1")) == P * "capped = \"RegionA:g1\"; \
        give a vector of sector names"
end

@testset "forward_dyn: the stated stock, the net-saving term, each keyword" begin
    dy = FW_DYN
    @test !dy.capital_accum && dy.depreciation == 0.06 && dy.sector_accounts
    @test forward_dyn(FW_MM, dynoff(n_periods = FW_T); gdp = FW_GDP).report_detail === :extended
    # gross investment rides the target index: K(t+1) = 0.94 K(t) + 0.06 G(t) on this base
    _, kb = _gc_capital_base(FW_MM, dy)
    ib = public_budgets(FW_D, FW_MM.opts)
    @test ib.i .- ib.di ≈ 0.06 .* kb rtol = 1e-14
    G = cumprod([1.0, 1.02, 1.02])
    K = [1.0, 1.0, 0.94 + 0.06 * G[2]]
    @test [dy.kref(FW_A, t) for t in 1:3] ≈ K rtol = 1e-14
    @test all(dy.kref(r, t) == 1 for r in FW_R[2:3], t in 1:3)
    # the lending target holds the benchmark term; the closed table's residual has none
    ca = ca_benchmark(FW_D, FW_MM.opts)
    @test [dy.ca_path(r, 2) for r in FW_R] == [ca[1], ca[2], 0.0]
    a = forward_dyn(FW_MM, FW_DYN0; gdp = FW_GDP, capital = :accumulated, depreciation = 0.1)
    @test a.capital_accum && a.capital_growth === :none && a.depreciation == 0.1
    @test a.kref(FW_A, 3) == 1
    s = forward_dyn(FW_MM, FW_DYN0; gdp = FW_GDP, depreciation = 0.1)
    @test s.kref(FW_A, 3) ≈ 0.9 + 0.1 * 1.02 rtol = 1e-14
    P = "forward_dyn: "
    pd(; mm = FW_MM, kw...) = fw_msg(() -> forward_dyn(mm, FW_DYN0; gdp = FW_GDP, kw...))
    @test pd(capital = :given) == P * "unknown capital :given; pick from :stated, :accumulated"
    @test pd(depreciation = 1.0) == P * "depreciation = 1.0; give a rate in (0, 1)"
    @test fw_msg(() -> forward_dyn(FW_MM, FW_DYN0; gdp = ["Nowhere" => 0.02])) == P * "gdp: \
        region \"Nowhere\" is not in this dataset; pick from RegionA, RegionB, RoW"
    @test fw_msg(() -> forward_dyn(FW_MM, FW_DYN0; gdp = [FW_A => [0.1]])) == P * "gdp of \
        \"RegionA\": the rate is [0.1]; give one number, or a vector of one per period (2 periods)"
    @test fw_msg(() -> forward_dyn(FW_MM, FW_DYN0; gdp = [FW_A => -1.0])) == P * "gdp of \
        \"RegionA\" is [-1.0, -1.0]; give a finite rate above -1 per period"
    @test fw_msg(() -> forward_dyn(FW_MM, FW_DYN0; gdp = FW_A => 0.02)) == P * "gdp = \
        \"RegionA\" => 0.02; give key => rate pairs, as a Dict or a vector of pairs"
    @test pd(aeei = 0.01) == P * "aeei moves the producers' energy inputs cell by cell, which \
        cell_productivity = false does not build; build with ModelOptions(cell_productivity = \
        true)"
    @test pd(aeei = ["Nowhere" => 0.01]) == P * "aeei: region \"Nowhere\" is not in this \
        dataset; pick from RegionA, RegionB, RoW"
    for ps in (["Nowhere" => 0.01, "Atlantis" => 0.01], ["Atlantis" => 0.01, "Nowhere" => 0.01])
        @test pd(aeei = ps) == P * "aeei: region \"Atlantis\" is not in this dataset; pick from \
            RegionA, RegionB, RoW"
    end
    @test pd(aeei = -1.0) == P * "aeei = -1.0; give a finite rate above -1"
    @test pd(generation = ["wind" => 0.01]) == P * "generation moves the generators' \
        productivity, and this build has none; build with production = :klems and \
        generation_nest = :technology"
    @test pd(capped = ["RegionA:g1"]) == P * "capped names RegionA:g1, which the build does not \
        cap; build with cap_sectors listing them"
    rt = build(FW_D, ModelOptions(; FW_OPTS..., capital_supply = :return,
                                  return_investment = :rule))
    for c in FC_CAPITAL
        @test fw_msg(() -> forward_dyn(rt, FW_DYN0; gdp = FW_GDP, capital = c)) == P * "capital = \
            :$c $(c === :stated ? "states" : "accumulates") the stock, which capital_supply = \
            :return solves; build with capital_supply = :stock"
    end
end

@testset "forward_dyn on generators: efficiency, generator productivity, caps" begin
    S, dy = FW_DG.sectors, FW_DYG
    ie = findfirst(FW_DG.emask)
    buyer = findfirst(j -> haskey(FW_MG.phic, (ie, j)) && !FW_GEN[j] &&
                           FW_DG.region_of[j] == 1, eachindex(S))
    other = findfirst(j -> haskey(FW_MG.phic, (ie, j)) && FW_DG.region_of[j] == 2, eachindex(S))
    @test dy.phic(S[ie], S[buyer], 3) ≈ 1.01^2 rtol = 1e-14
    # by region: none elsewhere, none on a generator's own inputs
    @test dy.phic(S[ie], S[other], 3) == 1
    gj = findfirst(j -> FW_GEN[j] && haskey(FW_MG.phic, (ie, j)), eachindex(S))
    gj === nothing || @test dy.phic(S[ie], S[gj], 3) == 1
    w = "$FW_A:Production of electricity by wind"
    @test all(getfield(dy, x)(w, 3) ≈ 1.03^2 for x in (:phil, :phik, :phim))
    @test dy.phil("$FW_A:Production of electricity by coal", 3) == 1
    @test dy.caps("RegionA:g1", 2) == 1 && dy.caps("RegionA:g2", 2) == Inf &&
          dy.cap_index === :fixed
    @test isempty(forward_departures(FW_MG, dy; gdp = FW_GDP))
    @test nrow(run_dynamics(deepcopy(FW_MG), dy).agg) == FW_T
    @test fw_msg(() -> forward_dyn(FW_MG, FW_DYN0; gdp = FW_GDP, generation = ["fusion" => 0.1])) ==
          "forward_dyn: generation names fusion, not a technology of this build; pick from coal, \
          gas, wind"
end

@testset "forward_dyn on carbon: prices outside the cap, the permit cap" begin
    dy = forward_dyn(FW_MC, FW_DYN0; gdp = FW_GDP, co2_price = [FW_B => [1e-8, 2e-8],
                                                              "RoW:g2" => 3e-8],
                   co2_price_hh = [FW_B => [0.0, 1e-8]])
    @test dy.carbon_price("RegionB:g4", 3) == 2e-8 && dy.carbon_price("RoW:g2", 2) == 3e-8 &&
          dy.carbon_price("RegionA:g4", 3) == 0 && dy.carbon_price("RoW:g3", 3) == 0
    @test dy.carbon_price_hh(FW_B, 3) == 1e-8 && dy.carbon_price_hh(FW_A, 3) == 0
    # period 1 is the benchmark's, unpriced
    @test dy.carbon_price("RoW:g2", 1) == 0 && dy.carbon_price_hh(FW_B, 1) == 0
    @test isempty(forward_departures(FW_MC, dy; gdp = FW_GDP))
    @test nrow(run_dynamics(deepcopy(FW_MC), dy).agg) == FW_T
    # the cap as a multiple of benchmark CO2, in kg; the run meets it
    de = forward_dyn(FW_ME, FW_DYN0; gdp = FW_GDP, ets_cap = [0.97, 0.95])
    @test de.ets_cap(2) ≈ 0.97 * FW_E0 rtol = 1e-15
    @test de.ets_cap_index === :fixed && isempty(forward_departures(FW_ME, de; gdp = FW_GDP))
    re = run_dynamics(deepcopy(FW_ME), de)
    e = _gc_covered(FW_ME, de, re)
    @test e[1] ≈ FW_E0 rtol = 1e-9
    @test e[2:3] ≈ [0.97, 0.95] .* FW_E0 rtol = 1e-6
    @test fw_col(re, FW_A, :consumer_price)[3] > 0
    P = "forward_dyn: "
    pc(m; kw...) = fw_msg(() -> forward_dyn(m, FW_DYN0; gdp = FW_GDP, kw...))
    @test pc(FW_MM; co2_price = [FW_A => 1e-4]) == P * "co2_price sets each sector's CO2 price, \
        which carbon = :none does not take; build with forward_options(carbon = :prices)"
    @test pc(FW_MC; co2_price = FW_A => 1e-4) == P * "co2_price = \"RegionA\" => 0.0001; give \
        region or sector => price pairs"
    @test pc(FW_MC; co2_price = ["Mars" => 1e-4]) == P * "co2_price names \"Mars\", neither a \
        region nor a sector here"
    @test pc(FW_MC; co2_price = [FW_A => 1e-4, "RegionA:g1" => 0.0]) == P * "co2_price prices \
        RegionA:g1 twice; name it once"
    @test pc(FW_MC; co2_price = [FW_A => [1e-4]]) == P * "co2_price of RegionA = [0.0001]; give \
        one number or one per period 2:3, 2 of them"
    @test pc(FW_MC; co2_price = [FW_A => -1.0]) == P * "co2_price of RegionA is [-1.0, -1.0]; \
        give finite levels of zero or more"
    @test pc(FW_ME; co2_price_hh = [FW_A => 1e-4]) == P * "co2_price_hh prices the households' \
        CO2, which this build does not; build with forward_options(carbon = :prices, \
        carbon_households = true)"
    @test pc(FW_MC; co2_price_hh = ["Mars" => 1e-4]) == P * "co2_price_hh = [\"Mars\" => \
        0.0001]; give region => price pairs"
    @test pc(FW_MC; ets_cap = 0.9) == P * "ets_cap sets the permit cap, which carbon = :tax does \
        not build; build with forward_options(carbon = :cap)"
end

"A build of the preset under a cap with allocation `al` on the levy base `levy`."
fw_free_build(al, levy) = test_warns(() -> build(FW_D, ModelOptions(; forward_options(carbon = :cap,
    free_allocation = al, carbon_levy = levy)...));
    allow = levy === :fuel ? (AUTO_EMISSIONS..., FW_FUELN...) : AUTO_EMISSIONS)

@testset "forward free allocation: a share of each sector's permit bill refunded on output" begin
    o = forward_options(carbon = :cap, free_allocation = :refunded)
    @test o.ets_allocation === :refunded && !haskey(forward_options(carbon = :cap),
                                                    :ets_allocation)
    P = "forward_options: "
    @test fw_msg(() -> forward_options(free_allocation = :refunded)) == P * "free_allocation \
        gives permits free, and carbon = :none builds none; set carbon = :cap"
    @test fw_msg(() -> forward_options(carbon = :cap, free_allocation = :all)) == P * "unknown \
        free_allocation :all; pick from :none, :grandfathered, :output_based, :emissions_based, \
        :refunded"
    mf = fw_cap_build(o)
    cb = carbon_base(FW_D, mf.opts)
    ja = [j for j in sectors_in(FW_D, 1) if cb[j] > 0]
    sa = FW_D.sectors[ja]
    sr = FW_D.sectors[[j for j in sectors_in(FW_D, 3) if cb[j] > 0][1]]
    de = forward_dyn(mf, FW_DYN0; gdp = FW_GDP, ets_cap = [0.97, 0.95],
                     free_allocation = [FW_A => [0.5, 0.3], sr => 0.2])
    @test all(de.ets_free(s, 2) == 0.5 && de.ets_free(s, 3) == 0.3 for s in sa)
    @test de.ets_free(sr, 3) == 0.2 && de.ets_free(FW_D.sectors[sectors_in(FW_D, 2)[1]], 3) == 0 &&
          de.ets_free(sa[1], 1) == 0
    @test isempty(forward_departures(mf, de; gdp = FW_GDP))
    re = run_dynamics(deepcopy(mf), de)
    fr = re.sectoral[(re.sectoral.period .== 3) .& in.(re.sectoral.sector, Ref(sa)), :]
    # the share of each sector's own kg and of its bill at the period's permit price
    @test fr.free_permits ≈ 0.3 .* fr.co2 rtol = 1e-12
    @test fr.free_value ≈ fr.permit_price .* fr.free_permits rtol = 1e-9
    @test sum(fr.free_value) > 0
    Q = "forward_dyn: "
    pf(m; kw...) = fw_msg(() -> forward_dyn(m, FW_DYN0; gdp = FW_GDP, kw...))
    @test pf(FW_ME; free_allocation = [FW_A => 0.5]) == Q * "free_allocation gives each sector's \
        permits free, and this build auctions them; build with forward_options(carbon = :cap, \
        free_allocation = :refunded)"
    @test pf(mf; free_allocation = FW_A => 0.5) == Q * "free_allocation = \"RegionA\" => 0.5; \
        give region or sector => share pairs"
    @test pf(mf; free_allocation = ["Mars" => 0.5]) == Q * "free_allocation names \"Mars\", \
        neither a region nor a sector here"
    @test pf(mf; free_allocation = [FW_A => 0.5, sa[1] => 0.1]) == Q * "free_allocation gives \
        $(sa[1]) a share twice; name it once"
    # every other form of free permits departs from the reference's refund, on either base
    how = Dict(:grandfathered => "gives each sector a share of its benchmark permits as a lump \
                                  sum",
               :output_based => "frees permits on current output at the benchmark intensity",
               :emissions_based => "discounts the price on a share of each sector's own \
                                    emissions")
    for levy in FC_LEVY, al in (:grandfathered, :output_based, :emissions_based, :refunded)
        m = fw_free_build(al, levy)
        dz = forward_dyn(m, FW_DYN0; gdp = FW_GDP, ets_cap = [0.97, 0.95],
                         free_allocation = [FW_A => 0.5])
        same = levy === :output && al !== :grandfathered
        x = al === :refunded ? String[] : ["ets_allocation = :$al $(how[al]), and the reference \
            refunds a share of each sector's permit bill as a subsidy on its output, the price \
            paid in full on every kg" * (same ? "; on this build's output base, with kg fixed \
            per unit of output, the two give one equilibrium, which the fuel base parts" : "") *
            "; use free_allocation = :refunded"]
        @test forward_departures(m, dz; gdp = FW_GDP) ==
              [(levy === :output ? [FW_OUTB] : []); x]
    end
    @test fw_msg(() -> forward_options(carbon_levy = :fuel)) == P * "carbon_levy sets where CO2 \
        is priced, and carbon = :none prices none; set carbon = :prices or :cap"
    @test fw_msg(() -> forward_options(carbon = :cap, carbon_levy = :input)) == P * "unknown \
        carbon_levy :input; pick from :auto, :output, :fuel"
    @test forward_options(carbon = :cap, carbon_levy = :fuel).carbon_levy === :fuel ===
          forward_options(carbon = :cap).carbon_levy
    @test !haskey(forward_options(carbon = :cap, carbon_levy = :output), :carbon_levy)
    @test forward_options(carbon = :prices, carbon_levy = :fuel).carbon_levy === :fuel
end

@testset "the output base makes the refund, the output-based and the emissions-based one" begin
    rn(al, levy) = (m = fw_free_build(al, levy);
                    run_dynamics(m, forward_dyn(m, FW_DYN0; gdp = FW_GDP, ets_cap = [0.97, 0.95],
                                                free_allocation = [FW_A => 0.5])))
    gap(a, b) = maximum(maximum(abs.(a[!, c] .- b[!, c])) / max(maximum(abs.(b[!, c])), 1.0)
                        for c in names(b) if eltype(b[!, c]) <: Float64)
    for levy in FC_LEVY
        r = rn(:refunded, levy)
        g = [gap(getfield(rn(al, levy), f), getfield(r, f))
             for al in (:output_based, :emissions_based), f in (:agg, :regional, :sectoral)]
        println("frames apart from the refund's on the $levy base: ", g)
        # measured at most 9.6e-12 on the output base, the revenue by share in the cap
        levy === :output ? @test(maximum(g) <= 1e-9) : @test(minimum(g) > 1e-6)
    end
end

@testset "forward_departures: each departure named with its fix" begin
    dep(m, dy; capital = :stated) = forward_departures(m, dy; gdp = FW_GDP, capital)
    @test isempty(dep(FW_MM, FW_DYN))
    one(m, dy) = only(dep(m, dy))
    @test one(fw_variant(labour = real_wage_curve())...) == "the wage does not clear the labour \
        market in RegionA, RegionB, RoW; build with labour = full_employment() and every region \
        behavioural"
    @test one(fw_variant(behavioural_regions = [FW_A])...) == "the wage does not clear the \
        labour market in RegionB, RoW; build with labour = full_employment() and every region \
        behavioural"
    @test one(fw_variant(participation = :elastic)...) == "labour supply responds to the wage \
        under participation = :elastic and passive_labour = :fixed; build with participation = \
        :fixed and passive_labour = :fixed"
    @test one(fw_variant(household = :rule)...) == "household = :rule sets consumption by a \
        rule, not a fixed share of income; build with household = :propensity"
    @test one(fw_variant(propensity_form = :affine, marginal_saving_rate = 0.5)...) == "the \
        propensity is affine in RegionA, RegionB, RoW, so the saving share moves with income; \
        build with propensity_form = :average"
    @test one(fw_variant(investment = :budget, external = ExternalClosure(target = :path,
                                                                          scope = :regional))...) ==
          "investment does not equal each region's saving under investment = :budget, \
          public_agents = :regional and investment_pool = :regional; " * "build with \
          investment = :saving, public_agents = :regional and investment_pool = :regional"
    @test one(fw_variant(external = ExternalClosure(target = :benchmark))...) == "external \
        target = :benchmark does not hold the benchmark net-saving term; build with \
        ExternalClosure(target = :path) and set ca_path as forward_dyn does"
    # the run's paths: migration, trade costs, consumption shocks, the stock, the term
    w(; kw...) = _with(FW_DYN; kw...)
    @test dep(FW_MM, w(migration = :flow, tariff = (s, r, t) -> 0.1,
                       epsilon = (r, t) -> 0.1)) ==
          ["labour moves between regions under migration = :flow; set migration = :none",
           "trade costs move with the tariff or import_duty path; drop them",
           "epsilon shocks consumption; leave it at zero"]
    @test dep(FW_MM, w(kref = (r, t) -> 1.0, ca_path = (r, t) -> 0.0)) ==
          ["ca_path leaves the benchmark net-saving term in RegionA, RegionB; give ca_path the \
            benchmark lending, as forward_dyn does",
           "kref of RegionA is not the stock gross investment growing with gdp accumulates; \
            set kref as forward_dyn does"]
    @test dep(FW_MM, w(capital_accum = true, kref = (r, t) -> 1.0)) ==
          ["capital_accum = true accumulates the stock the reference states; set capital_accum = \
            false and kref as forward_dyn does"]
    @test dep(FW_MM, w(capital_accum = true); capital = :accumulated) ==
          ["capital = :accumulated accumulates the stock from investment alone; set \
            capital_accum = true and capital_growth = :none"]
    # utility held: the household's, investment's and government's preference paths
    md, dd = fw_variant(demand_shifters = true, les = true)
    @test isempty(dep(md, dd))
    @test dep(md, _with(dd; taste = (i, r, t) -> 1.1, committed_shift = (i, r, t) -> 0.1,
                        government_weight = (i, r, t) -> 0.9)) ==
          ["preferences move with taste, committed_shift, government_weight; leave them at \
            their neutral values"]
    # sales capped at the base year's, and a permit cap in kg
    @test one(FW_MG, _with(FW_DYG; caps = (s, t) -> 0.9)) == "the caps hold sales of \
        RegionA:g1 off the base year's under cap_index = :fixed; set caps to 1 and cap_index = \
        :fixed, as forward_dyn's capped does"
    @test one(FW_MG, _with(FW_DYG; cap_index = :output)) == "the caps hold sales of RegionA:g1 \
        off the base year's under cap_index = :output; set caps to 1 and cap_index = :fixed, as \
        forward_dyn's capped does"
    @test dep(FW_ME, _with(FW_DYN; ets_cap_index = :scale)) == ["ets_cap_index = :scale moves \
        the permit cap with the economy, and the reference caps are tonnes; set ets_cap_index = \
        :fixed"]
    @test fw_msg(() -> forward_departures(FW_MM, FW_DYN; gdp = FW_GDP, capital = :x)) ==
          "forward_departures: unknown capital :x; pick from :stated, :accumulated"
end

@testset "forward_calibration: the spec's instruments, targets and options" begin
    sp = fw_spec()
    @test sp.engine === :sequential && sp.metric === :level && sp.frame === :linked &&
          sp.frame_capital === :user && isempty(sp.notes)
    @test sp.noise_over === :stacked && fw_spec(noise_over = :targets).noise_over === :targets
    i = only(sp.instruments)
    @test i.driver === :gross && i.sector == [FW_D.sectors[j] for j in sectors_in(FW_D, 1)]
    @test i.profile === :free && i.periods == 2:FW_T && i.prior == 0 && i.prior_sd == 1 &&
          i.prior_weights === :unit && i.monotone && i.lower == -Inf
    t = only(sp.targets)
    @test t.sd == 0 && t.periods == [2, 3]
    @test t.values ≈ [1.02, 1.02^2] rtol = 1e-15
    @test t.readout.kind === :index && t.readout.parts[1].kind === :function
    @test [w.readout.label for w in sp.watch] == ["unemployment, RegionA",
        "consumer_price, RegionA", "investment volume of RegionA over the product's target index"]
    # the absorption read: income plus the benchmark net-saving term, over the consumer price
    res = run_dynamics(deepcopy(FW_MM), FW_DYN)
    ca = ca_benchmark(FW_D, FW_MM.opts)
    g = res.regional[res.regional.region .== FW_A, :]
    @test readout_values(t.readout.parts[1], res, FW_MM, FW_DYN) ==
          (g.gdp_nominal .- ca[1]) ./ g.consumer_price
    m = fw_spec(max_fall = 0.05, weights = [1.0, 2.0, 1.0, 1.0, 1.0, 1.0], prior_sd = 0.5,
                periods = [3], engine = :joint, capital = :accumulated,
                dyn = forward_dyn(FW_MM, FW_DYN0; gdp = FW_GDP, capital = :accumulated))
    j = only(m.instruments)
    @test !j.monotone && j.lower ≈ log(0.95) && j.prior_weights == [1.0, 2.0, 1.0, 1.0, 1.0, 1.0]
    @test j.prior_sd == 0.5 && j.periods == 2:3 && m.engine === :joint &&
          m.frame_capital === :linked && only(m.targets).periods == [3]
    @test only(m.targets).values ≈ [1.02^2] rtol = 1e-15
    inc = fw_spec(gdp_concept = :income, dyn = _with(FW_DYN; gdp_side = :income))
    @test only(inc.targets).readout.parts[1].column === :gdp
    sh = fw_spec(shares = ["RegionA:g2" => [1.02, 1.01], ["RegionA:g3", "RegionA:g5"] => 0.99])
    @test [t.label for t in sh.targets] == ["product of RegionA",
        "share of RegionA:g2 in RegionA's value added",
        "share of RegionA:g3 + RegionA:g5 in RegionA's value added"]
    @test sh.targets[2].values ≈ [1.02, 1.02 * 1.01] && sh.targets[3].values ≈ [0.99, 0.99^2]
    @test fw_spec(notes = ["mine"]).notes == ["mine"]
    # a carrier's price held: its own target, its productivity apart and free to fall
    en = fw_spec(energy = ["RegionA:g2" => 0.0, "RegionA:g3" => [0.1, 0.0]],
                 energy_deflator = :consumer_price, closures = :any)
    @test [i.label for i in en.instruments] == ["productivity RegionA",
                                                "carriers' productivity RegionA"]
    @test en.instruments[2].sector == ["RegionA:g2", "RegionA:g3"] &&
          !en.instruments[2].monotone && en.instruments[1].monotone &&
          en.instruments[1].sector == ["RegionA:g0", "RegionA:g1", "RegionA:g4", "RegionA:g5"]
    @test [t.label for t in en.targets] == ["price of RegionA:g2", "price of RegionA:g3",
                                            "product of RegionA"]
    @test en.targets[2].values ≈ [1.1, 1.1]
    @test en.targets[1].values == [1.0, 1.0]
    @test en.targets[1].readout.parts[1].deflator === :consumer_price
    # generators: held at the user's paths, or fitted with the rest
    gs(g) = fw_spec(mm = FW_MG, dyn = FW_DYG, mix = FW_MIX, generators = g)
    h, f = gs(:held), gs(:fitted)
    @test h.instruments[1].sector == [FW_DG.sectors[j] for j in sectors_in(FW_DG, 1)
                                      if !FW_GEN[j]]
    @test f.instruments[1].sector == [FW_DG.sectors[j] for j in sectors_in(FW_DG, 1)]
    @test [i.label for i in h.instruments[2:end]] == ["RegionA coal share", "RegionA wind share"]
    @test all(t -> t.sd == 0 && t.periods == [2, 3], h.targets)
    @test length(h.watch) == 3 + 3
end

@testset "forward_calibration refusals name the fix" begin
    P = "forward_calibration: "
    ps(; kw...) = fw_msg(() -> fw_spec(; kw...))
    @test ps(bogus = 1) == P * "unknown keyword bogus; give the preset's options or a field of \
        BaselineSpec"
    @test ps(targets = Target[]) == P * "targets come from gdp, shares and mix; add more to the \
        returned spec's targets"
    @test ps(gdp_concept = :gdp) == P * "unknown gdp_concept :gdp; pick from :absorption, :income"
    @test ps(capital = :x) == P * "unknown capital :x; pick from :stated, :accumulated"
    @test ps(closures = :x) == P * "unknown closures :x; pick from :strict, :any"
    @test ps(generators = :x) == P * "unknown generators :x; pick from :held, :fitted"
    @test ps(max_fall = 1.0) == P * "max_fall = 1.0; give the share a productivity may fall in a \
        period, in [0, 1)"
    @test ps(periods = [1, 2]) == P * "periods = [1, 2]; give increasing target periods within \
        2:3, the periods a driver moves in"
    @test ps(dyn = _with(FW_DYN; sector_accounts = false)) == P * "the targets read value added \
        at current and base prices, sector-account columns; set sector_accounts = true"
    @test ps(dyn = _with(FW_DYN; report_detail = :standard)) == P * "the watch reads each \
        region's investment volume, an extended column; set report_detail = :extended"
    @test ps(dyn = _with(FW_DYN; gdp_index = :chained)) == P * "shares sum the sectors' value \
        added, and chain-linked volumes do not add; set gdp_index = :fixed_base"
    @test ps(gdp_concept = :income) == P * "gdp_concept = :income reads income-side product over \
        the consumer price; set gdp_side = :income and gdp_deflator = :consumer_price"
    @test ps(gdp = ["Nowhere" => 0.01]) == P * "gdp: region \"Nowhere\" is not in this dataset; \
        pick from RegionA, RegionB, RoW"
    @test ps(shares = ["RegionA:gx" => 1.0]) == P * "shares: sector \"RegionA:gx\" is not in this \
        dataset; name it as in mm.d.sectors"
    @test ps(mix = FW_A) == P * "mix = \"RegionA\"; give the keywords of generation_mix as a \
        NamedTuple, (region = , values = )"
    @test ps(mm = FW_MG, dyn = FW_DYG, mix = (FW_MIX..., periods = [2])) == P * "mix sets \
        periods, which the preset sets: the targets' periods, exact, free paths and its \
        prior_sd; drop them"
    @test ps(energy_deflator = :gdp) == P * "unknown energy_deflator :gdp; pick from " *
          join(repr.(keys(READOUT_DEFLATORS)), ", ")
    @test ps(energy = ["RegionB:g2" => 0.0]) == P * "energy holds prices in RegionB, whose \
        productivities move only where gdp names the region; add it to gdp"
    @test ps(energy = ["RegionA:g2" => 0.0, ["RegionA:g2", "RegionA:g3"] => 0.0]) == P *
          "energy names RegionA:g2 twice; name it once"
    @test ps(mm = FW_MG, dyn = FW_DYG, energy = ["$FW_A:Production of electricity by wind" =>
                                                 0.0]) == P * "energy names a generator; name \
        the primary-energy carriers' sectors"
    @test ps(dyn = _with(FW_DYN; epsilon = (r, t) -> 0.1)) == P * "closures = :strict, and this \
        build departs from the forward calibration's closure: epsilon shocks consumption; \
        leave it at zero; or set closures = :any"
end

@testset "a mix without generation_cost notes the cost left free" begin
    sp = fw_spec(mm = FW_MG, dyn = FW_DYG, mix = FW_MIX)
    @test sp.notes == ["forward_calibration: mix holds the generation's shares and leaves its \
        unit cost free, the reference technology's productivity holding it; give \
        generation_cost to hold the cost"]
    @test isempty(fw_spec(mm = FW_MG, dyn = FW_DYG, mix = (region = FW_A,
        values = ["wind" => [0.22, 0.24]]), generation_cost = 1.0).notes)
end

@testset "forward_options: permit revenue by each region's share in the cap" begin
    o = forward_options(carbon = :cap)
    @test o.permit_revenue === :cap_share ===
          forward_options(carbon = :cap, permit_revenue = :cap_share).permit_revenue
    @test !haskey(forward_options(carbon = :cap, permit_revenue = :levied), :permit_revenue)
    P = "forward_options: "
    @test fw_msg(() -> forward_options(permit_revenue = :cap_share)) == P * "permit_revenue \
        divides the revenue of permits, and carbon = :none sells none; set carbon = :cap"
    @test fw_msg(() -> forward_options(carbon = :prices, permit_revenue = :cap_share)) == P *
          "permit_revenue divides the revenue of permits, and carbon = :prices sells none; set \
          carbon = :cap"
    @test fw_msg(() -> forward_options(carbon = :cap, permit_revenue = :pooled)) == P * "unknown \
        permit_revenue :pooled; pick from :auto, :levied, :cap_share"
    de = forward_dyn(FW_ME, FW_DYN0; gdp = FW_GDP, ets_cap = [0.97, 0.95])
    # the governments receive the permit revenue by their regions' benchmark covered CO2
    me = deepcopy(FW_ME)
    dc = _start_run(me, de)
    foreach(t -> @test(_period!(dc, t)), 1:FW_T)
    cb = carbon_base(FW_D, me.opts)
    cov = [sum(cb[sectors_in(FW_D, ri)]) for ri in eachindex(FW_R)]
    rc = [carbon_receipts(me.m, me.m[:GOVT][r]) for r in FW_R]
    @test sum(rc) > 0
    @test rc ≈ sum(rc) .* cov ./ sum(cov) rtol = 1e-9
    # the levied revenue departs from the reference, on either base
    for levy in FC_LEVY
        m = fw_cap_build(forward_options(carbon = :cap, carbon_levy = levy,
                                         permit_revenue = :levied))
        @test forward_departures(m, forward_dyn(m, FW_DYN0; gdp = FW_GDP, ets_cap = [0.97, 0.95]);
                                 gdp = FW_GDP) == [(levy === :output ? [FW_OUTB] : []); FW_LEVD]
    end
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
