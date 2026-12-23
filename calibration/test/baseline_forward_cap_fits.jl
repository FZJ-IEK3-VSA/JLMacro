@isdefined(FW_MG) || include(joinpath(@__DIR__, "baseline_forward_more_setup.jl"))

# forward fits under a permit cap and on CO2 segments, the sequential engine on the segments

@testset "a forward fit under a permit cap" begin
    de = forward_dyn(FW_ME, FW_DYN0; gdp = FW_GDP, ets_cap = [0.98, 0.96])
    # the preset's defaults under its own strict closures
    @test isempty(forward_departures(FW_ME, de; gdp = FW_GDP))
    f = fw_fit("permit cap", fw_spec(mm = FW_ME, dyn = de, engine = :joint), FW_ME, de)
    fw_accept(f)
    fw_labour(FW_ME, f.dyn)
    e = _gc_covered(FW_ME, f.dyn, run_dynamics(deepcopy(FW_ME), f.dyn))
    @test e[2:3] ≈ [0.98, 0.96] .* FW_E0 rtol = 1e-6
end

@testset "CO2 segments: one price each, exact targets on their CO2" begin
    sp = fw_spec(mm = FW_MC, dyn = FW_DYC, segments = FW_SEGS)
    @test [i.label for i in sp.instruments] == ["productivity RegionA", "CO2 price, ets",
                                                "CO2 price, rest"]
    c = sp.instruments[3]
    @test c.driver === :carbon && c.groups == [last(FW_SEGS[2]).emitters] &&
          c.profile === :free && c.periods == 2:3
    @test [t.label for t in sp.targets] == ["product of RegionA", "CO2 of ets", "CO2 of rest"]
    @test sp.targets[2].values == [0.97, 0.94] && sp.targets[3].sd == 0
    # the segments' prices carry a flat prior unless segment_prior_sd says otherwise
    @test c.prior_sd == FORWARD_SEGMENT_PRIOR_SD && sp.instruments[1].prior_sd == 1.0
    sq = fw_spec(mm = FW_MC, dyn = FW_DYC, segments = FW_SEGS, segment_prior_sd = 0.5)
    @test sq.instruments[3].prior_sd == 0.5 && sq.instruments[1].prior_sd == 1.0
    # the households' CO2 is the region's less its sectors'
    res = run_dynamics(deepcopy(FW_MC), FW_DYC)
    x = _fc_co2(res, [FW_A], FW_D)
    @test x[1] ≈ FW_D.co2_hh[1] rtol = 1e-9
    P = "forward_calibration: "
    ps(; kw...) = fw_msg(() -> fw_spec(; mm = FW_MC, dyn = FW_DYC, kw...))
    @test ps(segments = ["ets" => ["RegionA:g2"]]) == P * "segments = [\"ets\" => \
        [\"RegionA:g2\"]]; give name => (emitters = sectors or regions for their households, \
        co2 = its CO2 over benchmark per period) pairs"
    @test ps(segments = ["x" => (emitters = ["Mars"], co2 = 0.9)]) == P * "segment x: Mars is \
        neither a sector nor a region here"
    @test ps(segments = ["x" => (emitters = [FW_A], co2 = 0.9),
                         "y" => (emitters = [FW_A], co2 = 0.9)]) == P * "segment y: RegionA is \
        in another segment; put each emitter in one"
    @test ps(segments = FW_SEGS, segment_prior_sd = Inf) == P * "segment_prior_sd = Inf; give \
        a positive finite prior sd for the segments' fitted prices"
    @test ps(segment_prior_sd = 0.5) == P * "segment_prior_sd sets the prior of the segments' \
        fitted prices, and this fit prices none: it gives no segments; drop it"
    @test ps(segments = ["x" => (emitters = ["RegionB:g1"], co2 = 0.9)]) == P * "segment x: \
        RegionB:g1 carries co2_price; price an emitter by its path or by its segment, not both"
    @test ps(segments = ["x" => (emitters = [FW_A], co2 = [0.9])]) == P * "segment x's co2 = \
        [0.9]; give one number or one per period 2:3, 2 of them"
    # the design refuses a build that does not price carbon by path
    @test fw_msg(() -> baseline_design(fw_spec(segments = FW_SEGS), FW_MM, FW_DYN)) ==
          "instrument \"CO2 price, ets\": carbon cannot move here: it moves CO2 prices by \
          path, which carbon = :none does not build; build with ModelOptions(carbon = :tax)"
end

@testset "a forward fit of two CO2 segments beside a given price" begin
    f = fw_fit("CO2 segments", fw_spec(mm = FW_MC, dyn = FW_DYC, segments = FW_SEGS,
                                       engine = :joint), FW_MC, FW_DYC)
    FW_JOINT["CO2 segments"] = f
    fw_accept(f)
    fw_labour(FW_MC, f.dyn)
    p(s) = [f.dyn.carbon_price(s, t) for t in 1:FW_T]
    @test p("RegionA:g2") == p("RegionA:g4") && p("RegionA:g0") == p("RegionA:g5")
    @test p("RegionA:g0") == [f.dyn.carbon_price_hh(FW_A, t) for t in 1:FW_T]
    @test p("RegionB:g1") == [0.0, 1e-8, 2e-8]
    # prices from zero, rising
    @test 0 < p("RegionA:g2")[2] < p("RegionA:g2")[3] && 0 < p("RegionA:g0")[2]
    println("CO2 segments: prices of ets ", p("RegionA:g2"), ", of rest ", p("RegionA:g0"))
end

@testset "the sequential engine: $name" for (name, kw) in (
        ("CO2 segments", (mm = FW_MC, dyn = FW_DYC, segments = FW_SEGS)),)
    fw_sequential(name, kw)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
