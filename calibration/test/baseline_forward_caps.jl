@isdefined(FW_MG) || include(joinpath(@__DIR__, "baseline_forward_more_setup.jl"))

# the segments as caps clearing in the model, the households of RegionA on their fuel
const FW_HHF = r"^household_emissions = :fuel: fuel is under half of the household's purchases"
# on the output base, levied: the caps' equilibrium is then the fitted prices'
const FW_SOPTS = forward_options(carbon = :cap, segments = FW_SEGS, data = FW_D,
                                 carbon_levy = :output, permit_revenue = :levied)
const FW_MS = test_warns(() -> build(FW_D, ModelOptions(; FW_SOPTS...)), FW_HHF)
const FW_PB = [FW_B => [1e-8, 2e-8]]
const FW_DYS = forward_dyn(FW_MS, FW_DYN0; gdp = FW_GDP, segments = FW_SEGS, co2_price = FW_PB)
# the same segments by fitted prices, the households on their fuel too
const FW_MF = test_warns(() -> build(FW_D, ModelOptions(; forward_options(carbon = :prices,
    carbon_households = true)..., household_emissions = :fuel)), FW_HHF)
const FW_DYF = forward_dyn(FW_MF, FW_DYN0; gdp = FW_GDP, co2_price = FW_PB)

@testset "segments as caps: the options, the caps in kg, the refusals" begin
    g = FW_SOPTS.ets_segments
    @test [x.name for x in g] == ["ets", "rest"] && g[2].households == [FW_A] &&
          g[2].sectors == ["RegionA:g0", "RegionA:g1", "RegionA:g5"]
    @test (FW_SOPTS.carbon, FW_SOPTS.ets_clearing, FW_SOPTS.carbon_hh,
           FW_SOPTS.household_emissions) == (:ets, :auxiliary, true, :fuel)
    @test !haskey(FW_SOPTS, :cbam_segment)
    @test forward_options(carbon = :cap, segments = FW_SEGS[1:1], data = FW_D,
                          cbam_segment = "ets").cbam_segment == "ets"
    @test !haskey(forward_options(carbon = :cap, segments = FW_SEGS[1:1], data = FW_D),
                  :household_emissions)
    base = [sum(FW_D.co2[indexin(x.sectors, FW_D.sectors)]) for x in g] .+ [0, FW_D.co2_hh[1]]
    @test [FW_DYS.ets_segment_cap(n, t) for n in ("ets", "rest"), t in 1:3] ≈
          base .* [1 0.97 0.94; 1 0.99 0.98] rtol = 1e-15
    @test FW_DYS.ets_segment_index == Dict("ets" => :fixed, "rest" => :fixed)
    @test FW_DYS.carbon_price("RegionB:g4", 3) == 2e-8 && FW_DYS.carbon_price("RegionA:g2", 3) == 0
    @test forward_departures(FW_MS, FW_DYS; gdp = FW_GDP) == [FW_OUTB, FW_LEVD]
    # the preset's defaults on the segments are the reference's, which strict closures admit
    md = test_warns(() -> build(FW_D, ModelOptions(; forward_options(carbon = :cap,
        segments = FW_SEGS, data = FW_D)...)), FW_HHF; allow = FW_FUELN)
    dd = forward_dyn(md, FW_DYN0; gdp = FW_GDP, segments = FW_SEGS, co2_price = FW_PB)
    @test (md.opts.carbon_levy, md.opts.permit_revenue) == (:fuel, :cap_share)
    @test isempty(forward_departures(md, dd; gdp = FW_GDP))
    @test [i.label for i in fw_spec(mm = md, dyn = dd, segments = FW_SEGS).instruments] ==
          ["productivity RegionA"]
    @test forward_departures(FW_MS, _with(FW_DYS; ets_segment_index = Dict("ets" => :scale));
                             gdp = FW_GDP) == [FW_OUTB, FW_LEVD, "ets_segment_index = :scale \
        moves the caps of ets with the economy, and the reference caps are tonnes; set \
        ets_segment_index to :fixed for each, as forward_dyn's segments does"]
    P, D = "forward_options: ", "forward_dyn: "
    @test fw_msg(() -> forward_options(carbon = :prices, segments = FW_SEGS, data = FW_D)) ==
          P * "segments caps the emitters of carbon = :cap; under carbon = :prices give \
          segments to forward_calibration, which fits each segment's CO2 price; set carbon = \
          :cap, or drop segments here"
    @test fw_msg(() -> forward_options(carbon = :cap, segments = FW_SEGS)) == P * "segments \
        sorts each emitter into a sector or a region's households by the table; give data, the \
        loaded table"
    @test fw_msg(() -> forward_options(carbon = :cap, cbam_segment = "ets")) == P * "cbam_segment \
        names the segment whose permit price the border duty levies; give segments"
    pd(m; kw...) = fw_msg(() -> forward_dyn(m, FW_DYN0; gdp = FW_GDP, kw...))
    @test pd(FW_MS; co2_price = ["RegionA:g2" => 1e-8]) == D * "co2_price prices RegionA:g2, \
        which segment ets prices from its cap; price the emitters no segment covers"
    @test pd(FW_MS; co2_price_hh = [FW_A => 1e-8]) == D * "co2_price_hh prices the households of \
        RegionA, which segment rest prices from its cap; price the emitters no segment covers"
    @test pd(FW_MS; co2_price_hh = [FW_B => [0.0, 1e-8]]) === nothing
    # with both regions' households in a segment, the first region is named
    s2 = [FW_SEGS[1], "rest" => (emitters = [FW_SEGS[2][2].emitters; FW_B], co2 = [0.99, 0.98])]
    m2 = test_warns(() -> build(FW_D, ModelOptions(; forward_options(carbon = :cap, segments = s2,
        data = FW_D, carbon_levy = :output, permit_revenue = :levied)...)), FW_HHF)
    for ps in ([FW_B => 1e-8, FW_A => 1e-8], [FW_A => 1e-8, FW_B => 1e-8])
        @test pd(m2; co2_price_hh = ps) == D * "co2_price_hh prices the households of RegionA, \
            which segment rest prices from its cap; price the emitters no segment covers"
    end
    @test pd(FW_MS; ets_cap = 0.9) == D * "ets_cap sets one permit cap, and this build splits it \
        into ets_segments; give segments, a CO2 level per segment"
    @test pd(FW_ME; segments = FW_SEGS) == D * "segments caps the build's ets_segments, and this \
        build has none; build with forward_options(carbon = :cap, segments, data)"
    @test pd(FW_MS; segments = FW_SEGS[1:1]) == D * "segments names ets with their emitters, and \
        the build's ets_segments are ets, rest with theirs; give the segments the build was made \
        with"
    # the caps clear in the model, so the spec prices no segment
    sp = fw_spec(mm = FW_MS, dyn = FW_DYS, segments = FW_SEGS, closures = :any)
    @test [i.label for i in sp.instruments] == ["productivity RegionA"]
    @test [t.label for t in sp.targets] == ["product of RegionA"]
    @test fw_msg(() -> fw_spec(mm = FW_MS, dyn = FW_DYN, segments = FW_SEGS,
                               closures = :any)) == "forward_\
        calibration: the build caps its segments, and dyn gives no ets_segment_cap; set it with \
        forward_dyn(...; segments)"
    off = _with(FW_DYS; ets_segment_cap = (n, t) -> 1.01 * FW_DYS.ets_segment_cap(n, t))
    @test fw_msg(() -> fw_spec(mm = FW_MS, dyn = off, segments = FW_SEGS,
                               closures = :any)) == "forward_\
        calibration: segment ets's cap in dyn is not its co2 times its benchmark CO2, held fixed; \
        set it with forward_dyn(...; segments)"
    @test fw_msg(() -> fw_spec(mm = FW_MS, dyn = FW_DYS, segments = FW_SEGS, closures = :any,
                               segment_prior_sd = 0.5)) == "forward_calibration: \
        segment_prior_sd sets the prior of the segments' fitted prices, and this fit prices \
        none: the build's caps clear them; drop it"
end

# a segment's fitted price has a flat prior, so both forms penalise the productivities alone
@testset "segments by fitted prices and by caps: one baseline, engine $eng" for
        eng in (:joint, :sequential)
    ff = fw_fit("segments by fitted prices, $eng",
                fw_spec(mm = FW_MF, dyn = FW_DYF, segments = FW_SEGS, engine = eng), FW_MF, FW_DYF)
    fs = fw_fit("segments by caps, $eng",
                fw_spec(mm = FW_MS, dyn = FW_DYS, segments = FW_SEGS, engine = eng,
                        closures = :any), FW_MS, FW_DYS)
    @test ff.design.spec.frame === fs.design.spec.frame === :linked
    fw_accept(ff)
    fw_accept(fs)
    rs = run_dynamics(deepcopy(FW_MS), fs.dyn)
    @test all(rs.ets.residual[rs.ets.period .>= 2] .<= 1e-12)
    gp = maximum(abs(ff.dyn.carbon_price(first(last(x).emitters), t) /
                     only(rs.ets.permit_price[(rs.ets.segment .== first(x)) .&
                                              (rs.ets.period .== t)]) - 1)
                 for x in FW_SEGS, t in 2:FW_T)
    gq = maximum(abs(getfield(ff.dyn, v)(s, t) / getfield(fs.dyn, v)(s, t) - 1)
                 for v in (:phil, :phik, :phim), s in fw_gross(fs), t in 2:FW_T)
    println("segments by fitted prices against caps, $eng: prices apart by $gp, \
        productivities by $gq")
    @test gp <= 1e-6 && gq <= 1e-6
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
