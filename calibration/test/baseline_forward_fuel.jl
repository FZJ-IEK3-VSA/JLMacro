@isdefined(FW_D) || include(joinpath(@__DIR__, "baseline_forward_setup.jl"))

# the forward preset's fuel account: the reference's emission coefficients by fuel and sector
const FF_APP =
    r"^fuel_account = :apportioned prices [\d.]+ of benchmark emissions on the fuel legs, "
const FF_TAB = r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; "
const FF_LEON =
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg"
# the departure of a table account that leaves fuel buyers' CO2 on output
const FF_DEP = "carbon_levy = :fuel leaves 0.98 of benchmark emissions of sectors that buy a fuel \
    good on output, the fuel account not carrying them, and the reference " * "prices them on \
    each fuel; use forward_options(fuel_account = :apportioned), or a table whose fuel account \
    carries them"
"A build of the preset's options `o` on the small table, the account's notice `note` asserted."
ff_build(o, note) = test_warns(() -> build(FW_D, ModelOptions(; o...)), note;
                               allow = (AUTO_EMISSIONS..., FF_LEON))
const FF_ME = ff_build(forward_options(carbon = :cap), FF_APP)

@testset "forward_options: the fuel account, apportioned under a cap" begin
    @test forward_options(carbon = :cap).fuel_account === :apportioned
    for o in (forward_options(), forward_options(carbon = :prices),
              forward_options(carbon = :prices, carbon_levy = :fuel),
              forward_options(carbon = :cap, carbon_levy = :output))
        @test !haskey(o, :fuel_account) && !haskey(o, :fuel_carbon)
    end
    @test forward_options(carbon = :prices, carbon_levy = :fuel,
                          fuel_account = :apportioned).fuel_account === :apportioned
    w = Dict("g0" => 1.0, "g1" => 0.1, "g2" => 0.5, "g3" => 0.2)
    @test forward_options(carbon = :cap, fuel_carbon = w).fuel_carbon == w
    P = "forward_options: "
    @test fw_msg(() -> forward_options(fuel_account = :apportioned)) == P * "fuel_account = \
        :apportioned puts CO2 on the fuel legs, and carbon_levy = :output prices none; set \
        carbon_levy = :fuel"
    @test fw_msg(() -> forward_options(carbon = :cap, fuel_account = :table, fuel_carbon = w)) ==
          P * "fuel_carbon weighs the fuel goods of fuel_account = :apportioned; set it, or drop \
          fuel_carbon"
    @test fw_msg(() -> forward_options(carbon = :cap, fuel_account = :x)) == P * "unknown \
        fuel_account :x; pick from :auto, :table, :apportioned"
end

@testset "the default cap preset: the reference's closure in substance, under strict closures" begin
    @test (FF_ME.opts.carbon_levy, FF_ME.opts.fuel_account, FF_ME.opts.permit_revenue) ==
          (:fuel, :apportioned, :cap_share)
    f = fuel_shares(FW_D, FF_ME.opts)
    @test f.buyers == f.nofuel == 0
    @test f.table + f.moved ≈ 1 rtol = 1e-14
    de = forward_dyn(FF_ME, FW_DYN0; gdp = FW_GDP, ets_cap = [0.98, 0.96])
    @test isempty(forward_departures(FF_ME, de; gdp = FW_GDP))
    sp = forward_calibration(FF_ME, de; gdp = FW_GDP, uncertainty = :none, engine = :joint)
    @test isempty(sp.notes)
    fit = fw_fit("permit cap, the preset's defaults", sp, FF_ME, de)
    fw_accept(fit)
    e = _gc_covered(FF_ME, fit.dyn, run_dynamics(deepcopy(FF_ME), fit.dyn))
    @test e[2:3] ≈ [0.98, 0.96] .* sum(FW_D.co2) rtol = 1e-6
end

@testset "the table's account under a cap: a departure with its share and remedy" begin
    mt = ff_build(forward_options(carbon = :cap, fuel_account = :table), FF_TAB)
    de = forward_dyn(mt, FW_DYN0; gdp = FW_GDP, ets_cap = [0.98, 0.96])
    @test forward_departures(mt, de; gdp = FW_GDP) == [FF_DEP]
    @test fw_msg(() -> forward_calibration(mt, de; gdp = FW_GDP, uncertainty = :none)) ==
          "forward_calibration: closures = :strict, and this build departs from the forward \
          calibration's closure: $FF_DEP; or set closures = :any"
    sp = forward_calibration(mt, de; gdp = FW_GDP, uncertainty = :none, closures = :any)
    @test sp.notes == ["forward_calibration: closures = :any: the build departs from the \
        forward calibration's closure: $FF_DEP"]
    # a carbon price on the table's account is a departure alike
    mp = ff_build(forward_options(carbon = :prices, carbon_levy = :fuel), FF_TAB)
    dp = forward_dyn(mp, FW_DYN0; gdp = FW_GDP, co2_price = [FW_B => [1e-8, 2e-8]])
    @test forward_departures(mp, dp; gdp = FW_GDP) == [FF_DEP]
end

@testset "a sector buying no fuel good: a note of its share, no departure" begin
    o = ModelOptions(; forward_options(carbon = :cap)...)
    w = fuel_weights(FW_D, o)
    j = findfirst(==("RegionA:g4"), FW_D.sectors)
    Z, Q = copy(FW_D.Z0), copy(FW_D.qcarb)
    Z[[i for i in eachindex(FW_D.sectors) if !isnan(w[FW_D.base_of[i]])], j] .= 0.0
    Q[:, j] .= 0.0
    dz = _with(FW_D; Z0 = Z, qcarb = Q)
    s = round(FW_D.co2[j] / sum(FW_D.co2); sigdigits = 2)
    c = _fc_coverage(dz, o)
    @test c.dep === nothing
    @test c.note == "forward_calibration: carbon_levy = :fuel leaves $s of benchmark emissions on \
        output in sectors that buy no fuel good, emissions no fuel leg carries"
    # on the table's account the buyers' share departs, and the sector's is still a note
    ct = _fc_coverage(dz, ModelOptions(; forward_options(carbon = :cap, fuel_account = :table)...))
    @test startswith(ct.dep, "carbon_levy = :fuel leaves 0.98 of benchmark emissions") &&
          ct.note == c.note
    @test _fc_coverage(FW_D, ModelOptions(; forward_options(carbon = :prices)...)) ==
          (dep = nothing, note = nothing)
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
