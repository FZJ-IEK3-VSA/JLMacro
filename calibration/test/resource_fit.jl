@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the resource endowment as a baseline instrument, and the forward preset's carriers held by it
const RF_D = load_data(datadir("example_small"))
const RF_A = RF_D.regions[1]
const RF_J = "RegionA:g2"
const RF_KW = (resource_share = Dict(RF_J => 0.3), resource_esub = 0.6)
const RF_MM = build(RF_D, ModelOptions(; RF_KW..., baseline_scale = true))
const RF_DYN = dynoff(n_periods = 4)
const RF_PRICE = readout(:sectoral, :price; sector = RF_J)
const RF_COST = DataFrame(case = String[], parameters = Int[], runs = Int[], jacobians = Int[],
                          seconds = Float64[], met = Bool[])

"The refusal message of f, or nothing."
rf_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

rf_spec(ins, tg; kw...) = BaselineSpec(; instruments = collect(Instrument, ins),
                                       targets = collect(Target, tg), uncertainty = :none, kw...)

"The fit of `sp`, tabled under `name`."
function rf_fit(name, sp, mm, dyn)
    t = time()
    f = fit_baseline(sp, mm, dyn)
    push!(RF_COST, (name, length(f.p), f.evaluations, f.iterations,
                    round(time() - t; digits = 1), f.met))
    return f
end

@testset "a fit recovers a known endowment path from the resource's price" begin
    ins = [Instrument(driver = :resource, sector = RF_J, prior_sd = 10.0)]
    p = [0.03]
    tg0 = [Target(readout = RF_PRICE, periods = 2:4, values = 1.0)]
    ds = baseline_design(rf_spec(ins, tg0), RF_MM, RF_DYN)
    wd = baseline_dyn(ds, RF_DYN, p)
    lv = baseline_levels(ds, RF_DYN, p)
    @test all(lv.field .=== :resource_supply) && all(lv.key .== Ref((RF_J,)))
    @test [wd.resource_supply(RF_J, t) for t in 1:4] ≈ exp.(0.03 .* (0:3)) rtol = 1e-14
    y = baseline_read(ds, run_dynamics(deepcopy(RF_MM), wd), RF_MM, RF_DYN)
    @test maximum(abs.(y .- 1)) > 1e-3
    tg = [Target(readout = RF_PRICE, periods = 2:4, values = y)]
    f = rf_fit("endowment path", rf_spec(ins, tg), RF_MM, RF_DYN)
    @test f.status === :converged && f.met
    @test abs(f.p[1] - p[1]) < 1e-6
    @test f.dyn.resource_supply(RF_J, 4) ≈ exp(0.09) rtol = 1e-5
end

@testset "the resource instrument refuses a build or sector without one" begin
    ins = [Instrument(driver = :resource, sector = RF_J, prior_sd = 10.0)]
    tg = [Target(readout = RF_PRICE, periods = 2:4, values = 1.0)]
    plain = build(RF_D, ModelOptions(baseline_scale = true))
    @test rf_msg(() -> baseline_design(rf_spec(ins, tg), plain, RF_DYN)) == "instrument \
        \"resource #1\": resource cannot move here: it drives a natural resource's endowment, \
        and this build has none; build with ModelOptions(resource_share = ...)"
    bad = [Instrument(driver = :resource, sector = "RegionA:g1", prior_sd = 10.0,
                      inert = :refuse)]
    @test rf_msg(() -> baseline_design(rf_spec(bad, tg), RF_MM, RF_DYN)) == "instrument \
        \"resource #1\": resource is inert on RegionA:g1, which has no natural resource in the \
        benchmark; drop it from the selection"
end

# the forward preset on a build with a natural resource in the carrier
const RF_FMM = build(RF_D, ModelOptions(; forward_options()..., RF_KW...))
const RF_FDYN = forward_dyn(RF_FMM, dynoff(n_periods = 3, report_detail = :extended);
                            gdp = [RF_A => 0.02])
rf_fw(mm, dyn; kw...) = forward_calibration(mm, dyn; gdp = [RF_A => 0.02], uncertainty = :none,
                                            energy = [RF_J => 0.0], kw...)

@testset "forward_calibration: the carrier's price held by productivity or by its resource" begin
    pr = rf_fw(RF_FMM, RF_FDYN)
    rs = rf_fw(RF_FMM, RF_FDYN; carriers = :resource, closures = :any)
    @test rf_msg(() -> rf_fw(RF_FMM, RF_FDYN; carriers = :resource)) == "forward_calibration: \
        closures = :strict, and this build departs from the forward calibration's closure: " *
        "carriers = :resource holds the carriers' prices by their natural resources' endowments, " *
        "and the reference holds them by their productivity, the endowments exogenous; use \
        carriers = :productivity; or set closures = :any"
    @test rs.notes == ["forward_calibration: closures = :any: the build departs from the \
        forward calibration's closure: carriers = :resource holds the carriers' prices by their " *
        "natural resources' endowments, and the reference holds them by their productivity, " *
        "the endowments exogenous; use carriers = :productivity"]
    @test [i.label for i in pr.instruments] == ["productivity RegionA",
                                                "carriers' productivity RegionA"]
    @test [i.driver for i in pr.instruments] == [:gross, :gross]
    @test isempty(pr.notes)
    @test [i.label for i in rs.instruments] == ["productivity RegionA",
                                                "carriers' resource RegionA"]
    @test [i.driver for i in rs.instruments] == [:gross, :resource]
    @test RF_J in rs.instruments[1].sector && !(RF_J in pr.instruments[1].sector)
    @test only(rs.instruments[2].sector) == RF_J
    @test forward_departures(RF_FMM, RF_FDYN; gdp = [RF_A => 0.02]) == String[]
    @test forward_departures(RF_FMM, RF_FDYN; gdp = [RF_A => 0.02], energy = [RF_J => 0.0]) ==
          String[]
    @test forward_departures(RF_FMM, RF_FDYN; gdp = [RF_A => 0.02], carriers = :resource) ==
          ["carriers = :resource holds the carriers' prices by their natural resources' \
            endowments, and the reference holds them by their productivity, the endowments \
            exogenous; use carriers = :productivity"]
    for (name, sp) in (("carriers = :productivity", pr), ("carriers = :resource", rs))
        f = rf_fit(name, sp, RF_FMM, RF_FDYN)
        @test f.status === :converged && f.met
        res = run_dynamics(deepcopy(RF_FMM), f.dyn)
        q = res.sectoral[res.sectoral.sector .== RF_J, :price]
        @test q ≈ fill(q[1], 3) rtol = 1e-5
    end
end

# a carrier without a resource: the reference's extractive sectors each have one
const RF_BARE = "energy names RegionA:g2 as primary-energy carriers, with no natural resource, \
    and the reference's carriers each have one, " * "set against their other inputs at an \
    elasticity of 0.6; give each resource_share and resource_esub"

@testset "forward_calibration: a carrier with no resource departs from the reference" begin
    mm = build(RF_D, ModelOptions(; forward_options()...))
    dy = forward_dyn(mm, dynoff(n_periods = 3, report_detail = :extended); gdp = [RF_A => 0.02])
    @test forward_departures(mm, dy; gdp = [RF_A => 0.02], energy = [RF_J => 0.0]) == [RF_BARE]
    @test rf_msg(() -> rf_fw(mm, dy)) == "forward_calibration: closures = :strict, and this \
        build departs from the forward calibration's closure: " * RF_BARE * "; or set closures \
        = :any"
    @test rf_fw(mm, dy; closures = :any).notes == ["forward_calibration: closures = :any: the \
        build departs from the forward calibration's closure: " * RF_BARE]
    @test rf_msg(() -> rf_fw(mm, dy; carriers = :resource,
                                  closures = :any)) == "forward_calibration: carriers = \
        :resource holds the price of RegionA:g2 by its natural resource's endowment, and the \
        build gives it none; give it one by resource_share, or set carriers = :productivity"
    @test rf_msg(() -> rf_fw(mm, dy; carriers = :land)) == "forward_calibration: unknown \
        carriers :land; pick from :productivity, :resource"
end

# the notices of the cap's fuel base on the small table
const RF_FUELN = (
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg",
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$",
    r"^fuel_account = :apportioned prices [\d.]+ of benchmark emissions on the fuel legs, ")

@testset "forward_calibration under a cap: carriers with a resource fit under strict" begin
    o = ModelOptions(; forward_options(carbon = :cap)..., resource_esub = 0.6,
                     resource_share = Dict("g1" => 0.3, "g2" => 0.3))
    mm = test_warns(() -> build(RF_D, o), RF_FUELN[[1, 3]]...;
                    allow = (AUTO_EMISSIONS..., RF_FUELN[2]))
    @test (mm.opts.carbon, mm.opts.carbon_levy, mm.opts.fuel_account) == (:ets, :fuel, :apportioned)
    dy = forward_dyn(mm, dynoff(n_periods = 3, report_detail = :extended); gdp = [RF_A => 0.02],
                     ets_cap = [0.97, 0.95])
    @test isempty(forward_departures(mm, dy; gdp = [RF_A => 0.02], energy = [RF_J => 0.0]))
    sp = rf_fw(mm, dy)
    @test isempty(sp.notes)
    f = rf_fit("cap, carriers with a resource", sp, mm, dy)
    @test f.status === :converged && f.met
    res = run_dynamics(deepcopy(mm), f.dyn)
    q = res.sectoral[res.sectoral.sector .== RF_J, :price]
    @test q ≈ fill(q[1], 3) rtol = 1e-5
end

show(stdout, RF_COST; allrows = true, summary = false, eltypes = false)
println()
