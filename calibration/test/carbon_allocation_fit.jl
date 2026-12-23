@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const CA_D = load_data(datadir("example_small"))
const CA_S, CA_R = CA_D.sectors, CA_D.regions
const CA_E = sum(CA_D.co2)
const CA_CB = carbon_base(CA_D, ModelOptions(carbon = :ets))
# the two largest emitters of the first two regions; the first gets the free permits
const CA_J = (j = [j for ri in 1:2 for j in sectors_in(CA_D, ri)];
              j[sortperm(CA_CB[j]; rev = true)[1:2]])
const CA_ONE = CA_S[CA_J[1]]

# the notices of a fuel-levy build on the small table
const CA_FUELN = (
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg",
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$")

"A build of the small table under `kw`, a fuel levy's notices asserted."
ca_build(; kw...) = test_warns(() -> build(CA_D, ModelOptions(; kw...)),
                               (get(kw, :carbon_levy, :output) === :fuel ? CA_FUELN : ())...;
                               allow = AUTO_EMISSIONS)

"Allocation `al` on a cap cleared by `clr`, with options `kw`."
ca_opts(al, clr; kw...) = (carbon = :ets, ets_clearing = clr, ets_allocation = al, kw...)

"Shares `x` free to CA_ONE from period 2, as ets_free reads them."
ca_free(x = 0.5) = (s, t) -> s == CA_ONE && t >= 2 ? x : 0.0

"The refusal or stop message of f, or the empty string."
ca_msg(f) = try
    f(); ""
catch e
    e isa Refusal || e isa RunStop || rethrow()
    e.msg
end

@testset "a fit through a build that gives permits free: CO2 met, path prices refused: $al" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded)
    mm = ca_build(; ca_opts(al, :auxiliary; emission_factors = true)...)
    dyn = dynoff(; n_periods = 4, ets_cap = t -> 0.95 * CA_E, ets_free = ca_free())
    s = CA_S[CA_J[2]]
    ro = readout_ratio(readout(:sectoral, :co2; sector = s), readout(:sectoral, :output;
                                                                     sector = s))
    plain = test_warns(() -> run_dynamics(deepcopy(mm), dyn); allow = (FUNDS_NOTE,))
    v = readout_values(ro, plain, mm, dyn)[1] .* [0.95, 0.9, 0.85]
    sp = BaselineSpec(; instruments = [Instrument(driver = :emission_factor, sector = s,
                                                  profile = :free)],
                      targets = [Target(readout = ro, periods = 2:4, values = v)],
                      frame = :none, uncertainty = :none)
    f = test_warns(() -> fit_baseline(sp, mm, dyn),
                   r"^frame = :none: no scale index follows the fitted paths";
                   allow = (FUNDS_NOTE,))
    @test f.status === :converged && f.met && all(f.targets.met)
    println("fit with $al free permits: $(f.evaluations) runs, $(f.iterations) Jacobians")
    res = test_warns(() -> run_dynamics(deepcopy(mm), f.dyn); allow = (FUNDS_NOTE,))
    @test readout_values(ro, res, mm, f.dyn)[2:4] ≈ v rtol = 1e-6
    @test all(res.sectoral.free_value[res.sectoral.sector .== CA_ONE][2:4] .> 0)
    # a path price on an emitter the cap prices is refused as on an auctioned build
    ip = BaselineSpec(; instruments = [Instrument(driver = :carbon_price, sector = s)],
                      targets = sp.targets, frame = :none, uncertainty = :none)
    @test ca_msg(() -> baseline_design(ip, mm, dyn)) == "instrument \"carbon_price #1\": \
        carbon_price cannot move here: it moves CO2 prices by path, which carbon = :ets clears \
        from its permit cap; build with ModelOptions(carbon = :tax)"
end
