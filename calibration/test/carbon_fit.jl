@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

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

@testset "permit revenue by shares: check_growth balanced, a CO2 fit converges" begin
    mm = pr_build(; PR_REG..., carbon = :ets, ets_clearing = :auxiliary,
                  permit_revenue = :cap_share, baseline_scale = true)
    dy = dynoff(; n_periods = 4, ets_cap = t -> 0.95 * PR_E, ets_cap_index = :scale)
    c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = (FUNDS_NOTE,))
    @test c.ok === true && c.balanced && isempty(c.laws.law)
    mf = pr_build(; PR_REG..., carbon = :ets, ets_clearing = :auxiliary,
                  permit_revenue = :cap_share, emission_factors = true)
    dyn = dynoff(; n_periods = 4, ets_cap = t -> 0.95 * PR_E)
    s = PR_S[argmax(carbon_base(PR_D, mf.opts))]
    ro = readout_ratio(readout(:sectoral, :co2; sector = s),
                       readout(:sectoral, :output; sector = s))
    plain = test_warns(() -> run_dynamics(deepcopy(mf), dyn); allow = (FUNDS_NOTE,))
    v = readout_values(ro, plain, mf, dyn)[1] .* [0.95, 0.9, 0.85]
    sp = BaselineSpec(; instruments = [Instrument(driver = :emission_factor, sector = s,
                                                  profile = :free)],
                      targets = [Target(readout = ro, periods = 2:4, values = v)],
                      frame = :none, uncertainty = :none)
    f = test_warns(() -> fit_baseline(sp, mf, dyn),
                   r"^frame = :none: no scale index follows the fitted paths";
                   allow = (FUNDS_NOTE,))
    @test f.status === :converged && f.met && all(f.targets.met)
    println("fit with permit revenue by shares: $(f.evaluations) runs, $(f.iterations) Jacobians")
end
