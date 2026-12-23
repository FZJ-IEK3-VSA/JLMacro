@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# each mechanism family solved under the default anchor = :require and lagged indexation
const AD_S = load_data(datadir("example_small"))
const AD_B = load_data(datadir("example_big"))
const AD_SL = les_data(datadir("example_small"))
const AD_OPEN = load_data(datadir("small_open"))
const AD_GEN = load_data(datadir("small_generation"))
const AD_ACC = test_warns(() -> load_data(datadir("example_big"); consumption_prices = :basic,
                                          profit_income = :accounts),
                          r"^profit_income = :accounts: no usable sector accounts for RoW;";
                          allow = LOAD_NOTES)

# the notices of the fuel base the carbon cases choose
const AD_HHFUEL =
    r"^household_emissions = :fuel: fuel is under half of the household's purchases of the goods carrying its CO2 in .+, so that CO2 and its levy move with the whole good$"
const AD_ESSLEG =
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg with no substitution margin above it$"
const AD_FUELLEGS =
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$"

"Three periods under the default anchor, productivity 1% down from period 2."
ad_dyn(; kw...) = DynOptions(; n_periods = 3, phil = (s, t) -> t >= 2 ? 0.99 : 1.0, kw...)

"`mo` on `d` under the default anchor, raising `warns`: solved, benchmark kept, index held."
function ad_solved(d, mo, dk = (;); acts = true, warns = ())
    run() = (m = build(d, ModelOptions(; mo...)); (m, run_dynamics(m, ad_dyn(; dk...))))
    # the notices on the shipped data go to the file's log check
    mm, res = isempty(warns) ? run() : test_warns(run, warns...)
    @test maximum(res.agg.period) == 3
    @test maximum(abs.(res.sectoral.output[res.sectoral.period .== 1] .- 1)) < 1e-9
    # the scale acts wherever the closure pins no index of its own
    @test (haskey(MPSGE.object_dict(mm.m), :ANCW) && value(mm.m[:ANCW]) == 1.0) == acts
    w = vec(sum(d.cons0, dims = 2)) ./ sum(d.cons0)
    idx(t) = sum(w .* res.sectoral[res.sectoral.period .== t, :price])
    # acting, it holds the world consumer index: measured within 1.4e-15
    acts && @test all(abs(idx(t) - 1) < 1e-12 for t in 1:3)
    return res
end

@testset "under the default anchor: production forms and nests" begin
    ad_solved(AD_S, (production = :linear,))
    ad_solved(AD_S, (production = :leontief_adapted, esub_ne = :ces))
    ad_solved(AD_B, (trade = :mrio, production = :klems, klems_nesting = :nested,
                     klems_materials = :all, skills = true, skill_nesting = :nested,
                     klems_values = :sector))
    ad_solved(AD_GEN, (trade = :mrio, production = :klems, generation_nest = :technology))
    ad_solved(AD_S, (productivity_form = :quantity,), (phim = (s, t) -> t >= 2 ? 1.05 : 1.0,))
end

@testset "under the default anchor: trade and origin nests" begin
    ad_solved(AD_S, (trade = :mrio, mrio_external = :internalise))
    ad_solved(AD_S, (trade = :mrio, armington = :cell, armington_parent = :first))
    ad_solved(AD_B, (trade = :mrio, armington = :cell, armington_values = :filled))
    ad_solved(AD_B, (trade = :mrio, armington = :cell, armington_values = :product))
    # the open table's rest of the world prices the level, so no scale is built
    ad_solved(AD_OPEN, (export_nesting = :region,); acts = false)
    ad_solved(AD_OPEN, (export_agents = :region, export_lever = :own,
                        external = fixed_real_exchange(scope = :regional)); acts = false)
end

@testset "under the default anchor: carbon prices, levies and permits" begin
    # at most a 5 per cent ad-valorem rate on output
    p = 0.05 / maximum(AD_S.co2 ./ AD_S.x0)
    cp = (carbon_price = (s, t) -> t >= 2 ? p : 0.0,)
    hh = (carbon = :tax, carbon_hh = true, household_emissions = :fuel)
    ad_solved(AD_S, (hh..., carbon_levy = :fuel, government_carbon = :levied), cp;
              warns = (AD_HHFUEL, AD_ESSLEG, AD_FUELLEGS))
    ad_solved(AD_S, (hh..., government_carbon = :outside), cp; warns = (AD_HHFUEL,))
    cap = (ets_cap = t -> 0.97 * sum(AD_S.co2),)
    for a in (:grandfathered, :emissions_based, :refunded)
        ad_solved(AD_S, (carbon = :ets, ets_allocation = a), cap)
    end
    ad_solved(AD_S, (carbon = :ets, ets_allocation = :output_based, permit_revenue = :cap_share,
                     public_agents = :regional), (cap..., free_booking = :net))
end

@testset "under the default anchor: tax rates read from the accounts" begin
    ad_solved(AD_B, (trade = :mrio, public_agents = :regional, income_tax = :data,
                     benefit_share = :data, capital_tax = :accounts))
    ad_solved(AD_B, (trade = :mrio, capital_tax = :accounts_level))
    ad_solved(AD_B, (trade = :mrio, income_tax = :data, income_tax_scaling = :disposable))
    ad_solved(AD_B, (trade = :mrio, fiscal = :balanced, fiscal_tax_floor = :scaled))
end

@testset "under the default anchor: the corporate account and ownership" begin
    ad_solved(AD_ACC, (trade = :mrio, corporate_account = :accounts_level))
    ad_solved(AD_ACC, (trade = :mrio, corporate_account = :accounts,
                       corporate_saving = :enterprise, corporate_cfc = :retention,
                       corporate_cfc_basis = :surplus, corporate_distribution = :net,
                       corporate_tax_basis = :residence))
    ad_solved(AD_ACC, (trade = :mrio, household = :rule, corporate_account = :accounts,
                       corporate_saving = :pool))
    ad_solved(AD_ACC, (trade = :mrio, capital_ownership = :data, portfolio_income = :yield))
end

@testset "under the default anchor: participation, heads and benefit weights" begin
    ad_solved(AD_S, (skills = true, participation = :by_skill))
    tiers = (trade = :mrio, skills = true, labour_slack = :by_skill, benefit_rule = :replacement)
    ad_solved(AD_B, (tiers..., heads_basis = :demand_billed, ur_aggregate = :heads,
                     benefit_aggregate = :wage_bill), (passive_unemployment = :benchmark,))
    ad_solved(AD_B, (tiers..., benefit_aggregate = :heads))
end

@testset "under the default anchor: saving and consumption" begin
    ad_solved(AD_ACC, (trade = :mrio, propensity_source = :accounts,
                       observed_saving = :disposable))
    ad_solved(AD_ACC, (trade = :mrio, propensity_source = :accounts, residual_fund = :rental))
    ad_solved(AD_S, (propensity_form = :average,))
    ad_solved(AD_SL, (les = true, les_saving = :supernumerary))
    ad_solved(AD_SL, (les = true, demand_shifters = true),
              (committed_marginal = :fixed, les_basket = :period,
               committed = (i, r, t) -> t >= 2 ? 0.9 : 1.0))
    # a Johansen closure's investment pins the level, so no scale is built
    ad_solved(AD_S, (trade = :mrio, investment = :johansen, johansen_scaling = :additive);
              acts = false)
end

@testset "under the default anchor: investment bases and the capital stock" begin
    for b in (:gross, :net)
        ad_solved(AD_S, (;), (investment_scale_base = b,))
    end
    ad_solved(AD_B, (;), (capital_accum = true, capital_base = :cfc,
                          capital_consumption = :rental))
    ad_solved(AD_B, (;), (capital_accum = true, capital_base = :rental, budget_accel = :none))
end

@testset "under the default anchor: product sides, units, deflators and attribution" begin
    ad_solved(AD_B, (trade = :mrio,), (gdp_side = :income, agg_gdp_basis = :regional,
                                       agg_units = :index, gdp_deflator = :cpi_index))
    ad_solved(AD_B, (trade = :mrio, public_agents = :regional),
              (gdp_side = :expenditure, gdp_valuation = :factor_cost,
               agg_gdp_basis = :expenditure_market, gdp_deflator = :output_price))
    ad_solved(AD_S, (;), (tax_attribution = :producing, destock_attribution = :origin,
                          passive_unemployment = :nan))
    ad_solved(AD_S, (;), (destock_attribution = :holder,))
end
