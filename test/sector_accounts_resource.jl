@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(SA_DS) || include(joinpath(@__DIR__, "sector_accounts_setup.jl"))

# a natural resource in two goods' sectors, crossed with what the accounts live with
const SA_RES = (resource_share = Dict("g2" => 0.3, "g3" => 0.2), resource_esub = 0.6)
# the resource in fuel goods' sectors, the extractive sectors a cap covers
const SA_RESF = (resource_share = Dict("g0" => 0.3, "g1" => 0.2), resource_esub = 0.6)
const SA_VA = (resource_nest = :value_added,)
const SA_OWN = [0.8 0.1 0.05; 0.15 0.8 0.05; 0.05 0.1 0.9]
const SA_RES_SIDES = [
    ("at the top", SA_RES, (;), :none),
    ("in value added", (; SA_RES..., SA_VA...), (;), :none),
    ("an ownership matrix", (SA_RES..., capital_ownership = SA_OWN), (;), :none),
    ("an ownership matrix in value added", (; SA_RES..., SA_VA..., capital_ownership = SA_OWN),
     (;), :none),
    ("sectoral capital", (SA_RES..., capital_market = :sectoral), (;), :none),
    ("transformed capital", (SA_RES..., capital_market = :cet), (;), :none),
    ("transformed capital in value added", (SA_RES..., SA_VA..., capital_market = :cet), (;),
     :none),
    ("public regional", (; SA_RES..., SA_REG...), (;), :none),
    ("public regional in value added", (; SA_RES..., SA_VA..., SA_REG...), (;), :none),
    ("transformed exports", (SA_RES..., SA_REG..., trade = :mrio, export_transform = :cet), (;),
     :none),
    ("capital tax", (SA_RES..., capital_tax = 0.2), (;), :none),
    ("capital tax regional in value added", (SA_RES..., SA_VA..., SA_REG..., capital_tax = 0.2),
     (;), :none),
    ("cap on the fuel base", (; SA_RESF..., sa_free(:auctioned, :auxiliary)..., SA_APP...),
     SA_ETS, :carbon),
    ("cap on the fuel base regional in value added",
     (; SA_RESF..., SA_VA..., SA_REG..., sa_free(:auctioned, :secant)..., SA_APP...), SA_ETS,
     :carbon),
    ("cap grandfathered", (; SA_RESF..., sa_free(:grandfathered, :auxiliary)..., SA_APP...),
     merge(SA_ETS, SA_FREE), :carbon),
    ("cap output-based", (; SA_RESF..., sa_free(:output_based, :auxiliary)...),
     merge(SA_ETS, SA_FREE), :carbon),
    ("cap emissions-based", (; SA_RESF..., sa_free(:emissions_based, :auxiliary)..., SA_APP...),
     merge(SA_ETS, SA_FREE), :carbon),
    ("cap refunded", (; SA_RESF..., sa_free(:refunded, :auxiliary)..., SA_APP...),
     merge(SA_ETS, SA_FREE), :carbon)]

"The three sides of a resource build, its period one the benchmark: outputs and its prices one."
function sa_res(d, mo, dk, raised; notes = ())
    o = sa_sides(d, mo, dk; notes)
    sa_check(d, o, raised)
    s1 = at(o[:market].p.sectoral, 1)
    on = s1.resource_supply .> 0
    @test maximum(abs.(s1.output .- 1)) <= 1e-7
    @test count(on) >= 2 && maximum(abs.(s1.resource_price[on] .- 1)) <= 1e-7
end

@testset "three sides agree with a natural resource: $name" for (name, mo, dk, raised) in
        SA_RES_SIDES
    sa_res(SA_DS, mo, dk, raised)
end

# the big table's accounts lack corporate items for some regions
const SA_CORP = (
    r"^corporate_account = :accounts: a corporate item is missing for .+; that margin is zero$",
    r"^corporate_account = :accounts: no corporate surplus for .+; its household keeps the loaded profit share$")

# equity flows between every pair of the big table's regions, so ownership comes from the data
const SA_DOWN = load_data(fixture_with("example_big", md -> for r in SA_DB.regions,
                                                              (x, rx) in enumerate(SA_DB.regions)
    r == rx || (md["own_flows_$(r)_$(rx)"] = repr(0.02 * sum(SA_DB.kd0[sectors_in(SA_DB, x)])))
end))

@testset "three sides agree with a natural resource: $name" for (name, d, mo, notes) in
        (("LES", les_data(datadir("example_small")), (SA_RES..., les = true), ()),
         ("corporate accounts", SA_DB,
          (resource_share = Dict(base_goods(SA_DB)[1] => 0.3), resource_esub = 0.6,
           trade = :mrio, corporate_account = :accounts), SA_CORP),
         ("the generation mix", load_data(datadir("small_generation")),
          (resource_share = Dict("g1" => 0.3, "g2" => 0.2), resource_esub = 0.6,
           production = :klems, generation_nest = :technology, share_shifters = true), ()),
         ("ownership from the data", SA_DOWN,
          (resource_share = Dict(base_goods(SA_DB)[1] => 0.3), resource_esub = 0.6,
           trade = :mrio, public_agents = :regional, capital_ownership = :data), ()))
    # the build gives the corporate notes once, and each run's accounts give them again
    isempty(notes) ? sa_res(d, mo, (;), :none) :
    test_warns(() -> sa_res(d, mo, (;), :none; notes); allow = notes)
end

# a national market rents each region's stock where it pays most: the rental across closes it
@testset "three sides agree with a natural resource: national capital, by region" begin
    for mo in ((SA_RES..., capital_market = :national),
               (SA_RES..., SA_VA..., capital_market = :national, public_agents = :regional))
        o = sa_sides(SA_DS, mo, (;))
        moved = 0.0
        for t in 1:4, va in (:factor_cost, :market)
            x = o[va]
            gn = reg_col(SA_DS, x.p, :gdp_nominal, t)
            gi = reg_col(SA_DS, x.i, :gdp, t) .* reg_col(SA_DS, x.i, :consumer_price, t)
            kx = reg_col(SA_DS, x.i, :capital_income_inflow_nominal, t)
            @test maximum(abs.(kx .- reg_col(SA_DS, x.p, :capital_income_inflow_nominal, t))) <=
                  1e-10 * sum(gi)
            @test abs(sum(kx)) <= 1e-10 * sum(gi)
            @test abs(sum(gn) - sum(gi)) <= 1e-10 * sum(gi)
            @test relgap(gn, gi .- kx) <= 1e-10
            t == 1 && @test maximum(abs.(kx)) <= 1e-10 * sum(gi)
            moved = max(moved, relgap(gn, gi))
            va === :factor_cost && @test abs(sum(by_region(SA_DS, x.p, :value_added_nominal, t)) -
                                            sum(gn)) <= 1e-10 * sum(gn)
        end
        # without the column the regions part
        @test moved > 1e-4
        s1 = at(o[:market].p.sectoral, 1)
        @test maximum(abs.(s1.output .- 1)) <= 1e-7
    end
end
