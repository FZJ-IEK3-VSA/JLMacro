@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const SA_DS = load_data(datadir("example_small"))
const SA_DB = load_data(datadir("example_big"))
const SA_COLS = String.(collect(SECTOR_ACCOUNTS))
# a demand shock and a productivity cut in the first region, so prices and quantities move
sa_shock(d; kw...) = dynoff(; n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
    phil = (s, t) -> t >= 2 && startswith(s, d.regions[1] * ":") ? 0.95 : 1.0, kw...)
sa_run(mm, dy) = (reset_model!(mm); run_dynamics(mm, dy))
"Rows of frame df at period t, in the frame's order."
at(df, t) = df[df.period .== t, :]
"Each region's sum of sector column c at period t."
by_region(d, res, c, t) = [sum(at(res.sectoral, t)[sectors_in(d, ri), c])
                           for ri in eachindex(d.regions)]
"Region column c at period t, in the dataset's region order."
reg_col(d, res, c, t) = [at(res.regional, t)[at(res.regional, t).region .== r, c][1]
                         for r in d.regions]

const SA_CP = 0.25 / maximum(SA_DS.co2 ./ SA_DS.x0)
const SA_CAPPED = SA_DS.sectors[argmax(SA_DS.x0)]
const SA_CARBON = (carbon_price = (s, t) -> t >= 2 ? SA_CP : 0.0,)
const SA_ETS = (ets_cap = t -> 0.95 * sum(SA_DS.co2),)
const SA_CAP = (caps = (s, t) -> s == SA_CAPPED && t >= 2 ? 0.95 : Inf,)
const SA_REG = (public_agents = :regional,)
const SA_APP = (carbon_levy = :fuel, fuel_account = :apportioned)
const SA_COAL = SA_DS.regions[1:2]
# a coalition levy with a border duty on the outsider's carbon, tariffs on RegionB's goods
const SA_CBAM = (carbon_price = (s, t) -> t >= 2 && !startswith(s, SA_DS.regions[3]) ? SA_CP : 0.0,
                 cbam_price = t -> t >= 2 ? SA_CP : 0.0)
const SA_TB = Dict((s, SA_DS.regions[1]) => 0.0 for s in SA_DS.sectors
                   if startswith(s, SA_DS.regions[2] * ":"))
const SA_TARIFF = (tariff = (sn, rb, t) -> t >= 2 ? 0.2 : 0.0,)
# a household levy of about two per cent of the first region's spending
const SA_HHP = 0.02 * sum(SA_DS.cons0[:, 1]) / SA_DS.co2_hh[1]
const SA_HH = (SA_CARBON..., carbon_price_hh = (r, t) -> t >= 2 ? SA_HHP : 0.0)
const SA_HHC = (carbon = :tax, carbon_hh = true, household_emissions = :consumption)
const SA_HHF = (carbon = :tax, carbon_hh = true, household_emissions = :fuel)
# two caps: the first region's sectors and household, the second's sectors; the rest on a path
const SA_SEG = [EtsSegment("first"; sectors = SA_DS.sectors[sectors_in(SA_DS, 1)],
                           households = SA_DS.regions[1:1]),
                EtsSegment("second"; sectors = SA_DS.sectors[sectors_in(SA_DS, 2)])]
const SA_SEGB = Dict("first" => sum(SA_DS.co2[sectors_in(SA_DS, 1)]) + SA_DS.co2_hh[1],
                     "second" => sum(SA_DS.co2[sectors_in(SA_DS, 2)]))
const SA_SEGS = (ets_segment_cap = (n, t) -> 0.95 * SA_SEGB[n],
                 carbon_price = (s, t) -> t >= 2 && startswith(s, SA_DS.regions[3]) ? SA_CP : 0.0)
"Segmented caps cleared by `clr` with the households on their fuel."
sa_seg(clr) = (carbon = :ets, ets_clearing = clr, carbon_hh = true, household_emissions = :fuel,
               ets_segments = SA_SEG)
# half the permits free to the two largest emitters of the first two regions
const SA_FREED = (j = [j for ri in 1:2 for j in sectors_in(SA_DS, ri)];
                  SA_DS.sectors[j[sortperm(SA_DS.co2[j]; rev = true)[1:2]]])
const SA_FREE = (ets_free = (s, t) -> s in SA_FREED && t >= 2 ? 0.5 : 0.0,)
# the free sectors' emission factor down a fifth from period 2
const SA_EMF = (emission_factor = (s, t) -> s in SA_FREED && t >= 2 ? 0.8 : 1.0,)
"Free allocation `al` on a cap cleared by `clr`."
sa_free(al, clr) = (carbon = :ets, ets_clearing = clr, ets_allocation = al)
# extensive growth on the baseline scale index, with the shock on top
const SA_G = (r, t) -> 1.03^(t - 1)
const SA_GROW = (lref = SA_G, scale = SA_G, scale_pop = SA_G, kref = SA_G,
                 scale_external = t -> 1.03^(t - 1))
# name, build options, drivers, and the levy, rent or duty the case must raise
const SA_SIDES = [
    ("default", (;), (;), :none), ("mrio", (trade = :mrio,), (;), :none),
    ("payroll tax", (payroll_tax = 0.2,), (;), :none),
    ("capital tax", (capital_tax = 0.2,), (;), :none), ("public regional", SA_REG, (;), :none),
    ("balanced lump sum", (fiscal = :balanced, fiscal_instrument = :lump_sum), (;), :none),
    ("balanced lump sum regional",
     (SA_REG..., fiscal = :balanced, fiscal_instrument = :lump_sum), (;), :none),
    ("growth", (baseline_scale = true,), SA_GROW, :none),
    ("growth regional", (SA_REG..., baseline_scale = true), SA_GROW, :none),
    ("carbon tax", (carbon = :tax,), SA_CARBON, :carbon),
    ("carbon tax regional", (SA_REG..., carbon = :tax), SA_CARBON, :carbon),
    ("carbon tax rebated", (carbon = :tax, carbon_revenue = :household), SA_CARBON, :carbon),
    ("carbon fuel levy", (carbon = :tax, carbon_levy = :fuel), SA_CARBON, :carbon),
    ("ets secant", (carbon = :ets, ets_clearing = :secant), SA_ETS, :carbon),
    ("ets auxiliary", (carbon = :ets, ets_clearing = :auxiliary), SA_ETS, :carbon),
    ("ets auxiliary fuel levy", (carbon = :ets, ets_clearing = :auxiliary, carbon_levy = :fuel),
     SA_ETS, :carbon),
    ("ets segments secant regional", merge(SA_REG, sa_seg(:secant)), SA_SEGS, :carbon),
    ("ets segments auxiliary", sa_seg(:auxiliary), SA_SEGS, :carbon),
    ("ets grandfathered", sa_free(:grandfathered, :auxiliary), merge(SA_ETS, SA_FREE), :carbon),
    ("ets grandfathered secant regional", merge(SA_REG, sa_free(:grandfathered, :secant)),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets output-based", sa_free(:output_based, :auxiliary), merge(SA_ETS, SA_FREE), :carbon),
    ("ets output-based secant regional", merge(SA_REG, sa_free(:output_based, :secant)),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets segments output-based regional",
     merge(SA_REG, sa_seg(:auxiliary), (ets_allocation = :output_based,)),
     merge(SA_SEGS, SA_FREE), :carbon),
    ("ets segments grandfathered secant",
     merge(sa_seg(:secant), (ets_allocation = :grandfathered,)), merge(SA_SEGS, SA_FREE),
     :carbon),
    ("ets emissions-based", sa_free(:emissions_based, :auxiliary), merge(SA_ETS, SA_FREE),
     :carbon),
    ("ets emissions-based secant regional", merge(SA_REG, sa_free(:emissions_based, :secant)),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets segments emissions-based",
     merge(sa_seg(:auxiliary), (ets_allocation = :emissions_based,)), merge(SA_SEGS, SA_FREE),
     :carbon),
    ("ets refunded", sa_free(:refunded, :auxiliary), merge(SA_ETS, SA_FREE), :carbon),
    ("ets refunded secant regional", merge(SA_REG, sa_free(:refunded, :secant)),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets refunded fuel levy", (sa_free(:refunded, :auxiliary)..., carbon_levy = :fuel),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets segments refunded", merge(sa_seg(:auxiliary), (ets_allocation = :refunded,)),
     merge(SA_SEGS, SA_FREE), :carbon),
    # rebated to households: each gets its sectors' levy net of the value given free
    [("ets $al rebated", (sa_free(al, :secant)..., carbon_revenue = :household),
      merge(SA_ETS, SA_FREE), :carbon)
     for al in (:grandfathered, :output_based, :emissions_based, :refunded)]...,
    ("ets refunded rebated regional",
     (SA_REG..., sa_free(:refunded, :secant)..., carbon_revenue = :household),
     merge(SA_ETS, SA_FREE), :carbon),
    # destinations by a transformation: the free value on the output legs it sums
    [("ets $al cet", (sa_free(al, :auxiliary)..., trade = :mrio, public_agents = :regional,
                      export_transform = :cet), merge(SA_ETS, SA_FREE), :carbon)
     for al in (:grandfathered, :output_based, :emissions_based, :refunded)]...,
    # a free sector's kg per unit of output moved by its emission factor
    [("ets $al emission factor", (sa_free(al, :auxiliary)..., emission_factors = true),
      merge(SA_ETS, SA_FREE, SA_EMF), :carbon) for al in (:output_based, :refunded)]...,
    ("ets grandfathered rebated regional",
     (SA_REG..., sa_free(:grandfathered, :secant)..., carbon_revenue = :household),
     merge(SA_ETS, SA_FREE), :carbon),
    # permit revenue by each region's share in the cap, to governments or households
    ("ets cap share", (SA_REG..., carbon = :ets, ets_clearing = :auxiliary,
                       permit_revenue = :cap_share), SA_ETS, :carbon),
    ("ets cap share secant by source", (SA_REG..., carbon = :ets, tax_incidence = :source_region,
                                        permit_revenue = :cap_share), SA_ETS, :carbon),
    ("ets cap share fuel levy", (SA_REG..., carbon = :ets, ets_clearing = :auxiliary,
                                 carbon_levy = :fuel, permit_revenue = :cap_share),
     SA_ETS, :carbon),
    ("ets cap share households on fuel",
     (SA_REG..., carbon = :ets, ets_clearing = :auxiliary, carbon_hh = true,
      household_emissions = :fuel, permit_revenue = :cap_share), SA_ETS, :carbon),
    ("ets cap share rebated", (carbon = :ets, carbon_revenue = :household,
                               permit_revenue = :cap_share), SA_ETS, :carbon),
    ("ets cap share rebated, households on their spending",
     (carbon = :ets, carbon_revenue = :household, carbon_hh = true,
      household_emissions = :consumption, permit_revenue = :cap_share), SA_ETS, :carbon),
    [("ets $al cap share", (SA_REG..., sa_free(al, :auxiliary)..., permit_revenue = :cap_share),
      merge(SA_ETS, SA_FREE), :carbon)
     for al in (:grandfathered, :output_based, :emissions_based, :refunded)]...,
    ("ets grandfathered cap share rebated",
     (sa_free(:grandfathered, :secant)..., carbon_revenue = :household,
      permit_revenue = :cap_share), merge(SA_ETS, SA_FREE), :carbon),
    ("ets segments cap share", merge(SA_REG, sa_seg(:auxiliary), (permit_revenue = :cap_share,)),
     SA_SEGS, :carbon),
    ("ets segments cap share rebated",
     merge(sa_seg(:secant), (carbon_revenue = :household, permit_revenue = :cap_share)),
     SA_SEGS, :carbon),
    # the fuel account apportioned: each sector's CO2 beyond the table's on its fuel purchases
    ("carbon fuel apportioned", (carbon = :tax, SA_APP...), SA_CARBON, :carbon),
    ("carbon fuel apportioned regional, basket", (SA_REG..., carbon = :tax, SA_APP...,
                                                  carbon_basket = :ghg), SA_CARBON, :carbon),
    ("ets auxiliary fuel apportioned", (carbon = :ets, ets_clearing = :auxiliary, SA_APP...),
     SA_ETS, :carbon),
    ("ets secant fuel apportioned regional", (SA_REG..., carbon = :ets, SA_APP...), SA_ETS,
     :carbon),
    ("ets refunded fuel apportioned", merge(sa_free(:refunded, :auxiliary), SA_APP),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets grandfathered fuel apportioned secant rebated",
     (sa_free(:grandfathered, :secant)..., SA_APP..., carbon_revenue = :household),
     merge(SA_ETS, SA_FREE), :carbon),
    ("ets segments fuel apportioned", merge(sa_seg(:auxiliary), SA_APP), SA_SEGS, :carbon),
    ("ets cap share fuel apportioned", (SA_REG..., carbon = :ets, ets_clearing = :auxiliary,
                                       SA_APP..., permit_revenue = :cap_share), SA_ETS, :carbon),
    # one cap's row with the households on their fuel; their levy and the government's rebated
    ("ets auxiliary households on fuel", (carbon = :ets, ets_clearing = :auxiliary,
                                          carbon_hh = true, household_emissions = :fuel),
     SA_ETS, :carbon),
    ("ets households on fuel rebated", (carbon = :ets, carbon_hh = true,
                                        household_emissions = :fuel,
                                        carbon_revenue = :household), SA_ETS, :carbon),
    ("household fuel levy rebated", (SA_HHF..., carbon_revenue = :household), SA_HH, :household),
    ("household fuel levy rebated regional", (SA_REG..., SA_HHF..., carbon_revenue = :household),
     SA_HH, :household),
    ("government levied rebated", (SA_REG..., SA_HHF..., government_carbon = :levied,
                                   carbon_revenue = :household), SA_HH, :household),
    ("output cap", (cap_sectors = [SA_CAPPED],), SA_CAP, :rent),
    ("output cap regional", (SA_REG..., cap_sectors = [SA_CAPPED]), SA_CAP, :rent),
    ("border duty", (carbon = :tax, armington = :region, cbam_regions = SA_COAL), SA_CBAM, :duty),
    ("border duty regional", (SA_REG..., carbon = :tax, armington = :region,
                              cbam_regions = SA_COAL), SA_CBAM, :duty),
    ("border duty cell regional", (SA_REG..., carbon = :tax, armington = :cell,
                                   cbam_regions = SA_COAL), SA_CBAM, :duty),
    ("border duty regional producing", (SA_REG..., carbon = :tax, armington = :region,
                                        cbam_regions = SA_COAL),
     (SA_CBAM..., tax_attribution = :producing), :duty),
    ("tariff regional", (SA_REG..., armington = :region, tariff = SA_TB), SA_TARIFF, :duty),
    ("tariff regional inventories", (SA_REG..., armington = :region, tariff = SA_TB,
        armington_scope = [:intermediate, :consumption, :government, :investment, :inventory]),
     SA_TARIFF, :duty),
    ("tariff cell", (armington = :cell, tariff = SA_TB), SA_TARIFF, :duty),
    ("household levy regional", merge(SA_REG, SA_HHC), SA_HH, :household),
    ("household fuel levy", SA_HHF, SA_HH, :household),
    ("household fuel levy regional", merge(SA_REG, SA_HHF), SA_HH, :household),
    ("household fuel levy regional producing", merge(SA_REG, SA_HHF),
     (SA_HH..., tax_attribution = :producing), :household),
    # the government's levy on its direct CO2 is a product tax on its own column
    ("government levied", merge(SA_HHF, (government_carbon = :levied,)), SA_HH, :household),
    ("government levied regional", merge(SA_REG, SA_HHF, (government_carbon = :levied,)),
     SA_HH, :household),
    ("government levied regional producing",
     merge(SA_REG, SA_HHF, (government_carbon = :levied,)),
     (SA_HH..., tax_attribution = :producing), :household),
    ("ets segments auxiliary, government levied",
     merge(sa_seg(:auxiliary), (government_carbon = :levied,)), SA_SEGS, :carbon),
    ("ets segments secant regional, government outside",
     merge(SA_REG, sa_seg(:secant), (government_carbon = :outside,)), SA_SEGS, :carbon),
    # a per-region foreign-savings lever: the household spends it at the consumption tax
    ("foreign savings regional", (SA_REG..., external = ExternalClosure(scope = :regional)),
     (;), :none),
    ("real exchange regional", (SA_REG..., external = fixed_real_exchange(scope = :regional)),
     (;), :none)]

# the notices of a fuel-levy build on the small table
const SA_FUEL = (
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg",
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$")
# the small table's goods mix fuel with other products
const SA_HHFUEL = r"^household_emissions = :fuel: fuel is under half of the household's purchases"
# the notices of an apportioned fuel account on the small table
const SA_FUELA = (SA_FUEL[1],
    r"^fuel_account = :apportioned prices [\d.]+ of benchmark emissions on the fuel legs, ")
"A build of options o on d, its fuel-levy, household-fuel and other `notes` asserted."
sa_build(d, o, notes = ()) = o.carbon_levy === :fuel && o.carbon !== :none ?
    test_warns(() -> build(d, o), (o.fuel_account === :apportioned ? SA_FUELA : SA_FUEL)...;
               allow = (AUTO_EMISSIONS..., SA_HHFUEL)) :
    o.household_emissions === :fuel ? test_warns(() -> build(d, o), SA_HHFUEL) :
    isempty(notes) ? build(d, o) : test_warns(() -> build(d, o), notes...)

"Largest relative gap between vectors a and b."
relgap(a, b) = maximum(abs.(a .- b) ./ abs.(b))

"Each valuation's production run with its levies, rents and duties, income run and volume run."
function sa_sides(d, mo, dk; notes = ())
    mm = sa_build(d, ModelOptions(; mo...), notes)
    pub = mm.opts.public_agents === :regional
    R = length(d.regions)
    out = Dict{Symbol,Any}()
    for va in (:factor_cost, :market)
        # the extended detail records the spending side at current prices
        dy = sa_shock(d; sector_accounts = true, gdp_valuation = va, report_detail = :extended,
                      dk...)
        reset_model!(mm)
        dc = _start_run(mm, dy)
        lev, rent, duty, flow, hh = (zeros(4, R) for _ in 1:5)
        for t in 1:4
            @test _period!(dc, t)
            lev[t, :] .= [dc.carbtax(sectors_in(d, ri)) for ri in 1:R]
            rent[t, :] .= [dc.rationrent(sectors_in(d, ri)) for ri in 1:R]
            duty[t, :] .= [dc.tariffrev((r,)) for r in d.regions]
            hh[t, :] .= dc.hhtax.(1:R) .+ dc.chh
            # the duty on the flows each buyer makes, by the rates of its legs
            fl, (P, pm, _), du = dc.prodflows(), dc.prodprices(), dc.prodrates()[5]
            dz = _duty_int(d, fl, P, pm, du)
            flow[t, :] .= [sum(dz[sectors_in(d, ri)]) for ri in 1:R] .+
                          vec(sum(_duty_final(fl, P, du), dims = 2))
        end
        p = (regional = dc.reg, sectoral = dc.sect)
        i = sa_run(mm, _with(dy; gdp_side = :income))
        e = pub ? sa_run(mm, _with(dy; gdp_side = :expenditure)) : nothing
        out[va] = (; p, i, e, lev, rent, duty, flow, hh)
    end
    out[:consuming] = get(dk, :tax_attribution, :consuming) === :consuming
    return out
end

"Each region's spending parts at current prices at period t: C + G + I + N + X - M."
sa_spend(d, res, t) = sum(s * reg_col(d, res, c, t) for (s, c) in
    ((1, :consumption_nominal), (1, :government_nominal), (1, :investment_nominal),
     (1, :inventories_nominal), (1, :exports_nominal), (-1, :imports_nominal)))

"The three sides in nominal terms, every period, per region and summed; the taxes between them."
function sa_check(d, o, raised)
    m = o[:market]
    raised === :carbon && @test maximum(m.lev) > 0
    raised === :rent && @test maximum(m.rent) > 0
    raised === :duty && @test maximum(m.duty) > 0
    raised === :household && @test maximum(m.hh) > 0
    raised === :none && @test all(iszero, (m.lev, m.rent, m.duty, m.hh))
    # each buyer's duty on its flows is what the region raises
    @test maximum(abs.(m.flow .- m.duty)) <= 1e-10 * max(maximum(m.duty), 1.0)
    nom(x, t) = reg_col(d, x, :gdp, t) .* reg_col(d, x, :consumer_price, t)
    for t in 1:4
        for va in (:factor_cost, :market)
            x = o[va]
            gn, gi = reg_col(d, x.p, :gdp_nominal, t), nom(x.i, t)
            @test relgap(gn, gi) <= 1e-10
            @test abs(sum(gn) - sum(gi)) <= 1e-10 * abs(sum(gi))
            va === :factor_cost &&
                @test relgap(by_region(d, x.p, :value_added_nominal, t), gn) <= 1e-10
            x.e === nothing && continue
            ge = reg_col(d, x.p, :gdp_nominal_expenditure, t)
            @test relgap(ge, gi) <= 1e-10
            @test abs(sum(ge) - sum(gi)) <= 1e-10 * abs(sum(gi))
            # the volume is the spending side at benchmark prices
            t == 1 && @test relgap(reg_col(d, x.e, :gdp, t), ge) <= 1e-10
            # its parts at purchasers' prices: the netted taxes, which a region's buyers pay
            sp = sa_spend(d, x.p, t)
            @test abs(sum(sp) - sum(reg_col(d, o[:market].p, :gdp_nominal_expenditure, t))) <=
                  1e-10 * abs(sum(gi))
            va === :market && o[:consuming] && @test relgap(sp, ge) <= 1e-10
            va === :factor_cost && @test relgap(sp, sa_spend(d, o[:market].p, t)) <= 1e-10
        end
        # the income side's parts: labour and capital income, the ration rent at factor cost
        f = o[:factor_cost]
        inc = reg_col(d, f.p, :compensation_nominal, t) .+
              reg_col(d, f.p, :capital_income_nominal, t) .+ f.rent[t, :]
        @test relgap(inc, reg_col(d, f.p, :gdp_nominal, t)) <= 1e-10
        f, m = o[:factor_cost], o[:market]
        ftx = reg_col(d, m.p, :gdp_nominal, t) .- by_region(d, m.p, :value_added_nominal, t)
        @test all(>=(0), ftx)
        # final product taxes: the income side's taxes less the production taxes and levies
        @test relgap(ftx, nom(m.i, t) .- nom(f.i, t) .-
                          (by_region(d, m.p, :value_added_nominal, t) .-
                           by_region(d, f.p, :value_added_nominal, t))) <= 1e-9
        f.e === nothing || @test relgap(reg_col(d, f.e, :gdp, t) .- reg_col(d, m.e, :gdp, t),
                                        reg_col(d, f.i, :gdp, t) .-
                                        reg_col(d, m.i, :gdp, t)) <= 1e-9
    end
end
