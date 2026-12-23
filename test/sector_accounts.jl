@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(SA_DS) || include(joinpath(@__DIR__, "sector_accounts_setup.jl"))

@testset "off keeps the frames, on keeps every old column" begin
    d = SA_DS
    mm = build(d, ModelOptions())
    off = sa_run(mm, sa_shock(d))
    on = sa_run(mm, sa_shock(d; sector_accounts = true))
    @test maximum(abs.(off.sectoral.output .- 1)) > 1e-4
    @test names(off.sectoral) == ["period", "sector", "output", "price", "co2"]
    @test !any(in(names(off.regional)), ("gdp_nominal", "household_energy"))
    @test names(on.sectoral) == [names(off.sectoral); SA_COLS]
    @test names(on.regional) == [names(off.regional); "gdp_nominal"; "household_energy"]
    for f in (:agg, :regional, :sectoral, :skill, :status)
        a, b = getfield(off, f), getfield(on, f)
        @test all(c -> isequal(a[!, c], b[!, c]), names(a))
    end
end

@testset "factor-cost value added sums to the production product" begin
    for (d, o) in ((SA_DS, ModelOptions()), (SA_DS, ModelOptions(public_agents = :regional)),
                   (SA_DB, ModelOptions()))
        mm = build(d, o)
        res = sa_run(mm, sa_shock(d; sector_accounts = true, gdp_valuation = :factor_cost))
        @test nrow(res.agg) == 4
        for t in 1:4
            @test by_region(d, res, :value_added, t) ≈ reg_col(d, res, :gdp, t) rtol = 1e-8
        end
    end
end

@testset "market value added nets the final product taxes" begin
    d = SA_DS
    mm = build(d, ModelOptions())
    mk = sa_run(mm, sa_shock(d; sector_accounts = true))
    fc = sa_run(mm, sa_shock(d; sector_accounts = true, gdp_valuation = :factor_cost))
    for t in 1:4
        a, b = at(mk.sectoral, t), at(fc.sectoral, t)
        @test a.gross_output == b.gross_output
        @test a.value_added .- b.value_added ≈ d.ty0 .* a.gross_output rtol = 1e-9
        ftx = reg_col(d, mk, :gdp, t) .- by_region(d, mk, :value_added, t)
        @test all(>=(0), ftx)
        t == 1 && @test ftx ≈ d.ctax0 rtol = 1e-9
    end
end

@testset "period one from the data" begin
    for d in (SA_DS, SA_DB)
        mm = build(d, ModelOptions())
        r1 = at(sa_run(mm, sa_shock(d; sector_accounts = true,
                                    gdp_valuation = :factor_cost)).sectoral, 1)
        @test r1.value_added ≈ d.l0 .+ d.kd0 rtol = 1e-8
        @test r1.gross_output ≈ d.x0 rtol = 1e-9
        @test r1.energy ≈ [sum(d.Z0[d.emask, j]) for j in eachindex(d.sectors)] rtol = 1e-9
        for c in (:gross_output, :value_added, :energy)
            @test r1[!, Symbol(c, :_nominal)] ≈ r1[!, c] rtol = 1e-9
        end
    end
    @test any(SA_DB.emask) && !any(SA_DS.emask)
    # the small table marks no energy good, so its default columns are zero
    mm = build(SA_DS, ModelOptions())
    r = sa_run(mm, sa_shock(SA_DS; sector_accounts = true))
    @test all(iszero, r.sectoral.energy) && all(iszero, r.regional.household_energy)
end

@testset "three sides agree nominally: $name" for (name, mo, dk, raised) in SA_SIDES
    sa_check(SA_DS, sa_sides(SA_DS, mo, dk), raised)
end

@testset "three sides agree with the free value booked net: $name" for (name, mo, dk, raised) in
        filter(c -> get(c[2], :ets_allocation, :auctioned) !== :auctioned, SA_SIDES)
    sa_check(SA_DS, sa_sides(SA_DS, mo, merge(dk, (free_booking = :net,))), raised)
end

@testset "three sides agree with the lever on investment: $inc" for inc in (0.5, :investment)
    cp = 0.0625 / maximum(SA_DS.co2 ./ SA_DS.x0)
    o = sa_sides(SA_DS, (public_agents = :regional, carbon = :tax,
                         external = fixed_foreign_savings(scope = :regional, incidence = inc)),
                 (carbon_price = (s, t) -> t >= 2 ? cp : 0.0,))
    # the lever moves by more than the bound below and the three sides close on it
    @test maximum(abs, o[:market].i.regional.foreign_savings) > 1e5
    sa_check(SA_DS, o, :carbon)
end

@testset "three sides agree under an import duty: $pa" for pa in (:national, :regional)
    d = load_data(datadir("small_open"))
    ok = [s for (j, s) in enumerate(d.sectors) if d.imp0[j] > 0]
    o = sa_sides(d, (public_agents = pa, esub_imp = 2.0, import_duty = Dict(s => 0.0 for s in ok)),
                 (import_duty = (s, t) -> t >= 2 ? 0.2 : 0.0,); notes = AUTO_EMISSIONS[2:2])
    sa_check(d, o, :duty)
end

@testset "three sides agree under a tariff on the household's composites: $pa" for pa in (
        :national, :regional)
    # under les the household buys origin composites, which carry the duty
    dl = les_data(datadir("example_small"))
    o = sa_sides(dl, (public_agents = pa, les = true, armington = :cell, tariff = SA_TB),
                 SA_TARIFF)
    sa_check(dl, o, :duty)
end

@testset "three sides agree under a tariff on the national agents' nests: $arm, $al" for
        arm in (:cell, :region), al in (:quantity, :value)
    o = sa_sides(SA_DS, (armington = arm, national_allocation = al, tariff = SA_TB,
                         armington_scope = [:intermediate, :consumption, :government,
                                            :investment, :inventory]), SA_TARIFF)
    sa_check(SA_DS, o, :duty)
end

@testset "a national agent's inventories that import: trade by buyer and the accounts, $name" for
        (name, o) in vcat([("unnested", (;)),
                           ("cell nests", (armington = :cell, armington_scope = [:intermediate,
                                                                                :consumption,
                                                                                :inventory]))],
                          [("composites, $al", (armington = :region, national_allocation = al,
                                                armington_scope = [:intermediate, :consumption,
                                                                   :government, :investment,
                                                                   :inventory]))
                           for al in (:quantity, :value)])
    d = load_data(datadir("small_open"))
    mm = sa_build(d, ModelOptions(; o...), AUTO_EMISSIONS[2:2])
    @test mm.opts.public_agents === :national
    res = sa_run(mm, sa_shock(d; sector_accounts = true, report_detail = :extended,
                              agg_units = :level))
    for t in 1:4
        a = at(res.agg, t)[1, :]
        # the accounts' imports hold the national inventory's import content, no region's column
        @test abs(a.gdp_nominal - a.gdp_nominal_expenditure) <= 1e-10 * a.gdp_nominal
        t == 1 || continue
        # content large enough that leaving it out would open the sums past their tolerance
        @test sum(d.m_n0) > 1e-3 * a.imports_nominal
        # at benchmark prices net imports by buyer are the accounts', inventory purchases in
        g = at(res.regional, t)
        @test abs((sum(g.imports) - sum(g.exports)) - (a.imports_nominal - a.exports_nominal)) <=
              1e-10 * a.imports_nominal
        @test sum(g.imports) == a.imports
    end
end

@testset "inventory duty: read per regional agent, and off a national agent's legs" begin
    sc = [:intermediate, :consumption, :inventory]
    reg = ModelOptions(armington = :region, armington_scope = sc, public_agents = :regional)
    @test duty_legs(reg) == (true, true, false, false, true)
    for arm in (:region, :cell)
        @test duty_legs(ModelOptions(armington = arm, armington_scope = sc))[5]
    end
    # with no origin nest there is no duty to read
    @test duty_legs(ModelOptions(armington = :none, armington_scope = sc))[5] == false
end

# the product a debt target or a lending share reads, under each levy outside factor income
const SA_DEBT = ((fiscal = :balanced, fiscal_instrument = :lump_sum),
                 (debt_accumulation = :deficit, debt_target = (r, t) -> 0.02, debt_interest = 0.02))
const SA_SHARE = ((trade = :mrio, production = :ces,
                   external = ExternalClosure(scope = :regional, target = :gdp_share)), (;))

@testset "the target product is market-price nominal GDP: $ln, $tn" for
        (ln, lo, ldk, raised) in (
            ("border duty", (carbon = :tax, armington = :region, cbam_regions = SA_COAL), SA_CBAM,
             :duty),
            ("household fuel levy", SA_HHF, SA_HH, :household),
            ("no levy", (;), (;), :none)),
        (tn, (to, tdk)) in (("debt target", SA_DEBT), ("lending share", SA_SHARE))
    d = SA_DS
    mm = sa_build(d, ModelOptions(; SA_REG..., lo..., to...))
    dc = _start_run(mm, sa_shock(d; sector_accounts = true, ldk..., tdk...))
    for t in 1:4
        @test _period!(dc, t)
        lv = [dc.tariffrev((r,)) + dc.hhtax(ri) for (ri, r) in enumerate(d.regions)]
        raised === :none ? (@test all(iszero, lv)) : t >= 2 && @test sum(lv) > 0
        # the product the target scales by is the recorded nominal GDP, every period
        @test relgap(dc.gdpn_prev, reg_col(d, (regional = dc.reg,), :gdp_nominal, t)) <= 1e-10
    end
end

# sa_shock drives the :ty scale below zero, so the instrument's own cases take a milder one
const SA_TYSHOCK = (epsilon = (r, t) -> 2 <= t <= 3 ? 0.05 : 0.0,
                    phil = (s, t) -> t >= 2 && startswith(s, SA_DS.regions[1] * ":") ? 0.98 : 1.0)
const SA_TY = (fiscal = :balanced, fiscal_instrument = :ty)

@testset "three sides under a balanced production-tax instrument: $name" for (name, mo) in (
        ("national", SA_TY),
        ("regional, national scope", (SA_REG..., SA_TY..., fiscal_scope = :national)),
        ("regional, additive", (SA_REG..., SA_TY..., fiscal_tax_form = :additive,
                                tax_incidence = :source_region)))
    o = sa_sides(SA_DS, mo, SA_TYSHOCK)
    sa_check(SA_DS, o, :none)
    # the instrument moves, and its scale stays well above zero
    for va in (:factor_cost, :market)
        sc = o[va].i.regional.fiscal_scale
        @test all(>(0.5), sc) && maximum(abs.(sc .- 1)) > 1e-3
    end
end

@testset "the shock a balanced production-tax instrument does not survive" begin
    mm = build(SA_DS, ModelOptions(; SA_TY...))
    res = test_warns(() -> sa_run(mm, sa_shock(SA_DS)),
                     r"^period \d: the fiscal scale on :ty is -[\d.]+, so it reverses the sign of every benchmark rate it scales; fiscal_tax_form = :additive or fiscal_instrument = :lump_sum recycles without inverting them$")
    @test minimum(res.regional.fiscal_scale) < 0
    # under regional agents pooled receipts are refused; kept in the region, the table's base is
    @test_throws(
        r"^a per-region ty instrument needs its receipts kept in the region, which :national_pool does not do; set tax_incidence = :source_region or fiscal_scope = :national$",
        build(SA_DS, ModelOptions(; SA_REG..., SA_TY...)))
    test_warns(; allow = AUTO_EMISSIONS) do
        @test_throws(
            r"^fiscal_instrument = :ty scales output taxes whose observed net base is not positive in RegionA; use fiscal_tax_form = :additive, another instrument, or fiscal_scope = :national$",
            build(SA_DS, ModelOptions(; SA_REG..., SA_TY..., tax_incidence = :source_region)))
    end
end

@testset "the spending side at current prices: its column and its refusals" begin
    d = SA_DS
    mm = build(d, ModelOptions(public_agents = :regional))
    on(; kw...) = names(sa_run(mm, sa_shock(d; kw...)).regional)
    c = "gdp_nominal_expenditure"
    @test c in on(sector_accounts = true, report_detail = :extended)
    @test !(c in on(sector_accounts = true)) && !(c in on(report_detail = :extended))
    mn = build(d, ModelOptions())
    @test !(c in names(sa_run(mn, sa_shock(d; sector_accounts = true,
                                              report_detail = :extended)).regional))
    ro = readout(:regional, :gdp_nominal_expenditure; region = :all)
    dy = sa_shock(d; sector_accounts = true, report_detail = :extended)
    @test check_readout(ro, mm, dy) === nothing
    @test occursin("expenditure-side GDP (market prices), at current prices",
                   readout_note(ro, mm, dy))
    @test_throws(
        r"regional gdp_nominal_expenditure is the spending side at current prices, recorded with the sector accounts at the extended detail under regional public agents; set report_detail = :extended, and build with ModelOptions\(public_agents = :regional\)$",
        check_readout(ro, mn, sa_shock(d; sector_accounts = true)))
    @test_throws r"; set sector_accounts = true$" check_readout(ro, mm, sa_shock(d;
        report_detail = :extended))
end

@testset "the income and spending parts at current prices: columns, readouts, labour" begin
    d = SA_DS
    mm = build(d, ModelOptions(public_agents = :regional, payroll_tax = 0.1))
    mn = build(d, ModelOptions())
    ex, both = (sa_run(m, sa_shock(d; report_detail = :extended, kw...))
                for (m, kw) in ((mm, (;)), (mm, (sector_accounts = true,))))
    acc = ["gdp_nominal", "household_energy"]
    @test names(both.regional) == [names(ex.regional); acc; "gdp_nominal_expenditure";
                                   String.(collect(REGIONAL_ACCOUNTS))]
    @test all(c -> isequal(ex.regional[!, c], both.regional[!, c]), names(ex.regional))
    nx, nb = (sa_run(mn, sa_shock(d; report_detail = :extended, kw...))
              for kw in ((;), (sector_accounts = true,)))
    @test names(nb.regional) == [names(nx.regional); acc; "compensation_nominal";
                                 "capital_income_nominal"; "consumption_nominal"]
    @test all(c -> isequal(nx.regional[!, c], nb.regional[!, c]), names(nx.regional))
    # the labour term check_growth's labour share reads, payroll tax included
    g = both.regional
    for (ri, r) in enumerate(d.regions)
        x = g[g.region .== r, :]
        dy = sa_shock(d; report_detail = :extended, sector_accounts = true)
        @test x.compensation_nominal ≈ _gc_labour(mm, dy, x, x.wage .* x.employment, ri, r) rtol =
            1e-12
        @test x.consumption_nominal ≈ x.consumption .* x.consumer_price rtol = 1e-12
    end
    dy = sa_shock(d; sector_accounts = true, report_detail = :extended)
    ro(c) = readout(:regional, c; region = :all)
    @test check_readout(ro(:compensation_nominal), mn, dy) === nothing
    @test occursin("compensation of employees: the wage bill with payroll tax, at current prices",
                   readout_note(ro(:compensation_nominal), mn, dy))
    @test occursin("exports to the other regions and the rest of the world, at current prices",
                   readout_note(ro(:exports_nominal), mm, dy))
    msg(f) = try f(); "" catch e; e isa Refusal ? e.msg : rethrow() end
    part = "is a part of the income or spending side at current prices, recorded with the \
        sector accounts at the extended detail"
    @test endswith(msg(() -> check_readout(ro(:government_nominal), mn, dy)), "regional \
        government_nominal $part under regional public agents; build with \
        ModelOptions(public_agents = :regional)")
    @test endswith(msg(() -> check_readout(ro(:compensation_nominal), mm,
                                           sa_shock(d; sector_accounts = true))),
                   "regional compensation_nominal $part; set report_detail = :extended")
end

# the aggregate identity C + G + I + N + X - M = the regions' product, relative to the product
const SA_AGG_TOL = 1e-10
const SA_DF = test_warns(() -> load_data(datadir("example_small"); consumer_tax_split = :final_use),
                         r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                         allow = LOAD_NOTES)
const SA_OPEN = load_data(datadir("small_open"))
"The table's system spending and outer trade at period 1: C, G, I, N, X, M at purchasers' prices."
function sa_agg_data(d)
    pb(v, m, t) = sum(v) + sum(m) + sum(t[r] / (1 - t[r]) *
        (sum(x for x in v[:, r] if x > 0; init = 0.0) + m[r]) for r in axes(v, 2))
    return [sum(d.c0_r), pb(d.gov_r, d.m_g0, d.tg0), pb(d.inv_r, d.m_i0, d.ti0),
            sum(d.invnt_r) + sum(d.m_n0), sum(x for x in d.exp0 if x > 0; init = 0.0),
            sum(d.imp0) + sum(d.m_c0) + sum(d.m_g0) + sum(d.m_i0) + sum(d.m_n0)]
end

@testset "the system's spending and outer trade tie to its product: $nm" for (nm, d, trs) in (
        ("small_open", SA_OPEN, (:external_pfx,)),
        ("example_small, final-use taxes", SA_DF, (:external_pfx, :mrio)))
    parts = [:consumption_nominal, :government_nominal, :investment_nominal,
             :inventories_nominal, :exports_nominal, :imports_nominal]
    for pa in (:national, :regional), tr in trs
        mm = build(d, ModelOptions(public_agents = pa, trade = tr))
        run(; kw...) = sa_run(mm, sa_shock(d; sector_accounts = true, report_detail = :extended,
                                           kw...))
        rs = Dict(v => run(gdp_valuation = v) for v in (:market, :factor_cost))
        S = Dict(v => r.agg.consumption_nominal .+ r.agg.government_nominal .+
                      r.agg.investment_nominal .+ r.agg.inventories_nominal .+
                      r.agg.exports_nominal .- r.agg.imports_nominal for (v, r) in rs)
        for (v, r) in rs
            a = r.agg
            gn = [sum(at(r.regional, t).gdp_nominal) for t in 1:4]
            @test a.gdp_nominal ≈ gn rtol = 1e-14
            @test a.gdp_nominal_expenditure ≈ gn rtol = SA_AGG_TOL
            v === :market && @test S[v] ≈ gn rtol = SA_AGG_TOL
            # at factor cost the product leaves out the final taxes the spending holds
            v === :factor_cost && @test all(S[v] .- gn .> 0)
            @test [a[1, c] for c in parts] ≈ sa_agg_data(d) rtol = 1e-12
            @test maximum(abs.(a.government_nominal .- a.government_nominal[1])) > 0
        end
        @test S[:market] ≈ S[:factor_cost] rtol = 1e-14
        tr === :mrio && @test all(rs[:market].agg.exports_nominal .== 0)
        nm == "small_open" && @test all(rs[:market].agg.exports_nominal .> 0)
        # a producing attribution moves the final taxes among regions, not out of the system
        p = run(tax_attribution = :producing)
        @test p.agg.gdp_nominal ≈ rs[:market].agg.gdp_nominal rtol = 1e-12
        @test p.agg.gdp_nominal_expenditure ≈ rs[:market].agg.gdp_nominal rtol = SA_AGG_TOL
        @test !isapprox(p.regional.gdp_nominal, rs[:market].regional.gdp_nominal; rtol = 1e-6)
    end
end

@testset "the system's columns: recorded with the accounts at the extended detail, any agents" begin
    d = SA_DS
    mn = build(d, ModelOptions())
    agg(; kw...) = sa_run(mn, sa_shock(d; kw...)).agg
    base, sx, ext, both = agg(), agg(sector_accounts = true), agg(report_detail = :extended),
                          agg(sector_accounts = true, report_detail = :extended)
    acc = String.(collect(AGG_ACCOUNTS))
    @test names(sx) == names(base) && names(ext) == names(base)
    @test names(both) == [names(base); acc]
    @test all(c -> isequal(base[!, c], both[!, c]), names(base))
    dy = sa_shock(d; sector_accounts = true, report_detail = :extended)
    ro(c) = readout(:agg, c)
    msg(f) = try f(); "" catch e; e isa Refusal ? e.msg : rethrow() end
    # levels under :legacy, which rescales volumes only; an index divides them too
    @test all(c -> check_readout(ro(c), mn, dy) === nothing, AGG_ACCOUNTS)
    @test all(c -> check_readout(ro(c), mn, _with(dy; agg_units = :level)) === nothing,
              AGG_ACCOUNTS)
    @test occursin("under agg_units = :index the agg frame divides columns by their own bases",
                   msg(() -> check_readout(ro(:gdp_nominal), mn, _with(dy; agg_units = :index))))
    li = sa_run(mn, _with(dy; agg_units = :level)).agg
    @test all(c -> both[!, c] == li[!, c], acc)
    @test occursin("imports across the system's outer border, its regions' trade netted, at \
        current prices", readout_note(ro(:imports_nominal), mn, dy))
    @test occursin("the system's expenditure-side GDP", readout_note(ro(:gdp_nominal_expenditure),
                                                                      mn, dy))
    @test endswith(msg(() -> check_readout(ro(:government_nominal), mn,
                                           sa_shock(d; sector_accounts = true))),
                   "agg government_nominal is the system's product or spending at current \
                   prices, recorded with the sector accounts at the extended detail; set \
                   report_detail = :extended")
end

@testset "chained sector volumes" begin
    @test _chain_link(2.0, 4.0, 6.0, 10.0) == 3.0
    @test _chain_link(2.0, 0.0, 0.0, 0.0) == 2.0
    @test _chain_link(2.0, -1e-9, 1e-9, 10.0) == 2.0        # zero against output
    @test isnan(_chain_link(2.0, -1e-7, 1e-7, 10.0))
    @test isnan(_chain_link(2.0, 1e-9, 1.0, 10.0))           # a zero last value now produces
    @test isnan(_chain_link(2.0, 0.0, 1.0, 10.0))
    @test isnan(_chain_link(2.0, -1.0, 1.0, 10.0))
    @test isnan(_chain_link(NaN, 1.0, 1.0, 1.0)) && isnan(_chain_link(NaN, 0.0, 0.0, 1.0))
    d = SA_DS
    mm = build(d, ModelOptions())
    dy = sa_shock(d; sector_accounts = true)
    fb = sa_run(mm, dy)
    ch = sa_run(mm, _with(dy; gdp_index = :chained))
    @test at(ch.sectoral, 1) == at(fb.sectoral, 1)
    @test !isapprox(ch.sectoral.value_added, fb.sectoral.value_added; rtol = 1e-6)
    # one leg a sector, so its output links as its quantity; legs at their own prices differ
    @test ch.sectoral.gross_output ≈ fb.sectoral.gross_output rtol = 1e-12
    mc = build(d, ModelOptions(trade = :mrio, public_agents = :regional, export_transform = :cet))
    cg(ix) = sa_run(mc, _with(dy; gdp_index = ix)).sectoral.gross_output
    @test !isapprox(cg(:chained), cg(:fixed_base); rtol = 1e-6)
    for c in (:gross_output_nominal, :value_added_nominal, :energy, :energy_nominal)
        @test ch.sectoral[!, c] == fb.sectoral[!, c]
    end
    # the link recomputed from the flows, at last period's prices over last period's nominal
    reset_model!(mm)
    dc = _start_run(mm, _with(dy; gdp_index = :chained))
    prev = nothing
    for t in 1:4
        @test _period!(dc, t)
        fl = dc.prodflows()
        P, pm, _ = dc.prodprices()
        if prev !== nothing
            Pl, pml = prev
            go = [sum(Pl[j, x] * fl.Oq[j, x] for x in eachindex(d.regions))
                  for j in eachindex(d.sectors)]
            va = [go[j] - sum(Pl[i, d.region_of[j]] * fl.Z[i, j] for i in eachindex(d.sectors)) -
                  pml[j] * fl.mq[j] for j in eachindex(d.sectors)]
            a, b = at(dc.sect, t - 1), at(dc.sect, t)
            @test b.gross_output ≈ a.gross_output .* go ./ a.gross_output_nominal rtol = 1e-12
            @test b.value_added ≈ a.value_added .* va ./ a.value_added_nominal rtol = 1e-12
        end
        prev = (copy(P), copy(pm))
    end
    # a sector whose last nominal value is zero and that now produces has no link
    reset_model!(mm)
    dc = _start_run(mm, _with(dy; gdp_index = :chained))
    @test _period!(dc, 1)
    dc.schain.van[2] = 0.0
    test_warns(() -> (@test _period!(dc, 2)),
               r"^period 2: the sector accounts of RegionA:g1 were not positive at last period's own prices, so their volumes are NaN from here on; use gdp_index = :fixed_base$")
    dc.schain.van[3] = 0.0
    # each period warns of the sectors it newly unlinks
    test_warns(() -> (@test _period!(dc, 3)),
               r"^period 3: the sector accounts of RegionA:g2 were not positive at last period's own prices, so their volumes are NaN from here on; use gdp_index = :fixed_base$")
    test_warns(() -> (@test _period!(dc, 4)))
    v = reshape(dc.sect.value_added, length(d.sectors), :)
    @test all(isnan, v[2, 2:4]) && !any(isnan, dc.sect.gross_output)
    @test all(isnan, v[3, 3:4]) && count(isnan, v) == 5
    # the big table's capped coke seller has a slightly negative benchmark value added
    db = SA_DB
    j = findfirst(==("RegionC:Coke oven and petroleum refinery"), db.sectors)
    @test -1e-5 * db.x0[j] < db.x0[j] - sum(db.Z0[:, j]) - db.imp0[j] < 0
    mb = build(db, ModelOptions())
    rb = test_warns(() -> sa_run(mb, sa_shock(db; sector_accounts = true, gdp_index = :chained)),
        r"^period 2: the sector accounts of RegionC:Coke oven and petroleum refinery were not positive at last period's own prices, so their volumes are NaN from here on; use gdp_index = :fixed_base$")
    vb = reshape(rb.sectoral.value_added, length(db.sectors), :)
    @test all(isnan, vb[j, 2:end]) && count(isnan, vb) == 3
    # with no factor income the three are zero at their own prices, not at last period's: no link
    rf = test_warns(() -> sa_run(mb, sa_shock(db; sector_accounts = true, gdp_index = :chained,
                                               gdp_valuation = :factor_cost)),
        r"^period 2: the sector accounts of RegionB:(Coke oven and petroleum refinery), RegionA:\1, RegionC:\1 were not positive at last period's own prices, so their volumes are NaN from here on; use gdp_index = :fixed_base$")
    vf = reshape(rf.sectoral.value_added, length(db.sectors), :)
    @test abs(vf[j, 1]) <= 1e-12 * db.x0[j]
    @test all(isnan, vf[j, 2:end]) && count(isnan, vf) == 9
end

@testset "chained factor cost nets the carbon levies at last period's rates" begin
    d = SA_DS
    R, nS = length(d.regions), length(d.sectors)
    mm = sa_build(d, ModelOptions(carbon = :tax, carbon_levy = :fuel))
    # a rising price, so last period's rate differs from this period's
    dc = _start_run(mm, sa_shock(d; sector_accounts = true, gdp_valuation = :factor_cost,
        gdp_index = :chained, carbon_price = (s, t) -> SA_CP * (t - 1) / 3))
    prev = nothing
    for t in 1:4
        @test _period!(dc, t)
        fl = dc.prodflows()
        P, pm, _ = dc.prodprices()
        _, ty, co, cf = dc.prodrates()
        if prev !== nothing
            Pl, pml, tyl, col, cfl = prev
            gross = [sum(Pl[j, x] * fl.Oq[j, x] for x in 1:R) * (1 - tyl[j]) -
                     sum(Pl[i, d.region_of[j]] * fl.Z[i, j] for i in 1:nS) - pml[j] * fl.mq[j]
                     for j in 1:nS]
            va = gross .- col .* fl.os .- cfl .* fl.fq
            vr(v) = [sum(v[sectors_in(d, ri)]) for ri in 1:R]
            a, b = at(dc.reg, t - 1), at(dc.reg, t)
            @test b.gdp ≈ a.gdp .* vr(va) ./ a.gdp_nominal rtol = 1e-12
            sa, sb = at(dc.sect, t - 1), at(dc.sect, t)
            @test sb.value_added ≈ sa.value_added .* va ./ sa.value_added_nominal rtol = 1e-12
            if t >= 3
                @test any(>(0), col) && any(>(0), cfl .* fl.fq)
                @test !isapprox(b.gdp, a.gdp .* vr(gross) ./ a.gdp_nominal; rtol = 1e-6)
            end
        end
        prev = (copy(P), copy(pm), copy(ty), copy(co), copy(cf))
    end
end

@testset "chained factor cost nets the border duty at last period's rates" begin
    d = SA_DS
    R, nS = length(d.regions), length(d.sectors)
    mm = build(d, ModelOptions(carbon = :tax, armington = :region, cbam_regions = SA_COAL))
    # a rising duty, so last period's rate differs from this period's
    dc = _start_run(mm, sa_shock(d; sector_accounts = true, gdp_valuation = :factor_cost,
        gdp_index = :chained, cbam_price = t -> SA_CP * (t - 1) / 3))
    prev = nothing
    for t in 1:4
        @test _period!(dc, t)
        fl = dc.prodflows()
        P, pm, _ = dc.prodprices()
        _, ty, _, _, du = dc.prodrates()
        if prev !== nothing
            Pl, pml, tyl, taul = prev
            rb(j) = d.region_of[j]
            gross = [sum(Pl[j, x] * fl.Oq[j, x] for x in 1:R) * (1 - tyl[j]) -
                     sum(Pl[i, rb(j)] * fl.Z[i, j] for i in 1:nS) - pml[j] * fl.mq[j]
                     for j in 1:nS]
            va = gross .- [sum(taul[i, rb(j)] * Pl[i, rb(j)] * fl.Z[i, j] for i in 1:nS)
                           for j in 1:nS]
            vr(v) = [sum(v[sectors_in(d, ri)]) for ri in 1:R]
            a, b = at(dc.reg, t - 1), at(dc.reg, t)
            @test b.gdp ≈ a.gdp .* vr(va) ./ a.gdp_nominal rtol = 1e-12
            sa, sb = at(dc.sect, t - 1), at(dc.sect, t)
            @test sb.value_added ≈ sa.value_added .* va ./ sa.value_added_nominal rtol = 1e-12
            if t >= 3
                @test any(>(0), taul)
                @test !isapprox(b.gdp, a.gdp .* vr(gross) ./ a.gdp_nominal; rtol = 1e-6)
            end
        end
        prev = (copy(P), copy(pm), copy(ty), copy(du.tau))
    end
end

@testset "a carbon rate in period one is the benchmark's" begin
    d = SA_DS
    R, nS = length(d.regions), length(d.sectors)
    mm = build(d, ModelOptions(carbon = :tax))
    dc = _start_run(mm, sa_shock(d; sector_accounts = true, gdp_valuation = :factor_cost,
                                 carbon_price = (s, t) -> 0.01 * SA_CP))
    @test _period!(dc, 1) && _period!(dc, 2)
    @test all(>=(0), dc.bench.co) && any(>(0), dc.bench.co)
    @test dc.bench.co == dc.prodrates()[3]
    fl = dc.prodflows()
    va = [sum(fl.Oq[j, :]) * (1 - d.ty0[j]) - dc.bench.co[j] * fl.os[j] -
          sum(fl.Z[:, j]) - fl.mq[j] for j in 1:nS]
    @test at(dc.sect, 2).value_added ≈ va rtol = 1e-12
    @test reg_col(d, (; regional = dc.reg), :gdp, 2) ≈
          [sum(va[sectors_in(d, ri)]) for ri in 1:R] rtol = 1e-12
end

@testset "chained equals fixed base on a balanced path" begin
    d = SA_DS
    o = ModelOptions(baseline_scale = true)
    f = (r, t) -> 1.02^(t - 1)
    dy = dynoff(n_periods = 4, lref = f, scale = f, scale_pop = f, kref = f,
                scale_external = t -> 1.02^(t - 1), sector_accounts = true)
    mm = build(d, o)
    fb = sa_run(mm, dy)
    ch = sa_run(mm, _with(dy; gdp_index = :chained))
    @test fb.sectoral.gross_output[end] > 1.05 * fb.sectoral.gross_output[1]
    for c in (:gross_output, :value_added)
        @test ch.sectoral[!, c] ≈ fb.sectoral[!, c] rtol = 1e-8
    end
end

@testset "energy_goods" begin
    d = SA_DS
    mm = build(d, ModelOptions())
    eg = ["RegionA:g1", "RegionB:g1", "RoW:g2"]
    ix = findall(in(eg), d.sectors)
    v = sa_run(mm, sa_shock(d; sector_accounts = true, energy_goods = eg))
    w = sa_run(mm, sa_shock(d; sector_accounts = true,
                            energy_goods = Dict(eg[1] => 2.0, eg[2] => 2.0, eg[3] => 2.0)))
    h = sa_run(mm, sa_shock(d; sector_accounts = true, energy_goods = Dict(eg[1] => 0.5)))
    r1 = at(v.sectoral, 1)
    @test r1.energy ≈ [sum(d.Z0[ix, j]) for j in eachindex(d.sectors)] rtol = 1e-9
    @test reg_col(d, v, :household_energy, 1) ≈ vec(sum(d.cons0[ix, :], dims = 1)) rtol = 1e-9
    @test any(>(0), r1.energy) && all(>(0), v.regional.household_energy)
    @test w.sectoral.energy == 2 .* v.sectoral.energy
    @test w.regional.household_energy == 2 .* v.regional.household_energy
    @test w.sectoral.energy_nominal == v.sectoral.energy_nominal
    @test h.regional.household_energy[1] ≈ 0.5 * d.cons0[ix[1], 1] rtol = 1e-9
    @test v.sectoral.energy != v.sectoral.energy_nominal
    ref(msg; kw...) = @test_throws msg run_dynamics(mm, dynoff(n_periods = 1; kw...))
    ref(
        r"energy_goods names Nowhere:g1, RegionA:nope, not sectors of this dataset; name each in full",
        sector_accounts = true, energy_goods = ["RegionA:nope", "Nowhere:g1", "RegionA:g1"])
    ref(r"energy_goods names no good, so the energy columns count nothing",
        sector_accounts = true, energy_goods = String[])
    ref(r"energy_goods names no good", sector_accounts = true,
        energy_goods = Dict{String,Float64}())
    for x in (-1.0, NaN, Inf)
        ref(Regex("energy_goods weighs RegionA:g1 at $x; give a finite, non-negative weight"),
            sector_accounts = true, energy_goods = Dict("RegionA:g1" => x))
    end
    two = ["RegionB:g1" => -1.0, "RegionA:g1" => NaN]
    for ps in (two, reverse(two))
        ref(Refusal("energy_goods weighs RegionA:g1 at NaN; give a finite, non-negative weight per \
            benchmark money unit"), sector_accounts = true, energy_goods = Dict(ps))
    end
    ref(r"accounts, which this run does not report; set sector_accounts = true",
        energy_goods = ["RegionA:g1"])
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 1, energy_goods = ["g1"],
                                                 sector_accounts = true))
end

@testset "value added sums to the product under other builds" begin
    dl = les_data(datadir("example_small"))
    pr = (trade = :mrio, public_agents = :regional)
    for (d, o) in ((dl, ModelOptions(les = true)),
                   (SA_DS, ModelOptions(; pr..., export_transform = :cet)),
                   (SA_DS, ModelOptions(armington = :cell)),
                   (SA_DS, ModelOptions(; pr..., armington = :region)),
                   (SA_DS, ModelOptions(; pr..., armington = :cell, armington_scope =
                       [:intermediate, :consumption, :government, :investment])))
        mm = build(d, o)
        res = sa_run(mm, sa_shock(d; sector_accounts = true, gdp_valuation = :factor_cost))
        @test nrow(res.agg) == 4
        @test maximum(abs.(res.sectoral.output .- 1)) > 1e-4
        for t in 1:4
            @test by_region(d, res, :value_added, t) ≈ reg_col(d, res, :gdp, t) rtol = 1e-8
        end
        # under the transformation the output is the sum of its legs
        o.export_transform === :cet &&
            @test at(res.sectoral, 1).gross_output ≈ d.x0 rtol = 1e-8
    end
end

@testset "the accounts read alike off the production side" begin
    d = SA_DS
    mm = build(d, ModelOptions())
    p = sa_run(mm, sa_shock(d; sector_accounts = true))
    for side in (:income, :expenditure)
        side === :expenditure && (mm = build(d, ModelOptions(public_agents = :regional)))
        a = sa_run(mm, sa_shock(d; sector_accounts = true, gdp_side = side))
        b = side === :income ? p : sa_run(mm, sa_shock(d; sector_accounts = true))
        @test names(a.sectoral) == names(b.sectoral)
        for c in SA_COLS
            @test a.sectoral[!, c] == b.sectoral[!, c]
        end
        @test a.regional.household_energy == b.regional.household_energy
    end
end

@testset "trade and footprint split a national row on one rule where its key's sign flips" begin
    d = load_data(datadir("example_small"))
    f, v = d.invnt_r, [1.5^5, 1.01^5, 1.01^5]
    w, wn = national_key(f, v)
    net = vec(sum(f, dims = 2))
    flip = findall(i -> net[i] != 0 && wn[i] * net[i] <= 0, axes(f, 1))
    ok = setdiff(findall(!iszero, net), flip)
    @test length(flip) == 1 && wn[only(flip)] > 0 > net[only(flip)]
    sh = national_shares(f, v)
    # the flipped row keeps its benchmark cells; the rest take the key on each index
    @test sh[flip, :] == f[flip, :] ./ net[flip]
    @test sh[ok, :] == w[ok, :] ./ wn[ok]
    @test all(isapprox.(sum(sh[[ok; flip], :], dims = 2), 1; rtol = 1e-14))
    mm = build(d, ModelOptions(national_allocation = :quantity))
    test_warns(() -> run_dynamics(mm, dynoff(n_periods = 1)); allow = AUTO_EMISSIONS)
    @test emissions_footprint(mm; relsc = v).nkey[:NVA] == sh
end

@testset "a growth check's run: a stop is its note, any other error propagates" begin
    mm = build(SA_DS, ModelOptions())
    boom(r, t) = t >= 2 ? error("an error inside the run") : 0.0
    @test_throws ErrorException("an error inside the run") _gc_run(mm,
        sa_shock(SA_DS; epsilon = boom), "the grown run")
    halt(r, t) = t >= 2 ? stop_run("a stop inside the run") : 0.0
    res, _, note = _gc_run(mm, sa_shock(SA_DS; epsilon = halt), "the grown run")
    @test res === nothing && note == "the grown run stops with: a stop inside the run"
    @test_throws Refusal _gc_run(mm, sa_shock(SA_DS; rho1 = 2.0), "the grown run")
end
