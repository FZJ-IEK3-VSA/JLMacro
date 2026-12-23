@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(HF_D) || include(joinpath(@__DIR__, "baseline_history_fit_setup.jl"))

# product taxes by the goods' origin, and every term of a region's market product
const HF_DYN3P = dynoff(n_periods = 3, sector_accounts = true, report_detail = :extended,
                        tax_attribution = :producing)
# the families that read a region's market product, which a producing attribution moves
const HF_PROD = [:gdp, :labour_share, :investment_share, :government_share, :trade_shares]

"The origin datum of run `res` at period t: base-year-price purchases, each price over period 1's."
function hf_origin(res, d, t)
    h = res.household[res.household.sector .!= OUTSIDE_GOOD, :]
    q, pr = zeros(size(d.cons0)), Dict{String,Float64}()
    for r in eachrow(h[h.period .== t, :])
        q[findfirst(==(r.sector), d.sectors), findfirst(==(r.region), d.regions)] = r.consumption
        pr[r.sector] = r.price / hf_at(h[h.region .== r.region, :], :price, 1, :sector, r.sector)
    end
    return (prices = pr, volumes = q)
end

"Table d's market product by region, final taxes at their goods' origins, by purchases q."
function hf_by_origin(d, d0, m, q)
    # households' taxes by q, sectors × regions; public columns' by d0's cells as build m reads them
    R = eachindex(d.regions)
    org(c) = [sum(c[i, x] for i in sectors_in(d, ro); init = 0.0) for ro in R, x in R]
    shr(o, own) = [sum(o[:, x]) > 0 ? o[ro, x] / sum(o[:, x]) : own * (ro == x) for ro in R, x in R]
    cells(v, c) = national_blocks(m.opts, c) ? national_cells(v) : v
    sg = shr(org(max.(cells(d0.gov_r, :government), 0.0)), 1.0)
    si = shr(org(max.(cells(d0.inv_r, :investment), 0.0)), 1.0)
    sh = shr(org(q), 0.0)
    # each public column's wedge on its own purchases and imports, the households' take the rest
    w(v, mi, t) = [t[x] / (1 - t[x]) * (sum(max.(v[:, x], 0.0)) + mi[x]) for x in R]
    tg, ti = w(d.gov_r, d.m_g0, d.tg0), w(d.inv_r, d.m_i0, d.ti0)
    hh = d.ctax0 .- tg .- ti
    return [sum(d.l0[i] + d.kd0[i] + d.tax0[i] for i in sectors_in(d, r)) +
            sum(hh[x] * sh[r, x] + tg[x] * sg[r, x] + ti[x] * si[r, x] for x in R) for r in R]
end

"Producing-attribution targets of `fams` from run `rp`'s origin datum, checked, its drivers found."
function hf_producing(case, m, d, d1, rp, p, fams)
    regs = d.regions
    gn(t) = rp.regional.gdp_nominal[rp.regional.period .== t]
    o = hf_origin(rp, d, 3)
    gr(c, r) = hf_at(rp.regional, c, 3, :region, r) / hf_at(rp.regional, c, 1, :region, r)
    df = Dict(r => gr(:gdp_nominal, r) / gr(:gdp, r) for r in regs)
    tk(; kw...) = targets_from_data(d, d1, m; years = 2, families = fams, deflator = df,
                                    tax_attribution = :producing, kw...)
    h = tk(origin_prices = o.prices)
    byo = [sum(o.volumes[sectors_in(d, ro), x]) for ro in eachindex(regs), x in eachindex(regs)]
    for x in (tk(origin_volumes = o.volumes), tk(origin_volumes = byo),
              tk(origin_prices = o.prices, origin_volumes = o.volumes))
        @test x.table.base == h.table.base
        @test isapprox(x.table.value, h.table.value; rtol = 1e-14)
    end
    g = h.table[h.table.family .=== :gdp, :]
    gap = maximum(abs, g.later ./ gn(3) .- 1)
    @test gap <= 1e-12
    @test g.base ≈ gn(1) rtol = 1e-12
    # value shares, one price for every origin, miss the product the run records
    v = tk(origin_prices = 1.0).table
    miss = maximum(abs, v.later[v.family .=== :gdp] ./ gn(3) .- 1)
    @test 5e-5 < miss < 5e-4
    for (i, tg) in enumerate(h)
        x = readout_values(tg.readout, rp, m, HF_DYN3P)
        r = h.table[h.table.target .== i, :]
        HISTORY_FAMILIES[r.family[1]].kind === :ratio && @test x[1] ≈ r.base[1] rtol = 1e-12
        @test x[3] ≈ tg.values[1] rtol = 1e-12
    end
    f = hf_fit(case, hf_ins(regions = regs), h, HF_DYN3P, p; mm = m)
    @test f.status === :converged && f.met && maximum(abs, f.p .- p) <= 1e-9
    # read under a producing attribution, the targets refuse a run under the other
    sp = BaselineSpec(instruments = hf_ins(regions = regs), targets = h, uncertainty = :none)
    e = try baseline_design(sp, m, HF_DYN3) catch x; x end
    @test e isa Refusal && occursin("its values assume tax_attribution = :producing", e.msg)
    return h, miss
end

const HF_RESRP = hf_run(hf_ins(), HF_P, HF_DYN3P; mm = HF_MR)

@testset "producing attribution: each region's product from its households' origin volumes" begin
    h, _ = hf_producing("producing attribution, regional agents", HF_MR, HF_D, HF_D1R,
                        HF_RESRP, HF_P, HF_PROD)
    @test length(h) == 18
    # one family held out: the fit on the others predicts it
    sp = BaselineSpec(instruments = hf_ins(), targets = h, uncertainty = :none)
    t = @elapsed c = hindcast(HF_MR, HF_DYN3P, sp; hold_out = :gdp)
    push!(HF_COST, ("hindcast gdp, producing attribution", nrow(c.fit.targets),
                    length(c.fit.p), c.fit.evaluations, t, maximum(abs, c.fit.p .- HF_P),
                    maximum(abs, c.held.miss_scaled)))
    @test c.fit.met && maximum(abs, c.fit.p .- HF_P) <= 1e-9
    @test nrow(c.held) == 3 && maximum(abs, c.held.miss_scaled) <= 1e-8
    @test all(startswith.(c.held.label, "gdp: ")) && c.skill >= 1 - 1e-8
    # the open table, its rest of the world outside: each region's trade inside and outside it
    rc = hf_run(hf_ins(regions = HF_RO), HF_PO, HF_DYN3; mm = HF_MOR)
    rp = hf_run(hf_ins(regions = HF_RO), HF_PO, HF_DYN3P; mm = HF_MOR)
    d1o = hf_data(rc, HF_DO, 3)
    @test all(>=(0), d1o.exp0) && all(>=(0), d1o.Z0)
    hc = targets_from_data(HF_DO, d1o, HF_MOR; years = 2, families = HF_RATIOS)
    @test length(hc) == 10 && count(startswith.(hc.table.label, "trade_shares")) == 4
    for (i, tg) in enumerate(hc)
        v = readout_values(tg.readout, rc, HF_MOR, HF_DYN3)
        @test v[1] ≈ hc.table.base[hc.table.target .== i][1] rtol = 1e-12
        @test v[3] ≈ tg.values[1] rtol = 1e-12
    end
    hf_producing("producing attribution, open table", HF_MOR, HF_DO, d1o, rp, HF_PO, HF_PROD)
    # national agents: the product and the labour share by region, read alike
    rn = hf_run(hf_ins(), HF_P, HF_DYN3P)
    hf_producing("producing attribution, national agents", HF_MM, HF_D, HF_D1, rn, HF_P,
                 [:gdp, :labour_share])
end

@testset "period 1 of a table whose public columns carry product taxes, as builds book them" begin
    df = test_warns(() -> load_data(datadir("example_small"); consumer_tax_split = :final_use),
                    r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                    allow = LOAD_NOTES)
    # national agents share their take by purchases in blocks, else by the income key
    for o in (ModelOptions(public_agents = :regional), ModelOptions(),
              ModelOptions(national_allocation = :quantity, armington = :cell),
              ModelOptions(national_allocation = :quantity, armington = :region),
              ModelOptions(public_agents = :regional, armington = :region),
              ModelOptions(public_agents = :regional, les = true, armington = :cell),
              ModelOptions(public_agents = :regional, armington = :region,
                           armington_scope = [:intermediate, :government, :investment]),
              ModelOptions(armington = :region, armington_scope = [:intermediate]))
        mf = build(df, o)
        for a in (:consuming, :producing)
            reset_model!(mf)
            res = run_dynamics(mf, dynoff(n_periods = 1, sector_accounts = true,
                                          report_detail = :extended, tax_attribution = a))
            tk() = targets_from_data(df, df, mf; years = 1, families = [:gdp, :labour_share],
                                     deflator = 1.0, tax_attribution = a, origin_prices = 1.0)
            # households buying composites with other users read at the pool's origin mix
            t = tk().table
            @test t.base[t.family .=== :gdp] ≈ res.regional.gdp_nominal rtol = 1e-12
            @test t.base[t.family .=== :labour_share] ≈
                  res.regional.compensation_nominal ./ res.regional.gdp_nominal rtol = 1e-12
        end
    end
end

@testset "armington = :region off the households' purchases: a producing attribution exact" begin
    df = test_warns(() -> load_data(datadir("example_small"); consumer_tax_split = :final_use),
                    r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                    allow = LOAD_NOTES)
    # public composites list each origin in the run's final frame at the composite's split
    for (d, pub, sc) in ((df, :regional, [:intermediate]), (df, :national, [:intermediate]),
                         (HF_D, :regional, [:intermediate, :government, :investment]),
                         (HF_D, :regional, [:government, :investment]),
                         (HF_D, :national, Symbol[]))
        m = build(d, ModelOptions(; baseline_scale = true, demand_shifters = true,
                                  public_agents = pub, armington = :region,
                                  armington_scope = sc))
        dy = dynoff(n_periods = 3, sector_accounts = true, report_detail = :extended,
                    tax_attribution = :producing)
        rp = hf_run(hf_ins(), HF_P, dy; mm = m)
        d1 = hf_data(hf_run(hf_ins(), HF_P, HF_DYN3; mm = m), d, 3)
        h = targets_from_data(d, d1, m; years = 2, families = [:gdp, :labour_share],
                              deflator = 1.0, tax_attribution = :producing,
                              origin_prices = hf_origin(rp, d, 3).prices)
        t = h.table[h.table.family .=== :gdp, :]
        gn(k) = rp.regional.gdp_nominal[rp.regional.period .== k]
        @test t.base ≈ gn(1) rtol = 1e-12
        @test t.later ≈ gn(3) rtol = 1e-12
        @test all(x.assumes.armington[end] == (armington = :region, armington_scope = sc)
                  for x in h)
        sp = BaselineSpec(instruments = hf_ins(), targets = h, uncertainty = :none)
        @test baseline_design(sp, m, dy) isa BaselineDesign
        # a scope naming the same categories in another order is the same scope
        length(sc) == 3 || continue
        mr = build(d, ModelOptions(m.opts; armington_scope = reverse(sc)))
        @test baseline_design(sp, mr, dy) isa BaselineDesign
    end
end

"Table x with the pooled users' cells of run `res` at t, the composites' buyers in state ms."
function hf_pool_cells(x, res, ms, d, t)
    f = res.final[(res.final.period .== t) .& (res.final.sector .!= OUTSIDE_GOOD), :]
    function cells(u)
        c = zeros(size(d.cons0))
        for r in eachrow(f[f.user .=== u, :])
            c[findfirst(==(r.sector), d.sectors), findfirst(==(r.region), d.regions)] +=
                r.purchase * r.price
        end
        return c
    end
    # national agents' purchases carry no buying region, and their columns pool nothing
    any(isempty, f.region) || (x = _with(x; gov_r = cells(:government),
                                         inv_r = cells(:investment), invnt_r = cells(:inventory)))
    :intermediate in arm_scope(ms.opts) || return x
    # each sector's composite purchases, split as the composite buys its origins
    M, Z = ms.m, zeros(size(d.Z0))
    cd(a, c) = _value(compensated_demand(a, c; depth = 0))
    for (id, rb) in enumerate(ms.arm_r)
        a, pc = M[:AC][id], M[:PCARM][id]
        for j in sectors_in(d, rb)
            y = M[:Y][d.sectors[j]]
            isempty(MPSGE.netputs(y, pc)) && continue
            q = cd(y, pc) * value(y) / -cd(a, pc)
            for i in eachindex(d.sectors)
                c = _pdv(ms, i, rb)
                (c === nothing || isempty(MPSGE.netputs(a, c))) && continue
                Z[i, j] += q * cd(a, c) * value(c)
            end
        end
    end
    return _with(x; Z0 = Z)
end

@testset "households buying regional composites: the pool's origin mix, exact" begin
    for (sc, pub) in (([:consumption], :regional),
                      ([:consumption, :government, :investment, :inventory], :regional),
                      ([:intermediate, :consumption], :regional),
                      ([:intermediate, :consumption], :national))
        m = build(HF_D, ModelOptions(; baseline_scale = true, demand_shifters = true,
                                     public_agents = pub, armington = :region,
                                     armington_scope = sc))
        ms = deepcopy(m)
        rc = hf_run(hf_ins(), HF_P, HF_DYN3; mm = m, into = ms)
        rp = hf_run(hf_ins(), HF_P, HF_DYN3P; mm = m)
        d1 = hf_pool_cells(hf_data(rc, HF_D, 3), rc, ms, HF_D, 3)
        pr = hf_origin(rp, HF_D, 3).prices
        tk(; kw...) = targets_from_data(HF_D, d1, m; years = 2, families = [:gdp, :labour_share],
                                        tax_attribution = :producing, kw...)
        h = tk(deflator = 1.0, origin_prices = pr)
        t = h.table[h.table.family .=== :gdp, :]
        gn(k) = rp.regional.gdp_nominal[rp.regional.period .== k]
        @test t.base ≈ gn(1) rtol = 1e-12
        @test t.later ≈ gn(3) rtol = 1e-12
        @test all(x.assumes.armington[end] == (armington = :region, armington_scope = sc)
                  for x in h)
        @test occursin("origin_volumes gives the households' own origin mix, and under \
            armington = :region they buy composites whose mix pools every user in \
            armington_scope; give origin_prices alone", something(hf_msg(() ->
                tk(deflator = 1.0, origin_volumes = hf_origin(rp, HF_D, 3).volumes)), "none"))
        # the known drivers found on the product and the labour share
        gr(c, r) = hf_at(rp.regional, c, 3, :region, r) / hf_at(rp.regional, c, 1, :region, r)
        fd = Dict(r => gr(:gdp_nominal, r) / gr(:gdp, r) for r in HF_R)
        hd = tk(deflator = fd, origin_prices = pr)
        f = hf_fit("composites: $(join(sc, ", ")), $pub", hf_ins(), hd, HF_DYN3P, HF_P; mm = m)
        @test f.status === :converged && f.met && maximum(abs, f.p .- HF_P) <= 1e-9
    end
end

# a run's options that put a term into a region's market product, and its drivers
const HF_CP = 0.25 / maximum(HF_D.co2 ./ HF_D.x0)
const HF_CARB = (carbon_price = (s, t) -> t >= 2 ? HF_CP : 0.0,)
const HF_HHF = (carbon = :tax, carbon_hh = true, household_emissions = :fuel)
const HF_HH = (HF_CARB..., carbon_price_hh = (r, t) -> t >= 2 ? 0.02 * sum(HF_D.cons0[:, 1]) /
                                                                 HF_D.co2_hh[1] : 0.0)
const HF_BIG = HF_D.sectors[argmax(HF_D.x0)]
const HF_FUEL = r"^household_emissions = :fuel: fuel is under half of the household's purchases "
"A tariff declared at 0 on the second region's goods bought in the first, of table d."
hf_tariff(d) = Dict((s, d.regions[1]) => 0.0 for s in d.sectors
                    if startswith(s, d.regions[2] * ":"))
const HF_TAR = (tariff = (sn, rb, t) -> t >= 2 ? 0.2 : 0.0,)
const HF_MDP = (import_duty = (s, t) -> t >= 2 ? 0.2 : 0.0,)
const HF_CBP = (carbon_price = (s, t) -> t >= 2 && !startswith(s, HF_RO[end]) ? HF_CP : 0.0,
                cbam_price = t -> t >= 2 ? HF_CP : 0.0)
# a tariff, a border duty and an import duty on one open table
const HF_ALL = (esub_imp = 2.0, carbon = :tax, armington = :cell, cbam_regions = HF_RO[1:1],
                tariff = hf_tariff(HF_DO),
                import_duty = Dict(s => 0.0 for (j, s) in enumerate(HF_DO.sectors)
                                   if HF_DO.imp0[j] > 0))
const HF_TERMS = [
    ("public wedges", :final_use, (;), (;)),
    ("balanced consumer tax", :final_use, (fiscal = :balanced, fiscal_instrument = :tc), (;)),
    ("carbon tax on output", :plain, (carbon = :tax,), HF_CARB),
    ("household fuel levy", :plain, HF_HHF, HF_HH),
    ("government levied", :plain, merge(HF_HHF, (government_carbon = :levied,)), HF_HH),
    ("output cap", :plain, (cap_sectors = [HF_BIG],),
     (caps = (s, t) -> s == HF_BIG && t >= 2 ? 0.95 : Inf,)),
    ("tariff", :plain, (armington = :cell, tariff = Dict((s, HF_R[1]) => 0.0 for s in HF_D.sectors
                                                         if startswith(s, HF_R[2] * ":"))),
     (tariff = (sn, rb, t) -> t >= 2 ? 0.2 : 0.0,)),
    ("border duty", :plain, (carbon = :tax, armington = :cell, cbam_regions = HF_R[1:2]),
     (carbon_price = (s, t) -> t >= 2 && !startswith(s, HF_R[3]) ? HF_CP : 0.0,
      cbam_price = t -> t >= 2 ? HF_CP : 0.0)),
    ("import duty", :open, (esub_imp = 2.0, import_duty = Dict(s => 0.0 for (j, s) in
                                                               enumerate(HF_DO.sectors)
                                                               if HF_DO.imp0[j] > 0)),
     (import_duty = (s, t) -> t >= 2 ? 0.2 : 0.0,)),
    ("public wedges and imports", :open_final_use, (;), (;)),
    ("all three duties", :open, HF_ALL, merge(HF_TAR, HF_MDP, HF_CBP)),
    ("tariff and wedges", :final_use, (armington = :cell, tariff = hf_tariff(HF_D)), HF_TAR),
    ("all three duties and wedges", :open_final_use, HF_ALL, merge(HF_TAR, HF_MDP, HF_CBP)),
    ("tariff subsidy", :plain, (armington = :cell, tariff = hf_tariff(HF_D)),
     (tariff = (sn, rb, t) -> t >= 2 ? -0.1 : 0.0,)),
    ("tariff on inventories", :plain, (armington = :cell, tariff = hf_tariff(HF_D),
                                       armington_scope = [:intermediate, :consumption,
                                                          :government, :investment, :inventory]),
     HF_TAR)]
# each duty case: an option of another duty a run is refused on, and the text the refusal holds
const HF_DUTY = Dict(
    "tariff" => ((tariff = Dict(k => 0.1 for k in keys(hf_tariff(HF_D))),),
                 "its values assume tariff = Dict("),
    "border duty" => ((cbam_regions = HF_R[1:1],),
                      "its values assume cbam_regions = $(repr(HF_R[1:2]))"),
    "import duty" => ((import_duty = Dict{String,Float64}(),),
                      "its values assume import_duty = Dict("),
    "all three duties" => ((tariff = Dict{Tuple{String,String},Float64}(),),
                           "and this run has tariff = Dict{Tuple{String, String}, Float64}()"),
    "tariff and wedges" => ((tariff = Dict{Tuple{String,String},Float64}(),),
                            "its values assume tariff = Dict("),
    "all three duties and wedges" => ((cbam_regions = String[],),
                                      "and this run has cbam_regions = String[]"),
    "tariff subsidy" => ((tariff = Dict(k => -0.1 for k in keys(hf_tariff(HF_D))),),
                         "its values assume tariff = Dict("),
    "tariff on inventories" => ((tariff = Dict(k => 0.1 for k in keys(hf_tariff(HF_D))),),
                                "its values assume tariff = Dict("))

@testset "every term of a region's market product: read from the tables, or refused" begin
    df = test_warns(() -> load_data(datadir("example_small"); consumer_tax_split = :final_use),
                    r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                    allow = LOAD_NOTES)
    dfo = test_warns(() -> load_data(datadir("small_open"); consumer_tax_split = :final_use),
                     r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                     allow = LOAD_NOTES)
    @test any(!=(0), dfo.m_g0) && any(!=(0), dfo.m_i0) && all(dfo.tg0 .> 0) && all(dfo.ti0 .> 0)
    tabs = Dict(:plain => HF_D, :final_use => df, :open => HF_DO, :open_final_use => dfo)
    for (name, tab, o, dk) in HF_TERMS, pub in (:regional, :national)
        d = tabs[tab]
        ins, p = hf_ins(regions = d.regions), HF_P[eachindex(d.regions)]
        # a consumer tax balancing each region's budget keeps its receipts there
        inc = o == (fiscal = :balanced, fiscal_instrument = :tc) && pub === :regional ?
              (tax_incidence = :source_region,) : (;)
        mk() = build(d, ModelOptions(; baseline_scale = true, demand_shifters = true,
                                     public_agents = pub, o..., inc...))
        m = haskey(o, :household_emissions) ? test_warns(mk, HF_FUEL) : mk()
        dy(a) = dynoff(; n_periods = 3, sector_accounts = true, report_detail = :extended,
                       tax_attribution = a, dk...)
        ms = deepcopy(m)
        rc = hf_run(ins, p, dy(:consuming); mm = m, into = ms)
        duty = haskey(HF_DUTY, name)
        # the run's duty take by buying region and user, where it levies one
        @test haskey(rc, :duties) == duty
        duty && @test names(rc.duties) == ["period"; "region"; String.(collect(DUTY_USERS))] &&
                      all(in(keys(GROWTH_CLASSES[:duties])), Symbol.(names(rc.duties)))
        # a subsidy's take is negative; an inventory nest's duty is that user's take
        name == "tariff subsidy" && @test any(<(0), rc.duties.consumption) &&
                                          all(<=(0), Matrix(rc.duties[!, 3:end]))
        haskey(o, :armington_scope) && @test any(>(0), rc.duties.inventory) &&
                                             duty_users(d, m.opts)[end] === :inventory
        d1 = hf_data(rc, d, 3)
        # national blocks' purchases by region, which the run's national frame does not split
        pub === :national && (tab === :open_final_use || duty && tab === :final_use) &&
            (d1 = hf_blocks(d1, ms, d))
        # and each region's duty on public purchases in its own column's product tax
        pub === :national && duty && (d1 = hf_duty_wedges(d1, hf_duty_matrix(rc, 3, d)))
        for a in (:consuming, :producing)
            res = a === :consuming ? rc : hf_run(ins, p, dy(a); mm = m)
            tk(; deflator = 1.0, kw...) = targets_from_data(d, d1, m; years = 2, deflator,
                families = [:gdp, :labour_share], tax_attribution = a,
                origin_prices = hf_origin(res, d, 3).prices, kw...)
            # a duty stays where it is bought, which the later table's taxes do not split
            need = duty && (a === :producing || pub === :national &&
                                                any(in(duty_users(d, m.opts)),
                                                    (:government, :investment)))
            need && @test occursin("give duty_take, the later year's duties by user",
                                   something(hf_msg(tk), "none"))
            h = duty ? tk(duty_take = hf_duties(res, 3)) : tk()
            t = h.table[h.table.family .=== :gdp, :]
            gn(k) = res.regional.gdp_nominal[res.regional.period .== k]
            sp = BaselineSpec(instruments = ins, targets = h, uncertainty = :none)
            @test t.base ≈ gn(1) rtol = 1e-12
            @test t.later ≈ gn(3) rtol = 1e-12
            @test baseline_design(sp, m, dy(a)) isa BaselineDesign
            # national agents' take on the tables' regional rates is noted with its size
            @test all(occursin.("national agents share the public take", t.note)) ==
                  (pub === :national && tab in (:final_use, :open_final_use))
            # the size it notes: the larger move of either table's own market product
            if pub === :national && tab in (:final_use, :open_final_use) && a === :consuming
                for (ri, r) in enumerate(d.regions)
                    k = only(findall(occursin.(r, t.label)))
                    g = max(abs(_hs_gdp(d, ri, :market) / t.base[k] - 1),
                            abs(_hs_gdp(d1, ri, :market) / t.later[k] - 1))
                    said = "would move this product by $(round(g; sigdigits = 3))"
                    @test g > 1e-4 && endswith(t.note[k], said)
                end
            end
            # and under :producing, with each origin's goods taxed: purchases at base-year prices
            if pub === :national && tab in (:final_use, :open_final_use) && a === :producing &&
               !duty && m.opts.armington !== :region
                pr = hf_origin(res, d, 3).prices
                q1 = max.(d1.cons0, 0.0) ./ [get(pr, s, 1.0) for s in d1.sectors]
                yb, yl = hf_by_origin(d, d, m, max.(d.cons0, 0.0)), hf_by_origin(d1, d, m, q1)
                for (ri, r) in enumerate(d.regions)
                    k = only(findall(occursin.(r, t.label)))
                    g = max(abs(yb[ri] / t.base[k] - 1), abs(yl[ri] / t.later[k] - 1))
                    said = "would move this product by $(round(g; sigdigits = 3))"
                    @test g > 1e-4 && endswith(t.note[k], said)
                end
            end
            need || continue
            # read with the duty take, the targets hold on the build's duties alone
            @test all(x -> x.assumes.tariff == m.opts.tariff &&
                           x.assumes.import_duty == m.opts.import_duty &&
                           x.assumes.cbam_regions == m.opts.cbam_regions, h)
            if pub === :regional
                mo = build(d, ModelOptions(m.opts; HF_DUTY[name][1]...))
                @test occursin(HF_DUTY[name][2], something(hf_msg(() -> baseline_design(sp, mo,
                                                                                     dy(a))),
                                                           "none"))
            end
            a === :producing || continue
            # the known drivers found on the product and the labour share
            gr(c, r) = hf_at(res.regional, c, 3, :region, r) / hf_at(res.regional, c, 1, :region, r)
            fd = Dict(r => gr(:gdp_nominal, r) / gr(:gdp, r) for r in d.regions)
            hd = tk(duty_take = hf_duties(res, 3), deflator = fd)
            f = hf_fit("duties: $name, $pub agents", ins, hd, dy(a), p; mm = m)
            @test f.status === :converged && f.met && maximum(abs, f.p .- p) <= 1e-9
        end
    end
end

@testset "history cost" begin
    show(stdout, MIME"text/plain"(), HF_COST; allrows = true, allcols = true)
    println()
    @test nrow(HF_COST) >= 10
end
