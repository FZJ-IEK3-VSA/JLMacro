@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "calibration identity ($name)" for name in ("example_small", "example_big")
    d = load_data(datadir(name))
    @test d.x0 ≈ vec(sum(d.Z0, dims = 2)) .+ vec(sum(d.cons0, dims = 2)) .+
                 vec(sum(d.gov_r, dims = 2)) .+ vec(sum(d.inv_r, dims = 2)) .+
                 vec(sum(d.invnt_r, dims = 2)) .+ d.exp0
    @test all(d.kd0 .>= 0)
    @test length(d.regions) >= 1
end

@testset "exio3 satellite accounts round-trip" begin
    d = load_data(datadir("example_big"); consumption_prices = :basic)   # the columns as recorded
    @test d.x0 ≈ vec(sum(d.Z0, dims = 2)) .+ vec(sum(d.cons0, dims = 2)) .+
                 vec(sum(d.gov_r, dims = 2)) .+ vec(sum(d.inv_r, dims = 2)) .+
                 vec(sum(d.invnt_r, dims = 2)) .+ d.exp0
    @test sum(d.co2) ≈ 3.1690355343439055e13
    @test sum(d.ch4) ≈ 2.6772444256250247e11
    @test sum(d.n2o) ≈ 8.520152479021869e9
    @test sum(d.sf6) ≈ 1.0226978203128662e7
    @test sum(d.hfc) ≈ 1.0765968353248279e12
    @test sum(d.pfc) ≈ 5.3159697858318405e10
    @test sum(d.co2_hh) ≈ 4.1768923508457495e12
    hs = vec(sum(d.hhco2, dims = 1))
    @test all(hs .> 0) && all(hs .<= d.co2_hh .* (1 + 1e-9))
    # RegionB's household cell of the EXIOBASE final-demand satellite, combustion row
    @test hs[findfirst(==("RegionB"), d.regions)] ≈ 1.04877784160e11 rtol = 1e-9
    # the fuel rows are goods of their own
    @test all(==(1.0), hh_fuel_share(d))
    @test sum(d.emp0_skill) ≈ 3.430316210089088e6
    @test sum(d.hours0_skill) ≈ 7.624815499519108e6
    @test sum(d.net_os0) ≈ 2.463801118516937e7
    @test d.sav_rate_data_r[findfirst(==("RegionB"), d.regions)] ≈ 0.16929013555044856
    for r in ("RegionB", "RegionA", "RegionC")
        i = findfirst(==(r), d.regions)
        @test isfinite(d.sav_rate_data_r[i]) && isfinite(d.inc_tax_rate_r[i])
    end
    row = findfirst(==("RoW"), d.regions)
    @test isnan(d.sav_rate_data_r[row]) && isnan(d.inc_tax_rate_r[row])
    if hasfixture("tiny")                      # legacy schema: zero-filled satellites
        dt = load_data(datadir("tiny"))
        @test all(iszero, dt.co2) && all(iszero, dt.co2_hh) && all(iszero, dt.hhco2) &&
              all(iszero, dt.net_os0)
        @test all(iszero, dt.ch4) && all(iszero, dt.n2o) && all(iszero, dt.sf6)
        @test all(iszero, dt.hfc) && all(iszero, dt.pfc)
        @test all(iszero, dt.emp0_skill) && all(iszero, dt.hours0_skill)
        @test all(isnan, dt.sav_rate_data_r) && all(isnan, dt.inc_tax_rate_r)
    end
end

@testset "profit-income and savings-source options" begin
    ld(; kw...) = load_data(datadir("example_big"); consumption_prices = :basic, kw...)
    d0 = ld()
    de = ld(profit_income = :residual, savings_source = :inferred)
    @test maximum(abs, d0.pish_r) < 1e-6       # residual profits are rounding noise
    @test de.pish_r == d0.pish_r && de.bhi_r == d0.bhi_r
    @test de.sav_rate_r == d0.sav_rate_r

    dn = ld(profit_income = :net_os)
    for r in ("RegionB", "RegionA", "RegionC")
        i = findfirst(==(r), dn.regions)
        @test 0 < dn.pish_r[i] <= 1
    end
    fr = findfirst(==("RegionB"), dn.regions)
    @test dn.pish_r[fr] ≈ 0.4662115955346163 rtol = 1e-6
    @test all(dn.bhi_r .>= d0.bhi_r)
    @test dn.kd0 == d0.kd0 && dn.savinv0_r == d0.savinv0_r && dn.c0_r == d0.c0_r
    for i in eachindex(dn.regions)
        J = sectors_in(dn, i)
        prof = clamp(sum(dn.net_os0[J]), 0.0, sum(dn.kd0[J]))
        @test dn.pish_r[i] * sum(dn.kd0[J]) ≈ prof
        @test dn.wedge_r[i] ≈ max(dn.bhi_r[i] - (sum(dn.l0[J]) + prof), 0.0) atol = 1e-9
    end
    hasfixture("tiny") && @test_throws Refusal load_data(datadir("tiny"); profit_income = :net_os)

    da = ld(profit_income = :accounts)
    a = da.accounts_r
    pins = Dict("RegionB" => 0.4625682431443094, "RegionA" => 0.5392854573164749, "RegionC" => 0.343406619497602)
    ctax = findfirst(==(:corp_income_tax), ACCOUNT_ITEMS)
    for (r, p) in pins                          # the raw 2022 ratios; scale cancels
        i = findfirst(==(r), da.regions)
        @test da.pish_r[i] ≈ p rtol = 1e-6
        J = sectors_in(da, i)
        @test da.bhi_r[i] - da.wedge_r[i] ≈ sum(da.l0[J]) + p * sum(da.kd0[J])
        # RegionC publishes no corporate D51
        @test all(isfinite, a[i, setdiff(1:length(ACCOUNT_ITEMS), r == "RegionC" ? [ctax] : [])])
    end
    @test isnan(a[findfirst(==("RegionC"), da.regions), ctax])
    row = findfirst(==("RoW"), da.regions)
    @test all(isnan, a[row, :]) && da.pish_r[row] == dn.pish_r[row]
    @test_logs (:warn, r"no usable sector accounts for RoW") match_mode = :any ld(profit_income = :accounts)
    fx = fixture_with("example_big", md -> foreach(k -> delete!(md, "$(k)_RegionA"), ACCOUNT_ITEMS))
    dd = @test_logs (:warn, r"no usable sector accounts for RegionA") match_mode = :any load_data(fx;
        consumption_prices = :basic, profit_income = :accounts)
    ide = findfirst(==("RegionA"), dd.regions)
    @test dd.pish_r[ide] == dn.pish_r[ide]
    big = fixture_with("example_big", md -> md["tot_gross_os_RegionB"] = repr(1.0))
    db = @test_logs (:warn, r"truncated") match_mode = :any load_data(big;
        consumption_prices = :basic, profit_income = :accounts)
    @test db.pish_r[fr] == 1.0
    neg = fixture_with("example_big", md -> md["hh_gross_os_RegionB"] = repr(-1e9))
    dg = @test_logs (:warn, r"truncated") match_mode = :any load_data(neg;
        consumption_prices = :basic, profit_income = :accounts)
    @test dg.pish_r[fr] == 0.0
    bare = fixture_with("example_big", md -> foreach(r -> foreach(k -> delete!(md, "$(k)_$r"),
                                                                ACCOUNT_ITEMS), ("RegionB", "RegionA", "RegionC")))
    @test_throws "sector accounts" load_data(bare; consumption_prices = :basic,
                                             profit_income = :accounts)
    hasfixture("tiny") && @test_throws "net operating surplus" load_data(datadir("tiny"); profit_income = :accounts)
    ihh, idv = (findfirst(==(k), ACCOUNT_ITEMS) for k in (:hh_gross_os, :hh_dist_received))
    dl = ld(profit_income = :accounts_level)
    for r in ("RegionB", "RegionA", "RegionC")                 # the receipts as a level over table capital income
        i = findfirst(==(r), dl.regions)
        kd = sum(dl.kd0[sectors_in(dl, i)])
        @test dl.pish_r[i] ≈ min(a[i, ihh] + a[i, idv], kd) / kd
        @test abs(dl.pish_r[i] - da.pish_r[i]) > 0.01
    end
    @test dl.pish_r[row] == dn.pish_r[row]
    hi = fixture_with("example_big", md -> md["hh_gross_os_RegionB"] = repr(8.3e5))   # with dividends above kd, below tot
    dh = @test_logs (:warn, r"truncated") match_mode = :any load_data(hi;
        consumption_prices = :basic, profit_income = :accounts_level)
    @test dh.pish_r[fr] == 1.0
    @test load_data(hi; consumption_prices = :basic, profit_income = :accounts).pish_r[fr] < 0.99
    dm = ld(profit_income = :accounts_level, accounts_foreign = :net)
    icr = findfirst(==(:corp_dist_received), ACCOUNT_ITEMS)
    fo = min(a[fr, idv], sum(dl.own_flows_r[fr, :]) * a[fr, idv] / (a[fr, idv] + a[fr, icr]))
    @test dm.pish_r[fr] ≈ (a[fr, ihh] + a[fr, idv] - fo) / sum(dl.kd0[sectors_in(dl, fr)])
    # (hh + dv - min(dv, row dv / (dv + cr))) / tot, row the fixture's equity inflow
    net = Dict("RegionB" => 0.4370733889813254, "RegionA" => 0.46796886052185266, "RegionC" => 0.2872431909979069)
    dz = ld(profit_income = :accounts, accounts_foreign = :net)
    for (r, p) in net
        i = findfirst(==(r), dz.regions)
        @test dz.pish_r[i] ≈ p rtol = 1e-6
    end
    @test all(iszero, dz.own_in_r)
    itot = findfirst(==(:tot_gross_os), ACCOUNT_ITEMS)
    @test all(iszero, da.accounts_net_r) && dz.accounts_net_r[row] == 0
    for r in ("RegionB", "RegionA", "RegionC")                 # the netting's record is the share's loss on kd
        i = findfirst(==(r), dz.regions)
        kd = sum(dz.kd0[sectors_in(dz, i)])
        @test dz.accounts_net_r[i] ≈ (da.pish_r[i] - dz.pish_r[i]) * kd
    end
    # truncated, the loss is what survives the cap
    dhn = load_data(hi; consumption_prices = :basic, profit_income = :accounts_level,
                    accounts_foreign = :net)
    kfr = sum(dh.kd0[sectors_in(dh, fr)])
    @test dhn.accounts_net_r[fr] ≈ (dh.pish_r[fr] - dhn.pish_r[fr]) * kfr
    @test retax(dz; ty_factor = 0.5).accounts_net_r == dz.accounts_net_r
    # RegionC's refinery residual is the floor's transfer, which a scaled tax holds
    @test d0.sectors[d0.tax_floor0 .< 0] == ["RegionC:Coke oven and petroleum refinery"] &&
          all(iszero, d0.kd0[d0.tax_floor0 .< 0])
    @test retax(d0; ty_factor = 0.5).kd0 ≈ d0.kd0 .+ 0.5 .* (d0.tax0 .- d0.tax_floor0)
    # a transfer with no observed tax beside it is floored alike under either form
    rs, rh = retax(d0; ty_factor = 0.5, tax_floor = :scaled), retax(d0; ty_factor = 0.5)
    @test all(iszero, rs.kd0[d0.tax_floor0 .< 0])
    @test rs.tax0 == rh.tax0 && rs.tax_floor0 == rh.tax_floor0
    @test_throws r"one in every region" retax(d0; tc_factor = 1.3, tax_floor = :scaled)
    tx = MCSpec(tax = rng -> (ty = 0.5,))
    @test run_montecarlo(d0, ModelOptions(trade = :mrio), dynoff(n_periods = 2), tx, 1).n_ok == 1
    nil = fixture_with("example_big", md -> foreach(k -> startswith(k, "own_flows") &&
                                                   (md[k] = repr(0.0)), collect(keys(md))))
    @test_throws "nets no equity income" load_data(nil; consumption_prices = :basic,
        profit_income = :accounts, accounts_foreign = :net)
    # receipts above every total surplus truncate both shares at one
    top = fixture_with("example_big", md -> foreach(r -> md["hh_gross_os_$r"] = repr(1e12),
                                                    ("RegionB", "RegionA", "RegionC")))
    @test_throws "nets no equity income" load_data(top; consumption_prices = :basic,
        profit_income = :accounts, accounts_foreign = :net)
    nocr = fixture_with("example_big", md -> delete!(md, "corp_dist_received_RegionB"))
    @test_throws "RegionB receives by its corporate receipt, absent from this dataset; set \
        accounts_foreign = :gross" load_data(nocr; consumption_prices = :basic,
        profit_income = :accounts, accounts_foreign = :net)
    @test load_data(nocr; consumption_prices = :basic, profit_income = :accounts).pish_r ==
          da.pish_r
    capd = fixture_with("example_big", md -> md["own_flows_RegionB_RegionA"] = repr(1e9))
    dc = load_data(capd; consumption_prices = :basic, profit_income = :accounts,
                   accounts_foreign = :net)
    @test dc.pish_r[fr] ≈ a[fr, ihh] / a[fr, itot]   # the cap leaves household surplus alone
    @test ld(profit_income = :accounts, scale = 1e3).pish_r ≈ da.pish_r
    @test ld(profit_income = :accounts_level, scale = 1e3).pish_r ≈ dl.pish_r
    @test ld(profit_income = :accounts, accounts_foreign = :net, scale = 1e3).pish_r ≈ dz.pish_r
    norow = fixture_with("example_big", md -> delete!(md, "own_flows_RegionB_RegionA"))
    @test_throws "RegionB receives from every region under portfolio_income = :bilateral, absent \
        from this dataset; set accounts_foreign = :gross" load_data(norow;
        consumption_prices = :basic, profit_income = :accounts, accounts_foreign = :net)
    @test_throws "accounts_foreign" ld(accounts_foreign = :nope)
    @test_throws "accounts_foreign" ld(profit_income = :net_os, accounts_foreign = :net)
    rl = retax(da; ty_factor = 0.5)
    @test rl.wedge_r == da.wedge_r
    rx = retax(da; ty_factor = 0.5, profit = :share)
    @test rx.pish_r ≈ da.pish_r
    for r in ("RegionB", "RegionA", "RegionC")                 # the wedge falls by the share of the added capital income
        i = findfirst(==(r), rx.regions); J = sectors_in(rx, i)
        dtax = 0.5 * sum(da.tax0[J] .- da.tax_floor0[J])
        @test rx.wedge_r[i] ≈ da.wedge_r[i] - da.pish_r[i] * dtax rtol = 1e-9
        @test rx.bhi_r[i] ≈ sum(rx.l0[J]) + rx.pish_r[i] * sum(rx.kd0[J]) + rx.wedge_r[i]
    end
    @test rx.wedge_r[fr] < 0
    @test_throws "unknown profit" retax(da; profit = :nope)
    @test_throws "unknown profit" run_scenarios(da, [MCScenario(name = "x",
        spec = MCSpec(profit = :nope))])

    ds = ld(savings_source = :data)
    om = 1 - C_OTHER_COEF_DEFAULT
    for r in ("RegionB", "RegionA", "RegionC")                 # the observed rate is on gross outlay
        i = findfirst(==(r), ds.regions)
        @test ds.bhi_r[i] * (1 - ds.sav_rate_data_r[i]) ≈
              ds.c0_r[i] + (1 - om) / om * sum(ds.cons0[:, i])
        @test (1 - ds.sav_rate_r[i]) * om * ds.bhi_r[i] ≈ sum(ds.cons0[:, i])
        @test ds.sav_rate_r[i] > ds.sav_rate_data_r[i]
    end
    row = findfirst(==("RoW"), ds.regions)
    @test ds.sav_rate_r[row] == d0.sav_rate_r[row]
    @test_throws Refusal load_data(datadir("example_big");
        savings_source = :data, savings_rate_by_skill = [0.1, 0.2, 0.3])
    @test_throws Refusal load_data(datadir("tiny"); savings_source = :data)
    # the guard reads the resolved source, so :auto is refused with data and not without
    @test_throws Refusal load_data(datadir("example_big");
        savings_source = :auto, savings_rate_by_skill = [0.1, 0.2, 0.3])
    @test load_data(datadir("tiny"); savings_source = :auto,
                    savings_rate_by_skill = [0.1, 0.2, 0.3]).sav_rate_given[1]
    for i in eachindex(ds.regions)     # re-anchored: (1 - s)(1 - nu) bhi = consumption
        @test (1 - ds.sav_rate_r[i]) * (1 - C_OTHER_COEF_DEFAULT) * ds.bhi_r[i] ≈
              sum(ds.cons0[:, i])
    end
    rs = run_dynamics(build(ds, ruleopts(trade = :mrio)), dynoff(n_periods = 4))
    @test all(isapprox.(rs.sectoral.output, 1.0; atol = 1e-6))
    # the skill-weighted rate re-anchors the same identity
    dk = load_data(datadir("example_big"); savings_rate_by_skill = [0.05, 0.1, 0.2])
    for i in eachindex(dk.regions)
        @test (1 - dk.sav_rate_r[i]) * (1 - C_OTHER_COEF_DEFAULT) * dk.bhi_r[i] ≈
              sum(dk.cons0[:, i])
    end
    rk = run_dynamics(build(dk, ruleopts(trade = :mrio)), dynoff(n_periods = 3))
    @test all(isapprox.(rk.sectoral.output, 1.0; atol = 1e-6))

    res = run_dynamics(build(dn, ModelOptions(trade = :mrio)), dynoff(n_periods = 3))
    @test all(isapprox.(res.sectoral.output[res.sectoral.period .== 1], 1.0; atol = 1e-6))
end

@testset "flow cutoff preserves margins and benchmark, or errors" begin
    d0 = load_data(datadir("single"))
    dc = load_data(datadir("single"); flow_cutoff = 1e-3)
    @test isapprox(vec(sum(dc.Z0, dims = 1)), vec(sum(d0.Z0, dims = 1)); rtol = 1e-5)
    @test isapprox(vec(sum(dc.Z0, dims = 2)), vec(sum(d0.Z0, dims = 2)); rtol = 1e-5)
    @test count(!iszero, dc.Z0) < count(!iszero, d0.Z0)
    res = run_dynamics(build(dc, ModelOptions()), dynoff(n_periods = 3))
    @test all(isapprox.(res.agg.gdp, 1.0; atol = 1e-6))    # cut benchmark still replicates
    @test_throws Refusal load_data(datadir("single"); flow_cutoff = 1e-1)
end

@testset "essential inputs on inactive sectors, empty sets and units" begin
    d = load_data(datadir("single"))
    hasfixture("single") && @test count(d.essential) == 2237
    n = length(d.x0)
    A = d.Z0 ./ d.x0'
    # a zero-output sector is excluded, not a NaN that empties the whole set
    A2 = zeros(n + 1, n + 1); A2[1:n, 1:n] = A
    e2 = essential_inputs(A2, vcat(d.x0, 0.0))
    @test e2[1:n, 1:n] == d.essential && !any(e2[n + 1, :]) && !any(e2[:, n + 1])
    A2[n + 1, 1] = 0.1                       # an inactive sector supplying a flow
    @test_throws ErrorException essential_inputs(A2, vcat(d.x0, 0.0))
    @test_throws ErrorException essential_inputs(A, -d.x0)
    @test_throws ErrorException essential_inputs(A, d.x0; coef_threshold = 1.0)   # no cell
    @test_logs (:warn, r"sectors with intermediate inputs have no essential input") match_mode = :any essential_inputs(A, d.x0)
    # the drop is in fixture units; in scaled units 1e6 would lose a sector of this fixture
    ds = load_data(datadir("single"); scale = 1e6)
    @test ds.scale == 1e6
    @test ds.sectors == d.sectors && ds.essential == d.essential
    @test ds.x0 ≈ d.x0 ./ 1e6 && ds.kd0 ≈ d.kd0 ./ 1e6
end

@testset "per-region trade reconciles with the data" begin
    cases = [("tiny2", ModelOptions(public_agents = :regional), :auto)]
    if hasfixture("example_small")
        push!(cases, ("example_small", ModelOptions(trade = :mrio, production = :ces,
            public_agents = :regional, armington = :cell, armington_scope =
            [:intermediate, :consumption, :government, :investment, :inventory]), :auto))
        # the same fixture without the origin nests, to price the attribution fork
        for att in (:origin, :holder)
            push!(cases, ("example_small",
                          ModelOptions(trade = :mrio, public_agents = :regional), att))
        end
    end
    # the only fixture with per-region final-demand import content, attributed without a budget
    hasfixture("prod_tiny_ext") && push!(cases, ("prod_tiny_ext", ModelOptions(), :auto))
    @testset "$name $att" for (name, opts, att) in cases
        d = load_data(datadir(name))
        R, rof = length(d.regions), d.region_of
        pb = public_budgets(d, opts)
        xd, md = zeros(R), zeros(R)
        for i in eachindex(d.sectors), j in eachindex(d.sectors)
            rof[i] == rof[j] && continue
            xd[rof[i]] += d.Z0[i, j]; md[rof[j]] += d.Z0[i, j]
        end
        # regional agents buy positive cells; a national activity buys one netted row instead
        pub = opts.public_agents === :regional
        nb = pub ? nothing : national_budgets(d)
        fd(v) = att === :holder ? v : max(v, 0.0)
        cats = ((d.gov_r, vec(sum(d.gov_r, dims = 2)), true),
                (d.inv_r, vec(sum(d.inv_r, dims = 2)), true),
                (d.invnt_r, vec(sum(d.invnt_r, dims = 2)), pub || nb.n > 0))
        for i in eachindex(d.sectors), r in 1:R
            rof[i] == r && continue
            v = d.cons0[i, r]
            for (m, net, live) in cats
                live && (v += pub ? fd(m[i, r]) : (net[i] > 0 ? m[i, r] : 0.0))
            end
            xd[rof[i]] += v; md[r] += v
        end
        for r in 1:R
            J = sectors_in(d, r)
            xd[r] += sum(d.exp0[J])
            md[r] += sum(d.imp0[J]) + d.m_c0[r] +
                     (pub ? pb.mg[r] + pb.mi[r] + pb.mn[r] :
                      d.m_g0[r] + d.m_i0[r] + (nb.n > 0 ? d.m_n0[r] : 0.0))
        end
        res = run_dynamics(build(d, opts),
                           dynoff(n_periods = 1, destock_attribution = att))
        @test isapprox(res.regional.exports, xd; rtol = 1e-6)
        @test isapprox(res.regional.imports, md; rtol = 1e-6)
    end
end

@testset "a release past the holder's purchases makes the holder the supplier" begin
    # no fixture can carry it: enlarging a release past the holder's purchases needs an offset
    seed(b) = ([b, 0.0], [0.0, b], fill(b, 1, 2))
    xr, mr, buy = seed(4.0)
    _release!(xr, mr, buy, 1, 1, 2, 10.0)
    @test xr ≈ [0.0, 6.0] && mr ≈ [6.0, 0.0]        # region 2 supplies region 1 the excess
    @test all(xr .>= 0) && all(mr .>= 0)
    @test sum(xr) ≈ sum(mr) && buy[1, 2] == 0.0
    xr, mr, buy = seed(12.0)
    _release!(xr, mr, buy, 1, 1, 2, 10.0)
    @test xr ≈ [2.0, 0.0] && mr ≈ [0.0, 2.0]        # pure netting while purchases cover it
    xr, mr, buy = seed(4.0)
    _release!(xr, mr, buy, 1, 1, 2, 3.0)
    _release!(xr, mr, buy, 1, 1, 2, 3.0)            # two categories, one bound
    @test xr ≈ [0.0, 2.0] && mr ≈ [2.0, 0.0]
end

@testset "the budget and destination guards no fixture reaches" begin
    # a savings scale below the destocked share of a gross base funds a negative budget
    @test_throws ErrorException _check_ibud(-1.0, 2, "RegionA", false)
    @test_throws ErrorException _check_ibud(0.0, 2, "RegionA", true)   # the :returns guard
    @test _check_ibud(0.0, 2, "RegionA", false) === nothing            # the keynesian floor
    @test _check_ibud(1.0, 2, "RegionA", true) === nothing
    # a released cell with no positive destination supply cannot be priced under :cet
    d = load_data(datadir("tiny2"))
    rof = d.region_of
    i, r = 0, 0
    for ii in eachindex(d.sectors), rr in eachindex(d.regions)
        if rof[ii] != rr
            i, r = ii, rr
            break
        end
    end
    buys = sum(d.Z0[i, sectors_in(d, r)]) + d.cons0[i, r] + max(d.gov_r[i, r], 0.0) +
           max(d.inv_r[i, r], 0.0) + max(d.invnt_r[i, r], 0.0)
    d.invnt_r[i, r] = -(buys + 1.0)
    @test_throws Refusal dest_split(d)
end

@testset "no dataset releases more of a good than the holder buys of it" begin
    # what keeps the clamp inert, and so what the reported netting rests on, on real data
    for sub in ("", "paper"), f in (isdir(joinpath(ROOT, "data", sub)) ?
                                    readdir(joinpath(ROOT, "data", sub)) : String[])
        endswith(f, ".arrow") || continue
        d = load_data(datadir(joinpath(sub, first(splitext(f)))))
        rof = d.region_of
        for i in eachindex(d.sectors), r in eachindex(d.regions)
            rof[i] == r && continue
            rel = -(min(d.gov_r[i, r], 0.0) + min(d.inv_r[i, r], 0.0) +
                    min(d.invnt_r[i, r], 0.0))
            rel > 0 || continue
            @test rel <= sum(d.Z0[i, sectors_in(d, r)]) + d.cons0[i, r] +
                  max(d.gov_r[i, r], 0.0) + max(d.inv_r[i, r], 0.0) +
                  max(d.invnt_r[i, r], 0.0)
        end
    end
end

if hasfixture("exio3_klems")
    @testset "KLEMS elasticities from calibration data" begin
        dir = datadir("exio3_klems")
        d = load_data(dir)
        ke = klems_elasticities(d, dir)
        @test all(ke.esub_ces .≈ 0.1)
        mm = build(d, ModelOptions(; trade = :mrio, production = :klems, ke...))
        j = findfirst(≈(0.05), ke.sigma_e)
        @test value(mm.m[:SIGMA_E][d.sectors[j]]) ≈ 0.05      # the fuel floor reaches the model
        @test value(mm.m[:ESUB_CES][d.sectors[1]]) ≈ ke.esub_ces[1]
        @test ke.klems_nesting == :nested && ke.klems_materials == :all
        @test all(ke.sigma_l .≈ 3.7) && all(ke.sigma_kl .≈ 0.3)
        @test all(isapprox.(ke.sigma_hm, SIGMA_HM_DEFAULT; atol = 1e-3)) &&
              all(isapprox.(ke.sigma_gen, SIGMA_GEN_DEFAULT; atol = 1e-3))
        @test !haskey(ke, :skill_nesting) && !haskey(ke, :generation_nest)
        b = klems_bands(d, dir)
        @test Set(keys(b)) == Set([:SIGMA_KL, :SIGMA_KLE, :SIGMA_KLEM, :SIGMA_E, :SIGMA_M, :SIGMA_L,
                                   :SIGMA_HM, :SIGMA_GEN, :ESUB_CES])
        @test b[:ESUB_CES][2] == ke.esub_ces && all(b[:ESUB_CES][3] .≈ 0.2)   # the column binds
        @test all(all(lo .<= c .<= hi) for (lo, c, hi) in values(b))
        @test b[:SIGMA_KL][2] == ke.sigma_kl && b[:SIGMA_KLEM][2] == ke.sigma_klem
        ref = [i for (i, s) in enumerate(d.sectors) if endswith(s, "Petroleum Refinery")]
        @test !isempty(ref) && all(ke.sigma_e[ref] .≈ 0.05)      # feedstock users at the floor
        # the labels survive coarsening, so the energy and material nests carry inputs
        @test count(d.emask) == 12 && count(d.mmask) == 9
        @test all(any(d.Z0[d.emask, j] .> 0) for j in eachindex(d.sectors))
        # the fuel account survives the export path on both axes, and only on fuel rows
        @test size(d.qcarb) == (length(d.sectors), length(d.sectors))
        @test all(d.emask[vec(any(d.qcarb .> 0, dims = 2))])
        @test all(!ismissing(MPSGE.elasticity(mm.m[:Y][s], :en)) for s in d.sectors)
        @test all(!ismissing(MPSGE.elasticity(mm.m[:Y][s], :klem)) for s in d.sectors)
        @test any(!ismissing(MPSGE.elasticity(mm.m[:Y][s], :ot)) for s in d.sectors)   # the wide form
        dp = load_data(datadir("example_small"))
        mp = build(dp, ModelOptions(trade = :mrio, production = :klems))
        @test ismissing(MPSGE.elasticity(mp.m[:Y][dp.sectors[1]], :en))   # positional labels
        r = run_dynamics(mm, dynoff(n_periods = 2))
        @test maximum(abs.(r.sectoral.output .- 1)) < 1e-6
        # the nest substitutes: the energy elasticity moves electricity output under a shock
        el = Set(s for s in d.sectors if endswith(s, "Production of electricity"))
        shk = dynoff(n_periods = 3, phil = (s, t) -> (t >= 2 && s in el) ? 0.9 : 1.0)
        e3(res) = res.sectoral[(res.sectoral.period .== 3) .&
                               in.(res.sectoral.sector, Ref(el)), :output]
        lo = e3(run_dynamics(build(d, ModelOptions(trade = :mrio, production = :klems,
                                                    sigma_e = 0.05)), shk))
        hi = e3(run_dynamics(build(d, ModelOptions(trade = :mrio, production = :klems,
                                                    sigma_e = 3.0)), shk))
        @test maximum(abs.(lo .- hi)) > 1e-3
        @test all(ke.sigma_e[i] > 1 for (i, s) in enumerate(d.sectors) if s in el)
        bs = run_montecarlo(d, ModelOptions(; trade = :mrio, production = :klems, ke...), shk,
                            MCSpec(elasticities = elasticity_bands(b)), 2; seed = 1)
        @test bs.n_ok == 2 && any(bs.sectoral[bs.sectoral.period .== 3, :output_std] .> 0)
        kw(; x...) = ModelOptions(; trade = :mrio, production = :klems, merge(ke, values(x))...)
        rf = run_dynamics(build(d, kw(klems_nesting = :flat, klems_materials = :labelled)), shk)
        rn = run_dynamics(build(d, kw(klems_materials = :labelled, sigma_klem = ke.sigma_kle)),
                          shk)
        @test maximum(abs.(rf.sectoral.output .- rn.sectoral.output)) < 1e-6   # equal nests are flat
        ra = run_dynamics(build(d, kw()), shk)
        @test maximum(abs.(ra.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-6
        @test maximum(abs.(ra.sectoral.output .- rf.sectoral.output)) > 1e-4
        rl = run_dynamics(build(d, kw(klems_materials = :labelled)), shk)
        @test maximum(abs.(ra.sectoral.output .- rl.sectoral.output)) > 1e-4   # the bundle binds
        for o in (kw(skills = true), kw(klems_nesting = :flat))
            mo = build(d, o)
            @test maximum(abs.(run_dynamics(mo, dynoff(n_periods = 1)).sectoral.output .- 1)) < 1e-6
            @test any(!ismissing(MPSGE.elasticity(mo.m[:Y][s], :ot)) for s in d.sectors)
            @test all(ismissing(MPSGE.elasticity(mo.m[:Y][s], :hm)) for s in d.sectors)
        end
        mh = build(d, kw(skills = true, skill_nesting = :nested))
        @test maximum(abs.(run_dynamics(mh, dynoff(n_periods = 1)).sectoral.output .- 1)) < 1e-6
        @test all(!ismissing(MPSGE.elasticity(mh.m[:Y][s], :hm))
                  for (j, s) in enumerate(d.sectors) if all(d.l0_skill[j, 2:end] .> 0))
        d2 = load_data(dir; skill_groups = ["low" => ["low"], "high" => ["med", "high"]])
        m2 = build(d2, kw(skills = true, skill_nesting = :nested))   # a one-tier sub-nest
        @test maximum(abs.(run_dynamics(m2, dynoff(n_periods = 1)).sectoral.output .- 1)) < 1e-6
        @test_throws Refusal build(d, ModelOptions(trade = :mrio, skill_nesting = :nested))
        # no generator-technology label survives either fixture, so the nest is pruned
        for (dg, og) in ((dp, ModelOptions(trade = :mrio, production = :klems,
                                           generation_nest = :technology)),
                         (d, kw(generation_nest = :technology)))
            mg = build(dg, og)
            @test maximum(abs.(run_dynamics(mg, dynoff(n_periods = 1)).sectoral.output .- 1)) < 1e-6
            @test all(ismissing(MPSGE.elasticity(mg.m[:Y][s], :gen)) for s in dg.sectors)
        end
        @test_throws Refusal build(d, ModelOptions(trade = :mrio,
                                                          generation_nest = :technology))
        # relabelling the aggregate as one technology gives the nest an input
        relab(s) = replace(s, "Production of electricity" => "Production of electricity by coal")
        gfx = joinpath(mktempdir(), "gen.arrow")
        let tb = Arrow.Table(dir * ".arrow"), df = DataFrame(tb; copycols = true)
            df.sector = relab.(df.sector); rename!(relab, df)
            Arrow.write(gfx, df; metadata = Dict{String,String}(String(k) => String(v)
                                                               for (k, v) in Arrow.getmetadata(tb)))
        end
        dgen = load_data(gfx)
        mt = build(dgen, ModelOptions(trade = :mrio, production = :klems,
                                      generation_nest = :technology))
        @test maximum(abs.(run_dynamics(mt, dynoff(n_periods = 1)).sectoral.output .- 1)) < 1e-6
        @test any(!ismissing(MPSGE.elasticity(mt.m[:Y][s], :gen)) for s in dgen.sectors)
        mc = build(dp, ModelOptions(trade = :mrio, production = :klems, armington = :cell,
                                    klems_nesting = :nested, klems_materials = :all))
        @test maximum(abs.(run_dynamics(mc, dynoff(n_periods = 1)).sectoral.output .- 1)) < 1e-6
        @test all(!ismissing(MPSGE.elasticity(mc.m[:Y][s], :klem)) for s in dp.sectors)
        @test any(!ismissing(MPSGE.elasticity(mc.m[:Y][s], :ot)) for s in dp.sectors)   # the cell path
        @test_throws Refusal build(d, ModelOptions(trade = :mrio, klems_nesting = :nested))
        # the LES table matches the labels too: subsistence shares differ by good
        dl = load_data(dir; les = true)
        sh = dl.gamma0 ./ max.(dl.cons0, eps())
        @test length(unique(round.(sh[dl.cons0 .> 0], digits = 4))) > 1
        dt = load_data(datadir("tiny"))
        @test_throws Refusal klems_elasticities(dt, datadir("tiny"))
        @test_throws Refusal klems_bands(dt, datadir("tiny"))
    end
end

@testset "MacroData positional canary" begin
    @test fieldnames(MacroData) == (:sectors, :regions, :region_of, :Z0, :x0, :l0,
        :l0_skill, :kd0, :tax0, :tax_floor0, :imp0, :ty0, :cons0, :gov_r, :inv_r, :invnt_r, :exp0,
        :ctax0, :m_c0, :m_g0, :m_i0, :m_n0, :tc0, :tg0, :ti0, :c0_r, :theta_r, :bhi_r,
        :wedge_r,
        :pish_r, :sav_rate_r, :sav_rate_given, :nu_r, :savinv0_r, :borrow0_r, :g0, :i0, :n0,
        :govdef0, :xtot,
        :essential, :emask, :mmask, :gamma0, :base_of, :co2, :qcarb, :ch4, :n2o, :sf6,
        :hfc, :pfc, :co2_hh, :hhco2, :cons_fuel_sh, :emp0_skill, :hours0_skill, :net_os0,
        :cfc0,
        :sav_rate_data_r, :inc_tax_rate_r, :pay_tax_rate_r, :ur_rate_r, :ur_rate_rk,
        :ur_floor_k, :own_flows_r, :accounts_r, :sectors_r, :skills, :own_in_r, :benefit_rate_r,
        :inc_tax_take_r,
        :arm_sigma_m, :arm_sigma_m_lo, :arm_sigma_m_hi, :sigma_kle_sector,
        :sigma_klem_sector, :sigma_hm_sector, :own_flows_yield_r, :accounts_net_r,
        :portfolio_income, :income_floor, :scale)
    d = load_data(datadir("example_small"))
    @test all(iszero, d.accounts_net_r) && d.portfolio_income === :bilateral
    @test size(d.hhco2) == size(d.cons0) && any(>(0), d.hhco2) &&
          size(d.cons_fuel_sh) == size(d.cons0) && any(>(0), d.cons_fuel_sh)
    if hasfixture("prod_tiny_ext")
        dx = load_data(datadir("prod_tiny_ext"))
        @test all(iszero, dx.hhco2) && all(iszero, dx.cons_fuel_sh) && all(iszero, dx.qcarb)
    end
    # cross-field identities catch a constructor-site swap the types cannot
    @test d.ty0 ≈ d.tax0 ./ max.(d.x0, 1e-12)
    @test all(<=(0), d.tax_floor0)
    fd = vec(sum(d.cons0 .+ d.gov_r .+ d.inv_r .+ d.invnt_r, dims = 2))
    @test isapprox(vec(sum(d.Z0, dims = 2)) .+ fd .+ d.exp0, d.x0; rtol = 1e-6)
    @test all(isapprox.(vec(sum(d.theta_r, dims = 1)), 1.0; atol = 1e-8))
end

@testset "the paper tables carry a tier floor no higher than the kept regions' rates" begin
    for t in ("paper/exio3_debe_ext", "paper/exio3_dereu_ext")
        hasfixture(t) || continue
        d = load_data(datadir(t))
        @test all(isfinite, d.ur_floor_k) && all(d.ur_floor_k' .<= d.ur_rate_rk[1:2, :])
        # a sector gaining capital from zero takes its region's depreciation share
        da = load_data(datadir(t); factor_split = :accounts)
        for r in 1:2
            J = sectors_in(d, r)
            cs = sum(d.cfc0[J]) / sum(d.kd0[J])
            for j in J[(d.kd0[J] .== 0) .& (da.kd0[J] .> 0)]
                @test isapprox(da.cfc0[j] / da.kd0[j], cs; rtol = 1e-9)
                @test isapprox(da.net_os0[j] + da.cfc0[j], da.kd0[j]; rtol = 1e-9)
            end
        end
    end
end

hasfixture("tiny2") && @testset "the other-outlay coefficient is stored at calibration" begin
    d = load_data(datadir("tiny2"); c_other_coef = [0.2, 0.05])
    @test d.nu_r == [0.2, 0.05]
    for i in eachindex(d.regions)
        @test sum(d.cons0[:, i]) ≈ (1 - d.sav_rate_r[i]) * (1 - d.nu_r[i]) * d.bhi_r[i]
    end
    for nu in (1.0, -0.1)
        @test_throws r"must lie in \[0, 1\)" load_data(datadir("tiny"); c_other_coef = nu)
    end
end

if hasfixture("example_small")
    @testset "national public activities balance" begin
        d = load_data(datadir("example_small"))
        nb = national_budgets(d)
        net = vec(sum(d.invnt_r, dims = 2))
        @test any(net .< 0)                 # the destocked rows that make this bite
        @test nb.n ≈ sum(x for x in net if x > 0) + sum(d.m_n0)   # output == inputs bought
        @test nb.n > d.n0
        @test nb.i ≈ sum(x for x in vec(sum(d.inv_r, dims = 2)) if x > 0) + sum(d.m_i0)
        gnet = vec(sum(d.gov_r, dims = 2))
        @test nb.g ≈ sum(x for x in gnet if x > 0) + sum(d.m_g0)
        @test nb.dg ≈ -sum(x for x in gnet if x < 0; init = 0.0)
        mm = build(d, ModelOptions())
        run_dynamics(mm, dynoff(n_periods = 1))
        M = mm.m
        # Zero profit at benchmark prices holds iff output equals the inputs bought.
        @test value(M[:PNV]) ≈ 1 && value(M[:NVA]) ≈ 1
        @test value(M[:PINV]) ≈ 1 && value(M[:IA]) ≈ 1
        @test value(M[:PG]) ≈ 1 && value(M[:GA]) ≈ 1
        # STOCK sells the destocked rows, so the goods market clears exactly.
        @test all(isapprox.([value(M[:Y][s]) for s in d.sectors], 1; atol = 1e-8))
    end
end

@testset "savings_rate_by_skill takes a per-region matrix" begin
    dd = datadir("example_big")
    v = [0.1, 0.2, 0.3]
    d1 = load_data(dd; savings_rate_by_skill = v)
    R = length(d1.regions)
    d2 = load_data(dd; savings_rate_by_skill = repeat(reshape(v, 1, 3), R, 1))
    @test d1.sav_rate_r ≈ d2.sav_rate_r         # the broadcast matrix is the vector
    @test d1.bhi_r ≈ d2.bhi_r
    m = repeat(reshape(v, 1, 3), R, 1); m[1, :] = [0.4, 0.4, 0.4]
    d3 = load_data(dd; savings_rate_by_skill = m)
    @test !isapprox(d3.sav_rate_r[1], d1.sav_rate_r[1]; rtol = 1e-6)
    @test d3.sav_rate_r[2:end] ≈ d1.sav_rate_r[2:end]
    @test_throws Refusal load_data(dd; savings_rate_by_skill = [0.1, 0.2])
end

@testset "the calibration resolvers take the observed value where it exists" begin
    dp, dt = datadir("example_small"), datadir("tiny")
    # prod_tiny carries net operating surplus, so :auto is :net_os there
    a = load_data(dp; profit_income = :auto, savings_source = :auto)
    n = load_data(dp; profit_income = :net_os)
    r = load_data(dp; profit_income = :residual)
    @test a.pish_r ≈ n.pish_r
    @test all(abs.(r.pish_r) .< 1e-6)          # the residual share is zero by construction
    @test all(a.pish_r .> 0.4)
    # tiny carries none, so :auto falls back and says so
    if hasfixture("tiny")
        @test_logs (:warn, r"profit_income = :auto") match_mode = :any begin
            load_data(dt; profit_income = :auto)
        end
        @test load_data(dt; profit_income = :auto).pish_r ≈ load_data(dt).pish_r
    end
    # the observed savings rate is taken per region, the rest inferred and named
    de = load_data(datadir("example_big"); profit_income = :auto, savings_source = :auto)
    obs = de.sav_rate_data_r
    for (i, x) in enumerate(obs)
        isnan(x) || @test de.bhi_r[i] * (1 - x) ≈ de.c0_r[i] +
              C_OTHER_COEF_DEFAULT / (1 - C_OTHER_COEF_DEFAULT) * sum(de.cons0[:, i])
    end
    @test_throws Refusal load_data(dt; profit_income = :nope)
    @test_throws Refusal load_data(dt; savings_source = :nope)
end

@testset "the consumption tax is per region where the data carries it" begin
    dd = datadir("example_big")
    de = load_data(dd)                                   # :auto resolves to :regional
    du = load_data(dd; consumer_tax = :uniform)
    R = length(de.regions)
    ri(r) = findfirst(==(r), de.regions)
    cb = [sum(du.cons0[:, r]) + du.m_c0[r] for r in 1:R]
    tot = sum(du.ctax0)
    @test all(isapprox.(du.tc0, tot / (sum(cb) + tot)))
    _, sc = read_fixture(dd)
    # the reported take over the reported base, region by region, RoW's on its part
    obs(r) = sc["consumer_taxes_$r"] / sc["consumer_taxes_base_$r"]
    @test all(isapprox(de.tc0[ri(r)], obs(r); rtol = 1e-9) for r in de.regions)
    @test sum(de.ctax0) > tot
    @test all(isapprox.(de.tc0 .* de.c0_r, de.ctax0))     # the CA tax identity per region
    @test sign.(_saving0(de)) == sign.(_saving0(du))
    # a region reporting nothing takes the reporting regions' rate on their reported base
    fw = fixture_with("example_big", md -> (delete!(md, "consumer_taxes_RoW");
        delete!(md, "consumer_taxes_base_RoW");
        md["consumer_taxes_total"] = repr(sum(parse(Float64, md["consumer_taxes_$r"])
                                              for r in ("RegionB", "RegionA", "RegionC")))))
    dw = load_data(fw)
    rep = ("RegionB", "RegionA", "RegionC")
    @test isapprox(dw.tc0[ri("RoW")],
                   sum(sc["consumer_taxes_$r"] for r in rep) /
                   sum(sc["consumer_taxes_base_$r"] for r in rep); rtol = 1e-9)
    @test dw.tc0[ri("RegionB")] ≈ de.tc0[ri("RegionB")]
    # a reported base beyond the recorded column is refused
    fb = fixture_with("example_big", md -> md["consumer_taxes_base_RegionB"] =
        repr(2 * parse(Float64, md["consumer_taxes_base_RegionB"])))
    @test_throws ErrorException load_data(fb)
    @test_throws Refusal load_data(dd; consumer_tax = :nope)
    # a fixture with a total but no per-region take has no regional rate to read
    hasfixture("tiny") && @test_throws Refusal load_data(datadir("tiny"); consumer_tax = :regional)
    dp = load_data(datadir("example_small"))                 # per region there too
    @test !allequal(dp.tc0) && all(isapprox.(dp.tc0 .* dp.c0_r, dp.ctax0))
end

@testset "a household column at purchasers' prices is deflated to basic prices" begin
    dd = datadir("example_big")
    # every cell at its column's rate, the excess on the deficit; :auto is :purchasers here
    dp = load_data(dd; tax_shed = :proportional, shed_excess = :deficit)
    db = load_data(dd; consumption_prices = :basic)
    raw = DataFrame(Arrow.Table(dd * ".arrow"))
    col = [sum(raw[!, "cons_$r"]) for r in dp.regions]
    vat = db.cons0 * dp.tc0                              # each seller's take, over its buyers
    @test dp.cons0 ≈ db.cons0 .* (1 .- dp.tc0)'
    @test dp.x0 ≈ db.x0 .- vat
    exc(d) = max.((db.x0 .- d.x0) .- (db.l0 .+ db.kd0), 0.0)   # the shed beyond factor income
    over = exc(dp) .> 0
    @test dp.sectors[over] == ["$r:Coke oven and petroleum refinery" for r in ("RegionB", "RegionA", "RegionC")]
    # factor income sheds it where it covers it
    @test dp.l0[.!over] .+ dp.kd0[.!over] ≈ db.l0[.!over] .+ db.kd0[.!over] .- vat[.!over]
    # an over seller keeps no factor income, and the excess is the floor's transfer into its tax
    @test all(iszero, dp.l0[over] .+ dp.kd0[over])
    @test dp.tax0[over] ≈ db.tax0[over] .- exc(dp)[over]
    @test dp.tax_floor0[over] ≈ db.tax_floor0[over] .- exc(dp)[over]
    @test_throws r"capital demand negative" retax(dp; ty_factor = 1.1)
    # the excess is a subsidy, so the deficit and saving rise by it
    @test dp.govdef0 ≈ db.govdef0 + sum(exc(dp)) && sum(dp.ctax0) ≈ sum(db.ctax0)
    @test sum(_saving0(dp)) ≈ sum(_saving0(db)) + sum(exc(dp))
    @test all(isapprox.(run_dynamics(build(dp, ModelOptions(trade = :mrio)),
                                     dynoff(n_periods = 2)).sectoral.output, 1.0; atol = 1e-6))
    # by default the excess is re-spread within each buyer's column, off the deficit
    dx = load_data(dd; tax_shed = :proportional)
    @test dx.c0_r ≈ col                                  # the recorded column, grossed once
    @test dx.tc0 ≈ dx.ctax0 ./ col
    ok = (db.l0 .> 0) .& (db.kd0 .> 0)
    # one proportion on both factors, the residual unscaled within the identity's tolerance
    @test all(abs.(dx.kd0[ok] .- dx.l0[ok] ./ db.l0[ok] .* db.kd0[ok]) .<= VA_IDENTITY_TOLERANCE)
    @test maximum(abs, dx.pish_r) < 1e-6                 # the residual is still rounding
    @test all(isapprox.(vec(sum(dx.cons0, dims = 1)),
                        vec(sum(db.cons0, dims = 1)) .* (1 .- dx.tc0)))
    @test sum(db.x0 .- dx.x0) ≈ sum(db.x0 .- dp.x0) && dx.ctax0 == dp.ctax0
    @test maximum(exc(dx)) <= 5e-5                       # largest excess 4.94e-6; bound tenfold
    # a capped seller's capital keeps the fit's residual, 7.01e-7 at most (RegionB); bound tenfold
    @test all(iszero, dx.l0[over]) && all(dx.kd0[over] .<= 7.1e-6)
    # the take moved onto other sellers is the excess, 4.24e-6 apart; bound tenfold
    @test abs(sum(max.(dp.x0 .- dx.x0, 0.0)) - sum(exc(dp))) <= 4.3e-5
    @test all(>=(-VA_IDENTITY_TOLERANCE), dx.tax_floor0)
    om = ModelOptions(trade = :mrio, public_agents = :regional)
    @test dx.govdef0 ≈ db.govdef0 && sum(_saving0(dx)) ≈ sum(_saving0(db))
    @test all(abs.(public_budgets(dx, om).gdef .- public_budgets(db, om).gdef) .<=
              VA_IDENTITY_TOLERANCE * count(over))
    # a floor scaled below one refuses on the prior's transfer and floors the default's rounding
    @test_throws r"capital demand negative" retax(dp; ty_factor = 0.9, tax_floor = :scaled)
    @test_throws r"capital demand negative" run_montecarlo(dp, ModelOptions(trade = :mrio),
        dynoff(n_periods = 2), MCSpec(tax = rng -> (ty = 0.9,), tax_floor = :scaled), 1)
    rx = retax(dx; ty_factor = 0.9, tax_floor = :scaled)
    fl = rx.tax0 .!= dx.tax0 .* 0.9
    @test dx.sectors[fl] == ["RegionC:Coke oven and petroleum refinery"] && all(iszero, rx.kd0[fl])
    @test rx.tax0[fl] ≈ dx.tax0[fl] .* 0.9 .+ (dx.kd0[fl] .+ dx.tax0[fl] .* 0.1)
    @test all(isapprox.(rx.tax_floor0 .- dx.tax_floor0 .* 0.9, rx.tax0 .- dx.tax0 .* 0.9))
    # a capped seller paying a production tax keeps no capital to fund a higher one
    @test_throws r"capital demand negative" retax(dx; ty_factor = 1.1)
    @test_throws r"no seller here" load_data(datadir("example_small"); shed_excess = :deficit)
    @test_throws r"shed_excess = :deficit books the tax a purchasers'-price" load_data(dd;
        consumption_prices = :basic, shed_excess = :deficit)
    @test_throws r"unknown shed_excess" load_data(dd; shed_excess = :nope)
    dt = load_data(datadir("tiny"))                      # undeclared: the prior treatment
    dtb = load_data(datadir("tiny"); consumption_prices = :basic)
    hasfixture("tiny") && @test dt.c0_r == dtb.c0_r && dt.x0 == dtb.x0 && dt.kd0 == dtb.kd0
    @test_throws Refusal load_data(dd; consumption_prices = :nope)
    hasfixture("tiny") && @test_throws Refusal load_data(datadir("tiny"); consumption_prices = :purchasers)
    # capital driven within the tolerance below zero is floored into the tax, beyond it refused
    j, tol = findfirst(>(0), dt.tax0), VA_IDENTITY_TOLERANCE / dt.scale
    dz = _with(dt; kd0 = ifelse.(eachindex(dt.kd0) .== j, 0.0, dt.kd0))
    fz = 1 + tol / 2 / dt.tax0[j]
    rz = retax(dz; ty_factor = fz)
    @test rz.kd0[j] == 0 && rz.tax0[j] ≈ dz.tax0[j] && rz.tax_floor0[j] ≈ -tol / 2
    @test rz.tax0[Not(j)] == dz.tax0[Not(j)] .* fz
    @test_throws r"capital demand negative in 1 sector" retax(dz; ty_factor = 1 + 2tol / dt.tax0[j])
    # the take may split across the final-use columns by the published product-tax shares
    ds = load_data(dd; consumer_tax_split = :final_use, tax_shed = :proportional)
    _, sc = read_fixture(dd)
    lv(k, r) = sc["product_tax_$(k)_$r"]
    fr = findfirst(==("RegionB"), ds.regions)
    tot = lv("hh", "RegionB") + lv("gov", "RegionB") + lv("inv", "RegionB")
    @test ds.tc0[fr] ≈ dx.tc0[fr] * lv("hh", "RegionB") / tot
    gcol = sum(max.(raw[!, "gov_RegionB"], 0.0))
    @test ds.tg0[fr] ≈ dx.ctax0[fr] * lv("gov", "RegionB") / tot / gcol
    @test !haskey(sc, "product_tax_hh_RegionA") && ds.tg0[findfirst(==("RegionA"), ds.regions)] > 0
    # the take, the gross columns, the deficit and the factor income are unchanged by the split
    @test ds.ctax0 ≈ dx.ctax0 && ds.g0 ≈ dx.g0 && ds.i0 ≈ dx.i0
    @test ds.govdef0 ≈ dx.govdef0
    @test ds.c0_r ≈ dx.c0_r
    @test sum(ds.l0 .+ ds.kd0) ≈ sum(dx.l0 .+ dx.kd0) && !isapprox(ds.l0, dx.l0; rtol = 1e-6)
    pbs, pbh = public_budgets(ds, om), public_budgets(dx, om)
    @test pbs.g ≈ pbh.g && pbs.i ≈ pbh.i
    @test all(abs.(pbs.gdef .- pbh.gdef) .<= VA_IDENTITY_TOLERANCE * count(over))
    # each public column keeps its take, re-spread with the household's
    pcol(m) = vec(sum(max.(m, 0.0), dims = 1))
    @test all(isapprox.(pcol(ds.gov_r), pcol(db.gov_r) .* (1 .- ds.tg0)))
    @test all(isapprox.(pcol(ds.inv_r), pcol(db.inv_r) .* (1 .- ds.ti0)))
    @test all(iszero, exc(ds))                           # reading exactly 0, so tenfold is 0
    @test all(isapprox.(run_dynamics(build(ds, om), dynoff(n_periods = 2)).sectoral.output,
                        1.0; atol = 1e-6))
    @test all(isapprox.(run_dynamics(build(ds, ModelOptions(trade = :mrio)),
                                     dynoff(n_periods = 2)).sectoral.output, 1.0; atol = 1e-6))
    @test_throws Refusal load_data(dd; consumer_tax_split = :final_use,
                                          consumption_prices = :basic)
    # recalibrating the take moves the gross public columns with their wedges, in either form
    dr = retax(ds; tc_factor = 1.3)
    nbr = national_budgets(dr)
    @test nbr.g - nbr.dg ≈ dr.g0 && nbr.i - nbr.di ≈ dr.i0 && dr.g0 > ds.g0
    da = retax(ds; tc_factor = 0.97, tc_form = :additive)
    @test da.tg0 ./ ds.tg0 ≈ da.tc0 ./ ds.tc0 && da.ti0 ./ ds.ti0 ≈ da.tc0 ./ ds.tc0
    @test da.g0 < ds.g0 && national_budgets(da).g - national_budgets(da).dg ≈ da.g0
    @test_throws Refusal load_data(dd; consumer_tax_split = :nope)
end

@testset "the consumer tax outside a partial reported base is an option" begin
    dd = datadir("example_big")
    _, sc = read_fixture(dd)
    dm = load_data(dd)                                   # :auto is :members under :regional
    dn = load_data(dd; consumer_tax_unreported = :none)
    @test load_data(dd; consumer_tax_unreported = :members).ctax0 == dm.ctax0
    ri(r) = findfirst(==(r), dm.regions)
    row = ri("RoW")
    @test isapprox(dn.ctax0[row], sc["consumer_taxes_RoW"]; rtol = 1e-12)
    for r in ("RegionB", "RegionA", "RegionC")                          # reported in full, so every value agrees
        @test dn.ctax0[ri(r)] == dm.ctax0[ri(r)] && dn.tc0[ri(r)] == dm.tc0[ri(r)]
    end
    t = dm.tc0[row] / 2
    dt = load_data(dd; consumer_tax_unreported = t)
    unrep = dt.c0_r[row] - sc["consumer_taxes_base_RoW"]
    @test isapprox(dt.ctax0[row], sc["consumer_taxes_RoW"] + t * unrep; rtol = 1e-12)
    @test dn.ctax0[row] < dt.ctax0[row] < dm.ctax0[row]
    # at basic prices the rate is on spending gross of the tax
    db = load_data(dd; consumption_prices = :basic, consumer_tax_unreported = t)
    cb = db.c0_r[row] * (1 - db.tc0[row])
    @test isapprox(db.ctax0[row],
                   sc["consumer_taxes_RoW"] + t * (cb - sc["consumer_taxes_base_RoW"]) / (1 - t);
                   rtol = 1e-12)
    @test all(isapprox.(dt.tc0 .* dt.c0_r, dt.ctax0))
    for d in (dn, dt)
        res = run_dynamics(build(d, ModelOptions(trade = :mrio)), dynoff(n_periods = 2))
        @test maximum(abs.(res.sectoral.output .- 1)) <= 1e-9
    end
    # the uniform rate reads no reported base, so every explicit value is inert there
    for u in (:none, :members, t)
        @test_throws r"drop it" load_data(dd; consumer_tax = :uniform, consumer_tax_unreported = u)
    end
    full = fixture_with("example_big", md -> delete!(md, "consumer_taxes_base_RoW"))
    @test_throws r"reports in full" load_data(full; consumer_tax_unreported = :none)
    @test_throws Refusal load_data(dd; consumer_tax_unreported = 1.0)
    @test_throws Refusal load_data(dd; consumer_tax_unreported = -0.1)
    @test_throws Refusal load_data(dd; consumer_tax_unreported = :nope)
end

@testset "the tax a purchasers'-price column sheds can fall on either factor" begin
    dd = datadir("example_big")
    db = load_data(dd; consumption_prices = :basic)
    dp = load_data(dd; tax_shed = :proportional)
    ds = Dict(m => load_data(dd; tax_shed = m) for m in (:labour, :capital, :accounts))
    @test load_data(dd).l0 == ds[:accounts].l0           # :auto is :accounts where they exist
    vat = db.x0 .- dp.x0
    scl = maximum(db.x0)
    cp = [findfirst(==("$r:Coke oven and petroleum refinery"), dp.sectors) for r in ("RegionB", "RegionA", "RegionC")]
    for d in values(ds)
        @test maximum(abs.((d.l0 .+ d.kd0) .- (dp.l0 .+ dp.kd0))) <= 1e-12 * scl
        @test all(iszero, d.l0[cp]) && d.kd0[cp] == dp.kd0[cp]
        @test isapprox(vec(sum(d.l0_skill, dims = 2)), d.l0; rtol = 1e-12)
        @test d.x0 == dp.x0 && d.ctax0 == dp.ctax0
        res = run_dynamics(build(d, ModelOptions(trade = :mrio)), dynoff(n_periods = 2))
        @test maximum(abs.(res.sectoral.output .- 1)) <= 1e-9
    end
    # a corner leaves the other factor whole wherever its own factor covers the shed
    lab, cap = ds[:labour], ds[:capital]
    ok = vat .<= db.l0
    @test lab.net_os0[ok] == db.net_os0[ok] && lab.cfc0[ok] == db.cfc0[ok]
    @test maximum(abs.(lab.kd0[ok] .- db.kd0[ok])) <= 1e-12 * scl
    spill = .!ok .& (vat .> 0)
    @test all(lab.l0[spill] .<= 1e-12 * scl)
    okk = vat .<= 0.999 .* db.kd0
    @test cap.l0[okk] == db.l0[okk] && cap.l0_skill[okk, :] == db.l0_skill[okk, :]
    # the accounts direct the shed at the factor the table overstates against them
    acc = ds[:accounts]
    ik, il = (findfirst(==(k), ACCOUNT_ITEMS) for k in (:tot_gross_os, :tot_comp))
    gap(d, r) = (J = sectors_in(d, r);
                 abs(sum(d.kd0[J]) - d.accounts_r[r, ik]) + abs(sum(d.l0[J]) - d.accounts_r[r, il]))
    ri(r) = findfirst(==(r), dp.regions)
    for (r, g) in ("RegionB" => 169981.59656839527, "RegionA" => 774101.7126570262,
                   "RegionC" => 92269.9296193436)
        @test isapprox(gap(acc, ri(r)), g; rtol = 1e-6)
        @test gap(acc, ri(r)) < gap(dp, ri(r))
    end
    J = sectors_in(dp, ri("RoW"))                        # no accounts, so proportional
    @test acc.l0[J] == dp.l0[J] && acc.kd0[J] == dp.kd0[J]
    @test_throws Refusal load_data(dd; consumption_prices = :basic, tax_shed = :accounts)
    @test_throws Refusal load_data(dd; consumption_prices = :basic,
                                          tax_shed = :proportional)
    @test_throws Refusal load_data(datadir("example_small"); tax_shed = :accounts)
    @test_throws Refusal load_data(dd; tax_shed = :nope)
end

@testset "the accounts can set each region's split of factor income" begin
    dd = datadir("example_big")
    dt = load_data(dd)
    dx = load_data(dd; factor_split = :table)
    @test all(f -> isequal(getfield(dx, f), getfield(dt, f)), fieldnames(MacroData))
    da = @test_logs (:warn, r"factor_split.*RoW") match_mode = :any load_data(dd;
                                                                         factor_split = :accounts)
    scl = maximum(dt.x0)
    @test maximum(abs.((da.l0 .+ da.kd0) .- (dt.l0 .+ dt.kd0))) <= 1e-12 * scl
    @test all(>=(0), da.kd0) && all(>=(0), da.l0)
    @test isapprox(vec(sum(da.l0_skill, dims = 2)), da.l0; rtol = 1e-12)
    @test da.x0 == dt.x0 && da.tax0 == dt.tax0
    @test isapprox(da.savinv0_r, dt.savinv0_r; rtol = 1e-12)
    pos = dt.kd0 .> 0
    @test isapprox(da.net_os0[pos], dt.net_os0[pos] .* da.kd0[pos] ./ dt.kd0[pos]; rtol = 1e-12)
    @test isapprox(da.cfc0[pos], dt.cfc0[pos] .* da.kd0[pos] ./ dt.kd0[pos]; rtol = 1e-12)
    ik, il = (findfirst(==(k), ACCOUNT_ITEMS) for k in (:tot_gross_os, :tot_comp))
    ri(r) = findfirst(==(r), dt.regions)
    # the satellites keep their share of capital income to the table's own residual
    sat(d, J) = (sum(d.net_os0[J]) + sum(d.cfc0[J])) / sum(d.kd0[J])
    for r in eachindex(dt.regions)
        all(isfinite, dt.accounts_r[r, [ik, il]]) || continue
        J = sectors_in(dt, r)
        @test isapprox(sat(da, J), sat(dt, J); rtol = 1e-6)
    end
    ds = load_data(dd; factor_split = :accounts, scale = 1000.0)
    for f in (:l0, :kd0, :cfc0)
        @test isapprox(getfield(ds, f) .* 1000.0, getfield(da, f); rtol = 1e-11)
    end
    lsh(d, J) = sum(d.l0[J]) / (sum(d.l0[J]) + sum(d.kd0[J]))
    # the table under-records RegionA's labour and over-records RegionB's and RegionC's
    for (r, up) in ("RegionB" => false, "RegionA" => true, "RegionC" => false)
        J = sectors_in(dt, ri(r))
        s = dt.accounts_r[ri(r), il] / (dt.accounts_r[ri(r), il] + dt.accounts_r[ri(r), ik])
        @test isapprox(lsh(da, J), s; rtol = 1e-12)
        @test (lsh(dt, J) < s) == up
        f = up ? :kd0 : :l0
        a, b = getfield(da, f)[J], getfield(dt, f)[J]
        @test all(a .<= b) && isapprox(a, (sum(a) / sum(b)) .* b; rtol = 1e-12)
    end
    J = sectors_in(dt, ri("RoW"))
    @test da.l0[J] == dt.l0[J] && da.kd0[J] == dt.kd0[J] &&
          da.l0_skill[J, :] == dt.l0_skill[J, :] && da.net_os0[J] == dt.net_os0[J]
    res = run_dynamics(build(da, ModelOptions(trade = :mrio)), dynoff(n_periods = 2))
    @test maximum(abs.(res.sectoral.output .- 1)) <= 1e-9
    @test_throws r"unknown factor_split" load_data(dd; factor_split = :nope)
    negc = fixture_with("example_big", md -> md["tot_comp_RegionB"] = repr(-1.0))
    @test_throws r"outside \(0, 1\) in RegionB" load_data(negc; factor_split = :accounts)
    @test_throws r"factor_split = :accounts needs" load_data(datadir("example_small");
                                                              factor_split = :accounts)
end

hasfixture("prod_tiny_ext") && @testset "an outside region is a column of its own, or the take falls on own sellers" begin
    # each kept sector and region of the externalised fixture against its twin carrying the region
    function twin(t, e)
        ix = [findfirst(==(s), t.sectors) for s in e.sectors]
        ri = [findfirst(==(r), t.regions) for r in e.regions]
        for f in (:x0, :l0, :kd0)
            @test isapprox(getfield(e, f), getfield(t, f)[ix]; rtol = 1e-10)
        end
        for f in (:bhi_r, :wedge_r)
            @test isapprox(getfield(e, f), getfield(t, f)[ri]; rtol = 1e-10)
        end
    end
    pairs = Tuple{String,String,Tuple}[("example_small", "prod_tiny_ext", (:respread,))]
    for t in ("paper/exio3_debe", "paper/exio3_dereu")
        hasfixture(t * "_ext") && push!(pairs, (t, t * "_ext", (:respread, :deficit)))
    end
    for (tn, en, sheds) in pairs, s in sheds, ts in (:all, :own)
        twin(load_data(datadir(tn); shed_excess = s, tax_sellers = ts),
             load_data(datadir(en); shed_excess = s, tax_sellers = ts))
    end
    # an old-form fixture carries no outside columns and the kept regions' share of the take
    tb = Arrow.Table(datadir("prod_tiny_ext") * ".arrow")
    md = Dict{String,String}(String(k) => String(v) for (k, v) in Arrow.getmetadata(tb))
    df = DataFrame(tb; copycols = true)
    sc = Dict(k => parse(Float64, v) for (k, v) in md)
    md["consumer_taxes_total"] = repr(sc["consumer_taxes_RegionA"] + sc["consumer_taxes_RegionB"])
    filter!(p -> !endswith(p.first, "_RoW"), md)
    fx = joinpath(mktempdir(), "prod_tiny_old.arrow")
    Arrow.write(fx, select(df, Not(filter(c -> endswith(c, "_RoW"), names(df)))); metadata = md)
    xr = df.exp_RegionA .+ df.exp_RegionB
    @test load_data(fx).exp0 == xr
    @test sum(load_data(datadir("prod_tiny_ext")).exp0) < sum(xr)
    # on its own sellers each region's take leaves its own output, and its imports stay recorded
    dd = datadir("exio3_tiny_ext")
    db = load_data(dd; consumption_prices = :basic)
    dn = load_data(dd; tax_sellers = :own)
    shed = [sum(db.x0[sectors_in(dn, r)] .- dn.x0[sectors_in(dn, r)])
            for r in eachindex(dn.regions)]
    @test isapprox(shed, dn.ctax0; rtol = 1e-9)
    @test dn.m_c0 == db.m_c0 && all(>(0), dn.m_c0)
    @test_throws r"unknown tax_sellers" load_data(dd; tax_sellers = :nope)
    @test_throws r"tax_sellers = :own places" load_data(dd; consumption_prices = :basic,
                                                           tax_sellers = :own)
    # the floor funds the imports too, so a floored region saves their share
    d2 = load_data(datadir("tiny2"))
    a = findfirst(==("RegionA"), d2.regions)
    C, m, nu = sum(d2.cons0[:, a]), d2.m_c0[a], C_OTHER_COEF_DEFAULT
    @test d2.bhi_r[a] ≈ (C + m) / (1 - nu) && d2.sav_rate_r[a] ≈ m / (C + m)
end

hasfixture("tiny2") && @testset "each income floor funds its spending, so a floored region saves the rest" begin
    for (fx, rn) in (("tiny2", "RegionA"),), f in keys(INCOME_FLOOR_SAVING)
        d = load_data(datadir(fx); income_floor = f)
        a = findfirst(==(rn), d.regions)
        C, m, nu = sum(d.cons0[:, a]), d.m_c0[a], d.nu_r[a]
        other = C - sum(d.cons0[sectors_in(d, a), a]) + m   # every import
        ctax = d.c0_r[a] - C - m
        sav = d.bhi_r[a] - d.c0_r[a] - nu / (1 - nu) * (C + m)
        want = (basic = -ctax, own = -ctax - other, system = -ctax - m, gross = 0.0)[f]
        @test d.wedge_r[a] > 0 && isapprox(sav, want; atol = 1e-9 * d.bhi_r[a])
        @test C ≈ (1 - d.sav_rate_r[a]) * (1 - nu) * d.bhi_r[a]
        @test (d.sav_rate_r[a] < 0) == (f === :own) && rule_floor(d, a) ≈ d.bhi_r[a]
    end
    rn = run_dynamics(build(load_data(datadir("tiny2"); income_floor = :own), ruleopts()),
                      dynoff(n_periods = 2))
    @test all(isapprox.(rn.sectoral.output, 1.0; atol = 1e-6))
end

@testset "each income floor funds its spending on the shipped fixture" begin
    for (fx, rn) in (("example_big", "RoW"),), f in keys(INCOME_FLOOR_SAVING)
        d = load_data(datadir(fx); income_floor = f)
        a = findfirst(==(rn), d.regions)
        C, m, nu = sum(d.cons0[:, a]), d.m_c0[a], d.nu_r[a]
        other = C - sum(d.cons0[sectors_in(d, a), a]) + m   # every import
        ctax = d.c0_r[a] - C - m
        sav = d.bhi_r[a] - d.c0_r[a] - nu / (1 - nu) * (C + m)
        want = (basic = -ctax, own = -ctax - other, system = -ctax - m, gross = 0.0)[f]
        @test d.wedge_r[a] > 0 && isapprox(sav, want; atol = 1e-9 * d.bhi_r[a])
        @test C ≈ (1 - d.sav_rate_r[a]) * (1 - nu) * d.bhi_r[a]
        @test (d.sav_rate_r[a] < 0) == (f === :own) && rule_floor(d, a) ≈ d.bhi_r[a]
    end
    @test_throws r"income_floor = :own leaves" load_data(datadir("example_small"); income_floor = :own)
    @test_throws r"unknown income_floor" load_data(datadir("example_small"); income_floor = :nope)
end

@testset "the savings pool is income less gross spending" begin
    de = load_data(datadir("example_big"); savings_source = :data)
    r1 = run_dynamics(build(de, ruleopts(trade = :mrio)), dynoff(n_periods = 1)).regional
    for r in ("RegionB", "RegionA", "RegionC")                          # the observed rate times income
        i = findfirst(==(r), de.regions)
        @test r1.savings[i] + de.wedge_r[i] ≈ de.sav_rate_data_r[i] * de.bhi_r[i] rtol = 1e-6
    end
    dt = load_data(datadir("tiny"))                      # the inferred anchor, gross outlay
    nu = C_OTHER_COEF_DEFAULT
    rt = run_dynamics(build(dt, ruleopts()), dynoff(n_periods = 1)).regional
    @test rt.savings[1] + dt.wedge_r[1] ≈
          dt.bhi_r[1] - dt.c0_r[1] - nu / (1 - nu) * (sum(dt.cons0[:, 1]) + dt.m_c0[1]) rtol = 1e-6
    @test rt.savings[1] + dt.wedge_r[1] < 0             # tiny's rule income cannot fund it
    dg = load_data(datadir("tiny"); income_floor = :gross)
    rg = run_dynamics(build(dg, ruleopts()), dynoff(n_periods = 1)).regional
    @test abs(rg.savings[1] + dg.wedge_r[1]) <= 1e-6 * dg.bhi_r[1]
    @test_throws r"income_floor = :gross" build(dg, ModelOptions(household = :propensity))
    flsav(x) = x.bhi_r[1] - x.c0_r[1] - nu / (1 - nu) * (sum(x.cons0[:, 1]) + x.m_c0[1])
    @test abs(flsav(retax(dg; tc_factor = 1.3))) <= 1e-9 * dg.bhi_r[1]
    @test retax(dt; tc_factor = 1.3).bhi_r == dt.bhi_r
    dc = load_data(datadir("example_big"); profit_income = :accounts, income_floor = :gross)
    ch = findfirst(==("RegionC"), dc.regions)
    rc = retax(dc; ty_factor = 0.9, profit = :share)
    @test rc.bhi_r[ch] == dc.bhi_r[ch] && rc.wedge_r[ch] < 0
    @test_logs (:warn, r"no positive benchmark saving") match_mode = :any run_dynamics(
        build(dt, ruleopts()), dynoff(n_periods = 1, investment_closure = :keynesian))
end

@testset "a national pool sums its positive members, or every region" begin
    d = load_data(datadir("example_small"))
    mm = build(d, ruleopts(trade = :mrio, public_agents = :regional))
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3,
        investment_closure = :keynesian, investment_adj_speed = 0.5,
        epsilon = (r, t) -> (r == "RegionB" && t >= 2) ? 0.05 : 0.0; kw...)))
    ip, ifix = go().agg.investment, go(investment_closure = :fixed).agg.investment
    @test abs(ip[3] - ifix[3]) > 1e-6                   # RegionB is a live member
    @test go(pool_members = :all).agg.investment ≈ ifix # the summed pool is dead
    @test_throws Refusal go(pool_members = :nope)
end

@testset "the ownership matrix can be read from bilateral equity income" begin
    d0 = load_data(datadir("example_big"))
    R = length(d0.regions)
    ri(name) = findfirst(==(name), d0.regions)
    kd = [sum(d0.kd0[sectors_in(d0, x)]) for x in 1:R]
    # receiver first; the RoW column pays out a tenth of the others' shares
    s(r, x) = 0.01 * ((r + 2x) % 5 + 1) * (d0.regions[x] == "RoW" ? 0.1 : 1.0)
    inject!(md) = for r in 1:R, x in 1:R
        r == x || (md["own_flows_$(d0.regions[r])_$(d0.regions[x])"] = repr(s(r, x) * kd[x]))
    end
    fx = fixture_with("example_big", inject!)
    d = load_data(fx)
    data = ModelOptions(capital_ownership = :data)
    W = ownership_matrix(d, data)
    @test all(W[r, x] ≈ (r == x ? 1 - sum(s(q, x) for q in 1:R if q != x) : s(r, x))
              for r in 1:R, x in 1:R)
    # the ratio is scale-free, both sides being rescaled at load
    @test ownership_matrix(load_data(fx; scale = 1e3), data) ≈ W
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               capital_ownership = :data))
    res = run_dynamics(mm, dynoff(n_periods = 1, report_detail = :extended))
    @test maximum(abs.(res.sectoral.output .- 1)) < 1e-8
    # national income adds what the region receives less what it pays, off the raw flows
    flows = [r == x ? 0.0 : s(r, x) * kd[x] for r in 1:R, x in 1:R]
    @test isapprox(res.regional.gni .- res.regional.gdp,
                   vec(sum(flows, dims = 2)) .- vec(sum(flows, dims = 1)); rtol = 1e-8)
    gone = fixture_with("example_big", md -> (inject!(md); delete!(md, "own_flows_RegionB_RegionA")))
    @test_throws r"RegionB from RegionA carries none" ownership_matrix(load_data(gone), data)
    big = fixture_with("example_big", md -> (inject!(md);
        md["own_flows_RegionB_RegionA"] = repr(1.2 * kd[ri("RegionA")])))
    @test_throws r"paid out by RegionA" ownership_matrix(load_data(big), data)
    neg = fixture_with("example_big", md -> (inject!(md); md["own_flows_RegionB_RegionA"] = repr(-1.0)))
    @test_throws r"RegionB from RegionA is negative" ownership_matrix(load_data(neg), data)
    self = fixture_with("example_big", md -> (inject!(md); md["own_flows_RegionB_RegionB"] = repr(1.0)))
    @test_throws r"from itself" load_data(self)
    @test_throws r"has none" ownership_matrix(_with(d; kd0 = zeros(length(d.kd0))), data)
    # the shipped fixture carries the flows; RegionC pays out over half through resident holding companies
    Wd = ownership_matrix(d0, data)
    @test all(0 < Wd[r, r] < 1 for r in 1:R)
    @test all(Wd[ri(r), ri(r)] > 0.5 for r in ("RegionB", "RegionA")) && Wd[ri("RoW"), ri("RoW")] > 0.9
end

@testset "portfolio income reads the bilateral or the yield-imputed flows" begin
    dd = datadir("example_big")
    d = load_data(dd)
    _, sc = read_fixture(dd)
    R = length(d.regions)
    kd = [sum(d.kd0[sectors_in(d, x)]; init = 0.0) for x in 1:R]
    off = [(r, x) for r in 1:R, x in 1:R if r != x]
    key(v, r, x) = "own_flows_$(v)$(d.regions[r])_$(d.regions[x])"
    Wy = ownership_matrix(d, ModelOptions(capital_ownership = :data, portfolio_income = :yield))
    Wb = ownership_matrix(d, ModelOptions(capital_ownership = :data,
                                          portfolio_income = :bilateral))
    @test all(Wy[r, x] == sc[key("yield_", r, x)] / kd[x] for (r, x) in off)
    @test all(Wb[r, x] == sc[key("", r, x)] / kd[x] for (r, x) in off)
    @test Wb != Wy
    @test ownership_matrix(d, ModelOptions(capital_ownership = :data)) == Wb
    # the receipts per holder agree, so the accounts' foreign inflow is the same under either
    for r in ("RegionB", "RegionA", "RegionC")
        i = findfirst(==(r), d.regions)
        @test isapprox(sum(d.own_flows_r[i, :]), sum(d.own_flows_yield_r[i, :]); rtol = 1e-9)
    end
    for p in (:yield, :bilateral)
        o = ModelOptions(trade = :mrio, public_agents = :regional, capital_ownership = :data,
                         portfolio_income = p)
        res = run_dynamics(build(d, o), dynoff(n_periods = 2))
        @test maximum(abs.(res.sectoral.output .- 1)) <= 1e-9
    end
    @test_throws r"portfolio_income" build(d, ModelOptions(portfolio_income = :yield))
    @test_throws Refusal ownership_matrix(d, ModelOptions(capital_ownership = :data,
                                                                 portfolio_income = :nope))
    ln(; kw...) = load_data(dd; profit_income = :accounts, accounts_foreign = :net, kw...)
    dn, dy = ln(), ln(portfolio_income = :yield)
    @test dn.portfolio_income === :bilateral && dy.portfolio_income === :yield
    @test dy.accounts_net_r ≈ dn.accounts_net_r rtol = 1e-9
    oy = ModelOptions(capital_ownership = :data, portfolio_income = :yield)
    @test ownership_matrix(dy, oy) == Wy
    @test_throws "set portfolio_income = :bilateral, or load the data with" ownership_matrix(dn,
                                                                                           oy)
    @test_throws "set portfolio_income = :yield, or load the data with" ownership_matrix(dy,
        ModelOptions(capital_ownership = :data))
    @test ownership_matrix(dy, ModelOptions()) == Matrix{Float64}(I, R, R)
    # with every netted region carved, the corporate refusal comes first
    oyc = ModelOptions(capital_ownership = :data, corporate_account = :accounts)
    @test_throws "every region it netted" ownership_matrix(dy, oyc)
    chz = fixture_with("example_big", md -> md["corp_gross_os_RegionC"] = repr(1e9))
    @test_throws r":yield, or load the data with portfolio_income = :bilateral$" ownership_matrix(
        load_data(chz; profit_income = :accounts, accounts_foreign = :net,
                  portfolio_income = :yield), oyc)
    nyf = fixture_with("example_big", md -> delete!(md, "own_flows_yield_RegionB_RegionA"))
    @test_throws "under portfolio_income = :yield, absent from this dataset; set \
        portfolio_income = :bilateral" load_data(nyf; profit_income = :accounts,
        accounts_foreign = :net, portfolio_income = :yield)
    # one form's flow perturbed moves only the load that reads that form
    k = "own_flows_yield_RegionB_RegionA"
    mg = fixture_with("example_big", md -> md[k] = repr(2 * parse(Float64, md[k])))
    dm = load_data(mg; profit_income = :accounts, accounts_foreign = :net,
                   portfolio_income = :yield)
    fr = findfirst(==("RegionB"), dm.regions)
    dv, cr = (dm.accounts_r[fr, findfirst(==(x), ACCOUNT_ITEMS)]
              for x in (:hh_dist_received, :corp_dist_received))
    tfr = dm.accounts_r[fr, findfirst(==(:tot_gross_os), ACCOUNT_ITEMS)]
    @test dm.accounts_net_r[fr] ≈
          min(dv, sum(dm.own_flows_yield_r[fr, :]) * dv / (dv + cr)) / tfr * kd[fr]
    @test dm.accounts_net_r[fr] != dy.accounts_net_r[fr]
    @test load_data(mg; profit_income = :accounts,
                    accounts_foreign = :net).accounts_net_r == dn.accounts_net_r
    @test_throws "nets none" load_data(dd; portfolio_income = :yield)
    @test_throws "drop it or set accounts_foreign = :net" load_data(dd;
                                                                 portfolio_income = :bilateral)
    @test_throws "unknown portfolio_income" ln(portfolio_income = :nope)
end

@testset "the corporate account splits capital income from the accounts" begin
    d = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts)
    R = length(d.regions); ri(n) = findfirst(==(n), d.regions)
    oc = ModelOptions(corporate_account = :accounts)
    cr = @test_logs (:warn, r"no corporate surplus for RoW") (:warn, r"corporate item is missing for RegionC") match_mode = :any corporate_rates(d, oc)
    kap = Dict("RegionB" => 0.4880886194820622, "RegionA" => 0.6305911133495987, "RegionC" => 0.6806496034949427)
    sct = Dict("RegionB" => 0.6947966265701584, "RegionA" => 0.5234810498167115, "RegionC" => 0.5231271539996373)
    tct = Dict("RegionB" => 0.1950526337158028, "RegionA" => 0.1269586558429300, "RegionC" => 0.0)
    psi = Dict("RegionB" => 0.44615245730365405, "RegionA" => 0.517904775609788, "RegionC" => 0.5665226269053611)
    for r in keys(kap)
        i = ri(r)
        @test cr.kappa[i] ≈ kap[r] rtol = 1e-12
        @test cr.sc[i] ≈ sct[r] rtol = 1e-12
        @test cr.tc[i] ≈ tct[r] rtol = 1e-12
        @test cr.pay[i] ≈ 1 - tct[r] - sct[r]
    end
    @test cr.kappa[ri("RoW")] == 0 && corporate_rates(d, ModelOptions()).kappa == zeros(R)
    ps = corporate_share(d, oc, cr)
    for r in keys(psi); @test ps[ri(r)] ≈ psi[r] rtol = 1e-12; end
    @test ps[ri("RoW")] == d.pish_r[ri("RoW")]
    _, sc = read_fixture(datadir("example_big"))
    g(k, r) = get(sc, "$(k)_$r", 0.0)
    on = ModelOptions(corporate_account = :accounts, corporate_distribution = :net)
    cn = corporate_rates(d, on)
    for r in ("RegionA", "RegionB", "RegionC")
        i = ri(r); gos = g("corp_gross_os", r)
        @test cn.pay[i] ≈ (g("corp_dist_paid", r) - g("corp_dist_received", r)) / gos
        @test cn.sc[i] ≈ 1 - cn.tc[i] - cn.pay[i] && cn.sc[i] > cr.sc[i]
    end
    ol = ModelOptions(corporate_account = :accounts_level)
    cl = corporate_rates(d, ol)
    for r in ("RegionA", "RegionB")                       # the level base reproduces the published flows
        i = ri(r); kd = sum(d.kd0[sectors_in(d, i)])
        @test cl.kappa[i] * cl.tc[i] * kd ≈ g("corp_income_tax", r)
        @test cl.kappa[i] * cl.sc[i] * kd ≈ g("corp_gross_saving", r)
    end
    conduit = fixture_with("example_big", md -> md["corp_dist_received_RegionB"] = repr(1e9))
    dcd = load_data(conduit; consumption_prices = :basic, profit_income = :accounts)
    cc = @test_logs (:warn, r"margins leave the surplus") match_mode = :any corporate_rates(dcd, on)
    @test cc.pay[ri("RegionB")] == 0 && cc.sc[ri("RegionB")] ≈ 1 - cc.tc[ri("RegionB")]
    f = corporate_flows(d, oc)
    kd(r) = sum(d.kd0[sectors_in(d, ri(r))])
    for r in keys(kap)
        @test f.tax_src[ri(r)] ≈ kap[r] * tct[r] * kd(r) rtol = 1e-12
        @test f.saving[ri(r)] ≈ kap[r] * sct[r] * kd(r) rtol = 1e-12
    end
    @test f.tax_src[ri("RegionC")] == 0 && f.saving[ri("RoW")] == 0
    Id = Matrix{Float64}(I, R, R)
    for anchor in (:recalibrate, :wedge)
        dc = _carve_corporate(d, Id, oc, cr, f, anchor)
        for r in keys(psi)
            i = ri(r); bp = sum(dc.l0[sectors_in(dc, i)]) + psi[r] * kd(r)
            cons = sum(d.cons0[:, i]); nu_i = 1 - cons / ((1 - d.sav_rate_r[i]) * d.bhi_r[i])
            @test dc.pish_r[i] ≈ psi[r] rtol = 1e-12
            @test dc.bhi_r[i] - dc.wedge_r[i] ≈ bp
            anchor == :recalibrate && @test dc.bhi_r[i] ≈ max(bp, cons / (1 - nu_i))
            @test (1 - dc.sav_rate_r[i]) * dc.bhi_r[i] ≈ (1 - d.sav_rate_r[i]) * d.bhi_r[i]
        end
        anchor == :wedge && @test dc.bhi_r == d.bhi_r
        @test _saving0(dc) ≈ _saving0(d) .- f.tax
        @test dc.govdef0 ≈ d.govdef0 - sum(f.tax_src)
        for fld in (:Z0, :x0, :l0, :kd0, :tax0, :cons0, :gov_r, :inv_r, :invnt_r, :exp0,
                    :ctax0, :tc0, :c0_r, :theta_r)
            @test getfield(dc, fld) == getfield(d, fld)
        end
    end
    @test _carve_corporate(d, Id, ModelOptions(), corporate_rates(d, ModelOptions()),
                           corporate_flows(d, ModelOptions()), :wedge) === d
    W = copy(Id); W[ri("RegionB"), ri("RegionA")] = 0.2; W[ri("RegionA"), ri("RegionA")] = 0.8
    ow = ModelOptions(corporate_account = :accounts, capital_ownership = W)
    dw = _carve_corporate(_carve_ownership(d, W, :recalibrate), W, ow, cr, corporate_flows(d, ow),
                          :recalibrate)
    i = ri("RegionB")
    @test dw.bhi_r[i] - dw.wedge_r[i] ≈ sum(d.l0[sectors_in(d, i)]) + psi["RegionB"] * kd("RegionB") + 0.2 * psi["RegionA"] * kd("RegionA")
    @test _saving0(dw) ≈ _saving0(_carve_ownership(d, W, :recalibrate)) .- corporate_flows(d, ow).tax
    orr = ModelOptions(corporate_account = :accounts, capital_ownership = W, corporate_tax_basis = :residence)
    fr_ = corporate_flows(d, orr)
    @test fr_.tax[i] ≈ tct["RegionB"] * (kap["RegionB"] * kd("RegionB") + 0.2 * kap["RegionA"] * kd("RegionA"))
    dr = _carve_corporate(d, W, orr, corporate_rates(d, orr), fr_, :wedge)
    @test dr.bhi_r[i] - dr.wedge_r[i] ≈ sum(d.l0[sectors_in(d, i)]) + (psi["RegionB"] + kap["RegionB"] * tct["RegionB"]) * kd("RegionB") +
          0.2 * (psi["RegionA"] + kap["RegionA"] * tct["RegionA"]) * kd("RegionA") - fr_.tax[i]
    bare = fixture_with("example_big", md -> foreach(r -> foreach(k -> delete!(md, "$(k)_$r"),
                                                                ACCOUNT_ITEMS), ("RegionB", "RegionA", "RegionC")))
    big = fixture_with("example_big", md -> md["corp_gross_os_RegionC"] = repr(1e9))
    co = @test_logs (:warn, r"surplus exceeds the base for RegionC") match_mode = :any corporate_rates(
        load_data(big; consumption_prices = :basic, profit_income = :accounts), ol)
    @test co.kappa[ri("RegionC")] == 0
    dn = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts,
                   accounts_foreign = :net)
    @test Set(findall(>(0), dn.accounts_net_r)) == Set(ri.(("RegionB", "RegionA", "RegionC")))
    fn = corporate_flows(dn, oc)
    @test_throws "every region it netted" _carve_corporate(dn, Id, oc, cr, fn, :recalibrate)
    @test_throws "every region it netted" build(dn, oc)
    @test_throws "every region it netted" _carve_corporate(dn, W, ow, cr,
                                                          corporate_flows(dn, ow), :wedge)
    dns = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts,
                    accounts_foreign = :net, savings_source = :data)
    @test_throws "every region it netted" _carve_corporate(dns, Id, oc, cr,
                                                          corporate_flows(dns, oc), :wedge)
    dnw = _carve_corporate(dn, Id, oc, cr, fn, :wedge)
    dgw = _carve_corporate(d, Id, oc, cr, f, :wedge)
    for r in ("RegionB", "RegionA", "RegionC")                 # the held incomes differ by what tops the floor
        i = ri(r); p = dn.bhi_r[i] - dn.wedge_r[i]; fl = rule_floor(dn, i)
        @test dnw.bhi_r[i] == dn.bhi_r[i] && dnw.pish_r[i] == dgw.pish_r[i]
        @test isapprox(dgw.bhi_r[i] - dnw.bhi_r[i],
                       max(p + dn.accounts_net_r[i], fl) - max(p, fl); atol = 1e-9 * dn.bhi_r[i])
    end
    outn = fixture_with("example_big", md -> foreach(k -> startswith(k, "own_flows") &&
        (md[k] = repr(k == "own_flows_RegionB_RegionA" ? -1e3 : 0.0)), collect(keys(md))))
    dng = load_data(outn; consumption_prices = :basic, profit_income = :accounts,
                    accounts_foreign = :net)
    @test findall(!iszero, dng.accounts_net_r) == [ri("RegionB")] && dng.accounts_net_r[ri("RegionB")] < 0
    @test dng.accounts_net_r[ri("RegionB")] ≈ (d.pish_r[ri("RegionB")] - dng.pish_r[ri("RegionB")]) * kd("RegionB")
    @test_throws "every region it netted" _carve_corporate(dng, Id, oc, cr,
                                                          corporate_flows(dng, oc), :recalibrate)
    dbn = load_data(big; consumption_prices = :basic, profit_income = :accounts,
                    accounts_foreign = :net)
    cb = corporate_rates(dbn, oc)
    dbc = _carve_corporate(dbn, Id, oc, cb, corporate_flows(dbn, oc), :recalibrate)
    @test cb.kappa[ri("RegionC")] == 0 && dbc.pish_r[ri("RegionC")] == dbn.pish_r[ri("RegionC")]
    @test_throws "sector accounts" corporate_rates(load_data(bare; consumption_prices = :basic), oc)
    @test_throws Refusal corporate_rates(d, ModelOptions(corporate_account = :nope))
    @test_throws Refusal corporate_rates(d, ModelOptions(corporate_account = :accounts,
                                                                corporate_distribution = :received))
end
