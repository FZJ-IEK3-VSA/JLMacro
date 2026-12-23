@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "calibration identity ($name)" for name in ("example_small", "example_big")
    d = load_data(datadir(name))
    @test d.x0 ≈ vec(sum(d.Z0, dims = 2)) .+ vec(sum(d.cons0, dims = 2)) .+
                 vec(sum(d.gov_r, dims = 2)) .+ vec(sum(d.inv_r, dims = 2)) .+
                 vec(sum(d.invnt_r, dims = 2)) .+ d.exp0
    @test all(d.kd0 .>= 0)
    @test length(d.regions) >= 1
end

@testset "the example datasets' load notices" begin
    notices(f) = [string(l.message) for l in first(Test.collect_test_logs(f;
                                                       min_level = Test.Logging.Warn))]
    refinery = join(("$r:Coke oven and petroleum refinery"
                     for r in ("RegionB", "RegionA", "RegionC")), ", ")
    @test notices(() -> load_data(datadir("example_small"))) == [
        "fuel carbon exceeds measured CO2 in 5 sectors, rescaled; the worst are RegionA:g1, \
            RegionB:g5, RegionA:g2",
        "the consumer-tax take of RoW is scaled up from a partial base by 6.37",
        "production income is below the consumption floor in RegionA, RoW, so it dissaves its \
            consumption tax there",
        "2 of 18 sectors with intermediate inputs have no essential input, 1.7 per cent of \
            gross output"]
    big = ["fuel carbon exceeds measured CO2 in 8 sectors, rescaled; the worst are RegionA:Coal \
               and crude oil, RegionA:Natural gas, RegionA:g1",
           "the consumer-tax take of RoW is scaled up from a partial base by 6.65"]
    floor = "production income is below the consumption floor in RegionA, RoW, so it dissaves \
        its consumption tax there"
    @test notices(() -> load_data(datadir("example_big"))) == [big;
        "the consumption tax on household sales exceeds factor income in 3 sector(s) at the \
            column rates, e.g. $refinery; it is re-spread within each buyer's column, and the \
            sellers it caps keep no factor income";
        floor; "3 of 36 sectors with intermediate inputs have no essential input, 2.1 per cent \
            of gross output"]
    @test notices(() -> load_data(datadir("example_big"); consumption_prices = :basic)) == [big;
        floor; "3 of 36 sectors with intermediate inputs have no essential input, 2.2 per cent \
            of gross output"]
    @test notices(() -> load_data(datadir("small_one_region"))) == [
        "consumer_tax = :auto: no per-region consumer taxes in this dataset; using the uniform \
            world rate",
        "consumption_prices = :auto: this dataset does not declare its household column at \
            purchasers' prices; taking it at basic prices",
        "production income is below the consumption floor in RegionA, so it dissaves its \
            consumption tax there",
        "2 of 6 sectors with intermediate inputs have no essential input, 59.7 per cent of \
            gross output"]
end

@testset "example_big satellite accounts round-trip" begin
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
    # no satellite columns: zero-filled
    dt = load_data(datadir("small_one_region"))
    @test all(iszero, dt.co2) && all(iszero, dt.co2_hh) && all(iszero, dt.hhco2) &&
          all(iszero, dt.net_os0)
    @test all(iszero, dt.ch4) && all(iszero, dt.n2o) && all(iszero, dt.sf6)
    @test all(iszero, dt.hfc) && all(iszero, dt.pfc)
    @test all(iszero, dt.emp0_skill) && all(iszero, dt.hours0_skill)
    @test all(isnan, dt.sav_rate_data_r) && all(isnan, dt.inc_tax_rate_r)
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
    @test_throws Refusal load_data(datadir("small_one_region"); profit_income = :net_os)

    da = ld(profit_income = :accounts)
    a = da.accounts_r
    pins = Dict("RegionB" => 0.4625682431443094, "RegionA" => 0.5392854573164749,
                "RegionC" => 0.343406619497602)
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
    test_warns(() -> ld(profit_income = :accounts),
               r"^profit_income = :accounts: no usable sector accounts for RoW;";
               allow = LOAD_NOTES)
    fx = fixture_with("example_big", md -> foreach(k -> delete!(md, "$(k)_RegionA"), ACCOUNT_ITEMS))
    dd = test_warns(() -> load_data(fx; consumption_prices = :basic, profit_income = :accounts),
                    r"^profit_income = :accounts: no usable sector accounts for RegionA;";
                    allow = ACCOUNT_NOTES)
    ide = findfirst(==("RegionA"), dd.regions)
    @test dd.pish_r[ide] == dn.pish_r[ide]
    big = fixture_with("example_big", md -> md["tot_gross_os_RegionB"] = repr(1.0))
    db = test_warns(() -> load_data(big; consumption_prices = :basic, profit_income = :accounts),
        r"^the corporate and household gross operating surplus of RegionB exceed the total$",
        r"^profit_income = :accounts: the accounts term of RegionB is [^,]+, truncated$";
        allow = ACCOUNT_NOTES)
    @test db.pish_r[fr] == 1.0
    neg = fixture_with("example_big", md -> md["hh_gross_os_RegionB"] = repr(-1e9))
    dg = test_warns(() -> load_data(neg; consumption_prices = :basic, profit_income = :accounts),
        r"^the household mixed income of RegionB exceeds its gross operating surplus",
        r"^profit_income = :accounts: the accounts term of RegionB is -[^,]+, truncated$";
        allow = ACCOUNT_NOTES)
    @test dg.pish_r[fr] == 0.0
    bare = fixture_with("example_big", md -> foreach(r -> foreach(k -> delete!(md, "$(k)_$r"),
                                                                ACCOUNT_ITEMS),
                                                     ("RegionB", "RegionA", "RegionC")))
    @test_throws "sector accounts" load_data(bare; consumption_prices = :basic,
                                             profit_income = :accounts)
    @test_throws "net operating surplus" load_data(datadir("small_one_region");
                                                   profit_income = :accounts)
    ihh, idv = (findfirst(==(k), ACCOUNT_ITEMS) for k in (:hh_gross_os, :hh_dist_received))
    dl = ld(profit_income = :accounts_level)
    for r in ("RegionB", "RegionA", "RegionC")   # the receipts as a level over table capital income
        i = findfirst(==(r), dl.regions)
        kd = sum(dl.kd0[sectors_in(dl, i)])
        @test dl.pish_r[i] ≈ min(a[i, ihh] + a[i, idv], kd) / kd
        @test abs(dl.pish_r[i] - da.pish_r[i]) > 0.01
    end
    @test dl.pish_r[row] == dn.pish_r[row]
    hi = fixture_with("example_big",
        md -> md["hh_gross_os_RegionB"] = repr(8.3e5))   # with dividends above kd, below tot
    dh = test_warns(() -> load_data(hi; consumption_prices = :basic,
                                    profit_income = :accounts_level),
        r"^the corporate and household gross operating surplus of RegionB exceed the total$",
        r"^profit_income = :accounts_level: the accounts term of RegionB is [^,]+, truncated$";
        allow = ACCOUNT_NOTES)
    @test dh.pish_r[fr] == 1.0
    dk = test_warns(() -> load_data(hi; consumption_prices = :basic, profit_income = :accounts),
        r"^the corporate and household gross operating surplus of RegionB exceed the total$";
        allow = ACCOUNT_NOTES)
    @test dk.pish_r[fr] < 0.99
    dm = ld(profit_income = :accounts_level, accounts_foreign = :net)
    icr = findfirst(==(:corp_dist_received), ACCOUNT_ITEMS)
    fo = min(a[fr, idv], sum(dl.own_flows_r[fr, :]) * a[fr, idv] / (a[fr, idv] + a[fr, icr]))
    @test dm.pish_r[fr] ≈ (a[fr, ihh] + a[fr, idv] - fo) / sum(dl.kd0[sectors_in(dl, fr)])
    # (hh + dv - min(dv, row dv / (dv + cr))) / tot, row the fixture's equity inflow
    net = Dict("RegionB" => 0.4370733889813254, "RegionA" => 0.46796886052185266,
               "RegionC" => 0.2872431909979069)
    dz = ld(profit_income = :accounts, accounts_foreign = :net)
    for (r, p) in net
        i = findfirst(==(r), dz.regions)
        @test dz.pish_r[i] ≈ p rtol = 1e-6
    end
    @test all(iszero, dz.own_in_r)
    itot = findfirst(==(:tot_gross_os), ACCOUNT_ITEMS)
    @test all(iszero, da.accounts_net_r) && dz.accounts_net_r[row] == 0
    for r in ("RegionB", "RegionA", "RegionC")   # the netting's record is the share's loss on kd
        i = findfirst(==(r), dz.regions)
        kd = sum(dz.kd0[sectors_in(dz, i)])
        @test dz.accounts_net_r[i] ≈ (da.pish_r[i] - dz.pish_r[i]) * kd
    end
    # truncated, the loss is what survives the cap
    dhn = test_warns(() -> load_data(hi; consumption_prices = :basic,
                                     profit_income = :accounts_level, accounts_foreign = :net),
        r"^the corporate and household gross operating surplus of RegionB exceed the total$";
        allow = ACCOUNT_NOTES)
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
    logs, _ = Test.collect_test_logs(() -> @test_throws "nets no equity income" load_data(top;
        consumption_prices = :basic, profit_income = :accounts, accounts_foreign = :net))
    @test any(l -> occursin("RegionB, RegionA, RegionC exceed the total", string(l.message)), logs)
    check_logs(logs,
               r"^the corporate and household gross operating surplus of RegionB, RegionA, RegionC exceed the total$",
               (Regex("^profit_income = :accounts: the accounts term of $r is [^,]+, truncated\$")
                for r in ("RegionB", "RegionA", "RegionC"))...; allow = ACCOUNT_NOTES)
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
    # at a scale that moves no cell of this table below factor_market_floor
    @test ld(profit_income = :accounts, scale = 10).pish_r ≈ da.pish_r
    @test ld(profit_income = :accounts_level, scale = 10).pish_r ≈ dl.pish_r
    @test ld(profit_income = :accounts, accounts_foreign = :net, scale = 10).pish_r ≈ dz.pish_r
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
    for r in ("RegionB", "RegionA", "RegionC")   # the wedge loses the share of added capital income
        i = findfirst(==(r), rx.regions); J = sectors_in(rx, i)
        dtax = 0.5 * sum(da.tax0[J] .- da.tax_floor0[J])
        @test rx.wedge_r[i] ≈ da.wedge_r[i] - da.pish_r[i] * dtax rtol = 1e-9
        @test rx.bhi_r[i] ≈ sum(rx.l0[J]) + rx.pish_r[i] * sum(rx.kd0[J]) + rx.wedge_r[i]
    end
    @test rx.wedge_r[fr] < 0
    @test_throws unknown_value(:profit, :nope) retax(da; profit = :nope)
    @test_throws unknown_value(:profit, :nope) run_scenarios(da, [MCScenario(name = "x",
        spec = MCSpec(profit = :nope))])

    ds = ld(savings_source = :data)
    om = 1 - C_OTHER_COEF_DEFAULT
    for r in ("RegionB", "RegionA", "RegionC")   # the observed rate is on gross outlay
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
    @test_throws Refusal load_data(datadir("example_small"); savings_source = :data)
    # the guard reads the resolved source, so :auto is refused with data and not without
    @test_throws Refusal load_data(datadir("example_big");
        savings_source = :auto, savings_rate_by_skill = [0.1, 0.2, 0.3])
    @test test_warns(() -> load_data(datadir("example_small"); savings_source = :auto,
                                     savings_rate_by_skill = [0.1, 0.2, 0.3]),
                     r"^savings_source = :auto: no observed savings rate in this dataset;";
                     allow = LOAD_NOTES).sav_rate_given[1]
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
    d0 = load_data(datadir("example_small"))
    dc = load_data(datadir("example_small"); flow_cutoff = 1e-3)
    @test isapprox(vec(sum(dc.Z0, dims = 1)), vec(sum(d0.Z0, dims = 1)); rtol = 1e-5)
    @test isapprox(vec(sum(dc.Z0, dims = 2)), vec(sum(d0.Z0, dims = 2)); rtol = 1e-5)
    @test count(!iszero, dc.Z0) < count(!iszero, d0.Z0)
    res = run_dynamics(build(dc, ModelOptions()), dynoff(n_periods = 3))
    @test all(isapprox.(res.agg.gdp, 1.0; atol = 1e-6))    # cut benchmark still replicates
    @test_throws Refusal load_data(datadir("example_small"); flow_cutoff = 1e-1)
end

@testset "essential inputs on inactive sectors, empty sets and units" begin
    d = load_data(datadir("example_small"))
    @test count(d.essential) == 97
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
    @test_logs((:warn,
                r"^\d+ of \d+ sectors with intermediate inputs have no essential input"),
               essential_inputs(A, d.x0))
    # the drop is in fixture units; in scaled units 1e6 would lose a sector of this fixture
    ds = load_data(datadir("example_small"); scale = 1e6)
    @test ds.scale == 1e6
    @test ds.sectors == d.sectors && ds.essential == d.essential
    @test ds.x0 ≈ d.x0 ./ 1e6 && ds.kd0 ≈ d.kd0 ./ 1e6
end

@testset "per-region trade reconciles with the data" begin
    cases = [("small_borrower", ModelOptions(public_agents = :regional), :auto)]
    push!(cases, ("example_small", ModelOptions(trade = :mrio, production = :ces,
        public_agents = :regional, armington = :cell, armington_scope =
        [:intermediate, :consumption, :government, :investment, :inventory]), :auto))
    # the same fixture without the origin nests, to price the attribution fork
    for att in (:origin, :holder)
        push!(cases, ("example_small",
                      ModelOptions(trade = :mrio, public_agents = :regional), att))
    end
    # per-region final-demand import content, attributed without a budget
    push!(cases, ("small_open", ModelOptions(), :auto))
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
        fd(v) = att === :origin ? max(v, 0.0) : v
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
    @test_throws RunStop _check_ibud(-1.0, 2, "RegionA", false)
    @test_throws RunStop _check_ibud(0.0, 2, "RegionA", true)   # the :returns guard
    @test _check_ibud(0.0, 2, "RegionA", false) === nothing            # the keynesian floor
    @test _check_ibud(1.0, 2, "RegionA", true) === nothing
    # a released cell with no positive destination supply cannot be priced under :cet
    d = load_data(datadir("example_small"))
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
    shipped = [first(splitext(f)) for f in readdir(joinpath(ROOT, "data"))
               if endswith(f, ".arrow")]
    for f in [shipped; collect(keys(DERIVED_FIXTURES))]
        d = load_data(datadir(f))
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

@testset "KLEMS elasticities from calibration data" begin
    lab(s) = replace(s, r":g2$" => ":Chemicals and chemical products",
                     r":g1$" => ":Production of electricity")
    dir = first(splitext(fixture_with("example_big", md -> nothing;
        frame! = df -> (df.sector .= lab.(df.sector); rename!(lab, df)))))
    d = load_data(dir)
    ke = klems_elasticities(d, dir)
    b = klems_bands(d, dir)
    @test all(b[:ESUB_CES][2] .≈ 0.1)
    inert(logs) = Set(m[1] for m in (match(r"^(\w+) .*the value is inert", string(l.message))
                                      for l in logs) if m !== nothing)
    # the bundle's values for nests the default options leave out warn like any other
    unbuilt = Set(String(f) for f in (:sigma_l, :sigma_hm, :sigma_gen)
                  if any(!=(getfield(ModelOptions(), f)), ke[f]))
    logs, mm = Test.collect_test_logs(() -> build(d, ModelOptions(; trade = :mrio,
        production = :klems, ke...)))
    @test !isempty(unbuilt) && inert(logs) == unbuilt
    @test length(logs) == length(unbuilt)
    for (f, sym, rx) in ((set_elasticity!, :SIGMA_L, r"^SIGMA_L .* skills = true"),
                         (set_elasticity!, :ESUB_CES, r"^ESUB_CES .* production = :klems"),
                         (scale_elasticity!, :SIGMA_HM, r"^SIGMA_HM .* skill_nesting = :nested"))
        @test_logs (:warn, rx) f(deepcopy(mm), sym, 1.5)
    end
    @test_logs (:warn, r"^sigma_l ") build(d, ModelOptions(trade = :mrio,
        production = :klems, sigma_l = ke.sigma_l))
    j = findfirst(≈(0.05), ke.sigma_e)
    @test value(mm.m[:SIGMA_E][d.sectors[j]]) ≈ 0.05      # the fuel floor reaches the model
    @test value(mm.m[:ESUB_CES][d.sectors[1]]) == ESUB_CES_DEFAULT
    @test ke.klems_nesting == :nested && ke.klems_materials == :all
    @test all(ke.sigma_l .≈ 3.7) && all(ke.sigma_kl .≈ 0.3)
    @test all(isapprox.(ke.sigma_hm, SIGMA_HM_DEFAULT; atol = 1e-3)) &&
          all(isapprox.(ke.sigma_gen, SIGMA_GEN_DEFAULT; atol = 1e-3))
    @test !haskey(ke, :skill_nesting) && !haskey(ke, :generation_nest) && !haskey(ke, :esub_ces)
    @test Set(keys(b)) == Set([:SIGMA_KL, :SIGMA_KLE, :SIGMA_KLEM, :SIGMA_E, :SIGMA_M, :SIGMA_L,
                               :SIGMA_HM, :SIGMA_GEN, :ESUB_CES])
    @test all(b[:ESUB_CES][3] .≈ 0.2)   # the column binds
    @test all(all(lo .<= c .<= hi) for (lo, c, hi) in values(b))
    @test b[:SIGMA_KL][2] == ke.sigma_kl && b[:SIGMA_KLEM][2] == ke.sigma_klem
    ref = [i for (i, s) in enumerate(d.sectors) if endswith(lowercase(s), "petroleum refinery")]
    @test !isempty(ref) && all(ke.sigma_e[ref] .≈ 0.05)      # feedstock users at the floor
    # the labels survive coarsening, so the energy and material nests carry inputs
    @test count(d.emask) == 16 && count(d.mmask) == 4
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
    # one spec over two nest structures: draws on unbuilt nests are taken, not set, and named
    sp = MCSpec(elasticities = elasticity_bands(b))
    logs, rs = Test.collect_test_logs(() -> run_scenarios(d, [
        MCScenario(name = "klems", opts = ModelOptions(; trade = :mrio, production = :klems,
                   ke...), dyn = shk, ndraws = 2, spec = sp),
        MCScenario(name = "ces", opts = ModelOptions(trade = :mrio, production = :ces),
                   dyn = shk, ndraws = 2, spec = sp)]; seed = 1))
    skipped = [string(l.message) for l in logs if occursin("draws are taken and not set",
                                                            string(l.message))]
    @test length(skipped) == 2
    @test any(contains("scenario \"klems\" draws ESUB_CES, SIGMA_GEN, SIGMA_HM, SIGMA_L, whose"),
              skipped)
    @test any(contains("scenario \"ces\" draws SIGMA_E, SIGMA_GEN, SIGMA_HM, SIGMA_KLE, \
                        SIGMA_KLEM, SIGMA_L, SIGMA_M, whose"), skipped)
    @test !any(l -> occursin(r"^[A-Z_]+ .*the value is inert", string(l.message)), logs)
    @test length(logs) == 2 + length(unbuilt) && inert(logs) == unbuilt
    for bs in values(rs)
        @test bs.n_ok == 2 && any(bs.sectoral[bs.sectoral.period .== 3, :output_std] .> 0)
    end
    @test nrow(mc_effect(rs["klems"], rs["ces"])) == 3
    kw(; x...) = ModelOptions(; trade = :mrio, production = :klems, merge(ke, values(x))...)
    test_warns(() -> build(d, kw(esub_ces = 0.5)), r"^esub_ces .* production = :klems",
               r"^sigma_l ", r"^sigma_hm ", r"^sigma_gen ")
    mf = test_warns(() -> build(d, kw(klems_nesting = :flat, klems_materials = :labelled)),
                    r"^sigma_klem ", r"^sigma_l ", r"^sigma_hm ", r"^sigma_gen ")
    rf = run_dynamics(mf, shk)
    rn = run_dynamics(build(d, kw(klems_materials = :labelled, sigma_klem = ke.sigma_kle)),
                      shk)
    @test maximum(abs.(rf.sectoral.output .- rn.sectoral.output)) < 1e-6   # equal nests are flat
    ra = run_dynamics(build(d, kw()), shk)
    @test maximum(abs.(ra.sectoral.output[1:length(d.sectors)] .- 1)) < 1e-6
    @test maximum(abs.(ra.sectoral.output .- rf.sectoral.output)) > 1e-4
    rl = run_dynamics(build(d, kw(klems_materials = :labelled)), shk)
    @test maximum(abs.(ra.sectoral.output .- rl.sectoral.output)) > 1e-4   # the bundle binds
    for (o, w) in ((kw(skills = true), (r"^sigma_hm ", r"^sigma_gen ")),
                   (kw(klems_nesting = :flat), (r"^sigma_klem ", r"^sigma_l ", r"^sigma_hm ",
                                                r"^sigma_gen ")))
        mo = test_warns(() -> build(d, o), w...)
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
    dl = les_data(dir)
    sh = dl.gamma0 ./ max.(dl.cons0, eps())
    @test length(unique(round.(sh[dl.cons0 .> 0], digits = 4))) > 1
    dt = load_data(datadir("example_small"))
    @test_throws Refusal klems_elasticities(dt, datadir("example_small"))
    # an export without the CES column still yields the keywords
    dn = first(splitext(fixture_with("example_big", md -> nothing;
        frame! = df -> (df.sector .= lab.(df.sector); rename!(lab, df);
                        select!(df, Not(r"^ces_elasticity_central"))))))
    dnc = load_data(dn)
    @test klems_elasticities(dnc, dn) == ke
    @test_throws r"ces_elasticity_central" klems_bands(dnc, dn)
    @test_throws Refusal klems_bands(dt, datadir("example_small"))
end

@testset "a generation mix: small_generation's coal, gas and wind generators" begin
    d0 = load_data(datadir("example_small"))
    # the shipped table's notices, no other
    d = test_warns(() -> load_data(datadir("small_generation")), LOAD_NOTES[[1, 2, 4, 5]]...)
    sd, _ = read_fixture(datadir("small_generation"))
    S, R = d.sectors, eachindex(d.regions)
    Z = Matrix(sd[:, ["Z0:$s" for s in sd.sector]])
    fd = filter(c -> any(p -> startswith(c, p), ("cons_", "gov_", "inv_", "invnt_", "exp_")),
                names(sd))
    rows = vec(sum(Z, dims = 2)) .+ vec(sum(Matrix(sd[:, fd]), dims = 2))
    cols = vec(sum(Z, dims = 1)) .+ sd.imp0 .+ sd.l0 .+ sd.cap0 .+ sd.tax0
    @test maximum(abs.(rows .- cols)) <= VA_IDENTITY_TOLERANCE   # the loader's own check
    @test all(>=(0), Z) && all(>=(0), Matrix(sd[:, r"^(qcarb:|hhco2_|hhfuel_|l0|cap0)"]))
    @test d.x0 ≈ vec(sum(d.Z0, dims = 2)) .+ vec(sum(d.cons0, dims = 2)) .+
                 vec(sum(d.gov_r, dims = 2)) .+ vec(sum(d.inv_r, dims = 2)) .+
                 vec(sum(d.invnt_r, dims = 2)) .+ d.exp0
    @test d.x0 ≈ vec(sum(d.Z0, dims = 1)) .+ d.imp0 .+ d.l0 .+ d.kd0 .+ d.tax0
    tot(x, f, r) = sum(f(x)[sectors_in(x, r)])
    gdp(x, r) = tot(x, x -> x.l0 .+ x.kd0 .+ x.tax0, r) + x.ctax0[r]
    for f in (x -> x.x0, x -> x.l0, x -> x.kd0, x -> x.co2, x -> x.ch4, x -> x.n2o,
              x -> x.sf6, x -> x.hfc, x -> x.pfc), r in R
        @test tot(d, f, r) ≈ tot(d0, f, r) rtol = 1e-9
    end
    @test all(gdp(d, r) ≈ gdp(d0, r) for r in R) && d.co2_hh == d0.co2_hh
    G = [[findfirst(==("$r:Production of electricity by $t"), S) for t in GEN_TECHS]
         for r in d.regions]
    @test all(d.emask[reduce(vcat, G)]) && count(d.emask) == 9
    fuel(j, f) = sum(d.Z0[i, j] for i in eachindex(S) if f(S[i]); init = 0.0)
    for (r, J) in zip(d.regions, G)
        @test d.x0[J] ./ sum(d.x0[J]) ≈ collect(GEN_SHARES[r])   # the benchmark mix
        c, g, w = J
        @test fuel(c, s -> endswith(s, ":g0")) > 0 && fuel(g, endswith("by gas")) > 0
        @test fuel(w, s -> endswith(s, ":g0") || endswith(s, "by gas")) == 0
        @test fuel(c, endswith("by gas")) == fuel(g, s -> endswith(s, ":g0")) == 0
        @test iszero(d.co2[w]) && all(>(0), d.co2[[c, g]]) && iszero(sum(d.qcarb[:, w]))
        @test d.kd0[w] / d.x0[w] > max(d.kd0[c] / d.x0[c], d.kd0[g] / d.x0[g])
    end
    gencells(mm, s) = (n = MPSGE.find_nodes(MPSGE.production(mm.m[:Y][s]));
                       haskey(n, :gen) ? length(MPSGE.children(n[:gen][1])) : 0)
    kg = (production = :klems, generation_nest = :technology)
    for o in (ModelOptions(; kg...), ModelOptions(; kg..., trade = :mrio))
        mm = build(d, o)
        for r in R
            J = [j for j in sectors_in(d, r) if gencells(mm, S[j]) >= 2]
            @test !isempty(J) && all(!ismissing(MPSGE.elasticity(mm.m[:Y][S[j]], :gen))
                                     for j in J)
        end
    end
    for o in (ModelOptions(), ModelOptions(; kg...), ModelOptions(; kg..., skills = true),
              ModelOptions(; kg..., skills = true, trade = :mrio),
              ModelOptions(; kg..., skills = true, trade = :mrio, baseline_scale = true))
        res = run_dynamics(build(d, o), dynoff(n_periods = 1))
        @test maximum(abs.(res.sectoral.output .- 1)) < 1e-6
    end
    rg = run_dynamics(build(d, ModelOptions(; kg...)),
                      dynoff(n_periods = 4, phil = (s, t) -> 1.02^(t - 1)))
    @test sort(unique(rg.sectoral.period)) == 1:4 && all(isfinite, rg.sectoral.output)
    @test all(diff(rg.agg.gdp) .> 0)
    # a carbon levy on output moves the world's mix from coal to wind, more under a higher sigma
    p = 0.1 / maximum(d.co2 ./ d.x0)
    T = [[J[k] for J in G] for k in 1:3]
    function shift(sg)
        res = run_dynamics(build(d, ModelOptions(; kg..., carbon = :tax, sigma_gen = sg)),
                           dynoff(n_periods = 2, carbon_price = (s, t) -> t >= 2 ? p : 0.0))
        mix(t) = (o = res.sectoral[res.sectoral.period .== t, :output];
                  v = [sum(o[J] .* d.x0[J]) for J in T]; v ./ sum(v))
        return mix(2) .- mix(1)
    end
    lo, hi = shift(0.5), shift(4.0)
    @test hi[3] > lo[3] > 0 && hi[1] < lo[1] < 0
end

@testset "single-origin generators: small_generation_local" begin
    dg = load_data(datadir("small_generation"))
    d = test_warns(() -> load_data(datadir("small_generation_local")), LOAD_NOTES[[1, 2, 4, 5]]...)
    sd, _ = read_fixture(datadir("small_generation_local"))
    S, R = d.sectors, eachindex(d.regions)
    Z = Matrix(sd[:, ["Z0:$s" for s in sd.sector]])
    fd = filter(c -> any(p -> startswith(c, p), ("cons_", "gov_", "inv_", "invnt_", "exp_")),
                names(sd))
    rows = vec(sum(Z, dims = 2)) .+ vec(sum(Matrix(sd[:, fd]), dims = 2))
    cols = vec(sum(Z, dims = 1)) .+ sd.imp0 .+ sd.l0 .+ sd.cap0 .+ sd.tax0
    @test maximum(abs.(rows .- cols)) <= VA_IDENTITY_TOLERANCE
    @test all(>=(0), Z) && all(>=(0), Matrix(sd[:, r"^(qcarb:|hhco2_|hhfuel_|l0|cap0)"]))
    # a generator sells in its own region only, to producers and to final demand
    G = findall(s -> occursin("Production of electricity by", s), S)
    away(i, r) = d.region_of[i] != r
    @test all(d.Z0[i, j] == 0 for i in G for j in eachindex(S) if away(i, d.region_of[j]))
    @test all(x[i, r] == 0 for x in (d.cons0, d.gov_r, d.inv_r, d.invnt_r) for i in G for r in R
              if away(i, r))
    # in the table: small_generation's outputs, costs and electricity bought by technology
    sg, _ = read_fixture(datadir("small_generation"))
    Gr = findall(s -> occursin("Production of electricity by", s), sg.sector)
    Zg = Matrix(sg[:, ["Z0:$s" for s in sg.sector]])
    @test rows ≈ vec(sum(Zg, dims = 2)) .+ vec(sum(Matrix(sg[:, fd]), dims = 2)) rtol = 1e-12
    @test vec(sum(Z, dims = 1)) ≈ vec(sum(Zg, dims = 1)) rtol = 1e-12
    @test all(sd[!, c] == sg[!, c] for c in ("l0", "cap0", "tax0", "imp0", "co2", "ch4", "n2o",
                                              "sf6", "hfc", "pfc"))
    for t in GEN_TECHS
        T = filter(i -> endswith(sg.sector[i], "by $t"), Gr)
        @test vec(sum(Z[T, :], dims = 1)) ≈ vec(sum(Zg[T, :], dims = 1)) rtol = 1e-12
    end
    # the household takes its generators' net sales to the other regions
    gr, fdr = sg.region, ("cons_", "gov_", "inv_", "invnt_")
    sales(i, q) = sum(Zg[i, gr .== q]) + sum(sg[i, p * q] for p in fdr)
    sold(r) = sum(sales(i, q) for i in Gr for q in d.regions if gr[i] == r && q != r)
    bought(r) = sum(sales(i, r) for i in Gr if gr[i] != r)
    for r in d.regions
        h = "cons_$r"
        @test sum(sd[!, h]) - sum(sg[!, h]) ≈ sold(r) - bought(r) rtol = 1e-9
    end
    @test d.ctax0 ≈ dg.ctax0
    kg = (production = :klems, generation_nest = :technology)
    for o in (ModelOptions(), ModelOptions(; kg...), ModelOptions(; kg..., skills = true),
              ModelOptions(; kg..., skills = true, trade = :mrio),
              ModelOptions(; kg..., skills = true, trade = :mrio, baseline_scale = true),
              ModelOptions(; kg..., armington = :region, share_shifters = true,
                           baseline_scale = true))
        res = run_dynamics(build(d, o), dynoff(n_periods = 1))
        @test maximum(abs.(res.sectoral.output .- 1)) < 1e-6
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
        :ur_floor_k, :ur_floor_rk, :own_flows_r, :accounts_r, :sectors_r, :skills, :own_in_r,
        :benefit_rate_r, :inc_tax_take_r,
        :arm_sigma_m, :arm_sigma_m_lo, :arm_sigma_m_hi, :sigma_kle_sector,
        :sigma_klem_sector, :sigma_hm_sector, :own_flows_yield_r, :accounts_net_r,
        :portfolio_income, :income_floor, :scale, :loaded)
    d = load_data(datadir("example_small"))
    @test all(iszero, d.accounts_net_r) && d.portfolio_income === :bilateral
    @test size(d.hhco2) == size(d.cons0) && any(>(0), d.hhco2) &&
          size(d.cons_fuel_sh) == size(d.cons0) && any(>(0), d.cons_fuel_sh)
    dx = load_data(datadir("small_open"))
    @test all(iszero, dx.hhco2) && all(iszero, dx.cons_fuel_sh) && all(iszero, dx.qcarb)
    # cross-field identities catch a constructor-site swap the types cannot
    @test d.ty0 ≈ d.tax0 ./ max.(d.x0, 1e-12)
    @test all(<=(0), d.tax_floor0)
    fd = vec(sum(d.cons0 .+ d.gov_r .+ d.inv_r .+ d.invnt_r, dims = 2))
    @test isapprox(vec(sum(d.Z0, dims = 2)) .+ fd .+ d.exp0, d.x0; rtol = 1e-6)
    @test all(isapprox.(vec(sum(d.theta_r, dims = 1)), 1.0; atol = 1e-8))
end

@testset "a tier floor in the metadata is read, and a sector gains capital from zero" begin
    # RegionB's first capital sector, its capital income booked as labour
    zero_k!(df) = (i = findfirst((df.region .== "RegionB") .& (df.cap0 .> 0));
                   df.l0[i] += df.cap0[i]; df.l0_med[i] += df.cap0[i];
                   df.cap0[i] = df.net_os0[i] = df.cfc0[i] = 0.0)
    floors!(md) = foreach(((k, f),) -> md["unemployment_floor_$k"] = repr(f),
                          zip(SKILLS, (0.04, 0.02, 0.01)))
    t = fixture_with("example_big", floors!; frame! = zero_k!)
    d = load_data(t)
    kept = indexin(["RegionA", "RegionB"], d.regions)
    a = kept[1]
    @test d.ur_floor_k == [0.04, 0.02, 0.01]
    grp = ["low" => ["low"], "high" => ["med", "high"]]
    dg = load_data(t; skill_groups = grp)
    @test dg.ur_floor_k == [0.04, 0.01] && all(isnan, dg.ur_rate_rk) &&
          isequal(dg.ur_rate_r, load_data(datadir("example_big")).ur_rate_r) &&
          dg.ur_rate_r[a] < dg.ur_floor_k[1]
    # a tier rate below its floor loads unchanged, grouped or not
    tb = fixture_with("example_big",
                      md -> (floors!(md); md["unemployment_rate_low_RegionA"] = "0.02"))
    @test load_data(tb).ur_rate_rk[a, 1] == 0.02 &&
          load_data(tb; skill_groups = grp).ur_rate_rk[a, 1] == 0.02
    mb = build(load_data(tb), ModelOptions(skills = true, labour_slack = :by_skill,
                                           labour = LabourClosure(ur0 = :data_skill)))
    @test mb.u0[a, :] == [0.02, 0.031, 0.031]
    # a sector gaining capital from zero takes its region's depreciation share
    da = load_data(t; factor_split = :accounts)
    @test any(any((d.kd0[sectors_in(d, r)] .== 0) .& (da.kd0[sectors_in(d, r)] .> 0)) for r in kept)
    for r in kept
        J = sectors_in(d, r)
        cs = sum(d.cfc0[J]) / sum(d.kd0[J])
        for j in J[(d.kd0[J] .== 0) .& (da.kd0[J] .> 0)]
            @test isapprox(da.cfc0[j] / da.kd0[j], cs; rtol = 1e-9)
            @test isapprox(da.net_os0[j] + da.cfc0[j], da.kd0[j]; rtol = 1e-9)
        end
    end
end

@testset "the other-outlay coefficient is stored at calibration" begin
    d = load_data(datadir("example_small"); c_other_coef = [0.2, 0.05, 0.1])
    @test d.nu_r == [0.2, 0.05, 0.1]
    for i in eachindex(d.regions)
        @test sum(d.cons0[:, i]) ≈ (1 - d.sav_rate_r[i]) * (1 - d.nu_r[i]) * d.bhi_r[i]
    end
    for nu in (1.0, -0.1)
        @test_throws r"must lie in \[0, 1\)" load_data(datadir("example_small");
                                                      c_other_coef = nu)
    end
end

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
    dp, dt = datadir("example_small"), datadir("small_one_region")
    # on example_small :auto is :net_os
    a = load_data(dp; profit_income = :auto, savings_source = :auto)
    n = load_data(dp; profit_income = :net_os)
    r = load_data(dp; profit_income = :residual)
    @test a.pish_r ≈ n.pish_r
    @test all(abs.(r.pish_r) .< 1e-6)          # the residual share is zero by construction
    @test all(a.pish_r .> 0.4)
    # small_one_region has no net operating surplus
    test_warns(r"^profit_income = :auto: no net operating surplus in this dataset;",
               r"^consumer_tax = :auto: no per-region consumer taxes in this dataset;",
               r"^consumption_prices = :auto: this dataset does not declare its household column";
               allow = LOAD_NOTES) do
        load_data(dt; profit_income = :auto)
    end
    @test load_data(dt; profit_income = :auto).pish_r ≈ load_data(dt).pish_r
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
    dw = test_warns(() -> load_data(fw),
                    r"^consumer_tax = :regional: no consumer-tax base for RoW;";
                    allow = LOAD_NOTES)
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
    @test_throws Refusal load_data(datadir("small_one_region"); consumer_tax = :regional)
    dp = load_data(datadir("example_small"))                 # per region there too
    @test !allequal(dp.tc0) && all(isapprox.(dp.tc0 .* dp.c0_r, dp.ctax0))
end

@testset "a household column at purchasers' prices is deflated to basic prices" begin
    dd = datadir("example_big")
    # every cell at its column's rate, the excess on the deficit; :auto is :purchasers here
    dp = test_warns(() -> load_data(dd; tax_shed = :proportional, shed_excess = :deficit),
                    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\), e\.g\. .*; the excess is a negative production tax$",
                    allow = LOAD_NOTES)
    db = load_data(dd; consumption_prices = :basic)
    raw = DataFrame(Arrow.Table(dd * ".arrow"))
    col = [sum(raw[!, "cons_$r"]) for r in dp.regions]
    vat = db.cons0 * dp.tc0                              # each seller's take, over its buyers
    @test dp.cons0 ≈ db.cons0 .* (1 .- dp.tc0)'
    @test dp.x0 ≈ db.x0 .- vat
    exc(d) = max.((db.x0 .- d.x0) .- (db.l0 .+ db.kd0), 0.0)   # the shed beyond factor income
    over = exc(dp) .> 0
    @test dp.sectors[over] == ["$r:Coke oven and petroleum refinery"
                               for r in ("RegionB", "RegionA", "RegionC")]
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
    @test_throws unknown_value(:shed_excess, :nope) load_data(dd; shed_excess = :nope)
    dt = load_data(datadir("small_one_region"))          # undeclared: the prior treatment
    dtb = load_data(datadir("small_one_region"); consumption_prices = :basic)
    @test dt.c0_r == dtb.c0_r && dt.x0 == dtb.x0 && dt.kd0 == dtb.kd0
    @test_throws Refusal load_data(dd; consumption_prices = :nope)
    @test_throws Refusal load_data(datadir("small_one_region"); consumption_prices = :purchasers)
    # capital driven within the tolerance below zero is floored into the tax, beyond it refused
    j, tol = findfirst(>(0), dt.tax0), VA_IDENTITY_TOLERANCE / dt.scale
    dz = _with(dt; kd0 = ifelse.(eachindex(dt.kd0) .== j, 0.0, dt.kd0))
    fz = 1 + tol / 2 / dt.tax0[j]
    rz = retax(dz; ty_factor = fz)
    @test rz.kd0[j] == 0 && rz.tax0[j] ≈ dz.tax0[j] && rz.tax_floor0[j] ≈ -tol / 2
    @test rz.tax0[Not(j)] == dz.tax0[Not(j)] .* fz
    @test_throws r"capital demand negative in 1 sector" retax(dz; ty_factor = 1 + 2tol / dt.tax0[j])
    # the take may split across the final-use columns by the published product-tax shares
    ds = test_warns(() -> load_data(dd; consumer_tax_split = :final_use, tax_shed = :proportional),
                    r"^consumer_tax_split = :final_use: no product-tax split for ";
                    allow = LOAD_NOTES)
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
    for r in ("RegionB", "RegionA", "RegionC")   # reported in full, so every value agrees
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
    # RoW carries no accounts, so the explicit option says it sheds in proportion there
    norow = r"^tax_shed = :accounts: no total-economy accounts for RoW, so its factors shed in "
    ds = Dict(m => load_data(dd; tax_shed = m) for m in (:labour, :capital))
    ds[:accounts] = test_warns(() -> load_data(dd; tax_shed = :accounts), norow;
                               allow = LOAD_NOTES)
    @test load_data(dd).l0 == ds[:accounts].l0           # :auto is :accounts where they exist
    vat = db.x0 .- dp.x0
    scl = maximum(db.x0)
    cp = [findfirst(==("$r:Coke oven and petroleum refinery"), dp.sectors)
          for r in ("RegionB", "RegionA", "RegionC")]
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

@testset "the accounts' shed is continuous where table labour falls to the accounts" begin
    dd = datadir("example_big")
    d0 = load_data(dd)
    db = load_data(dd; consumption_prices = :basic)
    ic = findfirst(==("RegionC"), d0.regions)
    J = sectors_in(d0, ic)
    il, im = (findfirst(==(k), ACCOUNT_ITEMS) for k in (:tot_comp, :hh_mixed_income))
    edge = (sum(db.l0[J]) - d0.accounts_r[ic, il]) / d0.accounts_r[ic, im]
    @test 0.5 < edge < 1
    function lab(s)
        lg, d = Test.collect_test_logs(() -> load_data(dd;
            self_employed_labour = [r == "RegionC" ? s : 0.0 for r in d0.regions]))
        @test !any(l -> occursin("shedding proportionally", string(l.message)), lg)
        check_logs(lg,
                   r"^self_employed_labour: the household surplus of RegionC equals its mixed income",
                   allow = (LOAD_NOTES...,
                            (:info,
                             r"^tax_shed = :accounts: neither table factor exceeds the accounts in RegionC;")),
                   min_level = Test.Logging.Info)
        return sum(d.l0[J]), lg
    end
    info = r"neither table factor exceeds the accounts in RegionC"
    flat(lg) = any(l -> l.level == Test.Logging.Info && occursin(info, string(l.message)), lg)
    (far, lfar), (below, _), (at, _), (above, labove), (top, _) =
        lab.((edge - 1e-3, edge - 1e-6, edge, edge + 1e-6, 1.0))
    @test flat(labove) && !flat(lfar)
    slope = (below - far) / (1e-3 - 1e-6)
    @test slope > 0 && 0 < at - below <= 1.01e-6 * slope
    @test above == top
    @test at ≈ top rtol = 1e-12
    none = r"labour and capital net of losses sum to zero in X; shedding proportionally there$"
    fl, fk = @test_logs (:warn, none) _shed_factors(:accounts, [0.5], [1.0], [0.0], [2.0],
                                                    [0.0], [[1]], [1.0], [1.0], ["X"])
    @test fl == fk == [0.5]
    # a region without the accounts sheds proportionally, said aloud
    noacc = r"^tax_shed = :accounts: no total-economy accounts for X, so its factors shed in "
    fl, fk = @test_logs (:warn, noacc) _shed_factors(:accounts, [0.5], [1.0],
        [1.0], [1.0], [1.0], [[1]], [NaN], [NaN], ["X"])
    @test fl == fk == [0.5]
end

@testset "the accounts can set each region's split of factor income" begin
    dd = datadir("example_big")
    dt = load_data(dd)
    dx = load_data(dd; factor_split = :table)
    @test all(f -> isequal(getfield(dx, f), getfield(dt, f)), fieldnames(MacroData))
    da = test_warns(() -> load_data(dd; factor_split = :accounts),
                    r"^factor_split = :accounts: no total-economy accounts for RoW;",
                    r"^production income is below the consumption floor in RoW, so";
                    allow = LOAD_NOTES)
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
    # scale 10 moves no cell of this table below factor_market_floor
    ds = load_data(dd; factor_split = :accounts, scale = 10.0)
    for f in (:l0, :kd0, :cfc0)
        @test isapprox(getfield(ds, f) .* 10.0, getfield(da, f); rtol = 1e-11)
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
    @test_throws unknown_value(:factor_split, :nope) load_data(dd; factor_split = :nope)
    negc = fixture_with("example_big", md -> md["tot_comp_RegionB"] = repr(-1.0))
    @test_throws r"outside \(0, 1\) in RegionB" load_data(negc; factor_split = :accounts)
    @test_throws r"factor_split = :accounts needs" load_data(datadir("example_small");
                                                              factor_split = :accounts)
end

@testset "a scale that puts a cell below factor_market_floor folds it, the rest scaled" begin
    dd = datadir("example_big")
    d1, d10 = load_data(dd), load_data(dd; scale = 10)
    # RegionC's coal earns 3.7e-3 of capital and labour, below the floor at scale 1000, not 10
    coal = raw"capital of (RegionC:Coal and crude oil) \(3\.709\d+e-6\)"
    lab = raw"labour of \1 \(3\.749\d+e-6\)"
    fk = "a moved capital cell's capital consumption and net operating surplus are set to zero"
    tail = raw"its 3\.744\d+e-5 heads and 7\.659\d+e-5 hours are dropped"
    note = Regex("^factor income below the solver's resolution .+: $coal, $lab; $fk; $tail; \
                  to keep them, load with a scale below 1000\$")
    dk = test_warns(() -> load_data(dd; scale = 1000), note,
        allow = LOAD_NOTES)
    j = findfirst(==("RegionC:Coal and crude oil"), d1.sectors)
    rc = findfirst(==("RegionC"), d1.regions)
    @test d10.kd0[j] > 0 && d10.l0[j] > 0
    @test all(iszero, (dk.kd0[j], dk.l0[j], dk.net_os0[j], dk.cfc0[j]))
    @test all(iszero, dk.l0_skill[j, :])
    @test all(iszero, dk.emp0_skill[j, :]) && all(iszero, dk.hours0_skill[j, :])
    fold = d1.kd0[j] + d1.l0[j]
    @test dk.tax0[j] * 1000 ≈ d1.tax0[j] + fold rtol = 1e-11
    # RegionC's household and the budget move by no more than the folded income
    @test abs(dk.bhi_r[rc] * 1000 - d1.bhi_r[rc]) <= fold
    @test abs(dk.savinv0_r[rc] * 1000 - d1.savinv0_r[rc]) <= fold
    @test abs(dk.govdef0 * 1000 - d1.govdef0) <= fold
    @test abs(dk.sav_rate_r[rc] - d1.sav_rate_r[rc]) <= fold / d1.bhi_r[rc]
    @test abs(dk.pish_r[rc] - d1.pish_r[rc]) <= fold / sum(d1.kd0[sectors_in(d1, rc)])
    # every other entry is the unscaled load's, in the units scale 10 shows its field in
    row = (:kd0, :l0, :l0_skill, :net_os0, :cfc0, :tax0, :ty0, :emp0_skill, :hours0_skill)
    reg = (:bhi_r, :savinv0_r, :sav_rate_r, :pish_r)
    flat(v) = v isa Real ? [Float64(v)] : Float64.(vec(collect(v)))
    cut(v, k) = v isa Real ? v : selectdim(v, 1, k)
    near(x, y) = (m = .!isnan.(y); isequal(isnan.(x), isnan.(y)) &&
                  isapprox(x[m], y[m]; rtol = 1e-11, atol = 1e-14))
    for f in fieldnames(MacroData)
        # tax_floor0 holds the rounding's residue, whatever the scale
        f in (:tax_floor0, :scale, :govdef0) && continue
        a, b, c = getfield(d1, f), getfield(d10, f), getfield(dk, f)
        if !(a isa Real || a isa AbstractArray{<:Real})
            @test isequal(c, a)
            continue
        end
        u = near(flat(b) .* 10, flat(a)) ? 1000 : 1
        k = f in row ? setdiff(axes(a, 1), j) : f in reg ? setdiff(axes(a, 1), rc) : axes(a, 1)
        @test near(flat(cut(c, k)) .* u, flat(cut(a, k)))
    end
end

@testset "an outside region is a column of its own, or the take falls on own sellers" begin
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
    pairs = Tuple{String,String,Tuple}[("example_small", "small_open", (:respread,)),
                                       ("example_big", "big_open", (:deficit,))]
    for (tn, en, sheds) in pairs, s in sheds, ts in (:all, :own)
        twin(load_data(datadir(tn); shed_excess = s, tax_sellers = ts),
             load_data(datadir(en); shed_excess = s, tax_sellers = ts))
    end
    twin(load_data(datadir("example_big"); shed_excess = :respread, tax_sellers = :own),
         load_data(datadir("big_open"); shed_excess = :respread, tax_sellers = :own))
    # an old-form fixture carries no outside columns and the kept regions' share of the take
    tb = Arrow.Table(datadir("small_open") * ".arrow")
    md = Dict{String,String}(String(k) => String(v) for (k, v) in Arrow.getmetadata(tb))
    df = DataFrame(tb; copycols = true)
    sc = Dict(k => parse(Float64, v) for (k, v) in md)
    md["consumer_taxes_total"] = repr(sc["consumer_taxes_RegionA"] + sc["consumer_taxes_RegionB"])
    filter!(p -> !endswith(p.first, "_RoW"), md)
    fx = joinpath(mktempdir(), "small_open_old.arrow")
    Arrow.write(fx, select(df, Not(filter(c -> endswith(c, "_RoW"), names(df)))); metadata = md)
    xr = df.exp_RegionA .+ df.exp_RegionB
    @test load_data(fx).exp0 == xr
    @test sum(load_data(datadir("small_open")).exp0) < sum(xr)
    # on its own sellers each region's take leaves its own output, and its imports stay recorded
    dd = datadir("big_open")
    db = load_data(dd; consumption_prices = :basic)
    dn = load_data(dd; tax_sellers = :own)
    shed = [sum(db.x0[sectors_in(dn, r)] .- dn.x0[sectors_in(dn, r)])
            for r in eachindex(dn.regions)]
    @test isapprox(shed, dn.ctax0; rtol = 1e-9)
    @test dn.m_c0 == db.m_c0 && all(>(0), dn.m_c0)
    @test_throws unknown_value(:tax_sellers, :nope) load_data(dd; tax_sellers = :nope)
    @test_throws r"tax_sellers = :own places" load_data(dd; consumption_prices = :basic,
                                                           tax_sellers = :own)
    # the floor funds the imports too, so a floored region saves their share
    d2 = load_data(datadir("small_borrower"))
    a = findfirst(==("RegionA"), d2.regions)
    C, m, nu = sum(d2.cons0[:, a]), d2.m_c0[a], C_OTHER_COEF_DEFAULT
    @test d2.bhi_r[a] ≈ (C + m) / (1 - nu) && d2.sav_rate_r[a] ≈ m / (C + m)
end

@testset "each income floor funds its spending, so a floored region saves the rest" begin
    for nu in (C_OTHER_COEF_DEFAULT, 0.02), f in keys(INCOME_FLOOR_SAVING)
        d = load_data(datadir("small_borrower"); income_floor = f,
                      c_other_coef = [nu, C_OTHER_COEF_DEFAULT])
        a = findfirst(==("RegionA"), d.regions)
        C, m = sum(d.cons0[:, a]), d.m_c0[a]
        other = C - sum(d.cons0[sectors_in(d, a), a]) + m   # every import
        ctax = d.c0_r[a] - C - m
        sav = d.bhi_r[a] - d.c0_r[a] - nu / (1 - nu) * (C + m)
        want = (basic = -ctax, own = -ctax - other, system = -ctax - m, gross = 0.0)[f]
        @test d.wedge_r[a] > 0 && isapprox(sav, want; atol = 1e-9 * d.bhi_r[a])
        @test C ≈ (1 - d.sav_rate_r[a]) * (1 - nu) * d.bhi_r[a]
        own = sum(d.cons0[sectors_in(d, a), a])
        @test (nu * m < (1 - nu) * (C - own)) == (nu < C_OTHER_COEF_DEFAULT)
        @test (d.sav_rate_r[a] < 0) == (f === :own && nu * m < (1 - nu) * (C - own)) &&
              rule_floor(d, a) ≈ d.bhi_r[a]
    end
    rn = run_dynamics(build(load_data(datadir("small_borrower"); income_floor = :own), ruleopts()),
                      dynoff(n_periods = 2))
    @test all(isapprox.(rn.sectoral.output, 1.0; atol = 1e-6))
end

@testset "each income floor funds its spending on the shipped fixture" begin
    floored = (basic = ["RegionA", "RoW"], own = ["RoW"], system = ["RegionA", "RoW"],
               gross = ["RegionB", "RegionA", "RoW"])
    for (fx, rn) in (("example_big", "RoW"),), f in keys(INCOME_FLOOR_SAVING)
        msg = Regex("^production income is below the consumption floor in \
                     $(join(floored[f], ", ")), so")
        d = test_warns(() -> load_data(datadir(fx); income_floor = f), msg; allow = LOAD_NOTES)
        @test d.regions[d.wedge_r .> 0] == floored[f]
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
    @test_throws r"income_floor = :own leaves" load_data(datadir("example_small");
                                                         income_floor = :own)
    @test_throws(Refusal("unknown income_floor :nope; pick from :basic, :own, :system, :gross"),
                 load_data(datadir("example_small"); income_floor = :nope))
end

@testset "the savings pool is income less gross spending" begin
    de = load_data(datadir("example_big"); savings_source = :data)
    r1 = run_dynamics(build(de, ruleopts(trade = :mrio)), dynoff(n_periods = 1)).regional
    for r in ("RegionB", "RegionA", "RegionC")   # the observed rate times income
        i = findfirst(==(r), de.regions)
        @test r1.savings[i] + de.wedge_r[i] ≈ de.sav_rate_data_r[i] * de.bhi_r[i] rtol = 1e-6
    end
    dt = load_data(datadir("small_one_region"))          # the inferred anchor, gross outlay
    nu = C_OTHER_COEF_DEFAULT
    rt = run_dynamics(build(dt, ruleopts()), dynoff(n_periods = 1)).regional
    @test rt.savings[1] + dt.wedge_r[1] ≈
          dt.bhi_r[1] - dt.c0_r[1] - nu / (1 - nu) * (sum(dt.cons0[:, 1]) + dt.m_c0[1]) rtol = 1e-6
    @test rt.savings[1] + dt.wedge_r[1] < 0     # small_one_region's rule income cannot fund it
    dg = load_data(datadir("small_one_region"); income_floor = :gross)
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
    @test_logs((:warn,
                r"^no positive benchmark saving in [^;]+, left out of the keynesian pool"),
               run_dynamics(build(dt, ruleopts()),
                            dynoff(n_periods = 1, investment_closure = :keynesian)))
end

@testset "a national pool sums its positive members, or every region" begin
    d = load_data(datadir("example_small"))
    # the default floor floors RegionA and RoW; RegionB is the pool's one member
    @test d.regions[d.wedge_r .> 0] == ["RegionA", "RoW"]
    mm = build(d, ruleopts(trade = :mrio, public_agents = :regional))
    dk(; kw...) = dynoff(n_periods = 3, investment_closure = :keynesian, investment_adj_speed = 0.5,
                         epsilon = (r, t) -> (r == "RegionB" && t >= 2) ? 0.05 : 0.0; kw...)
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dk(; kw...)))
    # the rule's loop through this pool grows, so the run refuses it unless asked to run it
    dead = r"^no positive benchmark saving in RegionA, RoW, left out of the keynesian pool"
    test_warns(() -> (@test_throws POOL_ROOT_REFUSAL go()), dead)
    ip = test_warns(() -> go(unstable_pool = :warn), dead, POOL_ROOT_WARN).agg.investment
    ifix = go(investment_closure = :fixed).agg.investment
    @test abs(ip[3] - ifix[3]) > 1e-6                   # RegionB is a live member
    # every region summed saves less than nothing, so the pool has no base
    @test_throws(
        r"^pool_members = :all sums every region's benchmark saving into the keynesian pool, and it sums to -[\d.e+]+, so the pool has no base; set pool_members = :positive or investment_pool = :regional$",
        go(pool_members = :all))
    @test_throws Refusal go(pool_members = :nope)
    # pooled region by region, :all and :positive held RegionA and RoW at one alike, bit for bit
    mr = build(d, ruleopts(trade = :mrio, public_agents = :regional, investment_pool = :regional))
    @test_throws(
        r"^pool_members = :all keeps every region in its own keynesian pool, and RegionA, RoW do not save at the benchmark, so their pools have no base; set pool_members = :positive$",
        run_dynamics(mr, dynoff(n_periods = 2, investment_closure = :keynesian,
                                pool_members = :all)))
    # a live pool of every region, RegionB's income raised, whose saving RoW outgrows by period 3
    d2 = _with(d; bhi_r = d.bhi_r .+ [0.0, 7e6, 0.0])
    b = _pool_saving0(d2, mm.opts)
    @test b[1] < 0 && b[3] < 0 && sum(b) > 0
    up(t) = DynOptions(n_periods = t, investment_closure = :keynesian, pool_members = :all,
                       scale = (r, u) -> r == "RoW" ? 1.05^(u - 1) : 1.0)
    @test _check_pool(mm.opts, up(2), d2) === nothing
    @test_throws(
        r"^period 3: the keynesian pool's benchmark saving on its members' scale indices is -[\d.e+]+, so the pool has no base; set pool_members = :positive or investment_pool = :regional$",
        _check_pool(mm.opts, up(4), d2))
end

@testset "example_big's keynesian pool reads its member's index" begin
    d = load_data(datadir("example_big"))
    fr(r, t) = (r == "RegionC" ? 1.03 : 1.01)^(t - 1)
    mm = build(d, ruleopts(baseline_scale = true))
    go(cl; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 2,
        investment_closure = cl, scale = fr, scale_pop = fr, lref = fr, kref = fr; kw...)))
    ik = test_warns(() -> go(:keynesian),
        r"^no positive benchmark saving in RegionB, RegionA, RoW, left out of the keynesian pool; a pool with no member keeps its investment scale at one$",
    ).agg.investment
    # RegionC alone saves, so its index carries the pool: 4e-16 measured, 1.4e-2 on the national
    @test abs(ik[2] / go(:fixed).agg.investment[2] - 1) <= 1e-15
    @test_throws(
        r"^pool_members = :all sums every region's benchmark saving into the keynesian pool, and it sums to -[\d.e+]+, so the pool has no base; set pool_members = :positive or investment_pool = :regional$",
        go(:keynesian; pool_members = :all))
end

"RegionC's saving over its benchmark on its index, and the pool's investment scale, per period."
function pool_trace(mm, fr, cl)
    reset_model!(mm)
    b = _pool_saving0(mm.d, mm.opts)[findfirst(==("RegionC"), mm.d.regions)]
    dc = test_warns(() -> _start_run(mm, dynoff(n_periods = 4, investment_closure = cl,
                                                scale = fr, scale_pop = fr, lref = fr, kref = fr));
                    allow = (r"^no positive benchmark saving in RegionB, RegionA, RoW, left out",))
    s, isc = zeros(4), zeros(4)
    for t in 1:4
        _period!(dc, t)
        s[t], isc[t] = dc.sav_r["RegionC"] / (b * fr("RegionC", t)), dc.inv_scale[1]
    end
    return s, isc
end

@testset "a one-member pool scales investment by its member's realised saving" begin
    d = load_data(datadir("example_big"))
    mm = build(d, ruleopts(baseline_scale = true))
    fu(r, t) = (r == "RegionC" ? 1.03 : 1.01)^(t - 1)
    # on a uniform path RegionC's saving rides its index: 5e-15 measured
    su, iu = pool_trace(mm, (r, t) -> 1.01^(t - 1), :keynesian)
    @test maximum(abs, su .- 1) <= 1e-14 && maximum(abs, iu .- 1) <= 1e-14
    # unequal paths: its income falls 0.25% behind its index and its consumption runs 0.3% ahead
    sf, _ = pool_trace(mm, fu, :fixed)
    @test 0.92 < sf[2] < 0.93 && sf[4] < sf[3] < sf[2]
    # the keynesian scale is last period's realised saving over its path: 2.2e-16 measured
    sk, ik = pool_trace(mm, fu, :keynesian)
    @test abs(sk[2] - sf[2]) <= 1e-13
    @test maximum(abs, ik[2:4] .- sk[1:3]) <= 1e-15
    # and lower investment lowers RegionC's income, so its saving falls faster than with it fixed
    @test sk[3] < sf[3] && sk[4] < 0
end

@testset "a pool of every region, live with a negative member, on a constructed table" begin
    fx = fixture_with("example_small",
                      md -> (md["savings_rate_RegionB"] = "0.2"; md["savings_rate_RoW"] = "0.002"))
    d = test_warns(() -> load_data(fx; savings_source = :data),
        r"^the consumer-tax take of RoW is scaled up from a partial base by 6\.37$",
        r"^savings_source = :data: no observed rate for RegionA; using the inferred rate$";
        allow = LOAD_NOTES)
    mm = build(d, ruleopts(baseline_scale = true))
    b = _pool_saving0(d, mm.opts)
    @test b[1] < 0 < sum(b) && b[2] > 0 && b[3] > 0
    fr(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
    dc = _start_run(mm, dynoff(n_periods = 2, investment_closure = :keynesian, pool_members = :all,
                               scale = fr, scale_pop = fr, lref = fr, kref = fr))
    _period!(dc, 1)
    _period!(dc, 2)
    # the pool's saving on its members' paths: 0.981, outside its members' indices 1.01 and 1.03
    x = first(_pool_index(dc))
    @test x ≈ 1 + sum(b .* (fr.(d.regions, 2) .- 1)) / sum(b) rtol = 1e-14
    @test x < 1.01
    # so the period replicates: 7.7e-15 measured, where an index within that range is 2.9% off
    @test abs(dc.inv_scale[1] - 1) <= 1e-14
    # RegionA's index outgrows the pool's positive saving by period 3, and the run is refused
    fa(r, t) = (r == "RegionA" ? 1.5 : 1.0)^(t - 1)
    reset_model!(mm)
    @test_throws(
        r"^period 3: the keynesian pool's benchmark saving on its members' scale indices is -[\d.e+]+, so the pool has no base; set pool_members = :positive or investment_pool = :regional$",
        run_dynamics(mm, dynoff(n_periods = 3, investment_closure = :keynesian,
                                pool_members = :all, scale = fa, scale_pop = fa, lref = fa,
                                kref = fa)))
end

@testset "the keynesian pool's loop under the household rule: its root, refused from one" begin
    ds = load_data(datadir("example_small"))
    # RegionB alone saves, 31,860 against national investment of 2.46e7: a root of 14.27
    for (o, x) in (((;), 14.27), ((public_agents = :regional, investment_pool = :regional), 4.11))
        mm = build(ds, ruleopts(; o...))
        m = try
            run_dynamics(mm, dynoff(n_periods = 3, investment_closure = :keynesian))
        catch e
            e isa Refusal || rethrow()
            match(POOL_ROOT_REFUSAL, e.msg)
        end
        @test m isa RegexMatch && abs(parse(Float64, m[1]) - x) <= 0.01
        # as fast as a saving displaced in runs of its own grows: measured 14.268 and 4.106
        g = test_warns(() -> pool_growth(mm, dynoff(n_periods = 3, investment_closure = :keynesian),
                                         6; δ = 1e-8); allow = (r"^no positive benchmark saving",))
        @test abs(g - x) <= 0.01
    end
    # run knowingly: one warning, a 1% departure doubling in log 2 / log 14.27 periods
    mm = build(ds, ruleopts())
    kw(u) = dynoff(n_periods = 3, investment_closure = :keynesian, unstable_pool = u)
    dead = r"^no positive benchmark saving in .+, left out of the keynesian pool"
    test_warns(() -> run_dynamics(mm, kw(:warn)), POOL_ROOT_WARN; allow = (dead,))
    @test_logs (:warn, dead) match_mode = :any (:warn, Regex(POOL_ROOT_LOOP * "a 1% departure \
        doubles in 0\\.261 periods")) (reset_model!(mm); run_dynamics(mm, kw(:warn)))
    reset_model!(mm)
    @test_throws "unstable_pool" run_dynamics(mm, kw(:nope))
    # a pool that saves more of the investment it sets: the root under one, and the run's
    bo = test_warns(() -> load_data(datadir("big_open"); profit_income = :accounts);
                    allow = ACCOUNT_NOTES)
    mb = build(bo, ruleopts(baseline_scale = true))
    for (dk, x) in (((;), 0.6446), ((closure = :frozen,), 0.6446),
                    ((investment_adj_speed = 0.5, investment_savings_ema = 0.5), 0.8150))
        dy = dynoff(; n_periods = 30, investment_closure = :keynesian, dk...)
        pr = _pool_root(mb, dy)
        @test abs(pr.root - x) <= 1e-3 && pr.err < 1e-3
        # a productivity impulse: investment departs and dies at the measured root
        r0 = run_dynamics(deepcopy(mb), dy)
        r1 = run_dynamics(deepcopy(mb), _with(dy; phil = (s, t) -> t == 2 ? 1.0001 : 1.0))
        dv = r1.agg.investment ./ r0.agg.investment .- 1
        # measured: 1.5e-4 apart, the probe's horizon against the run's
        @test abs(first(_pencil_roots([dv[3:30]])) - pr.root) <= 1e-3
    end
    # under the raw lag the stable loop holds its own cut, which the law bounds
    c = check_growth(mb, dynoff(n_periods = 5, investment_closure = :keynesian,
                                scale_lags = :raw))
    @test c.ok === true && c.laws_verified === true
    # the scarred rule's raw cut is saving the pool reinvests, so that triple is refused
    @test_throws(r"^scale_lags = :raw has the scarred rule read last period's income unscaled",
                 run_dynamics(mb, dynoff(n_periods = 3, investment_closure = :keynesian,
                                         scale_lags = :raw, closure = :scarred)))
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
    # the ratio is scale-free, both sides being rescaled at load (at a scale that folds no cell)
    @test ownership_matrix(load_data(fx; scale = 10), data) ≈ W
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional,
                               capital_ownership = :data))
    res = run_dynamics(mm, dynoff(n_periods = 1, report_detail = :extended))
    @test maximum(abs.(res.sectoral.output .- 1)) < 1e-8
    # national income adds what the region receives less what it pays, off the raw flows
    flows = [r == x ? 0.0 : s(r, x) * kd[x] for r in 1:R, x in 1:R]
    @test isapprox(res.regional.gni .- res.regional.gdp,
                   vec(sum(flows, dims = 2)) .- vec(sum(flows, dims = 1)); rtol = 1e-8)
    gone = fixture_with("example_big",
                        md -> (inject!(md); delete!(md, "own_flows_RegionB_RegionA")))
    @test_throws r"RegionB from RegionA carries none" ownership_matrix(load_data(gone), data)
    big = fixture_with("example_big", md -> (inject!(md);
        md["own_flows_RegionB_RegionA"] = repr(1.2 * kd[ri("RegionA")])))
    @test_throws r"paid out by RegionA" ownership_matrix(load_data(big), data)
    neg = fixture_with("example_big",
                       md -> (inject!(md); md["own_flows_RegionB_RegionA"] = repr(-1.0)))
    @test_throws r"RegionB from RegionA is negative" ownership_matrix(load_data(neg), data)
    self = fixture_with("example_big",
                        md -> (inject!(md); md["own_flows_RegionB_RegionB"] = repr(1.0)))
    @test_throws r"from itself" load_data(self)
    @test_throws r"has none" ownership_matrix(_with(d; kd0 = zeros(length(d.kd0))), data)
    # the shipped fixture carries the flows; RegionC pays out over half via resident holding firms
    Wd = @test_logs((:warn, r"^more than half the capital income of RegionC accrues abroad$"),
                    ownership_matrix(d0, data))
    @test all(0 < Wd[r, r] < 1 for r in 1:R)
    @test all(Wd[ri(r), ri(r)] > 0.5 for r in ("RegionB", "RegionA")) &&
          Wd[ri("RoW"), ri("RoW")] > 0.9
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
    @test_throws(
        r"^accounts_foreign = :net nets the profit share that corporate_account = :accounts replaces in RegionB, RegionA, RegionC; load the data with accounts_foreign = :gross$",
        ownership_matrix(dy, oyc))
    chz = fixture_with("example_big", md -> md["corp_gross_os_RegionC"] = repr(1e9))
    @test_throws r":yield, or load the data with portfolio_income = :bilateral$" ownership_matrix(
        test_warns(() -> load_data(chz; profit_income = :accounts, accounts_foreign = :net,
                                   portfolio_income = :yield),
                   r"^the corporate and household gross operating surplus of RegionC exceed the total$",
                   allow = ACCOUNT_NOTES), oyc)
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
    @test_throws(Refusal("unknown portfolio_income :nope; pick from :auto, :bilateral, :yield"),
                 ln(portfolio_income = :nope))
end

@testset "the corporate account splits capital income from the accounts" begin
    d = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts)
    R = length(d.regions); ri(n) = findfirst(==(n), d.regions)
    oc = ModelOptions(corporate_account = :accounts)
    cr = @test_logs((:warn, r"^corporate_account = :accounts: no corporate surplus for RoW;"),
                    (:warn,
                     r"^corporate_account = :accounts: a corporate item is missing for RegionC;"),
                    corporate_rates(d, oc))
    kap = Dict("RegionB" => 0.4880886194820622, "RegionA" => 0.6305911133495987,
               "RegionC" => 0.6806496034949427)
    sct = Dict("RegionB" => 0.6947966265701584, "RegionA" => 0.5234810498167115,
               "RegionC" => 0.5231271539996373)
    tct = Dict("RegionB" => 0.1950526337158028, "RegionA" => 0.1269586558429300, "RegionC" => 0.0)
    psi = Dict("RegionB" => 0.44615245730365405, "RegionA" => 0.517904775609788,
               "RegionC" => 0.5665226269053611)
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
    for r in ("RegionA", "RegionB")   # the level base reproduces the published flows
        i = ri(r); kd = sum(d.kd0[sectors_in(d, i)])
        @test cl.kappa[i] * cl.tc[i] * kd ≈ g("corp_income_tax", r)
        @test cl.kappa[i] * cl.sc[i] * kd ≈ g("corp_gross_saving", r)
    end
    conduit = fixture_with("example_big", md -> md["corp_dist_received_RegionB"] = repr(1e9))
    dcd = load_data(conduit; consumption_prices = :basic, profit_income = :accounts)
    cc = test_warns(() -> corporate_rates(dcd, on),
                    r"^corporate_account = :accounts: the corporate margins leave the surplus for RegionB, truncated: RegionB distributions -[\d.e]+ to 0\.0$",
                    allow = (r"^corporate_account = :accounts: no corporate surplus for RoW;",
                             r"^corporate_account = :accounts: a corporate item is missing for RegionC;"))
    @test cc.pay[ri("RegionB")] == 0 && cc.sc[ri("RegionB")] ≈ 1 - cc.tc[ri("RegionB")]
    # every share the surplus cannot hold is named with its size: tax, saving, profit share
    gs(r) = g("corp_gross_os", r)
    held = fixture_with("example_big", md -> begin
        md["corp_income_tax_RegionA"] = repr(-0.1 * gs("RegionA"))
        md["corp_gross_saving_RegionA"] = repr(-0.2 * gs("RegionA"))
        md["corp_income_tax_RegionB"] = repr(1.5 * gs("RegionB"))
        md["hh_gross_os_RegionB"] = repr(3 * g("tot_gross_os", "RegionB"))
    end)
    dh = test_warns(() -> load_data(held; consumption_prices = :basic, profit_income = :accounts),
                    r"^the corporate and household gross operating surplus of RegionB exceed the total$",
                    r"^profit_income = :accounts: the accounts term of RegionB is [\d.]+, truncated$",
                    allow = ACCOUNT_NOTES)
    ch = test_warns(() -> corporate_rates(dh, oc),
                    Regex("^corporate_account = :accounts: the corporate margins leave the " *
                          "surplus for RegionB, RegionA, truncated: RegionB tax 1\\.5 to 1\\.0; " *
                          "RegionB saving [\\d.]+ to 0\\.0; RegionB household profit share " *
                          "[\\d.]+ to 1\\.0; RegionA tax -0\\.1 to 0\\.0; RegionA saving " *
                          "-0\\.2 to 0\\.0\$"),
                    allow = (r"^corporate_account = :accounts: no corporate surplus for RoW;",
                             r"^corporate_account = :accounts: a corporate item is missing for RegionC;"))
    @test ch.tc[ri("RegionA")] == 0 && ch.sc[ri("RegionA")] == 0 && ch.pay[ri("RegionA")] == 1
    @test ch.tc[ri("RegionB")] == 1 && ch.sc[ri("RegionB")] == 0
    @test corporate_share(dh, oc, ch)[ri("RegionB")] == 1
    # a table no share of which is held logs nothing past its own gaps
    @test_logs((:warn, r"^corporate_account = :accounts: no corporate surplus for RoW;"),
               (:warn, r"^corporate_account = :accounts: a corporate item is missing for RegionC;"),
               corporate_rates(d, oc))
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
    @test dw.bhi_r[i] - dw.wedge_r[i] ≈ sum(d.l0[sectors_in(d, i)]) +
          psi["RegionB"] * kd("RegionB") + 0.2 * psi["RegionA"] * kd("RegionA")
    @test _saving0(dw) ≈ _saving0(_carve_ownership(d, W, :recalibrate)) .-
          corporate_flows(d, ow).tax
    orr = ModelOptions(corporate_account = :accounts, capital_ownership = W,
                       corporate_tax_basis = :residence)
    fr_ = corporate_flows(d, orr)
    @test fr_.tax[i] ≈ tct["RegionB"] * (kap["RegionB"] * kd("RegionB") +
                                         0.2 * kap["RegionA"] * kd("RegionA"))
    dr = _carve_corporate(d, W, orr, corporate_rates(d, orr), fr_, :wedge)
    @test dr.bhi_r[i] - dr.wedge_r[i] ≈ sum(d.l0[sectors_in(d, i)]) +
          (psi["RegionB"] + kap["RegionB"] * tct["RegionB"]) * kd("RegionB") +
          0.2 * (psi["RegionA"] + kap["RegionA"] * tct["RegionA"]) * kd("RegionA") - fr_.tax[i]
    bare = fixture_with("example_big", md -> foreach(r -> foreach(k -> delete!(md, "$(k)_$r"),
                                                                ACCOUNT_ITEMS),
                                                     ("RegionB", "RegionA", "RegionC")))
    big = fixture_with("example_big", md -> md["corp_gross_os_RegionC"] = repr(1e9))
    dbg = test_warns(() -> load_data(big; consumption_prices = :basic, profit_income = :accounts),
                     r"^the corporate and household gross operating surplus of RegionC exceed the total$",
                     allow = ACCOUNT_NOTES)
    co = test_warns(() -> corporate_rates(dbg, ol),
                    r"^corporate_account = :accounts_level: the corporate surplus exceeds the base for RegionC;",
                    allow = (
                        r"^corporate_account = :accounts_level: no corporate surplus for RoW;",))
    @test co.kappa[ri("RegionC")] == 0
    dn = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts,
                   accounts_foreign = :net)
    @test Set(findall(>(0), dn.accounts_net_r)) == Set(ri.(("RegionB", "RegionA", "RegionC")))
    fn = corporate_flows(dn, oc)
    netted =
        r"^accounts_foreign = :net nets the profit share that corporate_account = :accounts replaces in RegionB, RegionA, RegionC; load the data with accounts_foreign = :gross$"
    @test_throws netted _carve_corporate(dn, Id, oc, cr, fn, :recalibrate)
    @test_throws netted build(dn, oc)
    @test_throws netted _carve_corporate(dn, W, ow, cr, corporate_flows(dn, ow), :wedge)
    dns = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts,
                    accounts_foreign = :net, savings_source = :data)
    @test_throws netted _carve_corporate(dns, Id, oc, cr, corporate_flows(dns, oc), :wedge)
    dnw = _carve_corporate(dn, Id, oc, cr, fn, :wedge)
    dgw = _carve_corporate(d, Id, oc, cr, f, :wedge)
    for r in ("RegionB", "RegionA", "RegionC")   # the held incomes differ by what tops the floor
        i = ri(r); p = dn.bhi_r[i] - dn.wedge_r[i]; fl = rule_floor(dn, i)
        @test dnw.bhi_r[i] == dn.bhi_r[i] && dnw.pish_r[i] == dgw.pish_r[i]
        @test isapprox(dgw.bhi_r[i] - dnw.bhi_r[i],
                       max(p + dn.accounts_net_r[i], fl) - max(p, fl); atol = 1e-9 * dn.bhi_r[i])
    end
    outn = fixture_with("example_big", md -> foreach(k -> startswith(k, "own_flows") &&
        (md[k] = repr(k == "own_flows_RegionB_RegionA" ? -1e3 : 0.0)), collect(keys(md))))
    dng = load_data(outn; consumption_prices = :basic, profit_income = :accounts,
                    accounts_foreign = :net)
    @test findall(!iszero, dng.accounts_net_r) == [ri("RegionB")] &&
          dng.accounts_net_r[ri("RegionB")] < 0
    @test dng.accounts_net_r[ri("RegionB")] ≈
          (d.pish_r[ri("RegionB")] - dng.pish_r[ri("RegionB")]) * kd("RegionB")
    @test_throws(
        r"^accounts_foreign = :net nets the profit share that corporate_account = :accounts replaces in RegionB; load the data with accounts_foreign = :gross$",
        _carve_corporate(dng, Id, oc, cr, corporate_flows(dng, oc), :recalibrate))
    dbn = test_warns(() -> load_data(big; consumption_prices = :basic, profit_income = :accounts,
                                     accounts_foreign = :net),
                     r"^the corporate and household gross operating surplus of RegionC exceed the total$",
                     allow = ACCOUNT_NOTES)
    cb = corporate_rates(dbn, oc)
    dbc = _carve_corporate(dbn, Id, oc, cb, corporate_flows(dbn, oc), :recalibrate)
    @test cb.kappa[ri("RegionC")] == 0 && dbc.pish_r[ri("RegionC")] == dbn.pish_r[ri("RegionC")]
    @test_throws "sector accounts" corporate_rates(load_data(bare; consumption_prices = :basic), oc)
    @test_throws Refusal corporate_rates(d, ModelOptions(corporate_account = :nope))
    @test_throws Refusal corporate_rates(d, ModelOptions(corporate_account = :accounts,
                                                                corporate_distribution = :received))
end

@testset "the household surplus holds its mixed income" begin
    _, sc = read_fixture(datadir("example_big"))
    gov = Dict("RegionB" => 108566, "RegionA" => 109973, "RegionC" => 24453)
    for (r, g) in gov
        at(k) = sc["$(k)_$r"]
        @test at("tot_gross_os") - at("corp_gross_os") - at("hh_gross_os") == g
        @test g - at("hh_mixed_income") < 0
        @test at("hh_mixed_income") <= at("hh_gross_os")
    end
    lg, _ = Test.collect_test_logs(() -> load_data(datadir("example_big");
                                                   consumption_prices = :basic))
    @test !any(l -> occursin("gross operating surplus", string(l.message)), lg)
    check_logs(lg; allow = LOAD_NOTES)
    da = load_data(datadir("example_big"); consumption_prices = :basic, profit_income = :accounts)
    mx = fixture_with("example_big", md -> md["hh_mixed_income_RegionB"] = repr(4e5))
    dm = test_warns(() -> load_data(mx; consumption_prices = :basic, profit_income = :accounts),
                    r"^the household mixed income of RegionB exceeds its gross operating surplus";
                    allow = ACCOUNT_NOTES)
    @test dm.pish_r == da.pish_r
    ov = fixture_with("example_big", md -> md["corp_gross_os_RegionA"] = repr(1.1e6))
    test_warns(() -> load_data(ov; consumption_prices = :basic),
               r"^the corporate and household gross operating surplus of RegionA exceed the total$";
               allow = LOAD_NOTES)
end

@testset "a table whose labour holds self-employed pay" begin
    dd = datadir("example_big")
    _, sc = read_fixture(dd)
    d0 = load_data(dd)
    dx = load_data(dd; self_employed_labour = :excluded, accounts_check = :warn)
    @test all(f -> isequal(getfield(dx, f), getfield(d0, f)), fieldnames(MacroData))
    ri(r) = findfirst(==(r), d0.regions)
    ih, im, it, ic, ig, icc =
        (findfirst(==(k), ACCOUNT_ITEMS) for k in (:hh_gross_os, :hh_mixed_income, :tot_gross_os,
                                                   :tot_comp, :corp_gross_os, :corp_cfc))
    acc = ("RegionB", "RegionA", "RegionC")
    raw(k, r) = sc["$(k)_$r"]
    mi(r) = raw("hh_mixed_income", r)
    gollin = Dict(r => raw("tot_comp", r) /
                       (raw("tot_comp", r) + raw("tot_gross_os", r) - mi(r)) for r in acc)
    for (r, l) in ("RegionB" => 0.6397, "RegionA" => 0.6333, "RegionC" => 0.6554)
        @test gollin[r] ≈ l atol = 1e-4
    end
    given = Dict("RegionB" => 0.2, "RegionA" => 0.4, "RegionC" => 1.0)
    zero_gap = (:info,
                r"^tax_shed = :accounts: neither table factor exceeds the accounts in RegionC;")
    cases = ((0.5, Dict(r => 0.5 for r in acc), ()),
             ([get(given, r, 0.0) for r in d0.regions], given, (zero_gap,)),
             (:proportional, gollin, (zero_gap,)))
    rest = setdiff(eachindex(ACCOUNT_ITEMS), (ih, im, it, ic))
    same =
        r"^self_employed_labour: the household surplus of RegionC equals its mixed income.*moves dwellings surplus"
    for (s, lam, zg) in cases
        a0 = d0.accounts_r
        a = test_warns(() -> load_data(dd; self_employed_labour = s), same, zg...;
                       allow = LOAD_NOTES, min_level = Test.Logging.Info).accounts_r
        for r in acc
            i = ri(r); m = lam[r] * mi(r)
            @test a[i, ih] ≈ a0[i, ih] - m && a[i, it] ≈ a0[i, it] - m
            @test a[i, ic] ≈ a0[i, ic] + m && a[i, im] ≈ a0[i, im] - m
            @test a[i, ic] + a[i, it] ≈ a0[i, ic] + a0[i, it]
            @test a[i, it] - a[i, ig] - a[i, ih] ≈ a0[i, it] - a0[i, ig] - a0[i, ih]
            @test a[i, ih] - a[i, im] ≈ a0[i, ih] - a0[i, im]
        end
        @test all(isnan, a[ri("RoW"), :]) && isequal(a[:, rest], a0[:, rest])
    end
    # each read of the surplus sees it net of the declared labour, at a half share
    ld(; kw...) = load_data(dd; consumption_prices = :basic, kw...)
    hh(r) = raw("hh_gross_os", r) - 0.5 * mi(r)
    tot(r) = raw("tot_gross_os", r) - 0.5 * mi(r)
    kd(d, r) = sum(d.kd0[sectors_in(d, ri(r))])
    pa0 = test_warns(() -> ld(profit_income = :accounts),
                     r"^profit_income = :accounts: no usable sector accounts for RoW;";
                     allow = LOAD_NOTES)
    pa = ld(profit_income = :accounts, self_employed_labour = 0.5)
    pl = ld(profit_income = :accounts_level, self_employed_labour = 0.5)
    for r in acc
        i = ri(r)
        @test pa.pish_r[i] ≈ (hh(r) + raw("hh_dist_received", r)) / tot(r)
        @test pa.pish_r[i] < pa0.pish_r[i]
        @test pl.pish_r[i] ≈ min(hh(r) + raw("hh_dist_received", r), kd(pl, r)) / kd(pl, r)
    end
    @test pa.pish_r[ri("RoW")] == pa0.pish_r[ri("RoW")]
    fs = ld(factor_split = :accounts, self_employed_labour = 0.5)
    for r in acc
        J = sectors_in(fs, ri(r))
        c, t = raw("tot_comp", r), raw("tot_gross_os", r)
        @test sum(fs.l0[J]) / (sum(fs.l0[J]) + sum(fs.kd0[J])) ≈ (c + 0.5 * mi(r)) / (c + t)
    end
    oa = ModelOptions(corporate_account = :accounts, corporate_saving = :enterprise,
                      corporate_cfc_basis = :surplus)
    ol = ModelOptions(corporate_account = :accounts_level)
    swallow(f, pats...) = test_warns(f, pats...)
    nocorp(a) = (Regex("^corporate_account = :$a: no corporate surplus for RoW;"),
                 Regex("^corporate_account = :$a: a corporate item is missing for RegionC;"))
    ca, ca0 = (swallow(() -> corporate_rates(p, oa), nocorp(:accounts)...) for p in (pa, pa0))
    cl, cl0 = (swallow(() -> corporate_rates(p, ol), nocorp(:accounts_level)...) for p in (pa, pa0))
    ps, ps0 = corporate_share(pa, ol, cl), corporate_share(pa0, ol, cl0)
    fe = swallow(() -> _cfc_apart(pa, oa, ca, :rental),
                 r"^the corporate capital consumption of [^;]+ sets the depreciation fund outside the table's capital consumption, truncated$")
    fe0 = swallow(() -> _cfc_apart(pa0, oa, ca0, :rental))
    kt = swallow(() -> capital_tax_rates(pa, ModelOptions(capital_tax = :accounts)),
                 r"^capital_tax = :accounts: no corporate income tax for [^;]+, untaxed$")
    for r in acc
        i = ri(r)
        @test ca.kappa[i] ≈ raw("corp_gross_os", r) / tot(r) && ca.kappa[i] > ca0.kappa[i]
        @test cl.kappa[i] == cl0.kappa[i] && ps[i] ≈ ps0[i] - 0.5 * mi(r) / kd(pa, r)
        @test fe[i] ≈ clamp(1 - pa.accounts_r[i, icc] / (tot(r) * _cfcsh(pa, i)), 0.0, 1.0)
        @test r == "RegionC" || kt[i] ≈ raw("corp_income_tax", r) / tot(r)
    end
    @test fe != fe0
    dsh = load_data(dd; self_employed_labour = 0.5)
    @test dsh.l0 == test_warns(() -> load_data(dd; self_employed_labour = 0.5,
                                               tax_shed = :accounts),
                               r"^tax_shed = :accounts: no total-economy accounts for RoW, so ";
                               allow = (LOAD_NOTES..., same)).l0
    @test dsh.l0 .+ dsh.kd0 ≈ d0.l0 .+ d0.kd0
    lab(d, r) = sum(d.l0[sectors_in(d, ri(r))])
    @test all(r -> lab(dsh, r) >= lab(d0, r), acc) && lab(dsh, "RegionB") > lab(d0, "RegionB")
    J = sectors_in(d0, ri("RoW"))
    @test dsh.l0[J] == d0.l0[J] && dsh.kd0[J] == d0.kd0[J]
    @test ld(self_employed_labour = 0.5).l0 == ld().l0
    fs0 = test_warns(() -> ld(factor_split = :accounts),
                     r"^factor_split = :accounts: no total-economy accounts for RoW;",
                     r"^production income is below the consumption floor in RegionB, RoW, so";
                     allow = LOAD_NOTES)
    otk(; kw...) = ModelOptions(; tax_incidence = :source_region, benefit_share = 0.0, kw...)
    npay = r"^payroll_tax = :data: no observed rate for RoW; using zero$"
    ninc = r"^income_tax = :data: no observed rate for RoW; using zero$"
    nben = r"^benefit_share = :data: no observed benefits for RoW; using zero$"
    pay(d) = swallow(() -> public_budgets(d, otk(payroll_tax = :none)).gdef .-
                           public_budgets(d, otk(payroll_tax = :data)).gdef, npay)
    oi = ModelOptions(income_tax = :data, income_tax_scaling = :wage_bill, benefit_share = 0.0)
    ob = ModelOptions(income_tax = :none, payroll_tax = :data, benefit_share = :data)
    tk(d, o, pats...) = swallow(() -> fiscal_transfer0(d, o), pats...)
    py, py0 = pay(fs), pay(fs0)
    ti, ti0 = tk(fs, oi, ninc), tk(fs0, oi, ninc)
    tb, tb0 = tk(fs, ob, npay, nben), tk(fs0, ob, npay, nben)
    for r in acc
        i = ri(r); J = sectors_in(fs, i)
        dl = 0.5 * mi(r) / (raw("tot_comp", r) + raw("tot_gross_os", r)) *
             (sum(fs0.l0[J]) + sum(fs0.kd0[J]))
        @test lab(fs, r) - lab(fs0, r) ≈ dl rtol = 1e-9
        @test py[i] - py0[i] ≈ raw("payroll_tax_rate", r) * dl rtol = 1e-7
        @test ti[i] - ti0[i] ≈ raw("income_tax_take_rate", r) * dl rtol = 1e-7
        @test tb0[i] - tb[i] ≈ raw("benefit_rate", r) * dl rtol = 1e-7
    end
    o = ri("RoW")
    @test py[o] == py0[o] && ti[o] == ti0[o] && tb[o] == tb0[o]
    # regions without household accounts are left alone, and refused where given a share
    noa = fixture_with("example_big",
                       md -> foreach(k -> delete!(md, "$(k)_RegionA"), ACCOUNT_ITEMS))
    dn = load_data(noa; self_employed_labour = :proportional)
    @test all(isnan, dn.accounts_r[ri("RegionA"), :])
    @test dn.accounts_r[ri("RegionB"), ih] ≈
          raw("hh_gross_os", "RegionB") - gollin["RegionB"] * mi("RegionB")
    nomi = fixture_with("example_big", md -> delete!(md, "hh_mixed_income_RegionB"))
    @test_throws(
        r"^self_employed_labour needs the household surplus and mixed income, absent from this dataset for RegionB; give NaN there to leave its accounts as exported$",
        load_data(nomi; self_employed_labour = fill(0.5, 4)))
    two = fixture_with("example_big", md -> foreach(k -> k in (:tot_gross_os, :tot_comp) ||
                                             delete!(md, "$(k)_RegionA"), ACCOUNT_ITEMS))
    t0 = load_data(two)
    skip =
        r"^self_employed_labour: the household surplus or mixed income of RegionA is absent.*as exported, so its compensation stays employees only"
    th = test_warns(() -> load_data(two; self_employed_labour = 0.5), skip;
                    allow = (LOAD_NOTES..., same))
    tv = load_data(two; self_employed_labour = [r == "RegionA" ? NaN : 0.5 for r in t0.regions])
    tz = load_data(two; self_employed_labour = [r == "RegionA" ? 0.0 : 0.5 for r in t0.regions])
    for t in (th, tv, tz)
        @test isequal(t.accounts_r[ri("RegionA"), :], t0.accounts_r[ri("RegionA"), :])
        @test t.accounts_r[ri("RegionB"), ic] ≈
              t0.accounts_r[ri("RegionB"), ic] + 0.5 * mi("RegionB")
    end
    eq = fixture_with("example_big",
                      md -> md["hh_mixed_income_RegionB"] = repr(raw("hh_gross_os", "RegionB") *
                                                                 (1 + 1e-9)))
    de = test_warns(() -> load_data(eq; self_employed_labour = 1.0),
                    r"^self_employed_labour: the household surplus of RegionB, RegionC equals its mixed",
                    zero_gap; allow = LOAD_NOTES, min_level = Test.Logging.Info)
    @test de.accounts_r[ri("RegionB"), ih] == 0.0
    mx = fixture_with("example_big", md -> md["hh_mixed_income_RegionB"] = repr(4e5))
    @test_throws "mixed income of RegionB exceeds that surplus" swallow(() -> load_data(mx;
        self_employed_labour = 0.5))
    ng = fixture_with("example_big", md -> md["hh_mixed_income_RegionB"] = repr(-1000.0))
    @test_throws "mixed income of RegionB is negative; check the export" load_data(ng;
        self_employed_labour = 0.5)
    low = fixture_with("example_big", md -> md["tot_gross_os_RegionB"] = repr(1.0))
    @test_throws r"outside \[0, 1\] in RegionB$" swallow(() -> load_data(low;
        self_employed_labour = :proportional))
    @test_throws "drop it" load_data(datadir("example_small"); self_employed_labour = 0.5)
    @test_throws "must lie in [0, 1]" load_data(dd; self_employed_labour = 1.5)
    @test_throws "must lie in [0, 1]" load_data(dd; self_employed_labour = NaN)
    @test_throws "must lie in [0, 1]" load_data(dd; self_employed_labour = [0.5, 1.5, 0.5, 0.5])
    @test_throws "has one share per region, 4, got 2" load_data(dd;
        self_employed_labour = [0.5, 0.5])
    @test_throws "not a flag" load_data(dd; self_employed_labour = true)
    @test_throws TypeError load_data(dd; self_employed_labour = [:proportional])
    @test_throws unknown_value(:self_employed_labour, :nope) load_data(dd;
        self_employed_labour = :nope)
end

@testset "broken surplus accounts warn, or refuse on request" begin
    dd = datadir("example_big")
    d0 = load_data(dd)
    dr = load_data(dd; accounts_check = :refuse)
    @test all(f -> isequal(getfield(dr, f), getfield(d0, f)), fieldnames(MacroData))
    noa = fixture_with("example_big",
                       md -> foreach(k -> delete!(md, "$(k)_RegionA"), ACCOUNT_ITEMS))
    @test load_data(noa; accounts_check = :refuse) isa MacroData
    big = fixture_with("example_big", md -> md["tot_gross_os_RegionB"] = repr(1.0))
    test_warns(() -> load_data(big),
               r"^the corporate and household gross operating surplus of RegionB exceed the total$";
               allow = LOAD_NOTES)
    @test_throws "accounts_check = :refuse: the corporate and household gross operating surplus \
        of RegionB exceed the total" load_data(big; accounts_check = :refuse)
    mx = fixture_with("example_big", md -> md["hh_mixed_income_RegionB"] = repr(4e5))
    @test_throws "accounts_check = :refuse: the household mixed income of RegionB" load_data(mx;
        accounts_check = :refuse)
    @test_throws unknown_value(:accounts_check, :nope) load_data(dd; accounts_check = :nope)
end

@testset "the purchasers'-price flag is read by its value" begin
    ds = datadir("example_small")
    off = fixture_with("example_small", md -> md["purchasers_prices"] = "0")
    db = test_warns(() -> load_data(off),
                    r"^consumption_prices = :auto: this dataset does not declare its household column",
                    allow = LOAD_NOTES)
    dbb = load_data(ds; consumption_prices = :basic)
    @test all(f -> isequal(getfield(db, f), getfield(dbb, f)), fieldnames(MacroData))
    @test_throws "purchasers' prices" load_data(off; consumption_prices = :purchasers)
    two = fixture_with("example_small", md -> md["purchasers_prices"] = "2")
    @test_throws "flag is 2.0" load_data(two)
    @test load_data(ds; scale = 1000.0, consumption_prices = :purchasers) isa MacroData
end
