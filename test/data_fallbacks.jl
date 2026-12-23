@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# loads and builds whose own notices are not under test
df_load(dd; kw...) = test_warns(() -> load_data(dd; kw...); allow = ACCOUNT_NOTES)
df_build(d, o) = test_warns(() -> build(d, o); allow = AUTO_EMISSIONS)
df_drop(name, cols) = fixture_with(name, md -> nothing;
                                   frame! = df -> select!(df, Not(filter(c -> c in names(df),
                                                                       cols))))
const DF_SMALL = df_load(datadir("example_small"))
const DF_BIG = df_load(datadir("example_big"))
# a whole message, or its start, matched literally
df_esc(s) = replace(s, r"[\\^$.|?*+()\[\]{}]" => s"\\\0")
df_rx(s) = Regex("^" * df_esc(s) * "\$")
df_pre(s) = Regex("^" * df_esc(s))
const DF_NOCFC_TEXT = "no cfc0 in this table: net product equals gross where capital \
    consumption reads it, and depreciation = :data, capital_base = :cfc and a depreciation fund \
    are unavailable; give cfc0 by sector"
const DF_NOCFC = (:info, df_rx(DF_NOCFC_TEXT))

@testset "what the data-driven :auto options become, and why" begin
    a = resolved(DF_BIG, ModelOptions()).auto
    @test a.benefit_share == (value = 0.0, unobserved = String[])
    @test a.armington_values == (value = :product, unobserved = String[], filled = String[])
    @test a.depreciation_fund == (value = :benchmark, unobserved = String[])
    @test a.tax_shed == (value = :accounts, unobserved = ["RoW"])
    @test a.consumption_prices.value === :purchasers
    s = resolved(DF_SMALL, ModelOptions()).auto
    @test s.armington_values == (value = :mean, unobserved = DF_SMALL.regions,
                                 filled = String[])
    @test s.tax_shed == (value = :proportional, unobserved = DF_SMALL.regions)
    @test DF_SMALL.loaded.tax_shed === :proportional && DF_BIG.loaded.tax_shed === :accounts
    # what a build sees is what the record says
    mm = df_build(DF_SMALL, ModelOptions())
    @test resolved(mm.d, mm.opts).auto == s
    @test mm.opts.armington_values === s.armington_values.value
    # a basic-price column sheds no consumption tax, and the record says so
    bb = df_load(datadir("example_big"); consumption_prices = :basic)
    @test bb.loaded.tax_shed === :none
    @test resolved(bb, ModelOptions()).auto.tax_shed == (value = :none, unobserved = String[])
    # a read-out reports what :auto becomes where the build refuses the options around it
    one = test_warns(() -> load_data(datadir("small_one_region"));
                     allow = (ACCOUNT_NOTES..., r"^consumer_tax = :auto: no per-region ",
                              r"^consumption_prices = :auto: this dataset does not declare "))
    two = ModelOptions(armington_nesting = :two_level, household_emissions = :consumption)
    @test resolved(one, two).auto.armington_values.value === :mean
    @test_throws df_pre("armington = :auto builds no origin nest where every base good has one \
        origin, as here, so armington_nesting = :two_level has none to split") build(one, two)
    # an explicit value is recorded as given
    @test df_load(datadir("example_big"); tax_shed = :proportional).loaded.tax_shed ===
          :proportional
    @test resolved(DF_BIG, ModelOptions(armington_values = :mean)).auto.armington_values.value ===
          :mean
    # benefits: every payroll-observed region carries its rate, so :auto reads them
    pay = ModelOptions(payroll_tax = :data)
    @test resolved(DF_BIG, pay).auto.benefit_share == (value = :data, unobserved = String[])
    # one such region without it turns the outlay off everywhere; :data keeps the others'
    nb = df_load(fixture_with("example_big", md -> delete!(md, "benefit_rate_RegionC")))
    @test resolved(nb, pay).auto.benefit_share == (value = 0.0, unobserved = ["RegionC"])
    @test benefit_shares(nb, pay) == zeros(4)
    keep = test_warns(() -> benefit_shares(nb, ModelOptions(payroll_tax = :data,
                                                            benefit_share = :data)),
                      r"^benefit_share = :data: no observed benefits for RegionC, RoW; using zero$";
                      allow = (r"^payroll_tax = :data: no observed rate for RoW; using zero$",))
    @test keep[findfirst(==("RegionC"), nb.regions)] == 0 && count(>(0), keep) == 2
    # a region without one origin elasticity sends every good to the pooled pair
    na = df_load(fixture_with("example_big", md -> nothing;
                              frame! = df -> df.arm_sigma_m_RegionC .= NaN))
    @test resolved(na, ModelOptions()).auto.armington_values ==
          (value = :mean, unobserved = ["RegionC"], filled = String[])
    # no capital consumption anywhere: no fund, and every region named
    nc = df_load(df_drop("example_big", ["cfc0"]))
    @test resolved(nc, ModelOptions()).auto.depreciation_fund ==
          (value = :none, unobserved = nc.regions)
    @test resolved(nc, ModelOptions(household = :rule)).auto.depreciation_fund ==
          (value = :none, unobserved = String[])
end

@testset "a missing datum under the option that reads it is said" begin
    # the per-region final-demand imports: a region without its key, a category without any
    fx = fixture_with("example_small", md -> (md["fd_imports_households_RegionA"] = "0.0";
                                               delete!(md, "fd_imports_households");
                                               delete!(md, "fd_imports_government")))
    test_warns(() -> load_data(fx),
               df_rx("fd_imports_households_<region> is absent for RegionB, RoW; their \
                   households purchases from outside the system are taken as zero, so give the \
                   key to count them"),
               df_rx("fd_imports_government is absent, by region and in total; government \
                   purchases from outside the system are taken as zero, so give the key to \
                   count them"); allow = LOAD_NOTES)
    # a world total of zero leaves nothing to place: RegionC alone carries its keys
    test_warns(() -> load_data(datadir("small_island"));
               allow = (LOAD_NOTES..., r"^the consumer-tax take of RoW, RegionC is scaled up "))
    # a region's consumer-tax take without its base is read as reported on all it spends
    nb = fixture_with("example_big", md -> delete!(md, "consumer_taxes_base_RegionB"))
    d = test_warns(() -> load_data(nb),
                   df_rx("consumer_tax = :regional: consumer_taxes_base_<region> is absent \
                       for RegionB, so their take is read as reported on their whole recorded \
                       consumption; give the base where a region reports in part");
                   allow = LOAD_NOTES)
    ib = findfirst(==("RegionB"), d.regions)
    @test d.ctax0[ib] ≈ read_fixture(nb)[2]["consumer_taxes_RegionB"] rtol = 1e-12
    # net operating surplus above capital income is cut to it
    hi = fixture_with("example_small", md -> nothing;
                      frame! = df -> df.net_os0[df.region .== "RegionB"] .*= 10)
    dn = test_warns(() -> load_data(hi; profit_income = :net_os),
                    df_pre("profit_income = :net_os: the net operating surplus of RegionB is ");
                    allow = LOAD_NOTES)
    @test dn.pish_r[findfirst(==("RegionB"), dn.regions)] == 1.0
    df_load(datadir("example_small"); profit_income = :net_os)
    # tier rates over a region without a tier wage bill
    sk = [0.05, 0.1, 0.2]
    nt = fixture_with("example_small", md -> nothing;
                      frame! = df -> foreach(t -> df[df.region .== "RegionB", "l0_$t"] .= 0.0,
                                             SKILLS))
    test_warns(() -> load_data(nt; savings_rate_by_skill = sk),
               df_rx("savings_rate_by_skill: no tier wage bill for RegionB, so their tiers' \
                   rates are averaged equally; give l0_<tier> there"); allow = LOAD_NOTES)
    df_load(nt; savings_rate_by_skill = fill(0.1, 3))
    df_load(datadir("example_small"); savings_rate_by_skill = sk)
    # the outside equity income a net reading of the accounts removes
    no = fixture_with("big_open", md -> delete!(md, "own_flows_in_RegionA"))
    test_warns(() -> load_data(no; profit_income = :accounts, accounts_foreign = :net),
               df_rx("accounts_foreign = :net: own_flows_in_<region> is absent for RegionA, so \
                   their equity income from outside the system is taken as zero; give the key to \
                   net it");
               allow = ACCOUNT_NOTES)
    df_load(datadir("big_open"); profit_income = :accounts, accounts_foreign = :net)
    df_load(datadir("example_big"); profit_income = :accounts, accounts_foreign = :net)
end

@testset "household and sector CO2 under a carbon price" begin
    # a table without household CO2 by row, so dropping a region's total leaves it consistent
    hx = fixture_with("small_open", md -> delete!(md, "co2_hh_RegionB"))
    dh = df_load(hx)
    @test dh.loaded.co2_hh_missing == ["RegionB"] && isempty(DF_BIG.loaded.co2_hh_missing)
    test_warns(() -> build(dh, ModelOptions(carbon = :tax, carbon_hh = true)),
               df_rx("carbon_hh: co2_hh_<region> is absent for RegionB, so their household \
                   direct emissions are taken as zero and go unpriced; give the key to price \
                   them"); allow = AUTO_EMISSIONS)
    df_build(dh, ModelOptions(carbon = :tax))
    df_build(DF_BIG, ModelOptions(carbon = :tax, carbon_hh = true))
    # a tax on a table without emissions prices nothing
    nx = df_load(df_drop("example_small", ["co2"]))
    @test all(iszero, nx.co2)
    @test_throws "carbon = :tax prices emissions, and this dataset carries no co2" build(nx,
        ModelOptions(carbon = :tax, household_emissions = :consumption))
    df_build(nx, ModelOptions())
    # the coverage threshold names the fuel accounts it dropped
    @test DF_BIG.loaded.fuel_thin == ["RegionC" => 0.0,
                                      "RoW" => read_fixture(datadir("example_big"))[2][
                                          "fuel_coverage_RoW"]]
    fuel = ModelOptions(carbon = :tax, carbon_levy = :fuel)
    test_warns(() -> build(DF_BIG, fuel),
               r"^carbon_levy = :fuel prices \S+ of benchmark emissions on the fuel legs;",
               (:info, df_rx("no fuel account for RegionC, RoW; those regions stay on the \
                   output basis; " * "load_data's fuel_coverage dropped the account of \
                   RegionC (0.0), RoW (0.081) as below its coverage threshold, and a lower \
                   one keeps it"));
               allow = (r"^carbon_levy = :fuel with production = ",),
               min_level = Test.Logging.Info)
    d0 = df_load(datadir("example_big"); fuel_coverage = 0.0)
    @test isempty(d0.loaded.fuel_thin)
end

@testset "a weighting without heads, a rate without capital consumption" begin
    groups = ["low" => ["low"], "upper" => ["med", "high"]]
    floors!(md) = merge!(md, Dict("unemployment_floor_low" => "0.02",
                                  "unemployment_floor_med" => "0.01",
                                  "unemployment_floor_high" => "0.005"))
    nh = fixture_with("example_big", floors!; frame! = df -> select!(df, Not(r"^emp_")))
    dg = df_load(nh; skill_groups = groups)
    @test dg.loaded.floor_weights == ["$r upper by the wage bill" for r in dg.regions]
    test_warns(() -> ur_floor_matrix(dg, ModelOptions(ur_floor = :data)),
               df_rx("ur_floor = :data: no heads in a skill group's tiers, so its members' \
                   differing floors are weighted otherwise: \
                   $(join(dg.loaded.floor_weights, ", ")); give emp_<tier> there"))
    ur_floor_matrix(dg, ModelOptions())
    dw = df_load(fixture_with("example_big", floors!); skill_groups = groups)
    @test isempty(dw.loaded.floor_weights)
    test_warns(() -> ur_floor_matrix(dw, ModelOptions(ur_floor = :data)))
    # a region without capital consumption: depreciation and net product read zero there
    zc = df_load(fixture_with("example_big", md -> nothing;
                              frame! = df -> df.cfc0[df.region .== "RegionC"] .= 0.0))
    mz = test_warns(() -> build(zc, ModelOptions()),
                    r"^depreciation_fund = :auto finds no cfc0 for RegionC, so no region saves ";
                    allow = AUTO_EMISSIONS)
    @test resolved(zc, mz.opts).auto.depreciation_fund == (value = :none,
                                                            unobserved = ["RegionC"])
    test_warns(() -> run_dynamics(mz, dynoff(n_periods = 1, depreciation = :data,
                                                 capital_base = :rental)),
               df_rx("depreciation = :data finds no cfc0 for RegionC, so their depreciation \
                   rate is zero; give the rates by region"))
    for (cc, acc) in ((:rental, true), (:replacement, false))
        test_warns(() -> run_dynamics(mz, dynoff(n_periods = 1, report_detail = :extended,
                                                 capital_consumption = cc,
                                                 capital_accum = acc)),
                   df_rx("capital_consumption = :$cc finds no cfc0 for RegionC, so net \
                       product there deducts nothing"))
    end
    # a table without it anywhere says so once, at load, and deducts nothing anywhere
    nc = test_warns(() -> load_data(df_drop("example_small", ["cfc0"])), DF_NOCFC;
                    allow = ACCOUNT_NOTES, min_level = Test.Logging.Info)
    @test nc.loaded.cfc0_absent && !DF_SMALL.loaded.cfc0_absent && !DF_BIG.loaded.cfc0_absent
    rn = test_warns(() -> run_dynamics(df_build(nc, ModelOptions()),
                                       dynoff(n_periods = 1, report_detail = :extended,
                                              capital_consumption = :rental)))
    @test rn.regional.net_product == rn.regional.gdp
end

@testset "origin elasticities filled where the data lack one" begin
    G = base_goods(DF_BIG)
    gi, ci = findfirst(==("g5"), G), findfirst(==("RegionC"), DF_BIG.regions)
    dn = df_load(fixture_with("example_big", md -> nothing;
                              frame! = df -> df.arm_sigma_m_RegionC[
                                  endswith.(String.(df.sector), ":g5")] .= NaN))
    ro(; o...) = resolve_options(dn, ModelOptions(; trade = :mrio, armington = :cell, o...))
    note = (:info, df_rx("armington_values = :filled: no origin elasticity for RegionC g5, so \
        they take the pooled pair; give arm_sigma_m_<region> for them"))
    of(f) = test_warns(f, note; min_level = Test.Logging.Info)
    rf = of(() -> ro(armington_values = :filled))
    # the others keep their own, the one without takes the pair :mean gives every good
    own = trues(size(dn.arm_sigma_m))
    own[gi, ci] = false
    @test rf.esub_arm[own] == DF_BIG.arm_sigma_m[own]
    @test rf.esub_arm_dm[own] == DF_BIG.arm_sigma_m[own] ./ 2
    @test rf.esub_arm[gi, ci] == ESUB_ARM_DEFAULT && rf.esub_arm_dm[gi, ci] == ESUB_ARM_DM_DEFAULT
    @test resolve_options(dn, rf) === rf
    @test of(() -> ro(armington_nesting = :flat,
                      armington_values = :filled)).esub_arm[gi, ci] == ESUB_ARM_DM_DEFAULT
    # :auto goes to the pooled pair for every good, as before; :product refuses
    @test ro(armington_values = :auto).armington_values === :mean
    @test_throws df_pre("armington_values = :product reads the per-product origin \
        elasticities, absent from this dataset") ro(armington_values = :product)
    @test_throws df_pre("armington_values = :filled reads the per-product origin \
        elasticities, absent from this dataset") resolve_options(DF_SMALL,
        ModelOptions(trade = :mrio, armington = :cell, armington_values = :filled))
    @test_throws df_pre("armington_values = :filled sets esub_arm and esub_arm_dm from the \
        data, and they are set here") ro(armington_values = :filled, esub_arm = 5.0)
    rec(v) = resolved(dn, ModelOptions(armington_values = v)).auto.armington_values
    @test rec(:filled) == (value = :filled, unobserved = ["RegionC"], filled = ["RegionC g5"])
    @test rec(:auto) == (value = :mean, unobserved = ["RegionC"], filled = String[])
    # a duty on RegionB's g3 (own elasticity above the pooled) and g0 (below) into RegionA
    ra = findfirst(==("RegionA"), dn.regions)
    @test dn.arm_sigma_m[findfirst(==("g3"), G), ra] > ESUB_ARM_DEFAULT >
          dn.arm_sigma_m[findfirst(==("g0"), G), ra]
    src = ["RegionB:g3", "RegionB:g0"]
    function bought(av)
        o = ModelOptions(trade = :mrio, armington = :region, armington_values = av,
                         tariff = Dict((s, "RegionA") => 0.0 for s in src))
        mm = av === :filled ? of(() -> build(dn, o)) : df_build(dn, o)
        M = mm.m
        q() = [sum(value(compensated_demand(M[:AC][id], M[:PD][s]; depth = 0)) *
                   value(M[:AC][id]) for id in eachindex(mm.arm_r)
                   if mm.arm_r[id] == ra && !isempty(MPSGE.netputs(M[:AC][id], M[:PD][s])))
               for s in src]
        solve!(M, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
        q0 = q()
        foreach(s -> set_value!(M[:TARIFF][(s, "RegionA")], 0.2), src)
        solve!(M, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
        return q() ./ q0
    end
    f, m = bought(:filled), bought(:mean)
    @test all(<(1), f) && all(<(1), m)
    @test f[1] < m[1] && f[2] > m[2]   # g3 sources away more than under :mean, g0 less
    # a drawn band: the filled cell moves by the pooled factor, the others on their own bands
    mb = of(() -> build(dn, ModelOptions(trade = :mrio, armington = :region,
                                         armington_values = :filled)))
    _arm_band!(mb, 0.9)
    k = _band_q(0.9, ESUB_ARM_LO, ESUB_ARM_DEFAULT, ESUB_ARM_HI) / ESUB_ARM_DEFAULT
    @test value(mb.m[:ESUB_ARM]["g5", "RegionC"]) ≈ ESUB_ARM_DEFAULT * k rtol = 1e-14
    @test value(mb.m[:ESUB_ARM_DM]["g5", "RegionC"]) ≈ ESUB_ARM_DM_DEFAULT * k rtol = 1e-14
    g3 = findfirst(==("g3"), G)
    @test value(mb.m[:ESUB_ARM]["g3", "RegionA"]) == _band_q(0.9, dn.arm_sigma_m_lo[g3, ra],
                                                              dn.arm_sigma_m[g3, ra],
                                                              dn.arm_sigma_m_hi[g3, ra])
end

@testset "a public import leg netting below zero is a release" begin
    leg(cat, v; r = "RegionA") = df_load(fixture_with("small_open",
                                                      md -> md["fd_imports_$(cat)_$r"] = string(v)))
    imports(d, pa) = run_dynamics(df_build(d, ModelOptions(public_agents = pa)),
                                  dynoff(n_periods = 1)).agg[1, :]
    base = df_load(datadir("small_open"))
    a0 = Dict(pa => imports(base, pa) for pa in (:national, :regional))
    rel = national_import_release
    # the shipped tables carry no such leg, so nothing they build is released abroad
    for d in (base, DF_SMALL, DF_BIG, df_load(datadir("big_open")))
        @test all(m -> rel(m) == 0, (d.m_g0, d.m_i0, d.m_n0))
    end
    for (cat, v, col, rows, gross, m, dk) in
            (("government", -60000, :government, d -> d.gov_r, d -> d.g0, d -> d.m_g0, :dg),
             ("investment", -250000, :investment, d -> d.inv_r, d -> d.i0, d -> d.m_i0, :di),
             ("inventories", -30000, :inventories, d -> d.invnt_r, d -> d.n0, d -> d.m_n0, :dn))
        d = leg(cat, v)
        @test sum(m(d)) < 0
        nb = national_budgets(d)
        # the netted rows' own releases plus the leg's net sale; the budget nets to the column
        own = sum(-x for x in sum(rows(d), dims = 2) if x < 0; init = 0.0)
        @test nb[dk] ≈ own - sum(m(d)) rtol = 1e-12
        b = (government = nb.g - nb.dg, investment = nb.i - nb.di, inventories = nb.n - nb.dn)
        @test b[col] ≈ gross(d) rtol = 1e-12
        # the benchmark replicates, the category at its level, imports down by the change
        a = imports(d, :national)
        @test a[col] ≈ 1 rtol = 1e-8
        @test a0[:national].imports - a.imports ≈ sum(m(base)) - sum(m(d)) rtol = 1e-8
        cat == "inventories" && continue
        r = imports(d, :regional)
        @test a0[:regional].imports - r.imports ≈ sum(m(base)) - sum(m(d)) rtol = 1e-8
    end
    # a regional stock column netting its leg inside its purchases, or refused below zero
    d = leg("inventories", -5000)
    r = imports(d, :regional)
    @test r.inventories ≈ 1 rtol = 1e-8
    @test a0[:regional].imports - r.imports ≈ sum(base.m_n0) - sum(d.m_n0) rtol = 1e-8
    @test_throws df_pre("region RegionA destocks inventory but purchases none, so it has no \
        STOCK agent to carry the destocked supply as an endowment; set public_agents = \
        :national") build(leg("inventories", -30000),
                          ModelOptions(public_agents = :regional,
                                       household_emissions = :consumption))
    # a region that destocks nothing at home, its sale abroad above what it stocks
    l0 = leg("inventories", -1.0e6; r = "RegionB")
    lb = _with(l0; invnt_r = max.(l0.invnt_r, 0.0))
    @test public_budgets(lb, ModelOptions()).dn[findfirst(==("RegionB"), lb.regions)] == 0
    @test_throws df_rx("region RegionB sells more inventory outside the system (import leg \
        -1.0e6) than it stocks, so its inventory column is below zero; set public_agents = \
        :national, which nets the import legs over regions") build(lb,
        ModelOptions(public_agents = :regional, household_emissions = :consumption))
end

@testset "the shipped tables' expected gaps are notices" begin
    info(f) = [string(l.message) for l in first(Test.collect_test_logs(f))
               if l.level == Test.Logging.Info]
    @test info(() -> load_data(datadir("example_big"))) == ["tax_shed = :accounts: no \
        total-economy accounts for RoW, so its factors shed in proportion there; give \
        tot_gross_os and tot_comp to split it"]
    @test isempty(info(() -> load_data(datadir("example_small"))))
    # unmatched goods' unit income elasticity moves the results, so it is a warning
    @test isempty(info(() -> les_data(datadir("example_small"))))
    test_warns(() -> load_data(datadir("example_small"); les = true),
               r"^les: no eta_table entry matches 6 of 6 goods \(g0, g1, g2, \.\.\.\), so their income elasticity is 1\.0; pass eta_table keyed on their labels$";
               allow = LOAD_NOTES)
    # the derived tables without capital consumption
    for nm in ("small_one_region", "small_closed", "small_no_exports", "small_no_imports")
        @test info(() -> load_data(datadir(nm))) == [DF_NOCFC_TEXT]
    end
    eta = Dict("g$i" => 0.8 for i in 0:5)
    @test isempty(info(() -> load_data(datadir("example_small"); les = true, eta_table = eta)))
end

@testset "a subsistence share the clamp cuts is named with its value before and after" begin
    d = test_warns(() -> load_data(datadir("example_small")); allow = LOAD_NOTES)
    n = length(d.sectors)
    # eta above |frisch|: every share below zero, held at zero
    dz = test_warns(() -> load_data(datadir("example_small"); les = true, frisch = -0.9),
                    LES_UNMATCHED,
                    Regex("^les: the subsistence share 1 - eta/\\|frisch\\| at frisch = -0\\.9 " *
                          "leaves \\[0, 0\\.95\\] for $n goods, cut: " *
                          "RegionA:g0 -0\\.111 to 0\\.0 \\(eta 1\\.0\\); .+\$");
                    allow = LOAD_NOTES)
    @test all(iszero, dz.gamma0)
    # a small eta: the share above 0.95, held there; the others pass uncut and unnamed
    eta = Dict("g$i" => (i == 0 ? 0.01 : 0.8) for i in 0:5)
    dh = test_warns(() -> load_data(datadir("example_small"); les = true, eta_table = eta),
                    Regex("^les: the subsistence share 1 - eta/\\|frisch\\| at frisch = -3\\.0 " *
                          "leaves \\[0, 0\\.95\\] for \\d+ goods, cut: " *
                          "(\\w+:g0 0\\.997 to 0\\.95 \\(eta 0\\.01\\)(; )?)+\$");
                    allow = LOAD_NOTES)
    g0 = [i for i in eachindex(d.sectors) if endswith(d.sectors[i], ":g0")]
    @test dh.gamma0[g0, :] == 0.95 .* dh.cons0[g0, :]
    rest = setdiff(eachindex(d.sectors), g0)
    @test dh.gamma0[rest, :] == (1 - 0.8 / 3) .* dh.cons0[rest, :]
end

@testset "negative_exports: refused by default; :imports puts a re-import on users' imports" begin
    # small_open's regions with no outside buyers' columns, so an export cell carries only exports
    df0, md0 = externalise(_read_shipped("example_small")..., ["RegionA", "RegionB"];
                           outside_columns = false)
    key, e = "fd_imports_investment_RegionA", df0.exp_RegionA[1]
    tab(f!) = (df = copy(df0); md = copy(md0); f!(df, md);
               p = joinpath(mktempdir(), "t.arrow"); Arrow.write(p, df; metadata = md); p)
    # the table: row 1's exports recorded as investors' imports bought back, so no export left
    t0! = (df, md) -> (df.exp_RegionA[1] = 0.0; df.inv_RegionA[1] += e; _add!(md, key, -e))
    x = 1000.0
    @test _num(md0, key) - e >= x
    # the same economy with x of the investors' imports written as a negative export of row 1
    neg! = (df, md) -> (t0!(df, md); df.exp_RegionA[1] = -x; df.inv_RegionA[1] += x;
                        _add!(md, key, -x))
    t0, neg = tab(t0!), tab(neg!)
    ld(p; kw...) = test_warns(() -> load_data(p; kw...); allow = LOAD_NOTES)
    @test_throws Regex("^the table's exports go below zero: RegionA:g0 in exp_RegionA " *
                       "\\(-1000\\.0\\); a re-import recorded as a negative export") ld(neg)
    @test_throws Refusal("unknown negative_exports :carry; pick from :refuse, :imports") ld(neg;
        negative_exports = :carry)
    @test_throws Refusal("unknown reimport_user :firms; pick from :proportional, :households, \
        :government, :investment, :inventories") ld(neg; reimport_user = :firms)
    # one user named: the move is unambiguous, and the table it came from comes back
    di = test_warns(() -> load_data(neg; negative_exports = :imports, reimport_user = :investment),
                    Regex("^negative_exports = :imports: exports below their outside buyers' " *
                          "purchases are re-imports, each moved off the row's domestic use onto " *
                          "imports from outside the system, its emissions kept: " *
                          "RegionA:g0 1000\\.0 from inv_RegionA 1000\\.0\$"); allow = LOAD_NOTES)
    d0 = ld(t0)
    for f in (:x0, :exp0, :inv_r, :m_i0, :cons0, :imp0, :l0, :kd0, :savinv0_r, :borrow0_r)
        @test getfield(di, f) ≈ getfield(d0, f) rtol = 1e-12
    end
    # every domestic user in proportion to its use, checked by hand on the table
    sd = DataFrame(Arrow.Table(neg); copycols = true)
    sc = Dict(String(k) => parse(Float64, v) for (k, v) in md0)
    sc[key] = _num(md0, key) - e - x
    S, Rg = String.(sd.sector), ["RegionA", "RegionB"]
    us = [["Z0:$s" for s in S]; ["$(p)_$r" for p in ("cons", "gov", "inv", "invnt") for r in Rg]]
    u0 = [max(sd[1, c], 0.0) for c in us]
    row(t) = sum(t[1, c] for c in us) + t.exp_RegionA[1] + t.exp_RegionB[1]
    col(t, j) = sum(t[!, "Z0:$(S[j])"]) + t.imp0[j]
    sd0, sc0 = copy(sd), copy(sc)
    rg = [findfirst(==(r), Rg) for r in sd.region]
    logs, _ = Test.collect_test_logs(() -> _export_cells!(sd, sc, S, Rg, rg, :imports,
                                                          :proportional))
    @test length(logs) == 1 && startswith(string(logs[1].message), "negative_exports = :imports")
    @test sd.exp_RegionA[1] == 0 && row(sd) ≈ row(sd0)
    for (c, u) in zip(us, u0)
        @test sd[1, c] ≈ u - x * u / sum(u0)
    end
    for j in eachindex(S)
        @test sd.imp0[j] ≈ sd0.imp0[j] + x * u0[j] / sum(u0)
        @test col(sd, j) ≈ col(sd0, j)
    end
    for (p, c) in (("cons", "households"), ("gov", "government"), ("inv", "investment"),
                   ("invnt", "inventories")), r in Rg
        k = "fd_imports_$(c)_$r"
        a = x * max(sd0[1, "$(p)_$r"], 0.0) / sum(u0)
        @test get(sc, k, 0.0) ≈ get(sc0, k, 0.0) + a
        @test sum(sd[!, "$(p)_$r"]) + get(sc, k, 0.0) ≈ sum(sd0[!, "$(p)_$r"]) + get(sc0, k, 0.0)
    end
    # loaded under the rule, the benchmark replicates and a run of several periods solves
    dp = test_warns(() -> load_data(neg; negative_exports = :imports),
                    r"^negative_exports = :imports: exports below"; allow = LOAD_NOTES)
    hand = joinpath(mktempdir(), "h.arrow")
    Arrow.write(hand, sd; metadata = Dict(k => repr(v) for (k, v) in sc))
    dh = ld(hand)
    for f in (:x0, :exp0, :inv_r, :m_i0, :m_c0, :cons0, :gov_r, :Z0, :imp0, :l0, :kd0)
        @test getfield(dp, f) ≈ getfield(dh, f) rtol = 1e-12
    end
    o = ModelOptions(public_agents = :regional, trade = :external_pfx)
    for d in (di, dp)
        r = test_warns(() -> run_dynamics(build(d, o), dynoff(n_periods = 4));
                       allow = AUTO_EMISSIONS)
        @test nrow(r.agg) == 4
    end
    # a named user that buys less of the row than the re-import is refused
    @test_throws Regex("^negative_exports = :imports: RegionA:g0 has a re-import of 1000\\.0 " *
                       "to place, and cons_RegionA buys [\\d.e+]+ of it") begin
        big! = (df, md) -> (neg!(df, md); df.cons_RegionA[1] = 10.0)
        load_data(tab(big!); negative_exports = :imports, reimport_user = :households)
    end
    # outside buyers' purchases above the cell: the same shortfall, refused or carried
    so = test_warns(() -> load_data(datadir("small_open")); allow = LOAD_NOTES)
    bare = fixture_with("small_open", md -> nothing;
                        frame! = df -> (df.inv_RegionA[1] += df.exp_RegionA[1];
                                        df.exp_RegionA[1] = 0.0))
    @test_throws Regex("^the exports of RegionA:g0 \\(0\\.0\\) are below the purchases " *
                       "outside buyers make of them") ld(bare)
    # carried: the cell raised to those purchases, taken off the investors' domestic purchases
    so0 = DataFrame(Arrow.Table(datadir("small_open") * ".arrow"))
    oc = [c for c in names(so0) if any(p -> startswith(c, p * "_"), ("cons", "gov", "inv")) &&
                                   !any(r -> endswith(c, "_" * r), ("RegionA", "RegionB"))]
    bo, c1 = sum(so0[1, c] for c in oc), so0.exp_RegionA[1]
    @test 0 < bo <= c1
    want = fixture_with("small_open", md -> _add!(md, key, bo);
                        frame! = df -> (df.inv_RegionA[1] += c1 - bo; df.exp_RegionA[1] = bo))
    db = test_warns(() -> load_data(bare; negative_exports = :imports,
                                    reimport_user = :investment),
                    r"^negative_exports = :imports: .+: RegionA:g0 \S+ from inv_RegionA \S+$";
                    allow = LOAD_NOTES)
    dw = ld(want)
    for f in (:x0, :exp0, :inv_r, :m_i0, :cons0, :imp0, :l0, :kd0, :savinv0_r, :borrow0_r)
        @test getfield(db, f) ≈ getfield(dw, f) rtol = 1e-12
    end
end
