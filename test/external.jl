@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "external closure regimes" begin
    d = load_data(datadir("small_one_region"))
    shock = dynoff(n_periods = 5, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    sav = build(d, ModelOptions())
    rer = build(d, ModelOptions(external = fixed_real_exchange()))
    @test !_same_opts(ModelOptions(), ModelOptions(external = fixed_real_exchange()))
    bs = run_dynamics(sav, dynoff(n_periods = 3))
    br = run_dynamics(rer, dynoff(n_periods = 3))
    @test all(isapprox.(bs.agg.gdp, 1.0; atol = 1e-6))
    @test all(isapprox.(br.agg.gdp, 1.0; atol = 1e-6))
    reset_model!(sav); reset_model!(rer)
    s = run_dynamics(sav, shock)
    r = run_dynamics(rer, shock)
    nxs = s.agg.exports .- s.agg.imports
    nxr = r.agg.exports .- r.agg.imports
    @test abs(nxr[2] - nxs[2]) > 1e4
    cbase = bs.agg.consumption[1]
    @test abs(r.agg.consumption[5] - cbase) < abs(s.agg.consumption[5] - cbase)
    reset_model!(rer)
    @test run_dynamics(rer, shock).agg.gdp ≈ r.agg.gdp
    @test_throws Refusal build(d, ModelOptions(labour = fixed_nominal_wage(),
        external = fixed_real_exchange(numeraire = :wage)))
    wagerer = build(d, ModelOptions(external = fixed_real_exchange(numeraire = :wage)))
    @test all(isapprox.(run_dynamics(wagerer, dynoff(n_periods = 3)).agg.gdp, 1.0; atol = 1e-6))
    # a real wage curve indexes the wage, so the peg on it is a peg on the price level
    wreal = build(d, ModelOptions(labour = fixed_real_wage(),
                                  external = fixed_real_exchange(numeraire = :wage)))
    @test all(isapprox.(run_dynamics(wreal, dynoff(n_periods = 2)).agg.gdp, 1.0; atol = 1e-6))
    # the guard reads the pegged regions alone, so a pinned residual is no objection
    d2 = load_data(datadir("small_borrower"))
    wpeg(beta) = ModelOptions(labour = LabourClosure(beta = beta, sigma = 0.0),
        external = ExternalClosure(balance = :fixed_savings, scope = :regional,
                                   numeraire = :wage))
    @test_throws Refusal build(d2, wpeg([0.0, 0.1]))
    build(d2, wpeg([0.1, 0.0]))
    # without the account the peg is a difference, which one pinned region still moves
    dm = load_data(datadir("example_small"))
    mpeg(beta) = ModelOptions(trade = :mrio,
        labour = LabourClosure(beta = beta, sigma = 0.0),
        external = ExternalClosure(scope = :regional, numeraire = :wage))
    build(dm, mpeg([0.0, 0.1, 0.1]))
    @test_throws Refusal build(dm, mpeg([0.0, 0.0, 0.1]))
    @test_throws Refusal build(dm, mpeg([0.0, 0.1, 0.0]))
    # measured: a zero singular value, the split of foreign saving between the pegged regions
    fx(beta, ext; cm = :national) = build(dm, ModelOptions(capital_market = cm, external = ext,
                                                           labour = LabourClosure(beta = beta)))
    why(f) = (try f(); "" catch e; e isa Refusal ? e.msg : rethrow() end)
    pegs = "with a fixed wage in RegionA, RegionB and one national rental under capital_market \
        = :national, those regions price their goods at unit cost wherever demand falls, " *
        "so the price-index pegs of their foreign-savings levers have nothing to steer and the \
        split of foreign saving between them is undetermined; " * "set capital_market = \
        :regional (or :sectoral, :cet), or a wage curve (a positive beta) in one of them"
    @test why(() -> build(dm, ModelOptions(capital_market = :national,
        labour = fixed_nominal_wage(), external = fixed_real_exchange(scope = :regional)))) ==
          pegs
    @test why(() -> fx(0.0, fixed_foreign_savings(scope = :regional))) ==
          replace(pegs, "), or a" => "), a") * ", or external scope = :auto to fix foreign \
          saving nationally"
    @test why(() -> fx([0.0, 0.0, 0.1], fixed_real_exchange(scope = :regional))) == pegs
    # a wage curve in one pegged region, another capital market or a lending target builds
    fx([0.0, 0.1, 0.0], fixed_real_exchange(scope = :regional))
    fx(0.0, fixed_real_exchange(scope = :regional); cm = :cet)
    build(dm, ModelOptions(public_agents = :regional, capital_market = :national,
        labour = fixed_real_wage(),
        external = fixed_real_exchange(scope = :regional, target = :benchmark)))
    # a live external account prices one national lever, determinate with every wage fixed
    dx = load_data(datadir("small_open_island"))
    xfw(sc) = ModelOptions(capital_market = :national, labour = fixed_real_wage(),
                           external = fixed_real_exchange(scope = sc))
    @test why(() -> build(dx, xfw(:regional))) == replace(pegs, "RegionA, RegionB" =>
          "RegionA, RegionB, RoW", "one of them" => "all of them but one", "), or a" =>
          "), a") * ", or external scope = :auto to peg the index with one national lever"
    @test all(==("LOCALLY_SOLVED"),
              run_dynamics(build(dx, xfw(:auto)), dynoff(n_periods = 2)).status.status)
    # where no peg is built the numeraire is unread, so it is refused rather than ignored
    @test_throws Refusal build(dm, ModelOptions(trade = :mrio,
        public_agents = :regional, price_anchor = :none,
        external = ExternalClosure(scope = :regional, target = :benchmark, numeraire = :wage)))
    @test_throws Refusal build(dm, ModelOptions(trade = :mrio, price_anchor = :none,
        external = ExternalClosure(numeraire = :wage)))
    # the anchor scale pegs the labour-weighted wage where the numeraire names it
    mw = build(dm, ModelOptions(trade = :mrio, external = ExternalClosure(numeraire = :wage)))
    rw = run_dynamics(mw, DynOptions(n_periods = 3, phil = (s, t) -> t >= 2 ? 0.9 : 1.0))
    lw = [sum(dm.l0[sectors_in(dm, ri)]) for ri in eachindex(dm.regions)] ./ sum(dm.l0)
    @test maximum(rw.agg.period) == 3
    @test all(isapprox(sum(lw .* rw.regional[rw.regional.period .== t, :wage]), 1.0;
                       atol = 1e-8) for t in 1:3)
    @test_throws r"numeraire = :cpi" run_dynamics(mw, DynOptions(n_periods = 2,
                                                                 anchor = :off))
end

@testset "per-region foreign savings where residual was inert" begin
    d = load_data(datadir("small_borrower"))
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.2 : 0.0)
    cpi_r(mm, r) = (ri = findfirst(==(r), d.regions);
        sum(d.theta_r[i, ri] * value(mm.m[:PD][d.sectors[i]])
            for i in eachindex(d.sectors) if d.theta_r[i, ri] > 0))
    reg = build(d, ModelOptions(external = fixed_foreign_savings(scope = :regional)))
    @test all(isapprox.(run_dynamics(reg, dynoff(n_periods = 3)).agg.gdp, 1.0; atol = 1e-6))
    reset_model!(reg)
    rg = run_dynamics(reg, shk)
    @test isapprox(cpi_r(reg, "RegionA"), 1.0; atol = 1e-8)        # pegged
    @test !isapprox(cpi_r(reg, "RegionB"), 1.0; atol = 1e-4)       # residual floats
    @test abs(value(reg.m[:FSAV]["RegionA"])) > 1e3                # the lever is live
    @test !isapprox(run_dynamics(build(d, ModelOptions()), shk).agg.gdp[2], rg.agg.gdp[2];
                    rtol = 1e-6)
    @test !_same_opts(ModelOptions(),
                      ModelOptions(external = fixed_foreign_savings(scope = :regional)))
    gdp(e) = run_dynamics(build(d, ModelOptions(external = e)), shk).agg.gdp[2]
    aggpeg = gdp(fixed_real_exchange())
    perreg = gdp(fixed_real_exchange(scope = :regional))            # residual "" ⇒ RegionB
    @test !isapprox(aggpeg, perreg; rtol = 1e-6)
    @test !isapprox(gdp(fixed_real_exchange(scope = :regional, residual = "RegionA")), perreg;
                    rtol = 1e-6)
    @test_throws Refusal build(d, ModelOptions(external = ExternalClosure(scope = :nope)))
    @test_throws Refusal build(d,          # residual with no lever to name
        ModelOptions(external = fixed_real_exchange(residual = "RegionA")))
    # nothing to float against
    @test_throws Refusal build(load_data(datadir("small_one_region")),
        ModelOptions(external = fixed_real_exchange(scope = :regional)))

    # under a pegged rate the residual has no lever, so the external account is the counterpart
    mp = build(d, ModelOptions(external = fixed_real_exchange(scope = :regional)))
    @test all(isapprox.(run_dynamics(mp, dynoff(n_periods = 2)).agg.gdp, 1.0; atol = 1e-6))
    reset_model!(mp)
    run_dynamics(mp, shk)
    lev = sum(value(mp.m[:FSAV][r]) for r in d.regions[1:(end - 1)])
    @test abs(lev) > 1e2                       # a dead lever would make the identity vacuous
    @test isapprox(value(mp.m[:ROW]), (1 + FX_ENDOWMENT) * d.xtot - lev; rtol = 1e-9)
end

@testset "one agent per region collapses onto the world agent at unit elasticity" begin
    for name in ("small_open", "big_open")
        d = load_data(datadir(name))
        ne, R = length(d.sectors), length(d.regions)
        sh = dynoff(n_periods = 2, export_demand = (r, t) -> t == 2 ? 1.1 : 1.0,
                    epsilon = (r, t) -> (r == d.regions[1] && t == 2) ? 0.1 : 0.0)
        rw = run_dynamics(build(d, ModelOptions(esub_x = 1.0)), sh)
        ma = build(d, ModelOptions(export_agents = :region, esub_x = 1.0))
        ra = run_dynamics(ma, sh)
        xa = rowx(ma)
        @test all(xa .> 0)
        @test all(isapprox.(ra.sectoral.output[1:ne], 1.0; atol = 1e-8))
        @test isapprox(ra.sectoral.output, rw.sectoral.output; rtol = 1e-6)
        @test isapprox(ra.regional.exports, rw.regional.exports; rtol = 1e-6)
        # away from unit elasticity the split severs substitution between regions' exports
        r2w = run_dynamics(build(d, ModelOptions()), sh)
        r2a = run_dynamics(build(d, ModelOptions(export_agents = :region)), sh)
        @test !isapprox(r2a.regional.exports, r2w.regional.exports; rtol = 1e-6)
        # the elasticity is per agent: raising one region's moves its own exports most
        reset_model!(ma); set_value!(ma.m[:ESUB_XW][d.regions[1]], 6.0)
        run_dynamics(ma, sh)
        x6 = rowx(ma)
        @test !isapprox(x6[1], xa[1]; rtol = 1e-6)
        @test abs(x6[end] / xa[end] - 1) < abs(x6[1] / xa[1] - 1)
        # a world draw reaches the per-agent parameter, and a uniform vector is the scalar
        reset_model!(ma); set_elasticity!(ma, :ESUB_X, 3.0)
        @test all(value(ma.m[:ESUB_XW][r]) == 3.0 for r in d.regions)
        rv = run_dynamics(build(d, ModelOptions(export_agents = :region,
                                                esub_x = fill(ESUB_X_DEFAULT, R))), sh)
        @test isapprox(rv.regional.exports, r2a.regional.exports; rtol = 1e-9)
        @test_throws Refusal build(d, ModelOptions(esub_x = fill(ESUB_X_DEFAULT, R)))
    end
    # each region's lever may sit on its own agent, which moves the residual region's exports
    d2 = load_data(datadir("small_open"))
    shk = dynoff(n_periods = 2, epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.2 : 0.0)
    ext = fixed_real_exchange(scope = :regional)
    rs = run_dynamics(build(d2, ModelOptions(export_agents = :region, external = ext)), shk)
    ro = run_dynamics(build(d2, ModelOptions(export_agents = :region, external = ext,
                                              export_lever = :own)), shk)
    @test !isapprox(rs.regional.exports, ro.regional.exports; rtol = 1e-6)
    @test_throws Refusal build(d2, ModelOptions(export_agents = :region,
                                                       export_lever = :own))
    @test_throws Refusal build(d2, ModelOptions(export_agents = :nope))
    test_warns(() -> build(load_data(datadir("example_small")),
                           ModelOptions(trade = :mrio, export_agents = :region)),
               r"^export_agents = :region builds one rest-of-world agent per exporting region, and this closure builds none"
               ; allow = (LOAD_NOTES..., AUTO_EMISSIONS...))
end

@testset "mrio external-account contract" begin
    # nonzero exp0/m_c0/m_i0
    ds = load_data(datadir("small_one_region"))
    @test_throws Refusal build(ds, ModelOptions(trade = :mrio))
    @test_throws Refusal build(ds,
        ModelOptions(trade = :mrio, external = fixed_real_exchange()))
    bi = run_dynamics(build(ds, ModelOptions(trade = :mrio, mrio_external = :internalise)),
                      dynoff(n_periods = 2))
    @test all(isapprox.(bi.agg.gdp, 1.0; atol = 1e-6))
    @test bi.agg.imports[1] > 0
    @test !_same_opts(ModelOptions(trade = :mrio),
                      ModelOptions(trade = :mrio, mrio_external = :internalise))
end

@testset "externalised RoW faces the kept regions through the external account" begin
    de = load_data(datadir("small_open"))
    @test de.regions == ["RegionA", "RegionB"]
    @test sum(de.imp0) > 0 && sum(de.exp0) > 0
    @test all(de.m_c0 .> 0) && de.m_c0[1] != de.m_c0[2]
    @test de.x0 ≈ vec(sum(de.Z0, dims = 2)) .+ vec(sum(de.cons0, dims = 2)) .+
                  vec(sum(de.gov_r, dims = 2)) .+ vec(sum(de.inv_r, dims = 2)) .+
                  vec(sum(de.invnt_r, dims = 2)) .+ de.exp0
    mm = build(de, ModelOptions(public_agents = :regional))
    n = length(de.sectors)
    base = run_dynamics(mm, dynoff(n_periods = 2))
    # per-region import content, so only a per-region gross-up holds period 2 at base
    @test all(isapprox.(base.sectoral.output, 1.0; atol = 1e-6))
    @test gross_up(de)[1] != gross_up(de)[2]
    # export demand is a live CES: a RegionA consumption shock moves RegionA's trade
    reset_model!(mm)
    shk = run_dynamics(mm, dynoff(n_periods = 2,
        epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.1 : 0.0))
    deix = findfirst(==("RegionA"), de.regions)
    @test !isapprox(shk.regional.imports[2 + deix], base.regional.imports[2 + deix];
                    rtol = 1e-6)
    # source incidence levies the consumption tax on the gross composite, per region
    ms = build(de, ModelOptions(public_agents = :regional, tax_incidence = :source_region))
    rs = run_dynamics(ms, dynoff(n_periods = 2, report_detail = :extended))
    @test all(isapprox.(rs.sectoral.output, 1.0; atol = 1e-6))
    pbs = public_budgets(de, ms.opts)
    t1 = rs.regional[rs.regional.period .== 1, :]
    @test isapprox(t1.tax_revenue, pbs.g .- pbs.gdef; rtol = 1e-6)
end

@testset "the external account as the residual gives every region a lever" begin
    de = load_data(datadir("small_open"))
    opt(res; scope = :regional) = ModelOptions(public_agents = :regional,
        tax_incidence = :source_region,
        external = fixed_foreign_savings(; scope, target = :benchmark, residual = res))
    mm = build(de, opt(EXTERNAL_RESIDUAL))
    @test all(isapprox.(run_dynamics(mm, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    reset_model!(mm)
    rs = run_dynamics(mm, dynoff(n_periods = 2, nfa_basis = :current_account,
                                 epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.1 : 0.0))
    M, tol = mm.m, 1e-6 * sum(de.x0)
    @test all(abs.(rs.regional.nfa) .< tol)
    @test all(abs(value(mm.nl[ri]) - value(M[:CATGT][r])) < tol
              for (ri, r) in enumerate(de.regions))
    lev = sum(value(M[:FSAV][r]) for r in de.regions)
    @test all(abs(value(M[:FSAV][r])) > tol for r in de.regions)
    @test isapprox(value(M[:ROW]), value(M[:PFX]) * ((1 + FX_ENDOWMENT) * de.xtot - lev);
                   rtol = 1e-9)
    mp = build(de, opt(""))
    @test mp.m[:FSAV]["RegionA"] !== nothing
    @test_throws KeyError mp.m[:FSAV]["RegionB"]
    @test_throws Refusal build(de, opt(EXTERNAL_RESIDUAL; scope = :auto))
end

@testset "a regional external residual is refused on an MRIO table \
          with no externalised region" begin
    @test_throws Refusal build(load_data(datadir("example_small")), ModelOptions(trade = :mrio,
        public_agents = :regional, external = fixed_foreign_savings(scope = :regional,
        target = :benchmark, residual = EXTERNAL_RESIDUAL)))
end

@testset "the consumer price index carries the direct import leg at its basic price" begin
    for les in (false, true)
        d = les ? les_data(datadir("small_open")) : load_data(datadir("small_open"))
        o = les ? ModelOptions(les = true, armington = :none, labour = fixed_real_wage()) :
            ModelOptions(armington = :none, esub_c = 0.0, labour = fixed_real_wage())
        mm = build(d, o)
        dom(r) = (ri = findfirst(==(r), d.regions);
            sum(d.theta_r[i, ri] * value(_pdv(mm, i, ri))
                for i in eachindex(d.sectors) if d.theta_r[i, ri] > 0))
        @test all(isapprox.(run_dynamics(mm, dynoff(n_periods = 1)).regional.cpi, 1.0;
                            atol = 1e-8))
        reset_model!(mm)
        run_dynamics(mm, dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0))
        for (ri, r) in enumerate(d.regions)
            @test cons_import_share(d, mm.opts, ri) > 0
            # a Leontief bundle at the benchmark tax rate is priced at the index
            @test cpi_index(mm, r) ≈ consumer_price(mm, r) rtol = 1e-8
            @test !isapprox(dom(r), consumer_price(mm, r); rtol = 1e-6)
            @test value(mm.m[:PL][r]) ≈ wage_deflator(mm, r) rtol = 1e-8
        end
    end
end

@testset "the fixed wage and the world price anchor the two-region price level" begin
    d = load_data(datadir("big_open"))
    @test d.regions == ["RegionA", "RegionB"] && sum(d.imp0) > 0 && sum(d.exp0) > 0
    n = length(d.sectors)
    p2(res) = res.sectoral.price[n+1:2n]
    px(res, r) = res.regional.output_price[res.regional.period .== 2 .&&
                                           res.regional.region .== r][1]
    frs = [startswith(s, "RegionB") for s in d.sectors]
    step = dynoff(n_periods = 2, pwm = (s, t) -> t == 2 ? 1.05 : 1.0)
    imp = dynoff(n_periods = 2, phil = (s, t) -> t >= 2 && startswith(s, "RegionA") ? 1.1 : 1.0)
    cut = dynoff(n_periods = 2, epsilon = (r, t) -> r == "RegionA" && t == 2 ? 0.1 : 0.0)
    for hh in (:rule, :propensity)
        fnw(; kw...) = ModelOptions(; household = hh, public_agents = :regional,
                                    labour = fixed_nominal_wage(), kw...)
        r1 = run_dynamics(build(d, fnw()), dynoff(n_periods = 1))
        @test maximum(abs.(r1.sectoral.output .- 1)) < 1e-6
        up = run_dynamics(build(d, fnw()), step)
        # costs are capped
        @test all(p2(up) .< 1.05)
        # the rule's lagged budget holds RegionB's spending, which the propensity cuts in-period
        hh === :rule && @test px(up, "RegionB") > 1
        ui = run_dynamics(build(d, fnw(trade = :mrio, mrio_external = :internalise)), step)
        @test p2(ui) ≈ p2(up) rtol = 1e-9
        ri = run_dynamics(build(d, fnw()), imp)
        # crosses over
        @test px(ri, "RegionA") < 0.995 && 1 - px(ri, "RegionA") > 1 - px(ri, "RegionB") > 1e-4
        dem = run_dynamics(build(d, fnw()), cut)
        # via the rental
        @test px(dem, "RegionA") < 1 - 1e-3 && 1 - px(dem, "RegionB") < 1 - px(dem, "RegionA")
        ra = run_dynamics(build(d, fnw(armington = :region, esub_arm = 2.9)), imp)
        @test !isapprox(p2(ra)[frs], p2(ri)[frs]; rtol = 1e-4)  # the margin moves the spillover
    end
end

@testset "an externalised two-region table replicates with accounts and ownership" begin
    d = load_data(datadir("big_open"); profit_income = :accounts)
    W = ownership_matrix(d, ModelOptions(capital_ownership = :data))
    kd = [sum(d.kd0[sectors_in(d, r)]) for r in 1:2]
    @test W[1, 2] ≈ d.own_flows_r[1, 2] / kd[2] && W[2, 2] ≈ 1 - W[1, 2]
    @test all(isfinite, d.accounts_r) && all(0 .< d.pish_r .< 1)
    res = run_dynamics(build(d, ModelOptions(public_agents = :regional,
                                             corporate_account = :accounts,
                                             capital_ownership = :data)),
                       dynoff(n_periods = 1, report_detail = :extended))
    @test maximum(abs.(res.sectoral.output .- 1)) < 1e-6
    @test isapprox(res.regional.gni .- res.regional.gdp,
                   vec(sum(d.own_flows_r, dims = 2)) .- vec(sum(d.own_flows_r, dims = 1));
                   rtol = 1e-6)
    _, sc = read_fixture(datadir("big_open"))
    @test sc["own_flows_out_RegionA"] > 0 && sc["own_flows_in_RegionB"] > 0
    dn = load_data(datadir("big_open"); profit_income = :accounts,
                   accounts_foreign = :net)
    @test dn.own_in_r == [sc["own_flows_in_$r"] for r in dn.regions]
    @test all(dn.pish_r .< d.pish_r)
    at(k) = dn.accounts_r[:, findfirst(==(k), ACCOUNT_ITEMS)]
    hh, dv, cr, tot = at.((:hh_gross_os, :hh_dist_received, :corp_dist_received,
                           :tot_gross_os))
    fo = min.(dv, (vec(sum(dn.own_flows_r, dims = 2)) .+ dn.own_in_r) .* dv ./ (dv .+ cr))
    @test dn.pish_r ≈ (hh .+ dv .- fo) ./ tot
    kd = [sum(dn.kd0[sectors_in(dn, x)]) for x in eachindex(dn.regions)]
    @test dn.accounts_net_r ≈ fo ./ tot .* kd
    dy = load_data(datadir("big_open"); profit_income = :accounts,
                   accounts_foreign = :net, portfolio_income = :yield)
    @test dy.own_in_r == [sc["own_flows_yield_in_$r"] for r in dy.regions]
    # a single-country holder's world credit is the same under either form
    @test dy.own_in_r .+ vec(sum(dy.own_flows_yield_r, dims = 2)) ≈
          dn.own_in_r .+ vec(sum(dn.own_flows_r, dims = 2)) rtol = 1e-9
    @test dy.pish_r ≈ dn.pish_r rtol = 1e-9
    # the yield form reads its own in-leg, so a fixture carrying only the recorded one fails
    ny = fixture_with("big_open", md -> delete!(md, "own_flows_yield_in_RegionB"))
    @test_throws "only as recorded; set portfolio_income = :bilateral" load_data(ny;
        profit_income = :accounts, accounts_foreign = :net, portfolio_income = :yield)
    # a region whose accounts are unusable reads no in-leg, so its gap is admitted
    nb = fixture_with("big_open", md -> (delete!(md, "own_flows_yield_in_RegionB");
                      foreach(k -> delete!(md, "$(k)_RegionB"), ACCOUNT_ITEMS)))
    db = load_data(nb; profit_income = :accounts, accounts_foreign = :net,
                   portfolio_income = :yield)
    ifr, ide = (findfirst(==(r), db.regions) for r in ("RegionB", "RegionA"))
    @test db.accounts_net_r[ifr] == 0 && db.accounts_net_r[ide] == dy.accounts_net_r[ide]
    @test_throws r"carries none" ownership_matrix(load_data(datadir("small_open")),
                                                  ModelOptions(capital_ownership = :data))
end

@testset "mrio trade representation" begin
    d = load_data(datadir("example_small"))
    @test "RoW" in d.regions
    @test !_same_opts(ModelOptions(), ModelOptions(trade = :mrio))
    mm = build(d, ModelOptions(trade = :mrio))
    b = run_dynamics(mm, dynoff(n_periods = 3))
    @test all(isapprox.(b.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(b.agg.gdp, 1.0; atol = 1e-6))
    # closed table: the aggregate frame carries the internal flows, which balance
    @test all(b.agg.exports .> 0) && b.agg.exports ≈ b.agg.imports
    reset_model!(mm)
    sh = dynoff(n_periods = 3, epsilon = (r, t) -> (r == d.regions[1] && t == 2) ? 0.2 : 0.0)
    s1 = run_dynamics(mm, sh)
    reset_model!(mm)
    @test run_dynamics(mm, sh).agg.gdp ≈ s1.agg.gdp
end

@testset "regional net-foreign-lending target" begin
    d = load_data(datadir("example_small"))
    R, Rg = length(d.regions), d.regions
    NR = [r for r in 1:R if Rg[r] != "RoW"]
    opt(t) = ModelOptions(trade = :mrio, production = :ces, public_agents = :regional,
                          external = ExternalClosure(scope = :regional, target = t))
    ca0 = ca_benchmark(d, opt(:benchmark))
    pb = public_budgets(d, opt(:benchmark))
    @test abs(sum(ca0)) < 1e-6 * sum(d.x0)   # a closed world lends nothing to itself
    @test !_same_opts(opt(:none), opt(:benchmark))
    # Net lending read off the solved model, independently of the constraint.
    function ca(mm)
        M = mm.m
        fs(rr) = rr != "RoW" ? value(M[:FSAV][rr]) :
                 -sum(value(M[:FSAV][x]) for x in Rg if x != "RoW")
        map(1:R) do r
            rr = Rg[r]; J = sectors_in(d, r)
            urf = (1 - value(M[:UR][rr])) / (1 - mm.u0[r, 1])
            value(M[:PL][rr]) * sum(d.l0[J]) * value(M[:LSC][rr]) * urf +
                value(M[:PK][rr]) * sum(d.kd0[J]) * value(M[:KSC][rr]) -
                value(M[:CBUD][rr]) - value(M[:GDEF][rr]) - value(M[:IBUD][rr]) -
                (pb.n[r] > 0 ? value(M[:NBUD][rr]) : 0.0) - fs(rr)
        end
    end
    shk(T) = dynoff(n_periods = T,
        phil = (s, t) -> (t >= 2 && startswith(s, "RegionA:")) ? 0.9 : 1.0)
    tol = 1e-6 * sum(d.x0)
    mm = build(d, opt(:benchmark))
    res = run_dynamics(mm, shk(3))
    @test all(isapprox.(res.sectoral[res.sectoral.period .== 1, :output], 1.0;
                        atol = 1e-6))
    held = ca(mm)
    @test all(abs.(held[NR] .- ca0[NR]) .< tol)   # pegged through the shock
    @test abs(sum(held)) < tol                    # the world still sums to zero
    @test maximum(abs.(value.(getindex.(Ref(mm.m[:FSAV]), Rg[NR])))) > tol
    free = build(d, opt(:none))                   # same levers, pegging prices
    run_dynamics(free, shk(3))
    @test maximum(abs.(ca(free)[NR] .- ca0[NR])) > 10 * tol   # balances drift
    mp = build(d, opt(:path))                     # default path: balanced from t = 2
    run_dynamics(mp, shk(2))
    @test all(abs.(ca(mp)[NR]) .< tol)
    mg = build(d, opt(:gdp_share))
    run_dynamics(mg, shk(3))
    @test !isapprox(value(mg.m[:CATGT]["RegionA"]), ca0[findfirst(==("RegionA"), Rg)];
                    rtol = 1e-4)                  # target rescaled with nominal GDP
    @test abs(ca(mg)[findfirst(==("RegionA"), Rg)] - value(mg.m[:CATGT]["RegionA"])) < tol
    # a binding cap pays rents the row carries, so the target holds the true net lending
    sde = first(s for s in d.sectors if startswith(s, "RegionA:"))
    mc = build(d, ModelOptions(trade = :mrio, production = :ces, public_agents = :regional,
        cap_sectors = :all, external = ExternalClosure(scope = :regional, target = :benchmark)))
    run_dynamics(mc, dynoff(n_periods = 2, caps = (s, t) -> (s == sde && t == 2) ? 0.9 : Inf))
    @test value(mc.m[:RATION][sde]) > 1e-6
    jde = findfirst(==(sde), d.sectors)
    rent = value(mc.m[:RATION][sde]) * pd_price(mc, jde) * d.x0[jde] * value(mc.m[:Y][sde])
    rde = findfirst(==("RegionA"), Rg)
    @test rent > tol && abs(ca(mc)[rde] + rent - value(mc.m[:CATGT]["RegionA"])) < tol
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        external = ExternalClosure(scope = :regional, target = :nope)))
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        public_agents = :regional,
        external = ExternalClosure(target = :benchmark)))   # no per-region lever
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        external = ExternalClosure(scope = :regional, target = :benchmark)))
end

@testset "external residual region selects the floating region" begin
    d = load_data(datadir("example_small"))
    shk = dynoff(n_periods = 2, epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.2 : 0.0)
    # relative pegs make the residual a pure normalisation; "RegionA" is not the last region
    gdp(res) = run_dynamics(build(d, ModelOptions(trade = :mrio,
        external = fixed_real_exchange(residual = res))), shk).agg.gdp[2]
    @test gdp("RegionA") ≈ gdp("RoW") rtol = 1e-6
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        external = fixed_real_exchange(residual = "NotARegion")))
end

@testset "mrio trade closes on every armington path" begin
    d = load_data(datadir("example_small"))
    @testset "armington = $arm" for arm in (:none, :region, :cell, :auto)
        mm = build(d, ModelOptions(trade = :mrio, armington = arm, public_agents = :regional,
                                   production = arm == :none ? :leontief_adapted : :ces))
        # every base good of the closed table has one origin per region
        arm === :auto && @test mm.opts.armington === :cell
        res = run_dynamics(mm, dynoff(n_periods = 1))
        # A closed MRIO has no outside: every export is another region's import.
        @test sum(res.regional.exports) ≈ sum(res.regional.imports)
        @test all(res.regional.exports .> 0) && all(res.regional.imports .> 0)
    end
end

@testset "import-leg nest prices the world price into production" begin
    d = load_data(datadir("small_one_region"))
    mm = build(d, ModelOptions(esub_imp = 2.0))
    js = [j for j in eachindex(d.sectors) if d.imp0[j] > 0 && any(d.Z0[:, j] .> 0)]
    @test all(value(MPSGE.elasticity(mm.m[:Y][d.sectors[j]], :mi)) == 2.0 for j in js)
    r0 = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(r0.agg.gdp, 1.0; atol = 1e-6))
    @test all(isapprox.(r0.sectoral.output, 1.0; atol = 1e-6))
    shk = dynoff(n_periods = 2, pwm = (s, t) -> t >= 2 ? 1.05 : 1.0)
    reset_model!(mm)
    high = run_dynamics(mm, shk).agg.imports[2]
    leon = run_dynamics(build(d, ModelOptions()), shk)
    base = leon.agg.imports[1]
    @test leon.agg.imports[2] > 1.01 * base       # Leontief: outlay rises with the price
    @test high < 0.995 * leon.agg.imports[2]      # sigma 2 substitutes away from it
    unit = run_dynamics(build(d, ModelOptions(esub_imp = 1.0)), shk).agg.imports[2]
    # sigma 1 holds the share, not the outlay, as the leg's cost moves: measured 2.72e-3 apart
    @test isapprox(unit, base; rtol = 3e-3)
    @test high < unit < leon.agg.imports[2]
    rc = run_dynamics(build(d, ModelOptions(armington = :cell, production = :ces,
                                            esub_imp = 2.0)), dynoff(n_periods = 2))
    @test all(isapprox.(rc.agg.gdp, 1.0; atol = 1e-6))
    ev = zeros(length(d.sectors)); ev[js[1]] = 2.0
    mx = build(d, ModelOptions(esub_imp = ev))
    @test value(MPSGE.elasticity(mx.m[:Y][d.sectors[js[1]]], :mi)) == 2.0
    @test all(isapprox.(run_dynamics(mx, dynoff(n_periods = 2)).agg.gdp, 1.0;
                        atol = 1e-6))
    # the pair's elasticity is a parameter over the paired sectors, which reset restores
    set_elasticity!(mm, :ESUB_IMP, 3.0)
    @test all(value(MPSGE.elasticity(mm.m[:Y][d.sectors[j]], :mi)) == 3.0 for j in js)
    reset_model!(mm)
    scale_elasticity!(mm, :ESUB_IMP, 0.5)
    @test all(value(mm.m[:ESUB_IMP][d.sectors[j]]) == 1.0 for j in js)
    reset_model!(mm)
    @test all(value(mm.m[:ESUB_IMP][d.sectors[j]]) == 2.0 for j in js)
    set_elasticity!(mx, :ESUB_IMP, 2 .* ev)
    @test value(mx.m[:ESUB_IMP][d.sectors[js[1]]]) == 4.0
    @test_throws r"which pair no import" set_elasticity!(mx, :ESUB_IMP, ones(length(d.sectors)))
    mk0 = build(d, ModelOptions(production = :klems))
    @test !haskey(MPSGE.object_dict(mk0.m), :ESUB_IMP) && !haskey(MPSGE.object_dict(mk0.m), :MIA)
    @test_throws r"pairs no" set_elasticity!(mk0, :ESUB_IMP, 2.0)
    # multi-origin goods gain no origin nest under armington = :none, and one by default
    d2 = load_data(datadir("small_borrower"))
    gsh = [(j, g) for j in eachindex(d2.sectors), g in unique(d2.base_of)
           if length(unique(d2.region_of[i] for i in eachindex(d2.sectors)
                            if d2.Z0[i, j] > 0 && d2.base_of[i] == g)) > 1]
    j2, g2 = gsh[1]
    for arm in (:none, :auto)
        m2 = build(d2, ModelOptions(esub_imp = 2.0, armington = arm))
        @test value(MPSGE.elasticity(m2.m[:Y][d2.sectors[j2]], :mi)) == 2.0
        ea = MPSGE.elasticity(m2.m[:Y][d2.sectors[j2]], Symbol("arm", g2))
        @test arm === :none ? ea === missing : value(ea) == ESUB_ARM_DM_DEFAULT
        r2 = run_dynamics(m2, dynoff(n_periods = 2))
        @test all(isapprox.(r2.sectoral.output, 1.0; atol = 1e-6))
        @test all(isapprox.(r2.agg.gdp, 1.0; atol = 1e-6))
    end
    # without class labels every input is residual, so the KLEMS pair is the Leontief form's
    rk = run_dynamics(build(d, ModelOptions(production = :klems, esub_imp = 2.0)), shk)
    rl = run_dynamics(build(d, ModelOptions(production = :leontief, esub_imp = 2.0)), shk)
    @test all(isapprox.(rk.sectoral.output[rk.sectoral.period .== 1], 1.0; atol = 1e-6))
    @test isapprox(rk.sectoral.output, rl.sectoral.output; rtol = 1e-6)
    @test isapprox(rk.agg.imports, rl.agg.imports; rtol = 1e-6)
    @test_throws Refusal build(d, ModelOptions(esub_imp = [1.0, 2.0]))
end

@testset "an MRIO table refuses a scalar import elasticity on its nested import leg" begin
    @test_throws Refusal build(load_data(datadir("example_small")),
                                      ModelOptions(trade = :mrio, esub_imp = 2.0))
end

@testset "the KLEMS import pair holds the residual intermediates" begin
    d = load_data(datadir("big_open"))
    shk = dynoff(n_periods = 2, pwm = (s, t) -> t >= 2 ? 1.05 : 1.0)
    ke = (klems_nesting = :nested, klems_materials = :all)
    for o in ((;), ke)
        mm = build(d, ModelOptions(; o..., production = :klems, esub_imp = 2.0))
        js = findall(mi_sectors(d, mm.opts))
        Y(j) = mm.m[:Y][d.sectors[j]]
        @test all(any(d.region_of[j] == r for j in js) for r in eachindex(d.regions))
        @test all(value(MPSGE.elasticity(Y(j), :mi)) == 2.0 for j in js)
        wide = o === ke
        # the pair holds the root's residual bundle, or takes the wide form's ot in its nest
        @test all(ismissing(MPSGE.elasticity(Y(j), :dm)) == wide for j in js)
        @test all(!ismissing(MPSGE.elasticity(Y(j), :ot)) for j in js if wide)
        res = run_dynamics(mm, shk)
        @test maximum(abs.(res.sectoral.output[res.sectoral.period .== 1] .- 1)) < 1e-6
        # the Leontief root buys imp0 per unit of output; the pair buys less at the dearer price
        for r in eachindex(d.regions)
            jr = [j for j in js if d.region_of[j] == r]
            @test sum(d.imp0[j] * value(mm.m[:MIA][d.sectors[j]]) for j in jr) <
                  (1 - 1e-3) * sum(d.imp0[j] * value(Y(j)) for j in jr)
        end
    end
end

@testset "a routed import nest neither double-counts origins nor carries out-of-scope duty" begin
    d2 = load_data(datadir("small_borrower"))
    # under the pooled scheme the composites already count the routed sector's column
    @test_throws Refusal build(d2, ModelOptions(armington = :region, esub_imp = 2.0))
    mc = build(d2, ModelOptions(armington = :region, armington_scope = [:consumption],
                                esub_imp = 2.0))
    solve!(mc.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
    @test maximum(abs.([value(mc.m[:Y][s]) for s in d2.sectors] .- 1)) < 1e-8
    # a duty follows the scope, not the routing, so recycling nets everything raised
    ev = [s == "RegionA:g3" ? 2.0 : 0.0 for s in d2.sectors]
    mr = build(d2, ModelOptions(armington = :cell, armington_scope = [:consumption],
                                tariff = Dict(("RegionB:g3", "RegionA") => 0.0),
                                esub_imp = ev))
    rr = run_dynamics(mr, dynoff(n_periods = 2, indexation = :current,
                                 tariff = (sn, rb, t) -> t >= 2 ? 0.2 : 0.0,
                                 tariff_revenue = :recycle))
    @test abs(rr.agg.government[2] - 1) < 1e-4
end

@testset "extra-system import duty on the nested leg" begin
    d = load_data(datadir("small_one_region"))
    zerod = ModelOptions(esub_imp = 2.0,
                         import_duty = Dict(s => 0.0 for s in d.sectors))
    solve(mm) = solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
    imps(mm) = sum(d.imp0[j] * value(mm.m[:PWM][d.sectors[j]]) *
                   value(mm.m[:MIA][d.sectors[j]]) for j in eachindex(d.sectors))
    r0 = run_dynamics(build(d, ModelOptions(esub_imp = 2.0)), dynoff(n_periods = 2))
    rz = run_dynamics(build(d, zerod), dynoff(n_periods = 2))
    # a zero rate is a declared lever, and must leave the run untouched
    @test isapprox(rz.sectoral.output, r0.sectoral.output; atol = 1e-9)
    # a solved deficit would absorb the receipts, so the nominal one shows them reaching government
    mm = build(d, ModelOptions(esub_imp = 2.0, deficit_closure = :anticipated,
                               import_duty = Dict(s => 0.0 for s in d.sectors)))
    solve(mm)
    base_imp, base_gov = imps(mm), value(mm.m[:GOVT])
    for s in d.sectors
        set_value!(mm.m[:MDUTY][s], 0.2)
    end
    solve(mm)
    @test imps(mm) < 0.9 * base_imp
    @test value(mm.m[:GOVT]) > 1.05 * base_gov
    reset_model!(mm); solve(mm)
    @test isapprox(imps(mm), base_imp; rtol = 1e-6)
    # the duty as a driven instrument; receipts spent on top, or recycled
    path = (s, t) -> t >= 2 ? 0.2 : 0.0
    rs = run_dynamics(build(d, zerod), dynoff(n_periods = 3, indexation = :current,
                                              import_duty = path))
    @test maximum(rs.agg.period) == 3
    @test rs.agg.imports[2] < 0.95 * rs.agg.imports[1]
    rr = run_dynamics(build(d, zerod), dynoff(n_periods = 3, indexation = :current,
                                              import_duty = path,
                                              tariff_revenue = :recycle))
    @test abs(rr.agg.government[3] - 1) < 5e-3
    @test rs.agg.government[3] > rr.agg.government[3] + 5e-4
    @test_throws Refusal build(d, ModelOptions(import_duty =
        Dict(d.sectors[1] => 0.2)))                    # no import nest to levy it on
    @test_throws Refusal build(d, ModelOptions(esub_imp = 2.0,
                                                      import_duty = Dict("XX" => 0.2)))
    @test_throws Refusal run_dynamics(build(d, ModelOptions(esub_imp = 2.0)),
                                             dynoff(import_duty = path))
end

@testset "a per-region export nest collapses onto the flat agent at equal elasticities" begin
    for name in ("small_open", "big_open")
        d = load_data(datadir(name))
        ne = length(d.sectors)
        sh = dynoff(n_periods = 2, export_demand = (r, t) -> t == 2 ? 1.1 : 1.0,
                    epsilon = (r, t) -> (r == d.regions[1] && t == 2) ? 0.1 : 0.0)
        rf = run_dynamics(build(d, ModelOptions()), sh)
        mn = build(d, ModelOptions(export_nesting = :region))
        rn = run_dynamics(mn, sh)
        @test all(isapprox.(rn.sectoral.output[1:ne], 1.0; atol = 1e-8))
        @test isapprox(rn.sectoral.output, rf.sectoral.output; rtol = 1e-6)
        @test isapprox(rn.regional.exports, rf.regional.exports; rtol = 1e-6)
        @test all(rn.regional.exports[rn.regional.period .== 2] .> 0)
        # the within-region elasticity bites, region by region
        reset_model!(mn); set_value!(mn.m[:ESUB_XR][d.regions[1]], 6.0)
        r1 = run_dynamics(mn, sh)
        reset_model!(mn); set_value!(mn.m[:ESUB_XR][d.regions[end]], 6.0)
        r2 = run_dynamics(mn, sh)
        ex(res, r) = res.regional[res.regional.region .== r, :exports][2]
        @test !isapprox(ex(r1, d.regions[1]), ex(rf, d.regions[1]); rtol = 1e-6)
        @test !isapprox(ex(r1, d.regions[1]), ex(r2, d.regions[1]); rtol = 1e-6)
        # the real closure borrows to hold spending, lifting the other region's price
        nom = ModelOptions(deficit_closure = :anticipated, national_allocation = :quantity)
        # the demand scale is per region: a shift on one region's exports moves its own most
        m0 = build(d, nom)
        run_dynamics(m0, dynoff(n_periods = 2))
        x0 = rowx(m0)
        @test all(x0 .> 0)
        ms = build(d, nom)
        run_dynamics(ms, dynoff(n_periods = 2,
            export_demand = (r, t) -> (r == d.regions[1] && t == 2) ? 1.1 : 1.0))
        lift(ri) = rowx(ms)[ri] / x0[ri] - 1
        @test lift(1) > 0.01
        @test abs(lift(length(d.regions))) < 0.5 * lift(1)
    end
    # one region: the nest is not a no-op
    dt = load_data(datadir("small_one_region"))
    sh = dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.1 : 0.0)
    rf = run_dynamics(build(dt, ModelOptions()), sh)
    rn1 = run_dynamics(build(dt, ModelOptions(export_nesting = :region)), sh)
    @test isapprox(rn1.sectoral.output, rf.sectoral.output; rtol = 1e-6)
    r6 = run_dynamics(build(dt, ModelOptions(export_nesting = :region, esub_xr = 6.0)), sh)
    @test !isapprox(r6.sectoral.output, rf.sectoral.output; rtol = 1e-6)
    @test_throws Refusal build(dt, ModelOptions(export_nesting = :nope))
    de = load_data(datadir("small_open"))
    xd = dynoff(n_periods = 2, report_detail = :extended,
                epsilon = (r, t) -> (r == de.regions[1] && t == 2) ? 0.1 : 0.0)
    rx = run_dynamics(build(de, ModelOptions(export_nesting = :region)), xd)
    rxf = run_dynamics(build(de, ModelOptions()), xd)
    # the footprint reads exports through the nest; a missed reader would report none
    @test isapprox(rx.regional.co2_footprint, rxf.regional.co2_footprint; rtol = 1e-6)
    @test rx.agg.exports[2] > 0
    @test_throws Refusal build(de, ModelOptions(esub_xr = [2.0, 2.0, 2.0]))
    test_warns(() -> build(load_data(datadir("example_small")),
                           ModelOptions(trade = :mrio, export_nesting = :region)),
               r"^export_nesting = :region nests the rest-of-world agent's goods, and this closure builds no such agent"
               ; allow = (LOAD_NOTES..., AUTO_EMISSIONS...))
end

@testset "an export nest whose demand ends shuts at zero, continuous with a sliver of it" begin
    d = load_data(datadir("small_open"))
    a = d.regions[1]
    mm = build(d, ModelOptions(export_nesting = :region))
    # the export income lost, the region's capital income no longer covers its saved funds
    fund =
        r"^period 3: the funds RegionA saves apart \(\S+\) exceed its owned capital income \(\S+\), so its other income pays for them; depreciation_fund = :benchmark holds the fund at replacement cost, and :rental scales it with capital income$"
    go(w) = (reset_model!(mm); test_warns(() -> run_dynamics(mm, dynoff(n_periods = 3,
        report_detail = :extended, sector_accounts = true,
        export_demand = (r, t) -> t >= 2 && r == a ? w : 1.0)), fund))
    rs = go(1e-6)
    xs = value(mm.m[:XA][a])
    rz = go(0.0)
    @test nrow(rs.agg) == nrow(rz.agg) == 3
    # measured 5.6e-6 against an exact zero, which the near-zero rows report
    @test 0 < xs < 1e-5 && value(mm.m[:XA][a]) == 0
    @test "XA[$a]" in first.(_zero_rows(mm.m))
    # measured 1.7e-6 apart; every reported number finite
    @test isapprox(rz.regional.gdp, rs.regional.gdp; rtol = 1e-5)
    @test isapprox(rz.sectoral.output, rs.sectoral.output; rtol = 1e-5)
    for f in (rz.agg, rz.regional, rz.sectoral), c in eachcol(f)
        eltype(c) <: Real && @test all(isfinite, c)
    end
end

@testset "the parameter continuation carries a large world-price step" begin
    d = load_data(datadir("small_one_region"))
    pw(v) = dynoff(n_periods = 3, pwm = (s, t) -> t >= 2 ? v : 1.0, solve_continuation = :none)
    pwc(v) = dynoff(n_periods = 3, pwm = (s, t) -> t >= 2 ? v : 1.0,
                    solve_continuation = :parameters)
    for mo in (ModelOptions(), ruleopts())
        mm = build(d, mo)
        rc = run_dynamics(mm, pwc(1.2))
        @test nrow(rc.agg) == 3
        xs = all_variables(jump_model(mm.m))
        v0 = value.(xs)
        set_start_value.(xs, v0)
        @test _solve!(mm.m, PeriodStat()) == LOCALLY_SOLVED
        @test maximum(abs.(value.(xs) .- v0) ./ max.(abs.(v0), 1.0)) < 1e-8
        rn = @test_logs (:warn,
                         r"^period 2: [A-Z_]+; trajectory truncated at period 1$") run_dynamics(
            build(d, mo), pw(1.2))
        @test nrow(rn.agg) < 3
        # separate builds differ in the last bits, so the frames agree to solver precision
        a = run_dynamics(build(d, mo), pw(1.05))
        b = run_dynamics(build(d, mo), pwc(1.05))
        @test a.status.solves == b.status.solves
        for k in (:agg, :regional, :sectoral)
            @test all(all(isapprox.(a[k][!, c], b[k][!, c]; rtol = 1e-9, atol = 1e-9,
                                    nans = true))
                      for c in names(a[k]) if eltype(a[k][!, c]) <: Real)
        end
    end
    @test_throws unknown_value(:solve_continuation, :drivers) run_dynamics(
        build(d, ModelOptions()), dynoff(n_periods = 2, solve_continuation = :drivers))
end

@testset "the steer meets its gap against the twin within the period" begin
    de = load_data(datadir("small_open"))
    on, oreg = ModelOptions(), ModelOptions(public_agents = :regional)
    pulse = (s, t) -> t == 3 ? 1.02 : 1.0
    up, down = (s, t) -> t >= 3 ? 1.1 : 1.0, (s, t) -> t >= 3 ? 0.9 : 1.0
    rev = (s, t) -> 3 <= t <= 12 ? 0.9 : t >= 13 ? 1.1 : 1.0
    dy(ph; kw...) = DynOptions(; n_periods = 40, phil = ph, report_detail = :extended,
                               debt_feedback = :path, kw...)
    # within tolerance: each agent's largest gap over its own stock
    gr(dd, o, y) = (dc = steered(build(dd, o), y); within(dc) && all(steer_miss(dc) .<= 1.7e-10))
    for (o, ph) in ((on, up), (on, down), (on, pulse), (on, rev), (oreg, up), (oreg, down),
                    (oreg, pulse))
        @test gr(de, o, dy(ph))
    end
    # a carbon tax of 3 per cent of output value from period 3, priced in no copy
    oc = ModelOptions(carbon = :tax)
    bc = build(de, oc)
    pt = 0.03 * sum(bc.d.x0) / sum(carbon_out(bc.d, bc.opts))
    @test gr(de, oc, dy((s, t) -> 1.0; carbon_price = (s, t) -> t >= 3 ? pt : 0.0))
    # with a coupon and capital accumulating, the twin holds capital, ownership and equity flow
    dp = load_data(datadir("example_small"))
    po = ModelOptions(trade = :mrio, public_agents = :regional, nfa_interest_incidence = :paid,
                      tax_incidence = :source_region, new_capital_ownership = :saving)
    yo = DynOptions(n_periods = 40, capital_accum = true, phil = pulse, report_detail = :extended,
                    nfa_basis = :current_account, debt_interest = 0.02, debt_feedback = :path)
    # the prior hold leaves ownership free in the twin and the copies, so the steer moves
    yc = _with(yo; measurement_hold = :capital)
    @test gr(dp, po, yo) && gr(dp, po, yc)
    @test !isequal(run_cached(build(dp, po), yo).regional, run_cached(build(dp, po), yc).regional)
    # an error in the twin's period stops the run as an error in its own period does
    rl = ruleopts(public_agents = :regional)
    yt = DynOptions(n_periods = 4, nfa_interest = 0.02, nfa_feedback = :consumption,
                    nfa_feedback_speed = 1.0, debt_interest = 0.02, debt_feedback = :path)
    dt = _start_run(build(dp, rl), yt; measured = cached_measurement(build(dp, rl), yt))
    dt.steer_twin[].nfa .= [-1e6, 1e6, 0.0]
    @test_throws RunStop("period 2: the spending out of the foreign stock and the interest \
        on the stocks take RegionA's consumption target below the rule's floor; lower \
        nfa_feedback_speed; lower the interest or opening stocks") foreach(t -> _period!(dt, t),
                                                                              1:4)
    # a twin that does not solve truncates the run, its status on the period's row
    yu = dy((s, t) -> t >= 2 ? 1.1 : 1.0)
    for t0 in (2, 1)
        dc = _start_run(build(de, on), yu; measured = cached_measurement(build(de, on), yu))
        t0 == 2 && _period!(dc, 1)
        tw = dc.steer_twin[]
        set_attribute(jump_model(tw.M), "major_iteration_limit", 0)
        t0 == 1 && _displace_starts!(tw.M)
        twin = Regex("^period $t0: the steer's unsteered twin, \
                      against which its gap is read, does not solve")
        cont = t0 == 2 ? (r"^period 2: the parameter continuation reached ",) : ()
        ok = test_warns(() -> _period!(dc, t0), twin, cont...)
        @test !ok && nrow(dc.agg) == 1 && nrow(dc.stat) == t0
        @test dc.stat.twin_status[t0] == "ITERATION_LIMIT"
        # checked before the run's period, which is then not solved
        t0 == 2 && @test dc.stat.solves[2] == 0 && dc.stat.status[2] == "ITERATION_LIMIT"
    end
    # a measurement given without the steer's return, for a run that steers, is refused
    @test_throws r"carries no steer return" run_dynamics(build(dp, rl), yt;
        measured = (; cached_measurement(build(dp, rl), yt).nfa, steer = nothing))
end

@testset "the household's foreign-savings lever, an extended regional column" begin
    d = load_data(datadir("example_small"))
    cp = 0.5 * 0.25 / maximum(d.co2 ./ d.x0)
    ok = (LOAD_NOTES..., AUTO_EMISSIONS...)
    function reg(o; kw...)
        dy = dynoff(; n_periods = 3, carbon_price = (s, t) -> t >= 2 ? cp : 0.0, kw...)
        return test_warns(() -> run_dynamics(build(d, o), dy); allow = ok).regional
    end
    peg(scope) = ModelOptions(baseline_scale = true, carbon = :tax,
                              external = fixed_foreign_savings(; scope))
    # per region the lever is income less spending less saving: measured 1.5e-16 of spending
    g = reg(peg(:regional); report_detail = :extended)
    f = g.foreign_savings
    @test maximum(abs, g.income .- g.consumption .- g.savings .+ f) <=
          1e-15 * maximum(abs, g.consumption)
    # the levers move from period 2, RegionA -960347 over its price, and at prices sum to zero
    nom = reshape(f .* g.consumer_price, length(d.regions), :)
    @test all(iszero, nom[:, 1]) && all(>(1e5), abs.(nom[:, 2:end]))
    @test all(abs(sum(c)) <= 1e-15 * maximum(abs, c) for c in eachcol(nom))
    # the national lever is RoW's endowment, none of a household's; with no peg there is none
    @test all(iszero, reg(peg(:auto); report_detail = :extended).foreign_savings)
    @test all(iszero, reg(ModelOptions(carbon = :tax); report_detail = :extended).foreign_savings)
    @test "foreign_savings" ∉ names(reg(peg(:regional)))
end

@testset "the lever's incidence: each part lands on its budget, the peg holds" begin
    d = load_data(datadir("example_small"))
    cp = 0.25 * 0.25 / maximum(d.co2 ./ d.x0)
    Rg = d.regions
    pb = public_budgets(d, ModelOptions(public_agents = :regional))
    ib = pb.i .- pb.di
    for inc in (:investment, 0.5, :absorption)
        o = ModelOptions(public_agents = :regional, baseline_scale = true, carbon = :tax,
                         external = fixed_foreign_savings(scope = :regional, incidence = inc))
        mm = build(d, o)
        th = lever_shares(d, mm.opts)
        @test th == (inc === :investment ? ones(3) : inc === :absorption ?
                     ib ./ (d.c0_r .+ ib) : fill(0.5, 3))
        r = test_warns(() -> run_dynamics(mm, dynoff(n_periods = 3, report_detail = :extended,
                           carbon_price = (s, t) -> t >= 2 ? cp : 0.0)))
        M = mm.m
        fs = [x == Rg[end] ? -sum(value(M[:FSAV][y]) for y in Rg[1:(end - 1)]) :
              value(M[:FSAV][x]) for x in Rg]
        # RegionA gives up 300000 (all on investment) to 373000 (absorption) of 424000 at home
        @test all(<(-2.9e5), fs[1:1]) && fs[3] > 4e5
        # household = CBUD + its part, investor = IBUD + its part: measured 1.1e-14 of the lever
        for (i, x) in enumerate(Rg)
            @test abs(value(M[:HH][x]) - value(M[:CBUD][x]) - (1 - th[i]) * fs[i]) <=
                  1e-13 * abs(fs[i])
            @test abs(value(M[:INVEST][x]) - value(M[:IBUD][x]) - th[i] * fs[i]) <=
                  1e-13 * abs(fs[i])
        end
        g = r.regional[r.regional.period .== 3, :]
        pc, pinv = g.consumer_price, [value(M[:PINV][x]) for x in Rg]
        # the residual's own index pegs the others': spread 1.0e-15
        @test maximum(g.cpi) - minimum(g.cpi) <= 1e-14
        # the household's identity carries its part alone: 1.6e-16 of consumption
        @test maximum(abs, g.income .- g.consumption .- g.savings .+ (1 .- th) .* fs ./ pc) <=
              1e-15 * maximum(g.consumption)
        # each part at the price of what it buys; investment at PINV is the investor's budget
        @test g.foreign_savings == (1 .- th) .* fs ./ pc .+ th .* fs ./ pinv
        @test maximum(abs, g.investment .* pinv .- [value(M[:INVEST][x]) for x in Rg]) <=
              1e-13 * maximum(abs, g.investment .* pinv)
    end
end

@testset "the lever's incidence: refusals, and the household's given explicitly" begin
    d = load_data(datadir("example_small"))
    ffs(; kw...) = fixed_foreign_savings(; scope = :regional, kw...)
    REGP = (public_agents = :regional,)
    msg(o) = (try build(d, o); "" catch e; e isa Refusal ? e.msg : rethrow() end)
    @test msg(ModelOptions(; REGP..., external = ffs(incidence = 1.5))) == "external \
        incidence = 1.5 is the share of each region's foreign-savings lever its investor \
        spends; give a number in [0, 1]"
    @test msg(ModelOptions(; REGP..., external = ffs(incidence = :nope))) ==
          "unknown external_incidence :nope; pick from :household, :investment, :absorption"
    @test msg(ModelOptions(; REGP..., external = fixed_foreign_savings(incidence = 1.0))) ==
          "external incidence = 1.0 puts a share of the lever on investment, which needs a \
          per-region lever; set external scope = :regional, or drop it"
    @test msg(ModelOptions(; REGP..., investment = :saving,
                           external = ffs(incidence = 0.5))) == "external incidence = 0.5 \
          puts a share of the lever on investment, which needs a per-region lever; set \
          investment = :budget and external scope = :regional, or drop it"
    # measured: one investor stalls the continuation at period 2 under either balance
    for ext in (ffs(incidence = :absorption),
                fixed_real_exchange(scope = :regional, incidence = :absorption))
        @test msg(ModelOptions(external = ext)) == "external incidence = :absorption puts each \
            region's lever on its own investor, and public_agents = :national builds one for \
            all; set public_agents = :regional"
    end
    # measured: the stock's scale reaches zero at period 2 under either stock rule
    @test msg(ModelOptions(; REGP..., capital_supply = :return,
                           external = ffs(incidence = :investment))) == "external \
    incidence = :investment adds the lever to investment, which return_investment = \
    :steady_state sets from the stock, offsetting it; set incidence = :household or \
    return_investment = :rule"
    @test msg(ModelOptions(; REGP..., capital_market = :regional,
                           return_investment = :replacement,
                           external = ffs(incidence = 0.25))) == "external incidence = 0.25 \
        adds the lever to investment, which return_investment = :replacement sets from the \
        stock, offsetting it; set incidence = :household or drop return_investment"
    @test msg(ModelOptions(; REGP..., external = ffs(financing = :equity))) == "external \
        financing = :equity sets who owns what the investor's part of the lever buys, and \
        incidence = :household gives the investor none; drop it"
    @test msg(ModelOptions(; REGP..., external = ffs(incidence = 1.0, financing = :nope))) ==
          "unknown external_financing :nope; pick from :debt, :equity"
    # a solved return with investment by rule takes the lever: budget plus lever, peg held
    mk = build(d, ModelOptions(; REGP..., capital_supply = :return, return_investment = :rule,
                               baseline_scale = true, carbon = :tax,
                               external = ffs(incidence = :investment)))
    cp = 0.25 * 0.25 / maximum(d.co2 ./ d.x0)
    rk = run_dynamics(mk, dynoff(n_periods = 3, carbon_price = (s, t) -> t >= 2 ? cp : 0.0))
    @test nrow(rk.agg) == 3
    fa = value(mk.m[:FSAV]["RegionA"])
    @test fa < -1e5 && abs(value(mk.m[:INVEST]["RegionA"]) - value(mk.m[:IBUD]["RegionA"]) -
                           fa) <= 1e-13 * abs(fa)
    # the household's incidence, named or as the number zero, is the default bit for bit
    run(inc) = run_dynamics(build(d, ModelOptions(; REGP..., carbon = :tax,
        external = inc === nothing ? ffs() : ffs(incidence = inc))), dynoff(n_periods = 3,
        report_detail = :extended, carbon_price = (s, t) -> t >= 2 ? cp : 0.0))
    r0 = run(nothing)
    for inc in (:household, 0.0)
        ri = run(inc)
        @test all(isequal(getfield(r0, k), getfield(ri, k)) for k in propertynames(r0))
    end
    # a share given as any real number is that number; NaN is none
    @test ExternalClosure(incidence = 1).incidence === 1.0
    @test fixed_real_exchange(incidence = 0).incidence === 0.0
    @test fixed_foreign_savings(incidence = 1 // 2).incidence === 0.5
    for (a, b) in ((1, :investment), (0, :household), (1 // 2, 0.5))
        ra, rb = run(a), run(b)
        @test all(isequal(getfield(ra, k), getfield(rb, k)) for k in propertynames(rb))
    end
    @test msg(ModelOptions(; REGP..., external = ffs(incidence = NaN))) == "external \
        incidence = NaN is the share of each region's foreign-savings lever its investor \
        spends; give a number in [0, 1]"
end
