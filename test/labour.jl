@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "wage-setting closure regimes" begin
    d = load_data(datadir("tiny"))
    shock = dynoff(n_periods = 6, epsilon = (r, t) -> 2 <= t <= 4 ? 0.2 : 0.0)
    function regime(lc)
        base = run_dynamics(build(d, ModelOptions(labour = lc)), dynoff(n_periods = 4))
        @test all(isapprox.(base.agg.gdp, 1.0; atol = 1e-7))
        @test all(isapprox.(base.regional.unemployment, lc.ur0; atol = 1e-7))
        run_dynamics(build(d, ModelOptions(labour = lc)), shock)
    end
    fnw = regime(fixed_nominal_wage())
    rwc = regime(real_wage_curve())
    empdrop(r) = 1 - minimum(r.regional.employment) / r.regional.employment[1]
    wagedrop(r) = 1 - minimum(r.regional.wage) / r.regional.wage[1]
    @test empdrop(fnw) > empdrop(rwc)      # fixed wage → adjustment on employment
    @test wagedrop(rwc) > wagedrop(fnw)    # wage curve → adjustment on the wage
    @test wagedrop(fnw) < 1e-6             # nominal wage truly fixed
end

@testset "sector labour shares drift at hire and fire speeds" begin
    d = load_data(datadir("tiny"))
    s1 = d.sectors[1]
    n = length(d.sectors)
    mm = build(d, ModelOptions(labour_mobility = :cet, esub_lab_cet = 1.5))
    go(; T = 6, kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = T; kw...)))
    lam(s) = value(mm.m[:LSCJ][s])
    shock = (s, t) -> (s == s1 && 2 <= t <= 3) ? 1.2 : 1.0
    ri = go(phil = shock)
    @test go(labour_reallocation = :partial, phil = shock).sectoral.output ≈ ri.sectoral.output
    # nonzero speeds leave the benchmark alone, since every sector wage equals the index
    rb = go(labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5)
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-8))
    @test all(isapprox(lam(s), 1.0; atol = 1e-10) for s in d.sectors)
    # under the shock the shares move, and return once it is withdrawn
    r4 = go(T = 4, labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5,
            phil = shock)
    l4 = lam(s1)
    r6 = go(labour_reallocation = :partial, hire_speed = 0.3, fire_speed = 0.5, phil = shock)
    l6 = lam(s1)
    @test abs(log(l4)) > 1e-4 && abs(log(l6)) < abs(log(l4))
    @test !isapprox(r6.sectoral.output[3n + 1], ri.sectoral.output[3n + 1]; rtol = 1e-6)
    # hiring moves the sectors whose wage is above the index, firing those below
    go(T = 3, labour_reallocation = :partial, hire_speed = 0.5, fire_speed = 0.0, phil = shock)
    up = [s for s in d.sectors if lam(s) > 1 + 1e-9]
    @test !isempty(up) && all(lam(s) >= 1 - 1e-9 for s in d.sectors)
    go(T = 3, labour_reallocation = :partial, hire_speed = 0.0, fire_speed = 0.5, phil = shock)
    down = [s for s in d.sectors if lam(s) < 1 - 1e-9]
    @test !isempty(down) && all(lam(s) <= 1 + 1e-9 for s in d.sectors)
    @test isempty(intersect(up, down)) && (s1 in up) != (s1 in down)
    @test_throws Refusal go(labour_reallocation = :partial,
                                   hire_speed = fill(0.3, n - 1))
    @test_throws Refusal go(hire_speed = 0.3)
    @test_throws Refusal run_dynamics(build(d, ModelOptions()),
                                             dynoff(n_periods = 2, labour_reallocation = :partial))
    @test_logs (:warn, r"twice the labour transformation") match_mode = :any go(
        T = 2, labour_reallocation = :partial, hire_speed = 4.0)
end

@testset "homogeneity of the within-period system" begin
    # WINT is degree zero, so within a period the criterion is sigma = 1 alone
    d = load_data(datadir("tiny"))
    # the realised rule is a nominal level, so the real deficit keeps the system homogeneous
    mm = build(d, ModelOptions(deficit_closure = :real))
    out() = [value(mm.m[:Y][s]) for s in d.sectors]
    function dev(lc)
        reset_model!(mm)
        set_labour!(mm, lc)
        run_dynamics(mm, dynoff(n_periods = 1))
        y0 = out()
        fix(mm.m[:PFX], 2.0)
        solve!(mm.m, cumulative_iteration_limit = SOLVE_ITERATION_LIMIT)
        y1 = out()
        fix(mm.m[:PFX], 1.0)
        return maximum(abs.(y1 .- y0))
    end
    for lc in (LabourClosure(), real_wage_curve(), fixed_real_wage())
        @test dev(lc) < 1e-8
    end
    for lc in (fixed_nominal_wage(), nominal_wage_curve())
        @test dev(lc) > 1e-4
    end
    # value() reports the last solve, so the restore is proved by a fresh run
    reset_model!(mm)
    set_labour!(mm, LabourClosure())
    @test all(isapprox.(run_dynamics(mm, dynoff(n_periods = 1)).agg.gdp, 1.0; atol = 1e-7))
end

@testset "wage-intercept and exchange-price paths" begin
    d = load_data(datadir("tiny2"))
    RA, RB = d.regions
    shift(x) = (r, k, t) -> r == RA && t >= 2 ? x : 1.0
    go(lc, dyn; kw...) = run_dynamics(build(d, ModelOptions(; labour = lc, kw...)), dyn)
    reg(res, r, c) = res.regional[res.regional.region .== r, c]
    at(res, f, t) = getproperty(res, f)[getproperty(res, f).period .== t, :]
    base = go(fixed_nominal_wage(), dynoff(n_periods = 3))
    up = go(fixed_nominal_wage(), dynoff(n_periods = 3, wint = shift(1.01)))
    @test all(isapprox.(reg(up, RA, :wage)[2:end], 1.01; rtol = 1e-8))
    @test all(isapprox.(reg(up, RB, :wage), 1.0; rtol = 1e-8))
    @test all(reg(up, RA, :employment)[2:end] .< reg(base, RA, :employment)[2:end])
    @test at(up, :regional, 1).employment == at(base, :regional, 1).employment
    @test at(up, :sectoral, 1).output == at(base, :sectoral, 1).output
    dl(res, b = base) = log(reg(res, RA, :employment)[2] / reg(b, RA, :employment)[2])
    up2 = go(fixed_nominal_wage(), dynoff(n_periods = 2, wint = shift(1.02)))
    dn = go(fixed_nominal_wage(), dynoff(n_periods = 2, wint = shift(0.99)))
    @test 1.8 < dl(up2) / dl(up) < 2.2
    @test dl(up) < 0 < dl(dn)
    big = go(fixed_nominal_wage(), dynoff(n_periods = 2, wint = shift(1.10)))
    @test maximum(big.regional.period) == 2
    @test big.status.solves[2] == 2
    @test isapprox(reg(big, RA, :wage)[2], 1.10; rtol = 1e-8)
    @test 9 < dl(big) / dl(up) < 11
    cb = go(nominal_wage_curve(), dynoff(n_periods = 2))
    cv = go(nominal_wage_curve(), dynoff(n_periods = 2, wint = shift(1.01)))
    @test 1 < reg(cv, RA, :wage)[2] / reg(cb, RA, :wage)[2] < 1.01
    @test dl(up) < dl(cv, cb) < 0

    # a change of units in the period of the shift; later lags reprice budgets held in forex
    mh = build(d, ModelOptions(labour = fixed_nominal_wage(), deficit_closure = :real))
    hrun(; kw...) = (reset_model!(mh); run_dynamics(mh, dynoff(; n_periods = 2, kw...)))
    lvl = t -> t >= 2 ? 1.01 : 1.0
    h0 = hrun()
    h1 = hrun(wint = (r, k, t) -> lvl(t), pfx = lvl)
    hp = hrun(pfx = lvl)
    @test fix_value(MPSGE.get_variable(reset_model!(mh).m[:PFX])) == 1.0
    emp(x) = at(x, :regional, 2).employment
    out(x) = at(x, :sectoral, 2).output
    @test maximum(abs.(emp(h1) ./ emp(h0) .- 1)) < 1e-6
    @test maximum(abs.(out(h1) .- out(h0))) < 1e-6
    @test maximum(abs.(out(hp) .- out(h0))) > 1e-4
    # the benchmark restores the exchange price a previous run moved
    @test isapprox(hrun().sectoral.output, h0.sectoral.output; atol = 1e-8)

    sk = ModelOptions(skills = true, labour_slack = :by_skill, labour = fixed_nominal_wage())
    k1 = d.skills[1]
    rs = run_dynamics(build(d, sk), dynoff(n_periods = 2,
        wint = (r, k, t) -> r == RA && k == k1 && t >= 2 ? 1.01 : 1.0))
    for x in eachrow(at(rs, :skill, 2))
        @test isapprox(x.wage, (x.region, x.skill) == (RA, k1) ? 1.01 : 1.0; rtol = 1e-8)
    end

    @test_throws r"one intercept" run_dynamics(build(d, ModelOptions()), dynoff(n_periods = 2,
        wint = (r, k, t) -> k == k1 && t >= 2 ? 1.01 : 1.0))
    @test_throws r"without a wage curve" run_dynamics(
        build(d, ModelOptions(behavioural_regions = [RA])),
        dynoff(n_periods = 2, wint = (r, k, t) -> r == RB && t >= 2 ? 1.01 : 1.0))
    @test_throws r"must be positive" run_dynamics(build(d, ModelOptions()),
        dynoff(n_periods = 2, pfx = t -> t >= 2 ? 0.0 : 1.0))
end

@testset "per-skill unemployment and wage curves" begin
    d = load_data(datadir("example_big"))
    Rg = d.regions
    mopt(; kw...) = ModelOptions(trade = :mrio, skills = true; kw...)
    heads0 = [sum(d.emp0_skill[sectors_in(d, r), :]) for r in eachindex(Rg)]
    cut = dynoff(n_periods = 3,
        lref_skill = (r, k, t) -> (r == "RegionB" && k == "low" && t >= 2) ? 0.9 : 1.0)
    pls(mm, r, k) = value(mm.m[:PLS][r, k])
    urs(mm, r, k) = value(mm.m[:URS][r, k])

    # the default path is untouched: skills alone still replicates, heads reported
    rb = run_dynamics(build(d, mopt()), dynoff(n_periods = 3))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-6))
    @test isapprox(rb.regional.heads[1:length(Rg)], heads0; rtol = 1e-6)
    if hasfixture("tiny")
        rt = run_dynamics(build(load_data(datadir("tiny")), ModelOptions()),
                          dynoff(n_periods = 1))
        @test all(iszero, rt.regional.heads)    # no heads in the legacy schema
    end

    # :by_skill, zero shocks: replication, URS at ur0 per (region, skill)
    @test !_same_opts(mopt(), mopt(labour_slack = :by_skill))
    bys = build(d, mopt(labour_slack = :by_skill))
    rz = run_dynamics(bys, dynoff(n_periods = 3))
    @test all(isapprox.(rz.sectoral.output, 1.0; atol = 1e-6))
    for r in Rg, k in SKILLS
        @test isapprox(urs(bys, r, k), UR0_DEFAULT; atol = 1e-6)
    end
    @test isapprox(rz.regional.heads[1:length(Rg)], heads0; rtol = 1e-6)
    @test all(isapprox.(rz.regional.unemployment, UR0_DEFAULT; atol = 1e-6))

    # a low-skill supply cut in RegionB lands on (RegionB, low) and nowhere else
    reset_model!(bys)
    rc = run_dynamics(bys, cut)
    dlow = pls(bys, "RegionB", "low") - 1
    ulow = UR0_DEFAULT - urs(bys, "RegionB", "low")
    @test dlow > 0 && ulow > 0              # its own wage rises, its own slack tightens
    for r in Rg, k in SKILLS
        (r, k) == ("RegionB", "low") && continue
        @test abs(pls(bys, r, k) - 1) < 0.2 * dlow
        @test abs(urs(bys, r, k) - UR0_DEFAULT) < 0.2 * ulow
    end
    frh = rc.regional.heads[findfirst(==("RegionB"), Rg):length(Rg):end]
    @test frh[2] < 0.997 * frh[1]           # RegionB heads fall with the cut
    for (ri, r) in enumerate(Rg)
        r == "RegionB" && continue
        h = rc.regional.heads[ri:length(Rg):end]
        @test isapprox(h[3], h[1]; rtol = 1e-3)
    end

    # per-skill ur0/beta vectors act; the scalar forms are unchanged
    v = build(d, mopt(labour_slack = :by_skill,
                      labour = LabourClosure(ur0 = [0.03, 0.05, 0.08])))
    rv = run_dynamics(v, dynoff(n_periods = 2))
    @test all(isapprox.(rv.sectoral.output, 1.0; atol = 1e-6))
    for r in Rg
        @test isapprox([urs(v, r, k) for k in SKILLS], [0.03, 0.05, 0.08]; atol = 1e-6)
    end
    s2 = build(d, mopt(labour_slack = :by_skill,
                       labour = LabourClosure(beta = [0.1, 0.1, 0.1])))
    @test isapprox(run_dynamics(s2, cut).sectoral.output, rc.sectoral.output;
                   rtol = 1e-6)             # vector beta == broadcast scalar
    bh = build(d, mopt(labour_slack = :by_skill,
                       labour = LabourClosure(beta = [1.0, 0.1, 0.1])))
    run_dynamics(bh, cut)
    @test pls(bh, "RegionB", "low") > pls(bys, "RegionB", "low")   # steeper curve: more wage,
    @test abs(urs(bh, "RegionB", "low") - UR0_DEFAULT) <      # less unemployment movement
          0.5 * abs(urs(bys, "RegionB", "low") - UR0_DEFAULT)

    # error paths
    @test_throws Refusal build(d, ModelOptions(trade = :mrio,
        labour_slack = :by_skill))          # per-skill slack with no skills
    @test_throws Refusal build(d, mopt(labour_slack = :nope))
    @test_throws Refusal build(d, mopt(labour_slack = :by_skill,
        labour = LabourClosure(ur0 = [0.05, 0.05])))     # bad vector length
    @test_throws Refusal build(d, mopt(       # length 3 against 4 regions
        labour = LabourClosure(beta = [0.1, 0.1, 0.1])))
    plain = build(d, ModelOptions(trade = :mrio))
    @test_throws Refusal run_dynamics(plain, dynoff(n_periods = 2,
        lref_skill = (r, k, t) -> t >= 2 ? 0.9 : 1.0))   # loud, not ignored

    # composes with regional public agents and the carbon tax
    comp = build(d, mopt(labour_slack = :by_skill, public_agents = :regional,
                         carbon = :tax))
    rcp = run_dynamics(comp, dynoff(n_periods = 3))
    @test all(isapprox.(rcp.sectoral.output, 1.0; atol = 1e-6))
end

@testset "per-region ur0 and the wage-setting deflator" begin
    dp = load_data(datadir("example_small"))
    dt = load_data(datadir("tiny"))
    u = [0.031, 0.084, 0.06]                       # RegionA, RegionB, RoW
    @test dp.regions == ["RegionA", "RegionB", "RoW"]

    # a per-region rate replicates and is what the frame reports
    mr = build(dp, ModelOptions(trade = :mrio, labour = LabourClosure(ur0 = u)))
    rr = run_dynamics(mr, dynoff(n_periods = 2))
    @test all(isapprox.(rr.sectoral.output, 1.0; atol = 1e-8))
    @test isapprox(rr.regional.unemployment[1:3], u; atol = 1e-7)
    @test !_same_opts(ModelOptions(trade = :mrio),
                      ModelOptions(trade = :mrio, labour = LabourClosure(ur0 = u)))

    # ur0 sizes the response: the same shock at a higher benchmark rate costs more jobs
    shock = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.6 : 0.0,
                   closure = Dict(dt.regions[1] => :scarred))
    loss(x) = (e = run_dynamics(build(dt, ruleopts(labour = LabourClosure(ur0 = x))),
                                shock).regional.employment; 1 - minimum(e) / e[1])
    hasfixture("tiny") && @test loss(0.084) > 1.5 * loss(0.031)

    # a (region, skill) matrix keys both axes
    de = load_data(datadir("example_big"))
    U = repeat([0.08, 0.04, 0.05, 0.06], 1, 3) .* [1.4 1.0 0.7]
    mm = build(de, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                labour = LabourClosure(ur0 = U)))
    rm = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(rm.sectoral.output, 1.0; atol = 1e-6))
    for (ri, r) in enumerate(de.regions), (ki, k) in enumerate(SKILLS)
        @test isapprox(value(mm.m[:URS][r, k]), U[ri, ki]; atol = 1e-6)
    end
    # every tier sits on its own benchmark, so the reported heads match a flat run
    rf = run_dynamics(build(de, ModelOptions(trade = :mrio, skills = true,
                            labour_slack = :by_skill)), dynoff(n_periods = 2))
    @test isapprox(rm.regional.heads, rf.regional.heads; rtol = 1e-9)

    # the deflator: :consumer_price replicates, and is a distinct model
    mc = build(dt, ModelOptions(labour = LabourClosure(deflator = :consumer_price)))
    @test all(isapprox.(run_dynamics(mc, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-8))
    @test !_same_opts(ModelOptions(),
                      ModelOptions(labour = LabourClosure(deflator = :consumer_price)))

    # under les the consumer price is a third index again, and still replicates
    dl = load_data(datadir("tiny"), les = true)
    ml = build(dl, ModelOptions(les = true,
                                labour = LabourClosure(deflator = :consumer_price)))
    @test all(isapprox.(run_dynamics(ml, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-8))

    # a VAT-financed consolidation reaches wage setting only under :consumer_price
    vat(defl) = (m = build(dt, ModelOptions(fiscal = :balanced, fiscal_instrument = :tc,
                                       labour = LabourClosure(deflator = defl)));
                 s = run_dynamics(m, dynoff(n_periods = 3,
                        gdef_path = (r, t) -> t >= 2 ? 0.0 : dt.govdef0)).regional;
                 s.unemployment[end] - s.unemployment[1])
    @test vat(:consumer_price) > 3 * abs(vat(:cpi))     # dearer basket, higher wage claims

    # the deflator also enters the wage-intercept recursion, which needs alpha > 0
    lag(defl) = run_dynamics(build(dt, ModelOptions(labour = LabourClosure(alpha = 0.5,
                                       gamma = 1.0, deflator = defl))),
                             dynoff(n_periods = 4,
                                    epsilon = (r, t) -> 2 <= t <= 3 ? 0.6 : 0.0)
                            ).regional.unemployment
    @test !isapprox(lag(:cpi), lag(:consumer_price); atol = 1e-6)

    # gamma reaches the model only through the lagged deflator, so it must move the path
    wint(g) = run_dynamics(build(dt, ModelOptions(labour = LabourClosure(alpha = 0.5,
                                   gamma = g, deflator = :consumer_price))),
                           dynoff(n_periods = 4,
                                  epsilon = (r, t) -> 2 <= t <= 3 ? 0.6 : 0.0)
                          ).regional.unemployment
    @test !isapprox(wint(0.0), wint(1.0); atol = 1e-6)

    # the frame carries both candidate deflators, so either wage curve can be reproduced
    rw = run_dynamics(build(dt, ModelOptions(labour = LabourClosure(
                                deflator = :consumer_price))),
                      dynoff(n_periods = 3,
                             epsilon = (r, t) -> t == 2 ? 0.6 : 0.0)).regional
    @test !isapprox(rw.consumer_price, rw.cpi; atol = 1e-6)

    # both are structural: a built model refuses either
    ms = build(dt, ModelOptions())
    @test_throws Refusal set_labour!(ms, LabourClosure(ur0 = 0.07))
    @test_throws Refusal set_labour!(ms, LabourClosure(deflator = :consumer_price))

    # :data reads the observed rate, and replicates on it
    @test isapprox(de.ur_rate_r[1:3], [0.073, 0.031, 0.041]; atol = 1e-9)  # RegionB, RegionA, RegionC
    @test isnan(de.ur_rate_r[4])                                           # RoW: none
    md = build(de, ModelOptions(trade = :mrio, labour = LabourClosure(ur0 = :data)))
    rd = run_dynamics(md, dynoff(n_periods = 2))
    @test all(isapprox.(rd.sectoral.output, 1.0; atol = 1e-6))
    @test isapprox(rd.regional.unemployment[1:3], de.ur_rate_r[1:3]; atol = 1e-7)
    @test isapprox(rd.regional.unemployment[4], UR0_DEFAULT; atol = 1e-7)   # falls back

    # :data keys regions, not skills, when the slack is split by skill
    ds = build(de, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                labour = LabourClosure(ur0 = :data)))
    run_dynamics(ds, dynoff(n_periods = 2))
    for (ri, r) in enumerate(de.regions), k in SKILLS
        want = isnan(de.ur_rate_r[ri]) ? UR0_DEFAULT : de.ur_rate_r[ri]
        @test isapprox(value(ds.m[:URS][r, k]), want; atol = 1e-6)
    end

    # error paths
    @test_throws Refusal build(dt, ModelOptions(labour = LabourClosure(ur0 = :data)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(ur0 = [0.05, 0.05])))     # per-region, wrong length
    @test_throws Refusal build(dt, ModelOptions(labour = LabourClosure(ur0 = 0.0)))
    @test_throws Refusal build(dt, ModelOptions(labour = LabourClosure(ur0 = 1.0)))
    @test_throws Refusal build(dt,
        ModelOptions(labour = LabourClosure(ur0 = :nonsense)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,   # wrong size
        labour = LabourClosure(ur0 = [0.05 0.05 0.05; 0.05 0.05 0.05])))
    @test_throws Refusal build(dt,
        ModelOptions(labour = LabourClosure(deflator = :nope)))
    for bad in (LabourClosure(alpha = -0.1), LabourClosure(alpha = 1.5),
                LabourClosure(beta = -0.1), LabourClosure(gamma = 2.0),
                LabourClosure(sigma = -1.0))
        @test_throws Refusal build(dt, ModelOptions(labour = bad))
        @test_throws Refusal set_labour!(ms, bad)
    end
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour_slack = :by_skill, skills = true,
        labour = LabourClosure(beta = [0.1, -0.1, 0.1])))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,   # skill columns
        labour = LabourClosure(ur0 = [0.03 0.05 0.08; 0.03 0.05 0.08; 0.03 0.05 0.08])))
end

hasfixture("tiny") && @testset "labour market block" begin
    d1 = load_data(datadir("tiny"))
    d2 = load_data(datadir("tiny2"))
    r0 = d1.regions[1]
    RA, RB = d2.regions
    remp(res, r) = res.regional[res.regional.region .== r, :employment]
    eps1 = dynoff(n_periods = 3, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)

    # participation: a demand shock cuts the wage and labour force, so employment falls further
    @test !_same_opts(ModelOptions(), ModelOptions(participation = :elastic))
    mf = build(d1, ModelOptions())
    rf = run_dynamics(mf, eps1)
    mp = build(d1, ModelOptions(participation = :elastic))
    rp = run_dynamics(mp, dynoff(n_periods = 3))
    @test all(isapprox.(rp.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rp.agg.gdp, 1.0; atol = 1e-6))
    @test isapprox(value(mp.m[:PART][r0]), 1.0; atol = 1e-6)
    reset_model!(mp)
    re = run_dynamics(mp, eps1)
    @test value(mp.m[:PART][r0]) < 0.9997
    @test remp(re, r0)[end] < 0.9998 * remp(rf, r0)[end]
    # the shock ends at t = 3, so participation and employment recover in the fourth period
    p3 = value(mp.m[:PART][r0])
    eps4 = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)
    reset_model!(mp)
    r4 = run_dynamics(mp, eps4)
    @test p3 < value(mp.m[:PART][r0]) < 1 && remp(r4, r0)[4] > remp(r4, r0)[3]
    # the rule's lagged consumption carries the fall into the fourth period
    rfr = run_dynamics(build(d1, ruleopts()), eps4)
    mpr = build(d1, ruleopts(participation = :elastic))
    @test all(isapprox.(run_dynamics(mpr, dynoff(n_periods = 3)).sectoral.output, 1.0;
                        atol = 1e-6))
    reset_model!(mpr)
    rer = run_dynamics(mpr, eps4)
    @test value(mpr.m[:PART][r0]) < 0.9997
    @test remp(rer, r0)[end] < 0.9998 * remp(rfr, r0)[end]
    # per-tier participation: on one tier it is the regional form, and a tier shock moves its own
    dg = load_data(datadir("tiny"); skill_groups = ["all" => SKILLS])
    rge = run_dynamics(build(dg, ModelOptions(skills = true, participation = :elastic)), eps1)
    rgk = run_dynamics(build(dg, ModelOptions(skills = true, participation = :by_skill)), eps1)
    @test rgk.regional.employment ≈ rge.regional.employment rtol = 1e-10
    mk = build(d1, ModelOptions(skills = true, participation = :by_skill))
    partk(mm) = [value(mm.m[:PART][r0, k]) for k in d1.skills]
    rk = run_dynamics(mk, dynoff(n_periods = 3))
    @test all(isapprox.(rk.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(partk(mk), 1.0; atol = 1e-6))
    reset_model!(mk)
    run_dynamics(mk, dynoff(n_periods = 3,
        phils = (s, k, t) -> t >= 2 && k == d1.skills[end] ? 0.9 : 1.0))
    @test argmax(abs.(partk(mk) .- 1)) == length(d1.skills)

    # sectoral CET labour: one wage at benchmark, dispersed under a sector-specific shock
    @test !_same_opts(ModelOptions(), ModelOptions(labour_mobility = :cet))
    plj(mm) = [value(mm.m[:PLJ][i]) for i in 1:count(>(0), d1.l0)]
    mc = build(d1, ModelOptions(labour_mobility = :cet))
    rc = run_dynamics(mc, dynoff(n_periods = 3))
    @test all(isapprox.(rc.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rc.agg.gdp, 1.0; atol = 1e-6))
    @test all(isapprox.(plj(mc), 1.0; atol = 1e-6))
    sj = d1.sectors[argmax(d1.l0)]
    reset_model!(mc)
    rcs = run_dynamics(mc, dynoff(n_periods = 3,
        phil = (s, t) -> s == sj && t >= 2 ? 0.9 : 1.0))
    @test all(isapprox.(rcs.sectoral[rcs.sectoral.period .== 1, :output], 1.0;
                        atol = 1e-6))
    @test maximum(plj(mc)) - minimum(plj(mc)) > 0.01

    # flow migration: labour leaves the region whose wage falls; phil > 1 is the adverse shock
    sA = Set(d2.sectors[sectors_in(d2, 1)])
    philA = (s, t) -> s in sA && t >= 2 ? 1.1 : 1.0
    mig(np; kw...) = dynoff(; n_periods = np, migration = :flow,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05, kw...)
    # migration weights the pool by persons, which tiny2 lacks; heads equal to the wage bill
    d2h = load_data(fixture_with("tiny2", md -> nothing;
        frame! = df -> foreach(t -> df[!, "emp_$t"] = df[!, "l0_$t"], SKILLS)))
    m2 = build(d2h, ModelOptions())
    rr = run_dynamics(m2, mig(3))
    @test all(isapprox.(rr.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rr.agg.gdp, 1.0; atol = 1e-6))
    reset_model!(m2)
    rn = run_dynamics(m2, dynoff(n_periods = 4, phil = philA))
    @test rn.regional[rn.regional.region .== RA, :wage][end] < 0.99   # the signal
    reset_model!(m2)
    rm = run_dynamics(m2, mig(4, phil = philA))
    @test remp(rm, RA)[end] < 0.995 * remp(rn, RA)[end]
    @test remp(rm, RB)[end] > 1.0005 * remp(rn, RB)[end]
    reset_model!(m2)   # inflow with zero elasticities is a legitimate path
    ri = run_dynamics(m2, dynoff(n_periods = 3, migration = :flow,
        mig_inflow = (r, t) -> r == RA && t >= 2 ? 0.02 : 0.0))
    @test remp(ri, RA)[end] > 1.01 * remp(ri, RA)[1]

    # per-skill migration on per-skill wages, composed with skills x sectoral CET
    ms = build(d2h, ModelOptions(skills = true, labour_mobility = :cet))
    rs = run_dynamics(ms, dynoff(n_periods = 3, migration = :by_skill,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05))
    @test all(isapprox.(rs.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rs.agg.gdp, 1.0; atol = 1e-6))
    reset_model!(ms)
    bs0 = run_dynamics(ms, dynoff(n_periods = 4, phil = philA))
    reset_model!(ms)
    bs1 = run_dynamics(ms, dynoff(n_periods = 4, phil = philA,
        migration = :by_skill, mig_wage_elast = 0.05, mig_ur_elast = 0.05))
    @test remp(bs1, RA)[end] < 0.995 * remp(bs0, RA)[end]
    @test remp(bs1, RB)[end] > 1.0005 * remp(bs0, RB)[end]

    # error paths
    @test_throws Refusal run_dynamics(mf, dynoff(n_periods = 2,
        migration = :flow, mig_wage_elast = 1.0))       # one region
    @test_throws Refusal run_dynamics(m2, dynoff(n_periods = 2,
        migration = :by_skill, mig_wage_elast = 1.0))   # per-skill scales need skills
    @test_throws Refusal run_dynamics(m2, dynoff(n_periods = 2,
        migration = :nope))
    @test_throws Refusal build(d1, ModelOptions(participation = :nope))
    @test_throws Refusal build(d1, ModelOptions(part_elasticity = [0.1, 0.2]))
    @test_throws Refusal build(d1, ModelOptions(participation = :by_skill))   # needs skills
    @test_throws Refusal build(d1, ModelOptions(skills = true, participation = :by_skill,
                                                part_elasticity = ones(2, 2)))
    @test_throws Refusal build(d1, ModelOptions(skills = true, participation = :elastic,
                                                part_elasticity = ones(1, 3)))
    @test_throws Refusal build(d1, ModelOptions(labour_mobility = :nope))
end

@testset "labour mobility composes with KLEMS, the cell splice and regional public agents" begin
    dp = load_data(datadir("example_small"))
    for o in (ModelOptions(trade = :mrio, production = :klems, labour_mobility = :cet),
              ModelOptions(trade = :mrio, armington = :cell, labour_mobility = :cet),
              ModelOptions(trade = :mrio, participation = :elastic,
                           public_agents = :regional))
        r1 = run_dynamics(build(dp, o), dynoff(n_periods = 1))
        @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
    end
end

@testset "labour transformation elasticity keyed per (region, skill)" begin
    dp = load_data(datadir("example_small"))
    E = [0.5, 2.0, 1.0]
    mm = build(dp, ModelOptions(trade = :mrio, labour_mobility = :cet,
                                esub_lab_cet = E))
    # LTK is region-major, one tier without skills
    @test [value(MPSGE.elasticity(mm.m[:LT][i], :t)) for i in 1:3] == E
    rl = run_dynamics(mm, dynoff(n_periods = 2))
    @test all(isapprox.(rl.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(rl.agg.gdp, 1.0; atol = 1e-6))
    if hasfixture("tiny2")
        d2 = load_data(datadir("tiny2"))
        elm = [0.5 1.0 1.5; 2.0 2.5 3.0]
        ms = build(d2, ModelOptions(skills = true, labour_mobility = :cet,
                                    esub_lab_cet = elm))
        @test [value(MPSGE.elasticity(ms.m[:LT][i], :t)) for i in 1:6] == vec(elm')
        # a bare skill vector keys the tiers under labour_axis = :skill
        mk = build(d2, ModelOptions(skills = true, labour_mobility = :cet,
                                    esub_lab_cet = [0.5, 1.0, 1.5],
                                    labour = LabourClosure(labour_axis = :skill)))
        @test [value(MPSGE.elasticity(mk.m[:LT][i], :t)) for i in 1:6] ==
              [0.5, 1.0, 1.5, 0.5, 1.0, 1.5]
    end
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour_mobility = :cet, esub_lab_cet = [1.0, 2.0]))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour_mobility = :cet, esub_lab_cet = fill(1.5, 2, 2)))
end

@testset "migration pool scoped by mig_regions" begin
    dp = load_data(datadir("example_small"))
    mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve()))
    shk = (; epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0, anchor = :off)
    rs = run_dynamics(mm, dynoff(; n_periods = 3, migration = :flow,
        mig_regions = ["RegionA", "RegionB"], mig_wage_elast = 0.05, mig_ur_elast = 0.05,
        shk...))
    R = length(dp.regions)
    rowix = findfirst(==("RoW"), dp.regions)
    # the pool excludes RoW: its labour stock never moves
    @test all(rs.regional.mig_scale[rowix:R:end] .== 1.0)
    deix = findfirst(==("RegionA"), dp.regions)
    @test rs.regional.mig_scale[2R + deix] != 1.0
    reset_model!(mm)
    @test_throws Refusal run_dynamics(mm, dynoff(; n_periods = 2,
        migration = :flow, mig_regions = ["RegionA"], mig_wage_elast = 0.05, shk...))
    @test_throws Refusal run_dynamics(mm, dynoff(; n_periods = 2,
        migration = :flow, mig_regions = ["RegionA", "XX"], mig_wage_elast = 0.05, shk...))
    @test_throws Refusal run_dynamics(mm, dynoff(; n_periods = 2,
        mig_regions = ["RegionA", "RegionB"], shk...))
end

@testset "passive regions carry no labour-market apparatus" begin
    dp = load_data(datadir("example_small"))
    rowix = findfirst(==("RoW"), dp.regions)
    R = length(dp.regions)
    n = length(dp.sectors)
    eps = (r, t) -> (r == "RegionA" && t == 2) ? 0.05 : 0.0
    for pl in (:fixed, :elastic)
        mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve(),
            behavioural_regions = ["RegionA", "RegionB"], passive_labour = pl))
        @test_throws Exception mm.m[:UR]["RoW"]
        rp = run_dynamics(mm, dynoff(n_periods = 3, anchor = :off, epsilon = eps))
        @test all(isapprox.(rp.sectoral.output[1:n], 1.0; atol = 1e-6))
        @test all(rp.regional.unemployment[rowix:R:end] .== 0.0)
        emp = rp.regional.employment[rowix:R:end]
        pl == :fixed ? (@test emp[3] ≈ emp[1]) : (@test emp[3] != emp[1])
    end
    # a passive region's benchmark rate is reported wage-bill-weighted, like every other
    U = fill(0.05, R, 3); U[rowix, :] .= [0.02, 0.05, 0.11]
    mb = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
        behavioural_regions = ["RegionA", "RegionB"], labour = LabourClosure(ur0 = U)))
    rb = run_dynamics(mb, dynoff(n_periods = 1, passive_unemployment = :benchmark))
    wk = [sum(dp.l0_skill[sectors_in(dp, rowix), k]) for k in 1:3]
    @test rb.regional.unemployment[rowix] ≈ sum(wk .* U[rowix, :]) / sum(wk)
    @test !(rb.regional.unemployment[rowix] ≈ sum(U[rowix, :]) / 3)
    # the migration pool must not include a passive region
    mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve(),
        behavioural_regions = ["RegionA", "RegionB"]))
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 2,
        anchor = :off, migration = :flow, mig_regions = ["RegionA", "RoW"],
        mig_wage_elast = 0.05))
    @test_throws Refusal run_dynamics(mm, dynoff(n_periods = 2,
        anchor = :off, migration = :flow, mig_wage_elast = 0.05))
    @test_throws Refusal build(dp, ModelOptions(behavioural_regions = String[]))
    @test_throws Refusal build(dp, ModelOptions(behavioural_regions = ["XX"]))
    @test_throws Refusal build(dp, ModelOptions(passive_labour = :nope))
end

@testset "observed income-tax rate and migration state" begin
    de = load_data(datadir("example_big"))
    me = build(de, ModelOptions(trade = :mrio))
    rd = run_dynamics(me, dynoff(n_periods = 2, income_tax_rate = :data,
        epsilon = (r, t) -> t == 2 ? 0.02 : 0.0))
    reset_model!(me)
    r0 = run_dynamics(me, dynoff(n_periods = 2,
        epsilon = (r, t) -> t == 2 ? 0.02 : 0.0))
    @test rd.agg.consumption[2] < r0.agg.consumption[2]   # the observed tax bites
    @test_throws Refusal run_dynamics(me, dynoff(n_periods = 2,
        income_tax_rate = :nope))
    @test_throws Refusal run_dynamics(me, dynoff(n_periods = 2,
        income_tax_rate = 1.5))
    dt = load_data(datadir("tiny"))
    @test_throws Refusal run_dynamics(build(dt, ModelOptions()),
        dynoff(n_periods = 2, income_tax_rate = :data))

    dp = load_data(datadir("example_small"))
    mm = build(dp, ModelOptions(trade = :mrio, labour = real_wage_curve()))
    rs = run_dynamics(mm, dynoff(n_periods = 3, migration = :flow,
        mig_wage_elast = 0.05, mig_ur_elast = 0.05,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.05 : 0.0))
    # the compounded stock is reported, zero-sum over regions in persons
    @test "mig_scale" in names(rs.regional)
    lw = [sum(dp.emp0_skill[sectors_in(dp, ri), :]) / (1 - mm.u0[ri, 1])
          for ri in eachindex(dp.regions)]
    lf3 = rs.regional.mig_scale[2 * length(dp.regions) + 1:3 * length(dp.regions)]
    @test !all(lf3 .≈ 1.0)
    @test sum(lw .* lf3) ≈ sum(lw) rtol = 1e-6
    # an explosive elasticity errors loudly instead of crashing on log
    reset_model!(mm)
    @test_throws ErrorException run_dynamics(mm, dynoff(n_periods = 6,
        migration = :flow, mig_wage_elast = 40.0, mig_ur_elast = 40.0,
        epsilon = (r, t) -> (r == "RegionA" && t >= 2) ? 0.2 : 0.0))
end

hasfixture("prod_tiny_ext") && @testset "migration conserves persons in the pool" begin
    d = load_data(datadir("prod_tiny_ext"))
    R, K = length(d.regions), length(SKILLS)
    U = [0.03 0.06 0.09; 0.08 0.05 0.04]
    mm = build(d, ModelOptions(skills = true, labour_slack = :by_skill,
                               labour = LabourClosure(ur0 = U)))
    S1 = Set(d.sectors[sectors_in(d, 1)])
    dc = _start_run(mm, dynoff(n_periods = 3, migration = :by_skill,
        mig_signal = :harris_todaro, mig_wage_elast = 0.25,
        phil = (s, t) -> t >= 2 && s in S1 ? 1.05 : 1.0))
    for t in 1:3
        _period!(dc, t) || break
    end
    P = dc.pop_s
    @test maximum(abs.(P .- 1)) > 1e-6
    h = [sum(d.emp0_skill[sectors_in(d, ri), k]) for ri in 1:R, k in 1:K]
    n0 = h ./ (1 .- U)
    @test all(isapprox(sum(n0[:, k] .* P[:, k]), sum(n0[:, k]); rtol = 1e-10) for k in 1:K)
    @test !all(isapprox(sum(h[:, k] .* P[:, k]), sum(h[:, k]); rtol = 1e-10) for k in 1:K)
    @test_throws r"carries none" run_dynamics(build(load_data(datadir("tiny2")), ModelOptions()),
        dynoff(n_periods = 2, migration = :flow, mig_wage_elast = 0.05))
end

@testset "payroll-tax wedge" begin
    dt = load_data(datadir("tiny"))
    dp = load_data(datadir("example_small"))
    de = load_data(datadir("example_big"))
    r0 = dt.regions[1]

    # observed rates ride the schema metadata; legacy fixtures carry none
    for (r, v) in (("RegionB", 0.32087), ("RegionA", 0.32065), ("RegionC", 0.11575))
        @test de.pay_tax_rate_r[findfirst(==(r), de.regions)] ≈ v atol = 1e-5
    end
    @test isnan(de.pay_tax_rate_r[findfirst(==("RoW"), de.regions)])
    @test all(isnan, dt.pay_tax_rate_r)
    @test !_same_opts(ModelOptions(), ModelOptions(payroll_tax = 0.0))

    # the default path is untouched
    m0 = build(dt, ruleopts())
    rb = run_dynamics(m0, dynoff(n_periods = 3))
    @test all(isapprox.(rb.sectoral.output, 1.0; atol = 1e-8))

    # a nonzero benchmark rate replicates; the take is carved out of the deficit
    mp = build(dt, ruleopts(payroll_tax = 0.2, deficit_closure = :anticipated))
    rp = run_dynamics(mp, dynoff(n_periods = 3))
    @test all(isapprox.(rp.sectoral.output, 1.0; atol = 1e-6))
    take = 0.2 * sum(dt.l0)
    @test value(m0.m[:GDEF]) - value(mp.m[:GDEF]) ≈ take rtol = 1e-8
    tyrev = sum(value(mp.m[:ty][s]) * value(mp.m[:PD][s]) * dt.x0[j] *
                value(mp.m[:Y][s]) for (j, s) in enumerate(dt.sectors))
    hasfixture("tiny") && @test value(mp.m[:GOVT]) ≈ value(mp.m[:GDEF]) + tyrev +
          dt.tc0[1] * value(mp.m[:CBUD][r0]) + take rtol = 1e-8
    # rule income is take-home: labour income scaled, profits untouched
    @test rp.regional.income[1] / rb.regional.income[1] ≈
          (0.8 * sum(dt.l0) + dt.pish_r[1] * sum(dt.kd0)) /
          (sum(dt.l0) + dt.pish_r[1] * sum(dt.kd0)) rtol = 1e-6

    # an unchanged rate makes the receipts swap a no-op against a deficit priced off period 1
    reset_model!(mp)
    run_dynamics(mp, dynoff(n_periods = 2))
    gd = value(mp.m[:GDEF])
    reset_model!(mp)
    run_dynamics(mp, dynoff(n_periods = 2, lref = (r, t) -> t >= 2 ? 1.05 : 1.0))
    @test value(mp.m[:GDEF]) ≈ gd rtol = 1e-9

    # per-region: each government's deficit falls by its own region's take
    iopt = (trade = :mrio, public_agents = :regional, tax_incidence = :source_region)
    mb = build(dp, ModelOptions(; iopt...))
    mr = build(dp, ModelOptions(; iopt..., payroll_tax = 0.25))
    run_dynamics(mb, dynoff(n_periods = 3))
    rr = run_dynamics(mr, dynoff(n_periods = 3))
    @test all(isapprox.(rr.sectoral.output, 1.0; atol = 1e-6))
    for (ri, r) in enumerate(dp.regions)
        @test value(mb.m[:GDEF][r]) - value(mr.m[:GDEF][r]) ≈
              0.25 * sum(dp.l0[sectors_in(dp, ri)]) rtol = 1e-8
    end
    # without the anchor scale the guard still refuses the lagged unanchored closure
    @test_throws r"price_anchor = :index" run_dynamics(build(dp, ModelOptions(; iopt...,
        payroll_tax = 0.25, price_anchor = :none)), DynOptions(n_periods = 2))

    # :data carves each region's observed rate (RoW NaN -> 0); no benefits, so the wedge alone
    eb = build(de, ModelOptions(; iopt..., benefit_share = 0.0))
    ep = build(de, ModelOptions(; iopt..., payroll_tax = :data, benefit_share = 0.0))
    run_dynamics(eb, dynoff(n_periods = 3))
    re = run_dynamics(ep, dynoff(n_periods = 3))
    @test all(isapprox.(re.sectoral.output, 1.0; atol = 1e-6))
    for (ri, r) in enumerate(de.regions)
        rate = isnan(de.pay_tax_rate_r[ri]) ? 0.0 : de.pay_tax_rate_r[ri]
        @test value(eb.m[:GDEF][r]) - value(ep.m[:GDEF][r]) ≈
              rate * sum(de.l0[sectors_in(de, ri)]) atol = 1e-8 * sum(de.l0)
    end

    # the carve preserves an observed savings rate, the take moving the wedge
    dd = load_data(datadir("example_big"); savings_source = :data)
    ed = build(dd, ruleopts(; iopt..., payroll_tax = :data))
    @test ed.d.sav_rate_r == dd.sav_rate_r
    @test ed.d.bhi_r == dd.bhi_r
    rates = [isnan(x) ? 0.0 : x for x in dd.pay_tax_rate_r]
    @test any(rates .> 0)                    # a rate-free fixture would make this vacuous
    @test ed.d.wedge_r ≈ dd.wedge_r .+
          rates .* [sum(dd.l0[sectors_in(dd, ri)]) for ri in eachindex(dd.regions)]
    rd = run_dynamics(ed, dynoff(n_periods = 3))
    @test all(isapprox.(rd.sectoral.output, 1.0; atol = 1e-6))

    # a driven rate opens the wedge; receipts are anticipated
    mz = build(dt, ModelOptions(payroll_tax = 0.0))
    rz = run_dynamics(mz, dynoff(n_periods = 4,
        payroll_tax = (r, t) -> t >= 2 ? 0.1 : 0.0))
    @test maximum(rz.agg.period) == 4
    @test all(isapprox.(rz.sectoral.output[1:length(dt.sectors)], 1.0; atol = 1e-6))
    tau = value(mz.m[:PTX][r0])
    @test tau ≈ 0.1 / 0.9 rtol = 1e-12
    pl, cpi = value(mz.m[:PL][r0]), cpi_index(mz, r0)
    @test pl / cpi < 0.99                 # take-home wage falls in real terms
    @test pl * (1 + tau) / cpi > 1.01     # gross labour cost rises in real terms
    @test value(mz.m[:UR][r0]) > UR0_DEFAULT + 0.01
    hasfixture("tiny") && @test rz.agg.government[2] < 1.02 && rz.agg.government[2] > 0.93
    rec = tau * pl * sum(dt.l0) * value(mz.m[:LSC][r0]) *
          (1 - value(mz.m[:UR][r0])) / (1 - UR0_DEFAULT)
    @test rec > 0                          # receipts reach the government
    @test value(mz.m[:GDEF]) < value(m0.m[:GDEF]) - 0.5 * rec

    # composes with the sector-wage CET transform
    mc = build(dt, ModelOptions(labour_mobility = :cet, payroll_tax = 0.2))
    rc = run_dynamics(mc, dynoff(n_periods = 2))
    @test all(isapprox.(rc.sectoral.output, 1.0; atol = 1e-6))

    # error paths
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        payroll_tax = :data))              # fixture carries no observed rates
    @test_throws Refusal run_dynamics(m0,
        dynoff(n_periods = 2, payroll_tax = (r, t) -> 0.1))   # no wedge built
    reset_model!(mz)
    @test_throws Refusal run_dynamics(mz,
        dynoff(n_periods = 2, payroll_tax = (r, t) -> 1.5))   # rate outside [0, 1)
    @test_throws Refusal build(dt, ModelOptions(payroll_tax = 1.2))
    @test_throws Refusal build(dt, ModelOptions(payroll_tax = [0.1, 0.2]))
    @test_throws Refusal build(dt, ModelOptions(payroll_tax = :nope))
end

@testset "the observed-rate substitutions announce themselves" begin
    de = load_data(datadir("example_big"))       # RoW carries none of the four rates
    iopt = (trade = :mrio, public_agents = :regional)
    @test_logs (:warn, r"ur0 = :data: no observed rate") match_mode = :any begin
        build(de, ModelOptions(; iopt..., labour = LabourClosure(ur0 = :data)))
    end
    @test_logs (:warn, r"payroll_tax = :data: no observed rate") match_mode = :any begin
        build(de, ModelOptions(; iopt..., payroll_tax = :data))
    end
    @test_logs (:warn, r"savings_source = :data: no observed rate") match_mode = :any begin
        load_data(datadir("example_big"); savings_source = :data)
    end
    mi = build(de, ModelOptions(; iopt...))
    @test_logs (:warn, r"income_tax_rate = :data: no observed rate") match_mode = :any begin
        run_dynamics(mi, dynoff(n_periods = 2, income_tax_rate = :data))
    end
end

@testset "ur0 = :data_skill takes the tier rate, then the regional rate, then the default" begin
    de = load_data(datadir("example_big"))
    @test de.regions == ["RegionB", "RegionA", "RegionC", "RoW"] && de.skills == SKILLS
    @test size(de.ur_rate_rk) == (4, 3) && all(isnan, de.ur_rate_rk)
    @test length(de.ur_floor_k) == 3 && all(isnan, de.ur_floor_k)
    df = load_data(fixture_with("example_big", md -> md["unemployment_floor_high"] = "0.009"))
    @test isnan(df.ur_floor_k[1]) && isnan(df.ur_floor_k[2]) && df.ur_floor_k[3] == 0.009
    lab(; kw...) = LabourClosure(; ur0 = :data_skill, kw...)
    sk = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill, labour = lab())
    M = [0.09 0.07 0.04; NaN 0.03 0.02; 0.05 0.04 0.03; NaN 0.06 NaN]
    dk = _with(de; ur_rate_rk = M)
    u = @test_logs (:warn, r"no tier rate for RegionA low; using the regional rate") (:warn,
        r"no observed rate for RoW low, RoW high; using UR0_DEFAULT") ur0_matrix(dk, sk)
    @test u ≈ [0.09 0.07 0.04; 0.031 0.03 0.02; 0.05 0.04 0.03; UR0_DEFAULT 0.06 UR0_DEFAULT]
    @test_throws r"ur0_missing = :error refuses the default" ur0_matrix(dk,
        ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                     labour = lab(ur0_missing = :error)))
    dr = _with(de; ur_rate_rk = [M[1:3, :]; 0.05 0.06 0.07])
    @test_logs (:warn, r"no tier rate for RegionA low") ur0_matrix(dr,
        ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                     labour = lab(ur0_missing = :error)))
    u0 = @test_logs (:warn, r"no tier rate for RegionB low") (:warn,
        r"no observed rate for RoW low, RoW med, RoW high") ur0_matrix(de, sk)
    @test u0 ≈ repeat(replace(de.ur_rate_r, NaN => UR0_DEFAULT), 1, 3)
    @test_throws r"needs observed unemployment rates" ur0_matrix(
        _with(de; ur_rate_r = fill(NaN, 4)), sk)
    reg = ModelOptions(trade = :mrio, labour = lab())
    full = [0.09 0.07 0.04; 0.04 0.03 0.02; 0.05 0.04 0.03; 0.05 0.06 0.07]
    @test_throws r"skill columns differ" ur0_matrix(_with(de; ur_rate_rk = full), reg)
    eq = repeat([0.05, 0.04, 0.03, 0.06], 1, 3)
    @test ur0_matrix(_with(de; ur_rate_rk = eq), reg) ≈ eq
    g = _group_rates([0.1 0.05 0.02; 0.08 NaN 0.03], [180.0 95.0 98.0; 10.0 10.0 0.0],
                     [[1, 2], [3]])
    @test size(g) == (2, 2) && g[1, 1] ≈ 25 / 300 && g[1, 2] ≈ 0.02
    @test isnan(g[2, 1]) && isnan(g[2, 2])
end

@testset "the unemployment rate is bounded above" begin
    dt = load_data(datadir("tiny"))
    dp = load_data(datadir("example_small"))
    ub(v) = upper_bound(MPSGE.get_variable(v))
    m1 = build(dt, ModelOptions())
    @test ub(m1.m[:UR][dt.regions[1]]) ≈ 1 - UR_FLOOR
    ms = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill))
    for r in dp.regions, k in SKILLS
        @test ub(ms.m[:URS][r, k]) ≈ 1 - UR_FLOOR
    end
    # the bound is a guard, not a live constraint
    r = run_dynamics(m1, dynoff(n_periods = 3, epsilon = (rr, t) -> t >= 2 ? 0.99 : 0.0))
    ur = r.regional.unemployment
    @test isapprox(ur[1], m1.u0[1, 1]; atol = 1e-6)   # the benchmark rate replicates
    hasfixture("tiny") && @test maximum(ur) > 1.5 * ur[1]   # and the shock drives it well above
    @test maximum(ur) < 0.5 * (1 - UR_FLOOR)
end

@testset "labour_axis names the axis of a bare wage-closure vector" begin
    dp = load_data(datadir("example_small"))
    u = [0.03, 0.05, 0.08]
    opt(ax) = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                           labour = LabourClosure(ur0 = u, labour_axis = ax))
    # R equals the tier count here, so length alone cannot separate the two readings
    @test length(dp.regions) == length(dp.skills)
    ma, mr = build(dp, opt(:auto)), build(dp, opt(:region))
    @test all(allequal, eachcol(ma.u0))          # :auto follows labour_slack, so per skill
    @test all(allequal, eachrow(mr.u0))          # :region reads one rate per region
    @test ma.u0 != mr.u0
    @test isapprox(mr.u0[:, 1], u; atol = 1e-12)
    @test all(isapprox.(run_dynamics(mr, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    # the axis is baked into U0, so a built model refuses a change
    @test_throws Refusal set_labour!(mr, LabourClosure(ur0 = u, labour_axis = :skill))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(labour_axis = :nope)))
    # the same field governs a bare beta vector, so the curve can differ by region
    mb = build(dp, ModelOptions(trade = :mrio,
                                labour = LabourClosure(beta = [0.05, 0.10, 0.20])))
    for (i, r) in enumerate(dp.regions)
        @test value(mb.m[:BETA][r]) ≈ [0.05, 0.10, 0.20][i]
    end
    @test all(isapprox.(run_dynamics(mb, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    # a field the model reads once per region refuses skill variation, however keyed
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(beta = [0.05, 0.10, 0.20], labour_axis = :skill)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(beta = repeat([0.05 0.10 0.20], 3, 1))))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(alpha = [0.0, 0.5, 1.0], labour_axis = :skill)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(gamma = [0.0, 0.5, 1.0], labour_axis = :skill)))
    @test_throws Refusal build(dp, ModelOptions(trade = :mrio,
        labour = LabourClosure(sigma = [0.0, 0.5, 1.0], labour_axis = :skill)))
    # by skill each tier carries its own value
    ms = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                labour = LabourClosure(sigma = [0.0, 0.5, 1.0])))
    @test all(value(ms.m[:SIGMA][r, k]) == [0.0, 0.5, 1.0][ki]
              for r in dp.regions, (ki, k) in enumerate(SKILLS))
    # the intercept reads one value per region, so a skill-keyed one must survive R != 3
    de4 = load_data(datadir("example_big"))
    md = build(de4, ModelOptions(trade = :mrio,
        labour = LabourClosure(alpha = fill(0.5, 3), labour_axis = :skill)))
    @test all(isapprox.(run_dynamics(md, dynoff(n_periods = 2)).sectoral.output, 1.0;
                        atol = 1e-6))
    # keyed on the region, a per-skill beta and a per-region sigma both reach the curve
    B = [0.05 0.10 0.20; 0.06 0.12 0.24; 0.07 0.14 0.28]
    mh = build(dp, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
        labour = LabourClosure(beta = B, sigma = [0.0, 0.5, 1.0], labour_axis = :region)))
    for (i, r) in enumerate(dp.regions), (ki, k) in enumerate(SKILLS)
        @test value(mh.m[:SIGMA][r, k]) == [0.0, 0.5, 1.0][i]
        @test value(mh.m[:BETA][r, k]) == B[i, ki]
    end
    # a refused closure leaves the model's options as they were
    mx = build(dp, ModelOptions(trade = :mrio, labour = LabourClosure(labour_axis = :skill)))
    @test_throws Refusal set_labour!(mx,
        LabourClosure(sigma = [0.0, 0.5, 1.0], labour_axis = :skill))
    @test mx.opts.labour.sigma == 1.0
end

@testset "the wage curve keys on the region" begin
    d = load_data(datadir("example_small"))
    e = (r, t) -> t >= 2 ? 0.20 : 0.0
    go(lc) = run_dynamics(build(d, ModelOptions(trade = :mrio, labour = lc)),
                          dynoff(n_periods = 3, epsilon = e))
    R = length(d.regions)
    base = go(real_wage_curve())
    unif = go(LabourClosure(alpha = zeros(R), beta = fill(0.1, R), gamma = zeros(R),
                            sigma = ones(R)))
    # a uniform vector is the scalar exactly, in every column
    @test base.agg.gdp == unif.agg.gdp
    @test base.regional.wage == unif.regional.wage
    # which region moves most is an equilibrium outcome, so the binding is on the parameter
    per = go(LabourClosure(alpha = zeros(R), beta = [0.02, 0.1, 0.5], gamma = zeros(R),
                           sigma = ones(R)))
    @test maximum(abs.(per.regional.wage .- base.regional.wage)) > 1e-4
    # alpha and gamma reach the intercept, sigma the deflator, all per region
    for lc in (LabourClosure(alpha = [0.0, 0.5, 1.0], beta = fill(0.1, R)),
               LabourClosure(beta = fill(0.1, R), sigma = [0.0, 0.5, 1.0]))
        @test maximum(abs.(go(lc).regional.wage .- base.regional.wage)) > 1e-3
    end
    @test_throws Refusal go(LabourClosure(beta = [0.1, 0.1]))   # wrong length
end

@testset "the migration signal, its guard, and demand following the stock" begin
    d = load_data(datadir("example_small"); profit_income = :auto)
    mig(; lc = real_wage_curve(), ew = 0.05, kw...) = run_dynamics(
        build(d, ruleopts(trade = :mrio, labour = lc)),
        dynoff(n_periods = 6, migration = :flow, mig_wage_elast = ew,
               epsilon = (r, t) -> (r == "RegionA" && t == 2) ? 0.10 : 0.0; kw...))
    ms(r) = r.regional[r.regional.region .== "RegionA", :mig_scale]
    a = mig(mig_ur_elast = 0.05)
    # a vector is each region's own signal elasticity, spread evenly over the rest by demeaning
    @test ms(mig(ew = fill(0.05, 3), mig_ur_elast = 0.05)) == ms(a)
    @test ms(mig(mig_ur_elast = fill(0.05, 3))) == ms(a)
    v1 = mig(ew = [r == "RegionA" ? 0.05 : 0.0 for r in d.regions])
    msr(r, reg) = r.regional[r.regional.region .== reg, :mig_scale]
    oth = [reg for reg in d.regions if reg != "RegionA"]
    @test msr(v1, oth[1])[3] == msr(v1, oth[2])[3] != 1.0
    @test_throws Refusal mig(ew = [0.05, 0.05])
    b = mig(mig_signal = :harris_todaro)
    @test ms(a)[1] == 1.0 && ms(b)[1] == 1.0        # nobody has moved at the base year
    @test ms(a)[end] < 1.0 && ms(b)[end] < 1.0      # labour leaves the slump either way
    @test ms(b)[end] > ms(a)[end]      # the theory-fixed weight moves fewer people
    # the pinned nominal wage reads deflation as attraction, so the additive form is refused
    @test_throws Refusal mig(lc = fixed_nominal_wage())
    @test maximum(mig(lc = fixed_nominal_wage(), mig_signal = :harris_todaro).agg.period) == 6
    @test_throws Refusal mig(mig_signal = :harris_todaro, mig_ur_elast = 0.05)
    # demand follows the stock only where it is asked to
    n0, n1 = mig(mig_ur_elast = 0.05), mig(mig_ur_elast = 0.05, migration_demand = :scaled)
    dc(r) = r.regional[r.regional.region .== "RegionA", :consumption]
    @test dc(n0)[1] ≈ dc(n1)[1]                     # the base year is untouched
    @test dc(n1)[end] < dc(n0)[end]                 # fewer people, less consumption
    # the factor survives the current-price fixed point, which rewrites the budget
    c0 = mig(mig_ur_elast = 0.05, indexation = :current)
    c1 = mig(mig_ur_elast = 0.05, indexation = :current, migration_demand = :scaled)
    @test dc(c1)[end] < (1 - 1e-4) * dc(c0)[end]
    # the expected-income signal is silent at a base year whose rate differs by region and skill
    U = [0.03 0.05 0.08; 0.06 0.04 0.05; 0.05 0.07 0.04]
    mu = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                               labour = LabourClosure(ur0 = U)))
    ru = run_dynamics(mu, dynoff(n_periods = 3, migration = :flow, mig_wage_elast = 0.05,
                                 mig_signal = :harris_todaro))
    @test all(isapprox.(ru.regional.mig_scale, 1.0; atol = 1e-10))
    # by skill each migrating tier reads its own wage, so one pinned tier is refused
    lp = LabourClosure(beta = [0.0, 0.1, 0.1], sigma = 0.0, labour_axis = :skill)
    mp = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                               labour = lp))
    gp(; kw...) = (reset_model!(mp);
                   run_dynamics(mp, dynoff(n_periods = 2, mig_wage_elast = 0.05; kw...)))
    @test_throws Refusal gp(migration = :by_skill)
    @test maximum(gp(migration = :flow).agg.period) == 2      # the regional index is free
    @test maximum(gp(migration = :by_skill, mig_signal = :harris_todaro).agg.period) == 2
    mq = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                               labour = LabourClosure(beta = 0.1, sigma = 0.0)))
    @test maximum(run_dynamics(mq, dynoff(n_periods = 2, migration = :by_skill,
                                          mig_wage_elast = 0.05)).agg.period) == 2
end

@testset "heads can read labour demand rather than the regional scale" begin
    de = load_data(datadir("example_big"); profit_income = :auto)
    go(hb) = run_dynamics(build(de, ModelOptions(trade = :mrio, heads_basis = hb)),
        dynoff(n_periods = 2,
               phil = (s, t) -> (t >= 2 && startswith(s, "RegionA")) ? 1.1 : 1.0))
    dh(r) = r.regional[r.regional.region .== "RegionA", :heads]
    dw(r) = r.regional[r.regional.region .== "RegionA", :hours]
    rs, rd = go(:supply), go(:demand)
    hs, hd = dh(rs), dh(rd)
    @test hs[1] ≈ hd[1]                             # both are the benchmark head count
    @test hd[2] != hs[2]                            # only demand sees the reallocation
    # hours weight the sectors differently from heads, so the two do not move in proportion
    @test dw(rs)[1] ≈ dw(rd)[1]
    @test !isapprox(dw(rd)[2] / dw(rd)[1], hd[2] / hd[1]; rtol = 1e-8)
    # a tier with heads and no wage bill enters on supply; the prior form drops RegionA's refinery's
    rb = run_dynamics(build(de, ModelOptions(trade = :mrio, heads_basis = :demand_billed)),
                      dynoff(n_periods = 1))
    jr = findfirst(==("RegionA:Coke oven and petroleum refinery"), de.sectors)
    @test iszero(de.l0[jr]) && hs[1] ≈ dh(rb)[1] + sum(de.emp0_skill[jr, :])
    @test dw(rs)[1] ≈ dw(rb)[1] + sum(de.hours0_skill[jr, :])
    b1(r, c) = [r.regional[(r.regional.period .== 1) .& (r.regional.region .== x), c][1]
                for x in de.regions]
    ub(c) = [sum((sum(c[j, :]) for j in sectors_in(de, ri) if iszero(de.l0[j])); init = 0.0)
             for ri in eachindex(de.regions)]
    # in each region base heads and hours agree on either basis; the prior form drops unbilled tiers
    @test all(b1(rs, :heads) .≈ b1(rd, :heads)) && all(b1(rs, :hours) .≈ b1(rd, :hours))
    @test all(b1(rs, :heads) .≈ b1(rb, :heads) .+ ub(de.emp0_skill)) &&
          all(b1(rs, :hours) .≈ b1(rb, :hours) .+ ub(de.hours0_skill))
    # the labour netput carries the take-home bill, so a payroll wedge must not scale heads
    hp = run_dynamics(build(de, ModelOptions(trade = :mrio, heads_basis = :demand,
                                             payroll_tax = 0.2)), dynoff(n_periods = 1))
    J = sectors_in(de, findfirst(==("RegionA"), de.regions))
    @test dh(hp)[1] ≈ sum(de.emp0_skill[J, :])
    @test dw(hp)[1] ≈ sum(de.hours0_skill[J, :])
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        labour_mobility = :cet, heads_basis = :demand))
    @test_throws r"no such tier" build(load_data(datadir("tiny")),
        ModelOptions(heads_basis = :demand_billed))
    # the substitution can be refused rather than accepted
    @test_throws Refusal build(de, ModelOptions(trade = :mrio,
        labour = LabourClosure(ur0 = :data, ur0_missing = :error)))
end

hasfixture("tiny") && @testset "income-tax wedge in wage setting" begin
    d = load_data(datadir("tiny"))
    wl = LabourClosure(wedge = :income_tax)
    mw = build(d, ModelOptions(income_tax = 0.2, labour = wl))
    r0 = run_dynamics(mw, dynoff(n_periods = 2))
    # at the benchmark rate the wedge is unity and the benchmark replicates
    @test all(r0.agg.gdp .== 1.0) || all(isapprox.(r0.agg.gdp, 1.0; atol = 1e-6))
    @test value(mw.m[:TAXW]["Region0"]) == 1.0
    shk = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0,
                 closure = Dict("Region0" => :scarred))
    ra = run_dynamics(build(d, ruleopts(labour = wl)), shk)
    rb = run_dynamics(build(d, ruleopts()), shk)
    @test isapprox(ra.agg.gdp, rb.agg.gdp; rtol = 1e-9)   # no tax, no wedge
    # a rate above benchmark raises pre-tax wage claims and unemployment
    hike = dynoff(n_periods = 2, income_tax_rate = 0.3)
    mh = build(d, ModelOptions(income_tax = 0.2, labour = wl))
    rh = run_dynamics(mh, hike)
    rn = run_dynamics(build(d, ModelOptions(income_tax = 0.2)), hike)
    @test value(mh.m[:TAXW]["Region0"]) == (1 - 0.3) / (1 - 0.2)
    @test rh.regional.unemployment[2] > 1.5 * rn.regional.unemployment[2]
    @test rh.regional.wage[2] > rn.regional.wage[2]
    # the fiscal income-tax instrument's implied rate reaches the wedge
    gshk(o) = run_dynamics(build(d, o),
        dynoff(n_periods = 3, gdef_path = (r, t) -> t >= 2 ? -0.5 * d.govdef0 : 0.0))
    co = ruleopts(income_tax = 0.2, fiscal = :balanced,
                  fiscal_instrument = :income_tax)
    go = gshk(co)
    gw = gshk(ruleopts(income_tax = 0.2, fiscal = :balanced,
                       fiscal_instrument = :income_tax, labour = wl))
    @test gw.regional.unemployment[3] > 1.1 * go.regional.unemployment[3]
    @test_throws Refusal set_labour!(build(d, ModelOptions()), wl)
    @test_throws Refusal build(d, ModelOptions(
        labour = LabourClosure(wedge = :nope)))
end

@testset "labour augmentation can be skill-specific" begin
    d = load_data(datadir("example_big"); profit_income = :auto)
    mm = build(d, ModelOptions(trade = :mrio, public_agents = :regional, skills = true,
                               labour_slack = :by_skill))
    de = (s, t) -> (startswith(s, "RegionA") && t >= 2) ? 1.1 : 1.0
    go(; kw...) = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 2; kw...)))
    ratio(m) = value(m.m[:PLS]["RegionA", "high"]) / value(m.m[:PLS]["RegionA", "low"])
    gap(m) = value(m.m[:URS]["RegionA", "high"]) - value(m.m[:URS]["RegionA", "low"])
    go()
    r0, g0 = ratio(mm), gap(mm)
    # uniform tier augmentation is sector augmentation
    ra = go(phil = de)
    rb = go(phils = (s, k, t) -> de(s, t))
    for (fa, fb) in ((ra.regional, rb.regional), (ra.sectoral, rb.sectoral)), c in names(fa)
        eltype(fa[!, c]) <: Number || continue
        @test isapprox(fa[!, c], fb[!, c]; rtol = 1e-8)
    end
    rh = go(phils = (s, k, t) -> k == "high" ? de(s, t) : 1.0)
    @test maximum(abs.(rh.sectoral.output[rh.sectoral.period .== 1] .- 1)) < 1e-8
    @test abs(ratio(mm) - r0) > 1e-6 && abs(gap(mm) - g0) > 1e-6
    ms = build(d, ModelOptions(trade = :mrio, public_agents = :regional))
    @test_throws Refusal run_dynamics(ms, dynoff(n_periods = 2,
                                                        phils = (s, k, t) -> de(s, t)))
    @test_throws Refusal go(phik = (s, t) -> t >= 2 ? 0.0 : 1.0)
end

@testset "productivity_form sets how a productivity enters the leg" begin
    d = load_data(datadir("tiny"))
    fl, fk = 1.1, 0.95
    shk = dynoff(n_periods = 2, phil = (s, t) -> t >= 2 ? fl : 1.0,
                 phik = (s, t) -> t >= 2 ? fk : 1.0)
    for (form, e) in ((:augmenting, σ -> σ - 1), (:quantity, σ -> -1))
        mm = build(d, ModelOptions(productivity_form = form))
        run_dynamics(mm, shk)
        M = mm.m
        for (j, s) in enumerate(d.sectors)
            (d.l0[j] > 0 && d.kd0[j] > 0) || continue
            r = d.regions[d.region_of[j]]
            w, v = value(M[:PL][r]), value(M[:PK][r])
            σ = value(M[:SIGMA_KL][s])
            lk = cd_in(M[:Y][s], M[:PL][r]) / cd_in(M[:Y][s], M[:PK][r])
            @test isapprox(lk, d.l0[j] / d.kd0[j] * (fl / fk)^e(σ) * (v / w)^σ; rtol = 1e-8)
        end
    end
    @test_throws Refusal build_model(d, ModelOptions(productivity_form = :nope))
    # a Leontief leg's quantity ignores its reference price
    lo(f) = run_dynamics(build(d, ModelOptions(production = :leontief, productivity_form = f)),
                         dynoff(n_periods = 3, phim = (s, t) -> t >= 2 ? 1.05 : 1.0))
    ra, rq = lo(:augmenting), lo(:quantity)
    for (fa, fq) in ((ra.agg, rq.agg), (ra.regional, rq.regional), (ra.sectoral, rq.sectoral)),
        c in names(fa)
        eltype(fa[!, c]) <: Number || continue
        @test isapprox(fa[!, c], fq[!, c]; rtol = 1e-10)
    end
end

@testset "tier productivity under the augmenting form" begin
    d = load_data(datadir("example_big"))
    mm = build(d, ModelOptions(trade = :mrio, skills = true, productivity_form = :augmenting))
    fh = 1.1
    run_dynamics(mm, dynoff(n_periods = 2,
                            phils = (s, k, t) -> k == "high" && t >= 2 ? fh : 1.0))
    M, K = mm.m, d.skills
    h, l = findfirst(==("high"), K), findfirst(==("low"), K)
    for (j, s) in enumerate(d.sectors)
        (d.l0_skill[j, h] > 0 && d.l0_skill[j, l] > 0) || continue
        r = d.regions[d.region_of[j]]
        σ = value(M[:SIGMA_L][s])
        wh, wl = value(M[:PLS][r, "high"]), value(M[:PLS][r, "low"])
        q = cd_in(M[:Y][s], M[:PLS][r, "high"]) / cd_in(M[:Y][s], M[:PLS][r, "low"])
        @test isapprox(q, d.l0_skill[j, h] / d.l0_skill[j, l] * fh^(σ - 1) * (wl / wh)^σ;
                       rtol = 1e-8)
    end
end

@testset "the wage-setting arrangement can differ by tier" begin
    d = load_data(datadir("example_small"))
    R, K = length(d.regions), length(SKILLS)
    e = (r, t) -> t >= 2 ? 0.20 : 0.0
    mk(lc) = build(d, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
                                   labour = lc))
    go(m) = run_dynamics(m, dynoff(n_periods = 3, epsilon = e))
    tier(m, r) = [value(m.m[:PLS][r, k]) for k in SKILLS]
    r1 = d.regions[1]
    # a uniform matrix is the scalar exactly
    rs = go(mk(LabourClosure(alpha = 0.5, gamma = 0.5, sigma = 0.5)))
    rm = go(mk(LabourClosure(alpha = fill(0.5, R, K), gamma = fill(0.5, R, K),
                             sigma = fill(0.5, R, K))))
    @test rs.regional.wage == rm.regional.wage
    # under by-skill slack a bare vector keys on the tier, and each tier reads its own value
    m1 = mk(LabourClosure())
    go(m1)
    w1 = tier(m1, r1)
    mu = mk(LabourClosure(sigma = [0.0, 0.5, 1.0]))
    go(mu)
    wu = tier(mu, r1)
    # each tier's intercept is its own lagged wage and deflator at its own alpha and gamma
    al, ga = [0.0, 0.5, 0.9], [0.0, 0.5, 1.0]
    ma = mk(LabourClosure(alpha = al, gamma = ga))
    go(ma)
    wa = tier(ma, r1)
    @test abs(wa[3] / wa[1] - w1[3] / w1[1]) > 1e-6
    m2p = mk(LabourClosure(alpha = al, gamma = ga))
    run_dynamics(m2p, dynoff(n_periods = 2, epsilon = e))
    w2, p2 = tier(m2p, r1), wage_deflator(m2p, r1)
    @test all(isapprox(value(ma.m[:WINT][r1, k]), w2[ki]^al[ki] * p2^(-al[ki] * ga[ki]);
                       rtol = 1e-10) for (ki, k) in enumerate(SKILLS))
    mg = mk(LabourClosure(alpha = 0.5, gamma = [0.0, 0.5, 1.0]))
    go(mg)
    wg = tier(mg, r1)
    mru = mk(LabourClosure(alpha = 0.5, gamma = 0.5))
    go(mru)
    wr = tier(mru, r1)
    @test abs(wg[3] / wg[1] - wr[3] / wr[1]) > 1e-6
    # a non-uniform matrix keys on both axes
    S = repeat([0.0 0.5 1.0], R, 1); S[2, :] .= 1.0
    mm2 = mk(LabourClosure(sigma = S))
    @test all(value(mm2.m[:SIGMA][r, k]) == S[i, ki]
              for (i, r) in enumerate(d.regions), (ki, k) in enumerate(SKILLS))
    # the setter writes the tier parameters and the run reads them
    m2 = mk(LabourClosure())
    set_labour!(m2, LabourClosure(sigma = [0.0, 0.5, 1.0]))
    @test [value(m2.m[:SIGMA][r1, k]) for k in SKILLS] == [0.0, 0.5, 1.0]
    go(m2)
    @test tier(m2, r1) ≈ wu
    m3 = mk(LabourClosure())
    set_labour!(m3, LabourClosure(alpha = [0.0, 0.5, 0.9], gamma = [0.0, 0.5, 1.0]))
    go(m3)
    @test tier(m3, r1) ≈ wa
    @test_throws Refusal mk(LabourClosure(alpha = fill(0.5, R + 1, K)))
    # a pinned tier holds its money wage; flow migration reads the index, by-skill the tier
    mf = mk(LabourClosure(beta = 0.0, sigma = [0.0, 1.0, 1.0]))
    gf(; kw...) = (reset_model!(mf); run_dynamics(mf, dynoff(n_periods = 2, epsilon = e,
                                                           mig_wage_elast = 0.05; kw...)))
    gf(migration = :flow)
    wf = tier(mf, r1)
    @test isapprox(wf[1], 1.0; atol = 1e-8)
    @test isapprox(wf[2], wage_deflator(mf, r1); rtol = 1e-8)
    @test_throws Refusal gf(migration = :by_skill)
end

@testset "skill_groups sums the fixture tiers into named types" begin
    dd = datadir("example_big")
    d3 = load_data(dd)
    g = ["unskilled" => ["low", "med"], "skilled" => ["high"]]
    d2 = load_data(dd; skill_groups = g)
    @test d3.skills == SKILLS && d2.skills == ["unskilled", "skilled"]
    @test d2.l0_skill[:, 1] ≈ d3.l0_skill[:, 1] .+ d3.l0_skill[:, 2]
    @test d2.l0_skill[:, 2] ≈ d3.l0_skill[:, 3]
    @test vec(sum(d2.l0_skill, dims = 2)) ≈ d2.l0
    @test d2.emp0_skill[:, 1] ≈ d3.emp0_skill[:, 1] .+ d3.emp0_skill[:, 2]
    @test d2.hours0_skill[:, 2] ≈ d3.hours0_skill[:, 3]
    @test size(d2.ur_rate_rk) == (length(d2.regions), 2) && all(isnan, d2.ur_rate_rk)
    @test length(d2.ur_floor_k) == 2 && all(isnan, d2.ur_floor_k)
    fx = fixture_with("example_big", md -> merge!(md, Dict("unemployment_floor_low" => "0.044",
        "unemployment_floor_med" => "0.02", "unemployment_floor_high" => "0.009")))
    @test load_data(fx; skill_groups = g).ur_floor_k == [0.02, 0.009]
    fh = fixture_with("example_big", md -> merge!(md, Dict("unemployment_floor_low" => "0.044",
        "unemployment_floor_high" => "0.009")))
    gh = load_data(fh; skill_groups = g).ur_floor_k
    @test isnan(gh[1]) && gh[2] == 0.009
    d1 = load_data(dd; skill_groups = ["all" => ["low", "med", "high"]])
    @test size(d1.l0_skill) == (length(d1.sectors), 1) && vec(d1.l0_skill) ≈ d1.l0
    o = ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill)
    m2 = build(d2, o)
    @test size(m2.u0, 2) == 2
    r1 = run_dynamics(build(d1, o), dynoff(n_periods = 1))          # one type is a one-leg nest
    @test all(isapprox.(r1.sectoral.output, 1.0; atol = 1e-6))
    @test nrow(r1.skill) == length(d1.regions)
    pt = datadir("example_small")
    dI = load_data(pt; skill_groups = [t => [t] for t in SKILLS])
    sh = dynoff(n_periods = 2, phils = (s, k, t) -> k == "high" && t >= 2 ? 1.1 : 1.0)
    rI, r3 = run_dynamics(build(dI, o), sh), run_dynamics(build(load_data(pt), o), sh)
    @test rI.skill.employment ≈ r3.skill.employment && rI.skill.wage ≈ r3.skill.wage
    @test rI.regional.heads ≈ r3.regional.heads && rI.agg.gdp ≈ r3.agg.gdp
    @test all(isapprox.(run_dynamics(m2, dynoff(n_periods = 2)).sectoral.output, 1.0; atol = 1e-6))
    mw = build(d2, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill,
        labour = LabourClosure(beta = fill(0.1, length(d2.regions), 2), ur0 = [0.06, 0.04],
                               labour_axis = :skill)))
    @test size(mw.u0) == (length(d2.regions), 2)
    @test all(mw.u0[:, 2] .≈ 0.04) && all(mw.u0[:, 1] .≈ 0.06)
    pls(m, r, k) = value(m.m[:PLS][r, k])
    base = run_dynamics(build(d2, o), dynoff(n_periods = 2))
    ms = build(d2, o)
    rs = run_dynamics(ms, dynoff(n_periods = 2,
                                 phils = (s, k, t) -> k == "skilled" && t >= 2 ? 1.1 : 1.0))
    @test !isapprox(rs.agg.gdp[2], base.agg.gdp[2]; rtol = 1e-6)
    @test !isapprox(pls(ms, d2.regions[1], "skilled"), pls(ms, d2.regions[1], "unskilled");
                    rtol = 1e-6)
    dsv = load_data(dd; skill_groups = g, savings_rate_by_skill = [0.1, 0.3])
    @test dsv.sav_rate_r ≈ load_data(dd; savings_rate_by_skill = [0.1, 0.1, 0.3]).sav_rate_r
    @test_throws Refusal load_data(dd; skill_groups = g,
                                          savings_rate_by_skill = [0.1, 0.2, 0.3])
    @test_throws Refusal load_data(dd; skill_groups = ["a" => ["low", "mid"],
                                                              "b" => ["med", "high"]])
    @test_throws Refusal load_data(dd; skill_groups = ["a" => ["low", "med"]])
    @test_throws Refusal load_data(dd; skill_groups = ["a" => ["low"],
                                                              "a" => ["med", "high"]])
end

@testset "per-skill reporting frame" begin
    de = load_data(datadir("example_big"))
    R = length(de.regions); K = length(de.skills)
    mm = build(de, ModelOptions(trade = :mrio, skills = true, labour_slack = :by_skill))
    hs = de.sectors[sectors_in(de, findfirst(==("RegionA"), de.regions))]
    res = run_dynamics(mm, dynoff(n_periods = 3,
        phils = (s, k, t) -> (s in hs && k == "high" && t >= 2) ? 1.05 : 1.0))
    sk(t, r) = res.skill[(res.skill.period .== t) .& (res.skill.region .== r), :]
    @test nrow(res.skill) == 3 * K * R && res.skill.skill[1:K] == de.skills
    for t in 1:3, (ri, r) in enumerate(de.regions)
        row, J = sk(t, r), sectors_in(de, ri)
        rg = res.regional[(res.regional.period .== t) .& (res.regional.region .== r), :]
        wk = [sum(de.l0_skill[J, k]) for k in 1:K]
        @test sum(row.employment) ≈ rg.employment[1] rtol = 1e-12
        @test sum(row.heads) ≈ rg.heads[1] rtol = 1e-9
        @test sum(row.hours) ≈ rg.hours[1] rtol = 1e-9
        @test sum(row.wage .* wk) / sum(de.l0[J]) ≈ rg.wage[1] rtol = 1e-12
        @test sum(row.unemployment .* wk) / sum(wk) ≈ rg.unemployment[1] rtol = 1e-12
    end
    M = mm.m
    for r in de.regions, (ki, k) in enumerate(de.skills)     # the index, not the aggregate
        @test sk(3, r).unemployment[ki] ≈ value(M[:URS][r, k]) atol = 1e-12
        @test sk(3, r).labour_scale[ki] ≈ value(M[:LSC][r]) * value(M[:LSCS][r, k]) atol = 1e-12
    end
    ih = findfirst(==("high"), de.skills)
    rel(t, r) = sk(t, r).wage[ih] / sk(t, r).wage[1]
    dr(r) = abs(rel(2, r) / rel(1, r) - 1)
    @test dr("RegionA") > 1e-6 && dr("RegionA") > dr("RegionB")   # the shocked tier's relative wage moves
    p3 = res.regional[res.regional.period .== 3, :output_price]
    @test all(isapprox.(res.regional.output_price[1:R], 1.0; atol = 1e-6))   # replication
    s3 = res.sectoral[res.sectoral.period .== 3, :price]
    wp(J) = sum(de.x0[J] .* s3[J]) / sum(de.x0[J])
    @test all(isapprox(p3[ri], wp(sectors_in(de, ri)); rtol = 1e-9) for ri in 1:R)
    @test !isapprox(p3[findfirst(==("RegionA"), de.regions)], 1.0; atol = 1e-6)
    rf = run_dynamics(build(de, ModelOptions(trade = :mrio)), dynoff(n_periods = 1))
    @test isempty(rf.skill) && names(rf.skill) == names(res.skill)
    ds = load_data(datadir("example_big"); skill_groups = ["u" => ["low", "med"], "s" => ["high"]])
    rspec = MCSpec(labour = rng -> LabourClosure(beta = 0.05 + 0.1 * rand(rng)))
    rs = run_scenarios(ds, [MCScenario(name = "s", opts = ModelOptions(trade = :mrio, skills = true,
        labour_slack = :by_skill), dyn = dynoff(n_periods = 2), spec = rspec, ndraws = 2)])["s"]
    bs = mc_bands(rs; frame = :skill)
    @test names(bs)[2:3] == ["region", "skill"] && nrow(bs) == 2 * 2 * length(ds.regions)
    @test "unemployment_pp_mean" in names(bs) && "wage_mean" in names(bs)
    ef = compare_to_baseline(res, res; frame = :skill)
    @test names(ef)[2:3] == ["region", "skill"] && nrow(ef) == nrow(res.skill) && all(ef.wage .== 0)
end
