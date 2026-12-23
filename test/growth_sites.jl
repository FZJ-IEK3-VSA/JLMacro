# Sites of the scale index ruled one by one, migration under growth, and the reread files.

@isdefined(GROWTH_CELLS) || include(joinpath(@__DIR__, "growth_setup.jl"))

const GSITE_KINDS = (:extensive, :intensive, :mixed)
"The drivers and indices of uniform growth of `kind` under options `o`."
gsite_path(o, kind; kw...) = kind === :extensive ? extensive(o, G; kw...) :
    kind === :intensive ? intensive(o, G; kw...) : mixed(o, 1.01, 1.015; kw...)
# off pins the anchor scale at one; the default activates it wherever a closure leaves the level
const GSITE_ANCHORS = (:off, :require)
"Test a run's anchor scale: off, held at one; on, active, at one or `moved` past that from it."
function gsite_anchor(mm, res, anchor; moved = 0.0)
    a = hasproperty(res.status, :anchor_scale) ? res.status.anchor_scale : [_anc(mm)]
    if anchor === :off
        @test value(mm.m[:ANCW]) == 0 && maximum(abs, a .- 1) <= 1e-14
    else
        @test value(mm.m[:ANCW]) == 1
        moved > 0 ? (@test maximum(abs, a .- 1) > moved) : (@test maximum(abs, a .- 1) <= 2e-13)
    end
end
"`balanced` on a cell read against its flat twin, the anchor scale it moves held to the twin's."
function gsite_twin(name, mm, dy, ix)
    m0 = deepcopy(mm)
    res = test_warns(() -> run_dynamics(mm, dy))
    rf = test_warns(() -> run_dynamics(m0, flat(dy)))
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    @test res.status.anchor_scale ≈ rf.status.anchor_scale rtol = 1e-13
    w = growth_deviations(res, ix, mm, dy; ref = rf)
    GROWTH_WORST[name] = w
    @test isempty(growth_off_path(w))
    return res
end
"Build `d` under `mo` with the scale switch and run its `kind` growth against the balanced path."
function gsite_cell(name, d, mo, dk, kind; ref = false, anchor = :off, moved = 0.0)
    o = ModelOptions(; baseline_scale = true, mo...)
    mm = build(d, o)
    dy, ix = gsite_path(o, kind; dk..., anchor)
    n = "$name $kind $anchor"
    res = moved > 0 ? gsite_twin(n, mm, dy, ix) : balanced(n, mm, dy, ix; ref)
    gsite_anchor(mm, res, anchor; moved)
    return mm, res
end
"Column `c` of frame `df` as a periods by regions `rs` matrix."
gsite_m(df, c, rs = DS.regions) = reduce(hcat, [df[df.region .== r, c] for r in rs])

const GSITE_DUTY = Dict(("RegionB:g3", "RegionA") => 0.1)

# the duty, spent from period one, moves the level the active anchor holds, on the twin too
@testset "spent duty seeded in period one: $dcl, $kind growth, anchor $anchor" for
        dcl in (:realised, :real), kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    mm, _ = gsite_cell("spent duty $dcl", DS, (armington = :cell, tariff = GSITE_DUTY,
                                               deficit_closure = dcl), (;), kind; ref = true,
                       anchor, moved = anchor === :off ? 0.0 : 1e-5)
    @test value(mm.m[:GSPD]) > 1e-6
end

# the twin check reads its own policy's scale: the other deficit closure's twin moves it apart
@testset "the flat twin's anchor scale is the grown run's own" begin
    o(dcl) = ModelOptions(baseline_scale = true, armington = :cell, tariff = GSITE_DUTY,
                          deficit_closure = dcl)
    function sc(dcl, dy)
        mm = build(DS, o(dcl))
        return test_warns(() -> run_dynamics(mm, dy)).status.anchor_scale
    end
    dy, _ = extensive(o(:realised), G; anchor = :require)
    a = sc(:realised, dy)
    @test a ≈ sc(:realised, flat(dy)) rtol = 1e-13
    @test !isapprox(a, sc(:real, flat(dy)); rtol = 1e-13)
end

@testset "an unset permit cap is slack on the national index: $kind growth, anchor $anchor" for
        kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    gsite_cell("ets unset cap", DS, (carbon = :ets, ets_clearing = :auxiliary), (;), kind; anchor)
end

@testset "an unset permit cap stays slack past tenfold growth, anchor $anchor" for
        anchor in GSITE_ANCHORS
    o = ModelOptions(baseline_scale = true, carbon = :ets, ets_clearing = :auxiliary)
    mm = build(DS, o)
    dy, ix = extensive(o, 1.8; anchor)
    gsite_anchor(mm, balanced("ets unset cap at 1.8 $anchor", mm, dy, ix), anchor)
    # the build's slack on the index; held at the build's level the cap bound in period five
    @test value(mm.m[:ETSCAP]) ≈ 10 * max(sum(carbon_base(DS, o)), 1.0) * 1.8^4 rtol = 1e-15
    @test value(mm.m[:ETSP]) == 0
end

@testset "welfare = :saving weighs saving at its benchmark: $kind growth, anchor $anchor" for
        kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    gsite_cell("welfare saving", DS, (welfare = :saving,), (;), kind; anchor)
end

const GSITE_COUPON = (debt_interest = 0.02, debt_interest_incidence = :government)
const GSITE_D0 = 0.2 * sum(DS.bhi_r)

@testset "the coupon on a zero stock: $agents, $kind growth, anchor $anchor" for
        (agents, mo) in (("national", (;)), ("regional", REG)), kind in GSITE_KINDS,
        anchor in GSITE_ANCHORS
    gsite_cell("coupon zero stock $agents", DS, mo, GSITE_COUPON, kind; anchor)
end

# the coupon is the rate on the opening stock, a realised level that follows the stock's law
@testset "the coupon on an opening stock follows its recursion: $sp, $kind, anchor $anchor" for
        sp in (:law, :constant_ratio), kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    o = ModelOptions(baseline_scale = true)
    mm = build(DS, o)
    dy, _ = gsite_path(o, kind; GSITE_COUPON..., debt0 = GSITE_D0, debt_feedback = :none,
                       stock_path = sp, anchor)
    res = test_warns(() -> run_dynamics(mm, dy))
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    @test growth_stock_residual(mm, dy, res, :debt)[1] <= 1e-15
    # under the law the stock outgrows the index, and the active anchor moves the level with it
    gsite_anchor(mm, res, anchor; moved = sp === :law && anchor !== :off ? 1e-3 : 0.0)
    # on its ratio the stock departs from nothing, so the coupon on the departure is rounding
    c = [value(mm.m[:DINT][r]) for r in DS.regions]
    sp === :law ? (@test all(>(1e-3 * GSITE_D0 * 0.02), c)) :
                  (@test maximum(abs, c) <= 1e-13 * GSITE_D0 * 0.02)
end

@testset "the depreciation fund rides the stock: $v, $kind growth, anchor $anchor" for
        v in (:replacement, :benchmark), kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    mm, _ = gsite_cell("depreciation_fund $v", DS, (depreciation_fund = v,), (;), kind; anchor)
    # KSC carries the replacement fund, the stock stated on the index
    @test value(mm.m[:KSC][DS.regions[1]]) ≈ (kind === :mixed ? 1.01 * 1.015 : G)^4 rtol = 1e-15
end

@testset "a national keynesian pool's index weighs its saving" begin
    dy = DynOptions(scale_lags = :adjusted)
    b = Dict("A" => 2.0, "B" => -0.5, "C" => 1.0)
    cx(sc, scp; pool = false, dy = dy) = (; R = 3, Rg = ["A", "B", "C"],
        member = [true, true, false], sav0_r = b, pool, prop = false,
        corpf0 = (saving = [1.0, 0.0, 5.0],), sc, scp, dyn = dy, scn = Ref(9.0), lagn = Ref(8.0))
    x, l = _pool_index(cx([1.1, 1.3, 2.0], [1.0, 1.2, 1.5]))
    # the members' benchmark saving, the third region outside the pool
    @test x ≈ 1 + (2.0 * 0.1 - 0.5 * 0.3) / 1.5 rtol = 1e-15
    @test l ≈ x / (1 + (-0.5 * 0.2) / 1.5) rtol = 1e-15
    x, _ = _pool_index(cx([1.1, 1.3, 2.0], [1.0, 1.2, 1.5]; pool = true))
    @test x ≈ 1 + (3.0 * 0.1 - 0.5 * 0.3) / 2.5 rtol = 1e-15
    @test _pool_index(cx([1.1, 1.3, 2.0], [1.0, 1.2, 1.5];
                         dy = DynOptions(scale_lags = :raw)))[2] == 1.0
    # equal indices keep the national index; a pool saving nothing on its indices is refused
    @test _pool_index(cx(fill(1.2, 3), fill(1.1, 3))) == (9.0, 8.0)
    b["A"] = 0.5
    @test_throws(
        r"^the keynesian pool's benchmark saving on its members' scale indices is -0\.0999\d*, so the pool has no base; set pool_members = :positive or investment_pool = :regional$",
        _pool_index(cx([1.1, 1.3, 2.0], [1.0, 1.2, 1.5])))
end

# under the rule RegionA and RoW save nothing at the benchmark, so the pool is B's
const GSITE_DEAD_POOL =
    r"^no positive benchmark saving in RegionA, RoW, left out of the keynesian pool; a pool with no member keeps its investment scale at one$"

@testset "a keynesian pool of the rule's saving on a run, anchor $anchor" for
        anchor in GSITE_ANCHORS
    fr(r, t) = (r == "RegionB" ? 1.01 : 1.03)^(t - 1)
    o = ModelOptions(baseline_scale = true, household = :rule)
    dk(cl, f = fr; kw...) = dynoff(; n_periods = 6, lref = f, kref = f, scale = f, scale_pop = f,
        scale_external = PW(1.01), investment_closure = cl, anchor, kw...)
    @test all(<=(0), _pool_saving0(DS, o)[[1, 3]]) && _pool_saving0(DS, o)[2] > 0
    # B's pool alone, its saving on a common index riding it; its loop grows only from a departure
    for f in (fr, (r, t) -> G^(t - 1))
        rk = test_warns(() -> run_dynamics(build(DS, o), dk(:keynesian, f;
                                                            unstable_pool = :warn)),
                        GSITE_DEAD_POOL, POOL_ROOT_WARN; allow = AUTO_EMISSIONS)
        @test all(==("LOCALLY_SOLVED"), rk.status.status)
        f === fr && continue
        rf = run_dynamics(build(DS, o), dk(:fixed, f))
        @test maximum(abs, rk.agg.investment ./ rf.agg.investment .- 1) <= 1e-12
    end
    # a pool of every region sums the rule's dissaving, which leaves it no base
    @test_throws(
        r"^pool_members = :all sums every region's benchmark saving into the keynesian pool, and it sums to -[\d.e+]+, so the pool has no base; set pool_members = :positive or investment_pool = :regional$",
        run_dynamics(build(DS, o), dk(:keynesian; pool_members = :all)))
end

@testset "smoothed keynesian investment under unequal regional growth, anchor $anchor" for
        anchor in GSITE_ANCHORS
    function inv(sp, w; fr = (r, t) -> (r == "RegionA" ? 1.03 : 1.01)^(t - 1), x = 1.01)
        mm = build(DS, ModelOptions(baseline_scale = true))
        res = run_dynamics(mm, dynoff(n_periods = 6, lref = fr, kref = fr, scale = fr,
            scale_pop = fr, scale_external = PW(x), investment_closure = :keynesian,
            investment_adj_speed = sp, investment_savings_ema = w, anchor = anchor))
        gsite_anchor(mm, res, anchor; moved = x == 1.01 ? 1e-4 : 0.0)
        return res.agg.investment
    end
    i1, u1 = inv(1.0, 1.0), inv(1.0, 1.0; fr = (r, t) -> G^(t - 1), x = G)
    # the gap is the pool's saving weights against income under unequal growth; uniform, rounding
    for (sp, w) in ((0.5, 1.0), (1.0, 0.5))
        @test maximum(abs, inv(sp, w) ./ i1 .- 1) < 2.5e-5
        @test maximum(abs, inv(sp, w; fr = (r, t) -> G^(t - 1), x = G) ./ u1 .- 1) <= 1e-15
    end
end

@testset "smoothed keynesian national pool: $kind growth, anchor $anchor" for
        kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    gsite_cell("keynesian smoothed", DS, (;), (investment_closure = :keynesian,
               investment_savings_ema = 0.5, investment_adj_speed = 0.5), kind; anchor)
end

# every migration option on a balanced path moves nobody
const GSITE_MIG = (migration = :flow, mig_wage_elast = 0.05, mig_ur_elast = 0.05)
const GSITE_MIGRATION = [
    ("flow additive", DS, (;), GSITE_MIG),
    ("flow harris_todaro", DS, (;), (migration = :flow, mig_wage_elast = 0.05,
                                     mig_signal = :harris_todaro)),
    ("flow mig_regions", DS, (;), (GSITE_MIG..., mig_regions = ["RegionA", "RegionB"])),
    ("flow per head", DS, (;), (GSITE_MIG..., mig_wage_basis = :head)),
    ("flow demand scaled", DS, (household = :rule,), (GSITE_MIG..., migration_demand = :scaled)),
    ("flow demand scaled les", DSL, (les = true, household = :rule),
     (GSITE_MIG..., migration_demand = :scaled, committed_index = :population)),
    ("by_skill additive", DS, (skills = true,), (GSITE_MIG..., migration = :by_skill)),
    ("by_skill harris_todaro", DS, (skills = true,),
     (migration = :by_skill, mig_wage_elast = 0.05, mig_signal = :harris_todaro)),
    ("by_skill slack by_skill", DS, (skills = true, labour_slack = :by_skill),
     (GSITE_MIG..., migration = :by_skill)),
    ("by_skill per head", DS, (skills = true,),
     (GSITE_MIG..., migration = :by_skill, mig_wage_basis = :head)),
    ("by_skill demand scaled", DS, (skills = true, household = :rule),
     (GSITE_MIG..., migration = :by_skill, migration_demand = :scaled))]

@testset "migration under uniform growth: $name, $kind growth, anchor $anchor" for
        (name, d, mo, dk) in GSITE_MIGRATION, kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    _, res = gsite_cell("migration $name", d, mo, dk, kind; anchor)
    @test maximum(abs, res.regional.mig_scale .- 1) <= 1e-13
end

@testset "growth carried by the external inflow, the index stating it: $kind, $anchor" for
        (kind, n, a) in ((:extensive, G, 1.0), (:mixed, 1.01, 1.015)), anchor in GSITE_ANCHORS
    o = ModelOptions(baseline_scale = true)
    s(r, t) = (n * a)^(t - 1)
    dy = dynoff(; n_periods = 5, report_detail = :extended, phil = (j, t) -> a^(t - 1),
                scale = s, scale_pop = (r, t) -> n^(t - 1), kref = s, scale_external = PW(n * a),
                GSITE_MIG..., mig_inflow = (r, t) -> n - 1, anchor)
    # the stock grows with the population it carries
    ix = (s = PW(n * a), n = PW(n), k = PW(1.0), over = Dict((:regional, :mig_scale) => :n),
          law = _growth_law(dy))
    mm = build(DS, o)
    gsite_anchor(mm, balanced("migration inflow $kind $anchor", mm, dy, ix), anchor)
    ms = build(DS, ModelOptions(baseline_scale = true, household = :rule))
    @test_throws(
        r"^migration_demand = :scaled moves demand with the labour stock, so an inflow stated in scale_pop counts twice; give the inflow in lref and scale_pop with mig_inflow = 0, or set migration_demand = :none$",
        run_dynamics(ms, _with(dy; migration_demand = :scaled)))
end

"Region A's income per head on its own index, 3 per cent a period against 1 elsewhere."
gsite_fa(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
"Unequal productivity growth, population held, under migration `mig`, `labour_index = li`."
function gsite_unequal(basis; mig = :flow, li = :productivity, anchor = :off)
    dy = dynoff(n_periods = 6, phil = (s, t) -> (startswith(s, "RegionA") ? 1.03 : 1.01)^(t - 1),
                scale = gsite_fa, kref = gsite_fa, scale_external = PW(1.01), migration = mig,
                mig_wage_elast = 0.5, mig_wage_basis = basis, labour_index = li, anchor = anchor)
    mm = build(DS, ModelOptions(baseline_scale = true, skills = mig === :by_skill))
    res = test_warns(() -> run_dynamics(mm, dy))
    gsite_anchor(mm, res, anchor; moved = 1e-4)
    return mm, dy, res
end
"Each tier's moved stock, wage and benchmark persons; the region is the one tier under :flow."
function gsite_tiers(mm, res, mig)
    lf, rg, sk = labour_force0(DS, mm.u0), res.regional, res.skill
    mig === :flow && return [(gsite_m(rg, :mig_scale), gsite_m(rg, :wage), vec(sum(lf; dims = 2)))]
    return [(gsite_m(sk[sk.skill .== k, :], :labour_scale), gsite_m(sk[sk.skill .== k, :], :wage),
             lf[:, ki]) for (ki, k) in enumerate(DS.skills)]
end
"Test each tier's moves against the signal on the frames' wages over `e`, deflators and persons."
function gsite_signal(mm, dy, res, mig, e)
    C = gsite_m(res.regional, :cpi)
    for (P, W, n0) in gsite_tiers(mm, res, mig), t in 1:5
        w, lw = W[t, :] ./ C[t, :] ./ e(t), n0 .* P[t, :]
        m = 0.5 .* log.(w ./ (sum(lw .* w) / sum(lw)))
        @test P[t + 1, :] ./ P[t, :] .- 1 ≈ m .- sum(lw .* m) / sum(lw) atol = 1e-15
    end
end

@testset "unequal productivity growth: $mig, the signal's wage per $basis, $anchor" for
        mig in (:flow, :by_skill), basis in (:efficiency, :head), anchor in GSITE_ANCHORS
    mm, dy, res = gsite_unequal(basis; mig, anchor)
    gsite_signal(mm, dy, res, mig,
                 t -> basis === :efficiency ? [gsite_fa(r, t) for r in DS.regions] : ones(3))
    # per head the faster region draws people on trend; per efficiency unit its terms of trade
    for (P, _, _) in gsite_tiers(mm, res, mig)
        basis === :head ? (@test P[end, 1] > 1.05) : (@test 0.99 < P[end, 1] < 1)
    end
end

# PLS and wage_index are per head; labour_index = :none indexes no wage rule to productivity
@testset "labour_index = :none: the signal reads the wage per head: $mig, $anchor" for
        mig in (:flow, :by_skill), anchor in GSITE_ANCHORS
    mm, dy, res = gsite_unequal(:efficiency; mig, li = :none, anchor)
    gsite_signal(mm, dy, res, mig, t -> ones(3))
    # jobs grow where productivity does, and people follow them
    U = gsite_m(res.regional, :unemployment)
    @test U[end, 1] < U[1, 1] - 0.015
    for (P, _, _) in gsite_tiers(mm, res, mig)
        @test P[end, 1] > 1.02
    end
end

@testset "the pool weighs persons where the move lands: $mig, $anchor" for
        mig in (:flow, :by_skill), anchor in GSITE_ANCHORS
    fr(r, t) = (r == "RegionA" ? 1.03 : 1.01)^(t - 1)
    o = ModelOptions(; baseline_scale = true, household = :rule,
                     (mig === :by_skill ? (skills = true,) : (;))...)
    mm = build(DS, o)
    res = test_warns(() -> run_dynamics(mm, dynoff(; n_periods = 5, lref = fr, kref = fr,
        scale = fr, scale_pop = fr, scale_external = PW(1.01), GSITE_MIG..., migration = mig,
        epsilon = (r, t) -> r == "RegionA" && t == 2 ? 0.1 : 0.0, anchor)))
    gsite_anchor(mm, res, anchor; moved = 1e-4)
    lf = labour_force0(DS, mm.u0)
    L = [fr(r, t) for t in 1:5, r in DS.regions]
    # persons per tier: the benchmark's, the stated supply and the moved stock
    Ps = mig === :flow ? [gsite_m(res.regional, :mig_scale)] :
         [gsite_m(res.skill[res.skill.skill .== k, :], :labour_scale) ./ L for k in DS.skills]
    N = mig === :flow ? [vec(sum(lf; dims = 2))] : [lf[:, k] for k in eachindex(DS.skills)]
    @test maximum(abs, Ps[1][end, :] .- 1) > 1e-4
    for (P, n) in zip(Ps, N), t in 1:4
        @test abs(sum(n .* L[t + 1, :] .* (P[t + 1, :] .- P[t, :]))) <=
              1e-12 * sum(n .* L[t + 1, :] .* P[t, :])
    end
end

@testset "migration_demand = :scaled carries the committed quantities with the movers" begin
    mm = build(DSL, ModelOptions(baseline_scale = true, les = true, household = :rule))
    mrun(dem) = (reset_model!(mm); test_warns(() -> run_dynamics(mm, dynoff(; n_periods = 4,
        GSITE_MIG..., migration_demand = dem, epsilon = (r, t) -> r == "RegionA" && t == 2 ?
        0.1 : 0.0))))
    res = mrun(:scaled)
    P = gsite_m(res.regional, :mig_scale)
    @test maximum(abs, P[end, :] .- 1) > 1e-4
    @test [value(mm.m[:CSHK][r]) for r in DS.regions] ≈ P[end, :] rtol = 1e-15
    mrun(:none)
    @test all(r -> value(mm.m[:CSHK][r]) == 1, DS.regions)
end

@testset "the wage basis refused where it reads nothing" begin
    mm = build(DS, ModelOptions(baseline_scale = true))
    @test_throws r"^unknown mig_wage_basis :wage; pick from :efficiency, :head$" run_dynamics(mm,
        dynoff(n_periods = 2, migration = :flow, mig_wage_basis = :wage))
    @test_throws(
        r"^mig_wage_basis sets the wage the migration signal reads, and migration = :none moves nobody; drop it$",
        run_dynamics(mm, dynoff(n_periods = 2, mig_wage_basis = :head)))
    @test_throws(
        r"^mig_wage_basis = :head departs from the wage per efficiency unit of the baseline's scale indices, which baseline_scale = false does not build, so the two read alike; drop it$",
        run_dynamics(build(DS, ModelOptions()), dynoff(n_periods = 2, migration = :flow,
                                                       mig_wage_basis = :head)))
    @test_throws(
        r"^mig_wage_basis = :head departs from the wage per efficiency unit of the wage rule, which labour_index = :none sets per head, so the two read alike; drop it$",
        run_dynamics(mm, dynoff(n_periods = 2, migration = :flow, mig_wage_basis = :head,
                                labour_index = :none)))
end

# ev against the benchmark when the committed bundle and the heads move
"The LES ev from the expenditure function at base prices on the period's quantities."
function gsite_les_ev(mm, r)
    d, M = mm.d, mm.m
    ri = findfirst(==(r), d.regions)
    gu = gross_up(d)[ri]
    sup = [(i, gu * (d.cons0[i, ri] - d.gamma0[i, ri])) for i in eachindex(d.sectors)
           if d.cons0[i, ri] - d.gamma0[i, ri] > 0]
    s0, g0 = sum(last, sup), gu * sum(d.gamma0[:, ri])
    # the Cobb-Douglas shares are the model's own; e(1, u) is the product over them
    b = [v / s0 for (_, v) in sup]
    q = [value(demand(M[:HH][r], M[:PDH][mm.ht[(i, ri)]])) for (i, _) in sup]
    k = value(M[:CSHK][r]) * value(M[:CSC][r])
    return k * g0 + prod((q ./ b) .^ b) - g0 - s0
end

@testset "the LES ev is the expenditure function at base prices: $ci, $kind, $anchor" for
        ci in (:population, :scale), kind in (:extensive, :mixed), anchor in GSITE_ANCHORS
    o = ModelOptions(baseline_scale = true, les = true)
    mm = build(DBL, o)
    dy, _ = gsite_path(o, kind; committed_index = ci, anchor,
                       epsilon = (r, t) -> r == DBL.regions[1] && t == 5 ? 0.1 : 0.0)
    res = test_warns(() -> run_dynamics(mm, dy))
    gsite_anchor(mm, res, anchor; moved = anchor === :off ? 0.0 : 1e-4)
    ev = gsite_m(res.regional, :ev, DBL.regions)[end, :]
    @test value(mm.m[:CSC][DBL.regions[1]]) * value(mm.m[:CSHK][DBL.regions[1]]) != 1
    @test ev ≈ [gsite_les_ev(mm, r) for r in DBL.regions] rtol = 1e-13
end

const GSITE_WELFARE = (("composite", DS, (;), (;)),
                       ("les population", DBL, (les = true,), (committed_index = :population,)),
                       ("les scale", DBL, (les = true,), (committed_index = :scale,)),
                       ("welfare saving", DS, (welfare = :saving,), (;)))

# committed on the population and income per head rising, LES :population has no balanced path
const GSITE_WELFARE_CELLS = [(c..., k) for c in GSITE_WELFARE for k in GSITE_KINDS
                             if c[1] != "les population" || k === :extensive]

@testset "welfare_basis = :per_head on the balanced path: $name, $kind, anchor $anchor" for
        (name, d, mo, dk, kind) in GSITE_WELFARE_CELLS, anchor in GSITE_ANCHORS
    _, ra = gsite_cell("ev aggregate $name", d, mo, dk, kind; anchor)
    mm, rp = gsite_cell("ev per head $name", d, mo, (dk..., welfare_basis = :per_head), kind;
                        anchor)
    n = kind === :extensive ? G : kind === :mixed ? 1.01 : 1.0
    for (ri, r) in enumerate(d.regions)
        E = ev_base(mm, ri)
        a, p = (gsite_m(x.regional, :ev, d.regions)[:, ri] for x in (ra, rp))
        @test p ≈ (a .+ E) ./ n .^ (0:4) .- E rtol = 1e-14 atol = 1e-14 * E
        # pure population growth leaves it at its first period; income per head moves it
        kind === :extensive ? (@test maximum(abs, p .- p[1]) <= 2e-12 * E) :
                              (@test all(diff(p) .> 1e-4 * E))
    end
end

"Region `r`'s LES ev per head: the supernumerary bundle's utility over `n` heads, less its base."
function gsite_les_head(mm, r, n)
    d, M = mm.d, mm.m
    ri = findfirst(==(r), d.regions)
    gu = gross_up(d)[ri]
    sup = [(i, gu * (d.cons0[i, ri] - d.gamma0[i, ri])) for i in eachindex(d.sectors)
           if d.cons0[i, ri] - d.gamma0[i, ri] > 0]
    s0 = sum(last, sup)
    b = [v / s0 for (_, v) in sup]
    q = [value(demand(M[:HH][r], M[:PDH][mm.ht[(i, ri)]])) / n for (i, _) in sup]
    return prod((q ./ b) .^ b) - s0
end

@testset "welfare_basis = :per_head under LES :population off the path: $kind, $anchor" for
        (kind, n) in ((:intensive, 1.0), (:mixed, 1.01)), anchor in GSITE_ANCHORS
    o = ModelOptions(baseline_scale = true, les = true)
    function rn(wb)
        mm = build(DBL, o)
        dy, ix = gsite_path(o, kind; committed_index = :population, welfare_basis = wb, anchor)
        return mm, dy, ix, test_warns(() -> run_dynamics(mm, dy))
    end
    ma, dy, ix, ra = rn(:aggregate)
    mm, _, _, rp = rn(:per_head)
    gsite_anchor(mm, rp, anchor; moved = anchor === :off ? 0.0 : 5e-6)
    # the committed bundle rides the heads and the rest income, so the shares move off the path
    @test growth_deviations(ra, ix, ma, dy)[(:regional, :ev)] > 5e-5
    for (ri, r) in enumerate(DBL.regions)
        E = ev_base(mm, ri)
        a, p = (gsite_m(x.regional, :ev, DBL.regions)[:, ri] for x in (ra, rp))
        @test value(mm.m[:CSC][r]) * value(mm.m[:CSHK][r]) ≈ n^4 rtol = 1e-15
        @test p ≈ (a .+ E) ./ n .^ (0:4) .- E rtol = 1e-14 atol = 1e-14 * E
        # per head the committed term cancels: what is left is the supernumerary bundle per head
        @test p[end] ≈ gsite_les_head(mm, r, n^4) rtol = 1e-13
        @test all(diff(p) .> 1e-2 * E)
    end
end

@testset "welfare_basis = :per_head counts the movers the demand carries" begin
    mm = build(DS, ModelOptions(household = :rule))
    ev(b) = (reset_model!(mm); x = test_warns(() -> run_dynamics(mm, dynoff(; n_periods = 4,
        GSITE_MIG..., migration_demand = :scaled, welfare_basis = b,
        epsilon = (r, t) -> r == "RegionA" && t == 2 ? 0.1 : 0.0))); x.regional)
    ra, rp = ev(:aggregate), ev(:per_head)
    P = gsite_m(ra, :mig_scale)
    @test maximum(abs, P[end, :] .- 1) > 1e-4
    E = [ev_base(mm, ri) for ri in eachindex(DS.regions)]'
    @test gsite_m(rp, :ev) ≈ (gsite_m(ra, :ev) .+ E) ./ P .- E rtol = 1e-14
    @test_throws(
        r"^welfare_basis = :per_head divides ev by the heads the household carries, which neither baseline_scale nor migration_demand = :scaled moves, so it reads as :aggregate; drop it$",
        run_dynamics(mm, dynoff(n_periods = 2, welfare_basis = :per_head)))
    @test_throws r"^unknown welfare_basis :head; pick from :aggregate, :per_head$" run_dynamics(mm,
        dynoff(n_periods = 2, welfare_basis = :head))
end

# household CO2 on the fuel the household buys rides its purchases
const GSITE_FUEL_NOTE =
    r"^household_emissions = :fuel: fuel is under half of the household's purchases of the goods carrying its CO2 in \S+ \(0\.\d+\)(, \S+ \(0\.\d+\))*, so that CO2 and its levy move with the whole good$"

@testset "household_emissions = :fuel: $name, $kind growth, anchor $anchor" for
        (name, mo, dk, ref) in (("untaxed", (;), (;), false),
                                ("levied", (carbon = :tax, carbon_hh = true),
                                 (carbon_price = cp2, carbon_price_hh = cph2), true)),
        kind in GSITE_KINDS, anchor in GSITE_ANCHORS
    o = ModelOptions(; baseline_scale = true, household_emissions = :fuel, mo...)
    mm = test_warns(() -> build(DS, o), GSITE_FUEL_NOTE)
    dy, ix = gsite_path(o, kind; dk..., anchor)
    # the levy moves the price level the active anchor holds, on the twin as on the grown run
    mv = ref && anchor !== :off ? 0.1 : 0.0
    n = "household fuel $name $kind $anchor"
    res = mv > 0 ? gsite_twin(n, mm, dy, ix) : balanced(n, mm, dy, ix; ref)
    gsite_anchor(mm, res, anchor; moved = mv)
end

const GSITE_O = ModelOptions(baseline_scale = true)

"The frames a draw keeps, from a direct run."
gsite_direct(mm, dy) = (res = run_dynamics(mm, dy);
                        (gdp = res.agg.gdp, consumption = gsite_m(res.regional, :consumption)))

# each draw differs from the scenario's own, under a spending cut that relative prices carry
gsite_cut(r, t) = r == "RegionA" && t >= 3 ? 0.1 : 0.0
@testset "a Monte Carlo draw on a growing baseline is its direct run: $name, $anchor" for
        (name, spec, d, g) in (
            ("an elasticity", MCSpec(elasticity_multipliers = Dict(:ESUB_C => rng -> 1.3)), DS, G),
            ("a rebuilt tax draw", MCSpec(tax = rng -> (ty = 1.2,)), retax(DS; ty_factor = 1.2),
             G),
            ("a drawn dyn", nothing, DS, 1.03)), anchor in GSITE_ANCHORS
    dy0, dy = (first(extensive(GSITE_O, x; anchor, epsilon = gsite_cut)) for x in (G, g))
    sp = spec === nothing ? MCSpec(dyn = rng -> dy) : spec
    mc = run_montecarlo(DS, GSITE_O, dy0, sp, 2)
    @test mc.n_ok == 2
    mm = build(d, GSITE_O)
    name == "an elasticity" && scale_elasticity!(mm, :ESUB_C, 1.3)
    x = gsite_direct(mm, dy)
    @test x.gdp[end] / x.gdp[1] > 1.07
    # the draw moves the run off the undrawn one
    dx = maximum(abs, x.consumption ./ gsite_direct(build(DS, GSITE_O), dy0).consumption .- 1)
    @test dx > 1e-5
    for i in 1:2
        @test mc.draws[:gdp][i, :] ≈ x.gdp rtol = 1e-14
        @test mc.regional[:consumption][i, :, :] ≈ x.consumption rtol = 1e-14
    end
end

@testset "scenarios on one build are their direct runs, anchor $anchor" for
        anchor in GSITE_ANCHORS
    o = ModelOptions(baseline_scale = true, household = :rule)
    dk, _ = extensive(o, G; closure = :scarred, anchor)
    sc = [("grown", dk), ("flat", flat(dk)), ("grown again", dk)]
    out = run_group(DS, o, sc)
    for (name, dy) in sc
        res = run_dynamics(build(DS, o), dy)
        for f in (:agg, :regional, :sectoral)
            a, b = getfield(out[name], f), getfield(res, f)
            @test names(a) == names(b)
            for c in names(a)
                eltype(a[!, c]) <: Real &&
                    @test isapprox(a[!, c], b[!, c]; rtol = 1e-15, atol = 0.0, nans = true)
            end
        end
    end
end

# a national agent's demand is placed on its regions' budgets in the period
"A :quantity national build solved on unequal growth under `anchor`, and its last period's index."
function gsite_national(anchor)
    mm = build(DS, ModelOptions(baseline_scale = true, national_allocation = :quantity))
    res = test_warns(() -> run_dynamics(mm, dynoff(n_periods = 3, report_detail = :extended,
        scale = gsite_fa, scale_pop = gsite_fa, lref = gsite_fa, kref = gsite_fa,
        scale_external = PW(1.01), anchor = anchor)))
    gsite_anchor(mm, res, anchor; moved = 1e-4)
    return mm, [gsite_fa(r, 3) for r in DS.regions]
end

@testset "the national footprint splits on each region's index, anchor $anchor" for
        anchor in GSITE_ANCHORS
    mm, v = gsite_national(anchor)
    fp(x) = emissions_footprint(mm; relsc = x).fr
    f1, f2 = fp(ones(3)), fp(v)
    # a common index leaves the shares, an unequal one moves them and keeps the total
    @test fp(fill(1.3, 3)) ≈ f1 rtol = 1e-15
    @test sum(f2) ≈ sum(f1) rtol = 1e-15
    @test f2[1] > f1[1] * (1 + 1e-4) && all(f2[2:3] .< f1[2:3])
end

@testset "trade and footprint split national demand on one key, anchor $anchor" for
        anchor in GSITE_ANCHORS
    mm, v = gsite_national(anchor)
    d, M, pb = mm.d, mm.m, public_budgets(DS, mm.opts)
    tf(x) = trade_flows(mm, mm.arm_r, pb; relsc = x)
    t0, t1, tv = trade_flows(mm, mm.arm_r, pb), tf(ones(3)), tf(v)
    @test t1[1] == t0[1] && t1[2] == t0[2]
    nk = emissions_footprint(mm; relsc = v).nkey
    dx, dm = zeros(3), zeros(3)
    cats = ((:GA, d.gov_r, :government), (:IA, d.inv_r, :investment),
            (national_budgets(d).n > 0 ? ((:NVA, d.invnt_r, :inventory),) : ())...)
    for (sym, fdm, cat) in cats
        w, wn = national_key(fdm, v)
        @test nk[sym][wn .!= 0, :] ≈ (w ./ wn)[wn .!= 0, :] rtol = 1e-15
        # origin nests are the model's own legs; the key places what buys the national good
        national_blocks(mm.opts, cat) && continue
        # the trade the key moves: each good's purchase over its buyers, now and at the cells
        for i in eachindex(d.sectors)
            net = sum(fdm[i, :])
            net > 0 || continue
            q = cd_in(M[sym], M[:PD][d.sectors[i]]) * value(M[sym])
            for rb in 1:3
                o = d.region_of[i]
                o == rb && continue
                x = q * (w[i, rb] / wn[i] - fdm[i, rb] / net)
                dm[rb] += x
                dx[o] += x
            end
        end
    end
    @test maximum(abs, dm) > 1e-6 * maximum(t1[2])
    @test tv[2] .- t1[2] ≈ dm rtol = 1e-10 atol = 1e-10 * maximum(t1[2])
    @test tv[1] .- t1[1] ≈ dx rtol = 1e-10 atol = 1e-10 * maximum(t1[1])
end

"The trade the signed split of a nested national row books under key `w`, by origin and buyer."
function gsite_signed(d, q, fdm, w)
    x, m = zeros(3), zeros(3)
    for i in axes(fdm, 1)
        pos, net, tot = sum(max.(w[i, :], 0)), sum(w[i, :]), sum(q[i, :])
        (net > 0 && pos > net) || continue
        o = d.region_of[i]
        for rb in 1:3
            o == rb && continue
            v = (q[i, rb] > 0 ? q[i, rb] * pos / net : 0.0) +
                (fdm[i, rb] < 0 ? tot * w[i, rb] / net : 0.0)
            x[o] += v
            m[rb] += v
        end
    end
    return x, m
end

@testset "the nested national releases split on the same key, anchor $anchor" for
        anchor in GSITE_ANCHORS
    mm = build(DS, ModelOptions(baseline_scale = true))
    res = test_warns(() -> run_dynamics(mm, dynoff(n_periods = 3, scale = gsite_fa,
        scale_pop = gsite_fa, lref = gsite_fa, kref = gsite_fa, scale_external = PW(1.01),
        anchor = anchor)))
    gsite_anchor(mm, res, anchor; moved = 1e-4)
    v, d, pb = [gsite_fa(r, 3) for r in DS.regions], mm.d, public_budgets(DS, mm.opts)
    @test national_blocks(mm.opts, :inventory)
    # example_small's inventories carry six rows netting releases inside a positive purchase
    f = d.invnt_r
    @test count(i -> 0 < sum(f[i, :]) < sum(max.(f[i, :], 0)), axes(f, 1)) == 6
    t0, t1, tv = (trade_flows(mm, mm.arm_r, pb; kw...) for kw in ((;), (relsc = ones(3),),
                                                              (relsc = v,)))
    @test t1[1] == t0[1] && t1[2] == t0[2]
    q = leg_matrix(national_legs(mm, :NVA, f), length(d.sectors), 3)
    (x1, m1), (xv, mv) = gsite_signed(d, q, f, f), gsite_signed(d, q, f, first(national_key(f, v)))
    @test maximum(abs, mv .- m1) > 1e-6 * maximum(t1[2])
    @test tv[2] .- t1[2] ≈ mv .- m1 rtol = 1e-10 atol = 1e-10 * maximum(t1[2])
    @test tv[1] .- t1[1] ≈ xv .- x1 rtol = 1e-10 atol = 1e-10 * maximum(t1[1])
end

# a factor market below PATH's resolution is never built
"example_small with `rows`' capital demand in `d0` cut to `v` each, the rest moved into tax."
function gsite_tiny_capital(rows, v, d0)
    return fixture_with("example_small", md -> nothing; frame! = df -> for i in rows
        # the table's residual profit stays, so the cell's capital demand lands on v
        c = v - (d0.kd0[findfirst(==(df.sector[i]), d0.sectors)] - df.cap0[i])
        df.tax0[i] += df.cap0[i] - c
        df.cap0[i] = c
    end)
end
# the cut cell is the one named, its income landing at the value cut to
const GSITE_FOLD_NOTE =
    r"^factor income below the solver's resolution \(factor_market_floor = 1.0e-5\) is moved into its sector's production tax: capital of RegionA:g0 \(7.0\d*e-7\); a moved capital cell's capital consumption and net operating surplus are set to zero$"

@testset "the shipped tables carry no factor cell below the floor" begin
    for d in (DS, load_data(datadir("example_big")))
        @test !any(v -> 0 < v < FACTOR_MARKET_FLOOR, d.kd0)
        @test !any(v -> 0 < v < FACTOR_MARKET_FLOOR, d.l0)
        # the column holds: output is inputs, factors and tax
        @test maximum(abs, d.x0 .- vec(sum(d.Z0, dims = 1)) .- d.imp0 .- d.l0 .- d.kd0 .-
                           d.tax0) <= 1e-8 * maximum(d.x0)
    end
    # the capped refinery's residue is its tax, so no sectoral market is built for it
    db = load_data(datadir("example_big"))
    @test db.kd0[findfirst(==("RegionB:Coke oven and petroleum refinery"), db.sectors)] == 0
end

@testset "a capital cell below the floor is folded into its tax, its column kept" begin
    # basic prices keep the consumption tax off the sellers, so only the cut cell moves
    d0 = load_data(datadir("example_small"); consumption_prices = :basic)
    d = test_warns(() -> load_data(gsite_tiny_capital([1], 7e-7, d0); consumption_prices = :basic),
                   GSITE_FOLD_NOTE; allow = LOAD_NOTES)
    # the cut reads the table's units off the load, which is unscaled
    @test d0.scale == 1 && d.scale == 1
    @test d.kd0[1] == 0 && d0.kd0[1] > 0
    @test d.tax0[1] + d.kd0[1] ≈ d0.tax0[1] + d0.kd0[1] rtol = 1e-15
    @test d.x0 == d0.x0 && d.l0 == d0.l0 && d.kd0[2:end] == d0.kd0[2:end]
    @test d.tax0[2:end] == d0.tax0[2:end] && d.tax_floor0 == d0.tax_floor0
    # a cut below zero is the loader's floor, which the floor's transfer records
    df = test_warns(() -> load_data(gsite_tiny_capital([1], -1.0, d0); consumption_prices = :basic);
                    allow = LOAD_NOTES)
    @test df.kd0[1] == 0 && df.tax_floor0 != d0.tax_floor0
    # no market is built for it under :sectoral, and the run solves
    mm = build(d, ModelOptions(capital_market = :sectoral))
    res = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.02 : 1.0))
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    # a region whose whole capital is below the floor is refused, the fix named
    J = findall(==(DS.regions[1]), [DS.regions[r] for r in DS.region_of])
    @test_throws(
        r"^the capital income of RegionA, [\d.e-]+, is below the solver's resolution \(factor_market_floor = 1\.0e-5\) net of its cells under that floor, so its market's price would be unresolved; merge RegionA into another region in the table$",
        load_data(gsite_tiny_capital(J, 1e-7, d0); consumption_prices = :basic))
end

"The fold on a two-sector region A with tiers `ls`, heads `h` and hours twice the heads."
function gsite_fold(ls; h = [10.0 2.0; 4.0 6.0], l0 = vec(sum(ls, dims = 2)))
    S, kd, cap = ["A:x", "A:y"], [2.0, 1.0], [2.0, 1.0]
    v = (; S, kd, cap, l0 = copy(l0), ls = copy(ls), tax = [1.0, 1.0], nos = copy(cap),
         cfc = zeros(2), h = copy(h), hr = 2 .* h)
    _fold_small_factors!(S, ["A"], ["low", "high"], [[1, 2]], v.kd, v.cap, v.l0, v.ls, v.tax,
                         v.nos, v.cfc, v.h, v.hr)
    return v
end
# no tier is left with heads and hours but no wage bill
gsite_billed(v) = all(v.ls[c] > 0 || v.h[c] == 0 && v.hr[c] == 0 for c in eachindex(v.ls))

@testset "a tier's wage bill below the floor is folded into its sector's tax" begin
    v = test_warns(() -> gsite_fold([3.0 4e-6; 2.0 3.0]),
                   r"^factor income below the solver's resolution .+: high labour of A:x \(4\.0e-6\); a moved tier's heads and hours join its sector's largest tier$")
    @test v.ls == [3.0 0.0; 2.0 3.0]
    @test v.l0 ≈ [3.0, 5.0] rtol = 1e-15
    @test v.tax ≈ [1 + 4e-6, 1.0] rtol = 1e-15
    @test v.kd == [2.0, 1.0]
    # the tier's heads and hours join the sector's largest tier, the sector's own kept
    @test v.h == [12.0 0.0; 4.0 6.0] && v.hr == 2 .* v.h && gsite_billed(v)
    # a sector whose every tier is below the floor loses its labour whole, its heads dropped
    w = test_warns(() -> gsite_fold([3.0 1.0; 4e-6 5e-6]),
                   r"^factor income below the solver's resolution .+: labour of A:y \(9\.0e-6\); its 10\.0 heads and 20\.0 hours are dropped$")
    @test w.ls == [3.0 1.0; 0.0 0.0] && w.l0 == [4.0, 0.0]
    @test w.tax ≈ [1.0, 1 + 9e-6] rtol = 1e-15
    @test w.h == [10.0 2.0; 0.0 0.0] && w.hr == 2 .* w.h && gsite_billed(w)
    # a tier the moves would empty keeps its cells, the build judging the market it makes of them
    for ls in ([3.0 4e-6; 5.0 2e-6], [3.0 6e-6; 5.0 6e-6])
        u = test_warns(() -> gsite_fold(ls))
        @test u.ls == ls && u.l0 == vec(sum(ls, dims = 2)) && u.tax == [1.0, 1.0]
    end
    # a scaled load's notice and refusal name the smaller scale
    @test_throws r"merge A into another region in the table or load with a scale below 1000\.0$" (
        _fold_small_factors!(["A:x"], ["A"], ["low"], [[1]], [1.0], [1.0], [1e-6], fill(1e-6, 1, 1),
                             [1.0], [1.0], [0.0], ones(1, 1), ones(1, 1), 1000.0))
end

"example_small with RegionA's high-tier wage bill scaled to `v` in all, the rest moved into tax."
gsite_thin_tier(v, d0) = fixture_with("example_small", md -> nothing; frame! = df -> begin
    J = findall(s -> startswith(s, "RegionA:"), df.sector)
    f = v / sum(df[J, "l0_high"])
    for i in J
        c = df[i, "l0_high"] * (1 - f)
        df[i, "l0_high"] -= c; df.l0[i] -= c; df.tax0[i] += c
    end
end)

@testset "a region's tier below the floor is refused by the build that prices it" begin
    d0 = load_data(datadir("example_small"); consumption_prices = :basic)
    d = test_warns(() -> load_data(gsite_thin_tier(5e-6, d0); consumption_prices = :basic);
                   allow = LOAD_NOTES)
    J = sectors_in(d, 1)
    @test 0 < sum(d.l0_skill[J, 3]) < FACTOR_MARKET_FLOOR && d.skills[3] == "high"
    # the load keeps the tier's cells: no build without tier markets prices them apart
    @test d.l0 ≈ d0.l0 .- (d0.l0_skill[:, 3] .- d.l0_skill[:, 3]) rtol = 1e-15
    for mo in (ModelOptions(), ModelOptions(labour_mobility = :cet))
        res = run_dynamics(build(d, mo),
                           dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.02 : 1.0))
        @test all(==("LOCALLY_SOLVED"), res.status.status)
    end
    for mo in (ModelOptions(skills = true), ModelOptions(skills = true, labour_mobility = :cet))
        @test_throws(
            r"^the high labour income of RegionA, [\d.]+e-6, is below the solver's resolution \(factor_market_floor = 1\.0e-5\), so its market's price would be unresolved; merge RegionA into another region in the table or set skills = false$",
            build(d, mo))
    end
    # a tier at the floor, its cells each below it, prices whole but not cell by cell under :cet
    d2 = test_warns(() -> load_data(gsite_thin_tier(1.2e-5, d0); consumption_prices = :basic);
                    allow = LOAD_NOTES)
    @test all(<(FACTOR_MARKET_FLOOR), d2.l0_skill[J, 3])
    @test FACTOR_MARKET_FLOOR <= sum(d2.l0_skill[J, 3]) < 1.3e-5
    @test build(d2, ModelOptions(skills = true)) isa MacroModel
    @test_throws(
        r"^the high labour of RegionA:\S+, [\d.e-]+, is below the solver's resolution \(factor_market_floor = 1\.0e-5\), so labour_mobility = :cet cannot price it; set labour_mobility = :perfect or merge its region into another in the table$",
        build(d2, ModelOptions(skills = true, labour_mobility = :cet)))
end

# pooled, a rate's receipts reach every budget in one ratio, so prices alone set the rates
gsite_pooled(i) = Regex("^a per-region $i instrument needs its receipts kept in the region, \
    which :national_pool does not do; set tax_incidence = :source_region or fiscal_scope = \
    :national\$")
@testset "a per-region $i instrument on pooled receipts is refused, $dn $form" for
        (D, dn) in ((DS, "example_small"), (DB, "example_big")), i in (:ty, :tc),
        form in (:additive, :scale)
    o(; kw...) = ModelOptions(; REG..., BAL..., fiscal_instrument = i, fiscal_tax_form = form,
                              kw...)
    @test_throws gsite_pooled(i) build(D, o())
    form === :additive && @test build(D, o(tax_incidence = :source_region)) isa MacroModel
end
