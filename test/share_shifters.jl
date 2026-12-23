@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# share shifters: a weight per intermediate cell, normalised over the buyer's class nest
const SS_DS = load_data(datadir("example_small"))
# the big table with g2 labelled materials and g1 a generator, so KLEMS fills en, ma and gen
ss_lab(s) = replace(s, r":g2$" => ":Chemicals and chemical products",
                    r":g1$" => ":Production of electricity by coal")
const SS_DK = load_data(first(splitext(fixture_with("example_big", md -> nothing;
    frame! = df -> (df.sector .= ss_lab.(df.sector); rename!(ss_lab, df))))))
const SS_KLEMS = (production = :klems, trade = :mrio)
const SS_GEN = (SS_KLEMS..., generation_nest = :technology)
const SS_FUEL = (
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg",
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$")

"The refusal message of f, or nothing."
ss_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A build of `d` with the shifters on and options `kw`."
ss_build(d; kw...) = build(d, ModelOptions(; share_shifters = true, kw...))

"The first buyer with `k` or more cells in class nest `nest`, and those inputs."
function ss_group(mm, nest; k = 2)
    ns = nest_shares(mm)
    for b in unique(ns.buyer)
        x = ns.input[(ns.buyer .== b) .& (ns.nest .== nest)]
        length(x) >= k && return b, x
    end
    error("no $nest nest of $k cells")
end

"Weights `ws` (input => weight) on buyer `b` from period `from`, one elsewhere."
ss_w(b, ws; from = 2) = (i, s, t) -> t >= from && s == b ? get(ws, i, 1.0) : 1.0

"A fixed weight in (0.25, 1.75) per cell, apart for every cell."
ss_spread(d) = (i, s, t) -> (x = findfirst(==(i), d.sectors) + 7 * findfirst(==(s), d.sectors);
                             1 + 0.75 * sin(1.3 * x))

"Largest gap, relative past one, over the numeric columns of two runs' frames."
function ss_gap(a, b)
    g = 0.0
    for f in (:agg, :regional, :sectoral, :skill), c in names(getfield(a, f))
        x, y = getfield(a, f)[!, c], getfield(b, f)[!, c]
        eltype(x) <: Union{Missing,Number} || continue
        for (u, v) in zip(x, y)
            (ismissing(u) || ismissing(v) || isnan(u) && isnan(v)) && continue
            g = max(g, abs(u - v) / max(abs(v), 1.0))
        end
    end
    return g
end

"Whether two runs' frames are equal, bit for bit."
ss_same(a, b) = all(f -> isequal(getfield(a, f), getfield(b, f)),
                    (:agg, :regional, :sectoral, :skill, :status))

"The solved purchase of input `i` by buyer `j` (sector names) in the model's last period."
function ss_q(mm, i, j)
    d, y = mm.d, mm.m[:Y][j]
    c = _pdv(mm, findfirst(==(i), d.sectors), d.region_of[findfirst(==(j), d.sectors)])
    return cd_in(y, c) * value(y)
end

"The one input netput of cell (i, j), sector names."
function ss_netput(mm, i, j)
    d = mm.d
    c = _pdv(mm, findfirst(==(i), d.sectors), d.region_of[findfirst(==(j), d.sectors)])
    return only(N for N in MPSGE.netputs(mm.m[:Y][j], c) if N isa MPSGE.Input)
end

"Expression or parameter `x` at the start values, the parameters' values among them: no solve."
ss_at(x) = x isa MPSGE.ScalarParameter ? value(x) : _nl_eval(start_value, x)

"Set SHW to period t's multipliers of `dy`, or to its raw weights."
function ss_set!(mm, dy, t; raw = false)
    m = _share_multipliers(mm, dy, t)
    foreach(k -> set_value!(mm.m[:SHW][k], raw ? m.weight[k] : m.multiplier[k]),
            eachindex(m.weight))
end

relgap(a, b) = maximum(abs.(a .- b) ./ abs.(b))
"Region column c of run r at period t, in region order."
ss_reg(d, r, c, t) = [r.regional[(r.regional.period .== t) .& (r.regional.region .== x), c][1]
                      for x in d.regions]
"Each region's sum of sector column c of run r at period t."
ss_by_region(d, r, c, t) = (s = r.sectoral[r.sectoral.period .== t, :];
    [sum(s[in.(s.sector, Ref(d.sectors[sectors_in(d, ri)])), c]) for ri in eachindex(d.regions)])

"Production, income and, under regional agents, spending products agree in every region and period."
function ss_sides(mm, dy)
    d = mm.d
    kw = (sector_accounts = true, report_detail = :extended, gdp_valuation = :factor_cost)
    p = (reset_model!(mm); run_dynamics(mm, _with(dy; kw...)))
    i = (reset_model!(mm); run_dynamics(mm, _with(dy; kw..., gdp_side = :income)))
    @test nrow(p.agg) == dy.n_periods == nrow(i.agg)
    for t in 1:dy.n_periods
        gn = ss_reg(d, p, :gdp_nominal, t)
        @test relgap(gn, ss_reg(d, i, :gdp, t) .* ss_reg(d, i, :consumer_price, t)) <= 1e-10
        @test relgap(ss_by_region(d, p, :value_added_nominal, t), gn) <= 1e-10
        mm.opts.public_agents === :regional &&
            @test relgap(ss_reg(d, p, :gdp_nominal_expenditure, t), gn) <= 1e-10
    end
    return p
end

@testset "off: no parameter, the accessors and a moved weight refused" begin
    d = SS_DS
    m0 = build(d, ModelOptions())
    @test m0.shw === nothing && !haskey(MPSGE.object_dict(m0.m), :SHW) && isempty(m0.phic)
    fix = "this build carries no share shifters; build with ModelOptions(share_shifters = true)"
    @test ss_msg(() -> nest_shares(m0)) == fix
    @test ss_msg(() -> share_multipliers(m0, dynoff(), 2)) == fix
    i, j = d.sectors[3], d.sectors[1]
    @test d.Z0[3, 1] > 0
    @test ss_msg(() -> run_dynamics(m0, dynoff(n_periods = 2,
                                                share_weight = ss_w(j, Dict(i => 1.1))))) ==
        "period 2: share_weight on $i in $j shifts the cell's share of its nest, which \
         share_shifters = false does not build; build with ModelOptions(share_shifters = true)"
    # phic is probed on every bought cell too, not on the diagonal alone
    @test ss_msg(() -> run_dynamics(build(d, ModelOptions()), dynoff(n_periods = 2,
        phic = (a, s, t) -> (a, s) == (i, j) ? 1.1 : 1.0))) ==
        "period 2: phic on $i in $j drives per-cell productivity, which cell_productivity = \
         false does not build; build with ModelOptions(cell_productivity = true)"
    # cell productivity alone carries no shifter, and still refuses a moved weight
    mc = build(d, ModelOptions(cell_productivity = true))
    @test mc.shw === nothing && length(mc.phic) == count(>(0), d.Z0)
    @test ss_msg(() -> run_dynamics(mc, dynoff(n_periods = 2, share_weight = (a, s, t) -> 0.9))) ==
        "period 2: share_weight on $(d.sectors[1]) in $(d.sectors[1]) shifts the cell's share of \
         its nest, which share_shifters = false does not build; build with \
         ModelOptions(share_shifters = true)"
    # a cell productivity divides the coefficient, so it must be positive
    @test ss_msg(() -> (reset_model!(mc); run_dynamics(mc, dynoff(n_periods = 2,
        phic = (a, s, t) -> (a, s) == (i, j) ? 0.0 : 1.0)))) ==
        "period 2: the productivity of $i in $j is 0.0; give a positive productivity: the \
         coefficient divides by it"
end

@testset "on: one parameter per bought cell, grouped as the build routes it" begin
    for (d, o) in ((SS_DS, (;)), (SS_DS, (armington = :none,)), (SS_DS, (production = :ces,)),
                   (SS_DK, SS_KLEMS), (SS_DK, (SS_KLEMS..., klems_materials = :all)),
                   (SS_DK, SS_GEN))
        mm = ss_build(d; o...)
        ns = nest_shares(mm)
        @test length(mm.m[:SHW]) == nrow(ns) == count(>(0), d.Z0) && isempty(mm.phic)
        @test Set(zip(ns.input, ns.buyer)) ==
              Set((d.sectors[i], d.sectors[j]) for i in axes(d.Z0, 1), j in axes(d.Z0, 2)
                  if d.Z0[i, j] > 0)
        @test all(g -> sum(g.share) ≈ 1, groupby(ns, [:buyer, :nest]))
        @test ns.value == [d.Z0[findfirst(==(i), d.sectors), findfirst(==(b), d.sectors)]
                           for (i, b) in zip(ns.input, ns.buyer)]
        # where no origin nest spans two classes, the groups are input_nests' classes
        if mm.opts.armington !== :cell || mm.opts.production === :klems
            gen = gen_rows(d, mm.opts)
            cls = Dict((d.sectors[i], d.sectors[j]) => c for j in eachindex(d.sectors)
                       for (i, c) in input_nests(d, mm.opts, j, gen, false))
            @test all(cls[(i, b)] === n for (i, b, n) in zip(ns.input, ns.buyer, ns.nest))
        end
    end
    @test Set(nest_shares(ss_build(SS_DK; SS_KLEMS...)).nest) == Set([:en, :ma, :s])
    @test Set(nest_shares(ss_build(SS_DK; SS_KLEMS..., klems_materials = :all)).nest) ==
          Set([:en, :ma, :ot])
    @test Set(nest_shares(ss_build(SS_DK; SS_GEN...)).nest) == Set([:en, :gen, :ma, :s])
    # an origin nest sits under its value majority's class, and its cells are grouped there
    mm = ss_build(SS_DS)
    ns = nest_shares(mm)
    gen = gen_rows(SS_DS, mm.opts)
    moved = [(i, b) for (i, b, n) in zip(ns.input, ns.buyer, ns.nest)
             if Dict(input_nests(SS_DS, mm.opts, findfirst(==(b), SS_DS.sectors), gen))[
                    findfirst(==(i), SS_DS.sectors)] !== n]
    @test !isempty(moved)
    @test all(!isempty(g.origin) for g in mm.shw.groups if length(g.cells) > 1)
end

@testset "weights one: the switch-off run to solver tolerance" begin
    sh = (n_periods = 3, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0, sector_accounts = true)
    for (d, o, dk) in ((SS_DS, (;), (;)),
                       (SS_DS, (productivity_form = :quantity,),
                        (phim = (s, t) -> t >= 2 ? 1.05 : 1.0,)),
                       (SS_DS, (production = :leontief,), (;)),
                       (SS_DK, SS_KLEMS, (;)))
        dy = dynoff(; sh..., dk...)
        off = run_dynamics(build(d, ModelOptions(; o...)), dy)
        on = run_dynamics(ss_build(d; o...), dy)
        @test ss_gap(on, off) <= 1e-9
    end
end

@testset "nest costs at reference prices, and the shares the weights set: $name" for
        (name, d, o) in (("adapted, cell", SS_DS, (;)),
                         ("leontief", SS_DS, (production = :leontief,)),
                         ("ces, no origin nest", SS_DS, (production = :ces, armington = :none)),
                         ("quantity form", SS_DS, (productivity_form = :quantity,)),
                         ("region composites", SS_DS, (armington = :region,)),
                         ("klems", SS_DK, SS_KLEMS),
                         ("klems nested, all materials", SS_DK,
                          (SS_KLEMS..., klems_nesting = :nested, klems_materials = :all)),
                         ("klems generators", SS_DK, SS_GEN))
    mm = ss_build(d; o...)
    M, S, sh = mm.m, d.sectors, mm.shw
    dy = dynoff(n_periods = 2, share_weight = ss_spread(d))
    keys_ = unique((S[g.buyer], g.nest) for g in sh.groups)
    cost() = ([ss_at(MPSGE.cost_function(M[:Y][b], c)) for (b, c) in keys_],
              [ss_at(MPSGE.cost_function(M[:Y][b])) for b in S])
    unit() = [ss_at(MPSGE.unit_cost_function(M[:Y][b], c)) for (b, c) in keys_]
    n0, t0 = cost()
    ss_set!(mm, dy, 2)
    n1, t1 = cost()
    @test relgap(n1, n0) <= 1e-10 && relgap(t1, t0) <= 1e-10
    @test maximum(abs.(unit() .- 1)) <= 1e-10
    @test any(!=(1), value.(M[:SHW]))
    # each cell's value at reference prices: s0 w / sum(s0 w) of its class nest
    if mm.opts.armington !== :region
        sm = share_multipliers(mm, dy, 2)
        v = [ss_at(compensated_demand(ss_netput(mm, i, b))) *
             ss_at(MPSGE.reference_price(ss_netput(mm, i, b)))
             for (i, b) in zip(sm.input, sm.buyer)]
        for g in groupby(DataFrame(sm; copycols = true), [:buyer, :nest])
            r = parentindices(g)[1]
            want = g.share .* g.weight ./ sum(g.share .* g.weight)
            @test maximum(abs.(v[r] ./ sum(v[r]) .- want)) <= 1e-10
            @test g.reference_share ≈ want rtol = 1e-12
        end
    end
    # the weights unnormalised move the sector's cost: the normalisation is what holds it
    ss_set!(mm, dy, 2; raw = true)
    @test relgap(cost()[2], t0) > 1e-3
end

@testset "a shift in one buyer's nest from period 2: accounts, purchases, the supplier" begin
    d = SS_DS
    mm = ss_build(d)
    b, ins = ss_group(mm, :ne; k = 3)
    # favour the input the buyer weighs most in its supplier's sales, cut another
    up = ins[argmax([d.Z0[findfirst(==(i), d.sectors), findfirst(==(b), d.sectors)] /
                     d.x0[findfirst(==(i), d.sectors)] for i in ins])]
    dn = first(filter(!=(up), ins))
    dy = dynoff(n_periods = 4, share_weight = ss_w(b, Dict(up => 2.0, dn => 0.5)))
    sm = share_multipliers(mm, dy, 2)
    @test sm.multiplier[(sm.buyer .== b) .& (sm.input .== up)][1] > 1.5
    @test all(==(1), share_multipliers(mm, dy, 1).multiplier)
    r = ss_sides(mm, dy)
    q = [ss_q(mm, i, b) for i in (up, dn)]
    r0 = ss_sides(mm, dynoff(n_periods = 4))
    q0 = [ss_q(mm, i, b) for i in (up, dn)]
    @test q[1] > 1.5 * q0[1] && q[2] < 0.6 * q0[2]
    out(x, s, t) = x.sectoral.output[(x.sectoral.sector .== s) .& (x.sectoral.period .== t)][1]
    @test out(r, up, 1) == out(r0, up, 1)
    @test all(t -> out(r, up, t) > out(r0, up, t) + 1e-4, 2:4)
end

@testset "a uniform weight on a group is the weights-one run, bit for bit" begin
    d = SS_DS
    mm = ss_build(d)
    b = d.sectors[2]
    base = (reset_model!(mm); run_dynamics(mm, dynoff(n_periods = 3)))
    uni = dynoff(n_periods = 3, share_weight = (i, s, t) -> s == b ? 2.5 : 1.0)
    @test all(==(1), share_multipliers(mm, uni, 3).multiplier)
    @test ss_same((reset_model!(mm); run_dynamics(mm, uni)), base)
    # one cell's weight equal to its group's others is the same as none
    g = mm.shw.groups[findfirst(g -> length(g.cells) > 2, mm.shw.groups)]
    gb = d.sectors[g.buyer]
    all7 = Set(d.sectors[mm.shw.cell[k][1]] for k in g.cells)
    dy7 = dynoff(n_periods = 3, share_weight = (i, s, t) -> s == gb && i in all7 ? 0.7 : 1.0)
    @test ss_same((reset_model!(mm); run_dynamics(mm, dy7)), base)
end

@testset "productivity_form with the shifters on" begin
    d = SS_DS
    fl, fk = 1.1, 0.95
    shk = dynoff(n_periods = 2, phil = (s, t) -> t >= 2 ? fl : 1.0,
                 phik = (s, t) -> t >= 2 ? fk : 1.0)
    for (form, e) in ((:augmenting, σ -> σ - 1), (:quantity, σ -> -1))
        mm = ss_build(d; productivity_form = form)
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
    # a Leontief leg's quantity ignores its reference price, and a share weight is a quantity
    b = d.sectors[4]
    lo(f, sw) = run_dynamics(ss_build(d; production = :leontief, productivity_form = f),
                             dynoff(n_periods = 3, phim = (s, t) -> t >= 2 ? 1.05 : 1.0,
                                    share_weight = sw))
    for sw in ((i, s, t) -> 1.0, ss_w(b, Dict(d.sectors[1] => 1.6, d.sectors[2] => 0.4)))
        ra, rq = lo(:augmenting, sw), lo(:quantity, sw)
        for (fa, fq) in ((ra.agg, rq.agg), (ra.regional, rq.regional), (ra.sectoral, rq.sectoral)),
            c in names(fa)
            eltype(fa[!, c]) <: Number || continue
            @test isapprox(fa[!, c], fq[!, c]; rtol = 1e-10)
        end
    end
end

@testset "refusals" begin
    d = SS_DS
    mm = ss_build(d)
    b, ins = ss_group(mm, :ne; k = 3)
    go(f) = ss_msg(() -> (reset_model!(mm);
                          run_dynamics(mm, dynoff(n_periods = 2, share_weight = f))))
    for v in (-1.0, NaN, Inf)
        @test go(ss_w(b, Dict(ins[2] => v))) == "period 2: the share weight of $(ins[2]) in $b \
            is $v; give a finite, non-negative weight"
    end
    @test go((i, s, t) -> t >= 2 && s == b && i in ins ? 0.0 : 1.0) == "period 2: every share \
        weight in the \
        ne nest of $b is zero, which leaves the nest nothing to buy; give one of its inputs a \
        positive weight"
    # zero on every origin of a good leaves its origin nest empty
    g = first(g for g in mm.shw.groups if !isempty(g.origin) &&
              length(g.cells) > maximum(length, g.origin))
    o = first(g.origin)
    zs = Set(d.sectors[first(mm.shw.cell[k])] for k in o)
    gb = d.sectors[g.buyer]
    @test go((i, s, t) -> t >= 2 && s == gb && i in zs ? 0.0 : 1.0) == "period 2: every share \
        weight on the origins of $(join(d.sectors[first.(mm.shw.cell[o])], ", ")) in $gb is \
        zero, which leaves their origin nest nothing to buy, and its CES no share to divide by; \
        give one of them a positive weight"
    @test ss_msg(() -> share_multipliers(mm, dynoff(), 0)) ==
          "share_multipliers reads period 0; give a period from 1"
    # the build stays usable after a refusal
    reset_model!(mm)
    @test nrow(run_dynamics(mm, dynoff(n_periods = 2)).agg) == 2
end

@testset "reset_model! restores SHW; a run after it is a fresh build's" begin
    d = SS_DS
    mm = ss_build(d)
    b, ins = ss_group(mm, :s)
    dy = dynoff(n_periods = 3, share_weight = ss_w(b, Dict(ins[1] => 3.0)))
    r1 = run_dynamics(mm, dy)
    @test any(!=(1), value.(mm.m[:SHW]))
    reset_model!(mm)
    @test all(==(1), value.(mm.m[:SHW]))
    @test ss_same(run_dynamics(mm, dy), r1)
    @test ss_same(run_dynamics(ss_build(d), dy), r1)
end

@testset "a zero weight phases a cell out: $name" for (name, d, o, nest) in
        (("klems en", SS_DK, SS_KLEMS, :en), ("klems ma", SS_DK, SS_KLEMS, :ma),
         ("leontief", SS_DS, (production = :leontief,), :s),
         ("adapted root", SS_DS, (armington = :none,), :s),
         ("one origin of a good", SS_DS, (;), :ne))
    mm = ss_build(d; o...)
    b, ins = ss_group(mm, nest)
    z = ins[1]
    dy = dynoff(n_periods = 3, share_weight = ss_w(b, Dict(z => 0.0)))
    r = ss_sides(mm, dy)
    @test all(==("LOCALLY_SOLVED"), r.status.status)
    @test ss_q(mm, z, b) == 0
    @test ss_q(mm, ins[2], b) > 0
end

@testset "phic and a share weight on the same cell: $form" for form in (:augmenting, :quantity)
    d = SS_DS
    mm = ss_build(d; cell_productivity = true, productivity_form = form)
    b, ins = ss_group(mm, :ne; k = 3)
    c = ins[1]
    dy = dynoff(n_periods = 3, phic = (i, s, t) -> (i, s) == (c, b) && t >= 2 ? 1.25 : 1.0,
                share_weight = ss_w(b, Dict(c => 2.0)))
    ss_sides(mm, dy)
    N = ss_netput(mm, c, b)
    m = share_multipliers(mm, dy, 3)
    mc = m.multiplier[(m.buyer .== b) .& (m.input .== c)][1]
    z = d.Z0[findfirst(==(c), d.sectors), findfirst(==(b), d.sectors)]
    # the share multiplier is a quantity, the cell productivity a divisor in either form
    val(x) = x isa Number ? x : value(x)
    @test val(MPSGE.base_quantity(N)) ≈ z * mc / 1.25 rtol = 1e-12
    @test val(MPSGE.reference_price(N)) == (form === :augmenting ? 1.25 : 1)
end

@testset "origin nests: weights shift between the origins of a good" begin
    d = SS_DS
    mm = ss_build(d; armington = :cell)
    g = first(g for g in mm.shw.groups if !isempty(g.origin) && length(first(g.origin)) > 1)
    b = d.sectors[g.buyer]
    o = d.sectors[first.(mm.shw.cell[first(g.origin)])]
    dom = filter(s -> d.region_of[findfirst(==(s), d.sectors)] ==
                      d.region_of[g.buyer], o)
    fo = first(filter(!in(dom), o))
    dy = dynoff(n_periods = 2, share_weight = ss_w(b, Dict(fo => 2.0)))
    r = ss_sides(mm, dy)
    q = [ss_q(mm, s, b) for s in o]
    ss_sides(mm, dynoff(n_periods = 2))
    q0 = [ss_q(mm, s, b) for s in o]
    k = findfirst(==(fo), o)
    @test q[k] > 1.5 * q0[k]
    @test all(q[l] < q0[l] for l in eachindex(o) if l != k)
end

@testset "a shift under other builds: $name" for (name, d, o) in (
        ("klems", SS_DK, SS_KLEMS), ("ces", SS_DS, (production = :ces,)),
        ("leontief", SS_DS, (production = :leontief,)),
        ("adapted regional", SS_DS, (public_agents = :regional,)),
        ("region composites", SS_DS, (armington = :region,)),
        ("skills", SS_DS, (skills = true,)),
        ("quantity form", SS_DS, (productivity_form = :quantity,)))
    mm = ss_build(d; o...)
    nest = o === SS_KLEMS ? :en : mm.opts.production === :leontief ? :s : :ne
    b, ins = ss_group(mm, nest)
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> t == 3 ? 0.1 : 0.0,
                share_weight = ss_w(b, Dict(ins[1] => 1.8, ins[2] => 0.6)))
    ss_sides(mm, dy)
    # region composites buy no origin variety, so the cells' purchases are not apart
    if mm.opts.armington !== :region
        q = ss_q(mm, ins[1], b) / ss_q(mm, ins[2], b)
        ss_sides(mm, _with(dy; share_weight = (i, s, t) -> 1.0))
        @test q > 2 * ss_q(mm, ins[1], b) / ss_q(mm, ins[2], b)
    end
end

@testset "baseline scale: a shift on a growing path" begin
    d = SS_DS
    mm = ss_build(d; baseline_scale = true)
    b, ins = ss_group(mm, :ne)
    g = (r, t) -> 1.03^(t - 1)
    dy = dynoff(n_periods = 3, lref = g, scale = g, scale_pop = g, kref = g,
                scale_external = t -> 1.03^(t - 1), share_weight = ss_w(b, Dict(ins[1] => 1.5)))
    ss_sides(mm, dy)
end

@testset "the fuel levy follows the shifted fuel purchases" begin
    d = SS_DS
    o = ModelOptions(carbon = :tax, carbon_levy = :fuel, share_shifters = true)
    mm = test_warns(() -> build(d, o), SS_FUEL...; allow = AUTO_EMISSIONS)
    cc = fuel_content(d)
    j = argmax(vec(sum(d.qcarb, dims = 1)))
    i = argmax(cc[:, j])
    b, f = d.sectors[j], d.sectors[i]
    cp = 0.25 / maximum(d.co2 ./ d.x0)
    dk = (carbon_price = (s, t) -> t >= 2 ? cp : 0.0,)
    emis(r, x) = r.sectoral.co2[(r.sectoral.sector .== x) .& (r.sectoral.period .== 2)][1]
    outp(r, x) = r.sectoral.output[(r.sectoral.sector .== x) .& (r.sectoral.period .== 2)][1]
    res = Dict{Float64,Any}()
    for w in (1.0, 0.2)
        r = ss_sides(mm, dynoff(; n_periods = 2, dk..., share_weight = ss_w(b, Dict(f => w))))
        # the buyer's emissions: the rest on output, the fuel legs at their solved purchases
        fuel = sum(cc[k, j] * ss_q(mm, d.sectors[k], b) for k in axes(cc, 1) if cc[k, j] > 0)
        rest = (d.co2[j] - sum(d.qcarb[:, j])) * outp(r, b)
        @test emis(r, b) ≈ rest + fuel rtol = 1e-10
        res[w] = (q = ss_q(mm, f, b), e = emis(r, b), fuel)
    end
    sm = share_multipliers(mm, dynoff(share_weight = ss_w(b, Dict(f => 0.2))), 2)
    m = sm.multiplier[(sm.buyer .== b) .& (sm.input .== f)][1]
    @test m < 0.9
    @test res[0.2].q / res[1.0].q < (1 + m) / 2
    @test res[0.2].fuel < res[1.0].fuel
end

@testset "check_growth: a constant weight from period 2 keeps the path balanced" begin
    d = SS_DS
    mm = ss_build(d; baseline_scale = true)
    b, ins = ss_group(mm, :ne)
    for sw in (ss_w(b, Dict(ins[1] => 1.5, ins[2] => 0.5)),
               (i, s, t) -> s == b && i == ins[1] ? 1 + 0.1 * t : 1.0)
        c = check_growth(mm, dynoff(n_periods = 4, share_weight = sw); ratios = false)
        @test c.ok === true && c.balanced
    end
end

@testset "the driver's plumbing: measurements, marks, regimes, period one" begin
    d = SS_DS
    mm = ss_build(d)
    b, ins = ss_group(mm, :ne)
    sw = ss_w(b, Dict(ins[1] => 1.5); from = 1)
    dy = dynoff(n_periods = 2, share_weight = sw)
    @test :share_weight in DRIVER_FIELDS && :share_weight ∉ PERIOD_ONE_DRIVERS
    @test _unshocked(dy)[:share_weight] === DynOptions().share_weight
    @test _unshocked(as_baseline(dy))[:share_weight] === sw
    dc = _start_run(mm, dy)
    n = length(_driver_values(dc, dy, 2))
    @test n == length(_driver_values(_start_run(build(d, ModelOptions()), dy), dy, 2)) +
               length(mm.shw.cell)
    reset_model!(mm)
    # period one runs at the benchmark, the weight read from period two
    r = run_dynamics(mm, dy)
    r0 = run_dynamics(ss_build(d), dynoff(n_periods = 2))
    @test isequal(r.sectoral[r.sectoral.period .== 1, :], r0.sectoral[r0.sectoral.period .== 1, :])
    @test !isequal(r.sectoral[r.sectoral.period .== 2, :], r0.sectoral[r0.sectoral.period .== 2, :])
end

@testset "the nest value kept is the benchmark's, untaxed, under any tariff the build sets" begin
    d = SS_DS
    ra = findfirst(==("RegionA"), d.regions)
    fo = [i for i in eachindex(d.sectors) if d.region_of[i] != ra &&
          any(j -> d.region_of[j] == ra && d.Z0[i, j] > 0, eachindex(d.sectors))]
    tar = Dict((d.sectors[i], "RegionA") => 0.05 * (1 + k % 4) for (k, i) in enumerate(fo))
    mt, m0 = ss_build(d; armington = :cell, tariff = tar), ss_build(d; armington = :cell)
    # the build's tariff taxes a netput priced at one: the reference point carries no duty
    taxed = [(d.sectors[i], d.sectors[j]) for i in fo for j in eachindex(d.sectors)
             if d.region_of[j] == ra && d.Z0[i, j] > 0]
    N = [ss_netput(mt, i, b) for (i, b) in taxed]
    @test all(x -> ss_at(MPSGE.reference_price(x)) == 1, N)
    @test all(x -> sum((ss_at(MPSGE.tax(y)) for y in x.taxes); init = 0.0) > 0, N)
    # so the multipliers keep the table's value, the same with the tariff and without
    dy = dynoff(n_periods = 3, share_weight = ss_spread(d))
    @test share_multipliers(mt, dy, 2) == share_multipliers(m0, dy, 2)
    for g in groupby(share_multipliers(mt, dy, 2), [:buyer, :nest])
        @test sum(g.value .* g.multiplier) ≈ sum(g.value) rtol = 1e-14
    end
end
