@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# demand shifters: a taste weight per household good, and LES committed-quantity paths
const DS_D = load_data(datadir("example_small"))
const DS_L = les_data(datadir("example_small"))

"The refusal message of f, or nothing."
ds_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A build of `d` with the demand shifters on and options `kw`."
ds_build(d; kw...) = build(d, ModelOptions(; demand_shifters = true, kw...))

"Expression or parameter `x` at the start values, the parameters' values among them: no solve."
ds_at(x) = x isa Number ? x : x isa MPSGE.ScalarParameter ? value(x) :
           _nl_eval(start_value, x)

"A spread of taste weights in (0.4, 1.6), apart for every good and region, from period 2."
ds_spread(d) = (i, r, t) -> t < 2 ? 1.0 :
    (x = findfirst(==(i), d.sectors) + 5 * findfirst(==(r), d.regions); 1 + 0.6 * sin(1.7 * x))

"Value `w` on good `g` in region `r` from period 2, `o` elsewhere."
ds_w(g, r, w, o = 1.0) = (i, s, t) -> t >= 2 && i == g && s == r ? w : o

"Largest gap, relative past one, over the numeric columns of two runs' frames."
function ds_gap(a, b; frames = (:agg, :regional, :sectoral, :skill), skip = ())
    g = 0.0
    for f in frames, c in names(getfield(a, f))
        c in skip && continue
        x, y = getfield(a, f)[!, c], getfield(b, f)[!, c]
        eltype(x) <: Union{Missing,Number} || continue
        for (u, v) in zip(x, y)
            (ismissing(u) || ismissing(v) || isnan(u) && isnan(v)) && continue
            g = max(g, abs(u - v) / max(abs(v), 1.0))
        end
    end
    return g
end

"Each consumption leg of region r's household at the start values: (good, value), goods in order."
function ds_legs(mm, r)
    d, M = mm.d, mm.m
    a, comp = M[:CA][d.regions[r]], consumption_composites(mm.opts)
    out, seen = Tuple{Int,Float64}[], Set{Int}()
    for i in eachindex(d.sectors)
        d.cons0[i, r] > 0 && !(d.base_of[i] in seen) || continue
        c = _pdv(mm, i, r)
        is = [i]
        if comp
            push!(seen, d.base_of[i])
            id = findfirst(x -> mm.arm_r[x] == r && !isempty(MPSGE.netputs(M[:AC][x], c)),
                           eachindex(mm.arm_r))
            c = M[:PCARM][id]
            is = [l for l in eachindex(d.sectors) if d.cons0[l, r] > 0 &&
                                                     d.base_of[l] == d.base_of[i]]
        end
        ns = [N for N in MPSGE.netputs(a, c) if N isa MPSGE.Input]
        @assert length(ns) == length(is)
        append!(out, zip(is, [ds_at(compensated_demand(N)) for N in ns]))
    end
    return out
end

"The refusal of ev between runs whose taste paths differ, from `what`."
DS_EV(what) = "$what: the runs' household preferences differ in taste, so their ev columns weigh \
    different utilities; give both runs the same paths, or set ev_mismatch = :drop to leave ev out"

"Region column c of run x in region r, by period."
ds_reg(x, c, r) = x.regional[x.regional.region .== r, c]

"Household frame column c of good g in region r, by period."
ds_hh(x, c, g, r) = x.household[(x.household.sector .== g) .& (x.household.region .== r), c]

"A good's share of region r's household purchases at the frame's prices, by period."
function ds_share(x, g, r)
    h = x.household[x.household.region .== r, :]
    v = h.price .* h.consumption
    return [sum(v[(h.period .== t) .& (h.sector .== g)]) / sum(v[h.period .== t])
            for t in unique(h.period)]
end

"Production, income and, under regional agents, spending products agree in every region and period."
function ds_sides(mm, dy)
    d = mm.d
    kw = (sector_accounts = true, report_detail = :extended, gdp_valuation = :factor_cost)
    p = (reset_model!(mm); run_dynamics(mm, _with(dy; kw...)))
    i = (reset_model!(mm); run_dynamics(mm, _with(dy; kw..., gdp_side = :income)))
    @test nrow(p.agg) == dy.n_periods == nrow(i.agg)
    @test all(==("LOCALLY_SOLVED"), p.status.status)
    rel(a, b) = maximum(abs.(a .- b) ./ abs.(b))
    for t in 1:dy.n_periods, r in d.regions
        at(x, c) = x.regional[(x.regional.period .== t) .& (x.regional.region .== r), c][1]
        gn = at(p, :gdp_nominal)
        @test rel(gn, at(i, :gdp) * at(i, :consumer_price)) <= 1e-10
        s = p.sectoral[p.sectoral.period .== t, :]
        J = d.sectors[sectors_in(d, findfirst(==(r), d.regions))]
        @test rel(sum(s.value_added_nominal[in.(s.sector, Ref(J))]), gn) <= 1e-10
        mm.opts.public_agents === :regional &&
            @test rel(at(p, :gdp_nominal_expenditure), gn) <= 1e-10
    end
    return p
end

"Each region's LES ev from the household frame's quantities: committed bundle plus utility's cost."
function ds_ev_les(mm, x, dy)
    d, gu = mm.d, gross_up(mm.d)
    out = Float64[]
    for t in unique(x.household.period), (ri, r) in enumerate(d.regions)
        dm = demand_multipliers(mm, dy, t)
        h = x.household[(x.household.period .== t) .& (x.household.region .== r), :]
        b = dm[dm.region .== r, :]
        @assert b.good == h.sector
        β = b.marginal_share
        on = β .> 0
        u = prod((h.consumption[on] .- h.committed[on]) .^ β[on])
        base = gu[ri] * sum(d.cons0[:, ri])
        push!(out, sum(h.committed) + u / prod(β[on] .^ β[on]) - base)
    end
    return out
end

@testset "off: no parameter, the accessors and moved drivers refused" begin
    m0 = build(DS_D, ModelOptions())
    @test m0.dsh === nothing && !haskey(MPSGE.object_dict(m0.m), :TST)
    fix = "this build carries no demand shifters; build with ModelOptions(demand_shifters = true)"
    @test ds_msg(() -> household_shares(m0)) == fix
    @test ds_msg(() -> demand_multipliers(m0, dynoff(), 2)) == fix
    g, r = DS_D.sectors[2], DS_D.regions[1]
    @test DS_D.cons0[2, 1] > 0
    @test ds_msg(() -> run_dynamics(m0, dynoff(n_periods = 2, taste = ds_w(g, r, 1.2)))) ==
        "period 2: taste on $g in $r shifts the household's demand for the good, which \
         demand_shifters = false does not build; build with ModelOptions(demand_shifters = true)"
    # the committed paths need les, then the switch
    for (f, v) in ((:committed, 1.2), (:committed_shift, 0.1))
        dy = dynoff(; n_periods = 2, f => ds_w(g, r, v, f === :committed ? 1.0 : 0.0))
        @test ds_msg(() -> run_dynamics(ds_build(DS_D), dy)) == "period 2: $f on $g in $r \
            moves the household's committed quantity of the good, which les = false does not \
            build; build with ModelOptions(les = true)"
        @test ds_msg(() -> run_dynamics(build(DS_L, ModelOptions(les = true)), dy)) == "period \
            2: $f on $g in $r moves the household's committed quantity of the good, which \
            demand_shifters = false does not build; build with ModelOptions(demand_shifters = \
            true)"
    end
    fx = dynoff(n_periods = 2, committed_marginal = :fixed)
    @test ds_msg(() -> run_dynamics(ds_build(DS_D), fx)) == "committed_marginal sets the LES \
        marginal quantities under a committed path, which les = false does not build; build \
        with ModelOptions(les = true), or drop it"
    @test ds_msg(() -> run_dynamics(build(DS_L, ModelOptions(les = true)), fx)) ==
        "committed_marginal sets the LES marginal quantities under a committed path, which \
         demand_shifters = false does not build; build with ModelOptions(demand_shifters = \
         true), or drop it"
    @test ds_msg(() -> run_dynamics(ds_build(DS_L; les = true),
                                    dynoff(n_periods = 2, committed_marginal = :held))) ==
          "unknown committed_marginal :held; pick from :rebased, :fixed"
end

@testset "on: one parameter per household cell, in the HT order under les" begin
    n = count(>(0), DS_D.cons0)
    for (d, o) in ((DS_D, (;)), (DS_D, (armington = :region,)), (DS_L, (les = true,)))
        mm = ds_build(d; o...)
        hs = household_shares(mm)
        @test length(mm.m[:TST]) == nrow(hs) == n
        @test all(g -> sum(g.share) ≈ 1, groupby(hs, :region))
        @test hs.value == [d.cons0[findfirst(==(g), d.sectors), findfirst(==(r), d.regions)]
                           for (g, r) in zip(hs.good, hs.region)]
        mm.opts.les || continue
        @test mm.dsh.ix == mm.ht
        @test value.(mm.m[:GMQ]) == [d.gamma0[c...] for c in mm.dsh.cell]
        @test value.(mm.m[:SNQ]) == [d.cons0[c...] - d.gamma0[c...] for c in mm.dsh.cell]
        @test all(g -> sum(g.marginal_share) ≈ 1, groupby(hs, :region))
    end
    # origin nests only where the consumption activity splices one per good
    @test all(isempty(g.origin) for g in ds_build(DS_D; armington = :region).dsh.groups)
    @test all(!isempty(g.origin) for g in ds_build(DS_D; armington = :cell).dsh.groups)
end

@testset "at neutral: the switch-off run to solver tolerance, $name" for (name, d, o) in (
        ("default", DS_D, (;)), ("armington none", DS_D, (armington = :none,)),
        ("armington region", DS_D, (armington = :region,)),
        ("two-level cell", DS_D, (armington = :cell, armington_nesting = :two_level)),
        ("rule", DS_D, (household = :rule,)), ("les", DS_L, (les = true,)),
        ("les region", DS_L, (les = true, armington = :region)),
        ("les rule regional", DS_L, (les = true, household = :rule, public_agents = :regional)),
        ("les supernumerary saving", DS_L, (les = true, les_saving = :supernumerary)))
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> t == 2 ? 0.2 : 0.0,
                phil = (s, t) -> t >= 3 ? 1.02 : 1.0, report_detail = :extended)
    off = run_dynamics(build(d, ModelOptions(; o...)), dy)
    on = run_dynamics(ds_build(d; o...), dy)
    @test ds_gap(on, off) <= 1e-8
    @test metadata(on.agg, "preferences", nothing) === nothing
end

@testset "the consumption activity's cost at reference prices, and the shares taste sets: $name" for
        (name, o) in (("no origin nest", (armington = :none,)), ("cell", (armington = :cell,)),
                      ("cell two-level", (armington = :cell, armington_nesting = :two_level)),
                      ("region composites", (armington = :region,)))
    mm = ds_build(DS_D; o...)
    M, d = mm.m, DS_D
    dy = dynoff(n_periods = 2, taste = ds_spread(d))
    cost() = [ds_at(MPSGE.cost_function(M[:CA][r])) for r in d.regions]
    c0 = cost()
    x = _set_demand!(mm, dy, 2)
    @test any(!=(1), value.(M[:TST]))
    @test maximum(abs.(cost() ./ c0 .- 1)) <= 1e-10
    dm = demand_multipliers(mm, dy, 2)
    for (ri, r) in enumerate(d.regions)
        lg = ds_legs(mm, ri)
        v = last.(lg) ./ sum(last.(lg))
        b = dm[dm.region .== r, :]
        want = Dict(zip(b.good, b.reference_share))
        @test maximum(abs.(v .- [want[d.sectors[i]] for i in first.(lg)])) <= 1e-10
        @test sum(b.reference_share) ≈ 1 atol = 1e-12
    end
    # the weights unnormalised move the composite's cost: the normalisation is what holds it
    foreach(k -> set_value!(M[:TST][k], x.weight[k]), eachindex(x.weight))
    @test maximum(abs.(cost() ./ c0 .- 1)) > 1e-3
end

@testset "LES: final demand at fixed prices follows the marginal shares taste sets" begin
    mm = ds_build(DS_L; les = true)
    M, d = mm.m, DS_L
    dy = dynoff(n_periods = 2, taste = ds_spread(d), committed = (i, r, t) -> 1.3,
                committed_shift = (i, r, t) -> 0.05)
    _set_demand!(mm, dy, 2)
    dm = demand_multipliers(mm, dy, 2)
    for (ri, r) in enumerate(d.regions)
        ks = [k for ((_, rr), k) in _ht_pairs(mm) if rr == ri]
        x = [ds_at(demand(M[:HH][r], M[:PDH][k])) for k in ks]
        b = dm[dm.region .== r, :]
        @test maximum(abs.(x ./ sum(x) .- b.marginal_share)) <= 1e-10
        # the period's marginal quantities are benchmark consumption less its committed path
        g0 = [d.gamma0[d.sectors .== g, ri][1] for g in b.good]
        c0 = [d.cons0[d.sectors .== g, ri][1] for g in b.good]
        @test b.committed ≈ 1.3 .* g0 .+ 0.05 .* c0 rtol = 1e-14
        @test b.supernumerary ≈ c0 .- b.committed rtol = 1e-12
        @test [value(M[:GMQ][k]) for k in ks] == b.committed
    end
    # under :fixed the benchmark marginal quantities stay
    fx = demand_multipliers(mm, _with(dy; committed_marginal = :fixed), 2)
    @test fx.supernumerary == household_shares(mm).value .- household_shares(mm).committed
end

@testset "a taste shift moves the household's purchases; accounts close: $name" for (name, d, o) in
        (("cell", DS_D, (;)), ("region composites", DS_D, (armington = :region,)),
         ("no origin nest", DS_D, (armington = :none,)),
         ("regional agents", DS_D, (public_agents = :regional,)),
         ("les", DS_L, (les = true,)), ("les region", DS_L, (les = true, armington = :region)))
    mm = ds_build(d; o...)
    r = d.regions[1]
    g = d.sectors[argmax(d.cons0[:, 1])]
    dy = dynoff(n_periods = 3, taste = ds_w(g, r, 1.6), epsilon = (r, t) -> t == 3 ? 0.1 : 0.0)
    x = ds_sides(mm, dy)
    x0 = ds_sides(mm, _with(dy; taste = (i, s, t) -> 1.0))
    s, s0 = ds_share(x, g, r), ds_share(x0, g, r)
    @test s[1] == s0[1]
    @test all(s[2:3] .> s0[2:3] .+ 0.01)
    @test x.regional.ev[1:3] == x0.regional.ev[1:3]
end

@testset "a zero weight phases a good out of the household's demand: $name" for (name, d, o) in
        (("cell", DS_D, (;)), ("region composites", DS_D, (armington = :region,)),
         ("les", DS_L, (les = true,)))
    mm = ds_build(d; o...)
    r = d.regions[2]
    ri = findfirst(==(r), d.regions)
    # a good with one origin in the region's purchases, so no origin nest empties
    one = [i for i in eachindex(d.sectors) if d.cons0[i, ri] > 0 &&
           count(l -> d.cons0[l, ri] > 0 && d.base_of[l] == d.base_of[i], eachindex(d.sectors))
           == 1 && (!mm.opts.les || d.gamma0[i, ri] == 0)]
    g = d.sectors[isempty(one) ? findfirst(>(0), d.cons0[:, ri]) : first(one)]
    # a weight in a regional composite moves the composite, so every origin of the good goes
    pool = !mm.opts.les && consumption_composites(mm.opts)
    gs = pool ? d.sectors[d.base_of .== d.base_of[findfirst(==(g), d.sectors)]] : [g]
    x = ds_sides(mm, dynoff(n_periods = 2,
                            taste = (i, s, t) -> t >= 2 && s == r && i in gs ? 0.0 : 1.0))
    # under les the committed quantity stays bought
    for h in gs
        @test ds_hh(x, :consumption, h, r)[2] - ds_hh(x, :committed, h, r)[2] <=
              1e-9 * maximum(x.household.consumption)
        @test ds_hh(x, :consumption, h, r)[1] > 1e-6 * maximum(x.household.consumption)
    end
end

@testset "LES committed paths: :rebased leaves the benchmark, :fixed moves demand" begin
    mm = ds_build(DS_L; les = true)
    d = DS_L
    # a shift on the good with the least committed share
    z = argmin(i -> d.cons0[i, 1] > 0 ? d.gamma0[i, 1] / d.cons0[i, 1] : Inf, eachindex(d.sectors))
    cp = (i, r, t) -> t >= 2 ? 1.3 : 1.0
    sh = (i, r, t) -> t >= 2 && i == d.sectors[z] ? 0.1 : 0.0
    kw = (n_periods = 3, report_detail = :extended)
    base = ds_sides(mm, dynoff(; kw...))
    reb = ds_sides(mm, dynoff(; kw..., committed = cp, committed_shift = sh))
    # the committed and marginal spending columns follow the path; all else is the benchmark's
    cs = ("supernumerary_income", "household_committed_spending")
    @test ds_gap(reb, base; skip = cs) <= 1e-7
    sp(x) = x.sectoral.household_committed_spending[x.sectoral.period .>= 2]
    @test sum(sp(reb)) > 1.25 * sum(sp(base))
    @test sum(reb.regional.supernumerary_income) < sum(base.regional.supernumerary_income)
    # on the benchmark state ev is zero whatever the committed path
    @test maximum(abs, reb.regional.ev) <= 1e-6
    # the committed column carries the period's path
    g = d.sectors[z]
    @test ds_hh(reb, :committed, g, d.regions[1]) ≈
          ([1, 1.3, 1.3] .* d.gamma0[z, 1] .+ [0, 0.1, 0.1] .* d.cons0[z, 1]) .*
          gross_up(d)[1] rtol = 1e-10
    fx = ds_sides(mm, dynoff(; kw..., committed = cp, committed_shift = sh,
                             committed_marginal = :fixed))
    @test ds_gap(fx, base) > 1e-4
    @test ds_hh(fx, :consumption, g, d.regions[1])[2] >
          ds_hh(base, :consumption, g, d.regions[1])[2]
    # ev on the period's own preferences, read again from the frame's quantities
    for (x, dy) in ((reb, dynoff(; kw..., committed = cp, committed_shift = sh)),
                    (fx, dynoff(; kw..., committed = cp, committed_shift = sh,
                                committed_marginal = :fixed)))
        @test maximum(abs.(ds_ev_les(mm, x, dy) .- x.regional.ev)) <=
              1e-7 * maximum(x.regional.consumption)
    end
end

@testset "ev under taste: the composite's money metric, and LES on the period's shares" begin
    # without les the composite's level is utility, its unit cost at reference prices held
    mm = ds_build(DS_D)
    dy = dynoff(n_periods = 3, taste = ds_spread(DS_D), epsilon = (r, t) -> t == 3 ? 0.1 : 0.0)
    x = run_dynamics(mm, dy)
    for (ri, r) in enumerate(DS_D.regions)
        u = (value(mm.m[:CA][r]) - 1) * DS_D.c0_r[ri]
        @test abs(equivalent_variation(mm, r) - u) <= 1e-7 * DS_D.c0_r[ri]
        @test equivalent_variation(mm, r) ≈ x.regional.ev[x.regional.region .== r][end]
    end
    ml = ds_build(DS_L; les = true)
    dl = dynoff(n_periods = 3, taste = ds_spread(DS_L), committed = (i, r, t) -> 1.2,
                epsilon = (r, t) -> t == 3 ? 0.1 : 0.0, report_detail = :extended)
    xl = run_dynamics(ml, dl)
    @test maximum(abs.(ds_ev_les(ml, xl, dl) .- xl.regional.ev)) <=
          1e-7 * maximum(xl.regional.consumption)
end

@testset "ev on saving under les: the period's committed and shares, saving at its weight" begin
    ml = ds_build(DS_L; les = true, les_saving = :supernumerary, welfare = :saving)
    dl = dynoff(n_periods = 3, taste = ds_spread(DS_L), committed = (i, r, t) -> 1.2,
                committed_shift = (i, r, t) -> t == 3 ? 0.05 : 0.0,
                epsilon = (r, t) -> t == 3 ? 0.1 : 0.0, report_detail = :extended)
    xl = run_dynamics(ml, dl)
    gu, dm = gross_up(DS_L), demand_multipliers(ml, dl, 3)
    for (ri, r) in enumerate(DS_L.regions)
        h = xl.household[(xl.household.period .== 3) .& (xl.household.region .== r), :]
        β = dm[dm.region .== r, :].marginal_share
        on = β .> 0
        G = prod((h.consumption[on] .- h.committed[on]) .^ β[on]) / prod(β[on] .^ β[on])
        q0 = gu[ri] .* (DS_L.cons0[:, ri] .- DS_L.gamma0[:, ri])
        g0, s0, x = gu[ri] * sum(DS_L.gamma0[:, ri]), sum(q0[q0 .> 0]), ml.hh.x[ri]
        m = s0 + x
        row = xl.regional[(xl.regional.period .== 3) .& (xl.regional.region .== r), :][1, :]
        hm = ml.hh
        f = _solved_value(hm.dep[ri]) + _solved_value(hm.ret[ri]) + _solved_value(hm.zf[ri])
        S = (row.savings * row.consumer_price - f) / value(ml.m[:PINV])
        ev = sum(h.committed) - g0 + m * ((G / s0)^(s0 / m) * (S / x)^(x / m) - 1)
        @test abs(row.ev - ev) <= 1e-7 * DS_L.c0_r[ri]
    end
end

@testset "ev between runs: equal paths compare, differing paths refuse or drop" begin
    mm = ds_build(DS_L; les = true)
    kw = (n_periods = 3, report_detail = :extended, agg_units = :level)
    pref = (taste = ds_spread(DS_L), committed = (i, r, t) -> t >= 2 ? 1.2 : 1.0)
    b = dynoff(; kw..., pref...)
    p = _with(b; phil = (s, t) -> t >= 2 && startswith(s, "RegionA") ? 1.03 : 1.0)
    rb = (reset_model!(mm); run_dynamics(mm, b))
    rp = (reset_model!(mm); run_dynamics(mm, p))
    @test metadata(rb.agg, "preferences", nothing) !== nothing
    e = compare_to_baseline(rp, rb; frame = :regional)
    key(x) = zip(x.regional.period, x.regional.region)
    hp, hb = (Dict(zip(key(x), ds_ev_les(mm, x, y))) for (x, y) in ((rp, p), (rb, b)))
    hand = [hp[k] - hb[k] for k in zip(e.period, e.region)]
    @test maximum(abs.(e.ev_abs .- hand)) <= 1e-7 * maximum(rb.regional.consumption)
    @test maximum(abs, e.ev_abs) > 1.0
    # another taste path: ev weighs another utility
    o = _with(p; taste = (i, r, t) -> 1.0)
    ro = (reset_model!(mm); run_dynamics(mm, o))
    @test ds_msg(() -> compare_to_baseline(ro, rb; frame = :regional)) ==
          DS_EV("compare_to_baseline")
    dr = compare_to_baseline(ro, rb; frame = :agg, ev_mismatch = :drop)
    @test !("ev_abs" in names(dr)) && "gdp" in names(dr)
    # the committed path and its marginal rule are named apart
    c = _with(p; committed = (i, r, t) -> 1.0, committed_marginal = :fixed)
    rc = (reset_model!(mm); run_dynamics(mm, c))
    @test occursin("differ in committed, committed_marginal, so",
                   ds_msg(() -> compare_to_baseline(rc, rb)))
    # a uniform taste weight is the benchmark's preferences, and compares with them
    u = (reset_model!(mm); run_dynamics(mm, dynoff(; kw..., taste = (i, r, t) -> 2.0)))
    @test metadata(u.agg, "preferences", nothing) === nothing
    @test compare_to_baseline(u, (reset_model!(mm); run_dynamics(mm, dynoff(; kw...)))) isa
          DataFrame
    @test ds_msg(() -> compare_to_baseline(rp, rb; ev_mismatch = :keep)) ==
          "ev_mismatch = :keep; give :refuse or :drop"
end

@testset "run_group and Monte Carlo effects refuse ev across preference paths" begin
    kw = (n_periods = 2, agg_units = :level)
    pa = (i, r, t) -> t >= 2 && i == DS_D.sectors[2] ? 1.5 : 1.0
    sc = [("base", dynoff(; kw..., taste = pa)),
          ("pol", dynoff(; kw..., taste = pa, phil = (s, t) -> t >= 2 ? 1.02 : 1.0)),
          ("other", dynoff(; kw...))]
    o = ModelOptions(demand_shifters = true)
    dir = mktempdir()
    @test ds_msg(() -> run_group(DS_D, o, sc; resultsdir = dir, reference = "base")) ==
          DS_EV("compare_to_baseline")
    run_group(DS_D, o, sc; resultsdir = dir, reference = "base", ev_mismatch = :drop)
    @test isfile(joinpath(dir, "pol_effect_agg.arrow"))
    spec = MCSpec()
    mc = run_scenarios(DS_D, [MCScenario(name = n, opts = o, dyn = y, spec = spec, ndraws = 2)
                              for (n, y) in sc])
    @test mc["base"].preferences !== nothing && mc["other"].preferences === nothing
    @test "ev_abs_mean" in names(mc_effect(mc["pol"], mc["base"]))
    @test ds_msg(() -> mc_effect(mc["other"], mc["base"])) == DS_EV("mc_effect")
    @test !("ev_abs_mean" in names(mc_effect(mc["other"], mc["base"]; ev_mismatch = :drop)))
    det = run_dynamics(ds_build(DS_D), sc[3][2])
    @test occursin("mc_bands against a run: the runs' household preferences differ in taste",
                   ds_msg(() -> mc_bands(mc["base"]; against = det.agg)))
    @test !("ev_abs_mean" in names(mc_bands(mc["base"]; against = det.agg, ev_mismatch = :drop)))
end

@testset "refusals" begin
    mm = ds_build(DS_D; armington = :cell)
    d = DS_D
    r = d.regions[1]
    go(dy) = ds_msg(() -> (reset_model!(mm); run_dynamics(mm, _with(dy; n_periods = 2))))
    g = d.sectors[2]
    for v in (-1.0, NaN, Inf)
        @test go(dynoff(taste = ds_w(g, r, v))) == "period 2: the taste weight of $g in $r is \
            $v; give a finite, non-negative weight"
    end
    @test go(dynoff(taste = (i, s, t) -> t >= 2 && s == r ? 0.0 : 1.0)) == "period 2: the \
        household of $r has no good with both a positive taste weight and a positive benchmark \
        quantity, which leaves its demand nothing to buy; give one such good a positive weight"
    # zero on every origin of a good leaves its origin nest empty
    gr = mm.dsh.groups[1]
    o = first(o for o in gr.origin if length(o) > 1)
    zs = Set(d.sectors[first(mm.dsh.cell[k])] for k in o)
    @test go(dynoff(taste = (i, s, t) -> t >= 2 && s == r && i in zs ? 0.0 : 1.0)) ==
        "period 2: every taste weight on the origins of \
         $(join(d.sectors[first.(mm.dsh.cell[o])], ", ")) in the household of $r is zero, which \
         leaves their origin nest nothing to buy, and its CES no share to divide by; give one of \
         them a positive weight"
    ml = ds_build(DS_L; les = true)
    gl = findfirst(i -> DS_L.gamma0[i, 1] > 0, eachindex(DS_L.sectors))
    sg = DS_L.sectors[gl]
    gol(dy) = ds_msg(() -> (reset_model!(ml); run_dynamics(ml, _with(dy; n_periods = 2))))
    @test gol(dynoff(committed = ds_w(sg, r, NaN))) == "period 2: the committed factor and shift \
        of $sg in $r are NaN and 0.0; give finite numbers"
    gneg = -DS_L.gamma0[gl, 1] / DS_L.cons0[gl, 1] - 0.1
    @test startswith(gol(dynoff(committed = ds_w(sg, r, 0.0), committed_shift = ds_w(sg, r, gneg))),
                     "period 2: the committed quantity of $sg in $r is -")
    big = DS_L.cons0[gl, 1] / DS_L.gamma0[gl, 1] + 0.5
    @test gol(dynoff(committed = ds_w(sg, r, big))) == "period 2: the committed quantity of $sg \
        in $r is $(DS_L.gamma0[gl, 1] * big), above its benchmark consumption \
        $(DS_L.cons0[gl, 1]), a negative marginal quantity under committed_marginal = :rebased; \
        set :fixed, or lower the path"
    # the same path runs under :fixed
    x = (reset_model!(ml); run_dynamics(ml, dynoff(n_periods = 2, committed = ds_w(sg, r, big),
                                                   committed_marginal = :fixed)))
    @test all(==("LOCALLY_SOLVED"), x.status.status)
    @test ds_msg(() -> demand_multipliers(ml, dynoff(), 0)) ==
          "demand_multipliers reads period 0; give a period from 1"
    # the build stays usable after a refusal
    reset_model!(mm)
    @test nrow(run_dynamics(mm, dynoff(n_periods = 2)).agg) == 2
end

@testset "reset_model! restores the parameters; a run after it is a fresh build's" begin
    ml = ds_build(DS_L; les = true)
    dy = dynoff(n_periods = 3, taste = ds_spread(DS_L), committed = (i, r, t) -> 1.1)
    r1 = run_dynamics(ml, dy)
    @test any(!=(1), value.(ml.m[:TST]))
    reset_model!(ml)
    @test all(==(1), value.(ml.m[:TST]))
    @test value.(ml.m[:GMQ]) == [DS_L.gamma0[c...] for c in ml.dsh.cell]
    r2 = run_dynamics(ml, dy)
    @test all(f -> isequal(getfield(r1, f), getfield(r2, f)), (:agg, :regional, :sectoral))
    @test ds_gap(run_dynamics(ds_build(DS_L; les = true), dy), r1) == 0
end

@testset "the drivers' plumbing: marks, measurements, period one" begin
    mm = ds_build(DS_L; les = true)
    tw = ds_spread(DS_L)
    dy = dynoff(n_periods = 2, taste = tw)
    @test all(f -> f in DRIVER_FIELDS && f ∉ PERIOD_ONE_DRIVERS,
              (:taste, :committed, :committed_shift))
    @test _unshocked(dy)[:taste] === DynOptions().taste
    @test _unshocked(as_baseline(dy))[:taste] === tw
    dc = _start_run(mm, dy)
    n = length(_driver_values(dc, dy, 2))
    @test n == length(_driver_values(_start_run(build(DS_L, ModelOptions(les = true)), dy), dy,
                                     2)) + 3 * length(mm.dsh.cell) +
          sum(u -> length(getfield(mm.dsh.final, u).cell), (:investment, :government))
    reset_model!(mm)
    r = run_dynamics(mm, dynoff(n_periods = 2, taste = (i, s, t) -> tw(i, s, 2)))
    r0 = run_dynamics(ds_build(DS_L; les = true), dynoff(n_periods = 2))
    @test isequal(r.sectoral[r.sectoral.period .== 1, :], r0.sectoral[r0.sectoral.period .== 1, :])
    @test !isequal(r.sectoral[r.sectoral.period .== 2, :], r0.sectoral[r0.sectoral.period .== 2, :])
end

@testset "check_growth: constant and moving taste and committed paths keep the path balanced" begin
    for (d, o, dk) in ((DS_D, (;), (taste = ds_spread(DS_D),)),
                       (DS_D, (;), (taste = (i, r, t) -> i == DS_D.sectors[3] ? 1 + 0.1t : 1.0,)),
                       (DS_L, (les = true,), (taste = ds_spread(DS_L),
                                              committed = (i, r, t) -> t >= 2 ? 1.2 : 1.0,
                                              committed_index = :scale)))
        mm = ds_build(d; baseline_scale = true, o...)
        c = check_growth(mm, dynoff(; n_periods = 4, dk...); ratios = false)
        @test c.ok === true && c.balanced
    end
    # a committed path on the population index under productivity growth: the law checked
    ml = ds_build(DS_L; les = true, baseline_scale = true)
    c = check_growth(ml, dynoff(n_periods = 4, committed = (i, r, t) -> t >= 2 ? 1.2 : 1.0,
                                taste = ds_spread(DS_L)); n = 1.0, a = 1.02, ratios = false)
    @test c.ok === true && !c.balanced && c.laws_verified === true
end

@testset "extreme and zero taste reach no floor the bounds frame misses" begin
    for (d, o, c) in ((DS_D, (household = :rule,), (constrained_share = 0.5,)),
                      (DS_L, (les = true,), (;)))
        mm = ds_build(d; o...)
        r = d.regions[1]
        big = d.sectors[argmax(d.cons0[:, 1])]
        run(dk) = run_dynamics(deepcopy(mm), dynoff(; n_periods = 3, c..., dk...); bounds = true)
        plain = run((;))
        for w in (1e-6, 0.0)
            x = run((taste = ds_w(big, r, w),))
            @test nrow(x.agg) == 3 && isequal(x.bounds, plain.bounds)
        end
        mm.opts.les || continue
        for dk in ((committed = (i, s, t) -> t >= 2 ? 1.45 : 1.0,),
                   (committed_shift = (i, s, t) -> t >= 2 ? 0.3 : 0.0, committed_marginal = :fixed))
            x = run(dk)
            @test nrow(x.agg) == 3 && isequal(x.bounds, plain.bounds)
        end
    end
end

# the final users' composition: investment and government weights, per block as built
const DS_FV = [("regional", (public_agents = :regional,)),
               ("regional none", (public_agents = :regional, armington = :none)),
               ("regional region", (public_agents = :regional, armington = :region)),
               ("national value", (national_allocation = :value,)),
               ("national quantity", (national_allocation = :quantity,)),
               ("national quantity none", (national_allocation = :quantity, armington = :none)),
               ("national region", (national_allocation = :quantity, armington = :region,
                                    armington_scope = [:intermediate, :consumption, :government,
                                                       :investment]))]

"Weights 0.4, 1 and 1.6 across the goods from period 2."
ds_fw(i, r, t) = t >= 2 ? 0.4 + 0.6 * (sum(codeunits(i)) % 3) : 1.0

@testset "final users: cells by block, the nation where it buys as one: $name" for
        (name, o) in DS_FV
    mm = ds_build(DS_D; o...)
    reg = mm.opts.public_agents === :regional
    for (u, P, v) in ((:investment, :IWT, DS_D.inv_r), (:government, :GWT, DS_D.gov_r))
        g = getfield(mm.dsh.final, u)
        @test g.nation == (!reg && mm.opts.national_allocation === :quantity &&
                           mm.opts.armington === :none)
        @test length(mm.m[P]) == length(g.cell) ==
              (g.nation ? count(>(0), vec(sum(v, dims = 2))) :
               reg ? count(>(0), v) : count(>(0), national_cells(v)))
    end
    fs = final_shares(mm)
    @test all(x -> sum(x.share) ≈ 1, groupby(fs, [:user, :region]))
    # unit cost at reference prices holds; the legs' shares move by the multipliers
    M = mm.m
    acts = reg ? [(u, M[A][r]) for (u, A) in ((:investment, :IA), (:government, :GA))
                  for r in DS_D.regions] : [(:investment, M[:IA]), (:government, M[:GA])]
    cost() = [ds_at(MPSGE.cost_function(a)) for (_, a) in acts]
    c0 = cost()
    dy = dynoff(n_periods = 2, investment_weight = ds_fw, government_weight = ds_fw)
    _set_demand!(mm, dy, 2)
    @test any(!=(1), value.(M[:IWT])) && maximum(abs.(cost() ./ c0 .- 1)) <= 1e-10
    fm = final_shares(mm, dy, 2)
    @test all(x -> sum(x.reference_share) ≈ 1, groupby(fm, [:user, :region]))
    mm.opts.armington === :none || continue
    for (u, a) in acts
        rb = reg ? only(r for r in DS_D.regions if M[u === :investment ? :IA : :GA][r] === a) : ""
        b = fm[(fm.user .== u) .& (fm.region .== rb), :]
        lg = [(s, ds_at(compensated_demand(only(N for N in MPSGE.netputs(a, M[:PD][s])
                                                    if N isa MPSGE.Input)))) for s in b.good]
        @test maximum(abs.(last.(lg) ./ sum(last.(lg)) .- b.reference_share)) <= 1e-10
    end
end

@testset "final users: shifted mixes close the accounts and move the final frame: $name" for
        (name, o) in DS_FV[[1, 4, 6, 7]]
    mm = ds_build(DS_D; o...)
    dy = dynoff(n_periods = 3, investment_weight = ds_fw, government_weight = ds_fw,
                report_detail = :extended)
    x = ds_sides(mm, dy)
    x0 = ds_sides(mm, _with(dy; investment_weight = (i, r, t) -> 1.0,
                            government_weight = (i, r, t) -> 1.0))
    rb = mm.opts.public_agents === :regional ? DS_D.regions[1] : ""
    g = DS_D.sectors[argmax(DS_D.inv_r[:, 1])]
    s(y) = readout_values(readout_final_share(:investment, rb, g), y, mm, dy)
    @test s(x)[1] == s(x0)[1] && abs(s(x)[3] - s(x0)[3]) > 1e-3
    # not preferences: no record, so ev compares
    @test metadata(x.agg, "preferences", nothing) === nothing
end

@testset "final users: refusals" begin
    g, r = DS_D.sectors[2], DS_D.regions[1]
    @test ds_msg(() -> run_dynamics(build(DS_D, ModelOptions(public_agents = :regional)),
                                    dynoff(n_periods = 2, investment_weight = ds_w(g, r, 1.2)))) ==
          "period 2: investment_weight on $g in $r shifts the investment purchase of the good, \
           which demand_shifters = false does not build; build with ModelOptions(demand_shifters \
           = true)"
    mm = ds_build(DS_D; public_agents = :regional, armington = :none)
    go(dy) = ds_msg(() -> (reset_model!(mm); run_dynamics(mm, _with(dy; n_periods = 2))))
    @test go(dynoff(government_weight = ds_w(g, r, -1.0))) == "period 2: the government_weight \
        of $g in $r is -1.0; give a finite, non-negative weight"
    @test go(dynoff(investment_weight = (i, s, t) -> t >= 2 && s == r ? 0.0 : 1.0)) == "period 2: \
        every investment_weight of the investment of $r is zero, which leaves it nothing to \
        buy; give one of its goods a positive weight"
    mn = ds_build(DS_D; national_allocation = :quantity, armington = :none)
    @test ds_msg(() -> run_dynamics(mn, dynoff(n_periods = 2,
                                               investment_weight = (i, s, t) -> t >= 2 ? 0.0 :
                                                   1.0))) == "period 2: every \
        investment_weight of the national investment is zero, which leaves it nothing to buy; \
        give one of its goods a positive weight"
    @test ds_msg(() -> final_shares(build(DS_D, ModelOptions()))) == "this build carries no \
        demand shifters; build with ModelOptions(demand_shifters = true)"
end

# regional composites: each user of one buys its origins in the composite's own proportions
const DS_SC = [:intermediate, :consumption, :government, :investment]
const DS_TF = Dict(("RegionA:g1", "RegionB") => 0.0, ("RoW:g2", "RegionA") => 0.0)

"A productivity path that moves the origins' prices apart from period 2."
ds_ph(s, t) = t >= 2 ? 1 + 0.05 * (sum(codeunits(s)) % 5) * (t - 1) : 1.0

"A duty of 0.1 from period 2 on the cells of DS_TF."
ds_tf(s, r, t) = t >= 2 ? 0.1 : 0.0

const DS_CV = [("every user", (armington_scope = DS_SC,), (;)),
               ("every user, weights", (armington_scope = DS_SC,),
                (investment_weight = ds_fw, government_weight = ds_fw, taste = ds_fw)),
               ("public users, mrio", (armington_scope = [:government, :investment],
                                       trade = :mrio), (government_weight = ds_fw,)),
               ("every user, cet", (armington_scope = DS_SC, trade = :mrio,
                                    export_transform = :cet), (investment_weight = ds_fw,)),
               ("every user, duty", (armington_scope = DS_SC, tariff = DS_TF),
                (tariff = ds_tf, government_weight = ds_fw))]

@testset "composites: each user's origins at the composite's split, its spending closed: $name" for
        (name, o, dk) in DS_CV
    mm = ds_build(DS_D; public_agents = :regional, armington = :region, o...)
    d, M = DS_D, mm.m
    x = run_dynamics(mm, dynoff(; n_periods = 3, report_detail = :extended,
                                sector_accounts = true, phil = ds_ph, dk...))
    @test all(==("LOCALLY_SOLVED"), x.status.status)
    hh = consumption_composites(mm.opts)
    # the frames hold purchases at the variety's price; the duty is the user's on top
    tau(s, r, t) = haskey(mm.opts.tariff, (s, r)) ? (t == 1 ? 0.0 : ds_tf(s, r, t)) : 0.0
    paid(f, q, r, t) = sum(f[!, q] .* f.price .* (1 .+ tau.(f.sector, r, t)))
    for t in 1:3, (ri, r) in enumerate(d.regions)
        at(c) = x.regional[(x.regional.period .== t) .& (x.regional.region .== r), c][1]
        for (u, c) in ((:government, :government_nominal), (:investment, :investment_nominal))
            f = x.final[(x.final.period .== t) .& (x.final.user .== u) .& (x.final.region .== r), :]
            @test nrow(f) == length(d.sectors)
            @test abs(paid(f, :purchase, r, t) / at(c) - 1) <= 1e-10
        end
        h = x.household[(x.household.period .== t) .& (x.household.region .== r), :]
        # the consumption activity's cost is its spending net of the consumption tax
        @test abs(paid(h, :consumption, r, t) / ((1 - d.tc0[ri]) * at(:consumption_nominal)) -
                  1) <= 1e-10
    end
    # at the solution in hand, each user over the composite's own input: one ratio per composite
    for id in eachindex(mm.arm_r)
        rb, a = mm.arm_r[id], M[:AC][id]
        r = d.regions[rb]
        is = [i for i in eachindex(d.sectors) if !isempty(MPSGE.netputs(a, _pdv(mm, i, rb)))]
        ac = [cd_in(a, _pdv(mm, i, rb)) * value(a) for i in is]
        fr = [x.final[(x.final.period .== 3) .& (x.final.region .== r) .& (x.final.user .== u), :]
              for u in (:government, :investment)]
        hr = x.household[(x.household.period .== 3) .& (x.household.region .== r), :]
        users = ((fr[1], :purchase), (fr[2], :purchase), (hh ? ((hr, :consumption),) : ())...)
        for (f, q) in users
            v = [f[findfirst(==(d.sectors[i]), f.sector), q] for i in is]
            k = v ./ ac
            @test maximum(abs.(k ./ k[1] .- 1)) <= 1e-12
        end
    end
end

@testset "composites: the final share readout reads the origins, weights move it" begin
    mm = ds_build(DS_D; public_agents = :regional, armington = :region, armington_scope = DS_SC)
    d, r = DS_D, DS_D.regions[1]
    gs = d.sectors[d.base_of .== d.base_of[argmax(d.gov_r[:, 1])]]
    dy = dynoff(n_periods = 3, report_detail = :extended, government_weight = ds_fw)
    x = (reset_model!(mm); run_dynamics(mm, dy))
    x0 = (reset_model!(mm); run_dynamics(mm, _with(dy; government_weight = (i, s, t) -> 1.0)))
    s(y, p) = readout_values(readout_final_share(:government, r, gs; prices = p), y, mm, dy)
    for p in (:base, :current)
        f = x.final[(x.final.user .== :government) .& (x.final.region .== r), :]
        v = p === :base ? f.purchase : f.purchase .* f.price
        @test s(x, p) ≈ [sum(v[(f.period .== t) .& in(gs).(f.sector)]) / sum(v[f.period .== t])
                         for t in 1:3] rtol = 1e-14
        @test s(x, p)[1] == s(x0, p)[1] && abs(s(x, p)[3] - s(x0, p)[3]) > 1e-3
    end
    lab = "share of RegionA:g9 in $r's government, at base prices"
    @test ds_msg(() -> readout_values(readout_final_share(:government, r, "RegionA:g9"), x, mm,
                                      dy)) == "readout \"$lab\": the run records no purchase \
        of RegionA:g9 by this user, which buys none of it, on its own or through a composite; \
        name goods it buys"
end

@testset "les_basket: the benchmark basket, or the period's reference bundle" begin
    @test ds_msg(() -> run_dynamics(ds_build(DS_D), dynoff(n_periods = 2,
                                                           les_basket = :period))) ==
          "les_basket = :period weights the LES consumer price by the period's reference bundle, " *
          "which les = false, where the consumption composite's price already weights the \
           period's preferences, does not build; build with ModelOptions(les = true), or drop \
           les_basket"
    @test ds_msg(() -> run_dynamics(build(DS_L, ModelOptions(les = true)),
                                    dynoff(n_periods = 2, les_basket = :period))) ==
          "les_basket = :period weights the LES consumer price by the period's reference bundle, \
           which demand_shifters = false does not build; build with \
           ModelOptions(demand_shifters = true), or drop les_basket"
    ml = ds_build(DS_L; les = true)
    kw = (n_periods = 3, report_detail = :extended, epsilon = (r, t) -> t == 3 ? 0.1 : 0.0)
    run(dk) = (reset_model!(ml); run_dynamics(ml, dynoff(; kw..., dk...)))
    # :rebased with taste at one keeps the benchmark bundle, so the two are one run
    cp = (committed = (i, r, t) -> t >= 2 ? 1.3 : 1.0,)
    @test all(f -> isequal(getfield(run((cp..., les_basket = :period)), f),
                           getfield(run(cp), f)), (:agg, :regional, :sectoral))
    # under moved taste the index weighs the period's bundle at the period's prices
    tk = (taste = ds_spread(DS_L), committed = (i, r, t) -> 1.1)
    y, y0 = run((tk..., les_basket = :period)), run(tk)
    @test maximum(abs.(y.regional.consumer_price .- y0.regional.consumer_price)) > 1e-6
    dy = dynoff(; kw..., tk..., les_basket = :period)
    for t in 2:3, (ri, r) in enumerate(DS_L.regions)
        b = demand_multipliers(ml, dy, t)
        b = b[b.region .== r, :]
        c0 = [DS_L.cons0[findfirst(==(g), DS_L.sectors), ri] for g in b.good]
        th = [DS_L.theta_r[findfirst(==(g), DS_L.sectors), ri] for g in b.good]
        q = b.committed .+ b.marginal_share .* (sum(c0) - sum(b.committed))
        w = th .* q ./ c0
        w .*= sum(th) / sum(w)
        h = y.household[(y.household.period .== t) .& (y.household.region .== r), :]
        at(c) = y.regional[(y.regional.period .== t) .& (y.regional.region .== r), c][1]
        @test at(:consumer_price) ≈ sum(w .* h.price) rtol = 1e-12
    end
end

@testset "extreme and zero final weights reach no floor the bounds frame misses" begin
    for o in ((public_agents = :regional,), (national_allocation = :value,))
        mm = ds_build(DS_D; o...)
        g = DS_D.sectors[argmax(DS_D.inv_r[:, 1])]
        rb = DS_D.regions[1]
        run(dk) = run_dynamics(deepcopy(mm), dynoff(; n_periods = 3, dk...); bounds = true)
        plain = run((;))
        for w in (1e-6, 0.0), f in (:investment_weight, :government_weight)
            x = run(NamedTuple{(f,)}((ds_w(g, rb, w),)))
            @test nrow(x.agg) == 3 && isequal(x.bounds, plain.bounds)
        end
    end
end

# purchasers' prices: duty, levies and the taxes on final use in each frame's own column
const DS_O = load_data(datadir("small_open"))
const DS_OT = Dict((DS_O.sectors[1], DS_O.regions[end]) => 0.0,
                   (DS_O.sectors[end], DS_O.regions[1]) => 0.0)
const DS_OD = (esub_imp = 1.0, tariff = DS_OT,
               import_duty = Dict(s => 0.0 for (j, s) in enumerate(DS_O.sectors)
                                  if DS_O.imp0[j] > 0))
const DS_ODY = (tariff = ds_tf, import_duty = (s, t) -> t >= 2 ? 0.2 : 0.0)
const DS_CP = 0.1 / maximum(DS_D.co2 ./ DS_D.x0)
const DS_PV = [
    ("composites, duties, open table", DS_O,
     (public_agents = :regional, armington = :region,
      armington_scope = [:consumption, :government, :investment], DS_OD...),
     (DS_ODY..., government_weight = ds_fw, taste = ds_fw)),
    ("cells, duties, open table", DS_O,
     (public_agents = :regional, armington = :cell, armington_scope = DS_SC, DS_OD...),
     (DS_ODY..., investment_weight = ds_fw)),
    ("national blocks, tariff", DS_D,
     (national_allocation = :value, armington = :cell, tariff = DS_TF), (tariff = ds_tf,)),
    ("national composites, tariff", DS_D,
     (national_allocation = :quantity, armington = :region, armington_scope = DS_SC,
      tariff = DS_TF), (tariff = ds_tf, government_weight = ds_fw)),
    ("national composite blocks, tariff", DS_D,
     (national_allocation = :value, armington = :region, armington_scope = DS_SC,
      tariff = DS_TF), (tariff = ds_tf, investment_weight = ds_fw)),
    ("household carbon, tariff", DS_D,
     (public_agents = :regional, carbon = :tax, carbon_hh = true, tariff = DS_TF),
     (tariff = ds_tf, carbon_price = (s, t) -> t >= 2 ? DS_CP : 0.0,
      carbon_price_hh = (r, t) -> t >= 2 ? DS_CP : 0.0))]

@testset "purchasers' prices: each frame's purchases sum to the user's spending: $name" for
        (name, d, o, dk) in DS_PV
    mm = ds_build(d; o...)
    x = run_dynamics(mm, dynoff(; n_periods = 3, report_detail = :extended,
                                sector_accounts = true, phil = ds_ph, dk...))
    @test all(==("LOCALLY_SOLVED"), x.status.status)
    reg = mm.opts.public_agents === :regional
    tf = mm.opts.tariff
    for t in 1:3
        for r in (reg ? d.regions : [""]), (u, c) in ((:government, :government_nominal),
                                                       (:investment, :investment_nominal))
            f = x.final[(x.final.period .== t) .& (x.final.user .== u) .& (x.final.region .== r),
                        :]
            g = reg ? x.regional[(x.regional.period .== t) .& (x.regional.region .== r), c][1] :
                x.agg[t, c]
            @test abs(sum(f.purchase .* f.purchaser_price) / g - 1) <= 1e-10
            # a duty's leg over an untaxed one: the duty alone
            reg && t >= 2 || continue
            on = [(s, r) in keys(tf) for s in f.sector]
            free = .!on .& (f.sector .!= OUTSIDE_GOOD)
            k = f.purchaser_price ./ f.price
            any(on) && @test maximum(abs.(k[on] ./ (1.1 * k[free][1]) .- 1)) <= 1e-12
            @test maximum(abs.(k[free] ./ k[free][1] .- 1)) <= 1e-12
        end
        for (ri, r) in enumerate(d.regions)
            h = x.household[(x.household.period .== t) .& (x.household.region .== r), :]
            g = x.regional[(x.regional.period .== t) .& (x.regional.region .== r),
                           :consumption_nominal][1]
            @test abs(sum(h.consumption .* h.purchaser_price) / g - 1) <= 1e-10
            @test abs(sum(h.content .* h.content_purchaser_price) / g - 1) <= 1e-10
            mm.opts.carbon_hh && continue
            # an untaxed good: its price grossed up by the consumption tax, as the table states it
            free = [!((s, r) in keys(tf)) && s != OUTSIDE_GOOD for s in h.sector]
            @test maximum(abs.(h.purchaser_price[free] ./ h.price[free] .* (1 - d.tc0[ri]) .-
                               1)) <= 1e-12
        end
    end
    # the purchase from outside the system is a row where the table has one, out of the shares
    @test any(==(OUTSIDE_GOOD), x.final.sector) == (d === DS_O)
    if reg
        r = d.regions[1]
        sys = unique(x.final.sector[x.final.sector .!= OUTSIDE_GOOD])
        all1(ro) = all(isapprox.(readout_values(ro, x, mm, dynoff(; n_periods = 3)), 1;
                                 rtol = 1e-14))
        @test all1(readout_final_share(:government, r, sys; prices = :current,
                                       valuation = :purchasers))
        @test all1(readout_household_share(r, sys; prices = :current, valuation = :purchasers))
    end
end

@testset "share readouts: basic or purchasers' prices, the default the frame's price" begin
    name, d, o, dk = DS_PV[1]
    mm = ds_build(d; o...)
    dy = dynoff(; n_periods = 3, report_detail = :extended, phil = ds_ph, dk...)
    x = run_dynamics(mm, dy)
    r = d.regions[1]
    # the good the first region pays a duty on
    gs = [d.sectors[end]]
    rv(ro) = readout_values(ro, x, mm, dy)
    sh(f, q, p) = (v = f[!, q] .* f[!, p]; on = in(gs).(f.sector);
                   [sum(v[on .& (f.period .== t)]) / sum(v[f.period .== t]) for t in 1:3])
    f = x.final[(x.final.user .== :government) .& (x.final.region .== r) .&
                (x.final.sector .!= OUTSIDE_GOOD), :]
    h = x.household[(x.household.region .== r) .& (x.household.sector .!= OUTSIDE_GOOD), :]
    @test f.purchase[(f.sector .== gs[1]) .& (f.period .== 3)][1] > 0
    fp = readout_final_share(:government, r, gs; prices = :current, valuation = :purchasers)
    @test fp.label == "share of $(join(gs, ", ")) in $r's government, at current purchasers' \
        prices"
    @test rv(fp) == sh(f, :purchase, :purchaser_price)
    fd = readout_final_share(:government, r, gs; prices = :current)
    @test rv(fd) == rv(readout_final_share(:government, r, gs; prices = :current,
                                           valuation = :basic)) == sh(f, :purchase, :price)
    # the duty and the levies differ by origin, so the two valuations part
    @test all(rv(fp)[2:3] ./ rv(fd)[2:3] .> 1.05)
    @test rv(fp)[1] ≈ rv(fd)[1] rtol = 1e-12
    @test rv(readout_household_share(r, gs; prices = :current, valuation = :purchasers)) ==
          sh(h, :content, :content_purchaser_price)
    @test rv(readout_household_share(r, gs; prices = :current)) ==
          sh(h, :consumption, :price)
    @test readout_note(fp, mm, dy) == "$(fp.label): what the government buys from each origin, \
        through composites by their split, at current purchasers' prices, duty and the taxes on \
        final use included"
    @test readout_note(fd, mm, dy) == "$(fd.label): what the government buys from each origin, \
        through composites by their split, at current basic prices, before duty and the taxes \
        on final use"
    for (fn, pre) in ((() -> readout_final_share(:government, r, gs; prices = :current,
                                                 valuation = :market), "readout_final_share: "),
                      (() -> readout_household_share(r, gs; prices = :current,
                                                     valuation = :market),
                       "readout_household_share: "))
        @test ds_msg(fn) == pre * "valuation = :market; give :basic or :purchasers"
    end
    @test ds_msg(() -> readout_household_share(r, gs; valuation = :basic)) ==
          "readout_household_share: valuation = :basic values purchases at current prices, and \
           prices = :base reads them at base prices; set prices = :current, or drop valuation"
    @test ds_msg(() -> readout_values(readout_household_share(r, gs; basis = :les_goods), x, mm,
                                      dy)) == "readout \"household share of \
        $(join(gs, ", ")) in $r's LES goods, at base prices\": basis = :les_goods reads the LES \
        goods, which les = false does not build; read basis = :origins, or build with \
        ModelOptions(les = true)"
    @test ds_msg(() -> readout_household_share(r, gs; basis = :cells)) ==
          "readout_household_share: basis = :cells; give :origins or :les_goods"
end

# the LES goods under composites: the rows stay the goods, the content columns the origins
const DS_LV = [("cell composites", (armington = :cell,), (taste = ds_spread(DS_L),)),
               ("region composites, tariff", (public_agents = :regional, armington = :region,
                                              armington_scope = DS_SC, tariff = DS_TF),
                (tariff = ds_tf,)),
               ("no origin nest", (armington = :none,), (;)),
               ("cells off the household", (armington = :cell,
                                            armington_scope = [:intermediate, :government,
                                                               :investment]), (;))]

@testset "LES under composites: each origin's content, its spending closed: $name" for
        (name, o, dk) in DS_LV
    mm = ds_build(DS_L; les = true, o...)
    d, M = DS_L, mm.m
    dy = dynoff(; n_periods = 3, report_detail = :extended, sector_accounts = true,
                phil = ds_ph, dk...)
    x = run_dynamics(mm, dy)
    @test all(==("LOCALLY_SOLVED"), x.status.status)
    h = x.household
    comp = consumption_composites(mm.opts)
    # every leg of this table's household is a composite or a variety, none from outside it
    for t in 1:3, r in d.regions
        y = h[(h.period .== t) .& (h.region .== r), :]
        g = x.regional[(x.regional.period .== t) .& (x.regional.region .== r),
                       :consumption_nominal][1]
        @test abs(sum(y.content .* y.content_purchaser_price) / g - 1) <= 1e-10
        @test abs(sum(y.consumption .* y.purchaser_price) / g - 1) <= 1e-10
    end
    @test h.purchaser_price == h.price
    # the sector frame: purchases are the content by origin, the LES columns the goods themselves
    s = x.sectoral
    by(q, p) = (v = combine(groupby(h, [:period, :sector]), [q, p] => ((a, b) -> sum(a .* b)) =>
                                :v);
                [v.v[(v.period .== t) .& (v.sector .== g)][1]
                 for (t, g) in zip(s.period, s.sector)])
    one = ones(nrow(h))
    h.one = one
    @test maximum(abs.(by(:content, :content_purchaser_price) .- s.household_spending)) <=
          1e-12 * maximum(s.household_spending)
    @test maximum(abs.(by(:content, :one) .- s.household_consumption)) <=
          1e-12 * maximum(s.household_consumption)
    @test maximum(abs.(by(:consumption, :price) .- s.household_les_spending)) <=
          1e-12 * maximum(s.household_les_spending)
    @test isequal(s.household_spending == s.household_les_spending, !comp)
    @test [sum(s.household_spending[s.period .== t]) for t in 1:3] ≈
          [sum(s.household_les_spending[s.period .== t]) for t in 1:3] rtol = 1e-13
    select!(h, Not(:one))
    if !comp
        @test h.content == h.consumption && h.content_purchaser_price == h.price &&
              h.content_basic_price == h.basic_price
        ro = readout_household_share(d.regions[1], d.sectors[1]; prices = :current)
        @test readout_values(ro, x, mm, dy) == readout_values(
            readout_household_share(d.regions[1], d.sectors[1]; prices = :current,
                                    basis = :les_goods), x, mm, dy)
        continue
    end
    @test maximum(abs.(h.content .- h.consumption) ./ h.consumption) > 1e-3
    # at the solution in hand, the content over the composite's own input: one ratio each
    for id in eachindex(mm.arm_r)
        rb, a = mm.arm_r[id], M[:AC][id]
        is = [i for i in eachindex(d.sectors) if !isempty(MPSGE.netputs(a, _pdv(mm, i, rb)))]
        ac = [cd_in(a, _pdv(mm, i, rb)) * value(a) for i in is]
        y = h[(h.period .== 3) .& (h.region .== d.regions[rb]), :]
        k = [y.content[findfirst(==(d.sectors[i]), y.sector)] for i in is] ./ ac
        @test maximum(abs.(k ./ k[1] .- 1)) <= 1e-12
    end
    # the default reads the origins; the LES goods only when asked
    r, g = d.regions[1], d.sectors[argmax(d.cons0[:, 1])]
    y = h[h.region .== r, :]
    sh(q, p) = (v = y[!, q] .* y[!, p];
                [sum(v[(y.sector .== g) .& (y.period .== t)]) / sum(v[y.period .== t])
                 for t in 1:3])
    @test readout_values(readout_household_share(r, g; prices = :current), x, mm, dy) ==
          sh(:content, :content_purchaser_price)
    @test readout_values(readout_household_share(r, g; prices = :current, basis = :les_goods),
                         x, mm, dy) == sh(:consumption, :price)
    @test readout_note(readout_household_share(r, g), mm, dy) == "household share of $g in \
        $r's purchases, at base prices: what the household buys from each origin, through \
        composites by their split, at base prices"
end

# releases: a public user's negative cell is its own supply, sold at the variety's price
"Data d with user u's cell of an own good of region r a release past the nation's row; totals kept."
function ds_release(d, u, r)
    d = deepcopy(d)
    v, w = u === :government ? (d.gov_r, d.inv_r) : (d.inv_r, d.gov_r)
    is = [i for i in sectors_in(d, r) if sum(v[i, :]) > 0]
    i = is[argmin([sum(v[k, :]) for k in is])]
    q = sum(v[i, :]) + 0.02 * sum(max.(v[:, r], 0.0))
    j = argmax(w[:, r])
    (j != i && w[j, r] > 2q) || error("no column to offset the release in")
    # the other public column takes the cell and gives up as much of another good
    v[i, r] -= q; w[i, r] += q; v[j, r] += q; w[j, r] -= q
    return d, i
end

const DS_RD = (d = ds_release(DS_D, :government, 1); (e = ds_release(d[1], :investment, 2));
               (e[1], (government = d[2], investment = e[2])))
const DS_RL = test_warns(() -> load_data(fixture_with("small_open", md ->
                                                     md["fd_imports_government_RegionA"] =
                                                         string(-60000))); allow = ACCOUNT_NOTES)
const DS_RV = [("regional", DS_RD, (public_agents = :regional,), (government_weight = ds_fw,)),
               ("regional composites", DS_RD, (public_agents = :regional, armington = :region,
                                               armington_scope = DS_SC),
                (investment_weight = ds_fw, taste = ds_fw)),
               ("national", DS_RD, (;), (investment_weight = ds_fw,)),
               ("national, sold outside the system", (DS_RL, (;)), (;), (;))]

@testset "releases: a final user's purchases less its releases are its spending: $name" for
        (name, (d, at), o, dk) in DS_RV
    mm = ds_build(d; o...)
    x = run_dynamics(mm, dynoff(; n_periods = 3, report_detail = :extended,
                                sector_accounts = true, phil = ds_ph, dk...))
    @test all(==("LOCALLY_SOLVED"), x.status.status)
    reg = mm.opts.public_agents === :regional
    for t in 1:3, (ri, r) in enumerate(reg ? d.regions : [""]),
        (u, c, rh) in ((:government, :government_nominal, 1), (:investment, :investment_nominal, 2))
        f = x.final[(x.final.period .== t) .& (x.final.user .== u) .& (x.final.region .== r), :]
        g = reg ? x.regional[(x.regional.period .== t) .& (x.regional.region .== r), c][1] :
            x.agg[t, c]
        @test abs(sum(f.purchase .* f.purchaser_price .- f.release .* f.price) / g - 1) <= 1e-10
        # the release where the table has it, and none elsewhere
        on = f.release .> 0
        want = !haskey(at, u) ? (u === :government ? [OUTSIDE_GOOD] : String[]) :
               !reg || ri == rh ? [d.sectors[at[u]]] : String[]
        @test f.sector[on] == want
        # a release well past the identity's tolerance, so the term is read
        isempty(want) || @test sum(f.release .* f.price) / g > 1e-4
    end
    # a good the user only releases is none it buys
    if reg && !consumption_composites(mm.opts)
        r, s = d.regions[1], d.sectors[at.government]
        @test ds_msg(() -> readout_values(readout_final_share(:government, r, s), x, mm,
                                          dynoff(n_periods = 3))) == "readout \"share of $s in \
            $r's government, at base prices\": the run records no purchase of $s by this user, \
            which buys none of it, on its own or through a composite; name goods it buys"
    end
end

# LES on an open table: the goods' purchases from outside the system, a row of content apart
const DS_OL = les_data(datadir("small_open"))

@testset "LES on an open table: content with the outside row is the household's spending: $name" for
        (name, o) in (("cell composites", (;)), ("no origin nest", (armington = :none,)))
    mm = build(DS_OL, ModelOptions(; les = true, o...))
    x = run_dynamics(mm, dynoff(n_periods = 3, report_detail = :extended, sector_accounts = true,
                                phil = ds_ph))
    @test all(==("LOCALLY_SOLVED"), x.status.status)
    h, s = x.household, x.sectoral
    for t in 1:3, r in DS_OL.regions
        y = h[(h.period .== t) .& (h.region .== r), :]
        g = x.regional[(x.regional.period .== t) .& (x.regional.region .== r),
                       :consumption_nominal][1]
        @test abs(sum(y.content .* y.content_purchaser_price) / g - 1) <= 1e-10
        @test abs(sum(y.consumption .* y.purchaser_price) / g - 1) <= 1e-10
        out = y[y.sector .== OUTSIDE_GOOD, :]
        @test nrow(out) == 1 && out.consumption == out.committed == [0.0] && out.content[1] > 0
        # the sectors' purchases and the outside row make up the LES goods' spending
        on = s.period .== t
        @test abs((sum(s.household_spending[on]) + sum(h.content[(h.period .== t) .&
                   (h.sector .== OUTSIDE_GOOD)] .* h.content_purchaser_price[(h.period .== t) .&
                   (h.sector .== OUTSIDE_GOOD)])) / sum(s.household_les_spending[on]) - 1) <= 1e-12
    end
    # an origin's content is the good's own quantity where the household buys no composite
    rows = h.sector .!= OUTSIDE_GOOD
    consumption_composites(mm.opts) || @test h.content[rows] ≈ h.consumption[rows] rtol = 1e-14
    @test growth_les_residual(mm, x)[1] < 1e-12
    @test readout_values(readout_household_share(DS_OL.regions[1], DS_OL.sectors[1];
                                                 prices = :current), x, mm,
                         dynoff(n_periods = 3)) |> v -> all(0 .< v .< 1)
end
