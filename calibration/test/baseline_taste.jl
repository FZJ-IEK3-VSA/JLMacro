@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# household preference instruments: taste, committed, use, committed_shift; the mix's households

const BT_D = load_data(datadir("example_small"))
const BT_L = les_data(datadir("example_small"))
const BT_A, BT_S = "RegionA", BT_D.sectors
const BT_MM = build(BT_D, ModelOptions(demand_shifters = true, baseline_scale = true))
const BT_ML = build(BT_L, ModelOptions(les = true, demand_shifters = true, baseline_scale = true))
const BT_DYN = dynoff(n_periods = 4, report_detail = :extended)
# RegionA's household: its largest purchase, and a good it buys little of
const BT_G = BT_S[argmax(BT_D.cons0[:, 1])]
const BT_H = BT_S[argmin([c > 0 ? c : Inf for c in BT_D.cons0[:, 1]])]
const BT_PLAIN = run_dynamics(deepcopy(BT_MM), BT_DYN)
const BT_COST = DataFrame(fit = String[], runs = Int[], jacobians = Int[])
const BT_NONE = Regex("^frame = :none: no scale index follows the fitted paths; " *
                      "fit\\.growth holds the growth check on them\$")

"The refusal message of f, or nothing."
bt_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

bt_same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))

"A design of instruments `ins`, unframed."
bt_design(ins...; tg, mm = BT_MM, dyn = BT_DYN, kw...) =
    baseline_design(BaselineSpec(; instruments = collect(Instrument, ins), targets = tg,
                                 frame = :none, uncertainty = :none, kw...), mm, dyn)

"Fit, its runs and Jacobians entered in the cost table under `name`, its logs as `pats`."
function bt_fit(name, sp, mm, dyn, pats...)
    f = test_warns(() -> fit_baseline(sp, mm, dyn), pats...)
    push!(BT_COST, (name, f.evaluations, f.iterations))
    return f
end

"A target on RegionA's household share of good g."
bt_tg(g, v; periods = 2:4, basis = :origins) =
    Target(readout = readout_household_share(BT_A, g; basis), periods = periods, values = v)

@testset "the household rows: needs, keys, inert texts and cell values" begin
    T1(; kw...) = Instrument(; driver = :taste, kw...)
    tg = [bt_tg(BT_G, 0.3)]
    pre = "instrument \"taste #1\": "
    @test bt_msg(() -> bt_design(T1(input = BT_G, region = BT_A); tg,
                                 mm = build(BT_D, ModelOptions()))) == pre * "taste cannot move \
        here: it drives household preferences, which demand_shifters = false does not build; \
        build with ModelOptions(demand_shifters = true)"
    @test bt_msg(() -> bt_design(T1(sector = BT_G); tg)) == pre * "taste takes input and \
        region, and this instrument gives sector"
    # RegionA's household buys every good, so stand-ins drop a cell and hold one good alone
    @test all(>(0), BT_D.cons0[:, 1])
    gi = findfirst(==(BT_G), BT_S)
    sh = BT_MM.dsh
    fake(dsh) = (; d = BT_D, shw = nothing, phic = BT_MM.phic, opts = BT_MM.opts, dsh)
    gone = fake((; sh..., ix = Dict(k => v for (k, v) in sh.ix if k != (gi, 1))))
    one = fake((; sh..., groups = [(; g..., cells = g.cells[1:1], q0 = g.q0[1:1])
                                   for g in sh.groups]))
    row = BASELINE_DRIVERS.taste
    @test !row.live(gone, gi, 1) && row.inert(gone, gi, 1) == "no household purchase of that good"
    @test !row.live(one, gi, 1) && row.inert(one, gi, 1) == "the only good of its household"
    @test row.live(BT_MM, gi, 1) && _bl_hh_shared(BT_MM, gi, 1) == count(>(0), BT_D.cons0[:, 1])
    b = bt_design(T1(input = :all, region = BT_A, across = :each); tg).blocks[1]
    @test b.keys == [(s, BT_A) for s in BT_S] && isempty(b.dropped)
    @test _bf_cell(BT_MM, :taste, (BT_G, BT_A)) == maximum(BT_D.cons0[:, 1])
    # the committed rows need les, and :use both switches
    for (dr, ex) in ((:committed, ""), (:committed_shift, ""))
        @test bt_msg(() -> bt_design(Instrument(driver = dr, input = BT_G, region = BT_A); tg)) ==
              "instrument \"$dr #1\": $dr cannot move here: it drives the LES committed \
               quantities, which les = false does not build; build with ModelOptions(les = true)"
    end
    @test bt_msg(() -> bt_design(Instrument(driver = :use, input = BT_G, region = BT_A); tg)) ==
          "instrument \"use #1\": use cannot move here: it drives per-cell share weights, which \
           share_shifters = false does not build; build with ModelOptions(share_shifters = true)"
    gz = findfirst(i -> BT_L.cons0[i, 1] > 0 && BT_L.gamma0[i, 1] == 0, eachindex(BT_S))
    if gz !== nothing
        @test bt_msg(() -> bt_design(Instrument(driver = :committed, input = BT_S[gz],
                                                region = BT_A); tg, mm = BT_ML)) ==
              "instrument \"committed #1\": committed is inert on $(BT_S[gz]), $BT_A, which has \
               no committed quantity in the benchmark; drop it from the selection"
    end
    @test BASELINE_DRIVERS.committed_shift.form === :additive
end

@testset "parameters set taste and committed by hand; zero leaves the run bit for bit" begin
    ins = [BT_G, BT_H]
    tg = [bt_tg(BT_G, 0.3)]
    ds = bt_design(Instrument(driver = :taste, input = ins, region = BT_A, profile = :free); tg)
    p = [0.1, -0.05, 0.02, 0.03, -0.04, 0.06]
    @test length(ds.names) == 6
    lw(k, t) = t >= 2 ? sum(p[(s - 1) * 2 + k] for s in 1:(t - 1)) : 0.0
    tw(i, r, t) = (k = findfirst(==(i), ins); r != BT_A || k === nothing ? 1.0 : exp(lw(k, t)))
    lv = baseline_levels(ds, BT_DYN, p)
    @test lv.level == [tw(r.key..., r.period) for r in eachrow(lv)]
    r1 = run_dynamics(deepcopy(BT_MM), baseline_dyn(ds, BT_DYN, p))
    @test bt_same(r1, run_dynamics(deepcopy(BT_MM), _with(BT_DYN; taste = tw)))
    @test maximum(abs.(r1.household.consumption .- BT_PLAIN.household.consumption)) > 1e-3
    @test bt_same(run_dynamics(deepcopy(BT_MM), baseline_dyn(ds, BT_DYN, zeros(6))), BT_PLAIN)
    # committed_shift adds its increment to the user's path, in units of benchmark consumption
    dl = _with(BT_DYN; committed_shift = (i, r, t) -> i == BT_G && t >= 2 ? 0.01 : 0.0)
    ds = bt_design(Instrument(driver = :committed_shift, input = BT_G, region = BT_A); tg,
                   mm = BT_ML, dyn = dl)
    @test ds.blocks[1].units == [1.0]
    lv = baseline_levels(ds, dl, [0.02])
    @test lv.level ≈ [0.01 + 0.02 * (t - 1) for t in lv.period] rtol = 1e-14
end

@testset "the taste multipliers divide out a common factor; pooled origins noted" begin
    tg = [bt_tg(BT_G, 0.3)]
    @test bt_msg(() -> bt_design(Instrument(driver = :taste, input = :all, region = BT_A,
                                            across = :common); tg)) == "instrument \
        \"taste #1\": its factor is common to every input of the household of $BT_A, and the " *
        "taste multipliers divide each weight by its nest's mean, so it moves nothing; select a \
        subset of the nest's inputs"
    ds = bt_design(Instrument(driver = :taste, input = :all, region = BT_A, across = :each); tg)
    # the fuel note follows, as RegionA's household buys fuels on the consumption base
    @test length(ds.notes) == 2 && startswith(ds.notes[2], "instrument \"taste #1\" moves \
        household purchases of fuels (")
    @test ds.notes[1:1] == ["instrument \"taste #1\" moves every input of the household of $BT_A \
        together along one combination, which the taste multipliers divide out: " *
        "no target moves it, and the prior alone sets their common movement"]
    # region composites pool a good's origins in the household's purchase
    mr = build(BT_D, ModelOptions(demand_shifters = true, armington = :region))
    po = [BT_S[i] for i in eachindex(BT_S) if BT_D.cons0[i, 1] > 0 &&
          count(l -> BT_D.cons0[l, 1] > 0 && BT_D.base_of[l] == BT_D.base_of[i], eachindex(BT_S))
          > 1]
    @test !isempty(po)
    ds = bt_design(Instrument(driver = :taste, input = po[1], region = BT_A); tg, mm = mr)
    @test ds.notes[1:1] == ["instrument \"taste #1\" moves goods bought from several origins in \
        one \
        composite under armington = :region: the weights move that composite, its origin split \
        follows its Armington prices"]
end

@testset "an ev target with a preference instrument is refused" begin
    tg = [Target(readout = readout(:regional, :ev; region = BT_A), periods = 2:4, values = 1.0)]
    m = bt_msg(() -> bt_design(Instrument(driver = :taste, input = BT_G, region = BT_A); tg))
    @test endswith(m, "it reads ev, which weighs each run on its own household preferences, and \
        the instruments move taste; drop the target, or those instruments")
    tg = [Target(readout = readout_household_share(BT_A, BT_G), periods = 2:4, values = 0.3)]
    @test bt_msg(() -> bt_design(Instrument(driver = :phil, region = BT_A); tg)) === nothing
end

@testset "readout_household_share: the household frame's share, at base or current prices" begin
    ro = readout_household_share(BT_A, [BT_G, BT_H]; prices = :current)
    @test ro.label == "household share of $BT_G, $BT_H in $BT_A's purchases, at current prices"
    h = BT_PLAIN.household[BT_PLAIN.household.region .== BT_A, :]
    v = h.consumption .* h.price
    on = in([BT_G, BT_H]).(h.sector)
    @test readout_values(ro, BT_PLAIN, BT_MM, BT_DYN) ==
          [sum(v[on .& (h.period .== t)]) / sum(v[h.period .== t]) for t in 1:4]
    s0 = readout_values(readout_household_share(BT_A, BT_G), BT_PLAIN, BT_MM, BT_DYN)
    @test s0[1] ≈ maximum(BT_D.cons0[:, 1]) / sum(BT_D.cons0[:, 1]) rtol = 1e-10
    lo = run_dynamics(deepcopy(BT_MM), dynoff(n_periods = 2))
    @test bt_msg(() -> readout_values(readout_household_share(BT_A, BT_G), lo, BT_MM,
                                      dynoff(n_periods = 2))) == "readout \"household share \
        of $BT_G in $BT_A's purchases, at base prices\": the run records no household frame; \
        set report_detail = :extended on a build with les or demand_shifters"
    z = "Nowhere"
    @test bt_msg(() -> readout_values(readout_household_share(BT_A, z), BT_PLAIN, BT_MM,
                                      BT_DYN)) == "readout \"household share of $z in $BT_A's \
        purchases, at base prices\": the household of $BT_A buys none of $z; name goods it buys"
    @test bt_msg(() -> readout_household_share(BT_A, BT_G; prices = :real)) ==
          "readout_household_share: prices = :real; give :base or :current"
end

@testset "a household share target met by taste, productivity untouched" begin
    s0 = readout_values(readout_household_share(BT_A, BT_G), BT_PLAIN, BT_MM, BT_DYN)
    tg = bt_tg(BT_G, s0[1] .+ [0.01, 0.02, 0.03])
    sp = BaselineSpec(instruments = [Instrument(driver = :taste, input = BT_G, region = BT_A,
                                                profile = :free)],
                      targets = [tg], frame = :none, uncertainty = :none)
    f = bt_fit("taste on RegionA's largest good", sp, BT_MM, BT_DYN, BT_NONE)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test maximum(abs, f.targets.fitted .- f.targets.value) <= 1e-6
    @test all(>(0.99), f.identification.combinations.share)
    @test all(f.dyn.phil(s, t) == 1 for s in BT_S, t in 1:4)
    # the weight on the good rises; the multipliers hold the composite's unit cost
    @test all(>(0), f.p)
end

@testset "a committed fit under LES: the necessity's share as income grows" begin
    gi = argmax([BT_L.cons0[i, 1] > 0 ? BT_L.gamma0[i, 1] / BT_L.cons0[i, 1] : 0.0
                 for i in eachindex(BT_S)])
    g = BT_S[gi]
    dy = _with(BT_DYN; lref = (r, t) -> r == BT_A ? 1.05^(t - 1) : 1.0)
    plain = run_dynamics(deepcopy(BT_ML), dy)
    # the LES good itself: its origins pool with the good's others in one composite
    s0 = readout_values(readout_household_share(BT_A, g; basis = :les_goods), plain, BT_ML, dy)
    # income growth lowers the necessity's share; more committed of it, faster under :rebased
    @test s0[4] < s0[2] < s0[1]
    tg = bt_tg(g, s0[2:4] .- [1e-5, 1.5e-5, 2.5e-5]; basis = :les_goods)
    sp = BaselineSpec(instruments = [Instrument(driver = :committed, input = g, region = BT_A,
                                                profile = :free, upper = 0.15)],
                      targets = [tg], frame = :none, uncertainty = :none)
    f = bt_fit("committed on RegionA's necessity under les", sp, BT_ML, dy, BT_NONE)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test all(>(0.99), f.identification.combinations.share)
    # the committed factor stands above one in every period
    @test all(>(0), cumsum(f.p))
end

const BT_GD = load_data(datadir("small_generation"))
const BT_GM = build(BT_GD, ModelOptions(production = :klems, generation_nest = :technology,
                                        share_shifters = true, demand_shifters = true,
                                        baseline_scale = true))
const BT_GEN = ["$BT_A:Production of electricity by $t" for t in GEN_TECHS]
const BT_GV = ["coal" => [0.2, 0.14, 0.08], "wind" => [0.22, 0.24, 0.26]]

@testset "generation_mix legs: households move with producers where demand shifters are built" begin
    r(; mm = BT_GM, kw...) = bt_msg(() -> generation_mix(mm; region = BT_A, periods = 2:4,
                                                         values = BT_GV, kw...))
    @test r(legs = :some) == "generation_mix: unknown legs :some; pick from :auto, :producers, :all"
    plain = build(BT_GD, ModelOptions(production = :klems, generation_nest = :technology,
                                      share_shifters = true))
    @test r(mm = plain, legs = :all) == "generation_mix: legs = :all moves the households', \
        investment's and government's purchases with the producers', " *
        "which demand_shifters = false does not build; build with \
        ModelOptions(demand_shifters = true), or set legs = \
        :producers"
    gm = generation_mix(BT_GM; region = BT_A, periods = 2:4, values = BT_GV)
    key(g) = [(i.driver, i.input, i.region, i.sector) for i in g.instruments]
    @test key(gm) == key(generation_mix(BT_GM; region = BT_A, periods = 2:4, values = BT_GV,
                                        legs = :all))
    c = gm.instruments[1]
    @test c.driver === :use && c.input == BT_GEN[1] && c.sector === nothing
    @test sort(c.region) == sort(BT_GD.regions)
    # :producers keeps the share instrument of a build without households
    p = generation_mix(BT_GM; region = BT_A, periods = 2:4, values = BT_GV, legs = :producers)
    @test p.instruments[1].driver === :share && p.instruments[1].input == BT_GEN[1]
    q = generation_mix(BT_GM; region = BT_A, periods = 2:4, values = BT_GV, cells = :purchases)
    @test q.instruments[1].driver === :use && q.instruments[1].region == BT_A &&
          q.instruments[1].input == [s for s in BT_GD.sectors if endswith(s, "by coal")]
end

@testset "RegionA's coal share to 0.08, every leg moving with the producers'" begin
    dy = dynoff(n_periods = 4, sector_accounts = true, report_detail = :extended)
    gm = generation_mix(BT_GM; region = BT_A, periods = 2:4, values = BT_GV, legs = :all)
    f = bt_fit("coal share to 0.08, legs = :all", BaselineSpec(; gm..., uncertainty = :none,
                                                               frame = :none), BT_GM, dy, BT_NONE)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test f.targets.fitted[f.targets.period .== 4][1] <= 0.08 + 1e-6
    @test f.design.notes[1] == "instrument \"$BT_A coal share\" moves the purchases of \
        producers, households, investment, government"
    @test all(>(0.99), f.identification.combinations.share)
    x = run_dynamics(deepcopy(BT_GM), f.dyn)
    x0 = run_dynamics(deepcopy(BT_GM), dy)
    hs(y) = readout_values(readout_household_share(BT_A, BT_GEN[1]), y, BT_GM, dy)
    @test all(hs(x)[2:4] .< hs(x0)[2:4])
    @test hs(x)[4] < 0.8 * hs(x0)[4]
    for u in (:investment, :government)
        fs(y) = readout_values(readout_final_share(u, "", BT_GEN[1]), y, BT_GM, dy)
        @test all(fs(x)[2:4] .< fs(x0)[2:4])
    end
    # the generators' prices against the region's output price, in the watch
    wt = fit_report(f).watch
    println("coal share watch:")
    show(stdout, wt[:, [:label, :period, :fitted]]; allrows = true)
    println()
    pr(g) = wt.fitted[startswith.(wt.label, "price of $g ")]
    @test all(g -> length(pr(g)) == 3 && maximum(abs, pr(g) .- 1) > 1e-4, BT_GEN)
end

const BT_MR = build(BT_D, ModelOptions(demand_shifters = true, baseline_scale = true,
                                        public_agents = :regional))

@testset "the final mix rows: keys by block, the nation's by good alone" begin
    tg = [bt_tg(BT_G, 0.3)]
    I1(; kw...) = Instrument(; driver = :investment_mix, kw...)
    @test bt_msg(() -> bt_design(I1(input = BT_G, region = BT_A); tg,
                                 mm = build(BT_D, ModelOptions()))) == "instrument \
        \"investment_mix #1\": investment_mix cannot move here: " *
        "it drives the investment mix, which demand_shifters = false does not build; build \
        with ModelOptions(demand_shifters = true)"
    b = bt_design(I1(input = :all, region = BT_A, across = :each); tg, mm = BT_MR).blocks[1]
    @test b.keys == [(s, BT_A) for (i, s) in enumerate(BT_S) if BT_D.inv_r[i, 1] > 0]
    mn = build(BT_D, ModelOptions(demand_shifters = true, armington = :none,
                                  national_allocation = :quantity))
    @test bt_msg(() -> bt_design(I1(input = BT_G, region = BT_A); tg, mm = mn)) == "instrument \
        \"investment_mix #1\": investment_mix takes input and region, " * "or input alone where \
        the nation buys as one, and this instrument gives input and region"
    b = bt_design(I1(input = BT_S[1:2]); tg, mm = mn).blocks[1]
    @test b.keys == [(BT_S[1], ""), (BT_S[2], "")] && _bf_cell(mn, :investment_weight,
        (BT_S[1], "")) == sum(BT_D.inv_r[1, :])
    @test bt_msg(() -> bt_design(I1(input = :all, across = :common); tg, mm = mn)) ==
          "instrument \"investment_mix #1\": its factor is common to every input of the " *
          "national investment, and the investment mix multipliers divide each weight by its \
           nest's mean, so it moves nothing; select a subset of the nest's inputs"
end

@testset "a fuel note where taste moves fuels whose household CO2 ignores the mix" begin
    tg = [bt_tg(BT_G, 0.3)]
    d = BT_D
    f = findfirst(i -> d.cons_fuel_sh[i, 1] > 0, eachindex(BT_S))
    n = findfirst(i -> d.cons_fuel_sh[i, 1] == 0 && d.cons0[i, 1] > 0, eachindex(BT_S))
    @test f !== nothing && n !== nothing && d.co2_hh[1] > 0
    @test BT_MM.opts.household_emissions !== :fuel
    ds = bt_design(Instrument(driver = :taste, input = BT_S[f], region = BT_A); tg)
    @test ds.notes == ["instrument \"taste #1\" moves household purchases of fuels \
        ($(BT_S[f]) in $BT_A), and the household's direct CO2 under household_emissions = \
        :$(BT_MM.opts.household_emissions) is per unit of its total consumption, so the shift \
        leaves it; " * "household_emissions = :fuel follows the fuel mix, and \
        emission_factor_hh carries a path"]
    @test isempty(bt_design(Instrument(driver = :taste, input = BT_S[n], region = BT_A);
                            tg).notes)
end

@testset "an investment mix target met by investment_mix alone" begin
    dy = dynoff(n_periods = 4, report_detail = :extended)
    g = BT_S[argmax(BT_D.inv_r[:, 1])]
    ro = readout_final_share(:investment, BT_A, g)
    s0 = readout_values(ro, run_dynamics(deepcopy(BT_MR), dy), BT_MR, dy)
    sp = BaselineSpec(instruments = [Instrument(driver = :investment_mix, input = g,
                                                region = BT_A, profile = :free)],
                      targets = [Target(readout = ro, periods = 2:4,
                                        values = s0[1] .+ [0.01, 0.02, 0.03])],
                      frame = :none, uncertainty = :none)
    f = bt_fit("investment_mix on RegionA's largest investment good", sp, BT_MR, dy, BT_NONE)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test all(>(0.99), f.identification.combinations.share)
    @test all(f.dyn.taste(s, BT_A, t) == 1 && f.dyn.phil(s, t) == 1 for s in BT_S, t in 1:4)
end

println("baseline_taste fits:")
show(stdout, BT_COST; allrows = true)
println()
