@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# share instruments: the share row, the normalisation's refusal and note, generation_mix, fits

const BH_D = load_data(datadir("small_generation"))
const BH_S, BH_A = BH_D.sectors, "RegionA"
const BH_KG = (production = :klems, generation_nest = :technology)
const BH_MM = build(BH_D, ModelOptions(; BH_KG..., share_shifters = true, baseline_scale = true))
const BH_DYN = dynoff(n_periods = 4, sector_accounts = true)
const BH_GEN = ["$BH_A:Production of electricity by $t" for t in GEN_TECHS]
# the buyer with RegionA's largest generation nest
const BH_BIG = BH_GEN[2]
const BH_V = ["wind" => [0.22, 0.24, 0.26], "coal" => [0.28, 0.26, 0.24]]
const BH_TG = Target(readout = readout_share(readout(:sectoral, :gross_output; sector = BH_GEN[3]),
                                             readout(:sectoral, :gross_output; sector = BH_GEN)),
                     periods = 2:4, values = 0.2)
const BH_PLAIN = run_dynamics(deepcopy(BH_MM), BH_DYN)
const BH_COST = DataFrame(fit = String[], runs = Union{Int,Missing}[], jacobians = Int[],
                          seconds = Float64[])
const BH_NONE = Regex("^frame = :none: no scale index follows the fitted paths; " *
                      "fit\\.growth holds the growth check on them\$")

"The refusal message of f, or nothing."
bh_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"Whether two runs' frames are equal, NaN to NaN."
bh_same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))

"The dataset `d` with fields replaced."
bh_data(d; kw...) = MacroData((get(kw, f, getfield(d, f)) for f in fieldnames(MacroData))...)

"A stand-in for the build with options replaced."
bh_fake(; mm = BH_MM, d = mm.d, shw = mm.shw, kw...) =
    (; d, shw, phic = mm.phic, opts = ModelOptions(; (f => get(kw, f, getfield(mm.opts, f))
                                                     for f in fieldnames(ModelOptions))...))

"A design of instruments `ins` on the generation build, unframed unless asked."
bh_design(ins...; tg = [BH_TG], frame = :none, mm = BH_MM, dyn = BH_DYN, kw...) =
    baseline_design(BaselineSpec(; instruments = collect(Instrument, ins), targets = tg, frame,
                                 uncertainty = :none, kw...), mm, dyn)

"Buyer b's share group in nest n and its inputs."
function bh_group(b, n = :gen)
    sh = BH_MM.shw
    g = only(x for x in sh.groups if BH_S[x.buyer] == b && x.nest === n)
    return g, [BH_S[sh.cell[k][1]] for k in g.cells]
end

"Fit, its runs and wall time entered in the cost table under `name`, its logs as `pats`."
function bh_fit(name, sp, pats...; mm = BH_MM)
    t = time()
    f = test_warns(() -> fit_baseline(sp, mm, BH_DYN), pats...)
    push!(BH_COST, (name, f.evaluations, f.iterations, round(time() - t; digits = 1)))
    return f
end

"The multipliers of every share cell in period t under dyn."
bh_mult(dyn, t) = share_multipliers(BH_MM, dyn, t).multiplier

@testset "the share row: its need, its keys, inert texts and cell value" begin
    row = BASELINE_DRIVERS.share
    @test row.fields == (:share_weight,) && row.key === :cell && _bl_frow(:share_weight) === row
    S1(; kw...) = Instrument(; driver = :share, kw...)
    @test bh_msg(() -> bh_design(S1(input = BH_GEN[1], sector = BH_BIG);
                                 mm = bh_fake(share_shifters = false))) ==
          "instrument \"share #1\": share cannot move here: it drives per-cell share weights, \
           which share_shifters = false does not build; build with ModelOptions(share_shifters \
           = true)"
    @test bh_msg(() -> bh_design(S1(sector = BH_BIG))) == "instrument \"share #1\": share takes \
        input, and sector or region, and this instrument gives sector"
    # a cell the table leaves empty, and the only input of its nest
    @test BH_D.Z0[findfirst(==(BH_GEN[2]), BH_S), findfirst(==(BH_GEN[1]), BH_S)] == 0
    @test bh_msg(() -> bh_design(S1(input = BH_GEN[2], sector = BH_GEN[1]))) ==
          "instrument \"share #1\": share is inert on $(BH_GEN[2]), $(BH_GEN[1]), which has no \
           purchase of that input in the benchmark; drop it from the selection"
    # every generation group here holds two cells or more, so a stand-in holds each cell alone
    sh = BH_MM.shw
    @test all(g -> length(g.cells) >= 2, sh.groups)
    lone = bh_fake(shw = (; ix = sh.ix, group = collect(eachindex(sh.cell)),
                          groups = [(; cells = [k]) for k in eachindex(sh.cell)]))
    @test bh_msg(() -> bh_design(S1(input = BH_GEN[1], sector = BH_BIG); mm = lone)) ==
          "instrument \"share #1\": share is inert on $(BH_GEN[1]), $BH_BIG, which has the only \
           input of its nest in the benchmark; drop it from the selection"
    # a broad selection drops what the buyer does not buy, and keeps the rest
    b = bh_design(S1(input = :all, sector = BH_BIG)).blocks[1]
    j = findfirst(==(BH_BIG), BH_S)
    @test b.dropped == [(BH_S[i], BH_BIG) for i in eachindex(BH_S) if BH_D.Z0[i, j] == 0] &&
          all(==("no purchase of that input"), b.inert_why)
    @test b.keys == [(BH_S[i], BH_BIG) for i in eachindex(BH_S) if BH_D.Z0[i, j] > 0]
    # a region selects its sectors as buyers, broadly
    ds = bh_design(S1(input = BH_GEN[3], region = BH_A))
    w = findfirst(==(BH_GEN[3]), BH_S)
    @test ds.blocks[1].keys == [(BH_GEN[3], BH_S[j]) for j in sectors_in(BH_D, 1)
                                if _bl_shared(BH_MM, w, j) > 1]
    @test startswith(bh_msg(() -> bh_design(S1(input = BH_GEN[2], region = BH_A,
                                               inert = :refuse))),
                     "instrument \"share #1\": inert = :refuse, and share does not move \
                      $(BH_GEN[2]), $(BH_GEN[1]), which has no purchase of that input in the \
                      benchmark; ")
    @test _bf_cell(BH_MM, :share_weight, (BH_GEN[1], BH_BIG)) ==
          BH_D.Z0[findfirst(==(BH_GEN[1]), BH_S), findfirst(==(BH_BIG), BH_S)] > 0
end

@testset "parameters set the share weights written by hand; zero leaves the run bit for bit" begin
    _, ins = bh_group(BH_BIG)
    ds = bh_design(Instrument(driver = :share, input = ins[1:2], sector = BH_BIG, profile = :free),
                   Instrument(driver = :share, input = ins[3], sector = BH_BIG, periods = 3:4))
    p = [0.1, -0.05, 0.02, 0.03, -0.04, 0.06, 0.08]
    @test length(ds.names) == 7
    lw(k, t) = k == 3 ? (t >= 3 ? (t - 2) * p[7] : 0.0) :
               t >= 2 ? sum(p[(s - 1) * 2 + k] for s in 1:(t - 1)) : 0.0
    sw(i, s, t) = (k = findfirst(==(i), ins[1:3]); s != BH_BIG || k === nothing ? 1.0 :
                   exp(lw(k, t)))
    hand = _with(BH_DYN; share_weight = sw)
    lv = baseline_levels(ds, BH_DYN, p)
    @test nrow(lv) == 9 && lv.level == [sw(r.key..., r.period) for r in eachrow(lv)]
    r1 = run_dynamics(deepcopy(BH_MM), baseline_dyn(ds, BH_DYN, p))
    @test bh_same(r1, run_dynamics(deepcopy(BH_MM), hand))
    @test maximum(abs.(r1.sectoral.output .- BH_PLAIN.sectoral.output)) > 1e-3
    @test bh_same(run_dynamics(deepcopy(BH_MM), baseline_dyn(ds, BH_DYN, zeros(7))), BH_PLAIN)
end

@testset "weights = :value: each key's own value; a mean-zero factor leaves the nest's" begin
    S1(; kw...) = Instrument(; driver = :share, input = BH_GEN, sector = BH_BIG,
                             across = :mean_zero, kw...)
    j = findfirst(==(BH_BIG), BH_S)
    z = [BH_D.Z0[findfirst(==(i), BH_S), j] for i in BH_GEN]
    ds = bh_design(S1(weights = :value))
    @test ds.E == bh_design(S1(weights = z)).E && size(ds.E) == (3, 2)
    for x in ([0.3, -0.2], [-0.1, 0.4])
        e = ds.E * x
        @test abs(dot(z, e)) <= 1e-14 * dot(z, abs.(e))
    end
    # the group's share-weighted mean is zero, so each multiplier moves as its weight
    W, M, _ = _bl_share_rows(BH_MM, ds.paths, ds.rows, length(ds.names))
    @test maximum(abs, M .- W) <= 1e-14 * maximum(abs, W)
    # and a run reads it so to first order
    wd = baseline_dyn(ds, BH_DYN, [1e-3, -2e-3])
    sm = share_multipliers(BH_MM, wd, 2)
    @test maximum(abs, log.(sm.multiplier) .- log.(sm.weight)) < 1e-5
    # :value is the cell for a share, labour for phil, value added for va
    for (dr, w) in ((:phil, :l0), (:va, :value_added))
        I_(v) = Instrument(driver = dr, region = BH_A, across = :mean_zero, weights = v)
        d1 = bh_design(I_(:value))
        ks = [findfirst(==(k[1]), BH_S) for k in d1.blocks[1].keys]
        v = w === :l0 ? BH_D.l0[ks] : w
        @test d1.E == bh_design(I_(v)).E
    end
    @test bh_msg(() -> bh_design(Instrument(driver = :share, input = BH_GEN, sector = BH_BIG,
                                            prior_weights = :value_added))) ==
          "instrument \"share #1\": prior_weights = :value_added weights a sector or a region by \
           its value added, and cells have none; give :value, or a vector of one weight per key"
end

@testset "bounds, monotone paths, profiles and the window on share weights" begin
    S1(; kw...) = Instrument(; driver = :share, input = BH_GEN[3], sector = BH_BIG, kw...)
    ds = bh_design(S1(lower = -0.1, upper = 0.2))
    @test ds.lower == [-0.1] && ds.upper == [0.2] && size(ds.A, 1) == 0
    ds = bh_design(S1(profile = :free, monotone = true))
    @test ds.A == -Matrix{Float64}(I, 3, 3) && ds.b == zeros(3)
    @test length(bh_design(S1(profile = :piecewise, breaks = [3])).names) == 2
    @test bh_msg(() -> bh_design(S1(periods = 1:3))) == "instrument \"share #1\": the window 1:3 \
        contains period 1, where the run reads no driver and the benchmark holds; start the \
        window at period 2 or later"
end

@testset "a factor common to a whole nest is refused; a joint one noted, and moves nothing" begin
    g, ins = bh_group(BH_BIG)
    n = length(ins)
    @test n >= 3
    S1(i; kw...) = Instrument(; driver = :share, input = i, sector = BH_BIG, kw...)
    @test bh_msg(() -> bh_design(S1(ins; across = :common))) == "instrument \"share #1\": its \
        factor is common to every input of the gen nest of $BH_BIG, " * "and the share multipliers \
        divide each weight by its nest's mean, so it moves nothing; select a subset of the \
        nest's inputs"
    @test isempty(bh_design(S1(ins[2:end]; across = :common)).notes)
    tail = "together along one combination, which the share multipliers divide out: no target \
        moves it, and the prior alone sets their common movement"
    ds = bh_design([S1(i; across = :common, label = "x$k") for (k, i) in enumerate(ins)]...)
    note = "instruments $(join(["\"x$k\"" for k in 1:n], ", ")) move every input of the gen nest \
        of $BH_BIG $tail"
    @test ds.notes == [note] && occursin("\n  note: $note", sprint(show, ds))
    @test bh_design(S1(ins; label = "e")).notes ==
          ["instrument \"e\" moves every input of the gen nest of $BH_BIG $tail"]
    # exactly: the common combination moves no multiplier, another does
    p = 0.05 .* sin.(1:n)
    m0 = bh_mult(baseline_dyn(ds, BH_DYN, p), 3)
    @test maximum(abs, bh_mult(baseline_dyn(ds, BH_DYN, p .+ 0.4), 3) .- m0) < 1e-12
    @test maximum(abs, bh_mult(baseline_dyn(ds, BH_DYN, p .* 2), 3) .- m0) > 1e-3
end

@testset "generation_mix: instruments, targets and watch as built" begin
    gm = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = BH_V)
    @test length(gm.instruments) == 2 && length(gm.targets) == 2 && length(gm.watch) == 3
    c, w = gm.instruments
    gi(i) = findfirst(==(i), BH_S)
    @test c.driver === :share && c.input == BH_GEN[1] && c.across === :common &&
          c.profile === :free && c.periods == 2:4 && c.label == "$BH_A coal share"
    @test c.sector == [BH_S[j] for j in eachindex(BH_S) if _bl_shared(BH_MM, gi(BH_GEN[1]), j) > 1]
    @test w.input == BH_GEN[3]
    @test [t.readout.label for t in gm.targets] ==
          ["share of $k in $BH_A's generation, at base prices" for k in ("coal", "wind")]
    @test gm.targets[1].values == [0.28, 0.26, 0.24] && gm.targets[1].sd == 0.0
    @test readout_note(gm.targets[2].readout, BH_MM, BH_DYN) == "share of wind in $BH_A's \
        generation, at base prices: share of a part in its whole, both gross output (basic \
        prices), fixed-base volume at base prices"
    @test [x.readout.label for x in gm.watch] ==
          ["price of $g over its region's output price" for g in BH_GEN]
    # the reference's target is dropped, every share given or not
    full = [BH_V; "gas" => 0.5]
    for (v, r, ins, tg) in ((full, :largest, ["coal", "wind"], ["coal", "wind"]),
                            (BH_V, :none, GEN_TECHS, ["coal", "wind"]),
                            (full, :none, GEN_TECHS, ["coal", "wind"]),
                            ([BH_V[2]; "gas" => 0.5], "wind", ["coal", "gas"], ["coal", "gas"]))
        x = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = v, reference = r)
        @test [i.label for i in x.instruments] == ["$BH_A $k share" for k in ins]
        @test [t.readout.label for t in x.targets] ==
              ["share of $k in $BH_A's generation, at base prices" for k in tg]
    end
    # :purchases moves a technology from every origin in the region's own buyers
    x = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = BH_V, cells = :purchases)
    @test x.instruments[1].input == [s for s in BH_S if endswith(s, "by coal")] &&
          x.instruments[1].region == BH_A && x.instruments[1].sector === nothing
    # what a share weight can move: each generator's sales to other producers
    for g in BH_GEN
        i = gi(g)
        f = sum(BH_D.Z0[i, :]) / BH_D.x0[i]
        println("intermediate share of $g's sales: $(round(f; digits = 4))")
        @test 0.5 < f < 0.6
    end
end

@testset "generation_mix refuses, naming the fix" begin
    r(; mm = BH_MM, kw...) = bh_msg(() -> generation_mix(mm; region = BH_A, periods = 2:4,
                                                         values = BH_V, kw...))
    pre = "generation_mix: "
    @test r(mm = bh_fake(generation_nest = :none)) == pre * "it moves the generators' shares of \
        the generation nest, which production = :klems and generation_nest = :none do not build; \
        build with ModelOptions(production = :klems, generation_nest = :technology)"
    @test r(mm = bh_fake(share_shifters = false)) == pre * "it moves the generators' shares of \
        their nests, which share_shifters = false does not build; build with \
        ModelOptions(share_shifters = true)"
    @test r(cells = :all) == pre * "unknown cells :all; pick from :sales, :purchases"
    @test r(region = "Nowhere") == pre * "region \"Nowhere\" is not in this dataset; pick from \
        RegionA, RegionB, RoW"
    ren = [startswith(s, "RegionB:Production of electricity by") && !endswith(s, "coal") ?
           replace(s, "Production of electricity by" => "Grid") : s for s in BH_S]
    @test r(mm = bh_fake(d = bh_data(BH_D; sectors = ren)), region = "RegionB") == pre * "RegionB \
        has one generator, and a mix needs two or more; pick a region with two generators or more"
    @test r(reference = "solar") == pre * "reference = \"solar\"; give :largest, :none or a \
        technology of RegionA, coal, gas, wind"
    @test r(periods = 2) == pre * "periods = 2; give a vector or range of periods"
    @test r(values = [0.2]) == pre * "values = [0.2]; give technology => shares pairs, as a Dict \
        or a vector of pairs"
    @test r(values = ["wind" => 0.2, "wind" => 0.3]) == pre * "values names a technology more \
        than once; name each once"
    @test r(values = ["solar" => 0.1, "coal" => 0.3]) == pre * "values names solar, not a \
        generator of RegionA; name its technologies, coal, gas, wind"
    @test r(values = ["wind" => [0.2, 0.3], "coal" => 0.3]) == pre * "the share of wind is \
        [0.2, 0.3]; give one number, or a vector of one per period (3 periods)"
    @test r(values = ["wind" => [-0.1, 0.2, 0.2], "coal" => 0.3]) == pre * "the share of wind \
        is [-0.1, 0.2, 0.2]; give finite shares of 0 or more"
    @test r(values = Dict("coal" => 0.25, "gas" => 0.5, "wind" => 0.5)) == pre * "values give \
        every technology of RegionA, and they sum to 1.25 in period 2; give shares that sum to \
        one, or leave out the reference's"
    @test r(values = ["wind" => 0.75, "coal" => 0.5]) == pre * "values sum to 1.25 in period 2, \
        which leaves gas a negative share; give shares that sum to one at most"
    @test r(reference = "wind") == pre * "values give no share for gas; give one for every \
        technology but the reference, wind"
    @test r(reference = :none, values = ["wind" => 0.2]) == pre * "values give no share for \
        coal, gas; give one for every technology but one"
    sh = BH_MM.shw
    lone = (; ix = sh.ix, group = collect(eachindex(sh.cell)),
            groups = [(; cells = [k]) for k in eachindex(sh.cell)])
    @test r(mm = bh_fake(shw = lone)) == pre * "the coal generator of RegionA sells into no nest \
        it shares with another input, so no share weight moves it; leave it out as the reference"
end

@testset "a generation mix fitted: RegionA from coal to wind, by their sales" begin
    gm = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = BH_V)
    f = bh_fit("sales, largest reference, linked frame", BaselineSpec(; gm..., uncertainty = :none))
    @test f.status === :converged && f.met && all(f.targets.met)
    @test maximum(abs, f.targets.fitted .- f.targets.value) <= 1e-6 * 0.3
    # the gas reference is left out, so both technologies are identified
    cm = f.identification.combinations
    @test nrow(cm) == 6 && all(>(0.99), cm.share)
    @test isempty(fit_report(f).notes)
    # wind's price rises against the region's output price as its share is pushed up
    wt = fit_report(f).watch
    pr(g) = wt.fitted[startswith.(wt.label, "price of $g ")]
    @test all(diff([1.0; pr(BH_GEN[3])]) .> 0) && all(diff([1.0; pr(BH_GEN[1])]) .< 0)
    @test maximum(abs, wt.start .- 1) < 1e-8
    # the weights' path is balanced on the frame, as a moving phic is
    g = f.growth
    @test f.growth_refusal == "" && g.ok === true && g.balanced && nrow(g.laws) == 0
    for t in 2:4
        sm = share_multipliers(BH_MM, f.dyn, t)
        x = sm[(sm.buyer .== BH_BIG) .& (sm.nest .== :gen), :]
        println("period $t, the gen nest of $BH_BIG at reference prices:")
        show(stdout, x[:, [:input, :share, :weight, :multiplier, :reference_share]]; allrows = true)
        println()
        @test sum(x.reference_share) ≈ 1 rtol = 1e-12
    end
end

const BH_FB = let gm = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = BH_V,
                                       cells = :purchases)
    bh_fit("purchases, largest reference, level metric",
           BaselineSpec(; gm..., uncertainty = :none, frame = :none, metric = :level), BH_NONE)
end

@testset "reference = :none: the common combination noted, unidentified, moving no multiplier" begin
    gm = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = BH_V, cells = :purchases,
                        reference = :none)
    f = bh_fit("purchases, no reference", BaselineSpec(; gm..., uncertainty = :none,
                                                       frame = :none), BH_NONE)
    @test BH_FB.status === :converged && BH_FB.met
    @test f.status === :converged && f.met && all(f.targets.met)
    note = "instruments \"$BH_A coal share\", \"$BH_A gas share\", \"$BH_A wind share\" move \
        every input of the gen nest of $BH_A:g0, $BH_A:g1, $BH_A:g2 and 5 more buyers " *
           "together along 3 combinations, which the share multipliers divide out: no target \
        moves them, and the prior alone sets their common movement"
    @test f.design.notes == [note] && fit_report(f).notes == [note]
    @test occursin("\n  note: $note", sprint(show, MIME"text/plain"(), f))
    cm = f.identification.combinations
    @test nrow(cm) == 9 && count(<(1e-9), cm.share) == 3 && count(>(0.99), cm.share) == 6
    # each unidentified combination is the period's common movement of the three
    for x in cm.loadings[cm.share .< 1e-9]
        X = reshape(x, 3, 3)
        @test maximum(abs, X .- X[:, 1:1]) < 1e-6
    end
    # the multipliers agree with the identified fit's, the raw weights do not
    for t in 2:4
        @test maximum(abs, bh_mult(f.dyn, t) .- bh_mult(BH_FB.dyn, t)) < 1e-9
    end
    sw(x) = share_multipliers(BH_MM, x.dyn, 4).weight
    @test maximum(abs, sw(f) .- sw(BH_FB)) > 1e-2
end

@testset "a mix past the instruments' reach falls short with the fit's own refusal" begin
    v = ["wind" => 0.2 .+ 0.17 .* (1:3) ./ 3, "coal" => 0.3 .- 0.17 .* (1:3) ./ 3]
    gm = generation_mix(BH_MM; region = BH_A, periods = 2:4, values = v)
    t = time()
    m = bh_msg(() -> fit_baseline(BaselineSpec(; gm..., uncertainty = :none, frame = :none,
                                               max_iter = 4), BH_MM, BH_DYN))
    push!(BH_COST, ("coal to 0.13, max_iter = 4: falls short", missing, 4,
                    round(time() - t; digits = 1)))
    @test startswith(m, "fit_baseline falls short: the solver stops :max_iter after 4 of \
        max_iter = 4 Jacobians")
    @test occursin("exact targets missed: ", m) &&
          occursin("\"share of coal in $BH_A's generation, at base prices, period 4\" by ", m)
    @test endswith(m, "; or set on_miss = :report to keep the fit")
end

@testset "a scenario held on a share fit: its own weights times the fitted factors" begin
    f = BH_FB
    _, ins = bh_group(BH_BIG)
    own(i, s, t) = s == BH_BIG && i == ins[1] && t >= 3 ? 1.3 : 1.0
    w = apply_baseline(f, BH_MM, _with(BH_DYN; share_weight = own))
    keys_ = [(i, s) for (i, s) in BH_MM.shw.cell]
    @test all(w.share_weight(BH_S[i], BH_S[s], t) ==
              own(BH_S[i], BH_S[s], t) * f.dyn.share_weight(BH_S[i], BH_S[s], t)
              for t in 1:4 for (i, s) in keys_)
    # the core normalises the product over each nest
    g, _ = bh_group(BH_BIG)
    sm = share_multipliers(BH_MM, w, 4)
    ks = [findfirst(==(k), [k for x in BH_MM.shw.groups for k in x.cells]) for k in g.cells]
    x = sm.weight[ks]
    @test sm.multiplier[ks] ≈ x ./ (sum(g.z0 .* x) / sum(g.z0)) rtol = 1e-14
    r = run_dynamics(deepcopy(BH_MM), w)
    @test nrow(r.agg) == 4 && all(isfinite, r.sectoral.output)
    # a build without share shifters: refused, and named in changes refused by the instrument
    no = bh_fake(share_shifters = false)
    @test bh_msg(() -> apply_baseline(f, no, BH_DYN)) == "scenario baseline: ModelOptions \
        share_shifters differ from the fit's; " * "the fit holds on the model and options it \
        was made on: make the scenario on them, or name the fields the scenario changes on \
        purpose in changes, and expect the targets to drift"
    @test bh_msg(() -> apply_baseline(f, no, BH_DYN; changes = [:share_shifters])) ==
          "instrument \"$BH_A coal share\": share cannot move here: it drives per-cell share \
           weights, which share_shifters = false does not build; build with \
           ModelOptions(share_shifters = true)"
end

@testset "the growth frame takes a share instrument, its indices blind to the weights" begin
    sh = Instrument(driver = :share, input = BH_GEN[3], sector = BH_BIG, profile = :free)
    ph = Instrument(driver = :phil, region = BH_A, across = :common)
    pp = [0.01]
    for fr in (:linked, :fitted, :none)
        d1, d2 = bh_design(sh, ph; frame = fr), bh_design(ph; frame = fr)
        w1, w2 = baseline_dyn(d1, BH_DYN, [0.2, -0.1, 0.3, pp...]), baseline_dyn(d2, BH_DYN, pp)
        @test all(getfield(w1, f)(r, t) == getfield(w2, f)(r, t)
                  for f in (:scale, :scale_pop, :kref) for r in BH_D.regions for t in 1:4)
        @test all(t -> w1.scale_external(t) == w2.scale_external(t), 1:4)
        @test w1.share_weight(BH_GEN[3], BH_BIG, 3) == exp(0.1)
    end
end

const BH_MR = build(BH_D, ModelOptions(; BH_KG..., share_shifters = true, armington = :region,
                                       baseline_scale = true))
const BH_G4 = "$BH_A:g4"

"The note on instruments `who` whose goods pool their origins in one composite."
bh_pool(who...) = "$(length(who) == 1 ? "instrument" : "instruments") \
    $(join(repr.(collect(who)), ", ")) $(length(who) == 1 ? "moves" : "move") goods bought from \
    several origins in one composite under armington = :region: the weights move that composite, \
    its origin split follows its Armington prices"

@testset "armington = :region: a good's origins pool, so the checks count goods" begin
    mm, sh = BH_MR, BH_MR.shw
    @test _bl_pooled(mm) && !_bl_pooled(BH_MM)
    g = only(x for x in sh.groups if BH_S[x.buyer] == BH_G4 && x.nest === :gen)
    ins = [BH_S[sh.cell[k][1]] for k in g.cells]
    @test length(ins) == 9 &&
          sort(sort.(_bl_inputs(mm, g))) == sort([findall(endswith(t), ins) for t in GEN_TECHS])
    j = findfirst(==(BH_G4), BH_S)
    @test _bl_shared(mm, findfirst(==(BH_GEN[1]), BH_S), j) == 3
    ns = nest_shares(mm)
    @test count((ns.buyer .== BH_G4) .& (ns.nest .== :gen)) == 9
    S1(i; kw...) = Instrument(; driver = :share, input = i, sector = BH_G4, kw...)
    dz(x...) = bh_design(x...; mm)
    coal = filter(endswith("coal"), ins)
    # a common factor on every origin of every good moves nothing; on one good's, its composite
    @test bh_msg(() -> dz(S1(ins; across = :common))) == "instrument \"share #1\": its factor " *
        "is common to every input of the gen nest of $BH_G4, and the share multipliers divide \
        each weight by its nest's mean, so it moves nothing; select a subset of the nest's inputs"
    @test dz(S1(coal; across = :common)).notes == [bh_pool("share #1")]
    @test dz(S1(BH_GEN[1])).notes == [bh_pool("share #1")]
    # factors that offset among one good's origins cancel in its composite
    @test bh_msg(() -> dz(S1(coal; across = :mean_zero, weights = :value))) == "instrument \
        \"share #1\": it moves the origins of a good against each other, " *
        "which the regional composite they share pools, so it moves nothing; give the origins \
        of a good one factor, or build with armington = :cell"
    @test dz(S1(coal; label = "e")).notes == [bh_pool("e"), "instrument \"e\" moves the origins \
        of a good against each other along 2 combinations, which the regional composite they " *
        "share pools: no target moves them, and the prior alone sets them"]
    t = ("coal", "gas", "wind")
    @test dz([S1(filter(endswith(x), ins); across = :common, label = x) for x in t]...).notes ==
          [bh_pool(t...), "instruments \"coal\", \"gas\", \"wind\" move every input of the gen \
           nest of $BH_G4 together along one combination, " *
           "which the share multipliers divide \
           out: no target moves it, and the prior alone sets their common movement"]
    # a nest of one good from several origins holds no share to move
    one = bh_fake(; mm, shw = (; ix = sh.ix, cell = sh.cell, group = fill(1, length(sh.cell)),
                                groups = [(; cells = g.cells[endswith.(ins, "coal")])]))
    @test bh_msg(() -> bh_design(S1(BH_GEN[1]); mm = one)) == "instrument \"share #1\": \
        share is inert on $(BH_GEN[1]), $BH_G4, which has the only good of its nest in the \
        benchmark; drop it from the selection"
end

@testset "armington = :region: generation_mix by purchases, and :sales refused" begin
    r(c) = generation_mix(BH_MR; region = BH_A, periods = 2:4, values = BH_V, cells = c)
    @test bh_msg(() -> r(:sales)) == "generation_mix: cells = :sales moves the coal generator of \
        RegionA against its good's other origins, " *
        "which armington = :region pools in one composite split by its prices; set \
        cells = :purchases, or build with armington = :cell"
    gm = r(:purchases)
    sp = BaselineSpec(; gm..., uncertainty = :none, frame = :none)
    f = bh_fit("purchases on armington = :region", sp, BH_NONE; mm = BH_MR)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test all(>(0.99), f.identification.combinations.share)
    @test fit_report(f).notes == [bh_pool("$BH_A coal share", "$BH_A wind share")]
end

"RegionA's coal falling and wind rising by s from the benchmark over periods 2 to 4."
bh_mix(s) = ["wind" => 0.2 .+ s .* (1:3) ./ 3, "coal" => 0.3 .- s .* (1:3) ./ 3]

@testset "armington = :region: the :purchases mix far from the benchmark, to its reach" begin
    gm = generation_mix(BH_MR; region = BH_A, periods = 2:4, values = bh_mix(0.07),
                        cells = :purchases)
    sp = BaselineSpec(; gm..., uncertainty = :none, frame = :none)
    f = bh_fit("purchases on armington = :region, coal to 0.23", sp, BH_NONE; mm = BH_MR)
    @test f.status === :converged && f.met && all(f.targets.met)
    # measured: every combination above 1 - 1e-9
    @test all(>(0.99), f.identification.combinations.share)
    wt = fit_report(f).watch
    pr(g) = wt.fitted[startswith.(wt.label, "price of $g ")]
    @test all(diff([1.0; pr(BH_GEN[3])]) .> 0) && all(diff([1.0; pr(BH_GEN[1])]) .< 0)
    # the reach: with RegionA's buyers buying no coal, its sales elsewhere leave it 0.2179
    coal, buy = filter(endswith("by coal"), BH_S), BH_S[sectors_in(BH_D, 1)]
    sw = (i, s, t) -> t >= 2 && i in coal && s in buy ? 0.0 : 1.0
    r = run_dynamics(deepcopy(BH_MR), _with(BH_DYN; share_weight = sw))
    lo = readout_values(gm.targets[1].readout, r, BH_MR, BH_DYN)
    println("coal's floor in $BH_A's generation under :purchases on :region: ", lo[2:4])
    @test 0.21 < lo[4] < 0.3 - 0.07
    # a path to 0.20 lies past it, and the fit falls short
    gx = generation_mix(BH_MR; region = BH_A, periods = 2:4, values = bh_mix(0.1),
                        cells = :purchases)
    t = time()
    m = bh_msg(() -> fit_baseline(BaselineSpec(; gx..., uncertainty = :none, frame = :none,
                                               max_iter = 4), BH_MR, BH_DYN))
    push!(BH_COST, ("purchases on :region, coal to 0.20, max_iter = 4: falls short", missing, 4,
                    round(time() - t; digits = 1)))
    @test startswith(m, "fit_baseline falls short: ") && occursin("exact targets missed: ", m) &&
          occursin("\"share of coal in $BH_A's generation, at base prices, period 4\" by ", m)
end

# small_generation with each buyer's generators bought in its own region alone
const BH_DL = load_data(datadir("small_generation_local"))
const BH_ML = build(BH_DL, ModelOptions(; BH_KG..., share_shifters = true, armington = :region,
                                       baseline_scale = true))

@testset "armington = :region on single-origin generators: generation_mix by sales" begin
    mm, S = BH_ML, BH_DL.sectors
    gen = findall(s -> occursin("Production of electricity by", s), S)
    @test _bl_pooled(mm) && BH_DL.sectors == BH_S
    # no generator's cell pools origins; another good's do
    cells = [(S[i], S[j]) for (i, j) in mm.shw.cell]
    @test !any(k -> _bl_pooled_cell(mm, :share_weight, k), filter(k -> k[1] in S[gen], cells))
    @test any(k -> _bl_pooled_cell(mm, :share_weight, k), cells)
    gm = generation_mix(mm; region = BH_A, periods = 2:4, values = BH_V)
    c = gm.instruments[1]
    @test c.input == BH_GEN[1] && all(startswith("$BH_A:"), c.sector)
    f = bh_fit("sales on single-origin generators, armington = :region",
               BaselineSpec(; gm..., uncertainty = :none); mm)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test maximum(abs, f.targets.fitted .- f.targets.value) <= 1e-6 * 0.3
    @test all(>(0.99), f.identification.combinations.share) && isempty(fit_report(f).notes)
    wt = fit_report(f).watch
    pr(g) = wt.fitted[startswith.(wt.label, "price of $g ")]
    @test all(diff([1.0; pr(BH_GEN[3])]) .> 0) && all(diff([1.0; pr(BH_GEN[1])]) .< 0)
end

@testset "extreme and zero share weights reach no floor the bounds frame misses" begin
    dk = load_data(datadir("example_small"))
    kb = build(dk, ModelOptions(production = :klems, share_shifters = true))
    for (mm, b, big, g) in ((BH_MM, BH_G4, BH_GEN[2], BH_GEN[1]),
                            (kb, "RegionA:g1", "RegionA:g4", "RegionA:g4"))
        run(sw) = run_dynamics(deepcopy(mm), dynoff(n_periods = 3, share_weight = sw);
                               bounds = true)
        plain = run((i, s, t) -> 1.0)
        # the plain run's rows: the external account's floor and the empty nests' unit costs
        @test all(v -> v == "ROW" || startswith(v, "ucf("), plain.bounds.variable)
        for w in (1e-6, 0.0)
            for sw in ((i, s, t) -> t >= 2 && s == b && i == big ? w : 1.0,
                       (i, s, t) -> t >= 2 && i == g ? w : 1.0)
                x = run(sw)
                @test nrow(x.agg) == 3 && isequal(x.bounds, plain.bounds)
            end
        end
    end
end

println("baseline_share fits:")
show(stdout, BH_COST; allrows = true)
println()
