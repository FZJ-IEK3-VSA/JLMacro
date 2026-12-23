@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the structural preset: each block alone and all together, each shares_by; instrument groups
const BP_D = load_data(datadir("example_small"))
const BP_A, BP_B = BP_D.regions[1], BP_D.regions[2]
const BP_OPTS = ModelOptions(baseline_scale = true, demand_shifters = true, share_shifters = true,
                             emission_factors = true)
const BP_MM = build(BP_D, BP_OPTS)
const BP_DYN = dynoff(n_periods = 4, sector_accounts = true)
const BP_P = 2:4
const BP_GDP = [BP_A => 1.0, BP_B => 1.0]
const BP_SH = ["RegionA:g2" => 0.1, ["RegionA:g3", "RegionA:g5"] => 0.2, "RegionB:g1" => 0.05]
const BP_INT = ["RegionA:g3" => 0.1, "RegionB:g2" => 0.1, BP_A => 0.1]
const BP_COST = DataFrame(case = String[], parameters = Int[], rows = Int[], runs = Int[],
                          jacobians = Int[], seconds = Float64[], miss_sd = Float64[],
                          share = Float64[], growth = Any[])

"The refusal message of f, or nothing."
bp_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A parameter's generating value by its instrument: growth, contrasts, mixes, factors."
bp_true(n) = startswith(n, "growth") ? 0.015 :
             startswith(n, "share contrasts") ? (occursin("contrast 1", n) ? 0.02 : -0.015) :
             startswith(n, "taste") || startswith(n, "use") ? 0.04 : -0.03

"`sp` with its targets read from a run of its design at the generating parameters."
function bp_targets(sp; mm = BP_MM, dyn = BP_DYN)
    ds = baseline_design(sp, mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, bp_true.(ds.names))),
                      mm, dyn)
    k = length(first(sp.targets).periods)
    tg = [Target(readout = t.readout, periods = t.periods, values = y[(i - 1) * k .+ (1:k)],
                 sd = t.sd, sd_kind = t.sd_kind, label = t.label)
          for (i, t) in enumerate(sp.targets)]
    return _bs_spec(sp; targets = tg)
end

"The fit of a preset spec, its cost, worst miss, identification and growth tabled under `name`."
function bp_fit(name, sp; mm = BP_MM, dyn = BP_DYN)
    t = time()
    f = fit_baseline(bp_targets(sp; mm, dyn), mm, dyn)
    g = f.growth === nothing ? f.growth_refusal : f.growth.ok
    push!(BP_COST, (name, length(f.p), nrow(f.targets), f.evaluations, f.iterations,
                    round(time() - t; digits = 1), maximum(abs, f.targets.miss_sd),
                    minimum(f.identification.combinations.share), g))
    return f
end

"Whether a design note says a combination is left to the prior, or a composite pools it."
bp_redundant(n) = occursin("the prior alone sets", n) || occursin("one composite", n)

"A preset fit checked: converged, every soft row in its band, identified, reported."
function bp_accept(f)
    @test f.status === :converged && f.met
    # the module's rule for a soft row: met where the miss is within its sd
    @test all(f.targets.met) && maximum(abs, f.targets.miss_sd) <= 1
    @test !any(f.targets.exact) && all(f.targets.sd .== 1e-3 .* abs.(f.targets.value))
    # no free combination: the targets set every one
    @test all(>(0.99), f.identification.combinations.share)
    @test !any(bp_redundant, f.design.notes)
    @test f.design.spec.engine === :joint
    @test fit_report(f) isa NamedTuple
    @test f.growth !== nothing && f.growth.ok === true
end

@testset "instrument groups: one path per group, the groups' weighted mean zero" begin
    S = [BP_D.sectors[j] for j in sectors_in(BP_D, 1)]
    tg = [Target(readout = readout(:regional, :gdp; region = BP_A), periods = 2:4, values = 1.0)]
    des(ins) = baseline_design(BaselineSpec(instruments = [ins], targets = tg, frame = :none,
                                            uncertainty = :none), BP_MM, BP_DYN)
    gs = [S[1:2], [S[3]], S[4:6]]
    b = des(Instrument(driver = :phil, region = BP_A, across = :mean_zero, weights = :value,
                       groups = gs, profile = :free))
    blk = b.blocks[1]
    @test blk.n == 3 && blk.gof == [1, 1, 2, 3, 3, 3] && blk.rep == [1, 3, 4]
    @test length(b.names) == 6 && endswith(b.enames[1], "RegionA:g0 and 1 more, periods 2-2")
    # the labour-weighted mean of the log factors is zero over the region's sectors
    p = [0.03, -0.02, 0.01, 0.04, -0.01, 0.02]
    lv = baseline_levels(b, BP_DYN, p)
    w = BP_D.l0[sectors_in(BP_D, 1)]
    for t in 2:4
        x = [lv.log_factor[(lv.key .== [(s,)]) .& (lv.period .== t)][1] for s in S]
        @test abs(sum(w .* x)) <= 1e-14 * sum(w .* abs.(x))
        @test x[1] == x[2] && x[4] == x[5] == x[6] && x[1] != x[3]
    end
    @test run_dynamics(deepcopy(BP_MM), baseline_dyn(b, BP_DYN, zeros(6))).regional ==
          run_dynamics(deepcopy(BP_MM), as_baseline(BP_DYN)).regional
    # under :each a group is one key of the paths and the prior
    e = des(Instrument(driver = :phil, region = BP_A, groups = gs, prior_sd = [1.0, 2.0, 3.0]))
    @test length(e.names) == 3 && e.esd == [1.0, 2.0, 3.0]
    lv = baseline_levels(e, BP_DYN, [0.01, 0.02, 0.03])
    @test lv.log_factor[(lv.key .== [(S[5],)]) .& (lv.period .== 4)] == [0.09]
    pre = "instrument \"phil #1\": "
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, across = :common,
                                      groups = gs))) == pre * "groups give each group a path of \
        its own, and across = :common gives every key one; drop groups, or set across = :each \
        or :mean_zero"
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, groups = [S, ["Nowhere"]]))) ==
          pre * "groups name Nowhere, which is not a key it moves; name its keys only"
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, groups = [S, S[1:1]]))) ==
          pre * "groups name $(S[1]) twice; put each key in one group"
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, groups = [S[1:5]]))) ==
          pre * "groups leave out $(S[6]); put every key it moves in a group"
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, groups = [S, 1]))) ==
          pre * "groups = $(repr([S, 1])); give a vector of groups, each a key or a vector of \
          keys, a key a name or a tuple of names"
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, across = :mean_zero,
                                      groups = [S]))) == pre * "across = :mean_zero holds the \
        groups' weighted mean at zero, and one group has none to offset; select two groups or \
        more, or set across = :each"
    @test bp_msg(() -> des(Instrument(driver = :phil, region = BP_A, groups = gs,
                                      prior_sd = [1.0, 2.0]))) == pre * "prior_sd is [1.0, 2.0]; \
        give one number, or a vector of one per group (3 groups)"
end

@testset "the blocks as instruments, targets and watch" begin
    sp = structural(BP_MM, BP_DYN; periods = BP_P, gdp = BP_GDP, shares = BP_SH,
                    intensity = BP_INT, breaks = [3], uncertainty = :none)
    @test sp isa BaselineSpec && sp.engine === :joint && sp.uncertainty === :none
    lab = [i.label for i in sp.instruments]
    @test lab == ["growth RegionA", "growth RegionB", "share contrasts RegionA",
                  "share contrasts RegionB", "intensity", "household intensity"]
    @test all(i -> i.profile === :piecewise && i.breaks == [3] && i.periods == 2:4,
              sp.instruments)
    c = sp.instruments[3]
    @test c.driver === :phil && c.across === :mean_zero && c.weights === :value
    @test c.groups == [["RegionA:g2"], ["RegionA:g3", "RegionA:g5"],
                       ["RegionA:g0", "RegionA:g1", "RegionA:g4"]]
    @test all(t -> t.sd == 1e-3 && t.sd_kind === :relative && t.periods == [2, 3, 4], sp.targets)
    @test [t.label for t in sp.targets] == ["product of RegionA", "product of RegionB",
        "share of RegionA:g2 in RegionA's value added",
        "share of RegionA:g3 + RegionA:g5 in RegionA's value added",
        "share of RegionB:g1 in RegionB's value added", "intensity of RegionA:g3",
        "intensity of RegionB:g2", "household intensity of RegionA"]
    @test [w.readout.label for w in sp.watch] == [["unemployment, $r" for r in (BP_A, BP_B)];
        ["consumer_price, $r" for r in (BP_A, BP_B)]; ["labour share, $r" for r in (BP_A, BP_B)]]
    # options per block, and every other keyword the spec's
    s2 = structural(BP_MM, BP_DYN; periods = [4], gdp = BP_GDP, sd = (gdp = 0.01,),
                    prior_sd = (gdp = 0.05,), frame = :fitted, watch = Watch[])
    @test s2.targets[1].sd == 0.01 && s2.instruments[1].prior_sd == 0.05 &&
          s2.instruments[1].profile === :trend && s2.frame === :fitted && isempty(s2.watch)
    # :taste and :use: one instrument per path, its goods moving as one
    t = structural(BP_MM, BP_DYN; periods = BP_P, shares = BP_SH, shares_by = :taste)
    @test [(i.driver, i.input, i.region, i.across) for i in t.instruments] ==
          [(:taste, ["RegionA:g2"], BP_A, :common),
           (:taste, ["RegionA:g3", "RegionA:g5"], BP_A, :common),
           (:taste, ["RegionB:g1"], BP_B, :common)]
    u = structural(BP_MM, BP_DYN; periods = BP_P, shares = BP_SH, shares_by = :use)
    @test all(i -> i.driver === :use && i.region === :all, u.instruments)
    g = structural(BP_MM, BP_DYN; periods = BP_P, shares = BP_SH, share_of = :gross_output)
    @test g.targets[1].readout.parts[1].column === :gross_output
    # the labour share watched is the growth check's
    f = run_dynamics(deepcopy(BP_MM), BP_DYN)
    @test readout_values(sp.watch[5].readout, f, BP_MM, BP_DYN) ≈
          fill(BP_D.l0[sectors_in(BP_D, 1)] |> sum, 4) ./
          f.regional.gdp_nominal[f.regional.region .== BP_A] rtol = 1e-6
end

@testset "refusals name the fix" begin
    st(; mm = BP_MM, dyn = BP_DYN, kw...) = bp_msg(() -> structural(mm, dyn; periods = BP_P, kw...))
    P = "structural: "
    @test st() == P * "no block given; give gdp, shares or intensity"
    @test st(gdp = BP_GDP, bogus = 1) == P * "unknown keyword bogus; give the blocks, their \
        options or a field of BaselineSpec"
    @test st(gdp = BP_GDP, targets = Target[]) == P * "targets come from the blocks; add more to \
        the returned spec's targets"
    @test bp_msg(() -> structural(BP_MM, BP_DYN; periods = 2:5, gdp = BP_GDP)) == P * "periods \
        2:5 lie outside the horizon 2:4, the periods a driver moves in; give periods from 2 to \
        n_periods = 4"
    @test bp_msg(() -> structural(BP_MM, BP_DYN; periods = 1:3, gdp = BP_GDP)) == P * "periods \
        1:3 lie outside the horizon 2:4, the periods a driver moves in; give periods from 2 to \
        n_periods = 4"
    @test st(gdp = [BP_A => [1.0, 2.0]]) == P * "gdp of \"RegionA\": the path is [1.0, 2.0]; \
        give one number, or a vector of one per period (3 periods)"
    @test st(gdp = ["Nowhere" => 1.0]) == P * "gdp: region \"Nowhere\" is not in this dataset; \
        pick from RegionA, RegionB, RoW"
    @test st(shares = ["RegionA:gx" => 0.1]) == P * "shares: sector \"RegionA:gx\" is not in \
        this dataset; name it as in mm.d.sectors"
    @test st(intensity = ["Nowhere" => 0.1]) == P * "intensity names \"Nowhere\", neither a \
        sector nor a region of this dataset; name a sector for its emissions over output, or a \
        region for its household's over consumption"
    every = ["RegionA:g$i" => 0.1 for i in 0:5]
    @test st(shares = every) == P * "shares give a path for every sector of RegionA, and the \
        shares of a region's sectors sum to one, so one path is one too many; leave a sector or \
        a list out"
    @test st(shares = every, shares_by = :taste) == st(shares = every)
    @test st(shares = [["RegionA:g1", "RegionB:g1"] => 0.1]) == P * "shares of \
        [\"RegionA:g1\", \"RegionB:g1\"] names sectors of RegionA and RegionB; a share is of one \
        region's product, so name sectors of one region"
    @test st(shares = ["RegionA:g1" => 0.1, ["RegionA:g1", "RegionA:g2"] => 0.2]) == P * "shares \
        name RegionA:g1 in two paths; give each sector one path"
    # a block the build or the options cannot serve
    plain = build(BP_D, ModelOptions(baseline_scale = true))
    @test st(shares = BP_SH, dyn = dynoff(n_periods = 4)) == P * "shares read the sectors' \
        value_added, a sector-account column; set sector_accounts = true"
    @test st(shares = BP_SH, dyn = _with(BP_DYN; gdp_index = :chained)) == P * "shares sum the \
        sectors' value_added, and chain-linked volumes do not add; set gdp_index = :fixed_base"
    @test st(shares = BP_SH, shares_by = :taste, mm = plain) == P * "shares_by = :taste moves \
        household preferences, which demand_shifters = false does not build; build with \
        ModelOptions(demand_shifters = true)"
    @test st(shares = BP_SH, shares_by = :use, mm = plain) == P * "shares_by = :use moves every \
        user's mix, which needs share_shifters and demand_shifters; build with \
        ModelOptions(share_shifters = true, demand_shifters = true)"
    @test st(intensity = BP_INT, mm = plain) == P * "intensity moves emission factors, which \
        emission_factors = false does not build; build with ModelOptions(emission_factors = \
        true)"
    @test st(gdp = BP_GDP, shares_by = :mix) == P * "unknown shares_by :mix; pick from \
        :contrast, :taste, :use"
    @test st(gdp = BP_GDP, share_of = :output) == P * "unknown share_of :output; pick from \
        :value_added, :gross_output"
    @test st(gdp = BP_GDP, breaks = [2]) == P * "breaks [2] must increase strictly within 3:4, \
        the window's periods after its first; give each break once, in order"
    @test st(gdp = BP_GDP, sd = (gdp = -1.0,)) == P * "sd = (gdp = -1.0,); give a positive \
        number, or one per block as (gdp = , shares = , intensity = )"
    @test st(gdp = BP_GDP, prior_sd = (growth = 1.0,)) == P * "prior_sd names growth, no block; \
        name gdp, shares or intensity"
    @test st(gdp = BP_A => 1.0) == P * "gdp = \"RegionA\" => 1.0; give key => path pairs, as a \
        Dict or a vector of pairs"
    @test st(gdp = [BP_A => 1.0, BP_A => 2.0]) == P * "gdp names a key more than once; name each \
        once"
    clean = findfirst(==(0), BP_D.co2)
    clean === nothing || @test st(intensity = [BP_D.sectors[clean] => 0.1]) == P * "intensity of \
        $(BP_D.sectors[clean]): it emits nothing in the benchmark, which an emission factor \
        scales; drop it"
end

"A preset spec on the small table with `blocks` and options `kw`."
bp_spec(blocks; kw...) = structural(BP_MM, BP_DYN; periods = BP_P, blocks..., kw...)

const BP_CASES = [
    ("gdp", (gdp = BP_GDP,), (;)),
    ("intensity", (intensity = BP_INT,), (;)),
    ((("shares, $b", (shares = BP_SH,), (shares_by = b,)) for b in (:contrast, :taste, :use))...),
    ((("all, $b", (gdp = BP_GDP, shares = BP_SH, intensity = BP_INT), (shares_by = b,))
      for b in (:contrast, :taste, :use))...)]

@testset "a preset fit: $name" for (name, blocks, kw) in BP_CASES
    f = bp_fit(name, bp_spec(blocks; kw...))
    bp_accept(f)
    # the contrasts leave each region's labour-weighted log productivity to the growth path
    if haskey(blocks, :shares) && get(kw, :shares_by, :contrast) === :contrast
        for (ri, r) in enumerate((BP_A, BP_B))
            J = sectors_in(BP_D, ri)
            w = BP_D.l0[J]
            lf = [log(f.dyn.phil(BP_D.sectors[j], 4)) for j in J]
            k = findfirst(startswith("growth $r"), f.design.names)
            g = k === nothing ? 0.0 : 3 * f.p[k]
            @test abs(sum(w .* lf) / sum(w) - g) <= 1e-12
            @test maximum(lf) - minimum(lf) > 1e-3
        end
    end
end

show(stdout, BP_COST; allrows = true, summary = false, eltypes = false)
println()
