@isdefined(GROWTH_CELLS) || include(joinpath(@__DIR__, "growth_setup.jl"))

# the whole one-at-a-time matrix on example_big, LES on its LES load
const GROWTH_CELLS_BIG = growth_cells(DB, DBL)
const BIG_CHAINED = "sector accounts chained"
# every cell and pair with the anchor pinned, and with the default that activates it
const BIG_ANCHORS = (:off, :require)

"Test a run's anchor scale: one where none is built, else at one, off or on, to the solve."
function big_anchor(mm, res, anchor)
    a = res.status.anchor_scale
    haskey(MPSGE.object_dict(mm.m), :ANCW) || return @test all(==(1), a)
    on = value(mm.m[:ANCW]) == 1
    anchor === :off && @test !on
    @test maximum(abs, a .- 1) <= (on ? 2e-13 : 5e-14)
    return on
end

"`balanced` on a twin-read cell, its anchor scale held to the twin's."
function big_twin(name, mm, dy, ix)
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

@testset "extensive growth on example_big: $name, anchor $anchor" for (name, d, mo, dk, kind) in
        filter(c -> c[1] != BIG_CHAINED, GROWTH_CELLS_BIG), anchor in BIG_ANCHORS
    mm, dy, ix = cell_run(d, mo, (; dk..., anchor), kind, G)
    ref = kind in (:ref, :refacc)
    n = "big $name $anchor"
    # a twin-read policy may move the level the active anchor holds
    res = ref && anchor === :require ? big_twin(n, mm, dy, ix) : balanced(n, mm, dy, ix; ref)
    ref && anchor === :require || big_anchor(mm, res, anchor)
end

# RegionC's refinery has a negative benchmark value added, so its chain link is undefined
const BIG_UNCHAINED = "RegionC:Coke oven and petroleum refinery"
const BIG_UNCHAINED_NOTE = Regex("^period 2: the sector accounts of $BIG_UNCHAINED were not " *
    "positive at last period's own prices, so their volumes " *
    "are NaN from here on; use gdp_index = :fixed_base\$")

@testset "example_big chained accounts: NaN on the undefined link, balanced elsewhere: $anchor" for
        anchor in BIG_ANCHORS
    (_, d, mo, dk, kind) = only(c for c in GROWTH_CELLS_BIG if c[1] == BIG_CHAINED)
    mm, dy, ix = cell_run(d, mo, (; dk..., anchor), kind, G)
    j = findfirst(==(BIG_UNCHAINED), d.sectors)
    @test d.x0[j] - sum(d.Z0[:, j]) - d.imp0[j] < 0
    res = test_warns(() -> run_dynamics(mm, dy), BIG_UNCHAINED_NOTE)
    @test all(==("LOCALLY_SOLVED"), res.status.status)
    big_anchor(mm, res, anchor)
    sf = res.sectoral
    un = sf.sector .== BIG_UNCHAINED
    # NaN on that sector's chained value added from period two, and nowhere else in any frame
    @test all(isnan, sf.value_added[un .& (sf.period .>= 2)])
    @test count(isnan, sf.value_added) == dy.n_periods - 1
    @test !any(isnan, sf[un, :gross_output]) && sf.value_added[un .& (sf.period .== 1)][1] < 0
    @test all(!any(x -> x isa Real && isnan(x), df[!, c]) for (fr, df) in pairs(res)
              if fr !== :status && fr !== :sectoral for c in names(df))
    # the regions and the world chain from their own summed values, so they stay balanced
    w = growth_deviations(merge(res, (sectoral = sf[.!un, :],)), ix, mm, dy)
    @test isempty(growth_off_path(w))
    wu = growth_deviations((sectoral = select(sf[un, :], Not(:value_added)),), ix, mm, dy)
    @test isempty(growth_off_path(wu))
end

# every pair of two options' levels in the seeded order, on example_small or the accounts table
const ALL_PAIRS = sample_pairs(PAIR_DIMS, typemax(Int), PAIR_SEED)

# off the anchor, RoW's period-4 funds pass its capital income in both runs of this pair
const BIG_FUNDS_OVER =
    r"^period 4: the funds RoW saves apart \([\d.e+]+\) exceed its owned capital income \([\d.e+]+\), so its other income pays for them; depreciation_fund = :benchmark holds the fund at replacement cost, and :rental scales it with capital income$"
const BIG_PAIR_NOTES = Dict((Set(["capital_accum", "carbon tax"]), :off) => BIG_FUNDS_OVER)

"The (pair, anchor) keys of `notes` whose logs `check_pair` captures or refuses before a note."
function big_hidden(notes)
    corp = [x[1] for dim in PAIR_DIMS for x in dim if length(x) > 5 && x[6] === :accounts]
    own = union(keys(PAIR_NOTES), keys(PAIR_FAILS), keys(PAIR_REFUSED))
    return [k for k in keys(notes) if k[1] in own || any(in(k[1]), corp)]
end
@testset "no note this file requires is captured inside check_pair" begin
    @test isempty(big_hidden(BIG_PAIR_NOTES))
    # a note on a pair check_pair captures, fails, refuses or builds on the accounts is caught
    bad = Dict((Set(p), :off) => BIG_FUNDS_OVER for p in (["carbon tax", "debt_target"],
        ["carbon tax", "ffs regional"], ["public regional", "balanced ty"],
        ["corporate accounts", "rule frozen"], ["rule frozen", "investment keynesian"],
        ["capital_accum", "labour phillips_real"]))
    @test length(big_hidden(bad)) == 5
end

@testset "every pair: $(a[1]) with $(b[1]), anchor $anchor" for (a, b) in ALL_PAIRS,
        anchor in BIG_ANCHORS
    note = get(BIG_PAIR_NOTES, (Set([a[1], b[1]]), anchor), nothing)
    note === nothing ? check_pair(a, b; anchor) :
        test_warns(() -> check_pair(a, b; anchor), note; allow = AUTO_EMISSIONS)
end
