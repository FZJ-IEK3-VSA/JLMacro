@isdefined(PAIR_DIMS) || include(joinpath(@__DIR__, "growth_setup.jl"))

# the default group's draw of the triples no two ruled pairs chain
const TRIPLE_SEED, TRIPLE_SAMPLE = 20261219, 30

"The polish triple `ns` needs, where its departures are the solver's tolerance only."
function triple_polish(ns)
    # foreign stocks 1.6e-9 to 1.7e-8 unpolished against 1e-9
    bal = !isempty(ns ∩ Set(["balanced ty", "balanced lump_sum"]))
    acc = "corporate accounts" in ns && bal
    # one national rental: foreign stocks 1.7e-8 at 1e-7 and at 3e-8 by the last bits; 3e-13 here
    acc && !isempty(ns ∩ Set(["migration flow", "migration flow per head",
                              "capital_market national"])) &&
        return CHECK_GROWTH_DEFAULTS.stock_tol
    # an LES good at 4e-14 of its buyer's spending holds its price to 1.4e-4 at 1e-7, 3e-10 here
    acc && "les scale" in ns && return 3e-8
    ns ⊇ Set(["labour full_employment", "balanced ty"]) && !isempty(ns ∩ PAIR_HOUSEHOLD_RULES) ||
        acc || ns == Set(["labour fixed_real_wage", "les scale", "balanced ty"]) ||
        ns ⊇ Set(["frx regional", "capital_market national"]) || return nothing
    return 1e-7
end
# a polish that stalls keeps the lower residual of its point and the first, which the check reads
const TRIPLE_POLISH_KEPT =
    r"^period \d+: a solve polished at polish_tol = [\d.e-]+ ends SLOW_PROGRESS(, so its first solution is kept, here and wherever [^;]+| at a residual of \S+ under its first solution's \S+ so the polished point is kept); raise polish_tol$"

const SCALED_ACCOUNTS = Dict{Tuple{Bool,Float64},Any}()
# the cells under the solver's resolution a scaled table moves into its production tax
const TRIPLE_MOVED =
    r"^factor income below the solver's resolution \(factor_market_floor = [\d.e-]+\) is moved into its sector's production tax: .+; to keep them, load with a scale below [\d.]+$"
"The accounts table, rescaled where polish `pt` lies under its rounding floor on a T-period run."
function triple_accounts(les, pt, T)
    d, g = accounts_data(les), CHECK_GROWTH_DEFAULTS
    # residuals floor at up to 4 eps of the largest value: a polish under it ends by the last bits
    x = maximum(_largest(d)) * (g.n * g.a)^(T - 1)
    (isnan(pt) || pt >= _round_floor(x)) && return d
    s = _clearing_scale(d.scale, x, pt, 10.0)
    return get!(SCALED_ACCOUNTS, (les, s)) do
        test_warns(() -> load_data(datadir("example_big"); les, consumption_prices = :basic,
                                   profit_income = :accounts, scale = s),
                   r"^profit_income = :accounts: no usable sector accounts for RoW;",
                   (les ? (LES_UNMATCHED,) : ())...; allow = (LOAD_NOTES..., TRIPLE_MOVED))
    end
end

# the scarred rule's raw cut under a pegged index, which each region's lever spends
const TRIPLE_REFUSED = Dict(Set(["rule scarred", "scale_lags raw", "frx regional"]) => Regex(
    "^scale_lags = :raw has the scarred rule read last period's income unscaled, so it cuts " *
    "consumption by the index's growth; the fixed real exchange rate holds the prices that " *
    "cut would lower, so each region's foreign-savings lever draws in saving its household " *
    "or investor spends, and demand departs from its trend above it, not on the lag's side; " *
    "set scale_lags = :adjusted, closure = :return_to_base or :frozen, or external balance = " *
    ":fixed_savings\$"),
    # fixed wages, one rental: the levers' split is free; no external flow, no national lever
    (Set(["labour $w", x, "capital_market national"]) => Regex(
     "^with a fixed wage in RegionA, RegionB and one national rental under capital_market = " *
     ":national, those regions price their goods at unit cost wherever demand falls, so the " *
     "price-index pegs of their foreign-savings levers have nothing to steer and the split of " *
     "foreign saving between them is undetermined; set capital_market = :regional \\(or " *
     ":sectoral, :cet\\), " * (x == "ffs regional" ? "a wage curve \\(a positive beta\\) in " *
     "one of them, or external scope = :auto to fix foreign saving nationally\$" :
     "or a wage curve \\(a positive beta\\) in one of them\$"))
     for w in ("fixed_nominal_wage", "fixed_real_wage"), x in ("ffs regional", "frx regional"))...)

# the continuation carries RegionA's income to zero short of the step, the lever taking it
const TRIPLE_NO_INCOME = (
    r"^period \d+: the parameter continuation reached 0\.\d+ of the step from the last solved period$",
    Regex("^period \\d+: the consuming household of RegionA has no income left to spend: along " *
          "the parameter continuation from period \\d+ its income falls to [\\d.e+]+ at " *
          "0\\.\\d+ of the step, on a line that reaches zero at 0\\.\\d+; in period \\d+, the " *
          "last accepted, .+; the per-region foreign-savings lever takes [\\d.e+]+, [\\d.]+ " *
          "times its consumption budget of [\\d.e+]+, to hold its price index; a smaller " *
          "shock avoids it(; .+)?; trajectory truncated at period \\d+\$"))

# the triples with no balanced path, whose runs stop as the package's notice says
const TRIPLE_FAILS = Dict(Set(["trade mrio", "carbon tax", "frx regional"]) =>
                              PAIR_FAILS[Set(["carbon tax", "ffs regional"])],
                          (Set(["balanced payroll", "frx regional", dt]) => TRIPLE_NO_INCOME
                           for dt in PAIR_DTS)...)

"Pairs of level names a triple may not hold: those the package refuses, or runs to a stop."
const TRIPLE_BARRED = union(keys(PAIR_REFUSED), keys(PAIR_FAILS))

"Whether the pair of levels a, b carries a rule: a refusal, a stop, a note, a raw lag's law."
function triple_ruled(a, b)
    p = Set([a[1], b[1]])
    p in TRIPLE_BARRED || p in keys(PAIR_NOTES) || p in PAIR_LES_DEMAND ||
        any(k -> first(k) == p, keys(PAIR_POLISH)) ||
        p == Set(["capital_accum", "carbon tax"]) ||
        a[1] == "scale_lags raw" && b[5] || b[1] == "scale_lags raw" && a[5]
end

"Triples of levels of distinct dims, none barred: those two of whose pairs carry a rule, the rest."
function level_triples(dims)
    lv = [(i, x) for (i, d) in enumerate(dims) for x in d]
    chained, other = Tuple[], Tuple[]
    for i in eachindex(lv), j in (i + 1):length(lv), k in (j + 1):length(lv)
        allunique(first.((lv[i], lv[j], lv[k]))) || continue
        t = (lv[i][2], lv[j][2], lv[k][2])
        ps = ((t[1], t[2]), (t[1], t[3]), (t[2], t[3]))
        any(p -> Set([p[1][1], p[2][1]]) in TRIPLE_BARRED, ps) && continue
        push!(count(p -> triple_ruled(p...), ps) >= 2 ? chained : other, t)
    end
    return chained, other
end

"A seeded sample of `k` of `pool`, drawn as sample_pairs draws."
function triple_sample(pool, k, seed)
    pool, x = copy(pool), UInt64(seed)
    next() = (x = x * 0x5851f42d4c957f2d + 0x14057b7ef767814f; Int(x >> 33))
    return [popat!(pool, next() % length(pool) + 1) for _ in 1:min(k, length(pool))]
end

const TRIPLES_CHAINED, TRIPLES_OTHER = level_triples(PAIR_DIMS)
# those of the rest whose full run met a polish, a note a third level takes away, or a stop
const TRIPLE_MET = Set(Set(t) for t in (
    ("rule return_to_base", "labour full_employment", "balanced ty"),
    ("rule scarred", "labour full_employment", "balanced ty"),
    ("rule frozen", "labour full_employment", "balanced ty"),
    ("labour nominal_wage_curve", "balanced ty", "corporate accounts"),
    ("labour phillips_real", "balanced ty", "corporate accounts"),
    ("investment keynesian", "balanced ty", "corporate accounts"),
    ("investment keynesian", "balanced lump_sum", "corporate accounts"),
    ("investment returns", "balanced lump_sum", "corporate accounts"),
    ("balanced ty", "migration flow", "corporate accounts"),
    ("balanced ty", "migration flow per head", "corporate accounts"),
    ("labour fixed_real_wage", "les scale", "balanced ty"),
    ("les scale", "balanced ty", "capital_market national"),
    ("les scale", "balanced lump_sum", "capital_market national"),
    ("les scale", "balanced ty", "corporate accounts"),
    ("les scale", "balanced lump_sum", "corporate accounts"),
    ("trade mrio", "carbon tax", "frx regional"),
    ("balanced lump_sum", "carbon tax", "debt_target holding"),
    ("balanced payroll", "carbon tax", "debt_target"),
    ("labour fixed_nominal_wage", "capital_accum", "carbon tax"),
    ("labour nominal_wage_curve", "capital_accum", "debt_target holding")))
const TRIPLES_MET = filter(t -> Set(first.(t)) in TRIPLE_MET, TRIPLES_OTHER)
const TRIPLES = [[(t, a) for t in TRIPLES_CHAINED for a in (:off, :require)];
                 [(t, :off) for t in TRIPLES_MET];
                 [(t, :off) for t in triple_sample(setdiff(TRIPLES_OTHER, TRIPLES_MET),
                                                   TRIPLE_SAMPLE, TRIPLE_SEED)]]

"Check the levels `ls` under `anchor` against the rules their pairs compose."
function check_triple(@nospecialize(ls); T = 4, anchor = :off)
    prs = [Set([a[1], b[1]]) for (i, a) in enumerate(ls) for b in ls[(i + 1):end]]
    law = Set{Symbol}(x[4] for x in ls if x[4] !== nothing)
    any(x -> x[1] == "scale_lags raw", ls) && any(x -> x[5], ls) && push!(law, :scale_lags)
    les = any(x -> haskey(x[2], :les), ls)
    acc = any(x -> length(x) > 5 && x[6] === :accounts, ls)
    pt = Float64(something(triple_polish(Set(first.(ls))),
                           (get(PAIR_POLISH, (p, anchor), nothing) for p in prs)..., NaN))
    d = acc ? triple_accounts(les, pt, T) : les ? DSL : DS
    dk(x) = x[3] isa Function ? x[3](d) : x[3]
    # what `go` captures has one type whatever the triple, so it compiles once
    lv = Any[ls...]
    go() = cg(d, merge((x[2] for x in lv)...),
              merge((; anchor), (dk(x) for x in lv)...,
                    isnan(pt) ? (;) : (polish_tol = pt,)); T, ratios = false)
    notes = unique([(acc ? CORP : ())..., (v for p in prs for v in get(PAIR_NOTES, p, ()))...])
    # a third level that balances on another instrument leaves the :ty scale nothing to invert
    get(merge((x[2] for x in ls)...), :fiscal_instrument, :ty) === :ty ||
        filter!(!=(PAIR_NEG_SCALE), notes)
    rx = get(TRIPLE_REFUSED, Set(first.(ls)), nothing)
    rx === nothing || return test_warns(() -> (@test_throws rx go()); allow = AUTO_EMISSIONS)
    fails = get(TRIPLE_FAILS, Set(first.(ls)), ())
    c = test_warns(go, notes..., fails...; allow = (AUTO_EMISSIONS..., FUNDS_NOTE,
                                                    TRIPLE_POLISH_KEPT))
    # both runs stop, and the check says so
    isempty(fails) || return @test c.ok === false && all(r -> r.reason == "a run did not \
        complete", eachrow(c.laws)) && any(startswith("the grown run truncates"), c.notes)
    @test Set(c.laws.law) == law
    lw = c.laws[startswith.(c.laws.check, "LES spending over committed"), :]
    any(in(PAIR_LES_DEMAND), prs) && @test nrow(lw) == 2 && all(isequal(true), lw.verified)
    @test c.ok === true && c.laws_verified !== false
    return c
end
