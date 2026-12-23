# Base-year calibration of benchmark quantities from the exported accounts.

using Arrow, DataFrames, LinearAlgebra

"Fixture table and scalar metadata from `datadir`, with or without the `.arrow` suffix."
function read_fixture(datadir::AbstractString)
    path = endswith(datadir, ".arrow") ? datadir : datadir * ".arrow"
    isfile(path) || error("no fixture at $path; the shipped ones are in data/")
    tbl = Arrow.Table(path)
    meta = Arrow.getmetadata(tbl)
    scalars = Dict{String,Float64}(
        String(k) => parse(Float64, v) for (k, v) in something(meta, Dict{String,String}()))
    return DataFrame(tbl), scalars
end

# each final-use column's prefix and its purchases from outside the system
const FINAL_USE_IMPORTS = (households = "cons", government = "gov", investment = "inv",
                           inventories = "invnt")

"Exports below their outside buyers' purchases: refused, or re-imports put on the users' imports."
function _export_cells!(sd, scalars, sectors, regions, region_of, mode, user)
    n = length(sectors)
    outs = [c[6:end] for c in names(sd) if startswith(c, "cons_") && !(c[6:end] in regions)]
    cell(c, i) = Float64(coalesce(sd[i, c], 0.0))
    # what each row's export cells carry for outside buyers, and what they sum to
    bought = [sum((cell("$(p)_$o", i) for p in ("cons", "gov", "inv") for o in outs);
                  init = 0.0) for i in 1:n]
    xc = ["exp_$r" for r in regions]
    neg = [(i, c) for i in 1:n, c in xc if cell(c, i) < 0]
    sums = [sum(max(cell(c, i), 0.0) for c in xc) for i in 1:n]
    short = [i for i in 1:n if bought[i] - sums[i] > 1e-9 * bought[i]]
    isempty(neg) && isempty(short) && return
    fix = "or load with negative_exports = :imports, which records it as the import it is"
    if mode === :refuse
        isempty(neg) || refuse("the table's exports go below zero: \
            $(join(["$(sectors[i]) in $c ($(cell(c, i)))" for (i, c) in neg], ", ")); a \
            re-import recorded as a negative export is no flow the model carries; set the \
            cell to zero and the amount off the row's domestic use onto that user's imports, \
            $fix")
        refuse("the exports of $(join(sectors[short], ", ")) ($(join(sums[short], ", "))) \
            are below the purchases outside buyers make of them \
            ($(join(bought[short], ", "))), which an export cell carries; give the cell at \
            least their sum, $fix")
    end
    users = [["Z0:$s" => (:imp0, j) for (j, s) in enumerate(sectors)];
             ["$(p)_$r" => (c, r) for (c, p) in pairs(FINAL_USE_IMPORTS) for r in regions]]
    moves = String[]
    for i in sort!(unique([first.(neg); short]))
        rr = regions[region_of[i]]
        old = [cell(c, i) for c in xc]
        new = max.(old, 0.0)
        k = findfirst(==("exp_$rr"), xc)
        new[k] += max(bought[i] - sum(new), 0.0)
        amt = sum(new) - sum(old)
        take = user === :proportional ? users :
               ["$(FINAL_USE_IMPORTS[user])_$rr" => (user, rr)]
        use = [max(cell(c, i), 0.0) for (c, _) in take]
        tot = sum(use; init = 0.0)
        who = user === :proportional ? "its domestic users buy" : "$(first(only(take))) buys"
        tot >= amt || refuse("negative_exports = :imports: $(sectors[i]) has a re-import of \
            $amt to place, and $who $tot of it; no domestic use is there to take it from, so \
            correct the row in the table")
        for (k, c) in enumerate(xc)
            new[k] == old[k] || _set_cell!(sd, c, i, new[k])
        end
        put = String[]
        for ((c, (cat, x)), u) in zip(take, use)
            u > 0 || continue
            a = amt * u / tot
            _set_cell!(sd, c, i, u - a)
            cat === :imp0 ? _set_cell!(sd, "imp0", x, cell("imp0", x) + a) :
                _final_import!(scalars, cat, x, a, regions, outs)
            # the household's fuel purchases keep their share of its purchases of the row
            hf = "hhfuel_$x"
            cat === :households && hasproperty(sd, hf) &&
                _set_cell!(sd, hf, i, cell(hf, i) * (u - a) / u)
            push!(put, "$c $(round(a; sigdigits = 4))")
        end
        push!(moves, "$(sectors[i]) $(round(amt; sigdigits = 4)) from $(join(put, ", "))")
    end
    @warn "negative_exports = :imports: exports below their outside buyers' purchases are \
        re-imports, each moved off the row's domestic use onto imports from outside the \
        system, its emissions kept: $(join(moves, "; "))"
    return
end

"Cell i of column c set to v, the column made a writable one of Float64 first."
function _set_cell!(sd, c, i, v)
    sd[!, c] isa Vector{Float64} || (sd[!, c] = Float64.(coalesce.(sd[!, c], 0.0)))
    sd[i, c] = v
    return
end

"Final user cat of region r: a imported from outside, on its by-region import key."
function _final_import!(scalars, cat, r, a, regions, outs)
    pre = "fd_imports_$(cat)_"
    if !any(startswith(k, pre) for k in keys(scalars))
        t = get(scalars, "fd_imports_$cat", 0.0)
        iszero(t) || refuse("negative_exports = :imports: the table gives fd_imports_$cat \
            only as a total, so a re-import on the $cat purchases of $r has no key to go on; \
            give it by region")
        foreach(x -> scalars[pre * x] = 0.0,
                cat === :inventories ? regions : [regions; outs])
    end
    scalars[pre * r] = get(scalars, pre * r, 0.0) + a
    return
end

"The calibrated benchmark: the table, its satellites and observed rates, by sector and region."
struct MacroData
    "Sector labels, region:good, in fixture order; rows under the output floor dropped."
    sectors::Vector{String}
    "Region labels in the order the fixture first lists them."
    regions::Vector{String}
    "Index into regions of each sector."
    region_of::Vector{Int}
    "(N,N) intermediate flows, i supplies j, money; cells under flow_cutoff RAS-rebalanced."
    Z0::Matrix{Float64}
    "Gross output by sector, money: the row sum, less any consumption tax its sales shed."
    x0::Vector{Float64}
    "Labour cost by sector, money, net of any consumption tax it sheds."
    l0::Vector{Float64}
    "(N,K) wage bill by skill tier, money, net of any consumption tax it sheds."
    l0_skill::Matrix{Float64}
    "Capital demand by sector, money: cap0 plus residual profits, floored at zero."
    kd0::Vector{Float64}
    "Production taxes by sector, money, tax_floor0 and factor cells under the floor included."
    tax0::Vector{Float64}
    "The kd0 floor's transfer within tax0 by sector, money, zero or negative."
    tax_floor0::Vector{Float64}
    "Imported intermediates by using sector, money."
    imp0::Vector{Float64}
    "Output tax rate by sector, tax0 over x0."
    ty0::Vector{Float64}
    "(N,R) household consumption at basic prices, money, net of any consumption tax."
    cons0::Matrix{Float64}
    "(N,R) government demand by demanding region at basic prices, money."
    gov_r::Matrix{Float64}
    "(N,R) investment by demanding region at basic prices, money."
    inv_r::Matrix{Float64}
    "(N,R) inventory change by demanding region, money."
    invnt_r::Matrix{Float64}
    "Exports to the external rest of the world by sector, money."
    exp0::Vector{Float64}
    # aggregates and per-region household scalars
    "Consumer taxes by region, money, the public columns' product tax included."
    ctax0::Vector{Float64}
    "Household and NPISH imports from outside the system by region; 0 where absent."
    m_c0::Vector{Float64}
    "Government imports from outside the system by region; 0 where absent."
    m_g0::Vector{Float64}
    "Investment imports from outside the system by region; 0 where absent."
    m_i0::Vector{Float64}
    "Inventory imports from outside the system by region; 0 where absent."
    m_n0::Vector{Float64}
    "Consumption tax rate by region, a share of gross-of-tax household spending."
    tc0::Vector{Float64}
    "Government purchase tax rate by region; 0 unless consumer_tax_split = :final_use."
    tg0::Vector{Float64}
    "Investment purchase tax rate by region; 0 unless consumer_tax_split = :final_use."
    ti0::Vector{Float64}
    "Gross-of-tax consumption expenditure by region, imports included, money."
    c0_r::Vector{Float64}
    "(N,R) each region's consumption shares over the rows of cons0."
    theta_r::Matrix{Float64}
    "Base rule income by region: labour plus rule profits floored, or from a given rate."
    bhi_r::Vector{Float64}
    "bhi_r less production income by region: floor, rate gap and carved taxes."
    wedge_r::Vector{Float64}
    "Rule profits over the region's capital income kd0, by region."
    pish_r::Vector{Float64}
    "Savings rate on bhi_r by region, inferred, observed or skill-stratified."
    sav_rate_r::Vector{Float64}
    "By region: the rate was observed or stratified, so income derives from it."
    sav_rate_given::Vector{Bool}
    "The rule's other-outlay coefficient by region, c_other_coef, in [0, 1)."
    nu_r::Vector{Float64}
    "Base savings available for investment by region, money, zero or positive."
    savinv0_r::Vector{Float64}
    "Base household borrowing (negative savings) by region, money, zero or positive."
    borrow0_r::Vector{Float64}
    "Government expenditure, all regions, imports and product tax included, money."
    g0::Float64
    "Investment expenditure, all regions, imports and product tax included, money."
    i0::Float64
    "Inventory change, all regions, imports included, money."
    n0::Float64
    "Base government deficit: g0 less production and consumer taxes, less carved takes."
    govdef0::Float64
    "Total exports to the rest of the world, the sum of exp0."
    xtot::Float64
    # production-structure sets
    "(N,N) input i essential to j by Ghosh-forward times Rasmussen-backward score."
    essential::BitMatrix
    "KLEMS energy suppliers by sector, by label pattern."
    emask::BitVector
    "KLEMS materials suppliers by sector, by label pattern, energy excluded."
    mmask::BitVector
    "(N,R) LES subsistence quantities; zeros unless les = true."
    gamma0::Matrix{Float64}
    "Base-good index per sector, its label with the region prefix stripped."
    base_of::Vector{Int}
    # satellite accounts (physical units), observed per-region rates and bilateral flows
    "Fossil CO2 emissions by sector, kg; zeros where absent."
    co2::Vector{Float64}
    "(N,N) CO2 in the fuel i that j buys, kg, capped at co2; zeros where absent."
    qcarb::Matrix{Float64}
    "Fossil CH4 by sector, kg; zeros where absent."
    ch4::Vector{Float64}
    "N2O by sector, kg; zeros where absent."
    n2o::Vector{Float64}
    "SF6 by sector, kg; zeros where absent."
    sf6::Vector{Float64}
    "HFCs by sector, kg CO2-eq; zeros where absent."
    hfc::Vector{Float64}
    "PFCs by sector, kg CO2-eq; zeros where absent."
    pfc::Vector{Float64}
    "Household and government direct CO2 by region, kg; 0 where absent."
    co2_hh::Vector{Float64}
    "(N,R) the household part of co2_hh on each row it buys, kg; zeros where absent."
    hhco2::Matrix{Float64}
    "(N,R) fuel products' share of each household purchase; zeros where absent."
    cons_fuel_sh::Matrix{Float64}
    "(N,K) employment heads by skill tier; zeros where absent."
    emp0_skill::Matrix{Float64}
    "(N,K) hours worked by skill tier; zeros where absent."
    hours0_skill::Matrix{Float64}
    "Net operating surplus by sector as calibrated, money; zeros where absent."
    net_os0::Vector{Float64}
    "Consumption of fixed capital by sector, money; zeros where absent."
    cfc0::Vector{Float64}
    "Observed savings rate by region, NaN where absent; for inspection."
    sav_rate_data_r::Vector{Float64}
    "Observed income-tax rate by region, NaN where absent."
    inc_tax_rate_r::Vector{Float64}
    "Observed payroll-tax rate by region, NaN where absent."
    pay_tax_rate_r::Vector{Float64}
    "Observed unemployment rate by region, NaN where absent."
    ur_rate_r::Vector{Float64}
    "(R,K) observed unemployment rate by skill tier, NaN where absent."
    ur_rate_rk::Matrix{Float64}
    "Frictional unemployment floor by skill tier, a group's lowest; NaN where absent."
    ur_floor_k::Vector{Float64}
    "(R,K) unemployment floor by tier, groups weighted by labour force; NaN absent."
    ur_floor_rk::Matrix{Float64}
    "(R,R) equity income the row receives from the column, money; NaN where absent."
    own_flows_r::Matrix{Float64}
    "(R, ACCOUNT_ITEMS) sector-account levels, money; NaN where absent."
    accounts_r::Matrix{Float64}
    "Sector indices per region; follows region_of and regions, not set directly."
    sectors_r::Vector{Vector{Int}}
    "Skill tiers the model runs on, the skill_groups names or the fixture's."
    skills::Vector{String}
    "Equity income from outside the system by region, money; 0 where absent."
    own_in_r::Vector{Float64}
    "Government social benefits over compensation by region, NaN where absent."
    benefit_rate_r::Vector{Float64}
    "Household income tax over compensation by region, NaN where absent."
    inc_tax_take_r::Vector{Float64}
    "(G,R) origin elasticity per base good and buyer region, NaN where absent."
    arm_sigma_m::Matrix{Float64}
    "(G,R) low end of the origin elasticity's 90 per cent band, NaN where absent."
    arm_sigma_m_lo::Matrix{Float64}
    "(G,R) high end of the origin elasticity's 90 per cent band, NaN where absent."
    arm_sigma_m_hi::Matrix{Float64}
    "KLE elasticity central by sector, NaN where absent."
    sigma_kle_sector::Vector{Float64}
    "KLEM elasticity central by sector, NaN where absent."
    sigma_klem_sector::Vector{Float64}
    "HM elasticity central by sector, NaN where absent."
    sigma_hm_sector::Vector{Float64}
    "(R,R) own_flows_r imputed at the holder's portfolio yield, money; NaN absent."
    own_flows_yield_r::Matrix{Float64}
    "Profit income the foreign netting removes by region, money; 0 unless netted."
    accounts_net_r::Vector{Float64}
    "Equity income form a netting reads: :bilateral (from :auto) or :yield."
    portfolio_income::Symbol
    "Spending the rule-income floor funds: :basic, :own, :system or :gross."
    income_floor::Symbol
    "Monetary divisor applied to the fixture; physical satellites keep their units."
    scale::Float64
    "What the :auto options became and the gaps filled, for reports and checks."
    loaded::NamedTuple
end

"Sector indices of region `r`: the cached vector itself, not a copy."
sectors_in(d::MacroData, r::Int) = d.sectors_r[r]
_sectors_r(region_of, R::Int) = [findall(==(r), region_of) for r in 1:R]

"Ghosh-forward x Rasmussen-backward essential-input indicator, sectors with positive x0."
function essential_inputs(A::Matrix{Float64}, x0::Vector{Float64};
                          threshold = ESSENTIAL_SCORE_THRESHOLD,
                          coef_threshold = ESSENTIAL_COEF_THRESHOLD, groups = nothing)
    all(x -> isfinite(x) && x >= 0, x0) || error("gross output must be finite and non-negative")
    act = x0 .> 0
    any(act) || error("no sector has positive gross output")
    (any(!iszero, A[.!act, :]) || any(!iszero, A[:, .!act])) &&
        error("a sector without gross output carries intermediate flows")
    L = inv(I - A[act, act])
    bwd = vec(sum(L, dims = 1)); bwd ./= sum(bwd) / length(bwd)
    fwd = (L * x0[act]) ./ x0[act]; fwd ./= sum(fwd) / length(fwd)
    ess = falses(length(x0), length(x0))
    if groups === nothing
        ess[act, act] = ((fwd .* bwd') .> threshold) .& (A[act, act] .> coef_threshold)
    else
        at = cumsum(act)
        # a group supplies as one sector: its summed coefficient, its output-weighted score
        for g in groups
            m = filter(i -> act[i], g)
            isempty(m) && continue
            f = length(m) == 1 ? fwd[at[only(m)]] :
                sum(fwd[at[m]] .* x0[m]) / sum(x0[m])
            c = vec(sum(A[m, act], dims = 1))
            row = ((f .* bwd) .> threshold) .& (c .> coef_threshold)
            foreach(i -> ess[i, act] = row, m)
        end
    end
    any(ess) || error("no input was classified as essential")
    hasin = vec(any(A .> 0, dims = 1))
    noess = hasin .& .!vec(any(ess, dims = 1))
    if any(noess)
        msg = "$(count(noess)) of $(count(hasin)) sectors with intermediate inputs have no \
            essential input, $(round(100 * sum(x0[noess]) / sum(x0), digits = 1)) per cent of \
            gross output"
        # once per distinct text
        @warn msg _id = msg maxlog = 1
    end
    return ess
end

"KLEMS supplier masks by label pattern."
function klems_masks(sectors::Vector{String})
    bare = [lowercase(replace(s, r"^[^:\s]+:" => "")) for s in sectors]
    hit(b, ps, ex) = any(occursin(p, b) for p in ps) && !any(occursin(x, b) for x in ex)
    e = BitVector([hit(b, ENERGY_PATTERNS, ENERGY_EXCLUDE) for b in bare])
    m = BitVector([!e[i] && hit(bare[i], MATERIALS_PATTERNS, MATERIALS_EXCLUDE)
                   for i in eachindex(bare)])
    return e, m
end

_region_vec(x::AbstractVector, R) = length(x) == R ? collect(Float64, x) :
    refuse("per-region vector must have length $R, got $(length(x))")
_region_vec(x::Real, R) = fill(Float64(x), R)

"`num` over `base`, refused on no base where `num` is not zero; `what()` names it then."
function _per_base(num, base, what)
    (base > 0 || isnan(base)) && return num / base
    iszero(num) && return float(num)
    name = what isa AbstractString ? what : what()
    refuse("$name is $num on a base of $base, which holds no rate in any unit; give the base in \
        the table, or a table that puts nothing on it")
end

"Drop intermediate cells below `thresh` and RAS-rebalance survivors to the margins."
function cutoff_flows(Z0::Matrix{Float64}, thresh::Real)
    thresh > 0 || return Z0
    n = size(Z0, 1)
    rsum = vec(sum(Z0, dims = 2)); csum = vec(sum(Z0, dims = 1))
    keep = (Z0 ./ max.(csum', eps())) .>= thresh
    for j in 1:n
        csum[j] > 0 && !any(@view keep[:, j]) && (keep[argmax(@view Z0[:, j]), j] = true)
    end
    for i in 1:n
        rsum[i] > 0 && !any(@view keep[i, :]) && (keep[i, argmax(@view Z0[i, :])] = true)
    end
    Zc = Z0 .* keep
    converged = false
    for _ in 1:RAS_MAX_ITER
        cs = vec(sum(Zc, dims = 1))
        Zc .*= [cs[j] > 0 ? csum[j] / cs[j] : 1.0 for j in 1:n]'
        rs = vec(sum(Zc, dims = 2))
        Zc .*= [rs[i] > 0 ? rsum[i] / rs[i] : 1.0 for i in 1:n]
        if max(maximum(abs, vec(sum(Zc, dims = 2)) .- rsum),
               maximum(abs, vec(sum(Zc, dims = 1)) .- csum)) < RAS_TOL
            converged = true
            break
        end
    end
    converged || refuse("flow_cutoff = $thresh cannot preserve the benchmark \
        margins (the pruned matrix is not biproportionally rebalanceable); \
        use a smaller threshold")
    return Zc
end

"LES subsistence 1 - eta/|frisch| clamped to [0, 0.95], cuts warned; eta of the longest match or 1."
function subsistence_shares(sectors::Vector{String}, eta_table::Dict{String,Float64},
                            frisch::Float64)
    frisch < 0 || refuse("frisch must be negative")
    shares = zeros(length(sectors))
    etas = sort!(collect(eta_table); by = first)
    goods = String[]
    unmatched = String[]
    cuts = String[]
    # a share at one would leave the good no income response
    hi = 0.95
    for (j, s) in enumerate(sectors)
        bare = lowercase(occursin(":", s) ? split(s, ":"; limit = 2)[2] : s)
        push!(goods, bare)
        best_len, eta = -1, 1.0
        for (k, v) in etas
            if occursin(lowercase(k), bare) && length(k) > best_len
                best_len, eta = length(k), v
            end
        end
        best_len < 0 && push!(unmatched, bare)
        raw = 1 - eta / abs(frisch)
        shares[j] = clamp(raw, 0.0, hi)
        shares[j] == raw ||
            push!(cuts, "$s $(round(raw; sigdigits = 3)) to $(shares[j]) (eta $eta)")
    end
    isempty(cuts) || @warn "les: the subsistence share 1 - eta/|frisch| at frisch = $frisch \
        leaves [0, $hi] for $(length(cuts)) goods, cut: $(join(cuts, "; "))"
    u = unique(unmatched)
    if !isempty(u)
        msg = "les: no eta_table entry matches $(length(u)) of $(length(unique(goods))) goods \
            ($(join(first(u, 3), ", "))$(length(u) > 3 ? ", ..." : "")), so their income \
            elasticity is 1.0; pass eta_table keyed on their labels"
        @warn msg _id = msg maxlog = 1
    end
    return shares
end

"Default of each keyword of load_data, which its signature reads."
const LOAD_DEFAULTS = (c_other_coef = C_OTHER_COEF_DEFAULT, flow_cutoff = 0.0,
    savings_rate_by_skill = nothing, skill_groups = nothing, essential_groups = nothing,
    essential_cells = nothing, les = false, frisch = FRISCH_DEFAULT,
    eta_table = LES_SECTOR_ELASTICITIES, profit_income = :residual, savings_source = :inferred,
    consumer_tax = :auto, consumption_prices = :auto, consumer_tax_split = :household,
    consumer_tax_unreported = :auto, tax_shed = :auto, shed_excess = :respread,
    tax_sellers = :all, factor_split = :table, fuel_coverage = FUEL_COVERAGE_DEFAULT,
    accounts_foreign = :gross, portfolio_income = :auto, self_employed_labour = :excluded,
    accounts_check = :warn, income_floor = :basic, negative_exports = :refuse,
    reimport_user = :proportional, scale = 1.0)

"Load the base-year accounts from `datadir` and calibrate every benchmark quantity."
function load_data(datadir::AbstractString;
                   c_other_coef::Union{Real,AbstractVector} = LOAD_DEFAULTS.c_other_coef,
                   flow_cutoff::Real = LOAD_DEFAULTS.flow_cutoff,
                   savings_rate_by_skill = LOAD_DEFAULTS.savings_rate_by_skill,
                   # named sums of the fixture's tiers, each tier in exactly one
                   skill_groups::Union{Nothing,Vector{Pair{String,Vector{String}}}} =
                       LOAD_DEFAULTS.skill_groups,
                   # named groups of supplying sectors the essential-input cut reads as one
                   essential_groups::Union{Nothing,Vector{Pair{String,Vector{String}}}} =
                       LOAD_DEFAULTS.essential_groups,
                   essential_cells::Union{Nothing,AbstractMatrix{Bool}} =
                       LOAD_DEFAULTS.essential_cells,
                   les::Bool = LOAD_DEFAULTS.les, frisch::Real = LOAD_DEFAULTS.frisch,
                   eta_table::Dict{String,Float64} = LOAD_DEFAULTS.eta_table,
                   profit_income::Symbol = LOAD_DEFAULTS.profit_income,
                   savings_source::Symbol = LOAD_DEFAULTS.savings_source,
                   consumer_tax::Symbol = LOAD_DEFAULTS.consumer_tax,
                   consumption_prices::Symbol = LOAD_DEFAULTS.consumption_prices,
                   consumer_tax_split::Symbol = LOAD_DEFAULTS.consumer_tax_split,
                   # a tax rate on spending outside the reported base, or :members, :none
                   consumer_tax_unreported::Union{Symbol,Real} =
                       LOAD_DEFAULTS.consumer_tax_unreported,
                   tax_shed::Symbol = LOAD_DEFAULTS.tax_shed,
                   shed_excess::Symbol = LOAD_DEFAULTS.shed_excess,
                   tax_sellers::Symbol = LOAD_DEFAULTS.tax_sellers,
                   factor_split::Symbol = LOAD_DEFAULTS.factor_split,
                   fuel_coverage::Real = LOAD_DEFAULTS.fuel_coverage,
                   accounts_foreign::Symbol = LOAD_DEFAULTS.accounts_foreign,
                   portfolio_income::Symbol = LOAD_DEFAULTS.portfolio_income,
                   # :excluded (employees only) | :proportional | a labour share of mixed income
                   self_employed_labour::Union{Symbol,Real,AbstractVector{<:Real}} =
                       LOAD_DEFAULTS.self_employed_labour,
                   accounts_check::Symbol = LOAD_DEFAULTS.accounts_check,
                   income_floor::Symbol = LOAD_DEFAULTS.income_floor,
                   negative_exports::Symbol = LOAD_DEFAULTS.negative_exports,
                   reimport_user::Symbol = LOAD_DEFAULTS.reimport_user,
                   scale::Real = LOAD_DEFAULTS.scale)
    check_option(profit_income, :profit_income)
    check_option(accounts_foreign, :accounts_foreign)
    accounts_foreign === :gross || profit_income in (:accounts, :accounts_level) ||
        refuse("accounts_foreign = :net needs profit_income = :accounts or :accounts_level")
    portfolio_income === :auto || portfolio_income in OPTION_VALUES.portfolio_income ||
        refuse("unknown portfolio_income $(repr(portfolio_income)); pick from \
            $(join(repr.((:auto, OPTION_VALUES.portfolio_income...)), ", "))")
    portfolio_income === :auto || accounts_foreign === :net ||
        refuse("portfolio_income = :$portfolio_income chooses the equity income that \
            accounts_foreign = :net nets, and :gross nets none; drop it or set \
            accounts_foreign = :net")
    portfolio_income === :auto && (portfolio_income = :bilateral)
    check_option(consumer_tax_split, :consumer_tax_split)
    0 <= fuel_coverage <= 1 || refuse("fuel_coverage is a share and must lie in [0, 1]")
    consumer_tax_unreported isa Real ? 0 <= consumer_tax_unreported < 1 ||
        refuse("consumer_tax_unreported is a tax rate and must lie in [0, 1)") :
        check_option(consumer_tax_unreported, :consumer_tax_unreported)
    check_option(tax_shed, :tax_shed)
    check_option(shed_excess, :shed_excess)
    check_option(tax_sellers, :tax_sellers)
    check_option(factor_split, :factor_split)
    check_option(consumer_tax, :consumer_tax)
    check_option(consumption_prices, :consumption_prices)
    check_option(savings_source, :savings_source)
    haskey(INCOME_FLOOR_SAVING, income_floor) || refuse("unknown income_floor \
        $(repr(income_floor)); pick from $(join(repr.(keys(INCOME_FLOOR_SAVING)), ", "))")
    self_employed_labour isa Union{Bool,AbstractVector{Bool}} &&
        refuse("self_employed_labour is a share of mixed income, not a flag; give a number")
    self_employed_labour isa Symbol && check_option(self_employed_labour, :self_employed_labour)
    self_employed_labour isa Real && !(0 <= self_employed_labour <= 1) &&
        refuse("self_employed_labour is a share of mixed income and must lie in [0, 1]")
    self_employed_labour isa AbstractVector &&
        !all(x -> isnan(x) || 0 <= x <= 1, self_employed_labour) &&
        refuse("self_employed_labour is a share of mixed income and must lie in [0, 1], or be \
            NaN for a region")
    check_option(accounts_check, :accounts_check)
    check_option(negative_exports, :negative_exports)
    check_option(reimport_user, :reimport_user)
    sd, scalars = read_fixture(datadir)
    sectors = String.(sd.sector)
    regions = unique(String.(sd.region))
    region_of = [findfirst(==(r), regions) for r in String.(sd.region)]
    n, R = length(sectors), length(regions)
    egroups = _essential_groups(essential_groups, essential_cells, sectors)
    _export_cells!(sd, scalars, sectors, regions, region_of, negative_exports, reimport_user)
    # or one share per region in fixture order; NaN leaves a region as exported
    self_employed_labour isa AbstractVector && length(self_employed_labour) != R &&
        refuse("self_employed_labour has one share per region, $R, got \
            $(length(self_employed_labour))")

    Z0raw = Matrix{Float64}(sd[:, ["Z0:$s" for s in sectors]])
    Z0 = cutoff_flows(Z0raw, flow_cutoff)
    fd = sd

    # Physical quantities and rates, read before the monetary rescale.
    co2_hh = [get(scalars, "co2_hh_$r", 0.0) for r in regions]
    co2_hh_missing = [r for r in regions if !haskey(scalars, "co2_hh_$r")]
    sav_rate_data_r = [get(scalars, "savings_rate_$r", NaN) for r in regions]
    inc_tax_rate_r = [get(scalars, "income_tax_rate_$r", NaN) for r in regions]
    pay_tax_rate_r = [get(scalars, "payroll_tax_rate_$r", NaN) for r in regions]
    ur_rate_r = [get(scalars, "unemployment_rate_$r", NaN) for r in regions]
    ur_rate_rk = [get(scalars, "unemployment_rate_$(t)_$r", NaN) for r in regions, t in SKILLS]
    ur_floor_k = [get(scalars, "unemployment_floor_$t", NaN) for t in SKILLS]
    benefit_rate_r = [get(scalars, "benefit_rate_$r", NaN) for r in regions]
    inc_tax_take_r = [get(scalars, "income_tax_take_rate_$r", NaN) for r in regions]
    pp = get(scalars, "purchasers_prices", 0.0)
    pp in (0, 1) || error("the fixture's purchasers_prices flag is $pp, and a flag is 0 or 1")
    savings_source == :data && all(isnan, sav_rate_data_r) &&
        refuse("savings_source = :data needs observed savings rates, absent from this dataset")

    fdmat(pfx) = reduce(hcat, [Float64.(fd[!, "$(pfx)_$(r)"]) for r in regions])
    cons0 = fdmat("cons")
    gov_r = fdmat("gov")
    inv_r = fdmat("inv")
    invnt_r = fdmat("invnt")
    hhco2 = hasproperty(sd, Symbol("hhco2_$(regions[1])")) ? fdmat("hhco2") : zeros(n, R)
    hasfuel = hasproperty(sd, Symbol("hhfuel_$(regions[1])"))
    hasfuel || all(iszero, hhco2) ||
        error("the fixture places household CO2 by row without the fuel purchases it rides")
    hhfuel = hasfuel ? fdmat("hhfuel") : zeros(n, R)
    all(0 .<= hhfuel .<= max.(cons0, 0.0) .* (1 + 1e-9)) ||
        error("the fixture's household fuel purchases fall outside its purchases")
    cons_fuel_sh = ifelse.(cons0 .> 0, hhfuel ./ max.(cons0, eps()), 0.0)
    expm = fdmat("exp")
    exp0 = vec(sum(expm, dims = 2))
    outs = [c[6:end] for c in names(sd) if startswith(c, "cons_") && !(c[6:end] in regions)]
    all(o -> haskey(scalars, "fd_imports_households_$o"), outs) || error("the fixture carries \
        the purchases of $(join(outs, ", ")) without their purchases outside the system")
    fdo(p) = reduce(hcat, [Float64.(fd[!, "$(p)_$o"]) for o in outs]; init = zeros(n, 0))
    cons_o, gov_o, inv_o = fdo("cons"), fdo("gov"), fdo("inv")

    l0 = Float64.(sd.l0)
    l0_skill = reduce(hcat, [Float64.(sd[!, "l0_$t"]) for t in SKILLS])
    cap0 = Float64.(sd.cap0)
    tax0 = Float64.(sd.tax0)
    imp0 = Float64.(sd.imp0)
    emp0_skill = hasproperty(sd, Symbol("emp_$(SKILLS[1])")) ?
        reduce(hcat, [Float64.(sd[!, "emp_$t"]) for t in SKILLS]) : zeros(n, length(SKILLS))
    hours0_skill = hasproperty(sd, Symbol("hours_$(SKILLS[1])")) ?
        reduce(hcat, [Float64.(sd[!, "hours_$t"]) for t in SKILLS]) : zeros(n, length(SKILLS))
    skills = copy(SKILLS)
    ur_floor_rk = repeat(permutedims(ur_floor_k), R, 1)
    floor_weights = String[]
    if skill_groups !== nothing
        skills, gix = _skill_groups(skill_groups, SKILLS)
        heads = [sum(emp0_skill[region_of .== r, k]) for r in 1:R, k in eachindex(SKILLS)]
        bills = [sum(l0_skill[region_of .== r, k]) for r in 1:R, k in eachindex(SKILLS)]
        ur_floor_rk = _group_floors(ur_floor_k, ur_rate_rk, heads, bills, gix)
        floor_weights = _floor_fallbacks(ur_floor_k, ur_rate_rk, heads, bills, gix, regions,
                                         skills)
        ur_rate_rk = _group_rates(ur_rate_rk, heads, gix)
        ur_floor_k = [minimum(ur_floor_k[c]) for c in gix]
        l0_skill, emp0_skill, hours0_skill =
            _regroup.((l0_skill, emp0_skill, hours0_skill), Ref(gix))
    end
    gas(c) = hasproperty(sd, c) ? Float64.(sd[!, c]) : zeros(n)
    co2 = gas(:co2)
    ch4 = gas(:ch4); n2o = gas(:n2o); sf6 = gas(:sf6); hfc = gas(:hfc); pfc = gas(:pfc)
    qcarb = hasproperty(sd, Symbol("qcarb:$(sectors[1])")) ?
        Matrix{Float64}(sd[:, ["qcarb:$s" for s in sectors]]) : zeros(n, n)
    # each surviving cell keeps its content, so a rebalanced column's carbon moves with it
    flow_cutoff > 0 && (qcarb .*= Z0 ./ max.(Z0raw, eps()))
    net_os0 = hasproperty(sd, :net_os0) ? Float64.(sd.net_os0) : zeros(n)
    col(c) = hasproperty(sd, Symbol(c)) ? Float64.(sd[!, c]) : fill(NaN, n)
    armcols(p) = reduce(hcat, [col("$(p)_$r") for r in regions])
    arm_m, arm_lo, arm_hi = armcols.(("arm_sigma_m", "arm_sigma_m_lo", "arm_sigma_m_hi"))
    kle_s, klem_s, hm_s = col.(("klems_sigma_kle_sector", "klems_sigma_klem_sector",
                               "klems_sigma_hm_sector"))
    cfc0 = hasproperty(sd, :cfc0) ? Float64.(sd.cfc0) : zeros(n)
    cfc0_absent = all(iszero, cfc0)
    if cfc0_absent
        msg = "no cfc0 in this table: net product equals gross where capital consumption reads \
            it, and depreciation = :data, capital_base = :cfc and a depreciation fund are \
            unavailable; give cfc0 by sector"
        @info msg _id = msg maxlog = 1
    end
    profit_income in (:net_os, :accounts, :accounts_level) && all(iszero, net_os0) &&
        refuse("profit_income = :$profit_income needs net operating surplus, absent from \
            this dataset")
    if profit_income == :auto && all(iszero, net_os0)
        @warn "profit_income = :auto: no net operating surplus in this dataset; \
            using the column residual" maxlog = 1
        profit_income = :residual
    end
    profit_income == :auto && (profit_income = :net_os)
    if savings_source == :auto && all(isnan, sav_rate_data_r)
        @warn "savings_source = :auto: no observed savings rate in this dataset; \
            using the inferred rate" maxlog = 1
        savings_source = :inferred
    end
    savings_source == :auto && (savings_source = :data)
    savings_source == :data && savings_rate_by_skill !== nothing &&
        refuse("savings_rate_by_skill and the observed savings rate both set the rate; \
            choose one, or set savings_source = :inferred")

    # column residual is profits, so a corrupted value-added column fails loudly here
    x0 = vec(sum(Z0, dims = 2)) .+ vec(sum(cons0, dims = 2)) .+ vec(sum(gov_r, dims = 2)) .+
         vec(sum(inv_r, dims = 2)) .+ vec(sum(invnt_r, dims = 2)) .+ exp0

    # Drop empty MRIO cells so A = Z0/x0' stays finite; cut and VA check are in fixture units.
    keep = x0 .> ACTIVE_OUTPUT_THRESHOLD
    all(>=(0), hhco2) || error("the fixture places negative household CO2 on a row")
    all(iszero, hhco2[(cons0 .<= 0) .| .!keep]) ||
        error("the fixture places household CO2 on a row the household does not buy")
    all(iszero, hhco2[hhfuel .<= 0]) ||
        error("the fixture places household CO2 on a purchase holding no fuel")
    all(vec(sum(hhco2, dims = 1)) .<= co2_hh .* (1 + 1e-9)) ||
        error("the fixture's household CO2 by row exceeds co2_hh")
    if !all(keep)
        sectors = sectors[keep]; region_of = region_of[keep]
        Z0 = Z0[keep, keep]; cons0 = cons0[keep, :]
        gov_r = gov_r[keep, :]; inv_r = inv_r[keep, :]; invnt_r = invnt_r[keep, :]
        cons_o = cons_o[keep, :]; gov_o = gov_o[keep, :]; inv_o = inv_o[keep, :]
        exp0 = exp0[keep]
        l0 = l0[keep]; l0_skill = l0_skill[keep, :]; cap0 = cap0[keep]
        tax0 = tax0[keep]; imp0 = imp0[keep]; x0 = x0[keep]
        emp0_skill = emp0_skill[keep, :]; hours0_skill = hours0_skill[keep, :]
        co2 = co2[keep]; qcarb = qcarb[keep, keep]; ch4 = ch4[keep]; n2o = n2o[keep]
        hhco2 = hhco2[keep, :]; cons_fuel_sh = cons_fuel_sh[keep, :]
        sf6 = sf6[keep]; hfc = hfc[keep]; pfc = pfc[keep]
        net_os0 = net_os0[keep]; cfc0 = cfc0[keep]
        arm_m = arm_m[keep, :]; arm_lo = arm_lo[keep, :]; arm_hi = arm_hi[keep, :]
        kle_s = kle_s[keep]; klem_s = klem_s[keep]; hm_s = hm_s[keep]
        n = length(sectors)
    end

    # a merged region carries its publishing members' contents only above the coverage floor
    thin = [r for r in regions if get(scalars, "fuel_coverage_$r", 1.0) < fuel_coverage]
    fuel_thin = [r => scalars["fuel_coverage_$r"] for r in thin]
    for r in thin
        qcarb[:, region_of .== findfirst(==(r), regions)] .= 0.0
    end
    # the fuel account cannot claim more than the sector is measured to emit
    fuelsum = vec(sum(qcarb, dims = 1))
    over = fuelsum .> co2
    if any(over)
        ix = findall(over)
        ratio = fuelsum[ix] ./ max.(co2[ix], eps())
        worst = ix[partialsortperm(ratio, 1:min(3, length(ix)), rev = true)]
        qcarb[:, over] .*= (co2[over] ./ fuelsum[over])'
        @warn "fuel carbon exceeds measured CO2 in $(count(over)) sectors, rescaled; \
            the worst are $(join(sectors[worst], ", "))" maxlog = 1
    end

    profits0 = x0 .- vec(sum(Z0, dims = 1)) .- imp0 .- l0 .- cap0 .- tax0
    maximum(abs.(profits0)) <= VA_IDENTITY_TOLERANCE ||
        error("value-added identity violated: max residual = $(maximum(abs.(profits0)))")

    # Uniform monetary scaling for PATH; scale-invariant while no factor cell crosses the floor
    if scale != 1
        Z0 ./= scale; x0 ./= scale; profits0 ./= scale; cons0 ./= scale
        gov_r ./= scale; inv_r ./= scale; invnt_r ./= scale; exp0 ./= scale
        cons_o ./= scale; gov_o ./= scale; inv_o ./= scale
        l0 ./= scale; l0_skill ./= scale; cap0 ./= scale; tax0 ./= scale; imp0 ./= scale
        net_os0 ./= scale; cfc0 ./= scale   # monetary; physical satellites keep their units
        scalars = Dict(k => v / scale for (k, v) in scalars)
    end
    own_flows_r = [r == x ? 0.0 : get(scalars, "own_flows_$(r)_$(x)", NaN)
                   for r in regions, x in regions]
    own_flows_yield_r = [r == x ? 0.0 : get(scalars, "own_flows_yield_$(r)_$(x)", NaN)
                         for r in regions, x in regions]
    yld = portfolio_income === :yield
    own_net = yld ? own_flows_yield_r : own_flows_r
    own_in_r = [get(scalars, "own_flows$(yld ? "_yield" : "")_in_$r", 0.0) for r in regions]
    inkey(r) = "own_flows$(yld ? "_yield" : "")_in_$r"
    # with regions outside the system, an absent outside equity income is a gap, not a zero
    outside = !isempty(outs) || any(r -> haskey(scalars, inkey(r)), regions)
    noin = String[]
    nin = [r for r in 1:R if yld && haskey(scalars, "own_flows_in_$(regions[r])") &&
                             !haskey(scalars, "own_flows_yield_in_$(regions[r])")]
    alt = yld && all(isfinite, own_flows_r) ? "portfolio_income = :bilateral" :
          "accounts_foreign = :gross"
    self = [r for r in regions
            if any(haskey(scalars, "own_flows_$(v)$(r)_$(r)") for v in ("", "yield_"))]
    isempty(self) || error("a region cannot receive equity income from itself, and the fixture \
        carries a flow of $(join(self, ", ")) from itself")
    accounts_r = [get(scalars, "$(k)_$(r)", NaN) for r in regions, k in ACCOUNT_ITEMS]
    _check_surplus(accounts_r, regions, accounts_check)
    self_employed_labour === :excluded ||
        _self_employed!(accounts_r, self_employed_labour, regions)
    profit_income in (:accounts, :accounts_level) && all(isnan, accounts_r) &&
        refuse("profit_income = :$profit_income needs the sector accounts, absent from \
            this dataset")
    ctax_tot = scalars["consumer_taxes_total"]
    # a legacy world import scalar is apportioned by the category's expenditure shares
    posshare(v) = (s = [sum(x for x in c if x > 0; init = 0.0) for c in eachcol(v)];
                   t = sum(s); t > 0 ? s ./ t : zeros(R))
    function mvec(cat, share)
        any(startswith(k, "fd_imports_$(cat)_") for k in keys(scalars)) &&
            return [get(scalars, "fd_imports_$(cat)_$r", 0.0) for r in regions]
        return get(scalars, "fd_imports_$cat", 0.0) .* share
    end
    ctot = sum(cons0)
    cshare = [_per_base(sum(cons0[:, r]), ctot,
                        () -> "the household consumption of $(regions[r])")
              for r in 1:R]
    m_c0 = mvec("households", cshare) .+ mvec("npish", cshare)
    m_g0 = mvec("government", posshare(gov_r))
    m_i0 = mvec("investment", posshare(inv_r))
    m_n0 = mvec("inventories", posshare(invnt_r))
    mo(c) = Float64[get(scalars, "fd_imports_$(c)_$o", 0.0) for o in outs]
    rx, Rx = [regions; outs], R + length(outs)
    _fd_import_gaps(scalars, regions, outs)
    cx, gx, vx = [cons0 cons_o], [gov_r gov_o], [inv_r inv_o]
    mcx, mgx, mix = [m_c0; mo("households") .+ mo("npish")], [m_g0; mo("government")],
                    [m_i0; mo("investment")]
    hasct = any(haskey(scalars, "consumer_taxes_$r") for r in regions)
    consumer_tax == :auto && !hasct &&
        @warn "consumer_tax = :auto: no per-region consumer taxes in this dataset; using \
            the uniform world rate" maxlog = 1
    consumer_tax == :auto && (consumer_tax = hasct ? :regional : :uniform)
    consumer_tax == :uniform || hasct ||
        refuse("consumer_tax = $consumer_tax needs per-region consumer taxes, absent from \
            this dataset")
    purch = pp == 1
    consumption_prices == :auto && !purch &&
        @warn "consumption_prices = :auto: this dataset does not declare its household \
            column at purchasers' prices; taking it at basic prices" maxlog = 1
    consumption_prices == :auto && (consumption_prices = purch ? :purchasers : :basic)
    consumption_prices == :purchasers && !purch &&
        refuse("consumption_prices = :purchasers needs the household column declared at \
            purchasers' prices, which this dataset does not")
    gross = consumption_prices == :purchasers
    unrep = consumer_tax_unreported === :auto ?
            (consumer_tax === :regional ? :members : :none) : consumer_tax_unreported
    consumer_tax === :uniform && consumer_tax_unreported !== :auto &&
        refuse("consumer_tax_unreported = $unrep taxes the spending outside a region's \
            reported base, and consumer_tax = :uniform reads no per-region base; drop it or \
            set consumer_tax = :regional")
    ctax0, tc0 = _consumer_tax(consumer_tax, unrep, ctax_tot,
                               [sum(cx[:, r]) + mcx[r] for r in 1:Rx], scalars, rx, gross,
                               consumer_tax_unreported !== :auto)
    tg0, ti0, tgov, tinv = zeros(Rx), zeros(Rx), zeros(Rx), zeros(Rx)
    if consumer_tax_split == :final_use
        gross || refuse("consumer_tax_split = :final_use deflates the public columns, which are \
            recorded gross only where the dataset declares purchasers' prices")
        lv(k, r) = get(scalars, "product_tax_$(k)_$r", NaN)
        have = [all(!isnan(lv(k, r)) for k in ("hh", "gov", "inv")) &&
                any(lv(k, r) > 0 for k in ("hh", "gov", "inv")) for r in rx]
        any(have) || refuse("consumer_tax_split = :final_use needs positive product-tax levels \
            by final use, absent from this dataset")
        pooled = [sum(max(lv(k, rx[r]), 0.0) for r in 1:Rx if have[r])
                  for k in ("hh", "gov", "inv")]
        miss = rx[.!have]
        isempty(miss) || @warn "consumer_tax_split = :final_use: no product-tax split for \
            $(join(miss, ", ")); imputing the publishing regions' shares" maxlog = 1
        gb = [sum(x for x in gx[:, r] if x > 0; init = 0.0) + mgx[r] for r in 1:Rx]
        ib = [sum(x for x in vx[:, r] if x > 0; init = 0.0) + mix[r] for r in 1:Rx]
        for r in 1:Rx
            lvls = have[r] ? [max(lv(k, rx[r]), 0.0) for k in ("hh", "gov", "inv")] : pooled
            sh = lvls ./ sum(lvls)
            tgov[r], tinv[r] = sh[2] * ctax0[r], sh[3] * ctax0[r]
            tg0[r] = _per_base(tgov[r], gb[r],
                               () -> "the product tax on public purchases of $(rx[r])")
            ti0[r] = _per_base(tinv[r], ib[r], () -> "the product tax on investment of $(rx[r])")
            tc0[r] *= sh[1]
        end
        bad = rx[(tg0 .>= 1) .| (ti0 .>= 1)]
        isempty(bad) || error("the product tax on a public column of $(join(bad, ", ")) is \
            not below its recorded value")
    end
    tco, tgo, tio = tc0[R+1:end], tg0[R+1:end], ti0[R+1:end]
    ctax0, tc0, tg0, ti0, tgov, tinv = (v[1:R] for v in (ctax0, tc0, tg0, ti0, tgov, tinv))
    tax_shed === :auto || gross || refuse("tax_shed = :$tax_shed splits the consumption tax \
            that a household column at purchasers' prices sheds, and this one is at basic prices")
    shed_excess === :respread || gross || refuse("shed_excess = :$shed_excess books the tax a \
            purchasers'-price column sheds beyond a seller's factor income, and this one is at \
            basic prices")
    tax_sellers === :all || gross || refuse("tax_sellers = :$tax_sellers places the consumption \
            tax a purchasers'-price column sheds on its region's own sellers, and this one is at \
            basic prices")
    ik, il = (findfirst(==(k), ACCOUNT_ITEMS) for k in (:tot_gross_os, :tot_comp))
    hasacc = [isfinite(accounts_r[r, ik]) && isfinite(accounts_r[r, il]) for r in 1:R]
    tax_shed === :accounts && !any(hasacc) && refuse("tax_shed = :accounts needs the total \
            gross operating surplus and compensation of employees, absent from this dataset")
    factor_split === :accounts && !any(hasacc) && refuse("factor_split = :accounts needs the \
            total gross operating surplus and compensation of employees, absent from this dataset")
    shed_auto = tax_shed === :auto
    shed_auto &&
        (tax_shed = TAX_SHED_AUTO === :accounts && !any(hasacc) ? :proportional : TAX_SHED_AUTO)
    # a basic-price column carries no consumption tax to shed
    gross || (tax_shed = :none)
    if gross
        # :all taxes each cell at its buyer's rate, :own puts each region's take on its own sellers
        ext = tax_sellers === :all && !isempty(outs)
        own = region_of .== (1:R)'
        Cs = tax_sellers === :own ?
             (cons0 .* own, max.(gov_r, 0.0) .* own, max.(inv_r, 0.0) .* own) :
             ext ? ([cx; mcx'], [max.(gx, 0.0); mgx'], [max.(vx, 0.0); mix']) :
             (cons0, max.(gov_r, 0.0), max.(inv_r, 0.0))
        own_rate(T, C) = _per_base.(T, vec(sum(C, dims = 1)),
                                    "the consumption tax a region levies on its own sellers")
        ts = tax_sellers === :own ? map(own_rate,
                                        (ctax0 .- tgov .- tinv, tgov, tinv), Cs) :
             ext ? ([tc0; tco], [tg0; tgo], [ti0; tio]) : (tc0, tg0, ti0)
        bad = tax_sellers === :own ? regions[vec(any(reduce(hcat, ts) .>= 1, dims = 2))] : String[]
        isempty(bad) || error("the consumption tax of $(join(bad, ", ")) is not below its \
            purchases from its own sellers")
        vat = (Cs[1] * ts[1] .+ Cs[2] * ts[2] .+ Cs[3] * ts[3])[1:n]
        va = l0 .+ max.(cap0, 0.0)
        over = vat .> va
        shed_excess === :deficit && !any(over) && refuse("shed_excess = :deficit books the tax a \
            seller sheds beyond its factor income, and no seller here sheds more than its factor \
            income; drop it")
        capped = falses(length(va))
        Ds = map((C, t) -> C .* t', Cs, ts)
        if shed_excess === :respread && any(over)
            @warn "the consumption tax on household sales exceeds factor income in \
                $(count(over)) sector(s) \
                $(tax_sellers === :own ? "on each region's own sellers" : "at the column rates"), \
                e.g. $(join(first(sectors[over], 3), ", ")); it is re-spread within each \
                buyer's column, and the sellers it caps keep no factor income" maxlog = 1
            Ds, capped = _respread(Cs, ts, ext ? [va; Inf] : va, RAS_TOL / scale,
                                   ext ? rx : regions)
            capped = capped[1:n]
            vat = (vec(sum(Ds[1], dims = 2)) .+ vec(sum(Ds[2], dims = 2)) .+
                   vec(sum(Ds[3], dims = 2)))[1:n]
            cons0 .-= Ds[1][1:n, 1:R]; gov_r .-= Ds[2][1:n, 1:R]; inv_r .-= Ds[3][1:n, 1:R]
        else
            any(over) && @warn "the consumption tax on household sales exceeds factor income in \
                $(count(over)) sector(s), e.g. $(join(first(sectors[over], 3), ", ")); the \
                excess is a negative production tax" maxlog = 1
            if tax_sellers === :all && !ext
                gov_r .= ifelse.(gov_r .> 0, gov_r .* (1 .- tg0)', gov_r)
                inv_r .= ifelse.(inv_r .> 0, inv_r .* (1 .- ti0)', inv_r)
                cons0 .*= (1 .- tc0)'
            else
                cons0 .-= Ds[1][1:n, 1:R]; gov_r .-= Ds[2][1:n, 1:R]; inv_r .-= Ds[3][1:n, 1:R]
            end
        end
        if ext
            m_c0 .-= Ds[1][n + 1, 1:R]; m_g0 .-= Ds[2][n + 1, 1:R]; m_i0 .-= Ds[3][n + 1, 1:R]
            exp0 .-= vec(sum(Ds[1][1:n, R+1:end] .+ Ds[2][1:n, R+1:end] .+ Ds[3][1:n, R+1:end],
                             dims = 2))
        elseif tax_sellers === :all
            m_c0 .*= 1 .- tc0; m_g0 .*= 1 .- tg0; m_i0 .*= 1 .- ti0
        end
        # a capped seller sheds its whole factor income, whatever the fit's or the split's last bits
        shed = ifelse.(capped, va, min.(vat, va))
        # a seller with no factor income keeps the none it has
        f = ifelse.(capped, 0.0, 1 .- ifelse.(va .> 0, shed ./ va, 0.0))
        fl, fk = tax_shed === :proportional ? (f, f) :
                 _shed_factors(tax_shed, f, shed, l0, cap0, max.(cap0 .+ profits0, 0.0),
                               _sectors_r(region_of, R), accounts_r[:, ik], accounts_r[:, il],
                               regions; notice = shed_auto)
        fl, fk = ifelse.(capped, 0.0, fl), ifelse.(capped, 0.0, fk)
        nf = ifelse.(cap0 .> 0, fk, 1.0)             # the capital satellites follow cap0
        l0 .*= fl; l0_skill .*= fl; net_os0 .*= nf; cfc0 .*= nf
        cap0 .= ifelse.(cap0 .> 0, cap0 .* fk, cap0)
        x0 .-= vat
        profits0 = x0 .- vec(sum(Z0, dims = 1)) .- imp0 .- l0 .- cap0 .- tax0
        # a capped seller keeps no factor income, so its column's rounding residue is tax
        tax0 .+= ifelse.(capped .& (profits0 .> 0), profits0, 0.0)
        profits0 = ifelse.(capped .& (profits0 .> 0), 0.0, profits0)
    end

    kd0 = cap0 .+ profits0
    tax_floor0 = min.(kd0, 0.0)        # rounding residuals, and the shed excess under :deficit
    tax0 = tax0 .+ tax_floor0
    kd0 = max.(kd0, 0.0)
    profits0 = kd0 .- cap0
    sectors_r = _sectors_r(region_of, R)
    if factor_split === :accounts
        miss = regions[.!hasacc]
        isempty(miss) || @warn "factor_split = :accounts: no total-economy accounts for \
            $(join(miss, ", ")); keeping the table's split there" maxlog = 1
        comp, gos = accounts_r[:, il], accounts_r[:, ik]
        lsh = comp ./ (comp .+ gos)
        bad = regions[hasacc .& .!(0 .< lsh .< 1)]
        isempty(bad) || refuse("factor_split = :accounts sets labour's share of factor income to \
            compensation over compensation plus gross operating surplus, which lies outside \
            (0, 1) in $(join(bad, ", "))")
        _split_factors!(l0, l0_skill, kd0, cap0, net_os0, cfc0, sectors_r, lsh)
        profits0 = kd0 .- cap0
    end
    _fold_small_factors!(sectors, regions, skills, sectors_r, kd0, cap0, l0, l0_skill, tax0,
                         net_os0, cfc0, emp0_skill, hours0_skill, scale)
    profits0 = kd0 .- cap0
    ty0 = tax0 ./ x0
    A = Z0 ./ x0'

    # Per-region household calibration.
    nu = _region_vec(c_other_coef, R)
    all(x -> 0 <= x < 1, nu) || refuse("c_other_coef must lie in [0, 1), got $nu")
    c0_r = zeros(R); bhi_r = zeros(R); wedge_r = zeros(R); pish_r = zeros(R)
    floored = String[]
    sav_rate_r = zeros(R); sav_rate_given = fill(false, R); accounts_net_r = zeros(R)
    savinv0_r = zeros(R); borrow0_r = zeros(R)
    theta_r = zeros(n, R)
    untiered = String[]
    for r in 1:R
        J = sectors_r[r]
        # gross of the tc0 wedge, so the CA tax identity holds per region
        c0_r[r] = (sum(cons0[:, r]) + m_c0[r]) / (1 - tc0[r])
        theta_r[:, r] = _per_base.(cons0[:, r], sum(cons0[:, r]),
                                   "a good's household consumption in $(regions[r])")
        # rule income l + Pi; the CGE budget also receives cap0, and :net_os adds no income
        acc = profit_income in (:accounts, :accounts_level) ?
              _accounts_num(accounts_r[r, :], own_net[r, :], own_in_r[r], regions[r],
                            profit_income, accounts_foreign == :net, portfolio_income, alt) :
              nothing
        acc === nothing && filter!(!=(r), nin)
        acc !== nothing && accounts_foreign == :net && outside &&
            !haskey(scalars, inkey(regions[r])) && push!(noin, regions[r])
        kd = sum(kd0[J])
        prof = acc === nothing ? (profit_income == :residual ? sum(profits0[J]) :
                                  _trunc(sum(net_os0[J]), kd, regions[r], profit_income,
                                         "the net operating surplus")) :
               profit_income == :accounts ?
               _trunc(acc.num / acc.tot, 1.0, regions[r], profit_income) * kd :
               _trunc(acc.num, kd, regions[r], profit_income)
        # what the netting removes from the profit income, after the truncation
        acc === nothing || (accounts_net_r[r] = (profit_income == :accounts ?
            clamp((acc.num + acc.foreign) / acc.tot, 0.0, 1.0) * kd :
            clamp(acc.num + acc.foreign, 0.0, kd)) - prof)
        bhi_prod = sum(l0[J]) + prof
        pish_r[r] = kd > 0 ? prof / kd : 0.0
        fl = (income_floor, sum(cons0[:, r]), sum(cons0[:, r]) + m_c0[r], sum(cons0[J, r]),
              c0_r[r], nu[r])
        sr = nothing
        if savings_rate_by_skill !== nothing
            sum(l0_skill) > 0 ||
                refuse("skill-stratified savings need l0_by_skill, absent from this dataset")
            lsk = vec(sum(l0_skill[J, :], dims = 1))
            phi = sum(lsk) > 0 ? lsk ./ sum(lsk) : fill(1 / length(skills), length(skills))
            srk = savings_rate_by_skill isa AbstractMatrix ?
                  Float64.(savings_rate_by_skill[r, :]) :
                  Float64.(savings_rate_by_skill)
            length(srk) == length(skills) ||
                refuse("savings_rate_by_skill needs $(length(skills)) tiers, or an \
                    (R, $(length(skills))) matrix")
            sum(lsk) > 0 || allequal(srk) || push!(untiered, regions[r])
            sr = clamp(1 - sum((1 .- srk) .* phi), 0.0, 0.999)
        end
        if savings_source == :data && !isnan(sav_rate_data_r[r])
            sr = clamp(sav_rate_data_r[r], 0.0, 1 - 1e-9)
        elseif savings_source == :data
            msg = "savings_source = :data: no observed rate for $(regions[r]); using the \
                inferred rate"
            @warn msg _id = msg maxlog = 1
        end
        sr === nothing && bhi_prod < _rule_floor(fl...) && push!(floored, regions[r])
        bhi_r[r], wedge_r[r], sav_rate_r[r] = _household_calib(fl..., bhi_prod, sr)
        sav_rate_given[r] = sr !== nothing
        sav = sum(l0[J]) + sum(kd0[J]) - c0_r[r]
        savinv0_r[r] = max(sav, 0.0)
        borrow0_r[r] = max(-sav, 0.0)
    end

    isempty(untiered) || @warn "savings_rate_by_skill: no tier wage bill for \
        $(join(untiered, ", ")), so their tiers' rates are averaged equally; give l0_<tier> \
        there" maxlog = 1
    isempty(nin) || refuse("portfolio_income = :yield reads the equity income from externalised \
        regions at the holder's yield, and the fixture carries it for $(join(regions[nin], ", ")) \
        only as recorded; set $alt")
    accounts_foreign === :net && all(iszero, accounts_net_r) &&
        refuse("accounts_foreign = :net nets no equity income from abroad here, since no region \
            with the accounts' household receipt receives any that the share's truncation \
            leaves; drop it")
    isempty(noin) || @warn "accounts_foreign = :net: $(inkey("<region>")) is absent for \
        $(join(noin, ", ")), so their equity income from outside the system is taken as zero; \
        give the key to net it" maxlog = 1

    if !isempty(floored) && savings_source != :data
        msg = "production income is below the consumption floor in $(join(floored, ", ")), \
            so $(INCOME_FLOOR_SAVING[income_floor])"
        @warn msg _id = msg maxlog = 1
    end

    g0 = sum(gov_r) + sum(m_g0) + sum(tgov)    # the recorded columns, gross of their tax
    i0 = sum(inv_r) + sum(m_i0) + sum(tinv)
    n0 = sum(invnt_r) + sum(m_n0)
    xtot = sum(exp0)
    govdef0 = g0 - (sum(tax0) + sum(ctax0))

    gamma0 = zeros(n, R)
    if les
        shares = subsistence_shares(sectors, eta_table, Float64(frisch))
        gamma0 = shares .* cons0
    end

    strip_region(s) = occursin(":", s) ? split(s, ":"; limit = 2)[2] : s
    ubase = unique(strip_region.(sectors))
    bidx = Dict(b => i for (i, b) in enumerate(ubase))
    base_of = [bidx[strip_region(s)] for s in sectors]

    return MacroData(sectors, regions, region_of, Z0, x0, l0, l0_skill, kd0,
                     tax0, tax_floor0, imp0, ty0, cons0, gov_r, inv_r, invnt_r, exp0, ctax0,
                     m_c0, m_g0, m_i0, m_n0, tc0, tg0, ti0, c0_r, theta_r, bhi_r, wedge_r,
                     pish_r, sav_rate_r, sav_rate_given, nu, savinv0_r, borrow0_r, g0,
                     i0, n0, govdef0,
                     xtot, essential_cells === nothing ?
                         essential_inputs(A, x0; groups = egroups) : BitMatrix(essential_cells),
                     klems_masks(sectors)...,
                     gamma0, base_of, co2, qcarb, ch4, n2o, sf6, hfc, pfc, co2_hh, hhco2,
                     cons_fuel_sh,
                     emp0_skill, hours0_skill, net_os0, cfc0, sav_rate_data_r,
                     inc_tax_rate_r, pay_tax_rate_r, ur_rate_r, ur_rate_rk, ur_floor_k,
                     ur_floor_rk, own_flows_r,
                     accounts_r, sectors_r, skills, own_in_r, benefit_rate_r, inc_tax_take_r,
                     _per_good.((arm_m, arm_lo, arm_hi), Ref(base_of))..., kle_s, klem_s, hm_s,
                     own_flows_yield_r, accounts_net_r, portfolio_income, income_floor,
                     Float64(scale),
                     (; tax_shed, consumption_prices, fuel_thin, co2_hh_missing, floor_weights,
                      cfc0_absent))
end

"Labour and capital factors shedding `v`, capital taking a regional share of each sector's shed."
function _shed_factors(mode, f, v, l0, cap0, kd, sectors_r, gos, comp, regions;
                       notice = false)
    fl, fk = copy(f), copy(f)
    prop, flat, noacc = String[], String[], String[]
    for (r, J) in enumerate(sectors_r)
        S = sum(v[J]; init = 0.0)
        S > 0 || continue
        K, L = sum(kd[J]), sum(l0[J])
        if mode === :accounts
            gk, gl = max(K - gos[r], 0.0), max(L - comp[r], 0.0)
            isfinite(gk + gl) || (push!(noacc, regions[r]); continue)
            # the excess over the accounts is shed first, the rest splits at the table's ratio
            sk = gk + gl >= S ? gk / (gk + gl) : (gk + (S - gk - gl) * K / (K + L)) / S
            if !isfinite(sk)
                push!(prop, regions[r])
                continue
            end
            gk + gl > 0 || push!(flat, regions[r])
        else
            sk = mode === :capital ? 1.0 : 0.0
        end
        for j in J
            # the per-sector cap at value added spills the excess to the other factor
            k = min(sk * v[j], max(cap0[j], 0.0))
            l = min(v[j] - k, max(l0[j], 0.0))
            k = v[j] - l
            fl[j] = 1 - _per_base(l, l0[j], () -> "the labour income $(regions[r]) sheds")
            fk[j] = cap0[j] > 0 ? 1 - k / cap0[j] : 1.0
        end
    end
    isempty(prop) || @warn "tax_shed = :accounts: the table's labour and capital net of losses \
        sum to zero in $(join(prop, ", ")); shedding proportionally there" maxlog = 1
    isempty(flat) || @info "tax_shed = :accounts: neither table factor exceeds the accounts in \
        $(join(flat, ", ")); the shed splits at the table's ratio of capital to labour" maxlog = 1
    if !isempty(noacc)
        msg = "tax_shed = :accounts: no total-economy accounts for $(join(noacc, ", ")), so \
            its factors shed in proportion there; give tot_gross_os and tot_comp to split it"
        notice ? (@info msg _id = msg maxlog = 1) : (@warn msg _id = msg maxlog = 1)
    end
    return fl, fk
end

"Move factor cells below the solver's resolution into their sector's tax; refuse such a region."
function _fold_small_factors!(sectors, regions, skills, sectors_r, kd0, cap0, l0, l0_skill, tax0,
                              net_os0, cfc0, emp, hours, scale = 1.0)
    # in model units, as the solver's tolerance is absolute
    small(v) = 0 < v < FACTOR_MARKET_FLOOR
    ks = findall(small, kd0)
    # a sector with no tier at or above the floor moves its labour whole
    ls = [j for j in eachindex(l0) if small(l0[j]) || l0[j] > 0 &&
          any(small, l0_skill[j, :]) && all(v -> v == 0 || small(v), l0_skill[j, :])]
    cs = [c for c in findall(small, l0_skill) if !(c[1] in ls)]
    # a region's tier the moves would leave below the floor keeps its cells for the build to judge
    reg = zeros(Int, length(sectors))
    foreach(((r, J),) -> reg[J] .= r, enumerate(sectors_r))
    lk = copy(l0_skill)
    lk[ls, :] .= 0.0
    foreach(c -> lk[c] = 0.0, cs)
    held = Set((r, k) for (r, J) in enumerate(sectors_r) for k in axes(lk, 2)
               if sum(l0_skill[J, k]) > 0 && sum(lk[J, k]) < FACTOR_MARKET_FLOOR)
    filter!(j -> !any(l0_skill[j, k] > 0 && (reg[j], k) in held for k in axes(lk, 2)), ls)
    filter!(c -> !((reg[c[1]], c[2]) in held), cs)
    kd, l = copy(kd0), copy(l0)
    kd[ks] .= 0.0; l[ls] .= 0.0
    foreach(c -> l[c[1]] -= l0_skill[c], cs)
    for (r, J) in zip(regions, sectors_r), (f, a, b) in (("capital", kd0, kd), ("labour", l0, l))
        v = sum(a[J])
        v > 0 && sum(b[J]) < FACTOR_MARKET_FLOOR && refuse("the $f income of $r, $v, is below \
            the solver's resolution (factor_market_floor = $FACTOR_MARKET_FLOOR) net of its cells \
            under that floor, so its market's price would be unresolved; merge $r into another \
            region in the table$(scale == 1 ? "" : " or load with a scale below $scale")")
    end
    isempty(ks) && isempty(ls) && isempty(cs) && return
    cells = [["capital of $(sectors[j]) ($(kd0[j]))" for j in ks];
             ["labour of $(sectors[j]) ($(l0[j]))" for j in ls];
             ["$(skills[c[2]]) labour of $(sectors[c[1]]) ($(l0_skill[c]))" for c in cs]]
    heads, hrs = sum(emp[ls, :]; init = 0.0), sum(hours[ls, :]; init = 0.0)
    @warn "factor income below the solver's resolution (factor_market_floor = \
        $FACTOR_MARKET_FLOOR) is moved into its sector's production tax: $(join(cells, ", "))\
        $(isempty(ks) ? "" : "; a moved capital cell's capital consumption and net operating \
        surplus are set to zero")\
        $(isempty(ls) ? "" : "; its $heads heads and $hrs hours are dropped")\
        $(isempty(cs) ? "" : "; a moved tier's heads and hours join its sector's largest tier")\
        $(scale == 1 ? "" : "; to keep them, load with a scale below $scale")"
    tax0[ks] .+= kd0[ks]; tax0[ls] .+= l0[ls]
    for c in cs
        tax0[c[1]] += l0_skill[c]
    end
    kd0[ks] .= 0.0; cap0[ks] .= 0.0; net_os0[ks] .= 0.0; cfc0[ks] .= 0.0
    l0[ls] .= 0.0; l0_skill[ls, :] .= 0.0
    for c in cs
        l0[c[1]] -= l0_skill[c]; l0_skill[c] = 0.0
    end
    emp[ls, :] .= 0.0; hours[ls, :] .= 0.0
    for c in cs
        k = argmax(l0_skill[c[1], :])
        emp[c[1], k] += emp[c]; emp[c] = 0.0
        hours[c[1], k] += hours[c]; hours[c] = 0.0
    end
    return
end

"Factor income moved proportionally within each region's sectors until labour's share is `s[r]`."
function _split_factors!(l0, l0_skill, kd0, cap0, net_os0, cfc0, sectors_r, s)
    for (r, J) in enumerate(sectors_r)
        L, K = sum(l0[J]), sum(kd0[J])
        dl = s[r] * (L + K) - L
        isfinite(dl) && dl != 0 || continue
        w = vec(sum(l0_skill[J, :], dims = 1))
        w ./= max(sum(w), 1e-9)
        cs = _per_base(sum(cfc0[J]), K, () -> "the capital consumption of region $r")
        for j in J
            l, k = l0[j], kd0[j]
            m = dl > 0 ? dl / K * k : dl / L * l
            l0[j] += m; kd0[j] -= m
            if l > 0
                l0_skill[j, :] .*= l0[j] / l
            elseif m > 0
                l0_skill[j, :] .= m .* w
            end
            if k > 0
                f = kd0[j] / k
                cap0[j] *= f; net_os0[j] *= f; cfc0[j] *= f
            elseif m < 0
                cap0[j] = kd0[j]; cfc0[j] = cs * kd0[j]; net_os0[j] = kd0[j] - cfc0[j]
            end
        end
    end
end

"Tax on cells `Cs` at column rates `ts`, re-placed until no row exceeds `va`, and the rows capped."
function _respread(Cs, ts, va, tol, regions)
    R = length(ts[1])
    C = reduce(hcat, Cs)
    neg = vec(any(<(0), C, dims = 1))
    any(neg) && refuse("re-spreading the consumption tax needs non-negative purchases, and a \
        column of $(join(unique(regions[mod1.(findall(neg), R)]), ", ")) carries a negative \
        one; set shed_excess = :deficit")
    capped = falses(length(va))
    D = reduce(hcat, [c .* t' for (c, t) in zip(Cs, ts)])
    T = vec(sum(D, dims = 1))
    for _ in 1:RAS_MAX_ITER
        cs = vec(sum(D, dims = 1))
        lost = iszero.(cs) .& .!iszero.(T)
        any(lost) && refuse("the consumption tax of \
            $(join(unique(regions[mod1.(findall(lost), R)]), ", ")) falls in a column only on \
            sellers with no factor income, so the column cannot hold it; set shed_excess = \
            :deficit")
        D .*= (T ./ ifelse.(iszero.(cs), 1.0, cs))'
        s = vec(sum(D, dims = 2))
        hi = s .> va .+ tol
        if !any(hi)
            bad = vec(any((D .>= C) .& (C .> 0), dims = 1))
            any(bad) && refuse("re-spreading the consumption tax of \
                $(join(unique(regions[mod1.(findall(bad), R)]), ", ")) within its buyers' \
                columns taxes a purchase at its whole value or beyond; set shed_excess = :deficit")
            return ntuple(k -> D[:, (k - 1) * R + 1:k * R], length(Cs)), capped
        end
        D[hi, :] .*= va[hi] ./ s[hi]
        capped .|= hi
    end
    refuse("the consumption tax cannot be re-spread within its buyers' columns so that no seller \
        sheds more than its factor income, because the fit does not converge in $RAS_MAX_ITER \
        rounds; set shed_excess = :deficit")
end

"(G,R) values of a per-row column keyed on the row's base good, equal across its origins."
function _per_good(m::Matrix{Float64}, base_of::Vector{Int})
    out = [m[findfirst(==(g), base_of), r] for g in 1:maximum(base_of), r in axes(m, 2)]
    all(isnan(out[base_of[i], r]) ? isnan(m[i, r]) : isapprox(m[i, r], out[base_of[i], r])
        for i in axes(m, 1), r in axes(m, 2)) ||
        error("a per-product origin elasticity differs across the origins of its base good")
    return out
end

"Supplier indices per essential-input group, a sector outside every group alone; or nothing."
function _essential_groups(groups, cells, sectors::Vector{String})
    n = length(sectors)
    cells === nothing || groups === nothing ||
        refuse("essential_cells gives the classification that essential_groups would make; \
            give one of them")
    cells === nothing || size(cells) == (n, n) ||
        refuse("essential_cells is $(join(size(cells), " x ")) against the table's $n sectors; \
            give a supplier row and a buyer column for each, in the table's order")
    groups === nothing && return nothing
    allunique(first.(groups)) && all(!isempty, last.(groups)) ||
        refuse("essential_groups needs distinct group names and a sector in every group")
    ix = Dict(s => i for (i, s) in enumerate(sectors))
    of = Dict{String,String}()
    for (g, ms) in groups, s in ms
        haskey(ix, s) || refuse("essential_groups: $s in group $g is no sector of the table")
        haskey(of, s) && refuse(of[s] == g ? "essential_groups lists $s twice in $g" :
            "essential_groups puts $s in both $(of[s]) and $g; a sector supplies in one group \
            at most")
        of[s] = g
    end
    return [[[ix[s] for s in ms] for (_, ms) in groups];
            [[i] for (i, s) in enumerate(sectors) if !haskey(of, s)]]
end

"Fixture tier indices per named group, in order; every tier falls in exactly one."
function _skill_groups(groups, tiers::Vector{String})
    names = [String(first(g)) for g in groups]
    mem = reduce(vcat, [String.(last(g)) for g in groups]; init = String[])
    allunique(names) && all(!isempty, last.(groups)) ||
        refuse("skill_groups needs distinct group names and a tier in every group")
    sort(mem) == sort(tiers) ||
        refuse("skill_groups covers $(join(sort(mem), ", ")) against the fixture's \
            $(join(tiers, ", ")); every tier must fall in exactly one group")
    return names, [[findfirst(==(t), tiers) for t in String.(last(g))] for g in groups]
end

_regroup(m, ix) = reduce(hcat, [vec(sum(m[:, c], dims = 2)) for c in ix];
                         init = Matrix{Float64}(undef, size(m, 1), 0))

"Group rates over labour forces e/(1-u), NaN where a member's rate is NaN or the heads are zero."
_group_rates(u, e, ix) = [any(isnan, u[r, c]) || iszero(sum(e[r, c])) ? NaN :
                          (a = e[r, c] ./ (1 .- u[r, c]); sum(u[r, c] .* a) / sum(a))
                          for r in axes(u, 1), c in ix]

"Floor of a skill group: the `a`-weighted mean of its members' floors, NaN if any is NaN."
_floor_mean(f, a) = length(f) == 1 ? f[1] : any(isnan, f) ? NaN : sum(a .* f) / sum(a)

"Skill-group floors weighted by labour force (heads where u is NaN), else wage bill, else equally."
_group_floors(f, u, e, b, ix) =
    [(a = any(isnan, u[r, c]) ? e[r, c] : e[r, c] ./ (1 .- u[r, c]);
      iszero(sum(a)) && (a = b[r, c]); iszero(sum(a)) && (a = ones(length(c)));
      _floor_mean(f[c], a)) for r in axes(u, 1), c in ix]

"Groups whose differing member floors `_group_floors` weights without heads, and by what."
function _floor_fallbacks(f, u, e, b, ix, regions, names)
    out = String[]
    for (g, c) in enumerate(ix), r in eachindex(regions)
        length(c) > 1 && all(isfinite, f[c]) && !allequal(f[c]) || continue
        a = any(isnan, u[r, c]) ? e[r, c] : e[r, c] ./ (1 .- u[r, c])
        iszero(sum(a)) || continue
        by = iszero(sum(b[r, c])) ? "equally" : "by the wage bill"
        push!(out, "$(regions[r]) $(names[g]) $by")
    end
    return out
end

"Warn where a final-demand category's purchases from outside the system are zero for want of a key."
function _fd_import_gaps(scalars, regions, outs)
    for cat in ("households", "npish", "government", "investment", "inventories")
        pre = "fd_imports_$(cat)_"
        if any(startswith(k, pre) for k in keys(scalars))
            # a world total of zero leaves nothing for the absent keys to place
            iszero(get(scalars, "fd_imports_$cat", NaN)) && continue
            miss = [x for x in (cat == "inventories" ? regions : [regions; outs])
                    if !haskey(scalars, pre * x)]
            isempty(miss) && continue
            msg = "$(pre)<region> is absent for $(join(miss, ", ")); their $cat purchases from \
                outside the system are taken as zero, so give the key to count them"
        elseif !haskey(scalars, "fd_imports_$cat")
            msg = "fd_imports_$cat is absent, by region and in total; $cat purchases from outside \
                the system are taken as zero, so give the key to count them"
        else
            continue
        end
        @warn msg _id = msg maxlog = 1
    end
end

"Per-region take and rate on `cbase`; spending outside a partial base is taxed per `unrep`."
function _consumer_tax(mode::Symbol, unrep, total, cbase, scalars, regions, gross::Bool,
                       given::Bool)
    R = length(regions)
    rate(c, b) = _per_base(c, gross ? b : b + c, "the consumer-tax take")
    take(t, b) = gross ? t * b : t * b / (1 - t)
    if mode == :uniform
        t = rate(total, sum(cbase))
        ctax = take.(t, cbase)
    else
        obs = [get(scalars, "consumer_taxes_$r", NaN) for r in regions]
        ok = .!isnan.(obs)
        isapprox(sum(obs[ok]), total; rtol = 1e-6) ||
            error("per-region consumer taxes sum to $(sum(obs[ok])) against the total $total")
        # the reporting members' expenditure; a fixture without it reports in full
        decl = [haskey(scalars, "consumer_taxes_base_$r") for r in regions]
        base = [decl[r] ? scalars["consumer_taxes_base_$(regions[r])"] : cbase[r] for r in 1:R]
        over = regions[ok .& (base .> cbase .* (1 + 1e-6))]
        isempty(over) || error("the reported consumer-tax base of $(join(over, ", ")) exceeds \
            the recorded consumption expenditure there")
        # a declared zero base carries no rate of its own, so it takes the reported one
        tb = ok .& (base .> 0)
        t = rate(sum(obs[tb]), sum(base[tb]))
        ctax = [tb[r] ? take(rate(obs[r], base[r]), cbase[r]) : take(t, cbase[r]) for r in 1:R]
        miss = regions[.!tb]
        isempty(miss) || @warn "consumer_tax = :regional: no consumer-tax base for \
            $(join(miss, ", ")); imputing the reported rate $t, a total of $(sum(ctax))" maxlog = 1
        part = [r for r in 1:R if tb[r] && base[r] < cbase[r] * (1 - 1e-6)]
        given && isempty(part) && refuse("consumer_tax_unreported = $unrep taxes the spending \
            outside a region's reported base, and every region here reports in full; drop it")
        nob = regions[ok .& .!decl]
        isempty(nob) || @warn "consumer_tax = :regional: consumer_taxes_base_<region> is absent \
            for $(join(nob, ", ")), so their take is read as reported on their whole recorded \
            consumption; give the base where a region reports in part" maxlog = 1
        for r in part
            unrep === :members || (ctax[r] = obs[r] + take(unrep === :none ? 0.0 : unrep,
                                                           cbase[r] - base[r]))
        end
        isempty(part) || unrep !== :members || @warn "the consumer-tax take of \
            $(join(regions[part], ", ")) is scaled up from a partial base by \
            $(join(round.(cbase[part] ./ base[part]; sigdigits = 3), ", "))" maxlog = 1
    end
    tc = mode == :uniform ? fill(t, R) : rate.(ctax, cbase)
    all(<(1), tc) || error("the consumer tax of $(join(regions[tc .>= 1], ", ")) is not \
        below its recorded consumption")
    return ctax, tc
end

"Copy `d` with the named fields replaced; the sector cache follows the result's regions."
function _with(d::MacroData; kw...)
    all(hasfield(MacroData, f) && f !== :sectors_r for f in keys(kw)) ||
        error("no replaceable MacroData field among $(keys(kw))")
    sr = _sectors_r(get(kw, :region_of, d.region_of), length(get(kw, :regions, d.regions)))
    return MacroData((f === :sectors_r ? sr : get(kw, f, getfield(d, f))
                      for f in fieldnames(MacroData))...)
end

"What a floored region saves under each income_floor form, the default first."
const INCOME_FLOOR_SAVING = (
    basic = "it dissaves its consumption tax there",
    own = "it dissaves its consumption tax and every import there",
    system = "it dissaves its consumption tax and its imports from outside the system there",
    gross = "it saves nothing there")

"Rule-income floor: the spending the form funds plus the rule's other outlay on tot."
_rule_floor(form, cons, tot, own, gross, nu) = form === :basic ? tot / (1 - nu) :
    (form === :own ? own : form === :system ? cons : gross) + nu / (1 - nu) * tot

"The floor's arguments for region r, under the form `d` was loaded with."
function _floor_args(d::MacroData, r)
    c = sum(d.cons0[:, r])
    return d.income_floor, c, c + d.m_c0[r], sum(d.cons0[sectors_in(d, r), r]), d.c0_r[r],
           d.nu_r[r]
end

"Region r's rule-income floor."
rule_floor(d::MacroData, r) = _rule_floor(_floor_args(d, r)...)

"Rule income, wedge and savings rate from production income; a given rate derives income."
function _household_calib(form, cons, tot, own, gross, nu, bhi_prod, sr)
    if sr === nothing
        bhi = max(bhi_prod, _rule_floor(form, cons, tot, own, gross, nu))
        form === :own && !(cons < bhi) && refuse("income_floor = :own leaves the rule spending \
            its whole income on base consumption, at $(cons / bhi) of it; choose another form")
        # the own sellers' floor may lie below basic consumption, so the rate may be negative
        return bhi, max(bhi - bhi_prod, 0.0),
               clamp(1 - (cons + nu / (1 - nu) * cons) / bhi, form === :own ? -Inf : 0.0,
                     1 - 1e-9)
    end
    # a given rate is saving out of gross spending plus the rule's other outlay on tot
    bhi = (gross + nu / (1 - nu) * tot) / (1 - sr)
    return bhi, bhi - bhi_prod, 1 - cons / ((1 - nu) * bhi)
end

"Warn, or refuse under `mode = :refuse`, where a region's surplus accounts contradict each other."
function _check_surplus(a::Matrix{Float64}, regions, mode::Symbol)
    at(k) = a[:, findfirst(==(k), ACCOUNT_ITEMS)]
    hh, mi, tot, corp = at.((:hh_gross_os, :hh_mixed_income, :tot_gross_os, :corp_gross_os))
    tol(x) = 1e-4 * max(abs(x), 1.0)
    mix = regions[mi .> hh .+ tol.(hh)]
    if !isempty(mix)
        msg = "the household mixed income of $(join(mix, ", ")) exceeds its gross operating \
            surplus, which includes it; check the export"
        mode === :refuse && refuse("accounts_check = :refuse: $msg")
        @warn msg maxlog = 1
    end
    over = regions[corp .+ hh .> tot .+ tol.(tot)]
    if !isempty(over)
        msg = "the corporate and household gross operating surplus of $(join(over, ", ")) \
            exceed the total"
        mode === :refuse && refuse("accounts_check = :refuse: $msg")
        @warn msg maxlog = 1
    end
    return nothing
end

"Move share `s` of household mixed income from surplus to compensation, region by region."
function _self_employed!(a::Matrix{Float64}, s, regions)
    ih, im, it, ic = (findfirst(==(k), ACCOUNT_ITEMS)
                      for k in (:hh_gross_os, :hh_mixed_income, :tot_gross_os, :tot_comp))
    acc = [any(isfinite, a[r, [ih, im, it, ic]]) for r in eachindex(regions)]
    hha = isfinite.(a[:, ih]) .& isfinite.(a[:, im])
    any(hha) || refuse("self_employed_labour moves the labour share of mixed income out of the \
        household surplus, and no region carries household surplus and mixed income in this \
        dataset; drop it")
    if s isa AbstractVector
        lam = collect(Float64, s)
        dec = acc .& (lam .> 0)
        miss = regions[dec .& .!hha]
        isempty(miss) || refuse("self_employed_labour needs the household surplus and mixed \
            income, absent from this dataset for $(join(miss, ", ")); give NaN there to leave its \
            accounts as exported")
    else
        short = regions[acc .& .!hha]
        isempty(short) || @warn "self_employed_labour: the household surplus or mixed income of \
            $(join(short, ", ")) is absent from this dataset; leaving its accounts as \
            exported, so its compensation stays employees only" maxlog = 1
        dec = acc .& hha
        # :proportional: compensation over compensation plus the surplus outside mixed income
        if s === :proportional
            lam = a[:, ic] ./ (a[:, ic] .+ a[:, it] .- a[:, im])
            bad = regions[dec .& .!(0 .<= lam .<= 1)]
            isempty(bad) || refuse("self_employed_labour = :proportional sets the labour share \
                of mixed income to compensation over compensation plus the surplus outside \
                mixed income, which is absent or outside [0, 1] in $(join(bad, ", "))")
        else
            lam = fill(Float64(s), length(regions))
        end
        dec .&= lam .> 0
    end
    tol = 1e-4 .* max.(abs.(a[:, ih]), 1.0)
    over = regions[dec .& (a[:, im] .> a[:, ih] .+ tol)]
    isempty(over) || refuse("self_employed_labour moves the labour share of mixed income out of \
        the household surplus, and the mixed income of $(join(over, ", ")) exceeds that \
        surplus, which includes it")
    neg = regions[dec .& (a[:, im] .< 0)]
    isempty(neg) || refuse("self_employed_labour moves the labour share of mixed income to \
        compensation, and the mixed income of $(join(neg, ", ")) is negative; check the export")
    same = regions[dec .& (a[:, ih] .- a[:, im] .<= tol)]
    isempty(same) || @warn "self_employed_labour: the household surplus of $(join(same, ", ")) \
        equals its mixed income, so the exporter may have filled one from the other; the \
        declaration then moves dwellings surplus into compensation" maxlog = 1
    for r in findall(dec)
        m = lam[r] * min(a[r, im], a[r, ih])
        a[r, ih] -= m; a[r, it] -= m; a[r, im] -= m; a[r, ic] += m
    end
    return a
end

"Household receipts net of the foreign part, the gross surplus and that part, or nothing."
function _accounts_num(a::AbstractVector, own::AbstractVector, own_in::Real, region, mode,
                       net::Bool, form, alt)
    at(k) = a[findfirst(==(k), ACCOUNT_ITEMS)]
    hh, dv, tot, cr = at(:hh_gross_os), at(:hh_dist_received), at(:tot_gross_os),
                      at(:corp_dist_received)
    bail() = (msg = "profit_income = :$mode: no usable sector accounts for $region; using \
        net operating surplus"; @warn msg _id = msg maxlog = 1; nothing)
    isfinite(hh + dv) || return bail()
    mode === :accounts_level || (isfinite(tot) && tot > 0) || return bail()
    net && !all(isfinite, own) && refuse("accounts_foreign = :net needs the equity income \
        $region receives from every region under portfolio_income = :$form, absent from this \
        dataset; set $alt")
    inflow = sum(own) + own_in
    net && dv > 0 && !iszero(inflow) && !isfinite(cr) && refuse("accounts_foreign = :net \
        apportions the equity income $region receives by its corporate receipt, absent from \
        this dataset; set accounts_foreign = :gross")
    # the household sector's share of distributed income received, applied to the inflow
    foreign = net && dv > 0 && !iszero(inflow) ? min(dv, inflow * dv / (dv + cr)) : 0.0
    return (num = hh + dv - foreign, tot = tot, foreign = foreign)
end

"Value clamped to `[0, hi]`, warning where the truncation binds."
function _trunc(v, hi, region, mode, what = "the accounts term")
    if !(0 <= v <= hi)
        msg = "profit_income = :$mode: $what of $region is $v, truncated"
        @warn msg _id = msg maxlog = 1
    end
    return clamp(v, 0.0, hi)
end

"Carve a benchmark capital-income tax out of the accounts, every table flow unchanged."
function _carve_capital(d::MacroData, tk::Vector{Float64}, W::Matrix{Float64})
    all(iszero, tk) && return d
    take = [tk[r] * sum(d.kd0[sectors_in(d, r)]) for r in eachindex(d.regions)]
    sav = _saving0(d) .- W * take
    return _with(d; wedge_r = d.wedge_r .+ W * (d.pish_r .* take),
                 savinv0_r = max.(sav, 0.0), borrow0_r = max.(-sav, 0.0),
                 govdef0 = d.govdef0 - sum(take))
end

"Signed benchmark saving per region, the running state the carves each move by one term."
_saving0(d::MacroData) = d.savinv0_r .- d.borrow0_r

"Tax recalibration on `load_data` output, never a carve; rule income held but under a gross floor."
function retax(d::MacroData; ty_factor = RETAX_DEFAULTS.ty_factor,
               tc_factor = RETAX_DEFAULTS.tc_factor,
               tc_form::Symbol = RETAX_DEFAULTS.tc_form, profit::Symbol = RETAX_DEFAULTS.profit,
               tk_factor = RETAX_DEFAULTS.tk_factor, tax_floor::Symbol = RETAX_DEFAULTS.tax_floor)
    tc_form in OPTION_VALUES.fiscal_tax_form || refuse("unknown tc_form $(repr(tc_form)); pick \
        from $(join(repr.(OPTION_VALUES.fiscal_tax_form), ", "))")
    check_option(profit, :profit)
    check_option(tax_floor, :tax_floor)
    R = length(d.regions)
    accounts_r = copy(d.accounts_r)
    accounts_r[:, findfirst(==(:corp_income_tax), ACCOUNT_ITEMS)] .*= _region_vec(tk_factor, R)
    fy = _region_vec(ty_factor, R)[d.region_of]
    fc = _region_vec(tc_factor, R)
    if tax_floor === :scaled
        any(<(0), d.tax_floor0) || refuse("tax_floor = :scaled scales the capital floor's \
            transfer with the production tax, and this dataset carries none; drop it")
        any(!=(1), fy[d.tax_floor0 .< 0]) || refuse("tax_floor = :scaled scales the capital \
            floor's transfer with ty_factor, which is one in every region carrying it; drop it")
        tax0 = d.tax0 .* fy
        kd0 = d.kd0 .+ (d.tax0 .- tax0)
        tax_floor0 = d.tax_floor0 .* fy
    else
        obs = d.tax0 .- d.tax_floor0
        tax0 = ifelse.(fy .== 1, d.tax0, d.tax_floor0 .+ obs .* fy)
        kd0 = d.kd0 .+ (obs .- obs .* fy)
        tax_floor0 = d.tax_floor0
    end
    if any(<(0), kd0)
        tol = VA_IDENTITY_TOLERANCE / d.scale
        any(<(-tol), kd0) && refuse("ty_factor drives capital demand negative in \
            $(count(<(-tol), kd0)) sector(s); the tax take exceeds capital income")
        neg = min.(kd0, 0.0)   # the loader's capital floor, on residuals within its tolerance
        tax0 = tax0 .+ neg; tax_floor0 = tax_floor0 .+ neg; kd0 = max.(kd0, 0.0)
    end
    ty0 = tax0 ./ d.x0
    cbase = [sum(d.cons0[:, r]) + d.m_c0[r] for r in 1:R]
    gbase = [sum(x for x in d.gov_r[:, r] if x > 0; init = 0.0) + d.m_g0[r] for r in 1:R]
    ibase = [sum(x for x in d.inv_r[:, r] if x > 0; init = 0.0) + d.m_i0[r] for r in 1:R]
    # the public wedges' takes on the deflated columns; the household take is the remainder
    Tg = d.tg0 .* gbase ./ (1 .- d.tg0)
    Ti = d.ti0 .* ibase ./ (1 .- d.ti0)
    Th = d.ctax0 .- Tg .- Ti
    if tc_form === :additive
        tc0 = d.tc0 .+ (fc .- 1)
        all(0 .<= tc0 .< 1) || refuse("tc_factor drives a consumption tax rate outside [0, 1)")
        # the public wedges keep their benchmark ratio to the household rate
        ratio = ifelse.(d.tc0 .> 0, tc0 ./ max.(d.tc0, 1e-12), 1.0)
        tg0, ti0 = d.tg0 .* ratio, d.ti0 .* ratio
        all(tg0 .< 1) && all(ti0 .< 1) ||
            refuse("tc_factor drives a public purchase tax rate to one or above")
    else
        dead = [d.regions[r] for r in 1:R if d.ctax0[r] <= 1e-12 * cbase[r] && fc[r] != 1]
        isempty(dead) || @warn "tc_factor scales a zero consumer-tax take in \
            $(join(dead, ", ")), which stays at zero; tc_form = :additive moves the \
            rate" maxlog = 1
        tc0 = _per_base.(Th .* fc, cbase .+ Th .* fc, "the household consumer-tax take")
        tg0 = _per_base.(Tg .* fc, gbase .+ Tg .* fc, "the government purchase-tax take")
        ti0 = _per_base.(Ti .* fc, ibase .+ Ti .* fc, "the investment purchase-tax take")
    end
    Tg1, Ti1 = tg0 .* gbase ./ (1 .- tg0), ti0 .* ibase ./ (1 .- ti0)
    ctax0 = tc_form === :additive ? tc0 .* cbase ./ (1 .- tc0) .+ Tg1 .+ Ti1 : d.ctax0 .* fc
    g0, i0 = d.g0 + sum(Tg1 .- Tg), d.i0 + sum(Ti1 .- Ti)   # the gross columns move with the wedges
    c0_r = zeros(R); pish_r = zeros(R); savinv0_r = zeros(R); borrow0_r = zeros(R)
    wedge_r = copy(d.wedge_r)
    for r in 1:R
        J = sectors_in(d, r)
        kd = sum(kd0[J])
        c0_r[r] = (sum(d.cons0[:, r]) + d.m_c0[r]) / (1 - tc0[r])
        # rule profits recovered from the stored calibration: bhi - wedge - labour
        prof = profit === :share ? d.pish_r[r] * kd : d.bhi_r[r] - d.wedge_r[r] - sum(d.l0[J])
        profit === :share && (wedge_r[r] = d.bhi_r[r] - sum(d.l0[J]) - prof)
        pish_r[r] = kd > 0 ? prof / kd : 0.0
        sav = sum(d.l0[J]) + kd - c0_r[r]
        savinv0_r[r] = max(sav, 0.0)
        borrow0_r[r] = max(-sav, 0.0)
    end
    dr = _with(d; kd0, tax0, tax_floor0, ty0, ctax0, tc0, tg0, ti0, g0, i0, c0_r, pish_r,
               wedge_r, savinv0_r, borrow0_r, accounts_r,
               govdef0 = g0 - (sum(tax0) + sum(ctax0)))
    d.income_floor === :gross || return dr
    # the gross floor moves with the gross expenditure, so the inferred regions are re-floored
    bhi_r = copy(d.bhi_r); sav_rate_r = copy(d.sav_rate_r)
    for r in 1:R
        d.sav_rate_given[r] && continue
        bhi_r[r], _, sav_rate_r[r] =
            _household_calib(_floor_args(dr, r)..., d.bhi_r[r] - d.wedge_r[r], nothing)
        wedge_r[r] += bhi_r[r] - d.bhi_r[r]
    end
    return _with(dr; bhi_r, wedge_r, sav_rate_r)
end

"Reallocate capital income by an ownership matrix, every benchmark flow unchanged."
function _carve_ownership(d::MacroData, W::Matrix{Float64}, anchor::Symbol)
    W ≈ Matrix{Float64}(I, size(W)...) && return d
    R = length(d.regions)
    kd = [sum(d.kd0[sectors_in(d, r)]; init = 0.0) for r in 1:R]
    recv = W * kd                       # what each household receives, not what it hosts
    # the rule share of a rental is a property of the capital, so it travels with it
    prof = W * (d.pish_r .* kd)
    bhi_r = copy(d.bhi_r); wedge_r = copy(d.wedge_r); sav_rate_r = copy(d.sav_rate_r)
    for r in 1:R
        bhi_prod = sum(d.l0[sectors_in(d, r)]) + prof[r]
        if anchor === :recalibrate && !d.sav_rate_given[r]
            bhi_r[r], wedge_r[r], sav_rate_r[r] =
                _household_calib(_floor_args(d, r)..., bhi_prod, nothing)
        else
            wedge_r[r] = d.bhi_r[r] - bhi_prod   # a given rate, or the payroll convention
        end
    end
    sav = _saving0(d) .+ recv .- kd
    return _with(d; bhi_r, wedge_r, sav_rate_r, savinv0_r = max.(sav, 0.0),
                 borrow0_r = max.(-sav, 0.0))
end

"Carve a net household-to-government transfer out of savings, every flow unchanged."
function _carve_fiscal(d::MacroData, ftx::Vector{Float64})
    all(iszero, ftx) && return d
    sav = _saving0(d) .- ftx
    return _with(d; savinv0_r = max.(sav, 0.0), borrow0_r = max.(-sav, 0.0),
                 govdef0 = d.govdef0 - sum(ftx))
end

"Carve a benchmark payroll wedge `tp` out of the accounts, every benchmark flow unchanged."
function _carve_payroll(d::MacroData, tp::Vector{Float64})
    all(iszero, tp) && return d
    take = [tp[r] * sum(d.l0[sectors_in(d, r)]) for r in eachindex(d.regions)]
    sav = _saving0(d) .- take
    return _with(d; wedge_r = d.wedge_r .+ take, savinv0_r = max.(sav, 0.0),
                 borrow0_r = max.(-sav, 0.0), govdef0 = d.govdef0 - sum(take))
end

const KLEMS_SYMBOLS = (:SIGMA_KL => "klems_sigma_kl", :SIGMA_KLE => "klems_sigma_kle",
                       :SIGMA_KLEM => "klems_sigma_klem", :SIGMA_E => "klems_sigma_e",
                       :SIGMA_M => "klems_sigma_m", :SIGMA_L => "klems_sigma_l",
                       :SIGMA_HM => "klems_sigma_hm", :SIGMA_GEN => "klems_sigma_gen",
                       :ESUB_CES => "ces_elasticity_central")

function _fixture_cols(d::MacroData, datadir::AbstractString, cols)
    sd, _ = read_fixture(datadir)
    miss = filter(c -> !(c in names(sd)), cols)
    isempty(miss) || refuse("$datadir lacks the KLEMS columns $(join(miss, ", ")); use a \
        fixture exported with the KLEMS calibration, as example_big is")
    row = Dict(String(s) => i for (i, s) in enumerate(sd.sector))
    ix = [row[s] for s in d.sectors]
    return c -> Float64.(sd[!, c][ix])
end

"Sourced elasticities as keywords for the nested wide tree; sigma_l/hm/gen act only if nested."
function klems_elasticities(d::MacroData, datadir::AbstractString)
    col = _fixture_cols(d, datadir, [c for (s, c) in KLEMS_SYMBOLS if s !== :ESUB_CES])
    return (sigma_e = col("klems_sigma_e"), sigma_m = col("klems_sigma_m"),
            sigma_kle = col("klems_sigma_kle"), sigma_klem = col("klems_sigma_klem"),
            sigma_kl = col("klems_sigma_kl"), sigma_l = col("klems_sigma_l"),
            sigma_hm = col("klems_sigma_hm"), sigma_gen = col("klems_sigma_gen"),
            klems_nesting = :nested, klems_materials = :all)
end

"Per-sector (low, central, high) bands of the sourced production elasticities, by symbol."
function klems_bands(d::MacroData, datadir::AbstractString)
    col = _fixture_cols(d, datadir,
                        ["$c$s" for (_, c) in KLEMS_SYMBOLS for s in ("_lo", "", "_hi")])
    return Dict{Symbol,NTuple{3,Vector{Float64}}}(
        sym => (col("$(c)_lo"), col(c), col("$(c)_hi")) for (sym, c) in KLEMS_SYMBOLS)
end
