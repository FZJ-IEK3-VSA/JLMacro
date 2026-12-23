# Baseline calibration, history: targets from a later year's table, hindcasts, priors from a fit.

"Items a history tool returns, a vector a BaselineSpec takes as it is, and the table it read."
struct HistoryVector{T} <: AbstractVector{T}
    "Targets or instruments read, which a BaselineSpec takes as they are."
    items::Vector{T}
    "One row per key read: its values, and why a row was skipped or dropped."
    table::DataFrame
end

Base.size(h::HistoryVector) = size(h.items)
Base.getindex(h::HistoryVector, i::Int) = h.items[i]
Base.IndexStyle(::Type{<:HistoryVector}) = IndexLinear()

function Base.show(io::IO, ::MIME"text/plain", h::HistoryVector{T}) where {T}
    print(io, "$(length(h.items)) $(nameof(T)) items read from history; table:\n")
    show(io, MIME"text/plain"(), h.table)
end

# the families of targets_from_data: what each reads, its key, and whether it needs a deflator
const HISTORY_FAMILIES = (
    value_added_shares = (kind = :share, key = :sector, valuation = "current prices"),
    output_shares = (kind = :share, key = :sector, valuation = "current prices"),
    household_shares = (kind = :share, key = :household, valuation = "current prices"),
    generation_mix = (kind = :share, key = :generator, valuation = "current prices"),
    co2 = (kind = :physical, key = :region, valuation = "kg, index on period 1"),
    employment = (kind = :physical, key = :region, valuation = "persons, index on period 1"),
    gdp = (kind = :volume, key = :region, valuation = "volume, deflated"),
    output = (kind = :volume, key = :sector, valuation = "volume, deflated"),
    consumption = (kind = :volume, key = :region, valuation = "volume, deflated"),
    labour_share = (kind = :ratio, key = :region, valuation = "current prices"),
    investment_share = (kind = :ratio, key = :region, valuation = "current prices"),
    government_share = (kind = :ratio, key = :region, valuation = "current prices"),
    trade_shares = (kind = :ratio, key = :region, valuation = "current prices"))
const HISTORY_DEFAULT = (:value_added_shares, :output_shares, :co2, :employment)
# the ratio families that read public or trade columns, recorded by region under regional agents
const HISTORY_PUBLIC = (:investment_share, :government_share, :trade_shares)
# a period count off an integer by more is not one
const HISTORY_PERIOD_TOL = PARAMETERS.baseline.history_period_tol
# the least prior sd prior_from_fit's sd = :spread gives, per period, in the instrument's unit
const HISTORY_SD_FLOOR = PARAMETERS.baseline.history_sd_floor
# what a producing attribution's targets assume: no duty, which stays where bought, no composites
const HISTORY_PRODUCING = (tariff = Dict{Tuple{String,String},Float64}(),
                           import_duty = Dict{String,Float64}(), cbam_regions = String[],
                           armington = (:none, :cell, :auto))
# a region's product moved by less by the tables' own public wedges is not noted
const HISTORY_TAKE_TOL = 1e-12
# a take less the duties it holds below zero by more, of the larger of the two, is short of them
const HISTORY_DUTY_ROOM_TOL = 1e-9
# origin volumes off the later table's values over origin prices by more, of a buyer's total
const HISTORY_ORIGIN_TOL = PARAMETERS.baseline.history_origin_tol

"A family option's value for `fam`: one for all, or a NamedTuple by family, `dflt` elsewhere."
function _hs_by_family(pre, what, v, fam, dflt, ok)
    x = v isa NamedTuple ? get(v, fam, dflt) : v
    if v isa NamedTuple
        bad = setdiff(keys(v), keys(HISTORY_FAMILIES))
        isempty(bad) || refuse(pre * "$what names $(join(bad, ", ")), not a family; name \
            families of $(join(keys(HISTORY_FAMILIES), ", "))")
    end
    ok(x) || refuse(pre * "$what for $fam is $(repr(x)); $(ok === _hs_sd_ok ?
        "give a finite sd of 0 or more, 0 for exact" : "give :absolute or :relative")")
    return x
end

_hs_sd_ok(x) = x isa Real && isfinite(x) && x >= 0
_hs_kind_ok(x) = x in BASELINE_VALUES.sd_kind

"Region r's sectors in table d."
_hs_sec(d, ri) = sectors_in(d, ri)

"Value added per sector at the valuation, as the sector accounts read it at the table's prices."
_hs_va(d, val) = val === :market ? d.l0 .+ d.kd0 .+ d.tax0 : d.l0 .+ d.kd0

"Region ri's product at current prices: value added, at market prices with final product taxes."
function _hs_gdp(d, ri, val)
    v = sum(_hs_va(d, val)[_hs_sec(d, ri)])
    # the consumer-tax take holds the public columns' wedges too
    return val === :market ? v + d.ctax0[ri] : v
end

"The product-tax wedge t of public column v in region ri, on its purchases and imports m."
function _hs_wedge(v, m, t, ri)
    bought = sum(x for x in view(v, :, ri) if x > 0; init = 0.0) + m[ri]
    return t[ri] / (1 - t[ri]) * bought
end

"A public column v of region ri at purchasers' prices: cells and imports, the wedge t on purchases."
_hs_public(v, m, t, ri) = sum(view(v, :, ri)) + m[ri] + _hs_wedge(v, m, t, ri)

"Origin region × buying region sums of cells c, sectors × regions."
_hs_by_origin(d, c) = [sum(c[i, x] for i in _hs_sec(d, ro); init = 0.0)
                       for ro in eachindex(d.regions), x in eachindex(d.regions)]

"Each origin's share of each buyer's column of o, origin × buyer; a column of zeros as it is."
function _hs_shares(o)
    s = sum(o; dims = 1)
    return [s[x] > 0 ? o[ro, x] / s[x] : 0.0 for ro in axes(o, 1), x in axes(o, 2)]
end

"A public column's origin shares, as the build fixes them from the base table's cells v."
function _hs_porig(d, v)
    o = _hs_by_origin(d, max.(v, 0.0))
    return [sum(o[:, x]) > 0 ? o[ro, x] / sum(o[:, x]) : Float64(ro == x) for ro in axes(o, 1),
            x in axes(o, 2)]
end

"Each buyer's public wedges in table d: its own, or the national take shared as build mm books it."
function _hs_wedges(d, d0 = d, mm = nothing, D = nothing)
    tw = [[_hs_wedge(v, m, t, x) for x in eachindex(d.regions)]
          for (v, m, t) in ((d.gov_r, d.m_g0, d.tg0), (d.inv_r, d.m_i0, d.ti0))]
    # a duty D on public purchases is raised where bought, the wedge's rest is the product tax
    D === nothing || (tw = [tw[1] .- D[:, 3], tw[2] .- D[:, 4]])
    (mm === nothing || mm.opts.public_agents === :regional) && return tw
    o = mm.opts
    fx = o.national_allocation === :value && has_external(o)
    # the national rate falls on each region's purchases with their duty
    return [(s = national_blocks(o, c) ? vec(sum(national_cells(v); dims = 1)) .+
                                         (fx ? national_imports(m) : 0.0) : d0.bhi_r;
             D === nothing || (s = s .+ D[:, k]);
             sum(w) .* s ./ sum(s))
            for (w, (v, m, c, k)) in zip(tw, ((d.gov_r, d.m_g0, :government, 3),
                                              (d.inv_r, d.m_i0, :investment, 4)))]
end

"Each region's market product in table d with final taxes by origin shares `orig`, or where bought."
function _hs_gdp_booked(d, d0, mm, orig, D = nothing)
    R = eachindex(d.regions)
    (tg, ti), (gw, iw) = _hs_wedges(d), _hs_wedges(d, d0, mm, D)
    # the households' take is the consumer-tax take less the table's public wedges
    hh = d.ctax0 .- tg .- ti
    # and less the duties D by user it holds, which stay with the buyer
    D === nothing || (hh = hh .- D[:, 1] .- D[:, 2] .- D[:, 5])
    va = _hs_va(d, :market)
    y(r) = orig === nothing ? hh[r] + gw[r] + iw[r] :
           sum(hh[x] * orig[1][r, x] + gw[x] * orig[2][r, x] + iw[x] * orig[3][r, x] for x in R)
    D === nothing && return [sum(va[_hs_sec(d, r)]) + y(r) for r in R]
    return [sum(va[_hs_sec(d, r)]) + sum(view(D, r, :)) + y(r) for r in R]
end

"The price index of origin sector i, later year over base year, from `origin_prices` x."
function _hs_origin_price(pre, x, d, i)
    if x isa AbstractDict
        x = Dict(String(a) => v for (a, v) in x)
        ks = sort!(collect(keys(x)))
        byr, bys = all(in(d.regions), ks), all(in(d.sectors), ks)
        byr || bys || refuse(pre * "origin_prices is keyed by $(join(ks, ", ")); key it by \
            origin region, or by sector, as named in the table")
        want = bys && !byr ? d.sectors[i] : d.regions[d.region_of[i]]
        haskey(x, want) || refuse(pre * "origin_prices has no entry for $want, whose goods the \
            households buy; give one for every $(bys && !byr ? "sector" : "region") they buy")
        x = x[want]
    end
    x isa Real && isfinite(x) && x > 0 || refuse(pre * "origin_prices for $(d.sectors[i]) is \
        $(repr(x)); give a positive number, or a Dict of them by origin region or by sector")
    return Float64(x)
end

"The households' purchases of table d by origin × buyer at base-year prices, each datum checked."
function _hs_origin_volumes(pre, d, prices, volumes)
    n, R = length(d.sectors), length(d.regions)
    v = max.(d.cons0, 0.0)
    qp = prices === nothing ? nothing :
         v ./ [any(>(0), view(v, i, :)) ? _hs_origin_price(pre, prices, d, i) : 1.0 for i in 1:n]
    volumes === nothing && return _hs_by_origin(d, qp)
    volumes isa AbstractMatrix{<:Real} || refuse(pre * "origin_volumes is a $(typeof(volumes)); \
        give a matrix of the households' purchases at base-year prices")
    cells = size(volumes) == (n, R)
    dims = join(size(volumes), " × ")
    cells || size(volumes) == (R, R) || refuse(pre * "origin_volumes is $dims, and the tables \
        have $n sectors and $R regions; give it as $n × $R, by sector and buying region, or \
        $R × $R, by origin and buying region")
    all(x -> isfinite(x) && x >= 0, volumes) || refuse(pre * "origin_volumes holds a negative or \
        non-finite value; give purchases of 0 or more")
    val = cells ? v : _hs_by_origin(d, v)
    lab(k) = cells ? "$(d.sectors[k[1]]) bought in $(d.regions[k[2]])" :
             "$(d.regions[k[1]])'s goods bought in $(d.regions[k[2]])"
    k = findfirst(k -> (volumes[k] > 0) != (val[k] > 0), CartesianIndices(val))
    k === nothing || refuse(pre * "origin_volumes has $(volumes[k]) for $(lab(Tuple(k))), \
        whose value in the later table is $(val[k]); give volumes for the purchases the later \
        table holds, of the same table")
    if qp !== nothing
        q = cells ? qp : _hs_by_origin(d, qp)
        tot = sum(q; dims = 1)
        k = findfirst(k -> abs(volumes[k] - q[k]) > HISTORY_ORIGIN_TOL * tot[k[2]],
                      CartesianIndices(q))
        k === nothing || refuse(pre * "origin_volumes has $(volumes[k]) for $(lab(Tuple(k))), \
            and the later table's value over origin_prices gives $(q[k]), apart beyond rounding; \
            give one of them, or both from one source")
    end
    return cells ? _hs_by_origin(d, Float64.(volumes)) : Float64.(volumes)
end

"The cells of table d a build's regional composites pool: each user's in armington_scope."
function _hs_pool(d, opts)
    sc, reg = arm_scope(opts), opts.armington === :region
    o = copy(d.cons0)
    if reg && :intermediate in sc
        for j in axes(d.Z0, 2), i in axes(d.Z0, 1)
            d.Z0[i, j] > 0 && (o[i, d.region_of[j]] += d.Z0[i, j])
        end
    end
    # a public column pools its purchases, a negative cell being a release
    for (v, c) in ((d.gov_r, :government), (d.inv_r, :investment), (d.invnt_r, :inventory))
        reg && c in sc && (o .+= public_cells(v, opts.public_agents === :regional))
    end
    return o
end

"Households' purchases in table d through build mm's composites at base-year prices, by origin."
function _hs_pooled(pre, d, mm, prices)
    o, v = _hs_pool(d, mm.opts), zeros(size(d.cons0))
    for x in axes(o, 2), g in unique(d.base_of)
        I = [i for i in eachindex(d.sectors) if d.base_of[i] == g && o[i, x] > 0]
        isempty(I) && continue
        # the households' share of the composite, which buys each origin in the pool's mix
        th = sum(d.cons0[i, x] for i in I) / sum(o[i, x] for i in I)
        for i in I
            v[i, x] = th * o[i, x] / (prices === nothing ? 1.0 :
                                      _hs_origin_price(pre, prices, d, i))
        end
    end
    return _hs_by_origin(d, v)
end

"Each buying region's duty take by user from `duty_take` x for table d, regions × DUTY_USERS."
function _hs_duty_take(pre, d, mm, x, what)
    us = duty_users(mm.d, mm.opts)
    x === nothing && refuse(pre * "$what; give duty_take, the later year's duties by user \
        ($(join(us, ", "))), each a Dict by buying region")
    x isa NamedTuple || refuse(pre * "duty_take is a $(typeof(x)); give a NamedTuple by user \
        ($(join(DUTY_USERS, ", "))) of Dicts by buying region")
    bad = setdiff(keys(x), DUTY_USERS)
    isempty(bad) || refuse(pre * "duty_take names $(join(bad, ", ")), not a user; name users \
        of $(join(DUTY_USERS, ", "))")
    miss = setdiff(us, keys(x))
    isempty(miss) || refuse(pre * "duty_take has no $(join(miss, ", ")), whose purchases this \
        build levies a duty on; give each of $(join(us, ", ")), 0 where none")
    D = zeros(length(d.regions), length(DUTY_USERS))
    for (k, v) in pairs(x)
        c = findfirst(==(k), DUTY_USERS)
        v isa AbstractDict || refuse(pre * "duty_take.$k is a $(typeof(v)); give a Dict by \
            buying region")
        v = Dict(String(a) => b for (a, b) in v)
        out = sort!(collect(setdiff(keys(v), d.regions)))
        isempty(out) || refuse(pre * "duty_take.$k names $(join(out, ", ")), not a region of \
            the tables; key it by the regions $(join(d.regions, ", "))")
        for (ri, r) in enumerate(d.regions)
            haskey(v, r) || refuse(pre * "duty_take.$k has no entry for $r; give one for every \
                region, 0 where none")
            v[r] isa Real && isfinite(v[r]) || refuse(pre * "duty_take.$k for $r is \
                $(repr(v[r])); give a finite number")
            D[ri, c] = v[r]
        end
        k in us || all(iszero, view(D, :, c)) || refuse(pre * "duty_take.$k is not 0, and \
            this build levies no duty on its purchases; give 0, or the build with the duty")
    end
    _hs_duty_room(pre, d, D)
    return D
end

"Refuse a take of table d too small for the duties D by user it holds, naming where they sit."
function _hs_duty_room(pre, d, D)
    tg, ti = _hs_wedges(d)
    hh = "the duties on intermediate, household and inventory purchases in ctax0"
    takes = (("consumer-tax take less the public wedges", hh, d.ctax0 .- tg .- ti,
              D[:, 1] .+ D[:, 2] .+ D[:, 5]),
             ("government column's wedge", "the duty on government purchases in tg0", tg, D[:, 3]),
             ("investment column's wedge", "the duty on investment purchases in ti0", ti, D[:, 4]))
    for (what, conv, w, x) in takes, (r, reg) in enumerate(d.regions)
        short = w[r] - x[r] < -HISTORY_DUTY_ROOM_TOL * max(abs(w[r]), abs(x[r]))
        x[r] > 0 && short && refuse(pre * "the later table's $what in $reg is $(w[r]), short of \
            the $(x[r]) of duties duty_take places there; a table holds $conv, so give a table \
            whose take holds them, or the duties of this one")
    end
    return nothing
end

"The duty options a product booked with the duty take assumes: the build's, or none read."
_hs_duty_assumed(mm, D) = D === nothing ? (;) :
    (tariff = copy(mm.opts.tariff), import_duty = copy(mm.opts.import_duty),
     cbam_regions = copy(mm.opts.cbam_regions))

"The public columns' cells the build reads origins from: netted where its national agents nest."
_hs_origin_cells(v, c, mm) = mm !== nothing && national_blocks(mm.opts, c) ? national_cells(v) : v

"Each region's product in tables d0 and d1 where build mm moves the final taxes; else `nothing`."
function _hs_products(pre, d0, d1, mm, fams, attribution, origin_prices, origin_volumes,
                      duty_take)
    isempty(fams) && return nothing
    taxed = any(d -> any(!=(0), d.tg0) || any(!=(0), d.ti0), (d0, d1))
    nat = mm !== nothing && mm.opts.public_agents === :national && taxed
    us = mm === nothing ? Symbol[] : duty_users(mm.d, mm.opts)
    if attribution === :consuming
        nat || return nothing
        # a duty on public purchases is booked where bought, the national take by a key
        D = any(in(us), (:government, :investment)) ? _hs_duty_take(pre, d1, mm, duty_take,
            "$(join(fams, ", ")) under national agents share their product tax by a key, and \
            this build's duty on public purchases stays where it is bought") : nothing
        Ds = (D === nothing ? nothing : zero(D), D)
        y = Tuple(_hs_gdp_booked(d, d0, mm, nothing, x) for (d, x) in zip((d0, d1), Ds))
        return (y..., _hs_take_notes(d0, d1, mm, nothing, y, Ds), _hs_duty_assumed(mm, D))
    end
    why = "under tax_attribution = :producing move the households' product taxes to the \
        regions whose goods carry them, by purchases at base-year prices"
    origin_prices === nothing && origin_volumes === nothing && refuse(pre * "$(join(fams, ", ")) \
        $why, which the later table holds at its own prices; give origin_prices, each \
        origin's price in the later year over the base year's, or origin_volumes, those \
        purchases at base-year prices")
    # households buying regional composites take the origin mix of all the composite's users
    comp = mm !== nothing && mm.opts.armington === :region && consumption_composites(mm.opts)
    comp && origin_volumes !== nothing && refuse(pre * "origin_volumes gives the households' own \
        origin mix, and under armington = :region they buy composites whose mix pools " *
        "every user in armington_scope; give origin_prices alone, and the pool is read off \
        the later table")
    mm === nothing && duty_take !== nothing && refuse(pre * "duty_take places duties by the \
        users a build levies them on; pass the build the targets are for")
    # a duty is raised where bought, which the households' volumes do not move
    D = isempty(us) && duty_take === nothing ? nothing : _hs_duty_take(pre, d1, mm, duty_take,
        "$(join(fams, ", ")) $why, and this build's duties stay where they are bought")
    isempty(us) && (D = nothing)
    go = _hs_porig(d0, _hs_origin_cells(d0.gov_r, :government, mm))
    io = _hs_porig(d0, _hs_origin_cells(d0.inv_r, :investment, mm))
    q0 = comp ? _hs_pooled(pre, d0, mm, nothing) : _hs_by_origin(d0, max.(d0.cons0, 0.0))
    q1 = comp ? _hs_pooled(pre, d1, mm, origin_prices) :
         _hs_origin_volumes(pre, d1, origin_prices, origin_volumes)
    orig = ((_hs_shares(q0), go, io), (_hs_shares(q1), go, io))
    Ds = (D === nothing ? nothing : zero(D), D)
    y = Tuple(_hs_gdp_booked(d, d0, mm, o, x) for (d, o, x) in zip((d0, d1), orig, Ds))
    return (y..., nat ? _hs_take_notes(d0, d1, mm, orig, y, Ds) : fill("", length(d0.regions)),
            _hs_duty_assumed(mm, D))
end

"Per region, where national agents share the public take by a key the tables' wedges differ from."
function _hs_take_notes(d0, d1, mm, orig, y, Ds = (nothing, nothing))
    key = national_blocks(mm.opts, :government) ? "their purchases by region" : "the income key"
    gap = [maximum(abs(_hs_gdp_booked(d, d0, nothing, o, D)[r] / x[r] - 1)
                   for (d, o, x, D) in zip((d0, d1), something(orig, (nothing, nothing)), y, Ds))
           for r in eachindex(d0.regions)]
    return [g <= HISTORY_TAKE_TOL ? "" : "national agents share the public take by $key; the \
            tables' own regional wedges would move this product by $(round(g; sigdigits = 3))"
            for g in gap]
end

"Region ri's household, public, investment and inventory spending at purchasers' prices."
_hs_spend(d, ri) = (d.c0_r[ri], _hs_public(d.gov_r, d.m_g0, d.tg0, ri),
                    _hs_public(d.inv_r, d.m_i0, d.ti0, ri),
                    sum(view(d.invnt_r, :, ri)) + d.m_n0[ri])

"Region ri's exports and imports: its goods bought across its border, and the goods it buys there."
function _hs_trade(d, ri)
    J = _hs_sec(d, ri)
    fd = (d.cons0, d.gov_r, d.inv_r, d.invnt_r)
    use(i, rb) = sum(m[i, rb] for m in fd) + sum(view(d.Z0, i, _hs_sec(d, rb)); init = 0.0)
    out = [rb for rb in eachindex(d.regions) if rb != ri]
    x = sum(use(i, rb) for i in J for rb in out; init = 0.0) +
        sum(v for v in view(d.exp0, J) if v > 0; init = 0.0)
    m = sum(use(i, ri) for i in setdiff(eachindex(d.sectors), J); init = 0.0) +
        sum(view(d.imp0, J)) + d.m_c0[ri] + d.m_g0[ri] + d.m_i0[ri] + d.m_n0[ri]
    return x, m
end

"The system's exports and imports: its goods sold outside the model's regions, and bought there."
_hs_outer(d) = (sum(v for v in d.exp0 if v > 0; init = 0.0),
                sum(d.imp0) + sum(d.m_c0) + sum(d.m_g0) + sum(d.m_i0) + sum(d.m_n0))

"A ratio family's readouts and values for the whole system of table d, the agg frame's columns."
function _hs_agg_items(fam, d, val, share_of)
    R = eachindex(d.regions)
    col(c) = readout(:agg, c)
    den = (col(:gdp_nominal), sum(_hs_gdp(d, ri, val) for ri in R))
    fam === :labour_share &&
        return [(readout_ratio(readout(:regional, :compensation_nominal; region = :all), den[1]),
                 sum(d.l0) / den[2])]
    if fam === :trade_shares
        x, m = _hs_outer(d)
        return [(readout_ratio(col(:exports_nominal), den[1]), x / den[2]),
                (readout_ratio(col(:imports_nominal), den[1]), m / den[2])]
    end
    c, g, i, n = (sum(x) for x in zip((_hs_spend(d, ri) for ri in R)...))
    share_of === :absorption &&
        (den = (readout_sum(col(:consumption_nominal), col(:government_nominal),
                            col(:investment_nominal), col(:inventories_nominal);
                            label = "absorption at current prices, world"), c + g + i + n))
    fam === :investment_share && return [(readout_ratio(col(:investment_nominal), den[1]),
                                          i / den[2])]
    return [(readout_ratio(col(:government_nominal), den[1]), g / den[2])]
end

"A ratio family's readouts and values in region ri of table d (0: the system), its product y."
function _hs_ratio_items(fam, d, ri, val, share_of, y = ri == 0 ? 0.0 : _hs_gdp(d, ri, val))
    ri == 0 && return _hs_agg_items(fam, d, val, share_of)
    r = d.regions[ri]
    col(c) = readout(:regional, c; region = r)
    den = (col(:gdp_nominal), y)
    fam === :labour_share &&
        return [(readout_ratio(col(:compensation_nominal), den[1]),
                 sum(view(d.l0, _hs_sec(d, ri))) / den[2])]
    if fam === :trade_shares
        x, m = _hs_trade(d, ri)
        return [(readout_ratio(col(:exports_nominal), den[1]), x / den[2]),
                (readout_ratio(col(:imports_nominal), den[1]), m / den[2])]
    end
    c, g, i, n = _hs_spend(d, ri)
    share_of === :absorption &&
        (den = (readout_sum(col(:consumption_nominal), col(:government_nominal),
                            col(:investment_nominal), col(:inventories_nominal);
                            label = "absorption at current prices, $r"), c + g + i + n))
    fam === :investment_share && return [(readout_ratio(col(:investment_nominal), den[1]),
                                          i / den[2])]
    return [(readout_ratio(col(:government_nominal), den[1]), g / den[2])]
end

"The run options family `fam`'s values assume at `level`: valuation, taxes, Armington, duties."
function _hs_assumes(fam, val, share_of, level = :regional, attribution = :consuming, arm = (),
                     dty = (;))
    fam === :value_added_shares && return (gdp_valuation = val,)
    gdp = fam in (:gdp, :labour_share, :trade_shares) ||
          fam in (:investment_share, :government_share) && share_of === :gdp
    gdp || return (;)
    # the system's product holds every final tax whatever the attribution
    level === :aggregate && return (gdp_valuation = val,)
    val === :market && attribution === :producing &&
        return (gdp_valuation = :market, tax_attribution = :producing,
                merge(HISTORY_PRODUCING, dty)...,
                armington = (HISTORY_PRODUCING.armington..., arm...))
    # a producing attribution moves the product's final taxes to where the goods are made
    return val === :market ? (gdp_valuation = :market, tax_attribution = attribution, dty...) :
           (gdp_valuation = :factor_cost,)
end

"The level ratio family `fam` is read at: `level`, or under :auto as the build `mm` records it."
function _hs_level(pre, fam, level, mm)
    level in TARGETS_FROM_DATA_VALUES.level || refuse(pre * "unknown level $(repr(level)); \
        pick from :auto, :regional, :aggregate")
    pub = mm === nothing ? nothing : mm.opts.public_agents === :regional
    fam in HISTORY_PUBLIC || return level === :auto ? :regional : level
    level === :auto && return pub === true ? :regional : :aggregate
    level === :regional && pub === false && refuse(pre * "$fam at level = :regional reads each \
        region's public or trade columns, which this build's national agents do not record; \
        build with ModelOptions(public_agents = :regional), or set level = :aggregate")
    return level
end

"The position of `x` in `pool`, refused where it is not there."
function _hs_at(pre, what, x, pool)
    i = x isa Integer ? (x in pool ? Int(x) : nothing) : findfirst(==(x), pool)
    i === nothing && refuse(pre * "$what $(repr(x)) is not here; pick from \
        $(join(repr.(collect(pool)), ", "))")
    return i
end

"Generators of region ri by their names, as the generation nest reads them."
_hs_gens(d, ri) = [j for j in _hs_sec(d, ri)
                   if startswith(replace(d.sectors[j], r"^[^:\s]+:" => ""), GM_PREFIX)]

"The wholes of a share family in table d: per whole, its label, parts and each part's value."
function _hs_wholes(fam, d, ri, val)
    r = d.regions[ri]
    if fam === :household_shares
        J = [i for i in eachindex(d.sectors) if d.cons0[i, ri] > 0]
        return [(r, J, d.cons0[:, ri])]
    elseif fam === :generation_mix
        J = _hs_gens(d, ri)
        return [(r, J, d.x0)]
    end
    return [(r, _hs_sec(d, ri), fam === :output_shares ? d.x0 : _hs_va(d, val))]
end

"The readout of a share's part and whole."
function _hs_share_readout(fam, d, ri, j, J)
    s, r = d.sectors[j], d.regions[ri]
    fam === :household_shares &&
        return readout_household_share(r, s; prices = :current, basis = :origins)
    c = fam === :value_added_shares ? :value_added_nominal : :gross_output_nominal
    whole = fam === :generation_mix ? readout(:sectoral, c; sector = d.sectors[J]) :
            readout(:sectoral, c; region = r)
    return readout_share(readout(:sectoral, c; sector = s), whole)
end

"An index family's keys in table d: per key its label, its readout and its value; y the product."
function _hs_index_items(fam, d, ri, val, y = _hs_gdp(d, ri, val))
    r = d.regions[ri]
    ix(c) = readout_index(readout(:regional, c; region = r))
    fam === :co2 && return [(r, ix(:co2), sum(d.co2[_hs_sec(d, ri)]) + d.co2_hh[ri])]
    fam === :employment && return [(r, ix(:heads), sum(d.emp0_skill[_hs_sec(d, ri), :]))]
    fam === :gdp && return [(r, ix(:gdp), y)]
    fam === :consumption && return [(r, ix(:consumption), d.c0_r[ri])]
    return [(d.sectors[j], readout_index(readout(:sectoral, :gross_output; sector = d.sectors[j])),
             d.x0[j]) for j in _hs_sec(d, ri)]
end

"The deflator of key `k` (a region or a sector of region r) from the family's `deflator`."
function _hs_deflator(pre, defl, fam, k, r, d)
    x = defl isa NamedTuple ? get(defl, fam, nothing) : defl
    x === nothing && refuse(pre * "$fam is a volume, which the later table holds at its own \
        prices; give deflator, the later year's price level over the base year's")
    if x isa AbstractDict
        x = Dict(String(a) => v for (a, v) in x)
        ks = sort!(collect(keys(x)))
        byr, bys = all(in(d.regions), ks), all(in(d.sectors), ks)
        byr || bys || refuse(pre * "deflator for $fam is keyed by $(join(ks, ", ")); key it by \
            region, or by sector for a sector family, as named in the table")
        bys && !byr && HISTORY_FAMILIES[fam].key !== :sector && refuse(pre * "$fam is \
            regional, and its deflator is keyed by sector; key it by region, or give one number")
        want = bys && !byr ? k : r
        haskey(x, want) || refuse(pre * "deflator for $fam has no entry for $want; give one for \
            every $(bys && !byr ? "sector" : "region") read")
        x = x[want]
    end
    x isa Real && isfinite(x) && x > 0 || refuse(pre * "deflator for $fam is $(repr(x)); give a \
        positive number, or a Dict of them by region or by sector")
    return Float64(x)
end

"Refuse two tables that do not share one classification and one unit, naming the fix."
function _hs_same(pre, d0, d1)
    for (f, w) in ((:regions, "regions"), (:sectors, "sectors"), (:skills, "skill tiers"))
        a, b = getfield(d0, f), getfield(d1, f)
        a == b && continue
        diff = unique([setdiff(a, b); setdiff(b, a)])
        refuse(pre * "the two tables differ in their $w$(isempty(diff) ? " (order)" :
            ": $(join(diff, ", "))"); load both years with one classification, the same \
            aggregation and skill_groups")
    end
    d0.scale == d1.scale || refuse(pre * "the tables are loaded with scale $(d0.scale) and \
        $(d1.scale); load both with one scale")
    return nothing
end

"The target period of `years` at `period` years a period, refused unless a whole number from 2."
function _hs_period(pre, years, period)
    years isa Real && isfinite(years) && years > 0 || refuse(pre * "years = $(repr(years)); \
        give the positive number of years from the base table to the later one")
    period isa Real && isfinite(period) && period > 0 || refuse(pre * "period = \
        $(repr(period)); give the positive length of a model period in years")
    x = 1 + years / period
    k = round(Int, x)
    abs(x - k) <= HISTORY_PERIOD_TOL || refuse(pre * "years = $years at period = $period years \
        a period puts the later table at period $x, between two periods; give years a whole \
        number of periods")
    return k
end

"Targets read from a later table `d1` of the base table `d0`'s classification, for build `mm`."
function targets_from_data(d0::MacroData, d1::MacroData, mm = nothing; years,
                           period = TARGETS_FROM_DATA_DEFAULTS.period,
                           families = TARGETS_FROM_DATA_DEFAULTS.families,
                           deflator = TARGETS_FROM_DATA_DEFAULTS.deflator,
                           path = TARGETS_FROM_DATA_DEFAULTS.path,
                           sd = TARGETS_FROM_DATA_DEFAULTS.sd,
                           sd_kind = TARGETS_FROM_DATA_DEFAULTS.sd_kind,
                           interpolated_sd = TARGETS_FROM_DATA_DEFAULTS.interpolated_sd,
                           interpolated_sd_kind = TARGETS_FROM_DATA_DEFAULTS.interpolated_sd_kind,
                           valuation = TARGETS_FROM_DATA_DEFAULTS.valuation,
                           share_rows = TARGETS_FROM_DATA_DEFAULTS.share_rows,
                           regions = TARGETS_FROM_DATA_DEFAULTS.regions,
                           share_of = TARGETS_FROM_DATA_DEFAULTS.share_of,
                           level = TARGETS_FROM_DATA_DEFAULTS.level,
                           tax_attribution = TARGETS_FROM_DATA_DEFAULTS.tax_attribution,
                           origin_prices = TARGETS_FROM_DATA_DEFAULTS.origin_prices,
                           origin_volumes = TARGETS_FROM_DATA_DEFAULTS.origin_volumes,
                           duty_take = TARGETS_FROM_DATA_DEFAULTS.duty_take)
    pre = "targets_from_data: "
    mm === nothing || mm isa MacroModel || refuse(pre * "the third argument is a \
        $(typeof(mm)); give the MacroModel the targets are for, or leave it out")
    _hs_same(pre, d0, d1)
    # a duty at the benchmark: period 1 levies what the base table does not hold
    bm = mm === nothing ? String[] : [sort!([repr(k) for (k, v) in mm.opts.tariff if v != 0]);
                                      sort!([repr(k) for (k, v) in mm.opts.import_duty if v != 0])]
    isempty(bm) || refuse(pre * "this build levies $(join(bm, ", ")) at the benchmark, so \
        period 1 is not the base table; declare the duties at 0 and raise them from period 2 \
        by DynOptions.tariff or import_duty")
    T = _hs_period(pre, years, period)
    tv = TARGETS_FROM_DATA_VALUES
    for (v, w, vals) in ((path, "path", tv.path), (valuation, "valuation", tv.valuation),
                         (share_rows, "share_rows", tv.share_rows),
                         (share_of, "share_of", tv.share_of), (level, "level", tv.level),
                         (tax_attribution, "tax_attribution", tv.tax_attribution))
        v in vals || refuse(pre * "unknown $w $(repr(v)); pick from $(join(repr.(vals), ", "))")
    end
    fs = families === :default ? collect(HISTORY_DEFAULT) :
         families isa Symbol ? [families] :
         families isa AbstractVector{Symbol} ? unique(families) :
         refuse(pre * "families = $(repr(families)); give :default, a family or a vector of them")
    isempty(fs) && refuse(pre * "families names none; give at least one")
    bad = setdiff(fs, keys(HISTORY_FAMILIES))
    isempty(bad) || refuse(pre * "unknown families $(join(bad, ", ")); pick from \
        $(join(keys(HISTORY_FAMILIES), ", "))")
    ris = regions === :all ? collect(eachindex(d0.regions)) :
          [_hs_at(pre, "region", String(r), d0.regions)
           for r in (regions isa AbstractString ? [regions] : regions)]
    dflt = families === :default
    lvl(fam) = HISTORY_FAMILIES[fam].kind === :ratio ? _hs_level(pre, fam, level, mm) : :regional
    if :trade_shares in fs
        xs = lvl(:trade_shares) === :aggregate ? eachindex(d0.sectors) :
             reduce(vcat, [_hs_sec(d0, ri) for ri in ris])
        for (nm, d) in (("base", d0), ("later", d1)), i in xs
            d.exp0[i] < 0 && refuse(pre * "the $nm table exports $(d.sectors[i]) at \
                $(d.exp0[i]), and the model's rest of the world buys a sector's exports only \
                where positive; net the cell against the sector's imports, or leave \
                trade_shares out")
        end
    end
    # each region's market product where the build books final taxes off the buyer's take
    reads(fam) = haskey(_hs_assumes(fam, valuation, share_of, lvl(fam)), :tax_attribution)
    yp = valuation === :factor_cost ? nothing :
         _hs_products(pre, d0, d1, mm, filter(reads, fs), tax_attribution, origin_prices,
                      origin_volumes, duty_take)
    y(k, ri) = yp === nothing || ri == 0 ? () : (yp[k][ri],)
    # regional composites the households do not buy through leave their origin mix exact
    arm = mm !== nothing && mm.opts.armington === :region ?
          ((armington = :region, armington_scope = arm_scope(mm.opts)),) : ()
    nt(fam, ri) = yp === nothing || ri == 0 || !reads(fam) ? "" : yp[3][ri]
    tg = Target[]
    tab = DataFrame(target = Int[], family = Symbol[], label = String[], readout = String[],
                    period = Int[],
                    base = Float64[], later = Float64[], deflator = Float64[], value = Float64[],
                    kind = Symbol[], sd = Float64[], sd_kind = Symbol[], valuation = String[],
                    assumes = String[], note = String[])
    for fam in fs
        f = HISTORY_FAMILIES[fam]
        s = _hs_by_family(pre, "sd", sd, fam, 0.0, _hs_sd_ok)
        sk = _hs_by_family(pre, "sd_kind", sd_kind, fam, :absolute, _hs_kind_ok)
        si = interpolated_sd === nothing ? s :
             _hs_by_family(pre, "interpolated_sd", interpolated_sd, fam, s, _hs_sd_ok)
        sik = interpolated_sd_kind === nothing ? sk :
              _hs_by_family(pre, "interpolated_sd_kind", interpolated_sd_kind, fam, sk,
                            _hs_kind_ok)
        lv = lvl(fam)
        # every value reads period 1 as the base table
        asm = (; _hs_assumes(fam, valuation, share_of, lv, tax_attribution, arm,
                             yp === nothing ? (;) : yp[4])..., period_one = :base_table)
        atext = join([v isa Tuple ? "$k in $(join(repr.(v), ", "))" :
                      (v isa AbstractVecOrMat || v isa AbstractDict) && isempty(v) ? "no $k" :
                      "$k = $(repr(v))" for (k, v) in pairs(asm)], ", ")
        skip(lab, b, l, why) = push!(tab, (0, fam, "$fam: $lab", "", T, b, l, NaN, NaN, :skipped,
                                           NaN, sk, f.valuation, atext, why))
        # the observed target, and under a geometric path its interpolated rows
        function add(lab, ro, b, l, df, vT, at, note = "")
            lab = "$fam: $lab"
            push!(tg, Target(readout = ro, periods = [T], values = [vT], sd = s, sd_kind = sk,
                             label = lab, assumes = asm))
            push!(tab, (length(tg), fam, lab, ro.label, T, b, l, df, vT, :observed, s, sk,
                        f.valuation, atext, note))
            (path === :endpoint || T == 2) && return
            ps = 2:(T - 1)
            push!(tg, Target(readout = ro, periods = ps, values = at.(ps), sd = si,
                             sd_kind = sik, label = "$lab, interpolated", assumes = asm))
            for t in ps
                push!(tab, (length(tg), fam, "$lab, interpolated", ro.label, t, b, l, df, at(t),
                            :interpolated, si, sik, f.valuation, atext, ""))
            end
        end
        lam(t) = (t - 1) / (T - 1)
        for ri in (lv === :aggregate ? [0] : ris)
            r = ri == 0 ? "" : d0.regions[ri]
            if f.kind === :share
                w0, w1 = _hs_wholes(fam, d0, ri, valuation), _hs_wholes(fam, d1, ri, valuation)
                for ((wl, J0, v0), (_, J1, v1)) in zip(w0, w1)
                    J = sort!(union(J0, J1))
                    if fam === :generation_mix && length(J) < 2
                        skip("$wl", NaN, NaN, "fewer than two generators by name")
                        continue
                    end
                    W0, W1 = sum(v0[J]), sum(v1[J])
                    if !(W0 > 0 && W1 > 0)
                        skip("$wl", W0, W1, "the whole is not positive in both tables")
                        continue
                    end
                    live = [j for j in J if v0[j] != 0 || v1[j] != 0]
                    s0, s1 = v0[live] ./ W0, v1[live] ./ W1
                    geo = path === :geometric && T > 2
                    geo && any(x -> x < 0, [s0; s1]) && refuse(pre * "$fam of $wl has a negative \
                        share, which a geometric path cannot take; set path = :endpoint")
                    # the geometric path of each share, renormalised so a period's shares add to one
                    sh(t) = (x = s0 .^ (1 - lam(t)) .* s1 .^ lam(t); x ./ sum(x))
                    drop = share_rows === :drop_largest ? live[argmax(s0)] : 0
                    for (k, j) in enumerate(live)
                        j == drop && continue
                        ro = _hs_share_readout(fam, d0, ri, j, J)
                        add(ro.label, ro, s0[k], s1[k], NaN, s1[k], t -> sh(t)[k])
                    end
                    drop == 0 || skip("$(d0.sectors[drop]) in $wl", s0[argmax(s0)],
                                      s1[argmax(s0)], "the largest share, which the others set")
                end
            elseif f.kind === :ratio
                for ((ro, b), (_, l)) in zip(_hs_ratio_items(fam, d0, ri, valuation, share_of,
                                                             y(1, ri)...),
                                             _hs_ratio_items(fam, d1, ri, valuation, share_of,
                                                             y(2, ri)...))
                    if !(b > 0 && l > 0)
                        skip(ro.label, b, l, ri == 0 && fam === :trade_shares ? "the system \
                            trades nothing outside the model's regions in both tables; read \
                            trade per region, by level = :regional, " * "or by level = :auto \
                            on a build with public_agents = :regional, or give tables whose \
                            rest of the world lies outside the model's regions" :
                            "not positive in both tables")
                        continue
                    end
                    add(ro.label, ro, b, l, NaN, l, t -> b^(1 - lam(t)) * l^lam(t), nt(fam, ri))
                end
            else
                for ((k, ro, b), (_, _, l)) in zip(_hs_index_items(fam, d0, ri, valuation,
                                                                   y(1, ri)...),
                                                   _hs_index_items(fam, d1, ri, valuation,
                                                                   y(2, ri)...))
                    if fam === :employment && b == 0 && l == 0
                        skip(k, b, l, "the tables carry no employment in persons")
                        continue
                    end
                    if !(b > 0 && l > 0)
                        skip(k, b, l, "not positive in both tables, so no index on period 1")
                        continue
                    end
                    df = f.kind === :volume ? _hs_deflator(pre, deflator, fam, k, r, d0) : NaN
                    v = l / b / (f.kind === :volume ? df : 1.0)
                    add(ro.label, ro, b, l, df, v, t -> v^lam(t), nt(fam, ri))
                end
            end
        end
        why = unique(tab.note[(tab.family .=== fam) .& (tab.kind .=== :skipped)])
        dflt || any(==(fam), tab.family[tab.kind .!== :skipped]) || refuse(pre * "$fam reads \
            nothing in these tables: $(join(why, "; ")); drop it, or give tables that carry it")
    end
    isempty(tg) && refuse(pre * "no target read: every row of $(join(fs, ", ")) is skipped, as \
        the table says; pick families the tables carry")
    return HistoryVector(tg, tab)
end

"A target's family: the name before the first colon of its label, as targets_from_data writes it."
function _hs_family(tg::Target)
    tg.label isa AbstractString || return nothing
    i = findfirst(':', tg.label)
    i === nothing && return nothing
    f = Symbol(tg.label[1:prevind(tg.label, i)])
    return f in keys(HISTORY_FAMILIES) ? f : nothing
end

"The rows (target, period) of `spec` a selector picks: indices, a family, periods, a predicate."
function _hs_pick(pre, what, sel, spec, rows)
    n = length(spec.targets)
    tgs(ix) = (all(i -> 1 <= i <= n, ix) || refuse(pre * "$what = $(repr(sel)) names a target \
        outside 1:$n; give indices of spec.targets"); Set(r for r in rows if r[1] in ix))
    fam(v) = (fs = v isa Symbol ? [v] : collect(v);
              bad = setdiff(fs, keys(HISTORY_FAMILIES));
              isempty(bad) || refuse(pre * "$what names unknown families $(join(bad, ", ")); \
                  pick from $(join(keys(HISTORY_FAMILIES), ", "))");
              Set(r for r in rows if _hs_family(spec.targets[r[1]]) in fs))
    sel isa Integer && return tgs([sel])
    sel isa AbstractVector{<:Integer} && return tgs(sel)
    sel isa Symbol && return fam(sel)
    sel isa Function && return Set(r for r in rows if sel(spec.targets[r[1]], r[2]) === true)
    if sel isa NamedTuple && !isempty(sel)
        bad = setdiff(keys(sel), (:targets, :family, :periods))
        isempty(bad) || refuse(pre * "$what takes targets, family and periods, and names \
            $(join(bad, ", ")); select by those")
        out = Set(rows)
        haskey(sel, :targets) && intersect!(out, tgs(collect(sel.targets)))
        haskey(sel, :family) && intersect!(out, fam(sel.family))
        haskey(sel, :periods) && intersect!(out, Set(r for r in rows if r[2] in sel.periods))
        return out
    end
    refuse(pre * "$what = $(repr(sel)); give target indices, a family, a NamedTuple of targets, \
        family and periods, or a function (target, period) -> Bool")
end

"Target `tg` on the periods `ps` of its own, with their values and sd."
function _hs_cut(tg, ps, lab)
    pre = "target \"$lab\": "
    v = _bl_per_period(pre, "values", tg.values, length(tg.periods))
    s = _bl_per_period(pre, "sd", tg.sd, length(tg.periods))
    k = [findfirst(==(t), tg.periods) for t in ps]
    return Target(readout = tg.readout, periods = ps, values = v[k], sd = s[k],
                  sd_kind = tg.sd_kind, label = tg.label, assumes = tg.assumes), v[k], s[k]
end

"Fit `spec` on some of its targets and predict the others, against the run at the prior."
function hindcast(mm, dyn, spec::BaselineSpec; hold_out, fit_on = HINDCAST_DEFAULTS.fit_on,
                  prior = HINDCAST_DEFAULTS.prior, start = HINDCAST_DEFAULTS.start,
                  license = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
    pre = "hindcast: "
    prior isa Bool || refuse(pre * "prior = $(repr(prior)); give true to run the targets at \
        the prior, or false")
    isempty(spec.targets) && refuse(pre * "the spec has no target; give targets to split")
    for tg in spec.targets
        tg.periods isa AbstractVector{<:Integer} || refuse(pre * "target periods = \
            $(repr(tg.periods)); give a vector or range of periods")
    end
    # a held target is read as a watch, which the design checks against nothing it assumes
    for tg in spec.targets
        _bl_assumes(pre * "target \"$(something(tg.label, tg.readout.label))\": ", tg.assumes,
                    mm, dyn)
    end
    rows = [(i, t) for (i, tg) in enumerate(spec.targets) for t in tg.periods]
    out = _hs_pick(pre, "hold_out", hold_out, spec, rows)
    on = fit_on === nothing ? setdiff(Set(rows), out) : _hs_pick(pre, "fit_on", fit_on, spec, rows)
    isempty(out) && refuse(pre * "hold_out selects no target row; select at least one")
    isempty(on) && refuse(pre * "no target row is left to fit on; hold out fewer")
    both = intersect(out, on)
    isempty(both) || refuse(pre * "fit_on and hold_out both select $(length(both)) rows, e.g. \
        target $(first(both)[1]) in period $(first(both)[2]); select each row on one side")
    keep, held, obs = Target[], Watch[], Tuple{Int,Int,String,Float64,Float64,Symbol}[]
    for (i, tg) in enumerate(spec.targets)
        lab = something(tg.label, tg.readout.label)
        pf = [t for t in tg.periods if (i, t) in on]
        isempty(pf) || push!(keep, _hs_cut(tg, pf, lab)[1])
        ph = [t for t in tg.periods if (i, t) in out]
        isempty(ph) && continue
        _, v, s = _hs_cut(tg, ph, lab)
        push!(held, Watch(tg.readout; periods = ph, label = lab))
        append!(obs, [(i, t, lab, v[k], s[k], tg.sd_kind) for (k, t) in enumerate(ph)])
    end
    sp = _bs_spec(spec; targets = keep, watch = [spec.watch; held])
    f = fit_baseline(sp, mm, dyn; start, license)
    ds = f.design
    at = findall(>(length(spec.watch)), ds.watch.watch)
    pred = f.watch.fitted[at]
    base = !prior ? fill(NaN, length(at)) :
           f.parameters.start == ds.p0 ? f.watch.start[at] :
           _bl_watch_read(ds, _bl_run(mm, baseline_dyn(ds, dyn, ds.p0),
                                      baseline_measurements(ds, mm, dyn, ds.p0), false), mm)[at]
    ob = [o[4] for o in obs]
    # a soft row's miss in its sd, an exact one's relative to its value
    unit = [o[5] > 0 ? :sd : o[4] != 0 ? :relative : :absolute for o in obs]
    scl = [o[5] > 0 ? (o[6] === :relative ? o[5] * abs(o[4]) : o[5]) : o[4] != 0 ? abs(o[4]) :
           1.0 for o in obs]
    m, m0 = (pred .- ob) ./ scl, (base .- ob) ./ scl
    tab = DataFrame(target = [o[1] for o in obs], label = [o[3] for o in obs],
                    period = [o[2] for o in obs], observed = ob, predicted = pred,
                    miss = pred .- ob, miss_scaled = m, unit = unit, prior = base,
                    prior_miss = base .- ob, prior_miss_scaled = m0,
                    skill = [x == 0 ? NaN : 1 - y^2 / x^2 for (y, x) in zip(m, m0)],
                    note = [!prior ? "no run at the prior, so no skill against it" :
                            x == 0 ? "the prior meets this row, so no skill against it" : ""
                            for x in m0])
    dr = f.draws
    bands = dr === nothing || nrow(dr.watch) != nrow(ds.watch) ? nothing : dr.watch[at, :]
    # skill against a prior meeting every held row is undefined, as the table notes
    sk = !prior || all(iszero, m0) ? NaN : 1 - sum(abs2, m) / sum(abs2, m0)
    return (; fit = f, held = tab, skill = sk, bands)
end

"Per window period of instrument block `blk` (first effective index `o`) and key k, its growth."
_hs_growth(blk, o, e, k, w) = [e[_bl_gidx(blk, o, k, findfirst(g -> t in g, blk.segs))] for t in w]

"The rate of per-period growths g over window w: mean, last, or least-squares trend of the level."
function _hs_rate(g, rate)
    rate === :mean && return sum(g) / length(g)
    rate === :last && return g[end]
    F = [0.0; cumsum(g)]
    x = collect(0.0:length(g))
    xm, Fm = sum(x) / length(x), sum(F) / length(F)
    return sum((x .- xm) .* (F .- Fm)) / sum(abs2, x .- xm)
end

"The user's change of each driver path keys `ks` of `blk` touch: log growth, or step on `scale`."
function _hs_user_growth(pre, blk, ks, user, w, scale)
    add = blk.form === :additive
    ride = add && blk.ride !== nothing ? merge(blk.ride, (; scale)) : nothing
    gs = Vector{Float64}[]
    # a share of the run's GDP is read off the share path, in the instrument's unit
    sh = add && get(blk, :gdp, nothing) !== nothing
    for k in ks, f in blk.fields, fk in _bl_fk(blk.fkeys[k], f)
        u = getfield(user, sh ? BL_SHARE_FIELD[f] : f)
        if add
            # the path on its scale index in the instrument's unit, as the increment adds to it
            lv(t) = u === nothing ? 0.0 : Float64(u(fk..., t)) / _bl_index(ride, fk, t)
            push!(gs, [(lv(t) - lv(t - 1)) / blk.units[k] for t in w])
            continue
        end
        lg(t) = Float64(u(fk..., t))
        all(t -> lg(t) > 0 && lg(t - 1) > 0, w) || refuse(pre * "source = :driver reads the \
            log growth of the user's $f path, which is not positive on $(join(fk, ", ")); set \
            source = :instrument")
        push!(gs, [log(lg(t)) - log(lg(t - 1)) for t in w])
    end
    all(g -> maximum(abs, g .- gs[1]) <= 1e-12, gs) || refuse(pre * "source = :driver reads one \
        $(add ? "increment" : "growth") per path, and the user's paths of \"$(blk.label)\" \
        $(add ? "move" : "grow") apart on $(join(join.(blk.keys[ks], ", "), "; ")); set source \
        = :instrument")
    return gs[1]
end

"Instrument `ins` with the fields `kw` replaced."
_hs_ins(ins; kw...) =
    Instrument(; (f => getfield(ins, f) for f in fieldnames(Instrument))..., kw...)

"The projection's names of block `blk`'s keys or groups, each with its history one (0: added)."
function _hs_project(pre, ins, blk, kn, mm, dyn)
    row = BASELINE_DRIVERS[ins.driver]
    pks, pidx = _bl_keys(ins, row, mm, pre; dyn)
    gone, new = setdiff(blk.keys, pks), setdiff(pks, blk.keys)
    txt(ks) = join(join.(ks, ", "), "; ")
    groups = ins.groups
    if ins.groups === nothing || ins.across === :common
        pn = [join(k, ", ") for k in pks]
        src = [something(findfirst(==(n), kn), 0) for n in pn]
        notes = [q == 0 ? "added: the instrument's own prior" : "" for q in src]
    else
        gof = first(_bl_groups(pre, ins, blk.keys))
        groups, src, notes = Vector{Tuple{Vararg{String}}}[], Int[], String[]
        for q in eachindex(kn)
            allk = blk.keys[gof .== q]
            mem = filter(in(pks), allk)
            isempty(mem) && continue
            push!(groups, mem)
            push!(src, q)
            push!(notes, length(mem) == length(allk) ? "" : "group $(kn[q]) less \
                $(txt(setdiff(allk, mem))), which the projection does not move")
        end
        for k in new
            push!(groups, [k])
            push!(src, 0)
            push!(notes, "added: the instrument's own prior")
        end
        pn = last(_bl_groups(pre, _hs_ins(ins; groups), pks))
    end
    common = ins.across !== :common ? "" :
             join(filter(!isempty, [isempty(gone) ? "" : "drops $(txt(gone))",
                                    isempty(new) ? "" : "adds $(txt(new))"]), " and ")
    return (; pks, pidx, pn, src, groups, notes, row,
            common = isempty(common) ? "" : "the projection $common, under the one prior")
end

"A per-key field as a Dict by the history names `kn`, where given per key; else as it is."
_hs_byname(v, kn) = v isa AbstractVector && length(v) == length(kn) ? Dict(zip(kn, v)) :
                    v isa AbstractDict ? Dict(String(k) => x for (k, x) in v) : v

"Instruments for a projection whose prior growth per key is read from a historical fit."
function prior_from_fit(fit::BaselineFit, mm = nothing; dyn = PRIOR_FROM_FIT_DEFAULTS.dyn,
                        rate = PRIOR_FROM_FIT_DEFAULTS.rate, sd = PRIOR_FROM_FIT_DEFAULTS.sd,
                        sd_floor = PRIOR_FROM_FIT_DEFAULTS.sd_floor,
                        sd_scaling = PRIOR_FROM_FIT_DEFAULTS.sd_scaling,
                        periods = PRIOR_FROM_FIT_DEFAULTS.periods,
                        profile = PRIOR_FROM_FIT_DEFAULTS.profile,
                        breaks = copy(PRIOR_FROM_FIT_DEFAULTS.breaks),
                        period = PRIOR_FROM_FIT_DEFAULTS.period,
                        history_period = PRIOR_FROM_FIT_DEFAULTS.history_period,
                        source = PRIOR_FROM_FIT_DEFAULTS.source,
                        instruments = PRIOR_FROM_FIT_DEFAULTS.instruments)
    pre = "prior_from_fit: "
    for (v, w, vals) in ((rate, "rate", PRIOR_FROM_FIT_VALUES.rate),
                         (sd_scaling, "sd_scaling", PRIOR_FROM_FIT_VALUES.sd_scaling),
                         (source, "source", PRIOR_FROM_FIT_VALUES.source))
        v in vals || refuse(pre * "unknown $w $(repr(v)); pick from $(join(repr.(vals), ", "))")
    end
    sd in PRIOR_FROM_FIT_VALUES.sd || sd isa Real && isfinite(sd) && sd > 0 || refuse(pre * "sd = \
        $(repr(sd)); give :keep, :spread or a positive number")
    sd_floor isa Real && isfinite(sd_floor) && sd_floor > 0 || refuse(pre * "sd_floor = \
        $(repr(sd_floor)); give a positive number")
    for (x, w) in ((period, "period"), (history_period, "history_period"))
        x isa Real && isfinite(x) && x > 0 || refuse(pre * "$w = $(repr(x)); give a positive \
            length in years")
    end
    mm === nothing && dyn !== nothing && refuse(pre * "dyn is the projection's, read with its \
        build; give the projection build too, prior_from_fit(fit, mm; dyn)")
    profile === nothing || check_baseline_option(profile, :profile; pre)
    ds, sp = fit.design, fit.design.spec
    nb = length(ds.blocks)
    labs = [b.label for b in ds.blocks]
    sel = instruments === :all ? collect(1:nb) :
          [i isa Integer ? _hs_at(pre, "instrument", i, 1:nb) :
           _hs_at(pre, "instrument", i, labs)
           for i in (instruments isa AbstractVector ? instruments : [instruments])]
    ratio = period / history_period
    sdx = sd_scaling === :linear ? ratio : sqrt(ratio)
    e = ds.E * fit.p
    out = Instrument[]
    tab = DataFrame(instrument = String[], driver = Symbol[], key = String[], rate = Symbol[],
                    value = Float64[], scaled = Float64[], sd = Float64[], sd_source = Symbol[],
                    periods = UnitRange{Int}[], unit = String[], note = String[])
    # the index a riding path is read on: the scale the fit ran, the growth frame's where framed
    rs = source === :driver && any(b -> ds.blocks[b].ride !== nothing, sel) ?
         baseline_dyn(ds, fit.user, fit.p).scale : nothing
    sc(x) = x isa Real ? (isfinite(x) ? x * ratio : x) : x isa AbstractDict ?
            Dict(k => sc(v) for (k, v) in x) : x
    for b in sel
        blk, ins = ds.blocks[b], sp.instruments[b]
        ipre = pre * "instrument \"$(blk.label)\": "
        pf = something(profile, ins.profile)
        pf === :piecewise && isempty(breaks) && refuse(ipre * "it is piecewise, and its breaks \
            are periods of the fit; give profile = :trend or :free, or profile = :piecewise \
            with breaks")
        o = first(ds.ecols[b]) - 1
        w = first(blk.segs[1]):last(blk.segs[end])
        com = blk.across === :common
        ks = com ? [1] : blk.rep
        kn = com ? [join(join.(blk.keys, ", "), "; ")] : last(_bl_groups(ipre, ins, blk.keys))
        g = [(gk = _hs_growth(blk, o, e, k, w);
              own = com ? eachindex(blk.keys) : findall(==(blk.gof[k]), blk.gof);
              source === :driver ? gk .+ _hs_user_growth(ipre, blk, own, fit.user, w, rs) : gk)
             for k in ks]
        mu = [_hs_rate(x, rate) * ratio for x in g]
        kept = _bl_per_key(ipre, "prior_sd", _bl_by_name(ipre, "prior_sd", ins.prior_sd, kn,
                                                         "key"), length(ks), blk.across)
        s = sd === :keep ? kept .* sdx :
            sd === :spread ? [max(length(x) > 1 ? sqrt(sum(abs2, x .- sum(x) / length(x)) /
                                                       (length(x) - 1)) : 0.0, sd_floor) * sdx
                              for x in g] :
            fill(Float64(sd), length(ks))
        # every per-key value by name, so the design reads it by key, never by order
        f = (prior = com ? mu[1] : Dict(zip(kn, mu)), prior_sd = com ? s[1] : Dict(zip(kn, s)),
             lower = sc(_hs_byname(ins.lower, kn)), upper = sc(_hs_byname(ins.upper, kn)),
             prior_weights = _hs_byname(ins.prior_weights, kn),
             weights = _hs_byname(ins.weights, kn))
        groups, rows = ins.groups, [(kn[q], mu[q], s[q], "") for q in eachindex(ks)]
        if mm !== nothing
            P = _hs_project(ipre, ins, blk, kn, mm, dyn)
            com && (rows = [(kn[1], mu[1], s[1], P.common)])
            if !com
                own = (prior = sc(ins.prior), prior_sd = sd isa Real ? Float64(sd) :
                       ins.prior_sd isa Real ? ins.prior_sd * sdx : ins.prior_sd,
                       lower = f.lower, upper = f.upper, prior_weights = f.prior_weights,
                       weights = f.weights)
                fill1(what, v, q) = P.src[q] > 0 ? v[kn[P.src[q]]] : (x = getfield(own, what);
                    x isa Real ? Float64(x) : refuse(ipre * "it gives $what per key, and the \
                        projection adds $(P.pn[q]), which it has no $what for; give $what as \
                        one number"))
                f = NamedTuple{keys(f)}(Tuple(v isa AbstractDict ?
                    Dict(P.pn[q] => fill1(k, v, q) for q in eachindex(P.pn)) : v
                    for (k, v) in pairs(f)))
                pm = [f.prior[n] for n in P.pn]
                if ins.across === :mean_zero && P.src != eachindex(kn)
                    wv = f.weights isa AbstractDict ? [f.weights[n] for n in P.pn] :
                         (wk = _bl_weights(ipre, "weights", f.weights, P.row, mm, P.pidx,
                                           :mean_zero);
                          P.groups === nothing ? wk :
                          (gof = first(_bl_groups(ipre, _hs_ins(ins; groups = P.groups),
                                                  P.pks));
                           [sum(wk[gof .== q]) for q in eachindex(P.pn)]))
                    # the projection's keys weigh the mean anew, which the prior keeps at zero
                    m0 = sum(wv .* pm) / sum(wv)
                    pm .-= m0
                    f = merge(f, (prior = Dict(zip(P.pn, pm)),))
                end
                groups = P.groups
                gone = [n for (q, n) in enumerate(kn) if !(q in P.src)]
                cen = ins.across === :mean_zero && P.src != eachindex(kn) ?
                      "re-centred on the projection's weights" : ""
                rows = [[(n, pm[q], f.prior_sd[n],
                          join(filter(!isempty, [P.notes[q], cen]), "; "))
                         for (q, n) in enumerate(P.pn)];
                        [(n, NaN, NaN, "the projection does not move it: dropped") for n in gone]]
            end
        end
        push!(out, _hs_ins(ins; profile = pf, breaks = pf === :piecewise ? collect(Int, breaks) :
                                                     Int[],
                           periods, prior = f.prior, prior_sd = f.prior_sd,
                           lower = f.lower, upper = f.upper, prior_weights = f.prior_weights,
                           weights = f.weights, groups))
        for (n, m, sq, why) in rows
            push!(tab, (blk.label, ins.driver, n, rate, m / ratio, m, sq,
                        sd isa Symbol ? sd : :given, w, blk.unit, why))
        end
    end
    return HistoryVector(out, tab)
end
