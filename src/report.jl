# Readouts of a solved equilibrium.

using MPSGE, JuMP

"Consumer price index p, matching _incomes' cpi(r)."
cpi_index(mm, r) = (ri = findfirst(==(r), mm.d.regions);
    ms = cons_import_share(mm.d, mm.opts, ri);
    dom = sum(mm.d.theta_r[i, ri] * value(_pdv(mm, i, ri))
              for i in eachindex(mm.d.sectors) if mm.d.theta_r[i, ri] > 0);
    iszero(ms) ? dom : (1 - ms) * dom + ms * value(mm.m[:PFX]))

"Wage deflator, matching _incomes' wdef(r)."
wage_deflator(mm, r) = mm.base_labour.deflator == :cpi ? cpi_index(mm, r) :
                       consumer_price(mm, r)

wage_index(mm, r) = mm.opts.skills ?
    sum(value(mm.m[:PLS][r, mm.d.skills[k]]) *
        sum(mm.d.l0_skill[sectors_in(mm.d, findfirst(==(r), mm.d.regions)), k])
        for k in eachindex(mm.d.skills)) /
    sum(mm.d.l0[sectors_in(mm.d, findfirst(==(r), mm.d.regions))]) :
    value(mm.m[:PL][r])

"Solved per-skill labour scale LSC * LSCS; needs skills."
_lscales(mm, r) = [value(mm.m[:LSC][r]) * value(mm.m[:LSCS][r, k]) for k in mm.d.skills]

"Whether region r carries the labour-market apparatus (wage curve, UR, PART)."
_behavioural(mm, r) = mm.opts.behavioural_regions === nothing ||
                      r in mm.opts.behavioural_regions

"Solved capital rental for region r, stock-weighted under :sectoral."
_pk(mm, r) = mm.opts.capital_market == :national ? value(mm.m[:PK]) :
    mm.opts.capital_market == :sectoral ?
        (d = mm.d; J = sectors_in(d, findfirst(==(r), d.regions));
         kj = [d.kd0[j] * value(mm.m[:KSCJ][d.sectors[j]]) for j in J];
         sum(value(mm.m[:PK][d.sectors[j]]) * kj[k] for (k, j) in enumerate(J);
             init = 0.0) / max(sum(kj), 1e-9)) :
    value(mm.m[:PK][r])

"Nominal capital income of region r at the solved rentals and stocks, net of the capital tax."
_kinc(mm, r, kapf = 1.0) = (d = mm.d; J = sectors_in(d, findfirst(==(r), d.regions));
    kapf * value(mm.m[:KSC][r]) * (mm.opts.capital_market == :sectoral ?
        sum(value(mm.m[:PK][d.sectors[j]]) * d.kd0[j] *
            value(mm.m[:KSCJ][d.sectors[j]]) for j in J; init = 0.0) :
        _pk(mm, r) * sum(d.kd0[J])))

"Solved participation factor, per tier under :by_skill, 1 under :fixed or for a passive region."
_partfac(mm, r) = !_behavioural(mm, r) ? 1.0 :
    mm.opts.participation == :elastic ? value(mm.m[:PART][r]) :
    mm.opts.participation == :by_skill ? [value(mm.m[:PART][r, k]) for k in mm.d.skills] : 1.0

"Solved per-skill labour-utilisation factor, (1 - UR) / (1 - ur0)."
function _urfacs(mm, r)
    if !_behavioural(mm, r)
        mm.opts.passive_labour == :elastic || return fill(1.0, length(mm.d.skills))
        return mm.opts.skills ? [value(mm.m[:ELS][r, k]) for k in mm.d.skills] :
               fill(value(mm.m[:ELS][r]), length(mm.d.skills))
    end
    ri = findfirst(==(r), mm.d.regions)
    u0 = mm.u0
    mm.opts.labour_slack == :by_skill ||
        return fill((1 - value(mm.m[:UR][r])) / (1 - u0[ri, 1]), length(mm.d.skills))
    return [(1 - value(mm.m[:URS][r, mm.d.skills[k]])) / (1 - u0[ri, k])
            for k in eachindex(mm.d.skills)]
end

"Reported unemployment rate: UR, or :by_skill URS on `field`'s weights (ur_aggregate by default)."
function unemployment_rate(mm, r; passive = :zero, field = :ur_aggregate)
    ri = findfirst(==(r), mm.d.regions)
    wgt(v) = _ur_mean(ur_weights(mm.d, mm.opts, mm.u0, ri; field), v)
    _behavioural(mm, r) || return passive === :nan ? NaN :
        passive === :benchmark ? wgt(mm.u0[ri, :]) : 0.0
    mm.opts.labour_slack == :by_skill || return value(mm.m[:UR][r])
    return wgt([value(mm.m[:URS][r, mm.d.skills[k]]) for k in eachindex(mm.d.skills)])
end

"Benchmark wage bill per tier, and the supply, utilisation and participation factor on it."
function _skill_scales(mm, r)
    d = mm.d
    J = sectors_in(d, findfirst(==(r), d.regions))
    wk = [sum(d.l0_skill[J, k]) for k in eachindex(d.skills)]
    ls = mm.opts.skills ? _lscales(mm, r) : fill(value(mm.m[:LSC][r]), length(d.skills))
    return wk, ls .* _urfacs(mm, r) .* _partfac(mm, r)
end

"Whether any sector tier has heads or hours and no benchmark wage bill to read them by."
_unbilled_heads(d, opts) = any((d.emp0_skill[j, k] > 0 || d.hours0_skill[j, k] > 0) &&
                               (opts.skills ? d.l0_skill[j, k] : d.l0[j]) <= 0
                               for j in eachindex(d.sectors), k in eachindex(d.skills))

"Benchmark labour units `base`, heads or hours, per tier at the equilibrium; zero where absent."
function _labour_tiers(mm, r, base)
    d = mm.d
    ri = findfirst(==(r), d.regions)
    J = sectors_in(d, ri)
    sc = mm.opts.heads_basis === :demand_billed ? nothing : _skill_scales(mm, r)[2]
    if mm.opts.heads_basis !== :supply
        lc(k) = mm.opts.skills ? mm.m[:PLS][r, d.skills[k]] : mm.m[:PL][r]
        # the netput quantity is the take-home bill, so the divisor must be too
        pf = 1 - payroll_rates(d, mm.opts)[ri]
        lb(j, k) = pf * (mm.opts.skills ? d.l0_skill[j, k] : d.l0[j])
        unbilled = mm.opts.heads_basis === :demand
        return [sum(lb(j, k) > 0 ?
                    base[j, k] / lb(j, k) *
                    _value(compensated_demand(mm.m[:Y][d.sectors[j]], lc(k); depth = 0)) *
                    value(mm.m[:Y][d.sectors[j]]) : base[j, k] * sc[k]
                    for j in J if base[j, k] > 0 && (unbilled || lb(j, k) > 0); init = 0.0)
                for k in eachindex(d.skills)]
    end
    return [sum(base[J, k]) * sc[k] for k in eachindex(d.skills)]
end

"Unemployment rate per tier, the tier split of `unemployment_rate`."
function _urates(mm, r; passive = :zero)
    K = length(mm.d.skills)
    ri = findfirst(==(r), mm.d.regions)
    _behavioural(mm, r) || return passive === :nan ? fill(NaN, K) :
        passive === :benchmark ? collect(mm.u0[ri, :]) : zeros(K)
    mm.opts.labour_slack == :by_skill || return fill(value(mm.m[:UR][r]), K)
    return [value(mm.m[:URS][r, k]) for k in mm.d.skills]
end

"Per behavioural row with a floor: unemployment, the floor, and whether it binds."
function ur_floor_binds(mm, res; atol = FLOOR_BIND_ATOL)
    d, by_skill = mm.d, mm.opts.labour_slack == :by_skill
    F = ur_floor_matrix(d, mm.opts)
    df = by_skill ? res.skill : res.regional
    ri = indexin(df.region, d.regions)
    f = by_skill ? [F[r, k] for (r, k) in zip(ri, indexin(df.skill, d.skills))] :
        regional_ur_floor(F)[ri]
    keep = [_behavioural(mm, r) for r in df.region] .& .!isnan.(f)
    out = select(df[keep, :], by_skill ? [:period, :region, :skill, :unemployment] :
                              [:period, :region, :unemployment])
    out.floor = f[keep]
    out.binds = out.unemployment .<= _ur_bound.(out.floor) .+ atol
    return out
end

"Output-weighted price of the region's own production, the national-accounts deflator."
function output_price(mm, r)
    d = mm.d
    J = sectors_in(d, findfirst(==(r), d.regions))
    return sum(d.x0[j] * pd_price(mm, j) for j in J; init = 0.0) / sum(d.x0[J])
end

function consumer_price(mm, r)
    d = mm.d
    ri = findfirst(==(r), d.regions)
    if mm.opts.les
        return sum(d.theta_r[i, ri] * value(mm.m[:PDH][mm.ht[(i, ri)]])
                   for i in eachindex(d.sectors) if d.theta_r[i, ri] > 0)
    end
    return value(mm.m[:PC][r])
end

"Money-metric equivalent variation of household consumption, base-price money units."
function equivalent_variation(mm, r)
    d = mm.d
    ri = findfirst(==(r), d.regions)
    hh = value(mm.m[:HH][r])
    mm.opts.les || return hh / value(mm.m[:PC][r]) - d.c0_r[ri]
    gu = gross_up(d)[ri]
    g0 = gu * sum(@view d.gamma0[:, ri])
    sup = [(i, gu * (d.cons0[i, ri] - d.gamma0[i, ri])) for i in eachindex(d.sectors)
           if d.cons0[i, ri] - d.gamma0[i, ri] > 0]
    s0 = max(sum(last, sup; init = 0.0), 1e-9)
    lp = sum(q * log(value(mm.m[:PDH][mm.ht[(i, ri)]])) for (i, q) in sup;
             init = 0.0) / s0
    return (value(mm.m[:CSHK][r]) - 1) * g0 + hh / exp(lp) - s0
end

"Rest-of-world demand for each exported good, through the regional composite where nested."
function row_exports(mm)
    d, M, S = mm.d, mm.m, mm.d.sectors
    nest = mm.opts.export_nesting == :region && any(>(0), d.exp0)
    xa(i) = M[:XA][d.regions[d.region_of[i]]]
    row(i) = mm.opts.export_agents == :region ? M[:ROW][d.regions[d.region_of[i]]] : M[:ROW]
    return Dict(S[i] => (nest ? compensated_demand(xa(i), M[:PD][S[i]]; depth = 0) * xa(i) :
                                demand(row(i), M[:PD][S[i]]))
                for i in eachindex(S) if d.exp0[i] > 0)
end

"Compensated input demand of `a` for `c` per unit of activity; the own-output leg is not one."
cd_in(a, c) = sum(_value(compensated_demand(N; depth = 0))
                  for N in MPSGE.netputs(a, c) if N isa MPSGE.Input; init = 0.0)

"Compensated output supply of `a` in `c` per unit of activity, sign flipped to positive."
cd_out(a, c) = -sum(_value(compensated_demand(N; depth = 0))
                    for N in MPSGE.netputs(a, c) if N isa MPSGE.Output; init = 0.0)

"Variety price for buyers in region ri, or nothing where no destination cell exists."
function _pdv(mm, i, ri)
    mm.cet === nothing && return mm.m[:PD][mm.d.sectors[i]]
    id = get(mm.cet.ix, (i, ri), 0)
    return id == 0 ? nothing : mm.m[:PDR][id]
end

"Producer price of sector j: the revenue-weighted destination prices under :cet."
pd_price(mm, j) = mm.cet === nothing ? value(mm.m[:PD][mm.d.sectors[j]]) :
    sum(mm.cet.dest[j, r] * value(mm.m[:PDR][mm.cet.ix[(j, r)]])
        for r in eachindex(mm.d.regions) if mm.cet.dest[j, r] > 0) / mm.d.x0[j]

"Value of sector i's extra-system imports, through the import activity where it is nested."
import_value(mm, miv, i) = (d = mm.d; s = d.sectors[i];
    d.imp0[i] * value(mm.m[:PWM][s]) * value(mm.m[miv[i] ? :MIA : :Y][s]))

"Employment in wage-bill units and the nominal wage bill at the solved equilibrium."
function _wage_emp(mm, r)
    d = mm.d
    J = sectors_in(d, findfirst(==(r), d.regions))
    if mm.opts.skills
        wk, sc = _skill_scales(mm, r)
        return sum(wk .* sc),
               sum(value(mm.m[:PLS][r, d.skills[k]]) * wk[k] * sc[k] for k in eachindex(d.skills))
    end
    emp = sum(d.l0[J]) * value(mm.m[:LSC][r]) * _urfacs(mm, r)[1] * _partfac(mm, r)
    return emp, wage_index(mm, r) * emp
end

"Report a destocked cell as the holding region's own supply, holding `sum(xr) - sum(mr)`."
function _release!(xr, mr, buy, i, ri, rb, dv)
    c = min(dv, buy[i, rb])
    buy[i, rb] -= c
    xr[ri] -= c; mr[rb] -= c
    mr[ri] += dv - c; xr[rb] += dv - c
end

"Exports, imports and the consumption shares `cons[i, r]` at the solved equilibrium."
function trade_flows(mm::MacroModel, arm_r::Vector{Int}, pb; rowdem = nothing,
                     miv = nothing,
                     destock_attribution = :auto)
    d, M, opts = mm.d, mm.m, mm.opts
    S, Rg = d.sectors, d.regions
    n, R = length(S), length(Rg)
    cfg = resolved(d, opts)
    keep_external = cfg.keep_external
    pub = cfg.pub
    nb = pub ? nothing : national_budgets(d)
    xr, mr, cons = zeros(R), zeros(R), zeros(R, R)
    # a national activity buys the netted row, so :holder is the per-region convention alone
    hold = destock_attribution === :holder && pub
    buy = hold ? zeros(n, R) : zeros(0, 0)   # cross-region purchases, the clamp's bound
    rel = Tuple{Int,Int,Float64}[]           # releases held back for it
    # depth = 0 reads the solved cost variable; rebuilding it is quadratic in the inputs
    cd(a, c) = _value(compensated_demand(a, c; depth = 0))
    cross!(i, rb, v) = (ri = d.region_of[i];
                        ri == rb || (xr[ri] += v; mr[rb] += v;
                                     hold && v > 0 && (buy[i, rb] += v)))

    # out-of-scope categories and :cell origin nests stay on PD, so only composites rebase
    scope = arm_scope(opts)
    int_arm = opts.armington == :region && :intermediate in scope
    con_arm = consumption_composites(opts)
    if !isempty(arm_r)
        htp = opts.les ? _ht_pairs(mm) : nothing
        for id in eachindex(arm_r)
            rb = arm_r[id]
            a = M[:AC][id]; lv = value(a)
            # consumption's share of the composite: CA's demand, or the HT demands under les
            cdem = !con_arm ? 0.0 : opts.les ?
                sum(cd(M[:HT][k], M[:PCARM][id]) * value(M[:HT][k])
                    for ((ii, rr), k) in htp
                    if rr == rb && !isempty(MPSGE.netputs(M[:HT][k], M[:PCARM][id]));
                    init = 0.0) :
                cd(M[:CA][Rg[rb]], M[:PCARM][id]) * value(M[:CA][Rg[rb]])
            cw = con_arm ? cdem / (-cd(a, M[:PCARM][id]) * lv) : 0.0
            for i in 1:n
                c = _pdv(mm, i, rb)
                (c === nothing || isempty(MPSGE.netputs(a, c))) && continue
                q = cd(a, c) * lv
                cross!(i, rb, q)
                cons[d.region_of[i], rb] += q * cw
            end
        end
    end
    if !int_arm
        for j in 1:n
            rb = d.region_of[j]; lv = value(M[:Y][S[j]])
            for i in 1:n
                (d.Z0[i, j] > 0 && d.region_of[i] != rb) || continue
                cross!(i, rb, cd(M[:Y][S[j]], _pdv(mm, i, rb)) * lv)
            end
        end
    end

    if opts.les
        for ((i, rb), k) in _ht_pairs(mm)
            a = M[:HT][k]; lv = value(a)
            keep_external && (mr[rb] += cd(a, M[:PFX]) * lv)
            con_arm && continue          # composite purchases are counted in the AC block
            q = cd(a, _pdv(mm, i, rb)) * lv
            cross!(i, rb, q)
            cons[d.region_of[i], rb] += q
        end
    else
        for rb in 1:R
            a = M[:CA][Rg[rb]]; lv = value(a)
            keep_external && (mr[rb] += cd(a, M[:PFX]) * lv)
            con_arm && continue
            for i in 1:n
                d.cons0[i, rb] > 0 || continue
                q = cd(a, _pdv(mm, i, rb)) * lv
                cross!(i, rb, q)
                cons[d.region_of[i], rb] += q
            end
        end
    end

    # the import content is per region in the data, on either public-agent path
    for (sym, fdm, mx, cat) in ((:GA, d.gov_r, d.m_g0, :government),
                                (:IA, d.inv_r, d.m_i0, :investment),
                                (:NVA, d.invnt_r, d.m_n0, :inventory))
        if pub
            for rb in 1:R
                sym == :NVA && pb.n[rb] == 0 && continue
                a = M[sym][Rg[rb]]; lv = value(a)
                for i in 1:n
                    if fdm[i, rb] < 0
                        hold && push!(rel, (i, rb, -fdm[i, rb]))
                    elseif fdm[i, rb] > 0
                        cross!(i, rb, cd(a, _pdv(mm, i, rb)) * lv)
                    end
                end
                keep_external && (mr[rb] += mx[rb] * lv)
            end
        elseif national_blocks(opts, cat)
            sym == :NVA && nb.n == 0 && continue
            q = leg_matrix(national_legs(mm, sym, fdm), n, R)
            for i in 1:n
                pos, net, tot = sum(max.(fdm[i, :], 0)), sum(fdm[i, :]), sum(q[i, :])
                # as the signed split: nests scaled by the netted share, releases booked unless :origin
                sg = net > 0 && pos > net
                for rb in 1:R
                    q[i, rb] > 0 && cross!(i, rb, sg ? q[i, rb] * pos / net : q[i, rb])
                    sg && fdm[i, rb] < 0 && destock_attribution !== :origin &&
                        cross!(i, rb, tot * fdm[i, rb] / net)
                end
            end
            keep_external && (mr .+= opts.national_allocation === :value ?
                                     value.(national_fx(mm, sym)) : mx .* value(M[sym]))
        else
            sym == :NVA && nb.n == 0 && continue
            net = vec(sum(fdm, dims = 2))
            a = M[sym]; lv = value(a)
            for i in 1:n
                net[i] > 0 || continue
                q = cd(a, M[:PD][S[i]]) * lv
                for rb in 1:R
                    # the signed split nets the release inside its purchase; only :origin declines
                    if fdm[i, rb] < 0 && destock_attribution === :origin
                        continue
                    end
                    cross!(i, rb, q * fdm[i, rb] / net[i])
                end
            end
            # the activity buys its import content whether or not any netted row is positive
            keep_external && (mr .+= mx .* lv)
        end
    end

    # held back until every purchase is counted, the clamp needing the holder's own
    for (i, rb, dv) in rel
        ri = d.region_of[i]
        ri == rb || _release!(xr, mr, buy, i, ri, rb, dv)
    end

    if keep_external
        # the demand expression is loop-invariant; callers in a period loop cache it
        rd = rowdem === nothing ? row_exports(mm) : rowdem
        mv = miv === nothing ? mi_sectors(d, opts) : miv
        for i in 1:n
            d.exp0[i] > 0 && (xr[d.region_of[i]] += value(rd[S[i]]))
            d.imp0[i] > 0 && (mr[d.region_of[i]] += import_value(mm, mv, i))
        end
    end

    for rb in 1:R
        t = sum(@view cons[:, rb])
        t > 0 && (cons[:, rb] ./= t)
    end
    return xr, mr, cons
end

"Block or wrapper-nest purchase expressions `(i, r, q)` of national activity `sym` over `v`."
function national_legs(mm, sym, v)
    d, M = mm.d, mm.m
    a = M[sym]
    q = national_cells(v)
    blk = mm.opts.national_allocation === :value
    under(N, i, r) = N isa MPSGE.Input &&
                     (blk ? blocknest(d.regions[r]) : natnest(d.base_of[i], d.regions[r])) in
                     MPSGE.parent_name_chain(N)
    return [(i, r, sum(compensated_demand(N; depth = 0)
                       for N in MPSGE.netputs(a, M[:PD][d.sectors[i]]) if under(N, i, r);
                       init = 0) * a)
            for r in axes(q, 2) for i in axes(q, 1) if q[i, r] > 0]
end

"Per buying region, the forex purchase expression of a national activity's `:value` blocks."
function national_fx(mm, sym)
    M = mm.m
    a = M[sym]
    return [sum(compensated_demand(N; depth = 0) for N in MPSGE.netputs(a, M[:PFX])
                if N isa MPSGE.Input && blocknest(rb) in MPSGE.parent_name_chain(N);
                init = 0) * a for rb in mm.d.regions]
end

"Solved `(origin, buying region)` purchases of the legs from `national_legs`."
function leg_matrix(legs, n, R)
    q = zeros(n, R)
    for (i, r, e) in legs
        q[i, r] += _value(e)
    end
    return q
end

"Compensated input or output quantity of `a` in `c` per unit, its expressions kept in `cache`."
function _cdq(cache, a, c, inp::Bool)
    es = get!(cache, (a, c, inp)) do
        [compensated_demand(N; depth = 0) for N in MPSGE.netputs(a, c)
         if inp ? N isa MPSGE.Input : N isa MPSGE.Output]
    end
    q = sum(_value(e) for e in es; init = 0.0)
    return inp ? q : -q
end

"A writer of an activity's purchases by origin variety, composites apportioned by origin share."
function _origin_flows(mm, cache, links = Dict{Any,Vector{Int}}())
    d, M = mm.d, mm.m
    n, K = length(d.sectors), length(mm.arm_r)
    # what an activity buys is fixed by the build, so found once
    bought(a, rb) = get!(links, (a, rb)) do
        [i for i in 1:n if (c = _pdv(mm, i, rb); c !== nothing && !isempty(MPSGE.netputs(a, c)))]
    end
    comps(a, rb) = get!(links, (a, :composite, rb)) do
        [id for id in 1:K if mm.arm_r[id] == rb && !isempty(MPSGE.netputs(a, M[:PCARM][id]))]
    end
    acsh = [Dict{Int,Float64}() for _ in 1:K]
    for id in 1:K
        a, rb = M[:AC][id], mm.arm_r[id]
        # per unit of composite output; the input-quantity sum matches it only at benchmark
        oq = _cdq(cache, a, M[:PCARM][id], false)
        for i in bought(a, rb)
            acsh[id][i] = _cdq(cache, a, _pdv(mm, i, rb), true) / max(oq, 1e-300)
        end
    end
    # composites are pass-throughs, so their throughput lands on the origin sectors
    function buys!(col, a, lv, rb)
        for i in bought(a, rb)
            col[i] += _cdq(cache, a, _pdv(mm, i, rb), true) * lv
        end
        for id in comps(a, rb)
            q = _cdq(cache, a, M[:PCARM][id], true) * lv
            for (i, s) in acsh[id]
                col[i] += q * s
            end
        end
        return col
    end
    return buys!
end

"Household fuel legs per region, `(kg per unit, purchase expression)` per activity and good."
function household_legs(mm::MacroModel)
    d, M, opts = mm.d, mm.m, mm.opts
    R = length(d.regions)
    hc = hh_content(d)
    comp = consumption_composites(opts)
    # an origin composite carries one content, so its legs are keyed on the base good
    good(i, r) = !comp ? _pdv(mm, i, r) : M[:PCARM][findfirst(id -> mm.arm_r[id] == r &&
        !isempty(MPSGE.netputs(M[:AC][id], _pdv(mm, i, r))), eachindex(mm.arm_r))]
    acts = opts.les ? [(M[:HT][k], r, [i]) for ((i, r), k) in _ht_pairs(mm)] :
           [(M[:CA][d.regions[r]], r, findall(>(0), view(d.cons0, :, r))) for r in 1:R]
    legs = [Tuple{Float64,Any}[] for _ in 1:R]
    for (a, r, I) in acts
        seen = Set{Int}()
        for i in I
            hc[i, r] > 0 && !((comp ? d.base_of[i] : i) in seen) || continue
            push!(seen, comp ? d.base_of[i] : i)
            q = sum(compensated_demand(N; depth = 0)
                    for N in MPSGE.netputs(a, good(i, r)) if N isa MPSGE.Input; init = 0) * a
            push!(legs[r], (hc[i, r], q))
        end
    end
    return legs
end

"Emissions embodied in each region's final demand, at the solved coefficients."
function emissions_footprint(mm::MacroModel; rowdem = nothing, ccarb = nothing,
                             fuelq = nothing, cache = Dict{Any,Vector{Any}}())
    d, M, opts = mm.d, mm.m, mm.opts
    S, Rg = d.sectors, d.regions
    n, R = length(S), length(Rg)
    cfg = resolved(d, opts)
    pub = cfg.pub
    sout = value.(getindex.(Ref(M[:Y]), S))
    # the CET nest transforms output, so the basis is what the varieties' buyers take
    x = mm.cet === nothing ? d.x0 .* sout :
        [sout[j] * sum(cd_out(M[:Y][S[j]], M[:PDR][mm.cet.ix[(j, r)]])
                       for r in 1:R if mm.cet.dest[j, r] > 0) for j in 1:n]
    buys! = _origin_flows(mm, cache)
    Z = zeros(n, n)
    for j in 1:n
        buys!(view(Z, :, j), M[:Y][S[j]], sout[j], d.region_of[j])
    end
    y = zeros(n, R)
    if opts.les
        for ((i, r), k) in _ht_pairs(mm)
            buys!(view(y, :, r), M[:HT][k], value(M[:HT][k]), r)
        end
    else
        for r in 1:R
            buys!(view(y, :, r), M[:CA][Rg[r]], value(M[:CA][Rg[r]]), r)
        end
    end
    pbr = public_budgets(d, opts)
    nvt = pub ? 0.0 : national_budgets(d).n
    for (sym, fdm, bud, mx, cat) in ((:GA, d.gov_r, pbr.g, pbr.mg, :government),
                                     (:IA, d.inv_r, pbr.i, pbr.mi, :investment),
                                     (:NVA, d.invnt_r, pbr.n, pbr.mn, :inventory))
        if pub
            for r in 1:R
                (sym != :NVA || bud[r] > 0) &&
                    buys!(view(y, :, r), M[sym][Rg[r]], value(M[sym][Rg[r]]), r)
                for i in 1:n
                    fdm[i, r] < 0 && (y[i, r] += fdm[i, r])
                end
            end
        else
            qcol = zeros(n)
            nested = national_blocks(opts, cat) && (sym != :NVA || nvt > 0)
            nested && (y .+= leg_matrix(national_legs(mm, sym, fdm), n, R))
            if !nested && (sym != :NVA || nvt > 0)
                a = M[sym]
                lv = value(a)
                for i in 1:n
                    isempty(MPSGE.netputs(a, M[:PD][S[i]])) && continue
                    qcol[i] += cd_in(a, M[:PD][S[i]]) * lv
                end
            end
            net = vec(sum(fdm, dims = 2))
            for i in 1:n
                net[i] < 0 && (qcol[i] += net[i])
            end
            # import content carries no domestic emissions, so it buys no weight
            dom = bud .- mx
            sh = sum(dom) > 0 ? dom ./ sum(dom) : bud ./ max(sum(bud), 1e-300)
            for i in 1:n, r in 1:R
                y[i, r] += qcol[i] * sh[r]
            end
        end
    end
    yx = zeros(n)
    if cfg.keep_external
        rx = rowdem === nothing ? row_exports(mm) : rowdem
        for i in 1:n
            d.exp0[i] > 0 && (yx[i] = value(rx[S[i]]))
        end
    end
    q = ccarb !== nothing ? ccarb :
        opts.carbon_levy == :fuel ? fuel_content(d) : zeros(0, 0)
    # the caller's own pass over the levied legs is the same quantity, already read
    impc = import_carbon(d, opts)
    fq(i) = fuelq !== nothing ? fuelq[i] :
            sum(q[k, i] * Z[k, i] for k in 1:n if q[k, i] > 0; init = 0.0) +
            (impc[i] > 0 ? impc[i] * value(M[:MIA][S[i]]) : 0.0)
    # the output scale is the destination legs', so it matches the sectoral frame under :cet
    sc(i) = x[i] / d.x0[i]
    fco2(i) = isempty(q) && fuelq === nothing ? d.co2[i] * sc(i) :
        (d.co2[i] - sum(view(d.qcarb, :, i)) - impc[i]) * sc(i) + fq(i)
    e = [x[i] > 1e-12 ? fco2(i) / x[i] : 0.0 for i in 1:n]
    A = Z ./ reshape(max.(x, 1e-300), 1, n)
    emb = (I - transpose(A)) \ e
    return (fr = [sum(emb[i] * y[i, r] for i in 1:n) for r in 1:R],
            fext = sum(emb .* yx))
end
