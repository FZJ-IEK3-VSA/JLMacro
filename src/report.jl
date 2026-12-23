# Readouts of a solved equilibrium.

using MPSGE, JuMP

"Consumer price index p, matching _incomes' cpi(r)."
cpi_index(mm, r) = (ri = findfirst(==(r), mm.d.regions);
    ms = cons_import_share(mm.d, mm.opts, ri);
    dom = sum(_basket(mm, i, ri) * value(_pdv(mm, i, ri))
              for i in eachindex(mm.d.sectors) if mm.d.theta_r[i, ri] > 0);
    iszero(ms) ? dom : (1 - ms) * dom + ms * value(mm.m[:PFX]))

"Cell (i, ri)'s basket weight."
_basket(mm, i, ri) = mm.opts.les && mm.dsh !== nothing && haskey(mm.ht, (i, ri)) ?
    value(mm.m[:CPW][mm.ht[(i, ri)]]) : mm.d.theta_r[i, ri]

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
         kc = capital_cells(d, mm.opts);
         kj = [kc[j] * value(mm.m[:KSCJ][d.sectors[j]]) for j in J];
         _per_base(sum(value(mm.m[:PK][d.sectors[j]]) * kj[k] for (k, j) in enumerate(J);
                       init = 0.0), sum(kj), () -> "the capital rental of $r")) :
    value(mm.m[:PK][r])

"Nominal capital income of region r, a resource's rent with it, net of the capital tax."
_kinc(mm, r, kapf = 1.0) = (d = mm.d; J = sectors_in(d, findfirst(==(r), d.regions));
    kc = capital_cells(d, mm.opts);
    _rent_add(mm, J, kapf, kapf * value(mm.m[:KSC][r]) * (mm.opts.capital_market == :sectoral ?
        sum(value(mm.m[:PK][d.sectors[j]]) * kc[j] *
            value(mm.m[:KSCJ][d.sectors[j]]) for j in J; init = 0.0) :
        _pk(mm, r) * sum(kc[J]))))

"Rental region r's owner earns on its national-market stock less what its sectors pay for it."
function _kinc_inflow(mm, r, kapf)
    d, M = mm.d, mm.m
    J = sectors_in(d, findfirst(==(r), d.regions))
    used = sum(cd_in(M[:Y][d.sectors[j]], M[:PK]) * value(M[:Y][d.sectors[j]]) for j in J;
               init = 0.0)
    return value(M[:PK]) * (kapf * value(M[:KSC][r]) * sum(capital_cells(d, mm.opts)[J]) - used)
end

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
                    _value(_cdx(mm.m[:Y][d.sectors[j]], lc(k))) *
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
        return sum(_basket(mm, i, ri) * value(mm.m[:PDH][mm.ht[(i, ri)]])
                   for i in eachindex(d.sectors) if d.theta_r[i, ri] > 0)
    end
    return value(mm.m[:PC][r])
end

"Aggregate EV at base prices against benchmark spending; under LES, the period's committed bundle."
function equivalent_variation(mm, r)
    d = mm.d
    mm.opts.les || return value(mm.m[:HH][r]) / value(mm.m[:PC][r]) -
                          d.c0_r[findfirst(==(r), d.regions)]
    k, sr, s0 = _les_ev_parts(mm, r)
    return k + sr - s0
end

"LES ev's parts: the committed bundle's change at base prices, real supernumerary, its base."
function _les_ev_parts(mm, r)
    d = mm.d
    ri = findfirst(==(r), d.regions)
    hh = value(mm.m[:HH][r])
    gu = gross_up(d)[ri]
    g0 = gu * sum(@view d.gamma0[:, ri])
    sup = [(i, gu * (d.cons0[i, ri] - d.gamma0[i, ri])) for i in eachindex(d.sectors)
           if d.cons0[i, ri] - d.gamma0[i, ri] > 0]
    s0 = max(sum(last, sup; init = 0.0), 1e-9)
    csc = get(MPSGE.object_dict(mm.m), :CSC, nothing)
    ci = value(mm.m[:CSHK][r]) * (csc === nothing ? 1.0 : value(csc[r]))
    cmt = _committed(mm.opts)
    # the affine propensity's committed quantities join the bundle and leave the supernumerary
    ct, cb = cmt ? _autonomous_parts(mm, r, ri) : (0.0, 0.0)
    mm.dsh === nothing || return _ev_shifted(mm, ri, hh, gu, ci, g0, s0, ct, cb)
    q = [(i, cmt ? x - value(mm.m[:AQB][mm.ht[(i, ri)]]) : x) for (i, x) in sup]
    lp = sum(x * log(value(mm.m[:PDH][mm.ht[(i, ri)]])) for (i, x) in q if x > 0;
             init = 0.0) / max(sum(last, q; init = 0.0), 1e-9)
    return (ci - 1) * g0 + ct - cb, hh / exp(lp), s0 - cb
end

"LES ev's parts on period preferences."
function _ev_shifted(mm, ri, hh, gu, ci, g0, s0, ct, cb)
    M, ks = mm.m, [k for ((_, r), k) in _ht_pairs(mm) if r == ri]
    q = [value(M[:SNQ][k]) * value(M[:TST][k]) for k in ks]
    lp = sum(q[l] * log(value(M[:PDH][k])) for (l, k) in enumerate(ks) if q[l] > 0;
             init = 0.0) / sum(q)
    return gu * ci * sum(value(M[:GMQ][k]) for k in ks; init = 0.0) - g0 + ct - cb,
           hh / exp(lp), s0 - cb
end

"Region ri's benchmark spending ev counts from: consumption, and saving under welfare = :saving."
ev_base(mm, ri) = mm.d.c0_r[ri] + (mm.opts.welfare === :saving ? mm.hh.x[ri] : 0.0)

"ev at the benchmark population: spending equivalent over the `n` heads demand carries, less base."
ev_per_head(mm, ri, ev, n) = (ev + ev_base(mm, ri)) / n - ev_base(mm, ri)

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

_expr_cache(jm, key) = get!(() -> IdDict{Any,Any}(), jm.ext, key)
_netjm(N) = MPSGE.jump_model(MPSGE.model(MPSGE.commodity(N)))

# depth 0 reads variables only: built once per model
_cdx(N::MPSGE.Netput) =
    get!(() -> compensated_demand(N; depth = 0), _expr_cache(_netjm(N), :_cd_netput), N)
# MPSGE's sum on the netputs' kept expressions
_cdx(a, c) = get!(() -> sum(_cdx.(MPSGE.netputs(a, c)); init = 0),
                  _expr_cache(MPSGE.jump_model(MPSGE.model(a)), :_cd_pair), (a, c))
_chain(N) = get!(() -> MPSGE.parent_name_chain(N), _expr_cache(_netjm(N), :_cd_chain), N)

"Compensated input demand of `a` for `c` per unit of activity; the own-output leg is not one."
cd_in(a, c) = sum(_value(_cdx(N)) for N in MPSGE.netputs(a, c) if N isa MPSGE.Input; init = 0.0)

"Compensated output supply of `a` in `c` per unit of activity, sign flipped to positive."
cd_out(a, c) = -sum(_value(_cdx(N)) for N in MPSGE.netputs(a, c) if N isa MPSGE.Output;
                    init = 0.0)

"Variety price for buyers in region ri, or nothing where no destination cell exists."
function _pdv(mm, i, ri)
    mm.cet === nothing && return mm.m[:PD][mm.d.sectors[i]]
    id = get(mm.cet.ix, (i, ri), 0)
    return id == 0 ? nothing : mm.m[:PDR][id]
end

"Producer price of sector j: the revenue-weighted destination prices under :cet."
pd_price(mm, j) = mm.cet === nothing ? _val(mm.m[:PD][mm.d.sectors[j]]) :
    sum(mm.cet.dest[j, r] * _val(mm.m[:PDR][mm.cet.ix[(j, r)]])
        for r in eachindex(mm.d.regions) if mm.cet.dest[j, r] > 0) / mm.d.x0[j]

"Value of sector i's extra-system imports, through the import activity where it is nested."
import_value(mm, miv, i) = (d = mm.d; s = d.sectors[i];
    d.imp0[i] * _val(mm.m[:PWM][s]) * _val(mm.m[miv[i] ? :MIA : :Y][s]))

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

"National demand per good over its buyers: their benchmark cells on their own index."
function national_key(fdm, relsc)
    w = fdm .* reshape(relsc, 1, :)
    return w, vec(sum(w, dims = 2))
end

"Buyers' shares of a national row: the key, or the cells where signs flip."
function national_shares(fdm, relsc)
    w, wn = national_key(fdm, relsc)
    net = vec(sum(fdm, dims = 2))
    return [wn[i] * net[i] > 0 ? w[i, r] / wn[i] : net[i] != 0 ? fdm[i, r] / net[i] : 0.0
            for i in axes(fdm, 1), r in axes(fdm, 2)]
end

"Exports, imports and the consumption shares `cons[i, r]` at the solved equilibrium."
function trade_flows(mm::MacroModel, arm_r::Vector{Int}, pb; rowdem = nothing,
                     miv = nothing,
                     destock_attribution = :auto, relsc = ones(length(mm.d.regions)))
    d, M, opts = mm.d, mm.m, mm.opts
    S, Rg = d.sectors, d.regions
    n, R = length(S), length(Rg)
    cfg = resolved(d, opts)
    keep_external = cfg.keep_external
    pub = cfg.pub
    nb = pub ? nothing : national_budgets(d)
    xr, mr, cons = zeros(R), zeros(R), zeros(R, R)
    # a regional agent releases its own supply unless :origin; a national one buys the netted row
    hold = destock_attribution !== :origin && pub
    buy = hold ? zeros(n, R) : zeros(0, 0)   # cross-region purchases, the clamp's bound
    rel = Tuple{Int,Int,Float64}[]           # releases held back for it
    # depth = 0 reads the solved cost variable; rebuilding it is quadratic in the inputs
    f = _reader(MPSGE.jump_model(M))
    cd(a, c) = _value(f, _cdx(a, c))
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
            a = M[:AC][id]; lv = _val(f, a)
            # consumption's share of the composite: CA's demand, or the HT demands under les
            cdem = !con_arm ? 0.0 : opts.les ?
                sum(cd(M[:HT][k], M[:PCARM][id]) * _val(f, M[:HT][k])
                    for ((ii, rr), k) in htp
                    if rr == rb && !isempty(MPSGE.netputs(M[:HT][k], M[:PCARM][id]));
                    init = 0.0) :
                cd(M[:CA][Rg[rb]], M[:PCARM][id]) * _val(f, M[:CA][Rg[rb]])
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
            rb = d.region_of[j]; lv = _val(f, M[:Y][S[j]])
            for i in 1:n
                (d.Z0[i, j] > 0 && d.region_of[i] != rb) || continue
                cross!(i, rb, cd(M[:Y][S[j]], _pdv(mm, i, rb)) * lv)
            end
        end
    end

    if opts.les
        for ((i, rb), k) in _ht_pairs(mm)
            a = M[:HT][k]; lv = _val(f, a)
            keep_external && (mr[rb] += cd(a, M[:PFX]) * lv)
            con_arm && continue          # composite purchases are counted in the AC block
            q = cd(a, _pdv(mm, i, rb)) * lv
            cross!(i, rb, q)
            cons[d.region_of[i], rb] += q
        end
    else
        for rb in 1:R
            a = M[:CA][Rg[rb]]; lv = _val(f, a)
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
                a = M[sym][Rg[rb]]; lv = _val(f, a)
                for i in 1:n
                    if fdm[i, rb] < 0
                        hold && push!(rel, (i, rb, -fdm[i, rb] * relsc[rb]))
                    elseif fdm[i, rb] > 0
                        cross!(i, rb, cd(a, _pdv(mm, i, rb)) * lv)
                    end
                end
                keep_external && (mr[rb] += mx[rb] * lv)
            end
        elseif national_blocks(opts, cat)
            sym == :NVA && nb.n == 0 && continue
            q = leg_matrix(national_legs(mm, sym, fdm), n, R, f)
            w = national_shares(fdm, relsc)
            pooled = national_composites(opts, cat)
            for i in 1:n
                pos, net, tot = sum(max.(w[i, :], 0)), sum(w[i, :]), sum(q[i, :])
                # as the signed split: nests scaled by netted share, releases booked unless :origin
                sg = net > 0 && pos > net
                for rb in 1:R
                    q[i, rb] > 0 && cross!(i, rb, sg ? q[i, rb] * pos / net - pooled * q[i, rb] :
                                                       !pooled * q[i, rb])
                    sg && fdm[i, rb] < 0 && destock_attribution !== :origin &&
                        cross!(i, rb, tot * w[i, rb] / net)
                end
            end
            keep_external && (mr .+= opts.national_allocation === :value ?
                                     value.(national_fx(mm, sym)) : mx .* value(M[sym]))
        else
            sym == :NVA && nb.n == 0 && continue
            w = national_shares(fdm, relsc)
            a = M[sym]; lv = _val(f, a)
            for i in 1:n
                sum(view(fdm, i, :)) > 0 || continue
                q = cd(a, M[:PD][S[i]]) * lv
                for rb in 1:R
                    # the signed split nets the release inside its purchase; only :origin declines
                    if fdm[i, rb] < 0 && destock_attribution === :origin
                        continue
                    end
                    cross!(i, rb, q * w[i, rb])
                end
            end
            # the activity buys its import content whether or not any netted row is positive
            keep_external && (mr .+= mx .* lv)
        end
        # a release, booked where the legs are negative
        x = pub ? 0.0 : national_import_release(mx)
        if keep_external && x > 0
            neg, p = min.(mx, 0.0), _objs(M, :SCLN)[1]
            mr .-= x * (p === nothing ? 1.0 : value(p)) .* neg ./ sum(neg)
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
    # fixed by the build and the cells, so built once
    kept = get!(() -> Tuple{Symbol,Any,Any}[], MPSGE.jump_model(mm.m).ext, :_national_legs)
    for (s, w, legs) in kept
        s === sym && w === v && return legs
    end
    legs = _national_legs(mm, sym, v)
    push!(kept, (sym, v, legs))
    return legs
end
function _national_legs(mm, sym, v)
    d, M = mm.d, mm.m
    a = M[sym]
    cat = sym === :GA ? :government : sym === :IA ? :investment : :inventory
    national_composites(mm.opts, cat) && return _composite_legs(mm, a)
    q = national_cells(v)
    blk = mm.opts.national_allocation === :value
    under(N, i, r) = N isa MPSGE.Input &&
                     (blk ? blocknest(d.regions[r]) : natnest(d.base_of[i], d.regions[r])) in
                     _chain(N)
    return [(i, r, sum(_cdx(N)
                       for N in MPSGE.netputs(a, M[:PD][d.sectors[i]]) if under(N, i, r);
                       init = 0) * a)
            for r in axes(q, 2) for i in axes(q, 1) if q[i, r] > 0]
end

"Purchase expressions `(i, r, q)` of activity a by origin, through region r's composites."
function _composite_legs(mm, a)
    d, M = mm.d, mm.m
    legs = Tuple{Int,Int,Any}[]
    for id in eachindex(mm.arm_r)
        c, ac, r = M[:PCARM][id], M[:AC][id], mm.arm_r[id]
        ns = [N for N in MPSGE.netputs(a, c) if N isa MPSGE.Input]
        isempty(ns) && continue
        buy = sum(_cdx(N) for N in ns) * a / cd_out(ac, c)
        for i in eachindex(d.sectors)
            p = _pdv(mm, i, r)
            ins = p === nothing ? [] : [N for N in MPSGE.netputs(ac, p) if N isa MPSGE.Input]
            isempty(ins) || push!(legs, (i, r, buy * sum(_cdx(N) for N in ins)))
        end
    end
    return legs
end

"Per buying region, the forex purchase expression of a national activity's `:value` blocks."
function national_fx(mm, sym)
    M = mm.m
    a = M[sym]
    return [sum(_cdx(N) for N in MPSGE.netputs(a, M[:PFX])
                if N isa MPSGE.Input && blocknest(rb) in _chain(N);
                init = 0) * a for rb in mm.d.regions]
end

"Solved `(origin, buying region)` purchases of the legs from `national_legs`."
function leg_matrix(legs, n, R, f = _resval)
    q = zeros(n, R)
    for (i, r, e) in legs
        q[i, r] += _value(f, e)
    end
    return q
end

"Compensated input or output quantity of `a` in `c` per unit, its expressions kept in `cache`."
function _cdq(cache, a, c, inp::Bool, f = _resval)
    es = get!(cache, (a, c, inp)) do
        [_cdx(N) for N in MPSGE.netputs(a, c) if inp ? N isa MPSGE.Input : N isa MPSGE.Output]
    end
    q = _sumval(f, es)
    return inp ? q : -q
end

"A writer of an activity's purchases by origin variety, composites apportioned by origin share."
function _origin_flows(mm, cache, links = Dict{Any,Vector{Int}}())
    d, M = mm.d, mm.m
    n, K = length(d.sectors), length(mm.arm_r)
    f = _reader(MPSGE.jump_model(M))
    # what an activity buys is fixed by the build, so found once
    bought(a, rb) = get!(links, (a, rb)) do
        [i for i in 1:n if (c = _pdv(mm, i, rb); c !== nothing && !isempty(MPSGE.netputs(a, c)))]
    end
    comps(a, rb) = get!(links, (a, :composite, rb)) do
        [id for id in 1:K if mm.arm_r[id] == rb && !isempty(MPSGE.netputs(a, M[:PCARM][id]))]
    end
    vlegs(a, rb) = get!(cache, (a, rb, :varieties)) do
        Any[(i, _cdq_exprs(cache, a, _pdv(mm, i, rb))) for i in bought(a, rb)]
    end
    clegs(a, rb) = get!(cache, (a, rb, :composites)) do
        Any[(id, _cdq_exprs(cache, a, M[:PCARM][id])) for id in comps(a, rb)]
    end
    acsh = [Dict{Int,Float64}() for _ in 1:K]
    for id in 1:K
        a, rb = M[:AC][id], mm.arm_r[id]
        # per unit of composite output; the input-quantity sum matches it only at benchmark
        oq = _cdq(cache, a, M[:PCARM][id], false, f)
        for (i, es) in vlegs(a, rb)
            acsh[id][i] = _sumval(f, es) / max(oq, 1e-300)
        end
    end
    # composites are pass-throughs, so their throughput lands on the origin sectors
    function buys!(col, a, lv, rb)
        for (i, es) in vlegs(a, rb)
            col[i] += _sumval(f, es) * lv
        end
        for (id, es) in clegs(a, rb)
            q = _sumval(f, es) * lv
            for (i, s) in acsh[id]
                col[i] += q * s
            end
        end
        return col
    end
    return buys!
end

"The input expressions `_cdq` sums for `a` in `c`."
_cdq_exprs(cache, a, c) = get!(cache, (a, c, true)) do
    [_cdx(N) for N in MPSGE.netputs(a, c) if N isa MPSGE.Input]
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
            q = sum(_cdx(N) for N in MPSGE.netputs(a, good(i, r)) if N isa MPSGE.Input;
                    init = 0) * a
            push!(legs[r], (hc[i, r], q))
        end
    end
    return legs
end

"Emissions embodied in each region's final demand, at the solved coefficients."
emissions_footprint(mm::MacroModel; kw...) = _footprint(mm, nothing; kw...)

function _footprint(mm, Zq; rowdem = nothing, ccarb = nothing, fuelq = nothing,
                    cache = Dict{Any,Vector{Any}}(), relsc = ones(length(mm.d.regions)),
                    natsc = 1.0)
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
    Z = Zq === nothing ? zeros(n, n) : Zq
    Zq === nothing && for j in 1:n
        buys!(view(Z, :, j), M[:Y][S[j]], sout[j], d.region_of[j])
    end
    y = zeros(n, R)
    if opts.les
        for ((i, r), k) in _ht_pairs(mm)
            buys!(view(y, :, r), M[:HT][k], _val(M[:HT][k]), r)
        end
    else
        for r in 1:R
            buys!(view(y, :, r), M[:CA][Rg[r]], _val(M[:CA][Rg[r]]), r)
        end
    end
    pbr = public_budgets(d, opts)
    nvt = pub ? 0.0 : national_budgets(d).n
    nkey = Dict{Symbol,Matrix{Float64}}()
    for (sym, fdm, bud, mx, cat) in ((:GA, d.gov_r, pbr.g, pbr.mg, :government),
                                     (:IA, d.inv_r, pbr.i, pbr.mi, :investment),
                                     (:NVA, d.invnt_r, pbr.n, pbr.mn, :inventory))
        if pub
            for r in 1:R
                (sym != :NVA || bud[r] > 0) &&
                    buys!(view(y, :, r), M[sym][Rg[r]], _val(M[sym][Rg[r]]), r)
                for i in 1:n
                    fdm[i, r] < 0 && (y[i, r] += fdm[i, r] * relsc[r])
                end
            end
        else
            qcol = zeros(n)
            nested = national_blocks(opts, cat) && (sym != :NVA || nvt > 0)
            nested && (y .+= leg_matrix(national_legs(mm, sym, fdm), n, R))
            if !nested && (sym != :NVA || nvt > 0)
                a = M[sym]
                lv = _val(a)
                for i in 1:n
                    isempty(MPSGE.netputs(a, M[:PD][S[i]])) && continue
                    qcol[i] += cd_in(a, M[:PD][S[i]]) * lv
                end
            end
            net = vec(sum(fdm, dims = 2))
            for i in 1:n
                net[i] < 0 && (qcol[i] += net[i] * natsc)
            end
            nkey[sym] = national_shares(fdm, relsc)
            for i in 1:n, r in 1:R
                y[i, r] += qcol[i] * nkey[sym][i, r]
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
        opts.carbon_levy == :fuel ? fuel_content(d, opts) : zeros(0, 0)
    # the caller's own pass over the levied legs is the same quantity, already read
    impc, qa = import_carbon(d, opts), fuel_account(d, opts)
    # each emitter's CO2 factor in force; the caller's fuel quantity carries it already
    efp = _ef_params(mm)
    ef(i) = _ef(efp, :co2, i)
    fq(i) = fuelq !== nothing ? fuelq[i] :
            (sum(q[k, i] * Z[k, i] for k in 1:n if q[k, i] > 0; init = 0.0) +
             (impc[i] > 0 ? impc[i] * _val(M[:MIA][S[i]]) : 0.0)) * ef(i)
    # the output scale is the destination legs', so it matches the sectoral frame under :cet
    sc(i) = x[i] / d.x0[i]
    fco2(i) = isempty(q) && fuelq === nothing ? d.co2[i] * sc(i) * ef(i) :
        (d.co2[i] - sum(view(qa, :, i)) - impc[i]) * sc(i) * ef(i) + fq(i)
    e = [x[i] > 1e-12 ? fco2(i) / x[i] : 0.0 for i in 1:n]
    A = Z ./ reshape(max.(x, 1e-300), 1, n)
    emb = (I - transpose(A)) \ e
    return (fr = [sum(emb[i] * y[i, r] for i in 1:n) for r in 1:R],
            fext = sum(emb .* yx), nkey)
end
