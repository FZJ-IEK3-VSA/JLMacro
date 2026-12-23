# run_dynamics, after a period: accounts, rows and the state carried forward.

"Aggregate expenditure accounts of the solved period."
function _aggregates(dc, pp)
    @boxed (; rowdem, M, hhlev, hhcarb, mm, Rg, pub, R, IVR, pb, nb, g_base, i_base, n_base, d, dyn,
              g_net, i_net, n_net, keep_external, miv, S, natfx, sc, scn) = dc
    exports = sum(value(rowdem[s]) for s in S if haskey(rowdem, s); init = 0.0)
    creal = sum((_cbud(mm, r) + hhlev(r) + hhcarb(ri)) / consumer_price(mm, r)
                for (ri, r) in enumerate(Rg))
    if pub
        gact = [value(M[:GA][r]) for r in Rg]
        iact = [value(M[:IA][r]) for r in Rg]
        nact = zeros(R)
        for ri in IVR
            nact[ri] = value(M[:NVA][Rg[ri]])
        end
        greal = sum(pb.g[ri] * gact[ri] - pb.dg[ri] * sc[ri] for ri in 1:R)
        ireal = sum(pb.i[ri] * iact[ri] - pb.di[ri] * sc[ri] for ri in 1:R)
        nreal = sum(pb.n[ri] * nact[ri] - pb.dn[ri] * sc[ri] for ri in 1:R)
        gimp = sum(pb.mg[ri] * gact[ri] for ri in 1:R)
        iimp = sum(pb.mi[ri] * iact[ri] for ri in 1:R)
        nimp = sum(pb.mn[ri] * nact[ri] for ri in 1:R)
    else
        nva = nb.n > 0 ? value(M[:NVA]) : 0.0
        greal = g_base * value(M[:GA]) - nb.dg * scn[]
        ireal = i_base * value(M[:IA]) - nb.di * scn[]
        nreal = n_base * nva - nb.dn * scn[]
        gimp, iimp, nimp = (natfx !== nothing ?
            [haskey(natfx, k) ? sum(value, natfx[k]) : 0.0 for k in (:GA, :IA, :NVA)] :
            (sum(national_imports(d.m_g0)) * value(M[:GA]),
             sum(national_imports(d.m_i0)) * value(M[:IA]), sum(national_imports(d.m_n0)) * nva)) .-
            map(m -> national_import_release(m) * scn[], (d.m_g0, d.m_i0, d.m_n0))
    end
    lvl = dyn.agg_units !== :legacy
    agg_gov = lvl ? greal : greal / g_net
    agg_inv = lvl ? ireal : ireal / i_net
    agg_nva = lvl ? nreal : (n_net != 0 ? nreal / n_net : 0.0)
    imports = 0.0
    if keep_external
        hh_imp = mm.opts.les ?
            sum(_value(compensated_demand(M[:HT][k], M[:PFX]; depth = 0)) *
                value(M[:HT][k]) for (_, k) in _ht_pairs(mm)) :
            sum(_value(compensated_demand(M[:CA][r], M[:PFX]; depth = 0)) *
                value(M[:CA][r]) for r in Rg)
        imports = sum(import_value(mm, miv, j) for j in eachindex(S)) +
                  gimp + iimp + nimp + hh_imp
    end
    agg_gdp = creal + greal + ireal + nreal + exports - imports
    agg_con = creal
    return (; agg_gdp, agg_con, agg_gov, agg_inv, agg_nva, gact = pub ? gact : nothing,
              iact = pub ? iact : nothing, nact = pub ? nact : nothing)
end

"Receipts, prices and releases lagged into the next period."
function _roll_receipts!(dc)
    (; update_taxrev!, taxrev, carbprev, carbsplit, nagent, payprev, paysplit, kapprev,
       kapsplit, ftxprev, ftxsplit, pub, R, pg_lag, M, Rg, pinv_lag, IVR, pnv_lag, nb,
       relg_lag, relv, relq, reli_lag, reln_lag, blkbase, blkp_lag, dyn, pfx_prev) = dc
    update_taxrev!(taxrev)
    carbprev .= carbsplit.(1:nagent)
    payprev .= paysplit.(1:nagent)
    kapprev .= kapsplit.(1:nagent)
    ftxprev .= ftxsplit.(1:nagent)
    pfx_prev[] = value(M[:PFX])
    if pub
        for ri in 1:R
            pg_lag[ri] = value(M[:PG][Rg[ri]])
            pinv_lag[ri] = value(M[:PINV][Rg[ri]])
        end
        for ri in IVR
            pnv_lag[ri] = value(M[:PNV][Rg[ri]])
        end
    else
        pg_lag[1] = value(M[:PG])
        pinv_lag[1] = value(M[:PINV])
        pnv_lag[1] = nb.n > 0 ? value(M[:PNV]) : 1.0
    end
    for ((_, bl), p) in zip(blkbase, blkp_lag)
        dyn.block_shares === :lagged && (p .= [value(e) / u0 for (_, e, u0, _) in bl])
    end
    for i in 1:nagent
        relg_lag[i] = relv(relq.g[i])
        reli_lag[i] = relv(relq.i[i])
        reln_lag[i] = relv(relq.n[i])
    end
end

"Regional trade flows and the government debt stock."
function _trade_and_debt!(dc, pp)
    (; mm, pb, miv, rowdem, keep_external, dyn, tb0, cpi0, nagent, gdef0, gdefval, debt, Rg,
       sc) = dc
    (; t) = pp
    xr, mr, corig = trade_flows(mm, mm.arm_r, pb; miv = miv,
                                rowdem = keep_external ? rowdem : nothing,
                                destock_attribution = dyn.destock_attribution, relsc = sc)
    if t == 1
        cpi0 .= [cpi_index(mm, r) for r in Rg]
        tb0 .= xr .- mr
        for i in 1:nagent
            gdef0[i] = gdefval(i)
        end
    else
        debt .= _debt_next(dc)
    end
    return (; xr, mr, corig)
end

"Each agent's stock as the solved period books it on the opening stock, nothing recorded."
function _debt_next(dc)
    (; mm, dyn, cpi0, nagent, gdef0, gdefval, debt, pub, d, Rg, asc, ascp) = dc
    cpi = [cpi_index(mm, r) for r in Rg]
    # the benchmark deficit the debt nets, at this period's consumer prices under :real
    rp = debt_deviation_basis_of(mm.opts, dyn) === :real ? cpi ./ cpi0 : ones(length(Rg))
    ap = pub ? rp : [sum(d.c0_r .* rp) / sum(d.c0_r)]
    f(i) = dyn.debt_interest_incidence === :government ? 1.0 : 1 + _perreg(dyn.debt_interest, i)
    # under :constant_ratio the opening stock rides the scale and only the deviation compounds
    b(i) = dyn.stock_path === :law ? f(i) * debt[i] :
           (d0 = _perreg(dyn.debt0, i); f(i) * (debt[i] - d0 * ascp(i)) + d0 * asc(i))
    return [b(i) + gdefval(i) -
            (dyn.debt_accumulation === :deficit ? 0.0 : gdef0[i] * ap[i] * asc(i))
            for i in 1:nagent]
end

"Production-side volume per region and for the world, fixed-base or chain-linked."
function _product!(dc, pp)
    (; prodgdp, chained, prodflows, prodprices, prodrates, prodval, bench, chain, R, Rg,
       sacc) = dc
    (; corig, t) = pp
    prodgdp || sacc || return (; vgdp = nothing, wgdp = nothing, accts = nothing, flows = nothing)
    fl = prodflows()
    cur = chained || sacc || t == 1 ? (prodprices()..., prodrates()...) : nothing
    P, pm, pfx, tfd, ty, co, cf, du = something(cur, ntuple(_ -> nothing, 8))
    # the benchmark valuation carries the carbon and duty rates period one levies
    t == 1 && (bench.c .= corig; bench.co .= co; bench.cf .= cf; _copy_duty!(bench.du, du))
    vn = chained || sacc ? prodval(fl, corig, P, pm, pfx, tfd, ty, co, cf, du) : nothing
    accts = sacc ? _sector_accounts(dc, fl, t, cur, vn) : nothing
    dc.dutyframe === nothing || _duty_rows!(dc, fl, t, cur)
    prodgdp || return (; vgdp = nothing, wgdp = nothing, accts, flows = fl)
    vb = prodval(fl, bench.c, bench.P, bench.pm, bench.pfx)
    chained || return (; vgdp = vb, wgdp = nothing, accts, flows = fl)
    if t == 1
        chain.g .= vb
        chain.wg[] = sum(vb)
    else
        # this period's quantities at last period's prices, rates and shares, over its value
        vl = prodval(fl, chain.c, chain.P, chain.pm, chain.pfx[], chain.tfd, chain.ty, chain.co,
                     chain.cf, chain.du)
        chain.g .*= vl ./ chain.vn
        chain.wg[] *= sum(vl) / sum(chain.vn)
    end
    chain.P .= P
    chain.pm .= pm
    chain.pfx[] = pfx
    chain.tfd .= tfd
    chain.ty .= ty
    chain.co .= co
    chain.cf .= cf
    _copy_duty!(chain.du, du)
    chain.c .= corig
    chain.vn .= vn
    bad = [Rg[ri] for ri in 1:R if !(chain.vn[ri] > 0)]
    isempty(bad) || stop_run("period $t: the product of $(join(bad, ", ")) at its own prices \
        is not positive, so the next chain link is undefined; use gdp_index = :fixed_base")
    return (; vgdp = copy(chain.g), wgdp = chain.wg[], accts, flows = fl)
end

# the sector frame's account columns, in the order `_sector_accounts` returns them
const SECTOR_ACCOUNTS = (:gross_output, :gross_output_nominal, :value_added,
                         :value_added_nominal, :energy, :energy_nominal)
# the regional frame's income and spending parts at current prices, in the frame's order
const REGIONAL_ACCOUNTS = (:compensation_nominal, :capital_income_nominal, :consumption_nominal,
                           :government_nominal, :investment_nominal, :inventories_nominal,
                           :exports_nominal, :imports_nominal)
# the parts a national public agent, buying for every region, leaves without a region
const REGIONAL_ACCOUNTS_PUBLIC = (:government_nominal, :investment_nominal, :inventories_nominal,
                                  :exports_nominal, :imports_nominal)
# the aggregate frame's product and spending at current prices, trade across the system's border
const AGG_ACCOUNTS = (:gdp_nominal, :gdp_nominal_expenditure, :consumption_nominal,
                      :government_nominal, :investment_nominal, :inventories_nominal,
                      :exports_nominal, :imports_nominal)

"The regional account columns a build records: all under regional public agents."
_regional_accounts(pub) =
    pub ? REGIONAL_ACCOUNTS : filter(!in(REGIONAL_ACCOUNTS_PUBLIC), REGIONAL_ACCOUNTS)

"Chained volume v linked by this value at last prices over last nominal; zero within scale."
function _chain_link(v, last, this, scale)
    # a value added that small against output is noise, and its ratio no growth rate
    zero(x) = abs(x) <= 1e-9 * scale
    return zero(last) && zero(this) ? v : _linked(last, scale) ? v * this / last : NaN
end
"Whether a last nominal value links by its ratio: positive and above zero within scale."
_linked(last, scale) = !(abs(last) <= 1e-9 * scale) && last > 0

"Each buying region's duty take by user at the period's prices and rates, in the duties frame."
function _duty_rows!(dc, fl, t, cur)
    (; d, R, Rg, dutyframe) = dc
    P, pm, _, _, _, _, _, du = cur
    dz, df = _duty_int(d, fl, P, pm, du), _duty_final(fl, P, du)
    for x in 1:R
        push!(dutyframe, (period = t, region = Rg[x], intermediate = sum(dz[sectors_in(d, x)]),
                          consumption = df[x, 1], government = df[x, 2], investment = df[x, 3],
                          inventory = df[x, 4]))
    end
    return
end

"Each sector's account columns, and each region's product at its prices and household energy."
function _sector_accounts(dc, fl, t, cur, vn)
    (; prodsect, prodout, bench, chain, schain, chained, emk, egw, d, nS, R, S, pub, ext) = dc
    P, pm, pfx, _, ty, co, cf, du = cur
    van, gon = prodsect(fl, P, pm, ty, co, cf, du), prodout(fl, P)
    va, go = prodsect(fl, bench.P, bench.pm), prodout(fl, bench.P)
    if chained
        if t == 1
            schain.va .= va
            schain.go .= go
        else
            was = isnan.(schain.va) .| isnan.(schain.go)
            for j in eachindex(S)
                _kink!(dc, _linked(schain.van[j], schain.gon[j]) &&
                           _linked(schain.gon[j], schain.gon[j]) ? nothing : :lower, "clip",
                       "chain_link", S[j])
            end
            schain.va .= _chain_link.(schain.va, schain.van,
                                      prodsect(fl, chain.P, chain.pm, chain.ty, chain.co,
                                               chain.cf, chain.du), schain.gon)
            schain.go .= _chain_link.(schain.go, schain.gon, prodout(fl, chain.P), schain.gon)
            new = (isnan.(schain.va) .| isnan.(schain.go)) .& .!was
            any(new) && @warn "period $t: the sector accounts of $(join(S[new], ", ")) were \
                not positive at last period's own prices, so their volumes are NaN from here \
                on; use gdp_index = :fixed_base"
        end
        schain.van .= van
        schain.gon .= gon
        va, go = copy(schain.va), copy(schain.go)
    end
    en = [sum(egw[i] * fl.Z[i, j] for i in 1:nS) for j in 1:nS]
    enn = [sum(P[i, d.region_of[j]] * fl.Z[i, j] for i in 1:nS if emk[i]; init = 0.0)
           for j in 1:nS]
    hh = [sum(egw[i] * fl.F[i, r, 1] for i in 1:nS) for r in 1:R]
    # the spending side at current prices, where regional agents make it a side of its own
    tr = pub && ext ? _trade_nominal(dc, fl, P, pm, pfx) : nothing
    sp = ext ? _spending_nominal(dc, tr) : nothing
    return (; cols = (go, gon, va, van, en, enn), hh, gdpn = copy(vn),
              exn = pub && ext ? _expenditure_nominal(dc, fl, P, pm, pfx; tr) : nothing,
              spend = sp, aggn = ext ? _aggregate_nominal(dc, fl, pm, pfx, sp) : nothing)
end

"Trade aggregates, capital income, foreign assets and the inventory scale."
function _period_stocks!(dc, pp)
    (; dyn, mm, M, S, osc, nS, kinc, Rg, kapf0, evolve, nfa_nom, inv_regional, R, member,
       savn_prev, pool_of, npool, kload, pub, krel, ownw, nfa, tb0, nl0, eq0, nvsc, d, anchored,
       fs0, fs0set, ivol, capital_path, assets, sc, xsc, xscp, lsh, invlev, kbase) = dc
    (; xr, mr, iact, t) = pp
    # the investor's part of the lever at its price: its host's under :debt, else bought in shares
    lev = any(>(0), lsh) && (evolve || nfa_nom)
    debt = lev && mm.opts.external.financing === :debt
    levv = lev ? [lsh[x] > 0 ? invlev(Rg[x]) : 0.0 for x in 1:R] : nothing
    # the aggregate frame sums the regional flows, so closed-table trade is visible
    agg_exp = sum(xr)
    agg_imp = sum(mr)
    market = dyn.gdp_valuation == :market
    # the transformation supplies the destination legs, so output is their sum
    sout = mm.cet === nothing ? value.(getindex.(Ref(M[:Y]), S)) : osc.(1:nS)
    kinc .= _kinc.(Ref(mm), Rg, kapf0)
    if evolve || nfa_nom
        # financing weights: last period's positive market saving over the pool, or the host
        fw = inv_regional ? ones(R) :
             [member[ri] ? _floored(dc, savn_prev[ri], 0.0, "financing_saving", Rg[ri]) : 0.0
              for ri in 1:R]
        fsum = [sum(fw[ri] for ri in 1:R if pool_of(ri) == p; init = 0.0) for p in 1:npool]
        fshare = [fsum[pool_of(ri)] > 0 ? fw[ri] / fsum[pool_of(ri)] : 0.0 for ri in 1:R]
        # a host whose stock adds nothing keeps its column, so its outlay is owned as before
        ia = pub ? iact : ivol === nothing ? fill(value(M[:IA]), R) : ivol()
        addv = [kload[x] * ia[x] - krel[x] * sc[x] for x in 1:R]
        addl = debt ? [levv[x] / (value(M[:PINV][Rg[x]]) * kbase[x]) for x in 1:R] : nothing
        addb = debt ? addv .- addl : addv
        gate = [evolve && addv[x] > 0 && fsum[pool_of(x)] > 0 for x in 1:R]
        evolve && foreach(x -> _kink!(dc, _side(addv[x], nextfloat(0.0)), "sign", "new_capital",
                                      Rg[x]), 1:R)
        # each pool's reference shares are those of its first period with positive saving
        for ri in 1:R
            p = pool_of(ri)
            fs0set[p] || fsum[p] <= 0 || (fs0[ri] = fshare[ri])
        end
        fs0set .|= fsum .> 0
        nw = anchored ? _anchored_shares(dc, fshare, addb, gate) : nothing
        fin(ri, x) = !gate[x] ? ownw[ri, x] : anchored ? nw[ri, x] :
            pool_of(ri) == pool_of(x) ? fshare[ri] : 0.0
    end
    # under :constant_ratio the opening stock rides the scale and only the deviation compounds
    cr = dyn.stock_path === :constant_ratio
    n0 = [_perreg(dyn.nfa0, ri) for ri in 1:R]
    if !nfa_nom
        t > 1 && (nfa .= cr ? (1 .+ dyn.nfa_interest) .* (nfa .- n0 .* xscp) .+ n0 .* xsc .+ xr .-
                              mr .- tb0 .* xsc :
                         (1 .+ dyn.nfa_interest) .* nfa .+ xr .- mr .- tb0 .* xsc)
    else
        nlv = [value(mm.nl[ri]) for ri in 1:R]
        ibv = [value(M[:IBUD][r]) * _iscale(mm, r) * _anc(mm) for r in Rg]
        lev && !debt && (ibv .+= levv)
        eqn = [sum(fin(ri, x) * ibv[x] for x in 1:R) - ibv[ri] for ri in 1:R]
        # a held copy books the equity flow that bought the claims it holds
        assets[] && capital_path !== nothing && dyn.capital_accum && length(capital_path) >= t &&
            (eqn = copy(capital_path[t][4]))
        if t == 1
            nl0 .= nlv
            eq0 .= eqn
        else
            # paid interest reaches the lending row, so the stock carries no accrual of its own
            paid = mm.opts.nfa_interest_incidence === :paid
            f = paid ? 1.0 : 1 .+ dyn.nfa_interest
            nfa .= cr ? f .* (nfa .- n0 .* xscp) .+ n0 .* xsc .+ (nlv .- nl0 .* xsc) .-
                        (eqn .- eq0 .* xsc) :
                        f .* nfa .+ (nlv .- nl0 .* xsc) .- (eqn .- eq0 .* xsc)
        end
    end
    if dyn.inventory_rule === :output
        for k in eachindex(nvsc)
            Jk = pub ? sectors_in(d, k) : eachindex(S)
            nvsc[k] = _per_base(sum(d.x0[j] * sout[j] for j in Jk), sum(d.x0[Jk]), "output")
        end
    end
    return (; agg_exp, agg_imp, market, sout, fin = evolve || nfa_nom ? fin : nothing,
              gate = evolve || nfa_nom ? gate : nothing, addv = evolve || nfa_nom ? addv : nothing,
              addl = evolve || nfa_nom ? addl : nothing, eqn = nfa_nom ? eqn : nothing)
end

"Shares of new capital that hold outside stakes and move inside ones by the change in financing."
function _anchored_shares(dc, fshare, addv, gate)
    (; R, Rg, M, pub, W0, kload, krel, fs0, kbase, pool_of, npool, inv_regional, member, sc) = dc
    inside(o, x) = pool_of(o) == pool_of(x) && (inv_regional || member[o])
    n, beta, m = zeros(R, R), zeros(R, R), zeros(R)
    for x in 1:R
        gate[x] || continue
        F = sum(W0[o, x] for o in 1:R if !inside(o, x); init = 0.0)
        raw = (kload[x] - krel[x]) * sc[x] / addv[x]
        F == 0 || _kink!(dc, _side(raw, 0.0, 1 / F), "clip", "outside_stake", Rg[x])
        phi = F == 0 ? 0.0 : min(max(raw, 0.0), 1 / F)
        m[x] = 1 - F * phi
        wi = sum(W0[o, x] for o in 1:R if inside(o, x); init = 0.0)
        for o in 1:R
            inside(o, x) || (n[o, x] = W0[o, x] * phi)
            beta[o, x] = wi == 0 ? Float64(o == x) : inside(o, x) ? W0[o, x] / wi : 0.0
        end
    end
    dlt = fshare .- fs0
    pinv(x) = value(pub ? M[:PINV][Rg[x]] : M[:PINV])
    w = [gate[x] ? m[x] * pinv(x) * kbase[x] * addv[x] : 0.0 for x in 1:R]
    wp = [sum(w[x] for x in 1:R if pool_of(x) == p; init = 0.0) for p in 1:npool]
    np = [sum(max(dlt[o], 0.0) for o in 1:R if pool_of(o) == p; init = 0.0) for p in 1:npool]
    b = [wp[pool_of(o)] > 0 ? sum(beta[o, x] * w[x] for x in 1:R) / wp[pool_of(o)] : 0.0
         for o in 1:R]
    c = [b[o] > 0 ? min(max(-dlt[o], 0.0), b[o]) / b[o] : 0.0 for o in 1:R]
    for o in 1:R
        _kink!(dc, _side(dlt[o], 0.0), "sign", "share_change", Rg[o])
        _kink!(dc, b[o] > 0 ? _side(-dlt[o], -Inf, b[o]) : nothing, "cap", "share_cut", Rg[o])
    end
    for x in 1:R
        gate[x] || continue
        cut = sum(beta[o, x] * c[o] for o in 1:R)
        for o in 1:R
            gain = np[pool_of(x)] > 0 && pool_of(o) == pool_of(x) ?
                max(dlt[o], 0.0) / np[pool_of(x)] : 0.0
            n[o, x] += m[x] * (beta[o, x] * (1 - c[o]) + gain * cut)
        end
    end
    return n
end

# under LES by sector: households' purchases from it, then committed and LES-good columns
const LES_SECTOR_COLUMNS = (:household_consumption, :household_spending,
                            :household_committed_spending, :household_les_consumption,
                            :household_les_spending)

"Add leg x of an LES good, its quantity and unit prices in LES units, to an origin's content."
function _add_content!(con, o, x, gu)
    y = get(con, o, (0.0, 0.0, 0.0, 0.0, 0.0))
    con[o] = (y[1] + x[1] * gu, y[2] + x[2], y[3] + x[3], x[4] / gu, x[5] / gu)
    return
end

"Per sector: origin content and its spending, committed spending, LES goods; surplus by region."
function _les_goods(dc, t, cx)
    (; mm, M, d, gu, nS, R, Rg, hcell) = dc
    q, v, cv, ql, vl, sup = zeros(nS), zeros(nS), zeros(nS), zeros(nS), zeros(nS), zeros(R)
    csc(r) = mm.opts.baseline_scale ? value(M[:CSC][Rg[r]]) : 1.0
    comp = consumption_composites(mm.opts)
    # the affine propensity's committed autonomous quantities, the period's weights on its bundle
    aq = _committed(mm.opts)
    cells = []
    # each origin's content of the region's LES goods, LES units, where it is not the good itself
    con = [Dict{Int,NTuple{5,Float64}}() for _ in 1:R]
    # the goods' purchases from outside the system, apart from every origin
    out = [Dict{Int,NTuple{5,Float64}}() for _ in 1:R]
    for ((i, r), k) in _ht_pairs(mm)
        p, c = value(M[:PDH][k]), value(M[:HT][k]) * d.cons0[i, r] * gu[r]
        # the committed quantity as the household's endowment states it, the period's if shifted
        g = (mm.dsh === nothing ? d.gamma0[i, r] : value(M[:GMQ][k])) * gu[r] *
            value(M[:CSHK][Rg[r]]) * csc(r)
        aq && (g += value(M[:AQW][k]) * value(M[:AUT][Rg[r]]) / value(M[:SPROP][Rg[r]]))
        ql[i] += c
        vl[i] += p * c
        cv[i] += p * g
        sup[r] += p * (c - g)
        a, lv = M[:HT][k], value(M[:HT][k])
        bp = _basic_cost(mm, a, cx) / (d.cons0[i, r] * gu[r])
        push!(cells, (r, i, c, g, p, bp))
        # the LES good's value over its inputs' cost: the take on the good, spread by value
        f = p * d.cons0[i, r] * gu[r] / _input_cost(a)
        xo, po, ppo = _outside_leg(M, a, lv, f)
        if !comp && xo === nothing
            q[i] += c
            v[i] += p * c
            continue
        end
        legs = comp ? _composite_buys(mm, a, lv, r, cx, f) : _variety_buy(mm, a, lv, i, r, f)
        foreach(((o, x),) -> _add_content!(con[r], o, x, gu[r]), legs)
        xo === nothing || _add_content!(out[r], 0, (xo, xo * po, xo * ppo, ppo, po), gu[r])
    end
    for r in 1:R, (o, x) in con[r]
        q[o] += x[1]
        v[o] += x[3]
    end
    have = Set((r, i) for (r, i) in first.(cells, 2))
    # an origin bought through a composite with no LES good of its own: a row of content only
    for r in 1:R, (o, x) in con[r]
        (r, o) in have || push!(cells, (r, o, 0.0, 0.0, NaN, NaN))
    end
    # the region's purchases from outside the system: a row of content only, after the goods
    foreach(r -> isempty(out[r]) || push!(cells, (r, nS + 1, 0.0, 0.0, NaN, NaN)), 1:R)
    unit(x, k) = x[1] > 0 ? x[k] / x[1] : x[k == 2 ? 5 : 4]
    # one row per good and region, regions in order
    for (r, i, c, g, p, bp) in sort!(cells; by = x -> x[1:2])
        x = i > nS ? out[r][0] : get(con[r], i, nothing)
        ct, cb, cp = x === nothing ? (c, bp, p) : (x[1], unit(x, 2), unit(x, 3))
        isnan(p) && ((p, bp) = (cp, cb))
        push!(hcell, (period = t, sector = i > nS ? OUTSIDE_GOOD : d.sectors[i], region = Rg[r],
                      consumption = c, committed = g, price = p, basic_price = bp,
                      purchaser_price = p, content = ct, content_basic_price = cb,
                      content_purchaser_price = cp))
    end
    return (; cols = (q, v, cv, ql, vl), sup)
end

"Activity a's purchase of variety i in region r, as `_composite_buys` gives an origin's."
function _variety_buy(mm, a, lv, i, r, f)
    c = _pdv(mm, i, r)
    x, p = cd_in(a, c) * lv, value(c)
    u = p * _leg_factor(a, c) * f
    return Dict(i => (x, x * p, x * u, u, p))
end

"A tax rate, reference price or quantity at the solution, a number as it stands."
_num(x) = x isa Real ? Float64(x) : _value(x)

"Over the price of c, what activity a pays per unit of its legs in c: their taxes, by quantity."
function _leg_factor(a, c)
    q, v, s, n = 0.0, 0.0, 0.0, 0
    for N in MPSGE.netputs(a, c)
        N isa MPSGE.Input || continue
        x = _value(_cdx(N))
        g = (1 + sum(_num(MPSGE.tax(y)) for y in MPSGE.taxes(N); init = 0.0)) /
            _num(MPSGE.reference_price(N))
        q, v, s, n = q + x, v + x * g, s + g, n + 1
    end
    return q > 0 ? v / q : s / n
end

"Activity a's cost per unit of its level, each leg at what the activity pays for it."
_input_cost(a) = sum(value(c) * _leg_factor(a, c) * cd_in(a, c)
                     for c in keys(MPSGE.netputs(MPSGE.production(a)))
                     if any(N -> N isa MPSGE.Input, MPSGE.netputs(a, c)); init = 0.0)

"Per composite: (origin, input per unit of output, price, duty factor) by origin, basic cost."
function _composite_costs(mm)
    M = mm.m
    out = Dict{Any,Tuple{Int,Vector{NTuple{4,Float64}},Float64}}()
    for id in eachindex(mm.arm_r)
        a, rb = M[:AC][id], mm.arm_r[id]
        o = cd_out(a, M[:PCARM][id])
        sp = NTuple{4,Float64}[]
        for i in eachindex(mm.d.sectors)
            c = _pdv(mm, i, rb)
            (c === nothing || isempty(MPSGE.netputs(a, c))) && continue
            push!(sp, (i, cd_in(a, c) / o, value(c), _leg_factor(a, c)))
        end
        out[M[:PCARM][id]] = (id, sp, sum(x[2] * x[3] for x in sp; init = 0.0))
    end
    return out
end

"Activity a's cost per unit of its level at basic prices: duties and taxes out, composites split."
_basic_cost(mm, a, cx) = sum((haskey(cx, c) ? cx[c][3] : value(c)) * cd_in(a, c)
                             for c in keys(MPSGE.netputs(MPSGE.production(a)))
                             if any(N -> N isa MPSGE.Input, MPSGE.netputs(a, c)); init = 0.0)

"Activity a's purchases by origin through region r's composites, buyer's prices at factor f."
function _composite_buys(mm, a, lv, r, cx, f = 1.0)
    # per origin: quantity, basic value, buyer's value, buyer's and basic unit prices
    q = Dict{Int,NTuple{5,Float64}}()
    for id in eachindex(mm.arm_r)
        c = mm.m[:PCARM][id]
        (mm.arm_r[id] == r && !isempty(MPSGE.netputs(a, c))) || continue
        x, G = cd_in(a, c) * lv, _leg_factor(a, c)
        # the composite's own inputs split what it delivers, so the origins carry its cost
        for (i, s, p, g) in cx[c][2]
            y, u = get(q, Int(i), (0.0, 0.0, 0.0, 0.0, 0.0)), p * g * G * f
            q[Int(i)] = (y[1] + x * s, y[2] + x * s * p, y[3] + x * s * u, u, p)
        end
    end
    return q
end

"A national activity's purchases by origin through every region's composites, summed."
function _national_buys(mm, a, lv, cx, f)
    q = Dict{Int,NTuple{5,Float64}}()
    for r in eachindex(mm.d.regions), (i, y) in _composite_buys(mm, a, lv, r, cx, f)
        z = get(q, i, (0.0, 0.0, 0.0, 0.0, 0.0))
        x, w = z[1] + y[1], z[3] + y[3]
        q[i] = (x, z[2] + y[2], w, x > 0 ? w / x : y[4], y[5])
    end
    return q
end

"The final frame's rows: each final user's purchase of each good, through composites by origin."
function _final_goods!(dc, t, cx)
    (; mm, M, d, Rg, fcell, pb, nb, sc, scn) = dc
    reg = mm.opts.public_agents === :regional
    for (u, A, P) in ((:investment, :IA, :PINV), (:government, :GA, :PG)),
        b in (reg ? eachindex(Rg) : (0,))
        a = reg ? M[A][Rg[b]] : M[A]
        v = u === :investment ? d.inv_r : d.gov_r
        lv = value(a)
        # the user's spending over its legs' cost: the take on its purchase, spread by value
        bq = getfield(reg ? pb : nb, u === :investment ? :i : :g)
        f = value(reg ? M[P][Rg[b]] : M[P]) * (reg ? bq[b] : bq) / _input_cost(a)
        cq = reg ? _composite_buys(mm, a, lv, b, cx, f) :
             national_composites(mm.opts, u) ? _national_buys(mm, a, lv, cx, f) :
             Dict{Int,NTuple{5,Float64}}()
        # a negative cell is the user's own supply, sold at the variety's price on its scale
        cell(i) = reg ? v[i, b] : sum(view(v, i, :))
        rel(i) = cell(i) < 0 ? -cell(i) * (reg ? sc[b] : scn[]) : 0.0
        for i in eachindex(d.sectors)
            c = _pdv(mm, i, reg ? b : d.region_of[i])
            y = get(cq, i, nothing)
            if y === nothing
                (c === nothing || cell(i) == 0) && continue
                bought = cell(i) > 0 && !isempty(MPSGE.netputs(a, c))
                bought || rel(i) > 0 || continue
                x, pp = bought ? (cd_in(a, c) * lv, value(c) * _leg_factor(a, c) * f) :
                        (0.0, value(c))
            else
                x, pp = y[1], y[4]
            end
            push!(fcell, (period = t, user = u, region = reg ? Rg[b] : "", sector = d.sectors[i],
                          purchase = x, price = value(c), purchaser_price = pp, release = rel(i)))
        end
        x, p, pp = _outside_leg(M, a, lv, f)
        # a national import leg netting below zero is sold outside the system
        xr = reg ? 0.0 : national_import_release(u === :investment ? d.m_i0 : d.m_g0) * scn[]
        x === nothing && xr > 0 && ((x, p, pp) = (0.0, value(M[:PFX]), value(M[:PFX])))
        x === nothing || push!(fcell, (period = t, user = u, region = reg ? Rg[b] : "",
                                       sector = OUTSIDE_GOOD, purchase = x, price = p,
                                       purchaser_price = pp, release = xr))
    end
    return
end

# the row of a final user's purchases from outside the system, by name
const OUTSIDE_GOOD = "outside the system"

"Activity a's purchase from outside the system, its price and buyer's price; nothing if none."
function _outside_leg(M, a, lv, f)
    fx = get(MPSGE.object_dict(M), :PFX, nothing)
    # a leg the build states at zero is none
    (fx === nothing || all(N -> !(N isa MPSGE.Input) || iszero(_num(MPSGE.base_quantity(N))),
                           MPSGE.netputs(a, fx))) && return nothing, 0.0, 0.0
    return cd_in(a, fx) * lv, value(fx), value(fx) * _leg_factor(a, fx) * f
end

"The household frame's rows without les: each good's purchase, through composites by origin."
function _household_goods!(dc, t, cx)
    (; mm, M, d, Rg, hcell, hhlev, hhcarb) = dc
    comp = consumption_composites(mm.opts)
    ix = mm.dsh.ix
    for (r, rg) in enumerate(Rg)
        a = M[:CA][rg]
        lv = value(a)
        # the household's spending over its legs' cost: the consumption tax, spread by value
        f = (_cbud(mm, rg) + hhlev(rg) + hhcarb(r)) / (_input_cost(a) * lv)
        cq = comp ? _composite_buys(mm, a, lv, r, cx, f) : nothing
        for i in eachindex(d.sectors)
            c = _pdv(mm, i, r)
            if comp
                y = get(cq, i, nothing)
                y === nothing && continue
                x, pp = y[1], y[4]
            else
                haskey(ix, (i, r)) || continue
                x, pp = cd_in(a, c) * lv, value(c) * _leg_factor(a, c) * f
            end
            p = value(c)
            push!(hcell, (period = t, sector = d.sectors[i], region = rg, consumption = x,
                          committed = 0.0, price = p, basic_price = p, purchaser_price = pp,
                          content = x, content_basic_price = p, content_purchaser_price = pp))
        end
        x, p, pp = _outside_leg(M, a, lv, f)
        x === nothing || push!(hcell, (period = t, sector = OUTSIDE_GOOD, region = rg,
                                       consumption = x, committed = 0.0, price = p,
                                       basic_price = p, purchaser_price = pp, content = x,
                                       content_basic_price = p, content_purchaser_price = pp))
    end
    return
end

"Sector output, price and emission rows."
function _sector_rows!(dc, pp)
    (; fuelled, fuelpass!, d, impc, fuelvq, ext, mm, rowdem, ccarb, nS, sect, S, cdcache, sc,
       scn, emc, dyn, freeon, freepr, freekg, freev) = dc
    (; sout, t, accts, flows) = pp
    cx = ext && (mm.opts.les || mm.dsh !== nothing) ? _composite_costs(mm) : nothing
    hg = ext && mm.opts.les ? _les_goods(dc, t, cx) : nothing
    ext && !mm.opts.les && mm.dsh !== nothing && _household_goods!(dc, t, cx)
    ext && mm.dsh !== nothing && _final_goods!(dc, t, cx)
    # reporting is CO2 only, so the residual is against d.co2 and not the priced basket
    fuelled && fuelpass!()
    sco2 = !fuelled ? d.co2 .* sout .* emc.(1:nS) :
        (d.co2 .- vec(sum(fuel_account(d, mm.opts), dims = 1)) .- impc) .* sout .* emc.(1:nS) .+
        fuelvq
    fpr = ext ? _footprint(mm, flows === nothing ? nothing : flows.Z; rowdem, ccarb,
                           cache = cdcache, fuelq = fuelled ? fuelvq : nothing, relsc = sc,
                           natsc = scn[]).fr : nothing
    gq = dyn.gas_accounts ? _gas_quantities(mm, dyn, t, sout, sco2) : nothing
    gn = dyn.gas_accounts ? _gas_names(d) : ()
    for j in 1:nS
        row = (period = t, sector = S[j], output = sout[j], price = pd_price(mm, j),
               co2 = sco2[j])
        accts === nothing ||
            (row = merge(row, NamedTuple{SECTOR_ACCOUNTS}(getindex.(accts.cols, j))))
        hg === nothing ||
            (row = merge(row, NamedTuple{LES_SECTOR_COLUMNS}(getindex.(hg.cols, j))))
        gq === nothing || (row = merge(row, NamedTuple{gn}(Tuple(gq[j, :]))))
        freeon && (row = merge(row, (permit_price = freepr(j), free_permits = freekg(j),
                                     free_value = freev(j))))
        dc.rescols === nothing || (row = merge(row, dc.rescols(j)))
        push!(sect, row)
    end
    return (; sco2, fpr, les_surplus = hg === nothing ? nothing : hg.sup, gq)
end

"Per sector, each gas but CO2 on output at its factors, then the basket in CO2e."
function _gas_quantities(mm, dyn, t, sout, sco2)
    d, ks = mm.d, _gas_cols(mm.d)
    rows, w = _gas_rows(d), _ghg_weights(mm.opts)
    m = mm.opts.emission_factors && t > 1 ? _emission_multipliers(mm, dyn, t).gas : nothing
    q(k, j) = rows[k][j] * sout[j] * (m === nothing ? 1.0 : m[j, k])
    return [c <= length(ks) ? q(ks[c], j) :
            sco2[j] + sum(w[k] * q(k, j) for k in 2:length(EMISSION_GASES))
            for j in eachindex(sout), c in 1:(length(ks) + 1)]
end

"Regional and skill rows, household lags and the per-region stock updates."
function _regional_rows!(dc, pp)
    (; evolve, K, Rg, d, mm, dyn, kinc, l0_r, payf0, ownw, resid, ctxval, hhcarb, Yinc,
       intrec, M, gu, sav_r, trf, chh, csav_r, csavr, prodtax, rationrent, carbnet, freeon,
       frent, booknet, carbbook, constax_hh, pubwedge, gw, gorig, iw, iorig, R, hhlev, invlev,
       lsh, payrev, kaprev, pb, bal, inc_t,
       fis_par, fis_pay, fis_kap, kaprate, fisfac, labstock, pub, debt, nfa, fcol, ext,
       cfcsh, taxrev, gdefval, netprop, nfa_nom, nfaint, reg, skill, pcons, wage_prev,
       ur_prev, wbill_prev, by_skill, wage_prev_s, wdef_prev, needgdpn, gdpn0,
       gdpn_prev, prop, fis_itr, fscope, yxs, prodgdp, cfcb, hhfuel, hhkg, govkg, hhtax,
       sc, ivol, popx, tariffrev, emh, glev, govlevr) = dc
    # the government's levy on its activity's CO2 is a product tax on its column
    gwl(x) = glev ? gw(x) + govlevr(x) : gw(x)
    (; corig, market, gact, iact, nact, xr, mr, sco2, t, fpr, vgdp, accts, gq) = pp
    agg_co2, agg_ev, agg_gdpr, agg_txnet = 0.0, 0.0, 0.0, 0.0
    agg_gas = gq === nothing ? nothing : zeros(size(gq, 2))
    Kprev = evolve ? copy(K) : K
    for (ri, r) in enumerate(Rg)
        J = sectors_in(d, ri)
        # the grandfathered value is profit, received where the capital income is
        kf = freeon ? kinc .+ frent.(1:R) : kinc
        Yr, emp, wbill = rule_income(mm, r, dyn; kinc = kf, l0r = l0_r,
                                     payf = payf0, own = ownw,
                                     ctax = resid ? ctxval(ri) : 0.0, bsc = sc[ri],
                                     kinks = dc.kinks)
        Yr += hhcarb(ri) / consumer_price(mm, r)   # a lump-sum rebate is rule income
        Yinc[r] = Yr
        ir = intrec(ri, consumer_price(mm, r))
        crl = (_cbud(mm, r) + hhcarb(ri)) / consumer_price(mm, r) / gu[ri]
        if prop
            # the owner household's saving, with the interest no agent pays but the stocks accrue
            pcr = consumer_price(mm, r)
            yxa = value(M[:YXN][r]) + pcr * (value(M[:YXR][r]) - yxs[ri])
            sraw = value(M[:RA][r]) - d.borrow0_r[ri] * sc[ri]
            sav_r[r] = (sraw + yxa) / pcr
            inc = (sraw + yxa + _cbud(mm, r) + hhcarb(ri) + _ftx(mm, r) + trf[ri] +
                   chh[ri]) / pcr
        else
            nu = d.nu_r[ri]
            # gross spending, transfer, levy leave the PFX account; the other outlay is the rule's
            sav_r[r] = Yr + d.wedge_r[ri] * sc[ri] + ir -
                       crl * (gu[ri] + nu / (1 - nu) * cons_spend_factor(d, ri)) -
                       (trf[ri] + chh[ri] + _ftx(mm, r)) / consumer_price(mm, r)
            csav_r[r] = csavr(ri) / consumer_price(mm, r)
        end
        defl = dyn.gdp_deflator == :cpi_index ? cpi_index(mm, r) :
               dyn.gdp_deflator == :output_price ? output_price(mm, r) :
               consumer_price(mm, r)
        # the ration rent is the household's scarcity rent, so factor cost keeps it
        rent = rationrent(J)
        # product taxes, the duty and fuel levy read once so the target product shares them
        tdu, thh = tariffrev((r,)), glev ? hhtax(ri) + govlevr(ri) : hhtax(ri)
        txo = prodtax(J) + rent + carbbook(J) + tdu
        # the capital income the accounts book: with the grandfathered value where booked net
        kbk = booknet ? kinc[ri] + frent(ri) : kinc[ri]
        # the buyer's product taxes sit in the spending columns, wherever the option credits them
        txc = txo + constax_hh((r,)) + thh + pubwedge(r)
        tx = dyn.tax_attribution == :consuming ? txc :
             txo + sum((constax_hh((Rg[x],)) + hhtax(x)) * corig[ri, x] + gwl(x) * gorig[ri, x] +
                       iw(x) * iorig[ri, x] for x in 1:R)
        # gross household spending, so regional consumption sums to the aggregate
        crgross = (_cbud(mm, r) + hhlev(r) + hhcarb(ri)) / consumer_price(mm, r)
        gdpr = prodgdp ? vgdp[ri] : dyn.gdp_side == :income ?
            (payf0[ri] * wbill + payrev(ri) + kbk + kaprev(ri) + (market ? tx : rent)) /
            defl :
            crgross + (pb.g[ri] * gact[ri] - pb.dg[ri] * sc[ri]) +
            (pb.i[ri] * iact[ri] - pb.di[ri] * sc[ri]) +
            (pb.n[ri] * nact[ri] - pb.dn[ri] * sc[ri]) +
            xr[ri] - mr[ri] - (market ? txc - tx : txc - rent) / defl
        # on the consumption base the levy fixes the quantity, so reporting follows it
        hhq = hhfuel ? hhkg(ri) + govkg(ri) :
              mm.opts.carbon_hh ? d.co2_hh[ri] * sc[ri] * emh(ri) :
              _per_base(d.co2_hh[ri] * crl, sum(d.cons0[:, ri]), "household CO2") * emh(ri)
        co2r = sum(sco2[j] for j in J; init = 0.0) + hhq
        evr = equivalent_variation(mm, r)
        mm.opts.welfare === :saving && (evr = _ev_saving(mm, r, ri, evr,
            sav_r[r] * pcr - _solved_value(mm.hh.dep[ri]) - _solved_value(mm.hh.ret[ri]) -
            _solved_value(mm.hh.zf[ri])))
        # at the benchmark population: heads are the index's and the movers the demand carries
        dyn.welfare_basis === :per_head && (evr = ev_per_head(mm, ri, evr,
            popx[ri] * (dyn.migration_demand === :scaled ? labstock(ri) : 1.0)))
        fisc = !bal ? 0.0 :
            inc_t ? trf[ri] / _floored(dc, Yinc[r] * consumer_price(mm, r), 1e-9,
                                       "reported_taxed_income", r) :
            fis_itr ? value(fscope == :regional ? M[:ITR][r] : M[:ITR]) :
            fis_par ? trf[ri] :
            fis_pay ? (tp = value(M[:PTX][r]); tp / (1 + tp)) :
            fis_kap ? (w = kaprate(ri); w / (1 + w)) : fisfac(r)
        hd = _labour_tiers(mm, r, d.emp0_skill)
        hr = _labour_tiers(mm, r, d.hours0_skill)
        row = (period = t, region = r, gdp = gdpr, income = prop ? inc : Yr + ir,
                    consumption = crgross,
                    savings = prop ? sav_r[r] : sav_r[r] - d.wedge_r[ri] * sc[ri] + csav_r[r],
                    employment = emp,
                    heads = sum(hd), hours = sum(hr),
                    wage = wage_index(mm, r),
                    rental = _pk(mm, r),
                    unemployment = unemployment_rate(mm, r;
                        passive = dyn.passive_unemployment),
                    mig_scale = labstock(ri), cpi = cpi_index(mm, r),
                    consumer_price = consumer_price(mm, r),
                    output_price = output_price(mm, r),
                    government = pub ? pb.g[ri] * gact[ri] - pb.dg[ri] * sc[ri] : 0.0,
                    investment = pub ? pb.i[ri] * iact[ri] - pb.di[ri] * sc[ri] : 0.0,
                    inventories = pub ? pb.n[ri] * nact[ri] - pb.dn[ri] * sc[ri] : 0.0,
                    exports = xr[ri], imports = mr[ri], co2 = co2r, ev = evr,
                    debt = pub ? debt[ri] : debt[1], nfa = nfa[ri])
        fcol === nothing || (row = merge(row, NamedTuple{(fcol,)}((fisc,))))
        if ext
            # at rental, a share of the gross return less any rent; at replacement, its own cost
            cfcv = cfcsh[ri] * (kinc[ri] + kaprev(ri))
            dc.rsplit === nothing ||
                (cfcv -= cfcsh[ri] * (1 + kaprate(ri)) * _rent_add(mm, J, dc.kapf0[ri], 0.0))
            ksc = value(M[:KSC][r])
            ndp = dyn.capital_consumption === :rental ? gdpr - cfcv / defl :
                  prodgdp ? gdpr - cfcb[ri] * ksc :
                  gdpr - cfcb[ri] * ksc * value(pub ? M[:PINV][r] : M[:PINV]) / defl
            row = merge(row, (tax_revenue = taxrev[pub ? ri : 1],
                              deficit = gdefval(pub ? ri : 1),
                              capital = mm.opts.capital_supply === :return ?
                                        ksc : K[r], net_product = ndp,
                              gni = gdpr + (booknet ? netprop(ri) + sum(ownw[ri, x] * frent(x)
                                    for x in 1:R) - frent(ri) : netprop(ri)) / defl +
                                    (nfa_nom ? nfaint[ri] / defl : nfaint[ri]),
                              co2_footprint = fpr[ri] + hhq,
                              investment_volume = pub ? value(M[:IA][r]) :
                                                  ivol === nothing ? value(M[:IA]) : ivol()[ri],
                              investment_price = value(pub ? M[:PINV][r] : M[:PINV]),
                              # each part of the lever at the price of what it buys
                              foreign_savings = iszero(lsh[ri]) ?
                                  hhlev(r) / consumer_price(mm, r) :
                                  hhlev(r) / consumer_price(mm, r) +
                                  invlev(r) / value(M[:PINV][r])))
            mm.nl[ri] === nothing || (row = merge(row, (net_lending = value(mm.nl[ri]),)))
            nfa_nom && (row = merge(row, (equity_flow = pp.eqn[ri],)))
        end
        accts === nothing ||
            (row = merge(row, (gdp_nominal = accts.gdpn[ri], household_energy = accts.hh[ri])))
        accts === nothing || mm.opts.capital_market !== :national || (row = merge(row,
            (capital_income_inflow_nominal = _kinc_inflow(mm, r, dc.kapf0[ri]),)))
        # the spending side's taxes netted as its volume nets them, at current prices
        accts === nothing || accts.exn === nothing || (row = merge(row,
            (gdp_nominal_expenditure = accts.exn[ri] - (market ? txc - tx : txc - rent),)))
        agg_txnet += market ? txc - tx : txc - rent
        if accts !== nothing && accts.spend !== nothing
            sp = accts.spend
            # the income side's labour term, its take-home bill and payroll tax, and the rest
            ra = (compensation_nominal = payf0[ri] * wbill + payrev(ri),
                  capital_income_nominal = kbk + kaprev(ri), consumption_nominal = sp.c[ri])
            pub && (ra = merge(ra, (government_nominal = sp.g[ri], investment_nominal = sp.i[ri],
                                    inventories_nominal = sp.n[ri], exports_nominal = sp.x[ri],
                                    imports_nominal = sp.m[ri])))
            row = merge(row, ra)
        end
        pp.les_surplus === nothing ||
            (row = merge(row, (supernumerary_income = pp.les_surplus[ri],)))
        (mm.opts.emission_factors || dyn.gas_accounts) &&
            (row = merge(row, (household_co2 = hhq,)))
        mm.opts.government_carbon === :outside &&
            (row = merge(row, (government_co2 = govkg(ri),)))
        if gq !== nothing
            # the household emits CO2 only, which the basket counts at one
            gr = vec(sum(gq[J, :]; dims = 1))
            gr[end] += hhq
            agg_gas .+= gr
            row = merge(row, NamedTuple{_gas_names(d)}(Tuple(gr)))
        end
        push!(reg, row)
        if mm.opts.skills
            wk, ssc = _skill_scales(mm, r)
            ls = _lscales(mm, r)
            uk = _urates(mm, r; passive = dyn.passive_unemployment)
            for (k, sk) in enumerate(d.skills)
                push!(skill, (period = t, region = r, skill = sk,
                              employment = wk[k] * ssc[k], heads = hd[k], hours = hr[k],
                              wage = value(M[:PLS][r, sk]), unemployment = uk[k],
                              labour_scale = ls[k]))
            end
        end
        agg_co2 += co2r
        agg_ev += evr
        agg_gdpr += gdpr
        pcons[r] = consumer_price(mm, r)
        wage_prev[r] = wage_index(mm, r)
        # the lagged benefit's rate, on the benefit's own weights
        _behavioural(mm, r) &&
            (ur_prev[r] = unemployment_rate(mm, r; field = _benefit_field(mm.opts)))
        wbill_prev[r] = wbill
            _labour_drift!(dc, pp, r, J)
        by_skill && (wage_prev_s[r] .= [value(M[:PLS][r, k]) for k in d.skills])
        wdef_prev[r] = wage_deflator(mm, r)
        if needgdpn
            gdpn = _gdpn_now(dc, ri)
            t == 1 && (gdpn0[ri] = gdpn)
            gdpn_prev[ri] = gdpn
        end
            _accumulate_capital!(dc, r, ri, J, t)
    end
    return (; agg_co2, agg_ev, agg_gdpr, Kprev, agg_gas, agg_txnet)
end

"Region ri's nominal GDP at the solved values, as the lagged GDP targets and shares read it."
function _gdpn_now(dc, ri)
    (; mm, Rg, d, M, payf0, kapf0, payrev, kaprev, prodtax, rationrent, carbnet, constax_hh,
       pubwedge, tariffrev, glev, hhtax, govlevr) = dc
    r, J = Rg[ri], sectors_in(d, ri)
    thh = glev ? hhtax(ri) + govlevr(ri) : hhtax(ri)
    # fixed definition: market-price nominal GDP under consuming attribution, levies last
    return payf0[ri] * _wage_emp(mm, r)[2] + payrev(ri) + _kinc(mm, r, kapf0[ri]) + kaprev(ri) +
           prodtax(J) + rationrent(J) + carbnet(J) +
           value(M[:PFX]) * constax_hh((r,)) + pubwedge(r) + tariffrev((r,)) + thh
end

"Drift of the sector labour shares on this period's sector wage gaps."
function _labour_drift!(dc, pp, r, J)
    (; partial, dyn, lscj, lprev, hs, fs, watch, d) = dc
    (; t) = pp
    if partial && t < dyn.n_periods
        watch.period == t || _watch_drivers!(watch, _drift_drivers(dc, t), t)
        # this period's sector wage against the transformation index drifts the share
        for j in J
            om = _sector_gap(dc, r, j)
            om === nothing && continue
            _watch_gain!(watch, j, om, t, hs[j], fs[j], d.region_of[j])
            lprev[j] = lscj[j]
            lscj[j] *= exp((om > 0 ? hs[j] : fs[j]) * om)
            _kink!(dc, hs[j] != fs[j] ? _side(om, 0.0) : nothing, "sign", "labour_gap",
                   d.sectors[j])
            _watch_gap!(watch, j, om, t, hs[j], fs[j])
        end
    end
end

"Sector j's wage against the labour transformation index of region r; nothing where it hires none."
function _sector_gap(dc, r, j)
    (; lks, mm, M, d, lb0) = dc
    om, wt = 0.0, 0.0
    for k in lks
        id = get(mm.lcj, (j, k), 0)
        id == 0 && continue
        wref = mm.opts.skills ? value(M[:PLS][r, d.skills[k]]) : value(M[:PL][r])
        om += lb0(j, k) * log(value(M[:PLJ][id]) / wref)
        wt += lb0(j, k)
    end
    return wt > 0 ? om / wt : nothing
end

"Every sector's gap in the solution in hand, into `v`; NaN where a sector hires none."
function _note_gaps!(dc, v)
    (; Rg, d) = dc
    for (ri, r) in enumerate(Rg), j in sectors_in(d, ri)
        g = _sector_gap(dc, r, j)
        v[j] = g === nothing ? NaN : g
    end
    return v
end

"Re-solve period t at last period's sector labour scales, note the gaps, restore the scales."
function _drift_probe!(dc, t)
    (; partial, dyn, lscj, lprev, watch, M, S, report) = dc
    watch.probed = 0
    partial && !report[] && 2 < t < dyn.n_periods && lscj != lprev || return
    P = [M[:LSCJ][s] for s in S]
    held = [p.value for p in P]
    foreach((p, s, l) -> set_value!(p, dyn.lref_sector(s, t) * l), P, S, lprev)
    solve!(M; cumulative_iteration_limit = SOLVE_ITERATION_LIMIT, nms = "yes")
    ok = termination_status(jump_model(M)) in (LOCALLY_SOLVED, OPTIMAL)
    ok && _note_gaps!(dc, watch.probe)
    foreach(set_value!, P, held)
    watch.probed = ok ? t : 0
    return
end

"Note the gaps of period t's first solve, against which the probe's are read."
function _drift_first!(dc, t, st)
    (; partial, watch) = dc
    partial && watch.probed == t || return
    st in (LOCALLY_SOLVED, OPTIMAL) ? _note_gaps!(dc, watch.first) : (watch.probed = 0)
    return
end

"The exogenous paths' values in period t: the drivers, and from period two the targets."
function _drift_drivers(dc, t)
    (; dyn, mm, Rg, tgt, NRGd) = dc
    v = _driver_values(dc, dyn, t)
    t > 1 || return v
    # the targets are no baseline's, so a marked run compares their own values
    more!(xs) = v isa _Departure ? (n = length(v.run); append!(v.run, xs);
                                    append!(v.base, fill(NaN, length(v.run) - n))) : append!(v, xs)
    tgt === :path && more!(Float64(dyn.ca_path(r, t)) for r in NRGd)
    dyn.debt_target === nothing ||
        more!(Float64(dyn.debt_target(a, t)) for a in (mm.opts.public_agents === :regional ? Rg :
                                                       [""]))
    return v
end

"Sector wage gaps a run's share drift has read, the drivers it read them under, and its candidates."
mutable struct _DriftWatch
    gap1::Vector{Float64}       # last period's gap, zero below the floor
    gap2::Vector{Float64}       # the gap the period before
    peak::Vector{Float64}       # largest |gap| of the swing under way
    # peak of the last finished swing of each sign: column 1 positive, 2 negative
    lastpeak::Matrix{Float64}
    drivers::Union{Vector{Float64},_Departure}   # the exogenous paths of the last period read
    period::Int                 # that period
    moved::Tuple{Bool,Bool}     # whether the paths moved into the period before it, and into it
    cand::Vector{Tuple{Int,Int,Float64,Symbol}}   # period, sector, size and kind of each candidate
    gmax::Float64               # largest |gap| the run has read
    probed::Int                 # the period the probe read, zero where it read none
    probe::Vector{Float64}      # the gaps under last period's labour scales
    first::Vector{Float64}      # the gaps of the period's first solve
    last::Vector{Float64}       # last period's gaps
    # log |gain| of each sector's last readings but one, NaN where unread or on spillover
    glog::Matrix{Float64}
    gsize::Matrix{Float64}      # the gaps those readings were taken on
    # per region, largest |gap| of the sectors the drift moves: row 1 this period, row 2 the last
    pmax::Matrix{Float64}
    pperiod::Vector{Int}        # the period being read in each region
end
_DriftWatch(n, R = 1) = _DriftWatch(zeros(n), zeros(n), zeros(n), zeros(n, 2), Float64[], 0,
                             (false, false), Tuple{Int,Int,Float64,Symbol}[], 0.0, 0,
                             fill(NaN, n), fill(NaN, n), zeros(n),
                             fill(NaN, DRIFT_GAIN_READINGS - 1, n),
                             zeros(DRIFT_GAIN_READINGS - 1, n), zeros(2, R), zeros(Int, R))

"Two values of a path that differ by no more than rounding."
_same(a, b) = isequal(a, b) ||
              isfinite(a) && isfinite(b) && abs(a - b) <= DRIFT_STEP_RTOL * max(abs(a), abs(b))

"Note the exogenous paths `v` of period t; where they moved, every sector's swings start afresh."
function _watch_drivers!(w::_DriftWatch, v, t)
    m = w.period > 0 && !(v isa _Departure ? _regime_same(v, w.drivers) :
                          length(v) == length(w.drivers) && all(_same.(v, w.drivers)))
    w.moved = (w.moved[2], m)
    w.drivers, w.period = v, t
    m && (fill!(w.peak, 0.0); fill!(w.lastpeak, 0.0))
    return
end

"Note sector j's gap and its candidate events: unslowed same-sign growth, or a widening swing."
function _watch_gap!(w::_DriftWatch, j, gap, t, hs, fs)
    moves(x) = (x > 0 ? hs : fs) > 0
    # a sector the drift never moves sets no floor
    (hs > 0 || fs > 0) && (w.gmax = max(w.gmax, abs(gap)))
    g = abs(gap) >= DRIFT_WARN_FLOOR ? Float64(gap) : 0.0
    a, g1, g2 = abs(g), w.gap1[j], w.gap2[j]
    # drop growth candidates whose gap has since fallen or turned
    filter!(c -> !(c[2] == j && c[4] === :growth && (sign(g) != sign(c[3]) || a < abs(c[3]))),
            w.cand)
    g != 0 && sign(g) == sign(g1) == sign(g2) && !any(w.moved) && moves(g) &&
        a - abs(g1) >= (1 - DRIFT_GROWTH_RTOL) * (abs(g1) - abs(g2)) && abs(g1) > abs(g2) &&
        push!(w.cand, (t, j, g, :growth))
    if g1 != 0 && sign(g) != sign(g1)
        k = g1 > 0 ? 1 : 2
        p, q = w.peak[j], w.lastpeak[j, k]
        # sized by the earlier, smaller swing
        p > q > 0 && moves(g1) && push!(w.cand, (t, j, q, :swing))
        w.lastpeak[j, k] = p
    end
    w.peak[j] = sign(g) == sign(g1) ? max(w.peak[j], a) : a
    w.gap2[j], w.gap1[j] = g1, g
    return
end

"Note j's gap and gain; candidate where the last DRIFT_GAIN_READINGS gains pass DRIFT_GAIN_TOL."
function _watch_gain!(w::_DriftWatch, j, gap, t, hs, fs, ri = 1)
    if w.pperiod[ri] != t
        w.pmax[2, ri], w.pmax[1, ri], w.pperiod[ri] = w.pmax[1, ri], 0.0, t
    end
    (hs > 0 || fs > 0) && (w.pmax[1, ri] = max(w.pmax[1, ri], abs(gap)))
    x = w.last[j]
    p = w.probed == t && abs(x) >= DRIFT_WARN_FLOOR && (x > 0 ? hs : fs) > 0 ?
        1 + (w.first[j] - w.probe[j]) / x : NaN
    big = abs(x) >= DRIFT_GAIN_SHARE * w.pmax[2, ri]
    v = big && isfinite(p) && p != 0 ? log(abs(p)) : NaN
    lg, sz = view(w.glog, :, j), view(w.gsize, :, j)
    # an unread or spillover reading (NaN) in the window leaves no candidate
    (v + sum(lg)) / DRIFT_GAIN_READINGS > log1p(DRIFT_GAIN_TOL) &&
        push!(w.cand, (t, j, min(abs(x), minimum(sz; init = Inf)), :gain))
    if !isempty(lg)
        lg[1:(end - 1)] .= lg[2:end]
        sz[1:(end - 1)] .= sz[2:end]
        lg[end], sz[end] = v, abs(x)
    end
    w.last[j] = gap
    return
end

"The candidate events that clear the floor set by the run's largest gap."
_drift_events(w::_DriftWatch) = filter(c -> abs(c[3]) >= DRIFT_WARN_SHARE * w.gmax, w.cand)

"Warn once where the run's share drift diverged, naming the run and counting its events."
function _drift_report(dc)
    (; partial, watch, role, report, S) = dc
    partial || return
    ev = _drift_events(watch)
    (isempty(ev) || report[]) && return
    report[] = true
    t, j = ev[1][1], ev[1][2]
    run = role === :twin ? "the steering twin" : role === :copy ? "a measurement copy" : "the run"
    @warn "the sector labour share drift of $run diverges: $(length(ev)) event(s) in \
        $(length(unique(c[2] for c in ev))) sector(s), the first in $(S[j]) at period $t; lower \
        hire_speed and fire_speed, or look for what feeds the shares back on the sector wages"
    return
end

"Report the drift of a run that stops early, and of its twin."
function _drift_stop(dc)
    _drift_report(dc)
    tw = dc.steer_twin[]
    tw === nothing || _drift_report(tw)
    return
end

"Regional and sector capital accumulation, and the replacement rule's lagged rate."
function _accumulate_capital!(dc, r, ri, J, t)
    (; dyn, depr, kload, kgrow, pub, M, K, krel, splitk, inv_ret, d, KJ, S, capk_cet,
       ivol, mm, sc, kcar) = dc
    if mm.opts.return_investment === :replacement
        lam = value(M[:IAD][r])
        set_value!(M[:IXL][r], (1 - lam) * value(M[:IXL][r]) +
                               lam * (value(M[:PK][r]) / value(M[:PINV][r]))^value(M[:IRE][r]))
    end
    # dividing by the implied growth holds KSC at 1 while IA = 1
    if dyn.capital_accum
        dp = _perreg(depr, ri)
        ld, gf = kload[ri], 1 + kgrow[ri]
        ia = pub ? value(M[:IA][r]) : ivol === nothing ? value(M[:IA]) : ivol()[ri]
        kr, kc = krel[ri] * sc[ri], kcar[ri]
        K[r] = ((1 - dp) * K[r] + ld * ia - kr) / gf * kc
        # no stock stops the run; the 1e-9 floors guard above
        K[r] > 0 || _exhausted(t + 1, "of $r", K[r])
        if splitk && !inv_ret
            # base shares reduce to the regional recursion sector by sector
            for j in J
                d.kd0[j] > 0 || continue
                KJ[j] = ((1 - dp) * KJ[j] + ld * ia - kr) / gf * kc
                KJ[j] > 0 || _exhausted(t + 1, "of $(S[j])", KJ[j])
                set_value!(M[:KSCJ][S[j]], KJ[j] / _floored(dc, K[r], 1e-9, "capital", r))
            end
        elseif splitk
            # replacement split across the region's sectors by relative rental
            kd = capital_cells(d, mm.opts)
            kdJ = max(sum(kd[J]), 1e-9)
            pinvv = pub ? value(M[:PINV][r]) : value(M[:PINV])
            rel = [value(M[capk_cet ? :PKJ : :PK][S[j]]) / pinvv for j in J]
            rbar = sum(rel[k] * kd[J[k]] for k in eachindex(J)) / kdJ
            ie = _perreg(dyn.inv_return_elast, ri)
            # all rentals on zero: past it by their least excess
            past = () -> _least([_zero_excess(M[capk_cet ? :PKJ : :PK][S[j]]) for j in J
                                 if kd[j] > 0])
            fr = _floored(dc, rbar, 1e-9, "mean_rental", r; past)
            w = [kd[J[k]] * (rel[k] / fr)^ie for k in eachindex(J)]
            tw = _floored(dc, sum(w), 1e-9, "rental_weights", r; past)
            for (k, j) in enumerate(J)
                d.kd0[j] > 0 || continue
                KJ[j] = ((1 - dp) * KJ[j] - kr +
                         ld * ia * w[k] / tw * kdJ / kd[j]) / gf * kc
                KJ[j] > 0 || _exhausted(t + 1, "of $(S[j])", KJ[j])
                set_value!(M[:KSCJ][S[j]], KJ[j] / _floored(dc, K[r], 1e-9, "capital", r))
            end
        end
    end
end

"Ownership shares of the new capital."
function _evolve_ownership!(dc, pp)
    (; evolve, R, Rg, K, depr, ownw, kgrow, M, kcar) = dc
    (; t, gate, fin, Kprev, addv, addl) = pp
    if evolve
        for x in 1:R
            rx = Rg[x]
            K[rx] > 0 || stop_run("period $t: the capital stock of $rx is $(K[rx]), so \
                ownership shares are undefined")
            gate[x] || continue
            s = [fin(ri, x) for ri in 1:R]
            col = addl === nothing ?
                  ((1 - _perreg(depr, x)) * Kprev[rx] .* ownw[:, x] .+ addv[x] .* s) ./
                  ((1 + kgrow[x]) * K[rx] / kcar[x]) :
                  ((1 - _perreg(depr, x)) * Kprev[rx] .* ownw[:, x] .+ (addv[x] - addl[x]) .* s .+
                   addl[x] .* (1:R .== x)) ./ ((1 + kgrow[x]) * K[rx] / kcar[x])
            # the lever's outflow booked as debt can take its host's stake past nothing
            o = addl === nothing ? nothing : findfirst(<(0), col)
            o === nothing || stop_run("period $t: under external financing = :debt the new \
                capital of $rx leaves $(Rg[o]) a share of $(round(col[o]; sigdigits = 4)) in it; \
                external financing = :equity or a smaller shock avoids it")
            abs(sum(col) - 1) < 1e-9 ||
                error("period $t: the ownership column of $rx sums to $(sum(col))")
            ownw[:, x] .= col
        end
        for r in 1:R, x in 1:R
            set_value!(M[:OWN][Rg[r], Rg[x]], ownw[r, x])
        end
    end
end

"Set capital, ownership, equity flow and the lagged rate to the held path's, or record them."
function _hold_capital!(dc, pp)
    (; capital_path, dyn, K, KJ, splitk, M, S, d, Rg, R, ownw, evolve, assets, mm) = dc
    rep = mm.opts.return_investment === :replacement
    (capital_path === nothing || !(dyn.capital_accum || rep)) && return
    length(capital_path) < pp.t && return push!(capital_path,
        (copy(K), copy(KJ), copy(ownw), pp.eqn === nothing ? nothing : copy(pp.eqn),
         rep ? [value(M[:IXL][r]) for r in Rg] : nothing))
    Kt, KJt, Wt, _, Xt = capital_path[pp.t]
    rep && foreach(((r, x),) -> set_value!(M[:IXL][r], x), zip(Rg, Xt))
    dyn.capital_accum || return
    merge!(K, Kt)
    KJ .= KJt
    if assets[] && evolve
        ownw .= Wt
        for r in 1:R, x in 1:R
            set_value!(M[:OWN][Rg[r], Rg[x]], ownw[r, x])
        end
    end
    splitk || return
    for (ri, r) in enumerate(Rg), j in sectors_in(d, ri)
        d.kd0[j] > 0 &&
            set_value!(M[:KSCJ][S[j]], KJ[j] / _floored(dc, K[r], 1e-9, "capital", r))
    end
    return
end

"Set the debt to the held path's for the period, or record it where the path ends."
function _hold_debt!(dc, pp)
    (; debt_path, debt) = dc
    debt_path === nothing && return
    length(debt_path) < pp.t && return push!(debt_path, copy(debt))
    debt .= debt_path[pp.t]
    return
end

"Benchmark saving, accumulated wealth and the financing weights."
function _roll_savings!(dc, pp)
    (; Rg, sav0_r, sav_r, dyn, wealth, savn_prev, pcons, d, csav_r, prop, sc) = dc
    (; t) = pp
    if t == 1
        for r in Rg
            sav0_r[r] = sav_r[r]
        end
    elseif any(!=(0), dyn.wealth_mpc)
        for (ri, r) in enumerate(Rg)
            wealth[r] += sav_r[r] - sav0_r[r] * sc[ri]
        end
    end
    for (ri, r) in enumerate(Rg)
        savn_prev[ri] = prop ? pcons[r] * sav_r[r] :
                        pcons[r] * (sav_r[r] - d.wedge_r[ri] * sc[ri] + csav_r[r])
    end
end

"Migration of the labour stocks into the next period."
function _migrate!(dc, pp)
    @boxed (; mig, dyn, Rg, l0k, n0k, pop, migi, mm, R, ew, eu, mur0, NSK, d, pop_s, M, by_skill,
              prodx) = dc
    (; t) = pp
    if mig && t < dyn.n_periods
        # rates demeaned over the pool alone, deflated by the wage curve's own index
        migfac(rates) = (f = 1 .+ rates .+ [dyn.mig_inflow(r, t + 1) for r in Rg];
            all(>(0), f) || stop_run("period $(t + 1): migration drives a labour stock \
                non-positive (min factor $(minimum(f))); the combined elasticities \
                are beyond the stable band"); f)
        # per head, or per efficiency unit of the wage rule; labour_index = :none sets it per head
        eff = [dyn.mig_wage_basis === :efficiency && dyn.labour_index === :productivity ?
               prodx[ri] : 1.0 for ri in 1:R]
        # the pool's persons where the move lands, so the moves sum to zero in persons
        hd = [Float64(dyn.lref(r, t + 1)) for r in Rg]
        if dyn.migration == :flow
            lw = [sum(n0k[ri]) * hd[ri] * pop[ri] for ri in migi]
            wrl = [wage_index(mm, Rg[ri]) / wage_deflator(mm, Rg[ri]) / eff[ri] for ri in migi]
            url = [unemployment_rate(mm, Rg[ri]) for ri in migi]
            rates = zeros(R)
            rates[migi] .= _mig_rates(ew[migi], eu[migi], dyn, lw, wrl, url, mur0[migi])
            pop .*= migfac(rates)
        else
            for k in 1:NSK
                all(ri -> l0k[ri][k] > 0, migi) || continue
                lw = [n0k[ri][k] * hd[ri] * dyn.lref_skill(Rg[ri], d.skills[k], t + 1) *
                      pop_s[ri, k] for ri in migi]
                wrl = [value(M[:PLS][Rg[ri], d.skills[k]]) / wage_deflator(mm, Rg[ri]) / eff[ri]
                       for ri in migi]
                url = by_skill ? [value(M[:URS][Rg[ri], d.skills[k]]) for ri in migi] :
                                 [value(M[:UR][Rg[ri]]) for ri in migi]
                rates = zeros(R)
                rates[migi] .= _mig_rates(ew[migi], eu[migi], dyn, lw, wrl, url, mm.u0[migi, k])
                pop_s[:, k] .*= migfac(rates)
            end
        end
    end
end

"The aggregate row of the period."
function _push_agg!(dc, pp)
    (; aggb, agg) = dc
    (; agg_gdp, agg_gdpr, t, agg_con, agg_gov, agg_inv, agg_nva, agg_exp, agg_imp, agg_co2,
       agg_ev, wgdp, agg_gas) = pp
    aggb === :regional && (agg_gdp = agg_gdpr)
    aggb === :world_chain && (agg_gdp = wgdp)
    row = (period = t, gdp = agg_gdp, consumption = agg_con,
           government = agg_gov, investment = agg_inv, inventories = agg_nva,
           exports = agg_exp, imports = agg_imp, co2 = agg_co2, ev = agg_ev)
    a = pp.accts === nothing ? nothing : pp.accts.aggn
    # the spending side's taxes netted as the regions net them, so it equals the product's sum
    a === nothing || (row = merge(row, NamedTuple{AGG_ACCOUNTS}((sum(pp.accts.gdpn),
        a.c + a.g + a.i + a.n + a.x - a.m - pp.agg_txnet, a.c, a.g, a.i, a.n, a.x, a.m))))
    agg_gas === nothing || (row = merge(row, NamedTuple{_gas_names(dc.mm.d)}(Tuple(agg_gas))))
    push!(agg, row)
end

"Wages and deflators of the period re-solved with its floors lifted where one binds, else nothing."
function _lifted_lags(dc, pp)
    (; M, mm, d, xs, lalpha, by_skill) = dc
    (; t, ps) = pp
    mm.opts.labour.floor_lag === :lifted && !all(iszero, lalpha) || return nothing
    cells = floored_cells(d, mm.opts)
    ur(r, k) = MPSGE.get_variable(k === nothing ? M[:UR][r] : M[:URS][r, k])
    any(value(ur(r, k)) <= f + FLOOR_BIND_ATOL for (r, k, f) in cells) || return nothing
    x, x0 = value.(xs), start_value.(xs)
    # both solves run at the fixed values the period was last solved at
    fx = [v for v in xs if is_fixed(v) && fix_value(v) != value(v)]
    fv = fix_value.(fx)
    foreach(v -> fix(v, value(v); force = true), fx)
    set_start_value.(xs, x)
    foreach(c -> set_lower_bound(ur(c[1], c[2]), UR_FLOOR), cells)
    st = _solve!(M, ps)
    if st ∉ (LOCALLY_SOLVED, OPTIMAL)
        set_start_value.(xs, x)
        st = _solve!(M, ps; nms = "no")
    end
    lags = nothing
    if st in (LOCALLY_SOLVED, OPTIMAL)
        lags = Dict(r => (wage_index(mm, r),
                          by_skill ? [value(M[:PLS][r, k]) for k in d.skills] : nothing,
                          wage_deflator(mm, r)) for r in d.regions if _behavioural(mm, r))
    else
        @warn "period $t: the period does not solve with its floors lifted ($st); its \
            realised wages are lagged"
    end
    foreach(c -> set_lower_bound(ur(c[1], c[2]), c[3]), cells)
    set_start_value.(xs, x)
    st = _solve!(M, ps)
    st in (LOCALLY_SOLVED, OPTIMAL) ||
        stop_run("period $t: the period does not solve again at its floors ($st)")
    dev = maximum(abs.(value.(xs) .- x) ./ max.(1.0, abs.(x)))
    dev <= FLOOR_RESTORE_RTOL ||
        stop_run("period $t: the period solves again at its floors $dev away from its solution")
    # the restored state is cleared on the cap again, as after the closure's other re-solves
    st = _ets_reclear!(dc, pp, st)
    st in (LOCALLY_SOLVED, OPTIMAL) ||
        stop_run("period $t: the period does not solve as its cap is cleared again ($st)")
    foreach((v, f) -> fix(v, f; force = true), fx, fv)
    set_start_value.(xs, x0)
    return lags
end

"Lag the lifted wages and deflators in place of the realised ones."
function _lift_lags!(dc, lags)
    lags === nothing && return
    (; by_skill, wage_prev, wage_prev_s, wdef_prev) = dc
    for (r, (w, ws, wd)) in lags
        wage_prev[r] = w
        by_skill && (wage_prev_s[r] .= ws)
        wdef_prev[r] = wd
    end
    return
end

"The frame of bounds and limits that bind: period, JuMP or limit name, `:lower` or `:upper`."
function _bound_frame()
    fr = DataFrame(period = Int[], variable = String[], bound = Symbol[])
    # each limit's and rate bound's slack, multiplier, and their difference at the flag's switch
    metadata!(fr, "slack", DataFrame(period = Int[], variable = String[], bound = Symbol[],
                                     slack = Float64[], multiplier = Float64[],
                                     switch = Float64[]); style = :note)
    return fr
end

"Each emission cap of the auxiliary clearing in force in period t: its price, the limit's name."
_ets_rows(dc, t) = !dc.etsaux || t == 1 ? [] :
    dc.seg.K == 0 ? (dc.dyn.ets_cap === nothing ? [] : [(dc.M[:ETSP], "cap:emissions")]) :
    dc.dyn.ets_segment_cap === nothing ? [] :
    [(dc.M[:ETSP][n], "cap:emissions[$n]") for n in dc.seg.names]

"Each cap the secant clears in period t: name, price, emissions, their slope in it, the cap."
function _secant_rows(dc, t)
    dc.ets && !dc.etsaux && t > 1 || return []
    if _scalar_on(dc)
        k = _k1(dc)
        return [(k == 0 ? "cap:emissions" : "cap:emissions[$(dc.seg.names[k])]", dc.etsp[],
                 dc.cemis(k), dc.etsslope[], _etscap(dc, t, k))]
    end
    dc.seg.K >= 2 && dc.dyn.ets_segment_cap !== nothing || return []
    return [("cap:emissions[$n]", dc.segp[k], dc.semis(k), dc.segjac[k, k], _segcap(dc, t, k))
            for (k, n) in enumerate(dc.seg.names)]
end

"The unemployment rates of the build, each an auxiliary paired with its wage-curve row."
_rate_vars(M) = [x for X in _objs(M, :UR, :URS) if X !== nothing
                  for x in MPSGE.extract_scalars(X)]

"Stop at period t's stock `who`, x of benchmark."
_exhausted(t, who, x) = stop_run("period $t: the capital stock $who is exhausted, $x of its \
    benchmark: depreciation and relocated investment outrun investment; raise investment or \
    lower the depreciation rate")

"Activities and prices within ZERO_NEAR of zero: name, level, excess on zero."
function _zero_rows(M)
    rows = Tuple{String,Float64,Float64}[]
    for X in [MPSGE.production_sectors(M); MPSGE.commodities(M)]
        v = MPSGE.get_variable(X)
        (is_fixed(v) || !has_lower_bound(v) || lower_bound(v) != 0) && continue
        x = value(v)
        x <= ZERO_NEAR || continue
        f = x <= BOUND_ATOL ? _zero_excess(X) : 0.0
        push!(rows, (JuMP.name(v), x, f))
    end
    return rows
end

"The least of xs, zero for none."
_least(xs) = isempty(xs) ? 0.0 : minimum(xs)

"An activity's or price's complementary row over its benchmark gross value."
_zero_excess(X) = value(MPSGE.constraint(X)) / _zero_gross(X)

"The rental prices the return to capital of regions rg averages."
function _rental_cells(mm, rg)
    o, M, d = mm.opts, mm.m, mm.d
    o.capital_market == :national && return [M[:PK]]
    o.capital_market == :sectoral || return [M[:PK][r] for r in rg]
    kc = capital_cells(d, o)
    return [M[:PK][d.sectors[j]] for r in rg for j in sectors_in(d, findfirst(==(r), d.regions))
            if kc[j] > 0]
end

"Benchmark gross value of an activity's outputs per unit of level, or of a good's supply."
_zero_gross(S::MPSGE.ScalarSector) =
    sum(_num(MPSGE.quantity(N)) for Ns in values(MPSGE.netputs(MPSGE.production(S)))
        for N in Ns if N isa MPSGE.Output; init = 0.0)
function _zero_gross(C::MPSGE.ScalarCommodity)
    M = MPSGE.model(C)
    out = sum(_num(MPSGE.quantity(N)) for S in MPSGE.production_sectors(M)
              for N in MPSGE.netputs(S, C) if N isa MPSGE.Output; init = 0.0)
    return out + sum(_num(MPSGE.endowment(H, C)) for H in MPSGE.consumers(M); init = 0.0)
end

"Each limit's multiplier, zero while the limit is slack, with the limit's row name."
_multipliers(dc) =
    [[MPSGE.get_variable(dc.M[:RATION][s]) => "cap:output[$s]" for s in dc.S if s in dc.capset];
     dc.etsaux && dc.seg.K == 0 ? [MPSGE.get_variable(dc.M[:ETSP]) => "cap:emissions"] : [];
     dc.etsaux ? [MPSGE.get_variable(dc.M[:ETSP][n]) => "cap:emissions[$n]"
                  for n in dc.seg.names] : []]

"Push period t's variables on a finite bound, within BOUND_ATOL scaled, and its binding limits."
function _record_bounds!(dc, t)
    (; onbound, kinks, M) = dc
    on(x, b) = isfinite(b) && abs(x - b) <= BOUND_ATOL * max(1.0, abs(b))
    mult = _multipliers(dc)
    skip = Set(first.(mult))
    for v in all_variables(jump_model(M))
        (is_fixed(v) || v in skip) && continue
        x = value(v)
        has_lower_bound(v) && on(x, lower_bound(v)) && push!(onbound, (t, JuMP.name(v), :lower))
        has_upper_bound(v) && on(x, upper_bound(v)) && push!(onbound, (t, JuMP.name(v), :upper))
    end
    # a multiplier off its zero bound is its limit binding, the quantity at its upper side
    for (v, n) in mult
        is_fixed(v) || on(value(v), lower_bound(v)) || push!(onbound, (t, n, :upper))
    end
    sl = metadata(onbound, "slack")
    for s in dc.S
        s in dc.capset && isfinite(dc.dyn.caps(s, t)) || continue
        push!(sl, (t, "cap:output[$s]", :upper, value(M[:XCAP][s]) - value(M[:Y][s]),
                   value(M[:RATION][s]), -BOUND_ATOL))
    end
    # an activity or price near zero: level, and its row's excess on zero
    for (n, x, f) in _zero_rows(M)
        push!(sl, (t, n, :lower, x, f, BOUND_ATOL))
    end
    # an emission cap's row, cap less emissions over the base it covers, and its permit price
    rs = _ets_row_factor(dc.mm.opts)
    for (x, n) in _ets_rows(dc, t)
        push!(sl, (t, n, :upper, value(MPSGE.constraint(x)) / rs, value(x), -BOUND_ATOL))
    end
    # a rate's distance to each bound, and its wage-curve row's excess there, the multiplier
    for x in _rate_vars(M)
        v = MPSGE.get_variable(x)
        is_fixed(v) && continue
        u, f = value(v), value(MPSGE.constraint(x))
        for (has, b, sd) in ((has_lower_bound, lower_bound, :lower),
                             (has_upper_bound, upper_bound, :upper))
            has(v) || continue
            o = sd === :lower ? 1.0 : -1.0
            push!(sl, (t, JuMP.name(v), sd, o * (u - b(v)), o * f,
                       BOUND_ATOL * max(1.0, abs(b(v)))))
        end
    end
    # the secant's price off its zero clamp, named as the auxiliary clearing's limit
    dc.ets && !dc.etsaux && dc.seg.K == 0 && dc.etsp[] != 0 &&
        push!(onbound, (t, "cap:emissions", :upper))
    for (k, n) in enumerate(dc.seg.names)
        dc.ets && !dc.etsaux && _segprice(dc, k) != 0 &&
            push!(onbound, (t, "cap:emissions[$n]", :upper))
    end
    # its row as the auxiliary's: cap less emissions, the price's cut in them at its slope
    for (n, p, e, s, c) in _secant_rows(dc, t)
        m = p == 0 ? 0.0 : p * abs(s) / c
        isfinite(m) && push!(sl, (t, n, :upper, (c - e) / c, m, 0.0))
    end
    if dc.nfa_reread
        # the rate in force, read again or replayed, on zero or the whole stock; (1/w)·w rounds
        f, q = dc.nfa_fit[], dc.nfa_root[]
        # each period's root before its clamp, which a replay carries
        rt = metadata(onbound, "nfa_root", nothing)
        rt === nothing && (rt = Float64[]; metadata!(onbound, "nfa_root", rt; style = :note))
        push!(rt, isnan(q) ? maximum(dc.nfamu) : q)
        for (ri, r) in enumerate(dc.Rg)
            x = dc.nfamu[ri]
            s = x <= 0 ? :lower : x >= prevfloat(1.0) ? :upper : nothing
            w = f === nothing ? 0.0 : f.w[ri] / maximum(f.w)
            # a region the rate does not weigh stays on zero
            v = w == 0 ? s : _nfa_side(s, isnan(q) ? maximum(dc.nfamu) : q, w)
            _kink!(kinks, v, "clip", "nfa_rate", r)
        end
    end
    return
end

"A region's rate side s, and its root's distance to zero or one: the root q on its weight w."
_nfa_side(s, q, w) = (v = q * w; _Side(s, v <= 1 - v ? :lower : :upper, min(v, 1 - v)))

"Push the limits the period applied outside the solve, through its record, and clear them."
function _record_kinks!(dc, t)
    (; onbound, kinks) = dc
    for n in sort!(collect(keys(kinks)))
        push!(onbound, (t, n, kinks[n]))
    end
    # each limit's distance in force, its own slack: no multiplier, the flag's switch at zero
    sl = metadata(onbound, "slack")
    for n in sort!(collect(keys(kinks.d)))
        b, x = kinks.d[n]
        push!(sl, (t, n, b, x, 0.0, 0.0))
    end
    empty!(kinks)
    return
end

"The limits a run met outside the solve, by name, and each one's side and signed distance."
struct _Kinks <: AbstractDict{String,Symbol}
    on::Dict{String,Symbol}
    d::Dict{String,Tuple{Symbol,Float64}}
end
_Kinks() = _Kinks(Dict{String,Symbol}(), Dict{String,Tuple{Symbol,Float64}}())
Base.length(k::_Kinks) = length(k.on)
Base.iterate(k::_Kinks, s...) = iterate(k.on, s...)
Base.get(k::_Kinks, n, x) = get(k.on, n, x)
Base.setindex!(k::_Kinks, v, n) = (k.on[n] = v; k)
Base.delete!(k::_Kinks, n) = (delete!(k.on, n); k)
Base.empty!(k::_Kinks) = (empty!(k.on); empty!(k.d); k)

"A limit's side beyond `[lo, hi]`, nothing inside, and its nearer bound and distance to it."
struct _Side
    side::Union{Symbol,Nothing}
    at::Symbol
    d::Float64
end

"A limit outside the solve is a row `kind:quantity[keys]`; kind floor, cap, clip, sign or steps."
function _kink!(kk::Union{Nothing,AbstractDict{String,Symbol}}, side, kind, q, keys...)
    kk === nothing && return
    n = isempty(keys) ? "$kind:$q" : "$kind:$q[$(join(keys, ","))]"
    kk isa _Kinks && (side isa _Side ? (kk.d[n] = (side.at, side.d)) : delete!(kk.d, n))
    s = side isa _Side ? side.side : side
    s === nothing ? delete!(kk, n) : (kk[n] = s)
    return
end
_kink!(dc::_Carrier, side, kind, q, keys...) = _kink!(dc.kinks, side, kind, q, keys...)

"The side of `[lo, hi]` that `x` lies beyond, and its distance over the bound's size, at least 1."
function _side(x, lo, hi = Inf)
    dl = isfinite(lo) ? (x - lo) / max(1.0, abs(lo)) : Inf
    dh = isfinite(hi) ? (hi - x) / max(1.0, abs(hi)) : Inf
    return _Side(x < lo ? :lower : x > hi ? :upper : nothing, dl <= dh ? :lower : :upper,
                 min(dl, dh))
end
function _floored(dc, x, lo, q, keys...; past = nothing)
    s = _side(x, lo)
    # x stopped at zero: past() measures beyond it
    past === nothing || s.side === nothing || (s = _Side(s.side, s.at, min(s.d, -past())))
    _kink!(dc, s, "floor", q, keys...)
    return max(x, lo)
end
_capped(dc, x, hi, q, keys...) = (_kink!(dc, _side(x, -Inf, hi), "cap", q, keys...); min(x, hi))
_taxed!(dc, r, y) = _floored(dc, y, 1e-9, "taxed_income", r)
