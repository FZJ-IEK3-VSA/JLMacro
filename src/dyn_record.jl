# run_dynamics, after a period: accounts, rows and the state carried forward.

"Aggregate expenditure accounts of the solved period."
function _aggregates(dc, pp)
    (; rowdem, M, fsav, hhcarb, mm, Rg, pub, R, IVR, pb, nb, g_base, i_base, n_base, d, dyn,
       g_net, i_net, n_net, keep_external, miv, S, natfx) = dc
    exports = sum(value(rowdem[s]) for s in S if haskey(rowdem, s); init = 0.0)
    creal = sum((_cbud(mm, r) + fsav(r) + hhcarb(ri)) / consumer_price(mm, r)
                for (ri, r) in enumerate(Rg))
    if pub
        gact = [value(M[:GA][r]) for r in Rg]
        iact = [value(M[:IA][r]) for r in Rg]
        nact = zeros(R)
        for ri in IVR
            nact[ri] = value(M[:NVA][Rg[ri]])
        end
        greal = sum(pb.g[ri] * gact[ri] - pb.dg[ri] for ri in 1:R)
        ireal = sum(pb.i[ri] * iact[ri] - pb.di[ri] for ri in 1:R)
        nreal = sum(pb.n[ri] * nact[ri] - pb.dn[ri] for ri in 1:R)
        gimp = sum(pb.mg[ri] * gact[ri] for ri in 1:R)
        iimp = sum(pb.mi[ri] * iact[ri] for ri in 1:R)
        nimp = sum(pb.mn[ri] * nact[ri] for ri in 1:R)
    else
        nva = nb.n > 0 ? value(M[:NVA]) : 0.0
        greal = g_base * value(M[:GA]) - nb.dg
        ireal = i_base * value(M[:IA]) - nb.di
        nreal = n_base * nva - nb.dn
        gimp, iimp, nimp = natfx !== nothing ?
            [haskey(natfx, k) ? sum(value, natfx[k]) : 0.0 for k in (:GA, :IA, :NVA)] :
            (sum(national_imports(d.m_g0)) * value(M[:GA]),
             sum(national_imports(d.m_i0)) * value(M[:IA]), sum(national_imports(d.m_n0)) * nva)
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
    (; mm, pb, miv, rowdem, keep_external, dyn, tb0, cpi0, nagent, gdef0, gdefval, debt, Rg) = dc
    (; t) = pp
    xr, mr, corig = trade_flows(mm, mm.arm_r, pb; miv = miv,
                                rowdem = keep_external ? rowdem : nothing,
                                destock_attribution = dyn.destock_attribution)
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
    (; mm, dyn, cpi0, nagent, gdef0, gdefval, debt, pub, d, Rg) = dc
    cpi = [cpi_index(mm, r) for r in Rg]
    # the benchmark deficit the debt nets, at this period's consumer prices under :real
    rp = debt_deviation_basis_of(mm.opts, dyn) === :real ? cpi ./ cpi0 : ones(length(Rg))
    ap = pub ? rp : [sum(d.c0_r .* rp) / sum(d.c0_r)]
    return [(dyn.debt_interest_incidence === :government ? 1.0 :
             1 + _perreg(dyn.debt_interest, i)) * debt[i] +
            gdefval(i) -
            (dyn.debt_accumulation === :deficit ? 0.0 : gdef0[i] * ap[i]) for i in 1:nagent]
end

"Production-side volume per region and for the world, fixed-base or chain-linked."
function _product!(dc, pp)
    (; prodgdp, chained, prodflows, prodprices, prodrates, prodval, bench, chain, R, Rg) = dc
    (; corig, t) = pp
    prodgdp || return (; vgdp = nothing, wgdp = nothing)
    fl = prodflows()
    t == 1 && (bench.c .= corig)
    vb = prodval(fl, bench.c, bench.P, bench.pm, bench.pfx)
    chained || return (; vgdp = vb, wgdp = nothing)
    if t == 1
        chain.g .= vb
        chain.wg[] = sum(vb)
    else
        # this period's quantities at last period's prices, rates and shares, over its value
        vl = prodval(fl, chain.c, chain.P, chain.pm, chain.pfx[], chain.tfd, chain.ty)
        chain.g .*= vl ./ chain.vn
        chain.wg[] *= sum(vl) / sum(chain.vn)
    end
    P, pm, pfx = prodprices()
    tfd, ty = prodrates()
    chain.P .= P
    chain.pm .= pm
    chain.pfx[] = pfx
    chain.tfd .= tfd
    chain.ty .= ty
    chain.c .= corig
    chain.vn .= prodval(fl, corig, P, pm, pfx, tfd, ty)
    bad = [Rg[ri] for ri in 1:R if !(chain.vn[ri] > 0)]
    isempty(bad) || error("period $t: the product of $(join(bad, ", ")) at its own prices \
        is not positive, so the next chain link is undefined; use gdp_index = :fixed_base")
    return (; vgdp = copy(chain.g), wgdp = chain.wg[])
end

"Trade aggregates, capital income, foreign assets and the inventory scale."
function _period_stocks!(dc, pp)
    (; dyn, mm, M, S, osc, nS, kinc, Rg, kapf0, evolve, nfa_nom, inv_regional, R, member,
       savn_prev, pool_of, npool, kload, pub, krel, ownw, nfa, tb0, nl0, eq0, nvsc, d, anchored,
       fs0, fs0set, ivol, capital_path, assets) = dc
    (; xr, mr, iact, t) = pp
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
             [member[ri] ? max(savn_prev[ri], 0.0) : 0.0 for ri in 1:R]
        fsum = [sum(fw[ri] for ri in 1:R if pool_of(ri) == p; init = 0.0) for p in 1:npool]
        fshare = [fsum[pool_of(ri)] > 0 ? fw[ri] / fsum[pool_of(ri)] : 0.0 for ri in 1:R]
        # a host whose stock adds nothing keeps its column, so its outlay is owned as before
        ia = pub ? iact : ivol === nothing ? fill(value(M[:IA]), R) : ivol()
        addv = [kload[x] * ia[x] - krel[x] for x in 1:R]
        gate = [evolve && addv[x] > 0 && fsum[pool_of(x)] > 0 for x in 1:R]
        # each pool's reference shares are those of its first period with positive saving
        for ri in 1:R
            p = pool_of(ri)
            fs0set[p] || fsum[p] <= 0 || (fs0[ri] = fshare[ri])
        end
        fs0set .|= fsum .> 0
        nw = anchored ? _anchored_shares(dc, fshare, addv, gate) : nothing
        fin(ri, x) = !gate[x] ? ownw[ri, x] : anchored ? nw[ri, x] :
            pool_of(ri) == pool_of(x) ? fshare[ri] : 0.0
    end
    if !nfa_nom
        t > 1 && (nfa .= (1 .+ dyn.nfa_interest) .* nfa .+ xr .- mr .- tb0)
    else
        nlv = [value(mm.nl[ri]) for ri in 1:R]
        ibv = [value(M[:IBUD][r]) * _iscale(mm, r) * _anc(mm) for r in Rg]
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
            nfa .= (paid ? 1.0 : 1 .+ dyn.nfa_interest) .* nfa .+ (nlv .- nl0) .- (eqn .- eq0)
        end
    end
    if dyn.inventory_rule === :output
        for k in eachindex(nvsc)
            Jk = pub ? sectors_in(d, k) : eachindex(S)
            nvsc[k] = sum(d.x0[j] * sout[j] for j in Jk) / max(sum(d.x0[Jk]), 1e-9)
        end
    end
    return (; agg_exp, agg_imp, market, sout, fin = evolve || nfa_nom ? fin : nothing,
              gate = evolve || nfa_nom ? gate : nothing, addv = evolve || nfa_nom ? addv : nothing,
              eqn = nfa_nom ? eqn : nothing)
end

"Shares of new capital that hold outside stakes and move inside ones by the change in financing."
function _anchored_shares(dc, fshare, addv, gate)
    (; R, Rg, M, pub, W0, kload, krel, fs0, kbase, pool_of, npool, inv_regional, member) = dc
    inside(o, x) = pool_of(o) == pool_of(x) && (inv_regional || member[o])
    n, beta, m = zeros(R, R), zeros(R, R), zeros(R)
    for x in 1:R
        gate[x] || continue
        F = sum(W0[o, x] for o in 1:R if !inside(o, x); init = 0.0)
        phi = F == 0 ? 0.0 : min(max((kload[x] - krel[x]) / addv[x], 0.0), 1 / F)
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

"Sector output, price and emission rows."
function _sector_rows!(dc, pp)
    (; fuelled, fuelpass!, d, impc, fuelvq, ext, mm, rowdem, ccarb, nS, sect, S, cdcache) = dc
    (; sout, t) = pp
    # reporting is CO2 only, so the residual is against d.co2 and not the priced basket
    fuelled && fuelpass!()
    sco2 = !fuelled ? d.co2 .* sout :
        (d.co2 .- vec(sum(d.qcarb, dims = 1)) .- impc) .* sout .+ fuelvq
    fpr = ext ? emissions_footprint(mm; rowdem, ccarb, cache = cdcache,
                                    fuelq = fuelled ? fuelvq : nothing).fr : nothing
    for j in 1:nS
        push!(sect, (period = t, sector = S[j], output = sout[j],
                     price = pd_price(mm, j), co2 = sco2[j]))
    end
    return (; sco2, fpr)
end

"Regional and skill rows, household lags and the per-region stock updates."
function _regional_rows!(dc, pp)
    (; evolve, K, Rg, d, mm, dyn, kinc, l0_r, payf0, ownw, resid, ctxval, hhcarb, Yinc,
       intrec, M, gu, sav_r, trf, chh, csav_r, csavr, prodtax, rationrent, carbtax,
       constax_hh, pubwedge, gw, gorig, iw, iorig, R, fsav, payrev, kaprev, pb, bal, inc_t,
       fis_par, fis_pay, fis_kap, kaprate, fisfac, labstock, pub, debt, nfa, fcol, ext,
       cfcsh, taxrev, gdefval, netprop, nfa_nom, nfaint, reg, skill, pcons, wage_prev,
       ur_prev, wbill_prev, by_skill, wage_prev_s, wdef_prev, needgdpn, gdpn0,
       gdpn_prev, prop, fis_itr, fscope, yxs, prodgdp, cfcb, hhfuel, hhkg, govkg, hhtax) = dc
    (; corig, market, gact, iact, nact, xr, mr, sco2, t, fpr, vgdp) = pp
    agg_co2, agg_ev, agg_gdpr = 0.0, 0.0, 0.0
    Kprev = evolve ? copy(K) : K
    for (ri, r) in enumerate(Rg)
        J = sectors_in(d, ri)
        Yr, emp, wbill = rule_income(mm, r, dyn; kinc = kinc, l0r = l0_r,
                                     payf = payf0, own = ownw,
                                     ctax = resid ? ctxval(ri) : 0.0)
        Yr += hhcarb(ri) / consumer_price(mm, r)   # a lump-sum rebate is rule income
        Yinc[r] = Yr
        ir = intrec(ri, consumer_price(mm, r))
        crl = (_cbud(mm, r) + hhcarb(ri)) / consumer_price(mm, r) / gu[ri]
        if prop
            # the owner household's saving, with the interest no agent pays but the stocks accrue
            pcr = consumer_price(mm, r)
            yxa = value(M[:YXN][r]) + pcr * (value(M[:YXR][r]) - yxs[ri])
            sraw = value(M[:RA][r]) - d.borrow0_r[ri]
            sav_r[r] = (sraw + yxa) / pcr
            inc = (sraw + yxa + _cbud(mm, r) + hhcarb(ri) + _ftx(mm, r) + trf[ri] +
                   chh[ri]) / pcr
        else
            nu = d.nu_r[ri]
            # gross spending, transfer and levy leave the PFX account; the other outlay is the rule's
            sav_r[r] = Yr + d.wedge_r[ri] + ir -
                       crl * (gu[ri] + nu / (1 - nu) * cons_spend_factor(d, ri)) -
                       (trf[ri] + chh[ri] + _ftx(mm, r)) / consumer_price(mm, r)
            csav_r[r] = csavr(ri) / consumer_price(mm, r)
        end
        defl = dyn.gdp_deflator == :cpi_index ? cpi_index(mm, r) :
               dyn.gdp_deflator == :output_price ? output_price(mm, r) :
               consumer_price(mm, r)
        # on the fuel base the household levy is a product tax inside its spending
        tx = prodtax(J) + rationrent(J) + carbtax(J) +
             (dyn.tax_attribution == :consuming ? constax_hh((r,)) + hhtax(ri) + pubwedge(r) :
              sum((constax_hh((Rg[x],)) + hhtax(x)) * corig[ri, x] + gw(x) * gorig[ri, x] +
                  iw(x) * iorig[ri, x] for x in 1:R))
        # gross household spending, so regional consumption sums to the aggregate
        crgross = (_cbud(mm, r) + fsav(r) + hhcarb(ri)) / consumer_price(mm, r)
        gdpr = prodgdp ? vgdp[ri] : dyn.gdp_side == :income ?
            (payf0[ri] * wbill + payrev(ri) + kinc[ri] + kaprev(ri) + (market ? tx : 0.0)) / defl :
            crgross + (pb.g[ri] * gact[ri] - pb.dg[ri]) +
            (pb.i[ri] * iact[ri] - pb.di[ri]) + (pb.n[ri] * nact[ri] - pb.dn[ri]) +
            xr[ri] - mr[ri] - (market ? 0.0 : tx / defl)
        # on the consumption base the levy fixes the quantity, so reporting follows it
        hhq = hhfuel ? hhkg(ri) + govkg(ri) : mm.opts.carbon_hh ? d.co2_hh[ri] :
              d.co2_hh[ri] * crl / max(sum(d.cons0[:, ri]), 1e-9)
        co2r = sum(sco2[j] for j in J; init = 0.0) + hhq
        evr = equivalent_variation(mm, r)
        mm.opts.welfare === :saving && (evr = _ev_saving(mm, r, ri, evr,
            sav_r[r] * pcr - _solved_value(mm.hh.dep[ri]) - _solved_value(mm.hh.ret[ri]) -
            _solved_value(mm.hh.zf[ri])))
        fisc = !bal ? 0.0 :
            inc_t ? trf[ri] / max(Yinc[r] * consumer_price(mm, r), 1e-9) :
            fis_itr ? value(fscope == :regional ? M[:ITR][r] : M[:ITR]) :
            fis_par ? trf[ri] :
            fis_pay ? (tp = value(M[:PTX][r]); tp / (1 + tp)) :
            fis_kap ? (w = kaprate(ri); w / (1 + w)) : fisfac(r)
        hd = _labour_tiers(mm, r, d.emp0_skill)
        hr = _labour_tiers(mm, r, d.hours0_skill)
        row = (period = t, region = r, gdp = gdpr, income = prop ? inc : Yr + ir,
                    consumption = crgross,
                    savings = prop ? sav_r[r] : sav_r[r] - d.wedge_r[ri] + csav_r[r],
                    employment = emp,
                    heads = sum(hd), hours = sum(hr),
                    wage = wage_index(mm, r),
                    rental = _pk(mm, r),
                    unemployment = unemployment_rate(mm, r;
                        passive = dyn.passive_unemployment),
                    mig_scale = labstock(ri), cpi = cpi_index(mm, r),
                    consumer_price = consumer_price(mm, r),
                    output_price = output_price(mm, r),
                    government = pub ? pb.g[ri] * gact[ri] - pb.dg[ri] : 0.0,
                    investment = pub ? pb.i[ri] * iact[ri] - pb.di[ri] : 0.0,
                    inventories = pub ? pb.n[ri] * nact[ri] - pb.dn[ri] : 0.0,
                    exports = xr[ri], imports = mr[ri], co2 = co2r, ev = evr,
                    debt = pub ? debt[ri] : debt[1], nfa = nfa[ri])
        fcol === nothing || (row = merge(row, NamedTuple{(fcol,)}((fisc,))))
        if ext
            # at rental, a share of the gross return; at replacement, the stock's own cost
            cfcv = cfcsh[ri] * (kinc[ri] + kaprev(ri))
            ksc = value(M[:KSC][r])
            ndp = dyn.capital_consumption === :rental ? gdpr - cfcv / defl :
                  prodgdp ? gdpr - cfcb[ri] * ksc :
                  gdpr - cfcb[ri] * ksc * value(pub ? M[:PINV][r] : M[:PINV]) / defl
            row = merge(row, (tax_revenue = taxrev[pub ? ri : 1],
                              deficit = gdefval(pub ? ri : 1),
                              capital = mm.opts.capital_supply === :return ?
                                        ksc : K[r], net_product = ndp,
                              gni = gdpr + netprop(ri) / defl +
                                    (nfa_nom ? nfaint[ri] / defl : nfaint[ri]),
                              co2_footprint = fpr[ri] + hhq))
        end
        push!(reg, row)
        if mm.opts.skills
            wk, sc = _skill_scales(mm, r)
            ls = _lscales(mm, r)
            uk = _urates(mm, r; passive = dyn.passive_unemployment)
            for (k, sk) in enumerate(d.skills)
                push!(skill, (period = t, region = r, skill = sk,
                              employment = wk[k] * sc[k], heads = hd[k], hours = hr[k],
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
            # fixed definition, so no target moves with the reporting axes
            gdpn = payf0[ri] * wbill + payrev(ri) + kinc[ri] + kaprev(ri) +
                   prodtax(J) + rationrent(J) + carbtax(J) +
                   value(M[:PFX]) * constax_hh((r,)) + pubwedge(r)
            t == 1 && (gdpn0[ri] = gdpn)
            gdpn_prev[ri] = gdpn
        end
            _accumulate_capital!(dc, r, ri, J)
    end
    return (; agg_co2, agg_ev, agg_gdpr, Kprev)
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
    tgt === :path && append!(v, (Float64(dyn.ca_path(r, t)) for r in NRGd))
    dyn.debt_target === nothing ||
        append!(v, (Float64(dyn.debt_target(a, t))
                    for a in (mm.opts.public_agents === :regional ? Rg : [""])))
    return v
end

"Sector wage gaps a run's share drift has read, the drivers it read them under, and its candidates."
mutable struct _DriftWatch
    gap1::Vector{Float64}       # last period's gap, zero below the floor
    gap2::Vector{Float64}       # the gap the period before
    peak::Vector{Float64}       # largest |gap| of the swing under way
    # peak of the last finished swing of each sign: column 1 positive, 2 negative
    lastpeak::Matrix{Float64}
    drivers::Vector{Float64}    # the exogenous paths of the last period read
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
    m = w.period > 0 && !(length(v) == length(w.drivers) && all(_same.(v, w.drivers)))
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
        $(length(unique(c[2] for c in ev))) sector(s), the first in $(S[j]) at period $t, where \
        a sector wage gap grows without slowing or swings wider than its last swing while the \
        drivers are still, or where the drift, solved again each period on last period's \
        shares, multiplies a gap by more than one a period on average over \
        $DRIFT_GAIN_READINGS periods; lower hire_speed and fire_speed, or look for what feeds \
        the shares back on the sector wages"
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
function _accumulate_capital!(dc, r, ri, J)
    (; dyn, depr, kload, kgrow, pub, M, K, krel, splitk, inv_ret, d, KJ, S, capk_cet,
       ivol, mm) = dc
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
        K[r] = ((1 - dp) * K[r] + ld * ia - krel[ri]) / gf
        if splitk && !inv_ret
            # base shares reduce to the regional recursion sector by sector
            for j in J
                d.kd0[j] > 0 || continue
                KJ[j] = ((1 - dp) * KJ[j] + ld * ia - krel[ri]) / gf
                set_value!(M[:KSCJ][S[j]], KJ[j] / max(K[r], 1e-9))
            end
        elseif splitk
            # replacement split across the region's sectors by relative rental
            kdJ = max(sum(d.kd0[J]), 1e-9)
            pinvv = pub ? value(M[:PINV][r]) : value(M[:PINV])
            rel = [value(M[capk_cet ? :PKJ : :PK][S[j]]) / pinvv for j in J]
            rbar = sum(rel[k] * d.kd0[J[k]] for k in eachindex(J)) / kdJ
            ie = _perreg(dyn.inv_return_elast, ri)
            w = [d.kd0[J[k]] * (rel[k] / max(rbar, 1e-9))^ie
                 for k in eachindex(J)]
            tw = max(sum(w), 1e-9)
            for (k, j) in enumerate(J)
                d.kd0[j] > 0 || continue
                KJ[j] = ((1 - dp) * KJ[j] - krel[ri] +
                         ld * ia * w[k] / tw * kdJ / d.kd0[j]) / gf
                set_value!(M[:KSCJ][S[j]], KJ[j] / max(K[r], 1e-9))
            end
        end
    end
end

"Ownership shares of the new capital."
function _evolve_ownership!(dc, pp)
    (; evolve, R, Rg, K, depr, ownw, kgrow, M) = dc
    (; t, gate, fin, Kprev, addv) = pp
    if evolve
        for x in 1:R
            rx = Rg[x]
            K[rx] > 0 || error("period $t: the capital stock of $rx is $(K[rx]), so \
                ownership shares are undefined")
            gate[x] || continue
            s = [fin(ri, x) for ri in 1:R]
            col = ((1 - _perreg(depr, x)) * Kprev[rx] .* ownw[:, x] .+ addv[x] .* s) ./
                  ((1 + kgrow[x]) * K[rx])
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
        d.kd0[j] > 0 && set_value!(M[:KSCJ][S[j]], KJ[j] / max(K[r], 1e-9))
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
    (; Rg, sav0_r, sav_r, dyn, wealth, savn_prev, pcons, d, csav_r, prop) = dc
    (; t) = pp
    if t == 1
        for r in Rg
            sav0_r[r] = sav_r[r]
        end
    elseif any(!=(0), dyn.wealth_mpc)
        for r in Rg
            wealth[r] += sav_r[r] - sav0_r[r]
        end
    end
    for (ri, r) in enumerate(Rg)
        savn_prev[ri] = prop ? pcons[r] * sav_r[r] :
                        pcons[r] * (sav_r[r] - d.wedge_r[ri] + csav_r[r])
    end
end

"Migration of the labour stocks into the next period."
function _migrate!(dc, pp)
    (; mig, dyn, Rg, l0k, n0k, pop, migi, mm, R, ew, eu, mur0, NSK, d, pop_s, M, by_skill) = dc
    (; t) = pp
    if mig && t < dyn.n_periods
        # rates demeaned over the pool alone, deflated by the wage curve's own index
        migfac(rates) = (f = 1 .+ rates .+ [dyn.mig_inflow(r, t + 1) for r in Rg];
            all(>(0), f) || error("period $(t + 1): migration drives a labour stock \
                non-positive (min factor $(minimum(f))); the combined elasticities \
                are beyond the stable band"); f)
        if dyn.migration == :flow
            lw = [sum(n0k[ri]) * pop[ri] for ri in migi]
            wrl = [wage_index(mm, Rg[ri]) / wage_deflator(mm, Rg[ri]) for ri in migi]
            url = [unemployment_rate(mm, Rg[ri]) for ri in migi]
            rates = zeros(R)
            rates[migi] .= _mig_rates(ew[migi], eu[migi], dyn, lw, wrl, url, mur0[migi])
            pop .*= migfac(rates)
        else
            for k in 1:NSK
                all(ri -> l0k[ri][k] > 0, migi) || continue
                lw = [n0k[ri][k] * pop_s[ri, k] for ri in migi]
                wrl = [value(M[:PLS][Rg[ri], d.skills[k]]) / wage_deflator(mm, Rg[ri])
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
       agg_ev, wgdp) = pp
    aggb === :regional && (agg_gdp = agg_gdpr)
    aggb === :world_chain && (agg_gdp = wgdp)
    push!(agg, (period = t, gdp = agg_gdp, consumption = agg_con,
                government = agg_gov, investment = agg_inv, inventories = agg_nva,
                exports = agg_exp, imports = agg_imp, co2 = agg_co2, ev = agg_ev))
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
        error("period $t: the period does not solve again at its floors ($st)")
    dev = maximum(abs.(value.(xs) .- x) ./ max.(1.0, abs.(x)))
    dev <= FLOOR_RESTORE_RTOL ||
        error("period $t: the period solves again at its floors $dev away from its solution")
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
