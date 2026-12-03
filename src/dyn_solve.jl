# run_dynamics, within a period: drivers, updates, solves and clearing loops.

"The rule's target and its habit term; `carry` marks where the signal form spends the stock."
function _rule_target(dc, ri, r, t, pc, carry)
    (; d, dyn, Cpre, Yinc, wealth, tyb, tyd, inc_t, itr, fis_par, trf, intrec, chh, nfaspend,
       spend_signal, int_signal) = dc
    sp = nfaspend(ri, pc)
    ir = intrec(ri, pc)
    spill = (fis_par && !inc_t ? -trf[ri] / pc : 0.0) + (int_signal ? ir : 0.0) - chh[ri] / pc
    spend_signal && carry && (spill += sp)
    return muellbauer(d, dyn, r, t, Cpre[r], Yinc[r], wealth[r]; ty0 = tyb[ri],
                      extra_ty = inc_t ? itr[ri] : 0.0, tyd, extra_spill = spill,
                      spend = spend_signal ? 0.0 : sp, interest = int_signal ? 0.0 : ir)
end

"Parameters of period t set from last period's state and the rules."
@noinline function _period_update!(ctx, t)
    (; mm, dyn, pb, nb, setcons!, pool_savings, pool_of, gov_scale, carbsplit, paysplit,
       kapsplit, ftxsplit, gdefvar, grule, nvsc, fiscb, dint, ancsplit, realised, realg, ftxsc,
       gspd, gspdvar, dutyrec, dsteer) = ctx
    d, M = mm.d, mm.m
        ctx.debtfb && _steer!(ctx)
        ctx.debtint .= dyn.debt_interest .* ctx.debt
        ctx.nfaint .= dyn.nfa_interest .* ctx.nfa
        for (ri, r) in enumerate(ctx.Rg)
            set_value!(M[:DINT][r], dint(ri))
        end
        mm.opts.nfa_interest_incidence === :paid && _pay_nfa!(ctx)
        if !ctx.bal
            # lagged receipts at this period's rates; before the loop rewrites LSC/LSCS
            ctx.carbant .= carbsplit.(1:ctx.nagent)
            ctx.payant .= paysplit.(1:ctx.nagent)
            ctx.kapant .= kapsplit.(1:ctx.nagent)
        end
        for (ri, r) in enumerate(ctx.Rg)
            set_value!(M[:LSC][r], dyn.lref(r, t) * (1 - dyn.delta(r, t)) *
                                   (dyn.migration == :flow ? ctx.pop[ri] : 1.0))
            for (ki, k) in enumerate(d.skills)
                if mm.opts.skills
                    set_value!(M[:LSCS][r, k], dyn.lref_skill(r, k, t) *
                        (dyn.migration == :by_skill ? ctx.pop_s[ri, ki] : 1.0))
                else
                    dyn.lref_skill(r, k, t) == 1.0 ||
                        refuse("lref_skill drives a per-skill endowment scale, which \
                            skills = false does not build; set skills = true")
                end
            end
            if _behavioural(mm, r)
                if ctx.by_skill
                    for (ki, k) in enumerate(d.skills)
                        a, g = ctx.lalpha[ri, ki], ctx.lgamma[ri, ki]
                        set_value!(M[:WINT][r, k], dyn.wint(r, k, t) *
                                   ctx.wage_prev_s[r][ki]^a * ctx.wdef_prev[r]^(-a * g))
                    end
                else
                    v = dyn.wint(r, d.skills[1], t)
                    all(dyn.wint(r, k, t) == v for k in d.skills) ||
                        refuse("wint varies across the tiers of $r, whose regional wage curve \
                            has one intercept; set skills = true and labour_slack = :by_skill")
                    a, g = ctx.lalpha[ri, 1], ctx.lgamma[ri, 1]
                    set_value!(M[:WINT][r], v * ctx.wage_prev[r]^a * ctx.wdef_prev[r]^(-a * g))
                end
            else
                all(dyn.wint(r, k, t) == 1.0 for k in d.skills) ||
                    refuse("wint scales the wage intercept of $r, which behavioural_regions \
                        leaves without a wage curve")
            end
            # the transfer is the current rate on lagged rule income, less the benefit
            ben = benefit_outlay(fiscb.brule, fiscb.bshr[ri], fiscb.payf0[ri],
                                 ctx.l0_r[ri], ctx.wbill_prev[r], ctx.ur_prev[r])
            if ctx.prop
                _hh_update!(ctx, t, ri, r, ben)
            else
                tax = _income_tax_rate(d, dyn, ri, fiscb.tyb[ri]; fiscb.tyd) *
                      (ctx.Yinc[r] + d.wedge_r[ri]) * ctx.pcons[r]
                _rule_ftx!(ctx, ri, r, tax, ben)
            end
            _set_wedge!(mm, dyn, ri, fiscb.tyb[ri], ctx.inc_t ? ctx.itr[ri] : 0.0; fiscb.tyd)
            if !ctx.prop
                ctx.Cpre[r] = ctx.C[r]
                Ct, ctx.C[r] = _rule_target(ctx, ri, r, t, ctx.pcons[r], true)
                setcons!(ri, Ct, ctx.C[r], ctx.pcons[r], t)
            end
            mm.opts.les && set_value!(M[:CSHK][r], 1 - dyn.epsilon(r, t))
            dyn.capital_accum && set_value!(M[:KSC][r], ctx.K[r])
            # written every period, since a measurement copy resets the path mid-run
            mm.opts.capital_supply === :return && set_value!(M[:RET][r],
                dyn.return_path === nothing ? 1.0 : dyn.return_path(r, t))
        end
        fill!(ctx.inv_scale, 1.0)
        if dyn.investment_closure == :returns
            # the rental over replacement cost is one at the benchmark, so this replicates
            for p in 1:ctx.npool
                rs = [ri for ri in 1:ctx.R if pool_of(ri) == p]
                wgt = ctx.pub ? pb.i[rs] : fill(1.0, length(rs))
                ror = sum(wgt[k] * _pk(mm, ctx.Rg[ri]) /
                          value(ctx.pub ? M[:PINV][ctx.Rg[ri]] : M[:PINV])
                          for (k, ri) in enumerate(rs)) / max(sum(wgt), 1e-9)
                ie = _region_vec(dyn.inv_return_elast, ctx.R)[rs]
                el = allequal(ie) ? first(ie) :
                     sum(wgt[k] * ie[k] for k in eachindex(rs)) / max(sum(wgt), 1e-9)
                ctx.inv_scale[p] = max(ror, 1e-9)^el
            end
        elseif dyn.investment_closure == :keynesian
            for p in 1:ctx.npool
                # a pool without positive benchmark saving has no base, so the scale stays at one
                ctx.pool_live[p] || continue
                w = _perreg(dyn.investment_savings_ema, p)
                raw = pool_savings(p)
                ctx.savings_ema[p] = w * raw + (1 - w) * ctx.savings_ema[p]
                target = max(ctx.savings_ema[p] / ctx.base_savings[p], 0.0)
                sc = ctx.inv_scale_prev[p] +
                     _perreg(dyn.investment_adj_speed, p) * (target - ctx.inv_scale_prev[p])
                sc = max(sc, 0.0)
                gc = _perreg(dyn.investment_scale_growth_cap, p)
                if gc !== nothing && ctx.inv_scale_prev[p] > 0
                    sc = min(sc, ctx.inv_scale_prev[p] * (1 + gc))
                end
                ctx.inv_scale_prev[p] = sc
                ctx.inv_scale[p] = sc
            end
        end
        if ctx.inv_ret && ctx.pub
            # last period's rental over replacement cost steers the pool's shares
            ror = [_pk(mm, ctx.Rg[ri]) / value(M[:PINV][ctx.Rg[ri]]) for ri in 1:ctx.R]
            rbar = sum(ror[ri] * pb.i[ri] for ri in 1:ctx.R) / sum(pb.i)
            wts = pb.i .* (ror ./ rbar) .^ dyn.inv_return_elast
            ctx.af .= wts .* (sum(pb.i) / sum(wts))
        end
        # the transfer is now this period's; a solved one is anticipated on last period's base
        ctx.bal || (ctx.ftxant .= ctx.ftxaux ?
            [ftxsplit(i, x -> ctx.ftxa[findfirst(==(x), ctx.Rg)]) for i in 1:ctx.nagent] :
            [ftxsplit(i, x -> value(M[:FTX][x])) for i in 1:ctx.nagent])
        if ctx.pub
            for ri in 1:ctx.R
                ctx.gdef_rule[ri] = _govfund(dyn, ctx.pg_lag[ri], pb.g[ri], pb.dg[ri],
                                             gov_scale(ri), ctx.relg_lag[ri])
                ibq = _invbase(dyn, true, ctx.af[ri], pb.di[ri], ctx.inv_scale[pool_of(ri)])
                _check_ibud(_ibcheckq(dyn, ibq, pb.di[ri]), t, ctx.Rg[ri], ctx.inv_ret)
                set_value!(M[:IBUD][ctx.Rg[ri]],
                           _fund(dyn, ctx.pinv_lag[ri] / ctx.pfx_prev[], ibq, pb.di[ri],
                                 ctx.reli_lag[ri]))
            end
            for ri in ctx.IVR
                set_value!(M[:NBUD][ctx.Rg[ri]],
                           _nbfund(dyn, ctx.pnv_lag[ri] / ctx.pfx_prev[], pb.n[ri] * nvsc[ri],
                                   pb.dn[ri], ctx.reln_lag[ri]))
            end
        else
            ctx.gdef_rule[1] = _govfund(dyn, ctx.pg_lag[1], nb.g, nb.dg, gov_scale(1),
                                        ctx.relg_lag[1])
            ibq = _invbase(dyn, false, nb.i, nb.di, ctx.inv_scale[1])
            _check_ibud(_ibcheckq(dyn, ibq, nb.di), t, "the national investor")
            set_value!(M[:IBUD], _fund(dyn, ctx.pinv_lag[1], ibq, nb.di, ctx.reli_lag[1]))
            nb.n > 0 && set_value!(M[:NBUD],
                                   _nbfund(dyn, ctx.pnv_lag[1], nb.n * nvsc[1], nb.dn,
                                           ctx.reln_lag[1]))
        end
        if dyn.block_shares === :lagged
            for ((sym, bl), pbk) in zip(ctx.blkbase, ctx.blkp_lag)
                pbar = sum(pbk[k] * bl[k][4] for k in eachindex(bl)) / sum(b[4] for b in bl)
                for (k, b) in enumerate(bl)
                    set_value!(M[:ALPHA][string(sym), b[1]], pbk[k] / pbar)
                end
            end
        end
        if ctx.bal
            if ctx.pub
                for ri in 1:ctx.R
                    set_value!(M[:GSC][ctx.Rg[ri]],
                               _govtarget(dyn, pb.g[ri], pb.dg[ri], gov_scale(ri)))
                    dyn.gdef_path === nothing ||
                        set_value!(M[:GDEF][ctx.Rg[ri]], dyn.gdef_path(ctx.Rg[ri], t))
                    if dyn.debt_target !== nothing
                        gb = pb.gdef[ri] - pb.dg[ri]
                        steer = _perreg(dyn.debt_target_speed, ri) * (ctx.debt[ri] -
                            dyn.debt_target(ctx.Rg[ri], t) * ctx.gdpn_prev[ri])
                        ancsplit ? (set_value!(grule(ri), gb);
                                    set_value!(M[:GDEF][ctx.Rg[ri]], -steer)) :
                                   set_value!(M[:GDEF][ctx.Rg[ri]], gb - steer)
                    end
                end
            else
                set_value!(M[:GSC], _govtarget(dyn, nb.g, nb.dg, gov_scale(1)))
                dyn.gdef_path === nothing ||
                    set_value!(M[:GDEF], dyn.gdef_path("", t))
                if dyn.debt_target !== nothing
                    steer = _perreg(dyn.debt_target_speed, 1) *
                        (ctx.debt[1] - dyn.debt_target("", t) * sum(ctx.gdpn_prev))
                    ancsplit ? (set_value!(grule(1), d.govdef0); set_value!(M[:GDEF], -steer)) :
                               set_value!(M[:GDEF], d.govdef0 - steer)
                end
            end
        elseif realised
            for i in 1:ctx.nagent
                set_value!(grule(i), ctx.gdef_rule[i])
                set_value!(ctx.pub ? M[:GSTEER][ctx.Rg[i]] : M[:GSTEER], dsteer(i))
            end
        elseif realg
            for i in 1:ctx.nagent
                g = ctx.pub ? pb.g[i] : nb.g
                gs = ctx.debtfb ? _real_steered(ctx, i, t) :
                     _govtarget(dyn, g, ctx.pub ? pb.dg[i] : nb.dg, gov_scale(i))
                set_value!(ctx.pub ? M[:GSC][ctx.Rg[i]] : M[:GSC], gs)
            end
        else
            # the scaled rule carries the transfer its receipts carry, so the netting is exact
            if ancsplit
                ftxsc .= !ctx.ftxaux ? ctx.ftxant :
                    !ctx.prop ? [ftxsplit(i, x -> value(M[:FTXL][x])) for i in 1:ctx.nagent] :
                    mm.hh.benpar ? [-ftxsplit(i, x -> value(M[:BEN][x])) for i in 1:ctx.nagent] :
                    zeros(ctx.nagent)
            end
            for i in 1:ctx.nagent
                cp = dyn.debt_interest_incidence === :government ? ctx.debtint[i] : 0.0
                ant = ctx.taxrev[i] - ctx.carbprev[i] - ctx.payprev[i] -
                      ctx.kapprev[i] - ctx.ftxprev[i] + ctx.carbant[i] +
                      ctx.payant[i] + ctx.kapant[i] + ctx.ftxant[i]
                ancsplit ? (set_value!(grule(i), ctx.gdef_rule[i] - ftxsc[i]);
                            set_value!(gdefvar(i), cp - ant + ftxsc[i] - dsteer(i))) :
                           set_value!(gdefvar(i), ctx.gdef_rule[i] + cp - ant - dsteer(i))
            end
        end
        gspd && foreach(i -> set_value!(gspdvar(i), dutyrec[i]), 1:ctx.nagent)
        if ctx.tgt == :path
            for rr in ctx.NRGd
                set_value!(M[:CATGT][rr], dyn.ca_path(rr, t))
            end
        elseif ctx.tgt == :gdp_share
            for (ri, rr) in enumerate(ctx.Rg)
                rr in ctx.NRGd &&
                    set_value!(M[:CATGT][rr],
                               ctx.ca0d[ri] * (ctx.gdpn_prev[ri] / ctx.pfx_prev[]) / ctx.gdpn0[ri])
            end
        end
        for s in ctx.capset
            set_value!(M[:XCAP][s], min(dyn.caps(s, t), 10.0))
        end
        for (j, s) in enumerate(ctx.S)
            for (nm, f, what) in ((:PHIL, dyn.phil, "labour"), (:PHIK, dyn.phik, "capital"),
                                  (:PHIM, dyn.phim, "intermediate"))
                v = f(s, t)
                v > 0 || refuse("period $t: the $what productivity of $s is $v; the \
                    coefficient divides by it")
                set_value!(M[nm][s], v)
            end
            if mm.opts.skills
                for k in d.skills
                    v = dyn.phils(s, k, t)
                    v > 0 || refuse("period $t: the $k labour productivity of $s is $v; the \
                        coefficient divides by it")
                    set_value!(M[:PHILS][s, k], v)
                end
            else
                all(dyn.phils(s, k, t) == 1.0 for k in d.skills) ||
                    refuse("phils drives per-tier labour productivity, which \
                        skills = false does not build")
            end
            if ctx.lab_cet
                lsj = dyn.lref_sector(s, t) * ctx.lscj[j]
                lsj > 0 || refuse("period $t: the sector labour scale of $s is $lsj; a \
                    non-positive scale degenerates the CET share while Y still demands it")
                set_value!(M[:LSCJ][s], lsj)
            else
                dyn.lref_sector(s, t) == 1.0 ||
                    refuse("lref_sector drives per-sector labour varieties, which \
                        labour_mobility = :perfect does not build; set \
                        labour_mobility = :cet")
            end
            ctx.cellprod || dyn.phic(s, s, t) == 1.0 ||
                refuse("phic drives per-cell productivity, which \
                    cell_productivity = false does not build")
            if ctx.keep_external
                set_value!(M[:PWM][s], dyn.pwm(s, t))
            else
                dyn.pwm(s, t) == 1.0 ||
                    refuse("pwm drives the world import price on the external \
                        account, which the closed :mrio table drops")
            end
        end
        if ctx.cellprod
            for ((i, j), k) in mm.phic
                set_value!(M[:PHIC][k], dyn.phic(ctx.S[i], ctx.S[j], t))
            end
        end
        if ctx.keep_external
            for r in ctx.Rg
                set_value!(M[:XDS][r], dyn.export_demand(r, t))
            end
        else
            all(dyn.export_demand(r, t) == 1.0 for r in ctx.Rg) ||
                refuse("export_demand scales the ROW account, which the closed \
                    :mrio table drops")
        end
        ctx.active && _check_anchor!(ctx, t)
    return nothing
end

"Exogenous tax, carbon, border-duty, permit-cap and exchange-price drivers of period t."
function _drive_policy!(dc, pp)
    (; dyn, mm, M, Rg, carb, S, cbout, d, fuelled, ets, hhlevy, chh, has_cbam, etsaux, cbase,
       hhfuel) = dc
    (; t) = pp
    pf, fx = t > 1 ? dyn.pfx(t) : 1.0, MPSGE.get_variable(M[:PFX])
    pf > 0 || refuse("period $t: the price of foreign exchange is $pf; it must be positive")
    fix_value(fx) == pf ||
        fix(M[:PFX], pf; update_internal_start_values = !(start_value(fx) ≈ pf))
    if dyn.tariff !== nothing
        for k in keys(mm.opts.tariff)
            set_value!(M[:TARIFF][k], dyn.tariff(k[1], k[2], t))
        end
    end
    if dyn.import_duty !== nothing
        for sn in keys(mm.opts.import_duty)
            set_value!(M[:MDUTY][sn], dyn.import_duty(sn, t))
        end
    end
    if dyn.payroll_tax !== nothing
        for r in Rg
            v = dyn.payroll_tax(r, t)
            0 <= v < 1 || refuse("period $t: payroll_tax rate $v for $r outside [0, 1)")
            set_value!(M[:PTX][r], v / (1 - v))
        end
    end
    if dyn.capital_tax !== nothing
        for r in Rg
            v = dyn.capital_tax(r, t)
            0 <= v < 1 || refuse("period $t: capital_tax rate $v for $r outside [0, 1)")
            set_value!(M[:TKX][r], v / (1 - v))
        end
    end
    if carb
        for (j, s) in enumerate(S)
            set_value!(M[:CTAX][s], dyn.carbon_price(s, t) * cbout[j] / d.x0[j])
            fuelled && set_value!(M[:CFUEL][s], dyn.carbon_price(s, t))
        end
    else
        for s in S
            dyn.carbon_price(s, t) == 0 ||
                refuse(ets ? "carbon_price sets CTAX directly, which the ETS prices \
                    from its cap; drive ets_cap instead" :
                    "carbon_price sets CTAX, which carbon = :none does not build; \
                    set carbon = :tax")
        end
    end
    if hhlevy && carb
        for (ri, r) in enumerate(Rg)
            if hhfuel
                set_value!(M[:CHHP][r], dyn.carbon_price_hh(r, t))
            else
                chh[ri] = dyn.carbon_price_hh(r, t) * d.co2_hh[ri]
                set_value!(M[:CHH][r], chh[ri])
            end
        end
    else
        for r in Rg
            dyn.carbon_price_hh(r, t) == 0 ||
                refuse(!mm.opts.carbon_hh ? "carbon_price_hh prices household direct \
                    emissions, which carbon_hh = false does not build" :
                    ets ? "the ETS permit price levies household emissions inside \
                    the cap; drive ets_cap instead" :
                    "carbon_revenue = :household rebates the household levy to its \
                    payer, a wash on the consumption base and not built on the fuel base; \
                    set carbon_revenue = :government")
        end
    end
    if has_cbam && !ets
        set_value!(M[:CBAMP], dyn.cbam_price(t))
    elseif dyn.cbam_price(t) != 0
        refuse(has_cbam ? "the ETS permit price drives the border duty; drive \
            ets_cap instead" : "cbam_price drives the border-duty cells, which \
            cbam_regions = [] does not build")
    end
    if etsaux
        dyn.ets_cap === nothing ||
            set_value!(M[:ETSCAP], t > 1 ? dyn.ets_cap(t) : 10 * max(sum(cbase), 1.0))
        _lift_ets!(M)                  # a slack period stamps the permit on its bound
    end
end

"The period's first guess at its steer, θ times last period's stock through the return."
function _steer!(ctx)
    (; steer, steer_th, steer_q, debt) = ctx
    steer .= steer_th .* debt
    q = steer_q[]
    q === nothing || (steer .= q * steer)
    return
end

"The real closure's activity target of agent i at the steer `x`."
function _real_target(dc, i, x)
    (; pub, pb, nb, dyn, gov_scale, pg_lag) = dc
    g = pub ? pb.g[i] : nb.g
    return _govtarget(dyn, g, pub ? pb.dg[i] : nb.dg, gov_scale(i)) - x / (pg_lag[i] * g)
end

"The real closure's activity target of agent i less its steer, refused where not positive."
function _real_steered(dc, i, t)
    (; dyn, pub, Rg) = dc
    gs = _real_target(dc, i, dc.steer[i])
    gs > 0 || error("period $t: the debt feedback at debt_feedback_speed = \
        $(_perreg(dyn.debt_feedback_speed, i)) takes real government spending of \
        $(pub ? Rg[i] : "the national government") to $gs; lower debt_feedback_speed")
    return gs
end

"Write the steer `s` into the parameter that carries it; false, unwritten, where inadmissible."
function _set_steer!(dc, s)
    (; steer, realised, realg, nagent, pub, M, Rg, gdefvar) = dc
    realg && any(_real_target(dc, i, s[i]) <= 0 for i in 1:nagent) && return false
    ds = s .- steer
    steer .= s
    for i in 1:nagent
        if realised
            set_value!(pub ? M[:GSTEER][Rg[i]] : M[:GSTEER], steer[i])
        elseif realg
            set_value!(pub ? M[:GSC][Rg[i]] : M[:GSC], _real_target(dc, i, steer[i]))
        else
            set_value!(gdefvar(i), value(gdefvar(i)) - ds[i])
        end
    end
    return true
end

"The period solved again at the steer `s` from the starts `x0`; nothing where `s` is inadmissible."
function _steer_solve!(dc, pp, s, x0; displace = false)
    (; M, etsp) = dc
    _set_steer!(dc, s) || return nothing
    set_start_value.(all_variables(jump_model(M)), x0)
    displace && _displace_starts!(M)
    st = _solve!(M, pp.ps)
    st, etsp[] = _clear_ets!(dc, pp, st, etsp[]; held = true)
    st = _fiscal_steps!(dc, pp, st)
    st = _flow_scale!(dc, pp, st)
    return _current_budgets!(dc, pp, st; displace)
end

"The rule's flows divided again by the solved anchor scale until its budgets settle."
function _flow_scale!(dc, pp, st)
    (; cbsplit, cbcol, current_idx, cbrule, cbflow, M, Rg, R, d, dyn, stamp!) = dc
    (; t, ps) = pp
    cbsplit && !cbcol && !current_idx && t > 1 && _solved(st) || return st
    prev = Inf
    for _ in 1:BUDGET_MAX_ITER
        a = value(M[:ANC])
        tg = [cbrule[ri] + cbflow[ri] / a for ri in 1:R]
        dev = maximum(abs(tg[ri] - value(M[:CBUD][Rg[ri]])) /
                      max(value(M[:CBUD][Rg[ri]]), d.c0_r[ri]) for ri in 1:R)
        dev < dyn.current_rtol && return st
        dev < prev || break
        prev = dev
        foreach(ri -> set_value!(M[:CBUD][Rg[ri]], tg[ri]), 1:R)
        stamp!()
        st = _solve!(M, ps)
        _solved(st) || return st
    end
    @warn "period $t: the rule's flows out of the stocks did not settle on the anchor scale"
    return st
end

_solved(st) = st in (LOCALLY_SOLVED, OPTIMAL)

"Broyden steps on the period's steer against the twin, the best iterate kept."
function _steer_steps!(dc, pp, st, tw)
    (; steer, steer_th, steer_q, steer_tol, debt, stamp!, M, nagent) = dc
    (; t, ps) = pp
    gap() = _debt_next(dc) .- _debt_next(tw) .+ steer_th .* debt
    r(g) = maximum(abs.(g) ./ steer_tol)
    xs = all_variables(jump_model(M))
    here() = (stamp!(); start_value.(xs))
    s, g = copy(steer), gap()
    x, rk = here(), r(g)
    best = (; s, x, r = rk, g)
    r0, lo, J, k, since, rep, starts = rk, Inf, -inv(steer_q[]), 0, 0, false, Any[]
    # Broyden meets an affine map's root in 2n steps (Gay 1979), so 2n that fail to lower it end
    while best.r > 0 && (best.r > 1 ? since < 2 * nagent : since == 0)
        push!(starts, x)
        ds = -(J \ g)
        st1 = nothing
        while all(isfinite, ds)
            st1 = _steer_solve!(dc, pp, s .+ ds, x)
            st1 !== nothing && _solved(st1) && break
            # a failed or inadmissible step is halved while it can still move the gap
            ds = ds ./ 2
            maximum(abs.(J * ds) ./ steer_tol) > 1 || (st1 = nothing; break)
        end
        if st1 === nothing || !_solved(st1)
            since = 1
            break
        end
        g1 = gap()
        # a gap the step leaves unchanged is the solves' floor, and no slope follows from it
        rep = g1 == g
        rep || (J = J .+ ((g1 .- g .- J * ds) * ds') ./ dot(ds, ds))
        s, g, st, x, rk = s .+ ds, g1, st1, here(), r(g1)
        k += 1
        lo = min(lo, rk)
        since = rk < best.r || rep && g1 == best.g ? 0 : since + 1
        since == 0 && (best = (; s, x, r = rk, g))
        rep && break
    end
    if since > 0 && best.r <= 1
        st = _steer_solve!(dc, pp, best.s, best.x)
        rk = r(gap())
    end
    nu = NaN
    if best.r > 1 || _solved(st) && rk > 1
        # the gap's largest change solved again at the best steer from each step's own start
        nu, ys = -Inf, filter(y -> y !== best.x, starts)
        for y in (isempty(ys) ? Any[nothing] : ys)
            sn = y === nothing ? _steer_solve!(dc, pp, best.s, best.x; displace = true) :
                 _steer_solve!(dc, pp, best.s, y)
            sn !== nothing && _solved(sn) && (nu = max(nu, r(gap() .- best.g)))
        end
        isfinite(nu) || (nu = NaN; @warn "period $t: no solve at the debt steer's best \
            iterate from another start reads the period's noise")
        st = _steer_solve!(dc, pp, best.s, best.x)
        rk = r(gap())
        k >= 2 * nagent && isfinite(nu) && lo - r0 > nu && r0 > 1 + nu && refuse("period $t: \
            every step of the debt steer raises its gap from $r0 of its tolerance by more than \
            the period's noise of $nu, the least to $lo, so its steps do not contract; set \
            debt_steer_offset = :none")
        rep ? @warn("period $t: the debt steer's gap is $rk of its tolerance after $k steps, \
                  the last leaving it unchanged, so the solves cannot resolve it; its noise $nu") :
              rk <= 1 + nu || @warn "period $t: the debt steer's gap is $rk of its tolerance \
                  after $k steps, its noise $nu"
    end
    ps.steer_steps, ps.steer_gap, ps.steer_noise = k, rk, nu
    return st
end

"First solve, with a warm start from the unanticipated system and a continuation on failure."
function _solve_period!(dc, pp)
    (; M, bal, carbant, carbprev, payant, payprev, kapant, kapprev, ftxant, ftxprev, nagent,
       gdefvar, gdef_rule, govint, taxrev, stamp!, ancsplit, gsolve, ftxsc, mm, dyn, pars,
       dsteer) = dc
    (; ps, t) = pp
    # nest cost starts follow the productivity reference prices
    mm.opts.productivity_form === :augmenting && _cost_starts!(M)
    _drift_probe!(dc, t)
    st = _solve!(M, ps)
    _drift_first!(dc, t, st)
    cont = st ∉ (LOCALLY_SOLVED, OPTIMAL) && t > 1 && dyn.solve_continuation === :parameters
    if cont
        st = _solve!(M, ps; nms = "no")
        set_attribute(jump_model(M), "nms", "yes")
        cont = st ∉ (LOCALLY_SOLVED, OPTIMAL)
    end
    tgt = cont ? value.(pars) : Float64[]
    jump = carbant != carbprev || payant != payprev || kapant != kapprev || ftxant != ftxprev
    if st ∉ (LOCALLY_SOLVED, OPTIMAL) && t > 1 && !bal && gsolve && jump
        # a solved deficit starts from the one the anticipated closure would set
        for i in 1:nagent
            ant = taxrev[i] - carbprev[i] - payprev[i] - kapprev[i] -
                  ftxprev[i] + carbant[i] + payant[i] + kapant[i] + ftxant[i]
            set_start_value(MPSGE.get_variable(gdefvar(i)),
                            gdef_rule[i] + govint(i) - ant - dsteer(i))
        end
        st = _solve!(M, ps)
    elseif st ∉ (LOCALLY_SOLVED, OPTIMAL) && t > 1 && !bal && jump
        # a receipts jump can strand PATH cold; warmstart from the unanticipated system
        for i in 1:nagent
            set_value!(gdefvar(i), (ancsplit ? govint(i) - taxrev[i] + ftxsc[i] :
                                    gdef_rule[i] + govint(i) - taxrev[i]) - dsteer(i))
        end
        if _solve!(M, ps) in (LOCALLY_SOLVED, OPTIMAL)
            stamp!()
            for i in 1:nagent
                ant = taxrev[i] - carbprev[i] - payprev[i] - kapprev[i] -
                      ftxprev[i] + carbant[i] + payant[i] + kapant[i] + ftxant[i]
                set_value!(gdefvar(i), (ancsplit ? govint(i) - ant + ftxsc[i] :
                                        gdef_rule[i] + govint(i) - ant) - dsteer(i))
            end
            st = _solve!(M, ps)
        end
    end
    cont && st ∉ (LOCALLY_SOLVED, OPTIMAL) && (st = _continue!(dc, pp, tgt))
    return st
end

"Step every moved parameter from the last solved period to its target, from that solution."
function _continue!(dc, pp, tgt)
    (; M, mm, dyn, pars, xs, snap, stamp!) = dc
    (; ps, t) = pp
    x0 = start_value.(xs)
    st = termination_status(jump_model(M))
    reached = 0.0
    for k in CONTINUATION_STEPS
        set_start_value.(xs, snap.x)
        for j in 1:k
            for (i, p) in enumerate(pars)
                snap.p[i] == tgt[i] ||
                    set_value!(p, j == k ? tgt[i] : snap.p[i] + (tgt[i] - snap.p[i]) * j / k)
            end
            mm.opts.productivity_form === :augmenting && _cost_starts!(M)
            st = _solve!(M, ps)
            st in (LOCALLY_SOLVED, OPTIMAL) || break
            reached = max(reached, j / k)
            stamp!()
        end
        st in (LOCALLY_SOLVED, OPTIMAL) && break
    end
    st in (LOCALLY_SOLVED, OPTIMAL) || @warn "period $t: the parameter continuation reached \
        $(round(reached; digits = 3)) of the step from the last solved period"
    foreach((p, v) -> set_value!(p, v), pars, tgt)
    dyn.warmstart || set_start_value.(xs, x0)
    return st
end

"Secant on the permit price until emissions meet the cap, `held` from the price in force."
function _clear_ets!(dc, pp, st, etsp; held = false)
    (; ets, etsaux, dyn, S, M, cbout, d, fuelled, has_cbam, hhlevy, Rg, chh, pcons, C,
       setcons!, stamp!, emis, etsnrm, prop, hhfuel, etsslope) = dc
    (; t, ps) = pp
    if ets && !etsaux && dyn.ets_cap !== nothing && t > 1 &&
       st in (LOCALLY_SOLVED, OPTIMAL)
        # secant on the permit price: CTAX = p base/x0, emissions = cap or p = 0
        cap = dyn.ets_cap(t)
        function setp(p)
            for (j, s) in enumerate(S)
                set_value!(M[:CTAX][s], p * cbout[j] / d.x0[j])
                fuelled && set_value!(M[:CFUEL][s], p)
            end
            has_cbam && set_value!(M[:CBAMP], p)
            hhlevy || return
            for (ri, r) in enumerate(Rg)
                if hhfuel
                    set_value!(M[:CHHP][r], p)
                    continue
                end
                chh[ri] = p * d.co2_hh[ri]
                set_value!(M[:CHH][r], chh[ri])
                prop && continue
                Ct, C[r] = _rule_target(dc, ri, r, t, pcons[r], false)
                setcons!(ri, Ct, C[r], pcons[r], t)
            end
        end
        function resolve()
            stamp!()
            return _solve!(M, ps)
        end
        # a step's re-solve meets the cap from the price in force at the period's last slope
        warm = held && etsp > 0 && isfinite(etsslope[]) && etsslope[] < 0
        if warm || emis() > cap || etsp > 0
            if !warm && etsp > 0
                setp(0.0)
                st = resolve()
                _solved(st) || (setp(etsp); return st, etsp)
            end
            p0, e0 = warm ? etsp : 0.0, emis()
            if warm ? abs(e0 - cap) <= ETS_RTOL * cap : e0 <= cap
                etsp = warm ? etsp : 0.0
            else
                p1 = warm ? clamp(p0 - (e0 - cap) / etsslope[], 0.0,
                                  10 * max(p0, ETSP_START / etsnrm)) : ETSP_START / etsnrm
                for it in 1:ETS_MAX_ITER
                    setp(p1)
                    st = resolve()
                    # a failed solve puts back the last price that solved
                    st in (LOCALLY_SOLVED, OPTIMAL) || (setp(p0); etsp = p0; break)
                    e1 = emis()
                    p1 == p0 || (etsslope[] = (e1 - e0) / (p1 - p0))
                    ps.ets_iters, ps.ets_resid = it, abs(e1 - cap) / cap
                    if abs(e1 - cap) <= ETS_RTOL * cap || held && p1 == 0 && e1 <= cap
                        etsp = p1
                        break
                    end
                    dnm = e1 - e0
                    p2 = abs(dnm) < 1e-12 * cap ? p1 * 1.5 :
                         p1 - (e1 - cap) * (p1 - p0) / dnm
                    p2 = clamp(p2, 0.0, 10 * max(p1, ETSP_START / etsnrm))
                    if it == ETS_MAX_ITER
                        # the price in force stays the last that solved
                        etsp = p1
                        abs(e1 - cap) > ETS_WARN_RTOL * cap &&
                            @warn "period $t: ETS cap met only to \
                                $(round(abs(e1 - cap) / cap, sigdigits = 2))"
                        break
                    end
                    p0, e0, p1 = p1, e1, p2
                end
            end
        end
    end
    return st, etsp
end

"A re-solve outside the secant can leave a parametric permit price under its cap."
function _capwarn(dc, pp, who, st)
    (; ets, etsaux, dyn, emis) = dc
    (; t) = pp
    ets && !etsaux && dyn.ets_cap !== nothing && st in (LOCALLY_SOLVED, OPTIMAL) ||
        return
    cap = dyn.ets_cap(t)
    em = emis()
    em > cap * (1 + ETS_WARN_RTOL) && @warn "period $t: the $who moved emissions \
        $(round(em / cap - 1, sigdigits = 2)) above the ETS cap"
end

"Plain fiscal-instrument steps under lagged indexation."
function _fiscal_steps!(dc, pp, st)
    (; fis_par, fis_pay, current_idx, fis_ls, trfsol, R, trf, fisres, fisdev, pub, dyn,
       payf0, mm, Rg, fscope, M, bshare, inc_t, itr, Yinc, pcons, tyb, tyd, C, setcons!,
       stamp!, prop, fis_itr) = dc
    (; t, ps) = pp
    # a solved instrument leaves nothing to step, once the rule no longer reads the transfer
    if prop && (fis_ls || fis_itr) && t > 1 && st in (LOCALLY_SOLVED, OPTIMAL)
        ps.fiscal_resid = fisdev(fisres())
        return st
    end
    if (fis_par || fis_pay) && !current_idx && t > 1 && st in (LOCALLY_SOLVED, OPTIMAL)
        # near-linear plain steps; under :current the budget fixed point owns it
        lastdev = NaN
        for it in 1:FISCAL_MAX_ITER
            # the lump sum is solved, so the loop runs until the rule's transfer settles
            res = fis_ls ? [trfsol(ri) for ri in 1:R] .- trf : fisres()
            dev = lastdev = fisdev(fis_ls && !pub ? [sum(res)] : res)
            if dev < dyn.current_rtol
                break
            elseif it == FISCAL_MAX_ITER
                @warn "period $t: fiscal instrument not converged, residual $dev"
                break
            end
            if fis_pay
                # under-delivery over the wage bill is the rate step, tau/(1 - tau)
                wb = [payf0[ri] * _wage_emp(mm, Rg[ri])[2] for ri in 1:R]
                dtau = pub && fscope == :regional ? res ./ max.(wb, 1e-9) :
                       fill(sum(res) / max(sum(wb), 1e-9), R)
                for ri in 1:R
                    set_value!(M[:PTX][Rg[ri]], value(M[:PTX][Rg[ri]]) + dtau[ri])
                end
            else
                alloc = fis_ls || (pub && fscope == :regional) ? res : sum(res) .* bshare
                trf .+= alloc
                for ri in 1:R
                    r = Rg[ri]
                    fis_ls || set_value!(M[:TRF][r], trf[ri])
                    inc_t && (itr[ri] = trf[ri] / max(Yinc[r] * pcons[r], 1e-9);
                              _set_wedge!(mm, dyn, ri, tyb[ri], itr[ri]; tyd))
                    Ct, C[r] = _rule_target(dc, ri, r, t, pcons[r], false)
                    setcons!(ri, Ct, C[r], pcons[r], t)
                end
            end
            stamp!()
            st = _solve!(M, ps)
            ps.fiscal_iters = it
            st in (LOCALLY_SOLVED, OPTIMAL) || break
        end
        st in (LOCALLY_SOLVED, OPTIMAL) &&
            (ps.fiscal_resid = fis_ls ? lastdev : fisdev(fisres()))
        _capwarn(dc, pp, "fiscal iterations", st)
    end
    return st
end

"Aitken-accelerated fixed point of the budgets at the period's own prices, from displaced ones."
function _current_budgets!(dc, pp, st; displace = false)
    (; current_idx, Rg, M, pub, R, bal, IVR, nb, fis_par, fis_ls, pb, bshare, fis_pay,
       use_resid, bresid, dyn, stamp!, fisdev, fisres, prop, fis_itr, gsolve, gspd, gspdvar, nagent,
       realised, grule, ancsplit, cbsplit, cbcol, d) = dc
    (; t, ps) = pp
    if current_idx && t > 1 && st in (LOCALLY_SOLVED, OPTIMAL)
        # Aitken-accelerated fixed point of budgets priced at the period's own prices
        bps, bfl, bnm = Any[], Float64[], String[]
        pushb!(p, nm, f = 1e-6) = (push!(bps, p); push!(bfl, f); push!(bnm, nm))
        for (ri, r) in enumerate(Rg)
            prop || pushb!(M[:CBUD][r], "CBUD[$r]")
            cbsplit && cbcol && pushb!(M[:CBX][r], "CBX[$r]", d.c0_r[ri])
        end
        if pub
            for ri in 1:R
                (realised || (ancsplit && !bal)) && pushb!(grule(ri), "GRULE[$(Rg[ri])]")
                bal || gsolve || pushb!(M[:GDEF][Rg[ri]], "GDEF[$(Rg[ri])]")
                pushb!(M[:IBUD][Rg[ri]], "IBUD[$(Rg[ri])]")
            end
            for ri in IVR
                pushb!(M[:NBUD][Rg[ri]], "NBUD[$(Rg[ri])]")
            end
        else
            (realised || (ancsplit && !bal)) && pushb!(grule(1), "GRULE")
            bal || gsolve || pushb!(M[:GDEF], "GDEF")
            pushb!(M[:IBUD], "IBUD")
            nb.n > 0 && pushb!(M[:NBUD], "NBUD")
        end
        if fis_par && !fis_ls
            for ri in 1:R
                pushb!(M[:TRF][Rg[ri]], "TRF[$(Rg[ri])]",
                       pub ? pb.g[ri] : nb.g * bshare[ri])
            end
        elseif fis_pay
            for ri in 1:R
                pushb!(M[:PTX][Rg[ri]], "PTX[$(Rg[ri])]", 1e-2)
            end
        end
        for i in 1:nagent
            gspd && pushb!(gspdvar(i), pub ? "GSPD[$(Rg[i])]" : "GSPD", pub ? pb.g[i] : nb.g)
        end
        if displace
            # each budget moved by the fixed point's tolerance in its own measure, alternating
            for (i, p) in enumerate(bps)
                v = value(p)
                set_value!(p, v + (isodd(i) ? 1 : -1) * dyn.current_rtol * max(abs(v), bfl[i]))
            end
            stamp!()
            st = _solve!(M, ps)
            st in (LOCALLY_SOLVED, OPTIMAL) || return st
        end
        resid_c = use_resid && bresid === :consumption
        resid_g = use_resid && bresid === :government
        resid_i = use_resid && bresid === :investment
        btgt, dprev, rho = zeros(length(bps)), zeros(length(bps)), zeros(length(bps))
        byrow = dyn.budget_accel === :rows
        best, stall, aitken, retry = Inf, 0, dyn.budget_accel !== :none, true
        for it in 1:BUDGET_MAX_ITER
            _budget_targets!(dc, pp, btgt, resid_c, resid_g, resid_i)
            bcur = value.(bps)
            delta = btgt .- bcur
            rel = abs.(delta) ./ max.(abs.(bcur), bfl)
            dev = maximum(rel)
            ps.budget_iters, ps.budget_resid = it, dev
            ps.budget_worst = bnm[argmax(rel)]
            dev < dyn.current_rtol && break
            dev < best * 0.7 ? (best = dev; stall = 0) : (stall += 1)
            if stall >= 8 || it == BUDGET_MAX_ITER
                # a stalled run gets one more window on plain steps, then the miss is reported
                if retry && it < BUDGET_MAX_ITER
                    aitken, retry, best, stall = false, false, dev, 0
                else
                    @warn "period $t: current-price budgets not converged, residual \
                        $dev against current_rtol $(dyn.current_rtol)"
                    break
                end
            end
            # alternate steps only, so rho is estimated from a plain step
            fill!(rho, 0.0)
            if aitken && it % 2 == 0 && byrow
                for i in eachindex(rho)
                    rho[i] = dprev[i] != 0 ? clamp(delta[i] / dprev[i], 0.0, 0.95) : 0.0
                end
            elseif aitken && it % 2 == 0
                r2 = sum(abs2, dprev)
                fill!(rho, r2 > 0 ? clamp(sum(delta .* dprev) / r2, 0.0, 0.95) : 0.0)
            end
            dprev .= delta
            for (i, p) in enumerate(bps)
                set_value!(p, bcur[i] + delta[i] / (1 - rho[i]))
            end
            stamp!()
            st = _solve!(M, ps)
            st in (LOCALLY_SOLVED, OPTIMAL) || break
        end
        _capwarn(dc, pp, "current-price budgets", st)
        (fis_par || fis_pay || fis_itr) && st in (LOCALLY_SOLVED, OPTIMAL) &&
            (ps.fiscal_resid = fisdev(fisres()))
    end
    return st
end

"The budget targets at the current solution, written into bt."
function _budget_targets!(dc, pp, bt, resid_c, resid_g, resid_i)
    (; bal, update_taxrev!, trv, fis_par, trf, trfsol, R, Rg, mm, inc_t, itr, Yinc, dyn, tyb, tyd,
       C, cbud, pub, pb, gov_scale, M, relv, relq, govint, af,
       inv_scale, pool_of, inv_ret, IVR, nvsc, nb, fis_ls, fisres, fscope, bshare, fis_pay,
       payf0, prop, realised, realg, gspd, dutysplit, nagent, ancsplit, ftxsc, dsteer,
       cbsplit, cbcol, cbx) = dc
    (; t) = pp
    bal || update_taxrev!(trv)
    # the applied transfer, which an accelerated step moved past the last target
    fis_par && (trf .= [trfsol(ri) for ri in 1:R])
    k = 0
    for (ri, r) in enumerate(Rg)
        prop && break
        pcr = consumer_price(mm, r)
        inc_t && (itr[ri] = trf[ri] / max(Yinc[r] * pcr, 1e-9);
                  _set_wedge!(mm, dyn, ri, tyb[ri], itr[ri]; tyd))
        # re-evaluated, not repriced: the coupon and levy deflate at this price
        Ct, C[r] = _rule_target(dc, ri, r, t, pcr, true)
        pr = resid_c ? 1.0 : pcr
        bt[k += 1] = cbud(ri, cbsplit ? C[r] : Ct, pr, t) +
                     (cbsplit && !cbcol ? cbx(ri, Ct - C[r], pr, t) / value(M[:ANC]) : 0.0)
        cbsplit && cbcol && (bt[k += 1] = cbx(ri, Ct - C[r], pr, t))
    end
    # the residual category anchors base prices, so its site keeps base value
    gov(i, pg, g, dg) = resid_g ? _govbase(dyn, g, dg, gov_scale(i)) :
        _govfund(dyn, pg, g, dg, gov_scale(i), relv(relq.g[i]))
    # the realised rule is the gross outlay, the anticipated deficit its gap to receipts
    net(i) = realised ? 0.0 : govint(i) - trv[i] - dsteer(i)
    if pub
        for ri in 1:R
            gv = gov(ri, value(M[:PG][Rg[ri]]), pb.g[ri], pb.dg[ri])
            # under the anchor scale the rule is written apart from the netted rest
            ancsplit && !bal && (bt[k += 1] = gv - ftxsc[ri])
            bal || realg || (bt[k += 1] = ancsplit ? net(ri) + ftxsc[ri] : gv + net(ri))
            ibq = _invbase(dyn, true, af[ri], pb.di[ri],
                           inv_scale[pool_of(ri)])
            _check_ibud(_ibcheckq(dyn, ibq, pb.di[ri]), t, Rg[ri], inv_ret)
            bt[k += 1] = resid_i ? ibq :
                _fund(dyn, value(M[:PINV][Rg[ri]]), ibq, pb.di[ri],
                      relv(relq.i[ri]))
        end
        for ri in IVR
            bt[k += 1] = _nbfund(dyn, value(M[:PNV][Rg[ri]]), pb.n[ri] * nvsc[ri],
                                 pb.dn[ri], relv(relq.n[ri]))
        end
    else
        gv = gov(1, value(M[:PG]), nb.g, nb.dg)
        ancsplit && !bal && (bt[k += 1] = gv - ftxsc[1])
        bal || realg || (bt[k += 1] = ancsplit ? net(1) + ftxsc[1] : gv + net(1))
        ibq = _invbase(dyn, false, nb.i, nb.di, inv_scale[1])
        _check_ibud(_ibcheckq(dyn, ibq, nb.di), t, "the national investor")
        bt[k += 1] = resid_i ? ibq :
            _fund(dyn, value(M[:PINV]), ibq, nb.di, relv(relq.i[1]))
        nb.n > 0 && (bt[k += 1] = _nbfund(dyn, value(M[:PNV]), nb.n * nvsc[1], nb.dn,
                                          relv(relq.n[1])))
    end
    if fis_par && !fis_ls
        res = fisres()
        alloc = pub && fscope == :regional ? res : sum(res) .* bshare
        for ri in 1:R
            bt[k += 1] = value(M[:TRF][Rg[ri]]) + alloc[ri]
        end
    elseif fis_pay
        res = fisres()
        wb = [payf0[ri] * _wage_emp(mm, Rg[ri])[2] for ri in 1:R]
        dtau = pub && fscope == :regional ? res ./ max.(wb, 1e-9) :
               fill(sum(res) / max(sum(wb), 1e-9), R)
        for ri in 1:R
            bt[k += 1] = value(M[:PTX][Rg[ri]]) + dtau[ri]
        end
    end
    for i in 1:nagent
        gspd && (bt[k += 1] = dutysplit(i))
    end
    return bt
end

"Spend period 1's own duty in period 1."
function _seed_duty!(dc, pp, st)
    (; gspd, gspdvar, dutysplit, nagent, stamp!, M, dyn, pub, pb, nb) = dc
    (; t, ps) = pp
    (gspd && t == 1 && st in (LOCALLY_SOLVED, OPTIMAL)) || return st
    sc = pub ? max.(pb.g, 1e-9) : [max(nb.g, 1e-9)]
    for it in 1:BUDGET_MAX_ITER
        dv = dutysplit.(1:nagent)
        dev = maximum(abs.(dv .- value.(gspdvar.(1:nagent))) ./ sc)
        dev < dyn.current_rtol && break
        if it == BUDGET_MAX_ITER
            @warn "period $t: spent duty not converged, residual $dev against current_rtol \
                $(dyn.current_rtol)"
            break
        end
        foreach(i -> set_value!(gspdvar(i), dv[i]), 1:nagent)
        stamp!()
        st = _solve!(M, ps)
        st in (LOCALLY_SOLVED, OPTIMAL) || break
    end
    return st
end

"Carry the period's spent duty into the next period's solved deficit."
function _settle_duty!(dc)
    (; gspd, dutyrec, dutysplit, nagent) = dc
    gspd && (dutyrec .= dutysplit.(1:nagent))
    return
end

"Carry the solved or accelerated transfer into the rule state."
function _settle_transfer!(dc, pp)
    (; fis_ls, fis_par, current_idx, trf, trfsol, R, inc_t, itr, Yinc, Rg, mm) = dc
    (; t) = pp
    if fis_ls || (fis_par && current_idx && t > 1)
        # the solved transfer, or the one an accelerated step moved past its target
        trf .= [trfsol(ri) for ri in 1:R]
        inc_t && (itr .= [trf[ri] / max(Yinc[Rg[ri]] *
                          consumer_price(mm, Rg[ri]), 1e-9) for ri in 1:R])
    end
end
