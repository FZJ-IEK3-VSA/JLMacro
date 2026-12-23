# run_dynamics, within a period: drivers, updates, solves and clearing loops.

"The rule's target and its habit term; `carry` marks where the signal form spends the stock."
function _rule_target(dc, ri, r, t, pc, carry)
    (; d, dyn, Cpre, Yinc, wealth, tyb, tyd, inc_t, itr, fis_par, trf, intrec, chh, nfaspend,
       spend_signal, int_signal, sc, scp, lagr) = dc
    sp = nfaspend(ri, pc)
    ir = intrec(ri, pc)
    spill = (fis_par && !inc_t ? -trf[ri] / pc : 0.0) + (int_signal ? ir : 0.0) - chh[ri] / pc
    spend_signal && carry && (spill += sp)
    return muellbauer(d, dyn, r, t, Cpre[r], Yinc[r], wealth[r]; ty0 = tyb[ri],
                      extra_ty = inc_t ? itr[ri] : 0.0, tyd, extra_spill = spill,
                      spend = spend_signal ? 0.0 : sp, interest = int_signal ? 0.0 : ir,
                      sc = sc[ri], scp = scp[ri], lag = lagr[ri], kinks = dc.kinks)
end

"Receipts anticipated at this period's rates on last period's base, carried into the period."
_anticipated(dc, i) = (dc.taxrev[i] - dc.carbprev[i] - dc.payprev[i] - dc.kapprev[i] -
                       dc.ftxprev[i] + dc.carbant[i] + dc.payant[i] + dc.kapant[i]) * dc.alag(i) +
                      dc.ftxant[i]

"The permit cap of period t, on the national index where the cap follows it; segment k's."
_etscap(dc, t, k = 0) = k > 0 ? _segcap(dc, t, k) :
    dc.dyn.ets_cap(t) * (dc.dyn.ets_cap_index === :scale ? dc.scn[] : 1.0)

"Coupons: under :constant_ratio on the departure, the opening stock's riding the index unpaid."
function _coupons!(ctx)
    (; dyn, debt, nfa, ascp, xscp) = ctx
    if dyn.stock_path === :law
        ctx.debtint .= dyn.debt_interest .* debt
        ctx.nfaint .= dyn.nfa_interest .* nfa
        return
    end
    for i in eachindex(debt)
        ctx.debtint[i] = _perreg(dyn.debt_interest, i) * (debt[i] - _perreg(dyn.debt0, i) * ascp(i))
    end
    for ri in eachindex(nfa)
        ctx.nfaint[ri] = _perreg(dyn.nfa_interest, ri) *
                         (nfa[ri] - _perreg(dyn.nfa0, ri) * xscp[ri])
    end
    return
end

"The goods only activity `Y` buys: no one else demands them, in production or final use."
function _sole_inputs(M, Y)
    buys(a, C) = any(N -> N isa MPSGE.Input, MPSGE.netputs(a, C))
    mine = [C for C in keys(MPSGE.netputs(MPSGE.production(Y))) if buys(Y, C)]
    return [C for C in mine
            if !any(a -> a !== Y && haskey(MPSGE.netputs(MPSGE.production(a)), C) && buys(a, C),
                    MPSGE.production_sectors(M)) &&
               !any(H -> MPSGE.is_demand(H, C), MPSGE.consumers(M))]
end

"Shut sector s at a cap of CAP_SHUT or less, or reopen it: output, rationing, own inputs fixed."
function _shut!(M, s, shut)
    Y = M[:Y][s]
    y = MPSGE.get_variable(Y)
    shut == JuMP.is_fixed(y) && return
    # the goods only a shut activity buys are free: zero times an unbounded unit demand
    vs = [y; MPSGE.get_variable(M[:RATION][s]); MPSGE.get_variable.(_sole_inputs(M, Y))]
    for v in vs
        if shut
            JuMP.fix(v, 0.0; force = true)
        else
            JuMP.unfix(v)
            # reopened at the benchmark's scale and prices; the rationing rate at none
            set_start_value(v, v === vs[2] ? 0.0 : 1.0)
        end
    end
    shut || set_lower_bound.(vs, 0.0)
    return
end

# built with keywords and without: each way its default drivers are closures of their own
const _DYN_DEFAULTS = (DynOptions(), DynOptions(n_periods = DynOptions().n_periods))

"Whether the drivers `fs` of `dyn` are the defaults, which stay neutral in every period."
_at_default(dyn, fs::Symbol...) =
    all(f -> any(o -> getfield(dyn, f) === getfield(o, f), _DYN_DEFAULTS), fs)

"Parameters of period t set from last period's state and the rules."
@noinline function _period_update!(ctx, t)
    @boxed (; mm, dyn, pb, nb, setcons!, pool_savings, pool_of, gov_scale, carbsplit, paysplit,
              kapsplit, ftxsplit, gdefvar, grule, nvsc, fiscb, dint, ancsplit, realised, realg,
              ftxsc, gspd, gspdvar, dutyrec, dsteer, sc, scp, lagr, scn, lagn, asc, alag, prodx,
              prodp) = ctx
    d, M = mm.d, mm.m
        ctx.debtfb && _steer!(ctx, t)
        _coupons!(ctx)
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
                # the rule sets the wage per efficiency unit
                wx, wp = dyn.labour_index === :productivity ? (prodx[ri], prodp[ri]) : (1.0, 1.0)
                clr(ki) = ctx.lclear[ri, ki] && (dyn.wint(r, d.skills[ki], t) == 1.0 ||
                    refuse("wint scales the wage intercept of $r$(ctx.by_skill ? " " *
                        d.skills[ki] : ""), where beta = Inf clears the wage at ur0 with no \
                        wage curve; set wint to 1 there or give beta a finite value"))
                if ctx.by_skill
                    for (ki, k) in enumerate(d.skills)
                        clr(ki) && continue
                        a, g = ctx.lalpha[ri, ki], ctx.lgamma[ri, ki]
                        set_value!(M[:WINT][r, k], dyn.wint(r, k, t) * wx *
                                   (ctx.wage_prev_s[r][ki] / wp)^a * ctx.wdef_prev[r]^(-a * g))
                    end
                elseif !all(clr, eachindex(d.skills))
                    v = dyn.wint(r, d.skills[1], t)
                    all(dyn.wint(r, k, t) == v for k in d.skills) ||
                        refuse("wint varies across the tiers of $r, whose regional wage curve \
                            has one intercept; set skills = true and labour_slack = :by_skill")
                    a, g = ctx.lalpha[ri, 1], ctx.lgamma[ri, 1]
                    set_value!(M[:WINT][r],
                               v * wx * (ctx.wage_prev[r] / wp)^a * ctx.wdef_prev[r]^(-a * g))
                end
            else
                all(dyn.wint(r, k, t) == 1.0 for k in d.skills) ||
                    refuse("wint scales the wage intercept of $r, which behavioural_regions \
                        leaves without a wage curve")
            end
            # the transfer is the current rate on lagged rule income, less the benefit
            ben = benefit_outlay(fiscb.brule, fiscb.bshr[ri], fiscb.payf0[ri],
                                 ctx.l0_r[ri] * sc[ri], ctx.wbill_prev[r] * lagr[ri],
                                 ctx.ur_prev[r])
            if ctx.prop
                _hh_update!(ctx, t, ri, r, ben)
            else
                tax = _income_tax_rate(d, dyn, ri, fiscb.tyb[ri]; fiscb.tyd) *
                      ((ctx.Yinc[r] + d.wedge_r[ri] * scp[ri]) * lagr[ri]) * ctx.pcons[r]
                _rule_ftx!(ctx, ri, r, tax, ben)
            end
            _set_wedge!(mm, dyn, ri, fiscb.tyb[ri], ctx.inc_t ? ctx.itr[ri] : 0.0; fiscb.tyd,
                        kinks = ctx.kinks)
            if !ctx.prop
                ctx.Cpre[r] = ctx.C[r]
                Ct, ctx.C[r] = _rule_target(ctx, ri, r, t, ctx.pcons[r], true)
                setcons!(ri, Ct, ctx.C[r], ctx.pcons[r], t; lag = lagr[ri])
            end
            # committed quantities follow the movers whose budget migration_demand counts
            mm.opts.les && set_value!(M[:CSHK][r], (1 - dyn.epsilon(r, t)) *
                (dyn.migration_demand === :scaled ? ctx.labstock(ri) : 1.0))
            kr = _kref(ctx, r, t)
            dyn.capital_accum || (ctx.K[r] = kr)
            mm.opts.capital_supply === :return || set_value!(M[:KSC][r], ctx.K[r])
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
                ror = _per_base(sum(wgt[k] * _pk(mm, ctx.Rg[ri]) /
                                    value(ctx.pub ? M[:PINV][ctx.Rg[ri]] : M[:PINV])
                                    for (k, ri) in enumerate(rs)), sum(wgt),
                                "the return of an investment pool")
                ie = _region_vec(dyn.inv_return_elast, ctx.R)[rs]
                el = allequal(ie) ? first(ie) :
                     _per_base(sum(wgt[k] * ie[k] for k in eachindex(rs)), sum(wgt),
                               "the return elasticity of an investment pool")
                # all rentals on zero: past it by their least excess
                past = () -> _least(_zero_excess.(_rental_cells(mm, ctx.Rg[rs])))
                ctx.inv_scale[p] = _floored(ctx, ror, 1e-9, "return_ratio", p; past)^el
            end
        elseif dyn.investment_closure == :keynesian
            for p in 1:ctx.npool
                # a pool without positive benchmark saving has no base, so the scale stays at one
                ctx.pool_live[p] || continue
                w = _perreg(dyn.investment_savings_ema, p)
                raw = pool_savings(p, lagr)
                # the pool's index and the carry of its lagged average, at its saving weights
                psc, plag = ctx.inv_regional ? (sc[p], lagr[p]) : _pool_index(ctx)
                ctx.savings_ema[p] = w * raw + (1 - w) * (ctx.savings_ema[p] * plag)
                target = _floored(ctx, ctx.savings_ema[p] / (ctx.base_savings[p] * psc), 0.0,
                                  "investment_target", p)
                isc = ctx.inv_scale_prev[p] +
                      _perreg(dyn.investment_adj_speed, p) * (target - ctx.inv_scale_prev[p])
                isc = _floored(ctx, isc, 0.0, "investment_scale", p)
                gc = _perreg(dyn.investment_scale_growth_cap, p)
                if gc !== nothing && ctx.inv_scale_prev[p] > 0
                    isc = _capped(ctx, isc, ctx.inv_scale_prev[p] * (1 + gc), "investment_scale", p)
                end
                ctx.inv_scale_prev[p] = isc
                ctx.inv_scale[p] = isc
            end
        end
        if ctx.inv_ret && ctx.pub
            # last period's rental over replacement cost steers the pool's shares
            ror = [_pk(mm, ctx.Rg[ri]) / value(M[:PINV][ctx.Rg[ri]]) for ri in 1:ctx.R]
            pbi = pb.i .* sc
            rbar = sum(ror[ri] * pbi[ri] for ri in 1:ctx.R) / sum(pbi)
            wts = pbi .* (ror ./ rbar) .^ dyn.inv_return_elast
            ctx.af .= wts .* (sum(pbi) / sum(wts))
        elseif ctx.pub
            ctx.af .= pb.i .* sc
        end
        # the inventory scale is last period's output, so it is carried, else the index
        nvx(i) = dyn.inventory_rule === :output ? alag(i) : asc(i)
        # the transfer is now this period's; a solved one is anticipated on last period's base
        ctx.bal || (ctx.ftxant .= ctx.ftxaux ?
            [ftxsplit(i, x -> ctx.ftxa[findfirst(==(x), ctx.Rg)]) for i in 1:ctx.nagent] :
            [ftxsplit(i, x -> value(M[:FTX][x])) for i in 1:ctx.nagent])
        if ctx.pub
            for ri in 1:ctx.R
                sx = sc[ri]
                ctx.gdef_rule[ri] = _govfund(dyn, ctx.pg_lag[ri], pb.g[ri] * sx, pb.dg[ri] * sx,
                                             gov_scale(ri), ctx.relg_lag[ri] * sx)
                ibq = _invbase(dyn, true, ctx.af[ri], pb.di[ri] * sx, ctx.inv_scale[pool_of(ri)])
                _check_ibud(_ibcheckq(dyn, ibq, pb.di[ri] * sx), t, ctx.Rg[ri], ctx.inv_ret)
                set_value!(M[:IBUD][ctx.Rg[ri]],
                           _fund(dyn, ctx.pinv_lag[ri] / ctx.pfx_prev[], ibq, pb.di[ri] * sx,
                                 ctx.reli_lag[ri] * sx))
            end
            for ri in ctx.IVR
                set_value!(M[:NBUD][ctx.Rg[ri]],
                           _nbfund(dyn, ctx.pnv_lag[ri] / ctx.pfx_prev[],
                                   pb.n[ri] * nvsc[ri] * nvx(ri), pb.dn[ri] * sc[ri],
                                   ctx.reln_lag[ri] * sc[ri]))
            end
        else
            sx = scn[]
            ctx.gdef_rule[1] = _govfund(dyn, ctx.pg_lag[1], nb.g * sx, nb.dg * sx, gov_scale(1),
                                        ctx.relg_lag[1] * sx)
            ibq = _invbase(dyn, false, nb.i * sx, nb.di * sx, ctx.inv_scale[1])
            _check_ibud(_ibcheckq(dyn, ibq, nb.di * sx), t, "the national investor")
            set_value!(M[:IBUD], _fund(dyn, ctx.pinv_lag[1], ibq, nb.di * sx, ctx.reli_lag[1] * sx))
            nb.n > 0 && set_value!(M[:NBUD],
                                   _nbfund(dyn, ctx.pnv_lag[1], nb.n * nvsc[1] * nvx(1),
                                           nb.dn * sx, ctx.reln_lag[1] * sx))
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
            hold = dyn.debt_target_base === :target_holding
            if ctx.pub
                for ri in 1:ctx.R
                    set_value!(M[:GSC][ctx.Rg[ri]],
                               _govtarget(dyn, pb.g[ri], pb.dg[ri], gov_scale(ri)) * sc[ri])
                    dyn.gdef_path === nothing ||
                        set_value!(M[:GDEF][ctx.Rg[ri]], dyn.gdef_path(ctx.Rg[ri], t))
                    if dyn.debt_target !== nothing
                        gb, steer = _debt_levy(ctx, ri, t, (pb.gdef[ri] - pb.dg[ri]) * sc[ri],
                                               ctx.gdpn_prev[ri] * lagr[ri],
                                               _product_next(ctx, t, [ri]))
                        # a holding deficit is money, so the anchor does not scale it
                        ancsplit && !hold ? (set_value!(grule(ri), gb);
                                             set_value!(M[:GDEF][ctx.Rg[ri]], -steer)) :
                                            (ancsplit && set_value!(grule(ri), 0.0);
                                             set_value!(M[:GDEF][ctx.Rg[ri]], gb - steer))
                    end
                    dyn.gdef_share === nothing || _gdef_share!(ctx, ri, t)
                end
            else
                set_value!(M[:GSC], _govtarget(dyn, nb.g, nb.dg, gov_scale(1)) * scn[])
                dyn.gdef_path === nothing ||
                    set_value!(M[:GDEF], dyn.gdef_path("", t))
                if dyn.debt_target !== nothing
                    gb, steer = _debt_levy(ctx, 1, t, d.govdef0 * scn[], sum(ctx.gdpn_prev .* lagr),
                                           _product_next(ctx, t, 1:ctx.R))
                    ancsplit && !hold ? (set_value!(grule(1), gb); set_value!(M[:GDEF], -steer)) :
                                        (ancsplit && set_value!(grule(1), 0.0);
                                         set_value!(M[:GDEF], gb - steer))
                end
                dyn.gdef_share === nothing || _gdef_share!(ctx, 1, t)
            end
        elseif realised
            for i in 1:ctx.nagent
                ctx.debtfb && _nominal_steered(ctx, i, t)
                set_value!(grule(i), ctx.gdef_rule[i])
                set_value!(ctx.pub ? M[:GSTEER][ctx.Rg[i]] : M[:GSTEER], dsteer(i))
            end
        elseif realg
            for i in 1:ctx.nagent
                g = ctx.pub ? pb.g[i] : nb.g
                gs = ctx.debtfb ? _real_steered(ctx, i, t) :
                     _govtarget(dyn, g, ctx.pub ? pb.dg[i] : nb.dg, gov_scale(i)) * asc(i)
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
                ant = _anticipated(ctx, i)
                ancsplit ? (set_value!(grule(i), ctx.gdef_rule[i] - ftxsc[i]);
                            set_value!(gdefvar(i), cp - ant + ftxsc[i] - dsteer(i))) :
                           set_value!(gdefvar(i), ctx.gdef_rule[i] + cp - ant - dsteer(i))
            end
        end
        gspd && foreach(i -> set_value!(gspdvar(i), dutyrec[i] * alag(i)), 1:ctx.nagent)
        if ctx.tgt == :path
            for rr in ctx.NRGd
                v = dyn.ca_path(rr, t)
                dyn.ca_share === nothing || (v += _ca_share(ctx, rr, t; guess = true))
                set_value!(M[:CATGT][rr], v)
            end
        elseif ctx.tgt == :gdp_share
            for (ri, rr) in enumerate(ctx.Rg)
                rr in ctx.NRGd &&
                    set_value!(M[:CATGT][rr],
                               ctx.ca0d[ri] * (ctx.gdpn_prev[ri] * lagr[ri] / ctx.pfx_prev[]) /
                               ctx.gdpn0[ri])
            end
        end
        for s in ctx.capset
            ri = d.region_of[findfirst(==(s), ctx.S)]
            # no cap is the build's slack tenfold; a finite cap is set as given
            c = dyn.caps(s, t)
            c >= 0 || refuse("period $t: the output cap of $s is $c; output cannot fall below \
                zero, so set a cap of zero or more")
            x = (isfinite(c) ? c : 10.0) * (dyn.cap_index === :output ? sc[ri] : 1.0)
            _shut!(M, s, x <= CAP_SHUT)
            set_value!(M[:XCAP][s], x)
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
            if ctx.keep_external
                set_value!(M[:PWM][s], dyn.pwm(s, t))
            else
                dyn.pwm(s, t) == 1.0 ||
                    refuse("pwm drives the world import price on the external \
                        account, which the closed :mrio table drops")
            end
        end
        if ctx.cellprod
            for ((i, j), k) in _phic_pairs(mm)
                v = dyn.phic(ctx.S[i], ctx.S[j], t)
                v > 0 || refuse("period $t: the productivity of $(ctx.S[i]) in $(ctx.S[j]) is \
                    $v; give a positive productivity: the coefficient divides by it")
                set_value!(M[:PHIC][k], v)
            end
        end
        # a cell driver the build carries no parameter for is probed on every bought cell
        pc = !ctx.cellprod && !_at_default(dyn, :phic)
        pw = mm.shw === nothing && !_at_default(dyn, :share_weight)
        if pc || pw
            for j in eachindex(ctx.S), i in eachindex(ctx.S)
                d.Z0[i, j] > 0 || continue
                si, sj = ctx.S[i], ctx.S[j]
                !pc || dyn.phic(si, sj, t) == 1.0 ||
                    refuse("period $t: phic on $si in $sj drives per-cell productivity, which \
                        cell_productivity = false does not build; build with \
                        ModelOptions(cell_productivity = true)")
                pw && dyn.share_weight(si, sj, t) != 1.0 &&
                    refuse("period $t: share_weight on $si in $sj shifts the cell's share of its \
                        nest, which share_shifters = false does not build; build with \
                        ModelOptions(share_shifters = true)")
            end
        end
        if mm.shw !== nothing
            for (k, v) in enumerate(_share_multipliers(mm, dyn, t).multiplier)
                set_value!(M[:SHW][k], v)
            end
        end
        _at_default(dyn, :taste, :committed, :committed_shift, :investment_weight,
                    :government_weight) || _demand_neutral(mm, dyn, t)
        mm.dsh === nothing || _set_demand!(mm, dyn, t)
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
       hhfuel, sc, emh, emb) = dc
    (; t) = pp
    (mm.opts.emission_factors ||
     !_at_default(dyn, :emission_factor, :emission_factor_gas, :emission_factor_hh)) &&
        _emission_factors!(mm, dyn, t)
    pf, fx =t > 1 ? dyn.pfx(t) : 1.0, MPSGE.get_variable(M[:PFX])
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
    _drive_free!(dc, t)
    _drive_resource!(dc, t)
    # segments price the emitters they cover from their caps, the others by path
    dc.seg.K > 0 && return _drive_segments!(dc, t)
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
                chh[ri] = dyn.carbon_price_hh(r, t) * d.co2_hh[ri] * sc[ri] * emh(ri)
                set_value!(M[:CHH][r], chh[ri])
            end
        end
    else
        for r in Rg
            dyn.carbon_price_hh(r, t) == 0 ||
                refuse(!mm.opts.carbon_hh ? "carbon_price_hh prices household direct \
                    emissions, which carbon_hh = false does not build" :
                    "the ETS permit price levies household emissions inside the cap; drive \
                    ets_cap instead")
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
        # no cap in force: tenfold slack on the index, factors on; emissions reached 0.11 of it
        hb = mm.opts.carbon_hh ? sum(hh_covered(d, mm.opts) .* dc.emh.(eachindex(Rg))) : 0.0
        set_value!(M[:ETSCAP], dyn.ets_cap !== nothing && t > 1 ? _etscap(dc, t) :
                               10 * max(sum(cbase .* emb.(eachindex(cbase))) + hb, 1.0) * dc.scn[])
        _lift_ets!(M)                  # a slack period stamps the permit on its bound
    end
end

"The levy and base; :benchmark_offset's stock nears b/(1-(f-k)/G) + kτy/(1-(f-k)/Gy) per index."
function _debt_levy(ctx, i, t, b, y, ynext)
    (; dyn, debt, asc, ascp, pub, Rg) = ctx
    a = pub ? Rg[i] : ""
    f = _debt_carry(dyn, i)
    steer = _basis_speed(dyn, _perreg(dyn.debt_target_speed, i), f, asc(i) / ascp(i)) *
            (debt[i] - dyn.debt_target(a, t) * y)
    # y last period's product, Gy its nominal growth (G on an anchored level); b at the anchor scale
    dyn.debt_target_base === :benchmark_offset && return b, steer
    # the deficit that carries the target into next period, so the gap closes at f - k
    return dyn.debt_target(a, t + 1) * ynext - f * dyn.debt_target(a, t) * y, steer
end

"The agents' regions: its own for a regional agent, every one for the national."
_share_regions(ctx, i) = ctx.pub ? (i:i) : (1:ctx.R)

"Agent i's held deficit: its path, else the benchmark's that the build sets."
_held_gdef(ctx, i, t) = ctx.dyn.gdef_path !== nothing ?
    ctx.dyn.gdef_path(ctx.pub ? ctx.Rg[i] : "", t) :
    ctx.pub ? ctx.pb.gdef[i] - ctx.pb.dg[i] : ctx.mm.d.govdef0

# the lagged product rides the anchor where the rule is split off; the period's is a guess
"Agent i's held deficit plus gdef_share of GDP, lagged or the period's own."
function _gdef_share!(ctx, i, t)
    (; dyn, gdpn_prev, lagr, sc, scp, ancsplit, grule, gdefvar) = ctx
    rs, x = _share_regions(ctx, i), dyn.gdef_share(ctx.pub ? ctx.Rg[i] : "", t)
    base = _held_gdef(ctx, i, t)
    if dyn.share_gdp === :lagged
        y = sum(gdpn_prev[ri] * lagr[ri] for ri in rs)
        ancsplit ? (set_value!(grule(i), x * y); set_value!(gdefvar(i), base)) :
                   set_value!(gdefvar(i), base + x * y)
    else
        ancsplit && set_value!(grule(i), 0.0)
        set_value!(gdefvar(i), base + x * sum(gdpn_prev[ri] * sc[ri] / scp[ri] for ri in rs))
    end
    return
end

# the lagged product over last period's exchange rate at the anchor, or the period's at its rate
"Region rr's ca_share of GDP in forex; `guess` reads last period's in place of the period's."
function _ca_share(ctx, rr, t; guess = false)
    (; dyn, gdpn_prev, lagr, sc, scp, pfx_prev, mm, M) = ctx
    ri = findfirst(==(rr), ctx.Rg)
    x = dyn.ca_share(rr, t)
    anc = haskey(MPSGE.object_dict(M), :ANC) ? value(M[:ANC]) : 1.0
    dyn.share_gdp === :lagged && return x * gdpn_prev[ri] * lagr[ri] / pfx_prev[] * anc
    guess && return x * gdpn_prev[ri] * sc[ri] / scp[ri] / pfx_prev[]
    return x * _gdpn_now(ctx, ri) / value(M[:PFX])
end

# a lagged lending share is met at the anchor the solve sets; a gap that stops closing stops the run
"The shares of the period's GDP met by solving the period again."
function _share_steps!(dc, pp, st)
    (; dyn, M, stamp!, tgt) = dc
    (; t, ps) = pp
    t > 1 && _solved(st) || return st
    per = dyn.share_gdp === :period
    gs, cs = dyn.gdef_share !== nothing && per, dyn.ca_share !== nothing && tgt === :path
    cs = cs && (per || haskey(MPSGE.object_dict(M), :ANC))
    gs || cs || return st
    prev, dev = Inf, Inf
    for it in 1:(BUDGET_MAX_ITER + 1)
        w = Pair{Any,Float64}[]
        gs && for i in 1:dc.nagent
            y = sum(_gdpn_now(dc, ri) for ri in _share_regions(dc, i))
            x = dyn.gdef_share(dc.pub ? dc.Rg[i] : "", t)
            push!(w, dc.gdefvar(i) => _held_gdef(dc, i, t) + x * y)
        end
        cs && for rr in dc.NRGd
            push!(w, M[:CATGT][rr] => dyn.ca_path(rr, t) + _ca_share(dc, rr, t))
        end
        # each gap over world nominal GDP, the product the shares are of
        Y = sum(_gdpn_now(dc, ri) for ri in 1:dc.R)
        dev = maximum(abs(v - value(p)) for (p, v) in w) / Y
        dev <= dyn.current_rtol && return st
        dev < prev && it <= BUDGET_MAX_ITER || break
        prev = dev
        foreach(((p, v),) -> set_value!(p, v), w)
        stamp!()
        st = _solve!(M, ps)
        _solved(st) || return st
    end
    stop_run("period $t: the deficit or lending target read off the period's GDP settles only \
        to $(round(dev; sigdigits = 3)) of world GDP, above current_rtol = $(dyn.current_rtol); \
        set share_gdp = :lagged, which reads last period's")
end

"Next period's product of `regions` as the levy's target carries it: this period's at the index."
function _product_next(ctx, t, regions)
    (; dyn, gdpn_prev, sc, scp, Rg) = ctx
    adj = dyn.scale_lags === :adjusted
    # past the horizon the index continues at its last growth
    nx(ri) = t < dyn.n_periods ? Float64(dyn.scale(Rg[ri], t + 1)) : sc[ri]^2 / scp[ri]
    return sum(gdpn_prev[ri] * sc[ri] / scp[ri] * (adj ? nx(ri) / sc[ri] : 1.0) for ri in regions)
end

"The period's first guess: θ times last period's stock, less past steers' returns, through q."
function _steer!(ctx, t)
    (; steer, steer_q, steer_lags, steer_past, replay) = ctx
    push!(steer_past, copy(steer))
    steer .= _steer_stock(ctx)
    q = steer_q[]
    # the gap carries the lagged returns of the steers before, so the guess offsets them
    for (j, Rj) in enumerate(steer_lags[])
        q === nothing || j > length(steer_past) || (steer .+= Rj * steer_past[end - j + 1])
    end
    q === nothing || (steer .= q * steer)
    # a replayed run adds the steps its record took on the first guess
    q === nothing || replay === nothing || replay.steer === nothing ||
        (steer .+= view(replay.steer, :, t))
    return
end

"The steer's cut: θ of the stock, under :constant_ratio of its departure from the indexed opening."
function _steer_stock(dc)
    (; steer_th, debt, dyn, nagent, asc, ascp) = dc
    dyn.stock_path === :law && dyn.stock_root_basis === :level && return steer_th .* debt
    cr = dyn.stock_path === :constant_ratio
    return [_basis_speed(dyn, steer_th[i], _debt_carry(dyn, i), asc(i) / ascp(i)) *
            (cr ? debt[i] - _perreg(dyn.debt0, i) * ascp(i) : debt[i]) for i in 1:nagent]
end

"The stock's own carry over a period: one where the government pays the coupon, else 1 + rate."
_debt_carry(dyn, i) = dyn.debt_interest_incidence === :government ? 1.0 :
                      1 + _perreg(dyn.debt_interest, i)

"The level speed closing a gap at k: k on the level; over the index f - (f - k) G, zero kept."
_basis_speed(dyn, k, f, G) = dyn.stock_root_basis === :level || k == 0 ? k : f - (f - k) * G

"The real closure's activity target of agent i at the steer `x`."
function _real_target(dc, i, x)
    (; pub, pb, nb, dyn, gov_scale, pg_lag, asc) = dc
    g = pub ? pb.g[i] : nb.g
    return _govtarget(dyn, g, pub ? pb.dg[i] : nb.dg, gov_scale(i)) * asc(i) -
           x / (pg_lag[i] * g)
end

"Stop where the debt steer takes the real spending of agent i to `gs`."
function _real_stop(dc, i, t, gs)
    (; dyn, pub, Rg) = dc
    stop_run("period $t: the debt feedback at debt_feedback_speed = \
        $(_perreg(dyn.debt_feedback_speed, i)) takes real government spending of \
        $(pub ? Rg[i] : "the national government") to $gs; lower debt_feedback_speed")
end

"The real closure's activity target of agent i less its steer, refused where not positive."
function _real_steered(dc, i, t)
    gs = _real_target(dc, i, dc.steer[i])
    gs > 0 || _real_stop(dc, i, t, gs)
    return gs
end

"The realised closure's purchases of agent i at last period's prices, less the steer `x`."
_nominal_target(dc, i, x) =
    dc.gdef_rule[i] + dc.relg_lag[i] * (dc.pub ? dc.sc[i] : dc.scn[]) - x

# the solve scales the rule by the anchor and adds releases at current prices and duties spent
"Whether the realised closure's purchases of agent i are known before the period's solve."
_nominal_known(dc, i) = !(haskey(MPSGE.object_dict(dc.M), :ANCW) && value(dc.M[:ANCW]) > 0) &&
                        isempty(dc.relq.g[i]) && !dc.gspd

"Stop where the debt steer takes the purchases of agent i to `q`, read as `how` says."
function _nominal_stop(dc, i, t, q, how)
    (; dyn, pub, Rg) = dc
    stop_run("period $t: the debt feedback at debt_feedback_speed = \
        $(_perreg(dyn.debt_feedback_speed, i)) cuts the purchases of \
        $(pub ? Rg[i] : "the national government")$how to $(round(q; sigdigits = 4)); \
        lower debt_feedback_speed")
end

# a steer above the rule's whole outlay asks the government to buy less than nothing
"The realised closure's purchases of agent i less its steer, refused where known not positive."
function _nominal_steered(dc, i, t)
    gs = _nominal_target(dc, i, dc.steer[i])
    gs > 0 || !_nominal_known(dc, i) || _nominal_stop(dc, i, t, gs, " at last period's prices")
    return gs
end

"Refuse a failed period whose last point leaves a government's purchases nothing to buy."
function _check_purchases(dc, t)
    (; realised, debtfb, M, pub, Rg, relq, relv, gspd, gspdvar, grule, sc, scn, nagent) = dc
    realised && debtfb || return
    a = _anc(dc.mm)
    for i in 1:nagent
        _nominal_known(dc, i) && continue
        q = a * value(grule(i)) + relv(relq.g[i]) * (pub ? sc[i] : scn[]) +
            (gspd ? value(gspdvar(i)) : 0.0) - value(pub ? M[:GSTEER][Rg[i]] : M[:GSTEER])
        q > 0 || _nominal_stop(dc, i, t, q, ", at the anchor scale of \
            $(round(a; sigdigits = 4)) where the period's solve failed,")
    end
    return
end

"Stop where the steer `s`, which no admissible step nears, leaves a government nothing to buy."
function _steer_bound(dc, s, t)
    (; realg, realised, nagent) = dc
    for i in 1:nagent
        realg && (gs = _real_target(dc, i, s[i])) <= 0 && _real_stop(dc, i, t, gs)
        realised && _nominal_known(dc, i) && (q = _nominal_target(dc, i, s[i])) <= 0 &&
            _nominal_stop(dc, i, t, q, " at last period's prices")
    end
    return
end

"Write the steer `s` into the parameter that carries it; false, unwritten, where inadmissible."
function _set_steer!(dc, s)
    (; steer, realised, realg, nagent, pub, M, Rg, gdefvar) = dc
    realg && any(_real_target(dc, i, s[i]) <= 0 for i in 1:nagent) && return false
    realised && any(_nominal_known(dc, i) && _nominal_target(dc, i, s[i]) <= 0
                    for i in 1:nagent) && return false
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
    st = _closure_steps!(dc, pp, st; displace)
    return _ets_reclear!(dc, pp, st)
end

"The closure's own re-solves of the period: fiscal steps, the flow scale and the budgets."
function _closure_steps!(dc, pp, st; displace = false)
    st = _fiscal_steps!(dc, pp, st)
    st = _flow_scale!(dc, pp, st)
    st = _current_budgets!(dc, pp, st; displace)
    return _share_steps!(dc, pp, st)
end

"The cap the closure's re-solves moved cleared again from the price in force, and they re-run."
function _ets_reclear!(dc, pp, st)
    (; dyn, etsp) = dc
    (; t) = pp
    dc.seg.K >= 2 && return _reclear_segments!(dc, pp, st)
    _scalar_on(dc) && t > 1 || return st
    (; stamp!, M) = dc
    (; ps) = pp
    k1 = _k1(dc)
    emis() = dc.cemis(k1)
    cap, prev = _etscap(dc, t, k1), Inf
    pa, ea = etsp[], emis()
    # a pass that fails to lower the gap has met the floor the clearing warns of
    for k in 1:ETS_MAX_ITER
        _solved(st) || break
        g = _ets_resid(dc, t)
        g > dyn.ets_rtol && g < prev || break
        prev = g
        pb, eb = etsp[], emis()
        # the closure's steps undo a held clearing by a share, so the secant runs through both
        sl = k == 1 || pb == pa ? NaN : (eb - ea) / (pb - pa)
        if isfinite(sl) && sl < 0
            etsp[] = max(pb - (eb - cap) / sl, 0.0)
            _ets_price!(dc, t, etsp[], k1)
            stamp!()
            st = _solve!(M, ps)
        else
            st, etsp[] = _clear_ets!(dc, pp, st, etsp[]; held = true)
        end
        pa, ea = pb, eb
        _solved(st) && (st = _closure_steps!(dc, pp, st))
    end
    _solved(st) &&
        _ets_miss(dc, pp, "cleared again after the closure's re-solves", _ets_resid(dc, t))
    return st
end

"The gap to the cap: either side where the permit is priced, the excess where it is free."
function _ets_resid(dc, t, k = _k1(dc))
    c, e = _etscap(dc, t, k), dc.cemis(k)
    return (dc.etsp[] > 0 ? abs(e - c) : max(e - c, 0.0)) / c
end

"The gap to the cap of the state the period records, at any price, where the secant clears it."
function _ets_gap!(dc, pp)
    (; ets, etsaux, dyn) = dc
    (; t, ps) = pp
    _free_over(dc, pp)
    dc.seg.K > 0 && return _segment_gap!(dc, pp)
    ets && !etsaux && dyn.ets_cap !== nothing && t > 1 || return
    ps.ets_resid = _ets_resid(dc, t)
    return
end

"The run a warning names: the run itself, its steering twin or a measurement copy."
_run_name(role) = role === :twin ? "the steering twin" : role === :copy ? "a measurement copy" :
                  "the run"

"The fix where the cap is met only to `g`: the cap row where the build has it, else ets_rtol."
function _ets_advice(o, g)
    raise = g <= ETS_RTOL_FIT ? "raise ets_rtol to $g" : "raise ets_rtol to $g where no fit \
        differentiates the run, which refuses it above ETS_RTOL_FIT = $ETS_RTOL_FIT"
    _ets_aux_admits(o) || return raise
    return "build with ets_clearing = :auxiliary, or $raise"
end

"Warn, once between the runs sharing a report, where a clearing leaves the gap `g` above ets_rtol."
function _ets_miss(dc, pp, how, g)
    (; dyn, etswarn, role, mm) = dc
    g > dyn.ets_rtol && !etswarn[] || return
    etswarn[] = true
    gr = round(g, RoundUp; sigdigits = 2)
    @warn "period $(pp.t): the ETS cap $how is met only to $gr in $(_run_name(role)), above \
        ets_rtol = $(dyn.ets_rtol); $(_ets_advice(mm.opts, gr))"
    return
end

"The rule's flows divided again by the solved anchor scale until its budgets settle, recorded."
function _flow_scale!(dc, pp, st)
    (; cbsplit, cbcol, current_idx, cbrule, cbflow, M, Rg, R, d, dyn, stamp!, sc) = dc
    (; t, ps) = pp
    cbsplit && !cbcol && !current_idx && t > 1 && _solved(st) || return st
    prev, dev = Inf, Inf
    # one re-solve meets the scale to 1e-16 on the fixtures, so a step that fails to lower it stops
    for it in 1:(BUDGET_MAX_ITER + 1)
        a = value(M[:ANC])
        tg = [cbrule[ri] + cbflow[ri] / a for ri in 1:R]
        rel = [abs(tg[ri] - value(M[:CBUD][Rg[ri]])) /
               max(value(M[:CBUD][Rg[ri]]), d.c0_r[ri] * sc[ri]) for ri in 1:R]
        dev = maximum(rel)
        ps.budget_iters, ps.budget_resid, ps.budget_worst = it, dev, "CBUD[$(Rg[argmax(rel)])]"
        dev < dyn.current_rtol && return st
        dev < prev && it <= BUDGET_MAX_ITER || break
        prev = dev
        foreach(ri -> set_value!(M[:CBUD][Rg[ri]], tg[ri]), 1:R)
        stamp!()
        st = _solve!(M, ps)
        _solved(st) || return st
    end
    @warn "period $t: the rule's flows out of the stocks settle on the anchor scale only to \
        $dev, above current_rtol = $(dyn.current_rtol); build with flow_budget = :apart, which \
        carries them in a column of their own"
    return st
end

_solved(st) = st in (LOCALLY_SOLVED, OPTIMAL)

"The largest move of the solved variables `xs` from the state `x`, relative past one."
_moved(xs, x) = maximum(abs.(value.(xs) .- x) ./ max.(abs.(x), 1.0))

# past Broyden's 2 an agent: converging steers took 6 more at most, on 1 to 3 agents
const STEER_EXTRA_STEPS = PARAMETERS.run.steer_extra_steps
"The debt steer's cap on `n` agents: Broyden's 2n for an affine map, then STEER_EXTRA_STEPS."
steer_max_steps(n) = 2n + STEER_EXTRA_STEPS

"Broyden steps on the period's steer against the twin, the best iterate kept, `cap` at most."
function _steer_steps!(dc, pp, st, tw; cap = steer_max_steps(dc.nagent))
    (; steer, steer_th, steer_q, steer_tol, debt, stamp!, M, nagent, asc) = dc
    (; t, ps) = pp
    gap() = _debt_next(dc) .- _debt_next(tw) .+ _steer_stock(dc)
    tol = steer_tol .* asc.(1:nagent)
    r(g) = maximum(abs.(g) ./ tol)
    xs = all_variables(jump_model(M))
    here() = (stamp!(); start_value.(xs))
    s, g = copy(steer), gap()
    s0 = copy(steer)
    x, rk = here(), r(g)
    best = (; s, x, r = rk, g)
    r0, lo, J, k, since, rep, starts = rk, Inf, -inv(steer_q[]), 0, 0, false, Any[]
    # Broyden meets an affine map's root in 2n steps (Gay 1979), so 2n that fail to lower it end
    while best.r > 0 && (best.r > 1 ? since < 2 * nagent : since == 0) && k < cap
        push!(starts, x)
        ds = -(J \ g)
        st1, aim, tried = nothing, s .+ ds, false
        while all(isfinite, ds)
            st1 = _steer_solve!(dc, pp, s .+ ds, x)
            tried |= st1 !== nothing
            st1 !== nothing && _solved(st1) && break
            # a failed or inadmissible step is halved while it can still move the gap
            ds = ds ./ 2
            maximum(abs.(J * ds) ./ steer_tol) > 1 || (st1 = nothing; break)
        end
        if st1 === nothing || !_solved(st1)
            # the root lies past a government's whole outlay where no step toward it is admitted
            tried || best.r <= 1 || _steer_bound(dc, aim, t)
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
    # a steer cut while it polishes a gap within tolerance has met it
    k == cap && best.r > 1 && @warn "period $t: the debt steer stopped at its cap of $k steps, \
        its best gap $(best.r) of its tolerance; raise steer_extra_steps in the parameters file"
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
            # a re-solve that leaves the best's state, 9.3 against 5e-12, found another solution
            sn !== nothing && _solved(sn) && _moved(xs, best.x) <= sqrt(PATH_DEFAULT_TOLERANCE) &&
                (nu = max(nu, r(gap() .- best.g)))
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
    ps.steer_steps, ps.steer_gap, ps.steer_noise, ps.steer_first_gap = k, rk, nu, r0
    ps.steer_shift = steer .- s0
    return st
end

"The gap a replayed steer leaves against the twin, and the record's steps as its shift."
function _steer_replayed!(dc, pp, tw)
    (; steer_tol, nagent, asc, replay) = dc
    (; t, ps) = pp
    g = _debt_next(dc) .- _debt_next(tw) .+ _steer_stock(dc)
    ps.steer_gap = maximum(abs.(g) ./ (steer_tol .* asc.(1:nagent)))
    ps.steer_shift = replay.steer[:, t]
    return
end

"Whether nest cost starts follow the parameters: productivity reference prices, shifters."
_nest_starts(mm) = mm.opts.productivity_form === :augmenting || mm.shw !== nothing ||
                  mm.dsh !== nothing

"First solve, with a warm start from the unanticipated system and a continuation on failure."
function _solve_period!(dc, pp)
    (; M, bal, carbant, carbprev, payant, payprev, kapant, kapprev, ftxant, ftxprev, nagent,
       gdefvar, gdef_rule, govint, taxrev, stamp!, ancsplit, gsolve, ftxsc, mm, dyn, pars,
       dsteer) = dc
    (; ps, t) = pp
    _nest_starts(mm) && _cost_starts!(M)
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
            set_start_value(MPSGE.get_variable(gdefvar(i)),
                            gdef_rule[i] + govint(i) - _anticipated(dc, i) - dsteer(i))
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
                ant = _anticipated(dc, i)
                set_value!(gdefvar(i), (ancsplit ? govint(i) - ant + ftxsc[i] :
                                        gdef_rule[i] + govint(i) - ant) - dsteer(i))
            end
            st = _solve!(M, ps)
        end
    end
    cont && st ∉ (LOCALLY_SOLVED, OPTIMAL) && (st = _continue!(dc, pp, tgt))
    return st
end

"Solve at j/k of the step from the last solved period; where solved, its point recorded."
function _continue_at!(dc, pp, tgt, j, k; nms = "yes")
    (; M, mm, pars, snap, stamp!) = dc
    for (i, p) in enumerate(pars)
        snap.p[i] == tgt[i] ||
            set_value!(p, j == k ? tgt[i] : snap.p[i] + (tgt[i] - snap.p[i]) * j / k)
    end
    _nest_starts(mm) && _cost_starts!(M)
    st = _solve!(M, pp.ps; nms)
    _solved(st) || return st
    stamp!()
    # each household's income on the way, which a failed step is read by
    dc.prop && push!(pp.cpath, (; f = j / k, hh = [value(M[:HH][r]) for r in dc.Rg],
                                 lev = map(dc.hhlev, dc.Rg),
                                 cb = [_cbud(mm, r) for r in dc.Rg]))
    _ty_scaled(dc) && push!(pp.tpath, (; f = j / k, ty = map(dc.tyeff, eachindex(dc.S))))
    return st
end

"Step every moved parameter from the last solved period to its target, from that solution."
function _continue!(dc, pp, tgt)
    (; M, dyn, pars, xs, snap) = dc
    t = pp.t
    x0 = start_value.(xs)
    st = termination_status(jump_model(M))
    reached = 0.0
    for k in CONTINUATION_STEPS
        set_start_value.(xs, snap.x)
        for j in 1:k
            st = _continue_at!(dc, pp, tgt, j, k)
            st in (LOCALLY_SOLVED, OPTIMAL) || break
            reached = max(reached, j / k)
        end
        st in (LOCALLY_SOLVED, OPTIMAL) || continue
        empty!(pp.cpath)
        _ty_scaled(dc) && empty!(pp.tpath)
        break
    end
    # a shock whose finest split leaves the domain is halved into it, then doubled, as retried
    k, fail = last(CONTINUATION_STEPS), st
    for _ in 1:(reached == 0 ? CONTINUATION_HALVINGS : 0)
        k *= 2
        set_start_value.(xs, snap.x)
        st = _continue_at!(dc, pp, tgt, 1, k; nms = "no")
        # a start with a household already at no income reads no fall in it
        inside = _solved(st) && !(dc.prop && any(<=(0), last(pp.cpath).hh))
        inside || (empty!(pp.cpath); st = _solved(st) ? fail : st; continue)
        reached, j = 1 / k, 1
        while j < k && _solved(st)
            j *= 2
            st = _continue_at!(dc, pp, tgt, j, k; nms = "no")
            _solved(st) && (reached = j / k)
        end
        break
    end
    _solved(st) && empty!(pp.cpath)
    st in (LOCALLY_SOLVED, OPTIMAL) || @warn "period $t: the parameter continuation reached \
        $(round(reached; sigdigits = 3)) of the step from the last solved period"
    foreach((p, v) -> set_value!(p, v), pars, tgt)
    dyn.warmstart || set_start_value.(xs, x0)
    return st
end

"Set the permit price `p` on every levy it drives in period t: CTAX = p base/x0; segment k's."
function _ets_price!(dc, t, p, k = 0)
    (; S, M, cbout, d, fuelled, has_cbam, hhlevy, Rg, chh, pcons, C, setcons!, prop, hhfuel,
       sc, emh, seg) = dc
    for (j, s) in enumerate(S)
        k == 0 || seg.sec[j] == k || continue
        set_value!(M[:CTAX][s], p * cbout[j] / d.x0[j])
        fuelled && set_value!(M[:CFUEL][s], p)
        dc.freep && set_value!(M[:FREEP][s], p)
    end
    has_cbam && (k == 0 || seg.cbam == k) && set_value!(M[:CBAMP], p)
    hhlevy || return
    for (ri, r) in enumerate(Rg)
        k == 0 || seg.hh[ri] == k || continue
        if hhfuel
            set_value!(M[:CHHP][r], p)
            continue
        end
        chh[ri] = p * d.co2_hh[ri] * sc[ri] * emh(ri)
        set_value!(M[:CHH][r], chh[ri])
        prop && continue
        Ct, C[r] = _rule_target(dc, ri, r, t, pcons[r], false)
        setcons!(ri, Ct, C[r], pcons[r], t)
    end
    return
end

"Secant on the permit price until emissions meet the cap, `held` from the price in force."
function _clear_ets!(dc, pp, st, etsp; held = false)
    (; ets, etsaux, dyn, S, M, cbout, d, fuelled, has_cbam, hhlevy, Rg, chh, pcons, C,
       setcons!, stamp!, etsnrm, prop, hhfuel, etsslope, sc, xs) = dc
    (; t, ps) = pp
    dc.seg.K >= 2 && return _clear_segments!(dc, pp, st), etsp
    k1 = _k1(dc)
    emis() = dc.cemis(k1)
    if _scalar_on(dc) && t > 1 && st in (LOCALLY_SOLVED, OPTIMAL)
        # secant on the permit price: CTAX = p base/x0, emissions = cap or p = 0
        cap = _etscap(dc, t, k1)
        tol = dyn.ets_rtol
        setp(p) = _ets_price!(dc, t, p, k1)
        function resolve()
            stamp!()
            return _solve!(M, ps)
        end
        # a step's re-solve meets the cap from the price in force at the period's last slope
        warm = held && etsp > 0 && isfinite(etsslope[]) && etsslope[] < 0
        # the price in force and its solution, which the first step returns to
        xin = Float64[]
        if warm || emis() > cap || etsp > 0
            if !warm && etsp > 0
                xin = value.(xs)
                setp(0.0)
                st = resolve()
                _solved(st) || (setp(etsp); return st, etsp)
            end
            p0, e0 = warm ? etsp : 0.0, emis()
            if warm ? abs(e0 - cap) <= tol * cap : e0 <= cap
                etsp = warm ? etsp : 0.0
            else
                # a step at most ten times the price: the fixtures' largest reached 0.79 of it
                p1 = warm ? clamp(p0 - (e0 - cap) / etsslope[], 0.0,
                                  10 * max(p0, ETSP_START / etsnrm)) :
                     isempty(xin) ? ETSP_START / etsnrm : etsp
                # below the default band: the best solve kept, and the steps that fail to lower it
                tight = tol < ETS_RTOL
                best = (g = tight ? abs(e0 - cap) / cap : Inf, p = p0, e = e0,
                        x = tight ? value.(xs) : Float64[])
                nst, budget = 0, _ets_budget(tol)
                for it in 1:budget
                    setp(p1)
                    st = it == 1 && !isempty(xin) ?
                         (stamp!(); set_start_value.(xs, xin); _solve!(M, ps)) : resolve()
                    # a failed solve puts back the last price that solved
                    st in (LOCALLY_SOLVED, OPTIMAL) || (setp(p0); etsp = p0; break)
                    e1 = emis()
                    band = tight && best.g <= ETS_RTOL && isfinite(etsslope[]) && etsslope[] < 0
                    band || p1 == p0 || (etsslope[] = (e1 - e0) / (p1 - p0))
                    ps.ets_iters, ps.ets_resid = it, abs(e1 - cap) / cap
                    if abs(e1 - cap) <= tol * cap || held && p1 == 0 && e1 <= cap
                        etsp = p1
                        break
                    end
                    if tight
                        g = abs(e1 - cap) / cap
                        # a step landing outside the band is the secant's, not the floor's noise
                        g < best.g ? (best = (; g, p = p1, e = e1, x = value.(xs)); nst = 0) :
                                     (nst += g <= ETS_RTOL)
                        if best.g <= ETS_RTOL && (nst == ETS_STALL_STEPS || it == budget)
                            st, etsp = _ets_floor!(dc, pp, best, p1, setp, tol, cap; k = k1)
                            break
                        end
                    end
                    # a chord under 1e-12 of the cap is flat, stepped up half; the least was 2.4e-10
                    dnm = e1 - e0
                    # inside the band the chord on the entering slope, which noise cannot tilt
                    band = tight && best.g <= ETS_RTOL && isfinite(etsslope[]) && etsslope[] < 0
                    p2 = band ? best.p - (best.e - cap) / etsslope[] :
                         abs(dnm) < 1e-12 * cap ? p1 * 1.5 :
                         p1 - (e1 - cap) * (p1 - p0) / dnm
                    p2 = clamp(p2, 0.0, 10 * max(p1, ETSP_START / etsnrm))
                    if it == budget
                        # the price in force stays the last that solved
                        etsp = p1
                        _ets_miss(dc, pp, "priced by the secant in its $budget steps",
                                  abs(e1 - cap) / cap)
                        break
                    end
                    p0, e0, p1 = p1, e1, p2
                end
            end
        end
    end
    return st, etsp
end

# 1 to 5 steps at the ETS floor met the same best gap, 2.3e-14, each more a solve a period
const ETS_STALL_STEPS = PARAMETERS.run.ets_stall_steps
# period one replicated to 6.7e-16 at most over 36 builds
const REPLICATION_ATOL = PARAMETERS.run.replication_atol
# PATH put 258 of 258 active bounds exactly on; the nearest inactive sat 8.0e-4 off (11 runs)
const BOUND_ATOL = PARAMETERS.run.bound_atol
# an activity or price this near zero, of its benchmark 1, carries its zero bound's slack row
const ZERO_NEAR = PARAMETERS.run.zero_near
# a cap at most this shuts its sector: runs capped at 1e-12 to 1e-6 sat within 34 caps of shut
const CAP_SHUT = PARAMETERS.run.cap_shut

"Steps at `tol`: below the default band, the extra superlinear steps and the stall."
_ets_budget(tol) = tol >= ETS_RTOL ? ETS_MAX_ITER : ETS_MAX_ITER + ETS_STALL_STEPS +
    ceil(Int, log(log(tol) / log(ETS_RTOL)) / log(MathConstants.golden))

"The best price put back and solved from its own solution, the floor warned once per run."
function _ets_floor!(dc, pp, best, p1, setp, tol, cap; k = 0)
    (; M, xs) = dc
    emis() = dc.cemis(k)
    (; t, ps) = pp
    st = LOCALLY_SOLVED
    if best.p != p1
        setp(best.p)
        set_start_value.(xs, best.x)
        st = _solve!(M, ps)
        _solved(st) || return st, best.p
        ps.ets_resid = abs(emis() - cap) / cap
    end
    _ets_miss(dc, pp, "priced by the secant to the solves' noise floor", ps.ets_resid)
    return st, best.p
end

"Plain fiscal-instrument steps under lagged indexation."
function _fiscal_steps!(dc, pp, st)
    (; fis_par, fis_pay, current_idx, fis_ls, trfsol, R, trf, fisres, fisdev, pub, dyn,
       payf0, mm, Rg, fscope, M, bshare, inc_t, itr, Yinc, pcons, tyb, tyd, C, setcons!,
       stamp!, prop, fis_itr, lagr) = dc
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
                    inc_t && (itr[ri] = trf[ri] / _taxed!(dc, r, Yinc[r] * lagr[ri] * pcons[r]);
                              _set_wedge!(mm, dyn, ri, tyb[ri], itr[ri]; tyd, kinks = dc.kinks))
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
    end
    return st
end

"Aitken-accelerated fixed point of the budgets at the period's own prices, from displaced ones."
function _current_budgets!(dc, pp, st; displace = false)
    (; current_idx, Rg, M, pub, R, bal, IVR, nb, fis_par, fis_ls, pb, bshare, fis_pay,
       use_resid, bresid, dyn, stamp!, fisdev, fisres, prop, fis_itr, gsolve, gspd, gspdvar, nagent,
       realised, grule, ancsplit, cbsplit, cbcol, d, sc, asc, xs) = dc
    (; t, ps) = pp
    if current_idx && t > 1 && st in (LOCALLY_SOLVED, OPTIMAL)
        # Aitken-accelerated fixed point of budgets priced at the period's own prices
        bps, bfl, bnm = Any[], Float64[], String[]
        pushb!(p, nm, f = 1e-6) = (push!(bps, p); push!(bfl, f); push!(bnm, nm))
        for (ri, r) in enumerate(Rg)
            prop || pushb!(M[:CBUD][r], "CBUD[$r]")
            cbsplit && cbcol && pushb!(M[:CBX][r], "CBX[$r]", d.c0_r[ri] * sc[ri])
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
                       pub ? pb.g[ri] * sc[ri] : nb.g * bshare[ri] * asc(1))
            end
        elseif fis_pay
            for ri in 1:R
                pushb!(M[:PTX][Rg[ri]], "PTX[$(Rg[ri])]", 1e-2)
            end
        end
        for i in 1:nagent
            gspd && pushb!(gspdvar(i), pub ? "GSPD[$(Rg[i])]" : "GSPD",
                           (pub ? pb.g[i] : nb.g) * asc(i))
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
        anders = dyn.budget_accel === :anderson
        hist = (; x = Vector{Float64}[], f = Vector{Float64}[], w = max.(abs.(value.(bps)), bfl))
        for it in 1:BUDGET_MAX_ITER
            _budget_targets!(dc, pp, btgt, resid_c, resid_g, resid_i)
            bcur = value.(bps)
            delta = btgt .- bcur
            rel = abs.(delta) ./ max.(abs.(bcur), bfl)
            dev = maximum(rel)
            ps.budget_iters, ps.budget_resid = it, dev
            ps.budget_worst = bnm[argmax(rel)]
            dev < dyn.current_rtol && break
            # stalled: 8 steps cutting under 30%; steps cut 84 to 98%, alike at 0.5-0.9 and 2-8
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
            mixed = false
            if anders
                # a step that doubles the best residual starts the mix afresh
                mixed = _anderson!(bps, hist, bcur, delta, aitken && dev <= 2 * best,
                                   dyn.current_rtol)
            else
                # alternate steps only, so rho is estimated from a plain step; at most 0.17
                fill!(rho, 0.0)
                rmax = 1 - 1 / BUDGET_STEP_CAP
                if aitken && it % 2 == 0 && byrow
                    for i in eachindex(rho)
                        rho[i] = dprev[i] != 0 ? clamp(delta[i] / dprev[i], 0.0, rmax) : 0.0
                    end
                elseif aitken && it % 2 == 0
                    r2 = sum(abs2, dprev)
                    fill!(rho, r2 > 0 ? clamp(sum(delta .* dprev) / r2, 0.0, rmax) : 0.0)
                end
                dprev .= delta
                for (i, p) in enumerate(bps)
                    set_value!(p, bcur[i] + delta[i] / (1 - rho[i]))
                end
            end
            stamp!()
            x0 = mixed ? start_value.(xs) : nothing
            st = _solve!(M, ps)
            if mixed && !_solved(st)
                # a mixed step that fails returns to the last solved point and steps plainly
                empty!(hist.x)
                empty!(hist.f)
                set_start_value.(xs, x0)
                foreach((p, b, f) -> set_value!(p, b + f), bps, bcur, delta)
                st = _solve!(M, ps)
            end
            st in (LOCALLY_SOLVED, OPTIMAL) || break
        end
        (fis_par || fis_pay || fis_itr) && st in (LOCALLY_SOLVED, OPTIMAL) &&
            (ps.fiscal_resid = fisdev(fisres()))
    end
    return st
end

# the steps Anderson mixes past the newest
const BUDGET_ANDERSON_DEPTH = 3

# an accelerated budget step moves at most this many times the plain step
const BUDGET_STEP_CAP = 20.0

"Set budgets `bps` to Anderson's step from `x` and residual `f`, scaled by h.w; whether it mixed."
function _anderson!(bps, h, x, f, mix, tol)
    xs, fs = x ./ h.w, f ./ h.w
    mix || (empty!(h.x); empty!(h.f))
    push!(h.x, xs)
    push!(h.f, fs)
    length(h.x) > BUDGET_ANDERSON_DEPTH + 1 && (popfirst!(h.x); popfirst!(h.f))
    step = length(h.x) >= 2 ? _anderson_step(stack(diff(h.x)), stack(diff(h.f)), fs, tol) : nothing
    nx = xs .+ something(step, fs)
    foreach((p, v, w) -> set_value!(p, v * w), bps, nx, h.w)
    return step !== nothing
end

"Anderson's step on differences `dx`, `df` and residual `fs`, at most a capped plain step."
function _anderson_step(dx, df, fs, tol)
    # a pivot under the fixed point's tolerance is the solves' noise, so its column is dropped
    F = qr(df, ColumnNorm())
    k = count(>=(tol), abs.(diag(F.R)))
    k == 0 && return nothing
    g = zeros(size(df, 2))
    g[F.p[1:k]] = UpperTriangular(F.R[1:k, 1:k]) \ (F.Q' * fs)[1:k]
    all(isfinite, g) || return nothing
    step = fs .- (dx .+ df) * g
    m, c = maximum(abs, step), BUDGET_STEP_CAP * maximum(abs, fs)
    return m > c ? step .* (c / m) : step
end

"The budget targets at the current solution, written into bt."
function _budget_targets!(dc, pp, bt, resid_c, resid_g, resid_i)
    (; bal, update_taxrev!, trv, fis_par, trf, trfsol, R, Rg, mm, inc_t, itr, Yinc, dyn, tyb, tyd,
       C, cbud, pub, pb, gov_scale, M, relv, relq, govint, af,
       inv_scale, pool_of, inv_ret, IVR, nvsc, nb, fis_ls, fisres, fscope, bshare, fis_pay,
       payf0, prop, realised, realg, gspd, dutysplit, nagent, ancsplit, ftxsc, dsteer,
       cbsplit, cbcol, cbx, sc, lagr, asc, alag) = dc
    (; t) = pp
    bal || update_taxrev!(trv)
    # the applied transfer, which an accelerated step moved past the last target
    fis_par && (trf .= [trfsol(ri) for ri in 1:R])
    k = 0
    for (ri, r) in enumerate(Rg)
        prop && break
        pcr = consumer_price(mm, r)
        inc_t && (itr[ri] = trf[ri] / _taxed!(dc, r, Yinc[r] * lagr[ri] * pcr);
                  _set_wedge!(mm, dyn, ri, tyb[ri], itr[ri]; tyd, kinks = dc.kinks))
        # re-evaluated, not repriced: the coupon and levy deflate at this price
        Ct, C[r] = _rule_target(dc, ri, r, t, pcr, true)
        pr = resid_c ? 1.0 : pcr
        bt[k += 1] = cbud(ri, cbsplit ? C[r] : Ct, pr, t) +
                     (cbsplit && !cbcol ? cbx(ri, Ct - C[r], pr, t) / value(M[:ANC]) : 0.0)
        cbsplit && cbcol && (bt[k += 1] = cbx(ri, Ct - C[r], pr, t))
    end
    # the residual category anchors base prices, so its site keeps base value
    gov(i, pg, g, dg) = resid_g ? _govbase(dyn, g * asc(i), dg * asc(i), gov_scale(i)) :
        _govfund(dyn, pg, g * asc(i), dg * asc(i), gov_scale(i), relv(relq.g[i]) * asc(i))
    nvx(i) = dyn.inventory_rule === :output ? alag(i) : asc(i)
    # the realised rule is the gross outlay, the anticipated deficit its gap to receipts
    net(i) = realised ? 0.0 : govint(i) - trv[i] - dsteer(i)
    if pub
        for ri in 1:R
            gv = gov(ri, value(M[:PG][Rg[ri]]), pb.g[ri], pb.dg[ri])
            # under the anchor scale the rule is written apart from the netted rest
            ancsplit && !bal && (bt[k += 1] = gv - ftxsc[ri])
            bal || realg || (bt[k += 1] = ancsplit ? net(ri) + ftxsc[ri] : gv + net(ri))
            sx = sc[ri]
            ibq = _invbase(dyn, true, af[ri], pb.di[ri] * sx,
                           inv_scale[pool_of(ri)])
            _check_ibud(_ibcheckq(dyn, ibq, pb.di[ri] * sx), t, Rg[ri], inv_ret)
            bt[k += 1] = resid_i ? ibq :
                _fund(dyn, value(M[:PINV][Rg[ri]]), ibq, pb.di[ri] * sx,
                      relv(relq.i[ri]) * sx)
        end
        for ri in IVR
            bt[k += 1] = _nbfund(dyn, value(M[:PNV][Rg[ri]]), pb.n[ri] * nvsc[ri] * nvx(ri),
                                 pb.dn[ri] * sc[ri], relv(relq.n[ri]) * sc[ri])
        end
    else
        gv = gov(1, value(M[:PG]), nb.g, nb.dg)
        ancsplit && !bal && (bt[k += 1] = gv - ftxsc[1])
        bal || realg || (bt[k += 1] = ancsplit ? net(1) + ftxsc[1] : gv + net(1))
        sx = asc(1)
        ibq = _invbase(dyn, false, nb.i * sx, nb.di * sx, inv_scale[1])
        _check_ibud(_ibcheckq(dyn, ibq, nb.di * sx), t, "the national investor")
        bt[k += 1] = resid_i ? ibq :
            _fund(dyn, value(M[:PINV]), ibq, nb.di * sx, relv(relq.i[1]) * sx)
        nb.n > 0 && (bt[k += 1] = _nbfund(dyn, value(M[:PNV]), nb.n * nvsc[1] * nvx(1),
                                          nb.dn * sx, relv(relq.n[1]) * sx))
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
function _seed_duty!(dc, pp, st; cap = BUDGET_MAX_ITER)
    (; gspd, gspdvar, dutysplit, nagent, stamp!, M, dyn, pub, pb, nb) = dc
    (; t, ps) = pp
    (gspd && t == 1 && st in (LOCALLY_SOLVED, OPTIMAL)) || return st
    sc = pub ? max.(pb.g, 1e-9) : [max(nb.g, 1e-9)]
    for it in 1:cap
        dv = dutysplit.(1:nagent)
        dev = maximum(abs.(dv .- value.(gspdvar.(1:nagent))) ./ sc)
        dev < dyn.current_rtol && break
        if it == cap
            @warn "period $t: spent duty not converged, residual $dev against current_rtol \
                $(dyn.current_rtol)"
            _kink!(dc, :upper, "steps", "spent_duty")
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
    (; fis_ls, fis_par, current_idx, trf, trfsol, R, inc_t, itr, Yinc, Rg, mm, lagr) = dc
    (; t) = pp
    if fis_ls || (fis_par && current_idx && t > 1)
        # the solved transfer, or the one an accelerated step moved past its target
        trf .= [trfsol(ri) for ri in 1:R]
        inc_t && (itr .= [trf[ri] / _taxed!(dc, Rg[ri], Yinc[Rg[ri]] * lagr[ri] *
                          consumer_price(mm, Rg[ri])) for ri in 1:R])
    end
end
