# build_model, agents: demands of every consumer and the auxiliary constraints.

"Owner and consuming household demands."
function _demand_households!(M, bld)
    (; R, Rg, Jr, opts, d, SK, payf, urfk, partf, NSK, S, kapf, sectk, PKE, trfx, chhq,
       kown, ctxrecv, urfac, htix, gu, n, hhlev, nfapaid, cbq, ftq, dsh, frentx, hfree,
       chhh, kcells, rsrc) = bld
    # each resource sector's endowment, to the owner of its capital
    PRES, RESV = rsrc === nothing ? (nothing, nothing) : (rsrc.PRES, rsrc.RESV)
    ron = rsrc === nothing ? falses(n) : rsrc.on
    (RA, PFX, PLS, LSC, LSCS, PK, KSC, KSCJ, DINT, CBUD, FTX, PL, HH, PDH, CSHK, PC, NFAI, SCL,
     CSC, TST, SNQ, GMQ, AUT) =
        _objs(M, :RA, :PFX, :PLS, :LSC, :LSCS, :PK, :KSC, :KSCJ, :DINT, :CBUD, :FTX, :PL, :HH,
                 :PDH, :CSHK, :PC, :NFAI, :SCL, :CSC, :TST, :SNQ, :GMQ, :AUT)
    for r in 1:R
        rr = Rg[r]
        J = Jr[rr]
        pfxq = _bs(d.borrow0_r[r], SCL, rr) + DINT[rr] - cbq(rr) - trfx(rr) - ftq(rr) -
               chhq(rr) + kown(rr) - ctxrecv(rr)
        nfapaid && (pfxq = pfxq + NFAI[rr])
        # the grandfathered permits' value, to the owner of the sector's capital
        frentx === nothing || (pfxq = pfxq + frentx(rr))
        # one good, so its quantity sets no price: a region saving nothing takes its value added
        fxd = d.savinv0_r[r] > 0 ? d.savinv0_r[r] : sum(d.l0[J]) + sum(d.kd0[J])
        fxd > 0 || refuse("$rr saves nothing and has no value added, so its owner household \
            has no scale; give it factor income or a saving in the table")
        if opts.skills
            @demand(M, RA[rr], begin
                @final_demand(PFX, fxd)
                [@endowment(PLS[rr, SK[k]],
                            payf[r] * sum(d.l0_skill[J, k]) * LSC[rr] * LSCS[rr, SK[k]] *
                            urfk(rr, k) * partf(rr, k)) for k in 1:NSK]...
                [@endowment(PK[S[j]], kapf[r] * kcells[j] * KSC[rr] * KSCJ[S[j]])
                 for j in J if sectk && d.kd0[j] > 0]...
                [@endowment(PKE[rr, 1], kapf[r] * sum(kcells[J]) * KSC[rr])
                 for _ in 1:1 if !sectk]...
                [@endowment(PRES[S[j]], rsrc.q(j) * RESV[S[j]]) for j in J if ron[j]]...
                @endowment(PFX, pfxq)
            end)
        else
            @demand(M, RA[rr], begin
                @final_demand(PFX, fxd)
                @endowment(PL[rr], payf[r] * sum(d.l0[J]) * LSC[rr] * urfac(rr) * partf(rr))
                [@endowment(PK[S[j]], kapf[r] * kcells[j] * KSC[rr] * KSCJ[S[j]])
                 for j in J if sectk && d.kd0[j] > 0]...
                [@endowment(PKE[rr, 1], kapf[r] * sum(kcells[J]) * KSC[rr])
                 for _ in 1:1 if !sectk]...
                [@endowment(PRES[S[j]], rsrc.q(j) * RESV[S[j]]) for j in J if ron[j]]...
                @endowment(PFX, pfxq)
            end)
        end
        # a household rebated the levy pays the grandfathered value out of it
        hhq = hfree === nothing ? 1 * cbq(rr) + hhlev(r) : 1 * cbq(rr) + hhlev(r) - hfree(rr)
        # the household levies a rebate returns as a lump sum
        (hl = chhh(r)) === 0 || (hhq = hhq + hl)
        # the affine propensity's autonomous quantities: its bundle over its fixed rate
        cmt = _committed(opts)
        aq = Dict{Int,Any}()
        if cmt
            ms = _perreg(opts.marginal_saving_rate, r)
            w = _bundle_weights(d, opts, r)
            foreach(i -> w[i] > 0 && (k = htix[(i, r)]; aq[i] = -M[:AQW][k] * AUT[rr] / ms), 1:n)
        end
        # one endowment per good: the committed quantity, the autonomous one beside it
        gend(i) = (g = d.gamma0[i, r] > 0 ? _bs(-d.gamma0[i, r] * gu[r] * CSHK[rr], CSC, rr) : 0;
                   haskey(aq, i) ? g + aq[i] : g)
        # the marginal quantities: benchmark spending past the LES and autonomous commitments
        snq(i) = (q = (d.cons0[i, r] - d.gamma0[i, r]) * gu[r]; cmt ? q - M[:AQB][htix[(i, r)]] : q)
        if opts.les && dsh !== nothing
            # every cell carries both legs, so a path can give any good a committed quantity
            ks = [htix[(i, r)] for i in 1:n if d.cons0[i, r] > 0]
            aqk = Dict(htix[(i, r)] => q for (i, q) in aq)
            @demand(M, HH[rr], begin
                [@final_demand(PDH[k], SNQ[k] * TST[k] * gu[r]) for k in ks]...
                [@endowment(PDH[k], _bs(-GMQ[k] * gu[r] * CSHK[rr], CSC, rr) + get(aqk, k, 0))
                 for k in ks]...
                @endowment(PFX, hhq)
            end)
        elseif opts.les
            @demand(M, HH[rr], begin
                [@final_demand(PDH[htix[(i, r)]], snq(i))
                 for i in 1:n if d.cons0[i, r] - d.gamma0[i, r] > 0]...
                [@endowment(PDH[htix[(i, r)]], gend(i))
                 for i in 1:n if d.gamma0[i, r] > 0 || haskey(aq, i)]...
                @endowment(PFX, hhq)
            end)
        else
            @demand(M, HH[rr], begin
                @final_demand(PC[rr], d.c0_r[r])
                @endowment(PFX, hhq)
            end)
        end
    end
end

"Government, investor and inventory demands."
function _demand_public!(M, bld)
    @boxed (; pub_regional, R, Rg, pb, trfx, chhrec, opts, ctx, ctxall, PDV, d, n, nb, chhq, S,
              gov0, inv0, invnt0, ibq, gdq, nbq, ftq, lshare, invlev, gfree) = bld
    @boxed (GOVT, PG, PFX, GDEF, DINT, FTX, INVEST, PINV, IBUD, STOCK, PNV, NBUD, PD, SCL, SCLN) =
        _objs(M, :GOVT, :PG, :PFX, :GDEF, :DINT, :FTX, :INVEST, :PINV, :IBUD, :STOCK, :PNV, :NBUD,
                 :PD, :SCL, :SCLN)
    if pub_regional
        for r in 1:R
            # budgets buy positive cells only, so a destocked cell comes back as an endowment
            gq = 1 * gdq(Rg[r]) - DINT[Rg[r]] + trfx(Rg[r]) + chhrec(r) +
                 (opts.tax_incidence == :source_region ? ftq(Rg[r]) + ctx(Rg[r]) :
                  (sum(ftq(x) for x in Rg) + ctxall()) * (pb.g[r] / sum(pb.g)))
            # the levy's recipient pays the grandfathered permits' value
            gfree === nothing || (gq = gq - gfree(r))
            @demand(M, GOVT[Rg[r]], begin
                @final_demand(PG[Rg[r]], pb.g[r])
                @endowment(PFX, gq)
                [@endowment(PDV[i, r], _bs(-d.gov_r[i, r], SCL, Rg[r]))
                 for i in 1:n if d.gov_r[i, r] < 0]...
            end)
            @demand(M, INVEST[Rg[r]], begin
                @final_demand(PINV[Rg[r]], pb.i[r])
                @endowment(PFX, iszero(lshare[r]) ? ibq(Rg[r]) : ibq(Rg[r]) + invlev(r))
                [@endowment(PDV[i, r], _bs(-d.inv_r[i, r], SCL, Rg[r]))
                 for i in 1:n if d.inv_r[i, r] < 0]...
            end)
            pb.n[r] > 0 || continue
            @demand(M, STOCK[Rg[r]], begin
                @final_demand(PNV[Rg[r]], pb.n[r])
                @endowment(PFX, 1 * nbq(Rg[r]))
                [@endowment(PDV[i, r], _bs(-d.invnt_r[i, r], SCL, Rg[r]))
                 for i in 1:n if d.invnt_r[i, r] < 0]...
            end)
        end
    else
        # a national import leg netting below zero is sold abroad, a release in foreign exchange
        gnat = 1 * gdq("") - sum(DINT[rr] for rr in Rg) + sum(trfx(rr) for rr in Rg) +
               sum(ftq(rr) for rr in Rg) +
               (opts.carbon_revenue == :household ? 0 : sum(chhq(rr) for rr in Rg)) + ctxall()
        @demand(M, GOVT, begin
            @final_demand(PG, nb.g)
            @endowment(PFX, gfree === nothing ? gnat : gnat - gfree(1))
            [@endowment(PD[S[i]], _bs(-gov0[i], SCLN)) for i in 1:n if gov0[i] < 0]...
            [@endowment(PFX, _bs(x, SCLN)) for x in (national_import_release(d.m_g0),) if x > 0]...
        end)
        @demand(M, INVEST, begin
            @final_demand(PINV, nb.i)
            @endowment(PFX, ibq(""))
            [@endowment(PD[S[i]], _bs(-inv0[i], SCLN)) for i in 1:n if inv0[i] < 0]...
            [@endowment(PFX, _bs(x, SCLN)) for x in (national_import_release(d.m_i0),) if x > 0]...
        end)
        if nb.n > 0
            @demand(M, STOCK, begin
                @final_demand(PNV, nb.n)
                @endowment(PFX, 1 * nbq(""))
                [@endowment(PD[S[i]], _bs(-invnt0[i], SCLN)) for i in 1:n if invnt0[i] < 0]...
                [@endowment(PFX, _bs(x, SCLN))
                 for x in (national_import_release(d.m_n0),) if x > 0]...
            end)
        end
    end
end

"Rest-of-world demands."
function _demand_row!(M, bld)
    (; keep_external, xagents, XRG, n, d, rg, scalar_fsav, regional, xabs, opts, NRG,
       S, xnest, XR, fxbig, nfapaid, Rg) = bld
    (FSAV, ROW, PD, XDS, PXR, PFX, ESUB_XW, ESUB_X, NFAI, SCLX) =
        _objs(M, :FSAV, :ROW, :PD, :XDS, :PXR, :PFX, :ESUB_XW, :ESUB_X, :NFAI, :SCLX)
    if keep_external && xagents
        # each agent holds its region's exports, the same forex buffer, and its lever share
        for rr in XRG
            JX = [i for i in 1:n if d.exp0[i] > 0 && rg(i) == rr]
            xr = sum(d.exp0[i] for i in 1:n if rg(i) == rr)
            w = xr / d.xtot
            lev = scalar_fsav ? FSAV * w :
                  !(regional && xabs) ? 0 :
                  opts.export_lever == :own ? (rr in NRG ? -FSAV[rr] : 0) :
                  -sum(FSAV[x] for x in NRG) * w
            nfapaid && (lev = lev - NFAI[rr])
            @demand(M, ROW[rr], begin
                [@final_demand(PD[S[i]], d.exp0[i] * XDS[rr]) for i in JX if !xnest]...
                [@final_demand(PXR[rr], sum(d.exp0[JX]) * XDS[rr]) for _ in 1:1 if xnest]...
                @final_demand(PFX, FX_ENDOWMENT * xr)
                @endowment(PFX, _bs((1 + FX_ENDOWMENT) * xr, SCLX) + lev)
            end, elasticity = ESUB_XW[rr])
        end
    elseif keep_external
        rq = _bs(d.xtot + fxbig, SCLX)
        rowq = scalar_fsav ? rq + FSAV : regional && xabs ? rq - sum(FSAV[x] for x in NRG) : rq
        nfapaid && (rowq = rowq - sum(NFAI[x] for x in Rg))
        @demand(M, ROW, begin
            [@final_demand(PD[S[i]], d.exp0[i] * XDS[rg(i)])
             for i in 1:n if d.exp0[i] > 0 && !xnest]...
            [@final_demand(PXR[rr], sum(d.exp0[i] for i in 1:n if rg(i) == rr && d.exp0[i] > 0) *
                                    XDS[rr]) for rr in XR]...
            @final_demand(PFX, fxbig)
            @endowment(PFX, rowq)
        end, elasticity = ESUB_X)
    end
end

"Wage-curve, participation and passive-supply constraints."
function _constrain_wages!(M, bld)
    (; by_skill, BRG, NSK, taxwedge, SK, wdef, U0, ridx, opts, d, Jr, u0, part, partk, partm,
       wpeg, PRG, pasel, fis_itr, itr, betam) = bld
    (URS, PLS, TAXW, WINT, SIGMA, BETA, PL, UR, PART, ELS, TYR, SCLA) =
        _objs(M, :URS, :PLS, :TAXW, :WINT, :SIGMA, :BETA, :PL, :UR, :PART, :ELS, :TYR, :SCLA)
    # the real wage per efficiency unit
    wdfa(r) = _bs(wdef(r), SCLA, r)
    # the in-solve instrument moves the net wage beyond the rate TAXW carries
    taxw(r) = fis_itr ? TAXW[r] * (1 - TYR[r] - itr(r)) / (1 - TYR[r]) : TAXW[r]
    if by_skill
        for r in BRG, k in 1:NSK
            if isinf(betam[ridx(r), k])
                # beta = Inf: the rate holds at ur0 and the wage clears the market
                @aux_constraint(M, URS[r, SK[k]],
                    MPSGE.get_variable(URS[r, SK[k]]) - U0[ridx(r), k])
            elseif taxwedge
                @aux_constraint(M, URS[r, SK[k]],
                    PLS[r, SK[k]] * taxw(r) - WINT[r, SK[k]] * wdef(r)^SIGMA[r, SK[k]] *
                        (MPSGE.get_variable(URS[r, SK[k]]) / U0[ridx(r), k])^(-BETA[r, SK[k]]))
            else
                @aux_constraint(M, URS[r, SK[k]],
                    PLS[r, SK[k]] - WINT[r, SK[k]] * wdef(r)^SIGMA[r, SK[k]] *
                        (MPSGE.get_variable(URS[r, SK[k]]) / U0[ridx(r), k])^(-BETA[r, SK[k]]))
            end
        end
    else
        for r in BRG
            wagevar = opts.skills ?
                sum(PLS[r, k] * sum(d.l0_skill[Jr[r], findfirst(==(k), SK)]) for k in SK) /
                sum(d.l0[Jr[r]]) : PL[r]
            if isinf(betam[ridx(r), 1])
                @aux_constraint(M, UR[r], MPSGE.get_variable(UR[r]) - u0(r))
            elseif taxwedge
                @aux_constraint(M, UR[r],
                    wagevar * taxw(r) - WINT[r] * wdef(r)^SIGMA[r] *
                              (MPSGE.get_variable(UR[r]) / u0(r))^(-BETA[r]))
            else
                @aux_constraint(M, UR[r],
                    wagevar - WINT[r] * wdef(r)^SIGMA[r] *
                              (MPSGE.get_variable(UR[r]) / u0(r))^(-BETA[r]))
            end
        end
    end
    if partk
        for r in BRG, k in 1:NSK
            @aux_constraint(M, PART[r, SK[k]],
                MPSGE.get_variable(PART[r, SK[k]]) -
                (PLS[r, SK[k]] / wdfa(r))^partm[ridx(r), k])
        end
    elseif part
        for r in BRG
            @aux_constraint(M, PART[r],
                MPSGE.get_variable(PART[r]) -
                (wpeg(r) / wdfa(r))^_perreg(opts.part_elasticity, ridx(r)))
        end
    end
    # elastic passive supply: the scale holds the benchmark real wage PL = wdef
    if !isempty(PRG) && pasel
        for r in PRG
            if opts.skills
                for k in SK
                    @aux_constraint(M, ELS[r, k], PLS[r, k] - wdfa(r))
                end
            else
                @aux_constraint(M, ELS[r], PL[r] - wdfa(r))
            end
        end
    end
end

"Foreign-savings constraints: the price peg or the net-lending target."
function _constrain_fsav!(M, bld)
    @boxed (; Rg, Jr, cet, S, d, pdv, R, dest, cetix, opts, SK, payf, urfkv, NSK, partv, kinc,
              ownsplit, CAPS, IVRG, trfv, chhq, ctxrecvv, scalar_fsav, n, regional, ca_target, wpeg,
              cpi, NRG, keep_external, abspeg, res_r, nfapaid, ibq, cbq, gdq, nbq, ftq, catq, partk,
              kincf) = bld
    @boxed (PD, Y, PDR, PLS, LSCS, PL, LSC, KOWN, RATION, CBUD, GDEF, DINT, IBUD, NBUD, FTX,
            FSAV, CATGT, PFX, NFAI) =
        _objs(M, :PD, :Y, :PDR, :PLS, :LSCS, :PL, :LSC, :KOWN, :RATION, :CBUD, :GDEF, :DINT,
                 :IBUD, :NBUD, :FTX, :FSAV, :CATGT, :PFX, :NFAI)
    # a region's factor income and rents, the receipts side of its net lending
    function nlinc(rr; hom = false)
        r = findfirst(==(rr), Rg)
        J = Jr[rr]
        # the rent rides the supplied legs, which the transformation moves off their base split
        outval(j) = !cet ? PD[S[j]] * d.x0[j] :
            sum(pdv(j, x) * -compensated_demand(N; depth = 0) for x in 1:R if dest[j, x] > 0
                for N in MPSGE.netputs(Y[S[j]], PDR[cetix[(j, x)]]) if N isa MPSGE.Output;
                init = 0)
        inc = (partk ?
               sum(PLS[rr, SK[k]] * (payf[r] * sum(d.l0_skill[J, k])) *
                   LSCS[rr, SK[k]] * urfkv(rr, k) * partv(rr, k) for k in 1:NSK) * LSC[rr] :
               (opts.skills ?
                sum(PLS[rr, SK[k]] * (payf[r] * sum(d.l0_skill[J, k])) *
                    LSCS[rr, SK[k]] * urfkv(rr, k) for k in 1:NSK) :
                PL[rr] * (payf[r] * sum(d.l0[J])) * urfkv(rr, 1)) * LSC[rr] * partv(rr)) +
              kincf(rr) + (ownsplit ? MPSGE.get_variable(KOWN[rr]) : 0) +
              sum(MPSGE.get_variable(RATION[S[j]]) * outval(j) * Y[S[j]]
                  for j in J if S[j] in CAPS; init = 0)
        return !nfapaid ? inc : hom ? inc + PFX * NFAI[rr] : inc + NFAI[rr]
    end
    # a region's net lending: factor income and rents less every budget its agents spend
    function netlend(rr, lever; hom = false)
        inc = nlinc(rr; hom)
        spend = cbq(rr) + gdq(rr) - DINT[rr] + ibq(rr) + (rr in IVRG ? nbq(rr) : 0) +
                trfv(rr) + ftq(rr) + chhq(rr) + ctxrecvv(rr) + lever
        return hom ? inc - PFX * spend : inc - spend
    end
    # the external account's index: the wage, or the consumption-weighted output price
    openidx() = opts.external.numeraire == :wage ?
        sum(PL[r] * sum(d.l0[Jr[r]]) for r in Rg) / sum(d.l0) :
        sum(sum(d.cons0[i, :]) / sum(d.cons0) * PD[S[i]] for i in 1:n if sum(d.cons0[i, :]) > 0)
    if scalar_fsav
        @aux_constraint(M, FSAV, openidx() - 1)
    elseif regional && !ca_target
        # one peg per non-residual region, against the residual's own index
        idx(rr) = opts.external.numeraire == :wage ? wpeg(rr) : cpi(rr)
        for rr in NRG
            @aux_constraint(M, FSAV[rr], idx(rr) - (abspeg ? 1 : idx(Rg[res_r])))
        end
    elseif regional
        # the lever clears net foreign lending onto the target instead of pegging the index
        for rr in NRG
            @aux_constraint(M, FSAV[rr],
                            netlend(rr, MPSGE.get_variable(FSAV[rr]); hom = true) - PFX * catq(rr))
        end
    end
    return (; nlinc, netlend, openidx)
end

"Capital-ownership transfer and corporate-tax constraints."
function _constrain_ownership!(M, bld)
    (; ownsplit, Rg, R, CTG, resid, corp, ridx) = bld
    kinc = bld.kincf                 # with the grandfathered permits' value where given
    (KOWN, OWN, CTX) = _objs(M, :KOWN, :OWN, :CTX)
    if ownsplit
        for rr in Rg
            @aux_constraint(M, KOWN[rr], MPSGE.get_variable(KOWN[rr]) -
                (sum(OWN[rr, Rg[x]] * kinc(Rg[x]) for x in 1:R) - kinc(rr)))
        end
    end
    # the owner's own rate on the corporate income it receives, or the source's on its own
    for x in CTG
        kbase = resid && ownsplit ? sum(OWN[x, y] * corp.kappa[ridx(y)] * kinc(y) for y in Rg) :
                corp.kappa[ridx(x)] * kinc(x)
        @aux_constraint(M, CTX[x], MPSGE.get_variable(CTX[x]) - corp.tc[ridx(x)] * kbase)
    end
end

"The stock against the held return, and the investment the stock sets."
function _constrain_capital!(M, bld)
    (; kret, kss, opts, d, R, Rg, pub_regional, nb) = bld
    kret || kss || return
    (KSC, RET, PK, PINV, IA, ISS, IRE, IXL, IAD, SCL, SCLN) =
        _objs(M, :KSC, :RET, :PK, :PINV, :IA, :ISS, :IRE, :IXL, :IAD, :SCL, :SCLN)
    pb = public_budgets(d, opts)
    pinv(rr) = pub_regional ? PINV[rr] : PINV
    k(rr) = MPSGE.get_variable(KSC[rr])
    if kret
        # scaled to value units, as the market rows are
        kv = [sum(d.kd0[sectors_in(d, r)]) for r in 1:R]
        if opts.capital_market === :national
            w = pub_regional ? pb.i : ones(R)
            @aux_constraint(M, KSC[Rg[1]],
                (sum(w[r] * RET[Rg[r]] * pinv(Rg[r]) for r in 1:R) / sum(w) - PK) * sum(kv))
            for r in 2:R
                @aux_constraint(M, KSC[Rg[r]], k(Rg[r]) - k(Rg[1]))
            end
        else
            for r in 1:R
                @aux_constraint(M, KSC[Rg[r]], (RET[Rg[r]] * pinv(Rg[r]) - PK[Rg[r]]) * kv[r])
            end
        end
    end
    kss || return
    net = pb.i .- pb.di
    if !kret
        for r in 1:R
            rr = Rg[r]
            @aux_constraint(M, ISS[rr],
                IA[rr] - (net[r] * KSC[rr] * ((1 - IAD[rr]) * IXL[rr] +
                          IAD[rr] * (PK[rr] / PINV[rr])^IRE[rr]) + _bs(pb.di[r], SCL, rr)) /
                     pb.i[r])
        end
    elseif pub_regional
        for r in 1:R
            @aux_constraint(M, ISS[Rg[r]],
                IA[Rg[r]] - (net[r] * k(Rg[r]) + _bs(pb.di[r], SCL, Rg[r])) / pb.i[r])
        end
    else
        om = net ./ sum(net)
        @aux_constraint(M, ISS,
            IA - (_bs(nb.di, SCLN) + (nb.i - nb.di) * sum(om[r] * k(Rg[r]) for r in 1:R)) / nb.i)
    end
    return
end

"Each region's net-lending row, under regional public agents."
function _net_lending(M, bld)
    (; R, pub_regional, regional, res_r, Rg, fixed_rer, keep_external, NRG, netlend) = bld
    (FSAV,) = _objs(M, :FSAV)
    nl = Any[nothing for _ in 1:R]
    if pub_regional
        fsavv(r) = !regional ? 0 :
                   r != res_r ? MPSGE.get_variable(FSAV[Rg[r]]) :
                   fixed_rer && keep_external ? 0 :
                   -sum(MPSGE.get_variable(FSAV[x]) for x in NRG)
        for r in 1:R
            nl[r] = netlend(Rg[r], fsavv(r))
        end
    end
    return (; nl)
end

"The auxiliary ETS permit price against its cap."
function _constrain_ets!(M, bld)
    @boxed (; etsaux, S, pdv, d, fuelled, n, ccarb, cet, R, dest, cetix, cbout, impc, etstot,
              seg) = bld
    @boxed (Y, PDR, ETSP, ETSCAP, MIA, EMFO, EMFC) =
        _objs(M, :Y, :PDR, :ETSP, :ETSCAP, :MIA, :EMFO, :EMFC)
    # the emission factors, read as variables in the row
    efv(P, j) = P === nothing ? nothing : MPSGE.get_variable(P[S[j]])
    # with households, the row reads their legs once the model is built
    if etsaux && seg.K == 0 && !bld.opts.carbon_hh
        # inputs only: the sector's own-output netput would otherwise net off its purchase
        cdx(i, j) = sum(compensated_demand(N; depth = 0)
                        for N in MPSGE.netputs(Y[S[j]], pdv(i, d.region_of[j]))
                        if N isa MPSGE.Input; init = 0) * Y[S[j]]
        fcells = fuelled ? [(i, j) for j in 1:n, i in 1:n if ccarb[i, j] > 0] : Tuple{Int,Int}[]
        # the transformation supplies the destination legs, so the row counts their sum
        xsup(j) = !cet ? Y[S[j]] :
            sum(-compensated_demand(N; depth = 0) for r in 1:R if dest[j, r] > 0
                for N in MPSGE.netputs(Y[S[j]], PDR[cetix[(j, r)]]) if N isa MPSGE.Output;
                init = 0) * Y[S[j]] / d.x0[j]
        # normalised by benchmark emissions, so the row sits at the scale of every other
        row = (MPSGE.get_variable(ETSCAP) -
               sum(_bs(cbout[j] * xsup(j), efv(EMFO, j)) for j in 1:n if cbout[j] > 0;
                   init = 0.0) -
               sum(_bs(ccarb[i, j] * cdx(i, j), efv(EMFC, j)) for (i, j) in fcells; init = 0) -
               sum(_bs(impc[j] * MIA[S[j]], efv(EMFC, j)) for j in 1:n if impc[j] > 0;
                   init = 0)) / etstot
        @aux_constraint(M, ETSP, _ets_scaled(bld.opts, row))
    end
end

"Capacity rationing against the output caps."
function _constrain_capacity!(M, bld)
    (; CAPS, d, S) = bld
    (RATION, XCAP, Y) = _objs(M, :RATION, :XCAP, :Y)
    for s in CAPS
        # Scaled by base output so the row is in value units.
        @aux_constraint(M, RATION[s],
            (MPSGE.get_variable(XCAP[s]) - Y[s]) * d.x0[findfirst(==(s), S)])
    end
end

"The fiscal instrument against real government spending."
function _constrain_fiscal!(M, bld)
    (; fis_ty, fis_tc, fis_ls, fis_kap, pub_regional, fscope, R, Rg, pb, nb, fis_itr) = bld
    (TRF, TKX, FSC, GA, GSC, ITR) = _objs(M, :TRF, :TKX, :FSC, :GA, :GSC, :ITR)
    # the scale or the lump sum clears real government to its target in the solve
    if fis_ty || fis_tc || fis_ls || fis_kap || fis_itr
        inst(r) = fis_ls ? TRF[r] : fis_kap ? TKX[r] : fis_itr ? ITR[r] : FSC[r]
        if pub_regional
            if fscope == :regional
                for r in 1:R
                    @aux_constraint(M, inst(Rg[r]), (GA[Rg[r]] - GSC[Rg[r]]) * pb.g[r])
                end
            else
                @aux_constraint(M, fis_ls ? TRF : fis_kap ? TKX : fis_itr ? ITR : FSC,
                    sum((GA[Rg[r]] - GSC[Rg[r]]) * pb.g[r] for r in 1:R))
            end
        else
            @aux_constraint(M, fis_ls ? TRF : fis_kap ? TKX : fis_itr ? ITR : FSC,
                            (GA - GSC) * nb.g)
        end
    end
end

"The solved deficit: the net nominal outlay at the lagged-priced rule, or real spending."
function _constrain_deficit!(M, bld)
    @boxed (; gsolve, realg, ancon, pub_regional, Rg, R, pb, nb, d, n, pdv, S, gov0) = bld
    gsolve || return
    @boxed (GDEF, GRULE, GSC, GSPD, PG, GA, ANC, PD, GSTEER, SCL, SCLN, PFX) =
        _objs(M, :GDEF, :GRULE, :GSC, :GSPD, :PG, :GA, :ANC, :PD, :GSTEER, :SCL, :SCLN, :PFX)
    rule(x) = ancon ? ANC * x : x
    spent(e, rr) = GSPD === nothing ? e : e - (pub_regional ? GSPD[rr] : GSPD)
    if pub_regional && realg
        for r in 1:R
            rr = Rg[r]
            @aux_constraint(M, GDEF[rr], spent(PG[rr] * (GA[rr] - GSC[rr]) * pb.g[r], rr))
        end
    elseif pub_regional
        for r in 1:R
            rr = Rg[r]
            @aux_constraint(M, GDEF[rr], spent(PG[rr] * GA[rr] * pb.g[r] -
                sum(pdv(i, r) * _bs(-d.gov_r[i, r], SCL, rr) for i in 1:n if d.gov_r[i, r] < 0;
                    init = 0) -
                rule(GRULE[rr]) + GSTEER[rr], rr))
        end
    elseif realg
        @aux_constraint(M, GDEF, spent(PG * (GA - GSC) * nb.g, ""))
    else
        rel = sum(PD[S[i]] * _bs(-gov0[i], SCLN) for i in 1:n if gov0[i] < 0; init = 0)
        x = national_import_release(d.m_g0)
        x > 0 && (rel = rel + PFX * _bs(x, SCLN))
        @aux_constraint(M, GDEF, spent(PG * GA * nb.g - rel - rule(GRULE) + GSTEER, ""))
    end
    return
end
