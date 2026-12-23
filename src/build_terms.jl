# build_model, tax, duty and income terms the netputs and budgets read.

"Tax, wedge and fiscal-instrument terms the netputs levy."
function _tax_terms(M, bld)
    @boxed (; fscope, d, fis_ls, ridx, opts, fis_ty, S, rg, fis_tc, pub_regional, nb, Rg, pb, R,
              etsaux, cbout, etsnrm, pdv, CAPS, outv, dests, payactive, payf, lb0, SK, kapactive,
              tkx, kapf, augment, tyheld, etsx, free, permw) = bld
    @boxed (FSC, TRF, ty, tc, tg, ti, GOVT, ETSP, CTAX, HH, RA, RATION, PTX, PHIL, PHILS, PHIK,
            EMFO) = _objs(M, :FSC, :TRF, :ty, :tc, :tg, :ti, :GOVT, :ETSP, :CTAX, :HH, :RA,
                          :RATION, :PTX, :PHIL, :PHILS, :PHIK, :EMFO)
    # FSC scales ty by producing region and tc by consuming region, or surcharges them
    fsc(r) = fscope == :regional ? FSC[r] : FSC
    # one national lump sum is drawn from the regions by base rule income
    bshare = d.bhi_r ./ sum(d.bhi_r)
    trfx(rr) = !fis_ls || fscope == :regional ? TRF[rr] : TRF * bshare[ridx(rr)]
    trfv(rr) = !fis_ls ? TRF[rr] :
               fscope == :regional ? MPSGE.get_variable(TRF[rr]) :
               MPSGE.get_variable(TRF) * bshare[ridx(rr)]
    addf = opts.fiscal_tax_form == :additive
    # under :additive the instrument less one is the surcharge in ad-valorem points
    tyr(j) = !fis_ty ? ty[S[j]] :
             addf ? ty[S[j]] + fsc(rg(j)) - 1 :
             tyheld[j] ? ty[S[j]] * fsc(rg(j)) + d.tax_floor0[j] / d.x0[j] * (1 - fsc(rg(j))) :
             ty[S[j]] * fsc(rg(j))
    tcr(r) = !fis_tc ? tc[r] : addf ? tc[r] + fsc(r) - 1 : tc[r] * fsc(r)
    # the public wedges keep their benchmark ratio to the household rate the instrument moves
    pubr(t, t0, r) = !fis_tc || t0 == 0 || (addf && d.tc0[ridx(r)] == 0) ? t :
                     addf ? t * tcr(r) / tc[r] : t * fsc(r)
    tgr(r) = pubr(tg[r], d.tg0[ridx(r)], r)
    tir(r) = pubr(ti[r], d.ti0[ridx(r)], r)
    tgn = pub_regional ? 0.0 : _per_base(sum(public_take(d.tg0, d.gov_r, d.m_g0)), nb.g,
                                         "the national government's purchase tax")
    tin = pub_regional ? 0.0 : _per_base(sum(public_take(d.ti0, d.inv_r, d.m_i0)), nb.i,
                                         "the national investment purchase tax")
    natw(t) = t == 0 ? Tax[] : govtax(pubr(t, t, Rg[1]), Rg[1])

    # Pooled shares sum back to the single national wedge, so the rate is unchanged.
    govtax(rate, r) = !pub_regional ? [Tax(GOVT, rate)] :
        opts.tax_incidence == :source_region ? [Tax(GOVT[r], rate)] :
        [Tax(GOVT[Rg[x]], rate * (pb.g[x] / sum(pb.g))) for x in 1:R]
    hhrev = opts.carbon_revenue == :household
    # a permit's levy under permit_revenue = :cap_share: the regions' recipients by its cap's shares
    permtax(rate, w) = [Tax(hhrev ? HH[Rg[x]] : GOVT[Rg[x]], rate * w[x]) for x in 1:R if w[x] > 0]
    capw(j) = permw === nothing ? nothing : permw.sec[j]
    # a sector's carbon levy at `rate`: the cap's shares, its household, or where taxes go
    sectax(j, rate) = (w = capw(j)) !== nothing ? permtax(rate, w) :
                      hhrev ? [Tax(HH[rg(j)], rate)] : govtax(rate, rg(j))
    # a region's household or government levy at `rate`, as the household's own is routed
    hhtaxes(ri, rate) = permw !== nothing && (w = permw.hh[ri]) !== nothing ?
                        permtax(rate, w) : hhrev ? [Tax(HH[Rg[ri]], rate)] : govtax(rate, Rg[ri])
    # dividing by the leg's own price makes the residual levy specific, as the fuel legs are
    function ctaxes(j, r)
        opts.carbon == :none && return Tax[]
        x = etsx(j)
        rate = _free_disc(free, j, _bs(x !== nothing ? x * (cbout[j] / d.x0[j] / etsnrm) :
                                         CTAX[S[j]], EMFO, S[j]) / pdv(j, r))
        capw(j) === nothing || return permtax(rate, capw(j))
        return !etsaux && opts.carbon_revenue == :household ?
               [Tax(HH[rg(j)], rate)] : govtax(rate, rg(j))
    end
    # output-based or refunded free permits: a subsidy on output, paid by the levy's recipient
    freetax(j, r) = free === nothing || (q = free.sub(j)) === nothing ? Tax[] :
                    sectax(j, -q / pdv(j, r))
    prodtaxes(j, r) = [govtax(tyr(j), rg(j));
                       (S[j] in CAPS ? [Tax(RA[rg(j)], RATION[S[j]])] : Tax[]);
                       ctaxes(j, r);
                       freetax(j, r)]
    outlegs(j) = [(pdv(j, r), outv(j, r), prodtaxes(j, r)) for r in dests(j)]
    # payroll wedge on the labour legs: quantity is take-home, the tax restores gross cost
    paytaxes(j) = payactive ? govtax(PTX[rg(j)], rg(j)) : Tax[]
    plq(j, k) = (payactive ? payf[d.region_of[j]] * lb0(j, k) : lb0(j, k)) / PHIL[S[j]] /
                (opts.skills ? PHILS[S[j], SK[k]] : 1)
    payrp0(j) = payactive ? 1 / payf[d.region_of[j]] : 1
    payrp(j, k) = !augment ? payrp0(j) :
                  opts.skills ? payrp0(j) * PHIL[S[j]] * PHILS[S[j], SK[k]] :
                  payrp0(j) * PHIL[S[j]]
    # capital wedge on the capital legs: quantity is net, the tax restores the gross rental
    kaptaxes(j) = kapactive ? govtax(tkx(rg(j)), rg(j)) : Tax[]
    kaprp0(j) = kapactive ? 1 / kapf[d.region_of[j]] : 1
    kaprp(j) = augment ? kaprp0(j) * PHIK[S[j]] : kaprp0(j)
    kq(j) = kapf[d.region_of[j]] * bld.kcells[j] / PHIK[S[j]]
    return (; trfx, trfv, tcr, tgr, tir, tgn, tin, natw, govtax, prodtaxes, outlegs, paytaxes,
              plq, payrp, kaptaxes, kaprp, kq, sectax, hhtaxes)
end

"Tariff and extra-system import duty rates, checked."
function _declare_duties!(M, bld)
    (; opts, S, Rg, d, in_scope, n, scope, miv, keep_external, govtax, pub_regional) = bld
    TK = sort(collect(keys(opts.tariff)))
    if opts.armington != :none
        gq, iq = public_cells(d.gov_r, pub_regional), public_cells(d.inv_r, pub_regional)
        for (sn, rbn) in TK
            i = findfirst(==(sn), S)
            i === nothing && refuse("tariff origin sector $sn not in data")
            rb = findfirst(==(rbn), Rg)
            rb === nothing && refuse("tariff destination region $rbn not in data")
            d.region_of[i] == rb &&
                refuse("tariff on ($sn, $rbn) is a duty on $rbn's own output; a tariff is \
                    levied on imports, so the origin and buying regions must differ")
            flow = (in_scope(:intermediate) ?
                    sum(d.Z0[i, j] for j in 1:n if d.region_of[j] == rb; init = 0.0) : 0.0) +
                   sum(on ? max(v[i, rb], 0.0) : 0.0
                       for (v, on) in ((d.cons0, in_scope(:consumption)),
                                       (gq, in_scope(:government)),
                                       (iq, in_scope(:investment)),
                                       (d.invnt_r, in_scope(:inventory))))
            flow > 0 ||
                refuse("tariff on ($sn, $rbn) has no origin nest to be levied on: no demand \
                    in $rbn routed through one buys $sn. armington_scope = $scope sets \
                    which demand is routed.")
        end
    end
    has_tariff = opts.armington != :none && !isempty(TK)
    if has_tariff
        @parameters(M, begin
            TARIFF[TK], 0, (description = "Armington import duty rate")
        end)
        for k in TK
            set_value!(TARIFF[k], opts.tariff[k])
        end
    end
    MDK = sort(collect(keys(opts.import_duty)))
    for sn in MDK
        i = findfirst(==(sn), S)
        i === nothing && refuse("import_duty sector $sn not in data")
        miv[i] ||
            refuse("import_duty on $sn has no import nest to move quantities: give the \
                sector a positive esub_imp, extra-system imports and intermediate inputs, \
                under production = :klems residual ones")
    end
    for sn in sort!(collect(keys(opts.carbon_import_content)))
        c = opts.carbon_import_content[sn]
        i = findfirst(==(sn), S)
        i === nothing && refuse("carbon_import_content sector $sn not in data")
        c >= 0 || refuse("carbon_import_content on $sn is negative")
        opts.carbon_levy == :fuel ||
            refuse("carbon_import_content puts the carbon of $sn's extra-system imports on \
                the fuel basis, which carbon_levy = :output does not price; set \
                carbon_levy = :fuel")
        keep_external && miv[i] ||
            refuse("carbon_import_content on $sn has no import nest to abate on: give the \
                sector a positive esub_imp, extra-system imports and intermediate inputs, \
                under production = :klems residual ones")
        sum(@view d.qcarb[:, i]) + c * d.imp0[i] <= d.co2[i] ||
            refuse("carbon_import_content on $sn exceeds its measured emissions net of the \
                fuel account, at most \
                $((d.co2[i] - sum(@view d.qcarb[:, i])) / d.imp0[i]) per unit of import value")
    end
    if !isempty(MDK)
        @parameters(M, begin
            MDUTY[MDK], 0, (description = "Extra-system import duty rate")
        end)
        for sn in MDK
            set_value!(MDUTY[sn], opts.import_duty[sn])
        end
    end
    mduty(j) = !isempty(MDK) && haskey(opts.import_duty, S[j]) ?
        govtax(MDUTY[S[j]], Rg[d.region_of[j]]) : Tax[]
    return (; has_tariff, mduty)
end

"Border carbon duty and the fuel and import carbon levies."
function _declare_border!(M, bld)
    (; d, opts, Rg, govtax, etsaux, etsnrm, cb0, S, pdv, rg, impc, has_tariff, etsx, etsb,
       free, sectax) = bld
    (ETSP, CFUEL, HH, PWM, TARIFF, EMFC, EMFB) =
        _objs(M, :ETSP, :CFUEL, :HH, :PWM, :TARIFF, :EMFC, :EMFB)
    # ad-valorem border duty CBAMP * base_i / x0_i per cell
    CBK = cbam_cells(d, opts)
    if !isempty(CBK)
        @parameters(M, begin
            CBAMP, 0, (description = "Border carbon price per kg of the basket")
        end)
    end
    cbset = Set((i, Rg[rb]) for (i, rb) in CBK)
    cbamtax(i, rbn) = (i, rbn) in cbset ?
        govtax(_bs((etsb !== nothing ? etsb / etsnrm : CBAMP) * (cb0[i] / d.x0[i]), EMFB, S[i]),
               rbn) :
        Tax[]
    ccarb = opts.carbon_levy == :fuel ? fuel_content(d, opts) : zeros(0, 0)
    fuelled = opts.carbon_levy == :fuel && opts.carbon != :none
    # dividing by the leg's own price makes the levy specific: one price per kg at any price
    function fueltax(i, j)
        (!fuelled || ccarb[i, j] <= 0) && return Tax[]
        x = etsx(j)
        rate = _free_disc(free, j, _bs((x !== nothing ? x / etsnrm : CFUEL[S[j]]) *
                                       ccarb[i, j], EMFC, S[j]) / pdv(i, d.region_of[j]))
        return sectax(j, rate)
    end
    # dividing by the world price prices the bundle's carbon per unit of its volume
    function impcarb(j)
        (!fuelled || impc[j] <= 0) && return Tax[]
        x = etsx(j)
        rate = _free_disc(free, j, _bs((x !== nothing ? x / etsnrm : CFUEL[S[j]]) *
                                       (impc[j] / d.imp0[j]), EMFC, S[j]) / PWM[S[j]])
        return sectax(j, rate)
    end
    # The buying region is where a duty is raised, so tax_incidence routes it.
    dutytax(i, rbn) = [(has_tariff && haskey(opts.tariff, (S[i], rbn)) ?
                        govtax(TARIFF[(S[i], rbn)], rbn) : Tax[]); cbamtax(i, rbn)]
    return (; ccarb, fuelled, fueltax, impcarb, dutytax)
end

"Wage deflators, labour-supply factors and the transfer terms of the budgets."
function _incomes(M, bld)
    @boxed (; Rg, d, pdv, n, opts, htix, Jr, SK, beh, pasel, u0, by_skill, U0, ridx, part, partk,
              regional, res_r, fixed_rer, keep_external, NRG, ownsplit, CTG, corptax, resid,
              lshare) = bld
    @boxed (PDH, PC, PLS, PL, ELS, UR, URS, PART, FSAV, KOWN, CTX, OWN, PFX) =
        _objs(M, :PDH, :PC, :PLS, :PL, :ELS, :UR, :URS, :PART, :FSAV, :KOWN, :CTX, :OWN, :PFX)
    # the LES basket's weights: parameters where demand shifters may move them
    cpw = opts.les ? get(MPSGE.object_dict(M), :CPW, nothing) : nothing
    th(i, ri) = cpw === nothing || !haskey(htix, (i, ri)) ? d.theta_r[i, ri] : cpw[htix[(i, ri)]]
    cpi(r) = (ri = findfirst(==(r), Rg); ms = cons_import_share(d, opts, ri);
        dom = sum(th(i, ri) * pdv(i, ri) for i in 1:n if d.theta_r[i, ri] > 0);
        iszero(ms) ? dom : (1 - ms) * dom + ms * PFX)
    # the index the labour block deflates wages by, :cpi being the one above
    wdef(r) = opts.labour.deflator == :cpi ? cpi(r) :
        opts.les ? (ri = findfirst(==(r), Rg);
                    sum(th(i, ri) * PDH[htix[(i, ri)]] for i in 1:n if d.theta_r[i, ri] > 0)) :
        PC[r]
    wpeg(r) = opts.skills ?
        sum(PLS[r, k] * sum(d.l0_skill[Jr[r], findfirst(==(k), SK)]) for k in SK) /
        sum(d.l0[Jr[r]]) : PL[r]
    els(r, k) = opts.skills ? ELS[r, SK[k]] : ELS[r]
    urfac(r) = !beh(r) ? (pasel ? ELS[r] : 1) : (1 - UR[r]) / (1 - u0(r))
    urfk(r, k) = !beh(r) ? (pasel ? els(r, k) : 1) :
        by_skill ? (1 - URS[r, SK[k]]) / (1 - U0[ridx(r), k]) : urfac(r)
    urfkv(r, k) = !beh(r) ? (pasel ? MPSGE.get_variable(els(r, k)) : 1) :
        by_skill ?
        (1 - MPSGE.get_variable(URS[r, SK[k]])) / (1 - U0[ridx(r), k]) :
        (1 - MPSGE.get_variable(UR[r])) / (1 - u0(r))
    partf(r, k = 1) = part && beh(r) ? (partk ? PART[r, SK[k]] : PART[r]) : 1
    partv(r, k = 1) = part && beh(r) ? MPSGE.get_variable(partk ? PART[r, SK[k]] : PART[r]) : 1

    # CBUD transfers owner to consuming household; with no external account levers are zero-sum
    fsav(r) = !regional ? 0 :
              r != res_r ? FSAV[Rg[r]] :
              fixed_rer && keep_external ? 0 : -sum(FSAV[x] for x in NRG)
    # the household's and the investor's parts; a zero share leaves the other term out
    hhlev(r) = iszero(lshare[r]) ? fsav(r) : isone(lshare[r]) ? 0 : (1 - lshare[r]) * fsav(r)
    invlev(r) = iszero(lshare[r]) ? 0 : lshare[r] * fsav(r)
    kown(rr) = ownsplit ? KOWN[rr] : 0
    ctx(x) = x in CTG ? CTX[x] : 0
    ctxv(x) = x in CTG ? MPSGE.get_variable(CTX[x]) : 0
    ctxall() = corptax ? sum(ctx(x) for x in CTG) : 0
    # the owner pays its stake at each source, or its own tax on what it receives
    ctxrecv(rr) = !corptax ? 0 : resid || !ownsplit ? ctx(rr) :
                  sum(OWN[rr, x] * ctx(x) for x in CTG)
    ctxrecvv(rr) = !corptax ? 0 : resid || !ownsplit ? ctxv(rr) :
                   sum(OWN[rr, x] * ctxv(x) for x in CTG)
    return (; cpi, wdef, wpeg, urfac, urfk, urfkv, partf, partv, fsav, hhlev, invlev, kown, ctx,
              ctxall, ctxrecv, ctxrecvv)
end
