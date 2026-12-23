# build_model, declarations: parameters, activities, prices, agents, auxiliaries.

"Tax rates, budgets, scales, ownership, import and wage-curve parameters."
function _declare_budgets!(M, bld)
    (; S, Rg, fis_ls, fscope, bal, pub_regional, d, ownsplit, R, own, keep_external, miv,
       cellprod, shifters, cellix, by_skill, BRG, SK, NSK, sigmam, ridx, betam, opts, taxwedge,
       prop, ftxaux, gsolve, realg, pb, kret, kss, dsh) = bld
    @parameters(M, begin
        ty[S], 0, (description = "Output tax rate")
        tc[Rg], 0, (description = "Consumption tax rate")
        tg[Rg], 0, (description = "Product tax rate on government purchases")
        ti[Rg], 0, (description = "Product tax rate on investment purchases")
    end)
    prop || @parameters(M, begin
        CBUD[Rg], 0, (description = "Nominal household consumption budget")
    end)
    ftxaux || @parameters(M, begin
        FTX[Rg], 0, (description = "Net household transfer to government")
    end)
    if !fis_ls
        @parameters(M, begin
            TRF[Rg], 0, (description = "Fiscal transfer to government")
        end)
    elseif fscope == :regional
        @auxiliaries(M, begin
            TRF[Rg], (description = "Fiscal transfer to government", start = 0.0)
        end)
    else
        @auxiliaries(M, begin
            TRF, (description = "Fiscal transfer to government", start = 0.0)
        end)
    end
    if bal || realg
        if pub_regional
            @parameters(M, begin
                GSC[Rg], 1, (description = "Real government spending target")
            end)
        else
            @parameters(M, begin
                GSC, 1, (description = "Real government spending target")
            end)
        end
    end
    if gsolve && pub_regional
        @parameters(M, begin IBUD[Rg], 0, (description = "Nominal investment budget") end)
        @auxiliaries(M, begin
            GDEF[r = Rg], (description = "Nominal government deficit supplement",
                           start = pb.gdef[ridx(r)] - pb.dg[ridx(r)])
        end)
    elseif gsolve
        @parameters(M, begin IBUD, d.i0, (description = "Nominal investment budget") end)
        @auxiliaries(M, begin
            GDEF, (description = "Nominal government deficit supplement", start = d.govdef0)
        end)
    elseif pub_regional
        @parameters(M, begin
            GDEF[Rg], 0, (description = "Nominal government deficit supplement")
            IBUD[Rg], 0, (description = "Nominal investment budget")
        end)
    else
        @parameters(M, begin
            GDEF, d.govdef0, (description = "Nominal government deficit supplement")
            IBUD, d.i0, (description = "Nominal investment budget")
        end)
    end
    @parameters(M, begin
        DINT[Rg], 0, (description = "Debt coupon the government pays its households")
        LSC[Rg], 1, (description = "Labour endowment scale")
    end)
    if kret
        @auxiliaries(M, begin KSC[Rg], (description = "Capital stock scale", start = 1.0) end)
        foreach(r -> set_lower_bound(KSC[r], 0.0), Rg)
        @parameters(M, begin RET[Rg], 1, (description = "Return on replacement cost") end)
    else
        @parameters(M, begin KSC[Rg], 1, (description = "Capital endowment scale") end)
        kss && @parameters(M, begin
            IRE[Rg], INV_RETURN_ELAST_DEFAULT,
                (description = "Elasticity of investment to the return on replacement cost")
            IXL[Rg], 1, (description = "Lagged investment rate on the stock, relative to base")
            IAD[Rg], 1, (description = "Share of the investment-rate gap closed per period")
        end)
    end
    @parameters(M, begin
        PHIL[S], 1, (description = "Labour productivity")
        PHIK[S], 1, (description = "Capital productivity")
        PHIM[S], 1, (description = "Intermediate-input productivity")
    end)
    if ownsplit
        @parameters(M, begin
            OWN[Rg, Rg], 0, (description = "Capital ownership share, owner by host")
        end)
        for r in 1:R, x in 1:R
            set_value!(OWN[Rg[r], Rg[x]], own[r, x])
        end
    end
    if keep_external
        @parameters(M, begin
            PWM[S], 1, (description = "World import price")
            XDS[Rg], 1, (description = "Export demand scale")
        end)
    end
    MIS = S[findall(miv)]
    if !isempty(MIS)
        @commodities(M, begin PMI[MIS], (description = "Imported-input price") end)
        @sectors(M, begin MIA[MIS], (description = "Import supply") end)
    end
    if cellprod
        @parameters(M, begin
            PHIC[1:length(cellix)], 1, (description = "Per-cell input productivity")
        end)
    end
    if shifters
        @parameters(M, begin
            SHW[1:length(cellix)], 1, (description = "Per-cell share multiplier")
        end)
    end
    if dsh !== nothing
        @parameters(M, begin
            TST[1:length(dsh.cell)], 1, (description = "Household taste multiplier")
        end)
        dsh.les && @parameters(M, begin
            SNQ[1:length(dsh.cell)], 0, (description = "Household marginal quantity")
            GMQ[1:length(dsh.cell)], 0, (description = "Household committed quantity")
            CPW[1:length(dsh.cell)], 0, (description = "LES consumer price basket weight")
        end)
        isempty(dsh.final.investment.cell) || @parameters(M, begin
            IWT[1:length(dsh.final.investment.cell)], 1, (description = "Investment mix multiplier")
        end)
        isempty(dsh.final.government.cell) || @parameters(M, begin
            GWT[1:length(dsh.final.government.cell)], 1, (description = "Government mix multiplier")
        end)
        for (k, (i, r)) in enumerate(dsh.cell)
            dsh.les || continue
            set_value!(SNQ[k], max(d.cons0[i, r] - d.gamma0[i, r], 0.0))
            set_value!(GMQ[k], d.gamma0[i, r])
            set_value!(CPW[k], d.theta_r[i, r])
        end
    end
    if by_skill
        @parameters(M, begin
            BETA[BRG, SK], 0, (description = "Wage-curve elasticity")
            SIGMA[BRG, SK], 1, (description = "Money illusion")
            WINT[BRG, SK], 1, (description = "Wage-setting intercept")
        end)
        for r in BRG, k in 1:NSK
            set_value!(SIGMA[r, SK[k]], sigmam[ridx(r), k])
            set_value!(BETA[r, SK[k]], _finite_beta(betam[ridx(r), k]))
        end
    else
        @parameters(M, begin
            BETA[BRG], 0, (description = "Wage-curve elasticity")
            SIGMA[BRG], 1, (description = "Money illusion")
            WINT[BRG], 1, (description = "Wage-setting intercept")
        end)
        for r in BRG
            set_value!(BETA[r], _finite_beta(betam[ridx(r), 1]))
            set_value!(SIGMA[r], sigmam[ridx(r), 1])
        end
    end
    if opts.skills
        @parameters(M, begin
            LSCS[Rg, SK], 1, (description = "Per-skill labour endowment scale")
            PHILS[S, SK], 1, (description = "Skill labour productivity")
        end)
    end
    if taxwedge
        @parameters(M, begin
            TAXW[BRG], 1, (description = "Net-of-income-tax factor on the bargained wage")
        end)
    end
    if opts.baseline_scale
        @parameters(M, begin
            SCL[Rg], 1, (description = "Baseline scale index")
            SCLA[Rg], 1, (description = "Baseline income per head")
            CSC[Rg], 1, (description = "Committed-quantity index")
            SCLN, 1, (description = "National baseline scale index")
            SCLX, 1, (description = "External baseline scale index")
        end)
    end
end

"Elasticities, caps, carbon, payroll and capital wedges, and the benchmark values."
function _declare_rates!(M, bld)
    @boxed (; S, Rg, xagents, opts, BG, CAPS, d, etsaux, pb, payactive, R, ptx0, kapactive, fis_kap,
              ktx0, fscope, ridx, n, ftx0, pub_regional, prop, ftxaux, gsolve, miv, seg,
              permw) = bld
    @boxed (ty, tc, tg, ti, CBUD, FTX, GDEF, IBUD) =
        _objs(M, :ty, :tc, :tg, :ti, :CBUD, :FTX, :GDEF, :IBUD)
    @parameters(M, begin
        ESUB_CES[S], ESUB_CES_DEFAULT, (description = "CES intermediate elasticity")
        ESUB_LINEAR[S], ESUB_LINEAR_DEFAULT, (description = "Linear-aggregation elasticity")
        SIGMA_E[S], SIGMA_E_DEFAULT, (description = "KLEMS energy elasticity")
        SIGMA_M[S], SIGMA_M_DEFAULT, (description = "KLEMS materials elasticity")
        SIGMA_KLE[S], SIGMA_KLE_DEFAULT, (description = "KLEMS KLE elasticity")
        SIGMA_KLEM[S], SIGMA_KLEM_DEFAULT, (description = "KLEMS materials against the KLE bundle")
        SIGMA_KL[S], SIGMA_KL_DEFAULT, (description = "Capital-labour elasticity")
        SIGMA_L[S], SIGMA_L_DEFAULT, (description = "Labour skill elasticity")
        SIGMA_HM[S], SIGMA_HM_DEFAULT, (description = "Elasticity among the tiers after the first")
        SIGMA_GEN[S], SIGMA_GEN_DEFAULT, (description = "Generator-technology elasticity")
        ESUB_C[Rg], ESUB_C_DEFAULT, (description = "Consumption elasticity")
        ESUB_X, xagents ? ESUB_X_DEFAULT : opts.esub_x, (description = "Export/trade elasticity")
        ESUB_ARM[BG, Rg], ESUB_ARM_DEFAULT, (description = "Armington origin elasticity")
        ESUB_ARM_DM[BG, Rg], ESUB_ARM_DM_DEFAULT,
            (description = "Armington domestic-import elasticity")
        ESUB_CET[BG, Rg], ESUB_CET_DEFAULT, (description = "CET destination elasticity")
        ESUB_XR[Rg], ESUB_X_DEFAULT, (description = "Within-region export elasticity")
        ESUB_XW[Rg], ESUB_X_DEFAULT, (description = "Per-agent export elasticity")
        ESUB_CAP_CET[Rg], ESUB_CAP_CET_DEFAULT, (description = "Capital CET elasticity")
    end)
    MIS = S[findall(miv)]
    if !isempty(MIS)
        @parameters(M, begin
            ESUB_IMP[MIS], 0, (description = "Import-pair elasticity")
        end)
    end
    if !isempty(CAPS)
        @parameters(M, begin
            XCAP[CAPS], 10, (description = "Output cap, multiple of base output")
        end)
    end
    if opts.carbon in (:tax, :ets)
        @parameters(M, begin
            CTAX[S], 0, (description = "Carbon tax on output, money per unit")
            CFUEL[S], 0, (description = "Carbon price on fuel content, money per kg")
        end)
    end
    if opts.emission_factors
        @parameters(M, begin
            EMFO[S], 1, (description = "Emission factor on the base levied on output")
            EMFC[S], 1, (description = "Emission factor on CO2, the fuel and import carbon")
            EMFB[S], 1, (description = "Emission factor on the priced basket")
            EMFH[Rg], 1, (description = "Household direct emission factor")
        end)
    end
    cb0 = carbon_base(d, opts)
    cbout = carbon_out(d, opts)
    etsnrm = ets_norm(d, opts)
    etsnrm > 0 || !etsaux ||
        refuse("ets_clearing = :auxiliary needs a positive emissions base to price")
    etstot = max(sum(cb0), 1.0)
    if etsaux && seg.K > 0
        SEG = seg.names
        @parameters(M, begin
            ETSCAP[SEG], 10 * etstot, (description = "Emissions cap of each segment, kg")
        end)
        @auxiliaries(M, begin
            ETSP[SEG], (description = "Segment permit price, per ets_norm", start = ETSP_START)
        end)
        foreach(k -> set_lower_bound(ETSP[k], 0.0), SEG)
    elseif etsaux
        @parameters(M, begin
            ETSCAP, 10 * etstot, (description = "Emissions cap, kg")
        end)
        @auxiliaries(M, begin
            ETSP, (description = "Permit price, largest ad-valorem rate", start = ETSP_START)
        end)
        set_lower_bound(ETSP, 0.0)
    end
    # rebated to its payer on the consumption base the levy is a lump sum it gets back: unbuilt
    hhlevy = household_levy(opts)
    hhfuel = hhlevy && opts.household_emissions === :fuel
    if hhfuel
        @parameters(M, begin
            CHHP[Rg], 0, (description = "Household carbon price on fuel content, money per kg")
        end)
    elseif hhlevy
        @parameters(M, begin
            CHH[Rg], 0, (description = "Household carbon levy, nominal")
        end)
    end
    chhq(rr) = hhlevy && !hhfuel ? 1 * CHH[rr] : 0
    # the receiving side routes by tax_incidence, like every other levy
    chhrec(r) = !hhlevy || opts.carbon_revenue == :household ? 0 :
        permw !== nothing ? _chh_shared(chhq, permw, r, Rg, opts, pb) :
        opts.tax_incidence == :source_region ? chhq(Rg[r]) :
        sum(chhq(rr) for rr in Rg) * (pb.g[r] / sum(pb.g))
    # rebated, the households receive it: each its own, or the cap's shares of the covered
    chhh(r) = !hhlevy || hhfuel || opts.carbon_revenue == :government ? 0 :
        permw === nothing ? chhq(Rg[r]) : _chh_shared(chhq, permw, r, Rg, opts, pb; own = true)
    if payactive
        @parameters(M, begin
            PTX[Rg], 0, (description = "Payroll tax rate on the take-home wage")
        end)
        for r in 1:R
            set_value!(PTX[Rg[r]], ptx0[r] / (1 - ptx0[r]))
        end
    end
    if kapactive && !fis_kap
        @parameters(M, begin
            TKX[Rg], 0, (description = "Capital-income wedge on the net rental")
        end)
        for r in 1:R
            set_value!(TKX[Rg[r]], ktx0[r] / (1 - ktx0[r]))
        end
    elseif fis_kap && fscope == :regional
        @auxiliaries(M, begin
            TKX[r = Rg], (description = "Capital-income wedge on the net rental",
                          start = max(ktx0[ridx(r)] / (1 - ktx0[ridx(r)]), KTAX_START))
        end)
        for r in Rg
            set_lower_bound(TKX[r], CAPITAL_WEDGE_FLOOR)
        end
    elseif fis_kap
        @auxiliaries(M, begin
            TKX, (description = "Capital-income wedge on the net rental",
                  start = max(maximum(ktx0 ./ (1 .- ktx0)), KTAX_START))
        end)
        set_lower_bound(TKX, CAPITAL_WEDGE_FLOOR)
    end
    tkx(r) = fis_kap && fscope != :regional ? TKX : TKX[r]
    if opts.les
        @parameters(M, begin
            CSHK[Rg], 1, (description = "Committed-quantity shock scale")
        end)
    end
    for j in 1:n
        set_value!(ty[S[j]], d.ty0[j])
    end
    for r in 1:R
        set_value!(tc[Rg[r]], d.tc0[r])
        set_value!(tg[Rg[r]], d.tg0[r])
        set_value!(ti[Rg[r]], d.ti0[r])
        prop || set_value!(CBUD[Rg[r]], d.c0_r[r])
        ftxaux || set_value!(FTX[Rg[r]], ftx0[r])
        if pub_regional
            gsolve || set_value!(GDEF[Rg[r]], pb.gdef[r] - pb.dg[r])
            set_value!(IBUD[Rg[r]], pb.i[r] - pb.di[r])
        end
    end
    apply_elasticities!(M, opts, d)
    eo = _ets_objs(M, seg, etsaux)
    # named one by one: a splat would merge, compiled anew for each mix of their types
    return (; cb0, cbout, etsnrm, etstot, chhq, chhrec, chhh, tkx, hhfuel, eo.etsx, eo.etsh,
              eo.etsb, free = _free_objs(M, bld, cb0, etsnrm, eo.etsx))
end

"Production and public activities, output prices and the capital market."
function _declare_activities!(M, bld)
    (; S, pub_regional, Rg, cet, d, n, R, opts, cfg, Jr, cellprod, shifters, cellix, kapf, ridx,
       BG, rg, augment) = bld
    (PHIM, PHIC, SHW, KSC, ESUB_CET) = _objs(M, :PHIM, :PHIC, :SHW, :KSC, :ESUB_CET)
    @sectors(M, begin
        Y[S], (description = "Production")
    end)
    if pub_regional
        @sectors(M, begin
            GA[Rg], (description = "Government demand")
            IA[Rg], (description = "Investment demand")
        end)
    else
        @sectors(M, begin
            GA, (description = "Government demand")
            IA, (description = "Investment demand")
        end)
        NBLK = ["GA", "IA", "NVA"]
        opts.national_allocation === :value && @parameters(M, begin
            ALPHA[NBLK, Rg], 1, (description = "Block share index of a national activity")
        end)
    end
    # destination varieties replace the single output price under :cet, one per cell
    local dest, cetix
    if cet
        dest = dest_split(d)
        cetix = Dict{Tuple{Int,Int},Int}()
        for i in 1:n, r in 1:R
            dest[i, r] > 0 && (cetix[(i, r)] = length(cetix) + 1)
        end
        @commodities(M, begin
            PDR[1:length(cetix)], (description = "Destination output price")
        end)
    else
        @commodities(M, begin
            PD[S], (description = "Output price")
        end)
    end
    check_option(opts.capital_market, :capital_market)
    opts.capital_market != :cet && any(opts.esub_cap_cet .!= ESUB_CAP_CET_DEFAULT) &&
        @warn "esub_cap_cet drives the capital transformation, which capital_market = \
            $(opts.capital_market) does not build; set capital_market = :cet" maxlog = 1
    eg, ei = _region_vec(opts.esub_g, R), _region_vec(opts.esub_i, R)
    all(>=(0), eg) && all(>=(0), ei) ||
        refuse("esub_g and esub_i are substitution elasticities and must be non-negative")
    pub_regional || opts.national_allocation === :value || (allequal(eg) && allequal(ei)) ||
        refuse("esub_g and esub_i vary by region, and public_agents = :national builds one \
            government and one investor; set public_agents = :regional, or \
            national_allocation = :value for one block per buying region")
    sectk = cfg.sectk
    capk_cet = cfg.capk_cet
    if opts.capital_market == :national
        @commodities(M, begin
            PK, (description = "National return to capital")
        end)
    elseif sectk
        @commodities(M, begin
            PK[S], (description = "Sector-specific return to capital")
        end)
        @parameters(M, begin
            KSCJ[S], 1, (description = "Sector capital scale")
        end)
    elseif capk_cet
        # KT transforms the regional stock into the per-sector varieties Y rents
        @commodities(M, begin
            PK[Rg], (description = "Regional return to capital")
            PKJ[S], (description = "Sector capital variety rental")
        end)
        KTR = [rr for rr in Rg if any(d.kd0[j] > 0 for j in Jr[rr])]
        @sectors(M, begin KT[KTR], (description = "Capital transformation") end)
        @parameters(M, begin
            KSCJ[S], 1, (description = "Sector capital scale")
        end)
    else
        @commodities(M, begin
            PK[Rg], (description = "Regional return to capital")
        end)
    end
    pk(r) = opts.capital_market == :national ? PK : PK[r]
    zq0(i, j) = cellprod ? d.Z0[i, j] / PHIM[S[j]] / PHIC[cellix[(i, j)]] :
                d.Z0[i, j] / PHIM[S[j]]
    # the share multiplier is a quantity under either form: it leaves the reference price
    zq(i, j) = shifters ? zq0(i, j) * SHW[cellix[(i, j)]] : zq0(i, j)
    zrp(i, j) = !augment ? 1 : cellprod ? PHIM[S[j]] * PHIC[cellix[(i, j)]] : PHIM[S[j]]
    PKV = _PdIndex((r, j) -> capk_cet ? PKJ[S[j]] : sectk ? PK[S[j]] : pk(r))
    PKE = _PdIndex((r, j) -> sectk ? PK[S[j]] : pk(r))      # the endowment side
    rsrc = _declare_resource!(M, bld)
    kcells = capital_cells(d, opts)
    kcap(x) = (sectk ? sum(PK[S[j]] * kcells[j] * KSCJ[S[j]] for j in Jr[x]) :
                       pk(x) * sum(kcells[Jr[x]])) * KSC[x] * kapf[ridx(x)]
    # a resource's rent is capital income of the owner of the sector's capital
    kinc(x) = rsrc === nothing || (rnt = rsrc.inc(x)) === nothing ? kcap(x) : kcap(x) + rnt
    pdv(i, r) = cet ? PDR[cetix[(i, r)]] : PD[S[i]]
    PDV = _PdIndex(pdv)
    dests(j) = cet ? [r for r in 1:R if dest[j, r] > 0] : [d.region_of[j]]
    outv(j, r) = cet ? dest[j, r] : d.x0[j]
    tel(j) = cet ? ESUB_CET[BG[d.base_of[j]], rg(j)] : 0
    return (; dest = cet ? dest : nothing, cetix = cet ? cetix : nothing, eg, ei, sectk, capk_cet,
              KTR = capk_cet ? KTR : nothing, zq, zrp, PKV, PKE, kinc, pdv, PDV, dests, outv,
              tel, rsrc, kcells, kcap)
end

"Composites, foreign exchange, wages, household goods and the agents."
function _declare_agents!(M, bld)
    @boxed (; pub_regional, Rg, opts, SK, NSK, d, lab_cet, n, R, Jr, S, rg, keep_external, xagents,
              XRG, IVRG, pb, nb) = bld
    if pub_regional
        @commodities(M, begin
            PG[Rg], (description = "Government composite")
            PINV[Rg], (description = "Investment composite")
        end)
    else
        @commodities(M, begin
            PG, (description = "Government composite")
            PINV, (description = "Investment composite")
        end)
    end
    @commodities(M, begin
        PFX, (description = "Foreign exchange")
    end)
    if opts.skills
        @commodities(M, begin PLS[Rg, SK], (description = "Skill wage") end)
    else
        @commodities(M, begin PL[Rg], (description = "Regional wage") end)
    end
    # under :cet, LT transforms regional labour into the per-sector varieties Y buys
    lks = opts.skills ? (1:NSK) : (1:1)
    lb0(j, k) = opts.skills ? d.l0_skill[j, k] : d.l0[j]
    local lcix, LTK
    if lab_cet
        lcix = Dict{Tuple{Int,Int},Int}()
        for j in 1:n, k in lks
            lb0(j, k) > 0 && (lcix[(j, k)] = length(lcix) + 1)
        end
        LTK = [(r, k) for r in 1:R for k in lks
               if any(haskey(lcix, (j, k)) for j in Jr[Rg[r]])]
        @commodities(M, begin
            PLJ[1:length(lcix)], (description = "Sector wage")
        end)
        @sectors(M, begin
            LT[1:length(LTK)], (description = "Labour transformation")
        end)
        @parameters(M, begin
            LSCJ[S], 1, (description = "Sector labour-supply scale")
        end)
    end
    plv(j, k) = lab_cet ? PLJ[lcix[(j, k)]] :
                opts.skills ? PLS[rg(j), SK[k]] : PL[rg(j)]
    PLV = _PdIndex(plv)
    # one taxed household activity per (origin sector, consuming region) cell
    local htix
    if opts.les
        htix = Dict{Tuple{Int,Int},Int}()
        for r in 1:R, i in 1:n
            d.cons0[i, r] > 0 && (htix[(i, r)] = length(htix) + 1)
        end
        @sectors(M, begin HT[1:length(htix)], (description = "Taxed household good") end)
        @commodities(M, begin PDH[1:length(htix)], (description = "Household good price") end)
    else
        @sectors(M, begin CA[Rg], (description = "Consumption activity") end)
        @commodities(M, begin PC[Rg], (description = "Consumption composite") end)
    end
    @consumers(M, begin
        RA[Rg], (description = "Owner household")
        HH[Rg], (description = "Consuming household")
    end)
    if pub_regional
        @consumers(M, begin
            GOVT[Rg], (description = "Government")
            INVEST[Rg], (description = "Investor")
        end)
    else
        @consumers(M, begin
            GOVT, (description = "Government")
            INVEST, (description = "Investor")
        end)
    end
    if keep_external && xagents
        @consumers(M, begin ROW[XRG], (description = "Rest of world") end)
    elseif keep_external
        @consumers(M, begin ROW, (description = "Rest of world") end)
    end
    if pub_regional
        if !isempty(IVRG)
            @parameters(M, begin
                NBUD[IVRG], 0, (description = "Nominal inventory-change budget")
            end)
            @sectors(M, begin NVA[IVRG], (description = "Inventory-change demand") end)
            @commodities(M, begin PNV[IVRG], (description = "Inventory composite") end)
            @consumers(M, begin STOCK[IVRG], (description = "Inventory investor") end)
            for r in 1:R
                pb.n[r] > 0 && set_value!(NBUD[Rg[r]], pb.n[r] - pb.dn[r])
            end
        end
    elseif nb.n > 0
        @parameters(M, begin
            NBUD, d.n0, (description = "Nominal inventory-change budget")
        end)
        @sectors(M, begin NVA, (description = "Inventory-change demand") end)
        @commodities(M, begin PNV, (description = "Inventory composite") end)
        @consumers(M, begin STOCK, (description = "Inventory investor") end)
    end
    return (; lb0, lcix = lab_cet ? lcix : nothing, LTK = lab_cet ? LTK : nothing, plv, PLV,
              htix = opts.les ? htix : nothing)
end

"Unemployment, participation, foreign-savings, ownership and instrument auxiliaries."
function _declare_auxiliaries!(M, bld)
    (; by_skill, BRG, SK, U0, ridx, u0, part, partk, PRG, pasel, opts, scalar_fsav, regional, NRG,
       ownsplit, corptax, kapf, d, Jr, Rg, own, ftx0, corpf, CTG, ca_target, R, CAPS,
       fis_ty, fis_tc, fscope, ftxaux, TRG, urlb) = bld
    if by_skill
        @auxiliaries(M, begin
            URS[r = BRG, k = SK], (description = "Skill unemployment rate",
                start = U0[ridx(r), findfirst(==(k), SK)],
                lower_bound = urlb[ridx(r), findfirst(==(k), SK)])
        end)
        for r in BRG, k in SK
            set_upper_bound(URS[r, k], 1 - UR_FLOOR)
        end
    else
        @auxiliaries(M, begin
            UR[r = BRG], (description = "Unemployment rate", start = u0(r))
        end)
        for r in BRG
            set_lower_bound(UR[r], urlb[ridx(r)])
            set_upper_bound(UR[r], 1 - UR_FLOOR)
        end
    end
    if partk
        @auxiliaries(M, begin
            PART[BRG, SK], (description = "Skill participation rate", start = 1.0)
        end)
    elseif part
        @auxiliaries(M, begin
            PART[BRG], (description = "Participation rate", start = 1.0)
        end)
    end
    if !isempty(PRG) && pasel
        if opts.skills
            @auxiliaries(M, begin
                ELS[PRG, SK], (description = "Passive elastic labour scale", start = 1.0)
            end)
        else
            @auxiliaries(M, begin
                ELS[PRG], (description = "Passive elastic labour scale", start = 1.0)
            end)
        end
    end
    if scalar_fsav
        @auxiliaries(M, begin
            FSAV, (description = "Foreign-savings adjustment", start = 0.0)
        end)
    elseif regional
        @auxiliaries(M, begin
            FSAV[NRG], (description = "Regional foreign-savings adjustment", start = 0.0)
        end)
    end
    if ownsplit || corptax || ftxaux
        kdr = [kapf[ridx(rr)] * sum(d.kd0[Jr[rr]]) for rr in Rg]
        recv = own * kdr
        # a zero-start netput is pruned at build, so the transfer needs a live host row
        pfx0 = d.borrow0_r .- d.c0_r .- ftx0 .+ recv .- kdr .- corpf.tax
        any(abs.(pfx0) .< 1e-12) &&
            refuse("the owner household of $(Rg[findfirst(abs.(pfx0) .< 1e-12)]) has a zero \
                foreign-exchange endowment at base, which cannot carry the ownership, \
                corporate-tax, consumption-budget or direct-tax transfer")
        if ownsplit
            @auxiliaries(M, begin
                KOWN[r = Rg], (description = "Capital income received less hosted",
                               start = recv[ridx(r)] - kdr[ridx(r)])
            end)
        end
        if corptax
            @auxiliaries(M, begin
                CTX[r = CTG], (description = "Corporate income tax",
                               start = corpf.tax_src[ridx(r)])
            end)
        end
    end
    if ca_target
        ca0 = ca_benchmark(d, opts)
        @parameters(M, begin
            CATGT[TRG], 0, (description = "Regional net-foreign-lending target")
        end)
        for r in 1:R
            Rg[r] in TRG && set_value!(CATGT[Rg[r]], ca0[r])
        end
    end
    if !isempty(CAPS)
        @auxiliaries(M, begin
            RATION[CAPS], (description = "Capacity rationing tax", start = 0)
        end)
        for s in CAPS
            set_lower_bound(RATION[s], 0.0)
        end
    end
    if fis_ty || fis_tc
        if fscope == :regional
            @auxiliaries(M, begin
                FSC[Rg], (description = "Fiscal tax-scale instrument", start = 1.0)
            end)
        else
            @auxiliaries(M, begin
                FSC, (description = "Fiscal tax-scale instrument", start = 1.0)
            end)
        end
    end
end
