# Household and saving-investment closures: options, objects, constraints and the run checks.

"Refuse a column for the rule's stock flows where no rule household spends under the anchor."
function _check_flow_budget(opts, d)
    check_option(opts.flow_budget, :flow_budget)
    opts.flow_budget === ModelOptions().flow_budget || opts.household === :rule &&
        opts.price_anchor === :index && !index_pinned(d, opts) || refuse("flow_budget = :apart \
        gives the rule's flows out of the stocks a budget of their own beside the anchor scale, \
        which this build does not carry; drop it")
    return
end

"Household, benefit, foreign-interest and investment closure options, checked."
function _spec_household(bld)
    (; opts, d, Rg, R, bal, fscope, keep_external, pub_regional, ca_target, fixed_rer, res_r,
       NSK, invm, NRG, corp) = bld
    for k in (:household, :investment, :johansen_scaling, :depreciation_fund,
              :propensity_source, :observed_saving, :residual_fund, :propensity_form, :les_saving,
              :saving_by_source, :skill_saving_level, :corporate_cfc, :corporate_cfc_basis,
              :welfare, :benefit_timing, :benefit_indexation, :nfa_interest_incidence,
              :deficit_closure, :income_tax_scaling, :flow_budget)
        check_option(getfield(opts, k), k)
    end
    _check_flow_budget(opts, d)
    prop = opts.household === :propensity
    needp(ok, what) = ok || prop || refuse("$what reads the saving propensity, which \
        household = :rule does not build; set household = :propensity")
    needp(opts.investment !== :johansen, "investment = :johansen")
    needp(opts.depreciation_fund in (:auto, :none), "depreciation_fund")
    needp(opts.propensity_source === :residual, "propensity_source = :accounts")
    needp(opts.propensity_form !== :affine, "propensity_form = :affine")
    needp(opts.marginal_saving_rate === nothing, "marginal_saving_rate")
    needp(opts.corporate_saving !== :enterprise, "corporate_saving = :enterprise")
    needp(opts.les_saving === :total, "les_saving")
    needp(opts.saving_by_source === :uniform, "saving_by_source")
    needp(opts.welfare === :consumption, "welfare = :saving")
    prop && opts.corporate_saving === :pool &&
        refuse("corporate_saving = :pool adds the retention to a saving pool that under \
            household = :propensity already holds it; use corporate_saving = :enterprise")
    prop && any(d.sav_rate_given) &&
        refuse("an observed or tiered savings rate is given to load_data, which sets the rule's \
            rate and which household = :propensity does not read; set household = :rule, or \
            read the observed household rate through propensity_source = :accounts, or tier \
            rates through saving_by_source = :by_skill with skill_saving_rates")
    prop && any(!=(C_OTHER_COEF_DEFAULT), d.nu_r) &&
        refuse("c_other_coef is given to load_data, which sets the rule's outlay and which \
            household = :propensity does not read; set household = :rule, or drop it")
    prop && d.income_floor !== :basic &&
        refuse("income_floor = :$(d.income_floor) is given to load_data, which sets the rule's \
            income floor and which household = :propensity does not read; set household = \
            :rule, or drop it")
    dcl = deficit_closure_of(opts)
    realised, realg = dcl === :realised, dcl === :real
    gsolve = realised || realg
    gsolve && bal && refuse("deficit_closure = :$dcl solves the deficit on " *
        (realg ? "real spending" : "the rule's net outlay") * ", and fiscal = :balanced holds \
        the deficit; set fiscal = :deficit")
    duty = (opts.armington != :none && !isempty(opts.tariff)) ||
           !isempty(opts.import_duty) || !isempty(cbam_cells(d, opts))
    gspd = gsolve && duty
    opts.les_saving === :total || opts.les ||
        refuse("les_saving splits committed spending off the saving base, which les = false \
            does not build; set les = true")
    opts.johansen_scaling === :proportional || opts.investment === :johansen ||
        refuse("johansen_scaling shapes the propensity scale, which investment = \
            $(opts.investment) does not build; set investment = :johansen")
    opts.skill_saving_rates === nothing || opts.saving_by_source === :by_skill ||
        refuse("skill_saving_rates are read under saving_by_source = :by_skill; set it")
    opts.skill_saving_level === ModelOptions().skill_saving_level ||
        opts.saving_by_source === :by_skill || refuse("skill_saving_level sets how the tier \
            rates apply, and saving_by_source = :$(opts.saving_by_source) builds no tiers; set \
            saving_by_source = :by_skill")
    opts.observed_saving === ModelOptions().observed_saving ||
        opts.propensity_source === :accounts || refuse("observed_saving chooses the saving \
            that propensity_source = :accounts reads, and propensity_source = \
            :$(opts.propensity_source) reads none; set propensity_source = :accounts")
    opts.residual_fund === ModelOptions().residual_fund ||
        opts.propensity_source === :accounts || refuse("residual_fund chooses the base of the \
            fund that propensity_source = :accounts saves apart, and propensity_source = \
            :$(opts.propensity_source) builds none; set propensity_source = :accounts")
    if opts.saving_by_source === :by_skill
        sk = opts.skill_saving_rates
        sk === nothing && refuse("saving_by_source = :by_skill needs skill_saving_rates")
        if sk isa AbstractMatrix
            size(sk) == (R, NSK) || refuse("skill_saving_rates per (region, skill) needs size \
                $((R, NSK)), got $(size(sk))")
        else
            length(sk) == NSK || refuse("skill_saving_rates needs one rate per skill, $NSK, \
                got $(length(sk))")
        end
        all(x -> 0 <= x < 1, sk) || refuse("skill_saving_rates must lie in [0, 1)")
        sum(d.l0_skill) > 0 || refuse("saving_by_source = :by_skill needs l0_by_skill, absent \
            from this dataset")
    end
    msr = opts.marginal_saving_rate
    msr === nothing || opts.propensity_form === :affine ||
        refuse("marginal_saving_rate is the rate on the rest of the base under \
            propensity_form = :affine; set it")
    if prop && opts.propensity_form === :affine
        msr === nothing && refuse("propensity_form = :affine needs marginal_saving_rate")
        msr isa AbstractVector && length(msr) != R && refuse("marginal_saving_rate is per \
            region and needs length $R, got $(length(msr))")
        all(x -> 0 <= x < 1, msr) || refuse("marginal_saving_rate must lie in [0, 1)")
        opts.propensity_source === :accounts && refuse("propensity_form = :affine sets its own \
            marginal rate, and propensity_source = :accounts calibrates the average rate on \
            the observed saving; use propensity_form = :auto or :average")
        opts.welfare === :saving && refuse("welfare = :saving weighs saving at the benchmark \
            average rate, which propensity_form = :affine separates from the marginal one; \
            use propensity_form = :average")
    end
    opts.benefit_timing === :lagged || opts.benefit_rule === :replacement ||
        refuse("benefit_timing = :current pays the benefit on the period's unemployment, and \
            benefit_rule = :wage_bill pays a fixed outlay; set benefit_rule = :replacement")
    opts.benefit_indexation === :none || opts.benefit_rule === :wage_bill ||
        refuse("benefit_indexation = :cpi indexes the fixed outlay, and benefit_rule = \
            :replacement pays on the current wage bill already; set benefit_rule = :wage_bill")
    dfund = depreciation_fund_of(opts, d)
    if opts.depreciation_fund in (:rental, :replacement, :benchmark)
        nocfc = [Rg[r] for r in 1:R if all(iszero, d.cfc0[sectors_in(d, r)])]
        isempty(nocfc) || refuse("depreciation_fund needs cfc0, absent for $(join(nocfc, ", "))")
    end
    fap = prop ? _cfc_apart(d, opts, corp, dfund) : ones(R)
    ccpair = opts.corporate_saving === :enterprise && _at_replacement(dfund)
    # a rental fund leaves corporate cfc in the retention, which :retention names
    opts.corporate_cfc === ModelOptions().corporate_cfc ||
        (opts.corporate_saving === :enterprise && dfund !== :none) || refuse("corporate_cfc \
        sets which of the enterprise and depreciation funds saves corporate capital \
        consumption, and corporate_saving = :$(opts.corporate_saving) with the depreciation \
        fund :$dfund builds no such pair; set corporate_saving = :enterprise and a \
        depreciation fund")
    opts.corporate_cfc_basis === ModelOptions().corporate_cfc_basis ||
        (opts.corporate_saving === :enterprise && dfund !== :none) ||
        refuse("corporate_cfc_basis sets the corporate share of capital consumption that the \
        enterprise saves apart, which needs corporate_saving = :enterprise and a depreciation \
        fund")
    ccr = ccpair && opts.corporate_cfc === :replacement
    fdep = ccr ? ones(R) : fap
    ccr0 = [ccr && corp.kappa[x] > 0 ? (1 - fap[x]) * _cfcsh(d, x) / corp.kappa[x] : 0.0
            for x in 1:R]
    if opts.welfare === :saving
        opts.les && opts.les_saving !== :supernumerary &&
            refuse("welfare = :saving is exact under les only with les_saving = :supernumerary")
        opts.investment === :johansen &&
            refuse("welfare = :saving prices saving at the benchmark weight, which \
                investment = :johansen moves inside the period")
    end
    fis_itr = prop && bal && opts.fiscal_instrument === :income_tax
    fis_itr && fscope == :regional && opts.tax_incidence != :source_region &&
        refuse("a per-region income-tax instrument clears its own budget only where its \
            receipts stay in the region, and :national_pool splits them by spending \
            share, leaving one effective instrument; set tax_incidence = \
            :source_region or fiscal_scope = :national")
    ftxaux = prop || opts.benefit_timing === :current
    nfapaid = opts.nfa_interest_incidence === :paid
    invreg = invm && pub_regional && opts.investment_pool === :regional && R > 1
    rowkind = :none
    if invm
        opts.external.scope === :regional && !ca_target &&
            refuse("external scope = :regional builds a per-region lever, which \
                investment = $(opts.investment) replaces; set a lending target or \
                scope = :auto")
        if keep_external
            if ca_target
                fixed_rer && refuse("a lending target fixes foreign saving, and :fixed_rer \
                    pegs the index against it; use external balance = :fixed_savings")
                invreg || refuse("a lending target per region needs one investment scale per \
                    region; set investment_pool = :regional")
                rowkind = :target_all
            elseif fixed_rer
                invreg && refuse("external balance = :fixed_rer pegs one index, and a regional \
                    pool leaves the other scales free; set investment_pool = :national")
                rowkind = :peg_world
            else
                invreg && refuse("fixed foreign savings with a regional pool leaves each \
                    region's scale free; set a lending target or investment_pool = :national")
                rowkind = :national
            end
            rowkind === :peg_world || external_live(d) || refuse("the rest-of-world agent \
                buys nothing on this table, so a lending row on the external account is \
                singular; set trade = :mrio, or external balance = :fixed_rer")
        elseif invreg
            ca_target || refuse("a regional investment pool on the closed table needs a \
                lending target for every region but the residual")
            rowkind = :target_res
        else
            ca_target && refuse(R == 1 ? "a lending target on a closed table of one region \
                targets lending to nobody; drop the target" : "a lending target on the \
                closed table needs a regional investment pool; set investment_pool = :regional")
            rowkind = :peg_world
        end
        ibase = pub_regional ? bld.pb.i .- bld.pb.di : [d.i0]
        opts.investment === :saving && any(<=(0), ibase) &&
            refuse("investment = :saving scales a funded investment budget that is not \
                positive at base; a zero budget carries no scale")
    end
    TRG = !invm ? NRG : keep_external ? copy(Rg) : [Rg[r] for r in 1:R if r != res_r]
    return (; prop, ftxaux, fis_itr, nfapaid, invreg, rowkind, TRG, realised, realg, gsolve,
              gspd, dfund, fdep, ccr, ccr0)
end

"Fund: `:auto` saves under the propensity, on the stock under held return or rule, else benchmark."
function depreciation_fund_of(opts, d)
    opts.depreciation_fund === :auto || return opts.depreciation_fund
    opts.household === :propensity || return :none
    R = length(d.regions)
    nocfc = [d.regions[r] for r in 1:R if all(iszero, d.cfc0[sectors_in(d, r)])]
    isempty(nocfc) &&
        return (opts.capital_supply === :return || opts.return_investment === :replacement) ?
            :replacement : :benchmark
    length(nocfc) < R && @warn "depreciation_fund = :auto finds no cfc0 for \
        $(join(nocfc, ", ")), so no region saves a depreciation fund"
    return :none
end

"Whether the resolved fund is saved at replacement cost, on the accumulated or the benchmark stock."
_at_replacement(dfund) = dfund in (:replacement, :benchmark)

"Benchmark share of region x's gross capital return that is capital consumption."
_cfcsh(d, x) = (J = sectors_in(d, x); sum(d.cfc0[J]) / max(sum(d.kd0[J]), 1e-9))

"Share of each source's capital consumption the depreciation fund saves beside the enterprise's."
function _cfc_apart(d, opts, corp, dfund)
    R = length(d.regions)
    f = ones(R)
    (dfund === :none || opts.corporate_saving !== :enterprise) && return f
    kc = findfirst(==(:corp_cfc), ACCOUNT_ITEMS)
    kg = findfirst(==(:corp_gross_os), ACCOUNT_ITEMS)
    kt = findfirst(==(:tot_cfc), ACCOUNT_ITEMS)
    share = opts.corporate_cfc_basis === :share
    fb, bind = String[], String[]
    for x in 1:R
        corp.kappa[x] > 0 || continue
        sh = _cfcsh(d, x)
        cc, tc = d.accounts_r[x, kc], d.accounts_r[x, kt]
        if share && isfinite(cc) && isfinite(tc) && tc > 0
            cc <= tc || error("the corporate capital consumption of $(d.regions[x]) exceeds \
                the economy's in the accounts")
            f[x] = 1 - cc / tc
            continue
        end
        if share || !(isfinite(cc) && sh > 0)
            f[x] = 1 - corp.kappa[x]
            push!(fb, d.regions[x])
            continue
        end
        raw = 1 - corp.kappa[x] * cc / (d.accounts_r[x, kg] * sh)
        f[x] = clamp(raw, 0.0, 1.0)
        f[x] == raw || push!(bind, d.regions[x])
    end
    isempty(fb) || @warn "the accounts carry no usable corporate capital consumption for \
        $(join(fb, ", ")), so the depreciation fund keeps the unincorporated share of it"
    isempty(bind) || @warn "the corporate capital consumption of $(join(bind, ", ")) sets the \
        depreciation fund outside the table's capital consumption, truncated"
    return f
end

"Observed household saving at the table's consumption, NaN where the accounts publish none."
function _observed_saving(d, opts)
    R = length(d.regions)
    opts.propensity_source === :accounts || return fill(NaN, R)
    disp = opts.observed_saving === :disposable
    items = disp ? (:hhnp_disp_income, :hhnp_cons) : (:hhnp_net_saving, :hhnp_cons)
    ix = [findfirst(==(k), ACCOUNT_ITEMS) for k in items]
    miss = [string(k) for (k, i) in zip(items, ix) if !any(isfinite, d.accounts_r[:, i])]
    isempty(miss) || refuse("propensity_source = :accounts reads the \
        $(disp ? "disposable income" : "net saving") and the final consumption of households \
        and non-profit institutions, and the sector-account items $(join(miss, ", ")) are \
        absent from this dataset")
    p3 = d.accounts_r[:, ix[2]]
    sv = disp ? d.accounts_r[:, ix[1]] .- p3 : d.accounts_r[:, ix[1]]
    x = [isfinite(sv[r]) && isfinite(p3[r]) && p3[r] > 0 ? sv[r] * d.c0_r[r] / p3[r] : NaN
         for r in 1:R]
    gone = d.regions[isnan.(x)]
    isempty(gone) || @warn "propensity_source = :accounts: no observed household saving for \
        $(join(gone, ", ")), which keep the residual calibration"
    return x
end

"Household and investment objects: the solved budgets, the propensity and the scales."
function _declare_household!(M, bld)
    (; prop, ftxaux, fis_itr, nfapaid, invm, invreg, rowkind, opts, Rg, R, d, ridx, ftx0,
       fscope, pub_regional, ancon, realised, realg, gsolve, gspd, dfund, fdep, ccr, ccr0, pb,
       nb, kret, kss) = bld
    (IBUD,) = _objs(M, :IBUD)
    starts = Pair{Any,Float64}[]
    kret && append!(starts, [M[:KSC][r] => 1.0 for r in Rg])
    ty0 = income_tax_rates(d, opts)
    ben0 = ty0 .* d.bhi_r .- ftx0
    if prop
        @auxiliaries(M, begin
            CBUD[r = Rg], (description = "Nominal household consumption budget",
                           start = d.c0_r[ridx(r)])
        end)
        @parameters(M, begin
            SPROP[Rg], 0, (description = "Propensity to save out of disposable income")
            EPS[Rg], 0, (description = "Consumption shock")
            TYR[Rg], 0, (description = "Direct-tax rate on the household base")
            YXN[Rg], 0, (description = "Nominal income outside the accounts")
            YXR[Rg], 0, (description = "Real income outside the accounts")
        end)
        for r in 1:R
            set_value!(TYR[Rg[r]], ty0[r])
            push!(starts, CBUD[Rg[r]] => d.c0_r[r])
        end
    end
    if ftxaux
        @auxiliaries(M, begin
            FTX[r = Rg], (description = "Net household transfer to government",
                          start = ftx0[ridx(r)])
        end)
        append!(starts, [FTX[Rg[r]] => ftx0[r] for r in 1:R])
    end
    benpar = prop && opts.benefit_timing === :lagged && opts.benefit_indexation === :none
    if benpar
        @parameters(M, begin BEN[Rg], 0, (description = "Benefit outlay") end)
        for r in 1:R; set_value!(BEN[Rg[r]], ben0[r]); end
    end
    if !prop && opts.benefit_timing === :current
        @parameters(M, begin FTXL[Rg], 0, (description = "Direct tax before benefits") end)
        for r in 1:R; set_value!(FTXL[Rg[r]], ty0[r] * d.bhi_r[r]); end
    end
    nfapaid && @parameters(M, begin NFAI[Rg], 0, (description = "Paid NFA interest") end)
    if _at_replacement(dfund)
        @parameters(M, begin DEPB[Rg], 0, (description = "Replacement at base prices") end)
        for r in 1:R; set_value!(DEPB[Rg[r]], fdep[r] * sum(d.cfc0[sectors_in(d, r)])); end
    end
    if ccr
        @parameters(M, begin
            CCR[Rg], 0, (description = "Corporate capital consumption per unit of corporate rental")
        end)
        for r in 1:R; set_value!(CCR[Rg[r]], ccr0[r]); end
    end
    if fis_itr
        if fscope == :regional
            @auxiliaries(M, begin ITR[Rg], (description = "Income-tax instrument", start = 0.0) end)
            append!(starts, [ITR[r] => 0.0 for r in Rg])
        else
            @auxiliaries(M, begin ITR, (description = "Income-tax instrument", start = 0.0) end)
            push!(starts, ITR => 0.0)
        end
    end
    vsym = opts.investment === :saving ? :ISC :
           opts.johansen_scaling === :additive ? :DPS : :PSC
    v0 = vsym === :DPS ? 0.0 : 1.0
    if invm && invreg
        vsym === :ISC && @auxiliaries(M, begin
            ISC[Rg], (description = "Investment scale", start = 1.0) end)
        vsym === :PSC && @auxiliaries(M, begin
            PSC[Rg], (description = "Saving-propensity scale", start = 1.0) end)
        vsym === :DPS && @auxiliaries(M, begin
            DPS[Rg], (description = "Saving-propensity shift", start = 0.0) end)
    elseif invm
        vsym === :ISC && @auxiliaries(M, begin
            ISC, (description = "Investment scale", start = 1.0) end)
        vsym === :PSC && @auxiliaries(M, begin
            PSC, (description = "Saving-propensity scale", start = 1.0) end)
        vsym === :DPS && @auxiliaries(M, begin
            DPS, (description = "Saving-propensity shift", start = 0.0) end)
    end
    ivs = !invm ? [] : invreg ? [M[vsym][r] for r in Rg] : [M[vsym]]
    vsym === :ISC && foreach(v -> set_lower_bound(v, 0.0), ivs)
    append!(starts, [v => v0 for v in ivs])
    if kss && pub_regional
        @auxiliaries(M, begin
            ISS[Rg], (description = "Investment scale on the stock", start = 1.0) end)
    elseif kss
        @auxiliaries(M, begin
            ISS, (description = "Investment scale on the stock", start = 1.0) end)
    end
    iss = !kss ? [] : pub_regional ? [M[:ISS][r] for r in Rg] : [M[:ISS]]
    foreach(v -> set_lower_bound(v, 0.0), iss)
    append!(starts, [v => 1.0 for v in iss])
    rowkind === :national &&
        @parameters(M, begin CATGTN, 0, (description = "National net-lending target") end)
    prop && opts.propensity_form !== :average &&
        @parameters(M, begin AUT[Rg], 0, (description = "Autonomous real consumption") end)
    prop && opts.propensity_source === :accounts && @parameters(M, begin
        ZSH[Rg], 0, (description = "Residual fund per unit of its base") end)
    if realised && pub_regional
        @parameters(M, begin GSTEER[Rg], 0, (description = "Debt steer on the solved outlay") end)
    elseif realised
        @parameters(M, begin GSTEER, 0, (description = "Debt steer on the solved outlay") end)
    end
    if (ancon && !realg) || realised
        if pub_regional
            @parameters(M, begin GRULE[Rg], 0, (description = "Lagged-priced spending rule") end)
            if realised
                for r in 1:R; set_value!(GRULE[Rg[r]], pb.g[r] - pb.dg[r]); end
            end
        else
            @parameters(M, begin GRULE, 0, (description = "Lagged-priced spending rule") end)
            realised && set_value!(GRULE, nb.g - nb.dg)
        end
    end
    if gspd && pub_regional
        @parameters(M, begin GSPD[Rg], 0, (description = "Duty receipts spent") end)
    elseif gspd
        @parameters(M, begin GSPD, 0, (description = "Duty receipts spent") end)
    end
    (GDEF, NBUD, CBUD, FTX, CATGT) = _objs(M, :GDEF, :NBUD, :CBUD, :FTX, :CATGT)
    gsolve && append!(starts, pub_regional ?
        [GDEF[Rg[r]] => pb.gdef[r] - pb.dg[r] for r in 1:R] : [GDEF => d.govdef0])
    if ancon
        @auxiliaries(M, begin
            ANC, (description = "Price-anchor scale on the lagged budgets", start = 1.0)
        end)
        @parameters(M, begin ANCW, 0, (description = "Weight of the index in the anchor row") end)
        push!(starts, ANC => 1.0)
        opts.flow_budget === :apart && @parameters(M, begin
            CBX[Rg], 0, (description = "The rule's flows out of the stocks, at their own value")
        end)
    end
    (ANC, GRULE, CBX) = _objs(M, :ANC, :GRULE, :CBX)
    invv(rr) = invreg ? M[vsym][rr] : M[vsym]
    ibq0(rr) = ancon ? (pub_regional ? IBUD[rr] * ANC : IBUD * ANC) :
        opts.investment === :saving ?
        (pub_regional ? IBUD[rr] * invv(rr) : IBUD * invv(rr)) :
        (pub_regional ? 1 * IBUD[rr] : 1 * IBUD)
    ibq(rr) = !kss ? ibq0(rr) : ibq0(rr) * (pub_regional ? M[:ISS][rr] : M[:ISS])
    gdef(rr) = pub_regional ? GDEF[rr] : GDEF
    # the netted receipts and the coupon stay at their own value; the rule carries the scale
    gdq(rr) = ancon && !gsolve ?
        ANC * (pub_regional ? GRULE[rr] : GRULE) + gdef(rr) : gdef(rr)
    nbud(rr) = pub_regional ? NBUD[rr] : NBUD
    nbq(rr) = ancon ? nbud(rr) * ANC : nbud(rr)
    cbq(rr) = !ancon || prop ? CBUD[rr] :
              CBX === nothing ? CBUD[rr] * ANC : CBUD[rr] * ANC + CBX[rr]
    ftq(rr) = ancon && !ftxaux ? FTX[rr] * ANC : FTX[rr]
    catq(rr) = ancon && opts.external.target === :gdp_share ? CATGT[rr] * ANC : CATGT[rr]
    itr(r) = fscope == :regional ? M[:ITR][r] : M[:ITR]
    return (; starts, benpar, ben0, ty0, ibq, itr, invv, vsym, gdq, nbq, cbq, ftq, catq)
end

"Value of a build expression at its start values, parameters at their set values."
_startval(x) = x isa Real ? Float64(x) :
    value(v -> is_fixed(v) ? fix_value(v) : start_value(v),
          x isa MPSGE.MPSGEScalarVariable ? MPSGE.get_variable(x) : x)

"Solved value of a stored expression; a structural zero stays zero."
_solved_value(x) = x isa Real ? Float64(x) : value(x)

"Given tier saving rates of region ri, none unless saving is split by source."
_skill_rates(opts, ri) = opts.saving_by_source !== :by_skill ? Float64[] :
    (sk = opts.skill_saving_rates; sk isa AbstractMatrix ? sk[ri, :] : sk)

"Whether the tiers save at the propensity scaled by their given rates."
_proportional(opts) =
    opts.saving_by_source === :by_skill && opts.skill_saving_level === :proportional

"Tier weights on the propensity, averaging one over benchmark tier income; none unless scaled."
function _tier_weights(opts, r, ri, y0)
    _proportional(opts) || return Float64[]
    sk = _skill_rates(opts, ri)
    sum(y0) > 0 || return ones(length(y0))
    den = sum(sk .* y0)
    den > 0 || refuse("skill_saving_level = :proportional weighs the propensity by the tier \
        rates, and every tier of $r that earns has a zero rate; give one a positive rate")
    return sk .* (sum(y0) / den)
end

"Saving rates of region ri's tiers at rest rate s."
_tier_rates(opts, hh, ri, s) = _proportional(opts) ? s .* hh.tw[ri] : _skill_rates(opts, ri)

"Rate on the rest of the base, autonomous real spending and the form, replicating the benchmark."
function _calibrate(opts, r, ri, c0, x, kbar0, ykd0, pcx0, tw)
    sup = opts.les_saving === :supernumerary
    prp = _proportional(opts)
    rest = c0 + x - (prp ? 0.0 : sum(ykd0; init = 0.0)) - (sup ? kbar0 : 0.0)
    xr = prp ? x : x - sum(_skill_rates(opts, ri) .* ykd0; init = 0.0)
    wmax = maximum((tw[k] for k in eachindex(tw) if ykd0[k] > 0); init = 1.0)
    prp && rest <= 0 && refuse("the saving base of region $r is not positive at base, so no \
        propensity replicates it")
    form = opts.propensity_form
    if form === :average || (form === :auto && xr >= 0)
        rest > 0 || refuse("the saving base of region $r is not positive at base, so no \
            propensity replicates it")
        s = xr / rest
        prp && s < 0 && any(!=(1), tw) && refuse("the saving of region $r is negative at \
            base, and the average form would dissave at rates that differ by tier; use \
            propensity_form = :auto")
        opts.saving_by_source === :uniform || s * wmax < 1 || refuse(prp ?
            "the saving of region $r sets a tier rate of one or more; narrow the spread of \
            skill_saving_rates" : "the saving of region $r leaves the income past the tiers \
            a propensity of one or more; lower skill_saving_rates")
        return s, 0.0, false
    end
    sm = form === :auto ? 0.0 : _perreg(opts.marginal_saving_rate, ri)
    aut = sm * rest - xr
    aut >= 0 || refuse("the marginal saving rate of region $r lies below its average rate \
        $(xr / rest), so its autonomous spending is negative; raise marginal_saving_rate")
    !prp || sm * wmax < 1 || refuse("the marginal saving rate of region $r sets a tier rate \
        of one or more; lower marginal_saving_rate or narrow the spread of skill_saving_rates")
    return sm, aut / pcx0, true
end

"Refuse a proportional Johansen scale on a propensity it cannot move."
function _check_johansen(opts, invreg, Rg, s, when)
    opts.investment === :johansen && opts.johansen_scaling === :proportional || return
    if invreg
        i = findfirst(<=(0), s)
        i === nothing || refuse("investment = :johansen scales the propensity in proportion, \
            and the rate on the rest of the base of $(Rg[i]) is not positive$when; use \
            johansen_scaling = :additive")
    else
        any(>(0), s) || refuse("investment = :johansen scales the pooled propensity in \
            proportion, and no region saves at a positive rate on the rest of its base$when; \
            use johansen_scaling = :additive")
    end
    return
end

"Direct-tax and household-budget constraints, and the propensity calibrated on the benchmark."
function _constrain_household!(M, bld)
    (; prop, ftxaux, fis_itr, opts, Rg, R, d, fsav, htix, gu, n, SK, NSK, Jr, payf, urfkv,
       partv, kinc, ownsplit, resid, ctxrecvv, beh, by_skill, starts, benpar, ben0, itr, invm,
       invreg, vsym, kapf, corp, pub_regional, invv, ancon, dfund, fdep, ccr, ccr0, ty0,
       gsolve, kret, U0) = bld
    (RA, HH, PFX, PDH, PC, CSHK, EPS, SPROP, TYR, YXN, YXR, BEN, FTX, FTXL, PLS, PL, LSC,
     LSCS, UR, URS, OWN, DEPB, CCR, KSC, PINV, CBUD, ANC, AUT, ZSH) =
        _objs(M, :RA, :HH, :PFX, :PDH, :PC, :CSHK, :EPS, :SPROP, :TYR, :YXN, :YXR, :BEN, :FTX,
                 :FTXL, :PLS, :PL, :LSC, :LSCS, :UR, :URS, :OWN, :DEPB, :CCR, :KSC, :PINV,
                 :CBUD, :ANC, :AUT, :ZSH)
    (prop || ftxaux || invm || ancon || gsolve || kret) || return (; hh = nothing)
    bs = benefit_shares(d, opts)
    bur0 = benefit_ur0(d, opts)
    urw = by_skill ? ur_weights(d, opts, U0; field = _benefit_field(opts)) : nothing
    itv(rr) = fis_itr ? MPSGE.get_variable(itr(rr)) : 0
    # take-home labour income per tier and in total, and the profit the household receives
    labk(rr, k) = (r = findfirst(==(rr), Rg); J = Jr[rr];
        opts.skills ?
        PLS[rr, SK[k]] * (payf[r] * sum(d.l0_skill[J, k])) * LSCS[rr, SK[k]] * urfkv(rr, k) *
            LSC[rr] * partv(rr, k) :
        PL[rr] * (payf[r] * sum(d.l0_skill[J, k])) * urfkv(rr, 1) * LSC[rr] * partv(rr))
    lab(rr) = (r = findfirst(==(rr), Rg);
        opts.skills ? sum(labk(rr, k) for k in 1:NSK) :
        PL[rr] * (payf[r] * sum(d.l0[Jr[rr]])) * urfkv(rr, 1) * LSC[rr] * partv(rr))
    prof(rr) = (r = findfirst(==(rr), Rg);
        ownsplit ? sum(OWN[rr, Rg[x]] * d.pish_r[x] * kinc(Rg[x]) for x in 1:R) :
        d.pish_r[r] * kinc(rr))
    base(rr) = lab(rr) + prof(rr) - (resid ? ctxrecvv(rr) : 0)
    pcx(r) = opts.les ?
        sum(d.theta_r[i, r] * PDH[htix[(i, r)]] for i in 1:n if d.theta_r[i, r] > 0) : PC[Rg[r]]
    urb(r) = (rr = Rg[r]; !beh(rr) ? bur0[r] : !by_skill ? MPSGE.get_variable(UR[rr]) :
        (wk = urw[r, :];
         sum(wk[k] * MPSGE.get_variable(URS[rr, SK[k]]) for k in 1:NSK) / sum(wk)))
    # the lagged outlay carries the anchor scale, as every lagged budget does
    benx(r) = benpar ? (ancon ? PFX * BEN[Rg[r]] * ANC : PFX * BEN[Rg[r]]) :
        opts.benefit_timing === :current ? bs[r] * urb(r) / (1 - urb(r)) * lab(Rg[r]) :
        opts.benefit_indexation === :cpi ? bs[r] * payf[r] * sum(d.l0[Jr[Rg[r]]]) * pcx(r) : 0
    # the closures behind the barrier compile once, not once per collecting method
    ben = map(_Fn(benx), 1:R)
    for r in 1:R
        benpar || !(opts.benefit_timing === :current || opts.benefit_indexation === :cpi) ||
            isapprox(_startval(ben[r]), ben0[r]; atol = 1e-9 * max(1.0, d.c0_r[r])) ||
            error("the benefit outlay of $(Rg[r]) misses its benchmark")
    end
    bb = prop ? map(_Fn(base), Rg) : nothing
    b0 = prop ? _startval.(bb) : Float64[]
    prop && any(<=(0), b0) && refuse("the direct-tax base of \
        $(Rg[findfirst(<=(0), b0)]) is not positive at base, so no rate replicates the take")
    if prop
        for r in 1:R
            ty0[r] * d.bhi_r[r] / b0[r] < INCOME_TAX_CAP || refuse("the benchmark direct-tax \
                rate of $(Rg[r]) on the household base reaches the cap of $INCOME_TAX_CAP")
        end
    end
    if ftxaux
        for r in 1:R
            rr = Rg[r]
            tax = prop ? (TYR[rr] + itv(rr)) * (d.bhi_r[r] / b0[r]) * bb[r] :
                  ancon ? PFX * FTXL[rr] * ANC : PFX * FTXL[rr]
            @aux_constraint(M, FTX[rr], MPSGE.get_variable(FTX[rr]) * PFX - (tax - ben[r]))
        end
    end
    prop || return (; hh = (; starts, benpar, ben, prop))
    # the saving funds: capital consumption and corporate retention, at the owner's shares
    pinv(x) = pub_regional ? PINV[Rg[x]] : PINV
    own(rr, f) = (r = findfirst(==(rr), Rg);
        ownsplit ? sum(OWN[rr, Rg[x]] * f(x) for x in 1:R) : f(r))
    depx(rr) = dfund === :rental ?
            own(rr, x -> fdep[x] * _cfcsh(d, x) * kinc(Rg[x]) / kapf[x]) :
        dfund === :replacement ?
            own(rr, x -> DEPB[Rg[x]] * KSC[Rg[x]] * pinv(x)) :
        dfund === :benchmark ? own(rr, x -> DEPB[Rg[x]] * pinv(x)) : 0
    retx(rr) = opts.corporate_saving !== :enterprise ? 0 : ccr ?
        own(rr, x -> corp.kappa[x] * ((corp.sc[x] - CCR[Rg[x]]) / kapf[x]) * kinc(Rg[x])) :
        own(rr, x -> corp.kappa[x] * (corp.sc[x] / kapf[x]) * kinc(Rg[x]))
    rentx(rr) = own(rr, x -> kinc(Rg[x]) / kapf[x])
    accts = opts.propensity_source === :accounts
    onrent = opts.residual_fund === :rental
    zbx(rr) = onrent ? rentx(rr) : bb[findfirst(==(rr), Rg)]
    zfx(rr) = accts ? ZSH[rr] * zbx(rr) : 0
    dep = map(_Fn(depx), Rg)
    ret = map(_Fn(retx), Rg)
    zf = map(_Fn(zfx), Rg)
    dep0, ret0 = _startval.(dep), _startval.(ret)
    cck0 = [ccr ? corp.kappa[x] * ccr0[x] * _startval(kinc(Rg[x])) / kapf[x] : 0.0 for x in 1:R]
    rent = map(_Fn(rentx), Rg)
    rent0 = _startval.(rent)
    zb0 = onrent ? rent0 : b0
    xres = _saving0(d) .- dep0 .- ret0
    xobs = _observed_saving(d, opts)
    obs = .!isnan.(xobs)
    x0 = [obs[r] ? xobs[r] : xres[r] for r in 1:R]
    z0 = [obs[r] ? xres[r] - xobs[r] : 0.0 for r in 1:R]
    for r in 1:R
        obs[r] && z0[r] != 0 && zb0[r] <= 0 && refuse("the observed household saving of \
            $(Rg[r]) leaves a residual fund, and its household has no base to carry it")
    end
    zsh0 = [obs[r] && zb0[r] > 0 ? z0[r] / zb0[r] : 0.0 for r in 1:R]
    if accts
        for r in 1:R; set_value!(ZSH[Rg[r]], zsh0[r]); end
    end
    funds0 = dep0 .+ ret0 .+ (onrent ? z0 : zeros(R))
    phi = [rent0[r] > 0 ? funds0[r] / rent0[r] : 0.0 for r in 1:R]
    for r in 1:R
        (rent0[r] > 0 ? phi[r] < 1 : funds0[r] <= 0) || refuse("the funds saved apart by \
            $(Rg[r]) take its whole owned rental or more at base; " * (onrent && obs[r] ?
            "on the observed saving the funds sum to the private less the observed \
            saving whichever are built; set residual_fund = :income" : "drop a fund"))
        onrent || zsh0[r] < 1 || refuse("the residual fund of $(Rg[r]) takes its whole \
            direct-tax base or more at base")
        d.c0_r[r] + x0[r] > 0 || refuse("the saving base of $(Rg[r]) is not positive at base, \
            so no propensity replicates it")
    end
    tiers = opts.saving_by_source === :by_skill
    ykd(r, k) = labk(Rg[r], k) * (1 - (TYR[Rg[r]] + itv(Rg[r])) * (d.bhi_r[r] / b0[r]))
    ykd0 = [tiers ? [_startval(ykd(r, k)) for k in 1:NSK] : Float64[] for r in 1:R]
    kbar0 = [opts.les ? gu[r] * sum(d.gamma0[:, r]) : 0.0 for r in 1:R]
    pcx0 = _startval.(map(_Fn(pcx), 1:R))
    tw = [_tier_weights(opts, Rg[r], r, ykd0[r]) for r in 1:R]
    cal = [_calibrate(opts, Rg[r], r, d.c0_r[r], x0[r], kbar0[r], ykd0[r], pcx0[r], tw[r])
           for r in 1:R]
    s, aut = first.(cal), getindex.(cal, 2)
    opts.welfare === :saving && any(last.(cal)) && refuse("welfare = :saving weighs saving at \
        the benchmark average rate, and $(Rg[findfirst(last.(cal))]) calibrates an affine \
        propensity; use propensity_form = :average")
    mpc = [Rg[r] for r in 1:R if (1 - s[r]) * max(1, 1 - phi[r], onrent ? 1 : 1 - zsh0[r]) > 1]
    isempty(mpc) || @warn "the propensity spends more than a whole unit of disposable income \
        at the margin in $(join(mpc, ", "))"
    opts.welfare === :saving && any(<=(0), x0) &&
        refuse("welfare = :saving weighs saving in a Cobb-Douglas measure, and the household \
            saving of $(Rg[findfirst(<=(0), x0)]) is not positive at base")
    _check_johansen(opts, invreg, Rg, s, "")
    for r in 1:R
        set_value!(SPROP[Rg[r]], s[r])
        AUT === nothing || set_value!(AUT[Rg[r]], aut[r])
        # the owner's income is left unbounded below, so a borrower's can fall below zero
        delete_lower_bound(MPSGE.get_variable(RA[Rg[r]]))
    end
    # the income the propensity spends from, before the funds are saved apart
    yinc = Vector{Any}(undef, R)
    for r in 1:R
        rr = Rg[r]
        isapprox(_saving0(d)[r], MPSGE.consumer_income(RA[rr]) - d.borrow0_r[r];
                 atol = 1e-6 * max(1.0, d.c0_r[r])) ||
            error("the owner household of $rr starts off its benchmark saving")
        # committed spending, as bought and before the shock scales it
        cells = opts.les ? [i for i in 1:n if d.gamma0[i, r] > 0] : Int[]
        Kb = sum(PDH[htix[(i, r)]] * (d.gamma0[i, r] * gu[r]) for i in cells; init = 0)
        K = sum(PDH[htix[(i, r)]] * (d.gamma0[i, r] * gu[r]) * CSHK[rr] for i in cells; init = 0)
        cdom = MPSGE.get_variable(HH[rr]) - PFX * fsav(r) + K
        yinc[r] = cdom + MPSGE.get_variable(RA[rr]) - PFX * d.borrow0_r[r] + PFX * YXN[rr] +
                  YXR[rr] * pcx(r)
        yb = yinc[r] - dep[r] - ret[r] - zf[r]
        sc(sr) = opts.investment !== :johansen ? sr :
            opts.johansen_scaling === :proportional ?
                sr * MPSGE.get_variable(invv(rr)) : sr + MPSGE.get_variable(invv(rr))
        a(sr) = (1 - EPS[rr]) * (1 - sc(sr))
        sup = opts.les_saving === :supernumerary
        sk = _proportional(opts) ? [SPROP[rr] * w for w in tw[r]] : _skill_rates(opts, r)
        yk = tiers ? [ykd(r, k) for k in 1:NSK] : Any[]
        rest = yb - (sup ? Kb : 0) - sum(yk; init = 0)
        spend = (sup ? (1 - EPS[rr]) * Kb : 0) +
                sum(a(sk[k]) * yk[k] for k in eachindex(yk); init = 0) +
                a(SPROP[rr]) * rest
        AUT === nothing || (spend = spend + (1 - EPS[rr]) * AUT[rr] * pcx(r))
        @aux_constraint(M, CBUD[rr], cdom - spend)
    end
    hh = (; starts, benpar, ben, prop, bb, b0, dep, ret, zf, dep0, ret0, xb = x0,
            x = copy(x0), kbar0, ykd0, pcx0, rent0, obs, fdep, dfund, invreg, sb = s, autb = aut,
            zsh0, tw, ccr0, cck0, yinc, rent)
    return (; hh)
end

"The investment or saving scale against the lending target or the index it pins."
function _constrain_investment!(M, bld)
    (; invm, rowkind, invreg, vsym, Rg, R, res_r, netlend, nlinc, openidx, cpi, wpeg, opts,
       d, Jr, keep_external, pub_regional, trfv, chhq, ctxrecvv, nb, ibq) = bld
    invm || return
    (PFX, CATGT, CATGTN, CBUD, FTX, GDEF, DINT, NBUD) =
        _objs(M, :PFX, :CATGT, :CATGTN, :CBUD, :FTX, :GDEF, :DINT, :NBUD)
    V(rr) = invreg ? M[vsym][rr] : M[vsym]
    idx(rr) = opts.external.numeraire == :wage ? wpeg(rr) : cpi(rr)
    widx = _world_index(bld)
    lend(rr) = netlend(rr, 0; hom = true) - PFX * CATGT[rr]
    if rowkind === :target_all
        for rr in Rg
            @aux_constraint(M, V(rr), lend(rr))
        end
    elseif rowkind === :target_res
        for rr in Rg
            @aux_constraint(M, V(rr), rr == Rg[res_r] ? idx(rr) - PFX : lend(rr))
        end
    elseif rowkind === :peg_world
        @aux_constraint(M, V(""), widx() - PFX)
    else
        row = pub_regional ? sum(netlend(rr, 0; hom = true) for rr in Rg) :
            sum(nlinc(rr; hom = true) for rr in Rg) -
            PFX * (sum(CBUD[rr] + trfv(rr) + FTX[rr] + chhq(rr) + ctxrecvv(rr) - DINT[rr]
                       for rr in Rg) + GDEF + ibq("") + (nb.n > 0 ? NBUD : 0))
        set_value!(CATGTN, _startval(row))
        @aux_constraint(M, V(""), row - PFX * CATGTN)
    end
    return
end

"The world index a scale pegs: the external account's, else the regions' weighted."
function _world_index(bld)
    (; keep_external, openidx, wpeg, cpi, opts, d, Jr, Rg, R) = bld
    wage = opts.external.numeraire == :wage
    return () -> keep_external ? openidx() :
        wage ? sum(wpeg(rr) * sum(d.l0[Jr[rr]]) for rr in Rg) / sum(d.l0) :
        sum(sum(d.cons0[:, r]) / sum(d.cons0) * cpi(Rg[r]) for r in 1:R)
end

"The anchor scale against the world index where the run weights it in, else at one."
function _constrain_anchor!(M, bld)
    bld.ancon || return
    (ANC, ANCW, PFX) = _objs(M, :ANC, :ANCW, :PFX)
    widx = _world_index(bld)
    @aux_constraint(M, ANC,
        ANCW * (widx() - PFX) + (1 - ANCW) * (MPSGE.get_variable(ANC) - 1))
    return
end

"Solved price-anchor scale, one where the build carries none."
_anc(mm) = (a = get(MPSGE.object_dict(mm.m), :ANC, nothing); a === nothing ? 1.0 : value(a))

"Realised consumption budget of r; the rule's scaled parameter, its stock flows at value."
_cbud(mm, r) = value(mm.m[:CBUD][r]) * (mm.opts.household === :rule ? _anc(mm) : 1.0) +
    (haskey(MPSGE.object_dict(mm.m), :CBX) ? value(mm.m[:CBX][r]) : 0.0)

"Realised direct-tax transfer of r; the rule's lagged parameter carries the anchor scale."
_ftx(mm, r) = value(mm.m[:FTX][r]) *
    (mm.opts.household === :rule && mm.opts.benefit_timing === :lagged ? _anc(mm) : 1.0)

"Whether a behavioural wage curve fixes the price level by itself, on any tier."
function _labour_anchors(mm, lalpha, lgamma, by_skill)
    d = mm.d
    R, K = size(lalpha)
    lax = labour_axis(mm.opts)
    bm = _lab_field(mm.opts.labour.beta, lax, R, K, by_skill, "labour beta")
    sm = _lab_field(mm.opts.labour.sigma, lax, R, K, by_skill, "labour sigma")
    for ri in 1:R, k in 1:K
        _behavioural(mm, d.regions[ri]) || continue
        a, b, g, s = lalpha[ri, k], bm[ri, k], lgamma[ri, k], sm[ri, k]
        (abs(s + a * (1 - g) - 1) > 1e-12 || (s == 0 && b == 0 && a * g == 0)) && return true
    end
    return false
end

"Refuse a period whose budgets under the anchor scale sum to no positive level."
function _check_anchor!(ctx, t)
    (; mm, M, Rg, pub, nagent, IVR, nb, prop) = ctx
    gr = get(MPSGE.object_dict(M), :GRULE, nothing)
    # the scale on the stock absorbs the anchor on the investment budget
    ib = _stock_investment(mm.opts) ? 0.0 :
         pub ? sum(value(M[:IBUD][r]) for r in Rg) : value(M[:IBUD])
    v = sum(gr === nothing ? 0.0 : value(pub ? gr[Rg[i]] : gr) for i in 1:nagent) + ib +
        (pub ? sum(value(M[:NBUD][Rg[ri]]) for ri in IVR; init = 0.0) :
               (nb.n > 0 ? value(M[:NBUD]) : 0.0)) +
        (prop ? 0.0 : sum(value(M[:CBUD][r]) for r in Rg))
    v > 0 || error("period $t: the budgets the anchor scale multiplies sum to $v, so no \
        positive scale holds the price index")
    return
end

"Refuse household options that have no effect in this run."
function _check_household(opts, dyn, d)
    check_option(dyn.interest_entry, :interest_entry)
    if dyn.interest_entry !== DynOptions().interest_entry
        opts.household === :propensity && refuse("interest_entry places the interest the rule's \
            households receive on the stocks, and household = :propensity takes it as outside \
            income; drop it")
        all(iszero, dyn.debt_interest) && all(iszero, dyn.nfa_interest) && refuse("interest_entry \
            places the interest on the stocks, and with debt_interest and nfa_interest at zero \
            there is none; drop it")
        dyn.n_periods >= 2 || refuse("interest_entry places the interest on the stocks, which \
            the rule first receives in period two, and this run has one period; drop it")
        opts.fiscal === :balanced && dyn.debt_accumulation === :deviation &&
            debt_deviation_basis_of(opts, dyn) === :nominal && dyn.gdef_path === nothing &&
            all(iszero, dyn.debt0) && all(iszero, dyn.nfa_interest) && refuse("interest_entry \
            places the interest on the stocks, and fiscal = :balanced holds the deficit at its \
            benchmark in money, so the debt keeps its zero opening stock and pays no coupon; \
            drop it")
        all(r -> household_closure(dyn, r) === :frozen, d.regions) && refuse("interest_entry \
            places the interest in the rule's target, which closure = :frozen holds at base in \
            every region; drop it")
    end
    if opts.household === :rule && any(!=(CONSTRAINED_SHARE_DEFAULT), dyn.constrained_share)
        dyn.consumption_clip === :share || refuse("constrained_share weights the households \
            that consume their resources under consumption_clip = :share, and this run sets \
            consumption_clip = :$(dyn.consumption_clip); set consumption_clip = :share, or \
            drop it")
        all(r -> household_closure(dyn, r) === :frozen, d.regions) && refuse("constrained_share \
            weights the rule's target, which closure = :frozen holds at base in every region; \
            drop it")
    end
    opts.household === :propensity || return
    bad = String[]
    any(r -> household_closure(dyn, r) !== :return_to_base, d.regions) && push!(bad, "closure")
    any(!=(RHO1_DEFAULT), dyn.rho1) && push!(bad, "rho1")
    any(!=(CONSUMPTION_EXPECT_WEIGHT_DEFAULT), dyn.consumption_expect_weight) &&
        push!(bad, "consumption_expect_weight")
    any(!=(CONSTRAINED_SHARE_DEFAULT), dyn.constrained_share) && push!(bad, "constrained_share")
    dyn.consumption_clip === :capacity || push!(bad, "consumption_clip")
    any(!=(BENEFITS_DEFAULT), dyn.benefits) && all(iszero, dyn.gov_income_elasticity) &&
        push!(bad, "benefits")
    dyn.migration_demand === :scaled && push!(bad, "migration_demand = :scaled")
    dyn.current_residual === :consumption && push!(bad, "current_residual = :consumption")
    any(dyn.xi(r, t) != 1 for r in d.regions, t in 2:dyn.n_periods) && push!(bad, "xi")
    isempty(bad) || refuse("$(join(bad, ", ")) shape the consumption rule, which \
        household = :propensity does not build; set household = :rule, or drop them")
    return
end

"Refuse the investment and foreign-interest settings the closures cannot carry."
function _check_investment(opts, dyn, d)
    any(x -> !(0 < x <= 1), dyn.investment_adj_speed) && refuse("investment_adj_speed is the \
        share of the gap closed each period, so it lies in (0, 1]; set it there")
    kret = opts.capital_supply === :return
    kret && dyn.capital_accum && refuse("capital_supply = :return solves the stock within the \
        period, so capital_accum carries no stock; set capital_accum = false")
    kret || dyn.return_path === nothing || refuse("return_path holds the return under \
        capital_supply = :return, which this build does not set; drop it")
    if _stock_investment(opts)
        rinv = opts.return_investment
        alt = kret ? "return_investment = :rule" : "drop return_investment"
        dyn.investment_closure === :fixed || refuse("return_investment = :$rinv sets \
            investment from the stock, which investment_closure = :$(dyn.investment_closure) \
            would scale; set investment_closure = :fixed or $alt")
        dyn.investment_allocation === :fixed || refuse("return_investment = :$rinv sets each \
            region's investment from its stock, which investment_allocation = \
            :$(dyn.investment_allocation) would move across regions; set \
            investment_allocation = :fixed")
    end
    if opts.return_investment === :replacement
        any(<(0), dyn.inv_return_elast) && refuse("return_investment = :replacement moves \
            investment with the return over replacement cost, and a negative inv_return_elast \
            drives the stock away from it; set it non-negative")
        dyn.capital_accum && !(dyn.capital_growth === :balanced ||
                               dyn.capital_base === :investment_ratio) &&
            refuse("return_investment = :replacement holds the stock at the base return only \
                where depreciation plus growth equals net investment over the stock, which \
                capital_growth = :none breaks under capital_base = $(repr(dyn.capital_base)); \
                set capital_growth = :balanced or capital_base = :investment_ratio")
    end
    if kret && dyn.return_path !== nothing
        ts = 2:dyn.n_periods
        all(dyn.return_path(r, t) > 0 for r in d.regions, t in ts) || refuse("return_path \
            must be positive, since the stock it holds needs a positive rental")
        opts.capital_market === :national &&
            !all(allequal(dyn.return_path(r, t) for r in d.regions) for t in ts) &&
            refuse("a national capital market holds one rental, so return_path must be \
                common across regions")
    end
    if opts.investment !== :budget
        dyn.investment_closure === :fixed || refuse("investment_closure = \
            $(dyn.investment_closure) scales the investment budget before the solve, and \
            investment = $(opts.investment) sets it in the solve; use investment_closure = :fixed")
        dyn.anchor === :strict && refuse("anchor = :strict refuses the index peg that \
            investment = $(opts.investment) builds; use anchor = :require")
    end
    opts.nfa_interest_incidence === :paid || return
    keep = has_external(opts)
    keep || dyn.nfa_basis === :current_account || refuse("paid NFA interest on the closed \
        table needs the nominal stock, whose interest sums to zero; set \
        nfa_basis = :current_account")
    if keep && opts.export_agents === :region
        R = length(d.regions)
        xrg = [r for r in 1:R if any(d.exp0[j] > 0 for j in sectors_in(d, r))]
        out = [d.regions[r] for r in 1:R if !(r in xrg) &&
               (_perreg(dyn.nfa0, r) != 0 || _perreg(dyn.nfa_interest, r) != 0)]
        isempty(out) || refuse("paid NFA interest is charged to each region's own \
            rest-of-world agent, and $(join(out, ", ")) exports nothing, so has none; \
            set export_agents = :world")
    end
    return
end

"Refuse the foreign-stock settings that nothing reads or no closure can carry."
function _check_nfa(opts, dyn, d)
    check_option(dyn.nfa_feedback, :nfa_feedback)
    check_option(dyn.nfa_spending_entry, :nfa_spending_entry)
    R = length(d.regions)
    zs = zero_sum(d, opts)
    zs && !allequal(_region_vec(dyn.nfa_interest, R)) && refuse("nfa_interest varies by region on \
        a table with no live external account, whose foreign stocks sum to zero; one region's \
        receipt is another's payment, so the rates must agree")
    zs && any(!iszero, dyn.nfa_interest) &&
        abs(sum(_region_vec(dyn.nfa0, R))) > 1e-9 * sum(d.bhi_r) && refuse("nfa_interest on a \
        table with no live external account needs opening foreign stocks that sum to zero, or \
        the interest is income nobody pays and the sum compounds whatever is spent")
    nom = dyn.nfa_basis === :current_account
    nom && opts.public_agents !== :regional && refuse("nfa_basis = :current_account reads each \
        region's net-lending row, which public_agents = :national does not build; set \
        public_agents = :regional")
    nom && opts.tax_incidence !== :source_region && refuse("nfa_basis = :current_account needs \
        each government's take raised in its own region, and tax_incidence = \
        $(opts.tax_incidence) pools it; set tax_incidence = :source_region")
    !nom && any(!iszero, dyn.nfa_interest) && (opts.new_capital_ownership === :saving ||
        !(ownership_matrix(d, opts) ≈ Matrix{Float64}(I, R, R))) && refuse("nfa_interest on the \
        trade-basis stock remunerates financing the ownership matrix already remunerates; set \
        nfa_basis = :current_account")
    sig = dyn.nfa_spending_entry !== DynOptions().nfa_spending_entry
    opts.household === :propensity && sig && refuse("nfa_spending_entry places the rule's \
        spending out of the foreign stock, and household = :propensity spends it from outside \
        income; drop it")
    nfb = nfa_feedback_of(opts, dyn) === :consumption
    # :signal is what turns :auto off here, so the value is read
    off = nfa_feedback_of(opts, _with(dyn; nfa_spending_entry = :budget)) === :consumption
    sig && !nfb && !off && refuse("nfa_spending_entry = :signal places spending out of the \
        foreign stock, which nfa_feedback resolves to none here; drop it")
    nfb && sig && all(r -> household_closure(dyn, r) === :frozen, d.regions) &&
        refuse("nfa_spending_entry = :signal spends through the consumption signal, which \
            closure = :frozen reads in no region; set nfa_spending_entry = :budget")
    dyn.nfa_feedback === :consumption && regional_fsav(opts) && opts.external.target === :none &&
        opts.external.balance === :fixed_savings && refuse("nfa_feedback = :consumption \
        spends to steer the foreign stocks, and the per-region foreign-saving lever under fixed \
        saving leaves a root at 1 + nfa_interest whatever is spent; set nfa_feedback = :none")
    nfb && opts.external.target !== :none && refuse("nfa_feedback = :consumption steers the \
        foreign stock through spending, and the lending target external.target = \
        :$(opts.external.target) sets its flow already; set nfa_feedback = :none")
    zs && R < 2 && dyn.nfa_feedback === :consumption && refuse("nfa_feedback = :consumption \
        steers foreign stocks that sum to zero, and a single region on a table with no live \
        external account carries none; set nfa_feedback = :none")
    dyn.nfa_feedback_speed isa Symbol && check_option(dyn.nfa_feedback_speed, :nfa_feedback_speed)
    dyn.nfa_feedback_speed === DynOptions().nfa_feedback_speed || nfb ||
        refuse("nfa_feedback_speed sets the spending response to the foreign stock, which \
            nfa_feedback = :none does not build; drop it")
    check_option(dyn.nfa_rate_weights, :nfa_rate_weights)
    check_option(dyn.nfa_rate_map, :nfa_rate_map)
    tv = dyn.nfa_target_speed
    tv isa Symbol && check_option(tv, :nfa_target_speed)
    tv === DynOptions().nfa_target_speed || nfb && dyn.nfa_feedback_speed isa Symbol ||
        refuse("nfa_target_speed sets the root a measured or import-share nfa_feedback_speed \
            places, and this run gives the rates or builds no feedback; drop it")
    if !(tv isa Symbol)
        low = [d.regions[ri] for (ri, x) in enumerate(_region_vec(tv, R))
               if x <= _perreg(dyn.nfa_interest, ri)]
        isempty(low) || refuse("nfa_target_speed must exceed nfa_interest, or the target root is \
            one or above; it does not for $(join(low, ", "))")
    end
    meas = _nfa_measured(opts, dyn)
    dyn.nfa_rate_weights === DynOptions().nfa_rate_weights || meas || refuse("nfa_rate_weights \
        shapes a measured nfa_feedback_speed, which this run does not measure; drop it")
    dyn.nfa_rate_map === DynOptions().nfa_rate_map || meas || refuse("nfa_rate_map sets the map \
        a measured nfa_feedback_speed is placed on, which this run does not measure; drop it")
    meas || return
    dyn.nfa_rate_map === :impact && dyn.n_periods == 2 && refuse("nfa_rate_map = :impact places \
        the root of the impact map, which over two periods is the own recursion the default \
        places; drop it")
    tvs = nfa_target_speed_of(opts, dyn, R)
    allequal(_region_vec(dyn.nfa_interest, R)) && allequal(tvs) || refuse("nfa_feedback_speed = \
        :measured places one root, 1 + nfa_interest less the target speed, and a rate varies by \
        region; give the rates, or set nfa_feedback_speed = :import_share")
    _perreg(dyn.nfa_interest, 1) < tvs[1] || refuse("nfa_feedback_speed = :measured places the \
        root at 1 + nfa_interest less the target speed, debt_feedback_speed by default, which \
        at or above one compounds the stock; set the speed above nfa_interest with \
        debt_feedback_speed or nfa_target_speed, or give the rates")
    insig = [x for (x, on) in (("nfa_spending_entry", sig), ("interest_entry",
             dyn.interest_entry === :signal && any(!iszero, dyn.nfa_interest))) if on]
    opts.household === :rule && dyn.consumption_clip === :capacity && !isempty(insig) &&
        refuse("nfa_feedback_speed = :measured needs one response for either sign of the stock, \
            and under consumption_clip = :capacity the signal, where $(join(insig, " and ")) = \
            :signal place$(length(insig) == 1 ? "s" : "") the stock's flows, passes a fall whole \
            and a rise damped by the rule's weights; set $(join(insig, " and ")) = :budget, \
            nfa_feedback_speed = :import_share, or give the rates")
    scar = [r for r in d.regions if household_closure(dyn, r) === :scarred]
    opts.household === :rule && dyn.consumption_clip === :capacity && !isempty(scar) &&
        refuse("nfa_feedback_speed = :measured needs one response for either sign of the stock, \
            and under consumption_clip = :capacity the scarred signal of $(join(scar, ", ")) \
            reads realised income, which the stock's flows move, and passes a fall whole and a \
            rise damped by the rule's weights; set nfa_feedback_speed = :import_share or give \
            the rates, or set consumption_clip = :floor_only")
    return
end

"Closure state of the period loop, and the propensity restored or set on the accumulated stock."
function _dyn_closure(dc)
    (; mm, dyn, d, R, Rg, kbase, depr, ownw, M) = dc
    # the solved transfer anticipated on last period's base, and the outside income spent
    ftxa = zeros(R)
    yxs = zeros(R)
    hh = mm.hh
    if hh !== nothing && hh.prop
        o = mm.opts
        (SPROP, AUT, ZSH, DEPB, CCR) = _objs(M, :SPROP, :AUT, :ZSH, :DEPB, :CCR)
        hh.x .= hh.xb
        s, aut, zsh = copy(hh.sb), copy(hh.autb), copy(hh.zsh0)
        acc = _at_replacement(hh.dfund) && dyn.capital_accum
        cfct = [sum(d.cfc0[sectors_in(d, r)]) for r in 1:R]
        db = hh.fdep .* (acc ? depr .* kbase : cfct)
        # the corporate cfc the enterprise fund nets moves with the fund's replacement base
        ccf = CCR === nothing || !acc ? ones(R) : db ./ cfct
        if acc
            dep0 = ownw * db
            ret0 = hh.ret0 .- ownw * (hh.cck0 .* (ccf .- 1))
            onrent = o.residual_fund === :rental
            zb0 = onrent ? hh.rent0 : hh.b0
            for ri in 1:R
                xres = _saving0(d)[ri] - dep0[ri] - ret0[ri]
                if hh.obs[ri]
                    zsh[ri] = zb0[ri] > 0 ? (xres - hh.xb[ri]) / zb0[ri] : 0.0
                else
                    hh.x[ri] = xres
                end
                fund = dep0[ri] + ret0[ri] + (onrent ? zsh[ri] * zb0[ri] : 0.0)
                (hh.rent0[ri] > 0 ? fund < hh.rent0[ri] : fund <= 0) || refuse("on the \
                    accumulated stock the funds saved apart by $(Rg[ri]) take its whole owned \
                    rental or more at base; drop a fund")
                onrent || zsh[ri] < 1 || refuse("on the accumulated stock the residual fund of \
                    $(Rg[ri]) takes its whole direct-tax base or more at base")
                s[ri], aut[ri], aff = _calibrate(o, Rg[ri], ri, d.c0_r[ri], hh.x[ri],
                                                 hh.kbar0[ri], hh.ykd0[ri], hh.pcx0[ri],
                                                 hh.tw[ri])
                aff && o.welfare === :saving && refuse("welfare = :saving weighs saving at the \
                    benchmark average rate, and on the accumulated stock $(Rg[ri]) calibrates \
                    an affine propensity; use propensity_form = :average")
                hh.x[ri] > 0 || o.welfare !== :saving || refuse("welfare = :saving weighs \
                    saving in a Cobb-Douglas measure, and on the accumulated stock the \
                    household saving of $(Rg[ri]) is not positive at base")
            end
            _check_johansen(o, hh.invreg, Rg, s, " on the accumulated stock")
        end
        for ri in 1:R
            set_value!(SPROP[Rg[ri]], s[ri])
            AUT === nothing || set_value!(AUT[Rg[ri]], aut[ri])
            ZSH === nothing || set_value!(ZSH[Rg[ri]], zsh[ri])
            DEPB === nothing || set_value!(DEPB[Rg[ri]], db[ri])
            CCR === nothing || set_value!(CCR[Rg[ri]], hh.ccr0[ri] * ccf[ri])
        end
    end
    # the last accepted period's household income and funds, which a refusal reports
    hhlast = Dict{String,NamedTuple}()
    return (; ftxa, yxs, hhlast)
end

"The period's shock, tax rate, benefit and outside income, and the anticipated transfer."
function _hh_update!(ctx, t, ri, r, ben)
    (; mm, dyn, M, fiscb, debtint, nfaint, nfa_nom, pub, bshare, wealth, ftxa, fis_itr,
       fscope, yxs, nfaspend, pcons) = ctx
    hh = mm.hh
    e = dyn.epsilon(r, t)
    e < 1 || refuse("period $t: the consumption shock of $r is $e; it must stay below one")
    set_value!(M[:EPS][r], e)
    ty = _income_tax_rate(mm.d, dyn, ri, fiscb.tyb[ri]; fiscb.tyd)
    set_value!(M[:TYR][r], ty)
    hh.benpar && set_value!(M[:BEN][r], ben)
    unpaid = mm.opts.nfa_interest_incidence === :unfunded
    coupon = dyn.debt_interest_incidence === :unfunded ?
        (pub ? debtint[ri] : debtint[1] * bshare[ri]) : 0.0
    set_value!(M[:YXN][r], coupon + (unpaid && nfa_nom ? nfaint[ri] : 0.0))
    yxs[ri] = dyn.income_spillover(r, t) + _perreg(dyn.wealth_mpc, ri) * wealth[r] +
              nfaspend(ri, pcons[r])
    set_value!(M[:YXR][r], (unpaid && !nfa_nom ? nfaint[ri] : 0.0) + yxs[ri])
    it = fis_itr ? value(fscope == :regional ? M[:ITR][r] : M[:ITR]) : 0.0
    ftxa[ri] = (ty + it) * (mm.d.bhi_r[ri] / hh.b0[ri]) * value(hh.bb[ri]) -
               (hh.benpar ? ben : value(hh.ben[ri]))
    return
end

"The rule's transfer: the lagged outlay, indexed, or paid in the solve."
function _rule_ftx!(ctx, ri, r, tax, ben)
    (; mm, M, pcons, ftxa) = ctx
    if mm.opts.benefit_timing === :current
        set_value!(M[:FTXL][r], tax)
        ftxa[ri] = tax - ben
    elseif mm.opts.benefit_indexation === :cpi
        set_value!(M[:FTX][r], tax - ben * pcons[r])
    else
        set_value!(M[:FTX][r], tax - ben)
    end
    return
end

"Foreign interest paid through the owner household, zero-sum on the closed table."
function _pay_nfa!(ctx)
    (; M, Rg, nfaint, nfa_nom, pcons, keep_external, d) = ctx
    v = [nfa_nom ? nfaint[ri] : nfaint[ri] * pcons[r] for (ri, r) in enumerate(Rg)]
    keep_external || abs(sum(v)) <= 1e-6 * sum(d.bhi_r) ||
        error("the paid NFA interest sums to $(sum(v)) on the closed table, income nobody pays")
    for (ri, r) in enumerate(Rg)
        set_value!(M[:NFAI][r], v[ri])
    end
    return
end

"Whether the carbon receipts go to a government whose realised deficit saves them."
_carbon_saved(opts) = opts.carbon !== :none && opts.carbon_revenue === :government &&
    deficit_closure_of(opts) === :realised

"How the depreciation fund is held and the setting that scales it with capital, where one builds."
function _fund_hint(mm)
    dfund = mm.hh.dfund
    (_at_replacement(dfund) && mm.opts.corporate_cfc === ModelOptions().corporate_cfc) ||
        return ""
    return "; depreciation_fund = :$dfund holds the depreciation fund at replacement cost \
        whatever the capital earns, and depreciation_fund = :rental scales it with capital \
        income"
end

"The refusal of a household with no income left, stated on the last accepted period."
function _no_income(dc, t, ri, r)
    o = dc.mm.opts
    msg = "period $t: the consuming household of $r has no income left to spend"
    last = get(dc.hhlast, r, nothing)
    last === nothing && return msg
    sig(x) = round(x; sigdigits = 4)
    msg *= "; in period $(last.t), the last accepted, its income after direct tax was \
        $(sig(last.yinc))" * (last.funds > 0 ? " against $(sig(last.funds)) in funds saved \
        apart" : "")
    # name a cause only where it accounts for the shortfall
    last.dep > 0 && last.over && (msg *= _fund_hint(dc.mm))
    if _carbon_saved(o) && last.carb > 0 && last.carb >= last.yinc - last.funds
        # no rebate where the ETS clears on the receipts or covers household fuel
        rebate = !(o.carbon === :ets && (o.ets_clearing === :auxiliary ||
                                         o.carbon_hh && o.household_emissions === :fuel))
        # the :balanced way resets deficit_closure, which may be an explicit :realised
        ways = [(rebate ? ["carbon_revenue = :household"] : String[]);
                "fiscal = :balanced with fiscal_instrument = :lump_sum and deficit_closure = \
                 :auto"]
        msg *= "; $r's carbon receipts ($(sig(last.carb))) go to the government, whose \
            realised deficit saves them to fund investment rather than household income, and \
            $(join(ways, " or ")) returns them to households"
    end
    return msg
end

"Warn once where a region's funds outrun its capital income; record what a refusal reports."
function _hh_funds!(dc, t, ri, r)
    (; mm, role) = dc
    hh = mm.hh
    dep, ret, zf = _solved_value.((hh.dep[ri], hh.ret[ri], hh.zf[ri]))
    # the build's check at base, on the solved period
    f = dep + ret + (mm.opts.residual_fund === :rental ? zf : 0.0)
    k = value(hh.rent[ri])
    over = !(k > 0 ? f < k : f <= 0)
    role === :main && over && @warn("period $t: the funds $r saves apart \
        ($(round(f; sigdigits = 4))) exceed its owned capital income \
        ($(round(k; sigdigits = 4))), so its other income pays for them\
        $(dep > 0 ? _fund_hint(mm) : "")", _id = (:funds_over_rent, r), maxlog = 1)
    carb = _carbon_saved(mm.opts) ? dc.carbtax(sectors_in(mm.d, ri)) : 0.0
    dc.hhlast[r] = (; t, yinc = value(hh.yinc[ri]), funds = dep + ret + zf, dep, rent = k,
                      over, carb)
    return
end

"Refuse an output tax the fiscal instrument drives to the whole sale."
function _check_output_tax(dc, t)
    (; mm, bal, tyeff, S) = dc
    (bal && mm.opts.fiscal_instrument === :ty) || return
    scale = mm.opts.fiscal_tax_form === :scale
    for j in eachindex(S)
        rate = tyeff(j)
        rate >= 1 && error("period $t: the fiscal scale drives the effective output-tax rate \
            of $(S[j]) to $(round(rate; sigdigits = 4)), so its producer keeps nothing of the \
            sale; " * (scale ? "fiscal_tax_form = :additive or " : "") *
            "fiscal_instrument = :lump_sum recycles the receipts without it")
    end
    return
end

"Warn where the run's accepted period inverts the scaled rates or outruns capital income."
function _period_notes!(dc, t)
    (; mm, bal, Rg, fscope, fisfac, prop, role) = dc
    prop && foreach(ri -> _hh_funds!(dc, t, ri, Rg[ri]), eachindex(Rg))
    inst = mm.opts.fiscal_instrument
    (role === :main && bal && inst in (:ty, :tc) && mm.opts.fiscal_tax_form === :scale) ||
        return
    f = minimum(fisfac(r) for r in (fscope == :regional ? Rg : Rg[1:1]))
    f < 0 && @warn("period $t: the fiscal scale on :$inst is $(round(f; sigdigits = 4)), so it \
        reverses the sign of every benchmark rate it scales; fiscal_tax_form = :additive or \
        fiscal_instrument = :lump_sum recycles without inverting them",
        _id = :fiscal_scale_negative, maxlog = 1)
    return
end

"Refuse a solved period whose household, tax rates, anchor or investment scale left its domain."
function _check_period(dc, t)
    (; mm, M, Rg, prop, fis_itr, fscope) = dc
    for (ri, r) in enumerate(Rg)
        if prop
            raw = value(M[:TYR][r]) +
                  (fis_itr ? value(fscope == :regional ? M[:ITR][r] : M[:ITR]) : 0.0)
            max(raw, raw * mm.d.bhi_r[ri] / mm.hh.b0[ri]) >= INCOME_TAX_CAP &&
                error("period $t: the income tax drives the effective rate of $r to the cap \
                    of $INCOME_TAX_CAP")
            value(M[:HH][r]) <= 0 && error(_no_income(dc, t, ri, r))
        end
    end
    _check_output_tax(dc, t)
    anc = get(MPSGE.object_dict(M), :ANC, nothing)
    anc === nothing || value(anc) > 1e-9 || error("period $t: the price-anchor scale reached \
        $(value(anc)), so the lagged budgets carry no positive price level")
    if mm.opts.investment === :saving
        sc = M[:ISC]
        v = sc isa MPSGE.ScalarAuxiliary ? [value(sc)] : [value(sc[r]) for r in Rg]
        minimum(v) > 1e-9 || error("period $t: the investment scale reached zero, so saving \
            no longer funds investment at the lending target")
    end
    if mm.opts.capital_supply === :return
        minimum(value(M[:KSC][r]) for r in Rg) > 1e-9 || error("period $t: a capital stock \
            reached zero, so the held return prices no capital")
    end
    if _stock_investment(mm.opts)
        sc = M[:ISS]
        v = sc isa MPSGE.ScalarAuxiliary ? [value(sc)] : [value(sc[r]) for r in Rg]
        minimum(v) > 1e-9 || error("period $t: the investment scale on the stock reached zero, \
            so the budget no longer holds the stock")
    end
    if mm.opts.investment === :johansen
        prp = mm.opts.johansen_scaling === :proportional
        sc = M[prp ? :PSC : :DPS]
        for (ri, r) in enumerate(Rg)
            v = value(sc isa MPSGE.ScalarAuxiliary ? sc : sc[r])
            sp = value(M[:SPROP][r])
            tr = _tier_rates(mm.opts, mm.hh, ri, sp)
            for s0 in [sp; tr[mm.hh.ykd0[ri] .> 0]]
                s1 = prp ? s0 * v : s0 + v
                (s1 < 1 && (s0 < 0 || s1 >= 0)) || error("period $t: the Johansen scale \
                    moves a saving rate of $r to $s1, outside [0, 1)")
            end
        end
    end
    _period_notes!(dc, t)
    return
end

"The period's refusal, noting a price level `anchor = :off` leaves free."
function _check_period_hinted(dc, t)
    try
        _check_period(dc, t)
    catch e
        (t > 1 && dc.adrift && e isa ErrorException && startswith(e.msg, "period $t: ")) ||
            rethrow()
        remedy = haskey(MPSGE.object_dict(dc.M), :ANC) ? "anchor = :require" :
                 "price_anchor = :index with anchor = :require"
        error(e.msg * "; the run sets anchor = :off, so the price level of the lagged budget \
            rules is free to drift, and $remedy holds it")
    end
    return
end

"Equivalent variation over consumption and saving, Cobb-Douglas at the benchmark weights."
function _ev_saving(mm, r, ri, evc, hs)
    x, c0 = mm.hh.x[ri], mm.d.c0_r[ri]
    m0 = c0 + x
    hs > 0 || (@warn "household saving is not positive, so welfare = :saving is undefined; \
        the ev column carries NaN" maxlog = 1; return NaN)
    pinv = value(mm.opts.public_agents == :regional ? mm.m[:PINV][r] : mm.m[:PINV])
    return m0 * (((c0 + evc) / c0)^(c0 / m0) * ((hs / pinv) / x)^(x / m0) - 1)
end

"The solved investment scale of region r's pool, one where neither saving nor the stock sets it."
_iscale(mm, r) = _stock_investment(mm.opts) ?
    (sc = mm.m[:ISS]; value(sc isa MPSGE.ScalarAuxiliary ? sc : sc[r])) :
    mm.opts.investment !== :saving ? 1.0 :
    (sc = mm.m[:ISC]; value(sc isa MPSGE.ScalarAuxiliary ? sc : sc[r]))
