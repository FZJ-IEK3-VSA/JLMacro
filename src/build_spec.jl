# build_model, options and sets: checks and derived flags, in model order.

"Skill and labour-market options, checked."
function _spec_labour(d, bld)
    (; opts, cfg) = bld
    SK = d.skills
    NSK = length(SK)
    opts.skills && sum(d.l0_skill) == 0 &&
        refuse("skills option needs l0_by_skill, absent from this dataset")
    check_option(opts.labour_slack, :labour_slack)
    by_skill = cfg.by_skill
    by_skill && !opts.skills &&
        refuse("labour_slack = :by_skill hangs a wage curve on each skill's own wage, and \
            skills = false builds one regional labour market; set skills = true")

    check_option(opts.labour.deflator, :labour_deflator)
    check_option(opts.labour.labour_axis, :labour_axis)
    check_option(opts.labour.wedge, :labour_wedge)
    check_labour(opts.labour)
    taxwedge = opts.labour.wedge === :income_tax
    check_option(opts.participation, :participation)
    check_option(opts.labour_mobility, :labour_mobility)
    check_option(opts.heads_basis, :heads_basis)
    check_option(opts.ur_aggregate, :ur_aggregate)
    opts.ur_aggregate === :wage_bill || by_skill ||
        refuse("ur_aggregate = :$(opts.ur_aggregate) weights the tier rates of labour_slack = \
            :by_skill, and :regional has one rate per region; drop it")
    check_option(opts.benefit_aggregate, :benefit_aggregate)
    check_option(opts.benefit_rule, :benefit_rule)
    opts.benefit_aggregate === :auto || by_skill && opts.benefit_rule === :replacement ||
        refuse("benefit_aggregate weights the tier rates of a benefit_rule = :replacement \
            outlay under labour_slack = :by_skill, and this model pays no such outlay; drop it")
    check_option(opts.labour.ur0_missing, :ur0_missing)
    opts.heads_basis === :supply || opts.labour_mobility === :perfect ||
        refuse("heads_basis = :$(opts.heads_basis) reads the sector wage varieties, which \
            labour_mobility = :cet builds outside the model object; use :supply")
    opts.heads_basis === :demand_billed && !_unbilled_heads(d, opts) &&
        refuse("heads_basis = :demand_billed drops the heads of a tier with no wage bill, and \
            no such tier is here; set heads_basis = :demand")
    partk = opts.participation == :by_skill
    partk && !opts.skills &&
        refuse("participation = :by_skill gives each skill tier its own labour force, and \
            skills = false builds one regional labour market; set skills = true")
    part = opts.participation == :elastic || partk
    lab_cet = cfg.lab_cet
    return (; SK, NSK, by_skill, taxwedge, part, partk, lab_cet)
end

"Fiscal closure options, checked, and the instrument flags."
function _spec_fiscal(d, bld)
    (; opts, cfg) = bld
    check_option(opts.passive_labour, :passive_labour)
    _check_tax_floor(opts, d)
    check_option(opts.fiscal_scope, :fiscal_scope)
    bal = cfg.bal
    fscope = fiscal_scope_of(opts)
    bal && fscope == :regional && opts.public_agents != :regional &&
        refuse("fiscal_scope = :regional balances each region's own budget, which \
            public_agents = :national does not build; set public_agents = :regional")
    fis_ty = bal && opts.fiscal_instrument == :ty
    fis_tc = bal && opts.fiscal_instrument == :tc
    fis_ls = bal && opts.fiscal_instrument == :lump_sum
    fis_kap = bal && opts.fiscal_instrument == :capital
    scaled = opts.fiscal_tax_floor === :scaled
    tyheld = _ty_held(d, opts, fis_ty)
    fis_kap && opts.capital_tax === :none &&
        refuse("fiscal_instrument = :capital clears the budget with the capital wedge, \
            which capital_tax = :none does not build; set a benchmark rate (0.0 builds \
            the wedge at a zero rate)")
    fis_kap && fscope == :regional && opts.tax_incidence != :source_region &&
        refuse("a per-region capital instrument needs its receipts kept in the region, which \
            :national_pool does not do; set tax_incidence = :source_region or fiscal_scope = \
            :national")
    obs = opts.fiscal_tax_form === :scale && !scaled
    fis_ty && all(iszero, obs ? d.tax0 .- d.tax_floor0 : d.ty0) &&
        refuse("fiscal_instrument = :ty scales the $(obs ? "observed " : "")benchmark \
            output-tax rates, all zero in this dataset; choose :tc, :lump_sum or :income_tax")
    fis_tc && all(iszero, d.tc0) &&
        refuse("fiscal_instrument = :tc scales the benchmark consumption-tax rates, all \
            zero in this dataset; choose :ty, :lump_sum or :income_tax")
    bal && opts.fiscal_instrument == :payroll && opts.payroll_tax === :none &&
        refuse("fiscal_instrument = :payroll clears the budget with the payroll wedge, \
            which payroll_tax = :none does not build; set a benchmark rate (0.0 builds \
            the wedge at a zero rate)")
    # pooled, each rate's receipts reach every budget in one ratio; prices alone tell rates apart
    bal && opts.fiscal_instrument in (:payroll, :ty, :tc) && fscope == :regional &&
        opts.tax_incidence != :source_region &&
        refuse("a per-region $(opts.fiscal_instrument) instrument needs its receipts kept in the \
            region, which :national_pool does not do; set tax_incidence = :source_region or \
            fiscal_scope = :national")
    return (; bal, fscope, fis_ty, fis_tc, fis_ls, fis_kap, tyheld)
end

"Sectors whose capital floor's transfer the scaled :ty instrument holds at its benchmark rate."
_ty_held(d, opts, fis_ty) = fis_ty && opts.fiscal_tax_form === :scale &&
    opts.fiscal_tax_floor === :held ? d.tax_floor0 .< 0 : falses(length(d.x0))

"The fiscal options, checked, and fiscal_tax_floor = :scaled refused where nothing reads it."
function _check_tax_floor(opts, d)
    for f in (:fiscal, :fiscal_instrument, :fiscal_tax_form, :fiscal_tax_floor)
        check_option(getfield(opts, f), f)
    end
    opts.fiscal_tax_floor === :scaled || return
    opts.fiscal === :balanced && opts.fiscal_instrument === :ty &&
        opts.fiscal_tax_form === :scale || refuse("fiscal_tax_floor = :scaled scales the capital \
            floor's transfer with the :ty instrument's scale, and this model builds no scaled :ty \
            instrument; drop it")
    any(<(0), d.tax_floor0) || refuse("fiscal_tax_floor = :scaled scales the capital floor's \
        transfer with the :ty instrument, and this dataset carries none; drop it")
    return
end

"Behavioural regions, checked, and the wage-curve parameter matrices."
function _spec_wage(d, bld)
    (; opts, NSK, by_skill, partk) = bld
    if opts.behavioural_regions !== nothing
        for rr in opts.behavioural_regions
            rr in d.regions || refuse("behavioural_regions region $rr not in data")
        end
        isempty(opts.behavioural_regions) &&
            refuse("behavioural_regions names no region; at least one must carry the wage curve")
    end
    lax = labour_axis(opts)
    labm(f, name) = _lab_field(f, lax, length(d.regions), NSK, by_skill, name)
    betam = labm(opts.labour.beta, "labour beta")
    sigmam = labm(opts.labour.sigma, "labour sigma")
    labm(opts.labour.alpha, "labour alpha")
    labm(opts.labour.gamma, "labour gamma")
    _check_clearing(d, opts, opts.labour)
    elcm = _lab_matrix(opts.esub_lab_cet, lax, length(d.regions), NSK)
    opts.part_elasticity isa AbstractVector &&
        length(opts.part_elasticity) != length(d.regions) &&
        refuse("part_elasticity is per region and needs length $(length(d.regions)), got \
            $(length(opts.part_elasticity))")
    partk || !(opts.part_elasticity isa AbstractMatrix) ||
        refuse("a (region, skill) part_elasticity gives each tier its own elasticity, which \
            participation = :by_skill builds; set it, or give one value per region")
    partm = partk ? _lab_matrix(opts.part_elasticity, :region, length(d.regions), NSK) : nothing
    return (; betam, sigmam, elcm, partm)
end

"Ownership, corporate, capital, payroll and transfer carves of the accounts."
function _spec_income(d, bld)
    (; opts) = bld
    # the carves recalibrate the accounts before anything reads them
    ptx0 = payroll_rates(d, opts)
    payactive = opts.payroll_tax !== :none
    own = ownership_matrix(d, opts)
    check_option(opts.new_capital_ownership, :new_capital_ownership)
    check_option(opts.new_capital_financing, :new_capital_financing)
    opts.new_capital_financing === ModelOptions().new_capital_financing ||
        opts.new_capital_ownership === :saving || refuse("new_capital_financing shares new \
            capital among its financiers, and new_capital_ownership = \
            :$(opts.new_capital_ownership) owns it in the benchmark proportions; set \
            new_capital_ownership = :saving")
    ownsplit = !(own ≈ Matrix{Float64}(I, size(own)...)) ||
               opts.new_capital_ownership == :saving
    check_option(opts.ownership_anchor, :ownership_anchor)
    opts.corporate_account === :none && (opts.corporate_distribution !== :residual ||
        opts.corporate_tax_basis !== :source || opts.corporate_saving !== :household) &&
        refuse("corporate_distribution, corporate_tax_basis and corporate_saving need a \
            corporate_account")
    opts.corporate_saving === :pool &&
        (opts.ownership_anchor !== :recalibrate || any(d.sav_rate_given)) &&
        refuse("corporate_saving = :pool needs ownership_anchor = :recalibrate and no given \
            savings rate, the retention leaving the pool only through a re-solved rule income")
    d = _carve_ownership(d, own, opts.ownership_anchor)
    ktx0 = capital_tax_rates(d, opts)
    kapf = 1 .- ktx0
    kapactive = opts.capital_tax !== :none
    corp = corporate_rates(d, opts)
    corpf = corporate_flows(d, opts)
    d = _carve_corporate(d, own, opts, corp, corpf, opts.ownership_anchor)
    kapactive && (d = _carve_capital(d, ktx0, own))
    payactive && (d = _carve_payroll(d, ptx0))
    ftx0 = fiscal_transfer0(d, opts)
    d = _carve_fiscal(d, ftx0)
    payf = 1 .- ptx0
    return (; d, ptx0, payactive, own, ownsplit, ktx0, kapf, kapactive, corp, corpf, ftx0, payf)
end

"Sector, region and behavioural sets of the carved accounts."
function _spec_sets(bld)
    (; d, opts, corpf, cfg) = bld
    S = d.sectors
    Rg = d.regions
    U0 = ur0_matrix(d, opts)
    ridx(rr) = findfirst(==(rr), Rg)
    u0(rr) = U0[ridx(rr), 1]
    BG = base_goods(d)
    n = length(S)
    R = length(Rg)
    CTG = [Rg[r] for r in 1:R if corpf.tax_src[r] > 1e-9 * sum(d.kd0)]
    corptax = !isempty(CTG)
    resid = opts.corporate_tax_basis === :residence
    BRG = opts.behavioural_regions === nothing ? Rg :
          [r for r in Rg if r in opts.behavioural_regions]
    PRG = [r for r in Rg if !(r in BRG)]
    beh(r) = r in BRG
    pasel = opts.passive_labour == :elastic
    rg(j) = Rg[d.region_of[j]]
    Jr = Dict(r => sectors_in(d, findfirst(==(r), Rg)) for r in Rg)
    # a behavioural region's wage curve needs a wage bill to price, in the skill accounts too
    bare = [r for r in BRG
            if !(sum(d.l0[Jr[r]]) > 0 && (!opts.skills || sum(d.l0_skill[Jr[r], :]) > 0))]
    isempty(bare) || refuse("no wage bill in $(join(bare, ", ")), so no wage curve there clears \
        a labour market; name the other regions in behavioural_regions")
    # under :by_skill each tier's own wage curve needs a tier bill to price
    unbilled = opts.labour_slack === :by_skill ?
        ["$r $k" for r in BRG for (ki, k) in enumerate(d.skills)
         if !(sum(d.l0_skill[Jr[r], ki]) > 0) && sum(d.emp0_skill[Jr[r], ki]) > 0] : String[]
    isempty(unbilled) || refuse("no wage bill for the heads of $(join(unbilled, ", ")), so no \
        wage curve there clears a labour market; give them a wage bill or name the other regions \
        in behavioural_regions")
    # a tier, or a :cet sector cell, is priced apart only here; the load keeps a tier it would empty
    fl, sc = FACTOR_MARKET_FLOOR, d.scale == 1 ? "" : " or load with a scale below $(d.scale)"
    thin = opts.skills ? [(r, k, v) for r in Rg for (ki, k) in enumerate(d.skills)
                          for v in (sum(d.l0_skill[Jr[r], ki]),) if 0 < v < fl] : []
    isempty(thin) || ((r, k, v) = first(thin); refuse("the $k labour income of $r, $v, is below \
        the solver's resolution (factor_market_floor = $fl), so its market's price would be \
        unresolved; merge $r into another region in the table or set skills = false$sc"))
    lcells = opts.labour_mobility !== :cet ? [] :
             opts.skills ? [(j, "$k labour", d.l0_skill[j, ki]) for r in Rg for j in Jr[r]
                            for (ki, k) in enumerate(d.skills) if 0 < d.l0_skill[j, ki] < fl] :
             [(j, "labour", d.l0[j]) for r in Rg for j in Jr[r] if 0 < d.l0[j] < fl]
    isempty(lcells) || ((j, k, v) = first(lcells); refuse("the $k of $(d.sectors[j]), $v, is below \
        the solver's resolution (factor_market_floor = $fl), so labour_mobility = :cet cannot \
        price it; set labour_mobility = :perfect or merge its region into another in the table$sc"))
    gu = cfg.gu
    fxbig = FX_ENDOWMENT * d.xtot
    return (; S, Rg, U0, ridx, u0, BG, n, R, CTG, corptax, resid, BRG, PRG, beh, pasel, rg, Jr,
              gu, fxbig)
end

"Behavioural regions, or region-skill cells under :by_skill, with ur0 at or below floor `G`."
function _floor_breaches(bld, G)
    (; d, BRG, U0, ridx, by_skill) = bld
    by_skill || return [r for r in BRG if U0[ridx(r), 1] <= G[ridx(r)]]
    return ["$r $k" for r in BRG for (ki, k) in enumerate(d.skills)
            if U0[ridx(r), ki] <= G[ridx(r), ki]]
end

"Lower bounds on UR or URS for the build; refuses ur0 at or below its floor."
function _spec_floor(bld)
    (; d, opts, by_skill) = bld
    F = ur_floor_matrix(d, opts)
    G = by_skill ? F : regional_ur_floor(F)
    low = _floor_breaches(bld, G)
    isempty(low) || refuse("ur_floor lies on or above ur0 in $(join(low, ", ")); the \
        benchmark rate must sit above its floor")
    _check_floor_lag(d, opts, opts.labour)
    return (; urlb = _ur_bound.(G))
end

"Refuse a scaled fiscal instrument whose own base is not positive."
function _check_fiscal_base(bld)
    (; fis_ty, opts, fscope, Rg, R, d, fis_tc) = bld
    # a scaled instrument moves revenue the wrong way where its own base is negative
    if fis_ty && opts.fiscal_tax_form == :scale
        held = opts.fiscal_tax_floor === :held
        tb = held ? d.tax0 .- d.tax_floor0 : d.tax0
        neg = fscope == :regional ?
              [Rg[r] for r in 1:R if sum(tb[sectors_in(d, r)]) <= 0] :
              (sum(tb) > 0 ? String[] : ["the world"])
        isempty(neg) || refuse("fiscal_instrument = :ty scales output taxes whose \
            $(held ? "observed " : "")net base is not positive in $(join(neg, ", ")); use \
            fiscal_tax_form = :additive, another instrument, or fiscal_scope = :national")
    end
    if fis_tc && opts.fiscal_tax_form == :scale && fscope == :regional
        zr = [Rg[r] for r in 1:R if iszero(d.tc0[r])]
        isempty(zr) || refuse("fiscal_instrument = :tc scales a benchmark consumption-tax \
            rate that is zero in $(join(zr, ", ")), so scaling moves nothing there; use \
            fiscal_tax_form = :additive, another instrument, or fiscal_scope = :national")
    end
end

"Production-form options, checked, and the capped sectors."
function _spec_production(bld)
    (; opts, S) = bld
    opts.cap_sectors isa Symbol && check_option(opts.cap_sectors, :cap_sectors)
    CAPS = opts.cap_sectors === :all ? S : opts.cap_sectors
    check_option(opts.production, :production)
    check_option(opts.productivity_form, :productivity_form)
    augment = opts.productivity_form === :augmenting
    check_option(opts.esub_ne, :esub_ne)
    check_option(opts.klems_nesting, :klems_nesting)
    check_option(opts.klems_materials, :klems_materials)
    opts.production == :klems ||
        (opts.klems_nesting == :flat && opts.klems_materials == :labelled) ||
        refuse("klems_nesting and klems_materials shape the KLEMS input tree, which \
            production = $(opts.production) does not build")
    check_option(opts.generation_nest, :generation_nest)
    check_option(opts.skill_nesting, :skill_nesting)
    opts.production == :klems || opts.generation_nest == :none ||
        refuse("generation_nest = :technology splits the KLEMS energy nest, which \
            production = $(opts.production) does not build")
    opts.skills || opts.skill_nesting == :flat ||
        refuse("skill_nesting = :nested splits the skill nest, which skills = false does not build")
    _warn_inert_nests(opts)
    return (; CAPS, augment)
end

"External, trade and Armington options, checked."
function _spec_armington(bld)
    (; opts) = bld
    check_option(opts.external.balance, :external_balance)
    check_option(opts.external.scope, :external_scope)
    check_option(opts.external.numeraire, :external_numeraire)
    check_option(opts.external.target, :external_target)
    check_option(opts.trade, :trade)
    check_option(opts.armington, :armington)
    check_option(opts.armington_nesting, :armington_nesting)
    opts.armington_nesting == :two_level && opts.armington == :none &&
        refuse("armington_nesting = :two_level splits each origin nest into a domestic-import \
            level and an across-imports level, and armington = :none builds no origin \
            nests to split; set armington = :cell or :region")
    scope = arm_scope(opts)
    for c in scope
        c in OPTION_VALUES.armington_scope_entry || refuse("unknown armington_scope entry \
            $(repr(c)); pick from $(join(repr.(OPTION_VALUES.armington_scope_entry), ", "))")
    end
    check_option(opts.armington_parent, :armington_parent)
    opts.armington_parent === ModelOptions().armington_parent ||
        (opts.armington === :cell && :intermediate in scope) ||
        refuse("armington_parent places the origin nest a :cell buyer splices into its \
            production tree, and armington = $(opts.armington) with armington_scope = \
            $scope splices none; set armington = :cell with :intermediate in scope")
    check_option(opts.mrio_external, :mrio_external)
    return (; scope)
end

"Carbon pricing, ETS, household levy and border-duty options, checked."
function _spec_carbon(bld)
    (; opts, d, Rg) = bld
    check_option(opts.carbon, :carbon)
    opts.carbon != :ets || any(d.co2 .> 0) ||
        refuse("carbon = :ets caps emissions, and this dataset carries no co2")
    check_option(opts.carbon_revenue, :carbon_revenue)
    check_option(opts.ets_clearing, :ets_clearing)
    opts.carbon == :ets || opts.ets_clearing == :secant ||
        refuse("ets_clearing selects how the permit price meets the cap, and \
            carbon = $(opts.carbon) caps nothing; set carbon = :ets")
    etsaux = opts.carbon == :ets && opts.ets_clearing === :auxiliary
    _check_row_scale(opts)
    etsaux && opts.carbon_hh && isempty(opts.ets_segments) &&
        opts.household_emissions !== :fuel &&
        refuse("ets_clearing = :auxiliary clears the cap by a row, and the household's levy on \
            household_emissions = :consumption is a lump sum each period's budget sets " *
            "before the solve, out of reach of a price found inside it; set \
            household_emissions = :fuel or ets_clearing = :secant")
    etsaux && opts.carbon_revenue == :household &&
        refuse("ets_clearing = :auxiliary pairs the permit price with the cap, and \
            rebating its receipts to the payer leaves the cap without an instrument")
    opts.carbon != :none || opts.carbon_revenue == :government ||
        refuse("carbon_revenue selects the recipient of a carbon tax's receipts, and \
            carbon = :none levies none; set carbon = :tax or :ets")
    check_option(opts.carbon_basket, :carbon_basket)
    opts.carbon_basket == :co2 || opts.carbon != :none ||
        refuse("carbon_basket selects the emissions base of the pricing instruments, and \
            carbon = :none prices none; set carbon = :tax or :ets")
    opts.carbon_basket == :ghg &&
        all(v -> all(iszero, v), (d.ch4, d.n2o, d.sf6, d.hfc, d.pfc)) &&
        refuse("carbon_basket = :ghg prices the gas basket, and this dataset carries no \
            gas columns; use a fixture exported with satellites and F_air_labels")
    opts.carbon_hh && opts.carbon == :none &&
        refuse("carbon_hh charges the carbon price on household direct emissions, and \
            carbon = :none sets none; set carbon = :tax or :ets")
    opts.carbon_hh && all(iszero, d.co2_hh) &&
        refuse("carbon_hh prices household direct emissions (co2_hh), absent from this \
            dataset")
    opts.carbon == :tax && !any(d.co2 .> 0) &&
        refuse("carbon = :tax prices emissions, and this dataset carries no co2; use a fixture \
            exported with the emission satellites")
    hhgap = d.loaded.co2_hh_missing
    opts.carbon_hh && !isempty(hhgap) && @warn "carbon_hh: co2_hh_<region> is absent for \
        $(join(hhgap, ", ")), so their household direct emissions are taken as zero and go \
        unpriced; give the key to price them" maxlog = 1
    opts.carbon == :tax && opts.carbon_hh && opts.carbon_revenue == :household &&
        opts.household_emissions !== :fuel &&
        refuse("carbon_hh with carbon_revenue = :household returns the household's levy to it, \
            and on household_emissions = :consumption the levy is a lump sum on emissions " *
            "that follow total spending, so the rebate cancels it and no price or quantity \
            moves; set household_emissions = :fuel, where the household still turns from " *
            "priced fuel, or carbon_revenue = :government")
    check_option(opts.government_carbon, :government_carbon)
    gc = opts.government_carbon
    gc === :allocated || opts.carbon_hh && opts.household_emissions === :fuel ||
        refuse("government_carbon = :$gc sets apart the government's direct CO2, which only \
            the fuel base separates from the household's; set carbon_hh = true and \
            household_emissions = :fuel")
    if opts.household_emissions === :fuel
        sh = hh_fuel_share(d)
        low = [ri for ri in eachindex(Rg) if sh[ri] < HH_FUEL_MAJORITY]
        isempty(low) || @warn "household_emissions = :fuel: fuel is under half of the household's \
            purchases of the goods carrying its CO2 in \
            $(join(["$(Rg[ri]) ($(round(sh[ri], digits = 2)))" for ri in low], ", ")), so that CO2 \
            and its levy move with the whole good" maxlog = 1
    end
    for rr in opts.cbam_regions
        rr in Rg || refuse("cbam_regions region $rr not in data")
    end
    if !isempty(opts.cbam_regions)
        opts.armington != :none ||
            refuse("the border carbon duty rides the origin nests, and armington = :none \
                builds none to levy it on; set armington = :region or :cell")
        opts.carbon in (:tax, :ets) ||
            refuse("the border duty extends a domestic carbon price to imports, and \
                carbon = :none sets none; set carbon = :tax or :ets")
        all(r -> r in opts.cbam_regions, Rg) &&
            refuse("cbam_regions covers every region, leaving no outside origin to levy on")
    end
    return (; etsaux, seg = _spec_segments(opts, d, etsaux), permw = permit_weights(d, opts))
end

"Public agents and their benchmark budgets."
function _spec_public(bld)
    (; opts, cfg, d, Rg, R) = bld
    check_option(opts.public_agents, :public_agents)
    check_option(opts.tax_incidence, :tax_incidence)
    check_option(opts.investment_pool, :investment_pool)
    check_option(opts.gov_scaling, :gov_scaling)
    check_option(opts.national_allocation, :national_allocation)
    pub_regional = cfg.pub
    pub_regional && opts.national_allocation !== ModelOptions().national_allocation &&
        refuse("national_allocation divides the national government, investor and inventory \
            agent across buying regions, and public_agents = :regional builds one per region; \
            drop national_allocation")
    pub_regional || (opts.tax_incidence == :national_pool && opts.investment_pool == :national &&
                     opts.gov_scaling == :national) ||
        refuse("tax_incidence, investment_pool and gov_scaling divide the public agents across \
            regions, and public_agents = :national has one of each for the world; set \
            public_agents = :regional")
    pb = pub_regional ? public_budgets(d, opts) : nothing
    nb = pub_regional ? nothing : national_budgets(d)
    IVRG = pub_regional ? [Rg[r] for r in 1:R if pb.n[r] > 0] : String[]
    if pub_regional
        for r in 1:R
            pb.n[r] < 0 && pb.dn[r] == 0 &&
                error("region $(Rg[r]) sells more inventory outside the system (import leg \
                    $(d.m_n0[r])) than it stocks, so its inventory column is below zero; set \
                    public_agents = :national, which nets the import legs over regions")
            pb.n[r] > 0 || pb.dn[r] == 0 && pb.n[r] == 0 ||
                error("region $(Rg[r]) destocks inventory but purchases none, so it has \
                    no STOCK agent to carry the destocked supply as an endowment; set \
                    public_agents = :national, which nets the inventory rows over regions")
        end
    else
        nb.n > 0 || nb.dn == 0 ||
            error("the netted inventory rows destock but purchase none, so there is no \
                STOCK agent to carry the destocked supply as an endowment; give the \
                inventory purchases or drop the destocking from the table")
    end
    return (; pub_regional, pb, nb, IVRG)
end

"External account, import nests, cell productivity and Armington routing."
function _spec_imports(bld)
    (; opts, cfg, d, n, scope) = bld
    mrio = opts.trade == :mrio
    keep_external = cfg.keep_external
    if mrio && opts.mrio_external == :error && external_live(d)
        ext = ("exp0" => d.exp0, "imp0" => d.imp0, "m_c0" => d.m_c0, "m_g0" => d.m_g0,
               "m_i0" => d.m_i0, "m_n0" => d.m_n0)
        tol = MRIO_EXTERNAL_TOLERANCE * max(sum(d.x0), 1.0)
        leak = [k for (k, v) in ext if sum(abs, v) > tol]
        isempty(leak) || refuse("trade = :mrio needs ~zero external accounts, but " *
            join(leak, ", ") * " are nonzero. Represent cross-border flows as RoW-region \
            rows, or set mrio_external = :internalise to keep them on the external account.")
    end
    eimp = expand_param(opts.esub_imp, n)
    if any(!iszero, eimp)
        keep_external ||
            refuse("esub_imp nests the external import leg against the domestic \
                intermediates, and this system carries no external import legs")
        opts.armington == :region && :intermediate in scope && any(mi_sectors(d, opts)) &&
            refuse("esub_imp nests a sector's intermediates over origins, which armington = \
                :region already counts in its composites; use armington = :cell, or leave \
                :intermediate out of armington_scope")
    end
    miv = mi_sectors(d, opts)
    cellprod = cfg.cellprod
    shifters = opts.share_shifters
    cellix = Dict{Tuple{Int,Int},Int}()
    if cellprod || shifters
        for j in 1:n, i in 1:n
            d.Z0[i, j] > 0 && (cellix[(i, j)] = length(cellix) + 1)
        end
    end
    shw = shifters ? share_groups(d, opts, cellix, miv) : nothing
    region_arm = opts.armington == :region
    two_level = opts.armington_nesting == :two_level
    in_scope(c) = opts.armington != :none && c in scope
    arm_in(c) = region_arm && in_scope(c)
    cell_in(c) = opts.armington == :cell && in_scope(c)
    int_arm, con_arm = arm_in(:intermediate), consumption_composites(opts)
    dsh = opts.demand_shifters ? demand_groups(d, opts, cell_in(:consumption); cell_in) :
          nothing
    return (; mrio, keep_external, miv, cellprod, shifters, cellix, shw, dsh, region_arm,
              two_level, in_scope, arm_in, cell_in, int_arm, con_arm)
end

"Carbon levy base, checked, and the import carbon content."
function _spec_levy(bld)
    (; opts, d, int_arm, n, Rg, R, S, keep_external) = bld
    check_option(opts.carbon_levy, :carbon_levy)
    check_option(opts.fuel_account, :fuel_account)
    app = opts.fuel_account === :apportioned
    app && opts.carbon_levy === :output && refuse("fuel_account = :apportioned puts the CO2 the \
        table's fuel account misses on each sector's fuel purchases, which carbon_levy = :output \
        does not price; set carbon_levy = :fuel")
    app || isempty(opts.fuel_carbon) || refuse("fuel_carbon weighs the fuel goods of \
        fuel_account = :apportioned, and :table keeps the table's account; set fuel_account = \
        :apportioned, or drop fuel_carbon")
    opts.carbon_levy == :output || opts.carbon != :none ||
        refuse("carbon_levy selects the base of the pricing instruments, and carbon = :none \
            prices none; set carbon = :tax or :ets")
    opts.carbon_levy == :output || any(!iszero, d.qcarb) ||
        !isempty(opts.carbon_import_content) || app && !isempty(opts.fuel_carbon) ||
        refuse("carbon_levy = :fuel prices the carbon in each fuel purchase, and this dataset \
            carries no qcarb columns; use a fixture with the fuel account, or supply \
            carbon_import_content")
    impc = import_carbon(d, opts)
    qa = opts.carbon_levy == :fuel ? fuel_account(d, opts) : d.qcarb
    opts.carbon_levy == :fuel && int_arm &&
        refuse("carbon_levy = :fuel prices each buyer's own origin legs, which armington = \
            :region routes through one composite; set armington_scope without :intermediate")
    opts.carbon_levy == :fuel && (opts.production == :leontief ||
        (opts.production == :leontief_adapted &&
         any(qa[i, j] > 0 && d.essential[i, j] for j in 1:n, i in 1:n))) &&
        @warn "carbon_levy = :fuel with production = $(opts.production) prices the fuel \
            of an essential leg with no substitution margin above it" maxlog = 1
    if opts.carbon_levy == :fuel && app
        f = fuel_shares(d, opts)
        sh = map(x -> round(x; sigdigits = 2), (; f..., on = f.table + f.moved))
        gas = sh.gases > 0 ? " and $(sh.gases) of the basket's other gases" : ""
        @warn "fuel_account = :apportioned prices $(sh.on) of benchmark \
            emissions on the fuel legs, $(sh.table) on the table's account and $(sh.moved) \
            apportioned at each fuel good's content; on output stay $(sh.nofuel) in sectors that \
            buy no fuel good$gas" maxlog = 1
    elseif opts.carbon_levy == :fuel
        @warn "carbon_levy = :fuel prices \
            $(round((sum(d.qcarb) + sum(impc)) / max(sum(carbon_base(d, opts)), eps());
                    sigdigits = 2)) \
            of benchmark emissions on the fuel legs; the rest stays on output" maxlog = 1
    end
    if opts.carbon_levy == :fuel
        dead = [Rg[r] for r in 1:R if all(iszero, qa[:, d.region_of .== r]) &&
                all(iszero, impc[d.region_of .== r]) &&
                any(d.co2[j] > 0 for j in 1:n if d.region_of[j] == r)]
        thin = ["$r ($(round(c; sigdigits = 2)))" for (r, c) in d.loaded.fuel_thin if r in dead]
        isempty(dead) || @info "no fuel account for $(join(dead, ", ")); those regions stay \
            on the output basis$(isempty(thin) ? "" : "; load_data's fuel_coverage dropped the \
            account of $(join(thin, ", ")) as below its coverage threshold, and a lower one \
            keeps it")" maxlog = 1
        # an import leg without a content leaves part of such a buyer's fuel unlevied
        mixed = [S[j] for j in 1:n if keep_external && d.imp0[j] > 0 && impc[j] == 0 &&
                 any(qa[i, j] > 0 for i in 1:n)]
        isempty(mixed) || @warn "$(join(first(mixed, 3), ", ")) buy levied fuel and also \
            import the good from outside the system, which carries no content" maxlog = 1
    end
    return (; impc)
end

"Origin nests of the public and household demands, checked."
function _spec_public_scope(bld)
    (; arm_in, opts) = bld
    gov_arm, inv_arm, nvt_arm = arm_in(:government), arm_in(:investment), arm_in(:inventory)
    opts.armington != :none || all(iszero, values(opts.tariff)) ||
        refuse("a tariff is a duty on the origin inputs of an origin nest, and \
            armington = :none builds none to levy it on; set armington = :region or :cell")
    return (; gov_arm, inv_arm, nvt_arm)
end

"Refuse `armington = :none` with no origin substitution and no budget nominal per region."
function _check_origin_substitution(d, opts)
    opts.national_allocation === :quantity && opts.armington === :none &&
        maximum(d.base_of) < length(d.sectors) &&
        opts.household === :propensity && opts.public_agents === :national &&
        (opts.production in (:ces, :leontief, :klems) ||
         (opts.production === :leontief_adapted && opts.esub_ne === :ces)) &&
        refuse("armington = :none with household = :propensity and public_agents = :national is \
            not locally unique; set armington = :cell, public_agents = :regional, \
            national_allocation = :value or household = :rule")
    return
end

"Export transformation, nesting and agents, checked."
function _spec_exports(bld)
    (; opts, keep_external, mrio, pub_regional) = bld
    check_option(opts.export_transform, :export_transform)
    check_option(opts.export_nesting, :export_nesting)
    check_option(opts.export_agents, :export_agents)
    check_option(opts.export_lever, :export_lever)
    xnest = opts.export_nesting == :region
    xagents = opts.export_agents == :region
    xnest && !keep_external &&
        @warn "export_nesting = :region nests the rest-of-world agent's goods, and this \
            closure builds no such agent" maxlog = 1
    xagents && !keep_external &&
        @warn "export_agents = :region builds one rest-of-world agent per exporting region, \
            and this closure builds none" maxlog = 1
    opts.esub_x isa AbstractVector && !xagents &&
        refuse("esub_x varies by region, which one rest-of-world agent cannot carry; set \
            export_agents = :region")
    xnest && keep_external && !xagents && opts.esub_xr == ESUB_X_DEFAULT &&
        any(opts.esub_x .!= ESUB_X_DEFAULT) &&
        @warn "esub_xr is at its default while esub_x is not; the nest collapses onto the flat \
            agent only where the two agree" maxlog = 1
    cet = opts.export_transform == :cet
    if cet
        mrio && !keep_external ||
            refuse("export_transform = :cet prices each destination's variety from the \
                bilateral rows, which only the closed :mrio table carries")
        pub_regional || refuse("the national government, investor and stock agents buy \
            netted world rows with no destination; set public_agents = :regional")
    end
    return (; xnest, xagents, cet)
end

"External closure: residual region, foreign-savings levers and the numeraire."
function _spec_external(bld)
    (; cfg, Rg, opts, R, keep_external, d, rg, n, xagents, pub_regional, ridx, beh, betam,
       sigmam) = bld
    fixed_rer = opts.external.balance == :fixed_rer
    regional = regional_fsav(opts)
    xres = opts.external.residual == EXTERNAL_RESIDUAL
    xres && EXTERNAL_RESIDUAL in Rg && refuse("residual \"$EXTERNAL_RESIDUAL\" names the \
        external account, and a region here carries that name")
    xres && !(regional && keep_external && external_live(d)) &&
        refuse("residual = \"$EXTERNAL_RESIDUAL\" floats the external account against \
            every region's lever, which needs a live external account and \
            external scope = :regional")
    res_r = xres ? 0 : findfirst(==(cfg.resd), Rg)
    res_r === nothing && refuse("residual region $(opts.external.residual) not in data")
    regional && R < 2 && !xres && refuse("a per-region foreign-savings lever needs >= 2 \
        regions, one to peg and one to float against as the residual; this dataset has $R")
    invm = opts.investment !== :budget
    # the investor's share of each region's lever; a positive one needs a regional investor
    lshare = lever_shares(d, opts)
    inc = repr(opts.external.incidence)
    any(>(0), lshare) && !regional && refuse("external incidence = $inc puts a share of the \
        lever on investment, which needs a per-region lever; set \
        $(invm ? "investment = :budget and " : "")external scope = :regional, or drop it")
    any(>(0), lshare) && !pub_regional && refuse("external incidence = $inc puts each \
        region's lever on its own investor, and public_agents = :national builds one for \
        all; set public_agents = :regional")
    any(>(0), lshare) && _stock_investment(opts) && refuse("external incidence = $inc adds \
        the lever to investment, which return_investment = :$(opts.return_investment) sets \
        from the stock, offsetting it; set incidence = :household or \
        $(opts.capital_supply === :return ? "return_investment = :rule" :
          "drop return_investment")")
    check_option(opts.external.financing, :external_financing)
    opts.external.financing === :equity && !any(>(0), lshare) && refuse("external financing = \
        :equity sets who owns what the investor's part of the lever buys, and incidence = $inc \
        gives the investor none; drop it")
    regional || invm || opts.external.residual == "" ||
        refuse("residual names the floating region of a per-region foreign-savings lever, \
            and this closure has none; set external scope = :regional")
    # Non-residual regions carry the per-region foreign-savings lever; the residual floats.
    NRG = regional ? [Rg[r] for r in 1:R if r != res_r] : String[]
    scalar_fsav = fixed_rer && keep_external && !regional && !invm
    # a lever pegs an index absolutely only where the external account prices it
    abspeg = keep_external && (fixed_rer || external_live(d))
    xabs = keep_external && (fixed_rer || xres)
    scalar_fsav && !external_live(d) && refuse("the rest-of-world agent buys nothing on this \
        table, so the lever pegs nothing; set trade = :mrio, or use \
        external scope = :regional")
    XRG = keep_external ? [rr for rr in Rg if any(d.exp0[i] > 0 && rg(i) == rr for i in 1:n)] :
          String[]
    xagents && keep_external && isempty(XRG) &&
        refuse("export_agents = :region builds one rest-of-world agent per exporting region, \
            and no sector exports")
    xagents && keep_external &&
        (any(sum(d.exp0[i] for i in 1:n if rg(i) == rr) <= 0 for rr in XRG) ||
         !isapprox(sum(d.exp0[i] for i in 1:n if rg(i) in XRG), d.xtot)) &&
        refuse("export_agents = :region endows each agent with its region's net exports, \
            which are not positive in every exporting region or do not sum to the total")
    xagents && opts.export_lever == :own && !(regional && xabs) &&
        refuse("export_lever = :own pairs each region's foreign-savings lever with its own \
            rest-of-world agent, and this closure builds no such lever; set \
            export_lever = :share")
    xagents && opts.export_lever == :own && regional && xabs &&
        !issubset(NRG, XRG) &&
        refuse("export_lever = :own places each region's foreign-savings lever on its own \
            rest-of-world agent, and a pegged region here exports nothing; set \
            export_lever = :share")
    ca_target = opts.external.target != :none
    ca_target && !regional && !invm &&
        refuse("a net-foreign-lending target is cleared by a per-region FSAV lever, and \
            this closure has none; set external scope = :regional")
    ca_target && !pub_regional &&
        refuse("the net-foreign-lending target nets each region's GDEF/IBUD/NBUD off its \
            factor income, and public_agents = :national has no regional budgets; set \
            public_agents = :regional")
    # the investment scale pegs the index where no lending row pins it
    invpeg = invm && (keep_external ? fixed_rer && !ca_target : true)
    check_option(opts.price_anchor, :price_anchor)
    ancon = opts.price_anchor === :index && !index_pinned(d, opts)
    pegs = scalar_fsav || (regional && !ca_target) || invpeg || ancon   # an index peg is built
    opts.external.numeraire == :wage && !pegs &&
        refuse("external numeraire = :wage names the index the FSAV lever pegs, and this \
            closure pegs none: " * (ca_target ? "a net-foreign-lending target replaces \
            the peg" : "fixed foreign savings without a per-region lever builds no lever") *
            "; use numeraire = :cpi")
    opts.external.numeraire == :wage && opts.skills &&
        refuse("external numeraire = :wage needs the non-skill wage")
    if opts.external.numeraire == :wage
        # a behavioural region with no curve and no indexation has a pinned nominal wage
        wfree(rr) = (i = ridx(rr); !beh(rr) || betam[i, 1] > 0 || sigmam[i, 1] > 0)
        pin = regional ? [rr for rr in NRG if !wfree(rr)] :
              invpeg && ca_target ? (wfree(Rg[res_r]) ? String[] : [Rg[res_r]]) :
              any(wfree, Rg) ? String[] : copy(Rg)
        # against the residual's own index a single pinned peg determines that index
        regional && !abspeg && length(pin) == 1 && wfree(Rg[res_r]) && empty!(pin)
        isempty(pin) || refuse("external numeraire = :wage pegs the wage of \
            $(join(pin, ", ")), which the labour closure pins already; give beta or \
            sigma a positive value there, or use numeraire = :cpi")
    end
    # fixed wages and one rental leave two trading pegged regions' prices to unit costs alone
    wfix(rr) = (i = ridx(rr); beh(rr) && all(iszero, betam[i, :]))
    function trades(rr)
        i = ridx(rr)
        J = sectors_in(d, i)
        O, X = setdiff(1:n, J), setdiff(1:R, i)
        fin = sum(sum(abs, x[J, X]) + sum(abs, x[O, i]) for x in (d.cons0, d.gov_r, d.inv_r,
                                                                    d.invnt_r))
        return fin + sum(abs, d.Z0[J, O]) + sum(abs, d.Z0[O, J]) + sum(abs, d.exp0[J]) +
               sum(abs, d.imp0[J]) + abs(d.m_c0[i]) + abs(d.m_g0[i]) + abs(d.m_i0[i]) +
               abs(d.m_n0[i]) > 0
    end
    fw = regional && !ca_target && opts.capital_market === :national ?
         [rr for rr in NRG if wfix(rr) && trades(rr)] : String[]
    if length(fw) >= 2
        ways = ["capital_market = :regional (or :sectoral, :cet)",
                "a wage curve (a positive beta) in " *
                (length(fw) == 2 ? "one of them" : "all of them but one")]
        # one national lever, which a fixed real exchange rate prices on the external account
        nat = fixed_rer ? "peg the index with one national lever" :
              "fix foreign saving nationally"
        (!fixed_rer || keep_external && external_live(d)) &&
            push!(ways, "external scope = :auto to $nat")
        refuse("with a fixed wage in $(join(fw, ", ")) and one national rental under \
            capital_market = :national, those regions price their goods at unit cost wherever \
            demand falls, " * "so the price-index pegs of their foreign-savings levers have \
            nothing to steer and the split of foreign saving between them is undetermined; set " *
            join(ways, ", ", ", or "))
    end
    return (; res_r, fixed_rer, regional, NRG, scalar_fsav, abspeg, xabs, XRG, ca_target, invm,
              invpeg, ancon, lshare)
end

"Capital-supply options, checked, and the held-return and stock-investment flags."
function _spec_capital(d, bld)
    (; opts, cfg) = bld
    check_option(opts.capital_supply, :capital_supply)
    check_option(opts.return_investment, :return_investment)
    kret = opts.capital_supply === :return
    kss = _stock_investment(opts)
    rinv = opts.return_investment
    alt = kret ? "return_investment = :rule" : "drop return_investment"
    kret || rinv !== :rule || refuse("return_investment = :rule sets what the solved stock costs \
        in investment, and capital_supply = :stock solves no stock; set capital_supply = :return")
    kret && rinv === :replacement && refuse("return_investment = :replacement moves investment \
        with the given stock's return, which capital_supply = :return holds at RET; set \
        capital_supply = :stock")
    kret || kss || return (; kret, kss)
    kret && opts.capital_market === :sectoral && refuse("capital_supply = :return holds every \
        sector's rental at its region's return, which is capital_market = :regional under \
        the same closure; set capital_market = :regional")
    kss && !kret && !(cfg.pub && opts.capital_market in (:regional, :cet)) &&
        refuse("return_investment = :replacement sets each region's investment on its own \
            rental over its own replacement cost; set public_agents = :regional and \
            capital_market = :regional or :cet")
    bare = [r for (ri, r) in enumerate(d.regions) if sum(d.kd0[sectors_in(d, ri)]) <= 0]
    isempty(bare) || refuse(kret ? "capital_supply = :return holds the rental of \
        $(join(bare, ", ")), which hosts no capital at base; use capital_supply = :stock" :
        "return_investment = :replacement moves the investment of $(join(bare, ", ")) with \
            the rental there, and $(join(bare, ", ")) hosts no capital at base; drop \
            return_investment")
    kss || return (; kret, kss)
    opts.investment === :saving && refuse("return_investment = :$rinv sets investment from the \
        stock, and investment = :saving sets it from saving; set investment = :budget or \
        :johansen, or $alt")
    pb, nb = public_budgets(d, opts), national_budgets(d)
    net = cfg.pub ? pb.i .- pb.di : [nb.i - nb.di]
    who = cfg.pub ? d.regions : ["the national investor"]
    lo = [who[k] for k in eachindex(net) if net[k] <= 0]
    isempty(lo) || refuse("return_investment = :$rinv holds the stock with the net investment \
        of $(join(lo, ", ")), which is not positive at base; set $alt")
    return (; kret, kss)
end
