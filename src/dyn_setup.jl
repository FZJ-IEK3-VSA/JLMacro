# run_dynamics, setup: options, state and the rules the period loop reads.

"The agg frame's GDP basis: the world chain, the regions' sum, or world spending off production."
_agg_basis(dyn) = dyn.agg_gdp_basis !== :auto ? dyn.agg_gdp_basis :
    dyn.gdp_side !== :production ? :expenditure_market :
    dyn.gdp_index === :chained ? :world_chain : :regional

"Dynamic options, checked, and the benchmark tax rates."
function _dyn_options(dc)
    (; dyn, mm, d) = dc
    check_option(dyn.gdp_side, :gdp_side)
    check_option(dyn.agg_gdp_basis, :agg_gdp_basis)
    check_option(dyn.agg_units, :agg_units)
    check_option(dyn.report_detail, :report_detail)
    check_option(dyn.passive_unemployment, :passive_unemployment)
    check_option(dyn.nfa_basis, :nfa_basis)
    check_option(dyn.consumption_clip, :consumption_clip)
    all(x -> 0 <= x <= 1, dyn.consumption_expect_weight) ||
        refuse("consumption_expect_weight is a share of the non-persistent weight")
    ext = dyn.report_detail === :extended
    check_option(dyn.gdp_valuation, :gdp_valuation)
    check_option(dyn.free_booking, :free_booking)
    check_option(dyn.gdp_deflator, :gdp_deflator)
    check_option(dyn.gdp_index, :gdp_index)
    check_option(dyn.capital_consumption, :capital_consumption)
    prodgdp = dyn.gdp_side === :production
    chained = dyn.gdp_index === :chained
    chained && !prodgdp &&
        refuse("gdp_index = :chained links the production volume, and gdp_side = \
            $(dyn.gdp_side) reports none; set gdp_side = :production")
    chained && dyn.agg_gdp_basis === :regional &&
        refuse("gdp_index = :chained links each region on its own prices, so the regional \
            volumes do not add; set agg_gdp_basis = :auto, which links the world flows")
    aggb = _agg_basis(dyn)
    check_option(dyn.tax_attribution, :tax_attribution)
    check_option(dyn.destock_attribution, :destock_attribution)
    check_option(dyn.destock_pricing, :destock_pricing)
    check_option(dyn.investment_scale_base, :investment_scale_base)
    check_option(dyn.gov_scale_base, :gov_scale_base)
    check_option(dyn.investment_closure, :investment_closure)
    check_option(dyn.pool_members, :pool_members)
    check_option(dyn.inventory_rule, :inventory_rule)
    check_option(dyn.indexation, :indexation)
    check_option(dyn.anchor, :anchor)
    check_option(dyn.debt_interest_incidence, :debt_interest_incidence)
    check_option(dyn.tariff_revenue, :tariff_revenue)
    check_option(dyn.solve_continuation, :solve_continuation)
    check_option(dyn.debt_feedback, :debt_feedback)
    check_option(dyn.nfa_feedback, :nfa_feedback)
    dyn.import_duty === nothing || !isempty(mm.opts.import_duty) ||
        refuse("DynOptions.import_duty drives the MDUTY cells declared on \
            ModelOptions.import_duty, and none are declared")
    dyn.tariff === nothing || (!isempty(mm.opts.tariff) && mm.opts.armington != :none) ||
        refuse("DynOptions.tariff drives the TARIFF cells declared on ModelOptions.tariff, \
            and this model has none")
    dyn.payroll_tax === nothing || mm.opts.payroll_tax !== :none ||
        refuse("DynOptions.payroll_tax drives the PTX wedge, which \
            ModelOptions.payroll_tax = :none does not build; set a benchmark rate \
            (0.0 builds the wedge at a zero rate)")
    check_option(dyn.migration, :migration)
    check_option(dyn.mig_signal, :mig_signal)
    check_option(dyn.migration_demand, :migration_demand)
    dyn.mig_signal === :harris_todaro && any(!=(0), dyn.mig_ur_elast) &&
        refuse("mig_signal = :harris_todaro carries the unemployment channel inside the \
            expected-income index at a theory-fixed weight; set mig_ur_elast = 0")
    dyn.income_tax_rate isa Symbol && check_option(dyn.income_tax_rate, :income_tax_rate)
    tyb = income_tax_rates(d, mm.opts)
    bshr = benefit_shares(d, mm.opts)
    tyd = dyn.income_tax_rate === :data ? observed_income_tax(d, mm.opts) : nothing
    mm.opts.income_tax_scaling === ModelOptions().income_tax_scaling ||
        mm.opts.income_tax === :data || tyd !== nothing || refuse("income_tax_scaling sets the \
        observed income-tax rate, which neither income_tax nor DynOptions.income_tax_rate reads \
        here; set one of them to :data")
    tyd !== nothing && all(isnan, tyd) &&
        refuse("income_tax_rate = :data needs observed income-tax rates, absent from \
            this dataset")
    dyn.closure isa Symbol && check_option(dyn.closure, :closure)
    for (rr, c) in (dyn.closure isa Symbol ? () : sort!(collect(dyn.closure); by = first))
        rr in d.regions || refuse("closure names region $rr, absent from this dataset")
        check_option(c, :closure)
    end
    _check_options(mm.opts, dyn, d)
    prop = mm.opts.household === :propensity
    ftxaux = prop || mm.opts.benefit_timing === :current
    sacc = dyn.sector_accounts
    emk, egw = _energy_weights(dyn, d)
    return (; ext, tyb, tyd, bshr, prop, ftxaux, prodgdp, chained, aggb, sacc, emk, egw)
end

"The goods the energy columns count, and each one's weight per benchmark money unit."
function _energy_weights(dyn, d)
    eg = dyn.energy_goods
    eg === nothing && return d.emask, Float64.(d.emask)
    dyn.sector_accounts || refuse("energy_goods weighs the energy columns of the sector \
        accounts, which this run does not report; set sector_accounts = true")
    w = eg isa AbstractDict ? eg : Dict(s => 1.0 for s in eg)
    isempty(w) && refuse("energy_goods names no good, so the energy columns count nothing; \
        name at least one sector, or leave it nothing for the dataset's energy goods")
    bad = sort([string(s) for s in keys(w) if !(s in d.sectors)])
    isempty(bad) || refuse("energy_goods names $(join(bad, ", ")), not sectors of this \
        dataset; name each in full, region and good, as in d.sectors")
    for s in d.sectors
        haskey(w, s) || continue
        x = w[s]
        x isa Real && isfinite(x) && x >= 0 || refuse("energy_goods weighs $s at $x; give a \
            finite, non-negative weight per benchmark money unit")
    end
    mk = [haskey(w, s) for s in d.sectors]
    return BitVector(mk), [mk[i] ? Float64(w[s]) : 0.0 for (i, s) in enumerate(d.sectors)]
end

"Per-region option lengths and the migration pool."
function _dyn_regions(dc)
    (; d, dyn, mm, prop, tyb, tyd) = dc
    Rg = d.regions
    R = length(Rg)
    for f in (:rho1, :constrained_share, :benefits, :wealth_mpc,
              :gov_income_elasticity, :capital_user_cost, :nfa0, :income_tax_rate,
              :consumption_expect_weight, :inv_return_elast, :nfa_interest,
              :mig_wage_elast, :mig_ur_elast, :nfa_feedback_speed)
        x = getfield(dyn, f)
        x isa AbstractVector && length(x) != R &&
            refuse("$f is per region and needs length $R, got $(length(x))")
    end
    all(x -> 0 <= x <= 1, _region_vec(dyn.rho1, R)) || refuse("rho1 = $(dyn.rho1) weighs last \
        period's consumption against this period's signals, which take 1 - rho1; give each in \
        [0, 1]")
    all(x -> 0 <= x <= 1, _region_vec(dyn.constrained_share, R)) || refuse("constrained_share = \
        $(dyn.constrained_share) is the share of households that consume their resources; give \
        each in [0, 1]")
    ew = _region_vec(dyn.mig_wage_elast, R)
    eu = _region_vec(dyn.mig_ur_elast, R)
    dyn.income_tax_rate isa Symbol || dyn.income_tax_rate === nothing ||
        all(0 .<= _region_vec(dyn.income_tax_rate, R) .< INCOME_TAX_CAP) ||
        refuse("income_tax_rate must lie in [0, $INCOME_TAX_CAP)")
    if prop && dyn.income_tax_rate !== nothing
        # the propensity levies the rate on its own base, scaled to the benchmark take
        hot = [Rg[ri] for ri in 1:R
               if _income_tax_rate(d, dyn, ri, tyb[ri]; tyd) * d.bhi_r[ri] /
                  mm.hh.b0[ri] >= INCOME_TAX_CAP]
        isempty(hot) || refuse("income_tax_rate reaches the cap of $INCOME_TAX_CAP on the \
            household base of $(join(hot, ", ")), where the rate applies scaled to the \
            benchmark take")
    end
    S = d.sectors
    nS = length(S)
    mig = dyn.migration != :none
    mig && R < 2 &&
        refuse("migration reallocates labour across regions, and this dataset has $R; \
            it needs >= 2")
    dyn.migration == :by_skill && !mm.opts.skills &&
        refuse("migration = :by_skill moves per-skill labour scales, which skills = false \
            does not build; set skills = true")
    migi = collect(1:R)
    if dyn.mig_regions !== nothing
        mig || refuse("mig_regions scopes migration, and migration = :none moves nobody; \
            set migration = :flow or :by_skill")
        migi = Int[]
        for rr in dyn.mig_regions
            i = findfirst(==(rr), Rg)
            i === nothing && refuse("mig_regions region $rr not in data")
            push!(migi, i)
        end
        length(migi) >= 2 || refuse("migration reallocates labour across the pool, and \
            mig_regions names $(length(migi)) region(s); it needs >= 2")
        all(_behavioural(mm, Rg[i]) for i in migi) ||
            refuse("mig_regions includes a passive region, which has no wage curve or \
                unemployment rate to migrate on")
    end
    mig && dyn.mig_regions === nothing && mm.opts.behavioural_regions !== nothing &&
        refuse("migration over every region would include the passive ones; name the \
            pool with mig_regions")
    # no elasticity in the pool and no inflow anywhere leave every labour stock where it is
    still = mig && all(iszero, ew[migi]) && all(iszero, eu[migi]) &&
            all(iszero(dyn.mig_inflow(r, t)) for r in Rg, t in 2:dyn.n_periods)
    still && @warn "migration = :$(dyn.migration) moves nobody: mig_wage_elast and \
        mig_ur_elast are zero over its pool, and mig_inflow is zero; give one a value, or set \
        migration = :none" maxlog = 1
    return (; Rg, R, ew, eu, S, nS, mig, migi)
end

"Wage-curve parameters, labour stocks and model flags."
function _dyn_labour(dc)
    (; mm, d, R, cfg, mig, dyn, ew, migi, Rg) = dc
    lax = labour_axis(mm.opts)
    NSK = length(d.skills)
    labm(f, name) = _lab_field(f, lax, R, NSK, cfg.by_skill, name)
    lalpha = labm(mm.opts.labour.alpha, "labour alpha")
    lgamma = labm(mm.opts.labour.gamma, "labour gamma")
    l0_r = [sum(d.l0[sectors_in(d, ri)]) for ri in 1:R]
    l0k = [[sum(d.l0_skill[sectors_in(d, ri), k]) for k in 1:NSK] for ri in 1:R]
    # persons in the labour force: employed heads over the benchmark employment rate
    n0k = (lf = labour_force0(d, mm.u0); [lf[ri, :] for ri in 1:R])
    moves(k) = all(l0k[ri][k] > 0 for ri in migi)
    # a pinned wage makes the real-wage term the deflator's reciprocal; by skill, per tier
    if mig && dyn.mig_signal === :additive && any(!=(0), ew)
        bm = labm(mm.opts.labour.beta, "labour beta")
        sm = labm(mm.opts.labour.sigma, "labour sigma")
        pin = dyn.migration === :by_skill ?
            ["$(Rg[ri]) $(d.skills[k])" for ri in migi, k in 1:NSK
             if sm[ri, k] == 0 && bm[ri, k] == 0 && moves(k)] :
            [Rg[ri] for ri in migi if all(iszero, sm[ri, :]) && all(iszero, bm[ri, :])]
        isempty(pin) || refuse("the additive migration signal reads deflation as attraction where \
            the nominal wage is pinned, as in $(join(pin, ", ")); set mig_signal = :harris_todaro, \
            a positive beta or sigma there, or mig_wage_elast = 0")
    end
    bare = !mig ? String[] : dyn.migration === :by_skill ?
        ["$(Rg[ri]) $(d.skills[k])" for ri in migi, k in 1:NSK if moves(k) && n0k[ri][k] <= 0] :
        [Rg[ri] for ri in migi if sum(n0k[ri]) <= 0]
    isempty(bare) || refuse("migration weights the pool by persons in the labour force, read \
        from the benchmark employed heads, and $(join(bare, ", ")) carries none; give the \
        dataset heads by tier")
    lab_cet = cfg.lab_cet
    cellprod = cfg.cellprod
    keep_external = cfg.keep_external
    miv = mi_sectors(d, mm.opts)
    pop = ones(R)          # per-region labour stock relative to base, moved by :flow
    pop_s = ones(R, NSK)   # per (region, skill) stock, moved by :by_skill
    gu = cfg.gu
    lclear = wage_clears(d, mm.opts)
    return (; lax, NSK, lalpha, lgamma, lclear, l0_r, l0k, n0k, lab_cet, cellprod, keep_external,
              miv, pop, pop_s, gu)
end

"Public agents and the fiscal instrument flags, checked."
function _dyn_public(dc)
    (; cfg, dyn, d, mm, Rg, prop) = dc
    pub = cfg.pub
    dyn.gdp_side == :expenditure && !pub &&
        refuse("gdp_side = :expenditure needs a government, an investor and an inventory \
            agent per region to spend in it; set public_agents = :regional")
    dyn.gdp_side == :expenditure && dyn.destock_attribution === :origin &&
        refuse("destock_attribution = :origin books a release's trade to its origin and its \
            spending to the holder, so no region's spending adds up to its product; set \
            destock_attribution = :holder")
    pb = pub ? public_budgets(d, mm.opts) : nothing
    nb = pub ? nothing : national_budgets(d)
    let who = pub ? Rg : ["the netted rows"],
        g = pub ? (pb.g, pb.dg, pb.i, pb.di) : ([nb.g], [nb.dg], [nb.i], [nb.di])
        _check_netbase("gov_scale_base", who, g[1], g[2], dyn.gov_scale_base === :net)
        _check_netbase("investment_scale_base", who, g[3], g[4],
                       dyn.investment_scale_base === :net)
    end
    bal = cfg.bal
    fscope = fiscal_scope_of(mm.opts)
    # under the propensity the income-tax instrument is solved, not stepped
    fis_itr = prop && bal && mm.opts.fiscal_instrument == :income_tax
    fis_par = bal && mm.opts.fiscal_instrument in (:lump_sum, :income_tax) && !fis_itr
    fis_ls = bal && mm.opts.fiscal_instrument == :lump_sum
    inc_t = bal && mm.opts.fiscal_instrument == :income_tax && !fis_itr
    fis_pay = bal && mm.opts.fiscal_instrument == :payroll
    fis_pay && dyn.payroll_tax !== nothing &&
        refuse("fiscal_instrument = :payroll sets the PTX wedge to clear the budget, \
            and DynOptions.payroll_tax drives the same wedge; drop the driver")
    fis_kap = bal && mm.opts.fiscal_instrument == :capital
    dyn.capital_tax === nothing || mm.opts.capital_tax !== :none ||
        refuse("DynOptions.capital_tax drives the capital wedge, which capital_tax = :none \
            does not build; set a benchmark rate")
    fis_kap && dyn.capital_tax !== nothing &&
        refuse("fiscal_instrument = :capital sets the capital wedge to clear the budget, \
            and DynOptions.capital_tax drives the same wedge; drop the driver")
    dyn.gdef_path === nothing || bal ||
        refuse("gdef_path holds the deficit, which fiscal = :deficit sets from the \
            rule; set fiscal = :balanced")
    dyn.debt_target === nothing || bal ||
        refuse("debt_target holds the deficit to steer the stock, which \
            fiscal = :deficit sets from the rule; set fiscal = :balanced")
    dyn.debt_target === nothing || dyn.gdef_path === nothing ||
        refuse("gdef_path and debt_target both write the held deficit; drop one")
    return (; pub, pb, nb, bal, fscope, fis_par, fis_ls, inc_t, fis_pay, fis_kap, fis_itr)
end

"Investment allocation and labour reallocation."
function _dyn_allocation(dc)
    (; dyn, cfg, pub, nS, lab_cet, mm, NSK, d, lax, R, S) = dc
    check_option(dyn.investment_allocation, :investment_allocation)
    inv_ret = dyn.investment_allocation == :returns
    sectk = cfg.sectk
    capk_cet = cfg.capk_cet
    splitk = sectk || capk_cet
    inv_ret && !pub && !(splitk && dyn.capital_accum) &&
        refuse("investment_allocation = :returns reallocates per-region budgets or \
            per-sector stocks; it needs public_agents = :regional, or \
            capital_market = :sectoral or :cet with capital_accum")
    check_option(dyn.labour_reallocation, :labour_reallocation)
    partial = dyn.labour_reallocation == :partial
    hs = expand_param(dyn.hire_speed, nS)
    fs = expand_param(dyn.fire_speed, nS)
    partial && !lab_cet &&
        refuse("labour_reallocation = :partial drifts the sector shares of the labour \
            transformation, which labour_mobility = :cet builds; set it")
    !partial && any(!=(0), hs .+ fs) &&
        refuse("hire_speed and fire_speed drift the sector shares under \
            labour_reallocation = :partial; set it")
    all(>=(0), hs) && all(>=(0), fs) || refuse("hire_speed and fire_speed are non-negative")
    lks = mm.opts.skills ? (1:NSK) : (1:1)
    lb0(j, k) = mm.opts.skills ? d.l0_skill[j, k] : d.l0[j]
    if partial
        elm = _lab_matrix(mm.opts.esub_lab_cet, lax, R, NSK)
        fast = [S[j] for j in 1:nS if max(hs[j], fs[j]) >= 2 * minimum(elm[d.region_of[j], lks])]
        if !isempty(fast)
            msg = "hire or fire speed at or above twice the labour transformation elasticity \
                in $(join(first(fast, 3), ", ")); the share drift may not converge"
            # keyed by its text: each set of fast sectors warns once a session
            @warn msg _id = msg maxlog = 1
        end
    end
    watch = _DriftWatch(nS, R)
    lprev = ones(nS)                   # the drifted sector labour scales a period earlier
    inv_ret && pub && mm.opts.investment_pool == :regional &&
        refuse("investment_allocation = :returns reallocates the pool across regions, \
            which investment_pool = :regional pins to each region's own savings; use \
            the national pool")
    return (; inv_ret, capk_cet, splitk, partial, hs, fs, lks, lb0, watch, lprev)
end

"Household, transfer and agent state."
function _dyn_households(dc)
    (; pub, pb, d, R, fis_ls, fscope, M, Rg, nb, cfg, NSK, mm, dyn, prop) = dc
    af = pub ? copy(pb.i) : Float64[]  # allocated regional investment bases
    KJ = ones(length(d.sectors))       # per-sector capital stock relative to base
    lscj = ones(length(d.sectors))     # drifted sector labour scales
    trf = zeros(R)                     # fiscal transfer state, nominal
    itr = zeros(R)                     # implied income-tax rate under :income_tax
    bshare = d.bhi_r ./ sum(d.bhi_r)   # one national instrument draws by income share
    trfsol(ri) = fis_ls && fscope != :regional ? value(M[:TRF]) * bshare[ri] :
                 value(M[:TRF][Rg[ri]])
    Cpre = Dict{String,Float64}()      # pre-update rule consumption for wedge re-solves

    IVR::Vector{Int} = pub ? [ri for ri in 1:R if pb.n[ri] > 0] : Int[]
    nagent = pub ? R : 1
    g_base, i_base, n_base = pub ? (sum(pb.g), sum(pb.i), sum(pb.n[IVR])) :
                                   (nb.g, nb.i, nb.n)
    # absorption nets the destocked supply off; the gross bases carry the incidence shares
    g_net, i_net, n_net = d.g0, d.i0, d.n0

    by_skill = cfg.by_skill
    # the rule's target before the stocks' flows are added, which the habit reads
    C = Dict(r => sum(d.cons0[:, findfirst(==(r), Rg)]) for r in Rg)
    # realised benchmark income; the wedge is the imputation a rule adds back to its base
    Yinc = Dict(r => (ri = findfirst(==(r), Rg); d.bhi_r[ri] - d.wedge_r[ri]) for r in Rg)
    K = Dict(r => 1.0 for r in Rg)     # capital stock relative to base
    wage_prev = Dict(r => 1.0 for r in Rg)   # lagged wage / price for the WINT recursion
    wage_prev_s = Dict(r => ones(NSK) for r in Rg)  # per-skill lags for the URS intercepts
    wdef_prev = Dict(r => 1.0 for r in Rg)
    pcons = Dict(r => 1.0 for r in Rg)
    sav_r = Dict{String,Float64}()
    ftx0 = fiscal_transfer0(d, mm.opts)
    corp = corporate_rates(d, mm.opts)
    corpf0 = corporate_flows(d, mm.opts)
    ctg = [Rg[r] for r in 1:R if corpf0.tax_src[r] > 1e-9 * sum(d.kd0)]
    resid = mm.opts.corporate_tax_basis === :residence
    pool = mm.opts.corporate_saving === :pool
    csav_r = Dict{String,Float64}()       # pooled corporate retention, base-price units
    for r in Rg
        ri = findfirst(==(r), Rg); nu = d.nu_r[ri]
        sav_r[r] = d.bhi_r[ri] - d.c0_r[ri] - nu / (1 - nu) * (sum(d.cons0[:, ri]) + d.m_c0[ri]) -
                   ftx0[ri]
        csav_r[r] = pool ? corpf0.saving[ri] : 0.0
        # the propensity's saving is the owner household's, retention included
        prop && (sav_r[r] = _saving0(d)[ri]; csav_r[r] = 0.0)
    end
    wealth = Dict(r => 0.0 for r in Rg)   # accumulated excess savings, base-price units
    sav0_r = Dict{String,Float64}()       # benchmark saving, set after period 1
    return (; af, KJ, lscj, trf, itr, bshare, trfsol, Cpre, IVR, nagent, g_base, i_base, n_base,
              g_net, i_net, n_net, by_skill, C, Yinc, K, wage_prev, wage_prev_s, wdef_prev, pcons,
              sav_r, corp, corpf0, ctg, resid, pool, csav_r, wealth, sav0_r)
end

"The baseline's scale indices, which `_set_scale!` writes before a period's rules read them."
function _dyn_scale(dc)
    (; dyn, d, R, pub, mm) = dc
    dflt = DynOptions()
    for o in (:scale_lags, :committed_index, :stock_path, :labour_index, :cap_index,
              :ets_cap_index)
        check_option(getfield(dyn, o), o)
        mm.opts.baseline_scale || getfield(dyn, o) === getfield(dflt, o) || refuse("$o sets how \
            a rule follows the baseline's scale indices, which baseline_scale = false does not \
            build; set baseline_scale = true, or drop it")
    end
    mm.opts.baseline_scale || all(==(:fixed), values(dyn.ets_segment_index)) ||
        refuse("ets_segment_index = :scale moves a segment's cap with the baseline's scale \
            index, which baseline_scale = false does not build; set baseline_scale = true")
    dyn.stock_path === :constant_ratio && dyn.debt_accumulation === :deficit &&
        refuse("stock_path = :constant_ratio compounds only the debt's deviation from its opening \
            ratio, and debt_accumulation = :deficit books the whole deficit; set stock_path = :law")
    # the index, its lag, and the factor that carries a lagged level into the period
    sc, scp, lagr = ones(R), ones(R), ones(R)
    # population, and income per head with its lag
    popx, prodx, prodp = ones(R), ones(R), ones(R)
    scn, scnp, lagn, scx = Ref(1.0), Ref(1.0), Ref(1.0), Ref(1.0)
    # a national agent's base sums its regions' parts, at benchmark income weights
    natw = d.bhi_r ./ sum(d.bhi_r)
    asc(i) = pub ? sc[i] : scn[]
    ascp(i) = pub ? scp[i] : scnp[]
    alag(i) = pub ? lagr[i] : lagn[]
    # the capital stock's carry into next period, and the levels a parameter holds from the build
    kcar, held = ones(R), Ref{Any}(nothing)
    # the index foreign claims and benchmark external flows ride, and whether the table is closed
    xsc, xscp, xzs = ones(R), ones(R), zero_sum(d, mm.opts)
    return (; sc, scp, lagr, popx, prodx, prodp, scn, scnp, lagn, scx, natw, asc, ascp, alag,
              kcar, held, xsc, xscp, xzs)
end

"The scale indices of period t; period one is the benchmark, where every index is one."
function _set_scale!(dc, t)
    (; dyn, mm, Rg, sc, scp, lagr, popx, prodx, prodp, scn, scnp, lagn, scx, natw,
       keep_external, kcar, xsc, xscp, xzs) = dc
    at(f, r, u) = u > 1 ? Float64(f(r, u)) : 1.0
    adj = dyn.scale_lags === :adjusted
    for (ri, r) in enumerate(Rg)
        s, sp = at(dyn.scale, r, t), at(dyn.scale, r, t - 1)
        n, np = at(dyn.scale_pop, r, t), at(dyn.scale_pop, r, t - 1)
        all(x -> isfinite(x) && x > 0, (s, sp, n, np)) || refuse("period $t: scale and \
            scale_pop of $r are $s and $n; a scale index is positive and finite")
        sc[ri], scp[ri], lagr[ri] = s, sp, adj ? s / sp : 1.0
        popx[ri], prodx[ri], prodp[ri] = n, s / n, sp / np
        # the benchmark investment ratio holds the balanced stock on the baseline
        kcar[ri] = dyn.capital_growth === :balanced && t < dyn.n_periods ?
                   at(dyn.scale, r, t + 1) / s : 1.0
    end
    # written about one, so that indices at one give exactly one
    scn[] = 1 + sum(natw .* (sc .- 1))
    scnp[] = 1 + sum(natw .* (scp .- 1))
    lagn[] = adj ? scn[] / scnp[] : 1.0
    # on a closed table a claim is on the other regions, so on unequal indices it rides the world's
    world = xzs && !(allequal(sc) && allequal(scp))
    xsc .= world ? scn[] : sc
    xscp .= world ? scnp[] : scp
    scx[] = t > 1 ? Float64(dyn.scale_external(t)) : 1.0
    isfinite(scx[]) && scx[] > 0 || refuse("period $t: scale_external is $(scx[]); a scale \
        index is positive and finite")
    scx[] == 1 || keep_external || refuse("scale_external scales the ROW account, which the \
        closed :mrio table drops")
    moved = any(!=(1), sc) || any(!=(1), popx) || scx[] != 1
    moved && !mm.opts.baseline_scale && refuse("scale, scale_pop and scale_external drive \
        the scale parameters, which baseline_scale = false does not build; set \
        baseline_scale = true")
    mm.opts.baseline_scale && _scale_params!(dc, t)
    return
end

"The stated capital stock of region r in period t, over base; one where the run solves it."
function _kref(dc, r, t)
    (; dyn, mm) = dc
    k = t > 1 ? Float64(dyn.kref(r, t)) : 1.0
    isfinite(k) && k > 0 || refuse("period $t: kref of $r is $k; a capital stock is positive \
        and finite")
    k == 1 || !dyn.capital_accum || refuse("kref states the capital stock, which \
        capital_accum = true accumulates; set capital_accum = false")
    k == 1 || mm.opts.capital_supply !== :return || refuse("kref states the capital stock, \
        which capital_supply = :return solves; set capital_supply = :stock")
    return k
end

"Write the scale parameters, and the levels set at the build on the index of their agent."
function _scale_params!(dc, t)
    (; dyn, M, Rg, sc, popx, prodx, scn, scx, held) = dc
    t == 1 && (held[] = _held_levels(dc))
    for (p, v, ri) in held[]
        set_value!(p, v * (ri == 0 ? scn[] : sc[ri]))
    end
    ci = dyn.committed_index
    for (ri, r) in enumerate(Rg)
        set_value!(M[:SCL][r], sc[ri])
        set_value!(M[:SCLA][r], dyn.labour_index === :productivity ? prodx[ri] : 1.0)
        set_value!(M[:CSC][r], ci === :population ? popx[ri] : ci === :scale ? sc[ri] : 1.0)
    end
    set_value!(M[:SCLN], scn[])
    set_value!(M[:SCLX], scx[])
    return
end

"Parameters the run leaves at a benchmark level, each with that level and its region, 0 national."
function _held_levels(dc)
    (; mm, M, Rg, dyn, bal, pub, tgt) = dc
    h = Tuple{Any,Float64,Int}[]
    hold!(p, ri) = push!(h, (p, value(p), ri))
    (AUT, DEPB, CATGTN) = _objs(M, :AUT, :DEPB, :CATGTN)
    if bal && dyn.gdef_path === nothing && dyn.debt_target === nothing && dyn.gdef_share === nothing
        pub ? foreach(ri -> hold!(M[:GDEF][Rg[ri]], ri), eachindex(Rg)) : hold!(M[:GDEF], 0)
    end
    ks = tgt === :benchmark ? dc.NRGd : ()
    foreach(r -> hold!(M[:CATGT][r], findfirst(==(r), Rg)), ks)
    CATGTN === nothing || hold!(CATGTN, 0)
    for (ri, r) in enumerate(Rg)
        AUT === nothing || hold!(AUT[r], ri)
        DEPB === nothing || mm.hh.dfund !== :benchmark || hold!(DEPB[r], ri)
    end
    return h
end

"Debt, foreign assets, investment pools and government scaling."
function _dyn_finance(dc)
    @boxed (; dyn, nagent, R, sav_r, Rg, d, csav_r, pub, bshare, mm, Yinc, prop, sc, scp, lagr) = dc
    debt = [_perreg(dyn.debt0, i) for i in 1:nagent]   # opening stock, else deviations
    check_option(dyn.debt_accumulation, :debt_accumulation)
    check_option(dyn.debt_deviation_basis, :debt_deviation_basis)
    dyn.debt_accumulation === :deficit &&
        dyn.debt_deviation_basis !== DynOptions().debt_deviation_basis &&
        refuse("debt_deviation_basis values the benchmark deficit a deviation is taken from, \
            and debt_accumulation = :deficit adds the whole deficit; drop debt_deviation_basis")
    dyn.debt_target === nothing || dyn.debt_accumulation === :deficit ||
        refuse("debt_target steers the stock towards a ratio of nominal product, and \
            debt_accumulation = :deviation carries only deviations from the benchmark \
            deficit; set debt_accumulation = :deficit")
    gdef0 = zeros(nagent)    # benchmark deficit, set after period 1
    debtint = zeros(nagent)  # the period's interest expense, financed by new borrowing
    nfa = [_perreg(dyn.nfa0, ri) for ri in 1:R]        # opening stock, else deviations
    tb0 = zeros(R)           # benchmark trade balance, set after period 1
    cpi0 = ones(R)           # benchmark consumer prices, likewise
    nl0 = zeros(R)           # benchmark net lending and equity outflow, likewise
    eq0 = zeros(R)
    # last period's nominal market saving, the financing weights; benchmark prices are one
    savn_prev = prop ? [sav_r[Rg[ri]] for ri in 1:R] :
                [sav_r[Rg[ri]] - d.wedge_r[ri] + csav_r[Rg[ri]] for ri in 1:R]
    nfaint = zeros(R)        # the period's interest on nfa, zero-sum on a closed table
    nfa_nom = dyn.nfa_basis == :current_account
    # household interest receipts: nominal coupons deflated, nfa returns as the stock's basis
    intrec(ri, pc) = (pub ? debtint[ri] : debtint[1] * bshare[ri]) / pc +
                     (nfa_nom ? nfaint[ri] / pc : nfaint[ri])
    # a paid coupon is borrowed by the government and endowed to its households
    govint(i) = dyn.debt_interest_incidence === :government ? debtint[i] : 0.0
    nfb = nfa_feedback_of(mm.opts, dyn) === :consumption
    spend_signal = !prop && dyn.nfa_spending_entry === :signal
    int_signal = !prop && dyn.interest_entry === :signal
    spend_signal && !nfb && @warn "nfa_feedback = :auto leaves the foreign stock unsteered under \
        nfa_spending_entry = :signal; set nfa_feedback = :consumption with a speed, or \
        nfa_spending_entry = :budget" maxlog = 1
    # a measured rate is set once the setup can no longer refuse
    mu = nfb && dyn.nfa_feedback_speed !== :measured ? nfa_feedback_speeds(mm, dyn) : zeros(R)
    # spending out of the foreign stock, deflated as the interest on it is
    nfa_off = zeros(R)
    nfaspend(ri, pc) = mu[ri] * (nfa_nom ? (nfa[ri] - nfa_off[ri]) / pc : nfa[ri] - nfa_off[ri])
    dint(ri) = pub ? govint(ri) : govint(1) * bshare[ri]
    inv_regional = mm.opts.investment_pool == :regional
    npool = inv_regional ? R : 1
    pool_of(ri) = inv_regional ? ri : 1
    for f in (:investment_adj_speed, :investment_savings_ema, :investment_scale_growth_cap)
        x = getfield(dyn, f)
        x isa AbstractVector && length(x) != npool &&
            refuse("$f is per investment pool and needs length $npool, got $(length(x))")
    end
    # a region whose benchmark pool is not positive saves nothing towards investment
    live_r = _pool_saving0(d, mm.opts) .> 1e-9 .* d.bhi_r
    member = dyn.pool_members === :all ? trues(R) : live_r
    # each region's saving carried by `c`
    cf(c, ri) = c === nothing ? 1.0 : c[ri]
    pool_savings(p, c = nothing) = inv_regional ? (sav_r[Rg[p]] + csav_r[Rg[p]]) * cf(c, p) :
        sum((sav_r[Rg[ri]] + csav_r[Rg[ri]]) * cf(c, ri) for ri in 1:R if member[ri]; init = 0.0)
    inv_scale_prev = ones(npool)
    inv_scale = ones(npool)
    savings_ema = [pool_savings(p) for p in 1:npool]
    pool_live = inv_regional ? live_r : [pool_savings(1) > 1e-9 * sum(d.bhi_r)]
    base_savings = max.(savings_ema, 1e-9)
    dead = [Rg[ri] for ri in 1:R if !live_r[ri]]
    dyn.investment_closure == :keynesian && dyn.pool_members === :positive && !isempty(dead) &&
        @warn "no positive benchmark saving in $(join(dead, ", ")), left out of the keynesian \
            pool; a pool with no member keeps its investment scale at one" maxlog = 1
    gov_regional = mm.opts.gov_scaling == :regional
    base_gov_income = gov_regional ? max.(d.bhi_r, 1e-9) :
                      fill(max(sum(d.bhi_r), 1e-9), nagent)
    gov_scale(ri) = 1 + _perreg(dyn.gov_income_elasticity, ri) *
                    ((gov_regional ? (Yinc[Rg[ri]] + d.wedge_r[ri] * scp[ri]) * lagr[ri] :
                      sum(Yinc[r] * lagr[x] for (x, r) in enumerate(Rg)) +
                      sum(d.wedge_r .* scp .* lagr)) /
                     (gov_regional ? base_gov_income[ri] * sc[ri] :
                      max(sum(d.bhi_r .* sc), 1e-9)) - 1)
    # the period-one fit, the last period's drivers, those of the last reading and its state
    nfa_fit, nfa_drivers, nfa_regime, nfa_read = (Ref{Any}(nothing) for _ in 1:4)
    nfa_update = Ref(_nfa_rereads(mm.opts, dyn, d))
    nfa_low = Ref(false)     # whether the run has noted a reading met at no spending
    nfa_root = Ref(NaN)      # the rate's root before its clamp, on the largest weight
    return (; debt, gdef0, debtint, nfa, nfa_off, tb0, cpi0, nl0, eq0, savn_prev, nfaint, nfa_nom,
              intrec,
              govint, dint, nfb, nfaspend, spend_signal, int_signal, nfamu = mu, inv_regional,
              nfa_fit, nfa_drivers, nfa_regime, nfa_read, nfa_update, nfa_low, nfa_root,
              npool, pool_of, member, pool_savings, inv_scale_prev, inv_scale, savings_ema,
              pool_live, base_savings, gov_scale)
end

"Every refusal the options alone decide, which the run and the Monte Carlo pre-checks share."
function _check_options(opts, dyn, d)
    _check_clearing_run(opts, dyn, d)
    _check_household(opts, dyn, d)
    _check_caps(opts, dyn, d)
    _check_stock_basis(opts, dyn, d)
    _check_investment(opts, dyn, d)
    _check_gdp_share(opts, dyn)
    _check_blocks(opts, dyn, d)
    _check_steer(opts, dyn, d)
    _check_nfa(opts, dyn, d)
    _check_measurement(opts, dyn, d)
    _check_ets(opts, dyn)
    _check_segments(opts, dyn)
    _check_free(opts, dyn, d)
    _check_resource(opts, dyn, d)
    _check_mark(dyn)
    _check_flow_budget(opts, d)
    _check_tax_floor(opts, d)
    _check_demand(opts, dyn)
    return
end

"Refuse a share of GDP that no budget or lending target takes, or a GDP no share reads."
function _check_gdp_share(opts, dyn)
    check_option(dyn.share_gdp, :share_gdp)
    gs, cs = dyn.gdef_share !== nothing, dyn.ca_share !== nothing
    dyn.share_gdp === :lagged || gs || cs || refuse("share_gdp names the GDP gdef_share and \
        ca_share read, and neither is set; drop it")
    gs && opts.fiscal !== :balanced && refuse("gdef_share adds to the held deficit, which \
        fiscal = :deficit sets from the rule; set fiscal = :balanced")
    gs && dyn.debt_target !== nothing && refuse("gdef_share and debt_target both write the held \
        deficit; drop one")
    t = opts.external.target
    cs && t !== :path && refuse("ca_share adds to the lending target ca_path sets, which the \
        external target :$t does not read; build with ExternalClosure(target = :path)")
    return
end

"Refuse a stock rule's basis or levy base that no rule reads, or a ratio on indices held at one."
function _check_stock_basis(opts, dyn, d)
    check_option(dyn.stock_root_basis, :stock_root_basis)
    check_option(dyn.debt_target_base, :debt_target_base)
    dyn.debt_target_base === :benchmark_offset || dyn.debt_target !== nothing ||
        refuse("debt_target_base sets the deficit the debt_target levy is taken on, and no \
            debt_target is set; drop it")
    dyn.stock_root_basis === :level && return
    nfa = _nfa_measured(opts, dyn)
    debt_feedback_of(opts, dyn) === :path || dyn.debt_target !== nothing || nfa ||
        refuse("stock_root_basis sets whether the debt steer, the debt_target levy and the \
            measured foreign rate close a stock's gap on its level or over its index, and none \
            acts in this run; drop it")
    opts.baseline_scale || refuse("stock_root_basis = :ratio closes the stocks' gaps over the \
        scale index, which is one in every period of a build without baseline_scale; build with \
        baseline_scale = true, or drop it")
    nfa && _baseline_of(dyn) === nothing && refuse("stock_root_basis = :ratio measures the foreign \
        rate over the index, which needs a marked baseline; mark the run with as_baseline(dyn), or \
        set stock_root_basis = :level")
    nfa && zero_sum(d, opts) && length(d.regions) < 2 && refuse("stock_root_basis = :ratio \
        reads the foreign stock's root over the index, and a single region whose stocks sum to \
        zero holds none, so its rate is zero on either basis; set stock_root_basis = :level")
    return
end

"Refuse output caps on a build that rations no sector, where nothing reads them."
function _check_caps(opts, dyn, d)
    given = any(isfinite(dyn.caps(s, t)) for s in d.sectors for t in 1:dyn.n_periods)
    !given || !isempty(cap_sector_set(d, opts)) ||
        refuse("caps caps the output of the sectors cap_sectors names, and this build names \
            none; build with cap_sectors (a list of sectors, or :all), or drop caps")
    return
end

"Refuse the debt settings that no steer reads or that no steer can carry."
function _check_steer(opts, dyn, d)
    check_option(dyn.debt_steer_offset, :debt_steer_offset)
    nagent = opts.public_agents === :regional ? length(d.regions) : 1
    for f in (:debt0, :debt_interest, :debt_target_speed, :debt_feedback_speed)
        x = getfield(dyn, f)
        x isa AbstractVector && length(x) != nagent &&
            refuse("$f is per government agent and needs length $nagent, got $(length(x))")
    end
    path = debt_feedback_of(opts, dyn) === :path
    dyn.debt_steer_offset === DynOptions().debt_steer_offset || path && dyn.n_periods >= 2 ||
        refuse("debt_steer_offset sets how the debt steer meets the deficits' own return, and \
            no debt steer acts in this run; drop it")
    path || (nfa_feedback_of(opts, dyn) === :consumption && dyn.nfa_feedback_speed isa Symbol &&
             dyn.nfa_target_speed === DynOptions().nfa_target_speed) ||
        all(==(DEBT_FEEDBACK_SPEED_DEFAULT), dyn.debt_feedback_speed) ||
        refuse("debt_feedback_speed sets the steer on the debt, which neither debt_feedback = \
            :path nor the target of a measured or import-share nfa_feedback_speed reads; drop it")
    path || return
    opts.fiscal === :balanced && refuse("debt_feedback = :path steers the deficit on the debt, \
        and fiscal = :balanced holds the deficit; set debt_feedback = :none, or steer the stock \
        with debt_target")
    dyn.debt_accumulation === :deficit && refuse("debt_feedback = :path steers on the stock's gap \
        to the benchmark path, and debt_accumulation = :deficit carries the whole deficit; set \
        debt_accumulation = :deviation")
    dyn.indexation === :current && dyn.current_residual === :government &&
        refuse("current_residual = :government holds the government budget at base prices, \
            which debt_feedback = :path steers on the debt; choose :investment or :consumption")
    slow = [i for i in 1:nagent
            if _perreg(dyn.debt_feedback_speed, i) <= _perreg(dyn.debt_interest, i)]
    isempty(slow) || refuse("debt_feedback_speed must exceed debt_interest, or the steered stock \
        still compounds; it does not for government agent $(join(slow, ", "))")
    return
end

"Whether the run measures the steer's return, which needs a steer and a period to apply it."
_steer_measured(opts, dyn) = dyn.debt_steer_offset !== :none && dyn.n_periods >= 2 &&
    debt_feedback_of(opts, dyn) === :path

"Whether the run measures the foreign stock's spending rate, which needs a period to apply it."
_nfa_measured(opts, dyn) = dyn.nfa_feedback_speed === :measured && dyn.n_periods >= 2 &&
    nfa_feedback_of(opts, dyn) === :consumption

"Whether the run reads the measured rate again, on a fit that a single zero-sum region lacks."
_nfa_rereads(opts, dyn, d) = _nfa_measured(opts, dyn) &&
    !(zero_sum(d, opts) && length(d.regions) < 2) && nfa_rate_update_of(dyn) in (:regime, :state)

const POLICY_PATHS = (:tariff, :import_duty, :payroll_tax, :capital_tax, :gdef_path, :gdef_share,
                      :ets_cap, :ets_segment_cap, :ets_free)

"Refuse the measurements' settings where no measurement reads them."
function _check_measurement(opts, dyn, d)
    check_option(dyn.measurement_paths, :measurement_paths)
    check_option(dyn.measurement_hold, :measurement_hold)
    dflt = DynOptions()
    meas = _steer_measured(opts, dyn) || _nfa_measured(opts, dyn)
    base = something(dyn.baseline_paths, dflt)
    dyn.measurement_paths === dflt.measurement_paths ||
        meas && any(getfield(dyn, f) !== getfield(base, f) for f in POLICY_PATHS) ||
        refuse("measurement_paths sets whether the measurements' copies keep the policy paths, \
            and no measurement here reads one; drop it")
    held = _steer_measured(opts, dyn) ||
           _nfa_measured(opts, dyn) && dyn.nfa_rate_map === :own
    # under fixed ownership the equity flow reaches the model through the foreign stock alone
    moves = opts.new_capital_ownership === :saving || dyn.nfa_basis === :current_account &&
            (any(!iszero, dyn.nfa_interest) || nfa_feedback_of(opts, dyn) === :consumption)
    dyn.measurement_hold === dflt.measurement_hold || held && dyn.capital_accum && moves ||
        refuse("measurement_hold sets what the measurements' copies hold with capital, and no \
            measurement here holds capital whose ownership moves or whose equity flow the model \
            reads; drop it")
    up = nfa_rate_update_of(dyn)
    dyn.nfa_rate_update === dflt.nfa_rate_update || _nfa_measured(opts, dyn) ||
        refuse("nfa_rate_update sets when the measured foreign rate is read again, and no rate \
            is measured here; drop it")
    single = zero_sum(d, opts) && length(d.regions) < 2
    why = dyn.n_periods == 2 ? "a run of two periods has no such period" :
          "a single region whose stocks sum to zero carries no fit"
    dyn.nfa_rate_update in (:regime, :state) && _nfa_measured(opts, dyn) &&
        (dyn.n_periods == 2 || single) && refuse("nfa_rate_update = :$up reads the foreign rate \
            again in a period after the first and before the last, on the measurement's fit, and \
            $why; drop it")
    up in (:regime, :state) && dyn.nfa_rate_map === :impact &&
        refuse("nfa_rate_update = :$up reads the foreign stocks' own recursion again, and \
            nfa_rate_map = :impact places the impact map's root; set nfa_rate_update = :benchmark")
    up in (:regime, :state) && dyn.measurement_paths === :policies &&
        refuse("nfa_rate_update = :$up reads the rate again where the drivers leave the \
            regime measured, and measurement_paths = :policies measures it under the run's \
            policy paths; set nfa_rate_update = :benchmark")
    return
end

"Refuse an ets_rtol that is no gap, that passes a missed cap, or that no secant reads."
function _check_ets(opts, dyn)
    tol = dyn.ets_rtol
    isfinite(tol) && tol > 0 || refuse("ets_rtol is the relative gap to the ETS cap at which the \
        secant on the permit price stops, and $tol is none; give a positive number, ETS_RTOL = \
        $ETS_RTOL by default")
    tol <= ETS_WARN_RTOL || refuse("ets_rtol = $tol would stop the secant beyond ETS_WARN_RTOL = \
        $ETS_WARN_RTOL, the gap at which the run warns that the cap is missed; give at most that")
    tol == ETS_RTOL && return
    why = opts.carbon !== :ets ? "carbon = $(opts.carbon) builds no permit price" :
          opts.ets_clearing !== :secant ? "ets_clearing = :$(opts.ets_clearing) meets the cap \
              inside the solve" : dyn.ets_cap === nothing && dyn.ets_segment_cap === nothing ?
          "no ets_cap sets a cap to clear" : ""
    isempty(why) || refuse("ets_rtol sets where the secant on the permit price stops, and $why; \
        drop it")
    return
end

"Keywords of `dyn` for the measurements' copies: the baseline's paths, settings at defaults."
function _unshocked(dyn)
    dflt = DynOptions()
    # the paths a marked run departs from, else the benchmark's
    base = something(dyn.baseline_paths, dflt)
    own = (:ca_path, :ca_share, :debt_target)
    keep = dyn.measurement_paths === :policies ? (own..., POLICY_PATHS...) : own
    path(f) = fieldtype(DynOptions, f) in (Function, Union{Nothing,Function}) && f ∉ keep
    reset(f) = path(f) || f in (:measurement_paths, :measurement_hold, :nfa_rate_update) ||
               f === :ets_rtol && path(:ets_cap) && getfield(base, :ets_cap) === nothing &&
               getfield(base, :ets_segment_cap) === nothing
    return Dict{Symbol,Any}(f => !reset(f) ? getfield(dyn, f) :
                                 path(f) ? getfield(base, f) : getfield(dflt, f)
                            for f in fieldnames(DynOptions))
end

"A driver path that adds to another per key and period; the calibration's baseline shift is one."
abstract type AbstractShift <: Function end

"`dyn` marked as a baseline: its own path of every driver, on which the measurements run."
as_baseline(dyn::DynOptions) =
    _with(dyn; baseline_paths = NamedTuple{DRIVER_FIELDS}(Tuple(getfield(dyn, f)
                                                                for f in DRIVER_FIELDS)))

"Refuse a baseline mark that is not a path for every driver, as `as_baseline` writes it."
function _check_mark(dyn)
    m = dyn.baseline_paths
    m === nothing || keys(m) == DRIVER_FIELDS &&
        all(f -> getfield(m, f) isa fieldtype(DynOptions, f), DRIVER_FIELDS) ||
        refuse("baseline_paths marks the paths a run departs from, one for each of the \
            drivers $(join(DRIVER_FIELDS, ", ")) in that order; mark the baseline with \
            as_baseline(dyn)")
    return
end

"A copy of mm set up for each run in `dyns`, the base first, the last from displaced starts."
function _copies(mm, dyns; hold = false, hold_debt = false, noise = false, assets = true,
                 spend = false, limits = false, measured = nothing)
    # the base records its capital and debt paths and every perturbed copy is held on them
    kp = hold ? Any[] : nothing
    dp = hold_debt ? Vector{Float64}[] : nothing
    # the copies of one measurement warn of their drift once between them
    tok = Ref(false)
    b = dyns[1]
    # a probe displaces the base's opening stocks, so it compounds and rides no scale index
    ref = spend ? Vector{Float64}[] : nothing
    # an unsolved base builds its rows and evaluator once, not again in every copy
    _keep_path!(jump_model(mm.m))
    _ready!(mm)
    cs = map(dyns, _row_copies(mm, mm, length(dyns))) do dy, cm
        # and a rate probe spends the stocks' departure from the base's, wherever those move
        c = _start_run(cm, _with(dy; debt0 = b.debt0, nfa0 = b.nfa0);
                       capital_path = kp, debt_path = dp, assets, role = :copy, report = tok,
                       nfa_ref = ref, limits, measured)
        c.debt .+= [_perreg(dy.debt0, i) - _perreg(b.debt0, i) for i in eachindex(c.debt)]
        c.nfa .+= [_perreg(dy.nfa0, i) - _perreg(b.nfa0, i) for i in eachindex(c.nfa)]
        c
    end
    noise && _displace_starts!(cs[end].M)
    return cs
end

"Displace every solver start by the probes' relative step, alternating in sign."
function _displace_starts!(M)
    s = sqrt(PATH_DEFAULT_TOLERANCE)
    for (i, x) in enumerate(all_variables(jump_model(M)))
        v = start_value(x)
        v === nothing || set_start_value(x, v * (1 + (isodd(i) ? s : -s)))
    end
    return
end

"Solve period `t` on every copy, the base first, so a held path is read once recorded."
function _step!(cs, t, what, fix)
    for c in cs
        _period!(c, t) || stop_run("$what is measured on copies of the model, and one of them \
            solved only $(t - 1) periods; $fix")
    end
    return
end

"Each copy's `read` of its regional frame so far, less the base's."
function _diffs(cs, read)
    ys = [read(c.reg) for c in cs]
    return reduce(hcat, [y .- ys[1] for y in ys[2:end]])
end

"Response of `read` to each `perturb(dyn, j)` over `k`, less its base; the base's last indices."
function _response(mm, dyn, k, perturb, read, what, fix)
    cs = _copies(mm, [dyn; [perturb(dyn, j) for j in 1:k]]; spend = true)
    foreach(t -> _step!(cs, t, what, fix), 1:dyn.n_periods)
    return _diffs(cs, read), copy(cs[1].xsc)
end

"Responses to `perturb(dyn, j, x)` at the steps x = √tol·s_j and 2x, the steps, the indices."
function _two_step(mm, dyn, s, perturb, read, what, fix)
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* s
    k = length(s)
    D, xsc = _response(mm, dyn, 2k, (dy, j) -> j <= k ? perturb(dy, j, h[j]) :
                                                    perturb(dy, j - k, 2 * h[j - k]), read, what,
                       fix)
    return D[:, 1:k], D[:, (k + 1):(2k)], h, xsc
end

"Distributed-lag coefficients R of Y_m = Σ_{j<=m} R_j U_{m-j}, with U_0 invertible."
function _deconvolve(Y, U)
    iu = inv(U[1])
    R = typeof(Y[1])[]
    for m in eachindex(Y)
        push!(R, (Y[m] .- sum((R[j] * U[m - j + 1] for j in 1:(m - 1)); init = zero(Y[m]))) * iu)
    end
    return R
end

"Each lag's error: the gap between the two steps and 5/2 of the noise a copy carries into it."
_lag_errors(A, B, C) = [opnorm(a .- b) + 5 / 2 * opnorm(c .- a) for (a, b, c) in zip(A, B, C)]

"A root's error from the same reading at twice the probe size and from displaced starts."
_root_error(r, r2, rn) = abs(r - r2) + 5 / 2 * abs(rn - r)

"Lag order and the kept lags' errors once two successive lags from 1 on lie within error."
function _settled(A, A2, e, t, T)
    # or the reading with the curvature cancelled
    w = [opnorm(a) <= x || opnorm(2a .- b) <= x for (a, b, x) in zip(A, A2, e)]
    n = length(A)
    # a lag crossing zero lies within its error alone; past the horizon no lag applies
    k = findfirst(l -> w[l + 1] && (l + 1 < n ? w[l + 2] : t == T), 1:(n - 1))
    k === nothing && t < T && return nothing
    K = something(k, n)
    return K, e[1:K]
end

"Companion matrix of x_t = Σ_k A[k] x_{t-k}."
function _companion(A)
    n, L = size(A[1], 1), length(A)
    C = zeros(n * L, n * L)
    C[1:n, :] = reduce(hcat, A)
    L > 1 && (C[(n + 1):end, 1:(n * (L - 1))] = Matrix{Float64}(I, n * (L - 1), n * (L - 1)))
    return C
end

"Government purchases per agent, the scale of each agent's steer."
_agent_purchases(mm) = mm.opts.public_agents === :regional ?
    public_budgets(mm.d, mm.opts).g : [national_budgets(mm.d).g]

"The steer's inverse own-period return, lagged returns and errors, read with capital held."
function _steer_returns(mm, dyn)
    pub = mm.opts.public_agents === :regional
    g = _agent_purchases(mm)
    n = length(g)
    th = [_perreg(dyn.debt_feedback_speed, i) for i in 1:n]
    dflt = DynOptions()
    kw = _unshocked(dyn)
    merge!(kw, Dict(:debt_interest => 0.0, :debt_feedback => :path,
                    :debt_steer_offset => :none, :report_detail => dflt.report_detail,
                    :sector_accounts => false, :energy_goods => nothing))
    # with the coupon off and no foreign rate there is no interest to place
    all(iszero, dyn.nfa_interest) && (kw[:interest_entry] = dflt.interest_entry)
    nested(d0) = _from_fields(DynOptions, kw; debt0 = pub ? d0 : d0[1])
    # an opening stock of x / θ in agent k's debt steers x in period 2
    put(k, x) = nested([i == k ? x / th[k] : 0.0 for i in 1:n])
    what, fix = "the debt steer's return", "set debt_steer_offset = :none"
    T = dyn.n_periods
    R = length(mm.d.regions)
    stocks(rg) = pub ? rg.debt : rg.debt[1:R:end]
    # each period's speed on the stock as the copies steer it, over the index on the ratio basis
    ths = Vector{Float64}[]
    function lags(D)
        Dt(t) = D[((t - 1) * n + 1):(t * n), :]
        # each period's increment on the steers θ∘D of the periods before it
        return _deconvolve([Dt(m + 2) .- Dt(m + 1) for m in 0:(size(D, 1) ÷ n - 2)],
                           [ths[m + 2] .* Dt(m + 1) for m in 0:(size(D, 1) ÷ n - 2)])
    end
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* g
    # capital is held on the unperturbed path, so its own mode is no part of the return
    cs = _copies(mm, [nested(zeros(n)); [put(k, h[k]) for k in 1:n];
                      [put(k, 2 * h[k]) for k in 1:n]; nested(zeros(n))];
                 hold = dyn.capital_accum || mm.opts.return_investment === :replacement,
                 noise = true,
                 assets = dyn.measurement_hold === :assets)
    local Rs, e
    for t in 1:T
        _step!(cs, t, what, fix)
        c = cs[1]
        push!(ths, [_basis_speed(c.dyn, th[i], _debt_carry(c.dyn, i), c.asc(i) / c.ascp(i))
                    for i in 1:n])
        t >= 2 || continue
        D = _diffs(cs, stocks)
        A, A2, An = lags(D[:, 1:n]), lags(D[:, (n + 1):(2n)]), lags(D[:, 1:n] .+ D[:, end])
        # the unperturbed copy from displaced starts departs by the solver's noise alone
        st = _settled(A, A2, _lag_errors(A, A2, An), t, T)
        st === nothing && continue
        Rs, e = A[1:st[1]], st[2]
        break
    end
    # the increment falls by the steer less its own-period return, so -R_0 is I less that return
    minimum(svdvals(-Rs[1])) > e[1] || refuse("the debt steer's measured return leaves its \
        inverse within the measurement's error of singular, so no step meets the target; set \
        debt_steer_offset = :none")
    q = inv(-Rs[1])
    rho = length(Rs) > 1 ? maximum(abs, eigvals(_companion([q * x for x in Rs[2:end]]))) : 0.0
    length(Rs) > 1 && rho + opnorm(q) * maximum(e) >= 1 && refuse("the debt steer's measured \
        lagged returns compound the steers that offset them; set debt_steer_offset = :none")
    return (; q, err = e, lags = Rs[2:end])
end

"Each agent's gap tolerance, the measured return's error at the probe size."
steer_tolerance(mm, s) = s.err[1] * sqrt(PATH_DEFAULT_TOLERANCE) .* _agent_purchases(mm)

"Each value-allocated national activity's benchmark purchases per block region."
_block_volumes(d, opts) =
    [(sym, vec(sum(national_cells(v), dims = 1)) .+
           (has_external(opts) ? national_imports(m) : 0.0))
     for (sym, v, m) in ((:GA, d.gov_r, d.m_g0), (:IA, d.inv_r, d.m_i0),
                         (:NVA, d.invnt_r, d.m_n0))
     if sym !== :NVA || national_budgets(d).n != 0]

"Refuse a non-default `block_shares` where no national activity buys through two blocks."
function _check_blocks(opts, dyn, d)
    check_option(dyn.block_shares, :block_shares)
    dyn.block_shares === DynOptions().block_shares && return
    (opts.public_agents === :regional || opts.national_allocation !== :value) &&
        refuse("block_shares reindexes the blocks of national_allocation = :value under \
            national public agents, which this model does not build; drop block_shares")
    all(count(>(0), q) <= 1 for (_, q) in _block_volumes(d, opts)) &&
        refuse("block_shares = :lagged reindexes across the blocks of a national activity, \
            and this table gives each a single block; drop block_shares")
    return
end

"Per-region spending out of the foreign stock: measured, the import-share rate, or given."
function nfa_feedback_speeds(mm::MacroModel, dyn)
    mu = dyn.nfa_feedback_speed
    if mu isa Symbol
        check_option(mu, :nfa_feedback_speed)
        mu === :measured || return _import_share_speeds(mm, dyn)
        single = zero_sum(mm.d, mm.opts) && length(mm.d.regions) < 2
        (single || dyn.nfa_rate_map !== :own) && return _measured_speeds(mm, dyn)
        m = _nfa_lags(mm, dyn)
        v = _measured_speeds(mm, dyn, m)
        return m.settled ? v :
               first(_rate_on_path(mm, dyn, v, _rate_fit(mm, dyn, m, v), m.companion))
    end
    v = _region_vec(mu, length(mm.d.regions))
    all(>=(0), v) || refuse("nfa_feedback_speed must be non-negative")
    return v
end

"Rates setting the stock's root at the steer's were imported consumption the only leak."
function _import_share_speeds(mm::MacroModel, dyn)
    d, opts = mm.d, mm.opts
    R = length(d.regions)
    keep = has_external(opts)
    mc = keep ? d.m_c0 : zeros(R)
    m = [(sum(d.cons0[i, ri] for i in eachindex(d.region_of) if d.region_of[i] != ri;
              init = 0.0) + mc[ri]) / (sum(d.cons0[:, ri]) + mc[ri]) for ri in 1:R]
    dry = d.regions[m .<= 0]
    isempty(dry) || refuse("nfa_feedback_speed = :import_share closes the foreign stock through \
        imported consumption, and $(join(dry, ", ")) imports none; set the rate")
    th = nfa_target_speed_of(opts, dyn, R)
    # the saving rate assumed: the calibrated propensity, else the rule's rate on all spending
    s = opts.household === :propensity ? mm.hh.sb :
        d.sav_rate_r .- (1 .- d.sav_rate_r) .* (cons_spend_factor.(Ref(d), 1:R) .- 1)
    return [(r = _perreg(dyn.nfa_interest, ri);
             (th[ri] - r + r * (1 - m[ri] * (1 - s[ri]))) / m[ri]) for ri in 1:R]
end

"The foreign-stock probes' settings, directions, base run, perturbed runs and steps."
function _nfa_probes(mm::MacroModel, dyn; n_periods = dyn.n_periods)
    d, opts = mm.d, mm.opts
    R = length(d.regions)
    zs = zero_sum(d, opts)
    dflt = DynOptions()
    fb = debt_feedback_of(opts, dyn)
    kw = _unshocked(dyn)
    merge!(kw, Dict(:n_periods => n_periods, :report_detail => dflt.report_detail,
                    :sector_accounts => false, :energy_goods => nothing,
                    :nfa_feedback => :consumption, :nfa_rate_weights => dflt.nfa_rate_weights,
                    :nfa_rate_map => dflt.nfa_rate_map, :nfa_target_speed => dflt.nfa_target_speed,
                    :debt_feedback => fb, :debt0 => 0.0))
    # at given rates the copies' foreign stocks read no basis; their debt rules keep the run's
    fb === :path || dyn.debt_target !== nothing || (kw[:stock_root_basis] = :level)
    # the steer acts alike in every probe, and unsteered nothing reads its speed
    fb === :path ? (kw[:debt_steer_offset] = :none) :
                   (kw[:debt_feedback_speed] = dflt.debt_feedback_speed)
    nested(x0, mu) = _from_fields(DynOptions, kw; nfa0 = x0, nfa_feedback_speed = mu)
    # a probe direction per region, summing to zero where the stocks do, the last then -V[1]
    V = [(v = zeros(R); v[j] = 1.0; zs && (v[j < R ? R : 1] = -1.0); v) for j in 1:R]
    n = zs ? R - 1 : R
    # n directions unspent, then each region's direction with that region spending at a unit rate
    put(j, x) = j <= n ? nested(x .* V[j], zeros(R)) :
                         nested(x .* V[j - n], Float64.((1:R) .== j - n))
    return (; R, n, zs, B = reduce(hcat, V[1:n]), base = nested(zeros(R), zeros(R)), put,
            s = d.bhi_r[[1:n; 1:R]])
end

"Impact map of the foreign stocks, its response per unit rate and their error, on copies of mm."
function _nfa_maps(mm::MacroModel, dyn)
    (; R, n, zs, B, base, put, s) = _nfa_probes(mm, dyn; n_periods = 2)
    stock(rg) = rg.nfa[rg.period .== 2]
    D1, D2, h, xsc = _two_step(mm, base, s, (_, j, x) -> put(j, x), stock,
                               "the foreign-stock spending rate", "give the rates")
    (A0, J), (B0, K) = map(((D1, h), (D2, 2 .* h))) do (D, x)
        a = D[:, 1:n] ./ permutedims(x[1:n])
        a0 = zs ? [a -a[:, 1]] : a
        (a0, D[:, (n + 1):end] ./ permutedims(x[(n + 1):end]) .- a0)
    end
    impact(mu) = A0[1:n, 1:n] .+ (J * Diagonal(mu) * B)[1:n, :]
    err = max(opnorm(A0 - B0), opnorm(J - K))
    dyn.stock_root_basis === :ratio || return (; J, impact, err, nB = opnorm(B))
    # over the index: the period-one stock on an index of one, period two's over its own
    x2 = xsc[1:n]
    return (; J, impact = mu -> Diagonal(1 ./ x2) * impact(mu), err = err / minimum(x2),
            nB = opnorm(B))
end

"Root moduli of the series `ys`, largest first: a matrix pencil on their Hankel rows."
function _pencil_roots(ys)
    L = minimum(length, ys) ÷ 2
    F = svd(reduce(vcat, [permutedims(y[i:(i + L)]) for y in ys for i in 1:(length(y) - L)]))
    # modes past a ten-thousandth of the largest, the solver's noise below; at most L rows fix
    V = F.V[:, 1:min(L, count(>(1e-4 * F.S[1]), F.S))]
    return sort(abs.(eigvals(pinv(V[1:L, :]) * V[2:(L + 1), :])); rev = true)
end

"Root of the live keynesian pools' loop, saving to investment to income, measured on copies."
function _pool_root(mm::MacroModel, dyn; measured = nothing)
    # at the benchmark, or the paths a marked baseline departs from; a growth cap would read as root
    dy = _from_fields(DynOptions, _unshocked(dyn); n_periods = POOL_ROOT_PERIODS + 1,
                      investment_scale_growth_cap = nothing)
    # the copies steer and spend as the run does, on its own measurement, taken once
    meas = _steer_measured(mm.opts, dy) || _nfa_measured(mm.opts, dy)
    mt = !meas ? nothing : measured === nothing ? _measurements(mm, dyn) : measured
    mt === nothing || (mt = (; mt.nfa, fit = get(mt, :fit, nothing), mt.steer))
    # with no fit to read it again on, the copies hold the run's rate, as the run does
    mt !== nothing && mt.nfa !== nothing && mt.fit === nothing &&
        (dy = _with(dy; nfa_rate_update = :benchmark))
    live = findall(_copies(mm, [dy]; measured = mt)[1].pool_live)
    isempty(live) && return nothing
    # a smaller probe stays linear for longer, unless the paths themselves leave the reading
    m = nothing
    for z in exp10.(0:-1:-5)
        m = _pool_reading(mm, dy, live, z * sqrt(PATH_DEFAULT_TOLERANCE), mt)
        isnan(m.root) && !m.paths || return m
    end
    return m
end

"The loop's root on copies probed at h, read over the periods its response stays linear."
function _pool_reading(mm, dy, live, h, measured = nothing)
    P = length(live)
    # the base, each pool's probe at two sizes, and the base from displaced starts
    cs = [_copies(mm, [dy]; limits = true, measured);
          _copies(mm, fill(dy, 2P + 1); noise = true, limits = true, measured)]
    _step!(cs, 1, "the keynesian pool's root", "set investment_closure = :fixed or :returns")
    S0 = [cs[1].pool_savings(p) for p in live]
    for (j, p) in enumerate(live), (k, m) in ((1 + j, 1.0), (1 + P + j, 2.0))
        c = cs[k]
        # the pool's largest saver takes the probe on its period-one saving
        mem = [ri for ri in 1:c.R if c.pool_of(ri) == p && (c.inv_regional || c.member[ri])]
        r = c.Rg[mem[argmax([c.sav_r[c.Rg[ri]] for ri in mem])]]
        c.sav_r[r] += m * h * S0[j]
    end
    X = [zeros(P, 0) for _ in cs]
    why, paths = "", false
    # the limits on the pool's members set the loop's slope: read from where they last change
    from, lim = 2, String[]
    # each regime's last stretch long enough to read, should a later one of it end too soon
    kept = Dict{Vector{String},Any}()
    for t in 2:(POOL_ROOT_PERIODS + 1)
        why, paths = _pool_unread(cs, t, live)
        isempty(why) || break
        ls = [_pool_limits(c, live) for c in cs]
        # a probe across a limit the base is not, the displaced copy no probe: read neither
        split = any(!=(ls[1]), ls[2:(end - 1)])
        if split || ls[1] != lim
            size(X[1], 2) > 4P && (kept[lim] = (X, from))
            X, from = [zeros(P, 0) for _ in cs], t + split
        end
        lim = ls[1]
        split && continue
        y = [c.inv_scale[live] for c in cs]
        d1, d2 = (reduce(hcat, [y[o + j] .- y[1] for j in 1:P]) for o in (1, 1 + P))
        # past a twentieth, or the sizes parting by a twentieth clear of the noise: not linear
        dv = maximum(abs, d2)
        why = dv > 0.05 ? "a probe departs past a twentieth" :
              dv > 100 * maximum(abs, y[end] .- y[1]) &&
              maximum(abs, d2 .- 2 .* d1) > 0.05 * dv ?
              "the probe's two sizes part by a twentieth" : ""
        isempty(why) || break
        X = [[x v] for (x, v) in zip(X, y)]
    end
    size(X[1], 2) > 4P || ((X, from) = get(kept, lim, (X, from)))
    n = size(X[1], 2)
    limits = [replace(l, r"^(.+)=(\w+)$" => s"the \2 \1") for l in lim]
    out(root, err; reading = root, drift = false, cut = paths) =
        (; root, err, n, h, why, paths = cut, from, limits, reading, drift)
    # two modes a pool, its saving and its scale, each read on two periods, and one to spare
    n > 4P || return out(NaN, NaN)
    ys(o, z, n) = [(X[o + j][i, 1:n] .- X[1][i, 1:n]) ./ (z * h) for j in 1:P for i in 1:P]
    rt(y) = first(_pencil_roots(y))
    x = rt(ys(1, 1.0, n))
    nz = [y .+ (X[end][i, 1:n] .- X[1][i, 1:n]) ./ h
          for (k, y) in enumerate(ys(1, 1.0, n)) for i in (mod1(k, P),)]
    # the reading's error: the probe's size, the solver's noise, and two thirds of the horizon
    e1, e2 = _root_error(x, rt(ys(1 + P, 2.0, n)), rt(nz)), abs(x - rt(ys(1, 1.0,
                                                                        max(2n ÷ 3, 4P))))
    e1 + e2 <= 0.05 * max(x, 1) && return out(x, e1 + e2)
    # past a twentieth: a slope the paths move as they go, or a probe too large or too small
    return out(NaN, e1 + e2; reading = x, drift = true, cut = e2 >= e1)
end

"Limits copy c met last period on the pools `live` and their members, as kind:name=side."
function _pool_limits(c, live)
    mem = Set(string(c.Rg[ri]) for ri in 1:c.R
              if c.pool_of(ri) in live && (c.inv_regional || c.member[ri]))
    pools = Set(string.(live))
    function bears(n)
        m = match(r"^\w+:(\w+)(?:\[(.*)\])?$", n)
        (m === nothing || m[2] === nothing) && return true
        ks = split(m[2], ",")
        return any(in(mem), ks) || startswith(m[1], "investment") && any(in(pools), ks)
    end
    on = sort!([string(n, "=", s) for (n, s) in c.kinks if bears(n)])
    empty!(c.kinks)
    return on
end

"Why period t ends the loop's linear reading, or empty, and whether the base run ends it."
function _pool_unread(cs, t, live)
    # a copy's failure is the reading's result, told in its message, not the caller's log
    ok = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        [_period!(c, t) for c in cs]
    end
    all(ok) || return "a copy fails to solve", !ok[1]
    # a floored target or scale cuts the loop, whose departures then decay at the adjustment
    cut(c) = any(p -> c.savings_ema[p] <= 0 || c.inv_scale[p] <= 0, live)
    any(cut, cs) && return "a pool's investment target floors at zero", cut(cs[1])
    return "", false
end

const _POOL_ROOT_HELD = :jlmacro_pool_root_held

"Call f with the pool's root not measured by the runs within: its caller checks what it hands on."
_pool_root_held(f) = task_local_storage(f, _POOL_ROOT_HELD, true)

"The check of `_pool_check` on run dc, unless its caller holds it."
function _check_pool_root(dc)
    check_option(dc.dyn.unstable_pool, :unstable_pool)
    get(task_local_storage(), _POOL_ROOT_HELD, false) && return
    m = dc isa _Carrier ? get(getfield(dc, :vals), :measured, nothing) : get(dc, :measured, nothing)
    return _pool_check(dc.mm, dc.dyn; measured = m)
end

"Refuse a rule household's keynesian pool whose loop's root is one or more, or warn of it."
function _pool_check(mm::MacroModel, dyn; measured = nothing)
    check_option(dyn.unstable_pool, :unstable_pool)
    (mm.opts.household === :rule && dyn.investment_closure === :keynesian &&
     dyn.n_periods >= 3) || return
    m = _pool_root(mm, dyn; measured)
    m === nothing && return
    rule = "household = :rule saves all of a change in the period's income, so the keynesian \
        pool's saving sets next period's investment, " * "whose income it saves again: the \
        loop's root"
    at = "copies of the model at the benchmark or the marked baseline the run departs from"
    # the regime read: the periods since the limits on the pool's members last changed
    lims = isempty(m.limits) ? "no limit on the pool's members" : join(m.limits, ", ", " and ")
    rd = m.from > 2 ? " read from period $(m.from) under $lims" : ""
    probe = "at a probe of $(round(m.h; sigdigits = 2)) of the pool's saving"
    if isnan(m.root)
        miss = rule * " is not measured: on " * at * ", " * (!m.drift ?
            "$(m.why) after $(m.n) periods$rd $probe, too few to read its modes" :
            "its reading on $(m.n) periods$rd $probe is $(round(m.reading; sigdigits = 4)) \
            within $(round(m.err; sigdigits = 2)), past a twentieth of it: " *
            (m.paths ? "the paths move the loop's slope as they go" :
             "the probe's size and the solver's noise leave it open"))
        dyn.unstable_pool === :warn && (@warn miss * "; unstable_pool = :warn runs it \
            unchecked"; return)
        refuse(miss * "; set investment_closure = :fixed or :returns, household = \
            :propensity, or unstable_pool = :warn to run it unchecked")
    end
    m.root + m.err < 1 && return
    root, err = round(m.root; sigdigits = 4), round(m.err; sigdigits = 2)
    loop = rule * ", measured on " * at * ", is $root within $err$rd, not below one, so a \
        departure grows by it each period"
    if dyn.unstable_pool === :warn
        # the periods a departure of one per cent takes to reach two
        k = m.root > 1 ? "in $(round(log(2) / log(m.root); sigdigits = 3)) periods" :
            "at a rate its error leaves open"
        @warn loop * "; a 1% departure doubles $k, and unstable_pool = :warn runs it"
        return
    end
    refuse(loop * "; the root is under one only where the pool's benchmark saving exceeds \
        the share " * "of an investment change its members' income keeps; set \
        investment_closure = :fixed or :returns, " * "household = :propensity, or \
        unstable_pool = :warn to run it")
end

"Lagged maps of the foreign stocks, unspent and per unit rate, with capital and debt held."
function _nfa_lags(mm::MacroModel, dyn)
    (; R, n, B, base, put, s) = _nfa_probes(mm, dyn)
    k = n + R
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* s
    stocks(rg) = vec(reshape(rg.nfa, R, :)[1:n, :])
    function lags(D, x)
        Y(c) = reshape(D[:, c] ./ x[c], n, :)
        M = _own_lags(D, x, n)
        # what the unspent lags leave of a spending path, on region j's lagged stock
        G = map(1:R) do j
            y = Y(n + j)
            u = [dot(B[j, :], y[:, t]) for t in axes(y, 2)]
            _deconvolve([reshape(y[:, t + 1] .- sum(M[i] * y[:, t + 1 - i] for i in 1:t), :, 1)
                         for t in 1:(length(u) - 1)], [fill(u[t], 1, 1) for t in 1:(length(u) - 1)])
        end
        return [hcat(M[l], reduce(hcat, (G[j][l] for j in 1:R))) for l in eachindex(M)]
    end
    comp(L) = mu -> _companion([a[:, 1:n] .+ a[:, (n + 1):end] * Diagonal(mu) * B for a in L])
    # the unperturbed copy from displaced starts departs by the solver's noise alone
    cs = _copies(mm, [base; [put(j, h[j]) for j in 1:k]; [put(j, 2 * h[j]) for j in 1:k]; base];
                 hold = dyn.capital_accum || mm.opts.return_investment === :replacement,
                 hold_debt = true, noise = true, spend = true,
                 assets = dyn.measurement_hold === :assets)
    T = dyn.n_periods
    for t in 1:T
        _step!(cs, t, "the foreign-stock spending rate", "give the rates")
        t >= 2 || continue
        D = _diffs(cs, stocks)
        A, A2, An = lags(D[:, 1:k], h), lags(D[:, (k + 1):(2k)], 2 .* h),
                    lags(D[:, 1:k] .+ D[:, end], h)
        st = _settled(A, A2, _lag_errors(A, A2, An), t, T)
        st === nothing && continue
        K, e = st
        # lags to the horizon read a changing response on moving paths, a short horizon on still
        moving = dyn.baseline_paths !== nothing || dyn.measurement_paths === :policies
        # over the index the target is the ratio's root, which the path's roots read
        settled = dyn.stock_root_basis === :level && (K < T - 1 || !moving)
        return (; J = B * A[1][:, (n + 1):end], companion = comp(A[1:K]),
                companion2 = comp(A2[1:K]), companionn = comp(An[1:K]), err = maximum(e),
                order = K, settled)
    end
end

"Smallest scale on [0, kmax] at which `root` reaches `target`, scanned at spacing err / L."
function _first_scale(root, rerr, target, kmax, L, err; none = nothing)
    err > 0 || refuse("the foreign-stock maps at both probe sizes agree exactly, which leaves no \
        error to space the scan of rates by; give the rates, or set nfa_feedback = :none")
    L > 0 || refuse("spending at any rate leaves the foreign stocks' map unchanged, so no rate \
        moves its root; give the rates, or set nfa_feedback = :none")
    # neighbouring points' maps differ by no more than the measurement's error
    ks = range(0.0, kmax; length = ceil(Int, kmax * L / err) + 1)
    # the lowest root of the first stretch at or below the target, else of the whole scan
    i, j, vj = nothing, 1, Inf
    for (m, k) in enumerate(ks)
        v = root(k)
        i === nothing || v <= target || break
        i === nothing && v <= target && ((i, vj) = (m, Inf))
        v < vj && ((j, vj) = (m, v))
    end
    abs(vj - target) > rerr(ks[j]) || refuse("the lowest root the scan of rates reaches lies \
        within its measurement error of $target, so whether the target is reached is \
        undecided; give the rates, or set nfa_feedback = :none")
    i === nothing && none !== nothing && refuse(none)
    i === nothing && refuse("no rate up to the whole stock in a period brings the foreign \
        stocks' root to $target; give the rates, or set nfa_feedback = :none")
    lo, hi = ks[i - 1], ks[i]
    while (mid = (lo + hi) / 2) != lo && mid != hi
        root(mid) > target ? (lo = mid) : (hi = mid)
    end
    return hi
end

"Rates at which the foreign stocks' own recursion, or impact map, has its root at its target."
function _measured_speeds(mm::MacroModel, dyn, m = nothing)
    d, opts = mm.d, mm.opts
    R = length(d.regions)
    # a single region's stock is identically zero where the stocks sum to zero
    zero_sum(d, opts) && R < 2 && return zeros(R)
    imp = dyn.nfa_rate_map === :impact
    m === nothing && (m = imp ? _nfa_maps(mm, dyn) : _nfa_lags(mm, dyn))
    (; J, err) = m
    map1 = imp ? m.impact : m.companion
    target = 1 + _perreg(dyn.nfa_interest, 1) - nfa_target_speed_of(opts, dyn, R)[1]
    w = dyn.nfa_rate_weights === :uniform ? ones(R) : [o > err ? 1 / o : 0.0 for o in -diag(J)]
    any(>(0), w) || refuse("no region's spending lowers its own foreign stock by more than the \
        measurement's error, so nfa_rate_weights = :own_response weighs nothing; set \
        nfa_rate_weights = :uniform")
    dead = mm.d.regions[iszero.(w)]
    isempty(dead) || @warn "nfa_rate_weights = :own_response leaves $(join(dead, ", ")) \
        unsteered: spending there lowers its own foreign stock by no more than the measurement's \
        error; set nfa_rate_weights = :uniform to steer it" maxlog = 1
    rootof(c, k) = maximum(abs, eigvals(c(k .* w)))
    root(k) = rootof(map1, k)
    # Bauer-Fike on the impact map; on the lags, the lags' error carried to the root
    rerr(k) = imp ? cond(eigen(map1(k .* w)).vectors) * err * (1 + k * maximum(w) * m.nB) :
                    _root_error(root(k), rootof(m.companion2, k), rootof(m.companionn, k))
    abs(root(0.0) - target) > rerr(0.0) || refuse("the foreign stocks' unsteered root lies \
        within its measurement error of $target, so whether any spending is needed is \
        undecided; give the rates, or set nfa_feedback = :none")
    root(0.0) < target && return zeros(R)
    L = opnorm(map1(w) .- map1(zeros(R)))
    # under the peg the household's part of the lever offsets what it spends; the investor's steers
    lsh, ext = lever_shares(d, opts), opts.external
    part = regional_fsav(opts) && ext.target === :none && ext.balance === :fixed_savings &&
           any(x -> 0 < x < 1, lsh)
    none = part ? "under external incidence = $(repr(ext.incidence)) only the investor's part of \
        the lever steers, the household's offsetting its spending: no rate up to the whole stock \
        in a period brings the root to $target; give the rates" : nothing
    return _first_scale(root, rerr, target, 1 / maximum(w), L, err; none) .* w
end

"The measured foreign rate, its fit for reading it again, and the steer return, where measured."
function _measurements(mm::MacroModel, dyn; maps = nothing)
    meas = _nfa_measured(mm.opts, dyn)
    single = zero_sum(mm.d, mm.opts) && length(mm.d.regions) < 2
    own = dyn.nfa_rate_map === :own
    meas && !single && maps === nothing && (maps = own ? _nfa_lags(mm, dyn) : _nfa_maps(mm, dyn))
    nfa = meas ? _measured_speeds(mm, dyn, maps) : nothing
    # read whatever the update, so a cached measurement serves either form
    fit = meas && !single && own ? _rate_fit(mm, dyn, maps, nfa) : nothing
    # unsettled, the rate is set on the realised path's roots and states their spread
    fit === nothing || maps.settled ||
        ((nfa, fit) = _rate_on_path(mm, dyn, nfa, fit, maps.companion))
    # the steer's runs spend the foreign stock at the measured rate
    dflt = DynOptions()
    sdyn = nfa === nothing ? dyn :
           _with(dyn; nfa_feedback_speed = nfa, nfa_rate_weights = dflt.nfa_rate_weights,
                 nfa_rate_map = dflt.nfa_rate_map, nfa_target_speed = dflt.nfa_target_speed,
                 nfa_rate_update = dflt.nfa_rate_update)
    return (; nfa, fit, steer = _steer_measured(mm.opts, dyn) ? _steer_returns(mm, sdyn) : nothing)
end

"What a run of `dyn` on mm measures, for `run_dynamics`' `measured`; nothing if it measures none."
function measurements(mm::MacroModel, dyn::DynOptions)
    _check_options(mm.opts, dyn, mm.d)
    _steer_measured(mm.opts, dyn) || _nfa_measured(mm.opts, dyn) || return nothing
    return _measurements(mm, dyn)
end

"What a finished run's readings decided each period, the foreign rate and steer steps, to replay."
function run_record(res, m)
    st = res.status
    rate, steered = hasproperty(st, :nfa_rate), hasproperty(st, :steer_shift)
    rate || steered || refuse("run_record records the foreign rate a run reads again and the \
        steps of its debt steer, and this run does neither; record a run under nfa_rate_update \
        = :regime or :state, or one that steers its debt")
    rate && (m === nothing || get(m, :fit, nothing) === nothing) && refuse("run_record carries \
        the readings' scale on the measured rate's weights, and the measurement given has no \
        fit; give the run's own from measurements(mm, dyn)")
    w = rate ? m.fit.w ./ maximum(m.fit.w) : nothing
    n = steered ? maximum(length, st.steer_shift) : 0
    return (; nfa = rate ? reduce(hcat, [k .* w for k in st.nfa_rate]) : nothing,
            steer = steered ? reduce(hcat, [isempty(x) ? zeros(n) : x for x in st.steer_shift]) :
                    nothing,
            nfa_root = rate && haskey(res, :bounds) ? _nfa_roots(res.bounds) : nothing)
end

"Each period's root of the rate before its clamp, as a run's bounds note it, or nothing."
_nfa_roots(b) = (x = metadata(b, "nfa_root", nothing); x === nothing ? nothing : copy(x))

"The record a run replays, refused where it does not fit the run's agents, regions and periods."
function _replay_of(dc, m)
    rec = get(m, :record, nothing)
    rec === nothing && return nothing
    (; R, dyn, mm, nagent) = dc
    T = dyn.n_periods
    fit(x, n, what, who) = size(x) == (n, T) || refuse("the record replays $what for \
        $(size(x, 1)) $who over $(size(x, 2)) periods, and this run has $n $who over $T; record \
        it with run_record from a run of this model and horizon")
    if rec.nfa !== nothing
        _nfa_measured(mm.opts, dyn) || refuse("the record replays the measured foreign rate, \
            and this run measures none; record a run that measures it")
        fit(rec.nfa, R, "the foreign rate", "regions")
        rt = get(rec, :nfa_root, nothing)
        rt === nothing || fit(reshape(rt, 1, :), 1, "the foreign rate's root", "series")
        # the record decides each period's rate, so nothing is read again
        dc.nfa_update[] = false
    end
    if rec.steer !== nothing
        dc.steer_q[] === nothing && refuse("the record replays the debt steer's steps, and this \
            run steers on no measured return; record a run that steers its debt")
        fit(rec.steer, nagent, "the debt steer's steps", "agents")
    end
    return rec
end

"Set the measured rate, its fit and the steer return; the rate read again needs a falling fit."
function _measure!(dc, measured)
    (; mm, dyn, nfamu, steer_q, steer_lags, steer_tol, nfa_fit, nfa_update) = dc
    up = nfa_rate_update_of(dyn)
    m = measured === nothing ? _measurements(mm, dyn) : measured
    _extend!(dc, (; measured = m))
    m.nfa === nothing || (nfamu .= m.nfa)
    haskey(m, :fit) && (nfa_fit[] = m.fit)
    f = nfa_fit[]
    nfa_update[] && f === nothing && refuse("nfa_rate_update = :$up reads the foreign \
        rate again on the measurement's fit, and the measurement given carries none; give one \
        from measurements(mm, dyn), or set nfa_rate_update = :benchmark")
    nfa_update[] && !(f.slope < 0) && refuse("nfa_rate_update = :$up steps \
        the foreign rate towards the target root along the root's slope in the rate, and the \
        root does not fall in the scale at the period-one rate; set nfa_rate_update = :benchmark")
    m.steer === nothing && return m
    steer_q[] = m.steer.q
    steer_lags[] = hasproperty(m.steer, :lags) ? collect(Matrix{Float64}, m.steer.lags) : []
    steer_tol .= steer_tolerance(mm, m.steer)
    return m
end

"The options of a steered run's unsteered twin; it follows the run's rate, so reads none itself."
function _twin_dyn(mm, dyn)
    dflt = DynOptions()
    return _with(dyn; debt_steer_offset = :none, measurement_paths = dflt.measurement_paths,
                 sector_accounts = false, energy_goods = nothing,
                 measurement_hold = dflt.measurement_hold,
                 nfa_rate_update = _nfa_measured(mm.opts, dyn) ? :benchmark :
                                   dyn.nfa_rate_update)
end

"The unsteered twin a steered run solves each period, held on the run's own record."
function _twin(dc, tmm)
    (; mm, dyn, nfamu, capital_path, debt_path) = dc
    nfa = _nfa_measured(mm.opts, dyn) ? copy(nfamu) : nothing
    tdyn = _twin_dyn(mm, dyn)
    tw = _start_run(tmm, tdyn; measured = (; nfa, steer = nothing), capital_path,
                    debt_path, assets = dyn.measurement_hold === :assets, role = :twin)
    tw.steer_th .= 0.0
    return tw
end

"Order, error, slope in the scale and target of the own map's root at the measured rates."
function _rate_fit(mm::MacroModel, dyn, m, mu)
    R = length(mm.d.regions)
    k = maximum(mu)
    # a zero rate is stepped up on the common scale of the uniform weights
    w = k > 0 ? mu ./ k : ones(R)
    rootof(c, x) = maximum(abs, eigvals(c(x .* w)))
    r = rootof(m.companion, k)
    rerr = _root_error(r, rootof(m.companion2, k), rootof(m.companionn, k))
    # over the scan's spacing neighbouring maps differ by the measurement's error
    h = m.err / opnorm(m.companion(w) .- m.companion(zeros(R)))
    # one-sided within a spacing of zero, where the central difference reads a negative rate
    slope = k >= h ? (rootof(m.companion, k + h) - rootof(m.companion, k - h)) / (2h) :
            (rootof(m.companion, k + h) - r) / h
    target = 1 + _perreg(dyn.nfa_interest, 1) - nfa_target_speed_of(mm.opts, dyn, R)[1]
    return (; order = m.order, rerr, slope, w, target)
end

"Each period's root of the realised one-step map of the stocks' responses `D` to probes `x`."
function _step_roots(D, x, n)
    Y = [reduce(hcat, [reshape(D[:, c] ./ x[c], n, :)[:, t] for c in 1:n])
         for t in 1:(size(D, 1) ÷ n)]
    for t in 1:(length(Y) - 1)
        cond(Y[t]) < inv(eps()) || refuse("the foreign stocks' responses to the probes are \
            singular at step $t of the reading, so no one-step map, and no root, is read; give \
            the rates, or set nfa_feedback = :none")
    end
    return [maximum(abs, eigvals(Y[t + 1] / Y[t])) for t in 1:(length(Y) - 1)]
end

"Each period's root a time-invariant companion C of n stocks gives a unit probe, as `_step_roots`."
function _fit_roots(C, n, L)
    x = [Matrix{Float64}(I, n, n); zeros(size(C, 1) - n, n)]
    Y = [x[1:n, :]]
    for _ in 1:L
        x = C * x
        push!(Y, x[1:n, :])
    end
    return [maximum(abs, eigvals(Y[t + 1] / Y[t])) for t in 1:L]
end

"Realised roots less the fit's transient `C`, the path's own change; over indices `S` if given."
function _path_roots(D, h, n, C, S = nothing)
    r = _step_roots(S === nothing ? D : _over_index(D, n, S), h, n)
    return r .- _fit_roots(C, n, length(r)) .+ maximum(abs, eigvals(C))
end

"Responses `D` of n stocks per period over each period's indices `S`."
_over_index(D, n, S) = reduce(vcat, [D[(n * (t - 1) + 1):(n * t), :] ./ S[t] for t in eachindex(S)])

"Roots on the measurement's paths at rates mu less the fit's transient, their mean and noise."
function _path_reading(mm, dyn, mu, C)
    (; R, n, base, put, s) = _nfa_probes(mm, dyn)
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* s[1:n]
    at(x) = _with(x; nfa_feedback_speed = mu)
    cs = _copies(mm, [at(base); [at(put(j, h[j])) for j in 1:n];
                      [at(put(j, 2 * h[j])) for j in 1:n]; at(base)];
                 hold = dyn.capital_accum || mm.opts.return_investment === :replacement,
                 hold_debt = true, noise = true, assets = dyn.measurement_hold === :assets)
    # every copy spends its whole stock at mu, as the run does, so the base is the run's own
    S = Vector{Float64}[]
    for t in 1:dyn.n_periods
        _step!(cs, t, "the foreign rate on its path", "give the rates")
        push!(S, cs[1].xsc[1:n])
    end
    S = dyn.stock_root_basis === :ratio ? S : nothing
    D = _diffs(cs, rg -> vec(reshape(rg.nfa, R, :)[1:n, :]))
    r = _path_roots(D[:, 1:n], h, n, C, S)
    avg(x) = sum(x) / length(x)
    rm = avg(r)
    noise = _root_error(rm, avg(_path_roots(D[:, (n + 1):(2n)], 2 .* h, n, C, S)),
                        avg(_path_roots(D[:, 1:n] .+ D[:, end], h, n, C, S)))
    return (; roots = r, mean = rm, noise)
end

"Rates whose realised roots on a path that changes average the target; the error their spread."
function _rate_on_path(mm, dyn, mu, f, comp; cap = NFA_READ_MAX_STEPS)
    w, kmax = f.w, 1 / maximum(f.w)
    k = maximum(mu) / maximum(w)
    a = _path_reading(mm, dyn, k .* w, comp(k .* w))
    # a response that holds has every root within the fit's error; over the index, read the path
    maximum(abs, a.roots .- f.target) <= f.rerr &&
        return mu, dyn.stock_root_basis === :ratio ? merge(f, (; settled = false, comp)) : f
    best, slope, since, steps = (; k, a), f.slope, 0, 0
    # at no spending a mean already below the target has met it, as the measurement's zeros do
    met(b) = abs(b.a.mean - f.target) <= b.a.noise || b.k == 0 && b.a.mean < f.target
    # the secant meets an affine root in 2 steps (Gay 1979, n = 1), so 2 that fail to lower it end
    while !met(best) && since < 2 && steps < cap
        steps += 1
        k1 = clamp(k + (f.target - a.mean) / slope, 0.0, kmax)
        k1 == k && break
        a1 = _path_reading(mm, dyn, k1 .* w, comp(k1 .* w))
        g = (a1.mean - a.mean) / (k1 - k)
        abs(a1.mean - a.mean) > a.noise + a1.noise && g < 0 && (slope = g)
        better = abs(a1.mean - f.target) < abs(best.a.mean - f.target)
        since = better ? 0 : since + 1
        better && (best = (; k = k1, a = a1))
        k, a = k1, a1
    end
    who = join(mm.d.regions[w .== maximum(w)], ", ")
    if met(best)
        best.k == 0 && abs(best.a.mean - f.target) > best.a.noise && @info "the foreign rate on \
            its path is zero, where the stocks' roots average $(best.a.mean), already below the \
            target $(f.target); the target counts as met" maxlog = 1
    elseif steps == cap
        @warn "the foreign rate on its path stopped at its cap of $(_steps(steps)), its roots' \
            mean $(best.a.mean) against the target $(f.target); raise nfa_read_max_steps in the \
            parameters file"
    elseif best.k == kmax
        @warn "the foreign rate on its path reaches its bound, $who spending the whole stock \
            in a period, with the stocks' roots averaging $(best.a.mean) against the target \
            $(f.target); set a slower nfa_target_speed, or give the rates"
    end
    # no rate holds a changing root at the target in every period: the spread is the error
    rerr = maximum(abs, best.a.roots .- f.target) + best.a.noise
    return best.k .* w, merge(f, (; rerr, slope, settled = false, comp))
end

"Distributed lags of the stocks' responses `D` to probes of size `x` on their own past."
function _own_lags(D, x, n)
    Y(c) = reshape(D[:, c] ./ x[c], n, :)
    H = [reduce(hcat, [Y(c)[:, t] for c in 1:n]) for t in 1:(size(D, 1) ÷ n)]
    return _deconvolve(H[2:end], H[1:(end - 1)])
end

# the Function fields `_unshocked` resets under the benchmark paths, less those it keeps
const DRIVER_FIELDS = (:xi, :epsilon, :lref, :delta, :carbon_price_hh, :export_demand,
                       :income_spillover, :mig_inflow, :payroll_tax, :capital_tax, :caps,
                       :carbon_price, :phil, :phik, :phim, :lref_sector, :pwm, :lref_skill,
                       :phils, :phic, :share_weight, :taste, :committed, :committed_shift,
                       :investment_weight, :government_weight, :tariff, :import_duty,
                       :gdef_path, :gdef_share, :cbam_price, :ets_cap, :ets_segment_cap, :ets_free,
                       :return_path,
                       :wint, :pfx, :scale, :scale_pop, :scale_external, :kref,
                       :emission_factor, :emission_factor_gas, :emission_factor_hh,
                       :resource_supply)

"The benchmark's path of every driver, as `as_baseline` marks a run's own."
const BENCHMARK_PATHS = NamedTuple{DRIVER_FIELDS}(Tuple(getfield(DynOptions(), f)
                                                        for f in DRIVER_FIELDS))

"The paths a run departs from, or nothing unmarked or marked on the benchmark's, the same run."
_baseline_of(dyn) = isequal(dyn.baseline_paths, BENCHMARK_PATHS) ? nothing : dyn.baseline_paths

"The base copy's stocks its siblings spend their departure from; else :constant_ratio's opening."
function _nfa_ref!(dc, t)
    (; nfa_ref, nfa, nfa_off, dyn, xscp) = dc
    if nfa_ref === nothing
        dyn.stock_path === :constant_ratio &&
            (nfa_off .= [_perreg(dyn.nfa0, ri) for ri in eachindex(nfa)] .* xscp)
        return
    end
    length(nfa_ref) < t && push!(nfa_ref, copy(nfa))
    nfa_off .= nfa_ref[t]
    return
end

# the drivers period one applies; the others apply from period two, period one at the benchmark
const PERIOD_ONE_DRIVERS = (:payroll_tax, :capital_tax, :carbon_price, :carbon_price_hh, :tariff,
                            :import_duty, :cbam_price)

"The driver values a period applies under a marked run beside its baseline's, NaN where unset."
struct _Departure
    run::Vector{Float64}
    base::Vector{Float64}
end

"Whether a value and its baseline's depart alike in two periods, to rounding: by a factor or a sum."
function _departs_alike(g1, b1, g2, b2)
    (isequal(g1, b1) && isequal(g2, b2) || isequal(g1, g2) && isequal(b1, b2)) && return true
    # a path set on one side only is compared on its own values
    (isnan(b1) || isnan(b2)) && return isnan(b1) && isnan(b2) && _same(g1, g2)
    (isnan(g1) || isnan(g2)) && return isnan(g1) && isnan(g2) && _same(b1, b2)
    b1 != 0 && b2 != 0 && _same(g1 / b1, g2 / b2) && return true
    s = max(abs(g1), abs(b1), abs(g2), abs(b2))
    return isfinite(s) && abs((g1 - b1) - (g2 - b2)) <= DRIFT_STEP_RTOL * s
end

"Whether two periods' drivers form one regime: equal to rounding, or under a mark departing alike."
_regime_same(v::_Departure, w) = w isa _Departure && length(v.run) == length(w.run) &&
    all(_departs_alike.(v.run, v.base, w.run, w.base))
_regime_same(v, w) = w isa AbstractVector && length(v) == length(w) && all(_same.(v, w))

"Per driver and key, the index paths `p` impose on it at t: one off the scale indices' growth."
function _path_index(dc, p, t)
    (; d, mm, Rg, S) = dc
    t > 1 || return (f, x) -> 1.0
    ri, sj = Dict(r => i for (i, r) in enumerate(Rg)), Dict(s => j for (j, s) in enumerate(S))
    sc, L = [Float64(p.scale(r, t)) for r in Rg], [Float64(p.scale_pop(r, t)) for r in Rg]
    # written about one as the frame's means, exactly the value where uniform
    wmean(w, x) = allequal(x) ? first(x) : (s = sum(w); s > 0 ? 1 + sum(w .* (x .- 1)) / s : 1.0)
    natw = d.bhi_r ./ sum(d.bhi_r)
    Sc, Lc = wmean(natw, sc), wmean(natw, L)
    # the skills' part of labour and of productivity, at benchmark labour weights
    sk = mm.opts.skills
    ls = [sk ? wmean(vec(sum(d.l0_skill[sectors_in(d, i), :]; dims = 1)),
                    [Float64(p.lref_skill(r, k, t)) for k in d.skills]) : 1.0
          for (i, r) in enumerate(Rg)]
    ps = [sk ? wmean(d.l0_skill[j, :], [Float64(p.phils(s, k, t)) for k in d.skills]) : 1.0
          for (j, s) in enumerate(S)]
    function at(f, x)
        f === :lref && return L[ri[x[1]]] / ls[ri[x[1]]]
        f === :lref_skill && return ls[ri[x[1]]]
        f === :phil && (j = sj[x[1]]; i = d.region_of[j]; return sc[i] / L[i] / ps[j])
        f === :phils && return ps[sj[x[1]]]
        f === :kref && return sc[ri[x[1]]]
        f === :scale_pop && return Lc
        return f in (:scale, :scale_external) ? Sc : 1.0
    end
    return at
end

"Each driver's value at t under `dyn`, beside its baseline's where marked; `net` over its index."
function _driver_values(dc, dyn, t; net = false)
    (; d, mm, Rg, S, capset) = dc
    o = mm.opts
    base = t == 1 ? _from_fields(DynOptions, _unshocked(dyn)) : dyn
    rg, sec = ((r,) for r in Rg), ((s,) for s in S)
    hcells = o.demand_shifters ? ((S[i], Rg[r]) for (i, r) in mm.dsh.cell) : ()
    on = (; xi = rg, epsilon = rg, lref = rg, delta = rg, carbon_price_hh = rg,
          export_demand = rg, income_spillover = rg, mig_inflow = rg, payroll_tax = rg,
          capital_tax = rg, caps = ((s,) for s in S if s in capset), carbon_price = sec,
          phil = sec, phik = sec, phim = sec, lref_sector = sec, pwm = sec,
          lref_skill = ((r, k) for r in Rg for k in d.skills),
          phils = ((s, k) for s in S for k in d.skills),
          phic = o.cell_productivity ? ((S[i], S[j]) for ((i, j), _) in _phic_pairs(mm)) :
                 ((s, s) for s in S),
          share_weight = o.share_shifters ? ((S[i], S[j]) for (i, j) in mm.shw.cell) : (),
          taste = hcells, committed = o.les ? hcells : (), committed_shift = o.les ? hcells : (),
          investment_weight = _final_keys(mm, :investment),
          government_weight = _final_keys(mm, :government),
          tariff = sort!(collect(keys(o.tariff))),
          import_duty = ((s,) for s in sort!(collect(keys(o.import_duty)))),
          gdef_path = ((a,) for a in (o.public_agents === :regional ? Rg : [""])),
          gdef_share = ((a,) for a in (o.public_agents === :regional ? Rg : [""])),
          cbam_price = ((),), ets_cap = ((),),
          ets_segment_cap = ((g.name,) for g in o.ets_segments),
          ets_free = _free_built(o) ? sec : (), return_path = rg,
          wint = ((r, k) for r in Rg for k in d.skills), pfx = ((),), scale = rg,
          scale_pop = rg, scale_external = ((),), kref = rg, emission_factor = sec,
          emission_factor_gas = ((s, g) for s in S for g in EMISSION_GASES),
          emission_factor_hh = rg,
          resource_supply = (rs = resource_split(d, o)) === nothing ? () :
                            ((S[j],) for j in rs.js))
    v, bv, m = Float64[], Float64[], _baseline_of(dyn)
    unit = (f, x) -> 1.0
    ix = net ? _path_index(dc, base, t) : unit
    bx = net && m !== nothing ? _path_index(dc, m, t) : unit
    val(g, x) = g === nothing ? NaN : Float64(g(x..., t))
    for f in DRIVER_FIELDS
        g = getfield(f in PERIOD_ONE_DRIVERS ? dyn : base, f)
        if m === nothing
            g === nothing || append!(v, (Float64(g(x..., t)) / ix(f, x) for x in on[f]))
        elseif g !== nothing || getfield(m, f) !== nothing
            append!(v, (val(g, x) / ix(f, x) for x in on[f]))
            append!(bv, (val(getfield(m, f), x) / bx(f, x) for x in on[f]))
        end
    end
    return m === nothing ? v : _Departure(v, bv)
end

"Baseline `hb` at u, past the horizon T grown on at its last period's factor where it has one."
function _continued(hb, x, u, T)
    u <= T && return hb(x..., u)
    b1 = hb(x..., T)
    T >= 2 || return b1
    b0 = hb(x..., T - 1)
    g = b1 / b0
    return b0 != 0 && isfinite(g) ? b1 * g^(u - T) : b1
end

"`dyn` with every path held at period t, or where marked the baseline with t's departure held."
function _frozen(dyn, t)
    held(g) = (h = _Fn(g); (a...) -> h(a[1:(end - 1)]..., t))
    m, T = _baseline_of(dyn), dyn.n_periods
    function hold(f)
        g = getfield(dyn, f)
        b = m === nothing || f ∉ DRIVER_FIELDS ? nothing : getfield(m, f)
        b === nothing && return held(g)
        hg, hb = _Fn(g), _Fn(b)
        # by a factor where the baseline is finite and nonzero; past the horizon, at its last growth
        return (a...) -> (x = a[1:(end - 1)]; bu = _continued(hb, x, a[end], T);
                          (gt, bt) = (hg(x..., t), hb(x..., t));
                          isequal(gt, bt) ? bu : !isfinite(bt) ? gt :
                          bt != 0 ? bu * (gt / bt) : bu + gt)
    end
    return _with(dyn; (f => hold(f) for f in (DRIVER_FIELDS..., :ca_path, :ca_share, :debt_target)
                       if getfield(dyn, f) !== nothing)...)
end

"Deep copies of `x` where the complementarity rows of mm's PATH model stay shared."
function _row_copies(x, mm, k)
    d = IdDict{Any,Any}()
    o = backend(jump_model(mm.m))
    c = o isa PATHSolver.Optimizer ? getfield(o, :constraints) : nothing
    v = hasfield(typeof(c), :moi_vectornonlinearfunction) ? c.moi_vectornonlinearfunction : nothing
    # built once, the rows are what a solve and a parameter write only read
    if v isa JuMP.MOI.Utilities.VectorOfConstraints && hasfield(typeof(v), :constraints)
        for (f, _) in values(v.constraints)
            d[f.rows] = f.rows
        end
    end
    return [Base.deepcopy_internal(x, copy(d))::typeof(x) for _ in 1:k]
end

"Make the deep copy c of a run one of `_fork_root`'s copies, held on the paths kp, dp and fz."
function _root_copy!(c, kp, dp, fz, mu)
    c.nfa_update[] = false
    c.steer_q[] = nothing
    c.assets[] = c.dyn.measurement_hold === :assets
    mu === nothing || (c.nfamu .= mu)
    vals = getfield(c, :vals)
    vals[:capital_path], vals[:debt_path], vals[:dyn] = kp, dp, fz
    vals[:report] = Ref(true)    # copies neither probe nor report the run's drift
    vals[:role] = :copy          # a refused period throws, as on the measurements' copies
    return c
end

"Own roots to order L and their errors per stock shift, on copies held at this period's drivers."
function _fork_root(dc, L; mu = nothing, shifts = (nothing,))
    (; d, mm, dyn, steer_twin) = dc
    R = length(d.regions)
    zs = zero_sum(d, mm.opts)
    n = zs ? R - 1 : R
    s = nrow(dc.agg)
    V = [(v = zeros(R); v[j] = 1.0; zs && (v[j < R ? R : 1] = -1.0); v) for j in 1:n]
    # the probe steps with the stock, on the index it rides
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r[1:n] .* dc.xsc[1:n]
    m = 2n + 2
    # the copies steer without the return, as the period-one probes do, and so need no twin
    tw = steer_twin[]
    steer_twin[] = nothing
    cs = try
        _row_copies(dc, mm, m * length(shifts))
    finally
        steer_twin[] = tw
    end
    kp, dp = Any[nothing for _ in 1:s], Any[nothing for _ in 1:s]
    fz = _frozen(dyn, s)
    foreach(c -> _root_copy!(c, kp, dp, fz, mu), cs)
    # a set's shift moves all its copies alike, so it cancels in the set's differences
    for (b, x) in enumerate(shifts)
        o = (b - 1) * m
        x === nothing || foreach(c -> c.nfa .+= x, cs[(o + 1):(o + m)])
        for j in 1:n
            cs[o + 1 + j].nfa .+= h[j] .* V[j]
            cs[o + 1 + n + j].nfa .+= 2 * h[j] .* V[j]
        end
        _displace_starts!(cs[o + m].M)
    end
    for u in (s + 1):(s + L)
        _step!(cs, u, "the foreign rate read again", "set nfa_rate_update = :benchmark")
    end
    P1 = reduce(hcat, [h[j] .* V[j][1:n] for j in 1:n])
    x0 = [zeros(n) P1 2 .* P1 zeros(n)]
    root(B) = maximum(abs, eigvals(_companion(B[1:L])))
    return map(0:(length(shifts) - 1)) do b
        F = [reshape(c.reg.nfa, R, :)[1:n, s:end] .+ [x0[:, i] zeros(n, L)]
             for (i, c) in enumerate(cs[(b * m + 1):((b + 1) * m)])]
        D = reduce(hcat, [vec(F[i] .- F[1]) for i in 2:m])
        r = root(_own_lags(D[:, 1:n], h, n))
        (r, _root_error(r, root(_own_lags(D[:, (n + 1):(2n)], 2 .* h, n)),
                        root(_own_lags(D[:, 1:n] .+ D[:, end], h, n))))
    end
end

"Readings at rates mu per stock shift: the frozen own root, or on a changing path the realised."
function _readings(dc, f, mu = nothing; shifts = (nothing,))
    get(f, :settled, true) && return _fork_root(dc, f.order; mu, shifts)
    r = _fork_path(dc, something(mu, copy(dc.nfamu)), f.comp)
    return r === nothing ? nothing : fill(r, length(shifts))
end

"A reading's tolerance: the fit's error and its own, or on a changing path its own alone."
_read_tol(f, e) = get(f, :settled, true) ? f.rerr + e : e

"Realised roots' mean less the fit's transient over the horizon left, and its error."
function _fork_path(dc, mu, comp)
    (; d, mm, dyn, steer_twin) = dc
    R = length(d.regions)
    zs = zero_sum(d, mm.opts)
    n = zs ? R - 1 : R
    s, T = nrow(dc.agg), dyn.n_periods
    # a period left to read a root in, or no reading
    T - s >= 2 || (@info "period $s: the foreign rate is not read again on its path, where \
        fewer than two periods are left to read a root on; it keeps its rate" maxlog = 1;
                   return nothing)
    V = [(v = zeros(R); v[j] = 1.0; zs && (v[j < R ? R : 1] = -1.0); v) for j in 1:n]
    # the probe steps with the stock, on the index it rides
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r[1:n] .* dc.xsc[1:n]
    m = 2n + 2
    tw = steer_twin[]
    steer_twin[] = nothing
    cs = try
        _row_copies(dc, mm, m)
    finally
        steer_twin[] = tw
    end
    kp, dp = Any[nothing for _ in 1:s], Any[nothing for _ in 1:s]
    foreach(c -> _root_copy!(c, kp, dp, dyn, mu), cs)
    for j in 1:n
        cs[1 + j].nfa .+= h[j] .* V[j]
        cs[1 + n + j].nfa .+= 2 * h[j] .* V[j]
    end
    _displace_starts!(cs[m].M)
    S = [dc.xsc[1:n]]
    for u in (s + 1):T
        _step!(cs, u, "the foreign rate read again on its path", "set nfa_rate_update = :benchmark")
        push!(S, cs[1].xsc[1:n])
    end
    S = dyn.stock_root_basis === :ratio ? S : nothing
    P1 = reduce(hcat, [h[j] .* V[j][1:n] for j in 1:n])
    x0 = [zeros(n) P1 2 .* P1 zeros(n)]
    F = [reshape(c.reg.nfa, R, :)[1:n, s:end] .+ [x0[:, i] zeros(n, T - s)]
         for (i, c) in enumerate(cs)]
    D = reduce(hcat, [vec(F[i] .- F[1]) for i in 2:m])
    C = comp(mu)
    avg(x) = sum(x) / length(x)
    rm = avg(_path_roots(D[:, 1:n], h, n, C, S))
    return (rm, _root_error(rm, avg(_path_roots(D[:, (n + 1):(2n)], 2 .* h, n, C, S)),
                            avg(_path_roots(D[:, 1:n] .+ D[:, end], h, n, C, S))))
end

"Read the own root again where the drivers settle on a new regime, or under `:state` stocks move."
function _nfa_reread!(dc, t; cap = NFA_READ_MAX_STEPS)
    (; nfa_fit, nfa_drivers, nfa_regime, nfamu, steer_twin, stat, dyn, nfa_root) = dc
    f = nfa_fit[]
    # over their balanced path's index, so that a grown run reads where its flat twin does
    v = _driver_values(dc, dyn, t; net = true)
    prev, nfa_drivers[] = nfa_drivers[], v
    # the regime the rate is measured at is that of the measurement's own paths
    t == 1 && (nfa_regime[] = _driver_values(dc, _from_fields(DynOptions, _unshocked(dyn)), 1;
                                             net = true))
    if nfa_rate_update_of(dyn) === :state
        _nfa_state!(dc, t, f, v, prev; cap) || return
    else
        t < dyn.n_periods && _regime_same(v, prev) && !_regime_same(v, nfa_regime[]) || return
        nfa_regime[] = v
        rs = _readings(dc, f)
        rs === nothing && return
        r, e = rs[1]
        stat[end, :nfa_departure] = r - f.target
        hasproperty(stat, :nfa_tol) && (stat[end, :nfa_tol] = _read_tol(f, e))
        abs(r - f.target) > _read_tol(f, e) || return
        nfa_root[] = maximum(nfamu) + (f.target - r) / f.slope * maximum(f.w)
        nfamu .= max.(nfamu .+ (f.target - r) / f.slope .* f.w, 0.0)
    end
    tw = steer_twin[]
    tw === nothing || (tw.nfamu .= nfamu)
    return
end

"Read the root where the drivers settle or the stocks leave the last reading's, else follow them."
function _nfa_state!(dc, t, f, v, prev; cap = NFA_READ_MAX_STEPS)
    (; d, dyn, nfa, nfa_regime, nfa_read, nfamu, xsc, nfa_root) = dc
    R = length(d.regions)
    # the period-one measurement reads the benchmark's zero stocks, and its window has elapsed
    t == 1 && (nfa_read[] = (; next = 1, F = zeros(R), k = maximum(nfamu), slope = f.slope,
                             g = zeros(R)))
    a = nfa_read[]
    # the stocks over the index they ride: one on its ratio, or its indexed opening, has not moved
    x = nfa ./ xsc
    moved = t >= a.next && any(abs.(x .- a.F) .> sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r)
    if t < dyn.n_periods && _regime_same(v, prev) && (!_regime_same(v, nfa_regime[]) || moved)
        nfa_regime[] = v
        nfa_read[] = _nfa_read!(dc, t, f, x, x .- a.F; cap)
        return true
    end
    any(!iszero, a.g) || return false
    k = a.k - dot(a.g, x .- a.F) / a.slope
    nfa_root[] = k * maximum(f.w)
    nfamu .= clamp(k, 0.0, 1 / maximum(f.w)) .* f.w
    return true
end

"A count of steps, in the singular for one."
_steps(n) = "$n step$(n == 1 ? "" : "s")"

"Root, sensitivity and stepped scale of a reading at t from stocks Ft, moved dF, over the index."
function _nfa_read!(dc, t, f, Ft, dF; cap = NFA_READ_MAX_STEPS)
    (; d, nfamu, stat, xsc, nfa_low, nfa_root) = dc
    kmax = 1 / maximum(f.w)
    shift = any(abs.(dF) .> sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r)
    rs = _readings(dc, f; shifts = shift ? (nothing, dF .* xsc) : (nothing,))
    rs === nothing && return (; next = t + f.order, F = Ft, k = maximum(nfamu), f.slope,
                              g = zeros(length(dF)))
    r, e = rs[1]
    stat[end, :nfa_departure] = r - f.target
    g = shift && abs(rs[2][1] - r) > e + rs[2][2] ? (rs[2][1] - r) / dot(dF, dF) .* dF :
        zeros(length(dF))
    k0 = maximum(nfamu)
    k, slope, best, since, steps = k0, f.slope, (; k = k0, r, e), 0, 0
    tol(b) = _read_tol(f, b.e)
    # at no spending a root already below the target has met it, as the measurement's zeros do
    low(b) = b.k == 0 && b.r < f.target - tol(b)
    met(b) = abs(b.r - f.target) <= tol(b) || low(b)
    # the secant meets an affine root in 2 steps (Gay 1979, n = 1), so 2 that fail to lower it end
    while !met(best) && since < 2 && steps < cap
        k1 = clamp(k + (f.target - r) / slope, 0.0, kmax)
        k1 == k && break
        r1, e1 = only(_readings(dc, f, k1 .* f.w))
        steps += 1
        g1 = (r1 - r) / (k1 - k)
        abs(r1 - r) > e + e1 && g1 < 0 && (slope = g1)
        better = abs(r1 - f.target) < abs(best.r - f.target) - (best.e + e1)
        since = better ? 0 : since + 1
        better && (best = (; k = k1, r = r1, e = e1))
        k, r, e = k1, r1, e1
    end
    # met at the bound, the root's condition holds with the rate's: no residual
    res = low(best) ? 0.0 : best.r - f.target
    stat[end, :nfa_steps] = steps
    stat[end, :nfa_residual] = res
    hasproperty(stat, :nfa_tol) && (stat[end, :nfa_tol] = tol(best))
    who = join(d.regions[f.w .== maximum(f.w)], ", ")
    if low(best) && !nfa_low[]
        @info "period $t: the foreign rate read again is held at zero, where the stock's own \
            root $(best.r) is already below the target $(f.target); the target counts as met"
        nfa_low[] = true
    elseif !met(best) && steps == cap
        @warn "period $t: the foreign rate read again stopped at its cap of $(_steps(steps)), \
            its own root $res from the target, outside the reading's error $(tol(best)); raise \
            nfa_read_max_steps in the parameters file" maxlog = 1
    elseif !met(best) && best.k == kmax
        @warn "period $t: the foreign rate read again reaches its bound, $who spending the whole \
            stock in a period, with the stock's own root $(best.r) against the target \
            $(f.target); set a slower nfa_target_speed, or give the rates" maxlog = 1
    elseif !met(best)
        @warn "period $t: the foreign rate read again leaves its own root $res from the target \
            after $steps steps, outside the reading's error $(tol(best))" maxlog = 1
    end
    best.k == k0 || (nfamu .= best.k .* f.w)
    # held at a bound, the secant's root past it
    kr = best.k + (f.target - best.r) / slope
    nfa_root[] = (best.k == 0 ? min(kr, 0.0) : best.k == kmax ? max(kr, kmax) : best.k) *
                 maximum(f.w)
    return (; next = t + f.order, F = Ft, k = best.k, slope, g)
end

"Payroll, capital, transfer and product-tax receipts."
function _dyn_receipts(dc)
    @boxed (; mm, d, l0_r, M, Rg, pub, R, pb, g_base, fis_kap, fscope, ctg, corpf0, bal, S, nb,
              bshare, nS, keep_external) = dc
    payactive = mm.opts.payroll_tax !== :none
    payf0 = 1 .- payroll_rates(d, mm.opts)
    pay0 = (1 .- payf0) .* l0_r
    payrev(ri) = payactive ?
        value(M[:PTX][Rg[ri]]) * payf0[ri] * _wage_emp(mm, Rg[ri])[2] : 0.0
    paysplit(ri) = !pub ? sum(payrev(x) for x in 1:R) :
        mm.opts.tax_incidence == :source_region ? payrev(ri) :
        sum(payrev(x) for x in 1:R) * pb.g[ri] / g_base
    kapactive = mm.opts.capital_tax !== :none
    kapf0 = 1 .- capital_tax_rates(d, mm.opts)
    kd_r = [sum(d.kd0[sectors_in(d, ri)]) for ri in 1:R]
    kaprate(ri) = kapactive ?
        value(fis_kap && fscope != :regional ? M[:TKX] : M[:TKX][Rg[ri]]) : 0.0
    kaprev(ri) = kaprate(ri) * _kinc(mm, Rg[ri], kapf0[ri])
    kapsplit(ri) = !pub ? sum(kaprev(x) for x in 1:R) :
        mm.opts.tax_incidence == :source_region ? kaprev(ri) :
        sum(kaprev(x) for x in 1:R) * pb.g[ri] / g_base
    # the solved transfer by default; the anticipated one where the transfer is solved in period
    ftxsplit(ri, f = x -> _ftx(mm, x)) = !pub ? sum(f(x) for x in Rg) :
        mm.opts.tax_incidence == :source_region ? f(Rg[ri]) :
        sum(f(x) for x in Rg) * pb.g[ri] / g_base
    ctxval(ri) = Rg[ri] in ctg ? value(M[:CTX][Rg[ri]]) : 0.0
    taxrev = pub ? pb.g .- pb.gdef :
             [sum(d.tax0) + sum(d.ctax0) + sum(pay0) + sum((1 .- kapf0) .* kd_r) +
              sum(corpf0.tax_src)]
    fisfac(r) = value(fscope == :regional ? M[:FSC][r] : M[:FSC])
    # the instrument scales the rate or surcharges it, as the model levies it
    fiseff(rate, f) = mm.opts.fiscal_tax_form == :additive ? rate + f - 1 : rate * f
    fty = bal && mm.opts.fiscal_instrument == :ty
    tyheld = _ty_held(d, mm.opts, fty)
    # a held transfer keeps its benchmark rate, as the build levies it
    tyeff(j) = !fty ? value(M[:ty][S[j]]) :
        tyheld[j] ? (f = fisfac(Rg[d.region_of[j]]);
                     value(M[:ty][S[j]]) * f + d.tax_floor0[j] / d.x0[j] * (1 - f)) :
        fiseff(value(M[:ty][S[j]]), fisfac(Rg[d.region_of[j]]))
    tcb(r) = d.tc0[findfirst(==(r), Rg)]
    tceff(r) = bal && mm.opts.fiscal_instrument == :tc ? fiseff(tcb(r), fisfac(r)) : tcb(r)
    pubeff(rate, r) = !(rate > 0 && bal && mm.opts.fiscal_instrument == :tc) ? rate :
                      mm.opts.fiscal_tax_form != :additive ? rate * fisfac(r) :
                      tcb(r) > 0 ? rate * tceff(r) / tcb(r) : rate
    tgn = pub ? 0.0 : _per_base(sum(public_take(d.tg0, d.gov_r, d.m_g0)), nb.g,
                                "the national government's purchase tax")
    tin = pub ? 0.0 : _per_base(sum(public_take(d.ti0, d.inv_r, d.m_i0)), nb.i,
                                "the national investment purchase tax")
    # a nested national activity's purchases per block or wrapper nest, built once
    glegs = national_blocks(mm.opts, :government) ? national_legs(mm, :GA, d.gov_r) : nothing
    ilegs = national_blocks(mm.opts, :investment) ? national_legs(mm, :IA, d.inv_r) : nothing
    nlegs = !pub && nb.n > 0 && national_nested(mm.opts, :inventory) ?
            national_legs(mm, :NVA, d.invnt_r) : nothing
    blkbase = Tuple{Symbol,Vector{Any}}[]
    if !pub && mm.opts.national_allocation === :value
        for (sym, q) in _block_volumes(d, mm.opts)
            cs = Set(MPSGE.get_variable.(MPSGE.commodities(M[sym])))
            ref = x -> x in cs ? 1.0 : is_fixed(x) ? fix_value(x) : something(start_value(x), 0.0)
            bl = Any[]
            for (r, rb) in enumerate(Rg)
                q[r] > 0 || continue
                e = MPSGE.unit_cost_function(M[sym], blocknest(rb))
                # the unit cost at reference prices, one unless a duty rides the block
                push!(bl, (rb, e, value(ref, e), q[r]))
                set_value!(M[:ALPHA][string(sym), rb], 1.0)
            end
            push!(blkbase, (sym, bl))
        end
    end
    under(N, rb) = N isa MPSGE.Input && blocknest(rb) in MPSGE.parent_name_chain(N)
    ivx = isempty(blkbase) ? nothing :
        Dict(rb => (sum(compensated_demand(N; depth = 0) * MPSGE.unit_cost_function(N)
                        for c in sort!(MPSGE.commodities(M[:IA]); by = MPSGE.name)
                        for N in MPSGE.netputs(M[:IA], c) if under(N, rb)) * M[:IA], e, q)
             for (rb, e, _, q) in last(blkbase[findfirst(b -> b[1] === :IA, blkbase)]))
    # each region's investment volume: its block's expenditure over its unit cost, per benchmark
    ivol = ivx === nothing ? nothing :
        () -> [haskey(ivx, rb) ? value(ivx[rb][1]) / (value(ivx[rb][2]) * ivx[rb][3]) :
               value(M[:IA]) for rb in Rg]
    natfx = keep_external && !isempty(blkbase) ?
        Dict(sym => national_fx(mm, sym) for (sym, _) in blkbase) : nothing
    "Each buying region's share of a national activity's purchase value, by nest or bshare."
    natseen = Dict{Symbol,Tuple{Any,Any,Vector{Float64}}}()
    function natshare(legs, sym)
        legs === nothing && return bshare
        # the shares stand until the next solve, whose solution is a new vector
        x = _solx(jump_model(M))
        seen = get(natseen, sym, nothing)
        seen !== nothing && x !== nothing && seen[1] === legs && seen[2] === x &&
            return copy(seen[3])
        f = _reader(jump_model(M))
        v = zeros(R)
        for (i, r, e) in legs
            v[r] += _val(f, M[:PD][S[i]]) * _value(f, e)
        end
        natfx === nothing || (v .+= value(M[:PFX]) .* value.(natfx[sym]))
        sh = v ./ sum(v)
        x === nothing || (natseen[sym] = (legs, x, copy(sh)))
        return sh
    end
    # the public wedges' receipts, on the activities' own gross value
    gw(ri) = pub ? pubeff(d.tg0[ri], Rg[ri]) * value(M[:PG][Rg[ri]]) * pb.g[ri] *
                   value(M[:GA][Rg[ri]]) :
                   pubeff(tgn, Rg[1]) * value(M[:PG]) * nb.g * value(M[:GA]) *
                   natshare(glegs, :GA)[ri]
    iw(ri) = pub ? pubeff(d.ti0[ri], Rg[ri]) * value(M[:PINV][Rg[ri]]) * pb.i[ri] *
                   value(M[:IA][Rg[ri]]) :
                   pubeff(tin, Rg[1]) * value(M[:PINV]) * nb.i * value(M[:IA]) *
                   natshare(ilegs, :IA)[ri]
    pubwedge(r) = (ri = findfirst(==(r), Rg); gw(ri) + iw(ri))
    # under :producing the wedges follow the columns' benchmark origin shares
    porig(v) = (o = [sum(max(v[i, x], 0.0) for i in sectors_in(d, ro); init = 0.0)
                     for ro in 1:R, x in 1:R];
                [sum(o[:, x]) > 0 ? o[ro, x] / sum(o[:, x]) : Float64(ro == x)
                 for ro in 1:R, x in 1:R])
    gorig = porig(glegs === nothing ? d.gov_r : national_cells(d.gov_r))
    iorig = porig(ilegs === nothing ? d.inv_r : national_cells(d.inv_r))
    # the CET nest transforms output, so the levies and the emissions ride the destination legs
    legs(j, f) = sum(f(N, r) for r in 1:R if mm.cet.dest[j, r] > 0
                     for N in MPSGE.netputs(M[:Y][S[j]], M[:PDR][mm.cet.ix[(j, r)]])
                     if N isa MPSGE.Output; init = 0) * M[:Y][S[j]]
    oexpr = mm.cet === nothing ? Any[] :
        [legs(j, (N, r) -> -compensated_demand(N; depth = 0)) for j in 1:nS]
    ovexpr = mm.cet === nothing ? Any[] :
        [legs(j, (N, r) -> -compensated_demand(N; depth = 0) * M[:PDR][mm.cet.ix[(j, r)]])
         for j in 1:nS]
    osc(j) = mm.cet === nothing ? value(M[:Y][S[j]]) : value(oexpr[j]) / d.x0[j]
    prodtax(J) = sum(mm.cet === nothing ?
                     tyeff(j) * pd_price(mm, j) * d.x0[j] * value(M[:Y][S[j]]) :
                     tyeff(j) * value(ovexpr[j]) for j in J)
    # A binding cap is a Tax on the same @output base as ty, differing only in recipient.
    capset = cap_sector_set(d, mm.opts)
    rationrent(J) = isempty(capset) ? 0.0 :
        sum(mm.cet === nothing ?
            value(M[:RATION][S[j]]) * pd_price(mm, j) * d.x0[j] * value(M[:Y][S[j]]) :
            value(M[:RATION][S[j]]) * value(ovexpr[j]) for j in J if S[j] in capset; init = 0.0)
    return (; payf0, payrev, paysplit, kapf0, kaprate, kaprev, kapsplit, ftxsplit, ctxval, taxrev,
              fisfac, tyeff, tceff, pubeff, gw, iw, pubwedge, gorig, iorig, osc, prodtax, capset,
              rationrent, tgn, tin, glegs, ilegs, nlegs, natshare, ivol, blkbase, natfx)
end

"Carbon receipts, emissions, the household budget, the re-solve stamp and the snapshot."
function _dyn_carbon(dc)
    @boxed (; mm, M, fis_kap, fscope, Rg, d, R, dyn, S, nS, osc, l0k, n0k, pop_s, pop, gu, pub, pb,
              g_base, tceff, pubwedge, sc, cfg, keep_external, natshare, glegs) = dc
    carb = mm.opts.carbon == :tax
    ets = mm.opts.carbon == :ets
    etsaux = ets && mm.opts.ets_clearing === :auxiliary
    # every re-solve seeds from the last, the permit lifted off its bound
    function stamp!()
        for v in all_variables(jump_model(M))
            set_start_value(v, value(v))
        end
        etsaux && _lift_ets!(M)
        fis_kap && _lift_kap!(fscope == :regional ? [M[:TKX][r] for r in Rg] : [M[:TKX]])
    end
    pars = first.(mm.base_params)
    xs = all_variables(jump_model(M))
    snap = (p = zeros(length(pars)), x = zeros(length(xs)))
    snap!() = (snap.p .= value.(pars); snap.x .= value.(xs); nothing)
    cbase = carbon_base(d, mm.opts)        # priced emissions per sector, kg CO2-eq
    hhlevy = household_levy(mm.opts)
    chh = zeros(R)                         # household levy state, nominal per region
    hhfuel = mm.opts.household_emissions === :fuel
    hlegs = hhfuel ? household_legs(mm) : [Tuple{Float64,Any}[] for _ in 1:R]
    gdir = hhfuel ? gov_direct(d) : zeros(R)
    # each emitter's factor in force: on output, CO2 and fuel, the basket, the household
    efp = _ef_params(mm)
    emo(j) = _ef(efp, :out, j)
    emc(j) = _ef(efp, :co2, j)
    emb(j) = _ef(efp, :basket, j)
    emh(ri) = _ef(efp, :hh, ri)
    # the household's CO2 on the fuel legs it buys; the government's follows its activity
    hhkg(ri) = sum(k * value(q) for (k, q) in hlegs[ri]; init = 0.0) * emh(ri)
    govkg(ri) = gdir[ri] * value(pub ? M[:GA][Rg[ri]] : M[:GA]) * emh(ri)
    # the government's under the price unless government_carbon = :outside leaves it uncovered
    gcap, glev = mm.opts.government_carbon !== :outside, mm.opts.government_carbon === :levied
    hhcov(ri) = gcap ? hhkg(ri) + govkg(ri) : hhkg(ri)
    hht() = !mm.opts.carbon_hh ? 0.0 : !hhfuel ? sum(d.co2_hh .* sc .* emh.(1:R)) :
            sum(hhcov(ri) for ri in 1:R)
    seg = ets_segment_map(d, mm.opts)
    etsnrm = ets ? ets_norm(d, mm.opts) : 1.0
    # the permit price per kg an auxiliary clearing puts on an emitter; nothing off a cap row
    auxp(k) = !etsaux ? nothing : value(seg.K == 0 ? M[:ETSP] : M[:ETSP][seg.names[k]]) / etsnrm
    auxkg(j) = seg.K == 0 || seg.sec[j] > 0 ? auxp(seg.K == 0 ? 0 : seg.sec[j]) : nothing
    # the household's fuel levy per kg: its segment's permit price where a cap row clears it
    hhkgp(ri) = (q = seg.K == 0 ? auxp(0) : seg.hh[ri] == 0 ? nothing : auxp(seg.hh[ri])) ===
                nothing ? value(M[:CHHP][Rg[ri]]) : q
    hhtax(ri) = hhfuel && hhlevy ? hhkgp(ri) * hhkg(ri) : 0.0
    # the government's levy under :levied, at its household's price on its activity's CO2
    govlev(ri) = glev && hhfuel && hhlevy ? hhkgp(ri) * govkg(ri) : 0.0
    # the household's levy and the government's, and the government's receipts of them
    hlev(ri) = glev ? chh[ri] + hhtax(ri) + govlev(ri) : chh[ri] + hhtax(ri)
    hrev(ri) = mm.opts.carbon_revenue == :government ? hlev(ri) : 0.0
    # a national government's levy by the regions its purchases come from, as its wedge
    govlevr(ri) = pub ? govlev(ri) : sum(govlev, 1:R) * natshare(glegs, :GA)[ri]
    CBK = cbam_cells(d, mm.opts)
    has_cbam = !isempty(CBK)
    # the border duty's price per kg: the permit's, a segment's, or the cbam_price path's
    cbkg() = (q = seg.K == 0 || seg.cbam > 0 ? auxp(seg.cbam) : nothing) === nothing ?
             value(M[:CBAMP]) : q
    dyn.ets_cap === nothing || ets ||
        refuse("ets_cap drives the ETS permit cap, which carbon = $(mm.opts.carbon) \
            does not build; set carbon = :ets")
    cdq(a, c) = cd_in(a, c) * value(a)
    cbout = carbon_out(d, mm.opts)
    ccarb = mm.opts.carbon_levy == :fuel ? fuel_content(d, mm.opts) : zeros(0, 0)
    fuelled = mm.opts.carbon_levy == :fuel && (carb || ets)
    # the levied legs' own compensated quantity, built once and only read per solve
    function fexpr(i, j)
        c = _pdv(mm, i, d.region_of[j])
        c === nothing && refuse("carbon_levy = :fuel prices a fuel leg whose origin has no \
            priced variety in the buying region; set export_transform = :none")
        return sum(compensated_demand(N; depth = 0)
                   for N in MPSGE.netputs(M[:Y][S[j]], c) if N isa MPSGE.Input;
                   init = 0) * M[:Y][S[j]]
    end
    impc = import_carbon(d, mm.opts)
    fcells = !fuelled ? Tuple{Float64,Int,Any}[] :
        [[(ccarb[i, j], j, fexpr(i, j)) for j in 1:nS, i in 1:nS if ccarb[i, j] > 0];
         [(impc[j] / d.imp0[j], j, d.imp0[j] * M[:MIA][S[j]]) for j in 1:nS if impc[j] > 0]]
    fuelvq, fuelvr = zeros(nS), zeros(nS)   # carbon bought as fuel, and what it is levied
    # each leg's quantity is a function of the solution alone: evaluated once per solution
    fvals, fkey = zeros(length(fcells)), Ref(Float64[])
    function fuelvals!()
        x = value.(xs)
        isequal(x, fkey[]) && return fvals
        for (k, c) in enumerate(fcells)
            fvals[k] = value(c[3])
        end
        fkey[] = x
        return fvals
    end
    # one pass over the levied legs, so every reader indexes the sector instead of filtering
    function fuelpass!()
        fill!(fuelvq, 0.0)
        fill!(fuelvr, 0.0)
        isempty(fcells) && return nothing
        qv = fuelvals!()
        for (k, (w, j, q)) in enumerate(fcells)
            x = w * qv[k] * emc(j)
            fuelvq[j] += x
            fuelvr[j] += ((q = auxkg(j)) === nothing ? value(M[:CFUEL][S[j]]) : q) * x
        end
        return nothing
    end
    # the output levy's base: the output scale at the emitter's factor
    eosc(j) = osc(j) * emo(j)
    # both levies are specific, so neither set of receipts moves with the output price
    outtax(j) = (q = auxkg(j)) === nothing ? value(M[:CTAX][S[j]]) * d.x0[j] : q * cbout[j]
    carbtax(J) = !(carb || ets) ? 0.0 :
        (fuelpass!();
         (etsaux && seg.K == 0 ?
          value(M[:ETSP]) / etsnrm * sum(cbout[j] * eosc(j) for j in J; init = 0.0) :
          sum(outtax(j) * eosc(j) for j in J; init = 0.0)) +
         sum(fuelvr[j] for j in J; init = 0.0))
    emis() = (fuelpass!();
              sum(cbout[j] * eosc(j) for j in eachindex(S); init = 0.0) + sum(fuelvq) + hht())
    alloc = ets ? mm.opts.ets_allocation : :auctioned
    freeon, ob = alloc !== :auctioned, alloc === :output_based
    eb, gf = alloc === :emissions_based, alloc === :grandfathered
    rf = alloc === :refunded
    # the subsidies that are production subsidies; the grandfathered value is a transfer
    psub = ob || eb || rf
    freep = freeon && !etsaux
    # a sector's free permits at its permit price: the cap row's, or the secant's on FREEP
    freepr(j) = (q = auxkg(j)) !== nothing ? q : freep ? value(M[:FREEP][S[j]]) : 0.0
    freesh(j) = freeon ? value(M[:FREE][S[j]]) : 0.0
    # on output at the benchmark intensity, on the sector's own levied emissions, or given
    function freekg(j)
        f = freesh(j)
        f == 0 && return 0.0
        ob && return f * cbase[j] * osc(j)
        eb || rf || return f * cbase[j]
        fuelpass!()
        return f * (cbout[j] * eosc(j) + fuelvq[j])
    end
    # the emissions-based value is the share of the sector's own levy, as carbtax reads it
    freev(j) = (q = freekg(j)) == 0 ? 0.0 :
        eb ? freesh(j) * (carbtax([j])) :
        rf ? value(M[:RFD][S[j]]) * d.x0[j] * osc(j) : freepr(j) * q
    carbsub(J) = psub ? sum(freev, J; init = 0.0) : 0.0
    freeval(J) = gf ? sum(freev, J; init = 0.0) : 0.0
    carbnet(J) = psub ? carbtax(J) - carbsub(J) : carbtax(J)
    # booked net, the grandfathered value is the sector's operating surplus and no tax
    booknet = gf && dyn.free_booking === :net
    carbbook(J) = booknet ? carbnet(J) - freeval(J) : carbnet(J)
    frent(ri) = freeval(sectors_in(d, ri))
    carbrev(J) = mm.opts.carbon_revenue != :government ? 0.0 :
        freeon ? carbtax(J) - carbsub(J) - freeval(J) : carbtax(J)
    # under :cap_share each region's share of every permit levy; the rest as each is levied
    permw = permit_weights(d, mm.opts)
    levied(J) = permw === nothing ? J : [j for j in J if permw.sec[j] === nothing]
    hrevl(ri) = permw === nothing || permw.hh[ri] === nothing ? hrev(ri) : 0.0
    hlevl(ri) = permw === nothing || permw.hh[ri] === nothing ? hlev(ri) : 0.0
    function permrecv()
        fuelpass!()
        one = etsaux && seg.K == 0
        lv = [(one ? value(M[:ETSP]) / etsnrm * cbout[j] : outtax(j)) * eosc(j) + fuelvr[j]
              for j in 1:nS]
        freeon && (lv .-= freev.(1:nS))
        return [sum(lv[j] * w[ri] for (j, w) in enumerate(permw.sec) if w !== nothing;
                    init = 0.0) +
                sum(hlev(x) * w[ri] for (x, w) in enumerate(permw.hh) if w !== nothing;
                    init = 0.0) for ri in 1:R]
    end
    # rebated, the household receives its sectors' levy net of what is given free
    hhnet(J) = freeon ? carbtax(J) - carbsub(J) - freeval(J) : carbtax(J)
    hhcarb(ri) = mm.opts.carbon_revenue != :household ? 0.0 :
        permw !== nothing ? hhnet(levied(sectors_in(d, ri))) + hlevl(ri) + permrecv()[ri] :
        hhlevy ? hhnet(sectors_in(d, ri)) + hlev(ri) : hhnet(sectors_in(d, ri))
    # the migration-compounded stock feeding the period's labour endowment
    labstock(ri) = dyn.migration === :by_skill ? (sum(n0k[ri]) > 0 ?
        sum(n0k[ri] .* pop_s[ri, :]) / sum(n0k[ri]) :
        sum(l0k[ri] .* pop_s[ri, :]) / sum(l0k[ri])) : pop[ri]
    # anticipated receipts net off the budget; `lag` carries last period's receipts forward
    function cbud(ri, Ct, p, t; lag = 1.0)
        popf = dyn.migration_demand === :scaled ? labstock(ri) : 1.0
        # the carrier's shock, which a read of the foreign rate holds in its copies
        cb = Ct * popf * gu[ri] * (1 - dc.dyn.epsilon(Rg[ri], t)) * p - hhcarb(ri) * lag
        cb > 0 || stop_run("period $t: $(Rg[ri])'s consumption budget is not positive; the \
            anticipated household carbon receipts ($(hhcarb(ri))) exhaust it, or epsilon \
            has reached one")
        return cb
    end
    # the carbon share of an agent's tax revenue, under the same incidence split
    csplit(ri) = !pub ? carbrev(levied(1:nS)) + sum(hrevl, 1:R) :
        mm.opts.tax_incidence == :source_region ? carbrev(levied(sectors_in(d, ri))) + hrevl(ri) :
        (carbrev(levied(1:nS)) + sum(hrevl, 1:R)) * pb.g[ri] / g_base
    permgov = permw !== nothing && mm.opts.carbon_revenue == :government
    carbsplit(ri) = permgov ? csplit(ri) + permrecv()[ri] : csplit(ri)
    regional = regional_fsav(mm.opts)
    # Mirrors _incomes' fsav: the residual absorbs the levers under :fixed_savings.
    fsav(r) = !regional ? 0.0 :
              r != cfg.resd ? value(M[:FSAV][r]) :
              mm.opts.external.balance == :fixed_rer && keep_external ? 0.0 :
              -sum(value(M[:FSAV][x]) for x in Rg if x != cfg.resd)
    lsh = lever_shares(d, mm.opts)
    hhlev(r) = (1 - lsh[findfirst(==(r), Rg)]) * fsav(r)
    invlev(r) = lsh[findfirst(==(r), Rg)] * fsav(r)
    # the household spends its part of the lever with its budget, at the same tax
    constax_hh(rs) = sum(tceff(r) * (_cbud(mm, r) + hhlev(r) + hhcarb(findfirst(==(r), Rg)))
                         for r in rs)
    constax(rs) = constax_hh(rs) + sum(pubwedge(r) for r in rs)
    return (; seg, auxkg, hhkgp, cbkg, carb, ets, etsaux, stamp!, pars, xs, snap, snap!, cbase,
              hhlevy, chh, CBK, hhcov, govlev, govlevr, glev,
              has_cbam, etsnrm, cdq, cbout, ccarb, fuelled, impc, fuelvq, fuelpass!, carbtax,
              emis, carbrev, hhcarb, labstock, cbud, carbsplit, constax_hh, constax, hhfuel,
              hhkg, govkg, hhtax, hrev, fsav, hhlev, invlev, lsh, efp, emo, emc, emb, emh, eosc,
              alloc, freeon, freep, freepr, freesh, freekg, freev, carbsub, freeval, carbnet,
              frent, booknet, carbbook, permw, levied, hrevl, permrecv, permgov, hlev)
end

"Duty receipts and the tax-revenue refresh."
function _dyn_duties(dc)
    @boxed (; mm, Rg, cdq, M, S, nS, d, pub, IVR, dyn, miv, has_cbam, etsaux, etsnrm, CBK, cbase,
              prodtax, constax, carbrev, hrev, paysplit, kapsplit, ctxval, R, payrev, kaprev, pb,
              g_base, nagent, glegs, ilegs, nlegs, emb, cbkg, levied, hrevl, permgov, permrecv) = dc
    "Value of the duty-bearing purchases of origin i by region rbi's scoped nests."
    function dutybase(i, rbi)
        c = _pdv(mm, i, rbi)
        c === nothing && return 0.0
        rbn = Rg[rbi]
        sc = arm_scope(mm.opts)
        natq(legs) = legs === nothing ? 0.0 :
            sum(_value(e) for (ii, r, e) in legs if ii == i && r == rbi; init = 0.0)
        # only legs carrying the duty count; out-of-scope categories buy PD direct
        q = sum(cdq(M[:AC][id], c) for id in eachindex(mm.arm_r)
                if mm.arm_r[id] == rbi; init = 0.0) +
            (mm.opts.armington == :region ? 0.0 :
            (:intermediate in sc ?
                sum(cdq(M[:Y][S[j]], c) for j in 1:nS
                    if d.region_of[j] == rbi; init = 0.0) : 0.0) +
            (:consumption in sc && !mm.opts.les ? cdq(M[:CA][rbn], c) : 0.0) +
            (pub ? (:government in sc ? cdq(M[:GA][rbn], c) : 0.0) +
                   (:investment in sc ? cdq(M[:IA][rbn], c) : 0.0) +
                   (:inventory in sc && rbi in IVR ? cdq(M[:NVA][rbn], c) : 0.0) :
                   (national_nested(mm.opts, :government) ? natq(glegs) : 0.0) +
                   (national_nested(mm.opts, :investment) ? natq(ilegs) : 0.0) + natq(nlegs)))
        return value(c) * q
    end
    # the fiscal and budget iterations re-enter this, so the keys resolve their indices once
    TKX = [(k, findfirst(==(k[1]), S), findfirst(==(k[2]), Rg), v)
           for (k, v) in sort!(collect(mm.opts.tariff); by = first)]
    MDX = [(s, findfirst(==(s), S), v)
           for (s, v) in sort!(collect(mm.opts.import_duty); by = first)]
    "Nominal duty receipts raised in regions rs; tariff, border and import cells alike."
    function tariffrev(rs)
        tot = 0.0
        for (k, i, rbi, r0) in TKX
            k[2] in rs || continue
            rv = dyn.tariff === nothing ? r0 : value(M[:TARIFF][k])
            rv == 0 && continue
            tot += rv * dutybase(i, rbi)
        end
        for (sn, i, r0) in MDX
            Rg[d.region_of[i]] in rs || continue
            rv = dyn.import_duty === nothing ? r0 : value(M[:MDUTY][sn])
            rv == 0 && continue
            tot += rv * import_value(mm, miv, i)
        end
        if has_cbam && (p = cbkg()) != 0
            for (i, rbi) in CBK
                Rg[rbi] in rs || continue
                tot += p * cbase[i] / d.x0[i] * emb(i) * dutybase(i, rbi)
            end
        end
        return tot
    end
    dutyq = dyn.tariff_revenue == :recycle &&
            (!isempty(mm.opts.tariff) || has_cbam || !isempty(mm.opts.import_duty))
    function update_taxrev!(tv)
        if !pub
            tv[1] = prodtax(1:nS) + constax(Rg) + carbrev(levied(1:nS)) + sum(hrevl, 1:R) +
                    sum(_ftx(mm, x) for x in Rg) + paysplit(1) + kapsplit(1) +
                    sum(ctxval(x) for x in 1:R) +
                    (dutyq ? tariffrev(Rg) : 0.0)
        elseif mm.opts.tax_incidence == :source_region
            for ri in 1:R
                tv[ri] = prodtax(sectors_in(d, ri)) + constax((Rg[ri],)) +
                         carbrev(levied(sectors_in(d, ri))) + hrevl(ri) + payrev(ri) +
                         kaprev(ri) + ctxval(ri) +
                         _ftx(mm, Rg[ri]) +
                         (dutyq ? tariffrev((Rg[ri],)) : 0.0)
            end
        else
            tot = prodtax(1:nS) + constax(Rg) + carbrev(levied(1:nS)) + sum(hrevl, 1:R) +
                  sum(_ftx(mm, x) for x in Rg) + sum(ctxval(x) for x in 1:R) +
                  sum(payrev(x) for x in 1:R) + sum(kaprev(x) for x in 1:R) +
                  (dutyq ? tariffrev(Rg) : 0.0)
            for ri in 1:R
                tv[ri] = tot * pb.g[ri] / g_base
            end
        end
        # under :cap_share each government's share of the permit levies
        permgov && (tv .+= permrecv())
        return tv
    end
    # the duty a solved deficit spends on top of real spending, at zero in the benchmark
    gspd = haskey(MPSGE.object_dict(M), :GSPD)
    gspdvar(i) = pub ? M[:GSPD][Rg[i]] : M[:GSPD]
    spendd = gspd && dyn.tariff_revenue == :spend
    dutysplit(i) = !spendd ? 0.0 : !pub ? tariffrev(Rg) :
        mm.opts.tax_incidence == :source_region ? tariffrev((Rg[i],)) :
        tariffrev(Rg) * pb.g[i] / g_base
    dutyrec = zeros(nagent)
    gspd && foreach(i -> set_value!(gspdvar(i), 0.0), 1:nagent)
    # each buying region's duty take by user, where the accounts are kept and a duty is levied
    dcols = [:period => Int[], :region => String[], (u => Float64[] for u in DUTY_USERS)...]
    dutyframe = dc.sacc && !isempty(duty_users(d, mm.opts)) ? DataFrame(dcols) : nothing
    return (; update_taxrev!, gspd, gspdvar, dutysplit, dutyrec, tariffrev, dutyframe)
end

"Budget indexation options and the debt feedback, checked."
function _dyn_indexation(dc)
    (; dyn, bal, mm, nagent) = dc
    current_idx = dyn.indexation == :current
    check_option(dyn.current_residual, :current_residual)
    check_option(dyn.budget_accel, :budget_accel)
    dyn.current_rtol > 0 || refuse("current_rtol must be positive")
    hasmethod(dyn.export_demand, Tuple{String,Int}) ||
        refuse("export_demand takes (region, period), one scale per exporting region")
    realg = deficit_closure_of(mm.opts) === :real
    debtfb = debt_feedback_of(mm.opts, dyn) === :path
    dyn.debt_feedback === :auto && !debtfb && mm.opts.fiscal === :deficit &&
        dyn.debt_accumulation === :deviation && any(!iszero, dyn.debt_interest) &&
        any(dyn.debt_feedback_speed .<= dyn.debt_interest) && @warn "the debt coupon \
        reaches debt_feedback_speed, the fiscal reaction, so debt_feedback = :auto steers \
        nothing and the debt is unbounded" maxlog = 1
    # the deficit falls by a share of last period's deviation stock, solved within the period
    steer_th = [_perreg(dyn.debt_feedback_speed, i) for i in 1:nagent]
    steer, steer_tol = zeros(nagent), zeros(nagent)
    steer_q = Ref{Union{Nothing,Matrix{Float64}}}(nothing)
    # the measured lagged returns, and each past period's steer they act on
    steer_lags, steer_past = Ref{Vector{Matrix{Float64}}}(Matrix{Float64}[]), Vector{Float64}[]
    dsteer(i) = steer[i]
    realg && dyn.capital_accum && !debtfb && @warn "deficit_closure = :real with \
        capital_accum has no debt feedback, so public saving compounds into investment" maxlog = 1
    current_idx && realg && dyn.current_residual == :government &&
        refuse("current_residual = :government holds the government budget at base prices, \
            which deficit_closure = :real solves in real terms; choose :investment or \
            :consumption")
    bal && current_idx && dyn.current_residual == :government &&
        refuse("current_residual = :government holds the government budget at base \
            prices, which fiscal = :balanced pins in real terms; choose :investment \
            or :consumption")
    return (; current_idx, debtfb, dsteer, steer, steer_th, steer_q, steer_tol, steer_lags,
              steer_past)
end

"Depreciation, the imputed capital stock and ownership."
function _dyn_capital(dc)
    (; dyn, d, R, pub, pb, mm, inv_regional, inv_ret, M, Rg, ext, npool, pool_of) = dc
    dyn.capital_base isa Symbol && check_option(dyn.capital_base, :capital_base)
    check_option(dyn.capital_growth, :capital_growth)
    # the stock is the capital the sectors rent, a natural resource's rent apart
    kcap = capital_cells(d, mm.opts)
    dyn.depreciation === :data && dyn.capital_base === :cfc &&
        refuse("depreciation = :data with capital_base = :cfc reproduces \
            capital_base = :rental, so the pair adds nothing; choose one")
    depr::Vector{Float64} = dyn.depreciation isa Symbol ?
        (check_option(dyn.depreciation, :depreciation);
         all(iszero, d.cfc0) && refuse("depreciation = :data needs cfc0, absent from \
             this dataset");
         [(Jd = sectors_in(d, ri);
           _per_base(_perreg(dyn.capital_user_cost, ri) * sum(d.cfc0[Jd]), sum(kcap[Jd]),
                     () -> "the capital consumption of $(Rg[ri])")) for ri in 1:R]) :
        dyn.depreciation isa AbstractVector ? _region_vec(dyn.depreciation, R) :
        fill(Float64(dyn.depreciation), R)
    if dyn.depreciation === :data
        zr = [d.regions[ri] for ri in 1:R if all(iszero, d.cfc0[sectors_in(d, ri)])]
        msg = "depreciation = :data finds no cfc0 for $(join(zr, ", ")), so their depreciation \
            rate is zero; give the rates by region"
        isempty(zr) || @warn msg _id = msg maxlog = 1
    end
    # two of the stock imputations divide by the rate, so zero is admissible only elsewhere
    (dyn.capital_base in (:investment_ratio, :cfc) ? all(>(0), depr) : all(>=(0), depr)) &&
        all(<(1), depr) || refuse("depreciation rates must lie in [0, 1), and above zero \
            where capital_base divides by them")
    # the loading is each region's own net benchmark investment over its own imputed stock
    ibud = pub ? pb : public_budgets(d, mm.opts)
    ibase, irel = ibud.i, ibud.di
    kbase::Vector{Float64} = dyn.capital_base === :investment_ratio ?
        [(ibase[ri] - irel[ri]) / max(depr[ri], 1e-9) for ri in 1:R] :
        dyn.capital_base === :cfc ?
        (all(iszero, d.cfc0) && refuse("capital_base = :cfc needs cfc0, absent from \
             this dataset");
         [(Jd = sectors_in(d, ri); sum(d.cfc0[Jd]) / max(depr[ri], 1e-9)) for ri in 1:R]) :
        dyn.capital_base === :rental ?
        [(Jd = sectors_in(d, ri);
          sum(kcap[Jd]) / max(_perreg(dyn.capital_user_cost, ri), 1e-9)) for ri in 1:R] :
        _region_vec(dyn.capital_base, R)
    kload = [_per_base(ibase[ri], kbase[ri],
                       () -> "the investment of $(Rg[ri]) on its capital stock")
             for ri in 1:R]
    krel = [_per_base(irel[ri], kbase[ri], () -> "the relocated investment of $(Rg[ri])")
            for ri in 1:R]
    # the benchmark is a growth path at the rate its own flows imply
    kgrow = dyn.capital_growth === :balanced ? kload .- krel .- depr : zeros(R)
    if dyn.capital_accum
        all(>(0), kbase) ||
            refuse("capital_accum needs a positive imputed stock, and \
                $(join(d.regions[kbase .<= 0], ", ")) has none under this capital_base")
        all(<=(1), kload) || @warn "the capital loading factor exceeds one in \
            $(join(d.regions[kload .> 1], ", ")); the base year replaces the whole stock"
        all(>(0), 1 .+ kgrow) ||
            refuse("the implied capital growth rate is $(minimum(kgrow)) in \
                $(d.regions[argmin(kgrow)]), at or below minus one; lower the \
                depreciation rate, or set capital_growth = :none")
    end
    # the benchmark share of the gross return that is capital consumption, zero without it
    cfcsh = [_cfcsh(d, mm.opts, ri) for ri in 1:R]
    # capital consumption at replacement cost on the benchmark stock
    cfcb = dyn.capital_accum ? depr .* kbase : [sum(d.cfc0[sectors_in(d, ri)]) for ri in 1:R]
    nocfc = [d.regions[ri] for ri in 1:R if all(iszero, d.cfc0[sectors_in(d, ri)])]
    # a table without cfc0 anywhere is said once, at load
    if ext && (dyn.capital_consumption === :rental || !dyn.capital_accum) &&
       0 < length(nocfc) < R
        msg = "capital_consumption = :$(dyn.capital_consumption) finds no cfc0 for \
            $(join(nocfc, ", ")), so net product there deducts nothing"
        @warn msg _id = msg maxlog = 1
    end
    ownw = ownership_matrix(d, mm.opts)
    evolve = mm.opts.new_capital_ownership == :saving
    ownsplit = evolve || !(ownw ≈ Matrix{Float64}(I, R, R))
    evolve && !dyn.capital_accum &&
        refuse("new_capital_ownership = :saving allocates new capital, and \
            capital_accum = false forms none")
    evolve && inv_regional && inv_ret &&
        refuse("new_capital_ownership = :saving credits the host under a regional pool, and \
            investment_allocation = :returns moves the base across regions; set one of them")
    if ownsplit
        for r in 1:R, x in 1:R
            set_value!(M[:OWN][Rg[r], Rg[x]], ownw[r, x])
        end
    end
    if mm.opts.return_investment === :replacement
        for (ri, r) in enumerate(Rg)
            set_value!(M[:IRE][r], _perreg(dyn.inv_return_elast, ri))
            set_value!(M[:IAD][r], _perreg(dyn.investment_adj_speed, pool_of(ri)))
            set_value!(M[:IXL][r], 1.0)
        end
    end
    anchored = mm.opts.new_capital_financing === :anchored
    return (; depr, kload, krel, kgrow, cfcsh, ownw, evolve, kbase, cfcb, anchored,
              W0 = copy(ownw), fs0 = zeros(R), fs0set = falses(npool))
end

"Capital income and the price-level anchor."
function _dyn_anchor(dc)
    (; R, ownw, pool, corp, kapf0, mm, pub, pb, d, nb, dyn, bal, fis_par, fis_ls, current_idx,
       prop, lalpha, lgamma, cfg, M, Rg, gu, labstock, cbud, freeon, frent) = dc
    kinc = zeros(R)                        # the period's capital income, filled before use
    # property income received from abroad less that paid out, at the period's rentals
    netprop(ri) = sum(ownw[ri, x] * kinc[x] for x in 1:R) - kinc[ri]
    # the corporate share of the grandfathered value is retained as its capital income is
    kret(ri, x) = (w = ownw[ri, x] * corp.kappa[x] * corp.sc[x];
                   freeon ? w * kinc[x] / kapf0[x] + w * frent(x) : w * kinc[x] / kapf0[x])
    csavr(ri) = pool ? sum(kret(ri, x) for x in 1:R) : 0.0
    held = pub ?
        (fiscal_scope_of(mm.opts) == :regional ?
         all(abs.(pb.gdef .- pb.dg) .> ANCHOR_DEFICIT_FLOOR .* pb.g) :
         abs(sum(pb.gdef .- pb.dg)) > ANCHOR_DEFICIT_FLOOR * sum(pb.g)) :
        abs(d.govdef0) > ANCHOR_DEFICIT_FLOOR * nb.g
    pins = index_pinned(d, mm.opts)
    # a nominal wage curve fixes the level as an external account or a scale peg does
    pinned = pins || _labour_anchors(mm, lalpha, lgamma, cfg.by_skill)
    # a rule that writes the deficit each period makes it endogenous, so it anchors nothing
    gp = dyn.gdef_path
    # a baseline's addition to the held deficit keeps it a sum of money, which anchors as held
    heldanch = bal && (gp === nothing || gp isa AbstractShift && gp.user === nothing) &&
               dyn.debt_target === nothing && held
    lagged = dyn.indexation == :lagged
    slack(p) = !p && (dyn.anchor === :strict || (mm.opts.price_anchor === :index && lagged) ||
                      !heldanch)
    unanchored = slack(pinned)
    ancb = haskey(MPSGE.object_dict(M), :ANC)
    cres = dyn.current_residual
    # :auto takes the anchor scale wherever it can hold the level, else the investment residual
    idx = current_idx && (cres === :index ||
                          (cres === :auto && ancb && dyn.anchor === :require && !pinned))
    active = ancb && dyn.anchor === :require && (lagged ? unanchored : idx && !pinned)
    ancb && set_value!(M[:ANCW], active ? 1.0 : 0.0)
    use_resid = !(idx && active) && (slack(pins) || (!pins && bal && !(fis_par && !fis_ls)))
    # the residual the budget fixed point holds at base value; :auto resolved
    bresid = cres === :auto ? (idx && active ? :index : :investment) : cres
    cres === :index && !(current_idx && active) && refuse("current_residual = :index needs the \
        anchor scale, which this run does not activate; set indexation = :current, price_anchor = \
        :index and anchor = :require, or choose another residual")
    _stock_investment(mm.opts) && current_idx && use_resid && bresid === :investment &&
        refuse("the base-valued residual is the investment budget, which return_investment = \
            :$(mm.opts.return_investment) sets from the stock; set current_residual = :index, \
            :consumption or :government")
    !prop && bal && mm.opts.fiscal_instrument == :tc && current_idx && !pins && !(idx && active) &&
        dyn.current_residual != :consumption &&
        refuse("fiscal_instrument = :tc under indexation = :current on a table whose closure \
            pins no price index diverges through the consumer price; set \
            current_residual = :consumption")
    lagged && dyn.anchor !== :off && dyn.n_periods > 1 && unanchored && !active &&
        refuse("indexation = :lagged prices the budget rules off last period's prices, and \
            this closure pins no price index, so the level drifts and biases the real \
            results too. " * (dyn.anchor === :strict ? "anchor = :strict refuses the anchor \
            scale. " : "") * "Set price_anchor = :index, indexation = :current, an external \
            anchor or a lending target, or anchor = :off to accept the drift")
    mm.opts.external.numeraire == :wage && ancb && !active &&
        !(regional_fsav(mm.opts) && mm.opts.external.target == :none) &&
        refuse("external numeraire = :wage names the index the anchor scale pegs, and this \
            run leaves the scale inactive; use numeraire = :cpi")
    # under the active scale the rule's flows out of the stocks keep their own value
    cbsplit = active && !prop
    cbcol = haskey(MPSGE.object_dict(M), :CBX)
    cbx(ri, X, p, t) = X * (dyn.migration_demand === :scaled ? labstock(ri) : 1.0) * gu[ri] *
                       (1 - dc.dyn.epsilon(Rg[ri], t)) * p
    cbrule, cbflow = zeros(R), zeros(R)
    function setcons!(ri, Ct, C, p, t; lag = 1.0)
        cbrule[ri] = cbud(ri, cbsplit ? C : Ct, p, t; lag)
        cbflow[ri] = cbsplit ? cbx(ri, Ct - C, p, t) : 0.0
        # without a column of their own the flows ride the budget over the solved scale
        set_value!(M[:CBUD][Rg[ri]], !cbsplit || cbcol ? cbrule[ri] :
                                     cbrule[ri] + cbflow[ri] / value(M[:ANC]))
        cbsplit && cbcol && set_value!(M[:CBX][Rg[ri]], cbflow[ri])
        return
    end
    # the level a run under anchor = :off leaves free, which the period refusals note
    adrift = lagged && dyn.anchor === :off && unanchored
    adrift && dyn.n_periods > 1 && dyn.debt_target !== nothing &&
        dyn.debt_target_base === :target_holding && refuse("debt_target_base = :target_holding \
            needs next period's nominal product pinned, which this closure leaves to drift; set \
            anchor = :require, indexation = :current, or a closure that pins a price index")
    return (; kinc, netprop, csavr, use_resid, active, bresid, cbsplit, cbcol, cbx, cbrule,
              cbflow, setcons!, adrift)
end

"Anticipated receipts and the government under-delivery residual."
function _dyn_fiscal_residual(dc)
    (; nagent, pub, M, Rg, pb, nb, R, fscope, mm, active, asc) = dc
    trv = zeros(nagent)
    carbprev, carbant, gdef_rule = zeros(nagent), zeros(nagent), zeros(nagent)
    payprev, payant = zeros(nagent), zeros(nagent)
    kapprev, kapant = zeros(nagent), zeros(nagent)
    ftxprev, ftxant = zeros(nagent), zeros(nagent)
    dcl = deficit_closure_of(mm.opts)
    realised, realg = dcl === :realised, dcl === :real
    gsolve = realised || realg
    # the rule is written apart where the anchor scales it, the netted rest stays at value
    ancsplit = active && !gsolve
    gdefvar(i) = pub ? M[:GDEF][Rg[i]] : M[:GDEF]
    grule(i) = pub ? M[:GRULE][Rg[i]] : M[:GRULE]
    gscaled = haskey(MPSGE.object_dict(M), :ANC) && !gsolve
    gdefval(i) = gscaled ? _anc(mm) * value(grule(i)) + value(gdefvar(i)) : value(gdefvar(i))
    # a rule a continued run left split folds back into the deficit it ended on
    if gscaled && !ancsplit
        for i in 1:nagent
            set_value!(gdefvar(i), value(gdefvar(i)) + value(grule(i)))
            set_value!(grule(i), 0.0)
        end
    end
    ftxsc = zeros(nagent)       # the lagged-known transfer the scaled rule carries
    gval(i) = pub ? value(M[:GA][Rg[i]]) : value(M[:GA])
    gtar(i) = value(pub ? M[:GSC][Rg[i]] : M[:GSC])
    pgv(i) = pub ? value(M[:PG][Rg[i]]) : value(M[:PG])
    gbase(i) = pub ? pb.g[i] : nb.g
    # government under-delivery per agent, in value units
    fisres() = [(gtar(i) - gval(i)) * pgv(i) * gbase(i) for i in 1:(pub ? R : 1)]
    # one national instrument answers only for the summed residual
    fisdev(res) = pub && fscope == :regional ?
        maximum(abs(res[i]) / max(gbase(i) * asc(i), 1e-6) for i in eachindex(res)) :
        abs(sum(res)) / max(sum(gbase(i) * asc(i) for i in eachindex(res)), 1e-6)
    return (; trv, carbprev, carbant, gdef_rule, payprev, payant, kapprev, kapant, ftxprev,
              ftxant, gdefvar, grule, gdefval, realised, realg, gsolve, ancsplit, ftxsc, fisres,
              fisdev)
end

"Price and release lags, the external target and labour lags."
function _dyn_lags(dc)
    @boxed (; keep_external, mm, nagent, S, Rg, pub, R, M, d, pb, nb, cfg, dyn, tyb, tyd, bshr,
              payf0, l0_r, blkbase) = dc
    # ROW demand expressions are loop-invariant; building them per period is O(n^2)
    rowdem = keep_external ? row_exports(mm) : Dict{String,Any}()
    pg_lag, pinv_lag, pnv_lag = ones(nagent), ones(nagent), ones(nagent)
    pfx_prev = Ref(1.0)
    blkp_lag = [ones(length(bl)) for (_, bl) in blkbase]
    # each funding agent's released cells at the price it sells at, on PDV/PD via _pdv
    function relpx(i, ri)
        p = _pdv(mm, i, ri)
        p === nothing && error("released cell $(S[i]) in $(Rg[ri]) has no priced variety")
        return p
    end
    # one element type whatever the variety, so the reads over them compile once
    C = Tuple{Any,Float64}
    relcells(v, m) = pub ?
        Vector{C}[C[(relpx(i, ri), -v[i, ri]) for i in eachindex(S) if v[i, ri] < 0]
                  for ri in 1:R] :
        (net = vec(sum(v, dims = 2)); x = national_import_release(m);
         Vector{C}[[C[(M[:PD][S[i]], -net[i]) for i in eachindex(S) if net[i] < 0];
                    C[(M[:PFX], x) for _ in 1:1 if x > 0]]])
    relq = (g = relcells(d.gov_r, d.m_g0), i = relcells(d.inv_r, d.m_i0),
            n = relcells(d.invnt_r, d.m_n0))
    relv(cells) = sum(value(p) * v for (p, v) in cells; init = 0.0)
    # lag init is benchmark prices, so the release at its own lagged prices starts at D
    relg_lag = pub ? copy(pb.dg) : [nb.dg]
    reli_lag = pub ? copy(pb.di) : [nb.di]
    reln_lag = pub ? copy(pb.dn) : [nb.dn]
    tgt = mm.opts.external.target
    resd = cfg.resd
    # the investment scale meets an open table's target in every region, the residual too
    allt = mm.opts.investment !== :budget && keep_external
    NRGd = tgt == :none ? String[] : [r for r in Rg if r != resd || allt]
    ca0d = tgt == :none ? Float64[] : ca_benchmark(d, mm.opts)
    gdpn0, gdpn_prev = ones(R), ones(R)   # nominal income GDP, scale of the :gdp_share target
    needgdpn = tgt == :gdp_share || dyn.debt_target !== nothing || dyn.gdef_share !== nothing ||
               dyn.ca_share !== nothing
    nvsc = ones(pub ? R : 1)              # inventory scale, the previous real output index
    bur0 = benefit_ur0(d, mm.opts)
    mur0 = aggregate_ur0(d, mm.opts)
    fiscb = (tyb = tyb, tyd = tyd, bshr = bshr, payf0 = payf0, brule = mm.opts.benefit_rule)
    ur_prev = Dict(Rg[ri] => bur0[ri] for ri in 1:R)
    wbill_prev = Dict(Rg[ri] => l0_r[ri] for ri in 1:R)
    return (; rowdem, pg_lag, pinv_lag, pnv_lag, pfx_prev, blkp_lag, relq, relv, relg_lag, reli_lag,
              reln_lag, tgt,
              NRGd, ca0d, gdpn0, gdpn_prev, needgdpn, nvsc, mur0, fiscb, ur_prev, wbill_prev)
end

"Production-side product: the period's flows, their value at given prices, and the chain."
function _dyn_product(dc)
    @boxed (; dyn, mm, M, d, S, nS, R, Rg, pub, bshare, keep_external, miv, tgn, tin, gorig, iorig,
              tyeff, tceff, pubeff, glegs, ilegs, nlegs, natshare, natfx, osc, carb, ets, etsaux,
              etsnrm, cbout, fuelled, fuelpass!, fuelvq, has_cbam, hhfuel, hhlevy, hhkg, IVR, ext,
              sacc, eosc, auxkg, glev, govkg, alloc, freev, freesh, booknet) = dc
    cdcache = Dict{Any,Vector{Any}}()      # compensated-demand expressions, built once
    links = Dict{Any,Vector{Int}}()        # the varieties and composites each activity buys
    market = dyn.gdp_valuation == :market
    tau(t) = t ./ (1 .- t)
    # per buying region, the benchmark rate on consumption, government and investment goods
    taus = hcat(tau(d.tc0), pub ? tau(d.tg0) : fill(tau(tgn), R),
                pub ? tau(d.ti0) : fill(tau(tin), R))
    cx = carb || ets
    # duties on purchases and the household fuel levy are product taxes, which factor cost nets
    dut = !isempty(mm.opts.tariff) || has_cbam || !isempty(mm.opts.import_duty) || hhfuel && hhlevy
    nodu = _no_duty(nS, R, mm.opts)
    # a subsidy on output per unit of the levy's base, which factor cost adds back
    obsub, ebsub = alloc in (:output_based, :refunded), alloc === :emissions_based
    subrate(j) = (v = freev(j)) == 0 ? 0.0 : v / eosc(j)
    # emissions-based: the sector's specific rates less its share, on output and fuel alike
    ebr(j, c) = ebsub ? c * (1 - freesh(j)) : c
    "The final-demand, production tax, specific carbon and duty rates, at the solve."
    prodrates() =
        (hcat(tau([tceff(r) for r in Rg]),
              pub ? tau([pubeff(d.tg0[x], Rg[x]) for x in 1:R]) : fill(tau(pubeff(tgn, Rg[1])), R),
              pub ? tau([pubeff(d.ti0[x], Rg[x]) for x in 1:R]) : fill(tau(pubeff(tin, Rg[1])), R)),
         [tyeff(j) for j in 1:nS],
         [(c = !cx ? 0.0 : (q = auxkg(j)) !== nothing ? q * cbout[j] :
               value(M[:CTAX][S[j]]) * d.x0[j];
           obsub || booknet ? c - subrate(j) : ebr(j, c)) for j in 1:nS],
         [(c = !fuelled ? 0.0 : (q = auxkg(j)) !== nothing ? q : value(M[:CFUEL][S[j]]);
           ebr(j, c)) for j in 1:nS],
         dut ? _duty_rates(dc) : nodu)
    fx(a, lv) = keep_external ? _cdq(cdcache, a, M[:PFX], true) * lv : 0.0
    "Output legs, variety purchases, imports and taxed final purchases at the solve."
    function prodflows()
        buys! = _origin_flows(mm, cdcache, links)
        Oq, Z, mq = zeros(nS, R), zeros(nS, nS), zeros(nS)
        for j in 1:nS
            a = M[:Y][S[j]]; lv = value(a)
            if mm.cet === nothing
                Oq[j, d.region_of[j]] = d.x0[j] * lv
            else
                for r in 1:R
                    mm.cet.dest[j, r] > 0 &&
                        (Oq[j, r] = _cdq(cdcache, a, M[:PDR][mm.cet.ix[(j, r)]], false) * lv)
                end
            end
            buys!(view(Z, :, j), a, lv, d.region_of[j])
            keep_external && d.imp0[j] > 0 &&
                (mq[j] = d.imp0[j] * value(M[miv[j] ? :MIA : :Y][S[j]]))
        end
        # an unnested national activity's goods sit in the first buyer column, shared by bshare
        F, Fm = zeros(nS, R, 3), zeros(R, 3)
        acts = mm.opts.les ? [(M[:HT][k], r, 1) for ((_, r), k) in _ht_pairs(mm)] :
                             [(M[:CA][Rg[r]], r, 1) for r in 1:R]
        pub ? append!(acts, [(M[k == 2 ? :GA : :IA][Rg[r]], r, k) for r in 1:R, k in 2:3]) :
              append!(acts, [(M[k == 2 ? :GA : :IA], 1, k)
                             for (k, lg) in ((2, glegs), (3, ilegs)) if lg === nothing])
        for (a, r, k) in acts
            lv = value(a)
            buys!(view(F, :, r, k), a, lv, r)
            Fm[r, k] += fx(a, lv)
        end
        for (k, sym, lg) in ((2, :GA, glegs), (3, :IA, ilegs))
            (pub || lg === nothing) && continue
            for (i, r, e) in lg
                F[i, r, k] += _value(e)
            end
            Fm[:, k] .+= natfx === nothing ? fx(M[sym], value(M[sym])) .* natshare(lg, sym) :
                         value.(natfx[sym])
        end
        # the carbon levies' bases: output on its benchmark scale, and carbon bought as fuel
        os = cx ? [eosc(j) for j in 1:nS] : zeros(nS)
        fuelled && fuelpass!()
        # inventories, for their duty and the spending side, and the household's levied fuel
        Fn, Fnm = zeros(nS, R), zeros(R)
        for r in (pub && (dut || ext && sacc) ? IVR : Int[])
            a = M[:NVA][Rg[r]]; lv = value(a)
            buys!(view(Fn, :, r), a, lv, r)
            Fnm[r] += fx(a, lv)
        end
        # a national agent's nested legs; its import content stays national, as unnested
        if nlegs !== nothing && (dut || ext && sacc)
            for (i, r, e) in nlegs
                Fn[i, r] += _value(e)
            end
        end
        return (; Oq, Z, mq, F, Fm, os, fq = fuelled ? copy(fuelvq) : zeros(nS), Fn, Fnm,
                  hk = dut ? [hhkg(r) for r in 1:R] : zeros(R),
                  gk = dut && glev ? [govkg(r) for r in 1:R] : zeros(R))
    end
    "Variety prices by buying region, import prices and the forex price at the solve."
    prodprices() =
        ([(c = _pdv(mm, i, r); c === nothing ? 0.0 : value(c)) for i in 1:nS, r in 1:R],
         [keep_external ? value(M[:PFX]) * value(M[:PWM][S[j]]) : 1.0 for j in 1:nS],
         keep_external ? value(M[:PFX]) : 1.0)
    "Each sector's output value over its destination legs at variety prices P."
    prodout(fl, P) = [sum(P[j, x] * fl.Oq[j, x] for x in 1:R) for j in 1:nS]
    "Each sector's value added, at basic prices or factor cost, at given prices and tax rates."
    function prodsect(fl, P, pm, ty = d.ty0, co = bench.co, cf = bench.cf, du = bench.du)
        ov = prodout(fl, P)
        # at factor cost the carbon levies leave too, at their specific rates on their bases
        net(j) = !cx ? ov[j] * (1 - ty[j]) :
                 ov[j] * (1 - ty[j]) - co[j] * fl.os[j] - cf[j] * fl.fq[j]
        # the buyer pays the duty on what it buys, so the input costs carry it
        dz = dut ? _duty_int(d, fl, P, pm, du) : zeros(nS)
        return [(market ? ov[j] : net(j)) -
                sum(P[i, d.region_of[j]] * fl.Z[i, j] for i in 1:nS) - pm[j] * fl.mq[j] - dz[j]
                for j in 1:nS]
    end
    "Value added and, at market prices, final product taxes per region at given prices and rates."
    function prodval(fl, corig, P, pm, pfx, tfd = taus, ty = d.ty0, co = bench.co,
                     cf = bench.cf, du = bench.du)
        va = zeros(R)
        vs = prodsect(fl, P, pm, ty, co, cf, du)
        for j in 1:nS
            va[d.region_of[j]] += vs[j]
        end
        market || return va
        # every duty is raised where bought, a final one inside the base of the final taxes
        df = dut ? _duty_final(fl, P, du) : zeros(R, 4)
        if dut
            dz = _duty_int(d, fl, P, pm, du)
            va .+= vec(sum(df, dims = 2)) .+ [sum(dz[sectors_in(d, x)]) for x in 1:R]
        end
        tx = [tfd[x, k] * (sum(P[i, x] * fl.F[i, x, k] for i in 1:nS) + pfx * fl.Fm[x, k] +
                           df[x, k]) for x in 1:R, k in 1:3]
        # the household's fuel levy is inside its spending, so the consumption tax falls on it
        dut && (tx[:, 1] .+= (1 .+ tfd[:, 1]) .* du.hh .* fl.hk)
        # the government's levy on output is inside its price, which its own wedge then taxes
        lv = dut && glev ? (1 .+ tfd[:, 2]) .* du.hh .* fl.gk : nothing
        lv === nothing || (tx[:, 2] .+= pub ? lv : sum(lv) .* natshare(glegs, :GA))
        for (k, lg) in ((2, glegs), (3, ilegs))
            pub || lg !== nothing || (tx[:, k] .= bshare .* sum(tx[:, k]))
        end
        return va .+ (dyn.tax_attribution == :consuming ? vec(sum(tx, dims = 2)) :
                      [sum(tx[x, 1] * corig[r, x] + tx[x, 2] * gorig[r, x] +
                           tx[x, 3] * iorig[r, x] for x in 1:R) for r in 1:R])
    end
    # benchmark prices, and origin shares and carbon rates filled in period one
    bench = (P = ones(nS, R), pm = ones(nS), pfx = 1.0, c = zeros(R, R), co = zeros(nS),
             cf = zeros(nS), du = _no_duty(nS, R, mm.opts))
    # last period's prices, rates, origin shares and nominal values, and the linked volumes
    chain = (P = ones(nS, R), pm = ones(nS), pfx = Ref(1.0), tfd = copy(taus), ty = copy(d.ty0),
             co = zeros(nS), cf = zeros(nS), c = zeros(R, R), vn = zeros(R), g = zeros(R),
             wg = Ref(0.0), du = _no_duty(nS, R, mm.opts))
    # each sector's linked value added and output, and their last nominal values
    schain = (va = zeros(nS), go = zeros(nS), van = zeros(nS), gon = zeros(nS))
    return (; cdcache, prodflows, prodprices, prodrates, prodval, prodsect, prodout, bench, chain,
              schain)
end

"Output frames and the status row writer."
function _dyn_frames(dc)
    (; debt, nfa, bal, inc_t, fis_pay, fis_kap, fis_par, ext, dyn, fis_itr, mm, sacc) = dc
    agg = DataFrame(period = Int[], gdp = Float64[], consumption = Float64[],
                    government = Float64[], investment = Float64[],
                    inventories = Float64[], exports = Float64[], imports = Float64[],
                    co2 = Float64[], ev = Float64[])
    reg = DataFrame(period = Int[], region = String[], gdp = Float64[],
                    income = Float64[], consumption = Float64[], savings = Float64[],
                    employment = Float64[], heads = Float64[], hours = Float64[],
                    wage = Float64[],
                    rental = Float64[], unemployment = Float64[],
                    mig_scale = Float64[], cpi = Float64[],
                    consumer_price = Float64[], output_price = Float64[], government = Float64[],
                    investment = Float64[], inventories = Float64[],
                    exports = Float64[], imports = Float64[], co2 = Float64[],
                    ev = Float64[], debt = Float64[], nfa = Float64[])
    # the instrument's column is named by its unit, so no reader differences across forms
    fcol = !bal ? nothing : inc_t || fis_pay || fis_kap || fis_itr ? :fiscal_rate :
           fis_par ? :fiscal_lump_sum : :fiscal_scale
    fcol === nothing || (reg[!, fcol] = Float64[])
    ext && for c in (:tax_revenue, :deficit, :capital, :net_product, :gni,
                     :co2_footprint, :investment_volume, :investment_price, :foreign_savings)
        reg[!, c] = Float64[]
    end
    # a region's net lending where it has a row of its own, the equity flow where it is booked
    ext && mm.opts.public_agents === :regional && (reg[!, :net_lending] = Float64[])
    ext && dyn.nfa_basis === :current_account && (reg[!, :equity_flow] = Float64[])
    sacc && (reg[!, :gdp_nominal] = Float64[]; reg[!, :household_energy] = Float64[])
    sacc && mm.opts.capital_market === :national &&
        (reg[!, :capital_income_inflow_nominal] = Float64[])
    sacc && ext && mm.opts.public_agents === :regional &&
        (reg[!, :gdp_nominal_expenditure] = Float64[])
    sacc && ext && for c in _regional_accounts(mm.opts.public_agents === :regional)
        reg[!, c] = Float64[]
    end
    sacc && ext && for c in AGG_ACCOUNTS
        agg[!, c] = Float64[]
    end
    sect = DataFrame(period = Int[], sector = String[], output = Float64[],
                     price = Float64[], co2 = Float64[])
    sacc && for c in SECTOR_ACCOUNTS
        sect[!, c] = Float64[]
    end
    # under LES the household's goods by sector and its income over committed spending by region
    ext && mm.opts.les && for c in LES_SECTOR_COLUMNS
        sect[!, c] = Float64[]
    end
    ext && mm.opts.les && (reg[!, :supernumerary_income] = Float64[])
    # the household's direct emissions apart, where factors move them or the gases are reported
    (mm.opts.emission_factors || dyn.gas_accounts) && (reg[!, :household_co2] = Float64[])
    # the government's direct CO2 the cap leaves out, so a reader can take it off the total
    mm.opts.government_carbon === :outside && (reg[!, :government_co2] = Float64[])
    dyn.gas_accounts && for c in _gas_names(mm.d), df in (agg, reg, sect)
        df[!, c] = Float64[]
    end
    # each sector's permit price, its free permits in kg and their value, where they are given
    _free_built(mm.opts) && for c in FREE_COLUMNS
        sect[!, c] = Float64[]
    end
    # and each cell the household buys: its quantity, the committed part and its price
    hcell = ext && (mm.opts.les || mm.dsh !== nothing) ?
        DataFrame(period = Int[], sector = String[], region = String[],
                  consumption = Float64[], committed = Float64[], price = Float64[],
                  basic_price = Float64[], purchaser_price = Float64[], content = Float64[],
                  content_basic_price = Float64[], content_purchaser_price = Float64[]) : nothing
    # the price column: the LES goods' own, which carry their taxes, else the variety's
    hcell === nothing ||
        metadata!(hcell, "price", mm.opts.les ? :purchasers : :basic; style = :note)
    # and each good a final user buys, under demand shifters
    fcell = ext && mm.dsh !== nothing ?
        DataFrame(period = Int[], user = Symbol[], region = String[], sector = String[],
                  purchase = Float64[], price = Float64[], purchaser_price = Float64[],
                  release = Float64[]) :
        nothing
    skill = DataFrame(period = Int[], region = String[], skill = String[],
                      employment = Float64[], heads = Float64[], hours = Float64[],
                      wage = Float64[], unemployment = Float64[], labour_scale = Float64[])
    # the units of the aggregate frame, so a reader can refuse what it cannot difference
    stat = DataFrame(period = Int[], status = String[], units = String[], solves = Int[],
                     budget_iters = Int[], budget_resid = Float64[],
                     budget_worst = String[], fiscal_iters = Int[],
                     fiscal_resid = Float64[], ets_iters = Int[], ets_resid = Float64[])
    # the segment whose cap is met worst, where the build has segments
    segs = !isempty(mm.opts.ets_segments)
    segs && (stat[!, :ets_worst] = String[])
    # the steer's steps, gaps first and last over the tolerance, noise, twin and steps taken
    steered = _steer_measured(mm.opts, dyn)
    steered && (stat[!, :steer_steps] = Int[]; stat[!, :steer_gap] = Float64[];
                stat[!, :steer_noise] = Float64[]; stat[!, :twin_status] = String[];
                stat[!, :steer_first_gap] = Float64[]; stat[!, :steer_shift] = Vector{Float64}[])
    # the foreign rate in force, the own root's departure where read again, and the steps on it
    up = _nfa_rereads(mm.opts, dyn, mm.d) ? nfa_rate_update_of(dyn) : :benchmark
    reread, state = up in (:regime, :state), up === :state
    reread && (stat[!, :nfa_rate] = Float64[]; stat[!, :nfa_departure] = Float64[])
    state && (stat[!, :nfa_steps] = Int[]; stat[!, :nfa_residual] = Float64[])
    # extended: a reading's tolerance on departure and residual, its noise and a fit's error
    reread && ext && (stat[!, :nfa_tol] = Float64[])
    # the anchor scale the period solved at, one where none is built
    ext && (stat[!, :anchor_scale] = Float64[])
    # the polishes a period took, where a polish tolerance is given
    pol = dyn.polish_tol !== nothing
    pol && (stat[!, :polishes] = Int[])
    pushstat!(t, st, ps) = push!(stat, merge(
        (period = t, status = string(st), units = string(dyn.agg_units), solves = ps.solves,
         budget_iters = ps.budget_iters, budget_resid = ps.budget_resid,
         budget_worst = ps.budget_worst, fiscal_iters = ps.fiscal_iters,
         fiscal_resid = ps.fiscal_resid, ets_iters = ps.ets_iters,
         ets_resid = ps.ets_resid),
        segs ? (ets_worst = ps.ets_worst,) : (;),
        steered ? (steer_steps = ps.steer_steps, steer_gap = ps.steer_gap,
                   steer_noise = ps.steer_noise, twin_status = ps.twin_status,
                   steer_first_gap = ps.steer_first_gap, steer_shift = ps.steer_shift) : (;),
        reread ? (nfa_rate = ps.nfa_rate, nfa_departure = NaN) : (;),
        state ? (nfa_steps = 0, nfa_residual = NaN) : (;),
        reread && ext ? (nfa_tol = NaN,) : (;),
        ext ? (anchor_scale = _anc(mm),) : (;),
        pol ? (polishes = ps.polishes,) : (;)))
    return (; agg, reg, fcol, sect, skill, stat, pushstat!, hcell, fcell)
end
