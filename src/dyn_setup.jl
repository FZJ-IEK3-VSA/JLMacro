# run_dynamics, setup: options, state and the rules the period loop reads.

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
    # the world volume under the chain, the sum of the additive regional volumes otherwise
    aggb = dyn.agg_gdp_basis !== :auto ? dyn.agg_gdp_basis : !prodgdp ? :expenditure_market :
           chained ? :world_chain : :regional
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
    dyn.income_tax_rate isa Symbol && dyn.income_tax_rate !== :data &&
        refuse("unknown income_tax_rate $(dyn.income_tax_rate)")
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
    for (rr, c) in (dyn.closure isa Symbol ? () : dyn.closure)
        rr in d.regions || refuse("closure names region $rr, absent from this dataset")
        check_option(c, :closure)
    end
    _check_options(mm.opts, dyn, d)
    prop = mm.opts.household === :propensity
    ftxaux = prop || mm.opts.benefit_timing === :current
    return (; ext, tyb, tyd, bshr, prop, ftxaux, prodgdp, chained, aggb)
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
        isempty(pin) || refuse("under a pinned nominal wage the additive migration signal \
            reads a slump's deflation as attraction, and the wage is pinned in \
            $(join(pin, ", ")); set mig_signal = :harris_todaro, give the wage curve a \
            positive beta or sigma there, or set mig_wage_elast = 0")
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
    return (; lax, NSK, lalpha, lgamma, l0_r, l0k, n0k, lab_cet, cellprod, keep_external, miv,
              pop, pop_s, gu)
end

"Public agents and the fiscal instrument flags, checked."
function _dyn_public(dc)
    (; cfg, dyn, d, mm, Rg, prop) = dc
    pub = cfg.pub
    dyn.gdp_side == :expenditure && !pub &&
        refuse("gdp_side = :expenditure needs a government, an investor and an inventory \
            agent per region to spend in it; set public_agents = :regional")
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

"Debt, foreign assets, investment pools and government scaling."
function _dyn_finance(dc)
    (; dyn, nagent, R, sav_r, Rg, d, csav_r, pub, bshare, mm, Yinc, prop) = dc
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
    spend_signal && !nfb && @warn "nfa_feedback = :auto builds no spending out of the foreign \
        stock under nfa_spending_entry = :signal, so the stock is unsteered; set nfa_feedback = \
        :consumption with nfa_feedback_speed = :import_share or a rate, or set \
        nfa_spending_entry = :budget" maxlog = 1
    # a measured rate is set once the setup can no longer refuse
    mu = nfb && dyn.nfa_feedback_speed !== :measured ? nfa_feedback_speeds(mm, dyn) : zeros(R)
    # spending out of the foreign stock, deflated as the interest on it is
    nfaspend(ri, pc) = mu[ri] * (nfa_nom ? nfa[ri] / pc : nfa[ri])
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
    live_r = [sav_r[r] + csav_r[r] > 1e-9 * d.bhi_r[ri] for (ri, r) in enumerate(Rg)]
    member = dyn.pool_members === :all ? trues(R) : live_r
    pool_savings(p) = inv_regional ? sav_r[Rg[p]] + csav_r[Rg[p]] :
        sum(sav_r[Rg[ri]] + csav_r[Rg[ri]] for ri in 1:R if member[ri]; init = 0.0)
    inv_scale_prev = ones(npool)
    inv_scale = ones(npool)
    savings_ema = [pool_savings(p) for p in 1:npool]
    pool_live = inv_regional ? live_r : [pool_savings(1) > 1e-9 * sum(d.bhi_r)]
    base_savings = max.(savings_ema, 1e-9)
    dead = [Rg[ri] for ri in 1:R if !live_r[ri]]
    dyn.investment_closure == :keynesian && !isempty(dead) &&
        @warn "no positive benchmark saving in $(join(dead, ", ")), left out of the keynesian \
            pool; a pool with no member keeps its investment scale at one" maxlog = 1
    gov_regional = mm.opts.gov_scaling == :regional
    base_gov_income = gov_regional ? max.(d.bhi_r, 1e-9) :
                      fill(max(sum(d.bhi_r), 1e-9), nagent)
    gov_scale(ri) = 1 + _perreg(dyn.gov_income_elasticity, ri) *
                    ((gov_regional ? Yinc[Rg[ri]] + d.wedge_r[ri] :
                      sum(Yinc[r] for r in Rg) + sum(d.wedge_r)) / base_gov_income[ri] - 1)
    # the period-one fit, the last period's drivers, those of the last reading and its state
    nfa_fit, nfa_drivers, nfa_regime, nfa_read = (Ref{Any}(nothing) for _ in 1:4)
    nfa_update = Ref(_nfa_rereads(mm.opts, dyn, d))
    return (; debt, gdef0, debtint, nfa, tb0, cpi0, nl0, eq0, savn_prev, nfaint, nfa_nom, intrec,
              govint, dint, nfb, nfaspend, spend_signal, int_signal, nfamu = mu, inv_regional,
              nfa_fit, nfa_drivers, nfa_regime, nfa_read, nfa_update,
              npool, pool_of, member, pool_savings, inv_scale_prev, inv_scale, savings_ema,
              pool_live, base_savings, gov_scale)
end

"Every refusal the options alone decide, which the run and the Monte Carlo pre-checks share."
function _check_options(opts, dyn, d)
    _check_household(opts, dyn, d)
    _check_investment(opts, dyn, d)
    _check_blocks(opts, dyn, d)
    _check_steer(opts, dyn, d)
    _check_nfa(opts, dyn, d)
    _check_measurement(opts, dyn, d)
    _check_flow_budget(opts, d)
    _check_tax_floor(opts, d)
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
    dyn.indexation === :current && dyn.current_residual === :government && refuse("current_residual \
        = :government holds the government budget at base prices, which debt_feedback = :path \
        steers on the debt; choose :investment or :consumption")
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

const POLICY_PATHS = (:tariff, :import_duty, :payroll_tax, :capital_tax, :gdef_path, :ets_cap)

"Refuse the measurements' settings where no measurement reads them."
function _check_measurement(opts, dyn, d)
    check_option(dyn.measurement_paths, :measurement_paths)
    check_option(dyn.measurement_hold, :measurement_hold)
    dflt = DynOptions()
    meas = _steer_measured(opts, dyn) || _nfa_measured(opts, dyn)
    dyn.measurement_paths === dflt.measurement_paths ||
        meas && any(getfield(dyn, f) !== nothing for f in POLICY_PATHS) ||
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

"Keywords of `dyn` for the measurements' copies: reset paths, and their own settings at defaults."
function _unshocked(dyn)
    dflt = DynOptions()
    keep = dyn.measurement_paths === :policies ? (:ca_path, :debt_target, POLICY_PATHS...) :
           (:ca_path, :debt_target)
    reset(f) = fieldtype(DynOptions, f) in (Function, Union{Nothing,Function}) && f ∉ keep ||
               f in (:measurement_paths, :measurement_hold, :nfa_rate_update)
    return Dict{Symbol,Any}(f => reset(f) ? getfield(dflt, f) : getfield(dyn, f)
                            for f in fieldnames(DynOptions))
end

"A copy of mm set up for each run in `dyns`, the base first, the last from displaced starts."
function _copies(mm, dyns; hold = false, hold_debt = false, noise = false, assets = true)
    # the base records its capital and debt paths and every perturbed copy is held on them
    kp = hold ? Any[] : nothing
    dp = hold_debt ? Vector{Float64}[] : nothing
    # the copies of one measurement warn of their drift once between them
    tok = Ref(false)
    cs = [_start_run(deepcopy(mm), dy; capital_path = kp, debt_path = dp, assets, role = :copy,
                     report = tok) for dy in dyns]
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
        _period!(c, t) || error("$what is measured on copies of the model, and one of them \
            solved only $(t - 1) periods; $fix")
    end
    return
end

"Each copy's `read` of its regional frame so far, less the base's."
function _diffs(cs, read)
    ys = [read(c.reg) for c in cs]
    return reduce(hcat, [y .- ys[1] for y in ys[2:end]])
end

"Response of `read` to each `perturb(dyn, j)` over `k`, less its base, on copies of mm."
function _response(mm, dyn, k, perturb, read, what, fix)
    cs = _copies(mm, [dyn; [perturb(dyn, j) for j in 1:k]])
    foreach(t -> _step!(cs, t, what, fix), 1:dyn.n_periods)
    return _diffs(cs, read)
end

"Responses to `perturb(dyn, j, x)` at the steps x = √tol·s_j and 2x, and the first steps."
function _two_step(mm, dyn, s, perturb, read, what, fix)
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* s
    k = length(s)
    D = _response(mm, dyn, 2k, (dy, j) -> j <= k ? perturb(dy, j, h[j]) :
                                               perturb(dy, j - k, 2 * h[j - k]), read, what, fix)
    return D[:, 1:k], D[:, (k + 1):(2k)], h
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
                    :debt_steer_offset => :none, :report_detail => dflt.report_detail))
    # with the coupon off and no foreign rate there is no interest to place
    all(iszero, dyn.nfa_interest) && (kw[:interest_entry] = dflt.interest_entry)
    nested(d0) = DynOptions(; kw..., debt0 = pub ? d0 : d0[1])
    # an opening stock of x / θ in agent k's debt steers x in period 2
    put(k, x) = nested([i == k ? x / th[k] : 0.0 for i in 1:n])
    what, fix = "the debt steer's return", "set debt_steer_offset = :none"
    T = dyn.n_periods
    R = length(mm.d.regions)
    stocks(rg) = pub ? rg.debt : rg.debt[1:R:end]
    function lags(D)
        Dt(t) = D[((t - 1) * n + 1):(t * n), :]
        # each period's increment on the steers θ∘D of the periods before it
        return _deconvolve([Dt(m + 2) .- Dt(m + 1) for m in 0:(size(D, 1) ÷ n - 2)],
                           [th .* Dt(m + 1) for m in 0:(size(D, 1) ÷ n - 2)])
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
    return (; q, err = e)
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
        return mu === :measured ? _measured_speeds(mm, dyn) : _import_share_speeds(mm, dyn)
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
                    :nfa_feedback => :consumption, :nfa_rate_weights => dflt.nfa_rate_weights,
                    :nfa_rate_map => dflt.nfa_rate_map, :nfa_target_speed => dflt.nfa_target_speed,
                    :debt_feedback => fb, :debt0 => 0.0))
    # the steer acts alike in every probe, and unsteered nothing reads its speed
    fb === :path ? (kw[:debt_steer_offset] = :none) :
                   (kw[:debt_feedback_speed] = dflt.debt_feedback_speed)
    nested(x0, mu) = DynOptions(; kw..., nfa0 = x0, nfa_feedback_speed = mu)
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
    D1, D2, h = _two_step(mm, base, s, (_, j, x) -> put(j, x), stock,
                          "the foreign-stock spending rate", "give the rates")
    (A0, J), (B0, K) = map(((D1, h), (D2, 2 .* h))) do (D, x)
        a = D[:, 1:n] ./ permutedims(x[1:n])
        a0 = zs ? [a -a[:, 1]] : a
        (a0, D[:, (n + 1):end] ./ permutedims(x[(n + 1):end]) .- a0)
    end
    impact(mu) = A0[1:n, 1:n] .+ (J * Diagonal(mu) * B)[1:n, :]
    return (; J, impact, err = max(opnorm(A0 - B0), opnorm(J - K)), nB = opnorm(B))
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
                 hold_debt = true, noise = true,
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
        return (; J = B * A[1][:, (n + 1):end], companion = comp(A[1:K]),
                companion2 = comp(A2[1:K]), companionn = comp(An[1:K]), err = maximum(e),
                order = K)
    end
end

"Smallest scale on [0, kmax] at which `root` reaches `target`, scanned at spacing err / L."
function _first_scale(root, rerr, target, kmax, L, err)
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
    return _first_scale(root, rerr, target, 1 / maximum(w), L, err) .* w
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
    # the steer's runs spend the foreign stock at the measured rate
    dflt = DynOptions()
    sdyn = nfa === nothing ? dyn :
           _with(dyn; nfa_feedback_speed = nfa, nfa_rate_weights = dflt.nfa_rate_weights,
                 nfa_rate_map = dflt.nfa_rate_map, nfa_target_speed = dflt.nfa_target_speed,
                 nfa_rate_update = dflt.nfa_rate_update)
    return (; nfa, fit, steer = _steer_measured(mm.opts, dyn) ? _steer_returns(mm, sdyn) : nothing)
end

"Set the measured rate, its fit and the steer return; the rate read again needs a falling fit."
function _measure!(dc, measured)
    (; mm, dyn, nfamu, steer_q, steer_tol, nfa_fit, nfa_update) = dc
    up = nfa_rate_update_of(dyn)
    m = measured === nothing ? _measurements(mm, dyn) : measured
    m.nfa === nothing || (nfamu .= m.nfa)
    haskey(m, :fit) && (nfa_fit[] = m.fit)
    f = nfa_fit[]
    nfa_update[] && f === nothing && refuse("nfa_rate_update = :$up reads the foreign \
        rate again on the measurement's fit, and the measurement given carries none; give one \
        from _measurements, or set nfa_rate_update = :benchmark")
    nfa_update[] && !(f.slope < 0) && refuse("nfa_rate_update = :$up steps \
        the foreign rate towards the target root along the root's slope in the rate, and the \
        root does not fall in the scale at the period-one rate; set nfa_rate_update = :benchmark")
    m.steer === nothing && return m
    steer_q[] = m.steer.q
    steer_tol .= steer_tolerance(mm, m.steer)
    return m
end

"The unsteered twin a steered run solves each period, held on the run's own record."
function _twin(dc, tmm)
    (; mm, dyn, nfamu, capital_path, debt_path) = dc
    dflt = DynOptions()
    nfa = _nfa_measured(mm.opts, dyn) ? copy(nfamu) : nothing
    # the twin follows the run's rate, so it reads none itself
    tdyn = _with(dyn; debt_steer_offset = :none, measurement_paths = dflt.measurement_paths,
                 measurement_hold = dflt.measurement_hold,
                 nfa_rate_update = nfa === nothing ? dyn.nfa_rate_update : :benchmark)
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
                       :phils, :phic, :tariff, :import_duty, :gdef_path, :cbam_price, :ets_cap,
                       :return_path, :wint, :pfx)

# the drivers period one applies; the others apply from period two, period one at the benchmark
const PERIOD_ONE_DRIVERS = (:payroll_tax, :capital_tax, :carbon_price, :carbon_price_hh, :tariff,
                            :import_duty, :cbam_price)

"Every driver's value that period t applies under `dyn`, on the index sets it reads them on."
function _driver_values(dc, dyn, t)
    (; d, mm, Rg, S, capset) = dc
    o = mm.opts
    base = t == 1 ? DynOptions(; _unshocked(dyn)...) : dyn
    rg, sec = ((r,) for r in Rg), ((s,) for s in S)
    on = (; xi = rg, epsilon = rg, lref = rg, delta = rg, carbon_price_hh = rg,
          export_demand = rg, income_spillover = rg, mig_inflow = rg, payroll_tax = rg,
          capital_tax = rg, caps = ((s,) for s in S if s in capset), carbon_price = sec,
          phil = sec, phik = sec, phim = sec, lref_sector = sec, pwm = sec,
          lref_skill = ((r, k) for r in Rg for k in d.skills),
          phils = ((s, k) for s in S for k in d.skills),
          phic = o.cell_productivity ? ((S[i], S[j]) for (i, j) in keys(mm.phic)) :
                 ((s, s) for s in S),
          tariff = keys(o.tariff), import_duty = ((s,) for s in keys(o.import_duty)),
          gdef_path = ((a,) for a in (o.public_agents === :regional ? Rg : [""])),
          cbam_price = ((),), ets_cap = ((),), return_path = rg,
          wint = ((r, k) for r in Rg for k in d.skills), pfx = ((),))
    v = Float64[]
    for f in DRIVER_FIELDS
        g = getfield(f in PERIOD_ONE_DRIVERS ? dyn : base, f)
        g === nothing || append!(v, (Float64(g(x..., t)) for x in on[f]))
    end
    return v
end

"`dyn` with every path held at its value in period t."
function _frozen(dyn, t)
    held(g) = (h = _Fn(g); (a...) -> h(a[1:(end - 1)]..., t))
    return _with(dyn; (f => held(getfield(dyn, f))
                       for f in (DRIVER_FIELDS..., :ca_path, :debt_target)
                       if getfield(dyn, f) !== nothing)...)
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
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r[1:n]
    m = 2n + 2
    # the copies steer without the return, as the period-one probes do, and so need no twin
    tw = steer_twin[]
    steer_twin[] = nothing
    cs = try
        [deepcopy(dc) for _ in 1:(m * length(shifts))]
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

"Read the own root again where the drivers settle on a new regime, or under `:state` stocks move."
function _nfa_reread!(dc, t)
    (; nfa_fit, nfa_drivers, nfa_regime, nfamu, steer_twin, stat, dyn) = dc
    f = nfa_fit[]
    v = _driver_values(dc, dyn, t)
    prev, nfa_drivers[] = nfa_drivers[], v
    # the regime the rate is measured at is that of the measurement's own paths
    t == 1 && (nfa_regime[] = _driver_values(dc, DynOptions(; _unshocked(dyn)...), 1))
    if nfa_rate_update_of(dyn) === :state
        _nfa_state!(dc, t, f, v, prev) || return
    else
        t < dyn.n_periods && isequal(v, prev) && !isequal(v, nfa_regime[]) || return
        nfa_regime[] = v
        r, e = only(_fork_root(dc, f.order))
        stat[end, :nfa_departure] = r - f.target
        abs(r - f.target) > f.rerr + e || return
        nfamu .= max.(nfamu .+ (f.target - r) / f.slope .* f.w, 0.0)
    end
    tw = steer_twin[]
    tw === nothing || (tw.nfamu .= nfamu)
    return
end

"Read the root where the drivers settle or the stocks leave the last reading's, else follow them."
function _nfa_state!(dc, t, f, v, prev)
    (; d, dyn, nfa, nfa_regime, nfa_read, nfamu) = dc
    R = length(d.regions)
    # the period-one measurement reads the benchmark's zero stocks, and its window has elapsed
    t == 1 && (nfa_read[] = (; next = 1, F = zeros(R), k = maximum(nfamu), slope = f.slope,
                             g = zeros(R)))
    a = nfa_read[]
    moved = t >= a.next && any(abs.(nfa .- a.F) .> sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r)
    if t < dyn.n_periods && isequal(v, prev) && (!isequal(v, nfa_regime[]) || moved)
        nfa_regime[] = v
        nfa_read[] = _nfa_read!(dc, t, f, copy(nfa), nfa .- a.F)
        return true
    end
    any(!iszero, a.g) || return false
    nfamu .= clamp(a.k - dot(a.g, nfa .- a.F) / a.slope, 0.0, 1 / maximum(f.w)) .* f.w
    return true
end

"Root, sensitivity and stepped scale of a reading at period t from stocks Ft, moved by dF since."
function _nfa_read!(dc, t, f, Ft, dF)
    (; d, nfamu, stat) = dc
    kmax = 1 / maximum(f.w)
    shift = any(abs.(dF) .> sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r)
    rs = _fork_root(dc, f.order; shifts = shift ? (nothing, dF) : (nothing,))
    r, e = rs[1]
    stat[end, :nfa_departure] = r - f.target
    g = shift && abs(rs[2][1] - r) > e + rs[2][2] ? (rs[2][1] - r) / dot(dF, dF) .* dF :
        zeros(length(dF))
    k0 = maximum(nfamu)
    k, slope, best, since, steps = k0, f.slope, (; k = k0, r, e), 0, 0
    # the secant meets an affine root in 2 steps (Gay 1979, n = 1), so 2 that fail to lower it end
    while abs(best.r - f.target) > f.rerr + best.e && since < 2
        k1 = clamp(k + (f.target - r) / slope, 0.0, kmax)
        k1 == k && break
        r1, e1 = only(_fork_root(dc, f.order; mu = k1 .* f.w))
        steps += 1
        g1 = (r1 - r) / (k1 - k)
        abs(r1 - r) > e + e1 && g1 < 0 && (slope = g1)
        better = abs(r1 - f.target) < abs(best.r - f.target) - (best.e + e1)
        since = better ? 0 : since + 1
        better && (best = (; k = k1, r = r1, e = e1))
        k, r, e = k1, r1, e1
    end
    res = best.r - f.target
    stat[end, :nfa_steps] = steps
    stat[end, :nfa_residual] = res
    abs(res) > f.rerr + best.e && @warn "period $t: the foreign rate read again leaves its own \
        root $res from the target after $steps steps, outside the reading's error \
        $(f.rerr + best.e)" maxlog = 1
    best.k == k0 || (nfamu .= best.k .* f.w)
    return (; next = t + f.order, F = Ft, k = best.k, slope, g)
end

"Payroll, capital, transfer and product-tax receipts."
function _dyn_receipts(dc)
    (; mm, d, l0_r, M, Rg, pub, R, pb, g_base, fis_kap, fscope, ctg, corpf0, bal, S, nb,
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
    kaprate(ri) = kapactive ? value(fis_kap && fscope != :regional ? M[:TKX] : M[:TKX][Rg[ri]]) : 0.0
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
    tgn = pub ? 0.0 : sum(public_take(d.tg0, d.gov_r, d.m_g0)) / max(nb.g, 1e-9)
    tin = pub ? 0.0 : sum(public_take(d.ti0, d.inv_r, d.m_i0)) / max(nb.i, 1e-9)
    # a nested national activity's purchases per block or wrapper nest, built once
    glegs = national_blocks(mm.opts, :government) ? national_legs(mm, :GA, d.gov_r) : nothing
    ilegs = national_blocks(mm.opts, :investment) ? national_legs(mm, :IA, d.inv_r) : nothing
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
    function natshare(legs, sym)
        legs === nothing && return bshare
        v = zeros(R)
        for (i, r, e) in legs
            v[r] += value(M[:PD][S[i]]) * value(e)
        end
        natfx === nothing || (v .+= value(M[:PFX]) .* value.(natfx[sym]))
        return v ./ sum(v)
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
              rationrent, tgn, tin, glegs, ilegs, natshare, ivol, blkbase, natfx)
end

"Carbon receipts, emissions, the household budget, the re-solve stamp and the snapshot."
function _dyn_carbon(dc)
    (; mm, M, fis_kap, fscope, Rg, d, R, dyn, S, nS, osc, l0k, n0k, pop_s, pop, gu, pub, pb,
       g_base, tceff, pubwedge) = dc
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
    hhlevy = mm.opts.carbon_hh && mm.opts.carbon_revenue == :government
    chh = zeros(R)                         # household levy state, nominal per region
    hhfuel = mm.opts.household_emissions === :fuel
    hlegs = hhfuel ? household_legs(mm) : [Tuple{Float64,Any}[] for _ in 1:R]
    gdir = hhfuel ? gov_direct(d) : zeros(R)
    # the household's CO2 on the fuel legs it buys; the government's follows its activity
    hhkg(ri) = sum(k * value(q) for (k, q) in hlegs[ri]; init = 0.0)
    govkg(ri) = gdir[ri] * value(pub ? M[:GA][Rg[ri]] : M[:GA])
    hht() = !mm.opts.carbon_hh ? 0.0 : !hhfuel ? sum(d.co2_hh) :
            sum(hhkg(ri) + govkg(ri) for ri in 1:R)
    hhtax(ri) = hhfuel && hhlevy ? value(M[:CHHP][Rg[ri]]) * hhkg(ri) : 0.0
    hrev(ri) = chh[ri] + hhtax(ri)
    CBK = cbam_cells(d, mm.opts)
    has_cbam = !isempty(CBK)
    etsnrm = ets ? ets_norm(d, mm.opts) : 1.0
    dyn.ets_cap === nothing || ets ||
        refuse("ets_cap drives the ETS permit cap, which carbon = $(mm.opts.carbon) \
            does not build; set carbon = :ets")
    cdq(a, c) = cd_in(a, c) * value(a)
    cbout = carbon_out(d, mm.opts)
    ccarb = mm.opts.carbon_levy == :fuel ? fuel_content(d) : zeros(0, 0)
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
    # one pass over the levied legs, so every reader indexes the sector instead of filtering
    function fuelpass!()
        fill!(fuelvq, 0.0)
        fill!(fuelvr, 0.0)
        for (w, j, q) in fcells
            x = w * value(q)
            fuelvq[j] += x
            fuelvr[j] += (etsaux ? value(M[:ETSP]) / etsnrm : value(M[:CFUEL][S[j]])) * x
        end
        return nothing
    end
    # both levies are specific, so neither set of receipts moves with the output price
    carbtax(J) = !(carb || ets) ? 0.0 :
        (fuelpass!();
         (etsaux ? value(M[:ETSP]) / etsnrm * sum(cbout[j] * osc(j) for j in J; init = 0.0) :
          sum(value(M[:CTAX][S[j]]) * d.x0[j] * osc(j) for j in J; init = 0.0)) +
         sum(fuelvr[j] for j in J; init = 0.0))
    emis() = (fuelpass!();
              sum(cbout[j] * osc(j) for j in eachindex(S); init = 0.0) + sum(fuelvq) + hht())
    carbrev(J) = mm.opts.carbon_revenue == :government ? carbtax(J) : 0.0
    hhcarb(ri) = mm.opts.carbon_revenue == :household ? carbtax(sectors_in(d, ri)) : 0.0
    # the migration-compounded stock feeding the period's labour endowment
    labstock(ri) = dyn.migration === :by_skill ? (sum(n0k[ri]) > 0 ?
        sum(n0k[ri] .* pop_s[ri, :]) / sum(n0k[ri]) :
        sum(l0k[ri] .* pop_s[ri, :]) / sum(l0k[ri])) : pop[ri]
    # anticipated receipts net off the budget so total spending follows the rule
    function cbud(ri, Ct, p, t)
        popf = dyn.migration_demand === :scaled ? labstock(ri) : 1.0
        # the carrier's shock, which a read of the foreign rate holds in its copies
        cb = Ct * popf * gu[ri] * (1 - dc.dyn.epsilon(Rg[ri], t)) * p - hhcarb(ri)
        cb > 0 || error("period $t: $(Rg[ri])'s consumption budget is not positive; the \
            anticipated household carbon receipts ($(hhcarb(ri))) exhaust it, or epsilon \
            has reached one")
        return cb
    end
    # the carbon share of an agent's tax revenue, under the same incidence split
    carbsplit(ri) = !pub ? carbrev(1:nS) + sum(hrev, 1:R) :
        mm.opts.tax_incidence == :source_region ? carbrev(sectors_in(d, ri)) + hrev(ri) :
        (carbrev(1:nS) + sum(hrev, 1:R)) * pb.g[ri] / g_base
    constax_hh(rs) = sum(tceff(r) * (_cbud(mm, r) + hhcarb(findfirst(==(r), Rg))) for r in rs)
    constax(rs) = constax_hh(rs) + sum(pubwedge(r) for r in rs)
    return (; carb, ets, etsaux, stamp!, pars, xs, snap, snap!, cbase, hhlevy, chh, CBK,
              has_cbam, etsnrm, cdq, cbout, ccarb, fuelled, impc, fuelvq, fuelpass!, carbtax,
              emis, carbrev, hhcarb, labstock, cbud, carbsplit, constax_hh, constax, hhfuel,
              hhkg, govkg, hhtax, hrev)
end

"Duty receipts and the tax-revenue refresh."
function _dyn_duties(dc)
    (; mm, Rg, cdq, M, S, nS, d, pub, IVR, dyn, miv, has_cbam, etsaux, etsnrm, CBK, cbase,
       prodtax, constax, carbrev, hrev, paysplit, kapsplit, ctxval, R, payrev, kaprev, pb,
       g_base, nagent, glegs, ilegs) = dc
    "Value of the duty-bearing purchases of origin i by region rbi's scoped nests."
    function dutybase(i, rbi)
        c = _pdv(mm, i, rbi)
        c === nothing && return 0.0
        rbn = Rg[rbi]
        sc = arm_scope(mm.opts)
        natq(legs) = legs === nothing ? 0.0 :
            sum(value(e) for (ii, r, e) in legs if ii == i && r == rbi; init = 0.0)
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
                   (national_nested(mm.opts, :investment) ? natq(ilegs) : 0.0)))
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
        if has_cbam && (p = etsaux ? value(M[:ETSP]) / etsnrm : value(M[:CBAMP])) != 0
            for (i, rbi) in CBK
                Rg[rbi] in rs || continue
                tot += p * cbase[i] / d.x0[i] * dutybase(i, rbi)
            end
        end
        return tot
    end
    dutyq = dyn.tariff_revenue == :recycle &&
            (!isempty(mm.opts.tariff) || has_cbam || !isempty(mm.opts.import_duty))
    function update_taxrev!(tv)
        if !pub
            tv[1] = prodtax(1:nS) + constax(Rg) + carbrev(1:nS) + sum(hrev, 1:R) +
                    sum(_ftx(mm, x) for x in Rg) + paysplit(1) + kapsplit(1) +
                    sum(ctxval(x) for x in 1:R) +
                    (dutyq ? tariffrev(Rg) : 0.0)
        elseif mm.opts.tax_incidence == :source_region
            for ri in 1:R
                tv[ri] = prodtax(sectors_in(d, ri)) + constax((Rg[ri],)) +
                         carbrev(sectors_in(d, ri)) + hrev(ri) + payrev(ri) + kaprev(ri) +
                         ctxval(ri) +
                         _ftx(mm, Rg[ri]) +
                         (dutyq ? tariffrev((Rg[ri],)) : 0.0)
            end
        else
            tot = prodtax(1:nS) + constax(Rg) + carbrev(1:nS) + sum(hrev, 1:R) +
                  sum(_ftx(mm, x) for x in Rg) + sum(ctxval(x) for x in 1:R) +
                  sum(payrev(x) for x in 1:R) + sum(kaprev(x) for x in 1:R) +
                  (dutyq ? tariffrev(Rg) : 0.0)
            for ri in 1:R
                tv[ri] = tot * pb.g[ri] / g_base
            end
        end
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
    return (; update_taxrev!, gspd, gspdvar, dutysplit, dutyrec)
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
    return (; current_idx, debtfb, dsteer, steer, steer_th, steer_q, steer_tol)
end

"Depreciation, the imputed capital stock and ownership."
function _dyn_capital(dc)
    (; dyn, d, R, pub, pb, mm, inv_regional, inv_ret, M, Rg, ext, npool, pool_of) = dc
    dyn.capital_base isa Symbol && check_option(dyn.capital_base, :capital_base)
    check_option(dyn.capital_growth, :capital_growth)
    dyn.depreciation === :data && dyn.capital_base === :cfc &&
        refuse("depreciation = :data with capital_base = :cfc reproduces \
            capital_base = :rental, so the pair adds nothing; choose one")
    depr::Vector{Float64} = dyn.depreciation isa Symbol ?
        (dyn.depreciation === :data || refuse("unknown depreciation $(dyn.depreciation)");
         all(iszero, d.cfc0) && refuse("depreciation = :data needs cfc0, absent from \
             this dataset");
         [(Jd = sectors_in(d, ri); _perreg(dyn.capital_user_cost, ri) *
           sum(d.cfc0[Jd]) / max(sum(d.kd0[Jd]), 1e-9)) for ri in 1:R]) :
        dyn.depreciation isa AbstractVector ? _region_vec(dyn.depreciation, R) :
        fill(Float64(dyn.depreciation), R)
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
          sum(d.kd0[Jd]) / max(_perreg(dyn.capital_user_cost, ri), 1e-9)) for ri in 1:R] :
        _region_vec(dyn.capital_base, R)
    kload = [ibase[ri] / max(kbase[ri], 1e-9) for ri in 1:R]
    krel = [irel[ri] / max(kbase[ri], 1e-9) for ri in 1:R]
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
    cfcsh = [_cfcsh(d, ri) for ri in 1:R]
    # capital consumption at replacement cost on the benchmark stock
    cfcb = dyn.capital_accum ? depr .* kbase : [sum(d.cfc0[sectors_in(d, ri)]) for ri in 1:R]
    nocfc = [d.regions[ri] for ri in 1:R if all(iszero, d.cfc0[sectors_in(d, ri)])]
    ext && dyn.capital_consumption === :replacement && !dyn.capital_accum &&
        0 < length(nocfc) < R && @warn "capital_consumption = :replacement finds no cfc0 for \
            $(join(nocfc, ", ")), so net product there deducts nothing" maxlog = 1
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
       prop, lalpha, lgamma, cfg, M, Rg, gu, labstock, cbud) = dc
    kinc = zeros(R)                        # the period's capital income, filled before use
    # property income received from abroad less that paid out, at the period's rentals
    netprop(ri) = sum(ownw[ri, x] * kinc[x] for x in 1:R) - kinc[ri]
    csavr(ri) = pool ? sum(ownw[ri, x] * corp.kappa[x] * corp.sc[x] * kinc[x] / kapf0[x]
                           for x in 1:R) : 0.0
    held = pub ?
        (fiscal_scope_of(mm.opts) == :regional ?
         all(abs.(pb.gdef .- pb.dg) .> ANCHOR_DEFICIT_FLOOR .* pb.g) :
         abs(sum(pb.gdef .- pb.dg)) > ANCHOR_DEFICIT_FLOOR * sum(pb.g)) :
        abs(d.govdef0) > ANCHOR_DEFICIT_FLOOR * nb.g
    pins = index_pinned(d, mm.opts)
    # a nominal wage curve fixes the level as an external account or a scale peg does
    pinned = pins || _labour_anchors(mm, lalpha, lgamma, cfg.by_skill)
    # a rule that writes the deficit each period makes it endogenous, so it anchors nothing
    heldanch = bal && dyn.gdef_path === nothing && dyn.debt_target === nothing && held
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
    cres === :index && !(current_idx && active) && refuse("current_residual = :index holds the \
        price level with the anchor scale, which this run does not activate; set indexation = \
        :current, price_anchor = :index and anchor = :require on a closure that pins no other \
        index, or choose another residual")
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
    function setcons!(ri, Ct, C, p, t)
        cbrule[ri] = cbud(ri, cbsplit ? C : Ct, p, t)
        cbflow[ri] = cbsplit ? cbx(ri, Ct - C, p, t) : 0.0
        # without a column of their own the flows ride the budget over the solved scale
        set_value!(M[:CBUD][Rg[ri]], !cbsplit || cbcol ? cbrule[ri] :
                                     cbrule[ri] + cbflow[ri] / value(M[:ANC]))
        cbsplit && cbcol && set_value!(M[:CBX][Rg[ri]], cbflow[ri])
        return
    end
    # the level a run under anchor = :off leaves free, which the period refusals note
    adrift = lagged && dyn.anchor === :off && unanchored
    return (; kinc, netprop, csavr, use_resid, active, bresid, cbsplit, cbcol, cbx, cbrule,
              cbflow, setcons!, adrift)
end

"Anticipated receipts and the government under-delivery residual."
function _dyn_fiscal_residual(dc)
    (; nagent, pub, M, Rg, pb, nb, R, fscope, mm, active) = dc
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
        maximum(abs(res[i]) / max(gbase(i), 1e-6) for i in eachindex(res)) :
        abs(sum(res)) / max(sum(gbase(i) for i in eachindex(res)), 1e-6)
    return (; trv, carbprev, carbant, gdef_rule, payprev, payant, kapprev, kapant, ftxprev,
              ftxant, gdefvar, grule, gdefval, realised, realg, gsolve, ancsplit, ftxsc, fisres,
              fisdev)
end

"Price and release lags, the external target and labour lags."
function _dyn_lags(dc)
    (; keep_external, mm, nagent, S, Rg, pub, R, M, d, pb, nb, cfg, dyn, tyb, tyd, bshr,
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
    relcells(v) = pub ?
        [[(relpx(i, ri), -v[i, ri]) for i in eachindex(S) if v[i, ri] < 0] for ri in 1:R] :
        (net = vec(sum(v, dims = 2));
         [[(M[:PD][S[i]], -net[i]) for i in eachindex(S) if net[i] < 0]])
    relq = (g = relcells(d.gov_r), i = relcells(d.inv_r), n = relcells(d.invnt_r))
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
    needgdpn = tgt == :gdp_share || dyn.debt_target !== nothing
    nvsc = ones(pub ? R : 1)              # inventory scale, the previous real output index
    bur0 = benefit_ur0(d, mm.opts)
    mur0 = aggregate_ur0(d, mm.opts)
    fiscb = (tyb = tyb, tyd = tyd, bshr = bshr, payf0 = payf0, brule = mm.opts.benefit_rule)
    ur_prev = Dict(Rg[ri] => bur0[ri] for ri in 1:R)
    wbill_prev = Dict(Rg[ri] => l0_r[ri] for ri in 1:R)
    regional = regional_fsav(mm.opts)
    # Mirrors _incomes' fsav: the residual absorbs the levers under :fixed_savings.
    fsav(r) = !regional ? 0.0 :
              r != resd ? value(M[:FSAV][r]) :
              mm.opts.external.balance == :fixed_rer && keep_external ? 0.0 :
              -sum(value(M[:FSAV][x]) for x in Rg if x != resd)
    return (; rowdem, pg_lag, pinv_lag, pnv_lag, pfx_prev, blkp_lag, relq, relv, relg_lag, reli_lag,
              reln_lag, tgt,
              NRGd, ca0d, gdpn0, gdpn_prev, needgdpn, nvsc, mur0, fiscb, ur_prev, wbill_prev, fsav)
end

"Production-side product: the period's flows, their value at given prices, and the chain."
function _dyn_product(dc)
    (; dyn, mm, M, d, S, nS, R, Rg, pub, bshare, keep_external, miv, tgn, tin, gorig,
       iorig, tyeff, tceff, pubeff, glegs, ilegs, natshare, natfx) = dc
    cdcache = Dict{Any,Vector{Any}}()      # compensated-demand expressions, built once
    links = Dict{Any,Vector{Int}}()        # the varieties and composites each activity buys
    market = dyn.gdp_valuation == :market
    tau(t) = t ./ (1 .- t)
    # per buying region, the benchmark rate on consumption, government and investment goods
    taus = hcat(tau(d.tc0), pub ? tau(d.tg0) : fill(tau(tgn), R),
                pub ? tau(d.ti0) : fill(tau(tin), R))
    "The same final-demand rates and the production tax rates, effective at the solve."
    prodrates() =
        (hcat(tau([tceff(r) for r in Rg]),
              pub ? tau([pubeff(d.tg0[x], Rg[x]) for x in 1:R]) : fill(tau(pubeff(tgn, Rg[1])), R),
              pub ? tau([pubeff(d.ti0[x], Rg[x]) for x in 1:R]) : fill(tau(pubeff(tin, Rg[1])), R)),
         [tyeff(j) for j in 1:nS])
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
                F[i, r, k] += value(e)
            end
            Fm[:, k] .+= natfx === nothing ? fx(M[sym], value(M[sym])) .* natshare(lg, sym) :
                         value.(natfx[sym])
        end
        return (; Oq, Z, mq, F, Fm)
    end
    "Variety prices by buying region, import prices and the forex price at the solve."
    prodprices() =
        ([(c = _pdv(mm, i, r); c === nothing ? 0.0 : value(c)) for i in 1:nS, r in 1:R],
         [keep_external ? value(M[:PFX]) * value(M[:PWM][S[j]]) : 1.0 for j in 1:nS],
         keep_external ? value(M[:PFX]) : 1.0)
    "Value added and, at market prices, final product taxes per region at given prices and rates."
    function prodval(fl, corig, P, pm, pfx, tfd = taus, ty = d.ty0)
        va = zeros(R)
        for j in 1:nS
            r = d.region_of[j]
            ov = sum(P[j, x] * fl.Oq[j, x] for x in 1:R)
            va[r] += (market ? ov : ov * (1 - ty[j])) -
                     sum(P[i, r] * fl.Z[i, j] for i in 1:nS) - pm[j] * fl.mq[j]
        end
        market || return va
        tx = [tfd[x, k] * (sum(P[i, x] * fl.F[i, x, k] for i in 1:nS) + pfx * fl.Fm[x, k])
              for x in 1:R, k in 1:3]
        for (k, lg) in ((2, glegs), (3, ilegs))
            pub || lg !== nothing || (tx[:, k] .= bshare .* sum(tx[:, k]))
        end
        return va .+ (dyn.tax_attribution == :consuming ? vec(sum(tx, dims = 2)) :
                      [sum(tx[x, 1] * corig[r, x] + tx[x, 2] * gorig[r, x] +
                           tx[x, 3] * iorig[r, x] for x in 1:R) for r in 1:R])
    end
    # benchmark prices and consumption origin shares, the latter filled in period one
    bench = (P = ones(nS, R), pm = ones(nS), pfx = 1.0, c = zeros(R, R))
    # last period's prices, rates, origin shares and nominal values, and the linked volumes
    chain = (P = ones(nS, R), pm = ones(nS), pfx = Ref(1.0), tfd = copy(taus), ty = copy(d.ty0),
             c = zeros(R, R), vn = zeros(R), g = zeros(R), wg = Ref(0.0))
    return (; cdcache, prodflows, prodprices, prodrates, prodval, bench, chain)
end

"Output frames and the status row writer."
function _dyn_frames(dc)
    (; debt, nfa, bal, inc_t, fis_pay, fis_kap, fis_par, ext, dyn, fis_itr, mm) = dc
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
                     :co2_footprint)
        reg[!, c] = Float64[]
    end
    sect = DataFrame(period = Int[], sector = String[], output = Float64[],
                     price = Float64[], co2 = Float64[])
    skill = DataFrame(period = Int[], region = String[], skill = String[],
                      employment = Float64[], heads = Float64[], hours = Float64[],
                      wage = Float64[], unemployment = Float64[], labour_scale = Float64[])
    # the units of the aggregate frame, so a reader can refuse what it cannot difference
    stat = DataFrame(period = Int[], status = String[], units = String[], solves = Int[],
                     budget_iters = Int[], budget_resid = Float64[],
                     budget_worst = String[], fiscal_iters = Int[],
                     fiscal_resid = Float64[], ets_iters = Int[], ets_resid = Float64[])
    # the steer's steps, its gap over the tolerance, the noise where read and the twin's status
    steered = _steer_measured(mm.opts, dyn)
    steered && (stat[!, :steer_steps] = Int[]; stat[!, :steer_gap] = Float64[];
                stat[!, :steer_noise] = Float64[]; stat[!, :twin_status] = String[])
    # the foreign rate in force, the own root's departure where read again, and the steps on it
    up = _nfa_rereads(mm.opts, dyn, mm.d) ? nfa_rate_update_of(dyn) : :benchmark
    reread, state = up in (:regime, :state), up === :state
    reread && (stat[!, :nfa_rate] = Float64[]; stat[!, :nfa_departure] = Float64[])
    state && (stat[!, :nfa_steps] = Int[]; stat[!, :nfa_residual] = Float64[])
    pushstat!(t, st, ps) = push!(stat, merge(
        (period = t, status = string(st), units = string(dyn.agg_units), solves = ps.solves,
         budget_iters = ps.budget_iters, budget_resid = ps.budget_resid,
         budget_worst = ps.budget_worst, fiscal_iters = ps.fiscal_iters,
         fiscal_resid = ps.fiscal_resid, ets_iters = ps.ets_iters,
         ets_resid = ps.ets_resid),
        steered ? (steer_steps = ps.steer_steps, steer_gap = ps.steer_gap,
                   steer_noise = ps.steer_noise, twin_status = ps.twin_status) : (;),
        reread ? (nfa_rate = ps.nfa_rate, nfa_departure = NaN) : (;),
        state ? (nfa_steps = 0, nfa_residual = NaN) : (;)))
    return (; agg, reg, fcol, sect, skill, stat, pushstat!)
end
