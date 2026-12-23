# Benchmark accounts derived from the data and the options.

"Sectors carrying RATION/XCAP, resolving cap_sectors = :all."
cap_sector_set(d::MacroData, opts::ModelOptions) =
    opts.cap_sectors === :all ? d.sectors :
    opts.cap_sectors isa Vector{String} ? opts.cap_sectors :
    check_option(opts.cap_sectors, :cap_sectors)

"Base-good labels, in `base_of` index order."
function base_goods(d::MacroData)
    bare(s) = occursin(":", s) ? String(split(s, ":"; limit = 2)[2]) : s
    return [bare(d.sectors[findfirst(==(g), d.base_of)]) for g in 1:maximum(d.base_of)]
end

"Benchmark destination split of each sector's output; rows sum to x0 on the closed table."
function dest_split(d::MacroData)
    n, R = length(d.sectors), length(d.regions)
    dest = zeros(n, R)
    for j in 1:n, i in 1:n
        d.Z0[i, j] > 0 && (dest[i, d.region_of[j]] += d.Z0[i, j])
    end
    dest .+= d.cons0 .+ d.gov_r .+ d.inv_r .+ d.invnt_r
    for i in 1:n, r in 1:R
        # a zero destination is as fatal as a negative one: nothing prices the released cell
        rel = -(min(d.gov_r[i, r], 0.0) + min(d.inv_r[i, r], 0.0) +
                min(d.invnt_r[i, r], 0.0))
        if rel > 0 ? dest[i, r] <= 0 : dest[i, r] < 0
            dest[i, r] > -1e-6 * max(d.x0[i], 1.0) && rel == 0 ? (dest[i, r] = 0.0) :
                refuse("region $(d.regions[r]) destocks $(d.sectors[i]) beyond its own \
                    purchases ($(dest[i, r]) left), leaving no positive destination supply \
                    to price the released cell; export_transform = :cet cannot price it")
        end
    end
    for i in 1:n
        isapprox(sum(dest[i, :]), d.x0[i]; rtol = 1e-5, atol = 1e-6 * max(d.x0[i], 1.0)) ||
            error("row $(d.sectors[i]) purchases sum to $(sum(dest[i, :])) against gross \
                output $(d.x0[i]); the destination split needs the closed row balance")
    end
    return dest
end

"Benchmark net foreign lending per region, what `ExternalClosure.target` pins."
function ca_benchmark(d::MacroData, opts::ModelOptions)
    pb = public_budgets(d, opts)
    payf = 1 .- payroll_rates(d, opts)
    kap = 1 .- capital_tax_rates(d, opts)
    W = ownership_matrix(d, opts)
    kd = [sum(d.kd0[sectors_in(d, r)]) for r in eachindex(d.regions)]
    ftx = fiscal_transfer0(d, opts)
    ctx = corporate_flows(d, opts).tax
    return [begin
        J = sectors_in(d, r)
        payf[r] * sum(d.l0[J]) + (W * (kap .* kd))[r] - d.c0_r[r] - ftx[r] - ctx[r] -
            (pb.gdef[r] - pb.dg[r]) -
            (pb.i[r] - pb.di[r]) - (pb.n[r] > 0 ? pb.n[r] - pb.dn[r] : 0.0)
    end for r in eachindex(d.regions)]
end

"The resolved fiscal scope; `build_model` and `run_dynamics` must agree on it."
fiscal_scope_of(opts::ModelOptions) = opts.fiscal_scope == :auto ?
    (opts.public_agents == :regional ? :regional : :national) : opts.fiscal_scope

"Whether the model carries the external rest-of-world account."
has_external(opts::ModelOptions) =
    opts.trade != :mrio || opts.mrio_external == :internalise

"Whether any column of the external account carries a flow above the tolerance."
external_live(d::MacroData) =
    any(sum(abs, v) > MRIO_EXTERNAL_TOLERANCE * max(sum(d.x0), 1.0)
        for v in (d.exp0, d.imp0, d.m_c0, d.m_g0, d.m_i0, d.m_n0))

"Whether the regional flows, and so the foreign stocks, sum to zero: no live external account."
zero_sum(d::MacroData, opts::ModelOptions) = !(has_external(opts) && external_live(d))

"Whether the structure pins a price index, so that the build needs no anchor scale."
function index_pinned(d::MacroData, opts::ModelOptions)
    keep = has_external(opts)
    return (keep && external_live(d)) || opts.investment !== :budget ||
           (keep && regional_fsav(opts) && opts.external.target == :none &&
            opts.external.balance == :fixed_rer)
end

"Whether the closure carries a per-region `FSAV` lever; both build paths must agree."
regional_fsav(opts::ModelOptions) = opts.investment === :budget &&
    (opts.external.scope == :regional ||
     (opts.external.balance == :fixed_rer && opts.trade == :mrio && !has_external(opts)))

"Share of each region's foreign-savings lever its investor spends; its household spends the rest."
function lever_shares(d::MacroData, opts::ModelOptions)
    v = opts.external.incidence
    v isa Symbol && check_option(v, :external_incidence)
    v isa Symbol || 0 <= v <= 1 || refuse("external incidence = $v is the share of each \
        region's foreign-savings lever its investor spends; give a number in [0, 1]")
    R = length(d.regions)
    v === :absorption || return fill(v === :household ? 0.0 : v === :investment ? 1.0 : v, R)
    # the benchmark investment budget over it and the household's spending
    pb = public_budgets(d, opts)
    ib = max.(pb.i .- pb.di, 0.0)
    return ib ./ max.(d.c0_r .+ ib, eps())
end

"Per-sector emissions base of the pricing instruments, kg CO2-eq."
carbon_base(d::MacroData, opts::ModelOptions) = opts.carbon_basket == :co2 ? d.co2 :
    d.co2 .+ opts.gwp.ch4 .* d.ch4 .+ opts.gwp.n2o .* d.n2o .+ opts.gwp.sf6 .* d.sf6 .+
    opts.gwp.hfc .* d.hfc .+ opts.gwp.pfc .* d.pfc

fuel_content(d::MacroData) = d.qcarb ./ ifelse.(d.Z0 .> 0, d.Z0, Inf)
fuel_content(d::MacroData, o::ModelOptions) = fuel_account(d, o) ./ ifelse.(d.Z0 .> 0, d.Z0, Inf)

const FUEL_ACCOUNT_TOL = 1e-9   # share of a sector's CO2 under which its account counts as full

"Weight per base good under fuel_account = :apportioned, NaN off the fuel goods; refused if unfit."
function fuel_weights(d::MacroData, o::ModelOptions)
    G, n = base_goods(d), length(d.sectors)
    num, den = zeros(length(G)), zeros(length(G))
    for j in 1:n, i in 1:n
        d.qcarb[i, j] > 0 || continue
        num[d.base_of[i]] += d.qcarb[i, j]
        den[d.base_of[i]] += d.Z0[i, j]
    end
    acct = num .> 0
    # the table's own content: kg over the benchmark purchases of the cells the account has
    isempty(o.fuel_carbon) && return ifelse.(acct, num ./ max.(den, eps()), NaN)
    w = fill(NaN, length(G))
    for g in sort!(collect(keys(o.fuel_carbon)))
        v = o.fuel_carbon[g]
        k = findfirst(==(g), G)
        k === nothing && refuse("fuel_carbon: $g is not a good of the data; name base goods, \
            as $(first(G))")
        isfinite(v) && v >= 0 || refuse("fuel_carbon gives $g the weight $v; give a finite \
            weight at or above zero")
        w[k] = v
    end
    miss = G[acct .& isnan.(w)]
    isempty(miss) || refuse("fuel_carbon weighs the fuel goods, and the table's account also \
        has cells in $(join(miss, ", ")); give each a weight, or leave fuel_carbon empty for \
        the account's own contents")
    return w
end

"The fuel account in force, kg by leg: the table's, or with each sector's missing CO2 apportioned."
function fuel_account(d::MacroData, o::ModelOptions)
    o.fuel_account === :table && return d.qcarb
    wi = fuel_weights(d, o)[d.base_of]
    q, impc = copy(d.qcarb), import_carbon(d, o)
    for j in axes(q, 2)
        e = d.co2[j] - sum(@view q[:, j]) - impc[j]
        e > FUEL_ACCOUNT_TOL * d.co2[j] || continue
        v = [isnan(wi[i]) ? 0.0 : wi[i] * max(d.Z0[i, j], 0.0) for i in axes(q, 1)]
        s = sum(v)
        s > 0 && (q[:, j] .+= e .* v ./ s)
    end
    return q
end

"Per sector, whether it buys a fuel good of positive weight, a leg apportioning can load."
function fuel_buyers(d::MacroData, o::ModelOptions)
    wi = fuel_weights(d, o)[d.base_of]
    return [any(i -> wi[i] > 0 && d.Z0[i, j] > 0, axes(d.Z0, 1)) for j in axes(d.Z0, 2)]
end

"Shares of the priced basket: on the table's legs, apportioned, and left on output by cause."
function fuel_shares(d::MacroData, o::ModelOptions)
    tot, impc = max(sum(carbon_base(d, o)), eps()), import_carbon(d, o)
    acc, buy = fuel_account(d, o), fuel_buyers(d, o)
    left = max.(d.co2 .- vec(sum(acc; dims = 1)) .- impc, 0.0)
    left[left .<= FUEL_ACCOUNT_TOL .* d.co2] .= 0.0
    return (table = (sum(d.qcarb) + sum(impc)) / tot, moved = (sum(acc) - sum(d.qcarb)) / tot,
            buyers = sum(left[buy]) / tot, nofuel = sum(left[.!buy]) / tot,
            gases = sum(carbon_base(d, o) .- d.co2) / tot)
end

"Household CO2 per unit of each benchmark purchase, kg, one rate over a base good's origins."
function hh_content(d::MacroData)
    G = [d.base_of .== g for g in 1:maximum(d.base_of)]
    by(m) = reduce(vcat, [sum(m[b, :], dims = 1) for b in G])
    q = by(max.(d.cons0, 0.0))
    return ifelse.(d.cons0 .> 0, (by(d.hhco2) ./ ifelse.(q .> 0, q, Inf))[d.base_of, :], 0.0)
end

"Government direct CO2 per region, the part of co2_hh no household row carries."
gov_direct(d::MacroData) = d.co2_hh .- vec(sum(d.hhco2, dims = 1))

"Benchmark household CO2 per region under the carbon price: co2_hh, the government's out if so."
hh_covered(d::MacroData, o::ModelOptions) =
    o.government_carbon === :outside ? d.co2_hh .- gov_direct(d) : d.co2_hh

const HH_FUEL_MAJORITY = 0.5   # the majority cut of fuel in the CO2 goods' purchases

"Fuel products' share of each region's purchases of the goods carrying household CO2, or NaN."
function hh_fuel_share(d::MacroData)
    c = hh_content(d) .> 0
    return [any(c[:, r]) ? sum(d.cons_fuel_sh[c[:, r], r] .* d.cons0[c[:, r], r]) /
                           sum(d.cons0[c[:, r], r]) : NaN for r in axes(c, 2)]
end

"Carbon each sector's extra-system imports carry at the supplied content, kg."
import_carbon(d::MacroData, opts::ModelOptions) =
    [get(opts.carbon_import_content, s, 0.0) for s in d.sectors] .* d.imp0

"Emissions still levied on output; the fuel side is netted out under carbon_levy = :fuel."
carbon_out(d::MacroData, opts::ModelOptions) = opts.carbon_levy == :output ?
    carbon_base(d, opts) :
    max.(carbon_base(d, opts) .- vec(sum(fuel_account(d, opts), dims = 1)) .-
         import_carbon(d, opts), 0.0)

"Largest per-unit rate one price unit implies; the permit auxiliary's unit, so it is O(1)."
# every term is per unit of the buyer's own output, so the maximum compares like with like
ets_norm(d::MacroData, opts::ModelOptions) = (xj = max.(d.x0, 1e-9); max(
    maximum(carbon_out(d, opts) ./ xj; init = 0.0),
    opts.carbon_levy == :output ? 0.0 :
        max(maximum(fuel_account(d, opts) ./ reshape(xj, 1, :); init = 0.0),
            maximum(import_carbon(d, opts) ./ xj; init = 0.0))))

"Border-adjustment cells: outside-coalition origins with positive flow through scoped nests."
function cbam_cells(d::MacroData, opts::ModelOptions)
    cells = Tuple{Int,Int}[]
    isempty(opts.cbam_regions) && return cells
    opts = resolve_options(d, opts)
    scope = arm_scope(opts)
    ins(c) = opts.armington != :none && c in scope
    n = length(d.sectors)
    coal = [findfirst(==(r), d.regions) for r in opts.cbam_regions]
    pub = opts.public_agents == :regional
    gq, iq = public_cells(d.gov_r, pub), public_cells(d.inv_r, pub)
    for rb in sort(coal), i in 1:n
        d.region_of[i] in coal && continue
        flow = (ins(:intermediate) ?
                sum(d.Z0[i, j] for j in 1:n if d.region_of[j] == rb; init = 0.0) : 0.0) +
               sum(on ? max(v[i, rb], 0.0) : 0.0
                   for (v, on) in ((d.cons0, ins(:consumption)),
                                   (gq, ins(:government)),
                                   (iq, ins(:investment)),
                                   (d.invnt_r, ins(:inventory))))
        flow > 0 && push!(cells, (i, rb))
    end
    return cells
end

"Fill a per-region observed rate; returns the filled vector and the fallbacks."
function _fill_rate(v::AbstractVector, fallback, regions)
    out = [isnan(v[i]) ? _perreg(fallback, i) : v[i] for i in eachindex(v)]
    return out, [(regions[i], out[i]) for i in eachindex(v) if isnan(v[i])]
end

"Resolved ownership matrix: column r is who receives region r's capital income."
function ownership_matrix(d::MacroData, opts::ModelOptions)
    R = length(d.regions)
    check_option(opts.portfolio_income, :portfolio_income)
    opts.portfolio_income === ModelOptions().portfolio_income ||
        opts.capital_ownership === :data || refuse("portfolio_income chooses the equity-income \
            flows that capital_ownership = :data reads, and any other ownership reads none; \
            set capital_ownership = :data")
    if opts.capital_ownership === :data && opts.portfolio_income !== d.portfolio_income &&
       any(!iszero, d.accounts_net_r)
        od = _from_fields(ModelOptions, Any[f === :portfolio_income ? d.portfolio_income :
                                            getfield(opts, f) for f in fieldnames(ModelOptions)])
        _check_net_carve(d, opts, corporate_rates(d, opts).kappa, opts.ownership_anchor,
                         ownership_matrix(d, od))
        refuse("the profit share was netted of the equity income from abroad under \
            portfolio_income = :$(d.portfolio_income), and the matrix would read \
            :$(opts.portfolio_income); set portfolio_income = :$(d.portfolio_income), or load \
            the data with portfolio_income = :$(opts.portfolio_income)")
    end
    opts.capital_ownership === :domestic && return Matrix{Float64}(I, R, R)
    if opts.capital_ownership === :data
        kd = [sum(d.kd0[sectors_in(d, r)]; init = 0.0) for r in 1:R]
        dead = d.regions[kd .<= 0]
        isempty(dead) || refuse("capital_ownership = :data divides the received flows by \
            the region's own capital income, and $(join(dead, ", ")) has none")
        B = opts.portfolio_income === :yield ? d.own_flows_yield_r : d.own_flows_r
        pair(v) = join(("$a from $b" for (a, b) in v), ", ")
        gone = [(d.regions[r], d.regions[x]) for r in 1:R, x in 1:R
                if r != x && !isfinite(B[r, x])]
        isempty(gone) || refuse("capital_ownership = :data needs an equity-income flow for \
            every ordered pair of regions, and $(pair(gone)) carries none")
        neg = [(d.regions[r], d.regions[x]) for r in 1:R, x in 1:R if r != x && B[r, x] < 0]
        isempty(neg) || error("the equity income $(pair(neg)) is negative, and a share of \
            capital income cannot be")
        W = [r == x ? 0.0 : B[r, x] / kd[x] for r in 1:R, x in 1:R]
        # the host's own stake is the residual against its capital income, not an observation
        for x in 1:R
            W[x, x] = 1 - sum(@view W[:, x])
        end
        out = d.regions[[W[x, x] <= 0 for x in 1:R]]
        isempty(out) || error("the equity income paid out by $(join(out, ", ")) is its \
            whole capital income or more, leaving its own household no stake")
        abroad = d.regions[[W[x, x] < 0.5 for x in 1:R]]
        isempty(abroad) || @warn "more than half the capital income of \
            $(join(abroad, ", ")) accrues abroad" maxlog = 1
    else
        opts.capital_ownership isa Symbol &&
            check_option(opts.capital_ownership, :capital_ownership)
        W = collect(Float64, opts.capital_ownership)
    end
    size(W) == (R, R) ||
        refuse("capital_ownership needs size $((R, R)), got $(size(W))")
    all(>=(0), W) || refuse("capital_ownership shares must be non-negative")
    all(isapprox(1.0; atol = 1e-9), sum(W, dims = 1)) ||
        refuse("each column of capital_ownership must sum to one, region r's capital \
            income being fully owned by someone")
    return W
end

"Incorporated share, payout share and the corporate tax and retention rates per region."
function corporate_rates(d::MacroData, opts::ModelOptions)
    R = length(d.regions)
    acct = opts.corporate_account
    for k in (:corporate_account, :corporate_distribution, :corporate_tax_basis, :corporate_saving)
        check_option(getfield(opts, k), k)
    end
    acct === :none && return (kappa = zeros(R), pay = zeros(R), tc = zeros(R), sc = zeros(R),
                              base = zeros(R))
    all(isnan, d.accounts_r) && refuse("corporate_account = :$acct needs the sector accounts, \
        absent from this dataset")
    kapf = 1 .- capital_tax_rates(d, opts)
    at(r, k) = d.accounts_r[r, findfirst(==(k), ACCOUNT_ITEMS)]
    kappa, pay, tc, sc = zeros(R), zeros(R), zeros(R), zeros(R)
    base = [acct === :accounts ? at(r, :tot_gross_os) : sum(d.kd0[sectors_in(d, r)]; init = 0.0)
            for r in 1:R]
    miss, over, part, bind, cuts = String[], String[], String[], String[], String[]
    # a margin held inside the surplus: its region and its share before and after
    sig(x) = round(x; sigdigits = 3)
    held(r, what, x, y) = x == y ||
        (push!(bind, d.regions[r]); push!(cuts, "$(d.regions[r]) $what $(sig(x)) to $(sig(y))"))
    for r in 1:R
        gos, hh = at(r, :corp_gross_os), at(r, :hh_gross_os)
        if !(isfinite(gos) && isfinite(hh) && isfinite(base[r]) && gos > 0)
            push!(miss, d.regions[r]); continue
        end
        base[r] > gos || (push!(over, d.regions[r]); continue)
        kappa[r] = gos / base[r]
        tx = at(r, :corp_income_tax)
        isfinite(tx) || push!(part, d.regions[r])
        tr = isfinite(tx) ? clamp(tx / gos, 0.0, 1.0) : 0.0
        isfinite(tx) && held(r, "tax", tx / gos, tr)
        if opts.corporate_distribution === :residual
            sv = at(r, :corp_gross_saving)
            isfinite(sv) || push!(part, d.regions[r])
            sc[r] = isfinite(sv) ? max(sv / gos, 0.0) : 0.0
            isfinite(sv) && held(r, "saving", sv / gos, sc[r])
            sc[r] > 1 - tr && (held(r, "saving", sc[r], 1 - tr); sc[r] = 1 - tr)
            pay[r] = 1 - tr - sc[r]
        else
            dist = at(r, :corp_dist_paid) - at(r, :corp_dist_received)
            isfinite(dist) || push!(part, d.regions[r])
            pay[r] = isfinite(dist) ? clamp(dist / gos, 0.0, 1 - tr) : 0.0
            isfinite(dist) && held(r, "distributions", dist / gos, pay[r])
            sc[r] = 1 - tr - pay[r]
        end
        # a capital-income wedge takes its rate off the corporate one; rates are on the net rental
        tc[r] = max(tr - (1 - kapf[r]), 0.0) / kapf[r]
        isfinite(tx) &&
            held(r, "tax net of the capital-income rate", (tr - (1 - kapf[r])) / kapf[r], tc[r])
        if opts.corporate_distribution === :residual
            sc[r] /= kapf[r]; pay[r] = max(1 - tc[r] - sc[r], 0.0)
            held(r, "distributions on the net rental", 1 - tc[r] - sc[r], pay[r])
        else
            pay[r] /= kapf[r]; sc[r] = max(1 - tc[r] - pay[r], 0.0)
            held(r, "saving on the net rental", 1 - tc[r] - pay[r], sc[r])
        end
        sc[r] *= kapf[r]
        v = _corporate_share_raw(d, opts, kappa, pay, tc, base, r)
        held(r, "household profit share", v, clamp(v, 0.0, 1.0))
    end
    isempty(miss) || @warn "corporate_account = :$acct: no corporate surplus for \
        $(join(miss, ", ")); its household keeps the loaded profit share" maxlog = 1
    isempty(over) || @warn "corporate_account = :$acct: the corporate surplus exceeds the base \
        for $(join(over, ", ")); its household keeps the loaded profit share" maxlog = 1
    isempty(part) || @warn "corporate_account = :$acct: a corporate item is missing for \
        $(join(unique(part), ", ")); that margin is zero" maxlog = 1
    isempty(bind) || @warn "corporate_account = :$acct: the corporate margins leave the surplus \
        for $(join(unique(bind), ", ")), truncated: $(join(cuts, "; "))" maxlog = 1
    return (kappa = kappa, pay = pay, tc = tc, sc = sc, base = base)
end

"Household profit share per source under the corporate account, the loaded share elsewhere."
function corporate_share(d::MacroData, opts::ModelOptions, cr)
    return [cr.kappa[r] > 0 ?
            clamp(_corporate_share_raw(d, opts, cr.kappa, cr.pay, cr.tc, cr.base, r), 0.0, 1.0) :
            d.pish_r[r] for r in eachindex(d.regions)]
end

"Region r's household profit share under the corporate account, before it is held in [0, 1]."
_corporate_share_raw(d, opts, kappa, pay, tc, base, r) =
    d.accounts_r[r, findfirst(==(:hh_gross_os), ACCOUNT_ITEMS)] / base[r] +
    kappa[r] * (pay[r] + (opts.corporate_tax_basis === :residence ? tc[r] : 0.0))

"Benchmark corporate tax at source and by owner, and the retention by owner."
function corporate_flows(d::MacroData, opts::ModelOptions)
    R = length(d.regions)
    opts.corporate_account === :none &&
        return (tax_src = zeros(R), tax = zeros(R), saving = zeros(R))
    cr = corporate_rates(d, opts)
    kd = [sum(d.kd0[sectors_in(d, r)]; init = 0.0) for r in 1:R]
    kdn = (1 .- capital_tax_rates(d, opts)) .* kd
    W = ownership_matrix(d, opts)
    tax = opts.corporate_tax_basis === :source ? W * (cr.kappa .* cr.tc .* kdn) :
          cr.tc .* (W * (cr.kappa .* kdn))
    return (tax_src = opts.corporate_tax_basis === :source ? cr.kappa .* cr.tc .* kdn : tax,
            tax = tax, saving = W * (cr.kappa .* cr.sc .* kd))
end

"Refuse a foreign netting that the corporate carve leaves live in no region it reached."
function _check_net_carve(d::MacroData, opts::ModelOptions, kappa, anchor::Symbol, W)
    net = findall(!iszero, d.accounts_net_r)
    held = anchor === :wedge && W ≈ Matrix{Float64}(I, size(W)...)
    # the held rule income moves where the gross or the net production income tops the floor
    live(r) = kappa[r] == 0 || held && !d.sav_rate_given[r] && d.bhi_r[r] - d.wedge_r[r] +
              max(d.accounts_net_r[r], 0.0) > rule_floor(d, r)
    isempty(net) || any(live, net) || refuse("accounts_foreign = :net nets the profit share that \
        corporate_account = :$(opts.corporate_account) replaces in $(join(d.regions[net], ", ")); \
        load the data with accounts_foreign = :gross")
    return nothing
end

"Carve the corporate tax out of saving and reset the profit share and household scalars."
function _carve_corporate(d::MacroData, W::Matrix{Float64}, opts::ModelOptions, cr, corpf,
                          anchor::Symbol)
    all(iszero, cr.kappa) && return d
    R = length(d.regions)
    _check_net_carve(d, opts, cr.kappa, anchor, W)
    kd = [sum(d.kd0[sectors_in(d, r)]; init = 0.0) for r in 1:R]
    pish_r = corporate_share(d, opts, cr)
    prof = W * (pish_r .* kd)
    tax = corpf.tax
    opts.corporate_tax_basis === :residence && (prof .-= tax)
    bhi_r = copy(d.bhi_r); wedge_r = copy(d.wedge_r); sav_rate_r = copy(d.sav_rate_r)
    for r in 1:R
        bhi_prod = sum(d.l0[sectors_in(d, r)]) + prof[r]
        if anchor === :recalibrate && !d.sav_rate_given[r]
            bhi_r[r], wedge_r[r], sav_rate_r[r] =
                _household_calib(_floor_args(d, r)..., bhi_prod, nothing)
        else
            wedge_r[r] = d.bhi_r[r] - bhi_prod
        end
    end
    sav = _saving0(d) .- tax
    return _with(d; pish_r, bhi_r, wedge_r, sav_rate_r, savinv0_r = max.(sav, 0.0),
                 borrow0_r = max.(-sav, 0.0), govdef0 = d.govdef0 - sum(tax))
end

"Benchmark capital-income tax rate per region, from the accounts or given."
function capital_tax_rates(d::MacroData, opts::ModelOptions)
    p = opts.capital_tax
    R = length(d.regions)
    p === :none && return zeros(R)
    if p in (:accounts, :accounts_level)
        at(r, k) = d.accounts_r[r, findfirst(==(k), ACCOUNT_ITEMS)]
        base = p === :accounts ? [at(r, :tot_gross_os) for r in 1:R] :
               [sum(d.kd0[sectors_in(d, r)]; init = 0.0) for r in 1:R]
        v = [at(r, :corp_income_tax) / base[r] for r in 1:R]
        all(isnan, v) && refuse("capital_tax = :$p needs the corporate income tax of the \
            sector accounts, absent from this dataset")
        miss = d.regions[isnan.(v)]
        isempty(miss) || @warn "capital_tax = :$p: no corporate income tax for \
            $(join(miss, ", ")), untaxed" maxlog = 1
        v = replace(v, NaN => 0.0)
    else
        p isa Symbol && check_option(p, :capital_tax)
        v = _region_vec(p, R)
    end
    all(0 .<= v .< 1) || refuse("capital_tax rates must lie in [0, 1)")
    return v
end

"Resolved benchmark payroll rate per region, as a share of the labour bill."
function payroll_rates(d::MacroData, opts::ModelOptions)
    p = opts.payroll_tax
    p === :none && return zeros(length(d.regions))
    if p === :data
        all(isnan, d.pay_tax_rate_r) &&
            refuse("payroll_tax = :data needs observed payroll-tax rates, absent from \
                this dataset")
        r, miss = _fill_rate(d.pay_tax_rate_r, 0.0, d.regions)
        isempty(miss) || @warn "payroll_tax = :data: no observed rate for \
            $(join(first.(miss), ", ")); using zero" maxlog = 1
        return r
    end
    p isa Symbol && check_option(p, :payroll_tax)
    v = _region_vec(p, length(d.regions))
    all(0 .<= v .< 1) || refuse("payroll_tax rates must lie in [0, 1)")
    return v
end

"The axis a bare wage-closure vector keys on; `:auto` follows `labour_slack`."
labour_axis(opts::ModelOptions) = opts.labour.labour_axis === :auto ?
    (opts.labour_slack == :by_skill ? :skill : :region) : opts.labour.labour_axis

"Expand a wage-closure field onto (region, skill); a bare vector keys on `labour_axis`."
function _lab_matrix(x, ax::Symbol, R::Int, K::Int)
    x isa AbstractMatrix || return ax === :skill ?
        repeat(reshape(skill_param(x, K), 1, K), R, 1) : repeat(_region_vec(x, R), 1, K)
    size(x) == (R, K) ||
        refuse("a (region, skill) labour matrix needs size $((R, K)), got $(size(x))")
    return collect(Float64, x)
end

"Refuse skill variation in a labour field the model reads once per region."
_lab_uniform(m::AbstractMatrix, name) = all(allequal, eachrow(m)) ||
    refuse("$name is read once per region, and its skill entries differ; give one value, \
        or one per region")

"A wage-closure field on (region, skill), uniform across tiers unless the curve is by skill."
_lab_field(x, ax::Symbol, R::Int, K::Int, by_skill::Bool, name) =
    (m = _lab_matrix(x, ax, R, K); by_skill || _lab_uniform(m, name); m)

"Behavioural (region, skill) cells whose wage clears at ur0, a wage curve with beta = Inf."
function wage_clears(d::MacroData, opts::ModelOptions, beta = opts.labour.beta)
    by_skill = opts.labour_slack == :by_skill
    m = _lab_field(beta, labour_axis(opts), length(d.regions), length(d.skills), by_skill,
                   "labour beta")
    beh(r) = opts.behavioural_regions === nothing || r in opts.behavioural_regions
    return [beh(r) && isinf(m[ri, k]) for (ri, r) in enumerate(d.regions), k in axes(m, 2)]
end

"The BETA a cell carries: a clearing cell's is a placeholder its constraint never reads."
_finite_beta(b) = isinf(b) ? 0.0 : b

"Whether beta = Inf clears every behavioural cell, leaving no wage curve in the model."
_all_clear(d, opts, clr) = all(all(clr[ri, :]) for (ri, r) in enumerate(d.regions)
                               if opts.behavioural_regions === nothing ||
                                  r in opts.behavioural_regions)

"Refuse a curve setting off its inert value where beta = Inf clears; returns the clearing cells."
function _check_clearing(d, opts, lc::LabourClosure)
    clr = wage_clears(d, opts, lc.beta)
    by_skill = opts.labour_slack == :by_skill
    lax, R, K = labour_axis(opts), length(d.regions), length(d.skills)
    cells(m, v) = join(unique(by_skill ? "$(d.regions[ri]) $(d.skills[k])" : d.regions[ri]
                              for ri in 1:R, k in 1:K if clr[ri, k] && m[ri, k] != v), ", ")
    a = cells(_lab_field(lc.alpha, lax, R, K, by_skill, "labour alpha"), 0.0)
    isempty(a) || refuse("labour alpha persists a wage curve, and beta = Inf in $a clears \
        the wage at ur0 with no curve to persist; set alpha = 0 there")
    s = cells(_lab_field(lc.sigma, lax, R, K, by_skill, "labour sigma"), 1.0)
    isempty(s) || refuse("labour sigma indexes a wage curve to prices, and beta = Inf in $s \
        clears the wage at ur0 with no curve to index; set sigma = 1 there")
    g = cells(_lab_field(lc.gamma, lax, R, K, by_skill, "labour gamma"), 0.0)
    isempty(g) || refuse("labour gamma sets the inflation expectations of a wage curve, and \
        beta = Inf in $g clears the wage at ur0 with no curve to expect them; set gamma = 0 \
        there")
    _all_clear(d, opts, clr) || return clr
    lc.wedge === LabourClosure().wedge || refuse("wedge = :$(lc.wedge) puts the net wage in \
        the wage curve, and beta = Inf clears every behavioural cell at ur0 with no curve to \
        read it; drop it, or give beta a finite value where the wedge should act")
    isequal(opts.ur_floor, ModelOptions().ur_floor) || refuse("ur_floor bounds the \
        unemployment rate a wage curve moves, and beta = Inf holds every behavioural cell at \
        ur0, above its floor; drop it, or give beta a finite value where the floor should act")
    return clr
end

"Refuse a run setting only a wage curve reads where beta = Inf clears every behavioural cell."
function _check_clearing_run(opts, dyn, d)
    _all_clear(d, opts, wage_clears(d, opts)) || return
    # participation, elastic passive supply and the migration wage signal read the deflator
    part = opts.participation !== :fixed
    pasel = opts.passive_labour === :elastic && opts.behavioural_regions !== nothing &&
            any(!in(opts.behavioural_regions), d.regions)
    migw = dyn.migration !== :none && any(!=(0), dyn.mig_wage_elast)
    part || pasel || migw || opts.labour.deflator === LabourClosure().deflator ||
        refuse("deflator = :$(opts.labour.deflator) has no reader: beta = Inf clears every cell, \
            and no participation, passive supply or migration signal is on; drop it")
    migx = migw && dyn.mig_wage_basis === :efficiency
    part || pasel || migx || dyn.labour_index === DynOptions().labour_index ||
        refuse("labour_index = :$(dyn.labour_index) sets the efficiency unit of a wage curve, \
            participation, elastic passive supply or migration's wage signal; beta = Inf clears \
            all behavioural cells, and the rest are off; drop it")
    return
end

"Observed income-tax rate on rule income per region, NaN where absent."
function observed_income_tax(d::MacroData, opts::ModelOptions)
    check_option(opts.income_tax_scaling, :income_tax_scaling)
    opts.income_tax_scaling === :disposable && return d.inc_tax_rate_r
    R = length(d.regions)
    miss = d.regions[isnan.(d.inc_tax_take_r) .& .!isnan.(d.inc_tax_rate_r)]
    isempty(miss) || @warn "income_tax_scaling = :wage_bill: no income-tax take for \
        $(join(miss, ", ")); using the rate on disposable income" maxlog = 1
    return [isnan(d.inc_tax_take_r[r]) ? d.inc_tax_rate_r[r] :
            d.inc_tax_take_r[r] * sum(d.l0[sectors_in(d, r)]) / d.bhi_r[r] for r in 1:R]
end

"Benchmark direct-tax rate on rule income, per region."
function income_tax_rates(d::MacroData, opts::ModelOptions)
    t = opts.income_tax
    t === :none && return zeros(length(d.regions))
    if t === :data
        obs = observed_income_tax(d, opts)
        all(isnan, obs) &&
            refuse("income_tax = :data needs observed income-tax rates, absent from \
                this dataset")
        r, miss = _fill_rate(obs, 0.0, d.regions)
        isempty(miss) || @warn "income_tax = :data: no observed rate for \
            $(join(first.(miss), ", ")); using zero" maxlog = 1
        return r
    end
    t isa Symbol && check_option(t, :income_tax)
    v = _region_vec(t, length(d.regions))
    all(0 .<= v .< 1) || refuse("income_tax rates must lie in [0, 1)")
    return v
end

"Weights that average the tier unemployment rates of each region, as the option `field` sets."
function ur_weights(d::MacroData, opts::ModelOptions, u0::AbstractMatrix;
                    field::Symbol = :ur_aggregate)
    agg = getfield(opts, field)
    check_option(agg, field)
    agg === :auto && (field = :ur_aggregate; agg = opts.ur_aggregate)
    R, K = length(d.regions), length(d.skills)
    wb = [sum(d.l0_skill[sectors_in(d, r), k]) for r in 1:R, k in 1:K]
    agg === :wage_bill && return wb
    w = labour_force0(d, u0)
    miss = [r for r in 1:R if iszero(sum(w[r, :]))]
    isempty(miss) || @warn "$field = :heads: no heads for $(join(d.regions[miss], ", ")); \
        weighting by the wage bill there" maxlog = 1
    bare = ["$(d.regions[r]) $(d.skills[k])" for r in 1:R, k in 1:K
            if r ∉ miss && wb[r, k] > 0 && iszero(w[r, k])]
    isempty(bare) || @warn "$field = :heads: $(join(bare, ", ")) carries a wage bill but \
        no heads, so its rate takes no weight" maxlog = 1
    w[miss, :] .= wb[miss, :]
    return w
end

"`ur_weights` for region `r` alone, without warnings."
function ur_weights(d::MacroData, opts::ModelOptions, u0::AbstractMatrix, r::Integer;
                    field::Symbol = :ur_aggregate)
    agg = getfield(opts, field)
    check_option(agg, field)
    agg === :auto && (field = :ur_aggregate; agg = opts.ur_aggregate)
    J, K = sectors_in(d, r), eachindex(d.skills)
    wb = [sum(d.l0_skill[J, k]) for k in K]
    agg === :wage_bill && return wb
    w = [sum(d.emp0_skill[J, k]) / (1 - u0[r, k]) for k in K]
    return iszero(sum(w)) ? wb : w
end

"The option that weights the benefit's tier rates: benefit_aggregate, or ur_aggregate under :auto."
_benefit_field(opts::ModelOptions) =
    opts.benefit_aggregate === :auto ? :ur_aggregate : :benefit_aggregate

"Tier rates `u` averaged by the weights `w`, or their plain mean where the weights sum to zero."
_ur_mean(w, u) = sum(w) > 0 ? sum(w .* u) / sum(w) : sum(u) / length(u)

"Benchmark labour force per (region, tier): employed heads divided by 1 - u0."
labour_force0(d::MacroData, u0::AbstractMatrix) =
    [sum(d.emp0_skill[sectors_in(d, r), k]) / (1 - u0[r, k])
     for r in eachindex(d.regions), k in eachindex(d.skills)]

"Benchmark unemployment rate per region, tiers averaged by the weights the option `field` sets."
function aggregate_ur0(d::MacroData, opts::ModelOptions; field::Symbol = :ur_aggregate)
    m = ur0_matrix(d, opts)
    opts.labour_slack == :by_skill || return m[:, 1]
    w = ur_weights(d, opts, m; field)
    return [_ur_mean(w[r, :], m[r, :]) for r in eachindex(d.regions)]
end

"Benchmark unemployment rate per region for the benefit outlay."
benefit_ur0(d::MacroData, opts::ModelOptions) = aggregate_ur0(d, opts; field = _benefit_field(opts))

"Benefit outlay: a share of the benchmark wage bill, or a replacement rate on the unemployed."
benefit_outlay(rule, bs, payf, wbill0, wbill, ur) =
    (rule === :replacement ? bs * ur / (1 - ur) : bs) * payf *
    (rule === :replacement ? wbill : wbill0)

"Resolved benefit share: `:auto` reads the data where payroll taxes are observed, else none."
function benefit_share_of(d::MacroData, opts::ModelOptions)
    b = opts.benefit_share
    b isa Symbol || return b
    check_option(b, :benefit_share)
    b === :data && opts.benefit_rule !== ModelOptions().benefit_rule &&
        refuse("benefit_share = :data sizes the outlay on the benchmark wage bill, and \
            benefit_rule = :$(opts.benefit_rule) sizes it on the unemployed; set a share")
    b === :data && return b
    paid = .!isnan.(d.pay_tax_rate_r)
    return opts.payroll_tax === :data && opts.benefit_rule === :wage_bill && any(paid) &&
           !any(isnan, d.benefit_rate_r[paid]) ? :data : 0.0
end

"Benefit share per region; `:data` pays the observed benefits over compensation on the wage bill."
function benefit_shares(d::MacroData, opts::ModelOptions)
    R = length(d.regions)
    b = benefit_share_of(d, opts)
    b === :data || return _region_vec(b, R)
    all(isnan, d.benefit_rate_r) && refuse("benefit_share = :data needs observed social \
        benefits, absent from this dataset")
    miss = d.regions[isnan.(d.benefit_rate_r)]
    isempty(miss) || @warn "benefit_share = :data: no observed benefits for \
        $(join(miss, ", ")); using zero" maxlog = 1
    # the outlay carries the take-home factor, so the share is grossed up by it
    return replace(d.benefit_rate_r, NaN => 0.0) ./ (1 .- payroll_rates(d, opts))
end

"Net benchmark transfer from each household to its government, tax less benefit."
function fiscal_transfer0(d::MacroData, opts::ModelOptions)
    check_option(opts.benefit_rule, :benefit_rule)
    ty = income_tax_rates(d, opts)
    bs = benefit_shares(d, opts)
    u0 = benefit_ur0(d, opts)
    payf = 1 .- payroll_rates(d, opts)
    return [(l = sum(d.l0[sectors_in(d, r)]);
             ty[r] * d.bhi_r[r] - benefit_outlay(opts.benefit_rule, bs[r], payf[r], l, l, u0[r]))
            for r in eachindex(d.regions)]
end

"Benchmark unemployment rate per (region, skill); a bare vector keys on `labour_axis`."
function ur0_matrix(d::MacroData, opts::ModelOptions)
    R, K = length(d.regions), length(d.skills)
    by_skill = opts.labour_slack == :by_skill
    u = opts.labour.ur0
    if u === :data
        all(isnan, d.ur_rate_r) &&
            refuse("ur0 = :data needs observed unemployment rates, absent from this dataset")
        ur, miss = _fill_rate(d.ur_rate_r, UR0_DEFAULT, d.regions)
        isempty(miss) || opts.labour.ur0_missing === :default ||
            refuse("ur0 = :data has no observed rate for $(join(first.(miss), ", ")), and \
                ur0_missing = :error refuses the default; name a rate or accept it")
        isempty(miss) || @warn "ur0 = :data: no observed rate for \
            $(join(first.(miss), ", ")); using UR0_DEFAULT = $UR0_DEFAULT" maxlog = 1
        u = repeat(ur, 1, K)
    elseif u === :data_skill
        all(isnan, d.ur_rate_rk) && all(isnan, d.ur_rate_r) &&
            refuse("ur0 = :data_skill needs observed unemployment rates, absent from this dataset")
        ur, _ = _fill_rate(d.ur_rate_r, UR0_DEFAULT, d.regions)
        gap = [(r, k) for r in 1:R for k in 1:K if isnan(d.ur_rate_rk[r, k])]
        dflt = [(r, k) for (r, k) in gap if isnan(d.ur_rate_r[r])]
        regl = setdiff(gap, dflt)
        cells(v) = join(("$(d.regions[r]) $(d.skills[k])" for (r, k) in v), ", ")
        isempty(dflt) || opts.labour.ur0_missing === :default ||
            refuse("ur0 = :data_skill has no observed rate for $(cells(dflt)), and \
                ur0_missing = :error refuses the default; name a rate or accept it")
        isempty(regl) || @warn "ur0 = :data_skill: no tier rate for $(cells(regl)); \
            using the regional rate" maxlog = 1
        isempty(dflt) || @warn "ur0 = :data_skill: no observed rate for $(cells(dflt)); \
            using UR0_DEFAULT = $UR0_DEFAULT" maxlog = 1
        u = ifelse.(isnan.(d.ur_rate_rk), repeat(ur, 1, K), d.ur_rate_rk)
    end
    u isa Symbol && check_option(u, :ur0)
    m = _lab_matrix(u, labour_axis(opts), R, K)
    by_skill || all(allequal, eachrow(m)) ||
        refuse("labour_slack = :regional reads one rate per region, skill columns differ")
    all(UR_FLOOR .< m .< 1) ||
        refuse("ur0 must lie in ($UR_FLOOR, 1), above the lower bound on UR")
    return m
end

"Unemployment floor per (region, skill), NaN where there is none."
function ur_floor_matrix(d::MacroData, opts::ModelOptions)
    R, K = length(d.regions), length(d.skills)
    f = opts.ur_floor
    f === :none && return fill(NaN, R, K)
    if f === :data
        all(isnan, d.ur_floor_rk) &&
            refuse("ur_floor = :data needs tier floors, absent from this dataset")
        miss = d.skills[[all(isnan, c) for c in eachcol(d.ur_floor_rk)]]
        isempty(miss) || @warn "ur_floor = :data: no floor for $(join(miss, ", ")); only \
            UR_FLOOR bounds them" maxlog = 1
        fw = d.loaded.floor_weights
        isempty(fw) || @warn "ur_floor = :data: no heads in a skill group's tiers, so its \
            members' differing floors are weighted otherwise: $(join(fw, ", ")); give \
            emp_<tier> there" maxlog = 1
        f = d.ur_floor_rk
    end
    f isa Symbol && check_option(f, :ur_floor)
    m = _lab_matrix(f, :skill, R, K)
    all(x -> isnan(x) || 0 <= x < 1, m) || refuse("ur_floor must lie in [0, 1), NaN for none")
    return m
end

"Floor on UR per region: the highest of its tier floors."
regional_ur_floor(F) = [all(isnan, f) ? NaN : maximum(filter(!isnan, f)) for f in eachrow(F)]

"Lower bound on UR or URS for floor `f`, at least UR_FLOOR."
_ur_bound(f) = isnan(f) ? UR_FLOOR : max(UR_FLOOR, f)

"Wage-curve cells floored above UR_FLOOR as (region, tier, floor); tier `nothing` if regional."
function floored_cells(d::MacroData, opts::ModelOptions, beta = opts.labour.beta;
                       all_cells = false)
    F = ur_floor_matrix(d, opts)
    by_skill = opts.labour_slack == :by_skill
    G = by_skill ? F : regional_ur_floor(F)
    beh(r) = opts.behavioural_regions === nothing || r in opts.behavioural_regions
    # a cell clearing at ur0 sits above its floor, which never binds there
    clr = all_cells ? falses(length(d.regions), length(d.skills)) : wage_clears(d, opts, beta)
    acts(f) = !isnan(f) && f > UR_FLOOR
    by_skill || return [(r, nothing, G[ri]) for (ri, r) in enumerate(d.regions)
                        if beh(r) && !clr[ri, 1] && acts(G[ri])]
    return [(r, k, G[ri, ki]) for (ri, r) in enumerate(d.regions) if beh(r)
            for (ki, k) in enumerate(d.skills) if !clr[ri, ki] && acts(G[ri, ki])]
end

"Refuse `floor_lag = :lifted` where no wage-curve cell carries a floor above UR_FLOOR."
function _check_floor_lag(d, opts, lc)
    lc.floor_lag === :lifted && isempty(floored_cells(d, opts, lc.beta)) || return false
    isempty(floored_cells(d, opts, lc.beta; all_cells = true)) && refuse("floor_lag = :lifted \
        re-solves a period with its unemployment floors lifted, and no behavioural region here \
        carries a floor above the solver guard UR_FLOOR; drop it")
    refuse("floor_lag = :lifted re-solves a period with its unemployment floors lifted, and \
        each floored cell here clears its wage at ur0 under beta = Inf, where no floor binds; \
        drop it")
end

"Per-region government, investment and inventory budgets, import content and deficits."
function public_budgets(d::MacroData, opts::ModelOptions)
    R = length(d.regions)
    acct(v, m) = ([sum(x for x in c if x > 0; init = 0.0) for c in eachcol(v)],
                  collect(Float64, m))
    dsk(v) = [sum(-x for x in c if x < 0; init = 0.0) for c in eachcol(v)]
    (g_d, g_m), (i_d, i_m), (n_d, n_m) =
        acct(d.gov_r, d.m_g0), acct(d.inv_r, d.m_i0), acct(d.invnt_r, d.m_n0)
    # the public columns are recorded gross of their product tax, the cells deflated
    g0_r, i0_r, n0_r = (g_d .+ g_m) ./ (1 .- d.tg0), (i_d .+ i_m) ./ (1 .- d.ti0), n_d .+ n_m
    pay = payroll_rates(d, opts)
    pay_r = [pay[r] * sum(d.l0[sectors_in(d, r)]) for r in 1:R]
    kap_r = capital_tax_rates(d, opts) .* [sum(d.kd0[sectors_in(d, r)]) for r in 1:R]
    ftx = fiscal_transfer0(d, opts)
    ctxs = corporate_flows(d, opts).tax_src
    taxrev_r = opts.tax_incidence == :source_region ?
        [sum(d.tax0[sectors_in(d, r)]) + pay_r[r] + kap_r[r] + ftx[r] + ctxs[r] +
         d.tc0[r] * d.c0_r[r] + d.tg0[r] * g0_r[r] + d.ti0[r] * i0_r[r] for r in 1:R] :
        (sum(d.tax0) + sum(d.ctax0) + sum(pay_r) + sum(kap_r) + sum(ftx) + sum(ctxs)) .*
            g0_r ./ sum(g0_r)
    return (g = g0_r, i = i0_r, n = n0_r, mg = g_m, mi = i_m, mn = n_m,
            gdef = g0_r .- taxrev_r,
            dg = dsk(d.gov_r), di = dsk(d.inv_r), dn = dsk(d.invnt_r))
end

"Each region's product tax on a public column, from its rate on the deflated positive cells."
public_take(rate, v, m) = [rate[r] / (1 - rate[r]) *
                           (sum(x for x in v[:, r] if x > 0; init = 0.0) + m[r])
                           for r in eachindex(rate)]

"What the `public_agents = :national` demand activities spend: the positive netted rows."
function national_budgets(d::MacroData)
    net(v) = sum(v, dims = 2)
    pos(v) = sum(x for x in net(v) if x > 0; init = 0.0)
    dsk(v) = sum(-x for x in net(v) if x < 0; init = 0.0)
    imp(m) = sum(national_imports(m))
    rel = national_import_release
    return (g = pos(d.gov_r) + imp(d.m_g0) + sum(public_take(d.tg0, d.gov_r, d.m_g0)),
            i = pos(d.inv_r) + imp(d.m_i0) + sum(public_take(d.ti0, d.inv_r, d.m_i0)),
            n = pos(d.invnt_r) + imp(d.m_n0),
            dg = dsk(d.gov_r) + rel(d.m_g0), di = dsk(d.inv_r) + rel(d.m_i0),
            dn = dsk(d.invnt_r) + rel(d.m_n0))
end

"A netted national row's positive part, shared over each buying region's positive cells."
function national_cells(v)
    net, pos = vec(sum(v, dims = 2)), max.(v, 0.0)
    tot = vec(sum(pos, dims = 2))
    return [net[i] > 0 ? net[i] * pos[i, r] / tot[i] : 0.0 for i in axes(v, 1), r in axes(v, 2)]
end

"A national import leg's net total, shared over the regions whose own leg is positive."
function national_imports(m)
    all(>=(0), m) && return m
    t, p = sum(m), max.(m, 0.0)
    return t > 0 ? t .* p ./ sum(p) : zero(p)
end

"A national import leg's net sale outside the system, released like a netted negative row."
national_import_release(m) = max(-sum(m), 0.0)

"What each region's public demand buys of a column: its positive cells, or its national share."
public_cells(v, pub) = pub ? max.(v, 0.0) : national_cells(v)

"Household gross-up per region, basic-price consumption bundle to what the household pays."
gross_up(d::MacroData) =
    [_per_base(d.c0_r[r], sum(@view d.cons0[:, r]),
               () -> "the household spending of $(d.regions[r])")
     for r in eachindex(d.regions)]

"Household spending over its basic-price purchases inside the system, k_r."
cons_spend_factor(d::MacroData, ri) = 1 + _per_base(d.m_c0[ri], sum(@view d.cons0[:, ri]),
                                                     "the household's purchases from outside")

"Extra-system share of region ri's basic-price household bundle, zero without the external account."
cons_import_share(d::MacroData, opts::ModelOptions, ri) =
    !has_external(opts) || iszero(d.m_c0[ri]) ? 0.0 :
    d.m_c0[ri] / (sum(@view d.cons0[:, ri]) + d.m_c0[ri])

"Facts derived from `opts` that the build, dynamics and reporting layers must agree on."
resolved(d::MacroData, opts::ModelOptions) = (
    keep_external = has_external(opts),
    pub = opts.public_agents == :regional,
    bal = opts.fiscal == :balanced,
    by_skill = opts.labour_slack == :by_skill,
    lab_cet = opts.labour_mobility == :cet,
    cellprod = opts.cell_productivity,
    sectk = opts.capital_market == :sectoral,
    capk_cet = opts.capital_market == :cet,
    resd = opts.external.residual == "" ? d.regions[end] : opts.external.residual,
    gu = gross_up(d),
    # what each data-driven :auto option became, with the regions lacking the datum it reads
    auto = _auto_record(d, opts),
    loaded = d.loaded)

"The (base good, region) cells without their own origin elasticity, as `region good`."
_arm_filled(d::MacroData) =
    ["$(d.regions[c[2]]) $(base_goods(d)[c[1]])" for c in findall(isnan, d.arm_sigma_m)]

"What the data-driven `:auto` options become on `d`, each with the regions lacking its datum."
function _auto_record(d::MacroData, opts::ModelOptions)
    # read without the build's option checks, so a read-out reports and never refuses
    av = opts.armington_values === :auto ? _arm_auto(d, opts, _arm_nest(d, opts)) :
         opts.armington_values
    rg(m) = d.regions[m]
    paid = .!isnan.(d.pay_tax_rate_r)
    at(k) = d.accounts_r[:, findfirst(==(k), ACCOUNT_ITEMS)]
    fund, nocfc = _depreciation_fund_auto(opts, d)
    return (benefit_share = (value = benefit_share_of(d, opts),
                             unobserved = rg(paid .& isnan.(d.benefit_rate_r))),
            armington_values = (value = av,
                                unobserved = rg(vec(any(isnan, d.arm_sigma_m; dims = 1))),
                                filled = av === :filled ? _arm_filled(d) : String[]),
            depreciation_fund = (value = fund, unobserved = nocfc),
            tax_shed = (value = d.loaded.tax_shed,
                        unobserved = d.loaded.tax_shed === :none ? String[] :
                                     rg(.!(isfinite.(at(:tot_gross_os)) .&
                                           isfinite.(at(:tot_comp))))),
            consumption_prices = (value = d.loaded.consumption_prices, unobserved = String[]))
end

# the purchases a duty may fall on, in the order duty_legs reads them
const DUTY_USERS = (:intermediate, :consumption, :government, :investment, :inventory)

"The users a build levies a duty on: the tariff's and border duty's legs, and import_duty's buyers."
function duty_users(d::MacroData, opts::ModelOptions)
    tau = opts.armington !== :none && !isempty(opts.tariff) || !isempty(cbam_cells(d, opts))
    u = tau ? [k for (k, on) in zip(DUTY_USERS, duty_legs(opts)) if on] : Symbol[]
    isempty(opts.import_duty) || :intermediate in u || pushfirst!(u, :intermediate)
    return u
end

"Whether a duty reaches intermediate, consumption, government, investment, inventory purchases."
function duty_legs(opts::ModelOptions)
    sc, reg, pub = arm_scope(opts), opts.armington === :region, opts.public_agents === :regional
    fin(c) = pub || reg ? c in sc : national_nested(opts, c)
    return (:intermediate in sc, :consumption in sc, fin(:government),
            fin(:investment), _inventory_leg(opts, sc, pub))
end

"Whether inventory purchases carry a duty: a regional agent's, or a national one's legs."
_inventory_leg(opts::ModelOptions, sc, pub) =
    :inventory in sc && (pub || national_nested(opts, :inventory))

"Duty rates at the solve: per variety and buying region, per sector's imports, household fuel levy."
function _duty_rates(dc)
    (; mm, M, d, S, nS, R, Rg, dyn, has_cbam, CBK, cbase, hhfuel, hhlevy, emb, cbkg, hhkgp) = dc
    o = mm.opts
    tau, md = zeros(nS, R), zeros(nS)
    for (k, r0) in o.tariff
        tau[findfirst(==(k[1]), S), findfirst(==(k[2]), Rg)] +=
            dyn.tariff === nothing ? r0 : value(M[:TARIFF][k])
    end
    p = !has_cbam ? 0.0 : cbkg()
    for (i, rb) in CBK
        tau[i, rb] += p * cbase[i] / d.x0[i] * emb(i)
    end
    for (sn, r0) in o.import_duty
        md[findfirst(==(sn), S)] = dyn.import_duty === nothing ? r0 : value(M[:MDUTY][sn])
    end
    hh = [hhfuel && hhlevy ? hhkgp(ri) : 0.0 for ri in eachindex(Rg)]
    return (; tau, md, hh, legs = duty_legs(o))
end

"No duty and no household fuel levy, the rates of a build that raises neither."
_no_duty(nS, R, opts) = (tau = zeros(nS, R), md = zeros(nS), hh = zeros(R), legs = duty_legs(opts))

"Rates `b` copied into the held rates `a`."
_copy_duty!(a, b) = (a.tau .= b.tau; a.md .= b.md; a.hh .= b.hh; a)

"Each sector's duty on its intermediate purchases at prices P and pm and duty rates du."
_duty_int(d, fl, P, pm, du) =
    [(du.legs[1] ? sum(du.tau[i, d.region_of[j]] * P[i, d.region_of[j]] * fl.Z[i, j]
                       for i in axes(fl.Z, 1)) : 0.0) + du.md[j] * pm[j] * fl.mq[j]
     for j in axes(fl.Z, 2)]

"Each buying region's duty on final purchases by category, inventories in the fourth, at P."
_duty_final(fl, P, du) =
    [du.legs[k + 1] ? sum(du.tau[i, x] * P[i, x] * (k == 4 ? fl.Fn[i, x] : fl.F[i, x, k])
                          for i in axes(fl.F, 1)) : 0.0
     for x in axes(fl.F, 2), k in 1:4]

"Each region's net, gross exports and gross imports at current prices, in and out of the system."
function _trade_nominal(dc, fl, P, pm, pfx)
    (; M, R, S, nS, d, sc, rowdem, keep_external) = dc
    # each region's gross purchases of each variety; a release is the holder's own supply
    U = dropdims(sum(fl.F, dims = 3), dims = 3) .+ fl.Fn
    for j in 1:nS
        U[:, d.region_of[j]] .+= view(fl.Z, :, j)
    end
    for v in (d.gov_r, d.inv_r, d.invnt_r), rb in 1:R, i in 1:nS
        v[i, rb] < 0 && (U[i, rb] += v[i, rb] * sc[rb])
    end
    xm, xg, mg = zeros(R), zeros(R), zeros(R)
    for i in 1:nS, rb in 1:R
        ri = d.region_of[i]
        ri == rb && continue
        xm[ri] += P[i, rb] * U[i, rb]
        xm[rb] -= P[i, rb] * U[i, rb]
        xg[ri] += P[i, rb] * U[i, rb]
        mg[rb] += P[i, rb] * U[i, rb]
    end
    if keep_external
        for i in 1:nS
            ri = d.region_of[i]
            if d.exp0[i] > 0
                e = value(rowdem[S[i]]) * value(M[:PD][S[i]])
                xm[ri] += e
                xg[ri] += e
            end
            xm[ri] -= pm[i] * fl.mq[i]
            mg[ri] += pm[i] * fl.mq[i]
        end
        fm = pfx .* (vec(sum(fl.Fm, dims = 2)) .+ fl.Fnm)
        xm .-= fm
        mg .+= fm
    end
    return (; xm, xg, mg)
end

"Each region's spending at current purchasers' prices by category; past C, regional agents only."
function _spending_nominal(dc, tr)
    (; mm, M, Rg, R, pb, IVR, sc, relq, relv, hhlev, hhcarb, pub) = dc
    c = [_cbud(mm, Rg[ri]) + hhlev(Rg[ri]) + hhcarb(ri) for ri in 1:R]
    pub || return (; c)
    act(p, b, a, ri) = value(M[p][Rg[ri]]) * b[ri] * value(M[a][Rg[ri]])
    g = [act(:PG, pb.g, :GA, ri) - relv(relq.g[ri]) * sc[ri] for ri in 1:R]
    i = [act(:PINV, pb.i, :IA, ri) - relv(relq.i[ri]) * sc[ri] for ri in 1:R]
    n = [(ri in IVR ? act(:PNV, pb.n, :NVA, ri) : 0.0) - relv(relq.n[ri]) * sc[ri] for ri in 1:R]
    return (; c, g, i, n, x = tr.xg, m = tr.mg)
end

"The system's exports and imports at current prices: across its outer border, none within."
function _external_nominal(dc, fl, pm, pfx)
    (; M, S, nS, d, rowdem, keep_external, pub, natfx, nb, scn) = dc
    keep_external || return (0.0, 0.0)
    x = sum(value(rowdem[S[i]]) * value(M[:PD][S[i]]) for i in 1:nS if d.exp0[i] > 0;
            init = 0.0)
    m = sum(pm[i] * fl.mq[i] for i in 1:nS; init = 0.0) + pfx * (sum(fl.Fm) + sum(fl.Fnm))
    # a national stock activity's import content, which no regional column holds
    if !pub && nb.n > 0
        q = natfx !== nothing && haskey(natfx, :NVA) ? sum(value, natfx[:NVA]) :
            sum(national_imports(d.m_n0)) * value(M[:NVA])
        m += pfx * q
    end
    pub || (m -= pfx * scn[] * sum(national_import_release, (d.m_g0, d.m_i0, d.m_n0)))
    return (x, m)
end

"The national agents' spending at current purchasers' prices, less releases at their prices."
function _national_spending(dc)
    (; M, nb, relq, relv, scn) = dc
    act(p, b, a) = value(M[p]) * b * value(M[a])
    return (g = act(:PG, nb.g, :GA) - relv(relq.g[1]) * scn[],
            i = act(:PINV, nb.i, :IA) - relv(relq.i[1]) * scn[],
            n = (nb.n > 0 ? act(:PNV, nb.n, :NVA) : 0.0) - relv(relq.n[1]) * scn[])
end

"The system's spending at current purchasers' prices by category, and its outer trade."
function _aggregate_nominal(dc, fl, pm, pfx, sp)
    x, m = _external_nominal(dc, fl, pm, pfx)
    pb = dc.pub ? (g = sum(sp.g), i = sum(sp.i), n = sum(sp.n)) : _national_spending(dc)
    return (c = sum(sp.c), pb..., x, m)
end

"Each region's spending at current purchasers' prices, C + G + I + N + X - M, regional agents."
function _expenditure_nominal(dc, fl, P, pm, pfx; tr = _trade_nominal(dc, fl, P, pm, pfx))
    @boxed (; mm, M, Rg, R, pb, IVR, sc, relq, relv, hhlev, hhcarb) = dc
    xm = tr.xm
    act(p, b, a, ri) = value(M[p][Rg[ri]]) * b[ri] * value(M[a][Rg[ri]])
    return [_cbud(mm, Rg[ri]) + hhlev(Rg[ri]) + hhcarb(ri) + act(:PG, pb.g, :GA, ri) +
            act(:PINV, pb.i, :IA, ri) + (ri in IVR ? act(:PNV, pb.n, :NVA, ri) : 0.0) -
            (relv(relq.g[ri]) + relv(relq.i[ri]) + relv(relq.n[ri])) * sc[ri] + xm[ri]
            for ri in 1:R]
end
