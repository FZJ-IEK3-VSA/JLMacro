# Baseline calibration, the growth frame: scale indices from the driver paths, and the growth check.

"What the growth frame reads of a build: regions, sectors, labour weights and the build's flags."
function _gf_data(mm)
    d, o = mm.d, mm.opts
    R = length(d.regions)
    J = [collect(sectors_in(d, ri)) for ri in 1:R]
    l0s = o.skills ? d.l0_skill : nothing
    return (; regions = d.regions, sectors = d.sectors, skills = d.skills, J, l0 = d.l0, l0s,
            wk = o.skills ? [vec(sum(l0s[J[ri], :]; dims = 1)) for ri in 1:R] : nothing,
            natw = d.bhi_r ./ sum(d.bhi_r), scaled = o.baseline_scale, ext = has_external(o),
            ret = o.capital_supply === :return)
end

# how the frame's refusals name its options and the way out of framing
const GF_NAMES = (external = :external, capital = :capital, none = "do not frame",
                  scale = "leave scale and scale_pop at their defaults, or do not frame",
                  ext = "set external = :user")
const BL_GF_NAMES = (external = :frame_external, capital = :frame_capital,
                     none = "set frame = :none",
                     scale = "leave scale and scale_pop at their defaults, or set frame = :none",
                     ext = "set frame_external = :user")

"Weighted mean of `x` written about one, exactly `x` where uniform; refused where none weigh."
function _gf_mean(w, x, r, what, t)
    allequal(x) && return first(x)
    s = sum(w)
    s > 0 || refuse("growth frame: period $t: region $r has no benchmark labour to weigh its \
        $what by, and they differ; give them one path in that region")
    return 1 + sum(w[i] * (x[i] - 1) for i in eachindex(x)) / s
end

"A driver's value at key and period t, refused unless positive and finite."
function _gf_read(f, what, key, t)
    v = f(key..., t)
    v isa Real && isfinite(v) && v > 0 && return Float64(v)
    refuse("growth frame: period $t: $what of $(join(key, ", ")) is $v; the frame's indices \
        need a positive, finite driver; give one")
end

"Labour supply, scale and external index tables over periods 1:T; period 1 is the benchmark."
function _gf_tables(fd, dyn)
    T, R = dyn.n_periods, length(fd.regions)
    L, A = ones(R, T), ones(R, T)
    for t in 2:T, ri in 1:R
        r, Jr = fd.regions[ri], fd.J[ri]
        l = _gf_read(dyn.lref, :lref, (r,), t)
        ph = [_gf_read(dyn.phil, :phil, (fd.sectors[j],), t) for j in Jr]
        if fd.l0s === nothing
            x, w = ph, fd.l0[Jr]
        else
            ls = [_gf_read(dyn.lref_skill, :lref_skill, (r, k), t) for k in fd.skills]
            l *= _gf_mean(fd.wk[ri], ls, r, "lref_skill", t)
            x = [ph[i] * _gf_read(dyn.phils, :phils, (fd.sectors[j], k), t)
                 for (i, j) in enumerate(Jr) for k in fd.skills]
            w = [fd.l0s[j, k] for j in Jr for k in eachindex(fd.skills)]
        end
        what = fd.l0s === nothing ? "phil" : "phil and phils"
        L[ri, t], A[ri, t] = l, isempty(x) ? 1.0 : _gf_mean(w, x, r, what, t)
    end
    S = L .* A
    # the core's national weights, written about one as its own index is
    X = [allequal(view(S, :, t)) ? S[1, t] : 1 + sum(fd.natw .* (view(S, :, t) .- 1))
         for t in 1:T]
    return L, S, X
end

"The growth frame on build data `fd`, its indices from the paths of `tables`, refusals as `nm`."
function _growth_frame(fd, dyn, external, capital, keep_kref, nm; tables = dyn)
    external in GROWTH_FRAME_VALUES.external || refuse("growth frame: unknown $(nm.external) \
        $(repr(external)); pick from :regions, :user")
    capital in GROWTH_FRAME_VALUES.capital || refuse("growth frame: unknown $(nm.capital) \
        $(repr(capital)); pick from :linked, :user")
    fd.scaled || refuse("the growth frame sets the scale indices, which baseline_scale = false \
        does not build; build with ModelOptions(baseline_scale = true), or $(nm.none)")
    dyn.baseline_paths === nothing || refuse("growth frame: dyn is marked as a baseline, and the \
        frame sets scale indices its mark does not hold; frame the unmarked dyn, then mark the \
        result with as_baseline")
    bad = setdiff(keep_kref, fd.regions)
    isempty(bad) || refuse("growth frame: keep_kref names $(join(bad, ", ")), not a region of \
        this dataset; name regions as in mm.d.regions")
    T = dyn.n_periods
    for f in (:scale, :scale_pop), t in 2:T, r in fd.regions
        v = getfield(dyn, f)(r, t)
        v == 1 || refuse("the growth frame sets $f from the driver paths, and dyn gives $f of \
            $r as $v in period $t; $(nm.scale)")
    end
    setk = capital === :linked && !dyn.capital_accum && !fd.ret
    kr = setk ? setdiff(fd.regions, keep_kref) : String[]
    # indices of another dyn's paths, a held baseline's, carry this dyn's kref as a factor
    own = tables === dyn
    for r in (own ? kr : String[]), t in 2:T
        v = dyn.kref(r, t)
        v == 1 || refuse("the growth frame sets kref from scale under $(nm.capital) = :linked, \
            and dyn gives kref of $r as $v in period $t; set $(nm.capital) = :user, or leave \
            kref at 1")
    end
    setx = external === :regions && fd.ext
    for t in 2:T
        v = setx ? dyn.scale_external(t) : 1
        v == 1 || refuse("the growth frame sets scale_external from the regions' scale under \
            $(nm.external) = :regions, and dyn gives $v in period $t; $(nm.ext)")
    end
    L, S, X = _gf_tables(fd, tables)
    ix = Dict(r => i for (i, r) in enumerate(fd.regions))
    at(M, r, t) = M[ix[r], clamp(t, 1, T)]
    kw = (scale = (r, t) -> at(S, r, t), scale_pop = (r, t) -> at(L, r, t))
    if setk
        ks, uk = Set(kr), dyn.kref
        kw = (kw..., kref = (r, t) -> r in ks ? (own ? at(S, r, t) : at(S, r, t) * uk(r, t)) :
                                    uk(r, t))
    end
    setx && (kw = (kw..., scale_external = t -> X[clamp(t, 1, T)]))
    # an additive path that rides the index reads the one set here
    return _bind_shifts(_with(dyn; kw...))
end

"`dyn` with its riding shifts on its own scale index, bound by their type's method; else `dyn`."
function _bind_shifts(dyn)
    fs = fieldnames(DynOptions)
    i = findfirst(f -> getfield(dyn, f) isa AbstractShift, fs)
    return i === nothing ? dyn : _bind_shifts(getfield(dyn, fs[i]), dyn)
end

"`dyn` with scale, scale_pop, kref and scale_external set from its own driver paths."
growth_frame(mm, dyn; external = GROWTH_FRAME_DEFAULTS.external,
             capital = GROWTH_FRAME_DEFAULTS.capital,
             keep_kref = copy(GROWTH_FRAME_DEFAULTS.keep_kref)) =
    _growth_frame(_gf_data(mm), dyn, external, capital, collect(String, keep_kref), GF_NAMES)

# each column's class on a balanced path; `_growth_factor` and `growth_deviations` read them
const GROWTH_CLASSES = Dict(
    :agg => Dict(:period => :key, :gdp => :q, :consumption => :q, :government => :q,
                 :investment => :q, :inventories => :q, :exports => :q, :imports => :q,
                 :co2 => :q, :ev => :ev, (c => :q for c in AGG_ACCOUNTS)...,
                 (c => :q for c in GAS_COLUMNS)...),
    :regional => Dict(:period => :key, :region => :key, :gdp => :q, :income => :q,
                      :consumption => :q, :savings => :q, :employment => :n, :heads => :n,
                      :hours => :n, :wage => :w, :rental => :k, :unemployment => :p,
                      :mig_scale => :p, :cpi => :p, :consumer_price => :p,
                      :output_price => :p, :government => :q, :investment => :q,
                      :inventories => :q, :exports => :q, :imports => :q, :co2 => :q,
                      :ev => :ev, :debt => :stock, :nfa => :stock, :fiscal_rate => :p,
                      :fiscal_scale => :p, :fiscal_lump_sum => :qloop, :tax_revenue => :q,
                      :deficit => :q, :capital => :kq, :net_product => :q, :gni => :q,
                      :co2_footprint => :q, :gdp_nominal => :q,
                      :gdp_nominal_expenditure => :q, :household_energy => :q,
                      :investment_volume => :q, :investment_price => :p, :net_lending => :q,
                      :equity_flow => :q,
                      :supernumerary_income => :q, :household_co2 => :q,
                      :government_co2 => :q, :capital_income_inflow_nominal => :qnet,
                      :foreign_savings => :lever, (c => :q for c in REGIONAL_ACCOUNTS)...,
                      (c => :q for c in GAS_COLUMNS)...),
    :sectoral => Dict(:period => :key, :sector => :key, :output => :q, :price => :p,
                      :co2 => :q, (c => :q for c in SECTOR_ACCOUNTS)...,
                      (c => :q for c in LES_SECTOR_COLUMNS)...,
                      (c => :q for c in GAS_COLUMNS)..., :permit_price => :p,
                      :free_permits => :q, :free_value => :q, :resource_supply => :q,
                      :resource_price => :p, :resource_rent => :q),
    :household => Dict(:period => :key, :sector => :key, :region => :key, :consumption => :q,
                       :committed => :q, :price => :p, :basic_price => :p,
                       :purchaser_price => :p, :content => :q, :content_basic_price => :p,
                       :content_purchaser_price => :p),
    :final => Dict(:period => :key, :user => :key, :region => :key, :sector => :key,
                   :purchase => :q, :price => :p, :purchaser_price => :p,
                   :release => :q),
    :skill => Dict(:period => :key, :region => :key, :skill => :key, :employment => :n,
                   :heads => :n, :hours => :n, :wage => :w, :unemployment => :p,
                   :labour_scale => :n),
    # solver diagnostics claim their bounds; readings, labels and unbounded counts claim nothing
    :status => Dict(:period => :key, :status => :claim, :units => :none, :solves => :none,
                    :budget_iters => :claim, :budget_resid => :claim, :budget_worst => :none,
                    :fiscal_iters => :claim, :fiscal_resid => :claim, :ets_iters => :claim,
                    :ets_resid => :claim, :steer_steps => :claim, :steer_gap => :claim,
                    :steer_noise => :none, :steer_first_gap => :none,
                    :steer_shift => :none, :twin_status => :claim, :nfa_rate => :none,
                    :nfa_departure => :none, :nfa_steps => :claim, :nfa_residual => :claim,
                    :nfa_tol => :none, :anchor_scale => :p, :polishes => :none,
                    :ets_worst => :none),
    # each segment's cap and gap are inputs and the solver's; price and emissions move
    :ets => Dict(:period => :key, :segment => :key, :permit_price => :p, :emissions => :q,
                 :cap => :none, :residual => :none, :free_permits => :q, :free_value => :q),
    :duties => Dict(:period => :key, :region => :key, (u => :q for u in DUTY_USERS)...))

# the statuses a run accepts as a solved period
const SOLVED_STATUS = ("LOCALLY_SOLVED", "OPTIMAL")

# each count's cap, the last step its loop records there, and whether a row met its tolerance
_claim_counts(dy, nagent) = (
    budget_iters = (BUDGET_MAX_ITER, BUDGET_MAX_ITER,
                    (df, i) -> df.budget_resid[i] <= dy.current_rtol),
    fiscal_iters = (FISCAL_MAX_ITER, FISCAL_MAX_ITER - 1,
                    (df, i) -> df.fiscal_resid[i] <= dy.current_rtol),
    ets_iters = (_ets_budget(dy.ets_rtol), _ets_budget(dy.ets_rtol),
                 (df, i) -> df.ets_resid[i] <= dy.ets_rtol),
    # the steer's gap is met within one tolerance and the period's noise, as its loop reads it
    steer_steps = (steer_max_steps(nagent), steer_max_steps(nagent),
                   (df, i) -> df.steer_gap[i] <= 1 + (isnan(df.steer_noise[i]) ? 0.0 :
                                                      df.steer_noise[i])),
    # the foreign rate's residual is met within the reading's tolerance, its loop's exit test
    nfa_steps = (NFA_READ_MAX_STEPS, NFA_READ_MAX_STEPS,
                 (df, i) -> "nfa_tol" in names(df) && abs(df.nfa_residual[i]) <= df.nfa_tol[i]))

# each residual's tolerance and the column that shows its loop ran in a period
_claim_resids(dy) = (budget_resid = (dy.current_rtol, :budget_iters),
                     fiscal_resid = (dy.current_rtol, :fiscal_iters),
                     ets_resid = (dy.ets_rtol, :ets_iters))

"A status column's worst share of the bound it claims on a run of `dy` steering `nagent` agents."
function _status_claim(df, c, dy, nagent)
    x = df[!, c]
    c === :status && return all(in(SOLVED_STATUS), x) ? 0.0 : Inf
    c === :twin_status && return all(in(("", SOLVED_STATUS...)), x) ? 0.0 : Inf
    worst(v) = maximum(v; init = 0.0)
    if haskey(_claim_counts(dy, nagent), c)
        cap, last, met = getfield(_claim_counts(dy, nagent), c)
        # a loop stopped at its cap fails, unless its residual met the tolerance on that step
        stop(i) = x[i] >= last && !met(df, i)
        return worst(stop(i) ? Inf : x[i] / cap for i in eachindex(x))
    end
    if haskey(_claim_resids(dy), c)
        tl, ic = getfield(_claim_resids(dy), c)
        # a residual is due where its loop ran, so a NaN there fails
        return worst(isnan(x[i]) ? (df[i, ic] > 0 ? Inf : 0.0) : x[i] / tl for i in eachindex(x))
    end
    if c === :nfa_residual
        # a residual is due where the rate was read; its tolerance is the extended detail's
        due = [!isnan(z) for z in df.nfa_departure]
        "nfa_tol" in names(df) || return any(due .| .!isnan.(x)) ? Inf : 0.0
        return worst(isnan(x[i]) ? (due[i] ? Inf : 0.0) : abs(x[i]) / df.nfa_tol[i]
                     for i in eachindex(x))
    end
    # the steer's gap is in units of its tolerance, past which only the period's noise may sit
    c === :steer_gap || error("status column $c carries no claim")
    v = x ./ (1 .+ map(n -> isnan(n) ? 0.0 : n, df.steer_noise))
    # the gap is due where the steer ran: past the benchmark, its twin's status recorded
    due(i) = df.period[i] > 1 && df.twin_status[i] != ""
    return worst(isnan(v[i]) ? (due(i) ? Inf : 0.0) : v[i] for i in eachindex(v))
end

"Each region's benchmark spending that ev counts from on a balanced path, and the total as \"\"."
function growth_ev_base(mm)
    e = [ev_base(mm, ri) for ri in eachindex(mm.d.regions)]
    return Dict(("" => sum(e)), (r => e[ri] for (ri, r) in enumerate(mm.d.regions))...)
end

"Factor of class c in period t: scale, population, income per head, phik, scale over phik, one."
_growth_factor(c, ix, t) = c in (:q, :qloop, :qnet, :lever) ? ix.s(t) : c in (:n, :qn) ? ix.n(t) :
    c === :w ? ix.s(t) / ix.n(t) : c === :k ? ix.k(t) : c === :kq ? ix.s(t) / ix.k(t) : 1.0

"The stocks' compounding rates and whether the opening stock rides the index."
_growth_law(dy) = (debt = dy.debt_interest_incidence === :government ? 0.0 : dy.debt_interest,
                   nfa = dy.nfa_interest, cr = dy.stock_path === :constant_ratio)

# values enter their balance rows at unit weight, so PATH resolves one to its row tolerance
const VALUE_CLASSES = (:q, :qloop, :qnet, :ev, :cfc_held, :qn, :qfix, :lever)

"The LES columns' classes on the path of ix under dy, or why a column has no single index."
function _les_classes(dy, ix)
    ci = dy.committed_index
    # committed quantities ride the committed index; the movers' scale stays at its twin's
    k = ci === :scale ? :q : ci === :population ? :qn : :qfix
    on = all(t -> isapprox(_growth_factor(k, ix, t), ix.s(t); rtol = 1e-12), 1:dy.n_periods)
    why = "supernumerary income is spending on the scale less committed spending on \
        committed_index = :$ci, which leaves the scale on this path, so it follows no one index"
    return Dict((:sectoral, :household_committed_spending) => k, (:household, :committed) => k,
                (:regional, :supernumerary_income) => on ? :q : why)
end

"Column c's class in frame fr: the caller's, the LES rule's on this path, else its frame's."
_column_class(fr, c, ix, lc) =
    get(ix.over, (fr, c), get(lc, (fr, c), get(GROWTH_CLASSES[fr], c, :unclassified)))

"Each column's worst deviation from the balanced path of mm under dy, on period one or `ref`."
function growth_deviations(res, ix, mm, dy; ref = nothing, tol = 1e-7,
                           solver_floor = PATH_DEFAULT_TOLERANCE)
    worst = Dict{Tuple{Symbol,Symbol},Any}()
    eb = growth_ev_base(mm)
    # the debt steer's agents, whose count sets its step cap
    na = mm.opts.public_agents === :regional ? length(mm.d.regions) : 1
    # the fiscal loop's transfer settles to current_rtol of government spending, as a level
    gl = hasproperty(res, :agg) ?
         res.agg.government .* (dy.agg_units === :legacy ? mm.d.g0 : 1.0) : Float64[]
    lc = mm.opts.les ? _les_classes(dy, ix) : Dict()
    lsh = lever_shares(mm.d, mm.opts)
    for (fr, df) in pairs(res)
        cls = GROWTH_CLASSES[fr]
        foreach(c -> haskey(cls, c) || (worst[(fr, c)] = :unclassified), Symbol.(names(df)))
        if fr === :status
            # the claims hold on the run and on its flat twin alike
            for c in Symbol.(names(df))
                get(cls, c, :none) === :claim || continue
                st = ref === nothing ? (df,) : (df, ref.status)
                worst[(fr, c)] = maximum(z -> _status_claim(z, c, dy, na), st)
            end
        end
        nrow(df) == 0 && continue
        rf = ref === nothing ? nothing : getfield(ref, fr)
        ks = [c for c in Symbol.(names(df)) if get(cls, c, :none) === :key && c !== :period]
        rows = [findall(==(k), eachrow(df[!, ks])) for k in unique(eachrow(df[!, ks]))]
        T = maximum(df.period)
        hasgdp = :gdp in Symbol.(names(df))
        for c in Symbol.(names(df))
            k = haskey(cls, c) ? _column_class(fr, c, ix, lc) : :none
            # a column with no one index on this path is excluded, its reason in its place
            k isa String && (worst[(fr, c)] = k; continue)
            k in (:key, :none, :claim) && continue
            w = 0.0
            for ix_ in rows
                x = df[ix_, c]
                xr = rf === nothing ? fill(x[1], T) : rf[ix_, c]
                y = hasgdp ? df[ix_, :gdp] : ones(T)
                # a near-zero column's floor: its scale, a millionth of a price or GDP, a value's
                fl = max(1e-6 * maximum(abs, df[!, c]), k === :p ? 1e-6 : 0.0,
                         hasgdp && k !== :p ? 1e-6 * abs(y[1]) : 0.0,
                         k in VALUE_CLASSES ? solver_floor / tol : 0.0, floatmin())
                loop(t) = k === :qloop && !isempty(gl) ? dy.current_rtol * abs(gl[t]) / tol : 0.0
                for t in 2:T
                    if k === :stock && rf === nothing
                        w = max(w, abs(x[t] / y[t] - x[1] / y[1]))
                    elseif k === :stock
                        # the net flow past the compounded lag, the opening on the index if scaled
                        i, x0 = get(ix.law, c, 0.0), ix.law.cr ? x[1] : 0.0
                        nf(z, f) = z[t] - x0 * f(t) - (1 + i) * (z[t - 1] - x0 * f(t - 1))
                        w = max(w, abs(nf(x, ix.s) - ix.s(t) * nf(xr, _ -> 1.0)) / y[t])
                    elseif k === :cfc_held
                        # gdp less net product is the benchmark stock's capital consumption
                        e = y[t] - (y[1] - x[1])
                        w = max(w, abs(x[t] - e) / max(abs(e), fl))
                    elseif k === :ev
                        # ev gains the index (per head under :per_head) on its base E, its scale
                        E = eb[:region in ks ? df[first(ix_), :region] : ""]
                        gf = dy.welfare_basis === :per_head ? ix.s(t) / ix.n(t) : ix.s(t)
                        e = gf * xr[t] + (gf - 1) * E
                        w = max(w, abs(x[t] - e) / max(abs(e) + abs(E), fl))
                    elseif k === :lever
                        # each part of the lever read on the budget it lands in
                        th = lsh[findfirst(==(df[ix_[1], :region]), mm.d.regions)]
                        e, cb = xr[t] * ix.s(t), df[ix_, :consumption][t]
                        ib = iszero(th) ? 0.0 : abs(df[ix_, :investment][t])
                        w = max(w, abs(x[t] - e) / max(abs(e), isone(th) ? 0.0 : abs(cb), ib, fl))
                    elseif k === :qnet
                        # a net of two rentals of GDP's order carries their error: read on GDP
                        e = xr[t] * ix.s(t)
                        w = max(w, abs(x[t] - e) / max(abs(e), abs(y[t]), fl))
                    else
                        e = xr[t] * _growth_factor(k, ix, t)
                        w = max(w, abs(x[t] - e) / max(abs(e), fl, loop(t)))
                    end
                end
            end
            worst[(fr, c)] = w
        end
    end
    return worst
end

"Columns off the path: unclassified, not a number, or past their class's tolerance."
growth_off_path(worst; tol = 1e-7, stock_tol = 1e-9) =
    sort([(f, c, w) for ((f, c), w) in worst if !(w isa String) &&
          (w === :unclassified || !(w <= _growth_tol(GROWTH_CLASSES[f][c], tol, stock_tol)))])

"Columns with no one index on the path, excluded from the check, and why."
growth_unindexed(worst) = sort([(f, c, w) for ((f, c), w) in worst if w isa String])

"The tolerance of a column class: a stock's, a status claim's one, else the rest's."
_growth_tol(k, tol, stock_tol) = k === :stock ? stock_tol : k === :claim ? 1.0 : tol


"The rules of a build and dyn that read a lagged level, which scale_lags = :raw leaves unscaled."
function growth_lag_readers(mm, dyn)
    o, d = mm.opts, mm.d
    out = String[]
    add(c, s) = c && push!(out, s)
    dcl, bal = deficit_closure_of(o), o.fiscal === :balanced
    duty = o.armington !== :none && !isempty(o.tariff) || !isempty(o.import_duty) ||
           !isempty(cbam_cells(d, o))
    add(o.household === :rule && any(r -> household_closure(dyn, r) === :scarred, d.regions),
        "the scarred household rule")
    add(any(!iszero, dyn.gov_income_elasticity), "gov_income_elasticity")
    add(!bal && dcl === :anticipated, "anticipated receipts")
    add(!bal && dcl in (:realised, :real) && duty, "spent duty")
    add(dyn.investment_closure === :keynesian, "keynesian investment")
    add(dyn.inventory_rule === :output, "inventory_rule = :output")
    hold = dyn.debt_target_base === :target_holding
    add(dyn.debt_target !== nothing, hold ? "debt_target on the holding deficit" : "debt_target")
    add(o.external.target === :gdp_share, "the external target's GDP share")
    return out
end

"Each option value in force whose path is not balanced by design: its key and the law it names."
function _growth_notes(mm, dyn, n, a, external, capital)
    d, o, T, g = mm.d, mm.opts, dyn.n_periods, n * a
    out = Pair{Symbol,String}[]
    n == 1 && a == 1 && return out
    law(c, k, s) = c && push!(out, k => s)
    clr = wage_clears(d, o)
    curve = any(!all(clr[ri, :]) for ri in eachindex(d.regions) if _behavioural(mm, d.regions[ri]))
    law(dyn.labour_index === :none && a != 1 && curve, :labour_index, "labour_index = :none: the \
        wage rule is not per efficiency unit, so productivity growth moves unemployment\
        $(dyn.migration === :none ? "" : ", and persons migrate after the unemployment it moves")")
    rd = growth_lag_readers(mm, dyn)
    law(dyn.scale_lags === :raw && g != 1 && !isempty(rd), :scale_lags, "scale_lags = :raw: \
        lagged levels enter unscaled, so the rules that read them fall behind their trend: \
        $(join(rd, ", "))")
    ci = dyn.committed_index
    law(o.les && ci === :fixed && g != 1, :committed_index, "committed_index = :fixed: LES \
        committed quantities stay at their benchmark, so the consumption mix drifts as income \
        outgrows them")
    law(o.les && ci === :population && a != 1, :committed_index, "committed_index = \
        :population: LES committed quantities follow population, and productivity raises income \
        per head above them, so the consumption mix drifts")
    caps = any(isfinite(dyn.caps(s, t)) for s in cap_sector_set(d, o) for t in 2:T)
    law(dyn.cap_index === :fixed && caps && g != 1, :cap_index, "cap_index = :fixed: the output \
        cap holds its benchmark level, so it binds harder each period")
    law(resource_split(d, o) !== nothing && dyn.resource_index === :fixed && g != 1,
        :resource_index, "resource_index = :fixed: a natural resource's endowment holds its \
        path while the economy grows, so its price rises with it")
    law(_ets_fixed_caps(o, dyn) && g != 1,
        :ets_cap_index, g > 1 ? "ets_cap_index = :fixed: the permit cap holds its kg while the \
        economy grows, so the permit price rises with it" : "ets_cap_index = :fixed: the permit \
        cap holds its kg while the economy shrinks, so emissions stay at or below it and the \
        permit price falls with it")
    law(dyn.capital_accum && dyn.capital_growth === :none, :capital_growth, "capital_growth = \
        :none: the stock grows at g only on the base (i - di) / (depreciation + g - 1), which no \
        flat twin shares, so the run is checked against its own period one")
    # under :constant_ratio the coupon is paid on the departure, none on the ratio
    law(dyn.stock_path === :law && !isempty(_gc_coupons(dyn)), :interest, "debt0 or nfa0 with \
        interest under stock_path = :law: the coupon on the opening stock is income or spending, \
        so the deficit and trade leave their bases")
    rb = dyn.stock_root_basis === :ratio
    law(!isempty(_gc_displaced(o, dyn)), :displaced, "debt0 or nfa0 under a feedback that \
        steers it: " * (dyn.stock_path === :constant_ratio ? "under stock_path = \
        :constant_ratio the stock holds its ratio to the index, and the steer " : "the steer ") *
        (rb ? "closes a departure over the index at the flat path's speed, so the stock over \
        the index is the flat twin's" : _gc_flat_index(mm, dyn) ? "erodes a departure as on the \
        flat path, population and productivity offsetting" : g > 1 ? "erodes a departure \
        faster against a growing economy than on the flat path" : "erodes a departure slower \
        against a shrinking economy than on the flat path"))
    law(dyn.debt_target !== nothing, :debt_target, "debt_target: debt_target_base = \
        :benchmark_offset settles the stock at b·s/(1 − (f − k)/G) + kτ·y/(1 − (f − k)/Gy), off \
        the target's share; :target_holding settles it on the share")
    law(capital === :user && !dyn.capital_accum && o.capital_supply !== :return, :capital,
        "capital = :user: kref is the user's own path, and the stock is balanced only where it \
        follows scale")
    law(external === :user && has_external(o), :external, "external = :user: scale_external is \
        the user's own path, and the external account is balanced only where it follows the \
        regions' weighted scale")
    return out
end

"The stocks on which a coupon is paid: an opening stock at a non-zero rate."
_gc_coupons(dy) = [s for (s, on) in
    ((:debt, any(!iszero, dy.debt0) && any(!iszero, dy.debt_interest)),
     (:nfa, any(!iszero, dy.nfa0) && any(!iszero, dy.nfa_interest))) if on]

"The stocks a feedback steers off their opening: :debt under :path, :nfa under :consumption."
_gc_displaced(o, dy) = [s for (s, on) in
    ((:debt, any(!iszero, dy.debt0) && debt_feedback_of(o, dy) === :path),
     (:nfa, any(!iszero, dy.nfa0) && nfa_feedback_of(o, dy) === :consumption)) if on]

"The region-by-period matrix of a regional column, nothing where the frame has none."
_gc_mat(res, c, R) = c in propertynames(res.regional) ? reshape(res.regional[!, c], R, :) : nothing

"Each region's scale, the national scale and the lag adjustment of `dy`, periods 1:T."
function _gc_scales(mm, dy, T)
    rs, w = mm.d.regions, mm.d.bhi_r ./ sum(mm.d.bhi_r)
    sc = [t == 1 ? 1.0 : Float64(dy.scale(r, t)) for r in rs, t in 1:T]
    scn = [1 + sum(w .* (view(sc, :, t) .- 1)) for t in 1:T]
    adj = dy.scale_lags === :adjusted
    lag = [adj && t > 1 ? sc[ri, t] / sc[ri, t - 1] : 1.0 for ri in eachindex(rs), t in 1:T]
    # on a closed table the foreign claims ride the world index where the regions' indices differ
    zs = zero_sum(mm.d, mm.opts)
    wd(t) = zs && !(allequal(view(sc, :, t)) && allequal(view(sc, :, max(t - 1, 1))))
    xs = [wd(t) ? scn[t] : sc[ri, t] for ri in eachindex(rs), t in 1:T]
    xp = [t == 1 ? 1.0 : wd(t) ? scn[t - 1] : sc[ri, t - 1] for ri in eachindex(rs), t in 1:T]
    return (; sc, scn, lag, xs, xp)
end

"Worst residual of a stock's recursion (:debt or :nfa) over world GDP, and why none is read."
function growth_stock_residual(mm, dy, res, stock)
    o, d, R = mm.opts, mm.d, length(mm.d.regions)
    y = _gc_mat(res, :gdp, R)
    T = size(y, 2)
    (; sc, scn, xs, xp) = _gc_scales(mm, dy, T)
    Y, w = vec(sum(y; dims = 1)), 0.0
    if stock === :debt
        pub = o.public_agents === :regional
        D, def, cpi = _gc_mat(res, :debt, R), _gc_mat(res, :deficit, R), _gc_mat(res, :cpi, R)
        def === nothing && return missing, "the regional frame records no deficit"
        rp = debt_deviation_basis_of(o, dy) === :real ? cpi ./ cpi[:, 1] : ones(R, T)
        gov = dy.debt_interest_incidence === :government
        # the opening stock rides the index under :constant_ratio, its coupon on the departure
        acc = dy.stock_path === :law
        for i in 1:(pub ? R : 1), t in 2:T
            ap = pub ? rp[i, t] : sum(d.c0_r .* rp[:, t]) / sum(d.c0_r)
            s, sp = pub ? (sc[i, t], sc[i, t - 1]) : (scn[t], scn[t - 1])
            f, d0 = gov ? 1.0 : 1 + _perreg(dy.debt_interest, i), _perreg(dy.debt0, i)
            b = acc ? f * D[i, t - 1] : f * (D[i, t - 1] - d0 * sp) + d0 * s
            e = b + def[i, t] - (dy.debt_accumulation === :deficit ? 0.0 : def[i, 1] * ap * s)
            w = max(w, abs(D[i, t] - e) / Y[t])
        end
        return w, ""
    end
    N, nom = _gc_mat(res, :nfa, R), dy.nfa_basis === :current_account
    # the current account nets each region's lending row and the equity flow it books
    nl, eq = _gc_mat(res, :net_lending, R), _gc_mat(res, :equity_flow, R)
    nom && (nl === nothing || eq === nothing) && return missing, "nfa_basis = :current_account \
        accumulates net lending and the equity flow, which the regional frame records at \
        report_detail = :extended under regional agents only"
    tb = nom ? nl .- eq : _gc_mat(res, :exports, R) .- _gc_mat(res, :imports, R)
    # paid interest reaches the lending row, so the stock accrues none of its own
    paid = nom && o.nfa_interest_incidence === :paid
    cr = dy.stock_path === :constant_ratio
    for ri in 1:R, t in 2:T
        j, n0 = paid ? 0.0 : _perreg(dy.nfa_interest, ri), cr ? _perreg(dy.nfa0, ri) : 0.0
        x, x1 = xs[ri, t], xp[ri, t]
        e = (1 + j) * (N[ri, t - 1] - n0 * x1) + n0 * x + tb[ri, t] - tb[ri, 1] * x
        w = max(w, abs(N[ri, t] - e) / Y[t])
    end
    return w, ""
end

"A steered stock's departures over its index from its opening, the flat twin's, and their scale."
function _gc_departures(mm, dy, res, rf, stock)
    R, pub = length(mm.d.regions), mm.opts.public_agents === :regional
    X, Xf = _gc_mat(res, stock, R), _gc_mat(rf, stock, R)
    T = size(X, 2)
    (; sc, scn, xs) = _gc_scales(mm, dy, T)
    reg = stock === :nfa || pub
    # the foreign claims ride the foreign index, the world's on a closed table under unequal growth
    ix = stock === :nfa ? xs : sc
    cand = reg ? (1:R) : (1:1)
    rows = [i for i in cand if !iszero(X[i, 1])]
    isempty(rows) && (rows = collect(cand))
    # world product over the index, the scale a stock's ratio is read on
    Yf = vec(sum(_gc_mat(rf, :gdp, R); dims = 1))
    cr = dy.stock_path === :constant_ratio
    at(i, t) = reg ? ix[i, t] : scn[t]
    dep = [(i, X[i, t] / at(i, t) - (cr ? X[i, 1] : 0.0), Xf[i, t] - (cr ? X[i, 1] : 0.0), t)
           for i in rows for t in 1:T]
    return dep, Yf, X, at
end

"Worst ratio of a displaced stock's departure over its index to the flat twin's, or its inverse."
function growth_erosion(mm, dy, res, rf, stock; stock_tol = 1e-9)
    dep, Yf, _, at = _gc_departures(mm, dy, res, rf, stock)
    w = 0.0
    for (k, (i, g, f, t)) in enumerate(dep)
        # a departure opens alike on both paths, and erodes from the period after it is open
        (t == 1 || abs(dep[k - 1][3]) <= stock_tol * Yf[t - 1]) && continue
        # departures within the stock recursion's tolerance of world product are its rounding
        abs(f) <= stock_tol * Yf[t] && abs(g) <= stock_tol * Yf[t] && continue
        # over an index above one the departure erodes faster than the flat twin's, below slower
        a, b = at(i, t) < 1 ? (f, g) : (g, f)
        w = max(w, abs(b) > 0 ? abs(a) / abs(b) : Inf)
    end
    return w
end

"Whether every region's index of `dy` holds at one, to rounding, as where n · a = 1."
_gc_flat_index(mm, dy) = maximum(abs, _gc_scales(mm, dy, dy.n_periods).sc .- 1) <= 1e-12

"Worst gap over world product of a steered stock over its index to the flat twin's."
growth_ratio_gap(mm, dy, res, rf, stock) =
    (d = _gc_departures(mm, dy, res, rf, stock);
     maximum(abs(g - f) / d[2][t] for (_, g, f, t) in d[1]; init = 0.0))

"Worst gap of the debt's root over the index to the flat root less its coupon's pull over G."
function growth_root_gap(mm, dy, res, rf, stock; stock_tol = 1e-9)
    dep, Yf, _ = _gc_departures(mm, dy, res, rf, stock)
    (; sc, scn) = _gc_scales(mm, dy, maximum(x[4] for x in dep))
    pub, w = mm.opts.public_agents === :regional, 0.0
    for k in 2:length(dep)
        (i, g, f, t), (_, gp, fp, _) = dep[k], dep[k - 1]
        (t == 1 || abs(fp) <= stock_tol * Yf[t - 1]) && continue
        # the steer closes at f - θ; the coupon's pull, the flat root's rest, shrinks by G
        c = _debt_carry(dy, i) - _perreg(dy.debt_feedback_speed, i)
        G = pub ? sc[i, t] / sc[i, t - 1] : scn[t] / scn[t - 1]
        w = max(w, abs(g / gp - (c + (f / fp - c) / G)))
    end
    return w
end

"Worst gap of the foreign stock's decay, over a growing index or in level, where the twin's decays."
function growth_decay_bound(mm, dy, res, rf, stock; stock_tol = 1e-9)
    dep, Yf, _, at = _gc_departures(mm, dy, res, rf, stock)
    w = 0.0
    for k in 2:length(dep)
        (i, g, f, t), (_, gp, fp, _) = dep[k], dep[k - 1]
        (t == 1 || abs(fp) <= stock_tol * Yf[t - 1] || abs(f) >= abs(fp)) && continue
        # the share that did not decay, in level where the index shrinks and dividing by it grows
        w = max(w, abs(g) / abs(gp) * min(1.0, at(i, t) / at(i, t - 1)))
    end
    return w
end

"Whether the flat twin's steered stock leaves its indexed opening by more than its rounding."
_gc_departs(mm, dy, rf, stock; stock_tol = 1e-9) =
    (d = _gc_departures(mm, dy, rf, rf, stock);
     any(abs(f) > stock_tol * d[2][t] for (_, _, f, t) in d[1]))

"Worst residual over world GDP of the deficit against the debt_target levy, and why none is read."
function growth_levy_residual(mm, dy, res; anchored = false)
    o, d, R = mm.opts, mm.d, length(mm.d.regions)
    o.fiscal === :balanced || return missing, "debt_target steers the balanced budget only"
    hold = dy.debt_target_base === :target_holding
    anc = anchored && !hold ? _gc_status(res, :anchor_scale) : nothing
    anchored && !hold && anc === nothing && return missing, "the active anchor scales the \
        deficit rule by its level, which the status frame records at report_detail = :extended"
    yn = _gc_mat(res, :gdp_nominal, R)
    yn === nothing && return missing, "the regional frame records no gdp_nominal; build with \
        sector_accounts = true"
    pub = o.public_agents === :regional
    D, def, y = _gc_mat(res, :debt, R), _gc_mat(res, :deficit, R), _gc_mat(res, :gdp, R)
    T = size(y, 2)
    (; sc, scn, lag) = _gc_scales(mm, dy, T)
    adj = dy.scale_lags === :adjusted
    # past the horizon the index continues at its last growth
    nx(ri, t) = t < T ? Float64(dy.scale(d.regions[ri], t + 1)) : sc[ri, t]^2 / sc[ri, t - 1]
    pb, w = pub ? public_budgets(d, o) : nothing, 0.0
    for i in 1:(pub ? R : 1), t in 2:T
        a, rs = pub ? (d.regions[i], [i]) : ("", 1:R)
        f = dy.debt_interest_incidence === :government ? 1.0 : 1 + _perreg(dy.debt_interest, i)
        s, sp = pub ? (sc[i, t], sc[i, t - 1]) : (scn[t], scn[t - 1])
        k = _basis_speed(dy, _perreg(dy.debt_target_speed, i), f, s / sp)
        # the target's product: last period's on the index's growth, and next period's
        yt = sum(yn[ri, t - 1] * lag[ri, t] for ri in rs)
        yx = sum(yn[ri, t - 1] * sc[ri, t] / sc[ri, t - 1] * (adj ? nx(ri, t) / sc[ri, t] : 1.0)
                 for ri in rs)
        gb = hold ? dy.debt_target(a, t + 1) * yx - f * dy.debt_target(a, t) * yt :
             (pub ? pb.gdef[i] - pb.dg[i] : d.govdef0) * s * (anc === nothing ? 1.0 : anc[t])
        e = gb - k * (D[i, t - 1] - dy.debt_target(a, t) * yt)
        w = max(w, abs(def[i, t] - e) / sum(y[:, t]))
    end
    return w, ""
end

"A status column by period, nothing where the frame has none."
_gc_status(res, c) = c in propertynames(res.status) ? res.status[!, c] : nothing

"Depreciation rates and imputed stocks as the run's capital accumulation forms them."
function _gc_capital_base(mm, dy)
    d, R = mm.d, length(mm.d.regions)
    J(ri) = sectors_in(d, ri)
    uc(ri) = _perreg(dy.capital_user_cost, ri)
    kc = capital_cells(d, mm.opts)
    dp = dy.depreciation === :data ?
        [_per_base(uc(ri) * sum(d.cfc0[J(ri)]), sum(kc[J(ri)]),
                   () -> "the capital consumption of $(d.regions[ri])") for ri in 1:R] :
        dy.depreciation isa AbstractVector ? _region_vec(dy.depreciation, R) :
        fill(Float64(dy.depreciation), R)
    ib, cb = public_budgets(d, mm.opts), dy.capital_base
    kb = cb === :investment_ratio ? (ib.i .- ib.di) ./ max.(dp, 1e-9) :
         cb === :cfc ? [sum(d.cfc0[J(ri)]) / max(dp[ri], 1e-9) for ri in 1:R] :
         cb === :rental ? [sum(kc[J(ri)]) / max(uc(ri), 1e-9) for ri in 1:R] :
         _region_vec(cb, R)
    return dp, kb
end

"Worst relative residual of the stock recursion under capital_growth = :none, and why none is read."
function growth_capital_residual(mm, dy, res)
    o, R = mm.opts, length(mm.d.regions)
    o.capital_supply === :return && return missing, "under capital_supply = :return the \
        capital column is the return index, not the stock"
    dp, kb = _gc_capital_base(mm, dy)
    K, iv = _gc_mat(res, :capital, R), _gc_mat(res, :investment_volume, R)
    iv === nothing && return missing, "the stock grows on each region's investment volume, which \
        the regional frame records at report_detail = :extended"
    ib = public_budgets(mm.d, o)
    (; sc) = _gc_scales(mm, dy, size(K, 2))
    w = 0.0
    for ri in 1:R, t in 1:(size(K, 2) - 1)
        # the block's gross volume on its benchmark, less the netted benchmark flow on the index
        e = (1 - dp[ri]) * K[ri, t] + (ib.i[ri] * iv[ri, t] - ib.di[ri] * sc[ri, t]) / kb[ri]
        w = max(w, abs(K[ri, t + 1] - e) / max(abs(e), floatmin()))
    end
    return w, ""
end

"Worst excess of a capped output over its fixed cap, and its gap where the twin's path passes it."
function growth_cap_residual(mm, dy, res, rf)
    d = mm.d
    n, T = length(d.sectors), maximum(res.sectoral.period)
    out = reshape(res.sectoral.output, n, :)
    fo = rf === nothing ? nothing : reshape(rf.sectoral.output, n, :)
    (; sc) = _gc_scales(mm, dy, T)
    w = 0.0
    for s in cap_sector_set(d, mm.opts), t in 2:T
        c, j = dy.caps(s, t), findfirst(==(s), d.sectors)
        # a cap the run shuts its sector under is met to within itself
        (isfinite(c) && c > CAP_SHUT) || continue
        w = max(w, (out[j, t] - c) / c)
        # where the flat path on the index would pass the cap, the cap binds
        fo === nothing || sc[d.region_of[j], t] * fo[j, t] < c ||
            (w = max(w, abs(out[j, t] - c) / c))
    end
    return w
end

"Each region's productivity index of dy over periods 1:T: scale over scale_pop."
_gl_prod(mm, dy, T) = [t == 1 ? 1.0 : dy.scale(r, t) / dy.scale_pop(r, t)
                       for r in mm.d.regions, t in 1:T]

"Unemployment by behavioural cell of a run: region, skill index and the series, by_skill or not."
function _gl_unemployment(mm, res)
    d, o = mm.d, mm.opts
    by = o.labour_slack === :by_skill
    rows = Tuple{Int,Int,Vector{Float64}}[]
    for (ri, r) in enumerate(d.regions)
        _behavioural(mm, r) || continue
        if by
            sk = res.skill
            for (ki, k) in enumerate(d.skills)
                push!(rows, (ri, ki, sk.unemployment[(sk.region .== r) .& (sk.skill .== k)]))
            end
        else
            push!(rows, (ri, 1, res.regional.unemployment[res.regional.region .== r]))
        end
    end
    return rows
end

"Worst wrong-signed move of unemployment against the productivity gap, and the worst slope share."
function growth_labour_bound(mm, dy, res, rf)
    o, d = mm.opts, mm.d
    R, K, by = length(d.regions), length(d.skills), o.labour_slack === :by_skill
    beta = _lab_field(o.labour.beta, labour_axis(o), R, K, by, "labour beta")
    alpha = _lab_field(o.labour.alpha, labour_axis(o), R, K, by, "labour alpha")
    u, T = _gl_unemployment(mm, res), dy.n_periods
    uf = rf === nothing ? [(ri, ki, fill(x[1], T)) for (ri, ki, x) in u] :
         _gl_unemployment(mm, rf)
    A = _gl_prod(mm, dy, T)
    sgn, slope, curve = 0.0, 0.0, false
    fixed = Tuple{Int,Int}[]
    for ((ri, ki, x), (_, _, xf)) in zip(u, uf), t in 2:T
        b, a = beta[ri, by ? ki : 1], alpha[ri, by ? ki : 1]
        isinf(b) && continue
        b == 0 && t == 2 && push!(fixed, (ri, ki))
        # the intercept the rule sets per head falls short of the efficiency unit's by this log
        gap = log(A[ri, t]) - a * log(A[ri, t - 1])
        m = log(max(xf[t], floatmin()) / max(x[t], floatmin()))
        sgn = max(sgn, -sign(gap) * m)
        b > 0 && gap != 0 && (curve = true; slope = max(slope, b * abs(m) / abs(gap)))
    end
    why = curve ? "" : "the fixed wage rules have no slope, so only the sign is checked"
    # the prices the curve carries take up part of the gap, none in the limit of fast growth
    return (sgn, ""), (curve ? slope : missing, why), 1.0, _gl_fixed_wage(mm, dy, res, fixed)
end

"Worst gap of a fixed wage rule's wage to its recursion on the deflator, and why none is read."
function _gl_fixed_wage(mm, dy, res, cells; atol = FLOOR_BIND_ATOL)
    o, d = mm.opts, mm.d
    isempty(cells) && return missing, "no wage rule in force is fixed"
    R, K, by, lb = length(d.regions), length(d.skills), o.labour_slack === :by_skill, o.labour
    f(x, s) = _lab_field(x, labour_axis(o), R, K, by, s)
    al, ga = f(lb.alpha, "labour alpha"), f(lb.gamma, "labour gamma")
    sg = f(lb.sigma, "labour sigma")
    rg, w, F = res.regional, 0.0, ur_floor_matrix(d, o)
    u = Dict((ri, ki) => x for (ri, ki, x) in _gl_unemployment(mm, res))
    tyb = income_tax_rates(d, o)
    tyd = dy.income_tax_rate === :data ? observed_income_tax(d, o) : nothing
    ins = o.fiscal === :balanced && o.fiscal_instrument === :income_tax
    ins && lb.wedge === :income_tax && o.household !== :propensity && return missing, "the \
        wedge carries the income-tax instrument's rate as the budget loop last stepped it, \
        which no frame records"
    lifted = all(iszero, al) ? Int[] : _gl_lifted(mm, res, atol)
    skip = 0
    for (ri, ki) in cells
        r, k = d.regions[ri], by ? ki : 1
        sel = rg.region .== r
        p = lb.deflator === :cpi ? rg.cpi[sel] : rg.consumer_price[sel]
        x = by ? res.skill.wage[(res.skill.region .== r) .& (res.skill.skill .== d.skills[ki])] :
            rg.wage[sel]
        fl, uu = _ur_bound(by ? F[ri, ki] : regional_ur_floor(F)[ri]), u[(ri, ki)]
        at(t) = uu[t] <= fl + atol
        ty = _income_tax_rate(d, dy, ri, tyb[ri]; tyd)
        fr = ins ? rg.fiscal_rate[sel] : nothing
        # the net-of-tax factor on the wage, the instrument's rate on top of the driven one
        tw(t) = lb.wedge !== :income_tax ? 1.0 : (1 - ty - (ins ? fr[t] : 0.0)) / (1 - tyb[ri])
        a, g = al[ri, k], ga[ri, k]
        for t in 2:length(x)
            # a lifted period's successor lags the lifted wage, so it has no recorded recursion
            t - 1 in lifted && (skip += 1; continue)
            # the intercept on last period's wage and deflator, the deflator to sigma
            e = dy.wint(r, d.skills[ki], t) * x[t - 1]^a * p[t - 1]^(-a * g) * p[t]^sg[ri, k]
            z = x[t] * tw(t) / e - 1
            # above it only where unemployment sits on its floor and the market lifts the wage
            w = max(w, z > 0 && at(t) ? 0.0 : abs(z))
        end
    end
    skip == 0 && return w, ""
    s = "floor_lag = :lifted lags the floor-lifted wage of every period after a floor binds, \
        which no frame records"
    return skip == length(cells) * (dy.n_periods - 1) ? missing : w, s
end

"The periods a run re-solved with its floors lifted: where a floored cell sits on its floor."
function _gl_lifted(mm, res, atol)
    o, d = mm.opts, mm.d
    o.labour.floor_lag === :lifted || return Int[]
    by = o.labour_slack === :by_skill
    fr = by ? res.skill : res.regional
    on(r, k, f) = (fr.region .== r) .& (k === nothing ? trues(nrow(fr)) : fr.skill .== k) .&
                  (fr.unemployment .<= f + atol)
    return sort(unique(vcat(Int[], (fr.period[on(c...)] for c in floored_cells(d, o))...)))
end

# the growth factors n, a and n * a the bounds hold on; at 2.5 the receipts' lag bound reads 1.44
const GROWTH_FACTOR_RANGE = (0.5, 1.5)

# each lag reader's column, its frame, the sign of its response to the lag, and the bound read
const LAG_READER_COLUMNS = Dict(
    "the scarred household rule" => (:household, :consumption, 1.0, :level),
    "gov_income_elasticity" => (:public, :government, 1.0, :level),
    "anticipated receipts" => (:fiscal, :deficit, -1.0, :receipts),
    "spent duty" => (:fiscal, :deficit, 1.0, :receipts),
    "keynesian investment" => (:public, :investment, 1.0, :level),
    "inventory_rule = :output" => (:public, :inventories, 1.0, :level),
    "debt_target" => (:fiscal, :debt, 1.0, :level),
    # read off the debt each books with lags scaled, the holding deficit's lag binds at period 2
    "debt_target on the holding deficit" => (:fiscal, :debt, 1.0, :level),
    "the external target's GDP share" => (:regional, :nfa, 1.0, :lending))

"A run's series of a lag reader's column by row: region index (0 national) and the series."
function _gl_reader_rows(mm, dy, res, fr, c)
    d, pub = mm.d, mm.opts.public_agents === :regional
    rg = res.regional
    rs = fr === :household ? [ri for (ri, r) in enumerate(d.regions)
                              if household_closure(dy, r) === :scarred] :
         fr === :regional || pub && fr in (:public, :fiscal) ? collect(eachindex(d.regions)) :
         Int[]
    isempty(rs) && fr in (:public, :fiscal) && !pub &&
        return [(0, fr === :public ? res.agg[!, c] : rg[rg.region .== d.regions[1], c])]
    return [(ri, rg[rg.region .== d.regions[ri], c]) for ri in rs]
end

"Debt per index unit the anchor's gap to the twin's books: b·(A − A_flat), carried at f − k."
function _gl_anchor_debt(mm, dy, res, rf, ri, s, T)
    a1, a0 = _gc_status(res, :anchor_scale), _gc_status(rf, :anchor_scale)
    (a1 === nothing || a0 === nothing) && return nothing
    d, o = mm.d, mm.opts
    pub = o.public_agents === :regional
    i = max(ri, 1)
    b = pub ? (pb = public_budgets(d, o); pb.gdef[i] - pb.dg[i]) : d.govdef0
    f, α = _debt_carry(dy, i), zeros(T)
    for t in 2:T
        k = _basis_speed(dy, _perreg(dy.debt_target_speed, i), f, s(ri, t) / s(ri, t - 1))
        α[t] = (f - k) * s(ri, t - 1) / s(ri, t) * α[t - 1] + b * (a1[t] - a0[t])
    end
    return α
end

"Debt per index unit the target books on the twin's product, its lags scaled."
function _gl_debt_path(mm, dy, rf, ri, s, T; anchored = false)
    d, o, R = mm.d, mm.opts, length(mm.d.regions)
    yn, D = _gc_mat(rf, :gdp_nominal, R), _gc_mat(rf, :debt, R)
    hold = dy.debt_target_base === :target_holding
    anc = anchored && !hold ? _gc_status(rf, :anchor_scale) : nothing
    (yn === nothing || anchored && !hold && anc === nothing) && return nothing
    pub = o.public_agents === :regional
    i, rs = max(ri, 1), pub ? [ri] : 1:R
    a = pub ? d.regions[i] : ""
    (; sc) = _gc_scales(mm, dy, T)
    nx(r, t) = t < T ? Float64(dy.scale(d.regions[r], t + 1)) : sc[r, t]^2 / sc[r, t - 1]
    f = _debt_carry(dy, i)
    b = pub ? (pb = public_budgets(d, o); pb.gdef[i] - pb.dg[i]) : d.govdef0
    x = [D[i, 1]; zeros(T - 1)]
    for t in 2:T
        k = _basis_speed(dy, _perreg(dy.debt_target_speed, i), f, s(ri, t) / s(ri, t - 1))
        yt, yx = sum(yn[r, t - 1] * sc[r, t] for r in rs), sum(yn[r, t - 1] * nx(r, t) for r in rs)
        gb = hold ? dy.debt_target(a, t + 1) * yx - f * dy.debt_target(a, t) * yt :
             b * s(ri, t) * (anc === nothing ? 1.0 : anc[t])
        x[t] = f * x[t - 1] + gb - k * (x[t - 1] - dy.debt_target(a, t) * yt)
    end
    return [x[t] / s(ri, t) for t in 1:T]
end

"Each lag reader's worst departure past its sign or bound under scale_lags = :raw, and why none."
function growth_lag_bound(mm, dy, res, rf; tol, anchored = false)
    d, T = mm.d, dy.n_periods
    rf === nothing && return [(r, missing, "no flat twin to read the lag against", :sign)
                              for r in growth_lag_readers(mm, dy)]
    (; sc, scn) = _gc_scales(mm, dy, T)
    s(ri, t) = ri == 0 ? scn[t] : sc[ri, t]
    out = Tuple{String,Any,String,Symbol}[]
    for rd in growth_lag_readers(mm, dy)
        fr, c, σ, kind = LAG_READER_COLUMNS[rd]
        # another rule's lag moves the anchor, the unit the held deficit is booked in
        booked = anchored && rd == "debt_target"
        booked && _gc_status(res, :anchor_scale) === nothing && (push!(out, (rd, missing, "the \
            active anchor books the deficit rule at its level, which the status frame records \
            at report_detail = :extended", :sign)); continue)
        nl = kind === :lending ? _gc_mat(rf, :net_lending, length(d.regions)) : nothing
        kind === :lending && nl === nothing && (push!(out, (rd, missing, "each region's lending \
            target lags with the sign of its benchmark net lending, which the regional frame \
            records at report_detail = :extended under regional agents only", :sign)); continue)
        g = [s(ri, t) / s(ri, t - 1) for ri in 0:length(d.regions), t in 2:T]
        if !(all(>(1), g) || all(<(1), g))
            push!(out, (rd, missing, "the index turns, so the lag's sign changes", :sign))
            continue
        end
        up = all(>(1), g) ? 1.0 : -1.0
        xs, fs = _gl_reader_rows(mm, dy, res, fr, c), _gl_reader_rows(mm, dy, rf, fr, c)
        # the target's root moves with G, a surplus's stock above the twin's: read off lags scaled
        if c === :debt
            fs = [(ri, _gl_debt_path(mm, dy, rf, ri, s, T; anchored = booked)) for (ri, _) in fs]
            any(x -> x[2] === nothing, fs) && (push!(out, (rd, missing, "the target reads \
                gdp_nominal, recorded with sector_accounts = true", :sign)); continue)
        end
        # the rule funds a real target at last period's price: read the target, not the volume
        if c === :investment
            hasproperty(rf.regional, :investment_price) || (push!(out, (rd, missing, "the \
                target reads investment_price, recorded at report_detail = :extended", :sign));
                continue)
            tg = (y, ri, x) -> (p = y.regional.investment_price[y.regional.region .==
                                                                 d.regions[max(ri, 1)]];
                                [t == 1 ? x[1] : x[t] * p[t] / p[t - 1] for t in 1:T])
            xs = [(ri, tg(res, ri, x)) for (ri, x) in xs]
            fs = [(ri, tg(rf, ri, x)) for (ri, x) in fs]
        end
        # receipts by row: each region's, or the national agent's, which each row repeats
        rr = kind === :receipts ? rf.regional : nothing
        rv(ri, t) = rr.tax_revenue[(rr.period .== t) .& (rr.region .== d.regions[max(ri, 1)])][1]
        w = 0.0
        for ((ri, x), (_, xf)) in zip(xs, fs)
            α = booked ? _gl_anchor_debt(mm, dy, res, rf, ri, s, T) : nothing
            for t in 2:T
                dv, sc0 = x[t] / s(ri, t) - xf[t], max(abs(xf[t]), floatmin())
                α === nothing || (dv -= α[t])
                # a lender's target share lags behind its trend, a borrower's ahead, on its lending
                kind === :lending && (σ = sign(nl[ri, 1]); sc0 = abs(nl[ri, 1]))
                # the lag reads a level behind its trend where the index grows, ahead where it falls
                σ * up * dv > tol * sc0 && (w = Inf; continue)
                kind in (:sign, :lending) && continue
                # at most the index's growth since period one: the reader held at its flat level
                bound = abs(1 - 1 / s(ri, t)) * abs(kind === :level ? xf[t] : rv(ri, t))
                w = max(w, abs(dv) / max(bound, floatmin()))
            end
        end
        push!(out, (rd, w, "", kind in (:sign, :lending) ? :sign : :bound))
    end
    return out
end

"Worst sectoral drift of a committed index off scale, over its bound from the committed shares."
function growth_mix_bound(mm, dy, res, rf, tol)
    d, T = mm.d, dy.n_periods
    rf === nothing && return missing, "no flat twin to read the mix against"
    n, R = length(d.sectors), length(d.regions)
    sh(j, r) = d.cons0[j, r] > 0 ? d.gamma0[j, r] / d.cons0[j, r] : nothing
    Θ = [sum(d.gamma0[:, r]) / sum(d.cons0[:, r]) for r in 1:R]
    # the largest gap of a good's committed share to its buyer's, over the supernumerary share
    mr = [maximum(j -> (x = sh(j, r); x === nothing ? 0.0 : abs(x - Θ[r])), 1:n) / (1 - Θ[r])
          for r in 1:R]
    ci = dy.committed_index
    out, fo = reshape(res.sectoral.output, n, :), reshape(rf.sectoral.output, n, :)
    # the spread is the drift's share at benchmark relative prices, which a policy may move
    mv = _twin_price_move(mm, rf)
    mv > tol && return missing, "the committed-share spread bounds the drift at benchmark \
        relative prices, and the flat twin's producer prices move off them by up to \
        $(round(mv; sigdigits = 3)); the LES demand system is the law there"
    w = 0.0
    for t in 2:T
        sc = [Float64(dy.scale(r, t)) for r in d.regions]
        ρ = [ci === :fixed ? 1 / sc[ri] : dy.scale_pop(r, t) / sc[ri]
             for (ri, r) in enumerate(d.regions)]
        b = maximum(abs.(ρ .- 1) .* (mm.dsh === nothing ? mr : _les_spread(mm, dy, t)))
        for j in 1:n
            e = abs(out[j, t] / (sc[d.region_of[j]] * fo[j, t]) - 1) - tol
            w = max(w, e <= 0 ? 0.0 : b > 0 ? e / b : Inf)
        end
    end
    return w, ""
end

"The flat twin's largest move of a producer price off its period-one level."
function _twin_price_move(mm, rf)
    pf = reshape(rf.sectoral.price, length(mm.d.sectors), :)
    return maximum(abs, pf ./ pf[:, 1] .- 1)
end

"Each good's marginal share of its buyer's supernumerary spending, as the LES household states."
function _les_shares(mm, dy = nothing, t = 1)
    d, gu = mm.d, gross_up(mm.d)
    th = zeros(length(d.sectors), length(d.regions))
    # the period's marginal quantities and taste where demand shifters carry them
    x = mm.dsh === nothing || dy === nothing ? nothing :
        _demand_multipliers(mm, t == 1 ? DynOptions() : dy, t)
    for ((i, r), k) in _ht_pairs(mm)
        th[i, r] = (x === nothing ? max(d.cons0[i, r] - d.gamma0[i, r], 0.0) :
                    x.supernumerary[k] * x.multiplier[k]) * gu[r]
    end
    return th ./ sum(th; dims = 1)
end

"Each region's committed-share spread on period t's preferences, over demand at base prices."
function _les_spread(mm, dy, t)
    d = mm.d
    x = _demand_multipliers(mm, t == 1 ? DynOptions() : dy, t)
    β = _les_shares(mm, dy, t)
    return map(eachindex(d.regions)) do r
        ks = [(i, k) for ((i, rr), k) in _ht_pairs(mm) if rr == r]
        G, C = sum(x.gamma[k] for (_, k) in ks), sum(d.cons0[i, r] for (i, _) in ks)
        maximum(abs(x.gamma[k] - β[i, r] * G) / (x.gamma[k] + β[i, r] * (C - G))
                for (i, k) in ks)
    end
end

"Worst gap of a cell's LES spending over committed to its marginal share, over income."
function growth_les_residual(mm, res, dy = nothing)
    res === nothing && return missing, "no flat twin to read the demand system on"
    hasproperty(res, :household) ||
        return missing, "the LES goods are recorded at report_detail = :extended"
    h, d = res.household, mm.d
    th = _les_shares(mm)
    w = 0.0
    for t in unique(h.period)
        # the LES goods only: a purchase from outside the system is no good of the demand
        x = h[(h.period .== t) .& (h.sector .!= OUTSIDE_GOOD), :]
        mm.dsh === nothing || dy === nothing || (th = _les_shares(mm, dy, t))
        v = x.price .* (x.consumption .- x.committed)
        ri = indexin(x.region, d.regions)
        S = [sum(v[ri .== r]; init = 0.0) for r in eachindex(d.regions)]
        # each period's gap is read against the household's whole supernumerary income
        e = v .- [th[i, r] for (i, r) in zip(indexin(x.sector, d.sectors), ri)] .* S[ri]
        w = max(w, maximum(abs, e) / sum(abs, S))
    end
    return w, ""
end

"Covered emissions in the frames, households' with theirs levied, the fuel levy's clipped added."
function _gc_covered(mm, dy, res; k = 0)
    o, d = mm.opts, mm.d
    n = length(d.sectors)
    k == 0 || return _gc_segment(mm, dy, res, k)
    e = o.carbon_hh ? copy(res.agg.co2) : vec(sum(reshape(res.sectoral.co2, n, :); dims = 1))
    o.government_carbon === :outside &&
        (e .-= vec(sum(reshape(res.regional.government_co2, length(d.regions), :); dims = 1)))
    o.carbon_levy === :fuel || return e
    # a sector whose fuel carbon passes its CO2 records the negative rest, the levy none of it
    cl = max.(vec(sum(fuel_account(d, o); dims = 1)) .- d.co2, 0.0)
    X = reshape(res.sectoral.output, n, :)
    # the clipped part carries each period's CO2 factor
    o.emission_factors &&
        (X = X .* reduce(hcat, [emission_multipliers(mm, dy, t).co2 for t in axes(X, 2)]))
    return e .+ vec(sum(cl .* X; dims = 1))
end

"Worst gap of covered emissions to the fixed permit cap, and why none is read."
function growth_ets_residual(mm, dy, res)
    o, d = mm.opts, mm.d
    # imported carbon on the fuel basis is in the sectoral CO2 of the sector that imports it
    carbon_base(d, o) == d.co2 || return missing, "the permit covers a basket beyond CO2, \
        which the frames do not record"
    isempty(o.ets_segments) || return _gc_segment_gap(mm, dy, res, abs), ""
    e = _gc_covered(mm, dy, res)
    return maximum(abs(e[t] / dy.ets_cap(t) - 1) for t in 2:length(e)), ""
end

"Worst excess of recorded CO2 over the fixed cap where the permit covers more than the frames."
function growth_ets_bound(mm, dy, res)
    isempty(mm.opts.ets_segments) || return _gc_segment_gap(mm, dy, res, x -> max(x, 0.0)), ""
    e = _gc_covered(mm, dy, res)
    return maximum(max(e[t] / dy.ets_cap(t) - 1, 0.0) for t in 2:length(e)), ""
end

"The law checks of note `key` on the grown run, its flat twin and model copy: one row each."
function _growth_law_rows!(df, key, mm, dy, res, rf, mg, tol, stock_tol; beside = Symbol[])
    o, T, rs = mm.opts, dy.n_periods, mm.d.regions
    function add(what, (v, why), tl; lt = false, form = :identity)
        ok = v === missing ? missing : lt ? v < tl : v <= tl
        push!(df, (law = key, check = what, form, verified = ok, deviation = v, tolerance = tl,
                   reason = why))
    end
    noform(why) = push!(df, (law = key, check = "the deviation", form = :none,
                             verified = missing, deviation = missing, tolerance = missing,
                             reason = why))
    M = mg.m
    if key === :labour_index
        sg, sl, tl, fx = growth_labour_bound(mm, dy, res, rf)
        add("unemployment moves against the productivity gap", sg, tol; form = :bound)
        # a curve's slope bounds the move at the benchmark basket the curve's deflator prices
        drift = :committed_index in beside && sl[1] !== missing
        drift && (sl = (missing, "committed_index drifts the consumption basket the curve's \
            deflator prices, so the slope bounds no move beside it"))
        # a fixed rule holds its wage on its intercept
        sl[1] === missing && fx[1] !== missing && !drift ||
            add("by at most the intercept's gap over the curve's slope", sl, tl + tol;
                form = drift ? :none : :bound)
        fx[1] === missing || add("fixed wages on their intercept", fx, tol)
    elseif key === :scale_lags
        # the anchor books the deficit rule only where its weight is on
        anc = haskey(MPSGE.object_dict(M), :ANCW) && value(M[:ANCW]) > 0
        for (r0, v, why, f) in growth_lag_bound(mm, dy, res, rf; tol, anchored = anc)
            rd = anc && r0 == "debt_target" ? "$r0, net of the debt the anchor books," : r0
            # the receipts' lag binds with equality in the first grown period
            f === :sign ?
                add("$rd off its trend on the lag's side", (v, why), 1.0; form = :bound) :
                add("$rd off its trend on the lag's side, by at most the index's growth", (v, why),
                    1 + tol; form = :bound)
        end
    elseif key === :committed_index
        ci = dy.committed_index
        v = maximum(abs(value(M[:CSC][r]) - (ci === :population ? dy.scale_pop(r, T) : 1.0))
                    for r in rs)
        add("committed quantities on their index in period $T", (v, ""), tol)
        # the spread bounds the mix at the twin's prices, no other law in force; else the LES law
        if rf === nothing || isempty(beside) && _twin_price_move(mm, rf) <= tol
            add("sectoral drift within the committed index gap times the committed-share spread",
                growth_mix_bound(mm, dy, res, rf, tol), 1.0; form = :bound)
        else
            for (x, on) in ((res, "the grown run"), (rf, "the flat twin"))
                add("LES spending over committed at its marginal shares on $on",
                    growth_les_residual(mm, x, dy), tol)
            end
        end
    elseif key === :cap_index
        add("capped output at the fixed cap", (growth_cap_residual(mm, dy, res, rf), ""), tol)
    elseif key === :ets_cap_index
        tl = o.ets_clearing === :auxiliary ? tol : max(dy.ets_rtol, tol)
        v, why = growth_ets_residual(mm, dy, res)
        shrink = maximum(_gc_scales(mm, dy, T).sc[:, 2:end]) < 1
        # a permit wider than the frames, or a cap a shrinking economy may leave slack: at or below
        v === missing || shrink ?
            add("recorded CO2 at or below the fixed cap", growth_ets_bound(mm, dy, res), tl;
                form = :bound) :
            add("covered emissions at the fixed cap", (v, why), tl)
    elseif key === :resource_index
        add("resource endowment on its path", (growth_resource_residual(mm, dy, res), ""), tol)
    elseif key === :capital_growth
        add("capital recursion", growth_capital_residual(mm, dy, res), tol)
    elseif key === :interest
        for s in _gc_coupons(dy)
            add("$s recursion", growth_stock_residual(mm, dy, res, s), stock_tol)
        end
    elseif key === :displaced
        for s in _gc_displaced(o, dy)
            add("$s recursion", growth_stock_residual(mm, dy, res, s), stock_tol)
            rb = dy.stock_root_basis === :ratio
            if rf === nothing
                noform("no flat twin to erode against")
            elseif !_gc_departs(mm, dy, rf, s; stock_tol) ||
                   rb && s === :debt && !(s in _gc_coupons(dy))
                # on its ratio the stock holds it; over the index it closes as the twin's does
                add(rb ? "$s over the index on the flat twin's" :
                    "$s on its ratio, as the flat twin's",
                    (growth_ratio_gap(mm, dy, res, rf, s), ""), stock_tol)
            elseif rb && s === :debt
                # a coupon pulls the root, by less over a growing index
                add("debt root over the index: the flat root less its coupon's pull over G",
                    (growth_root_gap(mm, dy, res, rf, s; stock_tol), ""), tol)
            elseif rb
                # the measured rate reads its root on small departures, so a large one decays
                add("nfa decays over the index where the flat twin's level does",
                    (growth_decay_bound(mm, dy, res, rf, s; stock_tol), ""), 1.0; lt = true,
                    form = :bound)
            elseif _gc_flat_index(mm, dy)
                # population and productivity offset: the departure erodes as on the flat path
                add("$s on its ratio, as the flat twin's",
                    (growth_ratio_gap(mm, dy, res, rf, s), ""), stock_tol)
            else
                add("$s erosion against the flat twin",
                    (growth_erosion(mm, dy, res, rf, s; stock_tol), ""), 1.0; lt = true,
                    form = :bound)
            end
        end
    elseif key === :debt_target
        # the anchor scales the deficit rule only where its weight is on
        anc = haskey(MPSGE.object_dict(M), :ANCW) && value(M[:ANCW]) > 0
        add("debt recursion", growth_stock_residual(mm, dy, res, :debt), stock_tol)
        add("debt_target levy", growth_levy_residual(mm, dy, res; anchored = anc), stock_tol)
    elseif key === :capital
        K = _gc_mat(res, :capital, length(rs))
        v = maximum(abs(K[ri, t] - (t == 1 ? 1.0 : dy.kref(r, t)))
                    for (ri, r) in enumerate(rs), t in 1:size(K, 2))
        add("capital on the user's kref", (v, ""), tol)
    elseif key === :external
        add("scale_external in period $T", (abs(value(M[:SCLX]) - dy.scale_external(T)), ""), tol)
    end
    return df
end

"Run `dy` on a copy of mm: the run and its copy, or nothing and a note where it fails or truncates."
function _gc_run(mm, dy, what)
    m = deepcopy(mm)
    res = try
        run_dynamics(m, dy)
    catch e
        # a stopped run is a note; a refusal or any other error is the caller's or the code's
        e isa RunStop || rethrow()
        return nothing, m, "$what stops with: $(sprint(showerror, e))"
    end
    st = res.status
    k = findfirst(!in(SOLVED_STATUS), st.status)
    k === nothing && nrow(res.agg) == dy.n_periods && return res, m, nothing
    # the run's own record of the stop: the period that failed and its status
    why = k === nothing ? "" : ", as period $(st.period[k]) ends with status $(st.status[k])"
    return res, m, "$what truncates at period $(nrow(res.agg)) of $(dy.n_periods)$why"
end

"Each region's labour term of the income side of GDP: the take-home bill grossed by payroll tax."
function _gc_labour(mm, dy, g, wb, ri, r)
    o = mm.opts
    pf = 1 - payroll_rates(mm.d, o)[ri]
    o.payroll_tax === :none && return wb
    # the rate in force: the instrument's column, the driver, or the benchmark's
    v = o.fiscal === :balanced && o.fiscal_instrument === :payroll ? g.fiscal_rate :
        dy.payroll_tax !== nothing ? [dy.payroll_tax(r, t) for t in g.period] :
        fill(1 - pf, nrow(g))
    return pf .* wb ./ (1 .- v)
end

"Each region's first, last and largest absolute change of the ratios of a run, for the reader."
function _growth_ratios(mm, dy, res)
    d = mm.d
    df = DataFrame(region = String[], measure = Symbol[], first = Float64[], last = Float64[],
                   max_change = Float64[])
    put!(r, m, x) = push!(df, (r, m, x[1], x[end], maximum(abs.(x .- x[1]))))
    res === nothing && return df
    rg, pub = res.regional, mm.opts.public_agents === :regional
    at(f, r, t) = t > 1 ? Float64(f(r, t)) : 1.0
    for (ri, r) in enumerate(d.regions)
        g = rg[rg.region .== r, :]
        y, ts = g.gdp, g.period
        put!(r, :consumption_gdp, g.consumption ./ y)
        for c in (:government, :investment, :inventories, :debt)
            pub && put!(r, Symbol(c, :_gdp), g[!, c] ./ y)
        end
        put!(r, :net_exports_gdp, (g.exports .- g.imports) ./ y)
        put!(r, :nfa_gdp, g.nfa ./ y)
        put!(r, :unemployment, g.unemployment)
        put!(r, :cpi, g.cpi)
        put!(r, :wage_efficiency, g.wage ./ [at(dy.scale, r, t) / at(dy.scale_pop, r, t)
                                             for t in ts])
        # the wage bill as the core forms it: the wage times employment, tier by tier on skills
        wb = if mm.opts.skills
            sk = res.skill[res.skill.region .== r, :]
            [sum(sk.wage[sk.period .== t] .* sk.employment[sk.period .== t]) for t in ts]
        else
            g.wage .* g.employment
        end
        put!(r, :labour_share, _gc_labour(mm, dy, g, wb, ri, r) ./ g.gdp_nominal)
        put!(r, :capital_output, g.capital ./ (y ./ y[1]))
        put!(r, :output_consumer_price, g.output_price ./ g.consumer_price)
    end
    if !pub
        # the national agent's spending and debt over the regions' summed product
        ts = sort(unique(rg.period))
        y = [sum(rg.gdp[rg.period .== t]) for t in ts]
        for c in (:government, :investment, :inventories)
            put!("national", Symbol(c, :_gdp), res.agg[1:length(ts), c] ./ y)
        end
        put!("national", :debt_gdp, [rg.debt[rg.period .== t][1] for t in ts] ./ y)
    end
    return df
end

"The columns of a grown run against its flat twin: class, deviation, tolerance and verdict."
function _growth_columns(res, rf, ix, w, tol, stock_tol, lc)
    df = DataFrame(frame = Symbol[], column = Symbol[], class = Symbol[],
                   deviation = Union{Missing,Float64}[], tolerance = Union{Missing,Float64}[],
                   ok = Bool[], reason = String[])
    for (fr, x) in pairs(res), c in Symbol.(names(x))
        k = _column_class(fr, c, ix, lc)
        if k isa String
            # no one index to read it on: not passed, and the reason why
            push!(df, (fr, c, :unindexed, missing, missing, false, k))
        elseif k === :unclassified || k in (:key, :none)
            push!(df, (fr, c, k, missing, missing, k !== :unclassified, ""))
        else
            v, tl = get(w, (fr, c), missing), _growth_tol(k, tol, stock_tol)
            push!(df, (fr, c, k, v, tl, v === missing || v <= tl, ""))
        end
    end
    return df
end

# past rounding: clean solves read 4e-14
const ANCHOR_ROUNDING = PARAMETERS.baseline.anchor_rounding

"A note where the anchor scale leaves its twin's past rounding."
function _gc_anchor_note(res, rf)
    s, f = res.status, rf.status
    hasproperty(s, :anchor_scale) && hasproperty(f, :anchor_scale) || return nothing
    n = min(nrow(s), nrow(f))
    d = abs.(s.anchor_scale[1:n] ./ f.anchor_scale[1:n] .- 1)
    t = argmax(d)
    d[t] > ANCHOR_ROUNDING || return nothing
    return "period $(s.period[t]): the anchor scale leaves its flat twin's by \
        $(round(d[t]; sigdigits = 3)), a solve accepted at the solver's tolerance that moves \
        nominal values off the path; polish_tol solves each period again at a tighter one"
end

"A note where every column off the path departs by no more than the runs' solve tolerance."
function _gc_solve_note(mm, dy, cols, x)
    s = something(dy.polish_tol, PATH_DEFAULT_TOLERANCE)
    off = cols[.!cols.ok .& (cols.class .!== :unindexed), :]
    (nrow(off) > 0 && all(r -> r.deviation !== missing && r.tolerance < s && r.deviation <= s,
                          eachrow(off))) || return nothing
    w = off[argmax(off.deviation ./ off.tolerance), :]
    tl, f, sd = minimum(off.tolerance), _round_floor(x), mm.d.scale
    sp, fr = _clearing_scale(sd, x, tl), round(f; sigdigits = 3)
    fix = tl >= f ? "polish_tol = $tl solves each period again at the check's tolerance" :
          x * sd / sp >= SCALED_VALUE_MIN ? "polish_tol = $tl solves each period again at the \
          check's tolerance, on the table loaded with scale = $sp, which puts its rounding floor \
          under it" : "polish_tol = $fr solves each period again to the rounding floor the \
          run's largest value leaves, above the check's tolerance $tl"
    return "the columns off the path depart by no more than the tolerance the runs are solved \
        to, $s, which can leave such departures (the worst, $(w.frame) $(w.column), by \
        $(round(w.deviation; sigdigits = 3)) against $(w.tolerance)); $fix"
end

"The flat twin started beside the grown run where a distributed fit holds mm; else nothing."
_gc_twin(mm, dy, what) = nothing

function _gc_twin_take end

"Log records kept to tell in another process."
struct _KeptLogs <: Base.CoreLogging.AbstractLogger
    recs::Vector{Any}
end
Base.CoreLogging.min_enabled_level(::_KeptLogs) = Base.CoreLogging.BelowMinLevel
Base.CoreLogging.shouldlog(::_KeptLogs, a...) = true
Base.CoreLogging.catch_exceptions(::_KeptLogs) = false
Base.CoreLogging.handle_message(l::_KeptLogs, level, msg, _module, group, id, file, line; kw...) =
    push!(l.recs, (; level, msg, _module, group, id, file, line, kw))

"Tell records `recs` here, as their call sites would."
function _tell_logs(recs)
    CL = Base.CoreLogging
    for r in recs
        lv = convert(CL.LogLevel, r.level)
        lv.level >= CL._min_enabled_level[] || continue
        lg = CL.current_logger_for_env(lv, r.group, r._module)
        lg === nothing || !CL.shouldlog(lg, r.level, r._module, r.group, r.id) ||
            CL.handle_message(lg, r.level, r.msg, r._module, r.group, r.id, r.file, r.line; r.kw...)
    end
end

"The workers check_growth runs beside, loaded; none where none is up."
function _gc_workers()
    myid() == 1 && nprocs() > 1 || return Int[]
    _load_workers(get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
    return workers()
end

"On a worker: `_gc_run`'s run and note, or the error it raised, and the logs it made."
function _gc_remote(mm, dy, what, muted)
    k = _KeptLogs(Any[])
    x = Base.CoreLogging.with_logger(k) do
        try
            res, _, e = muted ? _polish_muted(() -> _gc_run(mm, dy, what)) : _gc_run(mm, dy, what)
            (res, e, nothing)
        catch err
            (nothing, nothing, err)
        end
    end
    return (x..., k.recs)
end

"The run of `dy` on mm started on worker `w`."
_gc_spread(w, mm, dy, what, muted) =
    (; f = remotecall(_gc_remote, w, mm, dy, what, muted), mm, dy, what, muted)

"A run `_gc_spread` started, as `_gc_run` returns it, its logs told here."
function _gc_take(t)
    run() = _gc_run(t.mm, t.dy, t.what)
    x = try
        fetch(t.f)
    catch e
        # a worker lacking a function the run holds, or gone
        e isa RemoteException || e isa ProcessExitedException || rethrow()
        return t.muted ? _polish_muted(run) : run()
    end
    res, e, err, recs = x
    _tell_logs(recs)
    err === nothing || throw(err)
    return res, nothing, e
end

"The user's dyn framed for the ratios, whether it is, and the note where the frame refuses it."
function _gc_user(fd, dyn, external, capital, rep)
    ud, framed, note = try
        _growth_frame(fd, dyn, external, capital, String[], GF_NAMES), true, nothing
    catch e
        e isa Refusal || rethrow()
        dyn, false, "the ratios come from the user's dyn unframed, as the growth frame refuses \
            it: $(e.msg)"
    end
    return _with(ud; rep...), framed, note
end

"Run a uniform path and its flat twin, report each column against the balanced path, and ratios."
function check_growth(mm, dyn; n = CHECK_GROWTH_DEFAULTS.n, a = CHECK_GROWTH_DEFAULTS.a,
                      external = CHECK_GROWTH_DEFAULTS.external,
                      capital = CHECK_GROWTH_DEFAULTS.capital, tol = CHECK_GROWTH_DEFAULTS.tol,
                      stock_tol = CHECK_GROWTH_DEFAULTS.stock_tol,
                      ratios = CHECK_GROWTH_DEFAULTS.ratios)
    _runs_fresh(mm) ||
        refuse("check_growth runs copies of an unsolved build, and mm has been used since it \
            was built or last reset; call reset_model!(mm) or build it afresh")
    for (s, v) in ((:n, n), (:a, a))
        v isa Real && isfinite(v) && v > 0 || refuse("check_growth: $s = $v; give a positive, \
            finite growth factor per period")
    end
    lo, hi = GROWTH_FACTOR_RANGE
    for (s, v) in (("n", n), ("a", a), ("n * a", n * a))
        lo <= v <= hi || refuse("check_growth: $s = $v; its bounds are measured on growth \
            factors from $lo to $hi per period; give one in that range")
    end
    fd = _gf_data(mm)
    rep = (report_detail = :extended, sector_accounts = true, agg_units = :level)
    one2, one3 = (x, t) -> 1.0, (x, k, t) -> 1.0
    # the runs below are paths of their own, measured as unmarked runs are
    base = _with(dyn; rep..., baseline_paths = nothing, lref_skill = one3, phils = one3,
                 scale = one2, scale_pop = one2,
                 (capital === :linked ? (kref = one2,) : (;))...,
                 (external === :regions ? (scale_external = t -> 1.0,) : (;))...)
    path(u, v) = _growth_frame(fd, _with(base; lref = (r, t) -> u^(t - 1),
                                         phil = (s, t) -> v^(t - 1)),
                               external, capital, String[], GF_NAMES)
    grown, flat = path(n, a), path(1.0, 1.0)
    # a foreign rate read over the index is measured on a baseline only, so each run is its own
    if _nfa_measured(mm.opts, grown) && grown.stock_root_basis === :ratio
        grown, flat = as_baseline(grown), as_baseline(flat)
    end
    keyed = _growth_notes(mm, grown, n, a, external, capital)
    notes = last.(keyed)
    # capital_growth = :none balances on one base only, so the run answers to its own period one
    own = grown.capital_accum && grown.capital_growth === :none
    # one polish-floor warning, for the largest value either run reaches
    started = own ? (grown,) : (grown, flat)
    reach = maximum(first(_largest_run(mm, y)) for y in started)
    _polish_floor_note(mm, grown, reach)
    # under a distributed fit the flat twin runs on a worker beside the grown run
    tw = own ? nothing : _gc_twin(mm, flat, "the flat twin")
    # the other runs beside the grown run where workers are up
    ws = own && !ratios ? Int[] : _gc_workers()
    tf = own || tw !== nothing || isempty(ws) ? nothing :
         _gc_spread(first(ws), mm, flat, "the flat twin", true)
    uf = ratios && !isempty(ws) ? _gc_user(fd, dyn, external, capital, rep) : nothing
    tu = uf === nothing ? nothing :
         _gc_spread(last(ws), mm, uf[1],
                    "the ratios' $(uf[2] ? "framed" : "unframed") run", false)
    res, mg, e1 = _polish_muted(() -> _gc_run(mm, grown, "the grown run"))
    rf, _, e2 = own ? (nothing, nothing, nothing) : tw !== nothing ? _gc_twin_take(tw) :
                tf !== nothing ? _gc_take(tf) :
                _polish_muted(() -> _gc_run(mm, flat, "the flat twin"))
    ix = (s = t -> n^(t - 1) * a^(t - 1), n = t -> n^(t - 1), k = t -> 1.0, over = Dict(),
          law = _growth_law(grown))
    ran = e1 === nothing && e2 === nothing
    # under :constant_ratio a coupon is paid on a departure, which the runs alone show
    if ran && rf !== nothing && grown.stock_path === :constant_ratio &&
       any(s -> _gc_departs(mm, grown, rf, s; stock_tol), _gc_coupons(grown))
        push!(keyed, :interest => "debt0 or nfa0 with interest under stock_path = :constant_ratio: \
            the coupon on the stock's departure is income or spending, so the deficit and trade \
            leave their bases")
        push!(notes, last(keyed[end]))
    end
    foreach(x -> x === nothing || push!(notes, x), (e1, e2))
    w = ran ? growth_deviations(res, ix, mm, grown; ref = rf, tol) : Dict()
    lc = mm.opts.les ? _les_classes(grown, ix) : Dict()
    cols = ran ? _growth_columns(res, rf, ix, w, tol, stock_tol, lc) :
           _growth_columns(NamedTuple(), nothing, ix, Dict(), tol, stock_tol, lc)
    # with no law to move it, an anchor off its twin's points at the solve
    if ran && rf !== nothing && isempty(keyed) && !all(cols.ok[cols.class .!== :unindexed])
        an = _gc_anchor_note(res, rf)
        an === nothing || push!(notes, an)
        sn = _gc_solve_note(mm, grown, cols, reach)
        sn === nothing || push!(notes, sn)
    end
    # form: an identity the law states, or a bound on the deviation it implies
    laws = DataFrame(law = Symbol[], check = String[], form = Symbol[],
                     verified = Union{Missing,Bool}[], deviation = Union{Missing,Float64}[],
                     tolerance = Union{Missing,Float64}[], reason = String[])
    for k in unique(first.(keyed))
        ran ? _growth_law_rows!(laws, k, mm, grown, res, rf, mg, tol, stock_tol;
                                beside = setdiff(first.(keyed), [k])) :
              push!(laws, (k, "the runs", :none, missing, missing, missing,
                           "a run did not complete"))
    end
    anchor = res === nothing ? nothing : get(MPSGE.object_dict(mg.m), :ANC, nothing)
    anchor === nothing || (anchor = value(anchor))
    ur, balanced, framed = nothing, ran && all(cols.ok), false
    if ratios
        # the user's run feeds the ratios only, so no verdict above reads it
        ud, framed, fnote = uf === nothing ? _gc_user(fd, dyn, external, capital, rep) : uf
        fnote === nothing || push!(notes, fnote)
        rs = mm.d.regions
        zero_sum(mm.d, mm.opts) && any(t -> !allequal(ud.scale(r, t) for r in rs),
                                       2:ud.n_periods) && push!(notes, "on a closed table \
            under unequal regional growth the foreign positions ride the world index, so each \
            holds its ratio to the table's product, not to its region's")
        ur, _, e3 = tu !== nothing ? _gc_take(tu) :
                    _gc_run(mm, ud, "the ratios' $(framed ? "framed" : "unframed") run")
        e3 === nothing || push!(notes, e3)
    end
    v = laws.verified
    laws_verified = any(isequal(false), v) ? false : all(isequal(true), v) ? true : missing
    # balanced, or off the path as each law in force states, unless a law fails; else open
    ok = !ran || laws_verified === false ? false : balanced ? true : isempty(keyed) ? false :
         laws_verified === true ? true : missing
    return (; ok, balanced, balanced_expected = isempty(keyed), laws_verified, columns = cols,
            laws, anchor, notes, framed, ratios = ratios ? _growth_ratios(mm, ud, ur) : nothing)
end
