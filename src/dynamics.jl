# Recursive dynamics: one static equilibrium per period, parameters updated from the last.

using DataFrames

"Per-period solver diagnostics, one row of the status frame."
Base.@kwdef mutable struct PeriodStat
    solves::Int = 0
    budget_iters::Int = 0
    budget_resid::Float64 = NaN
    budget_worst::String = ""
    fiscal_iters::Int = 0
    fiscal_resid::Float64 = NaN
    ets_iters::Int = 0
    ets_resid::Float64 = NaN
    steer_steps::Int = 0
    steer_gap::Float64 = NaN
    steer_noise::Float64 = NaN
    twin_status::String = ""
    nfa_rate::Float64 = NaN
end

"Lift the permit start off its zero bound, from which PATH cannot move it."
function _lift_ets!(M)
    v = MPSGE.get_variable(M[:ETSP])
    start_value(v) < 1e-6 && set_start_value(v, ETSP_START)
    return
end

"Lift a stamped zero start of a capital wedge to its offset, the permit-price hazard."
function _lift_kap!(vars)
    for x in vars
        v = MPSGE.get_variable(x)
        abs(start_value(v)) < 1e-6 && set_start_value(v, KTAX_START)
    end
    return
end

"Solve, counting the call; the sole solve entry point of the period loop."
function _solve!(M, ps::PeriodStat; nms = "yes")
    solve!(M; cumulative_iteration_limit = SOLVE_ITERATION_LIMIT, nms)
    ps.solves += 1
    return termination_status(jump_model(M))
end

const INCOME_TAX_CAP = 0.99

"Observed (`tyd`) or set income-tax rate for region ri plus an endogenous wedge, capped below one."
function _income_tax_rate(d, dyn, ri, ty0 = 0.0, extra = 0.0; tyd = nothing)
    ty = dyn.income_tax_rate === nothing ? ty0 :
         dyn.income_tax_rate !== :data ? _perreg(dyn.income_tax_rate, ri) :
         !isnan(tyd[ri]) ? tyd[ri] :
         (@warn "income_tax_rate = :data: no observed rate for $(d.regions[ri]); \
             using zero" maxlog = 1; 0.0)
    return extra == 0.0 ? ty : min(ty + extra, INCOME_TAX_CAP)
end

"Net-of-tax factor on the bargained wage, from the resolver the consumption rule reads."
function _set_wedge!(mm, dyn, ri, ty0, extra; tyd = nothing)
    mm.opts.labour.wedge === :income_tax || return
    r = mm.d.regions[ri]
    _behavioural(mm, r) || return
    ty = _income_tax_rate(mm.d, dyn, ri, ty0, extra; tyd)
    set_value!(mm.m[:TAXW][r], (1 - ty) / (1 - ty0))
    return
end

"Rule income in base-price units, employment and the wage bill, in wage-bill units."
function rule_income(mm, r, dyn; kinc = nothing, l0r = nothing, payf = nothing, own = nothing,
                     ctax = 0.0, kapf = nothing)
    d = mm.d
    ri = findfirst(==(r), d.regions)
    emp, wagebill = _wage_emp(mm, r)
    # the take-home share of the labour bill, and received profit at each source's own share
    pf = payf === nothing ? 1 - payroll_rates(d, mm.opts)[ri] : payf[ri]
    W = own === nothing ? ownership_matrix(d, mm.opts) : own
    kf = kapf === nothing ? 1 .- capital_tax_rates(d, mm.opts) : kapf
    kv = kinc === nothing ? _kinc.(Ref(mm), d.regions, kf) : kinc
    profits = sum(W[ri, x] * d.pish_r[x] * kv[x] for x in eachindex(d.regions)) - ctax
    pc = consumer_price(mm, r)
    b = _perreg(dyn.benefits, ri)
    l0 = l0r === nothing ? sum(d.l0[sectors_in(d, ri)]) : l0r[ri]
    return max(b * pf * l0 + ((1 - b) * pf * wagebill + profits) / pc, 1e-9), emp, wagebill
end

"Muellbauer consumption target with `spend` and `interest` added after the clip, and without."
function muellbauer(d, dyn, r, t, C_prev, Y_prev, W = 0.0; extra_ty = 0.0, extra_spill = 0.0,
                    ty0 = 0.0, tyd = nothing, spend = 0.0, interest = 0.0)
    ri = findfirst(==(r), d.regions)
    bct = max(sum(d.cons0[:, ri]), 1.0)
    closure = household_closure(dyn, r)
    closure == :frozen && return _spend(bct, spend, 0.0, bct * CONS_FLOOR, r, t)
    s = d.sav_rate_r[ri]
    nu = d.nu_r[ri]
    ty = _income_tax_rate(d, dyn, ri, ty0, extra_ty; tyd)
    # the benchmark rate is already in the accounts, so only the deviation moves the rule
    tyf = (1 - ty) / (1 - ty0)
    signal = (closure == :scarred ? max(Y_prev + d.wedge_r[ri], 1e-9) :
              max(d.bhi_r[ri] * dyn.xi(r, t), 1e-9)) + dyn.income_spillover(r, t) +
             extra_spill + _perreg(dyn.wealth_mpc, ri) * W
    kap_cur = max((1 - s) * (1 - nu) * max(signal * tyf, 1e-9), 1e-9)
    kap_exp = max((1 - s) * (1 - nu) * max(d.bhi_r[ri] * dyn.xi(r, t) * tyf, 1e-9), 1e-9)
    logprev = closure == :scarred ? log(max(C_prev / bct, CONS_FLOOR)) : 0.0
    logcur = log(max(kap_cur / bct, CONS_FLOOR_LABOUR, 1e-9))
    logexp = log(max(kap_exp / bct, CONS_FLOOR, 1e-9))
    rho1 = _perreg(dyn.rho1, ri); rho0 = 1 - rho1
    w = _perreg(dyn.consumption_expect_weight, ri)
    C = bct * exp(rho1 * logprev + rho0 * (1 - w) * logcur + rho0 * w * logexp)
    lo = min(bct * CONS_FLOOR, kap_cur)
    # the interest passes at the rate the capacity takes the signal
    yi = (1 - s) * (1 - nu) * tyf * interest
    dyn.consumption_clip === :capacity && return _spend(clamp(C, lo, kap_cur), spend, yi, lo, r, t)
    dyn.consumption_clip === :floor_only && return _spend(max(C, lo), spend, yi, lo, r, t)
    # a constrained share consumes its resources, the rest smooths
    lam = clamp(_perreg(dyn.constrained_share, ri), 0.0, 1.0)
    return _spend(max(lam * kap_cur + (1 - lam) * C, lo), spend, yi, lo, r, t)
end

"The target `C` with the foreign-stock spending `sp` and the interest `yi` added, kept above `lo`."
function _spend(C, sp, yi, lo, r, t)
    x = C + sp + yi
    x >= lo && return x, C
    neg = [w for (w, v) in (("the spending out of the foreign stock", sp),
                            ("the interest on the stocks", yi)) if v < 0]
    fix = [f for (f, v) in (("give a lower nfa_feedback_speed or set nfa_feedback = :none", sp),
                            ("lower debt_interest, nfa_interest or the opening stocks", yi))
           if v < 0]
    error("period $t: $(join(neg, " and ")) take$(length(neg) == 1 ? "s" : "") $r's \
        consumption target below the rule's floor; $(join(fix, "; "))")
end


"Net migration rates from relative real wages and unemployment, zero-sum over the weights `lw`."
function _mig_rates(ew, eu, dyn, lw, wrl, url, u0)
    if dyn.mig_signal === :harris_todaro
        # expected real income, so the unemployment channel carries a theory-fixed weight
        h = wrl .* (1 .- url) ./ (1 .- u0)
        m = ew .* log.(h ./ (sum(lw .* h) / sum(lw)))
    else
        wref = sum(lw .* wrl) / sum(lw)
        urref = sum(lw .* url) / sum(lw)
        m = ew .* log.(wrl ./ wref) .- eu .* log.(url ./ urref)
    end
    m .-= sum(lw .* m) / sum(lw)
    return m
end

"Nominal funded budget of a scaled rule, in the period's own price units."
_invbase(dyn, pub, gross, dstk, sc) =
    dyn.investment_scale_base === :net || (dyn.investment_scale_base === :auto && !pub) ?
        (gross - dstk) * sc : gross * sc - dstk
_govbase(dyn, gross, dstk, sc) =
    dyn.gov_scale_base === :net ? (gross - dstk) * sc : gross * sc - dstk
# GSC pins the gross activity level, so a netted target reaches it through the destock share
_govtarget(dyn, gross, dstk, sc) =
    dyn.gov_scale_base === :net && dstk != 0 ? sc + (1 - sc) * dstk / gross : sc

"Nominal funded budget from a real target, the release netted at `:index` or `:market`."
_fund(dyn, p, tmd, dstk, rel) =
    dyn.destock_pricing === :market ? p * (tmd + dstk) - rel : p * tmd
_govfund(dyn, p, gross, dstk, sc, rel) =
    _fund(dyn, p, _govbase(dyn, gross, dstk, sc), dstk, rel)
_invfund(dyn, p, pub, gross, dstk, sc, rel) =
    _fund(dyn, p, _invbase(dyn, pub, gross, dstk, sc), dstk, rel)
_nbfund(dyn, p, n, dn, rel) = _fund(dyn, p, n - dn, dn, rel)
# a net destocker's inventory budget is negative, a remittance, so no sign guard on NBUD

"The real quantity the investment guards test, by pricing convention."
_ibcheckq(dyn, tmd, dstk) = dyn.destock_pricing === :market ? tmd + dstk : tmd
# scaling the netted base needs a positive base, which the gross rule never asks of the data
"Guard the funded investment base; only the `:returns` allocation refuses a zero one."
function _check_ibud(ib, t, who, inv_ret = false)
    inv_ret && ib <= 0 && error("period $t: the :returns allocation drives $who's investment \
        budget non-positive; lower inv_return_elast, or raise the savings pool")
    ib < 0 && error("period $t: $who's investment budget is negative ($ib), the savings \
        scale having fallen below the destocked share of the base; raise the savings pool, \
        cap the scale with investment_scale_growth_cap, or use investment_scale_base = :net")
    return nothing
end

function _check_netbase(opt, Rg, gross, dstk, netted)
    netted || return
    for ri in eachindex(gross)
        dstk[ri] > 0 || continue          # with nothing released the two bases coincide
        gross[ri] > dstk[ri] || refuse("$opt = :net scales the base net of the destocked \
            supply, and $(Rg[ri]) releases $(dstk[ri]) against purchases of $(gross[ri]), \
            so there is no positive base to scale; use :gross")
    end
end

"Set up a `role` run of `dyn` on mm; runs sharing `report` warn once; `truncate` as _run_dynamics."
function _start_run(mm::MacroModel, dyn::DynOptions; measured = nothing, capital_path = nothing,
                    debt_path = nothing, assets = true, role = :main, report = Ref(false),
                    truncate = true)
    # a run holding no path steers against a twin held on its record
    track = capital_path === nothing && debt_path === nothing && _steer_measured(mm.opts, dyn)
    track && measured !== nothing && measured.steer === nothing && refuse("the run steers its \
        debt, and the measurement given carries no steer return; give one from _measurements, or \
        set debt_steer_offset = :none")
    tmm = track ? deepcopy(mm) : nothing
    track && (capital_path = Any[]; debt_path = Vector{Float64}[])
    dc = _Carrier((; mm, dyn, cfg = resolved(mm.d, mm.opts), d = mm.d, M = mm.m, capital_path,
                    debt_path, assets = Ref(assets), etsp = Ref(0.0), etsslope = Ref(NaN), role,
                    report, truncate))
    _extend!(dc, _dyn_options(dc))
    _extend!(dc, _dyn_regions(dc))
    _extend!(dc, _dyn_labour(dc))
    _extend!(dc, _dyn_public(dc))
    _extend!(dc, _dyn_allocation(dc))
    _extend!(dc, _dyn_households(dc))
    _extend!(dc, _dyn_finance(dc))
    _extend!(dc, _dyn_receipts(dc))
    _extend!(dc, _dyn_carbon(dc))
    _extend!(dc, _dyn_duties(dc))
    _extend!(dc, _dyn_indexation(dc))
    _extend!(dc, _dyn_capital(dc))
    _extend!(dc, _dyn_closure(dc))
    _extend!(dc, _dyn_anchor(dc))
    _extend!(dc, _dyn_fiscal_residual(dc))
    _extend!(dc, _dyn_lags(dc))
    _extend!(dc, _dyn_product(dc))
    _extend!(dc, _dyn_frames(dc))
    m = _measure!(dc, measured)
    _extend!(dc, (; steer_twin = Ref{Any}(track && m.steer !== nothing ? _twin(dc, tmm) : nothing)))
    return dc
end

"Solve and record period `t`, its steer stepped against the twin from period 2."
function _period!(dc, t)
    tw = dc.steer_twin[]
    ptw = _Carrier((; t, ps = PeriodStat()))
    stw = tw === nothing || t == 1 ? nothing : _twin!(dc, tw, ptw, t)
    pp = _Carrier((; t, ps = PeriodStat()))
    pp.ps.nfa_rate = maximum(dc.nfamu; init = 0.0)
    stw === nothing || _solved(stw) || return _twin_failed!(dc, pp, stw)
    st = _period_solve!(dc, pp)
    stw === nothing || st ∉ (LOCALLY_SOLVED, OPTIMAL) || (st = _steer_steps!(dc, pp, st, tw))
    stw === nothing || (pp.ps.twin_status = string(stw))
    ok = _period_record!(dc, pp, st)
    if ok && tw !== nothing
        # the twin is held on the run's record of the period
        if t == 1
            stw = _twin!(dc, tw, ptw, t)
            _solved(stw) || return _twin_failed!(dc, pp, stw)
            dc.stat[end, :twin_status] = string(stw)
        end
        _twin!(dc, tw, ptw, t, stw)
    end
    ok && dc.nfa_update[] && _nfa_reread!(dc, t)
    return ok
end

"Solve or record the twin's period; its refusal is the run's, and its error passes."
function _twin!(dc, tw, ptw, t, st = nothing)
    try
        return st === nothing ? _period_solve!(tw, ptw) : _period_record!(tw, ptw, st)
    catch e
        e isa Refusal || rethrow()
        refuse("period $t: the steer's unsteered twin, against which its gap is read, stops \
            with: $(sprint(showerror, e)); set debt_steer_offset = :none")
    end
end

"Truncate the run where the twin does not solve, its status on the period's row."
function _twin_failed!(dc, pp, stw)
    (; t, ps) = pp
    if t == 1
        dc.stat[end, :twin_status] = string(stw)
    else
        # the run's period is not solved, so the row carries the twin's status
        ps.twin_status = string(stw)
        dc.pushstat!(t, stw, ps)
    end
    _drift_stop(dc)
    @warn "period $t: the steer's unsteered twin, against which its gap is read, does not \
        solve ($stw); trajectory truncated at period $(max(t - 1, 1))"
    return false
end

"The period's drivers, update and solves."
function _period_solve!(dc, pp)
    (; etsp) = dc
    (; t) = pp
    _drive_policy!(dc, pp)
    t > 1 && _period_update!(dc, t)
    st = _solve_period!(dc, pp)
    st = _seed_duty!(dc, pp, st)
    st, etsp[] = _clear_ets!(dc, pp, st, etsp[])
    st = _fiscal_steps!(dc, pp, st)
    st = _flow_scale!(dc, pp, st)
    return _current_budgets!(dc, pp, st)
end

"Period t's refusal message, or nothing."
function _refusal(dc, t)
    try
        _check_period_hinted(dc, t)
    catch e
        e isa ErrorException && startswith(e.msg, "period $t: ") || rethrow()
        return e.msg
    end
    return nothing
end

"Record the solved period and carry its state on; false where it failed."
function _period_record!(dc, pp, st)
    (; M, d, S, dyn, stamp!, snap!, pushstat!) = dc
    (; t, ps) = pp
    lags = st in (LOCALLY_SOLVED, OPTIMAL) ? _lifted_lags(dc, pp) : nothing
    _settle_transfer!(dc, pp)
    _settle_duty!(dc)
    if st ∉ (LOCALLY_SOLVED, OPTIMAL)
        pushstat!(t, st, ps)          # the failed period is a row, so it is legible
        t == 1 && error("benchmark does not replicate: $st")
        _drift_stop(dc)
        @warn "period $t: $st; trajectory truncated at period $(t - 1)"
        return false
    end
    pushstat!(t, st, ps)
    if t == 1 || dc.role !== :main || !dc.truncate
        _check_period_hinted(dc, t)
    else
        msg = _refusal(dc, t)
        if msg !== nothing
            # the period stands refused on its row, and the run keeps the periods before it
            dc.stat[end, :status] = REFUSED_STATUS
            _drift_stop(dc)
            @warn "$msg; trajectory truncated at period $(t - 1)"
            return false
        end
    end
    if t == 1
        repl = sum(value(M[:Y][S[i]]) * d.x0[i] for i in eachindex(S)) / sum(d.x0)
        isapprox(repl, 1.0; atol = 1e-3) ||
            error("benchmark does not replicate: aggregate output $repl")
    end
    dyn.warmstart && stamp!()
    dyn.solve_continuation === :parameters && snap!()

    _extend!(pp, _aggregates(dc, pp))
    _roll_receipts!(dc)
    _extend!(pp, _trade_and_debt!(dc, pp))
    _extend!(pp, _product!(dc, pp))
    _extend!(pp, _period_stocks!(dc, pp))
    _extend!(pp, _sector_rows!(dc, pp))
    _extend!(pp, _regional_rows!(dc, pp))
    t == dyn.n_periods - 1 && _drift_report(dc)
    _evolve_ownership!(dc, pp)
    _hold_capital!(dc, pp)
    _hold_debt!(dc, pp)
    _roll_savings!(dc, pp)
    _migrate!(dc, pp)
    _push_agg!(dc, pp)
    _lift_lags!(dc, lags)
    return true
end

"The run's frames, aggregates in `agg_units`."
function _frames(dc)
    (; dyn, agg, reg, sect, skill, stat) = dc
    if dyn.agg_units === :legacy
        agg.gdp ./= agg.gdp[1]
    elseif dyn.agg_units === :index
        for c in propertynames(agg)
            c in (:period, :ev) && continue
            agg[1, c] == 0 || (agg[!, c] ./= agg[1, c])
        end
    end
    return (agg = agg, regional = reg, sectoral = sect, skill = skill, status = stat)
end

"Solve `dyn.n_periods` equilibria, with `measured` from `_measurements` where given."
run_dynamics(mm::MacroModel, dyn::DynOptions; measured = nothing) =
    _run_dynamics(mm, dyn, measured, true)

"The run of `run_dynamics`; a refused period ends it where `truncate`, else throws."
function _run_dynamics(mm, dyn, measured, truncate)
    dc = _start_run(mm, dyn; measured, truncate)
    for t in 1:dyn.n_periods
        ok = try
            _period!(dc, t)
        catch
            # a run that stops on an error still reports the drift it read, and its twin's
            _drift_stop(dc)
            rethrow()
        end
        ok || break
    end
    return _frames(dc)
end
