# The polish a fit's runs keep.

"Rounding floors a polish needs: stalls measured up to 1.5, none at 2."
const POLISH_FLOORS = 2.0

"The least polish_tol a fit's runs of `w` keep."
_bf_floor(mm, w) = POLISH_FLOORS * _round_floor(first(_largest_run(mm, w)), UNITS_MARGIN)

_bf_least(mm, w) = round(_bf_floor(mm, w), RoundUp; sigdigits = 2)

"Whether a fit's runs go without `w`'s polish_tol."
_bf_under(mm, w) = w.polish_tol !== nothing && w.polish_tol < _bf_floor(mm, w)

"The tolerance a fit's runs of `w` deliver."
_bf_tol(mm, w) = w.polish_tol === nothing || _bf_under(mm, w) ? PATH_DEFAULT_TOLERANCE :
                 w.polish_tol

"Warn of a polish_tol over the floor that the fit drops."
function _bf_floor_note(mm, w)
    get(task_local_storage(), _POLISH_MUTE, false) && return
    x = _bf_least(mm, w)
    @warn "fit_baseline: polish_tol = $(w.polish_tol) is under $POLISH_FLOORS rounding floors \
        of the start's run, $x, where a polish still stalls in some runs, so the fit's runs go \
        without it; raise polish_tol to $x"
    return
end

"The fit's run options, and whether polish_tol is under p0's floor."
function _bf_dyn(ds, mm, user, p0)
    # the foreign rate's residual needs it
    dyn = _nfa_measured(mm.opts, user) ? _with(user; report_detail = :extended) : user
    under = _bf_under(mm, baseline_dyn(ds, dyn, p0))
    under && (dyn = _bf_unpolished(dyn))
    return dyn, under
end

_bf_unpolished(w) = _with(w; polish_tol = nothing, polish_scope = :every)

"The user's options as the fit's runs took them."
_bf_ran(c, user) = c.under ? _bf_unpolished(user) : user

"The clause advising polish_tol at p's floor."
function _bf_polish(c, p)
    w = baseline_dyn(c.ds, c.dyn, p)
    x = _bf_least(c.mm, w)
    up = _bf_under(c.mm, w)
    w.polish_tol === nothing || w.polish_tol > x || up || return ""
    to = c.under || up ? "raise polish_tol" : "set polish_tol down"
    at = up ? ", the least its floor at the solution leaves" : ""
    return x * FIT_POLISH_GAIN <= _bf_tol(c.mm, w) ? ", or $to to $x$at" : ""
end
