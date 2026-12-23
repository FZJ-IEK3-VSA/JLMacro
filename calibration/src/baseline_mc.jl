# Baseline calibration, Monte Carlo: a fitted baseline held across the draws, or refitted per draw.

const BM_PRE = "baseline Monte Carlo: "

"Check every scenario on a baseline, then hold or refit each once: the scenarios and contexts."
function _bm_setup(d, scenarios, gids, reps)
    bls = Dict{Int,Any}()
    on = [k for (k, sc) in enumerate(scenarios) if sc.spec.baseline !== nothing]
    isempty(on) && return scenarios, bls
    uses, sets, mms, fids = IdDict{Any,Any}(), IdDict{Any,Int}(), Dict{Int,Any}(), IdDict{Any,Int}()
    mmof(g) = get!(() -> (m = build_model(d, deepcopy(reps[g])); set_silent(m.m); m), mms, g)
    for k in on
        sc, sp = scenarios[k], scenarios[k].spec
        sp.dyn === nothing || refuse(BM_PRE * "spec.dyn replaces every scenario's options, the \
            fitted baseline's among them; draw with dyn_map, which maps each scenario's own")
        use = get!(() -> _bs_use(sp.baseline), uses, sp)
        get!(sets, sp, length(sets) + 1)
        mm = mmof(gids[k])
        _bs_check(use.fit, mm, sc.dyn, use.changes)
        use.scenario === :held && _bs_frame(use.fit, mm)
        use.draw === :refit || continue
        sp.measure === :scenario && (_steer_measured(mm.opts, sc.dyn) ||
                                     _nfa_measured(mm.opts, sc.dyn)) &&
            refuse(BM_PRE * "scenario $(sc.name) measures, and under draw = :refit each draw's \
                fit runs under its own measurement on the drawn model; set measure = :draw")
    end
    out = copy(scenarios)
    for k in on
        sc, sp = scenarios[k], scenarios[k].spec
        use, fit = uses[sp], nothing
        if use.draw === :held
            s = _bs_go(use, mmof(gids[k]), sc.dyn)
            fit = s.fit
            sp.dyn_map === nothing && (out[k] = MCScenario(sc.name, sc.opts, s.dyn, sp, sc.ndraws))
        end
        # the fit's own dyn on the fit's own build; elsewhere it is held as any other
        other = !isempty(_bs_opts_diff(use.fit.print.opts, mmof(gids[k]).opts))
        bls[k] = (; use, set = sets[sp], fit, dyn = sc.dyn, own = sc.dyn === use.fit.user && !other,
                  other, use.draw, use.scenario, fid = get!(fids, use.fit, length(fids) + 1),
                  lean = _bs_spec(use.fit.design.spec; uncertainty = :none))
    end
    return out, bls
end

"The fit of the baseline's spec on drawn model `mm` and `dyn`, its logs kept; or why it failed."
function _bm_fit(bl, mm, dyn)
    f, _ = _bf_logged() do
        try
            _bs_refit(bl.use.fit, deepcopy(mm), dyn; spec = bl.lean)
        catch e
            e isa Refusal || e isa RunStop || rethrow()
            sprint(showerror, e)
        end
    end
    return f
end

"A per-draw fit's row of the fits table."
_bm_row(r::BaselineFit) = (status = r.status, converged = r.converged, met = r.met,
                           iterations = r.iterations, evaluations = r.evaluations,
                           short = !isempty(r.shortfalls), why = join(r.shortfalls, "; "))
_bm_row(why::String) = (status = :failed, converged = false, met = false, iterations = 0,
                        evaluations = 0, short = false, why)

"What a set's baseline fit of a draw is made from: the fit, the build, the draw, the options."
_bm_made(bl, x, um) = (bl.fid, bl.other ? 0 : bl.g, x, bl.spec.tc_form, bl.spec.profit,
                       bl.spec.tax_floor, bl.spec.armington_legs, um)

"Whether a and b are alike field by field: closures by what they hold, objects by their fields."
function _bm_alike(a, b)
    a === b && return true
    typeof(a) == typeof(b) || return false
    a isa Union{Number,AbstractString,Symbol,Nothing,Module,AbstractSet} && return isequal(a, b)
    a isa BaselineFit && return false
    a isa AbstractDict && return length(a) == length(b) &&
                                 all(k -> haskey(b, k) && _bm_alike(a[k], b[k]), keys(a))
    a isa AbstractArray && return size(a) == size(b) && all(_bm_alike.(a, b))
    a isa Union{Tuple,NamedTuple,Pair} && return all(_bm_alike.(Tuple(a), Tuple(b)))
    isstructtype(typeof(a)) || return isequal(a, b)
    return all(i -> isdefined(a, i) == isdefined(b, i) &&
                    (!isdefined(a, i) || _bm_alike(getfield(a, i), getfield(b, i))),
               1:fieldcount(typeof(a)))
end

"Another set's baseline fit of the draw `key`, made alike: (fit, the scenario it was made for)."
function _bm_shared(bl, key, made)
    for (set, e) in bl.cache
        set != bl.set && e[1] == key && _bm_alike(e[3], made) && return e[2]
    end
    return nothing
end

"The set's baseline fit of draw `x` on the fit's own build, drawn alike; or why not."
function _bm_base(bl, mm, x, um)
    bl.other || return _bm_fit(bl, mm, um)
    f = bl.use.fit
    fb, slot = get!(bl.builds, bl.set) do
        m = build_model(bl.d, deepcopy(f.print.opts))
        set_silent(m.m)
        (m, Ref{Any}(nothing))
    end
    m = _mc_drawn(fb, bl.spec, x, bl.d, f.print.opts, slot)
    m isa MacroModel && return _bm_fit(bl, m, um)
    return "the fit's build fails under this draw: " *
           (m === nothing ? "its benchmark does not solve" : m)
end

"A draw refitted on drawn model `mm`: its options, measurement and whether that is the fit's."
function _bm_refit_draw(bl, mm, mp, key, x)
    f, T = bl.use.fit, bl.dyn.n_periods
    dd = mp === nothing ? bl.dyn : _mc_map(mp, bl.dyn, T)
    base = bl.scenario === :held || bl.own
    # the set's baseline fit of this draw, made once: a draw's units share one chunk
    if base && first(get(bl.cache, bl.set, (nothing,))) != key
        um = mp === nothing ? f.user : _mc_map(mp, f.user, T)
        made = _bm_made(bl, x, um)
        # a set drawing the model alike on the same fit takes that set's fit of the draw
        sh = _bm_shared(bl, key, made)
        bl.cache[bl.set] = (key, sh === nothing ? _bm_base(bl, mm, x, um) : sh, made)
    end
    r = base ? bl.cache[bl.set][2] : _bm_fit(bl, mm, dd)
    made = base ? bl.cache[bl.set][3] : nothing
    bl.note[] = merge(bl.note[], (; fit = _bm_row(r), fail = r isa String ? r : "", made))
    r isa String && return nothing
    (bl.scenario === :refit || bl.own) && return (dyn = r.dyn, measured = r.measured, fixed = true)
    w = _bs_held(r, mm, dd)
    _check_options(mm.opts, w, mm.d)
    return (dyn = w, measured = nothing, fixed = false)
end

"Per set, the draws a failed fit drops from every scenario of it; warned, or refused if all."
function _bm_dropped(scendict, accs, bls)
    drop = Dict{Int,Vector{Int}}()
    for set in unique(b.set for b in values(bls))
        sids = sort!([k for (k, b) in bls if b.set == set])
        fails = sort!([(i, k, n.fail) for k in sids if haskey(accs, k)
                       for (i, n) in accs[k].notes if !isempty(n.fail)])
        drop[set] = unique(first.(fails))
        isempty(fails) && continue
        i, k, why = first(fails)
        what = "first draw $i of scenario $(scendict[k].name): $why"
        for s in sids
            all(in(drop[set]), 1:scendict[s].ndraws) && refuse(BM_PRE * "every draw of scenario \
                $(scendict[s].name) is dropped, a fit failing in each; $what")
        end
        n = maximum(scendict[s].ndraws for s in sids)
        @warn BM_PRE * "$(length(drop[set])) of $n draws dropped from scenarios \
            $(join((scendict[s].name for s in sids), ", ")), a fit failing in each; $what"
    end
    return drop
end

"Per scenario and draw, the scenario of another set whose fit of the draw is made alike, or \"\"."
function _bm_from(scendict, accs, bls)
    from = Dict{Int,Dict{Int,String}}()
    sids = sort!([k for k in keys(bls) if haskey(accs, k)])
    for i in unique(i for k in sids for i in keys(accs[k].notes))
        # the draw's fits made in scenario order: what each is made from, its scenario
        roots, owner = Tuple{Any,String}[], Dict{Int,String}()
        for k in sids
            n = get(accs[k].notes, i, nothing)
            (n === nothing || get(n, :made, nothing) === nothing) && continue
            set = bls[k].set
            if !haskey(owner, set)
                r = findfirst(x -> _bm_alike(x[1], n.made), roots)
                r === nothing && push!(roots, (n.made, scendict[k].name))
                owner[set] = r === nothing ? "" : roots[r][2]
            end
            get!(() -> Dict{Int,String}(), from, k)[i] = owner[set]
        end
    end
    return from
end

"Fold a baseline scenario's kept draws in draw order, counted again: its baseline readouts."
function _bm_fold!(acc, sc, bl, dropped, from = Dict{Int,String}())
    T, nd = sc.dyn.n_periods, sc.ndraws
    for i in dropped
        delete!(acc.draws, i); delete!(acc.rdraws, i); delete!(acc.skdraws, i)
    end
    keep = sort!([i for i in keys(acc.sects) if !(i in dropped)])
    acc.welford, acc.wfull = Welford(size(acc.welford.n)...), Welford(size(acc.welford.n)...)
    foreach(i -> _fold!(acc.welford, acc.sects[i]), keep)
    foreach(i -> acc.ns[i] == T && _fold!(acc.wfull, acc.sects[i]), keep)
    acc.nok, acc.ntrunc = count(i -> acc.ns[i] == T, keep), count(i -> 0 < acc.ns[i] < T, keep)
    tg = bl.use.fit.targets
    Y = fill(NaN, nd, nrow(tg))
    fits = DataFrame(draw = Int[], status = Symbol[], converged = Bool[], met = Bool[],
                     iterations = Int[], evaluations = Int[], short = Bool[], why = String[],
                     shared = Bool[], from = String[])
    for (i, n) in sort!(collect(acc.notes); by = first)
        i in dropped || n.y === nothing || (Y[i, :] = n.y)
        f = get(from, i, "")
        n.fit === nothing || push!(fits, (; draw = i, n.fit..., shared = !isempty(f), from = f))
    end
    sh = fits[fits.short .& .!in.(fits.draw, Ref(dropped)), :]
    nrow(sh) > 0 && @warn BM_PRE * "$(nrow(sh)) of $nd draws of scenario $(sc.name) keep a fit \
        short of its targets, as on_miss = :report allows; first draw $(sh.draw[1]): $(sh.why[1])"
    return (scenario = bl.scenario, draw = bl.draw,
            targets = tg[:, [:name, :period, :value, :sd, :exact]], readouts = Y, fits,
            dropped = copy(dropped))
end

"Per target row, its readout across the kept draws: n, mean, quantiles and the worst miss."
function mc_drift(res::MCResult; probs = MC_DRIFT_DEFAULTS.probs)
    b = res.baseline
    b === nothing && refuse("mc_drift reads the target rows of draws on a fitted baseline, and \
        this result runs on none; give MCSpec a baseline")
    df = copy(b.targets)
    cols = [filter(!isnan, c) for c in eachcol(b.readouts)]
    at(f) = [isempty(c) ? NaN : f(c) for c in cols]
    df.n = length.(cols)
    df.mean = at(mean)
    for p in probs
        df[!, Symbol("q", Int(round(100p)))] = at(c -> quantile(c, p))
    end
    df.worst = [isempty(c) ? NaN : maximum(abs.(c .- v)) for (c, v) in zip(cols, df.value)]
    df.worst_sd = df.worst ./ df.sd
    return df
end

# run_scenarios on a baseline: its context `bl` of a scenario, `bls` by scenario id
_mc_parent(bls, nw) = Dict{Int,Any}(k => merge(b, (; lean = _bs_spec(b.lean;
    evaluation = :distributed, nworkers = nw))) for (k, b) in bls)
_mc_baselines(d::MacroData, scenarios, gids, reps) = _bm_setup(d, scenarios, gids, reps)
_mc_held(bl::NamedTuple, mm, dd) = _bs_held(bl.fit, mm, dd)
_mc_refit(bl::NamedTuple, mm, mp, key, x) = _bm_refit_draw(bl, mm, mp, key, x)
_mc_read!(bl::NamedTuple, res, mm, dd) =
    (bl.note[] = merge(bl.note[], (; y = baseline_read(bl.use.fit.design, res, mm, dd))))
_mc_drops(scendict, accs, bls) =
    (drop = _bm_dropped(scendict, accs, bls), from = _bm_from(scendict, accs, bls))
_mc_refold!(acc, sc, bl::NamedTuple, drops, sid) =
    _bm_fold!(acc, sc, bl, drops.drop[bl.set], get(drops.from, sid, Dict{Int,String}()))
