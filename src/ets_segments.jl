# Several emission caps, each with its own permit price over its own emitters.

"One cap's emitters: sectors by name, and the households of the regions named."
struct EtsSegment
    "Segment name, unique and not empty; cbam_segment and ets_segment_cap name it."
    name::String
    "Sectors on this cap, by name; an emitter sits in one segment at most."
    sectors::Vector{String}
    "Regions whose households this cap covers; needs carbon_hh = true."
    households::Vector{String}
    "Region => share of this cap's permit revenue under permit_revenue = :cap_share."
    permit_shares::Dict{String,Float64}
end
EtsSegment(name::AbstractString; sectors = String[], households = String[],
           permit_shares = Dict{String,Float64}()) =
    EtsSegment(String(name), collect(String, sectors), collect(String, households),
               Dict{String,Float64}(permit_shares))
Base.:(==)(a::EtsSegment, b::EtsSegment) =
    a.name == b.name && a.sectors == b.sectors && a.households == b.households &&
    a.permit_shares == b.permit_shares
Base.hash(a::EtsSegment, h::UInt) = (x = hash(a.households, hash(a.sectors, hash(a.name,
    hash(:EtsSegment, h)))); isempty(a.permit_shares) ? x : hash(a.permit_shares, x))

"Each sector's and region household's segment (0: none), the names, and the border duty's."
function ets_segment_map(d, opts)
    segs = opts.ets_segments
    names = [g.name for g in segs]
    sec, hh = zeros(Int, length(d.sectors)), zeros(Int, length(d.regions))
    for (k, g) in enumerate(segs)
        isempty(g.name) && refuse("ets_segments: segment $k has no name; name each segment")
        findfirst(==(g.name), names) == k || refuse("ets_segments: two segments are named \
            $(g.name); give each its own name")
        for (v, keys, xs, what) in ((sec, d.sectors, g.sectors, "sector"),
                                    (hh, d.regions, g.households, "the household of"))
            for x in xs
                i = findfirst(==(x), keys)
                i === nothing && refuse("ets_segments: $what $x of segment $(g.name) is not in \
                    the data")
                v[i] == 0 || refuse("ets_segments: $what $x is in segment $(names[v[i]]) and \
                    in segment $(g.name); an emitter is in one segment at most")
                v[i] = k
            end
        end
    end
    cb = opts.cbam_segment
    isempty(cb) || cb in names || refuse("cbam_segment = \"$cb\" names no segment of \
        ets_segments; give one of $(join(names, ", ")), or \"\" for cbam_price")
    return (; K = length(segs), names, sec, hh, cbam = isempty(cb) ? 0 : findfirst(==(cb), names))
end

"The segments' build refusals; the segment map."
function _spec_segments(opts, d, etsaux)
    seg = ets_segment_map(d, opts)
    isempty(opts.cbam_segment) || seg.K > 0 || refuse("cbam_segment names the segment whose \
        permit price the border duty levies, and ets_segments is empty; drop it")
    isempty(opts.cbam_segment) || !isempty(opts.cbam_regions) || refuse("cbam_segment sets \
        the border duty's price, and cbam_regions = [] builds no duty; drop it")
    seg.K == 0 && return seg
    opts.carbon === :ets || refuse("ets_segments splits the permit cap, and carbon = \
        :$(opts.carbon) builds none; set carbon = :ets")
    cb, ch = carbon_base(d, opts), hh_covered(d, opts)
    for (k, nm) in enumerate(seg.names)
        hs = findall(==(k), seg.hh)
        isempty(hs) || opts.carbon_hh || refuse("ets_segments: segment $nm covers households, \
            and carbon_hh = false prices no household emissions; set carbon_hh = true")
        js = findall(==(k), seg.sec)
        sum(cb[js]; init = 0.0) + sum(ch[hs]; init = 0.0) > 0 || refuse("ets_segments: \
            segment $nm covers no emissions; give it emitters with emissions")
        fixed = isempty(js) && opts.household_emissions !== :fuel
        fixed && refuse("ets_segments: segment $nm covers households only, whose emissions \
            follow total consumption and not its price; give it sectors, or set \
            household_emissions = :fuel")
        etsaux && !isempty(hs) && opts.household_emissions !== :fuel && refuse("ets_clearing = \
            :auxiliary clears segment $nm by a cap row, and its households' emissions on \
            household_emissions = :consumption carry no row term; set household_emissions = \
            :fuel or ets_clearing = :secant")
    end
    return seg
end

"Whether the build admits the cap rows of ets_clearing = :auxiliary."
function _ets_aux_admits(o)
    o.carbon_revenue === :household && return false
    isempty(o.ets_segments) && return !o.carbon_hh || o.household_emissions === :fuel
    return o.household_emissions === :fuel || all(g -> isempty(g.households), o.ets_segments)
end

"Refuse a CO2-price instrument's key a segment covers: its cap sets that emitter's price."
function _ets_covered_keys(driver, ks, mm, pre)
    driver in (:carbon_price, :carbon_price_hh, :carbon) || return
    isempty(mm.opts.ets_segments) && return
    d = mm.d
    seg = ets_segment_map(d, mm.opts)
    for (n,) in ks
        j = driver === :carbon_price_hh ? nothing : findfirst(==(n), d.sectors)
        k = j === nothing ? seg.hh[findfirst(==(n), d.regions)] : seg.sec[j]
        what = j === nothing ? "the household of $n" : n
        k == 0 || refuse(pre * "$driver prices $what, which segment $(seg.names[k]) prices from \
            its cap; select the emitters no segment covers, or take it out of the segment")
    end
end

"Refuse the segment caps a build without segments carries, or a segmented build's one cap."
function _check_segments(opts, dyn)
    names = [g.name for g in opts.ets_segments]
    if isempty(names)
        dyn.ets_segment_cap === nothing || refuse("ets_segment_cap caps the segments of \
            ets_segments, and this build has none; drive ets_cap")
        isempty(dyn.ets_segment_index) || refuse("ets_segment_index indexes the segments' caps, \
            and this build has none; set ets_cap_index")
        return
    end
    dyn.ets_cap === nothing || refuse("ets_cap caps one permit market, and this build splits it \
        into ets_segments; drive ets_segment_cap, a cap in kg per segment and period")
    for k in sort!(collect(keys(dyn.ets_segment_index)))
        v = dyn.ets_segment_index[k]
        k in names || refuse("ets_segment_index: $k names no segment of ets_segments; give one \
            of $(join(names, ", "))")
        check_option(v, :ets_cap_index)
    end
    dyn.ets_segment_cap === nothing && return
    for nm in names, t in 1:dyn.n_periods
        _segcap_value(dyn, nm, t)
    end
    return
end

"Segment nm's cap path in period t, refused unless a positive number of kg."
function _segcap_value(dyn, nm, t)
    v = dyn.ets_segment_cap(nm, t)
    v isa Real && isfinite(v) && v > 0 && return Float64(v)
    refuse("period $t: ets_segment_cap gives segment $nm the cap $v; give each segment its cap \
        in kg, a positive number")
end

"The index rule of segment nm's cap."
_segindex(dyn, nm) = get(dyn.ets_segment_index, nm, dyn.ets_cap_index)

"Segment k's cap in period t, on the national index where its rule follows it."
function _segcap(dc, t, k)
    nm = dc.seg.names[k]
    return _segcap_value(dc.dyn, nm, t) * (_segindex(dc.dyn, nm) === :scale ? dc.scn[] : 1.0)
end

"The run's segment state: emissions per segment, prices, the root find's slopes, the frame."
function _dyn_segments(dc)
    (; seg, mm, d, sc, emh, hhcov, hhfuel, fuelpass!, cbout, eosc, fuelvq, emis, cbase, emb) = dc
    K = seg.K
    hhe(ri) = !mm.opts.carbon_hh ? 0.0 : !hhfuel ? d.co2_hh[ri] * sc[ri] * emh(ri) : hhcov(ri)
    js = [findall(==(k), seg.sec) for k in 1:K]
    hs = [findall(==(k), seg.hh) for k in 1:K]
    semis(k) = (fuelpass!();
                sum(cbout[j] * eosc(j) + fuelvq[j] for j in js[k]; init = 0.0) +
                sum(hhe(ri) for ri in hs[k]; init = 0.0))
    cemis(k) = k == 0 ? emis() : semis(k)
    ch = hh_covered(d, mm.opts)
    segbase(k) = sum(cbase[j] * emb(j) for j in js[k]; init = 0.0) +
                 sum(ch[ri] * emh(ri) for ri in hs[k]; init = 0.0)
    etsframe = K == 0 ? nothing :
        DataFrame(period = Int[], segment = String[], permit_price = Float64[],
                  emissions = Float64[], cap = Float64[], residual = Float64[])
    # the segment's free permits in kg and their value, where the build gives them
    K > 0 && dc.freeon && (etsframe.free_permits = Float64[]; etsframe.free_value = Float64[])
    return (; semis, cemis, segbase, hhe, segp = zeros(K), segjac = fill(NaN, K, K), etsframe)
end

"Whether the run clears several segments by the root find on their prices."
_segments_on(dc) = dc.seg.K >= 2 && dc.ets && !dc.etsaux && dc.dyn.ets_segment_cap !== nothing

"The cap the scalar secant clears: 0 the one cap, 1 a lone segment."
_k1(dc) = min(dc.seg.K, 1)

"Whether the scalar secant clears a cap: the one cap, or a lone segment's."
_scalar_on(dc) = dc.ets && !dc.etsaux && (dc.seg.K == 0 ? dc.dyn.ets_cap !== nothing :
    dc.seg.K == 1 && dc.dyn.ets_segment_cap !== nothing)

"Segment k's permit price per kg in force."
_segprice(dc, k) = dc.etsaux ? value(dc.M[:ETSP][dc.seg.names[k]]) / dc.etsnrm :
                   dc.seg.K == 1 ? dc.etsp[] : dc.segp[k]

"The gap to segment k's cap at price p and emissions e, as `_ets_resid` reads the one cap."
_seggap(p, e, c) = (p > 0 ? abs(e - c) : max(e - c, 0.0)) / c

"Period t's path prices on the emitters no segment covers; refused on a covered one."
function _drive_segments!(dc, t)
    (; dyn, mm, M, Rg, S, cbout, d, fuelled, hhlevy, hhfuel, chh, has_cbam, sc, emh, seg) = dc
    for (j, s) in enumerate(S)
        v, k = dyn.carbon_price(s, t), seg.sec[j]
        if k > 0
            v == 0 || refuse("carbon_price prices $s, which segment $(seg.names[k]) prices from \
                its cap; drive ets_segment_cap, or take $s out of the segment")
            continue
        end
        set_value!(M[:CTAX][s], v * cbout[j] / d.x0[j])
        fuelled && set_value!(M[:CFUEL][s], v)
    end
    for (ri, r) in enumerate(Rg)
        v, k = dyn.carbon_price_hh(r, t), seg.hh[ri]
        if k > 0
            v == 0 || refuse("carbon_price_hh prices the household of $r, which segment \
                $(seg.names[k]) prices from its cap; drive ets_segment_cap, or take it out")
        elseif hhlevy && hhfuel
            set_value!(M[:CHHP][r], v)
        elseif hhlevy
            chh[ri] = v * d.co2_hh[ri] * sc[ri] * emh(ri)
            set_value!(M[:CHH][r], chh[ri])
        elseif v != 0
            refuse(!mm.opts.carbon_hh ? "carbon_price_hh prices household direct emissions, \
                which carbon_hh = false does not build" : "carbon_revenue = :household returns \
                the household's levy on household_emissions = :consumption to it as a lump " *
                "sum that moves nothing, so none is built; set household_emissions = :fuel or \
                carbon_revenue = :government")
        end
    end
    if has_cbam && seg.cbam == 0
        set_value!(M[:CBAMP], dyn.cbam_price(t))
    elseif dyn.cbam_price(t) != 0
        refuse(has_cbam ? "cbam_segment = \"$(seg.names[seg.cbam])\" levies the border duty at \
            that segment's permit price; drive its ets_segment_cap, or set cbam_segment = \"\"" :
            "cbam_price drives the border-duty cells, which cbam_regions = [] does not build")
    end
    dc.etsaux || return
    for (k, nm) in enumerate(seg.names)
        set_value!(M[:ETSCAP][nm], dyn.ets_segment_cap !== nothing && t > 1 ? _segcap(dc, t, k) :
                                   10 * max(dc.segbase(k), 1.0) * dc.scn[])
    end
    _lift_ets!(M)
    return
end

"Put the prices `q` on the segments whose price moves from `p`."
function _segment_prices!(dc, t, p, q)
    for k in eachindex(q)
        q[k] == p[k] || _ets_price!(dc, t, q[k], k)
    end
end

"The segments' prices `p` stepped by the slopes `J` to the caps `c` from emissions `e`."
function _segment_step(p, e, c, J, lo)
    A = _active(p, e, c)
    q = copy(p)
    isempty(A) && return q
    dp = J[A, A] \ (c[A] .- e[A])
    # a singular slope steps each price on its own column, a flat one up by half
    all(isfinite, dp) || (dp = [J[k, k] < 0 ? (c[k] - e[k]) / J[k, k] : 0.5 * max(p[k], lo)
                                for k in A])
    q[A] .= clamp.(p[A] .+ dp, 0.0, 10 .* max.(p[A], lo))
    return q
end

"Broyden's update of the slopes `J` on the step `s` and the emissions' move `y`."
function _broyden!(J, s, y)
    nz = findall(!iszero, s)
    isempty(nz) && return J
    # the columns of prices that held still stay as measured, unknown ones unknown
    J[:, nz] .+= ((y .- J[:, nz] * s[nz]) * transpose(s[nz])) ./ sum(abs2, s)
    return J
end

"The segments priced or over their cap."
_active(p, e, c) = [k for k in eachindex(p) if p[k] > 0 || e[k] > c[k]]

"The segments' prices from those in force until each cap is met to ets_rtol: probes, then Newton."
function _clear_segments!(dc, pp, st)
    (; dyn, seg, segp, segjac, stamp!, M, xs, etsnrm, semis) = dc
    (; t, ps) = pp
    _segments_on(dc) && t > 1 && _solved(st) || return st
    K, tol, lo = seg.K, dyn.ets_rtol, ETSP_START / etsnrm
    c = [_segcap(dc, t, k) for k in 1:K]
    E() = [semis(k) for k in 1:K]
    gaps(p, e) = _seggap.(p, e, c)
    p, e = copy(segp), E()
    maximum(gaps(p, e)) <= tol && return st
    tight, budget = tol < ETS_RTOL, _ets_budget(tol)
    best = (g = maximum(gaps(p, e)), p = copy(p), e = copy(e), x = tight ? value.(xs) : Float64[])
    nst, it, pol = 0, 0, nothing
    while it < budget
        it += 1
        A = _active(p, e, c)
        u = findfirst(k -> any(isnan, view(segjac, :, k)), A)
        band = tight && best.g <= ETS_RTOL
        # an active price whose column is unknown is probed on its own
        if u === nothing
            q = band ? _segment_step(best.p, best.e, c, segjac, lo) :
                       _segment_step(p, e, c, segjac, lo)
        else
            q = copy(p)
            q[A[u]] = p[A[u]] > 0 ? 1.25 * p[A[u]] : lo
        end
        _segment_prices!(dc, t, p, q)
        stamp!()
        st = _solve!(M, ps)
        # a failed solve puts back the last prices that solved
        _solved(st) || (_segment_prices!(dc, t, q, p); break)
        e2 = E()
        if u !== nothing
            segjac[:, A[u]] .= (e2 .- e) ./ (q[A[u]] - p[A[u]])
        elseif !band
            _broyden!(segjac, q .- p, e2 .- e)
        end
        p, e = q, e2
        g = gaps(p, e)
        ps.ets_iters, ps.ets_resid = it, maximum(g)
        maximum(g) <= tol && break
        if tight
            maximum(g) < best.g ? (best = (g = maximum(g), p = copy(p), e = copy(e),
                                           x = value.(xs)); nst = 0) : (nst += 1)
            if best.g <= ETS_RTOL && (nst == ETS_STALL_STEPS || it == budget)
                # a warm start the price moves within PATH's tolerance is not solved again
                if pol === nothing && best.g > tol && isnan(ps.polish_tol)
                    pol, ps.polish_tol = ps.polish_miss, _root_polish(dc)
                    budget, nst = it + ETS_MAX_ITER, 0
                    continue
                end
                st, p = _segment_floor!(dc, pp, best, p)
                break
            end
        end
        it == budget && _segment_miss(dc, pp, "priced by the root find in its $budget steps", g)
    end
    pol === nothing || ((ps.polish_tol, ps.polish_miss) = (NaN, pol))
    segp .= p
    return st
end

"The tolerance the root's last steps solve to: the rounding floor of the run's largest value."
_root_polish(dc) = min(_round_floor(first(_largest_run(dc.mm, dc.dyn))),
                       PATH_DEFAULT_TOLERANCE / 10)

"The best prices put back and solved from their own solution, the floor warned once per run."
function _segment_floor!(dc, pp, best, p)
    (; M, xs, seg) = dc
    (; t, ps) = pp
    st = LOCALLY_SOLVED
    if best.p != p
        _segment_prices!(dc, t, p, best.p)
        set_start_value.(xs, best.x)
        st = _solve!(M, ps)
        _solved(st) || return st, best.p
    end
    c = [_segcap(dc, t, k) for k in 1:seg.K]
    g = _seggap.(best.p, [dc.semis(k) for k in 1:seg.K], c)
    ps.ets_resid = maximum(g)
    _segment_miss(dc, pp, "priced by the root find to the solves' noise floor", g)
    return st, best.p
end

"Warn once per report where a segment's gap `g` stays above ets_rtol, naming the worst."
function _segment_miss(dc, pp, how, g)
    k = argmax(g)
    _ets_miss(dc, pp, "of segment $(dc.seg.names[k]) $how", g[k])
end

"The caps the closure's re-solves moved cleared again, stepping through both on their slopes."
function _reclear_segments!(dc, pp, st)
    (; dyn, seg, segp, segjac, stamp!, M, etsnrm, semis) = dc
    (; t, ps) = pp
    _segments_on(dc) && t > 1 || return st
    K, lo = seg.K, ETSP_START / etsnrm
    c = [_segcap(dc, t, k) for k in 1:K]
    E() = [semis(k) for k in 1:K]
    J, prev, pa, ea = copy(segjac), Inf, Float64[], Float64[]
    for k in 1:ETS_MAX_ITER
        _solved(st) || break
        p, e = copy(segp), E()
        g = maximum(_seggap.(p, e, c))
        g > dyn.ets_rtol && g < prev || break
        prev = g
        if isempty(pa) || any(isnan, J[_active(p, e, c), _active(p, e, c)])
            st = _clear_segments!(dc, pp, st)
        else
            _broyden!(J, p .- pa, e .- ea)
            q = _segment_step(p, e, c, J, lo)
            _segment_prices!(dc, t, p, q)
            segp .= q
            stamp!()
            st = _solve!(M, ps)
        end
        pa, ea = p, e
        _solved(st) && (st = _closure_steps!(dc, pp, st))
    end
    _solved(st) && _segment_miss(dc, pp, "cleared again after the closure's re-solves",
                                 _seggap.(segp, E(), c))
    return st
end

"Each segment's price, emissions, cap and gap in the period's record; the worst in the status."
function _segment_gap!(dc, pp)
    (; seg, dyn, etsframe, etsaux) = dc
    (; t, ps) = pp
    capped = dyn.ets_segment_cap !== nothing && t > 1
    g = zeros(seg.K)
    for (k, nm) in enumerate(seg.names)
        p, e = _segprice(dc, k), dc.semis(k)
        c = dyn.ets_segment_cap === nothing ? NaN : _segcap(dc, t, k)
        g[k] = capped ? _seggap(p, e, c) : NaN
        row = (period = t, segment = nm, permit_price = p, emissions = e, cap = c,
               residual = g[k])
        if dc.freeon
            js = findall(==(k), seg.sec)
            row = merge(row, (free_permits = sum(dc.freekg, js; init = 0.0),
                              free_value = sum(dc.freev, js; init = 0.0)))
        end
        push!(etsframe, row)
    end
    capped && !etsaux || return
    ps.ets_resid = maximum(g)
    ps.ets_worst = seg.names[argmax(g)]
    return
end

"Segment k's emissions read off the build's cap row of ets_clearing = :auxiliary."
function _segment_row(mm, bld, k, hlegs)
    (; S, pdv, d, fuelled, n, ccarb, cet, R, dest, cetix, cbout, impc, seg, pub_regional, Rg) =
        bld
    M = mm.m
    (Y, PDR, MIA, EMFO, EMFC, EMFH, GA) = _objs(M, :Y, :PDR, :MIA, :EMFO, :EMFC, :EMFH, :GA)
    efv(P, x) = P === nothing ? nothing : MPSGE.get_variable(P[x])
    cdx(i, j) = sum(compensated_demand(N; depth = 0)
                    for N in MPSGE.netputs(Y[S[j]], pdv(i, d.region_of[j]))
                    if N isa MPSGE.Input; init = 0) * Y[S[j]]
    xsup(j) = !cet ? Y[S[j]] :
        sum(-compensated_demand(N; depth = 0) for r in 1:R if dest[j, r] > 0
            for N in MPSGE.netputs(Y[S[j]], PDR[cetix[(j, r)]]) if N isa MPSGE.Output;
            init = 0) * Y[S[j]] / d.x0[j]
    js = [j for j in 1:n if seg.sec[j] == k]
    gdir = gov_direct(d)
    ga(ri) = pub_regional ? GA[Rg[ri]] : GA
    hq(ri) = sum(w * q for (w, q) in hlegs[ri]; init = 0)
    # the government's direct CO2 counts unless government_carbon = :outside
    hhq(ri) = mm.opts.government_carbon === :outside ? hq(ri) : hq(ri) + gdir[ri] * ga(ri)
    return sum(_bs(cbout[j] * xsup(j), efv(EMFO, S[j])) for j in js if cbout[j] > 0;
               init = 0.0) +
           sum(_bs(ccarb[i, j] * cdx(i, j), efv(EMFC, S[j]))
               for j in js if fuelled for i in 1:n if ccarb[i, j] > 0; init = 0) +
           sum(_bs(impc[j] * MIA[S[j]], efv(EMFC, S[j])) for j in js if fuelled && impc[j] > 0;
               init = 0) +
           sum(_bs(hhq(ri), efv(EMFH, Rg[ri])) for ri in 1:R if seg.hh[ri] == k; init = 0)
end

"One cap row per segment under ets_clearing = :auxiliary, or the one cap's with its households."
function _constrain_segments!(mm, bld)
    (; etsaux, seg, cb0) = bld
    # the one cap's row without households is built with the model, as no household leg is read
    one = seg.K == 0 && mm.opts.carbon_hh
    etsaux && (seg.K > 0 || one) || return
    M = mm.m
    hlegs = one || any(>(0), seg.hh) ? household_legs(mm) : nothing
    ch = hh_covered(mm.d, mm.opts)
    for k in (one ? (0,) : 1:seg.K)
        P, C = k == 0 ? (M[:ETSP], M[:ETSCAP]) : (M[:ETSP][seg.names[k]], M[:ETSCAP][seg.names[k]])
        tot = max(sum(cb0[j] for j in eachindex(cb0) if seg.sec[j] == k; init = 0.0) +
                  sum(ch[ri] for ri in eachindex(seg.hh) if seg.hh[ri] == k; init = 0.0), 1.0)
        @aux_constraint(M, P, _ets_scaled(mm.opts,
            (MPSGE.get_variable(C) - _segment_row(mm, bld, k, hlegs)) / tot))
    end
    return
end

"A cap row times ets_row_scale, the row itself at one."
_ets_scaled(o, row) = o.ets_row_scale == 1 ? row : o.ets_row_scale * row

"The factor a cap row's value carries: ets_row_scale under :auxiliary clearing, else one."
_ets_row_factor(o) = o.carbon === :ets && o.ets_clearing === :auxiliary ? o.ets_row_scale : 1.0

"The kink note's advice where a permit cap's kink is certified from the columns, not its slack."
function _ets_placed_hint(o, bounds, slack)
    (slack || o.carbon !== :ets || o.ets_clearing !== :auxiliary) && return ""
    any(b -> startswith(b[2], "cap:emissions"), bounds) || return ""
    return "; certified from the columns, the permit price under its noise on the cap: \
        ets_row_scale holds the cap row tighter, 1e4 on the shipped table, for its slack"
end

# 1e8 solved every period on the shipped tables; at 1e10 two segments' benchmark failed
const ETS_ROW_SCALE_MAX = 1e8

"Refuse an ets_row_scale that is no factor; warn of one the build has no cap row for."
function _check_row_scale(o)
    s = o.ets_row_scale
    isfinite(s) && s > 0 || refuse("ets_row_scale = $s multiplies the cap rows of ets_clearing \
        = :auxiliary; give a positive finite factor, 1 to leave them as built")
    s <= ETS_ROW_SCALE_MAX || refuse("ets_row_scale = $s is above ETS_ROW_SCALE_MAX = \
        $ETS_ROW_SCALE_MAX: a cap row that heavy outweighs the model's other rows in the \
        solver's stopping test, and the benchmark no longer solves; give at most that")
    (s == 1 || o.carbon === :ets && o.ets_clearing === :auxiliary) && return
    why = o.carbon !== :ets ? "carbon = :$(o.carbon) builds" : "ets_clearing = :secant builds"
    @warn "ets_row_scale scales the cap rows of ets_clearing = :auxiliary, which $why none; \
        the value is inert" _id = :inert_ets_row_scale maxlog = 1
    return
end

"The permit-price objects of the build: per sector, per region's household, the border duty's."
function _ets_objs(M, seg, etsaux)
    # bound twice, so boxed: the closures below keep one type with or without a permit price
    P = nothing
    etsaux && (P = M[:ETSP])
    one(k) = !etsaux ? nothing : seg.K == 0 ? P : k > 0 ? P[seg.names[k]] : nothing
    etsx(j) = one(seg.K == 0 ? 0 : seg.sec[j])
    etsh(r) = one(seg.K == 0 ? 0 : seg.hh[r])
    etsb = one(seg.K == 0 ? 0 : seg.cbam)
    return (; etsx, etsh, etsb)
end

"Whether a cap in force holds its kg: the one cap's, or a segment's, on ets_cap_index = :fixed."
function _ets_fixed_caps(o, dyn)
    o.carbon === :ets || return false
    isempty(o.ets_segments) && return dyn.ets_cap !== nothing && dyn.ets_cap_index === :fixed
    return dyn.ets_segment_cap !== nothing &&
           any(g -> _segindex(dyn, g.name) === :fixed, o.ets_segments)
end

"Segment k's covered emissions in the frames: its sectors', its households', the clipped fuel."
function _gc_segment(mm, dy, res, k)
    o, d = mm.opts, mm.d
    n, R = length(d.sectors), length(d.regions)
    seg = ets_segment_map(d, o)
    X = reshape(res.sectoral.co2, n, :)
    js = seg.sec .== k
    e = vec(sum(X[js, :]; dims = 1))
    # a household's CO2 is its region's less the region's sectors', and the government's outside
    C = reshape(res.regional.co2, R, :)
    o.government_carbon === :outside && (C = C .- reshape(res.regional.government_co2, R, :))
    for ri in findall(==(k), seg.hh)
        e .+= C[ri, :] .- vec(sum(X[sectors_in(d, ri), :]; dims = 1))
    end
    o.carbon_levy === :fuel || return e
    cl = max.(vec(sum(fuel_account(d, o); dims = 1)) .- d.co2, 0.0)
    Y = reshape(res.sectoral.output, n, :)
    o.emission_factors &&
        (Y = Y .* reduce(hcat, [emission_multipliers(mm, dy, t).co2 for t in axes(Y, 2)]))
    return e .+ vec(sum((cl .* Y)[js, :]; dims = 1))
end

"Worst `f` of the gap of each fixed segment cap's covered emissions in the frames."
function _gc_segment_gap(mm, dy, res, f)
    w = 0.0
    for (k, g) in enumerate(mm.opts.ets_segments)
        _segindex(dy, g.name) === :fixed || continue
        e = _gc_segment(mm, dy, res, k)
        w = max(w, maximum(f(e[t] / dy.ets_segment_cap(g.name, t) - 1) for t in 2:length(e)))
    end
    return w
end

# given permit shares sum to one within this, and are then divided by their sum
const PERMIT_SHARE_TOL = 1e-6

"Each emitter's shares by region of its cap's permit revenue under :cap_share; nothing if levied."
function permit_weights(d, opts)
    check_option(opts.permit_revenue, :permit_revenue)
    segs = opts.ets_segments
    if opts.permit_revenue === :levied
        isempty(opts.permit_shares) && all(g -> isempty(g.permit_shares), segs) ||
            refuse("permit_shares divide the permit revenue under permit_revenue = :cap_share, \
                and :levied pays each levy where tax_incidence routes it; drop them " *
                "or set permit_revenue = :cap_share")
        return nothing
    end
    opts.carbon === :ets || refuse("permit_revenue = :cap_share divides the revenue of permits by \
        each region's share in the cap, and carbon = :$(opts.carbon) sells none; a carbon " *
        "tax and the border duty keep their routing by tax_incidence; set carbon = :ets")
    opts.public_agents === :regional || opts.carbon_revenue === :household ||
        refuse("permit_revenue = :cap_share pays each region's government its share of the \
            permit revenue, and public_agents = :national builds one government, which " *
            "receives it all; set public_agents = :regional, or carbon_revenue = :household to \
            pay the regions' households")
    isempty(segs) || isempty(opts.permit_shares) || refuse("permit_shares divides the one cap's \
        revenue, and ets_segments splits the cap; give each EtsSegment its permit_shares")
    seg = ets_segment_map(d, opts)
    cb, ch = carbon_base(d, opts), hh_covered(d, opts)
    hh(ri, k) = opts.carbon_hh && (k == 0 || seg.hh[ri] == k) ? ch[ri] : 0.0
    cov(k) = [sum(cb[j] for j in sectors_in(d, ri) if k == 0 || seg.sec[j] == k; init = 0.0) +
              hh(ri, k) for ri in eachindex(d.regions)]
    W = isempty(segs) ? [_permit_shares(d, opts.permit_shares, "permit_shares", cov(0))] :
        [_permit_shares(d, g.permit_shares, "the permit_shares of segment $(g.name)", cov(k))
         for (k, g) in enumerate(segs)]
    w(k) = seg.K == 0 ? W[1] : k == 0 ? nothing : W[k]
    return (; sec = [w(seg.K == 0 ? 0 : seg.sec[j]) for j in eachindex(d.sectors)],
              hh = [opts.carbon_hh ? w(seg.K == 0 ? 0 : seg.hh[ri]) : nothing
                    for ri in eachindex(d.regions)])
end

"Shares by region: those given, checked and divided by their sum, or the covered emissions'."
function _permit_shares(d, given, what, cov)
    isempty(given) && return cov ./ sum(cov)
    for r in sort!(collect(keys(given)))
        v = given[r]
        r in d.regions || refuse("$what: $r is not a region of the data")
        isfinite(v) && v >= 0 || refuse("$what gives $r the share $v; give a finite share at or \
            above zero")
    end
    s = sum(get(given, r, 0.0) for r in d.regions)
    abs(s - 1) <= PERMIT_SHARE_TOL || refuse("$what sum to $s; give shares summing to one within \
        PERMIT_SHARE_TOL = $PERMIT_SHARE_TOL, which are then divided by their sum")
    return [get(given, r, 0.0) / s for r in d.regions]
end

"Region r's receipts of the household levies chhq: the caps' shares, the rest as levied."
function _chh_shared(chhq, permw, r, Rg, opts, pb; own = false)
    cov = sum(chhq(Rg[y]) * permw.hh[y][r] for y in eachindex(Rg) if permw.hh[y] !== nothing;
              init = 0)
    unc = [y for y in eachindex(Rg) if permw.hh[y] === nothing]
    isempty(unc) && return cov
    # a household rebated keeps its own; a government by tax_incidence
    (own || opts.tax_incidence == :source_region) && return r in unc ? cov + chhq(Rg[r]) : cov
    return cov + sum(chhq(Rg[y]) for y in unc) * (pb.g[r] / sum(pb.g))
end

"Whether the build levies household emissions: not where a rebate returns a lump sum to its payer."
household_levy(o) = o.carbon_hh && (o.carbon_revenue === :government ||
    o.household_emissions === :fuel || o.permit_revenue === :cap_share)
