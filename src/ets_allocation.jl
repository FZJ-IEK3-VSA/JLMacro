# Free allocation of permits under carbon = :ets: build terms, run state and refusals.

"Refuse an ets_allocation the build cannot carry."
function _check_allocation(o)
    check_option(o.ets_allocation, :ets_allocation)
    o.ets_allocation === :auctioned && return
    o.carbon === :ets || refuse("ets_allocation = :$(o.ets_allocation) gives permits free, and \
        carbon = :$(o.carbon) builds no permits; set carbon = :ets")
    return
end

"A sector's levy rate under emissions-based free permits: its share off; the rate itself else."
_free_disc(free, j, rate) = free === nothing || (q = free.disc(j)) === nothing ? rate : rate * q

"The build's free permits, nothing where it auctions: share, price, subsidy and value."
function _free_objs(M, bld, cb0, etsnrm, etsx)
    (; opts, S, d, etsaux, n, seg) = bld
    _check_allocation(opts)
    opts.ets_allocation === :auctioned && return nothing
    @parameters(M, begin
        FREE[S], 0, (description = "Free permits in force, per unit of the benchmark base")
    end)
    etsaux || @parameters(M, begin
        FREEP[S], 0, (description = "Permit price on a sector's free permits, money per kg")
    end)
    on = [cb0[j] > 0 && (seg.K == 0 || seg.sec[j] > 0) for j in 1:n]
    # per kg: the cap row's price, or the price the secant puts on the sector
    pkg(j) = etsaux ? etsx(j) / etsnrm : FREEP[S[j]]
    pkgv(j) = etsaux ? MPSGE.get_variable(etsx(j)) / etsnrm : FREEP[S[j]]
    ob, eb = opts.ets_allocation === :output_based, opts.ets_allocation === :emissions_based
    rf = opts.ets_allocation === :refunded
    Son = S[on]
    # the refund per unit of output, which its row sets to the share of the sector's own bill
    rf && !isempty(Son) && @auxiliaries(M, begin
        RFD[Son], (description = "Refund of free permits per unit of output", start = 0.0)
    end)
    # the subsidy per unit of output, the refund's or at the benchmark intensity, specific
    sub(j) = rf && on[j] ? RFD[S[j]] :
             ob && on[j] ? pkg(j) * FREE[S[j]] * (cb0[j] / d.x0[j]) : nothing
    # free in proportion to its own emissions, the sector pays the price less its share
    disc(j) = eb && on[j] ? 1 - FREE[S[j]] : nothing
    val(j) = pkg(j) * FREE[S[j]] * cb0[j]
    valv(j) = pkgv(j) * FREE[S[j]] * cb0[j]
    return (; on, sub, disc, val, valv, gf = opts.ets_allocation === :grandfathered, rf)
end

"Each refunding sector's row: its refund on output equals its share of its own permit bill."
function _constrain_refund!(M, bld)
    (; free, S, pdv, d, fuelled, n, ccarb, cet, R, dest, cetix, cbout, impc, etsaux, etsx,
       etsnrm) = bld
    (free === nothing || !free.rf) && return
    (Y, PDR, MIA, EMFO, EMFC, FREE) = _objs(M, :Y, :PDR, :MIA, :EMFO, :EMFC, :FREE)
    v(x) = MPSGE.get_variable(x)
    efv(P, j) = P === nothing ? nothing : v(P[S[j]])
    cdx(i, j) = sum(compensated_demand(N; depth = 0)
                    for N in MPSGE.netputs(Y[S[j]], pdv(i, d.region_of[j]))
                    if N isa MPSGE.Input; init = 0) * Y[S[j]]
    xsup(j) = !cet ? Y[S[j]] :
        sum(-compensated_demand(N; depth = 0) for r in 1:R if dest[j, r] > 0
            for N in MPSGE.netputs(Y[S[j]], PDR[cetix[(j, r)]]) if N isa MPSGE.Output;
            init = 0) * Y[S[j]] / d.x0[j]
    # the sector's kg on the levied legs, as the cap row counts them
    kg(j) = _bs(cbout[j] * xsup(j), efv(EMFO, j)) +
            sum(_bs(ccarb[i, j] * cdx(i, j), efv(EMFC, j))
                for i in 1:n if fuelled && ccarb[i, j] > 0; init = 0) +
            (fuelled && impc[j] > 0 ? _bs(impc[j] * MIA[S[j]], efv(EMFC, j)) : 0)
    pk(j) = etsaux ? v(etsx(j)) / etsnrm : v(M[:FREEP][S[j]])
    for j in 1:n
        free.on[j] || continue
        @aux_constraint(M, M[:RFD][S[j]],
            v(M[:RFD][S[j]]) * xsup(j) - v(FREE[S[j]]) * pk(j) * kg(j) / d.x0[j])
    end
    return
end

"The grandfathered value by host region, the levy recipients' payment, capital income with it."
function _free_terms(M, bld)
    (; free, Jr, Rg, R, pb, opts, pub_regional, kinc, permw, n) = bld
    (free === nothing || !free.gf) &&
        return (; frentx = nothing, frentv = nothing, kincf = kinc, gfree = nothing,
                  hfree = nothing)
    js(rr) = [j for j in Jr[rr] if free.on[j]]
    frentx(rr) = sum(free.val(j) for j in js(rr); init = 0)
    frentv(rr) = sum(free.valv(j) for j in js(rr); init = 0)
    # the recipients pay it as each receives the levy: tax_incidence routes it
    gfree(r) = !pub_regional ? sum(frentx(x) for x in Rg) :
        opts.tax_incidence == :source_region ? frentx(Rg[r]) :
        sum(frentx(x) for x in Rg) * (pb.g[r] / sum(pb.g))
    # rebated to households, the levy of a region's sectors is its household's, which pays it
    hh = opts.carbon_revenue === :household
    # under the cap's shares each recipient pays its share of every free sector's value
    shared(r) = sum(free.val(j) * permw.sec[j][r] for j in 1:n if free.on[j]; init = 0)
    pay = permw === nothing ? (hh ? frentx : gfree) : hh ? rr -> shared(findfirst(==(rr), Rg)) :
          shared
    return (; frentx, frentv, kincf = x -> kinc(x) + frentv(x), gfree = hh ? nothing : pay,
              hfree = hh ? pay : nothing)
end

"Period t's free shares on FREE: zero in period one, a grandfathered share on its cap's index."
function _drive_free!(dc, t)
    (; mm, M, dyn, S, freeon, alloc) = dc
    freeon || return
    f = dyn.ets_free
    for (j, s) in enumerate(S)
        v = f === nothing || t == 1 ? 0.0 : Float64(f(s, t))
        alloc === :grandfathered && v != 0 && (v *= _free_index(dc, j))
        set_value!(M[:FREE][s], v)
    end
    return
end

"The index a sector's grandfathered permits ride: its cap's, or its segment's."
function _free_index(dc, j)
    k = dc.seg.K == 0 ? 0 : dc.seg.sec[j]
    ix = k == 0 ? dc.dyn.ets_cap_index : _segindex(dc.dyn, dc.seg.names[k])
    return ix === :scale ? dc.scn[] : 1.0
end

"The cap in force over the permits given free at current output: stopped where they exceed it."
function _free_over(dc, pp)
    (; freeon, alloc, seg, freekg, dyn) = dc
    (; t) = pp
    freeon && alloc === :output_based && t > 1 || return
    for k in (seg.K == 0 ? (0,) : 1:seg.K)
        (k == 0 ? dyn.ets_cap : dyn.ets_segment_cap) === nothing && continue
        js = [j for j in eachindex(seg.sec) if k == 0 || seg.sec[j] == k]
        q, c = sum(freekg, js; init = 0.0), _etscap(dc, t, k)
        q <= c && continue
        stop_run("period $t: the output-based free permits$(k == 0 ? "" : " of segment \
            $(seg.names[k])") come to $(round(q; sigdigits = 4)) kg at the period's output, \
            above the cap of $(round(c; sigdigits = 4)); lower the ets_free shares or raise \
            the cap")
    end
    return
end

"Refuse an ets_free path the build cannot give: no free allocation, no cap, uncovered or above it."
function _check_free(opts, dyn, d)
    dyn.free_booking === :gross || _free_built(opts) || refuse("free_booking = \
        :$(dyn.free_booking) books the value of permits given free, and this build gives none \
        free; drop it or build with carbon = :ets and an ets_allocation that gives them")
    f = dyn.ets_free
    f === nothing && return
    alloc = opts.carbon === :ets ? opts.ets_allocation : :auctioned
    alloc === :auctioned && refuse("ets_free gives permits free, and this build auctions \
        them; build with carbon = :ets and ets_allocation = :grandfathered, :output_based, \
        :emissions_based or :refunded")
    seg = ets_segment_map(d, opts)
    cb = carbon_base(d, opts)
    segs = seg.K > 0
    (segs ? dyn.ets_segment_cap : dyn.ets_cap) === nothing && refuse("ets_free gives free \
        permits under a cap, and no $(segs ? "ets_segment_cap" : "ets_cap") drives one; drive it")
    T = 2:dyn.n_periods
    v(s, t) = (x = f(s, t); x isa Real && isfinite(x) && x >= 0 ? Float64(x) :
        refuse("period $t: ets_free gives $s the share $x; give a finite share at or above \
            zero, 0 for none"))
    # period one is the benchmark, solved before a cap binds, so it holds no permits to give
    for s in [d.sectors; opts.carbon_hh ? setdiff(d.regions, d.sectors) : String[]]
        x = f(s, 1)
        x isa Real && iszero(x) || refuse("period 1: ets_free gives $s the share $x, and \
            period 1 is the benchmark, solved before ets_cap or ets_segment_cap binds, so it has \
            no permits to give; give 0 in period 1")
    end
    for (j, s) in enumerate(d.sectors), t in T
        x = v(s, t)
        x == 0 && continue
        alloc === :emissions_based && x > 1 && refuse("period $t: ets_free gives $s the share \
            $x, and ets_allocation = :emissions_based frees that share of its own emissions, \
            so above one it would pay the sector to emit; give at most 1")
        alloc === :refunded && x > 1 && refuse("period $t: ets_free gives $s the share $x, \
            and ets_allocation = :refunded refunds that share of its own permit bill on its \
            output, so above one the refund would exceed the bill; give at most 1")
        cb[j] > 0 || refuse("ets_free gives $s free permits, and $s has no emissions under the \
            cap's base; give it 0")
        segs && seg.sec[j] == 0 && refuse("ets_free gives $s free permits, and no segment of \
            ets_segments covers it; give it 0 or add it to a segment")
    end
    if opts.carbon_hh
        for (ri, r) in enumerate(d.regions), t in T
            r in d.sectors && continue
            (segs && seg.hh[ri] == 0) && continue
            iszero(f(r, t)) || refuse("ets_free gives the household of $r free permits, and \
                a household holds none: permits go free to producers, and a household's own levy \
                would only return to it as a lump sum; give $r 0")
        end
    end
    alloc === :grandfathered || return
    # the free quantity and the cap ride the same index, so the kg compare as given
    for t in T, k in (segs ? (1:seg.K) : (0,))
        js = [j for j in eachindex(cb) if k == 0 || seg.sec[j] == k]
        q = sum(v(d.sectors[j], t) * cb[j] for j in js; init = 0.0)
        c = k == 0 ? Float64(dyn.ets_cap(t)) : _segcap_value(dyn, seg.names[k], t)
        q <= c || refuse("period $t: ets_free gives $(round(q; sigdigits = 4)) kg free under \
            the cap$(k == 0 ? "" : " of segment $(seg.names[k])") of \
            $(round(c; sigdigits = 4)); lower the shares or raise the cap")
    end
    return
end

"Whether the build gives permits free."
_free_built(o) = o.carbon === :ets && o.ets_allocation !== :auctioned

# the sector frame's columns where permits are given free
const FREE_COLUMNS = (:permit_price, :free_permits, :free_value)
