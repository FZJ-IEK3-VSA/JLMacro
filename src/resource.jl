# A sector-specific natural resource: its benchmark rent, build terms, endowment and records.

"Each sector a resource option's keys name, with its value: a sector's label, or a good's."
function _res_keys(d::MacroData, x::AbstractDict, what)
    G = base_goods(d)
    out = Dict{Int,Float64}()
    for k in sort!(collect(keys(x)))
        v = x[k]
        js = (j = findfirst(==(k), d.sectors)) !== nothing ? [j] :
             (g = findfirst(==(k), G)) !== nothing ? findall(==(g), d.base_of) :
             refuse("$what names $(repr(k)), neither a sector nor a good of this dataset; name \
                 a sector as in mm.d.sectors, or a good for its sector in every region")
        for j in js
            haskey(out, j) && refuse("$what names $(d.sectors[j]) twice, by its label and by \
                its good; name it once")
            out[j] = Float64(v)
        end
    end
    return out
end

"The resource sectors, each one's benchmark rent and the capital left it, and the nest's sigma."
function resource_split(d::MacroData, o::ModelOptions)
    check_option(o.resource_rent, :resource_rent)
    check_option(o.resource_elasticity, :resource_elasticity)
    check_option(o.resource_nest, :resource_nest)
    if isempty(o.resource_share)
        o.resource_esub === nothing && o.resource_rent === :share &&
            o.resource_elasticity === :substitution && o.resource_nest === :top ||
            refuse("resource_esub, resource_rent, resource_elasticity and resource_nest \
            describe a sector's natural resource, and resource_share gives none; give \
            resource_share or drop them")
        return nothing
    end
    S, n = d.sectors, length(d.sectors)
    fig = _res_keys(d, o.resource_share, "resource_share")
    js = sort!(collect(keys(fig)))
    o.resource_esub === nothing && refuse("resource_share gives $(join(S[js], ", ")) a natural \
        resource, and resource_esub gives no elasticity between it and the sector's other \
        inputs; give one, " * "as 0.6 for the extractive sectors of Pothen and Hübler \
        (2017), or the output's supply elasticity under resource_elasticity = :supply")
    rent = zeros(n)
    for j in js
        v, k = fig[j], d.kd0[j]
        k > 0 || refuse("resource_share gives $(S[j]) a natural resource, and it has no \
            capital payments to carry the rent; drop it")
        if o.resource_rent === :share
            isfinite(v) && 0 < v < 1 || refuse("resource_share gives $(S[j]) $v; give the \
                rent's share of its capital payments in (0, 1): at 1 the sector would rent no \
                capital")
            rent[j] = v * k
        else
            isfinite(v) && 0 < v < k || refuse("resource_share gives $(S[j]) a rent of $v under \
                resource_rent = :value; give a value above zero and below its capital payments, \
                $k")
            rent[j] = v
        end
    end
    es = o.resource_esub isa Real ? Dict(j => Float64(o.resource_esub) for j in js) :
         _res_keys(d, o.resource_esub, "resource_esub")
    off = setdiff(keys(es), js)
    isempty(off) || refuse("resource_esub names $(join(S[sort!(collect(off))], ", ")), which \
        resource_share gives no resource; drop it there")
    gap = setdiff(js, keys(es))
    isempty(gap) || refuse("resource_esub gives no elasticity for $(join(S[gap], ", ")); give \
        one for every sector resource_share names")
    # the rent's share of the sector's input cost, which the supply form converts on
    theta = [rent[j] / (d.x0[j] * (1 - d.ty0[j])) for j in 1:n]
    esub, eta = zeros(n), zeros(n)
    sup = o.resource_elasticity === :supply
    for j in js
        e = es[j]
        isfinite(e) && e >= 0 || refuse("resource_esub gives $(S[j]) $e; give a finite \
            elasticity of zero or more")
        eta[j] = sup ? e : NaN
        # in value added the build converts eta through the nests above the resource's
        esub[j] = !sup ? e : o.resource_nest === :top ? e * theta[j] / (1 - theta[j]) : NaN
    end
    return (; js, rent, kc = d.kd0 .- rent, esub, eta, theta, nest = o.resource_nest)
end

"Capital payments by sector, the resource's rent taken off; `d.kd0` itself where none is built."
capital_cells(d::MacroData, o::ModelOptions) =
    (r = resource_split(d, o)) === nothing ? d.kd0 : r.kc

"Region x's benchmark capital consumption over its capital payments, the resource's rent apart."
_cfcsh(d, o::ModelOptions, x) = (rs = resource_split(d, o)) === nothing ? _cfcsh(d, x) :
    (J = sectors_in(d, x); _per_base(sum(d.cfc0[J]), sum(rs.kc[J]),
                                     () -> "the capital consumption of $(d.regions[x])"))

"A resource endowment growing at a constant rate per period, one rate or sector or good => rate."
struct ResourceGrowth <: Function
    rate::Union{Float64,Dict{String,Float64}}
end
resource_growth(rate::Real) = ResourceGrowth(Float64(rate))
resource_growth(rate::AbstractDict) = ResourceGrowth(Dict{String,Float64}(rate))
function (g::ResourceGrowth)(s, t)
    g.rate isa Float64 && return (1 + g.rate)^(t - 1)
    r = get(g.rate, s, nothing)
    r === nothing && (r = get(g.rate, last(split(s, ':'; limit = 2)), 0.0))
    return (1 + r)^(t - 1)
end

"The build's resource price, elasticity and endowment parameters; nothing where none is built."
function _declare_resource!(M, bld)
    (; d, opts, S, kapf) = bld
    rs = resource_split(d, opts)
    rs === nothing && return nothing
    SR = S[rs.js]
    @commodities(M, begin
        PRES[SR], (description = "Price of a sector's natural resource")
    end)
    @parameters(M, begin
        SIGMA_RES[SR], 0, (description = "Resource against the sector's other inputs")
        RESV[SR], 1, (description = "Resource endowment over its benchmark")
    end)
    for j in rs.js
        isnan(rs.esub[j]) || set_value!(SIGMA_RES[S[j]], rs.esub[j])
    end
    on = falses(length(S))
    on[rs.js] .= true
    # net of the capital tax, as the capital legs are
    q(j) = kapf[d.region_of[j]] * rs.rent[j]
    inc(x) = (J = [j for j in rs.js if d.regions[d.region_of[j]] == x];
              isempty(J) ? nothing : sum(PRES[S[j]] * q(j) * RESV[S[j]] for j in J))
    return (; rs..., on, PRES, RESV, SIGMA_RES, q, inc)
end

"Sector j's resource leg at the top of its inputs, nothing where it has none."
_resource_leg(bld, j) = (r = bld.rsrc) === nothing || !r.on[j] ? nothing :
    (c = r.PRES[bld.S[j]], q = r.q(j), esub = r.SIGMA_RES[bld.S[j]],
     taxes = bld.kaptaxes(j), refp = 1 / bld.kapf[bld.d.region_of[j]], nest = r.nest,
     eta = isnan(r.esub[j]) ? r.eta[j] : nothing, name = bld.S[j])

"Set each resource sector's SIGMA_RES to v(j, split), or to `vec`, a per-sector vector."
function _set_res_esub!(mm, v; vec = nothing)
    rs = resource_split(mm.d, mm.opts)
    S = mm.d.sectors
    rs === nothing && refuse("SIGMA_RES sets a natural resource's nest, and this build has \
        none; build with resource_share")
    if vec !== nothing
        w = expand_param(vec, length(S))
        off = [S[j] for j in eachindex(S) if !iszero(w[j]) && !(j in rs.js)]
        isempty(off) || refuse("SIGMA_RES is set on $(join(first(off, 3), ", ")), which have \
            no natural resource; give them zero")
        v = (j, _) -> w[j]
    end
    for j in rs.js
        x = v(j, rs)
        isfinite(x) && x >= 0 || refuse("SIGMA_RES gives $(S[j]) $x; give a finite elasticity \
            of zero or more")
        set_value!(mm.m[:SIGMA_RES][S[j]], x)
    end
    return mm
end

"Put sector j's resource at the top of its inputs or beside its value-added nest `kl`."
function _place_resource!(nests, nps, res, kl)
    if res.nest === :top
        _top_resource!(nests, nps, res)
        n0 = :s
    else
        # the capital-labour nest under a nest of its own, the resource beside it
        nests[:rva], nests[kl] = (nests[kl][1], res.esub), (:rva, nests[kl][2])
        push!(nps, MPSGE.PreNetput(res.c, res.q, "rva", res.taxes, res.refp, MPSGE.Input,
                                   Any[]))
        n0 = :rva
    end
    res.eta === nothing || set_value!(res.esub, _res_supply_esub(nests, nps, n0, res))
    return
end

"A build term's benchmark number: a parameter's value, an expression at the starting point."
_res_num(x::Real) = Float64(x)
_res_num(x::MPSGE.ScalarParameter) = value(x)
_res_num(x) = JuMP.value(v -> JuMP.is_parameter(v) ? JuMP.parameter_value(v) :
                              JuMP.start_value(v), x)

"Resource sigma for output supply eta: e0 = s(1-w0)/w0, e_k = (e_(k-1) + s_k(1-w_k))/w_k, root eta."
function _res_supply_esub(nests, nps, n0, res)
    V = Dict{Symbol,Float64}()
    for np in nps
        np.netput_type === MPSGE.Input || continue
        v, k = _res_num(np.quantity) * _res_num(np.reference_price), Symbol(np.nest)
        while k !== missing
            V[k] = get(V, k, 0.0) + v
            k = nests[k][1]
        end
    end
    w0 = _res_num(res.q) * _res_num(res.refp) / V[n0]
    # the nests from the resource's up to the root: each one's share in its parent, its sigma
    ws, k = Tuple{Float64,Float64}[], n0
    while (p = nests[k][1]) !== missing
        push!(ws, (V[k] / V[p], _res_num(nests[p][2])))
        k = p
    end
    lo = foldl((e, (w, sg)) -> (e + sg * (1 - w)) / w, ws; init = 0.0)
    e = foldl((e, (w, sg)) -> e * w - sg * (1 - w), reverse(ws); init = res.eta)
    res.eta >= lo || refuse("resource_esub gives $(res.name) a supply elasticity of \
        $(res.eta), and with its resource fixed the nests above it give its output one of $lo \
        already; give at least that, or set resource_elasticity = :substitution")
    return e * w0 / (1 - w0)
end

"Sector j's resource elasticity as built, the base its scaling reads."
_res_base(mm, j) = (p = mm.m[:SIGMA_RES][mm.d.sectors[j]];
                    last(mm.base_params[findfirst(x -> first(x) === p, mm.base_params)]))

"Region r's solved resource rent net of the capital tax at `kapf` added to `k`; `k` where none."
function _rent_add(mm, J, kapf, k)
    rs = resource_split(mm.d, mm.opts)
    rs === nothing && return k
    S, M = mm.d.sectors, mm.m
    return k + kapf * sum((value(M[:PRES][S[j]]) * rs.rent[j] * value(M[:RESV][S[j]])
                           for j in J if j in rs.js); init = 0.0)
end

# the sector frame's resource columns, where a resource is built
const RESOURCE_COLUMNS = (:resource_supply, :resource_price, :resource_rent)

"Refuse resource paths and indices the run cannot give, and a resource read as depreciating."
function _check_resource(opts, dyn, d)
    check_option(dyn.resource_index, :resource_index)
    rs = resource_split(d, opts)
    S, T = d.sectors, dyn.n_periods
    if rs === nothing
        dyn.resource_index === :fixed || refuse("resource_index = :$(dyn.resource_index) sets \
            the index of a natural resource's endowment, and this build has none; drop it or \
            build with resource_share")
        for s in S, t in 1:T
            dyn.resource_supply(s, t) == 1 || refuse("resource_supply drives a natural \
                resource's endowment, and this build has none; build with resource_share")
        end
        return
    end
    dyn.resource_index === :scale && !opts.baseline_scale && refuse("resource_index = :scale \
        rides the endowment on the scale index, which baseline_scale = false does not build; \
        build with baseline_scale = true or set resource_index = :fixed")
    g = dyn.resource_supply
    if g isa ResourceGrowth && g.rate isa Dict
        G = base_goods(d)
        bad = [k for k in keys(g.rate) if !(k in S[rs.js]) &&
               !(k in G && any(j -> G[d.base_of[j]] == k, rs.js))]
        isempty(bad) || refuse("resource_growth names $(join(sort!(bad), ", ")), which carries \
            no natural resource in this build; name a resource sector or its good")
    end
    for j in rs.js
        v = g(S[j], 1)
        v == 1 || refuse("period 1: resource_supply gives $(S[j]) $v, and period 1 is the \
            benchmark; give 1 in period 1")
    end
    return
end

"Period t's resource endowments: the path, on the region's scale index under :scale."
function _drive_resource!(dc, t)
    (; rsplit, M, dyn, sc, d) = dc
    rsplit === nothing && return
    for j in rsplit.js
        s = d.sectors[j]
        v = Float64(dyn.resource_supply(s, t))
        isfinite(v) && v > 0 || refuse("period $t: resource_supply gives $s $v; give a \
            positive, finite endowment over its benchmark")
        dyn.resource_index === :scale && (v *= sc[d.region_of[j]])
        set_value!(M[:RESV][s], v)
    end
    return
end

"The run's resource state and the sector frame's resource columns; nothing where none."
function _dyn_resource(dc)
    (; mm, sect) = dc
    rs = resource_split(mm.d, mm.opts)
    rs === nothing && return (; rsplit = nothing, rescols = nothing)
    for c in RESOURCE_COLUMNS
        sect[!, c] = Float64[]
    end
    M, d, on = mm.m, mm.d, falses(length(mm.d.sectors))
    on[rs.js] .= true
    kapf = 1 .- capital_tax_rates(d, mm.opts)
    # the endowment in benchmark money, the owner's price, the sector's payment with the tax
    function rescols(j)
        on[j] || return (resource_supply = 0.0, resource_price = 0.0, resource_rent = 0.0)
        s, ri = d.sectors[j], d.region_of[j]
        q, p = rs.rent[j] * value(M[:RESV][s]), value(M[:PRES][s])
        return (resource_supply = q, resource_price = p,
                resource_rent = p * q * kapf[ri] * (1 + dc.kaprate(ri)))
    end
    return (; rsplit = rs, rescols)
end

"Largest gap of a run's resource endowments from their path over the benchmark rent."
function growth_resource_residual(mm, dy, res)
    rs = resource_split(mm.d, mm.opts)
    sf = res.sectoral
    return maximum(abs(sf.resource_supply[k] / rs.rent[j] - dy.resource_supply(s, sf.period[k]))
                   for j in rs.js for s in (mm.d.sectors[j],)
                   for k in findall(==(s), sf.sector); init = 0.0)
end
