# MPSGE within-period equilibrium.

using MPSGE, JuMP
import Serialization

# MPSGE hashes a commodity by its model's address, which orders its sums afresh in every build
Base.hash(c::MPSGE.ScalarCommodity, h::UInt) = hash(c.name, hash(:ScalarCommodity, h))

# MPSGE orders its rows' sums by its tables' slots, which deserialisation fills afresh
const _DICT_LAYOUT = fieldnames(Dict) ==
                     (:slots, :keys, :vals, :ndel, :count, :age, :idxfloor, :maxprobe)

"The tables of `M` whose order a run reads, those a model holds first, then its blocks'."
_ordered_dicts(M) = Any[M.object_dict, M.productions, M.demands, M.commodities, M.endowments,
                        M.final_demands]
_ordered_dicts(M, ::Val{:blocks}) = Any[[P.netputs for P in MPSGE.productions(M)];
                                        [D.demand_flow for D in MPSGE.demands(M)]]

"Whether `k` hashes alike in every process."
_hash_alike(k) = k isa Union{Symbol,AbstractString,Integer,MPSGE.ScalarCommodity} ||
                 k isa Tuple && all(_hash_alike, k)

"A table's slots and keys in order, where its keys hash alike in every process."
_dict_layout(d::Dict) = _DICT_LAYOUT && all(_hash_alike, keys(d)) ?
    (d.slots, collect(keys(d)), d.ndel, d.idxfloor, d.maxprobe) : nothing

"Table `d` laid out as `l` records it, or left as it is where a key no longer finds its slot."
function _dict_layout!(d::Dict{K,V}, l) where {K,V}
    # a table still filling, where the model is reached from inside it, stays as it is
    (l === nothing || length(l[2]) != length(d) || !all(k -> haskey(d, k), l[2])) && return d
    slots, ks, ndel, idxfloor, maxprobe = l
    vs = [d[k] for k in ks]
    kk, vv = Memory{K}(undef, length(slots)), Memory{V}(undef, length(slots))
    j = 0
    for i in eachindex(slots)
        iszero(slots[i] & 0x80) && continue
        j += 1
        kk[i], vv[i] = ks[j], vs[j]
    end
    d.slots, d.keys, d.vals = copy(slots), kk, vv
    d.ndel, d.idxfloor, d.maxprobe, d.age = ndel, idxfloor, maxprobe, d.age + 1
    all(((k, v),) -> get(d, k, d) === v, zip(ks, vs)) || Base.rehash!(d)
    return d
end

function Serialization.serialize(s::Serialization.AbstractSerializer, M::MPSGE.MPSGEModel)
    Serialization.serialize_cycle_header(s, M) && return
    foreach(i -> Serialization.serialize(s, getfield(M, i)), 1:nfields(M))
    Serialization.serialize(s, [_dict_layout.(_ordered_dicts(M));
                                _dict_layout.(_ordered_dicts(M, Val(:blocks)))])
    return
end
function Serialization.deserialize(s::Serialization.AbstractSerializer, T::Type{MPSGE.MPSGEModel})
    M = invoke(Serialization.deserialize, Tuple{Serialization.AbstractSerializer,DataType}, s, T)
    ls, top = Serialization.deserialize(s), _ordered_dicts(M)
    foreach(_dict_layout!, top, ls)
    foreach(_dict_layout!, _ordered_dicts(M, Val(:blocks)), ls[length(top)+1:end])
    return M
end

"Layout `l` with its keys as a deep copy recorded in `d` holds them."
_copied_layout(l, d::IdDict) =
    l === nothing ? nothing : (l[1], [Base.deepcopy_internal(k, d) for k in l[2]], l[3:end]...)

# Base re-inserts a table's entries on deepcopy, so a copy keeps its source's layout as a sent one
function Base.deepcopy_internal(M::MPSGE.MPSGEModel, d::IdDict)
    haskey(d, M) && return d[M]::MPSGE.MPSGEModel
    top = _ordered_dicts(M)
    ls = [_dict_layout.(top); _dict_layout.(_ordered_dicts(M, Val(:blocks)))]
    C = invoke(Base.deepcopy_internal, Tuple{Any,IdDict}, M, d)::MPSGE.MPSGEModel
    ls = _copied_layout.(ls, Ref(d))
    foreach(_dict_layout!, _ordered_dicts(C), ls)
    foreach(_dict_layout!, _ordered_dicts(C, Val(:blocks)), ls[length(top)+1:end])
    return C
end

# Indexable commodity lookup: the netput macros parse `PDV[i, r]` where a call cannot go.
struct _PdIndex; f::Function; end
Base.getindex(p::_PdIndex, i, r) = p.f(i, r)

struct MacroModel
    m::MPSGEModel
    d::MacroData
    opts::ModelOptions
    base_labour::LabourClosure   # reset_model! restores opts.labour to this
    # every parameter's value as build_model left it; what reset_model! restores
    base_params::Vector{Pair{MPSGE.ScalarParameter,Number}}
    arm_r::Vector{Int}           # buyer region of each Armington composite; empty where none
    # (ix, dest) of the destination varieties from build_model, nothing unless :cet
    cet::Union{Nothing,NamedTuple{(:ix, :dest),Tuple{Dict{Tuple{Int,Int},Int},Matrix{Float64}}}}
    # (origin sector, consuming region) -> HT/PDH index from build_model; empty unless les
    ht::Dict{Tuple{Int,Int},Int}
    # (origin, buyer) -> PHIC index from build_model; empty unless cell_productivity
    phic::Dict{Tuple{Int,Int},Int}
    # SHW cells, groups and origin nests from build_model; nothing unless share_shifters
    shw::Union{Nothing,NamedTuple}
    # household cells and their groups from build_model; nothing unless demand_shifters
    dsh::Union{Nothing,NamedTuple}
    # (sector, tier) -> PLJ index from build_model; empty unless labour_mobility = :cet
    lcj::Dict{Tuple{Int,Int},Int}
    u0::Matrix{Float64}          # benchmark unemployment rate, per (region, skill)
    nl::Vector{Any}              # net-lending row per region; nothing unless regional public agents
    hh::Any                      # closure expressions and calibration; nothing unless built
end

"The tables a build holds apart from its MPSGE model, in field order."
_model_dicts(mm) = Any[x for f in fieldnames(MacroModel)
                       for x in (getfield(mm, f) isa NamedTuple ? values(getfield(mm, f)) :
                                 (getfield(mm, f),)) if x isa Dict]

function Serialization.serialize(s::Serialization.AbstractSerializer, mm::MacroModel)
    Serialization.serialize_type(s, MacroModel, false)
    foreach(i -> Serialization.serialize(s, getfield(mm, i)), 1:nfields(mm))
    Serialization.serialize(s, _dict_layout.(_model_dicts(mm)))
    return
end
function Serialization.deserialize(s::Serialization.AbstractSerializer, T::Type{MacroModel})
    mm = invoke(Serialization.deserialize, Tuple{Serialization.AbstractSerializer,DataType}, s, T)
    foreach(_dict_layout!, _model_dicts(mm), Serialization.deserialize(s))
    return mm
end
function Base.deepcopy_internal(mm::MacroModel, d::IdDict)
    ls = _dict_layout.(_model_dicts(mm))
    c = invoke(Base.deepcopy_internal, Tuple{Any,IdDict}, mm, d)::MacroModel
    foreach(_dict_layout!, _model_dicts(c), _copied_layout.(ls, Ref(d)))
    return c
end

"`mm.ht` as `(good, region) => activity` pairs in activity order."
_ht_pairs(mm) = sort!(collect(mm.ht); by = last)

"`mm.phic` as `(input, buyer) => parameter` pairs in parameter order."
_phic_pairs(mm) = sort!(collect(mm.phic); by = last)

"Set the indexed elasticity parameters from `opts`, over each one's index set."
function apply_elasticities!(M, opts::ModelOptions, d::MacroData)
    for (sym, fld, key) in ELASTICITY_FIELDS
        if key === :good_region
            G = base_goods(d)
            v = expand_arm(getfield(opts, fld), G, d.base_of, length(d.regions))
            for (gi, g) in enumerate(G), (ri, r) in enumerate(d.regions)
                set_value!(M[sym][g, r], v[gi, ri])
            end
        elseif key === :region
            v = _region_vec(getfield(opts, fld), length(d.regions))
            for (ri, r) in enumerate(d.regions)
                set_value!(M[sym][r], v[ri])
            end
        else
            v = expand_param(getfield(opts, fld), length(d.sectors))
            for j in (key === :import ? findall(mi_sectors(d, opts)) : eachindex(d.sectors))
                set_value!(M[sym][d.sectors[j]], v[j])
            end
        end
    end
    return M
end

_elast_entry(sym::Symbol) =
    (i = findfirst(e -> e[1] == sym, ELASTICITY_FIELDS);
     i === nothing ? nothing : ELASTICITY_FIELDS[i])

"Sector indices that entry `e` sets on `mm`: every sector, or those with an import pair."
function _elast_sectors(mm, e)
    e[3] === :import || return eachindex(mm.d.sectors)
    js = findall(mi_sectors(mm.d, mm.opts))
    isempty(js) && refuse("$(e[1]) sets the import pair's elasticity, and this build pairs no \
        import leg; set esub_imp > 0 on a sector with extra-system imports and intermediate \
        inputs, under production = :klems residual ones")
    return js
end

"Elasticity of the non-essential intermediate nest; `esub_ne` selects it under adaptation."
ne_esub(opts, ESUB_CES, ESUB_LINEAR, s) =
    (opts.production == :ces ||
     (opts.production == :leontief_adapted && opts.esub_ne == :ces)) ?
        ESUB_CES[s] : ESUB_LINEAR[s]

"Reason `opts` does not build the nest elasticity `fld` sets, or nothing if it does."
function _inert_nest(opts::ModelOptions, fld::Symbol)
    p = opts.production
    ne = p === :leontief_adapted ? opts.esub_ne : p
    by = "production = :$p" * (p === :leontief_adapted ? " with esub_ne = :$ne" : "")
    fld in (:sigma_e, :sigma_m, :sigma_kle) && p !== :klems &&
        return "sets a KLEMS nest, which production = :$p does not build"
    fld === :sigma_klem && !(p === :klems && opts.klems_nesting === :nested) &&
        return "sets the KLEM nest, which only klems_nesting = :nested builds"
    fld === :sigma_gen && opts.generation_nest !== :technology &&
        return "sets the generator nest, which only generation_nest = :technology builds"
    fld === :sigma_hm && opts.skill_nesting !== :nested &&
        return "sets the nest of the later tiers, which only skill_nesting = :nested builds"
    fld === :sigma_l && !opts.skills && return "sets the tier nest, which only skills = true builds"
    fld === :esub_ces && ne !== :ces &&
        return "sets the CES intermediate nest, which $by does not build"
    fld === :esub_linear && ne !== :linear &&
        return "sets the linear intermediate nest, which $by does not build"
    return nothing
end

"Elasticity symbols among `syms` whose nest `opts` does not build."
_inert_symbols(opts::ModelOptions, syms) =
    [s for s in syms
     if (e = _elast_entry(s); e !== nothing && _inert_nest(opts, e[2]) !== nothing)]

"Warn of each elasticity changed from its default whose nest `opts` does not build."
function _warn_inert_nests(opts::ModelOptions)
    base = ModelOptions()
    for (_, fld, _) in ELASTICITY_FIELDS
        why = _inert_nest(opts, fld)
        why === nothing && continue
        # klems_values = :sector fills these from the data
        opts.klems_values === :sector && fld in (:sigma_klem, :sigma_hm) && continue
        any(!=(getfield(base, fld)), getfield(opts, fld)) || continue
        @warn "$fld $why; the value is inert" _id = Symbol(:inert_, fld) maxlog = 1
    end
    return
end

"Warn if `mm` does not build the nest elasticity `sym` sets."
function _warn_inert_elasticity(mm, sym)
    e = _elast_entry(sym)
    why = e === nothing ? nothing : _inert_nest(mm.opts, e[2])
    why === nothing ||
        @warn "$sym $why; the value is inert" _id = Symbol(:inert_, sym) maxlog = 1
    return
end

"Class nest of origins `gi`: the first origin's, or by `weight` the value majority's."
function _arm_parent(gi, parent, weight)
    weight === nothing && return parent(gi[1])
    cls = unique(parent.(gi))
    tot = [sum(weight(i) for i in gi if parent(i) === c) for c in cls]
    top = cls[tot .== maximum(tot)]
    length(top) == 1 && return top[1]
    tied = [i for i in gi if parent(i) in top]
    return parent(tied[argmax(weight.(tied))])
end

"CES origin nest per multi-origin base good, or per good under `wrap`; returns the parents."
function arm_nests!(nests, d, orig, parent, BG, rb, ESUB_ARM, ESUB_ARM_DM, two_level,
                    weight = nothing, sfx = "", wrap = false)
    armparent = Dict{Int,Symbol}()
    rbi = findfirst(==(rb), d.regions)
    for g in unique(d.base_of[i] for i in orig)
        gi = [i for i in orig if d.base_of[i] == g]
        if length(gi) > 1 || wrap
            an = Symbol("arm", g, sfx)
            ap = _arm_parent(gi, parent, weight)
            fi = [i for i in gi if d.region_of[i] != rbi]
            if two_level && length(fi) < length(gi)
                nests[an] = (ap, ESUB_ARM_DM[BG[g], rb])
                for i in gi; armparent[i] = an; end
                if length(fi) > 1
                    mn = Symbol("armm", g, sfx)
                    nests[mn] = (an, ESUB_ARM[BG[g], rb])
                    for i in fi; armparent[i] = mn; end
                end
            else
                nests[an] = (ap, ESUB_ARM[BG[g], rb])
                for i in gi; armparent[i] = an; end
            end
        else
            armparent[gi[1]] = parent(gi[1])
        end
    end
    return armparent
end

"Wrapper nest of base good `g` for buying region `rn` in a national public activity."
natnest(g, rn) = Symbol("arm", g, "_", rn)

"Block nest of buying region `rn` in a national activity under `national_allocation = :value`."
blocknest(rn) = Symbol("blk_", rn)

"Add a production block from a nest table `name => (parent | missing, elasticity)`."
function add_nested!(M, act, nests, nps)
    gens = Any[MPSGE.GeneratedNest(MPSGE.ScalarNest(string(nm), string(nm), sp[2]),
                                   sp[1] === missing ? missing : string(sp[1]))
               for (nm, sp) in sort!(collect(nests); by = first)]
    MPSGE.add_production!(M, MPSGE.ScalarProduction(msg -> error(msg), act,
        MPSGE.create_nodes(M, gens, act), nps, Any[]))
end

"`armington = :cell` final demand: the per-origin splice over the buyer's column `dem`."
cell_final!(M, d, BG, act, pout, out, esub, dem::AbstractVector{<:Real}, rb, pdf, dutyf, PFX,
            mfx, taxes, refp, ESUB_ARM, ESUB_ARM_DM, two_level, sfx = ""; qty = nothing) =
    cell_final!(M, d, BG, act, pout, out, esub, [(dem, rb, sfx)], pdf, (i, _) -> dutyf(i),
                PFX, mfx, taxes, refp, ESUB_ARM, ESUB_ARM_DM, two_level, false;
                qty = qty === nothing ? nothing : (i, _) -> qty(i))

"Multi-block form: a splice per `(dem, rb, sfx)` block, each good wrapped under `wrap`."
function cell_final!(M, d, BG, act, pout, out, esub, blocks::AbstractVector{<:Tuple}, pdf,
                     dutyf, PFX, mfx, taxes, refp, ESUB_ARM, ESUB_ARM_DM, two_level, wrap;
                     qty = nothing)
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:t => (missing, 0),
                                                          :s => (missing, esub))
    nps = Any[MPSGE.PreNetput(pout, out, "t", taxes, refp, MPSGE.Output, Any[])]
    for (dem, rb, sfx) in blocks
        orig = [i for i in eachindex(dem) if dem[i] > 0]
        ap = arm_nests!(nests, d, orig, _ -> :s, BG, rb, ESUB_ARM, ESUB_ARM_DM, two_level,
                        nothing, sfx, wrap)
        for i in orig
            push!(nps, MPSGE.PreNetput(pdf(i), qty === nothing ? dem[i] : qty(i, rb),
                                       string(ap[i]), dutyf(i, rb), 1, MPSGE.Input, Any[]))
        end
    end
    mfx === nothing ||
        push!(nps, MPSGE.PreNetput(PFX, mfx, "s", Tax[], 1, MPSGE.Input, Any[]))
    add_nested!(M, act, nests, nps)
end

"National activity under `:value`: Cobb-Douglas over per-region blocks of the netted cells `q`."
function national_final!(M, d, BG, act, pout, out, taxes, refp, esub, q, mfx, alpha, pdf,
                         dutyf, PFX, ESUB_ARM, ESUB_ARM_DM, two_level, cell; mult = nothing,
                         good = nothing)
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:t => (missing, 0), :s => (missing, 1))
    nps = Any[MPSGE.PreNetput(pout, out, "t", taxes, refp, MPSGE.Output, Any[])]
    for (r, rb) in enumerate(d.regions)
        orig = [i for i in axes(q, 1) if q[i, r] > 0]
        mx = mfx === nothing ? 0.0 : mfx[r]
        isempty(orig) && mx <= 0 && continue
        bn = blocknest(rb)
        nests[bn] = (:s, esub[r])
        ap = cell ? arm_nests!(nests, d, orig, _ -> bn, BG, rb, ESUB_ARM, ESUB_ARM_DM,
                               two_level, nothing, "_" * rb, true) : Dict(i => bn for i in orig)
        for i in orig
            qi = mult === nothing ? q[i, r] * alpha(rb) : q[i, r] * alpha(rb) * mult(i, r)
            # a region's composite carries the duty on its own inputs
            push!(nps, MPSGE.PreNetput(good === nothing ? pdf(i) : good(i, r), qi, string(ap[i]),
                                       cell ? dutyf(i, rb) : Tax[], 1, MPSGE.Input, Any[]))
        end
        mx > 0 && push!(nps, MPSGE.PreNetput(PFX, mx * alpha(rb), string(bn), Tax[], 1,
                                             MPSGE.Input, Any[]))
    end
    add_nested!(M, act, nests, nps)
end

"Sectors whose import leg is nested, so `MIA` intermediates the forex purchase."
mi_sectors(d, opts) =
    [!iszero(v) && d.imp0[j] > 0 &&
     any(d.Z0[i, j] > 0 && (opts.production != :klems || !d.emask[i] && !d.mmask[i])
         for i in eachindex(d.sectors))
     for (j, v) in enumerate(expand_param(opts.esub_imp, length(d.sectors)))]

"Generator rows a buyer nests apart: those of `generation_nest = :technology`, else none."
gen_rows(d, opts) = opts.generation_nest == :technology ?
    [startswith(replace(s, r"^[^:\s]+:" => ""), "Production of electricity by")
     for s in d.sectors] : falses(length(d.sectors))

"Class nest of each input buyer `j` buys, as the build routes it; `mi` pairs an import leg."
function input_nests(d, opts, j, gen = gen_rows(d, opts), mi = false)
    p, root = opts.production, mi ? :dm : :s
    out = Pair{Int,Symbol}[]
    for i in eachindex(d.sectors)
        d.Z0[i, j] > 0 || continue
        push!(out, i => p == :klems ?
            (d.emask[i] ? (gen[i] ? :gen : :en) : d.mmask[i] ? :ma :
             opts.klems_materials == :all ? :ot : root) :
            p == :leontief || p == :leontief_adapted && d.essential[i, j] ? root : :ne)
    end
    return out
end

"Origin nests of buyer j's inputs where `armington = :cell` builds them; each input's parent."
function origin_nests!(nests, d, opts, j, nest, BG, rb, ESUB_ARM, ESUB_ARM_DM)
    intparent = Dict(nest)
    # a sector routed to the cell splice for esub_imp alone must not gain origin nests
    opts.armington == :cell && :intermediate in arm_scope(opts) || return intparent
    return arm_nests!(nests, d, first.(nest), i -> intparent[i], BG, rb, ESUB_ARM, ESUB_ARM_DM,
                      opts.armington_nesting == :two_level,
                      opts.armington_parent === :value ? i -> d.Z0[i, j] : nothing)
end

"Share-shifter groups: per buyer and class nest its cells, their values and origin nests."
function share_groups(d, opts, cellix, miv)
    gen, BG, none = gen_rows(d, opts), base_goods(d), _PdIndex((g, r) -> 0)
    cell = Vector{Tuple{Int,Int}}(undef, length(cellix))
    for (c, k) in cellix
        cell[k] = c
    end
    group = zeros(Int, length(cellix))
    groups = NamedTuple{(:buyer, :nest, :cells, :z0, :origin),
                        Tuple{Int,Symbol,Vector{Int},Vector{Float64},Vector{Vector{Int}}}}[]
    for j in eachindex(d.sectors)
        nest = input_nests(d, opts, j, gen, miv[j])
        arm = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}()
        ap = origin_nests!(arm, d, opts, j, nest, BG, d.regions[d.region_of[j]], none, none)
        # the nests above an input up to its class nest, which an origin nest may take by value
        up(i) = (x = [ap[i]]; while haskey(arm, x[end]); push!(x, arm[x[end]][1]); end; x)
        chain = Dict(i => up(i) for (i, _) in nest)
        for c in unique(last(chain[i]) for (i, _) in nest)
            ins = [i for (i, _) in nest if last(chain[i]) === c]
            ks = [cellix[(i, j)] for i in ins]
            # each origin nest under the class nest, by the inputs it holds
            org = [[cellix[(i, j)] for i in ins if a in chain[i]]
                   for a in sort!(collect(keys(arm))) if any(i -> a in chain[i], ins)]
            push!(groups, (buyer = j, nest = c, cells = ks, z0 = [d.Z0[i, j] for i in ins],
                           origin = org))
            group[ks] .= length(groups)
        end
    end
    return (; ix = cellix, cell, group, groups)
end

"The share shifters of `mm`, refused where the build has none."
_shw(mm) = mm.shw === nothing ? refuse("this build carries no share shifters; build with \
    ModelOptions(share_shifters = true)") : mm.shw

"Period t's weight per SHW cell and its multiplier w / Σ s0 w over the group, one if uniform."
function _share_multipliers(mm, dyn, t)
    sh, S = _shw(mm), mm.d.sectors
    w, m = zeros(length(sh.cell)), ones(length(sh.cell))
    for g in sh.groups
        for k in g.cells
            i, j = sh.cell[k]
            v = dyn.share_weight(S[i], S[j], t)
            v isa Real && isfinite(v) && v >= 0 || refuse("period $t: the share weight of \
                $(S[i]) in $(S[j]) is $v; give a finite, non-negative weight")
            w[k] = v
        end
        ws = w[g.cells]
        any(>(0), ws) || refuse("period $t: every share weight in the $(g.nest) nest of \
            $(S[g.buyer]) is zero, which leaves the nest nothing to buy; give one of its \
            inputs a positive weight")
        for o in g.origin
            any(k -> w[k] > 0, o) && continue
            refuse("period $t: every share weight on the origins of \
                $(join(S[first.(sh.cell[o])], ", ")) in $(S[g.buyer]) is zero, which leaves \
                their origin nest nothing to buy, and its CES no share to divide by; give one \
                of them a positive weight")
        end
        m[g.cells] .= _norm_mult(ws, g.z0)
    end
    return (weight = w, multiplier = m)
end

"Multipliers `w / Σ z0 w` over the group's values `z0`; a uniform weight sets one exactly."
_norm_mult(ws, z0) = allequal(ws) ? ones(length(ws)) : ws ./ (sum(z0 .* ws) / sum(z0))

"Household cells per region: the goods bought, their benchmark values and origin nests."
function demand_groups(d, opts, cellin; cell_in = c -> false)
    R, n = length(d.regions), length(d.sectors)
    ix = Dict{Tuple{Int,Int},Int}()
    # in htix's order, so a cell's index is its HT activity's under les
    for r in 1:R, i in 1:n
        d.cons0[i, r] > 0 && (ix[(i, r)] = length(ix) + 1)
    end
    cell = Vector{Tuple{Int,Int}}(undef, length(ix))
    foreach(((c, k),) -> cell[k] = c, ix)
    BG, none = base_goods(d), _PdIndex((g, r) -> 0)
    groups = map(1:R) do r
        ins = [i for i in 1:n if d.cons0[i, r] > 0]
        arm = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}()
        # cell_final!'s origin nests, which only the consumption activity's splice builds
        org = cellin && !opts.les ? _origin_sets(d, opts, ins, r, i -> ix[(i, r)]) : Vector{Int}[]
        (region = r, cells = [ix[(i, r)] for i in ins], q0 = d.cons0[ins, r], origin = org)
    end
    fin(v, c) = final_groups(d, opts, v, cell_in(c);
                             blocks = cell_in(c) || national_composites(opts, c))
    final = (investment = fin(d.inv_r, :investment), government = fin(d.gov_r, :government))
    return (; ix, cell, groups, les = opts.les, final)
end

"The origin nests the splice builds over goods `ins` of block r, as lists of cells by `k`."
function _origin_sets(d, opts, ins, r, k; sfx = "", wrap = false)
    arm, none = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(), _PdIndex((g, r) -> 0)
    ap = arm_nests!(arm, d, ins, _ -> :s, base_goods(d), d.regions[r], none, none,
                    opts.armington_nesting == :two_level, nothing, sfx, wrap)
    up(i) = (x = [ap[i]]; while haskey(arm, x[end]); push!(x, arm[x[end]][1]); end; x)
    ch = Dict(i => up(i) for i in ins)
    return [[k(i) for i in ins if a in ch[i]] for a in sort!(collect(keys(arm)))]
end

"A final user's cells by block: its region, a national agent's buying block, or 0 the nation."
function final_groups(d, opts, v, cellin; blocks = cellin)
    reg = opts.public_agents === :regional
    blk = reg || blocks || opts.national_allocation === :value
    q = reg ? v : blk ? national_cells(v) : reshape(vec(sum(v, dims = 2)), :, 1)
    ix, groups = Dict{Tuple{Int,Int},Int}(), []
    for b in axes(q, 2)
        ins = [i for i in axes(q, 1) if q[i, b] > 0]
        rb = blk ? b : 0
        foreach(i -> ix[(i, rb)] = length(ix) + 1, ins)
        org = cellin ? _origin_sets(d, opts, ins, b, i -> ix[(i, rb)];
                                    sfx = reg ? "" : "_" * d.regions[b], wrap = !reg) :
              Vector{Int}[]
        push!(groups, (region = rb, cells = [ix[(i, rb)] for i in ins], q0 = q[ins, b],
                       origin = org))
    end
    cell = Vector{Tuple{Int,Int}}(undef, length(ix))
    foreach(((c, k),) -> cell[k] = c, ix)
    return (; ix, cell, groups, nation = !blk)
end

"The demand shifters of `mm`, refused where the build has none."
_dsh(mm) = mm.dsh === nothing ? refuse("this build carries no demand shifters; build with \
    ModelOptions(demand_shifters = true)") : mm.dsh

"Refuse a committed_marginal a build does not read."
function _check_demand(opts, dyn)
    check_option(dyn.les_basket, :les_basket)
    why = !opts.les ? "les = false, where the consumption composite's price already weights the \
        period's preferences," : !opts.demand_shifters ? "demand_shifters = false" : ""
    dyn.les_basket === :benchmark || isempty(why) || refuse("les_basket = :period weights the \
        LES consumer price by the period's reference bundle, which $why does not build; build \
        with ModelOptions($(opts.les ? "demand_shifters" : "les") = true), or drop les_basket")
    check_option(dyn.committed_marginal, :committed_marginal)
    dyn.committed_marginal === :rebased && return
    why = !opts.les ? "les = false" : !opts.demand_shifters ? "demand_shifters = false" : ""
    isempty(why) || refuse("committed_marginal sets the LES marginal quantities under a \
        committed path, which $why does not build; build with ModelOptions($(opts.les ?
        "demand_shifters" : "les") = true), or drop it")
    return
end

"Refuse a household driver away from neutral in period t where the build carries no parameter."
function _demand_neutral(mm, dyn, t)
    d, o = mm.d, mm.opts
    o.demand_shifters || _final_neutral(d, dyn, t)
    o.demand_shifters && o.les && return
    for r in eachindex(d.regions), i in eachindex(d.sectors)
        d.cons0[i, r] > 0 || continue
        s, rg = d.sectors[i], d.regions[r]
        o.demand_shifters || dyn.taste(s, rg, t) == 1.0 || refuse("period $t: taste on $s in \
            $rg shifts the household's demand for the good, which demand_shifters = false does \
            not build; build with ModelOptions(demand_shifters = true)")
        for (f, v0) in ((:committed, 1.0), (:committed_shift, 0.0))
            getfield(dyn, f)(s, rg, t) == v0 && continue
            fix = o.les ? "demand_shifters" : "les"
            refuse("period $t: $f on $s in $rg moves the household's committed quantity of the \
                good, which $fix = false does not build; build with ModelOptions($fix = true)")
        end
    end
    return
end

const FINAL_WEIGHTS = (investment = :investment_weight, government = :government_weight)

"Driver keys of final user u's cells: good and block, \"\" the nation; none without the switch."
_final_keys(mm, u) = mm.dsh === nothing ? () :
    ((mm.d.sectors[i], b == 0 ? "" : mm.d.regions[b]) for (i, b) in getfield(mm.dsh.final, u).cell)

"Refuse a final user's weight away from one on a build without demand shifters."
function _final_neutral(d, dyn, t)
    for (u, f) in pairs(FINAL_WEIGHTS), (b, rg) in enumerate(["", d.regions...]),
        i in eachindex(d.sectors)
        v = u === :investment ? d.inv_r : d.gov_r
        (b == 1 ? sum(view(v, i, :)) : v[i, b - 1]) > 0 || continue
        getfield(dyn, f)(d.sectors[i], rg, t) == 1.0 && continue
        refuse("period $t: $f on $(d.sectors[i])$(b == 1 ? "" : " in $rg") shifts the $u \
            purchase of the good, which demand_shifters = false does not build; build with \
            ModelOptions(demand_shifters = true)")
    end
end

"Period t's weight and multiplier per cell of final user `u`: its blocks normalised apart."
function _final_multipliers(mm, dyn, t, u)
    g, S, Rg = getfield(mm.dsh.final, u), mm.d.sectors, mm.d.regions
    f = FINAL_WEIGHTS[u]
    w, m = zeros(length(g.cell)), ones(length(g.cell))
    rn(b) = b == 0 ? "" : Rg[b]
    for (k, (i, b)) in enumerate(g.cell)
        v = getfield(dyn, f)(S[i], rn(b), t)
        v isa Real && isfinite(v) && v >= 0 || refuse("period $t: the $f of $(S[i])\
            $(b == 0 ? "" : " in $(rn(b))") is $v; give a finite, non-negative weight")
        w[k] = v
    end
    who(gr) = gr.region == 0 ? "the national $u" : "the $u of $(rn(gr.region))"
    for gr in g.groups
        isempty(gr.cells) && continue
        ws = w[gr.cells]
        any(>(0), ws) || refuse("period $t: every $f of $(who(gr)) is zero, which leaves it \
            nothing to buy; give one of its goods a positive weight")
        for o in gr.origin
            any(k -> w[k] > 0, o) && continue
            refuse("period $t: every $f on the origins of $(join(S[first.(g.cell[o])], ", ")) \
                in $(who(gr)) is zero, which leaves their origin nest nothing to buy, and its \
                CES no share to divide by; give one of them a positive weight")
        end
        m[gr.cells] .= _norm_mult(ws, gr.q0)
    end
    return (weight = w, multiplier = m)
end

"Each final user's cell: user, block (\"\" the nation), good, value, share, period t's multiplier."
function final_shares(mm, dyn = nothing, t = 1)
    sh = _dsh(mm)
    df = DataFrame(user = Symbol[], region = String[], good = String[], value = Float64[],
                   share = Float64[], weight = Float64[], multiplier = Float64[])
    t isa Integer && t >= 1 || refuse("final_shares reads period $t; give a period from 1")
    for u in keys(FINAL_WEIGHTS)
        g = getfield(sh.final, u)
        isempty(g.cell) && continue
        x = dyn === nothing || t == 1 ? _final_multipliers(mm, DynOptions(), 1, u) :
            _final_multipliers(mm, dyn, t, u)
        for gr in g.groups, (l, k) in enumerate(gr.cells)
            i, b = g.cell[k]
            push!(df, (u, b == 0 ? "" : mm.d.regions[b], mm.d.sectors[i], gr.q0[l],
                       gr.q0[l] / sum(gr.q0), x.weight[k], x.multiplier[k]))
        end
    end
    df.reference_share = df.share .* df.multiplier
    return df
end

"Period t's taste weight, multiplier and, under les, committed and marginal quantity per cell."
function _demand_multipliers(mm, dyn, t)
    sh, d = _dsh(mm), mm.d
    K, S, Rg = length(sh.cell), d.sectors, d.regions
    w, m = zeros(K), ones(K)
    cf, cs = ones(K), zeros(K)
    gam = [d.gamma0[i, r] for (i, r) in sh.cell]
    # the benchmark's committed autonomous quantities, which the marginal ones are past
    cmt = sh.les && _committed(mm.opts)
    bq = cmt ? [value(mm.m[:AQB][k]) / gross_up(d)[r] for (k, (_, r)) in enumerate(sh.cell)] :
         zeros(K)
    sup = [max(d.cons0[i, r] - d.gamma0[i, r], 0.0) - bq[k] for (k, (i, r)) in enumerate(sh.cell)]
    for (k, (i, r)) in enumerate(sh.cell)
        v = dyn.taste(S[i], Rg[r], t)
        v isa Real && isfinite(v) && v >= 0 || refuse("period $t: the taste weight of $(S[i]) \
            in $(Rg[r]) is $v; give a finite, non-negative weight")
        w[k] = v
        sh.les || continue
        a, b = dyn.committed(S[i], Rg[r], t), dyn.committed_shift(S[i], Rg[r], t)
        all(x -> x isa Real && isfinite(x), (a, b)) || refuse("period $t: the committed factor \
            and shift of $(S[i]) in $(Rg[r]) are $a and $b; give finite numbers")
        cf[k], cs[k] = a, b
        g = d.gamma0[i, r] * a + d.cons0[i, r] * b
        g >= 0 || refuse("period $t: the committed quantity of $(S[i]) in $(Rg[r]) is $g; give \
            a committed factor and shift that leave it non-negative")
        gam[k] = g
        dyn.committed_marginal === :rebased || continue
        g + a * bq[k] <= d.cons0[i, r] || refuse("period $t: the committed quantity of $(S[i]) \
            in $(Rg[r]) is $(g + a * bq[k]), above its benchmark consumption $(d.cons0[i, r]), a \
            negative marginal quantity under committed_marginal = :rebased; set :fixed, or lower \
            the path")
        sup[k] = d.cons0[i, r] - g - a * bq[k]
    end
    for gr in sh.groups
        ks, r = gr.cells, Rg[gr.region]
        ws = w[ks]
        q = sh.les ? sup[ks] : gr.q0
        any(l -> ws[l] > 0 && q[l] > 0, eachindex(ks)) || refuse("period $t: the household of \
            $r has no good with both a positive taste weight and a positive \
            $(sh.les ? "marginal" : "benchmark") quantity, which leaves its \
            $(sh.les ? "discretionary " : "")demand nothing to buy; give one such good a \
            positive weight")
        for o in gr.origin
            any(k -> w[k] > 0, o) && continue
            refuse("period $t: every taste weight on the origins of \
                $(join(S[first.(sh.cell[o])], ", ")) in the household of $r is zero, which \
                leaves their origin nest nothing to buy, and its CES no share to divide by; give \
                one of them a positive weight")
        end
        m[ks] .= _norm_mult(ws, q)
    end
    return (weight = w, multiplier = m, committed = cf, committed_shift = cs, gamma = gam,
            supernumerary = sup)
end

"Each household cell of `mm`: region, good, benchmark value and share; under les the LES terms."
function household_shares(mm)
    sh, d = _dsh(mm), mm.d
    df = DataFrame(region = String[], good = String[], value = Float64[], share = Float64[])
    for g in sh.groups, (l, k) in enumerate(g.cells)
        push!(df, (d.regions[g.region], d.sectors[sh.cell[k][1]], g.q0[l], g.q0[l] / sum(g.q0)))
    end
    if sh.les
        ks = [k for g in sh.groups for k in g.cells]
        df.committed = [d.gamma0[sh.cell[k]...] for k in ks]
        sup = [max(d.cons0[sh.cell[k]...] - d.gamma0[sh.cell[k]...], 0.0) for k in ks]
        _committed(mm.opts) && (sup .-= [value(mm.m[:AQB][k]) / gross_up(d)[sh.cell[k][2]]
                                         for k in ks])
        df.marginal_share = sup ./ [sum(sup[df.region .== r]) for r in df.region]
    end
    return df
end

"`household_shares` with period t's weight, multiplier and share at reference prices, as run."
function demand_multipliers(mm, dyn, t)
    t isa Integer && t >= 1 || refuse("demand_multipliers reads period $t; give a period from 1")
    # period one runs at the benchmark, as no driver is read there
    x = _demand_multipliers(mm, t == 1 ? DynOptions() : dyn, t)
    ks = [k for g in mm.dsh.groups for k in g.cells]
    df = household_shares(mm)
    df.weight, df.multiplier = x.weight[ks], x.multiplier[ks]
    if mm.dsh.les
        df.committed, df.supernumerary = x.gamma[ks], x.supernumerary[ks]
        q = df.supernumerary .* df.multiplier
        df.marginal_share = q ./ [sum(q[df.region .== r]) for r in df.region]
    else
        df.reference_share = df.share .* df.multiplier
    end
    return df
end

"Write period t's taste multipliers and, under les, marginal and committed quantities."
function _set_demand!(mm, dyn, t)
    x, M = _demand_multipliers(mm, dyn, t), mm.m
    for (u, P) in ((:investment, :IWT), (:government, :GWT))
        isempty(getfield(mm.dsh.final, u).cell) && continue
        y = _final_multipliers(mm, dyn, t, u)
        foreach(k -> set_value!(M[P][k], y.multiplier[k]), eachindex(y.multiplier))
    end
    for k in eachindex(x.multiplier)
        set_value!(M[:TST][k], x.multiplier[k])
        mm.dsh.les || continue
        set_value!(M[:SNQ][k], x.supernumerary[k])
        set_value!(M[:GMQ][k], x.gamma[k])
        # the committed factor scales the autonomous bundle as it scales the LES quantity
        _committed(mm.opts) || continue
        (i, r) = mm.dsh.cell[k]
        set_value!(M[:AQW][k], x.committed[k] * _bundle_weights(mm.d, mm.opts, r)[i])
    end
    mm.dsh.les || return x
    w = _basket_weights(mm, x, dyn.les_basket)
    foreach(k -> set_value!(M[:CPW][k], w[k]), eachindex(w))
    return x
end

"LES basket weights: the benchmark's, or scaled by the period's reference bundle over cons0."
function _basket_weights(mm, x, basket)
    sh, d = mm.dsh, mm.d
    th = [d.theta_r[c...] for c in sh.cell]
    basket === :benchmark && return th
    for g in sh.groups
        ks = g.cells
        c0 = [d.cons0[sh.cell[k]...] for k in ks]
        # :rebased with every taste weight equal keeps the benchmark bundle, exactly
        all(==(1), x.multiplier[ks]) && x.supernumerary[ks] == c0 .- x.gamma[ks] && continue
        q = x.supernumerary[ks] .* x.multiplier[ks]
        b = x.gamma[ks] .+ q ./ sum(q) .* (sum(c0) - sum(x.gamma[ks]))
        v = th[ks] .* b ./ c0
        th[ks] .= v ./ sum(v) .* sum(th[ks])
    end
    return th
end

const PREFERENCE_DRIVERS = (:taste, :committed, :committed_shift)

"A run's household preferences per period, hashed; nothing where all are the benchmark's."
function _preference_record(mm, dyn, T)
    mm.dsh === nothing && return nothing
    x0 = _demand_multipliers(mm, DynOptions(), 1)
    xs = [t == 1 ? x0 : _demand_multipliers(mm, dyn, t) for t in 1:T]
    bench(x) = all(==(1), x.multiplier) && x.gamma == x0.gamma &&
               x.supernumerary == x0.supernumerary
    all(bench, xs) && return nothing
    h(v, n) = all(==(n), v) ? nothing : hash(v)
    per = [(preferences = bench(x) ? nothing : hash((x.multiplier, x.gamma, x.supernumerary)),
            taste = h(x.weight, 1), committed = h(x.committed, 1),
            committed_shift = h(x.committed_shift, 0)) for x in xs]
    return (marginal = dyn.committed_marginal, periods = per)
end

"The drivers whose evaluated preferences differ between records a and b over periods 1:n."
function _preference_gap(a, b, n)
    at(r, t) = r === nothing || t > length(r.periods) ? nothing : r.periods[t]
    pick(r, t, f) = (p = at(r, t); p === nothing ? nothing : getfield(p, f))
    ts = [t for t in 1:n if pick(a, t, :preferences) != pick(b, t, :preferences)]
    isempty(ts) && return String[]
    out = [String(f) for f in PREFERENCE_DRIVERS
           if any(t -> pick(a, t, f) != pick(b, t, f), ts)]
    ma, mb = (r === nothing ? :rebased : r.marginal for r in (a, b))
    ma === mb || push!(out, "committed_marginal")
    return isempty(out) ? String.(collect(PREFERENCE_DRIVERS)) : out
end

"The preference record a run's frame carries, nothing on the benchmark's preferences."
_preferences(df) = metadata(df, "preferences", nothing)

"Whether `what` drops its ev columns: refused, or under `ev_mismatch = :drop` taken out."
function _ev_mismatch(gap, what, ev_mismatch)
    ev_mismatch in MC_VALUES.ev_mismatch || refuse("ev_mismatch = $(repr(ev_mismatch)); give \
        :refuse or :drop")
    isempty(gap) && return false
    ev_mismatch === :drop && return true
    refuse("$what: the runs' household preferences differ in $(join(gap, ", ")), so their ev \
        columns weigh different utilities; give both runs the same paths, or set ev_mismatch = \
        :drop to leave ev out")
end

"Each share-shifter cell of `mm`: its buyer, class nest, input, benchmark value and share."
function nest_shares(mm)
    sh, S = _shw(mm), mm.d.sectors
    df = DataFrame(buyer = String[], nest = Symbol[], input = String[], value = Float64[],
                   share = Float64[])
    for g in sh.groups, (l, k) in enumerate(g.cells)
        push!(df, (S[g.buyer], g.nest, S[sh.cell[k][1]], g.z0[l], g.z0[l] / sum(g.z0)))
    end
    return df
end

"`nest_shares` with period t's weight, multiplier and share at reference prices, as run."
function share_multipliers(mm, dyn, t)
    t isa Integer && t >= 1 || refuse("share_multipliers reads period $t; give a period from 1")
    # period one runs at the benchmark, as no driver is read there
    w, m = _share_multipliers(mm, t == 1 ? DynOptions() : dyn, t)
    ks = [k for g in mm.shw.groups for k in g.cells]
    df = nest_shares(mm)
    df.weight, df.multiplier = w[ks], m[ks]
    df.reference_share = df.share .* df.multiplier
    return df
end

"`armington = :cell` production: splice a per-origin CES in through MPSGE's node API."
function cell_production!(M, opts, d, j, S, BG, Y, nest, ks_lab, ks_hm,
                          rg, mfx, eimpj, pdf, dutyf, outs, tval, mcom, pkf, lab, zqf,
                          zrpf, kq, plq, ptaxes, prpf, ktaxes, krp,
                          ESUB_CES, ESUB_LINEAR, SIGMA_E, SIGMA_M, SIGMA_KLE, SIGMA_KLEM,
                          SIGMA_KL, SIGMA_L, SIGMA_HM, SIGMA_GEN, ESUB_ARM, ESUB_ARM_DM;
                          res = nothing)
    Sj = S[j]
    Yj = Y[Sj]
    klems = opts.production == :klems
    esub_int = ne_esub(opts, ESUB_CES, ESUB_LINEAR, Sj)
    # nest name => (parent | missing, elasticity); `nest` routes each good to its class nest.
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:t => (missing, tval), :s => (missing, 0))
    all_i = first.(nest)
    local klnest::Symbol
    if klems
        top = opts.klems_nesting == :nested ? :klem : :kle
        top == :klem && (nests[:klem] = (:s, SIGMA_KLEM[Sj]))
        nests[:kle] = (top == :klem ? :klem : :s, SIGMA_KLE[Sj]); nests[:kl] = (:kle, SIGMA_KL[Sj])
        nests[:en] = (:kle, SIGMA_E[Sj]); nests[:ma] = (top, SIGMA_M[Sj]); nests[:ot] = (top, 0)
        nests[:gen] = (:en, SIGMA_GEN[Sj])
        klnest = :kl
    else
        nests[:va] = (:s, SIGMA_KL[Sj]); klnest = :va
        any(==(:ne), last.(nest)) && (nests[:ne] = (:s, esub_int))
    end
    impnest = "s"
    # input_nests routes the root's goods to :dm where this pairs the import leg
    if mfx !== nothing && eimpj !== nothing && !isempty(all_i)
        if klems && opts.klems_materials == :all
            nests[:mi] = (top, eimpj); nests[:ot] = (:mi, 0)
        else
            nests[:mi] = (:s, eimpj)
            nests[:dm] = (:mi, 0)
            haskey(nests, :ne) && (nests[:ne] = (:dm, esub_int))
        end
        impnest = "mi"
    end
    labnest = klnest
    if opts.skills
        nests[:lab] = (klnest, SIGMA_L[Sj]); labnest = :lab
        nests[:hm] = (:lab, SIGMA_HM[Sj])
    end
    armparent = origin_nests!(nests, d, opts, j, nest, BG, rg(j), ESUB_ARM, ESUB_ARM_DM)
    nps = Any[MPSGE.PreNetput(c, v, "t", tx, 1 - d.ty0[j], MPSGE.Output, Any[])
              for (c, v, tx) in outs]
    for i in all_i
        push!(nps, MPSGE.PreNetput(pdf(i), zqf(i), string(armparent[i]),
                                   dutyf(i), zrpf(i), MPSGE.Input, Any[]))
    end
    mfx === nothing ||
        push!(nps, MPSGE.PreNetput(mcom, mfx, impnest, Tax[], 1, MPSGE.Input, Any[]))
    d.kd0[j] > 0 && push!(nps, MPSGE.PreNetput(pkf(j), kq(j), string(klnest), ktaxes, krp,
                                               MPSGE.Input, Any[]))
    if opts.skills
        for (ks, nm) in ((ks_lab, "lab"), (ks_hm, "hm")), k in ks
            push!(nps, MPSGE.PreNetput(lab(j, k), plq(j, k), nm, ptaxes, prpf(k), MPSGE.Input,
                                       Any[]))
        end
    elseif d.l0[j] > 0
        push!(nps, MPSGE.PreNetput(lab(j, 1), plq(j, 1),
                                   string(labnest), ptaxes, prpf(1), MPSGE.Input, Any[]))
    end
    res === nothing || _place_resource!(nests, nps, res, klnest)
    add_nested!(M, Yj, nests, nps)
end

"Move every input under the root to a Leontief nest set against the resource at its elasticity."
function _top_resource!(nests, nps, res)
    for (k, (p, e)) in collect(nests)
        p === :s && (nests[k] = (:rest, e))
    end
    nests[:rest], nests[:s] = (:s, 0), (missing, res.esub)
    for (k, np) in enumerate(nps)
        np.netput_type === MPSGE.Input && np.nest == "s" &&
            (nps[k] = MPSGE.PreNetput(np.commodity, np.quantity, "rest", np.taxes,
                                      np.reference_price, MPSGE.Input, np.index_vars))
    end
    push!(nps, MPSGE.PreNetput(res.c, res.q, "s", res.taxes, res.refp, MPSGE.Input, Any[]))
    return
end

"Names the stages of one build or run pass forward, one concrete type for every stage."
struct _Carrier
    vals::Dict{Symbol,Any}
end
_Carrier(nt::NamedTuple) = _extend!(_Carrier(Dict{Symbol,Any}()), nt)
Base.getproperty(c::_Carrier, k::Symbol) = getfield(c, :vals)[k]

"A closure behind a type barrier, so that a closure capturing it stays cheap to compile."
struct _Fn <: Function
    f::Function
end
(g::_Fn)(a...; k...) = g.f(a...; k...)
_barrier(@nospecialize x) = x isa Function && !(x isa _Fn) && fieldcount(typeof(x)) > 0 ? _Fn(x) : x

"Add a stage's names to the carrier; a stage may not rebind a name an earlier stage set."
function _extend!(c::_Carrier, @nospecialize(x::NamedTuple))
    v = getfield(c, :vals)
    # by field index, so that nothing specialises on the stage's type
    for i in 1:nfields(x)
        k = fieldname(typeof(x), i)
        haskey(v, k) && error("stage rebinds $k")
        v[k] = _barrier(getfield(x, i))
    end
    return c
end

"The model objects named `syms`, `nothing` for any this build did not declare."
_objs(M, syms::Symbol...) = map(k -> get(MPSGE.object_dict(M), k, nothing), syms)

"`x` on the baseline scale parameter `P` (at key `k`), or `x` itself where none is built."
_bs(x, P) = P === nothing ? x : x * P
_bs(x, P, k) = P === nothing ? x : x * P[k]

const _OPS = JuMP.MOI.Nonlinear.OperatorRegistry()

"`value(f, x)` as JuMP evaluates it, by recursion on one operator registry, not a stack."
function _nl_eval(f::F, x::JuMP.GenericNonlinearExpr) where {F}
    v = _nl_f64(f, x)
    v === nothing || return v
    op, n = x.head, length(x.args)
    JuMP.MOI.Nonlinear._is_registered(_OPS, op, n) || return value(f, x)
    if n == 1 && haskey(_OPS.univariate_operator_to_id, op)
        a = _nl_eval(f, only(x.args))
        return ismissing(a) ? a : JuMP.MOI.Nonlinear.eval_univariate_function(_OPS, op, a)
    end
    haskey(_OPS.multivariate_operator_to_id, op) || return value(f, x)
    args = Real[]
    for c in x.args
        a = _nl_eval(f, c)
        ismissing(a) && return a
        push!(args, a)
    end
    return JuMP.MOI.Nonlinear.eval_multivariate_function(_OPS, op, args)
end
_nl_eval(f, x) = JuMP._evaluate_expr(_OPS, f, x)

# the same operations on Float64 without boxing; nothing sends `x` to the general path
function _nl_f64(f::F, @nospecialize(x))::Union{Float64,Nothing} where {F}
    if !(x isa JuMP.NonlinearExpr)
        x isa Float64 && return x
        if x isa JuMP.AffExpr || x isa JuMP.VariableRef
            v = value(f, x)
            return v isa Float64 ? v : nothing
        end
        return x isa Real ? convert(Float64, x) : nothing
    end
    op, as = x.head, x.args
    n = length(as)
    if n == 1
        haskey(_OPS.univariate_operator_to_id, op) || return nothing
        a = _nl_f64(f, as[1])
        return a === nothing ? nothing : JuMP.MOI.Nonlinear.eval_univariate_function(_OPS, op, a)
    elseif n >= 2 && (op === :+ || op === :*)
        s = op === :+ ? 0.0 : 1.0
        for c in as
            a = _nl_f64(f, c)
            a === nothing && return nothing
            s = op === :+ ? s + a : s * a
        end
        return s
    elseif n == 2 && (op === :- || op === :/ || op === :^)
        a, b = _nl_f64(f, as[1]), _nl_f64(f, as[2])
        (a === nothing || b === nothing) && return nothing
        return op === :- ? a - b : op === :/ ? a / b : JuMP.MOI.Nonlinear._nan_pow(a, b)
    elseif n == 3 && op === :ifelse
        t = as[1]
        (t isa JuMP.GenericNonlinearExpr && length(t.args) == 2 &&
         haskey(_OPS.comparison_operator_to_id, t.head)) || return nothing
        l, r = _nl_f64(f, t.args[1]), _nl_f64(f, t.args[2])
        a, b = _nl_f64(f, as[2]), _nl_f64(f, as[3])
        (l === nothing || r === nothing || a === nothing || b === nothing) && return nothing
        return JuMP.MOI.Nonlinear.eval_comparison_function(_OPS, t.head, l, r) ? a : b
    end
    return nothing
end

"An expression as a postfix program over Float64: `_nl_f64`'s operations in one loop."
struct _Tape
    op::Vector{Int}
    arg::Vector{Int}
    num::Vector{Float64}
    var::Vector{JuMP.VariableRef}
    sym::Vector{Symbol}
    # values computed once and read again: shared by all the programs of one model
    slot::Vector{Float64}
end
const _T_NUM, _T_VAR, _T_AFF, _T_UNI, _T_ADD, _T_MUL = 1, 2, 3, 4, 5, 6
const _T_SUB, _T_DIV, _T_POW, _T_IF, _T_STORE, _T_LOAD = 7, 8, 9, 10, 11, 12

_emit!(t, op, a) = (push!(t.op, op); push!(t.arg, a); true)
_emit_num!(t, v) = (push!(t.num, v); _emit!(t, _T_NUM, length(t.num)))
_emit_var!(t, v) = (push!(t.var, v); _emit!(t, _T_VAR, length(t.var)))
_emit_sym!(t, op, s) = (push!(t.sym, s); _emit!(t, op, length(t.sym)))

"The distinct subexpressions of a model's nest expressions, by structure."
struct _NestTable
    kind::Vector{Int}
    pay::Vector{Int}
    ks::Vector{Int}
    kd::Vector{Int}
    uses::Vector{Int}
    hot::Vector{Bool}
    head::Dict{UInt64,Int}
    next::Vector{Int}
    num::Vector{Float64}
    var::Vector{JuMP.VariableRef}
    sym::Vector{Symbol}
    aff::Vector{JuMP.AffExpr}
    # the indices of the variables the pass writes
    out::Set{Int64}
    # the entry of each expression object already read: a shared total is hashed once
    seen::IdDict{Any,Int}
end
_NestTable(out) = _NestTable(Int[], Int[], [1], Int[], Int[], Bool[], Dict{UInt64,Int}(), Int[],
                             Float64[], JuMP.VariableRef[], Symbol[], JuMP.AffExpr[], out,
                             IdDict{Any,Int}())

"Whether affine expressions `a` and `b` are the same terms in the same order, bit for bit."
function _same_aff(a::JuMP.AffExpr, b::JuMP.AffExpr)
    (isequal(a.constant, b.constant) && length(a.terms) == length(b.terms)) || return false
    for ((u, c), (v, d)) in zip(a.terms, b.terms)
        (u == v && isequal(c, d)) || return false
    end
    return true
end

"Whether entry `c` of `t` is the node `k`, `p` over entries `kids`."
function _same_entry(t::_NestTable, c, k, p, kids, x)
    (t.kind[c] == k && t.ks[c+1] - t.ks[c] == length(kids)) || return false
    if k == _T_AFF
        _same_aff(t.aff[t.pay[c]], x) || return false
    elseif k == _T_NUM
        isequal(t.num[t.pay[c]], x) || return false
    elseif k == _T_VAR
        t.var[t.pay[c]] == x || return false
    elseif k == _T_UNI || k == _T_IF
        t.sym[t.pay[c]] === x || return false
    else
        t.pay[c] == p || return false
    end
    o = t.ks[c] - 1
    for i in eachindex(kids)
        t.kd[o+i] == kids[i] || return false
    end
    return true
end

"The entry of node `k` over entries `kids`, `x` its constant, variable, symbol or terms."
function _entry!(t::_NestTable, k, p, kids, x, h)
    for d in kids
        h = hash(d, h)
    end
    c = get(t.head, h, 0)
    while c != 0 && !_same_entry(t, c, k, p, kids, x)
        c = t.next[c]
    end
    c == 0 || return c
    if k == _T_AFF
        push!(t.aff, x)
        p = length(t.aff)
    elseif k == _T_NUM
        push!(t.num, x)
        p = length(t.num)
    elseif k == _T_VAR
        push!(t.var, x)
        p = length(t.var)
    elseif k == _T_UNI || k == _T_IF
        push!(t.sym, x)
        p = length(t.sym)
    end
    hot = k == _T_VAR ? JuMP.index(x).value in t.out :
          k == _T_AFF ? any(v -> JuMP.index(v).value in t.out, keys(x.terms)) : false
    for d in kids
        t.uses[d] += 1
        hot |= t.hot[d]
    end
    push!(t.kind, k); push!(t.pay, p); push!(t.uses, 0); push!(t.hot, hot)
    append!(t.kd, kids); push!(t.ks, length(t.kd) + 1)
    push!(t.next, get(t.head, h, 0))
    t.head[h] = length(t.kind)
    return length(t.kind)
end

const _NO_KIDS = Int[]

"The entry of `x` in `t`, as `_nl_f64` evaluates it; 0 where `_nl_f64` would not."
function _entry!(t::_NestTable, @nospecialize(x))::Int
    if !(x isa JuMP.NonlinearExpr)
        x isa JuMP.VariableRef &&
            return _entry!(t, _T_VAR, 0, _NO_KIDS, x, hash(x.index.value, hash(2)))
        if x isa JuMP.AffExpr
            c = get(t.seen, x, -1)
            c >= 0 && return c
            h = hash(x.constant, hash(3))
            for (v, c) in x.terms
                h = hash(c, hash(v.index.value, h))
            end
            return t.seen[x] = _entry!(t, _T_AFF, 0, _NO_KIDS, x, h)
        end
        x isa Real || return 0
        v = convert(Float64, x)
        return _entry!(t, _T_NUM, 0, _NO_KIDS, v, hash(v, hash(1)))
    end
    c = get(t.seen, x, -1)
    return c >= 0 ? c : (t.seen[x] = _entry_nl!(t, x))
end
function _entry_nl!(t::_NestTable, x::JuMP.NonlinearExpr)::Int
    op, as = x.head, x.args
    n = length(as)
    kids = Int[]
    if n == 3 && op === :ifelse
        c = as[1]
        (c isa JuMP.GenericNonlinearExpr && length(c.args) == 2 &&
         haskey(_OPS.comparison_operator_to_id, c.head)) || return 0
        for y in (c.args[1], c.args[2], as[2], as[3])
            d = _entry!(t, y)
            d == 0 && return 0
            push!(kids, d)
        end
        s::Symbol = c.head
        return _entry!(t, _T_IF, 0, kids, s, hash(s, hash(_T_IF)))
    end
    k, p = 0, 0
    if n == 1
        haskey(_OPS.univariate_operator_to_id, op) || return 0
        k = _T_UNI
    elseif n >= 2 && (op === :+ || op === :*)
        k, p = op === :+ ? _T_ADD : _T_MUL, n
    elseif n == 2 && (op === :- || op === :/ || op === :^)
        k = op === :- ? _T_SUB : op === :/ ? _T_DIV : _T_POW
    else
        return 0
    end
    for y in as
        d = _entry!(t, y)
        d == 0 && return 0
        push!(kids, d)
    end
    return _entry!(t, k, p, kids, op, hash(op, hash(p, hash(k))))
end

"Append to `g` the program of entry `c`: a value already kept is read, one used again is kept."
function _emit_entry!(g::_Tape, t::_NestTable, at, c)
    at[c] == 0 || return _emit!(g, _T_LOAD, at[c])
    k = t.kind[c]
    if k == _T_NUM
        return _emit_num!(g, t.num[t.pay[c]])
    elseif k == _T_VAR
        return _emit_var!(g, t.var[t.pay[c]])
    elseif k == _T_AFF
        # JuMP's sum: the constant, then each term's coefficient times its value
        x = t.aff[t.pay[c]]
        _emit_num!(g, x.constant)
        for (v, a) in x.terms
            _emit_var!(g, v)
            push!(g.num, a)
            _emit!(g, _T_AFF, length(g.num))
        end
    else
        for i in t.ks[c]:(t.ks[c+1]-1)
            _emit_entry!(g, t, at, t.kd[i])
        end
        k == _T_UNI || k == _T_IF ? _emit_sym!(g, k, t.sym[t.pay[c]]) : _emit!(g, k, t.pay[c])
    end
    # a value under a variable the pass writes is read afresh at each use
    if t.uses[c] > 1 && !t.hot[c]
        push!(g.slot, 0.0)
        at[c] = length(g.slot)
        _emit!(g, _T_STORE, at[c])
    end
    return true
end

"Run program `t` reading variables by `f` on stack `st`; nothing where a read is no number."
function _run(t::_Tape, f::F, st::Vector{Float64})::Union{Float64,Nothing} where {F}
    resize!(st, 0)
    op, arg, num, var, sym, slot = t.op, t.arg, t.num, t.var, t.sym, t.slot
    for k in 1:length(op)
        o, a = op[k], arg[k]
        if o == _T_NUM
            push!(st, num[a])
        elseif o == _T_VAR
            v = f(var[a])
            v isa Float64 || return nothing
            push!(st, v)
        elseif o == _T_LOAD
            push!(st, slot[a])
        elseif o == _T_STORE
            slot[a] = st[end]
        elseif o == _T_AFF
            b = pop!(st)
            st[end] = st[end] + num[a] * b
        elseif o == _T_UNI
            st[end] = JuMP.MOI.Nonlinear.eval_univariate_function(_OPS, sym[a], st[end])
        elseif o == _T_ADD || o == _T_MUL
            m = length(st) - a
            s = o == _T_ADD ? 0.0 : 1.0
            for i in (m + 1):length(st)
                s = o == _T_ADD ? s + st[i] : s * st[i]
            end
            resize!(st, m)
            push!(st, s)
        elseif o == _T_IF
            b = pop!(st)
            y = pop!(st)
            r = pop!(st)
            st[end] = JuMP.MOI.Nonlinear.eval_comparison_function(_OPS, sym[a], st[end], r) ?
                      y : b
        else
            b = pop!(st)
            x = st[end]
            st[end] = o == _T_SUB ? x - b : o == _T_DIV ? x / b :
                      JuMP.MOI.Nonlinear._nan_pow(x, b)
        end
    end
    return st[1]
end

# concrete, so that a backend is matched by `===` and not by subtyping
const _PathOpt = PATHSolver.Optimizer{Float64}

"PATH's solution vector, which JuMP's `value` reads after its checks; nothing for other backends."
function _solx(jm)
    o = JuMP.backend(jm)
    typeof(o) === _PathOpt || return nothing
    s = get(o.ext, :solution, nothing)
    return typeof(s) === PATHSolver.Solution ? s.x : nothing
end

"`value(v)` on one solution vector, for a pass over many values between two solves."
struct _Primal <: Function
    x::Vector{Float64}
end
(p::_Primal)(v::JuMP.VariableRef) = p.x[v.index.value]

"The reader of `jm`'s solved values until its next solve."
_reader(jm) = (x = _solx(jm); x === nothing ? _resval : _Primal(x))

function _resval(v::JuMP.VariableRef)
    x = _solx(v.model)
    return x === nothing ? value(v; result = 1) : x[v.index.value]
end
_resval(v) = value(v; result = 1)

"`value(x)`, a nonlinear expression evaluated by `_nl_eval`; `f` reads the variables."
_value(x) = _value(_resval, x)
_value(f, x) = x isa JuMP.GenericNonlinearExpr ? _nl_eval(f, x) :
               x isa JuMP.VariableRef ? f(x) : x isa JuMP.AffExpr ? value(f, x) : value(x)

"The sum from zero of the values of expressions `es`, read by `f`."
function _sumval(f, es)
    q = 0.0
    for e in es
        q += _value(f, e)
    end
    return q
end

"`value(X)` of a model object read by `f`; a parameter is its own stored value."
_val(f, X::MPSGE.ScalarParameter) = value(X)
_val(f, X::MPSGE.MPSGEScalarVariable) = f(MPSGE.get_variable(X))
_val(f, x) = _value(f, x)
_val(x) = _val(_resval, x)

"`start_value` read straight from PATH's table of starts, which `set_start_value` writes."
struct _Starts <: Function
    d::Dict{JuMP.MOI.VariableIndex,Float64}
    # the table by variable index, for a pass that reads it many times
    v::Vector{Float64}
    has::Vector{Bool}
end
function _Starts(d::Dict{JuMP.MOI.VariableIndex,Float64})
    n = maximum((k.value for k in keys(d)); init = 0)
    s = _Starts(d, zeros(n), fill(false, n))
    for (k, x) in d
        s.v[k.value] = x
        s.has[k.value] = true
    end
    return s
end
function (s::_Starts)(x::JuMP.VariableRef)
    i = JuMP.index(x).value
    return 1 <= i <= length(s.has) && s.has[i] ? s.v[i] : nothing
end

"MPSGE's `quantity(N)`, each total built once in `qm` and shared by the expressions reading it."
_nest_qty(qm, N::MPSGE.Netput) = get!(() -> MPSGE.quantity(N), qm, N)
_nest_qty(qm, N::MPSGE.Node) =
    get!(() -> sum(_nest_qty(qm, c) for c in MPSGE.children(N); init = 0), qm, N)

"MPSGE's `base_quantity(N)` and `unit_cost_function(N; depth = 1)`, by the same operations."
function _nest_exprs(qm, N::MPSGE.Node)
    q, s, ks, σ = _nest_qty(qm, N), MPSGE.netput_sign(N), MPSGE.children(N), MPSGE.elasticity(N)
    ucf(c) = MPSGE.unit_cost_function(c; depth = 0)
    # @expression's flatten! never enters a weight's quotient: the shared totals stay whole
    w(c) = _nest_qty(qm, c) / _nest_qty(qm, N)
    cd() = prod(ucf(c)^w(c) for c in ks; init = 1)
    ces() = isempty(ks) ? 0 : sum(w(c) * ucf(c)^(1 + s * σ) for c in ks)^(1 / (1 + s * σ))
    σ isa Real && return q, σ * s == -1 ? cd() : ces()
    return q, @expression(MPSGE.jump_model(MPSGE.model(N)), ifelse(σ * s == -1, cd(), ces()))
end

"A model's nests in the order the starts pass visits them, their expressions and programs."
struct _NestProgs
    nests::Vector{MPSGE.Node}
    q::Vector{Any}
    e::Vector{Any}
    tq::Vector{Union{_Tape,Nothing}}
    te::Vector{Union{_Tape,Nothing}}
end

_nests!(acc, ::MPSGE.Netput) = acc
function _nests!(acc, N::MPSGE.Node)
    foreach(c -> _nests!(acc, c), N.children)
    push!(acc, N)
    return acc
end

"The programs of `M`'s nest totals and costs, shared subexpressions computed once."
function _nest_progs(M)
    nests = MPSGE.Node[]
    for S in MPSGE.production_sectors(M)
        P = MPSGE.production(S)
        _nests!(nests, P.input)
        _nests!(nests, P.output)
    end
    out = Set{Int64}(JuMP.index(v).value for N in nests
                     for v in (N.quantity_virtual, N.cost_function_virtual) if v !== nothing)
    t = _NestTable(out)
    qm = IdDict{Any,Any}()
    qe = [_nest_exprs(qm, N) for N in nests]
    q, e = Any[first(x) for x in qe], Any[last(x) for x in qe]
    root(x) = (c = _entry!(t, x); c == 0 || (t.uses[c] += 1); c)
    cq = [N.quantity_virtual === nothing ? 0 : root(q[i]) for (i, N) in enumerate(nests)]
    ce = [root(e[i]) for i in eachindex(nests)]
    # written in the pass's order, so that a kept value is computed before it is read
    num, var, sym, slot = Float64[], JuMP.VariableRef[], Symbol[], Float64[]
    at = zeros(Int, length(t.kind))
    prog(c) = c == 0 ? nothing : (g = _Tape(Int[], Int[], num, var, sym, slot);
                                  _emit_entry!(g, t, at, c); g)
    tq, te = Union{_Tape,Nothing}[], Union{_Tape,Nothing}[]
    for i in eachindex(nests)
        push!(tq, prog(cq[i]))
        push!(te, prog(ce[i]))
    end
    return _NestProgs(nests, q, e, tq, te)
end

"`x` read by `f` as `_cost_starts!` reads it, by its program `t` where it has one."
function _start_eval(t, x, f::F, st) where {F}
    v = t === nothing ? nothing : _run(t, f, st)
    v === nothing || return v
    return x isa JuMP.GenericNonlinearExpr ? _nl_eval(f, x) : value(f, x)
end

"`set_start_value(x, v)`, written straight into PATH's table where `f` reads it."
function _set_start!(f::_Starts, x::JuMP.VariableRef, v::Float64)
    x.model.is_model_dirty = true
    f.d[x.index] = v
    i = x.index.value
    if i > length(f.v)
        n = length(f.v)
        resize!(f.v, i); resize!(f.has, i)
        f.has[(n+1):i] .= false
    end
    f.v[i], f.has[i] = v, true
    return
end
_set_start!(f, x, v) = set_start_value(x, v)

"The start reader for `jm`: PATH's table where it holds one, else `start_value`."
function _start_reader(jm)
    o = JuMP.backend(jm)
    o isa PATHSolver.Optimizer || return start_value
    d = get(o.ext, :variable_primal_start, nothing)
    return d isa Dict{JuMP.MOI.VariableIndex,Float64} ? _Starts(d) : start_value
end

"`MPSGE.update_internal_start_values!`: start each nest's total and cost from its children's."
function _cost_starts!(M::MPSGEModel)
    jm = jump_model(M)
    f = _start_reader(jm)
    p = get!(() -> _nest_progs(M), jm.ext, :_nest_programs)::_NestProgs
    st = Float64[]
    # a program that stops leaves its kept values unwritten: the rest read the expressions
    ok = true
    for i in eachindex(p.nests)
        N = p.nests[i]
        for (x, ex, t) in ((N.quantity_virtual, p.q[i], p.tq[i]),
                           (N.cost_function_virtual, p.e[i], p.te[i]))
            x === nothing && continue
            v = ok && t !== nothing ? _run(t, f, st) : nothing
            ok &= t === nothing || v !== nothing
            _set_start!(f, x, v === nothing ? _start_eval(nothing, ex, f, st) : v)
        end
    end
    return
end

function build_model(d::MacroData, opts::ModelOptions = ModelOptions())
    opts = resolve_options(d, opts)
    _check_units(d)
    bld = _Carrier((; opts, cfg = resolved(d, opts)))
    _extend!(bld, _spec_capital(d, bld))
    _extend!(bld, _spec_labour(d, bld))
    _extend!(bld, _spec_fiscal(d, bld))
    _extend!(bld, _spec_wage(d, bld))
    _extend!(bld, _spec_income(d, bld))
    _extend!(bld, _spec_sets(bld))
    _extend!(bld, _spec_floor(bld))
    _check_fiscal_base(bld)
    _extend!(bld, _spec_production(bld))
    _check_origin_substitution(d, opts)
    _extend!(bld, _spec_armington(bld))
    _extend!(bld, _spec_carbon(bld))
    _extend!(bld, _spec_public(bld))
    _extend!(bld, _spec_imports(bld))
    _extend!(bld, _spec_levy(bld))
    _extend!(bld, _spec_public_scope(bld))
    _extend!(bld, _spec_exports(bld))
    _extend!(bld, _spec_external(bld))
    _extend!(bld, _spec_household(bld))

    M = MPSGEModel()
    _declare_budgets!(M, bld)
    _extend!(bld, _declare_rates!(M, bld))
    _extend!(bld, _declare_activities!(M, bld))
    _extend!(bld, _declare_agents!(M, bld))
    _declare_auxiliaries!(M, bld)
    _extend!(bld, _declare_household!(M, bld))
    _extend!(bld, _tax_terms(M, bld))
    _extend!(bld, _free_terms(M, bld))
    _extend!(bld, _declare_duties!(M, bld))
    _extend!(bld, _declare_border!(M, bld))

    _extend!(bld, _produce_origins!(M, bld))
    _produce_sectors!(M, bld)
    _produce_factor_cet!(M, bld)
    _extend!(bld, _produce_exports!(M, bld))
    _produce_consumption!(M, bld)
    _extend!(bld, _produce_public!(M, bld))

    _extend!(bld, _incomes(M, bld))
    _demand_households!(M, bld)
    _demand_public!(M, bld)
    _demand_row!(M, bld)

    _constrain_wages!(M, bld)
    _extend!(bld, _constrain_fsav!(M, bld))
    _constrain_ownership!(M, bld)
    _constrain_capital!(M, bld)
    _extend!(bld, _net_lending(M, bld))
    _constrain_ets!(M, bld)
    _constrain_refund!(M, bld)
    _constrain_capacity!(M, bld)
    _constrain_fiscal!(M, bld)
    _extend!(bld, _constrain_household!(M, bld))
    _constrain_investment!(M, bld)
    _constrain_anchor!(M, bld)
    _constrain_deficit!(M, bld)

    PFX = M[:PFX]
    (; d, U0, cet, cetix, dest, htix, cellix, cellprod, shw, dsh, lab_cet, lcix, arm_r, nl) = bld
    fix(PFX, 1; update_internal_start_values = !(start_value(MPSGE.get_variable(PFX)) ≈ 1))
    mm = MacroModel(M, d, opts, deepcopy(opts.labour),
                    [p => p.value for p in parameters(M)], arm_r,
                    cet ? (ix = cetix, dest = dest) : nothing,
                    opts.les ? htix : Dict{Tuple{Int,Int},Int}(),
                    cellprod ? cellix : Dict{Tuple{Int,Int},Int}(), shw, dsh,
                    lab_cet ? lcix : Dict{Tuple{Int,Int},Int}(), U0, nl, bld.hh)
    _constrain_segments!(mm, bld)
    jm = jump_model(M)
    _keep_path!(jm)
    jm.ext[:_build_starts] = start_value.(all_variables(jm))
    jm.ext[:_run_touched] = false
    return mm
end

"Mark `mm` as written by a run, so that it runs as a fresh build again only once reset."
_touch!(mm::MacroModel) = (jump_model(mm.m).ext[:_run_touched] = true; mm)

"Whether a run has written to `mm` since it was built or last reset."
_touched(mm::MacroModel) = get(jump_model(mm.m).ext, :_run_touched, false)::Bool

"Restore what `run_dynamics` mutates, so a run starts as on a fresh build; options need one."
function reset_model!(mm::MacroModel)
    for (p, v) in mm.base_params
        set_value!(p, v)
    end
    fx = MPSGE.get_variable(mm.m[:PFX])
    fix(mm.m[:PFX], 1; update_internal_start_values = !(start_value(fx) ≈ 1))
    b, l = mm.base_labour, mm.opts.labour
    l.alpha, l.beta, l.gamma, l.sigma, l.floor_lag =
        b.alpha, b.beta, b.gamma, b.sigma, b.floor_lag
    jm = jump_model(mm.m)
    x0 = get(jm.ext, :_build_starts, nothing)
    x0 === nothing || foreach(set_start_value, all_variables(jm), x0)
    # rows built and run on or solved: the next solve starts the consumers as the first one does
    haskey(JuMP.object_dictionary(jm), :z_p) && !(jm.optimize_hook isa _FirstSolve) &&
        (_touched(mm) || termination_status(jm) != JuMP.OPTIMIZE_NOT_CALLED) &&
        (jm.optimize_hook = _FirstSolve(mm.m, jm.optimize_hook))
    jm.ext[:_run_touched] = false
    return mm
end

"Whether `mm` runs as a fresh build: no run since it was built or reset, and never solved since."
function _runs_fresh(mm::MacroModel)
    jm = jump_model(mm.m)
    return !_touched(mm) &&
           (termination_status(jm) == JuMP.OPTIMIZE_NOT_CALLED || jm.optimize_hook isa _FirstSolve)
end

"Set elasticity `sym` to the scalar `val` over its whole index set, or to a per-sector vector."
function set_elasticity!(mm::MacroModel, sym::Symbol, val::AbstractVector)
    sym === :SIGMA_RES && return _set_res_esub!(mm, nothing; vec = val)
    e = _elast_entry(sym)
    (e === nothing || e[3] ∉ (:sector, :import)) && refuse("$sym is not sector-indexed")
    v = expand_param(val, length(mm.d.sectors))
    js = _elast_sectors(mm, e)
    off = [s for (j, s) in enumerate(mm.d.sectors) if !iszero(v[j]) && j ∉ js]
    isempty(off) || refuse("$sym is set on $(join(first(off, 3), ", ")), which pair no import \
        leg; give them a positive esub_imp at build")
    _warn_inert_elasticity(mm, sym)
    for j in js
        set_value!(mm.m[sym][mm.d.sectors[j]], v[j])
    end
    return mm
end
function set_elasticity!(mm::MacroModel, sym::Symbol, val::Real)
    sym === :ESUB_X && mm.opts.export_agents === :region && (sym = :ESUB_XW)
    sym === :ESUB_CAP_CET && mm.opts.capital_market != :cet &&
        @warn "ESUB_CAP_CET drives the capital transformation, which capital_market = \
            $(mm.opts.capital_market) does not build" maxlog = 1
    sym === :ESUB_ARM_DM && mm.opts.armington_nesting === :flat &&
        @warn "ESUB_ARM_DM sets the domestic-import level of a two-level origin nest, and \
            armington_nesting = :flat builds a single level at ESUB_ARM" maxlog = 1
    sym === :SIGMA_RES && return _set_res_esub!(mm, (j, rs) -> Float64(val))
    _warn_inert_elasticity(mm, sym)
    e = _elast_entry(sym)
    if e === nothing
        set_value!(mm.m[sym], val)
    elseif e[3] === :good_region
        for g in base_goods(mm.d), r in mm.d.regions
            set_value!(mm.m[sym][g, r], val)
        end
    elseif e[3] === :region
        for r in mm.d.regions
            set_value!(mm.m[sym][r], val)
        end
    else
        for j in _elast_sectors(mm, e)
            set_value!(mm.m[sym][mm.d.sectors[j]], val)
        end
    end
    return mm
end

"Scale the base values of elasticity `sym` by `f`, preserving heterogeneity."
function scale_elasticity!(mm::MacroModel, sym::Symbol, f::Real)
    sym === :ESUB_X && mm.opts.export_agents === :region && (sym = :ESUB_XW)
    sym === :ESUB_ARM_DM && mm.opts.armington_nesting === :flat &&
        @warn "ESUB_ARM_DM sets the domestic-import level of a two-level origin nest, and \
            armington_nesting = :flat builds a single level at ESUB_ARM" maxlog = 1
    sym === :SIGMA_RES && return _set_res_esub!(mm, (j, rs) -> _res_base(mm, j) * f)
    _warn_inert_elasticity(mm, sym)
    e = _elast_entry(sym)
    e === nothing && refuse("$sym has no indexed base; use set_elasticity!")
    d = mm.d
    if e[3] === :good_region
        G = base_goods(d)
        v = expand_arm(getfield(mm.opts, e[2]), G, d.base_of, length(d.regions))
        for (gi, g) in enumerate(G), (ri, r) in enumerate(d.regions)
            set_value!(mm.m[sym][g, r], v[gi, ri] * f)
        end
    elseif e[3] === :region
        v = _region_vec(getfield(mm.opts, e[2]), length(d.regions))
        for (ri, r) in enumerate(d.regions)
            set_value!(mm.m[sym][r], v[ri] * f)
        end
    else
        v = expand_param(getfield(mm.opts, e[2]), length(d.sectors))
        for j in _elast_sectors(mm, e)
            set_value!(mm.m[sym][d.sectors[j]], v[j] * f)
        end
    end
    return mm
end

"Override the wage-setting closure on a built model; `ur0` and `deflator` need a fresh build."
function set_labour!(mm::MacroModel, lc::LabourClosure)
    check_labour(lc)
    lc.ur0 == mm.opts.labour.ur0 ||
        refuse("ur0 is structural; rebuild to change it")
    lc.deflator == mm.opts.labour.deflator ||
        refuse("deflator is structural; rebuild to change it")
    lc.labour_axis == mm.opts.labour.labour_axis ||
        refuse("labour_axis is structural; rebuild to change it")
    lc.wedge == mm.opts.labour.wedge ||
        refuse("wedge is structural; rebuild to change it")
    _check_clearing(mm.d, mm.opts, lc) == wage_clears(mm.d, mm.opts) ||
        refuse("the cells where beta = Inf clears the wage at ur0 are structural; rebuild to \
            change them")
    _check_floor_lag(mm.d, mm.opts, lc)
    d, R = mm.d, length(mm.d.regions)
    SK = d.skills
    lax = labour_axis(mm.opts)
    by_skill = mm.opts.labour_slack == :by_skill
    labm(f, name) = _lab_field(f, lax, R, length(SK), by_skill, name)
    bm = labm(lc.beta, "labour beta")
    sm = labm(lc.sigma, "labour sigma")
    labm(lc.alpha, "labour alpha")
    labm(lc.gamma, "labour gamma")
    l = mm.opts.labour
    l.alpha, l.beta, l.gamma, l.sigma, l.floor_lag =
        lc.alpha, lc.beta, lc.gamma, lc.sigma, lc.floor_lag
    ri(rr) = findfirst(==(rr), d.regions)
    brg = mm.opts.behavioural_regions === nothing ? d.regions :
          [r for r in d.regions if r in mm.opts.behavioural_regions]
    for r in brg
        if by_skill
            for k in eachindex(SK)
                set_value!(mm.m[:SIGMA][r, SK[k]], sm[ri(r), k])
                set_value!(mm.m[:BETA][r, SK[k]], _finite_beta(bm[ri(r), k]))
            end
        else
            set_value!(mm.m[:SIGMA][r], sm[ri(r), 1])
            set_value!(mm.m[:BETA][r], _finite_beta(bm[ri(r), 1]))
        end
    end
    return mm
end
