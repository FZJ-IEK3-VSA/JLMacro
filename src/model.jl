# MPSGE within-period equilibrium.

using MPSGE, JuMP

# MPSGE hashes a commodity by its model's address, which orders its sums afresh in every build
Base.hash(c::MPSGE.ScalarCommodity, h::UInt) = hash(c.name, hash(:ScalarCommodity, h))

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
    # (sector, tier) -> PLJ index from build_model; empty unless labour_mobility = :cet
    lcj::Dict{Tuple{Int,Int},Int}
    u0::Matrix{Float64}          # benchmark unemployment rate, per (region, skill)
    nl::Vector{Any}              # net-lending row per region; nothing unless regional public agents
    hh::Any                      # closure expressions and calibration; nothing unless built
end

"`mm.ht` as `(good, region) => activity` pairs in activity order."
_ht_pairs(mm) = sort!(collect(mm.ht); by = last)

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
            mfx, taxes, refp, ESUB_ARM, ESUB_ARM_DM, two_level, sfx = "") =
    cell_final!(M, d, BG, act, pout, out, esub, [(dem, rb, sfx)], pdf, (i, _) -> dutyf(i),
                PFX, mfx, taxes, refp, ESUB_ARM, ESUB_ARM_DM, two_level, false)

"Multi-block form: a splice per `(dem, rb, sfx)` block, each good wrapped under `wrap`."
function cell_final!(M, d, BG, act, pout, out, esub, blocks::AbstractVector{<:Tuple}, pdf,
                     dutyf, PFX, mfx, taxes, refp, ESUB_ARM, ESUB_ARM_DM, two_level, wrap)
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:t => (missing, 0),
                                                          :s => (missing, esub))
    nps = Any[MPSGE.PreNetput(pout, out, "t", taxes, refp, MPSGE.Output, Any[])]
    for (dem, rb, sfx) in blocks
        orig = [i for i in eachindex(dem) if dem[i] > 0]
        ap = arm_nests!(nests, d, orig, _ -> :s, BG, rb, ESUB_ARM, ESUB_ARM_DM, two_level,
                        nothing, sfx, wrap)
        for i in orig
            push!(nps, MPSGE.PreNetput(pdf(i), dem[i], string(ap[i]), dutyf(i, rb), 1,
                                       MPSGE.Input, Any[]))
        end
    end
    mfx === nothing ||
        push!(nps, MPSGE.PreNetput(PFX, mfx, "s", Tax[], 1, MPSGE.Input, Any[]))
    add_nested!(M, act, nests, nps)
end

"National activity under `:value`: Cobb-Douglas over per-region blocks of the netted cells `q`."
function national_final!(M, d, BG, act, pout, out, taxes, refp, esub, q, mfx, alpha, pdf,
                         dutyf, PFX, ESUB_ARM, ESUB_ARM_DM, two_level, cell)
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
            push!(nps, MPSGE.PreNetput(pdf(i), q[i, r] * alpha(rb), string(ap[i]),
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

"`armington = :cell` production: splice a per-origin CES in through MPSGE's node API."
function cell_production!(M, opts, d, j, S, BG, Y, all_i, ints_e, ints_g, ints_m, ints_o,
                          ess, ness, ks_lab, ks_hm,
                          rg, mfx, eimpj, pdf, dutyf, outs, tval, mcom, pkf, lab, zqf,
                          zrpf, kq, plq, ptaxes, prpf, ktaxes, krp,
                          ESUB_CES, ESUB_LINEAR, SIGMA_E, SIGMA_M, SIGMA_KLE, SIGMA_KLEM,
                          SIGMA_KL, SIGMA_L, SIGMA_HM, SIGMA_GEN, ESUB_ARM, ESUB_ARM_DM)
    Sj = S[j]
    Yj = Y[Sj]
    klems = opts.production == :klems
    esub_int = ne_esub(opts, ESUB_CES, ESUB_LINEAR, Sj)
    # nest name => (parent | missing, elasticity); intparent routes each good to its class nest.
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:t => (missing, tval), :s => (missing, 0))
    intparent = Dict{Int,Symbol}()
    local klnest::Symbol
    if klems
        top = opts.klems_nesting == :nested ? :klem : :kle
        top == :klem && (nests[:klem] = (:s, SIGMA_KLEM[Sj]))
        nests[:kle] = (top == :klem ? :klem : :s, SIGMA_KLE[Sj]); nests[:kl] = (:kle, SIGMA_KL[Sj])
        nests[:en] = (:kle, SIGMA_E[Sj]); nests[:ma] = (top, SIGMA_M[Sj]); nests[:ot] = (top, 0)
        nests[:gen] = (:en, SIGMA_GEN[Sj])
        klnest = :kl
        for i in ints_e; intparent[i] = :en; end
        for i in ints_g; intparent[i] = :gen; end
        for i in ints_m; intparent[i] = :ma; end
        for i in ints_o; intparent[i] = opts.klems_materials == :all ? :ot : :s; end
    else
        nests[:va] = (:s, SIGMA_KL[Sj]); klnest = :va
        top = opts.production == :leontief ? all_i :
              opts.production == :leontief_adapted ? ess : Int[]
        sub = opts.production in (:ces, :linear) ? all_i :
              opts.production == :leontief_adapted ? ness : Int[]
        isempty(sub) || (nests[:ne] = (:s, esub_int))
        for i in top; intparent[i] = :s; end
        for i in sub; intparent[i] = :ne; end
    end
    impnest = "s"
    if mfx !== nothing && eimpj !== nothing && !isempty(all_i)
        if klems && opts.klems_materials == :all
            nests[:mi] = (top, eimpj); nests[:ot] = (:mi, 0)
        else
            nests[:mi] = (:s, eimpj)
            nests[:dm] = (:mi, 0)
            for i in all_i
                intparent[i] === :s && (intparent[i] = :dm)
            end
            haskey(nests, :ne) && (nests[:ne] = (:dm, esub_int))
        end
        impnest = "mi"
    end
    labnest = klnest
    if opts.skills
        nests[:lab] = (klnest, SIGMA_L[Sj]); labnest = :lab
        nests[:hm] = (:lab, SIGMA_HM[Sj])
    end
    # a sector routed here for esub_imp alone must not gain origin nests
    armparent = opts.armington == :cell && :intermediate in arm_scope(opts) ?
        arm_nests!(nests, d, all_i, i -> intparent[i], BG, rg(j), ESUB_ARM,
                   ESUB_ARM_DM, opts.armington_nesting == :two_level,
                   opts.armington_parent === :value ? i -> d.Z0[i, j] : nothing) :
        Dict(i => intparent[i] for i in all_i)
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
    add_nested!(M, Yj, nests, nps)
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

const _OPS = JuMP.MOI.Nonlinear.OperatorRegistry()

"`value(f, x)` as JuMP evaluates it, by recursion on one operator registry, not a stack."
function _nl_eval(f, x::JuMP.GenericNonlinearExpr)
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
_resval(v) = value(v; result = 1)

"`value(x)`, a nonlinear expression evaluated by `_nl_eval`."
_value(x) = x isa JuMP.GenericNonlinearExpr ? _nl_eval(_resval, x) : value(x)

"`MPSGE.update_internal_start_values!`: start each nest's total and cost from its children's."
_cost_starts!(::MPSGE.Netput) = nothing
function _cost_starts!(N::MPSGE.Node)
    foreach(_cost_starts!, N.children)
    if hasproperty(N, :quantity_virtual) && N.quantity_virtual !== nothing
        q = MPSGE.base_quantity(N)
        qv = q isa JuMP.GenericNonlinearExpr ? _nl_eval(start_value, q) : value(start_value, q)
        set_start_value(N.quantity_virtual, qv)
    end
    e = MPSGE.unit_cost_function(N; depth = 1)
    v = e isa JuMP.GenericNonlinearExpr ? _nl_eval(start_value, e) : value(start_value, e)
    set_start_value(N.cost_function_virtual, v)
    return
end
function _cost_starts!(M::MPSGEModel)
    for S in MPSGE.production_sectors(M)
        P = MPSGE.production(S)
        _cost_starts!(P.input)
        _cost_starts!(P.output)
    end
    return
end

function build_model(d::MacroData, opts::ModelOptions = ModelOptions())
    opts = resolve_options(d, opts)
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
    _constrain_capacity!(M, bld)
    _constrain_fiscal!(M, bld)
    _extend!(bld, _constrain_household!(M, bld))
    _constrain_investment!(M, bld)
    _constrain_anchor!(M, bld)
    _constrain_deficit!(M, bld)

    PFX = M[:PFX]
    (; d, U0, cet, cetix, dest, htix, cellix, lab_cet, lcix, arm_r, nl) = bld
    fix(PFX, 1; update_internal_start_values = !(start_value(MPSGE.get_variable(PFX)) ≈ 1))
    return MacroModel(M, d, opts, deepcopy(opts.labour),
                      [p => p.value for p in parameters(M)], arm_r,
                      cet ? (ix = cetix, dest = dest) : nothing,
                      opts.les ? htix : Dict{Tuple{Int,Int},Int}(), cellix,
                      lab_cet ? lcix : Dict{Tuple{Int,Int},Int}(), U0, nl, bld.hh)
end

"Restore the parameters `run_dynamics` mutates; structural options need a fresh build."
function reset_model!(mm::MacroModel)
    for (p, v) in mm.base_params
        set_value!(p, v)
    end
    fx = MPSGE.get_variable(mm.m[:PFX])
    fix(mm.m[:PFX], 1; update_internal_start_values = !(start_value(fx) ≈ 1))
    b, l = mm.base_labour, mm.opts.labour
    l.alpha, l.beta, l.gamma, l.sigma, l.floor_lag =
        b.alpha, b.beta, b.gamma, b.sigma, b.floor_lag
    if mm.hh !== nothing
        for (v, x) in mm.hh.starts
            set_start_value(MPSGE.get_variable(v), x)
        end
    end
    return mm
end

"Set elasticity `sym` to the scalar `val` over its whole index set, or to a per-sector vector."
function set_elasticity!(mm::MacroModel, sym::Symbol, val::AbstractVector)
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
                set_value!(mm.m[:BETA][r, SK[k]], bm[ri(r), k])
            end
        else
            set_value!(mm.m[:SIGMA][r], sm[ri(r), 1])
            set_value!(mm.m[:BETA][r], bm[ri(r), 1])
        end
    end
    return mm
end
