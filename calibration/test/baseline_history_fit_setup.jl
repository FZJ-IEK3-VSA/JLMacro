@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the history tools on a later table generated from the model at known drivers
const HF_D = load_data(datadir("example_small"))
const HF_R = HF_D.regions
const HF_MM = build(HF_D, ModelOptions(baseline_scale = true, demand_shifters = true))
# regional public agents record the spending side the ratio families read
const HF_MR = build(HF_D, ModelOptions(baseline_scale = true, demand_shifters = true,
                                       public_agents = :regional))
const HF_RATIOS = [:labour_share, :investment_share, :government_share, :trade_shares]
const HF_DYN3 = dynoff(n_periods = 3, sector_accounts = true, report_detail = :extended)
const HF_DYN4 = dynoff(n_periods = 4, sector_accounts = true, report_detail = :extended)
# one productivity growth per region over the window, and the generating values
hf_ins(; profile = :trend, regions = HF_R) =
    [Instrument(; driver = :gross, region = r, across = :common, profile, label = "gross $r")
     for r in regions]
# a table trading outside the model's regions: example_small with its rest of the world outside
const HF_DO = load_data(datadir("small_open"))
const HF_RO = HF_DO.regions
const HF_MO = build(HF_DO, ModelOptions(baseline_scale = true, demand_shifters = true))
const HF_MOR = build(HF_DO, ModelOptions(baseline_scale = true, demand_shifters = true,
                                         public_agents = :regional))
const HF_P = [0.02, 0.01, 0.015]
const HF_PO = HF_P[1:length(HF_RO)]
const HF_COST = DataFrame(case = String[], rows = Int[], parameters = Int[], runs = Int[],
                          seconds = Float64[], p_error = Float64[], miss_sd = Float64[])

"The later table of a run's period t: d's classification, its values at that period's prices."
function hf_data(res, d, t)
    s, g = res.sectoral[res.sectoral.period .== t, :], res.regional[res.regional.period .== t, :]
    va = s.value_added_nominal ./ (d.l0 .+ d.kd0 .+ d.tax0)
    cons = zeros(size(d.cons0))
    # purchases outside the system stay in the table's own column
    for r in eachrow(res.household[res.household.period .== t, :])
        r.sector == OUTSIDE_GOOD && continue
        cons[findfirst(==(r.sector), d.sectors), findfirst(==(r.region), d.regions)] =
            r.consumption * r.price
    end
    R = length(d.regions)
    sec(ri) = sectors_in(d, ri)
    emp = copy(d.emp0_skill)
    foreach(ri -> emp[sec(ri), :] .*= g.heads[ri] / sum(d.emp0_skill[sec(ri), :]), 1:R)
    # the final product taxes are the product less value added, all on the household's column
    x = _with(d; x0 = s.gross_output_nominal, l0 = d.l0 .* va, kd0 = d.kd0 .* va,
              tax0 = d.tax0 .* va, cons0 = cons, co2 = s.co2, emp0_skill = emp,
              co2_hh = [g.co2[ri] - sum(s.co2[sec(ri)]) for ri in 1:R],
              ctax0 = [g.gdp_nominal[ri] - sum(s.value_added_nominal[sec(ri)]) for ri in 1:R],
              tg0 = zeros(R), ti0 = zeros(R), c0_r = g.consumption .* g.consumer_price)
    # the run's wage bill on each region's labour, capital the rest of its value added
    "compensation_nominal" in names(g) || return x
    l0 = d.l0 .* (g.compensation_nominal ./ [sum(d.l0[sec(ri)]) for ri in 1:R])[d.region_of]
    x = _with(x; l0, kd0 = s.value_added_nominal .- x.tax0 .- l0)
    a = res.agg[res.agg.period .== t, :]
    pub = "government_nominal" in names(g)
    "government_nominal" in names(a) || return x
    # each public column and its imports scaled to the run's spending: by region, or the system's
    k(v, m, c) = pub ? c ./ (vec(sum(v; dims = 1)) .+ m) : fill(c[1] / (sum(v) + sum(m)), R)
    gc = pub ? g : a
    kg, ki = k(d.gov_r, d.m_g0, gc.government_nominal), k(d.inv_r, d.m_i0, gc.investment_nominal)
    kn = k(d.invnt_r, d.m_n0, gc.inventories_nominal)
    x = _with(x; gov_r = d.gov_r .* kg', inv_r = d.inv_r .* ki', invnt_r = d.invnt_r .* kn',
              m_g0 = d.m_g0 .* kg, m_i0 = d.m_i0 .* ki, m_n0 = d.m_n0 .* kn)
    x = hf_wedges(x, res, d, t, gc, pub)
    # the outer border: exports scaled, imports outside the public columns take the rest
    xo, mo = _hs_outer(x)
    xo > 0 && (x = _with(x; exp0 = x.exp0 .* (a.exports_nominal[1] / xo)))
    mi = sum(x.imp0) + sum(x.m_c0)
    km = (a.imports_nominal[1] - (mo - mi)) / mi
    mi > 0 && (x = _with(x; imp0 = x.imp0 .* km, m_c0 = x.m_c0 .* km))
    pub || return x
    # trade's rest on each pair's largest border cell: the least change meeting both sides
    pairs = [(a, b) for a in 1:R for b in 1:R if a != b]
    A = zeros(2R, length(pairs))
    foreach(((q, (a, b)),) -> (A[a, q] = 1; A[R + b, q] = 1), enumerate(pairs))
    xm = [_hs_trade(x, ri) for ri in 1:R]
    rhs = [g.exports_nominal .- first.(xm); g.imports_nominal .- last.(xm)]
    # on an open table each region's outer legs move too, their changes netting to zero
    E = [sum(v for v in view(x.exp0, sec(r)) if v > 0; init = 0.0) for r in 1:R]
    I = [sum(view(x.imp0, sec(r))) + x.m_c0[r] for r in 1:R]
    open = any(>(0), E) || any(>(0), I)
    if open
        ce, ci = findall(>(0), E), findall(>(0), I)
        B = zeros(2R + 2, length(ce) + length(ci))
        foreach(((c, r),) -> (B[r, c] = 1; B[2R + 1, c] = 1), enumerate(ce))
        foreach(((c, r),) -> (B[R + r, length(ce) + c] = 1; B[2R + 2, length(ce) + c] = 1),
                enumerate(ci))
        A, rhs = [[A; zeros(2, length(pairs))] B], [rhs; 0.0; 0.0]
    end
    sol = pinv(A) * rhs
    dv = sol[eachindex(pairs)]
    Z = copy(d.Z0)
    for (q, (a, b)) in enumerate(pairs)
        c = argmax(ij -> d.Z0[ij...], [(i, j) for i in sec(a) for j in sec(b)])
        Z[c...] += dv[q]
    end
    open || return _with(x; Z0 = Z)
    fe, fi = ones(R), ones(R)
    foreach(((c, r),) -> (fe[r] = 1 + sol[length(pairs) + c] / E[r]), enumerate(ce))
    foreach(((c, r),) -> (fi[r] = 1 + sol[length(pairs) + length(ce) + c] / I[r]), enumerate(ci))
    return _with(x; Z0 = Z, exp0 = x.exp0 .* fe[d.region_of], imp0 = x.imp0 .* fi[d.region_of],
                 m_c0 = x.m_c0 .* fi)
end

"Table x with each public column's product-tax wedge the run's: its spending less its purchases."
function hf_wedges(x, res, d, t, gc, pub)
    R = length(d.regions)
    rs = pub ? d.regions : [""]
    # each public user's purchases at period k's prices, all or the positive ones
    function bought(k, u, pos)
        f = res.final[(res.final.period .== k) .& (res.final.user .=== u) .&
                      (res.final.sector .!= OUTSIDE_GOOD), :]
        w = f.purchase .* f.price
        return [sum(w[i] for i in eachindex(w) if f.region[i] == r && (!pos || w[i] > 0);
                    init = 0.0) for r in rs]
    end
    out = x
    for (u, c, v0, m0, tf) in ((:government, :government_nominal, :gov_r, :m_g0, :tg0),
                               (:investment, :investment_nominal, :inv_r, :m_i0, :ti0))
        G, B = gc[!, c], bought(t, u, false)
        # a column with no purchase in the frame keeps its scaling
        all(iszero, B) && continue
        W = G .- B
        all(abs.(W) .<= 1e-12 .* abs.(G)) && continue
        v, m = getfield(d, v0), getfield(d, m0)
        S = pub ? vec(sum(v; dims = 1)) : [sum(v)]
        P = pub ? [sum(max.(v[:, r], 0.0)) for r in 1:R] : [sum(max.(v, 0.0))]
        M1 = pub ? m : [sum(m)]
        Mv = zero(M1)
        if any(!=(0), M1)
            # the import leg: spending less purchases and the take, at period 1's rate
            g1 = pub ? res.regional : res.agg
            B1 = bought(1, u, false)
            haskey(res, :duties) && any(!=(0), res.duties[res.duties.period .== 1, u]) &&
                error("hf_wedges reads period 1's rate off its spending, which holds no duty")
            tau1 = (g1[g1.period .== 1, c] .- B1 .- M1) ./ (bought(1, u, true) .+ M1)
            Mv = (G .- B .- tau1 .* bought(t, u, true)) ./ (1 .+ tau1)
            if haskey(res, :duties)
                # a duty on the column's purchases is in its spending and the take's base
                f = res.duties[res.duties.period .== t, :]
                Dt = pub ? [f[f.region .== r, u][1] for r in rs] : [sum(f[!, u])]
                Mv = (G .- B .- Dt .- tau1 .* (bought(t, u, true) .+ Dt)) ./ (1 .+ tau1)
            end
            W = G .- B .- Mv
        end
        kk = B ./ S
        km = [M1[r] > 0 ? Mv[r] / M1[r] : 1.0 for r in eachindex(M1)]
        # a table without wedges keeps none, its import leg the run's
        tau = [abs(W[r]) <= 1e-12 * abs(G[r]) ? 0.0 : W[r] / (kk[r] * P[r] + Mv[r])
               for r in eachindex(W)]
        pub || ((kk, km, tau) = (fill(kk[1], R), fill(km[1], R), fill(tau[1], R)))
        out = _with(out; NamedTuple{(v0, m0, tf)}((v .* kk', m .* km, tau ./ (1 .+ tau)))...)
    end
    return out
end

"Table x with national public columns and import legs split by the blocks of solved build ms."
function hf_blocks(x, ms, d)
    R = eachindex(d.regions)
    for (sym, v0, m0, tf) in ((:GA, :gov_r, :m_g0, :tg0), (:IA, :inv_r, :m_i0, :ti0))
        v, m, q = getfield(x, v0), getfield(x, m0), national_cells(getfield(d, v0))
        dv = zeros(length(R))
        for (i, r, e) in national_legs(ms, sym, getfield(d, v0))
            dv[r] += value(ms.m[:PD][d.sectors[i]]) * value(e)
        end
        fv = value.(national_fx(ms, sym))
        # the public take unchanged, on the blocks' purchases and import legs
        w = sum(_hs_wedge(v, m, getfield(x, tf), r) for r in R)
        vv = q .* (dv ./ vec(sum(q; dims = 1)))'
        # a closed table's blocks buy no forex
        mv = sum(fv) > 0 ? sum(m) .* fv ./ sum(fv) : zero(m)
        tau = w / (sum(vv) + sum(mv))
        x = _with(x; NamedTuple{(v0, m0, tf)}((vv, mv, fill(tau / (1 + tau), length(R))))...)
    end
    return x
end

"Run `res`'s duty take at period t by user, each a Dict by buying region, as duty_take reads it."
function hf_duties(res, t)
    f = res.duties[res.duties.period .== t, :]
    return NamedTuple{DUTY_USERS}(Tuple(Dict(zip(f.region, f[!, u])) for u in DUTY_USERS))
end

"Run `res`'s duty take at period t, regions of table d × users."
function hf_duty_matrix(res, t, d)
    f = res.duties[res.duties.period .== t, :]
    return [f[findfirst(==(r), f.region), u] for r in d.regions, u in DUTY_USERS]
end

"Table x whose national public columns' wedges hold each region's duty D, the tax on it too."
function hf_duty_wedges(x, D)
    R = eachindex(x.regions)
    for (v0, m0, tf, k) in ((:gov_r, :m_g0, :tg0, 3), (:inv_r, :m_i0, :ti0, 4))
        v, m, t = getfield(x, v0), getfield(x, m0), getfield(x, tf)
        b = [sum(max.(v[:, r], 0.0)) + m[r] for r in R]
        # the national rate falls on each region's purchases and their duty
        tax = sum(_hs_wedge(v, m, t, r) for r in R) - sum(D[:, k])
        w = D[:, k] .+ tax .* (b .+ D[:, k]) ./ sum(b .+ D[:, k])
        tau = [b[r] > 0 ? w[r] / b[r] : 0.0 for r in R]
        x = _with(x; NamedTuple{(tf,)}((tau ./ (1 .+ tau),))...)
    end
    return x
end

"The refusal message of f, or nothing."
hf_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A run of instruments `ins` at parameters p over `dyn`, on a copy `into` of the build `mm`."
function hf_run(ins, p, dyn; mm = HF_MM, into = deepcopy(mm))
    tg = [Target(readout = readout(:regional, :gdp; region = r), periods = [dyn.n_periods],
                 values = 1.0) for r in mm.d.regions]
    ds = baseline_design(BaselineSpec(instruments = ins, targets = tg, uncertainty = :none),
                         mm, dyn)
    return run_dynamics(into, baseline_dyn(ds, dyn, p))
end

"Column c of frame df at period t and key k."
hf_at(df, c, t, key, k) = df[(df.period .== t) .& (df[!, key] .== k), c][1]
"Region and sector deflators of run `res` from period 1 to t: nominal growth over volume growth."
function hf_deflators(res, t)
    g, s = res.regional, res.sectoral
    d(df, n, v, key, k) = (hf_at(df, n, t, key, k) / hf_at(df, n, 1, key, k)) /
                          (hf_at(df, v, t, key, k) / hf_at(df, v, 1, key, k))
    return (gdp = Dict(r => d(g, :gdp_nominal, :gdp, :region, r) for r in HF_R),
            consumption = Dict(r => hf_at(g, :consumer_price, t, :region, r) /
                                    hf_at(g, :consumer_price, 1, :region, r) for r in HF_R),
            output = Dict(x => d(s, :gross_output_nominal, :gross_output, :sector, x)
                          for x in HF_D.sectors))
end

"A fit of `ins` on targets `tg` over `dyn`, its cost and recovery of `p` recorded under `name`."
function hf_fit(name, ins, tg, dyn, p; mm = HF_MM, kw...)
    t = @elapsed f = fit_baseline(BaselineSpec(; instruments = ins, targets = tg,
                                               uncertainty = :none, kw...), mm, dyn)
    push!(HF_COST, (name, nrow(f.targets), length(f.p), f.evaluations, t,
                    maximum(abs, f.p .- p), maximum(abs, f.targets.miss_sd)))
    return f
end

const HF_RES = hf_run(hf_ins(), HF_P, HF_DYN3)
const HF_D1 = hf_data(HF_RES, HF_D, 3)
const HF_DEF = hf_deflators(HF_RES, 3)
const HF_RESR = hf_run(hf_ins(), HF_P, HF_DYN3; mm = HF_MR)
const HF_D1R = hf_data(HF_RESR, HF_D, 3)
