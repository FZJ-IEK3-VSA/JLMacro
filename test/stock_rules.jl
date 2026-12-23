@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the stock rules on a growing path: thresholds, settling, the debt target and the root's basis
const SR_DS = load_data(datadir("example_small"))
const SR_G = 1.03

"Extensive growth at g over T periods, the capital stock on the index, `kw` on top."
function sr_grow(g, T; kw...)
    f = (r, t) -> g^(t - 1)
    return dynoff(; n_periods = T, lref = f, scale = f, scale_pop = f, kref = f,
                  scale_external = t -> g^(t - 1), kw...)
end

"Each period's stocks after it and the index it ran at; `kick` added after period one, twin too."
function sr_stepped(mm, dy; kick = nothing, which = :debt)
    dc = _start_run(deepcopy(mm), dy)
    X, S = Vector{Float64}[], Vector{Float64}[]
    for t in 1:dy.n_periods
        _period!(dc, t)
        if t == 1 && kick !== nothing
            for c in (dc, dc.steer_twin[])
                c === nothing || (getfield(c, :vals)[which] .+= kick)
            end
        end
        push!(X, copy(which === :debt ? dc.debt : dc.nfa))
        push!(S, copy(dc.sc))
    end
    return reduce(hcat, X), reduce(hcat, S), dc
end

"Period-on-period ratios of a series."
sr_roots(x) = x[2:end] ./ x[1:(end - 1)]

"The refusal message of f, or nothing."
sr_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

@testset "the levy reaches its target under :target_holding, the offset formula holds" begin
    T = 12
    for (pub, G, i, inc, basis) in ((false, 1.0, 0.0, :unfunded, :level),
                                    (true, SR_G, 0.02, :unfunded, :level),
                                    (false, SR_G, 0.02, :government, :level),
                                    (false, SR_G, 0.02, :unfunded, :ratio),
                                    (false, 1.02, 0.02, :unfunded, :level))
        o = ModelOptions(; baseline_scale = true, fiscal = :balanced, fiscal_instrument = :lump_sum,
                         (pub ? (public_agents = :regional,) : (;))...)
        dy = sr_grow(G, T; anchor = :require, debt_accumulation = :deficit,
                     debt_target = (r, t) -> 0.02, debt_interest = i, debt_interest_incidence = inc,
                     debt_target_base = :target_holding, stock_root_basis = basis)
        dc = _start_run(build(SR_DS, o), dy)
        gap = Vector{Float64}[]
        tgt = Vector{Float64}[]
        for t in 1:T
            # the opening stock against the target on last period's product, carried by G
            y = pub ? dc.gdpn_prev : [sum(dc.gdpn_prev)]
            t >= 2 && (push!(gap, dc.debt .- 0.02 .* y .* G); push!(tgt, 0.02 .* y .* G))
            _period!(dc, t)
        end
        f = inc === :government ? 1.0 : 1 + i
        g = reduce(hcat, gap)
        # level: the gap closes at f - k; over the index, its ratio to the index does
        rt = basis === :level ? sr_roots(g[1, :]) : sr_roots(g[1, :] ./ G .^ (1:(T - 1)))
        # the levy moves the product it targets, by 1e-3 of the root here
        @test all(r -> abs(r - (f - DEBT_TARGET_SPEED_DEFAULT)) < 3e-3, rt[4:end])
        @test maximum(abs.(gap[end] ./ tgt[end])) < 2e-3
    end
    # the benchmark offset's fixed point: the stock over the index at b / (1 - (f - k) / G)
    o = ModelOptions(; baseline_scale = true, fiscal = :balanced, fiscal_instrument = :lump_sum)
    dy = sr_grow(SR_G, 8; debt_accumulation = :deficit, debt_target = (r, t) -> 0.0,
                 debt_interest = 0.02)
    res = run_dynamics(build(SR_DS, o), dy)
    k = DEBT_TARGET_SPEED_DEFAULT
    ds = SR_DS.govdef0 / (1 - (1.02 - k) / SR_G)
    d = reshape(res.regional.debt, length(SR_DS.regions), :)[1, :] ./ SR_G .^ (0:7)
    for t in 4:8
        @test abs(d[t] - ds) ≈ (1.02 - k) / SR_G * abs(d[t - 1] - ds) rtol = 1e-9
    end
    # with a target under drift the law holds on the falling product, near its own growth Gy
    T, a, b = 16, 1.02 - k, SR_DS.govdef0
    dc = _start_run(build(SR_DS, o), sr_grow(SR_G, T; debt_accumulation = :deficit,
                                             debt_target = (r, t) -> 0.02, debt_interest = 0.02))
    D, Y = Float64[], Float64[]
    for t in 1:T
        push!(Y, sum(dc.gdpn_prev .* dc.lagr))
        _period!(dc, t)
        push!(D, dc.debt[1])
    end
    s = SR_G .^ (0:(T - 1))
    @test all(abs(D[t] - a * D[t - 1] - b * s[t] - k * 0.02 * Y[t]) < 1e-8 * D[t] for t in 3:T)
    gy = Y[T] / Y[T - 1]
    @test gy < 0.95
    @test D[T] / (b * s[T] / (1 - a / SR_G) + k * 0.02 * Y[T] / (1 - a / gy)) ≈ 1 atol = 3e-3
    @test abs(D[T] / ((b * s[T] + k * 0.02 * Y[T]) / (1 - a / SR_G)) - 1) > 5e-3
end

@testset "the foreign stocks' thresholds ride the index: \
          a stock on its ratio is not read again" begin
    mm = build(SR_DS, ModelOptions(public_agents = :regional, baseline_scale = true))
    n0 = 0.01 * SR_DS.bhi_r[1] .* [1.0, 0.0, -1.0]
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* SR_DS.bhi_r
    for (sp, reads) in ((:constant_ratio, [2]), (:law, [2, 12, 22]))
        d0 = DynOptions(n_periods = 24, nfa_interest = 0.0, nfa_feedback = :consumption, nfa0 = n0,
                        stock_path = sp, nfa_rate_update = :state, report_detail = :extended)
        bl = as_baseline(growth_frame(mm, _with(d0; lref = (r, t) -> 1.01^(t - 1),
                                                phil = (s, t) -> 1.015^(t - 1))))
        res = run_dynamics(deepcopy(mm), bl; measured = _measurements(deepcopy(mm), bl))
        # read at 2 from the measurement's zero stocks; on its ratio, never again
        @test findall(!isnan, res.status.nfa_departure) == reads
        # each reading's residual is within its recorded tolerance, which only a reading sets
        st = res.status
        @test findall(!isnan, st.nfa_tol) == findall(!isnan, st.nfa_residual) == reads
        @test all(abs.(st.nfa_residual[reads]) .<= st.nfa_tol[reads])
        X = reshape(res.regional.nfa, length(SR_DS.regions), :)
        S = [t == 1 ? 1.0 : bl.scale(r, t) for r in SR_DS.regions, t in 1:24]
        if sp === :constant_ratio
            # its level moves by thresholds on benchmark income, its ratio by none
            @test maximum(abs.(X[:, end] .- X[:, 1]) ./ h) > 1
            @test maximum(abs.(X[:, end] ./ S[:, end] .- X[:, 1]) ./ h) < 1e-6
        end
    end
end

@testset "on unequal growth a constant-ratio stock rides the world index it is read over" begin
    o = ModelOptions(public_agents = :regional, baseline_scale = true)
    n0 = 0.01 * SR_DS.bhi_r[1] .* [1.0, 0.0, -1.0]
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* SR_DS.bhi_r
    g = Dict(zip(SR_DS.regions, (1.03, 1.01, 1.01)))
    f = (r, t) -> g[r]^(t - 1)
    w = SR_DS.bhi_r ./ sum(SR_DS.bhi_r)
    T = 12
    X, xs = Dict(), Dict()
    for sp in (:constant_ratio, :law)
        dy = dynoff(; n_periods = T, lref = f, scale = f, scale_pop = f, kref = f, nfa0 = n0,
                    nfa_feedback = :none, stock_path = sp)
        dc = _start_run(build(SR_DS, o), dy)
        X[sp] = reduce(hcat, [(_period!(dc, t); copy(dc.nfa)) for t in 1:T])
        xs[sp] = copy(dc.xsc)
    end
    S = [f(r, t) for r in SR_DS.regions, t in 1:T]
    W = [1 + sum(w .* (S[:, t] .- 1)) for t in 1:T]
    # the readings divide by the index the claims ride: the world's here, the same in each region
    @test xs[:constant_ratio] ≈ fill(W[T], 3) rtol = 1e-14
    # on the same flows the opening claims ride it exactly, so over it they have not moved
    @test maximum(abs.(X[:constant_ratio] .- X[:law] .- n0 .* (W' .- 1)) ./ h) < 1e-3
    # over a region's own index the opening claims alone would have crossed thresholds
    @test maximum(abs.(n0 .* (W' ./ S .- 1)) ./ h) > 1
end

@testset "a scenario departing alike settles to rounding, a drift of 1e-9 does not" begin
    mm = build(SR_DS, ModelOptions(public_agents = :regional, baseline_scale = true))
    bl = as_baseline(growth_frame(mm, DynOptions(n_periods = 6, nfa_feedback = :none,
                                                 lref = (r, t) -> 1.01^(t - 1),
                                                 phil = (s, t) -> 1.015^(t - 1))))
    dc = _start_run(deepcopy(mm), bl)
    s1, r1 = SR_DS.sectors[1], SR_DS.regions[1]
    # times 1.05 and plus 0.07, written apart from the baseline's own formula
    mul = _with(bl; phil = (s, t) -> t >= 3 ? exp((t - 1) * log(1.015) + log(1.05)) : bl.phil(s, t))
    add = _with(bl; lref = (r, t) -> t >= 3 ? 0.07 + exp((t - 1) * log(1.01)) : bl.lref(r, t))
    @test any(t -> mul.phil(s1, t) != bl.phil(s1, t) * 1.05, 3:6)
    @test any(t -> add.lref(r1, t) != bl.lref(r1, t) + 0.07, 3:6)
    for sc in (mul, add), t in 4:6
        @test _regime_same(_driver_values(dc, sc, t), _driver_values(dc, sc, t - 1))
    end
    drift = _with(bl; phil = (s, t) -> t >= 3 ? bl.phil(s, t) * (1.05 + 1e-9 * t) : bl.phil(s, t))
    for t in 4:6
        @test !_regime_same(_driver_values(dc, drift, t), _driver_values(dc, drift, t - 1))
    end
end

@testset "the steer and the spending act on the departure from the indexed opening stock" begin
    T = 8
    d0 = 0.2 * sum(SR_DS.bhi_r)
    o = ModelOptions(; baseline_scale = true)
    mm = build(SR_DS, o)
    for (sp, basis) in ((:constant_ratio, :level), (:constant_ratio, :ratio), (:law, :level),
                        (:law, :ratio))
        x0 = sp === :law ? 0.0 : d0
        dy = sr_grow(SR_G, T; debt_feedback = :path, stock_path = sp, debt0 = x0,
                     stock_root_basis = basis)
        if sp === :constant_ratio && basis === :level
            # undisplaced, the opening ratio holds
            X, S, _ = sr_stepped(mm, dy)
            @test X[1, :] ./ S[1, :] ≈ fill(d0, T) rtol = 1e-9
        end
        # displaced, the departure returns at 1 - θ on the level, or over the index
        X, S, _ = sr_stepped(mm, dy; kick = 0.05 * d0)
        dev = X[1, :] .- x0 .* S[1, :]
        rt = sr_roots(basis === :level ? dev : dev ./ S[1, :])
        @test all(r -> abs(r - (1 - DEBT_FEEDBACK_SPEED_DEFAULT)) < 1e-6, rt[2:end])
    end
    # the foreign stock spends its departure from the indexed opening, so the ratio holds
    oR = ModelOptions(; baseline_scale = true, public_agents = :regional)
    n0 = 0.1 * SR_DS.bhi_r[1] .* [1.0, -1.0, 0.0]
    dy = sr_grow(SR_G, T; nfa_feedback = :consumption, nfa0 = n0, nfa_feedback_speed = 0.05,
                 stock_path = :constant_ratio)
    X, S, _ = sr_stepped(build(SR_DS, oR), dy; which = :nfa)
    @test X[1, :] ./ S[1, :] ≈ fill(n0[1], T) rtol = 1e-9
end

@testset "with a coupon the ratio basis shifts the steer's root \
          by the stock's own pull, over G" begin
    T = 8
    mm = build(SR_DS, ModelOptions(; baseline_scale = true))
    kick = 0.01 * sum(SR_DS.bhi_r)
    rt = map((:level, :ratio)) do basis
        dy = sr_grow(SR_G, T; debt_feedback = :path, debt_interest = 0.02, stock_root_basis = basis)
        X, S, _ = sr_stepped(mm, dy; kick)
        sr_roots(basis === :level ? X[1, :] : X[1, :] ./ S[1, :])[end]
    end
    # the level root 1.02 - θ + δ; over the index 1.02 - θ + δ / G
    dl = rt[1] - (1.02 - DEBT_FEEDBACK_SPEED_DEFAULT)
    @test rt[2] ≈ 1.02 - DEBT_FEEDBACK_SPEED_DEFAULT + dl / SR_G rtol = 1e-6
end

@testset "a stock rule's setting that nothing reads is refused, naming the fix" begin
    o = ModelOptions(; baseline_scale = true)
    mm = build(SR_DS, o)
    refused(dy, m = mm) = sr_msg(() -> run_dynamics(deepcopy(m), dy))
    @test occursin("no debt_target is set; drop it",
                   refused(dynoff(n_periods = 2, debt_target_base = :target_holding)))
    @test occursin("none acts in this run; drop it",
                   refused(dynoff(n_periods = 2, stock_root_basis = :ratio)))
    @test occursin("build with baseline_scale = true",
                   refused(dynoff(n_periods = 3, debt_feedback = :path, debt_interest = 0.02,
                              stock_root_basis = :ratio), build(SR_DS, ModelOptions())))
    mr = build(SR_DS, ModelOptions(; baseline_scale = true, public_agents = :regional))
    @test occursin("mark the run with as_baseline(dyn)",
                   refused(DynOptions(n_periods = 4, nfa_feedback = :consumption,
                                      nfa_interest = 0.02, stock_root_basis = :ratio), mr))
    @test occursin(r"^unknown stock_root_basis :nope; pick from :level, :ratio$",
                   refused(dynoff(n_periods = 2, stock_root_basis = :nope)))
    @test occursin(
        r"^unknown debt_target_base :nope; pick from :benchmark_offset, :target_holding$",
                   refused(dynoff(n_periods = 2, debt_target_base = :nope)))
    # a lone closed region holds no stock to read over the index
    own = "stock_root_basis = :ratio reads the foreign stock's root over the index, and a single \
           region whose stocks sum to zero holds none, so its rate is zero on either basis; set \
           stock_root_basis = :level"
    gr = (r, t) -> 1.02^(t - 1)
    nf = as_baseline(DynOptions(n_periods = 4, nfa_feedback = :consumption, nfa_interest = 0.02,
                                stock_root_basis = :ratio, scale = gr))
    checked(m, dy) = sr_msg(() -> _check_options(m.opts, dy, m.d))
    @test checked(mr, nf) === nothing
    @test checked(mr, _with(nf; nfa_rate_map = :impact)) === nothing
    m1 = test_warns(Regex("^consumer_tax = :auto: no per-region consumer taxes in this dataset; \
                           using the uniform world rate\$"),
                    Regex("^consumption_prices = :auto: this dataset does not declare its \
                           household column at purchasers' prices; taking it at basic prices\$");
                    allow = LOAD_NOTES) do
        build(load_data(datadir("small_closed")), ModelOptions(; baseline_scale = true))
    end
    @test zero_sum(m1.d, m1.opts) && length(m1.d.regions) == 1
    @test checked(m1, nf) == own
    # over an index held at one the ratio runs as the level, 1.2e-12 apart at most (ev)
    fl = dynoff(n_periods = 6, debt_feedback = :path, debt_interest = 0.02,
                debt0 = 0.2 * sum(SR_DS.bhi_r))
    a, b = (run_dynamics(deepcopy(mm), _with(fl; stock_root_basis = x)) for x in (:level, :ratio))
    near(x, y) = maximum(abs, x .- y) <= 1e-11 * maximum(abs, x)
    @test all(near(a[k][!, c], b[k][!, c]) for k in (:agg, :regional)
              for c in names(a[k]) if eltype(a[k][!, c]) <: Real)
    # output caps on a build that rations no sector
    @test occursin("build with cap_sectors",
                   refused(dynoff(n_periods = 2,
                                  caps = (s, t) -> s == SR_DS.sectors[1] ? 0.9 : Inf)))
    # the target-holding levy where the anchor is off leaves the nominal level adrift
    bal = build(SR_DS, ModelOptions(; baseline_scale = true, fiscal = :balanced,
                                    fiscal_instrument = :lump_sum))
    @test refused(dynoff(n_periods = 3, debt_accumulation = :deficit,
                         debt_target = (r, t) -> 0.02, debt_target_base = :target_holding),
                  bal) == "debt_target_base = :target_holding needs next period's nominal \
        product pinned, which this closure leaves to drift; set anchor = :require, indexation = \
        :current, or a closure that pins a price index"
end

@testset "the impact map over the index: the level map over period two's index" begin
    mr = build(SR_DS, ModelOptions(; baseline_scale = true, public_agents = :regional))
    R = length(SR_DS.regions)
    gs = (1.03, 1.01, 1.02)
    sc(r, t) = gs[findfirst(==(r), SR_DS.regions)]^(t - 1)
    imp(; kw...) = as_baseline(DynOptions(; n_periods = 4, nfa_feedback = :consumption,
                                          nfa_interest = 0.02, nfa_rate_map = :impact, kw...))
    # period two's index of the claims: each region's, or the world's where the stocks sum to zero
    w = SR_DS.bhi_r ./ sum(SR_DS.bhi_r)
    x2 = zero_sum(SR_DS, mr.opts) ? fill(1 + sum(w .* (collect(gs) .- 1)), R) : collect(gs)
    zs = zero_sum(SR_DS, mr.opts)
    n = zs ? R - 1 : R
    ml = _nfa_maps(mr, imp(scale = sc))
    mq = _nfa_maps(mr, imp(scale = sc, stock_root_basis = :ratio))
    mu = [0.05, 0.1, 0.02]
    @test mq.impact(mu) ≈ Diagonal(1 ./ x2[1:n]) * ml.impact(mu) rtol = 1e-14
    @test mq.err ≈ ml.err / minimum(x2[1:n]) rtol = 1e-14
    @test mq.J == ml.J
    # one index for all: the ratio's root at τ is the level root at G·τ, a second target
    g = 1.02
    uni(; kw...) = imp(; scale = (r, t) -> g^(t - 1), kw...)
    θ = nfa_target_speed_of(mr.opts, uni(), R)[1]
    τ = 1.02 - θ
    vq = nfa_feedback_speeds(mr, uni(stock_root_basis = :ratio))
    vl = nfa_feedback_speeds(mr, uni(nfa_target_speed = 1.02 - g * τ))
    @test any(>(0), vq) && maximum(abs, vq .- vl) <= 1e-9 * maximum(vq)
    # the index's growth lowers the ratio's root, so the level needs more spending for τ
    @test maximum(nfa_feedback_speeds(mr, uni())) > maximum(vq)
    @test nrow(run_dynamics(deepcopy(mr), uni(stock_root_basis = :ratio)).agg) == 4
end

"The stocks' laws over the frames: the worst residual of debt and nfa over world product."
function sr_law_residual(mm, dy, res)
    o, R, T = mm.opts, length(mm.d.regions), dy.n_periods
    m(c) = reshape(res.regional[!, c], R, :)
    D, def, N, tb, Y = m(:debt), m(:deficit), m(:nfa), m(:exports) .- m(:imports),
                       vec(sum(m(:gdp); dims = 1))
    rp = debt_deviation_basis_of(o, dy) === :real ? m(:cpi) ./ m(:cpi)[:, 1] : ones(R, T)
    S = [t == 1 ? 1.0 : dy.scale(r, t) for r in mm.d.regions, t in 1:T]
    # the foreign claims ride the world index where the regions' indices differ
    w = mm.d.bhi_r ./ sum(mm.d.bhi_r)
    X = [all(allequal, eachcol(S)) ? S[ri, t] : 1 + sum(w .* (S[:, t] .- 1))
         for ri in 1:R, t in 1:T]
    gov = dy.debt_interest_incidence === :government
    e = 0.0
    for ri in 1:R, t in 2:T
        s, sp = S[ri, t], S[ri, t - 1]
        d0, i = _perreg(dy.debt0, ri), _perreg(dy.debt_interest, ri)
        b = (gov ? 1.0 : 1 + i) * (D[ri, t - 1] - d0 * sp) + d0 * s
        e = max(e, abs(D[ri, t] - b - def[ri, t] + def[ri, 1] * rp[ri, t] * s) / Y[t])
        n0, j = _perreg(dy.nfa0, ri), _perreg(dy.nfa_interest, ri)
        a = (1 + j) * (N[ri, t - 1] - n0 * X[ri, t - 1]) + n0 * X[ri, t]
        e = max(e, abs(N[ri, t] - a - tb[ri, t] + tb[ri, 1] * X[ri, t]) / Y[t])
    end
    return e
end

@testset "constant ratio: the opening ratio holds with interest, its coupon on the departure" begin
    T, i = 6, 0.02
    n0 = 0.1 * SR_DS.bhi_r[1] .* [1.0, -1.0, 0.0]
    drift(X, S) = maximum(abs.(X ./ S .- X[:, 1]) ./ max.(abs.(X[:, 1]), 1e-12))
    for G in (1.0, 1 + i)
        for pa in (:national, :regional), inc in (:unfunded, :government)
            o = ModelOptions(; baseline_scale = true, public_agents = pa)
            x0 = pa === :regional ? 0.2 .* SR_DS.bhi_r : 0.2 * sum(SR_DS.bhi_r)
            dy = sr_grow(G, T; debt_interest = i, debt_interest_incidence = inc,
                         debt_feedback = :path, debt_feedback_speed = 0.05,
                         stock_path = :constant_ratio, debt0 = x0)
            X, S, _ = sr_stepped(build(SR_DS, o), dy)
            @test drift(X, S[axes(X, 1), :]) < 1e-9
        end
        for (basis, ninc) in ((:trade, :unfunded), (:trade, :paid), (:current_account, :unfunded),
                              (:current_account, :paid))
            o = ModelOptions(; baseline_scale = true, public_agents = :regional,
                             nfa_interest_incidence = ninc, tax_incidence = :source_region)
            dy = sr_grow(G, T; nfa_interest = i, nfa_feedback = :consumption, nfa0 = n0,
                         nfa_feedback_speed = 0.05, stock_path = :constant_ratio, nfa_basis = basis)
            X, S, _ = sr_stepped(build(SR_DS, o), dy; which = :nfa)
            @test drift(X[1:2, :], S[1:2, :]) < 1e-9
        end
    end
end

@testset "constant ratio: the stocks' laws and the zero-sum foreign flows hold on the frames" begin
    T, i = 5, 0.02
    n0 = 0.1 * SR_DS.bhi_r[1] .* [1.0, -1.0, 0.0]
    o = ModelOptions(; baseline_scale = true, public_agents = :regional)
    mm = build(SR_DS, o)
    for G in (1.0, 1 + i), inc in (:unfunded, :government)
        dy = sr_grow(G, T; debt_interest = i, debt_interest_incidence = inc, nfa_interest = i,
                     nfa_feedback = :consumption, nfa_feedback_speed = 0.05, nfa0 = n0,
                     debt0 = 0.2 .* SR_DS.bhi_r, stock_path = :constant_ratio,
                     report_detail = :extended)
        res = run_dynamics(deepcopy(mm), dy)
        @test sr_law_residual(mm, dy, res) < 1e-12
        N = reshape(res.regional.nfa, length(SR_DS.regions), :)
        S = [dy.scale(r, t) for r in SR_DS.regions, t in 1:T]
        # each period's coupons as paid, and the stocks they leave, sum to zero over the regions
        c = i .* (N[:, 1:(end - 1)] .- n0 .* S[:, 1:(end - 1)])
        # measured 3.2e-19 and 3.0e-17 of world income
        @test maximum(abs, sum(c; dims = 1)) < 1e-18 * sum(SR_DS.bhi_r)
        @test maximum(abs, sum(N; dims = 1)) < 1e-16 * sum(SR_DS.bhi_r)
    end
end

@testset "on unequal growth the foreign claims ride the world index and still sum to zero" begin
    T = 6
    g = Dict(zip(SR_DS.regions, (1.03, 1.01, 1.01)))
    f = (r, t) -> g[r]^(t - 1)
    n0 = 0.1 * SR_DS.bhi_r[1] .* [1.0, -1.0, 0.0]
    for (sp, x0, basis) in ((:constant_ratio, n0, :trade), (:law, n0, :trade),
                            (:law, zeros(3), :trade), (:law, zeros(3), :current_account),
                            (:constant_ratio, n0, :current_account))
        o = ModelOptions(; baseline_scale = true, public_agents = :regional,
                         tax_incidence = :source_region)
        mm = build(SR_DS, o)
        dy = dynoff(; n_periods = T, lref = f, scale = f, scale_pop = f, kref = f, nfa0 = x0,
                    nfa_interest = 0.02, stock_path = sp, nfa_basis = basis,
                    report_detail = :extended)
        res = run_dynamics(deepcopy(mm), dy)
        N = reshape(res.regional.nfa, length(SR_DS.regions), :)
        @test maximum(abs, sum(N; dims = 1)) < 1e-12 * sum(SR_DS.bhi_r)
        basis === :trade && sp === :constant_ratio && @test sr_law_residual(mm, dy, res) < 1e-12
    end
end

@testset "the cap is cleared again after the lifted lags' re-solves" begin
    lc = phillips_nominal()
    lc.floor_lag = :lifted
    E0 = sum(SR_DS.co2)
    mm = build(SR_DS, ModelOptions(carbon = :ets, labour = lc, ur_floor = 0.045))
    res = run_dynamics(mm, dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? -0.3 : 0.0,
                                  ets_cap = t -> t >= 2 ? 0.97 * E0 : 2 * E0))
    # the floors bind from period 2, where the lags are lifted and the period solved again
    ur = reshape(res.regional.unemployment, length(SR_DS.regions), :)
    @test all(isapprox.(ur[:, 2:end], 0.045; atol = 1e-7))
    @test all(res.status.ets_resid[2:end] .<= ETS_RTOL)
end

@testset "the extended columns, absent at the standard detail" begin
    std_reg = ["period", "region", "gdp", "income", "consumption", "savings", "employment",
               "heads", "hours", "wage", "rental", "unemployment", "mig_scale", "cpi",
               "consumer_price", "output_price", "government", "investment", "inventories",
               "exports", "imports", "co2", "ev", "debt", "nfa"]
    std_stat = ["period", "status", "units", "solves", "budget_iters", "budget_resid",
                "budget_worst", "fiscal_iters", "fiscal_resid", "ets_iters", "ets_resid"]
    ext_reg = ["tax_revenue", "deficit", "capital", "net_product", "gni", "co2_footprint",
               "investment_volume", "investment_price", "foreign_savings"]
    for (pa, kw, extra) in ((:national, (;), String[]), (:regional, (;), ["net_lending"]),
                            (:regional, (nfa_basis = :current_account,),
                             ["net_lending", "equity_flow"]))
        o = ModelOptions(; public_agents = pa,
                         (isempty(kw) ? (;) : (tax_incidence = :source_region,))...)
        mm = build(SR_DS, o)
        rs = run_dynamics(deepcopy(mm), dynoff(; n_periods = 2, kw...))
        @test names(rs.regional) == std_reg && names(rs.status) == std_stat
        re = run_dynamics(deepcopy(mm), dynoff(; n_periods = 2, report_detail = :extended, kw...))
        @test names(re.regional) == [std_reg; ext_reg; extra]
        @test names(re.status) == [std_stat; "anchor_scale"]
        # the standard columns agree, and no new column is NaN where its quantity exists
        @test all(isequal(rs.regional[!, c], re.regional[!, c]) for c in std_reg)
        @test !any(isnan, Matrix(re.regional[!, [ext_reg; extra]]))
        @test re.status.anchor_scale == ones(2)
    end
    # each column's value from the others: a shock to RegionA's consumption, capital accumulating
    R = length(SR_DS.regions)
    o = ModelOptions(public_agents = :regional, tax_incidence = :source_region,
                     new_capital_ownership = :saving)
    sh = dynoff(n_periods = 4, report_detail = :extended, capital_accum = true,
                nfa_basis = :current_account,
                epsilon = (r, t) -> r == SR_DS.regions[1] && t >= 2 ? 0.05 : 0.0)
    g = run_dynamics(build(SR_DS, o), sh).regional
    m(c) = reshape(g[!, c], R, :)
    iv, nl, eq, N = m(:investment_volume), m(:net_lending), m(:equity_flow), m(:nfa)
    # investment is the volume at the table's own budget less its negative cells: measured 0
    pos(v) = [sum(x for x in v[:, r] if x > 0; init = 0.0) for r in 1:R]
    i0 = (pos(SR_DS.inv_r) .+ SR_DS.m_i0) ./ (1 .- SR_DS.ti0)
    @test maximum(abs, m(:investment) .- (i0 .* iv .- pos(-SR_DS.inv_r))) <=
          1e-14 * maximum(abs, m(:investment)) && iv[:, 1] == ones(R) && all(!=(1), iv[:, 2:end])
    # on the closed table lending and the equity bought sum to zero: 2.8e-12 and 1.8e-14 measured
    @test maximum(abs, sum(nl; dims = 1)) < 1e-11 * maximum(abs, nl)
    @test maximum(abs, sum(eq; dims = 1)) < 1e-13 * maximum(abs, eq) && maximum(abs, eq) > 0
    # and the stock carries their departures from period one, at no interest
    @test all(N[:, t] == N[:, t - 1] .+ (nl[:, t] .- nl[:, 1]) .- (eq[:, t] .- eq[:, 1])
              for t in 2:4)
    # the anchor's scale is the fall of the index the unanchored run lets drift: to 1.8e-14
    mn = build(SR_DS, ModelOptions(deficit_closure = :realised))
    ep = DynOptions(n_periods = 3, report_detail = :extended,
                    epsilon = (r, t) -> r == SR_DS.regions[1] && t >= 2 ? 0.05 : 0.0)
    ra = run_dynamics(deepcopy(mn), ep)
    ro = run_dynamics(deepcopy(mn), _with(ep; anchor = :off))
    w = vec(sum(SR_DS.cons0; dims = 1)) ./ sum(SR_DS.cons0)
    ix(res) = [sum(w .* res.regional.cpi[res.regional.period .== t]) for t in 1:3]
    io, a = ix(ro), ra.status.anchor_scale
    @test ro.status.anchor_scale == ones(3) && all(abs.(a[2:3] .- 1) .> 1e-3)
    @test maximum(abs, a[2:3] ./ (io[1:2] ./ io[2:3]) .- 1) < 1e-13
    @test maximum(abs, ix(ra) .- 1) < 1e-15
end

"Each period's foreign roots from plain runs at rates mu, on the level and over the index."
function sr_nfa_roots(mm, dy, mu, C)
    R, n = length(mm.d.regions), length(mm.d.regions) - 1
    V = [(v = zeros(R); v[j] = 1.0; v[j < R ? R : 1] = -1.0; v) for j in 1:n]
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* mm.d.bhi_r[1:n]
    df = DynOptions()
    pl = _with(dy; nfa_feedback_speed = mu, nfa_rate_update = df.nfa_rate_update,
               measurement_paths = df.measurement_paths, stock_root_basis = :level)
    cs = [_start_run(deepcopy(mm), pl) for _ in 0:n]
    foreach(j -> cs[1 + j].nfa .+= h[j] .* V[j], 1:n)
    S = Vector{Float64}[]
    for t in 1:dy.n_periods
        foreach(c -> _period!(c, t), cs)
        push!(S, cs[1].xsc[1:n])
    end
    D = _diffs(cs, rg -> vec(reshape(rg.nfa, R, :)[1:n, :]))
    return _path_roots(D, h, n, C), _path_roots(D, h, n, C, S)
end

@testset "the foreign rate on the ratio basis: the stocks over the index decay at the target" begin
    mm = build(SR_DS, ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                                   baseline_scale = true))
    d0 = DynOptions(n_periods = 16, nfa_interest = 0.02, nfa_feedback = :consumption)
    rs, ss = mm.d.regions, mm.d.sectors
    gl = Dict(r => 1 + 0.5 * [0.03, -0.005, 0.015][i] for (i, r) in enumerate(rs))
    ga = Dict(s => 1 + 0.5 * 0.012 * ((i % 5) - 1) for (i, s) in enumerate(ss))
    uni = _with(d0; lref = (r, t) -> 1.01^(t - 1), phil = (s, t) -> 1.015^(t - 1))
    str = _with(d0; lref = (r, t) -> gl[r]^(t - 1), phil = (s, t) -> ga[s]^(t - 1))
    av(x) = sum(x) / length(x)
    within(r, f) = abs(av(r) - f.target) <= f.rerr && maximum(abs, r .- f.target) <= f.rerr
    for (dy, bases) in ((uni, (:ratio,)), (str, (:level, :ratio)))
        bl = as_baseline(growth_frame(mm, dy))
        for basis in bases
            m = _measurements(deepcopy(mm), _with(bl; stock_root_basis = basis))
            lv, rt = sr_nfa_roots(mm, bl, m.nfa, m.fit.comp(m.nfa))
            # the basis measured on holds its roots at the target, the other misses it
            @test within(basis === :level ? lv : rt, m.fit)
            @test abs(av(basis === :level ? rt : lv) - m.fit.target) > m.fit.rerr
        end
    end
end

# a sector's capital variety at a zero price, its row undefined there, is no equilibrium
@testset "a stock too small for its sectors to run at a resolved scale stops with the cause" begin
    mo = ModelOptions(capital_market = :cet, depreciation_fund = :none)
    go(k) = run_dynamics(build(SR_DS, mo), dynoff(n_periods = 2,
        kref = (r, t) -> r == "RegionA" && t > 1 ? k : 1.0))
    @test all(==("LOCALLY_SOLVED"), go(0.01).status.status)
    e = try go(0.005); nothing catch x; x end
    @test e isa RunStop && e.msg == "period 2: the solve ends where the rows of \
        PKJ[RegionA:g1] do not evaluate, each at zero, so no equilibrium stands there; " *
        "it starts from a capital stock all but exhausted, of RegionA at 0.005 of its \
        benchmark, too little for the sectors to operate at a scale the solve resolves; raise kref"
end

@testset "a low stock is named once, a sector's only where it parts from its region's" begin
    d = (; kd0 = [1.0, 1.0, 0.0], region_of = [1, 1, 2])
    dc(kj) = (; Rg = ["A", "B"], K = Dict("A" => 0.01, "B" => 1.0), KJ = kj, splitk = true,
              S = ["A:x", "A:y", "B:z"], dyn = (; capital_accum = true), mm = (; d))
    at(w) = "; it starts from a capital stock all but exhausted, $w, too little for the sectors \
        to operate at a scale the solve resolves; raise investment or lower the depreciation rate"
    @test _stock_note(dc([0.01, 0.01, 0.01])) == at("of A at 0.01 of its benchmark")
    @test _stock_note(dc([0.01, 0.005, 1.0])) ==
          at("of A at 0.01 of its benchmark, of A:y at 0.005 of its benchmark")
end

# a closed sector's demand for an input only it buys is zero times infinity at a zero price
@testset "a sector a shock closes leaves its own input unpriced; the run names the driver" begin
    s = "RegionA:g1"
    at(p; from = 2) = (j, t) -> j == s && t >= from ? p : 1.0
    run(o, p; from = 2) = run_dynamics(build(SR_DS, o), dynoff(n_periods = 2,
                                                               phil = at(p; from)))
    cet = ModelOptions(capital_market = :cet, depreciation_fund = :none)
    res = ModelOptions(resource_share = Dict(s => 0.3), resource_esub = 0.6)
    cont = Regex("^period 2: the parameter continuation reached 0\\.\\d+ of the step from " *
                 "the last solved period\$")
    closed(good, ref) = Regex("^\\Qperiod 2: the solve ends SLOW_PROGRESS where the rows of \
        $good[$s] do not evaluate, each at zero, so no equilibrium stands there; " *
        "Y[$s], which buys them, closes: its cost exceeds its price at any scale even with \
        them free, so their price falls to zero, " *
        "where a closed activity's demand is undefined; raise phil in period 2 of $s, 0.02 \
        against 1.0 $ref, so that it stays open; trajectory truncated at period 1\\E\$")
    # the capital variety under the CET market, and the natural resource
    for (o, good) in ((cet, "PKJ"), (res, "PRES"))
        r = test_warns(() -> run(o, 0.02), cont, closed(good, "in period 1");
                       allow = AUTO_EMISSIONS)
        @test r.status.status == ["LOCALLY_SOLVED", REFUSED_STATUS]
        @test all(==("LOCALLY_SOLVED"), run(o, 0.1).status.status)
    end
    # a sector run down from period one closes in period two, against the benchmark's driver
    r = test_warns(() -> run(cet, 0.02; from = 1), closed("PKJ", "at the benchmark");
                   allow = (cont, AUTO_EMISSIONS...))
    @test r.status.status == ["LOCALLY_SOLVED", REFUSED_STATUS]
end

# a shut sector buys nothing, so the goods only it buys are free: the limit of small caps
@testset "a cap of zero shuts its sector under every capital market, and the cap lifts" begin
    s = "RegionA:g1"
    cap(c) = (x, t) -> x == s && t == 2 ? c : Inf
    go(o, c) = test_warns(() -> run_dynamics(build(SR_DS, o), dynoff(n_periods = 3,
        caps = cap(c))); allow = AUTO_EMISSIONS)
    out(r) = r.sectoral[r.sectoral.sector .== s, :output]
    res(e) = (resource_share = Dict(s => 0.3), resource_esub = e)
    # a cap of CAP_SHUT or less is the shut run; one above it runs the sector at the cap
    for cm in (:cet, :sectoral, :regional, :national), kw in ((;), res(0.6))
        o = ModelOptions(; capital_market = cm, depreciation_fund = :none, cap_sectors = [s],
                         kw...)
        r, n, u = go(o, 0.0), go(o, 1e-9), go(o, 1e-7)
        @test all(==("LOCALLY_SOLVED"), [r.status.status; n.status.status; u.status.status])
        @test out(r)[2] == 0 && abs(out(r)[3] - 1) < 1e-3
        @test out(n)[2] == 0 && isapprox(r.agg.gdp, n.agg.gdp; rtol = 1e-12)
        @test isapprox(out(u)[2], 1e-7; rtol = 1e-6)
        @test isapprox(r.agg.gdp, u.agg.gdp; rtol = 1e-6)
    end
    # a resource the sector substitutes for its other inputs is left unpriced by a small cap
    o = ModelOptions(; capital_market = :regional, depreciation_fund = :none, cap_sectors = [s],
                     res(1.5)...)
    e = try go(o, 1e-6); nothing catch x; x end
    @test e isa RunStop && e.msg == "period 2: the solve ends where the rows of PRES[$s] do \
        not evaluate, each at zero, so no equilibrium stands there; " *
        "the output cap of $s, 1.0e-6 of its benchmark, leaves PRES[$s], which only it buys, \
        in such excess that its price falls to zero, " *
        "where the solve does not resolve the sector's cost; set the cap to zero, which shuts \
        the sector, or raise it"
    @test all(==("LOCALLY_SOLVED"), go(o, 0.0).status.status)
    @test all(==("LOCALLY_SOLVED"), go(o, 1e-4).status.status)
    # the growth check reads a cap the run shuts at as met, not as zero over zero
    mm, dy = build(SR_DS, ModelOptions(cap_sectors = [s])), dynoff(n_periods = 3, caps = cap(0.0))
    r = test_warns(() -> run_dynamics(mm, dy); allow = AUTO_EMISSIONS)
    @test growth_cap_residual(mm, dy, r, nothing) == 0
    @test sr_msg(() -> run_dynamics(build(SR_DS, ModelOptions(cap_sectors = [s])),
        dynoff(n_periods = 2, caps = cap(-0.1)))) == "period 2: the output cap \
        of $s is -0.1; output cannot fall below zero, so set a cap of zero or more"
end
