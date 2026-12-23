@isdefined(TRIPLES) || include(joinpath(@__DIR__, "growth_triples_setup.jl"))

# triples two of whose pairs carry a rule, those the full run met a rule in, a sample of the rest
@testset "the triples: $(length(TRIPLES_CHAINED)) chained, $(length(TRIPLES_MET)) met, \
        $TRIPLE_SAMPLE of the rest" begin
    @test length(TRIPLES_CHAINED) == 39 && length(TRIPLES_MET) == length(TRIPLE_MET) == 20
    @test length(TRIPLES) == 2 * 39 + 20 + TRIPLE_SAMPLE
    prs(t) = ((t[1], t[2]), (t[1], t[3]), (t[2], t[3]))
    @test !any(t -> any(p -> Set(first.(p)) in TRIPLE_BARRED, prs(t)),
               [TRIPLES_CHAINED; TRIPLES_OTHER])
end

@testset "triple growth: $(join(first.(t), ", ")), anchor = :$anc" for (t, anc) in TRIPLES
    check_triple(collect(t); anchor = anc)
end

@testset "debt_target beside another raw reader: the debt the anchor books, read apart" begin
    ml = test_warns(() -> cg_build(DS, BAL); allow = AUTO_EMISSIONS)
    dl = growth_frame(ml, dynoff(; n_periods = 5, report_detail = :extended, scale_lags = :raw,
                                 investment_closure = :keynesian, PAIR_DT..., anchor = :require,
                                 sector_accounts = true, lref = (r, t) -> 1.01^(t - 1)))
    runs() = (run_dynamics(deepcopy(ml), dl), run_dynamics(deepcopy(ml), flat(dl)))
    rl, fl = test_warns(runs; allow = AUTO_EMISSIONS)
    # keynesian investment's lag moves the anchor, the unit the deficit rule is booked in
    @test maximum(abs, rl.status.anchor_scale ./ fl.status.anchor_scale .- 1) > 1e-3
    dt(x) = only(r[2] for r in x if r[1] == "debt_target")
    @test dt(growth_lag_bound(ml, dl, rl, fl; tol = 1e-7)) == Inf
    @test dt(growth_lag_bound(ml, dl, rl, fl; tol = 1e-7, anchored = true)) < 1
    # on the ratio basis the booked debt carries at f - k: a constant gap δ sums geometrically
    dr, δ, s = _with(dl; stock_root_basis = :ratio), 0.01, (ri, t) -> 1.01^(t - 1)
    a(x) = (status = DataFrame(anchor_scale = x),)
    α = _gl_anchor_debt(ml, dr, a([1.0; fill(1 + δ, 4)]), a(ones(5)), 0, s, 5)
    q = _debt_carry(dr, 1) - DEBT_TARGET_SPEED_DEFAULT
    @test α ≈ [DS.govdef0 * δ * (1 - q^(t - 1)) / (1 - q) for t in 1:5] rtol = 1e-13
    @test _gl_anchor_debt(ml, dr, (status = DataFrame(),), a(ones(5)), 0, s, 5) === nothing
end

@testset "the triples the package refuses: $(join(sort(collect(k)), ", "))" for k in
        [collect(keys(TRIPLE_REFUSED));
         collect(setdiff(keys(TRIPLE_FAILS), Set(Set(first.(t)) for (t, _) in TRIPLES)))]
    L = Dict(x[1] => x for d in PAIR_DIMS for x in d)
    check_triple([L[n] for n in k])
end

# four levels: a fourth beside the triples that met a rule, refused or verified as the three
@testset "quadruple growth: $(join(q, ", ")), anchor = :require" for q in (
        ["rule scarred", "investment returns", "scale_lags raw", "debt_target"],
        ["rule scarred", "scale_lags raw", "debt_target", "les fixed"],
        ["investment keynesian", "scale_lags raw", "debt_target ratio basis", "les population"],
        ["investment keynesian", "scale_lags raw", "debt_target", "capital_accum"])
    L = Dict(x[1] => x for d in PAIR_DIMS for x in d)
    check_triple([L[n] for n in q]; anchor = :require)
end
