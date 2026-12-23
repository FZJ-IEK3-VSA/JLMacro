@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# an industry cap over two regions' g2 and g3, the other over the rest and one household
const CS_D = load_data(datadir("example_small"))
const CS_S, CS_R = CS_D.sectors, CS_D.regions
const CS_IND = [s for s in CS_S if !startswith(s, "RoW") && occursin(r":g[23]$", s)]
const CS_OTH = filter(s -> !startswith(s, "RoW") && !(s in CS_IND), CS_S)
const CS_SEGS = [EtsSegment("industry"; sectors = CS_IND),
                 EtsSegment("other"; sectors = CS_OTH, households = [CS_R[1]])]
const CS_FREE = [j for j in eachindex(CS_S) if !(CS_S[j] in CS_IND || CS_S[j] in CS_OTH)]
# an ad-valorem rate of one per cent on the most intensive free emitter, and on RegionB's household
const CS_P = 0.01 / maximum(CS_D.co2[CS_FREE] ./ CS_D.x0[CS_FREE])
const CS_HP = 0.01 * sum(CS_D.cons0[:, 2]) / CS_D.co2_hh[2]
const CS_HHFUEL = r"^household_emissions = :fuel: fuel is under half of the household's purchases"

"Benchmark CO2 a segment of CS_SEGS covers."
cs_base(n) = n == "industry" ? sum(CS_D.co2[indexin(CS_IND, CS_S)]) :
             sum(CS_D.co2[indexin(CS_OTH, CS_S)]) + CS_D.co2_hh[1]

"Caps at `f` of each segment's benchmark from period 2, f by name, 0.95 where unnamed."
cs_cap(f = Dict{String,Float64}()) = (n, t) -> t >= 2 ? get(f, n, 0.95) * cs_base(n) : cs_base(n)

"The path prices on the emitters no segment covers, from period 2."
const CS_PATHS = (carbon_price = (s, t) -> s in CS_IND || s in CS_OTH || t < 2 ? 0.0 : CS_P,
                  carbon_price_hh = (r, t) -> r == CS_R[2] && t >= 2 ? CS_HP : 0.0)

"A build of the small table under `kw`, the fuel notice asserted where households emit on fuel."
cs_build(; d = CS_D, kw...) = (o = ModelOptions(; kw...);
    get(kw, :household_emissions, :auto) === :fuel ?
    test_warns(() -> build(d, o), CS_HHFUEL; allow = AUTO_EMISSIONS) :
    test_warns(() -> build(d, o); allow = AUTO_EMISSIONS))

"The segmented build in `clr` mode on the household's fuel."
cs_seg(clr; kw...) = cs_build(; carbon = :ets, ets_clearing = clr, carbon_hh = true,
                              household_emissions = :fuel, ets_segments = CS_SEGS, kw...)

"The run's drivers: the segment caps at `f`, the path prices, `T` periods."
cs_dyn(f = Dict{String,Float64}(); T = 3, kw...) =
    dynoff(; n_periods = T, ets_segment_cap = cs_cap(f), CS_PATHS..., kw...)

"The refusal message of f, or the empty string."
cs_msg(f) = try
    f(); ""
catch e
    e isa Refusal || rethrow()
    e.msg
end

"Each segment's column `c` of the ets frame at period t, in segment order."
cs_at(r, c, t) = [r.ets[(r.ets.period .== t) .& (r.ets.segment .== g.name), c][1] for g in CS_SEGS]

"Largest gap between two runs' frame f over its numeric columns, each on its largest value."
function cs_gap(a, b, f)
    x, y = getfield(a, f), getfield(b, f)
    cs = [c for c in names(x) if eltype(x[!, c]) <: Float64]
    return maximum(maximum(abs.(x[!, c] .- y[!, c])) / max(maximum(abs.(y[!, c])), 1.0)
for c in cs)
end

@testset "segments are refused where they do not fit" begin
    m(; kw...) = cs_msg(() -> build(CS_D, ModelOptions(; kw...)))
    @test startswith(m(carbon = :tax, ets_segments = CS_SEGS), "ets_segments splits the permit \
        cap, and carbon = :tax builds none")
    @test startswith(m(carbon = :ets, ets_segments = [EtsSegment("")]),
                     "ets_segments: segment 1 has no name")
    @test startswith(m(carbon = :ets, ets_segments = [CS_SEGS[1], EtsSegment("industry")]),
                     "ets_segments: two segments are named industry")
    @test startswith(m(carbon = :ets, ets_segments = [EtsSegment("a"; sectors = ["nope"])]),
                     "ets_segments: sector nope of segment a is not in the data")
    @test startswith(m(carbon = :ets, ets_segments = [EtsSegment("a"; households = ["nope"])]),
                     "ets_segments: the household of nope of segment a is not in the data")
    two = [CS_SEGS[1], EtsSegment("b"; sectors = [CS_IND[1]])]
    @test m(carbon = :ets, ets_segments = two) == "ets_segments: sector $(CS_IND[1]) is in \
        segment industry and in segment b; an emitter is in one segment at most"
    hh2 = [CS_SEGS[2], EtsSegment("b"; sectors = CS_IND, households = [CS_R[1]])]
    @test startswith(m(carbon = :ets, carbon_hh = true, ets_segments = hh2), "ets_segments: the \
        household of $(CS_R[1]) is in segment other and in segment b")
    @test startswith(m(carbon = :ets, ets_segments = CS_SEGS), "ets_segments: segment other \
        covers households, and carbon_hh = false prices no household emissions")
    @test startswith(m(carbon = :ets, ets_segments = [EtsSegment("e")]),
                     "ets_segments: segment e covers no emissions")
    hho = [CS_SEGS[1], EtsSegment("h"; households = [CS_R[1]])]
    @test startswith(m(carbon = :ets, carbon_hh = true, household_emissions = :consumption,
                       ets_segments = hho), "ets_segments: segment h covers households only")
    @test startswith(m(carbon = :ets, ets_clearing = :auxiliary, carbon_hh = true,
                       household_emissions = :consumption, ets_segments = CS_SEGS),
                     "ets_clearing = :auxiliary clears segment other by a cap row")
    @test startswith(m(carbon = :ets, cbam_segment = "industry"), "cbam_segment = \
        \"industry\" names no segment")
    @test startswith(m(carbon = :ets, ets_segments = CS_SEGS[1:1], cbam_segment = "x"),
                     "cbam_segment = \"x\" names no segment of ets_segments")
    @test startswith(m(carbon = :ets, ets_segments = CS_SEGS[1:1], cbam_segment = "industry"),
                     "cbam_segment sets the border duty's price, and cbam_regions = []")
    # the run's refusals: the caps, their index, and a path price on a covered emitter
    one = cs_build(carbon = :ets)
    seg = cs_seg(:secant)
    rn(mm, dy) = cs_msg(() -> run_dynamics(deepcopy(mm), dy))
    @test startswith(rn(one, dynoff(n_periods = 2, ets_segment_cap = (n, t) -> 1.0)),
                     "ets_segment_cap caps the segments of ets_segments, and this build has none")
    @test startswith(rn(one, dynoff(n_periods = 2, ets_segment_index = Dict("a" => :scale))),
                     "ets_segment_index indexes the segments' caps, and this build has none")
    @test startswith(rn(seg, cs_dyn(; ets_cap = t -> 1.0)), "ets_cap caps one permit market")
    @test startswith(rn(seg, cs_dyn(; ets_segment_index = Dict("x" => :fixed))),
                     "ets_segment_index: x names no segment of ets_segments")
    for ps in (["y" => :fixed, "x" => :fixed], ["x" => :fixed, "y" => :fixed])
        @test rn(seg, cs_dyn(; ets_segment_index = Dict(ps))) == "ets_segment_index: x names no \
            segment of ets_segments; give one of industry, other"
    end
    @test rn(seg, cs_dyn(; ets_segment_index = Dict("other" => :sometimes))) ==
          unknown_value(:ets_cap_index, :sometimes).msg
    @test startswith(rn(seg, cs_dyn(; ets_segment_index = Dict("other" => :scale))),
                     "ets_segment_index = :scale moves a segment's cap")
    nocap = (n, t) -> n == "industry" ? cs_base(n) : nothing
    @test rn(seg, cs_dyn(; ets_segment_cap = nocap)) == "period 1: ets_segment_cap gives \
        segment other the cap nothing; give each segment its cap in kg, a positive number"
    @test startswith(rn(seg, cs_dyn(; carbon_price = (s, t) -> s == CS_IND[1] ? 1e-9 : 0.0)),
                     "carbon_price prices $(CS_IND[1]), which segment industry prices from")
    @test startswith(rn(seg, cs_dyn(; carbon_price_hh = (r, t) -> 1e-9)), "carbon_price_hh \
        prices the household of $(CS_R[1]), which segment other prices from its cap")
    nohh = cs_build(carbon = :ets, ets_segments = CS_SEGS[1:1])
    @test startswith(rn(nohh, dynoff(n_periods = 2, carbon_price_hh = (r, t) -> 1e-9)),
                     "carbon_price_hh prices household direct emissions, which carbon_hh = false")
    cb = cs_build(carbon = :ets, armington = :region, cbam_regions = CS_R[1:2],
                  ets_segments = CS_SEGS[1:1], cbam_segment = "industry")
    @test startswith(rn(cb, dynoff(n_periods = 2, cbam_price = t -> 1e-9)),
                     "cbam_segment = \"industry\" levies the border duty at that segment's")
end

@testset "one segment over every emitter is the one cap: $clr" for clr in (:secant, :auxiliary)
    tight = clr === :secant ? (ets_rtol = ETS_RTOL_FIT,) : (;)
    E = sum(CS_D.co2)
    cap = t -> t >= 2 ? 0.95 * E : E
    all1 = [EtsSegment("all"; sectors = CS_S)]
    a = run_dynamics(cs_build(carbon = :ets, ets_clearing = clr),
                     dynoff(; n_periods = 3, ets_cap = cap, tight...))
    b = run_dynamics(cs_build(carbon = :ets, ets_clearing = clr, ets_segments = all1),
                     dynoff(; n_periods = 3, ets_segment_cap = (n, t) -> cap(t), tight...))
    for f in (:agg, :regional, :sectoral)
        @test cs_gap(a, b, f) <= 1e-9
    end
    @test names(b.status) == [names(a.status); "ets_worst"]
    @test b.ets.residual[2:3] == b.status.ets_resid[2:3] || clr === :auxiliary
    @test all(b.ets.residual[2:3] .<= (clr === :secant ? ETS_RTOL_FIT : 1e-12))
    # with households in it, on their fuel; the auxiliary row against the one cap's secant
    Eh = E + sum(CS_D.co2_hh)
    caph = t -> t >= 2 ? 0.95 * Eh : Eh
    allh = [EtsSegment("all"; sectors = CS_S, households = CS_R)]
    hf = (carbon_hh = true, household_emissions = :fuel)
    ah = run_dynamics(cs_build(; carbon = :ets, hf...),
                      dynoff(; n_periods = 3, ets_cap = caph, ets_rtol = ETS_RTOL_FIT))
    bh = run_dynamics(cs_build(; carbon = :ets, ets_clearing = clr, ets_segments = allh, hf...),
                      dynoff(; n_periods = 3, ets_segment_cap = (n, t) -> caph(t), tight...))
    for f in (:agg, :regional, :sectoral)
        @test cs_gap(ah, bh, f) <= 1e-9
    end
end

# the secant to a tolerance above the noise floor of a cap on half the emissions, 1.2e-12
const CS_TOL = 1e-10
const CS_RUNS = Dict(clr => (mm = cs_seg(clr);
                             dy = cs_dyn(; T = 4, ets_rtol = clr === :secant ? CS_TOL : ETS_RTOL);
                             (mm = mm, dy = dy, r = run_dynamics(deepcopy(mm), dy)))
                     for clr in (:secant, :auxiliary))

@testset "two segments: each cap met, both clearings alike, emissions summed" begin
    s, a = CS_RUNS[:secant].r, CS_RUNS[:auxiliary].r
    for t in 2:4
        @test all(cs_at(s, :residual, t) .<= CS_TOL)
        @test all(cs_at(a, :residual, t) .<= 1e-12)
        @test all(cs_at(s, :permit_price, t) .> 0)
        @test cs_at(s, :permit_price, t) ≈ cs_at(a, :permit_price, t) rtol = 1e-8
        @test cs_at(s, :emissions, t) ≈ cs_at(s, :cap, t) rtol = CS_TOL
    end
    for f in (:agg, :regional, :sectoral)
        @test cs_gap(s, a, f) <= 1e-9
    end
    @test s.status.ets_resid[2:4] == [maximum(cs_at(s, :residual, t)) for t in 2:4]
    @test all(in(("industry", "other")), s.status.ets_worst[2:4]) && s.status.ets_worst[1] == ""
    @test all(1 .<= s.status.ets_iters[2:4] .<= _ets_budget(CS_TOL))
    # the segments' emissions and the free emitters' sum to the total the run reads
    (; mm, dy) = CS_RUNS[:secant]
    dc = _start_run(deepcopy(mm), dy)
    for t in 1:3
        @test _period!(dc, t)
        free = sum(dc.cbout[j] * dc.eosc(j) + dc.fuelvq[j] for j in CS_FREE) + dc.hhe(2) +
               dc.hhe(3)
        @test dc.semis(1) + dc.semis(2) + free ≈ dc.emis() rtol = 1e-13
    end
    # the frames' CO2: each segment's sectors and household, against the frame record
    for k in 1:2
        e = _gc_segment(mm, dy, s, k)
        @test e[2:4] ≈ s.ets.emissions[s.ets.segment .== CS_SEGS[k].name][2:4] rtol = 1e-12
    end
end

@testset "a tighter cap on one segment raises its price, the other's moves by the response" begin
    for clr in (:secant, :auxiliary)
        (; mm, dy) = CS_RUNS[clr]
        b = CS_RUNS[clr].r
        r = run_dynamics(deepcopy(mm), _with(dy; ets_segment_cap = cs_cap(Dict("industry" => 0.9))))
        p0, p1 = cs_at(b, :permit_price, 2), cs_at(r, :permit_price, 2)
        own, other = p1[1] / p0[1] - 1, abs(p1[2] / p0[2] - 1)
        @test own > 0.2
        @test 0 < other < own / 5
        @test cs_at(r, :emissions, 2) ≈ cs_at(r, :cap, 2) rtol = 1e-9
    end
end

@testset "a cap that does not bind leaves its segment's price at zero: $clr" for
        clr in (:secant, :auxiliary)
    (; mm, dy) = CS_RUNS[clr]
    r = run_dynamics(deepcopy(mm), _with(dy; ets_segment_cap = cs_cap(Dict("other" => 2.0))))
    for t in 2:4
        p, e, c = cs_at(r, :permit_price, t), cs_at(r, :emissions, t), cs_at(r, :cap, t)
        @test p[2] == 0 && e[2] < c[2] && cs_at(r, :residual, t)[2] == 0
        @test p[1] > 0
    end
    rb = run_dynamics(deepcopy(mm), _with(dy; ets_segment_cap = cs_cap(Dict("other" => 2.0)));
                      bounds = true)
    @test "cap:emissions[industry]" in rb.bounds.variable
    @test !("cap:emissions[other]" in rb.bounds.variable)
    @test !("cap:emissions" in rb.bounds.variable)
end

@testset "permit revenue by the emitter's region, both clearings alike" begin
    rev = Dict()
    for clr in (:secant, :auxiliary)
        (; mm, dy) = CS_RUNS[clr]
        dc = _start_run(deepcopy(mm), dy)
        foreach(t -> _period!(dc, t), 1:2)
        rev[clr] = [dc.carbtax(sectors_in(CS_D, ri)) for ri in 1:3]
        rev[(clr, :hh)] = dc.hhtax.(1:3) .+ dc.chh
        # each segment's sectors pay its price on their covered base
        p = [_segprice(dc, k) for k in 1:2]
        for ri in 1:3
            J = sectors_in(CS_D, ri)
            seg = sum(p[dc.seg.sec[j]] * (dc.cbout[j] * dc.eosc(j) + dc.fuelvq[j])
                      for j in J if dc.seg.sec[j] > 0; init = 0.0)
            path = sum(CS_P * (dc.cbout[j] * dc.eosc(j) + dc.fuelvq[j]) for j in J
                       if dc.seg.sec[j] == 0; init = 0.0)
            @test rev[clr][ri] ≈ seg + path rtol = 1e-12
        end
        @test rev[(clr, :hh)][1] ≈ p[2] * dc.hhkg(1) rtol = 1e-12
        @test rev[(clr, :hh)][2] > 0 && rev[(clr, :hh)][3] == 0
    end
    @test rev[:secant] ≈ rev[:auxiliary] rtol = 1e-8
    @test rev[(:secant, :hh)] ≈ rev[(:auxiliary, :hh)] rtol = 1e-8
end

@testset "the root find warns where a segment's cap is met only to the solves' floor" begin
    (; mm, dy) = CS_RUNS[:secant]
    r = test_warns(() -> run_dynamics(deepcopy(mm), _with(dy; n_periods = 2, ets_rtol = 1e-16)),
        Regex("^period 2: the ETS cap of segment \\w+ priced by the root find to the solves' " *
              "noise floor is met only to \\S+ in the run, above ets_rtol = 1\\.0e-16; build " *
              "with ets_clearing = :auxiliary, or raise ets_rtol to \\S+( where no fit " *
              "differentiates the run, which refuses it above ETS_RTOL_FIT = 1\\.0e-12)?\$"))
    @test r.status.ets_resid[2] < 1e-11
    @test r.status.ets_iters[2] <= _ets_budget(1e-16)
end

@testset "the border duty at a named segment's price, or the path's" begin
    for clr in (:secant, :auxiliary)
        o = (carbon = :ets, ets_clearing = clr, armington = :region, cbam_regions = CS_R[1:2],
             ets_segments = CS_SEGS[1:1])
        dy = dynoff(; n_periods = 2, ets_segment_cap = (n, t) -> 0.95 * cs_base(n),
                    (clr === :secant ? (ets_rtol = ETS_RTOL_FIT,) : (;))...)
        mm = cs_build(; o..., cbam_segment = "industry")
        dc = _start_run(mm, dy)
        foreach(t -> _period!(dc, t), 1:2)
        @test dc.cbkg() == _segprice(dc, 1) > 0
        mp = cs_build(; o...)
        dp = _start_run(mp, _with(dy; cbam_price = t -> t >= 2 ? CS_P : 0.0))
        foreach(t -> _period!(dp, t), 1:2)
        @test dp.cbkg() == CS_P
    end
end

@testset "gases, emission factors, the fuel levy and the household's fuel under segments" begin
    for (name, mo, dk) in (
            ("ghg basket", (carbon_basket = :ghg,), (;)),
            ("emission factors", (emission_factors = true,),
             (emission_factor = (s, t) -> 0.98^(t - 1), emission_factor_hh = (r, t) -> 0.97^(t - 1),
              gas_accounts = true)),
            ("fuel levy", (carbon_levy = :fuel,), (;)))
        for clr in (:secant, :auxiliary)
            fuel = get(mo, :carbon_levy, :output) === :fuel ?
                   (r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel",
                    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs") :
                   ()
            mm = test_warns(() -> build(CS_D, ModelOptions(; carbon = :ets, ets_clearing = clr,
                    carbon_hh = true, household_emissions = :fuel, ets_segments = CS_SEGS,
                    mo...)), CS_HHFUEL, fuel...; allow = AUTO_EMISSIONS)
            # each cap at nine tenths of its priced benchmark
            cb = carbon_base(CS_D, mm.opts)
            base(n) = sum(cb[indexin(n == "industry" ? CS_IND : CS_OTH, CS_S)]) +
                      (n == "industry" ? 0.0 : CS_D.co2_hh[1])
            tol = clr === :secant ? 1e-10 : 1e-12
            capf = (n, t) -> (t >= 2 ? 0.9 : 2.0) * base(n)
            r = run_dynamics(mm, cs_dyn(; ets_segment_cap = capf, dk...,
                                        (clr === :secant ? (ets_rtol = tol,) : (;))...))
            @test nrow(r.agg) == 3
            late = r.ets.period .>= 2
            @test all(r.ets.residual[late] .<= tol)
            @test all(r.ets.permit_price[late] .> 0)
        end
    end
end

@testset "check_growth certifies a segmented build on the balanced path" begin
    for ix in (:scale, :fixed)
        mm = cs_build(; baseline_scale = true, carbon = :ets, ets_clearing = :auxiliary,
                      carbon_hh = true, household_emissions = :fuel, ets_segments = CS_SEGS)
        sx = Dict("industry" => ix, "other" => :scale)
        dy = dynoff(; n_periods = 4, ets_segment_cap = (n, t) -> 0.95 * cs_base(n),
                    ets_segment_index = sx)
        c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = (FUNDS_NOTE,))
        @test c.ok === true
        if ix === :scale
            @test c.balanced && isempty(c.laws.law)
        else
            @test !c.balanced && c.laws.law == [:ets_cap_index] && c.laws.verified == [true]
        end
    end
end

@testset "government_carbon: refusals, the default's reading, and the government's levy" begin
    m(; kw...) = cs_msg(() -> build(CS_D, ModelOptions(; kw...)))
    @test m(carbon = :tax, carbon_hh = true, household_emissions = :consumption,
            government_carbon = :levied) == "government_carbon = :levied sets apart the \
        government's direct CO2, which only the fuel base separates from the household's; set \
        carbon_hh = true and household_emissions = :fuel"
    @test m(carbon = :tax, household_emissions = :consumption,
            government_carbon = :outside) == "government_carbon = :outside sets \
        apart the government's direct CO2, which only the fuel base separates from the \
        household's; set carbon_hh = true and household_emissions = :fuel"
    # rebated, the government's levy goes to its region's household as the household's own does
    @test cs_build(; carbon = :tax, carbon_hh = true, household_emissions = :fuel,
                   carbon_revenue = :household, government_carbon = :levied) isa MacroModel
    @test m(household_emissions = :consumption, government_carbon = :free) ==
          "unknown government_carbon :free; pick from :allocated, :levied, :outside"
    # :outside takes the government's direct CO2 out of the household base
    o = ModelOptions(carbon = :ets, carbon_hh = true, household_emissions = :fuel)
    @test hh_covered(CS_D, o) === CS_D.co2_hh
    @test hh_covered(CS_D, ModelOptions(carbon = :ets, carbon_hh = true,
                                        household_emissions = :fuel,
                                        government_carbon = :outside)) ≈
          vec(sum(CS_D.hhco2, dims = 1)) rtol = 1e-14
    # the government pays its household's price on its direct CO2, and receives it
    de = load_data(datadir("example_big"))
    S, Rg = de.sectors, de.regions
    ph = 0.02 * sum(de.cons0[:, 1]) / de.co2_hh[1]
    dy = dynoff(n_periods = 2, carbon_price_hh = (r, t) -> t >= 2 ? ph : 0.0)
    legkg(mm) = [sum(k * value(q) for (k, q) in l; init = 0.0) for l in household_legs(mm)]
    rec(mm) = value(mm.m[:GDEF]) +
        sum(value(mm.m[:ty][S[j]]) * value(mm.m[:PD][S[j]]) * de.x0[j] * value(mm.m[:Y][S[j]])
            for j in eachindex(S)) +
        sum(de.tc0[ri] * value(mm.m[:CBUD][Rg[ri]]) for ri in eachindex(Rg))
    go(gc) = (mm = build(de, ModelOptions(trade = :mrio, carbon = :tax, carbon_hh = true,
                                           household_emissions = :fuel, government_carbon = gc));
               (mm = mm, r = run_dynamics(mm, dy)))
    a, l, x = go(:allocated), go(:levied), go(:outside)
    gk = sum(gov_direct(de)) * value(l.mm.m[:GA])
    @test value(a.mm.m[:GOVT]) ≈ rec(a.mm) + ph * sum(legkg(a.mm)) rtol = 1e-8
    @test value(l.mm.m[:GOVT]) ≈ rec(l.mm) + ph * (sum(legkg(l.mm)) + gk) rtol = 1e-8
    @test all(isapprox.(gov_outlay(l.mm)...; rtol = 1e-8))
    # paid to its own budget, the levy moves the government's price and so its real demand
    @test value(l.mm.m[:GA]) < value(a.mm.m[:GA])
    # under a price path no cap is shared, so leaving the government uncovered is the default
    xr(f) = f === :regional ? select(x.r.regional, Not(:government_co2)) : getfield(x.r, f)
    @test all(isequal(xr(f), getfield(a.r, f)) for f in keys(a.r))
    # its frame records the government's CO2 apart, what a reader takes off the total
    g = x.r.regional[x.r.regional.period .== 2, :government_co2]
    @test g ≈ gov_direct(de) .* value(x.mm.m[:GA]) rtol = 1e-12
end

@testset "government_carbon under segments, both clearings: caps met, emissions add up" begin
    gd = gov_direct(CS_D)
    for clr in (:secant, :auxiliary)
        pr = Dict{Symbol,Any}()
        for gc in (:allocated, :levied, :outside)
            mm = cs_seg(clr; government_carbon = gc)
            ch = hh_covered(CS_D, mm.opts)
            b = Dict("industry" => cs_base("industry"),
                     "other" => cs_base("other") - CS_D.co2_hh[1] + ch[1])
            dy = cs_dyn(; T = 3, ets_rtol = clr === :secant ? CS_TOL : ETS_RTOL,
                        ets_segment_cap = (n, t) -> (t >= 2 ? 0.95 : 1.0) * b[n])
            r = run_dynamics(mm, dy)
            tol = clr === :secant ? CS_TOL : 1e-12
            @test all(r.ets.residual[r.ets.period .>= 2] .<= tol)
            pr[gc] = r.ets.permit_price[r.ets.period .== 3]
            # under :outside the government's CO2 is what the region emits beyond the segment
            rg, st = r.regional[r.regional.period .== 3, :], r.sectoral[r.sectoral.period .== 3, :]
            hg = rg.co2[1] - sum(st.co2[sectors_in(CS_D, 1)])
            e = only(r.ets.emissions[(r.ets.period .== 3) .& (r.ets.segment .== "other")])
            own = e - sum(st.co2[in.(st.sector, Ref(Set(CS_OTH)))])
            @test hg - own ≈ (gc === :outside ? gd[1] * value(mm.m[:GA]) : 0.0) atol = 1e-6 * hg
        end
        # leaving the government's CO2 outside frees permits: the household segment's price falls
        @test pr[:outside][2] < pr[:allocated][2]
        @test pr[:levied] != pr[:allocated]
    end
end

@testset "check_growth reads a cap net of the government's CO2 left outside" begin
    mm = cs_build(; baseline_scale = true, carbon = :ets, ets_clearing = :auxiliary,
                  carbon_hh = true, household_emissions = :fuel, ets_segments = CS_SEGS,
                  government_carbon = :outside)
    ch = hh_covered(CS_D, mm.opts)
    b = Dict("industry" => cs_base("industry"),
             "other" => cs_base("other") - CS_D.co2_hh[1] + ch[1])
    dy = dynoff(; n_periods = 4, ets_segment_cap = (n, t) -> 0.95 * b[n],
                ets_segment_index = Dict("industry" => :scale, "other" => :fixed))
    c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = (FUNDS_NOTE,))
    @test c.ok === true && c.laws.law == [:ets_cap_index] && c.laws.verified == [true]
end

# a rebate needs the secant: the cap row clears on the receipts
@testset "each segment's permit revenue by its own shares: $clr, $who" for (clr, who) in
        ((:auxiliary, :GOVT), (:secant, :GOVT), (:secant, :HH))
    segs = [EtsSegment(CS_SEGS[1]; permit_shares = Dict(CS_R[1] => 0.7, CS_R[2] => 0.3)),
            CS_SEGS[2]]
    rb = who === :HH ? (carbon_revenue = :household,) : (;)
    mm = cs_build(; public_agents = :regional, carbon = :ets, ets_clearing = clr,
                  carbon_hh = true, household_emissions = :fuel, ets_segments = segs,
                  permit_revenue = :cap_share, rb...)
    dy = cs_dyn(; sector_accounts = true, (clr === :secant ? (ets_rtol = 1e-10,) : (;))...)
    dc = _start_run(mm, dy)
    R, pb = length(CS_R), public_budgets(CS_D, mm.opts)
    cb, ch = carbon_base(CS_D, mm.opts), hh_covered(CS_D, mm.opts)
    js(k) = [j for j in eachindex(CS_S) if dc.seg.sec[j] == k]
    hs(k) = [ri for ri in 1:R if dc.seg.hh[ri] == k]
    cov = [sum(cb[j] for j in js(2) if CS_D.region_of[j] == ri; init = 0.0) +
           (ri in hs(2) ? ch[ri] : 0.0) for ri in 1:R]
    w = [[0.7, 0.3, 0.0], cov ./ sum(cov)]
    @test dc.permw.sec[js(1)[1]] == w[1]
    @test dc.permw.sec[js(2)[1]] ≈ w[2] rtol = 1e-15
    @test all(isnothing, dc.permw.sec[js(0)]) && dc.permw.hh[1] === dc.permw.sec[js(2)[1]] &&
          all(isnothing, dc.permw.hh[2:3])
    for t in 1:3
        @test _period!(dc, t)
        pool(k) = dc.carbtax(js(k)) + sum(dc.hlev, hs(k); init = 0.0)
        # the levies no segment prices keep their routing: pooled, or each household's own
        lev(ri) = who === :GOVT ? (dc.carbtax(js(0)) + sum(dc.hlev, hs(0))) * pb.g[ri] / sum(pb.g) :
                  dc.carbtax([j for j in js(0) if CS_D.region_of[j] == ri]) +
                  (ri in hs(0) ? dc.hlev(ri) : 0.0)
        want = [w[1][ri] * pool(1) + w[2][ri] * pool(2) + lev(ri) for ri in 1:R]
        got = [carbon_receipts(mm.m, mm.m[who][r]) for r in CS_R]
        t >= 2 && @test pool(1) > 0 && pool(2) > 0 && lev(2) > 0
        @test maximum(abs.(got .- want)) <= 1e-9 * max(maximum(want), 1.0)
        who === :GOVT && @test dc.carbsplit.(1:R) ≈ want rtol = 1e-9
        who === :HH && @test [value(mm.m[:HH][r]) - _cbud(mm, r) - dc.hhlev(r) for r in CS_R] ≈
                             dc.hhcarb.(1:R) rtol = 1e-9
    end
end

@testset "a segment's permit shares: copied, compared, refused where they do not fit" begin
    g = EtsSegment("a"; sectors = [CS_S[1]], permit_shares = Dict(CS_R[1] => 1.0))
    c = EtsSegment(g)
    @test c == g && hash(c) == hash(g) && c.permit_shares !== g.permit_shares
    @test g != EtsSegment("a"; sectors = [CS_S[1]])
    @test EtsSegment(g; permit_shares = Dict(CS_R[2] => 1.0)).permit_shares == Dict(CS_R[2] => 1.0)
    # without shares a segment hashes as before they were a field
    @test hash(EtsSegment("a"; sectors = [CS_S[1]])) ==
          hash(String[], hash([CS_S[1]], hash("a", hash(:EtsSegment, zero(UInt)))))
    m(; kw...) = cs_msg(() -> build(CS_D, ModelOptions(; carbon = :ets, public_agents = :regional,
                                                       permit_revenue = :cap_share, kw...)))
    @test m(; ets_segments = CS_SEGS[1:1], permit_shares = Dict(CS_R[1] => 1.0)) ==
          "permit_shares divides the one cap's revenue, and ets_segments splits the cap; give \
          each EtsSegment its permit_shares"
    @test m(; ets_segments = [EtsSegment(CS_SEGS[1]; permit_shares = Dict("Mars" => 1.0))]) ==
          "the permit_shares of segment industry: Mars is not a region of the data"
    for ps in (["Mars" => 1.0, "Atlantis" => 1.0], ["Atlantis" => 1.0, "Mars" => 1.0])
        @test m(; ets_segments = [EtsSegment(CS_SEGS[1]; permit_shares = Dict(ps))]) ==
              "the permit_shares of segment industry: Atlantis is not a region of the data"
    end
    @test cs_msg(() -> build(CS_D, ModelOptions(carbon = :ets, ets_segments = [EtsSegment(
        CS_SEGS[1]; permit_shares = Dict(CS_R[1] => 1.0))]))) == "permit_shares divide the \
        permit revenue under permit_revenue = :cap_share, and :levied pays each levy where \
        tax_incidence routes it; drop them or set permit_revenue = :cap_share"
end
