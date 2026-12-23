@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the permit cap's row scaled: the same equilibrium, and a fit on its kink certified from its slack
const PK_D = load_data(datadir("example_small"))
const PK_S, PK_R = PK_D.sectors, PK_D.regions
const PK_E = sum(PK_D.co2)
const PK_CO2 = readout(:sectoral, :co2; sector = :all)
const PK_IE = [Instrument(driver = :phil, region = PK_R[1], across = :common, prior_sd = 0.05)]
const PK_ODD = [s for s in PK_S if !startswith(s, "RoW")][1:2:end]
const PK_EVEN = filter(s -> !startswith(s, "RoW") && !(s in PK_ODD), PK_S)
const PK_SEGS = [EtsSegment("odd"; sectors = PK_ODD),
                 EtsSegment("even"; sectors = PK_EVEN, households = PK_R[1:1])]
const PK_HHFUEL = r"^household_emissions = :fuel: fuel is under half of the household's purchases"
const PK_NOFRAME = Regex("^frame = :none: no scale index follows the fitted paths; " *
                         "the growth check refuses the fitted paths, and fit.growth_refusal " *
                         "holds why: the growth frame sets the scale indices, which " *
                         "baseline_scale = false does not build; build with " *
                         "ModelOptions\\(baseline_scale = true\\), or do not frame\$")
const PK_KINK = r"^fit_baseline: the fit converged on a kink, cap:emissions in period 2 at "

"Benchmark CO2 under segment n of PK_SEGS."
pk_base(n) = n == "odd" ? sum(PK_D.co2[indexin(PK_ODD, PK_S)]) :
             sum(PK_D.co2[indexin(PK_EVEN, PK_S)]) + PK_D.co2_hh[1]

"A build of the small table under kw, its notices asserted."
pk_build(; kw...) = get(kw, :household_emissions, :auto) === :fuel ?
    test_warns(() -> build(PK_D, ModelOptions(; kw...)), PK_HHFUEL; allow = AUTO_EMISSIONS) :
    test_warns(() -> build(PK_D, ModelOptions(; kw...)); allow = AUTO_EMISSIONS)

"The refusal text of f, or nothing."
pk_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"The cap's signed distance at q, slack less multiplier, from a run of the fit's design."
function pk_phi(f, mm, dy, q)
    r = run_dynamics(deepcopy(mm), baseline_dyn(f.design, dy, q); bounds = true)
    sl = metadata(r.bounds, "slack")
    x = sl[findfirst(x -> (x.period, x.variable, x.bound) == (2, "cap:emissions", :upper),
                     eachrow(sl)), :]
    return x.slack - x.multiplier - x.switch
end

"The fit of total CO2 at 1.0005 of the benchmark, sd 1e-4 of it, beyond a cap at 1.0002."
function pk_fit(s; notes = ())
    mm = pk_build(carbon = :ets, ets_clearing = :auxiliary, ets_row_scale = s)
    dy = dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 1.0002PK_E : 10PK_E)
    sp = BaselineSpec(; instruments = PK_IE, frame = :none, uncertainty = :none,
                      targets = [Target(readout = PK_CO2, periods = 2:2, values = 1.0005PK_E,
                                        sd = 1e-4PK_E)])
    f = test_warns(() -> fit_baseline(sp, mm, dy), PK_NOFRAME, (:info, PK_KINK), notes...;
                   min_level = Test.Logging.Info)
    return f, mm, dy
end

@testset "ets_row_scale: refused off a positive finite factor to its limit, inert off a row" begin
    for s in (0.0, -1.0, Inf, NaN)
        @test pk_msg(() -> build(PK_D, ModelOptions(carbon = :ets, ets_clearing = :auxiliary,
                                                    ets_row_scale = s))) ==
              "ets_row_scale = $s multiplies the cap rows of ets_clearing = :auxiliary; give a \
              positive finite factor, 1 to leave them as built"
    end
    @test pk_msg(() -> build(PK_D, ModelOptions(carbon = :ets, ets_clearing = :auxiliary,
                                                ets_row_scale = 1e9))) ==
          "ets_row_scale = 1.0e9 is above ETS_ROW_SCALE_MAX = 1.0e8: a cap row that heavy \
          outweighs the model's other rows in the solver's stopping test, and the benchmark no \
          longer solves; give at most that"
    for (o, why) in (((;), "carbon = :none builds"), ((carbon = :tax,), "carbon = :tax builds"),
                     ((carbon = :ets,), "ets_clearing = :secant builds"))
        test_warns(() -> build(PK_D, ModelOptions(; o..., ets_row_scale = 100.0)),
                   Regex("^ets_row_scale scales the cap rows of ets_clearing = :auxiliary, \
                          which $why none; the value is inert\$"); allow = AUTO_EMISSIONS)
    end
end

@testset "a scaled cap row: the unscaled equilibrium to solver tolerance, slack in its units" begin
    single = ((carbon = :ets, ets_clearing = :auxiliary),
              (ets_cap = t -> t == 2 ? 0.95PK_E : t == 3 ? 1.5PK_E : 10PK_E,))
    segs = ((carbon = :ets, ets_clearing = :auxiliary, carbon_hh = true,
             household_emissions = :fuel, ets_segments = PK_SEGS),
            (ets_segment_cap = (n, t) -> (t == 2 ? 0.95 : t == 3 ? 1.5 : 10) * pk_base(n),))
    for (o, k) in (single, segs)
        dy = dynoff(; n_periods = 3, sector_accounts = true, k...)
        go(s) = (mm = pk_build(; o..., ets_row_scale = s);
                 (mm, run_dynamics(mm, dy; bounds = true)))
        m0, r0 = go(1.0)
        sl0 = metadata(r0.bounds, "slack")
        for s in (1e2, 1e4, 1e8)
            m1, r1 = go(s)
            # measured at most 3.5e-13 in the prices and 2.2e-11 in the frames at 1e2 to 1e8
            P0, P1 = m0.m[:ETSP], m1.m[:ETSP]
            seg = haskey(o, :ets_segments)
            p0 = seg ? [value(P0[g.name]) for g in PK_SEGS] : [value(P0)]
            p1 = seg ? [value(P1[g.name]) for g in PK_SEGS] : [value(P1)]
            # the last period's slack cap prices at zero, so the gap is against the start
            @test maximum(abs.(p1 .- p0)) < 1e-11 * max(maximum(p0), ETSP_START)
            for f in (:agg, :regional, :sectoral)
                a, b = getproperty(r1, f), getproperty(r0, f)
                for c in names(b)
                    eltype(b[!, c]) <: AbstractFloat || continue
                    @test maximum(abs.(a[!, c] .- b[!, c])) <=
                          1e-9 * max(maximum(abs, b[!, c]), 1e-300)
                end
            end
            # the slack record keeps its units: the slack cap of period 3, the price on period 2
            sl1 = metadata(r1.bounds, "slack")
            for (a, b) in zip(eachrow(sl1), eachrow(sl0))
                @test (a.period, a.variable) == (b.period, b.variable)
                startswith(a.variable, "cap:emissions") || continue
                @test abs(a.slack - b.slack) <= 1e-9 && abs(a.multiplier - b.multiplier) <= 1e-9
                a.period == 3 && @test a.slack > 0.1
            end
        end
    end
end

@testset "a target beyond a permit cap: certified from its slack at ets_row_scale = 1e4" begin
    f, mm, dy = pk_fit(1e4)
    k = f.kink
    @test f.status === :converged && isempty(f.shortfalls)
    @test k.bound == (2, "cap:emissions", :upper) && k.placed === :slack
    # measured 5 Jacobians and 80 runs, p 0.0345457; unscaled 13 and 204 from the columns
    @test f.iterations <= 7 && f.evaluations <= 102 && all(==(0), k.gains)
    # the cap's distance falls through the kink over a column step: 5.7e-8, 9.7e-13, -2.7e-8
    phi = [pk_phi(f, mm, dy, f.p .+ o * 1e-5) for o in (-1, 0, 1)]
    @test phi[1] > abs(phi[2]) * 1e3 && -phi[3] > abs(phi[2]) * 1e3
    # unscaled, the price on the cap sits under its noise: the columns, and the note names the scale
    hint = (:info, Regex("^fit_baseline: the fit converged on a kink, .+; certified from " *
                         "the columns, the permit price under its noise on the cap: " *
                         "ets_row_scale holds the cap row tighter, 1e4 on the shipped table, " *
                         "for its slack\$"))
    c, _, _ = pk_fit(1.0; notes = (hint,))
    @test c.kink.placed === :columns
    # measured 2.6e-12 apart in p at 1e4 and 1e8; unscaled the cap row is met to 5e-7 only
    @test abs(only(c.p) - only(f.p)) > 1e-5
end
