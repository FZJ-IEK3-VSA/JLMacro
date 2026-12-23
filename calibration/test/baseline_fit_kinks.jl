@isdefined(BA_I1) || include(joinpath(@__DIR__, "baseline_fit_accept_setup.jl"))

# the joint estimator at run bounds: output, permit and growth caps, the unemployment floor
const BA_D1 = load_data(datadir("small_one_region"))
const BA_S5 = BA_D1.sectors[5]
const BA_MC = build(BA_D1, ModelOptions(cap_sectors = :all))
const BA_YC = dynoff(n_periods = 3, caps = (s, t) -> s == BA_S5 && t >= 2 ? 1.01 : Inf)
const BA_TC = [Target(readout = readout(:sectoral, :output; sector = BA_S5), periods = 2:3,
                      values = 1.02)]
const BA_IC = [Instrument(driver = :phil, sector = BA_S5, across = :common, prior_sd = 0.05)]
const BA_CAPPED = ba_missed(["output, $BA_S5, period $t" => "-9800.0" for t in 2:3],
                            ", and run bounds active at the solution: \
                            $(join(["cap:output[$BA_S5] in period $t at its upper" for t in 2:3],
                                   ", "))")
const BA_CAPPED_HELD = ba_missed(["output, $BA_S5, period $t" => "-9800.0" for t in 2:3],
                                 ", and run bounds active at the solution: \
                                 $(join(["cap:output[$BA_S5] in period $t at its upper"
                                         for t in 2:3], ", "))"; held = true)
const BA_KINKED = "fit_baseline: the fit converged on a kink, cap:output[$BA_S5] in period 2 at \
    its upper switching at the solution; fit.identification holds the piece with it active, \
    fit.kink the other"
const BA_NOSCALE =
    r"^frame = :none: no scale index follows the fitted paths; the growth check refuses the fitted paths, and fit.growth_refusal holds why: "
const BA_SCALELESS =
    r"the growth frame sets the scale indices, which baseline_scale = false does not build; build with ModelOptions\(baseline_scale = true\), or do not frame$"
const BA_NOFRAME = Regex(BA_NOSCALE.pattern * BA_SCALELESS.pattern)

"The phil path at which the cap on BA_S5 starts to bind in period 2, by bisection."
function ba_edge(ds)
    on(p) = (r = run_dynamics(deepcopy(BA_MC), baseline_dyn(ds, BA_YC, [p]); bounds = true);
             any((r.bounds.period .== 2) .& (r.bounds.variable .== "cap:output[$BA_S5]")))
    lo, hi = 0.0, 0.06
    for _ in 1:50
        m = (lo + hi) / 2
        on(m) ? (hi = m) : (lo = m)
    end
    return hi
end

"A capped fit's records, its warnings and the kink's info line asserted."
ba_capped(nm, ins) = test_warns(() -> ba_fit(nm, ba_spec(ins, BA_TC; frame = :none,
                                                         on_miss = :report), BA_MC, BA_YC),
                                ba_whole(BA_FALLS * BA_CAPPED), BA_NOFRAME,
                                (:info, ba_whole(BA_KINKED)); min_level = Test.Logging.Info)

@testset "a target beyond an output cap: converged on its kink, by on_miss" begin
    f = ba_capped("beyond an output cap", BA_IC)
    @test f.status === :converged && f.converged && !f.met && f.shortfalls == [BA_CAPPED]
    # measured 5 Jacobians and 131 runs
    @test f.iterations <= 7 && f.evaluations <= 162
    # the output sits on its cap of 1.01: measured to rounding
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9
    # measured 2.08e-7 past the kink at 0.0310741, on the capped side
    @test 0 < f.p[1] - ba_edge(f.design) < 1e-6
    k = f.kink
    @test k.bound == (2, "cap:output[$BA_S5]", :upper) && k.n == [1.0] && k.side == [1]
    # measured 3.5e-9
    @test k.slope_noise < 1e-8
    @test f.run_bounds == DataFrame(period = [2, 3], variable = "cap:output[$BA_S5]",
                                    bound = :upper)
    @test f.columns.side == [:one_sided] && f.columns.status == [:ok]
    @test f.kinks[:, [:period, :variable, :bound]] ==
          DataFrame(period = 2, variable = "cap:output[$BA_S5]", bound = :upper)
    @test "  kink at the solution: cap:output[$BA_S5] in period 2 at its upper, normal 1.0 \
        \"phil #1, periods 2-3\", gain on piece A 0.0, on piece B 0.0, certified within slope \
        noise 3.5e-9" in split(sprint(show, MIME"text/plain"(), f), '\n')
    @test ba_msg(() -> fit_baseline(ba_spec(BA_IC, BA_TC; frame = :none), BA_MC, BA_YC)) ==
          BA_FALLS * BA_CAPPED * BA_KEEP
end

@testset "a target beyond an output cap, held as an equality: its kink certified at the edge" begin
    sp = ba_spec(BA_IC, BA_TC; frame = :none, on_miss = :report, exact_rows = :constrained)
    f = test_warns(() -> ba_fit("beyond an output cap, held", sp, BA_MC, BA_YC),
                   ba_whole(BA_FALLS * BA_CAPPED_HELD), BA_NOFRAME, (:info, ba_whole(BA_KINKED));
                   min_level = Test.Logging.Info)
    @test f.status === :converged && f.kink.bound == (2, "cap:output[$BA_S5]", :upper)
    # least prior on the cap: its edge, 1.0e-10 past it (weighted: 2.08e-7); 11 Jacobians, 130 runs
    @test 0 < f.p[1] - ba_edge(f.design) < 1e-8 && f.iterations <= 14 && f.evaluations <= 167
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9 && all(==(0), f.kink.gains)
end

const BA_CAPPED3 = ba_missed(["output, $BA_S5, period $t" => "-9800.0" for t in 2:3],
                             ", and run bounds active at the solution: cap:output[$BA_S5] in \
                             period 3 at its upper")

@testset "a target beyond an output cap, two instruments: converged on its kink" begin
    ins = [BA_IC; Instrument(driver = :phik, sector = BA_S5, across = :common, prior_sd = 0.05)]
    f = test_warns(() -> ba_fit("beyond an output cap, two", ba_spec(ins, BA_TC; frame = :none,
                                                                       on_miss = :report),
                                BA_MC, BA_YC),
                   ba_whole(BA_FALLS * BA_CAPPED3), BA_NOFRAME, (:info, ba_whole(BA_KINKED));
                   min_level = Test.Logging.Info)
    @test f.status === :converged && f.converged && f.shortfalls == [BA_CAPPED3]
    # measured 6 Jacobians and 152 runs
    @test f.iterations <= 8 && f.evaluations <= 177
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9
    k = f.kink
    @test k.bound == (2, "cap:output[$BA_S5]", :upper) && k.side == [1, 1]
    # the normal is the combination the free piece identifies: 0.418, 0.908 measured
    cm = k.identification_off.combinations
    l = only(cm.loadings[cm.share .> WEAK_SHARE])
    @test abs(dot(k.n, l) / norm(l)) > 1 - 1e-6 && all(>(0), k.n)
    # measured gains 6.1e-4 and 1.8e-4, slope noise 1.0e-8
    @test all(g -> 0 <= g < 1e-2, k.gains) && k.slope_noise < 1e-7
end

const BA_S3 = BA_D1.sectors[3]
ba_caps(ss) = dynoff(n_periods = 3, caps = (s, t) -> s in ss && t == 2 ? 1.01 : Inf)
ba_beyond(ss) = [Target(readout = readout(:sectoral, :output; sector = s), periods = 2:2,
                        values = 1.02, sd = 0.005) for s in ss]
const BA_I2 = [Instrument(driver = :phil, sector = s, across = :common, prior_sd = 0.05)
               for s in (BA_S5, BA_S3)]

@testset "a target with an sd beyond an output cap: the least prior on its kink, met" begin
    f = test_warns(() -> ba_fit("beyond a cap, with an sd", ba_spec(BA_I2, ba_beyond([BA_S5]);
                                                                     frame = :none),
                                BA_MC, ba_caps([BA_S5])),
                   BA_NOFRAME, (:info, ba_whole(BA_KINKED)); min_level = Test.Logging.Info)
    # the columns' stencils span the kink: its pieces tell them, and no shortfall names them
    @test f.status === :converged && f.converged && isempty(f.shortfalls)
    # measured 5 Jacobians and 87 runs: each crossing trial steps in the cap's pieces
    @test f.iterations <= 8 && f.evaluations <= 121
    @test abs(only(f.targets.fitted) - 1.01) < 1e-9
    k = f.kink
    @test k.bound == (2, "cap:output[$BA_S5]", :upper)
    # equal prior sds: the least prior on the surface lies along its normal; 0.9988, -0.0491
    @test abs(dot(f.p, k.n)) / norm(f.p) > 1 - 1e-6
    # measured gains 7.2e-12 and 3.9e-13
    @test all(g -> 0 <= g < 1e-8, k.gains)
    # bisected: measured 6 Jacobians, 208 runs, p off by 2.4e-11, the objective lower by 5.9e-10
    sp = ba_spec(BA_I2, ba_beyond([BA_S5]); frame = :none, crossed_trials = :bisected)
    b = test_warns(() -> ba_fit("beyond a cap, with an sd, bisected", sp, BA_MC,
                                ba_caps([BA_S5])),
                   BA_NOFRAME, (:info, ba_whole(BA_KINKED)); min_level = Test.Logging.Info)
    @test b.status === :converged && b.kink.bound == k.bound
    @test b.iterations <= 8 && b.evaluations <= 272 && norm(b.p .- f.p) < 1e-5
    @test b.objective <= f.objective && abs(dot(b.p, b.kink.n)) / norm(b.p) > 1 - 1e-6
end

const BA_CORNER = [(2, "cap:output[$s]", :upper) for s in (BA_S3, BA_S5)]

@testset "targets beyond two output caps: converged on the corner where both switch" begin
    f = test_warns(() -> ba_fit("beyond two caps", ba_spec(BA_I2, ba_beyond([BA_S5, BA_S3]);
                                                           frame = :none, uncertainty = :draws,
                                                           draws_run = 10),
                                BA_MC, ba_caps([BA_S5, BA_S3])),
                   BA_NOFRAME,
                   (:info, ba_whole("fit_baseline: the fit converged on a kink, \
                    $(_bd_bound(BA_CORNER)) switching at the solution; fit.identification holds \
                    the piece with them all active, fit.kink the others"));
                   min_level = Test.Logging.Info)
    # the columns kinked across both caps are told by the corner's pieces
    @test f.status === :converged && f.converged && isempty(f.shortfalls)
    # measured 5 Jacobians, 126 runs; the objective 8.681944
    @test f.iterations <= 8 && f.evaluations <= 176 && f.objective < 8.68195
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9
    k = f.kink
    @test k.bound == BA_CORNER && size(k.n) == (2, 2) && size(k.side) == size(k.gap) == (2, 2)
    @test k.on == BitMatrix([0 1 0 1; 0 0 1 1]) && all(g -> 0 <= g < 1e-8, k.gains)
    # each normal along its own cap's parameter: measured 0.994 and 0.999
    @test all(norm.(eachcol(k.n)) .≈ 1) && k.n[2, 1] > 0.99 && k.n[1, 2] > 0.99
    # identification on the piece where both caps bind: neither parameter moves a target
    @test length(k.identification_off) == 3 && all(iszero, f.identification.parameters.share)
    lines = split(sprint(show, MIME"text/plain"(), f), '\n')
    @test any(startswith("  kink at the solution: $(_bd_bound(BA_CORNER)), normals "), lines)
    @test any(endswith(", gains on its 4 pieces 0.0, 0.0, 0.0, 0.0, certified within slope \
        noise $(_bd_n(k.slope_noise))"), lines)
    # draws on the piece where both caps bind: the prior's alone, the leavers told apart
    d = f.draws
    @test d.piece == BA_CORNER && d.free == 2 && d.usable == 10
    @test d.distance_stay < 1e-6 && (d.leaving == 0 || d.distance_leave > 1)
    @test any(startswith("draws: 1000 from the first-order posterior on the piece where \
        cap:output[$BA_S3] in period 2 is at its upper, cap:output[$BA_S5] in period 2 is at its \
        upper, on a free subspace of dimension 2"), fit_report(f).notes)
end

# import prices on the one-region table: runs from a log growth of 0.11 a period fail
const BA_M1 = build(BA_D1, ModelOptions())
const BA_Y1T = dynoff(n_periods = 3, solve_continuation = :none)
const BA_GW = readout(:regional, :gdp; region = :all)
const BA_IP = [Instrument(driver = :pwm, region = :all, across = :common, prior_sd = 1.0)]
const BA_VP = only(ba_reads(BA_IP, [BA_GW], [0.1]; mm = BA_M1, dyn = BA_Y1T, frame = :none))

"The truncation case's spec: product read at a log growth of 0.1, sd relative."
ba_trunc(sd; kw...) = ba_spec(BA_IP, [Target(; readout = BA_GW, periods = 2:3, values = BA_VP, sd,
                                             sd_kind = :relative)]; frame = :none, kw...)

@testset "trials that truncate: rejected, and the fit goes on" begin
    f = test_warns(() -> ba_fit("truncating trials, sd 1e-4", ba_trunc(1e-4), BA_M1, BA_Y1T),
                   BA_NOFRAME)
    @test f.status === :converged && f.met
    # measured: four trials fail, then the fit reaches 0.1 within 4.7e-8
    @test count(isnan, f.trace.objective) == 4 && !any(f.trace.accepted[isnan.(f.trace.objective)])
    @test abs(f.p[1] - 0.1) < 1e-6
    @test any(startswith("period 2: SLOW_PROGRESS"), f.logs.message)
end

@testset "trials that truncate under exact targets: the step shortens until a run solves" begin
    f = test_warns(() -> ba_fit("truncating trials, exact", ba_trunc(0.0), BA_M1, BA_Y1T),
                   BA_NOFRAME)
    # measured: 6 Jacobians, 25 runs, four trials fail, then 0.1 within 6.7e-12
    @test f.status === :converged && f.met
    @test count(isnan, f.trace.objective) == 4 && !any(f.trace.accepted[isnan.(f.trace.objective)])
    @test abs(f.p[1] - 0.1) < 1e-10
end

@testset "a start whose run fails: refused under either on_miss" begin
    for om in (:refuse, :report)
        @test ba_msg(() -> fit_baseline(ba_trunc(1e-4; on_miss = om), BA_M1, BA_Y1T;
                                        start = [0.12])) == "fit_baseline: the run at the start \
            is not usable: period 2 ends SLOW_PROGRESS; give a start whose run solves every period"
    end
end

const BA_I3 = [BA_I2; Instrument(driver = :phil, sector = BA_D1.sectors[1], across = :common,
                                 prior_sd = 0.05)]
const BA_O1 = readout(:sectoral, :output; sector = BA_D1.sectors[1])
# the first sector's output where the two caps' corner fit puts the others, its own path at 0.01
const BA_V1 = ba_reads(BA_I3, [BA_O1], [0.032350230801201744, 0.025657786415830535, 0.01];
                       mm = BA_MC, dyn = ba_caps([BA_S5, BA_S3]), frame = :none)[1][1]

@testset "targets beyond two output caps beside an exact target: certified from the slacks" begin
    tg = [ba_beyond([BA_S5, BA_S3]); Target(readout = BA_O1, periods = 2:2, values = BA_V1)]
    sp(kp; kw...) = ba_spec(BA_I3, tg; frame = :none, kink_pieces = kp, on_miss = :report, kw...)
    fs = map((:weighted, :constrained)) do ex
        f = test_warns(() -> ba_fit("two caps beside an exact target, $ex",
                                    sp(:slacks; exact_rows = ex), BA_MC, ba_caps([BA_S5, BA_S3])),
                       BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)
        # measured 5 Jacobians and 286 runs either way; the exact row met to 5.8e-11
        @test f.status === :converged && isempty(f.shortfalls) && f.kink.placed === :slack
        @test f.iterations <= 7 && f.evaluations <= 362
        @test abs(f.targets.fitted[end] - BA_V1) < 1e-9
        # the second cap switches; the first is held on, its rationing tax off zero
        @test f.kink.bound == (2, "cap:output[$BA_S3]", :upper) &&
              all(g -> abs(g) < 1e-8, f.kink.gains)
        @test (2, "cap:output[$BA_S5]", :upper) in zip(f.run_bounds.period,
                                                       f.run_bounds.variable, f.run_bounds.bound)
        f
    end
    # measured: the two solutions 3.2e-11 apart
    @test norm(fs[1].p .- fs[2].p) < 1e-8
    # from the columns: a fan of both caps' surfaces in the slack record goes to the slacks
    for (ex, fx) in zip((:weighted, :constrained), fs)
        c = test_warns(() -> ba_fit("two caps beside an exact target, columns, $ex",
                                    sp(:columns; exact_rows = ex), BA_MC,
                                    ba_caps([BA_S5, BA_S3])),
                       BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)
        @test c.status === :converged && isempty(c.shortfalls) && c.kink.placed === :slack
        # measured 5 Jacobians and 286 runs; the columns alone stopped at max_iter = 30
        @test c.iterations <= 7 && c.evaluations <= 362 && norm(c.p .- fx.p) < 1e-8
    end
end

# the third instrument free: the exact row costs the corner of the two caps nothing
const BA_I3W = [BA_I2; Instrument(driver = :phil, sector = BA_D1.sectors[1], across = :common,
                                  prior_sd = 10.0)]
const BA_CORNER2 = [(2, "cap:output[$s]", :upper) for s in (BA_S3, BA_S5)]

@testset "targets beyond two output caps and an exact target: the corner on the exact row" begin
    tg = [ba_beyond([BA_S5, BA_S3]); Target(readout = BA_O1, periods = 2:2, values = BA_V1)]
    for ex in (:weighted, :constrained)
        sp = ba_spec(BA_I3W, tg; frame = :none, kink_pieces = :slacks, exact_rows = ex)
        f = test_warns(() -> ba_fit("corner beside an exact target, $ex", sp, BA_MC,
                                    ba_caps([BA_S5, BA_S3])),
                       BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)
        # measured 11 Jacobians; 583 runs weighted, 488 held; the exact row met to 2.2e-11
        @test f.status === :converged && f.met && f.kink.placed === :slack
        @test f.iterations <= 13 && f.evaluations <= 680
        @test abs(f.targets.fitted[end] - BA_V1) <= f.design.spec.hard_sd * abs(BA_V1)
        @test f.kink.bound == BA_CORNER2 && all(g -> abs(g) < 1e-8, f.kink.gains)
        # the soft targets on the caps, the corner of the fit without the exact row
        @test maximum(abs, f.targets.fitted[1:2] .- 1.01) < 1e-9
    end
end

const BA_E = sum(BA_D.co2)
const BA_CO2 = readout(:sectoral, :co2; sector = :all)
const BA_IE = [Instrument(driver = :phil, region = BA_A, across = :common, prior_sd = 0.05)]

"A build of the small table under a permit cap of the auxiliary clearing, options kw."
ba_ets(; kw...) = test_warns(() -> build(BA_D, ModelOptions(; carbon = :ets,
                                                             ets_clearing = :auxiliary, kw...));
                             allow = AUTO_EMISSIONS)

"The fit of total CO2 at 1.0005 of the benchmark, sd 1e-4 of it, under mm and dy."
ba_co2(name, mm, dy) = test_warns(() -> ba_fit(name, ba_spec(BA_IE, [Target(readout = BA_CO2,
                                      periods = 2:2, values = 1.0005BA_E, sd = 1e-4BA_E)];
                                      frame = :none), mm, dy),
                                  BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)

@testset "a target with an sd beyond a permit cap: its kink certified from the cap's slack" begin
    f = ba_co2("beyond a permit cap", ba_ets(),
               dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 1.0002BA_E : 10BA_E))
    @test f.status === :converged && isempty(f.shortfalls)
    k = f.kink
    # the price on the cap is under its noise over a step (-4.70e-7, -2.55e-7, -4.13e-7)
    @test k.bound == (2, "cap:emissions", :upper) && k.placed === :columns && k.n == [1.0]
    # measured 13 Jacobians and 204 runs, p 0.0346334
    @test f.iterations <= 15 && f.evaluations <= 223 && all(==(0), k.gains)
end

@testset "a target beyond the secant's permit cap: certified from the price's slack row" begin
    mm = ba_ets(; ets_clearing = :secant)
    dy = dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 1.0002BA_E : 10BA_E,
                ets_rtol = ETS_RTOL_FIT)
    sp = ba_spec(BA_IE, [Target(readout = BA_CO2, periods = 2:2, values = 1.0005BA_E,
                                sd = 1e-4BA_E)]; frame = :none)
    slow = (:info, r"^baseline spec: at the fit tolerance the secant re-solves each period")
    f = test_warns(() -> ba_fit("beyond the secant's permit cap", sp, mm, dy), BA_NOFRAME,
                   (:info, BA_KINK); allow = (slow,), min_level = Test.Logging.Info)
    k = f.kink
    @test f.status === :converged && isempty(f.shortfalls)
    @test k.bound == (2, "cap:emissions", :upper) && k.placed === :slack && k.n == [1.0]
    # measured 6 Jacobians and 76 runs, p 0.03454562; the scaled cap row's fit 3.6e-8 off it
    @test f.iterations <= 8 && f.evaluations <= 93 && abs(only(f.p) - 0.0345456) < 1e-6
    # the multiplier, the price's cut in emissions over the cap, continues the slack's line
    phi(q) = (r = run_dynamics(deepcopy(mm), baseline_dyn(f.design, dy, [q]); bounds = true);
              sl = metadata(r.bounds, "slack");
              x = sl[findfirst(x -> (x.period, x.variable) == (2, "cap:emissions"),
                               eachrow(sl)), :];
              (x.slack - x.multiplier, x.multiplier))
    (a, ma), (b, mb) = phi(only(f.p) - 1e-5), phi(only(f.p) + 1e-5)
    # measured 5.7e-8 and -5.2e-8: the slopes either side within a fifth of each other
    @test ma == 0 && mb > 0 && a > 0 > b && abs(a + b) < 0.2 * a
end

@testset "a target with an sd beyond a segment's permit cap: certified from its slack" begin
    S = BA_D.sectors
    ind = [s for s in S if !startswith(s, "RoW") && occursin(r":g[23]$", s)]
    oth = filter(s -> !startswith(s, "RoW") && !(s in ind), S)
    base(n) = sum(BA_D.co2[indexin(n == "industry" ? ind : oth, S)])
    mm = ba_ets(; ets_segments = [EtsSegment("industry"; sectors = ind),
                                  EtsSegment("other"; sectors = oth)])
    dy = dynoff(n_periods = 3,
                ets_segment_cap = (n, t) -> (t >= 2 && n == "industry" ? 1.0002 : 10) * base(n))
    f = ba_co2("beyond a segment's permit cap", mm, dy)
    @test f.status === :converged && isempty(f.shortfalls)
    k = f.kink
    @test k.bound == (2, "cap:emissions[industry]", :upper) && k.placed === :slack
    # measured 7 Jacobians and 89 runs, p 4.709e-4
    @test f.iterations <= 9 && f.evaluations <= 112 && all(==(0), k.gains)
end

@testset "a target with an sd below the unemployment floor: certified from the rate's slack" begin
    R = only(BA_D1.regions)
    mm = build(BA_D1, ModelOptions(ur_floor = 0.045, baseline_scale = true))
    ins = [Instrument(driver = :wint, region = R, across = :common, prior_sd = 0.05)]
    tg = [Target(readout = readout(:regional, :unemployment; region = R), periods = 2:2,
                 values = 0.040, sd = 0.002)]
    f = test_warns(() -> ba_fit("below the unemployment floor", ba_spec(ins, tg; frame = :none),
                                mm, dynoff(n_periods = 3)),
                   r"^frame = :none: no scale index follows the fitted paths; fit.growth holds",
                   (:info, BA_KINK);
                   allow = (r"^capital_consumption = :replacement finds no cfc0 for ",),
                   min_level = Test.Logging.Info)
    @test f.status === :converged && isempty(f.shortfalls)
    @test abs(only(f.targets.fitted) - 0.045) < 1e-12
    k = f.kink
    @test k.bound == (2, "UR[$R]", :lower) && k.placed === :slack && k.n == [-1.0]
    # measured 11 Jacobians and 151 runs, p -0.0210613
    @test f.iterations <= 13 && f.evaluations <= 183 && all(==(0), k.gains)
end

"Output caps on BA_S5 in periods 2:T, each period's target beyond its cap and its own phil."
function ba_periods(T)
    dy = dynoff(n_periods = T, caps = (s, t) -> s == BA_S5 && t >= 2 ? 1.01 : Inf)
    ro = readout(:sectoral, :output; sector = BA_S5)
    tg = [Target(readout = ro, periods = t:t, values = 1.02, sd = 0.005) for t in 2:T]
    ins = [Instrument(driver = :phil, sector = BA_S5, periods = t:t, across = :common,
                      prior_sd = 0.05) for t in 2:T]
    return ba_spec(ins, tg; frame = :none), dy
end

@testset "targets beyond four output caps, one per period: the active set's corner" begin
    sp, dy = ba_periods(5)
    f = test_warns(() -> ba_fit("beyond four caps", sp, BA_MC, dy), BA_NOFRAME,
                   (:info, BA_KINK); min_level = Test.Logging.Info)
    k = f.kink
    # each period's own phil moves its output and the later ones', so each cap binds at its own
    @test f.status === :converged && isempty(f.shortfalls)
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9
    @test k.bound == [(t, "cap:output[$BA_S5]", :upper) for t in 2:5] && k.placed === :slack
    # home and one piece across each cap: 5 pieces of 5 runs, against 16 of the enumeration
    @test size(k.on) == (4, 5) && all(==(0), k.gains)
    # measured gain bound 1.3e-11 within its noise 8.2e-10, shares 0.918 to 0.999
    @test k.kkt.gain <= k.kkt.fake && all(x -> 0 < x < 1, k.kkt.theta)
    # measured 9 Jacobians and 499 runs, p₁ 0.0310741
    @test f.iterations <= 11 && f.evaluations <= 553 && abs(f.p[1] - 0.0310741) < 1e-6
end

@testset "targets beyond six output caps: pieces about the corner the shares lean to" begin
    sp, dy = ba_periods(7)
    f = test_warns(() -> ba_fit("beyond six caps", sp, BA_MC, dy), BA_NOFRAME,
                   (:info, BA_KINK); min_level = Test.Logging.Info)
    k = f.kink
    @test f.status === :converged && isempty(f.shortfalls)
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9
    @test k.bound == [(t, "cap:output[$BA_S5]", :upper) for t in 2:7] && k.placed === :slack
    # p's corner and its six flips, then every cap on and its six flips: 14 pieces
    @test size(k.on) == (6, 14) && all(==(0), k.gains) && any(all, eachcol(k.on))
    # measured gain bound 9.1e-26, shares 0.910 to 0.9998 on the caps' side
    @test k.kkt.gain <= k.kkt.fake && all(x -> 0.9 < x < 1, k.kkt.theta)
    # measured 8 Jacobians and 728 runs, p₁ 0.0310741
    @test f.iterations <= 10 && f.evaluations <= 804 && abs(f.p[1] - 0.0310741) < 1e-6
end

const BA_S4 = BA_D1.sectors[2:5]

@testset "targets beyond four sectors' output caps, each its own phil: certified" begin
    ins = [Instrument(driver = :phil, sector = s, across = :common, prior_sd = 0.05)
           for s in BA_S4]
    f = test_warns(() -> ba_fit("beyond four sectors' caps", ba_spec(ins, ba_beyond(BA_S4);
                                                                     frame = :none),
                                BA_MC, ba_caps(BA_S4)),
                   BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)
    k = f.kink
    # shared factor markets: three caps on their edges, the fourth's rationing tax 0.0044
    @test f.status === :converged && isempty(f.shortfalls)
    @test maximum(abs, f.targets.fitted .- 1.01) < 1e-9
    @test k.bound == [(2, "cap:output[$s]", :upper) for s in BA_S4[1:3]] && k.placed === :slack
    @test (2, "cap:output[$(BA_S4[4])]", :upper) in zip(f.run_bounds.period,
                                                        f.run_bounds.variable, f.run_bounds.bound)
    # measured 15 Jacobians, 668 runs, 16.987257; the largest gain's piece first: 30, 1084, 17.0999
    @test f.iterations <= 17 && f.evaluations <= 746 && f.objective < 16.9873
end

# Leontief value added, sector capital and a capital productivity that outgrows labour
const BA_ML = build(BA_D1, ModelOptions(sigma_kl = 0.0, capital_market = :sectoral,
                                       labour_mobility = :cet, esub_lab_cet = 0.2))

"A run's slack row of `v` in period t under design ds at phik path p: slack, multiplier, φ."
function ba_zero(ds, dy, p, t, v)
    r = run_dynamics(deepcopy(BA_ML), baseline_dyn(ds, dy, [p]); bounds = true)
    sl = metadata(r.bounds, "slack")
    i = findfirst(x -> (x.period, x.variable) == (t, v), eachrow(sl))
    return i === nothing ? nothing :
           (sl.slack[i], sl.multiplier[i], sl.slack[i] - sl.multiplier[i] - sl.switch[i])
end

@testset "a target beyond a rental's zero bound: certified from the price's slack row" begin
    s = BA_D1.sectors[2]
    dy = dynoff(n_periods = 3)
    ins = [Instrument(driver = :phik, sector = s, across = :common, prior_sd = 0.05)]
    tg = [Target(readout = readout(:sectoral, :output; sector = s), periods = 3:3,
                 values = 1.1, sd = 0.01)]
    f = test_warns(() -> ba_fit("beyond a zero rental", ba_spec(ins, tg; frame = :none), BA_ML,
                                dy), BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)
    k = f.kink
    # past the point capital idles, its rental is zero and the output flat at its labour
    @test f.status === :converged && isempty(f.shortfalls)
    @test k.bound == (3, "PK[$s]", :lower) && k.placed === :slack
    # measured 6 Jacobians and 67 runs, p 0.0449103
    @test f.iterations <= 8 && f.evaluations <= 83 && abs(only(f.p) - 0.0449103) < 1e-6
    # the level over its benchmark, then the excess supply over the benchmark's: one line
    (a, ma, pa), (b, mb, pb) = (ba_zero(f.design, dy, only(f.p) + o, 3, "PK[$s]")
                                for o in (-1e-4, 1e-4))
    @test ma == 0 && a > 0 && b == 0 && mb > 0 && pa > 0 > pb
    # far from zero the price carries no row
    @test ba_zero(f.design, dy, 0.0, 3, "PK[$s]") === nothing
end

@testset "an activity shut at the solution and a good nobody buys: their zero rows" begin
    M = MPSGEModel()
    @sectors(M, begin
        X1
        X2
    end)
    @commodities(M, begin
        PY
        PL
        PZ
    end)
    @consumer(M, RA)
    # one good from labour at unit costs 1 and 3/2; the household holds a good it never buys
    @production(M, X1, [t = 0, s = 0], begin
        @output(PY, 2, t)
        @input(PL, 2, s)
    end)
    @production(M, X2, [t = 0, s = 0], begin
        @output(PY, 2, t)
        @input(PL, 3, s)
    end)
    @demand(M, RA, begin
        @final_demand(PY, 4)
        @endowment(PL, 4)
        @endowment(PZ, 3)
    end)
    fix(PL, 1.0)
    solve!(M)
    rows = Dict(n => (x, f) for (n, x, f) in _zero_rows(M))
    @test sort(collect(keys(rows))) == ["PZ", "X2"]
    # PATH's default tolerance: measured within 2.1e-7
    @test isapprox(value(M[:X1]), 2; atol = 1e-6) && isapprox(value(M[:PY]), 1; atol = 1e-6)
    # gross values: X2's output 2, PY's supply 2 + 2, PZ's endowment 3
    @test _zero_gross(M[:X2]) == 2 && _zero_gross(M[:PY]) == 4 && _zero_gross(M[:PZ]) == 3
    # X2's unit loss (3 - 2) / 2, PZ's whole endowment unsold, 3 / 3
    (x2, f2), (xz, fz) = rows["X2"], rows["PZ"]
    @test abs(x2) <= BOUND_ATOL && isapprox(f2, 1 / 2; atol = 1e-6)
    @test abs(xz) <= BOUND_ATOL && isapprox(fz, 1.0; atol = 1e-6)
end

@testset "the mean rental and return ratio floors: certified with the last rental's zero" begin
    R = BA_D1.regions[1]
    dy = dynoff(n_periods = 3, capital_accum = true, investment_closure = :returns,
                investment_allocation = :returns)
    ins = [Instrument(driver = :phik, region = R, across = :common, prior_sd = 0.5)]
    s0 = BA_D1.sectors[1]
    tg = [Target(readout = readout(:sectoral, :output; sector = s0), periods = 2:2,
                 values = 1.3, sd = 0.001)]
    f = test_warns(() -> ba_fit("the rental floors", ba_spec(ins, tg; frame = :none), BA_ML,
                                dy), BA_NOFRAME, (:info, BA_KINK); min_level = Test.Logging.Info)
    k = f.kink
    fl = [(2, "floor:mean_rental[$R]", :lower), (3, "floor:return_ratio[1]", :lower)]
    # the last sector's rental reaches zero, and with it the mean and the next period's ratio
    @test f.status === :converged && isempty(f.shortfalls)
    @test k.bound == (2, "PK[$s0]", :lower) && k.placed === :slack && fl ⊆ k.coincident
    # measured 13 Jacobians and 116 runs, p 0.1328546
    @test f.iterations <= 15 && f.evaluations <= 135 && abs(only(f.p) - 0.1328546) < 1e-6
    # each floor's row goes on past it, by the least excess supply of the rentals on zero
    for (t, v, _) in fl
        pa, pb = (last(ba_zero(f.design, dy, only(f.p) + o, t, v)) for o in (-1e-3, 1e-3))
        @test pa > 0 && pb < -1e-9
    end
    # period 3's investment activity goes to zero with the ratio: measured 7.2e-4, then 1.2e-9
    ia, ib = (first(ba_zero(f.design, dy, only(f.p) + o, 3, "IA")) for o in (-1e-3, 1e-3))
    @test ia > 1e-4 && 0 <= ib < 1e-8
end

@testset "five bounds switching in one column under an exact row: one surface to the columns" begin
    R, s0 = BA_D1.regions[1], BA_D1.sectors[1]
    dy = dynoff(n_periods = 3, capital_accum = true, investment_closure = :returns,
                investment_allocation = :returns)
    ins = [Instrument(driver = :phik, region = R, periods = t:t, across = :common,
                      prior_sd = 0.5) for t in 2:3]
    ro = readout(:sectoral, :output; sector = s0)
    tg = [Target(readout = ro, periods = 2:2, values = 1.3, sd = 0.001),
          Target(readout = ro, periods = 3:3, values = 1.05)]
    sp = ba_spec(ins, tg; frame = :none, exact_rows = :constrained)
    f = test_warns(() -> ba_fit("one surface to the columns", sp, BA_ML, dy), BA_NOFRAME,
                   (:info, BA_KINK); min_level = Test.Logging.Info)
    k = f.kink
    # the rental, the floors on it and the next period's rental all switch in column 1 alone
    @test f.status === :converged && f.met && k.placed === :columns
    @test k.bound == (2, "PK[$s0]", :lower) && length(k.coincident) == 4
    @test (3, "floor:return_ratio[1]", :lower) in k.coincident && nrow(f.kinks) == 5
    # measured 19 Jacobians and 275 runs, p 0.1328546 and -0.0327712
    @test f.iterations <= 21 && f.evaluations <= 278 && abs(f.p[1] - 0.1328546) < 1e-6
end

@testset "the 1e-9 floors in a run pressed by a productivity fall: bounds at a distance" begin
    o = ModelOptions(labour = LabourClosure(beta = 0, sigma = 1, wedge = :income_tax),
                     income_tax = 0.2, household = :rule, fiscal = :balanced,
                     fiscal_instrument = :income_tax, trade = :mrio, public_agents = :regional,
                     capital_market = :sectoral)
    least = Dict{String,Float64}()
    for ia in (:returns, :fixed)
        dy = dynoff(n_periods = 5, capital_accum = true, investment_closure = :returns,
                    investment_allocation = ia, phil = (s, t) -> t >= 2 ? 0.95 : 1.0)
        r = run_dynamics(build(BA_D, o), dy; bounds = true)
        @test nrow(r.agg) == 5
        for x in eachrow(metadata(r.bounds, "slack"))
            q = split(x.variable, "[")[1]
            least[q] = min(get(least, q, Inf), x.slack)
        end
    end
    fl = ["floor:$q" for q in ("taxed_income", "reported_taxed_income", "capital", "mean_rental",
                               "rental_weights", "return_ratio")]
    # each floor's distance is a slack row, the bound a slacks certificate places
    @test all(q -> 0 < least[q] < Inf, fl)
    # taxed income is rule income, a wage bill and capital income, at a positive price and scale
    @test least["floor:taxed_income"] >= least["floor:rule_income"] / 2
    # the largest rental is at least their mean, so the weights are at least its sector's capital
    @test least["floor:rental_weights"] >= minimum(filter(>(0), BA_D.kd0))
    # capital, mean rental and return ratio fall with investment: measured 0.989, 0.875, 0.920
    @test least["floor:capital"] > 0.9 && least["floor:return_ratio"] > 0.9
    @test least["floor:mean_rental"] > 0.8
end

@testset "a capital stock run down past zero: the run stops there, named" begin
    d, o = deepcopy(BA_D1), ModelOptions(capital_market = :sectoral)
    # the first good's investment cell 8e5 below zero, balanced by the largest consumption good
    b = argmax(d.cons0[:, 1])
    x = d.inv_r[1, 1] + 8e5
    d.inv_r[1, 1] -= x
    d.inv_r[b, 1] += x
    d.cons0[1, 1] += x
    d.cons0[b, 1] -= x
    pb = public_budgets(d, o)
    @test only(pb.di) ≈ 8e5
    # the stock as large as one year's investment, which a labour productivity fall stops
    dy = dynoff(n_periods = 8, depreciation = 0.3, capital_accum = true, capital_growth = :none,
                capital_base = only(pb.i), investment_closure = :returns, inv_return_elast = 8.0,
                investment_scale_base = :net, phil = (s, t) -> t >= 2 ? 0.4 : 1.0)
    R = d.regions[1]
    # measured stocks 1.25, 1.13, 0.658, 0.310, 0.0138 of benchmark: period 6 does not solve
    r = @test_logs((:warn, r"^period 6: the parameter continuation reached"),
                   # its sectors' stocks are the region's: the region alone is named
                   (:warn, Regex("^period 6: .+; it starts from a capital stock all but \
                                  exhausted, of $R at [0-9.e-]+ of its benchmark, too little")),
                   match_mode = :any, run_dynamics(build(d, o), dy))
    @test nrow(r.agg) == 5
    # a stock past zero stops the run before its period is built: measured -0.204
    @test_throws Regex("^period 4: the capital stock of $R is exhausted, -[0-9.e-]+ of its \
                        benchmark") run_dynamics(build(d, o), _with(dy; depreciation = 0.9))
end

show(stdout, BA_COST; allrows = true, summary = false, eltypes = false)
println()
