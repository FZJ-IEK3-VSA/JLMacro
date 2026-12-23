@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the joint estimator on example_small over four periods
const BF_D = load_data(datadir("example_small"))
const BF_A, BF_B = BF_D.regions[1], BF_D.regions[2]
const BF_SA, BF_SB = BF_D.sectors[sectors_in(BF_D, 1)], BF_D.sectors[sectors_in(BF_D, 2)]
const BF_MM = build(BF_D, ModelOptions(skills = true, baseline_scale = true))
const BF_DYN = dynoff(n_periods = 4)
const BF_GA = readout(:regional, :gdp; region = BF_A)
const BF_GB = readout(:regional, :gdp; region = BF_B)

"The refusal message of f, or nothing."
bf_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A spec of the built options: joint, serial, no uncertainty."
bf_spec(ins, tg; kw...) = BaselineSpec(; instruments = collect(Instrument, ins),
                                       targets = collect(Target, tg), uncertainty = :none, kw...)

"Exact targets on readouts `ros` over periods 2:T, valued as a run at p reads them."
function bf_targets(ins, ros, p; mm = BF_MM, dyn = BF_DYN, measured = nothing, kw...)
    T = dyn.n_periods
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in ros]
    ds = baseline_design(bf_spec(ins, tg; kw...), mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured), mm, dyn)
    return [Target(readout = ro, periods = 2:T, values = y[(T - 1) * (i - 1) .+ (1:(T - 1))])
            for (i, ro) in enumerate(ros)]
end

"A spec with fields replaced."
bf_with(sp; kw...) = BaselineSpec(; (f => get(kw, f, getfield(sp, f))
                                     for f in fieldnames(BaselineSpec))...)

"Fit on the fixture's build and horizon."
bf_fit(sp; mm = BF_MM, dyn = BF_DYN, kw...) = fit_baseline(sp, mm, dyn; kw...)

"The objective of a fit's design at p, from a run of its own."
function bf_objective(f, p; mm = BF_MM, dyn = BF_DYN)
    ds = f.design
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p);
                                       measured = f.measured), mm, dyn)
    return sum(abs2, [(y .- ds.targets.value) ./ ds.targets.sd; _bf_prior(ds, p)[1]])
end

"Each parameter's recovery error, the largest."
bf_err(f, p) = maximum(abs, f.p .- p)

"Readouts of a fit's design on a run of its returned dyn and measurement."
bf_rerun(f; mm = BF_MM) = baseline_read(f.design, run_dynamics(deepcopy(mm), f.dyn;
                                                                measured = f.measured), mm, f.dyn)

const BF_I1 = [Instrument(driver = :phil, region = BF_A, across = :common, prior_sd = 10.0),
               Instrument(driver = :lref, region = BF_B, profile = :piecewise, breaks = [3],
                          prior_sd = 10.0)]
const BF_P1 = [0.012, -0.007, 0.004]
const BF_T1 = bf_targets(BF_I1, [BF_GA, BF_GB], BF_P1)
const BF_F1 = bf_fit(bf_spec(BF_I1, BF_T1))

const BF_SHOW =
    r"^BaselineFit\n  status: converged\n  iterations: \d+, runs: \d+\n  objective: \S+\n  targets met: 6 of 6\n  exact targets met: 6 of 6\n  parameters on bounds: none$"

@testset "recovery: trend, piecewise, common and each, under :log" begin
    f = BF_F1
    @test f.status === :converged && f.converged && f.met && isempty(f.shortfalls)
    # measured: 3e-11
    @test bf_err(f, BF_P1) < 1e-7
    # every target exact, so the objective is the prior's at the truth: measured 2.1e-6
    @test f.objective < 5e-6
    @test f.targets.name == f.design.targets.name && all(f.targets.met) &&
          f.targets.fitted == f.targets.value .+ f.targets.miss
    @test f.parameters.value == f.p && f.parameters.start == zeros(3) &&
          all(==(:none), f.parameters.on_bound) && nrow(f.rows) == 0 && nrow(f.kinks) == 0
    @test size(f.jacobian) == (6, 3) && all(==(:central), f.columns.side) &&
          f.evaluations > nrow(f.trace) && f.growth.ok === true
    # the start's columns keep the noise their retries measured, the solution's their stencil's
    @test names(f.start_columns) == names(f.columns) && all(<(1e-6), f.start_columns.noise) &&
          all(<(1e-6), f.columns.noise) && f.start_jacobian != f.jacobian
    @test all(n -> n in names(f.columns), ["slope_forward", "slope_backward", "crossed"])
    # exact rows reach the solver with a positive noise level on each
    @test all(f.targets.exact) && all(>(0), f.noise.used) && f.noise.name == f.targets.name
    # the returned dyn and measurement run by hand read the fitted values bit for bit
    @test bf_rerun(f) == f.targets.fitted
    # forward differences at 1e-6 by hand against the central Jacobian
    y0 = bf_rerun(f)
    for j in 1:3
        q = copy(f.p)
        q[j] += 1e-6
        yf = baseline_read(f.design, run_dynamics(deepcopy(BF_MM), baseline_dyn(f.design, BF_DYN,
                                                                             q)), BF_MM, BF_DYN)
        s = (yf .- y0) ./ 1e-6
        @test maximum(abs, s .- f.jacobian[:, j]) <= 1e-4 * maximum(abs, f.jacobian[:, j])
    end
    @test occursin(BF_SHOW, sprint(show, f))
end

@testset "jacobian_updates = :broyden: the same stop in fewer runs on a smooth fit" begin
    f = BF_F1
    g = bf_fit(bf_spec(BF_I1, BF_T1; jacobian_updates = :broyden))
    @test f.design.spec.jacobian_updates === :none
    @test g.status === :converged && g.met && maximum(abs, g.p .- f.p) <= 1e-9
    # measured: 40 runs, 36 with updates
    @test g.evaluations < f.evaluations && g.iterations > f.iterations
    # the solution's columns by differences there, as the stop judged them
    @test all(==(:central), g.columns.side) && maximum(abs, g.jacobian .- f.jacobian) <=
                                                1e-6 * maximum(abs, f.jacobian)
    @test bf_msg(() -> bf_fit(bf_spec(BF_I1, BF_T1; jacobian_updates = :bad))) ==
          "baseline spec: unknown jacobian_updates :bad; pick from :none, :broyden"
end

@testset "runs a fit holds are not made again" begin
    ds, p = BF_F1.design, BF_F1.p
    cells = _bf_cells(ds, BF_MM)
    c, c2 = _bf_context(ds, BF_MM, BF_DYN), _bf_context(ds, BF_MM, BF_DYN)
    ev = first(_bf_eval(c, p, nothing))
    jf = _bf_jac(c, cells, p, ev, nothing, false, false)
    n = c.runs[]
    # central differences after forward ones at the same point and measurement: new runs only
    jc = _bf_jac(c, cells, p, ev, nothing, true, false; from = jf)
    j2 = _bf_jac(c2, cells, p, ev, nothing, true, false)
    @test jc.J == j2.J && isequal(jc.cols, j2.cols) && keys(jc.runs) == keys(j2.runs)
    @test c.runs[] - n == length(setdiff(keys(jc.runs), keys(jf.runs))) < c2.runs[]
    @test _bf_from(jf, p, (;)) === nothing && _bf_from(jf, p .+ 1e-3, nothing) === nothing
    # the fit's runs go on from runs held before each column's first period
    @test _bf_firsts(ds) == [2, 2, 3]
    # measured 112 period solves in 40 runs; 160 with every run from period 1
    @test BF_F1.period_solves <= 112 && BF_F1.evaluations <= 40
    # told period 3 first where two columns move period 2: the check finds it, every run whole
    cw = _bf_layered(_bf_context(ds, BF_MM, BF_DYN); firsts = [3, 3, 3])
    cr, c0 = _bf_layered(_bf_context(ds, BF_MM, BF_DYN)), _bf_context(ds, BF_MM, BF_DYN)
    e(x, q) = ((v, a) = _bf_eval(x, q, nothing); (v.y, v.ok, v.flags, v.why, a.res))
    same(a, b) = isequal(a[1:4], b[1:4]) && _bf_same(a[5], b[5])
    qs = [p, p .+ [1e-3, 0, 0], p .+ [0, 0, 1e-3]]
    @test all(q -> (x = e(c0, q); same(e(cw, q), x) && same(e(cr, q), x)), qs)
    @test cw.forked[] === false && cw.periods[] == 12 && cr.forked[] === true && cr.periods[] < 12
end

@testset "recovery: free profiles per key, under :level" begin
    ins = [Instrument(driver = :phik, sector = BF_SA[2], profile = :free, prior_sd = 10.0)]
    p = 0.01 .* sin.(1:3)
    ros = [readout(:sectoral, :output; sector = BF_SA[2])]
    f = bf_fit(bf_spec(ins, bf_targets(ins, ros, p; metric = :level); metric = :level))
    @test f.status === :converged && f.met
    @test bf_err(f, p) < 1e-7 && all(>(0), f.noise.used)
    # measured 1.6e-6
    @test f.objective < 5e-6
end

@testset "recovery: mean-zero contrasts beside a common path" begin
    ins = [Instrument(driver = :phil, sector = BF_SB[1:3], across = :mean_zero, prior_sd = 10.0),
           Instrument(driver = :lref, region = BF_B, across = :common, prior_sd = 10.0)]
    p = [0.01, -0.006, 0.003]
    ros = [readout(:sectoral, :output; sector = s) for s in BF_SB[1:3]]
    f = bf_fit(bf_spec(ins, bf_targets(ins, ros, p)))
    @test f.status === :converged && f.met
    @test bf_err(f, p) < 1e-7
    @test all(>(0), f.noise.used)
    # the contrasts hold the keys' mean growth at zero
    @test abs(sum((f.design.E * f.p)[1:3])) < 1e-15
    # measured 1.5e-6
    @test f.objective < 5e-6
end

# the labour scale of a tier is the lref factor itself, so the readout is exp((t - 1) p)
const BF_LS = readout(:skill, :labour_scale; region = BF_B, skill = BF_D.skills[1])
const BF_IS = [Instrument(driver = :lref, region = BF_B, across = :common, prior_sd = 0.005)]
const BF_TS = [Target(readout = BF_LS, periods = 2:4, values = exp.(0.02 .* (1:3)), sd = 0.01)]

"The scalar problem solved by Newton's method on its own: log growth p under the metric."
function bf_scalar(metric)
    v, s, ps = exp.(0.02 .* (1:3)), 0.01, 0.005
    pri(p) = metric === :log ? [p / ps] : [(exp(k * p) - exp((k - 1) * p)) / ps for k in 1:3]
    f(p) = sum(abs2, (exp.(p .* (1:3)) .- v) ./ s) + sum(abs2, pri(p))
    p, d = 0.0, 1e-5
    for _ in 1:50
        g = (f(p + d) - f(p - d)) / 2d
        h = (f(p + d) - 2f(p) + f(p - d)) / d^2
        p -= g / h
    end
    return p
end

@testset "shrinkage against the scalar problem, under both metrics" begin
    for metric in (:log, :level)
        f = bf_fit(bf_spec(BF_IS, BF_TS; metric))
        ps = bf_scalar(metric)
        @test f.status === :converged
        # measured: 5.1e-10 under :log, 6.6e-11 under :level
        @test 0 < f.p[1] < 0.02 && abs(f.p[1] - ps) < 5e-9
        # Newton's step on the objective's central differences, on runs of its own: 5.1e-10, 6.6e-11
        d = 1e-5
        o, op, om = (bf_objective(f, f.p .+ x) for x in (0.0, d, -d))
        @test abs((op - om) / 2d) / ((op - 2o + om) / d^2) < 5e-9
        # measured: 5.0e-8 under :log, 7.4e-9 under :level
        @test f.optimality < 5e-7
    end
end

@testset "refused before any run: options, the build, the start, the spec's controls" begin
    sp = bf_spec(BF_I1, BF_T1)
    m(sp; mm = BF_MM, kw...) = bf_msg(() -> fit_baseline(sp, mm, BF_DYN; kw...))
    w(; kw...) = BaselineSpec(; instruments = BF_I1, targets = BF_T1, kw...)
    @test m(w(sequential_jacobian = :blocks, uncertainty = :none)) == "baseline spec: \
        sequential_jacobian = :blocks sets the sequential engine's Jacobian, and engine = :joint; \
        set engine = :sequential, or drop sequential_jacobian"
    @test m(w(evaluation = :distributed, uncertainty = :none); license = nothing) ==
          "evaluation = :distributed needs the PATH licence on workers: set \
          ENV[\"PATH_LICENSE_STRING\"] or pass license="
    @test m(w(uncertainty = :draws, n_draws = 0)) == "baseline spec: n_draws = 0; give the number \
        of draws, 1 or more"
    mm = build(BF_D, ModelOptions(skills = true, baseline_scale = true))
    run_dynamics(mm, BF_DYN)
    msg = "fit_baseline runs copies of an unsolved build, and mm has been used since it \
        was built or last reset; call reset_model!(mm) or build it afresh"
    @test m(sp; mm) == msg
    # a reset build is taken as the fresh one, and refused again once solved
    ds = baseline_design(sp, reset_model!(mm), BF_DYN)
    @test _bf_checks(ds, mm, nothing) == _bf_checks(ds, build(BF_D, mm.opts), nothing)
    run_dynamics(mm, BF_DYN)
    @test m(sp; mm) == msg
    @test m(sp; start = [0.0]) == "fit_baseline: start = [0.0]; give 3 finite numbers, one per \
        parameter"
    @test m(sp; start = [0.0, NaN, 0.0]) == "fit_baseline: start = [0.0, NaN, 0.0]; give 3 \
        finite numbers, one per parameter"
    # a monotone path on a falling user's path that the upper bound keeps from rising enough
    dy = _with(BF_DYN; phil = (s, t) -> startswith(s, BF_A * ":") ? 0.95^(t - 1) : 1.0)
    ins = [Instrument(driver = :phil, region = BF_A, across = :common, upper = 0.01,
                      monotone = true)]
    @test bf_msg(() -> fit_baseline(bf_spec(ins, BF_T1[1:1]), BF_MM, dy)) == "fit_baseline: no \
        parameters meet the bounds and the rows together; widen lower and upper, or drop monotone"
    # a start outside the bounds is projected on them
    ins = [Instrument(driver = :phil, region = BF_A, across = :common, upper = 0.01)]
    @test _bf_checks(baseline_design(bf_spec(ins, BF_T1[1:1]), BF_MM, BF_DYN), BF_MM, [0.03]) ==
          [0.01]
    d(; kw...) = bf_msg(() -> baseline_design(w(; kw...), BF_MM, BF_DYN))
    @test d(max_iter = 0) == "baseline spec: max_iter = 0; give the number of Jacobians the fit \
        may take, 1 or more"
    @test d(tol = 0.0) == "baseline spec: tol = 0.0; give the fit's relative stopping \
        tolerance, in (0, 1)"
    @test d(step = 1.5) == "baseline spec: step = 1.5; give the difference step relative to the \
        parameter, in (0, 1)"
    @test d(noise_tol = NaN) == "baseline spec: noise_tol = NaN; give the largest noise a column \
        may carry over its slope, in (0, 1)"
    @test d(sensitivity_factor = 1.0) == "baseline spec: sensitivity_factor = 1.0; give the \
        factor the refits scale every prior_sd by and divide it by, above 1"
    @test d(ratio_drift = 0.0) == "baseline spec: ratio_drift = 0.0; give the largest change of a \
        growth ratio the fit report leaves unflagged, above 0"
    @test d(ratio_drift = Inf) == "baseline spec: ratio_drift = Inf; give the largest change of a \
        growth ratio the fit report leaves unflagged, above 0"
    @test d(sensitivity_shift = 0.0) == "baseline spec: sensitivity_shift = 0.0; give the shift \
        of the prior mean along a weak combination, in prior sds, above 0"
    @test d(sensitivity_shift = Inf) == "baseline spec: sensitivity_shift = Inf; give the shift \
        of the prior mean along a weak combination, in prior sds, above 0"
    @test d(sensitivity = :each) == "baseline spec: unknown sensitivity :each; pick from :shift, \
        :scale, :both"
    @test d(shift_refit = :capped) == "baseline spec: unknown shift_refit :capped; pick from \
        :none, :refit"
    @test d() === nothing
end

const BF_D1 = load_data(datadir("small_one_region"))
const BF_M1 = build(BF_D1, ModelOptions())

const BF_FAILS =
    r"^fit_baseline: the run at the start is not usable: period 2 ends [A-Z_]+; give a start whose run solves every period$"

@testset "refused at the start: a run that fails, a readout that is not a number" begin
    dy = dynoff(n_periods = 3, solve_continuation = :none)
    gw = readout(:regional, :gdp; region = :all)
    sp = bf_spec([Instrument(driver = :pwm, region = :all, across = :common)],
                 [Target(readout = gw, periods = 2:3, values = 1.0)]; frame = :none)
    @test occursin(BF_FAILS, bf_msg(() -> fit_baseline(sp, BF_M1, dy; start = [log(1.2)])))
    nan = readout(res -> [1.0; fill(NaN, nrow(res.agg) - 1)], "nan")
    sp = bf_spec(BF_I1, [BF_T1; Target(readout = nan, periods = 2:4, values = 1.0)])
    @test bf_msg(() -> bf_fit(sp)) == "fit_baseline: the run at the start is not usable: target \
        row \"nan, period 2\" reads NaN; drop that target, or read what the run defines there"
end

@testset "refused at the start's Jacobian: an inert instrument, a target nothing moves" begin
    flat = readout(res -> ones(nrow(res.agg)), "flat")
    tf = Target(readout = flat, periods = 2:4, values = 1.0)
    ins = BF_I1[1:1]
    @test bf_msg(() -> bf_fit(bf_spec(ins, [tf]))) == "instrument \"phil #1\": its parameters \
        \"phil #1, periods 2-4\" move no target in periods 2, 3, 4 over its window 2-4; drop it, \
        or target a readout it moves"
    @test bf_msg(() -> bf_fit(bf_spec(ins, [BF_T1[1], tf]))) == "target row \"flat, period 2\": \
        no instrument moves it, its slope on every parameter is zero within its noise; \
        instruments tried: \"phil #1\"; drop it, or instrument what moves it"
end

# a row that reads on the first run's product only, so every run about it fails: no slope
const BF_ONCE = Ref{Any}(nothing)
bf_once(res) = (g = something(BF_ONCE[], res.agg.gdp); BF_ONCE[] = g;
                fill(res.agg.gdp == g ? 1.0 : NaN, nrow(res.agg)))
const BF_TONCE = Target(readout = readout(bf_once, "once"), periods = 2:4, values = 1.0)
# twice the fixture's floor, 4 eps of its largest value 1.01e8, rounded up
const BF_POL = ", or set polish_tol down to 1.8e-7"
const BF_FAILS_AT = "parameter \"phil #1, periods 2-4\": the runs about it fail on both sides of \
    every step tried, down to $(round(1e-5 / 2^STEP_HALVINGS; sigdigits = 3))"

@testset "a column whose runs all fail: named as failed, not as moving nothing" begin
    sp = bf_spec(BF_I1[1:1], [BF_TONCE])
    BF_ONCE[] = nothing
    @test bf_msg(() -> bf_fit(sp)) == "fit_baseline falls short: $BF_FAILS_AT; start \
        nearer$BF_POL; or set on_miss = :report to keep the fit"
    BF_ONCE[] = nothing
    f = test_warns(() -> bf_fit(bf_with(sp; on_miss = :report)),
                   Regex("^\\Qfit_baseline falls short: $BF_FAILS_AT at the solution; start \
                   nearer$BF_POL\\E\$"))
    @test f.met && f.columns.status == [:failed] && length(f.shortfalls) == 1
    # with the column's zeros read as a slope, the row would be refused as moved by nothing
    BF_ONCE[] = nothing
    c = _bf_context(f.design, BF_MM, BF_DYN)
    cols = copy(f.columns)
    @test _bf_zero(c, cols, zeros(3, 1), first(_bf_eval(c, [0.0], nothing)), [1e-5]) === nothing
    e0 = FitEval(ones(3), true, nothing, "")
    # nor beside a noisy one, which has no slope above its noise
    cols.status .= :noisy
    @test _bf_zero(c, cols, zeros(3, 1), e0, [1e-5]) === nothing
    cols.status .= :ok
    @test startswith(bf_msg(() -> _bf_zero(c, cols, zeros(3, 1), e0, [1e-5])),
                     "target row \"once, period 2\": no instrument moves it")
end

# a row that reads only while RegionB's labour scale is the first run's, so lref's runs all fail
const BF_LS = Ref{Any}(nothing)
function bf_ls(res)
    s = something(BF_LS[], res.skill.labour_scale)
    BF_LS[] = s
    ga = res.regional.gdp[res.regional.region .== BF_A]
    return res.skill.labour_scale == s ? ga : fill(NaN, length(ga))
end
const BF_LREF = ["parameter \"lref #2, RegionB, periods $w\": the runs about it fail on both sides \
    of every step tried, down to $(round(1e-5 / 2^STEP_HALVINGS; sigdigits = 3))"
                  for w in ("2-2", "3-4")]

@testset "failed columns past the first, named at the solution by their own parameters" begin
    BF_LS[] = nothing
    tg = bf_targets(BF_I1, [readout(bf_ls, "scaled")], [0.012, 0.0, 0.0])
    at(a) = join(["$l$a; start nearer$BF_POL" for l in BF_LREF], "; ")
    f = test_warns(() -> bf_fit(bf_spec(BF_I1, tg; on_miss = :report)),
                   Regex("^\\Qfit_baseline falls short: $(at(" at the solution"))\\E\$"))
    @test f.converged && f.columns.status == [:ok, :failed, :failed]
end

const BF_POLISH =
    r"^polish_tol = 1.0e-12 is under the rounding floor of \S+ that the largest value the run reaches, \S+, leaves in the solve's residuals, so its polishes there fail; raise polish_tol(, or load the table with scale = \S+| to \S+ or above)$"

@testset "a polish the table cannot deliver: told once per fit, framed, the runs silent" begin
    dy = _with(BF_DYN; polish_tol = 1e-12)
    sp = bf_spec(BF_IS, BF_TS)
    logs, f = Test.collect_test_logs(() -> bf_fit(sp; dyn = dy); min_level = Test.Logging.Warn)
    floor = filter(l -> occursin(BF_POLISH, string(l.message)), logs)
    # nothing beside it: the fit's runs and its growth check go without the polish
    @test length(floor) == 1 && length(logs) == 1
    @test f.growth !== nothing && nrow(f.logs) == 0
    # the unpolished fit bit for bit, its options the user's; a tolerance at the floor is kept
    f0 = bf_fit(sp)
    @test f.p == f0.p && f.jacobian == f0.jacobian && isequal(f.columns, f0.columns) &&
          f.dyn.polish_tol === nothing && f.user.polish_tol == 1e-12
    # its dyn is what its runs used: a run of it reads the fitted targets bit for bit
    @test bf_rerun(f) == f.targets.fitted
    # a scenario on it runs without that polish too, unless it changes polish_tol on purpose
    @test apply_baseline(f, BF_MM, dy).polish_tol === nothing
    @test apply_baseline(f, BF_MM, _with(dy; polish_tol = 5e-7);
                         changes = [:polish_tol]).polish_tol == 5e-7
    ds = baseline_design(sp, BF_MM, dy)
    fl = 2 * _round_floor(first(_largest_run(BF_MM, BF_DYN)))
    at(x; kw...) = (y = _with(BF_DYN; polish_tol = x, kw...); (y, _bf_dyn(ds, BF_MM, y, ds.p0)))
    y, r = at(fl)
    @test r === (y, false)
    _, (z, under) = at(prevfloat(fl); polish_scope = :kept)
    @test under && z.polish_tol === nothing && z.polish_scope === :every
    # unmuted and polished, the runs warn each, and the log table counts them
    logs, g = Test.collect_test_logs(() -> _bf_solve(_bf_context(ds, BF_MM, dy), dy, ds.p0,
                                                     baseline_measurements);
                                     min_level = Test.Logging.Warn)
    @test count(l -> occursin(BF_POLISH, string(l.message)), logs) > 1 &&
          any(m -> startswith(m, "polish_tol"), g.logs.message)
    # period 1 is held and solved once; its message is counted in each run, as a run's own are
    one = startswith.(g.logs.message, "period 1:")
    @test sum(g.logs.count[one]) == g.evaluations > 1
end

const BF_INF = "parameter \"phil #1, periods 2-4\" = 710.0 takes the log of the phil factor on \
    RegionA:g0 in period 2 to 710.0, whose factor is not finite"

@testset "a factor past the largest number: the start refused, a trial not usable, no run" begin
    @test bf_msg(() -> bf_fit(bf_spec(BF_I1, BF_T1); start = [710.0, 0.0, 0.0])) == "fit_baseline: \
        the run at the start is not usable: $BF_INF; give a start whose run solves every period"
    ds = baseline_design(bf_spec(BF_I1, BF_T1), BF_MM, BF_DYN)
    c = _bf_context(ds, BF_MM, BF_DYN)
    e = first(_bf_eval(c, [0.0, 710.0, 0.0], nothing))
    @test !e.ok && c.runs[] == 0 && e.why == "parameter \"lref #2, RegionB, periods 2-2\" = 710.0 \
        takes the log of the lref factor on RegionB in period 2 to 710.0, whose factor is not \
        finite"
    # unframed, the run itself throws on it
    dn = baseline_design(bf_spec(BF_I1, BF_T1; frame = :none), BF_MM, BF_DYN)
    @test_throws "Unable to fix" run_dynamics(deepcopy(BF_MM), baseline_dyn(dn, BF_DYN,
                                                                             [710.0, 0.0, 0.0]))
end

@testset "the step rule's tolerance: polish_tol where the rounding floor allows, else PATH's" begin
    fl = 2 * _round_floor(first(_largest_run(BF_MM, BF_DYN)))
    w(x) = _with(BF_DYN; polish_tol = x)
    @test _bf_tol(BF_MM, w(fl)) == fl && _bf_tol(BF_MM, w(prevfloat(fl))) == PATH_DEFAULT_TOLERANCE
    @test _bf_tol(BF_MM, BF_DYN) == PATH_DEFAULT_TOLERANCE
    # 2e-7 is delivered on the fixture; 1e-7, over its rounding floor of 9.0e-8, stalls in some runs
    @test _bf_tol(BF_MM, w(2e-7)) == 2e-7 && _bf_tol(BF_MM, w(1e-7)) == PATH_DEFAULT_TOLERANCE
    # polish_tol is advised down to that floor only where the runs solve FIT_POLISH_GAIN looser
    ds1 = baseline_design(bf_spec(BF_I1, BF_T1), BF_MM, BF_DYN)
    pol(d) = _bf_polish(_bf_context(ds1, BF_MM, d), zeros(3))
    g = FIT_POLISH_GAIN * 1.8e-7
    @test pol(BF_DYN) == pol(w(g)) == BF_POL
    @test pol(w(prevfloat(g))) == pol(w(2e-7)) == pol(w(fl)) == ""
    # a polish under the floor leaves the smallest step at what PATH's own tolerance resolves
    ds = baseline_design(bf_spec(BF_I1, BF_T1), BF_MM, w(fl / 10))
    c = _bf_context(ds, BF_MM, w(fl / 10))
    cells = _bf_cells(ds, BF_MM)
    @test last(_bf_steps(c, cells, zeros(3))) == RESOLUTION_MARGIN * PATH_DEFAULT_TOLERANCE ./ cells
    # a column common to RegionA's sectors takes its cell from the largest, not the smallest
    on(j) = [k for k in eachindex(ds.paths) if j in first(ds.rows[k])]
    move(k, j) = minimum(abs(r) for r in ds.rows[k][2][2:end, findfirst(==(j), ds.rows[k][1])]
                         if r != 0)
    xs = [_bf_cell(BF_MM, ds.paths[k]...) * move(k, 1) for k in on(1)]
    @test length(xs) > 1 && maximum(xs) > 10minimum(xs) && cells[1] == maximum(xs)
    # a column over one region's cell takes that cell
    k2 = only(on(2))
    @test cells[2] == _bf_cell(BF_MM, ds.paths[k2]...) * move(k2, 2)
end

# a fit stopped after one Jacobian, under a noise bound no column meets; a row counts its runs
const BF_RUNS = Ref(0)
const BF_COUNT = Target(readout = readout(res -> (BF_RUNS[] += 1; res.agg.gdp), "runs"),
                        periods = 2:4, values = 1.0, sd = 1e3)
const BF_SHORT = bf_spec(BF_I1[1:1], [BF_T1[1]; BF_COUNT]; max_iter = 1, noise_tol = 1e-12)
const BF_STATUS = "the solver stops :max_iter after 1 of max_iter = 1 Jacobians, and one central \
    more to read the solution; raise max_iter, or start nearer"
# where exact targets cannot all be met: what the fit kept, and a start where nothing is bound
const BF_KEPT = "; the fit kept is the least squares of their misses over hard_sd, which outweigh \
    every other row, so its other parameters are set only to that sum's rounding"
const BF_HELD = "; the fit kept takes their least squares first and sets the rest within what it \
    leaves, then, where it converged, steps on the exact rows alone, up to EXACT_CLOSES = 4 \
    times, to the solves' precision"
const BF_LOCAL = "; with no bound active they conflict or the fit is local: start elsewhere to tell"
const BF_MISSED_FIX =
    r"exact targets missed: (\"gdp, Region[AB], period \d\" by [-\d.e]+ sd(, )?){3}; widen the bounds, add an instrument or a segment \(breaks, profile = :free\), or give the targets an sd"
const BF_MISSED = Regex(BF_MISSED_FIX.pattern * BF_LOCAL * BF_KEPT)
# the solution's text tells its one step there; noise sd under its value's rounding: no polish
const BF_NOISY_AT =
    r"parameter \"[^\"]+\": its column's noise over its slope is [\d.e-]+ at steps 1.0e-5, above noise_tol = 1.0e-12 at the solution; raise step, or target a readout the parameter moves more"
const BF_NOISY =
    r"parameter \"[^\"]+\": its column's noise over its slope is [\d.e-]+, [\d.e-]+, [\d.e-]+ at steps 1.0e-5, 0.0001, 0.001, above noise_tol = 1.0e-12; raise step, or target a readout the parameter moves more"

@testset "shortfalls: the solver's stop, missed targets, noisy columns, by on_miss" begin
    pre = "^fit_baseline falls short: "
    BF_RUNS[] = 0
    f = test_warns(() -> bf_fit(bf_with(BF_SHORT; on_miss = :report)),
                   Regex(pre * BF_STATUS * "\$"), Regex(pre * BF_MISSED.pattern * "\$"),
                   Regex(pre * BF_NOISY_AT.pattern * "\$"))
    @test f.status === :max_iter && !f.converged && !f.met && length(f.shortfalls) == 3
    @test BF_RUNS[] == f.evaluations && f.iterations == 2
    # a stall, off a kink and on one: the kink named once however many columns met it
    c0 = (; ds = (; spec = (; max_iter = 30)))
    tg0 = DataFrame(name = String[], exact = Bool[], met = Bool[], miss_sd = Float64[])
    kk = DataFrame(parameter = ["a", "b", "a"], period = [2, 2, 3], variable = "cap:output[X]",
                   bound = :upper, side = :one_sided, jump = 1.0)
    sh(st, k; pol = "") = last.(_bf_shortfalls(c0, st, (16, false, k), tg0, String[], String[],
                                                String[], DataFrame(); pol))
    @test sh(:stalled, kk[1:0, :]; pol = BF_POL) == ["the solver stalls after 16 Jacobians, no \
        step gaining at any damping; start elsewhere$BF_POL"]
    @test sh(:stalled, kk[1:0, :]) == ["the solver stalls after 16 Jacobians, no step gaining \
        at any damping; start elsewhere"]
    @test sh(:stalled, kk) == ["the solver stalls after 16 Jacobians, no step gaining at any \
        damping, its solution on a run bound that switches: " * "cap:output[X] in period 2 at \
        its upper, cap:output[X] in period 3 at its upper; fit with that bound away, or start \
        elsewhere"]
    @test sh(:max_iter, kk[1:0, :]) == ["the solver stops :max_iter after 16 of max_iter = 30 \
        Jacobians; raise max_iter, or start nearer"] && isempty(sh(:converged, kk))
    @test sh(:max_iter, kk) == ["the solver stops :max_iter after 16 of max_iter = 30 Jacobians, \
        its end point on a run bound that switches: " * "cap:output[X] in period 2 at its upper, \
        cap:output[X] in period 3 at its upper; raise max_iter, or fit with that bound away"]
    # past KINK_BOUNDS switching at once the text names the slack rows' certificate
    k4 = DataFrame(parameter = "a", period = 2, variable = ["cap:output[$v]" for v in 'P':'S'],
                   bound = :upper, side = :one_sided, jump = 1.0)
    @test endswith(only(sh(:max_iter, k4)), "fit with that bound away: past KINK_BOUNDS = 3 \
        surfaces switching at once only the bounds' slack rows certify a kink, by its active \
        set, not the columns") && KINK_BOUNDS == 3
    # an exact target missed: with nothing on a bound a start tells a conflict from a local fit
    tg1 = DataFrame(name = ["g"], exact = [true], met = [false], miss_sd = [2.5])
    c1 = (; ds = (; spec = (; max_iter = 30, exact_rows = :weighted)))
    miss(onb, rb) = last.(_bf_shortfalls(c1, :converged, (5, false, kk[1:0, :]), tg1, String[],
                                         String[], onb, rb))
    fix = "; widen the bounds, add an instrument or a segment (breaks, profile = :free), or give \
        the targets an sd"
    @test miss(String[], DataFrame()) == ["exact targets missed: \"g\" by 2.5 sd$fix$BF_LOCAL\
        $BF_KEPT"]
    @test miss(["p"], DataFrame()) == ["exact targets missed: \"g\" by 2.5 sd, with \"p\" on a \
        bound$fix$BF_KEPT"]
    rb = DataFrame(variable = "cap:output[X]", period = 2, bound = :upper)
    @test miss(String[], rb) == ["exact targets missed: \"g\" by 2.5 sd, and run bounds active at \
        the solution: cap:output[X] in period 2 at its upper$fix$BF_KEPT"]
    c1 = (; ds = (; spec = (; max_iter = 30, exact_rows = :constrained)))
    @test miss(["p"], DataFrame()) == ["exact targets missed: \"g\" by 2.5 sd, with \"p\" on a \
        bound$fix$BF_HELD"] && EXACT_CLOSES == 4
    # under :refuse it refuses at the start's Jacobian: a run, then 3 steps of a run and 2 for noise
    BF_RUNS[] = 0
    msg = bf_msg(() -> bf_fit(BF_SHORT))
    @test BF_RUNS[] == 1 + 3 * 3 < f.evaluations
    @test occursin(Regex(pre * BF_NOISY.pattern * "; or set on_miss = :report to keep the fit\$"),
                   msg)
    # a column whose noise no side measures, its run bounds switching within 4h, is unresolved
    cols = copy(BF_F1.columns)
    cols.noise .= [NaN, 1e-9, 1e-9]
    cols.switched[1] = Set([(3, "ROW", :lower)])
    @test _bf_unresolved(BF_F1.design, cols, 1e-3; pol = BF_POL) == ["parameter \"phil #1, \
        periods 2-4\": its noise is unmeasured, a run bound switches on both sides within four \
        times its step $(round(cols.step[1]; sigdigits = 3)), ROW in period 3 at its lower; fit \
        with that bound away$BF_POL"]
    # at the solution a kinked or failed column falls short, named there
    cols = copy(BF_F1.columns)
    cols.status[1:2] = [:kinked, :failed]
    cols.switched[1] = Set([(3, "ROW", :lower)])
    s1, s2 = round.(cols.step[1:2]; sigdigits = 3)
    @test _bf_unresolved(BF_F1.design, cols[1:2, :], 1e-3; at = " at the solution") ==
          ["parameter \"phil #1, periods 2-4\": a run bound switches on both sides of every step \
           tried, down to $s1: ROW in period 3 at its lower at the solution; fit with that bound \
           away", "parameter \"lref #2, RegionB, periods 2-2\": the runs about it fail on both \
           sides of every step tried, down to $s2 at the solution; start nearer"]
    # a fit run to the end under the default noise bound falls short of nothing
    @test isempty(BF_F1.shortfalls) && all(==(:ok), BF_F1.columns.status)
end

const BF_IB = [Instrument(driver = :phil, region = BF_A, across = :common, upper = 0.005)]
const BF_SB_ = bf_spec(BF_IB, BF_T1[1:1]; on_miss = :report)
const BF_BOUND_FIX =
    r"^fit_baseline falls short: exact targets missed: (\"gdp, RegionA, period \d\" by [-\d.e]+ sd(, )?){3}, with \"phil #1, periods 2-4\" on a bound; widen the bounds, add an instrument or a segment \(breaks, profile = :free\), or give the targets an sd"
const BF_BOUND = Regex(BF_BOUND_FIX.pattern * BF_KEPT)

@testset "a bound active at the solution: its multiplier, and no feasible descent" begin
    f = test_warns(() -> bf_fit(BF_SB_), Regex(BF_BOUND.pattern * "\$"))
    @test f.status === :converged && f.p == [0.005] && !f.met
    @test f.parameters.on_bound == [:upper] && f.parameters.multiplier[1] > 0
    # the bound's multiplier holds the whole gradient: measured 0.0
    @test f.optimality < 1e-12
    o = bf_objective(f, f.p)
    @test bf_objective(f, f.p .- 1e-4) > o
    @test occursin(Regex(BF_BOUND.pattern * "; or set on_miss = :report to keep the fit\$"),
                   bf_msg(() -> bf_fit(bf_with(BF_SB_; on_miss = :refuse))))
end

@testset "run bounds at the solution: the floor's periods, rows bound throughout dropped" begin
    mm = build(BF_D1, ModelOptions(ur_floor = 0.045, baseline_scale = true))
    r = only(BF_D1.regions)
    dy = dynoff(n_periods = 3, epsilon = (g, t) -> g == r && t >= 2 ? -0.3 : 0.0)
    ins = [Instrument(driver = :lref, region = :all, across = :common, prior_sd = 10.0)]
    tg = bf_targets(ins, [readout(:regional, :gdp; region = :all)], [0.01]; mm, dyn = dy)
    f = fit_baseline(bf_spec(ins, tg), mm, dy)
    @test f.met && f.run_bounds == DataFrame(period = [2, 3], variable = "UR[$r]", bound = :lower)
    # the solution's own run holds a row on its bound in every period, which the report drops
    b = run_dynamics(deepcopy(mm), f.dyn; measured = f.measured, bounds = true).bounds
    @test any(v -> count(==(v), b.variable) == 3 && !startswith(v, "UR"), b.variable)
end

const BF_NONE =
    r"^frame = :none: no scale index follows the fitted paths; fit.growth holds the growth check on them$"
# the fit's warning, then the growth frame's own refusal
const BF_WARNS =
    r"^frame = :none: no scale index follows the fitted paths; the growth check refuses the fitted paths, and fit.growth_refusal holds why: "
const BF_FRAME =
    r"the growth frame sets the scale indices, which baseline_scale = false does not build; build with ModelOptions\(baseline_scale = true\), or do not frame$"
const BF_REFUSED = Regex(BF_WARNS.pattern * BF_FRAME.pattern)

@testset "frame = :none: the growth check on the fitted paths, attached and announced" begin
    f = test_warns(() -> bf_fit(bf_spec(BF_IS, BF_TS; frame = :none)), BF_NONE)
    @test f.growth.balanced_expected isa Bool && nrow(f.growth.columns) > 0 &&
          f.growth_refusal == ""
    # on a build without scale indices the check refuses, and the fit holds why
    dy = dynoff(n_periods = 3)
    ins = [Instrument(driver = :lref, region = :all, prior_sd = 10.0)]
    tg = bf_targets(ins, [readout(:regional, :gdp; region = :all)], [0.01]; mm = BF_M1, dyn = dy,
                    frame = :none)
    f = test_warns(() -> fit_baseline(bf_spec(ins, tg; frame = :none), BF_M1, dy),
                   BF_REFUSED)
    @test f.growth === nothing && startswith(f.growth_refusal, "the growth frame sets the scale")
end

# measured baselines: the debt steer on the open table, the foreign rate read again
const BF_DE = load_data(datadir("small_open"))
const BF_ME = build(BF_DE, ModelOptions(public_agents = :regional, baseline_scale = true))
const BF_YE = DynOptions(n_periods = 4, debt_feedback = :path,
                         debt0 = 1e-3 .* _agent_purchases(BF_ME))
const BF_MN = build(BF_D, ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                                       baseline_scale = true))
const BF_YN = DynOptions(n_periods = 4, nfa_interest = 0.02, nfa_feedback = :consumption,
                         nfa_rate_update = :state, nfa0 = 0.01 * BF_D.bhi_r[1] .* [1.0, 0.0, -1.0])
const BF_IM = [Instrument(driver = :phil, region = BF_A, across = :common, prior_sd = 10.0),
               Instrument(driver = :lref, region = BF_B, prior_sd = 10.0)]
const BF_PM = [0.012, -0.007]

"Targets of the measured case: both regions' product and a stock, read on its own record at p."
function bf_measured_targets(ins, mm, dyn, stock, p)
    T = dyn.n_periods
    ros = [BF_GA, BF_GB]
    ds = baseline_design(bf_spec(ins, [Target(readout = ro, periods = 2:T, values = 1.0)
                                       for ro in ros]), mm, dyn)
    m = baseline_record(ds, mm, dyn, p)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m),
                      mm, dyn)
    s = readout_values(readout(:regional, stock; region = BF_A),
                       run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m), mm,
                       baseline_dyn(ds, dyn, p))
    return [Target(readout = BF_GA, periods = 2:T, values = y[1:(T - 1)]),
            Target(readout = BF_GB, periods = 2:T, values = y[T:end]),
            Target(readout = readout(:regional, stock; region = BF_A), periods = [T],
                   values = s[T])]
end

const BF_MOVED = "^fit_baseline falls short: measured again at the solution, target rows move by \
    more than their sd: \"(debt|nfa), RegionA, period \\d\" by [\\d.]+ sd; set measurement = \
    :per_iteration"

const BF_MSTART =
    r"^fit_baseline: the run that measures at the start is not usable: the status column steer_gap reads ([1-9]\.\d+) of the bound it claims; give a start whose run solves every period$"
const BF_MACC =
    r"^fit_baseline: the run that measures at an accepted iterate is not usable: the status column steer_gap reads ([1-9]\.\d+) of the bound it claims; set measurement = :start$"

@testset "measured on the debt steer: per iteration, and at the start checked at the solution" begin
    tg = bf_measured_targets(BF_IM, BF_ME, BF_YE, :debt, BF_PM)
    st = BF_PM .+ 0.002
    f = fit_baseline(bf_spec(BF_IM, tg), BF_ME, BF_YE; start = st)
    @test f.status === :converged && f.met
    @test bf_err(f, BF_PM) < 1e-7
    # measured 1.9e-6
    @test f.objective < 5e-6
    @test f.measured.record.steer !== nothing && bf_rerun(f; mm = BF_ME) == f.targets.fitted
    # every recording run claims its gap: a slope ten times too steep under a narrowed tolerance
    nar(m) = merge(m, (; steer = (; q = 0.1 .* m.steer.q, err = 1e-6 .* m.steer.err)))
    ds = baseline_design(bf_spec(BF_IM, tg), BF_ME, BF_YE)
    # whether the fit measures is told from the options, with no measurement made to tell it
    @test _bl_measures(ds, BF_ME, BF_YE, st) && !_bl_measures(BF_F1.design, BF_MM, BF_DYN, BF_P1)
    m = match(BF_MSTART, bf_msg(() -> _bf_fit(ds, BF_ME, BF_YE, st,
                                                (a...) -> nar(baseline_measurements(a...)))))
    # measured: 9.7 of its bound
    @test m !== nothing && parse(Float64, m[1]) >= 1.5
    k = Ref(0)
    second(a...) = (k[] += 1; x = baseline_measurements(a...); k[] == 1 ? x : nar(x))
    m = match(BF_MACC, bf_msg(() -> _bf_fit(ds, BF_ME, BF_YE, st, second)))
    @test m !== nothing && parse(Float64, m[1]) >= 1.5 && k[] == 2
    # the start's record replayed throughout leaves the stock off its own record's
    sp = bf_spec(BF_IM, tg; measurement = :start, on_miss = :report)
    n = _BL_MEASURED[]
    f = test_warns(() -> fit_baseline(sp, BF_ME, BF_YE; start = st), Regex(BF_MOVED * "\$"))
    # the start measured once, the solution once for its check
    @test _BL_MEASURED[] - n == 2
    @test f.converged && !f.met && bf_rerun(f; mm = BF_ME) == f.targets.fitted
    @test isequal(f.measured, baseline_record(f.design, BF_ME, BF_YE, st))
    m = bf_msg(() -> fit_baseline(bf_with(sp; on_miss = :refuse), BF_ME, BF_YE; start = st))
    @test occursin(Regex(BF_MOVED * "; or set on_miss = :report to keep the fit\$"), m)
end

@testset "measured on the foreign rate read again: per iteration and at the start" begin
    tg = bf_measured_targets(BF_IM, BF_MN, BF_YN, :nfa, BF_PM)
    st = BF_PM .+ 0.002
    f = fit_baseline(bf_spec(BF_IM, tg), BF_MN, BF_YN; start = BF_PM .+ 5e-4)
    @test f.status === :converged && f.met
    @test bf_err(f, BF_PM) < 1e-7
    # measured 1.9e-6
    @test f.objective < 5e-6
    # the fit runs at extended detail, and returns the user's: a rerun differs by 0.0
    @test f.dyn.report_detail === BF_YN.report_detail !== :extended
    @test f.measured.record.nfa !== nothing && bf_rerun(f; mm = BF_MN) == f.targets.fitted
    sp = bf_spec(BF_IM, tg; measurement = :start, on_miss = :report)
    f = test_warns(() -> fit_baseline(sp, BF_MN, BF_YN; start = st), Regex(BF_MOVED * "\$"))
    @test f.converged && !f.met && bf_rerun(f; mm = BF_MN) == f.targets.fitted
end

@testset "a held fit holds its exact rows past HELD_HARD_SD; hard_sd judges met" begin
    ins = [Instrument(driver = :phil, sector = BF_SA[1:3], profile = :free, prior_sd = 0.01)]
    tg = bf_targets(ins, [BF_GA], 0.01 .* sin.(1:9))
    sp(hs) = bf_spec(ins, tg; exact_rows = :constrained, hard_sd = hs)
    # at or below HELD_HARD_SD the fit weighs exact rows at hard_sd itself
    ds = baseline_design(sp(HELD_HARD_SD), BF_MM, BF_DYN)
    @test _bf_weights(ds) === ds.targets.sd
    dl = baseline_design(sp(1e-2), BF_MM, BF_DYN)
    @test _bf_weights(dl) ≈ dl.targets.sd .* (HELD_HARD_SD / 1e-2)
    fs = [bf_fit(sp(hs)) for hs in (1e-6, 1e-3, 1e-1)]
    for (f, hs) in zip(fs, (1e-6, 1e-3, 1e-1))
        ex = f.targets.exact
        @test f.status === :converged && f.met && all(ex)
        # held to the solves' precision, reported in hard_sd's units
        @test maximum(abs, f.targets.miss[ex] ./ f.targets.value[ex]) <= 1e-12
        @test f.targets.miss_sd ≈ f.targets.miss ./ (hs .* abs.(f.targets.value))
    end
    @test fs[2].p ≈ fs[1].p rtol = 1e-9 atol = 1e-12
    @test fs[3].p ≈ fs[1].p rtol = 1e-9 atol = 1e-12
end

@testset "held exact rows closed after the merit stops, whose priors outweigh them" begin
    mm = build(BF_D, ModelOptions(baseline_scale = true))
    ins = [Instrument(driver = :phil, sector = BF_SB[1:3], profile = :free, prior_sd = 0.01)]
    cb = readout(:regional, :consumption; region = BF_B)
    tg = bf_targets(ins, [cb], 0.01 .* cos.(1:9); mm)
    for hs in (1e-6, 1e-4)
        f = bf_fit(bf_spec(ins, tg; exact_rows = :constrained, hard_sd = hs); mm)
        ex = f.targets.exact
        @test f.status === :converged && f.met && all(ex)
        # the merit stops with these rows near 1e-7 of their values; closed, they reach rounding
        @test maximum(abs, f.targets.miss[ex] ./ f.targets.value[ex]) <= 1e-12
        @test bf_rerun(f; mm) == f.targets.fitted
    end
end

@testset "a rule household's keynesian loop: checked at the fit's start and its solution" begin
    mm = build(BF_D, ModelOptions(household = :rule, trade = :mrio, public_agents = :regional,
                                  investment_pool = :regional))
    dy(u) = dynoff(n_periods = 4, investment_closure = :keynesian, investment_adj_speed = 0.5,
                   unstable_pool = u)
    dead = r"^no positive benchmark saving in RegionA, RoW, left out of the keynesian pool"
    nof = r"^frame = :none: no scale index follows the fitted paths; "
    ins = [Instrument(driver = :phil, region = BF_A, across = :common, profile = :free,
                      prior_sd = 0.05)]
    # paths small enough that the loop's root, 2.39 at the benchmark, moves in its fourth digit
    tg = test_warns(() -> bf_targets(ins, [BF_GA], [0.002, 0.001, -0.001]; mm,
                                     dyn = dy(:warn), frame = :none),
                    POOL_ROOT_WARN; allow = (dead,))
    sp = bf_spec(ins, tg; frame = :none)
    # the warnings a run at p gives on its loop
    told(f, p) = [string(r.message) for r in first(Test.collect_test_logs(() ->
                      _pool_check(mm, baseline_dyn(f.design, dy(:warn), p))))
                  if occursin(POOL_ROOT_WARN, string(r.message))]
    for e in (:joint, :sequential)
        logs, f = Test.collect_test_logs(() -> bf_fit(bf_with(sp; engine = e); mm,
                                                       dyn = dy(:warn)))
        check_logs(logs, POOL_ROOT_WARN; allow = (dead, nof))
        @test f.status === :converged && f.met && f.evaluations > 2
        # told at the start and at the solution, and at no point the estimator tried between
        pw = [string(r.message) for r in logs if occursin(POOL_ROOT_WARN, string(r.message))]
        st, so = told(f, f.parameters.start), told(f, f.p)
        @test length(st) == length(so) == 1 && st != so && pw == [st; so]
        @test sum(f.logs.count[occursin.(POOL_ROOT_WARN, f.logs.message)]) == 2
    end
    loop(at) = Regex("^fit_baseline: at $at, " * POOL_ROOT_REFUSAL.pattern[2:end])
    @test_throws loop("the start") bf_fit(sp; mm, dyn = dy(:refuse))
    @test_throws loop("the start") bf_fit(bf_with(sp; engine = :sequential); mm,
                                          dyn = dy(:refuse))
    # the solution's check, at the benchmark's paths
    c = _bf_context(baseline_design(sp, mm, dy(:refuse)), mm, dy(:refuse))
    @test_throws loop("the fitted parameters") _bf_pool(c, zeros(3), "the fitted parameters")
    # paths to ten times the targets' floor the investment target by period 7: roots 2.400 to 2.383
    p0 = [0.02, 0.01, -0.01]
    at(s, u = :refuse) = baseline_dyn(c.ds, dy(u), s .* p0)
    ss = (-1.0, -0.5, -0.1, 0.0, 0.1, 0.25, 0.5, 1.0)
    ms = test_warns(() -> [_pool_root(mm, at(s)) for s in ss]; allow = (dead,))
    @test issorted([m.root for m in ms]; rev = true) &&
          all(m -> abs(m.root - ms[4].root) < 0.01 && m.n >= 5 && m.err < 0.01, ms)
    # each within its error of a displaced investment scale's growth, measured under 0.003
    g = test_warns(() -> [pool_growth(mm, at(s), m.n) for (s, m) in zip(ss, ms)]; allow = (dead,))
    @test all(abs.([m.root for m in ms] .- g) .<= [m.err for m in ms])
    # at twice that, the floor comes in four periods, too soon to read the loop
    unread = Regex("^fit_baseline: at the fitted parameters, " *
                   POOL_ROOT_UNREAD_REFUSAL.pattern[2:end])
    @test_throws unread _bf_pool(c, 2 .* p0, "the fitted parameters")
    test_warns(() -> _pool_check(mm, at(2.0, :warn)), POOL_ROOT_UNREAD_WARN; allow = (dead,))
end
