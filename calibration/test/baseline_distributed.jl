@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(dv_pair) || include(joinpath(@__DIR__, "baseline_distributed_setup.jl"))

# evaluation = :distributed: a fit's runs made ahead on workers equal the serial fit bit for bit
@isdefined(DV_MM) || include(joinpath(@__DIR__, "baseline_distributed_fit_setup.jl"))

# the noisy-column case: a readout one parameter barely moves, retried at longer steps
const DV_NOISY = BaselineSpec(instruments = DV_I1[1:1],
                              targets = [DV_T1[1]; Target(readout = readout(res -> res.agg.gdp,
                                                                            "gdp of the run"),
                                                          periods = 2:4, values = 1.0)],
                              uncertainty = :none, max_iter = 1, noise_tol = 1e-12)

# the capped case: a target beyond an output cap, met on its kink
const DV_D1 = load_data(datadir("small_one_region"))
const DV_S5 = DV_D1.sectors[5]
const DV_MC = build(DV_D1, ModelOptions(cap_sectors = :all))
const DV_YC = dynoff(n_periods = 3, caps = (s, t) -> s == DV_S5 && t >= 2 ? 1.01 : Inf)
const DV_CAP = BaselineSpec(instruments = [Instrument(driver = :phil, sector = DV_S5,
                                                      across = :common, prior_sd = 0.05)],
                            targets = [Target(readout = readout(:sectoral, :output;
                                                                sector = DV_S5),
                                              periods = 2:3, values = 1.02)],
                            uncertainty = :none, frame = :none, on_miss = :report)
# two caps' corner beside an exact target, pieces from the slacks: base points placed again
const DV_S3 = DV_D1.sectors[3]
const DV_Y2 = dynoff(n_periods = 3, caps = (s, t) -> s in (DV_S5, DV_S3) && t == 2 ? 1.01 : Inf)
const DV_I3 = [[Instrument(driver = :phil, sector = s, across = :common, prior_sd = 0.05)
                for s in (DV_S5, DV_S3)];
               Instrument(driver = :phil, sector = DV_D1.sectors[1], across = :common,
                          prior_sd = 10.0)]
const DV_O1 = readout(:sectoral, :output; sector = DV_D1.sectors[1])
const DV_V1 = let ds = baseline_design(BaselineSpec(instruments = DV_I3, uncertainty = :none,
                                                    targets = [Target(readout = DV_O1,
                                                                      periods = 2:2,
                                                                      values = 1.0)],
                                                    frame = :none), DV_MC, DV_Y2)
    p = [0.032350230801201744, 0.025657786415830535, 0.01]
    baseline_read(ds, run_dynamics(deepcopy(DV_MC), baseline_dyn(ds, DV_Y2, p)), DV_MC, DV_Y2)[1]
end
const DV_CORNER = BaselineSpec(instruments = DV_I3, uncertainty = :none, frame = :none,
                               kink_pieces = :slacks,
                               targets = [[Target(readout = readout(:sectoral, :output;
                                                                    sector = s),
                                                  periods = 2:2, values = 1.02, sd = 0.005)
                                           for s in (DV_S5, DV_S3)];
                                          Target(readout = DV_O1, periods = 2:2,
                                                 values = DV_V1)])

# the truncating case: trial steps whose runs stop short of the horizon
const DV_M1 = build(DV_D1, ModelOptions())
const DV_Y1T = dynoff(n_periods = 3, solve_continuation = :none)
const DV_GW = readout(:regional, :gdp; region = :all)
const DV_IP = [Instrument(driver = :pwm, region = :all, across = :common, prior_sd = 1.0)]
const DV_TRUNC = BaselineSpec(instruments = DV_IP, uncertainty = :none, frame = :none,
                              targets = [Target(readout = DV_GW, periods = 2:3, sd = 1e-4,
                                                sd_kind = :relative,
                                                values = dv_targets(DV_IP, [DV_GW], [0.1];
                                                                    mm = DV_M1, dyn = DV_Y1T,
                                                                    frame = :none)[1].values)])

# the measured case: the debt steer measured per iteration
const DV_DE = load_data(datadir("small_open"))
const DV_ME = build(DV_DE, ModelOptions(public_agents = :regional, baseline_scale = true))
const DV_YE = DynOptions(n_periods = 4, debt_feedback = :path,
                         debt0 = 1e-3 .* _agent_purchases(DV_ME))
const DV_IM = [Instrument(driver = :phil, region = DV_A, across = :common, prior_sd = 10.0),
               Instrument(driver = :lref, region = DV_B, prior_sd = 10.0)]
const DV_PM = [0.012, -0.007]

"The measured case's targets: product read on the record at p."
function dv_measured()
    ins, T = DV_IM, DV_YE.n_periods
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in (DV_GA, DV_GB)]
    ds = baseline_design(BaselineSpec(instruments = ins, targets = tg), DV_ME, DV_YE)
    m = baseline_record(ds, DV_ME, DV_YE, DV_PM)
    y = baseline_read(ds, run_dynamics(deepcopy(DV_ME), baseline_dyn(ds, DV_YE, DV_PM);
                                       measured = m), DV_ME, DV_YE)
    return BaselineSpec(instruments = ins, uncertainty = :none,
                        targets = [Target(readout = DV_GA, periods = 2:T, values = y[1:(T - 1)]),
                                   Target(readout = DV_GB, periods = 2:T, values = y[T:end])])
end
const DV_MEAS = dv_measured()

# the curved design: a labour scale whose shift halves to a linear one, or refits
const DV_SK = DV_D.skills[1]
const DV_CURVE = BaselineSpec(instruments = [Instrument(driver = :lref, region = DV_B,
                                                        across = :common, prior_sd = 1.0)],
                              targets = [Target(readout = readout(:skill, :labour_scale;
                                                                  region = DV_B, skill = DV_SK),
                                                periods = 2:4, values = exp.(0.02 .* (1:3)),
                                                sd = 6.0)], shift_refit = :refit)

"The cases every way of running is checked on: name, spec, build, options, start."
const DV_CASES = [
    ("forward Jacobians", BaselineSpec(instruments = DV_I1, targets = DV_T1, uncertainty = :none),
     DV_MM, DV_DYN, nothing),
    ("central Jacobians, shift and scale",
     BaselineSpec(instruments = DV_I1, targets = DV_T1, jacobian = :central, sensitivity = :both),
     DV_MM, DV_DYN, nothing),
    ("a noisy column retried", _bs_spec(DV_NOISY; on_miss = :report), DV_MM, DV_DYN, nothing),
    ("refused at the start's Jacobian", DV_NOISY, DV_MM, DV_DYN, nothing),
    ("a kink at the solution", DV_CAP, DV_MC, DV_YC, nothing),
    ("a corner beside an exact target, its base points placed again", DV_CORNER, DV_MC, DV_Y2,
     nothing),
    ("a truncating trial", DV_TRUNC, DV_M1, DV_Y1T, nothing),
    ("measured per iteration", DV_MEAS, DV_ME, DV_YE, DV_PM .+ 0.002),
    ("shift refitted, scale", _bs_spec(DV_CURVE; sensitivity = :both), DV_MM, DV_DYN, nothing)]

@testset "made ahead in this process: $name" for (name, sp, mm, dy, st) in DV_CASES
    f, g, ls, ld = dv_pair(name, sp, mm, dy; start = st)
    dv_check(f, g, ls, ld)
    if name == "refused at the start's Jacobian"
        @test startswith(f, "fit_baseline falls short: parameter \"phil #1, periods 2-4\": its \
            column's noise over its slope is ")
    elseif name == "a kink at the solution"
        # trial steps past the first made ahead, some not taken
        @test f.kink !== nothing && f.status === :converged && g.distributed.unused > 0
    elseif startswith(name, "a corner beside")
        @test f.kink.placed === :slack && length(f.kink.bound) == 2 && f.met
    elseif name == "a truncating trial"
        @test count(isnan, f.trace.objective) == 4 && f.met
    elseif name == "measured per iteration"
        @test f.measured.record.steer !== nothing && f.met
    elseif name == "shift refitted, scale"
        @test :refit in f.sensitivity.shift.refits.stage && nrow(f.sensitivity.scale.refits) == 2
    elseif name == "a noisy column retried"
        @test any(length.(f.start_columns.steps_tried) .> 1)
    end
end

"On store `open(ds)`: central columns on forward ones and their noise, none shipped twice."
function dv_held(open; kw...)
    ds = baseline_design(BaselineSpec(; instruments = DV_I1, targets = DV_T1, uncertainty = :none,
                                      kw...), DV_MM, DV_DYN)
    p, cells, s = [0.012, -0.007, 0.004], _bf_cells(ds, DV_MM), open(ds)
    c, c0 = _bf_context(ds, DV_MM, DV_DYN; pre = s), _bf_context(ds, DV_MM, DV_DYN)
    ev = first(_bf_eval(c0, p, nothing))
    jf = _bf_jac(c, cells, p, ev, nothing, false, false)
    n, u, k = s.shipped, s.used, c.runs[]
    jc = _bf_jac(c, cells, p, ev, nothing, true, false; from = jf)
    j0 = _bf_jac(c0, cells, p, ev, nothing, true, false)
    new = length(setdiff(keys(jc.runs), keys(jf.runs)))
    @test jc.J == j0.J && isequal(jc.cols, j0.cols) && new > 0
    @test s.shipped - n == s.used - u == c.runs[] - k == new
    n, u, k = s.shipped, s.used, length(jc.runs)
    x, x0 = _bf_noise_at(c, jc), _bf_noise_at(c0, j0)
    @test isequal(x.cols, x0.cols) && s.shipped - n == s.used - u == length(x.runs) - k > 0
    _dv_close(s)
end

@testset "a Jacobian's held runs not shipped again, in this process" begin
    dv_held(ds -> _dv_here(ds, DV_MM, DV_DYN))
end

@testset "the options: refused values, the worker count" begin
    w(; kw...) = BaselineSpec(; instruments = DV_I1, targets = DV_T1, uncertainty = :none, kw...)
    m(sp) = dv_msg(() -> fit_baseline(sp, DV_MM, DV_DYN))
    @test m(w(nworkers = -1)) == "baseline spec: nworkers = -1; give the workers of evaluation = \
        :distributed, or 0 to size them from free memory"
    @test m(w(speculate = :all)) == "baseline spec: unknown speculate :all; pick from :none, \
        :columns"
    for t in (0.0, -1.0, Inf)
        @test m(w(worker_timeout = t)) == "baseline spec: worker_timeout = $t; give the seconds \
            a worker may take on a batch, positive and finite, or nothing to wait"
    end
    # without workers the timeout waits on nothing: the fit as serially
    f, g, ls, ld = dv_pair("a worker timeout in this process", w(worker_timeout = 1e-9), DV_MM,
                           DV_DYN)
    dv_check(f, g, ls, ld)
    # as asked, else sized from free memory, at least one
    @test _dv_count(1) == 1 && 1 <= _dv_count(0) <= Sys.CPU_THREADS && _dv_count(2) == 2
end

# Opt-in: spins up worker processes. JLMACRO_TEST_DISTRIBUTED=1.
if get(ENV, "JLMACRO_TEST_DISTRIBUTED", "") == "1"
    @testset "on two workers: $name" for (name, sp, mm, dy, st) in DV_CASES
        f, g, ls, ld = dv_pair(name, sp, mm, dy; how = :workers, nworkers = 2, start = st)
        dv_check(f, g, ls, ld; workers = 2)
    end

    @testset "a Jacobian's held runs not shipped again, on two workers" begin
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        dv_held(ds -> _dv_open(ds, DV_MM, DV_DYN, lic); evaluation = :distributed, nworkers = 2)
    end

    @testset "on two workers, speculating: $name" for (name, sp, mm, dy, st) in DV_CASES[[1, 6, 7]]
        f, g, ls, ld = dv_pair(name, _bs_spec(sp; speculate = :columns), mm, dy;
                               how = :workers, nworkers = 2, start = st)
        dv_check(f, g, ls, ld; workers = 2)
        @test g.distributed.guessed > 0
    end

    @testset "a function the workers lack: refused with the fix" begin
        @eval dv_named(res) = res.agg.gdp
        sp = BaselineSpec(instruments = DV_I1[1:1], uncertainty = :none, nworkers = 2,
                          evaluation = :distributed,
                          targets = [Target(readout = readout(dv_named, "named"),
                                            periods = 2:4, values = 1.0)])
        m = dv_msg(() -> fit_baseline(sp, DV_MM, DV_DYN))
        @test startswith(m, "evaluation = :distributed: a worker cannot take the fit's design, \
                         build or options: UndefVarError: `") && occursin("dv_named", m)
        @test endswith(m, "; define the functions the spec or options name on every worker with \
                       @everywhere, give them as anonymous functions, or set evaluation = :serial")
    end

    @testset "a growth twin holding a function the workers lack: made here" begin
        @eval dv_phil(s, t) = 1.0 + 0.001t
        dy = dynoff(n_periods = 4, phil = dv_phil)
        ds = baseline_design(BaselineSpec(instruments = DV_I1, targets = DV_T1, nworkers = 2,
                                          uncertainty = :none, evaluation = :distributed),
                             DV_MM, DV_DYN)
        s = _dv_open(ds, DV_MM, DV_DYN, get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
        a, t = _dv_within(s) do
            t = _dv_twin(DV_MM, dy, "the flat twin")
            _dv_twin_take(t), t
        end
        b = _gc_run(DV_MM, dy, "the flat twin")
        @test t isa NamedTuple && a[1].agg.gdp == b[1].agg.gdp && isequal(a[3], b[3])
    end
end

show(stdout, DV_COST; allrows = true, summary = false, eltypes = false)
println()
