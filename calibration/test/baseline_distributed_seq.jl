@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(dv_pair) || include(joinpath(@__DIR__, "baseline_distributed_setup.jl"))
@isdefined(SQ_D) || include(joinpath(@__DIR__, "baseline_sequential_setup.jl"))
@isdefined(FW_D) || include(joinpath(@__DIR__, "baseline_forward_setup.jl"))

# evaluation = :distributed under the sequential engine: the serial fit bit for bit
const DQ_D1 = load_data(datadir("small_one_region"))
const DQ_S5 = DQ_D1.sectors[5]
const DQ_MC = build(DQ_D1, ModelOptions(cap_sectors = :all))
# a cap on output inside each block
const DQ_YC = dynoff(n_periods = 3, caps = (s, t) -> s == DQ_S5 && t >= 2 ? 1.01 : Inf)
const DQ_KINK = sq_spec([Instrument(driver = :phil, sector = DQ_S5, across = :common,
                                    profile = :free, prior_sd = 0.05)],
                        [Target(readout = readout(:sectoral, :output; sector = DQ_S5),
                                periods = 2:3, values = 1.02)];
                        frame = :none, on_miss = :report, engine = :sequential)

"Exact targets on both regions' product and the first region's debt at T, on its record at p."
function dq_measured(p)
    mm, dyn, ins, T = SQ_ME, SQ_YE, sq_free(SQ_ME.d), SQ_YE.n_periods
    ros = [readout(:regional, :gdp; region = r) for r in mm.d.regions[1:2]]
    st = readout(:regional, :debt; region = mm.d.regions[1])
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in [ros; st]]
    ds = baseline_design(sq_spec(ins, tg), mm, dyn)
    m = baseline_record(ds, mm, dyn, p)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p); measured = m),
                      mm, dyn)
    n = T - 1
    return sq_spec(ins, [Target(readout = ros[1], periods = 2:T, values = y[1:n]),
                         Target(readout = ros[2], periods = 2:T, values = y[n .+ (1:n)]),
                         Target(readout = st, periods = [T], values = y[end])];
                   engine = :sequential)
end

"xs in a vector, put in one by one: a literal of them compiles for seconds."
dq_list(xs...) = (v = Any[]; for x in xs; push!(v, x); end; v)

"The cases: name, spec, build, options, start."
const DQ_CASES = dq_list(
    ("sequential, three exact blocks", sq_spec(SQ_IF, SQ_TF; engine = :sequential), SQ_MM,
     SQ_DYN, nothing),
    ("sequential, soft targets, priors, shift and scale",
     BaselineSpec(instruments = sq_free(SQ_D; sd = 0.004), engine = :sequential,
                  sensitivity = :both,
                  targets = sq_reads(SQ_IF, [SQ_GA, SQ_GB], SQ_PF, 2:4; sd = 2e-4)),
     SQ_MM, SQ_DYN, nothing),
    ("sequential, a kink inside a block", DQ_KINK, DQ_MC, DQ_YC, nothing),
    ("sequential, measured on the debt steer", dq_measured(SQ_PF), SQ_ME, SQ_YE, SQ_PF .+ 0.002),
    ("sequential, the forward preset",
     forward_calibration(FW_MM, FW_DYN; gdp = FW_GDP, uncertainty = :none), FW_MM, FW_DYN,
     nothing))

"What each case is chosen for, checked on its serial fit f."
function dq_what(name, f)
    if name == "sequential, three exact blocks"
        # its closing Jacobian full, sequential_jacobian = :full
        @test f.met && nrow(f.blocks) == 3 && f.design.spec.sequential_jacobian === :full
    elseif name == "sequential, soft targets, priors, shift and scale"
        @test f.sensitivity.shift !== nothing && f.sensitivity.scale !== nothing
    elseif name == "sequential, a kink inside a block"
        @test f.status === :converged && f.kink !== nothing && nrow(f.kinks) >= 1
    elseif name == "sequential, measured on the debt steer"
        @test f.met && f.measured.record.steer !== nothing
    elseif name == "sequential, the forward preset"
        @test f.design.spec.engine === :sequential && f.converged
    end
end

@testset "made ahead in this process: $name" for (name, sp, mm, dy, st) in DQ_CASES
    f, g, ls, ld = dv_pair(name, sp, mm, dy; start = st)
    dv_check(f, g, ls, ld)
    dq_what(name, f)
end

"Block k's context of design ds at p on store s, its held runs S."
dq_block(ds, L, S, k, p, s) = _sq_context(_bf_context(ds, SQ_MM, SQ_DYN; pre = s),
                                          _sq_block(ds, L, [k], p), S, _ -> k,
                                          last(L.blocks[k].periods))

@testset "a block's runs made ahead: as made here, the held run built and counted here" begin
    ds = baseline_design(sq_spec(SQ_IF, SQ_TF; engine = :sequential), SQ_MM, SQ_DYN)
    L, la = _sq_layout(ds), _sq_lookahead(SQ_MM, SQ_DYN)
    k = 2
    xs = [SQ_PF[L.blocks[k].cols] .+ d for d in (0.001, -0.002, 0.003)]
    c0 = dq_block(ds, L, _SqStates(L, la), k, SQ_PF, nothing)
    # loops: a comprehension over a fit's context compiles for seconds
    r0 = Any[]
    for x in xs
        push!(r0, _bf_eval(c0, x, nothing))
    end
    s = _dv_here(ds, SQ_MM, SQ_DYN)
    c1 = dq_block(ds, L, _SqStates(L, la), k, SQ_PF, s)
    _dv_points!(c1, xs, nothing)
    r1 = Any[]
    for x in xs
        push!(r1, _bf_eval(c1, x, nothing))
    end
    # the first run builds the held run here, so it is made here; the others are taken
    @test s.shipped == 3 && s.used == 2
    @test dv_eq(r0, r1) && all(isequal(a[2].res, b[2].res) for (a, b) in zip(r0, r1))
    @test c0.runs[] == c1.runs[] == 3 && c0.periods[] == c1.periods[]
    @test isequal(c0.tally, c1.tally) && c0.order == c1.order
    # a taken run counts its own periods, its held run's solved once here
    t0 = max(1, first(L.blocks[k].periods) - la)
    @test c1.periods[] == t0 - 1 + 3 * (last(L.blocks[k].periods) - t0 + 1)
    _dv_close(s)
end

@testset "a held run that $how in an earlier block: none kept, the run failing as here" for
        (how, raise) in (("refuses", refuse), ("stops", stop_run))
    # no frame, which would read the drivers before any run
    ds = baseline_design(sq_spec(SQ_IF, SQ_TF; engine = :sequential, frame = :none), SQ_MM, SQ_DYN)
    L, la = _sq_layout(ds), _sq_lookahead(SQ_MM, SQ_DYN)
    # the first block's period raises in any run, whatever the parameters
    dy = dynoff(n_periods = 4, phil = (s, t) -> t == first(L.blocks[1].periods) ?
                                                raise("past the edge") : 1.0)
    k = 2
    x = SQ_PF[L.blocks[k].cols]
    blk(s) = _sq_context(_bf_context(ds, SQ_MM, dy; pre = s), _sq_block(ds, L, [k], SQ_PF),
                         _SqStates(L, la), _ -> k, last(L.blocks[k].periods))
    here = _bf_eval(blk(nothing), x, nothing)[1]
    r = _DVRec(Any[], (0, UInt64(0)))
    c = blk(r)
    @test !_dv_prebuild(r, c, x, nothing)
    made = _dv_eval(r, c, x, nothing)[1]
    @test isempty(r.list) && dv_eq(here, made)
    @test !made.ok && startswith(made.why, "the run stops: ") && endswith(made.why, "past the edge")
end

# two caps switching at the solution: a corner of four pieces
const DQ_S3 = DQ_D1.sectors[3]
const DQ_Y2 = dynoff(n_periods = 3, caps = (s, t) -> s in (DQ_S5, DQ_S3) && t == 2 ? 1.01 : Inf)
const DQ_CORNER = sq_spec([Instrument(driver = :phil, sector = s, across = :common,
                                      prior_sd = 0.05) for s in (DQ_S5, DQ_S3)],
                          [Target(readout = readout(:sectoral, :output; sector = s),
                                  periods = 2:2, values = 1.02, sd = 0.005)
                           for s in (DQ_S5, DQ_S3)]; frame = :none)

# seconds a worker may take on a batch in the timeout test; its runs take under a tenth
const DQ_LATE = 30.0
# measured by bisection: a column step below where each cap starts to bind
const DQ_EDGE = [0.03234017464291871, 0.02564767242661537]

"Each kink path's pieces at p under store s: the pieces, and the runs taken and made here."
function dq_pieces(ds, p, s)
    out = map((true, false)) do surfaces
        c = _bf_context(ds, DQ_MC, DQ_Y2; pre = s)
        ev, a = _bf_eval(c, p, nothing)
        jh = _bf_jac(c, _bf_cells(ds, DQ_MC), p, ev, nothing, true, false)
        u, r = s === nothing ? 0 : s.used, c.runs[]
        pc = _bf_pieces(c, jh, p, (; ev, a.res), ones(nrow(ds.targets)); surfaces)
        (pc, c.runs[] - r, (s === nothing ? 0 : s.used) - u)
    end
    return out
end

"Corner fit f's pieces on store `open(ds)` as serially; again on their Jacobian, none run anew."
function dq_held(f, open)
    ds, p = f.design, f.p
    s, lv, cells = open(ds), ones(nrow(f.design.targets)), _bf_cells(ds, DQ_MC)
    c, c0 = _bf_context(ds, DQ_MC, DQ_Y2; pre = s), _bf_context(ds, DQ_MC, DQ_Y2)
    # the base run made in each context: its bounds' slacks are read there
    ev, a = _bf_eval(c0, p, nothing)
    _bf_eval(c, p, nothing)
    jf = _bf_jac(c, cells, p, ev, nothing, false, false)
    jc = _bf_jac(c, cells, p, ev, nothing, true, false; from = jf)
    j0 = _bf_jac(c0, cells, p, ev, nothing, true, false)
    pc, p0 = _bf_pieces(c, jc, p, (; ev, a.res), lv), _bf_pieces(c0, j0, p, (; ev, a.res), lv)
    @test pc !== nothing && dv_eq(pc, p0)
    n, r = s.shipped, c.runs[]
    @test dv_eq(_bf_pieces(c, jc, p, (; ev, a.res), lv), pc) && s.shipped == n && c.runs[] == r
    _dv_close(s)
end

@testset "a corner's pieces: every run they take made ahead" begin
    f = last(Test.collect_test_logs(() -> fit_baseline(DQ_CORNER, DQ_MC, DQ_Y2)))
    @test f.kink !== nothing && length(f.kink.bound) == 2
    ds = f.design
    a = dq_pieces(ds, f.p, nothing)
    s = _dv_here(ds, DQ_MC, DQ_Y2)
    b = dq_pieces(ds, f.p, s)
    _dv_close(s)
    # the surfaces' four pieces, with runs of their own; the columns, kinked, give none
    @test haskey(a[1][1], :on) && a[1][2] > 0 && a[2][1] === nothing
    @test dv_eq(first.(a), first.(b))
    # none made here: each run taken from those made ahead
    @test [x[2] for x in a] == [x[2] for x in b] == [x[3] for x in b]
    # one column step inside both caps' edges: each column crosses its own cap alone
    a = dq_pieces(ds, DQ_EDGE, nothing)
    s = _dv_here(ds, DQ_MC, DQ_Y2)
    b = dq_pieces(ds, DQ_EDGE, s)
    _dv_close(s)
    @test haskey(a[2][1], :Js) && length(a[2][1].bound) == 2 && a[2][2] > 0
    @test dv_eq(a[2][1], b[2][1]) && a[2][2] == b[2][2] == b[2][3]
    dq_held(f, ds -> _dv_here(ds, DQ_MC, DQ_Y2))
end

# Opt-in: spins up worker processes. JLMACRO_TEST_DISTRIBUTED=1.
if get(ENV, "JLMACRO_TEST_DISTRIBUTED", "") == "1"
    @testset "on two workers: $name" for (name, sp, mm, dy, st) in DQ_CASES
        f, g, ls, ld = dv_pair(name, sp, mm, dy; how = :workers, nworkers = 2, start = st)
        dv_check(f, g, ls, ld; workers = 2)
    end

    @testset "a corner's pieces again on a Jacobian: none shipped again, on two workers" begin
        f = last(Test.collect_test_logs(() -> fit_baseline(DQ_CORNER, DQ_MC, DQ_Y2)))
        sp = _bs_spec(DQ_CORNER; evaluation = :distributed, nworkers = 2)
        lic = get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE)
        dq_held(f, ds -> _dv_open(baseline_design(sp, DQ_MC, DQ_Y2), DQ_MC, DQ_Y2, lic))
    end

    # a measured fit's trial starts its measuring run and that run's replay on a worker
    @testset "on two workers, speculating: $name" for (name, sp, mm, dy, st) in DQ_CASES[[1, 4]]
        f, g, ls, ld = dv_pair(name, _bs_spec(sp; speculate = :columns), mm, dy;
                               how = :workers, nworkers = 2, start = st)
        dv_check(f, g, ls, ld; workers = 2)
        @test g.distributed.guessed > 0
    end

    @testset "a worker that exits: the fit goes on, its runs made here as serially" begin
        ds = baseline_design(sq_spec(SQ_IF, SQ_TF; evaluation = :distributed, nworkers = 2),
                             SQ_MM, SQ_DYN)
        s = _dv_open(ds, SQ_MM, SQ_DYN, get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
        c, c0 = _bf_context(ds, SQ_MM, SQ_DYN; pre = s), _bf_context(ds, SQ_MM, SQ_DYN)
        qs = [SQ_PF .+ d for d in (0.001, 0.002, 0.003)]
        # the first chain ends its worker's process
        chains = [[_ -> exit()]; [cw -> _bf_eval(cw, q, nothing) for q in qs]]
        test_warns(() -> _dv_ahead!(c, chains),
                   (:warn, Regex("^evaluation = :distributed: worker \\d+ exited; the fit goes \
                                  on with 1 worker, its runs not made ahead made here\$")))
        @test length(s.pool) == 1 && s.shipped == 3
        @test all(dv_eq(_bf_eval(c, q, nothing), _bf_eval(c0, q, nothing)) for q in qs)
        @test s.used == 3 && c.runs[] == c0.runs[] && c.periods[] == c0.periods[]
        # a batch on the worker left, and a run nobody made ahead made here
        q = SQ_PF .+ 0.004
        _dv_points!(c, [q], nothing)
        @test s.shipped == 4 && dv_eq(_bf_eval(c, q, nothing), _bf_eval(c0, q, nothing))
        @test dv_eq(_bf_eval(c, SQ_PF, nothing), _bf_eval(c0, SQ_PF, nothing)) && s.used == 4
        _dv_close(s)
    end

    @testset "a worker past worker_timeout: removed, its runs made here as serially" begin
        sp = sq_spec(SQ_IF, SQ_TF; evaluation = :distributed, nworkers = 2,
                     worker_timeout = DQ_LATE)
        ds = baseline_design(sp, SQ_MM, SQ_DYN)
        s = _dv_open(ds, SQ_MM, SQ_DYN, get(ENV, "PATH_LICENSE_STRING", PATH_LICENSE))
        c, c0 = _bf_context(ds, SQ_MM, SQ_DYN; pre = s), _bf_context(ds, SQ_MM, SQ_DYN)
        qs = [SQ_PF .+ d for d in (0.001, 0.002, 0.003)]
        # the first chain holds its worker past the timeout
        chains = [[_ -> sleep(10DQ_LATE)]; [cw -> _bf_eval(cw, q, nothing) for q in qs]]
        test_warns(() -> _dv_ahead!(c, chains),
                   (:warn, Regex("^evaluation = :distributed: worker \\d+ gave no answer within \
                                  worker_timeout = $DQ_LATE s and is removed; the fit goes on \
                                  with 1 worker, its runs not made ahead made here\$")))
        @test length(s.pool) == 1 && s.shipped == 3
        @test all(dv_eq(_bf_eval(c, q, nothing), _bf_eval(c0, q, nothing)) for q in qs)
        @test s.used == 3 && c.runs[] == c0.runs[] && c.periods[] == c0.periods[]
        q = SQ_PF .+ 0.004
        _dv_points!(c, [q], nothing)
        @test s.shipped == 4 && dv_eq(_bf_eval(c, q, nothing), _bf_eval(c0, q, nothing))
        _dv_close(s)
    end
end

show(stdout, DV_COST; allrows = true, summary = false, eltypes = false)
println()
