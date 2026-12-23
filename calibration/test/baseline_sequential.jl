@isdefined(SQ_D) || include(joinpath(@__DIR__, "baseline_sequential_setup.jl"))

# the sequential engine: held runs, the blocks' estimator against the joint one, its refusals
const SQ_E = sum(SQ_D.co2)
const SQ_CAP = t -> t >= 2 ? 0.97SQ_E : 2SQ_E
const SQ_BAL = build(SQ_D, ModelOptions(; SQ_OPTS..., fiscal = :balanced))
const SQ_LES = les_data(datadir("example_small"))

# each build and option a run carries from period to period
const SQ_STATES = [
    ("default", SQ_MM, SQ_DYN),
    ("ETS auxiliary", build(SQ_D, ModelOptions(; SQ_OPTS..., carbon = :ets,
                                               ets_clearing = :auxiliary)),
     dynoff(n_periods = 4, ets_cap = SQ_CAP)),
    ("ETS secant", build(SQ_D, ModelOptions(; SQ_OPTS..., carbon = :ets)),
     dynoff(n_periods = 4, ets_cap = SQ_CAP, ets_rtol = ETS_RTOL_FIT)),
    ("fiscal balanced", SQ_BAL, dynoff(n_periods = 4, current_rtol = CURRENT_RTOL_FIT)),
    ("capital accumulation", SQ_MM, dynoff(n_periods = 4, capital_accum = true)),
    ("measured steer", SQ_ME, SQ_YE),
    ("warmstart", SQ_MM, dynoff(n_periods = 4, warmstart = true)),
    ("LES", build(SQ_LES, ModelOptions(; SQ_OPTS..., les = true)), SQ_DYN),
    ("share, demand and emission switches",
     build(SQ_D, ModelOptions(; SQ_OPTS..., share_shifters = true, demand_shifters = true,
                              emission_factors = true)), SQ_DYN)]

@testset "a run held at a block's start and continued: $nm" for (nm, mm, dyn) in SQ_STATES
    # the same options, and every parameter from the block on moved; runs bound-checked
    ok = test_warns(() -> sq_contract(mm, dyn); allow = (FUNDS_NOTE,))
    @test length(ok) == (nm == "measured steer" ? 6 : 4) && all(ok)
end

@testset "a run held where a period's record reads the next period's drivers" begin
    dy = dynoff(n_periods = 4, capital_accum = true)
    @test _sq_lookahead(SQ_MM, dy) == 1 && _sq_lookahead(SQ_MM, SQ_DYN) == 0
    @test _sq_lookahead(SQ_MM, dynoff(n_periods = 4, capital_accum = true,
                                      capital_growth = :none)) == 0
    tg = [Target(readout = SQ_GA, periods = 2:4, values = 1.0)]
    ds = baseline_design(sq_spec(SQ_IF, tg), SQ_MM, dy)
    @test _SqStates(_sq_layout(ds), 1).starts == [1, 2, 3]
    @test _SqStates(_sq_layout(ds), 0).starts == [2, 3, 4]
end

@testset "a later parameter moves no earlier period, run by run" begin
    ds = baseline_design(sq_spec(SQ_IF, SQ_TF), SQ_MM, SQ_DYN)
    L = _sq_layout(ds)
    @test [b.periods for b in L.blocks] == [2:2, 3:3, 4:4] && L.dates == [2, 3, 4]
    @test [b.cols for b in L.blocks] == [[1, 4], [2, 5], [3, 6]]
    r0 = run_dynamics(deepcopy(SQ_MM), baseline_dyn(ds, SQ_DYN, SQ_PF))
    for b in L.blocks[2:end], j in b.cols
        q = copy(SQ_PF)
        q[j] += 0.01
        r = run_dynamics(deepcopy(SQ_MM), baseline_dyn(ds, SQ_DYN, q))
        before = first(b.periods) - 1
        @test all(k -> isequal(r[k][r[k].period .<= before, :], r0[k][r0[k].period .<= before, :]),
                  (:agg, :regional, :sectoral, :skill))
        @test r.regional.gdp[r.regional.period .== first(b.periods)] !=
              r0.regional.gdp[r0.regional.period .== first(b.periods)]
    end
end

const SQ_I1 = [Instrument(driver = :phil, region = SQ_A, across = :common, prior_sd = 10.0),
               Instrument(driver = :lref, region = SQ_B, prior_sd = 10.0)]
const SQ_F1 = sq_both("one block", sq_spec(SQ_I1, sq_reads(SQ_I1, [SQ_GA, SQ_GB], [0.012, -0.007],
                                                           [4])))

@testset "one block: the joint fit" begin
    fj, fs = SQ_F1
    # measured: 0.0
    @test maximum(abs, fs.p .- fj.p) <= 1e-9
    @test fs.status === fj.status === :converged && fs.met && fj.met
    @test isequal(fs.targets, fj.targets) && fs.shortfalls == fj.shortfalls
    @test fs.objective == fj.objective
    # the Jacobian at the solution measured again from the block's held run
    @test maximum(abs, fs.jacobian .- fj.jacobian) <= 1e-6 * maximum(abs, fj.jacobian)
    @test names(fs.response) == names(fj.response) && fs.response.responds == fj.response.responds
    @test fs.identification.parameters.free == fj.identification.parameters.free
    @test fs.identification.combinations.share ≈ fj.identification.combinations.share rtol = 1e-6
    b = fs.blocks
    @test nrow(b) == 1 && b.periods == [2:4] && b.kind == [:fit] && b.status == [:converged]
    @test b.drift == [0.0] && fj.blocks === nothing
    @test fs.design.notes == [SQ_NOTE] && isempty(fj.design.notes)
    # the joint fit's runs go on from one held before period 2: period 1 solved once
    @test fs.period_solves > 0 && fj.period_solves == 3fj.evaluations + 1
end

const SQ_FF = sq_both("free, exact per period", sq_spec(SQ_IF, SQ_TF))
const SQ_FB = sq_fit("free, exact per period, block Jacobians",
                     sq_spec(SQ_IF, SQ_TF; engine = :sequential, sequential_jacobian = :blocks))

@testset "blocks exactly identified by exact targets: the joint fit" begin
    fj, fs = SQ_FF
    @test fj.status === fs.status === :converged && fj.met && fs.met
    # measured: 9.1e-15 apart, 1.1e-14 from the truth
    @test maximum(abs, fs.p .- fj.p) <= 1e-9 && maximum(abs, fs.p .- SQ_PF) <= 1e-9
    @test all(fs.targets.met) && maximum(abs, fs.targets.miss_sd) <= 1
    b = fs.blocks
    @test b.block == 1:3 && b.periods == [2:2, 3:3, 4:4] && all(==(:fit), b.kind)
    @test b.parameters == [fs.design.names[[1, 4]], fs.design.names[[2, 5]],
                           fs.design.names[[3, 6]]]
    @test b.targets == [fs.targets.name[[1, 4]], fs.targets.name[[2, 5]], fs.targets.name[[3, 6]]]
    @test all(b.converged) && all(isempty, b.shortfalls) && b.drift == zeros(3)
    @test sum(b.runs) < fs.evaluations && sum(b.period_solves) < fs.period_solves
    # each block's runs solve its own periods: fewer period solves than the joint fit's
    @test fs.period_solves < fj.period_solves
    # whole runs go on from block 1's held run: measured 145, 148 with each from period 1
    @test fs.period_solves <= 145
    # the upper blocks of the complete Jacobian exactly zero, the lower ones measured
    J = fs.jacobian
    @test all(iszero, J[[1, 4], [2, 3, 5, 6]]) && all(iszero, J[[2, 5], [3, 6]])
    @test all(!iszero, J[[2, 3, 5, 6], [1, 4]])
    @test maximum(abs, J .- fj.jacobian) <= 1e-5 * maximum(abs, J)
    # each block's own Jacobian at its last iterate, against the one at the solution
    for k in 1:3
        r = [k, k + 3]
        @test maximum(abs, b.jacobian[k] .- J[r, r]) <= 1e-5 * maximum(abs, J[r, r])
    end
    @test sort(fs.identification.combinations.block) == [1, 1, 2, 2, 3, 3]
end

@testset "block Jacobians: later blocks' responses missing, the fit the same" begin
    fs, fb = SQ_FF[2], SQ_FB
    @test fb.status === :converged && fb.met && fb.p == fs.p
    J = fb.jacobian
    @test all(iszero, J[[1, 4], [2, 3, 5, 6]]) && all(iszero, J[[2, 5], [3, 6]])
    @test all(isnan, J[[2, 3, 5, 6], [1, 4]]) && all(isnan, J[[3, 6], [2, 5]])
    for k in 1:3
        @test J[[k, k + 3], [k, k + 3]] == fb.blocks.jacobian[k]
    end
    # no full Jacobian measured at the end: fewer runs
    @test fb.evaluations < fs.evaluations
    @test fb.blocks.runs == fs.blocks.runs
end

@testset "a message every run raises: counted once a run, on held runs or whole ones" begin
    dy = _with(SQ_DYN; migration = :flow)
    nobody = "migration = :flow moves nobody: mig_wage_elast and mig_ur_elast are zero over its \
        pool, and mig_inflow is zero; give one a value, or set migration = :none"
    sp = sq_spec(SQ_IF, SQ_TF)
    _, fits = Test.collect_test_logs(() -> sq_both("idle migration", sp, SQ_MM, dy))
    @test all(f -> f.logs.message == [nobody] && f.logs.count == [f.evaluations], fits)
    # the same solve with and without the periods its runs share held
    ds = baseline_design(sp, SQ_MM, dy)
    whole = _bf_context(ds, SQ_MM, dy)
    held = _bf_layered(_bf_context(ds, SQ_MM, dy))
    Test.collect_test_logs() do
        foreach(c -> _bf_core(c, ds.p0, baseline_measurements), (whole, held))
    end
    @test held.forked[] === true && held.periods[] < whole.periods[]
    @test held.tally == whole.tally && held.order == whole.order
    @test only(values(whole.tally)) == whole.runs[] == held.runs[] > 1
end

const SQ_TS = sq_reads(SQ_IF, [SQ_GA, SQ_GB], SQ_PF, 2:4; sd = 2e-4)
const SQ_IS = sq_free(SQ_D; sd = 0.004)
const SQ_FS = sq_both("free, soft targets, informative priors", sq_spec(SQ_IS, SQ_TS))

@testset "soft targets and informative priors: each block at its own minimum" begin
    fj, fs = SQ_FS
    @test fj.status === fs.status === :converged
    ds = fs.design
    L = _sq_layout(ds)
    sd = ds.targets.sd
    rt = (fs.targets.fitted .- ds.targets.value) ./ sd
    rp, P = _bf_prior(ds, fs.p)
    g = (fs.jacobian ./ sd)' * rt .+ P' * rp
    for b in L.blocks
        # a block's gradient on its own rows and priors
        gb = (fs.jacobian[b.trows, b.cols] ./ sd[b.trows])' * rt[b.trows] .+
             P[b.prows, b.cols]' * rp[b.prows]
        sc = abs.(fs.jacobian[b.trows, b.cols] ./ sd[b.trows])' * abs.(rt[b.trows]) .+
             abs.(P[b.prows, b.cols])' * abs.(rp[b.prows])
        # measured: within 2e-7 of its terms
        @test maximum(abs.(gb) ./ sc) <= 1e-5
    end
    # the earlier blocks' full gradient carries the later targets the estimator leaves out
    sc = abs.(fs.jacobian ./ sd)' * abs.(rt) .+ abs.(P)' * abs.(rp)
    @test maximum(abs.(g[[1, 4]]) ./ sc[[1, 4]]) > 1e-3
    # not below the joint objective; the difference
    d = fs.objective - fj.objective
    @test d >= 0 && fs.p != fj.p
    @test fs.objective ≈ sq_objective(ds, fs.p, SQ_MM, SQ_DYN) rtol = 1e-9
    println("soft targets and informative priors: objective sequential ", fs.objective,
            ", joint ", fj.objective, ", difference ", d)
end

@testset "the engine's refusals" begin
    m(sp, mm = SQ_MM, dyn = SQ_DYN; kw...) = sq_msg(() -> fit_baseline(sp, mm, dyn; kw...))
    seq(ins, tg; kw...) = sq_spec(ins, tg; engine = :sequential, kw...)
    # a segment across a target date
    @test m(seq(SQ_I1, SQ_TF)) == "instrument \"phil #1\": engine = :sequential fits block by \
        block between the target dates 2, 3, 4, and its segment of periods 2-4 crosses the date \
        2; " * "set profile = :free, or profile = :piecewise with breaks = [3, 4]"
    # block Jacobians: under the joint engine, and with uncertainty
    @test m(sq_spec(SQ_IF, SQ_TF; sequential_jacobian = :blocks)) == "baseline spec: \
        sequential_jacobian = :blocks sets the sequential engine's Jacobian, and engine = :joint; \
        set engine = :sequential, or drop sequential_jacobian"
    @test m(BaselineSpec(instruments = SQ_IF, targets = SQ_TF, engine = :sequential,
                         sequential_jacobian = :blocks)) == "baseline spec: sequential_jacobian \
        = :blocks measures no block's parameters on a later block's targets, which uncertainty = \
        :sensitivity reads; set sequential_jacobian = :full, or uncertainty = :none"
    # a target in a block no parameter of its own moves
    late = sq_free(SQ_D; periods = 3:4)
    @test m(seq(late, SQ_TF)) == "target row \"$(SQ_TF[1].readout.label), period 2\": no \
        parameter of its block, block 1, period 2, moves it, " * "and engine = :sequential fits a \
        block's targets by its own parameters; give an instrument period 2, or set engine = :joint"
    # the levy on the target holding reads next period's scale index in the period's solve
    dl = dynoff(n_periods = 4, debt_target = (a, t) -> 0.3, current_rtol = CURRENT_RTOL_FIT,
                debt_accumulation = :deficit, debt_target_base = :target_holding,
                indexation = :current)
    @test m(seq(SQ_IF, SQ_TF), SQ_BAL, dl) == "engine = :sequential: debt_target's levy on the \
        target holding reads next period's scale index, which a later block sets; " * "set \
        scale_lags = :raw, debt_target_base = :benchmark_offset, or engine = :joint"
    # a block short of its targets
    @test startswith(m(seq(SQ_IF, SQ_TF; max_iter = 1)), "fit_baseline falls short in block 1, \
        period 2: the solver stops :max_iter after 1 of max_iter = 1 Jacobians")
    @test endswith(m(seq(SQ_IF, SQ_TF; max_iter = 1)), "; or set on_miss = :report to keep the \
        fit")
    # the run past the last target date on its priors alone
    far = [Instrument(driver = :phil, region = SQ_A, across = :common, profile = :free,
                      prior = 800.0, prior_sd = 10.0)]
    tg2 = sq_reads(far, [SQ_GA], [0.01, 0.0, 0.0], 2:3)
    msg = m(seq(far, tg2); start = zeros(3))
    @test startswith(msg, "fit_baseline: the run at the fitted parameters is not usable: ")
    @test endswith(msg, "the periods after the last target date, 3, follow their instruments' \
        priors alone; give priors whose run solves there, or end those windows at period 3")
    # a block's own refusal named by its block: a parameter that moves none of its targets
    flat = Target(readout = readout(res -> ones(nrow(res.agg)), "flat"), periods = [3],
                  values = 1.0)
    ins = sq_free(SQ_D; inert = :refuse, periods = 2:3)
    tg3 = [sq_reads(ins, [SQ_GA], SQ_PF[[1, 2, 4, 5]], [2]); flat]
    lead = "instrument \"phil #1\": its parameters \"phil #1, periods 3-3\" move no target in "
    tail = " over its window 2-3; drop it, or target a readout it moves"
    @test m(sq_spec(ins, tg3)) == lead * "periods 2, 3" * tail
    @test m(seq(ins, tg3)) == "fit_baseline, block 2, period 3: " * lead * "periods 3" * tail
end

show(stdout, SQ_COST; allrows = true, summary = false, eltypes = false)
println()
