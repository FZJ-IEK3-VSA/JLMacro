@isdefined(SQ_MN) || include(joinpath(@__DIR__, "baseline_sequential_more_setup.jl"))

@testset "measured on the debt steer: per iteration and at the start" begin
    ins, tg = sq_measured(SQ_ME, SQ_YE, :debt, SQ_PF)
    st = SQ_PF .+ 0.002
    fj, fs = sq_both("debt steer, per iteration", sq_spec(ins, tg), SQ_ME, SQ_YE; start = st)
    @test fs.status === :converged && fs.met
    # measured: 1.3e-9 from the joint fit
    @test maximum(abs, fs.p .- fj.p) <= 1e-7 && maximum(abs, fs.p .- SQ_PF) <= 1e-7
    @test fs.measured.record.steer !== nothing && sq_rerun(fs, SQ_ME) == fs.targets.fitted
    @test fs.blocks.drift == zeros(3)
    sp = sq_spec(ins, tg; engine = :sequential, measurement = :start, on_miss = :report)
    n = _BL_MEASURED[]
    f0 = sq_reported(() -> sq_fit("debt steer, at the start", sp, SQ_ME, SQ_YE; start = st))
    # the start measured once, the solution once for its check
    @test _BL_MEASURED[] - n == 2
    @test f0.converged && sq_rerun(f0, SQ_ME) == f0.targets.fitted
    @test f0.met || all(x -> occursin("measured again at the solution", x), f0.shortfalls)
end

@testset "a block short of its targets: the later blocks go on, every block's shortfall told" begin
    sp = sq_spec(SQ_IF, SQ_TF; engine = :sequential, max_iter = 1, on_miss = :report)
    f = sq_reported(() -> sq_fit("max_iter = 1, reported", sp))
    @test f.status === :max_iter && !f.converged
    @test nrow(f.blocks) == 3 && all(==(:max_iter), f.blocks.status)
    t = f.shortfalls
    @test all(k -> any(startswith("block $k, period $(k + 1): the solver stops :max_iter"), t), 1:3)
end

const SQ_D1 = load_data(datadir("small_one_region"))
const SQ_S5 = SQ_D1.sectors[5]
const SQ_MC = build(SQ_D1, ModelOptions(cap_sectors = :all))
const SQ_YC = dynoff(n_periods = 3, caps = (s, t) -> s == SQ_S5 && t >= 2 ? 1.01 : Inf)
const SQ_CAPN = "cap:output[$SQ_S5]"

@testset "a kink inside a block" begin
    sp = sq_spec([Instrument(driver = :phil, sector = SQ_S5, across = :common, profile = :free,
                             prior_sd = 0.05)],
                 [Target(readout = readout(:sectoral, :output; sector = SQ_S5), periods = 2:3,
                         values = 1.02)]; frame = :none, on_miss = :report, engine = :sequential)
    f = sq_reported(() -> sq_fit("a cap on output in each block", sp, SQ_MC, SQ_YC),
                    (:info, sq_whole("fit_baseline: the fit converged on a kink, $SQ_CAPN in \
                     period 2 at its upper switching at the solution; fit.identification holds \
                     the piece with it active, fit.kink the other"));
                    allow = (r"^frame = :none: ",), min_level = Test.Logging.Info)
    @test f.status === :converged && nrow(f.blocks) == 2
    @test f.kink.bound == (2, SQ_CAPN, :upper) && f.kink.n == [1.0, 0.0]
    @test nrow(f.kinks) >= 1 && SQ_CAPN in f.kinks.variable
end

@testset "a bound and a monotone row active in their blocks, on levels" begin
    ins = [Instrument(driver = :phil, region = SQ_A, across = :common, profile = :free,
                      prior_sd = 10.0, upper = 0.005),
           Instrument(driver = :lref, region = SQ_B, profile = :free, prior_sd = 10.0,
                      monotone = true)]
    sp = sq_spec(ins, SQ_TF; metric = :level, on_miss = :report)
    fj, fs = sq_reported(() -> sq_both("bound and monotone row", sp))
    ds = fs.design
    G, h, what = _bf_constraints(ds)
    L = _sq_layout(ds)
    act = _bf_active(G, h, fs.p)
    @test any(act[i] for i in L.blocks[1].grows if what[i][1] !== :row)
    @test any(act[i] for i in L.blocks[2].grows if what[i][1] === :row)
    # each row in the block of the columns it reads
    rows = [i for (i, w) in enumerate(what) if w[1] === :row]
    @test !isempty(rows) && all(i -> any(b -> i in b.grows &&
                                              all(in(b.cols), findall(!iszero, G[i, :])),
                                              L.blocks), rows)
    @test all(G * fs.p .<= h .+ 1e-12)
    # a block's identification holds its active rows: the second block's row too
    r2 = [i for i in L.blocks[2].grows if act[i] && what[i][1] === :row]
    @test !isempty(r2) &&
          all(i -> !any(fs.identification.parameters.free[findall(!iszero, G[i, :])]), r2)
    t = fs.shortfalls
    @test any(startswith("block 1, period 2: exact targets missed"), t)
    @test any(startswith("block 2, period 3: exact targets missed"), t)
    @test fs.objective >= fj.objective
    println("bound and monotone row: objective sequential ", fs.objective, ", joint ",
            fj.objective)
end

@testset "a mean-zero instrument over two regions" begin
    ins = [Instrument(driver = :lref, region = [SQ_A, SQ_B], across = :mean_zero,
                      profile = :free, prior_sd = 10.0)]
    tg = sq_reads(ins, [SQ_GA], [0.01, -0.004, 0.006], 2:4)
    fj, fs = sq_both("mean zero", sq_spec(ins, tg))
    @test fs.status === :converged && fs.met
    @test maximum(abs, fs.p .- fj.p) <= 1e-9
    @test all(t -> abs(log(fs.dyn.lref(SQ_A, t)) + log(fs.dyn.lref(SQ_B, t))) <= 1e-12, 1:4)
end

@testset "additive instruments: the deficit and a payroll rate" begin
    mm = build(SQ_D, ModelOptions(fiscal_instrument = :lump_sum, payroll_tax = 0.1,
                                  capital_tax = 0.05, fiscal = :balanced,
                                  public_agents = :regional, baseline_scale = true))
    dy = dynoff(n_periods = 4, stock_path = :law, debt_interest = 0.02,
                debt_accumulation = :deficit, debt0 = 0.3 .* SQ_D.bhi_r,
                sector_accounts = true)
    ins = [Instrument(driver = :deficit, region = SQ_A, profile = :free, prior_sd = 100.0),
           Instrument(driver = :payroll_tax, region = SQ_B, profile = :free, prior_sd = 100.0)]
    ratio = readout_ratio(readout(:regional, :debt; region = SQ_A),
                          readout(:regional, :gdp_nominal; region = SQ_A))
    p = [0.004, -0.002, 0.003, 0.01, -0.01, 0.005]
    tg = sq_reads(ins, [ratio, SQ_GB], p, 2:4; mm, dyn = dy)
    fj, fs = sq_both("additive", sq_spec(ins, tg), mm, dy)
    @test fs.status === :converged && fs.met
    @test maximum(abs, fs.p .- fj.p) <= 1e-9 && maximum(abs, fs.p .- p) <= 1e-7
end

@testset "the scale index on the fitted paths: frame = :fitted" begin
    fj, fs = sq_both("frame fitted", sq_spec(SQ_IF, SQ_TF; frame = :fitted))
    @test fs.status === :converged && fs.met
    @test maximum(abs, fs.p .- fj.p) <= 1e-9 && fs.blocks.drift == zeros(3)
end

show(stdout, SQ_COST; allrows = true, summary = false, eltypes = false)
println()
