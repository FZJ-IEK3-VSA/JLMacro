@isdefined(BA_I1) || include(joinpath(@__DIR__, "baseline_fit_accept_setup.jl"))

# acceptance of the joint estimator: invariances, both Jacobians, exact rows, inequalities, outcomes
const BA_F1 = ba_fit("plain", ba_spec(BA_I1, BA_T1))

@testset "invariance to target and instrument order" begin
    f0 = BA_F1
    @test f0.status === :converged && f0.met
    # the compromise misses by up to 1.15 sd on RegionA
    @test 1 < maximum(abs, f0.targets.miss_sd) < 2
    ft = ba_fit("targets reversed", ba_spec(BA_I1, reverse(BA_T1)))
    o = [4, 5, 6, 1, 2, 3]
    # measured: 2.4e-13 in p, 2.2e-13 relative in the fitted values
    @test maximum(abs, ft.p .- f0.p) < 1e-12
    @test maximum(abs, ft.targets.fitted[o] .- f0.targets.fitted) <
          1e-12 * maximum(abs, f0.targets.fitted)
    @test ft.targets.name[o] == f0.targets.name
    fi = ba_fit("instruments reversed", ba_spec(reverse(BA_I1), BA_T1))
    # measured 8.7e-19 in p, the fitted values equal; unpermuted the parameters differ by 1.8e-2
    @test maximum(abs, fi.p[[3, 1, 2]] .- f0.p) < 1e-17
    @test maximum(abs, fi.p .- f0.p) > 1e-2
    @test maximum(abs, fi.targets.fitted .- f0.targets.fitted) <
          1e-15 * maximum(abs, f0.targets.fitted)
end

# bounds on p, fitted, objective and Jacobian, the last three relative, at the orders measured
const BA_UNITS = [0.2 => (1e-12, 1e-12, 5e-11, 1e-9), 1e5 => (3e-9, 1e-8, 1e-5, 1e-6)]

@testset "invariance to units: the table at scale $s, targets and sds alike" for (s, tol) in
                                                                                 BA_UNITS
    d = load_data(datadir("example_small"); scale = s)
    m = build(d, ModelOptions(; BA_OPTS...))
    f = ba_fit("scale $s", ba_spec(BA_I1, ba_soft([BA_GA, BA_GB], BA_Y1; s)), m)
    f0 = BA_F1
    @test f.status === :converged
    # measured at 0.2: 1.5e-13, 9.7e-14, 6.3e-12, 1.2e-10; at 1e5: 9.1e-10, 2.8e-9, 3.0e-6, 3.2e-7
    @test maximum(abs, f.p .- f0.p) < tol[1]
    @test maximum(abs, s .* f.targets.fitted .- f0.targets.fitted) <
          tol[2] * maximum(abs, f0.targets.fitted)
    @test abs(f.objective / f0.objective - 1) < tol[3]
    @test maximum(abs, s .* f.jacobian .- f0.jacobian) < tol[4] * maximum(abs, f0.jacobian)
end

@testset "invariance to units at scale 1e5 under polish_tol = 1e-10, against scale 1" begin
    s = 1e5
    m = build(load_data(datadir("example_small"); scale = s), ModelOptions(; BA_OPTS...))
    dy = _with(BA_DYN; polish_tol = 1e-10)
    f = ba_fit("scale 1e5, polish 1e-10", ba_spec(BA_I1, ba_soft([BA_GA, BA_GB], BA_Y1; s)), m,
               dy)
    f0 = BA_F1
    # every polish succeeds: no run logs, and the solution's run polishes each period once
    @test f.status === :converged && nrow(f.logs) == 0
    r = run_dynamics(deepcopy(m), f.dyn; measured = f.measured)
    @test all(r.status.polishes .== 1) && all(r.status.solves .== 1)
    # measured: objective 2.1e-10 relative (3.0e-6 unpolished), Jacobian 2.5e-9 (3.2e-7)
    @test abs(f.objective / f0.objective - 1) < 1e-9
    @test maximum(abs, s .* f.jacobian .- f0.jacobian) < 1e-8 * maximum(abs, f0.jacobian)
    # measured: p 9.8e-14 (9.1e-10 unpolished), fitted 1.8e-13
    @test maximum(abs, f.p .- f0.p) < 1e-11
    @test maximum(abs, s .* f.targets.fitted .- f0.targets.fitted) <
          1e-11 * maximum(abs, f0.targets.fitted)
    @test f.iterations == 6 && BA_F1.iterations == 6
end

const BA_FLOOR1 =
    r"^fit_baseline: the run at the start is not usable: the run stops: period 4's scale index 403\.0 takes RegionA's largest table value to 1\.59e9, "
const BA_FLOOR2 =
    r"which leaves a rounding floor of up to 1\.42e-6 in the solve's residuals, at or above PATH's convergence tolerance 1\.0e-6; load the table with scale = 10\.0; give a start whose run solves every period$"

@testset "invariance to the start and repetition, plain build" begin
    f0 = BA_F1
    fs = [ba_fit("start $s", ba_spec(BA_I1, BA_T1); start = fill(s, 3)) for s in (-2.0, 1.0)]
    # measured 5.1e-13 from -2 and 1.0e-10 from 1; it grows from 8.8e-12 at a start of 0.5
    for f in fs
        @test f.status === :converged
        @test maximum(abs, f.p .- f0.p) < 3e-10
        @test abs(f.objective / f0.objective - 1) < 1e-10
    end
    # beyond, from 2 per period the scale index takes the table past the solve's rounding floor
    m = ba_msg(() -> fit_baseline(ba_spec(BA_I1, BA_T1), BA_MM, BA_DYN; start = fill(2.0, 3)))
    @test m !== nothing && occursin(Regex(BA_FLOOR1.pattern * BA_FLOOR2.pattern), m)
    f2 = ba_fit("plain again", ba_spec(BA_I1, BA_T1))
    @test isequal(f2.p, f0.p) && isequal(f2.targets, f0.targets) &&
          isequal(f2.jacobian, f0.jacobian)
    # the bit-for-bit check tells a fit from another start apart
    @test !isequal(fs[1].p, f0.p)
end

@testset "both Jacobians reach one fit; the forward Jacobian by hand" begin
    f0 = BA_F1
    fc = ba_fit("plain, central", ba_spec(BA_I1, BA_T1; jacobian = :central))
    @test fc.status === :converged && all(fc.trace.central)
    # measured: p 2.2e-11, objective 5.6e-12 relative, Jacobian 1.1e-10 relative
    @test maximum(abs, fc.p .- f0.p) < 1e-10
    @test abs(fc.objective / f0.objective - 1) < 1e-10
    @test maximum(abs, fc.jacobian .- f0.jacobian) < 1e-9 * maximum(abs, f0.jacobian)
    @test ba_hand(f0) < 1e-4
    # the check tells a column from its neighbour: swapped, the slopes miss by order one
    g = BA_F1
    sw = (; design = g.design, p = g.p, jacobian = g.jacobian[:, [2, 1, 3]])
    @test ba_hand(sw) > 0.5
end

const BA_XI = [Instrument(driver = :phil, sector = BA_SA[1:3], profile = :free, prior_sd = 0.01)]
const BA_XT = [Target(readout = BA_GA, periods = 2:4,
                      values = only(ba_reads(BA_XI, [BA_GA], 0.01 .* sin.(1:9))))]
const BA_FX = ba_fit("free paths, exact product", ba_spec(BA_XI, BA_XT))

@testset "exact product under informative priors, more parameters than targets" begin
    f = BA_FX
    @test length(f.p) == 9 && all(f.targets.exact)
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured 6 Jacobians and 117 runs; with the exact rows unmarked 15, the same p to 7.1e-10
    @test f.iterations <= 8
    # measured: the largest miss 1.9e-3 sd
    @test maximum(abs, f.targets.miss_sd) < 1e-2
end

@testset "exact product held as equalities: met to the solves' precision, the same p" begin
    f = ba_fit("free paths, exact product held", ba_spec(BA_XI, BA_XT; exact_rows = :constrained))
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured 5 Jacobians and 98 runs, the largest miss 5.9e-9 sd, p off the weighted's by 3.7e-8
    @test f.iterations <= BA_FX.iterations && f.evaluations <= BA_FX.evaluations
    @test maximum(abs, f.targets.miss_sd) < 1e-6
    @test maximum(abs, f.p .- BA_FX.p) < 1e-6
end

const BA_PM = [0.01, -0.01, 0.01]

"A free path on RegionA's labour productivity, monotone or not."
ba_mono(m) = [Instrument(driver = :phil, region = BA_A, across = :common, profile = :free,
                         prior_sd = 0.05, monotone = m)]

@testset "monotone: the driver held flat where the free fit falls" begin
    y = only(ba_reads(ba_mono(false), [BA_GA], BA_PM))
    tg = [Target(readout = BA_GA, periods = 2:4, values = y, sd = 1e-4 .* y)]
    fu = ba_fit("monotone off", ba_spec(ba_mono(false), tg))
    # measured: the free fit recovers -0.01 in period 3 to 1.8e-7
    @test fu.status === :converged && abs(fu.p[2] + 0.01) < 1e-6
    fm = ba_fit("monotone on", ba_spec(ba_mono(true), tg))
    ds = fm.design
    @test fm.status === :converged
    # measured: exactly flat in period 3, the rows A p - b at -5.0e-3, 0.0, -5.0e-3
    @test fm.p[2] == 0.0 && maximum(ds.A * fm.p .- ds.b) <= 0
    @test any(ds.A * fu.p .> ds.b)
    @test fm.rows.row == [2] && fm.rows.value == [0.0] && fm.rows.multiplier[1] > 0
    @test all(==(:none), fm.parameters.on_bound)
end

@testset "bounds under :mean_zero are rows of A, one binding" begin
    ins(u) = [Instrument(driver = :phil, sector = BA_SB[1:3], across = :mean_zero, prior_sd = 0.05,
                         upper = u)]
    e = [0.01, -0.006, -0.004]
    ros = [readout(:sectoral, :output; sector = s) for s in BA_SB[1:3]]
    ds = baseline_design(ba_spec(ins(Inf), [Target(readout = ros[1], periods = 2:4, values = 1.0)]),
                         BA_MM, BA_DYN)
    ys = ba_reads(ins(Inf), ros, ds.E \ e)
    tg = [Target(readout = r, periods = 2:4, values = y, sd = 1e-4 .* y) for (r, y) in zip(ros, ys)]
    f = ba_fit("mean zero, upper 0.005", ba_spec(ins(0.005), tg))
    g = f.design.E * f.p
    @test f.status === :converged && size(f.design.A, 1) == 3 && all(isinf, f.design.upper)
    # measured: the first key's growth 0.005 plus one rounding unit, mean 0 to 1e-18
    @test f.rows.row == [1] && f.rows.multiplier[1] > 0
    @test abs(g[1] - 0.005) <= eps(0.005) && maximum(f.design.A * f.p .- f.design.b) <= eps(0.005)
    @test abs(sum(g)) < 1e-17 && all(g[2:3] .< 0.005)
    # measured 3.1e-10
    @test f.optimality < 1e-8
end

@testset "an infeasible set refused before any run" begin
    dy = _with(BA_DYN; phil = (s, t) -> s in BA_SB[1:3] ? 0.99^(t - 1) : 1.0)
    ins = [Instrument(driver = :phil, sector = BA_SB[1:3], across = :mean_zero, monotone = true)]
    tg = [Target(readout = BA_GB, periods = 2:4, values = 1.0)]
    @test ba_msg(() -> fit_baseline(ba_spec(ins, tg), BA_MM, dy)) == "fit_baseline: no parameters \
        meet the bounds and the rows together; widen lower and upper, or drop monotone"
end

const BA_IN = [Instrument(driver = :phil, region = BA_A, across = :common, prior_sd = 0.02),
               Instrument(driver = :lref, region = BA_B, across = :common, prior_sd = 0.02)]
const BA_PN = [0.012, -0.007]
const BA_YN = ba_reads(BA_IN, [BA_GA, BA_GB], BA_PN)
const BA_TN = [Target(readout = BA_GA, periods = 2:4, values = BA_YN[1]),
               Target(readout = BA_GB, periods = 2:4, values = BA_YN[2])]
const BA_FN = ba_fit("six exact rows, consistent", ba_spec(BA_IN, BA_TN))

const BA_MISSED = ba_missed(["gdp, $BA_A, period 3" => "-3.57", "gdp, $BA_A, period 4" => "2.14"])

@testset "near-dependent exact targets: consistent, met" begin
    f = BA_FN
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured 1.9e-12; the largest miss 5.5e-6 sd
    @test maximum(abs, f.p .- BA_PN) < 1e-10
    @test maximum(abs, f.targets.miss_sd) < 1e-4
end

@testset "near-dependent exact targets off by 5e-6: the weighted compromise, by on_miss" begin
    v = copy(BA_YN[1])
    v[2] *= 1 + 5e-6
    sp = ba_spec(BA_IN, [Target(readout = BA_GA, periods = 2:4, values = v), BA_TN[2]];
                 on_miss = :report)
    f = test_warns(() -> ba_fit("six exact rows, inconsistent", sp),
                   ba_whole(BA_FALLS * BA_MISSED))
    @test f.status === :converged && !f.met && f.converged && f.shortfalls == [BA_MISSED]
    @test f.targets.met == [true, false, false, true, true, true]
    # the linearised problem solved apart: central differences at the consistent fit
    c = BA_FN
    ds, h = c.design, 1e-5
    e(j) = h .* ((1:2) .== j)
    J = reduce(hcat, [(ba_at(c, c.p .+ e(j)) .- ba_at(c, c.p .- e(j))) ./ 2h for j in 1:2])
    y0 = ba_at(c, c.p)
    sd = f.targets.sd
    d = (f.targets.value .- y0) ./ sd
    dl = [J ./ sd; ds.E ./ ds.esd] \ [d; -(ds.E * c.p .- ds.e0) ./ ds.esd]
    m = J * dl .+ y0 .- f.targets.value
    # measured: p 2.5e-12 off the solve apart, misses 2.3e-5 sd, 2e-11 of the product
    @test maximum(abs, f.p .- (c.p .+ dl)) < 1e-11
    @test maximum(abs, (f.targets.miss .- m) ./ sd) < 1e-4
    # the miss left on the moved row alone is 5 sd, which the split cuts to 3.57
    @test maximum(abs, (f.targets.miss .- (y0 .- f.targets.value)) ./ sd) > 1
    @test ba_msg(() -> fit_baseline(ba_spec(BA_IN, sp.targets), BA_MM, BA_DYN)) ==
          BA_FALLS * BA_MISSED * BA_KEEP
end

const BA_IB = [Instrument(driver = :phil, region = BA_A, across = :common, prior_sd = 0.02,
                          upper = 0.005), BA_IN[2]]
const BA_BOUND = ba_missed(["gdp, $r, period $t" => v for (r, t, v) in
                            zip(repeat([BA_A, BA_B]; inner = 3), [2, 3, 4, 2, 3, 4],
                                ["-6680.0", "-13300.0", "-19900.0", "-21.9", "-43.1", "-63.8"])],
                           ", with \"phil #1, periods 2-4\" on a bound")

@testset "a bound on a parameter the targets need, by on_miss" begin
    sp = ba_spec(BA_IB, BA_TN; on_miss = :report)
    f = test_warns(() -> ba_fit("needed parameter bounded", sp),
                   ba_whole(BA_FALLS * BA_BOUND))
    @test f.status === :converged && !f.met && f.shortfalls == [BA_BOUND]
    @test f.p[1] == 0.005 && f.parameters.on_bound == [:upper, :none]
    @test f.parameters.multiplier[1] > 0 && f.parameters.multiplier[2] == 0
    @test !any(f.targets.met) && nrow(f.run_bounds) == 0
    @test ba_msg(() -> fit_baseline(ba_spec(BA_IB, BA_TN), BA_MM, BA_DYN)) ==
          BA_FALLS * BA_BOUND * BA_KEEP
end

show(stdout, BA_COST; allrows = true, summary = false, eltypes = false)
println()
