@isdefined(CS_MB) || include(joinpath(@__DIR__, "baseline_fit_big_setup.jl"))

@testset "the coal cell's capital at the step its cell sets, at the default tolerance" begin
    ds = baseline_design(cs_spec(CS_IK, CS_TC), CS_MB, CS_YB)
    jc = findfirst(==(CS_COAL), CS_DB.sectors)
    # at the spec's step the solve does not move: the slope is 0.0 exactly
    @test cs_read(ds, CS_MB, CS_YB, [FIT_STEP_DEFAULT]) == cs_read(ds, CS_MB, CS_YB, [0.0])
    J, cols, _ = cs_start(ds, CS_MB, CS_YB)
    # the margin over the cell: 10 * 1e-6 / 3.71e-3 = 2.70e-3
    @test cols.step[1] ≈ RESOLUTION_MARGIN * PATH_DEFAULT_TOLERANCE / CS_DB.kd0[jc] rtol = 1e-14
    # measured 2.5e-4, a slope of 5.3e-3 and 1.1e-2 of RegionC's product
    @test cols.status == [:ok] && cols.noise[1] < 5e-4 && all(>(5e-3), J)
end

@testset "the coal cell under a polish below the floor: the unpolished fit, one warning" begin
    dy = _with(CS_YB; polish_tol = CS_POL)
    J0, c0, _ = cs_start(baseline_design(cs_spec(CS_IK, CS_TC), CS_MB, CS_YB), CS_MB, CS_YB)
    J, cols, _ = cs_start(baseline_design(cs_spec(CS_IK, CS_TC), CS_MB, dy), CS_MB, dy)
    # every polish would stall, so the fit's runs take none: the columns bit for bit
    @test J == J0 && isequal(cols, c0) && cols.status == [:ok]
    tg = cs_targets(CS_IK, [CS_GC], [0.01], CS_MB, CS_YB)
    sp = cs_spec(CS_IK, tg; max_iter = 1, on_miss = :report)
    rec, f = Test.collect_test_logs(() -> fit_baseline(sp, CS_MB, dy))
    msgs = string.(getfield.(rec, :message))
    # the floor once a call, and no stalled polish: the growth check runs as the fit's runs do
    @test count(==(CS_FLOOR), msgs) == 1 && !any(m -> occursin("SLOW_PROGRESS", m), msgs)
    @test nrow(f.logs) == 0 && f.dyn.polish_tol === nothing && f.user.polish_tol == CS_POL
    _, f0 = Test.collect_test_logs(() -> fit_baseline(sp, CS_MB, CS_YB))
    @test f.p == f0.p && f.jacobian == f0.jacobian && isequal(f.targets, f0.targets) &&
          isequal(f.columns, f0.columns) && f.evaluations == f0.evaluations
end

@testset "a small phic cell: resolved at the default tolerance, at its step under polish_tol" begin
    ds = baseline_design(cs_spec(CS_IP, CS_TC), CS_MB, CS_YB)
    J, cols, _ = cs_start(ds, CS_MB, CS_YB)
    z = CS_DB.Z0[findfirst(==("RegionC:g3"), CS_DB.sectors), findfirst(==(CS_COAL), CS_DB.sectors)]
    @test cols.step[1] ≈ RESOLUTION_MARGIN * PATH_DEFAULT_TOLERANCE / z rtol = 1e-14
    # measured 4.6e-4 at the step 9.9e-3
    @test cols.status == [:ok] && cols.noise[1] < 6e-4
    dy = _with(CS_YB; polish_tol = CS_POL)
    Jp, cp, _ = cs_start(baseline_design(cs_spec(CS_IP, CS_TC), CS_MB, dy), CS_MB, dy)
    # with a stalled polish in each run the noise is 1.2e-3, over noise_tol; without, the same runs
    @test Jp == J && isequal(cp, cols) && cp.status == [:ok]
end
