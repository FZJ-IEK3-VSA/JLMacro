@isdefined(CS_MB) || include(joinpath(@__DIR__, "baseline_fit_big_setup.jl"))

# the scale the floor warning advises; the coal cell's low labour falls under the factor floor
const CS_D100 = test_warns(() -> load_data(datadir("example_big"); scale = 100.0),
    Regex("^" * cs_quote("factor income below the solver's resolution (factor_market_floor = \
    1.0e-5) is moved into its sector's production tax: low labour of $CS_COAL " *
    "(2.2922550785587884e-6); a moved tier's heads and hours join its sector's largest tier; to \
    keep them, load with a scale below 100.0") * "\$"); allow = LOAD_NOTES)
const CS_M100 = build(CS_D100, ModelOptions(trade = :mrio, cell_productivity = true,
                                            baseline_scale = true))

@testset "at the advised scale a polish of two floors holds, and the small cells stay noisy" begin
    # twice the floor at this scale, 8.89e-10: the least polish a fit keeps
    dy = _with(CS_YB; polish_tol = 2CS_POL)
    ds = baseline_design(cs_spec(CS_IK, CS_TC), CS_M100, dy)
    c = _bf_context(ds, CS_M100, dy)
    _bf_eval(c, [0.0], nothing)
    # no floor warning and no failed polish: the run logs nothing
    @test isempty(c.order) && !_bf_under(CS_M100, dy)
    _, cols, _ = cs_start(ds, CS_M100, dy)
    # resolved at ten times its step 0.00054: noise 5.8e-3, 1.5e-4 measured
    nt = only(cols.noise_tried)
    @test cols.status == [:ok] && length(nt) == 2 && nt[1] > 2e-3 && nt[2] < 5e-4
    ds = baseline_design(cs_spec(CS_IP, CS_TC), CS_M100, dy)
    _, cols, _ = cs_start(ds, CS_M100, dy)
    # noisy at the three steps: 5.2e-3, 9.0e-3, 7.1e-2 measured
    @test cols.status == [:noisy] && 2e-3 < minimum(only(cols.noise_tried)) < 1e-2
    # refused at the start on the noisy column, its row not called unmoved
    x = "([\\d.e-]+)"
    noisy = cs_quote("parameter \"$(ds.names[1])\": its column's noise over its slope is ") *
        "$x, $x, $x" * cs_quote(" at steps 0.00198, 0.0198, 0.198, above noise_tol = 0.001; \
        raise step, or target a readout the parameter moves more")
    m = cs_msg(() -> fit_baseline(cs_spec(CS_IP, CS_TC), CS_M100, dy))
    r = match(Regex("^fit_baseline falls short: $noisy; or set on_miss = :report to keep the \
                     fit\$"), m)
    @test r !== nothing && all(v -> 2e-3 < parse(Float64, v) < 0.1, r.captures)
end

@testset "a polish between one and two floors is warned, and the fit's runs go without it" begin
    # 1e-9 is 1.125 floors at this scale: over the model's floor, under the fit's two
    dy = _with(CS_YB; polish_tol = CS_POL)
    ds = baseline_design(cs_spec(CS_IP, CS_TC), CS_M100, dy)
    @test test_warns(() -> _polish_floor_note(CS_M100, dy)) === false
    w, under = _bf_dyn(ds, CS_M100, dy, [0.0])
    @test under && w.polish_tol === nothing && _bf_tol(CS_M100, dy) == PATH_DEFAULT_TOLERANCE
    note = Regex("^" * cs_quote("fit_baseline: polish_tol = 1.0e-9 is under 2.0 rounding floors \
        of the start's run, 1.8e-9, where a polish still stalls in some runs, so the fit's runs \
        go without it; raise polish_tol to 1.8e-9") * "\$")
    # told once; the unpolished fit's refusal, its text naming the least polish the fit keeps
    m = test_warns(() -> cs_msg(() -> fit_baseline(cs_spec(CS_IP, CS_TC), CS_M100, dy)), note)
    m0 = cs_msg(() -> fit_baseline(cs_spec(CS_IP, CS_TC), CS_M100, CS_YB))
    # where no polish is given the same text advises setting one down to that value
    @test replace(m, "raise polish_tol to 1.8e-9" => "set polish_tol down to 1.8e-9") == m0 != m &&
          occursin("above noise_tol = 0.001", m)
end

@testset "the coal cell beside ordinary instruments, recovered" begin
    ins = [CS_IK; Instrument(driver = :lref, region = "RegionC", prior_sd = 10.0);
           Instrument(driver = :phil, region = "RegionA", across = :common, prior_sd = 10.0)]
    ros = [CS_GC, readout(:regional, :gdp; region = "RegionA"),
           readout(:sectoral, :output; sector = CS_COAL)]
    p = [0.01, 0.005, -0.004]
    f = fit_baseline(cs_spec(ins, cs_targets(ins, ros, p, CS_MB, CS_YB)), CS_MB, CS_YB)
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    # measured 1.3e-12; the cell's column at its step 2.7e-3, the others at the spec's
    @test maximum(abs, f.p .- p) < 1e-10
    @test f.columns.step[2:3] == fill(FIT_STEP_DEFAULT, 2) &&
          f.columns.step[1] > 100FIT_STEP_DEFAULT
end

@testset "a chained volume a refinery with no factor income leaves undefined, refused" begin
    s = "RegionC:Coke oven and petroleum refinery"
    tg = [Target(readout = readout(:sectoral, :value_added; sector = s), periods = 2:3,
                 values = 1.0)]
    dy = _with(CS_YB; gdp_index = :chained, sector_accounts = true)
    ins = [Instrument(driver = :lref, region = "RegionC")]
    @test cs_msg(() -> fit_baseline(cs_spec(ins, tg), CS_MB, dy)) == "fit_baseline: the run at \
        the start is not usable: target row \"value_added, $s, period 2\" reads NaN; drop that \
        target, or read what the run defines there"
end
