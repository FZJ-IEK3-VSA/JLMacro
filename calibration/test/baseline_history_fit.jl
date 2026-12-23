@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(HF_D) || include(joinpath(@__DIR__, "baseline_history_fit_setup.jl"))

# history targets fitted: ratio families, deflators, endpoints, hindcasts and priors
@testset "generated table: each family's base value is period 1, its target the run's" begin
    # the spending side is the regional agents', read on the regional build below
    fams = setdiff(collect(keys(HISTORY_FAMILIES)), HF_RATIOS[2:end])
    h = targets_from_data(HF_D, HF_D1; years = 2, families = filter(!=(:generation_mix), fams),
                          deflator = HF_DEF, share_rows = :all)
    worst = 0.0
    for (i, tg) in enumerate(h)
        v = readout_values(tg.readout, HF_RES, HF_MM, HF_DYN3)
        r = h.table[h.table.target .== i, :]
        HISTORY_FAMILIES[r.family[1]].kind === :share && @test v[1] ≈ r.base[1] rtol = 1e-12
        worst = max(worst, abs(v[3] / tg.values[1] - 1))
    end
    @test worst <= 1e-12
    @test Set(h.table.family) == Set(filter(!=(:generation_mix), fams))
end

@testset "ratio families: period 1 from the tables, wedges and valuations, the run at the end" begin
    for so in (:gdp, :absorption)
        h = targets_from_data(HF_D, HF_D1R, HF_MR; years = 2, families = HF_RATIOS,
                              share_of = so)
        @test length(h) == 15
        for (i, tg) in enumerate(h)
            v = readout_values(tg.readout, HF_RESR, HF_MR, HF_DYN3)
            @test v[1] ≈ h.table.base[h.table.target .== i][1] rtol = 1e-12
            @test v[3] ≈ tg.values[1] rtol = 1e-12
        end
    end
    # period 1 of a table whose public columns carry product taxes, at either valuation
    df = test_warns(() -> load_data(datadir("example_small"); consumer_tax_split = :final_use),
                    r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                    allow = LOAD_NOTES)
    @test all(df.tg0 .> 0) && all(df.ti0 .> 0)
    mf = build(df, ModelOptions(public_agents = :regional))
    fs = [HF_RATIOS; :value_added_shares]
    for val in (:market, :factor_cost), so in (:gdp, :absorption)
        dy = dynoff(n_periods = 1, sector_accounts = true, report_detail = :extended,
                    gdp_valuation = val)
        reset_model!(mf)
        res = run_dynamics(mf, dy)
        @test [_hs_gdp(df, ri, val) for ri in eachindex(HF_R)] ≈ res.regional.gdp_nominal rtol =
            1e-12
        h = targets_from_data(df, df, mf; years = 1, families = fs, valuation = val,
                              share_of = so)
        @test all(readout_values(tg.readout, res, mf, dy)[1] ≈
                  h.table.base[h.table.target .== i][1] for (i, tg) in enumerate(h))
    end
end

@testset "ratio families: the known drivers recovered, on GDP and on absorption" begin
    for so in (:gdp, :absorption)
        h = targets_from_data(HF_D, HF_D1R, HF_MR; years = 2, families = HF_RATIOS,
                              share_of = so)
        f = hf_fit("ratio families, share of $so", hf_ins(), h, HF_DYN3, HF_P; mm = HF_MR)
        @test f.status === :converged && f.met
        @test nrow(f.targets) == 15 && maximum(abs, f.p .- HF_P) <= 1e-9
    end
end

const HF_RESO = hf_run(hf_ins(regions = HF_RO), HF_PO, HF_DYN3; mm = HF_MO)
const HF_D1O = hf_data(HF_RESO, HF_DO, 3)

@testset "the system's ratios: period 1 from the tables, the run at the end, drivers found" begin
    # the default build: national agents, every ratio at the system's level without asking
    for (m, res, d1, lv) in ((HF_MO, HF_RESO, HF_D1O, :auto),
                             (HF_MOR, nothing, nothing, :aggregate))
        res = something(res, hf_run(hf_ins(regions = HF_RO), HF_PO, HF_DYN3; mm = m))
        d1 = something(d1, hf_data(res, HF_DO, 3))
        for so in (:gdp, :absorption)
            h = targets_from_data(HF_DO, d1, m; years = 2, families = HF_RATIOS, share_of = so,
                                  level = lv)
            t = h.table
            # :auto keeps the labour share by region; :aggregate reads it for the system too
            nw = lv === :auto ? 4 : 5
            @test count(occursin.(", world", t.label)) == nw && length(h) == (lv === :auto ?
                nw + length(HF_RO) : nw)
            for (i, tg) in enumerate(h)
                v = readout_values(tg.readout, res, m, HF_DYN3)
                @test v[1] ≈ t.base[t.target .== i][1] rtol = 1e-12
                @test v[3] ≈ tg.values[1] rtol = 1e-12
            end
            # more ratios than drivers, each driver moving its own region's share of the whole
            f = hf_fit("system ratios, $(m.opts.public_agents) agents, share of $so",
                       hf_ins(regions = HF_RO), h, HF_DYN3, HF_PO; mm = m)
            @test f.status === :converged && f.met
            @test maximum(abs, f.p .- HF_PO) <= 1e-9
        end
    end
    # the regional level on the national build is refused before any run
    @test_throws Refusal targets_from_data(HF_DO, HF_D1O, HF_MO; years = 2,
                                           families = [:trade_shares], level = :regional)
end

@testset "default families, no deflator: the known drivers recovered" begin
    h = targets_from_data(HF_D, HF_D1; years = 2)
    f = hf_fit("default families", hf_ins(), h, HF_DYN3, HF_P)
    @test f.status === :converged && f.met
    @test nrow(f.targets) == 36 && maximum(abs, f.p .- HF_P) <= 1e-9
end

@testset "volumes: the true deflator recovers the drivers, a wrong one its own drivers" begin
    h = targets_from_data(HF_D, HF_D1; years = 2, families = [:gdp], deflator = HF_DEF)
    f = hf_fit("gdp, true deflators", hf_ins(), h, HF_DYN3, HF_P)
    @test f.met && maximum(abs, f.p .- HF_P) <= 1e-9
    A = HF_R[1]
    wrong = merge(HF_DEF.gdp, Dict(A => HF_DEF.gdp[A] * 1.01))
    hw = targets_from_data(HF_D, HF_D1; years = 2, families = [:gdp], deflator = wrong)
    fw = hf_fit("gdp, RegionA deflator 1 per cent high", hf_ins(), hw, HF_DYN3, HF_P)
    @test fw.met
    # the fitted volume is the nominal growth over the deflator given
    r = hw.table[1, :]
    @test fw.targets.fitted[1] ≈ r.later / r.base / wrong[A] rtol = 1e-10
    @test hw[1].values[1] ≈ h[1].values[1] / 1.01 rtol = 1e-14
    dp = fw.p .- HF_P
    lin = f.jacobian \ (fw.targets.value .- f.targets.value)
    @test dp[1] < -1e-3 && maximum(abs, dp[2:3]) <= 1e-4
    @test maximum(abs, dp .- lin) <= 0.01 * abs(dp[1])
end

@testset "endpoint against the geometric path: interpolated rows marked, their own sd" begin
    hg = targets_from_data(HF_D, HF_D1; years = 2, families = [:gdp], deflator = HF_DEF,
                           path = :geometric, interpolated_sd = 0.01,
                           interpolated_sd_kind = :relative)
    @test hg.table.kind == repeat([:observed, :interpolated], 3)
    f = hf_fit("gdp, geometric path, soft inner rows", hf_ins(), hg, HF_DYN3, HF_P)
    @test f.met && maximum(abs, f.p .- HF_P) <= 1e-9
    inner = f.targets[.!f.targets.exact, :]
    @test nrow(inner) == 3 && all(inner.period .== 2) && all(abs.(inner.miss_sd) .<= 1)
    hx = targets_from_data(HF_D, HF_D1; years = 2, families = [:gdp], deflator = HF_DEF,
                           path = :geometric)
    ff = hf_fit("gdp, geometric path, exact, free profile", hf_ins(profile = :free), hx, HF_DYN3,
                repeat(HF_P; inner = 2))
    @test ff.met && all(ff.targets.exact)
    # period 2 sits on the geometric path: half the log growth of the endpoint
    @test ff.targets.fitted[2:2:end] .^ 2 ≈ ff.targets.fitted[1:2:end] rtol = 1e-6
end

@testset "hindcast: a family held out, both engines, bands from draws, skill" begin
    h = targets_from_data(HF_D, HF_D1; years = 2, families = [:gdp, :co2], deflator = HF_DEF)
    for (eng, unc) in ((:joint, :none), (:sequential, :none), (:joint, :draws))
        sp = BaselineSpec(instruments = hf_ins(), targets = h, engine = eng, uncertainty = unc,
                          n_draws = 50, draws_run = 4)
        t = @elapsed c = hindcast(HF_MM, HF_DYN3, sp; hold_out = :co2)
        push!(HF_COST, ("hindcast co2, $eng, $unc", nrow(c.fit.targets), length(c.fit.p),
                        c.fit.evaluations, t, maximum(abs, c.fit.p .- HF_P),
                        maximum(abs, c.held.miss_scaled)))
        @test c.fit.met && maximum(abs, c.fit.p .- HF_P) <= 1e-9
        @test nrow(c.held) == 3 && all(startswith.(c.held.label, "co2: "))
        @test all(c.held.unit .=== :relative) && maximum(abs, c.held.miss_scaled) <= 1e-8
        @test all(abs.(c.held.prior_miss_scaled) .>= 1e-3) && all(c.held.skill .>= 1 - 1e-8)
        @test c.skill >= 1 - 1e-8
        @test c.held.observed == [x.values[1] for x in h if startswith(x.label, "co2")]
        @test (c.bands !== nothing) == (unc === :draws)
        unc === :draws &&
            @test c.bands.fitted == c.held.predicted && hasproperty(c.bands, :first_mean)
        unc === :draws || continue
        # without the prior run: no skill, the fit the same
        n = hindcast(HF_MM, HF_DYN3, BaselineSpec(instruments = hf_ins(), targets = h,
                                                  uncertainty = :none);
                     hold_out = :co2, prior = false)
        @test isnan(n.skill) && all(isnan, n.held.prior) && n.held.predicted ≈ c.held.predicted
        @test all(n.held.note .== "no run at the prior, so no skill against it")
        @test all(c.held.note .== "")
    end
    # held rows the prior meets: skill undefined and noted, not a number
    sp = BaselineSpec(instruments = hf_ins(), targets = h, uncertainty = :none)
    c = hindcast(HF_MM, HF_DYN3, sp; hold_out = :co2)
    k = 0
    tg = [startswith(x.label, "co2") ?
          Target(x; values = [c.held.prior[k += 1] for _ in x.periods]) : x for x in h]
    z = hindcast(HF_MM, HF_DYN3, _bs_spec(sp; targets = tg); hold_out = :co2)
    @test all(iszero, z.held.prior_miss) && all(isnan, z.held.skill) && isnan(z.skill)
    @test all(z.held.note .== "the prior meets this row, so no skill against it")
end

@testset "hindcast: a period held out on three dates, against a prior away from the start" begin
    res = hf_run(hf_ins(), HF_P, HF_DYN4)
    tg = reduce(vcat, [collect(targets_from_data(HF_D, hf_data(res, HF_D, t); years = t - 1,
                                                 families = [:gdp],
                                                 deflator = hf_deflators(res, t)))
                       for t in 2:4])
    sp = BaselineSpec(instruments = hf_ins(), targets = tg, uncertainty = :none)
    c = hindcast(HF_MM, HF_DYN4, sp; hold_out = (periods = [4],))
    @test c.fit.met && maximum(abs, c.fit.p .- HF_P) <= 1e-9
    @test c.held.period == [4, 4, 4] && maximum(abs, c.held.miss_scaled) <= 1e-8
    @test c.skill >= 1 - 1e-8
    # a start off the prior: the prior is run apart, and reads as the start's run would not
    s = hindcast(HF_MM, HF_DYN4, sp; hold_out = (periods = [4],), start = HF_P .+ 0.001)
    @test s.held.prior ≈ c.held.prior rtol = 1e-10
    @test all(abs.(s.fit.watch.start .- s.held.prior) .> 1e-6)
    @test maximum(abs, s.fit.p .- HF_P) <= 1e-9
    soft = [Target(readout = x.readout, periods = x.periods, values = x.values, sd = 0.01,
                   sd_kind = :relative, label = x.label) for x in tg]
    q = hindcast(HF_MM, HF_DYN4, _bs_spec(sp; targets = soft); hold_out = 3)
    @test all(q.held.unit .=== :sd) && q.held.target == [3]
end

@testset "prior_from_fit on fitted paths of known growth: each rate option" begin
    res = hf_run(hf_ins(), HF_P, HF_DYN4)
    tg(res) = reduce(vcat, [collect(targets_from_data(HF_D, hf_data(res, HF_D, t);
                                                      years = t - 1, families = [:gdp],
                                                      deflator = hf_deflators(res, t)))
                            for t in 2:4])
    # a free fit of a constant-growth path: every rate, the trend's too, is that growth
    f = hf_fit("free fit, constant growth", hf_ins(profile = :free), tg(res), HF_DYN4,
               repeat(HF_P; inner = 3))
    @test f.met && maximum(abs, f.p .- repeat(HF_P; inner = 3)) <= 1e-9
    for rate in (:mean, :last, :trend)
        @test [x.prior for x in prior_from_fit(f; rate)] ≈ HF_P atol = 1e-9
    end
    # growths that change each period: the mean, the last and the trend of the level
    g = [0.01 0.03 0.02; 0.02 0.0 0.01; 0.03 0.01 0.0]
    pv = vec(g)
    rv = hf_run(hf_ins(profile = :free), pv, HF_DYN4)
    fv = hf_fit("free fit, changing growth", hf_ins(profile = :free), tg(rv), HF_DYN4, pv)
    @test fv.met && maximum(abs, fv.p .- pv) <= 1e-9
    F = [zeros(1, 3); cumsum(g; dims = 1)]
    tr = [sum(((0:3) .- 1.5) .* (F[:, k] .- sum(F[:, k]) / 4)) / 5 for k in 1:3]
    for (rate, want) in ((:mean, vec(sum(g; dims = 1)) ./ 3), (:last, g[3, :]), (:trend, tr))
        h = prior_from_fit(fv; rate, sd = :spread)
        @test [x.prior for x in h] ≈ want atol = 1e-9
        @test h.table.sd ≈ [max(sqrt(sum(abs2, g[:, k] .- sum(g[:, k]) / 3) / 2),
                                HISTORY_SD_FLOOR) for k in 1:3] atol = 1e-8
    end
end

@testset "history cost" begin
    show(stdout, MIME"text/plain"(), HF_COST; allrows = true, allcols = true)
    println()
    @test nrow(HF_COST) >= 10
end
