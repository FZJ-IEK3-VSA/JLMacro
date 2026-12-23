@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# scenarios and Monte Carlo on baselines fitted by taste, use, committed, emission factor, preset
const PB_D = load_data(datadir("example_small"))
const PB_A, PB_B = PB_D.regions[1], PB_D.regions[2]
const PB_T = 3
const PB_COST = DataFrame(case = String[], step = String[], seconds = Float64[])
const PB_DRIFT = DataFrame(case = String[], held_worst_sd = Float64[],
                           refit_worst_sd = Float64[])
const PB_EV = "the runs' household preferences differ in "
const PB_ALLOW = (FUNDS_NOTE, AUTO_EMISSIONS..., LOAD_NOTES...)

"The refusal message of f, or nothing."
pb_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"f's value, its wall time entered in the cost table under case `c` and `step`."
function pb_cost(f, c, step)
    t = time()
    x = f()
    push!(PB_COST, (c, step, round(time() - t; digits = 1)))
    return x
end

"Payroll tax at `x` in region `r` from period 2, on dyn `dy`."
pb_pay(dy, x, r = PB_A) = _with(dy; payroll_tax = (y, t) -> y == r && t >= 2 ? x : 0.0)

"`sp` fitted to targets read from a run of its design at `ptrue(name)` per parameter."
function pb_fit(sp, mm, dy, ptrue, c)
    ds = baseline_design(sp, mm, dy)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dy, ptrue.(ds.names))),
                      mm, dy)
    k = PB_T - 1
    tg = [Target(readout = t.readout, periods = 2:PB_T, values = y[(i - 1) * k .+ (1:k)],
                 sd = t.sd, sd_kind = t.sd_kind, label = t.label)
          for (i, t) in enumerate(sp.targets)]
    return pb_cost(() -> fit_baseline(_bs_spec(sp; targets = tg, uncertainty = :none), mm, dy),
                   c, "fit")
end

"Every instrumented driver path of fit f in dyn x, periods 1:T."
pb_paths(f, x) = [getfield(x, fl)(k..., t) for (fl, k) in f.design.paths
                  for t in 1:f.design.n_periods]

"The scale indices and kref of dyn x per region and period."
pb_index(x) = [getfield(x, fl)(r, t) for fl in (:scale, :scale_pop, :kref)
               for r in PB_D.regions for t in 1:PB_T]

"A map drawing one factor u per draw on driver `field` at key k from period 2."
pb_map(field, k...) = rng -> (u = 0.97 + 0.06rand(rng);
    x -> _with(x; (field => (a...) -> getfield(x, field)(a...) *
                                     (Base.front(a) == k && a[end] >= 2 ? u : 1.0),)...))

"Baseline case `c` checked held, refitted, by fingerprint, in groups and under Monte Carlo."
function pb_check(c)
    f, mm, n = c.f, c.mm, c.name
    @test f.status === :converged && f.met && all(f.targets.met)
    # held: the fit's own dyn gives its paths back, its run the fitted values bit for bit
    w = apply_baseline(f, mm, f.user)
    @test pb_paths(f, w) == pb_paths(f, f.dyn)
    r = run_dynamics(deepcopy(mm), w; measured = f.measured)
    @test baseline_read(f.design, r, mm, f.user) == f.targets.fitted
    # held paths identical across a group of two policies, and equal to the fit's
    g = baseline_group(f, mm, [("base", f.user), ("pol", c.pol), ("pol2", c.pol2)])
    a, b = last(g.scenarios[2]), last(g.scenarios[3])
    @test g.scenarios[1][2] === f.dyn && all(x -> x === f, values(g.fits))
    @test pb_paths(f, a) == pb_paths(f, b) == pb_paths(f, f.dyn)
    @test pb_index(a) == pb_index(b) == pb_index(f.dyn)
    # fingerprint: a build without the instrument's switch, refused; declared, its need refused
    @test startswith(pb_msg(() -> apply_baseline(f, c.other, c.pol)),
                     "scenario baseline: ModelOptions $(c.switch) differ from the fit's; ")
    @test occursin("cannot move here", pb_msg(() -> apply_baseline(f, c.other, c.pol;
                                                                   changes = [c.switch])))
    # refit: the policy fitted to the baseline's targets again
    rf = pb_cost(() -> refit_baseline(f, mm, c.pol), n, "refit")
    @test rf.status === :converged && rf.met && all(rf.targets.met)
    @test rf.reference.p == f.p && all(rf.reference.targets.equal)
    @test pb_paths(f, rf.dyn) != pb_paths(f, f.dyn)
    # effects: a held policy compares ev as usual; a refit moving preferences refuses or drops
    base = run_dynamics(deepcopy(mm), f.dyn)
    e = compare_to_baseline(run_dynamics(deepcopy(mm), a), base; frame = :regional)
    @test "ev_abs" in names(e)
    @test maximum(abs, e.gdp[e.period .>= 2]) > 0
    ro = run_dynamics(deepcopy(mm), rf.dyn)
    if c.prefs
        @test startswith(pb_msg(() -> compare_to_baseline(ro, base; frame = :regional)),
                         "compare_to_baseline: " * PB_EV)
        @test !("ev_abs" in names(compare_to_baseline(ro, base; frame = :regional,
                                                      ev_mismatch = :drop)))
    else
        @test "ev_abs" in names(compare_to_baseline(ro, base; frame = :regional))
    end
    # run_group under both modes, the refit's ev dropped where its preferences moved
    sc = [("base", f.user), ("pol", c.pol)]
    for m in (:held, :refit)
        dir = mktempdir()
        ev = m === :refit && c.prefs ? :drop : :refuse
        o = pb_cost(() -> run_group(c.d, c.opts, sc; baseline = ScenarioBaseline(f; scenario = m),
                                    reference = "base", resultsdir = dir, frames = (:regional,),
                                    ev_mismatch = ev), n, "run_group, $m")
        @test isfile(joinpath(dir, "pol_effect_regional.arrow"))
        x = compare_to_baseline(o["pol"], o["base"]; frame = :regional, ev_mismatch = :drop)
        ga = x.gdp[(x.period .>= 2) .& (x.region .== PB_A)]
        m === :held ? (@test maximum(abs, ga) > 1e-6) :
            (@test c.prefs == ("ev_abs" ∉ names(compare_to_baseline(o["pol"], o["base"];
                frame = :regional, ev_mismatch = :drop))))
    end
    # Monte Carlo: held, refitted per draw, and each scenario refitted per draw
    sh = MCSpec(baseline = f, dyn_map = c.map)
    sr = MCSpec(baseline = ScenarioBaseline(f; draw = :refit), dyn_map = c.map)
    sq = MCSpec(baseline = ScenarioBaseline(f; scenario = :refit, draw = :refit),
                dyn_map = c.map)
    s(nm, dy, sp) = MCScenario(name = nm, opts = c.opts, dyn = dy, spec = sp, ndraws = 2)
    o = pb_cost(() -> run_scenarios(c.d, [s("hb", f.user, sh), s("hp", c.pol, sh),
                                          s("rb", f.user, sr), s("rp", c.pol, sr),
                                          s("qb", f.user, sq), s("qp", c.pol, sq)]; seed = 1),
                n, "Monte Carlo, 6 scenarios, 2 draws")
    # held: the drawn path moves the targets, paired draws compare ev as usual
    dh = mc_drift(o["hb"])
    @test dh.n == fill(2, nrow(dh)) && maximum(dh.worst_sd) > 0
    eh = mc_effect(o["hp"], o["hb"])
    @test all(==(2), eh.n) && "ev_abs_mean" in names(eh)
    # refitted draws: every draw's fit converged and met, the held scenarios sharing it
    fr = o["rb"].baseline.fits
    @test fr.draw == [1, 2] && all(fr.converged) && all(fr.met) && isempty(o["rb"].baseline.dropped)
    @test isequal(o["rp"].baseline.fits, fr)
    dr = mc_drift(o["rb"])
    @test all(<=(1), dr.worst_sd)
    @test all(==(2), mc_effect(o["rp"], o["rb"]).n)
    push!(PB_DRIFT, (n, maximum(dh.worst_sd), maximum(dr.worst_sd)))
    # each scenario refitted per draw meets the targets under the policy too
    for k in ("qb", "qp")
        @test all(o[k].baseline.fits.converged) && all(o[k].baseline.fits.met)
        @test all(<=(1), mc_drift(o[k]).worst_sd)
    end
    if c.prefs
        @test startswith(pb_msg(() -> mc_effect(o["qp"], o["qb"])), "mc_effect: " * PB_EV)
        @test all(==(2), mc_effect(o["qp"], o["qb"]; ev_mismatch = :drop).n)
    else
        @test "ev_abs_mean" in names(mc_effect(o["qp"], o["qb"]))
    end
    # a drawn taste path against the fitted run: refused, or ev dropped
    if c.drawn_prefs
        @test startswith(pb_msg(() -> mc_bands(o["hb"]; against = base.agg)),
                         "mc_bands against a run: " * PB_EV)
        @test !("ev_abs_mean" in names(mc_bands(o["hb"]; against = base.agg,
                                                 ev_mismatch = :drop)))
    else
        @test "ev_abs_mean" in names(mc_bands(o["hb"]; against = base.agg))
    end
end

# taste: RegionA's household share of its largest purchase, by its taste weight
function pb_taste()
    o = ModelOptions(demand_shifters = true, baseline_scale = true, payroll_tax = 0.0)
    mm = build(PB_D, o)
    dy = dynoff(n_periods = PB_T, report_detail = :extended)
    gd = PB_D.sectors[argmax(PB_D.cons0[:, 1])]
    sp = BaselineSpec(instruments = [Instrument(driver = :taste, input = gd, region = PB_A,
                                                profile = :free)],
                      targets = [Target(readout = readout_household_share(PB_A, gd),
                                        periods = 2:PB_T, values = 0.3)])
    f = pb_fit(sp, mm, dy, x -> 0.04, "taste")
    return (; name = "taste", f, mm, d = PB_D, opts = o, pol = pb_pay(dy, 0.05),
            pol2 = pb_pay(dy, 0.02, PB_B), other = build(PB_D, ModelOptions(baseline_scale = true,
                                                                            payroll_tax = 0.0)),
            switch = :demand_shifters, prefs = true, drawn_prefs = true,
            map = pb_map(:taste, gd, PB_A))
end

# use: RegionA's generation mix with every leg moving, on the generator table
function pb_use()
    gd = load_data(datadir("small_generation"))
    o = ModelOptions(production = :klems, generation_nest = :technology, share_shifters = true,
                     demand_shifters = true, baseline_scale = true, payroll_tax = 0.0)
    mm = build(gd, o)
    dy = dynoff(n_periods = PB_T, sector_accounts = true, report_detail = :extended)
    gm = generation_mix(mm; region = PB_A, periods = 2:PB_T, legs = :all,
                        values = ["coal" => [0.27, 0.24], "wind" => [0.22, 0.24]])
    f = pb_fit(BaselineSpec(; gm...), mm, dy, x -> occursin("coal", x) ? -0.05 : 0.05, "use")
    coal = "$PB_A:Production of electricity by coal"
    return (; name = "use", f, mm, d = gd, opts = o, pol = pb_pay(dy, 0.05),
            pol2 = pb_pay(dy, 0.02, PB_B),
            other = build(gd, ModelOptions(production = :klems, generation_nest = :technology,
                                           share_shifters = true, baseline_scale = true,
                                           payroll_tax = 0.0)),
            switch = :demand_shifters, prefs = true, drawn_prefs = true,
            map = pb_map(:taste, coal, PB_A))
end

# committed: under LES, RegionA's necessity by its committed quantity, labour growing
function pb_committed()
    dl = les_data(datadir("example_small"))
    o = ModelOptions(les = true, demand_shifters = true, baseline_scale = true,
                     payroll_tax = 0.0)
    mm = build(dl, o)
    dy = dynoff(n_periods = PB_T, report_detail = :extended,
                lref = (r, t) -> r == PB_A ? 1.05^(t - 1) : 1.0)
    gi = argmax([dl.cons0[i, 1] > 0 ? dl.gamma0[i, 1] / dl.cons0[i, 1] : 0.0
                 for i in eachindex(dl.sectors)])
    gd = dl.sectors[gi]
    # the committed quantity moves the LES good, so the target reads the LES goods' view
    sp = BaselineSpec(instruments = [Instrument(driver = :committed, input = gd, region = PB_A,
                                                profile = :free, upper = 0.15)],
                      targets = [Target(readout = readout_household_share(PB_A, gd;
                                                                          basis = :les_goods),
                                        periods = 2:PB_T, values = 0.3)])
    f = pb_fit(sp, mm, dy, x -> 0.03, "committed")
    other = dl.sectors[argmax([i == gi ? 0.0 : dl.cons0[i, 1] for i in eachindex(dl.sectors)])]
    return (; name = "committed", f, mm, d = dl, opts = o, pol = pb_pay(dy, 0.05),
            pol2 = pb_pay(dy, 0.02, PB_B),
            other = build(dl, ModelOptions(les = true, baseline_scale = true, payroll_tax = 0.0)),
            switch = :demand_shifters, prefs = true, drawn_prefs = true,
            map = pb_map(:taste, other, PB_A))
end

# emission factor: a sector's intensity under a carbon tax
function pb_emission()
    P = 0.25 / maximum(PB_D.co2 ./ PB_D.x0)
    o = ModelOptions(emission_factors = true, carbon = :tax, baseline_scale = true,
                     payroll_tax = 0.0)
    mm = build(PB_D, o)
    dy = dynoff(n_periods = PB_T, carbon_price = (s, t) -> t >= 2 ? P : 0.0)
    j = sectors_in(PB_D, 1)[argmax(PB_D.co2[sectors_in(PB_D, 1)])]
    sec = PB_D.sectors[j]
    ro = readout_ratio(readout(:sectoral, :co2; sector = sec),
                       readout(:sectoral, :output; sector = sec))
    sp = BaselineSpec(instruments = [Instrument(driver = :emission_factor, sector = sec,
                                                profile = :free)],
                      targets = [Target(readout = ro, periods = 2:PB_T, values = 0.1)])
    f = pb_fit(sp, mm, dy, x -> -0.03, "emission factor")
    return (; name = "emission factor", f, mm, d = PB_D, opts = o,
            pol = _with(dy; carbon_price = (s, t) -> t >= 2 ? 2P : 0.0), pol2 = pb_pay(dy, 0.05),
            other = build(PB_D, ModelOptions(carbon = :tax, baseline_scale = true,
                                             payroll_tax = 0.0)),
            switch = :emission_factors, prefs = false, drawn_prefs = false,
            map = pb_map(:emission_factor, sec))
end

# the structural preset with its three blocks, shares by contrasts, a break at 3 for a policy step
function pb_structural()
    o = ModelOptions(baseline_scale = true, demand_shifters = true, emission_factors = true,
                     payroll_tax = 0.0)
    mm = build(PB_D, o)
    dy = dynoff(n_periods = PB_T, sector_accounts = true)
    sp = structural(mm, dy; periods = 2:PB_T, gdp = [PB_A => 1.0, PB_B => 1.0],
                    shares = ["RegionA:g2" => 0.1, ["RegionA:g3", "RegionA:g5"] => 0.2],
                    intensity = ["RegionA:g3" => 0.1, PB_A => 0.1], breaks = [3])
    pt(x) = startswith(x, "growth") ? 0.015 : startswith(x, "share") ?
            (occursin("contrast 1", x) ? 0.02 : -0.015) : -0.03
    f = pb_fit(sp, mm, dy, pt, "structural")
    gd = PB_D.sectors[argmax(PB_D.cons0[:, 1])]
    return (; name = "structural", f, mm, d = PB_D, opts = o, pol = pb_pay(dy, 0.05),
            pol2 = pb_pay(dy, 0.02, PB_B),
            other = build(PB_D, ModelOptions(baseline_scale = true, demand_shifters = true,
                                             payroll_tax = 0.0)),
            switch = :emission_factors, prefs = false, drawn_prefs = true,
            map = pb_map(:taste, gd, PB_A))
end
