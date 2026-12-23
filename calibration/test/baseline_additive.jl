@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# additive instruments on example_small: the held deficit and the tax rates
const AD_D = load_data(datadir("example_small"))
const AD_A, AD_B = AD_D.regions[1], AD_D.regions[2]
const AD_TAX = (fiscal_instrument = :lump_sum, payroll_tax = 0.1, capital_tax = 0.05)
"A build of the fixture under the tax rates and `kw`."
ad_build(; kw...) = build(AD_D, ModelOptions(; AD_TAX..., kw...))
const AD_MB = ad_build(fiscal = :balanced, public_agents = :regional, baseline_scale = true)
const AD_MN = ad_build(fiscal = :balanced, baseline_scale = true)
const AD_MD = ad_build(fiscal = :deficit, public_agents = :regional, baseline_scale = true)
# debt booked under :law with a coupon, labour growing 2% a period
const AD_DYN = dynoff(n_periods = 6, lref = (r, t) -> 1.02^(t - 1), stock_path = :law,
                      debt_interest = 0.02, debt_accumulation = :deficit,
                      debt0 = 0.3 .* AD_D.bhi_r, sector_accounts = true)
const AD_G = readout(:regional, :gdp; region = AD_A)
const AD_RATIO = readout_ratio(readout(:regional, :debt; region = AD_A),
                               readout(:regional, :gdp_nominal; region = AD_A))
const AD_COST = DataFrame(fit = String[], runs = Int[], jacobians = Int[], seconds = Float64[])

"The refusal message of f, or nothing."
ad_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

ad_same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))
ad_run(mm, w; kw...) = run_dynamics(deepcopy(mm), w; kw...)
ad_spec(ins...; tg = [Target(readout = AD_G, periods = 2:6, values = 1.0)], kw...) =
    BaselineSpec(; instruments = collect(Instrument, ins), targets = tg,
                 merge((uncertainty = :none,), kw)...)
ad_design(mm, dyn, ins...; kw...) = baseline_design(ad_spec(ins...; kw...), mm, dyn)
ad_zero(ds) = zeros(length(ds.names))
"A fit, its runs, Jacobians and seconds recorded."
function ad_cost(f, name)
    t = @elapsed r = f()
    push!(AD_COST, (name, r.evaluations, r.iterations, t))
    return r
end
"The ratio of region A's debt to its nominal product in a run of `w`, periods 1:T."
ad_ratio(mm, w) = (r = ad_run(mm, w).regional; x = r[r.region .== AD_A, :];
                   x.debt ./ x.gdp_nominal)

@testset "zero increments leave each additive driver's run bit for bit" begin
    I_ = Instrument
    users = (gdef_path = (r, t) -> 2.0e4 * (1 + 0.1 * t), payroll_tax = (r, t) -> 0.12,
             capital_tax = (r, t) -> 0.06)
    cases = [(AD_MB, I_(driver = :deficit, region = AD_A)), (AD_MN, I_(driver = :deficit)),
             (AD_MB, I_(driver = :payroll_tax, region = :all)),
             (AD_MB, I_(driver = :capital_tax, region = AD_A))]
    n = 0
    for (mm, ins) in cases, frame in (:none, :linked), user in (false, true)
        f = only(BASELINE_DRIVERS[ins.driver].fields)
        # a national agent takes one opening stock
        dn = mm === AD_MN ? _with(AD_DYN; debt0 = 0.3 * sum(AD_D.bhi_r)) : AD_DYN
        dy = user ? _with(dn; f => users[f]) : dn
        phil = I_(driver = :phil, region = AD_A)
        d0, d1 = ad_design(mm, dy, phil; frame), ad_design(mm, dy, phil, ins; frame)
        w = baseline_dyn(d1, dy, ad_zero(d1))
        @test getfield(w, f) isa BaselineShift && (getfield(w, f).user === nothing) == !user
        @test ad_same(ad_run(mm, baseline_dyn(d0, dy, ad_zero(d0))), ad_run(mm, w))
        n += 1
    end
    @test n == 16
end

@testset "increments set the additive drivers as written by hand" begin
    I_ = Instrument
    ds = ad_design(AD_MB, AD_DYN, I_(driver = :phil, region = AD_A, across = :common),
                   I_(driver = :deficit, region = [AD_A, AD_B], profile = :piecewise,
                      breaks = [4]),
                   I_(driver = :payroll_tax, region = :all, across = :common, profile = :free),
                   I_(driver = :capital_tax, region = [AD_A, AD_B], across = :mean_zero,
                      weights = :value); frame = :linked)
    @test ds.names[2:3] == ["deficit #2, $AD_A, periods 2-3", "deficit #2, $AD_B, periods 2-3"]
    p = [0.01, 0.004, -0.003, 0.002, 0.001, 0.01, -0.02, 0.005, 0.0, 0.01, 0.003]
    w = baseline_dyn(ds, AD_DYN, p)
    lv = baseline_levels(ds, AD_DYN, p)
    held, d = _bl_held_deficit(AD_MB), AD_MB.d
    kv = [sum(d.kd0[sectors_in(d, ri)]) for ri in 1:2]
    c = _bl_contrasts(kv)[:, 1] .* p[11]
    for t in 2:6, (ri, r) in enumerate((AD_A, AD_B))
        s = w.scale(r, t)
        L = (min(t, 3) - 1) * p[1 + ri] + max(t - 3, 0) * p[3 + ri]
        g = held[(r,)] * s + _bl_product(d, ri) * L * s
        @test isapprox(w.gdef_path(r, t), g; rtol = 1e-14)
        @test w.payroll_tax(r, t) ≈ 0.1 + sum(p[6:(4 + t)])
        @test w.capital_tax(r, t) ≈ 0.05 + (t - 1) * c[ri]
        x = lv[(lv.field .=== :gdef_path) .& (lv.key .== Ref((r,))) .& (lv.period .== t), :]
        @test only(x.form) === :additive && only(x.log_factor) == 0 &&
              only(x.increment) ≈ L && only(x.level) == w.gdef_path(r, t) &&
              only(x.user) == held[(r,)] * s
    end
    # the regions' value-weighted capital rate moves by nothing
    @test abs(dot(kv, c)) < 1e-14 * sum(kv) * abs(p[11])
    @test all(lv.increment[lv.form .=== :factor] .== 0)
    # a hand-written path of the same values runs the same, the deficit's included
    hand = _with(w; baseline_paths = nothing, gdef_path = (r, t) -> w.gdef_path(r, t),
                 payroll_tax = (r, t) -> w.payroll_tax(r, t),
                 capital_tax = (r, t) -> w.capital_tax(r, t))
    @test ad_same(ad_run(AD_MB, hand), ad_run(AD_MB, _with(w; baseline_paths = nothing)))
end

const AD_D4 = _with(AD_DYN; n_periods = 4)

@testset "recovery of known additive paths under near-flat priors, both metrics" begin
    I_ = Instrument
    ins = [I_(driver = :deficit, region = AD_A, profile = :free, prior_sd = 100.0),
           I_(driver = :payroll_tax, region = AD_B, prior_sd = 100.0),
           I_(driver = :capital_tax, region = AD_A, prior_sd = 100.0)]
    ros = [AD_RATIO, AD_G, readout(:regional, :gdp; region = AD_B)]
    p = [0.004, -0.002, 0.003, 0.01, -0.01]
    tg0 = [Target(readout = ro, periods = 2:4, values = 1.0) for ro in ros]
    ds = ad_design(AD_MB, AD_D4, ins...; tg = tg0)
    y = baseline_read(ds, ad_run(AD_MB, baseline_dyn(ds, AD_D4, p)), AD_MB, AD_D4)
    tg = [Target(readout = ro, periods = 2:4, values = y[3 * (i - 1) .+ (1:3)])
          for (i, ro) in enumerate(ros)]
    for metric in (:log, :level)
        f = ad_cost(() -> fit_baseline(ad_spec(ins...; tg, metric), AD_MB, AD_D4),
                    "recovery, $metric")
        @test f.status === :converged && f.met
        # measured: 2.3e-11 under :log, 2.3e-11 under :level
        @test maximum(abs, f.p .- p) < 1e-7
        @test f.parameters.unit == [fill("increment per period, in units of benchmark value \
            added at factor cost", 3); fill("increment per period, in units of the rate", 2)]
    end
end

@testset "shrinkage of the deficit against its closed form, both metrics" begin
    dy = dynoff(n_periods = 4, report_detail = :extended)
    ro = readout(:regional, :deficit; region = AD_A)
    d0 = _bl_held_deficit(AD_MB)[(AD_A,)]
    U = _bl_product(AD_MB.d, 1)
    v, s, ps = d0 .+ U .* 0.02 .* (1:3), U * 0.01, 0.01
    ins = Instrument(driver = :deficit, region = AD_A, prior_sd = ps)
    ds = ad_design(AD_MB, dy, ins; tg = [Target(readout = ro, periods = 2:4, values = 1.0)])
    # on a static frame the index is one and the deficit is the held level plus U times (t - 1) p
    r = ad_run(AD_MB, baseline_dyn(ds, dy, [0.003])).regional
    x = r.deficit[r.region .== AD_A]
    @test x[1] == d0 && maximum(abs, x .- (d0 .+ U .* 0.003 .* (0:3))) <= 1e-9 * U
    for (metric, m) in ((:log, 1), (:level, 3))
        sp = ad_spec(ins; tg = [Target(readout = ro, periods = 2:4, values = v, sd = s)], metric)
        f = fit_baseline(sp, AD_MB, dy)
        a = sum(abs2, U .* (1:3) ./ s)
        @test f.status === :converged
        # measured: 0.01866667 and 0.01647059, within 1e-12 of the closed form
        @test abs(only(f.p) - 0.02 * a / (a + m / ps^2)) < 1e-9
    end
end

# debt over product a point a period above its benchmark ratio, exact
const AD_B0 = ad_ratio(AD_MB, AD_DYN)
const AD_TD = Target(readout = AD_RATIO, periods = 2:6, values = AD_B0[1] .+ 0.01 .* (1:5))
const AD_ID = Instrument(driver = :deficit, region = AD_A, profile = :free, prior_sd = 1.0)
const AD_F = ad_cost(() -> fit_baseline(ad_spec(AD_ID; tg = [AD_TD],
                                                uncertainty = :sensitivity), AD_MB, AD_DYN),
                     "debt ratio by the deficit")

@testset "debt over product held by the deficit: :law, a coupon, a balanced budget" begin
    f = AD_F
    @test f.status === :converged && f.met
    # measured: 5 Jacobians, 58 runs; misses within 1e-6 sd
    @test f.iterations <= 6 && f.evaluations <= 70
    @test maximum(abs, f.targets.miss_sd) < 1
    # unfitted the ratio falls from 0.127 to 0.066 by period 6, 1.2e6 sd off at the end
    @test maximum(abs, (AD_B0[2:6] .- AD_TD.values) ./ f.targets.sd) > 1e5
    @test minimum(f.identification.combinations.share) > 1 - 1e-6
    # three points of value added in period 2, then near flat
    @test 0.02 < f.p[1] < 0.04 && all(abs.(f.p[2:end]) .< 0.002)
    rp = fit_report(f)
    @test rp.status === :converged && nrow(rp.parameters) == 5 &&
          all(rp.parameters.unit .== "increment per period, in units of benchmark value added \
              at factor cost")
    @test !any(rp.sensitivity.shift.combinations.refit)
    @test nrow(rp.response) == 25 && all(rp.response.responds)
    @test baseline_read(f.design, ad_run(AD_MB, f.dyn; measured = f.measured), AD_MB,
                        AD_DYN) == f.targets.fitted
end

@testset "the deficit is a sum of money: a constant increment holds it over the index" begin
    ds = ad_design(AD_MB, AD_DYN, Instrument(driver = :phil, region = :all, across = :common),
                   AD_ID; frame = :linked)
    w = baseline_dyn(ds, AD_DYN, [0.01; fill(0.004, 5)])
    held, U = _bl_held_deficit(AD_MB)[(AD_A,)], _bl_product(AD_MB.d, 1)
    for t in 2:6
        @test w.gdef_path(AD_A, t) / w.scale(AD_A, t) ≈ held + U * 0.004 * (t - 1)
    end
end

# receipts kept by the region that levies them
const AD_MS = ad_build(fiscal = :deficit, public_agents = :regional, baseline_scale = true,
                       tax_incidence = :source_region)

@testset "a rate's receipts lower the deficit and the stock booked the same period" begin
    ins = Instrument(driver = :payroll_tax, region = AD_A, profile = :free)
    # one point of RegionA's payroll rate in period 2 only
    function moved(mm)
        ds = ad_design(mm, AD_DYN, ins)
        run(p) = (r = ad_run(mm, _with(baseline_dyn(ds, AD_DYN, p);
                                       report_detail = :extended)).regional;
                  r[r.region .== AD_A, :])
        a, b = run(zeros(5)), run([0.01, -0.01, 0, 0, 0])
        return (tax = b.tax_revenue[2] - a.tax_revenue[2], def = b.deficit[2] - a.deficit[2],
                debt = b.debt[2] - a.debt[2])
    end
    s = moved(AD_MS)
    # held and solved deficits alike book into the stock recorded that period
    @test s.tax > 0.005 * sum(AD_D.l0[AD_D.region_of .== 1])
    @test s.def ≈ -s.tax rtol = 1e-3
    @test s.debt ≈ s.def rtol = 1e-9
    # pooled, the rate's receipts are shared by every public agent, RegionA keeping little
    @test abs(moved(AD_MD).tax) < 0.1 * s.tax
end

@testset "a note on a rate moving some regions apart under pooled receipts" begin
    I_ = Instrument
    note(f) = "instrument \"$f #1\" moves the $f rate of some regions apart from the rest \
        under tax_incidence = :national_pool, where every public agent shares the receipts by \
        its benchmark spending, " * "so the rate lowers its own region's deficit by that share \
        only; set region = :all with across = :common, or build with tax_incidence = \
        :source_region"
    for f in (:payroll_tax, :capital_tax)
        @test ad_design(AD_MD, AD_DYN, I_(driver = f, region = AD_A)).notes == [note(f)]
        @test ad_design(AD_MD, AD_DYN, I_(driver = f, region = :all)).notes == [note(f)]
        # the two cures: one common rate everywhere, or receipts kept at source
        @test isempty(ad_design(AD_MD, AD_DYN,
                                I_(driver = f, region = :all, across = :common)).notes)
        @test isempty(ad_design(AD_MS, AD_DYN, I_(driver = f, region = AD_A)).notes)
    end
end

@testset "tax rates on debt over product under fiscal = :deficit" begin
    # a point a period below the ratio on the design's frame, every period exact
    function fit(mm, ins, name)
        ds = ad_design(mm, AD_DYN, ins)
        f0 = ad_ratio(mm, baseline_dyn(ds, AD_DYN, zeros(5)))
        tg = Target(readout = AD_RATIO, periods = 2:6, values = f0[2:6] .- 0.01 .* (1:5))
        return ad_cost(() -> fit_baseline(ad_spec(ins; tg = [tg]), mm, AD_DYN), name)
    end
    I_(f, r; kw...) = Instrument(; driver = f, region = r, profile = :free, prior_sd = 1.0,
                                 kw...)
    for (mm, ins, name) in ((AD_MS, I_(:payroll_tax, AD_A), "payroll, source region"),
                            (AD_MS, I_(:capital_tax, AD_A), "capital, source region"),
                            (AD_MD, I_(:payroll_tax, :all; across = :common),
                             "payroll, pooled, common"))
        f = fit(mm, ins, name)
        @test f.status === :converged && f.met && f.iterations <= 6
        @test minimum(f.identification.combinations.share) > 1 - 1e-9
        # a step of 2.5 to 3.5 points in period 2, then within 0.6 of a point a period
        @test 0.02 < f.p[1] < 0.04 && all(abs.(f.p[2:5]) .< 0.006)
    end
end

@testset "a mixed design: a phil factor on product, the deficit on debt over product" begin
    g = ad_run(AD_MB, AD_DYN).regional
    y = g.gdp[g.region .== AD_A][1] .* 1.03 .^ (1:5)
    ins = [Instrument(driver = :phil, region = AD_A, across = :common, profile = :free,
                      prior_sd = 1.0), AD_ID]
    tg = [AD_TD, Target(readout = AD_G, periods = 2:6, values = y)]
    f = ad_cost(() -> fit_baseline(ad_spec(ins...; tg), AD_MB, AD_DYN), "mixed")
    @test f.status === :converged && f.met
    # measured: 5 Jacobians, 110 runs, every combination above 1 - 1e-11
    @test f.iterations <= 6 && minimum(f.identification.combinations.share) > 1 - 1e-6
    @test f.dyn.phil isa BaselineDriver && f.dyn.gdef_path isa BaselineShift
end

# a payroll policy from period 3 in A, and a productivity shock there
const AD_POL = _with(AD_DYN; payroll_tax = (r, t) -> r == AD_A && t >= 3 ? 0.12 : 0.1)
const AD_POL2 = _with(AD_DYN; phil = (s, t) -> t >= 3 && startswith(s, AD_A) ? 0.98 : 1.0)
"The deficit path of `w` per region and period."
ad_gdef(w) = [w.gdef_path(r, t) for r in AD_D.regions for t in 1:6]

@testset "held and refitted scenarios on an additive fit" begin
    f = AD_F
    own = apply_baseline(f, AD_MB, f.user)
    @test ad_gdef(own) == ad_gdef(f.dyn) && own.scale(AD_A, 5) == f.dyn.scale(AD_A, 5)
    h1, h2 = apply_baseline(f, AD_MB, AD_POL), apply_baseline(f, AD_MB, AD_POL2)
    @test ad_gdef(h1) == ad_gdef(h2) == ad_gdef(f.dyn)
    @test all(h1.scale(r, t) == h2.scale(r, t) == f.dyn.scale(r, t)
              for r in AD_D.regions, t in 1:6)
    @test h1.payroll_tax(AD_A, 4) == 0.12
    @test baseline_read(f.design, ad_run(AD_MB, own; measured = f.measured), AD_MB,
                        AD_DYN) == f.targets.fitted
    r = ad_cost(() -> refit_baseline(f, AD_MB, AD_POL), "refit, payroll policy")
    @test r.status === :converged && r.met && all(r.targets.met[r.targets.exact])
    @test nrow(r.reference.targets) == 5
end

@testset "a held scenario on a build of a declared change reads that build's levels" begin
    m2 = ad_build(fiscal = :balanced, public_agents = :regional, baseline_scale = true,
                  esub_c = 0.5)
    w = apply_baseline(AD_F, m2, AD_F.user; changes = [:esub_c])
    @test w.gdef_path.base == _bl_held_deficit(m2) &&
          w.baseline_paths.gdef_path.base == _bl_held_deficit(m2)
    @test w.gdef_path.add == AD_F.dyn.gdef_path.add && w.gdef_path.base !== AD_F.dyn.gdef_path.base
    mn = ad_build(fiscal = :balanced, baseline_scale = true)
    @test occursin("the fit adds to gdef_path on $AD_A, which this build does not drive",
                   ad_msg(() -> apply_baseline(AD_F, mn, AD_F.user;
                                               changes = [:public_agents])))
end

@testset "limits the additive drivers reach: the bounds frame unmoved" begin
    I_ = Instrument
    ds = ad_design(AD_MB, AD_D4, I_(driver = :deficit, region = :all, across = :common),
                   I_(driver = :payroll_tax, region = :all, across = :common, profile = :free),
                   I_(driver = :capital_tax, region = :all, across = :common, profile = :free);
                   tg = [Target(readout = AD_G, periods = 2:4, values = 1.0)])
    plain = ad_run(AD_MB, AD_D4; bounds = true).bounds
    # the deficit 6 points of value added off by period 4, each rate at 0 and at 0.45 or 0.5
    for p in ([0.02, -0.1, 0, 0, 0.4, 0, 0], [-0.02, -0.1, 0, 0, -0.05, 0, 0],
              [0.02, 0.4, 0, 0, -0.05, 0, 0])
        w = baseline_dyn(ds, AD_D4, p)
        run() = ad_run(AD_MB, w; bounds = true)
        # a payroll rate of 0.5 leaves RegionB's saved funds above its owned capital income
        x = p[2] > 0 ? test_warns(run, FUNDS_NOTE) : run()
        @test nrow(x.agg) == 4 && isequal(x.bounds, plain)
    end
end

@testset "refusals of the additive instruments" begin
    I_ = Instrument
    m(mm, ins; dyn = AD_D4) = ad_msg(() -> ad_design(mm, dyn, ins))
    pre(l) = "instrument \"$l\": "
    @test m(AD_MB, I_(driver = :payroll_tax, region = AD_A, monotone = true)) ==
          pre("payroll_tax #1") * "monotone reads the log of the driver, and payroll_tax moves \
          by additions, which a driver at zero or below has no log for; " * "drop monotone, and \
          give lower = 0 to keep the instrument's own addition from falling"
    @test m(AD_MD, I_(driver = :deficit, region = AD_A)) == pre("deficit #1") * "deficit \
        cannot move here: it moves the deficit fiscal = :balanced holds, and fiscal = :deficit \
        sets it from the deficit rule; set fiscal = :balanced"
    dt = _with(AD_D4; debt_target = (r, t) -> 0.1)
    @test m(AD_MB, I_(driver = :deficit, region = AD_A); dyn = dt) == pre("deficit #1") *
          "deficit cannot move here: debt_target writes the held deficit to steer the stock; drop \
          debt_target"
    @test m(AD_MN, I_(driver = :deficit, region = AD_A)) == pre("deficit #1") * "deficit takes \
        region under public_agents = :regional, else nothing, and this instrument gives region"
    @test m(AD_MB, I_(driver = :deficit)) == pre("deficit #1") * "deficit takes region under \
        public_agents = :regional, else nothing, and this instrument gives none"
    m0 = build(AD_D, ModelOptions(fiscal = :balanced, fiscal_instrument = :lump_sum))
    for (f, inst) in ((:payroll_tax, :payroll), (:capital_tax, :capital))
        @test m(m0, I_(driver = f, region = AD_A)) == pre("$f #1") * "$f cannot move here: it \
            moves the $f rate, which $f = :none does not build; build with a benchmark rate \
            (0.0 builds the wedge at zero)"
        mf = ad_build(fiscal = :balanced, fiscal_instrument = inst)
        # a rate clearing the budget is solved in a loop, which the fit's tolerance reaches
        tight = _with(AD_D4; current_rtol = CURRENT_RTOL_FIT)
        @test m(mf, I_(driver = f, region = AD_A); dyn = tight) ==
              pre("$f #1") * "$f cannot move here: fiscal_instrument = :$inst sets the $f \
              rate to clear the budget; pick another fiscal_instrument"
    end
    @test m(AD_MB, I_(driver = :deficit, region = AD_A, prior = NaN)) == pre("deficit #1") *
          "prior must be finite; give a finite increment per period, in units of benchmark \
          value added at factor cost"
    @test m(AD_MB, I_(driver = :capital_tax, region = AD_A, prior_sd = 0.0)) ==
          pre("capital_tax #1") * "prior_sd must be positive and finite; give a positive sd of \
          the increment per period, in units of the rate"
    # without the deficit the ratio still moves with product, so phil alone is admitted on it
    sp = ad_spec(I_(driver = :phil, region = AD_A); tg = [AD_TD])
    @test ad_msg(() -> baseline_design(sp, AD_MB, AD_DYN)) === nothing
end

# the closed table's current account: lending on its path but RoW's, stocks summing to zero
const AD_OX = ad_build(trade = :mrio, production = :ces, public_agents = :regional,
                       tax_incidence = :source_region, baseline_scale = true,
                       external = ExternalClosure(scope = :regional, target = :path))
const AD_CA0 = ca_benchmark(AD_D, AD_OX.opts)
const AD_DX = dynoff(n_periods = 6, lref = (r, t) -> 1.02^(t - 1), stock_path = :law,
                     nfa_interest = 0.02, nfa_basis = :current_account, sector_accounts = true,
                     nfa0 = 0.2 * AD_D.bhi_r[1] .* [1.0, 0.0, -1.0],
                     ca_path = (r, t) -> AD_CA0[findfirst(==(r), AD_D.regions)])
const AD_NR = readout_ratio(readout(:regional, :nfa; region = AD_A),
                            readout(:regional, :gdp_nominal; region = AD_A))
const AD_IC = Instrument(driver = :current_account, region = AD_A, profile = :free,
                         prior_sd = 1.0)
ad_cspec(ins...; kw...) = ad_spec(ins...; tg = [Target(readout = AD_NR, periods = 2:6,
                                                       values = 1.0)], kw...)
"Region A's foreign assets over its nominal product in a run of `w`, periods 1:T."
ad_nfa(w) = (r = ad_run(AD_OX, w).regional; x = r[r.region .== AD_A, :];
             x.nfa ./ x.gdp_nominal)

@testset "the current account: its keys, its zero, its additions" begin
    I_ = Instrument
    # the residual region's lending closes the world's, so it takes no instrument
    ds = baseline_design(ad_cspec(I_(driver = :current_account, region = :all)), AD_OX, AD_DX)
    @test ds.blocks[1].keys == [(AD_A,), (AD_B,)]
    # zero increments leave the run, with the user's path and with the default one
    for dx in (AD_DX, _with(AD_DX; ca_path = DynOptions().ca_path))
        dn = baseline_design(ad_cspec(AD_IC; frame = :none), AD_OX, dx)
        w = baseline_dyn(dn, dx, zeros(5))
        @test w.ca_path isa BaselineShift && ad_same(ad_run(AD_OX, dx), ad_run(AD_OX, w))
    end
    # an increment is benchmark value added, riding the scale, on the user's own level
    ds = baseline_design(ad_cspec(AD_IC), AD_OX, AD_DX)
    w = baseline_dyn(ds, AD_DX, [0.01, 0.002, 0, 0, 0])
    U = _bl_product(AD_D, 1)
    @test w.ca_path(AD_A, 1) == AD_CA0[1]
    @test w.ca_path(AD_A, 4) ≈ AD_CA0[1] + U * 0.012 * w.scale(AD_A, 4) rtol = 1e-14
    @test w.ca_path(AD_B, 4) == AD_CA0[2]
    m = build(AD_D, ModelOptions(; AD_TAX..., trade = :mrio, production = :ces,
                                 public_agents = :regional,
                                 external = ExternalClosure(scope = :regional)))
    @test ad_msg(() -> baseline_design(ad_cspec(AD_IC), m, AD_DX)) == "instrument \
        \"current_account #1\": current_account cannot move here: it moves the lending \
        target ca_path sets, which the external target :none does not read; build with \
        ExternalClosure(target = :path)"
end

const AD_FC = let ds = baseline_design(ad_cspec(AD_IC), AD_OX, AD_DX)
    f0 = ad_nfa(baseline_dyn(ds, AD_DX, zeros(5)))
    # a point of product a period above the frame's foreign assets
    tg = Target(readout = AD_NR, periods = 2:6, values = f0[2:6] .+ 0.01 .* (1:5))
    ad_cost(() -> fit_baseline(ad_spec(AD_IC; tg = [tg]), AD_OX, AD_DX),
            "foreign assets by the current account")
end

@testset "foreign assets over product held by the current account" begin
    f = AD_FC
    @test f.status === :converged && f.met && f.iterations <= 6
    @test minimum(f.identification.combinations.share) > 1 - 1e-9
    # a point of value added in period 2, then near flat
    @test 0.008 < f.p[1] < 0.012 && all(abs.(f.p[2:5]) .< 0.002)
    # no floor binds; the lending path only turns which regions' financing shares fall
    sc(b) = Set(b.variable[b.period .>= 3])
    for (p, fall) in ((0.0, ["RegionB", "RoW"]), (0.01, ["RegionA", "RegionB"]),
                      (0.05, ["RegionA", "RegionB"]), (-0.05, ["RoW"]))
        x = ad_run(AD_OX, baseline_dyn(f.design, AD_DX, [p, 0, 0, 0, 0]); bounds = true)
        @test nrow(x.agg) == 6 && all(==(:lower), x.bounds.bound)
        @test sc(x.bounds) == Set("sign:share_change[$r]" for r in fall)
    end
    # the fit lies past that turn, on one piece
    @test f.kink === nothing && isempty(f.kinks)
end

@testset "held and refitted scenarios on the current-account fit" begin
    f = AD_FC
    pol = _with(AD_DX; phil = (s, t) -> t >= 3 && startswith(s, AD_A) ? 0.98 : 1.0)
    own, h = apply_baseline(f, AD_OX, f.user), apply_baseline(f, AD_OX, pol)
    @test all(own.ca_path(r, t) == h.ca_path(r, t) == f.dyn.ca_path(r, t)
              for r in AD_D.regions, t in 1:6)
    @test baseline_read(f.design, ad_run(AD_OX, own; measured = f.measured), AD_OX,
                        AD_DX) == f.targets.fitted
    r = ad_cost(() -> refit_baseline(f, AD_OX, pol), "refit, current account")
    @test r.status === :converged && r.met && all(r.targets.met[r.targets.exact])
end

const AD_MC = build(AD_D, ModelOptions(carbon = :tax, carbon_hh = true))
const AD_SA = AD_D.sectors[sectors_in(AD_D, 1)]
const AD_DC = dynoff(n_periods = 3)
# one CO2 price per group: three sectors, the other three with the households
const AD_CO2 = Instrument(driver = :carbon, region = AD_A, profile = :free,
                          groups = [AD_SA[1:3], [AD_SA[4:6]; AD_A]])
const AD_CRO = [readout(:sectoral, :co2; sector = AD_SA[1:3]),
                readout(:regional, :co2; region = AD_A)]
const AD_CTG = [Target(readout = AD_CRO[2], periods = 2:3, values = 1.0)]
"A design on the CO2-priced build, unframed, of instruments `ins`."
ad_cdesign(mm, ins...; tg = AD_CTG) = ad_design(mm, AD_DC, ins...; tg, frame = :none)

@testset "CO2 prices: zero increments bit for bit, the paths written by hand" begin
    I_ = Instrument
    phil = I_(driver = :phil, region = AD_A)
    d0 = ad_cdesign(AD_MC, phil)
    r0 = ad_run(AD_MC, baseline_dyn(d0, AD_DC, ad_zero(d0)))
    for ins in (I_(driver = :carbon_price, region = AD_A),
                I_(driver = :carbon_price_hh, region = :all), AD_CO2)
        d1 = ad_cdesign(AD_MC, phil, ins)
        w = baseline_dyn(d1, AD_DC, ad_zero(d1))
        @test all(f -> getfield(w, f) isa BaselineShift, BASELINE_DRIVERS[ins.driver].fields)
        @test ad_same(r0, ad_run(AD_MC, w))
    end
    ds = ad_cdesign(AD_MC, AD_CO2)
    @test ds.names == ["carbon #1, $(AD_SA[1]) and 2 more, periods 2-2",
                       "carbon #1, $(AD_SA[4]) and 3 more, periods 2-2",
                       "carbon #1, $(AD_SA[1]) and 2 more, periods 3-3",
                       "carbon #1, $(AD_SA[4]) and 3 more, periods 3-3"]
    # a price falls below its path only where the user lowers the floor
    @test ds.lower == zeros(4)
    u = _bl_co2_unit(AD_MC)
    @test u ≈ sum(AD_D.x0) / (sum(AD_D.co2) + sum(AD_D.co2_hh)) rtol = 1e-14
    w = baseline_dyn(ds, AD_DC, [0.002, 0.003, 0.001, 0.002])
    @test w.carbon_price(AD_SA[1], 1) == 0 && w.carbon_price_hh(AD_A, 1) == 0
    @test w.carbon_price(AD_SA[2], 3) ≈ 0.003 * u rtol = 1e-14
    @test w.carbon_price(AD_SA[5], 3) ≈ 0.005 * u rtol = 1e-14
    @test w.carbon_price_hh(AD_A, 3) ≈ 0.005 * u rtol = 1e-14
    @test w.carbon_price(AD_D.sectors[sectors_in(AD_D, 2)[1]], 3) == 0 &&
          w.carbon_price_hh(AD_B, 3) == 0
end

@testset "CO2 prices recovered on their groups' CO2, exact" begin
    tg0 = [Target(readout = ro, periods = 2:3, values = 1.0) for ro in AD_CRO]
    ds = ad_cdesign(AD_MC, AD_CO2; tg = tg0)
    p = [0.002, 0.003, 0.001, 0.002]
    y = baseline_read(ds, ad_run(AD_MC, baseline_dyn(ds, AD_DC, p)), AD_MC, AD_DC)
    tg = [Target(readout = ro, periods = 2:3, values = y[2 * i .+ (-1:0)])
          for (i, ro) in enumerate(AD_CRO)]
    none = Regex("^frame = :none: no scale index follows the fitted paths; the growth check " *
                 "refuses the fitted paths, and fit\\.growth_refusal holds why: the growth " *
                 "frame sets the scale indices, which baseline_scale = false does not build")
    f = ad_cost(() -> test_warns(() -> fit_baseline(ad_spec(AD_CO2; tg, frame = :none), AD_MC,
                                                    AD_DC), none), "CO2 prices")
    @test f.status === :converged && f.met && all(f.targets.exact)
    @test maximum(abs, f.targets.miss_sd) <= 1
    # measured: 2.1e-14
    @test maximum(abs, f.p .- p) < 1e-7
    @test all(>=(0), f.p)
    @test f.parameters.unit == fill("increment per period, in units of $BL_CO2_UNIT", 4)
end

@testset "CO2 prices: refusals and the floor" begin
    I_ = Instrument
    m(mm, ins) = ad_msg(() -> ad_cdesign(mm, ins))
    pre(l) = "instrument \"$l\": "
    me = build(AD_D, ModelOptions(carbon = :ets))
    @test m(me, I_(driver = :carbon_price, region = AD_A)) ==
          pre("carbon_price #1") * "carbon_price cannot move here: it moves CO2 prices by \
          path, which carbon = :ets clears from its permit cap; build with \
          ModelOptions(carbon = :tax)"
    @test m(AD_MB, I_(driver = :carbon, region = AD_A)) == pre("carbon #1") * "carbon cannot \
        move here: it moves CO2 prices by path, which carbon = :none does not build; build with \
        ModelOptions(carbon = :tax)"
    mt = build(AD_D, ModelOptions(carbon = :tax))
    @test m(mt, I_(driver = :carbon_price_hh, region = AD_A)) == pre("carbon_price_hh #1") *
          "carbon_price_hh cannot move here: it prices household CO2, which carbon_hh = false \
          does not build; build with ModelOptions(carbon_hh = true)"
    # one price on sectors and households needs both priced
    @test m(mt, I_(driver = :carbon, sector = AD_SA[1:2])) == pre("carbon #1") * "carbon \
        cannot move here: it prices household CO2, which carbon_hh = false does not build; \
        build with ModelOptions(carbon_hh = true)"
    @test all(p -> p[1] === :carbon_price,
              ad_cdesign(mt, I_(driver = :carbon_price, region = AD_A)).paths)
    @test m(AD_MC, I_(driver = :carbon_price, region = AD_A, prior = -0.01)) ==
          pre("carbon_price #1") * "prior lies outside [lower, upper]; give a prior inside the \
          bounds, or widen them"
    @test ad_cdesign(AD_MC, I_(driver = :carbon_price, region = AD_A,
                               lower = -1.0)).lower == fill(-1.0, 6)
    @test m(AD_MC, I_(driver = :carbon, region = AD_A, prior_weights = :value_added)) ==
          pre("carbon #1") * "prior_weights = :value_added weights a sector or a region by its \
          value added, and households have none; give :value, or a vector of one weight per key"
end

# two caps clearing in the model: g2 and g3 of two regions, and the second region's rest
const AD_IND = [s for s in AD_D.sectors if !startswith(s, "RoW") && occursin(r":g[23]$", s)]
const AD_SEG = [EtsSegment("industry"; sectors = AD_IND),
                EtsSegment("other"; sectors = setdiff(AD_D.sectors[sectors_in(AD_D, 2)], AD_IND))]
const AD_ME = build(AD_D, ModelOptions(carbon = :ets, ets_clearing = :auxiliary,
                                       ets_segments = AD_SEG))
const AD_FREE = setdiff(AD_SA, AD_IND)
const AD_DE = dynoff(n_periods = 3, ets_segment_cap = (n, t) -> 0.95 * sum(AD_D.co2[indexin(
    AD_SEG[findfirst(g -> g.name == n, AD_SEG)].sectors, AD_D.sectors)]))

@testset "CO2 prices beside two clearing caps: the uncovered group's, recovered" begin
    I_ = Instrument
    ins = I_(driver = :carbon_price, sector = AD_FREE, groups = [AD_FREE], profile = :free)
    ro = readout(:sectoral, :co2; sector = AD_FREE)
    sp(v) = ad_spec(ins; tg = [Target(readout = ro, periods = 2:3, values = v)], frame = :none)
    ds = baseline_design(sp(1.0), AD_ME, AD_DE)
    p = [0.002, 0.003]
    y = baseline_read(ds, ad_run(AD_ME, baseline_dyn(ds, AD_DE, p)), AD_ME, AD_DE)
    none = r"^frame = :none: no scale index follows the fitted paths"
    f = test_warns(() -> fit_baseline(sp(y), AD_ME, AD_DE), none)
    @test f.status === :converged && f.met
    @test maximum(abs, f.p .- p) < 1e-7
    # the caps clear beside the fitted price, each at its own permit price
    r = ad_run(AD_ME, f.dyn)
    @test all(r.ets.residual[r.ets.period .>= 2] .<= 1e-12)
    @test all(r.ets.permit_price[r.ets.period .>= 2] .> 0)
    # a covered emitter's price is its cap's, named by the instrument and the segment
    m(ins) = ad_msg(() -> baseline_design(ad_spec(ins; tg = [Target(readout = ro,
        periods = 2:3, values = 1.0)], frame = :none), AD_ME, AD_DE))
    @test m(I_(driver = :carbon_price, region = AD_A)) == "instrument \"carbon_price #1\": \
        carbon_price prices $(AD_IND[1]), which segment industry prices from its cap; select the \
        emitters no segment covers, or take it out of the segment"
    @test m(I_(driver = :carbon_price, sector = AD_FREE[1:1], label = "free")) === nothing
end

@testset "unit: the deficit in benchmark GDP at market prices, one fit in two units" begin
    I_ = Instrument
    va, gdp = _bl_product(AD_D, 1), _bl_gdp(AD_D, 1)
    # the table's product at market prices is the run's nominal product in period one
    r1 = ad_run(AD_MB, _with(AD_DYN; n_periods = 1)).regional
    @test [_bl_gdp(AD_D, ri) for ri in eachindex(AD_D.regions)] ≈ r1.gdp_nominal rtol = 1e-10
    @test _bl_gdp(AD_D, 0) ≈ sum(r1.gdp_nominal) rtol = 1e-10
    @test va / gdp < 0.99
    # value added named is the default, the design bit for bit
    dv = ad_design(AD_MB, AD_DYN, I_(AD_ID; unit = :value_added); tg = [AD_TD])
    d0 = ad_design(AD_MB, AD_DYN, AD_ID; tg = [AD_TD])
    @test dv.blocks[1].units == d0.blocks[1].units == [va]
    @test dv.blocks[1].unit == d0.blocks[1].unit
    # the same prior in the other unit: increments that convert by value added over GDP
    ig = I_(AD_ID; unit = :gdp, prior_sd = AD_ID.prior_sd * va / gdp)
    dg = ad_design(AD_MB, AD_DYN, ig; tg = [AD_TD])
    @test dg.blocks[1].units == [gdp] && dg.blocks[1].unit == "increment per period, in units \
        of benchmark GDP at market prices"
    p = [0.03, 0.002, -0.001, 0.0, 0.001]
    wv, wg = baseline_dyn(d0, AD_DYN, p), baseline_dyn(dg, AD_DYN, p .* va ./ gdp)
    @test all(isapprox(wg.gdef_path(AD_A, t), wv.gdef_path(AD_A, t); rtol = 1e-14)
              for t in 1:6)
    fg = fit_baseline(ad_spec(ig; tg = [AD_TD], uncertainty = :sensitivity), AD_MB, AD_DYN)
    @test fg.status === :converged && fg.met
    # measured: the parameters convert to 4e-10 of the largest, the runs agree to 1e-10
    @test maximum(abs, fg.p .* gdp ./ va .- AD_F.p) <= 1e-8 * maximum(abs, AD_F.p)
    gap(a, b) = maximum(abs.(a .- b) ./ max.(abs.(b), 1.0))
    ra, rb = ad_run(AD_MB, AD_F.dyn; measured = AD_F.measured),
             ad_run(AD_MB, fg.dyn; measured = fg.measured)
    @test gap(ra.regional.debt, rb.regional.debt) <= 1e-8 &&
          gap(ra.regional.gdp_nominal, rb.regional.gdp_nominal) <= 1e-8
    @test fg.targets.fitted ≈ AD_F.targets.fitted rtol = 1e-9
    # the current account in GDP, in foreign-exchange units, on the user's own level
    dc = baseline_design(ad_cspec(I_(AD_IC; unit = :gdp)), AD_OX, AD_DX)
    w = baseline_dyn(dc, AD_DX, [0.01, 0.002, 0, 0, 0])
    @test dc.blocks[1].unit == "increment per period, in units of benchmark GDP at market \
        prices, in foreign-exchange units"
    @test w.ca_path(AD_A, 4) ≈ AD_CA0[1] + gdp * 0.012 * w.scale(AD_A, 4) rtol = 1e-14
    # a unit belongs to the product rows, from the listed values
    m(ins) = ad_msg(() -> ad_design(AD_MB, AD_D4, ins))
    @test m(I_(driver = :payroll_tax, region = AD_A, unit = :gdp)) == "instrument \
        \"payroll_tax #1\": unit names the product a deficit or current-account increment is a \
        share of, and payroll_tax moves by the rate; drop unit"
    @test m(I_(AD_ID; unit = :gdp_nominal)) == "instrument \"deficit #1\": unknown unit \
        :gdp_nominal; pick from :value_added, :gdp, :gdp_lagged, :gdp_period"
end

@testset "unit: the deficit and lending as shares of last period's GDP and the period's" begin
    I_ = Instrument
    col(r, c) = r.regional[r.regional.region .== AD_A, c]
    sh(x) = (a, t) -> a == AD_A ? x * (t - 1) : 0.0
    dx = _with(AD_DYN; report_detail = :extended)
    for anc in (:off, :require)
        dy = _with(dx; anchor = anc)
        r0 = ad_run(AD_MB, dy)
        # a share of nothing: the run bit for bit, under either GDP
        for g in (:lagged, :period)
            rz = ad_run(AD_MB, _with(dy; gdef_share = (a, t) -> 0.0, share_gdp = g))
            @test isequal(rz.regional, r0.regional) && isequal(rz.agg, r0.agg)
        end
        # last period's product, on the index the frame reports and at the anchor's level
        rl = ad_run(AD_MB, _with(dy; gdef_share = sh(0.01)))
        y, an = col(rl, :gdp_nominal), rl.status.anchor_scale
        @test col(rl, :deficit) .- col(r0, :deficit) ≈
              [t == 1 ? 0.0 : 0.01 * (t - 1) * y[t - 1] * an[t] for t in 1:6] rtol = 1e-13
        anc === :require && @test maximum(an) > 1.001
        # the period's own, the period solved again; measured: met to 1.3e-11 of the product
        rp = ad_run(AD_MB, _with(dy; gdef_share = sh(0.01), share_gdp = :period,
                                 current_rtol = CURRENT_RTOL_FIT))
        s = (col(rp, :deficit) .- col(r0, :deficit)) ./ col(rp, :gdp_nominal)
        @test maximum(abs, s .- 0.01 .* (0:5)) <= 1e-10
    end
    # the lending share of last period's product, as the external target :gdp_share reads it
    ext(t) = ad_build(trade = :mrio, production = :ces, public_agents = :regional,
                      tax_incidence = :source_region, baseline_scale = true,
                      external = ExternalClosure(scope = :regional, target = t))
    mg = ext(:gdp_share)
    ix(r) = findfirst(==(r), AD_D.regions)
    for anc in (:off, :require)
        dy = dynoff(n_periods = 5, lref = (r, t) -> 1.02^(t - 1), sector_accounts = true,
                    report_detail = :extended, anchor = anc, current_rtol = CURRENT_RTOL_FIT)
        rg = ad_run(mg, dy)
        ca0, y0 = ca_benchmark(AD_D, mg.opts), rg.regional[rg.regional.period .== 1, :gdp_nominal]
        rp = ad_run(AD_OX, _with(dy; ca_path = (r, t) -> t == 1 ? ca0[ix(r)] : 0.0,
                                 ca_share = (r, t) -> ca0[ix(r)] / y0[ix(r)]))
        # each column's gap over its largest level; measured 1.1e-9 on the summed stock, nfa
        gap(a, b) = maximum(abs, a .- b) / max(maximum(abs, b), 1.0)
        @test maximum(gap(rp.regional[!, c], rg.regional[!, c]) for c in names(rg.regional)
                      if eltype(rg.regional[!, c]) <: Real) <= 1e-8
        anc === :require && @test maximum(rg.status.anchor_scale) > 1.01
    end
    # the instrument's unit: increments of the share, which the run's GDP multiplies
    p = [0.01, 0.002, -0.001, 0.0, 0.001]
    df = _with(AD_DYN; current_rtol = CURRENT_RTOL_FIT)
    for (u, g, w) in ((:gdp_lagged, :lagged, "last period's"),
                      (:gdp_period, :period, "the period's"))
        ds = ad_design(AD_MB, df, I_(AD_ID; unit = u); tg = [AD_TD])
        @test ds.blocks[1].unit == "increment per period, in units of $w nominal GDP at market \
            prices" && ds.blocks[1].units == [1.0] && ds.blocks[1].ride === nothing
        wd = baseline_dyn(ds, df, p)
        @test wd.gdef_path === nothing && wd.share_gdp === g
        @test [wd.gdef_share(AD_A, t) for t in 1:6] ≈ [0; cumsum(p)] rtol = 1e-14
        @test wd.gdef_share(AD_B, 4) == 0.0
    end
    # a fit in the period's GDP: the run's deficit over its product is the fitted share
    dfit = _with(dx; current_rtol = CURRENT_RTOL_FIT)
    fp = fit_baseline(ad_spec(I_(AD_ID; unit = :gdp_period, prior_sd = 0.1); tg = [AD_TD]),
                      AD_MB, dfit)
    @test fp.status === :converged && fp.met
    rf, r0 = ad_run(AD_MB, fp.dyn; measured = fp.measured), ad_run(AD_MB, dfit)
    s = (col(rf, :deficit) .- col(r0, :deficit)) ./ col(rf, :gdp_nominal)
    # measured: 1.4e-11 off the parameters' sums
    @test maximum(abs, s .- [0; cumsum(fp.p)]) <= 1e-10
    # refusals: a share no budget takes, two GDPs, the fit's tolerance, a gap that stops closing
    rmsg(w; mm = AD_MB) = ad_msg(() -> ad_run(mm, w))
    @test rmsg(_with(dx; share_gdp = :period)) == "share_gdp names the GDP gdef_share and \
        ca_share read, and neither is set; drop it"
    @test rmsg(_with(dx; gdef_share = sh(0.01)); mm = AD_MD) == "gdef_share adds to the held \
        deficit, which fiscal = :deficit sets from the rule; set fiscal = :balanced"
    @test rmsg(_with(dx; gdef_share = sh(0.01), debt_target = (a, t) -> 0.3)) == "gdef_share and \
        debt_target both write the held deficit; drop one"
    @test rmsg(_with(dx; ca_share = (r, t) -> 0.01)) == "ca_share adds to the lending target \
        ca_path sets, which the external target :none does not read; build with \
        ExternalClosure(target = :path)"
    @test rmsg(_with(dx; share_gdp = :weekly, gdef_share = sh(0.01))) == "unknown share_gdp \
        :weekly; pick from :lagged, :period"
    @test ad_msg(() -> ad_design(AD_MB, df, I_(AD_ID; unit = :gdp_lagged),
                                 I_(AD_ID; region = AD_B, unit = :gdp_period); tg = [AD_TD])) ==
          "baseline spec: instruments read the deficit or lending target as shares of last \
           period's GDP and of the period's own, and a run reads one; give them one unit"
    @test ad_msg(() -> ad_design(AD_MB, _with(df; gdef_share = sh(0.0)),
                                 I_(AD_ID; unit = :gdp_period); tg = [AD_TD])) ==
          "baseline spec: the instruments' unit reads share_gdp = :period, and the dyn's own \
           gdef_share or ca_share reads :lagged; give the unit that reads the dyn's"
    @test occursin("the shares of GDP solved again stop at current_rtol",
                   ad_msg(() -> ad_design(AD_MB, AD_DYN, I_(AD_ID; unit = :gdp_period);
                                          tg = [AD_TD])))
    # the period solved again settles exactly: the solve a second time does not move it
    rx = ad_run(AD_MB, _with(dx; gdef_share = sh(0.01), share_gdp = :period,
                             current_rtol = nextfloat(0.0)))
    @test nrow(rx.agg) == 6
    # a share ten times the product: each pass moves the product more than the deficit it sets
    e = try
        ad_run(AD_MB, _with(dx; gdef_share = (a, t) -> a == AD_A ? 10.0 : 0.0,
                            share_gdp = :period, n_periods = 3))
    catch x
        x
    end
    @test e isa RunStop && startswith(e.msg, "period 2: the deficit or lending target read off \
        the period's GDP settles only to ") && endswith(e.msg, " of world GDP, above \
        current_rtol = 1.0e-8; set share_gdp = :lagged, which reads last period's")
end

@testset "cost of the additive fits" begin
    @test nrow(AD_COST) == 11
end
show(stdout, AD_COST; allrows = true, summary = false, eltypes = false)
