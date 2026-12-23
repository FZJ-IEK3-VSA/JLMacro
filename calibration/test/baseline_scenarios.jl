@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# scenarios on a fitted baseline: held on its paths, refitted to its targets, run as a group
const SB_D = load_data(datadir("example_small"))
const SB_A, SB_B = SB_D.regions[1], SB_D.regions[2]
const SB_S1 = SB_D.sectors[first(sectors_in(SB_D, 1))]
const SB_OPTS = ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0)
const SB_MM = build(SB_D, SB_OPTS)
const SB_DYN = dynoff(n_periods = 4)
const SB_G = [readout(:regional, :gdp; region = r) for r in (SB_A, SB_B)]
const SB_I = [Instrument(driver = :phil, region = r, across = :common, profile = :free,
                         prior_sd = 0.02) for r in (SB_A, SB_B)]
const SB_P = [0.01, 0.012, 0.008, -0.005, 0.003, 0.006]
const SB_COST = DataFrame(fit = String[], runs = Int[], jacobians = Int[], seconds = Float64[])

"The refusal message of f, or nothing."
sb_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A pattern matching the whole of text s, literally."
sb_whole(s) = Regex("^\\Q" * s * "\\E\$")

"A spec of exact gdp targets in both regions over periods 2:4, read from a run of the design at p."
function sb_spec(p; mm = SB_MM, dyn = SB_DYN, kw...)
    tg = [Target(readout = g, periods = 2:4, values = 1.0) for g in SB_G]
    ds = baseline_design(BaselineSpec(; instruments = SB_I, targets = tg, kw...), mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p)), mm, dyn)
    return BaselineSpec(; instruments = SB_I, uncertainty = :none, kw...,
                        targets = [Target(readout = g, periods = 2:4, values = y[3i .+ (-2:0)])
                                   for (i, g) in enumerate(SB_G)])
end

"A fit or refit, its runs and wall time entered in the cost table under `name`."
function sb_cost(f, name)
    t = time()
    x = f()
    push!(SB_COST, (name, x.evaluations, x.iterations, round(time() - t; digits = 1)))
    return x
end

const SB_F = sb_cost(() -> fit_baseline(sb_spec(SB_P), SB_MM, SB_DYN), "linked")

# the key kind each driver takes: region, sector, both with a tier, a cell, a tariff's, none
const SB_KIND = Dict(:xi => :r, :epsilon => :r, :lref => :r, :delta => :r, :carbon_price_hh => :r,
                     :export_demand => :r, :income_spillover => :r, :mig_inflow => :r,
                     :payroll_tax => :r, :capital_tax => :r, :caps => :s, :carbon_price => :s,
                     :phil => :s, :phik => :s, :phim => :s, :lref_sector => :s, :pwm => :s,
                     :lref_skill => :rk, :phils => :sk, :phic => :ss, :share_weight => :ss,
                     :tariff => :sr, :import_duty => :s, :gdef_path => :r, :cbam_price => :t,
                     :ets_cap => :t, :ets_segment_cap => :g, :ets_free => :s, :return_path => :r,
                     :wint => :rk,
                     :pfx => :t, :scale => :r, :scale_pop => :r, :scale_external => :t, :kref => :r,
                     :emission_factor => :s, :emission_factor_gas => :sg,
                     :emission_factor_hh => :r, :taste => :sr, :committed => :sr,
                     :committed_shift => :sr, :investment_weight => :sr,
                     :government_weight => :sr, :resource_supply => :s)

"Every driver of `dy` at every key and period 1:T, by field; nothing where it is unset."
function sb_values(dy; fields = DRIVER_FIELDS)
    R, S, K = SB_D.regions, SB_D.sectors, SB_D.skills
    ks = Dict(:r => [(r,) for r in R], :s => [(s,) for s in S], :t => [()],
              :rk => [(r, k) for r in R for k in K], :sk => [(s, k) for s in S for k in K],
              :ss => [(i, j) for i in S for j in S], :sr => [(s, r) for s in S for r in R],
              :sg => [(s, g) for s in S for g in EMISSION_GASES],
              :g => [(g.name,) for g in SB_MM.opts.ets_segments])
    v(g, f) = g === nothing ? nothing : [g(k..., t) for k in ks[SB_KIND[f]] for t in 1:4]
    return Dict(f => v(getfield(dy, f), f) for f in fields)
end

"Payroll tax at `rate` in region `r` from period 2, on dyn `dy`."
sb_pay(rate, r = SB_A, dy = SB_DYN) =
    _with(dy; payroll_tax = (x, t) -> x == r && t >= 2 ? rate : 0.0)

# a policy and a productivity shock on an instrumented driver: phil 0.98 in one sector from 3
const SB_POL = _with(sb_pay(0.05); phil = (s, t) -> s == SB_S1 && t >= 3 ? 0.98 : 1.0)
const SB_INDEX = (:scale, :scale_pop, :scale_external, :kref)

@testset "held: the fit's own dyn gives its baseline back, path for path" begin
    f = SB_F
    @test f.status === :converged && f.met && f.reference === nothing && f.user === SB_DYN
    w = apply_baseline(f, SB_MM, f.user)
    @test sb_values(w) == sb_values(f.dyn)
    @test w.baseline_paths === f.dyn.baseline_paths
    r = run_dynamics(deepcopy(SB_MM), w; measured = f.measured)
    @test baseline_read(f.design, r, SB_MM, f.user) == f.targets.fitted
    # the group hands the fit's own dyn back untouched under either mode
    for m in (:held, :refit)
        s = _bs_scenario(ScenarioBaseline(f; scenario = m), SB_MM, f.user)
        @test s.dyn === f.dyn && s.fit === f
    end
end

@testset "held: a policy and a productivity shock on the fitted baseline" begin
    f = SB_F
    w = apply_baseline(f, SB_MM, SB_POL)
    # the instrumented driver: the scenario's own times the fitted factor, exactly
    @test all(s -> all(t -> w.phil(s, t) == SB_POL.phil(s, t) * f.dyn.phil(s, t), 1:4),
              SB_D.sectors)
    @test w.phil(SB_S1, 3) != f.dyn.phil(SB_S1, 3)
    # the scale indices are the baseline's, not the shocked paths'
    @test sb_values(w; fields = SB_INDEX) == sb_values(f.dyn; fields = SB_INDEX)
    own = _growth_frame(f.design.frame.data, _bl_scaled(f.design, SB_POL, f.p), :regions,
                        :linked, String[], BL_GF_NAMES)
    @test w.scale(SB_A, 3) != own.scale(SB_A, 3)
    @test all(fl -> getfield(w, fl) === getfield(SB_POL, fl),
              setdiff(DRIVER_FIELDS, (:phil, SB_INDEX...)))
    @test w.baseline_paths === f.dyn.baseline_paths
    base = run_dynamics(deepcopy(SB_MM), f.dyn)
    res = run_dynamics(deepcopy(SB_MM), w)
    @test nrow(res.agg) == 4
    e = compare_to_baseline(res, base; frame = :regional)
    @test e.period[e.region .== SB_A] == 1:4
    ga = e.gdp[e.region .== SB_A]
    @test ga[1] == 0 && all(<(0), ga[2:4])
    # held paths are identical across a group of two policy scenarios
    g = baseline_group(f, SB_MM, [("pay", SB_POL), ("pay2", sb_pay(0.02, SB_B, SB_POL))])
    a, b = last.(g.scenarios)
    @test sb_values(a; fields = (:phil, SB_INDEX...)) == sb_values(b; fields = (:phil, SB_INDEX...))
    @test a.payroll_tax(SB_A, 2) == 0.05 && b.payroll_tax(SB_B, 2) == 0.02
    @test g.fits["pay"] === f && g.fits["pay2"] === f
end

const SB_HELD = "in the scenario; the baseline's index is held"
const SB_DRIFT = "differ from the fit's; the fit holds on the model and options it was made on: \
    make the scenario on them, or name the fields the scenario changes on purpose in changes, \
    and expect the targets to drift"

@testset "the fingerprint: data, options and horizon the fit holds on" begin
    f = SB_F
    # two loads of the tables hash alike, a changed cell otherwise
    @test _bs_hash(load_data(datadir("example_small")), zero(UInt)) == f.print.data
    Z = copy(SB_D.Z0)
    Z[1, 2] *= 1.01
    m2 = (; d = _with(SB_D; Z0 = Z), opts = SB_MM.opts)
    @test _bs_hash(m2.d, zero(UInt)) != f.print.data
    @test sb_msg(() -> apply_baseline(f, m2, SB_POL)) == "scenario baseline: its dataset differs \
        from the fit's; make it on the fit's tables, or fit on these"
    @test f.print.opts == f.print.opts && f.print.opts !== SB_MM.opts
    @test f.print.dyn.n_periods == 4 && !hasproperty(f.print.dyn, :phil) &&
          !hasproperty(f.print.dyn, :baseline_paths)
    # another ModelOptions field: refused, named per sub-field; declared, it runs
    ml = build(SB_D, ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0,
                                  labour = LabourClosure(alpha = 0.2)))
    @test sb_msg(() -> apply_baseline(f, ml, SB_POL)) ==
          "scenario baseline: ModelOptions labour.alpha $SB_DRIFT"
    w = apply_baseline(f, ml, SB_POL; changes = [:labour])
    @test nrow(run_dynamics(deepcopy(ml), w).agg) == 4
    # another DynOptions field likewise
    dg = _with(SB_POL; gov_income_elasticity = 0.2)
    @test sb_msg(() -> apply_baseline(f, SB_MM, dg)) ==
          "scenario baseline: DynOptions gov_income_elasticity $SB_DRIFT"
    w = apply_baseline(f, SB_MM, dg; changes = [:gov_income_elasticity])
    @test nrow(run_dynamics(deepcopy(SB_MM), w).agg) == 4
    @test sb_msg(() -> apply_baseline(f, ml, dg)) == "scenario baseline: ModelOptions \
        labour.alpha and DynOptions gov_income_elasticity $SB_DRIFT"
    # the horizon, even declared; a marked dyn; a name that is no option field
    @test sb_msg(() -> apply_baseline(f, SB_MM, dynoff(n_periods = 3); changes = [:n_periods])) ==
          "scenario baseline: dyn runs 3 periods and the fit 4; give it the fit's horizon; \
          changes names n_periods, which a scenario runs as the fit; drop it"
    @test sb_msg(() -> apply_baseline(f, SB_MM, as_baseline(SB_POL))) == "scenario baseline: dyn \
        is marked as a baseline; give the scenario's own unmarked dyn"
    @test sb_msg(() -> refit_baseline(f, SB_MM, SB_POL; changes = [:phil, :bogus])) ==
          "scenario baseline: " * join(["changes names $x, no field of ModelOptions nor a \
          non-path field of DynOptions; name those only" for x in (:phil, :bogus)], "; ")
    # a declared change meets each instrument's requirements again
    blk = [merge(b, (; driver = :kref, label = "kref #$i")) for (i, b) in
           enumerate(f.design.blocks)]
    fk = _bs_with(f; design = _bd_with(f.design; blocks = blk))
    @test sb_msg(() -> _bs_check(fk, SB_MM, _with(SB_POL; capital_accum = true),
                                 [:capital_accum])) == "instrument \"kref #1\": kref cannot move \
        here: kref states the capital stock, which capital_accum = true accumulates; set \
        capital_accum = false"
    # a framed index is the frame's to set, and a scenario holds the baseline's
    @test sb_msg(() -> apply_baseline(f, SB_MM, _with(SB_POL; scale = (r, t) -> t >= 3 ? 1.01 :
                                                                           1.0))) ==
          "the growth frame sets scale from the driver paths, and dyn gives scale of $SB_A as \
          1.01 in period 3; leave scale and scale_pop at their defaults " * SB_HELD
    @test sb_msg(() -> apply_baseline(f, SB_MM, _with(SB_POL; scale_external = t -> 1.01))) ==
          "the growth frame sets scale_external from the regions' scale under frame_external = \
          :regions, and dyn gives 1.01 in period 2; leave scale_external at its default " *
          SB_HELD
    # the frame's rule on a declared dyn change: the design's text
    li = _with(SB_POL; labour_index = :none)
    m = sb_msg(() -> baseline_design(f.design.spec, SB_MM, _with(SB_DYN; labour_index = :none)))
    @test m == "baseline spec: frame = :linked ties the wage rule to productivity, which \
        labour_index = :none unties; set labour_index = :productivity, or frame = :fitted"
    @test sb_msg(() -> apply_baseline(f, SB_MM, li; changes = [:labour_index])) == m
end

# a build without skills: the frame reads its labour otherwise, so a hold is refused
const SB_MS = build(SB_D, ModelOptions(skills = false, baseline_scale = true, payroll_tax = 0.0))

@testset "a declared change to what the frame reads: refused held, refitted" begin
    f = SB_F
    @test sb_msg(() -> apply_baseline(f, SB_MS, SB_POL; changes = [:skills])) == "scenario \
        baseline: the frame reads l0s, wk of this build otherwise than of the fit's; " *
          "the baseline's indices were made on the fit's build and do not hold on this one; fit \
          the scenario with refit_baseline, or scenario = :refit, which makes its own frame"
    use = ScenarioBaseline(f; changes = [:skills])
    @test sb_msg(() -> baseline_group(use, SB_MS, [("base", f.user)])) ==
          sb_msg(() -> apply_baseline(f, SB_MS, SB_POL; changes = [:skills]))
    r = sb_cost(() -> refit_baseline(f, SB_MS, SB_POL; changes = [:skills]), "refit, no skills")
    @test r.status === :converged && r.met && r.design.frame.data.l0s === nothing
    @test r.reference.p == f.p && all(r.reference.targets.equal)
end

"The text of a scenario moving a scale index its baseline's user owns."
sb_owned(f, k, v, t, b) = "scenario baseline: the scenario gives $f$k as $v in period $t, the \
    baseline $b; a scenario does not move a scale index: it is the baseline's normalisation; \
    give it as in the baseline"

@testset "held under linked capital: the scenario's kref a factor on the index" begin
    f = SB_F
    k = _with(SB_POL; kref = (r, t) -> r == SB_A && t >= 2 ? 0.9 : 1.0)
    w = apply_baseline(f, SB_MM, k)
    @test f.dyn.kref(SB_A, 3) != 1 && f.dyn.kref(SB_A, 3) == f.dyn.scale(SB_A, 3)
    @test all(t -> w.kref(SB_A, t) == 0.9 * f.dyn.kref(SB_A, t), 2:4)
    @test all(t -> w.kref(SB_B, t) == f.dyn.kref(SB_B, t), 1:4)
    @test nrow(run_dynamics(deepcopy(SB_MM), w).agg) == 4
end

const SB_NONE =
    r"^frame = :none: no scale index follows the fitted paths; fit\.growth holds the growth check on them$"
const SB_FN = sb_cost(() -> test_warns(() -> fit_baseline(sb_spec(SB_P; frame = :none), SB_MM,
                                                          SB_DYN), SB_NONE), "frame none")

@testset "held under frame = :none: the user's indices, unmoved" begin
    f = SB_FN
    @test f.status === :converged && f.met
    w = apply_baseline(f, SB_MM, SB_POL)
    @test all(fl -> getfield(w, fl) === getfield(SB_POL, fl), SB_INDEX)
    @test all(s -> all(t -> w.phil(s, t) == SB_POL.phil(s, t) * f.dyn.phil(s, t), 1:4),
              SB_D.sectors)
    # equal values pass, whatever the function
    @test apply_baseline(f, SB_MM, _with(SB_POL; scale = (r, t) -> 1.0)) isa DynOptions
    sc = _with(SB_POL; scale = (r, t) -> r == SB_B && t == 4 ? 1.02 : 1.0)
    @test sb_msg(() -> apply_baseline(f, SB_MM, sc)) == sb_owned(:scale, " of $SB_B", 1.02, 4, 1.0)
    sx = _with(SB_POL; scale_external = t -> t == 1 ? 0.99 : 1.0)
    @test sb_msg(() -> apply_baseline(f, SB_MM, sx)) == sb_owned(:scale_external, "", 0.99, 1, 1.0)
end

# the user's external index and capital: a path of its own on the external account
const SB_UX = _with(SB_DYN; scale_external = t -> 1.01^(t - 1))
const SB_FU = sb_cost(() -> fit_baseline(sb_spec(SB_P; dyn = SB_UX, frame_external = :user,
                                                 frame_capital = :user), SB_MM, SB_UX),
                      "external and capital the user's")

@testset "held under frame_external = :user and frame_capital = :user" begin
    f = SB_FU
    @test f.status === :converged && f.met
    pol = _with(SB_POL; scale_external = SB_UX.scale_external)
    w = apply_baseline(f, SB_MM, pol)
    @test w.scale_external === SB_UX.scale_external
    @test sb_values(w; fields = (:scale, :scale_pop)) ==
          sb_values(f.dyn; fields = (:scale, :scale_pop))
    # kref the user's: the scenario's own, free
    k = _with(pol; kref = (r, t) -> r == SB_A && t >= 2 ? 0.9 : 1.0)
    @test apply_baseline(f, SB_MM, k).kref === k.kref
    @test sb_msg(() -> apply_baseline(f, SB_MM, SB_POL)) ==
          sb_owned(:scale_external, "", 1.0, 2, 1.01)
end

const SB_PAY = sb_pay(0.05)
const SB_R = sb_cost(() -> refit_baseline(SB_F, SB_MM, SB_PAY), "refit, payroll tax")

@testset "refit: the scenario fitted to the baseline's targets" begin
    f, r = SB_F, SB_R
    @test r.status === :converged && r.met && all(r.targets.met) && all(r.targets.exact)
    rf = r.reference
    @test rf.p == f.p && all(rf.targets.equal) && rf.targets.base == f.targets.fitted &&
          rf.targets.fitted == r.targets.fitted
    @test rf.parameters.parameter == f.design.names && rf.parameters.shift == r.p .- f.p
    # RegionA's period-2 factor offsets the tax: 9.6e-3 measured, the others 2.2e-6 to 5.2e-5
    sh = abs.(rf.parameters.shift)
    @test sh[1] > 5e-3 && 0 < minimum(sh) && maximum(sh[2:6]) < 1e-4
    # a baseline of its own: its user, mark and scale indices from its paths
    @test r.user === SB_PAY && r.dyn.baseline_paths !== f.dyn.baseline_paths
    _, S, _ = _gf_tables(r.design.frame.data, _bl_scaled(r.design, SB_PAY, r.p))
    @test all(t -> r.dyn.scale(SB_A, t) == S[1, t], 1:4) && r.dyn.scale(SB_A, 4) !=
                                                             f.dyn.scale(SB_A, 4)
    rp = fit_report(r)
    @test rp.reference === rf && fit_report(f).reference === nothing
    @test last(rp.notes) == "the refit meets 6 of 6 target rows equal to its reference's by \
        construction, being exact: $(join(repr.(r.targets.name), ", ")); an effect read on them \
        against the reference is zero by construction"
    s = split(sprint(show, MIME"text/plain"(), r), '\n')
    @test "  refit: 6 of 6 target rows equal to the reference by construction, 6 within their sd" in
          s
    k = argmax(abs.(rf.parameters.shift))
    @test "  refit: \"$(f.design.names[k])\" shifts by $(_bd_n(rf.parameters.shift[k])) from \
        $(_bd_n(f.p[k]))" in s
    @test !occursin("refit", sprint(show, MIME"text/plain"(), f))
end

@testset "refit on another selection: parameters joined by name" begin
    f = SB_F
    ins = [SB_I[1], Instrument(driver = :lref, region = SB_B, across = :common, profile = :free,
                               prior_sd = 0.02)]
    r = sb_cost(() -> _bs_refit(f, SB_MM, SB_PAY; spec = _bs_spec(f.design.spec;
                                                                   instruments = ins)),
                "refit, another selection")
    @test r.status === :converged && r.met
    nm = r.design.names
    @test nm[1:3] == f.design.names[1:3] && all(startswith("lref #2, "), nm[4:6])
    # the start by name: the fit's p where the name is the fit's, else the new prior
    @test r.parameters.start == [f.p[1:3]; r.design.p0[4:6]]
    pa = r.reference.parameters
    @test pa.parameter == [nm; f.design.names[4:6]]
    @test ismissing.(pa.base) == [falses(3); trues(3); falses(3)] &&
          ismissing.(pa.fitted) == [falses(6); trues(3)] &&
          ismissing.(pa.shift) == [falses(3); trues(6)]
    @test fit_report(r).reference === r.reference
    s = split(sprint(show, MIME"text/plain"(), r), '\n')
    @test count(startswith("  refit: \""), s) == 3 &&
          all(l -> any(n -> occursin("\"$n\"", l), nm[1:3]), filter(startswith("  refit: \""), s))
end

@testset "refit on the fit's own dyn: it ends at its start" begin
    f = SB_F
    r = sb_cost(() -> refit_baseline(f, SB_MM, f.user), "refit, the fit's own dyn")
    @test r.status === :converged && r.met
    @test maximum(abs, r.p .- f.p) <= f.design.spec.tol * max(1, maximum(abs, f.p))
    @test r.iterations <= 2
end

@testset "the baseline option and groups under both modes" begin
    f = SB_F
    @test ScenarioBaseline(f).scenario === :held && ScenarioBaseline(f).draw === :held
    @test ScenarioBaseline(fit = f, scenario = :refit).changes == Symbol[]
    @test sb_msg(() -> baseline_group(ScenarioBaseline(f; scenario = :bogus), SB_MM, [])) ==
          "ScenarioBaseline: unknown scenario_baseline :bogus; pick from :held, :refit"
    @test sb_msg(() -> baseline_group(ScenarioBaseline(f; draw = :bogus), SB_MM, [])) ==
          "ScenarioBaseline: unknown draw_baseline :bogus; pick from :held, :refit"
    @test sb_msg(() -> baseline_group(1, SB_MM, [])) ==
          "baseline = Int64; give a BaselineFit or a ScenarioBaseline"
    sc = [("base", f.user), ("pay", SB_PAY)]
    # every scenario checked before any refit
    @test sb_msg(() -> baseline_group(ScenarioBaseline(f; scenario = :refit), SB_MM,
                                      [sc; ("short", dynoff(n_periods = 3))])) == "scenario \
        baseline: dyn runs 3 periods and the fit 4; give it the fit's horizon"
    h = baseline_group(f, SB_MM, sc)
    @test first.(h.scenarios) == ["base", "pay"] && h.scenarios[1][2] === f.dyn &&
          h.fits["pay"] === f
    g = baseline_group(ScenarioBaseline(f; scenario = :refit), SB_MM, sc).fits
    @test g["base"] === f && g["pay"].reference.p == f.p
end

@testset "refit_uncertainty: a refit without uncertainty, the same fit less its sensitivity" begin
    f = fit_baseline(_bs_spec(SB_F.design.spec; uncertainty = :sensitivity), SB_MM, SB_DYN;
                     start = SB_F.p)
    @test ScenarioBaseline(f).refit_uncertainty === :spec
    @test sb_msg(() -> baseline_group(ScenarioBaseline(f; refit_uncertainty = :off), SB_MM,
                                      [])) == "ScenarioBaseline: unknown refit_uncertainty :off; \
        pick from :spec, :none"
    @test sb_msg(() -> refit_baseline(f, SB_MM, SB_PAY; refit_uncertainty = :off)) ==
          "refit_baseline: unknown refit_uncertainty :off; pick from :spec, :none"
    a = refit_baseline(f, SB_MM, SB_PAY)
    b = refit_baseline(f, SB_MM, SB_PAY; refit_uncertainty = :none)
    @test a.sensitivity !== nothing && b.sensitivity === nothing
    @test a.design.spec.uncertainty === :sensitivity && b.design.spec.uncertainty === :none
    @test a.p == b.p && a.status === b.status === :converged && a.met && b.met &&
          a.objective == b.objective && isequal(a.targets, b.targets) &&
          isequal(a.reference, b.reference)
    sc = [("pay", SB_PAY), ("pay2", sb_pay(0.02))]
    g = baseline_group(ScenarioBaseline(f; scenario = :refit, refit_uncertainty = :none), SB_MM,
                       sc).fits
    @test g["pay"].p == b.p && g["pay"].sensitivity === nothing &&
          g["pay2"].sensitivity === nothing
end

@testset "the fit's own dyn on a build of a declared change: held anew, or refitted" begin
    f = SB_F
    ml = build(SB_D, ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0,
                                  labour = LabourClosure(alpha = 0.2)))
    h = _bs_scenario(ScenarioBaseline(f; changes = [:labour]), ml, f.user)
    # the held path, not the fit handed back: the same fitted paths made again
    @test h.fit === f && h.dyn !== f.dyn && h.dyn.baseline_paths === f.dyn.baseline_paths
    @test all(s -> all(t -> h.dyn.phil(s, t) ≈ f.dyn.phil(s, t), 1:4), SB_D.sectors)
    t = time()
    r = _bs_scenario(ScenarioBaseline(f; scenario = :refit, changes = [:labour]), ml, f.user)
    push!(SB_COST, ("refit, the fit's own dyn on labour.alpha", r.fit.evaluations,
                    r.fit.iterations, round(time() - t; digits = 1)))
    @test r.fit !== f && r.fit.user === f.user && r.fit.reference.p == f.p && r.fit.met
    @test r.dyn === r.fit.dyn && r.fit.p != f.p
    # a declared change the frame reads refuses the hold even of the fit's own dyn
    @test startswith(sb_msg(() -> _bs_scenario(ScenarioBaseline(f; changes = [:skills]), SB_MS,
                                               f.user)),
                     "scenario baseline: the frame reads l0s, wk of this build otherwise")
end

# a group's results by a plain loop on one build, as run_group runs them unbaselined
function sb_loop(sc)
    mm = build_model(SB_D, SB_OPTS)
    set_silent(mm.m)
    return Dict(n => (i == 1 || reset_model!(mm); run_dynamics(mm, dy))
                for (i, (n, dy)) in enumerate(sc))
end

@testset "run_group on a fitted baseline: effect frames under both modes" begin
    f = SB_F
    sc = [("base", f.user), ("pay", SB_PAY)]
    # unset, run_group runs as before: bit for bit the plain loop
    ref = sb_loop([("base", f.dyn), ("pay", SB_POL)])
    out = run_group(SB_D, SB_OPTS, [("base", f.dyn), ("pay", SB_POL)])
    @test all(n -> isequal(out[n].agg, ref[n].agg) && isequal(out[n].regional, ref[n].regional),
              ("base", "pay"))
    for m in (:held, :refit)
        dir = mktempdir()
        o = run_group(SB_D, SB_OPTS, sc; baseline = ScenarioBaseline(f; scenario = m),
                      reference = "base", resultsdir = dir, frames = (:regional,))
        @test isfile(joinpath(dir, "pay_effect_regional.arrow"))
        e = compare_to_baseline(o["pay"], o["base"]; frame = :regional)
        ga = e.gdp[(e.region .== SB_A) .& (e.period .>= 2)]
        # held: the tax's effect on product; refit: the targets met again, so none
        m === :held ? (@test all(<(-1e-4), ga)) :
        (@test maximum(abs, ga) <= 2 * f.design.spec.hard_sd)
    end
end

# a build with a natural resource: its endowment instrumented beside phil, on a user path
const SB_RJ = "RegionA:g2"
const SB_RO = ModelOptions(skills = true, baseline_scale = true, payroll_tax = 0.0,
                           resource_share = Dict(SB_RJ => 0.3), resource_esub = 0.6)
const SB_RM = build(SB_D, SB_RO)
const SB_RU = _with(SB_DYN; resource_supply = (s, t) -> s == SB_RJ ? 1.02^(t - 1) : 1.0)
const SB_RI = [SB_I; Instrument(driver = :resource, sector = SB_RJ, profile = :free,
                                prior_sd = 10.0)]
const SB_RP = readout(:sectoral, :price; sector = SB_RJ)
const SB_RQ = [0.01, 0.015, 0.02]

"A spec of exact gdp and resource-price targets over periods 2:4, read from a run at p."
function sb_rspec(p)
    tg(v) = [Target(readout = g, periods = 2:4, values = v[3i .+ (-2:0)])
             for (i, g) in enumerate([SB_G; SB_RP])]
    ds = baseline_design(BaselineSpec(instruments = SB_RI, targets = tg(ones(9))), SB_RM, SB_RU)
    y = baseline_read(ds, run_dynamics(deepcopy(SB_RM), baseline_dyn(ds, SB_RU, p)), SB_RM,
                      SB_RU)
    return BaselineSpec(instruments = SB_RI, uncertainty = :none, targets = tg(y))
end

const SB_RF = sb_cost(() -> fit_baseline(sb_rspec([SB_P; SB_RQ]), SB_RM, SB_RU), "resource")

@testset "a resource's endowment path survives a scenario held or refitted" begin
    f = SB_RF
    @test f.status === :converged && f.met && maximum(abs, f.p[7:9] .- SB_RQ) < 1e-6
    rv(dy) = sb_values(dy; fields = (:resource_supply,))[:resource_supply]
    # the fitted path: the user's 1.02 a period times the instrument's, other sectors at 1
    @test rv(f.dyn) == rv(baseline_dyn(f.design, SB_RU, f.p)) && rv(f.dyn) != rv(SB_RU)
    @test all(s -> s == SB_RJ || all(t -> f.dyn.resource_supply(s, t) == 1.0, 1:4),
              SB_D.sectors)
    # held on its own dyn: every driver back, the resource's included
    w = apply_baseline(f, SB_RM, f.user)
    @test sb_values(w) == sb_values(f.dyn)
    # held on a policy that moves the endowment: the scenario's path times the fitted factor
    pol = _with(sb_pay(0.05, SB_A, SB_RU);
                resource_supply = (s, t) -> s == SB_RJ ? 1.05^(t - 1) : 1.0)
    h = apply_baseline(f, SB_RM, pol)
    @test all(s -> all(t -> isapprox(h.resource_supply(s, t),
                                     pol.resource_supply(s, t) * f.dyn.resource_supply(s, t) /
                                     SB_RU.resource_supply(s, t); rtol = 1e-14), 1:4),
              SB_D.sectors)
    @test sb_values(h; fields = (:phil,)) == sb_values(f.dyn; fields = (:phil,))
    # refitted on the policy: the targets met again, its endowment the policy's times the refit
    r = sb_cost(() -> refit_baseline(f, SB_RM, pol), "refit, resource")
    @test r.status === :converged && r.met
    @test rv(r.dyn) == rv(baseline_dyn(r.design, pol, r.p))
    @test r.dyn.resource_supply(SB_RJ, 4) != h.resource_supply(SB_RJ, 4)
    @test all(t -> r.dyn.resource_supply("RegionA:g1", t) == 1.0, 1:4)
end

show(stdout, SB_COST; allrows = true, summary = false, eltypes = false)
println()
