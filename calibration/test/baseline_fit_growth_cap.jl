@isdefined(BA_I1) || include(joinpath(@__DIR__, "baseline_fit_accept_setup.jl"))

# the small table's investment under the keynesian closure, each region's scale growing 0.2% at most
const BA_MK = build(BA_D, ModelOptions(skills = true, baseline_scale = true, trade = :mrio,
                                       public_agents = :regional, investment_pool = :regional))
const BA_DK = dynoff(n_periods = 3, investment_closure = :keynesian,
                     investment_scale_growth_cap = 0.002)
const BA_IK = readout(:regional, :investment; region = BA_A)
const BA_GK = readout(:regional, :gdp; region = BA_B)
const BA_CAPK = (3, "cap:investment_scale[1]", :upper)
const BA_INK = [Instrument(driver = :phil, region = BA_A, across = :common, prior_sd = 0.05),
                Instrument(driver = :phil, region = BA_B, across = :common, prior_sd = 0.05)]
const BA_FRK = r"^frame = :none: no scale index follows the fitted paths; fit.growth holds"

"Region A's phil where its scale meets the cap in period 3, B's at qb: investment, slopes, pull."
function ba_kedge(ins, qb)
    ds = baseline_design(ba_spec(ins, [Target(readout = BA_IK, periods = 3:3, values = 1.0,
                                              sd = 1.0)]; frame = :none), BA_MK, BA_DK)
    x(a) = [a; qb]
    at(a) = run_dynamics(deepcopy(BA_MK), baseline_dyn(ds, BA_DK, x(a)); bounds = true)
    on(a) = (b = at(a).bounds; BA_CAPK in zip(b.period, b.variable, b.bound))
    y(a) = only(baseline_read(ds, at(a), BA_MK, BA_DK))
    lo, hi = 0.0, 0.03
    for _ in 1:50
        m = (lo + hi) / 2
        on(m) ? (hi = m) : (lo = m)
    end
    v, d = y(hi), 1e-3
    r, J = _bf_prior(ds, x(hi))
    return (; p = hi, v, below = (v - y(hi - d)) / d, above = (y(hi + d) - v) / d,
            pull = dot(r, J[:, 1]))
end

"A target on A's period-3 investment pulling as hard as the prior over each side's mean slope."
function ba_ktarget(e)
    sd = 1e-3 * e.v
    return Target(readout = BA_IK, periods = 3:3, sd = sd,
                  values = e.v + sqrt(e.pull / e.below * e.pull / e.above) * sd^2)
end

"A fit on the growth cap, its warning and the kink's info line asserted."
ba_kfit(nm, sp) = test_warns(() -> ba_fit(nm, sp, BA_MK, BA_DK), BA_FRK, (:info, BA_KINK);
                             min_level = Test.Logging.Info)

@testset "a target with an sd beyond a growth cap on investment: certified from its distance" begin
    e = ba_kedge(BA_INK[1:1], Float64[])
    # the slope of investment falls by a factor 3.03 across the cap
    @test e.below > 2 * e.above > 0
    sp(kp) = ba_spec(BA_INK[1:1], [ba_ktarget(e)]; frame = :none, kink_pieces = kp)
    f = ba_kfit("beyond a growth cap on investment", sp(:slacks))
    @test f.status === :converged && f.met && isempty(f.shortfalls)
    k = f.kink
    @test k.bound == BA_CAPK && k.placed === :slack && all(g -> abs(g) < 1e-8, k.gains)
    @test abs(f.p[1] - e.p) < 1e-9
    # measured 8 Jacobians and 109 runs
    @test f.iterations <= 10 && f.evaluations <= 125
    g = ba_kfit("beyond a growth cap on investment, columns", sp(:columns))
    @test g.status === :converged && g.kink.bound == BA_CAPK
    @test abs(g.p[1] - f.p[1]) <= f.design.spec.tol * abs(f.p[1])
    # the columns' pieces certify the same point
    c = _bf_context(f.design, BA_MK, BA_DK)
    ev, _ = _bf_eval(c, f.p, nothing)
    jh = _bf_noise_at(c, _bf_jac(c, _bf_cells(f.design, BA_MK), f.p, ev, nothing, true, false))
    pc = _bf_pieces(c, jh, f.p, (; ev), f.noise.used ./ f.targets.sd; surfaces = false)
    G, h, _ = _bf_constraints(f.design)
    r = _bf_resid(c, f.p, ev)
    kn = _lm_kink(pc, r, _lm_scale(pc.JA, nothing), G, _slack(G, h, f.p))
    @test pc.bound == BA_CAPK && kn !== nothing && all(<=(1e-8 * dot(r, r)), kn.gains)
end

@testset "a target beyond the growth cap beside an exact target: certified from its distance" begin
    e = ba_kedge(BA_INK, [0.01])
    vb = ba_reads(BA_INK, [BA_GK], [e.p, 0.01]; mm = BA_MK, dyn = BA_DK, frame = :none)[1][2]
    tg = [ba_ktarget(e); Target(readout = BA_GK, periods = 3:3, values = vb)]
    fs = map((:weighted, :constrained)) do ex
        f = ba_kfit("growth cap beside an exact target, $ex",
                    ba_spec(BA_INK, tg; frame = :none, kink_pieces = :slacks, exact_rows = ex))
        @test f.status === :converged && f.met && isempty(f.shortfalls)
        k = f.kink
        @test k.bound == BA_CAPK && k.placed === :slack && all(g -> abs(g) < 1e-8, k.gains)
        @test abs(f.targets.fitted[2] - vb) <= f.design.spec.hard_sd * vb
        # measured 23 Jacobians and 291 runs weighted, 13 and 137 held
        @test f.iterations <= (ex === :weighted ? 25 : 15) &&
              f.evaluations <= (ex === :weighted ? 317 : 160)
        return f
    end
    # held exact rows end on the same kink: 1.0e-8 of A's phil apart
    @test all(abs.(fs[1].p .- fs[2].p) .<= 1e-7 .* abs.(fs[1].p))
end

const BA_STALLS = "the solver stalls after \\d+ Jacobians, no step gaining at any damping, its \
    solution on a run bound that switches: "
const BA_COLSTALL = BA_STALLS * "cap:investment_scale\\[1\\] in period 3 at its upper; fit with \
    that bound away, or start elsewhere, or set kink_pieces = :slacks"

@testset "the growth cap beside an exact target from the columns: weighted rows stall" begin
    e = ba_kedge(BA_INK, [0.01])
    vb = ba_reads(BA_INK, [BA_GK], [e.p, 0.01]; mm = BA_MK, dyn = BA_DK, frame = :none)[1][2]
    tg = [ba_ktarget(e); Target(readout = BA_GK, periods = 3:3, values = vb)]
    sp(ex) = ba_spec(BA_INK, tg; frame = :none, kink_pieces = :columns, exact_rows = ex,
                     on_miss = :report)
    f = test_warns(() -> ba_fit("growth cap beside an exact target, columns, weighted",
                                sp(:weighted), BA_MK, BA_DK),
                   Regex("^" * BA_FALLS * BA_COLSTALL * "\$"), BA_FRK)
    @test f.status === :stalled && f.kink === nothing
    @test length(f.shortfalls) == 1 && occursin(Regex("^" * BA_COLSTALL * "\$"), f.shortfalls[1])
    # measured 19 Jacobians and 218 runs
    @test f.iterations <= 25 && f.evaluations <= 246
    # held exact rows step off the kink from the columns and converge: 13 Jacobians, 137 runs
    g = test_warns(() -> ba_fit("growth cap beside an exact target, columns, constrained",
                                sp(:constrained), BA_MK, BA_DK), BA_FRK)
    @test g.status === :converged && g.met && isempty(g.shortfalls)
    @test g.iterations <= 15 && g.evaluations <= 158
end

show(stdout, BA_COST; allrows = true, summary = false, eltypes = false)
println()
