@isdefined(BC_MM) || include(joinpath(@__DIR__, "baseline_mc_cases_setup.jl"))

# held, refitted and drawn baselines under measuring, ETS and additive fits
const BC_DE = load_data(datadir("small_open"))
const BC_OE = ModelOptions(public_agents = :regional, baseline_scale = true)
const BC_ME = build(BC_DE, BC_OE)

@testset "a measuring baseline, the debt steer" begin
    dy = DynOptions(n_periods = 3, debt_feedback = :path, debt0 = 1e-3 .* _agent_purchases(BC_ME))
    A, B = BC_DE.regions
    g = [readout(:regional, :gdp; region = r) for r in (A, B)]
    ins = [Instrument(driver = d, region = r, across = :common, profile = :free, prior_sd = 0.02)
           for (d, r) in ((:phil, A), (:lref, B))]
    sp = bc_spec(ins, g, [0.012, 0.01, -0.007, -0.005], BC_ME, dy)
    f = bc_cost(() -> fit_baseline(sp, BC_ME, dy), "debt steer", "fit")
    @test f.measured.record.steer !== nothing
    bc_accept("debt steer", f, BC_DE, BC_OE, BC_ME, bc_pol(dy, A), bc_pol(dy, B);
              measure = :draw)
end

const BC_ON = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                           baseline_scale = true)
const BC_MN = build(BC_D, BC_ON)

@testset "a measuring baseline, the foreign rate under measure = :draw" begin
    dy = DynOptions(n_periods = 3, nfa_interest = 0.02, nfa_feedback = :consumption,
                    nfa_rate_update = :state, nfa0 = 0.01 * BC_D.bhi_r[1] .* [1.0, 0.0, -1.0])
    ins = [Instrument(driver = d, region = r, across = :common, profile = :free, prior_sd = 0.02)
           for (d, r) in ((:phil, BC_A), (:lref, BC_B))]
    sp = bc_spec(ins, BC_G, [0.012, 0.01, -0.007, -0.005], BC_MN, dy)
    f = bc_cost(() -> fit_baseline(sp, BC_MN, dy), "foreign rate", "fit")
    @test f.measured !== nothing
    bc_accept("foreign rate", f, BC_D, BC_ON, BC_MN, bc_pol(dy, BC_A), bc_pol(dy, BC_B);
              measure = :draw)
end

const BC_OT = ModelOptions(baseline_scale = true, carbon = :ets)
const BC_MT = build(BC_D, BC_OT)

@testset "an ETS cap cleared by the secant at the fit's tolerance" begin
    e = sum(BC_D.co2)
    dy = dynoff(n_periods = 3, ets_cap = t -> t >= 2 ? 0.97e : 2e, ets_rtol = ETS_RTOL_FIT)
    ins = [Instrument(driver = :phil, region = r, across = :common, profile = :free,
                      prior_sd = 0.02) for r in (BC_A, BC_B)]
    sp = bc_spec(ins, BC_G, [0.012, 0.01, 0.006, 0.004], BC_MT, dy)
    f = bc_cost(() -> fit_baseline(sp, BC_MT, dy), "ets secant", "fit")
    bc_accept("ets secant", f, BC_D, BC_OT, BC_MT, bc_pol(dy, BC_A), bc_pol(dy, BC_B))
end

const BC_OD = ModelOptions(fiscal_instrument = :lump_sum, payroll_tax = 0.1, capital_tax = 0.05,
                           fiscal = :balanced, public_agents = :regional, baseline_scale = true)
const BC_MD = build(BC_D, BC_OD)

@testset "the additive deficit on debt over product" begin
    dy = dynoff(n_periods = 4, lref = (r, t) -> 1.02^(t - 1), stock_path = :law,
                debt_interest = 0.02, debt_accumulation = :deficit, debt0 = 0.3 .* BC_D.bhi_r,
                sector_accounts = true)
    ro = readout_ratio(readout(:regional, :debt; region = BC_A),
                       readout(:regional, :gdp_nominal; region = BC_A))
    r0 = run_dynamics(deepcopy(BC_MD), dy).regional
    b0 = (r0.debt ./ r0.gdp_nominal)[r0.region .== BC_A][1]
    sp = BaselineSpec(; instruments = [Instrument(driver = :deficit, region = BC_A,
                                                  profile = :free, prior_sd = 1.0)],
                      targets = [Target(readout = ro, periods = 2:4, values = b0 .+ 0.01 .* (1:3))],
                      uncertainty = :none)
    f = bc_cost(() -> fit_baseline(sp, BC_MD, dy), "deficit", "fit")
    @test f.dyn.gdef_path isa BaselineShift
    bc_accept("deficit", f, BC_D, BC_OD, BC_MD, bc_pol(dy, BC_A), bc_pol(dy, BC_B))
end

show(stdout, BC_COST; allrows = true, summary = false, eltypes = false)
println()
