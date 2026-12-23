@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# an industry cap over two regions' g2 and g3, the other over the rest and one household
const CS_D = load_data(datadir("example_small"))
const CS_S, CS_R = CS_D.sectors, CS_D.regions
const CS_IND = [s for s in CS_S if !startswith(s, "RoW") && occursin(r":g[23]$", s)]
const CS_OTH = filter(s -> !startswith(s, "RoW") && !(s in CS_IND), CS_S)
const CS_SEGS = [EtsSegment("industry"; sectors = CS_IND),
                 EtsSegment("other"; sectors = CS_OTH, households = [CS_R[1]])]
const CS_FREE = [j for j in eachindex(CS_S) if !(CS_S[j] in CS_IND || CS_S[j] in CS_OTH)]
# an ad-valorem rate of one per cent on the most intensive free emitter, and on RegionB's household
const CS_P = 0.01 / maximum(CS_D.co2[CS_FREE] ./ CS_D.x0[CS_FREE])
const CS_HP = 0.01 * sum(CS_D.cons0[:, 2]) / CS_D.co2_hh[2]
const CS_HHFUEL = r"^household_emissions = :fuel: fuel is under half of the household's purchases"

"Benchmark CO2 a segment of CS_SEGS covers."
cs_base(n) = n == "industry" ? sum(CS_D.co2[indexin(CS_IND, CS_S)]) :
             sum(CS_D.co2[indexin(CS_OTH, CS_S)]) + CS_D.co2_hh[1]

"Caps at `f` of each segment's benchmark from period 2, f by name, 0.95 where unnamed."
cs_cap(f = Dict{String,Float64}()) = (n, t) -> t >= 2 ? get(f, n, 0.95) * cs_base(n) : cs_base(n)

"The path prices on the emitters no segment covers, from period 2."
const CS_PATHS = (carbon_price = (s, t) -> s in CS_IND || s in CS_OTH || t < 2 ? 0.0 : CS_P,
                  carbon_price_hh = (r, t) -> r == CS_R[2] && t >= 2 ? CS_HP : 0.0)

"A build of the small table under `kw`, the fuel notice asserted where households emit on fuel."
cs_build(; d = CS_D, kw...) = (o = ModelOptions(; kw...);
    get(kw, :household_emissions, :auto) === :fuel ?
    test_warns(() -> build(d, o), CS_HHFUEL; allow = AUTO_EMISSIONS) :
    test_warns(() -> build(d, o); allow = AUTO_EMISSIONS))

"The segmented build in `clr` mode on the household's fuel."
cs_seg(clr; kw...) = cs_build(; carbon = :ets, ets_clearing = clr, carbon_hh = true,
                              household_emissions = :fuel, ets_segments = CS_SEGS, kw...)

"The run's drivers: the segment caps at `f`, the path prices, `T` periods."
cs_dyn(f = Dict{String,Float64}(); T = 3, kw...) =
    dynoff(; n_periods = T, ets_segment_cap = cs_cap(f), CS_PATHS..., kw...)

# the secant to a tolerance above the noise floor of a cap on half the emissions, 1.2e-12
const CS_TOL = 1e-10
const CS_RUNS = Dict(clr => (mm = cs_seg(clr);
                             dy = cs_dyn(; T = 4, ets_rtol = clr === :secant ? CS_TOL : ETS_RTOL);
                             (mm = mm, dy = dy, r = run_dynamics(deepcopy(mm), dy)))
                     for clr in (:secant, :auxiliary))

@testset "a fit through two segment prices: the secant's root find and the cap rows agree" begin
    od = [x for x in CS_S if !startswith(x, "RoW")][1:2:end]
    ev = filter(x -> !startswith(x, "RoW") && !(x in od), CS_S)
    sg = [EtsSegment("odd"; sectors = od), EtsSegment("even"; sectors = ev)]
    base(n) = sum(CS_D.co2[indexin(n == "odd" ? od : ev, CS_S)])
    dy = dynoff(n_periods = 3, ets_segment_cap = (n, t) -> (t >= 2 ? 0.97 : 10) * base(n))
    ins = [Instrument(driver = :phil, region = r, across = :common, prior_sd = 0.05)
           for r in CS_R[1:2]]
    ros = [readout(:regional, :gdp; region = r) for r in CS_R[1:2]]
    sp(tg) = BaselineSpec(; instruments = ins, targets = tg, frame = :none, uncertainty = :none)
    none = r"^frame = :none: no scale index follows the fitted paths"
    slow = (:info, r"^baseline spec: at the fit tolerance the secant re-solves each period")
    ms = Dict(clr => cs_build(; carbon = :ets, ets_clearing = clr, ets_segments = sg)
              for clr in (:auxiliary, :secant))
    ds = baseline_design(sp([Target(readout = ro, periods = 2:3, values = 1.0) for ro in ros]),
                         ms[:auxiliary], dy)
    y = baseline_read(ds, run_dynamics(deepcopy(ms[:auxiliary]),
                                       baseline_dyn(ds, dy, [0.01, -0.01])), ms[:auxiliary], dy)
    tg = [Target(readout = ros[i], periods = 2:3, values = y[2i-1:2i],
                 sd = 1e-4 .* abs.(y[2i-1:2i])) for i in 1:2]
    fits = Dict{Symbol,Any}()
    for clr in (:auxiliary, :secant)
        d = clr === :secant ? _with(dy; ets_rtol = ETS_RTOL_FIT) : dy
        fits[clr] = test_warns(() -> fit_baseline(sp(tg), ms[clr], d), none; allow = (slow,))
    end
    a, s = fits[:auxiliary], fits[:secant]
    @test a.status === s.status === :converged
    # each clearing meets its caps to the fit's tolerance: measured 6.9e-15 apart, 27 runs each
    @test maximum(abs.(s.p .- a.p)) <= 1e-9
    @test maximum(abs.(s.targets.miss_sd .- a.targets.miss_sd)) <= 1e-6
    res = run_dynamics(deepcopy(ms[:secant]), s.dyn)
    @test all(res.ets.residual[res.ets.period .>= 2] .<= ETS_RTOL_FIT)
end

# a fit on the cap rows of both segments
@testset "a fit differentiates through two caps: an emission factor to an intensity" begin
    for clr in (:auxiliary,)
        (; mm, dy) = CS_RUNS[clr]
        mf = cs_seg(clr; emission_factors = true)
        sec = CS_IND[1]
        ro = readout_ratio(readout(:sectoral, :co2; sector = sec),
                           readout(:sectoral, :output; sector = sec))
        plain = run_dynamics(deepcopy(mf), dy)
        v = readout_values(ro, plain, mf, dy)[1] .* [0.95, 0.9, 0.85]
        sp = BaselineSpec(; instruments = [Instrument(driver = :emission_factor, sector = sec,
                                                      profile = :free)],
                          targets = [Target(readout = ro, periods = 2:4, values = v)],
                          frame = :none, uncertainty = :none)
        f = test_warns(() -> fit_baseline(sp, mf, dy),
                       r"^frame = :none: no scale index follows the fitted paths";
                       allow = ((:info, r"^baseline spec: at the fit tolerance the secant"),))
        @test f.status === :converged && f.met
        @test maximum(abs.(f.targets.fitted .- v) ./ v) <= 1e-6
        res = run_dynamics(deepcopy(mf), f.dyn)
        @test all(res.ets.residual[res.ets.period .>= 2] .<= 1e-12)
    end
end
