@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the forward_calibration preset: its closure, its capital path, its targets and its fits
const FW_D = load_data(datadir("example_small"))
const FW_A, FW_B = FW_D.regions[1], FW_D.regions[2]
const FW_R = FW_D.regions
# the closed world: the regions lend to each other, the outside world trades nothing
const FW_OPTS = forward_options()
const FW_MM = build(FW_D, ModelOptions(; FW_OPTS...))
const FW_T = 3
const FW_DYN0 = dynoff(n_periods = FW_T, report_detail = :extended)
const FW_GDP = [FW_A => 0.02]
const FW_DYN = forward_dyn(FW_MM, FW_DYN0; gdp = FW_GDP)
const FW_JOINT = Dict{String,Any}()
const FW_COST = DataFrame(case = String[], engine = Symbol[], parameters = Int[], runs = Int[],
                          jacobians = Int[], seconds = Float64[], miss_sd = Float64[])

"The refusal message of f, or nothing."
fw_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"The fit of `sp`, tabled under `name`."
function fw_fit(name, sp, mm = FW_MM, dyn = FW_DYN)
    t = time()
    f = fit_baseline(sp, mm, dyn)
    push!(FW_COST, (name, sp.engine, length(f.p), f.evaluations, f.iterations,
                    round(time() - t; digits = 1), maximum(abs, f.targets.miss_sd)))
    return f
end

"The sectors the productivity instruments of a fit move, the carriers' left out."
fw_gross(f) = reduce(vcat, [collect(i.sector) for i in f.design.spec.instruments
                            if i.driver === :gross && !startswith(i.label, "carriers'")])

"Largest fall of a moved productivity from one period to the next, as a share, over 2:T."
function fw_fall(f, T = f.design.n_periods)
    v(x, s, t) = getfield(f.dyn, x)(s, t)
    return maximum(1 - v(x, s, t) / v(x, s, t - 1)
                   for x in (:phil, :phik, :phim), s in fw_gross(f), t in 2:T)
end

"A forward fit checked: converged, every target exact and met to hard_sd, no productivity falling."
function fw_accept(f)
    @test f.status === :converged && f.met
    @test all(f.targets.exact) && maximum(abs, f.targets.miss_sd) <= 1
    @test fw_fall(f) <= 0
    @test f.design.spec.metric === :level
    @test all(i -> i.profile === :free, f.design.spec.instruments)
end

"Each region's column c of run res, one row per period."
fw_col(res, r, c) = res.regional[res.regional.region .== r, c]

"Full employment: unemployment at benchmark, the labour force hired, its wages paid."
function fw_labour(mm, dyn)
    m = deepcopy(mm)
    res = run_dynamics(m, dyn)
    d = m.d
    for (ri, r) in enumerate(d.regions)
        u = fw_col(res, r, :unemployment)
        @test maximum(abs.(u .- u[1])) <= 1e-10
        @test fw_col(res, r, :employment) ≈
              [sum(d.l0[sectors_in(d, ri)]) * dyn.lref(r, t) for t in 1:dyn.n_periods] rtol = 1e-9
        # the wage bill at the last solve, the household's labour endowment
        pl = value(m.m[:PL][r])
        paid = sum(_value(compensated_demand(m.m[:Y][d.sectors[j]], m.m[:PL][r]; depth = 0)) *
                   value(m.m[:Y][d.sectors[j]]) for j in sectors_in(d, ri)) * pl
        hh = pl * sum(d.l0[sectors_in(d, ri)]) * value(m.m[:LSC][r])
        @test abs(paid - hh) <= 1e-9 * paid
        @test abs(paid - _wage_emp(m, r)[2]) <= 1e-9 * paid
    end
    return res
end
