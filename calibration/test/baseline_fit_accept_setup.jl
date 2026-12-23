# the estimator's acceptance fixtures, shared by baseline_fit_accept.jl and baseline_fit_loops.jl

@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const BA_D = load_data(datadir("example_small"))
const BA_A, BA_B = BA_D.regions[1], BA_D.regions[2]
const BA_SA, BA_SB = BA_D.sectors[sectors_in(BA_D, 1)], BA_D.sectors[sectors_in(BA_D, 2)]
const BA_OPTS = (skills = true, baseline_scale = true)
const BA_MM = build(BA_D, ModelOptions(; BA_OPTS...))
const BA_DYN = dynoff(n_periods = 4)
const BA_GA = readout(:regional, :gdp; region = BA_A)
const BA_GB = readout(:regional, :gdp; region = BA_B)
const BA_COST = DataFrame(fit = String[], runs = Int[], jacobians = Int[], seconds = Float64[])

"The refusal message of f, or nothing."
ba_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A pattern matching the whole of text s, literally."
ba_whole(s) = Regex("^\\Q" * s * "\\E\$")

"A spec of the built options: joint, serial, no uncertainty."
ba_spec(ins, tg; kw...) = BaselineSpec(; instruments = collect(Instrument, ins),
                                       targets = collect(Target, tg), uncertainty = :none, kw...)

"Each readout of `ros` over periods 2:T, as a run of the design at p reads it."
function ba_reads(ins, ros, p; mm = BA_MM, dyn = BA_DYN, kw...)
    T = dyn.n_periods
    tg = [Target(readout = ro, periods = 2:T, values = 1.0) for ro in ros]
    ds = baseline_design(ba_spec(ins, tg; kw...), mm, dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p)), mm, dyn)
    return [y[(T - 1) * (i - 1) .+ (1:(T - 1))] for i in eachindex(ros)]
end

"Targets 0.2 per cent above `ys`, sd 0.1 per cent of each, absolute, in units divided by s."
ba_soft(ros, ys; s = 1.0) = [Target(readout = ro, periods = 2:4, values = 1.002 .* y ./ s,
                                    sd = 1e-3 .* y ./ s) for (ro, y) in zip(ros, ys)]

"Fit, its runs and wall time entered in the cost table under `name`."
function ba_fit(name, sp, mm = BA_MM, dyn = BA_DYN; kw...)
    t = time()
    f = fit_baseline(sp, mm, dyn; kw...)
    push!(BA_COST, (name, f.evaluations, f.iterations, round(time() - t; digits = 1)))
    return f
end

"The readouts of a fit's design on a run of its own at p."
ba_at(f, p; mm = BA_MM, dyn = BA_DYN) =
    baseline_read(f.design, run_dynamics(deepcopy(mm), baseline_dyn(f.design, dyn, p)), mm, dyn)

"Forward differences at 1e-6 by hand against the fit's central Jacobian, the largest relative."
function ba_hand(f; mm = BA_MM, dyn = BA_DYN)
    y0 = ba_at(f, f.p; mm, dyn)
    return maximum(eachindex(f.p)) do j
        q = copy(f.p)
        q[j] += 1e-6
        s = (ba_at(f, q; mm, dyn) .- y0) ./ 1e-6
        maximum(abs, s .- f.jacobian[:, j]) / maximum(abs, f.jacobian[:, j])
    end
end

const BA_I1 = [Instrument(driver = :phil, region = BA_A, across = :common, prior_sd = 0.02),
               Instrument(driver = :lref, region = BA_B, profile = :piecewise, breaks = [3],
                          prior_sd = 0.02)]
const BA_P1 = [0.012, -0.007, 0.004]
const BA_Y1 = ba_reads(BA_I1, [BA_GA, BA_GB], BA_P1)
const BA_T1 = ba_soft([BA_GA, BA_GB], BA_Y1)

const BA_FALLS = "fit_baseline falls short: "
const BA_KEEP = "; or set on_miss = :report to keep the fit"
const BA_KINK = r"^fit_baseline: the fit converged on a kink, "

"The text of exact targets missed: each row's name and miss in sd, then what else holds."
ba_missed(xs, also = ""; held = false) = "exact targets missed: $(join(["\"$n\" by $v sd"
                                                                     for (n, v) in xs], ", "))\
    $also; widen the bounds, add an instrument or a segment (breaks, profile = :free), or give \
    the targets an sd$(isempty(also) ? BA_LOCAL : "")$(held ? BA_HELD : BA_KEPT)"
const BA_LOCAL = "; with no bound active they conflict or the fit is local: start elsewhere to tell"
const BA_KEPT = "; the fit kept is the least squares of their misses over hard_sd, which outweigh \
    every other row, so its other parameters are set only to that sum's rounding"
const BA_HELD = "; the fit kept takes their least squares first and sets the rest within what it \
    leaves, then, where it converged, steps on the exact rows alone, up to EXACT_CLOSES = 4 \
    times, to the solves' precision"
