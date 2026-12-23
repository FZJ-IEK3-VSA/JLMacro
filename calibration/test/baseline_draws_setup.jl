# conditional draws: fixtures on example_small, four periods; the statistics that read them

@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

using LinearAlgebra, Random, Statistics

const BU_D = load_data(datadir("example_small"))
const BU_A, BU_B = BU_D.regions[1], BU_D.regions[2]
const BU_MM = build(BU_D, ModelOptions(skills = true, baseline_scale = true))
const BU_DYN = dynoff(n_periods = 4)
const BU_GA = readout(:regional, :gdp; region = BU_A)
const BU_GB = readout(:regional, :gdp; region = BU_B)
# two-sided, at 0.999
const BU_Z = 3.2905

"The refusal message of f, or nothing."
bu_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"Text s whole, as a pattern."
bu_whole(s) = Regex("^\\Q" * s * "\\E\$")

"The chi-square quantile of k degrees at normal quantile z (Wilson-Hilferty)."
bu_chi2(k, z) = k * (1 - 2 / (9k) + z * sqrt(2 / (9k)))^3

"Whether draws X have mean m and covariance S on its range, at 0.999."
function bu_gauss(X, m, S)
    F = eigen(Symmetric(S))
    k = F.values .> 1e-12 * maximum(F.values)
    Y = (F.vectors[:, k] ./ sqrt.(F.values[k])')' * (X .- m)
    r, n = size(Y)
    # one-sided at 0.999: normal quantile 3.0902
    tm = n * sum(abs2, mean(Y; dims = 2)) <= bu_chi2(r, 3.0902)
    C = Y * Y' ./ n
    tc = n * (tr(C) - logdet(C) - r) <= bu_chi2(r * (r + 1) ÷ 2, 3.0902)
    return tm && tc
end

"Whether n draws of sd s come from sd σ, at 0.999."
bu_sd(s, σ, n) = bu_chi2(n - 1, -BU_Z) <= (n - 1) * s^2 / σ^2 <= bu_chi2(n - 1, BU_Z)

"Each readout of `ros` over periods 2:4 in a run at p."
function bu_reads(ins, ros, p; mm = BU_MM, dyn = BU_DYN)
    tg = [Target(readout = ro, periods = 2:4, values = 1.0) for ro in ros]
    ds = baseline_design(BaselineSpec(instruments = ins, targets = tg, uncertainty = :none), mm,
                         dyn)
    y = baseline_read(ds, run_dynamics(deepcopy(mm), baseline_dyn(ds, dyn, p)), mm, dyn)
    return [y[3 * (i - 1) .+ (1:3)] for i in eachindex(ros)]
end

"A spec drawing from the fit's posterior."
bu_spec(ins, tg; kw...) = BaselineSpec(; instruments = collect(Instrument, ins),
                                       targets = collect(Target, tg), uncertainty = :draws, kw...)

# A's product in period 4 exact, B's soft
bu_ins(; kw...) = [Instrument(driver = :phil, region = BU_A, across = :common, prior_sd = 0.02),
                   Instrument(; driver = :lref, region = BU_B, profile = :piecewise, breaks = [3],
                              prior_sd = 0.02, kw...)]
const BU_YA, BU_YB = bu_reads(bu_ins(), [BU_GA, BU_GB], [0.012, -0.007, 0.004])
const BU_TM = [Target(readout = BU_GA, periods = 4:4, values = BU_YA[3]),
               Target(readout = BU_GB, periods = 2:4, values = 1.002 .* BU_YB,
                      sd = 1e-3 .* BU_YB)]
const BU_W = [Watch(readout(:regional, :consumption; region = BU_A))]

"The exact rows' Jacobian over their sd; the soft rows' and the prior's."
function bu_rows(f)
    tg = f.targets
    J = f.jacobian ./ tg.sd
    return J[tg.exact, :], [J[.!tg.exact, :]; _bf_prior(f.design, f.p)[2]]
end

"The covariance on the null space of C and H under precision A'A."
function bu_cov(C, A; H = zeros(0, size(A, 2)))
    Z = nullspace([C; H])
    return Z * inv(Z' * A' * A * Z) * Z'
end
