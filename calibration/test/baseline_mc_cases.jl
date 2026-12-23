@isdefined(BC_MM) || include(joinpath(@__DIR__, "baseline_mc_cases_setup.jl"))

# held, refitted and drawn baselines under the lref, kref, wint and share instruments
@testset "an lref instrument on regional product" begin
    ins = [Instrument(driver = :lref, region = r, across = :common, profile = :free,
                      prior_sd = 0.02) for r in (BC_A, BC_B)]
    sp = bc_spec(ins, BC_G, [0.01, 0.012, -0.005, 0.006], BC_MM, BC_DYN)
    f = bc_cost(() -> fit_baseline(sp, BC_MM, BC_DYN), "lref", "fit")
    bc_accept("lref", f, BC_D, BC_O, BC_MM, bc_pol(BC_DYN, BC_A), bc_pol(BC_DYN, BC_B))
end

@testset "a kref instrument on regional product" begin
    ins = [Instrument(driver = :kref, region = r, across = :common, profile = :free,
                      prior_sd = 0.02) for r in (BC_A, BC_B)]
    sp = bc_spec(ins, BC_G, [0.01, 0.012, -0.005, 0.006], BC_MM, BC_DYN)
    f = bc_cost(() -> fit_baseline(sp, BC_MM, BC_DYN), "kref", "fit")
    bc_accept("kref", f, BC_D, BC_O, BC_MM, bc_pol(BC_DYN, BC_A), bc_pol(BC_DYN, BC_B))
end

@testset "frame = :fitted, the wage intercept on unemployment" begin
    ros = [readout(:regional, :unemployment; region = r) for r in (BC_A, BC_B)]
    ins = [Instrument(driver = d, region = r, across = :common, profile = :free, prior_sd = 0.05)
           for d in (:wint, :phil) for r in (BC_A, BC_B)]
    p = [0.02, 0.01, -0.01, -0.005, 0.01, 0.012, 0.005, 0.004]
    sp = bc_spec(ins, [ros; BC_G], p, BC_MM, BC_DYN; frame = :fitted)
    f = bc_cost(() -> fit_baseline(sp, BC_MM, BC_DYN), "wint, fitted frame", "fit")
    bc_accept("wint, fitted frame", f, BC_D, BC_O, BC_MM, bc_pol(BC_DYN, BC_A),
              bc_pol(BC_DYN, BC_B))
end

const BC_DG = load_data(datadir("small_generation"))
const BC_OG = ModelOptions(production = :klems, generation_nest = :technology,
                           share_shifters = true, baseline_scale = true)
const BC_MG = build(BC_DG, BC_OG)

@testset "share instruments of a generation mix on small_generation" begin
    dy = dynoff(n_periods = 3, sector_accounts = true)
    gm = generation_mix(BC_MG; region = BC_A, periods = 2:3,
                        values = ["wind" => [0.22, 0.24], "coal" => [0.28, 0.26]])
    f = bc_cost(() -> fit_baseline(BaselineSpec(; gm..., uncertainty = :none), BC_MG, dy),
                "generation mix", "fit")
    bc_accept("generation mix", f, BC_DG, BC_OG, BC_MG, bc_pol(dy, BC_A), bc_pol(dy, BC_B);
              draws = (elasticities = Dict{Symbol,Function}(:SIGMA_GEN => rng -> 1 + rand(rng)),))
end

show(stdout, BC_COST; allrows = true, summary = false, eltypes = false)
println()
