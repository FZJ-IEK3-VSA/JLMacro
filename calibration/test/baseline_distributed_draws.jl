@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))
@isdefined(dv_pair) || include(joinpath(@__DIR__, "baseline_distributed_setup.jl"))
@isdefined(BU_D) || include(joinpath(@__DIR__, "baseline_draws_setup.jl"))

# under draws, B's product soft at 2 per cent: linear draws miss the exact row, corrected meet it
const DW_TL = [BU_TM[1]; Target(readout = BU_GB, periods = 2:4, values = 1.002 .* BU_YB,
                                sd = 2e-2 .* BU_YB)]
"The cases: name, spec, build, options, start."
const DW_CASES = [
    ("draws, linear", bu_spec(bu_ins(), DW_TL; n_draws = 20), BU_MM, BU_DYN, nothing),
    ("draws, corrected", bu_spec(bu_ins(), DW_TL; n_draws = 20, draw_exact = :corrected), BU_MM,
     BU_DYN, nothing)]

@testset "made ahead in this process: $name" for (name, sp, mm, dy, st) in DW_CASES
    f, g, ls, ld = dv_pair(name, sp, mm, dy; start = st)
    dv_check(f, g, ls, ld)
    if name == "draws, linear"
        @test f.draws.sampled == 20 && f.draws.miss_bound > 2
    else
        @test f.draws.miss_bound <= 1 && any(>(0), f.draws.sample.steps)
    end
end

# Opt-in: spins up worker processes. JLMACRO_TEST_DISTRIBUTED=1.
if get(ENV, "JLMACRO_TEST_DISTRIBUTED", "") == "1"
    @testset "on two workers: $name" for (name, sp, mm, dy, st) in DW_CASES
        f, g, ls, ld = dv_pair(name, sp, mm, dy; how = :workers, nworkers = 2, start = st)
        dv_check(f, g, ls, ld; workers = 2)
    end
end

show(stdout, DV_COST; allrows = true, summary = false, eltypes = false)
println()
