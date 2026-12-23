@isdefined(SQ_MN) || include(joinpath(@__DIR__, "baseline_sequential_more_setup.jl"))

@testset "measured on the foreign rate read again: later blocks move an earlier record" begin
    ins, tg = sq_measured(SQ_MN, SQ_YN, :nfa, SQ_PF)
    fj, fs = sq_both("foreign rate, per iteration", sq_spec(ins, tg), SQ_MN, SQ_YN)
    @test fj.status === :converged && fj.met
    @test fs.status === :converged && fs.met
    # the record at the final parameters moves the earlier blocks' targets
    @test fs.blocks.drift[1] > 0
    println("foreign rate read again: drift by block ", fs.blocks.drift, " sd, p from the \
             joint fit by ", maximum(abs, fs.p .- fj.p))
    @test sq_rerun(fs, SQ_MN) == fs.targets.fitted
    sp = sq_spec(ins, tg; engine = :sequential, measurement = :start, on_miss = :report)
    f0 = sq_reported(() -> sq_fit("foreign rate, at the start", sp, SQ_MN, SQ_YN))
    @test f0.converged && f0.blocks.drift == zeros(3) && sq_rerun(f0, SQ_MN) == f0.targets.fitted
    # at a hundredth of hard_sd the drift leaves exact rows met in their blocks missed
    sp = sq_spec(ins, tg; engine = :sequential, hard_sd = 1e-8, on_miss = :report)
    fh = sq_reported(() -> sq_fit("foreign rate, hard_sd 1e-8", sp, SQ_MN, SQ_YN))
    @test any(x -> startswith(x, "exact targets met in their block miss on the full run at \
        the fitted parameters: ") && endswith(x, ", the run reading them otherwise than their \
        block's runs; set engine = :joint, or give the targets an sd"), fh.shortfalls)
    println("foreign rate at hard_sd 1e-8: drift by block ", fh.blocks.drift, " sd")
end

show(stdout, SQ_COST; allrows = true, summary = false, eltypes = false)
println()
