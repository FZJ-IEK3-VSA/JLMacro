@isdefined(BA_I1) || include(joinpath(@__DIR__, "baseline_fit_accept_setup.jl"))

# the estimator's invariance to the start and repetition under each loop a run iterates
const BA_E = sum(BA_D.co2)
const BA_CAP = t -> t >= 2 ? 0.97BA_E : 2BA_E
# each loop of the run: the build, the horizon, and the start's bound at the order measured
const BA_LOOPS = [
    ("ETS auxiliary", build(BA_D, ModelOptions(; BA_OPTS..., carbon = :ets,
                                               ets_clearing = :auxiliary)),
     dynoff(n_periods = 4, ets_cap = BA_CAP), 1e-12),
    ("ETS secant", build(BA_D, ModelOptions(; BA_OPTS..., carbon = :ets)),
     dynoff(n_periods = 4, ets_cap = BA_CAP, ets_rtol = ETS_RTOL_FIT), 1e-11),
    ("balanced payroll", build(BA_D, ModelOptions(; BA_OPTS..., fiscal = :balanced,
                                                  fiscal_instrument = :payroll,
                                                  payroll_tax = 0.2)),
     dynoff(n_periods = 4, current_rtol = CURRENT_RTOL_FIT), 5e-10),
    ("warmstart", BA_MM, dynoff(n_periods = 4, warmstart = true), 1e-12)]

@testset "invariance to the start and repetition: $nm" for (nm, m, dy, tol) in BA_LOOPS
    sp = ba_spec(BA_I1, ba_soft([BA_GA, BA_GB], ba_reads(BA_I1, [BA_GA, BA_GB], BA_P1; mm = m,
                                                          dyn = dy)))
    f0 = ba_fit(nm, sp, m, dy)
    @test f0.status === :converged && f0.met
    fs = ba_fit("$nm, start 0.05", sp, m, dy; start = fill(0.05, 3))
    @test fs.status === :converged
    # measured in p: 2.1e-13, 1.5e-12, 1.2e-10 (the budgets' current_rtol), 3.5e-13
    @test maximum(abs, fs.p .- f0.p) < tol
    f2 = ba_fit("$nm again", sp, m, dy)
    @test isequal(f2.p, f0.p) && isequal(f2.targets, f0.targets) &&
          isequal(f2.jacobian, f0.jacobian)
    @test !isequal(fs.p, f0.p)
    # forward differences at 1e-6 by hand against the central Jacobian
    @test ba_hand(f0; mm = m, dyn = dy) < 1e-4
end

show(stdout, BA_COST; allrows = true, summary = false, eltypes = false)
println()
