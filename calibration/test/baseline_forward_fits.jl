@isdefined(FW_MG) || include(joinpath(@__DIR__, "baseline_forward_more_setup.jl"))

# forward fits by the joint engine on the small build, the sequential engine against them

@testset "a forward fit: product growth met exactly, no productivity falling" begin
    f = fw_fit("absorption, stated", fw_spec(engine = :joint))
    FW_JOINT["absorption, stated"] = f
    fw_accept(f)
    @test f.design.spec.engine === :joint
    # full employment holds unemployment at its benchmark and the labour accounts balance
    fw_labour(FW_MM, f.dyn)
end

@testset "the stated stock against the accumulated one on the fitted drivers" begin
    f = fw_fit("absorption, stated, T = 4",
               fw_spec(engine = :joint, dyn = forward_dyn(FW_MM, _with(FW_DYN0; n_periods = 4);
                                                        gdp = FW_GDP)),
               FW_MM, forward_dyn(FW_MM, _with(FW_DYN0; n_periods = 4); gdp = FW_GDP))
    fw_accept(f)
    acc = _with(f.dyn; capital_accum = true, capital_growth = :none, kref = (r, t) -> 1.0)
    st, ac = run_dynamics(deepcopy(FW_MM), f.dyn), run_dynamics(deepcopy(FW_MM), acc)
    @test growth_capital_residual(FW_MM, acc, ac) == (0.0, "")
    G = [1.0, 1.02, 1.02^2, 1.02^3]
    for r in FW_R
        ks, ka = fw_col(st, r, :capital), fw_col(ac, r, :capital)
        iv = fw_col(ac, r, :investment_volume)
        g = r == FW_A ? G : ones(4)
        # the stated stock: investment at the target index
        @test all(ks[t + 1] ≈ 0.94 * ks[t] + 0.06 * g[t] for t in 1:3)
        # the accumulated reads the investment volume: the gap is its miss, depreciated
        gap = [0.0; [sum(0.06 * 0.94^(t - 1 - u) * (iv[u] - g[u]) for u in 1:(t - 1))
                     for t in 2:4]]
        @test maximum(abs.(ka .- ks .- gap)) <= 1e-12
        @test maximum(abs.(ka[1:2] .- ks[1:2])) <= 1e-15
        @test maximum(abs.(ka .- ks)) <= 0.06 * 3 * maximum(abs.(iv[1:3] .- g[1:3])) + 1e-12
        y(x) = (q = x.regional[x.regional.region .== r, :];
                (q.gdp_nominal .- ca_benchmark(FW_D, FW_MM.opts)[findfirst(==(r), FW_R)]) ./
                q.consumer_price)
        dg = maximum(abs.(y(ac) ./ y(st) .- 1))
        println("stated against accumulated, $r: stock gap $(maximum(abs.(ka .- ks))), \
            investment off the index by $(maximum(abs.(iv[1:3] .- g[1:3]))), absorption gap $dg")
        @test dg <= 1e-3
    end
end

@testset "a forward fit on income over the consumer price" begin
    dy = forward_dyn(FW_MM, _with(FW_DYN0; gdp_side = :income); gdp = FW_GDP)
    f = fw_fit("income", fw_spec(engine = :joint, gdp_concept = :income, dyn = dy), FW_MM, dy)
    fw_accept(f)
    res = run_dynamics(deepcopy(FW_MM), f.dyn)
    @test fw_col(res, FW_A, :gdp) ./ fw_col(res, FW_A, :gdp)[1] ≈ [1.0, 1.02, 1.02^2] rtol = 1e-5
end

@testset "a forward fit on the accumulated stock" begin
    dy = forward_dyn(FW_MM, FW_DYN0; gdp = FW_GDP, capital = :accumulated)
    f = fw_fit("absorption, accumulated",
               fw_spec(engine = :joint, capital = :accumulated, dyn = dy), FW_MM, dy)
    fw_accept(f)
    @test f.dyn.capital_accum
end

@testset "a forward fit on value-added shares" begin
    f = fw_fit("shares", fw_spec(engine = :joint, shares = ["RegionA:g2" => 1.02]))
    fw_accept(f)
    @test length(f.targets.label) == 4
end

@testset "closures = :any: a wage curve and an affine propensity fit, their departures noted" begin
    m, dy = fw_variant(labour = real_wage_curve(), propensity_form = :affine,
                       marginal_saving_rate = 0.5)
    @test fw_msg(() -> fw_spec(mm = m, dyn = dy)) == "forward_calibration: closures = :strict, \
        and this build departs from the forward calibration's closure: " * "the wage does not \
        clear the labour market in RegionA, RegionB, RoW; build with labour = \
        full_employment() and every region behavioural; " * "the propensity is affine in RegionA, \
        RegionB, RoW, so the saving share moves with income; build with propensity_form = \
        :average; or set closures = :any"
    f = fw_fit("closures = :any", fw_spec(mm = m, dyn = dy, closures = :any, engine = :joint),
               m, dy)
    fw_accept(f)
    @test count(startswith("forward_calibration: closures = :any: the build departs from the \
        forward calibration's closure: the wage does not clear"), f.design.notes) == 1
end

@testset "a forward fit that admits a fall: max_fall" begin
    dy = forward_dyn(FW_MM, FW_DYN0; gdp = [FW_A => -0.01])
    f = fw_fit("max_fall = 0.05", fw_spec(engine = :joint, max_fall = 0.05, dyn = dy,
                                          gdp = [FW_A => -0.01]), FW_MM, dy)
    @test f.status === :converged && f.met
    @test 0 < fw_fall(f) <= 0.05 + 1e-12
end

@testset "a forward fit with a carrier's price held" begin
    sp = fw_spec(energy = ["RegionA:g2" => 0.0], engine = :joint, closures = :any)
    f = fw_fit("carrier's price held", sp)
    fw_accept(f)
    res = run_dynamics(deepcopy(FW_MM), f.dyn)
    q = res.sectoral[res.sectoral.sector .== "RegionA:g2", :price]
    @test q ≈ fill(q[1], FW_T) rtol = 1e-5
end

@testset "the sequential engine: $name" for (name, kw) in (("absorption, stated", (;)),)
    fw_sequential(name, kw)
end

@testset "the sequential engine under its block Jacobian: sequential_jacobian = :blocks" begin
    f = fw_fit("sequential, blocks", fw_spec(sequential_jacobian = :blocks))
    fw_accept(f)
    @test f.design.spec.sequential_jacobian === :blocks
    j = FW_JOINT["absorption, stated"]
    println("sequential under :blocks against joint: parameters apart by \
        $(maximum(abs, f.p .- j.p))")
end

show(stdout, FW_COST; allrows = true, summary = false, eltypes = false)
println()
