@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# a natural resource in RegionA's g2 and in g3 of every region, on example_small
const RS_D = load_data(datadir("example_small"))
const RS_J = "RegionA:g2"
const RS_G3 = [s for s in RS_D.sectors if endswith(s, ":g3")]
const RS_KW = (resource_share = Dict(RS_J => 0.3, "g3" => 0.2), resource_esub = 0.6)
rs_opts(; kw...) = ModelOptions(; RS_KW..., kw...)

"The refusal message of f, or nothing."
rs_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"Column c of sector s in run res, one row per period."
rs_col(res, s, c) = res.sectoral[res.sectoral.sector .== s, c]
"Column c of region r in run res, one row per period."
rs_reg(res, r, c) = res.regional[res.regional.region .== r, c]
rs_run(mm, dy) = (reset_model!(mm); run_dynamics(mm, dy))
rs_j(s) = findfirst(==(s), RS_D.sectors)

@testset "the rent splits off capital payments, by share or value" begin
    rs = resource_split(RS_D, rs_opts())
    @test RS_D.sectors[rs.js] == sort([RS_J; RS_G3]; by = rs_j)
    k = RS_D.kd0
    @test rs.rent[rs_j(RS_J)] == 0.3 * k[rs_j(RS_J)]
    @test all(rs.rent[rs_j(s)] == 0.2 * k[rs_j(s)] for s in RS_G3)
    @test rs.kc == k .- rs.rent && capital_cells(RS_D, rs_opts()) == rs.kc
    @test capital_cells(RS_D, ModelOptions()) === RS_D.kd0
    @test resource_split(RS_D, ModelOptions()) === nothing
    @test count(!iszero, rs.rent) == 1 + length(RS_G3) && rs.esub[rs.js] == fill(0.6, 4)
    j = rs_j(RS_J)
    @test rs.theta[j] == rs.rent[j] / (RS_D.x0[j] * (1 - RS_D.ty0[j]))
    v = resource_split(RS_D, ModelOptions(resource_share = Dict(RS_J => 0.3 * k[j]),
                                          resource_rent = :value, resource_esub = 0.6))
    @test v.rent[j] == 0.3 * k[j] && count(!iszero, v.rent) == 1
end

@testset "the benchmark replicates under every production form: resource_nest = :$nest" for
        nest in (:top, :value_added)
    rs = resource_split(RS_D, rs_opts())
    for prod in (:leontief_adapted, :klems, :ces, :leontief, :linear)
        dy = dynoff(n_periods = 2, sector_accounts = true)
        a = rs_run(build(RS_D, rs_opts(production = prod, resource_nest = nest)), dy)
        b = rs_run(build(RS_D, ModelOptions(production = prod)), dy)
        @test a.sectoral.output ≈ b.sectoral.output rtol = 1e-9
        @test a.sectoral.price ≈ b.sectoral.price rtol = 1e-9
        for c in (:value_added_nominal, :gross_output)
            @test a.sectoral[!, c] ≈ b.sectoral[!, c] rtol = 1e-9
        end
        @test a.regional.gdp ≈ b.regional.gdp rtol = 1e-9
        for s in [RS_J; RS_G3]
            @test rs_col(a, s, :resource_price) ≈ [1, 1] rtol = 1e-9
            @test rs_col(a, s, :resource_supply) == fill(rs.rent[rs_j(s)], 2)
            @test rs_col(a, s, :resource_rent) ≈ fill(rs.rent[rs_j(s)], 2) rtol = 1e-9
        end
        @test all(iszero, rs_col(a, "RegionB:g2", :resource_rent))
        @test !any(in(names(b.sectoral)), String.(RESOURCE_COLUMNS))
    end
end

"A sector's log endowment over output, and its log output price over its resource's price."
function rs_nest(res, s)
    q, y = rs_col(res, s, :resource_supply), rs_col(res, s, :output)
    p, pr = rs_col(res, s, :price), rs_col(res, s, :resource_price)
    return (log(q[2] / q[1]) - log(y[2] / y[1]), log(p[2] / p[1]) - log(pr[2] / pr[1]))
end

@testset "the resource against the rest of the inputs at the nest's elasticity: $prod" for
        (prod, es) in ((:leontief_adapted, 0.6), (:klems, Dict(RS_J => 1.5, "g3" => 0.6)))
    mm = build(RS_D, rs_opts(production = prod, resource_esub = es))
    res = rs_run(mm, dynoff(n_periods = 2, resource_supply = (s, t) -> t == 2 ? 1.2 : 1.0))
    for s in [RS_J; RS_G3]
        sg = es isa Real ? es : s == RS_J ? 1.5 : 0.6
        @test value(mm.m[:SIGMA_RES][s]) == sg
        lhs, rhs = rs_nest(res, s)
        @test abs(lhs) > 1e-3
        @test lhs ≈ sg * rhs rtol = 1e-6
    end
end

@testset "the nest's elasticity set and scaled on a build, as draws do" begin
    mm = build(RS_D, rs_opts(resource_esub = Dict(RS_J => 0.6, "g3" => 0.4)))
    sg(s) = value(mm.m[:SIGMA_RES][s])
    scale_elasticity!(mm, :SIGMA_RES, 2.0)
    @test sg(RS_J) == 1.2 && all(sg(s) == 0.8 for s in RS_G3)
    set_elasticity!(mm, :SIGMA_RES, 0.3)
    @test sg(RS_J) == 0.3 && all(sg(s) == 0.3 for s in RS_G3)
    v = [s == RS_J ? 0.9 : s in RS_G3 ? 0.1 : 0.0 for s in RS_D.sectors]
    set_elasticity!(mm, :SIGMA_RES, v)
    @test sg(RS_J) == 0.9 && all(sg(s) == 0.1 for s in RS_G3)
    # a run on the set values: reset_model! would restore the build's
    res = run_dynamics(mm, dynoff(n_periods = 2, resource_supply = (s, t) -> t == 2 ? 1.2 : 1.0))
    lhs, rhs = rs_nest(res, RS_J)
    @test lhs ≈ 0.9 * rhs rtol = 1e-6
    m(f) = rs_msg(() -> f())
    @test m(() -> set_elasticity!(mm, :SIGMA_RES, ones(length(RS_D.sectors)))) == "SIGMA_RES \
        is set on RegionA:g0, RegionA:g1, RegionA:g4, which have no natural resource; give \
        them zero"
    @test m(() -> set_elasticity!(mm, :SIGMA_RES, -1.0)) == "SIGMA_RES gives RegionA:g2 -1.0; \
        give a finite elasticity of zero or more"
    plain = build(RS_D, ModelOptions())
    @test m(() -> scale_elasticity!(plain, :SIGMA_RES, 2.0)) == "SIGMA_RES sets a natural \
        resource's nest, and this build has none; build with resource_share"
end

@testset "a supply elasticity converts by the rent's cost share" begin
    o = rs_opts(resource_esub = 0.5, resource_elasticity = :supply)
    rs = resource_split(RS_D, o)
    th = rs.theta
    @test all(rs.esub[j] ≈ 0.5 * th[j] / (1 - th[j]) for j in rs.js)
    mm = build(RS_D, o)
    @test all(value(mm.m[:SIGMA_RES][RS_D.sectors[j]]) == rs.esub[j] for j in rs.js)
    # the endowment held, a demand shift moves output along the supply curve
    res = rs_run(mm, dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? 0.02 : 0.0))
    j = rs_j(RS_J)
    sg, t = rs.esub[j], th[j]
    y, p, pr = (rs_col(res, RS_J, c) for c in (:output, :price, :resource_price))
    P, R = p[2] / p[1], pr[2] / pr[1]
    # the rest's unit cost, from the nest's cost function
    c = ((P^(1 - sg) - t * R^(1 - sg)) / (1 - t))^(1 / (1 - sg))
    @test abs(log(y[2] / y[1])) > 1e-4
    @test log(y[2] / y[1]) / log(P / c) ≈ 0.5 rtol = 2e-2
end

"The unit cost of nest n of sector s: at the solution, or at the benchmark's starting point."
function rs_uc(mm, s, n; start = false)
    ex = MPSGE.unit_cost_function(mm.m[:Y][s], n)
    start || return JuMP.value(ex)
    return JuMP.value(v -> JuMP.is_parameter(v) ? JuMP.parameter_value(v) : JuMP.start_value(v),
                      ex)
end

"Sector s's supply elasticity at the benchmark, its endowment and other inputs' prices held."
function rs_pe_eta(mm, s; h = 1e-5)
    Y, pv = mm.m[:Y][s], MPSGE.get_variable(mm.m[:PRES][s])
    uc, dr = MPSGE.unit_cost_function(Y), MPSGE.compensated_demand(Y, mm.m[:PRES][s])
    at(pr) = v -> v == pv ? pr : JuMP.is_parameter(v) ? JuMP.parameter_value(v) :
                  JuMP.start_value(v)
    # the resource price that covers output price P, then output on the fixed endowment
    function lny(P)
        pr = 1.0
        for _ in 1:50
            g = JuMP.value(at(pr), uc) - P
            abs(g) < 1e-15 && break
            pr -= g / ((JuMP.value(at(pr + 1e-7), uc) - JuMP.value(at(pr - 1e-7), uc)) / 2e-7)
        end
        return -log(abs(JuMP.value(at(pr), dr)))
    end
    return (lny(1 + h) - lny(1 - h)) / (log1p(h) - log1p(-h))
end

# the value-added nest and the nests above it, each with its parent's elasticity parameter
const RS_CHAIN = Dict(:leontief_adapted => [(:va, :rva, nothing)],
                      :klems => [(:kl, :rva, nothing), (:rva, :kle, :SIGMA_KLE),
                                 (:kle, :klem, :SIGMA_KLEM)])
const RS_KLEMS = (klems_nesting = :nested, sigma_kle = 0.5, sigma_klem = 0.3)
rs_va(prod; kw...) = rs_opts(; production = prod, resource_nest = :value_added,
                             (prod === :klems ? RS_KLEMS : (;))..., kw...)

@testset "in value added: the resource against capital and labour at its elasticity: $prod" for
        prod in (:leontief_adapted, :klems)
    mm = build(RS_D, rs_va(prod))
    up = RS_CHAIN[prod][2:end]
    c0 = Dict(n => rs_uc(mm, RS_J, n; start = true) for n in [:rva; [p for (_, p, _) in up]])
    res = rs_run(mm, dynoff(n_periods = 2, resource_supply = (s, t) -> t == 2 ? 1.2 : 1.0))
    dc(n) = log(rs_uc(mm, RS_J, n) / c0[n])
    q, y, pr = (rs_col(res, RS_J, c) for c in (:resource_supply, :output, :resource_price))
    # down the chain: the resource in its nest, its nest in each one above, to the root
    rhs = 0.6 * (dc(:rva) - log(pr[2])) +
          sum(value(mm.m[sg][RS_J]) * (dc(p) - dc(c)) for (c, p, sg) in up; init = 0.0)
    lhs = log(q[2] / q[1]) - log(y[2] / y[1])
    @test abs(lhs) > 1e-3
    @test lhs ≈ rhs rtol = 1e-6
    @test value(mm.m[:SIGMA_RES][RS_J]) == 0.6
end

@testset "a supply elasticity at a point: resource_nest = :$nest, $prod" for
        nest in (:top, :value_added), prod in (:leontief_adapted, :klems)
    o = rs_opts(; production = prod, resource_nest = nest, resource_esub = 0.5,
                resource_elasticity = :supply, (prod === :klems ? RS_KLEMS : (;))...)
    mm = build(RS_D, o)
    for s in [RS_J; RS_G3]
        @test rs_pe_eta(mm, s) ≈ 0.5 rtol = 1e-6
    end
    sg = value(mm.m[:SIGMA_RES][RS_J])
    # the resource's nest and the nest it is set against, with the nests above to the root
    n0, kid = nest === :top ? (:s, :rest) : (:rva, first(RS_CHAIN[prod])[1])
    up = nest === :top ? [] : RS_CHAIN[prod][2:end]
    w0 = resource_split(RS_D, o).rent[rs_j(RS_J)] /
         JuMP.value(v -> JuMP.is_parameter(v) ? JuMP.parameter_value(v) : JuMP.start_value(v),
                    MPSGE.cost_function(mm.m[:Y][RS_J], n0))
    c0 = Dict(n => rs_uc(mm, RS_J, n; start = true) for n in [n0; kid; [p for (_, p, _) in up]])
    # a small demand shift each way, the endowment held: the nest's quantity over its cost gap
    function side(h)
        res = rs_run(mm, dynoff(n_periods = 2, epsilon = (r, t) -> t == 2 ? h : 0.0))
        dc(n) = log(rs_uc(mm, RS_J, n) / c0[n])
        y = rs_col(res, RS_J, :output)
        qn = log(y[2] / y[1]) +
             sum(value(mm.m[g][RS_J]) * (dc(p) - dc(c)) for (c, p, g) in up; init = 0.0)
        return qn, dc(n0) - dc(kid)
    end
    (a, b), (c, e) = side(2e-3), side(-2e-3)
    @test abs(a - c) > 1e-6
    @test (a - c) / (b - e) ≈ sg * (1 - w0) / w0 rtol = 1e-4
    nest === :top && @test (a - c) / (b - e) ≈ 0.5 rtol = 1e-4
end

@testset "the accounts carry the rent as capital income" begin
    dy = dynoff(n_periods = 3, epsilon = (r, t) -> t >= 2 ? 0.1 : 0.0,
                resource_supply = (s, t) -> t >= 2 ? 1.1 : 1.0, sector_accounts = true,
                gdp_valuation = :factor_cost, report_detail = :extended)
    mm = build(RS_D, rs_opts())
    p = rs_run(mm, dy)
    i = rs_run(mm, _with(dy; gdp_side = :income))
    b = rs_run(build(RS_D, ModelOptions()), _with(dy; resource_supply = (s, t) -> 1.0))
    for t in 1:3, (ri, r) in enumerate(RS_D.regions)
        g = rs_reg(p, r, :gdp_nominal)[t]
        va = p.sectoral[p.sectoral.period .== t, :value_added_nominal]
        @test sum(va[sectors_in(RS_D, ri)]) ≈ g rtol = 1e-10
        @test rs_reg(p, r, :compensation_nominal)[t] +
              rs_reg(p, r, :capital_income_nominal)[t] ≈ g rtol = 1e-10
        @test rs_reg(i, r, :gdp)[t] * rs_reg(i, r, :consumer_price)[t] ≈ g rtol = 1e-10
    end
    for r in RS_D.regions
        k, kb = rs_reg(p, r, :capital_income_nominal), rs_reg(b, r, :capital_income_nominal)
        @test k[1] ≈ kb[1] rtol = 1e-10
        @test abs(k[2] / kb[2] - 1) > 1e-6
    end
end

@testset "capital accumulates on the capital the sectors rent" begin
    dy = dynoff(n_periods = 4, capital_accum = true)
    a = rs_run(build(RS_D, rs_opts()), dy)
    b = rs_run(build(RS_D, ModelOptions()), dy)
    @test a.sectoral.output ≈ b.sectoral.output rtol = 1e-7
    @test a.regional.gdp ≈ b.regional.gdp rtol = 1e-7
    @test rs_col(a, RS_J, :resource_price) ≈ ones(4) rtol = 1e-7
end

@testset "net product at rental deducts capital consumption on capital alone: $side" for
        side in (:income, :production)
    mm = build(RS_D, rs_opts(trade = :mrio, public_agents = :regional))
    rs = resource_split(RS_D, mm.opts)
    J(ri) = sectors_in(RS_D, ri)
    cfc, kc = ([sum(v[J(ri)]) for ri in eachindex(RS_D.regions)] for v in (RS_D.cfc0, rs.kc))
    x = rs_run(mm, dynoff(n_periods = 3, report_detail = :extended, sector_accounts = true,
                          gdp_side = side, capital_consumption = :rental,
                          phik = (s, t) -> t >= 2 ? 1.1 : 1.0,
                          resource_supply = (s, t) -> t >= 2 ? 1.2 : 1.0))
    for (ri, r) in enumerate(RS_D.regions), t in 1:3
        cc = (rs_reg(x, r, :gdp)[t] - rs_reg(x, r, :net_product)[t]) *
             rs_reg(x, r, :consumer_price)[t]
        sf = x.sectoral[x.sectoral.period .== t, :]
        rent = sum(sf.resource_rent[J(ri)])
        @test cc ≈ cfc[ri] / kc[ri] * (rs_reg(x, r, :capital_income_nominal)[t] - rent) rtol = 1e-9
        t == 1 && @test cc ≈ cfc[ri] rtol = 1e-9
        t == 3 && ri == 1 && @test rent > 1.1 * rs.rent[rs_j(RS_J)]
    end
end

@testset "the rental depreciation fund saves on capital income net of the rent" begin
    mm = build(RS_D, rs_opts(trade = :mrio, depreciation_fund = :rental))
    rs = resource_split(RS_D, mm.opts)
    J(ri) = sectors_in(RS_D, ri)
    cfc, kc = ([sum(v[J(ri)]) for ri in eachindex(RS_D.regions)] for v in (RS_D.cfc0, rs.kc))
    res = run_dynamics(mm, dynoff(n_periods = 3))
    @test all(isapprox.(res.sectoral.output, 1.0; atol = 1e-6))
    @test all(isapprox.(res.agg.ev, 0.0; atol = 1e-4 * sum(RS_D.c0_r)))
    @test [_solved_value(mm.hh.dep[ri]) for ri in eachindex(RS_D.regions)] ≈ cfc rtol = 1e-9
    reset_model!(mm)
    sh = run_dynamics(mm, dynoff(n_periods = 2, phil = (s, t) -> t == 2 ? 1.03 : 1.0,
                                 resource_supply = (s, t) -> t == 2 ? 1.2 : 1.0))
    @test isfinite(sh.agg.ev[2]) && sh.agg.ev[2] > 0
    for (ri, r) in enumerate(RS_D.regions)
        k = _kinc(mm, r) - _rent_add(mm, J(ri), 1.0, 0.0)
        @test _solved_value(mm.hh.dep[ri]) ≈ cfc[ri] / kc[ri] * k rtol = 1e-9
        @test abs(k / kc[ri] - 1) > 1e-4
    end
end

@testset "endowment paths: a rate, rates by sector or good, the scale index" begin
    rs = resource_split(RS_D, rs_opts())
    mm = build(RS_D, rs_opts(baseline_scale = true))
    g = resource_growth(0.02)
    @test g isa Function && g(RS_J, 1) == 1 && g(RS_J, 3) == 1.02^2
    gd = resource_growth(Dict(RS_J => 0.03, "g3" => -0.01))
    @test gd(RS_J, 3) == 1.03^2 && gd("RegionB:g3", 2) == 0.99 && gd("RegionB:g1", 4) == 1
    res = rs_run(mm, dynoff(n_periods = 3, resource_supply = gd))
    @test rs_col(res, RS_J, :resource_supply) ≈ rs.rent[rs_j(RS_J)] .* 1.03 .^ (0:2)
    @test rs_col(res, "RoW:g3", :resource_supply) ≈ rs.rent[rs_j("RoW:g3")] .* 0.99 .^ (0:2)
    sc = rs_run(mm, dynoff(n_periods = 3, resource_index = :scale, resource_supply = g,
                           scale = (r, t) -> 1.01^(t - 1)))
    @test rs_col(sc, RS_J, :resource_supply) ≈ rs.rent[rs_j(RS_J)] .* (1.02 * 1.01) .^ (0:2)
end

@testset "check_growth: the endowment on the scale index, or held with its price rising" begin
    o = rs_opts(baseline_scale = true)
    c = check_growth(build(RS_D, o), dynoff(n_periods = 4, resource_index = :scale);
                     n = 1.0, a = 1.02, ratios = false)
    @test c.ok === true && c.balanced && c.balanced_expected
    f = check_growth(build(RS_D, o), dynoff(n_periods = 4); n = 1.0, a = 1.02, ratios = false)
    @test !f.balanced && !f.balanced_expected && f.ok === true && f.laws_verified === true
    @test any(contains("a natural resource's endowment holds its path"), f.notes)
end

@testset "refusals name the fix" begin
    m(o) = rs_msg(() -> build(RS_D, o))
    @test m(ModelOptions(resource_esub = 0.6)) == "resource_esub, resource_rent, \
        resource_elasticity and resource_nest describe a sector's natural resource, and \
        resource_share gives none; give resource_share or drop them"
    @test m(ModelOptions(resource_nest = :value_added)) == m(ModelOptions(resource_esub = 0.6))
    @test m(ModelOptions(resource_share = Dict(RS_J => 0.3))) == "resource_share gives \
        RegionA:g2 a natural resource, and resource_esub gives no elasticity between it and the " *
        "sector's other inputs; give one, as 0.6 for the extractive sectors of Pothen and Hübler \
        (2017), or the output's supply elasticity under resource_elasticity = :supply"
    @test m(rs_opts(resource_share = Dict("Nowhere:g2" => 0.3))) == "resource_share names \
        \"Nowhere:g2\", neither a sector nor a good of this dataset; name a sector as in \
        mm.d.sectors, or a good for its sector in every region"
    @test m(rs_opts(resource_share = Dict(RS_J => 0.3, "g2" => 0.1))) == "resource_share names \
        RegionA:g2 twice, by its label and by its good; name it once"
    g2 = ["g2" => 0.1; [s => 0.3 for s in RS_D.sectors if endswith(s, ":g2")]]
    for ps in (g2, reverse(g2))
        @test m(rs_opts(resource_share = Dict(ps))) == "resource_share names RegionA:g2 twice, \
            by its label and by its good; name it once"
    end
    for ps in (["Nowhere:g2" => 0.3, "Mars" => 0.3], ["Mars" => 0.3, "Nowhere:g2" => 0.3])
        @test m(rs_opts(resource_share = Dict(ps))) == "resource_share names \"Mars\", neither a \
            sector nor a good of this dataset; name a sector as in mm.d.sectors, or a good for its \
            sector in every region"
    end
    @test m(rs_opts(resource_share = Dict(RS_J => 1.0))) == "resource_share gives RegionA:g2 \
        1.0; give the rent's share of its capital payments in (0, 1): at 1 the sector would \
        rent no capital"
    k = RS_D.kd0[rs_j(RS_J)]
    @test m(rs_opts(resource_share = Dict(RS_J => k), resource_rent = :value)) == "resource_share \
        gives RegionA:g2 a rent of $k under resource_rent = :value; give a value above zero and \
        below its capital payments, $k"
    @test m(rs_opts(resource_esub = Dict(RS_J => 0.6))) == "resource_esub gives no elasticity \
        for $(join(RS_G3, ", ")); give one for every sector resource_share names"
    @test m(rs_opts(resource_esub = Dict(RS_J => 0.6, "g3" => 0.6, "RegionB:g1" => 1.0))) ==
          "resource_esub names RegionB:g1, which resource_share gives no resource; drop it there"
    @test m(rs_opts(resource_esub = -1.0)) == "resource_esub gives RegionA:g2 -1.0; give a \
        finite elasticity of zero or more"
    @test m(rs_opts(resource_rent = :money)) == "unknown resource_rent :money; pick from :share, \
        :value"
    @test m(rs_opts(resource_nest = :middle)) == "unknown resource_nest :middle; pick from :top, \
        :value_added"
    mm, plain = build(RS_D, rs_opts()), build(RS_D, ModelOptions())
    r(mm, dy) = rs_msg(() -> rs_run(mm, dy))
    @test r(plain, dynoff(n_periods = 2, resource_index = :scale)) == "resource_index = :scale \
        sets the index of a natural resource's endowment, and this build has none; drop it or \
        build with resource_share"
    @test r(plain, dynoff(n_periods = 2, resource_supply = resource_growth(0.01))) ==
          "resource_supply drives a natural resource's endowment, and this build has none; \
        build with resource_share"
    @test r(mm, dynoff(n_periods = 2, resource_index = :scale)) == "resource_index = :scale \
        rides the endowment on the scale index, which baseline_scale = false does not build; \
        build with baseline_scale = true or set resource_index = :fixed"
    @test r(mm, dynoff(n_periods = 2, resource_supply = resource_growth(Dict("g1" => 0.1)))) ==
          "resource_growth names g1, which carries no natural resource in this build; name a \
        resource sector or its good"
    @test r(mm, dynoff(n_periods = 2, resource_supply = (s, t) -> 1.1)) == "period 1: \
        resource_supply gives RegionA:g2 1.1, and period 1 is the benchmark; give 1 in period 1"
    @test r(mm, dynoff(n_periods = 2, resource_supply = (s, t) -> t == 2 ? 0.0 : 1.0)) ==
          "period 2: resource_supply gives RegionA:g2 0.0; give a positive, finite endowment \
        over its benchmark"
    @test r(mm, dynoff(n_periods = 2, resource_index = :both)) == "unknown resource_index :both; \
        pick from :fixed, :scale"
end
