@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# MPSGE names the package reads beyond MPSGE's exports, each pinned on a model of three sectors
"Y makes PY from PL and PK in a nest beside PM, taxed for RA; U makes PU; two auxiliaries."
function mi_model()
    M = MPSGEModel()
    @parameter(M, TX, 0)
    @sectors(M, begin
        Y
        U
    end)
    @commodities(M, begin
        PY
        PU
        PL
        PK
        PM
    end)
    @consumer(M, RA)
    @auxiliary(M, A, start = 1.0)
    @auxiliary(M, B[i = [:a, :b]], start = 0.5)
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:t => (missing, 0),
                                                          :s => (missing, 0.5), :va => (:s, 1.0))
    nps = Any[MPSGE.PreNetput(PY, 90, "t", [Tax(RA, TX)], 1, MPSGE.Output, Any[]),
              MPSGE.PreNetput(PL, 40, "va", Tax[], 1, MPSGE.Input, Any[]),
              MPSGE.PreNetput(PK, 30, "va", [Tax(RA, TX)], 1, MPSGE.Input, Any[]),
              MPSGE.PreNetput(PM, 20, "s", Tax[], 1, MPSGE.Input, Any[])]
    add_nested!(M, Y, nests, nps)
    @production(M, U, [t = 0, s = 1], begin
        @output(PU, 110, t)
        @input(PY, 90, s)
        @input(PL, 20, s)
    end)
    @demand(M, RA, begin
        @final_demand(PU, 110)
        @endowment(PL, 60)
        @endowment(PK, 30)
        @endowment(PM, 20)
    end)
    @aux_constraint(M, A, A - 1)
    for i in (:a, :b)
        @aux_constraint(M, B[i], B[i] - 0.5)
    end
    set_value!(TX, 0.1)
    return M
end

"The legs of sector `S` in commodity `c`."
mi_legs(S, c) = MPSGE.netputs(S, c)

# each name MPSGE does not export, and where the package or its tests read it
const MI_NAMES = [
    :PreNetput => "model.jl, the nest tables of every activity",
    :GeneratedNest => "model.jl, add_nested!", :ScalarProduction => "model.jl, add_nested!",
    :create_nodes => "model.jl, add_nested!",
    :netputs => "report.jl, dyn_record.jl, dyn_setup.jl, build_agents.jl, ets_allocation.jl \
        and ets_segments.jl, the legs of an activity in a commodity",
    :production_sectors => "model.jl, _cost_starts!", :Node => "model.jl, _cost_starts!",
    :Netput => "model.jl, _cost_starts!", :base_quantity => "dyn_record.jl and test/smoke.jl",
    :netput_sign => "model.jl, _nest_exprs",
    :tax => "dyn_record.jl, _leg_factor", :reference_price => "dyn_record.jl, _leg_factor",
    :parent_name_chain => "report.jl and dyn_setup.jl, the legs under a block nest",
    :object_dict => "src throughout, the declared names of a build",
    :subvariables => "dynamics.jl, _lift_ets!", :extract_scalars => "dyn_record.jl, _rate_vars",
    :constraint => "dyn_record.jl, _record_bounds!",
    :MPSGEScalarVariable => "household.jl, _startval",
    :consumer_income => "household.jl, the benchmark saving check",
    :endowments => "household.jl, _endowment_value",
    :tax_agent => "test/setup.jl, fiscal.jl and carbon.jl",
    :find_nodes => "test/armington.jl and calibration.jl",
    :children => "model.jl, test/calibration.jl and carbon.jl", :parent => "test/carbon.jl",
    :tax_revenue => "test/armington.jl"]

@testset "MPSGE.$n exists, read in $w" for (n, w) in MI_NAMES
    @test isdefined(MPSGE, n)
    @test !Base.isexported(MPSGE, n)
end

@testset "MPSGE.PreNetput: the seven positional fields the build constructs and copies" begin
    @test fieldnames(MPSGE.PreNetput) == (:commodity, :quantity, :nest, :taxes, :reference_price,
                                         :netput_type, :index_vars)
    # a leg moved under another nest keeps every other field
    M = MPSGEModel()
    @commodity(M, PX)
    np = MPSGE.PreNetput(PX, 2.0, "s", Tax[], 1, MPSGE.Input, Any[])
    nps = Any[np]
    nests = Dict{Symbol,Tuple{Union{Missing,Symbol},Any}}(:s => (missing, 0.5))
    _top_resource!(nests, nps, (c = PX, q = 1.0, taxes = Tax[], refp = 1, esub = 0.3))
    @test nps[1].nest == "rest" && nps[1].commodity === PX && nps[1].quantity == 2.0
    @test nps[1].netput_type === MPSGE.Input && isequal(nests[:s], (missing, 0.3))
end

@testset "MPSGE nest building: GeneratedNest, ScalarProduction, create_nodes, add_production!" begin
    M = mi_model()
    P = MPSGE.production(M[:Y])
    @test P isa MPSGE.ScalarProduction
    @test fieldnames(MPSGE.GeneratedNest) == (:nest, :parent)
    # the nest table's tree: va under s, the output under t
    (pl,), (pm,) = mi_legs(M[:Y], M[:PL]), mi_legs(M[:Y], M[:PM])
    @test MPSGE.parent_name_chain(pl) == [:va, :s]
    @test MPSGE.parent_name_chain(pm) == [:s]
    @test MPSGE.elasticity(P.input) == 0.5
    @test M[:Y] in MPSGE.production_sectors(M) && M[:U] in MPSGE.production_sectors(M)
end

@testset "MPSGE netputs: legs by commodity, typed Input or Output, with taxes and prices" begin
    M = mi_model()
    (py,) = mi_legs(M[:Y], M[:PY])
    @test py isa MPSGE.Output && py isa MPSGE.Netput
    @test all(N -> N isa MPSGE.Input, mi_legs(M[:Y], M[:PL]))
    @test isempty(mi_legs(M[:Y], M[:PU]))
    @test MPSGE.netputs(MPSGE.production(M[:Y])) isa AbstractDict
    @test Set(MPSGE.name.(keys(MPSGE.netputs(MPSGE.production(M[:Y]))))) ==
          Set([:PY, :PL, :PK, :PM])
    @test Set(MPSGE.name.(MPSGE.commodities(M[:Y]))) == Set([:PY, :PL, :PK, :PM])
    (t,) = MPSGE.taxes(py)
    @test MPSGE.tax_agent(t) === M[:RA] && MPSGE.tax(t) === M[:TX]
    @test MPSGE.reference_price(py) == 1 && MPSGE.base_quantity(py) == 90
    # what the activity pays per unit of its legs: one plus their taxes, over the reference price
    set_silent(M)
    solve!(M)
    @test _leg_factor(M[:Y], M[:PK]) ≈ 1.1 rtol = 1e-14
    @test _leg_factor(M[:Y], M[:PL]) == 1
end

@testset "MPSGE production trees: Node fields the start values are set on" begin
    M = mi_model()
    P = MPSGE.production(M[:Y])
    @test P.input isa MPSGE.Node && P.output isa MPSGE.Node
    for f in (:children, :quantity_virtual, :cost_function_virtual)
        @test hasfield(MPSGE.Node, f)
    end
    _cost_starts!(M)
    for N in (P.input, only(c for c in P.input.children if c isa MPSGE.Node))
        e = MPSGE.unit_cost_function(N; depth = 1)
        @test start_value(N.cost_function_virtual) ≈ value(start_value, e) rtol = 1e-14
    end
    @test MPSGE.unit_cost_function(M[:Y], :va) isa JuMP.AbstractJuMPScalar
    @test haskey(MPSGE.find_nodes(P; search = :input), :va)
    @test length(MPSGE.children(MPSGE.find_nodes(P)[:va][1])) == 2
    @test MPSGE.name(MPSGE.parent(only(mi_legs(M[:Y], M[:PL])))[1]) === :va
end

@testset "MPSGE model objects: object_dict, auxiliaries and their constraints" begin
    M = mi_model()
    od = MPSGE.object_dict(M)
    @test od isa AbstractDict{Symbol} && all(haskey(od, k) for k in (:Y, :PY, :RA, :TX, :A, :B))
    @test M[:A] isa MPSGE.ScalarAuxiliary && !(M[:B] isa MPSGE.ScalarAuxiliary)
    @test M[:TX] isa MPSGE.ScalarParameter && M[:Y] isa MPSGE.MPSGEScalarVariable
    @test length(MPSGE.subvariables(M[:B])) == 2 && length(MPSGE.extract_scalars(M[:B])) == 2
    @test MPSGE.extract_scalars(M[:A]) == [M[:A]]
    @test MPSGE.get_variable(M[:A]) isa JuMP.VariableRef
    @test _startval(M[:TX]) == 0.1
    set_silent(M)
    solve!(M)
    @test value(MPSGE.constraint(M[:A])) ≈ 0 atol = 1e-9
    @test value(M[:A]) ≈ 1 atol = 1e-9
end

@testset "MPSGE consumers: endowments by commodity, income" begin
    M = mi_model()
    es = MPSGE.endowments(MPSGE.demand(M[:RA]))
    @test es isa AbstractDict
    e = only(es[M[:PL]])
    @test hasfield(typeof(e), :commodity) && hasfield(typeof(e), :quantity)
    @test e.commodity === M[:PL] && e.quantity == 60
    set_silent(M)
    solve!(M)
    # income: the endowments at the solved prices and the tax the consumer collects
    inc = MPSGE.consumer_income(M[:RA])
    @test inc ≈ value(M[:RA]) rtol = 1e-8
    @test _endowment_value(M[:RA]) ≈ inc + value(MPSGE.tax_revenue(M[:Y], M[:RA])) rtol = 1e-8
end

@testset "Base.hash on MPSGE.ScalarCommodity: by name, so every build orders its sums alike" begin
    m = which(hash, Tuple{MPSGE.ScalarCommodity,UInt})
    @test endswith(string(m.file), joinpath("src", "model.jl"))
    # MPSGE keys its productions' and consumers' tables by commodity
    @test fieldtype(MPSGE.ScalarProduction, :netputs) <: Dict
    @test keytype(fieldtype(MPSGE.MPSGEModel, :endowments)) === MPSGE.ScalarCommodity
    a, b = mi_model(), mi_model()
    @test hash(a[:PL]) == hash(b[:PL]) && a[:PL] != b[:PL]
    # MPSGE's own hash reads the model's address, so two builds would order those tables apart
    own(c) = invoke(hash, Tuple{Any,UInt}, c, zero(UInt))
    @test own(a[:PL]) != own(b[:PL])
    key(M) = MPSGE.name.(collect(keys(MPSGE.netputs(MPSGE.production(M[:Y])))))
    @test key(a) == key(b)
    @test MPSGE.name.(collect(keys(MPSGE.endowments(MPSGE.demand(a[:RA]))))) ==
          MPSGE.name.(collect(keys(MPSGE.endowments(MPSGE.demand(b[:RA])))))
end

@testset "Project.toml holds MPSGE at the version these tests pin" begin
    toml = read(joinpath(ROOT, "Project.toml"), String)
    @test occursin(r"\nMPSGE = \"=0\.7\.2\"\n", toml)
    @test pkgversion(MPSGE) == v"0.7.2"
end
