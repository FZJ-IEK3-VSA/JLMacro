@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const CA_D = load_data(datadir("example_small"))
const CA_S, CA_R = CA_D.sectors, CA_D.regions
const CA_E = sum(CA_D.co2)
const CA_CB = carbon_base(CA_D, ModelOptions(carbon = :ets))
# the two largest emitters of the first two regions; the first gets the free permits
const CA_J = (j = [j for ri in 1:2 for j in sectors_in(CA_D, ri)];
              j[sortperm(CA_CB[j]; rev = true)[1:2]])
const CA_ONE = CA_S[CA_J[1]]
const CA_TOL = 1e-10
# an industry segment over the two emitters, the other over the rest of the first two regions
const CA_IND = CA_S[CA_J]
const CA_OTH = [s for ri in 1:2 for s in CA_S[sectors_in(CA_D, ri)] if !(s in CA_IND)]
const CA_SEGS = [EtsSegment("industry"; sectors = CA_IND), EtsSegment("other"; sectors = CA_OTH)]
const CA_SEGB = Dict("industry" => sum(CA_CB[indexin(CA_IND, CA_S)]),
                     "other" => sum(CA_CB[indexin(CA_OTH, CA_S)]))

# the notices of a fuel-levy build on the small table
const CA_FUELN = (
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg",
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$")

"A build of the small table under `kw`, a fuel levy's notices asserted."
ca_build(; kw...) = test_warns(() -> build(CA_D, ModelOptions(; kw...)),
                               (get(kw, :carbon_levy, :output) === :fuel ? CA_FUELN : ())...;
                               allow = AUTO_EMISSIONS)

"Allocation `al` on a cap cleared by `clr`, with options `kw`."
ca_opts(al, clr; kw...) = (carbon = :ets, ets_clearing = clr, ets_allocation = al, kw...)

"Shares `x` free to CA_ONE from period 2, as ets_free reads them."
ca_free(x = 0.5) = (s, t) -> s == CA_ONE && t >= 2 ? x : 0.0

"The run's drivers: a cap at 0.95 of benchmark CO2, `T` periods; the secant at CA_TOL."
ca_dyn(clr; T = 3, kw...) = dynoff(; n_periods = T, sector_accounts = true,
                                   ets_cap = t -> 0.95 * CA_E,
                                   (clr === :secant ? (ets_rtol = CA_TOL,) : (;))..., kw...)

"The run of a fresh build under `o` and `dy`, with its context after the last period."
function ca_run(o, dy)
    mm = ca_build(; o...)
    dc = _start_run(mm, dy)
    foreach(t -> @test(_period!(dc, t)), 1:dy.n_periods)
    return (; mm, dc, r = (agg = dc.agg, regional = dc.reg, sectoral = dc.sect))
end

"The refusal or stop message of f, or the empty string."
ca_msg(f) = try
    f(); ""
catch e
    e isa Refusal || e isa RunStop || rethrow()
    e.msg
end

"Largest gap between two runs' frame f over the columns of b, each on its largest value."
function ca_gap(a, b, f)
    x, y = getfield(a, f), getfield(b, f)
    cs = [c for c in names(y) if eltype(y[!, c]) <: Float64]
    return maximum(maximum(abs.(x[!, c] .- y[!, c])) / max(maximum(abs.(y[!, c])), 1.0)
                   for c in cs)
end

"Sector s's row of frame df at period t."
ca_at(df, s, t) = df[(df.period .== t) .& (df.sector .== s), :][1, :]

@testset "free allocation is refused where it cannot be given" begin
    m(; kw...) = ca_msg(() -> ca_build(; kw...))
    @test m(carbon = :tax, ets_allocation = :grandfathered) == "ets_allocation = :grandfathered \
        gives permits free, and carbon = :tax builds no permits; set carbon = :ets"
    @test m(ets_allocation = :output_based) == "ets_allocation = :output_based gives permits \
        free, and carbon = :none builds no permits; set carbon = :ets"
    @test m(ets_allocation = :refunded) == "ets_allocation = :refunded gives permits free, and \
        carbon = :none builds no permits; set carbon = :ets"
    @test m(carbon = :ets, ets_allocation = :free) == "unknown ets_allocation :free; pick from \
        :auctioned, :grandfathered, :output_based, :emissions_based, :refunded"
    @test m(ets_allocation = :emissions_based) == "ets_allocation = :emissions_based gives \
        permits free, and carbon = :none builds no permits; set carbon = :ets"
    rn(o, dy) = ca_msg(() -> run_dynamics(ca_build(; o...), dy))
    auc = (carbon = :ets,)
    gf = ca_opts(:grandfathered, :auxiliary)
    @test rn(auc, ca_dyn(:auxiliary; ets_free = ca_free())) == "ets_free gives permits free, \
        and this build auctions them; build with carbon = :ets and ets_allocation = \
        :grandfathered, :output_based, :emissions_based or :refunded"
    @test rn(gf, dynoff(n_periods = 2, ets_free = ca_free())) == "ets_free gives free permits \
        under a cap, and no ets_cap drives one; drive it"
    @test rn(gf, ca_dyn(:auxiliary; ets_free = ca_free(-0.1))) == "period 2: ets_free gives \
        $CA_ONE the share -0.1; give a finite share at or above zero, 0 for none"
    @test startswith(rn(gf, ca_dyn(:auxiliary; ets_free = ca_free(NaN))),
                     "period 2: ets_free gives $CA_ONE the share NaN")
    # period one is the benchmark, before any cap
    @test rn(gf, ca_dyn(:auxiliary; ets_free = (s, t) -> s == CA_ONE ? 0.5 : 0.0)) == "period \
        1: ets_free gives $CA_ONE the share 0.5, and period 1 is the benchmark, solved before \
        ets_cap or ets_segment_cap binds, so it has no permits to give; give 0 in period 1"
    eb = ca_opts(:emissions_based, :auxiliary)
    @test rn(eb, ca_dyn(:auxiliary; ets_free = ca_free(1.5))) == "period 2: ets_free gives \
        $CA_ONE the share 1.5, and ets_allocation = :emissions_based frees that share of its \
        own emissions, so above one it would pay the sector to emit; give at most 1"
    rf = ca_opts(:refunded, :auxiliary)
    @test rn(rf, ca_dyn(:auxiliary; ets_free = ca_free(1.5))) == "period 2: ets_free gives \
        $CA_ONE the share 1.5, and ets_allocation = :refunded refunds that share of its own \
        permit bill on its output, so above one the refund would exceed the bill; give at most 1"
    p1 = rn(rf, ca_dyn(:auxiliary; ets_free = (s, t) -> s == CA_ONE ? 0.5 : 0.0))
    @test startswith(p1, "period 1: ets_free gives $CA_ONE the share 0.5, and period 1 is the")
    # the net booking books a free value, which an auctioned build has none of
    @test rn(auc, ca_dyn(:auxiliary; free_booking = :net)) == "free_booking = :net books the \
        value of permits given free, and this build gives none free; drop it or build with \
        carbon = :ets and an ets_allocation that gives them"
    @test ca_msg(() -> run_dynamics(ca_build(; gf...), ca_dyn(:auxiliary; free_booking = :x))) ==
        "unknown free_booking :x; pick from :gross, :net"
    c = round(0.95 * CA_E; sigdigits = 4)
    big = Dict(s => 0.99 for s in CA_S)
    @test rn(gf, ca_dyn(:auxiliary; ets_free = (s, t) -> t >= 2 ? big[s] : 0.0)) == "period \
        2: ets_free gives $(round(0.99 * sum(CA_CB); sigdigits = 4)) kg free under the cap of \
        $c; lower the shares or raise the cap"
    # a household holds no free permits
    hh = ca_opts(:grandfathered, :secant; carbon_hh = true, household_emissions = :fuel)
    hm = ca_msg(() -> run_dynamics(test_warns(() -> build(CA_D, ModelOptions(; hh...)),
        r"^household_emissions = :fuel: fuel is under half"), ca_dyn(:secant;
        ets_free = (s, t) -> s == CA_R[1] && t >= 2 ? 0.1 : 0.0)))
    @test hm == "ets_free gives the household of $(CA_R[1]) free permits, and a household holds \
        none: permits go free to producers, and a household's own levy would only return to it \
        as a lump sum; give $(CA_R[1]) 0"
    # a sector no segment covers, under segments
    sg = ca_opts(:grandfathered, :auxiliary; ets_segments = CA_SEGS)
    row = CA_S[[j for j in sectors_in(CA_D, 3) if CA_CB[j] > 0][1]]
    @test rn(sg, dynoff(n_periods = 2, ets_segment_cap = (n, t) -> CA_SEGB[n],
                        ets_free = (s, t) -> s == row && t >= 2 ? 0.1 : 0.0)) ==
        "ets_free gives $row free permits, and no segment of ets_segments covers it; give it 0 \
        or add it to a segment"
    # a segment's grandfathered quantity above its own cap
    @test rn(sg, dynoff(n_periods = 2, ets_segment_cap = (n, t) -> 0.5 * CA_SEGB[n],
                        ets_free = (s, t) -> s in CA_IND && t >= 2 ? 0.6 : 0.0)) ==
        "period 2: ets_free gives $(round(0.6 * CA_SEGB["industry"]; sigdigits = 4)) kg free \
        under the cap of segment industry of $(round(0.5 * CA_SEGB["industry"]; sigdigits = 4)); \
        lower the shares or raise the cap"
    # a sector with no emissions under the cap's base
    z = findfirst(iszero, CA_CB)
    z === nothing || @test rn(gf, ca_dyn(:auxiliary;
                                         ets_free = (s, t) -> s == CA_S[z] && t >= 2 ? 0.1 :
                                         0.0)) == "ets_free gives $(CA_S[z]) free permits, \
        and $(CA_S[z]) has no emissions under the cap's base; give it 0"
end

@testset "a zero path is the auctioned run: $al, $clr" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded),
        clr in (:auxiliary, :secant)
    a = ca_run((carbon = :ets, ets_clearing = clr), ca_dyn(clr))
    b = ca_run(ca_opts(al, clr), ca_dyn(clr; ets_free = (s, t) -> 0.0))
    for f in (:agg, :regional, :sectoral)
        @test ca_gap(b.r, a.r, f) <= 1e-10
    end
    @test all(iszero, b.r.sectoral.free_permits) && all(iszero, b.r.sectoral.free_value)
    @test names(b.r.sectoral) == [names(a.r.sectoral); String.(collect(FREE_COLUMNS))]
end

const CA_RUNS = Dict((al, clr) => ca_run(al === :auctioned ? (carbon = :ets, ets_clearing = clr) :
                                         ca_opts(al, clr), ca_dyn(clr; (al === :auctioned ?
                                         (;) : (ets_free = ca_free(),))...))
                     for al in (:auctioned, :grandfathered, :output_based, :emissions_based,
                                :refunded), clr in (:auxiliary, :secant))

@testset "grandfathered: the levy in full at the margin, the recipient's revenue net of it" begin
    for clr in (:auxiliary, :secant)
        (; dc) = CA_RUNS[(:grandfathered, clr)]
        j, n = CA_J[1], length(CA_S)
        p = dc.freepr(j)
        @test p > 0
        # every emitter's levy per kg on its output base is the permit price, free or not
        co = dc.prodrates()[3]
        for k in 1:n
            CA_CB[k] > 0 && @test co[k] ≈ p * dc.cbout[k] rtol = 1e-14
        end
        @test dc.freekg(j) == 0.5 * CA_CB[j]
        @test dc.carbtax(1:n) - dc.carbrev(1:n) ≈ p * 0.5 * CA_CB[j] rtol = 1e-12
        @test dc.freeval(1:n) == dc.freev(j) && dc.carbsub(1:n) == 0
        f = ca_at(dc.sect, CA_ONE, 3)
        @test f.permit_price == p && f.free_permits == 0.5 * CA_CB[j]
        @test f.free_value ≈ p * f.free_permits rtol = 1e-15
    end
    # the price moves by the transfer's income effect alone: measured 3.3e-4 against 2.1e-3
    pr(al) = (x = CA_RUNS[(al, :auxiliary)]; value(x.mm.m[:ETSP]) / x.dc.etsnrm)
    pa, pg, po = pr.((:auctioned, :grandfathered, :output_based))
    println("permit price at period 3: auctioned $pa, grandfathered $pg, output-based $po")
    @test abs(pg / pa - 1) < 1e-3 && abs(pg / pa - 1) < (po / pa - 1) / 2
end

@testset "output-based: a subsidy of price times rate times output, the price and output up" begin
    for clr in (:auxiliary, :secant)
        (; dc) = CA_RUNS[(:output_based, clr)]
        j, n = CA_J[1], length(CA_S)
        p = dc.freepr(j)
        @test dc.carbsub(1:n) ≈ p * 0.5 * CA_CB[j] * dc.osc(j) rtol = 1e-10
        @test dc.carbtax(1:n) - dc.carbrev(1:n) ≈ dc.carbsub(1:n) rtol = 1e-12
        # the specific levy net of the subsidy, per unit of the levy's base, at factor cost
        @test dc.prodrates()[3][j] ≈ p * dc.cbout[j] - p * 0.5 * CA_CB[j] rtol = 1e-12
        f = ca_at(dc.sect, CA_ONE, 3)
        @test f.free_value ≈ f.permit_price * 0.5 * CA_CB[j] * f.output rtol = 1e-10
        a = CA_RUNS[(:auctioned, clr)]
        @test f.output > ca_at(a.dc.sect, CA_ONE, 3).output
        pa = clr === :auxiliary ? value(a.mm.m[:ETSP]) / a.dc.etsnrm : a.dc.etsp[]
        @test p > pa
    end
end

@testset "output-based permits above the cap at the period's output stop the run" begin
    (; dc, mm) = CA_RUNS[(:output_based, :auxiliary)]
    x = mm.m[:FREE][CA_ONE]
    v = value(x)
    set_value!(x, 1e3)
    m = ca_msg(() -> _free_over(dc, (; t = 3)))
    set_value!(x, v)
    @test occursin(Regex("^period 3: the output-based free permits come to \\S+ kg at the " *
                         "period's output, above the cap of \\S+; lower the ets_free shares " *
                         "or raise the cap\$"), m)
end

@testset "a sector given all its permits on output pays no levy on its base" begin
    r = ca_run(ca_opts(:output_based, :auxiliary), ca_dyn(:auxiliary; ets_free = ca_free(1.0)))
    (; dc) = r
    j = CA_J[1]
    @test dc.carbtax([j]) > 0
    @test abs(dc.carbtax([j]) - dc.carbsub([j])) <= 1e-10 * dc.carbtax([j])
    @test dc.prodrates()[3][j] ≈ 0 atol = 1e-12 * dc.freepr(j) * CA_CB[j]
end

@testset "emissions-based: the price less the share on the sector's own emissions, all capped" begin
    for clr in (:auxiliary, :secant)
        (; dc) = CA_RUNS[(:emissions_based, clr)]
        j, n = CA_J[1], length(CA_S)
        p = dc.freepr(j)
        @test p > 0
        # the free sector's levy per kg is half the price; every other emitter's the price
        co = dc.prodrates()[3]
        @test co[j] ≈ 0.5 * p * dc.cbout[j] rtol = 1e-12
        for k in 1:n
            k != j && CA_CB[k] > 0 && @test co[k] ≈ p * dc.cbout[k] rtol = 1e-14
        end
        kg = dc.freekg(j)
        @test kg ≈ 0.5 * (dc.cbout[j] * dc.eosc(j) + dc.fuelvq[j]) rtol = 1e-14
        @test dc.carbsub(1:n) ≈ 0.5 * dc.carbtax([j]) rtol = 1e-14
        @test dc.carbtax(1:n) - dc.carbrev(1:n) ≈ dc.carbsub(1:n) rtol = 1e-12
        @test dc.freeval(1:n) == 0
        f = ca_at(dc.sect, CA_ONE, 3)
        @test f.permit_price == p && f.free_permits == kg
        @test f.free_value ≈ p * kg rtol = 1e-12
        # the sector emits more than when it pays in full, so the price rises to hold the cap
        a = CA_RUNS[(:auctioned, clr)]
        @test f.co2 > ca_at(a.dc.sect, CA_ONE, 3).co2
        @test p > (clr === :auxiliary ? value(a.mm.m[:ETSP]) / a.dc.etsnrm : a.dc.etsp[])
        @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
    end
end

@testset "a sector given all its own emissions free pays no levy, its emissions under the cap" begin
    for clr in (:auxiliary, :secant)
        (; dc) = ca_run(ca_opts(:emissions_based, clr), ca_dyn(clr; ets_free = ca_free(1.0)))
        j = CA_J[1]
        rt = dc.prodrates()
        @test rt[3][j] == 0 && rt[4][j] == 0
        @test dc.carbtax([j]) > 0 && dc.carbsub([j]) == dc.carbtax([j])
        f = ca_at(dc.sect, CA_ONE, 3)
        @test f.permit_price > 0 && f.co2 > 0
        @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
    end
end

@testset "refunded: the share of the sector's own bill back on its output, the cap met" begin
    for clr in (:auxiliary, :secant)
        (; dc, mm) = CA_RUNS[(:refunded, clr)]
        j, n = CA_J[1], length(CA_S)
        p = dc.freepr(j)
        @test p > 0
        # the refund's row holds it at the share of the sector's own levy, to the solve's tolerance
        @test dc.freev(j) ≈ 0.5 * dc.carbtax([j]) rtol = 1e-9
        @test dc.freev(j) == value(mm.m[:RFD][CA_ONE]) * CA_D.x0[j] * dc.osc(j)
        @test dc.carbsub(1:n) == dc.freev(j) && dc.freeval(1:n) == 0
        @test dc.carbtax(1:n) - dc.carbrev(1:n) ≈ dc.carbsub(1:n) rtol = 1e-12
        co = dc.prodrates()[3]
        for k in 1:n
            k != j && CA_CB[k] > 0 && @test co[k] ≈ p * dc.cbout[k] rtol = 1e-14
        end
        kg = dc.freekg(j)
        @test kg ≈ 0.5 * (dc.cbout[j] * dc.eosc(j) + dc.fuelvq[j]) rtol = 1e-14
        f = ca_at(dc.sect, CA_ONE, 3)
        @test f.permit_price == p && f.free_permits == kg && f.free_value == dc.freev(j)
        @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
    end
end

@testset "on the output base, emissions fixed per unit, the three subsidies coincide" begin
    r = CA_RUNS[(:refunded, :auxiliary)].r
    for al in (:output_based, :emissions_based), f in (:agg, :regional, :sectoral)
        @test ca_gap(CA_RUNS[(al, :auxiliary)].r, r, f) <= 1e-9
    end
end

# on the fuel legs, where a sector abates by its input mix, the free sector's runs
const CA_FUEL = Dict(al => ca_run(ca_opts(al, :auxiliary; carbon_levy = :fuel),
                                  ca_dyn(:auxiliary; (al === :auctioned ? (;) :
                                                      (ets_free = ca_free(),))...))
                     for al in (:auctioned, :refunded, :emissions_based, :output_based))

@testset "refunded on the fuel levy: the full price per kg, and apart from the other two" begin
    j = CA_J[1]
    a, rf, eb, ob = (CA_FUEL[al].dc for al in (:auctioned, :refunded, :emissions_based,
                                               :output_based))
    at(dc) = ca_at(dc.sect, CA_ONE, 3)
    # the free sector's fuel bears the whole price under the refund, its share off emissions-based
    @test rf.prodrates()[4][j] == rf.freepr(j) > 0
    @test eb.prodrates()[4][j] ≈ 0.5 * eb.freepr(j) rtol = 1e-14
    @test rf.freev(j) ≈ 0.5 * rf.carbtax([j]) rtol = 1e-9
    # paying the price on every kg it abates as it would: fewer kg, and a lower permit price
    @test at(rf).co2 < at(eb).co2 && rf.freepr(j) < eb.freepr(j)
    int(dc) = at(dc).co2 / at(dc).output
    println("free sector's kg per unit of output: auctioned $(int(a)), refunded $(int(rf)), \
        emissions-based $(int(eb)), output-based $(int(ob))")
    @test int(eb) > int(rf) && abs(int(rf) / int(a) - 1) < (int(eb) / int(a) - 1) / 5
    # output-based: the refund at the benchmark intensity, above the share of a bill that fell
    @test ob.freev(j) > 0.5 * ob.carbtax([j]) && rf.freev(j) < ob.freev(j)
    @test at(ob).output > at(rf).output && at(ob).co2 > at(rf).co2
    for dc in (rf, eb, ob)
        @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
    end
end

@testset "a sector refunded its whole bill pays no levy net, and the price on every kg" begin
    for clr in (:auxiliary, :secant)
        (; dc) = ca_run(ca_opts(:refunded, clr; carbon_levy = :fuel),
                        ca_dyn(clr; ets_free = ca_free(1.0)))
        j = CA_J[1]
        @test dc.carbtax([j]) > 0
        @test abs(dc.carbtax([j]) - dc.carbsub([j])) <= 1e-9 * dc.carbtax([j])
        @test dc.prodrates()[4][j] == dc.freepr(j) > 0
        f = ca_at(dc.sect, CA_ONE, 3)
        @test f.co2 > 0 && f.free_value == dc.carbsub([j])
        @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
    end
end

@testset "refunded under a scaled cap row: the run alike" begin
    s = ca_run(ca_opts(:refunded, :auxiliary; ets_row_scale = 1e4),
               ca_dyn(:auxiliary; ets_free = ca_free())).r
    for f in (:agg, :regional, :sectoral)
        @test ca_gap(s, CA_RUNS[(:refunded, :auxiliary)].r, f) <= 1e-9
    end
end

@testset "both clearings alike: $al" for al in (:grandfathered, :output_based, :emissions_based,
                                                 :refunded)
    a, s = CA_RUNS[(al, :auxiliary)].r, CA_RUNS[(al, :secant)].r
    for f in (:agg, :regional, :sectoral)
        @test ca_gap(s, a, f) <= 1e-9
    end
end

@testset "segments: each segment's free permits in its frame, both clearings alike: $al" for
        al in (:output_based, :emissions_based, :refunded)
    o(clr) = ca_opts(al, clr; ets_segments = CA_SEGS)
    dk(clr) = (ets_segment_cap = (n, t) -> (t >= 2 ? 0.95 : 1.0) * CA_SEGB[n],
               ets_free = (s, t) -> s in CA_IND && t >= 2 ? 0.4 : 0.0,
               (clr === :secant ? (ets_rtol = CA_TOL,) : (;))...)
    rs = Dict(clr => run_dynamics(ca_build(; o(clr)...),
                                  dynoff(; n_periods = 3, sector_accounts = true, dk(clr)...))
              for clr in (:auxiliary, :secant))
    a, s = rs[:auxiliary], rs[:secant]
    for f in (:agg, :regional, :sectoral)
        @test ca_gap(s, a, f) <= 1e-9
    end
    for r in (a, s), t in 2:3
        e = r.ets[r.ets.period .== t, :]
        sx = r.sectoral[r.sectoral.period .== t, :]
        ind = sx[in.(sx.sector, Ref(CA_IND)), :]
        @test e.free_permits[e.segment .== "industry"][1] ≈ sum(ind.free_permits) rtol = 1e-14
        @test e.free_value[e.segment .== "industry"][1] ≈ sum(ind.free_value) rtol = 1e-14
        @test e.free_permits[e.segment .== "other"][1] == 0
        @test all(ind.permit_price .== e.permit_price[e.segment .== "industry"][1])
    end
end

@testset "baseline scale: grandfathered permits ride the cap's index, output-based the output" begin
    g(t) = 1.02^(t - 1)
    for ix in (:scale, :fixed)
        o = ca_opts(:grandfathered, :auxiliary; baseline_scale = true)
        r = run_dynamics(ca_build(; o...),
                         ca_dyn(:auxiliary; T = 4, scale = (r, t) -> g(t), lref = (r, t) -> g(t),
                                ets_cap_index = ix, ets_free = ca_free()))
        fp = [ca_at(r.sectoral, CA_ONE, t).free_permits for t in 2:4]
        @test fp ≈ 0.5 * CA_CB[CA_J[1]] .* (ix === :scale ? g.(2:4) : ones(3)) rtol = 1e-14
    end
end

@testset "check_growth certifies free allocation on the balanced path: $al" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded)
    mm = ca_build(; ca_opts(al, :auxiliary; baseline_scale = true)...)
    dy = dynoff(; n_periods = 4, ets_cap = t -> 0.95 * CA_E, ets_cap_index = :scale,
                ets_free = ca_free())
    c = test_warns(() -> check_growth(mm, dy; ratios = false); allow = (FUNDS_NOTE,))
    @test c.ok === true && c.balanced && isempty(c.laws.law)
end

@testset "the grandfathered value booked gross or net: the model alike, factor cost apart" begin
    o = ca_opts(:grandfathered, :auxiliary)
    xs(x) = value.(all_variables(jump_model(x.mm.m)))
    for va in (:factor_cost, :market)
        dy(b) = ca_dyn(:auxiliary; ets_free = ca_free(), gdp_valuation = va, free_booking = b)
        g, n = ca_run(o, dy(:gross)), ca_run(o, dy(:net))
        @test isequal(xs(g), xs(n))
        @test isequal(g.r.sectoral.output, n.r.sectoral.output) && isequal(g.r.agg.co2, n.r.agg.co2)
        for t in 2:3
            gr, nr = (x.r.regional[x.r.regional.period .== t, :] for x in (g, n))
            gs, ns = (x.r.sectoral[x.r.sectoral.period .== t, :] for x in (g, n))
            fr = [sum(gs.free_value[sectors_in(CA_D, ri)]) for ri in eachindex(CA_R)]
            @test maximum(fr) > 0
            if va === :market
                @test maximum(abs.(nr.gdp_nominal .- gr.gdp_nominal) ./ gr.gdp_nominal) <= 1e-12
                @test maximum(abs.(nr.gdp .- gr.gdp) ./ gr.gdp) <= 1e-12
            else
                # booked net, the value stays in the sector's operating surplus at factor cost
                @test maximum(abs.(nr.gdp_nominal .- gr.gdp_nominal .- fr)) <= 1e-10 * maximum(fr)
                @test maximum(abs.(ns.value_added_nominal .- gs.value_added_nominal .-
                                   gs.free_value)) <= 1e-10 * maximum(fr)
            end
        end
    end
end

const CA_HHA = ca_run((carbon = :ets, ets_clearing = :secant, carbon_revenue = :household),
                      ca_dyn(:secant))

@testset "rebated: households get the levy net of the free value, the rest as given: $al" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded)
    (; mm, dc) = ca_run(ca_opts(al, :secant; carbon_revenue = :household),
                        ca_dyn(:secant; ets_free = ca_free()))
    j, n = CA_J[1], length(CA_S)
    rf = CA_D.region_of[j]
    @test dc.freev(j) > 0 && dc.carbrev(1:n) == 0
    @test dc.carbsub(1:n) + dc.freeval(1:n) == dc.freev(j)
    al === :grandfathered ? @test(dc.frent(rf) == dc.freev(j) && dc.carbsub(1:n) == 0) :
                            @test(dc.freeval(1:n) == 0)
    al === :refunded && @test dc.freev(j) ≈ 0.5 * dc.carbtax([j]) rtol = 1e-9
    for (ri, r) in enumerate(CA_R)
        J = sectors_in(CA_D, ri)
        @test dc.hhcarb(ri) == dc.carbtax(J) - dc.carbsub(J) - dc.freeval(J)
        # the household's income in the solve is its budget and that net levy
        inc = value(mm.m[:HH][r]) - _cbud(mm, r) - dc.hhlev(r)
        @test abs(inc - dc.hhcarb(ri)) <= 1e-9 * dc.hhcarb(ri)
    end
    @test dc.carbtax(sectors_in(CA_D, rf)) - dc.hhcarb(rf) ≈ dc.freev(j) rtol = 1e-12
    # the household's rebate of the auctioned run, its income in the solve as here
    a = CA_HHA
    for (ri, r) in enumerate(CA_R)
        inc = value(a.mm.m[:HH][r]) - _cbud(a.mm, r) - a.dc.hhlev(r)
        @test abs(inc - a.dc.hhcarb(ri)) <= 1e-9 * a.dc.hhcarb(ri)
    end
    @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
end

@testset "booked gross or net, every frame alike where the free value is a subsidy: $al" for
        al in (:output_based, :emissions_based, :refunded), va in (:market, :factor_cost)
    rn(b) = ca_run(ca_opts(al, :auxiliary),
                   ca_dyn(:auxiliary; ets_free = ca_free(), gdp_valuation = va,
                          free_booking = b)).r
    g, n = rn(:gross), rn(:net)
    for f in (:agg, :regional, :sectoral)
        @test isequal(getfield(g, f), getfield(n, f))
    end
end

@testset "under export_transform = :cet: a zero path auctioned, the free value as built: $al" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded)
    cet = (trade = :mrio, public_agents = :regional, export_transform = :cet)
    a = ca_run((carbon = :ets, ets_clearing = :auxiliary, cet...), ca_dyn(:auxiliary))
    z = ca_run(ca_opts(al, :auxiliary; cet...), ca_dyn(:auxiliary; ets_free = (s, t) -> 0.0))
    for f in (:agg, :regional, :sectoral)
        @test ca_gap(z.r, a.r, f) <= 1e-10
    end
    (; dc) = ca_run(ca_opts(al, :auxiliary; cet...), ca_dyn(:auxiliary; ets_free = ca_free()))
    j, n = CA_J[1], length(CA_S)
    p = dc.freepr(j)
    @test dc.freev(j) > 0
    @test dc.carbtax(1:n) - dc.carbrev(1:n) ≈ dc.carbsub(1:n) + dc.freeval(1:n) rtol = 1e-12
    al === :grandfathered && @test dc.freev(j) ≈ p * 0.5 * CA_CB[j] rtol = 1e-14
    al === :output_based && @test dc.freev(j) ≈ p * 0.5 * CA_CB[j] * dc.osc(j) rtol = 1e-10
    al === :emissions_based && @test dc.freev(j) ≈ 0.5 * dc.carbtax([j]) rtol = 1e-14
    al === :refunded && @test dc.freev(j) ≈ 0.5 * dc.carbtax([j]) rtol = 1e-9
    @test sum(dc.sect.co2[dc.sect.period .== 3]) ≈ 0.95 * CA_E rtol = 1e-8
end

"A run of build `mm` under `dy`, and the ownership shares its last period solves on."
function ca_steps(mm, dy)
    dc = _start_run(mm, dy)
    Rg = mm.d.regions
    W = nothing
    for t in 1:dy.n_periods
        t == dy.n_periods && (W = [value(mm.m[:OWN][a, b]) for a in Rg, b in Rg])
        @test _period!(dc, t)
    end
    return dc, W
end

"Each region's grandfathered value received at the owners' shares W, less its own."
ca_owned(dc, W) = (f = dc.frent.(1:size(W, 1)); W * f .- f)

"The ownership transfers of run dc, on capital income with the free value at the shares W."
function ca_kown(mm, dc, W)
    kf = dc.kinc .+ dc.frent.(eachindex(dc.kinc))
    for (ri, r) in enumerate(mm.d.regions)
        @test abs(value(mm.m[:KOWN][r]) - (W[ri, :]' * kf - kf[ri])) <= 1e-9 * sum(kf)
    end
    # the free value's part is well above the tolerance
    @test maximum(abs, ca_owned(dc, W)) > 1e-6 * sum(kf)
end

@testset "the grandfathered value follows the ownership matrix; GNI books it by the booking" begin
    R = length(CA_R)
    rf = CA_D.region_of[CA_J[1]]
    ro = rf == 1 ? 2 : 1
    W = [a == b ? 1.0 : 0.0 for a in 1:R, b in 1:R]
    W[ro, rf], W[rf, rf] = 0.3, 0.7
    o = ca_opts(:grandfathered, :auxiliary; capital_ownership = W)
    function rn(b)
        mm = ca_build(; o...)
        return (mm, ca_steps(mm, ca_dyn(:auxiliary; ets_free = ca_free(), free_booking = b,
                                        report_detail = :extended))...)
    end
    (mg, dg, Wg), (mn, dn, _) = rn(:gross), rn(:net)
    @test Wg == W
    ca_kown(mg, dg, W)
    fo = ca_owned(dg, W)
    @test dg.frent(rf) > 0
    @test fo[ro] ≈ 0.3 * dg.frent(rf) rtol = 1e-14
    # gross: a current transfer, outside GNI; net: property income at the owners' shares
    g, n = (x.reg[x.reg.period .== 3, :] for x in (dg, dn))
    @test maximum(abs.((n.gni .- g.gni) .* n.consumer_price .- fo)) <= 1e-9 * maximum(fo)
    for x in (g, n)
        @test abs(sum(x.consumer_price .* (x.gni .- x.gdp))) < 1e-6 * sum(abs.(x.gdp))
    end
end

@testset "the grandfathered value follows ownership that saving moves" begin
    R = length(CA_R)
    rf = CA_D.region_of[CA_J[1]]
    W = [a == b ? 1.0 : 0.0 for a in 1:R, b in 1:R]
    W[R, rf], W[rf, rf] = 0.2, 0.8
    o = ca_opts(:grandfathered, :auxiliary; trade = :mrio, public_agents = :regional,
                capital_ownership = W, new_capital_ownership = :saving,
                new_capital_financing = :saving_share)
    mm = ca_build(; o...)
    dc, Wt = test_warns(() -> ca_steps(mm, ca_dyn(:auxiliary; ets_free = ca_free(),
                                                  capital_accum = true)); allow = (FUNDS_NOTE,))
    @test maximum(abs.(Wt .- W)) > 1e-6
    ca_kown(mm, dc, Wt)
end

"The notes of a load and a build of the big table under the accounts."
const CA_BIG_NOTES = (ACCOUNT_NOTES..., AUTO_EMISSIONS...,
                      r"^corporate_account = :accounts: no corporate surplus for RoW;",
                      r"^corporate_account = :accounts: a corporate item is missing for RegionC;",
                      r"^more than half the capital income of RegionC accrues abroad$",
                      r"^accounts_foreign = :net: ")

"A run of the big table under options `kw`, half of RegionA's largest emitter's permits free."
function ca_big(d, kw)
    cb = carbon_base(d, ModelOptions(carbon = :ets))
    J = sectors_in(d, findfirst(==("RegionA"), d.regions))
    s = d.sectors[J[argmax(cb[J])]]
    o = ModelOptions(; trade = :mrio, public_agents = :regional, tax_incidence = :source_region,
                     capital_ownership = :data, carbon = :ets, ets_clearing = :auxiliary,
                     ets_allocation = :grandfathered, kw...)
    mm = test_warns(() -> build(d, o); allow = CA_BIG_NOTES)
    dy = dynoff(n_periods = 3, ets_cap = t -> 0.95 * sum(d.co2),
                ets_free = (x, t) -> x == s && t >= 2 ? 0.5 : 0.0)
    dc, W = test_warns(() -> ca_steps(mm, dy); allow = (CA_BIG_NOTES..., FUNDS_NOTE))
    @test dc.frent(findfirst(==("RegionA"), d.regions)) > 0
    return mm, dc, W
end

"The rule income of run dc with the grandfathered value at the profit share, and without it."
function ca_profit(mm, dc)
    R = length(mm.d.regions)
    for (ri, r) in enumerate(mm.d.regions)
        a = (l0r = dc.l0_r, payf = dc.payf0, own = dc.ownw, bsc = dc.sc[ri],
             ctax = dc.resid ? dc.ctxval(ri) : 0.0)
        y1 = rule_income(mm, r, dc.dyn; kinc = dc.kinc .+ dc.frent.(1:R), a...)[1]
        y0 = rule_income(mm, r, dc.dyn; kinc = dc.kinc, a...)[1]
        pc = consumer_price(mm, r)
        @test dc.Yinc[r] ≈ y1 + dc.hhcarb(ri) / pc rtol = 1e-12
        @test abs((y1 - y0) * pc - sum(dc.ownw[ri, x] * mm.d.pish_r[x] * dc.frent(x)
                                        for x in 1:R)) <= 1e-9 * sum(dc.frent, 1:R)
    end
end

@testset "the grandfathered value is taxed, retained and paid out as capital income is" begin
    ld(; kw...) = test_warns(() -> load_data(datadir("example_big"); profit_income = :accounts,
                                             kw...); allow = CA_BIG_NOTES)
    d = ld()
    R = length(d.regions)
    # the propensity household: the ownership transfer, the corporate tax, the enterprise saving
    mm, dc, W = ca_big(d, (corporate_account = :accounts, corporate_saving = :enterprise))
    ca_kown(mm, dc, W)
    (; kappa, sc, tc) = dc.corp
    ctg = axes(mm.m[:CTX])[1]
    @test any(x -> tc[x] * kappa[x] * dc.frent(x) > 0, findall(in(ctg), d.regions))
    for x in ctg
        xi = findfirst(==(x), d.regions)
        @test value(mm.m[:CTX][x]) ≈ tc[xi] * kappa[xi] * (dc.kinc[xi] + dc.frent(xi)) rtol = 1e-9
    end
    # the capital consumption replaced apart comes off the rentals; the free value consumes none
    ccr = get(MPSGE.object_dict(mm.m), :CCR, nothing)
    cc(x) = ccr === nothing ? 0.0 : value(ccr[d.regions[x]])
    @test any(x -> cc(x) > 0, 1:R)
    for ri in 1:R
        k = sum(W[ri, x] * kappa[x] * ((sc[x] - cc(x)) * dc.kinc[x] / dc.kapf0[x] +
                                       sc[x] * dc.frent(x)) for x in 1:R)
        @test _solved_value(mm.hh.ret[ri]) ≈ k rtol = 1e-9
    end
    # the rule household: the pooled retention and the profit share of rule income
    mp, dp, Wp = ca_big(d, (household = :rule, corporate_account = :accounts,
                            corporate_saving = :pool))
    ca_kown(mp, dp, Wp)
    for ri in 1:R
        k = sum(Wp[ri, x] * kappa[x] * sc[x] * (dp.kinc[x] / dp.kapf0[x] + dp.frent(x))
                for x in 1:R)
        @test dp.csavr(ri) ≈ k rtol = 1e-12
    end
    ca_profit(mp, dp)
    # the profit share netted of the equity income paid abroad, at load
    mf, df, Wf = ca_big(ld(accounts_foreign = :net), (household = :rule,))
    ca_kown(mf, df, Wf)
    ca_profit(mf, df)
end

"A cap-share run of allocation `al` cleared by `clr`, households on their fuel where `hh`."
function ca_shared(al, clr, hh; kw...)
    o = ca_opts(al, clr; permit_revenue = :cap_share, kw...,
                (hh ? (carbon_hh = true, household_emissions = :fuel) : (;))...)
    mm = hh ? test_warns(() -> build(CA_D, ModelOptions(; o...)),
                         r"^household_emissions = :fuel: fuel is under half") : ca_build(; o...)
    dc = _start_run(mm, ca_dyn(clr; ets_free = ca_free()))
    foreach(t -> @test(_period!(dc, t)), 1:3)
    return mm, dc
end

@testset "free permits and permit revenue by the cap's shares: $al, $clr, households $hh" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded),
        clr in (:auxiliary, :secant), hh in (false, true)
    mm, dc = ca_shared(al, clr, hh; public_agents = :regional)
    n, R = length(CA_S), length(CA_R)
    w = dc.permw.sec[1]
    rc = [carbon_receipts(mm.m, mm.m[:GOVT][r]) for r in CA_R]
    @test dc.freev(CA_J[1]) > 0 && sum(rc) > 0
    # each government's share of the levies net of the subsidies, the free value by shares too
    @test maximum(abs.(rc .- sum(rc) .* w)) <= 1e-9 * sum(rc)
    @test sum(rc) ≈ dc.carbtax(1:n) - dc.carbsub(1:n) + sum(dc.hlev, 1:R) rtol = 1e-9
    @test dc.permrecv() ≈ rc .- w .* dc.freeval(1:n) rtol = 1e-9
    @test dc.carbsplit.(1:R) ≈ dc.permrecv() rtol = 1e-12
end

@testset "free permits and permit revenue rebated by the cap's shares: $al, households $hh" for
        al in (:grandfathered, :output_based, :emissions_based, :refunded), hh in (false, true)
    mm, dc = ca_shared(al, :secant, hh; carbon_revenue = :household)
    n, R = length(CA_S), length(CA_R)
    w = dc.permw.sec[1]
    net = dc.carbtax(1:n) - dc.carbsub(1:n) - dc.freeval(1:n) + sum(dc.hlev, 1:R)
    # each household's income in the solve: its share of the net levy, the free value paid
    inc = [value(mm.m[:HH][r]) - _cbud(mm, r) - dc.hhlev(r) for r in CA_R]
    @test net > 0 && maximum(abs.(inc .- w .* net)) <= 1e-9 * net
    @test dc.hhcarb.(1:R) ≈ inc rtol = 1e-9
end
