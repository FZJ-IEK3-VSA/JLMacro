@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the history tools' arithmetic and refusals on synthetic tables and parameters, no run
const HU_D = load_data(datadir("example_small"))
const HU_R = HU_D.regions
const HU_MM = build(HU_D, ModelOptions(baseline_scale = true, demand_shifters = true))
const HU_DYN = dynoff(n_periods = 5, sector_accounts = true, report_detail = :extended)
# a later table: each sector's output and value added grown by its own factor, CO2 and heads too
const HU_G = [1.0 + 0.01 * j for j in eachindex(HU_D.sectors)]
const HU_D1 = _with(HU_D; x0 = HU_D.x0 .* HU_G, l0 = HU_D.l0 .* HU_G, kd0 = HU_D.kd0 .* HU_G,
                    tax0 = HU_D.tax0 .* HU_G, co2 = HU_D.co2 .* 1.1, co2_hh = HU_D.co2_hh .* 1.2,
                    emp0_skill = HU_D.emp0_skill .* 1.05, c0_r = HU_D.c0_r .* 1.3,
                    ctax0 = HU_D.ctax0 .* 1.4, cons0 = HU_D.cons0 .* HU_G)

"The refusal message of f, or nothing."
hu_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"The refusal of `v` for keyword `w` of the function `pre` names, `vals` its list."
hu_unknown(pre, w, v, vals) = "$(pre): unknown $w $(repr(v)); pick from $(join(repr.(vals), ", "))"

"Region ri's sectors."
hu_sec(ri) = sectors_in(HU_D, ri)

"A fit carrying only a design, parameters and the user's dyn: what prior_from_fit reads."
function hu_fit(ds, p, dyn)
    dummy(T) = T === DataFrame ? DataFrame() : T <: AbstractMatrix ? zeros(0, 0) :
               T === Vector{String} ? String[] : T === Symbol ? :converged :
               T === Bool ? true : T === Float64 ? 0.0 : T === Int ? 0 : T === String ? "" :
               T === NamedTuple ? (;) : T === DynOptions ? dyn : nothing
    v = Dict(:design => ds, :p => Float64.(p), :user => dyn)
    return BaselineFit((get(() -> dummy(fieldtype(BaselineFit, f)), v, f)
                        for f in fieldnames(BaselineFit))...)
end

"Instrument i's per-key field x in its table's key order, keys it drops left out; a number as is."
hu_v(h, i, x) = x isa AbstractDict ?
    [x[k] for k in h.table.key[h.table.instrument .== h[i].label] if haskey(x, k)] : x

"A design of instruments `ins` on one GDP target over the run `dyn`, on the build `mm`."
hu_design(ins...; mm = HU_MM, dyn = HU_DYN) = baseline_design(
    BaselineSpec(instruments = collect(Instrument, ins), uncertainty = :none,
                 targets = [Target(readout = readout(:regional, :gdp; region = r),
                                   periods = [dyn.n_periods], values = 1.0) for r in HU_R]),
    mm, dyn)

@testset "targets_from_data: shares at current prices, the largest left out" begin
    h = targets_from_data(HU_D, HU_D1; years = 2, families = [:output_shares])
    @test h isa HistoryVector{Target} && h isa AbstractVector{Target}
    sp = BaselineSpec(instruments = [Instrument(driver = :gross, region = HU_R[1])], targets = h)
    @test sp.targets == collect(h)
    t = h.table
    @test all(t.period .== 3) && all(t.kind[t.target .> 0] .=== :observed)
    @test t.readout[t.target .> 0] == [h[i].readout.label for i in t.target[t.target .> 0]]
    for ri in eachindex(HU_R)
        J = hu_sec(ri)
        s0, s1 = HU_D.x0[J] ./ sum(HU_D.x0[J]), HU_D.x0[J] .* HU_G[J] ./ sum(HU_D.x0[J] .* HU_G[J])
        big = J[argmax(s0)]
        sk = t[(t.kind .=== :skipped) .& occursin.(HU_R[ri], t.label), :]
        @test nrow(sk) == 1 && occursin(HU_D.sectors[big], sk.label[1])
        @test sk.note[1] == "the largest share, which the others set"
        for (k, j) in enumerate(J)
            j == big && continue
            r = t[occursin.("share of gross_output_nominal, $(HU_D.sectors[j]) in", t.label), :]
            @test nrow(r) == 1
            @test r.base[1] ≈ s0[k] rtol = 1e-14
            @test r.later[1] ≈ s1[k] rtol = 1e-14
            @test r.value[1] == r.later[1]
            @test h[r.target[1]].values == [s1[k]] && h[r.target[1]].periods == [3]
            @test startswith(h[r.target[1]].label, "output_shares: ")
        end
    end
    @test all(t.valuation[t.target .> 0] .== "current prices")
    a = targets_from_data(HU_D, HU_D1; years = 2, families = :output_shares, share_rows = :all)
    @test length(a) == length(h) + length(HU_R)
    # value added at market prices carries the production tax, at factor cost not
    for (val, va) in ((:market, HU_D.l0 .+ HU_D.kd0 .+ HU_D.tax0),
                      (:factor_cost, HU_D.l0 .+ HU_D.kd0))
        v = targets_from_data(HU_D, HU_D1; years = 2, families = [:value_added_shares],
                              valuation = val, share_rows = :all).table
        J = hu_sec(1)
        @test v.base[1:length(J)] ≈ va[J] ./ sum(va[J]) rtol = 1e-14
    end
end

@testset "targets_from_data: indices, deflators, years and periods" begin
    h = targets_from_data(HU_D, HU_D1; years = 4, period = 2, families = [:co2, :employment])
    t = h.table
    @test all(t.period .== 3) && length(h) == 2 * length(HU_R)
    for (ri, r) in enumerate(HU_R)
        J = hu_sec(ri)
        c = t[t.label .== "co2: co2, $r, index on period 1", :]
        @test c.base[1] ≈ sum(HU_D.co2[J]) + HU_D.co2_hh[ri] rtol = 1e-14
        @test c.value[1] ≈ (1.1 * sum(HU_D.co2[J]) + 1.2 * HU_D.co2_hh[ri]) / c.base[1] rtol = 1e-14
        e = t[t.label .== "employment: heads, $r, index on period 1", :]
        @test e.value[1] ≈ 1.05 rtol = 1e-14
        @test isnan(e.deflator[1])
    end
    @test t.valuation[1] == "kg, index on period 1"
    @test t.valuation[end] == "persons, index on period 1"
    # a volume needs the deflator; it divides the nominal ratio, as one number, by region or sector
    @test occursin("give deflator", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 2, families = [:gdp])))
    g1 = targets_from_data(HU_D, HU_D1; years = 2, families = [:gdp, :consumption],
                           deflator = 1.1).table
    gdp(d, ri) = sum((d.l0 .+ d.kd0 .+ d.tax0)[hu_sec(ri)]) + d.ctax0[ri]
    @test g1.value[1] ≈ gdp(HU_D1, 1) / gdp(HU_D, 1) / 1.1 rtol = 1e-14
    @test g1.deflator[1] == 1.1 && g1.valuation[1] == "volume, deflated"
    @test g1.value[end] ≈ 1.3 / 1.1 rtol = 1e-14
    byr = Dict(HU_R[1] => 1.1, HU_R[2] => 1.2, HU_R[3] => 1.3)
    g2 = targets_from_data(HU_D, HU_D1; years = 2, families = [:gdp], deflator = byr).table
    @test g2.deflator == [1.1, 1.2, 1.3]
    bys = Dict(s => 1.0 + 0.001 * j for (j, s) in enumerate(HU_D.sectors))
    o = targets_from_data(HU_D, HU_D1; years = 2, families = [:output],
                          deflator = (output = bys,)).table
    @test o.deflator ≈ [bys[s] for s in HU_D.sectors] && o.value ≈ HU_G ./ o.deflator
    o2 = targets_from_data(HU_D, HU_D1; years = 2, families = [:output], deflator = byr).table
    @test o2.deflator == [byr[HU_R[HU_D.region_of[j]]] for j in eachindex(HU_D.sectors)]
    @test occursin("is regional, and its deflator is keyed by sector", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 2, families = [:gdp], deflator = bys)))
    @test occursin("has no entry for RoW", hu_msg(() -> targets_from_data(HU_D, HU_D1;
        years = 2, families = [:gdp], deflator = Dict(HU_R[1] => 1.0, HU_R[2] => 1.0))))
    @test occursin("give a positive number", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 2, families = [:gdp], deflator = -1.0)))
    @test occursin("key it by region", hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2,
        families = [:gdp], deflator = Dict("Mars" => 1.0))))
    for ps in (["Mars" => 1.0, "Atlantis" => 1.0], ["Atlantis" => 1.0, "Mars" => 1.0])
        @test hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2, families = [:gdp],
            deflator = Dict(ps))) == "targets_from_data: deflator for gdp is keyed by Atlantis, \
            Mars; key it by region, or by sector for a sector family, as named in the table"
    end
    # a deflator by family: a family left out of the NamedTuple has none
    @test occursin("consumption is a volume", hu_msg(() -> targets_from_data(HU_D, HU_D1;
        years = 2, families = [:gdp, :consumption], deflator = (gdp = 1.0,))))
    @test occursin("between two periods", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 3, period = 2)))
    @test occursin("give the positive number of years", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 0)))
    @test occursin("positive length of a model period", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 2, period = 0)))
end

@testset "targets_from_data: the geometric path, its rows marked and their sd" begin
    h = targets_from_data(HU_D, HU_D1; years = 3, families = [:output_shares, :co2],
                          path = :geometric, sd = (co2 = 0.01,),
                          sd_kind = (co2 = :relative,), interpolated_sd = 0.05,
                          interpolated_sd_kind = :relative)
    t = h.table
    ob, ip = t[t.kind .=== :observed, :], t[t.kind .=== :interpolated, :]
    @test all(ob.period .== 4) && sort!(unique(ip.period)) == [2, 3]
    @test nrow(ip) == 2 * nrow(ob)
    @test all(ip.sd .== 0.05) && all(ip.sd_kind .=== :relative)
    @test all(ob.sd[ob.family .=== :co2] .== 0.01)
    @test all(ob.sd[ob.family .=== :output_shares] .== 0)
    @test all(ob.sd_kind[ob.family .=== :output_shares] .=== :absolute)
    @test all(endswith.(ip.label, ", interpolated"))
    # an index on the geometric path; shares on theirs, renormalised over the whole
    for r in eachrow(ip[ip.family .=== :co2, :])
        end_value = ob.value[ob.label .== chopsuffix(r.label, ", interpolated")][1]
        @test r.value ≈ end_value^((r.period - 1) / 3)
        @test h[r.target].periods == 2:3 && h[r.target].sd == 0.05
    end
    J = hu_sec(1)
    s0, s1 = HU_D.x0[J] ./ sum(HU_D.x0[J]), HU_D.x0[J] .* HU_G[J] ./ sum(HU_D.x0[J] .* HU_G[J])
    for t2 in 2:3
        x = s0 .^ (1 - (t2 - 1) / 3) .* s1 .^ ((t2 - 1) / 3)
        x ./= sum(x)
        rows = ip[(ip.period .== t2) .& (ip.family .=== :output_shares) .&
                  occursin.("sectors of $(HU_R[1])", ip.label), :]
        @test rows.value ≈ x[setdiff(eachindex(J), [argmax(s0)])] rtol = 1e-13
    end
    neg = copy(HU_D1.l0)
    neg[1] = -HU_D1.kd0[1] - HU_D1.tax0[1] - 1.0
    @test occursin("a geometric path cannot take", hu_msg(() -> targets_from_data(HU_D,
        _with(HU_D1; l0 = neg); years = 3, families = [:value_added_shares], path = :geometric)))
    e = targets_from_data(HU_D, HU_D1; years = 1, families = [:co2], path = :geometric).table
    @test all(e.kind .=== :observed) && all(e.period .== 2)
end

@testset "targets_from_data: defaults, families the tables lack, refusals" begin
    h = targets_from_data(HU_D, HU_D1; years = 2)
    @test Set(h.table.family) == Set(HISTORY_DEFAULT)
    @test count(h.table.kind .=== :observed) == length(h) == 2 * (5 * 3) + 2 * 3
    k = targets_from_data(HU_D, HU_D1; years = 2, families = [:household_shares]).table
    @test all(startswith.(k.label[k.target .> 0], "household_shares: household share of"))
    c = HU_D.cons0[:, 1]
    for i in findall(>(0), c)
        r = k[k.label .== "household_shares: household share of $(HU_D.sectors[i]) in \
                           $(HU_R[1])'s purchases, at current prices", :]
        @test nrow(r) == (i == argmax(c) ? 0 : 1)
        nrow(r) == 1 && @test r.base[1] ≈ c[i] / sum(c) rtol = 1e-14
    end
    none = _with(HU_D; emp0_skill = zero(HU_D.emp0_skill))
    d = targets_from_data(none, _with(HU_D1; emp0_skill = zero(HU_D.emp0_skill)); years = 2)
    @test !(:employment in d.table.family[d.table.kind .!== :skipped])
    @test count(d.table.note .== "the tables carry no employment in persons") == 3
    @test occursin("employment reads nothing in these tables", hu_msg(() ->
        targets_from_data(none, none; years = 2, families = [:employment])))
    @test occursin("generation_mix reads nothing in these tables: fewer than two generators",
                   hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2,
                                                  families = [:generation_mix])))
    r1 = targets_from_data(HU_D, HU_D1; years = 2, families = [:co2], regions = [HU_R[2]])
    @test length(r1) == 1 && occursin(HU_R[2], r1[1].label)
    @test occursin("region \"Mars\" is not here", hu_msg(() ->
        targets_from_data(HU_D, HU_D1; years = 2, regions = ["Mars"])))
    @test occursin("differ in their regions: RegionA, Mars", hu_msg(() -> targets_from_data(
        HU_D, _with(HU_D1; regions = ["Mars", HU_R[2], HU_R[3]]); years = 2)))
    @test occursin("differ in their sectors", hu_msg(() -> targets_from_data(
        HU_D, _with(HU_D1; sectors = reverse(HU_D.sectors)); years = 2)))
    @test occursin("load both with one scale", hu_msg(() ->
        targets_from_data(HU_D, _with(HU_D1; scale = 2.0); years = 2)))
    tm(; kw...) = hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2, kw...))
    @test tm(families = [:gdp_shares]) == "targets_from_data: unknown families gdp_shares; \
        pick from $(join(keys(HISTORY_FAMILIES), ", "))"
    for (w, v) in ((:path, :linear), (:valuation, :basic), (:share_rows, :none))
        @test tm(; w => v) ==
              hu_unknown("targets_from_data", w, v, TARGETS_FROM_DATA_VALUES[w])
    end
    for (kw, m) in (((families = Symbol[],), "names none"),
                    ((families = "co2",), "give :default"),
                    ((sd = -1.0,), "sd for value_added_shares is -1.0"),
                    ((sd = (gdp_volume = 1.0,),), "sd names gdp_volume, not a family"),
                    ((sd_kind = :log,), "give :absolute or :relative"))
        msg = hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2, kw...))
        @test occursin(m, something(msg, "none"))
    end
end

@testset "targets_from_data: the generation mix, generators read by their names" begin
    dg = load_data(datadir("small_generation"))
    G = [1.0 + 0.02 * j for j in eachindex(dg.sectors)]
    h = targets_from_data(dg, _with(dg; x0 = dg.x0 .* G); years = 1,
                          families = [:generation_mix], share_rows = :all)
    for (ri, r) in enumerate(dg.regions)
        J = [j for j in sectors_in(dg, ri)
             if occursin("Production of electricity by", dg.sectors[j])]
        @test length(J) == 3
        v = dg.x0[J] .* G[J]
        rows = h.table[occursin.("gross_output_nominal, $(dg.sectors[J[1]]) + ", h.table.label), :]
        @test nrow(rows) == 3
        @test rows.value ≈ v ./ sum(v) rtol = 1e-14
    end
    @test all(h.table.valuation .== "current prices") && length(h) == 3 * length(dg.regions)
end

@testset "hindcast: the rows each side selects, refused before any run" begin
    tg = [Target(readout = readout(:regional, :gdp; region = r), periods = 2:4, values = 1.0,
                 label = "gdp: $r") for r in HU_R]
    push!(tg, Target(readout = readout(:regional, :co2; region = HU_R[1]), periods = [3],
                     values = 1.0, label = "co2: A"))
    sp = BaselineSpec(instruments = [Instrument(driver = :gross, region = HU_R[1])], targets = tg)
    rows = [(i, t) for (i, x) in enumerate(tg) for t in x.periods]
    pick(s) = _hs_pick("hindcast: ", "hold_out", s, sp, rows)
    @test pick(2) == Set([(2, 2), (2, 3), (2, 4)])
    @test pick(:co2) == Set([(4, 3)]) && pick(:gdp) == Set(r for r in rows if r[1] <= 3)
    @test pick((periods = [4],)) == Set([(1, 4), (2, 4), (3, 4)])
    @test pick((family = :gdp, periods = 2:3, targets = [1])) == Set([(1, 2), (1, 3)])
    @test pick((tg, t) -> t == 3) == Set(r for r in rows if r[2] == 3)
    @test isempty(pick(:output))
    h(; kw...) = hu_msg(() -> hindcast(HU_MM, HU_DYN, sp; kw...))
    @test occursin("names a target outside 1:4", h(hold_out = 5))
    @test h(hold_out = :gross) == "hindcast: hold_out names unknown families gross; pick from \
        $(join(keys(HISTORY_FAMILIES), ", "))"
    @test occursin("takes targets, family and periods", h(hold_out = (period = 3,)))
    @test occursin("give target indices, a family", h(hold_out = "co2"))
    @test occursin("hold_out selects no target row", h(hold_out = :output))
    @test occursin("no target row is left to fit on", h(hold_out = (periods = 2:4,)))
    @test occursin("both select 1 rows, e.g. target 4 in period 3", h(hold_out = :co2, fit_on = 4))
    @test occursin("prior = 1; give true", h(hold_out = :co2, prior = 1))
end

@testset "prior_from_fit: the rate of every option, per profile, exact on known paths" begin
    A, B = HU_R[1], HU_R[2]
    # a free profile, one key: growths 0.01, 0.02, 0.04, 0.03 in periods 2-5
    g = [0.01, 0.02, 0.04, 0.03]
    ds = hu_design(Instrument(driver = :gross, region = A, across = :common, profile = :free,
                              label = "free"))
    f = hu_fit(ds, g, HU_DYN)
    F, x = [0.0; cumsum(g)], 0.0:4.0
    tr = sum((x .- 2) .* (F .- sum(F) / 5)) / sum(abs2, x .- 2)
    for (rate, want) in ((:mean, sum(g) / 4), (:last, 0.03), (:trend, tr))
        h = prior_from_fit(f; rate)
        @test h isa HistoryVector{Instrument} && length(h) == 1
        @test h[1].prior ≈ want rtol = 1e-14
        @test h.table.value[1] ≈ want rtol = 1e-14
        @test h.table.periods[1] == 2:5 && h.table.rate[1] === rate
        @test h[1].profile === :free && h[1].periods === nothing && h[1].across === :common
    end
    # a constant growth: every rate equals it, the trend included
    c = hu_fit(ds, fill(0.015, 4), HU_DYN)
    for rate in (:mean, :last, :trend)
        @test prior_from_fit(c; rate)[1].prior ≈ 0.015 rtol = 1e-13
    end
    # a trend and a piecewise profile: their parameters are the growth of their segments
    dt = hu_design(Instrument(driver = :phil, region = A, label = "trend"),
                   Instrument(driver = :phik, region = B, across = :common, profile = :piecewise,
                              breaks = [4], label = "pw"))
    nA = length(dt.blocks[1].keys)
    pA = [0.001 * k for k in 1:nA]
    ft = hu_fit(dt, [pA; 0.01; 0.03], HU_DYN)
    @test occursin("piecewise, and its breaks are periods of the fit", hu_msg(() ->
        prior_from_fit(ft)))
    h = prior_from_fit(ft; profile = :trend)
    @test hu_v(h, 1, h[1].prior) ≈ pA rtol = 1e-14
    @test h[1].profile === :trend
    @test h[2].prior ≈ (2 * 0.01 + 2 * 0.03) / 4 rtol = 1e-14
    @test prior_from_fit(ft; profile = :trend, rate = :last)[2].prior ≈ 0.03 rtol = 1e-14
    hp = prior_from_fit(ft; profile = :piecewise, breaks = [3], instruments = ["pw"])
    @test length(hp) == 1 && hp[1].breaks == [3] && hp[1].label == "pw"
    @test nrow(hp.table) == 1 && hp.table.key[1] == join(join.(dt.blocks[2].keys, ", "), "; ")
    @test length(prior_from_fit(ft; profile = :free, instruments = 1)) == 1
    @test occursin("instrument \"none\" is not here", hu_msg(() ->
        prior_from_fit(ft; profile = :trend, instruments = ["none"])))
    @test occursin("instrument 3 is not here", hu_msg(() ->
        prior_from_fit(ft; profile = :trend, instruments = [3])))
    # the returned instruments make a design on a projection, their priors its e0
    dyn8 = dynoff(n_periods = 8, sector_accounts = true)
    h = prior_from_fit(ft; profile = :trend, periods = 3:8)
    d8 = hu_design(h...; dyn = dyn8)
    @test d8.e0 ≈ [pA; (2 * 0.01 + 2 * 0.03) / 4] rtol = 1e-14
    @test all(b -> b.segs == [3:8], d8.blocks)
end

@testset "prior_from_fit: sd options, rescaled periods, keys, groups and mean zero" begin
    A = HU_R[1]
    J = [HU_D.sectors[j] for j in hu_sec(1)]
    ins = Instrument(driver = :phil, region = A, profile = :free, prior_sd = 0.2, label = "each")
    ds = hu_design(ins)
    n = length(ds.blocks[1].keys)
    G = [0.01 * k + 0.002 * t^2 for t in 1:4, k in 1:n]
    f = hu_fit(ds, vec(permutedims(G)), HU_DYN)
    sp(x) = sqrt(sum(abs2, x .- sum(x) / 4) / 3)
    h = prior_from_fit(f)
    v(x) = hu_v(h, 1, x)
    @test v(h[1].prior) ≈ vec(sum(G; dims = 1)) ./ 4 rtol = 1e-14
    @test v(h[1].prior_sd) == fill(0.2, n)
    @test h.table.sd_source == fill(:keep, n)
    @test h.table.key == [join(k, ", ") for k in ds.blocks[1].keys]
    @test v(prior_from_fit(f; sd = :spread)[1].prior_sd) ≈ [sp(G[:, k]) for k in 1:n] rtol = 1e-12
    @test v(prior_from_fit(f; sd = :spread, sd_floor = 1.0)[1].prior_sd) == ones(n)
    @test v(prior_from_fit(f; sd = 0.3)[1].prior_sd) == fill(0.3, n)
    # a projection of five-year periods on a yearly history: rates and the kept sd five times
    r5 = prior_from_fit(f; period = 5)
    @test v(r5[1].prior) ≈ 5 .* v(h[1].prior) rtol = 1e-14
    @test v(r5[1].prior_sd) ≈ fill(1.0, n)
    @test r5.table.scaled ≈ r5.table.value .* 5 rtol = 1e-14
    @test v(prior_from_fit(f; period = 5, sd_scaling = :sqrt)[1].prior_sd) ≈
          fill(0.2 * sqrt(5), n)
    @test v(prior_from_fit(f; period = 2, history_period = 4, sd = 0.3)[1].prior_sd) ==
          fill(0.3, n)
    bd = hu_design(Instrument(driver = :phil, region = A, lower = -0.01, upper = 0.05,
                              prior = 0.0, label = "bounded"))
    hb = prior_from_fit(hu_fit(bd, fill(0.02, n), HU_DYN); period = 2)
    b2 = hb[1]
    @test (b2.lower, b2.upper) == (-0.02, 0.1) && hu_v(hb, 1, b2.prior) ≈ fill(0.04, n)
    # groups: one rate a group; mean zero: the priors keep their weighted mean at zero
    gs = [J[1:2], J[3:end]]
    dg = hu_design(Instrument(driver = :phil, region = A, groups = gs, label = "groups"))
    hg = prior_from_fit(hu_fit(dg, [0.01, 0.03], HU_DYN))
    @test hu_v(hg, 1, hg[1].prior) ≈ [0.01, 0.03] && hg[1].groups == gs && nrow(hg.table) == 2
    @test hg.table.key == ["$(J[1]) and 1 more", "$(J[3]) and $(length(J) - 3) more"]
    mz = Instrument(driver = :phil, region = A, across = :mean_zero, weights = :value,
                    label = "contrasts")
    dz = hu_design(mz)
    hz = prior_from_fit(hu_fit(dz, [0.01 * k for k in 1:(n - 1)], HU_DYN))
    e = dz.E * [0.01 * k for k in 1:(n - 1)]
    @test hu_v(hz, 1, hz[1].prior) ≈ e rtol = 1e-14
    @test hz[1].weights === :value
    @test hu_design(hz...).e0 ≈ e rtol = 1e-14
    for (kw, m) in (((sd = :wide,), "give :keep, :spread or a positive number"),
                    ((sd_floor = 0,), "sd_floor = 0"), ((period = -1,), "period = -1"),
                    ((history_period = Inf,), "history_period = Inf"))
        @test occursin(m, something(hu_msg(() -> prior_from_fit(f; kw...)), "none"))
    end
    for (w, v) in ((:rate, :median), (:profile, :step), (:sd_scaling, :log), (:source, :user))
        @test hu_msg(() -> prior_from_fit(f; w => v)) == hu_unknown("prior_from_fit", w, v,
            w === :profile ? BASELINE_VALUES.profile : PRIOR_FROM_FIT_VALUES[w])
    end
end

@testset "prior_from_fit: the driver's own growth, and additive increments in their units" begin
    A = HU_R[1]
    dyn = dynoff(n_periods = 5, sector_accounts = true, phil = (s, t) -> 1.01^(t - 1))
    ds = hu_design(Instrument(driver = :phil, region = A, label = "phil"); dyn)
    n = length(ds.blocks[1].keys)
    f = hu_fit(ds, fill(0.02, n), dyn)
    hd, hi = prior_from_fit(f; source = :driver), prior_from_fit(f)
    @test hu_v(hd, 1, hd[1].prior) ≈ fill(0.02 + log(1.01), n) rtol = 1e-13
    @test hu_v(hi, 1, hi[1].prior) ≈ fill(0.02, n) rtol = 1e-14
    dy1 = dynoff(n_periods = 5, phil = (s, t) -> s == HU_D.sectors[1] ? 1.01^(t - 1) : 1.0)
    dc = hu_design(Instrument(driver = :phil, region = A, across = :common, label = "c"); dyn = dy1)
    @test occursin("the user's paths of \"c\" grow apart", hu_msg(() ->
        prior_from_fit(hu_fit(dc, [0.02], dy1); source = :driver)))
    dg = hu_design(Instrument(driver = :gross, region = A, across = :common, label = "gross"); dyn)
    @test occursin("the user's paths of \"gross\" grow apart", hu_msg(() ->
        prior_from_fit(hu_fit(dg, [0.02], dyn); source = :driver)))
    @test prior_from_fit(hu_fit(dg, [0.02], dynoff(n_periods = 5)); source = :driver)[1].prior ≈
          0.02 rtol = 1e-14
    mm = build(HU_D, ModelOptions(fiscal_instrument = :lump_sum, payroll_tax = 0.1,
                                  fiscal = :deficit, public_agents = :regional,
                                  baseline_scale = true))
    da = hu_design(Instrument(driver = :payroll_tax, region = A, profile = :free,
                              label = "payroll"); mm)
    g = [0.001, 0.002, 0.004, 0.003]
    fa = hu_fit(da, g, HU_DYN)
    ha = prior_from_fit(fa; rate = :last, period = 2)
    @test hu_v(ha, 1, ha[1].prior) ≈ [0.006] rtol = 1e-14
    @test ha.table.unit[1] == "increment per period, in \
        units of the rate"
    hm = prior_from_fit(fa)
    @test hu_v(hm, 1, hm[1].prior) ≈ [sum(g) / 4] rtol = 1e-14
    @test hu_design(ha...; mm).e0 ≈ fill(0.006, 4) rtol = 1e-14
    # an additive driver's own path: its step per period in the instrument's unit, added
    @test hu_v(hm, 1, prior_from_fit(fa; source = :driver)[1].prior) ≈ [sum(g) / 4] rtol = 1e-14
    dp = dynoff(n_periods = 5, sector_accounts = true,
                payroll_tax = (r, t) -> 0.1 + 0.002 * (t - 1) + 0.0005 * (t - 1)^2)
    fp = hu_fit(hu_design(Instrument(driver = :payroll_tax, region = A, profile = :free,
                                     label = "payroll"); mm, dyn = dp), g, dp)
    up = [0.002 + 0.0005 * (2t - 3) for t in 2:5]
    hp = prior_from_fit(fp; source = :driver, rate = :last)
    @test hu_v(hp, 1, hp[1].prior) ≈ [g[end] + up[end]] rtol = 1e-12
    # on a riding driver the path is read on its scale index: the user's, or the frame's
    ud(a, t) = 2e4 * t
    mb = build(HU_D, ModelOptions(fiscal_instrument = :lump_sum, fiscal = :balanced,
                                  public_agents = :regional, baseline_scale = true))
    for (frame, sc) in ((:none, (r, t) -> 1.03^(t - 1)), (:linked, (r, t) -> 1.0))
        dd = dynoff(n_periods = 5, sector_accounts = true, scale = sc, gdef_path = ud)
        ins = Instrument(driver = :deficit, region = A, profile = :free, label = "deficit")
        bd = baseline_design(BaselineSpec(instruments = [ins], uncertainty = :none, frame = frame,
                                          targets = [Target(readout = readout(:regional, :gdp;
                                                                              region = A),
                                                            periods = [5], values = 1.0)]),
                             mb, dd)
        blk = bd.blocks[1]
        @test blk.form === :additive && blk.ride !== nothing
        fd = hu_fit(bd, g, dd)
        hdd = prior_from_fit(fd; source = :driver)
        # the step read off the driven path the fit runs, through the package's own shift
        w = baseline_dyn(bd, dd, fd.p)
        k = blk.fkeys[1][1]
        vv(t) = w.gdef_path(k..., t) / w.scale(A, t)
        want = sum((vv(t) - vv(t - 1)) / blk.units[1] for t in 2:5) / 4
        @test hu_v(hdd, 1, hdd[1].prior) ≈ [want] rtol = 1e-10
        @test abs(want - sum(g) / 4) > 1e-4
    end
    # a share of GDP: the user's share path, read in the share's own unit
    ds = dynoff(n_periods = 5, sector_accounts = true, gdef_share = (r, t) -> 0.001 * (t - 1))
    ins = Instrument(driver = :deficit, region = A, profile = :free, unit = :gdp_lagged,
                     label = "deficit")
    bs = baseline_design(BaselineSpec(instruments = [ins], uncertainty = :none,
                                      targets = [Target(readout = readout(:regional, :gdp;
                                                                          region = A),
                                                        periods = [5], values = 1.0)]), mb, ds)
    hs = prior_from_fit(hu_fit(bs, g, ds); source = :driver)
    @test hu_v(hs, 1, hs[1].prior) ≈ [sum(g) / 4 + 0.001] rtol = 1e-12
end

# the small table with the consumer-tax take split over final use: public wedges above zero
const HU_DF = test_warns(() -> load_data(datadir("example_small"); consumer_tax_split = :final_use),
                        r"^consumer_tax_split = :final_use: no product-tax split for RegionA; ";
                        allow = LOAD_NOTES)

@testset "targets_from_data: the ratio families, on GDP or absorption, and what they assume" begin
    fs = [:labour_share, :investment_share, :government_share, :trade_shares]
    h = targets_from_data(HU_D, HU_D1; years = 2, families = fs, level = :regional)
    @test length(h) == 5 * length(HU_R) && all(h.table.kind .=== :observed)
    d, ri = HU_DF, 2
    J, r = hu_sec(ri), HU_R[ri]
    @test d.tg0[ri] > 0 && d.ti0[ri] > 0
    y = sum((d.l0 .+ d.kd0 .+ d.tax0)[J]) + d.ctax0[ri]
    pos(v, m) = sum(x for x in v[:, ri] if x > 0) + m[ri]
    g = sum(d.gov_r[:, ri]) + d.m_g0[ri] + d.tg0[ri] / (1 - d.tg0[ri]) * pos(d.gov_r, d.m_g0)
    i = sum(d.inv_r[:, ri]) + d.m_i0[ri] + d.ti0[ri] / (1 - d.ti0[ri]) * pos(d.inv_r, d.m_i0)
    n = sum(d.invnt_r[:, ri]) + d.m_n0[ri]
    for (so, den) in ((:gdp, y), (:absorption, d.c0_r[ri] + g + i + n))
        t = targets_from_data(d, d; years = 1, families = fs, share_of = so,
                              level = :regional).table
        at(f) = t.base[(t.family .=== f) .& occursin.(r, t.label)]
        @test at(:investment_share) ≈ [i / den] rtol = 1e-14
        @test at(:government_share) ≈ [g / den] rtol = 1e-14
        @test at(:labour_share) ≈ [sum(d.l0[J]) / y] rtol = 1e-14
        @test length(at(:trade_shares)) == 2
    end
    # the market product holds the public wedges once, in the consumer-tax take
    @test _hs_gdp(d, ri, :market) ≈ y rtol = 1e-15
    @test _hs_gdp(d, ri, :factor_cost) ≈ sum((d.l0 .+ d.kd0)[J]) rtol = 1e-15
    a(f; kw...) = targets_from_data(HU_D, HU_D1; years = 2, families = [f], level = :regional,
                                    kw...)[1].assumes
    # every value reads period 1 as the base table
    po = (period_one = :base_table,)
    mk = (gdp_valuation = :market, tax_attribution = :consuming, po...)
    @test a(:labour_share) == mk && a(:trade_shares) == mk && a(:investment_share) == mk
    @test a(:gdp; deflator = 1.0) == mk
    @test a(:labour_share; valuation = :factor_cost) == (gdp_valuation = :factor_cost, po...)
    @test a(:government_share; share_of = :absorption) == po
    @test a(:value_added_shares; valuation = :factor_cost) == (gdp_valuation = :factor_cost,
                                                               po...)
    @test a(:output_shares) == po && a(:co2) == po
    @test h.table.assumes[1] == "gdp_valuation = :market, tax_attribution = :consuming, \
                                 period_one = :base_table"
    @test hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2, families = fs,
        share_of = :output)) == "targets_from_data: unknown share_of :output; pick from :gdp, \
        :absorption"
end

@testset "targets_from_data: the ratio families at the system's level, and the level chosen" begin
    fs = [:labour_share, :investment_share, :government_share, :trade_shares]
    f3 = fs[1:3]
    mr = build(HU_D, ModelOptions(public_agents = :regional, baseline_scale = true))
    lv(h) = [occursin(", world", l) ? :aggregate : :regional for l in h.table.label]
    fam(h, f) = lv(h)[h.table.family .=== f]
    # :auto: the system's level for public and trade columns, unless the build records regions
    for (m, want) in ((nothing, :aggregate), (HU_MM, :aggregate), (mr, :regional))
        h = m === nothing ? targets_from_data(HU_D, HU_D1; years = 2, families = f3) :
            targets_from_data(HU_D, HU_D1, m; years = 2, families = f3)
        @test all(==(:regional), fam(h, :labour_share))
        @test all(==(want), fam(h, :investment_share)) && all(==(want), fam(h, :government_share))
    end
    # example_small's rest of the world is a model region: the system trades nothing outside it
    h = targets_from_data(HU_D, HU_D1; years = 2, families = f3, level = :aggregate)
    @test length(h) == 3 && all(h.table.kind .=== :observed)
    way = "the system trades nothing outside the model's regions in both tables; read trade \
        per region, by level = :regional, " * "or by level = :auto on a build with public_agents = \
        :regional, or give tables whose rest of the world lies outside the model's regions"
    @test hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2, families = [:trade_shares],
                                         level = :aggregate)) == "targets_from_data: trade_shares \
        reads nothing in these tables: $way; drop it, or give tables that carry it"
    # each way round reads the trade rows
    tr(h) = h.table.kind[h.table.family .=== :trade_shares]
    @test all(==(:observed), tr(targets_from_data(HU_D, HU_D1; years = 2,
                                                  families = [:trade_shares], level = :regional)))
    @test all(==(:observed), tr(targets_from_data(HU_D, HU_D1, mr; years = 2,
                                                  families = [:trade_shares])))
    # the system's values: sums of the regions', its trade only across its outer border
    d = HU_DF
    so = load_data(datadir("small_open"))
    for dd in (d, so), sh in (:gdp, :absorption), val in (:market, :factor_cost)
        R = eachindex(dd.regions)
        y = sum(_hs_gdp(dd, ri, val) for ri in R)
        sp = [sum(_hs_spend(dd, ri)[k] for ri in R) for k in 1:4]
        den = sh === :gdp ? y : sum(sp)
        t = targets_from_data(dd, dd; years = 1, families = dd === so ? fs : f3, share_of = sh,
                              valuation = val, level = :aggregate).table
        at(f) = t.base[t.family .=== f]
        @test at(:labour_share) ≈ [sum(dd.l0) / y] rtol = 1e-14
        @test at(:investment_share) ≈ [sp[3] / den] rtol = 1e-14
        @test at(:government_share) ≈ [sp[2] / den] rtol = 1e-14
        x = sum(v for v in dd.exp0 if v > 0; init = 0.0)
        m = sum(dd.imp0) + sum(dd.m_c0 .+ dd.m_g0 .+ dd.m_i0 .+ dd.m_n0)
        x > 0 && @test at(:trade_shares) ≈ [x / y, m / y] rtol = 1e-14
        dd === so && @test all(t.kind[t.family .=== :trade_shares] .=== :observed)
    end
    @test sum(v for v in so.exp0 if v > 0) > 0
    # a negative export cell has no counterpart in the run, whose rest of the world buys none
    sx = _with(so; exp0 = [-1.0; so.exp0[2:end]])
    tx(a, b; kw...) = hu_msg(() -> targets_from_data(a, b; years = 1, families = [:trade_shares],
                                                     kw...))
    for (a, b, nm) in ((so, sx, "later"), (sx, so, "base")), lev in (:aggregate, :regional)
        @test tx(a, b; level = lev) == "targets_from_data: the $nm table exports \
            $(so.sectors[1]) at -1.0, and the model's rest of the world buys a sector's exports \
            only where positive; net the cell against the sector's imports, or leave \
            trade_shares out"
    end
    @test tx(so, sx; level = :regional, regions = so.regions[2]) === nothing
    a(f; kw...) = targets_from_data(HU_D, HU_D1; years = 2, families = [f], level = :aggregate,
                                    kw...)[1].assumes
    po = (period_one = :base_table,)
    @test a(:investment_share) == (gdp_valuation = :market, po...)
    @test a(:labour_share; valuation = :factor_cost) == (gdp_valuation = :factor_cost, po...)
    @test a(:government_share; share_of = :absorption) == po
    # the regional level on a build of national agents is refused naming both ways out
    m = hu_msg(() -> targets_from_data(HU_D, HU_D1, HU_MM; years = 2,
        families = [:government_share], level = :regional))
    @test startswith(m, "targets_from_data: government_share at level = :regional reads each \
        region's public or trade columns, which this build's national agents do not record; ")
    @test endswith(m, "; build with ModelOptions(public_agents = :regional), or set level = \
        :aggregate")
    @test length(targets_from_data(HU_D, HU_D1, HU_MM; years = 2, families = [:labour_share],
                                   level = :regional)) == length(HU_R)
    @test hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2, families = fs,
        level = :nation)) == "targets_from_data: unknown level :nation; pick from :auto, \
        :regional, :aggregate"
    @test occursin("give the MacroModel the targets are for", hu_msg(() ->
        targets_from_data(HU_D, HU_D1, 3; years = 2)))
    # the level leaves the other families as they are
    o(; kw...) = targets_from_data(HU_D, HU_D1; years = 2, families = [:output_shares, :co2],
                                   kw...).table
    @test isequal(o(), o(level = :aggregate)) && isequal(o(), o(level = :regional))
    # every row of the table carries its family's name first, a skipped one too
    v = targets_from_data(HU_D, HU_D1; years = 2, families = [:value_added_shares]).table
    @test all(startswith.(v.label, "value_added_shares: ")) && any(v.kind .=== :skipped)
    # a deflator by region deflates each of that region's sectors in :output
    byr = Dict(r => 1.0 + 0.1 * ri for (ri, r) in enumerate(HU_R))
    w = targets_from_data(HU_D, HU_D1; years = 2, families = [:output], deflator = byr).table
    @test w.value ≈ HU_G ./ [byr[HU_R[HU_D.region_of[j]]] for j in eachindex(HU_D.sectors)]
end

@testset "a target's assumptions: the design and hindcast refuse a run that differs" begin
    h = targets_from_data(HU_D, HU_D1; years = 2, families = [:labour_share])
    mm = build(HU_D, ModelOptions(public_agents = :regional, baseline_scale = true))
    ins = [Instrument(driver = :gross, region = HU_R, across = :common)]
    sp = BaselineSpec(instruments = ins, targets = collect(h), uncertainty = :none)
    dy(; kw...) = dynoff(; n_periods = 3, sector_accounts = true, report_detail = :extended,
                         kw...)
    @test baseline_design(sp, mm, dy()) isa BaselineDesign
    lab = "target \"labour_share: compensation_nominal, $(HU_R[1]) / gdp_nominal, $(HU_R[1])\": "
    @test hu_msg(() -> baseline_design(sp, mm, dy(gdp_valuation = :factor_cost))) == lab *
        "its values assume gdp_valuation = :market, and this run has gdp_valuation = \
        :factor_cost; run with gdp_valuation = :market, or give values read under :factor_cost"
    @test occursin("its values assume tax_attribution = :consuming, and this run has \
        tax_attribution = :producing; run with tax_attribution = :consuming", hu_msg(() ->
        baseline_design(sp, mm, dy(tax_attribution = :producing))))
    # held out, a target is a watch, so hindcast checks it before any run
    hs = BaselineSpec(instruments = ins, uncertainty = :none,
                      targets = [collect(h); Target(readout = readout(:regional, :co2;
                                 region = HU_R[1]), periods = [3], values = 1.0, label = "co2")])
    @test occursin("its values assume gdp_valuation = :market", hu_msg(() ->
        hindcast(mm, dy(gdp_valuation = :factor_cost), hs; hold_out = :labour_share)))
    bad = BaselineSpec(instruments = ins, uncertainty = :none,
                       targets = [Target(readout = readout(:regional, :co2; region = HU_R[1]),
                                         periods = [3], values = 1.0, assumes = (vat = 1,))])
    @test occursin("it assumes vat, which is no DynOptions or ModelOptions field", hu_msg(() ->
        baseline_design(bad, mm, dy())))
    ok = BaselineSpec(instruments = ins, uncertainty = :none,
                      targets = [Target(readout = readout(:regional, :co2; region = HU_R[1]),
                                        periods = [3], values = 1.0,
                                        assumes = (public_agents = :regional,))])
    @test baseline_design(ok, mm, dy()) isa BaselineDesign
end

@testset "prior_from_fit on a projection build: keys mapped by name, never by order" begin
    A = HU_R[1]
    J = hu_sec(1)
    # each build's own inert key: a sector whose capital is booked as labour
    noK(j) = _with(HU_D; l0 = HU_D.l0 .+ (eachindex(HU_D.l0) .== j) .* HU_D.kd0,
                   kd0 = HU_D.kd0 .* (eachindex(HU_D.kd0) .!= j))
    j1, j2 = J[1], J[2]
    s1, s2 = HU_D.sectors[j1], HU_D.sectors[j2]
    mh = build(noK(j1), ModelOptions(baseline_scale = true))
    mp = build(noK(j2), ModelOptions(baseline_scale = true))
    ins = Instrument(driver = :phik, region = A, label = "phik")
    dh = hu_design(ins; mm = mh)
    ks = [k[1] for k in dh.blocks[1].keys]
    @test !(s1 in ks) && s2 in ks
    n = length(ks)
    p = [0.001 * k for k in 1:n]
    f = hu_fit(dh, p, HU_DYN)
    byk = Dict(zip(ks, p))
    h = prior_from_fit(f, mp)
    pr = h[1].prior
    @test pr isa AbstractDict && !haskey(pr, s2) && pr[s1] == 0.0
    @test all(pr[k] ≈ byk[k] for k in ks if k != s2)
    t = h.table
    @test t.note[t.key .== s1] == ["added: the instrument's own prior"]
    @test t.note[t.key .== s2] == ["the projection does not move it: dropped"]
    dp = hu_design(h...; mm = mp)
    pk = [k[1] for k in dp.blocks[1].keys]
    @test dp.e0 ≈ [pr[k] for k in pk] rtol = 1e-15
    # read without the projection build, the priors name the fit's keys, which the design checks
    @test occursin("prior is given by key name, and has no value for $s1, and names $s2, which \
        this build does not move; give one value per key it moves, or read the priors with \
        prior_from_fit(fit, mm) on this build", hu_msg(() -> hu_design(prior_from_fit(f)...;
                                                                         mm = mp)))
    @test hu_design(prior_from_fit(f)...; mm = mh).e0 ≈ p rtol = 1e-15
    # a value per key the projection cannot extend to the key it adds is refused
    dv = hu_design(Instrument(driver = :phik, region = A, label = "phik", prior_sd = fill(0.5, n));
                   mm = mh)
    @test occursin("it gives prior_sd per key, and the projection adds $s1, which it has no \
        prior_sd for; give prior_sd as one number", hu_msg(() ->
        prior_from_fit(hu_fit(dv, p, HU_DYN), mp)))
    @test prior_from_fit(hu_fit(dv, p, HU_DYN), mp; sd = 0.2)[1].prior_sd[s1] == 0.2
    # groups lose the keys the projection drops; an added key is a group of its own
    gs = [ks[1:2], ks[3:end]]
    dg = hu_design(Instrument(driver = :phik, region = A, groups = gs, label = "g"); mm = mh)
    hg = prior_from_fit(hu_fit(dg, [0.01, 0.03], HU_DYN), mp)
    @test hg[1].groups == [[(k,) for k in ks[1:2] if k != s2], [(k,) for k in ks[3:end]],
                           [(s1,)]]
    @test hu_v(hg, 1, hg[1].prior) == [0.01, 0.03, 0.0]
    @test occursin("less $s2, which the projection does not move", hg.table.note[1])
    @test hu_design(hg...; mm = mp).e0 ≈ [0.01, 0.03, 0.0] rtol = 1e-15
    # mean zero: the projection's keys weigh the mean anew, the prior re-centred on them
    dz = hu_design(Instrument(driver = :phik, region = A, across = :mean_zero, label = "z");
                   mm = mh)
    hz = prior_from_fit(hu_fit(dz, [0.01 * k for k in 1:(n - 1)], HU_DYN), mp)
    ez = hu_design(hz...; mm = mp).e0
    @test abs(sum(ez)) <= 1e-15 * n && all(occursin.("re-centred", hz.table.note[1:n]))
    # one path for every key: no key to map, the change noted
    dc = hu_design(Instrument(driver = :phik, region = A, across = :common, label = "c");
                   mm = mh)
    hc = prior_from_fit(hu_fit(dc, [0.02], HU_DYN), mp)
    @test hc[1].prior ≈ 0.02 && hc.table.note == ["the projection drops $s2 and adds $s1, \
        under the one prior"]
    @test occursin("give the projection build too", hu_msg(() -> prior_from_fit(f; dyn = HU_DYN)))
end

@testset "targets_from_data under a producing attribution: origin prices or volumes, checked" begin
    R, n, S = length(HU_R), length(HU_D.sectors), HU_D.sectors
    # each origin's goods at one price, so a price by region and one by sector say the same
    pr = Dict(r => 1.0 + 0.05 * ri for (ri, r) in enumerate(HU_R))
    P = [pr[HU_R[HU_D.region_of[i]]] for i in 1:n]
    Q = HU_D.cons0 .* [1.0 + 0.02 * i + 0.03 * x for i in 1:n, x in 1:R]
    d1 = _with(HU_D1; cons0 = Q .* P)
    QR = [sum(Q[hu_sec(ro), x]) for ro in 1:R, x in 1:R]
    fs = [:gdp, :labour_share, :investment_share, :government_share, :trade_shares]
    kc = (years = 2, families = fs, deflator = 1.0, level = :regional)
    tp(; kw...) = targets_from_data(HU_D, d1; merge(kc, (tax_attribution = :producing,),
                                                    values(kw))...)
    a = tp(origin_prices = pr)
    t = a.table
    # by hand: value added, and each buyer's consumer-tax take shared by its origin volumes
    va(d, r) = sum((d.l0 .+ d.kd0 .+ d.tax0)[hu_sec(r)])
    sh(q) = q ./ sum(q; dims = 1)
    y(d, q) = [va(d, r) + sum(d.ctax0[x] * sh(q)[r, x] for x in 1:R) for r in 1:R]
    @test all(HU_D.tg0 .== 0) && all(HU_D.ti0 .== 0)
    g = t[t.family .=== :gdp, :]
    @test g.later ≈ y(d1, QR) rtol = 1e-14
    @test g.base ≈ y(HU_D, [sum(HU_D.cons0[hu_sec(ro), x]) for ro in 1:R, x in 1:R]) rtol = 1e-14
    l = t[t.family .=== :labour_share, :]
    @test l.later ≈ [sum(d1.l0[hu_sec(r)]) for r in 1:R] ./ y(d1, QR) rtol = 1e-14
    # no duty, raised where bought, and no origin composites: what the households' volumes say
    @test all(t.assumes .== "gdp_valuation = :market, tax_attribution = :producing, no tariff, \
                             no import_duty, no cbam_regions, armington in :none, :cell, :auto, \
                             period_one = :base_table")
    @test all(x.assumes == (gdp_valuation = :market, tax_attribution = :producing,
                            HISTORY_PRODUCING..., period_one = :base_table) for x in a)
    # every form of the datum gives the same targets
    byS = Dict(S[i] => P[i] for i in 1:n)
    for kw in ((origin_prices = byS,), (origin_volumes = Q,), (origin_volumes = QR,),
               (origin_prices = pr, origin_volumes = Q), (origin_prices = byS, origin_volumes = QR),
               (origin_prices = Dict(Symbol(k) => v for (k, v) in pr),),
               (origin_volumes = Q .* (1 + 1e-9), origin_prices = pr))
        b = tp(; kw...).table
        @test b.base == t.base
        @test isapprox(b.later, t.later; rtol = 1e-14) && isapprox(b.value, t.value; rtol = 1e-14)
    end
    # one price for every origin: value shares, which miss the volumes'
    v = tp(origin_prices = 1.1).table
    @test v.later[v.family .=== :gdp] ≈ y(d1, [sum(d1.cons0[hu_sec(ro), x]) for ro in 1:R,
                                               x in 1:R]) rtol = 1e-14
    @test maximum(abs, v.later[v.family .=== :gdp] ./ g.later .- 1) > 1e-4
    # refusals naming the fix
    m(; kw...) = something(hu_msg(() -> tp(; kw...)), "none")
    @test m() == "targets_from_data: gdp, labour_share, investment_share, government_share, \
        trade_shares under tax_attribution = :producing move the households' product taxes " *
        "to the regions whose goods carry them, by purchases at base-year prices, which the \
        later table holds at its own prices; give origin_prices, each origin's price in the " *
        "later year over the base year's, or origin_volumes, those purchases at base-year prices"
    @test occursin("origin_prices has no entry for RoW, whose goods the households buy; give \
        one for every region they buy", m(origin_prices = Dict(HU_R[1] => 1.0, HU_R[2] => 1.0)))
    @test occursin("origin_prices has no entry for $(S[end]), whose goods the households buy; \
        give one for every sector they buy", m(origin_prices = Dict(S[i] => 1.0 for i in 1:n - 1)))
    @test occursin("key it by origin region, or by sector", m(origin_prices = Dict(HU_R[1] => 1.0,
                                                                                  S[end] => 1.0)))
    for x in (0.0, -1.0, NaN, Inf, Dict(r => (r == HU_R[2] ? 0.0 : 1.0) for r in HU_R))
        @test occursin("give a positive number, or a Dict of them", m(origin_prices = x))
    end
    @test occursin("origin_volumes is 2 × 2, and the tables have $n sectors and $R regions; \
        give it as $n × $R", m(origin_volumes = ones(2, 2)))
    @test occursin("give a matrix", m(origin_volumes = vec(Q)))
    for x in (-Q, (q = copy(Q); q[1] = NaN; q))
        @test occursin("negative or non-finite", m(origin_volumes = x))
    end
    i = findfirst(>(0), Q)
    q0 = copy(Q)
    q0[i] = 0.0
    @test occursin("origin_volumes has 0.0 for $(S[i[1]]) bought in $(HU_R[i[2]]), whose value in \
        the later table is", m(origin_volumes = q0))
    q1 = copy(Q)
    q1[i] *= 1.01
    @test occursin("apart beyond rounding; give one of them", m(origin_volumes = q1,
                                                                origin_prices = pr))
    @test occursin("RegionA's goods bought in RegionA", m(origin_volumes = QR .* 1.01,
                                                         origin_prices = pr))
    @test m(tax_attribution = :origin) == "targets_from_data: unknown tax_attribution :origin; \
        pick from :consuming, :producing"
    # where nothing reads a region's market product the datum is not read, as a deflator is not
    ch(; kw...) = targets_from_data(HU_D, d1; merge(kc, values(kw))...)
    c(; kw...) = ch(; kw...).table
    @test isequal(c(), c(tax_attribution = :consuming)) && isequal(c(), c(origin_prices = pr))
    @test isequal(c(), c(origin_prices = -1.0, origin_volumes = ones(2, 2)))
    for kw in ((valuation = :factor_cost,), (level = :aggregate,), (share_of = :absorption,))
        fk = haskey(kw, :share_of) ? [:investment_share, :government_share] :
             haskey(kw, :level) ? fs[3:4] : fs
        @test isequal(c(; families = fk, kw...),
                      c(; families = fk, tax_attribution = :producing, kw...))
    end
    @test isequal(c(families = [:output_shares, :co2]),
                  c(families = [:output_shares, :co2], tax_attribution = :producing))
    # the public columns' wedges by the base table's origins, from cells national blocks net
    @test _hs_porig(HU_D, HU_D.gov_r) ≈ sh([sum(HU_D.gov_r[hu_sec(ro), x]) for ro in 1:R,
                                            x in 1:R]) rtol = 1e-15
    gv = copy(HU_D.gov_r)
    gv[1, 2] = -gv[1, 1] / 2
    nb = (opts = ModelOptions(public_agents = :national, national_allocation = :value),)
    @test _hs_origin_cells(gv, :government, nb) == national_cells(gv) != gv
    @test _hs_origin_cells(gv, :government, (opts = ModelOptions(public_agents = :regional),)) ===
          gv
    @test _hs_origin_cells(gv, :government, nothing) === gv
    # a national take shared by the activity's purchases where its agents buy in blocks
    tk = [_hs_wedge(HU_DF.gov_r, HU_DF.m_g0, HU_DF.tg0, x) for x in 1:R]
    s = vec(sum(HU_DF.gov_r; dims = 1)) .+ (has_external(nb.opts) ? HU_DF.m_g0 : 0.0)
    @test _hs_wedges(HU_DF, HU_DF, nb)[1] ≈ sum(tk) .* s ./ sum(s) rtol = 1e-14
    @test _hs_wedges(HU_DF)[1] == tk
    nq = (opts = ModelOptions(public_agents = :national, national_allocation = :quantity,
                              armington = :region),)
    @test !national_blocks(nq.opts, :government)
    @test _hs_wedges(HU_DF, HU_D, nq)[1] ≈ sum(tk) .* HU_D.bhi_r ./ sum(HU_D.bhi_r) rtol = 1e-14
    # a design: the targets' attribution is the run's, or the run is refused naming the fix
    mm = build(HU_D, ModelOptions(public_agents = :regional, baseline_scale = true))
    sp(h) = BaselineSpec(instruments = [Instrument(driver = :gross, region = HU_R,
                                                   across = :common)],
                         targets = collect(h), uncertainty = :none)
    dy(a) = dynoff(n_periods = 3, sector_accounts = true, report_detail = :extended,
                   tax_attribution = a)
    @test baseline_design(sp(a), mm, dy(:producing)) isa BaselineDesign
    @test occursin("its values assume tax_attribution = :producing, and this run has \
        tax_attribution = :consuming; run with tax_attribution = :producing, or give values \
        read under :consuming", hu_msg(() -> baseline_design(sp(a), mm, dy(:consuming))))
    @test endswith(hu_msg(() -> baseline_design(sp(ch(families = [:gdp])), mm, dy(:producing))),
                   "or give values read under :producing, as targets_from_data reads them with \
                   tax_attribution = :producing and origin_prices or origin_volumes")
    # a duty stays where it is bought, which no household datum splits: refused before a run
    TB = Dict((S[i], HU_R[1]) => 0.1 for i in hu_sec(2))
    for (o, want) in (((tariff = TB, armington = :cell), "its values assume no tariff, and this \
                    run has tariff = $(repr(TB)); run without tariff, or give values read under"),
                   ((cbam_regions = HU_R[1:2], carbon = :tax, armington = :cell),
                    "its values assume no cbam_regions, and this run has cbam_regions = \
                    $(repr(HU_R[1:2])); run without cbam_regions"),
                   ((armington = :region,), "its values assume armington is one of :none, :cell, \
                    :auto, and this run has armington = :region; run with one of them"))
        md = build(HU_D, ModelOptions(; public_agents = :regional, baseline_scale = true, o...))
        @test occursin(want, something(hu_msg(() -> baseline_design(sp(a), md, dy(:producing))),
                                       "none"))
        if haskey(o, :tariff)
            # a duty at the benchmark moves period 1 off the base table either way
            @test occursin("its values read period 1 as the base table, and this run moves \
                period 1 off it by tariff on ", something(hu_msg(() -> baseline_design(sp(ch()),
                    md, dy(:consuming))), "none"))
        else
            @test baseline_design(sp(ch()), md, dy(:consuming)) isa BaselineDesign
        end
    end
    # a name both option sets carry is read where the value's type says
    nt = Dict{Tuple{String,String},Float64}()
    @test _bl_assumes("", (tariff = nt,), mm, dy(:consuming)) === nothing
    @test _bl_assumes("", (tariff = nothing,), mm, dy(:consuming)) === nothing
    # an allowed value may be options that hold together, each read on the run
    o = mm.opts
    al(sc) = (armington = (:none, (armington = o.armington, armington_scope = sc)),)
    @test _bl_assumes("", al(o.armington_scope), mm, dy(:consuming)) === nothing
    @test hu_msg(() -> _bl_assumes("", al([:government]), mm, dy(:consuming))) ==
          "its values assume armington is one of :none, (armington = $(repr(o.armington)), \
          armington_scope = [:government]), and this run has armington = \
          $(repr(o.armington)), armington_scope = $(repr(o.armington_scope)); run with one of \
          them, or give values read under $(repr(o.armington))"
    # regional composites the households do not buy through: the build's scope assumed
    ma(sc) = build(HU_D, ModelOptions(public_agents = :regional, baseline_scale = true,
                                      armington = :region, armington_scope = sc))
    mi = ma([:intermediate])
    hr = targets_from_data(HU_D, d1, mi; kc..., tax_attribution = :producing, origin_prices = pr)
    @test all(endswith.(hr.table.assumes, "armington in :none, :cell, :auto, (armington = \
                        :region, armington_scope = [:intermediate]), period_one = :base_table"))
    @test baseline_design(sp(hr), mi, dy(:producing)) isa BaselineDesign
    mcl = build(HU_D, ModelOptions(public_agents = :regional, baseline_scale = true,
                                   armington = :cell))
    @test baseline_design(sp(hr), mcl, dy(:producing)) isa BaselineDesign
    mc = ma([:intermediate, :consumption])
    @test occursin("its values assume armington is one of :none, :cell, :auto, (armington = \
        :region, armington_scope = [:intermediate]), and this run has armington = :region, " *
        "armington_scope = [:intermediate, :consumption]; run with one of them",
                   hu_msg(() -> baseline_design(sp(hr), mc, dy(:producing))))
    # households buying composites take the mix of all the pool's users, read off the table
    hc = targets_from_data(HU_D, d1, mc; kc..., tax_attribution = :producing, origin_prices = pr)
    @test all(endswith.(hc.table.assumes, "(armington = :region, armington_scope = \
                        [:intermediate, :consumption]), period_one = :base_table"))
    @test baseline_design(sp(hc), mc, dy(:producing)) isa BaselineDesign
    q, qc = _hs_pooled("", HU_D, mc, nothing), _hs_by_origin(HU_D, HU_D.cons0)
    @test sum(q; dims = 1) ≈ sum(qc; dims = 1) rtol = 1e-14
    @test !isapprox(q, qc; rtol = 1e-3)
    @test _hs_pooled("", HU_D, ma([:consumption]), nothing) ≈ qc rtol = 1e-14
    @test occursin("origin_volumes gives the households' own origin mix, and under armington = \
        :region they buy composites whose mix pools every user in armington_scope",
                   something(hu_msg(() -> targets_from_data(HU_D, d1, mc; kc...,
                       tax_attribution = :producing, origin_volumes = HU_D.cons0)), "none"))
    # national agents share the public take by a key: where the tables' wedges differ, a note
    hn = targets_from_data(HU_DF, HU_DF, HU_MM; years = 2, families = [:gdp, :labour_share],
                           deflator = 1.0).table
    yb = _hs_gdp_booked(HU_DF, HU_DF, HU_MM, nothing)
    yt = [_hs_gdp(HU_DF, r, :market) for r in 1:R]
    @test hn.base[hn.family .=== :gdp] ≈ yb rtol = 1e-14
    for r in 1:R
        g = round(abs(yt[r] / yb[r] - 1); sigdigits = 3)
        @test all(hn.note[occursin.(HU_R[r], hn.label)] .== "national agents share the public \
            take by their purchases by region; the tables' own regional wedges would move this \
            product by $g")
        @test g > 1e-6
    end
    # untaxed public columns: the build's agents change nothing
    g1(x...) = targets_from_data(HU_D, HU_D1, x...; years = 2, families = [:gdp], deflator = 1.0)
    @test isequal(g1(HU_MM).table, g1().table)
end

@testset "targets_from_data with duties: each user's take kept where bought, checked" begin
    R, S = length(HU_R), HU_D.sectors
    TB = Dict((S[i], HU_R[1]) => 0.0 for i in hu_sec(2))
    mt = build(HU_D, ModelOptions(public_agents = :regional, baseline_scale = true,
                                  armington = :cell, tariff = TB))
    us = [:intermediate, :consumption, :government, :investment]
    @test duty_users(HU_D, mt.opts) == us && isempty(duty_users(HU_D, HU_MM.opts))
    @test duty_users(HU_D, ModelOptions(import_duty = Dict(S[1] => 0.0))) == [:intermediate]
    # a take per user and buying region: the tariff falls on the first region's purchases
    tb = [100.0, 60.0, 8.0, 30.0]
    dt = NamedTuple{Tuple(us)}(Tuple(Dict(r => (r == HU_R[1] ? v : 0.0) for r in HU_R)
                                     for v in tb))
    pr = Dict(r => 1.0 for r in HU_R)
    fs = [:gdp, :labour_share]
    # the later table's public wedges, which hold the duties on public purchases
    d1 = _with(HU_D1; tg0 = fill(0.05, R), ti0 = fill(0.04, R))
    tk(m = mt; kw...) = targets_from_data(HU_D, d1, m; years = 2, families = fs,
                                          deflator = 1.0, tax_attribution = :producing,
                                          origin_prices = pr, kw...)
    h = tk(duty_take = dt)
    t = h.table[h.table.family .=== :gdp, :]
    # by hand: the duties stay with the buyer, the households' take less them moves by origin
    D = zeros(R, 5)
    D[1, 1:4] = tb
    sh(q) = q ./ sum(q; dims = 1)
    g, iv = _hs_porig(HU_D, HU_D.gov_r), _hs_porig(HU_D, HU_D.inv_r)
    wg(d, v, m, t) = [_hs_wedge(getfield(d, v), getfield(d, m), getfield(d, t), x) for x in 1:R]
    y(d, D) = (tg = wg(d, :gov_r, :m_g0, :tg0); ti = wg(d, :inv_r, :m_i0, :ti0);
               hh = d.ctax0 .- tg .- ti .- D[:, 1] .- D[:, 2] .- D[:, 5];
               cq = sh(_hs_by_origin(d, d.cons0));
               [sum((d.l0 .+ d.kd0 .+ d.tax0)[hu_sec(r)]) + sum(D[r, :]) +
                sum(hh[x] * cq[r, x] + (tg[x] - D[x, 3]) * g[r, x] + (ti[x] - D[x, 4]) * iv[r, x]
                    for x in 1:R)
                for r in 1:R])
    @test all(>(0), wg(d1, :gov_r, :m_g0, :tg0) .- D[:, 3])
    @test t.later ≈ y(d1, D) rtol = 1e-14
    # period 1 is the base table, which levies none
    @test t.base ≈ y(HU_D, zero(D)) rtol = 1e-14
    # the targets hold on the build's duties, which their text names
    @test all(x.assumes == (gdp_valuation = :market, tax_attribution = :producing,
                            tariff = TB, import_duty = Dict{String,Float64}(),
                            cbam_regions = String[], armington = (:none, :cell, :auto),
                            period_one = :base_table)
              for x in h)
    @test all(h.table.assumes .== "gdp_valuation = :market, tax_attribution = :producing, \
                                   tariff = $(repr(TB)), no import_duty, no cbam_regions, \
                                   armington in :none, :cell, :auto, period_one = :base_table")
    # Symbol keys, and users the build does not levy at 0, read alike
    dz = merge(map(v -> Dict(Symbol(k) => x for (k, x) in v), dt),
               (inventory = Dict(r => 0.0 for r in HU_R),))
    @test isequal(tk(duty_take = dz).table, h.table)
    # refusals naming the fix
    m(x...; kw...) = something(hu_msg(() -> tk(x...; kw...)), "none")
    @test m() == "targets_from_data: gdp, labour_share under tax_attribution = :producing move \
        the households' product taxes to the regions whose goods carry them, by purchases at " *
        "base-year prices, and this build's duties stay where they are bought; give duty_take, \
        the later year's duties by user (intermediate, consumption, government, investment), \
        each a Dict by buying region"
    @test occursin("duty_take is a Dict{String, Float64}; give a NamedTuple by user",
                   m(duty_take = dt.consumption))
    @test occursin("duty_take names imports, not a user; name users of intermediate, \
        consumption, government, investment, inventory", m(duty_take = merge(dt, (imports = 1,))))
    @test occursin("duty_take has no investment, whose purchases this build levies a duty on; \
        give each of intermediate, consumption, government, investment, 0 where none",
                   m(duty_take = Base.structdiff(dt, (investment = 0,))))
    @test occursin("duty_take.government is a Float64; give a Dict by buying region",
                   m(duty_take = merge(dt, (government = 8.0,))))
    @test occursin("duty_take.government names Atlantis, not a region of the tables",
                   m(duty_take = merge(dt, (government = merge(dt.government,
                                                               Dict("Atlantis" => 0.0)),))))
    for ps in (["Mars" => 0.0, "Atlantis" => 0.0], ["Atlantis" => 0.0, "Mars" => 0.0])
        @test m(duty_take = merge(dt, (government = merge(dt.government, Dict(ps)),))) ==
              "targets_from_data: duty_take.government names Atlantis, Mars, not a region of the \
              tables; key it by the regions $(join(HU_R, ", "))"
        @test m(duty_take = dt, origin_prices = Dict(ps)) == "targets_from_data: origin_prices \
            is keyed by Atlantis, Mars; key it by origin region, or by sector, as named in the \
            table"
    end
    @test occursin("duty_take.government has no entry for RoW; give one for every region, 0 \
        where none", m(duty_take = merge(dt, (government = Dict(HU_R[1] => 8.0,
                                                                HU_R[2] => 0.0),))))
    for v in (NaN, Inf, "8")
        @test occursin("duty_take.government for $(HU_R[2]) is $(repr(v)); give a finite number",
                       m(duty_take = merge(dt, (government = merge(dt.government,
                                                                   Dict(HU_R[2] => v)),))))
    end
    @test occursin("duty_take.inventory is not 0, and this build levies no duty on its \
        purchases; give 0, or the build with the duty",
                   m(duty_take = merge(dt, (inventory = Dict(r => 1.0 for r in HU_R),))))
    @test occursin("duty_take.consumption is not 0, and this build levies no duty",
                   m(HU_MM; duty_take = (consumption = Dict(r => 1.0 for r in HU_R),)))
    # a take short of the duties it holds, by user and region, the table's convention named
    huge(u, r = 2) = merge(dt, NamedTuple{(u,)}((Dict(x => (x == HU_R[r] ? 1e12 : 0.0)
                                                    for x in HU_R),)))
    for (u, w, c) in ((:intermediate, "consumer-tax take less the public wedges", "the duties on \
                       intermediate, household and inventory purchases in ctax0"),
                      (:consumption, "consumer-tax take less the public wedges", "the duties on \
                       intermediate, household and inventory purchases in ctax0"),
                      (:government, "government column's wedge", "the duty on government \
                       purchases in tg0"),
                      (:investment, "investment column's wedge", "the duty on investment \
                       purchases in ti0"))
        @test occursin(Regex("^targets_from_data: the later table's $w in $(HU_R[2]) is \\S+, \
            short of the 1.0e12 of duties duty_take places there; a table holds $c, so give a \
            table whose take holds them, or the duties of this one\$"), m(duty_take = huge(u)))
    end
    # a subsidy, a negative duty the build admits, is a negative take
    Dn = copy(D)
    Dn[1, 2] = -40.0
    dn2 = merge(dt, (consumption = Dict(r => (r == HU_R[1] ? -40.0 : 0.0) for r in HU_R),))
    hn2 = tk(duty_take = dn2).table
    @test hn2[hn2.family .=== :gdp, :later] ≈ y(d1, Dn) rtol = 1e-14
    @test occursin("duty_take places duties by the users a build levies them on; pass the build",
                   something(hu_msg(() -> targets_from_data(HU_D, HU_D1; years = 2,
                       families = fs, deflator = 1.0, level = :regional,
                       tax_attribution = :producing, origin_prices = pr, duty_take = dt)), "none"))
    mb = build(HU_D, ModelOptions(mt.opts; tariff = Dict(k => 0.1 for k in keys(TB))))
    @test occursin("this build levies $(join(sort!(repr.(collect(keys(TB)))), ", ")) at the \
        benchmark, so period 1 is not the base table; declare the duties at 0 and raise them \
        from period 2 by DynOptions.tariff or import_duty", m(mb; duty_take = dt))
    # under either attribution, whatever the families read
    for kw in ((;), (families = [:co2],), (valuation = :factor_cost,))
        @test occursin("at the benchmark, so period 1 is not the base table",
                       something(hu_msg(() -> targets_from_data(HU_D, HU_D1, mb; years = 2,
                                                                deflator = 1.0, kw...)), "none"))
    end
    # a duty-free build read with zeros, or no family reading the product: not read
    @test isequal(tk(HU_MM; duty_take = map(v -> Dict(r => 0.0 for r in HU_R), dt)).table,
                  tk(HU_MM).table)
    cn(; kw...) = targets_from_data(HU_D, HU_D1, mt; years = 2, families = fs, deflator = 1.0,
                                    kw...).table
    @test isequal(cn(), cn(duty_take = 1)) && isequal(cn(valuation = :factor_cost),
                                                      cn(valuation = :factor_cost, duty_take = 1))
    @test isequal(tk(families = [:output_shares]).table,
                  tk(families = [:output_shares], duty_take = 1).table)
    # national agents share their product tax by a key, a duty on public purchases kept apart
    mn = build(HU_DF, ModelOptions(baseline_scale = true, armington = :cell, tariff = TB))
    @test national_blocks(mn.opts, :government)
    hn(; kw...) = targets_from_data(HU_DF, HU_DF, mn; years = 2, families = fs, deflator = 1.0,
                                    kw...)
    @test occursin("gdp, labour_share under national agents share their product tax by a key, \
        and this build's duty on public purchases stays where it is bought; give duty_take",
                   something(hu_msg(hn), "none"))
    dn = map(v -> Dict(r => 0.0 for r in HU_R), dt)
    z = hn(duty_take = dn)
    @test z.table.base == targets_from_data(HU_DF, HU_DF, HU_MM; years = 2, families = fs,
                                            deflator = 1.0).table.base
    @test all(x.assumes.tariff == TB for x in z)
    # a duty on public purchases moves the key: the national rate falls on it too
    D = zeros(R, 5)
    D[1, 3] = 50.0
    tw = [_hs_wedge(HU_DF.gov_r, HU_DF.m_g0, HU_DF.tg0, x) for x in 1:R]
    s = vec(sum(national_cells(HU_DF.gov_r); dims = 1)) .+ D[:, 3] .+
        (has_external(mn.opts) ? national_imports(HU_DF.m_g0) : 0.0)
    @test _hs_wedges(HU_DF, HU_DF, mn, D)[1] ≈ (sum(tw) - 50.0) .* s ./ sum(s) rtol = 1e-14
    @test _hs_wedges(HU_DF, HU_DF, nothing, D)[1] == tw .- D[:, 3]
end

@testset "targets_from_data: period 1 read as the base table, a run moving it refused" begin
    S = HU_D.sectors
    TB = Dict((S[i], HU_R[1]) => 0.0 for i in hu_sec(2))
    m = build(HU_D, ModelOptions(baseline_scale = true, carbon = :tax, carbon_hh = true,
                                 armington = :cell, tariff = TB, payroll_tax = 0.1,
                                 capital_tax = 0.1, cbam_regions = HU_R[1:2]))
    h = targets_from_data(HU_D, HU_D1, m; years = 2, families = [:gdp, :co2], deflator = 1.0)
    @test all(x.assumes.period_one === :base_table for x in h)
    @test all(endswith.(h.table.assumes, "period_one = :base_table"))
    sp = BaselineSpec(instruments = [Instrument(driver = :gross, region = r) for r in HU_R],
                      targets = h, uncertainty = :none)
    dy(; kw...) = dynoff(; n_periods = 3, sector_accounts = true, report_detail = :extended, kw...)
    msg(; kw...) = hu_msg(() -> baseline_design(sp, m, dy(; kw...)))
    # paths from period 2, or at the benchmark's value in period 1, leave it the table
    @test msg() === nothing
    @test msg(tariff = (s, r, t) -> t >= 2 ? 0.1 : 0.0, carbon_price = (s, t) -> t >= 2 ? 1.0 : 0.0,
              payroll_tax = (r, t) -> t >= 2 ? 0.2 : 0.1, capital_tax = (r, t) -> 0.1) === nothing
    k = repr(first(sort!(collect(keys(TB)))))
    for (kw, why) in (((tariff = (s, r, t) -> 0.1,), "tariff on $k at 0.1"),
                      ((carbon_price = (s, t) -> 1.0,), "carbon_price on $(S[1])"),
                      ((carbon_price_hh = (r, t) -> 1.0,), "carbon_price_hh in $(HU_R[1])"),
                      ((cbam_price = t -> 1.0,), "cbam_price at 1.0"),
                      ((payroll_tax = (r, t) -> 0.2,), "payroll_tax in $(HU_R[1]) at 0.2"),
                      ((capital_tax = (r, t) -> 0.2,), "capital_tax in $(HU_R[1]) at 0.2"))
        @test startswith(something(msg(; kw...), "none"), "target \"$(h[1].label)\": its \
            values read period 1 as the base table, and this run moves period 1 off it by $why")
    end
    @test endswith(msg(tariff = (s, r, t) -> 0.1), "; declare a duty at 0 and raise it from \
        period 2, and start each such path at its benchmark value")
    # the paths period 1 applies are the ones the check reads
    @test Set(PERIOD_ONE_DRIVERS) == Set([:payroll_tax, :capital_tax, :carbon_price,
                                          :carbon_price_hh, :tariff, :import_duty, :cbam_price])
    # other paths apply from period 2, period 1 at the benchmark
    @test msg(phil = (s, t) -> 0.9, epsilon = (r, t) -> 0.2, lref = (r, t) -> 1.1) === nothing
    # a target assuming another period 1 is refused
    tg = Target(h[1]; assumes = (period_one = :later,))
    @test occursin("it assumes period_one = :later; give :base_table",
                   something(hu_msg(() -> baseline_design(_bs_spec(sp; targets = [tg]), m, dy())),
                             "none"))
end
