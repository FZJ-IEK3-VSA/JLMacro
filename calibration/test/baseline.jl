@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

const BL_D = load_data(datadir("example_small"))
const BL_A, BL_B = BL_D.regions[1], BL_D.regions[2]
const BL_EG = BL_D.sectors[1:2]
# a demand shock and a productivity cut in the first region, so prices and quantities move
const BL_DYN = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
    phil = (s, t) -> t >= 2 && startswith(s, BL_A * ":") ? 0.95 : 1.0, sector_accounts = true,
    report_detail = :extended, agg_units = :level, energy_goods = BL_EG)
const BL_MM = build(BL_D, ModelOptions(skills = true))
const BL_RES = run_dynamics(BL_MM, BL_DYN)
const BL_D0 = dynoff(n_periods = 2)
const BL_MM0 = build(BL_D, ModelOptions())
const BL_RES0 = run_dynamics(BL_MM0, BL_D0)
const BL_T = 1:4

"Column c of frame df summed over the rows whose key `key` is in `ks`, period by period."
bl_sum(df, key, ks, c) = [sum(df[(df.period .== t) .& in.(df[!, key], Ref(ks)), c]) for t in BL_T]
bl_val(ro) = readout_values(ro, BL_RES, BL_MM, BL_DYN)
"The refusal message of f, or nothing."
bl_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end
bl_refuses(f, frag) = (m = bl_msg(f); m !== nothing && occursin(frag, m))
bl_check(ro, frag; mm = BL_MM, dyn = BL_DYN) = bl_refuses(() -> check_readout(ro, mm, dyn), frag)

@testset "column readouts read the frames" begin
    r, s, k = BL_RES.regional, BL_RES.sectoral, BL_RES.skill
    @test bl_val(readout(:agg, :gdp)) == BL_RES.agg.gdp
    @test bl_val(readout(:regional, :gdp; region = BL_A)) == r.gdp[r.region .== BL_A]
    @test bl_val(readout(:regional, :wage; region = [BL_B])) == r.wage[r.region .== BL_B]
    @test bl_val(readout(:regional, :co2; region = [BL_A, BL_B])) ≈
          bl_sum(r, :region, [BL_A, BL_B], :co2) rtol = 1e-14
    @test bl_val(readout(:regional, :gdp; region = :all)) ≈
          bl_sum(r, :region, BL_D.regions, :gdp) rtol = 1e-14
    j = BL_D.sectors[3]
    @test bl_val(readout(:sectoral, :output; sector = j)) == s.output[s.sector .== j]
    @test bl_val(readout(:sectoral, :value_added; sector = BL_D.sectors[[2, 5]])) ≈
          bl_sum(s, :sector, BL_D.sectors[[2, 5]], :value_added) rtol = 1e-14
    ja = BL_D.sectors[sectors_in(BL_D, 1)]
    @test bl_val(readout(:sectoral, :value_added_nominal; region = BL_A)) ≈
          bl_sum(s, :sector, ja, :value_added_nominal) rtol = 1e-14
    @test bl_val(readout(:sectoral, :co2; sector = :all)) ≈
          bl_sum(s, :sector, BL_D.sectors, :co2) rtol = 1e-14
    @test bl_val(readout(:sectoral, :co2; region = :all)) ≈
          bl_val(readout(:sectoral, :co2; sector = :all)) rtol = 1e-14
    sk = BL_D.skills[1]
    @test bl_val(readout(:skill, :wage; region = BL_A, skill = sk)) ==
          k.wage[(k.region .== BL_A) .& (k.skill .== sk)]
    @test bl_val(readout(:skill, :employment; region = :all, skill = :all)) ≈
          [sum(k.employment[k.period .== t]) for t in BL_T] rtol = 1e-14
    hs = BL_D.skills[2:3]
    @test bl_val(readout(:skill, :heads; region = BL_B, skill = hs)) ≈
          [sum(k.heads[(k.period .== t) .& (k.region .== BL_B) .& in.(k.skill, Ref(hs))])
           for t in BL_T] rtol = 1e-14
    @test maximum(abs.(diff(bl_val(readout(:regional, :gdp; region = BL_A))))) > 1e-6
    @test readout(:regional, :gdp; region = BL_A, label = "own").label == "own"
end

@testset "composite readouts" begin
    r, s = BL_RES.regional, BL_RES.sectoral
    g = readout(:regional, :gdp; region = BL_A)
    ga = r.gdp[r.region .== BL_A]
    ix = bl_val(readout_index(g))
    @test ix[1] == 1 && ix == ga ./ ga[1]
    ix2 = bl_val(readout_index(g; base = 2))
    @test ix2[2] == 1 && ix2 == ga ./ ga[2]
    co2 = readout(:regional, :co2; region = BL_A)
    @test bl_val(readout_ratio(co2, g)) == r.co2[r.region .== BL_A] ./ ga
    en = readout_sum(readout(:sectoral, :energy; region = BL_A),
                     readout(:regional, :household_energy; region = BL_A))
    want = bl_sum(s, :sector, BL_D.sectors[sectors_in(BL_D, 1)], :energy) .+
           r.household_energy[r.region .== BL_A]
    @test bl_val(en) ≈ want rtol = 1e-14
    @test all(>(0), want) && all(>(0), r.household_energy[r.region .== BL_A])
    @test bl_val(readout_sum(g)) == ga
    @test en.label == "energy, sectors of $BL_A + household_energy, $BL_A"
    @test readout_ratio(en, g).label == "($(en.label)) / gdp, $BL_A"
    @test readout_index(g; base = 2).label == "gdp, $BL_A, index on period 2"
    f = readout(res -> res.agg.co2 ./ res.agg.gdp, "world intensity")
    @test bl_val(f) == BL_RES.agg.co2 ./ BL_RES.agg.gdp
end

@testset "shares" begin
    s = BL_RES.sectoral
    for c in (:value_added, :value_added_nominal, :gross_output)
        whole = readout(:sectoral, c; sector = :all)
        parts = [readout_share(readout(:sectoral, c; region = r), whole) for r in BL_D.regions]
        @test sum(bl_val.(parts)) ≈ ones(4) rtol = 1e-13
    end
    vb = bl_val(readout_share(readout(:sectoral, :value_added; region = BL_A),
                              readout(:sectoral, :value_added; region = :all)))
    vn = bl_val(readout_share(readout(:sectoral, :value_added_nominal; region = BL_A),
                              readout(:sectoral, :value_added_nominal; region = :all)))
    @test vb[1] ≈ vn[1] rtol = 1e-9
    @test maximum(abs.(vb .- vn)) > 1e-5
    # the generation-style share: one sector's output in its region's
    j = BL_D.sectors[2]
    ja = BL_D.sectors[sectors_in(BL_D, 1)]
    sh = readout_share(readout(:sectoral, :gross_output; sector = j),
                       readout(:sectoral, :gross_output; region = BL_A))
    want = s.gross_output[s.sector .== j] ./ bl_sum(s, :sector, ja, :gross_output)
    @test bl_val(sh) ≈ want rtol = 1e-14
    @test sh.label == "share of gross_output, $j in gross_output, sectors of $BL_A at base prices"
    @test readout_share(readout(:sectoral, :value_added_nominal; region = BL_A),
                        readout(:sectoral, :value_added_nominal; region = :all)).label ==
          "share of value_added_nominal, sectors of $BL_A in value_added_nominal, sectors of all \
           regions at current prices"
    @test readout_share(readout(:regional, :co2; region = BL_A),
                        readout(:regional, :co2; region = :all)).label ==
          "share of co2, $BL_A in co2, all regions"
end

@testset "producer prices over each deflator" begin
    s, r = BL_RES.sectoral, BL_RES.regional
    j = BL_D.sectors[sectors_in(BL_D, 2)[1]]
    p = s.price[s.sector .== j]
    @test bl_val(readout_price(j)) == p
    for (df, c) in ((:consumer_price, :consumer_price), (:cpi, :cpi),
                    (:output_price, :output_price), (:wage, :wage))
        @test bl_val(readout_price(j; deflator = df)) == p ./ r[r.region .== BL_B, c]
    end
    @test maximum(abs.(p .- 1)) > 1e-6
    @test readout_price(j).label == "price of $j in numeraire units"
    @test readout_price(j; deflator = :cpi).label == "price of $j over its region's CPI"
end

@testset "check_readout refuses what the options and the dataset rule out" begin
    rg(c; kw...) = readout(:regional, c; kw...)
    sc(c; kw...) = readout(:sectoral, c; kw...)
    @test bl_check(readout(:nope, :gdp),
                   "unknown frame nope; read agg, regional, sectoral or skill")
    @test bl_check(readout(:status, :solves), "the status frame holds solver diagnostics")
    @test bl_check(rg(:gdp; region = "Nowhere"),
                   "region Nowhere is not in this dataset; pick from RegionA, RegionB, RoW")
    @test bl_check(sc(:co2; sector = "Nowhere"), "name it as in mm.d.sectors")
    @test bl_check(readout(:skill, :wage; region = BL_A, skill = "top"),
                   "skill top is not in this dataset; pick from low, med, high")
    @test bl_check(readout(:skill, :wage; region = BL_A, skill = "low"),
                   "build with ModelOptions(skills = true)"; mm = BL_MM0)
    @test bl_check(rg(:gdp), "the regional frame takes region, and this readout gives none")
    @test bl_check(sc(:co2; sector = :all, region = BL_A),
                   "the sectoral frame takes either sector or region, and this readout gives \
                    region and sector")
    @test bl_check(sc(:co2), "takes either sector or region, and this readout gives none")
    @test bl_check(readout(:agg, :gdp; region = BL_A), "the agg frame takes no key")
    @test bl_check(readout(:skill, :wage; region = BL_A), "takes region and skill")
    @test bl_check(rg(:gdp; region = :some),
                   "region = :some; give a name, a vector of names or :all")
    @test bl_check(rg(:gdp; region = String[]), "region names nothing")
    @test bl_check(rg(:co2; region = [BL_A, BL_A]), "names RegionA more than once")
    @test bl_check(sc(:value_added; sector = :all), "set sector_accounts = true"; dyn = BL_D0)
    @test bl_check(rg(:household_energy; region = BL_A), "set sector_accounts = true";
                   dyn = BL_D0)
    @test bl_check(rg(:gni; region = BL_A), "set report_detail = :extended"; dyn = BL_D0)
    @test bl_check(rg(:nope; region = BL_A), "the regional frame has no column nope; its \
                                              columns are gdp, income")
    @test bl_check(readout(:agg, :gdp), "under agg_units = :legacy the agg frame divides \
        columns by their own bases, so they are not levels; set agg_units = :level"; dyn = BL_D0)
    @test bl_check(readout(:agg, :co2), "set agg_units = :level";
                   dyn = _with(BL_DYN; agg_units = :index))
    @test bl_check(rg(:wage; region = :all), "regional wage is not additive, so it is read for \
                   one key and not summed over 3 regions; select one key")
    @test bl_check(readout(:skill, :wage; region = BL_A, skill = :all), "skill wage is not \
        additive, so it is read for one key and not summed over 3 region and skill cells")
    @test bl_check(sc(:output; region = BL_A), "; read gross_output under sector_accounts = true";
                   dyn = BL_D0)
    @test endswith(bl_msg(() -> check_readout(sc(:output; sector = :all), BL_MM, BL_DYN)),
                   "; read gross_output")
    @test bl_check(rg(:capital; region = [BL_A, BL_B]), "regional capital is not additive")
    ch = _with(BL_DYN; gdp_index = :chained)
    @test bl_check(rg(:gdp; region = :all), "regional gdp under gdp_index = :chained is a \
        chain-linked volume, and chained volumes do not add over regions; set gdp_index = \
        :fixed_base, or read gdp_nominal"; dyn = ch)
    @test endswith(bl_msg(() -> check_readout(rg(:gdp; region = :all), BL_MM,
                                              _with(ch; sector_accounts = false,
                                                    energy_goods = nothing))),
                   "set gdp_index = :fixed_base, or read gdp_nominal under sector_accounts = true")
    @test endswith(bl_msg(() -> check_readout(rg(:gni; region = :all), BL_MM, ch)),
                   "set gdp_index = :fixed_base")
    @test bl_check(sc(:value_added; region = BL_A), "chained volumes do not add over sectors; \
        set gdp_index = :fixed_base, or read value_added_nominal"; dyn = ch)
    @test bl_check(sc(:gross_output; sector = :all), "or read gross_output_nominal"; dyn = ch)
    @test check_readout(sc(:value_added; sector = BL_EG[1]), BL_MM, ch) === nothing
    @test check_readout(sc(:value_added_nominal; sector = :all), BL_MM, ch) === nothing
    @test bl_check(rg(:government; region = BL_A), "regional government is zero in every row \
        under public_agents = :national, whose one national agent the agg frame reports; read \
        agg government, or set public_agents = :regional")
    @test bl_check(rg(:debt; region = :all), "regional debt under public_agents = :national \
        repeats the national value in each region's row, so a sum over regions counts it once \
        per region; read one region, or set public_agents = :regional")
    @test check_readout(rg(:debt; region = BL_A), BL_MM, BL_DYN) === nothing
    # the instrument's column is checked against the build's instrument
    @test bl_check(rg(:fiscal_rate; region = BL_A), "readout \"fiscal_rate, RegionA\": \
        regional fiscal_rate is the balanced budget's instrument, and fiscal = :deficit records \
        none; build with ModelOptions(fiscal = :balanced)")
    for (ins, c) in ((:ty, :fiscal_scale), (:tc, :fiscal_scale), (:lump_sum, :fiscal_lump_sum),
                     (:income_tax, :fiscal_rate), (:payroll, :fiscal_rate),
                     (:capital, :fiscal_rate))
        fk = (; d = BL_MM.d, phic = BL_MM.phic,
              opts = ModelOptions(skills = true, fiscal = :balanced, fiscal_instrument = ins))
        @test check_readout(rg(c; region = BL_A), fk, BL_DYN) === nothing
        o = first(x for x in READOUT_FISCAL if x !== c)
        @test bl_check(rg(o; region = BL_A), "regional $o is not recorded under \
            fiscal_instrument = :$ins, whose column is $c; read $c"; mm = fk)
    end
    # shares
    g = rg(:gdp; region = BL_A)
    @test bl_check(readout_share(readout_sum(g), rg(:gdp; region = :all)),
                   "readout_share takes two frame-column readouts; use readout_ratio for \
                    another quotient")
    @test bl_check(readout_share(g, rg(:income; region = :all)), "readout_share takes the part \
        and the whole from one frame column, so in one valuation, and these read regional gdp \
        and regional income; use readout_ratio")
    @test bl_check(readout_share(rg(:wage; region = BL_A), rg(:wage; region = BL_A)),
                   "reads a part of an additive column, and regional wage is not one; use \
                    readout_ratio for another quotient")
    @test bl_check(readout_share(rg(:co2; region = [BL_A, BL_B]), rg(:co2; region = BL_B)),
                   "the part selects RegionA, outside the whole; use readout_ratio")
    @test bl_check(readout_share(sc(:co2; region = BL_B), sc(:co2; sector = BL_EG)),
                   "outside the whole")
    @test bl_check(readout_share(sc(:value_added; region = BL_A), sc(:value_added; sector = :all)),
                   "set sector_accounts = true"; dyn = BL_D0)
    # indices, prices and composites
    @test bl_check(readout_index(g; base = 0), "readout_index base 0 lies before the first \
                                                 period; give base = 1 or later")
    @test bl_check(readout_index(g; base = 5), "readout_index base 5 lies beyond the run's \
        last period, n_periods = 4; give base = 4 or earlier")
    @test bl_check(readout_price(BL_EG[1]; deflator = :gdp), "unknown readout_price deflator \
        gdp; pick from consumer_price, cpi, none, output_price, wage")
    @test bl_check(readout_price("Nowhere"), "sector Nowhere is not in this dataset")
    @test bl_check(readout_sum(), "readout_sum needs at least one readout")
    bad = rg(:gni; region = BL_A)
    for c in (readout_sum(g, bad), readout_ratio(g, bad), readout_ratio(bad, g),
              readout_index(bad), readout_sum(readout_ratio(g, readout_index(bad))))
        @test bl_check(c, "readout \"gni, RegionA\": regional gni is an extended column; set \
                           report_detail = :extended"; dyn = BL_D0)
    end
end

@testset "readout_values refuses as check_readout does, and on a missing column" begin
    rv(ro) = bl_msg(() -> readout_values(ro, BL_RES0, BL_MM0, BL_D0))
    for ro in (readout(:sectoral, :value_added; sector = :all), readout(:agg, :gdp),
               readout(:regional, :gni; region = BL_A),
               readout_sum(readout(:regional, :wage; region = :all)),
               readout_index(readout(:regional, :gdp; region = BL_A); base = 3))
        m = rv(ro)
        @test m !== nothing && m == bl_msg(() -> check_readout(ro, BL_MM0, BL_D0))
    end
    # a fiscal column the build does not record is refused before the run is read
    fr = readout(:regional, :fiscal_rate; region = BL_A)
    @test rv(fr) == bl_msg(() -> check_readout(fr, BL_MM0, BL_D0))
    @test occursin("records none", rv(fr))
    @test bl_val(readout(:regional, :gdp; region = BL_A)) isa Vector{Float64}
end

@testset "a truncated run gives the shorter series" begin
    d = load_data(datadir("small_one_region"))
    dy = dynoff(n_periods = 3, pwm = (s, t) -> t >= 2 ? 1.2 : 1.0, solve_continuation = :none)
    mm = build(d, ModelOptions())
    res = test_warns(() -> run_dynamics(mm, dy),
                     r"^period 2: [A-Z_]+; trajectory truncated at period 1$")
    n = nrow(res.agg)
    @test n < 3
    g = readout(:regional, :gdp; region = :all)
    @test length(readout_values(g, res, mm, dy)) == n
    @test readout_values(g, res, mm, dy) == res.regional.gdp
    @test all(isnan, readout_values(readout_index(g; base = 3), res, mm, dy))
    @test length(readout_values(readout_ratio(g, readout(:sectoral, :price; sector = d.sectors[1])),
                                res, mm, dy)) == n
end

@testset "numbers pass through, a zero denominator is no refusal" begin
    reg = copy(BL_RES.regional)
    reg[findfirst(==(BL_A), reg.region), :gdp] = NaN
    res = merge(BL_RES, (regional = reg,))
    g = readout(:regional, :gdp; region = BL_A)
    v = readout_values(g, res, BL_MM, BL_DYN)
    @test isnan(v[1]) && v[2:end] == bl_val(g)[2:end]
    @test all(isnan, readout_values(readout_index(g), res, BL_MM, BL_DYN))
    @test isnan(readout_values(readout(:regional, :gdp; region = :all), res, BL_MM, BL_DYN)[1])
    z0 = readout(res -> [0.0, 0.0, 1.0, NaN], "zeros")
    o1 = readout(res -> ones(4), "ones")
    @test isequal(bl_val(readout_ratio(o1, z0)), [Inf, Inf, 1.0, NaN])
    @test isequal(bl_val(readout_ratio(z0, z0)), [NaN, NaN, 1.0, NaN])
    @test isequal(bl_val(readout_sum(o1, z0)), [1.0, 1.0, 2.0, NaN])
end

@testset "user functions" begin
    f = readout(res -> res.regional.co2[res.regional.region .== BL_B], "co2 of B")
    @test bl_val(f) == readout_values(readout(:regional, :co2; region = BL_B), BL_RES, BL_MM,
                                      BL_DYN)
    @test bl_val(readout(res -> 1:4, "range")) == [1.0, 2.0, 3.0, 4.0]
    @test bl_refuses(() -> bl_val(readout(res -> ones(3), "short")),
                     "readout \"short\": its function returns 3 numbers for the run's 4 \
                      recorded periods; return one per recorded period")
    @test bl_refuses(() -> bl_val(readout(res -> 1.0, "scalar")),
                     "readout \"scalar\": its function returns a Float64; return a vector with \
                      one number per recorded period")
    @test bl_refuses(() -> bl_val(readout(res -> Any[1.0, missing, 1.0, 1.0], "gap")),
                     "readout \"gap\": its function returns an entry that is not a real number")
    @test bl_refuses(() -> bl_val(readout_sum(readout(res -> ones(5), "long"))),
                     "returns 5 numbers for the run's 4 recorded periods")
    @test readout_note(f, BL_MM, BL_DYN) == "co2 of B: a user function of the run's frames"
end

@testset "notes" begin
    note(ro, dy = BL_DYN) = readout_note(ro, BL_MM, dy)
    g, ga = readout(:regional, :gdp; region = BL_A), readout(:agg, :gdp)
    inc = _with(BL_DYN; gdp_side = :income, gdp_deflator = :cpi_index)
    ch = _with(BL_DYN; gdp_index = :chained)
    fc = _with(BL_DYN; gdp_valuation = :factor_cost)
    ex = _with(BL_DYN; gdp_side = :expenditure)
    exf = _with(ex; gdp_valuation = :factor_cost, gdp_deflator = :output_price)
    acc = _with(BL_DYN; energy_goods = nothing)
    @test note(g) == "gdp, RegionA: GDP, production side (market prices), fixed-base volume \
                      at base prices"
    @test note(g, ch) == "gdp, RegionA: GDP, production side (market prices), chain-linked volume"
    @test note(g, fc) == "gdp, RegionA: GDP, production side (factor cost), fixed-base volume \
                          at base prices"
    @test note(g, inc) == "gdp, RegionA: GDP, income side (market prices), deflated by the CPI"
    @test note(g, ex) == "gdp, RegionA: GDP, expenditure side (market prices), consumption \
                          deflated by the consumer price"
    @test note(g, exf) == "gdp, RegionA: GDP, expenditure side (factor cost), consumption \
                           deflated by the consumer price and the taxes it nets out by the \
                           output price"
    @test note(ga) == "gdp, world: world GDP, the regions' sum: production side (market \
                       prices), fixed-base volume at base prices"
    @test note(ga, ch) == "gdp, world: world GDP, production side (market prices), \
                           chain-linked on the world's flows"
    @test note(ga, inc) == "gdp, world: world GDP, expenditure side (market prices), \
                            consumption deflated by each region's consumer price"
    @test note(ga, _with(inc; agg_gdp_basis = :regional)) == "gdp, world: world GDP, the \
        regions' sum: income side (market prices), deflated by the CPI"
    va(c; kw...) = readout(:sectoral, c; sector = BL_EG[1], kw...)
    s = BL_EG[1]
    @test note(va(:value_added)) == "value_added, $s: value added (basic prices), fixed-base \
                                     volume at base prices"
    @test note(va(:value_added), fc) == "value_added, $s: value added (factor cost), \
                                         fixed-base volume at base prices"
    @test note(va(:value_added), ch) == "value_added, $s: value added (basic prices), \
                                         chain-linked volume"
    @test note(va(:gross_output), ch) == "gross_output, $s: gross output (basic prices), \
                                          chain-linked volume"
    @test note(va(:gross_output)) == "gross_output, $s: gross output (basic prices), \
                                      fixed-base volume at base prices"
    @test note(va(:value_added_nominal), fc) == "value_added_nominal, $s: value added (factor \
                                                 cost), at current prices"
    @test note(va(:gross_output_nominal)) == "gross_output_nominal, $s: gross output (basic \
                                              prices), at current prices"
    @test note(readout(:regional, :gdp_nominal; region = BL_A)) == "gdp_nominal, RegionA: \
        production-side GDP (market prices), at current prices"
    @test note(va(:energy), acc) == "energy, $s: intermediate purchases of the dataset's \
                                     energy goods, at base prices"
    @test note(va(:energy)) == "energy, $s: intermediate purchases of the energy_goods, at \
                                their energy_goods weights per base money unit"
    @test note(va(:energy_nominal), acc) == "energy_nominal, $s: intermediate purchases of \
                                             the dataset's energy goods, at current prices"
    @test note(va(:energy_nominal)) == "energy_nominal, $s: intermediate purchases of the \
                                        energy_goods, unweighted, at current prices"
    @test note(readout(:regional, :household_energy; region = BL_A), acc) == "household_energy, \
        RegionA: household purchases of the dataset's energy goods, at base prices"
    @test note(va(:price)) == "price, $s: producer price, in numeraire units"
    @test note(readout(:regional, :co2; region = BL_A)) == "co2, RegionA: the regional frame's \
                                                            co2 column"
    j = BL_D.sectors[sectors_in(BL_D, 2)[1]]
    @test note(readout_price(j)) == "price of $j in numeraire units: producer price, in \
                                     numeraire units"
    for (df, w) in ((:consumer_price, "consumer price"), (:cpi, "CPI"),
                    (:output_price, "output price"), (:wage, "wage index"))
        @test note(readout_price(j; deflator = df)) == "price of $j over its region's $w: \
                                                        producer price over the $w of RegionB"
    end
    co2 = readout(:regional, :co2; region = BL_A)
    @test note(readout_sum(g, co2)) == "gdp, RegionA + co2, RegionA: sum of gdp, RegionA [GDP, \
        production side (market prices), fixed-base volume at base prices]; co2, RegionA [the \
        regional frame's co2 column]"
    @test note(readout_ratio(co2, g)) == "co2, RegionA / gdp, RegionA: co2, RegionA [the \
        regional frame's co2 column] over gdp, RegionA [GDP, production side (market prices), \
        fixed-base volume at base prices]"
    @test note(readout_index(g; base = 2)) == "gdp, RegionA, index on period 2: gdp, RegionA \
        [GDP, production side (market prices), fixed-base volume at base prices] over its \
        period 2 value"
    @test note(readout_share(readout(:sectoral, :value_added_nominal; region = BL_A),
                             readout(:sectoral, :value_added_nominal; region = :all))) ==
          "share of value_added_nominal, sectors of RegionA in value_added_nominal, sectors of \
           all regions at current prices: share of a part in its whole, both value added \
           (basic prices), at current prices"
    @test bl_refuses(() -> note(readout(:agg, :gdp), BL_D0), "set agg_units = :level")
end

# the calibration's specification: instruments, targets and the driver paths they set
const BS_OPEN = load_data(datadir("small_open"))
# builds no run touches, so each run starts from a copy of one state
const BS_BUILDS = Dict(:skills => build(BL_D, ModelOptions(skills = true)),
                       :cell => build(BL_D, ModelOptions(cell_productivity = true)),
                       :by_skill => build(BL_D, ModelOptions(skills = true,
                                                             labour_slack = :by_skill)),
                       :cet => build(BL_D, ModelOptions(labour_mobility = :cet)),
                       :share => build(BL_D, ModelOptions(share_shifters = true)),
                       :fiscal => build(BL_D, ModelOptions(fiscal = :balanced,
                                                           fiscal_instrument = :lump_sum,
                                                           payroll_tax = 0.1, capital_tax = 0.05)),
                       :open => build(BS_OPEN, ModelOptions()),
                       :taste => build(BL_D, ModelOptions(demand_shifters = true)),
                       :les => build(les_data(datadir("example_small")),
                                     ModelOptions(les = true, demand_shifters = true)),
                       :ef => build(BL_D, ModelOptions(emission_factors = true)),
                       :resource => build(BL_D, ModelOptions(resource_share = Dict("g2" => 0.3),
                                                             resource_esub = 0.6)),
                       :carbon => build(BL_D, ModelOptions(carbon = :tax, carbon_hh = true)),
                       :use => build(BL_D, ModelOptions(share_shifters = true,
                                                        demand_shifters = true)),
                       :lending => build(BL_D, ModelOptions(trade = :mrio, production = :ces,
                           public_agents = :regional,
                           external = ExternalClosure(scope = :regional, target = :path))))
const BS_MM = BS_BUILDS[:skills]
const BS_USER = (s, t) -> t >= 2 && startswith(s, BL_A * ":") ? 0.95 : 1.0
const BS_DYN = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0, phil = BS_USER)
const BS_SA, BS_SB = BL_D.sectors[sectors_in(BL_D, 1)], BL_D.sectors[sectors_in(BL_D, 2)]
const BS_TG = Target(readout = readout(:regional, :gdp; region = BL_A), periods = 2:4,
                     values = 1.0)
const BS_PLAIN = Dict(k => run_dynamics(deepcopy(mm), BS_DYN) for (k, mm) in BS_BUILDS)

bs_run(k, dyn) = run_dynamics(deepcopy(BS_BUILDS[k]), dyn)
bs_same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))
bs_spec(ins...; tg = [BS_TG], frame = :none, kw...) =
    BaselineSpec(; instruments = collect(Instrument, ins), targets = tg, frame, kw...)
bs_design(ins...; mm = BS_MM, dyn = BS_DYN, kw...) = baseline_design(bs_spec(ins...; kw...), mm,
                                                                     dyn)
bs_refuses(frag, ins...; kw...) = bl_refuses(() -> bs_design(ins...; kw...), frag)
"Deterministic numbers of size about `s`, a stand-in for random draws."
bs_draw(n, s = 0.01; k = 1) = s .* sin.(k .* (1:n) .+ 0.3)
"The log factor of field f at key over periods 2:4."
bs_log(ds, p, f, key) = (df = baseline_paths(ds, p); df.log_factor[(df.field .== f) .&
                                                                    (df.key .== Ref(key))])
"A stand-in for a build: the dataset, options and cells the design reads."
bs_fake(mm; d = mm.d, phic = mm.phic, kw...) =
    (; d, phic, opts = ModelOptions(; (f => get(kw, f, getfield(mm.opts, f))
                                       for f in fieldnames(ModelOptions))...))
"The dataset `d` with fields replaced."
bs_data(d; kw...) = MacroData((get(kw, f, getfield(d, f)) for f in fieldnames(MacroData))...)

@testset "zero parameters leave every driver's run bit for bit" begin
    I_ = Instrument
    cases = [(:skills, I_(driver = :phil, region = BL_A)),
             (:skills, I_(driver = :phik, sector = BS_SB[1:2])),
             (:skills, I_(driver = :phim, sector = :all)),
             (:skills, I_(driver = :va, region = BL_B)),
             (:skills, I_(driver = :gross, region = BL_A)),
             (:skills, I_(driver = :phils, sector = BS_SA[1:2], skill = :all)),
             (:cell, I_(driver = :phic, input = BS_SA[1], sector = BS_SA[1:3])),
             (:skills, I_(driver = :wint, region = :all)),
             (:by_skill, I_(driver = :wint, region = BL_A, skill = "low")),
             (:skills, I_(driver = :lref, region = :all)),
             (:skills, I_(driver = :kref, region = BL_A)),
             (:resource, I_(driver = :resource, sector = [BS_SA[3], BS_SB[3]])),
             (:open, I_(driver = :export_demand, region = :all)),
             (:skills, I_(driver = :lref_skill, region = BL_A, skill = :all)),
             (:cet, I_(driver = :lref_sector, region = BL_A)),
             (:open, I_(driver = :pwm, region = :all)),
             (:share, I_(driver = :share, input = BS_SA[2], sector = BS_SA[3])),
             (:fiscal, I_(driver = :deficit)),
             (:fiscal, I_(driver = :payroll_tax, region = :all)),
             (:fiscal, I_(driver = :capital_tax, region = BL_A)),
             (:lending, I_(driver = :current_account, region = :all)),
             (:taste, I_(driver = :taste, input = BS_SA[2], region = BL_A)),
             (:les, I_(driver = :committed, input = :all, region = BL_A)),
             (:les, I_(driver = :committed_shift, input = BS_SA[1:2], region = BL_A)),
             (:use, I_(driver = :use, input = BS_SA[2], region = BL_A)),
             (:taste, I_(driver = :investment_mix, input = :all, region = BL_A, across = :each)),
             (:taste, I_(driver = :government_mix, input = :all, region = BL_A, across = :each)),
             (:ef, I_(driver = :emission_factor, region = BL_A)),
             (:ef, I_(driver = :emission_factor_gas, sector = BS_SB, gas = "co2")),
             (:ef, I_(driver = :emission_factor_hh, region = :all)),
             (:carbon, I_(driver = :carbon_price, region = BL_A)),
             (:carbon, I_(driver = :carbon_price_hh, region = :all)),
             (:carbon, I_(driver = :carbon, region = BL_B, groups = [BS_SB[1:2], [BS_SB[3:end];
                                                                              BL_B]]))]
    @test Set(c[2].driver for c in cases) == Set(keys(BASELINE_DRIVERS))
    for (k, ins) in cases
        ds = bs_design(ins; mm = BS_BUILDS[k])
        wd = baseline_dyn(ds, BS_DYN, zeros(length(ds.names)))
        row = BASELINE_DRIVERS[ins.driver]
        wrap = get(row, :form, :factor) === :additive ? BaselineShift : BaselineDriver
        @test all(f -> getfield(wd, f) isa wrap, row.fields)
        @test bs_same(bs_run(k, wd), BS_PLAIN[k])
    end
    @test nrow(BS_PLAIN[:skills].agg) == 4
end

@testset "parameters set the drivers written by hand" begin
    ds = bs_design(Instrument(driver = :phil, region = BL_A),
                   Instrument(driver = :phik, sector = BS_SB[1:2], profile = :piecewise,
                              breaks = [3]),
                   Instrument(driver = :phim, sector = BS_SA[1:2], profile = :free),
                   Instrument(driver = :lref, region = BL_B, periods = 3:4))
    p = bs_draw(length(ds.names), 0.02)
    g, h, f, l = p[1:6], reshape(p[7:10], 2, 2), reshape(p[11:16], 2, 3), p[17]
    ja(s) = findfirst(==(s), BS_SA)
    jb(s) = something(findfirst(==(s), BS_SB[1:2]), 0)
    phil(s, t) = BS_USER(s, t) * (t >= 2 && ja(s) !== nothing ? exp((t - 1) * g[ja(s)]) : 1.0)
    phik(s, t) = jb(s) == 0 || t < 2 ? 1.0 : t == 2 ? exp(h[jb(s), 1]) :
                 exp(h[jb(s), 1] + (t - 2) * h[jb(s), 2])
    jm(s) = something(findfirst(==(s), BS_SA[1:2]), 0)
    phim(s, t) = jm(s) == 0 || t < 2 ? 1.0 : exp(sum(f[jm(s), 1:(t - 1)]))
    lref(r, t) = r == BL_B && t >= 3 ? exp((t - 2) * l) : 1.0
    hand = _with(BS_DYN; phil, phik, phim, lref)
    wd = baseline_dyn(ds, BS_DYN, p)
    lv = baseline_levels(ds, BS_DYN, p)
    @test lv.level == [getfield(hand, r.field)(r.key..., r.period) for r in eachrow(lv)]
    @test bs_same(bs_run(:skills, wd), bs_run(:skills, hand))
    # a common path over a region's sectors, and the composites
    ds = bs_design(Instrument(driver = :phil, region = BL_B, across = :common),
                   Instrument(driver = :va, sector = BS_SA[1:2]),
                   Instrument(driver = :gross, sector = BS_SA[3], periods = 3:4))
    @test length(ds.names) == 4
    p = [0.01, -0.02, 0.03, 0.015]
    va(s, t) = (j = jm(s); j == 0 || t < 2 ? 1.0 : exp((t - 1) * p[1 + j]))
    gr(s, t) = s == BS_SA[3] && t >= 3 ? exp((t - 2) * p[4]) : 1.0
    hand = _with(BS_DYN; phil = (s, t) -> BS_USER(s, t) * (t >= 2 && s in BS_SB ?
                         exp((t - 1) * p[1]) : 1.0) * va(s, t) * gr(s, t),
                 phik = (s, t) -> va(s, t) * gr(s, t), phim = gr)
    lv = baseline_levels(ds, BS_DYN, p)
    @test lv.level == [getfield(hand, r.field)(r.key..., r.period) for r in eachrow(lv)]
    r1 = bs_run(:skills, baseline_dyn(ds, BS_DYN, p))
    @test bs_same(r1, bs_run(:skills, hand))
    @test maximum(abs.(r1.regional.gdp .- BS_PLAIN[:skills].regional.gdp)) > 1e-3
end

@testset "mean-zero instruments hold the weighted mean at zero" begin
    n = length(BS_SA)
    va = [BL_D.l0[j] + BL_D.kd0[j] for j in sectors_in(BL_D, 1)]
    for (w, wv) in ((:unit, ones(n)), (:value_added, va), (collect(1.0:n), collect(1.0:n)))
        ds = bs_design(Instrument(driver = :phim, region = BL_A, across = :mean_zero,
                                  profile = :free, weights = w))
        @test length(ds.names) == 3 * (n - 1) && size(ds.E) == (3n, 3(n - 1))
        for k in 1:3
            e = reshape(ds.E * bs_draw(length(ds.names), 0.05; k), n, 3)
            @test all(abs(dot(wv, e[:, s])) <= 1e-14 * dot(wv, abs.(e[:, s])) for s in 1:3)
        end
        C = ds.E[1:n, 1:(n - 1)]
        @test C' * C ≈ I atol = 1e-14
        # the reachable set is every vector of zero weighted mean, whatever the keys' order
        @test C * C' ≈ I - wv * wv' / dot(wv, wv) atol = 1e-14
        @test ds.p0 == zeros(3(n - 1))
    end
    # permuted keys reach the permuted set
    pm = [3, 1, 6, 2, 5, 4]
    d1 = bs_design(Instrument(driver = :phim, sector = BS_SA, across = :mean_zero,
                              weights = va))
    d2 = bs_design(Instrument(driver = :phim, sector = BS_SA[pm], across = :mean_zero,
                              weights = va[pm]))
    @test d2.E * d2.E' ≈ (d1.E * d1.E')[pm, pm] atol = 1e-14
end

@testset "paths and levels" begin
    ds = bs_design(Instrument(driver = :phil, region = BL_A, periods = 2:3, across = :common),
                   Instrument(driver = :wint, region = BL_B, profile = :free),
                   Instrument(driver = :phil, sector = BS_SA[2], periods = 3:4, across = :each))
    p = [0.02, 0.01, -0.03, 0.04, 0.05]
    @test ds.names == ["phil #1, periods 2-3", "wint #2, $BL_B, periods 2-2",
                       "wint #2, $BL_B, periods 3-3", "wint #2, $BL_B, periods 4-4",
                       "phil #3, $(BS_SA[2]), periods 3-4"]
    # the level is held after the window
    @test bs_log(ds, p, :phil, (BS_SA[1],)) == [0.02, 0.04, 0.04]
    @test bs_log(ds, p, :phil, (BS_SA[2],)) ≈ [0.02, 0.04 + 0.05, 0.04 + 0.1] rtol = 1e-15
    for k in BL_D.skills
        @test bs_log(ds, p, :wint, (BL_B, k)) ≈ [0.01, -0.02, 0.02] rtol = 1e-15
    end
    @test nrow(baseline_paths(ds, p)) == 3 * (6 + 3)
    lv = baseline_levels(ds, BS_DYN, p)
    a1 = lv[lv.key .== Ref((BS_SA[1],)), :]
    @test a1.user == fill(0.95, 3) && a1.level == 0.95 .* exp.([0.02, 0.04, 0.04])
    wb = lv[lv.field .== :wint, :]
    @test all(==(1.0), wb.user) && wb.level == exp.(wb.log_factor)
    @test baseline_paths(ds, zeros(5)).log_factor == zeros(27)
    @test bl_refuses(() -> baseline_paths(ds, zeros(4)), "baseline parameters: 4 numbers for \
        the design's 5 parameters; give one per parameter")
    @test bl_refuses(() -> baseline_dyn(ds, _with(BS_DYN; n_periods = 5), zeros(5)), "baseline \
        parameters: dyn runs 5 periods and the design 4; make the design on this dyn")
    # period one and keys outside the table pass the user's value through
    wd = baseline_dyn(ds, BS_DYN, p)
    @test wd.phil(BS_SA[1], 1) === 1.0 && wd.phil(BS_SB[1], 3) === 1.0
    @test wd.phil(BS_SA[1], 3) == 0.95 * exp(0.04)
end

@testset "bounds and monotone paths" begin
    ds = bs_design(Instrument(driver = :phil, region = BL_B, lower = -0.01, upper = 0.02))
    @test ds.lower == fill(-0.01, 6) && ds.upper == fill(0.02, 6) && size(ds.A, 1) == 0
    ds = bs_design(Instrument(driver = :phil, region = BL_B, across = :common, upper = 0.02,
                              profile = :piecewise, breaks = [3]))
    @test ds.lower == fill(-Inf, 2) && ds.upper == fill(0.02, 2) && size(ds.A, 1) == 0
    # two keys about a zero mean: each bound reads the one contrast
    ds = bs_design(Instrument(driver = :phil, sector = BS_SB[1:2], across = :mean_zero,
                              lower = [-0.01, -0.03], upper = [0.02, 0.05]))
    c = ds.E[1, 1]
    @test abs(c) ≈ sqrt(0.5) rtol = 1e-15
    @test ds.E[2, 1] ≈ -c rtol = 1e-15
    lo, hi = sort([-0.01 / c, 0.02 / c]), sort([0.05 / -c, -0.03 / -c])
    @test ds.lower ≈ [max(lo[1], hi[1])] rtol = 1e-15
    @test ds.upper ≈ [min(lo[2], hi[2])] rtol = 1e-15
    @test size(ds.A, 1) == 0
    # three keys: each bound is a row over two contrasts
    ds = bs_design(Instrument(driver = :phil, sector = BS_SB[1:3], across = :mean_zero,
                              lower = -0.01, upper = [0.02, Inf, 0.03]))
    @test all(isinf, ds.lower) && all(isinf, ds.upper) && size(ds.A) == (5, 2)
    for k in 1:3
        p = bs_draw(2, 0.004 * k^2; k)
        e = ds.E * p
        @test all(ds.A * p .<= ds.b) == all(-0.01 .<= e .<= [0.02, Inf, 0.03])
    end
    # monotone against the user's own fall to 0.95 in period 2
    ds = bs_design(Instrument(driver = :phil, region = BL_A, monotone = true))
    # periods 3 and 4 give one row each
    @test size(ds.A) == (12, 6) && ds.b[1:2] == [log(0.95), 0.0]
    lvl(p) = (lv = baseline_levels(ds, BS_DYN, p);
              [[1.0; lv.level[lv.key .== Ref((s,))]] for s in BS_SA])
    for k in 1:3
        p = 0.06 .+ abs.(bs_draw(6, 0.05; k))
        @test all(ds.A * p .<= ds.b) && all(x -> all(diff(x) .>= 0), lvl(p))
    end
    p = fill(0.06, 6)
    p[2] = 0.03
    @test count(ds.A * p .> ds.b) == 1 && any(x -> any(diff(x) .< 0), lvl(p))
    # a second instrument on the same paths enters the rows
    ds = bs_design(Instrument(driver = :phil, region = BL_A, across = :common, monotone = true),
                   Instrument(driver = :phil, region = BL_A, across = :mean_zero,
                              profile = :free))
    @test size(ds.A, 2) == 1 + 15 && any(!iszero, ds.A[:, 2:end])
    for k in 1:3
        p = [0.08; bs_draw(15, 0.01; k)]
        lv = baseline_levels(ds, BS_DYN, p)
        ok = all(all(diff([1.0; lv.level[lv.key .== Ref((s,))]]) .>= 0) for s in BS_SA)
        @test ok == all(ds.A * p .<= ds.b + 1e-15 * abs.(ds.b))
    end
    @test bs_refuses("instrument \"phil #1\": monotone holds phil at $(BS_SA[1]) from falling, \
        and the user's own path falls from period 1 to 2, where no instrument moves it; widen \
        periods to cover period 2, or drop monotone",
                     Instrument(driver = :phil, region = BL_A, periods = 3:4, monotone = true))
    @test bs_refuses("monotone reads the log of the user's phil at $(BS_SA[1]) in period 2, \
        which is -1.0; give a positive path, or drop monotone",
                     Instrument(driver = :phil, sector = BS_SA[1], monotone = true);
                     dyn = _with(BS_DYN; phil = (s, t) -> -1.0))
end

@testset "overlapping instruments" begin
    phil(; kw...) = Instrument(; driver = :phil, region = BL_A, kw...)
    @test bs_refuses("baseline spec: instruments \"phil #1\", \"phil #2\" overlap, so no target \
        can tell them apart; drop the duplicate, or set across = :mean_zero on a per-key \
        instrument sharing keys with a common one", phil(), phil(across = :common))
    @test bs_design(phil(across = :mean_zero), phil(across = :common)) isa BaselineDesign
    @test bs_design(phil(across = :mean_zero, profile = :free),
                    phil(across = :common)) isa BaselineDesign
    @test bs_design(Instrument(driver = :va, region = BL_A), phil(across = :mean_zero)) isa
          BaselineDesign
    @test bs_refuses("instruments \"a\", \"b\" overlap", phil(label = "a"),
                     Instrument(driver = :phik, region = BL_B), phil(label = "b"))
    @test bs_refuses("instruments \"phil #1\", \"phil #2\" overlap",
                     phil(profile = :free), phil(periods = 3:4))
    @test bs_design(phil(periods = 2:3), phil(periods = 3:4)) isa BaselineDesign
    @test bs_refuses("instruments \"va #1\", \"phil #2\", \"phik #3\" overlap",
                     Instrument(driver = :va, region = BL_A), phil(),
                     Instrument(driver = :phik, region = BL_A))
end

@testset "the spec's refusals" begin
    ph(; kw...) = Instrument(; driver = :phil, region = BL_A, kw...)
    r(frag, ins...; kw...) = bs_refuses(frag, ins...; kw...)
    # options and emptiness
    for (o, v) in pairs(BASELINE_VALUES)
        o in (:across, :profile, :sd_kind, :inert, :weights, :unit, :refit_uncertainty) && continue
        @test r("baseline spec: unknown $o :nope; pick from $(join(repr.(v), ", "))", ph();
                (o => :nope,)...)
    end
    @test r("baseline spec: hard_sd must be positive and finite", ph(); hard_sd = 0.0)
    # a held fit takes any hard_sd: past HELD_HARD_SD it weighs exact rows at that share
    for hs in (1e-4, 1e-3, 0.1)
        @test bs_design(ph(); hard_sd = hs, exact_rows = :constrained) isa BaselineDesign
    end
    @test r("baseline spec: no instrument; give at least one")
    @test r("baseline spec: no target; give at least one", ph(); tg = Target[])
    # the fit differentiates the run, so a secant-cleared cap must be met to ETS_RTOL_FIT
    ets(; kw...) = (mm = bs_fake(BS_MM; carbon = :ets, kw...),)
    etsdyn(tol) = _with(BS_DYN; ets_cap = t -> 1.0, ets_rtol = tol)
    ef = "the secant meets the ETS cap only to ets_rtol"
    @test r("baseline spec: the fit differentiates the run, and $ef = $ETS_RTOL; set ets_rtol = \
             ETS_RTOL_FIT = $ETS_RTOL_FIT, or build with ets_clearing = :auxiliary", ph();
            ets()..., dyn = etsdyn(ETS_RTOL))
    @test !r(ef, ph(); ets()..., dyn = etsdyn(ETS_RTOL_FIT))
    @test !r(ef, ph(); ets(ets_clearing = :auxiliary)..., dyn = _with(BS_DYN; ets_cap = t -> 1.0))
    # where the cap row builds, the design says what the secant costs a fit
    aux = (:info,
           r"^baseline spec: at the fit tolerance the secant re-solves each period for the permit price, its runs as long as or over twice those of ets_clearing = :auxiliary, which this build admits$")
    test_warns(() -> bs_design(ph(); ets()..., dyn = etsdyn(ETS_RTOL_FIT)), aux;
               min_level = Test.Logging.Info)
    for kw in ((; ets_clearing = :auxiliary), (; carbon_hh = true), (; carbon_revenue = :household))
        test_warns(() -> bs_design(ph(); ets(; kw...)..., dyn = etsdyn(ETS_RTOL_FIT));
                   min_level = Test.Logging.Info)
    end
    # and the fixed points that stop on current_rtol to CURRENT_RTOL_FIT
    cf = "set current_rtol = CURRENT_RTOL_FIT = $CURRENT_RTOL_FIT"
    pay = (mm = bs_fake(BS_MM; fiscal = :balanced, fiscal_instrument = :payroll),)
    @test r("baseline spec: the fit differentiates the run, and the fiscal instrument's steps \
             stop at current_rtol = $CURRENT_RTOL_DEFAULT; $cf", ph(); pay...)
    @test r("the current-price budgets stop at current_rtol = $CURRENT_RTOL_DEFAULT; $cf", ph();
            dyn = _with(BS_DYN; indexation = :current))
    @test !r(cf, ph(); pay..., dyn = _with(BS_DYN; current_rtol = CURRENT_RTOL_FIT))
    @test !r(cf, ph(); mm = bs_fake(BS_MM; fiscal = :balanced, fiscal_instrument = :lump_sum))
    # instruments
    @test r("instrument \"nope #1\": unknown driver nope; instrument one of phil, phik, phim, \
             va, gross, phils, phic, wint, lref, kref, resource, export_demand, lref_skill, \
             lref_sector, pwm, share", Instrument(driver = :nope))
    @test r("instrument \"x\": unknown across :all; pick from :each, :common, :mean_zero",
            ph(across = :all, label = "x"))
    @test r("unknown profile :flat; pick from :trend, :piecewise, :free", ph(profile = :flat))
    @test r("periods = [2, 3]; give a unit range such as 2:4, or nothing for 2:n_periods",
            ph(periods = [2, 3]))
    @test r("periods 3:2 is empty", ph(periods = 3:2))
    @test r("instrument \"phil #1\": the window 1:3 contains period 1, where the run reads no \
             driver and the benchmark holds; start the window at period 2 or later",
            ph(periods = 1:3))
    @test r("the window 2:5 runs past the run's last period, n_periods = 4; end it at 4 or \
             earlier", ph(periods = 2:5))
    @test r("profile = :piecewise cuts the window at breaks, and none is given",
            ph(profile = :piecewise))
    @test r("breaks cut the window under profile = :piecewise, and this instrument sets profile \
             = :trend; set profile = :piecewise, or drop breaks", ph(breaks = [3]))
    @test r("breaks [3, 3] must increase strictly", ph(profile = :piecewise, breaks = [3, 3]))
    @test r("breaks [2] must lie inside the window 2:4, after its first period; give breaks \
             from 3 to 4", ph(profile = :piecewise, breaks = [2]))
    # what the build and the options must carry
    mm0 = BL_MM0
    @test r("instrument \"phils #1\": phils cannot move here: it drives a per-skill scale, which \
             skills = false does not build; build with ModelOptions(skills = true)",
            Instrument(driver = :phils, region = BL_A, skill = :all); mm = mm0)
    @test r("lref_skill cannot move here: it drives a per-skill scale",
            Instrument(driver = :lref_skill, region = BL_A, skill = :all); mm = mm0)
    @test r("phic cannot move here: it drives per-cell productivity, which cell_productivity = \
             false does not build; build with ModelOptions(cell_productivity = true)",
            Instrument(driver = :phic, input = BS_SA[1], sector = BS_SA[2]))
    @test r("lref_sector cannot move here: it drives per-sector labour varieties, which \
             labour_mobility = :perfect does not build; build with \
             ModelOptions(labour_mobility = :cet)",
            Instrument(driver = :lref_sector, region = BL_A))
    kr = Instrument(driver = :kref, region = BL_A)
    @test r("kref cannot move here: kref states the capital stock, which capital_accum = true \
             accumulates; set capital_accum = false", kr; dyn = _with(BS_DYN; capital_accum = true))
    @test r("kref states the capital stock, which capital_supply = :return solves; set \
             capital_supply = :stock", kr; mm = bs_fake(BS_MM; capital_supply = :return))
    shut = bs_fake(BS_BUILDS[:open]; trade = :mrio)
    for dr in (:pwm, :export_demand)
        @test r("$dr cannot move here: it drives the external account, which the closed :mrio \
                 table drops; set mrio_external = :internalise or trade = :external_pfx",
                Instrument(driver = dr, region = BL_A); mm = shut)
    end
    @test r("instrument \"wint #1\": wint moves the wage intercept, which frame = :linked ties \
             to the unemployment frame; set frame = :fitted",
            Instrument(driver = :wint, region = BL_A); frame = :linked)
    # key selections
    @test r("phil takes sector or region, and this instrument gives none",
            Instrument(driver = :phil))
    @test r("phil takes sector or region, and this instrument gives region and sector",
            ph(sector = :all))
    @test r("lref takes region, and this instrument gives region and skill",
            Instrument(driver = :lref, region = BL_A, skill = "low"))
    @test r("phils takes skill, and sector or region, and this instrument gives sector",
            Instrument(driver = :phils, sector = BS_SA[1]))
    @test r("lref_skill takes region and skill, and this instrument gives region",
            Instrument(driver = :lref_skill, region = BL_A))
    @test r("phic takes input, and sector or region, and this instrument gives sector",
            Instrument(driver = :phic, sector = BS_SA[1]); mm = BS_BUILDS[:cell])
    @test r("instrument \"wint #1\": wint takes one intercept per region under labour_slack = \
        :regional, so it takes no skill; drop skill, or build with ModelOptions(labour_slack = \
        :by_skill)",
            Instrument(driver = :wint, region = BL_A, skill = "low"))
    @test r("wint takes region and skill, and this instrument gives region",
            Instrument(driver = :wint, region = BL_A); mm = BS_BUILDS[:by_skill])
    @test r("region Nowhere is not in this dataset; pick from RegionA, RegionB, RoW",
            Instrument(driver = :lref, region = "Nowhere"))
    @test r("sector Nowhere is not in this dataset; name it as in mm.d.sectors",
            Instrument(driver = :phil, sector = ["Nowhere"]))
    @test r("skill top is not in this dataset", Instrument(driver = :lref_skill, region = BL_A,
                                                           skill = "top"))
    @test r("region = :some; give a name, a vector of names or :all", ph(region = :some))
    @test r("sector names nothing; give at least one", Instrument(driver = :phil,
                                                                  sector = String[]))
    @test r("region names RegionA more than once; name each once", ph(region = [BL_A, BL_A]))
    # a cell the table leaves empty carries no PHIC: refused when named, dropped when broad
    nc = bs_fake(BS_BUILDS[:cell]; phic = Dict{Tuple{Int,Int},Int}())
    @test r("instrument \"phic #1\": phic is inert on $(BS_SA[1]), $(BS_SA[2]), which has no \
             purchase of that input in the benchmark; drop it from the selection",
            Instrument(driver = :phic, input = BS_SA[1], sector = BS_SA[2]); mm = nc)
    @test r("instrument \"phic #1\": phic is inert on every key the selection names; select keys \
             it moves", Instrument(driver = :phic, input = :all, sector = BS_SA[2]); mm = nc)
    # the island's RegionC buys from itself alone, so its columns carry empty cells
    mi = build(load_data(datadir("small_island")), ModelOptions(cell_productivity = true))
    S, Z = mi.d.sectors, mi.d.Z0
    j = findfirst(j -> 0 < count(>(0), Z[:, j]) < length(S), eachindex(S))
    gone = [(S[i], S[j]) for i in eachindex(S) if Z[i, j] == 0]
    dc = bs_design(Instrument(driver = :phic, input = :all, sector = S[j]); mm = mi,
                   tg = [Target(readout = readout(:regional, :gdp; region = "RegionC"),
                                periods = 2:4, values = 1.0)])
    @test !isempty(gone) && dc.blocks[1].dropped == gone
    @test all(==("no purchase of that input"), dc.blocks[1].inert_why)
    @test length(dc.blocks[1].keys) == count(>(0), Z[:, j])
    # keys the driver cannot move
    @test r("instrument \"pwm #1\": pwm is inert on $(BS_SA[1]), which has no imports from \
             outside the system in the benchmark; drop it from the selection",
            Instrument(driver = :pwm, sector = BS_SA[1]))
    @test r("pwm is inert on every key the selection names; select keys it moves",
            Instrument(driver = :pwm, region = :all))
    @test r("export_demand is inert on RegionA, which has no exports outside the system",
            Instrument(driver = :export_demand, region = BL_A))
    ex = deepcopy(BS_OPEN.exp0)
    ex[sectors_in(BS_OPEN, 1)] .= 0
    dx = bs_fake(BS_BUILDS[:open]; d = bs_data(BS_OPEN; exp0 = ex))
    @test bs_design(Instrument(driver = :export_demand, region = :all); mm = dx).blocks[1].keys ==
          [(BL_B,)]
    d0 = BL_D.l0 |> copy
    k0, z0, s0 = copy(BL_D.kd0), copy(BL_D.Z0), copy(BL_D.l0_skill)
    d0[1], k0[1], z0[:, 1], s0[1, :] = 0, 0, zeros(size(z0, 1)), zeros(size(s0, 2))
    dead = bs_fake(BS_MM; d = bs_data(BL_D; l0 = d0, kd0 = k0, Z0 = z0, l0_skill = s0))
    s1 = BS_SA[1]
    for (dr, why) in ((:phil, "no labour"), (:phik, "no capital"),
                      (:phim, "no intermediate input from the system"),
                      (:va, "no labour and no capital"),
                      (:gross, "no labour and no capital and no intermediate input from the \
                                system"), (:lref_sector, "no labour"))
        @test r("$dr is inert on $s1, which has $why in the benchmark",
                Instrument(driver = dr, sector = s1); mm = dr === :lref_sector ?
                bs_fake(BS_MM; d = dead.d, labour_mobility = :cet) : dead)
    end
    @test r("phils is inert on $s1, low, which has no labour of that tier",
            Instrument(driver = :phils, sector = s1, skill = "low"); mm = dead)
    # a broad selection drops a sector without labour, unless capital keeps a composite live
    dl = bs_fake(BS_MM; d = bs_data(BL_D; l0 = d0, l0_skill = s0))
    @test length(bs_design(Instrument(driver = :phil, region = BL_A); mm = dl).names) == 5
    # and the design keeps what it dropped, for the report
    @test bs_design(Instrument(driver = :phil, region = BL_A); mm = dl).blocks[1].dropped ==
          [(s1,)]
    @test length(bs_design(Instrument(driver = :va, region = BL_A); mm = dl).names) == 6
    @test isempty(bs_design(Instrument(driver = :va, region = BL_A); mm = dl).blocks[1].dropped)
    @test length(bs_design(Instrument(driver = :va, region = BL_A); mm = dead).names) == 5
    beh = bs_fake(BS_MM; behavioural_regions = [BL_A])
    @test r("wint is inert on RegionB, which has no wage curve outside behavioural_regions or \
             where beta = Inf clears the wage in the benchmark; drop it from the selection",
            Instrument(driver = :wint, region = BL_B); mm = beh)
    # a region whose wage clears under beta = Inf has no intercept to move
    clr = bs_fake(BS_MM; labour = LabourClosure(beta = [Inf, 0.1, 0.1]))
    @test r("wint is inert on RegionA, which has no wage curve outside behavioural_regions or \
             where beta = Inf clears the wage in the benchmark",
            Instrument(driver = :wint, region = BL_A); mm = clr)
    @test bs_design(Instrument(driver = :wint, region = :all); mm = clr).blocks[1].keys ==
          [(BL_B,), ("RoW",)]
    @test bs_design(Instrument(driver = :wint, region = :all); mm = beh).blocks[1].keys ==
          [(BL_A,)]
    # across, weights, priors and bounds
    @test r("across = :mean_zero holds the keys' weighted mean at zero, and one key has none to \
             offset; select two keys or more, or set across = :each",
            Instrument(driver = :phil, sector = s1, across = :mean_zero))
    @test r("weights set the weighted mean that across = :mean_zero holds at zero, and this \
             instrument sets across = :each; set across = :mean_zero, or drop weights",
            ph(weights = :value_added))
    @test r("prior is [0.0]; give one number, or a vector of one per key (6 keys)",
            ph(prior = [0.0]))
    @test r("under across = :common the keys share one growth path; give prior_sd as one number",
            ph(across = :common, prior_sd = ones(6)))
    @test r("under across = :common the keys share one growth path, which prior_weights does \
             not weight; drop prior_weights", ph(across = :common, prior_weights = :value_added))
    @test r("prior_weights is :heads; give :unit, :value_added, :value or a vector of one \
             weight per key (6 keys)", ph(prior_weights = :heads))
    @test r("prior_weights = :value_added weights a sector or a region by its value added, and \
             skill tiers have none; give :value, or a vector of one weight per key",
            Instrument(driver = :lref_skill, region = BL_A, skill = :all,
                       prior_weights = :value_added))
    @test r("and cells have none", Instrument(driver = :phic, input = BS_SA[1],
                                              sector = BS_SA[1:2], prior_weights = :value_added);
            mm = BS_BUILDS[:cell])
    @test r("weights must be positive and finite on every key",
            ph(across = :mean_zero, weights = [1.0, 0, 1, 1, 1, 1]))
    @test r("prior must be finite", ph(prior = NaN))
    @test r("prior_sd must be positive and finite", ph(prior_sd = 0.0))
    @test r("lower and upper must be numbers; give -Inf or Inf for no bound", ph(upper = NaN))
    @test r("lower exceeds upper; give lower <= upper", ph(lower = 0.1, upper = 0.0))
    @test r("prior lies outside [lower, upper]; give a prior inside the bounds, or widen them",
            ph(lower = 0.01))
    @test r("across = :mean_zero holds the keys' weighted mean growth at zero, and the prior's \
             is ", ph(across = :mean_zero, prior = [0.03; zeros(5)]))
    @test r("; give a prior whose weighted mean is zero",
            ph(across = :mean_zero, prior = [0.03; zeros(5)]))
    # targets
    tg(; kw...) = [Target(; readout = readout(:regional, :gdp; region = BL_A), periods = 2:4,
                          values = 1.0, kw...)]
    @test r("readout \"gdp, all regions\": regional gdp", ph();
            tg = [Target(readout = readout(:regional, :gdp; region = :all), periods = 2:4,
                         values = 1.0)], dyn = _with(BS_DYN; gdp_index = :chained))
    @test r("target \"gdp, RegionA\": unknown sd_kind :share; pick from :absolute, :relative",
            ph(); tg = tg(sd_kind = :share))
    ur = readout_ratio(readout(:regional, :gdp; region = BL_A),
                       readout(:skill, :unemployment; region = BL_A, skill = "low"))
    @test r("target \"u\": it reads unemployment, which frame = :linked ties to the wage \
             intercept; set frame = :fitted", ph(); frame = :linked,
            tg = [Target(readout = ur, periods = 2:4, values = 1.0, label = "u")])
    @test bs_design(ph(); tg = [Target(readout = ur, periods = 2:4, values = 1.0)],
                    frame = :fitted, mm = bs_fake(BS_MM; baseline_scale = true)) isa BaselineDesign
    @test r("periods = 2; give a vector or range of periods", ph(); tg = tg(periods = 2))
    @test r("periods [3, 2] must be unique and increasing", ph(); tg = tg(periods = [3, 2]))
    @test r("periods [2, 2] must be unique", ph(); tg = tg(periods = [2, 2]))
    @test r("target \"gdp, RegionA\": period 1 is the benchmark, data that no instrument moves; \
             give periods from 2", ph(); tg = tg(periods = 1:4))
    @test r("period 5 lies beyond the run's last period, n_periods = 4; give periods up to 4",
            ph(); tg = tg(periods = 2:5))
    @test r("values is [1.0, 2.0]; give one number, or a vector of one per period (3 periods)",
            ph(); tg = tg(values = [1.0, 2.0]))
    @test r("values must be finite", ph(); tg = tg(values = Inf))
    @test r("sd must be finite and non-negative; give 0 for an exact target", ph();
            tg = tg(sd = -0.1))
end

@testset "a target the build holds zero or constant is refused" begin
    ph = Instrument(driver = :phil, region = BL_A)
    r(frag, ro; kw...) = bs_refuses(frag, ph; tg = [Target(readout = ro, periods = 2:4,
                                                         values = 1.0)], kw...)
    ok(ro; kw...) = bs_design(ph; tg = [Target(readout = ro, periods = 2:4, values = 1.0)],
                              kw...) isa BaselineDesign
    dy = _with(BS_DYN; sector_accounts = true)
    gd = readout(:regional, :gdp; region = BL_A)
    # the small table marks no energy good, so its energy columns are zero on every run
    @test !any(BL_D.emask)
    en = readout(:sectoral, :energy; region = BL_A)
    @test r("target \"energy, sectors of RegionA\": it reads energy inputs no sector it reads \
        buys, so it is zero on every run of this build and no instrument moves it; widen \
        energy_goods, or drop the target", en; dyn = dy)
    @test r("it reads household purchases of energy goods, and no household it reads buys one, \
             so it is zero", readout(:regional, :household_energy; region = :all); dyn = dy)
    @test r("so it is zero", readout(:sectoral, :energy_nominal; sector = BS_SA[2]); dyn = dy)
    # next to it, the same columns on named energy goods are targets
    dg = _with(dy; energy_goods = BL_EG)
    @test ok(en; dyn = dg) && ok(readout(:regional, :household_energy; region = BL_A); dyn = dg)
    # a good named at weight zero counts in the value, not in the volume
    dz = _with(dy; energy_goods = Dict(s => 0.0 for s in BL_EG))
    @test r("so it is zero", en; dyn = dz)
    @test ok(readout(:sectoral, :energy_nominal; region = BL_A); dyn = dz)
    # a sum is fixed only when every part is; over a zero part a quotient is undefined
    @test ok(readout_sum(en, gd); dyn = dy)
    @test r("it reads energy inputs no sector it reads buys, so it is zero",
            readout_sum(en, readout(:sectoral, :energy_nominal; region = BL_B)); dyn = dy)
    @test r("so it is zero on every run", readout_ratio(en, gd); dyn = dy)
    @test r("it divides by energy inputs no sector it reads buys, so its denominator is zero on \
             every run of this build and it is undefined; widen energy_goods, or drop the target",
            readout_ratio(gd, en); dyn = dy)
    @test r("its denominator is zero", readout_index(en); dyn = dy)
    @test r("its denominator is zero",
            readout_share(readout(:sectoral, :energy; sector = BS_SA[1]), en); dyn = dy)
    # a sector without emissions, and a region without inventories, next to ones with them
    c0 = copy(BL_D.co2)
    c0[sectors_in(BL_D, 1)] .= 0.0
    nc = bs_fake(BS_MM; d = bs_data(BL_D; co2 = c0))
    @test r("it reads sector emissions, and every sector it reads emits nothing in the benchmark, \
             so it is zero on every run of this build and no instrument moves it; select sectors \
             that emit, or drop the target", readout(:sectoral, :co2; region = BL_A); mm = nc)
    @test ok(readout(:sectoral, :co2; region = :all); mm = nc)
    iv = copy(BL_D.invnt_r)
    iv[:, 1] .= 0.0
    ni = bs_fake(BS_MM; d = bs_data(BL_D; invnt_r = iv), public_agents = :regional)
    @test r("it reads inventory change, and no region it reads holds inventories in the \
             benchmark, so it is zero", readout(:regional, :inventories; region = BL_A); mm = ni)
    @test ok(readout(:regional, :inventories; region = BL_B); mm = ni)
    # unemployment held at ur0 where the wage clears, and passive outside behavioural_regions
    u(x) = readout(:regional, :unemployment; region = x)
    clr = bs_fake(BS_MM; labour = LabourClosure(beta = [Inf, 0.1, 0.1]))
    @test r("target \"unemployment, RegionA\": it reads unemployment held at ur0, so it is \
        constant on every run of this build and no instrument moves it; read a region with a \
        finite beta, or drop the target", u(BL_A); mm = clr)
    @test ok(u(BL_B); mm = clr)
    @test r("so it is constant", readout(:skill, :unemployment; region = BL_A, skill = "low");
            mm = clr)
    # a passive region reports zero, ur0 or NaN, as passive_unemployment asks
    pas = bs_fake(BS_MM; behavioural_regions = [BL_A])
    @test r("target \"unemployment, RegionB\": it reads the unemployment of passive regions, so \
             it is zero on every run of this build and no instrument moves it; read a \
             behavioural region, or drop the target", u(BL_B); mm = pas)
    @test r("it reads unemployment held at ur0, so it is constant", u(BL_B); mm = pas,
            dyn = _with(BS_DYN; passive_unemployment = :benchmark))
    @test r("target \"unemployment, RegionB\": it reads a passive region's unemployment, which \
             is NaN on every run of this build; set passive_unemployment = :benchmark, or drop \
             the target", u(BL_B); mm = pas,
            dyn = _with(BS_DYN; passive_unemployment = :nan))
    @test r("which is NaN on every run", readout_ratio(u(BL_A), u(BL_B)); mm = pas,
            dyn = _with(BS_DYN; passive_unemployment = :nan))
    # an index of a constant is one in every period, a ratio of constants constant
    @test r("so it is constant", readout_index(u(BL_A)); mm = clr)
    @test r("so it is constant", readout_ratio(u(BL_A), u(BL_A)); mm = clr)
    @test ok(readout_ratio(u(BL_A), u(BL_B)); mm = clr)
    # a user function is not inspected, and a column that merely stays flat in a run is no refusal
    @test ok(readout(res -> zeros(nrow(res.agg)), "zeros"))
    @test ok(readout(:regional, :debt; region = BL_A))
end

@testset "every frame column has a fixed-column entry" begin
    # every column any frame records, over the options that add columns
    cols = Set{Tuple{Symbol,Symbol}}()
    for pa in (:national, :regional), nb in (:trade, :current_account), les in (false, true),
        ef in (false, true), gas in (false, true),
        (bal, inc_t, fis_par) in ((false, false, false), (true, true, false), (true, false, true),
                                  (true, false, false))
        dc = (; debt = nothing, nfa = nothing, bal, inc_t, fis_pay = false, fis_kap = false,
              fis_par, fis_itr = false, ext = true, sacc = true,
              dyn = DynOptions(n_periods = 1, nfa_basis = nb, gas_accounts = gas),
              mm = (opts = ModelOptions(; public_agents = pa, les, emission_factors = ef),
                    d = nothing, dsh = nothing))
        fr = _dyn_frames(dc)
        for (f, df) in ((:agg, fr.agg), (:regional, fr.reg), (:sectoral, fr.sect),
                        (:skill, fr.skill)), c in names(df)
            eltype(df[!, c]) === Float64 && push!(cols, (f, Symbol(c)))
        end
    end
    missing_ = sort!(collect(setdiff(cols, keys(BASELINE_FIXED))))
    @test isempty(missing_)
    # and no entry names a column no frame records
    @test isempty(setdiff(keys(BASELINE_FIXED), cols))
    # a column without one is an internal error, not a silent pass
    @test_throws r"^agg nope has no entry in BASELINE_FIXED" _bl_fixed_column(
        _readout("x", :column; frame = :agg, column = :nope), BL_MM, BL_DYN,
        (paths = Set(), framed = false, frame_capital = :linked))
end

# two runs that differ in an instrument's driver, on the builds that hold columns fixed
const BL_FX_DYN = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.05 : 0.0,
    sector_accounts = true, report_detail = :extended, agg_units = :level)
bl_fx_runs(mm; kw...) = [run_dynamics(deepcopy(mm), _with(BL_FX_DYN;
    phil = (s, t) -> t >= 2 && startswith(s, BL_A * ":") ? p : 1.0, kw...)) for p in (0.98, 0.95)]
"Largest change of a frame column between the two runs, on rows `m`, relative to its size."
function bl_fx_move(rs, f, c; region = nothing)
    a, b = getproperty(rs[1], f), getproperty(rs[2], f)
    m = region === nothing ? trues(nrow(a)) : a.region .== region
    return maximum(abs.(a[m, c] .- b[m, c])) / max(1.0, maximum(abs.(a[m, c])))
end

@testset "each refusing rule: the column is fixed across instruments, a neighbour moves" begin
    ph = Instrument(driver = :phil, region = BL_A)
    tg(ro) = [Target(readout = ro, periods = 2:4, values = 1.0)]
    refused(ro, mm, frag) = bs_refuses(frag, ph; tg = tg(ro), mm, dyn = BL_FX_DYN)
    ok(ro, mm) = bs_design(ph; tg = tg(ro), mm, dyn = BL_FX_DYN) isa BaselineDesign
    rg(c, r) = readout(:regional, c; region = r)
    # a balanced budget, a clearing wage in RegionA, no migration and no energy goods
    mb = build(BL_D, ModelOptions(public_agents = :regional, fiscal = :balanced,
                                  fiscal_instrument = :lump_sum,
                                  labour = LabourClosure(beta = [Inf, 0.1, 0.1])))
    rb = bl_fx_runs(mb)
    for (f, c, r, ro, kind) in (
            (:agg, :government, nothing, readout(:agg, :government), "constant"),
            (:regional, :government, BL_A, rg(:government, BL_A), "constant"),
            (:regional, :debt, BL_A, rg(:debt, BL_A), "constant"),
            (:regional, :deficit, BL_A, rg(:deficit, BL_A), "constant"),
            (:regional, :mig_scale, BL_A, rg(:mig_scale, BL_A), "constant"),
            (:regional, :unemployment, BL_A, rg(:unemployment, BL_A), "constant"),
            (:regional, :household_energy, BL_A, rg(:household_energy, BL_A), "zero"),
            (:sectoral, :energy, nothing, readout(:sectoral, :energy; sector = :all), "zero"),
            (:sectoral, :energy_nominal, nothing, readout(:sectoral, :energy_nominal;
                                                          sector = :all), "zero"))
        @test bl_fx_move(rb, f, c; region = r) <= 1e-12
        @test refused(ro, mb, "so it is $kind on every run of this build")
    end
    # the skill tiers on their own build: the clearing wage holds each of RegionA's tiers
    mk = build(BL_D, ModelOptions(skills = true, labour = LabourClosure(beta = [Inf, 0.1, 0.1])))
    ra, rb2 = (x.skill for x in bl_fx_runs(mk))
    for (r, fixed) in ((BL_A, true), (BL_B, false))
        m = (ra.region .== r) .& (ra.skill .== "low")
        mv = maximum(abs.(ra.unemployment[m] .- rb2.unemployment[m]))
        @test fixed ? mv <= 1e-12 : mv > 1e-9
        su = readout(:skill, :unemployment; region = r, skill = "low")
        @test fixed ? refused(su, mk, "so it is constant") : ok(su, mk)
    end
    # next to them, columns the instrument moves are targets
    for (f, c, r) in ((:regional, :gdp, BL_A), (:regional, :tax_revenue, BL_A),
                      (:regional, :unemployment, BL_B), (:agg, :investment, nothing))
        @test bl_fx_move(rb, f, c; region = r) > 1e-6
    end
    @test ok(rg(:tax_revenue, BL_A), mb) && ok(rg(:unemployment, BL_B), mb) &&
          ok(readout(:agg, :investment), mb)
    # a debt target steers the deficit, so the balanced budget no longer holds it
    dt =_with(BL_FX_DYN; debt_accumulation = :deficit, debt_target = (r, t) -> 0.02)
    @test bs_design(ph; tg = tg(rg(:deficit, BL_A)), mm = mb, dyn = dt) isa BaselineDesign
    # a national fiscal scope still allocates spending across the regions
    ms = build(BL_D, ModelOptions(public_agents = :regional, fiscal = :balanced,
                                  fiscal_instrument = :lump_sum, fiscal_scope = :national))
    rs = bl_fx_runs(ms)
    @test bl_fx_move(rs, :regional, :government; region = BL_A) > 1e-6
    @test bl_fx_move(rs, :agg, :government) <= 1e-12
    @test ok(rg(:government, BL_A), ms)
    @test refused(readout(:agg, :government), ms, "so it is constant")
    # no emissions or inventories anywhere, the inventories booked as investment, as loaded
    mz = build(load_data(datadir("small_clean")), ModelOptions(public_agents = :regional))
    rz = bl_fx_runs(mz)
    for (f, c, r, ro) in ((:agg, :co2, nothing, readout(:agg, :co2)),
                          (:agg, :inventories, nothing, readout(:agg, :inventories)),
                          (:regional, :co2, BL_A, rg(:co2, BL_A)),
                          (:regional, :co2_footprint, BL_A, rg(:co2_footprint, BL_A)),
                          (:regional, :inventories, BL_A, rg(:inventories, BL_A)),
                          (:sectoral, :co2, nothing, readout(:sectoral, :co2; sector = :all)))
        @test bl_fx_move(rz, f, c; region = r) <= 1e-12
        @test maximum(abs, getproperty(rz[1], f)[!, c]) == 0
        @test refused(ro, mz, "so it is zero on every run of this build")
    end
    # a border that no benchmark cell crosses stays closed, each way on its own
    for (name, cases) in (("small_island", (("RegionC", true, true), (BL_A, false, false))),
                          ("small_closed", ((BL_A, true, true),)),
                          ("small_no_exports", ((BL_A, true, false),)),
                          ("small_no_imports", ((BL_A, false, true),)))
        mt = build(load_data(datadir(name)), ModelOptions())
        rt = bl_fx_runs(mt)
        one = length(mt.d.regions) == 1
        for (r, xz, mz) in cases, (c, z) in ((:exports, xz), (:imports, mz)),
            (f, reg, ro) in ((:regional, r, rg(c, r)), (:agg, nothing, readout(:agg, c)))
            # the world's trade is the one region's on its own table, and moves on the island's
            zero = f === :agg ? one && z : z
            if zero
                rows(x) = reg === nothing ? trues(nrow(x)) : x.region .== reg
                @test all(x -> all(==(0), getproperty(x, f)[rows(getproperty(x, f)), c]), rt)
                @test refused(ro, mt, "so it is zero on every run of this build")
            else
                @test bl_fx_move(rt, f, c; region = reg) > 1e-6
                @test ok(ro, mt)
            end
        end
        # a lone region without an external account holds no foreign assets
        one || continue
        lone = zero_sum(mt.d, mt.opts)
        @test lone == (name == "small_closed")
        if lone
            @test all(x -> all(==(0), x.regional.nfa), rt)
            @test refused(rg(:nfa, BL_A), mt, "so it is zero on every run of this build")
        else
            @test bl_fx_move(rt, :regional, :nfa) > 1e-6
            @test ok(rg(:nfa, BL_A), mt)
        end
    end
    # RegionA alone without emissions or inventories; under :fuel its rows carry no CO2 either
    da = load_data(datadir("small_a_clean"))
    for he in (:consumption, :fuel)
        o = ModelOptions(public_agents = :regional, household_emissions = he)
        # under :fuel the shipped household rows carry little fuel, as the build notes
        ma1 = he === :consumption ? build(da, o) : test_warns(() -> build(da, o),
            r"^household_emissions = :fuel: fuel is under half of the household's purchases ")
        r1 = bl_fx_runs(ma1)
        for c in (:co2, :inventories)
            @test bl_fx_move(r1, :regional, c; region = BL_A) <= 1e-12
            @test refused(rg(c, BL_A), ma1, "so it is zero")
            # RegionB still emits and holds inventories, and the world total moves with it
            @test bl_fx_move(r1, :regional, c; region = BL_B) > 1e-9
            @test ok(rg(c, BL_B), ma1) && ok(readout(:agg, c), ma1)
        end
        # RegionA's footprint carries what RegionB emits into its demand
        @test bl_fx_move(r1, :regional, :co2_footprint; region = BL_A) > 1e-9
        @test ok(rg(:co2_footprint, BL_A), ma1)
    end
end

@testset "inert keys: dropped and printed, or refused" begin
    d0, s0 = copy(BL_D.l0), copy(BL_D.l0_skill)
    d0[1], s0[1, :] = 0, zeros(size(s0, 2))
    dl = bs_fake(BS_MM; d = bs_data(BL_D; l0 = d0, l0_skill = s0))
    s1 = BS_SA[1]
    ph(; kw...) = Instrument(; driver = :phil, region = BL_A, kw...)
    ds = bs_design(ph(); mm = dl)
    @test ds.blocks[1].dropped == [(s1,)] && ds.blocks[1].inert_why == ["no labour"]
    txt = "BaselineDesign: 5 parameters from 1 instrument, 1 target in 3 rows over 4 periods\n  \
           instrument \"phil #1\" dropped $s1 as inert: it has no labour in the benchmark"
    @test sprint(show, ds) == txt
    @test sprint(show, MIME"text/plain"(), ds) == txt
    # :drop is the default, and leaves the design as it was
    dd = bs_design(ph(inert = :drop); mm = dl)
    @test all(isequal(getfield(dd, f), getfield(ds, f)) for f in fieldnames(BaselineDesign)
              if f !== :spec)
    # :refuse names each inert key and why
    @test bs_refuses("instrument \"phil #1\": inert = :refuse, and phil does not move $s1, which \
        has no labour in the benchmark; narrow the selection, or set inert = :drop",
                     ph(inert = :refuse); mm = dl)
    beh = bs_fake(BS_MM; behavioural_regions = [BL_A])
    wc = "which has no wage curve outside behavioural_regions or where beta = Inf clears the \
          wage in the benchmark"
    @test bl_msg(() -> bs_design(Instrument(driver = :wint, region = :all, inert = :refuse);
                                 mm = beh)) == "instrument \"wint #1\": inert = :refuse, and wint \
        does not move RegionB, $wc; RoW, $wc; narrow the selection, or set inert = :drop"
    # a selection with no inert key designs alike under either, and prints its sizes alone
    a, b = bs_design(ph(); mm = BS_MM), bs_design(ph(inert = :refuse); mm = BS_MM)
    @test a.names == b.names && a.E == b.E && isempty(a.blocks[1].dropped)
    @test sprint(show, a) == "BaselineDesign: 6 parameters from 1 instrument, 1 target in 3 \
                              rows over 4 periods"
    @test bs_refuses("instrument \"phil #1\": unknown inert :keep; pick from :drop, :refuse",
                     ph(inert = :keep))
end

@testset "targets flatten and read" begin
    gd = readout(:regional, :gdp; region = BL_A)
    fx = readout(res -> res.agg.co2 ./ res.agg.gdp, "intensity")
    ts = [Target(readout = gd, periods = [2, 4], values = [3.0, -2.0]),
          Target(readout = gd, periods = 3:4, values = [2.0, -4.0], sd = 0.1,
                 sd_kind = :relative, label = "rel"),
          Target(readout = readout_index(gd; base = 2), periods = [3], values = 0.0, sd = 0.1),
          Target(readout = fx, periods = 2:4, values = 1.0, sd = [0.1, 0.2, 0.3])]
    sp = BaselineSpec(instruments = [Instrument(driver = :phil, region = BL_B)], targets = ts,
                      hard_sd = 1e-5, frame = :none)
    ds = baseline_design(sp, BL_MM, BL_DYN)
    tg = ds.targets
    @test tg.target == [1, 1, 2, 2, 3, 4, 4, 4] && tg.period == [2, 4, 3, 4, 3, 2, 3, 4]
    @test tg.value == [3.0, -2.0, 2.0, -4.0, 0.0, 1.0, 1.0, 1.0]
    @test tg.sd ≈ [3e-5, 2e-5, 0.2, 0.4, 0.1, 0.1, 0.2, 0.3] rtol = 1e-15
    # a zero value scales no exact or relative sd, so it takes one in the readout's units
    zt(; kw...) = bl_msg(() -> baseline_design(BaselineSpec(instruments = sp.instruments,
        targets = [Target(; readout = gd, periods = [2, 3], values = [1.0, 0.0], kw...)],
        frame = :none), BL_MM, BL_DYN))
    @test zt() == "target \"gdp, RegionA\": its value in period 3 is zero, which scales no exact \
                   sd; give an sd in the readout's units with sd_kind = :absolute"
    @test zt(sd = 0.1, sd_kind = :relative) == "target \"gdp, RegionA\": its value in period 3 is \
        zero, which scales no relative sd; give an sd in the readout's units with sd_kind = \
        :absolute"
    @test tg.exact == [true, true, false, false, false, false, false, false]
    @test tg.name[3] == "rel, period 3" && tg.name[1] == "gdp, RegionA, period 2"
    v = baseline_read(ds, BL_RES, BL_MM, BL_DYN)
    g, ix, f = bl_val(gd), bl_val(readout_index(gd; base = 2)), bl_val(fx)
    @test v == [g[2], g[4], g[3], g[4], ix[3], f[2], f[3], f[4]]
    # a truncated run reads NaN past its end
    d = load_data(datadir("small_one_region"))
    dy = dynoff(n_periods = 3, pwm = (s, t) -> t >= 2 ? 1.2 : 1.0, solve_continuation = :none)
    mm = build(d, ModelOptions())
    res = test_warns(() -> run_dynamics(mm, dy),
                     r"^period 2: [A-Z_]+; trajectory truncated at period 1$")
    gw = readout(:regional, :gdp; region = :all)
    sp = BaselineSpec(instruments = [Instrument(driver = :lref, region = :all)],
                      targets = [Target(readout = gw, periods = 2:3, values = 1.0),
                                 Target(readout = readout_index(gw), periods = [2], values = 1.0)],
                      frame = :none)
    @test all(isnan, baseline_read(baseline_design(sp, mm, dy), res, mm, dy))
end

@testset "priors" begin
    ds = bs_design(Instrument(driver = :phil, region = BL_A, prior = bs_draw(6),
                              profile = :piecewise, breaks = [3]))
    @test ds.p0 == ds.e0 == [bs_draw(6); bs_draw(6)] && ds.esd == ones(12)
    ds = bs_design(Instrument(driver = :phil, region = BL_A, across = :common, prior = 0.01,
                              prior_sd = 0.2, profile = :free))
    @test ds.p0 == ds.e0 == fill(0.01, 3) && ds.esd == fill(0.2, 3)
    @test ds.enames == ["phil #1, periods $t-$t" for t in 2:4]
    w = collect(1.0:6)
    mu = [0.02, -0.01, 0.03, 0.0, 0.01, -0.02]
    mu[end] = -dot(w[1:5], mu[1:5]) / w[6]
    ds = bs_design(Instrument(driver = :phil, region = BL_A, across = :mean_zero, weights = w,
                              prior = mu, prior_sd = 0.5, prior_weights = w))
    @test ds.E * ds.p0 ≈ ds.e0 rtol = 1e-14
    @test ds.e0 == mu
    @test ds.esd ≈ 0.5 ./ sqrt.(w ./ 3.5) rtol = 1e-15
    va = [sum(BL_D.l0[j] + BL_D.kd0[j] for j in sectors_in(BL_D, ri)) for ri in 1:3]
    ds = bs_design(Instrument(driver = :lref, region = :all, prior_sd = [0.1, 0.2, 0.3],
                              prior_weights = :value_added, periods = 3:4))
    @test ds.esd ≈ [0.1, 0.2, 0.3] ./ sqrt.(va ./ (sum(va) / 3)) rtol = 1e-14
    @test ds.p0 == zeros(3) && ds.lower == fill(-Inf, 3)
end

# the growth frame: the scale indices from the driver paths
const GF_SK = bs_fake(BS_MM; baseline_scale = true)
const GF_PL = bs_fake(BL_MM0; baseline_scale = true)
const GF_DYN = dynoff(n_periods = 4)
const GF_W = BL_D.bhi_r ./ sum(BL_D.bhi_r)
const GF_R = BL_D.regions
"The frame's four indices of `f` over periods 1:6, past the horizon included."
gf_ix(f) = (s = [f.scale(r, t) for r in GF_R, t in 1:6], n = [f.scale_pop(r, t) for r in GF_R,
            t in 1:6], k = [f.kref(r, t) for r in GF_R, t in 1:6], x = f.scale_external.(1:6))
"A table over regions and periods 1:6 from f(region index, period), held past period 4."
gf_tab(f) = [f(ri, min(t, 4)) for ri in eachindex(GF_R), t in 1:6]
gf_frame(mm = GF_PL; kw...) = growth_frame(mm, _with(GF_DYN; kw...))
gf_refuses(frag, mm = GF_PL; fk = (;), kw...) = bl_refuses(() -> growth_frame(mm,
    _with(GF_DYN; kw...); fk...), frag)
"The labour-weighted mean of x over the sectors of region ri, its hand form."
gf_mean(ri, x) = (J = sectors_in(BL_D, ri);
                  sum(BL_D.l0[J] .* x.(BL_D.sectors[J])) / sum(BL_D.l0[J]))

@testset "growth frame indices" begin
    pw(g) = (r, t) -> g^(t - 1)
    # extensive, intensive and mixed growth: every index on the one path
    for (kw, s, n) in (((lref = pw(1.02),), 1.02, 1.02), ((phil = pw(1.03),), 1.03, 1.0),
                       ((lref = pw(1.01), phil = pw(1.015)), 1.01 * 1.015, 1.01))
        ix = gf_ix(gf_frame(; kw...))
        e = gf_tab((ri, t) -> s^(t - 1))
        @test ix.s ≈ e rtol = 1e-15
        @test ix.n == gf_tab((ri, t) -> n^(t - 1))
        @test ix.k == ix.s
        @test ix.x ≈ e[1, :] rtol = 1e-15
    end
    @test gf_ix(gf_frame(; lref = pw(1.02))).s == gf_tab((ri, t) -> 1.02^(t - 1))
    # unequal regional growth: the external index on the core's national weights
    g = [1.03, 1.01, 1.0]
    ix = gf_ix(gf_frame(; lref = (r, t) -> g[findfirst(==(r), GF_R)]^(t - 1)))
    @test ix.s == ix.n == ix.k == gf_tab((ri, t) -> g[ri]^(t - 1))
    @test ix.x ≈ [1 + sum(GF_W .* (g .^ (min(t, 4) - 1) .- 1)) for t in 1:6] rtol = 1e-15
    # sector-heterogeneous productivity: the benchmark-labour-weighted mean
    ph(s, t) = t == 1 ? 1.0 : 1 + 0.01 * (t - 1) * (1 + findfirst(==(s), BL_D.sectors) % 4)
    ix = gf_ix(gf_frame(; phil = ph))
    @test ix.s ≈ gf_tab((ri, t) -> gf_mean(ri, s -> ph(s, t))) rtol = 1e-14
    @test ix.n == ones(3, 6) && ix.k == ix.s
    # skills: lref_skill on the tiers' labour, phil times phils on each sector's tier labour
    ls(r, k, t) = 1 + 0.02 * (t - 1) * findfirst(==(k), BL_D.skills)
    pk(s, k, t) = 1 + 0.01 * (t - 1) * (findfirst(==(k), BL_D.skills) + (startswith(s, BL_A) ?
                                                                         1 : 0))
    ix = gf_ix(gf_frame(GF_SK; lref = pw(1.01), lref_skill = ls, phil = ph, phils = pk))
    S = BL_D.l0_skill
    function hand(ri, t)
        J, K = sectors_in(BL_D, ri), eachindex(BL_D.skills)
        wk = [sum(S[J, k]) for k in K]
        l = 1.01^(t - 1) * sum(wk .* [ls("", BL_D.skills[k], t) for k in K]) / sum(wk)
        a = sum(S[j, k] * ph(BL_D.sectors[j], t) * pk(BL_D.sectors[j], BL_D.skills[k], t)
                for j in J for k in K) / sum(S[J, :])
        return l, l * a
    end
    @test ix.n ≈ gf_tab((ri, t) -> hand(ri, t)[1]) rtol = 1e-14
    @test ix.s ≈ gf_tab((ri, t) -> hand(ri, t)[2]) rtol = 1e-14
    @test any(ix.n .!= ix.s) && any(ix.n .!= 1)
    # drivers at one give every index exactly one
    @test gf_ix(gf_frame(GF_SK)) == (s = ones(3, 6), n = ones(3, 6), k = ones(3, 6), x = ones(6))
end

@testset "growth frame: what it leaves, and its refusals" begin
    g2(r, t) = 1.02^(t - 1)
    k5, x5 = (r, t) -> 1.05, t -> 1.05
    f = gf_frame(; lref = g2)
    @test growth_frame(GF_PL, _with(GF_DYN; lref = g2); keep_kref = [BL_A]).kref(BL_A, 3) == 1.0
    @test growth_frame(GF_PL, _with(GF_DYN; lref = g2); keep_kref = [BL_A]).kref(BL_B, 3) ==
          f.scale(BL_B, 3)
    # the stock accumulates or is solved, so kref is left
    ac = _with(GF_DYN; lref = g2, capital_accum = true)
    @test growth_frame(GF_PL, ac).kref === ac.kref
    @test gf_frame(bs_fake(BL_MM0; baseline_scale = true, capital_supply = :return);
                   lref = g2).kref === GF_DYN.kref
    # the closed table has no external account
    @test gf_frame(bs_fake(BL_MM0; baseline_scale = true, trade = :mrio);
                   lref = g2).scale_external === GF_DYN.scale_external
    uk = _with(GF_DYN; lref = g2, kref = k5, scale_external = x5)
    fu = growth_frame(GF_PL, uk; external = :user, capital = :user)
    @test fu.kref === k5 && fu.scale_external === x5 && fu.scale(BL_A, 3) == 1.02^2
    # refusals, each with its fix
    @test gf_refuses("the growth frame sets the scale indices, which baseline_scale = false \
        does not build; build with ModelOptions(baseline_scale = true), or do not frame", BL_MM0)
    @test gf_refuses("the growth frame sets scale from the driver paths, and dyn gives scale of \
        RegionA as 1.05 in period 2; leave scale and scale_pop at their defaults, or do not \
        frame"; scale = k5)
    @test gf_refuses("sets scale_pop from the driver paths"; scale_pop = (r, t) -> t == 3 ? 2.0 :
                                                                                  1.0)
    @test gf_refuses("the growth frame sets kref from scale under capital = :linked, and dyn gives \
        kref of RegionA as 1.05 in period 2; set capital = :user, or leave kref at 1"; kref = k5)
    @test gf_refuses("the growth frame sets scale_external from the regions' scale under \
        external = :regions, and dyn gives 1.05 in period 2; set external = :user";
                     scale_external = x5)
    @test gf_refuses("growth frame: unknown external :world; pick from :regions, :user";
                     fk = (external = :world,))
    @test gf_refuses("growth frame: unknown capital :stock; pick from :linked, :user";
                     fk = (capital = :stock,))
    @test gf_refuses("growth frame: keep_kref names Nowhere, not a region of this dataset";
                     fk = (keep_kref = ["Nowhere"],))
    @test gf_refuses("growth frame: period 3: lref of RegionB is 0.0; the frame's indices need a \
        positive, finite driver; give one"; lref = (r, t) -> r == BL_B && t == 3 ? 0.0 : 1.0)
    @test gf_refuses("period 2: phil of $(BS_SA[1]) is NaN";
                     phil = (s, t) -> s == BS_SA[1] ? NaN : 1.0)
    @test gf_refuses("period 4: phils of $(BS_SA[2]), low is -1.0", GF_SK;
                     phils = (s, k, t) -> s == BS_SA[2] && t == 4 ? -1.0 : 1.0)
end

@testset "the frame in the calibration" begin
    ins = (Instrument(driver = :phil, region = BL_A, across = :common),
           Instrument(driver = :lref, region = BL_B))
    sp(fr, i = ins; kw...) = BaselineSpec(; instruments = collect(Instrument, i),
                                          targets = [BS_TG], frame = fr, kw...)
    ds = baseline_design(sp(:linked), GF_PL, GF_DYN)
    p = [0.01, 0.02]
    wd = baseline_dyn(ds, GF_DYN, p)
    s(t, ri) = ri == 1 ? exp((t - 1) * p[1]) : ri == 2 ? exp((t - 1) * p[2]) : 1.0
    T = 1:6
    @test [wd.scale(r, t) for r in GF_R, t in T] ≈ gf_tab((ri, t) -> s(t, ri)) rtol = 1e-14
    @test [wd.scale_pop(r, t) for r in GF_R, t in T] ≈
          gf_tab((ri, t) -> ri == 2 ? s(t, ri) : 1.0) rtol = 1e-14
    @test [wd.kref(r, t) for r in GF_R, t in T] == [wd.scale(r, t) for r in GF_R, t in T]
    @test wd.scale_external.(T) ≈ [1 + sum(GF_W[ri] * (s(min(t, 4), ri) - 1) for ri in 1:3)
                                   for t in T] rtol = 1e-14
    # a kref instrument states its region's stock, and the frame links the others
    dk = baseline_design(sp(:linked, (Instrument(driver = :kref, region = BL_A), ins[2])),
                         GF_PL, GF_DYN)
    @test dk.frame.keep == [BL_A]
    wk = baseline_dyn(dk, GF_DYN, p)
    @test [wk.kref(BL_A, t) for t in 2:4] ≈ exp.((1:3) .* p[1]) rtol = 1e-14
    @test [wk.kref(BL_B, t) for t in 2:4] == [wk.scale(BL_B, t) for t in 2:4]
    @test wk.scale(BL_A, 3) == 1.0
    # frame = :none applies nothing
    wn = baseline_dyn(baseline_design(sp(:none), GF_PL, GF_DYN), GF_DYN, p)
    @test all(f -> getfield(wn, f) === getfield(GF_DYN, f),
              (:scale, :scale_pop, :kref, :scale_external))
    # the spec's frame refusals, before any run
    r(frag, fr = :linked; mm = GF_PL, dyn = GF_DYN, kw...) = bl_refuses(() ->
        baseline_design(sp(fr; kw...), mm, dyn), frag)
    @test r("the growth frame sets the scale indices, which baseline_scale = false does not \
        build; build with ModelOptions(baseline_scale = true), or set frame = :none"; mm = BS_MM)
    @test r("baseline spec: frame = :linked ties the wage rule to productivity, which \
        labour_index = :none unties; set labour_index = :productivity, or frame = :fitted";
            dyn = _with(GF_DYN; labour_index = :none))
    @test baseline_design(sp(:fitted), GF_PL, _with(GF_DYN; labour_index = :none)) isa
          BaselineDesign
    @test r("and dyn gives kref of RegionA as 1.05 in period 2; set frame_capital = :user, or \
        leave kref at 1", :fitted; dyn = _with(GF_DYN; kref = (r, t) -> 1.05))
    @test baseline_design(sp(:linked; frame_capital = :user), GF_PL,
                          _with(GF_DYN; kref = (r, t) -> 1.05)) isa BaselineDesign
    @test r("under frame_external = :regions, and dyn gives 1.05 in period 2; set frame_external \
        = :user"; dyn = _with(GF_DYN; scale_external = t -> 1.05))
    @test r("leave scale and scale_pop at their defaults, or set frame = :none";
            dyn = _with(GF_DYN; scale = (r, t) -> 1.05))
    @test r("growth frame: period 2: phil of $(BS_SA[1]) is -1.0";
            dyn = _with(GF_DYN; phil = (s, t) -> -1.0))
end

const GF_MM = build(BL_D, ModelOptions(baseline_scale = true))
const GF_SHOCK = dynoff(n_periods = 4, epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0)

@testset "framed runs: at zero, and on the balanced path" begin
    ins = [Instrument(driver = :phil, region = :all, across = :common),
           Instrument(driver = :lref, region = :all, across = :common)]
    ds = baseline_design(BaselineSpec(instruments = ins, targets = [BS_TG]), GF_MM, GF_SHOCK)
    plain = run_dynamics(deepcopy(GF_MM), GF_SHOCK)
    zero = baseline_dyn(ds, GF_SHOCK, zeros(2))
    @test zero.scale isa Function && zero.scale(BL_A, 3) === 1.0
    @test bs_same(run_dynamics(deepcopy(GF_MM), zero), plain)
    # one growth rate in every region: the run is on the balanced path of the flat twin
    p = [0.012, 0.007]
    bd = baseline_dyn(ds, GF_SHOCK, p)
    res = run_dynamics(deepcopy(GF_MM), bd)
    @test nrow(res.agg) == 4 && all(==("LOCALLY_SOLVED"), res.status.status)
    ix = (s = t -> exp((t - 1) * sum(p)), n = t -> exp((t - 1) * p[2]), k = t -> 1.0,
          over = Dict(), law = _growth_law(GF_SHOCK))
    @test isempty(growth_off_path(growth_deviations(res, ix, GF_MM, bd; ref = plain)))
    @test maximum(abs, res.agg.gdp ./ plain.agg.gdp .- exp.((0:3) .* sum(p))) < 1e-7
end

# columns fixed only on some builds, or only for the design's instruments: two runs each
@testset "fixed for the design: pegs, lending, labour, capital, budgets, migration" begin
    ph = Instrument(driver = :phil, region = BL_A)
    rg(c, r) = readout(:regional, c; region = r)
    msg(ro, mm, ins = (ph,); dyn = BL_FX_DYN, kw...) = bl_msg(() -> baseline_design(
        BaselineSpec(; instruments = collect(Instrument, ins), frame = :none, kw...,
                     targets = [Target(readout = ro, periods = 2:4, values = 1.0)]), mm, dyn))
    full(lab, kind, why, fix) = "target \"$lab\": it reads $why, so it is $kind on every run of \
        this build and no instrument moves it; $fix, or drop the target"
    runs(mm, f; at = BL_A, kw...) = [run_dynamics(deepcopy(mm), _with(BL_FX_DYN; kw...,
        f => (a...) -> a[end] >= 2 && startswith(a[1], at) ? p : 1.0)) for p in (0.98, 0.95)]
    rel(rs, f, c, r) = bl_fx_move(rs, f, c; region = r)
    pegs = Any[]
    # a lever that pegs its region's index absolutely holds it; the residual region floats
    for (num, c, free) in ((:cpi, :cpi, :wage), (:wage, :wage, :cpi))
        mp = build(BL_D, ModelOptions(external = fixed_real_exchange(scope = :regional,
                                                                      numeraire = num)))
        rp = runs(mp, :phil)
        @test rel(rp, :regional, c, BL_A) <= 1e-14 && rel(rp, :regional, c, "RoW") > 1e-6
        @test rel(rp, :regional, free, BL_A) > 1e-6
        @test msg(rg(c, BL_A), mp) == full("$c, RegionA", "constant",
            "the $c its foreign-savings lever pegs", "read a price the peg leaves free")
        @test msg(rg(c, "RoW"), mp) === msg(rg(free, BL_A), mp) === nothing
        push!(pegs, (mp, rp))
    end
    # where the external account prices nothing, the levers peg the regions' CPIs together
    mr = build(BL_D, ModelOptions(external = fixed_foreign_savings(scope = :regional)))
    rr = runs(mr, :phil)
    q(r, x) = r.regional.cpi[r.regional.region .== x]
    @test maximum(abs.(q(rr[1], BL_A) ./ q(rr[1], "RoW") .- q(rr[2], BL_A) ./ q(rr[2], "RoW"))) <=
          1e-14
    @test rel(rr, :regional, :cpi, BL_A) > 1e-4
    cr = readout_ratio(rg(:cpi, BL_A), rg(:cpi, "RoW"))
    @test msg(cr, mr) == full("cpi, RegionA / cpi, RoW", "constant",
        "two regions' cpi, which their levers peg together", "read one region's cpi")
    @test msg(rg(:cpi, BL_A), mr) === nothing
    mw = build(BL_D, ModelOptions(external = ExternalClosure(scope = :regional, numeraire = :wage)))
    push!(pegs, (mr, rr), (mw, runs(mw, :phil)))
    # no peg holds a sector's price or a region's rental
    sp(x, s) = x.sectoral[x.sectoral.sector .== s, :price]
    sm(rs, s) = maximum(abs.(sp(rs[1], s) .- sp(rs[2], s)))
    for (m, r) in pegs
        @test all(s -> sm(r, s) > 1e-5, BL_D.sectors)
        @test all(x -> rel(r, :regional, :rental, x) > 1e-4, BL_D.regions)
        @test msg(readout(:sectoral, :price; sector = "RoW:g1"), m) ===
              msg(rg(:rental, BL_A), m) === nothing
    end
    # a pegged region's lever moves; at a fixed rate the external account replaces the residual's
    fs(r, x) = rel(r, :regional, :foreign_savings, x)
    for (m, r) in pegs
        rer = m.opts.external.balance === :fixed_rer
        @test fs(r, BL_A) > 1e-3 && fs(r, BL_B) > 1e-3
        @test msg(rg(:foreign_savings, BL_A), m) === nothing
        row(x) = x.regional.foreign_savings[x.regional.region .== "RoW"]
        @test rer ? all(x -> all(==(0), row(x)), r) : fs(r, "RoW") > 1e-3
        @test msg(rg(:foreign_savings, "RoW"), m) == (rer ? full("foreign_savings, RoW", "zero",
            "a lever the external account replaces", "read a pegged region") : nothing)
    end
    # without an external account the residual absorbs the levers at a fixed rate too
    mo = build(BL_D, ModelOptions(trade = :mrio, external = fixed_real_exchange()))
    @test fs(runs(mo, :phil), "RoW") > 1e-3 && msg(rg(:foreign_savings, "RoW"), mo) === nothing
    # an :auto scope places no lever on a household, and a pooled investment none either
    for (o, fix) in ((ModelOptions(), "set external scope = :regional"),
                     (ModelOptions(investment = :saving, external = fixed_real_exchange()),
                      "set investment = :budget and external scope = :regional"))
        m0 = build(BL_D, o)
        @test all(x -> all(==(0), x.regional.foreign_savings), runs(m0, :phil))
        @test msg(rg(:foreign_savings, BL_A), m0) == full("foreign_savings, RegionA", "zero",
            "a lever this build does not place", fix)
    end
    # the levers net to zero at prices, so the column is read for one region and never summed
    ma = first(pegs[3])
    fa = readout(:regional, :foreign_savings; region = [BL_A, BL_B])
    @test bl_msg(() -> check_readout(fa, ma, BL_FX_DYN)) == "readout \"$(fa.label)\": regional \
        foreign_savings is not additive, so it is read for one key and not summed over 2 regions; \
        select one key"
    # the lever crosses zero: a zero value takes an absolute sd
    fz(; kw...) = bl_msg(() -> baseline_design(BaselineSpec(instruments = [ph], frame = :none,
        targets = [Target(; readout = rg(:foreign_savings, BL_A), periods = [2, 3],
                          values = [-1.0e5, 0.0], kw...)]), ma, BL_FX_DYN))
    @test fz() == "target \"foreign_savings, RegionA\": its value in period 3 is zero, which \
        scales no exact sd; give an sd in the readout's units with sd_kind = :absolute"
    @test fz(sd = 1.0e3, sd_kind = :absolute) === nothing
    # a lending target holds net lending, which the plain closure moves
    for (tgt, fixed, dk) in ((:benchmark, true, (;)), (:path, true, (ca_path = (r, t) -> 0.01,)),
                             (:none, false, (;)))
        ext = tgt === :none ? ExternalClosure() :
              fixed_foreign_savings(scope = :regional, target = tgt)
        ml = build(BL_D, ModelOptions(public_agents = :regional, external = ext))
        rl = runs(ml, :phil; dk...)
        m = rel(rl, :regional, :net_lending, BL_A)
        @test fixed ? m <= 1e-12 : m > 1e-3
        # the residual region lends what the others borrow, so it holds to rounding too
        @test fixed ? rel(rl, :regional, :net_lending, "RoW") <= 5e-12 : true
        @test msg(rg(:net_lending, BL_A), ml; dyn = _with(BL_FX_DYN; dk...)) == (fixed ?
            full("net_lending, RegionA", "constant", "net lending, held by the target = :$tgt",
                 "set the external target to :none") : nothing)
    end
    # domestic ownership books no equity flow, unless new capital is owned by its savers
    dq = (nfa_basis = :current_account,)
    nr = length(BL_D.regions)
    for (oo, acc, fixed) in (((;), false, true), ((new_capital_ownership = :saving,), true, false),
                             ((capital_ownership = Matrix{Float64}(I, nr, nr),), false, true))
        me = build(BL_D, ModelOptions(; public_agents = :regional, tax_incidence = :source_region,
                                      oo...))
        dy = _with(BL_FX_DYN; dq..., capital_accum = acc)
        re = runs(me, :phil; dq..., capital_accum = acc)
        @test fixed ? all(x -> all(==(0), x.regional.equity_flow), re) :
              rel(re, :regional, :equity_flow, BL_A) > 1e-3
        @test msg(rg(:equity_flow, BL_A), me; dyn = dy) == (fixed ? full("equity_flow, RegionA",
            "zero", "equity flows, and every claim is domestic", "set capital_ownership = :data") :
            nothing)
        # owned by its savers, new capital needs accumulation to form, and the run says so
        acc && @test bl_msg(() -> run_dynamics(deepcopy(me), _with(BL_FX_DYN; dq...))) ==
                     "new_capital_ownership = :saving allocates new capital, and capital_accum = \
                     false forms none"
    end
    # beta = Inf in RegionA: its employment is its supply, which lref moves and phil does not
    mk = build(BL_D, ModelOptions(skills = true, labour = LabourClosure(beta = [Inf, 0.1, 0.1])))
    # where the frames record no lending row or equity flow, the readout is refused before a run
    @test msg(rg(:net_lending, BL_A), mk) == "readout \"net_lending, RegionA\": regional \
        net_lending is each regional agent's lending row; build with ModelOptions(public_agents \
        = :regional)"
    @test msg(rg(:equity_flow, BL_A), mk) == "readout \"equity_flow, RegionA\": regional \
        equity_flow is recorded where the foreign stock follows the current account; set \
        nfa_basis = :current_account"
    kp, kl = runs(mk, :phil), runs(mk, :lref)
    lr = Instrument(driver = :lref, region = BL_A)
    sk(c, r) = readout(:skill, c; region = r, skill = "low")
    for (f, c, ro) in ((:regional, :employment, rg(:employment, BL_A)),
                       (:regional, :heads, rg(:heads, BL_A)), (:regional, :hours, rg(:hours, BL_A)),
                       (:skill, :employment, sk(:employment, BL_A)),
                       (:skill, :labour_scale, sk(:labour_scale, BL_A)))
        # every tier of RegionA clears, so the skill rows of the region are read together
        @test rel(kp, f, c, BL_A) == 0
        @test rel(kl, f, c, BL_A) > 1e-3
        why = c === :labour_scale ? "the labour scale, which only lref and migration move" :
              "$c that a clearing wage holds at the supply"
        fix = c === :labour_scale ? "instrument lref or lref_skill there" : "instrument lref there"
        @test msg(ro, mk) == full(ro.label, "constant", why, fix)
        @test msg(ro, mk, (ph, lr)) === nothing
        # an lref instrument elsewhere leaves RegionA's supply alone
        @test msg(ro, mk, (ph, Instrument(driver = :lref, region = BL_B))) == msg(ro, mk)
    end
    @test rel(kp, :regional, :employment, BL_B) > 1e-6 && msg(rg(:employment, BL_B), mk) === nothing
    # the same rule on a second table: RegionC of the island clears
    di = load_data(datadir("small_island"))
    mi = build(di, ModelOptions(skills = true, labour = LabourClosure(beta = [Inf, 0.1, 0.1, Inf])))
    ip, il = (runs(mi, f; at = "RegionC") for f in (:phil, :lref))
    lc = Instrument(driver = :lref, region = "RegionC")
    for (f, c, ro) in ((:regional, :employment, rg(:employment, "RegionC")),
                       (:skill, :labour_scale, readout(:skill, :labour_scale; region = "RegionC",
                                                       skill = di.skills[1])))
        @test rel(ip, f, c, "RegionC") == 0 && rel(il, f, c, "RegionC") > 1e-2
        @test msg(ro, mi) == (c === :employment ? full(ro.label, "constant", "employment that a \
            clearing wage holds at the supply", "instrument lref there") : full(ro.label,
            "constant", "the labour scale, which only lref and migration move",
            "instrument lref or lref_skill there"))
        @test msg(ro, mi, (ph, lc)) === nothing
    end
    # heads read by demand move with the sector mix, and migration moves the supply
    mh = build(BL_D, ModelOptions(labour = LabourClosure(beta = [Inf, 0.1, 0.1]),
                                  heads_basis = :demand))
    @test rel(runs(mh, :phil), :regional, :heads, BL_A) > 1e-4
    @test msg(rg(:heads, BL_A), mh) === nothing && msg(rg(:employment, BL_A), mh) !== nothing
    mg = (migration = :flow, mig_wage_elast = 0.5)
    @test rel(runs(mk, :phil; mg...), :regional, :employment, BL_A) > 1e-3
    @test msg(rg(:employment, BL_A), mk; dyn = _with(BL_FX_DYN; mg...)) === nothing
    # migration with no elasticity, or outside its pool, moves nobody
    ms = (r, d) -> rel(runs(mk, :phil; d...), :regional, :mig_scale, r)
    nobody = Regex("^migration = :flow moves nobody: mig_wage_elast and mig_ur_elast are zero \
                    over its pool, and mig_inflow is zero; give one a value, or set migration \
                    = :none\$")
    for (d, r, fixed) in ((mg, BL_A, false), ((migration = :flow,), BL_A, true),
                          ((mg..., mig_regions = [BL_A, BL_B],
                            mig_inflow = (r, t) -> r == "RoW" ? 0.01 : 0.0), "RoW", true))
        # the pool without elasticity or inflow is noted on each run
        w = haskey(d, :mig_wage_elast) ? () : (nobody,)
        m = test_warns(() -> ms(r, d), w...)
        @test fixed ? m == 0 : m > 1e-3
        dy = _with(BL_FX_DYN; d...)
        @test test_warns(() -> msg(rg(:mig_scale, r), mk; dyn = dy); allow = w) == (fixed ?
            full("mig_scale, $r", "constant", "the migration scale, and no live migration \
                 reaches it", "give the pool a non-zero elasticity") : nothing)
    end
    # without accumulation the stock is what kref states
    @test rel(kp, :regional, :capital, BL_A) == 0 && rel(runs(mk, :kref), :regional, :capital,
                                                          BL_A) > 1e-3
    kr = Instrument(driver = :kref, region = BL_A)
    @test msg(rg(:capital, BL_A), mk) == full("capital, RegionA", "constant",
        "the capital stock kref states", "instrument kref there")
    @test msg(rg(:capital, BL_A), mk, (ph, kr)) === nothing
    @test rel(runs(mk, :phil; capital_accum = true), :regional, :capital, BL_A) > 1e-5
    @test msg(rg(:capital, BL_A), mk; dyn = _with(BL_FX_DYN; capital_accum = true)) === nothing
    # a linked frame sets kref from the scale, which phil moves
    fsp(fc) = BaselineSpec(instruments = [ph], frame = :fitted, frame_capital = fc,
                           targets = [Target(readout = rg(:capital, BL_A), periods = 2:4,
                                             values = 1.0)])
    fd = baseline_design(fsp(:linked), GF_MM, BL_FX_DYN)
    fr = [run_dynamics(deepcopy(GF_MM), baseline_dyn(fd, BL_FX_DYN, fill(x, length(fd.names))))
          for x in (0.0, 0.03)]
    @test rel(fr, :regional, :capital, BL_A) > 1e-3
    @test bl_refuses(() -> baseline_design(fsp(:user), GF_MM, BL_FX_DYN), "so it is constant")
    # a table without taxes, with no rate in the options, collects nothing; a taxed one moves
    du = test_warns(() -> load_data(datadir("small_untaxed")), Regex("^consumer_tax = :regional: \
        no consumer-tax base for RegionA, RegionB, RoW; imputing the reported rate 0.0, a total of \
        0.0\$"); allow = LOAD_NOTES)
    mu = build(du, ModelOptions(public_agents = :regional))
    @test all(x -> all(==(0), x.regional.tax_revenue), runs(mu, :phil))
    @test msg(rg(:tax_revenue, BL_A), mu) == full("tax_revenue, RegionA", "zero",
        "tax receipts, and no rate is levied", "build on a table with taxes")
    mt = build(BL_D, ModelOptions(public_agents = :regional))
    @test rel(runs(mt, :phil), :regional, :tax_revenue, BL_A) > 1e-4
    @test msg(rg(:tax_revenue, BL_A), mt) === nothing
    # a saving rate of zero is refused by the build, so savings always move
    @test bl_msg(() -> build(BL_D, ModelOptions(skills = true, saving_by_source = :by_skill,
        skill_saving_rates = [0.0, 0.0, 0.0], skill_saving_level = :absolute))) == "the saving \
        of region RegionB leaves the income past the tiers a propensity of one or more; lower \
        skill_saving_rates"
    @test occursin(Regex("^the marginal saving rate of region RegionA lies below its average \
                          rate [\\d.e-]+, so its autonomous spending is negative; raise \
                          marginal_saving_rate\$"),
                   bl_msg(() -> build(BL_D, ModelOptions(propensity_form = :affine,
                                                         marginal_saving_rate = 0.0))))
    # a sector paying no factor income still has value added: phim moves its purchases
    dv = test_warns(() -> load_data(datadir("small_no_va")), LOAD_NOTES[3]; allow = LOAD_NOTES)
    j = only(findall(j -> dv.l0[j] + dv.kd0[j] == 0, eachindex(dv.sectors)))
    mv = build(dv, ModelOptions())
    for c in (:value_added, :value_added_nominal)
        ro = readout(:sectoral, c; sector = dv.sectors[j])
        for f in (:phil, :phim)
            r = runs(mv, f)
            a, b = (x.sectoral[x.sectoral.sector .== dv.sectors[j], c] for x in r)
            @test maximum(abs.(a .- b)) > 1e-7
        end
        @test msg(ro, mv) === nothing
    end
    # the real deficit closure holds real spending, unless spending follows income
    mq = build(BL_D, ModelOptions(public_agents = :regional, deficit_closure = :real))
    for (e, fixed) in ((0.0, true), (0.5, false))
        m = rel(runs(mq, :phil; gov_income_elasticity = e), :regional, :government, BL_A)
        @test fixed ? m == 0 : m > 1e-4
        @test msg(rg(:government, BL_A), mq; dyn = _with(BL_FX_DYN; gov_income_elasticity = e)) ==
              (fixed ? full("government, RegionA", "constant", "public spending, held on its \
                           path by deficit_closure = :real", "set gov_income_elasticity") : nothing)
    end
    # a frame scales the balanced budget's paths; a real basis deflates the debt by the CPI
    mb = build(BL_D, ModelOptions(public_agents = :regional, fiscal = :balanced,
                                  fiscal_instrument = :lump_sum, baseline_scale = true))
    bsp(ro) = BaselineSpec(instruments = [ph], frame = :fitted,
                           targets = [Target(readout = ro, periods = 2:4, values = 1.0)])
    bd = baseline_design(bsp(rg(:gdp, BL_A)), mb, BL_FX_DYN)
    br = [run_dynamics(deepcopy(mb), baseline_dyn(bd, BL_FX_DYN, fill(x, length(bd.names))))
          for x in (0.0, 0.03)]
    for c in (:government, :deficit)
        @test rel(br, :regional, c, BL_A) > 1e-3
        @test baseline_design(bsp(rg(c, BL_A)), mb, BL_FX_DYN) isa BaselineDesign
        @test msg(rg(c, BL_A), mb) !== nothing
    end
    dr = (debt_deviation_basis = :real,)
    @test rel(runs(mb, :phil; dr...), :regional, :debt, BL_A) > 1e-3
    @test msg(rg(:debt, BL_A), mb; dyn = _with(BL_FX_DYN; dr...)) === nothing
    @test msg(rg(:debt, BL_A), mb) == full("debt, RegionA", "constant",
        "the public debt, held by fiscal = :balanced", "set debt_target")
    # an active anchor scale leaves the balanced budget's deficit on its path
    dc = load_data(datadir("small_closed"))
    an = _with(BL_FX_DYN; anchor = :require)
    mc = build(dc, ModelOptions(public_agents = :regional, fiscal = :balanced,
                                fiscal_instrument = :lump_sum))
    rc = runs(mc, :phil; anchor = :require)
    @test all(x -> maximum(abs.(x.status.anchor_scale .- 1)) > 1e-2, rc)
    @test rel(rc, :regional, :deficit, BL_A) == 0
    @test msg(rg(:deficit, BL_A), mc; dyn = an) == full("deficit, RegionA", "constant",
        "the public deficit, held by fiscal = :balanced", "set debt_target")
    # the anchored flow budgets stop on current_rtol, so the fit asks for its own tolerance
    mf = build(dc, ModelOptions(household = :rule))
    @test msg(rg(:gdp, BL_A), mf; dyn = an) == "baseline spec: the fit differentiates the run, \
        and the anchored flow budgets stop at current_rtol = $(an.current_rtol); set current_rtol \
        = CURRENT_RTOL_FIT = $CURRENT_RTOL_FIT"
    @test msg(rg(:gdp, BL_A), mf; dyn = _with(an; current_rtol = CURRENT_RTOL_FIT)) ===
          msg(rg(:gdp, BL_A), bs_fake(mf; flow_budget = :apart); dyn = an) ===
          msg(rg(:gdp, BL_A), mf) === nothing
end

@testset "the LES columns as readouts: read under les, refused without it, fixed where zero" begin
    dl = les_data(datadir("example_small"))
    ph = Instrument(driver = :phil, region = BL_A)
    tg(ro) = [Target(readout = ro, periods = 2:4, values = 1.0)]
    les = [readout(:regional, :supernumerary_income; region = [BL_A, BL_B]),
           (readout(:sectoral, c; sector = BS_SA[1:2]) for c in LES_SECTOR_COLUMNS)...]
    # the household buys each origin on its own, or through composites under the default
    own = [:intermediate, :government, :investment]
    ml = build(dl, ModelOptions(les = true, armington_scope = own))
    mc = build(dl, ModelOptions(les = true))
    for mx in (ml, build(dl, ModelOptions(les = true, demand_shifters = true,
                                          armington_scope = own)), mc)
        res = run_dynamics(deepcopy(mx), BL_FX_DYN)
        # every column the run returns has its rule, the LES ones among them
        for (f, df) in ((:agg, res.agg), (:regional, res.regional), (:sectoral, res.sectoral))
            c = [Symbol(x) for x in names(df) if eltype(df[!, x]) === Float64]
            @test all(x -> haskey(BASELINE_FIXED, (f, x)), c)
            f === :agg || @test issubset([r.column for r in les if r.frame === f], c)
        end
        for ro in les
            @test check_readout(ro, mx, BL_FX_DYN) === nothing
            ds = bs_design(ph; tg = tg(ro), mm = mx, dyn = BL_FX_DYN)
            y = baseline_read(ds, res, mx, BL_FX_DYN)
            @test all(isfinite, y) && y == readout_values(ro, res, mx, BL_FX_DYN)[2:4]
            @test startswith(readout_note(ro, mx, BL_FX_DYN), ro.label * ": ") &&
                  !occursin("frame's", readout_note(ro, mx, BL_FX_DYN))
        end
        # the purchase columns read the origins and the LES ones the goods: one where they are one
        s = res.sectoral
        @test isequal(s.household_consumption == s.household_les_consumption, mx !== mc)
        @test isequal(s.household_spending == s.household_les_spending, mx !== mc)
        tot(c) = [sum(s[s.period .== t, c]) for t in 1:4]
        @test tot(:household_spending) ≈ tot(:household_les_spending) rtol = 1e-13
    end
    for ro in les
        @test bl_check(ro, "$(ro.frame) $(ro.column) is the LES household's; build with \
            ModelOptions(les = true)"; mm = BL_MM0, dyn = BL_FX_DYN)
        @test bl_check(ro, "$(ro.frame) $(ro.column) is an extended column; set report_detail = \
            :extended"; mm = ml, dyn = dynoff(n_periods = 4))
    end
    # goods no household buys, nor commits to
    J = [findfirst(==(s), ml.d.sectors) for s in BS_SA[1:2]]
    c0, g0 = copy(ml.d.cons0), copy(ml.d.gamma0)
    g0[J, :] .= 0
    fg = bs_fake(ml; d = bs_data(ml.d; gamma0 = g0))
    c0[J, :] .= 0
    fc = bs_fake(ml; d = bs_data(ml.d; gamma0 = g0, cons0 = c0))
    rf(ro, mm, why, fix) = bs_refuses("it reads $why, so it is zero on every run of this build \
        and no instrument moves it; $fix, or drop the target", ph; tg = tg(ro), mm,
        dyn = BL_FX_DYN)
    cm, hc, hs, lc, ls = (readout(:sectoral, c; sector = BS_SA[1:2])
                          for c in LES_SECTOR_COLUMNS[[3, 1, 2, 4, 5]])
    @test rf(cm, fg, "committed spending, and no household commits to a good it reads in the \
        benchmark", "select goods with a committed quantity, or instrument committed_shift")
    @test bs_design(ph; tg = tg(hc), mm = fg, dyn = BL_FX_DYN) isa BaselineDesign
    for ro in (hc, hs, lc, ls)
        @test rf(ro, fc, "household purchases, and no household buys a good it reads in the \
            benchmark", "select goods households buy")
    end
    # cells pool only what households buy; a regional composite what its other users buy too
    fm = bs_fake(mc; d = bs_data(mc.d; gamma0 = g0, cons0 = c0))
    @test rf(hs, fm, "household purchases, and no household buys a good it reads in the \
        benchmark", "select goods households buy")
    mr = build(dl, ModelOptions(les = true, public_agents = :regional, armington = :region,
                                armington_scope = [:intermediate, :consumption]))
    fr = bs_fake(mr; d = bs_data(mr.d; gamma0 = g0, cons0 = c0))
    @test all(ro -> bs_design(ph; tg = tg(ro), mm = fr, dyn = BL_FX_DYN) isa BaselineDesign,
              (hc, hs))
    @test rf(ls, fr, "household purchases, and no household buys a good it reads in the \
        benchmark", "select goods households buy")
end
