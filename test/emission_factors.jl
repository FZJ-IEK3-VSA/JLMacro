@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# emission factors: a multiplier per emitter on each emissions base it carries
const EF_D = load_data(datadir("example_small"))
const EF_P = 0.25 / maximum(EF_D.co2 ./ EF_D.x0)
const EF_CAP = t -> t >= 2 ? 0.9 * sum(EF_D.co2) : 10 * sum(EF_D.co2)
const EF_FUEL = (
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays",
    r"^carbon_levy = :fuel with production = \w+ prices the fuel of an essential leg")
const EF_HHFUEL = r"^household_emissions = :fuel: fuel is under half of the household's purchases"

"The refusal message of f, or nothing."
ef_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A build of the small table with options `kw`, its fuel and household notices allowed."
ef_build(; kw...) = test_warns(() -> build(EF_D, ModelOptions(; kw...));
                               allow = (EF_FUEL..., EF_HHFUEL, AUTO_EMISSIONS[1]))

"Drivers of a carbon policy from period 2 under build options `o`: a price or a cap."
function ef_policy(o; kw...)
    p = (s, t) -> t >= 2 ? EF_P : 0.0
    hp = (r, t) -> t >= 2 ? EF_P : 0.0
    c = get(o, :carbon, :none)
    tax = c === :tax ? (carbon_price = p,
                        (get(o, :carbon_hh, false) ? (carbon_price_hh = hp,) : (;))...) : (;)
    return dynoff(; n_periods = 3, (c === :ets ? (ets_cap = EF_CAP,) : (;))..., tax..., kw...)
end

const EF_UNIT = (emission_factor = (s, t) -> 0.9, emission_factor_hh = (r, t) -> 0.9)

"Largest gap, relative past one, over the numeric columns of two runs' frames."
function ef_gap(a, b)
    g = 0.0
    for f in (:agg, :regional, :sectoral, :skill), c in names(getfield(a, f))
        x, y = getfield(a, f)[!, c], getfield(b, f)[!, c]
        eltype(x) <: Union{Missing,Number} || continue
        for (u, v) in zip(x, y)
            (ismissing(u) || ismissing(v) || isnan(u) && isnan(v)) && continue
            g = max(g, abs(u - v) / max(abs(v), 1.0))
        end
    end
    return g
end

"A run of `mm` under `dy` stepped to period 2 and solved there, unrecorded: its context and state."
function ef_solved(mm, dy)
    dc = _start_run(mm, dy)
    @test _period!(dc, 1)
    pp = _Carrier((; t = 2, ps = PeriodStat()))
    st = _period_solve!(dc, pp)
    @test st in (LOCALLY_SOLVED, OPTIMAL)
    return dc, pp, st
end

"What a context reads of emissions and receipts at the state it holds."
function ef_read(dc)
    n, R = length(dc.S), length(dc.Rg)
    return (emis = dc.emis(), rev = dc.carbtax(1:n), hrev = sum(dc.hrev, 1:R),
            hkg = [dc.hhkg(ri) + dc.govkg(ri) for ri in 1:R], fuel = copy(dc.fuelvq))
end

@testset "off: no parameter; the accessor and a moved factor refused" begin
    m0 = build(EF_D, ModelOptions(carbon = :tax))
    @test !any(k -> haskey(MPSGE.object_dict(m0.m), k), (:EMFO, :EMFC, :EMFB, :EMFH))
    fix = "build with ModelOptions(emission_factors = true)"
    @test ef_msg(() -> emission_multipliers(m0, dynoff(), 2)) ==
          "this build carries no emission factors; $fix"
    s, r = EF_D.sectors[2], EF_D.regions[2]
    for (kw, what) in (((emission_factor = (x, t) -> x == s ? 0.9 : 1.0,),
                        "emission_factor of $s is 0.9; it scales the sector's emissions"),
                       ((emission_factor_gas = (x, g, t) -> g == "n2o" ? 1.1 : 1.0,),
                        "emission_factor_gas of n2o in $(EF_D.sectors[1]) is 1.1; it scales the \
                        gas's emissions"),
                       ((emission_factor_hh = (x, t) -> x == r ? 0.0 : 1.0,),
                        "emission_factor_hh of $r is 0.0; it scales the household's direct \
                        emissions"))
        reset_model!(m0)
        @test ef_msg(() -> run_dynamics(m0, dynoff(; n_periods = 2, kw...))) ==
              "period 2: $what, which emission_factors = false does not build; $fix"
    end
    # period one is the benchmark's: no factor is read there
    reset_model!(m0)
    @test nrow(run_dynamics(m0, dynoff(n_periods = 1,
                                       emission_factor = (s, t) -> 0.5)).agg) == 1
    @test all(f -> f in DRIVER_FIELDS, (:emission_factor, :emission_factor_gas,
                                        :emission_factor_hh))
    @test !_same_opts(ModelOptions(), ModelOptions(emission_factors = true))
end

@testset "refused: a factor negative, not finite or not a number; a gas nothing reads" begin
    mm = ef_build(carbon = :tax, emission_factors = true)
    s, r = EF_D.sectors[3], EF_D.regions[1]
    tail = "give a finite factor at or above zero (zero ends the emissions)"
    for v in (-0.1, NaN, Inf, "a")
        for (kw, what) in (((emission_factor = (x, t) -> x == s ? v : 1.0,), "of $s"),
                           ((emission_factor_gas = (x, g, t) -> x == s && g == "co2" ? v : 1.0,),
                            "of co2 in $s"),
                           ((emission_factor_hh = (x, t) -> x == r ? v : 1.0,),
                            "of the household in $r"))
            reset_model!(mm)
            @test ef_msg(() -> run_dynamics(mm, dynoff(; n_periods = 2, kw...))) ==
                  "period 2: the emission factor $what is $v; $tail"
        end
    end
    reset_model!(mm)
    @test ef_msg(() -> run_dynamics(mm, dynoff(n_periods = 2, emission_factor_gas =
        (x, g, t) -> g == "ch4" ? 0.5 : 1.0))) == "period 2: emission_factor_gas of ch4 in \
        $(EF_D.sectors[1]) is 0.5; the run neither reports nor prices the gas; set \
        gas_accounts = true, or carbon_basket = :ghg under a carbon price, or leave it at one"
    m1 = build(EF_D, ModelOptions(emission_factors = true))
    @test occursin("of pfc in $(EF_D.sectors[1]) is 0.5; the run neither reports nor prices",
                   ef_msg(() -> run_dynamics(m1, dynoff(n_periods = 2, emission_factor_gas =
                       (x, g, t) -> g == "pfc" ? 0.5 : 1.0))))
    # the accessor reads what the run writes, period one the benchmark's
    dy = dynoff(emission_factor = (x, t) -> 0.8, emission_factor_hh = (x, t) -> 0.7)
    @test emission_multipliers(m1, dy, 1) == (out = ones(18), co2 = ones(18),
                                             basket = ones(18), hh = ones(3),
                                             gas = ones(18, 6))
    m = emission_multipliers(m1, dy, 2)
    @test m.out == m.co2 == m.basket == fill(0.8, 18) && m.hh == fill(0.7, 3)
end

@testset "on at one: equal to the build without, to solver tolerance" begin
    sets = [(;), (carbon = :tax,), (carbon = :tax, carbon_levy = :fuel),
            (carbon = :tax, carbon_basket = :ghg), (carbon = :tax, carbon_hh = true),
            (carbon = :ets,), (carbon = :ets, ets_clearing = :auxiliary),
            (carbon = :ets, ets_clearing = :auxiliary, carbon_levy = :fuel),
            (carbon = :tax, armington = :region, production = :ces,
             cbam_regions = ["RegionA", "RegionB"])]
    gaps = Float64[]
    for o in sets
        dy = ef_policy(o; report_detail = :extended,
                       (haskey(o, :cbam_regions) ? (cbam_price = t -> t >= 2 ? EF_P : 0.0,) :
                        (;))...)
        a = run_dynamics(ef_build(; o...), dy)
        mb = ef_build(; o..., emission_factors = true)
        b = run_dynamics(mb, dy)
        push!(gaps, ef_gap(a, b))
        # the build with factors records the household's direct emissions apart, in its region's
        @test names(b.regional) == [names(a.regional); "household_co2"]
        n = length(EF_D.sectors)
        for (k, row) in enumerate(eachrow(b.regional))
            t, ri = fldmod1(k, length(EF_D.regions))
            sc = sum(b.sectoral.co2[(t - 1) * n .+ sectors_in(EF_D, ri)])
            @test row.household_co2 ≈ row.co2 - sc rtol = 1e-12 atol = 1e-9
        end
        # every driver set to one explicitly is the default, exactly
        c = run_dynamics(ef_build(; o..., emission_factors = true),
                         _with(dy; emission_factor = (s, t) -> 1.0,
                               emission_factor_gas = (s, g, t) -> 1,
                               emission_factor_hh = (r, t) -> 1.0))
        @test all(f -> isequal(getfield(b, f), getfield(c, f)), (:agg, :regional, :sectoral))
    end
    @test maximum(gaps) <= 1e-7
end

@testset "fixed activity: emissions, receipts and permits fall with the factor" begin
    for o in ((carbon = :tax,), (carbon = :tax, carbon_levy = :fuel),
              (carbon = :ets, ets_clearing = :auxiliary),
              (carbon = :ets, ets_clearing = :auxiliary, carbon_levy = :fuel),
              (carbon = :ets,), (carbon = :ets, carbon_levy = :fuel),
              (carbon = :tax, carbon_hh = true), (carbon = :ets, carbon_hh = true),
              (carbon = :tax, carbon_hh = true, household_emissions = :fuel),
              (carbon = :ets, carbon_hh = true, household_emissions = :fuel))
        dy = ef_policy(o; report_detail = :extended)
        mm, mr = (ef_build(; o..., emission_factors = true) for _ in 1:2)
        (dc, pp, st), (dr, pr, sr) = ef_solved(mm, dy), ef_solved(mr, dy)
        a = ef_read(dc)
        @test a.emis > 0 && a.rev > 0
        # the same state, the factors at 0.9 without a solve
        _emission_factors!(mm, _with(dy; EF_UNIT...), 2)
        b = ef_read(dc)
        @test b.emis ≈ 0.9 * a.emis rtol = 1e-12
        @test b.rev ≈ 0.9 * a.rev rtol = 1e-12
        @test b.fuel ≈ 0.9 .* a.fuel rtol = 1e-12
        @test b.hkg ≈ 0.9 .* a.hkg rtol = 1e-12
        get(o, :household_emissions, :auto) === :fuel && @test b.hrev ≈ 0.9 * a.hrev rtol = 1e-12
        # the recorded frames at the same state, against a twin recorded at one
        @test _period_record!(dc, pp, st) && _period_record!(dr, pr, sr)
        f, g = _frames(dc), _frames(dr)
        for (x, y) in ((f.sectoral.co2, g.sectoral.co2), (f.regional.co2, g.regional.co2),
                       (f.agg.co2, g.agg.co2), (f.regional.co2_footprint, g.regional.co2_footprint))
            n1 = length(x) ÷ 2
            @test x[1:n1] == y[1:n1]
            @test x[(n1 + 1):end] ≈ 0.9 .* y[(n1 + 1):end] rtol = 1e-12
        end
    end
    # the household levy on the consumption base is set on the factor where it is driven
    for o in ((carbon = :tax, carbon_hh = true), (carbon = :ets, carbon_hh = true))
        h = map((ef_policy(o), _with(ef_policy(o); EF_UNIT...))) do dy
            dc = _start_run(ef_build(; o..., emission_factors = true), dy)
            @test _period!(dc, 1)
            _drive_policy!(dc, _Carrier((; t = 2, ps = PeriodStat())))
            o.carbon === :ets && _ets_price!(dc, 2, EF_P)
            copy(dc.chh)
        end
        @test all(>(0), h[1])
        @test h[2] ≈ 0.9 .* h[1] rtol = 1e-14
    end
end

@testset "per gas under :ghg: the basket, its fuel part and the CO2 report" begin
    d, n = EF_D, length(EF_D.sectors)
    w = (1.0, GWP_DEFAULT.ch4, GWP_DEFAULT.n2o, GWP_DEFAULT.sf6, GWP_DEFAULT.hfc, GWP_DEFAULT.pfc)
    gas = (d.co2, d.ch4, d.n2o, d.sf6, d.hfc, d.pfc)
    qf = vec(sum(d.qcarb; dims = 1))
    F(j) = j % 3 == 0 ? 0.7 : 1.0
    G(k) = k == 2 ? 0.5 : k == 1 ? 0.9 : k == 3 ? 1.2 : 1.0
    for lv in (:output, :fuel)
        o = (carbon = :tax, carbon_basket = :ghg, carbon_levy = lv)
        dy = ef_policy(o; report_detail = :extended)
        mm, mr = (ef_build(; o..., emission_factors = true) for _ in 1:2)
        (dc, pp, st), (dr, pr, sr) = ef_solved(mm, dy), ef_solved(mr, dy)
        a = ef_read(dc)
        osc = [dc.osc(j) for j in 1:n]
        dg = _with(dy; emission_factor = (s, t) -> F(findfirst(==(s), d.sectors)),
                   emission_factor_gas = (s, g, t) -> G(findfirst(==(g), EMISSION_GASES)))
        _emission_factors!(mm, dg, 2)
        b = ef_read(dc)
        bsk = [F(j) * sum(w[k] * G(k) * gas[k][j] for k in 1:6) for j in 1:n]
        c2 = [F(j) * G(1) for j in 1:n]
        e = lv === :output ? sum(bsk .* osc) :
            sum(max.(bsk .- c2 .* qf, 0.0) .* osc) + sum(c2 .* a.fuel)
        @test b.emis ≈ e rtol = 1e-12
        @test b.rev ≈ EF_P * e rtol = 1e-12
        m = emission_multipliers(mm, dg, 2)
        @test m.co2 == c2
        @test m.basket ≈ bsk ./ carbon_base(d, mm.opts) rtol = 1e-14
        @test lv === :fuel || m.out == m.basket
        # the frames report CO2 only, at the sector's factor times CO2's own
        @test _period_record!(dc, pp, st) && _period_record!(dr, pr, sr)
        x, y = _frames(dc).sectoral.co2, _frames(dr).sectoral.co2
        @test x[(n + 1):end] ≈ c2 .* y[(n + 1):end] rtol = 1e-12
    end
end

@testset "border duty and footprint follow the emitter's factor" begin
    o = (carbon = :tax, armington = :region, production = :ces,
         cbam_regions = ["RegionA", "RegionB"])
    dy = ef_policy(o; report_detail = :extended, cbam_price = t -> t >= 2 ? EF_P : 0.0)
    mm = ef_build(; o..., emission_factors = true)
    dc, pp, st = ef_solved(mm, dy)
    fr(s) = startswith(s, "RoW:") ? 0.6 : 1.3
    a = (duty = dc.tariffrev(dc.Rg), tau = copy(_duty_rates(dc).tau))
    @test a.duty > 0 && all(startswith(dc.S[i], "RoW:") for (i, _) in dc.CBK)
    _emission_factors!(mm, _with(dy; emission_factor = (s, t) -> fr(s)), 2)
    @test dc.tariffrev(dc.Rg) ≈ 0.6 * a.duty rtol = 1e-12
    @test _duty_rates(dc).tau ≈ a.tau .* fr.(dc.S) rtol = 1e-14
    # the footprint closes on the territorial emissions at any factors
    for o in ((carbon = :tax,), (carbon = :tax, carbon_levy = :fuel))
        mf = ef_build(; o..., emission_factors = true)
        sp = (s, t) -> t >= 2 ? 0.5 + findfirst(==(s), EF_D.sectors) / 10 : 1.0
        # dearer carbon in some sectors leaves RoW's funds above its owned capital income
        res = test_warns(() -> run_dynamics(mf, _with(ef_policy(o; report_detail = :extended);
            emission_factor = sp, emission_factor_hh = (r, t) -> 0.4)); allow = (FUNDS_NOTE,))
        n = length(EF_D.sectors)
        fp = emissions_footprint(mf)
        @test sum(fp.fr) + fp.fext ≈ sum(res.sectoral.co2[(2n + 1):3n]) rtol = 1e-9
        r3 = res.regional[res.regional.period .== 3, :]
        hh = r3.co2 .- [sum(res.sectoral.co2[2n .+ sectors_in(EF_D, ri)]) for ri in 1:3]
        @test r3.co2_footprint ≈ fp.fr .+ hh rtol = 1e-12
    end
end

"Production- and income-side GDP of `dy` on fresh builds of `o` agree in every region and period."
function ef_sides(o, dy)
    kw = (sector_accounts = true, report_detail = :extended, gdp_valuation = :factor_cost)
    p = run_dynamics(ef_build(; o..., emission_factors = true), _with(dy; kw...))
    i = run_dynamics(ef_build(; o..., emission_factors = true), _with(dy; kw...,
                                                                      gdp_side = :income))
    @test nrow(p.agg) == dy.n_periods == nrow(i.agg)
    for t in 1:dy.n_periods
        a, b = (x.regional[x.regional.period .== t, :] for x in (p, i))
        @test b.gdp .* b.consumer_price ≈ a.gdp_nominal rtol = 1e-10
        s = p.sectoral[p.sectoral.period .== t, :]
        va = [sum(s.value_added_nominal[sectors_in(EF_D, ri)]) for ri in 1:3]
        @test va ≈ a.gdp_nominal rtol = 1e-10
    end
end

@testset "a full solve at the factors: accounts balance; receipts are price times emissions" begin
    n, R = length(EF_D.sectors), length(EF_D.regions)
    sp = (s, t) -> t >= 2 ? 0.6 + findfirst(==(s), EF_D.sectors) / 20 : 1.0
    for o in ((carbon = :tax,), (carbon = :tax, carbon_levy = :fuel),
              (carbon = :tax, carbon_hh = true), (carbon = :ets, ets_clearing = :auxiliary),
              (carbon = :ets,), (carbon = :ets, carbon_hh = true))
        tl = o.carbon === :ets && get(o, :ets_clearing, :secant) === :secant ?
             (ets_rtol = ETS_RTOL_FIT,) : (;)
        dy = _with(ef_policy(o; tl...); emission_factor = sp,
                   emission_factor_hh = (r, t) -> t >= 2 ? 0.8 : 1.0)
        # dearer carbon in some sectors leaves RoW's funds above its owned capital income
        test_warns(() -> ef_sides(o, dy); allow = (FUNDS_NOTE,))
        mm = ef_build(; o..., emission_factors = true)
        dc = _start_run(mm, dy)
        @test test_warns(() -> all(t -> _period!(dc, t), 1:3); allow = (FUNDS_NOTE,))
        f = _frames(dc)
        sc = f.sectoral.co2[(2n + 1):3n]
        hh = f.regional.co2[(2R + 1):3R] .-
             [sum(sc[sectors_in(EF_D, ri)]) for ri in 1:R]
        cov = sum(sc) + (get(o, :carbon_hh, false) ? sum(hh) : 0.0)
        if o.carbon === :tax
            @test dc.carbtax(1:n) ≈ EF_P * sum(sc) rtol = 1e-10
            get(o, :carbon_hh, false) && @test sum(dc.hrev, 1:R) ≈ EF_P * sum(hh) rtol = 1e-12
        else
            # the permit's price per kg, read off a levied sector
            j = findfirst(>(0), dc.cbout)
            p = get(o, :ets_clearing, :secant) === :auxiliary ? value(mm.m[:ETSP]) / dc.etsnrm :
                value(mm.m[:CTAX][dc.S[j]]) * EF_D.x0[j] / dc.cbout[j]
            @test p > 0
            @test dc.emis() ≈ cov rtol = 1e-12
            @test cov ≈ EF_CAP(3) rtol = 1e-9
            @test dc.carbtax(1:n) + sum(dc.hrev, 1:R) ≈ p * cov rtol = 1e-10
        end
    end
end

@testset "a zero factor ends its emitter's emissions" begin
    n = length(EF_D.sectors)
    j = argmax(EF_D.co2)
    s, r = EF_D.sectors[j], EF_D.regions[1]
    o = (carbon = :tax, carbon_hh = true)
    res = run_dynamics(ef_build(; o..., emission_factors = true),
                       _with(ef_policy(o); emission_factor = (x, t) -> x == s ? 0.0 : 1.0,
                             emission_factor_hh = (x, t) -> x == r ? 0.0 : 1.0))
    @test nrow(res.agg) == 3 && all(res.sectoral.co2[[n + j, 2n + j]] .== 0)
    rr = res.regional[res.regional.region .== r, :co2]
    sr = [sum(res.sectoral.co2[(t - 1) * n .+ sectors_in(EF_D, 1)]) for t in 1:3]
    @test rr[1] > sr[1] && rr[2:3] == sr[2:3]
    # a cap with no emissions left to cap prices nothing
    for c in (:auxiliary, :secant)
        mm = ef_build(carbon = :ets, ets_clearing = c, emission_factors = true)
        x = run_dynamics(mm, _with(ef_policy((carbon = :ets,)); emission_factor = (x, t) -> 0.0))
        @test nrow(x.agg) == 3 && all(iszero, x.sectoral.co2[(n + 1):end])
        @test c === :secant || value(mm.m[:ETSP]) == 0
    end
end

@testset "the factors reach no floor or clamp; the uncapped stand-in follows them" begin
    # no cap in force: the stand-in is tenfold the base at the factors, which emissions never reach
    mm = ef_build(carbon = :ets, ets_clearing = :auxiliary, emission_factors = true)
    res = run_dynamics(mm, dynoff(n_periods = 3, emission_factor = (s, t) -> 20.0); bounds = true)
    @test nrow(res.agg) == 3 && value(mm.m[:ETSP]) == 0
    @test value(mm.m[:ETSCAP]) ≈ 200 * sum(EF_D.co2) rtol = 1e-14
    @test sum(res.sectoral.co2[(2 * length(EF_D.sectors) + 1):end]) > 10 * sum(EF_D.co2)
    @test !any(==("cap:emissions"), res.bounds.variable)
    # moved factors leave the bounds and limits that bind where they were
    for o in ((carbon = :tax, carbon_hh = true), (carbon = :tax, carbon_levy = :fuel))
        dy = ef_policy(o)
        a = run_dynamics(ef_build(; o..., emission_factors = true), dy; bounds = true)
        # five times the emissions send RoW's receipts past its income: twice is in reach
        for (f, h) in ((1e-6, 1e-6), (0.0, 0.0), (2.0, 1.0), (1.0, 2.0))
            b = test_warns(() -> run_dynamics(ef_build(; o..., emission_factors = true),
                _with(dy; emission_factor = (s, t) -> f, emission_factor_hh = (r, t) -> h);
                bounds = true); allow = (FUNDS_NOTE,))
            @test nrow(b.agg) == 3 && isequal(a.bounds, b.bounds)
        end
    end
end

# gas accounts: a column per gas the table carries and the basket in CO2e, at the factors
const EF_G = ["ch4", "n2o", "sf6", "hfc", "pfc"]
const EF_W = _ghg_weights(ModelOptions())

"The run's gas columns of `frame` as a matrix, one column per gas then ghg."
ef_gas(res, f) = Matrix(getproperty(res, f)[!, collect(GAS_COLUMNS)])

"The accounting identities of a run's gas columns, to `tol`."
function ef_gas_sums(res; tol = 1e-12)
    n, R = length(EF_D.sectors), length(EF_D.regions)
    s, r, a = res.sectoral, res.regional, res.agg
    # ghg is CO2 plus each gas at its weight, a region its sectors and its household
    @test s.ghg ≈ s.co2 .+ sum(EF_W[k + 1] .* s[!, EF_G[k]] for k in 1:5) rtol = tol
    for (k, row) in enumerate(eachrow(r))
        t, ri = fldmod1(k, R)
        J = (t - 1) * n .+ sectors_in(EF_D, ri)
        for g in EF_G
            @test row[g] ≈ sum(s[J, g]) rtol = tol
        end
        @test row.ghg ≈ sum(s.ghg[J]) + row.household_co2 rtol = tol
    end
    for c in GAS_COLUMNS, t in 1:nrow(a)
        @test a[t, c] ≈ sum(r[r.period .== t, c]) rtol = tol
    end
end

@testset "gas accounts: off records nothing; on, a column per gas and the basket" begin
    dy = dynoff(n_periods = 3)
    m0 = ef_build()
    a = run_dynamics(m0, dy)
    @test !any(in(Symbol.(names(a.sectoral))), GAS_COLUMNS)
    reset_model!(m0)
    b = run_dynamics(m0, _with(dy; gas_accounts = true))
    # the same run, the columns added; the household apart under the accounts without factors
    for f in (:agg, :regional, :sectoral)
        x, y = getproperty(a, f), getproperty(b, f)
        @test names(y) == [names(x); (f === :regional ? ["household_co2"] : String[]);
                           string.(collect(GAS_COLUMNS))]
        @test isequal(x, y[!, names(x)])
    end
    # in the benchmark each gas column is the table's, in its own units
    n = length(EF_D.sectors)
    for (k, g) in enumerate(EF_G)
        @test b.sectoral[1:n, g] == getfield(EF_D, Symbol(g))
    end
    ef_gas_sums(b)
    # a table that carries a gas with no emissions has no column for it
    d0 = MacroData((f === :pfc ? zero(EF_D.pfc) : getfield(EF_D, f)
                    for f in fieldnames(MacroData))...)
    @test _gas_names(d0) == (:ch4, :n2o, :sf6, :hfc, :ghg)
    ro = readout(:sectoral, :ch4; sector = EF_D.sectors[1])
    @test ef_msg(() -> check_readout(ro, m0, dy)) == "readout \"ch4, $(EF_D.sectors[1])\": \
        sectoral ch4 is a gas-account column; set gas_accounts = true"
    @test check_readout(ro, m0, _with(dy; gas_accounts = true)) === nothing
    @test check_readout(readout(:agg, :ghg), m0,
                        _with(dy; gas_accounts = true, agg_units = :level)) === nothing
end

@testset "gas accounts: a gas factor reported unpriced; columns fall with their factors" begin
    dy = dynoff(n_periods = 3, gas_accounts = true)
    mm = ef_build(emission_factors = true)
    a = run_dynamics(mm, dy)
    # unpriced, the factors move the emissions and nothing else: activity is fixed
    for (kw, f) in (((emission_factor_gas = (s, g, t) -> g == "co2" ? 1.0 : 0.9,),
                     [1.0, 0.9, 0.9, 0.9, 0.9, 0.9]),
                    ((emission_factor = (s, t) -> 0.9,), fill(0.9, 6)),
                    ((emission_factor_gas = (s, g, t) -> g == "ch4" ? 0.9 : 1.0,),
                     [1.0, 0.9, 1.0, 1.0, 1.0, 1.0]))
        reset_model!(mm)
        b = run_dynamics(mm, _with(dy; kw...))
        @test b.sectoral.output == a.sectoral.output && b.agg.gdp == a.agg.gdp
        n = length(EF_D.sectors)
        late = (n + 1):(3n)
        @test b.sectoral.co2[late] ≈ f[1] .* a.sectoral.co2[late] rtol = 1e-12
        for (k, g) in enumerate(EF_G)
            @test b.sectoral[late, g] ≈ f[k + 1] .* a.sectoral[late, g] rtol = 1e-12
            @test b.sectoral[1:n, g] == a.sectoral[1:n, g]
            @test b.agg[2:3, g] ≈ f[k + 1] .* a.agg[2:3, g] rtol = 1e-12
        end
        ef_gas_sums(b)
    end
    # the accounts off, the gas is read by nothing, and refused naming both fixes
    reset_model!(mm)
    @test occursin("set gas_accounts = true, or carbon_basket = :ghg under a carbon price",
                   ef_msg(() -> run_dynamics(mm, _with(dy; gas_accounts = false,
                       emission_factor_gas = (s, g, t) -> g == "ch4" ? 0.9 : 1.0))))
end

@testset "gas accounts priced on :ghg: ghg is the priced base; fixed activity at 0.9" begin
    kw = (emission_factor = (s, t) -> 0.95, emission_factor_gas = (s, g, t) -> g == "ch4" ?
          0.8 : g == "n2o" ? 1.1 : 1.0)
    for o in ((carbon = :tax, carbon_basket = :ghg),
              (carbon = :tax, carbon_basket = :ghg, carbon_levy = :fuel),
              (carbon = :ets, ets_clearing = :auxiliary, carbon_basket = :ghg))
        dy = ef_policy(o; gas_accounts = true, kw...)
        mm, mr = (ef_build(; o..., emission_factors = true) for _ in 1:2)
        (dc, pp, st), (dr, pr, sr) = ef_solved(mm, dy), ef_solved(mr, dy)
        base = dc.emis()
        # the same state, every factor of the period at 0.9 times, without a solve
        f9 = _with(dy; emission_factor = (s, t) -> 0.9 * dy.emission_factor(s, t))
        _emission_factors!(mm, f9, 2)
        @test dc.emis() ≈ 0.9 * base rtol = 1e-12
        # the record reads the period's gas factors off the run's options
        getfield(dc, :vals)[:dyn] = f9
        @test _period_record!(dc, pp, st) && _period_record!(dr, pr, sr)
        f, g = _frames(dc), _frames(dr)
        n = length(EF_D.sectors)
        # the period's sectors emit the priced base at the factors
        @test sum(g.sectoral.ghg[(n + 1):(2n)]) ≈ base rtol = 1e-12
        for c in (:co2, GAS_COLUMNS...)
            @test f.sectoral[(n + 1):(2n), c] ≈ 0.9 .* g.sectoral[(n + 1):(2n), c] rtol = 1e-12
            # the household's CO2 in the regional and agg basket keeps its own factor
            c in (:co2, :ghg) || @test f.agg[2, c] ≈ 0.9 * g.agg[2, c] rtol = 1e-12
        end
        ef_gas_sums(f)
        ef_gas_sums(g)
    end
end
