@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# emission-factor instruments: their rows, the household column, intensity fits and scenarios

const BE_D = load_data(datadir("example_small"))
const BE_S, BE_R = BE_D.sectors, BE_D.regions
# RegionA's largest emitter, and the region whose household emits most
const BE_J = sectors_in(BE_D, 1)[argmax(BE_D.co2[sectors_in(BE_D, 1)])]
const BE_SEC, BE_HR = BE_S[BE_J], BE_R[argmax(BE_D.co2_hh)]
const BE_DYN = dynoff(n_periods = 4)
# the default build has no scale index, so the growth check refuses the fitted paths
const BE_NONE = Regex("^frame = :none: no scale index follows the fitted paths; the growth " *
                      "check refuses the fitted paths, and fit\\.growth_refusal holds why: " *
                      "the growth frame sets the scale indices, which baseline_scale = false " *
                      "does not build; build with ModelOptions\\(baseline_scale = true\\), " *
                      "or do not frame\$")
const BE_FUNDS = (FUNDS_NOTE, AUTO_EMISSIONS[1])
const BE_P = 0.25 / maximum(BE_D.co2 ./ BE_D.x0)
const BE_TAX = (carbon_price = (s, t) -> t >= 2 ? BE_P : 0.0,)
const BE_CAP = (ets_cap = t -> t >= 2 ? 0.9 * sum(BE_D.co2) : 10 * sum(BE_D.co2),)
const BE_COST = DataFrame(fit = String[], runs = Int[], jacobians = Int[], seconds = Float64[],
                          miss = Float64[])

"The refusal message of f, or nothing."
be_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A build of the small table with emission factors and options `kw`."
be_build(; kw...) = test_warns(() -> build(BE_D, ModelOptions(; emission_factors = true, kw...));
                               allow = (AUTO_EMISSIONS[1],))

# the shipped table's household notice, as every loader's file logs it
const BE_MM = build(BE_D, ModelOptions(emission_factors = true))

"Whether two runs' frames are equal, NaN to NaN."
be_same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))

"The intensity of sector `s`: its CO2 over its output."
be_int(s) = readout_ratio(readout(:sectoral, :co2; sector = s), readout(:sectoral, :output;
                                                                      sector = s))

"The intensity of region `r`'s household: its direct CO2 over its consumption."
be_hint(r) = readout_ratio(readout(:regional, :household_co2; region = r),
                           readout(:regional, :consumption; region = r))

"A design of instruments `ins` on `mm` with targets `tg`, unframed."
be_design(ins...; tg, mm = BE_MM, dyn = BE_DYN) =
    baseline_design(BaselineSpec(; instruments = collect(Instrument, ins), targets = tg,
                                 frame = :none, uncertainty = :none), mm, dyn)

"A fit entered in the cost table under `name`, its logs allowed as `allow`."
function be_fit(name, mm, dyn, ins, tg; allow = ())
    t = time()
    sp = BaselineSpec(; instruments = ins, targets = tg, frame = :none, uncertainty = :none)
    f = test_warns(() -> fit_baseline(sp, mm, dyn), BE_NONE; allow)
    miss = maximum(abs.(f.targets.fitted .- f.targets.value) ./ abs.(f.targets.value))
    push!(BE_COST, (name, f.evaluations, f.iterations, round(time() - t; digits = 1), miss))
    return f
end

"The run's value of readout `ro` per period."
be_read(ro, mm, dyn, res) = readout_values(ro, res, mm, dyn)

@testset "the rows: needs, keys, inert texts and cell values" begin
    E(; kw...) = Instrument(; driver = :emission_factor, kw...)
    G(; kw...) = Instrument(; driver = :emission_factor_gas, kw...)
    H(; kw...) = Instrument(; driver = :emission_factor_hh, kw...)
    tg = [Target(readout = be_int(BE_SEC), periods = 2:4, values = 0.1)]
    off = test_warns(() -> build(BE_D, ModelOptions()); allow = (AUTO_EMISSIONS[1],))
    for (i, d, what) in ((E(sector = BE_SEC), :emission_factor, ""),
                         (G(sector = BE_SEC, gas = "co2"), :emission_factor_gas, ""),
                         (H(region = BE_HR), :emission_factor_hh, ""))
        @test be_msg(() -> be_design(i; tg, mm = off)) == "instrument \"$d #1\": $d cannot move \
            here: it scales emission factors, which emission_factors = false does not build; \
            build with ModelOptions(emission_factors = true)"
    end
    @test be_msg(() -> be_design(G(sector = BE_SEC); tg)) == "instrument \"emission_factor_gas \
        #1\": emission_factor_gas takes gas, and sector or region, and this instrument gives \
        sector"
    @test be_msg(() -> be_design(G(sector = BE_SEC, gas = "co3"); tg)) == "instrument \
        \"emission_factor_gas #1\": gas co3 is not in this dataset; pick from co2, ch4, n2o, \
        sf6, hfc, pfc"
    # unpriced and unreported, a gas other than CO2 is read by nothing
    @test be_msg(() -> be_design(G(sector = BE_SEC, gas = "ch4"); tg)) == "instrument \
        \"emission_factor_gas #1\": emission_factor_gas moves ch4 in $BE_SEC, which the run \
        neither prices nor reports; set gas_accounts = true, or carbon_basket = :ghg under a \
        carbon price"
    gd = _with(BE_DYN; gas_accounts = true)
    @test be_design(G(sector = BE_SEC, gas = "ch4"); tg, dyn = gd).blocks[1].keys ==
          [(BE_SEC, "ch4")]
    # broadly, the unreported gases drop; reported, every gas the sector emits stays
    b0 = be_design(G(sector = BE_SEC, gas = :all); tg).blocks[1]
    @test b0.keys == [(BE_SEC, "co2")] &&
          b0.inert_why == ["no $g the run prices or reports" for g in EMISSION_GASES[2:end]]
    @test be_design(G(sector = BE_SEC, gas = :all); tg, dyn = gd).blocks[1].keys ==
          [(BE_SEC, g) for (k, g) in enumerate(EMISSION_GASES) if _gas_rows(BE_D)[k][BE_J] > 0]
    clean = findfirst(j -> BE_D.co2[j] == 0, eachindex(BE_S))
    clean === nothing || @test be_msg(() -> be_design(E(sector = BE_S[clean]); tg)) ==
                               "instrument \"emission_factor #1\": emission_factor is inert on \
                                $(BE_S[clean]), which has no emissions in the benchmark; drop \
                                it from the selection"
    # a region selects its sectors and every gas the build reads, dropping the rest
    ghg = be_build(carbon = :tax, carbon_basket = :ghg)
    b = be_design(G(region = BE_R[1], gas = :all); tg, mm = ghg).blocks[1]
    w = _gas_weights(ghg.opts)
    live = [(s, g) for s in BE_S[sectors_in(BE_D, 1)] for (k, g) in enumerate(EMISSION_GASES)
            if w[k] * _gas_rows(BE_D)[k][findfirst(==(s), BE_S)] > 0]
    @test b.keys == live && length(b.dropped) == 6 * length(sectors_in(BE_D, 1)) - length(live)
    @test _bf_cell(ghg, :emission_factor_gas, (BE_SEC, "ch4")) == w[2] * BE_D.ch4[BE_J]
    @test _bf_cell(ghg, :emission_factor, (BE_SEC,)) == carbon_base(BE_D, ghg.opts)[BE_J]
    @test _bf_cell(BE_MM, :emission_factor, (BE_SEC,)) == BE_D.co2[BE_J]
    @test _bf_cell(BE_MM, :emission_factor_hh, (BE_HR,)) == maximum(BE_D.co2_hh)
    @test be_msg(() -> be_design(G(sector = BE_SEC, gas = "co2", across = :mean_zero,
                                   weights = :value_added); tg)) ==
          "instrument \"emission_factor_gas #1\": across = :mean_zero holds the keys' weighted \
           mean at zero, and one key has none to offset; select two keys or more, or set across \
           = :each"
    @test be_msg(() -> be_design(G(region = BE_R[1], gas = "co2", across = :mean_zero,
                                   weights = :value_added); tg)) ==
          "instrument \"emission_factor_gas #1\": weights = :value_added weights a sector or a \
           region by its value added, and gases have none; give :value, or a vector of one \
           weight per key"
    # household_co2 is the build's with factors, or the run's with gas accounts
    @test be_msg(() -> check_readout(be_hint(BE_HR), off, BE_DYN)) == "readout \
        \"household_co2, $BE_HR\": regional household_co2 is recorded on a build with emission \
        factors or a run with gas accounts; " * "build with ModelOptions(emission_factors = \
        true), or set gas_accounts = true"
    @test check_readout(be_hint(BE_HR), BE_MM, BE_DYN) === nothing
    @test check_readout(be_hint(BE_HR), off, gd) === nothing
end

@testset "parameters set the factors written by hand; zero leaves the run bit for bit" begin
    ds = be_design(Instrument(driver = :emission_factor, sector = BE_SEC, profile = :free),
                   Instrument(driver = :emission_factor_hh, region = BE_HR);
                   tg = [Target(readout = be_int(BE_SEC), periods = 2:4, values = 0.1)])
    p = [-0.1, 0.05, -0.2, -0.03]
    ef(s, t) = s == BE_SEC && t >= 2 ? exp(sum(p[1:(t - 1)])) : 1.0
    eh(r, t) = r == BE_HR && t >= 2 ? exp((t - 1) * p[4]) : 1.0
    hand = _with(BE_DYN; emission_factor = ef, emission_factor_hh = eh)
    r1 = run_dynamics(deepcopy(BE_MM), baseline_dyn(ds, BE_DYN, p))
    @test be_same(r1, run_dynamics(deepcopy(BE_MM), hand))
    plain = run_dynamics(deepcopy(BE_MM), BE_DYN)
    @test be_same(run_dynamics(deepcopy(BE_MM), baseline_dyn(ds, BE_DYN, zeros(4))), plain)
    # unpriced, the factors move the emissions and nothing else
    n = length(BE_S)
    @test r1.sectoral.co2[n + BE_J] ≈ plain.sectoral.co2[n + BE_J] * exp(p[1]) rtol = 1e-14
    @test r1.sectoral.output == plain.sectoral.output && r1.agg.gdp == plain.agg.gdp
end

@testset "an intensity target met in the default build" begin
    ro = be_int(BE_SEC)
    plain = run_dynamics(deepcopy(BE_MM), BE_DYN)
    i1 = be_read(ro, BE_MM, BE_DYN, plain)
    v = i1[1] .* [0.97, 0.93, 0.88]
    f = be_fit("sector intensity, default build", BE_MM, BE_DYN,
               [Instrument(driver = :emission_factor, sector = BE_SEC, profile = :free)],
               [Target(readout = ro, periods = 2:4, values = v)])
    @test f.status === :converged && f.met && all(f.targets.met)
    @test maximum(abs, f.targets.fitted .- v) <= 1e-12 * i1[1]
    @test [f.dyn.emission_factor(BE_SEC, t) for t in 2:4] ≈ v ./ i1[2:4] rtol = 1e-10
    # a household intensity by its own factor
    rh = be_hint(BE_HR)
    h1 = be_read(rh, BE_MM, BE_DYN, plain)
    vh = h1[1] .* [0.95, 0.9, 0.85]
    g = be_fit("household intensity, default build", BE_MM, BE_DYN,
               [Instrument(driver = :emission_factor_hh, region = BE_HR, profile = :free)],
               [Target(readout = rh, periods = 2:4, values = vh)])
    @test g.status === :converged && g.met && all(g.targets.met)
    @test maximum(abs, g.targets.fitted .- vh) <= 1e-12 * h1[1]
end

const BE_GDYN = dynoff(n_periods = 4, gas_accounts = true)

@testset "a methane intensity and a ghg intensity met unpriced, with gas accounts" begin
    jm = argmax(BE_D.ch4)
    sm = BE_S[jm]
    ro = readout_ratio(readout(:sectoral, :ch4; sector = sm),
                       readout(:sectoral, :output; sector = sm))
    plain = run_dynamics(deepcopy(BE_MM), BE_GDYN)
    i1 = be_read(ro, BE_MM, BE_GDYN, plain)
    v = i1[1] .* [0.96, 0.9, 0.85]
    f = be_fit("ch4 intensity, unpriced, gas accounts", BE_MM, BE_GDYN,
               [Instrument(driver = :emission_factor_gas, sector = sm, gas = "ch4",
                           profile = :free)], [Target(readout = ro, periods = 2:4, values = v)])
    @test f.status === :converged && f.met && all(f.targets.met)
    @test maximum(abs, f.targets.fitted .- v) <= 1e-12 * i1[1]
    @test [f.dyn.emission_factor_gas(sm, "ch4", t) for t in 2:4] ≈ v ./ i1[2:4] rtol = 1e-10
    @test all(t -> f.dyn.emission_factor(sm, t) == 1.0, 1:4)
    cm = f.identification.combinations
    println("ch4 fit identification: ", nrow(cm), " combinations, shares ", cm.share)
    @test nrow(cm) == 3 && all(>(0.99), cm.share)
    # the region's ghg over its product, by a factor common to its sectors
    rg = readout_ratio(readout(:regional, :ghg; region = BE_R[1]),
                       readout(:regional, :gdp; region = BE_R[1]))
    g1 = be_read(rg, BE_MM, BE_GDYN, plain)
    vg = g1[1] .* [0.97, 0.94, 0.9]
    g = be_fit("ghg over gdp, unpriced, gas accounts", BE_MM, BE_GDYN,
               [Instrument(driver = :emission_factor, region = BE_R[1], across = :common,
                           profile = :free)], [Target(readout = rg, periods = 2:4, values = vg)])
    @test g.status === :converged && g.met && all(g.targets.met)
    @test maximum(abs, g.targets.fitted .- vg) <= 1e-10 * g1[1]
    cg_ = g.identification.combinations
    println("ghg fit identification: ", nrow(cg_), " combinations, shares ", cg_.share)
    @test nrow(cg_) == 3 && all(>(0.99), cg_.share)
end

# priced, the factor moves the carbon cost, so output answers and the fit iterates
const BE_PRICED = [
    ("carbon tax", (carbon = :tax, carbon_hh = true),
     (BE_TAX..., carbon_price_hh = (r, t) -> t >= 2 ? BE_P : 0.0)),
    ("ets auxiliary", (carbon = :ets, ets_clearing = :auxiliary), BE_CAP),
    ("ets secant at the fit's tolerance", (carbon = :ets,), (BE_CAP..., ets_rtol = ETS_RTOL_FIT))]

@testset "an intensity target met under a $name" for (name, mo, dk) in BE_PRICED
    mm = be_build(; mo...)
    dyn = dynoff(; n_periods = 4, dk...)
    plain = test_warns(() -> run_dynamics(deepcopy(mm), dyn); allow = BE_FUNDS)
    ro = be_int(BE_SEC)
    i1 = be_read(ro, mm, dyn, plain)
    v = i1[1] .* [0.95, 0.9, 0.85]
    ins = [Instrument(driver = :emission_factor, sector = BE_SEC, profile = :free)]
    tg = [Target(readout = ro, periods = 2:4, values = v)]
    get(mo, :carbon_hh, false) && (push!(ins, Instrument(driver = :emission_factor_hh,
                                                         region = BE_HR, profile = :free));
                                   push!(tg, Target(readout = be_hint(BE_HR), periods = 2:4,
                                                    values = be_read(be_hint(BE_HR), mm, dyn,
                                                                     plain)[1] .* 0.9)))
    f = be_fit("intensity, $name", mm, dyn, ins, tg; allow = BE_FUNDS)
    @test f.status === :converged && f.met && all(f.targets.met)
    @test maximum(abs.(f.targets.fitted .- f.targets.value) ./ abs.(f.targets.value)) <= 1e-6
    res = test_warns(() -> run_dynamics(deepcopy(mm), f.dyn); allow = BE_FUNDS)
    @test be_read(ro, mm, f.dyn, res)[2:4] ≈ v rtol = 1e-6
    # under a cap the economy's emissions stay at the cap, the sector's share moved
    if mo.carbon === :ets
        cap = 0.9 * sum(BE_D.co2)
        @test all(t -> res.agg.co2[t] <= cap * (1 + 1e-6) + sum(res.regional.household_co2[
            res.regional.period .== t]), 2:4)
    end
end

const BE_TAXMM = be_build(carbon = :tax)
const BE_TAXDYN = dynoff(; n_periods = 4, BE_TAX...)
const BE_FIT = let ro = be_int(BE_SEC)
    plain = test_warns(() -> run_dynamics(deepcopy(BE_TAXMM), BE_TAXDYN); allow = BE_FUNDS)
    v = be_read(ro, BE_TAXMM, BE_TAXDYN, plain)[1] .* [0.96, 0.92, 0.88]
    be_fit("intensity, tax, for scenarios", BE_TAXMM, BE_TAXDYN,
           [Instrument(driver = :emission_factor, sector = BE_SEC, profile = :free)],
           [Target(readout = ro, periods = 2:4, values = v)]; allow = BE_FUNDS)
end

@testset "scenarios: held factors times the scenario's own; refit meets the targets" begin
    f = BE_FIT
    @test f.status === :converged
    # held: the scenario's own factor times the fitted one, the same on each scenario of a group
    own(s, t) = s == BE_S[1] && t >= 3 ? 0.8 : 1.0
    w = apply_baseline(f, BE_TAXMM, _with(BE_TAXDYN; emission_factor = own))
    @test all(w.emission_factor(s, t) == own(s, t) * f.dyn.emission_factor(s, t)
              for s in BE_S for t in 1:4)
    hi = _with(BE_TAXDYN; carbon_price = (s, t) -> t >= 2 ? 2 * BE_P : 0.0)
    g = baseline_group(f, BE_TAXMM, ["base" => BE_TAXDYN, "dear" => hi])
    @test all(getfield(last(g.scenarios[1]), :emission_factor)(s, t) ==
              getfield(last(g.scenarios[2]), :emission_factor)(s, t) for s in BE_S for t in 1:4)
    # refit: the dearer carbon scenario meets the targets again
    r = test_warns(() -> refit_baseline(f, BE_TAXMM, hi), BE_NONE; allow = BE_FUNDS)
    @test r.status === :converged && r.met && all(r.targets.met)
    @test r.dyn.emission_factor(BE_SEC, 4) != f.dyn.emission_factor(BE_SEC, 4)
    # a build without factors: the fingerprint refused, and named in changes the instrument
    no = test_warns(() -> build(BE_D, ModelOptions(carbon = :tax)); allow = (AUTO_EMISSIONS[1],))
    @test startswith(be_msg(() -> apply_baseline(f, no, BE_TAXDYN)),
                     "scenario baseline: ModelOptions emission_factors differ from the fit's; ")
    @test be_msg(() -> apply_baseline(f, no, BE_TAXDYN; changes = [:emission_factors])) ==
          "instrument \"emission_factor #1\": emission_factor cannot move here: it scales \
           emission factors, which emission_factors = false does not build; build with \
           ModelOptions(emission_factors = true)"
end

show(stdout, BE_COST; allrows = true)
println()
