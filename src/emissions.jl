# Emission factors: each period's multipliers on the emissions bases, by emitter.

"The gases a sector emits; the first is CO2."
const EMISSION_GASES = ("co2", "ch4", "n2o", "sf6", "hfc", "pfc")

"Each gas's emissions per sector."
_gas_rows(d::MacroData) = (d.co2, d.ch4, d.n2o, d.sf6, d.hfc, d.pfc)

"Each gas's weight in CO2e, the :ghg basket's."
_ghg_weights(o::ModelOptions) = (1.0, o.gwp.ch4, o.gwp.n2o, o.gwp.sf6, o.gwp.hfc, o.gwp.pfc)

"Each gas's weight in the priced basket."
_gas_weights(o::ModelOptions) = o.carbon_basket === :co2 ? (1.0, 0.0, 0.0, 0.0, 0.0, 0.0) :
    _ghg_weights(o)

# gas_accounts' columns
const GAS_COLUMNS = (:ch4, :n2o, :sf6, :hfc, :pfc, :ghg)

"Indices of the gases but CO2 that `d` carries; all where `d` is nothing."
_gas_cols(d) = d === nothing ? collect(2:length(EMISSION_GASES)) :
    [k for k in 2:length(EMISSION_GASES) if any(>(0), _gas_rows(d)[k])]

"The gas-account columns of `d`."
_gas_names(d) = (Symbol.(getindex.(Ref(EMISSION_GASES), _gas_cols(d)))..., :ghg)

"Whether gas `k` (an index of `EMISSION_GASES`) is read by a build: CO2 always, the rest priced."
_gas_read(o::ModelOptions, k) = k == 1 || o.carbon !== :none && o.carbon_basket === :ghg

"Whether gas `k` is priced or reported."
_gas_reported(o, dyn, k) = _gas_read(o, k) || dyn !== nothing && dyn.gas_accounts

"A factor's value, refused unless a finite number at or above zero."
function _ef_value(v, what, t)
    v isa Real && isfinite(v) && v >= 0 && return Float64(v)
    refuse("period $t: the emission factor $what is $v; give a finite factor at or above zero \
        (zero ends the emissions)")
end

"Refuse a factor away from one on a build without the switch."
function _ef_unbuilt(dyn, d, t)
    for s in d.sectors
        v = dyn.emission_factor(s, t)
        v == 1 || refuse("period $t: emission_factor of $s is $v; it scales the sector's \
            emissions, which emission_factors = false does not build; build with \
            ModelOptions(emission_factors = true)")
        for g in EMISSION_GASES
            v = dyn.emission_factor_gas(s, g, t)
            v == 1 || refuse("period $t: emission_factor_gas of $g in $s is $v; it scales the \
                gas's emissions, which emission_factors = false does not build; build with \
                ModelOptions(emission_factors = true)")
        end
    end
    for r in d.regions
        v = dyn.emission_factor_hh(r, t)
        v == 1 || refuse("period $t: emission_factor_hh of $r is $v; it scales the \
            household's direct emissions, which emission_factors = false does not build; build \
            with ModelOptions(emission_factors = true)")
    end
    return nothing
end

"Period t's multipliers: per sector `out`, `co2`, `basket`, per gas `gas`; per region `hh`."
function _emission_multipliers(mm, dyn, t)
    d, o = mm.d, mm.opts
    n, G = length(d.sectors), length(EMISSION_GASES)
    rows, w = _gas_rows(d), _gas_weights(o)
    cb0, cbo = carbon_base(d, o), carbon_out(d, o)
    qf = vec(sum(fuel_account(d, o); dims = 1)) .+ import_carbon(d, o)
    out, co2, bsk, gas = ones(n), ones(n), ones(n), ones(n, G)
    g = ones(G)
    for (j, s) in enumerate(d.sectors)
        f = _ef_value(dyn.emission_factor(s, t), "of $s", t)
        for k in 1:G
            g[k] = _ef_value(dyn.emission_factor_gas(s, EMISSION_GASES[k], t),
                             "of $(EMISSION_GASES[k]) in $s", t)
            g[k] == 1 || _gas_reported(o, dyn, k) || refuse("period $t: emission_factor_gas \
                of $(EMISSION_GASES[k]) in $s is $(g[k]); the run neither reports nor prices \
                the gas; set gas_accounts = true, or carbon_basket = :ghg under a carbon \
                price, or leave it at one")
        end
        gas[j, :] .= f .* g
        co2[j] = f * g[1]
        # a factor common to the gases scales every base alike
        if all(==(g[1]), g)
            out[j] = bsk[j] = co2[j]
            continue
        end
        wsum(x) = sum(w[k] * x[k] * rows[k][j] for k in 1:G)
        bsk[j] = cb0[j] > 0 ? f * wsum(g) / cb0[j] : co2[j]
        o.carbon_levy === :output && (out[j] = bsk[j]; continue)
        # under :fuel the output levy carries the basket less fuel CO2
        pr = max(f * (wsum(g) - g[1] * qf[j]), 0.0)
        out[j] = cbo[j] > 0 ? pr / cbo[j] : co2[j]
    end
    hh = [_ef_value(dyn.emission_factor_hh(r, t), "of the household in $r", t)
          for r in d.regions]
    return (; out, co2, basket = bsk, hh, gas)
end

"Period t's emission-factor multipliers of a build with `emission_factors`; one in period 1."
function emission_multipliers(mm::MacroModel, dyn::DynOptions, t::Integer)
    mm.opts.emission_factors || refuse("this build carries no emission factors; build with \
        ModelOptions(emission_factors = true)")
    t > 1 && return _emission_multipliers(mm, dyn, t)
    n, R = length(mm.d.sectors), length(mm.d.regions)
    return (out = ones(n), co2 = ones(n), basket = ones(n), hh = ones(R),
            gas = ones(n, length(EMISSION_GASES)))
end

"Write period t's emission factors to the build, or refuse a moved one where none is built."
function _emission_factors!(mm, dyn, t)
    t > 1 || return nothing
    mm.opts.emission_factors || return _ef_unbuilt(dyn, mm.d, t)
    M, S = mm.m, mm.d.sectors
    m = _emission_multipliers(mm, dyn, t)
    for (j, s) in enumerate(S)
        set_value!(M[:EMFO][s], m.out[j])
        set_value!(M[:EMFC][s], m.co2[j])
        set_value!(M[:EMFB][s], m.basket[j])
    end
    for (ri, r) in enumerate(mm.d.regions)
        set_value!(M[:EMFH][r], m.hh[ri])
    end
    return nothing
end

"The build's emission-factor parameters, or nothing where it carries none."
_ef_params(mm) = !mm.opts.emission_factors ? nothing :
    (out = [mm.m[:EMFO][s] for s in mm.d.sectors], co2 = [mm.m[:EMFC][s] for s in mm.d.sectors],
     basket = [mm.m[:EMFB][s] for s in mm.d.sectors],
     hh = [mm.m[:EMFH][r] for r in mm.d.regions])

"The value of factor parameter `k` (:out, :co2, :basket, :hh) at index i, one where none is built."
_ef(p, k, i) = p === nothing ? 1.0 : value(getfield(p, k)[i])
