# Baseline calibration, presets: specs assembled from blocks of targets and their instruments.

const ST_PRE = "structural: "
const ST_BLOCKS = (:gdp, :shares, :intensity)
# the relative sd of a soft row, and the prior sd of every instrument, unless given
const STRUCTURAL_SD = PARAMETERS.baseline.structural_sd
const STRUCTURAL_PRIOR_SD = PARAMETERS.baseline.structural_prior_sd

"Keys and paths of a block, `key => values` as a Dict or pairs; each path checked on `periods`."
function _st_pairs(what, x, n)
    ok = x isa AbstractDict || x isa AbstractVector && all(y -> y isa Pair, x)
    ok || refuse(ST_PRE * "$what = $(repr(x)); give key => path pairs, as a Dict or a vector of \
        pairs")
    # a Dict's keys in a fixed order, a vector's as given
    ps = x isa AbstractDict ? sort!(collect(pairs(x)); by = p -> repr(first(p))) : collect(x)
    allunique(first.(ps)) || refuse(ST_PRE * "$what names a key more than once; name each once")
    out = map(ps) do (k, v)
        p = _bl_per_period(ST_PRE * "$what of $(repr(k)): ", "the path", v, n)
        all(isfinite, p) || refuse(ST_PRE * "$what of $(repr(k)) is $p; give a finite value per \
            period")
        k => p
    end
    return out
end

"A block's option `v`: one number, or a NamedTuple by block; positive and finite."
function _st_opt(name, v, block, default)
    x = v isa NamedTuple ? get(v, block, default) : v
    v isa NamedTuple && (bad = setdiff(keys(v), ST_BLOCKS); isempty(bad) ||
        refuse(ST_PRE * "$name names $(join(bad, ", ")), no block; name gdp, shares or \
            intensity"))
    x isa Real && isfinite(x) && x > 0 || refuse(ST_PRE * "$name = $(repr(v)); give a positive \
        number, or one per block as (gdp = , shares = , intensity = )")
    return Float64(x)
end

"A name's position in `pool`, refused where the dataset has no such name."
function _st_at(what, x, pool, field; pre = ST_PRE)
    i = x isa AbstractString ? findfirst(==(x), pool) : nothing
    pick = length(pool) <= 8 ? "pick from $(join(pool, ", "))" : "name it as in mm.d.$field"
    i === nothing && refuse(pre * "$what $(repr(x)) is not in this dataset; $pick")
    return i
end

"The sectors a share key names, all of one region: their positions and that region's."
function _st_sectors(d, k; pre = ST_PRE)
    ks = k isa AbstractString ? [k] : k isa AbstractVector ? k : [k]
    isempty(ks) && refuse(pre * "shares names an empty list; name a sector or several")
    J = [_st_at("shares: sector", s, d.sectors, "sectors"; pre) for s in ks]
    allunique(J) || refuse(pre * "shares of $(repr(k)) names a sector twice; name each once")
    rs = unique(d.region_of[J])
    rn = join(d.regions[rs], " and ")
    length(rs) == 1 || refuse(pre * "shares of $(repr(k)) names sectors of $rn; a share is of \
        one region's product, so name sectors of one region")
    return J, only(rs)
end

"The labour share of region r per recorded period: the growth check's wage bill over product."
function _st_labour_share(mm, dyn, r)
    ri = findfirst(==(r), mm.d.regions)
    return function (res)
        g = res.regional[res.regional.region .== r, :]
        wb = if mm.opts.skills
            sk = res.skill[res.skill.region .== r, :]
            [sum(sk.wage[sk.period .== t] .* sk.employment[sk.period .== t]) for t in g.period]
        else
            g.wage .* g.employment
        end
        return _gc_labour(mm, dyn, g, wb, ri, r) ./ g.gdp_nominal
    end
end

"A spec of soft targets on the blocks given, each with its instruments, and a watch beside them."
function structural(mm, dyn; periods = STRUCTURAL_DEFAULTS.periods, gdp = STRUCTURAL_DEFAULTS.gdp,
                    shares = STRUCTURAL_DEFAULTS.shares, intensity = STRUCTURAL_DEFAULTS.intensity,
                    breaks = copy(STRUCTURAL_DEFAULTS.breaks),
                    shares_by = STRUCTURAL_DEFAULTS.shares_by,
                    share_of = STRUCTURAL_DEFAULTS.share_of, sd = STRUCTURAL_DEFAULTS.sd,
                    prior_sd = STRUCTURAL_DEFAULTS.prior_sd, kw...)
    d, o, T = mm.d, mm.opts, dyn.n_periods
    S, R = d.sectors, d.regions
    bad = setdiff(keys(kw), fieldnames(BaselineSpec))
    isempty(bad) || refuse(ST_PRE * "unknown keyword $(join(bad, ", ")); give the blocks, their \
        options or a field of BaselineSpec")
    for f in (:instruments, :targets)
        haskey(kw, f) && refuse(ST_PRE * "$f come from the blocks; add more to the returned \
            spec's $f")
    end
    gdp === shares === intensity === nothing && refuse(ST_PRE * "no block given; give gdp, \
        shares or intensity")
    periods isa AbstractVector{<:Integer} && !isempty(periods) || refuse(ST_PRE * "periods = \
        $(repr(periods)); give the target periods as a vector or range")
    allunique(periods) && issorted(periods) || refuse(ST_PRE * "periods $periods must be unique \
        and increasing; give each period once, in order")
    first(periods) >= 2 && last(periods) <= T || refuse(ST_PRE * "periods $periods lie outside \
        the horizon 2:$T, the periods a driver moves in; give periods from 2 to n_periods = $T")
    np = length(periods)
    breaks isa AbstractVector{<:Integer} || refuse(ST_PRE * "breaks = $(repr(breaks)); give a \
        vector of periods")
    all(b -> 3 <= b <= last(periods), breaks) && allunique(breaks) && issorted(breaks) ||
        refuse(ST_PRE * "breaks $breaks must increase strictly within 3:$(last(periods)), the \
            window's periods after its first; give each break once, in order")
    shares_by in STRUCTURAL_VALUES.shares_by || refuse(ST_PRE * "unknown shares_by \
        $(repr(shares_by)); pick from :contrast, :taste, :use")
    share_of in STRUCTURAL_VALUES.share_of || refuse(ST_PRE * "unknown share_of \
        $(repr(share_of)); pick from :value_added, :gross_output")
    sds = Dict(b => _st_opt("sd", sd, b, STRUCTURAL_SD) for b in ST_BLOCKS)
    psd = Dict(b => _st_opt("prior_sd", prior_sd, b, STRUCTURAL_PRIOR_SD) for b in ST_BLOCKS)
    # every instrument moves from period 2 to the last target, on the breaks or a trend
    win(b) = (; periods = 2:last(periods), prior_sd = psd[b], breaks = collect(Int, breaks),
              profile = isempty(breaks) ? :trend : :piecewise)
    tg(ro, v, b, lab) = Target(readout = ro, periods = collect(periods), values = v, sd = sds[b],
                               sd_kind = :relative, label = lab)
    ins, tgs, seen = Instrument[], Target[], Set{String}()
    # gdp: region => real product, by phil common to its sectors
    if gdp !== nothing
        for (r, v) in _st_pairs("gdp", gdp, np)
            ri = _st_at("gdp: region", r, R, "regions")
            _bl_rlab(d, ri) || refuse(ST_PRE * "gdp of $r: it employs no labour, which the \
                growth instrument phil scales; drop it")
            push!(ins, Instrument(; driver = :phil, region = r, across = :common,
                                  label = "growth $r", win(:gdp)...))
            push!(tgs, tg(readout(:regional, :gdp; region = r), v, :gdp, "product of $r"))
            push!(seen, r)
        end
    end
    # shares: sectors of a region => their share of its share_of, by contrasts, taste or use
    if shares !== nothing
        dyn.sector_accounts || refuse(ST_PRE * "shares read the sectors' $share_of, a \
            sector-account column; set sector_accounts = true")
        dyn.gdp_index === :chained && refuse(ST_PRE * "shares sum the sectors' $share_of, and \
            chain-linked volumes do not add; set gdp_index = :fixed_base")
        if shares_by === :taste
            o.demand_shifters || refuse(ST_PRE * "shares_by = :taste moves household \
                preferences, which demand_shifters = false does not build; build with \
                ModelOptions(demand_shifters = true)")
        elseif shares_by === :use
            o.share_shifters && o.demand_shifters || refuse(ST_PRE * "shares_by = :use moves \
                every user's mix, which needs share_shifters and demand_shifters; build with \
                ModelOptions(share_shifters = true, demand_shifters = true)")
        end
        sh = [(_st_sectors(d, k)..., k, v) for (k, v) in _st_pairs("shares", shares, np)]
        J = reduce(vcat, first.(sh))
        two = join(unique(S[filter(j -> count(==(j), J) > 1, J)]), ", ")
        allunique(J) || refuse(ST_PRE * "shares name $two in two paths; give each sector one path")
        for ri in sort!(unique(getindex.(sh, 2)))
            r = R[ri]
            mine = [x for x in sh if x[2] == ri]
            rest = setdiff(sectors_in(d, ri), reduce(vcat, first.(mine)))
            isempty(rest) && refuse(ST_PRE * "shares give a path for every sector of $r, and \
                the shares of a region's sectors sum to one, so one path is one too many; leave a \
                sector or a list out")
            push!(seen, r)
            if shares_by === :contrast
                live(Js) = [S[j] for j in Js if _bl_lab(d, j)]
                gs = map(mine) do (Js, _, k, _)
                    g = live(Js)
                    isempty(g) && refuse(ST_PRE * "shares of $(repr(k)): no sector of it employs \
                        labour, which the contrasts of phil scale; set shares_by = :taste or :use")
                    g
                end
                isempty(live(rest)) && refuse(ST_PRE * "shares leave out only sectors of $r \
                    without labour, so the contrasts of phil have nothing to offset; leave out a \
                    sector with labour, or set shares_by = :taste or :use")
                push!(ins, Instrument(; driver = :phil, region = r, across = :mean_zero,
                                      weights = :value, groups = [gs; [live(rest)]],
                                      label = "share contrasts $r", win(:shares)...))
            end
            for (Js, _, k, v) in mine
                nm = join(S[Js], " + ")
                if shares_by === :taste
                    g = [S[j] for j in Js if _bl_hh_shared(mm, j, ri) > 1]
                    isempty(g) && refuse(ST_PRE * "shares of $(repr(k)): the household of $r buys \
                        none of it beside other goods, so no taste moves it; set shares_by = \
                        :contrast or :use")
                    push!(ins, Instrument(; driver = :taste, input = g, region = r,
                                          across = :common, label = "taste for $nm",
                                          win(:shares)...))
                elseif shares_by === :use
                    g = [S[j] for j in Js if any(q -> _bl_use(mm, j, q), eachindex(R))]
                    isempty(g) && refuse(ST_PRE * "shares of $(repr(k)): no user buys it beside \
                        another input, so no mix weight moves it; set shares_by = :contrast")
                    push!(ins, Instrument(; driver = :use, input = g, region = :all,
                                          across = :common, label = "use of $nm",
                                          win(:shares)...))
                end
                part = readout(:sectoral, share_of; sector = S[Js])
                whole = readout(:sectoral, share_of; region = r)
                push!(tgs, tg(readout_share(part, whole), v, :shares,
                              "share of $nm in $r's $(replace(String(share_of), '_' => ' '))"))
            end
        end
    end
    # intensity: sector => emissions over output, or region => its household's, by factors
    if intensity !== nothing
        o.emission_factors || refuse(ST_PRE * "intensity moves emission factors, which \
            emission_factors = false does not build; build with ModelOptions(emission_factors = \
            true)")
        sec, hh = String[], String[]
        for (k, v) in _st_pairs("intensity", intensity, np)
            j = k isa AbstractString ? findfirst(==(k), S) : nothing
            if j !== nothing
                _bl_emits(mm, j) > 0 || refuse(ST_PRE * "intensity of $k: it emits nothing in \
                    the benchmark, which an emission factor scales; drop it")
                push!(sec, k)
                push!(seen, R[d.region_of[j]])
                ro = readout_ratio(readout(:sectoral, :co2; sector = k),
                                   readout(:sectoral, :output; sector = k))
                push!(tgs, tg(ro, v, :intensity, "intensity of $k"))
                continue
            end
            k isa AbstractString && k in R || refuse(ST_PRE * "intensity names $(repr(k)), \
                neither a sector nor a region of this dataset; name a sector for its emissions \
                over output, or a region for its household's over consumption")
            d.co2_hh[findfirst(==(k), R)] > 0 || refuse(ST_PRE * "intensity of $k: its \
                household emits nothing in the benchmark, which emission_factor_hh scales; drop \
                it")
            push!(hh, k)
            push!(seen, k)
            ro = readout_ratio(readout(:regional, :household_co2; region = k),
                               readout(:regional, :consumption; region = k))
            push!(tgs, tg(ro, v, :intensity, "household intensity of $k"))
        end
        isempty(sec) || push!(ins, Instrument(; driver = :emission_factor, sector = sec,
                                              label = "intensity", win(:intensity)...))
        isempty(hh) || push!(ins, Instrument(; driver = :emission_factor_hh, region = hh,
                                             label = "household intensity", win(:intensity)...))
    end
    wr = [r for r in R if r in seen]
    w = [Watch(readout(:regional, :unemployment; region = r)) for r in wr]
    append!(w, [Watch(readout(:regional, :consumer_price; region = r)) for r in wr])
    # the product at current prices is a sector-account column
    dyn.sector_accounts && append!(w, [Watch(readout(_st_labour_share(mm, dyn, r),
                                                     "labour share, $r")) for r in wr])
    return BaselineSpec(; instruments = ins, targets = tgs, watch = w, engine = :joint, kw...)
end

const FC_PRE = "forward_calibration: "
# the forward calibration's depreciation rate per period, and the preset's prior sd on a growth rate
const FORWARD_DEPRECIATION = PARAMETERS.baseline.forward_depreciation
const FORWARD_PRIOR_SD = PARAMETERS.baseline.forward_prior_sd
# flat: a segment's CO2 path sets its price, and a prior on it would move the productivities
const FORWARD_SEGMENT_PRIOR_SD = PARAMETERS.baseline.forward_segment_prior_sd
const FC_CAPITAL = (:stated, :accumulated)
const FC_GDP = (:absorption, :income)
const FC_NET_SAVING = (:constant, :scaled)
const FC_WORLD = (:closed, :open)
const FC_CARBON = (:none, :prices, :cap)
const FC_FREE = (:none, :grandfathered, :output_based, :emissions_based, :refunded)
const FC_LEVY = (:output, :fuel)
const FC_CARRIERS = (:productivity, :resource)

"The fuel base's coverage: a departure where fuel buyers' CO2 stays on output, a note otherwise."
function _fc_coverage(d, o)
    o.carbon !== :none && o.carbon_levy === :fuel || return (dep = nothing, note = nothing)
    f = map(x -> round(x; sigdigits = 2), fuel_shares(d, o))
    dep = f.buyers > 0 ? "carbon_levy = :fuel leaves $(f.buyers) of benchmark emissions of \
        sectors that buy a fuel good on output, the fuel account not carrying them, and the \
        reference " * "prices them on each fuel; use forward_options(fuel_account = \
        :apportioned), or a table whose fuel account carries them" : nothing
    note = f.nofuel > 0 ? FC_PRE * "carbon_levy = :fuel leaves $(f.nofuel) of benchmark \
        emissions on output in sectors that buy no fuel good, emissions no fuel leg carries" :
        nothing
    return (; dep, note)
end

"Refuse `v` unless one of `vals`, naming them; `pre` names the function."
_fc_pick(pre, what, v, vals) = v in vals || refuse(pre * "unknown $what $(repr(v)); pick from \
    $(join(repr.(vals), ", "))")

"A rate per period 2:T from one number or one per period, for each key of pairs `x`."
function _fc_rates(pre, what, x, T)
    ok = x isa AbstractDict || x isa AbstractVector && all(y -> y isa Pair, x)
    ok || refuse(pre * "$what = $(repr(x)); give key => rate pairs, as a Dict or a vector of \
        pairs")
    ps = x isa AbstractDict ? sort!(collect(pairs(x)); by = p -> repr(first(p))) : collect(x)
    allunique(first.(ps)) || refuse(pre * "$what names a key more than once; name each once")
    return map(ps) do (k, v)
        g = _bl_per_period(pre * "$what of $(repr(k)): ", "the rate", v, T - 1)
        all(y -> isfinite(y) && y > -1, g) || refuse(pre * "$what of $(repr(k)) is $g; give a \
            finite rate above -1 per period")
        k => g
    end
end

"A level per period 2:T, the benchmark's in period 1, from one number or one per period."
function _fc_levels(pre, what, v, T)
    x = v isa Real ? fill(Float64(v), T - 1) :
        v isa AbstractVector{<:Real} && length(v) == T - 1 ? Float64.(v) :
        refuse(pre * "$what = $(repr(v)); give one number or one per period 2:$T, $(T - 1) \
            of them")
    all(y -> isfinite(y) && y >= 0, x) || refuse(pre * "$what is $x; give finite levels of zero \
        or more")
    return x
end

"Benchmark CO2 under the permit: the priced basket, and the households' where it prices them."
_fc_covered(d, o) = sum(carbon_base(d, o)) + (o.carbon_hh ? sum(hh_covered(d, o)) : 0.0)

"Per region of `gdp`, the target index of product over periods 1:T, from its growth per period."
function _fc_growth(pre, mm, gdp, T)
    R = mm.d.regions
    out = Dict{String,Vector{Float64}}()
    for (r, g) in _fc_rates(pre, "gdp", gdp, T)
        r isa AbstractString && r in R || refuse(pre * "gdp: region $(repr(r)) is not in this \
            dataset; pick from $(join(R, ", "))")
        out[r] = cumprod([1.0; 1 .+ g])
    end
    return out
end

"The stated capital stock over base, region by period: gross investment rides the index."
function _fc_kref(mm, dyn, G)
    d, T = mm.d, dyn.n_periods
    dp, kb = _gc_capital_base(mm, dyn)
    ib = public_budgets(d, mm.opts)
    K = ones(length(d.regions), T)
    for (ri, r) in enumerate(d.regions), t in 1:(T - 1)
        g = haskey(G, r) ? G[r][t] : 1.0
        K[ri, t + 1] = (1 - dp[ri]) * K[ri, t] + (ib.i[ri] - ib.di[ri]) * g / kb[ri]
    end
    return K
end

# a cap's fuel base costs a run what output does; a sequential fit's run 1.9 times, as measured
"ModelOptions of the forward closure; under a cap :auto levies apportioned fuel, revenue by share."
function forward_options(; net_saving = FORWARD_OPTIONS_DEFAULTS.net_saving,
                         world = FORWARD_OPTIONS_DEFAULTS.world,
                       carbon = FORWARD_OPTIONS_DEFAULTS.carbon,
                       carbon_households = FORWARD_OPTIONS_DEFAULTS.carbon_households,
                       generation = FORWARD_OPTIONS_DEFAULTS.generation,
                       aeei = FORWARD_OPTIONS_DEFAULTS.aeei,
                       capped = copy(FORWARD_OPTIONS_DEFAULTS.capped),
                       segments = FORWARD_OPTIONS_DEFAULTS.segments,
                       data = FORWARD_OPTIONS_DEFAULTS.data,
                       cbam_segment = FORWARD_OPTIONS_DEFAULTS.cbam_segment,
                       free_allocation = FORWARD_OPTIONS_DEFAULTS.free_allocation,
                       carbon_levy = FORWARD_OPTIONS_DEFAULTS.carbon_levy,
                       permit_revenue = FORWARD_OPTIONS_DEFAULTS.permit_revenue,
                       fuel_account = FORWARD_OPTIONS_DEFAULTS.fuel_account,
                       fuel_carbon = copy(FORWARD_OPTIONS_DEFAULTS.fuel_carbon))
    pre, ov = "forward_options: ", FORWARD_OPTIONS_VALUES
    _fc_pick(pre, "net_saving", net_saving, ov.net_saving)
    _fc_pick(pre, "world", world, ov.world)
    _fc_pick(pre, "carbon", carbon, ov.carbon)
    generation isa Bool && aeei isa Bool && carbon_households isa Bool ||
        refuse(pre * "generation, aeei and carbon_households are switches; give true or false")
    carbon === :none && carbon_households && refuse(pre * "carbon_households prices the \
        households' CO2, and carbon = :none prices none; set carbon = :prices or :cap")
    _fc_pick(pre, "free_allocation", free_allocation, ov.free_allocation)
    free_allocation === :none || carbon === :cap || refuse(pre * "free_allocation gives \
        permits free, and carbon = :$carbon builds none; set carbon = :cap")
    _fc_pick(pre, "carbon_levy", carbon_levy, ov.carbon_levy)
    _fc_pick(pre, "permit_revenue", permit_revenue, ov.permit_revenue)
    # the reference's under a cap: permits on each fuel input, revenue by share in the cap
    carbon_levy === :auto && (carbon_levy = carbon === :cap ? :fuel : :output)
    permit_revenue === :auto && (permit_revenue = carbon === :cap ? :cap_share : :levied)
    _fc_pick(pre, "fuel_account", fuel_account, ov.fuel_account)
    # the reference's emission coefficients by fuel: the account's missing CO2 apportioned
    fuel_account === :auto &&
        (fuel_account = carbon === :cap && carbon_levy === :fuel ? :apportioned : :table)
    fuel_account === :table || carbon_levy === :fuel || refuse(pre * "fuel_account = \
        :apportioned puts CO2 on the fuel legs, and carbon_levy = :$carbon_levy prices none; set \
        carbon_levy = :fuel")
    isempty(fuel_carbon) || fuel_account === :apportioned || refuse(pre * "fuel_carbon weighs \
        the fuel goods of fuel_account = :apportioned; set it, or drop fuel_carbon")
    permit_revenue === :levied || carbon === :cap || refuse(pre * "permit_revenue divides the \
        revenue of permits, and carbon = :$carbon sells none; set carbon = :cap")
    carbon_levy === :output || carbon !== :none || refuse(pre * "carbon_levy sets where CO2 is \
        priced, and carbon = :none prices none; set carbon = :prices or :cap")
    capped isa AbstractVector{<:AbstractString} || refuse(pre * "capped = $(repr(capped)); give \
        a vector of sector names")
    kw = (labour = full_employment(), participation = :fixed, passive_labour = :fixed,
          household = :propensity, propensity_form = :average, investment = :saving,
          investment_pool = :regional, public_agents = :regional, baseline_scale = true,
          external = ExternalClosure(target = net_saving === :constant ? :path : :benchmark))
    # a closed world: each region's net saving is lent to the table's other regions
    world === :closed && (kw = (kw..., trade = :mrio))
    carbon === :prices && (kw = (kw..., carbon = :tax, carbon_hh = carbon_households))
    carbon === :cap && (kw = (kw..., carbon = :ets, ets_clearing = :auxiliary,
                              carbon_hh = carbon_households))
    segments === nothing && !isempty(cbam_segment) && refuse(pre * "cbam_segment names the \
        segment whose permit price the border duty levies; give segments")
    segments === nothing || (kw = merge(kw, _fc_ets_options(pre, carbon, carbon_households,
                                                            segments, data, cbam_segment)))
    generation && (kw = (kw..., production = :klems, generation_nest = :technology,
                         share_shifters = true))
    aeei && (kw = (kw..., cell_productivity = true))
    isempty(capped) || (kw = (kw..., cap_sectors = collect(String, capped)))
    free_allocation === :none || (kw = (kw..., ets_allocation = free_allocation))
    carbon_levy === :output || (kw = (kw..., carbon_levy = carbon_levy))
    permit_revenue === :levied || (kw = (kw..., permit_revenue = permit_revenue))
    fuel_account === :table || (kw = (kw..., fuel_account = fuel_account))
    isempty(fuel_carbon) || (kw = (kw..., fuel_carbon = Dict{String,Float64}(fuel_carbon)))
    return kw
end

"The segments' caps as ModelOptions keywords: the households on their fuel where a cap holds them."
function _fc_ets_options(pre, carbon, hh, segments, data, cb)
    carbon === :cap || refuse(pre * "segments caps the emitters of carbon = :cap; under carbon = \
        :$carbon give segments to forward_calibration, which fits each segment's CO2 price; set \
        carbon = :cap, or drop segments here")
    data isa MacroData || refuse(pre * "segments sorts each emitter into a sector or a region's \
        households by the table; give data, the loaded table")
    list = _fc_seglist(pre, data, segments; co2 = false)
    gs = [EtsSegment(x.name; sectors = x.sectors, households = x.households) for x in list]
    held = any(g -> !isempty(g.households), gs)
    kw = (ets_segments = gs, carbon_hh = hh || held)
    held && (kw = (kw..., household_emissions = :fuel))
    return isempty(cb) ? kw : (kw..., cbam_segment = String(cb))
end

"`dyn` with the forward calibration's paths: capital, saving, AEEI, generators, CO2, free share."
function forward_dyn(mm, dyn; gdp,
                   # the two coincide only where investment grows at the product's rate
                   capital = FORWARD_DYN_DEFAULTS.capital,
                   depreciation = FORWARD_DYN_DEFAULTS.depreciation,
                   aeei = FORWARD_DYN_DEFAULTS.aeei, generation = FORWARD_DYN_DEFAULTS.generation,
                   capped = copy(FORWARD_DYN_DEFAULTS.capped),
                   co2_price = FORWARD_DYN_DEFAULTS.co2_price,
                   co2_price_hh = FORWARD_DYN_DEFAULTS.co2_price_hh,
                   ets_cap = FORWARD_DYN_DEFAULTS.ets_cap,
                   segments = FORWARD_DYN_DEFAULTS.segments,
                   free_allocation = FORWARD_DYN_DEFAULTS.free_allocation)
    pre, d, o, T = "forward_dyn: ", mm.d, mm.opts, dyn.n_periods
    S, R = d.sectors, d.regions
    _fc_pick(pre, "capital", capital, FORWARD_DYN_VALUES.capital)
    depreciation isa Real && 0 < depreciation < 1 || refuse(pre * "depreciation = \
        $(repr(depreciation)); give a rate in (0, 1)")
    T >= 2 || refuse(pre * "n_periods = $T; a path needs two periods or more")
    kw = Dict{Symbol,Any}(:depreciation => Float64(depreciation), :sector_accounts => true,
                          :report_detail => :extended)
    if capital === :accumulated
        o.capital_supply === :stock || refuse(pre * "capital = :accumulated accumulates the \
            stock, which capital_supply = :return solves; build with capital_supply = :stock")
        merge!(kw, Dict(:capital_accum => true, :capital_growth => :none))
    else
        o.capital_supply === :stock || refuse(pre * "capital = :stated states the stock, which \
            capital_supply = :return solves; build with capital_supply = :stock")
        G = _fc_growth(pre, mm, gdp, T)
        K = _fc_kref(mm, _with(dyn; depreciation = Float64(depreciation)), G)
        uk, ix = dyn.kref, Dict(r => i for (i, r) in enumerate(R))
        kw[:capital_accum] = false
        kw[:kref] = (r, t) -> K[ix[r], clamp(t, 1, T)] * uk(r, t)
    end
    if o.external.target === :path
        ca, live = ca_benchmark(d, o), [_bl_ca_live(mm, ri) for ri in eachindex(R)]
        uca = dyn.ca_path
        kw[:ca_path] = (r, t) -> (ri = _fc_ix(R, r); live[ri] ? ca[ri] + uca(r, t) : uca(r, t))
    end
    a = aeei isa Real ? Dict(r => Float64(aeei) for r in R) :
        Dict(String(k) => only(v) for (k, v) in _fc_rates(pre, "aeei", aeei, 2))
    isfinite(get(a, first(R), 0.0)) && get(a, first(R), 0.0) > -1 || refuse(pre * "aeei = \
        $aeei; give a finite rate above -1")
    for r in sort!(collect(keys(a)))
        r in R || refuse(pre * "aeei: region $(repr(r)) is not in this dataset; pick from \
            $(join(R, ", "))")
    end
    gen = gen_rows(d, o)
    if any(!iszero, values(a))
        o.cell_productivity || refuse(pre * "aeei moves the producers' energy inputs cell by \
            cell, which cell_productivity = false does not build; build with \
            ModelOptions(cell_productivity = true)")
        sx, uph = Dict(s => j for (j, s) in enumerate(S)), dyn.phic
        ar = [get(a, R[d.region_of[j]], 0.0) for j in eachindex(S)]
        kw[:phic] = (i, s, t) -> (j = sx[s];
            d.emask[sx[i]] && !gen[j] ? (1 + ar[j])^(clamp(t, 1, T) - 1) * uph(i, s, t) :
                                        uph(i, s, t))
    end
    if generation !== nothing
        any(gen) || refuse(pre * "generation moves the generators' productivity, and this build \
            has none; build with production = :klems and generation_nest = :technology")
        gr = Dict(String(k) => g for (k, g) in _fc_rates(pre, "generation", generation, T))
        tech = unique(_gm_tech.(S[gen]))
        bad = setdiff(keys(gr), tech)
        isempty(bad) || refuse(pre * "generation names $(join(sort!(collect(bad)), ", ")), not a \
            technology of this build; pick from $(join(tech, ", "))")
        f(s, t) = (j = findfirst(==(s), S); j !== nothing && gen[j] &&
                   haskey(gr, _gm_tech(s)) ? prod(1 .+ gr[_gm_tech(s)][1:(clamp(t, 1, T) - 1)]) :
                   1.0)
        for fld in (:phil, :phik, :phim)
            u = getfield(dyn, fld)
            kw[fld] = (s, t) -> f(s, t) * u(s, t)
        end
    end
    if !isempty(capped)
        capped isa AbstractVector{<:AbstractString} || refuse(pre * "capped = $(repr(capped)); \
            give a vector of sector names")
        miss = setdiff(capped, o.cap_sectors isa Symbol ? S : o.cap_sectors)
        isempty(miss) || refuse(pre * "capped names $(join(miss, ", ")), which the build does not \
            cap; build with cap_sectors listing them")
        cs, uc = Set(capped), dyn.caps
        merge!(kw, Dict(:caps => (s, t) -> s in cs ? 1.0 : uc(s, t), :cap_index => :fixed))
    end
    _fc_carbon!(kw, pre, mm, dyn, co2_price, co2_price_hh, ets_cap)
    _fc_segment_caps!(kw, pre, mm, dyn, segments)
    _fc_free!(kw, pre, mm, dyn, free_allocation)
    return _with(dyn; kw...)
end

"The CO2 prices on sectors and households, money per kg, and the permit cap, into `kw`."
function _fc_carbon!(kw, pre, mm, dyn, price, price_hh, cap)
    d, o, T = mm.d, mm.opts, dyn.n_periods
    S, R = d.sectors, d.regions
    seg = ets_segment_map(d, o)
    segd = o.carbon === :ets && seg.K > 0
    if price !== nothing
        o.carbon === :tax || segd || refuse(pre * "co2_price sets each sector's CO2 price, which \
            carbon = :$(o.carbon) does not take; build with forward_options(carbon = :prices)")
        ps = price isa AbstractVector && all(y -> y isa Pair, price) ? price :
             refuse(pre * "co2_price = $(repr(price)); give region or sector => price pairs")
        P = Dict{String,Vector{Float64}}()
        for (k, v) in ps
            js = k in R ? sectors_in(d, _fc_ix(R, k)) : k in S ? [_fc_ix(S, k)] :
                 refuse(pre * "co2_price names $(repr(k)), neither a region nor a sector here")
            x = _fc_levels(pre, "co2_price of $k", v, T)
            for j in js
                haskey(P, S[j]) && refuse(pre * "co2_price prices $(S[j]) twice; name it once")
                seg.sec[j] == 0 || refuse(pre * "co2_price prices $(S[j]), which segment \
                    $(seg.names[seg.sec[j]]) prices from its cap; price the emitters no segment \
                    covers")
                P[S[j]] = x
            end
        end
        up = dyn.carbon_price
        kw[:carbon_price] = (s, t) -> haskey(P, s) && t > 1 ? P[s][min(t, T) - 1] : up(s, t)
    end
    if price_hh !== nothing
        (o.carbon === :tax || segd) && o.carbon_hh || refuse(pre * "co2_price_hh prices the \
            households' CO2, which this build does not; build with forward_options(carbon = \
            :prices, carbon_households = true)")
        ph = price_hh isa AbstractVector && all(y -> y isa Pair && first(y) in R, price_hh) ?
             Dict(String(k) => _fc_levels(pre, "co2_price_hh of $k", v, T)
                  for (k, v) in price_hh) :
             refuse(pre * "co2_price_hh = $(repr(price_hh)); give region => price pairs")
        for r in filter(in(keys(ph)), R)
            k = seg.hh[_fc_ix(R, r)]
            k == 0 || refuse(pre * "co2_price_hh prices the households of $r, which segment \
                $(seg.names[k]) prices from its cap; price the emitters no segment covers")
        end
        uh = dyn.carbon_price_hh
        kw[:carbon_price_hh] = (r, t) -> haskey(ph, r) && t > 1 ? ph[r][min(t, T) - 1] :
                                         uh(r, t)
    end
    cap === nothing && return kw
    o.carbon === :ets || refuse(pre * "ets_cap sets the permit cap, which carbon = \
        :$(o.carbon) does not build; build with forward_options(carbon = :cap)")
    segd && refuse(pre * "ets_cap sets one permit cap, and this build splits it into \
        ets_segments; give segments, a CO2 level per segment")
    c = [1.0; _fc_levels(pre, "ets_cap", cap, T)] .* _fc_covered(d, o)
    merge!(kw, Dict(:ets_cap => t -> c[clamp(t, 1, T)], :ets_cap_index => :fixed))
    return kw
end

"Each sector's free share per period 2:T, as its ets_allocation reads it, into `kw` as ets_free."
function _fc_free!(kw, pre, mm, dyn, free)
    free === nothing && return kw
    d, o, T = mm.d, mm.opts, dyn.n_periods
    S, R = d.sectors, d.regions
    _free_built(o) || refuse(pre * "free_allocation gives each sector's permits free, and this \
        build auctions them; build with forward_options(carbon = :cap, free_allocation = \
        :refunded)")
    free isa AbstractVector && all(y -> y isa Pair, free) ||
        refuse(pre * "free_allocation = $(repr(free)); give region or sector => share pairs")
    F = Dict{String,Vector{Float64}}()
    cb, seg = carbon_base(d, o), ets_segment_map(d, o)
    # a region's share falls on its sectors under a cap; a sector named is taken as given
    held(j) = cb[j] > 0 && (seg.K == 0 || seg.sec[j] > 0)
    for (k, v) in free
        js = k in R ? filter(held, sectors_in(d, _fc_ix(R, k))) : k in S ? [_fc_ix(S, k)] :
             refuse(pre * "free_allocation names $(repr(k)), neither a region nor a sector here")
        x = _fc_levels(pre, "free_allocation of $k", v, T)
        for j in js
            haskey(F, S[j]) && refuse(pre * "free_allocation gives $(S[j]) a share twice; name \
                it once")
            F[S[j]] = x
        end
    end
    uf = something(dyn.ets_free, (s, t) -> 0.0)
    kw[:ets_free] = (s, t) -> haskey(F, s) && t > 1 ? F[s][min(t, T) - 1] : uf(s, t)
    return kw
end

"Each segment's cap in kg, its CO2 levels times its benchmark CO2, held fixed, into `kw`."
function _fc_segment_caps!(kw, pre, mm, dyn, segments)
    segments === nothing && return kw
    d, o, T = mm.d, mm.opts, dyn.n_periods
    o.carbon === :ets && !isempty(o.ets_segments) || refuse(pre * "segments caps the build's \
        ets_segments, and this build has none; build with forward_options(carbon = :cap, \
        segments, data)")
    list = _fc_seglist(pre, d, segments)
    _fc_same_segments(pre, mm, list)
    c = Dict(x.name => [1.0; _fc_levels(pre, "segment $(x.name)'s co2", x.co2, T)] .*
                       _fc_segbase(d, o, x) for x in list)
    merge!(kw, Dict(:ets_segment_cap => (n, t) -> c[n][clamp(t, 1, T)],
                    :ets_segment_index => Dict(x.name => :fixed for x in list)))
    return kw
end

"CO2 of emitters `E` of table `d`, sectors and regions' households, in each period of `res`."
function _fc_co2(res, E, d)
    sec = res.sectoral[in.(res.sectoral.sector, Ref(E)), [:period, :co2]]
    x = [sum(sec.co2[sec.period .== t]; init = 0.0) for t in sort!(unique(res.regional.period))]
    for r in E
        g = res.regional[res.regional.region .== r, :]
        nrow(g) == 0 && continue
        # the region's CO2 less its sectors' is its households'
        own = d.sectors[sectors_in(d, findfirst(==(r), d.regions))]
        s = res.sectoral[in.(res.sectoral.sector, Ref(own)), [:period, :co2]]
        x .+= g.co2 .- [sum(s.co2[s.period .== t]; init = 0.0) for t in g.period]
    end
    return x
end

"Each segment of `segments`: name, sectors, regions for their households, its CO2 or nothing."
function _fc_seglist(pre, d, segments; co2 = true)
    form(x) = x isa NamedTuple && (keys(x) == (:emitters, :co2) || !co2 && keys(x) == (:emitters,))
    segments isa AbstractVector && all(x -> x isa Pair && form(last(x)), segments) ||
        refuse(pre * "segments = $(repr(segments)); give name => (emitters = sectors or regions \
            for their households, co2 = its CO2 over benchmark per period) pairs")
    seen, out = String[], []
    for (nm, x) in segments
        E = x.emitters isa AbstractString ? [String(x.emitters)] : String.(x.emitters)
        bad = setdiff(E, [d.sectors; d.regions])
        isempty(bad) || refuse(pre * "segment $nm: $(join(bad, ", ")) is neither a sector \
            nor a region here")
        dup = intersect(E, seen)
        isempty(dup) || refuse(pre * "segment $nm: $(join(dup, ", ")) is in another segment; \
            put each emitter in one")
        append!(seen, E)
        push!(out, (; name = String(nm), emitters = E, sectors = filter(in(d.sectors), E),
                    households = filter(in(d.regions), E), co2 = get(x, :co2, nothing)))
    end
    return out
end

"Per segment of emitters, one CO2 price by period and the exact targets on the segment's CO2."
function _fc_segments!(ins, tgs, mm, dyn, segments, periods, sd)
    sd isa Real && isfinite(sd) && sd > 0 || refuse(FC_PRE * "segment_prior_sd = \
        $(repr(sd)); give a positive finite prior sd for the segments' fitted prices")
    capped = segments !== nothing && !isempty(mm.opts.ets_segments)
    why = capped ? "the build's caps clear them" : "it gives no segments"
    sd == FORWARD_SEGMENT_PRIOR_SD || segments !== nothing && !capped ||
        refuse(FC_PRE * "segment_prior_sd sets the prior of the segments' fitted prices, and \
        this fit prices none: $why; drop it")
    segments === nothing && return
    d, T = mm.d, dyn.n_periods
    # a build with ets_segments clears its caps in the model, so its segments need no price
    capped && return _fc_capped(mm, dyn, segments)
    for (; name, emitters, co2) in _fc_seglist(FC_PRE, d, segments)
        E, nm = emitters, name
        pr = [s for s in E if s in d.sectors && any(t -> dyn.carbon_price(s, t) != 0, 2:T)]
        isempty(pr) || refuse(FC_PRE * "segment $nm: $(join(pr, ", ")) carries co2_price; \
            price an emitter by its path or by its segment, not both")
        v = _fc_levels(FC_PRE, "segment $nm's co2", co2, T)
        push!(ins, Instrument(; driver = :carbon, sector = E, groups = [E], profile = :free,
                              periods = 2:last(periods), prior = 0.0,
                              prior_sd = sd, label = "CO2 price, $nm"))
        push!(tgs, Target(readout = readout_index(readout(res -> _fc_co2(res, E, d),
                                                          "CO2 of $nm")),
                          periods = collect(periods), values = v[periods .- 1],
                          label = "CO2 of $nm"))
    end
end

"Refuse segments that are not the build's, by name and emitters."
function _fc_same_segments(pre, mm, list)
    gs = mm.opts.ets_segments
    want = [(g.name, sort(g.sectors), sort(g.households)) for g in gs]
    have = [(x.name, sort(x.sectors), sort(x.households)) for x in list]
    a, b = join([x.name for x in list], ", "), join([g.name for g in gs], ", ")
    sort(want) == sort(have) || refuse(pre * "segments names $a with their emitters, and the \
        build's ets_segments are $b with theirs; give the segments the build was made with")
    return
end

"Each segment's benchmark CO2 under its cap: its sectors' priced basket, its households'."
_fc_segbase(d, o, x) = sum(carbon_base(d, o)[indexin(x.sectors, d.sectors)]; init = 0.0) +
                       sum(hh_covered(d, o)[indexin(x.households, d.regions)]; init = 0.0)

"Refuse caps in `dyn` that are not the segments' CO2 levels over their benchmark."
function _fc_capped(mm, dyn, segments)
    d, o, T = mm.d, mm.opts, dyn.n_periods
    list = _fc_seglist(FC_PRE, d, segments)
    _fc_same_segments(FC_PRE, mm, list)
    dyn.ets_segment_cap === nothing && refuse(FC_PRE * "the build caps its segments, and dyn \
        gives no ets_segment_cap; set it with forward_dyn(...; segments)")
    for x in list
        c = [1.0; _fc_levels(FC_PRE, "segment $(x.name)'s co2", x.co2, T)] .* _fc_segbase(d, o, x)
        all(t -> isapprox(dyn.ets_segment_cap(x.name, t), c[t]; rtol = 1e-12), 1:T) &&
            _segindex(dyn, x.name) === :fixed || refuse(FC_PRE * "segment $(x.name)'s cap in dyn \
            is not its co2 times its benchmark CO2, held fixed; set it with \
            forward_dyn(...; segments)")
    end
    return
end

"The mix's instruments and targets; under `cost` one share left free, its row the cost's."
function _fc_mix(mm, mix, periods, prior_sd, cost, T)
    cost === nothing && return generation_mix(mm; mix..., periods = collect(periods),
                                              sd = 0.0, prior_sd, profile = :free)
    d, o = mm.d, mm.opts
    ri = findfirst(==(get(mix, :region, nothing)), d.regions)
    ri === nothing && return generation_mix(mm; mix..., periods = collect(periods), sd = 0.0)
    gen = gen_rows(d, o)
    J = [j for j in sectors_in(d, ri) if gen[j]]
    tech = _gm_tech.(d.sectors[J])
    ref = get(mix, :reference, :largest)
    ref = ref === :largest ? tech[argmax(d.x0[J])] : ref
    vals = Dict(String(k) => x for (k, x) in get(mix, :values, Pair[]))
    free = setdiff(tech, [ref], keys(vals))
    length(free) == 1 || refuse(FC_PRE * "generation_cost takes the place of one technology's \
        share, and the mix leaves $(isempty(free) ? "none" : join(free, ", ")) out; give the \
        shares of every technology but the reference, $ref, and one other")
    f = only(free)
    # its share target is set aside; the cost row takes its place
    m = merge(mix, (; values = [collect(pairs(vals)); f => d.x0[J[findfirst(==(f), tech)]] /
                                                         sum(d.x0[J])]))
    gm = generation_mix(mm; m..., periods = collect(periods), sd = 0.0, prior_sd,
                        profile = :free)
    c = _fc_levels(FC_PRE, "generation_cost", cost, T)
    gs = d.sectors[J]
    unit = readout_ratio(readout(:sectoral, :gross_output_nominal; sector = gs),
                         readout(:sectoral, :gross_output; sector = gs);
                         label = "unit cost of $(d.regions[ri])'s generation")
    tg = [filter(t -> !startswith(t.readout.label, "share of $f in"), gm.targets);
          Target(readout = readout_index(unit), periods = collect(periods),
                 values = c[periods .- 1], label = "cost of $(d.regions[ri])'s generation")]
    return (; gm.instruments, targets = tg, gm.watch)
end

"Region r's position in R."
_fc_ix(R, r) = findfirst(==(r), R)

"The regions in `R` where `bad(ri)` holds, joined; empty where none."
_fc_where(R, bad) = join([r for (ri, r) in enumerate(R) if bad(ri)], ", ")

"Whether driver `f` of dyn reads `v` at every key of `keys` and period 2:T."
_fc_flat(f, keys, T, v) = all(f(k..., t) == v for k in keys for t in 2:T)

"Each departure of a build and its options from the forward calibration's closure, with its fix."
function forward_departures(mm, dyn; gdp, capital = FORWARD_DEPARTURES_DEFAULTS.capital,
                            carriers = FORWARD_DEPARTURES_DEFAULTS.carriers,
                            energy = FORWARD_DEPARTURES_DEFAULTS.energy)
    pre, d, o, T = "forward_departures: ", mm.d, mm.opts, dyn.n_periods
    S, R = d.sectors, d.regions
    _fc_pick(pre, "capital", capital, FC_CAPITAL)
    _fc_pick(pre, "carriers", carriers, FC_CARRIERS)
    out = String[]
    add(ok, what) = ok || push!(out, what)
    add(carriers === :productivity, "carriers = :resource holds the carriers' prices by their \
        natural resources' endowments, and the reference holds them by their productivity, the \
        endowments exogenous; use carriers = :productivity")
    rsp = resource_split(d, o)
    bare = energy === nothing ? String[] :
        unique([S[j] for (k, _) in _fc_rates(pre, "energy", energy, T)
                for j in first(_st_sectors(d, k; pre)) if rsp === nothing || !(j in rsp.js)])
    add(isempty(bare), "energy names $(join(bare, ", ")) as primary-energy carriers, with no \
        natural resource, and the reference's carriers " * "each have one, set against their other \
        inputs at an elasticity of 0.6; give each resource_share and resource_esub")
    clr = wage_clears(d, o)
    beh(r) = o.behavioural_regions === nothing || r in o.behavioural_regions
    add(all(ri -> beh(R[ri]) && all(clr[ri, :]), eachindex(R)), "the wage does not clear the \
        labour market in $(_fc_where(R, ri -> !(beh(R[ri]) && all(clr[ri, :])))); build with \
        labour = full_employment() and every region behavioural")
    add(o.participation === :fixed && o.passive_labour === :fixed, "labour supply responds to the \
        wage under participation = :$(o.participation) and passive_labour = \
        :$(o.passive_labour); build with participation = :fixed and passive_labour = :fixed")
    add(dyn.migration === :none, "labour moves between regions under migration = \
        :$(dyn.migration); set migration = :none")
    prop = o.household === :propensity
    add(prop, "household = :rule sets consumption by a rule, not a fixed share of income; build \
        with household = :propensity")
    aff = prop ? _fc_where(R, ri -> mm.hh.autb[ri] != 0) : ""
    add(isempty(aff), "the propensity is affine in $aff, so the saving share moves with \
        income; build with propensity_form = :average")
    add(o.investment === :saving && o.public_agents === :regional &&
        o.investment_pool === :regional, "investment does not equal each region's saving under \
        investment = :$(o.investment), public_agents = :$(o.public_agents) and investment_pool \
        = :$(o.investment_pool); build with " * "investment = :saving, public_agents = \
        :regional and investment_pool = :regional")
    if o.external.target === :path
        ca, up = ca_benchmark(d, o), dyn.ca_path
        off = _fc_where(R, ri -> _bl_ca_live(mm, ri) && any(t -> up(R[ri], t) != ca[ri], 2:T))
        add(isempty(off), "ca_path leaves the benchmark net-saving term in $off; give \
            ca_path the benchmark lending, as forward_dyn does")
    else
        push!(out, "external target = :$(o.external.target) does not hold the benchmark \
            net-saving term; build with ExternalClosure(target = :path) and set ca_path as \
            forward_dyn does")
    end
    add(dyn.tariff === nothing && dyn.import_duty === nothing, "trade costs move with the \
        tariff or import_duty path; drop them")
    if o.demand_shifters
        hc = [(S[i], R[r]) for (i, r) in mm.dsh.cell]
        moved = [f for (f, k, v) in ((:taste, hc, 1.0), (:committed, hc, 1.0),
                                     (:committed_shift, hc, 0.0),
                                     (:investment_weight, _final_keys(mm, :investment), 1.0),
                                     (:government_weight, _final_keys(mm, :government), 1.0))
                 if !_fc_flat(getfield(dyn, f), k, T, v)]
        add(isempty(moved), "preferences move with $(join(moved, ", ")); leave them at their \
            neutral values")
    end
    add(_fc_flat(dyn.epsilon, ((r,) for r in R), T, 0.0), "epsilon shocks consumption; leave it \
        at zero")
    cs = cap_sector_set(d, o)
    off = [s for s in cs if !_fc_flat(dyn.caps, ((s,),), T, 1.0)]
    add(isempty(cs) || isempty(off) && dyn.cap_index === :fixed, "the caps hold sales of \
        $(join(isempty(off) ? cs : off, ", ")) off the base year's under cap_index = \
        :$(dyn.cap_index); set caps to 1 and cap_index = :fixed, as forward_dyn's capped does")
    add(o.carbon !== :ets || !isempty(o.ets_segments) || dyn.ets_cap_index === :fixed,
        "ets_cap_index = :scale moves the permit cap with the economy, and the reference caps \
        are tonnes; set ets_cap_index = :fixed")
    ob = o.carbon === :ets && o.carbon_levy === :output
    add(!ob, "carbon_levy = :output charges each sector's permits on its output at a fixed kg \
        per unit, and the reference " * "charges them on each fossil fuel it burns, in fixed \
        proportion to the fuel; use forward_options(carbon_levy = :fuel)")
    (c = _fc_coverage(d, o).dep) === nothing || push!(out, c)
    fa = o.carbon === :ets ? o.ets_allocation : :auctioned
    how = (grandfathered = "gives each sector a share of its benchmark permits as a lump sum",
           output_based = "frees permits on current output at the benchmark intensity",
           emissions_based = "discounts the price on a share of each sector's own emissions")
    # with kg fixed per unit of output these two give the refund's equilibrium
    same = ob && (fa === :emissions_based || fa === :output_based && !o.emission_factors)
    add(!haskey(how, fa), "ets_allocation = :$fa $(get(how, fa, "")), and the reference \
        refunds a share of each sector's permit bill as a subsidy on its output, the price paid \
        in full on every kg" * (same ? "; on this build's output base, with kg fixed per unit of \
        output, the two give one equilibrium, which the fuel base parts" : "") * "; use \
        free_allocation = :refunded")
    add(o.carbon !== :ets || o.permit_revenue === :cap_share, "permit_revenue = :levied pays \
        each permit levy where tax_incidence routes the region's taxes, and the reference " *
        "distributes the permit revenue by each region's share in the cap; use \
        forward_options(permit_revenue = :cap_share)")
    sc = [g.name for g in o.ets_segments if _segindex(dyn, g.name) !== :fixed]
    add(o.carbon !== :ets || isempty(sc), "ets_segment_index = :scale moves the caps of \
        $(join(sc, ", ")) with the economy, and the reference caps are tonnes; set \
        ets_segment_index to :fixed for each, as forward_dyn's segments does")
    if capital === :stated
        stated = !dyn.capital_accum
        add(stated, "capital_accum = true accumulates the stock the reference states; set \
            capital_accum = false and kref as forward_dyn does")
        if stated
            K = _fc_kref(mm, dyn, _fc_growth(pre, mm, gdp, T))
            off = _fc_where(R, ri -> any(t -> !isapprox(dyn.kref(R[ri], t), K[ri, t];
                                                         rtol = 1e-12), 2:T))
            add(isempty(off), "kref of $off is not the stock gross investment growing with \
                gdp accumulates; set kref as forward_dyn does")
        end
    else
        add(dyn.capital_accum && dyn.capital_growth === :none, "capital = :accumulated \
            accumulates the stock from investment alone; set capital_accum = true and \
            capital_growth = :none")
    end
    return out
end

"A forward calibration after Pothen and Hübler (2021, Energy Econ. 100, 105352; 2017, HEP 585)."
# sequential_jacobian: :full, one whole-path Jacobian more, measures uncertainty; :blocks adds none
function forward_calibration(mm, dyn; gdp, periods = FORWARD_CALIBRATION_DEFAULTS.periods,
                     shares = FORWARD_CALIBRATION_DEFAULTS.shares,
                     mix = FORWARD_CALIBRATION_DEFAULTS.mix,
                     energy = FORWARD_CALIBRATION_DEFAULTS.energy,
                     energy_deflator = FORWARD_CALIBRATION_DEFAULTS.energy_deflator,
                     segments = FORWARD_CALIBRATION_DEFAULTS.segments,
                     generation_cost = FORWARD_CALIBRATION_DEFAULTS.generation_cost,
                     gdp_concept = FORWARD_CALIBRATION_DEFAULTS.gdp_concept,
                     capital = FORWARD_CALIBRATION_DEFAULTS.capital,
                     closures = FORWARD_CALIBRATION_DEFAULTS.closures,
                     generators = FORWARD_CALIBRATION_DEFAULTS.generators,
                     small_sectors = FORWARD_CALIBRATION_DEFAULTS.small_sectors,
                     max_fall = FORWARD_CALIBRATION_DEFAULTS.max_fall,
                     weights = FORWARD_CALIBRATION_DEFAULTS.weights,
                     prior_sd = FORWARD_CALIBRATION_DEFAULTS.prior_sd,
                     segment_prior_sd = FORWARD_CALIBRATION_DEFAULTS.segment_prior_sd,
                     engine = FORWARD_CALIBRATION_DEFAULTS.engine,
                     carriers = FORWARD_CALIBRATION_DEFAULTS.carriers,
                     kw...)
    d, o, T = mm.d, mm.opts, dyn.n_periods
    S, R = d.sectors, d.regions
    bad = setdiff(keys(kw), fieldnames(BaselineSpec))
    isempty(bad) || refuse(FC_PRE * "unknown keyword $(join(bad, ", ")); give the preset's \
        options or a field of BaselineSpec")
    for f in (:instruments, :targets)
        haskey(kw, f) && refuse(FC_PRE * "$f come from gdp, shares and mix; add more to the \
            returned spec's $f")
    end
    _fc_pick(FC_PRE, "gdp_concept", gdp_concept, FORWARD_CALIBRATION_VALUES.gdp_concept)
    _fc_pick(FC_PRE, "capital", capital, FORWARD_CALIBRATION_VALUES.capital)
    _fc_pick(FC_PRE, "closures", closures, FORWARD_CALIBRATION_VALUES.closures)
    _fc_pick(FC_PRE, "generators", generators, FORWARD_CALIBRATION_VALUES.generators)
    _fc_pick(FC_PRE, "small_sectors", small_sectors, FORWARD_CALIBRATION_VALUES.small_sectors)
    _fc_pick(FC_PRE, "energy_deflator", energy_deflator, keys(READOUT_DEFLATORS))
    _fc_pick(FC_PRE, "carriers", carriers, FORWARD_CALIBRATION_VALUES.carriers)
    max_fall isa Real && 0 <= max_fall < 1 || refuse(FC_PRE * "max_fall = $(repr(max_fall)); \
        give the share a productivity may fall in a period, in [0, 1)")
    periods = something(periods, 2:T)
    periods isa AbstractVector{<:Integer} && !isempty(periods) && allunique(periods) &&
        issorted(periods) && first(periods) >= 2 && last(periods) <= T ||
        refuse(FC_PRE * "periods = $(repr(periods)); give increasing target periods within \
            2:$T, the periods a driver moves in")
    dyn.sector_accounts || refuse(FC_PRE * "the targets read value added at current and base \
        prices, sector-account columns; set sector_accounts = true")
    dyn.report_detail === :extended || refuse(FC_PRE * "the watch reads each region's \
        investment volume, an extended column; set report_detail = :extended")
    dyn.gdp_index === :chained && refuse(FC_PRE * "shares sum the sectors' value added, and \
        chain-linked volumes do not add; set gdp_index = :fixed_base")
    gdp_concept === :income && !(dyn.gdp_side === :income &&
                                 dyn.gdp_deflator === :consumer_price) &&
        refuse(FC_PRE * "gdp_concept = :income reads income-side product over the consumer \
            price; set gdp_side = :income and gdp_deflator = :consumer_price")
    G = _fc_growth(FC_PRE, mm, gdp, T)
    notes, small = String[], String[]
    (c = _fc_coverage(d, o).note) === nothing || push!(notes, c)
    gen = gen_rows(d, o)
    win = (; periods = 2:last(periods), profile = :free, prior = 0.0, prior_sd,
           prior_weights = weights, monotone = max_fall == 0,
           lower = max_fall == 0 ? -Inf : log1p(-max_fall))
    ins, tgs = Instrument[], Target[]
    ca = ca_benchmark(d, o)
    E = energy === nothing ? Pair{Any,Vector{Float64}}[] :
        _fc_rates(FC_PRE, "energy", energy, T)
    pec, rsp = String[], resource_split(d, o)
    for (k, b) in E
        J, ri = _st_sectors(d, k; pre = FC_PRE)
        haskey(G, R[ri]) || refuse(FC_PRE * "energy holds prices in $(R[ri]), whose \
            productivities move only where gdp names the region; add it to gdp")
        any(gen[J]) && refuse(FC_PRE * "energy names a generator; name the primary-energy \
            carriers' sectors")
        for j in J
            S[j] in pec && refuse(FC_PRE * "energy names $(S[j]) twice; name it once")
            res = rsp !== nothing && j in rsp.js
            carriers === :resource && !res && refuse(FC_PRE * "carriers = :resource holds the \
                price of $(S[j]) by its natural resource's endowment, and the build gives it \
                none; give it one by resource_share, or set carriers = :productivity")
            push!(pec, S[j])
            push!(tgs, Target(readout = readout_index(readout_price(S[j];
                                                                    deflator = energy_deflator)),
                              periods = collect(periods), values = cumprod([1.0; 1 .+ b])[periods],
                              label = "price of $(S[j])"))
        end
    end
    # the departures once the energy carriers are read, their note first
    dep = forward_departures(mm, dyn; gdp, capital, carriers, energy)
    if !isempty(dep)
        closures === :strict && refuse(FC_PRE * "closures = :strict, and this build departs from \
            the forward calibration's closure: $(join(dep, "; ")); or set closures = :any")
        pushfirst!(notes, FC_PRE * "closures = :any: the build departs from the forward \
            calibration's closure: $(join(dep, "; "))")
    end
    # sectors a share or mix target reads are seen whatever their size
    seen = [shares === nothing ? Int[] : reduce(vcat, [first(_st_sectors(d, k; pre = FC_PRE))
                                                      for (k, _) in _fc_rates(FC_PRE, "shares",
                                                                              shares, T)];
                                                      init = Int[]);
            mix === nothing ? Int[] : findall(gen_rows(d, o))]
    hard = get(kw, :hard_sd, BaselineSpec(; instruments = Instrument[], targets = Target[]).hard_sd)
    for r in sort!(collect(keys(G)); by = r -> _fc_ix(R, r))
        ri = _fc_ix(R, r)
        J = [S[j] for j in sectors_in(d, ri) if !(generators === :held && gen[j])]
        Jp = intersect(J, pec)
        # under :resource a carrier's productivity is fitted as every other sector's
        carriers === :productivity && (J = setdiff(J, Jp))
        # a sector whose Domar weight is under hard_sd moves the product less than its target's sd
        va = sum(d.l0[k] + d.kd0[k] + d.tax0[k] for k in sectors_in(d, ri))
        low = [S[j] for j in sectors_in(d, ri) if S[j] in J && !(j in seen) && d.x0[j] < hard * va]
        small_sectors === :held && (J = setdiff(J, low))
        append!(small, low)
        isempty(J) || push!(ins, Instrument(; driver = :gross, sector = J,
                                            label = "productivity $r", win...))
        # a carrier's price is held by its productivity, which may fall, or its resource
        isempty(Jp) || push!(ins, Instrument(; driver = carriers === :resource ? :resource :
                                                       :gross, sector = Jp,
                                             label = "carriers' $(carriers) $r",
                                             merge(win, (; prior_weights = :unit,
                                                         monotone = false, lower = -Inf))...))
        base = gdp_concept === :income ? readout(:regional, :gdp; region = r) :
               readout(res -> (g = res.regional[res.regional.region .== r, :];
                               (g.gdp_nominal .- ca[ri]) ./ g.consumer_price),
                       "absorption of $r over its consumer price")
        push!(tgs, Target(readout = readout_index(base), periods = collect(periods),
                          values = G[r][periods], label = "product of $r"))
    end
    isempty(small) || small_sectors === :fitted ||
        push!(notes, FC_PRE * "small_sectors = :held keeps the productivity of \
        $(join(small, ", ")) on its path: its gross output is under hard_sd = $hard of its \
        region's value added; set small_sectors = :fitted to fit it")
    isempty(small) || small_sectors === :held ||
        push!(notes, FC_PRE * "small_sectors = :fitted fits the productivity of \
        $(join(small, ", ")), whose gross output is under hard_sd = $hard of its region's value \
        added: " * "it barely moves its region's product, and its column's noise is judged \
        over its prior's slope too under noise_over = :stacked; " * "under :targets it \
        can read past noise_tol and the fit fall short, which a larger step or noise_tol, or \
        small_sectors = :held, avoids")
    if shares !== nothing
        for (k, b) in _fc_rates(FC_PRE, "shares", shares, T)
            J, ri = _st_sectors(d, k; pre = FC_PRE)
            nm = join(S[J], " + ")
            part = readout(:sectoral, :value_added; sector = S[J])
            whole = readout(:sectoral, :value_added; region = R[ri])
            push!(tgs, Target(readout = readout_index(readout_share(part, whole)),
                              periods = collect(periods), values = cumprod([1.0; b])[periods],
                              label = "share of $nm in $(R[ri])'s value added"))
        end
    end
    # by the build: fitted prices hold as paths in policy runs on the baseline; caps keep clearing
    _fc_segments!(ins, tgs, mm, dyn, segments, periods, segment_prior_sd)
    w = Watch[]
    generation_cost === nothing || mix !== nothing || refuse(FC_PRE * "generation_cost holds \
        the cost of a mix's generation; give mix")
    if mix !== nothing
        mix isa NamedTuple || refuse(FC_PRE * "mix = $(repr(mix)); give the keywords of \
            generation_mix as a NamedTuple, (region = , values = )")
        set = intersect(keys(mix), (:periods, :sd, :profile, :prior_sd))
        isempty(set) || refuse(FC_PRE * "mix sets $(join(set, ", ")), which the preset sets: \
            the targets' periods, exact, free paths and its prior_sd; drop them")
        gm = _fc_mix(mm, mix, periods, prior_sd, generation_cost, T)
        append!(ins, gm.instruments)
        append!(tgs, gm.targets)
        append!(w, gm.watch)
        generation_cost === nothing && push!(notes, FC_PRE * "mix holds the generation's \
            shares and leaves its unit cost free, the reference technology's productivity \
            holding it; give generation_cost to hold the cost")
    end
    rs = sort!(collect(keys(G)); by = r -> _fc_ix(R, r))
    append!(w, [Watch(readout(:regional, :unemployment; region = r)) for r in rs])
    append!(w, [Watch(readout(:regional, :consumer_price; region = r)) for r in rs])
    # the stated stock is the accumulated one only where this reads 1
    append!(w, [Watch(readout(res -> (v = res.regional[res.regional.region .== r,
                                                       :investment_volume];
                                      v ./ v[1] ./ G[r][eachindex(v)]),
                              "investment volume of $r over the product's target index"))
                for r in rs])
    own = (; instruments = ins, targets = tgs, watch = w, engine, metric = :level,
           frame_capital = capital === :stated ? :user : :linked)
    return BaselineSpec(; merge(own, (; (k => v for (k, v) in pairs(kw) if k !== :notes)...))...,
                        notes = [notes; get(kw, :notes, String[])])
end
