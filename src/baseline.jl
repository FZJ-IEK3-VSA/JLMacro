# Baseline calibration, readouts: one number per recorded period, read from a run's frames.

"A series read from a run: one number per recorded period."
struct Readout
    "Name in tables and messages; each constructor gives one by default."
    label::String
    ":column, :function, :sum, :ratio, :share, :index or :price."
    kind::Symbol
    "Run frame read, :agg, :regional, :sectoral or :skill; :none but for :column and :price."
    frame::Symbol
    "Column of the frame read; :none but for :column and :price."
    column::Symbol
    "Key selection by region, sector and skill, as the user gave it."
    select::NamedTuple
    "Readouts a :sum, :ratio, :share or :index combines; empty otherwise."
    parts::Vector{Readout}
    "User function res -> vector, one number per recorded period, of kind :function."
    f::Union{Nothing,Function}
    "Index period of kind :index; 0 otherwise."
    base::Int
    "Regional deflator of kind :price, a key of READOUT_DEFLATORS; :none, numeraire units."
    deflator::Symbol
    "What a :function reads, in words, given the build: mm -> text; nothing for none."
    note::Union{Nothing,Function}
end

_readout(label, kind; frame = :none, column = :none, select = (;), parts = Readout[],
         f = nothing, base = 0, deflator = :none, note = nothing) =
    Readout(String(label), kind, frame, column, select, parts, f, base, deflator, note)

const READOUT_FRAMES = (:agg, :regional, :sectoral, :skill)
# the columns a sum over several keys may add
const READOUT_ADDITIVE = (
    regional = (:gdp, :income, :consumption, :savings, :employment, :heads, :hours, :government,
                :investment, :inventories, :exports, :imports, :co2, :ev, :debt, :nfa,
                :tax_revenue, :deficit, :net_product, :gni, :co2_footprint, :household_energy,
                :gdp_nominal, :gdp_nominal_expenditure, :supernumerary_income, :household_co2,
                :government_co2, :capital_income_inflow_nominal, REGIONAL_ACCOUNTS...,
                GAS_COLUMNS...),
    # foreign_savings stays out: its levers net to zero at prices, so its sum reads CPI gaps
    sectoral = (:co2, :gross_output, :gross_output_nominal, :value_added, :value_added_nominal,
                :energy, :energy_nominal, LES_SECTOR_COLUMNS..., GAS_COLUMNS...),
    skill = (:employment, :heads, :hours))
# the chain-linked volumes under gdp_index = :chained, and the nominal column each has
const READOUT_CHAINED = Dict((:regional, :gdp) => :gdp_nominal,
                            (:regional, :net_product) => nothing, (:regional, :gni) => nothing,
                            (:sectoral, :value_added) => :value_added_nominal,
                            (:sectoral, :gross_output) => :gross_output_nominal)
const READOUT_FISCAL = (:fiscal_rate, :fiscal_lump_sum, :fiscal_scale)
# what each aggregate volume column holds
const READOUT_AGG_VOLUMES = Dict(
    :consumption => "the system's household spending, each region's current one over its \
        consumer price",
    :government => "the system's public spending at base prices, less releases",
    :investment => "the system's investment at base prices, less releases",
    :inventories => "the system's inventory change at base prices, less releases",
    :exports => "the regions' exports at base prices, their trade with each other included",
    :imports => "the regions' imports at base prices, their trade with each other included")
# what each aggregate account column holds: the regions' sums, trade across the outer border
const READOUT_AGG_NOTES = Dict(
    :consumption_nominal => "the system's household spending (purchasers' prices)",
    :government_nominal => "the system's public spending (purchasers' prices), less releases",
    :investment_nominal => "the system's investment (purchasers' prices), less releases",
    :inventories_nominal => "the system's inventory change (purchasers' prices), less releases",
    :exports_nominal => "exports across the system's outer border, its regions' trade netted",
    :imports_nominal => "imports across the system's outer border, its regions' trade netted")
# what each regional account column holds, at current prices
const READOUT_ACCOUNT_NOTES = Dict(
    :compensation_nominal => "compensation of employees: the wage bill with payroll tax",
    :capital_income_nominal => "capital income with capital tax, before depreciation",
    :capital_income_inflow_nominal => "the rental the owner's stock earns in other regions \
        less what the region's sectors pay for other regions' stock; the income side's gdp less \
        it is the production side's",
    :consumption_nominal => "household spending (purchasers' prices)",
    :government_nominal => "government spending (purchasers' prices), less its releases",
    :investment_nominal => "investment (purchasers' prices), less its releases",
    :inventories_nominal => "inventory change (purchasers' prices), less its releases",
    :exports_nominal => "exports to the other regions and the rest of the world",
    :imports_nominal => "imports from the other regions and the rest of the world")
# each deflator of readout_price is the regional column of its name
const READOUT_DEFLATORS = Dict(:none => nothing, :consumer_price => "consumer price",
                               :cpi => "CPI", :output_price => "output price",
                               :wage => "wage index")
const READOUT_GDP_DEFLATORS = Dict(:consumer_price => "the consumer price",
                                   :cpi_index => "the CPI", :output_price => "the output price")

"Text of one key selection; `pool` names the whole set."
_readout_text(v, pool) = v === :all ? "all $pool" : v isa AbstractString ? String(v) :
                         v isa AbstractVector ? join(string.(v), " + ") : string(v)

"The default label of a frame column."
function _column_label(frame, column, sel)
    rg = _readout_text(get(sel, :region, nothing), "regions")
    frame === :agg && return "$column, world"
    frame === :regional && return "$column, $rg"
    frame === :sectoral && haskey(sel, :sector) &&
        return "$column, $(_readout_text(sel.sector, "sectors"))"
    frame === :sectoral && return "$column, sectors of $rg"
    frame === :skill && return "$column, $rg, skill $(_readout_text(get(sel, :skill, nothing),
                                                                   "skills"))"
    return "$frame $column"
end

"Column `column` of `frame`, summed over the keys selected."
function readout(frame::Symbol, column::Symbol; region = READOUT_DEFAULTS.region,
                 sector = READOUT_DEFAULTS.sector,
                 skill = READOUT_DEFAULTS.skill, label = READOUT_DEFAULTS.label)
    sel = (; (k => v for (k, v) in pairs((; region, sector, skill)) if v !== nothing)...)
    return _readout(something(label, _column_label(frame, column, sel)), :column; frame,
                    column, select = sel)
end

"A user function `res -> Vector`, one number per recorded period."
readout(f::Function, label::AbstractString) = _readout(label, :function; f)

_paren(p) = p.kind in (:sum, :ratio) ? "($(p.label))" : p.label

"The sum of readouts, period by period."
readout_sum(parts::Readout...; label = READOUT_DEFAULTS.label) =
    _readout(something(label, join(_paren.(parts), " + ")), :sum; parts = collect(parts))

"Readout `num` over readout `den`, period by period."
readout_ratio(num::Readout, den::Readout; label = READOUT_DEFAULTS.label) =
    _readout(something(label, "$(_paren(num)) / $(_paren(den))"), :ratio; parts = [num, den])

"Readout `a` over its value in period `base`."
readout_index(a::Readout; base = READOUT_DEFAULTS.base, label = READOUT_DEFAULTS.label) =
    _readout(something(label, "$(_paren(a)), index on period $base"), :index; parts = [a],
             base = Int(base))

"A part over its whole, two selections of one frame column, so in one valuation."
function readout_share(part::Readout, whole::Readout; label = READOUT_DEFAULTS.label)
    c = string(whole.column)
    val = endswith(c, "_nominal") ? " at current prices" :
          whole.column in (:gross_output, :value_added, :energy, :household_energy) ?
          " at base prices" : ""
    return _readout(something(label, "share of $(part.label) in $(whole.label)$val"), :share;
                    parts = [part, whole])
end

"A sector's producer price, over a deflator of its own region or in numeraire units."
function readout_price(sector::AbstractString; deflator = READOUT_DEFAULTS.deflator,
                       label = READOUT_DEFAULTS.label)
    w = get(READOUT_DEFLATORS, deflator, string(deflator))
    dflt = w === nothing ? "price of $sector in numeraire units" :
           "price of $sector over its region's $w"
    return _readout(something(label, dflt), :price; frame = :sectoral, column = :price,
                    select = (sector = String(sector),), deflator)
end

"Goods' share of a region's household purchases, at base or current prices; see `basis`."
function readout_household_share(region::AbstractString, goods; prices = READOUT_DEFAULTS.prices,
                                 valuation = READOUT_DEFAULTS.valuation,
                                 basis = READOUT_DEFAULTS.basis,
                                 label = READOUT_DEFAULTS.label)
    pre = "readout_household_share: "
    # basis :origins or :les_goods; valuation :basic, :purchasers, or nothing for the frame's
    prices in READOUT_VALUES.prices || refuse(pre * "prices = $(repr(prices)); give :base or \
        :current")
    _share_valuation(pre, prices, valuation)
    basis in READOUT_VALUES.basis || refuse(pre * "basis = $(repr(basis)); give :origins or \
        :les_goods")
    gs = goods isa AbstractString ? [String(goods)] : String.(collect(goods))
    what = basis === :les_goods ? "LES goods" : "purchases"
    lab = something(label, "household share of $(join(gs, ", ")) in $region's $what, at \
        $(_share_prices(prices, valuation)) prices")
    note(mm) = (basis === :les_goods ? "the LES goods the household buys, each as its own good" :
                "what the household buys from each origin, through composites by their split") *
               ", " * _share_note(prices, something(valuation, mm.opts.les ? :purchasers :
                                                                :basic))
    return _readout(lab, :function; note,
                    f = res -> _household_share(res, String(region), gs, prices, valuation,
                                                basis, lab))
end

"Refuse a valuation the share readouts do not take, or one that base prices leave unread."
function _share_valuation(pre, prices, valuation)
    valuation === nothing || valuation in READOUT_VALUES.valuation || refuse(pre * "valuation = \
        $(repr(valuation)); give :basic or :purchasers")
    valuation === nothing || prices === :current || refuse(pre * "valuation = \
        $(repr(valuation)) values purchases at current prices, and prices = :base reads them \
        at base prices; set prices = :current, or drop valuation")
    return
end

"The prices of a share readout's label: base, current, or current at a stated valuation."
_share_prices(prices, valuation) = valuation === nothing ? "$prices" :
    "current $(valuation === :basic ? "basic" : "purchasers'")"

"A share readout's valuation in words."
_share_note(prices, valuation) = prices === :base ? "at base prices" :
    valuation === :basic ? "at current basic prices, before duty and the taxes on final use" :
    "at current purchasers' prices, duty and the taxes on final use included"

"Goods' share of a final user's purchases (`:investment`, `:government`; region \"\" the nation)."
function readout_final_share(user::Symbol, region::AbstractString, goods;
                             prices = READOUT_DEFAULTS.prices,
                             valuation = READOUT_DEFAULTS.valuation,
                             label = READOUT_DEFAULTS.label)
    pre = "readout_final_share: "
    user in (:investment, :government) || refuse(pre * "user = $(repr(user)); give \
        :investment or :government")
    prices in READOUT_VALUES.prices || refuse(pre * "prices = $(repr(prices)); give :base or \
        :current")
    _share_valuation(pre, prices, valuation)
    gs = goods isa AbstractString ? [String(goods)] : String.(collect(goods))
    who = isempty(region) ? "the national $user" : "$region's $user"
    lab = something(label, "share of $(join(gs, ", ")) in $who, at \
        $(_share_prices(prices, valuation)) prices")
    note(mm) = "what the $user buys from each origin, through composites by their split, " *
               _share_note(prices, something(valuation, :basic))
    return _readout(lab, :function; note,
                    f = res -> _final_share(res, user, String(region), gs, prices, valuation,
                                            lab))
end

"Per recorded period, the goods' share of a final user's purchases in run `res`."
function _final_share(res, user, region, gs, prices, valuation, lab)
    pre = "readout \"$lab\": "
    haskey(res, :final) || refuse(pre * "the run records no final frame; set report_detail = \
        :extended on a build with demand_shifters")
    # the shares are of the system's goods; a purchase from outside it is no good of the table
    h = res.final[(res.final.user .== user) .& (res.final.region .== region) .&
                  (res.final.sector .!= OUTSIDE_GOOD), :]
    # a row of a release alone holds no purchase
    miss = setdiff(gs, h.sector[(h.purchase .> 0) .| (h.release .== 0)])
    isempty(miss) || refuse(pre * "the run records no purchase of $(join(miss, ", ")) by this \
        user, which buys none of it, on its own or through a composite; name goods it buys")
    v = prices === :base ? h.purchase :
        h.purchase .* (valuation === :purchasers ? h.purchaser_price : h.price)
    on = in(gs).(h.sector)
    return [sum(v[on .& (h.period .== t)]) / sum(v[h.period .== t]) for t in res.agg.period]
end

"Per recorded period, the goods' share of the region's household purchases in run `res`."
function _household_share(res, region, gs, prices, valuation, basis, lab)
    pre = "readout \"$lab\": "
    haskey(res, :household) || refuse(pre * "the run records no household frame; set \
        report_detail = :extended on a build with les or demand_shifters")
    h = res.household[(res.household.region .== region) .&
                      (res.household.sector .!= OUTSIDE_GOOD), :]
    miss = setdiff(gs, h.sector)
    isempty(miss) || refuse(pre * "the household of $region buys none of $(join(miss, ", ")); \
        name goods it buys")
    # the frame's price is basic, or the LES goods' own, which carry their taxes
    les = metadata(res.household, "price", :basic) === :purchasers
    val = something(valuation, les ? :purchasers : :basic)
    basis === :les_goods && !les && refuse(pre * "basis = :les_goods reads the LES goods, which \
        les = false does not build; read basis = :origins, or build with ModelOptions(les = \
        true)")
    q = basis === :les_goods ? h.consumption : h.content
    p = basis === :les_goods ? (val === :basic ? h.basic_price : h.purchaser_price) :
        val === :basic ? h.content_basic_price : h.content_purchaser_price
    v = prices === :base ? q : q .* p
    on = in(gs).(h.sector)
    return [sum(v[on .& (h.period .== t)]) / sum(v[h.period .== t]) for t in res.agg.period]
end

"Readable columns of each frame, with the extended and sector-account columns as asked."
function _readout_columns(ext, sacc; les = false, ef = false, gas = false)
    # regional agents add net lending, current-account stocks the equity flow, LES its goods
    fs = [_dyn_frames((; debt = nothing, nfa = nothing, bal = false, inc_t = false,
                       fis_pay = false, fis_kap = false, fis_par = false, fis_itr = false, ext,
                       sacc, dyn = DynOptions(n_periods = 1, nfa_basis = nb,
                                              gas_accounts = gas),
                       mm = (opts = ModelOptions(; public_agents = pa, les,
                                                 emission_factors = ef), d = nothing,
                             dsh = nothing)))
          for pa in (:national, :regional) for nb in (:trade, :current_account)]
    function num(f)
        out = Symbol[]
        for x in fs
            df = getproperty(x, f)
            for c in names(df)
                eltype(df[!, c]) === Float64 && push!(out, Symbol(c))
            end
        end
        return unique(out)
    end
    return Dict(:agg => num(:agg), :regional => [num(:reg); READOUT_FISCAL...],
                :sectoral => num(:sect), :skill => num(:skill))
end

"Names selected by `v` among `pool`; refused unless a name, a vector of names or :all."
function _readout_names(ro, key, v, pool, field)
    v === :all && return pool
    ok = v isa AbstractString || v isa AbstractVector && all(x -> x isa AbstractString, v)
    ok || refuse("readout \"$(ro.label)\": $key = $(repr(v)); give a name, a vector of names \
        or :all")
    ns = v isa AbstractString ? [String(v)] : String.(v)
    isempty(ns) && refuse("readout \"$(ro.label)\": $key names nothing; give at least one")
    dup = unique(filter(x -> count(==(x), ns) > 1, ns))
    isempty(dup) || refuse("readout \"$(ro.label)\": $key names $(join(dup, ", ")) more than \
        once, which would count it twice; name each once")
    bad = setdiff(ns, pool)
    pick = length(pool) <= 8 ? "pick from $(join(pool, ", "))" : "name it as in mm.d.$field"
    isempty(bad) || refuse("readout \"$(ro.label)\": $key $(join(bad, ", ")) is not in this \
        dataset; $pick")
    return ns
end

"The keys a column readout sums: region, sector, or region and skill tuples; refused if ill-formed."
function _readout_keys(ro, d)
    (; frame, select) = ro
    has = Tuple(k for k in (:region, :sector, :skill) if haskey(select, k))
    want = frame === :agg ? () : frame === :regional ? (:region,) :
           frame === :skill ? (:region, :skill) : length(has) == 1 && has[1] === :region ?
           (:region,) : (:sector,)
    if has != want
        need = frame === :agg ? "no key" : frame === :regional ? "region" :
               frame === :skill ? "region and skill" : "either sector or region"
        refuse("readout \"$(ro.label)\": the $frame frame takes $need, and this readout \
            gives $(isempty(has) ? "none" : join(has, " and "))")
    end
    frame === :agg && return [()]
    regs(v) = _readout_names(ro, :region, v, d.regions, "regions")
    frame === :regional && return [(r,) for r in regs(select.region)]
    frame === :skill &&
        return [(r, k) for r in regs(select.region)
                for k in _readout_names(ro, :skill, select.skill, d.skills, "skills")]
    haskey(select, :sector) &&
        return [(s,) for s in _readout_names(ro, :sector, select.sector, d.sectors, "sectors")]
    return [(d.sectors[j],) for r in regs(select.region)
            for j in sectors_in(d, findfirst(==(r), d.regions))]
end

"Refuse a frame column that the options, the build or the dataset cannot read as asked."
function _check_column(ro, mm, dyn)
    (; frame, column, label) = ro
    pre = "readout \"$label\": "
    frame === :status && refuse(pre * "the status frame holds solver diagnostics, not a \
        series; read agg, regional, sectoral or skill")
    frame in READOUT_FRAMES || refuse(pre * "unknown frame $frame; read agg, regional, \
        sectoral or skill")
    keys = _readout_keys(ro, mm.d)
    frame === :skill && !mm.opts.skills && refuse(pre * "the skill frame is empty on a build \
        without skill tiers; build with ModelOptions(skills = true)")
    base = _readout_columns(false, false)[frame]
    sacc = setdiff(_readout_columns(false, true)[frame], base)
    ext = setdiff(_readout_columns(true, false)[frame], base)
    les = setdiff(_readout_columns(true, false; les = true)[frame], base, ext)
    efc = setdiff(_readout_columns(false, false; ef = true)[frame], base)
    gasc = setdiff(_readout_columns(false, false; gas = true)[frame], base, efc)
    column in efc && !mm.opts.emission_factors && !dyn.gas_accounts && refuse(pre * "$frame \
        $column is recorded on a build with emission factors or a run with gas accounts; build \
        with ModelOptions(emission_factors = true), or set gas_accounts = true")
    column in gasc && !dyn.gas_accounts && refuse(pre * "$frame $column is a gas-account \
        column; set gas_accounts = true")
    column in gasc && !(column in _gas_names(mm.d)) && refuse(pre * "this dataset carries no \
        $column emissions, so the gas accounts record no $column column; read ghg or a gas it \
        carries: $(join(_gas_names(mm.d)[1:(end - 1)], ", "))")
    (mm.opts.emission_factors || dyn.gas_accounts) && append!(base, efc)
    dyn.gas_accounts && append!(base, gasc)
    pub = mm.opts.public_agents === :regional
    column in les && !mm.opts.les && refuse(pre * "$frame $column is the LES household's; build \
        with ModelOptions(les = true)")
    mm.opts.les && append!(ext, les)
    reg = column === :gdp_nominal_expenditure || column in REGIONAL_ACCOUNTS
    if frame === :regional && reg || frame === :agg && column in AGG_ACCOUNTS
        np = frame === :regional &&
             (column === :gdp_nominal_expenditure || column in REGIONAL_ACCOUNTS_PUBLIC)
        need = [w for (w, on) in (("set sector_accounts = true", dyn.sector_accounts),
                                  ("set report_detail = :extended",
                                   dyn.report_detail === :extended),
                                  ("build with ModelOptions(public_agents = :regional)",
                                   pub || !np))
                if !on]
        what = frame === :agg ? "the system's product or spending" :
               column === :gdp_nominal_expenditure ? "the spending side" :
               "a part of the income or spending side"
        isempty(need) || refuse(pre * "$frame $column is $what at current prices, recorded \
            with the sector accounts at the extended detail$(np ? " under regional public \
            agents" : ""); $(join(need, ", and "))")
    else
        column in sacc && !dyn.sector_accounts && refuse(pre * "$frame $column is a \
            sector-account column; set sector_accounts = true")
        column in ext && dyn.report_detail !== :extended && refuse(pre * "$frame $column is an \
            extended column; set report_detail = :extended")
        column in base || column in sacc || column in ext || refuse(pre * "the $frame frame has \
            no column $column; its columns are $(join([base; ext; sacc], ", "))")
    end
    if frame === :regional && column in READOUT_FISCAL
        # the instrument's column is named by its unit, as the frames name it
        o = mm.opts
        fc = o.fiscal !== :balanced ? nothing :
             o.fiscal_instrument in (:income_tax, :payroll, :capital) ? :fiscal_rate :
             o.fiscal_instrument === :lump_sum ? :fiscal_lump_sum : :fiscal_scale
        fc === nothing && refuse(pre * "regional $column is the balanced budget's instrument, \
            and fiscal = $(repr(o.fiscal)) records none; build with ModelOptions(fiscal = \
            :balanced)")
        fc === column || refuse(pre * "regional $column is not recorded under fiscal_instrument \
            = $(repr(o.fiscal_instrument)), whose column is $fc; read $fc")
    end
    frame === :regional && column === :net_lending && !pub && refuse(pre * "regional \
        net_lending is each regional agent's lending row; build with ModelOptions(public_agents \
        = :regional)")
    frame === :regional && column === :equity_flow && dyn.nfa_basis !== :current_account &&
        refuse(pre * "regional equity_flow is recorded where the foreign stock follows the \
            current account; set nfa_basis = :current_account")
    # the accounts at current prices are levels under :legacy, which rescales volumes only
    frame === :agg && dyn.agg_units !== :level &&
        !(dyn.agg_units === :legacy && column in AGG_ACCOUNTS) && refuse(pre * "under \
        agg_units = $(repr(dyn.agg_units)) the agg frame divides columns by their own bases, so \
        they are not levels; set agg_units = :level")
    frame === :regional && !pub && column in (:government, :investment, :inventories) &&
        refuse(pre * "regional $column is zero in every row under public_agents = :national, \
            whose one national agent the agg frame reports; read agg $column, or set \
            public_agents = :regional")
    length(keys) > 1 || return nothing
    kn = frame === :sectoral ? "sectors" : frame === :skill ? "region and skill cells" : "regions"
    frame === :regional && !pub && column in (:debt, :tax_revenue, :deficit) &&
        refuse(pre * "regional $column under public_agents = :national repeats the national \
            value in each region's row, so a sum over regions counts it once per region; read \
            one region, or set public_agents = :regional")
    if !(column in get(READOUT_ADDITIVE, frame, ()))
        fix = frame === :sectoral && column === :output ?
            "read gross_output$(dyn.sector_accounts ? "" : " under sector_accounts = true")" :
            "select one key"
        refuse(pre * "$frame $column is not additive, so it is read for one key and not \
            summed over $(length(keys)) $kn; $fix")
    end
    if dyn.gdp_index === :chained && haskey(READOUT_CHAINED, (frame, column))
        nom = READOUT_CHAINED[(frame, column)]
        alt = nom === nothing ? "" : nom in sacc && !dyn.sector_accounts ?
            ", or read $nom under sector_accounts = true" : ", or read $nom"
        refuse(pre * "$frame $column under gdp_index = :chained is a chain-linked volume, \
            and chained volumes do not add over $kn; set gdp_index = :fixed_base$alt")
    end
    return nothing
end

"Refuse a share whose part and whole are not one additive column, the part inside the whole."
function _check_share(ro, mm, dyn)
    part, whole = ro.parts
    pre = "readout \"$(ro.label)\": "
    other = "; use readout_ratio for another quotient"
    part.kind === :column && whole.kind === :column ||
        refuse(pre * "readout_share takes two frame-column readouts$other")
    (part.frame, part.column) == (whole.frame, whole.column) ||
        refuse(pre * "readout_share takes the part and the whole from one frame column, so \
            in one valuation, and these read $(part.frame) $(part.column) and $(whole.frame) \
            $(whole.column)$other")
    whole.column in get(READOUT_ADDITIVE, whole.frame, ()) ||
        refuse(pre * "readout_share reads a part of an additive column, and $(whole.frame) \
            $(whole.column) is not one$other")
    check_readout(part, mm, dyn)
    check_readout(whole, mm, dyn)
    out = setdiff(_readout_keys(part, mm.d), _readout_keys(whole, mm.d))
    isempty(out) || refuse(pre * "the part selects $(join(join.(out, " "), ", ")), outside \
        the whole$other")
    return nothing
end

"Refuse, before any run, a readout that the options, the build or the dataset cannot read."
function check_readout(ro::Readout, mm, dyn)
    k, pre = ro.kind, "readout \"$(ro.label)\": "
    if k === :column
        _check_column(ro, mm, dyn)
    elseif k === :price
        haskey(READOUT_DEFLATORS, ro.deflator) || refuse(pre * "unknown readout_price deflator \
            $(ro.deflator); pick from $(join(sort!(collect(keys(READOUT_DEFLATORS))), ", "))")
        _readout_names(ro, :sector, ro.select.sector, mm.d.sectors, "sectors")
    elseif k === :share
        _check_share(ro, mm, dyn)
    elseif k in (:sum, :ratio, :index)
        isempty(ro.parts) && refuse(pre * "readout_sum needs at least one readout")
        foreach(p -> check_readout(p, mm, dyn), ro.parts)
        k === :index && ro.base < 1 && refuse(pre * "readout_index base $(ro.base) lies \
            before the first period; give base = 1 or later")
        k === :index && ro.base > dyn.n_periods && refuse(pre * "readout_index base \
            $(ro.base) lies beyond the run's last period, n_periods = $(dyn.n_periods); give \
            base = $(dyn.n_periods) or earlier")
    end
    return nothing
end

"The series of `ro` in run `res`, one entry per recorded period, checked first."
function readout_values(ro::Readout, res, mm, dyn)
    check_readout(ro, mm, dyn)
    return _readout_read(ro, res, mm.d)
end

"The leading periods every series records."
_aligned(vs) = (n = minimum(length, vs); [v[1:n] for v in vs])

"The series of a checked readout."
function _readout_read(ro, res, d)
    k = ro.kind
    k === :column && return _read_column(ro, res, d)
    k === :function && return _read_function(ro, res)
    if k === :price
        p = _read_column(readout(:sectoral, :price; sector = ro.select.sector), res, d)
        ro.deflator === :none && return p
        r = d.regions[d.region_of[findfirst(==(ro.select.sector), d.sectors)]]
        q = _read_column(readout(:regional, ro.deflator; region = r), res, d)
        return (./)(_aligned((p, q))...)
    end
    vs = _aligned([_readout_read(p, res, d) for p in ro.parts])
    k === :sum && return length(vs) == 1 ? vs[1] : sum(vs)
    k === :index && return ro.base <= length(vs[1]) ? vs[1] ./ vs[1][ro.base] :
                           fill(NaN, length(vs[1]))
    return vs[1] ./ vs[2]
end

"A frame column summed over the selected keys, period by period."
function _read_column(ro, res, d)
    df = getproperty(res, ro.frame)
    c = String(ro.column)
    c in names(df) || refuse("readout \"$(ro.label)\": the $(ro.frame) frame of this run has \
        no column $c; its columns are $(join(names(df), ", "))")
    ro.frame === :agg && return Float64.(df[!, c])
    ps = unique(df.period)
    at = Dict(p => i for (i, p) in enumerate(ps))
    sel = Set(_readout_keys(ro, d))
    kc = ro.frame === :skill ? (df.region, df.skill) :
         ro.frame === :sectoral ? (df.sector,) : (df.region,)
    out, x = zeros(length(ps)), df[!, c]
    for i in 1:nrow(df)
        map(col -> col[i], kc) in sel && (out[at[df.period[i]]] += x[i])
    end
    return out
end

"A user function's series, refused unless one real number per recorded period."
function _read_function(ro, res)
    v, n = ro.f(res), nrow(res.agg)
    pre = "readout \"$(ro.label)\": its function returns "
    v isa AbstractVector || refuse(pre * "a $(typeof(v)); return a vector with one number per \
        recorded period")
    length(v) == n || refuse(pre * "$(length(v)) numbers for the run's $n recorded periods; \
        return one per recorded period")
    all(x -> x isa Real, v) || refuse(pre * "an entry that is not a real number; return one \
        real number per recorded period")
    return Float64.(v)
end

"The concept of `ro` in words, for a report of what a target means; checked first."
function readout_note(ro::Readout, mm, dyn)
    check_readout(ro, mm, dyn)
    return "$(ro.label): $(_readout_concept(ro, mm, dyn))"
end

"The GDP valuation in words."
_readout_valuation(dyn) = dyn.gdp_valuation === :market ? "market prices" : "factor cost"

"The regional GDP's side, valuation, and index or deflator."
function _readout_gdp_side(dyn)
    v = _readout_valuation(dyn)
    df = READOUT_GDP_DEFLATORS[dyn.gdp_deflator]
    ix = dyn.gdp_index === :chained ? "chain-linked volume" : "fixed-base volume at base prices"
    dyn.gdp_side === :production && return "production side ($v), $ix"
    dyn.gdp_side === :income && return "income side ($v), deflated by $df"
    dyn.gdp_valuation === :market &&
        return "expenditure side (market prices), consumption deflated by the consumer price"
    return "expenditure side (factor cost), consumption deflated by the consumer price and the \
        taxes it nets out by $df"
end

"Whether the aggregate volumes sum to the aggregate gdp, and why not where they do not."
function _agg_parts_note(dyn)
    b = _agg_basis(dyn)
    (b === :expenditure_market || b === :regional && dyn.gdp_side === :expenditure) &&
        return "consumption, government, investment, inventories and exports less imports \
            sum to gdp"
    on = b === :world_chain ? "chain-links the world's production-side flows" :
         "sums the regions' $(dyn.gdp_side)-side product"
    return "the parts do not sum to gdp, which $on, while they deflate consumption by the \
        consumer price; agg_gdp_basis = :expenditure_market sums them"
end

"The concept of a frame column."
function _column_concept(ro, dyn)
    (; frame, column) = ro
    bv = dyn.gdp_valuation === :market ? "basic prices" : "factor cost"
    ix = dyn.gdp_index === :chained ? "chain-linked volume" : "fixed-base volume at base prices"
    eg = dyn.energy_goods === nothing
    goods = eg ? "the dataset's energy goods" : "the energy_goods"
    vol = eg ? "at base prices" : "at their energy_goods weights per base money unit"
    if column === :gdp && frame === :agg
        b = _agg_basis(dyn)
        b === :regional && return "world GDP, the regions' sum: $(_readout_gdp_side(dyn))"
        b === :world_chain && return "world GDP, production side \
            ($(_readout_valuation(dyn))), chain-linked on the world's flows"
        return "world GDP, expenditure side (market prices), consumption deflated by each \
            region's consumer price"
    end
    frame === :regional && column === :gdp && return "GDP, $(_readout_gdp_side(dyn))"
    frame === :regional && column === :gdp_nominal &&
        return "production-side GDP ($(_readout_valuation(dyn))), at current prices"
    frame === :regional && column === :gdp_nominal_expenditure &&
        return "expenditure-side GDP ($(_readout_valuation(dyn))), at current prices"
    frame === :regional && column === :household_energy &&
        return "household purchases of $goods, $vol"
    frame === :regional && haskey(READOUT_ACCOUNT_NOTES, column) &&
        return READOUT_ACCOUNT_NOTES[column] * ", at current prices"
    frame === :agg && column in (:gdp_nominal, :gdp_nominal_expenditure) &&
        return "the system's $(column === :gdp_nominal ? "production" : "expenditure")-side \
            GDP ($(_readout_valuation(dyn))), the regions' sum, at current prices"
    frame === :agg && haskey(READOUT_AGG_NOTES, column) &&
        return READOUT_AGG_NOTES[column] * ", at current prices"
    frame === :agg && haskey(READOUT_AGG_VOLUMES, column) &&
        return READOUT_AGG_VOLUMES[column] * "; " * _agg_parts_note(dyn)
    frame === :regional && column === :supernumerary_income &&
        return "household spending over its committed spending (LES), at current prices"
    frame === :sectoral || return "the $frame frame's $column column"
    column === :value_added && return "value added ($bv), $ix"
    column === :gross_output && return "gross output (basic prices), $ix"
    column === :value_added_nominal && return "value added ($bv), at current prices"
    column === :gross_output_nominal && return "gross output (basic prices), at current prices"
    column === :energy && return "intermediate purchases of $goods, $vol"
    column === :energy_nominal &&
        return "intermediate purchases of $goods$(eg ? "" : ", unweighted"), at current prices"
    column === :price && return "producer price, in numeraire units"
    hh = "household purchases from the sector, every buying region's, through composites by \
        their split"
    les = "the household's LES good of the sector, every buying region's"
    column === :household_consumption && return "$hh, at base prices"
    column === :household_spending && return "$hh, at current purchasers' prices"
    column === :household_committed_spending &&
        return "the committed part of $les (LES), at current prices"
    column === :household_les_consumption && return "$les, at base prices"
    column === :household_les_spending && return "$les, at current prices"
    return "the $frame frame's $column column"
end

"The concept of a readout, its parts' concepts combined."
function _readout_concept(ro, mm, dyn)
    k = ro.kind
    part(p) = "$(p.label) [$(_readout_concept(p, mm, dyn))]"
    k === :column && return _column_concept(ro, dyn)
    k === :function && return ro.note === nothing ? "a user function of the run's frames" :
                              ro.note(mm)
    if k === :price
        ro.deflator === :none && return "producer price, in numeraire units"
        r = mm.d.regions[mm.d.region_of[findfirst(==(ro.select.sector), mm.d.sectors)]]
        return "producer price over the $(READOUT_DEFLATORS[ro.deflator]) of $r"
    end
    k === :sum && return "sum of " * join(part.(ro.parts), "; ")
    k === :ratio && return "$(part(ro.parts[1])) over $(part(ro.parts[2]))"
    k === :share && return "share of a part in its whole, both " *
                           _readout_concept(ro.parts[2], mm, dyn)
    return "$(part(ro.parts[1])) over its period $(ro.base) value"
end
