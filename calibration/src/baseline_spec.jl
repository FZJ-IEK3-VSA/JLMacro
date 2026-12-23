# Baseline calibration, specification: instruments, targets, their checks and the driver paths.

using LinearAlgebra

"A driver path the calibration moves: log growth per period on keys, over a window."
Base.@kwdef struct Instrument
    "Driver it moves, a key of BASELINE_DRIVERS such as :phil, :lref, :taste or :carbon."
    driver::Symbol
    "Regions it selects: a name, a vector of names or :all; nothing where unused."
    region = nothing
    "Sectors it selects: a name, a vector of names or :all; nothing selects by region."
    sector = nothing
    "Skill tiers of a per-skill driver: a name, a vector of names or :all."
    skill = nothing
    "Input goods of a cell, household, use or final-mix driver: names or :all."
    input = nothing
    "Gases of emission_factor_gas, among EMISSION_GASES: names or :all."
    gas = nothing
    ":each gives each key its own path, :common one for all, :mean_zero a mean held at 0."
    across::Symbol = :each
    "Growth over the window: :trend one rate, :piecewise one per segment, :free one a period."
    profile::Symbol = :trend
    "Periods opening a new segment under profile = :piecewise, increasing, inside the window."
    breaks::Vector{Int} = Int[]
    "Window, a unit range from period 2; nothing gives 2:n_periods."
    periods = nothing
    "Prior mean growth per period: a number, one per key or group, or a Dict by name."
    prior = 0.0
    "Prior sd of the growth per period, positive: a number, one per key or group, or by name."
    prior_sd = 1.0
    "Divides each key's prior sd by its relative weight's root: :unit, :value, :value_added."
    prior_weights = :unit
    "Weights of the zero mean of across = :mean_zero: :unit, :value, :value_added, a vector."
    weights = :unit
    "Groups of keys, each on one path: a vector of keys or key vectors; nothing: each alone."
    groups = nothing
    "Lowest growth per period, per key or group; a CO2 price's increments default to 0."
    lower = -Inf
    "Highest growth per period, per key or group; Inf for none."
    upper = Inf
    "Holds every driver path it touches from falling, the user's own included; factors only."
    monotone::Bool = false
    "Name in tables and messages; nothing gives the driver and its position."
    label = nothing
    "Keys a broad selection reaches but cannot move: :drop drops them, :refuse refuses."
    inert::Symbol = :drop
    "Unit: benchmark :value_added, :gdp; nominal GDP last period's :gdp_lagged, own :gdp_period."
    unit = nothing
end

"A readout the calibration matches at given periods."
Base.@kwdef struct Target
    "The readout matched."
    readout::Readout
    "Periods matched, unique and increasing, from 2 to n_periods."
    periods
    "Target value per period: one number for all, or one per period."
    values
    "Sd per period, one number or one per period; 0 makes an exact target, at hard_sd."
    sd = 0.0
    ":absolute gives sd in the readout's units; :relative as a share of the value."
    sd_kind::Symbol = :absolute
    "Name in tables and messages; nothing takes the readout's label."
    label = nothing
    "Run options its values assume, field = value (a tuple: any of them); period_one = :base_table."
    assumes::NamedTuple = (;)
end

"A result the fit reports beside its targets: a readout at given periods, from 2 to the last."
struct Watch
    "The readout reported."
    readout::Readout
    "Periods reported, unique and increasing from 2; nothing gives 2:n_periods."
    periods
    "Name in the fit's tables; nothing takes the readout's label."
    label
end

Watch(readout::Readout; periods = nothing, label = nothing) = Watch(readout, periods, label)

"Instruments, targets and the calibration's options."
Base.@kwdef struct BaselineSpec
    "Driver paths the fit moves, at least one."
    instruments::Vector{Instrument}
    "Readouts the fit matches, at least one."
    targets::Vector{Target}
    "Results reported beside the targets, none on a target row; none by default."
    watch::Vector{Watch} = Watch[]
    "Scale indices from the paths: :linked ties the wage intercept too, :fitted not; :none."
    frame::Symbol = :linked
    "Under a frame: :regions sets scale_external from the regions' scale; :user leaves it."
    frame_external::Symbol = :regions
    "Under a frame: :linked sets kref from scale, bar kref instruments; :user leaves it."
    frame_capital::Symbol = :linked
    ":joint fits every instrument at once; :sequential block by block between target dates."
    engine::Symbol = :joint
    "Prior's metric: :log on log growth; :level on each period's change of the factor."
    metric::Symbol = :log
    "Finite differences: :forward, or :central at twice the runs."
    jacobian::Symbol = :forward
    ":serial runs here; :distributed makes the runs the fit knows ahead on workers."
    evaluation::Symbol = :serial
    "Steer return and foreign rate: :per_iteration at each accepted iterate; :start once."
    measurement::Symbol = :per_iteration
    "A fit short of its targets: :refuse refuses it; :report warns and keeps it."
    on_miss::Symbol = :refuse
    ":sensitivity refits on moved priors; :draws samples the posterior; :none."
    uncertainty::Symbol = :sensitivity
    "Under uncertainty = :sensitivity: :shift moves prior means, :scale prior sds, :both."
    sensitivity::Symbol = :shift
    "The prior mean's shift along a weak combination, in prior sds; halved where unusable."
    sensitivity_shift::Float64 = SENSITIVITY_SHIFT_DEFAULT
    ":refit refits a shift whose first-order point misses; :none only halves the shift."
    shift_refit::Symbol = :none
    "A scenario on the fit: :held runs its fitted paths, :refit fits it afresh."
    scenario_baseline::Symbol = :held
    "A Monte Carlo draw on the fit: :held keeps the fitted paths, :refit fits each draw."
    draw_baseline::Symbol = :held
    "An exact target's sd as a share of its value: its yardstick of met; :constrained holds it."
    hard_sd::Float64 = HARD_SD_DEFAULT
    "Jacobians the fit may take, 1 or more; FIT_MAX_ITER_DEFAULT = 30."
    max_iter::Int = FIT_MAX_ITER_DEFAULT
    "The fit's relative stopping tolerance, in (0, 1); FIT_TOL_DEFAULT = 1e-8."
    tol::Float64 = FIT_TOL_DEFAULT
    "Difference step relative to the parameter, in (0, 1); FIT_STEP_DEFAULT = 1e-5."
    step::Float64 = FIT_STEP_DEFAULT
    "Largest noise over a column's slope, as noise_over says; FIT_NOISE_TOL_DEFAULT = 1e-3."
    noise_tol::Float64 = FIT_NOISE_TOL_DEFAULT
    "Factor :scale refits multiply and divide every prior_sd by, above 1; 10."
    sensitivity_factor::Float64 = SENSITIVITY_FACTOR_DEFAULT
    "A reporting choice: the largest growth ratio change left unflagged; a balanced path reads 0."
    ratio_drift::Float64 = RATIO_DRIFT_DEFAULT
    "Draws from the fit's first-order posterior under uncertainty = :draws."
    n_draws::Int = N_DRAWS_DEFAULT
    "Draws re-run through the model, the first ones; every draw under draw_exact = :corrected."
    draws_run::Int = DRAWS_RUN_DEFAULT
    "Seed of the posterior draws; draw k runs its own stream of (seed, k)."
    draw_seed::Int = 0
    ":linear holds what exact rows set at a share of WEAK_SHARE or more; :corrected steps on them."
    draw_exact::Symbol = :linear
    ":hold holds the fit's active bounds in every draw; :truncate keeps draws inside them."
    draw_bounds::Symbol = :hold
    "Quantile levels of the draws' bands: two or more in (0, 1), increasing."
    draw_probs::Tuple{Vararg{Float64}} = (0.05, 0.5, 0.95)
    ":rejection draws independent, refused below DRAW_ACCEPT_FLOOR; :gibbs, a chain a draw."
    draw_sampler::Symbol = :gibbs
    "Gibbs sweeps each draw's own chain runs from its block's centre under draw_sampler = :gibbs."
    draw_sweeps::Int = DRAW_SWEEPS_DEFAULT
    "Workers of evaluation = :distributed; 0 sizes them from free memory."
    nworkers::Int = 0
    "Under :distributed, :columns starts a trial's Jacobian, or per-iteration measure, on workers."
    speculate::Symbol = :none
    "Under :distributed, seconds a worker may take on a batch before it is dropped; nothing waits."
    worker_timeout::Union{Nothing,Float64} = nothing
    "Lines a preset adds to the design's notes, as it assembled the spec."
    notes::Vector{String} = String[]
    ":constrained holds exact targets to the solves' precision; hard_sd says when one counts met."
    exact_rows::Symbol = :weighted
    "Under engine = :sequential: every block's response on later targets too, or its own only."
    sequential_jacobian::Symbol = :full
    ":bisected takes a crossed trial's breakpoint to the gains' floor, in a kink's pieces too."
    crossed_trials::Symbol = :shortened
    "Under exact targets, a kink's pieces first from the columns or from the run bounds' slacks."
    kink_pieces::Symbol = :columns
    "Noise judged :stacked: is the fit's step resolved; :targets: do the data alone resolve it."
    noise_over::Symbol = :stacked
    ":broyden moves the Jacobian by each plain step's secant between difference ones; :none."
    jacobian_updates::Symbol = :none
end

Instrument(x::Instrument; kw...) = _copy_of(x, kw)
Target(x::Target; kw...) = _copy_of(x, kw)
Watch(x::Watch; kw...) = _copy_of(x, kw; make = a -> Watch(a.readout; a.periods, a.label))
BaselineSpec(x::BaselineSpec; kw...) = _copy_of(x, kw)
_own(x::Union{Instrument,Target,Watch,BaselineSpec}) = typeof(x)(x)

"The share of its value a held fit weighs an exact row at, at most: heavy enough to hold it."
const HELD_HARD_SD = PARAMETERS.baseline.held_hard_sd

"Admissible values of each symbol option of the calibration."
const BASELINE_VALUES = (
    frame = (:linked, :fitted, :none), frame_external = GROWTH_FRAME_VALUES.external,
    frame_capital = GROWTH_FRAME_VALUES.capital, engine = (:joint, :sequential),
    metric = (:log, :level),
    jacobian = (:forward, :central), evaluation = (:serial, :distributed),
    measurement = (:per_iteration, :start), on_miss = (:refuse, :report),
    uncertainty = (:sensitivity, :none, :draws), sensitivity = (:shift, :scale, :both),
    shift_refit = (:none, :refit),
    scenario_baseline = (:held, :refit),
    draw_baseline = (:held, :refit), refit_uncertainty = (:spec, :none),
    across = (:each, :common, :mean_zero),
    profile = (:trend, :piecewise, :free), sd_kind = (:absolute, :relative),
    inert = (:drop, :refuse), draw_exact = (:linear, :corrected),
    draw_bounds = (:hold, :truncate), draw_sampler = (:rejection, :gibbs),
    speculate = (:none, :columns),
    exact_rows = (:weighted, :constrained), sequential_jacobian = (:full, :blocks),
    crossed_trials = (:shortened, :bisected), kink_pieces = (:columns, :slacks),
    jacobian_updates = (:none, :broyden),
    noise_over = (:stacked, :targets), weights = (:unit, :value, :value_added),
    unit = (:value_added, :gdp, :gdp_lagged, :gdp_period))

"Refuse `v` unless `BASELINE_VALUES[opt]` admits it; `pre` names what it is about."
check_baseline_option(v, opt::Symbol; pre = "baseline spec: ") =
    v in BASELINE_VALUES[opt] || refuse(pre * "unknown $opt $(repr(v)); pick from \
        $(join(repr.(BASELINE_VALUES[opt]), ", "))")

"What a per-skill driver needs of the build, or nothing."
_bl_skills(mm, dyn) = mm.opts.skills ? nothing :
    "it drives a per-skill scale, which skills = false does not build; build with \
    ModelOptions(skills = true)"
"What a driver of the external account needs of the build, or nothing."
_bl_external(mm, dyn) = has_external(mm.opts) ? nothing :
    "it drives the external account, which the closed :mrio table drops; set \
    mrio_external = :internalise or trade = :external_pfx"
"A driver that needs nothing of the build or the options."
_bl_free(mm, dyn) = nothing

"Whether sector `j` buys labour of tier `k`, or any tier."
_bl_lab(d, j, k = 0) = (k == 0 ? d.l0[j] : d.l0_skill[j, k]) > 0
"Whether region `ri` holds labour of tier `k`, or any tier."
_bl_rlab(d, ri, k = 0) = any(j -> _bl_lab(d, j, k), sectors_in(d, ri))

"Region `ri`'s benchmark value of a sector cell `f`, summed over its sectors."
_bl_rcell(d, ri, f) = sum(f, sectors_in(d, ri); init = 0.0)

"Benchmark value added at factor cost of region `ri`, or of the nation at 0."
_bl_product(d, ri) = ri == 0 ? sum(d.l0) + sum(d.kd0) : _bl_rcell(d, ri, j -> d.l0[j] + d.kd0[j])

"What the deficit instrument needs of the build and the options, or nothing."
function _bl_deficit(mm, dyn)
    o = mm.opts
    o.fiscal === :balanced || return "it moves the deficit fiscal = :balanced holds, and fiscal \
        = :$(o.fiscal) sets it from the deficit rule; set fiscal = :balanced"
    dyn.debt_target === nothing || return "debt_target writes the held deficit to steer the \
        stock; drop debt_target"
    return nothing
end

"Why ca_path cannot move on this build, or nothing."
function _bl_ca_need(mm, dyn)
    t = mm.opts.external.target
    t === :path || return "it moves the lending target ca_path sets, which the external \
        target :$t does not read; build with ExternalClosure(target = :path)"
    return nothing
end

"Whether region ri's lending meets ca_path: all but the residual, all on an open table's scale."
function _bl_ca_live(mm, ri)
    cfg = resolved(mm.d, mm.opts)
    return mm.d.regions[ri] != cfg.resd || mm.opts.investment !== :budget && cfg.keep_external
end

"The held deficit of every public agent: the build's level, before any scale index."
function _bl_held_deficit(mm)
    o, d = mm.opts, mm.d
    o.public_agents === :regional || return Dict{Tuple{Vararg{String}},Float64}(("",) =>
                                                                                d.govdef0)
    pb = public_budgets(d, o)
    return Dict{Tuple{Vararg{String}},Float64}((r,) => pb.gdef[ri] - pb.dg[ri]
                                               for (ri, r) in enumerate(d.regions))
end

"A rate per region as the driver's table."
_bl_rates(mm, v) = Dict{Tuple{Vararg{String}},Float64}((r,) => v[ri]
                                                      for (ri, r) in enumerate(mm.d.regions))

"What a tax-rate instrument needs: the wedge built, no balanced budget setting it."
function _bl_tax_need(mm, dyn, f, inst)
    o = mm.opts
    getfield(o, f) === :none && return "it moves the $f rate, which $f = :none does not build; \
        build with a benchmark rate (0.0 builds the wedge at zero)"
    o.fiscal === :balanced && o.fiscal_instrument === inst && return "fiscal_instrument = \
        :$inst sets the $f rate to clear the budget; pick another fiscal_instrument"
    return nothing
end

"What an emission-factor instrument needs: the build's factors."
_bl_ef_need(mm, dyn) = mm.opts.emission_factors ? nothing : "it scales emission factors, which \
    emission_factors = false does not build; build with ModelOptions(emission_factors = true)"

"What a CO2-price instrument needs: prices set by path, on the households where `hh`."
function _bl_carbon_need(mm, dyn; hh = false)
    o = mm.opts
    # under segments the emitters no segment covers carry path prices
    o.carbon === :tax || o.carbon === :ets && !isempty(o.ets_segments) ||
        return "it moves CO2 prices by path, which carbon = :$(o.carbon) \
        $(o.carbon === :ets ? "clears from its permit cap" : "does not build"); build with \
        ModelOptions(carbon = :tax)"
    hh || return nothing
    o.carbon_hh || return "it prices household CO2, which carbon_hh = false does not build; \
        build with ModelOptions(carbon_hh = true)"
    household_levy(o) || return "carbon_revenue = :household returns the household's levy on \
        household_emissions = :consumption to it as a lump sum that moves nothing, so none " *
        "is built; build with household_emissions = :fuel or carbon_revenue = :government"
    return nothing
end

"A CO2 price's unit, one for every emitter: the table's gross output per kg of its emissions."
_bl_co2_unit(mm) = sum(mm.d.x0) / (sum(j -> _bl_emits(mm, j), eachindex(mm.d.sectors)) +
                                   sum(mm.d.co2_hh))
const BL_CO2_UNIT = "money per kg: the table's benchmark gross output over its emissions"

"Sector j's benchmark emissions a factor scales: the priced basket under a carbon price, else CO2."
_bl_emits(mm, j) = mm.opts.carbon === :none ? mm.d.co2[j] : carbon_base(mm.d, mm.opts)[j]

"Sector j's benchmark emissions of gas k in CO2e, at the :ghg basket's weights."
_bl_gas(mm, j, k) = _ghg_weights(mm.opts)[k] * _gas_rows(mm.d)[k][j]

"What a household preference instrument needs: demand shifters built and, for the committed, les."
function _bl_demand_need(mm, dyn; les = false)
    mm.opts.demand_shifters || return "it drives household preferences, which demand_shifters = \
        false does not build; build with ModelOptions(demand_shifters = true)"
    les && !mm.opts.les && return "it drives the LES committed quantities, which les = false \
        does not build; build with ModelOptions(les = true)"
    return nothing
end

"Whether the household cells pool every origin of a good into one composite."
_bl_hh_pooled(mm) = !mm.opts.les && consumption_composites(mm.opts)

"The values the taste multipliers normalise over in a household group: benchmark marginal ones."
_bl_hh_z0(mm, g) = mm.opts.les ?
    [max(mm.d.cons0[c...] - mm.d.gamma0[c...], 0.0) for c in mm.dsh.cell[g.cells]] : g.q0

"The inputs a household group's taste divides, as positions of its cells: pooled origins together."
function _bl_hh_inputs(mm, g)
    _bl_hh_pooled(mm) || return [[l] for l in eachindex(g.cells)]
    b = [mm.d.base_of[mm.dsh.cell[k][1]] for k in g.cells]
    return [findall(==(x), b) for x in unique(b)]
end

"The number of inputs in the household group of good i in region ri, zero where none is bought."
_bl_hh_shared(mm, i, ri) = (mm.dsh === nothing || !haskey(mm.dsh.ix, (i, ri))) ? 0 :
    length(_bl_hh_inputs(mm, mm.dsh.groups[ri]))

"What a final user's mix instrument needs: demand shifters built."
_bl_final_need(u) = (mm, dyn) -> mm.opts.demand_shifters ? nothing : "it drives the $u mix, which \
    demand_shifters = false does not build; build with ModelOptions(demand_shifters = true)"

"The number of goods in final user u's block holding good i at block b, zero where none."
function _bl_fin_shared(mm, u, i, b)
    mm.dsh === nothing && return 0
    g = getfield(mm.dsh.final, u)
    k = get(g.ix, (i, b), 0)
    return k == 0 ? 0 : length(g.groups[findfirst(x -> k in x.cells, g.groups)].cells)
end

"Final user u's benchmark purchase of good i at block b."
_bl_fin_value(mm, u, i, b) = (g = getfield(mm.dsh.final, u); k = get(g.ix, (i, b), 0);
                              k == 0 ? 0.0 : (gr = only(x for x in g.groups if k in x.cells);
                                              gr.q0[findfirst(==(k), gr.cells)]))

"A final user's mix row: weights on the goods of each of its blocks, normalised by block."
_bl_final_row(u) = (fields = (FINAL_WEIGHTS[u],), key = u, need = _bl_final_need(u),
    live = (mm, i, b) -> _bl_fin_shared(mm, u, i, b) > 1,
    inert = (mm, i, b) -> _bl_fin_shared(mm, u, i, b) == 0 ? "no $u purchase of that good" :
        "the only good of its $u block", cell = (mm, i, b) -> _bl_fin_value(mm, u, i, b))

"Whether final user u buys each good's origins in one regional composite."
_bl_fin_pooled(mm, u) = mm.opts.armington === :region && u in arm_scope(mm.opts)

"The inputs a final user's block divides, as positions of its cells: pooled origins together."
function _bl_fin_inputs(mm, u, x)
    _bl_fin_pooled(mm, u) || return [[l] for l in eachindex(x.cells)]
    g = getfield(mm.dsh.final, u)
    b = [mm.d.base_of[g.cell[k][1]] for k in x.cells]
    return [findall(==(y), b) for y in unique(b)]
end

"Final user u's block holding the goods region ri buys: ri, or 0 where the nation buys as one."
_bl_fin_block(mm, u, ri) = mm.dsh === nothing ? ri : getfield(mm.dsh.final, u).nation ? 0 : ri

"Whether good i has a use in region ri that a share, taste or final mix weight moves."
_bl_use(mm, i, ri) = _bl_hh_shared(mm, i, ri) > 1 ||
    mm.shw !== nothing && any(j -> _bl_shared(mm, i, j) > 1, sectors_in(mm.d, ri)) ||
    any(u -> _bl_fin_shared(mm, u, i, _bl_fin_block(mm, u, ri)) > 1, keys(FINAL_WEIGHTS))

# each instrumentable driver: the fields one factor scales and the key kind it selects on
const BASELINE_DRIVERS = (
    # a one-field row adds its needs of the build, whether a key is live, why not, its cell value
    phil = (fields = (:phil,), key = :sector, need = _bl_free,
            live = (mm, j) -> _bl_lab(mm.d, j), inert = "no labour",
            cell = (mm, j) -> mm.d.l0[j]),
    phik = (fields = (:phik,), key = :sector, need = _bl_free,
            live = (mm, j) -> mm.d.kd0[j] > 0, inert = "no capital",
            cell = (mm, j) -> capital_cells(mm.d, mm.opts)[j]),
    phim = (fields = (:phim,), key = :sector, need = _bl_free,
            live = (mm, j) -> any(>(0), view(mm.d.Z0, :, j)),
            inert = "no intermediate input from the system",
            cell = (mm, j) -> sum(view(mm.d.Z0, :, j))),
    # a composite takes what it needs, and its liveness, from the rows of its fields
    va = (fields = (:phil, :phik), key = :sector),
    gross = (fields = (:phil, :phik, :phim), key = :sector),
    phils = (fields = (:phils,), key = :sector_skill, need = _bl_skills,
             live = (mm, j, k) -> _bl_lab(mm.d, j, k), inert = "no labour of that tier",
             cell = (mm, j, k) -> mm.d.l0_skill[j, k]),
    phic = (fields = (:phic,), key = :cell,
            need = (mm, dyn) -> mm.opts.cell_productivity ? nothing :
                "it drives per-cell productivity, which cell_productivity = false does not \
                build; build with ModelOptions(cell_productivity = true)",
            live = (mm, i, j) -> haskey(mm.phic, (i, j)), inert = "no purchase of that input",
            cell = (mm, i, j) -> mm.d.Z0[i, j]),
    wint = (fields = (:wint,), key = :wage, need = _bl_free,
            live = (mm, ri, k = 0) -> _behavioural(mm, mm.d.regions[ri]) &&
                !(k == 0 ? all(wage_clears(mm.d, mm.opts)[ri, :]) :
                  wage_clears(mm.d, mm.opts)[ri, k]),
            inert = "no wage curve outside behavioural_regions or where beta = Inf clears \
                the wage", cell = (mm, ri, k) -> _bl_rcell(mm.d, ri, j -> mm.d.l0_skill[j, k])),
    lref = (fields = (:lref,), key = :region, need = _bl_free,
            live = (mm, ri) -> _bl_rlab(mm.d, ri), inert = "no labour",
            cell = (mm, ri) -> _bl_rcell(mm.d, ri, j -> mm.d.l0[j])),
    kref = (fields = (:kref,), key = :region,
            need = (mm, dyn) -> dyn.capital_accum ? "kref states the capital stock, which \
                capital_accum = true accumulates; set capital_accum = false" :
                mm.opts.capital_supply === :return ? "kref states the capital stock, which \
                capital_supply = :return solves; set capital_supply = :stock" : nothing,
            live = (mm, ri) -> any(j -> mm.d.kd0[j] > 0, sectors_in(mm.d, ri)),
            inert = "no capital",
            cell = (mm, ri) -> _bl_rcell(mm.d, ri, j -> capital_cells(mm.d, mm.opts)[j])),
    # a sector's natural resource endowment, which holds its price or output as supply moves
    resource = (fields = (:resource_supply,), key = :sector,
                need = (mm, dyn) -> resource_split(mm.d, mm.opts) === nothing ? "it drives a \
                    natural resource's endowment, and this build has none; build with \
                    ModelOptions(resource_share = ...)" : nothing,
                live = (mm, j) -> (rs = resource_split(mm.d, mm.opts)) !== nothing && j in rs.js,
                inert = "no natural resource",
                cell = (mm, j) -> (rs = resource_split(mm.d, mm.opts)) === nothing ? 0.0 :
                    rs.rent[j]),
    export_demand = (fields = (:export_demand,), key = :region, need = _bl_external,
                     live = (mm, ri) -> any(j -> mm.d.exp0[j] > 0, sectors_in(mm.d, ri)),
                     inert = "no exports outside the system",
                     cell = (mm, ri) -> _bl_rcell(mm.d, ri, j -> mm.d.exp0[j])),
    lref_skill = (fields = (:lref_skill,), key = :region_skill, need = _bl_skills,
                  live = (mm, ri, k) -> _bl_rlab(mm.d, ri, k), inert = "no labour of that tier",
                  cell = (mm, ri, k) -> _bl_rcell(mm.d, ri, j -> mm.d.l0_skill[j, k])),
    lref_sector = (fields = (:lref_sector,), key = :sector,
                   need = (mm, dyn) -> mm.opts.labour_mobility === :cet ? nothing :
                       "it drives per-sector labour varieties, which labour_mobility = \
                       :perfect does not build; build with ModelOptions(labour_mobility = :cet)",
                   live = (mm, j) -> _bl_lab(mm.d, j), inert = "no labour",
                   cell = (mm, j) -> mm.d.l0[j]),
    pwm = (fields = (:pwm,), key = :sector, need = _bl_external,
           live = (mm, j) -> mm.d.imp0[j] > 0, inert = "no imports from outside the system",
           cell = (mm, j) -> mm.d.imp0[j]),
    # a key's inert text may depend on the key
    share = (fields = (:share_weight,), key = :cell,
             need = (mm, dyn) -> mm.opts.share_shifters ? nothing :
                 "it drives per-cell share weights, which share_shifters = false does not \
                 build; build with ModelOptions(share_shifters = true)",
             live = (mm, i, j) -> _bl_shared(mm, i, j) > 1,
             inert = (mm, i, j) -> _bl_shared(mm, i, j) == 0 ? "no purchase of that input" :
                 _bl_pooled(mm) ? "the only good of its nest" : "the only input of its nest",
             cell = (mm, i, j) -> mm.d.Z0[i, j]),
    taste = (fields = (:taste,), key = :household, need = _bl_demand_need,
             live = (mm, i, ri) -> _bl_hh_shared(mm, i, ri) > 1,
             inert = (mm, i, ri) -> _bl_hh_shared(mm, i, ri) == 0 ? "no household purchase of \
                 that good" : "the only good of its household",
             cell = (mm, i, ri) -> mm.d.cons0[i, ri]),
    committed = (fields = (:committed,), key = :household,
                 need = (mm, dyn) -> _bl_demand_need(mm, dyn; les = true),
                 live = (mm, i, ri) -> mm.d.gamma0[i, ri] > 0, inert = "no committed quantity",
                 cell = (mm, i, ri) -> mm.d.gamma0[i, ri]),
    # a good's use in a region: its producers' share weights and the household's taste
    use = (fields = (:share_weight, :taste, :investment_weight, :government_weight), key = :use,
           live = (mm, i, ri) -> _bl_use(mm, i, ri),
           inert = "no use of that good in a nest, household or final user with another input",
           cell = (mm, i, ri) -> mm.d.cons0[i, ri] + _bl_rcell(mm.d, ri, j -> mm.d.Z0[i, j]) +
               mm.d.inv_r[i, ri] + mm.d.gov_r[i, ri]),
    investment_mix = _bl_final_row(:investment),
    government_mix = _bl_final_row(:government),
    # an emitter's factor on its emissions: priced where carbon is, else the CO2 reported
    emission_factor = (fields = (:emission_factor,), key = :sector, need = _bl_ef_need,
                       live = (mm, j) -> _bl_emits(mm, j) > 0, inert = "no emissions",
                       cell = _bl_emits),
    emission_factor_gas = (fields = (:emission_factor_gas,), key = :sector_gas,
                           need = _bl_ef_need, live = (mm, j, k) -> _bl_gas(mm, j, k) > 0,
                           inert = (mm, j, k) -> "no $(EMISSION_GASES[k]) emissions",
                           cell = _bl_gas),
    emission_factor_hh = (fields = (:emission_factor_hh,), key = :region, need = _bl_ef_need,
                          live = (mm, ri) -> mm.d.co2_hh[ri] > 0,
                          inert = "no household emissions", cell = (mm, ri) -> mm.d.co2_hh[ri]),
    # form = :additive: user + unit × cumulated increment, on the index it rides; base: no user
    deficit = (fields = (:gdef_path,), key = :agent, form = :additive, need = _bl_deficit,
               unit = (mm, i) -> _bl_product(mm.d, i), ride = true, base = _bl_held_deficit,
               unit_text = "benchmark value added at factor cost", live = (mm, i) -> true,
               inert = "no public agent", cell = (mm, i) -> _bl_product(mm.d, i)),
    payroll_tax = (fields = (:payroll_tax,), key = :region, form = :additive,
                   need = (mm, dyn) -> _bl_tax_need(mm, dyn, :payroll_tax, :payroll),
                   unit = (mm, ri) -> 1.0, ride = false, unit_text = "the rate",
                   base = mm -> _bl_rates(mm, payroll_rates(mm.d, mm.opts)),
                   live = (mm, ri) -> _bl_rlab(mm.d, ri), inert = "no labour",
                   cell = (mm, ri) -> _bl_rcell(mm.d, ri, j -> mm.d.l0[j])),
    capital_tax = (fields = (:capital_tax,), key = :region, form = :additive,
                   need = (mm, dyn) -> _bl_tax_need(mm, dyn, :capital_tax, :capital),
                   unit = (mm, ri) -> 1.0, ride = false, unit_text = "the rate",
                   base = mm -> _bl_rates(mm, capital_tax_rates(mm.d, mm.opts)),
                   live = (mm, ri) -> any(j -> mm.d.kd0[j] > 0, sectors_in(mm.d, ri)),
                   inert = "no capital",
                   cell = (mm, ri) -> _bl_rcell(mm.d, ri, j -> mm.d.kd0[j])),
    current_account = (fields = (:ca_path,), key = :region, form = :additive,
                       need = _bl_ca_need, unit = (mm, ri) -> _bl_product(mm.d, ri),
                       ride = true, unit_text = "benchmark value added at factor cost, in \
                       foreign-exchange units", live = _bl_ca_live,
                       inert = "no lending target, its lending closing the world's",
                       cell = (mm, ri) -> _bl_product(mm.d, ri)),
    committed_shift = (fields = (:committed_shift,), key = :household, form = :additive,
                       need = (mm, dyn) -> _bl_demand_need(mm, dyn; les = true),
                       unit = (mm, i, ri) -> 1.0, ride = false,
                       unit_text = "the good's benchmark consumption",
                       live = (mm, i, ri) -> mm.d.cons0[i, ri] > 0,
                       inert = "no household purchase of that good",
                       cell = (mm, i, ri) -> mm.d.cons0[i, ri]),
    # a CO2 price from zero, not below its path by default: lower = 0 unless the user's
    carbon_price = (fields = (:carbon_price,), key = :sector, form = :additive,
                    need = _bl_carbon_need, unit = (mm, j) -> _bl_co2_unit(mm), ride = false,
                    unit_text = BL_CO2_UNIT, lower = 0.0,
                    live = (mm, j) -> _bl_emits(mm, j) > 0, inert = "no emissions",
                    cell = _bl_emits),
    carbon_price_hh = (fields = (:carbon_price_hh,), key = :region, form = :additive,
                       need = (mm, dyn) -> _bl_carbon_need(mm, dyn; hh = true),
                       unit = (mm, ri) -> _bl_co2_unit(mm), ride = false,
                       unit_text = BL_CO2_UNIT, lower = 0.0,
                       live = (mm, ri) -> mm.d.co2_hh[ri] > 0,
                       inert = "no household emissions", cell = (mm, ri) -> mm.d.co2_hh[ri]),
    # one price on sectors and households, both priced: a region's key is its households
    carbon = (fields = (:carbon_price, :carbon_price_hh), key = :emitter, form = :additive,
              need = _bl_carbon_need, unit = (mm, j, ri) -> _bl_co2_unit(mm), ride = false,
              unit_text = BL_CO2_UNIT, lower = 0.0,
              live = (mm, j, ri) -> j > 0 ? _bl_emits(mm, j) > 0 : mm.d.co2_hh[ri] > 0,
              inert = (mm, j, ri) -> j > 0 ? "no emissions" : "no household emissions",
              cell = (mm, j, ri) -> j > 0 ? _bl_emits(mm, j) : mm.d.co2_hh[ri]))

"A driver row's form: `:factor` unless the row says `:additive`."
_bl_form(row) = get(row, :form, :factor)

"Whether intermediate purchases pool every origin of a good into one regional composite."
_bl_pooled(mm) = mm.opts.armington === :region && :intermediate in arm_scope(mm.opts)

"The inputs a share group's CES divides, as positions of its cells: a good's origins pooled."
function _bl_inputs(mm, g)
    _bl_pooled(mm) || return [[l] for l in eachindex(g.cells)]
    b = [mm.d.base_of[mm.shw.cell[k][1]] for k in g.cells]
    return [findall(==(x), b) for x in unique(b)]
end

"The number of inputs in the share group of cell (i, j), zero where the build has no such cell."
_bl_shared(mm, i, j) = (k = get(mm.shw.ix, (i, j), 0);
                        k == 0 ? 0 : length(_bl_inputs(mm, mm.shw.groups[mm.shw.group[k]])))

# the driver fields whose one-field row has another name
const BL_FIELD_ROW = (share_weight = :share, gdef_path = :deficit, ca_path = :current_account,
                      investment_weight = :investment_mix, government_weight = :government_mix,
                      resource_supply = :resource)

"A composite row that states its own liveness, inert text and value, not its fields'."
_bl_own(row) = length(row.fields) > 1 && haskey(row, :live)

"The one-field row of driver field `f`."
_bl_frow(f) = BASELINE_DRIVERS[get(BL_FIELD_ROW, f, f)]

"A key's inert text under row `r`."
_bl_inert(r, mm, ix) = r.inert isa Function ? r.inert(mm, ix...) : r.inert

"Names selected by `v` among `pool`, and whether the selection is broad; refused if ill-formed."
function _bl_names(pre, key, v, pool, field)
    v === :all && return pool, true
    ok = v isa AbstractString || v isa AbstractVector && all(x -> x isa AbstractString, v)
    ok || refuse(pre * "$key = $(repr(v)); give a name, a vector of names or :all")
    ns = v isa AbstractString ? [String(v)] : String.(v)
    isempty(ns) && refuse(pre * "$key names nothing; give at least one")
    dup = unique(filter(x -> count(==(x), ns) > 1, ns))
    isempty(dup) || refuse(pre * "$key names $(join(dup, ", ")) more than once; name each once")
    bad = setdiff(ns, pool)
    pick = length(pool) <= 8 ? "pick from $(join(pool, ", "))" : "name it as in mm.d.$field"
    isempty(bad) || refuse(pre * "$key $(join(bad, ", ")) is not in this dataset; $pick")
    return ns, false
end

"The selection parts an instrument of key kind `kind` takes, as the user may give them."
function _bl_parts(kind, by_skill)
    kind === :sector && return "sector or region"
    kind === :region && return "region"
    kind === :sector_skill && return "skill, and sector or region"
    kind === :region_skill && return "region and skill"
    kind === :cell && return "input, and sector or region"
    kind === :sector_gas && return "gas, and sector or region"
    kind in (:household, :use) && return "input and region"
    kind in (:investment, :government) && return "input and region, or input alone where the \
        nation buys as one"
    kind === :agent && return "region under public_agents = :regional, else nothing"
    kind === :emitter && return "sector, a region's name among them for its households, or \
        region for its sectors and its households"
    return by_skill ? "region and skill" : "region"
end

"Keys of an instrument as names and as indices, each with whether a broad selection reached it."
function _bl_select(ins, kind, mm, pre)
    d = mm.d
    by_skill = mm.opts.labour_slack === :by_skill
    sel = (; (k => getfield(ins, k) for k in (:region, :sector, :skill, :input, :gas)
              if getfield(ins, k) !== nothing)...)
    has = Set(keys(sel))
    kind === :wage && !by_skill && :skill in has && refuse(pre * "wint takes one intercept per \
        region under labour_slack = :$(mm.opts.labour_slack), so it takes no skill; drop skill, or \
        build with ModelOptions(labour_slack = :by_skill)")
    want = kind in (:sector, :emitter) ? [(:sector,), (:region,)] :
           kind === :sector_skill ? [(:sector, :skill), (:region, :skill)] :
           kind === :cell ? [(:input, :sector), (:input, :region)] :
           kind === :sector_gas ? [(:sector, :gas), (:region, :gas)] :
           kind in (:household, :use) ? [(:input, :region)] :
           kind in (:investment, :government) ?
               [getfield(mm.dsh.final, kind).nation ? (:input,) : (:input, :region)] :
           kind === :region_skill || kind === :wage && by_skill ? [(:region, :skill)] :
           kind === :agent && mm.opts.public_agents !== :regional ? [()] : [(:region,)]
    gave = isempty(has) ? "none" : join(sort!(collect(string.(has))), " and ")
    any(w -> Set(w) == has, want) || refuse(pre * "$(ins.driver) takes \
        $(_bl_parts(kind, by_skill)), and this instrument gives $gave")
    sidx = Dict(s => j for (j, s) in enumerate(d.sectors))
    ridx = Dict(r => i for (i, r) in enumerate(d.regions))
    kidx = Dict(k => i for (i, k) in enumerate(d.skills))
    regs(v) = _bl_names(pre, :region, v, d.regions, "regions")
    function secs()
        haskey(sel, :sector) && return _bl_names(pre, :sector, sel.sector, d.sectors, "sectors")
        rs, _ = regs(sel.region)
        return [d.sectors[j] for r in rs for j in sectors_in(d, ridx[r])], true
    end
    sks() = _bl_names(pre, :skill, sel.skill, d.skills, "skills")
    out = Tuple{Tuple{Vararg{String}},Tuple{Vararg{Int}},Bool}[]
    if kind === :sector
        ss, wide = secs()
        append!(out, ((s,), (sidx[s],), wide) for s in ss)
    elseif kind === :emitter
        # a region named among the sectors stands for its households
        ss, wide = haskey(sel, :sector) ?
            _bl_names(pre, :sector, sel.sector, [d.sectors; d.regions], "sectors") : secs()
        append!(out, haskey(sidx, s) ? ((s,), (sidx[s], 0), wide) : ((s,), (0, ridx[s]), wide)
                for s in ss)
        haskey(sel, :region) &&
            append!(out, ((r,), (0, ridx[r]), wide) for r in regs(sel.region)[1])
    elseif kind === :sector_skill
        (ss, w1), (ks, w2) = secs(), sks()
        append!(out, ((s, k), (sidx[s], kidx[k]), w1 || w2) for s in ss for k in ks)
    elseif kind === :cell
        (is, w1), (js, w2) = _bl_names(pre, :input, sel.input, d.sectors, "sectors"), secs()
        append!(out, ((i, j), (sidx[i], sidx[j]), w1 || w2) for i in is for j in js)
    elseif kind === :sector_gas
        gs = collect(EMISSION_GASES)
        (ss, w1), (es, w2) = secs(), _bl_names(pre, :gas, sel.gas, gs, "gases")
        append!(out, ((s, g), (sidx[s], findfirst(==(g), gs)), w1 || w2) for s in ss for g in es)
    elseif kind in (:household, :use)
        (is, w1), (rs, w2) = _bl_names(pre, :input, sel.input, d.sectors, "sectors"),
                             regs(sel.region)
        append!(out, ((i, r), (sidx[i], ridx[r]), w1 || w2) for i in is for r in rs)
    elseif kind in (:investment, :government) && getfield(mm.dsh.final, kind).nation
        is, w1 = _bl_names(pre, :input, sel.input, d.sectors, "sectors")
        append!(out, ((i, ""), (sidx[i], 0), w1) for i in is)
    elseif kind in (:investment, :government)
        (is, w1), (rs, w2) = _bl_names(pre, :input, sel.input, d.sectors, "sectors"),
                             regs(sel.region)
        append!(out, ((i, r), (sidx[i], ridx[r]), w1 || w2) for i in is for r in rs)
    elseif kind === :agent && mm.opts.public_agents !== :regional
        push!(out, (("",), (0,), false))
    elseif kind in (:region, :agent) || kind === :wage && !by_skill
        rs, wide = regs(sel.region)
        append!(out, ((r,), (ridx[r],), wide) for r in rs)
    else
        (rs, w1), (ks, w2) = regs(sel.region), sks()
        append!(out, ((r, k), (ridx[r], kidx[k]), w1 || w2) for r in rs for k in ks)
    end
    return out
end

"Keys an instrument moves, and the inert ones a broad selection dropped with why; or refused."
function _bl_keys(ins, row, mm, pre; dyn = nothing)
    ks, idx, out = Tuple{Vararg{String}}[], Tuple{Vararg{Int}}[], Tuple{Vararg{String}}[]
    why = String[]
    for (k, ix, wide) in _bl_select(ins, row.key, mm, pre)
        rs = _bl_own(row) ? [row] : [_bl_frow(f) for f in row.fields]
        dead = [_bl_inert(r, mm, ix) for r in rs if !r.live(mm, ix...)]
        # a gas the run neither prices nor reports is read by nothing
        if isempty(dead) && row.key === :sector_gas && !_gas_reported(mm.opts, dyn, ix[2])
            wide || refuse(pre * "$(ins.driver) moves $(k[2]) in $(k[1]), which the run neither \
                prices nor reports; set gas_accounts = true, or carbon_basket = :ghg under a \
                carbon price")
            push!(dead, "no $(k[2]) the run prices or reports")
        end
        if length(dead) == length(rs)
            # under inert = :refuse a broad selection is refused below, naming every inert key
            wide && (push!(out, k); push!(why, join(dead, " and ")); continue)
            refuse(pre * "$(ins.driver) is inert on $(join(k, ", ")), which has \
                $(join(dead, " and ")) in the benchmark; drop it from the selection")
        end
        push!(ks, k)
        push!(idx, ix)
    end
    ins.inert === :refuse && !isempty(out) && refuse(pre * "inert = :refuse, and $(ins.driver) \
        does not move $(join(["$(join(k, ", ")), which has $w in the benchmark" for (k, w) in
        zip(out, why)], "; ")); narrow the selection, or set inert = :drop")
    isempty(ks) && refuse(pre * "$(ins.driver) is inert on every key the selection names; \
        select keys it moves")
    return ks, idx, out, why
end

"The driver keys one instrument key scales: a regional wint key scales every tier."
_bl_fkeys(row, mm, key) = row.key === :wage && length(key) == 1 ?
    [(key[1], k) for k in mm.d.skills] : row.key === :use ? _bl_use_keys(mm, key) :
    row.key === :emitter ? (key[1] in mm.d.regions ?
                            Dict(:carbon_price => Tuple{String}[], :carbon_price_hh => [key]) :
                            Dict(:carbon_price => [key], :carbon_price_hh => Tuple{String}[])) :
    [key]

"A use key's driver keys per field: the region's buyers of the good, and its household."
function _bl_use_keys(mm, key)
    d = mm.d
    i, ri = findfirst(==(key[1]), d.sectors), findfirst(==(key[2]), d.regions)
    sw = mm.shw === nothing ? Tuple{String,String}[] :
         [(key[1], d.sectors[j]) for j in sectors_in(d, ri) if haskey(mm.shw.ix, (i, j))]
    fin(u) = (b = _bl_fin_block(mm, u, ri);
              _bl_fin_shared(mm, u, i, b) > 0 ? [(key[1], b == 0 ? "" : key[2])] : [])
    return Dict(:share_weight => sw, :taste => _bl_hh_shared(mm, i, ri) > 0 ? [key] : [],
                :investment_weight => fin(:investment), :government_weight => fin(:government))
end

"Field f's driver keys among a key's: per field where the key names several."
_bl_fk(fks, f) = fks isa AbstractDict ? fks[f] : fks

"`v` as one number per key, refused unless a number or a vector of that length."
function _bl_per_key(pre, what, v, n, across; unit = "key")
    v isa Real && return fill(Float64(v), n)
    across === :common && refuse(pre * "under across = :common the keys share one growth path; \
        give $what as one number")
    v isa AbstractVector && all(x -> x isa Real, v) && length(v) == n && return Float64.(v)
    refuse(pre * "$what is $(repr(v)); give one number, or a vector of one per $unit ($n \
        $(unit)s)")
end

"A per-key value given by key name as the vector of names `ns`; any other value as it is."
function _bl_by_name(pre, what, v, ns, unit)
    v isa AbstractDict || return v
    kv = Dict(String(k) => x for (k, x) in v)
    miss, extra = setdiff(ns, keys(kv)), setdiff(keys(kv), ns)
    isempty(miss) && isempty(extra) && return [kv[k] for k in ns]
    why = [isempty(miss) ? "" : "has no value for $(join(miss, "; "))",
           isempty(extra) ? "" : "names $(join(extra, "; ")), which this build does not move"]
    refuse(pre * "$what is given by $unit name, and $(join(filter(!isempty, why), ", and ")); \
        give one value per $unit it moves, or read the priors with prior_from_fit(fit, mm) on \
        this build")
end

"Each key's group and each group's name: a key alone, or the instrument's groups of keys."
function _bl_groups(pre, ins, ks)
    gs = ins.groups
    gs === nothing && return collect(eachindex(ks)), [join(k, ", ") for k in ks]
    ins.across === :common && refuse(pre * "groups give each group a path of its own, and across \
        = :common gives every key one; drop groups, or set across = :each or :mean_zero")
    key(x) = x isa AbstractString ? (String(x),) :
             x isa Tuple && all(y -> y isa AbstractString, x) ? String.(x) : nothing
    mem = map(gs isa AbstractVector ? gs : [nothing]) do g
        v = key.(g isa AbstractVector ? g : [g])
        (isempty(v) || any(isnothing, v)) && (v = nothing)
        v === nothing && refuse(pre * "groups = $(repr(gs)); give a vector of groups, each a \
            key or a vector of keys, a key a name or a tuple of names")
        v
    end
    gof = zeros(Int, length(ks))
    for (q, g) in enumerate(mem), k in g
        i = findfirst(==(k), ks)
        i === nothing && refuse(pre * "groups name $(join(k, ", ")), which is not a key it moves; \
            name its keys only")
        gof[i] == 0 || refuse(pre * "groups name $(join(k, ", ")) twice; put each key in one \
            group")
        gof[i] = q
    end
    out = ks[gof .== 0]
    isempty(out) || refuse(pre * "groups leave out $(join(join.(out, ", "), "; ")); put every \
        key it moves in a group")
    return gof, [length(g) == 1 ? join(g[1], ", ") : "$(join(g[1], ", ")) and $(length(g) - 1) \
                 more" for g in mem]
end

"A key's benchmark value: the cells its fields scale, a regional wint key's over every tier."
_bl_value(row, mm, ix) = _bl_own(row) ? row.cell(mm, ix...) : sum(row.fields) do f
    r = _bl_frow(f)
    row.key === :wage && length(ix) == 1 ?
        sum(k -> r.cell(mm, ix[1], k), eachindex(mm.d.skills)) : r.cell(mm, ix...)
end

"Weights `w` of a weighting option, one per key, refused unless positive."
function _bl_weights(pre, what, w, row, mm, idx, across; unit = "key")
    n = length(idx)
    w === :unit && return ones(n)
    across === :common && refuse(pre * "under across = :common the keys share one growth path, \
        which $what does not weight; drop $what")
    bad() = refuse(pre * "$what is $(repr(w)); give :unit, :value_added, :value or a vector of \
        one weight per $unit ($n $(unit)s)")
    w isa Symbol && !(w in BASELINE_VALUES.weights) && bad()
    if w === :value_added
        d = mm.d
        va(j) = d.l0[j] + d.kd0[j]
        if row.key === :sector
            v = [va(ix[1]) for ix in idx]
        elseif row.key in (:region, :agent) || row.key === :wage && length(idx[1]) == 1
            v = [ix[1] == 0 ? sum(va, eachindex(d.sectors)) : sum(va, sectors_in(d, ix[1]))
                 for ix in idx]
        else
            refuse(pre * "$what = :value_added weights a sector or a region by its value \
                added, and $(row.key in (:cell, :household, :use, :investment, :government) ?
                "cells" :
                row.key === :sector_gas ? "gases" : row.key === :emitter ? "households" :
                "skill tiers") have none; give \
                :value, or a vector of one weight per key")
        end
    elseif w === :value
        v = [_bl_value(row, mm, ix) for ix in idx]
    elseif w isa AbstractVector && all(x -> x isa Real, w) && length(w) == n
        v = Float64.(w)
    else
        bad()
    end
    all(x -> isfinite(x) && x > 0, v) || refuse(pre * "$what must be positive and finite on \
        every key; give a positive weight for each")
    return v
end

"The window's segments: one, one opened at each break, or one per period."
function _bl_segments(ins, T, pre)
    w = something(ins.periods, 2:T)
    w isa AbstractUnitRange{<:Integer} || refuse(pre * "periods = $(repr(w)); give a unit \
        range such as 2:$T, or nothing for 2:n_periods")
    isempty(w) && refuse(pre * "periods $w is empty; give a window of at least one period")
    first(w) < 2 && refuse(pre * "the window $w contains period 1, where the run reads no \
        driver and the benchmark holds; start the window at period 2 or later")
    last(w) > T && refuse(pre * "the window $w runs past the run's last period, n_periods = \
        $T; end it at $T or earlier")
    b = ins.breaks
    ins.profile === :piecewise && isempty(b) && refuse(pre * "profile = :piecewise cuts the \
        window at breaks, and none is given; give breaks, or set profile = :trend")
    ins.profile !== :piecewise && !isempty(b) && refuse(pre * "breaks cut the window under \
        profile = :piecewise, and this instrument sets profile = $(repr(ins.profile)); set \
        profile = :piecewise, or drop breaks")
    if ins.profile === :piecewise
        all(>(0), diff(b)) || refuse(pre * "breaks $b must increase strictly; give each break \
            once, in order")
        all(x -> first(w) < x <= last(w), b) || refuse(pre * "breaks $b must lie inside the \
            window $w, after its first period; give breaks from $(first(w) + 1) to $(last(w))")
        cuts = [first(w); b; last(w) + 1]
        return [cuts[i]:(cuts[i + 1] - 1) for i in 1:(length(cuts) - 1)]
    end
    return ins.profile === :free ? [t:t for t in w] : [first(w):last(w)]
end

"Periods of segment `g` up to period t: each window period of a segment adds one step."
_bl_count(g, t) = clamp(t - first(g) + 1, 0, length(g))

"An orthonormal basis of the vectors whose `w`-weighted sum is zero, by a Householder reflection."
function _bl_contrasts(w)
    v = w ./ norm(w)
    u = copy(v)
    u[1] += v[1] >= 0 ? 1.0 : -1.0
    H = I - 2 .* (u * u') ./ dot(u, u)
    return Matrix{Float64}(H[:, 2:end])
end

"Refuse a driver whose fields need what the build or the options do not give."
function _bl_needs(driver, pre, mm, dyn)
    for f in BASELINE_DRIVERS[driver].fields
        m = _bl_frow(f).need(mm, dyn)
        m === nothing || refuse(pre * "$driver cannot move here: $m")
    end
end

"The product a deficit's or current account's increment is a share of: the table's, benchmark."
_bl_gdp(d, ri) = ri == 0 ? sum(r -> _hs_gdp(d, r, :market), eachindex(d.regions)) :
                 _hs_gdp(d, ri, :market)

"Instrument `ins`'s unit and its words: its row's, or the benchmark product `unit` names."
function _bl_unit(ins, row, pre)
    own = get(row, :unit, nothing), get(row, :unit_text, "log growth")
    ins.unit === nothing && return own
    check_baseline_option(ins.unit, :unit; pre)
    ins.driver in (:deficit, :current_account) || refuse(pre * "unit names the product a \
        deficit or current-account increment is a share of, and $(ins.driver) moves by \
        $(own[2]); drop unit")
    ins.unit === :value_added && return own
    fx = ins.driver === :current_account ? ", in foreign-exchange units" : ""
    ins.unit === :gdp && return (mm, i) -> _bl_gdp(mm.d, i), "benchmark GDP at market prices" * fx
    # a share of the run's own GDP, which the run reads as gdef_share or ca_share
    return (mm, i) -> 1.0, (ins.unit === :gdp_lagged ? "last period's" : "the period's") *
                           " nominal GDP at market prices" * fx
end

"One instrument checked against the spec, the build and the options, as a block of the design."
function _bl_block(spec, ins, i, mm, dyn)
    T = dyn.n_periods
    lab = something(ins.label, "$(ins.driver) #$i")
    pre = "instrument \"$lab\": "
    haskey(BASELINE_DRIVERS, ins.driver) || refuse(pre * "unknown driver $(ins.driver); \
        instrument one of $(join(keys(BASELINE_DRIVERS), ", "))")
    row = BASELINE_DRIVERS[ins.driver]
    check_baseline_option(ins.across, :across; pre)
    check_baseline_option(ins.profile, :profile; pre)
    check_baseline_option(ins.inert, :inert; pre)
    segs = _bl_segments(ins, T, pre)
    _bl_needs(ins.driver, pre, mm, dyn)
    :wint in row.fields && spec.frame === :linked && refuse(pre * "wint moves the wage \
        intercept, which frame = :linked ties to the unemployment frame; set frame = :fitted")
    ks, idx, dropped, inert_why = _bl_keys(ins, row, mm, pre; dyn)
    _ets_covered_keys(ins.driver, ks, mm, pre)
    add = _bl_form(row) === :additive
    add && ins.monotone && refuse(pre * "monotone reads the log of the driver, and \
        $(ins.driver) moves by additions, which a driver at zero or below has no log for; drop \
        monotone, and give lower = 0 to keep the instrument's own addition from falling")
    ufun, utext = _bl_unit(ins, row, pre)
    what = add ? "increment per period, in units of $utext" : "log growth per period"
    gof, gnames = _bl_groups(pre, ins, ks)
    # under groups each group is one key of the paths, priors and weights
    grp = ins.groups !== nothing
    n, m, u = length(gnames), length(segs), grp ? "group" : "key"
    ins.across === :mean_zero && n < 2 && refuse(pre * "across = :mean_zero holds the $(u)s' \
        weighted mean at zero, and one $u has none to offset; select two $(u)s or more, or set \
        across = :each")
    ins.across === :mean_zero || ins.weights === :unit || refuse(pre * "weights set the \
        weighted mean that across = :mean_zero holds at zero, and this instrument sets across = \
        $(repr(ins.across)); set across = :mean_zero, or drop weights")
    ne = ins.across === :common ? 1 : n
    nm(what, v) = _bl_by_name(pre, what, v, gnames, u)
    mu = _bl_per_key(pre, "prior", nm("prior", ins.prior), n, ins.across; unit = u)
    sd = _bl_per_key(pre, "prior_sd", nm("prior_sd", ins.prior_sd), n, ins.across; unit = u)
    # a row's own floor stands where the user leaves lower at its default
    lw = ins.lower == -Inf && haskey(row, :lower) ? row.lower : ins.lower
    lo = _bl_per_key(pre, "lower", nm("lower", lw), n, ins.across; unit = u)
    hi = _bl_per_key(pre, "upper", nm("upper", ins.upper), n, ins.across; unit = u)
    rep = [findfirst(==(q), gof) for q in 1:n]
    # a group weighs the sum of its keys' values; a vector gives one weight per group
    gw(what, w) = !grp ? _bl_weights(pre, what, w, row, mm, idx, ins.across) :
        w === :unit || w isa AbstractVector ?
            _bl_weights(pre, what, w, row, mm, idx[rep], ins.across; unit = u) :
        [sum(_bl_weights(pre, what, w, row, mm, idx, ins.across)[gof .== q]) for q in 1:n]
    pw = gw("prior_weights", nm("prior_weights", ins.prior_weights))
    all(isfinite, mu) || refuse(pre * "prior must be finite; give a finite $what")
    all(x -> isfinite(x) && x > 0, sd) || refuse(pre * "prior_sd must be positive and finite; \
        give a positive sd of the $what")
    (any(isnan, lo) || any(isnan, hi)) && refuse(pre * "lower and upper must be numbers; give \
        -Inf or Inf for no bound")
    all(lo .<= hi) || refuse(pre * "lower exceeds upper; give lower <= upper")
    all(lo .<= mu .<= hi) || refuse(pre * "prior lies outside [lower, upper]; give a prior \
        inside the bounds, or widen them")
    if ins.across === :mean_zero
        w = gw("weights", nm("weights", ins.weights))
        abs(dot(w, mu)) <= 1e-12 * sum(w .* abs.(mu)) || refuse(pre * "across = :mean_zero \
            holds the $(u)s' weighted mean growth at zero, and the prior's is \
            $(dot(w, mu) / sum(w)); give a prior whose weighted mean is zero")
        C = _bl_contrasts(w)
    else
        C = ins.across === :common ? ones(1, 1) : Matrix{Float64}(I, n, n)
    end
    scaled = sd ./ sqrt.(pw ./ (sum(pw) / n))
    seg(g) = "periods $(first(g))-$(last(g))"
    enames = ins.across === :common ? ["$lab, $(seg(g))" for g in segs] :
             ["$lab, $(gnames[k]), $(seg(g))" for g in segs for k in 1:n]
    pnames = ins.across === :mean_zero ?
             ["$lab, contrast $c, $(seg(g))" for g in segs for c in 1:(n - 1)] : enames
    take(v) = ins.across === :common ? fill(v[1], m) : repeat(v, m)
    return (; label = lab, driver = ins.driver, fields = row.fields, keys = ks, idx, segs,
            N = [Float64(_bl_count(g, t)) for t in 1:T, g in segs], across = ins.across,
            monotone = ins.monotone, Eb = kron(Matrix{Float64}(I, m, m), C), ne, n, gof, rep,
            e0 = take(mu), esd = take(scaled), lo = take(lo), hi = take(hi), enames, pnames,
            fkeys = [_bl_fkeys(row, mm, k) for k in ks], dropped, inert_why,
            form = add ? :additive : :factor, unit = what,
            units = add ? [ufun(mm, ix...) for ix in idx] : ones(length(ks)),
            base = add && haskey(row, :base) ? row.base(mm) : nothing,
            gdp = get(BL_GDP_SHARE, ins.unit, nothing),
            ride = add && get(row, :ride, false) && !haskey(BL_GDP_SHARE, ins.unit) ?
                   (natw = mm.d.bhi_r ./ sum(mm.d.bhi_r), regions = mm.d.regions) : nothing)
end

"The GDP a share unit reads, by unit; and the field a share of a path's run's GDP goes in."
const BL_GDP_SHARE = Dict{Any,Symbol}(:gdp_lagged => :lagged, :gdp_period => :period)
const BL_SHARE_FIELD = (gdef_path = :gdef_share, ca_path = :ca_share)

"Refuse instruments whose shares read two GDPs, or one the dyn's own shares do not."
function _bl_share_gdp(blocks, dyn)
    g = unique(b.gdp for b in blocks if b.gdp !== nothing)
    isempty(g) && return
    length(g) == 1 || refuse("baseline spec: instruments read the deficit or lending target as \
        shares of last period's GDP and of the period's own, and a run reads one; give them one \
        unit")
    own = dyn.gdef_share !== nothing || dyn.ca_share !== nothing
    own && dyn.share_gdp !== only(g) && refuse("baseline spec: the instruments' unit reads \
        share_gdp = :$(only(g)), and the dyn's own gdef_share or ca_share reads :$(dyn.share_gdp); \
        give the unit that reads the dyn's")
    return
end

"Effective growth index of key k in segment s of block `b`, from the block's first index `o`."
_bl_gidx(b, o, k, s) = o + (s - 1) * b.ne + (b.across === :common ? 1 : b.gof[k])

"The design of a calibration: its parameters, priors, bounds, driver paths and flattened targets."
struct BaselineDesign
    spec::BaselineSpec
    n_periods::Int
    names::Vector{String}
    E::Matrix{Float64}
    e0::Vector{Float64}
    esd::Vector{Float64}
    enames::Vector{String}
    p0::Vector{Float64}
    lower::Vector{Float64}
    upper::Vector{Float64}
    A::Matrix{Float64}
    b::Vector{Float64}
    blocks::Vector{Any}
    pcols::Vector{UnitRange{Int}}
    ecols::Vector{UnitRange{Int}}
    paths::Vector{Tuple{Symbol,Tuple{Vararg{String}}}}
    touch::Vector{Vector{Tuple{Int,Int}}}
    rows::Vector{Tuple{Vector{Int},Matrix{Float64}}}
    targets::DataFrame
    frame::NamedTuple
    watch::DataFrame
    notes::Vector{String}
end

"Every column of `p` a path's log factor reads, and its rows over periods 1:T on them."
function _bl_rows(blocks, pcols, ecols, E, sig, T)
    cols = sort!(unique!(reduce(vcat, [collect(pcols[b]) for (b, _) in sig])))
    at = Dict(c => i for (i, c) in enumerate(cols))
    R = zeros(T, length(cols))
    for (b, k) in sig, s in eachindex(blocks[b].segs)
        g = _bl_gidx(blocks[b], first(ecols[b]) - 1, k, s)
        for c in pcols[b]
            x = E[g, c]
            iszero(x) || (R[:, at[c]] .+= blocks[b].N[:, s] .* x)
        end
    end
    return cols, R
end

"Refuse parameters some combination of which moves no driver path, naming the instruments."
function _bl_rank(blocks, pcols, rows, np)
    seen = Set{Vector{Float64}}()
    M = Vector{Float64}[]
    for (cols, R) in rows, t in 2:size(R, 1)
        r = zeros(np)
        r[cols] .= R[t, :]
        any(!iszero, r) && !(r in seen) && (push!(seen, r); push!(M, r))
    end
    Z = nullspace(isempty(M) ? zeros(0, np) : permutedims(reduce(hcat, M)); rtol = 1e-9)
    size(Z, 2) == 0 && return nothing
    wt = vec(sqrt.(sum(abs2, Z; dims = 2)))
    who = [b.label for (i, b) in enumerate(blocks) if maximum(wt[pcols[i]]) > 1e-6 * maximum(wt)]
    refuse("baseline spec: instruments $(join(repr.(who), ", ")) overlap, so no target can tell \
        them apart; drop the duplicate, or set across = :mean_zero on a per-key instrument sharing \
        keys with a common one")
end

"The nests of share groups `gs` in words: each nest and its buyers, three at most by name."
function _bl_nests(mm, gs)
    S, sh = mm.d.sectors, mm.shw
    out = map(unique(sh.groups[g].nest for g in gs)) do n
        b = [S[sh.groups[g].buyer] for g in gs if sh.groups[g].nest === n]
        more = length(b) > 3 ? " and $(length(b) - 3) more buyers" : ""
        "the $n nest of $(join(b[1:min(3, end)], ", "))$more"
    end
    return join(out, "; ")
end

# the normalised weight fields: share weights per buyer's nest, taste per household
const BL_NORMED = (:share_weight, :taste, :investment_weight, :government_weight)

"Field f's normalised cells: a key's cell, a cell's group, a group's values, inputs and words."
function _bl_norm_set(mm, f)
    at = Dict(s => i for (i, s) in enumerate(mm.d.sectors))
    if f === :share_weight
        sh = mm.shw
        return (cell = k -> sh.ix[(at[k[1]], at[k[2]])], group = k -> sh.group[k],
                groups = sh.groups, z0 = g -> g.z0, inputs = g -> _bl_inputs(mm, g),
                nests = gs -> _bl_nests(mm, gs), what = "share")
    end
    if f in values(FINAL_WEIGHTS)
        u = f === :investment_weight ? :investment : :government
        g, bx = getfield(mm.dsh.final, u), Dict(r => i for (i, r) in enumerate(mm.d.regions))
        bn(gs) = join([g.groups[x].region == 0 ? "the national $u" :
                       "the $u of $(mm.d.regions[g.groups[x].region])" for x in gs], ", ")
        return (cell = k -> g.ix[(at[k[1]], get(bx, k[2], 0))],
                group = k -> findfirst(x -> k in x.cells, g.groups), groups = g.groups,
                z0 = x -> x.q0, inputs = x -> _bl_fin_inputs(mm, u, x), nests = bn,
                what = "$u mix")
    end
    sh, rx = mm.dsh, Dict(r => i for (i, r) in enumerate(mm.d.regions))
    rg(gs) = join([mm.d.regions[sh.groups[g].region] for g in gs], ", ")
    return (cell = k -> sh.ix[(at[k[1]], rx[k[2]])], group = k -> findfirst(g -> k in g.cells,
            sh.groups), groups = sh.groups, z0 = g -> _bl_hh_z0(mm, g),
            inputs = g -> _bl_hh_inputs(mm, g), nests = gs -> "the household of $(rg(gs))",
            what = "taste")
end

"Per driven normalised group, input and period from 2: rows over p of log weight and multiplier."
function _bl_share_rows(mm, paths, rows, np)
    C, W, M, G = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[], Tuple{Symbol,Int}[]
    for f in BL_NORMED
        any(p -> p[1] === f, paths) || continue
        nx = _bl_norm_set(mm, f)
        drv = Dict(nx.cell(k) => j for (j, (h, k)) in enumerate(paths) if h === f)
        for g in sort!(unique(nx.group(k) for k in keys(drv))), t in 2:size(rows[1][2], 1)
            grp = nx.groups[g]
            z0 = nx.z0(grp)
            L = map(grp.cells) do k
                x, j = zeros(np), get(drv, k, 0)
                j == 0 || (x[rows[j][1]] .= rows[j][2][t, :])
                x
            end
            # an input's log change: its weights' share-weighted mean, less the group's
            mean = sum(z0 .* L) ./ sum(z0)
            P = [sum(z0[q] .* L[q]) ./ sum(z0[q]) for q in nx.inputs(grp)]
            append!(C, L)
            append!(W, P)
            append!(M, [x .- mean for x in P])
            append!(G, fill((f, g), length(P)))
        end
    end
    m(v) = permutedims(reduce(hcat, v))
    return m(W), m(M), G, m(C)
end

"The groups `gs` (field, group) in words, each field's own way."
_bl_groups_text(mm, gs) = join([_bl_norm_set(mm, f).nests([g for (h, g) in gs if h === f])
                                for f in unique(first.(gs))], "; ")

"The instruments of `sc` a basis Z of combinations loads, by label."
_bl_loaded(blocks, sc, pcols, cols, Z) = (wt = vec(maximum(abs, Z; dims = 2));
    [blocks[b].label for b in sc if maximum(wt[indexin(pcols[b], cols)]) > 1e-6 * maximum(wt)])

"A note that instruments `who` move `what` along n combinations no target reads, and `why`."
function _bl_null_note(who, n, what, why, sets)
    ins = length(who) == 1 ? "instrument $(repr(who[1])) moves" :
          "instruments $(join(repr.(who), ", ")) move"
    how, it = n == 1 ? ("one combination", "it") : ("$n combinations", "them")
    return "$ins $what along $how, which $why: no target moves $it, and the prior alone sets \
        $sets"
end

"Whether field f's cell at driver key `key` shares its group's input with another origin."
function _bl_pooled_cell(mm, f, key)
    nx = _bl_norm_set(mm, f)
    k = nx.cell(key)
    g = nx.groups[nx.group(k)]
    l = findfirst(==(k), g.cells)
    return any(q -> l in q && length(q) > 1, nx.inputs(g))
end

"A note on share or taste instruments whose cells pool with other origins of their good, or none."
function _bl_pool_note(blocks, sc, mm)
    on(f) = f === :share_weight ? _bl_pooled(mm) : f === :taste ? _bl_hh_pooled(mm) :
            _bl_fin_pooled(mm, f === :investment_weight ? :investment : :government)
    who = [blocks[b].label for b in sc
           if any(f -> f in BL_NORMED && on(f) &&
                       any(fks -> any(k -> _bl_pooled_cell(mm, f, k), _bl_fk(fks, f)),
                           blocks[b].fkeys), blocks[b].fields)]
    isempty(who) && return String[]
    ins = length(who) == 1 ? "instrument $(repr(who[1])) moves" :
          "instruments $(join(repr.(who), ", ")) move"
    return ["$ins goods bought from several origins in one composite under armington = \
        :region: the weights move that composite, its origin split follows its Armington \
        prices"]
end

"Notes on tax-rate instruments moving some regions' rates apart under pooled receipts."
function _bl_incidence_note(blocks, mm)
    o = mm.opts
    (o.public_agents === :regional && o.tax_incidence === :national_pool) || return String[]
    out = String[]
    for b in blocks, f in (:payroll_tax, :capital_tax)
        b.driver === f || continue
        row = BASELINE_DRIVERS[f]
        every = _bl_keys(Instrument(driver = f, region = :all), row, mm, "")[1]
        b.across === :common && Set(b.keys) == Set(every) && continue
        push!(out, "instrument $(repr(b.label)) moves the $f rate of some regions apart from \
            the rest under tax_incidence = :national_pool, where every public agent shares the \
            receipts by its benchmark spending, " * "so the rate lowers its own region's \
            deficit by that share only; set region = :all with across = :common, or build \
            with tax_incidence = :source_region")
    end
    return out
end

"Refuse a share instrument the multipliers divide out; notes on combinations they divide out."
function _bl_share_norm(blocks, pcols, paths, rows, np, mm)
    W, M, G, C = _bl_share_rows(mm, paths, rows, np)
    sc = [b for (b, blk) in enumerate(blocks) if any(in(BL_NORMED), blk.fields)]
    wd(gs) = join(unique(_bl_norm_set(mm, f).what for (f, _) in gs), " and ")
    pre(b) = "instrument \"$(blocks[b].label)\": "
    for b in sc, c in pcols[b]
        norm(W[:, c]) <= 1e-9 * norm(C[:, c]) && refuse(pre(b) * "it moves the origins of a \
            good against each other, which the regional composite they share pools, so it moves \
            nothing; give the origins of a good one factor, or build with armington = :cell")
        norm(M[:, c]) <= 1e-9 * norm(W[:, c]) || continue
        gs = unique(G[findall(!iszero, W[:, c])])
        refuse(pre(b) * "its factor is common to every input of $(_bl_groups_text(mm, gs)), and \
            the $(wd(gs)) multipliers divide each weight by its nest's mean, so it moves nothing; \
            select a subset of the nest's inputs")
    end
    out = _bl_pool_note(blocks, sc, mm)
    cols = reduce(vcat, [collect(pcols[b]) for b in sc])
    Z = nullspace(M[:, cols]; rtol = 1e-9)
    size(Z, 2) == 0 && return out
    # the combinations inside a composite, then the rest: a common factor on whole nests
    Zo = nullspace(W[:, cols]; rtol = 1e-9)
    Zc = Z .- Zo * (Zo' * Z)
    F = svd(Zc)
    Zc = F.U[:, 1:count(>(1e-9), F.S)]
    size(Zo, 2) > 0 && push!(out, _bl_null_note(_bl_loaded(blocks, sc, pcols, cols, Zo),
        size(Zo, 2), "the origins of a good against each other",
        "the regional composite they share pools", size(Zo, 2) == 1 ? "it" : "them"))
    if size(Zc, 2) > 0
        R = W[:, cols] * Zc
        gs = unique(G[vec(maximum(abs, R; dims = 2)) .> 1e-9 * norm(R)])
        push!(out, _bl_null_note(_bl_loaded(blocks, sc, pcols, cols, Zc), size(Zc, 2),
                                 "every input of $(_bl_groups_text(mm, gs)) together",
                                 "the $(wd(gs)) multipliers divide out", "their common movement"))
    end
    return out
end

"The monotone rows: a driver this instrument touches never falls, the user's own path included."
function _bl_monotone(blocks, paths, touch, rows, np, dyn)
    A, b, seen = Vector{Float64}[], Float64[], Set{Tuple{Vector{Float64},Float64}}()
    for (j, (f, key)) in enumerate(paths)
        mono = findfirst(x -> blocks[x[1]].monotone, touch[j])
        mono === nothing && continue
        pre = "instrument \"$(blocks[touch[j][mono][1]].label)\": "
        cols, R = rows[j]
        T = size(R, 1)
        u = map(2:T) do t
            v = getfield(dyn, f)(key..., t)
            v isa Real && isfinite(v) && v > 0 || refuse(pre * "monotone reads the log of the \
                user's $f at $(join(key, ", ")) in period $t, which is $v; give a positive \
                path, or drop monotone")
            log(Float64(v))
        end
        lu = [0.0; u]
        for t in 2:T
            r = zeros(np)
            r[cols] .= R[t - 1, :] .- R[t, :]
            rhs = lu[t] - lu[t - 1]
            if all(iszero, r)
                rhs >= 0 && continue
                refuse(pre * "monotone holds $f at \
                    $(join(key, ", ")) from falling, and the user's own path falls from period \
                    $(t - 1) to $t, where no instrument moves it; widen periods to cover \
                    period $t, or drop monotone")
            end
            (r, rhs) in seen || (push!(seen, (r, rhs)); push!(A, r); push!(b, rhs))
        end
    end
    return isempty(A) ? zeros(0, np) : permutedims(reduce(hcat, A)), b
end

"Notes naming the legs each use instrument moves."
function _bl_use_note(blocks)
    leg = (share_weight = "producers", taste = "households", investment_weight = "investment",
           government_weight = "government")
    out = String[]
    for b in blocks
        b.driver === :use || continue
        on = [leg[f] for f in b.fields if any(k -> !isempty(_bl_fk(k, f)), b.fkeys)]
        push!(out, "instrument $(repr(b.label)) moves the purchases of $(join(on, ", "))")
    end
    return out
end

"Notes on taste or use instruments moving the fuels of a household whose CO2 ignores the mix."
function _bl_fuel_note(blocks, mm)
    d, out = mm.d, String[]
    mm.opts.household_emissions === :fuel && return out
    on(k) = (ri = findfirst(==(k[2]), d.regions); i = findfirst(==(k[1]), d.sectors);
             d.co2_hh[ri] > 0 && d.cons_fuel_sh[i, ri] > 0)
    for b in blocks
        b.driver in (:taste, :use) || continue
        hit = unique([k for fks in b.fkeys for k in _bl_fk(fks, :taste) if on(k)])
        isempty(hit) && continue
        push!(out, "instrument $(repr(b.label)) moves household purchases of fuels \
            ($(join(["$i in $r" for (i, r) in hit], ", "))), and the household's direct CO2 \
            under household_emissions = :$(mm.opts.household_emissions) is per unit of its total \
            consumption, so the shift leaves it; " * "household_emissions = :fuel follows \
            the fuel mix, and emission_factor_hh carries a path")
    end
    return out
end

"Whether a readout reads column c anywhere in its tree."
_bl_reads(ro, c) = ro.kind === :column ? ro.column === c : any(x -> _bl_reads(x, c), ro.parts)

"Whether a readout reads unemployment anywhere in its tree."
_bl_unemployment(ro) = ro.kind === :column ?
    ro.frame in (:regional, :skill) && ro.column === :unemployment :
    any(_bl_unemployment, ro.parts)

"Whether a buyer with benchmark purchases `col` can buy a good of weight `w`, an origin of its own."
_bl_buys(d, w, col) = any(i -> w[i] > 0 && any(k -> col[k] > 0 && d.base_of[k] == d.base_of[i],
                                                eachindex(col)), eachindex(w))

# under :fuel the household's rows and the government's rest share co2_hh, so zero clears both
"Whether region `ri` reports no emissions on any run: its sectors and its household emit none."
_bl_clean(mm, ri) = all(j -> mm.d.co2[j] == 0, sectors_in(mm.d, ri)) && mm.d.co2_hh[ri] == 0

"Whether a benchmark cell of region `ri` crosses its border: a sale if `out`, else a purchase."
function _bl_trades(d, ri, out)
    J = sectors_in(d, ri)
    O = setdiff(eachindex(d.sectors), J)
    fd = (d.cons0, d.gov_r, d.inv_r, d.invnt_r)
    out && return any(!=(0), view(d.Z0, J, O)) || any(!=(0), view(d.exp0, J)) ||
        any(m -> any(!=(0), view(m, J, setdiff(eachindex(d.regions), ri))), fd)
    return any(!=(0), view(d.Z0, O, J)) || any(!=(0), view(d.imp0, J)) ||
        any(m -> any(!=(0), view(m, O, ri)), fd) ||
        any(v -> v[ri] != 0, (d.m_c0, d.m_g0, d.m_i0, d.m_n0))
end

"Whether the balanced budget holds the public deficit and the stock on their paths."
_bl_held_budget(mm, dyn) = mm.opts.fiscal === :balanced && dyn.debt_target === nothing

"Whether the design drives field `f` on a key of region `r`."
_bl_drives(ctx, f, r) = any(p -> p[1] === f && p[2][1] == r, ctx.paths)

"Whether migration moves region `ri`'s labour stock: a pool member, a non-zero elasticity."
function _bl_migrates(mm, dyn, ri)
    dyn.migration === :none && return false
    d = mm.d
    R = length(d.regions)
    pool = dyn.mig_regions === nothing ? collect(1:R) : indexin(dyn.mig_regions, d.regions)
    ri in pool || return false
    ew, eu = _region_vec(dyn.mig_wage_elast, R), _region_vec(dyn.mig_ur_elast, R)
    any(i -> ew[i] != 0 || eu[i] != 0, pool) || return false
    # a tier moves only where every member of the pool employs it
    return dyn.migration === :flow ||
           any(k -> all(i -> _bl_rlab(d, i, k), pool), eachindex(d.skills))
end

"Whether the design moves region `r`'s labour supply: an lref instrument there, or migration."
_bl_supply(mm, dyn, ctx, r) = _bl_drives(ctx, :lref, r) || _bl_drives(ctx, :lref_skill, r) ||
    _bl_migrates(mm, dyn, findfirst(==(r), mm.d.regions))

"The index region `ri`'s own foreign-savings lever pegs, absolutely or (`rel`) against another."
function _bl_peg(mm, ri; rel = false)
    o = mm.opts
    x = o.external
    regional_fsav(o) && x.target === :none || return nothing
    # the lever pegs absolutely only where the external account prices it
    abs_ = has_external(o) && (x.balance === :fixed_rer || external_live(mm.d))
    abs_ === rel && return nothing
    # the residual region floats, unless the external account is the residual
    res = x.residual == EXTERNAL_RESIDUAL ? "" : x.residual == "" ? mm.d.regions[end] :
          x.residual
    return rel || mm.d.regions[ri] != res ? x.numeraire : nothing
end

# Fixed-column rules `(mm, dyn, d, ks, keys, ctx) -> (kind, why, fix)` or nothing; ctx: the design
function _bl_energy(mm, dyn, d, ks, keys, ctx, c)
    mk, w = _energy_weights(dyn, d)
    any(j -> _bl_buys(d, c === :energy ? w : mk, view(d.Z0, :, findfirst(==(j), d.sectors))),
        ks) && return nothing
    return (:zero, "energy inputs no sector it reads buys", "widen energy_goods")
end
function _bl_hh_energy(mm, dyn, d, ks, keys, ctx)
    mk, w = _energy_weights(dyn, d)
    any(r -> _bl_buys(d, w, view(d.cons0, :, findfirst(==(r), d.regions))), ks) && return nothing
    return (:zero, "household purchases of energy goods, and no household it reads buys one",
            "name a good these households buy in energy_goods, or select regions whose \
            households buy one")
end
_bl_sector_co2(mm, dyn, d, ks, keys, ctx) =
    all(j -> d.co2[findfirst(==(j), d.sectors)] == 0, ks) ? (:zero, "sector emissions, and \
        every sector it reads emits nothing in the benchmark", "select sectors that emit") :
    nothing
_bl_region_co2(mm, dyn, d, ks, keys, ctx) =
    all(r -> _bl_clean(mm, findfirst(==(r), d.regions)), ks) ? (:zero, "emissions, and no \
        sector or household of the regions it reads emits in the benchmark", "select regions \
        that emit") : nothing
_bl_hh_co2(mm, dyn, d, ks, keys, ctx) =
    all(r -> d.co2_hh[findfirst(==(r), d.regions)] == 0, ks) ? (:zero, "household emissions, \
        and no household of the regions it reads emits in the benchmark", "select regions whose \
        households emit") : nothing
"The rule of gas-account column `c` of `frame`: zero where nothing it reads emits that gas."
function _bl_gas_fixed(frame, c)
    k = c === :ghg ? 0 : findfirst(==(string(c)), EMISSION_GASES)
    return function (mm, dyn, d, ks, keys, ctx)
        at(v, x) = findfirst(==(x), v)
        R = frame === :regional ? [at(d.regions, r) for r in ks] :
            frame === :agg ? collect(eachindex(d.regions)) : Int[]
        J = frame === :sectoral ? [at(d.sectors, s) for s in ks] :
            reduce(vcat, [sectors_in(d, ri) for ri in R]; init = Int[])
        em(j) = k == 0 ? any(x -> x[j] > 0, _gas_rows(d)) : _gas_rows(d)[k][j] > 0
        # households emit CO2 only, which the basket counts
        (any(em, J) || k == 0 && any(ri -> d.co2_hh[ri] > 0, R)) && return nothing
        return (:zero, "$c emissions, and nothing it reads emits them in the benchmark",
                "select keys that emit $c, or read ghg")
    end
end
_bl_world_co2(mm, dyn, d, ks, keys, ctx) =
    all(ri -> _bl_clean(mm, ri), eachindex(d.regions)) ? (:zero, "emissions, and no sector or \
        household emits in the benchmark", "build on a table with emissions") : nothing
# a footprint carries what every sector emits into the region's final demand
_bl_footprint(mm, dyn, d, ks, keys, ctx) =
    all(==(0), d.co2) && all(r -> _bl_clean(mm, findfirst(==(r), d.regions)), ks) ?
    (:zero, "consumption-based emissions, and no sector emits in the benchmark, nor any \
        household it reads", "build on a table with emissions") : nothing
# every traded quantity is a benchmark cell's demand, so a border no cell crosses stays closed
function _bl_trade(mm, dyn, d, ks, keys, ctx, out)
    R = isempty(ks) ? eachindex(d.regions) : indexin(ks, d.regions)
    any(ri -> _bl_trades(d, ri, out), R) && return nothing
    return (:zero, "$(out ? "exports" : "imports"), and no benchmark cell of \
            $(isempty(ks) ? "any region" : "the regions it reads") $(out ? "sells" : "buys") \
            across its border", isempty(ks) ? "build on a table with trade" :
            "select regions that trade")
end
"Trade across the system's outer border, zero where the build keeps none or the table has none."
function _bl_outer_trade(mm, dyn, d, ks, keys, ctx, out)
    has = has_external(mm.opts) && (out ? any(>(0), d.exp0) : any(!=(0), d.imp0) ||
          any(v -> any(!=(0), v), (d.m_c0, d.m_g0, d.m_i0, d.m_n0)))
    has && return nothing
    return (:zero, "the system's $(out ? "exports" : "imports") across its outer border, and \
            the build keeps none", "read the regional $(out ? "exports" : "imports"), or build on \
            a table with trade outside the system")
end
function _bl_inventories(mm, dyn, d, ks, keys, ctx)
    pb = public_budgets(d, mm.opts)
    all(r -> (ri = findfirst(==(r), d.regions); pb.n[ri] == 0 && pb.dn[ri] == 0), ks) ||
        return nothing
    return (:zero, "inventory change, and no region it reads holds inventories in the \
            benchmark", "select regions that hold inventories")
end
function _bl_world_inventories(mm, dyn, d, ks, keys, ctx)
    pb = public_budgets(d, mm.opts)
    all(==(0), pb.n) && all(==(0), pb.dn) || return nothing
    return (:zero, "inventory change, and no region holds inventories in the benchmark",
            "build on a table with inventories")
end
function _bl_unemployment_held(mm, dyn, d, ks, keys, ctx, f)
    clr = wage_clears(d, mm.opts)
    pu = dyn.passive_unemployment
    # a passive region reports zero, ur0 or NaN as asked, and a wage that clears holds ur0
    kind(k) = (ri = findfirst(==(k[1]), d.regions);
               !_behavioural(mm, k[1]) ? (pu === :benchmark ? :constant : pu) :
               (f === :skill ? clr[ri, findfirst(==(k[2]), d.skills)] : all(clr[ri, :])) ?
               :constant : nothing)
    ks_ = map(kind, keys)
    any(isnothing, ks_) && return nothing
    :nan in ks_ && return (:nan, "a passive region's unemployment",
                           "set passive_unemployment = :benchmark")
    all(==(:zero), ks_) && return (:zero, "the unemployment of passive regions",
                                   "read a behavioural region")
    return (:constant, "unemployment held at ur0", "read a region with a finite beta")
end
# where beta = Inf clears every tier read, employment is the supply, which lref sets
function _bl_employment(mm, dyn, d, ks, keys, ctx, f, c)
    o = mm.opts
    o.participation === :fixed && (c === :employment || o.heads_basis === :supply) ||
        return nothing
    clr = wage_clears(d, o)
    held(k) = (ri = findfirst(==(k[1]), d.regions); _behavioural(mm, k[1]) &&
               !_bl_supply(mm, dyn, ctx, k[1]) &&
               (f === :skill ? clr[ri, findfirst(==(k[2]), d.skills)] : all(clr[ri, :])))
    all(held, keys) || return nothing
    return (:constant, "$c that a clearing wage holds at the supply", "instrument lref there")
end
_bl_labour_scale(mm, dyn, d, ks, keys, ctx) = any(r -> _bl_supply(mm, dyn, ctx, r), ks) ?
    nothing : (:constant, "the labour scale, which only lref and migration move",
               "instrument lref or lref_skill there")
_bl_migration(mm, dyn, d, ks, keys, ctx) =
    any(r -> _bl_migrates(mm, dyn, findfirst(==(r), d.regions)), ks) ? nothing :
    (:constant, "the migration scale, and no live migration reaches it",
     "give the pool a non-zero elasticity")
# a lever that pegs the index absolutely holds it at one in each of its regions
_bl_pegged(mm, dyn, d, ks, keys, ctx, c) =
    all(r -> _bl_peg(mm, findfirst(==(r), d.regions)) === c, ks) ?
    (:constant, "the $c its foreign-savings lever pegs", "read a price the peg leaves free") :
    nothing
_bl_lending(mm, dyn, d, ks, keys, ctx) = (t = mm.opts.external.target) === :none ? nothing :
    # a current-account instrument moves the path the target holds
    t === :path && all(r -> _bl_drives(ctx, :ca_path, r), ks) ? nothing :
    (:constant, "net lending, held by the target = :$t", "set the external target to :none")
_bl_equity(mm, dyn, d, ks, keys, ctx) = (w = mm.opts.capital_ownership;
    (w === :domestic || w isa Matrix && w == I) && mm.opts.new_capital_ownership !== :saving) ?
    (:zero, "equity flows, and every claim is domestic", "set capital_ownership = :data") :
    nothing
# no region holds a lever here, or the external account replaces the residual's at a fixed rate
function _bl_fsav(mm, dyn, d, ks, keys, ctx)
    o = mm.opts
    regional_fsav(o) || return (:zero, "a lever this build does not place",
        o.investment === :budget ? "set external scope = :regional" :
        "set investment = :budget and external scope = :regional")
    o.external.balance === :fixed_rer && has_external(o) || return nothing
    res = o.external.residual == "" ? d.regions[end] : o.external.residual
    return all(==(res), ks) ? (:zero, "a lever the external account replaces",
                               "read a pegged region") : nothing
end
_bl_nfa(mm, dyn, d, ks, keys, ctx) = length(d.regions) == 1 && zero_sum(d, mm.opts) ?
    (all(iszero, dyn.nfa0) ? :zero : :constant, "the foreign assets of a lone closed region",
     "build on a table with trade") : nothing
"Whether no run levies anything: no rate in the data or the options, no benefit netted off."
function _bl_untaxed(mm, dyn)
    o, d = mm.opts, mm.d
    rates = (d.tax0, d.ctax0, payroll_rates(d, o), income_tax_rates(d, o), benefit_shares(d, o))
    return all(v -> all(iszero, v), rates) && o.capital_tax === :none &&
           o.corporate_account === :none && o.carbon === :none && !o.carbon_hh &&
           isempty(o.tariff) && isempty(o.import_duty) &&
           all(f -> getfield(dyn, f) === nothing,
               (:tariff, :import_duty, :payroll_tax, :capital_tax, :income_tax_rate)) &&
           (o.fiscal !== :balanced || o.fiscal_instrument === :lump_sum)
end
# the household's goods: zero where no household buys, or commits to, a good it reads
function _bl_les_goods(mm, dyn, d, ks, keys, ctx, committed; origins = false)
    v = committed ? d.gamma0 : d.cons0
    on(i) = any(>(0), view(v, i, :)) || origins && _bl_les_pooled(mm, i)
    any(s -> on(findfirst(==(s), d.sectors)), ks) && return nothing
    committed || return (:zero, "household purchases, and no household buys a good it reads in \
        the benchmark", "select goods households buy")
    any(s -> _bl_drives(ctx, :committed_shift, s), ks) && return nothing
    return (:zero, "committed spending, and no household commits to a good it reads in the \
            benchmark", "select goods with a committed quantity, or instrument committed_shift")
end
"Whether a household's composite pools variety i, so it buys i through an LES good of another."
function _bl_les_pooled(mm, i)
    o, d = mm.opts, mm.d
    (o.les && consumption_composites(o)) || return false
    # a regional composite pools each origin its users in scope buy, the household among them
    on(c) = o.armington === :region && c in arm_scope(o)
    pub(r) = sum(public_cells(getfield(d, f), o.public_agents === :regional)[i, r]
                 for (c, f) in ((:government, :gov_r), (:investment, :inv_r),
                                (:inventory, :invnt_r)) if on(c); init = 0.0)
    use(r) = d.cons0[i, r] + pub(r) +
             (on(:intermediate) ? sum(max.(d.Z0[i, sectors_in(d, r)], 0.0)) : 0.0)
    hh(r) = any(k -> d.base_of[k] == d.base_of[i] && d.cons0[k, r] > 0, eachindex(d.sectors))
    return any(r -> hh(r) && use(r) > 0, eachindex(d.regions))
end
_bl_tax(mm, dyn, d, ks, keys, ctx) = _bl_untaxed(mm, dyn) &&
    !any(p -> p[1] in (:payroll_tax, :capital_tax), ctx.paths) ?
    (:zero, "tax receipts, and no rate is levied", "build on a table with taxes") : nothing
# without accumulation or a solved return kref states the stock; a linked frame sets kref
function _bl_capital(mm, dyn, d, ks, keys, ctx)
    (dyn.capital_accum || mm.opts.capital_supply === :return) && return nothing
    ctx.framed && ctx.frame_capital === :linked && return nothing
    any(r -> _bl_drives(ctx, :kref, r), ks) && return nothing
    return (:constant, "the capital stock kref states", "instrument kref there")
end
# the instrument closes the budget, so spending holds its path; a national scope allocates it
function _bl_government(mm, dyn, d, ks, keys, ctx, agg)
    o = mm.opts
    # the frame's scale moves every path
    ctx.framed && return nothing
    agg || !(o.public_agents === :regional && fiscal_scope_of(o) === :national) || return nothing
    o.fiscal === :balanced && return (:constant, "public spending, held on its path by \
        fiscal = :balanced", "read the instrument's column, or set fiscal = :deficit")
    deficit_closure_of(o) === :real && all(iszero, dyn.gov_income_elasticity) &&
        debt_feedback_of(o, dyn) !== :path || return nothing
    return (:constant, "public spending, held on its path by deficit_closure = :real",
            "set gov_income_elasticity")
end
function _bl_budget_stock(mm, dyn, d, ks, keys, ctx, c)
    _bl_held_budget(mm, dyn) || return nothing
    # a deficit instrument moves the held deficit, the nation's every region's
    any(r -> _bl_drives(ctx, :gdef_path, r), [ks; ""]) && return nothing
    if c === "debt"
        # a real basis deflates the deviation by the CPI, which the instruments move
        debt_deviation_basis_of(mm.opts, dyn) === :nominal || return nothing
    else
        ctx.framed && return nothing
    end
    return (:constant, "the public $c, held by fiscal = :balanced", "set debt_target")
end

# every readable frame column: its rule, or why no build holds it fixed whatever the instruments
const BASELINE_FIXED = Dict{Tuple{Symbol,Symbol},Union{String,Function}}(
    (:agg, :gdp) => "a product of every sector, which phil moves",
    (:agg, :consumption) => "household spending, which income moves, under closure = :frozen too",
    (:agg, :government) => (a...) -> _bl_government(a..., true),
    (:agg, :investment) => "investment, whose prices move it under a fixed budget too",
    (:agg, :inventories) => _bl_world_inventories,
    (:agg, :exports) => (a...) -> _bl_trade(a..., true),
    (:agg, :imports) => (a...) -> _bl_trade(a..., false),
    (:agg, :co2) => _bl_world_co2,
    (:agg, :ev) => "a welfare measure of prices and income, which any instrument moves",
    (:regional, :gdp) => "a product of the region's sectors, which phil moves",
    (:regional, :income) => "factor income, which phil and lref move",
    (:regional, :consumption) => "household spending, which income moves, under :frozen too",
    (:regional, :savings) => "income less spending; a zero rate is refused by the build",
    (:regional, :employment) => (a...) -> _bl_employment(a..., :regional, :employment),
    (:regional, :heads) => (a...) -> _bl_employment(a..., :regional, :heads),
    (:regional, :hours) => (a...) -> _bl_employment(a..., :regional, :hours),
    (:regional, :wage) => (a...) -> _bl_pegged(a..., :wage),
    (:regional, :rental) => "a solved price, which no foreign-savings peg holds",
    (:regional, :unemployment) => (a...) -> _bl_unemployment_held(a..., :regional),
    (:regional, :mig_scale) => _bl_migration,
    (:regional, :cpi) => (a...) -> _bl_pegged(a..., :cpi),
    (:regional, :consumer_price) => "a solved price index",
    (:regional, :output_price) => "a solved price index",
    (:regional, :government) => (a...) -> _bl_government(a..., false),
    (:regional, :investment) => "investment, whose prices move it under a fixed budget too",
    (:regional, :inventories) => _bl_inventories,
    (:regional, :exports) => (a...) -> _bl_trade(a..., true),
    (:regional, :imports) => (a...) -> _bl_trade(a..., false),
    (:regional, :co2) => _bl_region_co2,
    (:regional, :ev) => "a welfare measure of prices and income, which any instrument moves",
    (:regional, :debt) => (a...) -> _bl_budget_stock(a..., "debt"),
    (:regional, :nfa) => _bl_nfa,
    (:regional, :fiscal_rate) => "the instrument that closes the budget",
    (:regional, :fiscal_lump_sum) => "the instrument that closes the budget",
    (:regional, :fiscal_scale) => "the instrument that closes the budget",
    (:regional, :tax_revenue) => _bl_tax,
    (:regional, :deficit) => (a...) -> _bl_budget_stock(a..., "deficit"),
    (:regional, :capital) => _bl_capital,
    (:regional, :net_product) => "the product less capital consumption, which phil moves",
    (:regional, :gni) => "the product with net property income, which phil moves",
    (:regional, :co2_footprint) => _bl_footprint,
    (:regional, :investment_volume) => "investment, whose prices move it under a fixed budget",
    (:regional, :investment_price) => "a solved price index",
    (:regional, :net_lending) => _bl_lending,
    (:regional, :equity_flow) => _bl_equity,
    (:regional, :foreign_savings) => _bl_fsav,
    (:regional, :gdp_nominal) => "a product of the region's sectors, which phil moves",
    (:regional, :gdp_nominal_expenditure) => "spending at current prices, which income moves",
    (:agg, :gdp_nominal) => "a product of every sector, which phil moves",
    (:agg, :gdp_nominal_expenditure) => "spending at current prices, which income moves",
    (:agg, :consumption_nominal) => "household spending, which income moves",
    (:agg, :government_nominal) => "public spending at current prices, which prices move",
    (:agg, :investment_nominal) => "investment at current prices, which prices move",
    (:agg, :inventories_nominal) => _bl_world_inventories,
    (:agg, :exports_nominal) => (a...) -> _bl_outer_trade(a..., true),
    (:agg, :imports_nominal) => (a...) -> _bl_outer_trade(a..., false),
    (:regional, :compensation_nominal) => "the wage bill at current prices, which phil moves",
    (:regional, :capital_income_nominal) => "capital income at current prices, which phil moves",
    (:regional, :consumption_nominal) => "household spending, which income moves",
    (:regional, :government_nominal) => "public spending at current prices, which prices move",
    (:regional, :investment_nominal) => "investment at current prices, which prices move",
    (:regional, :inventories_nominal) => _bl_inventories,
    (:regional, :exports_nominal) => (a...) -> _bl_trade(a..., true),
    (:regional, :imports_nominal) => (a...) -> _bl_trade(a..., false),
    (:regional, :household_energy) => _bl_hh_energy,
    (:regional, :supernumerary_income) => "spending over committed spending, which income moves",
    (:regional, :household_co2) => _bl_hh_co2,
    (:sectoral, :output) => "the activity level, which phil moves where no cap binds, phim too",
    (:sectoral, :price) => "a solved price, which no foreign-savings peg holds",
    (:sectoral, :co2) => _bl_sector_co2,
    (:sectoral, :gross_output) => "the activity level, which phil moves",
    (:sectoral, :gross_output_nominal) => "the activity level, which phil moves",
    (:sectoral, :value_added) => "output less purchases at base prices, which phim moves",
    (:sectoral, :value_added_nominal) => "output less purchases, which carries the product tax",
    (:sectoral, :energy) => (a...) -> _bl_energy(a..., :energy),
    (:sectoral, :energy_nominal) => (a...) -> _bl_energy(a..., :energy_nominal),
    (:sectoral, :household_consumption) => (a...) -> _bl_les_goods(a..., false; origins = true),
    (:sectoral, :household_spending) => (a...) -> _bl_les_goods(a..., false; origins = true),
    (:sectoral, :household_committed_spending) => (a...) -> _bl_les_goods(a..., true),
    (:sectoral, :household_les_consumption) => (a...) -> _bl_les_goods(a..., false),
    (:sectoral, :household_les_spending) => (a...) -> _bl_les_goods(a..., false),
    (:skill, :employment) => (a...) -> _bl_employment(a..., :skill, :employment),
    (:skill, :heads) => (a...) -> _bl_employment(a..., :skill, :heads),
    (:skill, :hours) => (a...) -> _bl_employment(a..., :skill, :hours),
    (:skill, :wage) => "a solved price",
    (:skill, :unemployment) => (a...) -> _bl_unemployment_held(a..., :skill),
    (:skill, :labour_scale) => _bl_labour_scale,
    ((f, c) => _bl_gas_fixed(f, c) for f in (:agg, :regional, :sectoral) for c in GAS_COLUMNS)...)

"How a frame column is fixed on every run of this design: `(kind, why, fix)`, or nothing."
function _bl_fixed_column(ro, mm, dyn, ctx)
    rule = get(BASELINE_FIXED, (ro.frame, ro.column), nothing)
    rule === nothing && error("$(ro.frame) $(ro.column) has no entry in BASELINE_FIXED; give \
        it a rule, or the reason no build holds it fixed")
    rule isa String && return nothing
    keys = _readout_keys(ro, mm.d)
    return rule(mm, dyn, mm.d, ro.frame === :agg ? String[] : first.(keys), keys, ctx)
end

"A ratio of one region's index over another's, which the foreign-savings levers peg together."
function _bl_relpeg(ro, mm)
    c = _bl_peg(mm, 1; rel = true)
    c === nothing && return nothing
    one(p) = p.kind === :column && p.frame === :regional && p.column === c &&
             p.select.region isa AbstractString
    all(one, ro.parts) || return nothing
    return (:constant, "two regions' $c, which their levers peg together", "read one region's $c")
end

"How readout `ro` is fixed on every run of this design: `(kind, why, fix)`, or nothing."
function _bl_fixed(ro, mm, dyn, ctx)
    k = ro.kind
    k === :column && return _bl_fixed_column(ro, mm, dyn, ctx)
    # a user function is opaque and a producer price solved, so neither is ruled fixed
    k in (:sum, :ratio, :share, :index) || return nothing
    k === :ratio && (q = _bl_relpeg(ro, mm)) !== nothing && return q
    fs = [_bl_fixed(p, mm, dyn, ctx) for p in ro.parts]
    # a part that is NaN or undefined leaves the whole so
    bad = findfirst(x -> x !== nothing && x[1] in (:nan, :undefined), fs)
    bad === nothing || return fs[bad]
    if k === :sum
        any(isnothing, fs) && return nothing
        return (all(x -> x[1] === :zero, fs) ? :zero : :constant, join(unique(getindex.(fs, 2)),
                "; and "), join(unique(getindex.(fs, 3)), "; or "))
    end
    a, b = k === :index ? (fs[1], fs[1]) : (fs[1], fs[2])
    # a zero denominator leaves the quotient undefined, a zero numerator makes it zero
    b !== nothing && b[1] === :zero && return (:undefined, b[2], b[3])
    a !== nothing && a[1] === :zero && return a
    a !== nothing && b !== nothing && return (:constant, a[2], a[3])
    return nothing
end

"`v` as one number per target period, refused unless a number or a vector of that length."
function _bl_per_period(pre, what, v, n)
    v isa Real && return fill(Float64(v), n)
    v isa AbstractVector && all(x -> x isa Real, v) && length(v) == n && return Float64.(v)
    refuse(pre * "$what is $(repr(v)); give one number, or a vector of one per period ($n \
        periods)")
end

"The run's value of option `k`, which a target assumes is `v`: the build's or the dynamics'."
function _bl_option(pre, k, v, mm, dyn)
    # a name both carry is the build's where the value is of the build's field type
    mo = hasfield(ModelOptions, k) && all(x -> x isa fieldtype(ModelOptions, k),
                                           v isa Tuple ? v : (v,))
    src = hasfield(DynOptions, k) && !mo ? dyn : hasfield(ModelOptions, k) ? mm.opts :
          refuse(pre * "it assumes $k, which is no DynOptions or ModelOptions field; name \
              the run options its values assume")
    return getfield(src, k)
end

"What moves a run's period 1 off the benchmark table: a duty, or a period-one driver off its value."
function _period_one_departures(mm, dyn)
    o, M, d = mm.opts, mm.m, mm.d
    why = String[]
    for (f, cells) in ((:tariff, o.tariff), (:import_duty, o.import_duty))
        g = getfield(dyn, f)
        for (k, v) in sort!(collect(cells); by = first)
            x = g === nothing ? v : g((k isa Tuple ? k : (k,))..., 1)
            x == 0 || push!(why, "$f on $(repr(k)) at $x")
        end
    end
    s = findfirst(s -> dyn.carbon_price(s, 1) != 0, d.sectors)
    s === nothing || push!(why, "carbon_price on $(d.sectors[s])")
    r = findfirst(r -> dyn.carbon_price_hh(r, 1) != 0, d.regions)
    r === nothing || push!(why, "carbon_price_hh in $(d.regions[r])")
    dyn.cbam_price(1) == 0 || push!(why, "cbam_price at $(dyn.cbam_price(1))")
    # a fiscal rate the path sets as its benchmark wedge leaves period 1 at the table
    od = MPSGE.object_dict(M)
    for (f, P) in ((:payroll_tax, :PTX), (:capital_tax, :TKX))
        g = getfield(dyn, f)
        (g === nothing || !haskey(od, P)) && continue
        for r in d.regions
            i = findfirst(x -> first(x) === M[P][r], mm.base_params)
            v = g(r, 1)
            i === nothing || v / (1 - v) == last(mm.base_params[i]) ||
                push!(why, "$f in $r at $v")
        end
    end
    return why
end

"Whether a run's option `x` is the assumed `y`; a list of names holds in any order."
_bl_same(x, y) = x isa Vector{Symbol} && y isa Vector{Symbol} ? issetequal(x, y) : isequal(x, y)

"Refuse a run whose options differ from those a target's values assume, naming the fix."
function _bl_assumes(pre, a, mm, dyn)
    for (k, v) in pairs(a)
        if k === :period_one
            v === :base_table || refuse(pre * "it assumes period_one = $(repr(v)); give \
                :base_table, a run whose period 1 is the benchmark table")
            why = _period_one_departures(mm, dyn)
            isempty(why) || refuse(pre * "its values read period 1 as the base table, and this \
                run moves period 1 off it by $(join(why, ", ")); declare a duty at 0 and raise " *
                "it from period 2, and start each such path at its benchmark value")
            continue
        end
        # a tuple names the values allowed, a named tuple among them options that hold together
        any_of = v isa Tuple
        alts = any_of ? filter(x -> x isa NamedTuple, collect(v)) : NamedTuple[]
        x = _bl_option(pre, k, any_of ? Tuple(filter(x -> !(x isa NamedTuple), collect(v))) : v,
                       mm, dyn)
        held(y) = y isa NamedTuple ?
                  all(_bl_same(_bl_option(pre, f, w, mm, dyn), w) for (f, w) in pairs(y)) :
                  _bl_same(x, y)
        (any_of ? any(held, v) : _bl_same(x, v)) && continue
        how = k === :tax_attribution && x === :producing ? ", as targets_from_data reads them \
            with tax_attribution = :producing and origin_prices or origin_volumes" : ""
        # an empty collection, the option left off
        none = (v isa AbstractVecOrMat || v isa AbstractDict) && isempty(v)
        want = any_of ? "$k is one of $(join(repr.(v), ", "))" : none ? "no $k" : "$k = $(repr(v))"
        fix = any_of ? "run with one of them" : none ? "run without $k" : "run with $k = $(repr(v))"
        fs = unique([k; [f for y in alts for f in keys(y)]])
        ran(f) = f === k ? x : _bl_option(pre, f, first(y[f] for y in alts if haskey(y, f)),
                                          mm, dyn)
        has = join(("$f = $(repr(ran(f)))" for f in fs), ", ")
        refuse(pre * "its values assume $want, and this run has $has; $fix, or give values \
            read under $(repr(x))$how")
    end
    return nothing
end

"The targets checked and flattened: one row per target and period, with the sd used."
function _bl_targets(spec, mm, dyn, ctx)
    T = dyn.n_periods
    df = DataFrame(target = Int[], label = String[], period = Int[], value = Float64[],
                   sd = Float64[], exact = Bool[], name = String[])
    for (i, tg) in enumerate(spec.targets)
        lab = something(tg.label, tg.readout.label)
        pre = "target \"$lab\": "
        check_readout(tg.readout, mm, dyn)
        _bl_assumes(pre, tg.assumes, mm, dyn)
        fx = _bl_fixed(tg.readout, mm, dyn, ctx)
        fx !== nothing && fx[1] === :nan && refuse(pre * "it reads $(fx[2]), which is NaN on \
            every run of this build; $(fx[3]), or drop the target")
        fx === nothing || fx[1] === :undefined || refuse(pre * "it reads $(fx[2]), so it is \
            $(fx[1] === :zero ? "zero" : "constant") on every run of this build and no \
            instrument moves it; $(fx[3]), or drop the target")
        fx === nothing || refuse(pre * "it divides by $(fx[2]), so its denominator is zero on \
            every run of this build and it is undefined; $(fx[3]), or drop the target")
        check_baseline_option(tg.sd_kind, :sd_kind; pre)
        spec.frame === :linked && _bl_unemployment(tg.readout) && refuse(pre * "it reads \
            unemployment, which frame = :linked ties to the wage intercept; set frame = :fitted")
        mv = join(sort!(unique(String(f) for (f, _) in ctx.paths if f in PREFERENCE_DRIVERS)),
                  ", ")
        isempty(mv) || !_bl_reads(tg.readout, :ev) || refuse(pre * "it reads ev, which weighs \
            each run on its own household preferences, and the instruments move $mv; drop the \
            target, or those instruments")
        ps = tg.periods
        ps isa AbstractVector{<:Integer} && !isempty(ps) || refuse(pre * "periods = \
            $(repr(ps)); give a vector or range of periods")
        allunique(ps) && issorted(ps) || refuse(pre * "periods $ps must be unique and \
            increasing; give each period once, in order")
        first(ps) < 2 && refuse(pre * "period $(first(ps)) is the benchmark, data that no \
            instrument moves; give periods from 2")
        last(ps) > T && refuse(pre * "period $(last(ps)) lies beyond the run's last period, \
            n_periods = $T; give periods up to $T")
        v = _bl_per_period(pre, "values", tg.values, length(ps))
        all(isfinite, v) || refuse(pre * "values must be finite; give a finite value per period")
        sd = _bl_per_period(pre, "sd", tg.sd, length(ps))
        all(x -> isfinite(x) && x >= 0, sd) || refuse(pre * "sd must be finite and \
            non-negative; give 0 for an exact target")
        for (k, t) in enumerate(ps)
            ex = sd[k] == 0
            # an exact target's sd is hard_sd times its value, which a zero value leaves zero
            v[k] == 0 && (ex || tg.sd_kind === :relative) && refuse(pre * "its value in period \
                $t is zero, which scales no $(ex ? "exact" : "relative") sd; give an sd in the \
                readout's units with sd_kind = :absolute")
            s = ex ? spec.hard_sd * abs(v[k]) : tg.sd_kind === :relative ? sd[k] * abs(v[k]) :
                sd[k]
            push!(df, (i, lab, t, v[k], s, ex, "$lab, period $t"))
        end
    end
    return df
end

"Whether two readouts read the same: every field equal, their parts alike."
function _bl_same(a::Readout, b::Readout)
    length(a.parts) == length(b.parts) && all(splat(_bl_same), zip(a.parts, b.parts)) ||
        return false
    return all(f -> f === :parts || getfield(a, f) === getfield(b, f) ||
                    getfield(a, f) == getfield(b, f), fieldnames(Readout))
end

"The watched results checked and flattened: one row per watch and period; none on a target row."
function _bl_watch(spec, mm, dyn, tg)
    T = dyn.n_periods
    df = DataFrame(watch = Int[], label = String[], period = Int[], name = String[])
    for (i, w) in enumerate(spec.watch)
        lab = something(w.label, w.readout.label)
        pre = "watch \"$lab\": "
        check_readout(w.readout, mm, dyn)
        ps = something(w.periods, 2:T)
        ps isa AbstractVector{<:Integer} && !isempty(ps) || refuse(pre * "periods = \
            $(repr(ps)); give a vector or range of periods")
        allunique(ps) && issorted(ps) || refuse(pre * "periods $ps must be unique and \
            increasing; give each period once, in order")
        first(ps) < 2 && refuse(pre * "period $(first(ps)) is the benchmark, data that no \
            instrument moves; give periods from 2")
        last(ps) > T && refuse(pre * "period $(last(ps)) lies beyond the run's last period, \
            n_periods = $T; give periods up to $T")
        for t in ps
            k = findfirst(r -> r.period == t && _bl_same(spec.targets[r.target].readout,
                                                         w.readout), eachrow(tg))
            k === nothing || refuse(pre * "in period $t it reads target row \"$(tg.name[k])\", \
                which the fit reports already; drop period $t from the watch")
            push!(df, (i, lab, t, "$lab, period $t"))
        end
    end
    return df
end

"Whether a run divides the rule's flows by the active anchor scale until its budgets settle."
function _bl_flow_loop(mm, dyn)
    o = mm.opts
    dyn.indexation === :lagged && dyn.anchor === :require && o.household !== :propensity &&
        o.flow_budget !== :apart && o.price_anchor === :index && !index_pinned(mm.d, o) ||
        return false
    R, K = length(mm.d.regions), length(mm.d.skills)
    by = resolved(mm.d, o).by_skill
    lab(x, w) = _lab_field(x, labour_axis(o), R, K, by, w)
    # a wage curve that pins the price level leaves the anchor scale at rest
    return !_labour_anchors(mm, lab(o.labour.alpha, "labour alpha"),
                            lab(o.labour.gamma, "labour gamma"), by)
end

"Refuse a dyn whose non-path fields the spec's frame cannot hold."
_bl_frame_rules(spec, dyn) = spec.frame === :linked && dyn.labour_index === :none &&
    refuse("baseline spec: frame = :linked ties the wage rule to productivity, which \
        labour_index = :none unties; set labour_index = :productivity, or frame = :fitted")

"Check a calibration spec against the build and the options, and lay out its parameters."
function baseline_design(spec::BaselineSpec, mm, dyn)
    for o in (:frame, :frame_external, :frame_capital, :engine, :metric, :jacobian, :evaluation,
              :measurement, :on_miss, :uncertainty, :sensitivity, :shift_refit,
              :scenario_baseline,
              :draw_baseline, :draw_exact, :draw_bounds, :draw_sampler, :speculate, :exact_rows,
              :sequential_jacobian, :crossed_trials, :kink_pieces, :noise_over, :jacobian_updates)
        check_baseline_option(getfield(spec, o), o)
    end
    _sq_spec_checks(spec)
    spec.nworkers >= 0 || refuse("baseline spec: nworkers = $(spec.nworkers); give the workers \
        of evaluation = :distributed, or 0 to size them from free memory")
    t = spec.worker_timeout
    t === nothing || isfinite(t) && t > 0 || refuse("baseline spec: worker_timeout = $t; give \
        the seconds a worker may take on a batch, positive and finite, or nothing to wait")
    _bu_spec_checks(spec)
    isfinite(spec.hard_sd) && spec.hard_sd > 0 || refuse("baseline spec: hard_sd must be \
        positive and finite; give the sd of an exact target relative to its value")
    spec.max_iter >= 1 || refuse("baseline spec: max_iter = $(spec.max_iter); give the number \
        of Jacobians the fit may take, 1 or more")
    for (f, what) in ((:tol, "the fit's relative stopping tolerance"),
                      (:step, "the difference step relative to the parameter"),
                      (:noise_tol, "the largest noise a column may carry over its slope"))
        x = getfield(spec, f)
        0 < x < 1 || refuse("baseline spec: $f = $x; give $what, in (0, 1)")
    end
    x = spec.sensitivity_factor
    isfinite(x) && x > 1 || refuse("baseline spec: sensitivity_factor = $x; give the factor the \
        refits scale every prior_sd by and divide it by, above 1")
    x = spec.sensitivity_shift
    isfinite(x) && x > 0 || refuse("baseline spec: sensitivity_shift = $x; give the shift of the \
        prior mean along a weak combination, in prior sds, above 0")
    x = spec.ratio_drift
    isfinite(x) && x > 0 || refuse("baseline spec: ratio_drift = $x; give the largest change of a \
        growth ratio the fit report leaves unflagged, above 0")
    isempty(spec.instruments) && refuse("baseline spec: no instrument; give at least one")
    isempty(spec.targets) && refuse("baseline spec: no target; give at least one")
    o = mm.opts
    sec = o.carbon === :ets && o.ets_clearing === :secant &&
          (dyn.ets_cap !== nothing || dyn.ets_segment_cap !== nothing)
    sec && dyn.ets_rtol > ETS_RTOL_FIT && refuse("baseline spec: the fit differentiates the run, \
        and the secant meets the ETS cap only to ets_rtol = $(dyn.ets_rtol); set ets_rtol = \
        ETS_RTOL_FIT = $ETS_RTOL_FIT, or build with ets_clearing = :auxiliary")
    # the cap row clears in the solve what the secant re-solves the period for, where it builds
    sec && _ets_aux_admits(o) &&
        @info "baseline spec: at the fit tolerance the secant re-solves each period for the permit \
            price, its runs as long as or over twice those of ets_clearing = :auxiliary, which \
            this build admits" maxlog = 1
    # the fixed points that stop on current_rtol: the fiscal steps, the budgets, the flows
    steps = o.fiscal === :balanced && (o.fiscal_instrument === :payroll ||
            o.fiscal_instrument in (:lump_sum, :income_tax) && o.household !== :propensity)
    loops = [w for (w, on) in (("the fiscal instrument's steps", steps),
                               ("the current-price budgets", dyn.indexation === :current),
                               ("the anchored flow budgets", _bl_flow_loop(mm, dyn)),
                               ("the shares of GDP solved again", _bl_period_share(spec, mm, dyn)))
             if on]
    isempty(loops) || dyn.current_rtol <= CURRENT_RTOL_FIT || refuse("baseline spec: the fit \
        differentiates the run, and $(join(loops, " and ")) stop at current_rtol = \
        $(dyn.current_rtol); set current_rtol = CURRENT_RTOL_FIT = $CURRENT_RTOL_FIT")
    T = dyn.n_periods
    blocks = Any[_bl_block(spec, ins, i, mm, dyn) for (i, ins) in enumerate(spec.instruments)]
    _bl_share_gdp(blocks, dyn)
    np = sum(b -> size(b.Eb, 2), blocks)
    ne = sum(b -> size(b.Eb, 1), blocks)
    pcols, ecols = UnitRange{Int}[], UnitRange{Int}[]
    E = zeros(ne, np)
    for b in blocks
        p0, e0 = isempty(pcols) ? 0 : last(pcols[end]), isempty(ecols) ? 0 : last(ecols[end])
        push!(pcols, (p0 + 1):(p0 + size(b.Eb, 2)))
        push!(ecols, (e0 + 1):(e0 + size(b.Eb, 1)))
        E[ecols[end], pcols[end]] .= b.Eb
    end
    # every driver path a block touches, with the blocks and keys that touch it
    paths = Tuple{Symbol,Tuple{Vararg{String}}}[]
    at = Dict{Tuple{Symbol,Tuple{Vararg{String}}},Int}()
    touch = Vector{Tuple{Int,Int}}[]
    for (i, b) in enumerate(blocks), (k, fks) in enumerate(b.fkeys), f in b.fields,
        fk in _bl_fk(fks, f)
        j = get!(at, (f, fk)) do
            push!(paths, (f, fk))
            push!(touch, Tuple{Int,Int}[])
            length(paths)
        end
        push!(touch[j], (i, k))
    end
    sigs = Dict{Vector{Tuple{Int,Int}},Tuple{Vector{Int},Matrix{Float64}}}()
    rows = [get!(() -> _bl_rows(blocks, pcols, ecols, E, s, T), sigs, s) for s in touch]
    ctx = (paths = Set(paths), framed = spec.frame !== :none, frame_capital = spec.frame_capital)
    tg = _bl_targets(spec, mm, dyn, ctx)
    wt = _bl_watch(spec, mm, dyn, tg)
    _bl_rank(blocks, pcols, collect(values(sigs)), np)
    notes = any(b -> any(in(BL_NORMED), b.fields), blocks) ?
            _bl_share_norm(blocks, pcols, paths, rows, np, mm) : String[]
    append!(notes, _bl_incidence_note(blocks, mm))
    append!(notes, _bl_use_note(blocks))
    append!(notes, _bl_fuel_note(blocks, mm))
    append!(notes, spec.notes)
    append!(notes, _sq_note(spec))
    e0 =reduce(vcat, [b.e0 for b in blocks])
    elo, ehi = reduce(vcat, [b.lo for b in blocks]), reduce(vcat, [b.hi for b in blocks])
    lower, upper = fill(-Inf, np), fill(Inf, np)
    A, bv = Vector{Float64}[], Float64[]
    for j in 1:ne
        nz = findall(!iszero, view(E, j, :))
        if length(nz) == 1
            c, x = nz[1], E[j, nz[1]]
            l, u = x > 0 ? (elo[j] / x, ehi[j] / x) : (ehi[j] / x, elo[j] / x)
            lower[c], upper[c] = max(lower[c], l), min(upper[c], u)
        else
            isfinite(ehi[j]) && (push!(A, E[j, :]); push!(bv, ehi[j]))
            isfinite(elo[j]) && (push!(A, -E[j, :]); push!(bv, -elo[j]))
        end
    end
    Am, bm = _bl_monotone(blocks, paths, touch, rows, np, dyn)
    Ab = isempty(A) ? zeros(0, np) : permutedims(reduce(hcat, A))
    # the frame's refusals, on the user's own paths; a kref instrument states its regions' stock
    fd = _gf_data(mm)
    keep = unique([k[1] for b in blocks if :kref in b.fields for k in b.keys])
    if spec.frame !== :none
        _bl_frame_rules(spec, dyn)
        _growth_frame(fd, dyn, spec.frame_external, spec.frame_capital, keep, BL_GF_NAMES)
    end
    return BaselineDesign(spec, T, reduce(vcat, [b.pnames for b in blocks]), E, e0,
                          reduce(vcat, [b.esd for b in blocks]),
                          reduce(vcat, [b.enames for b in blocks]), E \ e0, lower, upper,
                          [Ab; Am], [bv; bm], blocks, pcols, ecols, paths, touch, rows, tg,
                          (data = fd, keep), wt, notes)
end

"The design in brief: its sizes, and each inert key a broad selection dropped, with why."
function Base.show(io::IO, ds::BaselineDesign)
    n(k, w) = "$k $w$(k == 1 ? "" : "s")"
    print(io, "BaselineDesign: $(n(length(ds.names), "parameter")) from \
        $(n(length(ds.blocks), "instrument")), $(n(length(unique(ds.targets.target)), "target")) \
        in $(n(nrow(ds.targets), "row")) over $(n(ds.n_periods, "period"))")
    for b in ds.blocks, (k, w) in zip(b.dropped, b.inert_why)
        print(io, "\n  instrument \"$(b.label)\" dropped $(join(k, ", ")) as inert: it has $w \
            in the benchmark")
    end
    foreach(n -> print(io, "\n  note: $n"), ds.notes)
end

"Log factor, or cumulated increment on an additive path, of every driver path at `p`, by column."
function _bl_logs(ds::BaselineDesign, p)
    length(p) == length(ds.names) || refuse("baseline parameters: $(length(p)) numbers for \
        the design's $(length(ds.names)) parameters; give one per parameter")
    e = ds.E * Float64.(p)
    L = zeros(ds.n_periods, length(ds.paths))
    for (j, sig) in enumerate(ds.touch), (b, k) in sig
        blk = ds.blocks[b]
        o = first(ds.ecols[b]) - 1
        for t in 1:ds.n_periods, s in eachindex(blk.segs)
            L[t, j] += blk.N[t, s] * e[_bl_gidx(blk, o, k, s)]
        end
    end
    return L
end

"A user driver scaled by a factor per key and period; period 1 and other keys pass through."
struct BaselineDriver{F} <: Function
    user::F
    factor::Dict{Tuple{Vararg{String}},Vector{Float64}}
end

"The user's value times the factor of its key and period, the last factor held past the table."
function (w::BaselineDriver)(a...)
    v = w.user(a...)
    t = a[end]
    t >= 2 || return v
    f = get(w.factor, Base.front(a), nothing)
    f === nothing && return v
    x = f[min(t, length(f))]
    return x == 1 ? v : v * x
end

"Whether path j of the design is additive: driver plus unit times its cumulated increment."
_bl_additive(ds, j) = ds.blocks[ds.touch[j][1][1]].form === :additive

"Whether a period is solved again for a share of GDP: the period's, or lending at the anchor."
function _bl_period_share(spec, mm, dyn)
    u(x, d = nothing) = any(i -> i.unit === x && (d === nothing || i.driver === d),
                            spec.instruments)
    own = dyn.gdef_share !== nothing || dyn.ca_share !== nothing
    anc() = dyn.anchor !== :off && haskey(MPSGE.object_dict(mm.m), :ANC)
    return u(:gdp_period) || dyn.share_gdp === :period && own ||
           (u(:gdp_lagged, :current_account) || dyn.ca_share !== nothing) && anc()
end

"The scale index `ride` reads for key `k` in period t: its region's, or the nation's at \"\"."
function _bl_index(ride, k, t)
    (ride === nothing || t <= 1) && return 1.0
    sc(r) = Float64(ride.scale(r, t))
    k[1] == "" || return sc(k[1])
    # as the run writes it, about one
    return 1 + sum(ride.natw .* (sc.(ride.regions) .- 1))
end

"A user driver plus an addition per key and period; a path of nothing read from `base`."
struct BaselineShift{F} <: AbstractShift
    field::Symbol
    user::F
    base::Union{Nothing,Dict{Tuple{Vararg{String}},Float64}}
    add::Dict{Tuple{Vararg{String}},Vector{Float64}}
    ride::Union{Nothing,NamedTuple}
end

"The user's value, or the base on its index, plus the addition of its key and period on it."
function (w::BaselineShift)(a...)
    t, k = a[end], Base.front(a)
    s = _bl_index(w.ride, k, t)
    v = w.user === nothing ? w.base[k] * s : w.user(a...)
    t >= 2 || return v
    x = get(w.add, k, nothing)
    x === nothing && return v
    y = x[min(t, length(x))]
    return y == 0 ? v : v + y * s
end

"Shift `g` on mm's levels where its path is nothing; refused where mm lacks a key it adds to."
function _bl_rebase(g::BaselineShift, mm)
    (mm === nothing || g.user !== nothing) && return g
    base = _bl_frow(g.field).base(mm)
    out = setdiff(keys(g.add), keys(base))
    isempty(out) || refuse("scenario baseline: the fit adds to $(g.field) on \
        $(join(join.(out, ", "), "; ")), which this build does not drive; " * BS_REFIT)
    return BaselineShift(g.field, g.user, base, g.add, g.ride)
end

"`dyn` with every riding shift on its own scale index, and on mm's levels where mm is given."
function _bl_bind(dyn, mm = nothing)
    kw = Pair{Symbol,Any}[]
    for f in fieldnames(DynOptions)
        g = getfield(dyn, f)
        g isa BaselineShift || continue
        g = _bl_rebase(g, mm)
        ride = g.ride === nothing ? nothing : merge(g.ride, (scale = dyn.scale,))
        push!(kw, f => BaselineShift(f, g.user, g.base, g.add, ride))
    end
    return isempty(kw) ? dyn : _with(dyn; kw...)
end

"The growth frame's binding of a dyn carrying baseline shifts."
_bind_shifts(::BaselineShift, dyn) = _bl_bind(dyn)

"Refuse a run whose horizon is not the design's."
_bl_same_t(ds, dyn) = dyn.n_periods == ds.n_periods || refuse("baseline parameters: dyn runs \
    $(dyn.n_periods) periods and the design $(ds.n_periods); make the design on this dyn")

"A share field's own path where the dyn sets none: zero; any other field's: nothing."
_bl_no_share(f) = f in values(BL_SHARE_FIELD) ? ((a...) -> 0.0) : nothing

"`dyn` with each driver scaled by the factors of `p`, unframed and unmarked."
function _bl_scaled(ds::BaselineDesign, dyn, p)
    _bl_same_t(ds, dyn)
    L = _bl_logs(ds, p)
    tabs = Dict{Symbol,Dict{Tuple{Vararg{String}},Vector{Float64}}}()
    adds = Dict{Symbol,Any}()
    gdp = nothing
    for (j, (f, key)) in enumerate(ds.paths)
        b, k = ds.touch[j][1]
        blk = ds.blocks[b]
        # a share of the run's GDP goes in the field the run multiplies by it, on no base
        share = blk.form === :additive && blk.gdp !== nothing
        share && (gdp = blk.gdp; f = BL_SHARE_FIELD[f])
        tab = get!(blk.form === :additive ? adds : tabs, f) do
            blk.form === :additive || return Dict{Tuple{Vararg{String}},Vector{Float64}}()
            (; base = share ? nothing : blk.base, blk.ride,
             add = Dict{Tuple{Vararg{String}},Vector{Float64}}())
        end
        blk.form === :additive ? (tab.add[key] = blk.units[k] .* L[:, j]) :
                                 (tab[key] = exp.(L[:, j]))
    end
    # a mark the user's dyn carries is replaced by the one this baseline sets
    w = _with(dyn; baseline_paths = nothing,
              (f => BaselineDriver(getfield(dyn, f), tab) for (f, tab) in tabs)...,
              (f => BaselineShift(f, something(getfield(dyn, f), Some(_bl_no_share(f))),
                                  a.base, a.add, a.ride) for (f, a) in adds)...,
              (gdp === nothing ? (;) : (share_gdp = gdp,))...)
    return _bl_bind(w)
end

"`dyn` with each driver scaled by the factors of `p`, framed unless frame = :none, and marked."
function baseline_dyn(ds::BaselineDesign, dyn, p)
    w = _bl_scaled(ds, dyn, p)
    sp = ds.spec
    sp.frame === :none && return as_baseline(w)
    return as_baseline(_growth_frame(ds.frame.data, w, sp.frame_external, sp.frame_capital,
                                     ds.frame.keep, BL_GF_NAMES))
end

"Measurements `baseline_measurements` has taken in this process."
const _BL_MEASURED = Ref(0)

"What `run_dynamics` on `baseline_dyn(ds, dyn, p)` measures, for its `measured`; nothing if none."
function baseline_measurements(ds::BaselineDesign, mm, dyn, p)
    w = baseline_dyn(ds, dyn, p)
    _check_options(mm.opts, w, mm.d)
    _steer_measured(mm.opts, w) || _nfa_measured(mm.opts, w) || return nothing
    _BL_MEASURED[] += 1
    return _measurements(mm, w)
end

"Whether `baseline_measurements` measures at `p`, told from the options alone, checked as there."
function _bl_measures(ds, mm, dyn, p)
    w = baseline_dyn(ds, dyn, p)
    _check_options(mm.opts, w, mm.d)
    return _steer_measured(mm.opts, w) || _nfa_measured(mm.opts, w)
end

"A run of `w` on a copy of mm under `measured`, with the bounds frame where asked."
_bl_run(mm, w, measured, bounds) = run_dynamics(deepcopy(mm), w; measured, bounds)

"The measurements at `p`, with the record of what its run reads where it reads, and that run."
function baseline_record_run(ds::BaselineDesign, mm, dyn, p; bounds = false)
    m = baseline_measurements(ds, mm, dyn, p)
    m === nothing && refuse("baseline_record records the foreign rate a run reads again, and \
        this baseline measures nothing; drop the record")
    return _bl_record_run(ds, mm, dyn, p, m, bounds)
end

"Measurements m at `p` with the record of what their run, by `run`, reads where it reads; that run."
function _bl_record_run(ds, mm, dyn, p, m, bounds; run = _bl_run)
    res = run(mm, baseline_dyn(ds, dyn, p), m, bounds)
    st = res.status
    hasproperty(st, :nfa_rate) || hasproperty(st, :steer_shift) || return m, res
    return merge(m, (; record = run_record(res, m))), res
end

"The measurements at `p` with the record of the rate its run reads, so runs near `p` replay it."
function baseline_record(ds::BaselineDesign, mm, dyn, p)
    m, res = baseline_record_run(ds, mm, dyn, p)
    return haskey(m, :record) ? m : merge(m, (; record = run_record(res, m)))
end

"Per driver field, key and period from 2: the log factor of `p`, or an additive path's increment."
function baseline_paths(ds::BaselineDesign, p)
    L = _bl_logs(ds, p)
    T = ds.n_periods
    df = DataFrame(field = Symbol[], key = Tuple{Vararg{String}}[], period = Int[],
                   form = Symbol[], log_factor = Float64[], increment = Float64[])
    for (j, (f, key)) in enumerate(ds.paths), t in 2:T
        a = _bl_additive(ds, j)
        push!(df, (f, key, t, a ? :additive : :factor, a ? 0.0 : L[t, j], a ? L[t, j] : 0.0))
    end
    return df
end

"The paths of `p`, the user's driver (else the build's level) and the level the run reads."
function baseline_levels(ds::BaselineDesign, dyn, p)
    _bl_same_t(ds, dyn)
    df = baseline_paths(ds, p)
    w = baseline_dyn(ds, dyn, p)
    function at(r)
        g, x = getfield(w, r.field), (r.key..., r.period)
        r.form === :factor && return (u = Float64(getfield(dyn, r.field)(x...));
                                      (u, u * exp(r.log_factor)))
        u = g.user === nothing ? g.base[r.key] * _bl_index(g.ride, r.key, r.period) : g.user(x...)
        return Float64(u), Float64(g(x...))
    end
    v = at.(eachrow(df))
    df.user, df.level = first.(v), last.(v)
    return df
end

"The watched readouts in run `res`, in the order of the flattened watches; NaN past its end."
function _bl_watch_read(ds::BaselineDesign, res, mm)
    wt = ds.watch
    out = fill(NaN, nrow(wt))
    res === nothing && return out
    for i in unique(wt.watch)
        v = _readout_read(ds.spec.watch[i].readout, res, mm.d)
        for r in findall(==(i), wt.watch)
            wt.period[r] <= length(v) && (out[r] = v[wt.period[r]])
        end
    end
    return out
end

"The targets' readouts in run `res`, in the order of the flattened targets; NaN past its end."
function baseline_read(ds::BaselineDesign, res, mm, dyn)
    tg = ds.targets
    out = fill(NaN, nrow(tg))
    for i in unique(tg.target)
        v = _readout_read(ds.spec.targets[i].readout, res, mm.d)
        for r in findall(==(i), tg.target)
            t = tg.period[r]
            t <= length(v) && (out[r] = v[t])
        end
    end
    return out
end

const GM_PREFIX = "Production of electricity by"

"The technology of a generator: its name after the region and the generation prefix."
_gm_tech(s) = String(strip(chopprefix(replace(s, r"^[^:\s]+:" => ""), GM_PREFIX)))

"Each technology's share per target period, checked; the shares as given, by technology."
function _gm_values(pre, values, tech, n, region)
    ok = values isa AbstractDict || values isa AbstractVector && all(x -> x isa Pair, values)
    ok || refuse(pre * "values = $(repr(values)); give technology => shares pairs, as a Dict \
        or a vector of pairs")
    v = Dict(String(k) => x for (k, x) in (values isa AbstractDict ? pairs(values) : values))
    length(v) == length(values) || refuse(pre * "values names a technology more than once; \
        name each once")
    bad = setdiff(keys(v), tech)
    isempty(bad) || refuse(pre * "values names $(join(sort!(collect(bad)), ", ")), not a \
        generator of $region; name its technologies, $(join(tech, ", "))")
    out = Dict(k => _bl_per_period(pre, "the share of $k", x, n) for (k, x) in v)
    for (k, x) in out
        all(isfinite, x) && all(>=(0), x) || refuse(pre * "the share of $k is $x; give \
            finite shares of 0 or more")
    end
    return out
end

"Instruments, targets and watch that move `region`'s generation mix to `values`, by technology."
function generation_mix(mm; region, values, periods, reference = GENERATION_MIX_DEFAULTS.reference,
                        cells = GENERATION_MIX_DEFAULTS.cells, sd = GENERATION_MIX_DEFAULTS.sd,
                        prior_sd = GENERATION_MIX_DEFAULTS.prior_sd,
                        profile = GENERATION_MIX_DEFAULTS.profile,
                        deflator = GENERATION_MIX_DEFAULTS.deflator,
                        legs = GENERATION_MIX_DEFAULTS.legs)
    pre, o, d = "generation_mix: ", mm.opts, mm.d
    S = d.sectors
    o.production === :klems && o.generation_nest === :technology || refuse(pre * "it moves \
        the generators' shares of the generation nest, which production = \
        $(repr(o.production)) and generation_nest = $(repr(o.generation_nest)) do not build; \
        build with ModelOptions(production = :klems, generation_nest = :technology)")
    o.share_shifters || refuse(pre * "it moves the generators' shares of their nests, which \
        share_shifters = false does not build; build with ModelOptions(share_shifters = true)")
    cells in GENERATION_MIX_VALUES.cells || refuse(pre * "unknown cells $(repr(cells)); pick from \
        :sales, :purchases")
    legs in GENERATION_MIX_VALUES.legs || refuse(pre * "unknown legs $(repr(legs)); pick from \
        :auto, :producers, :all")
    legs === :all && !o.demand_shifters && refuse(pre * "legs = :all moves the households', \
        investment's and government's purchases with the producers', " *
        "which demand_shifters = false does not build; build with \
        ModelOptions(demand_shifters = true), or set legs = \
        :producers")
    hh = legs === :all || legs === :auto && o.demand_shifters
    ri = findfirst(==(region), d.regions)
    ri === nothing && refuse(pre * "region $(repr(region)) is not in this dataset; pick from \
        $(join(d.regions, ", "))")
    gen = gen_rows(d, o)
    J = [j for j in sectors_in(d, ri) if gen[j]]
    tech = _gm_tech.(S[J])
    n = length(J) == 1 ? "one generator" : "$(length(J)) generators"
    length(J) >= 2 || refuse(pre * "$region has $n, and a mix needs two or more; pick a region \
        with two generators or more")
    big = tech[argmax(d.x0[J])]
    ref = reference === :largest ? big : reference === :none ? nothing :
          reference isa AbstractString && reference in tech ? String(reference) :
          refuse(pre * "reference = $(repr(reference)); give :largest, :none or a technology of \
              $region, $(join(tech, ", "))")
    periods isa AbstractVector{<:Integer} && !isempty(periods) || refuse(pre * "periods = \
        $(repr(periods)); give a vector or range of periods")
    v = _gm_values(pre, values, tech, length(periods), region)
    full = length(v) == length(tech)
    for (k, t) in enumerate(periods)
        s = sum(x[k] for x in Base.values(v))
        full && abs(s - 1) > 1e-9 && refuse(pre * "values give every technology of $region, \
            and they sum to $s in period $t; give shares that sum to one, or leave out the \
            reference's")
        s > 1 + 1e-9 && refuse(pre * "values sum to $s in period $t, which leaves \
            $(join(setdiff(tech, keys(v)), ", ")) a negative share; give shares that sum to \
            one at most")
    end
    moved = ref === nothing ? tech : setdiff(tech, [ref])
    # every share follows from the others, so one technology's target is left out
    aim = ref !== nothing ? moved : full ? setdiff(tech, [big]) : collect(keys(v))
    gap = setdiff(aim, keys(v))
    length(aim) == length(tech) - 1 && isempty(gap) || refuse(pre * "values give no share for \
        $(join(isempty(gap) ? setdiff(tech, keys(v)) : gap, ", ")); give one for every \
        technology$(ref === nothing ? " but one" : " but the reference, $ref")")
    at(k) = J[findfirst(==(k), tech)]
    w = (; across = :common, profile, prior_sd, periods = minimum(periods):maximum(periods))
    ins = map(moved) do k
        lab = "$region $k share"
        if cells === :purchases
            org = [S[i] for i in eachindex(S) if gen[i] && _gm_tech(S[i]) == k]
            hh || return Instrument(; driver = :share, label = lab, w..., input = org,
                                    region = region)
            return Instrument(; driver = :use, label = lab, w..., region = region,
                              input = filter(i -> _bl_use(mm, findfirst(==(i), S), ri), org))
        end
        b = [S[j] for j in eachindex(S) if _bl_shared(mm, at(k), j) > 1]
        h = hh ? [r for (q, r) in enumerate(d.regions) if _bl_use(mm, at(k), q)] : String[]
        (any(j -> _bl_pooled_cell(mm, :share_weight, (S[at(k)], j)), b) ||
         any(r -> any(f -> f in BL_NORMED && f !== :share_weight &&
                           any(c -> _bl_pooled_cell(mm, f, c), _bl_use_keys(mm, (S[at(k)], r))[f]),
                      (:taste, :investment_weight, :government_weight)), h)) &&
            refuse(pre * "cells = \
            :sales moves the $k generator of $region against its good's other origins, which \
            armington = :region pools in one composite split by its prices; set cells = \
            :purchases, or build with armington = :cell")
        isempty(b) && isempty(h) && refuse(pre * "the $k generator of $region sells into no \
            nest it shares with another input, so no share weight moves it; leave it out as the \
            reference")
        hh || return Instrument(; driver = :share, label = lab, w..., input = S[at(k)], sector = b)
        rs = unique([h; [d.regions[d.region_of[findfirst(==(j), S)]] for j in b]])
        Instrument(; driver = :use, label = lab, w..., input = S[at(k)], region = rs)
    end
    whole = readout(:sectoral, :gross_output; sector = S[J], label = "$region's generation")
    tg = [Target(readout = readout_share(readout(:sectoral, :gross_output; sector = S[at(k)]),
                                         whole; label = "share of $k in $region's generation, \
                                                         at base prices"),
                 periods = periods, values = v[k], sd = sd) for k in tech if k in aim]
    return (instruments = ins, targets = tg,
            watch = [Watch(readout_price(S[j]; deflator)) for j in J])
end
