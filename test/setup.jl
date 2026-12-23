using Test

const ROOT = dirname(@__DIR__)
include(joinpath(ROOT, "src", "bootstrap.jl"))

include(joinpath(@__DIR__, "fixtures.jl"))
datadir(name) = haskey(DERIVED_FIXTURES, name) ? derived(name) : joinpath(ROOT, "data", name)
cons_shock(d; T = 4, kw...) = dynoff(n_periods = T,
    epsilon = (r, t) -> 2 <= t <= 3 ? 0.2 : 0.0,
    closure = Dict(d.regions[1] => :scarred); kw...)

build(d, opts) = (mm = build_model(d, opts); set_silent(mm.m); mm)

"The refusal of value `v` for option `opt`, its list read from `OPTION_VALUES`."
unknown_value(opt, v) =
    Refusal("unknown $opt $(repr(v)); pick from $(join(repr.(OPTION_VALUES[opt]), ", "))")

const LOG_LEVELS = Dict(:info => Test.Logging.Info, :warn => Test.Logging.Warn,
                        :error => Test.Logging.Error)
_log_pattern(p::Regex) = (Test.Logging.Warn, p)
_log_pattern((l, p)::Tuple{Symbol,Regex}) = (LOG_LEVELS[l], p)

function check_logs(logs, required...; allow = (), min_level = Test.Logging.Warn)
    req, alw = _log_pattern.(collect(required)), _log_pattern.(collect(allow))
    for (_, p) in [req; alw]
        startswith(p.pattern, "^") || throw(ArgumentError("unanchored log pattern $p"))
    end
    recs = filter(r -> r.level >= min_level, logs)
    hit((l, p), r) = r.level == l && occursin(p, string(r.message))
    unmatched_records = [string(r.level, ": ", r.message) for r in recs
                         if !any(q -> hit(q, r), [req; alw])]
    unmatched_patterns = [p for (l, p) in req if !any(r -> hit((l, p), r), recs)]
    @test isempty(unmatched_records)
    @test isempty(unmatched_patterns)
    return nothing
end

function test_warns(f, required...; allow = (), min_level = Test.Logging.Warn)
    logs, v = Test.collect_test_logs(f; min_level)
    check_logs(logs, required...; allow, min_level)
    return v
end

# a run's notice that a region's funds outrun its owned capital income
const FUNDS_NOTE =
    r"^period \d+: the funds \S+ saves apart \([-\d.e+]+\) exceed its owned capital income \([-\d.e+]+\), so its other income pays for them(; depreciation_fund = :\w+ holds the fund at replacement cost, and :rental scales it with capital income)?$"
# the notices on loading the shipped tables, each pattern the whole message
const HH_FUEL_MINORITY =
    r"^household_emissions = :auto: fuel is under half of the household's purchases of the goods carrying its CO2 in .+, so household emissions follow total consumption$"
const HH_NO_ROW_CO2 =
    r"^household_emissions = :auto: this dataset carries no household CO2 by row; household emissions follow total consumption$"
const AUTO_EMISSIONS = (HH_FUEL_MINORITY, HH_NO_ROW_CO2)
const FUEL_RESCALED =
    r"^fuel carbon exceeds measured CO2 in \d+ sectors, rescaled; the worst are .+$"
const NO_ESSENTIAL =
    r"^\d+ of \d+ sectors with intermediate inputs have no essential input, [\d.]+ per cent of gross output$"
const BELOW_FLOOR =
    r"^production income is below the consumption floor in .+, so it (dissaves its consumption tax( and every import| and its imports from outside the system)?|saves nothing) there$"
const RESPREAD_COLUMN =
    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\) at the column rates, e\.g\. .+; it is re-spread within each buyer's column, and the sellers it caps keep no factor income$"
const SHED_NO_ACCOUNTS =
    r"^tax_shed = :accounts: no total-economy accounts for RoW, so its factors shed in proportion there; give tot_gross_os and tot_comp to split it$"
const NO_CFC0 =
    r"^no cfc0 in this table: net product equals gross where capital consumption reads it, and depreciation = :data, capital_base = :cfc and a depreciation fund are unavailable; give cfc0 by sector$"
const LOAD_NOTES = (FUEL_RESCALED,
                    r"^the consumer-tax take of RoW is scaled up from a partial base by [\d.]+$",
                    RESPREAD_COLUMN, BELOW_FLOOR, NO_ESSENTIAL,
                    (:info, SHED_NO_ACCOUNTS), (:info, NO_CFC0))
const ACCOUNT_NOTES = (LOAD_NOTES...,
    r"^profit_income = :accounts(_level)?: no usable sector accounts for RoW; using net operating surplus$")

# the rule saves all of a change in income, which the pool reinvests over its benchmark saving
const POOL_ROOT_LOOP = "^household = :rule saves all of a change in the period's income, so \
    the keynesian pool's saving sets next period's investment, " * "whose income it saves \
    again: the loop's root, measured on copies of the model at the benchmark or the marked \
    baseline the run departs from, is " * "([\\d.]+) within [\\d.e-]+( read from period \\d+ \
    under .+)?, not below one, so a departure grows by it each period; "
const POOL_ROOT_REFUSAL = Regex(POOL_ROOT_LOOP * "the root is under one only where the pool's \
    benchmark saving exceeds the share " * "of an investment change its members' income \
    keeps; set investment_closure = :fixed or :returns, " * "household = :propensity, or \
    unstable_pool = :warn to run it\$")
const POOL_ROOT_WARN = Regex(POOL_ROOT_LOOP * "a 1% departure doubles in [\\d.]+ periods, \
    and unstable_pool = :warn runs it\$")
# the loop left unread where the paths floor its investment target within too few periods
const POOL_ROOT_UNREAD = "^household = :rule saves all of a change in the period's income, so \
    the keynesian pool's saving sets next period's investment, " * "whose income it saves \
    again: the loop's root is not measured: on copies of the model at the benchmark or the \
    marked baseline the run departs from, " * "a pool's investment target floors at zero \
    after \\d+ periods( read from period \\d+ under .+)? at a probe of [\\d.e-]+ of the pool's \
    saving, too few to read its modes; "
const POOL_ROOT_UNREAD_REFUSAL = Regex(POOL_ROOT_UNREAD * "set investment_closure = :fixed or \
    :returns, household = :propensity, or unstable_pool = :warn to run it unchecked\$")
const POOL_ROOT_UNREAD_WARN = Regex(POOL_ROOT_UNREAD * "unstable_pool = :warn runs it \
    unchecked\$")

# goods no eta_table entry matches, whose income elasticity is then 1
const LES_UNMATCHED =
    r"^les: no eta_table entry matches \d+ of \d+ goods \(.+\), so their income elasticity is 1\.0; pass eta_table keyed on their labels$"
"`load_data(path; les = true, kw...)`, its notice of the goods eta_table misses asserted."
les_data(path; kw...) = test_warns(() -> load_data(path; les = true, kw...), LES_UNMATCHED;
                                   allow = LOAD_NOTES)

# the Muellbauer rule, for tests of its own mechanisms or of levels set under it
ruleopts(; kw...) = ModelOptions(; household = :rule, kw...)

"Growth of the pool's investment scale over periods from:from+n-1, its saving moved by δ at one."
function pool_growth(mm, dyn, n; δ = 1e-6, from = 2)
    dy = DynOptions(; _unshocked(dyn)..., n_periods = from + n - 1,
                    investment_scale_growth_cap = nothing)
    cs = _copies(mm, [dy, dy])
    p = only(findall(cs[1].pool_live))
    foreach(c -> _period!(c, 1), cs)
    c = cs[2]
    for ri in 1:c.R
        c.pool_of(ri) == p && (c.inv_regional || c.member[ri]) && (c.sav_r[c.Rg[ri]] *= 1 + δ)
    end
    dv = map(2:(from + n - 1)) do t
        foreach(c -> _period!(c, t), cs)
        cs[2].inv_scale[p] - cs[1].inv_scale[p]
    end[(from - 1):end]
    # the ratios' Aitken limit, past the decaying mode
    r = dv[2:end] ./ dv[1:(end - 1)]
    a, b = r[end] - r[end - 1], r[end - 1] - r[end - 2]
    return r[end] - a^2 / (a - b)
end
# RoW purchases per region at the last solve
rowx(mm) = (ex = row_exports(mm);
            [sum(value(ex[mm.d.sectors[j]]) for j in sectors_in(mm.d, r)
                 if haskey(ex, mm.d.sectors[j]); init = 0.0) for r in eachindex(mm.d.regions)])

"Each government's net nominal outlay, and the scaled rule plus spent duty that hold it."
function gov_outlay(mm)
    M, d = mm.m, mm.d
    has(k) = haskey(MPSGE.object_dict(M), k)
    anc = has(:ANC) ? value(M[:ANC]) : 1.0
    if mm.opts.public_agents === :regional
        g = public_budgets(d, mm.opts).g
        rel(ri) = sum(value(_pdv(mm, i, ri)) * -d.gov_r[i, ri]
                      for i in eachindex(d.sectors) if d.gov_r[i, ri] < 0; init = 0.0)
        out = [value(M[:PG][r]) * value(M[:GA][r]) * g[ri] - rel(ri)
               for (ri, r) in enumerate(d.regions)]
        return out, [anc * value(M[:GRULE][r]) + (has(:GSPD) ? value(M[:GSPD][r]) : 0.0)
                     for r in d.regions]
    end
    gv = vec(sum(d.gov_r, dims = 2))
    out = value(M[:PG]) * value(M[:GA]) * national_budgets(d).g -
          sum(value(M[:PD][d.sectors[i]]) * -x for (i, x) in enumerate(gv) if x < 0; init = 0.0)
    return [out], [anc * value(M[:GRULE]) + (has(:GSPD) ? value(M[:GSPD]) : 0.0)]
end

"Copy fixture `name` to a temp file, metadata by `f!` and table by `frame!`, returning the path."
function fixture_with(name, f!; frame! = df -> nothing)
    tb = Arrow.Table(datadir(name) * ".arrow")
    md = Dict{String,String}(String(k) => String(v) for (k, v) in Arrow.getmetadata(tb))
    f!(md)
    df = DataFrame(tb; copycols = true)
    frame!(df)
    fx = joinpath(mktempdir(), "$(name)_edited.arrow")
    Arrow.write(fx, df; metadata = md)
    return fx
end

# mechanism tests opt out of the anchor guard; its own testset uses DynOptions directly
dynoff(; anchor = :off, kw...) = DynOptions(; anchor, kw...)

"Horizons at which `_measurements` reads `m` again; a run's copies prefix longer ones."
function measured_horizons(m, T0; own = false)
    own && m.nfa !== nothing && return T -> T == T0
    s = m.steer
    s === nothing && return T -> (T >= 2) == (T0 >= 2)
    L = length(s.err)
    # a search stopped on lags L and L + 1 stops alike once lag L is read
    return T -> T == T0 || L <= T0 - 3 && T >= L + 2
end

# the settings every foreign-stock probe sets for itself
const MAP_SET = (:report_detail, :nfa_feedback, :nfa_rate_weights, :nfa_rate_map, :nfa0,
                 :nfa_feedback_speed, :nfa_target_speed, :debt0)
const MAPS = Any[]
"The foreign stocks' maps `_measured_speeds` reads, once per fixture and the settings they read."
function cached_maps(mm, dyn)
    imp = dyn.nfa_rate_map === :impact
    key = _unshocked(dyn)
    key[:measurement_paths], key[:measurement_hold] = dyn.measurement_paths, dyn.measurement_hold
    foreach(f -> delete!(key, f), imp ? (MAP_SET..., :n_periods) : MAP_SET)
    key[:nfa_rate_map] = dyn.nfa_rate_map
    for (d, o, k, m) in MAPS
        d === mm.d && _same_opts(o, mm.opts) && isequal(k, key) && return m
    end
    m = imp ? _nfa_maps(mm, dyn) : _nfa_lags(mm, dyn)
    push!(MAPS, (mm.d, mm.opts, key, m))
    return m
end

const MEASURED = Any[]
"`_measurements` on a model fresh from `build`, read once per fixture and settings."
function cached_measurement(mm, dyn)
    key = _unshocked(dyn)
    key[:measurement_paths], key[:measurement_hold] = dyn.measurement_paths, dyn.measurement_hold
    T = pop!(key, :n_periods)
    # settings the measurements set for themselves
    key[:report_detail], key[:debt0] = DynOptions().report_detail, 0.0
    key[:sector_accounts], key[:energy_goods] = false, nothing
    key[:debt_feedback] = debt_feedback_of(mm.opts, dyn)
    _nfa_measured(mm.opts, dyn) || (key[:debt_interest] = 0.0)
    _steer_measured(mm.opts, dyn) || (key[:nfa0] = 0.0)
    for (d, o, k, reads, m) in MEASURED
        d === mm.d && _same_opts(o, mm.opts) && isequal(k, key) && reads(T) && return m
    end
    one = zero_sum(mm.d, mm.opts) && length(mm.d.regions) < 2
    m = _measurements(mm, dyn; maps = _nfa_measured(mm.opts, dyn) && !one ?
                                      cached_maps(mm, dyn) : nothing)
    push!(MEASURED, (mm.d, mm.opts, key,
                     measured_horizons(m, T; own = key[:nfa_rate_map] === :own), m))
    return m
end
run_cached(mm, dyn) = run_dynamics(mm, dyn; measured = cached_measurement(mm, dyn))

"A run of `dyn` from the cached measurement, its carrier kept."
function steered(mm, dyn)
    dc = _start_run(mm, dyn; measured = cached_measurement(mm, dyn))
    for t in 1:dyn.n_periods
        _period!(dc, t) || break
    end
    @test nrow(dc.agg) == dyn.n_periods
    return dc
end

"Each agent's gap against the twin, a column a period from 2, and its stocks."
function steer_gaps(dc)
    n, R = length(dc.debt), length(dc.d.regions)
    Ds = reshape(dc.reg.debt, R, :)[1:n, :]
    Dt = reshape(dc.steer_twin[].reg.debt, R, :)[1:n, :]
    return reduce(hcat, [abs.(Ds[:, t] .- Dt[:, t] .+ dc.steer_th .* Ds[:, t - 1])
                         for t in 2:size(Ds, 2)]), Ds
end

"Each agent's gap over its tolerance, a column a period from 2."
gap_ratio(dc) = first(steer_gaps(dc)) ./ dc.steer_tol

"Whether every gap lies within tolerance and the noise read."
within(dc) = all(gap_ratio(dc) .<=
                 1 .+ permutedims(replace(dc.stat.steer_noise[2:end], NaN => 0.0)))

"Each agent's largest gap over its own largest stock."
steer_miss(dc) = ((E, Ds) = steer_gaps(dc); vec(maximum(E; dims = 2) ./ maximum(abs, Ds; dims = 2)))

"Root of the foreign stocks' own recursion at the rates in force, read on copies of a run."
function own_root(dc)
    d, opts, T, s = dc.d, dc.mm.opts, dc.dyn.n_periods, nrow(dc.agg)
    R = length(d.regions)
    zs = zero_sum(d, opts)
    n = zs ? R - 1 : R
    V = [(v = zeros(R); v[j] = 1.0; zs && (v[j < R ? R : 1] = -1.0); v) for j in 1:n]
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* d.bhi_r[1:n]
    cs = [deepcopy(dc) for _ in 1:(2n + 2)]
    foreach(c -> c.nfa_update[] = false, cs)
    for j in 1:n
        cs[1 + j].nfa .+= h[j] .* V[j]
        cs[1 + n + j].nfa .+= 2 * h[j] .* V[j]
    end
    _displace_starts!(cs[end].M)
    P1 = reduce(hcat, [h[j] .* V[j][1:n] for j in 1:n])
    x0 = [zeros(n) P1 2 .* P1 zeros(n)]
    lags(D, x) = _own_lags(D, x, n)
    for t in (s + 1):T
        _step!(cs, t, "the foreign stocks' own root", "read it earlier")
        t >= s + 2 || continue
        # each copy's stocks from period s, its opening probe added to the run's record there
        F = [reshape(c.reg.nfa, R, :)[1:n, s:t] .+ [x0[:, i] zeros(n, t - s)]
             for (i, c) in enumerate(cs)]
        D = reduce(hcat, [vec(F[i] .- F[1]) for i in 2:length(cs)])
        A, A2 = lags(D[:, 1:n], h), lags(D[:, (n + 1):(2n)], 2 .* h)
        An = lags(D[:, 1:n] .+ D[:, end], h)
        st = _settled(A, A2, _lag_errors(A, A2, An), t, T)
        st === nothing || return maximum(abs, eigvals(_companion(A[1:st[1]])))
    end
end

"Root moduli of the period map, a matrix-pencil fit of the regional stock paths over `w`."
function period_roots(res; w = 6:40, cols = (:capital, :debt, :nfa))
    rg, ys = res.regional, Vector{Float64}[]
    for r in unique(rg.region), c in cols
        x = rg[rg.region .== r, c]
        y = (c === :capital ? x .- x[1] : [0.0; diff(x)])[w]
        maximum(abs, y) > 0 && push!(ys, y ./ maximum(abs, y))
    end
    L = length(w) ÷ 2
    F = svd(reduce(vcat, [permutedims(y[i:(i + L)]) for y in ys for i in 1:(length(y) - L)]))
    # :current noise reaches 7e-5 of the largest mode; readings hold from 2e-5 to 3e-4
    M = count(>(1e-4 * F.S[1]), F.S)
    M <= L ÷ 2 || error("period_roots: $M modes on a pencil of $L, so a channel is noise")
    V = F.V[:, 1:M]
    return sort(abs.(eigvals(pinv(V[1:L, :]) * V[2:(L + 1), :])); rev = true)
end
dominant_root(res; kw...) = first(period_roots(res; kw...))

"Dominant root after `phil` over 40 periods under capital_accum, and the stock path."
function capital_root(d, mo; phil = (s, t) -> t == 3 ? 1.02 : 1.0, T = 40, kw...)
    res = run_dynamics(build(d, mo), DynOptions(; n_periods = T, capital_accum = true, phil,
                                                report_detail = :extended, kw...))
    K = reshape(res.regional.capital, length(d.regions), :)
    return (size(K, 2) < 40 ? NaN : dominant_root(res)), K, res
end

"Agent H's receipts in the solve on the taxes whose rate reads a carbon price or a free permit."
function carbon_receipts(M, H)
    priced = r"\b(ETSP|CTAX|CFUEL|CHHP|FREEP|RFD|FREE)\b"
    tot = 0.0
    for S in MPSGE.production_sectors(M), N in MPSGE.taxes(S, H), t in MPSGE.taxes(N)
        MPSGE.tax_agent(t) == H && occursin(priced, string(MPSGE.tax(t))) || continue
        tot -= _value(compensated_demand(N; depth = 0) * N.netput_sign * MPSGE.tax(t) *
                      MPSGE.get_variable(S) * MPSGE.get_variable(MPSGE.commodity(N)))
    end
    return tot
end
