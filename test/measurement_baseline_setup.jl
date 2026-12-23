@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# the measurements on a marked baseline: the steer's return and the foreign rate
const MB_DP = load_data(datadir("example_small"))
const MB_DE = load_data(datadir("small_open"))
const MB_PAID = ModelOptions(public_agents = :regional, nfa_interest_incidence = :paid,
                             baseline_scale = true)
const MB_NF = (nfa_interest = 0.02, nfa_feedback = :consumption)

"Uniform growth framed on `dy`: population at n, productivity at a."
mb_uniform(mm, dy; n = 1.01, a = 1.015) =
    growth_frame(mm, _with(dy; lref = (r, t) -> n^(t - 1), phil = (s, t) -> a^(t - 1)))

"Unequal regional growth and sector-specific productivity framed on `dy`, scaled by k."
function mb_structural(mm, dy; k = 1.0)
    rs, ss = mm.d.regions, mm.d.sectors
    gl = Dict(r => 1 + k * [0.03, -0.005, 0.015][i] for (i, r) in enumerate(rs))
    ga = Dict(s => 1 + k * 0.012 * ((i % 5) - 1) for (i, s) in enumerate(ss))
    return growth_frame(mm, _with(dy; lref = (r, t) -> gl[r]^(t - 1),
                                  phil = (s, t) -> ga[s]^(t - 1)))
end

"The refusal message of f, or nothing."
mb_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end
mb_refuses(f, frag) = (m = mb_msg(f); m !== nothing && occursin(frag, m))

"Every frame of two runs equal, NaN to NaN."
mb_same(a, b) = all(isequal(getproperty(a, f), getproperty(b, f)) for f in keys(a))

"The steer's own-period return per agent from plain runs, each opening debt displaced by h/θ."
function mb_steer_return(mm, dy, h)
    pub = mm.opts.public_agents === :regional
    R, n = length(mm.d.regions), length(h)
    th = [_perreg(dy.debt_feedback_speed, i) for i in 1:n]
    pl = _with(dy; debt_steer_offset = :none, n_periods = 3)
    stock(res) = (x = reshape(res.regional.debt, R, :); pub ? x : x[1:1, :])
    B = stock(run_dynamics(deepcopy(mm), pl))
    return reduce(hcat, map(1:n) do k
        x = [i == k ? h[k] / th[k] : 0.0 for i in 1:n]
        D = stock(run_dynamics(deepcopy(mm), _with(pl; debt0 = pub ? x : x[1]))) .- B
        (D[:, 2] .- D[:, 1]) ./ h[k]
    end)
end

"Foreign stocks' own root at rates mu by plain runs displaced after t; `hold` the base's paths."
function mb_nfa_root(mm, dy, mu, K; t = 0, rates = fill(mu, t), hold = false)
    R = length(mm.d.regions)
    n = R - 1
    V = [(v = zeros(R); v[j] = 1.0; v[j < R ? R : 1] = -1.0; v) for j in 1:n]
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* mm.d.bhi_r[1:n]
    df = DynOptions()
    pl = _with(dy; nfa_feedback_speed = mu, n_periods = t + K + 1,
               nfa_rate_update = df.nfa_rate_update, measurement_paths = df.measurement_paths)
    c = hold ? _start_run(deepcopy(mm), pl; capital_path = Any[], debt_path = Vector{Float64}[]) :
        _start_run(deepcopy(mm), pl)
    for s in 1:t
        c.nfamu .= rates[s]
        _period!(c, s)
    end
    c.nfamu .= mu
    cs = [deepcopy(c) for _ in 0:n]
    # the displaced copies read the paths the base records
    for x in cs[2:end], f in (:capital_path, :debt_path)
        hold && (getfield(x, :vals)[f] = getfield(cs[1], :vals)[f])
    end
    # displaced off its path, the stock compounds, whatever the stock_path
    foreach(j -> cs[1 + j].nfa .+= h[j] .* V[j], 1:n)
    foreach(s -> foreach(x -> _period!(x, s), cs), (t + 1):(t + K + 1))
    D = _diffs(cs, rg -> vec(reshape(rg.nfa, R, :)[1:n, (t + 1):end]))
    return maximum(abs, eigvals(_companion(_own_lags(D, h, n)[1:K])))
end

"Realised roots less the fit's transient at rates mu from plain runs, displaced after t."
function mb_step_roots(mm, dy, mu, f; t = 0, rates = fill(mu, t))
    R = length(mm.d.regions)
    n = R - 1
    V = [(v = zeros(R); v[j] = 1.0; v[j < R ? R : 1] = -1.0; v) for j in 1:n]
    h = sqrt(PATH_DEFAULT_TOLERANCE) .* mm.d.bhi_r[1:n]
    df = DynOptions()
    pl = _with(dy; nfa_feedback_speed = mu, nfa_rate_update = df.nfa_rate_update,
               measurement_paths = df.measurement_paths)
    c = _start_run(deepcopy(mm), pl)
    for s in 1:t
        c.nfamu .= rates[s]
        _period!(c, s)
    end
    c.nfamu .= mu
    cs = [deepcopy(c) for _ in 0:n]
    foreach(j -> cs[1 + j].nfa .+= h[j] .* V[j], 1:n)
    foreach(s -> foreach(x -> _period!(x, s), cs), (t + 1):dy.n_periods)
    # after t, the displaced stock is the first column, as the fit's probes hold it
    P = [zeros(n) reduce(hcat, [h[j] .* V[j][1:n] for j in 1:n])]
    F = [t == 0 ? reshape(c.reg.nfa, R, :)[1:n, :] :
         reshape(c.reg.nfa, R, :)[1:n, t:end] .+ [P[:, i] zeros(n, dy.n_periods - t)]
         for (i, c) in enumerate(cs)]
    D = reduce(hcat, [vec(F[i] .- F[1]) for i in 2:(n + 1)])
    return _path_roots(D, h, n, f.comp(mu))
end

"Whether roots average the target within e and none lies further from it."
mb_within(r, f) = abs(sum(r) / length(r) - f.target) <= f.rerr &&
                  maximum(abs, r .- f.target) <= f.rerr
