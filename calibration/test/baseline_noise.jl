@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# a column's noise and its steps, the polish advised; sectors the forward targets cannot see

"A usable evaluation reading y."
nz_fe(y) = FitEval(y, true, nothing, "")

"A column of slope one, a cubic term c and noise of sd s, differenced from 0 at 1e-4."
function nz_col(s, c, seed; tol = 1e-3)
    f(q) = nz_fe([q[1] + c * q[1]^3 + s * randn(MersenneTwister(hash((q[1], seed))))])
    return _fd_jacobian(f, [0.0], f([0.0]), [1e-4]; central = false, hmin = [1e-12],
                        scale = [1.0], noise = true, halvings = 3, growth = 10.0, noise_tol = tol)
end

@testset "the step where a column's fitted noise and truncation sum least" begin
    hs, a, b = [1e-4, 1e-3, 1e-2], 2e-6, 40.0
    ns = a ./ hs .+ b .* hs .^ 2
    # least at (a / 2b)^(1/3) = 2.92e-3, where the sum is 1.03e-3
    @test _fd_aim(hs, ns, 2e-3) ≈ cbrt(a / 2b) rtol = 1e-10
    @test _fd_aim(hs, ns, 1e-3) === nothing
    # no least noise between a shorter and a longer step: none
    @test _fd_aim(hs, a ./ hs, 1.0) === nothing && _fd_aim(hs[1:2], ns[1:2], 1.0) === nothing
    # noisy at h, 10h, 100h (medians at the last two), clean between: 0.0156, 1.1e-3, 1.8e-3, 7.7e-5
    J, cols, nev = nz_col(5e-7, 3.0, 4)
    st = only(cols.steps_tried)
    @test st[1:3] ≈ [1e-4, 1e-3, 1e-2] && 1e-3 < st[4] < 1e-2
    # three runs a stencil, four stencils more at the two steps within the band
    @test nev == 1 + 2 + 2 * (1 + 2 + 3 * length(NOISE_SCALES)) + 3
    @test all(>(1e-3), only(cols.noise_tried)[1:3]) && cols.noise[1] < 1e-3
    @test cols.status == [:ok] && cols.step == [st[4]] && abs(J[1] - 1) < 1e-3
    # noise still falling at 100h: no step between, the column stays noisy at its three
    J, cols, nev = nz_col(1e-5, 0.0, 1)
    @test cols.status == [:noisy] && length(only(cols.steps_tried)) == 3 &&
          nev == 3 * 3 + 2 * 3 * length(NOISE_SCALES)
    @test issorted(only(cols.noise_tried); rev = true)
end

"A Student t draw of 3 degrees of freedom from x and seed."
nz_t3(x, seed) = (r = MersenneTwister(hash((x, seed))); randn(r) / sqrt(sum(abs2, randn(r, 3)) / 3))

"A column's noise at 1e-4 under noise_tol 1e-3, one sample or by the band, its runs."
function nz_read(s, seed; tol = nothing)
    n = Ref(0)
    ev(k, h) = (n[] += 1; (nz_fe([k * h + s * nz_t3(k * h, seed)]), abs(k * h)))
    return _fd_noise(ev, [s * nz_t3(0.0, seed)], e -> true, 1e-4, [1.0], [1.0]; tol), n[]
end

@testset "heavy-tailed noise near noise_tol: judged on the median of five samples" begin
    noisy(s; tol) = count(seed -> first(first(nz_read(s, seed; tol))) > 1e-3, 1:200)
    # median sample 4.8e-4: noisy in 34 of 200 seeds by one sample, in 12 by the median
    @test noisy(2e-8; tol = nothing) == 34 && noisy(2e-8; tol = 1e-3) == 12
    # median sample 1.9e-3: noisy in 143 by one sample, in 174 by the median
    @test noisy(8e-8; tol = nothing) == 143 && noisy(8e-8; tol = 1e-3) == 174
end

"A column of slope one whose run at h is off by d: its stencil reads 2d / h."
function nz_edge(d, tol)
    n = Ref(0)
    ev(k, h) = (n[] += 1; (nz_fe([k * h + (k == 1 && h == 1e-4 ? d : 0.0)]), abs(k * h)))
    return _fd_noise(ev, [0.0], e -> true, 1e-4, [1.0], [1.0]; tol), n[]
end

@testset "the band: one sample outside it judges, inside it the median of five" begin
    tol, e = 1e-3, 1e-6
    r = 3 + 3 * length(NOISE_SCALES)
    # just above and below each edge; the further samples read 0, so does their median
    x = tol * NOISE_BAND
    (a, _), n = nz_edge(x * 1e-4 / 2 * (1 + e), tol)
    (b, _), m = nz_edge(x * 1e-4 / 2 * (1 - e), tol)
    @test n == 3 && isapprox(a, x * (1 + e); rtol = 1e-9)
    @test m == r && b == 0
    x = tol / NOISE_BAND
    (a, _), n = nz_edge(x * 1e-4 / 2 * (1 + e), tol)
    (b, _), m = nz_edge(x * 1e-4 / 2 * (1 - e), tol)
    @test n == r && a == 0
    @test m == 3 && isapprox(b, x * (1 - e); rtol = 1e-9)
    # a clean column clear of the band: the same runs and readings as one sample alone
    f(q) = nz_fe([q[1] + q[1]^2])
    a = _fd_jacobian(f, [0.3], f([0.3]), [1e-5]; central = false, hmin = [1e-12],
                     scale = [1.0], noise = true, halvings = 3, growth = 10.0, noise_tol = 1e-3)
    b = _fd_jacobian(f, [0.3], f([0.3]), [1e-5]; central = false, hmin = [1e-12],
                     scale = [1.0], noise = true, halvings = 3, growth = 10.0, noise_tol = Inf)
    @test a[1] == b[1] && a[3] == b[3] == 3 && isequal(a[2], b[2])
end

"A column of slope one, noise sd s, under a prior of slope w."
function nz_prior(s, w)
    f(q) = nz_fe([q[1] + s * nz_t3(q[1], 7)])
    return _fd_jacobian(f, [0.0], f([0.0]), [1e-4]; central = false, hmin = [1e-12],
                        scale = [1.0], noise = true, halvings = 3, growth = 10.0, noise_tol = 1e-3,
                        prior = [w])
end

@testset "a column its prior outweighs: its noise judged over the prior's slope" begin
    # a prior lighter than the slope: a longer step
    for w in (0.0, 1.0)
        J, cols, nev = nz_prior(1e-6, w)
        @test only(cols.steps_tried)[1] == 1e-4 && length(only(cols.steps_tried)) > 1
        @test only(cols.noise_tried)[1] > 1e-2
    end
    # a prior 100 times the slope: resolved at 1e-4
    J, cols, nev = nz_prior(1e-6, 100.0)
    @test cols.step == [1e-4] && cols.status == [:ok] && nev == 3 + 3 * length(NOISE_SCALES)
    @test 1e-4 < only(cols.noise) < 1e-3
    J, cols, _ = nz_prior(1e-4, 100.0)
    @test only(cols.noise_tried)[1] > 1e-3
end

const NZ_D = load_data(datadir("example_small"))
const NZ_B, NZ_SK = NZ_D.regions[2], NZ_D.skills[1]
const NZ_MM = build(NZ_D, ModelOptions(skills = true, baseline_scale = true))
const NZ_DYN = dynoff(n_periods = 4)

"A pseudo-random number in [-1, 1] from x."
nz_hash(x) = (y = sin(x) * 43758.5453; 2 * (y - floor(y)) - 1)

"Region B's labour scale with noise of 1e-7 drawn from its period-2 value."
function nz_noisy(res)
    s = res.skill
    l = s.labour_scale[(s.region .== NZ_B) .& (s.skill .== NZ_SK)]
    return [l[t] + 1e-7 * nz_hash(1e9 * log(l[2]) + t) for t in eachindex(l)]
end

const NZ_INS = [Instrument(driver = :lref, region = NZ_B, across = :common, prior_sd = 1.0)]
const NZ_TG = [Target(readout = readout(nz_noisy, "noisy scale"), periods = 2:4,
                      values = exp.(0.02 .* (1:3)))]

@testset "polish_tol advised only below the value in force and above the noise's rounding" begin
    sp = BaselineSpec(instruments = NZ_INS, targets = NZ_TG, uncertainty = :none)
    # twice the rounding floor, where the polishes measured stop stalling
    fl = round(2 * _round_floor(first(_largest_run(NZ_MM, NZ_DYN))), RoundUp; sigdigits = 2)
    cx(x) = _bf_context(baseline_design(sp, NZ_MM, NZ_DYN), NZ_MM, _with(NZ_DYN; polish_tol = x))
    pol(x) = _bf_polish(cx(x), [0.0])
    # a polish_tol at or under the floor is not advised down to it
    @test pol(nothing) == ", or set polish_tol down to $fl" == pol(4fl)
    @test pol(fl) == "" && !occursin("down", pol(fl / 2) * pol(fl / 1e3))
    # a fit whose runs go without the user's, under the floor, advises it up to the floor
    @test _bf_polish(_with(cx(nothing), (; under = true)), [0.0]) ==
          ", or raise polish_tol to $fl"
    ds = baseline_design(sp, NZ_MM, NZ_DYN)
    # paths lifting the largest value 2.5 times put the floor over a polish_tol the start keeps
    y = _with(NZ_DYN; polish_tol = 1.2fl)
    lift = _with(y; scale = (r, t) -> t == 1 ? 1.0 : 2.5)
    dn = baseline_design(_bs_spec(sp; frame = :none), NZ_MM, lift)
    fu = round(2.5 * 2 * _round_floor(first(_largest_run(NZ_MM, NZ_DYN))), RoundUp; sigdigits = 2)
    @test !_bf_under(NZ_MM, y) && pol(1.2fl) == "" && _bf_under(NZ_MM, lift)
    @test _bf_polish(_bf_context(dn, NZ_MM, lift), [0.0]) ==
          ", or raise polish_tol to $fu, the least its floor at the solution leaves"
    row(e) = (; parameter = only(ds.names), status = :noisy, noise = 1.0, steps_tried = [1e-5],
              noise_tried = [1.0], step = 1e-5, entry_noise = e)
    v = ds.targets.value
    # noise sd at most the rounding of a target value: no polish lowers it
    quiet = ZERO_ROUNDING .* abs.(v) .* STENCIL_MEDIAN ./ 1e-5
    msg(e) = only(_bf_unresolved(ds, DataFrame([row(e)]), 1e-3; pol = ", or polish"))
    @test !occursin("or polish", msg(quiet ./ 2)) && occursin("or polish", msg(2 .* quiet))
end

@testset "a step resolved past the base step: carried to the solution, the level read at base" begin
    sp = BaselineSpec(instruments = NZ_INS, targets = NZ_TG, uncertainty = :none)
    f = fit_baseline(sp, NZ_MM, NZ_DYN)
    @test f.status === :converged && f.met && abs(f.p[1] - 0.02) < 1e-7
    # measured: noise over slope 5.2e-3 at 1e-5, 5.1e-4 at 1e-4; 7.9e-4 at 1e-4 at the solution
    sc = f.start_columns
    @test only(sc.steps_tried) == [1e-5, 1e-4] && sc.status == [:ok]
    @test f.columns.step == sc.step == [1e-4] && f.columns.noise[1] < 1e-3
    # the readouts' noise at the solution is the stencil's at the base step there
    ds = f.design
    c = _bf_context(ds, NZ_MM, NZ_DYN)
    hb = only(first(_bf_steps(c, _bf_cells(ds, NZ_MM), f.p)))
    ev(k, s) = (first(_bf_eval(c, f.p .+ k * s, nothing)), abs(k * s))
    en = last(_fd_noise(ev, f.targets.fitted, e -> e.ok, hb, f.jacobian[:, 1], c.sd))
    @test hb == 1e-5 && isapprox(f.columns.entry_noise[1] .* 1e-4, en .* hb; rtol = 1e-12)
    @test f.noise.solution == _fd_level(f.columns, 3)
end

@testset "a fit whose prior outweighs its noisy column: resolved at the base step" begin
    tg = [Target(readout = readout(nz_noisy, "noisy scale"), periods = 2:4,
                 values = exp.(0.02 .* (1:3)), sd = 0.1)]
    fit(psd; kw...) = fit_baseline(BaselineSpec(; instruments = [Instrument(driver = :lref,
                                                                         region = NZ_B,
                                                                         across = :common,
                                                                         prior_sd = psd)],
                                                targets = tg, uncertainty = :none, kw...),
                                   NZ_MM, NZ_DYN)
    f, g, h = fit(1e-3), fit(100.0), fit(1e-3; noise_over = :targets)
    @test f.status === g.status === h.status === :converged
    @test only(f.start_columns.steps_tried) == [1e-5] && f.columns.step == [1e-5]
    @test only(g.start_columns.steps_tried) == [1e-5, 1e-4] && g.columns.step == [1e-4]
    # judged by the data alone, the prior's column steps on as the light prior's does
    @test only(h.start_columns.steps_tried) == [1e-5, 1e-4] && h.columns.step == [1e-4]
end

"The refusal message of f, or nothing."
nz_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"Region B's labour scale, period 3 noisy by 1e-6 drawn from its period-2 value."
function nz_late(res)
    s = res.skill
    l = s.labour_scale[(s.region .== NZ_B) .& (s.skill .== NZ_SK)]
    return [l[t] + (t == 3) * 1e-6 * nz_hash(1e9 * log(l[2])) for t in eachindex(l)]
end

@testset "a sequential fit: a column noisy in the full Jacobian falls short as in the joint" begin
    ins = [Instrument(driver = :lref, region = NZ_B, across = :common, profile = :free,
                      prior_sd = 1.0)]
    tg = [Target(readout = readout(nz_late, "late noise"), periods = 2:3,
                 values = exp.(0.02 .* (1:2)))]
    sp(om, sj) = BaselineSpec(instruments = ins, targets = tg, uncertainty = :none,
                              engine = :sequential, on_miss = om, sequential_jacobian = sj)
    nm = "lref #1, periods 2-2"
    # period 2's block reads it clean; the full Jacobian on period 3's noisy row: 0.0909
    txt = "parameter \"$nm\": its column's noise over its slope is ([\\d.e-]+) at steps 1.0e-5, \
        above noise_tol = 0.001 at the solution; raise step, " *
          "(or set polish_tol down to [\\d.e-]+, )?or target a readout the parameter moves more"
    f = test_warns(() -> fit_baseline(sp(:report, :full), NZ_MM, NZ_DYN),
                   Regex("^fit_baseline falls short: $txt\$"))
    @test f.status === :converged && all(isempty, f.blocks.shortfalls)
    @test f.columns.status[1] === :ok && f.columns.noise[1] > 1e-2
    @test f.start_columns.noise[1] < 1e-9
    @test length(f.shortfalls) == 1 && occursin(Regex("^$txt\$"), only(f.shortfalls))
    @test occursin(Regex("^fit_baseline falls short: $txt; or set on_miss = :report to keep the \
                          fit\$"), something(nz_msg(() -> fit_baseline(sp(:refuse, :full), NZ_MM,
                                                                        NZ_DYN)), ""))
    # blocks' own Jacobians only: the full one is not taken, nothing falls short
    @test isempty(fit_baseline(sp(:report, :blocks), NZ_MM, NZ_DYN).shortfalls)
end

# example_big's RegionC coal sector: gross output 0.148 against value added 7.39e5
const NZ_BD = load_data(datadir("example_big"))
const NZ_BM = build(NZ_BD, ModelOptions(; forward_options()...))
const NZ_COAL = "RegionC:Coal and crude oil"

@testset "forward_calibration: sectors under hard_sd of their region's value added held" begin
    g = ["RegionC" => 0.02]
    dy = forward_dyn(NZ_BM, dynoff(n_periods = 3); gdp = g)
    held = forward_calibration(NZ_BM, dy; gdp = g, uncertainty = :none)
    fit = forward_calibration(NZ_BM, dy; gdp = g, uncertainty = :none, small_sectors = :fitted)
    sec(sp) = reduce(vcat, [collect(i.sector) for i in sp.instruments])
    @test !(NZ_COAL in sec(held)) && NZ_COAL in sec(fit)
    @test setdiff(sec(fit), sec(held)) == [NZ_COAL]
    @test "forward_calibration: small_sectors = :held keeps the productivity of $NZ_COAL on its \
        path: its gross output is under hard_sd = 1.0e-6 of its region's value added; set \
        small_sectors = :fitted to fit it" in held.notes
    @test !any(startswith("forward_calibration: small_sectors = :held"), fit.notes)
    @test "forward_calibration: small_sectors = :fitted fits the productivity of $NZ_COAL, whose \
        gross output is under hard_sd = 1.0e-6 of its region's value added: " * "it barely \
        moves its region's product, and its column's noise is judged over its prior's slope too \
        under noise_over = :stacked; " * "under :targets it can read past noise_tol and the fit \
        fall short, which a larger step or noise_tol, or small_sectors = :held, avoids" in fit.notes
    @test !any(startswith("forward_calibration: small_sectors = :fitted"), held.notes)
    # a looser hard_sd holds more, the share it sets read against value added
    j = findall(s -> NZ_BD.region_of[s] == 3, eachindex(NZ_BD.sectors))
    va = sum(NZ_BD.l0[j] .+ NZ_BD.kd0[j] .+ NZ_BD.tax0[j])
    w = sort(NZ_BD.x0[j] ./ va)
    loose = forward_calibration(NZ_BM, dy; gdp = g, uncertainty = :none,
                                hard_sd = (w[2] + w[3]) / 2)
    @test length(setdiff(sec(fit), sec(loose))) == 2
    @test_throws "small_sectors" forward_calibration(NZ_BM, dy; gdp = g, small_sectors = :some)
end
