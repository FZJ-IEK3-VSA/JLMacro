# Validation suite: runtests.jl [--calibration | --all | --workers | file ...]; none: the model.

using Test

# each process's files, longest first by time alone, each group 600 s alone at most
const TEST_GROUPS = [["calibration", "steer_cases"], ["dynamics", "external"], ["growth"],
                     ["sector_accounts"], ["carbon", "armington", "smoke", "data_fallbacks"],
                     ["growth_check_laws"], ["foreign_stock", "parameters"], ["growth_triples"],
                     ["coupled_roots"], ["fiscal"], ["growth_check"],
                     ["measurement_baseline_steer"], ["household", "drivers"], ["stock_rules"],
                     ["labour"], ["debt_steer"], ["growth_sites"], ["measurement_baseline"],
                     ["demand_shifters"], ["carbon_allocation"], ["share_shifters"],
                     ["anchor_default"], ["sector_accounts_resource"], ["carbon_segments"],
                     ["emission_factors"], ["resource"], ["mpsge_internals", "sector_split"]]
# the calibration's files, in calibration/test: --calibration or --all, balanced alike
const CALIBRATION_GROUPS = [["baseline_forward_refund"], ["baseline_forward_fits"],
                            ["baseline_fit_kinks"], ["baseline_forward_mix"],
                            ["baseline_fit_growth_cap"], ["baseline_forward_cap_fits"],
                            ["baseline_forward"], ["baseline_forward_caps"],
                            ["baseline_sequential_rate"], ["baseline_fit_accept"],
                            ["baseline_fit_cases"], ["baseline_fit_cells"],
                            ["baseline_sequential_more"], ["baseline_fit_scale"], ["baseline"],
                            ["parameters_fit", "baseline_lsq"], ["baseline_fit"],
                            ["baseline_fit_loops"], ["baseline_diag"], ["baseline_draws"],
                            ["baseline_fit_frame"], ["baseline_scenarios"], ["baseline_mc"],
                            ["baseline_mc_cases"], ["baseline_mc_closures"], ["baseline_share"],
                            ["baseline_emission"], ["baseline_additive"], ["baseline_taste"],
                            ["baseline_presets"], ["baseline_policy"], ["baseline_policy_more"],
                            ["baseline_distributed"], ["baseline_distributed_more"],
                            ["baseline_distributed_seq"], ["baseline_distributed_draws"],
                            ["baseline_sequential"], ["baseline_sequential_use"],
                            ["baseline_draws_sequential"], ["baseline_noise"],
                            ["baseline_history"], ["baseline_history_fit"],
                            ["baseline_history_origin"], ["baseline_permit_kink"],
                            ["baseline_forward_fuel"], ["resource_fit"],
                            ["carbon_fit", "carbon_allocation_fit"],
                            ["carbon_segments_fit", "dynamics_fit"], ["measurement_baseline_fit"]]
const TEST_FILES = reduce(vcat, TEST_GROUPS)
const CALIBRATION_TESTS = reduce(vcat, CALIBRATION_GROUPS)
# groups of either folder run only when named, each in a process of its own: runtests.jl growth_big
const EXTRA_GROUPS = [["growth_big"], ["baseline_presets_big"], ["baseline_forward_big"],
                      ["baseline_forward_big_cap"], ["baseline_forward_big_refund"],
                      ["baseline_forward_big_noise"], ["growth_triples_all"]]
const EXTRA_FILES = reduce(vcat, EXTRA_GROUPS)
# files with blocks on real workers, which only --workers runs, one file at a time with them on
const WORKER_FILES = ["baseline_distributed", "baseline_distributed_more",
                      "baseline_distributed_seq", "baseline_distributed_draws", "baseline_mc",
                      "drivers"]
const WORKER_SWITCH = "JLMACRO_TEST_DISTRIBUTED"

worker_mode = get(ARGS, 1, "") == "--workers"
worker_mode && length(ARGS) > 1 &&
    error("--workers takes no file: it runs $(join(WORKER_FILES, ", ")), one at a time")
grouped = get(ARGS, 1, "") == "--group"
calibration_mode, all_mode = get(ARGS, 1, "") == "--calibration", get(ARGS, 1, "") == "--all"
(calibration_mode || all_mode) && length(ARGS) > 1 && error("$(ARGS[1]) takes no file")
selected = worker_mode ? WORKER_FILES : calibration_mode ? CALIBRATION_TESTS :
           all_mode ? [TEST_FILES; CALIBRATION_TESTS] :
           isempty(ARGS) ? TEST_FILES : unique(ARGS[(1 + grouped):end])
for f in selected
    f in TEST_FILES || f in CALIBRATION_TESTS || f in EXTRA_FILES ||
        error("unknown test file $f; pick from \
            $(join([TEST_FILES; CALIBRATION_TESTS; EXTRA_FILES], ", "))")
end

const CALIBRATION_TEST = joinpath(dirname(@__DIR__), "calibration", "test")
"Path of test file or setup `f`: in test/ if there, else in calibration/test/."
test_path(f) = (p = joinpath(@__DIR__, "$f.jl");
                 isfile(p) ? p : joinpath(CALIBRATION_TEST, "$f.jl"))

"The setup files test file `f` includes, and those they include."
function setups(f, found = Set{String}())
    for m in eachmatch(r"\"(\w+_setup)\.jl\"", read(test_path(f), String))
        m[1] in found || (push!(found, m[1]); setups(m[1], found))
    end
    return found
end
"Refuse two files of one process that share a setup: the later skips it and the notices it logs."
function one_process(fs)
    for (i, a) in enumerate(fs), b in fs[(i + 1):end]
        s = intersect(setups(a), setups(b))
        isempty(s) || error("$a and $b share $(join(sort!(collect(s)), ", ")), which the later \
            of them skips in one process, and with it the notices on its load that its log check \
            expects; run them in processes of their own")
    end
end
foreach(one_process, [TEST_GROUPS; CALIBRATION_GROUPS; EXTRA_GROUPS])
grouped && one_process(selected)

const COUNTS = r"^(\S+): (\d+) of (\d+) passed in (\d+) s$"m
# the longest measured seconds: a default or calibration group's under load, then a named one's
const LONGEST_ALONE = 425.0
const LONGEST_NAMED = 4702.0   # baseline_forward_big_refund
# a group's time in a parallel run over its time alone, as measured
const LOAD_FACTOR = 1.2
# the longest time of a file of WORKER_FILES with workers on, which run one at a time
const LONGEST_WORKERS = 563.0
"Seconds past which group g has hung: 2.5 times its kind's longest time in its kind of run."
hang_limit(g) = 2.5 * (worker_mode ? LONGEST_WORKERS :
                       LOAD_FACTOR * (g in EXTRA_GROUPS ? LONGEST_NAMED : LONGEST_ALONE))

# a default or calibration group's time alone at most, as their tables are balanced
const TARGET_ALONE = 600.0

"The command that runs group g in a process of its own, workers switched on in worker mode."
function group_cmd(g)
    c = `$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) --group $g`
    return worker_mode ? addenv(c, WORKER_SWITCH => "1") : c
end

"Wait for group g's process p, telling at half its limit and stopping it at the limit."
function watch(p, g)
    lim = hang_limit(g)
    # past half the limit a group is slower than any measured, so creep shows before a kill
    timedwait(() -> process_exited(p), lim / 2) === :ok ||
        println(join(g, ", "), ": still running at ", round(Int, lim / 2),
                " s, half the limit at which it is stopped as hung")
    if timedwait(() -> process_exited(p), lim / 2) !== :ok
        kill(p)
        println(join(g, ", "), ": stopped as hung at ", round(Int, lim), " s")
    end
    return wait(p)
end

"Group g's wall time w, marked where a balanced group passes the target under load factor k."
function wall_line(g, w, k)
    over = (g in TEST_GROUPS || g in CALIBRATION_GROUPS) && w > k * TARGET_ALONE
    return string(join(g, ", "), ": wall time ", round(Int, w), " s",
                  over ? ", over the target of $(round(Int, TARGET_ALONE)) s alone" : "")
end

if length(selected) == 1 && !grouped
    # a process of its own, its kind's limit as in a parallel run, its streams this process's
    let t = time(), p = run(pipeline(ignorestatus(group_cmd(selected)); stdout, stderr);
                            wait = false)
        watch(p, selected)
        println(wall_line(selected, time() - t, 1.0))
        success(p) || exit(1)
    end
elseif grouped
    let t = time(), bad = false
        include(joinpath(@__DIR__, "setup.jl"))
        # the calibration's sources only where a file tests them: the model's files run without
        any(f -> dirname(test_path(f)) == CALIBRATION_TEST, selected) &&
            include(joinpath(ROOT, "calibration", "bootstrap.jl"))
        include(joinpath(@__DIR__, "known_logs.jl"))
        for f in selected
            n, m = try
                ts = @testset verbose = true "$f" begin
                    check_file_logs(() -> include(test_path(f)), f)
                end
                c = Test.get_test_counts(ts)
                k = c.passes + c.cumulative_passes
                (k, k + c.broken + c.cumulative_broken)
            catch e
                e isa TestSetException || rethrow()
                bad = true
                (e.pass, e.pass + e.fail + e.error + e.broken)
            end
            # the other stream emptied first, so the count line lands whole on a line of its own
            flush(stderr)
            println("$f: $n of $m passed in $(round(Int, time() - t)) s")
            flush(stdout)
            t = time()
        end
        bad && exit(1)
    end
else
    t0 = time()
    # the memory free at launch, over a child's peak, less what stays for the parent and the system
    slots = Base.Semaphore(clamp(floor(Int, (Sys.free_memory() - 2e9) / 4.4e9), 1,
                                 Sys.CPU_THREADS))
    worker_mode && (slots = Base.Semaphore(1))
    # appended, so the two streams share the file's end and neither overwrites the other
    child(g, log) = pipeline(ignorestatus(group_cmd(g)); stdout = log, stderr = log, append = true)
    tally = Dict{String,Tuple{Int,Int}}()
    failed = String[]
    groups = worker_mode ? [[f] for f in WORKER_FILES] :
             filter(!isempty, [filter(in(selected), g)
                               for g in [TEST_GROUPS; CALIBRATION_GROUPS; EXTRA_GROUPS]])
    @sync for g in groups
        @async Base.acquire(slots) do
            t, log = time(), tempname()
            p = run(child(g, log); wait = false)
            watch(p, g)
            out = read(log, String)
            ms = Dict(m[1] => m for m in eachmatch(COUNTS, out))
            bad = [!haskey(ms, f) || !success(p) && ms[f][2] != ms[f][3] for f in g]
            # a failed group with no file to blame fails all of them
            success(p) || any(bad) || fill!(bad, true)
            any(bad) && print(out)
            for (f, b) in zip(g, bad)
                m = get(ms, f, nothing)
                tally[f] = m === nothing ? (0, 0) : (parse(Int, m[2]), parse(Int, m[3]))
                b && push!(failed, f)
                s = m === nothing ? round(Int, time() - t) : m[4]
                println(rpad(f, 14), b ? "FAILED " : "passed ", lpad(tally[f][1], 5), " of ",
                        lpad(tally[f][2], 5), " in ", s, " s")
            end
            # a group running alone is timed alone
            println(wall_line(g, time() - t, worker_mode ? Inf : length(groups) == 1 ? 1.0 :
                                                                 LOAD_FACTOR))
        end
    end
    np, nt = sum(first, values(tally)), sum(last, values(tally))
    println("total: $np of $nt passed in $(length(selected)) files, wall time ",
            round(Int, time() - t0), " s")
    isempty(failed) || (println("failed: ", join(failed, ", ")); exit(1))
end
