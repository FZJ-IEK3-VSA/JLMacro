# Validation suite: julia --project=JLMacro JLMacro/test/runtests.jl [file ...], no arg runs all.

using Test

# the files each parallel process runs in turn, the longest process first
const TEST_GROUPS = [["foreign_stock", "parameters"], ["coupled_roots"], ["fiscal"],
                     ["calibration", "steer_cases"], ["dynamics", "external"],
                     ["household", "labour", "drivers"], ["debt_steer"],
                     ["carbon", "armington", "smoke"]]
const TEST_FILES = reduce(vcat, TEST_GROUPS)

grouped = get(ARGS, 1, "") == "--group"
selected = isempty(ARGS) ? TEST_FILES : unique(ARGS[(1 + grouped):end])
for f in selected
    f in TEST_FILES || error("unknown test file $f; pick from $(join(TEST_FILES, ", "))")
end

const COUNTS = r"^(\S+): (\d+) of (\d+) passed in (\d+) s$"m

if length(selected) == 1 && !grouped
    f = only(selected)
    include(joinpath(@__DIR__, "setup.jl"))
    include(joinpath(@__DIR__, "known_logs.jl"))
    try
        ts = @testset verbose = true "$f" begin
            check_file_logs(() -> include(joinpath(@__DIR__, "$f.jl")), f)
        end
        c = Test.get_test_counts(ts)
        n = c.passes + c.cumulative_passes
        println("$f: $n of $(n + c.broken + c.cumulative_broken) passed")
    catch e
        e isa TestSetException || rethrow()
        println("$f: $(e.pass) of $(e.pass + e.fail + e.error + e.broken) passed")
        exit(1)
    end
elseif grouped
    let t = time(), bad = false
        include(joinpath(@__DIR__, "setup.jl"))
        include(joinpath(@__DIR__, "known_logs.jl"))
        for f in selected
            n, m = try
                ts = @testset verbose = true "$f" begin
                    check_file_logs(() -> include(joinpath(@__DIR__, "$f.jl")), f)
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
    # the memory a child peaks at, and what stays free for the parent and the system
    slots = Base.Semaphore(clamp(floor(Int, (Sys.total_memory() - 2e9) / 4.4e9), 1,
                                 Sys.CPU_THREADS))
    # appended, so the two streams share the file's end and neither overwrites the other
    child(g, log) = pipeline(ignorestatus(`$(Base.julia_cmd()) --project=$(Base.active_project())
                                           $(@__FILE__) --group $g`);
                             stdout = log, stderr = log, append = true)
    tally = Dict{String,Tuple{Int,Int}}()
    failed = String[]
    @sync for g in filter(!isempty, [filter(in(selected), g) for g in TEST_GROUPS])
        @async Base.acquire(slots) do
            t, log = time(), tempname()
            p = run(child(g, log); wait = false)
            # a group past four times the longest group's time has hung
            timedwait(() -> process_exited(p), 1872.0) === :ok || kill(p)
            wait(p)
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
        end
    end
    np, nt = sum(first, values(tally)), sum(last, values(tally))
    println("total: $np of $nt passed in $(length(selected)) files, wall time ",
            round(Int, time() - t0), " s")
    isempty(failed) || (println("failed: ", join(failed, ", ")); exit(1))
end
