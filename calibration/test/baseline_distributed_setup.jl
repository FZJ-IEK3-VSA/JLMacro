@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# evaluation = :distributed: the pair of a fit run serially and distributed, and their check
const DV_COST = DataFrame(case = String[], runs = Int[], serial = Float64[], ahead = Float64[])

"The refusal message of f, or nothing."
dv_msg(f) = try
    f(); nothing
catch e
    e isa Refusal || rethrow()
    e.msg
end

"A spec's fields on the way it runs, not what it fits."
const DV_WAYS = (:evaluation, :nworkers, :speculate, :worker_timeout)

"A fit's fields its way of running sets: its record and the periods its runs solved where made."
const DV_RAN = (:distributed, :period_solves)

"Equal bit for bit, closures by what they hold; a spec's or fit's way of running aside."
function dv_eq(a, b)
    a === b && return true
    typeof(a) == typeof(b) || return false
    a isa BaselineSpec && return all(f -> f in DV_WAYS || dv_eq(getfield(a, f), getfield(b, f)),
                                     fieldnames(BaselineSpec))
    a isa BaselineFit && return all(f -> f in DV_RAN || dv_eq(dv_ran(getfield(a, f)),
                                                              dv_ran(getfield(b, f))),
                                    fieldnames(BaselineFit))
    a isa Union{Number,AbstractString,Symbol,Module,Regex,AbstractSet} && return isequal(a, b)
    a isa AbstractDataFrame && return names(a) == names(b) && all(dv_eq.(eachcol(a), eachcol(b)))
    a isa AbstractDict && return length(a) == length(b) &&
                                 all(k -> haskey(b, k) && dv_eq(a[k], b[k]), keys(a))
    a isa AbstractArray && return size(a) == size(b) && all(dv_eq.(a, b))
    a isa Union{Tuple,NamedTuple} &&
        return keys(a) == keys(b) && all(dv_eq.(Tuple(a), Tuple(b)))
    isstructtype(typeof(a)) || return isequal(a, b)
    return all(i -> isdefined(a, i) == isdefined(b, i) &&
                    (!isdefined(a, i) || dv_eq(getfield(a, i), getfield(b, i))),
               1:fieldcount(typeof(a)))
end

"A blocks table less the periods its runs solved; any other value as it is."
dv_ran(x) = x isa DataFrame && "period_solves" in names(x) ? select(x, Not(:period_solves)) : x

"`s` whole, as a regex matching it literally."
dv_whole(s) = Regex("^\\Q" * s * "\\E\$")

"Each log record's level and text."
dv_logs(logs) = [(r.level, string(r.message)) for r in logs]

"The fit of sp serially and distributed under `how`, each with its logs or refusal, and both timed."
function dv_pair(name, sp, mm, dyn; how = :here, nworkers = 0, kw...)
    go(sp) = Test.collect_test_logs() do
        try
            fit_baseline(sp, mm, dyn; kw...)
        catch e
            e isa Refusal || rethrow()
            e.msg
        end
    end
    t = time()
    ls, f = go(sp)
    ts = time() - t
    sd = BaselineSpec(; (k => getfield(sp, k) for k in fieldnames(BaselineSpec))...,
                      evaluation = :distributed, nworkers)
    t = time()
    ld, g = how === :here ? task_local_storage(() -> go(sd), _DV_HERE, true) : go(sd)
    push!(DV_COST, (name, f isa BaselineFit ? f.evaluations : 0, round(ts; digits = 1),
                    round(time() - t; digits = 1)))
    return f, g, dv_logs(ls), dv_logs(ld)
end

"The pair's fits equal field by field, their logs equal in order, the record of the way it ran."
function dv_check(f, g, ls, ld; workers = 0)
    @test dv_eq(f, g)
    @test ls == ld
    f isa BaselineFit || return
    r = g.distributed
    @test f.distributed === nothing && r.workers == workers
    @test r.taken > 0
    @test r.taken + r.unused == r.shipped && r.taken <= f.evaluations
end
