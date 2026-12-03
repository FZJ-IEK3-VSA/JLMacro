# Each pattern names the test files that may log it unasserted; other logs or stale entries fail.

const LOADERS = ("armington", "calibration", "carbon", "coupled_roots", "debt_steer", "drivers",
                 "dynamics", "external", "fiscal", "foreign_stock", "household", "labour",
                 "smoke", "steer_cases")
const OPTION_FILES = ("armington", "calibration", "carbon", "drivers", "dynamics", "external",
                      "fiscal", "household", "labour")

const KNOWN_LOGS = Pair{Any,Tuple}[
    # notices on loading the shipped tables
    r"^\d+ of \d+ sectors with intermediate inputs have no essential input, [\d.]+ per cent of gross output$" =>
        LOADERS,
    r"^fuel carbon exceeds measured CO2 in \d+ sectors, rescaled; the worst are .+$" => LOADERS,
    r"^the consumer-tax take of .+ is scaled up from a partial base by [\d.]+(, [\d.]+)*$" =>
        LOADERS,
    r"^production income is below the consumption floor in .+, so it (dissaves its consumption tax( and every import| and its imports from outside the system)?|saves nothing) there$" =>
        LOADERS,
    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\) at the column rates, e\.g\. .+; it is re-spread within each buyer's column, and the sellers it caps keep no factor income$" =>
        ("armington", "calibration", "carbon", "drivers", "dynamics", "external", "fiscal",
         "household", "labour", "smoke", "steer_cases"),
    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\) on each region's own sellers, e\.g\. .+; it is re-spread within each buyer's column, and the sellers it caps keep no factor income$" =>
        ("calibration",),
    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\), e\.g\. .+; the excess is a negative production tax$" =>
        ("calibration",),
    r"^consumer_tax = :auto: no per-region consumer taxes in this dataset; using the uniform world rate$" =>
        OPTION_FILES,
    r"^consumption_prices = :auto: this dataset does not declare its household column at purchasers' prices; taking it at basic prices$" =>
        OPTION_FILES,
    r"^consumer_tax_split = :final_use: no product-tax split for .+; imputing the publishing regions' shares$" =>
        ("fiscal",),
    r"^profit_income = :accounts(_level)?: no usable sector accounts for .+; using net operating surplus$" =>
        ("calibration", "dynamics", "external", "fiscal"),
    r"^profit_income = :auto: no net operating surplus in this dataset; using the column residual$" =>
        ("calibration",),
    r"^savings_source = :auto: no observed savings rate in this dataset; using the inferred rate$" =>
        ("calibration",),
    r"^savings_source = :data: no observed rate for .+; using the inferred rate$" =>
        ("calibration", "dynamics", "labour"),
    r"^factor_split = :accounts: no total-economy accounts for .+; keeping the table's split there$" =>
        ("calibration",),
    r"^self_employed_labour: the household surplus of .+ equals its mixed income, so the exporter may have filled one from the other; the declaration then moves dwellings surplus into compensation$" =>
        ("calibration",),
    # household emissions under the :auto option
    r"^household_emissions = :auto: fuel is under half of the household's purchases of the goods carrying its CO2 in .+, so household emissions follow total consumption; household_emissions = :fuel places them on those goods$" =>
        LOADERS,
    r"^household_emissions = :auto: this dataset carries no household CO2 by row; household emissions follow total consumption$" =>
        ("armington", "calibration", "carbon", "debt_steer", "drivers", "dynamics", "external",
         "fiscal", "household", "labour", "steer_cases"),
    # accounts the shipped tables lack for some region
    r"^corporate_account = :accounts(_level)?: no corporate surplus for .+; its household keeps the loaded profit share$" =>
        ("calibration", "dynamics", "fiscal", "household"),
    r"^corporate_account = :accounts: the corporate surplus exceeds the base for .+; its household keeps the loaded profit share$" =>
        ("calibration",),
    r"^corporate_account = :accounts(_level)?: a corporate item is missing for .+; that margin is zero$" =>
        ("calibration", "dynamics", "fiscal", "household"),
    r"^capital_tax = :accounts(_level)?: no corporate income tax for .+, untaxed$" =>
        ("fiscal",),
    r"^payroll_tax = :data: no observed rate for .+; using zero$" =>
        ("fiscal", "labour", "smoke"),
    r"^income_tax = :data: no observed rate for .+; using zero$" => ("fiscal",),
    r"^income_tax_rate = :data: no observed rate for .+; using zero$" => ("fiscal", "labour"),
    r"^benefit_share = :data: no observed benefits for .+; using zero$" =>
        ("fiscal", "labour", "smoke"),
    r"^ur_aggregate = :heads: no heads for .+; weighting by the wage bill there$" =>
        ("labour",),
    r"^ur0 = :data: no observed rate for .+; using UR0_DEFAULT = [\d.]+$" => ("labour",),
    r"^ur0 = :data_skill: no tier rate for .+; using the regional rate$" =>
        ("calibration", "labour"),
    r"^ur0 = :data_skill: no observed rate for .+; using UR0_DEFAULT = [\d.]+$" =>
        ("calibration", "labour"),
    r"^more than half the capital income of .+ accrues abroad$" => ("calibration",),
    r"^the corporate capital consumption of .+ sets the depreciation fund outside the table's capital consumption, truncated$" =>
        ("household",),
    r"^propensity_source = :accounts: no observed household saving for .+, which keep the residual calibration$" =>
        ("household",),
    r"^no positive benchmark saving in .+, left out of the keynesian pool; a pool with no member keeps its investment scale at one$" =>
        ("calibration", "dynamics", "fiscal"),
    # settings the tests choose
    r"^carbon_levy = :fuel prices -?[\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$" =>
        ("carbon",),
    r"^a per-region \w+ instrument raises receipts that :national_pool splits across every government by spending share, so the instruments differ only through their own price effects and the system is badly conditioned; set tax_incidence = :source_region or fiscal_scope = :national$" =>
        ("fiscal",),
    r"^deficit_closure = :real with capital_accum has no debt feedback, so public saving compounds into investment$" =>
        ("steer_cases",),
    r"^sigma_gen sets the generator nest, which only generation_nest = :technology builds; the value is inert$" =>
        ("calibration",),
    r"^sigma_hm sets the nest of the later tiers, which only skill_nesting = :nested builds; the value is inert$" =>
        ("calibration",),
    r"^sigma_l sets the tier nest, which only skills = true builds; the value is inert$" =>
        ("calibration",),
    r"^band undefined on a zero base: co2(, (debt|ev|government|heads|hours|inventories|investment|nfa))*$" =>
        ("drivers",),
    r"^scenario \"scenario\" draws SIGMA_L, whose nests its options do not build; the draws are taken and not set$" =>
        ("drivers",)]

function check_known_logs(entries = KNOWN_LOGS, files = TEST_FILES)
    for (p, fs) in entries
        q = last(_log_pattern(p))
        startswith(q.pattern, "^") || throw(ArgumentError("unanchored log pattern $q"))
        endswith(q.pattern, "\$") ||
            throw(ArgumentError("log pattern $q does not run to the message's end"))
        (occursin(q, "") || occursin(q, "\x01")) && throw(ArgumentError("catch-all log pattern $q"))
        for f in fs
            f in files || throw(ArgumentError("KNOWN_LOGS names $f, not a test file"))
        end
    end
end
check_known_logs()

const CHECKED_LEVEL = Test.Logging.Warn

struct FileLogger <: Test.Logging.AbstractLogger
    prev::Test.Logging.AbstractLogger
    known::Vector{Tuple{Test.Logging.LogLevel,Regex}}
    hits::Vector{Int}
    unlisted::Dict{Tuple{String,Int,Test.Logging.LogLevel,String},Int}
    lock::ReentrantLock
end

Test.Logging.min_enabled_level(l::FileLogger) =
    min(CHECKED_LEVEL, Test.Logging.min_enabled_level(l.prev))
Test.Logging.shouldlog(l::FileLogger, level, args...) =
    level >= CHECKED_LEVEL || Test.Logging.shouldlog(l.prev, level, args...)
Test.Logging.catch_exceptions(::FileLogger) = true

# every record is checked, maxlog or not; lower levels go on to the logger outside
function Test.Logging.handle_message(l::FileLogger, level, msg, mod, group, id, file, line;
                                     kw...)
    level < CHECKED_LEVEL &&
        return Test.Logging.handle_message(l.prev, level, msg, mod, group, id, file, line; kw...)
    s = string(msg)
    key = (file isa AbstractString ? relpath(file, ROOT) : "unknown site",
           line isa Integer ? Int(line) : 0, level, s)
    lock(l.lock) do
        k = findfirst(((v, p),) -> v == level && occursin(p, s), l.known)
        k === nothing ? (l.unlisted[key] = get(l.unlisted, key, 0) + 1) : (l.hits[k] += 1)
    end
    return nothing
end

function report_unlisted(l, name)
    unlisted = ["$v at $file:$line$(n > 1 ? " ($n times)" : ""): $s"
                for ((file, line, v, s), n) in sort!(collect(l.unlisted); by = first)]
    isempty(unlisted) || println("\n", name, ": logged outside any log assertion, and matching ",
        "no entry of KNOWN_LOGS in test/known_logs.jl that lists \"$name\":\n  ",
        join(unlisted, "\n  "), "\nAssert a notice the test means to raise where it is ",
        "raised, with test_warns. For a notice about the shipped data, add \"$name\" to the ",
        "files of the entry that matches it, or add an entry => (\"$name\",): a pattern on the ",
        "whole message, from ^ to \$, with only its data parts left open.\n")
    return unlisted
end

function check_file_logs(f, name)
    known = Tuple{Test.Logging.LogLevel,Regex}[_log_pattern(p) for (p, fs) in KNOWN_LOGS
                                               if name in fs]
    l = FileLogger(Test.Logging.current_logger(), known, zeros(Int, length(known)),
                   Dict{Tuple{String,Int,Test.Logging.LogLevel,String},Int}(), ReentrantLock())
    try
        Test.Logging.with_logger(f, l)
    catch
        report_unlisted(l, name)
        rethrow()
    end
    c = Test.get_test_counts(Test.get_testset())
    clean = c.fails + c.errors + c.cumulative_fails + c.cumulative_errors == 0
    unlisted = report_unlisted(l, name)
    stale = [p for ((_, p), n) in zip(known, l.hits) if n == 0]
    clean && !isempty(stale) && println("\n", name, ": entries of KNOWN_LOGS in ",
        "test/known_logs.jl that list \"$name\" and matched no log it made:\n  ",
        join(stale, "\n  "), "\nDrop \"$name\" from each entry whose notice is gone on ",
        "purpose.\n")
    @testset "logs outside log assertions" begin
        @test length(unlisted) == 0
        clean && @test length(stale) == 0
    end
    return nothing
end
