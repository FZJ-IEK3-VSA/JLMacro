# Each pattern names the test files that may log it unasserted; other logs or stale entries fail.

const LOADERS = ("armington", "baseline", "baseline_diag", "baseline_draws", "baseline_fit",
                 "baseline_fit_accept", "baseline_fit_kinks", "baseline_fit_growth_cap",
                 "baseline_fit_frame", "baseline_scenarios", "baseline_mc", "baseline_mc_cases",
                 "baseline_mc_closures",
                 "baseline_fit_cases", "baseline_fit_cells", "baseline_fit_scale",
                 "baseline_fit_loops", "calibration", "carbon",
                 "carbon_segments", "carbon_allocation", "coupled_roots",
                 "debt_steer", "drivers", "dynamics", "external", "fiscal", "foreign_stock",
                 "growth", "growth_check", "growth_check_laws",
                 "growth_big", "growth_sites", "growth_triples",
                 "growth_triples_all", "household", "labour",
                 "measurement_baseline", "measurement_baseline_steer",
                 "sector_accounts", "sector_accounts_resource",
                 "share_shifters", "baseline_share",
                 "smoke",
                 "steer_cases", "stock_rules", "emission_factors", "baseline_emission",
                 "demand_shifters",
                 "baseline_additive", "baseline_taste", "baseline_presets", "baseline_policy",
                 "baseline_policy_more", "baseline_distributed", "baseline_distributed_more",
                 "baseline_distributed_seq", "baseline_distributed_draws",
                 "baseline_presets_big", "baseline_forward", "baseline_forward_big",
                 "baseline_forward_big_cap", "baseline_forward_big_refund",
                 "baseline_forward_big_noise", "baseline_forward_fuel", "baseline_forward_fits",
                 "baseline_forward_caps",
                 "baseline_forward_mix", "baseline_forward_cap_fits", "baseline_forward_refund",
                 "baseline_sequential", "baseline_sequential_more", "baseline_sequential_rate",
                 "baseline_sequential_use", "baseline_draws_sequential", "baseline_noise",
                 "baseline_history", "baseline_history_fit", "baseline_history_origin",
                 "baseline_permit_kink",
                 "anchor_default", "resource",
                 "resource_fit", "carbon_fit", "carbon_allocation_fit", "carbon_segments_fit",
                 "measurement_baseline_fit")
const OPTION_FILES = ("armington", "baseline", "baseline_diag", "baseline_draws", "baseline_fit",
                      "baseline_fit_kinks",
                      "baseline_fit_cases", "calibration", "carbon", "drivers", "dynamics",
                      "external", "fiscal", "household", "labour", "baseline_distributed",
                      "baseline_distributed_seq",
                      "baseline_sequential_more", "dynamics_fit")

const KNOWN_LOGS = Pair{Any,Tuple}[
    # notices on loading the shipped tables
    NO_ESSENTIAL => (LOADERS..., "dynamics_fit"),
    FUEL_RESCALED => LOADERS,
    r"^the consumer-tax take of .+ is scaled up from a partial base by [\d.]+(, [\d.]+)*$" =>
        LOADERS,
    BELOW_FLOOR => (LOADERS..., "dynamics_fit"),
    RESPREAD_COLUMN =>
        ("armington", "baseline_fit_cells", "baseline_fit_scale",
         "calibration", "carbon", "carbon_segments",
         "drivers", "dynamics", "external", "fiscal", "growth", "growth_check", "growth_check_laws",
         "growth_big",
         "growth_sites", "growth_triples", "growth_triples_all",
         "household", "labour", "sector_accounts", "sector_accounts_resource",
         "share_shifters", "smoke", "steer_cases",
         "baseline_presets_big", "baseline_forward_big", "baseline_forward_big_cap",
         "baseline_forward_big_refund", "baseline_forward_big_noise", "baseline_noise",
         "anchor_default"),
    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\) on each region's own sellers, e\.g\. .+; it is re-spread within each buyer's column, and the sellers it caps keep no factor income$" =>
        ("calibration",),
    r"^the consumption tax on household sales exceeds factor income in \d+ sector\(s\), e\.g\. .+; the excess is a negative production tax$" =>
        ("calibration",),
    r"^consumer_tax = :auto: no per-region consumer taxes in this dataset; using the uniform world rate$" =>
        OPTION_FILES,
    r"^consumer_tax = :regional: no consumer-tax base for RegionA, RegionB, RoW; imputing the reported rate 0\.0, a total of 0\.0$" =>
        ("calibration",),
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
    HH_FUEL_MINORITY =>
        Tuple(filter(∉(("baseline_policy", "baseline_policy_more", "baseline_presets_big",
                        "carbon_allocation", "baseline_fit_cells", "baseline_fit_scale",
                        "growth_triples", "growth_triples_all", "carbon_fit",
                        "carbon_allocation_fit", "carbon_segments_fit")),
                     LOADERS)),
    HH_NO_ROW_CO2 =>
        ("armington", "baseline", "baseline_fit", "baseline_fit_cases",
         "baseline_mc_closures",
         "baseline_distributed", "baseline_distributed_seq",
         "baseline_sequential",
         "baseline_sequential_more", "baseline_sequential_rate",
         "baseline_sequential_use",
         "calibration", "carbon", "debt_steer", "demand_shifters",
         "drivers", "dynamics", "external", "fiscal", "household", "labour",
         "measurement_baseline", "measurement_baseline_steer", "steer_cases", "sector_accounts",
         "baseline_history_fit",
         "baseline_history_origin",
         "anchor_default"),
    # accounts the shipped tables lack for some region
    r"^corporate_account = :accounts(_level)?: no corporate surplus for .+; its household keeps the loaded profit share$" =>
        ("calibration", "dynamics", "fiscal", "household", "anchor_default"),
    r"^corporate_account = :accounts: the corporate surplus exceeds the base for .+; its household keeps the loaded profit share$" =>
        ("calibration",),
    r"^corporate_account = :accounts(_level)?: a corporate item is missing for .+; that margin is zero$" =>
        ("calibration", "dynamics", "fiscal", "household", "anchor_default"),
    r"^capital_tax = :accounts(_level)?: no corporate income tax for .+, untaxed$" =>
        ("fiscal", "anchor_default"),
    r"^payroll_tax = :data: no observed rate for .+; using zero$" =>
        ("fiscal", "labour", "smoke"),
    r"^income_tax = :data: no observed rate for .+; using zero$" =>
        ("fiscal", "anchor_default"),
    r"^income_tax_rate = :data: no observed rate for .+; using zero$" => ("fiscal", "labour"),
    r"^benefit_share = :data: no observed benefits for .+; using zero$" =>
        ("fiscal", "labour", "smoke", "anchor_default"),
    r"^ur_aggregate = :heads: no heads for .+; weighting by the wage bill there$" =>
        ("labour",),
    r"^ur0 = :data: no observed rate for .+; using UR0_DEFAULT = [\d.]+$" => ("labour",),
    r"^ur0 = :data_skill: no tier rate for .+; using the regional rate$" =>
        ("calibration", "labour"),
    r"^ur0 = :data_skill: no observed rate for .+; using UR0_DEFAULT = [\d.]+$" =>
        ("calibration", "labour"),
    r"^more than half the capital income of .+ accrues abroad$" =>
        ("calibration", "anchor_default"),
    r"^the corporate capital consumption of .+ sets the depreciation fund outside the table's capital consumption, truncated$" =>
        ("household",),
    r"^propensity_source = :accounts: no observed household saving for .+, which keep the residual calibration$" =>
        ("household", "anchor_default"),
    r"^no positive benchmark saving in .+, left out of the keynesian pool; a pool with no member keeps its investment scale at one$" =>
        ("calibration", "dynamics", "fiscal"),
    # settings the tests choose
    r"^carbon_levy = :fuel prices -?[\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$" =>
        ("carbon",),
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

function check_known_logs(entries = KNOWN_LOGS,
                          files = [TEST_FILES; CALIBRATION_TESTS; EXTRA_FILES])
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
# an error raised while a message is built propagates from where it is raised
Test.Logging.catch_exceptions(::FileLogger) = false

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
