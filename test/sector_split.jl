@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

# a sector split into copies of one technology at fixed shares leaves every aggregate as it was
const SPLIT_COLUMNS = (:gdp, :gdp_nominal, :co2, :consumption, :employment, :wage, :cpi)
const SPLIT_SECTORAL = (:gross_output_nominal, :co2, :value_added_nominal)

"Worst relative gap of `b`, run on the split table, from `a`, its copies summed by `pa`."
function split_gap(a, b, pa)
    gap(x, y) = maximum(abs.(x .- y) ./ max.(abs.(x), 1e-9 * maximum(abs, x)))
    w = maximum(gap(a.regional[!, c], b.regional[!, c]) for c in SPLIT_COLUMNS)
    n = maximum(pa)
    for c in SPLIT_SECTORAL
        Y = reshape(b.sectoral[!, c], length(pa), :)
        S = zeros(n, size(Y, 2))
        foreach(j -> S[pa[j], :] .+= Y[j, :], eachindex(pa))
        w = max(w, gap(reshape(a.sectoral[!, c], n, :), S))
    end
    return w
end

"Each sector of `d` with its `k` copies, the copies one group of essential inputs."
split_groups(d, k) = [s => ["$s #$m" for m in 1:k] for s in d.sectors]

"Table `tab` and its cut in `k`, the copies grouped; asserted load notices."
function split_pair(tab, k; groups = true)
    load(p; kw...) = test_warns(() -> load_data(datadir(p); kw...); allow = LOAD_NOTES)
    d = load("example_$tab")
    ds = groups ? load("$(tab)_split$k"; essential_groups = split_groups(d, k)) :
         load("$(tab)_split$k")
    return d, ds, split_parent(ds, d)
end

@testset "the copies of a sector, grouped, class their inputs as the sector: $tab in $k" for
        (tab, k) in (("small", 2), ("small", 4), ("big", 2), ("big", 4))
    d, ds, pa = split_pair(tab, k)
    @test length(ds.sectors) == k * length(d.sectors) && all(!isnothing, pa)
    @test ds.essential == d.essential[pa, pa]
    # each copy's own coefficient is a share of the sector's, so fewer pass the cut alone
    own = split_pair(tab, k; groups = false)[2].essential
    @test count(own) < count(ds.essential) && !any(own .& .!ds.essential)
end

@testset "a table split at fixed shares runs as the table: $tab in $k, $name" for
        (tab, k) in (("small", 2), ("small", 4), ("big", 2)),
        (name, o) in (("klems, mrio trade", (production = :klems, trade = :mrio)),
                      ("leontief_adapted", (;)))
    d, ds, pa = split_pair(tab, k)
    dy = dynoff(n_periods = 3, sector_accounts = true, phik = (s, t) -> t >= 2 ? 1.05 : 1.0,
                phil = (s, t) -> 1.0 + 0.02 * (t - 1))
    run(x) = test_warns(() -> run_dynamics(build(x, ModelOptions(; baseline_scale = true,
                                                                 o...)), dy);
                        allow = AUTO_EMISSIONS)
    @test split_gap(run(d), run(ds), pa) <= 2e-9
end

@testset "essential_groups and essential_cells: the classification given, and refusals" begin
    d = test_warns(() -> load_data(datadir("example_small")); allow = LOAD_NOTES)
    p, s = datadir("example_small"), d.sectors
    @test test_warns(() -> load_data(p; essential_cells = d.essential);
                     allow = LOAD_NOTES).essential == d.essential
    # every sector alone in its group classes as with no groups
    @test test_warns(() -> load_data(p; essential_groups = [x => [x] for x in s]);
                     allow = LOAD_NOTES).essential == d.essential
    no(msg; kw...) = @test_throws msg load_data(p; kw...)
    no("essential_groups: Nowhere:g1 in group a is no sector of the table";
       essential_groups = ["a" => [s[1], "Nowhere:g1"]])
    no("essential_groups puts $(s[2]) in both a and b; a sector supplies in one group at most";
       essential_groups = ["a" => s[1:2], "b" => s[2:3]])
    no("essential_groups lists $(s[1]) twice in a"; essential_groups = ["a" => [s[1], s[1]]])
    no("essential_groups needs distinct group names and a sector in every group";
       essential_groups = ["a" => s[1:1], "a" => s[2:2]])
    no("essential_cells gives the classification that essential_groups would make; give one \
        of them"; essential_groups = ["a" => s[1:2]], essential_cells = d.essential)
    n = length(s)
    no("essential_cells is $n x $(n - 1) against the table's $n sectors";
       essential_cells = d.essential[:, 2:end])
end
