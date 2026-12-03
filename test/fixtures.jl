# Edited copies of the shipped tables, for tests the shipped tables cannot cover.

const DERIVED_DIR = mktempdir()

function _read_shipped(name)
    tb = Arrow.Table(joinpath(ROOT, "data", name) * ".arrow")
    md = Dict{String,String}(String(k) => String(v) for (k, v) in Arrow.getmetadata(tb))
    return DataFrame(tb; copycols = true), md
end

_num(md, k, x = 0.0) = haskey(md, k) ? parse(Float64, md[k]) : x
_add!(md, k, x) = (md[k] = repr(_num(md, k) + x))

"Keep regions `keep` in the table, the rest as outside columns unless `outside_columns = false`."
function externalise(df, md, keep; outside_columns = true)
    drop = setdiff(unique(df.region), keep)
    @assert all(c -> iszero(_num(md, "fd_imports_$c")),
                ("households", "government", "investment", "inventories", "npish"))
    rows = reduce(vcat, [findall(==(r), df.region) for r in keep])
    out = findall(in(drop), df.region)
    dsec = df.sector[out]
    k = df[rows, :]
    k.imp0 .+= [sum(df[out, "Z0:$s"]) for s in k.sector]
    for (i, r) in enumerate(k.region)
        k[i, "exp_$r"] += sum(df[rows[i], "Z0:$s"] for s in dsec; init = 0.0) +
            sum(df[rows[i], "$(p)_$o"] for p in ("cons", "gov", "inv", "invnt", "exp")
                for o in drop)
    end
    fd = ("households" => "cons", "government" => "gov", "investment" => "inv",
          "inventories" => "invnt")
    for r in keep, (c, p) in fd
        _add!(md, "fd_imports_$(c)_$r", sum(df[out, "$(p)_$r"]))
    end
    for y in ("", "yield_"), r in keep
        any(o -> haskey(md, "own_flows_$(y)$(r)_$o"), drop) || continue
        # NaN for an absent flow, so the loader sees the sum as unknown
        _add!(md, "own_flows_$(y)in_$r", sum(_num(md, "own_flows_$(y)$(r)_$o", NaN) for o in drop))
        # the outward flow too: the loader ignores it, external.jl reads it
        y == "" && _add!(md, "own_flows_out_$r",
                         sum(_num(md, "own_flows_$(o)_$r", NaN) for o in drop))
    end
    filter!(p -> !(startswith(p.first, "own_flows_") &&
                   any(o -> occursin("_$(o)_", p.first * "_"), drop)), md)
    foreach(o -> foreach(x -> delete!(md, "$(x)_$o"), ("fuel_coverage", "co2_hh")), drop)
    if outside_columns
        for o in drop, (c, p) in fd[1:3]
            _add!(md, "fd_imports_$(c)_$o", sum(df[out, "$(p)_$o"]))
        end
    else
        md["consumer_taxes_total"] = repr(sum(_num(md, "consumer_taxes_$r") for r in keep))
        filter!(p -> !any(o -> endswith(p.first, "_$o"), drop), md)
    end
    gone = Set(["Z0:$s" for s in dsec])
    for o in drop
        push!(gone, "invnt_$o", "exp_$o")
    end
    sat(c) = any(o -> startswith(c, "qcarb:$o:") || c in ("hhco2_$o", "hhfuel_$o"), drop)
    folded(c) = sat(c) || !outside_columns && any(o -> endswith(c, "_$o"), drop)
    return select(k, filter(c -> !(c in gone) && !folded(c), names(k))), md
end

"Drop the columns matching `pattern`."
without(df, md, pattern) = (select(df, filter(c -> !occursin(pattern, c), names(df))), md)

"Drop emissions, heads and hours, and the per-region tax and CO2 keys; national fd imports."
function no_satellites(df, md)
    df, md = without(df, md,
                     r"^(co2|ch4|n2o|sf6|hfc|pfc|net_os0|cfc0|emp_|hours_|qcarb:|hhco2_|hhfuel_)")
    for c in ("households", "government", "investment", "inventories", "npish")
        ks = filter(k -> startswith(k, "fd_imports_$(c)_"), collect(keys(md)))
        _add!(md, "fd_imports_$c", sum((_num(md, k) for k in ks); init = 0.0))
        foreach(k -> delete!(md, k), ks)
    end
    keys_out =
        r"^(consumer_taxes_(base_)?[A-Z]|purchasers_prices|product_tax_|fuel_coverage_|co2_hh_)"
    filter!(p -> !occursin(keys_out, p.first), md)
    return df, md
end

"Move region `r`'s exports into its household consumption, scaling its household fuel and CO2."
function exports_to_consumption(df, md, r)
    c, h = "cons_$r", "hhco2_$r"
    k = ifelse.(df[!, c] .> 0, (df[!, c] .+ df[!, "exp_$r"]) ./ max.(df[!, c], eps()), 1.0)
    _add!(md, "co2_hh_$r", sum(df[!, h] .* (k .- 1)))
    df[!, h] .*= k
    df[!, "hhfuel_$r"] .*= k
    df[!, c] .+= df[!, "exp_$r"]
    df[!, "exp_$r"] .= 0.0
    return df, md
end

"Small table cut to RegionA and RegionB, no heads or hours, RegionA's exports consumed at home."
borrower() = exports_to_consumption(without(externalise(_read_shipped("example_small")...,
    ["RegionA", "RegionB"]; outside_columns = false)..., r"^(emp_|hours_)")..., "RegionA")

"One carbon intensity per fuel row and buyer region; household coke CO2 from coal's intensity."
function ungrouped_fuel(df, md)
    lab(s) = last(split(s, ":"; limit = 2))
    fuel = findall(s -> any(f -> startswith(lab(s), f), ("Coal", "Natural gas", "Coke")), df.sector)
    regs = unique(df.region)
    for i in fuel, r in regs
        J = filter(s -> startswith(s, r * ":"), df.sector)
        z, q = [df[i, "Z0:$j"] for j in J], [df[i, "qcarb:$j"] for j in J]
        any(>(0), q) || continue
        c = minimum(q[q .> 0] ./ z[q .> 0])
        # every buyer of the row, carbon recorded or not
        foreach(k -> z[k] > 0 && (df[i, "qcarb:$(J[k])"] = c * z[k]), eachindex(J))
    end
    coal = findall(s -> startswith(lab(s), "Coal"), df.sector)
    # RoW, the external region, keeps its shipped household rows
    for r in filter(!=("RoW"), regs)
        h, c = "hhco2_$r", "cons_$r"
        coke = findall(i -> startswith(lab(df.sector[i]), "Coke") && df[i, c] > 0, 1:nrow(df))
        k = sum(df[coal, h]) / sum(max.(df[coal, c], 0.0))
        @assert k > 0 && !isempty(coke)
        w = collect(1.0:length(coke))
        before = sum(df[coke, h])
        df[coke, "hhfuel_$r"] .= df[coke, c]
        df[coke, h] .= k .* w .* df[coke, c] .* sum(df[coke, c]) ./ sum(w .* df[coke, c])
        _add!(md, "co2_hh_$r", sum(df[coke, h]) - before)
    end
    q = filter(startswith("qcarb:"), names(df))
    # reversed, so the loader cannot rely on column order
    return select(df, [setdiff(names(df), q); reverse(q)]), md
end

const DERIVED_FIXTURES = Dict{String,Function}(
    "small_open" => () -> without(externalise(_read_shipped("example_small")...,
        ["RegionA", "RegionB"])..., r"^(qcarb:|hhco2_|hhfuel_)"),
    "small_one_region" => () -> no_satellites(externalise(_read_shipped("example_small")...,
        ["RegionA"]; outside_columns = false)...),
    "small_one_region_b" => () -> no_satellites(externalise(_read_shipped("example_small")...,
        ["RegionB"]; outside_columns = false)...),
    "small_borrower" => borrower,
    "big_ungrouped" => () -> ungrouped_fuel(_read_shipped("example_big")...),
    "big_open" => () -> externalise(_read_shipped("example_big")...,
        ["RegionA", "RegionB"]))

"Path of derived table `name`, without `.arrow`; written on first use."
function derived(name)
    p = joinpath(DERIVED_DIR, name)
    isfile(p * ".arrow") ||
        ((df, md) = DERIVED_FIXTURES[name](); Arrow.write(p * ".arrow", df; metadata = md))
    return p
end
