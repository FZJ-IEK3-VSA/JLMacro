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

"Imports booked as capital income and final-demand imports dropped: nothing is bought abroad."
function imports_to_capital(df, md)
    df.cap0 .+= df.imp0
    "net_os0" in names(df) && (df.net_os0 .+= df.imp0)
    df.imp0 .= 0.0
    foreach(k -> md[k] = "0.0", filter(startswith("fd_imports_"), collect(keys(md))))
    return df, md
end

"RegionA alone, no satellites: its exports consumed at home (`x`), its imports earned (`m`)."
function one_region_cut(x, m)
    df, md = DERIVED_FIXTURES["small_one_region"]()
    x && (df.cons_RegionA .+= df.exp_RegionA; df.exp_RegionA .= 0.0)
    return m ? imports_to_capital(df, md) : (df, md)
end

"The small table plus RegionC, RegionA's copy cut off from trade, or if `open` trading abroad."
function island(; open = false)
    df, md = _read_shipped("example_small")
    c, mc = externalise(_read_shipped("example_small")..., ["RegionA"]; outside_columns = false)
    open || ((c, mc) = imports_to_capital(exports_to_consumption(c, mc, "RegionA")...))
    ren(s) = replace(s, "RegionA" => "RegionC")
    c.sector .= ren.(c.sector)
    c.region .= ren.(c.region)
    rename!(c, ren.(names(c)))
    foreach(n -> df[!, n] .= 0.0, setdiff(names(c), names(df)))
    foreach(n -> c[!, n] .= 0.0, setdiff(names(df), names(c)))
    for (k, v) in mc
        occursin("RegionA", k) && (md[ren(k)] = v)
    end
    _add!(md, "consumer_taxes_total", _num(mc, "consumer_taxes_RegionA"))
    return vcat(df, c[:, names(df)]), md
end

"Regions `regs` without emissions or inventories: their inventory change is booked as investment."
function cleared(df, md, regs)
    rows = in(regs).(df.region)
    df.co2[rows] .= 0.0
    for r in regs
        foreach(c -> df[!, c] .= 0.0, filter(startswith("qcarb:$r:"), names(df)))
        df[!, "hhco2_$r"] .= 0.0
        md["co2_hh_$r"] = "0.0"
        df[!, "inv_$r"] .+= df[!, "invnt_$r"]
        df[!, "invnt_$r"] .= 0.0
    end
    return df, md
end

"No product or consumer tax: the product tax booked as operating surplus."
function untaxed(df, md)
    df.cap0 .+= df.tax0
    df.net_os0 .+= df.tax0
    df.tax0 .= 0.0
    foreach(k -> md[k] = "0.0", filter(startswith("consumer_taxes_"), collect(keys(md))))
    filter!(p -> !startswith(p.first, "product_tax_"), md)
    return df, md
end

"RegionA's sector with least value added pays it out as a purchase from its household's top good."
function no_value_added(df, md)
    A = findall(==("RegionA"), df.region)
    va(i) = df.l0[i] + df.cap0[i] + df.tax0[i]
    j = A[argmin(va.(A))]
    k = A[argmax([i == j ? -Inf : df.cons_RegionA[i] for i in A])]
    v = va(j)
    @assert df.cons_RegionA[k] > v
    df[k, "Z0:$(df.sector[j])"] += v
    df.cons_RegionA[k] -= v
    # the reported consumer-tax base is household spending, which falls with it
    haskey(md, "consumer_taxes_base_RegionA") && _add!(md, "consumer_taxes_base_RegionA", -v)
    for c in names(df)
        c in ("l0", "cap0", "tax0", "cfc0", "net_os0") || any(p -> startswith(c, p),
            ("l0_", "emp_", "hours_")) || continue
        df[j, c] = 0.0
    end
    return df, md
end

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

const GEN_TECHS = ("coal", "gas", "wind")

"Sector `base` split into coal, gas and wind generators at shares `w`, coal buying the `coal` rows."
function generators(df, md, base, coal, w; a = 0.5)
    tech(r) = ["$r:Production of electricity by $t" for t in GEN_TECHS]
    has(c, ps...) = any(p -> startswith(c, p), ps)
    sales(c) = has(c, "Z0:", "cons_", "gov_", "inv_", "invnt_", "exp_")
    rowfuel(c) = has(c, "qcarb:", "hhco2_", "hhfuel_")
    fac(c) = c in ("l0", "imp0") || has(c, "l0_", "emp_", "hours_")
    own = ("cap0", "tax0", "cfc0", "net_os0", "co2", "ch4", "n2o", "sf6", "hfc", "pfc")
    @assert all(c -> c in ("sector", "region") || sales(c) || rowfuel(c) || fac(c) || c in own,
                names(df))
    regs = filter(r -> "$r:$base" in df.sector, unique(df.region))
    split_row(i) = (r = df.region[i]; [(x = df[i:i, :]; x.sector .= t;
        foreach(c -> x[1, c] *= w[r][k], filter(sales, names(x)));
        k == 2 || foreach(c -> x[1, c] = 0.0, filter(rowfuel, names(x))); x)
        for (k, t) in enumerate(tech(r))])
    df = reduce(vcat, [df.sector[i] == "$(df.region[i]):$base" ? split_row(i) : [df[i:i, :]]
                       for i in 1:nrow(df)] |> Iterators.flatten |> collect)
    gasrow = in(Set(tech(r)[2] for r in regs)).(df.sector)
    coalrow = endswith.(df.sector, ":$coal")
    for r in regs
        s, wr = "$r:$base", collect(w[r])
        J = findfirst(==(tech(r)[1]), df.sector) .+ (0:2)
        # each column first holds the original's factors and satellites
        v = Dict(c => df[J[1], c] for c in names(df) if fac(c) || c in own)
        @assert all(df[J[2], c] <= df[J[2], "cons_" * c[8:end]]
                    for c in names(df) if startswith(c, "hhfuel_"))
        x = [sum(df[j, c] for c in names(df) if sales(c)) for j in J]
        z, q = df[!, "Z0:$s"], df[!, "qcarb:$s"]
        fuel(i) = coalrow[i] ? [1.0, 0, 0] : gasrow[i] ? [0, 1.0, 0] :
                  q[i] > 0 ? [wr[1], wr[2], 0] ./ (wr[1] + wr[2]) : zeros(3)
        Z = reduce(vcat, [z[i] .* fuel(i)' for i in eachindex(z)])
        Q = reduce(vcat, [q[i] .* fuel(i)' for i in eachindex(z)])
        B = x .- vec(sum(Z, dims = 1))
        other = iszero.(vec(sum(Z, dims = 2)))
        ab = [1, 1, a] .* B
        ab ./= sum(ab)
        Z[other, :] .= z[other] .* ab'
        foreach(c -> df[J, c] .= v[c] .* ab, ("imp0", "tax0"))
        va = x .- vec(sum(Z, dims = 1)) .- df[J, "imp0"] .- df[J, "tax0"]
        @assert all(>=(0), va) && isapprox(sum(va), v["l0"] + v["cap0"]; atol = 1)
        lsh = v["l0"] / (v["l0"] + v["cap0"])
        df[J, "cap0"] .= (1 - lsh) .* va
        foreach(c -> df[J, c] .= v[c] .* va ./ sum(va),
                filter(c -> fac(c) && c != "imp0" || c in ("cfc0", "net_os0"), names(df)))
        qt = vec(sum(Q, dims = 1))
        foreach(c -> df[J, c] .= v[c] .* qt ./ sum(qt), ("co2", "ch4", "n2o"))
        foreach(c -> df[J, c] .= v[c] .* wr, ("sf6", "hfc", "pfc"))
        for (k, t) in enumerate(tech(r))
            df[!, "Z0:$t"], df[!, "qcarb:$t"] = Z[:, k], Q[:, k]
        end
        select!(df, Not(["Z0:$s", "qcarb:$s"]))
    end
    return df, md
end

# coal, gas and wind shares of each region's generation; the gas row holds the household fuel
const GEN_SHARES = Dict("RegionA" => (0.3, 0.5, 0.2), "RegionB" => (0.25, 0.45, 0.3),
                        "RoW" => (0.45, 0.4, 0.15))

"Each buyer's generators bought from its own region's of the technology; households take the net."
function local_generators(df, md)
    lab(s) = last(split(s, ":"; limit = 2))
    gen = findall(s -> startswith(lab(s), "Production of electricity by"), df.sector)
    sales(c) = any(p -> startswith(c, p), ("Z0:", "cons_", "gov_", "inv_", "invnt_", "exp_"))
    # the buyer's region of a purchase or its carbon; exports have none in the table
    function buyer(c)
        m = match(r"^(?:Z0|qcarb):([^:]+):", c)
        m === nothing || return m[1]
        m = match(r"^(?:cons|gov|inv|invnt|hhco2|hhfuel)_(.+)$", c)
        return m === nothing ? nothing : m[1]
    end
    x = Dict(i => sum(df[i, c] for c in names(df) if sales(c)) for i in gen)
    c0 = Dict(r => sum(df[!, "cons_$r"]) for r in unique(df.region))
    for i in gen, c in names(df)
        b = buyer(c)
        (b === nothing || b == df.region[i]) && continue
        k = findfirst(==("$b:$(lab(df.sector[i]))"), df.sector)
        df[k, c] += df[i, c]
        df[i, c] = 0.0
    end
    for i in gen
        r = df.region[i]
        h = "cons_$r"
        v = df[i, h] + x[i] - sum(df[i, c] for c in names(df) if sales(c))
        @assert v > 0
        f = v / df[i, h]
        _add!(md, "co2_hh_$r", df[i, "hhco2_$r"] * (f - 1))
        df[i, "hhco2_$r"] *= f
        df[i, "hhfuel_$r"] *= f
        df[i, h] = v
    end
    # the reported consumer-tax base moves with household spending
    for (r, v) in c0
        k = "consumer_taxes_base_$r"
        haskey(md, k) && (md[k] = repr(_num(md, k) * sum(df[!, "cons_$r"]) / v))
    end
    return df, md
end

"Each sector split into `k` of the same technology at fixed shares 1:k, sales and purchases alike."
function split_sectors(df, md, k)
    w = collect(1.0:k) ./ sum(1:k)
    sub(s, m) = "$s #$m"
    paired(c) = any(p -> startswith(c, p), ("Z0:", "qcarb:"))
    # elasticities are a sector's own and stay; every flow and satellite takes its row's share
    keep(c) = c in ("sector", "region") || any(p -> startswith(c, p),
                                              ("klems_sigma", "ces_elasticity", "arm_sigma"))
    rows = [(i, m) for i in 1:nrow(df) for m in 1:k]
    at, wr = first.(rows), [w[m] for (_, m) in rows]
    out = df[at, filter(!paired, names(df))]
    out.sector .= [sub(df.sector[i], m) for (i, m) in rows]
    foreach(c -> keep(c) || (out[!, c] .*= wr), names(out))
    # a purchase splits by its seller's share and its buyer's
    for p in ("Z0", "qcarb"), s in df.sector, m in 1:k
        c = "$p:$s"
        c in names(df) && (out[!, "$p:$(sub(s, m))"] = df[at, c] .* wr .* w[m])
    end
    return out, md
end

"Each sector of the split table `ds`, by its index in the unsplit `d`."
split_parent(ds, d) = [findfirst(==(replace(s, r" #\d+$" => "")), d.sectors) for s in ds.sectors]

const DERIVED_FIXTURES = Dict{String,Function}(
    "small_open" => () -> without(externalise(_read_shipped("example_small")...,
        ["RegionA", "RegionB"])..., r"^(qcarb:|hhco2_|hhfuel_)"),
    "small_one_region" => () -> no_satellites(externalise(_read_shipped("example_small")...,
        ["RegionA"]; outside_columns = false)...),
    "small_one_region_b" => () -> no_satellites(externalise(_read_shipped("example_small")...,
        ["RegionB"]; outside_columns = false)...),
    "small_borrower" => borrower,
    "small_island" => island,
    "small_open_island" => () -> island(open = true),
    "small_closed" => () -> one_region_cut(true, true),
    "small_no_exports" => () -> one_region_cut(true, false),
    "small_no_imports" => () -> one_region_cut(false, true),
    "small_clean" => () -> cleared(_read_shipped("example_small")...,
                                   ["RegionA", "RegionB", "RoW"]),
    "small_a_clean" => () -> cleared(_read_shipped("example_small")..., ["RegionA"]),
    "small_untaxed" => () -> untaxed(_read_shipped("example_small")...),
    "small_no_va" => () -> no_value_added(_read_shipped("example_small")...),
    "small_generation" => () -> generators(_read_shipped("example_small")..., "g3", "g0",
                                           GEN_SHARES),
    "small_generation_local" => () -> local_generators(generators(
        _read_shipped("example_small")..., "g3", "g0", GEN_SHARES)...),
    "big_ungrouped" => () -> ungrouped_fuel(_read_shipped("example_big")...),
    "big_open" => () -> externalise(_read_shipped("example_big")...,
        ["RegionA", "RegionB"]),
    "small_split2" => () -> split_sectors(_read_shipped("example_small")..., 2),
    "small_split4" => () -> split_sectors(_read_shipped("example_small")..., 4),
    "big_split2" => () -> split_sectors(_read_shipped("example_big")..., 2),
    "big_split4" => () -> split_sectors(_read_shipped("example_big")..., 4))

"Path of derived table `name`, without `.arrow`; written on first use."
function derived(name)
    p = joinpath(DERIVED_DIR, name)
    isfile(p * ".arrow") ||
        ((df, md) = DERIVED_FIXTURES[name](); Arrow.write(p * ".arrow", df; metadata = md))
    return p
end
