@isdefined(GROWTH_CELLS) || include(joinpath(@__DIR__, "growth_setup.jl"))

const OPEN = load_data(datadir("small_open"))
"Region r's column c of run res, by period."
reg(res, c, r) = res.regional[res.regional.region .== r, c]
# a debt target rising a hundredth a period, its debt accumulated from deficits
const DT_SPEC = (debt_accumulation = :deficit, debt_target = (r, t) -> 0.01 * (t - 1))
