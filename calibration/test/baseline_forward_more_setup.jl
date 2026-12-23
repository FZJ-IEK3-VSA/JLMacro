@isdefined(FW_D) || include(joinpath(@__DIR__, "baseline_forward_setup.jl"))

# the builds, runs and helpers the forward files share
const FW_DG = load_data(datadir("small_generation"))
const FW_GOPTS = forward_options(generation = true, aeei = true, capped = ["RegionA:g1"])
const FW_MG = build(FW_DG, ModelOptions(; FW_GOPTS...))
const FW_GEN = gen_rows(FW_DG, FW_MG.opts)
const FW_DYG = forward_dyn(FW_MG, FW_DYN0; gdp = FW_GDP, aeei = [FW_A => 0.01],
                         generation = ["wind" => 0.03], capped = ["RegionA:g1"])
const FW_MIX = (region = FW_A, values = ["wind" => [0.22, 0.24], "coal" => [0.28, 0.26]])

const FW_MC = build(FW_D, ModelOptions(; forward_options(carbon = :prices,
                                                      carbon_households = true)...))
# the notices of a fuel base on the small table
const FW_FUELN = (
    r"^carbon_levy = :fuel with production = leontief_adapted prices the fuel of an essential leg",
    r"^carbon_levy = :fuel prices [\d.]+ of benchmark emissions on the fuel legs; the rest stays on output$",
    r"^fuel_account = :apportioned prices [\d.]+ of benchmark emissions on the fuel legs, ")
"A build of the preset's options `o` on the small table, the fuel base's notices allowed."
fw_cap_build(o) = test_warns(() -> build(FW_D, ModelOptions(; o...));
                             allow = (AUTO_EMISSIONS..., FW_FUELN...))
const FW_ME = fw_cap_build(forward_options(carbon = :cap))
const FW_E0 = sum(FW_D.co2)
# the departure of the permits' output base, which every carbon = :cap build on it reports
const FW_OUTB = "carbon_levy = :output charges each sector's permits on its output at a fixed kg \
    per unit, and the reference " * "charges them on each fossil fuel it burns, in fixed \
    proportion to the fuel; use forward_options(carbon_levy = :fuel)"
# the departure of permit revenue paid as each levy is routed, which every :levied cap reports
const FW_LEVD = "permit_revenue = :levied pays each permit levy where tax_incidence routes the \
    region's taxes, and the reference " * "distributes the permit revenue by each region's share \
    in the cap; use forward_options(permit_revenue = :cap_share)"

"A build of the forward calibration's closure with options `kw` changed, and its forward dyn."
fw_variant(; kw...) = (m = build(FW_D, ModelOptions(; FW_OPTS..., kw...));
                       (m, forward_dyn(m, FW_DYN0; gdp = FW_GDP)))

"The forward spec on the small build with keywords kw, fitted jointly unless an engine is given."
fw_spec(; mm = FW_MM, dyn = FW_DYN, gdp = FW_GDP, kw...) =
    forward_calibration(mm, dyn; gdp, uncertainty = :none, kw...)

const FW_DYC = forward_dyn(FW_MC, FW_DYN0; gdp = FW_GDP, co2_price = [FW_B => [1e-8, 2e-8]])
# two segments of RegionA priced inside the fit, RegionB's price a given path
const FW_SEGS = ["ets" => (emitters = ["RegionA:g2", "RegionA:g3", "RegionA:g4"],
                           co2 = [0.97, 0.94]),
                 "rest" => (emitters = ["RegionA:g0", "RegionA:g1", "RegionA:g5", FW_A],
                            co2 = [0.99, 0.98])]

"The sequential engine on case `name` with spec keywords `kw`, against the joint fit of that name."
function fw_sequential(name, kw)
    mm, dy = get(kw, :mm, FW_MM), get(kw, :dyn, FW_DYN)
    f = fw_fit("sequential, $name", fw_spec(; kw...), mm, dy)
    fw_accept(f)
    @test f.design.spec.engine === :sequential
    fw_labour(mm, f.dyn)
    j = FW_JOINT[name]
    println("sequential against joint, $name: parameters apart by $(maximum(abs, f.p .- j.p))")
end
