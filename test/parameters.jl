@isdefined(datadir) || include(joinpath(@__DIR__, "setup.jl"))

@testset "the parameter file is read against its schema" begin
    function edited(f!)
        p = JSON.parsefile(PARAMETERS_FILE; dicttype = Dict{String,Any})
        f!(p)
        path = joinpath(mktempdir(), "parameters.json")
        JSON.json(path, p)
        return path
    end
    @test_throws "missing key frisch" load_parameters(edited(p -> delete!(p["household"], "frisch")))
    @test_throws "unknown keys frisk" load_parameters(edited(p -> p["household"]["frisk"] = -3.0))
    @test_throws "expected Float64, got Bool" load_parameters(
        edited(p -> p["household"]["frisch"] = true))
    @test_throws "expected Int64, got Float64" load_parameters(
        edited(p -> p["run"]["n_periods"] = 20.0))
    @test_throws "lower-case" load_parameters(
        edited(p -> p["klems"]["energy_exclude"] = ["Biogas"]))
end
