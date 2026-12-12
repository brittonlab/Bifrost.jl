using Test

# The package extensions, each tested with its trigger package loaded.
@testset "BIFROST extensions" begin
    for file in ("test_plots_recipes_ext.jl", "test_nonlinear_recipes.jl",
                 "test_path_inspector.jl")
        @testset "$(splitext(file)[1])" begin
            include(joinpath(@__DIR__, file))
        end
    end
end
