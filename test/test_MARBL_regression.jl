include("dependencies_for_runtests.jl")
include("../regression/marbl_cases.jl")
include("../regression/carbonate_chemistry.jl")
include("../regression/light.jl")
include("../regression/tendencies.jl")

@testset "MARBL carbonate chemistry" begin
    for row in carbonate_chemistry_regression(architecture, "cesm2.1")
        @test row.relative ≤ row.tolerance
    end
end

@testset "MARBL light" begin
    for row in light_regression(architecture, "cesm2.1")
        @test row.relative ≤ row.tolerance
    end
end

@testset "MARBL tendencies" begin
    for row in tendency_regression(architecture, "cesm2.1")
        @test row.relative ≤ row.tolerance
    end
end
