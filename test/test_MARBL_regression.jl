include("dependencies_for_runtests.jl")
include("../regression/marbl_cases.jl")
include("../regression/carbonate_chemistry.jl")

@testset "MARBL carbonate chemistry" begin
    for row in carbonate_chemistry_regression(architecture, "cesm2.1")
        @test row.relative ≤ row.tolerance
    end
end
