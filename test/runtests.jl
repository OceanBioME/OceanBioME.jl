include("dependencies_for_runtests.jl")

include("test_solvers.jl")
include("test_utils.jl")
include("test_construction_in_functions.jl")
include("test_light.jl")
include("test_particles.jl")
include("test_dissolving_particles.jl")
include("test_sugar_kelp.jl")
include("test_external_plankton_interface.jl")
include("test_NutrientsPlanktonDetritus.jl")
include("test_detritus_class_transfers.jl")
include("test_reactivity_continuum.jl")
include("test_organic_matter_remineralisation.jl")
include("test_nitrogen_oxygen_redox.jl")
include("test_speciated_iron.jl")
include("test_silica_dissolution.jl")
include("test_ManyPhytoZoo.jl")
include("test_pisces_phytoplankton.jl")
include("test_PISCESPlankton.jl")
include("test_PISCES.jl")
include("test_gasexchange_carbon_chem.jl")
include("test_sediments.jl")
include("test_MARBL_regression.jl")
include("test_burial_sediment.jl")
include("test_metamodel_burial_sediment.jl")
include("test_external_inputs.jl")

if architecture == CPU()
    # box models (probably) don't work on GPU, and it wouldn't be faster anyway
    # we would probably want to run over a grid if you were to run an enseble of box models,
    # which we would want to do a different way
    include("test_boxmodel.jl")
end

architecture == CPU() && @testset "Doctests" begin
    doctest(OceanBioME)
end
