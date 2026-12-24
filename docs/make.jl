using Documenter, DocumenterCitations, Literate

using OceanBioME
using OceanBioME: SugarKelp, LOBSTER, NPZD, SimpleMultiGSediment, InstantRemineralisationSediment
using OceanBioME: CarbonChemistry, GasExchange

using Oceananigans.Grids: RectilinearGrid

using CairoMakie
CairoMakie.activate!(type = "svg")

include("display_parameters.jl")

bib_filepath = joinpath(dirname(@__FILE__), "oceanbiome.bib")
bib = CitationBibliography(bib_filepath, style=:authoryear)

# Examples

const EXAMPLES_DIR = joinpath(@__DIR__, "..", "examples")
const OUTPUT_DIR   = joinpath(@__DIR__, "src/generated")

examples = [
    "Box model" => "box",
    "Simple column model" => "column",
    "Baroclinic instability" => "eady",
    "Model with particles (kelp) interacting with the biogeochemistry" => "kelp",
    "Data assimilation" => "data_assimilation",
    "Ocean alkalinity enhancement" => "oae_experiment",
    "Sinking and dissolving particles" => "dissolving_particles"
]

example_pages = [ title => "generated/$(filename).md" for (title, filename) in examples ]

# create parameter pages

if !isdir(OUTPUT_DIR) mkdir(OUTPUT_DIR) end

small_grid = RectilinearGrid(size=(1, 1, 1), extent=(1, 1, 1))

model_parameters = (#LOBSTER(BoxModelGrid(); light_attenuation = nothing).underlying_biogeochemistry,
                    NPZD(BoxModelGrid(); light_attenuation = nothing).underlying_biogeochemistry,
                    SugarKelp(),
                    TwoBandPhotosyntheticallyActiveRadiation(small_grid, 100),
                    SimpleMultiGSediment(small_grid).biogeochemistry,
                    InstantRemineralisationSediment(small_grid).biogeochemistry,
                    CarbonChemistry(),
                    #CarbonDioxideGasExchangeBoundaryCondition().condition.func,
                    OxygenGasExchangeBoundaryCondition().condition.func)

exchanged_gas(::Val{G}) where G = G

model_name(model) = if Base.typename(typeof(model)).wrapper == GasExchange
                        ifelse(isa(model.water_concentration, CarbonChemistry), "CO₂", "O₂")*" air-sea exchange"
                    else
                        Base.typename(typeof(model)).wrapper
                    end

model_names = [model_name(model) for model in model_parameters]

for (idx, model) in enumerate(model_parameters)
    create_parameter_file!(model, model_names[idx], "$OUTPUT_DIR/$(model_names[idx])_parameters.md")
end

parameter_pages = ["$name" => "generated/$(name)_parameters.md" for name in model_names]

pisces_pages = ["PISCES" => "model_components/biogeochemical/PISCES/PISCES.md",
                "Queries" => "model_components/biogeochemical/PISCES/notable_differences.md"]

bgc_pages = [
    "Overview" => "model_components/biogeochemical/index.md",
    "NPD framework" => "model_components/biogeochemical/abstract_NPD_models.md",
    "LOBSTER" => "model_components/biogeochemical/LOBSTER.md",
    "NPZD" => "model_components/biogeochemical/NPZ.md",
    "ImplicitBiology" => "model_components/biogeochemical/ImplicitBiology.md",
    "Multi-element detritus" => "model_components/biogeochemical/multi_element_detritus.md",
    "Detritus class transfers" => "model_components/biogeochemical/detritus_class_transfers.md",
    "Iron and ligand" => "model_components/biogeochemical/iron_and_ligand.md",
    "PISCES's iron" => "model_components/biogeochemical/pisces_iron.md",
    "PISCES's silicon" => "model_components/biogeochemical/pisces_silicon.md",
    "ManyPhytoZoo" => "model_components/biogeochemical/many_phyto_zoo.md",
    "PISCESPlankton" => "model_components/biogeochemical/pisces_plankton.md",
    "MARBL" => "model_components/biogeochemical/MARBL.md",
    "PISCES" => pisces_pages
]

sediments_pages = [
    "Overview" => "model_components/sediments/index.md",
    "Simple Multi-G" => "model_components/sediments/simple_multi_g.md",
    "Instant remineralisation" => "model_components/sediments/instant_remineralisation.md",
    "Burial" => "model_components/sediments/burial.md",
    "Metamodel burial" => "model_components/sediments/metamodel_burial_sediment.md"
]

individuals_pages = [
    "Overview" => "model_components/individuals/index.md",
    "Sugar Kelp (Broch and Slagstad 2012 ++)" => "model_components/individuals/slatissima.md",
    "Dissolving particles" => "model_components/individuals/dissolving_particles.md",
]

component_pages = [
    "Biogeochemical models" => bgc_pages,
    "Air-sea gas exchange" => "model_components/air-sea-gas.md",
    "Carbon chemistry" => "model_components/carbon-chemistry.md",
    "Sediment models" => sediments_pages,
    "Light attenuation models" => "model_components/light.md",
    "External inputs" => "model_components/external_inputs.md",
    "Individuals" => individuals_pages,
    "Utilities" => "model_components/utils.md"
]

numerical_pages = [
    "Positivity preservation" => "numerical_implementation/positivity-preservation.md"
]

appendix_pages = [
    "Library" => "appendix/library.md",
    "Function index" => "appendix/function_index.md",
    "Parameters" => parameter_pages
]

pages = [
    "Home" => "index.md",
    "Quick start" => "quick_start.md",
    "Examples" => example_pages,
    "Model components and setup" => component_pages,
    "Implementing new models" => [
        "NPD framework models" => "model_implementation.md",
        "Custom models" => "model_implementation_custom.md"
    ],
    "Numerical implementation" => numerical_pages,
    "Contibutors guide" => "contributing.md",
    "References" => "references.md",
    "Appendix" => appendix_pages
]

#####
##### Build and deploy docs
#####

format = Documenter.HTML(
    collapselevel = 1,
    prettyurls = get(ENV, "CI", nothing) == "true",
    canonical = "https://OceanBioME.github.io/OceanBioME/stable/",
    mathengine = MathJax3(),
    assets = String["assets/citations.css"],
    size_threshold_warn = 200 * 2^10,
    size_threshold = 800 * 2^10
)

makedocs(sitename = "OceanBioME.jl",
         authors = "Jago Strong-Wright and contributors",
         format = format,
         pages = pages,
         modules = [OceanBioME],
         plugins = [bib],
         doctest = false,#true,
         clean = true,
         checkdocs = :exports) 

@info "Clean up temporary .jld2/.nc files created by doctests..."

"""
    recursive_find(directory, pattern)

Return list of filepaths within `directory` that contains the `pattern::Regex`.
"""
recursive_find(directory, pattern) =
    mapreduce(vcat, walkdir(directory)) do (root, dirs, files)
        joinpath.(root, filter(contains(pattern), files))
    end

files = []
for pattern in [r"\.jld2", r"\.nc"]
    global files = vcat(files, recursive_find(@__DIR__, pattern))
end

for file in files
    rm(file)
end
