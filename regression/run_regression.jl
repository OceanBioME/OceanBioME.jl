#####
##### Compare OceanBioME against the MARBL Fortran standalone driver or NEMO's PISCES
#####
##### Usage:
#####   julia --project run_regression.jl                                  # every MARBL case and check
#####   julia --project run_regression.jl --case=general5 --check=carbonate_chemistry
#####   julia --project run_regression.jl --case="cesm2.1, general2" --output=results.md
#####   julia --project run_regression.jl --model=pisces --case=BATS
#####

using ArgParse: @add_arg_table!, ArgParseSettings, parse_args
using Printf: @sprintf

include("common.jl")

include("marbl/cases.jl")
include("marbl/carbonate_chemistry.jl")
include("marbl/light.jl")
include("marbl/tendencies.jl")

include("pisces/cases.jl")
include("pisces/calcite_dissolution.jl")
include("pisces/light.jl")
include("pisces/environment.jl")
include("pisces/phytoplankton.jl")
include("pisces/phytoplankton_losses.jl")
include("pisces/zooplankton.jl")
include("pisces/particle_transfers.jl")
include("pisces/particle_lability.jl")
include("pisces/nitrogen_redox.jl")
include("pisces/organic_matter.jl")
include("pisces/iron_chemistry.jl")
include("pisces/silica_dissolution.jl")
include("pisces/external_inputs.jl")
include("pisces/bottom_boundary.jl")
include("pisces/preset_tendencies.jl")

settings = ArgParseSettings(description = "Compare OceanBioME against MARBL Fortran driver or NEMO PISCES output.")

@add_arg_table! settings begin
    "--model"
        help = "marbl or pisces"
        default = "marbl"
    "--case"
        help = "Comma separated cases, MARBL: cesm2.1, cesm2.1+cocco, general2, general5; PISCES: BATS, HOT, KERFIX, NABE, DYFAMED, HOT_O2x0.02_200-1200m_NO3x0_450-850m, BATS_PO4x0.03, KERFIX_Fex3 (default: all of the model's)"
    "--check"
        help = "Comma separated checks, MARBL: carbonate_chemistry, light, tendencies (default: carbonate_chemistry, light); PISCES: calcite_dissolution, light, environment, phytoplankton_growth, phytoplankton_losses, zooplankton, particle_transfers, particle_lability, nitrogen_redox, bacterial_remineralisation, fixed_organic_matter, iron_chemistry, silica_dissolution, external_inputs, bottom_boundary, preset_tendencies (default: all)"
    "--output"
        help = "Markdown file the results table is written to (default: <model>_regression.md)"
end

arguments = parse_args(settings)

model = Symbol(arguments["model"])

default_cases(::Val{:marbl}) = "cesm2.1, cesm2.1+cocco, general2, general5"
default_cases(::Val{:pisces}) = join(pisces_cases(), ", ")

default_checks = (marbl = "carbonate_chemistry, light", pisces = "calcite_dissolution, light, environment, phytoplankton_growth, phytoplankton_losses, zooplankton, particle_transfers, particle_lability, nitrogen_redox, bacterial_remineralisation, fixed_organic_matter, iron_chemistry, silica_dissolution, external_inputs, bottom_boundary, preset_tendencies")

cases = strip.(split(something(arguments["case"], default_cases(Val(model))), ","))
checks = strip.(split(something(arguments["check"], default_checks[model]), ","))
output = something(arguments["output"], "$(model)_regression.md")

run_check(::Val{:marbl}, ::Val{:carbonate_chemistry}, arch, case) = carbonate_chemistry_regression(arch, case)
run_check(::Val{:marbl}, ::Val{:light}, arch, case) = light_regression(arch, case)
run_check(::Val{:marbl}, ::Val{:tendencies}, arch, case) = tendency_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:calcite_dissolution}, arch, case) = calcite_dissolution_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:light}, arch, case) = pisces_light_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:environment}, arch, case) = environment_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:phytoplankton_growth}, arch, case) = phytoplankton_growth_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:phytoplankton_losses}, arch, case) = phytoplankton_losses_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:zooplankton}, arch, case) = zooplankton_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:particle_transfers}, arch, case) = particle_transfers_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:nitrogen_redox}, arch, case) = pisces_nitrogen_redox_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:particle_lability}, arch, case) = particle_lability_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:bacterial_remineralisation}, arch, case) = bacterial_remineralisation_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:fixed_organic_matter}, arch, case) = fixed_organic_matter_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:iron_chemistry}, arch, case) = iron_chemistry_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:silica_dissolution}, arch, case) = silica_dissolution_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:external_inputs}, arch, case) = pisces_external_inputs_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:bottom_boundary}, arch, case) = pisces_bottom_boundary_regression(arch, case)
run_check(::Val{:pisces}, ::Val{:preset_tendencies}, arch, case) = preset_tendencies_regression(arch, case)

lines = ["| case | check | quantity | max abs difference | max rel difference | tolerance | |",
         "|---|---|---|---|---|---|---|"]

all_pass = true

for case in cases, check in checks, row in run_check(Val(model), Val(Symbol(check)), CPU(), case)
    pass = row.relative ≤ row.tolerance
    global all_pass &= pass

    push!(lines, @sprintf("| %s | %s | %s | %.2e | %.2e | %.0e | %s |",
                          case, check, row.quantity, row.absolute, row.relative, row.tolerance, pass ? "pass" : "FAIL"))
end

table = join(lines, "\n")
println(table)
write(output, table * "\n")

exit(all_pass ? 0 : 1)
