#####
##### Compare OceanBioME against the MARBL Fortran standalone driver
#####
##### Usage:
#####   julia --project run_regression.jl                                  # every case and check
#####   julia --project run_regression.jl --case=general5 --check=carbonate_chemistry
#####   julia --project run_regression.jl --case="cesm2.1, general2" --output=results.md
#####

using ArgParse: @add_arg_table!, ArgParseSettings, parse_args
using Printf: @sprintf

include("common.jl")
include("marbl/cases.jl")
include("marbl/carbonate_chemistry.jl")
include("marbl/light.jl")
include("marbl/tendencies.jl")

settings = ArgParseSettings(description = "Compare OceanBioME against MARBL Fortran driver output.")

@add_arg_table! settings begin
    "--case"
        help = "Comma separated cases: cesm2.1, cesm2.1+cocco, general2, general5"
        default = "cesm2.1, cesm2.1+cocco, general2, general5"
    "--check"
        help = "Comma separated checks: carbonate_chemistry, light, tendencies"
        default = "carbonate_chemistry, light"
    "--output"
        help = "Markdown file the results table is written to"
        default = "marbl_regression.md"
end

arguments = parse_args(settings)

cases = strip.(split(arguments["case"], ","))
checks = strip.(split(arguments["check"], ","))

run_check(::Val{:carbonate_chemistry}, arch, case) = carbonate_chemistry_regression(arch, case)
run_check(::Val{:light}, arch, case) = light_regression(arch, case)
run_check(::Val{:tendencies}, arch, case) = tendency_regression(arch, case)

lines = ["| case | check | quantity | max abs difference | max rel difference | tolerance | |",
         "|---|---|---|---|---|---|---|"]

all_pass = true

for case in cases, check in checks, row in run_check(Val(Symbol(check)), CPU(), case)
    pass = row.relative ≤ row.tolerance
    global all_pass &= pass

    push!(lines, @sprintf("| %s | %s | %s | %.2e | %.2e | %.0e | %s |",
                          case, check, row.quantity, row.absolute, row.relative, row.tolerance, pass ? "pass" : "FAIL"))
end

table = join(lines, "\n")
println(table)
write(arguments["output"], table * "\n")

exit(all_pass ? 0 : 1)
