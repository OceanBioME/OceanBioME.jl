using NCDatasets: NCDataset

pisces_file(case, name = "pisces_$case.nc") = joinpath(ENV["PISCES_REGRESSION_DIRECTORY"], name)

"""
    pisces_cases()

The cases in `PISCES_REGRESSION_DIRECTORY`: each is dumped as `pisces_<case>.nc` by a NEMO patched to write one
evaluation of `p4z_sms`, with the namelists it ran with.
"""
pisces_cases() = [match(r"^pisces_(.+)\.nc$", file)[1] for file in readdir(ENV["PISCES_REGRESSION_DIRECTORY"]) if occursin(r"^pisces_.+\.nc$", file)]

"""
    pisces_variable(case, name)

The variable `name` from NEMO's dump for `case`, as a (level, column) array with levels counted down from the
surface, or a vector over the columns for a surface variable.
"""
function pisces_variable(case, name)
    variable = NCDataset(dataset -> Array(dataset[name]), pisces_file(case))
    columns = size(variable, 1) * size(variable, 2)

    return ndims(variable) == 2 ? vec(variable) : permutedims(reshape(variable, columns, :))
end

"""
    pisces_namelist_parameter(case, name)

The value of the PISCES namelist parameter `name` (e.g. `"kdca"`) that NEMO ran `case` with.
"""
function pisces_namelist_parameter(case, name)
    namelist = read(pisces_file(case, "$case.output.namelist.pis"), String)

    return parse(Float64, match(Regex("\\b$(uppercase(name))=\\s*([-+0-9.eE]+)"), namelist)[1])
end

"""
    pisces_column_grid(arch, case, column)

A vertical grid holding the wet levels of NEMO's `column` in `case`, down to the bottom of the deepest.
"""
function pisces_column_grid(arch, case, column)
    Nz = Int(pisces_variable(case, "mbkt")[column])
    level_tops = pisces_variable(case, "gdepw") # m

    return RectilinearGrid(arch; size = Nz, z = -reverse(level_tops[1:Nz+1, column]), topology = (Flat, Flat, Bounded))
end

# OceanBioME's units (mmol/m³ of the element, mg Chl/m³) per NEMO's (mol/L, of carbon for `PO4`, `NO3` and `NH4`,
# g Chl/L), with NEMO's C:P and C:N of 117:1 and 117:16 (trcini_pisces.F90:189-190)
nemo_unit_factor(nemo_name) = 1e6 * get((PO4 = 1 / 117, NO3 = 16 / 117, NH4 = 16 / 117), Symbol(nemo_name), 1)

"""
    pisces_tracer(case, nemo_name)

The state of NEMO's tracer `nemo_name` (e.g. `"CaCO3"`) that NEMO evaluated its tendencies from in `case` (after
sinking), in OceanBioME's units.
"""
pisces_tracer(case, nemo_name) = nemo_unit_factor(nemo_name) .* pisces_variable(case, nemo_name * "_postsink")

"""
    set_from_pisces!(fields, case, column, nemo_names)

Set each of `fields` (e.g. a model's tracers) named in `nemo_names`, a named tuple of NEMO's tracer name for each
field (e.g. `(CaCO₃ = "CaCO3", Alk = "Alkalini")`), to NEMO's state of `case` in `column` from
[`pisces_tracer`](@ref).
"""
function set_from_pisces!(fields, case, column, nemo_names)
    for (name, nemo_name) in pairs(nemo_names)
        set_from_reference!(fields[name], pisces_tracer(case, nemo_name), column)
    end

    return nothing
end

"""
    pisces_total_pH(case; hydrogen_ions = "hi_out")

The total scale pH of NEMO's hydrogen ion concentration in `case`: `"hi_out"` from `p4z_lys` (which `p4z_flx` uses)
or `"hi_in"` from the previous step (which `p4z_fechem` uses). NEMO's calcite saturation from `p4z_lys` is
`pisces_variable(case, "F_lys_zomegaca")`.
"""
pisces_total_pH(case; hydrogen_ions = "hi_out") =
    -log10.(pisces_variable(case, hydrogen_ions) ./ (pisces_variable(case, "rhop") / 1000)) # mol/kg, p4zlys.F90:79-82

"""
    pisces_tendency(case, nemo_name; term = "J_")

NEMO's tendency of its tracer `nemo_name` in `case`, in OceanBioME's units per second: the total of `p4z_sms`
(`term = "J_"`) or of one of its stages (`"Jtrcbc_"`, `"Jbc_"`, `"Jbio_"`, `"Jlys_"`, `"Jsed_"` or `"Jflx_"`), which
exclude sinking, or the process terms `T_<routine>_<term>__<tracer>`, either one (`term = "T_lys_zdissol"`) or the
sum of those of a routine (`term = "T_lys"`).
"""
function pisces_tendency(case, nemo_name; term = "J_")
    variables = NCDataset(dataset -> collect(keys(dataset)), pisces_file(case))

    routine = count('_', term) == 1
    tracer_suffix = "__" * nemo_name

    terms = filter(variables) do variable
        variable == term * nemo_name ||
        variable == term * tracer_suffix ||
        (routine && startswith(variable, term * "_") && endswith(variable, tracer_suffix))
    end

    return nemo_unit_factor(nemo_name) .* sum(variable -> pisces_variable(case, variable), terms)
end
