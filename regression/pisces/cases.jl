using NCDatasets: NCDataset
using DataDeps

# SHA256 of the dump and PISCES namelist of each case in https://doi.org/10.5281/zenodo.25501086
const PISCES_REGRESSION_FILES = [
    "pisces_BATS.nc" => "512bec2263f65cccfb66e87b444c443ecdbf3c7d9346f67ec01d3489fe85f8cd",
    "BATS.output.namelist.pis" => "01fc950350365e72afc2cabc9dc11a228feef0b6d210ff42c65128af7a1a0eb9",
    "pisces_BATS_PO4x0.03.nc" => "a8aadf56cfd5596514c2bed7c7c585b7ac4c343e184e7c38b5a0bde2363e24f0",
    "BATS_PO4x0.03.output.namelist.pis" => "01fc950350365e72afc2cabc9dc11a228feef0b6d210ff42c65128af7a1a0eb9",
    "pisces_DYFAMED.nc" => "2065534d7924cd91da63b411b0e1cf5ba61e9dcf509d4641770aeebf0967df03",
    "DYFAMED.output.namelist.pis" => "753c43507f2934659b6610aaa1cd32ba148feac32f7859936375512677c4b878",
    "pisces_HOT.nc" => "d7c746924fe3203ecdb174b481402727d1874609a691069e96a47db53e013678",
    "HOT.output.namelist.pis" => "38cb1addd1dbac9224ecb945c1e61f87962045bd82693a5af0f561e632f3f68c",
    "pisces_HOT_O2x0.02_200-1200m_NO3x0_450-850m.nc" => "ee3bcb80ddf8ce39558ba7a83d1c828dd6b36b12913c7ba56aba421cd42ae8c8",
    "HOT_O2x0.02_200-1200m_NO3x0_450-850m.output.namelist.pis" => "38cb1addd1dbac9224ecb945c1e61f87962045bd82693a5af0f561e632f3f68c",
    "pisces_KERFIX.nc" => "9e5e864ad7eb374842013e9d0d6b12de905c88c462a2e4ea14f065a9fa87db98",
    "KERFIX.output.namelist.pis" => "ea1a97e4a9dee98320805c96fb0fafc59714a9c2b5f68cb78729a3b7cccbcc74",
    "pisces_KERFIX_Fex3.nc" => "13fe0edc37cc0b6d0c8678855149f4afd4896810c61fd05db8f4fcfaae3c6e57",
    "KERFIX_Fex3.output.namelist.pis" => "ea1a97e4a9dee98320805c96fb0fafc59714a9c2b5f68cb78729a3b7cccbcc74",
    "pisces_NABE.nc" => "7dd798062ccee1b6073966e6ce1ed6fb2b72a2d84510ffe1e2dd5ecc4d12d1d5",
    "NABE.output.namelist.pis" => "2df728495d97e2d965968d0436256fd0cd57ec1a38100f0d415b0992f891ac35",
]

haskey(DataDeps.registry, "pisces_regression") ||
    register(DataDep("pisces_regression",
                     "NEMO 4.2.3 PISCES single-step reference output (https://doi.org/10.5281/zenodo.25501086) for the regression against Fortran",
                     ["https://zenodo.org/api/records/25501086/files/$file/content" for file in first.(PISCES_REGRESSION_FILES)],
                     last.(PISCES_REGRESSION_FILES)))

pisces_file(case, name = "pisces_$case.nc") = joinpath(datadep"pisces_regression", name)

"""
    pisces_cases()

The cases of the reference: each is dumped as `pisces_<case>.nc` by a NEMO patched to write one evaluation of
`p4z_sms`, with the PISCES namelist it ran with.
"""
pisces_cases() = [match(r"^pisces_(.+)\.nc$", file)[1] for file in first.(PISCES_REGRESSION_FILES) if endswith(file, ".nc")]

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
    pisces_attribute(case, name)

The global attribute `name` of NEMO's dump for `case` (e.g. `"rfact2"`, the PISCES time step in seconds).
"""
pisces_attribute(case, name) = NCDataset(dataset -> dataset.attrib[name], pisces_file(case))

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
