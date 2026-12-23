"""
    TabulatedChlorophyllAttenuation(FT = Float64;
                                    coefficients = NEMO_RGB_ATTENUATION, # 1/m
                                    first_class_chlorophyll = 0.01, # mg Chl/m³
                                    classes_per_decade = 20,
                                    minimum_chlorophyll = 0.05, # mg Chl/m³
                                    maximum_chlorophyll = 10) # mg Chl/m³

Light attenuation coefficients looked up, for each band, from a table of chlorophyll classes spaced
evenly in the logarithm of the chlorophyll. The chlorophyll, `Chl`, is first limited to between
`minimum_chlorophyll` and `maximum_chlorophyll`, and its class is the nearest integer to

    1 + classes_per_decade * log₁₀(Chl / first_class_chlorophyll).

Given as the `attenuation` of [`MultiBandPhotosyntheticallyActiveRadiation`](@ref). The defaults are
NEMO 4.2's red-green-blue table (`trc_oce_rgb` in `src/OCE/trc_oce.F90`, tabulated by J.-M. André and
cited there as Lengaigne et al. 2007, Clim. Dyn., 28(5), 503–516) with the limits PISCES puts on the
chlorophyll (`p4z_opt` in `src/TOP/PISCES/P4Z/p4zopt.F90`), giving blue, green and red bands.

Keyword Arguments
=================

- `coefficients`: a tuple with, for each band, a tuple of the attenuation coefficient of each
  chlorophyll class (1/m)
- `first_class_chlorophyll`: the chlorophyll of the first class (mg Chl/m³)
- `classes_per_decade`: the number of classes for each tenfold increase in chlorophyll
- `minimum_chlorophyll`, `maximum_chlorophyll`: the limits of the chlorophyll used to find the
  class (mg Chl/m³)

Example
=======

```jldoctest
julia> using OceanBioME

julia> TabulatedChlorophyllAttenuation()
TabulatedChlorophyllAttenuation{Float64} with 3 bands and 61 chlorophyll classes
```
"""
struct TabulatedChlorophyllAttenuation{FT, C}
               coefficients :: C
    first_class_chlorophyll :: FT
         classes_per_decade :: FT
        minimum_chlorophyll :: FT
        maximum_chlorophyll :: FT
end

function TabulatedChlorophyllAttenuation(FT = Float64;
                                         coefficients = NEMO_RGB_ATTENUATION, # 1/m
                                         first_class_chlorophyll = 0.01, # mg Chl/m³
                                         classes_per_decade = 20,
                                         minimum_chlorophyll = 0.05, # mg Chl/m³
                                         maximum_chlorophyll = 10) # mg Chl/m³

    coefficients = map(band -> map(k -> convert(FT, k), band), coefficients)

    return TabulatedChlorophyllAttenuation(coefficients,
                                           convert(FT, first_class_chlorophyll),
                                           convert(FT, classes_per_decade),
                                           convert(FT, minimum_chlorophyll),
                                           convert(FT, maximum_chlorophyll))
end

@inline function attenuation_coefficient(attenuation::TabulatedChlorophyllAttenuation, band, Chl)
    χ = clamp(Chl, attenuation.minimum_chlorophyll, attenuation.maximum_chlorophyll)
    χ₁ = attenuation.first_class_chlorophyll

    # unsafe_trunc, not round(Int, ...), so the kernel cannot throw
    class = unsafe_trunc(Int, round(1 + attenuation.classes_per_decade * (log10(χ) - log10(χ₁)), RoundNearestTiesAway))

    return @inbounds attenuation.coefficients[band][class]
end

number_of_bands(attenuation::TabulatedChlorophyllAttenuation) = length(attenuation.coefficients)

summary(attenuation::TabulatedChlorophyllAttenuation{FT}) where FT =
    string("TabulatedChlorophyllAttenuation{$FT} with ", number_of_bands(attenuation), " bands and ",
           length(first(attenuation.coefficients)), " chlorophyll classes")

show(io::IO, attenuation::TabulatedChlorophyllAttenuation) = print(io, summary(attenuation))

# blue, green and red attenuation coefficients (1/m) of the chlorophyll classes 0.01, 0.011, ..., 10 mg Chl/m³,
# from NEMO 4.2's `trc_oce_rgb` (src/OCE/trc_oce.F90)
const NEMO_RGB_ATTENUATION =
   (# blue
    (0.01618, 0.01654, 0.01693, 0.01736, 0.01782, 0.01831, 0.01885, 0.01943, 0.02005, 0.02073,
     0.02146, 0.02224, 0.02310, 0.02402, 0.02501, 0.02608, 0.02724, 0.02849, 0.02984, 0.03131,
     0.03288, 0.03459, 0.03643, 0.03842, 0.04057, 0.04289, 0.04540, 0.04811, 0.05103, 0.05420,
     0.05761, 0.06130, 0.06529, 0.06959, 0.07424, 0.07927, 0.08470, 0.09056, 0.09690, 0.10374,
     0.11114, 0.11912, 0.12775, 0.13707, 0.14715, 0.15803, 0.16978, 0.18248, 0.19620, 0.21102,
     0.22703, 0.24433, 0.26301, 0.28320, 0.30502, 0.32858, 0.35404, 0.38154, 0.41125, 0.44336,
     0.47804),

    # green
    (0.07464, 0.07480, 0.07499, 0.07518, 0.07539, 0.07562, 0.07586, 0.07613, 0.07641, 0.07672,
     0.07705, 0.07741, 0.07780, 0.07821, 0.07866, 0.07914, 0.07967, 0.08023, 0.08083, 0.08149,
     0.08219, 0.08295, 0.08377, 0.08466, 0.08561, 0.08664, 0.08775, 0.08894, 0.09023, 0.09162,
     0.09312, 0.09474, 0.09649, 0.09837, 0.10040, 0.10259, 0.10495, 0.10749, 0.11024, 0.11320,
     0.11639, 0.11984, 0.12356, 0.12757, 0.13189, 0.13655, 0.14158, 0.14701, 0.15286, 0.15918,
     0.16599, 0.17334, 0.18126, 0.18981, 0.19903, 0.20898, 0.21971, 0.23129, 0.24378, 0.25725,
     0.27178),

    # red
    (0.37807, 0.37823, 0.37840, 0.37859, 0.37879, 0.37900, 0.37923, 0.37948, 0.37976, 0.38005,
     0.38036, 0.38070, 0.38107, 0.38146, 0.38189, 0.38235, 0.38285, 0.38338, 0.38396, 0.38458,
     0.38526, 0.38598, 0.38676, 0.38761, 0.38852, 0.38950, 0.39056, 0.39171, 0.39294, 0.39428,
     0.39572, 0.39727, 0.39894, 0.40075, 0.40270, 0.40480, 0.40707, 0.40952, 0.41216, 0.41502,
     0.41809, 0.42142, 0.42500, 0.42887, 0.43304, 0.43754, 0.44240, 0.44765, 0.45331, 0.45942,
     0.46601, 0.47313, 0.48080, 0.48909, 0.49803, 0.50768, 0.51810, 0.52934, 0.54147, 0.55457,
     0.56870))
