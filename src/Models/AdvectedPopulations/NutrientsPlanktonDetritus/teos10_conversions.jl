#####
##### TEOS-10 conversions from the Conservative Temperature, Absolute Salinity and height of a model to the in-situ
##### temperature and sea pressure which the carbon chemistry takes.
#####
##### `sea_pressure` and `in_situ_temperature` have been translated into Julia from `gsw_p_from_z`,
##### `gsw_enthalpy_sso_0`, `gsw_specvol_sso_0` and the first estimate of `gsw_pt0_from_t` in
##### https://github.com/TEOS-10/GSW-C/blob/master/gsw_oceanographic_toolbox.c, with the constants from
##### https://github.com/TEOS-10/GSW-C/blob/master/gsw_internal_const.h
#####
##### `θᴾ_from_Θ` is copied from SeawaterPolynomials.jl v0.4.0 (https://github.com/CliMA/SeawaterPolynomials.jl,
##### MIT licence, `src/TEOS10/temperature_conversions.jl`), where it is a translation of `gsw_pt_from_ct`.
#####
##### Note: the dynamic height anomaly and the sea surface geopotential (the last two arguments of `gsw_p_from_z`)
##### are taken to be zero, i.e. the column is the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) with its surface at
##### z = 0.
#####
##### Licence for the use of the Gibbs SeaWater (GSW) Oceanographic Toolbox
#####
##### Copyright (c) 2011, SCOR/IAPSO WG127 (Scientific Committee on Oceanic Research/
##### International Association for the Physical Sciences of the Oceans, Working Group 127).
#####
##### All rights reserved.
#####
##### Redistribution and use, in source and binary forms, without modification, is permitted
##### provided that the following conditions are met:
#####
##### • Redistributions of source code must retain the above copyright notice, this list
#####   of conditions and the following disclaimer.
#####
##### • Redistributions in binary form must reproduce the above copyright notice, this
#####   list of conditions and the following disclaimer in the documentation and/or other
#####   materials provided with the distribution.
#####
##### • Neither the name of SCOR/IAPSO WG127 nor the names of its contributors may be used
#####   to endorse or promote products derived from this software without specific prior
#####   written permission.
#####
##### THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
##### EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
##### OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
##### SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
##### INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
##### TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
##### BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
##### CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
##### ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
##### DAMAGE.
#####
##### The software is available from http://www.TEOS-10.org
#####

module TEOS10Conversions

#####
##### Constants (gsw_internal_const.h)
#####

const db2pa = 1e4     # Pa dbar⁻¹
const γᵍ    = 2.26e-7 # m⁻¹, the vertical gradient of gravity

#####
##### Gravity at the sea surface
#####

const g₀ = 9.780327   # m s⁻²
const g₁ = 5.2792e-3
const g₂ = 2.32e-5

@inline surface_gravity(sin²φ::FT) where FT = FT(g₀) * (1 + (FT(g₁) + FT(g₂) * sin²φ) * sin²φ)

#####
##### Specific volume of the standard ocean, `gsw_specvol_sso_0`
#####

const V₀ =  9.726613854843870e-4
const V₁ = -4.505913211160929e-5
const V₂ =  7.130728965927127e-6
const V₃ = -6.657179479768312e-7
const V₄ = -2.994054447232880e-8
const V₅ = -1.2647261286e-8
const V₆ =  1.9613503930e-9

"""
    specific_volume_sso_0(p)

Return the specific volume of the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) at sea pressure `p`.

# Inputs
- `p`: sea pressure (absolute pressure - 10.1325 dbar) [dbar]

# Output
- specific volume [m³/kg]

# References
- `gsw_specvol_sso_0` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function specific_volume_sso_0(p::FT) where FT
    z = p / FT(db2pa)
    return (((((FT(V₆) * z + FT(V₅)) * z + FT(V₄)) * z + FT(V₃)) * z + FT(V₂)) * z + FT(V₁)) * z + FT(V₀)
end

#####
##### Dynamic enthalpy of the standard ocean, `gsw_enthalpy_sso_0`
#####

const H₁ =  9.726613854843870e-4
const H₂ = -2.252956605630465e-5
const H₃ =  2.376909655387404e-6
const H₄ = -1.664294869986011e-7
const H₅ = -5.988108894465758e-9
const H₆ = -2.10787688100e-9
const H₇ =  2.80192913290e-10

"""
    dynamic_enthalpy_sso_0(p)

Return the dynamic enthalpy of the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) at sea pressure `p`.

# Inputs
- `p`: sea pressure (absolute pressure - 10.1325 dbar) [dbar]

# Output
- dynamic enthalpy [J/kg]

# References
- `gsw_enthalpy_sso_0` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function dynamic_enthalpy_sso_0(p::FT) where FT
    z = p / FT(db2pa)
    h = ((((((FT(H₇) * z + FT(H₆)) * z + FT(H₅)) * z + FT(H₄)) * z + FT(H₃)) * z + FT(H₂)) * z + FT(H₁)) * z
    return h * FT(db2pa) * FT(db2pa)
end

#####
##### First estimate of pressure, from Saunders (1981) as in `gsw_p_from_z`
#####

const C₀ = 5.92e-3
const C₁ = 5.25e-3
const C₂ = 8.84e-6

@inline function first_pressure_estimate(z::FT, sin²φ::FT) where FT
    c = FT(C₁) * sin²φ + FT(C₀)
    return - 2z / ((1 - c) + √((1 - c)^2 + FT(C₂) * z))
end

#####
##### Sea pressure from height, `gsw_p_from_z(z, lat, 0, 0)`
#####

"""
    sea_pressure(z, φ)

Return the sea pressure at height `z` and latitude `φ` in a standard ocean column (zero dynamic height anomaly
and sea surface geopotential), from the first estimate of Saunders (1981) refined by one modified Newton step on
`dynamic_enthalpy_sso_0(p) + g (z - γᵍ z² / 2) = 0`.

# Inputs
- `z`: height, negative below the sea surface [m]
- `φ`: latitude [°N]

# Output
- `p`: sea pressure (absolute pressure - 10.1325 dbar) [dbar]; divide by 10 for bar

# References
- `gsw_p_from_z` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function sea_pressure(z::FT, φ::FT) where FT
    sin²φ = sind(φ)^2
    g = surface_gravity(sin²φ)

    p₀ = first_pressure_estimate(z, sin²φ)

    f = dynamic_enthalpy_sso_0(p₀) + g * (z - FT(γᵍ) * z^2 / 2)

    p = p₀ - f / (FT(db2pa) * specific_volume_sso_0(p₀))
    p = p₀ - f / (FT(db2pa) * specific_volume_sso_0((p + p₀) / 2))

    return p
end

#####
##### In-situ temperature from potential temperature, from the polynomial `gsw_pt0_from_t` starts from
#####

const θ₀₀₁ =  8.65483913395442e-6
const θ₁₀₁ = -1.41636299744881e-6
const θ₀₀₂ = -7.38286467135737e-9
const θ₀₁₁ = -8.38241357039698e-6
const θ₁₁₁ =  2.83933368585534e-8
const θ₀₂₁ =  1.77803965218656e-8
const θ₀₁₂ =  1.71155619208233e-10

@inline potential_temperature_difference(s, t, p::FT) where FT =
    p * (FT(θ₀₀₁) + s * FT(θ₁₀₁) + p * FT(θ₀₀₂) + t * (FT(θ₀₁₁) + s * FT(θ₁₁₁) + t * FT(θ₀₂₁) + p * FT(θ₀₁₂)))

"""
    in_situ_temperature(Sᴬ, θ, p)

Return the in-situ temperature of water of Absolute Salinity `Sᴬ` and potential temperature `θ` (referenced to
the sea surface) at sea pressure `p`, by inverting the polynomial that `gsw_pt0_from_t` takes as its first
estimate, `θ = t + potential_temperature_difference(s, t, p)`, with two fixed-point steps from `t = θ`.

# Inputs
- `Sᴬ`: Absolute Salinity [g/kg]
- `θ`: potential temperature [°C]
- `p`: sea pressure [dbar]

# Output
- `t`: in-situ temperature [°C]

# References
- `gsw_pt0_from_t` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function in_situ_temperature(Sᴬ, θ, p::FT) where FT
    s = Sᴬ * FT(35 / 35.16504)
    t = θ - potential_temperature_difference(s, θ, p)

    return θ - potential_temperature_difference(s, t, p)
end

#####
##### Potential temperature from Conservative Temperature, `gsw_pt_from_ct`
#####

const T₀  = 273.15        # K, gsw_t0
const Sₒ  = 35.16504      # g/kg, gsw_sso
const uₚₛ = Sₒ / 35       # gsw_ups
const rS  = 1 / (40 * uₚₛ) # gsw_rS

const teos10_reference_heat_capacity = 3991.86795711963 # J kg⁻¹ K⁻¹

@inline function _∂θᴾ²_g(Sᴬ::FT, θ₀::FT) where FT
    x² = FT(rS) * Sᴬ
    x  = sqrt(x²)
    y  = θ₀ * FT(0.025)

    # g₀₃ second derivative w.r.t. θ at z = 0: pure Horner in y.
    g₀₃ =    FT(-24715.571866078)   + y*(FT(4420.4472249096725) +
          y*(FT(-1778.231237203896) + y*(FT(1160.5182516851419) +
          y*(FT(-569.531539542516)  + y*FT(128.13429152494615)))))

    # g₀₈ second derivative w.r.t. θ at z = 0: x² · (g₈ᵃ + x · g₈ˣ + y · g₈ʸ).
    g₈ᵃ = FT(1760.062705994408)
    g₈ˣ = FT(-86.1329351956084)     + x*(FT(-137.1145018408982)  +
          y*(FT(296.20061691375236) + y*(FT(-205.67709290374563) +
                                      y* FT(49.9394019139016)))) +
          y*(FT(-60.136422517125)   + y* FT(10.50720794170734))
    
    g₈ʸ = FT(-1351.605895580406)     + y*(FT(1097.1125373015109) +
          y*(FT(-433.20648175062206) + y* FT(63.905091254154904)))

    g₀₈ = x²*(g₈ᵃ + x*g₈ˣ + y*g₈ʸ)

    return (g₀₃ + g₀₈) * FT(0.000625)
end

@inline function _Θ_from_θᴾ(Sᴬ::FT, θᴾ::FT) where FT
    cₚ⁰ = teos10_reference_heat_capacity
    x² = FT(rS) * Sᴬ
    x  = sqrt(x²)
    y  = θᴾ * FT(0.025)

    # Salinity-dependent (x²) branch, organised by x-power (x², x³, x⁴, x⁵, x⁶).
    h₂ =      FT(268.5520265845071)   + y * (FT(-12019.028203559312) +
         y * (FT(3734.858026725145)   + y * (FT(-2046.7671145057618) +
         y * (FT(465.28655623826234)  + y * (FT(-0.6370820302376359) -
         y *  FT(10.650848542359153))))))

    h₃ =      FT(937.2099110620707)   + y * (FT(588.1802812170108)  +
         y * (FT(248.39476522971285)  + y * (FT(-3.871557904936333) -
         y *  FT(2.6268019854268356))))

    h₄ =      FT(-1687.914374187449)  + y * (FT(936.3206544460336) +
         y * (FT(-942.7827304544439)  + y * (FT(369.4389437509002) +
         y * (FT(-33.83664947895248)  - y *  FT(9.987880382780322)))))

    h₅ = FT(246.9598888781377)
    h₆ = FT(123.59576582457964) - x*FT(48.5891069025409)

    # Potential enthalpy: salinity-independent y-Horner plus the x²-leading branch in x.
    h⁰ =      FT(61.01362420681071)   + y * (FT(168776.46138048015) +
         y * (FT(-2735.2785605119625) + y * (FT(2574.2164453821433) +
         y * (FT(-1536.6644434977543) + y * (FT(545.7340497931629)  +
         y * (FT(-50.91091728474331)  - y *  FT(18.30489878927802)))))))   +
         x² * (h₂ + x * (h₃ + x * (h₄ + x * (h₅ + x * h₆))))

    return h⁰ / FT(cₚ⁰)
end

"""
    θᴾ_from_Θ(Sᴬ, Θ)

Return the potential temperature (referenced to the sea surface) of water of Absolute Salinity `Sᴬ` and
Conservative Temperature `Θ`.

# Inputs
- `Sᴬ`: Absolute Salinity [g/kg]
- `Θ`: Conservative Temperature [°C]

# Output
- `θᴾ`: potential temperature [°C]

# References
- `gsw_pt_from_ct` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function θᴾ_from_Θ(Sᴬ, Θ)
    FT = promote_type(typeof(Sᴬ), typeof(Θ))
    return _θᴾ_from_Θ(convert(FT, Sᴬ), convert(FT, Θ))
end

@inline function _θᴾ_from_Θ(Sᴬ::FT, Θ::FT) where FT
    cₚ⁰ = teos10_reference_heat_capacity
    a₀ = FT(-1.446013646344788e-2)
    a₁ = FT(-3.305308995852924e-3)
    a₂ = FT( 1.062415929128982e-4)
    a₃ = FT( 9.477566673794488e-1)
    a₄ = FT( 2.166591947736613e-3)
    a₅ = FT( 3.828842955039902e-3)
    b₀ = one(FT)
    b₁ = FT( 6.506097115635800e-4)
    b₂ = FT( 3.830289486850898e-3)
    b₃ = FT( 1.247811760368034e-6)

    s₁  = Sᴬ / FT(uₚₛ)
    a₅Θ = a₅ * Θ
    b₃Θ = b₃ * Θ

    # Rational-polynomial first guess on (s₁, Θ).
    χ  = a₃ + a₄ * s₁ + a₅Θ
    ν  = a₀ + s₁ * (a₁ + a₂ * s₁) + Θ * χ
    δ  = b₀ + b₁ * s₁ + Θ * (b₂ + b₃Θ)
    θᴾ = ν / δ

    # Analytic ∂θᴾ/∂Θ of the rational polynomial.
    dθᴾ_Θ = (χ + a₅Θ - (b₂ + b₃Θ + b₃Θ) * θᴾ) / δ

    # 1.5 modified Newton–Raphson iterations on Θ_from_θᴾ; the second derivative comes from the
    # entropy-based form using ∂²g/∂(θᴾ)² at the iterate midpoint.
    ΔΘ  = _Θ_from_θᴾ(Sᴬ, θᴾ) - Θ
    θᴾⁿ = θᴾ
    θᴾ  = θᴾⁿ - ΔΘ * dθᴾ_Θ

    θᴾᵐ   = FT(0.5) * (θᴾ + θᴾⁿ)
    dθᴾ_Θ = -FT(cₚ⁰) / ((θᴾᵐ + FT(T₀)) * _∂θᴾ²_g(Sᴬ, θᴾᵐ))

    θᴾ  = θᴾⁿ - ΔΘ * dθᴾ_Θ
    ΔΘ  = _Θ_from_θᴾ(Sᴬ, θᴾ) - Θ
    θᴾⁿ = θᴾ
    θᴾ  = θᴾⁿ - ΔΘ * dθᴾ_Θ

    return θᴾ
end

end # module
