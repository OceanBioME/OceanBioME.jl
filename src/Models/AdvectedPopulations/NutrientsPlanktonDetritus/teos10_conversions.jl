#####
##### TEOS-10 conversions from Conservative Temperature, Absolute Salinity and height to the in-situ temperature and
##### sea pressure which the carbon chemistry takes.
#####
##### `sea_pressure` and `in_situ_temperature` are translated from `gsw_p_from_z`, `gsw_enthalpy_sso_0`,
##### `gsw_specvol_sso_0` and the first estimate of `gsw_pt0_from_t` in `gsw_oceanographic_toolbox.c` of
##### https://github.com/TEOS-10/GSW-C. `Θ_from_θᴾ`, `gibbs_second_temperature_derivative` and `θᴾ_from_Θ` are copied
##### from SeawaterPolynomials.jl v0.4.0 (https://github.com/CliMA/SeawaterPolynomials.jl, MIT licence), where they
##### are translations of `gsw_ct_from_pt`, `gsw_gibbs_pt0_pt0` and `gsw_pt_from_ct`.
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

# m³ kg⁻¹, of the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) at sea pressure `p` (dbar); `gsw_specvol_sso_0`
@inline function standard_ocean_specific_volume(p::FT) where FT
    z = p / 10000

    return (((((FT(1.9613503930e-9) * z + FT(-1.2647261286e-8)) * z + FT(-2.994054447232880e-8)) * z + FT(-6.657179479768312e-7)) * z +
               FT(7.130728965927127e-6)) * z + FT(-4.505913211160929e-5)) * z + FT(9.726613854843870e-4)
end

# J kg⁻¹, of the standard ocean at sea pressure `p` (dbar); `gsw_enthalpy_sso_0`
@inline function standard_ocean_dynamic_enthalpy(p::FT) where FT
    z = p / 10000

    h = ((((((FT(2.80192913290e-10) * z + FT(-2.10787688100e-9)) * z + FT(-5.988108894465758e-9)) * z + FT(-1.664294869986011e-7)) * z +
             FT(2.376909655387404e-6)) * z + FT(-2.252956605630465e-5)) * z + FT(9.726613854843870e-4)) * z

    return h * 100000000
end

"""
    sea_pressure(z, φ)

Return the sea pressure (dbar) at height `z` (m, negative below the surface) and latitude `φ` (°N) in a standard
ocean column with zero dynamic height anomaly and sea surface geopotential, as `gsw_p_from_z(z, φ, 0, 0)`.
"""
@inline function sea_pressure(z::FT, φ::FT) where FT
    sin²φ = sind(φ)^2

    # m s⁻², at the sea surface
    g = FT(9.780327) * (1 + (FT(5.2792e-3) + FT(2.32e-5) * sin²φ) * sin²φ)

    # first estimate, of Saunders (1981)
    c = FT(5.25e-3) * sin²φ + FT(5.92e-3)
    p₀ = - 2z / ((1 - c) + √((1 - c)^2 + FT(8.84e-6) * z))

    # one modified Newton step; 2.26e-7 m⁻¹ is the vertical gradient of gravity
    f = standard_ocean_dynamic_enthalpy(p₀) + g * (z - FT(2.26e-7) * z^2 / 2)

    p = p₀ - f / (10000 * standard_ocean_specific_volume(p₀))

    return p₀ - f / (10000 * standard_ocean_specific_volume((p + p₀) / 2))
end

# θ - t of water of practical salinity `s` and in-situ temperature `t` (°C) at sea pressure `p` (dbar), by the
# polynomial which is the first estimate of `gsw_pt0_from_t`
@inline potential_temperature_difference(s, t, p::FT) where FT =
    p * (FT(8.65483913395442e-6) + s * FT(-1.41636299744881e-6) + p * FT(-7.38286467135737e-9) +
         t * (FT(-8.38241357039698e-6) + s * FT(2.83933368585534e-8) + t * FT(1.77803965218656e-8) + p * FT(1.71155619208233e-10)))

"""
    in_situ_temperature(Sᴬ, θᴾ, p)

Return the in-situ temperature (°C) of water of Absolute Salinity `Sᴬ` (g/kg) and potential temperature `θᴾ` (°C)
at sea pressure `p` (dbar), by two fixed-point steps on `θᴾ = t + potential_temperature_difference(s, t, p)`.
"""
@inline function in_situ_temperature(Sᴬ, θᴾ, p::FT) where FT
    s = Sᴬ * FT(35 / 35.16504)
    t = θᴾ - potential_temperature_difference(s, θᴾ, p)

    return θᴾ - potential_temperature_difference(s, t, p)
end

# ∂²g/∂θ² at p = 0; `gsw_gibbs_pt0_pt0`
@inline function gibbs_second_temperature_derivative(Sᴬ::FT, θ₀::FT) where FT
    x² = FT(1 / (40 * 35.16504 / 35)) * Sᴬ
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

# Conservative Temperature (°C) from potential temperature (°C); `gsw_ct_from_pt`
@inline function Θ_from_θᴾ(Sᴬ::FT, θᴾ::FT) where FT
    x² = FT(1 / (40 * 35.16504 / 35)) * Sᴬ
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

    return h⁰ / FT(3991.86795711963)
end

"""
    θᴾ_from_Θ(Sᴬ, Θ)

Return the potential temperature (°C, referenced to the sea surface) of water of Absolute Salinity `Sᴬ` (g/kg) and
Conservative Temperature `Θ` (°C), as `gsw_pt_from_ct`.
"""
@inline function θᴾ_from_Θ(Sᴬ::FT, Θ::FT) where FT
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

    s₁  = Sᴬ / FT(35.16504 / 35)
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
    ΔΘ  = Θ_from_θᴾ(Sᴬ, θᴾ) - Θ
    θᴾⁿ = θᴾ
    θᴾ  = θᴾⁿ - ΔΘ * dθᴾ_Θ

    θᴾᵐ   = (θᴾ + θᴾⁿ) / 2
    dθᴾ_Θ = -FT(3991.86795711963) / ((θᴾᵐ + FT(273.15)) * gibbs_second_temperature_derivative(Sᴬ, θᴾᵐ))

    θᴾ  = θᴾⁿ - ΔΘ * dθᴾ_Θ
    ΔΘ  = Θ_from_θᴾ(Sᴬ, θᴾ) - Θ
    θᴾⁿ = θᴾ
    θᴾ  = θᴾⁿ - ΔΘ * dθᴾ_Θ

    return θᴾ
end
