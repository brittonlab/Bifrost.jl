"""
Material properties for pure silica SiO2 glass.

Units (SI unless noted):
- λ                     wavelength in m
- T_K                   temperature in K
- refractive indices, Poisson ratio, photoelastic constants: dimensionless
- cte                   1/K
- softening_temperature  K
- youngs_modulus        Pa
- nonlinear_refractive_index (n_2)  m²/W

[Example usage]

glass = SiO2()
T_K = 297.15
λ = 1550e-9
n = refractive_index(glass, λ, T_K)
cte_value = cte(glass, T_K)
"""

# Sellmeier polynomial coefficients from bibkey:leviton2006a.
const _SILICA_SELLMEIER_B_COEFFS = (
    (1.10127, -4.94251e-5, 5.27414e-7, -1.59700e-9, 1.75949e-12),
    (1.78752e-5, 4.76391e-5, -4.49019e-7, 1.44546e-9, -1.57223e-12),
    (7.93552e-1, -1.27815e-3, 1.84595e-5, -9.20275e-8, 1.48829e-10)
)

const _SILICA_SELLMEIER_C_COEFFS = (
    (-8.906e-2, 9.0873e-6, -6.53638e-8, 7.77072e-11, 6.84605e-14),
    (2.97562e-1, -8.59578e-4, 6.59069e-6, -1.09482e-8, 7.85145e-13),
    (9.34454, -7.09788e-3, 1.01968e-4, -5.07660e-7, 8.21348e-10)
)

# Thermal expansion: bibkey:napiorkowski2023a, with Eq. 9.
const SILICA_CTE = 5.4e-7

# bibkey:urbanczyk2001a, Sec. 4; bibkey:gupta2006a, Sec. 4.
const SILICA_SOFTENING_TEMPERATURE_K = 1100.0 + 273.15

# Poisson ratio, photoelastic constants, and Young's modulus: bibkey:dianov2005a,
# Table I.
const SILICA_POISSON_RATIO = 0.170

const SILICA_PHOTOELASTIC_CONSTANTS = (0.121, 0.270)

const SILICA_YOUNGS_MODULUS = 74e9

# Fused-silica acoustic properties (room T). ρ: bibkey:huang1978a. vA:
# bibkey:kobyakov2010a (Eq. 34).
const SILICA_DENSITY = 2202.0              # kg/m³
const SILICA_VELOCITY_ACOUSTIC = 5944.0    # m/s

# Bound-electronic Kerr nonlinear index of fused silica, roughly constant across
# its validity window. Source: bibkey:milam1998a (the total including the
# nuclear/Raman part is ≈2.7e-20 m²/W). Fig. 1 constrains the value to ~400–1600 nm.
const SILICA_N2 = 2.2e-20                              # m²/W
const SILICA_N2_VALIDITY = ValidRange(400e-9, 1600e-9, "wavelength")

# Measured Brillouin properties of fused silica near 1550 nm: bibkey:kobyakov2010a.

"""
    SILICA_BRILLOUIN_LINEWIDTH_HZ

Brillouin gain spectrum FWHM linewidth `Δν_B` of fused silica near
`SILICA_BRILLOUIN_LAMBDA_REF`, in Hz. Source: [bibkey:kobyakov2010a](@cite).
"""
const SILICA_BRILLOUIN_LINEWIDTH_HZ = 25.0e6           # Δν_B FWHM (Hz)

"""
    SILICA_BRILLOUIN_GAIN_PEAK

Peak Brillouin gain coefficient `g_B` of fused silica near
`SILICA_BRILLOUIN_LAMBDA_REF`, in m/W. Source: [bibkey:kobyakov2010a](@cite).
"""
const SILICA_BRILLOUIN_GAIN_PEAK = 5.0e-11             # peak g_B (m/W)

"""
    SILICA_BRILLOUIN_LAMBDA_REF

Reference vacuum wavelength, in meters, for
[`SILICA_BRILLOUIN_LINEWIDTH_HZ`](@ref) and [`SILICA_BRILLOUIN_GAIN_PEAK`](@ref).
"""
const SILICA_BRILLOUIN_LAMBDA_REF = 1550e-9            # reference wavelength (m)

"""
    SiO2()

Represent pure fused silica.
"""
struct SiO2 <: AbstractMaterial end

#################################################
#
# Refractive Index
#
#################################################

# Validity window of the fused-silica model bibkey:leviton2006a, measured over
# 30 - 310 K and 0.4 – 2.6 um.
# The range of validity is an estimate. 
const SILICA_VALIDITY = (
    T_K = ValidRange(30.0, 325.0, "temperature"),
    λ = ValidRange(400e-9, 2600e-9, "wavelength"),
)
runtime_range(::SiO2) = SILICA_VALIDITY

function _sellmeier_coefficients(::SiO2, T_K)
    return _evaluate_sellmeier_polynomials(
        _SILICA_SELLMEIER_B_COEFFS,
        _SILICA_SELLMEIER_C_COEFFS,
        T_K
    )
end

"""
    _refractive_index(material::SiO2, λ, T_K)
    refractive_index(material::SiO2, λ, T_K)
    refractive_index_dω(material::SiO2, λ, T_K)

Pure silica refractive index.

`λ` is wavelength in m. `T_K` is temperature in K.
`refractive_index` returns a dimensionless refractive index.
`refractive_index_dω` returns d(n)/dω in s.
"""
function _refractive_index(material::SiO2, λ, T_K)
    _check_range((; T_K, λ), SILICA_VALIDITY)
    return _sellmeier_index_from_coefficients_dω(_sellmeier_coefficients(material, T_K), λ)
end

function refractive_index(material::SiO2, λ, T_K)
    return _refractive_index(material, λ, T_K)[1]
end

function refractive_index_dω(material::SiO2, λ, T_K)
    return _refractive_index(material, λ, T_K)[2]
end

#################################################
#
# Other Material Properties
#
#################################################

cte(m::SiO2, T_K) = _constant_in_temperature(m, T_K, SILICA_CTE)
softening_temperature(m::SiO2, T_K) =
    _constant_in_temperature(m, T_K, SILICA_SOFTENING_TEMPERATURE_K)
poisson_ratio(m::SiO2, T_K) = _constant_in_temperature(m, T_K, SILICA_POISSON_RATIO)
photoelastic_constants(m::SiO2, T_K) =
    _constant_in_temperature(m, T_K, SILICA_PHOTOELASTIC_CONSTANTS)
youngs_modulus(m::SiO2, T_K) = _constant_in_temperature(m, T_K, SILICA_YOUNGS_MODULUS)
density(m::SiO2, T_K) = _constant_in_temperature(m, T_K, SILICA_DENSITY)
velocity_acoustic(m::SiO2, T_K) =
    _constant_in_temperature(m, T_K, SILICA_VELOCITY_ACOUSTIC)

function nonlinear_refractive_index(m::SiO2, λ, T_K)
    _check_range(λ, SILICA_N2_VALIDITY)
    return _constant_in_temperature(m, T_K, SILICA_N2)
end
