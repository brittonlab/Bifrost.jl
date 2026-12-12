"""
Material properties for pure germania GeO2 glass.

Units (SI unless noted):
- λ                     wavelength in m
- T_K                   temperature in K
- refractive indices, Poisson ratio, photoelastic constants: dimensionless
- cte                   1/K
- softening_temperature  K
- youngs_modulus        Pa
- nonlinear_refractive_index (n_2)  m²/W

[Example usage]

glass = GeO2()
T_K = 297.15
λ = 1550e-9
n = refractive_index(glass, λ, T_K)
cte_value = cte(glass, T_K)
"""

# Sellmeier coefficients from bibkey:fleming1984a.
const _GERMANIA_SELLMEIER_COEFFICIENTS = (
    (0.80686642, 0.068972606),
    (0.71815848, 0.15396605),
    (0.85416831, 11.841931)
)

const GERMANIA_REFERENCE_TEMPERATURE_K = 297.15

# Thermal expansion: bibkey:napiorkowski2023a, Eq. 9.
const GERMANIA_CTE = 10e-6

# Not the softening temperature of germania glass, whose glass transition lies at
# 513-650 °C (bibkey:dianov2005a, Table I). It is the end member that makes the linear
# molar mix with silica's 1100 °C fall 10 °C per mol% of GeO2, the rate measured below
# 25 mol% (bibkey:urbanczyk2001a, Sec. 4; bibkey:gupta2006a, Sec. 4), and so it is
# meaningful only in that mix, over Bifrost's 0-5 mol% range.
const GERMANIA_SOFTENING_TEMPERATURE_K = 100.0 + 273.15

# Poisson ratio, photoelastic constants, and Young's modulus: bibkey:dianov2005a,
# Table I.
const GERMANIA_POISSON_RATIO = 0.212

const GERMANIA_PHOTOELASTIC_CONSTANTS = (0.130, 0.288)

const GERMANIA_YOUNGS_MODULUS = 45.5e9

# Fused-germania acoustic properties (room T). ρ: bibkey:huang1978a. vA from ν_B≈24 GHz
# (514.5 nm, n≈1.6) in bibkey:guimbretiere2012a.
const GERMANIA_DENSITY = 3604.0            # kg/m³
const GERMANIA_VELOCITY_ACOUSTIC = 3860.0  # m/s

const GERMANIA_N2 = 4.6e-20

struct GeO2 <: AbstractMaterial end

#################################################
#
# Pure Germania GeO2 Refractive Index
#
#################################################

# Combined validity window: the intersection of the Sellmeier model bibkey:fleming1984a
# and the thermo-optic model bibkey:rego2024a.
# The range of validity is an estimate. 
# - The base n was only measured around 24°C.
# - The thermo-optic coefficient of bulk germania is estimated for 200-300 K from
#   grating measurements on SMF-28 fiber.
const GERMANIA_VALIDITY = (
    T_K = ValidRange(200.0, 325.0, "temperature"),
    λ = ValidRange(1300e-9, 1700e-9, "wavelength"),
)
runtime_range(::GeO2) = GERMANIA_VALIDITY

# The integral from Tref to T_K of the bulk-germania fit
# dn/dT = 6.2153e-13 T³ − 5.3387e-10 T² + 1.6554e-7 T, in 1/K with T in K
# (bibkey:rego2024a, Fig. 6).
function _thermo_optic_index_shift(material::GeO2, T_K)
    Tref = GERMANIA_REFERENCE_TEMPERATURE_K
    return 6.2153e-13 / 4 * (T_K^4 - Tref^4) -
           5.3387e-10 / 3 * (T_K^3 - Tref^3) +
           1.6554e-7 / 2 * (T_K^2 - Tref^2)
end

function _sellmeier_coefficients(::GeO2, T_K)
    return _evaluate_sellmeier_constants(_GERMANIA_SELLMEIER_COEFFICIENTS, T_K)
end

"""
    _refractive_index(material::GeO2, λ, T_K)
    refractive_index(material::GeO2, λ, T_K)
    refractive_index_dω(material::GeO2, λ, T_K)

Pure germania refractive index.

`λ` is wavelength in m. `T_K` is temperature in K.
`refractive_index` returns a dimensionless refractive index.
`refractive_index_dω` returns d(n)/dω in s.
"""
function _refractive_index(material::GeO2, λ, T_K)
    _check_range((; T_K, λ), GERMANIA_VALIDITY)
    base_coeffs = _sellmeier_coefficients(material, T_K)
    base = _sellmeier_index_from_coefficients_dω(base_coeffs, λ)
    n = base[1] + _thermo_optic_index_shift(material, T_K)
    n_dω = base[2]
    return (n, n_dω)
end

function refractive_index(material::GeO2, λ, T_K)
    return _refractive_index(material, λ, T_K)[1]
end

function refractive_index_dω(material::GeO2, λ, T_K)
    return _refractive_index(material, λ, T_K)[2]
end

#################################################
#
# Other Material Properties
#
#################################################

cte(m::GeO2, T_K) = _constant_in_temperature(m, T_K, GERMANIA_CTE)
softening_temperature(m::GeO2, T_K) =
    _constant_in_temperature(m, T_K, GERMANIA_SOFTENING_TEMPERATURE_K)
poisson_ratio(m::GeO2, T_K) = _constant_in_temperature(m, T_K, GERMANIA_POISSON_RATIO)
photoelastic_constants(m::GeO2, T_K) =
    _constant_in_temperature(m, T_K, GERMANIA_PHOTOELASTIC_CONSTANTS)
youngs_modulus(m::GeO2, T_K) = _constant_in_temperature(m, T_K, GERMANIA_YOUNGS_MODULUS)
density(m::GeO2, T_K) = _constant_in_temperature(m, T_K, GERMANIA_DENSITY)
velocity_acoustic(m::GeO2, T_K) =
    _constant_in_temperature(m, T_K, GERMANIA_VELOCITY_ACOUSTIC)

nonlinear_refractive_index(::GeO2, _, _) =
    throw(UnsupportedPropertyError("nonlinear_refractive_index", "germania"))
