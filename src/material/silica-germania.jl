"""
Material properties for silica-germania binary glasses.

This file defines mixtures of pure silica SiO2 and pure germania GeO2
defined by a doping fraction of germania into a silica base.

Units (SI unless noted):
- λ                     wavelength in m
- T_K                   temperature in K
- x_ge                  germania molar fraction (dimensionless, 0..0.05)
- refractive indices, Poisson ratio, photoelastic constants: dimensionless
- cte                   1/K
- softening_temperature  K
- youngs_modulus        Pa
- nonlinear_refractive_index (n_2)  m²/W

[Example usage]

glass = SilicaGermaniaGlass(0.036)   # 3.6 mol% GeO2 in SiO2
T_K = 297.15
λ = 1550e-9
n = refractive_index(glass, λ, T_K)
cte_value = cte(glass, T_K)
"""

# Bifrost's choice of composition range, not a published limit.
const GERMANIA_FRACTION_RANGE = ValidRange(0.0, 0.05, "germania molar fraction")
# Composition validity of the linear refractive-index mixing, kept distinct from
# the general composition range above: the same ≤5 mol% bound today, but these are
# genuinely different physics whose ranges may in time diverge.
const GERMANIA_FRACTION_REFRACTIVE_INDEX_RANGE =
    ValidRange(0.0, 0.05, "germania molar fraction for refractive index")

struct SilicaGermaniaGlass <: AbstractMaterial
    x_ge::Float64

    SilicaGermaniaGlass(x_ge::Real) =
        new(_check_range(Float64(x_ge), GERMANIA_FRACTION_RANGE))
end

# Intersection of SILICA_VALIDITY and GERMANIA_VALIDITY, precomputed once so the
# per-call validity check stays a constant NamedTuple lookup (no runtime union/map).
const SILICA_GERMANIA_VALIDITY = (
    T_K = ValidRange(
        max(SILICA_VALIDITY.T_K.lo, GERMANIA_VALIDITY.T_K.lo),
        min(SILICA_VALIDITY.T_K.hi, GERMANIA_VALIDITY.T_K.hi),
        "temperature",
    ),
    λ = ValidRange(
        max(SILICA_VALIDITY.λ.lo, GERMANIA_VALIDITY.λ.lo),
        min(SILICA_VALIDITY.λ.hi, GERMANIA_VALIDITY.λ.hi),
        "wavelength",
    ),
)
runtime_range(::SilicaGermaniaGlass) = SILICA_GERMANIA_VALIDITY

#################################################
#
# Refractive Index
#
#################################################

"""
    _refractive_index(glass::SilicaGermaniaGlass, λ, T_K)
    refractive_index(glass::SilicaGermaniaGlass, λ, T_K)
    refractive_index_dω(glass::SilicaGermaniaGlass, λ, T_K)

Silica-germania refractive index.

`λ` is wavelength in m. `T_K` is temperature in K.
`refractive_index` returns a dimensionless refractive index.
`refractive_index_dω` returns d(n)/dω in s.
"""
function _refractive_index(glass::SilicaGermaniaGlass, λ, T_K)
    _check_range(glass.x_ge, GERMANIA_FRACTION_REFRACTIVE_INDEX_RANGE)
    _check_range((; T_K, λ), runtime_range(glass))
    n_silica, n_silica_dω = _refractive_index(SiO2(), λ, T_K)
    n_germania, n_germania_dω = _refractive_index(GeO2(), λ, T_K)
    # The index mixes linearly in molar fraction: measured indices are nearly linear in
    # composition (bibkey:huang1978a, Sec. 4). bibkey:fleming1984a mixes the Sellmeier
    # coefficients instead, and finds a linear relation fits the data as well up to
    # 15 mol% (Fig. 4).
    n = _interpolate_scalar(n_silica, n_germania, glass.x_ge)
    n_dω = _interpolate_scalar(n_silica_dω, n_germania_dω, glass.x_ge)
    return (n, n_dω)
end

function refractive_index(glass::SilicaGermaniaGlass, λ, T_K)
    return _refractive_index(glass, λ, T_K)[1]
end

function refractive_index_dω(glass::SilicaGermaniaGlass, λ, T_K)
    return _refractive_index(glass, λ, T_K)[2]
end

#################################################
#
# Other Material Properties
#
#################################################

cte(glass::SilicaGermaniaGlass, T_K) = _constant_in_temperature(glass, T_K,
    _interpolate_scalar(SILICA_CTE, GERMANIA_CTE, glass.x_ge))

softening_temperature(glass::SilicaGermaniaGlass, T_K) =
    _constant_in_temperature(glass, T_K, _interpolate_scalar(
        SILICA_SOFTENING_TEMPERATURE_K, GERMANIA_SOFTENING_TEMPERATURE_K, glass.x_ge))

poisson_ratio(glass::SilicaGermaniaGlass, T_K) = _constant_in_temperature(glass, T_K,
    _interpolate_scalar(SILICA_POISSON_RATIO, GERMANIA_POISSON_RATIO, glass.x_ge))

photoelastic_constants(glass::SilicaGermaniaGlass, T_K) =
    _constant_in_temperature(glass, T_K, _interpolate_pair(
        SILICA_PHOTOELASTIC_CONSTANTS, GERMANIA_PHOTOELASTIC_CONSTANTS, glass.x_ge))

youngs_modulus(glass::SilicaGermaniaGlass, T_K) = _constant_in_temperature(glass, T_K,
    _interpolate_scalar(SILICA_YOUNGS_MODULUS, GERMANIA_YOUNGS_MODULUS, glass.x_ge))

# Density mixes molar-linearly between the endpoints, like the other binary-glass
# properties above. Acoustic velocity instead follows the doping law of
# bibkey:kobyakov2010a, Eq. 34: GeO₂ lowers vA as 0.078·Δ% with index step
# Δ% ≈ 10·x_ge bibkey:huang1978a ⇒ vA ≈ vA_silica·(1 − 0.78·x_ge) — steeper than an
# endpoint interpolation and matching the trend of bibkey:nikles1997a; a low-doping
# linearization valid over the ≤5 mol% range. C₁₁ derives from ρ and vA.
const GEO2_VELOCITY_ACOUSTIC_DOPING_SLOPE = 0.78   # per mole fraction GeO₂
# Validity of the linear doping law: the ≤5 mol% GeO₂ range over which it is
# calibrated (enforced in velocity_acoustic).
const GEO2_VELOCITY_ACOUSTIC_DOPING_RANGE =
    ValidRange(0.0, 0.05, "GeO2 velocity acoustic doping range")

density(glass::SilicaGermaniaGlass, T_K) = _constant_in_temperature(glass, T_K,
    _interpolate_scalar(SILICA_DENSITY, GERMANIA_DENSITY, glass.x_ge))

function velocity_acoustic(glass::SilicaGermaniaGlass, T_K)
    _check_range(glass.x_ge, GEO2_VELOCITY_ACOUSTIC_DOPING_RANGE)
    return _constant_in_temperature(glass, T_K,
        SILICA_VELOCITY_ACOUSTIC * (1 - GEO2_VELOCITY_ACOUSTIC_DOPING_SLOPE * glass.x_ge))
end

# GeO₂ raises n₂ slightly (pure GeO₂ is ≈2–3× silica), but at telecom-grade core
# doping (≤5 mol%) the increase is a few percent and is neglected here — the
# silica value SILICA_N2 is used.
function nonlinear_refractive_index(glass::SilicaGermaniaGlass, λ, T_K)
    _check_range(λ, SILICA_N2_VALIDITY)
    return _constant_in_temperature(glass, T_K, SILICA_N2)
end

"""
    brillouin_gain_peak(glass::SilicaGermaniaGlass, λ, T_K;
                        linewidth_Hz=brillouin_linewidth(glass, T_K)) -> m/W

Bulk peak Brillouin power gain `2π n⁷ p₁₂² / (c λ² ρ v_A Δν_B)` from the
material refractive index `n`, photoelastic coefficient `p₁₂`, density `ρ`
(kg/m³), and longitudinal sound speed `v_A` (m/s). `λ` is vacuum wavelength
(m), `T_K` temperature (K), and `linewidth_Hz` the finite, positive gain FWHM
`Δν_B` (Hz), defaulting to [`brillouin_linewidth`](@ref) (25 MHz).
Optical–acoustic mode overlap and polarization averaging are not included.
[bibkey:cavillon2016a](@cite), Eq. (1).
"""
function brillouin_gain_peak(glass::SilicaGermaniaGlass, λ, T_K;
                             linewidth_Hz = brillouin_linewidth(glass, T_K))
    _mcm_allfinite(linewidth_Hz) && _mcm_pmin(linewidth_Hz) > 0 ||
        throw(ArgumentError(
            "Brillouin linewidth_Hz must be finite and positive; got $linewidth_Hz"))
    n = refractive_index(glass, λ, T_K)
    _, p12 = photoelastic_constants(glass, T_K)
    ρ = density(glass, T_K)
    v = velocity_acoustic(glass, T_K)
    return 2π * n^7 * p12^2 / (u.c * λ^2 * ρ * v * linewidth_Hz)
end

"""
    brillouin_linewidth(glass::SilicaGermaniaGlass, T_K) -> Hz

Brillouin gain FWHM linewidth. Returns the fused-silica value
[`SILICA_BRILLOUIN_LINEWIDTH_HZ`](@ref) across the supported ≤5 mol% GeO₂ range,
where the doping dependence is within measurement scatter; it grows strongly only
at heavy doping (≈28→98 MHz over 3.6→98 mol%, [bibkey:deroh2018a](@cite)), a range the
material model rejects at construction. `T_K` is temperature in K, inside the glass's
temperature window; outside it, the call throws `ArgumentError`.
"""
brillouin_linewidth(glass::SilicaGermaniaGlass, T_K) =
    _constant_in_temperature(glass, T_K, SILICA_BRILLOUIN_LINEWIDTH_HZ)
