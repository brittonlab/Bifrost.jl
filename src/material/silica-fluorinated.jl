"""
Material properties for fluorinated silica glass.

This file defines fluorinated silica glass, defined by a doping fraction
of fluorine into a silica base.

Units (SI unless noted):
- λ                     wavelength in m
- T_K                   temperature in K
- x_f                   fluorine molar fraction (dimensionless): fluorine atoms per
                        fluorine-plus-silicon atoms, see `SilicaFluorinatedGlass`
- refractive indices, Poisson ratio, photoelastic constants: dimensionless
- cte                   1/K
- softening_temperature  K
- youngs_modulus        Pa
- nonlinear_refractive_index (n_2)  m²/W

[Example usage]

glass = SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.01))   # 1 wt% F
T_K = 293.15                                                               # 20–30 °C
λ = 1550e-9
n = refractive_index(glass, λ, T_K)
"""

# Standard atomic weights (IUPAC), g/mol.
const _ATOMIC_WEIGHT_SI = 28.085
const _ATOMIC_WEIGHT_O = 15.999
const _ATOMIC_WEIGHT_F = 18.998403162

# Fluorine weight fraction of SiF₄, the composition with every oxygen replaced.
const _FLUORINE_WEIGHT_FRACTION_SIF4 =
    4 * _ATOMIC_WEIGHT_F / (_ATOMIC_WEIGHT_SI + 4 * _ATOMIC_WEIGHT_F)
const FLUORINE_WEIGHT_FRACTION_RANGE =
    ValidRange(0.0, _FLUORINE_WEIGHT_FRACTION_SIF4, "fluorine weight fraction")

# Fluorine weight fraction `w` → molar fraction. With `y` fluorine per silicon the glass
# is SiO_{2−y/2}F_y, so w = y·M_F / (M_Si + (2 − y/2)·M_O + y·M_F), solved for y.
function _fluorine_fraction_weight_to_molar(w)
    M_SiO₂ = _ATOMIC_WEIGHT_SI + 2 * _ATOMIC_WEIGHT_O
    y = w * M_SiO₂ / (_ATOMIC_WEIGHT_F - w * (_ATOMIC_WEIGHT_F - _ATOMIC_WEIGHT_O / 2))
    return y / (1 + y)
end

# Fluorine molar fraction `x` → weight fraction; the inverse of the above.
function _fluorine_fraction_molar_to_weight(x)
    y = x / (1 - x)
    return y * _ATOMIC_WEIGHT_F /
           (_ATOMIC_WEIGHT_SI + (2 - y / 2) * _ATOMIC_WEIGHT_O + y * _ATOMIC_WEIGHT_F)
end

"""
    fluorine_fraction_weight_to_molar(w_f)

The fluorine molar fraction of fluorinated silica whose fluorine weight fraction is
`w_f`, both dimensionless.

The molar fraction is the one [`SilicaFluorinatedGlass`](@ref) takes: fluorine atoms per
fluorine-plus-silicon atoms, each pair of fluorine replacing one oxygen. One weight percent
is about 3.08 mol%. Throws `ArgumentError` outside `FLUORINE_WEIGHT_FRACTION_RANGE`, which
ends at SiF₄.
"""
fluorine_fraction_weight_to_molar(w_f) =
    _fluorine_fraction_weight_to_molar(_check_range(w_f, FLUORINE_WEIGHT_FRACTION_RANGE))

# Three-term Sellmeier fits (oscillator strength, oscillator wavelength in µm) at 20 °C of
# bulk silica doped with 1 and 2 wt% fluorine and of the authors' silica reference:
# bibkey:fleming1983a, Table II.
const _FLEMING_WOOD_SELLMEIER_SILICA =
    ((0.69681, 0.06853), (0.40817, 0.11612), (0.89493, 9.9140))
const _FLEMING_WOOD_SELLMEIER_F1WT =
    ((0.69325, 0.06724), (0.39720, 0.11714), (0.86008, 9.7761))
const _FLEMING_WOOD_SELLMEIER_F2WT =
    ((0.67744, 0.06135), (0.40101, 0.12030), (0.87193, 9.8563))

# Fleming & Wood measured both samples over 365–1693.2 nm at about 25 °C and corrected the
# indices to 20 °C with pure silica's temperature coefficients; the silica base
# (SILICA_VALIDITY) starts at 400 nm. The index step is held at its 20 °C value, which
# those few degrees of correction justify over 20–30 °C.
const SILICA_FLUORINATED_VALIDITY = (
    T_K = ValidRange(293.15, 303.15, "temperature"),
    λ = ValidRange(400e-9, 1693.2e-9, "wavelength"),
)

# The measured 0–2 wt% fluorine.
const FLUORINE_MOLAR_FRACTION_RANGE = ValidRange(
    0.0, _fluorine_fraction_weight_to_molar(0.02), "fluorine molar fraction")

"""
    SilicaFluorinatedGlass(x_f)

Silica doped with fluorine molar fraction `x_f`: fluorine atoms per fluorine-plus-silicon
atoms, with each pair of fluorine replacing one oxygen, so the glass is SiO_{2−y/2}F_y
with `y = x_f/(1 − x_f)` fluorine per silicon. Convert a weight fraction with
[`fluorine_fraction_weight_to_molar`](@ref). `x_f` spans the measured 0–2 wt%
(`FLUORINE_MOLAR_FRACTION_RANGE`).

The refractive index is defined at 20–30 °C, and density, acoustic velocity, Young's
modulus and Poisson ratio at 20–26 °C; every other property throws
[`UnsupportedPropertyError`](@ref).
"""
struct SilicaFluorinatedGlass <: AbstractMaterial
    x_f::Float64

    SilicaFluorinatedGlass(x_f::Real) =
        new(_check_range(Float64(x_f), FLUORINE_MOLAR_FRACTION_RANGE))
end

runtime_range(::SilicaFluorinatedGlass) = SILICA_FLUORINATED_VALIDITY

# Index step `(Δn, dΔn/dω)` of fluorine weight fraction `w_f` over silica: quadratic
# Lagrange interpolation in `w_f` through Fleming & Wood's 0, 1 and 2 wt% fits, taken in
# index space so that each fit keeps its own Sellmeier terms.
function _index_step_fluorine(w_f, λ)
    n₀, n₀_dω = _sellmeier_index_from_coefficients_dω(_FLEMING_WOOD_SELLMEIER_SILICA, λ)
    n₁, n₁_dω = _sellmeier_index_from_coefficients_dω(_FLEMING_WOOD_SELLMEIER_F1WT, λ)
    n₂, n₂_dω = _sellmeier_index_from_coefficients_dω(_FLEMING_WOOD_SELLMEIER_F2WT, λ)
    w₁, w₂ = 0.01, 0.02
    ℓ₁ = w_f * (w₂ - w_f) / (w₁ * (w₂ - w₁))
    ℓ₂ = w_f * (w_f - w₁) / (w₂ * (w₂ - w₁))
    Δn = ℓ₁ * (n₁ - n₀) + ℓ₂ * (n₂ - n₀)
    Δn_dω = ℓ₁ * (n₁_dω - n₀_dω) + ℓ₂ * (n₂_dω - n₀_dω)
    return (Δn, Δn_dω)
end

"""
    _refractive_index(material::SilicaFluorinatedGlass, λ, T_K)
    refractive_index(material::SilicaFluorinatedGlass, λ, T_K)
    refractive_index_dω(material::SilicaFluorinatedGlass, λ, T_K)

Fluorinated silica refractive index: the [`SiO2`](@ref) index plus the fluorine index step
measured in [bibkey:fleming1983a](@cite).

The step is the quadratic Lagrange interpolant in fluorine weight fraction through the
indices of Fleming & Wood's Sellmeier fits at 0, 1 and 2 wt% (their Table II), each
less their silica reference, so it is exact at those three compositions.

`λ` is wavelength in m, within 400–1693.2 nm. `T_K` is temperature in K, within
293.15–303.15 K (20–30 °C). Fleming & Wood's indices are referred to 20 °C; the step keeps
that value and only the `SiO2` index varies with temperature.
`refractive_index` returns a dimensionless refractive index.
`refractive_index_dω` returns d(n)/dω in s.
"""
function _refractive_index(material::SilicaFluorinatedGlass, λ, T_K)
    _check_range((; T_K, λ), SILICA_FLUORINATED_VALIDITY)
    n_silica, n_silica_dω = _refractive_index(SiO2(), λ, T_K)
    w_f = _fluorine_fraction_molar_to_weight(material.x_f)
    Δn, Δn_dω = _index_step_fluorine(w_f, λ)
    return (n_silica + Δn, n_silica_dω + Δn_dω)
end

function refractive_index(material::SilicaFluorinatedGlass, λ, T_K)
    return _refractive_index(material, λ, T_K)[1]
end

function refractive_index_dω(material::SilicaFluorinatedGlass, λ, T_K)
    return _refractive_index(material, λ, T_K)[2]
end

#################################################
#
# Elastic and acoustic properties
#
#################################################

# bibkey:wei2003a: four VAD
# silica samples, the first undoped. Table 1: index at 633 nm (He–Ne). Table 2, at 23 °C:
# density (kg/m³), longitudinal and shear velocities (m/s), and their temperature
# coefficients over 20–26 °C (m/s per K); density did not change measurably over 20–26 °C.
const _WEI_INDEX_633NM = (1.4589, 1.4554, 1.4524, 1.4512)
const _WEI_DENSITY = (2201.5, 2197.3, 2193.1, 2191.5)
const _WEI_VELOCITY_LONGITUDINAL = (5945.5, 5824.0, 5730.2, 5654.5)
const _WEI_VELOCITY_SHEAR = (3751.1, 3665.0, 3581.6, 3539.5)
const _WEI_VELOCITY_LONGITUDINAL_DT = (0.69, 0.74, 0.76, 0.85)
const _WEI_VELOCITY_SHEAR_DT = (0.28, 0.30, 0.31, 0.35)
const _WEI_TEMPERATURE_K = 296.15
const FLUORINE_ELASTIC_TEMPERATURE_RANGE =
    ValidRange(293.15, 299.15, "temperature for fluorinated-silica elastic properties")

# Fluorine weight fraction whose index step at `λ` is `Δn`, by bisection over the measured
# 0–2 wt%, where the step falls monotonically.
function _fluorine_weight_fraction_from_index_step(Δn, λ)
    lo, hi = 0.0, 0.02
    for _ in 1:60
        mid = (lo + hi) / 2
        _index_step_fluorine(mid, λ)[1] > Δn ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

# Wei assigned his compositions from the index on an unstated basis. Each sample is placed
# instead at the composition whose Fleming & Wood index step matches its measured 633 nm
# step, so both sources share one composition scale.
const _WEI_FLUORINE_MOLAR_FRACTION = map(_WEI_INDEX_633NM) do n
    w_f = _fluorine_weight_fraction_from_index_step(n - _WEI_INDEX_633NM[1], 632.8e-9)
    _fluorine_fraction_weight_to_molar(w_f)
end
const FLUORINE_ELASTIC_MOLAR_FRACTION_RANGE = ValidRange(
    0.0, maximum(_WEI_FLUORINE_MOLAR_FRACTION),
    "fluorine molar fraction for fluorinated-silica elastic properties")

# Least-squares line `(intercept, slope)` through the points `(xs[i], ys[i])`.
function _fit_line(xs, ys)
    x̄ = sum(xs) / length(xs)
    ȳ = sum(ys) / length(ys)
    slope = sum((x - x̄) * (y - ȳ) for (x, y) in zip(xs, ys)) /
            sum((x - x̄)^2 for x in xs)
    return (ȳ - slope * x̄, slope)
end

const _WEI_LINE_DENSITY = _fit_line(_WEI_FLUORINE_MOLAR_FRACTION, _WEI_DENSITY)
const _WEI_LINE_VELOCITY_LONGITUDINAL =
    _fit_line(_WEI_FLUORINE_MOLAR_FRACTION, _WEI_VELOCITY_LONGITUDINAL)
const _WEI_LINE_VELOCITY_SHEAR =
    _fit_line(_WEI_FLUORINE_MOLAR_FRACTION, _WEI_VELOCITY_SHEAR)
const _WEI_LINE_VELOCITY_LONGITUDINAL_DT =
    _fit_line(_WEI_FLUORINE_MOLAR_FRACTION, _WEI_VELOCITY_LONGITUDINAL_DT)
const _WEI_LINE_VELOCITY_SHEAR_DT =
    _fit_line(_WEI_FLUORINE_MOLAR_FRACTION, _WEI_VELOCITY_SHEAR_DT)

_evaluate_line((intercept, slope), x) = intercept + slope * x

# Density, longitudinal velocity, Young's modulus and Poisson ratio from Wei's lines at
# fluorine molar fraction `x_f` and temperature `T_K`. E and ν follow from ρ, v_L and v_S
# for an isotropic solid.
function _wei_elastic(x_f, T_K)
    ΔT = T_K - _WEI_TEMPERATURE_K
    ρ = _evaluate_line(_WEI_LINE_DENSITY, x_f)
    v_L = _evaluate_line(_WEI_LINE_VELOCITY_LONGITUDINAL, x_f) +
          _evaluate_line(_WEI_LINE_VELOCITY_LONGITUDINAL_DT, x_f) * ΔT
    v_S = _evaluate_line(_WEI_LINE_VELOCITY_SHEAR, x_f) +
          _evaluate_line(_WEI_LINE_VELOCITY_SHEAR_DT, x_f) * ΔT
    ν = (v_L^2 - 2 * v_S^2) / (2 * (v_L^2 - v_S^2))
    E = 2 * ρ * v_S^2 * (1 + ν)
    return (; ρ, v_L, E, ν)
end

# Each elastic property of `glass` relative to Wei's undoped value at 23 °C. Scaling the
# SiO2 constants by these ratios reproduces SiO2() at x_f = 0 and 23 °C.
function _elastic_ratios_fluorine(glass::SilicaFluorinatedGlass, T_K)
    _check_range(glass.x_f, FLUORINE_ELASTIC_MOLAR_FRACTION_RANGE)
    _check_range(T_K, FLUORINE_ELASTIC_TEMPERATURE_RANGE)
    return map(/, _wei_elastic(glass.x_f, T_K), _wei_elastic(0.0, _WEI_TEMPERATURE_K))
end

"""
    density(glass::SilicaFluorinatedGlass, T_K)
    velocity_acoustic(glass::SilicaFluorinatedGlass, T_K)
    youngs_modulus(glass::SilicaFluorinatedGlass, T_K)
    poisson_ratio(glass::SilicaFluorinatedGlass, T_K)

Density in kg/m³, longitudinal acoustic velocity in m/s, Young's modulus in Pa, and the
dimensionless Poisson ratio of fluorinated silica: the [`SiO2`](@ref) value scaled by the
change measured in [bibkey:wei2003a](@cite).

Wei's samples are placed on the [`SilicaFluorinatedGlass`](@ref) composition scale through
their measured index steps; each property is a straight line in `x_f` through them.
`T_K` is temperature in K, within Wei's 20–26 °C, over which his measured velocity
temperature coefficients apply. `x_f` is limited to his most doped sample
(`FLUORINE_ELASTIC_MOLAR_FRACTION_RANGE`, about 4.8 mol%).
"""
density(glass::SilicaFluorinatedGlass, T_K) =
    SILICA_DENSITY * _elastic_ratios_fluorine(glass, T_K).ρ

velocity_acoustic(glass::SilicaFluorinatedGlass, T_K) =
    SILICA_VELOCITY_ACOUSTIC * _elastic_ratios_fluorine(glass, T_K).v_L

youngs_modulus(glass::SilicaFluorinatedGlass, T_K) =
    SILICA_YOUNGS_MODULUS * _elastic_ratios_fluorine(glass, T_K).E

poisson_ratio(glass::SilicaFluorinatedGlass, T_K) =
    SILICA_POISSON_RATIO * _elastic_ratios_fluorine(glass, T_K).ν

#################################################
#
# Unsupported properties
#
#################################################

_unsupported(name) = throw(UnsupportedPropertyError(name, "fluorine-doped silica"))

# Measured only below 750 °C, with heating/cooling hysteresis above ~450 °C that depends on
# annealing bibkey:bachmann1988a. The frozen-in stress terms would read this value as the
# mean expansion from the setting point down, which these data cannot supply.
cte(::SilicaFluorinatedGlass, _) = _unsupported("cte")

# No measured fluorinated-silica data for the properties below.
softening_temperature(::SilicaFluorinatedGlass, _) = _unsupported("softening_temperature")

photoelastic_constants(::SilicaFluorinatedGlass, _) = _unsupported("photoelastic_constants")

nonlinear_refractive_index(::SilicaFluorinatedGlass, _, _) =
    _unsupported("nonlinear_refractive_index")
