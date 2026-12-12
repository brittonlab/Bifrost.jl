"""
Local optical properties of an ideal step-index fiber cross section.

The baseline object is a circular step-index fiber cross section described by
core/cladding materials and diameters. Perturbations such as core ellipticity,
bending, axial tension, and twist are handled by separate functions with
explicit arguments rather than stored on the type.

Example
-------
fiber = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    manufacturer = "Corning",
    model_number = "SMF-like"
)

λ = 1550e-9
T = 297.15

v = normalized_frequency(fiber, λ, T)
β = propagation_constant(fiber, λ, T)
Aeff = mode_area_eff(fiber, λ, T)         # effective area in m²
Δβ_bend = birefringence_bending(fiber, λ, T; bend_curvature_per_m = 1 / 0.03) +
    birefringence_tension_axial(fiber, λ, T; bend_curvature_per_m = 1 / 0.03,
                                axial_tension_N = 0.5)
"""

#################################################
#
# Base Constants and Structure
#
#################################################

const STEP_INDEX_GLASS = Union{SilicaGermaniaGlass, SilicaFluorinatedGlass}
const LP11_CUTOFF_V = 2.405
const MARCUSE_V_MIN = 1.2
const MARCUSE_V_MAX = 2.4

"""
    StepIndexCrossSection(core_material, cladding_material, core_diameter_m,
                          cladding_diameter_m; kwargs...)

Ideal step-index fiber cross section.

`core_diameter_m` and `cladding_diameter_m` are diameters in meters. The optional
`ellipticity_axis_ratio` is dimensionless and is expressed as major/minor, so it
must be at least one. `ellipticity_axis_angle` is the major-axis angle in radians
in the local transverse frame. The `manufacturer` and `model_number` fields are
informational and do not enter the optical calculations.
"""
struct StepIndexCrossSection{T<:Real} <: FiberCrossSection
    manufacturer::Union{Nothing, String}
    model_number::Union{Nothing, String}
    core_material::STEP_INDEX_GLASS
    cladding_material::STEP_INDEX_GLASS
    core_diameter_m::T
    cladding_diameter_m::T
    # Intrinsic transverse core ellipticity. `ellipticity_axis_ratio` is the
    # major/minor magnitude and must be ≥ 1 (1 ⇒ circular ⇒ no ellipticity
    # birefringence). Requiring ≥ 1 makes the major axis — and hence the angle
    # below — unambiguous: an ellipse with ratio r < 1 is the same object as
    # ratio 1/r rotated 90°, so callers express it canonically as ratio ≥ 1.
    # The cross-section returns a *signed* birefringence: for the ellipticity
    # terms a positive value means the major axis is the slow axis. The fiber
    # generator places it on this angle.

    # `ellipticity_axis_angle` (rad) is the **major-axis** orientation in the
    # local transverse frame, canonical in [0, π) (an ellipse is 180°-symmetric).
    # When ellipticity_axis_angle = 0 the core's major axis is aligned with the
    # transported-frame axis e1 (`bishop_e1`); increasing the angle rotates it
    # toward e2 (`bishop_e2`), about the propagation tangent.

    ellipticity_axis_ratio::T
    ellipticity_axis_angle::T

    function StepIndexCrossSection(
        core_material::STEP_INDEX_GLASS,
        cladding_material::STEP_INDEX_GLASS,
        core_diameter_m::Real,
        cladding_diameter_m::Real;
        manufacturer::Union{Nothing, AbstractString} = nothing,
        model_number::Union{Nothing, AbstractString} = nothing,
        ellipticity_axis_ratio::Real = 1.0,
        ellipticity_axis_angle::Real = 0.0
    )
        core_diameter = validate_positive_length(core_diameter_m, "core diameter")
        cladding_diameter = validate_positive_length(
            cladding_diameter_m, "cladding diameter"
        )
        core_diameter < cladding_diameter || throw(ArgumentError(
            "core diameter must be smaller than cladding diameter"
        ))
        axis_ratio = validate_axis_ratio(ellipticity_axis_ratio)

        T = promote_type(typeof(core_diameter), typeof(cladding_diameter),
                         typeof(axis_ratio), typeof(ellipticity_axis_angle))
        new{T}(
            isnothing(manufacturer) ? nothing : String(manufacturer),
            isnothing(model_number) ? nothing : String(model_number),
            core_material,
            cladding_material,
            core_diameter,
            cladding_diameter,
            axis_ratio,
            ellipticity_axis_angle
        )
    end
end

function Base.show(io::IO, xs::StepIndexCrossSection)
    typename = "StepIndexCrossSection"
    label = _cross_section_label(xs)
    dims = (string("core=", _bifrost_round(xs.core_diameter_m), " m"),
            string("cladding=", _bifrost_round(xs.cladding_diameter_m), " m"))
    _bifrost_show_compact(io, typename, label == typename ? dims : (label, dims...))
end

function Base.show(io::IO, ::MIME"text/plain", xs::StepIndexCrossSection)
    axis_ratio = _bifrost_round(xs.ellipticity_axis_ratio)
    ellipticity = axis_ratio == 1 ? "circular" :
        string("axis_ratio=", axis_ratio, ", axis_angle=",
               _bifrost_round(xs.ellipticity_axis_angle), " rad (major-axis angle)")
    rows = (
        ("manufacturer", repr(xs.manufacturer)),
        ("model_number", repr(xs.model_number)),
        ("core_material", sprint(show, xs.core_material)),
        ("cladding_material", sprint(show, xs.cladding_material)),
        ("core_diameter_m", _bifrost_round(xs.core_diameter_m)),
        ("cladding_diameter_m", _bifrost_round(xs.cladding_diameter_m)),
        ("ellipticity", ellipticity),
    )
    _bifrost_show_full(io, "StepIndexCrossSection", rows)
end

manufacturer(xs::StepIndexCrossSection) = xs.manufacturer
model_number(xs::StepIndexCrossSection) = xs.model_number
cladding_material(xs::StepIndexCrossSection) = xs.cladding_material
cladding_diameter_m(xs::StepIndexCrossSection) = xs.cladding_diameter_m
ellipticity_axis_ratio(xs::StepIndexCrossSection) = xs.ellipticity_axis_ratio
ellipticity_axis_angle(xs::StepIndexCrossSection) = xs.ellipticity_axis_angle

# The LP₁₁ cutoff of a step-index core bounds single-mode guidance from above. Below
# `MARCUSE_V_MIN` the spot-size approximations of `aeff` leave their calibration.
mode_single_V_min(::StepIndexCrossSection) = MARCUSE_V_MIN
mode_single_V_max(::StepIndexCrossSection) = LP11_CUTOFF_V

r_core(fiber::StepIndexCrossSection) = fiber.core_diameter_m / 2

r_cladding(fiber::StepIndexCrossSection) = fiber.cladding_diameter_m / 2

_n_core(fiber::StepIndexCrossSection, λ, T_K) =
    MaterialProperties._refractive_index(fiber.core_material, λ, T_K)

n_core(fiber::StepIndexCrossSection, λ, T_K) = _n_core(fiber, λ, T_K)[1]

n_core_dω(fiber::StepIndexCrossSection, λ, T_K) = _n_core(fiber, λ, T_K)[2]

_n_cladding(fiber::StepIndexCrossSection, λ, T_K) =
    MaterialProperties._refractive_index(fiber.cladding_material, λ, T_K)

n_cladding(fiber::StepIndexCrossSection, λ, T_K) = _n_cladding(fiber, λ, T_K)[1]

n_cladding_dω(fiber::StepIndexCrossSection, λ, T_K) = _n_cladding(fiber, λ, T_K)[2]

#################
#
# Base Quantities 
#
#################

# Normalized frequencies of the LP₀₁ eigenvalue solve: the single-mode envelope
# V < 2.405 with a margin. On it the Newton solve, started at Gloge's closed form, was
# measured to reach machine precision within four steps (worst relative error 1.7e-15
# against bisection); `_LP01_NEWTON_STEPS` keeps two in reserve. Below V ≈ 0.7 Gloge's
# start exceeds V and the first step leaves the domain.
const _LP01_EIGENVALUE_V_DOMAIN =
    ValidRange(1.0, 2.5, "normalized frequency V of the LP₀₁ eigenvalue solve")
const _LP01_NEWTON_STEPS = 6

# The Bessel functions of the LP₀₁ eigenvalue equation, as ascending series cut at a
# fixed term count: arithmetic and `log1p` only, branch-free, so MCM `Particles` lift
# through them like any other formula. Each domain spans, with margin, every argument
# `_lp01_eigenvalue` visits on its V domain, Newton iterates included (measured
# U ∈ [0.967, 1.695], W ∈ [0.196, 1.861]); the J domain stays below J₀'s first zero,
# 2.405. Outside its domain each function throws `ArgumentError`. On these domains 11
# terms reach the floating-point floor and 12 are used. Measured against
# SpecialFunctions.jl 2.9.2 at 4001 points, the largest relative errors are 4.4e-16 (J₀),
# 3.3e-16 (J₁), 9.5e-15 (K₀, absolute 1.2e-15, at x = 1.95) and 6.8e-15 (K₁). K₀ is a
# difference: its log term, −(ln(x/2) + γ)·I₀, is 10 times K₀ at x = 1.95 and 15 times
# at x = 2.1, so the terms' rounding error is multiplied by that much in K₀.
const _BESSEL_J_DOMAIN = ValidRange(0.0, 1.9, "Bessel J argument (LP₀₁ core parameter U)")
const _BESSEL_K_DOMAIN =
    ValidRange(0.1, 2.1, "Bessel K argument (LP₀₁ cladding parameter W)")
const _BESSEL_SERIES_TERMS = 12
const _EULER_GAMMA = Float64(Base.MathConstants.eulergamma)

# Coefficients in y = x²/4, each rounded once from an exact rational, with H_k the k-th
# harmonic number:
#   J₀ = Σ (−y)ᵏ/k!²,   J₁ = (x/2)·Σ (−y)ᵏ/(k!(k+1)!)
#   I₀ = Σ yᵏ/k!²,      I₁ = (x/2)·Σ yᵏ/(k!(k+1)!)
#   K₀ = −(ln(x/2) + γ)·I₀ + Σ H_k·yᵏ/k!²
#   K₁ = 1/x + (ln(x/2) + γ)·I₁ − (x/4)·Σ (H_k + H_{k+1})·yᵏ/(k!(k+1)!)
_harmonic_number(k) = sum((big(1) // i for i in 1:k); init = big(0) // 1)
_bessel_series_coefficients(term) =
    Tuple(Float64(term(big(k))) for k in 0:(_BESSEL_SERIES_TERMS - 1))
const _BESSEL_SERIES_J0 = _bessel_series_coefficients(k -> (-1)^k // factorial(k)^2)
const _BESSEL_SERIES_J1 =
    _bessel_series_coefficients(k -> (-1)^k // (factorial(k) * factorial(k + 1)))
const _BESSEL_SERIES_I0 = _bessel_series_coefficients(k -> 1 // factorial(k)^2)
const _BESSEL_SERIES_I1 =
    _bessel_series_coefficients(k -> 1 // (factorial(k) * factorial(k + 1)))
const _BESSEL_SERIES_K0 =
    _bessel_series_coefficients(k -> _harmonic_number(k) // factorial(k)^2)
const _BESSEL_SERIES_K1 = _bessel_series_coefficients(
    k -> (_harmonic_number(k) + _harmonic_number(k + 1)) //
         (factorial(k) * factorial(k + 1)))

# Σ c[k]·y^(k−1), by Horner's rule.
function _bessel_series_sum(y, c)
    acc = zero(y) + c[end]
    for k in Iterators.drop(reverse(eachindex(c)), 1)
        acc = c[k] + y * acc
    end
    return acc
end

# (J₀(x), J₁(x)) on the J domain.
function _bessel_j01(x)
    _check_range(x, _BESSEL_J_DOMAIN)
    y = x^2 / 4
    return (_bessel_series_sum(y, _BESSEL_SERIES_J0),
            x / 2 * _bessel_series_sum(y, _BESSEL_SERIES_J1))
end

# (K₀(x), K₁(x)) on the K domain.
function _bessel_k01(x)
    _check_range(x, _BESSEL_K_DOMAIN)
    y = x^2 / 4
    # ln(x/2) as log1p, which MCM lifts with Base's own method; its `log` takes SLEEF's
    # fast log, whose ulp-level difference K₀'s cancellation amplifies, so an ensemble
    # lane would no longer equal the scalar evaluation at its value. The subtraction
    # x/2 − 1 keeps this accurate only above the K domain's lower bound, 0.1.
    L = log1p(x / 2 - 1) + _EULER_GAMMA
    K₀ = -L * _bessel_series_sum(y, _BESSEL_SERIES_I0) +
         _bessel_series_sum(y, _BESSEL_SERIES_K0)
    K₁ = 1 / x + L * x / 2 * _bessel_series_sum(y, _BESSEL_SERIES_I1) -
         x / 4 * _bessel_series_sum(y, _BESSEL_SERIES_K1)
    return (K₀, K₁)
end

# J₁(U)/J₀(U) and K₁(W)/K₀(W).
function _bessel_ratio_j(U)
    J₀, J₁ = _bessel_j01(U)
    return J₁ / J₀
end

function _bessel_ratio_k(W)
    K₀, K₁ = _bessel_k01(W)
    return K₁ / K₀
end

# Gloge's closed form for the LP₀₁ core parameter U(V) (bibkey:gloge1971a), the Newton
# start of `_lp01_eigenvalue`. On 1.0 ≤ V ≤ 2.5 it is −1.2 % to +1.5 % off the root.
function _waveguide_factor_gloge(V)
    α = one(V) + sqrt(2 * one(V))
    t = (4 + V^4)^(one(V) / 4)
    return α * V / (one(V) + t)
end

"""
    _lp01_eigenvalue(V) -> (U, U_dV)

Core parameter `U` of the scalar LP₀₁ mode of a step-index core, the root of

    U·J₁(U)/J₀(U) = W·K₁(W)/K₀(W),    W = sqrt(V² − U²),

and its derivative ``dU/dV = V(κ² − 1)/(U(j² + κ²))``, with `j = J₁(U)/J₀(U)` and
`κ = K₁(W)/K₀(W)`. A fixed number of Newton steps from Gloge's closed form
`_waveguide_factor_gloge`, on Bessel series that are pure arithmetic, solves it without
branching, so it lifts through MCM `Particles`. Throws `ArgumentError` for `V` outside
`1.0 ≤ V ≤ 2.5`, the range on which that step count was measured to converge.
"""
function _lp01_eigenvalue(V)
    _check_range(V, _LP01_EIGENVALUE_V_DOMAIN)
    U = _waveguide_factor_gloge(V)
    for _ in 1:_LP01_NEWTON_STEPS
        W = sqrt(V^2 - U^2)
        j = _bessel_ratio_j(U)
        κ = _bessel_ratio_k(W)
        # F = U·j − W·κ and dF/dU = U·(j² + κ²), from j′ = 1 − j/U + j²,
        # κ′ = κ² − κ/W − 1 and dW/dU = −U/W.
        U -= (U * j - W * κ) / (U * (j^2 + κ^2))
    end
    W = sqrt(V^2 - U^2)
    j = _bessel_ratio_j(U)
    κ = _bessel_ratio_k(W)
    return (U, V * (κ^2 - 1) / (U * (j^2 + κ^2)))
end

"""
    waveguide_factor(V)
    waveguide_factor_dV(V)

Return the core parameter ``U`` of the scalar LP₀₁ mode of a step-index core, and its
derivative ``dU/dV``, at normalized frequency `V`. `U` is the root of the eigenvalue
equation

```math
U \\frac{J_1(U)}{J_0(U)} = W \\frac{K_1(W)}{K_0(W)}, \\qquad W = \\sqrt{V^2 - U^2},
```

and sets the propagation constant ``β^2 = n_{core}^2 k_0^2 - U^2/r_{core}^2``. `V`, `U` and
``dU/dV`` are dimensionless. `V` must lie in ``1.0 ≤ V ≤ 2.5``; outside it both functions
throw `ArgumentError`. Both lift through MCM `Particles`.
"""
waveguide_factor(V) = _lp01_eigenvalue(V)[1]

waveguide_factor_dV(V) = _lp01_eigenvalue(V)[2]

# Modal weights of a core-index change δn_core in the LP₀₁ mode index,
# δn_eff = (n_core/n_eff)·weight·δn_core, as functions of the core parameter U, the
# normalized frequency V and κ = K₁(W)/K₀(W), W = √(V² − U²), in the weakly guiding
# limit. Each `_dV` form is the derivative along the LP₀₁ curve, from dU/dV and dκ/dV.
#
# A uniform change of the core index alone is weighted by the core power fraction
# Γ = d(W²)/d(V²), by first-order perturbation theory of the scalar wave equation.
_modal_weight_common_mode(U, V, κ) = 1 - (U / V)^2 * (1 - 1 / κ^2)

function _modal_weight_common_mode_dV(U, U_dV, V, κ, κ_dV)
    s = (U / V)^2
    s_dV = 2 * U * (V * U_dV - U) / V^3
    return -s_dV * (1 - 1 / κ^2) - 2 * s * κ_dV / κ^3
end

# The core birefringence δn_x − δn_y of an elliptical core is weighted by q_B, to O(e²)
# and in the infinite-cladding limit. For the mode of a circular core, the cladding
# crescents outside the circle of mean core radius subtract (U²/V²)/κ² from Γ, leaving
# 1 − U²/V²; the mode of the elliptical core deforms less than the core, and a mode that
# deformed with it would give Γ. q_B lies between the two. See
# `docs/src/birefringence-mechanisms.md`, "Thermal stress around an elliptical core".
_modal_weight_birefringence(U, V, κ) =
    1 - (U / V)^2 + log(V) / (1 + log(V)) * (U / V)^2 / κ^2

function _modal_weight_birefringence_dV(U, U_dV, V, κ, κ_dV)
    s = (U / V)^2
    s_dV = 2 * U * (V * U_dV - U) / V^3
    ℓ = log(V) / (1 + log(V))
    ℓ_dV = 1 / (V * (1 + log(V))^2)
    return -s_dV + (ℓ_dV * s + ℓ * s_dV) / κ^2 - 2 * ℓ * s * κ_dV / κ^3
end

function _validate_guided_mode(n₀, n₁)
    n₀ > n₁ || throw(ArgumentError(
        "guided-mode calculations require n_core > n_cladding; got " *
        "n_core=$(n₀), n_cladding=$(n₁)"
    ))
    return nothing
end

"""
    n_difference(fiber, λ, T_K)

Return the dimensionless relative index difference ``(n_core - n_cladding)/n_cladding``.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
"""
function n_difference(fiber::StepIndexCrossSection, λ, T_K)
    n₀ = n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    return (n₀ - n₁) / n₁
end

"""
    _numerical_aperture(fiber, λ, T_K)
    numerical_aperture(fiber, λ, T_K)
    numerical_aperture_dω(fiber, λ, T_K)

Return the numerical aperture and its angular-frequency derivative.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
`numerical_aperture` is dimensionless. `numerical_aperture_dω` returns
``dNA/dω`` in seconds.
"""
function _numerical_aperture(fiber::StepIndexCrossSection, λ, T_K)
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁, n₁_dω = _n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)

    na = sqrt(n₀^2 - n₁^2)
    na_dω = (n₀ * n₀_dω -
             n₁ * n₁_dω) / na
    return (na, na_dω)
end

numerical_aperture(fiber::StepIndexCrossSection, λ, T_K) =
    _numerical_aperture(fiber, λ, T_K)[1]

numerical_aperture_dω(fiber::StepIndexCrossSection, λ, T_K) =
    _numerical_aperture(fiber, λ, T_K)[2]

"""
    _normalized_frequency(fiber, λ, T_K)

Normalized frequency ``V = a k_0 NA`` and its `ω`-derivative, computed together
since both share the numerical aperture. `λ` is the vacuum wavelength in
meters and `T_K` is the temperature in kelvin. Returns `(V, dV/dω)`.
"""
function _normalized_frequency(fiber::StepIndexCrossSection, λ, T_K)
    r₀ = r_core(fiber)
    k0 = 2π / λ
    k0_dω = one(λ) / u.c
    na, na_dω = _numerical_aperture(fiber, λ, T_K)

    V = r₀ * k0 * na
    V_dω = r₀ * (k0_dω * na + k0 * na_dω)
    return (V, V_dω)
end

"""
    normalized_frequency(fiber, λ, T_K)

Normalized frequency ``V = a k_0 NA`` (dimensionless). `λ` is the vacuum
wavelength in meters and `T_K` is the temperature in kelvin.
"""
normalized_frequency(fiber::StepIndexCrossSection, λ, T_K) =
    _normalized_frequency(fiber, λ, T_K)[1]

"""
    normalized_frequency_dω(fiber, λ, T_K)

Derivative ``dV/dω`` of the normalized frequency, in seconds. `λ` is the
vacuum wavelength in meters and `T_K` is the temperature in kelvin.
"""
normalized_frequency_dω(fiber::StepIndexCrossSection, λ, T_K) =
    _normalized_frequency(fiber, λ, T_K)[2]

"""
    _propagation_constant(fiber, λ, T_K)
    propagation_constant(fiber, λ, T_K)
    propagation_constant_dω(fiber, λ, T_K)

Guided-mode propagation constant.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
`propagation_constant` returns ``β`` in 1/m. `propagation_constant_dω` returns
``dβ/dω`` in s/m.
"""
function _propagation_constant(fiber::StepIndexCrossSection, λ, T_K)
    k0 = 2π / λ
    k0_dω = one(λ) / u.c
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    V, V_dω = _normalized_frequency(fiber, λ, T_K)
    g, g_dV = _lp01_eigenvalue(V)
    g_dω = g_dV * V_dω
    r₀ = r_core(fiber)

    β = sqrt(n₀^2 * k0^2 - g^2 / r₀^2)
    β_inner_dω = 2 * n₀ * n₀_dω * k0^2 +
                 2 * n₀^2 * k0 * k0_dω -
                 2 * g * g_dω / r₀^2
    β_dω = β_inner_dω / (2 * β)
    return (β, β_dω)
end

"""
    propagation_constant(fiber, λ, T_K)

Return the guided-mode propagation constant in inverse meters at vacuum wavelength `λ`
in meters and temperature `T_K` in kelvin.
"""
propagation_constant(fiber::StepIndexCrossSection, λ, T_K) =
    _propagation_constant(fiber, λ, T_K)[1]

propagation_constant_dω(fiber::StepIndexCrossSection, λ, T_K) =
    _propagation_constant(fiber, λ, T_K)[2]

# Returns `(n_eff, dn_eff/dω)` of the bare LP₀₁ mode, documented at `n_phase_eff`.
function _n_LP01_phase_eff_and_dω(fiber::StepIndexCrossSection, λ, T_K)
    k0 = 2π / λ
    k0_dω = one(λ) / u.c
    β, β_dω = _propagation_constant(fiber, λ, T_K)

    n_eff = β / k0
    n_eff_dω = (β_dω * k0 - β * k0_dω) / k0^2
    return (n_eff, n_eff_dω)
end

"""
    n_phase_eff(fiber, λ, T_K)

Return the effective phase index of the LP₀₁ mode, ``n_{eff} = cβ/ω = β/k_0``, with
``β`` from [`propagation_constant`](@ref). It is the index of the waveguide mode
alone; [`n_phase_total`](@ref) adds the frozen draw-stress shift.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
The returned index is dimensionless.
"""
n_phase_eff(fiber::StepIndexCrossSection, λ, T_K) =
    _n_LP01_phase_eff_and_dω(fiber, λ, T_K)[1]

"""
    n_phase_eff_dw(fiber, λ, T_K)

Return ``dn_{eff}/dω``, in seconds, of the effective phase index
[`n_phase_eff`](@ref).
"""
n_phase_eff_dw(fiber::StepIndexCrossSection, λ, T_K) =
    _n_LP01_phase_eff_and_dω(fiber, λ, T_K)[2]

"""
    n_group_eff(fiber, λ, T_K)

Return the effective group index of the LP₀₁ mode,
``n_{g,eff} = c·∂β/∂ω = n_{eff} + ω·dn_{eff}/dω``, with ``n_{eff}`` the effective
phase index [`n_phase_eff`](@ref). [`n_group_total`](@ref) adds the frozen
draw-stress shift.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
The returned group index is dimensionless.
"""
function n_group_eff(fiber::StepIndexCrossSection, λ, T_K)
    n_eff, n_eff_dω = _n_LP01_phase_eff_and_dω(fiber, λ, T_K)
    ω = 2π * u.c / λ
    return n_eff + ω * n_eff_dω
end

# Returns `(n, dn/dω)` of the guided-mode phase index documented at `n_phase_total`.
function _n_phase_total(fiber::StepIndexCrossSection, λ, T_K)
    n, n_dω = _n_LP01_phase_eff_and_dω(fiber, λ, T_K)
    δn, δn_dω = _n_shift_stress_thermal(fiber, λ, T_K)
    return (n + δn, n_dω + δn_dω)
end

"""
    n_phase_total(fiber, λ, T_K)

Return the total phase index of the guided mode, ``n = n_{eff} + δn``: the
effective index [`n_phase_eff`](@ref) of the LP₀₁ mode plus the frozen axisymmetric
draw-stress shift ``δn`` of [`n_shift_stress_thermal`](@ref), which needs no
applied load.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
The returned index is dimensionless.

The draw stress needs the core's photoelastic constants, Poisson ratio, and softening
temperature, and the thermal-expansion coefficients of both glasses. When a glass does
not model one of these, as fluorine-doped silica has no thermal-expansion coefficient,
`n_phase_total` throws
[`UnsupportedPropertyError`](@ref Bifrost.Utils.UnsupportedPropertyError), and so does
each index and dispersion function built on it.
"""
n_phase_total(fiber::StepIndexCrossSection, λ, T_K) = _n_phase_total(fiber, λ, T_K)[1]

"""
    n_phase_total_dw(fiber, λ, T_K)

Return ``dn/dω``, in seconds, of the total phase index [`n_phase_total`](@ref).
"""
n_phase_total_dw(fiber::StepIndexCrossSection, λ, T_K) = _n_phase_total(fiber, λ, T_K)[2]

"""
    n_group_total(fiber, λ, T_K)

Return the total group index of the guided mode, ``n_g = n + ω·dn/dω``, with ``n``
the total phase index [`n_phase_total`](@ref), frozen draw stress included.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
The returned group index is dimensionless.
"""
function n_group_total(fiber::StepIndexCrossSection, λ, T_K)
    n, n_dω = _n_phase_total(fiber, λ, T_K)
    ω = 2π * u.c / λ
    return n + ω * n_dω
end

# Fundamental-mode spot sizes w/r₀, 1/e field radii normalized to the core radius: the
# best-fitting Gaussian (bibkey:marcuse1978a, Eq. 15) and the Petermann-II spot size
# (bibkey:hussey1985a). `aeff` squares them into areas; a calculation that needs
# a field radius takes the spot size itself.
_spot_size_marcuse_gaussian(V) = 0.65 + 1.619 / V^1.5 + 2.879 / V^6
_spot_size_petermann(V) = 0.65 + 1.619 / V^1.5 + 2.879 / V^6 - 0.016 - 1.561 / V^7

"""
    aeff(V; variant = :petermann)

Return ``π (w/r₀)²`` for the fundamental mode, where ``w`` is a spot size (a 1/e field
radius, equivalently a 1/e² intensity radius) and ``r₀`` is the core radius. Multiply by
`r_core(fiber)^2` for square meters, or take `r_core(fiber)·sqrt(aeff(V; variant)/π)` for
``w``.

`V` is the normalized frequency. `variant`, a `Symbol` or a string, selects the spot
size:

  - `:petermann` (default) — the Petermann-II spot size,
    ``w/r₀ = 0.65 + 1.619/V^{3/2} + 2.879/V^6 − 0.016 − 1.561/V^7``
    [bibkey:hussey1985a](@cite); ~1% for 1.5 ≤ V ≤ 2.5.
  - `:marcuse_gaussian` — the radius of the best-fitting Gaussian, from the three-term
    Marcuse approximation ``w/r₀ = 0.65 + 1.619/V^{3/2} + 2.879/V^6``
    ([bibkey:marcuse1978a](@cite), Eq. 15); ~1% for 1.2 ≤ V ≤ 2.4.

As an estimate of the effective area ``(∫ψ² dA)²/∫ψ⁴ dA`` of the exact LP₀₁ mode ``ψ``,
the default is within 5% for 1.2 ≤ V ≤ 2.4, and the `:marcuse_gaussian` value is larger,
by 3% at V = 2.4 and 37% at V = 1.2. [`mode_area_eff`](@ref) is the same default in
square meters.

Pure arithmetic in `V`, so it lifts through MCM `Particles`; `V` is reduced with
`_mcm_pmin`/`_mcm_pmax` only for the range warnings.
"""
function aeff(V; variant = :petermann)
    variant isa AbstractString && (variant = Symbol(variant))
    variant in (:petermann, :marcuse_gaussian) || throw(ArgumentError(
        "unknown aeff variant $(variant); use :petermann or :marcuse_gaussian"))
    if !(MARCUSE_V_MIN <= _mcm_pmin(V) && _mcm_pmax(V) <= MARCUSE_V_MAX)
        @warn "aeff(V; variant = :$(variant)) is calibrated for " *
        "1.2 <= V <= 2.4; got V=$(V)"
    end
    if _mcm_pmax(V) > LP11_CUTOFF_V
        @warn "aeff applies only to the fundamental mode. " *
        "V=$(V) is above the single-mode cutoff."
    end
    variant === :marcuse_gaussian && return π * _spot_size_marcuse_gaussian(V)^2
    return π * _spot_size_petermann(V)^2
end

"""
    mode_area_eff(fiber, λ, T_K; variant = :petermann)

Return the fundamental-mode effective area in square meters.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
Physical-units wrapper around [`aeff`](@ref): `aeff(V; variant) * r_core(fiber)^2`,
where `V` is the fiber's [`normalized_frequency`](@ref). The default is within 5% of the
exact LP₀₁ effective area for 1.2 ≤ V ≤ 2.4.
"""
mode_area_eff(fiber::StepIndexCrossSection, λ, T_K; variant = :petermann) =
    aeff(normalized_frequency(fiber, λ, T_K); variant = variant) * r_core(fiber)^2

"""
    core_kerr_coefficient(fiber, λ, T_K)

Return the Kerr nonlinear-index coefficient `n2` of the fiber core material.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
The returned Kerr coefficient is in m²/W.
"""
core_kerr_coefficient(fiber::StepIndexCrossSection, λ, T_K) =
    nonlinear_refractive_index(fiber.core_material, λ, T_K)

"""
    dispersion_parameter(fiber, λ, T_K; dλ = 0.1e-9)

Return the chromatic-dispersion parameter computed by finite differencing the
total phase index [`n_phase_total`](@ref) over wavelength, so it includes the
frozen thermal draw-stress shift [`n_shift_stress_thermal`](@ref).

`λ` and `dλ` are in meters and `T_K` is the temperature in kelvin. Returned
unit: s/m^2.

This is D_CD, the second derivative with respect to *wavelength*, often
used by engineers, -2πc/λ^2 * (d^2k/dω^2). It is often quoted in ps/(nm km)
for fibers, where 1 ps/(nm km) = 1e-6 s/m^2.
Uses a numerical approximation of the second derivative of `n_phase_total`.
Output is in SI units, s/m^2.

The finite difference samples the index at `λ ± dλ`, so `λ` must lie at least `dλ` inside
the range of the glass. A fluorine-doped cladding has no thermal expansion coefficient, so
the draw-stress shift, and with it this function, throws an `UnsupportedPropertyError`.
"""
dispersion_parameter(fiber::StepIndexCrossSection, λ, T_K; dλ = 0.1e-9) =
    _dispersion_parameter(n_phase_total, fiber, λ, T_K, dλ)

# D_CD from a central second difference of the phase index `index(fiber, λ, T_K)`.
function _dispersion_parameter(index, fiber::StepIndexCrossSection, λ, T_K, dλ)
    n_center = index(fiber, λ, T_K)
    n_minus = index(fiber, λ - dλ, T_K)
    n_plus = index(fiber, λ + dλ, T_K)
    return -λ / u.c * (n_plus - 2 * n_center + n_minus) / dλ^2
end

"""
    group_velocity_dispersion_parameter(fiber, λ, T_K; dλ = 0.1e-9)

Return the group-velocity-dispersion parameter inferred from
[`dispersion_parameter`](@ref), so it includes the frozen thermal draw-stress
shift [`n_shift_stress_thermal`](@ref).

`λ` and `dλ` are in meters and `T_K` is the temperature in kelvin. Returned
unit: s^2/m.

This is β_2 = d^2k/dω^2, the second derivative with respect to
*angular frequency*.
Output is in SI units, s^2/m.
"""
group_velocity_dispersion_parameter(fiber::StepIndexCrossSection, λ, T_K;
                                    dλ = 0.1e-9) =
    _group_velocity_dispersion_parameter(n_phase_total, fiber, λ, T_K, dλ)

# β₂ from D_CD of the phase index `index(fiber, λ, T_K)`.
function _group_velocity_dispersion_parameter(index, fiber::StepIndexCrossSection,
                                              λ, T_K, dλ)
    dispersion_parameter_SI = _dispersion_parameter(index, fiber, λ, T_K, dλ)
    return -(λ^2 / (2π * u.c)) * dispersion_parameter_SI
end

"""
    is_single_mode(fiber, λ, T_K)

Return whether the normalized frequency is below the LP11 cutoff.

`λ` is the vacuum wavelength in meters and `T_K` is the temperature in kelvin.
The returned value is a Boolean.
"""
is_single_mode(fiber::StepIndexCrossSection, λ, T_K) =
    _mcm_pmax(normalized_frequency(fiber, λ, T_K)) < LP11_CUTOFF_V

"""
    CutoffWavelengthBound(relation::Symbol, wavelength_m::Real)

An LP11 cutoff wavelength known only to lie outside a search window: below `wavelength_m`
(meters) when `relation` is `:below`, and above it when `relation` is `:above`.
[`cross_section_report`](@ref) holds one in place of a cutoff
wavelength that lies outside the wavelength window of the core glass. Any other
`relation` throws an `ArgumentError`.
"""
struct CutoffWavelengthBound
    relation::Symbol
    wavelength_m::Float64
    function CutoffWavelengthBound(relation::Symbol, wavelength_m::Real)
        relation in (:below, :above) || throw(ArgumentError(
            "CutoffWavelengthBound relation must be :below or :above, got :$relation"))
        return new(relation, wavelength_m)
    end
end

Base.show(io::IO, b::CutoffWavelengthBound) =
    _bifrost_show_compact(io, "CutoffWavelengthBound",
        (string(b.relation, " ", _bifrost_round(b.wavelength_m), " m"),))

"""
    cutoff_wavelength(fiber, T_K; λ_min, λ_max, atol, maxiter)

Bisect for the LP11 cutoff wavelength. The search bracket `[λ_min, λ_max]` defaults to the
core material's wavelength validity window (`runtime_range(fiber.core_material).λ`).
All wavelength arguments and the returned cutoff wavelength are in meters.
`T_K` is the temperature in kelvin. A cutoff outside the bracket throws an
`ArgumentError` that says on which side of the bracket it lies.

!!! note "MCM compatibility"
    `T_K` must be a scalar (not `Particles`). The bisection's `signbit` branching is
    not defined per-particle; call with `pmean(T_K_uncertain)` when the temperature
    is uncertain. The return is always `Float64`.
"""
function cutoff_wavelength(fiber::StepIndexCrossSection, T_K; kwargs...)
    λc = _cutoff_wavelength_or_bound(fiber, T_K; kwargs...)
    λc isa CutoffWavelengthBound && throw(ArgumentError(
        "cutoff wavelength is not bracketed: it lies $(λc.relation) $(λc.wavelength_m) m"
    ))
    return λc
end

# The bisection behind `cutoff_wavelength`, returning a `CutoffWavelengthBound` in place
# of the cutoff when the bracket does not contain it. V falls with λ, so a fiber single-mode
# at λ_lo has its cutoff below the bracket, and one multimode at λ_hi above it.
function _cutoff_wavelength_or_bound(
    fiber::StepIndexCrossSection,
    T_K;
    λ_min::Real = runtime_range(fiber.core_material).λ.lo,
    λ_max::Real = runtime_range(fiber.core_material).λ.hi,
    atol::Real = 1e-12,
    maxiter::Integer = 200
)
    λ_lo = validate_positive_length(λ_min, "λ_min")
    λ_hi = validate_positive_length(λ_max, "λ_max")
    λ_lo < λ_hi || throw(ArgumentError("λ_min must be smaller than λ_max"))

    V_lo = normalized_frequency(fiber, λ_lo, T_K) - LP11_CUTOFF_V
    V_hi = normalized_frequency(fiber, λ_hi, T_K) - LP11_CUTOFF_V

    if V_lo == 0.0
        return λ_lo
    elseif V_hi == 0.0
        return λ_hi
    elseif signbit(V_lo) && signbit(V_hi)
        return CutoffWavelengthBound(:below, λ_lo)
    elseif !signbit(V_lo) && !signbit(V_hi)
        return CutoffWavelengthBound(:above, λ_hi)
    end

    a = λ_lo
    b = λ_hi
    Va = V_lo

    for _ in 1:maxiter
        mid = (a + b) / 2
        Vm = normalized_frequency(fiber, mid, T_K) - LP11_CUTOFF_V
        if abs(Vm) <= atol || (b - a) / 2 <= atol
            return mid
        elseif signbit(Vm) == signbit(Va)
            a = mid
            Va = Vm
        else
            b = mid
        end
    end

    return (a + b) / 2
end

"""
    eccentricity_squared(axis_ratio)

Return ``1 - 1/axis_ratio^2`` for a canonical major/minor axis ratio.

`axis_ratio` and the returned eccentricity squared are dimensionless.
"""
function eccentricity_squared(axis_ratio)
    ε = validate_axis_ratio(axis_ratio)
    return one(ε) - inv(ε)^2
end

"""
    _cross_section_is_circular(xs::StepIndexCrossSection) -> Bool

Return whether the transverse core is exactly circular (`ellipticity_axis_ratio == 1`),
in which case every core-ellipticity birefringence term vanishes identically.

Reduces through `_mcm_iszero_all`, so an MCM `Particles` axis ratio answers with a
plain `Bool` and no scalar coercion: an ensemble counts as circular only when every
particle is exactly one. This is the guard the fiber generators consult before
evaluating [`birefringence_core_noncircularity`] and
[`birefringence_thermal_stress_asymmetric`].
"""
_cross_section_is_circular(xs::StepIndexCrossSection) =
    _mcm_iszero_all(xs.ellipticity_axis_ratio - one(xs.ellipticity_axis_ratio))

#################################################
#
# Birefringences
#
#################################################

# Sign convention. Each linear-birefringence routine
# returns a *signed* `Δβ ≡ β(axis at φ) − β(axis at φ+π/2)`, where `φ` is the
# axis the fiber generator places it on. Positive `Δβ` ⇒ that axis is the slow
# (higher-n_eff) axis. Returning an unsigned magnitude is incorrect: every
# mechanism is intentionally positive or negative. The convention is stated once, in
# the `FiberPath` module docstring.
#
# For core ellipticity the generator axis is the major axis, which is slow, so
# `Δβ > 0`. `axis_ratio` is canonical (≥ 1, major/minor), which makes
# `eccentricity_squared = 1 − 1/ε²` a single positive branch — the sign here is
# physics, not an authoring choice, and it is not flipped by passing `axis_ratio < 1`.
"""
    _birefringence_core_noncircularity(fiber, λ, T_K; axis_ratio)
    birefringence_core_noncircularity(fiber, λ, T_K; axis_ratio)
    birefringence_core_noncircularity_dω(fiber, λ, T_K; axis_ratio)

Signed linear birefringence from core noncircularity.

`λ` is the vacuum wavelength in meters, `T_K` is the temperature in kelvin, and
`axis_ratio` is the dimensionless major/minor core-axis ratio. The value
``Δβ`` is in 1/m, positive when the major axis is slower. The derivative
``dΔβ/dω`` is in s/m.
"""
function _birefringence_core_noncircularity(
    fiber::StepIndexCrossSection,
    λ,
    T_K;
    axis_ratio = fiber.ellipticity_axis_ratio
)
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁, n₁_dω = _n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    r₀ = r_core(fiber)
    ε = validate_axis_ratio(axis_ratio)
    if _mcm_iszero_all(ε - one(ε))
        z = zero(n₀ / r₀)
        return (z, z)
    end

    V, V_dω = _normalized_frequency(fiber, λ, T_K)
    χ = one(n₀) - n₁^2 / n₀^2
    χ_dω = -2 * n₁ * n₁_dω / n₀^2 +
           2 * n₁^2 * n₀_dω / n₀^3
    h = 4 * log(V)^3 / (V^3 * (one(V) + log(V)))
    h_prime = h / V * (3 / log(V) - 3 - inv(one(V) + log(V)))
    prefactor = eccentricity_squared(ε) / r₀
    Δβ = prefactor * χ^(3 / 2) * h
    # d/dω χ^(3/2) = (3/2)·√χ·dχ/dω.
    Δβ_dω = prefactor * ((3 / 2) * sqrt(χ) * χ_dω * h + χ^(3 / 2) *
            h_prime * V_dω)
    return (Δβ, Δβ_dω)
end

function birefringence_core_noncircularity(
    fiber::StepIndexCrossSection, λ, T_K;
    axis_ratio = fiber.ellipticity_axis_ratio
)
    return _birefringence_core_noncircularity(fiber, λ, T_K; axis_ratio = axis_ratio)[1]
end

function birefringence_core_noncircularity_dω(
    fiber::StepIndexCrossSection, λ, T_K;
    axis_ratio = fiber.ellipticity_axis_ratio
)
    return _birefringence_core_noncircularity(fiber, λ, T_K; axis_ratio = axis_ratio)[2]
end

"""
    _birefringence_thermal_stress_asymmetric(fiber, λ, T_K; axis_ratio)
    birefringence_thermal_stress_asymmetric(fiber, λ, T_K; axis_ratio)
    birefringence_thermal_stress_asymmetric_dω(fiber, λ, T_K; axis_ratio)

Signed linear birefringence from asymmetric frozen-in thermal stress.

`λ` is the vacuum wavelength in meters, `T_K` is the temperature in kelvin, and
`axis_ratio` is the dimensionless major/minor core-axis ratio. The value
``Δβ`` is in 1/m. The derivative ``dΔβ/dω`` is in s/m.

The implemented formula, with `ε = axis_ratio` and `n` the core index, is

    Δβ = k₀·(n/n_eff)·q_B·(n³/2)·(p₁₁−p₁₂)·(1+ν)/(1−ν)·(α_clad−α_core)·(T_soft−T)
         ·(ε−1)/(ε+1)

The elastic factor `(1+ν)/(1−ν)` is the plane-strain elliptical-inclusion result for
an isotropic thermal mismatch in an infinite cladding with shared `E` and `ν`
([bibkey:sakai1982a](@cite), Eqs. 4 and 29). The modal weight `(n/n_eff)·q_B`, with
`n_eff` the index [`n_phase_eff`](@ref) of the bare LP₀₁ mode, is

    q_B = 1 − U²/V² + [ln V/(1 + ln V)]·(U²/V²)·K₀(W)²/K₁(W)²

to second order in the core's eccentricity, in the weakly guiding and infinite-cladding
limits, with `U` the core parameter [`waveguide_factor`](@ref) and `W = √(V² − U²)`. It
accounts for the cladding stress around the core, and lies between `1 − U²/V²`, the
weight for the mode of a circular core, and the core power fraction that weights
[`n_shift_stress_thermal`](@ref).
"""
function _birefringence_thermal_stress_asymmetric(
    fiber::StepIndexCrossSection,
    λ,
    T_K;
    axis_ratio = fiber.ellipticity_axis_ratio
)
    k0 = 2π / λ
    k0_dω = one(λ) / u.c
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    n_eff, n_eff_dω = _n_LP01_phase_eff_and_dω(fiber, λ, T_K)
    V, V_dω = _normalized_frequency(fiber, λ, T_K)
    U, U_dV = _lp01_eigenvalue(V)
    W = sqrt(V^2 - U^2)
    κ = _bessel_ratio_k(W)
    κ_dV = (κ^2 - 1 - κ / W) * (V - U * U_dV) / W
    q_B = _modal_weight_birefringence(U, V, κ)
    q_B_dω = _modal_weight_birefringence_dV(U, U_dV, V, κ, κ_dV) * V_dω
    q = n₀ * q_B / n_eff
    q_dω = (n₀_dω * q_B + n₀ * q_B_dω) / n_eff - q * n_eff_dω / n_eff
    ε = validate_axis_ratio(axis_ratio)
    if _mcm_iszero_all(ε - one(ε))
        z = zero(k0 * n₀)
        return (z, z)
    end
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    α₀ = cte(fiber.core_material, T_K)
    α₁ = cte(fiber.cladding_material, T_K)
    T_soft = softening_temperature(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)

    # Sign convention: Δβ = β_major − β_minor for axis_ratio = major/minor > 1.
    # The core's axial stress (bibkey:sakai1982a, Eq. 3) adds ν·Δα·ΔT to its free
    # transverse strain, so the transverse stresses of the elliptical inclusion
    # (bibkey:jaswon1961a, Eq. 14) carry 1/(1−ν); the stress-optic conversion supplies
    # (1+ν). A germania core is in tension, more along its major axis, so that axis is
    # slow. The sign is derived; no measurement identifies the slow axis.
    const_factor = 0.5 * (p11 - p12) * (1 + ν) * (α₁ - α₀) *
                   (T_soft - T_K) / (1 - ν) * ((ε - 1) / (ε + 1))
    Δβ = k0 * q * n₀^3 * const_factor
    Δβ_dω = const_factor * (
        k0_dω * q * n₀^3 +
        k0 * q_dω * n₀^3 +
        k0 * q * 3 * n₀^2 * n₀_dω
    )
    return (Δβ, Δβ_dω)
end

function birefringence_thermal_stress_asymmetric(
    fiber::StepIndexCrossSection, λ, T_K;
    axis_ratio = fiber.ellipticity_axis_ratio
)
    return _birefringence_thermal_stress_asymmetric(
        fiber, λ, T_K; axis_ratio = axis_ratio
    )[1]
end

function birefringence_thermal_stress_asymmetric_dω(
    fiber::StepIndexCrossSection, λ, T_K;
    axis_ratio = fiber.ellipticity_axis_ratio
)
    return _birefringence_thermal_stress_asymmetric(
        fiber, λ, T_K; axis_ratio = axis_ratio
    )[2]
end

# Returns `(δn, dδn/dω)` of the draw-stress shift documented at
# `n_shift_stress_thermal`.
function _n_shift_stress_thermal(fiber::StepIndexCrossSection, λ, T_K)
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    n_eff, n_eff_dω = _n_LP01_phase_eff_and_dω(fiber, λ, T_K)
    V, V_dω = _normalized_frequency(fiber, λ, T_K)
    U, U_dV = _lp01_eigenvalue(V)
    W = sqrt(V^2 - U^2)
    κ = _bessel_ratio_k(W)
    κ_dV = (κ^2 - 1 - κ / W) * (V - U * U_dV) / W
    Γ = _modal_weight_common_mode(U, V, κ)
    Γ_dω = _modal_weight_common_mode_dV(U, U_dV, V, κ, κ_dV) * V_dω
    # The material constants below depend on T only, so ω enters through n₀, n_eff and Γ.
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    α₀ = cte(fiber.core_material, T_K)
    α₁ = cte(fiber.cladding_material, T_K)
    T_soft = softening_temperature(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    # (α_core − α_clad)·(T_soft − T): shared thermal mismatch strain factor. The core's
    # stresses are σ_r = σ_θ = σ_z/2 = E·ΔαΔT/(2(1−ν)) (bibkey:scherer1980a, Eqs. 2-4).
    ΔαΔT = (α₀ - α₁) * (T_soft - T_K)
    strain_factor = -0.25 * (
        (1 + ν) * (1 - 2ν) / (1 - ν) * (p11 + p12) * ΔαΔT +
        2 * (p12 - ν * (p11 + p12)) * ΔαΔT
    )
    δn_core = strain_factor * n₀^3
    δn_core_dω = 3 * strain_factor * n₀^2 * n₀_dω
    # The cladding stress has zero trace, so only the core index change shifts the mode.
    δn = n₀ * Γ * δn_core / n_eff
    δn_dω = (n₀_dω * Γ * δn_core + n₀ * Γ_dω * δn_core + n₀ * Γ * δn_core_dω) / n_eff -
            δn * n_eff_dω / n_eff
    return (δn, δn_dω)
end

"""
    n_shift_stress_thermal(fiber, λ, T_K)

The return value is the common-mode (polarization-averaged) refractive-index
shift (dimensionless) at wavelength `λ` (meters) and temperature `T_K` (kelvin)
from the axisymmetric frozen draw stress set up by the core/cladding
thermal-expansion mismatch.

This is the *monopole* (`Δm = 0`) companion of the differential quadrupole
[`birefringence_thermal_stress_asymmetric`](@ref Bifrost.FiberCS._birefringence_thermal_stress_asymmetric):
it raises both polarization modes equally rather than splitting them. The implemented
formula is

    δn = (n/n_eff)·Γ·δn_core,
    δn_core = −(n³/4)·[(1+ν)(1−2ν)/(1−ν)·(α_core−α_clad)·(T_soft−T)·(p₁₁+p₁₂)
                       + 2·(p₁₂−ν(p₁₁+p₁₂))·(α_core−α_clad)·(T_soft−T)]

`δn_core` is the uniform index change of the core glass, with `n` the core index. It is
the stress-optic shift of [bibkey:scherer1980a](@cite), Eq. 1, averaged over the two
transverse polarizations, under the stresses of his Eqs. 2-4 for a uniform core in an
infinite cladding. The first bracketed term is the plane-strain mean of the two
transverse shifts. It keeps `p₁₁ + p₁₂` and carries no factor for the ellipticity of the
core, so it remains for a circular core, and its `(1+ν)/(1−ν)` is the same plane-strain
inclusion factor as in `birefringence_thermal_stress_asymmetric`. The second is the
axial photoelastic contribution from the frozen axial stress, with the same
`p₁₂ − ν(p₁₁ + p₁₂)` factor as the applied-tension shift [`n_shift_tension_axial`](@ref).

In the cladding the stress has zero trace, so the core change alone shifts the mode,
weighted by `(n/n_eff)·Γ`. Here `n_eff` is the index [`n_phase_eff`](@ref) of the bare
LP₀₁ mode and `Γ = 1 − (U²/V²)·(1 − K₀(W)²/K₁(W)²)` is the fraction of the mode's power
in the core, with `U` the core parameter [`waveguide_factor`](@ref) and
`W = √(V² − U²)`. By first-order perturbation theory of the scalar wave equation, this
weight is `∂n_eff/∂n` at fixed cladding index, wavelength, and core radius. The average
over polarizations and the weight are derived in Bifrost, not taken from a cited work;
[Materials and the waveguide](@ref theory-materials-waveguide) gives the derivation.

The test suite checks its elastic and photoelastic factors against the plane-strain
solution for a circular inclusion with a thermal misfit. No published measurement
of this shift is known, so no test compares it with data.

The formula carries these approximations:
- Mean CTE of the cross section approximated as `α_clad` (a few-percent error).
- Stresses in the infinite-cladding limit (corrections `O((a/R_clad)²)`, as in the
  cladding's axial stress of [bibkey:scherer1980b](@cite), Eq. 15).
- Uniform `E` and `ν` across core and cladding.
- Both glasses set at the core's softening temperature. A cladding that sets first
  holds the still-fluid core under a hydrostatic stress, which this omits
  ([bibkey:scherer1980b](@cite), Eq. 13).
- Photoelastic constants `p₁₁`, `p₁₂` independent of wavelength, so the shift's
  dispersion comes only from `n³`, `n_eff` and `Γ`.

Vanishes identically when core and cladding share a thermal-expansion coefficient.
Pure arithmetic on material constants, so it lifts through MCM `Particles` when
`T_K` is.
"""
n_shift_stress_thermal(fiber::StepIndexCrossSection, λ, T_K) =
    _n_shift_stress_thermal(fiber, λ, T_K)[1]

"""
    n_shift_stress_thermal_dw(fiber, λ, T_K)

Return ``dδn/dω``, in seconds, of the draw-stress shift
[`n_shift_stress_thermal`](@ref). The material stress constants depend on `T_K`
alone, so the dispersion is that of the core index, the bare LP₀₁ index, and the core
power fraction ``Γ``.
"""
n_shift_stress_thermal_dw(fiber::StepIndexCrossSection, λ, T_K) =
    _n_shift_stress_thermal(fiber, λ, T_K)[2]

# Bend-stress birefringence (linear), placed by the fiber generator on the
# curvature-direction axis (`φ` along the `bishop_e1` projection of `k⃗`). Signed:
# `p11 − p12 < 0` for silica and germania makes `Δβ_b < 0`, which is correct.
# 
# See bibkey:ulrich1980a for bend birefringence. That paper gives the bend
# birefringence as `δβ = β_∥ − β_⊥` for a bend whose plane contains the curvature
# direction; the transverse elasto-optic response exceeds the longitudinal one in
# silica/germania, so the axis perpendicular to the bend plane is the slow one. With
# `Δβ_b ≡ β(curvature dir) − β(out-of-plane)`, that is `Δβ_b < 0`: the in-plane
# (curvature) axis is fast and the out-of-plane axis is slow. See
# `docs/src/frame-and-gauge.md` §5.
#
"""
    _birefringence_bending_coefficient(fiber, λ, T_K) -> (C, C_dω)

Curvature-squared coefficient of the bend-stress linear birefringence:
``Δβ = C·κ²``, with `C` in meters (`1/m` per `(1/m)²`) and `C_dω` in s·m.

The whole magnitude is polynomial in the curvature `κ` — the bend radius enters
the underlying stress only as `1/R = κ` — so factoring the `κ²` out lets a
caller that also holds the *direction* of curvature cancel it. The curvature
vector's transverse components satisfy `k_x² + k_y² = κ²` identically, so with
`(cos 2φ, sin 2φ) = ((k_x²−k_y²)/κ², 2k_xk_y/κ²)`

    Δβ·cos 2φ = C·(k_x² − k_y²)        Δβ·sin 2φ = C·2k_xk_y

— the form the fiber layer's bend generator uses. See
`_bend_axis_vector_at`.
"""
function _birefringence_bending_coefficient(fiber::StepIndexCrossSection, λ, T_K)
    k0 = 2π / λ
    k0_dω = one(λ) / u.c
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    r₁ = r_cladding(fiber)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    geom = 0.5 * r₁^2
    const_factor = (p11 - p12) * (1 + ν) * geom / 2
    C = k0 * n₀^3 * const_factor
    C_dω = const_factor * (
        k0_dω * n₀^3 + k0 * 3 * n₀^2 * n₀_dω
    )
    return (C, C_dω)
end

"""
    _birefringence_bending(fiber, λ, T_K; bend_curvature_per_m)
    birefringence_bending(fiber, λ, T_K; bend_curvature_per_m)
    birefringence_bending_dω(fiber, λ, T_K; bend_curvature_per_m)

Signed bend-stress linear birefringence.

`λ` is the vacuum wavelength in meters, `T_K` is the temperature in kelvin, and
`bend_curvature_per_m` is the bend curvature `κ = 1/R` in 1/m (`0` for a
straight fiber). The value ``Δβ`` is in 1/m. The derivative ``dΔβ/dω`` is in
s/m.

`Δβ ∝ κ²`, so a straight fiber returns exactly zero without a branch. See
`_birefringence_bending_coefficient` for the factored form the fiber
layer's generator uses.
"""
function _birefringence_bending(fiber::StepIndexCrossSection, λ, T_K;
                                bend_curvature_per_m)
    κ = validate_bend_curvature(bend_curvature_per_m)
    C, C_dω = _birefringence_bending_coefficient(fiber, λ, T_K)
    return (C * κ^2, C_dω * κ^2)
end

birefringence_bending(fiber::StepIndexCrossSection, λ, T_K; bend_curvature_per_m) =
    _birefringence_bending(fiber, λ, T_K;
                           bend_curvature_per_m = bend_curvature_per_m)[1]

birefringence_bending_dω(fiber::StepIndexCrossSection, λ, T_K; bend_curvature_per_m) =
    _birefringence_bending(fiber, λ, T_K;
                           bend_curvature_per_m = bend_curvature_per_m)[2]

"""
    _β_sq_shift_bend_mode_factor(V, c₀, c₁) -> G

Dimensionless second-order shift `G = R²·δ(β²)` of the scalar LP₀₁ mode on the tilted
step-index profile `k₀²n_i²·(1 + 2x/R)` (core `i = 0`, cladding `i = 1`), at normalized
frequency `V`, with `c_i = 2k₀²n_i²r_core²`.

The tilt `P = 2k₀²n_i²·x/R` is odd, so the first-order shift vanishes and
`δ(β²) = ⟨ψ₀|P|ψ₁⟩/⟨ψ₀|ψ₀⟩`. In `t = r/r_core`, with `ψ₀(1) = 1`, the first-order field
`ψ₁ = f(t)·cos φ/R` solves `f″ + f′/t − f/t² + Q_i f = −c_i·t·ψ₀`, where `Q₀ = U²` and
`Q₁ = −W²`. In each region `f = (a_i t² + A_i)·ψ₀′` with `a_i = c_i/(4Q_i)`; continuity
of `f` and `f′` at `t = 1` gives `A_i = S − a_i`, `S = 2(a₁ − a₀)·Uj/V²`. The moments
`∫t ψ₀²` and `∫t³ ψ₀²` close the integral:

    G  = (c₀·[a₀m₀ − A₀j²/2] + c₁·[a₁m₁ − A₁κ²/2]) / (j² + κ²)
    m₀ =  1/2 − (1 + j²)/3 − 2j/(3U) + 2j²/(3U²)
    m₁ = −1/2 − (κ² − 1)/3 − 2κ/(3W) − 2κ²/(3W²)

with `j = J₁(U)/J₀(U)`, `κ = K₁(W)/K₀(W)` and `U` the LP₀₁ eigenvalue of
`_lp01_eigenvalue`, so `V` must lie in `1.0 ≤ V ≤ 2.5`. Pure arithmetic, so it lifts
through MCM `Particles`.
"""
function _β_sq_shift_bend_mode_factor(V, c₀, c₁)
    U = first(_lp01_eigenvalue(V))
    W = sqrt(V^2 - U^2)
    j = _bessel_ratio_j(U)
    κ = _bessel_ratio_k(W)
    a₀ = c₀ / (4 * U^2)
    a₁ = -c₁ / (4 * W^2)
    S = 2 * (a₁ - a₀) * U * j / V^2
    A₀ = S - a₀
    A₁ = S - a₁
    m₀ = 1 / 2 - (1 + j^2) / 3 - 2j / (3U) + 2j^2 / (3U^2)
    m₁ = -1 / 2 - (κ^2 - 1) / 3 - 2κ / (3W) - 2κ^2 / (3W^2)
    return (c₀ * (a₀ * m₀ - A₀ * j^2 / 2) + c₁ * (a₁ * m₁ - A₁ * κ^2 / 2)) / (j^2 + κ^2)
end

"""
    β_shift_stress_bend(fiber, λ, T_K; bend_curvature_per_m)

Common-mode (polarization-averaged) propagation-constant shift (1/m) at
wavelength `λ` (meters) and temperature `T_K` (kelvin) for a fiber bent to
curvature `bend_curvature_per_m` = `κ = 1/R` (1/m; `0` for straight).

This is the *monopole* (`Δm = 0`) companion of the differential bend retardance
[`birefringence_bending`]: it raises both polarization modes equally rather than
splitting them, so it stays out of the traceless generator and leaves the
differential phase and DGD unchanged. A bend maps conformally onto a straight fiber
with the tilted index profile `n(x)·(1 + (1 + k)·x/R)`, which drops a term of order
`k·(x/R)²` ([bibkey:kiiveri2022a](@cite), Eqs 13 and 14), and equivalently
`n(x)·(1 + x/R_eff)` with the effective bend radius `R_eff = R/(1 + k)`,
`k = −(n²/2)·[p₁₂ − ν(p₁₁ + p₁₂)]` ([bibkey:kiiveri2022a](@cite), Eqs 7, 18 and 20;
`R_eff ≈ 1.280·R` for fused silica, Eq 19). The photoelastic combination
`p₁₂ − ν(p₁₁ + p₁₂)` is the same axial strain-optic factor that sets the
applied-tension shift [`n_shift_tension_axial`].

The tilt is odd in the bend coordinate, so the first-order shift vanishes; the
surviving shift is second order, the mode displacing into the higher-index outer side
of the bend. For the scalar LP₀₁ mode of the step-index core it is

```math
Δβ = \\frac{(1 + k)^2 \\, G \\, κ^2}{2β} ≥ 0,
```

with `β` from [`propagation_constant`](@ref) and `G = R²·δ(β²)` the exact second-order
shift of `β²` on the tilted profile, a closed form in `J₀,₁(U)` and `K₀,₁(W)` at the
exact LP₀₁ eigenvalue `U` (derived on `_β_sq_shift_bend_mode_factor`). The profile is
that of the bare core and cladding glasses, each tilted at its own index, without the
draw-stress change of the core index. The elasto-optic factor `k` takes the core's
constants in both regions. The shift scales as `κ²`, so it vanishes for a straight
fiber.

`V` must lie in `1.0 ≤ V ≤ 2.5`, the range of the eigenvalue solve; outside it this
throws `ArgumentError`. The value is pure arithmetic, its Bessel functions included, so
it lifts through MCM `Particles` when `T_K` is `Particles` (the bend radius is taken from
the Float64 path geometry).
"""
function β_shift_stress_bend(
    fiber::StepIndexCrossSection,
    λ,
    T_K;
    bend_curvature_per_m
)
    k0 = 2π / λ
    n₀ = n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    κ = validate_bend_curvature(bend_curvature_per_m)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    # Kiiveri combined geometric + elasto-optic effective bend radius R_eff = R/(1+k),
    # i.e. an effective curvature κ_eff = κ·(1+k).
    k_eo = -0.5 * n₀^2 * (p12 - ν * (p11 + p12))
    # G on the bare material index profile, each region tilted at its own index.
    ρ = r_core(fiber)
    V = normalized_frequency(fiber, λ, T_K)
    G = _β_sq_shift_bend_mode_factor(V, 2 * k0^2 * n₀^2 * ρ^2, 2 * k0^2 * n₁^2 * ρ^2)
    β = propagation_constant(fiber, λ, T_K)
    return (1 + k_eo)^2 * G * κ^2 / (2 * β)
end

# Axial-tension photoelastic birefringence (linear), on the same bend eigen-axis as
# bending and with the same sign structure: `p11 − p12 < 0` and a geometric factor
# that is positive for `ν ≈ 0.17`, so `Δβ < 0` and the term reinforces the bend
# (in-plane axis fast, out-of-plane slow): bibkey:rashleigh1980a, Eqs. 6 and 7.
# See `docs/src/frame-and-gauge.md`.
"""
    _birefringence_tension_axial(fiber, λ, T_K; bend_curvature_per_m, axial_tension_N)
    birefringence_tension_axial(fiber, λ, T_K; bend_curvature_per_m, axial_tension_N)
    birefringence_tension_axial_dω(fiber, λ, T_K; bend_curvature_per_m, axial_tension_N)

Signed axial-tension contribution to bend-axis linear birefringence.

The value is [bibkey:rashleigh1980a](@cite), Eq. 6, with the fiber's mean elongation
taken as the mean axial stress `F/(π r_clad²)` over the core's Young's modulus.

`λ` is the vacuum wavelength in meters, `T_K` is the temperature in kelvin,
`bend_curvature_per_m` is the bend curvature `κ = 1/R` in 1/m (`0` for a
straight fiber), and `axial_tension_N` is the axial tension in newtons. The
value ``Δβ`` is in 1/m. The derivative ``dΔβ/dω`` is in s/m.

`Δβ ∝ κ·F`, so a straight fiber contributes exactly zero. Unlike the bend term
the curvature enters linearly, so the magnitude carries `|κ|` and the fiber
layer keeps a boundary guard at `κ = 0` rather than cancelling it.
"""
function _birefringence_tension_axial(
    fiber::StepIndexCrossSection,
    λ,
    T_K;
    bend_curvature_per_m,
    axial_tension_N
)
    k0 = 2π / λ
    k0_dω = one(λ) / u.c
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    r₁ = r_cladding(fiber)
    κ = validate_bend_curvature(bend_curvature_per_m)
    axial_tension_N >= zero(axial_tension_N) ||
        throw(ArgumentError("axial_tension_N must be nonnegative"))
    if _mcm_iszero_all(axial_tension_N)
        z = zero(k0 * n₀)
        return (z, z)
    end

    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    # The core's own modulus, not the section's: tension on a curved fiber sets a
    # transverse stress ∝ F·κ/r₁ by equilibrium, which the core's compliance converts to
    # strain.
    E = youngs_modulus(fiber.core_material, T_K)
    geom = ((2 - 3 * ν) / (1 - ν)) * (r₁ * κ) *
           (axial_tension_N / (π * r₁^2 * E))
    const_factor = (p11 - p12) * (1 + ν) * geom / 2
    Δβ = k0 * n₀^3 * const_factor
    Δβ_dω = const_factor * (
        k0_dω * n₀^3 + k0 * 3 * n₀^2 * n₀_dω
    )
    return (Δβ, Δβ_dω)
end

function birefringence_tension_axial(
    fiber::StepIndexCrossSection, λ, T_K; bend_curvature_per_m, axial_tension_N
)
    return _birefringence_tension_axial(
        fiber, λ, T_K; bend_curvature_per_m = bend_curvature_per_m,
        axial_tension_N = axial_tension_N)[1]
end

function birefringence_tension_axial_dω(
    fiber::StepIndexCrossSection, λ, T_K; bend_curvature_per_m, axial_tension_N
)
    return _birefringence_tension_axial(
        fiber, λ, T_K; bend_curvature_per_m = bend_curvature_per_m,
        axial_tension_N = axial_tension_N)[2]
end

# Axial strain `ε_z = F/(π·r_clad²·Ē)` of the cross section under axial tension `F`.
# Core and cladding are bonded, so plane sections stay plane and share `ε_z`; force
# balance gives the area-weighted modulus `Ē = E_clad + (r_core/r_clad)²·(E_core − E_clad)`.
# The two glasses' Poisson mismatch is neglected. Both the elongation of a tensioned
# segment (`Fiber`) and `n_shift_tension_axial` take this strain.
function _tension_strain(fiber::StepIndexCrossSection, axial_tension_N, T_K)
    a, b = r_core(fiber), r_cladding(fiber)
    E₀ = youngs_modulus(fiber.core_material, T_K)
    E₁ = youngs_modulus(fiber.cladding_material, T_K)
    Ē = E₁ + (a / b)^2 * (E₀ - E₁)
    return axial_tension_N / (π * b^2 * Ē)
end

"""
    n_shift_tension_axial(fiber, λ, T_K; axial_tension_N)

The return value is the common-mode (polarization-averaged) refractive-index
shift (dimensionless) at wavelength `λ` and temperature `T_K` from a uniform
applied axial tension `axial_tension_N` (N).

Applied tension strains the whole cross section uniformly, so — unlike the
bend-coupled differential [`birefringence_tension_axial`], which scales as `1/R`
and vanishes on a straight fiber — this isotropic shift is present whether or not
the fiber is bent and needs no modal overlap weighting. It is the standard
fiber-Bragg-grating strain-optic shift `δn = −(n³/2)[p₁₂ − ν(p₁₁ + p₁₂)]·ε_z`
(photoelastic constant `p_e = (n²/2)[p₁₂ − ν(p₁₁ + p₁₂)]`), with the axial strain
`ε_z = F/(π·r_clad²·Ē)` that core and cladding share. Its modulus
`Ē = E_clad + (r_core/r_clad)²·(E_core − E_clad)` is the area-weighted Young's modulus
of the two glasses. The same strain elongates a tensioned segment of a `Fiber`.

Returns `0` for zero tension. Pure arithmetic on the material constants, so it
lifts through MCM `Particles` when `axial_tension_N` or `T_K` is.
"""
function n_shift_tension_axial(
    fiber::StepIndexCrossSection,
    λ,
    T_K;
    axial_tension_N
)
    n₀ = n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    axial_tension_N >= zero(axial_tension_N) ||
        throw(ArgumentError("axial_tension_N must be nonnegative"))
    _mcm_iszero_all(axial_tension_N) && return zero(n₀)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    ε_z = _tension_strain(fiber, axial_tension_N, T_K)
    return -0.5 * n₀^3 * (p12 - ν * (p11 + p12)) * ε_z
end

# Twist-induced **circular** birefringence (optical activity) from the
# photoelastic effect: the difference in propagation constants of the two
# circular polarizations, βLC − βRC, per unit mechanical-twist rate. This is
# *only* the photoelastic circular component, with the coefficient
# g = n²(p₁₁ − p₁₂)/2 (≈ −0.16 for silica/germania):
#
#     Δβc = g·τ_m .
#
# The geometric rotation of the medium is not included here: it advects any
# intrinsic *linear* birefringence axes and is carried by `twist_phase` rotating
# those axes (see `_ellipticity_term_local`). Keeping it out of the
# circular generator avoids double-counting — a circular (isotropic) core has no
# linear anisotropy for the geometric rotation to act on, so pure twist then
# yields only this photoelastic optical activity. The generator places Δβc on the
# real antisymmetric (rotation) part of K; see `circular_birefringence_generator`.
#
# Sign/handedness: g < 0 for silica/germania (p₁₁ − p₁₂ < 0), so a
# right-handed mechanical twist (τ_m > 0) gives Δβc = βLC − βRC < 0, which
# `circular_birefringence_generator` realizes as a counterclockwise (e1 → e2)
# rotation — l-rotatory optical activity that follows the twist, as measured in
# bibkey:ulrich1979a. Its Eq. 19 gives α = g_U·τ with g_U = −n²p₄₄ = −g, α being the
# counterclockwise rotation rate on the Poincaré sphere, so α = −Δβc.
#
# The twisted-fiber differential matrix is sometimes written as three terms
# (linear at 0°, linear at 45°, circular; bibkey:tentori2013a, Eq. 6). The
# two linear terms form a single linear/elliptical retarder whose axis rotates
# with twist — carried here by `twist_phase` advecting the intrinsic axis, not by
# this circular term. bibkey:tentori2012a, Eq. 9, writes the same g.

"""
    _photoelastic_response_to_twist_b(fiber, λ, T_K; twist_rate_rad_per_m)
    photoelastic_response_to_twist_birefringence(fiber, λ, T_K; twist_rate_rad_per_m)
    photoelastic_response_to_twist_birefringence_dω(fiber, λ, T_K; twist_rate_rad_per_m)

Signed circular birefringence from the photoelastic response to mechanical twist.

This is only the photoelastic circular component. The geometric rotation of
material axes is handled separately by axis transport, through `twist_phase`.

`λ` is the vacuum wavelength in meters, `T_K` is the temperature in kelvin, and
`twist_rate_rad_per_m` is the mechanical twist rate in rad/m.

The birefringence value is ``Δβ_c = β_LC - β_RC`` in 1/m. The derivative
``dΔβ_c/dω`` is in s/m.
"""
function _photoelastic_response_to_twist_b(
    fiber::StepIndexCrossSection,
    λ,
    T_K;
    twist_rate_rad_per_m
)
    n₀, n₀_dω = _n_core(fiber, λ, T_K)
    n₁ = n_cladding(fiber, λ, T_K)
    _validate_guided_mode(n₀, n₁)
    tr = float(twist_rate_rad_per_m)
    isfinite(tr) || throw(ArgumentError("twist_rate_rad_per_m must be finite"))
    if _mcm_iszero_all(tr)
        z = zero(n₀ * tr)
        return (z, z)
    end
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    coeff = (p11 - p12) / 2
    Δβc = coeff * n₀^2 * tr
    Δβc_dω = 2 * coeff * n₀ * n₀_dω * tr
    return (Δβc, Δβc_dω)
end

function photoelastic_response_to_twist_birefringence(
    fiber::StepIndexCrossSection, λ, T_K; twist_rate_rad_per_m
)
    return _photoelastic_response_to_twist_b(
        fiber, λ, T_K; twist_rate_rad_per_m = twist_rate_rad_per_m
    )[1]
end

function photoelastic_response_to_twist_birefringence_dω(
    fiber::StepIndexCrossSection, λ, T_K; twist_rate_rad_per_m
)
    return _photoelastic_response_to_twist_b(
        fiber, λ, T_K; twist_rate_rad_per_m = twist_rate_rad_per_m
    )[2]
end

#################################################
#
# Guided acoustic mode and backward-Brillouin shift
#
#################################################

# The acoustic field obeys a scalar Helmholtz equation analogous to the optical
# LP01 mode, so in the weakly-guiding limit the radial eigenvalue shares the
# Bessel structure of the optical mode, and Gloge's closed form
# `_waveguide_factor_gloge` serves for the acoustic V-number. The mode is core-guided
# only when the core sound velocity is below the cladding's, which holds for GeO₂-doped
# cores (GeO₂ lowers the acoustic velocity). Framework: bibkey:kobyakov2010a, §3.
#
# These are bulk/guided-mode kinematics only — the opto-acoustic overlap that sets
# the absolute Brillouin gain is not modelled, so the absolute ν_B can run ~10–15 %
# above measured values; the doping trend is the validated quantity
# bibkey:nikles1997a.

# Validity window for the acoustic-mode kinematics: the 1–2 μm band and the
# near-room-temperature range over which the tabulated sound velocities hold.
const ACOUSTIC_MODE_WAVELENGTH_VALIDITY = ValidRange(1e-6, 2e-6, "wavelength")
const ACOUSTIC_MODE_TEMPERATURE_VALIDITY = ValidRange(200.0, 300.0, "temperature")

"""
    _acoustic_v_number(a, Ω_B, v_core, v_cladding) -> V_a

Acoustic V-number of the L01 mode of a step-index fibre — the acoustic analogue of
the optical ``V = (2π a / λ)·NA``. `a` is the core radius (m), `Ω_B` the acoustic
angular frequency (rad/s), `v_core`/`v_cladding` the bulk sound velocities (m/s).
Requires `v_core < v_cladding` for every realization so the mode is core-guided.
"""
function _acoustic_v_number(a, Ω_B, v_core, v_cladding)
    _mcm_pmin(v_cladding - v_core) > 0 || throw(ArgumentError(
        "guided acoustic L01 mode requires v_core < v_cladding; got " *
        "v_core = $(v_core) m/s, v_cladding = $(v_cladding) m/s"))
    return (Ω_B * a / v_core) * sqrt(1 - (v_core / v_cladding)^2)
end

"""
    _acoustic_mode_terms(cs::StepIndexCrossSection, λ_pump, T_K; max_iter=20, rtol=1e-10)

Self-consistent guided L01 acoustic mode under the backward-Brillouin Bragg
condition, by fixed-point iteration (1–3 steps for SMF-like fibres):

    v_eff ← v_core
    repeat:
        Ω_B   = 4π·n_eff·v_eff / λ_pump
        V_a   = _acoustic_v_number(a, Ω_B, v_core, v_cladding)
        U_a   = _waveguide_factor_gloge(V_a)
        β_a   = √((Ω_B / v_core)² − (U_a / a)²)
        v_eff = Ω_B / β_a
    until |Δv_eff| / v_eff < rtol

`n_eff` is the pump's total phase index [`n_phase_total`](@ref), which includes
the frozen thermal draw-stress shift.

Returns a NamedTuple `(v_eff, v_core, v_cladding, V_a, U_a, nu_B, iterations)` —
velocities in m/s, `nu_B` (the Brillouin shift) in Hz. `λ_pump` (m) and `T_K` (K)
must lie in the model validity window; core and cladding must be
`SilicaGermaniaGlass` (so [`velocity_acoustic`](@ref) applies). Uncertain `T_K`
lifts through `Particles` — the cutoff and convergence guards reduce over the
ensemble extrema.
"""
function _acoustic_mode_terms(
    cs::StepIndexCrossSection, λ_pump, T_K; max_iter::Int = 20, rtol = 1e-10
)
    _check_range(λ_pump, ACOUSTIC_MODE_WAVELENGTH_VALIDITY)
    _check_range(T_K, ACOUSTIC_MODE_TEMPERATURE_VALIDITY)
    (cs.core_material isa SilicaGermaniaGlass &&
     cs.cladding_material isa SilicaGermaniaGlass) || throw(ArgumentError(
        "the acoustic-mode solve requires SilicaGermaniaGlass core and cladding; " *
        "got core = $(typeof(cs.core_material)), " *
        "cladding = $(typeof(cs.cladding_material))."))

    a     = r_core(cs)
    v_co  = velocity_acoustic(cs.core_material, T_K)
    v_cl  = velocity_acoustic(cs.cladding_material, T_K)
    n_eff = n_phase_total(cs, λ_pump, T_K)

    v_eff = float(v_co)
    iter  = 0
    for k in 1:max_iter
        iter = k
        Ω_B = 4π * n_eff * v_eff / λ_pump
        V_a = _acoustic_v_number(a, Ω_B, v_co, v_cl)
        # Gloge's closed form, not the exact LP₀₁ root: V_a = 7.8–13.5 lies outside the
        # eigenvalue solve's domain, where its K series fails. The ν_B it gives is
        # within 1e-4 of the exact root's (test/test_acoustic_mode.jl), against the 1 %
        # validation budget.
        U_a = _waveguide_factor_gloge(V_a)
        radicand = (Ω_B / v_co)^2 - (U_a / a)^2
        _mcm_pmin(radicand) > 0 || throw(ErrorException(
            "acoustic L01 mode is below cutoff at λ_pump = $(λ_pump) m " *
            "(Ω_B / v_core < U_a / a); unexpected for SMF-like fibres."))
        v_eff_new = Ω_B / sqrt(radicand)
        if _mcm_pmax(abs((v_eff_new - v_eff) / v_eff)) < rtol
            v_eff = v_eff_new
            break
        end
        v_eff = v_eff_new
    end

    Ω_B = 4π * n_eff * v_eff / λ_pump
    V_a = _acoustic_v_number(a, Ω_B, v_co, v_cl)
    U_a = _waveguide_factor_gloge(V_a)
    return (
        v_eff = v_eff, v_core = v_co, v_cladding = v_cl,
        V_a = V_a, U_a = U_a, nu_B = Ω_B / (2π), iterations = iter,
    )
end

"""
    brillouin_freq_shift(cs::StepIndexCrossSection, λ_pump, T_K) -> Hz

Backward-SBS Bragg shift ``ν_B = 2·n_eff·v_A / λ_pump``, with `v_A` the guided L01
effective acoustic velocity from the self-consistent mode solve. `λ_pump` is the
vacuum pump wavelength in metres and `T_K` the temperature in kelvin; both must lie
in the model validity window (1–2 μm, 200–300 K). Returns `ν_B` in Hz. Uncertain
`T_K` lifts through `Particles`.
"""
function brillouin_freq_shift(cs::StepIndexCrossSection, λ_pump, T_K)
    return _acoustic_mode_terms(cs, λ_pump, T_K).nu_B
end
