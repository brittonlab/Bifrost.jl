"""
Material properties for optical glasses.

This file defines base types and common algebraic methods that will
be available to all specific materials defined in the material folder.

Units (SI unless noted):
- λ                     wavelength in m
- T_K                   temperature in K
- x_ge, x_f             dopant molar fraction (dimensionless; range is per-material)
- refractive indices, Poisson ratio, photoelastic constants: dimensionless
- cte                   1/K
- softening_temperature  K
- youngs_modulus        Pa
- nonlinear_refractive_index (n_2)  m²/W

Every concrete material defines each method in [`MATERIAL_PROPERTY_API`](@ref), returning
a value or throwing [`UnsupportedPropertyError`](@ref); package load fails with
[`MaterialAPIError`](@ref) for a material that does not.
"""
abstract type AbstractMaterial end

#################################################
#
# Material property API
#
#################################################

"""
    _refractive_index(material, λ, T_K)
    refractive_index(material, λ, T_K)
    refractive_index_dω(material, λ, T_K)

Material refractive index.

These methods are owned by concrete materials (subtypes of `AbstractMaterial`); they are
not defined on `AbstractMaterial` itself. `λ` is wavelength in m. `T_K` is temperature in
K. `refractive_index` returns a dimensionless refractive index. `refractive_index_dω`
returns d(n)/dω in s.
"""
function refractive_index end
function refractive_index_dω end

"""
    cte(material, T_K)

Linear coefficient of thermal expansion of `material`, in 1/K. `T_K` is temperature in K,
inside the material's temperature window; outside it, the call throws `ArgumentError`.
"""
function cte end

"""
    softening_temperature(material, T_K)

Glass softening temperature of `material`, in K. `T_K` is temperature in K, inside the
material's temperature window; outside it, the call throws `ArgumentError`.
"""
function softening_temperature end

"""
    poisson_ratio(material, T_K)

Dimensionless Poisson ratio of `material`. `T_K` is temperature in K, inside the material's
temperature window; outside it, the call throws `ArgumentError`.
"""
function poisson_ratio end

"""
    photoelastic_constants(material, T_K)

Dimensionless Pockels photoelastic constants `(p₁₁, p₁₂)` of `material`. `T_K` is
temperature in K, inside the material's temperature window; outside it, the call throws
`ArgumentError`.
"""
function photoelastic_constants end

"""
    youngs_modulus(material, T_K)

Young's modulus of `material`, in Pa. `T_K` is temperature in K, inside the material's
temperature window; outside it, the call throws `ArgumentError`.
"""
function youngs_modulus end

"""
    nonlinear_refractive_index(material, λ, T_K)

Kerr nonlinear refractive index `n₂` of `material`, in m²/W. `λ` is wavelength in m.
`T_K` is temperature in K, inside the material's temperature window; outside it, the
call throws `ArgumentError`.
"""
function nonlinear_refractive_index end

"""
    density(material, T_K)

Mass density `ρ` of `material`, in kg/m³.

Owned by concrete materials (subtypes of `AbstractMaterial`); not defined on
`AbstractMaterial` itself. `T_K` is temperature in K, inside the material's temperature
window; outside it, the call throws `ArgumentError`. Materials that do not model density
throw [`UnsupportedPropertyError`](@ref).
"""
function density end

"""
    velocity_acoustic(material, T_K)

Longitudinal acoustic velocity `v_A` of `material`, in m/s.

Owned by concrete materials; not defined on `AbstractMaterial` itself. `T_K` is temperature
in K, inside the material's temperature window; outside it, the call throws `ArgumentError`.
Materials that do not model it throw [`UnsupportedPropertyError`](@ref).
"""
function velocity_acoustic end

"""
    stiffness_longitudinal(material, T_K)

Longitudinal elastic stiffness `C₁₁ = ρ·v_A²` of `material`, in Pa.

Derived generically for every `AbstractMaterial` from [`density`](@ref) (`ρ`)
and [`velocity_acoustic`](@ref) (`v_A`); a material that models neither input
propagates its [`UnsupportedPropertyError`](@ref). `T_K` is temperature in K.
"""
stiffness_longitudinal(material::AbstractMaterial, T_K) =
    density(material, T_K) * velocity_acoustic(material, T_K)^2

"""
    runtime_range(material) -> NamedTuple

Runtime validity window of `material`: a `NamedTuple` of [`ValidRange`](@ref)s keyed by
quantity, e.g. `runtime_range(SiO2()).λ.lo`. A material without restrictions declares
`NamedTuple()` explicitly.
"""
function runtime_range end

# Return `value`, a property that the material's model holds constant in temperature,
# once `T_K` lies inside the material's temperature window.
_constant_in_temperature(material, T_K, value) =
    (_check_range(T_K, runtime_range(material).T_K); value)

"""
    MATERIAL_PROPERTY_API

The material property API as `(function, arity)` pairs, material argument included. Every
concrete [`AbstractMaterial`](@ref) defines each method with untyped non-material
arguments; a deliberately unmodeled property throws
[`UnsupportedPropertyError`](@ref). A method that takes `T_K` throws `ArgumentError` for a
temperature outside the material's window, [`runtime_range`](@ref)`(material).T_K` or a
narrower one, even when the property does not vary with temperature. Package load fails with
[`MaterialAPIError`](@ref) for any material missing a method, so adding an entry imposes the
property on every material.
"""
const MATERIAL_PROPERTY_API = (
    (cte, 2), (softening_temperature, 2), (poisson_ratio, 2),
    (photoelastic_constants, 2), (youngs_modulus, 2),
    (density, 2), (velocity_acoustic, 2),
    (nonlinear_refractive_index, 3),
    (refractive_index, 3), (refractive_index_dω, 3),
    (runtime_range, 1),
)

"""
    MaterialAPIError(material, missing_methods)

Thrown at package load when the concrete material type `material` has no method for the
[`MATERIAL_PROPERTY_API`](@ref) functions named in `missing_methods`.
"""
struct MaterialAPIError <: Exception
    material::Type
    missing_methods::Vector{Symbol}
end

Base.showerror(io::IO, e::MaterialAPIError) =
    print(io, "MaterialAPIError: material ", e.material, " does not implement ",
          join(e.missing_methods, ", "), ". Define each MATERIAL_PROPERTY_API method, ",
          "with untyped non-material arguments, returning a value or throwing ",
          "UnsupportedPropertyError.")

# `Any` stands in for every non-material argument, so a method with a typed argument does
# not satisfy the check.
function _validate_material_api(M::Type)
    missing_methods = [nameof(f) for (f, arity) in MATERIAL_PROPERTY_API
                       if !hasmethod(f, Tuple{M, ntuple(_ -> Any, arity - 1)...})]
    isempty(missing_methods) || throw(MaterialAPIError(M, missing_methods))
    return nothing
end

# Validates every non-abstract subtype of `T`, recursing through abstract ones. Called once
# in the module body, after every material file is included.
function _validate_material_apis(T::Type = AbstractMaterial)
    for S in subtypes(T)
        isabstracttype(S) ? _validate_material_apis(S) : _validate_material_api(S)
    end
    return nothing
end

#################################################
#
# Common interpolation utilities
#
#################################################

# Used for simple scalar interpolation
_interpolate_scalar(a, b, x) = (one(x) - x) * a + x * b

# Used for photoelastic_constants which are paired
function _interpolate_pair(a::Tuple, b::Tuple, x)
    return (
        _interpolate_scalar(a[1], b[1], x),
        _interpolate_scalar(a[2], b[2], x)
    )
end

#################################################
#
# Sellmeier coefficient calculation methods
#
#################################################

"""
Most materials are modeled with the Sellmeier equation:
``n^2 = 1 + \\sum_{i=1}^n B_i\\lambda^2/(\\lambda^2 - C_i^2)`` where ``B_i`` and ``C_i`` are
strength and wavelength properties of each resonance used in the
calculation. The functions

    _sellmeier_index_from_coefficients(coeffs, λ) -> Float64
    _sellmeier_index_from_coefficients_dω(coeffs, λ) -> Tuple

provide the refractive index given the Sellmeier coefficients B and C and the wavelength
λ, with coeffs specified as an n-tuple of 2-tuples (B, C). Thus, if appropriate, your
material could simply implement

    _refractive_index(material::YourMaterial, λ, T_K) =
        _sellmeier_index_from_coefficients_dω(YOUR_COEFFICIENTS, λ)

Sellmeier coefficients are often functions of other parameters such as temperature or molar 
fraction of a dopant. We provide the _evaluate_sellmeier_polynomials(B_coeffs, C_coeffs, x)
and _evaluate_sellmeier_constants(coeffs, x) utilities; see silica.jl and germania.jl for
examples of their use. 

These evaluators are pure numerics and do no domain validation: callers validate their
inputs at the `refractive_index` entry via `_check_range` against the material's
`runtime_range`.
"""

function _evaluate_sellmeier_polynomials(B_coeffs, C_coeffs, x)
    return map((B, C) -> (evalpoly(x, B), evalpoly(x, C)), B_coeffs, C_coeffs)
end

function _evaluate_sellmeier_constants(coeffs, x)
    scale = one(x)
    return map(coeffs) do (B, C)
        (B * scale, C * scale)
    end
end

function _sellmeier_index_from_coefficients(coeffs, λ)
    λ_um = λ * 1e6
    total = one(λ_um)
    for (B, C) in coeffs
        total += B * λ_um^2 / (λ_um^2 - C^2)
    end
    return sqrt(total)
end

function _sellmeier_index_from_coefficients_dω(coeffs, λ)
    λ_um = λ * 1e6
    total = one(λ_um)
    dtotal_dλm = zero(λ_um)
    for (B, C) in coeffs
        denom = λ_um^2 - C^2
        total += B * λ_um^2 / denom
        dterm_dλum = -2 * B * λ_um * C^2 / denom^2
        dtotal_dλm += dterm_dλum * 1e6
    end
    n = sqrt(total)
    dn_dλ = dtotal_dλm / (2 * n)
    dλ_dω = -(λ^2) / (2π * u.c)
    return (n, dn_dλ * dλ_dω)
end
