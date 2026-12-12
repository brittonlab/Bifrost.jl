"""
Shared base for the concrete cross sections in the `fiber-cross-section`
directory. Provides the `FiberCrossSection` abstract type, the
`BirefringenceResponse` structure, and the common validation methods used by
those files.

Files in this directory intentionally model only quantities that are meaningful
for a single transverse slice of fiber of infinitesimal length. They exclude
any property that depends on fiber length, path through space, accumulated
phase, or concatenation of segments, and depend only on `material-properties.jl`.
"""

#################################################
#
# Abstract structures
#
#################################################

"""
    FiberCrossSection

The supertype of every cross section. A concrete subtype defines every function listed
in [`CROSS_SECTION_API`](@ref), and Bifrost checks this when it loads.
[Adding a cross section](@ref developing-cross-section) gives the recipe for a new one.
"""
abstract type FiberCrossSection end

#################################################
#
# Interface every cross section implements
#
#################################################

"""
    manufacturer(xs::FiberCrossSection) -> Union{Nothing, String}

Return the manufacturer of the fiber, or `nothing`. It is informational and does not
enter the optical calculations.
"""
function manufacturer end

"""
    model_number(xs::FiberCrossSection) -> Union{Nothing, String}

Return the manufacturer's model number of the fiber, or `nothing`. It is informational
and does not enter the optical calculations.
"""
function model_number end

"""
    cladding_material(xs::FiberCrossSection)

Return the material of the cladding.
"""
function cladding_material end

"""
    cladding_diameter_m(xs::FiberCrossSection)

Return the cladding diameter in meters.
"""
function cladding_diameter_m end

"""
    ellipticity_axis_ratio(xs::FiberCrossSection)

Return the ratio of the major to the minor axis of the core, at least one; one is a
circular core.
"""
function ellipticity_axis_ratio end

"""
    ellipticity_axis_angle(xs::FiberCrossSection)

Return the angle of the core's major axis in radians, in the local transverse frame.
"""
function ellipticity_axis_angle end

function normalized_frequency end

"""
    mode_single_V_min(xs::FiberCrossSection)

Return the smallest normalized frequency ``V`` at which the cross section's model of the
fundamental mode holds. The author of each cross-section type states it, with its
source.
"""
function mode_single_V_min end

"""
    mode_single_V_max(xs::FiberCrossSection)

Return the largest normalized frequency ``V`` at which the cross section guides only the
fundamental mode, its cutoff of the next mode. The author of each cross-section type
states it, with its source.
"""
function mode_single_V_max end

"""
    CROSS_SECTION_API

The functions every concrete [`FiberCrossSection`](@ref) defines, each with the number
of arguments it takes, the cross section first. A method that a cross section
deliberately does not model throws
[`UnsupportedPropertyError`](@ref Bifrost.Utils.UnsupportedPropertyError). Bifrost checks
every concrete cross section against this list when it loads; a missing method throws
[`CrossSectionAPIError`](@ref).
"""
const CROSS_SECTION_API = (
    (manufacturer, 1), (model_number, 1),
    (cladding_material, 1), (cladding_diameter_m, 1),
    (ellipticity_axis_ratio, 1), (ellipticity_axis_angle, 1),
    (normalized_frequency, 3),
    (mode_single_V_min, 1), (mode_single_V_max, 1),
)

"""
    CrossSectionAPIError(cross_section, missing_methods)

Thrown at package load when the concrete cross-section type `cross_section` has no method
for the [`CROSS_SECTION_API`](@ref) functions named in `missing_methods`.
"""
struct CrossSectionAPIError <: Exception
    cross_section::Type
    missing_methods::Vector{Symbol}
end

Base.showerror(io::IO, e::CrossSectionAPIError) =
    print(io, "CrossSectionAPIError: cross section ", e.cross_section,
          " does not implement ", join(e.missing_methods, ", "),
          ". Define each CROSS_SECTION_API method, with untyped non-cross-section ",
          "arguments, returning a value or throwing UnsupportedPropertyError.")

# `Any` stands in for every argument after the cross section, so a method with a typed
# argument does not satisfy the check.
function _validate_cross_section_api(X::Type)
    missing_methods = [nameof(f) for (f, arity) in CROSS_SECTION_API
                       if !hasmethod(f, Tuple{X, ntuple(_ -> Any, arity - 1)...})]
    isempty(missing_methods) || throw(CrossSectionAPIError(X, missing_methods))
    return nothing
end

# Validates every non-abstract subtype of `T`, recursing through abstract ones. Called once
# in the module body, after every cross-section file is included.
function _validate_cross_section_apis(T::Type = FiberCrossSection)
    for S in subtypes(T)
        isabstracttype(S) ? _validate_cross_section_apis(S) :
            _validate_cross_section_api(S)
    end
    return nothing
end

"""
    _cross_section_label(xs::FiberCrossSection) -> String

Human-readable identity for a cross section, for use in `Base.show` methods:
`"manufacturer model_number"` when both are set, else whichever of the two is set, else
the concrete type name.
"""
function _cross_section_label(xs::FiberCrossSection)
    maker = manufacturer(xs)
    model = model_number(xs)
    !isnothing(maker) && !isnothing(model) && return string(maker, " ", model)
    return something(model, maker, string(nameof(typeof(xs))))
end

struct BirefringenceResponse{T}
    Δβ::T
    dω::T
end

#################################################
#
# Validation utilities
#
#################################################

function validate_positive_length(value, name::AbstractString)
    x = float(value)
    xmin = _mcm_pmin(x)
    _mcm_allfinite(x) && xmin > zero(xmin) ||
        throw(ArgumentError("$(name) must be a finite positive value in meters"))
    return x
end

function validate_bend_curvature(bend_curvature_per_m)
    kmin = _mcm_pmin(bend_curvature_per_m)
    # Curvature is the natural variable of the bend terms: straight is `0`, an
    # ordinary interior value, so there is no non-finite sentinel to admit here
    # (the `Inf` radius the `1/κ` parametrization needed is what this replaces).
    _mcm_allfinite(bend_curvature_per_m) && kmin >= zero(kmin) ||
        throw(ArgumentError(
            "bend_curvature_per_m must be a finite non-negative value in 1/m"
        ))
    return bend_curvature_per_m
end

function validate_axis_ratio(axis_ratio)
    rmin = _mcm_pmin(axis_ratio)
    _mcm_allfinite(axis_ratio) && rmin >= one(rmin) ||
        throw(ArgumentError("axis_ratio must be a finite value >= 1 (major/minor)"))
    return axis_ratio
end