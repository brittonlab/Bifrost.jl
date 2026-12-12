"""
Construct and query three-dimensional smooth space curves.

This file defines a small authoring DSL for building piecewise paths from
local-frame segment primitives, compiling them to an immutable global-frame
form, and querying differential geometry (position, tangent, curvature and
curvature vector, torsion) and spin along arc length. The transverse
frame exposed by `bishop_e1`/`bishop_e2`/`bishop_frame` is the parallel-transported
(Bishop / relatively-parallel) frame: continuous everywhere, zero twist about
the tangent, anchored at the path start by a static lab-frame convention.

# Two layers

- `PathBuilder` (mutable) — the authoring target for the bang-DSL below, and the
  authored spec that `Fiber` binds and `FiberModel` copies.
- `Path` (immutable) — the built form: the placed segments and one per-segment table,
  one row per authored segment, read by the queries, the generators and the ensemble.

`build(::PathBuilder) → Path` places the whole path in one loop, chaining the
construction frame and transporting the Bishop frame from segment to segment.

# Authoring

Sliding-frame segments, and `jumpto!` connectors to global targets:

    pb = PathBuilder(; point = (0, 0, 0), outgoing_tangent = (0, 0, 1))
    straight!(pb; length = 1.0)
    bend!(pb; radius = 0.05, angle = π/2)
    jumpto!(pb; point = (0.3, 0.0, 1.2))   # arc–straight–arc connector to a target
    straight!(pb; length = 0.02)
    path = build(pb)

A path starts at the constructor's `point`, heading along `outgoing_tangent`, holds at
least one segment, and ends at the exit of its last segment. A `jumpto!` is a connector
segment: it bends from the current position and tangent to a global target, and may sit
anywhere in a path, any number of times.

# Spin

Material spin is authored in runs: [`spin!`](@ref) opens a run covering every segment
appended after it, connectors included, until the next `spin!`. Segments authored before
the first `spin!` form a run without spin. The rate of a run is

- `nothing` — no spin;
- a `Real` — a constant rate (rad/m);
- the named sinusoid `(; offset, amplitude, wavenumber, phase)` — the rate
  `offset + amplitude·sin(wavenumber·m + phase)` of run-local material arc length `m`,
  with `m = 0` at the run start.

The spin **phase** is continuous along the whole path: each run starts at the phase the
previous run ended with, and a run without spin carries it through unchanged. The rate
is written in material (unstrained) coordinate, so `:T_K` or `:tension` strain
conserves the turns over each segment (see [`spin_rate`](@ref)).

# Interface

    arc_length(seg_or_path)
    arc_length(path, s1, s2)
    curvature(seg_or_path, s)
    curvature_vector(path, s)
    geometric_torsion(seg_or_path, s)
    twist_rate(seg_or_path, s)
    twist_phase(path, s)
    spin_rate(path, s)
    spin_phase(path, s)
    position(path, s)
    tangent(path, s)
    bishop_e1(path, s)   # transported (Bishop) e1
    bishop_e2(path, s)   # transported (Bishop) e2 = T × e1
    bishop_frame(path, s)
    local_segment(path, s)
    breakpoints(path)
    sample(path, s_values)
    sample_uniform(path; n)
    sample_path(path, s1, s2; fidelity)
"""

using LinearAlgebra

# -----------------------------------------------------------------------
# Abstract segment type
# -----------------------------------------------------------------------

"""
    AbstractPathSegment

Supertype for all local-frame path segment primitives (straight, bend,
catenary, helix, rotator, and the resolved arc–straight–arc connector).

Each concrete segment defines its geometry in its own local frame, starting at
the origin with tangent along local `+z`. The `build` placement loop rotates
and chains these local descriptions into the global frame.

# Implementation

A concrete segment must implement the following, where local arc length is
`s ∈ [0, arc_length(seg)]`. The return element type `T` follows the segment's
own type parameter (`Float64` for deterministic segments, `Particles` for
MCM-valued fields):

| Method | Returns |
| --- | --- |
| `arc_length(seg)` | `T` |
| `curvature(seg, s)` | `T` (κ, 1/m) |
| `geometric_torsion(seg, s)` | `T` (τ_geom, rad/m) |
| `position_local(seg, s)` | length-3 `AbstractVector{T}` |
| `tangent_local(seg, s)` | unit length-3 `AbstractVector{T}` |
| `_curvature_vector_local(seg, s)` | length-3 `AbstractVector{T}` (k⃗ = dT/ds) |
| `_parallel_transport_local(seg, v, s)` | length-3 `AbstractVector{T}` |
| `_normal_local(seg, s)` | unit length-3 `AbstractVector{T}` (internal construction axes) |
| `_binormal_local(seg, s)` | unit length-3 `AbstractVector{T}` (internal construction axes) |
| `end_position_local(seg)` | length-3 `AbstractVector{T}` |
| `_end_frame_local(seg)` | `(T, N, B)`, each length-3 `AbstractVector{T}` |

`_normal_local`/`_binormal_local`/`_end_frame_local` are internal geometric
construction axes (they orient `axis_angle`, the placement chaining, and the
connector boundary data). The public
transverse frame returned by [`bishop_e1`](@ref)/[`bishop_e2`](@ref) is the
parallel-transported (Bishop) frame built from `_parallel_transport_local`.

[`JumpTo`](@ref) and the `labframe!` connector are unresolved: `build` resolves each
where it is placed into an arc–straight–arc connector.
"""
abstract type AbstractPathSegment end

# -----------------------------------------------------------------------
# AbstractMeta — per-segment annotations
# -----------------------------------------------------------------------

"""
    AbstractMeta

Supertype for per-segment annotations carried in a segment's `meta` bag, a read-only
vector of `AbstractMeta` fixed when the segment is constructed.

`path-geometry.jl` is deliberately ignorant of what the bag contains;
downstream layers define their own `AbstractMeta` subtypes (see
`path-geometry-meta.jl`) and decide how to act on them. The geometry layer does
not interpret any `AbstractMeta` directly (spin is authored with [`spin!`](@ref),
not meta — see the file-header "Spin" section).
"""
abstract type AbstractMeta end

"""
    segment_meta(seg::AbstractPathSegment) -> AbstractVector{AbstractMeta}

Return the segment's `meta` annotation bag, or an empty vector if it has none. The bag
is read-only: writing to it throws. Construct a new segment to change its meta.
"""
segment_meta(seg::AbstractPathSegment) =
    :meta ∈ fieldnames(typeof(seg)) ? seg.meta : _NO_META

# The meta a segment stores: a copy of `meta`, read-only.
_meta_read_only(meta) = _ReadOnlyVector(Vector{AbstractMeta}(meta))

const _NO_META = _meta_read_only(AbstractMeta[])

"""
    PathReadOnlyError(index)

A write to path data that is fixed at construction: a segment's `meta`, or a column of a
built [`Path`](@ref). A `Fiber` holds both, and the solutions of a `Fiber` share it, so
none of them can change. To change the data, construct a new segment or author a new
`PathModel`, and realize it again. `index` is the index the write named.
"""
struct PathReadOnlyError <: Exception
    index::Int
end

Base.showerror(io::IO, e::PathReadOnlyError) = print(io,
    "PathReadOnlyError: a segment's meta and a built path's columns are read-only, so ",
    "the write to index $(e.index) was refused. Construct a new segment or author a new ",
    "PathModel instead.")

# Every write to a `_ReadOnlyVector` that Base routes through `setindex!`: indexing,
# broadcasting, `fill!`, `copyto!`, `sort!` and writes through a view.
Base.setindex!(::_ReadOnlyVector, _, i::Int) = throw(PathReadOnlyError(i))

"""
    _bifrost_meta_token(io, seg) -> Union{Nothing,String}

Render `seg`'s non-`Nickname` meta for its own compact `show` (the nickname itself is
always shown inline by the caller, unwrapped to a bare string — see each segment's
`Base.show`). When `io` carries a `:bifrost_meta_registry` (set by a container's full
display while itemizing many segments — see `_BifrostMetaRegistry`), returns a short
`"[meta1]"`-style reference into that shared lookup table instead of repeating the same
rendered text once per segment that carries it. Returns `nothing` when the segment
carries no meta beyond (optionally) its `Nickname`.
"""
function _bifrost_meta_token(io::IO, seg)
    others = [m for m in segment_meta(seg) if !(m isa Nickname)]
    isempty(others) && return nothing
    rendered = _bifrost_list_compact(others)
    reg = get(io, :bifrost_meta_registry, nothing)
    isnothing(reg) && return rendered
    return string("[", _bifrost_meta_key!(reg, rendered), "]")
end

"""
    _segment_twist(seg::AbstractPathSegment) -> TwistRate

Return the segment's mechanical-twist rate spec, or `nothing` if it has none.
"""
_segment_twist(seg::AbstractPathSegment) =
    :twist ∈ fieldnames(typeof(seg)) ? seg.twist : nothing

"""
    twist_rate(seg::AbstractPathSegment, s) -> value

Return the mechanical-twist rate (rad/m) at segment-local arc length `s`. Part
of the [`AbstractPathSegment`](@ref) interface, beside `curvature` and
`geometric_torsion`; defaults to evaluating the segment's `twist` field (zero
for an untwisted segment).
"""
twist_rate(seg::AbstractPathSegment, s) = _eval_rate(_segment_twist(seg), s)

# -----------------------------------------------------------------------
# Quadrature helper (spin-phase accumulation)
# -----------------------------------------------------------------------

"""
    _integrate_rate(rate, a, b)

Integrate a spin `rate` over the run-local material interval `[a, b]`, in closed form:
a `nothing` rate (no spin) integrates to `0`, a constant to `rate·(b − a)`, and the
named sinusoid to its antiderivative difference.
"""
_integrate_rate(::Nothing, a::Float64, b::Float64) = 0.0

# `::Real` (not `::Float64`) so a `Particles` constant rate integrates without
# coercion; `Float64 <: Real`, so plain spin still hits this branch.
_integrate_rate(rate::Real, a::Float64, b::Float64) = rate * (b - a)

# The named sinusoid, converted from its named tuple at the authoring boundary
# (`_author_spin`), each parameter a Float64 or `Particles`. Keeping the parameters as
# fields lets scalarize select aligned particles before build. It is not a `Function`,
# so a column of spin rates stays a small concrete union.
struct _SinusoidalSpinRate{A<:Real,B<:Real,C<:Real,D<:Real}
    offset::A
    amplitude::B
    wavenumber::C
    phase::D
end

(rate::_SinusoidalSpinRate)(s) =
    rate.offset + rate.amplitude * sin(rate.wavenumber * s + rate.phase)

# The sinusoid of a scalar model, as a `Path` stores it.
const _ScalarSinusoid = _SinusoidalSpinRate{Float64, Float64, Float64, Float64}

function _integrate_rate(rate::_SinusoidalSpinRate, a::Float64, b::Float64)
    width = b - a
    midpoint = (a + b) / 2
    return rate.offset * width + rate.amplitude * width *
           sin(rate.wavenumber * midpoint + rate.phase) *
           sinc(rate.wavenumber * width / (2π))
end

# -----------------------------------------------------------------------
# Rate evaluation (per-segment twist / spin rate at a local arc length)
# -----------------------------------------------------------------------

"""
    TwistRate

Type of a per-segment mechanical-twist rate specification: `nothing` (no twist) or
a `Real` constant (rad/m, including an MCM `Particles`). Mechanical twist is a
constant rate per segment; approximate a varying profile with consecutive
constant-twist segments.
"""
const TwistRate = Union{Nothing, Real}

"""
    _validate_twist_rate(twist)

Throw if `twist` is function-valued. Mechanical twist is a constant rate (rad/m)
per segment (see [`TwistRate`](@ref)); approximate a varying profile with
consecutive constant-twist segments.
"""
_validate_twist_rate(::Union{Nothing,Real}) = nothing
_validate_twist_rate(twist) = error(
    "twist must be a constant rate (rad/m); function-valued twist is not " *
    "supported — approximate a varying profile with consecutive " *
    "constant-twist segments.")

"""
    _eval_rate(rate, s) -> value

Evaluate a twist `rate` at local arc length `s`: `nothing` → `0`, a `Real`
constant → itself. Branch-free per type so a `Particles` constant propagates
without coercion; the `nothing` zero matches the element type of `s`, so a
`Particles`-valued `s` (a physical local position under segment-local
propagation) yields a `Particles` zero rather than coercing.
"""
_eval_rate(::Nothing, s::Integer) = 0.0
_eval_rate(::Nothing, s) = zero(s)
_eval_rate(rate::Real, s) = rate

"""
    SegmentDomainError(segment, field, value, nickname)

An authored segment has a field that must be positive and is not. `segment` names the
segment type, such as `:BendSegment`, `field` the field, such as `:angle`, and `value` the
value it was given, in the field's own units. `nickname` is the segment's `Nickname`
label, or `nothing`.

An uncertain field is checked as each of its samples is realized, so for one, a
[`ParticleSolveError`](@ref Bifrost.PathIntegral.ParticleSolveError) wraps this error
and names the sample.
"""
struct SegmentDomainError <: Exception
    segment::Symbol
    field::Symbol
    value::Float64
    nickname::Union{Nothing,String}
end

function Base.showerror(io::IO, e::SegmentDomainError)
    name = isnothing(e.nickname) ? string(e.segment) : "$(e.segment) $(repr(e.nickname))"
    print(io, "SegmentDomainError: ", name, " has ", e.field, " = ", e.value,
          "; it must be positive.")
    e.segment === :BendSegment && e.field === :angle &&
        print(io, " A bend the other way takes axis_angle + π.")
end

# Throw a `SegmentDomainError` unless `x > 0`. An uncertain `x` is held unchecked: each
# sample is checked by this same call when its lane is realized, so the failure names its
# sample.
function _check_positive(segment::Symbol, field::Symbol, x, meta)
    _mcm_is_particles(x) || x > 0 ||
        throw(SegmentDomainError(segment, field, x, _nickname(meta)))
    return nothing
end

# -----------------------------------------------------------------------
# StraightSegment
# -----------------------------------------------------------------------

"""
    StraightSegment{T,W} <: AbstractPathSegment

Straight line segment of positive `length`, in meters, along the local tangent; `W` is
the type of its mechanical-twist rate (see [`TwistRate`](@ref)). A `length` of zero or
less throws a [`SegmentDomainError`](@ref).
"""
struct StraightSegment{T,W<:TwistRate} <: AbstractPathSegment
    length::T
    twist::W
    meta::_ReadOnlyVector{AbstractMeta}

    """
        StraightSegment(length, twist=nothing; meta=AbstractMeta[]) -> StraightSegment

    Construct a straight segment of positive `length`, optionally
    carrying a mechanical-twist rate `twist` (see [`TwistRate`](@ref)). See
    [`AbstractPathSegment`](@ref).
    """
    function StraightSegment(length, twist = nothing; meta = AbstractMeta[])
        _check_positive(:StraightSegment, :length, length, meta)
        _validate_twist_rate(twist)
        new{typeof(length),typeof(twist)}(length, twist, _meta_read_only(meta))
    end
end

function Base.show(io::IO, seg::StraightSegment)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, string("L=", _bifrost_round(seg.length), " m"))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "Straight", parts)
end

"""
    arc_length(seg::AbstractPathSegment) -> T

Return the segment's total arc length (the local-frame interface method; see
[`AbstractPathSegment`](@ref)).
"""
arc_length(seg::StraightSegment)         = seg.length

"""
    curvature(seg::AbstractPathSegment, s) -> T

Return the curvature κ (1/m) at local arc length `s`. See
[`AbstractPathSegment`](@ref).
"""
curvature(seg::StraightSegment, _)       = zero(seg.length)

"""
    geometric_torsion(seg::AbstractPathSegment, s) -> T

Return the geometric torsion τ (rad/m) at local arc length `s`. See
[`AbstractPathSegment`](@ref).
"""
geometric_torsion(seg::StraightSegment, _) = zero(seg.length)

"""
    position_local(seg::AbstractPathSegment, s) -> AbstractVector{T}

Return the position at local arc length `s`, in the segment's local frame. See
[`AbstractPathSegment`](@ref).
"""
position_local(seg::StraightSegment, s)   = SVector(zero(s), zero(s), s)

"""
    tangent_local(seg::AbstractPathSegment, s) -> AbstractVector{T}

Return the unit tangent at local arc length `s`, in the local frame. See
[`AbstractPathSegment`](@ref).
"""
tangent_local(seg::StraightSegment, _)    =
    SVector(zero(seg.length), zero(seg.length), one(seg.length))

"""
    _normal_local(seg::AbstractPathSegment, s) -> AbstractVector{T}

Return the unit normal at local arc length `s`, in the local frame. See
[`AbstractPathSegment`](@ref).
"""
_normal_local(seg::StraightSegment, _)     =
    SVector(one(seg.length), zero(seg.length), zero(seg.length))

"""
    _binormal_local(seg::AbstractPathSegment, s) -> AbstractVector{T}

Return the unit binormal at local arc length `s`, in the local frame. See
[`AbstractPathSegment`](@ref).
"""
_binormal_local(seg::StraightSegment, _)   =
    SVector(zero(seg.length), one(seg.length), zero(seg.length))

"""
    end_position_local(seg::AbstractPathSegment) -> AbstractVector{T}

Return the segment's endpoint position in its local frame. See
[`AbstractPathSegment`](@ref).
"""
end_position_local(seg::StraightSegment)  =
    SVector(zero(seg.length), zero(seg.length), seg.length)

"""
    _end_frame_local(seg::AbstractPathSegment) -> (T, N, B)

Return the `(tangent, normal, binormal)` frame at the segment's end, in its
local frame. See [`AbstractPathSegment`](@ref).
"""
function _end_frame_local(seg::StraightSegment)
    T = SVector(zero(seg.length), zero(seg.length), one(seg.length))
    N = SVector(one(seg.length), zero(seg.length), zero(seg.length))
    B = SVector(zero(seg.length), one(seg.length), zero(seg.length))
    return (T, N, B)
end

# -----------------------------------------------------------------------
# BendSegment  (circular arc)
# -----------------------------------------------------------------------

"""
    BendSegment(radius, angle, axis_angle = 0.0, twist = nothing; meta = AbstractMeta[])

Circular arc of radius `radius` (m) sweeping `angle` (rad) toward the inward normal at
`axis_angle` (rad) from the local N-axis.

In the local frame (local z = incoming tangent, local x = incoming normal,
local y = incoming binormal), the inward normal direction is:
    n̂ = cos(axis_angle)·x̂ + sin(axis_angle)·ŷ

Curvature κ = 1 / radius. `radius` and `angle` must be positive, since `axis_angle`
sets the direction of the bend, and a bend the other way takes `axis_angle + π`. Outside that domain the constructor throws a
[`SegmentDomainError`](@ref).
"""
struct BendSegment{T,W<:TwistRate} <: AbstractPathSegment
    radius::T
    angle::T       # total angle swept (rad)
    axis_angle::T  # orientation of inward normal in transverse plane (rad)
    twist::W
    meta::_ReadOnlyVector{AbstractMeta}

    function BendSegment(radius, angle, axis_angle = 0.0, twist = nothing;
                         meta = AbstractMeta[])
        _check_positive(:BendSegment, :radius, radius, meta)
        _check_positive(:BendSegment, :angle, angle, meta)
        _validate_twist_rate(twist)
        r, a, x = promote(radius, angle, axis_angle)
        new{typeof(r),typeof(twist)}(r, a, x, twist, _meta_read_only(meta))
    end
end

function Base.show(io::IO, seg::BendSegment)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, string("R=", _bifrost_round(seg.radius), " m"))
    push!(parts, string("θ=", _bifrost_round(seg.angle), " rad"))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "Bend", parts)
end

arc_length(seg::BendSegment)         = seg.radius * seg.angle
curvature(seg::BendSegment, _)       = one(seg.radius) / seg.radius
geometric_torsion(seg::BendSegment, _) = zero(seg.radius)

function position_local(seg::BendSegment, s)
    R   = seg.radius
    θ   = s / R
    φ   = seg.axis_angle
    n̂   = SVector(cos(φ), sin(φ), zero(φ))
    return R * (1 - cos(θ)) * n̂ + SVector(zero(R), zero(R), R * sin(θ))
end

function tangent_local(seg::BendSegment, s)
    R = seg.radius
    θ = s / R
    φ = seg.axis_angle
    return SVector(sin(θ) * cos(φ), sin(θ) * sin(φ), cos(θ))
end

function _normal_local(seg::BendSegment, s)
    R = seg.radius
    θ = s / R
    φ = seg.axis_angle
    return SVector(cos(θ) * cos(φ), cos(θ) * sin(φ), -sin(θ))
end

function _binormal_local(seg::BendSegment, _)
    φ = seg.axis_angle
    return SVector(-sin(φ), cos(φ), zero(φ))   # constant for circular arc (zero torsion)
end

function end_position_local(seg::BendSegment)
    R = seg.radius
    θ = seg.angle
    φ = seg.axis_angle
    n̂ = SVector(cos(φ), sin(φ), zero(φ))
    return R * (1 - cos(θ)) * n̂ + SVector(zero(R), zero(R), R * sin(θ))
end

function _end_frame_local(seg::BendSegment)
    θ = seg.angle
    φ = seg.axis_angle
    T = SVector(sin(θ) * cos(φ), sin(θ) * sin(φ),  cos(θ))
    N = SVector(cos(θ) * cos(φ), cos(θ) * sin(φ), -sin(θ))
    B = SVector(-sin(φ), cos(φ), zero(φ))
    return (T, N, B)
end

# -----------------------------------------------------------------------
# CatenarySegment
# -----------------------------------------------------------------------

"""
    CatenarySegment(a, length, axis_angle)

A catenary curve in the plane whose horizontal direction is at `axis_angle`
from the local N-axis.  `a` (m) is the catenary parameter (a = T₀/(ρg),
the ratio of horizontal tension to weight per unit length).

The segment starts with `T(0) = ẑ` (framework invariant).  The curvature
is maximal (κ = 1/a) at the arc-length midpoint `s = length/2` (the vertex),
giving a symmetric curvature profile; the vertex tangent is **not** ẑ.  The
fiber deflects in the **−n̂** direction (where n̂ = [cos(axis_angle),
sin(axis_angle), 0]) as s increases.  Curvature:
κ(s) = a / (a² + (s − length/2)²).
"""
struct CatenarySegment{T,W<:TwistRate} <: AbstractPathSegment
    a::T
    length::T
    axis_angle::T
    twist::W
    meta::_ReadOnlyVector{AbstractMeta}

    function CatenarySegment(a, length, axis_angle = 0.0, twist = nothing;
                             meta = AbstractMeta[])
        _check_positive(:CatenarySegment, :a, a, meta)
        _check_positive(:CatenarySegment, :length, length, meta)
        _validate_twist_rate(twist)
        av, L, x = promote(a, length, axis_angle)
        new{typeof(av),typeof(twist)}(av, L, x, twist, _meta_read_only(meta))
    end
end

function Base.show(io::IO, seg::CatenarySegment)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, string("a=", _bifrost_round(seg.a), " m"))
    push!(parts, string("L=", _bifrost_round(seg.length), " m"))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "Catenary", parts)
end

arc_length(seg::CatenarySegment)         = seg.length
geometric_torsion(seg::CatenarySegment, _) = zero(seg.a)

function curvature(seg::CatenarySegment, s)
    a = seg.a
    u = s - seg.length / 2
    return a / (a^2 + u^2)
end

# ∫₀ᴸ κ² ds (1/m). With u = s − L/2 and h = L/2, κ² = a²/(a² + u²)², whose antiderivative
# is u/(2(a² + u²)) + atan(u/a)/(2a).
function _curvature_squared_integral(seg::CatenarySegment)
    a = seg.a
    h = seg.length / 2
    return h / (a^2 + h^2) + atan(h / a) / a
end

function position_local(seg::CatenarySegment, s)
    a = seg.a
    φ = seg.axis_angle
    n̂ = SVector(cos(φ), sin(φ), zero(φ))
    h  = seg.length / 2
    vh = h / a
    q0 = sqrt(1 + vh^2)
    u  = s - h
    w  = u / a
    q  = sqrt(1 + w^2)
    dH    = a * (q0 - q)
    dZ    = a * (asinh(w) + asinh(vh))
    horiz = (dH - dZ * vh) / q0
    vert  = (dH * vh + dZ) / q0
    return horiz * n̂ + SVector(zero(a), zero(a), vert)
end

function tangent_local(seg::CatenarySegment, s)
    a = seg.a
    φ = seg.axis_angle
    h  = seg.length / 2
    vh = h / a
    q0 = sqrt(1 + vh^2)
    w  = (s - h) / a
    q  = sqrt(1 + w^2)
    # After rotating the symmetric catenary by -theta0 about b-hat so T(0)=z-hat:
    # T'_n = -(w+vh)/(q*q0) = -(s/a)/(q*q0),  T'_z = (1 - w*vh)/(q*q0)
    t_n = -(s / a) / (q * q0)
    t_z = (1 - w * vh) / (q * q0)
    return SVector(t_n * cos(φ), t_n * sin(φ), t_z)
end

function _normal_local(seg::CatenarySegment, s)
    # N = dT/ds / |dT/ds|; for the rotated catenary N'_n = -T'_z (scalar),
    # N'_z = T'_n (scalar), i.e. N is T rotated 90 deg CW in the (n-hat, z) plane.
    a = seg.a
    φ = seg.axis_angle
    h  = seg.length / 2
    vh = h / a
    q0 = sqrt(1 + vh^2)
    w  = (s - h) / a
    q  = sqrt(1 + w^2)
    t_n = -(s / a) / (q * q0)
    t_z = (1 - w * vh) / (q * q0)
    # N'_n = -t_z,  N'_z = t_n
    return SVector(-t_z * cos(φ), -t_z * sin(φ), t_n)
end

function _binormal_local(seg::CatenarySegment, s)
    return cross(tangent_local(seg, s), _normal_local(seg, s))
end

function end_position_local(seg::CatenarySegment)
    return position_local(seg, arc_length(seg))
end

function _end_frame_local(seg::CatenarySegment)
    s = arc_length(seg)
    return (tangent_local(seg, s), _normal_local(seg, s), _binormal_local(seg, s))
end

# -----------------------------------------------------------------------
# HelixSegment
# -----------------------------------------------------------------------

"""
    HelixSegment(radius, pitch, turns, axis_angle)

A helix whose entry tangent is ẑ (the incoming sliding-frame tangent), ensuring
continuity with the prior segment.  `axis_angle` (rad) selects the transverse direction
n̂ = cos(axis_angle)·x̂ + sin(axis_angle)·ŷ the helix curves toward at its entry, as for a
[`BendSegment`](@ref).

The helix axis â = (h·ẑ + R·b̂) / ℓ', with b̂ = ẑ × n̂ the axis a bend toward n̂ turns
about, is tilted from the transverse plane by arctan(h/R) toward ẑ, where
h = pitch/(2π) and ℓ' = √(R²+h²).  This tilt is the geometric consequence of demanding
tangent(0) = ẑ: a zero-pitch helix is the circular arc of a `BendSegment` with the same
radius and `axis_angle`.

    κ(s) = R / (R² + h²)          (constant)
    τ_geom(s) = h / (R² + h²)     (constant)
    arc_length = turns · 2π · √(R² + h²)

Local-frame basis vectors:
    n̂  = [cos(axis_angle), sin(axis_angle), 0]     (curvature direction at s=0)
    b̂  = [cos(ψ), sin(ψ), 0], ψ = axis_angle + π/2 (ẑ × n̂)
    r̂₀ = [-sin(ψ), cos(ψ), 0] = -n̂               (outward radial at s=0)
    ê_φ = (R·ẑ - h·b̂) / ℓ'                        (tangential at s=0, ⊥ axis)
"""
struct HelixSegment{T,W<:TwistRate} <: AbstractPathSegment
    radius::T
    pitch::T
    turns::T
    axis_angle::T
    twist::W
    meta::_ReadOnlyVector{AbstractMeta}

    function HelixSegment(radius, pitch, turns,
                          axis_angle = 0.0, twist = nothing; meta = AbstractMeta[])
        _check_positive(:HelixSegment, :radius, radius, meta)
        _check_positive(:HelixSegment, :turns, turns, meta)
        _validate_twist_rate(twist)
        r, p, n, x = promote(radius, pitch, turns, axis_angle)
        new{typeof(r),typeof(twist)}(r, p, n, x, twist, _meta_read_only(meta))
    end
end

function Base.show(io::IO, seg::HelixSegment)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, string("R=", _bifrost_round(seg.radius), " m"))
    push!(parts, string("pitch=", _bifrost_round(seg.pitch), " m"))
    push!(parts, string("turns=", _bifrost_round(seg.turns)))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "Helix", parts)
end

"""
    _helix_h(seg::HelixSegment)

Return the helix axial advance per radian, `h = pitch / 2π`.
"""
function _helix_h(seg::HelixSegment)
    seg.pitch / (2π)          # axial advance per radian
end

function arc_length(seg::HelixSegment)
    h = _helix_h(seg)
    return seg.turns * 2π * sqrt(seg.radius^2 + h^2)
end

function curvature(seg::HelixSegment, _)
    R = seg.radius
    h = _helix_h(seg)
    return R / (R^2 + h^2)
end

function geometric_torsion(seg::HelixSegment, _)
    R = seg.radius
    h = _helix_h(seg)
    return h / (R^2 + h^2)
end

"""
    _helix_basis(seg::HelixSegment)

Return the helix geometric basis `(R, h, ℓ′, â, r̂₀, ê_φ)`: radius, axial
advance per radian, arc length per radian, axis unit vector, outward radial at
`s = 0`, and tangential direction at `s = 0`.
"""
function _helix_basis(seg::HelixSegment)
    R  = seg.radius
    h  = _helix_h(seg)
    φ_a = seg.axis_angle
    ℓ′  = sqrt(R^2 + h^2)
    z0 = zero(R); z1 = one(R)
    ẑ   = SVector(z0, z0, z1)
    # The coil axis lies along b̂ = ẑ × n̂, at azimuth ψ = axis_angle + π/2, where
    # n̂ = (cos(axis_angle), sin(axis_angle), 0) is the curvature direction at s = 0, as
    # for a bend. Built from ψ, so axis_angle = -π/2 gives exactly the axis-along-x̂ basis.
    ψ   = φ_a + π / 2
    b̂   = SVector(cos(ψ), sin(ψ), z0)
    â   = (h .* ẑ .+ R .* b̂) ./ ℓ′
    r̂₀  = SVector(-sin(ψ), cos(ψ), z0)   # ẑ × b̂ = -n̂, outward radial at s=0
    ê_φ = (R .* ẑ .- h .* b̂) ./ ℓ′  # â × r̂₀, tangential at s=0
    return R, h, ℓ′, â, r̂₀, ê_φ
end

function position_local(seg::HelixSegment, s)
    R, h, ℓ′, â, r̂₀, ê_φ = _helix_basis(seg)
    φ = s / ℓ′
    return h .* â .* φ .+ R .* (cos(φ) - 1) .* r̂₀ .+ R .* sin(φ) .* ê_φ
end

function tangent_local(seg::HelixSegment, s)
    R, h, ℓ′, â, r̂₀, ê_φ = _helix_basis(seg)
    φ = s / ℓ′
    return (h .* â .- R .* sin(φ) .* r̂₀ .+ R .* cos(φ) .* ê_φ) ./ ℓ′
end

function _normal_local(seg::HelixSegment, s)
    _, _, ℓ′, _, r̂₀, ê_φ = _helix_basis(seg)
    φ = s / ℓ′
    return -(cos(φ) .* r̂₀ .+ sin(φ) .* ê_φ)
end

function _binormal_local(seg::HelixSegment, s)
    R, h, ℓ′, â, r̂₀, ê_φ = _helix_basis(seg)
    φ = s / ℓ′
    # B = T × N; expanding in {â, r̂₀, ê_φ} orthonormal frame:
    # B = (R·â + h·sin φ·r̂₀ - h·cos φ·ê_φ) / ℓ′
    return (R .* â .+ h .* sin(φ) .* r̂₀ .- h .* cos(φ) .* ê_φ) ./ ℓ′
end

function end_position_local(seg::HelixSegment)
    return position_local(seg, arc_length(seg))
end

function _end_frame_local(seg::HelixSegment)
    s = arc_length(seg)
    return (tangent_local(seg, s), _normal_local(seg, s), _binormal_local(seg, s))
end

# -----------------------------------------------------------------------
# RotatorSegment  (a lumped polarization rotation of zero length)
# -----------------------------------------------------------------------

# The Jones matrix of an uncertain rotator's nominal realization. The samples are
# rotations and their mean is not one, so the nominal, the ensemble's reference grid,
# keeps the rotator's site and no matrix; each lane applies its own sample.
struct _JonesPerSample end

"""
    RotatorSegment <: AbstractPathSegment

A lossless polarization rotation applied at a point: a segment of zero length whose
Jones matrix `jones`, a [`JonesMatrix`](@ref) in SU(2), acts on the state arriving at it.
For an uncertain rotator, the entries of `jones` are `Particles` from one draw. Author one
with [`rotator!`](@ref).

The geometry is the identity: no length, curvature, torsion or twist, and the frame
leaves it as it arrived. The rotation is achromatic, so it adds no phase or group delay of
its own.
"""
struct RotatorSegment{J} <: AbstractPathSegment
    jones::J
    meta::_ReadOnlyVector{AbstractMeta}

    function RotatorSegment(jones::JonesMatrix{Float64}; meta = AbstractMeta[])
        JonesMatrix(jones, :is_unitary, :det_is_unity) === false &&
            throw(RotatorJonesError(_unitary_deviation2(jones), _det_deviation2(jones)))
        new{typeof(jones)}(jones, _meta_read_only(meta))
    end

    # An uncertain rotator holds its draw unchecked. Each sample is checked by the
    # constructor above when its lane is realized, so a failure names its sample.
    function RotatorSegment(jones::JonesMatrix; meta = AbstractMeta[])
        _mcm_is_particles(real(jones[1, 1])) || throw(ArgumentError(
            "rotator: the Jones matrix carries $(eltype(jones)) entries; a rotator takes " *
            "ComplexF64 entries, or Complex{Particles} entries from one draw."))
        new{typeof(jones)}(jones, _meta_read_only(meta))
    end

    RotatorSegment(jones::_JonesPerSample; meta = AbstractMeta[]) =
        new{_JonesPerSample}(jones, _meta_read_only(meta))
end

# The Jones matrix a rotator row applies. The nominal of an uncertain rotator has none, so
# reading it is an error, never a stand-in such as the identity or a mean.
_rotator_matrix(seg::RotatorSegment{<:JonesMatrix}) = seg.jones
_rotator_matrix(::RotatorSegment{_JonesPerSample}) = throw(ArgumentError(
    "rotator: the nominal realization of an uncertain rotator has no Jones matrix; each " *
    "sample applies its own."))

"""
    RotatorJonesError(unitary_deviation, det_deviation)

A rotator's Jones matrix is not in SU(2): it fails `JonesMatrix(m, :is_unitary)` or
`JonesMatrix(m, :det_is_unity)`, by the deviations carried here (`‖J†J − I‖`, worst
entry, and `|det J − 1|`). A rotator is lossless, so a diattenuating matrix is rejected,
and a global phase (`det J ≠ 1`) is removed by the caller, dividing `J` by `√det J`.
"""
struct RotatorJonesError <: Exception
    unitary_deviation::Float64
    det_deviation::Float64
end

Base.showerror(io::IO, e::RotatorJonesError) = print(io,
    "RotatorJonesError: a rotator's Jones matrix must be in SU(2); its unitarity ",
    "deviation is $(e.unitary_deviation) and |det J − 1| is $(e.det_deviation).")

function Base.show(io::IO, seg::RotatorSegment)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, _rotator_angle_token(seg.jones))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "Rotator", parts)
end

# The Stokes rotation angle, 2·acos|Re tr J / 2|, for display: the sign of ±J is
# invisible, so the angle is folded into [0, π].
function _rotator_angle_token(J::JonesMatrix{Float64})
    c = clamp(abs(_bifrost_round(real(J[1, 1] + J[2, 2]) / 2)), 0.0, 1.0)
    return string(_bifrost_round(2 * acosd(c)), "°")
end
# An uncertain rotator's samples turn by different angles, and the angle of their mean
# matrix is none of them; the nominal holds no matrix.
_rotator_angle_token(::JonesMatrix) = "uncertain"
_rotator_angle_token(::_JonesPerSample) = "per sample"

# The identity geometry of a point: zero length, the entry frame carried through.
arc_length(::RotatorSegment)            = 0.0
curvature(::RotatorSegment, _)          = 0.0
geometric_torsion(::RotatorSegment, _)  = 0.0
position_local(::RotatorSegment, s)     = SVector(zero(s), zero(s), zero(s))
tangent_local(::RotatorSegment, _)      = SVector(0.0, 0.0, 1.0)
_normal_local(::RotatorSegment, _)      = SVector(1.0, 0.0, 0.0)
_binormal_local(::RotatorSegment, _)    = SVector(0.0, 1.0, 0.0)
end_position_local(::RotatorSegment)    = SVector(0.0, 0.0, 0.0)
_end_frame_local(::RotatorSegment)      =
    (SVector(0.0, 0.0, 1.0), SVector(1.0, 0.0, 0.0), SVector(0.0, 1.0, 0.0))

"""
    JumpTo <: AbstractPathSegment

Connector to a global target, resolved at `build` time into an arc–straight–arc
connector: an arc of radius `min_bend_radius`, a straight, and a second arc of the same
radius.

The connector leaves the current position along the current tangent and arrives at the
global `point` along the global tangent `incoming_tangent`. With `incoming_tangent =
nothing`, it is one arc followed by a straight that arrives along itself. Both `point`
and `incoming_tangent` are in the global frame, so the target does not move when the
segments before the connector change shape; the connector's length changes instead.

Of the connectors whose arcs each turn at most half a turn, `build` takes the shortest,
the one reached by growing the radius from zero, so the connector varies continuously
with its start and its target. When no connector of radius `min_bend_radius` exists,
`build` throws a [`BuildSiteError`](@ref) whose `cause` is a
[`ConnectorInfeasibleError`](@ref). The curvature jumps where an arc meets the straight;
those joints are [`breakpoints_interior`](@ref) of the resolved connector. The segment
after the connector starts from the connector's entry frame parallel-transported along
it, so its `axis_angle` is measured from that transported direction.

`min_bend_radius`, in meters, must be finite and positive. `joint_angle`, in radians
within ``(0, π/2]``, is the nominal angle of an expansion joint: three arcs (+φ, −2φ, +φ)
of radius `min_bend_radius` in the middle of the straight, which add
``4R(φ - \\sin φ)`` to the connector's length. The joint is present only where the
connector holds a length. In a fiber where any segment carries `:T_K` or `:tension`
meta, every connector holds its unstrained arc length times its own strain factor, and
its joint angle is solved to give it that length; the factor is 1 for a connector
without such meta of its own. In a fiber with no such meta, a connector has no joint and
spans the gap at whatever length its target requires. `twist` is the connector's
mechanical-twist rate (see [`TwistRate`](@ref)).
"""
struct JumpTo <: AbstractPathSegment
    point::NTuple{3, Real}
    incoming_tangent::Union{Nothing, NTuple{3, Real}}
    min_bend_radius::Real
    joint_angle::Real
    twist::TwistRate
    meta::_ReadOnlyVector{AbstractMeta}

    """
        JumpTo(point; incoming_tangent = nothing, min_bend_radius = 0.25,
               joint_angle = π / 6, twist = nothing, meta = AbstractMeta[]) -> JumpTo

    Construct a connector to the global target `point`, resolved at `build` time. The
    type docstring above describes the arguments. Throws `ArgumentError` for a
    `min_bend_radius` that is `nothing`, not finite, or not positive, and for a
    `joint_angle` outside ``(0, π/2]``.
    """
    function JumpTo(point; incoming_tangent = nothing,
                    min_bend_radius = CONNECTOR_MIN_BEND_RADIUS_DEFAULT,
                    joint_angle = CONNECTOR_JOINT_ANGLE_DEFAULT, twist = nothing,
                    meta = AbstractMeta[])
        p = _author_coords(point)
        t = isnothing(incoming_tangent) ? nothing : _author_coords(incoming_tangent)
        r = _author_connector_radius(min_bend_radius, "jumpto!")
        φ = _author_connector_joint_angle(joint_angle, "jumpto!")
        _validate_twist_rate(twist)
        new(p, t, r, φ, twist, _meta_read_only(meta))
    end
end

# A connector's authored bend radius (m) and nominal joint angle (rad). A `Particles`
# value passes when every sample does, and stays uncertain for `scalarize`.
function _author_connector_radius(r, who)
    (r isa Real && isfinite(r) && r > 0) || throw(ArgumentError(
        "$who: min_bend_radius must be a finite positive length in meters; got " *
        repr(r)))
    return _author_normalized_real(r)
end

function _author_connector_joint_angle(φ, who)
    (φ isa Real && 0 < φ <= π / 2) || throw(ArgumentError(
        "$who: joint_angle must lie in (0, π/2] rad; got $(repr(φ))"))
    return _author_normalized_real(φ)
end

function Base.show(io::IO, seg::JumpTo)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, string("point=(", join(_bifrost_round.(seg.point), ", "), ") m"))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "JumpTo", parts)
end

# A terminal lab port is resolved after upstream material strain and placement.
struct _LabFrameConnectorSpec{R<:Real,A<:Real,W<:TwistRate} <: AbstractPathSegment
    point::Union{Nothing,NTuple{3,Float64}}
    min_bend_radius::R
    joint_angle::A
    twist::W
    meta::_ReadOnlyVector{AbstractMeta}
end

function _LabFrameConnectorSpec(min_bend_radius, twist = nothing; point = nothing,
                                joint_angle = CONNECTOR_JOINT_ANGLE_DEFAULT,
                                meta = AbstractMeta[])
    r = _author_connector_radius(min_bend_radius, "labframe!")
    φ = _author_connector_joint_angle(joint_angle, "labframe!")
    _validate_twist_rate(twist)
    target = if isnothing(point)
        nothing
    else
        length(point) == 3 || throw(ArgumentError("labframe!: point needs three coordinates"))
        all(x -> x isa Real && !_mcm_is_particles(x) && isfinite(x), point) ||
            throw(ArgumentError("labframe!: point must have finite scalar coordinates"))
        Tuple(Float64.(point))
    end
    return _LabFrameConnectorSpec{typeof(r),typeof(φ),typeof(twist)}(
        target, r, φ, twist, _meta_read_only(meta))
end

# Connector specifications have geometry only after placement resolves them.
_unresolved_connector_error(seg) =
    error("$(nameof(typeof(seg))): call build() to resolve connector geometry")

arc_length(seg::Union{JumpTo,_LabFrameConnectorSpec}) = _unresolved_connector_error(seg)
curvature(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)
geometric_torsion(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)
position_local(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)
tangent_local(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)
_normal_local(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)
_binormal_local(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)
end_position_local(seg::Union{JumpTo,_LabFrameConnectorSpec}) =
    _unresolved_connector_error(seg)
_end_frame_local(seg::Union{JumpTo,_LabFrameConnectorSpec}) =
    _unresolved_connector_error(seg)

# A zero-length lab connector preserves its table row without adding a rotator.
struct _EmptyLabConnector <: AbstractPathSegment end
arc_length(::_EmptyLabConnector) = 0.0
curvature(::_EmptyLabConnector, _) = 0.0
geometric_torsion(::_EmptyLabConnector, _) = 0.0
_segment_is_point(::_EmptyLabConnector) = true

# -----------------------------------------------------------------------
# Parallel transport and curvature vector (per-segment local interface)
# -----------------------------------------------------------------------

"""
    _rotate_about_unit_axis(v, axis, angle) -> AbstractVector

Rodrigues rotation of `v` about the unit vector `axis` by `angle` (rad).
Conditional-free closed form, so MCM `Particles` propagate through all three
arguments.
"""
function _rotate_about_unit_axis(v::AbstractVector, axis::AbstractVector, angle)
    c = cos(angle)
    si = sin(angle)
    axv = SVector(axis[2] * v[3] - axis[3] * v[2],
                  axis[3] * v[1] - axis[1] * v[3],
                  axis[1] * v[2] - axis[2] * v[1])
    ad = axis[1] * v[1] + axis[2] * v[2] + axis[3] * v[3]
    return c .* v .+ si .* axv .+ ((1 - c) * ad) .* axis
end

"""
    _curvature_vector_local(seg::AbstractPathSegment, s) -> AbstractVector{T}

Return the curvature vector `k⃗ = dT̂/ds` (1/m) at local arc length `s`, in the
segment's local frame. Unlike a unit Frenet normal it needs no `k⃗/|k⃗|`
normalization, so it is well-defined (zero) on straight regions and continuous
through inflections. See [`AbstractPathSegment`](@ref).
"""
_curvature_vector_local(seg::StraightSegment, _) =
    SVector(zero(seg.length), zero(seg.length), zero(seg.length))

_curvature_vector_local(seg::BendSegment, s) =
    curvature(seg, s) .* _normal_local(seg, s)

_curvature_vector_local(seg::CatenarySegment, s) =
    curvature(seg, s) .* _normal_local(seg, s)

_curvature_vector_local(seg::HelixSegment, s) =
    curvature(seg, s) .* _normal_local(seg, s)

_curvature_vector_local(seg::Union{JumpTo,_LabFrameConnectorSpec}, ::Real) =
    _unresolved_connector_error(seg)

_curvature_vector_local(::RotatorSegment, _) = SVector(0.0, 0.0, 0.0)

"""
    _segment_is_straight(seg::AbstractPathSegment) -> Bool

Whether `seg` has identically zero curvature over its whole domain, as a
property of its *type* rather than of a sampled value.

A curvature-driven term can skip the transported-frame work on such a segment.
The saving is the point: the test resolves at dispatch, so unlike a runtime
`iszero(κ)` it introduces no branch on a differentiable (or `Particles`-valued)
quantity, and it never fires at an isolated `κ = 0`, where curvature vanishes but the
bend axis may still be turning.
"""
_segment_is_straight(::AbstractPathSegment) = false
_segment_is_straight(::StraightSegment) = true
_segment_is_straight(::RotatorSegment) = true

"""
    _segment_is_point(seg::AbstractPathSegment) -> Bool

Whether `seg` is a point of the path by *type* — zero length and identity geometry —
so `build` carries the position and frames through it unchanged.
"""
_segment_is_point(::AbstractPathSegment) = false
_segment_is_point(::RotatorSegment) = true

"""
    _parallel_transport_local(seg::AbstractPathSegment, v, s) -> AbstractVector

Parallel-transport the transverse vector `v` from the segment's entry (`s = 0`)
to local arc length `s`, in local coordinates: the unique rotation history with
zero twist about the tangent (`⟨de/ds, T̂ × e⟩ = 0`). `v` must be perpendicular
to the entry tangent (local `ẑ`); the result is perpendicular to the tangent at
`s`. Closed forms per segment, conditional-free on uncertain values, so MCM
`Particles` propagate. See [`AbstractPathSegment`](@ref).
"""
_parallel_transport_local(::StraightSegment, v::AbstractVector, _) = v

# Planar segments: the tangent turns in a fixed plane, so parallel transport is
# the rotation about the (constant) plane normal by the tangent turning angle.
function _parallel_transport_local(seg::BendSegment, v::AbstractVector, s)
    φ = seg.axis_angle
    b̂ = SVector(-sin(φ), cos(φ), zero(φ))
    return _rotate_about_unit_axis(v, b̂, s / seg.radius)
end

function _parallel_transport_local(seg::CatenarySegment, v::AbstractVector, s)
    φ = seg.axis_angle
    b̂ = SVector(-sin(φ), cos(φ), zero(φ))
    h = seg.length / 2
    return _rotate_about_unit_axis(v, b̂, -(atan((s - h) / seg.a) + atan(h / seg.a)))
end

# Helix: the construction normal/binormal pair (N, B) rotates about the tangent
# at the geometric torsion rate τ relative to parallel transport, so transported
# components counter-rotate by τ·s on that pair (which is itself in closed form).
function _parallel_transport_local(seg::HelixSegment, v::AbstractVector, s)
    N0 = _normal_local(seg, zero(s))
    B0 = _binormal_local(seg, zero(s))
    Ns = _normal_local(seg, s)
    Bs = _binormal_local(seg, s)
    aN0 = v[1] * N0[1] + v[2] * N0[2] + v[3] * N0[3]
    aB0 = v[1] * B0[1] + v[2] * B0[2] + v[3] * B0[3]
    θ = geometric_torsion(seg, s) * s
    aN = aN0 * cos(θ) + aB0 * sin(θ)
    aB = -aN0 * sin(θ) + aB0 * cos(θ)
    return aN .* Ns .+ aB .* Bs
end

_parallel_transport_local(seg::Union{JumpTo,_LabFrameConnectorSpec},
                          ::AbstractVector, _) =
    _unresolved_connector_error(seg)

_parallel_transport_local(::RotatorSegment, v::AbstractVector, _) = v

# -----------------------------------------------------------------------
# Connectors: resolution of JumpTo and the lab connector
# -----------------------------------------------------------------------

# Arc–straight–arc connector geometry: closure solve, largest workable radius, expansion
# joint, and their typed errors.
include(joinpath(@__DIR__, "path-geometry-connector-solve.jl"))

# Concrete meta vocabulary lives in path-geometry-meta.jl. It is part of the
# geometry layer (Nickname, MetaAdd, MetaMul).
include(joinpath(@__DIR__, "path-geometry-meta.jl"))

# The joint keywords of `_build_arc_connector` for a `connector_lengths` entry of `build`:
# `nothing` for no joint, `:nominal` for a joint at the connector's `joint_angle`, and a
# length S (m) for a joint solved so that the connector is S long.
_connector_joint_kwargs(::Nothing, _) = (joint_angle = nothing, length = nothing)
_connector_joint_kwargs(entry::Symbol, seg) = entry === :nominal ?
    (joint_angle = seg.joint_angle, length = nothing) :
    throw(ArgumentError("connector_lengths: entry :$entry is not :nominal"))
_connector_joint_kwargs(S::Real, seg) = (joint_angle = seg.joint_angle, length = S)
_connector_joint_kwargs(entry::AbstractString, seg) =
    _connector_joint_kwargs(Symbol(entry), seg)

"""
    _resolve_at_placement(seg::JumpTo, pos, frame_mat, connector_length = nothing)
        -> _ArcConnector

Resolve a `JumpTo` at the position `pos` and construction frame `frame_mat` (columns
`[N, B, T]`) where it is placed: the global target and arrival tangent are expressed in
that local frame and handed to `_build_arc_connector`. `connector_length` is the entry
of `build`'s `connector_lengths` for this segment. Throws
[`ConnectorInfeasibleError`](@ref) when no connector of radius `min_bend_radius` exists,
and [`ConnectorJointError`](@ref) when the joint cannot give the requested length.
"""
function _resolve_at_placement(seg::JumpTo, pos::AbstractVector, frame_mat::AbstractMatrix,
                               connector_length = nothing)
    p1_local = frame_mat' * (collect(seg.point) .- pos)
    t_hat_out = isnothing(seg.incoming_tangent) ? nothing :
        _safe_normalize(frame_mat' * _safe_normalize(collect(seg.incoming_tangent)))
    return _build_arc_connector(p1_local, t_hat_out;
                                min_bend_radius = seg.min_bend_radius,
                                _connector_joint_kwargs(connector_length, seg)...,
                                twist = seg.twist, meta = seg.meta)
end

function _resolve_at_placement(seg::_LabFrameConnectorSpec, pos::AbstractVector,
                               frame_mat::AbstractMatrix, connector_length = nothing)
    isnothing(seg.point) && throw(ArgumentError(
        "labframe!: resolve the automatic endpoint from the nominal Fiber before build"))
    endpoint = collect(seg.point)
    direction = collect(LAB_TANGENT_DEFAULT)
    p1 = frame_mat' * (endpoint - pos)
    t_out = frame_mat' * direction
    t_in = [0.0, 0.0, 1.0]
    chord = norm(p1)
    if chord <= 1e-12 && norm(t_out - t_in) <= 1e-12
        # A zero-length connector has no joint, so it holds only a zero length.
        connector_length isa Real && connector_length != 0 && throw(ConnectorJointError(
            :joint_out_of_travel, connector_length, 0.0, 0.0, seg.min_bend_radius))
        return _EmptyLabConnector()
    end
    return _build_arc_connector(p1, t_out; min_bend_radius = seg.min_bend_radius,
                                _connector_joint_kwargs(connector_length, seg)...,
                                twist = seg.twist, meta = seg.meta)
end

"""
    _resolve_at_placement(seg, pos, frame_mat, connector_length = nothing)
        -> AbstractPathSegment

Resolve `seg` at the position `pos` and construction frame `frame_mat` where `build`
places it. A segment resolved as authored passes through unchanged. Throws
`ArgumentError` for a `connector_length` other than `nothing`, which only a connector
takes.
"""
function _resolve_at_placement(seg::AbstractPathSegment, ::AbstractVector,
                               ::AbstractMatrix, connector_length = nothing)
    connector_length === nothing || throw(ArgumentError(
        "$(nameof(typeof(seg))) is not a connector, so it takes no connector length; " *
        "got $(repr(connector_length))"))
    return seg
end

# -----------------------------------------------------------------------
# PlacedSegment  (one placed segment of a Path)
# -----------------------------------------------------------------------

"""
    PlacedSegment

A segment together with its placement in the global frame: one row of a
[`Path`](@ref), whose `u0` column holds the segment's entry arc length.

Records the segment, its global start `origin`, the 3×3 `placement_frame` whose
columns are `[N, B, T]` and which transforms local vectors to global as
`v_g = placement_frame * v_l`, `bishop_e1` — the global transported (Bishop) `e1`
at the segment's entry, advanced segment-to-segment by `_parallel_transport_local`
in the `build` placement loop — and `bishop_e1_local`, that entry `e1` in the
construction frame (`placement_frame' * bishop_e1`), which every transported-frame
query starts from. Static arrays, so a query allocates nothing.

`placement_frame` is the chained geometric **construction** frame, distinct from
the transported frame carried by `bishop_e1`: the two coincide at the path start, and
each bend adds its `axis_angle` between them, each helix its `axis_angle` plus its
torsion angle ``∫τ ds``, and each catenary its `axis_angle` plus π. It is *not* the
public [`bishop_frame`](@ref)`(path, s)` API. The
construction frame is kept because the path-authoring DSL depends on it:

  - `axis_angle` is interpreted relative to the incoming local `N`/`B`
    construction axes;
  - `bend!`, `helix!` and `catenary!` placement rely on those axes;
  - connector boundary data are expressed in that local construction frame;
  - keeping this machinery means positions and tangents remain bit-identical to
    the old build logic.
"""
struct PlacedSegment{S<:AbstractPathSegment}
    segment::S
    origin::SVector{3,Float64}            # global start position
    placement_frame::SMatrix{3,3,Float64,9} # construction frame, columns [N, B, T];
                                          # local → global: v_g = placement_frame * v_l
    bishop_e1::SVector{3,Float64}         # global transported e1 at the segment entry
    bishop_e1_local::SVector{3,Float64}   # the same e1 in the construction frame
end

# -----------------------------------------------------------------------
# PathBuilder (mutable authoring target and authored spec)
# -----------------------------------------------------------------------

"""
    PathBuilder(; point = (0.0, 0.0, 0.0),
                  outgoing_tangent = (0.0, 0.0, 1.0)) -> PathBuilder

Create an empty path that starts at the global `point` heading along the global
`outgoing_tangent`. Append segments with [`straight!`](@ref), [`bend!`](@ref),
[`helix!`](@ref), [`catenary!`](@ref) and the [`jumpto!`](@ref) connector, and open
material-spin runs with [`spin!`](@ref); the path ends at the exit of its last segment.

Meta annotates individual segments, through the `meta` keyword of the function that
appends each one. A path as a whole takes no meta, so `PathBuilder` throws an
`ArgumentError` when given `meta`.

A `PathBuilder` is both the authoring target and the authored spec: [`build`](@ref)
places it into a [`Path`](@ref), `Fiber(pb; cross_section, T_ref_K)` binds it to a cross
section, and `FiberModel(pb; cross_section, T_ref_K)` copies it into a model. Authored
values may be MCM `Particles` in a model; `build` itself is scalar-only.

# Example

    pb = PathBuilder()
    straight!(pb; length = 0.5)
    spin!(pb; rate = 2π)
    bend!(pb; radius = 0.05, angle = π / 2)
    path = build(pb)
"""
mutable struct PathBuilder
    start_point::NTuple{3, Real}
    start_outgoing_tangent::NTuple{3, Real}
    segments::Vector{AbstractPathSegment}
    # The spin run of each segment: an index into `spin_rates`, 1:1 with `segments`.
    spin_run::Vector{Int}
    # One rate per spin run, in authoring order. `spin_rates[1] = nothing` is the
    # implicit run of the segments authored before the first `spin!`; it stays empty
    # when `spin!` comes first.
    spin_rates::Vector{Union{Nothing, Real, _SinusoidalSpinRate}}

    # Positional form for reconstruction (model projection, the fiber layer's strain
    # pass); authoring goes through the keyword constructor.
    function PathBuilder(start_point, start_outgoing_tangent, segments, spin_run,
                         spin_rates)
        length(spin_run) == length(segments) || throw(ArgumentError(
            "PathBuilder: $(length(spin_run)) spin-run entries for " *
            "$(length(segments)) segments"))
        (!isempty(spin_rates) && issorted(spin_run) &&
         all(r -> 1 <= r <= length(spin_rates), spin_run)) || throw(ArgumentError(
            "PathBuilder: spin runs $(spin_run) do not index the $(length(spin_rates)) " *
            "spin rates in order"))
        return new(start_point, start_outgoing_tangent, segments, spin_run, spin_rates)
    end
end

function PathBuilder(; point = (0.0, 0.0, 0.0), outgoing_tangent = (0.0, 0.0, 1.0),
                     meta = nothing)
    meta === nothing || _reject_path_meta(:PathBuilder, meta)
    return PathBuilder(_author_coords(point), _author_coords(outgoing_tangent),
                       AbstractPathSegment[], Int[],
                       Union{Nothing, Real, _SinusoidalSpinRate}[nothing])
end

# No layer reads meta given to a path as a whole, so it is rejected instead of being stored
# unread. The builders keep the keyword only so that this error can name each entry.
function _reject_path_meta(builder::Symbol, meta)
    given = meta isa AbstractVector ? string("[", join(map(repr, meta), ", "), "]") :
                                      repr(meta)
    throw(ArgumentError(
        "$builder: a path takes no meta of its own; got $given. Put each annotation on " *
        "the segments it applies to, through the meta keyword of straight!, bend!, " *
        "helix!, catenary!, jumpto! or rotator!."))
end

# The segment authoring functions type `meta` loosely so that any vector of metas is
# accepted, such as a Python list arriving as a `PyList`. Return it as a
# `Vector{AbstractMeta}`, throwing an error that names the function and the offending entry.
function _check_meta(builder::Symbol, meta::AbstractVector)
    for i in eachindex(meta)
        meta[i] isa AbstractMeta || throw(ArgumentError(
            "$builder: meta[$i] is a $(typeof(meta[i])), not an AbstractMeta"))
    end
    return Vector{AbstractMeta}(meta)
end

# Whether the last `spin!` opened a run that no segment has joined yet.
_spin_run_open_empty(pb::PathBuilder) = lastindex(pb.spin_rates) > 1 &&
    (isempty(pb.spin_run) || pb.spin_run[end] != lastindex(pb.spin_rates))

"""
    spin!(pb::PathBuilder; rate) -> pb

Open a material-spin run covering every segment appended after this call, until the
next `spin!`. `rate` (rad/m) is `nothing` (no spin), a constant `Real`, or the named
sinusoid `(; offset, amplitude, wavenumber, phase)` for
`offset + amplitude·sin(wavenumber·m + phase)` of run-local material arc length `m` (m),
with `m = 0` at the run start. Inside a `FiberModel`, each number may be an MCM
`Particles`. Segments authored before the first `spin!` form a run without spin.

The spin phase is continuous across runs: each run starts at the phase the previous run
ended with. The rate is written in material (unstrained) coordinate, so `:T_K` or
`:tension` strain conserves the turns over each segment (see [`spin_rate`](@ref)).

Throws an `ArgumentError` for a callable rate, for a `Symbol` rate — a run continues
until the next `spin!`, so there is nothing to inherit — and when the previous `spin!`
has no segment after it.
"""
function spin!(pb::PathBuilder; rate)
    rate isa Symbol && throw(ArgumentError(
        "spin!: rate must be nothing, a real rate, or a sinusoid (offset, amplitude, " *
        "wavenumber, phase); got :$(rate). A spin run continues until the next spin!, " *
        "so there is no rate to inherit."))
    spin = _author_spin(rate, "spin!: rate")
    _spin_run_open_empty(pb) && throw(ArgumentError(
        "spin!: the previous spin! opened a run that holds no segment yet; append a " *
        "segment before opening another run"))
    push!(pb.spin_rates, spin)
    return pb
end

# The authored spin rate of a run: `nothing`, a constant, or the named sinusoid. Spin is
# never a callable. `argument` names the authoring argument in the error.
function _author_spin(spin, argument::String)
    spin === nothing && return nothing
    spin isa Function && throw(ArgumentError(
        "$argument must be nothing, a real rate, or a sinusoid (offset, amplitude, " *
        "wavenumber, phase); got the callable $(typeof(spin)). Spin is not a function " *
        "of arc length: author a constant rate or the named sinusoid."))
    spin isa Real && return _author_normalized_real(spin)
    if spin isa NamedTuple && keys(spin) == (:offset, :amplitude, :wavenumber, :phase)
        all(x -> x isa Real, values(spin)) || throw(ArgumentError(
            "$argument: sinusoid parameters must be real numbers or Particles"))
        return _SinusoidalSpinRate(map(_author_normalized_real, values(spin))...)
    end
    throw(ArgumentError(
        "$argument must be nothing, a real rate, or a sinusoid (offset, amplitude, " *
        "wavenumber, phase); got $(typeof(spin))"))
end

# Consecutive equal entries of `run_ids`, as `(id, first, last)` index groups.
function _spin_run_groups(run_ids::AbstractVector{Int})
    groups = Tuple{Int, Int, Int}[]
    for k in eachindex(run_ids)
        if isempty(groups) || run_ids[k] != groups[end][1]
            push!(groups, (run_ids[k], k, k))
        else
            groups[end] = (groups[end][1], groups[end][2], k)
        end
    end
    return groups
end

# One display entry per spin run, `"<rate> (segments a:b)"`, bounded like
# `_bifrost_list_compact`.
_spin_run_entry(rate, a, b) =
    string(_format_spin_rate(rate), a == b ? " (segment $a)" : " (segments $a:$b)")
function _spin_runs_summary(entries::Vector{String}; limit::Int = 8)
    isempty(entries) && return "none"
    shown = join(first(entries, limit), ", ")
    length(entries) > limit && (shown *= " … (+$(length(entries) - limit) more)")
    return shown
end

function Base.show(io::IO, pb::PathBuilder)
    _bifrost_show_compact(io, "PathBuilder",
        (_bifrost_plural(length(pb.segments), "segment"),
         _bifrost_plural(length(_spin_run_groups(pb.spin_run)), "spin run")))
end

function Base.show(io::IO, ::MIME"text/plain", pb::PathBuilder)
    registry = _BifrostMetaRegistry()
    ioc = IOContext(io, :bifrost_meta_registry => registry)
    runs = [_spin_run_entry(pb.spin_rates[id], a, b)
            for (id, a, b) in _spin_run_groups(pb.spin_run)]
    _spin_run_open_empty(pb) &&
        push!(runs, string(_format_spin_rate(pb.spin_rates[end]), " (open)"))
    rows = Any[
        ("start_point", pb.start_point),
        ("start_outgoing_tangent", pb.start_outgoing_tangent),
        ("segments", _bifrost_list_compact(ioc, pb.segments)),
        ("spin_runs", _spin_runs_summary(runs)),
    ]
    _bifrost_show_full(io, "PathBuilder", rows)
    _bifrost_show_meta_registry(io, registry)
end

# -----------------------------------------------------------------------
# Segment verbs (append to a PathBuilder)
# -----------------------------------------------------------------------

_format_spin_rate(::Nothing) = "none"
_format_spin_rate(rate::Real) = string(_bifrost_round(rate), " rad/m")
_format_spin_rate(rate::_SinusoidalSpinRate) =
    string(_bifrost_round(rate.offset), " + ", _bifrost_round(rate.amplitude), "·sin(",
           _bifrost_round(rate.wavenumber), "·m + ", _bifrost_round(rate.phase), ") rad/m")

"""
    _author_normalized_real(x) -> Real

Normalize one authored value: a deterministic input coerces to `Float64`, a
`Particles` input is kept as authored. This runs at the authoring boundary, not
the geometry-build boundary — `Particles <: Real`, so retaining it preserves the
uncertain model until `scalarize(model, i)` selects one aligned realization.
"""
_author_normalized_real(x::Real) = _mcm_is_particles(x) ? x : Float64(x)

"""
    _author_coords(t) -> NTuple{3, Real}

Normalize an authored 3-tuple (point or tangent) via [`_author_normalized_real`](@ref).
"""
_author_coords(t) = (_author_normalized_real(t[1]), _author_normalized_real(t[2]),
                     _author_normalized_real(t[3]))

# Append the segment `make()` builds to `pb`, stamped with the current spin run.
function _append_segment!(make, pb::PathBuilder)
    push!(pb.segments, make())
    push!(pb.spin_run, lastindex(pb.spin_rates))
    return pb
end

"""
    straight!(pb::PathBuilder; length, twist=nothing, meta=AbstractMeta[]) -> pb

Append a [`StraightSegment`](@ref) of positive `length`, in meters, to `pb`.

See also [`bend!`](@ref), [`helix!`](@ref), [`catenary!`](@ref), [`jumpto!`](@ref).
"""
function straight!(pb::PathBuilder; length, twist = nothing,
                   meta::AbstractVector = AbstractMeta[])
    meta = _check_meta(:straight!, meta)
    return _append_segment!(() -> StraightSegment(length, twist; meta), pb)
end

"""
    bend!(pb::PathBuilder; radius, angle, axis_angle=0.0, twist=nothing,
          meta=AbstractMeta[]) -> pb

Append a [`BendSegment`](@ref) (circular arc) to `pb`, of `radius` (m), sweeping `angle`
(rad) toward `axis_angle` (rad) in the transverse frame. `angle` must be positive, so a
bend the other way takes `axis_angle + π`; an `angle` of zero or less throws a
[`SegmentDomainError`](@ref).

See also [`straight!`](@ref), [`helix!`](@ref), [`catenary!`](@ref), [`jumpto!`](@ref).
"""
function bend!(pb::PathBuilder; radius::Real, angle::Real, axis_angle::Real = 0.0,
               twist = nothing, meta::AbstractVector = AbstractMeta[])
    meta = _check_meta(:bend!, meta)
    return _append_segment!(() -> BendSegment(radius, angle, axis_angle, twist; meta),
                            pb)
end

"""
    helix!(pb::PathBuilder; radius, pitch, turns, axis_angle=0.0, twist=nothing,
           meta=AbstractMeta[]) -> pb

Append a [`HelixSegment`](@ref) to `pb`. `axis_angle` selects the transverse direction
the helix curves toward at its entry, as for [`bend!`](@ref): with `pitch = 0` the two
trace the same arc.

See also [`straight!`](@ref), [`bend!`](@ref), [`catenary!`](@ref), [`jumpto!`](@ref).
"""
function helix!(pb::PathBuilder; radius::Real, pitch::Real, turns::Real,
                axis_angle::Real = 0.0, twist = nothing,
                meta::AbstractVector = AbstractMeta[])
    meta = _check_meta(:helix!, meta)
    return _append_segment!(
        () -> HelixSegment(radius, pitch, turns, axis_angle, twist; meta), pb)
end

"""
    catenary!(pb::PathBuilder; a, length, axis_angle=0.0, twist=nothing,
              meta=AbstractMeta[]) -> pb

Append a [`CatenarySegment`](@ref) to `pb`. `a` is the catenary parameter
and `axis_angle` orients the curve in the transverse frame.

See also [`straight!`](@ref), [`bend!`](@ref), [`helix!`](@ref), [`jumpto!`](@ref).
"""
function catenary!(pb::PathBuilder; a::Real, length::Real, axis_angle::Real = 0.0,
                   twist = nothing, meta::AbstractVector = AbstractMeta[])
    meta = _check_meta(:catenary!, meta)
    return _append_segment!(() -> CatenarySegment(a, length, axis_angle, twist; meta),
                            pb)
end

"""
    rotator!(pb::PathBuilder, J; meta=AbstractMeta[]) -> pb

Append a [`RotatorSegment`](@ref) to `pb`: a lossless polarization rotation applied, at
the current point, to the state arriving there, ahead of whatever follows. It adds no
length and leaves the path's position and frame unchanged.

`J` is the rotation in any polarization-operator representation: a
[`JonesMatrix`](@ref) — [`Canonical.rotator`](@ref Bifrost.PolarizationMath.Canonical.rotator),
[`Canonical.rotator_random`](@ref Bifrost.PolarizationMath.Canonical.rotator_random),
[`Canonical.hwp`](@ref Bifrost.PolarizationMath.Canonical.hwp) — or a pure-retarder
[`MuellerMatrix`](@ref), such as `axis_angle_to_mueller(axis, angle)`. It is stored as
its SU(2) Jones matrix. A Jones matrix must already be in SU(2) (unitary, `det J = 1`);
otherwise [`RotatorJonesError`](@ref) is thrown. A Mueller matrix carries no global phase,
so its SU(2) representative is taken.

An uncertain rotation is a `JonesMatrix` whose entries are `Particles` from one draw, such
as `Canonical.rotator(α)` with an uncertain `α`. Sample `i` of the realized fiber applies
sample `i` of `J`. Each sample must be in SU(2); the check runs as the fiber's samples are
realized, and a failing sample ends the solve with a
[`ParticleSolveError`](@ref Bifrost.PathIntegral.ParticleSolveError) that names it, whose
cause is the `RotatorJonesError`. A `MuellerMatrix` with `Particles` entries throws an
`ArgumentError`. See [Uncertain polarization rotators](@ref uncertain-rotators) for an
example.

!!! warning "Frame"
    `J` acts in the transported (Bishop) frame at the rotator: its `x` and `y` are
    [`bishop_e1`](@ref) and [`bishop_e2`](@ref) there, the frame the fiber's Jones matrix
    is expressed in. It does not turn with the material spin or twist of the glass.

A rotator is achromatic: it carries no phase or group delay of its own, while it rotates
the differential group delay accumulated upstream. Consecutive rotators apply in author
order. A rotator before the first segment acts on the launched state, and one after the
last acts on the output.

See also [`straight!`](@ref), [`bend!`](@ref), [`helix!`](@ref), [`catenary!`](@ref).
"""
function rotator!(pb::PathBuilder, J::PolOperator;
                  meta::AbstractVector = AbstractMeta[])
    meta = _check_meta(:rotator!, meta)
    return _append_segment!(() -> RotatorSegment(_rotator_jones(J); meta), pb)
end

# The SU(2) Jones matrix of a rotation given in either operator representation. An
# uncertain Mueller matrix is refused: its SU(2) representative takes an
# eigendecomposition, which does not lift through Particles.
_rotator_jones(J::JonesMatrix) = J
function _rotator_jones(M::MuellerMatrix)
    _mcm_is_particles(M[1, 1]) && throw(ArgumentError(
        "rotator: give an uncertain rotation as a JonesMatrix, such as " *
        "Canonical.rotator(α) with an uncertain α; a MuellerMatrix with Particles " *
        "entries has no SU(2) representative here."))
    return _jones_special_unitary(M)
end

"""
    jumpto!(pb::PathBuilder; point, incoming_tangent = nothing,
            min_bend_radius = 0.25, joint_angle = π / 6, twist = nothing,
            meta = AbstractMeta[]) -> pb

Append a [`JumpTo`](@ref) connector from the current position and tangent to the global
target `point`, resolved at `build` time into an arc of radius `min_bend_radius` (m), a
straight, and a second arc of the same radius. `incoming_tangent` is the global tangent
at `point`; with `nothing`, the connector is one arc and a straight that arrives along
itself. `joint_angle` (rad, in ``(0, π/2]``) is the nominal angle of the expansion joint
the connector carries in a fiber where any segment carries `:T_K` or `:tension` meta,
even a shift of zero. The joint adds ``4R(φ - \\sin φ)`` to the connector, with ``R`` the
`min_bend_radius` and ``φ`` the `joint_angle`: 0.0236 m at the defaults. See
[`JumpTo`](@ref). Segments may follow a connector, and a path may hold any number of
them. Meta the geometry layer does not recognize is carried onto the resolved connector
for a consuming layer.

Throws `ArgumentError` for a `min_bend_radius` that is `nothing`, not finite, or not
positive, and for a `joint_angle` outside ``(0, π/2]``.

See also the segment builders [`straight!`](@ref), [`bend!`](@ref), [`helix!`](@ref),
[`catenary!`](@ref).
"""
function jumpto!(pb::PathBuilder; point, incoming_tangent = nothing,
                 min_bend_radius = CONNECTOR_MIN_BEND_RADIUS_DEFAULT,
                 joint_angle = CONNECTOR_JOINT_ANGLE_DEFAULT, twist = nothing,
                 meta::AbstractVector = AbstractMeta[])
    meta = _check_meta(:jumpto!, meta)
    return _append_segment!(pb) do
        JumpTo(point; incoming_tangent, min_bend_radius, joint_angle, twist, meta)
    end
end

"""
    PathModel()

Author a physical path starting at the lab origin with tangent `+x`. Add
segments using the same authoring functions as `PathBuilder`. Bind the model to
a cross section and reference temperature with `FiberModel`; geometry is not
realized during authoring.

Meta annotates individual segments, as for a `PathBuilder`. A path as a whole takes no
meta, so `PathModel` throws an `ArgumentError` when given `meta`.
"""
struct PathModel
    _builder::PathBuilder
end

function PathModel(; meta = nothing)
    meta === nothing || _reject_path_meta(:PathModel, meta)
    return PathModel(PathBuilder(; point = START_DEFAULT,
                                 outgoing_tangent = START_TANGENT_DEFAULT))
end

for author in (:straight!, :bend!, :helix!, :catenary!, :jumpto!)
    @eval function $author(path::PathModel; kwargs...)
        $author(path._builder; kwargs...)
        return path
    end
end

"""
    labframe!(path::PathModel; point = nothing, min_bend_radius = 0.25,
              joint_angle = π / 6, twist = nothing)

Append a physical connector that arrives at the lab point with tangent `+x`. Set `point`
to a global `(x, y, z)` coordinate, or omit it to place the end point at the offset
`(10.0, 2.0, 0.0)` (m, along the global axes) from the nominal fiber's pre-connector
endpoint. The same target is used for every uncertain realization. The connector is
resolved after the preceding segments have been strained and placed, into an arc of
radius `min_bend_radius` (m), a straight, and a second arc of the same radius, as
[`JumpTo`](@ref) describes; `joint_angle` (rad, in ``(0, π/2]``) is the nominal angle of
its expansion joint. The connector takes no meta, so its strain factor
is 1: in a fiber where any segment carries `:T_K` or `:tension` meta, it has a joint and
keeps its arc length in the unstrained fiber, and strain before it changes its joint
angle, not its length. A connector already at the lab point with tangent `+x` has zero
length and no joint, so strain that moves the fiber's end off the lab point throws a
`BuildSiteError`.

Throws `ArgumentError` for a `min_bend_radius` that is `nothing`, not finite, or not
positive, and for a `joint_angle` outside ``(0, π/2]``.
"""
function labframe!(path::PathModel;
                   point = nothing,
                   min_bend_radius = CONNECTOR_MIN_BEND_RADIUS_DEFAULT,
                   joint_angle = CONNECTOR_JOINT_ANGLE_DEFAULT,
                   twist = nothing)
    _append_segment!(() -> _LabFrameConnectorSpec(min_bend_radius, twist; point,
                                                  joint_angle),
                     path._builder)
    return path
end

function rotator!(path::PathModel, J::PolOperator; kwargs...)
    rotator!(path._builder, J; kwargs...)
    return path
end

# -----------------------------------------------------------------------
# Path (flat built form)
# -----------------------------------------------------------------------

"""
    Path

Built form of a [`PathBuilder`](@ref): its placed segments and the per-segment table that
the geometry queries, the generators, the ensemble and [`breakpoints`](@ref) all read.
Returned by [`build(::PathBuilder)`](@ref).

The columns are parallel arrays with one row per authored segment, in build order,
zero-length segments included: row `c` is authored segment `c`, and that index addresses
the same authored segment in every lane scalarized from one model (see
`fiber/fiber-ensemble.jl`). The columns are read-only, so writing to one throws.

- `seg` — the `PlacedSegment`, connectors resolved.
- `u0`, `L0` — the segment's entry arc length and its (strained) arc length,
  `L0[c] == arc_length(seg[c].segment)`. The finite rows tile `[0, s_end]` gap-free; a
  zero-length row is never routed to.
- `twist_entry` — accumulated mechanical-twist phase at the segment entry.
- `spin_run` — the row's spin run, numbered `1, 2, …` along the path; consecutive rows
  share a run.
- `spin_rate` — the run's authored rate: `nothing`, a `Float64`, or the named sinusoid
  of run-local material arc length with Float64 parameters.
- `spin_phi0` — accumulated spin phase at the run start.
- `spin_material0`, `spin_dmds` — the material (unstrained) coordinate at the row entry,
  measured from the run start, and the slope `dm/ds = 1/F` for the row's glass strain
  factor `F` (`1.0` unstrained). The spin phase at local arc length `sl` is
  `spin_phi0 + ∫₀ᵐ rate` with `m = spin_material0 + spin_dmds·sl`.
"""
struct Path
    seg::_ReadOnlyVector{PlacedSegment}
    u0::_ReadOnlyVector{Float64}
    L0::_ReadOnlyVector{Float64}
    twist_entry::_ReadOnlyVector{Float64}
    spin_run::_ReadOnlyVector{Int}
    spin_rate::_ReadOnlyVector{Union{Nothing, Float64, _ScalarSinusoid}}
    spin_phi0::_ReadOnlyVector{Float64}
    spin_material0::_ReadOnlyVector{Float64}
    spin_dmds::_ReadOnlyVector{Float64}
end

function Base.show(io::IO, p::Path)
    _bifrost_show_compact(io, "Path",
        (_bifrost_plural(length(p.seg), "segment"),
         _bifrost_plural(p.spin_run[end], "spin run"),
         string("L=", _bifrost_round(path_length(p)), " m")))
end

function Base.show(io::IO, ::MIME"text/plain", p::Path)
    registry = _BifrostMetaRegistry()
    ioc = IOContext(io, :bifrost_meta_registry => registry)
    runs = [_spin_run_entry(p.spin_rate[a], a, b)
            for (_, a, b) in _spin_run_groups(p.spin_run)]
    rows = (
        ("segments", _bifrost_list_compact(ioc, [ps.segment for ps in p.seg])),
        ("spin_runs", _spin_runs_summary(runs)),
        ("arc_length_m", _bifrost_round(path_length(p))),
    )
    _bifrost_show_full(io, "Path", rows)
    _bifrost_show_meta_registry(io, registry)
end

# -----------------------------------------------------------------------
# build()
# -----------------------------------------------------------------------

"""
    _safe_normalize(v) -> AbstractVector

Return `v` scaled to unit length. Assumes `v` is non-zero.
"""
_safe_normalize(v::AbstractVector) = v ./ sqrt(sum(abs2, v))

"""
    _initial_frame_from_tangent(T_tuple) -> (T, N, B)

Derive an orthonormal start frame from a tangent direction.

Picks `N` orthogonal to `T` via Gram-Schmidt against the world axis least
aligned with `T` (guaranteeing a non-degenerate cross product), then
`B = T × N`. Throws if the tangent is zero.
"""
function _initial_frame_from_tangent(T_tuple::NTuple{3, Real})
    T = collect(Float64, T_tuple)
    Tn = sqrt(T[1]^2 + T[2]^2 + T[3]^2)
    Tn > 0.0 || throw(ArgumentError("start_outgoing_tangent must be non-zero"))
    T = T ./ Tn
    # Pick the world axis least aligned with T to guarantee a non-degenerate cross.
    aT = (abs(T[1]), abs(T[2]), abs(T[3]))
    ref = if aT[1] <= aT[2] && aT[1] <= aT[3]
        [1.0, 0.0, 0.0]
    elseif aT[2] <= aT[3]
        [0.0, 1.0, 0.0]
    else
        [0.0, 0.0, 1.0]
    end
    Nraw = ref - dot(ref, T) .* T
    N = _safe_normalize(Nraw)
    B = cross(T, N)
    return (T, N, B)
end

"""
    _assert_scalar_spec(pb::PathBuilder)

Throw unless every value in the authored path — segment fields, meta payloads,
start state, spin and twist rates — is deterministic. Geometry construction
is scalar-only: an ensemble (`Particles`) value must be resolved to one scalar
realization before any placement, frame, or connector math runs. Uncertain
models are realized with `solve(model; uncertainty = draw)`. Select a physical
realization with `scalarize(fiber, i)`.
"""
function _assert_scalar_spec(pb::PathBuilder)
    sites = _mcm_particle_sites(pb, "PathBuilder")
    isempty(sites) && return nothing
    listed = join(first.(sites), ", ")
    throw(ArgumentError(
        "build: geometry construction is scalar-only, but the spec carries MCM " *
        "Particles at: $listed. Bind the geometry into a FiberModel and use " *
        "solve(model; uncertainty = draw) to realize its samples."))
end

# `build`'s `connector_lengths`: one entry per segment, each `nothing`, `:nominal` or a
# finite nonnegative scalar length (m), and anything but `nothing` only on a connector.
function _check_connector_lengths(segments, connector_lengths)
    connector_lengths === nothing && return nothing
    length(connector_lengths) == length(segments) || throw(ArgumentError(
        "build: got $(length(connector_lengths)) connector_lengths for " *
        "$(length(segments)) segments"))
    for k in eachindex(segments, connector_lengths)
        entry = connector_lengths[k]
        entry isa AbstractString && (entry = Symbol(entry))
        entry === nothing && continue
        segments[k] isa Union{JumpTo,_LabFrameConnectorSpec} || throw(ArgumentError(
            "build: connector_lengths[$k] = $(repr(entry)) is set on " *
            "$(segment_label(segments[k], k)), which is not a connector"))
        (entry === :nominal || (entry isa Real && !_mcm_is_particles(entry) &&
                                isfinite(entry) && entry >= 0)) ||
            throw(ArgumentError(
                "build: connector_lengths[$k] = $(repr(entry)) is not nothing, " *
                ":nominal, or a finite nonnegative scalar length in meters"))
    end
    return nothing
end

"""
    build(pb::PathBuilder; material_factors = nothing, connector_lengths = nothing) -> Path

Place `pb` into the global frame and return its [`Path`](@ref). Each segment's
field-level `MetaAdd`/`MetaMul` whose symbol names one of that segment's own fields
(`:length`, `:radius`, …) is applied first via `_apply_field_meta` — always, so
authored meta is never silently dropped; meta this layer does not recognize is carried
through untouched. Each `jumpto!` and `labframe!` connector resolves where it is placed
into an arc–straight–arc connector (see `_resolve_at_placement`). One placement loop
runs from the start to the last segment, chaining the construction frame and
transporting the Bishop frame, which is anchored at the start by
`_initial_frame_from_tangent` and continuous along the whole path; the table rows
are filled in the same pass.

`material_factors` holds one glass strain factor `F = L_physical/L_material` per segment,
as a consuming layer applied them (the fiber's `:T_K`/`:tension`); it sets the spin
material columns, so each segment's spin turns are conserved under strain. `nothing`
means unstrained.

`connector_lengths` holds one entry per segment and asks a connector to hold a length
with its expansion joint: `nothing` gives no joint, `:nominal` (or the string
`"nominal"`) a joint at the connector's `joint_angle`, and a length `S` in meters a joint
whose angle is solved so that the connector is `S` long. Every entry on a segment that is not a connector is
`nothing`. A lab connector already at its target has zero length and no joint, so it
holds only `S = 0`. `nothing` for the whole vector means no joints.

Throws an `ArgumentError` when `pb` carries MCM `Particles` (geometry is scalar-only;
see `_assert_scalar_spec`), holds no segment, or `material_factors` or
`connector_lengths` does not hold one valid entry per segment. A failure while applying a
segment's field meta or placing it is rethrown as a [`BuildSiteError`](@ref) naming that
segment, with the original exception as its `cause`: for a connector, a
[`ConnectorInfeasibleError`](@ref) when no connector of its radius exists, or a
[`ConnectorJointError`](@ref) when its joint cannot give it the requested length.

# Extended help

Every segment defines its geometry in its own local frame, where it always
starts at the origin heading along local `+z`. Each segment type answers two
questions in local coordinates:

1. `end_position_local(seg)` — where does this segment end, relative to its own
   start?
2. `_end_frame_local(seg)` — what is the `(T, N, B)` frame at its end, in its own
   local axes?

The placement loop rotates those local answers into global coordinates and
chains them (the "frame propagation" steps below). The `placement_frame` matrix
(columns `[N, B, T]`) is the rotation from local to global, so
`placement_frame * v_local` converts any local vector to global.

Two distinct frames are propagated through the loop:

- the chained `[N, B, T]` **construction frame** (`placement_frame`), which
  interprets each segment's `axis_angle` and the connector boundary data — it
  absorbs each segment's local end frame and is internal to placement;
- the **transported (Bishop) frame** `e1` (with `e2 = T × e1`), advanced by
  each segment's closed-form parallel transport
  (`_parallel_transport_local`) and anchored at the path start by
  `_initial_frame_from_tangent`. This is the frame returned by
  [`bishop_e1`](@ref)/[`bishop_e2`](@ref)/[`bishop_frame`](@ref).
"""
function build(pb::PathBuilder; material_factors = nothing,
               connector_lengths = nothing)::Path
    _assert_scalar_spec(pb)
    return _build_scalar(pb; material_factors, connector_lengths)
end

# `build` for a builder already known to hold no `Particles`.
function _build_scalar(pb::PathBuilder; material_factors = nothing,
                       connector_lengths = nothing)::Path
    return first(_build_rows(pb, nothing, lastindex(pb.segments); material_factors,
                             connector_lengths))
end

# `pb`'s rows up to row `stop`, placed after `placed`: `nothing`, or what an earlier call
# returned on a builder that agrees with `pb` in the rows it placed, with the same
# `material_factors` and `connector_lengths` there (`_check_resume`). Returns the rows as
# a `Path` and the placement state after the last one, from which a later call resumes.
# The fiber layer stops before a terminal lab connector, to place it at a point read from
# where the rows before it end. Inlined, so that a caller discarding the state does not
# allocate it.
@inline function _build_rows(pb::PathBuilder, placed, stop::Int;
                             material_factors = nothing, connector_lengths = nothing)
    n = length(pb.segments)
    n > 0 || throw(ArgumentError(
        "build: the PathBuilder holds no segment; append at least one segment"))
    (material_factors === nothing || length(material_factors) == n) ||
        throw(ArgumentError(
            "build: got $(length(material_factors)) material_factors for $n segments"))
    _check_connector_lengths(pb.segments, connector_lengths)
    k = placed === nothing ? 0 : length(first(placed).seg)   # the rows already placed
    if placed === nothing
        pos = collect(pb.start_point)
        T_frame, N_frame, B_frame = _initial_frame_from_tangent(pb.start_outgoing_tangent)
        # Bishop (transported-frame) anchor: e1(0) is the static lab-frame Gram–Schmidt
        # normal of the start tangent.
        E1 = copy(N_frame)
        s_eff = 0.0      # arc length at the segment entry
        tw    = 0.0      # mechanical-twist phase at the segment entry
        run   = 0        # the Path's run number; builder runs without segments are skipped
        rate  = nothing  # the current run's rate
        m     = 0.0      # material coordinate from the current run start
        phi   = 0.0      # spin phase at the current run start
    else
        _check_resume(pb, material_factors, connector_lengths, last(placed), k)
        (; pos, T_frame, N_frame, B_frame, E1, s_eff, tw, run, rate, m, phi) = last(placed)
    end
    segs = [_build_stage(() -> _apply_field_meta(pb.segments[c]), c, pb.segments[c],
                         :field_meta) for c in (k + 1):stop]

    seg            = Vector{PlacedSegment}(undef, stop)
    u0             = Vector{Float64}(undef, stop)
    L0             = Vector{Float64}(undef, stop)
    twist_entry    = Vector{Float64}(undef, stop)
    spin_run       = Vector{Int}(undef, stop)
    spin_rate      = Vector{Union{Nothing, Float64, _ScalarSinusoid}}(undef, stop)
    spin_phi0      = Vector{Float64}(undef, stop)
    spin_material0 = Vector{Float64}(undef, stop)
    spin_dmds      = Vector{Float64}(undef, stop)
    # In the order of `Path`'s fields.
    columns = (seg, u0, L0, twist_entry, spin_run, spin_rate, spin_phi0, spin_material0,
               spin_dmds)
    if placed !== nothing
        before = first(placed)
        foreach(copyto!, columns, Tuple(getfield(before, f) for f in fieldnames(Path)))
    end

    for c in (k + 1):stop
        placement_frame = hcat(N_frame, B_frame, T_frame)   # columns: [N, B, T]
        pos_entry = pos   # a fresh binding: capturing the reassigned `pos` would box it
        connector_length = connector_lengths === nothing ? nothing : connector_lengths[c]
        seg_placed = _build_stage(c, pb.segments[c], :placement) do
            _resolve_at_placement(segs[c - k], pos_entry, placement_frame, connector_length)
        end
        # The entry e1 in the construction frame is formed here, with the same
        # `Matrix' * Vector` product the next lines use: its BLAS kernel rounds
        # differently from a static 3×3 transpose product.
        seg[c] = PlacedSegment(seg_placed, SVector{3}(pos), SMatrix{3,3}(placement_frame),
                               SVector{3}(E1), SVector{3}(placement_frame' * E1))

        # Advance position and frame: the construction frame interprets the next
        # segment's axis_angle and the connector boundary data; E1 advances
        # independently by parallel transport. A point segment carries them through
        # unchanged, bit for bit: the round trip through its identity local frame and
        # the renormalization would otherwise move them by rounding.
        # The local answers are collected into `Vector`s so the placement products
        # below stay the BLAS products they are pinned against.
        L_seg = arc_length(seg_placed)
        if !_segment_is_point(seg_placed)
            pos_end_local         = collect(end_position_local(seg_placed))
            (T_end_l, N_end_l, _) = map(collect, _end_frame_local(seg_placed))
            E1      = placement_frame * collect(
                          _parallel_transport_local(seg_placed, placement_frame' * E1,
                                                    L_seg))
            pos     = pos + placement_frame * pos_end_local
            T_frame = _safe_normalize(placement_frame * T_end_l)
            N_end_g = placement_frame * N_end_l
            N_frame = _safe_normalize(N_end_g - dot(N_end_g, T_frame) * T_frame)
            B_frame = cross(T_frame, N_frame)
            # Numerical hygiene: keep E1 exactly transverse and unit.
            E1 = _safe_normalize(E1 - dot(E1, T_frame) * T_frame)
        end

        # Spin run: a new run adds the previous run's turns, `∫ rate` over its material
        # length, to the phase, and restarts the material coordinate at 0.
        if c == firstindex(pb.segments) || pb.spin_run[c] != pb.spin_run[c - 1]
            c == firstindex(pb.segments) || (phi += _integrate_rate(rate, 0.0, m))
            run += 1
            r = pb.spin_rates[pb.spin_run[c]]
            rate = r isa Real ? Float64(r) : r
            m = 0.0
        end
        L = Float64(L_seg)
        F = material_factors === nothing ? 1.0 : Float64(material_factors[c])
        u0[c]             = s_eff
        L0[c]             = L
        twist_entry[c]    = tw
        spin_run[c]       = run
        spin_rate[c]      = rate
        spin_phi0[c]      = phi
        spin_material0[c] = m
        spin_dmds[c]      = inv(F)

        m     += L / F
        tw    += _segment_total_twist(seg_placed)
        s_eff += L_seg
    end
    return Path(map(_ReadOnlyVector, columns)...),
           (; pos, T_frame, N_frame, B_frame, E1, s_eff, tw, run, rate, m, phi,
            segments = pb.segments, spin_run = pb.spin_run, spin_rates = pb.spin_rates,
            material_factors, connector_lengths)
end

# A resumed call's first `k` rows are those the earlier call placed: the same segment
# objects, spin runs and rates, strain factors and connector lengths. The state holds
# the earlier call's vectors, not copies, so this does not see them edited in place.
function _check_resume(pb::PathBuilder, material_factors, connector_lengths, state, k)
    agree(a, b, i) = a === nothing ? b === nothing : b !== nothing && isequal(a[i], b[i])
    for i in 1:k
        pb.segments[i] === state.segments[i] && pb.spin_run[i] == state.spin_run[i] &&
            agree(material_factors, state.material_factors, i) &&
            agree(connector_lengths, state.connector_lengths, i) && continue
        throw(ArgumentError("build: $(segment_label(pb.segments[i], i)) is not the " *
                            "row that the build being resumed placed"))
    end
    isequal(pb.spin_rates, state.spin_rates) || throw(ArgumentError(
        "build: the spin rates differ from those of the build being resumed"))
    return nothing
end

# -----------------------------------------------------------------------
# Build-site errors
# -----------------------------------------------------------------------

# What each build stage was doing to its segment, for `BuildSiteError`'s message; the
# keys are the stages `BuildSiteError` accepts.
const _BUILD_STAGE_TEXT = (
    field_meta           = "applying field meta",
    placement            = "resolving its placement",
    placement_unstrained = "resolving its placement in the unstrained fiber",
    strain               = "applying strain",
)

"""
    BuildSiteError(index, segment, stage, cause)

A failure while building one authored segment of a [`PathBuilder`](@ref), naming the
segment. `index` is its position among the builder's segments (its row in the built
[`Path`](@ref)), `segment` the authored segment, `stage` what was being done to it, and
`cause` the exception raised there. `stage` is one of

- `:field_meta` — applying its field-level `MetaAdd`/`MetaMul` ([`build`](@ref));
- `:placement` — resolving it where it is placed, e.g. a `jumpto!` connector solve
  ([`build`](@ref));
- `:placement_unstrained` — resolving a connector where it is placed in the unstrained
  fiber, which the fiber layer's `Fiber` builds to read each connector's unstrained
  length. The geometry in `cause` is that of the unstrained fiber;
- `:strain` — scaling it by its `:T_K`/`:tension` strain (the fiber layer's `Fiber`).

`showerror` prints `BuildSiteError: while building segment 3 (BendSegment "paddle-1"),
applying field meta: ` followed by the cause's own message; see [`segment_label`](@ref).
"""
struct BuildSiteError <: Exception
    index::Int
    segment::AbstractPathSegment
    stage::Symbol
    cause::Exception

    function BuildSiteError(index::Integer, segment::AbstractPathSegment, stage::Symbol,
                            cause::Exception)
        haskey(_BUILD_STAGE_TEXT, stage) || throw(ArgumentError(
            "BuildSiteError: stage must be one of $(keys(_BUILD_STAGE_TEXT)); got :$stage"))
        return new(index, segment, stage, cause)
    end
end

function Base.showerror(io::IO, e::BuildSiteError)
    print(io, "BuildSiteError: while building ", segment_label(e.segment, e.index), ", ",
          _BUILD_STAGE_TEXT[e.stage], ": ")
    showerror(io, e.cause)
end

"""
    segment_label(seg, index) -> String

Name authored segment `index` for a message: `segment 3 (BendSegment "paddle-1")`, or
`segment 3 (BendSegment)` when `seg` carries no `Nickname`.
"""
function segment_label(seg::AbstractPathSegment, index::Integer)
    kind = string(nameof(typeof(seg)))
    nick = segment_nickname(seg)
    return isnothing(nick) ? "segment $index ($kind)" :
                             "segment $index ($kind $(repr(nick)))"
end

# Run `f()`, one build stage on authored segment `index`, and rethrow any failure as a
# `BuildSiteError` naming the segment; one already raised deeper passes unchanged. Error
# attribution only: every exception propagates. Scalar builds only, so the control
# flow never sees `Particles`.
function _build_stage(f, index::Integer, seg::AbstractPathSegment, stage::Symbol)
    try
        return f()
    catch e
        e isa BuildSiteError && rethrow()
        throw(BuildSiteError(index, seg, stage, e))
    end
end

# -----------------------------------------------------------------------
# Segment lookup helpers
# -----------------------------------------------------------------------

"""
    _ARC_DOMAIN_TOL

Absolute slack (metres) allowed either side of a path's arc-length domain
`[0, L]` before a query is rejected as off the path. Arc lengths reach a routing
site through independent running sums — the segment table's entry offsets `u0`, a
caller's own sum of segment lengths, and the ensemble remap's
`u_j = u0_j + τ·(u - u0_c)` — whose groupings differ, so a coordinate meant for
an endpoint can arrive a few ulps outside it.

Deliberately loose: past the end of the fiber there is no competing
interpretation of the query, so admitting a coordinate a nanometre out costs
nothing, and the alternative is rejecting a caller who reached `s_end` by a
different sum. Contrast [`_ARC_BOUNDARY_TOL`](@ref), which must stay tight for
the opposite reason. Absolute, not relative: fibers here run 1e-2–1e3 m.
"""
const _ARC_DOMAIN_TOL = 1e-9

"""
    _ARC_BOUNDARY_TOL

Absolute slack (metres) within which an arc length sitting at a segment boundary
is attributed to the segment on its *near* side.

Deliberately tight, and for the opposite reason to [`_ARC_DOMAIN_TOL`](@ref):
at an interior boundary there **is** a competing interpretation — the next
segment — and a caller who probes `s_joint + δ` means the far side of the
joint. A boundary tolerance as loose as the domain tolerance would silently
steal those queries and answer with the previous segment's geometry (a
discontinuous quantity such as the bend axis then jumps by a finite angle,
not an epsilon). It need only swamp the ~1e-16 relative round-off that the
differing sums above introduce, which at metre scale it does by ~1e4.
"""
const _ARC_BOUNDARY_TOL = 1e-12

# Reject an arc length that lies off the path domain [0, L]. Outside the domain
# there is no segment to evaluate, and the segment formulas (e.g. the catenary
# curvature) happily extrapolate, so a silent clamp would return a plausible but
# meaningless value instead of naming the caller's error.
function _assert_arc_domain(s, total, what::AbstractString)
    -_ARC_DOMAIN_TOL <= s <= total + _ARC_DOMAIN_TOL || throw(ArgumentError(
        "$what: arc length s = $s is off the path domain [0, $total] " *
        "(tolerance $_ARC_DOMAIN_TOL m)."))
    return nothing
end

"""
    _local_to_global(ps::PlacedSegment, v_local) -> AbstractVector

Rotate a local-frame vector into global coordinates via the placed segment's
construction frame (`v_g = placement_frame * v_l`, by [`_frame_mul`](@ref)).
"""
function _local_to_global(ps::PlacedSegment, v_local::AbstractVector)
    return _frame_mul(ps.placement_frame, v_local)
end

"""
    _frame_mul(A, v) -> SVector{3}

The 3×3 product `A * v`, each component accumulated over the columns in order with
fused multiply-adds: `fma(A[i,3], v[3], fma(A[i,2], v[2], A[i,1] * v[1]))`. That is the
rounding of the BLAS `gemv` the placement loop uses on x86-64, so a static frame
reproduces the stored references bit for bit. A static product's `muladd` would not:
the compiler fuses it or not depending on where the call is inlined.
"""
@inline _frame_mul(A::SMatrix{3,3,Float64,9}, v::AbstractVector) = SVector(
    fma(A[1, 3], v[3], fma(A[1, 2], v[2], A[1, 1] * v[1])),
    fma(A[2, 3], v[3], fma(A[2, 2], v[2], A[2, 1] * v[1])),
    fma(A[3, 3], v[3], fma(A[3, 2], v[2], A[3, 1] * v[1])))

# -----------------------------------------------------------------------
# Segment-local queries (placed segment + physical local arc length)
# -----------------------------------------------------------------------
#
# These evaluate the transported frame, bend axis, and accumulated phases at a
# *physical* local arc length `s_local` inside one already-located
# `PlacedSegment`, without routing a global arc length through
# `_route_cell_index`. They are the building blocks of the segment-local
# (reference-coordinate) propagation that lets length-changing meta (`:T_K`,
# `:tension`) flow exactly through the generator — see the fiber layer's
# `generator_K`/`generator_Kω`. The global-`s` queries on a `Path`
# route to the same placed segment and delegate to `_bishop_basis_at`, so the two
# agree exactly.

"""
    _bishop_basis_at(ps::PlacedSegment, s_local) -> NamedTuple

Transported (Bishop) basis `(tangent, bishop_e1, bishop_e2)` at physical local
arc length `s_local` within placed segment `ps`. The segment-entry frame
`ps.bishop_e1` is advanced by `_parallel_transport_local`; conditional-free, so
MCM `Particles` propagate through `s_local`.
"""
function _bishop_basis_at(ps::PlacedSegment, s_local)
    T = _local_to_global(ps, tangent_local(ps.segment, s_local))
    e1 = _frame_mul(ps.placement_frame,
                    _parallel_transport_local(ps.segment, ps.bishop_e1_local, s_local))
    return (; tangent = T, bishop_e1 = e1, bishop_e2 = cross(T, e1))
end

"""
    _bend_axis_vector_at(ps::PlacedSegment, s_local) -> (kx, ky)

Transverse components `(k_x, k_y) = κ·(cos φ, sin φ)` of the curvature vector
`k⃗ = dT̂/ds` (1/m) in the transported frame, at physical local arc length
`s_local`. The frame is the segment's stored entry `bishop_e1` transported to
`s_local`, which is the path's frame, continuous along the whole path by construction.

This is the un-normalized form of [`_bend_axis_at`](@ref), and the one the
birefringence terms consume. The curvature vector is transverse to the tangent,
so `k_x² + k_y² = κ²` identically — which lets a consumer whose magnitude is
polynomial in `κ` cancel that `κ²` against this pair's normalization instead of
dividing by it. Polynomial in the frame components: no division, no `Inf`
sentinel, exactly zero where the path is straight, and finite through the
inflection of a connector (where `κ = 0` with the segment far from straight).
Conditional-free, so MCM `Particles` propagate through `s_local`.
"""
function _bend_axis_vector_at(ps::PlacedSegment, s_local)
    k_vec = _local_to_global(ps, _curvature_vector_local(ps.segment, s_local))
    basis = _bishop_basis_at(ps, s_local)
    e1 = basis.bishop_e1
    e2 = basis.bishop_e2
    kx = k_vec[1] * e1[1] + k_vec[2] * e1[2] + k_vec[3] * e1[3]
    ky = k_vec[1] * e2[1] + k_vec[2] * e2[2] + k_vec[3] * e2[3]
    return (kx, ky)
end

"""
    _bend_axis_at(ps::PlacedSegment, s_local) -> (cos2φ, sin2φ)

Bend-axis orientation (curvature direction) in the transported frame at physical
local arc length `s_local`, as the normalization-free double-angle pair.
Conditional-free for MCM; callers guard κ ≠ 0, so `k2 > 0` here.

A consumer whose birefringence magnitude carries a power of `κ` should prefer
[`_bend_axis_vector_at`](@ref) and form the product itself, so the `κ` cancels
rather than being divided out and multiplied back.
"""
function _bend_axis_at(ps::PlacedSegment, s_local)
    kx, ky = _bend_axis_vector_at(ps, s_local)
    k2 = kx * kx + ky * ky
    return ((kx * kx - ky * ky) / k2, 2 * kx * ky / k2)
end

"""
    _phase_partial(rate, x) -> value

Integrate a twist/spin `rate` from `0` to physical position `x`. A constant
`Real` rate gives `rate*x`; `nothing` gives `zero(x)`. The named sinusoid — material
spin only, since mechanical twist is a constant rate (see [`TwistRate`](@ref)) —
integrates in closed form.
"""
_phase_partial(::Nothing, x) = zero(x)
_phase_partial(rate::Real, x) = rate * x
_phase_partial(rate::_SinusoidalSpinRate, x) = _integrate_rate(rate, 0.0, Float64(x))

# Total accumulated mechanical twist over a segment's full *physical* length
# (conserved turns).
_segment_total_twist(seg::AbstractPathSegment) =
    _phase_partial(_segment_twist(seg), arc_length(seg))

# -----------------------------------------------------------------------
# Segment-table routing (segment-local / reference-coordinate decomposition)
# -----------------------------------------------------------------------
#
# The per-segment table on `Path` (see its docstring) is the single
# walk that tiles the path; the routing and accessors below read it directly. Row `c`
# is authored segment `c`. The *finite-length* rows carry the continuous
# propagation: they tile `[0, L]` gap-free, `[u0[c], u0[c]+L0[c]]` is the nominal
# breakpoint grid, and the ensemble change of variables `τ_cj = L0_j/L0_nom` acts
# on them (`fiber/fiber-ensemble.jl`, `docs/src/solve-workflow.md` Stage 3).
# A zero-length row is a discrete Jones factor applied at its
# breakpoint; arc-length routing skips it, so it is never divided through `τ`.

# Reject a reference coordinate off the table's tiled domain. The rows are
# consecutive and sorted and tile `[0, L]` from the path origin, so the last
# row's far edge `u0[end]+L0[end]` is the whole domain (a trailing zero-length
# row leaves it unchanged). An empty table has no domain to check.
function _assert_cell_domain(p::Path, u)
    isempty(p.seg) && return nothing
    _assert_arc_domain(u, p.u0[end] + p.L0[end], "propagation cells")
    return nothing
end

"""
    _route_cell_index(p, u) -> Int

Row `c` of `p`'s segment table whose reference interval `[u0[c], u0[c]+L0[c]]`
contains `u`, skipping zero-length rows (a zero-length row has an empty interval
and must never be routed to — the ensemble would divide `0/0` through `τ`). The
index addresses the same authored segment across index-aligned per-lane tables
(see `fiber/fiber-ensemble.jl`).

`u` must lie on the tiled domain to within [`_ARC_DOMAIN_TOL`](@ref); off-domain
is a caller error, not a clamp, since the routed segment's formulas would
otherwise be extrapolated silently. Separately,
[`_ARC_BOUNDARY_TOL`](@ref) keeps a `u` a hair past a finite row's edge — the
ensemble remap recomputes it as `u_j = u0_j + τ·(u - u0_c)`, which can round just
over — on the near side of that edge rather than jumping to the next segment's
physics; [`_path_local_s`](@ref) then saturates the position it implies.
"""
function _route_cell_index(p::Path, u)
    _assert_cell_domain(p, u)
    # The first finite row whose far edge, plus the slack, reaches `u`; failing that,
    # the last finite row. `build` accumulates `u0` as a running sum, so the far edges
    # `u0[c] + L0[c]` never decrease along the table — a zero-length row's equals its
    # predecessor's — and bisecting for the first row that reaches `u`, then stepping
    # past zero-length rows, finds the row a scan in table order would.
    reaches(c) = u <= p.u0[c] + p.L0[c] + _ARC_BOUNDARY_TOL
    n = length(p.seg)
    lo, hi = 1, n + 1                      # rows < lo do not reach; rows ≥ hi do
    while lo < hi
        mid = (lo + hi) >>> 1
        reaches(mid) ? (hi = mid) : (lo = mid + 1)
    end
    for c in lo:n
        p.L0[c] > 0.0 && return c
    end
    for c in n:-1:1
        p.L0[c] > 0.0 && return c
    end
    throw(BoundsError(p.seg, 1))           # empty or all-zero-length
end

"""
    _path_local_s(p, c, u) -> s_local

Physical segment-local arc length of reference coordinate `u` inside the
already-routed finite row `c`: `s_local = u - u0[c]`, saturated into the
segment's own domain `[0, L0[c]]` (on a built path `L0[c]` is the physical
segment length).

The saturation is what makes [`_ARC_BOUNDARY_TOL`](@ref) safe at a row edge: a
`u` within that slack past the edge still routes to this row, which without the
clamp would evaluate the segment formulas just outside their extent — the segment
queries carry no domain guard of their own (`curvature(::CatenarySegment, s)`
simply evaluates its formula at whatever `s` it is handed). The point queries on
a `Path` route through it too.
"""
function _path_local_s(p::Path, c::Integer, u)
    # Avoid cancellation placing the exact global row endpoint just below its
    # local endpoint, where connector inversion would treat it as interior.
    u >= p.u0[c] + p.L0[c] && return p.L0[c]
    sl = u - p.u0[c]
    return clamp(sl, zero(sl), p.L0[c])
end

"""
    _RowTable(p::Path)

The placed segments of `p` grouped by concrete type: `groups` is a tuple of read-only
vectors, one per type present, and row `c` is `groups[kind[c]][slot[c]]`. `Path.seg` must
hold rows of different segment types, so reading a row from it leaves the type to a
dynamic dispatch; [`_with_row`](@ref) instead picks the group by its tuple index, which
the compiler unrolls into one branch per type, so the row's concrete methods are reached
without one.
"""
struct _RowTable{G<:Tuple}
    groups::G
    kind::_ReadOnlyVector{Int}
    slot::_ReadOnlyVector{Int}
end

function _RowTable(p::Path)
    Threads.atomic_add!(_ROW_TABLE_BUILDS, 1)
    types = unique(typeof.(p.seg))
    kind = [findfirst(==(typeof(ps)), types) for ps in p.seg]
    # Sized exactly: a fiber retains its table and every deep copy repeats it.
    groups = Tuple(_ReadOnlyVector(Vector{T}(filter(ps -> ps isa T, p.seg)))
                   for T in types)
    seen = zeros(Int, length(types))
    slot = [seen[k] += 1 for k in kind]
    return _RowTable(groups, _ReadOnlyVector(kind), _ReadOnlyVector(slot))
end

# Row tables built since load; the test of how many a solve builds reads it. Atomic
# because the samples of a solve are realized on concurrent tasks.
const _ROW_TABLE_BUILDS = Threads.Atomic{Int}(0)

"""
    _with_row(f, rows::_RowTable, c, args...) -> f(ps, args...)

`f` applied to row `c`'s placed segment `ps`, concretely typed, and `args`.
"""
@inline _with_row(f, rows::_RowTable, c::Integer, args...) =
    _with_group(f, rows.groups, rows.kind[c], rows.slot[c], args...)

# One branch per group type, written out, so inference sees each concretely.
@generated function _with_group(f, groups::G, k::Int, i::Int, args...) where {G<:Tuple}
    ex = :(throw(BoundsError(groups, k)))
    for j in fieldcount(G):-1:1
        ex = :(k == $j ? f((@inbounds groups[$j][i]), args...) : $ex)
    end
    return ex
end

"""
    _path_spin_phase(p::Path, c, sl)

Return the accumulated material spin phase, in radians, at local arc length `sl`, in
meters, within row `c` of the built path `p`. The return value is the phase at the start
of the row's spin run plus the integral of the authored spin rate over the material
interval `[0, m]`, where

    m = spin_material0[c] + spin_dmds[c]·sl

is the unstrained coordinate of the glass, measured from the start of the run. A row is
one segment with one strain factor `F`, so `m` is linear in `sl` with slope `1/F`: strain
stretches the spin pattern with the glass and conserves its turns. Unstrained, `m` is the
arc length from the start of the run. A constant rate and the named sinusoid both
integrate in closed form.
"""
_path_spin_phase(p::Path, c::Integer, sl) = p.spin_phi0[c] +
    _phase_partial(p.spin_rate[c], p.spin_material0[c] + p.spin_dmds[c] * sl)

# Physical accumulated mechanical-twist phase at local position `sl` within row
# `c`: the row's entry phase plus ∫ τ_m over [0, sl] (physical, segment-local).
_path_twist_phase(p::Path, c::Integer, sl) = _path_twist_phase(p, c, p.seg[c], sl)

# The same, with row `c`'s placed segment `ps` already in hand, so a caller that has
# dispatched on its concrete type keeps the computation inferred.
_path_twist_phase(p::Path, c::Integer, ps::PlacedSegment, sl) =
    p.twist_entry[c] + _phase_partial(_segment_twist(ps.segment), sl)

# -----------------------------------------------------------------------
# Path measures
# -----------------------------------------------------------------------

"""
    path_length(path) -> Float64

Return a built `path`'s total arc length. Alias for [`arc_length`](@ref).
"""
path_length(p::Path) = arc_length(p)

"""
    cartesian_distance(path, s1, s2) -> Float64

Return the straight-line (chord) distance between the points at arc lengths
`s1` and `s2` on a built `path`.
"""
function cartesian_distance(p::Path, s1::Real, s2::Real)
    return norm(position(p, s2) - position(p, s1))
end

"""
    bounding_box(path; n=512) -> (; lo, hi)

Return the axis-aligned bounding box `(lo, hi)` of a built `path`, sampled at
`n` points along its arc length.
"""
function bounding_box(p::Path; n::Int = 512)
    ss = range(0.0, s_end(p); length = n)
    pts = [position(p, s) for s in ss]
    lo = minimum(reduce(hcat, pts); dims = 2) |> vec
    hi = maximum(reduce(hcat, pts); dims = 2) |> vec
    return (; lo, hi)
end

"""
    total_turning_angle(path) -> Float64

Return the integral of curvature over a built `path` (total bending angle, in
radians).
"""
function total_turning_angle(p::Path)
    total = 0.0
    for ps in p.seg
        seg = ps.segment
        if seg isa StraightSegment
            # κ = 0
        elseif seg isa BendSegment
            total += seg.angle
        elseif seg isa HelixSegment
            total += curvature(seg, 0.0) * arc_length(seg)
        else
            n = 64
            ss = range(0.0, arc_length(seg); length = n + 1)
            h = ss[2] - ss[1]
            total += h * sum(curvature(seg, s) for s in ss)
        end
    end
    return total
end

"""
    total_torsion(path) -> Float64

Return the integral of geometric torsion over a built `path` (in radians).
"""
function total_torsion(p::Path)
    total = 0.0
    for ps in p.seg
        seg = ps.segment
        if seg isa HelixSegment
            total += geometric_torsion(seg, 0.0) * arc_length(seg)
        elseif seg isa StraightSegment || seg isa BendSegment || seg isa CatenarySegment
            # τ_geom = 0
        else
            n = 64
            ss = range(0.0, arc_length(seg); length = n + 1)
            h = ss[2] - ss[1]
            total += h * sum(geometric_torsion(seg, s) for s in ss)
        end
    end
    return total
end

"""
    writhe(path; n = 256) → Float64

Writhe of a built `path`: numerical double integral on `n` samples.
"""
function writhe(p::Path; n::Int = 256)
    s0 = 0.0
    s1 = Float64(s_end(p))
    ss = collect(range(s0, s1; length = n))
    rs = [position(p, s) for s in ss]
    ts = [tangent(p, s)  for s in ss]
    ds = (s1 - s0) / (n - 1)

    Wr = 0.0
    for i in 1:n, j in 1:n
        i == j && continue
        r_ij = rs[i] - rs[j]
        d = norm(r_ij)
        d < 1e-14 * (s1 - s0) && continue
        Wr += dot(cross(ts[i], ts[j]), r_ij) / d^3
    end
    return Wr * ds^2 / (4π)
end

# -----------------------------------------------------------------------
# Sampling
# -----------------------------------------------------------------------

"""
    Sample

One evaluated point on a path: arc-length coordinate `s` plus all frame
quantities (position, tangent/bishop_e1/bishop_e2, curvature, geometric torsion,
spin rate).

`bishop_e1`/`bishop_e2` are the parallel-transported (Bishop) pair — continuous
along the whole path, zero twist about the tangent; see [`bishop_e1`](@ref).
"""
struct Sample
    s                 :: Real
    position          :: AbstractVector
    tangent           :: AbstractVector
    bishop_e1         :: AbstractVector
    bishop_e2         :: AbstractVector
    curvature         :: Real
    geometric_torsion :: Real
    spin_rate    :: Real
end

function Base.show(io::IO, sm::Sample)
    _bifrost_show_compact(io, "Sample",
        (string("s=", _bifrost_round(sm.s), " m"),
         string("position=", _bifrost_round.(sm.position))))
end

"""
    PathSample

Dense samples of a built `Path` over `[s_start, s_end]`.
"""
struct PathSample
    samples :: Vector{Sample}
    s_start :: Float64
    s_end   :: Float64
    n       :: Int
end

function Base.show(io::IO, ps::PathSample)
    _bifrost_show_compact(io, "PathSample",
        (_bifrost_plural(length(ps.samples), "sample"),
         string("s ∈ [", _bifrost_round(ps.s_start), ", ",
                _bifrost_round(ps.s_end), "] m")))
end

function Base.show(io::IO, ::MIME"text/plain", ps::PathSample)
    rows = (
        ("samples", _bifrost_describe_vector(ps.samples)),
        ("s_start", _bifrost_round(ps.s_start)),
        ("s_end", _bifrost_round(ps.s_end)),
        ("n", ps.n),
    )
    _bifrost_show_full(io, "PathSample", rows)
end

"""
    _segment_total_angle(seg) -> Float64

Return the total turning angle (radians) swept by a segment, used to budget
adaptive sample density. Defaults to `0.0` for segments with no net turning.
"""
function _segment_total_angle(seg::BendSegment)
    return seg.angle
end

function _segment_total_angle(seg::CatenarySegment)
    return 2 * atan(arc_length(seg) / (2 * seg.a))
end

function _segment_total_angle(seg::HelixSegment)
    return seg.turns * 2π
end

_segment_total_angle(::AbstractPathSegment) = 0.0

"""
    _budget_scalar(x) -> Float64

Reduce a value to a plain `Float64` for sample-budgeting.
"""
_budget_scalar(x::Real) = Float64(x)

"""
    _segment_point_budget(seg, seg_s_start, b, s_lo, s_hi, fidelity, total_len) -> Int

Return the number of sample points to allocate to the placed segment `seg` of the built
path `b`, entered at arc length `seg_s_start`, over the clamped window `[s_lo, s_hi]`,
scaled by `fidelity` and the largest of four budgets: the segment's geometric turning
angle, its material-spin angle, its own mechanical-twist angle, and its arc length as a
fraction of `total_len` (the path's total arc length).

The length budget is what gives a straight, untwisted, unspun segment — zero
turning angle, zero spin, zero twist, otherwise floored to just its two
endpoints — a run of interior points as well, so a sampled centerline carries
per-point data along its whole length rather than only at its ends. A
`StraightSegment` raises that floor to 5 regardless of length fraction, since
a short straight (e.g. a lead-in/lead-out relative to a long curved segment)
would otherwise still round down to its two endpoints.

The twist budget matters even though [`twist_phase`](@ref) itself is exact
(mechanical twist is a per-segment constant, integrated in closed form, never
adaptively quadratured): a fast-twisting segment with negligible curvature and
spin would otherwise still round down to the shared floor, leaving too few
points to resolve how fast the birefringence axis is rotating — the plotted
angle at each sample stays exact, but consumers that interpolate or snap
between samples (e.g. `inspect`'s cursor slider) then see that exact angle
jump by several radians between adjacent points.
"""
function _segment_point_budget(
    seg::AbstractPathSegment,
    seg_s_start::Float64,
    b::Path,
    s_lo::Float64,
    s_hi::Float64,
    fidelity::Float64,
    total_len::Float64,
)
    floor_pts = seg isa StraightSegment ? 5 : 2
    seg_s_end   = seg_s_start + Float64(arc_length(seg))

    a = max(s_lo, seg_s_start)
    bb = min(s_hi, seg_s_end)
    bb <= a && return floor_pts

    seg_len = seg_s_end - seg_s_start
    frac = seg_len > 0.0 ? (bb - a) / seg_len : 1.0

    geom_angle  = _budget_scalar(_segment_total_angle(seg) * frac)
    geom_budget = max(floor_pts, ceil(Int, fidelity * geom_angle / (2π) * 32))

    spin_total  = total_spin(b; s_start = a, s_end = bb)
    spin_angle  = abs(_budget_scalar(spin_total))
    spin_budget = max(floor_pts, ceil(Int, fidelity * spin_angle / (2π) * 32))

    twist_val    = _segment_twist(seg)
    twist_angle  = twist_val === nothing ? 0.0 :
        abs(_budget_scalar(twist_val) * (bb - a))
    twist_budget = max(floor_pts, ceil(Int, fidelity * twist_angle / (2π) * 32))

    length_budget = total_len > 0.0 ?
        max(floor_pts, ceil(Int, fidelity * (bb - a) / total_len * 32)) : floor_pts

    return max(geom_budget, spin_budget, twist_budget, length_budget)
end

"""
    sample_path(path, s1, s2; fidelity = 1.0) → PathSample

Adaptive sampling of a built `path` over `[s1, s2]`: each segment gets the sample
budget of `_segment_point_budget`.
"""
function sample_path(b::Path, s1::Real, s2::Real; fidelity::Float64 = 1.0)
    @assert s2 > s1    "sample_path: require s2 > s1"
    @assert fidelity > 0.0 "sample_path: fidelity must be positive"

    s_lo = Float64(s1)
    s_hi = Float64(s2)
    total_len = Float64(s_end(b))

    all_s = Float64[]
    for c in eachindex(b.seg)
        seg = b.seg[c].segment
        seg_s_start = b.u0[c]
        seg_s_end = seg_s_start + Float64(arc_length(seg))

        a = max(s_lo, seg_s_start)
        bb = min(s_hi, seg_s_end)
        bb <= a && continue

        n_seg = _segment_point_budget(seg, seg_s_start, b, s_lo, s_hi, fidelity,
                                      total_len)
        seg_ss = collect(range(a, bb; length = n_seg))

        if isempty(all_s)
            append!(all_s, seg_ss)
        else
            start_idx = (seg_ss[1] ≈ all_s[end]) ? 2 : 1
            append!(all_s, @view seg_ss[start_idx:end])
        end
    end

    if isempty(all_s)
        all_s = [s_lo, s_hi]
    elseif length(all_s) == 1
        push!(all_s, s_hi)
    end

    n = length(all_s)
    samples = Vector{Sample}(undef, n)
    for i in eachindex(all_s)
        fr = bishop_frame(b, all_s[i])
        samples[i] = Sample(
            all_s[i],
            fr.position,
            fr.tangent,
            fr.bishop_e1,
            fr.bishop_e2,
            fr.curvature,
            fr.geometric_torsion,
            fr.spin_rate,
        )
    end
    return PathSample(samples, s_lo, s_hi, n)
end

# -----------------------------------------------------------------------
# Breakpoints
# -----------------------------------------------------------------------

"""
    normalize_breakpoints(breakpoints) -> Vector

Return the breakpoints sorted and deduplicated.
"""
function normalize_breakpoints(breakpoints::AbstractVector{<:Real})
    return sort(unique(copy(breakpoints)))
end

"""
    path_segment_breakpoints(path) -> Vector{Float64}

Return the normalized arc-length breakpoints at every segment boundary
(including the path endpoints) of a built `path`.

Read from the segment table — the single walk that tiles the path, so
the solver's interval endpoints and the table's reference intervals are the same
floats by construction; two independently maintained walks could disagree in the
last ulps, which only the routing tolerance absorbs. Only the
finite-length rows carry a breakpoint; a zero-length segment's boundary coincides
with a neighbour's (and so dedups away).
"""
function path_segment_breakpoints(p::Path)
    points = Float64[]
    last_finite = 0
    @inbounds for c in eachindex(p.seg)
        p.L0[c] > 0.0 || continue
        push!(points, p.u0[c])
        last_finite = c
    end
    last_finite == 0 &&
        return normalize_breakpoints(Float64[0.0, Float64(arc_length(p))])
    push!(points, p.u0[last_finite] + p.L0[last_finite])
    return normalize_breakpoints(points)
end

"""
    breakpoints(path) -> Vector{Float64}

Return the normalized arc-length segment breakpoints of a built `path`, read straight
from the segment table, whose running offsets are the same floats the generators route
on (see [`path_segment_breakpoints`](@ref)). Spin is smooth within a
segment, and a spin run starts at a segment boundary, so spin adds no breakpoint of its
own. The propagator never steps across one of these.
"""
function breakpoints(p::Path)
    isempty(p.seg) && return Float64[]
    return path_segment_breakpoints(p)
end

"""
    sample(path, s_values) -> Vector{NamedTuple}

Return the [`bishop_frame`](@ref) of a built `path` at each arc length in `s_values`.
"""
function sample(p::Path, s_values)
    return [bishop_frame(p, s) for s in s_values]
end

"""
    sample_uniform(path; n=256) -> Vector{NamedTuple}

Return `n` frames of a built `path` uniformly spaced over its arc length.
"""
function sample_uniform(p::Path; n::Int = 256)
    ss = range(0.0, s_end(p); length = n)
    return sample(p, ss)
end

# -----------------------------------------------------------------------
# Path query interface — every point query routes through the segment table
# -----------------------------------------------------------------------
#
# A point query routes `s` to its row with `_route_cell_index` and to the
# segment-local arc length with `_path_local_s`: the same routing, hence the same
# floats, the generators evaluate on. Off-domain `s` is rejected and in-tolerance
# slack saturates onto the endpoint, as for the generators.

# Row `c` holding arc length `s`, and the segment-local arc length there.
function _path_row(p::Path, s)
    c = _route_cell_index(p, s)
    return c, _path_local_s(p, c, s)
end

"""
    s_end(p::Path) -> Float64

Return the path's total arc length, the far edge `u0[end] + L0[end]` of its last row.
"""
s_end(p::Path) = p.u0[end] + p.L0[end]

"""
    arc_length(path) -> Float64
    arc_length(path, s1, s2) -> Float64

Return a built `path`'s total arc length, or the arc length between `s1` and `s2`
(which is simply `s2 - s1` in the global arc-length parameterization).
"""
arc_length(p::Path) = s_end(p)

function arc_length(::Path, s1, s2)
    @assert s2 >= s1 "arc_length: require s2 >= s1"
    return s2 - s1
end

"""
    local_segment(path, s) -> AbstractPathSegment

Return the `AbstractPathSegment` containing arc length `s`, retaining its meta. A
point-like query sibling of `curvature`/`twist_rate`/`position`; consuming layers use
it to recover per-segment annotations at query time.
"""
local_segment(p::Path, s::Real) = p.seg[first(_path_row(p, s))].segment

"""
    curvature(path, s) -> Float64

Return the curvature κ (1/m) of a built `path` at arc length `s`.
"""
function curvature(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return curvature(p.seg[c].segment, sl)
end

"""
    geometric_torsion(path, s) -> Float64

Return the geometric torsion τ (rad/m) of a built `path` at arc length `s`.
"""
function geometric_torsion(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return geometric_torsion(p.seg[c].segment, sl)
end

"""
    twist_rate(path, s) -> value

Mechanical-twist rate (rad/m) of a built `path` at arc length `s`, read from the
segment containing `s`.
"""
function twist_rate(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return twist_rate(p.seg[c].segment, sl)
end

"""
    twist_phase(path, s) -> value

Accumulated mechanical-twist phase `∫₀ˢ τ_m` (rad) of a built `path`.
"""
function twist_phase(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return _path_twist_phase(p, c, sl)
end

# Physical spin rate at local position `sl` within row `c`: the authored rate at the
# material coordinate times the map slope, `τ_authored(m)·dm/ds` (the 1-form rule; see
# `spin_rate`).
function _path_spin_rate(p::Path, c::Integer, sl)
    r = p.spin_rate[c]
    r === nothing && return 0.0
    r isa Float64 && return r * p.spin_dmds[c]
    return r(p.spin_material0[c] + p.spin_dmds[c] * sl) * p.spin_dmds[c]
end

"""
    spin_rate(path, s) -> Float64

Physical spin rate (rad/m) of a built `path` at arc length `s`: `0` where the spin run
holding `s` has no spin, else `τ_authored(m(s))·m'(s)` for the run's authored rate (a
constant, or the named sinusoid of run-local material arc length) at the material
coordinate `m(s)`.

Spin is *material* spin: the preform is rotated as the fiber is drawn, so the pattern is
frozen into the glass. Thermal (`:T_K`) or tension (`:tension`) strain stretches that
glass but creates and destroys no turns, so `∫ τ ds` is invariant over **each piece of
glass**. The governing transformation is the 1-form rule

    τ_physical(s)·ds = τ_authored(m(s))·dm   ⟺   τ_physical(s) = τ_authored(m(s))·m'(s)

With a per-segment strain factor `F_k = L_physical/L_material` the map `m` is piecewise
linear — `m' = 1/F_k` on segment `k`, the table's `spin_dmds` — so evaluating the
authored rate at `m` reproduces that rule exactly. Unstrained, `m` is the run-local arc
length and `m' = 1`.
"""
function spin_rate(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return _path_spin_rate(p, c, sl)
end

"""
    spin_phase(path, s) -> value

Accumulated spin phase (rad) of a built `path` at arc length `s`: the phase at the
start of the spin run holding `s`, continuous along the path, plus `∫ ξ` over the run's
material coordinate from the run start to `s`.
"""
function spin_phase(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return _path_spin_phase(p, c, sl)
end

"""
    position(path, s) -> Vector

Return the global-frame position of a built `path` at arc length `s`.
"""
function position(p::Path, s::Real)
    c, sl = _path_row(p, s)
    ps = p.seg[c]
    return Vector(ps.origin + _local_to_global(ps, position_local(ps.segment, sl)))
end

"""
    tangent(path, s) -> Vector

Return the global-frame unit tangent of a built `path` at arc length `s`.
"""
function tangent(p::Path, s::Real)
    c, sl = _path_row(p, s)
    ps = p.seg[c]
    return Vector(_local_to_global(ps, tangent_local(ps.segment, sl)))
end

"""
    curvature_vector(path, s) -> Vector

Return the global-frame curvature vector `k⃗ = dT̂/ds` (1/m) of a built `path`
at arc length `s`: magnitude `curvature(path, s)`, direction the local center
of curvature. Zero on straight regions and continuous through inflections —
unlike a unit Frenet normal it requires no normalization. Its transported-frame
components are exposed by [`curvature_in_bishop_frame`](@ref).
"""
function curvature_vector(p::Path, s::Real)
    c, sl = _path_row(p, s)
    ps = p.seg[c]
    return Vector(_local_to_global(ps, _curvature_vector_local(ps.segment, sl)))
end

function _bishop_basis(p::Path, s::Real)
    c, sl = _path_row(p, s)
    return _bishop_basis_at(p.seg[c], sl)
end

"""
    bishop_e1(path, s) -> Vector

Return the global-frame transverse unit vector `e1` of the parallel-transported
(Bishop / relatively-parallel) frame of a built `path` at arc length `s`.

The transported frame has zero twist about the tangent (`⟨de1/ds, e2⟩ = 0`): it
is continuous along the whole path — through inflections, straight regions, and
segment joints where the curvature direction jumps. It is anchored at `s = 0`
by the static lab-frame convention of `_initial_frame_from_tangent`. It is
**not** the Frenet–Serret normal; the curvature direction is exposed separately
by [`curvature_vector`](@ref).
"""
bishop_e1(p::Path, s::Real) = Vector(_bishop_basis(p, s).bishop_e1)

"""
    bishop_e2(path, s) -> Vector

Return the global-frame transverse unit vector `e2 = T̂ × e1` of the
parallel-transported (Bishop) frame of a built `path` at arc length `s`. See
[`bishop_e1`](@ref).
"""
bishop_e2(p::Path, s::Real) = Vector(_bishop_basis(p, s).bishop_e2)

"""
    bishop_frame(path, s) -> NamedTuple

Return all differential-geometry quantities of a built `path` at arc length
`s` as a `NamedTuple`: `position`, `tangent`, `bishop_e1`, `bishop_e2` (the
parallel-transported pair — see [`bishop_e1`](@ref)), `curvature_vector`,
`curvature`, `geometric_torsion`, and `spin_rate`.
"""
function bishop_frame(p::Path, s::Real)
    basis = _bishop_basis(p, s)
    k⃗ = curvature_vector(p, s)
    κ = curvature(p, s)
    τ = geometric_torsion(p, s)
    m = spin_rate(p, s)
    return (; position = position(p, s), tangent = Vector(basis.tangent),
              bishop_e1 = Vector(basis.bishop_e1), bishop_e2 = Vector(basis.bishop_e2),
              curvature_vector = k⃗, curvature = κ, geometric_torsion = τ,
              spin_rate = m)
end

"""
    curvature_in_bishop_frame(path, s) -> NamedTuple

Resolve the curvature vector of a built `path` at arc length `s` into the
transported (Bishop) frame. Returns `(kx, ky, k2)`, where `kx`/`ky` are the
components of `curvature_vector(path, s)` along `bishop_e1`/`bishop_e2` and
`k2 = kx^2 + ky^2`. The magnitude `k2` lets diagnostics recover the bend radius
`1 / sqrt(k2)`.

This deliberately avoids the Frenet normal: it stays well behaved on nearly
straight sections (where the Frenet normal is undefined), and curvature-direction
jumps at segment joints are handled by path breakpoints rather than here.
Conditional-free, so MCM `Particles` propagate.
"""
function curvature_in_bishop_frame(path::Path, s::Real)
    k_vec = curvature_vector(path, s)
    basis = _bishop_basis(path, s)
    e1 = basis.bishop_e1
    e2 = basis.bishop_e2
    kx = k_vec[1] * e1[1] + k_vec[2] * e1[2] + k_vec[3] * e1[3]
    ky = k_vec[1] * e2[1] + k_vec[2] * e2[2] + k_vec[3] * e2[3]
    return (kx = kx, ky = ky, k2 = kx * kx + ky * ky)
end

"""
    start_point(path) -> Vector

Return the global-frame position at a built `path`'s start (`s = 0`).
"""
start_point(p::Path)   = position(p, 0.0)

"""
    end_point(path) -> Vector

Return the global-frame position at a built `path`'s end (`s = arc_length(path)`).
"""
end_point(p::Path)     = position(p, s_end(p))

"""
    start_tangent(path) -> Vector

Return the global-frame unit tangent at a built `path`'s start (`s = 0`).
"""
start_tangent(p::Path) = tangent(p, 0.0)

"""
    end_tangent(path) -> Vector

Return the global-frame unit tangent at a built `path`'s end (`s = arc_length(path)`).
"""
end_tangent(p::Path)   = tangent(p, s_end(p))

"""
    total_spin(path; s_start = 0.0, s_end = s_end(path)) → Float64

Integrated spin ``∫ τ(s) \\, ds`` over `[s_start, s_end]`, run by run: each spin run
overlapping the window contributes its authored rate integrated between the material
coordinates of the window's ends within that run (the change of variables that conserves
turns under strain; see [`spin_rate`](@ref)). Both endpoints must lie in
`[0, s_end(path)]`.
"""
function total_spin(
    p::Path;
    s_start::Real = 0.0,
    s_end::Real   = s_end(p),
)
    s_lo = Float64(s_start)
    s_hi = Float64(s_end)
    s_lo > s_hi && throw(ArgumentError(
        "total_spin: require s_start ≤ s_end; got s_start=$(s_lo), s_end=$(s_hi)"))
    L = arc_length(p)
    # Same domain admission as the routing, so an endpoint that reached here through
    # a different running sum is not rejected over a few ulps.
    (-_ARC_DOMAIN_TOL <= s_lo && s_hi <= L + _ARC_DOMAIN_TOL) || throw(ArgumentError(
        "total_spin: require 0 ≤ s ≤ s_end(path) for both endpoints; " *
        "got [$(s_lo), $(s_hi)] m vs path domain [0.0, $(L)] m"))
    s_lo == s_hi && return 0.0
    c_lo, sl_lo = _path_row(p, s_lo)
    c_hi, sl_hi = _path_row(p, s_hi)
    total = 0.0
    c = c_lo
    m_a = p.spin_material0[c_lo] + p.spin_dmds[c_lo] * sl_lo
    while true
        # The last row of this run inside the window.
        c_last = c
        while c_last < c_hi && p.spin_run[c_last + 1] == p.spin_run[c]
            c_last += 1
        end
        m_b = c_last == c_hi ?
            p.spin_material0[c_hi] + p.spin_dmds[c_hi] * sl_hi :
            p.spin_material0[c_last] + p.spin_dmds[c_last] * p.L0[c_last]
        total += _integrate_rate(p.spin_rate[c], m_a, m_b)
        c_last == c_hi && return total
        c = c_last + 1
        m_a = p.spin_material0[c]                # 0.0: a run starts at material 0
    end
end

# -----------------------------------------------------------------------
# Backend-agnostic introspection queries
# -----------------------------------------------------------------------
# Flat sample arrays, segment-boundary positions, and the arc-length intervals
# a `Nickname` covers. These carry no plotting content of their own — they are
# consumed by whichever presentation layer wants them (today: the Plots.jl
# recipes in `ext/PlotsRecipesExt.jl`).

"""
    _expand(ps::PathSample) → NamedTuple

Unpack a `PathSample` into flat named arrays: `s, x, y, z, tx, ty, tz, e1x,
e1y, e1z, e2x, e2y, e2z, kappa, tau_geom, tau_spin`.
"""
function _expand(ps::PathSample)
    s        = [smpl.s                 for smpl in ps.samples]
    x        = [smpl.position[1]       for smpl in ps.samples]
    y        = [smpl.position[2]       for smpl in ps.samples]
    z        = [smpl.position[3]       for smpl in ps.samples]
    tx       = [smpl.tangent[1]        for smpl in ps.samples]
    ty       = [smpl.tangent[2]        for smpl in ps.samples]
    tz       = [smpl.tangent[3]        for smpl in ps.samples]
    e1x      = [smpl.bishop_e1[1]      for smpl in ps.samples]
    e1y      = [smpl.bishop_e1[2]      for smpl in ps.samples]
    e1z      = [smpl.bishop_e1[3]      for smpl in ps.samples]
    e2x      = [smpl.bishop_e2[1]      for smpl in ps.samples]
    e2y      = [smpl.bishop_e2[2]      for smpl in ps.samples]
    e2z      = [smpl.bishop_e2[3]      for smpl in ps.samples]
    kappa    = [smpl.curvature         for smpl in ps.samples]
    tau_geom = [smpl.geometric_torsion for smpl in ps.samples]
    tau_spin = [smpl.spin_rate         for smpl in ps.samples]
    return (; s, x, y, z, tx, ty, tz, e1x, e1y, e1z, e2x, e2y, e2z,
              kappa, tau_geom, tau_spin)
end

"""
    _collect_segment_boundaries(path, s1f, s2f) → NamedTuple

Positions `(seg_bx, seg_by, seg_bz)` of every effective arc-length join between
authored segments of `path` that falls within `[s1f, s2f]`.
"""
function _collect_segment_boundaries(path::Path, s1f::Float64, s2f::Float64)
    seg_bx = Float64[]; seg_by = Float64[]; seg_bz = Float64[]
    for c in eachindex(path.seg)
        c == firstindex(path.seg) && continue   # the path start is not a join
        sj = path.u0[c]
        (sj < s1f || sj > s2f) && continue
        p = position(path, sj)
        push!(seg_bx, p[1]); push!(seg_by, p[2]); push!(seg_bz, p[3])
    end
    return (; seg_bx, seg_by, seg_bz)
end

"""
    _segment_nickname_intervals(path) → Vector{NamedTuple}

Every placed segment of `path`, in global arc-length order, as
`(s_lo, s_hi, nickname)`. `nickname` is `""` for a segment
carrying no `Nickname` meta. The intervals cover `[0, s_end(path)]` without
gaps, so every arc length maps to exactly one entry.
"""
function _segment_nickname_intervals(path::Path)
    out = NamedTuple[]
    for c in eachindex(path.seg)
        seg = path.seg[c].segment
        s_lo = path.u0[c]
        s_hi = s_lo + Float64(arc_length(seg))
        nick = segment_nickname(seg)
        push!(out, (s_lo = s_lo, s_hi = s_hi, nickname = isnothing(nick) ? "" : nick))
    end
    return out
end

"""
    scale_m(segment)

Minimum radius of curvature in meters for a realized segment; `Inf` for a
straight or point segment. A resolved connector returns its `min_bend_radius`, the
radius of each of its arcs, or `Inf` when it has no arc.
"""
scale_m(::StraightSegment) = Inf
scale_m(seg::BendSegment) = seg.radius
scale_m(seg::CatenarySegment) = seg.a
scale_m(seg::HelixSegment) = inv(curvature(seg, 0.0))
scale_m(::RotatorSegment) = Inf
scale_m(::_EmptyLabConnector) = Inf
scale_m(seg::Union{JumpTo,_LabFrameConnectorSpec}) =
    _unresolved_connector_error(seg)

"""
    breakpoints_interior(segment)

Sorted, unique locations strictly inside a realized segment, in meters, where its
curvature or torsion jumps. For a resolved connector, they are the joints between its arcs
and straights. Every lane of an ensemble carries its own.
"""
breakpoints_interior(::StraightSegment) = Float64[]
breakpoints_interior(::BendSegment) = Float64[]
breakpoints_interior(::CatenarySegment) = Float64[]
breakpoints_interior(::HelixSegment) = Float64[]
breakpoints_interior(::RotatorSegment) = Float64[]
breakpoints_interior(::_EmptyLabConnector) = Float64[]
breakpoints_interior(seg::Union{JumpTo,_LabFrameConnectorSpec}) =
    _unresolved_connector_error(seg)

"""
    breakpoints_resolution(segment)

Sorted, unique locations strictly inside a realized segment, in meters, that bound the
length of a propagation step where the curvature varies smoothly but quickly. The
generator is continuous across them. An ensemble takes them from its nominal fiber alone.

For a catenary of length `L` and parameter `a`, they are its vertex and the points at
`a·2^k` on either side of it, `k = 0, 1, …`, inside the segment: `2⌈log₂(L/2a)⌉ + 1`
points for `L > 2a`. The curvature ``κ = a/(a^2 + u^2)`` at a distance `u` from the vertex
varies on the length ``(a^2 + u^2)/2u ≥ \\max(a, u/2)``, so no interval between these points
is longer than twice that length, and ``κ`` changes across one by less than a factor of 4.
"""
breakpoints_resolution(::StraightSegment) = Float64[]
breakpoints_resolution(::BendSegment) = Float64[]
breakpoints_resolution(::HelixSegment) = Float64[]
breakpoints_resolution(::RotatorSegment) = Float64[]
breakpoints_resolution(::_EmptyLabConnector) = Float64[]
breakpoints_resolution(seg::Union{JumpTo,_LabFrameConnectorSpec}) =
    _unresolved_connector_error(seg)
function breakpoints_resolution(seg::CatenarySegment)
    h = seg.length / 2
    points = [h]
    offset = seg.a
    while offset < h
        push!(points, h - offset, h + offset)
        offset *= 2
    end
    return sort!(points)
end

# A spin quarter period closer than this fraction of a quarter period to a discontinuity
# of its segment, the segment edges included, merges into the discontinuity. The
# generator is smooth across a quarter period, which only limits the step, and the merge
# lengthens one interval to at most 1 + 1e-6 quarter periods. A quarter period kept lies
# at least 1e-6 quarter periods from every discontinuity, above the step floor
# `h_min = 1e-12` m of the default `SolverParams` for any quarter period above 1e-6 m, so
# no interval it bounds is too short to step. Arbitrary between those two bounds.
const _SPIN_QUARTER_MERGE_FRACTION = 1e-6

# The features every lane of an ensemble carries, in one segment's physical arc
# coordinates: its discontinuities and its spin's quarter periods.
function _segment_feature_positions(path::Path, c::Int)
    segment = path.seg[c].segment
    points = breakpoints_interior(segment)
    rate = path.spin_rate[c]
    if rate isa _SinusoidalSpinRate && path.L0[c] > 0 &&
           !iszero(rate.wavenumber)
        m0 = path.spin_material0[c]
        m1 = m0 + path.spin_dmds[c] * path.L0[c]
        step = π / 2
        quarter = step / abs(rate.wavenumber * path.spin_dmds[c])
        merge_distance = _SPIN_QUARTER_MERGE_FRACTION * quarter
        discontinuities = vcat(0.0, points, path.L0[c])
        angle0 = rate.wavenumber * m0 + rate.phase
        angle1 = rate.wavenumber * m1 + rate.phase
        first_index = floor(Int, min(angle0, angle1) / step) + 1
        last_index = ceil(Int, max(angle0, angle1) / step) - 1
        for k in first_index:last_index
            material_s = (k * step - rate.phase) / rate.wavenumber
            m0 < material_s < m1 || continue
            s = (material_s - m0) / path.spin_dmds[c]
            any(d -> abs(s - d) < merge_distance, discontinuities) && continue
            push!(points, s)
        end
    end
    all(s -> 0 < s < path.L0[c], points) || throw(ArgumentError(
        "segment $c supplied a feature outside its interior"))
    return sort!(unique!(points))
end

# One segment's resolution limits in its physical arc coordinates.
function _segment_resolution_positions(path::Path, c::Int)
    points = breakpoints_resolution(path.seg[c].segment)
    all(s -> 0 < s < path.L0[c], points) || throw(ArgumentError(
        "segment $c supplied a resolution limit outside its interior"))
    return points
end

# Every feature of `path` in physical path coordinates, with boundaries. `features`, when
# given, holds each row's `_segment_feature_positions`.
function _physical_feature_breakpoints(path::Path, features = nothing)
    points = breakpoints(path)
    for c in eachindex(path.seg)
        positions = features === nothing ? _segment_feature_positions(path, c) : features[c]
        for local_s in positions
            push!(points, path.u0[c] + local_s)
        end
        for local_s in _segment_resolution_positions(path, c)
            push!(points, path.u0[c] + local_s)
        end
    end
    return sort!(unique!(points))
end

# The arc–straight–arc connector segment holds a built `Path` of its pieces, so it is
# defined after `Path`, `build` and the per-segment methods it delegates to.
include(joinpath(@__DIR__, "path-geometry-connector-arc.jl"))
