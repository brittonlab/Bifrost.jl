# The arc–straight–arc connector as a path segment. Its pieces (arcs of one radius,
# straights, and an optional expansion joint) are an inner `Path` of `BendSegment` and
# `StraightSegment` rows whose global coordinates are the connector's local frame, and
# every segment query delegates to that inner path. The geometry comes from
# path-geometry-connector-solve.jl.

# A piece with less turning angle (rad) or less length (m) than this is left out. A
# dropped straight moves the connector's end by its length, and a dropped arc by about
# its arc length R·θ, so the end moves by less than 2R·1e-12 in all. That is inside the
# solve's closure budget of 1e-9·|Δ| for a chord longer than about 2R·1e-3, and outside
# it below: at chord 1e-4 m, R = 0.25 m and a target 3e-17 m off straight ahead, both
# arcs turn 3e-13 rad and the end misses by 1.5e-13 m against a budget of 1e-13 m. Such
# a miss has no physical effect. The threshold is arbitrary, dominated by that budget.
const _CONNECTOR_PIECE_MIN = 1e-12

"""
    _ArcConnector

A resolved arc–straight–arc connector: an arc of radius `min_bend_radius`, a straight
and a second arc of the same radius, with an optional expansion joint of three arcs
(+φ, −2φ, +φ) in the middle of the straight.

`path` holds the pieces as a built [`Path`](@ref) whose coordinates are the connector's
local frame: it starts at the origin heading along local `+z`, with transported `e1`
along local `+x`. `rows` is the `_RowTable` of `path`, built with it, through which the
queries reach each piece with its concrete type. `twist` is the mechanical-twist rate (see [`TwistRate`](@ref)), `meta`
the per-segment annotation bag, and `joint_angle` the realized joint angle φ in radians
(`0.0` without a joint).

The frame the connector hands to the next segment, through `_end_frame_local`, is its
entry `x̂` parallel-transported along the pieces, so the following segment's
`axis_angle` is measured from that transported direction.
"""
struct _ArcConnector{W<:TwistRate,R<:_RowTable} <: AbstractPathSegment
    path::Path
    rows::R
    twist::W
    meta::_ReadOnlyVector{AbstractMeta}
    min_bend_radius::Float64
    joint_angle::Float64
end

# The construction frame (N, B, T) and the transported e1 while the pieces are laid out,
# starting from (x̂, ŷ, ẑ) and x̂, as `build` will chain them.
const _ARC_CONNECTOR_FRAME0 = (N = SVector(1.0, 0.0, 0.0), B = SVector(0.0, 1.0, 0.0),
                               T = SVector(0.0, 0.0, 1.0), e1 = SVector(1.0, 0.0, 0.0))

# Append an arc turning θ toward the unit inward normal n ⟂ T, and advance the frame. In
# a bend's local frame, axis_angle ψ places n at cos ψ·N + sin ψ·B. Its end frame is
# T' = cos θ·T + sin θ·n, N' = cos θ·n − sin θ·T, B' = T × n, and transport rotates e1
# about the binormal T × n by θ.
function _arc_connector_bend!(pb, F, R, θ, n)
    θ < _CONNECTOR_PIECE_MIN && return F
    bend!(pb; radius = R, angle = θ, axis_angle = atan(dot(n, F.B), dot(n, F.N)))
    b = cross(F.T, n)
    return (N = cos(θ) * n - sin(θ) * F.T, B = b, T = cos(θ) * F.T + sin(θ) * n,
            e1 = _rotate_about_unit_axis(F.e1, b, θ))
end

function _arc_connector_straight!(pb, L)
    L < _CONNECTOR_PIECE_MIN || straight!(pb; length = L)
    return pb
end

# Guard, relative to S: a requested length S this close to an end of the joint's range is
# taken as that end. The connector's length is summed over its pieces in a different order
# from the solve's R(θ1 + θ2) + L, so a length read back from a built connector can fall
# an ulp outside the range it came from.
const _CONNECTOR_LENGTH_GUARD = 1e-12

function _arc_connector_snap_length(S, length_closed, straight, R)
    lo, hi, _ = _connector_joint_range(length_closed, straight, R)
    g = _CONNECTOR_LENGTH_GUARD * abs(S)
    lo - g <= S < lo && return lo
    hi < S <= hi + g && return hi
    return S
end

# The joint angle at which the connector is S long, for S within the joint's range. At
# the top of the range it is the largest angle, 90° or the angle at which the joint fills
# the straight; S − length_closed can exceed that angle's added length there by rounding.
function _arc_connector_joint_angle(S, length_closed, straight, R)
    _, _, fit_limited = _connector_joint_range(length_closed, straight, R)
    φmax = fit_limited ? asin(straight / (4R)) : π / 2
    δ = S - length_closed
    δ >= _connector_joint_length(φmax, R) && return φmax
    return _connector_joint_angle(δ, R)
end

"""
    _build_arc_connector(p1_local, t_hat_out; min_bend_radius, joint_angle = nothing,
                         length = nothing, twist = nothing, meta = AbstractMeta[])

Build the `_ArcConnector` of bend radius `min_bend_radius` (m) from the origin,
heading along local `+z`, to the local point `p1_local` (m), arriving along the unit
local tangent `t_hat_out`. With `t_hat_out = nothing`, it is one arc followed by a
straight that arrives along itself. The pieces solve `_connector_solve`, which throws
[`ConnectorInfeasibleError`](@ref) when no connector of that radius exists.

`joint_angle = φ0`, with ``0 < φ_0 ≤ π/2``, adds an expansion joint at angle `φ0` in the
middle of the straight, bulging toward the transported `x̂`. With `length = S` as well,
the joint angle is solved instead so that the connector's arc length is `S` (m); `φ0`
then only states that the joint exists, and the joint may close to zero. A joint that
cannot reach `S`, or that is wider than the straight, throws
[`ConnectorJointError`](@ref). Throws `ArgumentError` for `joint_angle` outside
``(0, π/2]``, or for `length` without `joint_angle`.
"""
function _build_arc_connector(p1_local, t_hat_out; min_bend_radius,
                              joint_angle = nothing, length = nothing, twist = nothing,
                              meta = AbstractMeta[])
    S = length
    joint_angle === nothing || 0 < joint_angle <= π / 2 || throw(ArgumentError(
        "connector: joint_angle $joint_angle rad must lie in (0, π/2]"))
    S === nothing || joint_angle !== nothing || throw(ArgumentError(
        "connector: length = $S m needs an expansion joint (joint_angle)"))
    R = min_bend_radius
    sol = _connector_solve(p1_local, SVector(0.0, 0.0, 1.0), t_hat_out, R)
    φ = 0.0
    if joint_angle !== nothing
        S_joint = S === nothing ? sol.length + _connector_joint_length(joint_angle, R) :
                  _arc_connector_snap_length(S, sol.length, sol.L, R)
        err = _connector_joint_error(S_joint, sol.length, sol.L, R)
        err === nothing || throw(err)
        φ = S === nothing ? Float64(joint_angle) :
            _arc_connector_joint_angle(S_joint, sol.length, sol.L, R)
    end
    pb = PathBuilder()
    F = _arc_connector_bend!(pb, _ARC_CONNECTOR_FRAME0, R, sol.θ1, sol.n1)
    if φ < _CONNECTOR_PIECE_MIN
        _arc_connector_straight!(pb, sol.L)
    else
        half = (sol.L - _connector_joint_extent(φ, R)) / 2
        _arc_connector_straight!(pb, half)
        F = _arc_connector_bend!(pb, F, R, φ, F.e1)
        F = _arc_connector_bend!(pb, F, R, 2φ, -F.N)
        F = _arc_connector_bend!(pb, F, R, φ, -F.N)
        _arc_connector_straight!(pb, half)
    end
    _arc_connector_bend!(pb, F, R, sol.θ2, sol.n2)
    path = build(pb)
    return _ArcConnector(path, _RowTable(path), twist, _meta_read_only(meta),
                         Float64(R), φ)
end

function Base.show(io::IO, seg::_ArcConnector)
    parts = Any[]
    label = segment_nickname(seg)
    isnothing(label) || push!(parts, repr(label))
    push!(parts, string("L=", _bifrost_round(arc_length(seg)), " m"))
    push!(parts, string("R=", _bifrost_round(seg.min_bend_radius), " m"))
    seg.joint_angle == 0 || push!(parts, string("φ=", _bifrost_round(seg.joint_angle),
                                                " rad"))
    meta_str = _bifrost_meta_token(io, seg)
    isnothing(meta_str) || push!(parts, meta_str)
    _bifrost_show_compact(io, "ArcConnector", parts)
end

function Base.show(io::IO, ::MIME"text/plain", seg::_ArcConnector)
    rows = (
        ("pieces", _bifrost_list_compact([ps.segment for ps in seg.path.seg])),
        ("min_bend_radius_m", _bifrost_round(seg.min_bend_radius)),
        ("joint_angle", string(_bifrost_round(seg.joint_angle), " rad")),
        ("twist", isnothing(seg.twist) ? "nothing" :
                                        string(_bifrost_round(seg.twist), " rad/m")),
        ("meta", _bifrost_list_compact(seg.meta)),
        ("arc_length_m", _bifrost_round(arc_length(seg))),
    )
    _bifrost_show_full(io, "ArcConnector", rows)
end

# Apply `f(ps, sl, args...)` to the inner row holding local arc length s, concretely
# typed, with `sl` the arc length within it. `f::F` makes Julia specialize on `f`, which
# this method only hands on.
function _arc_connector_with_row(f::F, seg::_ArcConnector, s, args...) where {F}
    c, sl = _path_row(seg.path, s)
    return _with_row(f, seg.rows, c, sl, args...)
end

arc_length(seg::_ArcConnector) = s_end(seg.path)
_arc_connector_curvature(ps, sl) = curvature(ps.segment, sl)
curvature(seg::_ArcConnector, s) = _arc_connector_with_row(_arc_connector_curvature, seg, s)
geometric_torsion(::_ArcConnector, _) = 0.0

# ∫ κ² ds (1/m), summed over the pieces, each of constant curvature: Σ θᵢ/R over the arcs.
_curvature_squared_integral(seg::_ArcConnector) =
    sum(c -> curvature(seg.path.seg[c].segment, 0.0)^2 * seg.path.L0[c],
        eachindex(seg.path.seg))

_arc_connector_position(ps, sl) =
    ps.origin + _local_to_global(ps, position_local(ps.segment, sl))
position_local(seg::_ArcConnector, s) = _arc_connector_with_row(_arc_connector_position, seg, s)

_arc_connector_tangent(ps, sl) = _local_to_global(ps, tangent_local(ps.segment, sl))
tangent_local(seg::_ArcConnector, s) = _arc_connector_with_row(_arc_connector_tangent, seg, s)

_arc_connector_curvature_vector(ps, sl) =
    _local_to_global(ps, _curvature_vector_local(ps.segment, sl))
_curvature_vector_local(seg::_ArcConnector, s) =
    _arc_connector_with_row(_arc_connector_curvature_vector, seg, s)

# The inner path's transported pair starts at (x̂, ŷ), so a transverse entry vector
# v = v₁·x̂ + v₂·ŷ is carried to v₁·e1(s) + v₂·e2(s).
function _arc_connector_transport(ps, sl, v)
    basis = _bishop_basis_at(ps, sl)
    return v[1] * basis.bishop_e1 + v[2] * basis.bishop_e2
end
_parallel_transport_local(seg::_ArcConnector, v::AbstractVector, s) =
    _arc_connector_with_row(_arc_connector_transport, seg, s, v)

# The construction axes are the transported pair, so `axis_angle` after the connector is
# measured from the transported entry x̂.
_arc_connector_normal(ps, sl) = _bishop_basis_at(ps, sl).bishop_e1
_arc_connector_binormal(ps, sl) = _bishop_basis_at(ps, sl).bishop_e2
_normal_local(seg::_ArcConnector, s) = _arc_connector_with_row(_arc_connector_normal, seg, s)
_binormal_local(seg::_ArcConnector, s) =
    _arc_connector_with_row(_arc_connector_binormal, seg, s)

end_position_local(seg::_ArcConnector) = position_local(seg, arc_length(seg))

function _arc_connector_end_frame(ps, sl)
    basis = _bishop_basis_at(ps, sl)
    return (basis.tangent, basis.bishop_e1, basis.bishop_e2)
end
_end_frame_local(seg::_ArcConnector) =
    _arc_connector_with_row(_arc_connector_end_frame, seg, arc_length(seg))

scale_m(seg::_ArcConnector) =
    any(ps -> ps.segment isa BendSegment, seg.path.seg) ? seg.min_bend_radius : Inf

breakpoints_interior(seg::_ArcConnector) =
    sort!(unique!(filter(s -> 0 < s < arc_length(seg), seg.path.u0[2:end])))
breakpoints_resolution(::_ArcConnector) = Float64[]

_segment_total_angle(seg::_ArcConnector) =
    sum(ps -> _segment_total_angle(ps.segment), seg.path.seg)
