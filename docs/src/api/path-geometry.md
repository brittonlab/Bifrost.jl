# [Paths](@id path-geometry-api)

```@meta
CurrentModule = Bifrost
```

The module `Bifrost.PathGeometry` provides the segments and connectors used to author a
path, the meta attached to its segments, and the geometry of a built [`Path`](@ref).
A solved [`Fiber`](@ref) holds its built path in `fiber.path`.

## Authoring

Use a [`PathModel`](@ref) to specify the route of a fiber. To build the geometry
directly, append segments to a [`PathBuilder`](@ref) and call [`build`](@ref). On a
builder, [`spin!`](@ref) sets the material spin for the segments appended next.

```@docs
PathModel
PathBuilder
spin!(::PathBuilder)
build(::PathBuilder)
```

### Segments and connectors

The calls below accept a `PathModel`. All except [`labframe!`](@ref) also accept a
`PathBuilder` and use the same segment parameters.

| Call | Appends |
| :--- | :--- |
| [`bend!`](@ref) | a circular arc |
| [`catenary!`](@ref) | a catenary |
| [`helix!`](@ref) | a helix |
| [`jumpto!`](@ref) | a connector to a point in the lab |
| [`labframe!`](@ref) | a connector to the lab's output port |
| [`rotator!`](@ref) | a rotation of the polarization, with no length |
| [`straight!`](@ref) | a straight segment |

For these four segment shapes, [Meta](@ref path-segment-meta) can modify the following
properties. [`TwistRate`](@ref) describes the mechanical twist supplied to a segment.

| Segment | Properties |
| :--- | :--- |
| Bend | `:radius`, `:angle`, `:axis_angle`, `:twist` |
| Catenary | `:a`, `:length`, `:axis_angle`, `:twist` |
| Helix | `:radius`, `:pitch`, `:turns`, `:axis_angle`, `:twist` |
| Straight | `:length`, `:twist` |

```@docs
AbstractPathSegment
bend!(::PathBuilder)
BendSegment
catenary!(::PathBuilder)
CatenarySegment
helix!(::PathBuilder)
HelixSegment
jumpto!(::PathBuilder)
JumpTo
labframe!(::PathModel)
rotator!(::PathBuilder, ::PolOperator)
RotatorSegment
straight!(::PathBuilder)
StraightSegment
TwistRate
```

## [Meta](@id path-segment-meta)

A segment takes a list of meta through its `meta` keyword.

| Meta | Meaning |
| :--- | :--- |
| `Nickname(label)` | A name for the segment. |
| `MetaAdd(:name, value)` | Adds `value` to the named property. |
| `MetaMul(:name, factor)` | Multiplies the named property by `factor`. |
| `MetaAdd(:T_K, shift)` | Shifts the temperature from the fiber's `T_ref_K`, in kelvin. |
| `MetaAdd(:tension, force)` | Puts the segment under axial tension, in newtons. |

- For a given property, multiply its value by every matching `MetaMul` factor, then add
  every matching `MetaAdd` value.
- Temperature shifts and tension take `MetaAdd` only. A `MetaMul` on either stops
  [`solve`](@ref solve(::FiberModel)) with an error.
- To apply meta to the twist of a straight, bend, catenary, or helix, supply an initial
  `twist`, which may be zero. Omitting it raises a [`BuildSiteError`](@ref) when the
  fiber is realized. Geometry carries meta on unrecognized properties through to the
  consuming layer.
- A [`jumpto!`](@ref) connector in a fiber accepts `Nickname`, `MetaAdd(:T_K, …)`,
  and `MetaAdd(:tension, …)`. [`labframe!`](@ref) takes no `meta` keyword.

```@docs
AbstractMeta
MetaAdd
meta_combine(::Any, ::AbstractVector{<:AbstractMeta}, ::Symbol)
MetaMul
Nickname
segment_meta(::AbstractPathSegment)
segment_nickname(::Any)
```

## Inspection

### Built path

A [`Path`](@ref) contains its segments in their placed positions. Path queries use arc
length from the start of the whole path. Use [`local_segment`](@ref) to retrieve the
segment at that position, then [`segment_meta`](@ref) to inspect its meta.

```@docs
Path
PlacedSegment
arc_length(::Path)
bishop_e1(::Path, ::Real)
bishop_e2(::Path, ::Real)
bishop_frame(::Path, ::Real)
bounding_box(::Path)
cartesian_distance(::Path, ::Real, ::Real)
curvature(::Path, ::Real)
curvature_in_bishop_frame(::Path, ::Real)
curvature_vector(::Path, ::Real)
geometric_torsion(::Path, ::Real)
local_segment(::Path, ::Real)
path_length(::Path)
Base.position(::Path, ::Real)
spin_phase(::Path, ::Real)
spin_rate(::Path, ::Real)
tangent(::Path, ::Real)
total_spin(::Path)
total_torsion(::Path)
total_turning_angle(::Path)
twist_phase(::Path, ::Real)
twist_rate(::Path, ::Real)
writhe(::Path)
```

### Segments

Geometry queries use the segment's own arc-length coordinate. Positions and tangents are
in its local frame. For the boundaries of placed segments, see
[Breakpoints](@ref path-api-breakpoints).

```@docs
arc_length(::StraightSegment)
curvature(::StraightSegment, ::Any)
end_position_local(::StraightSegment)
geometric_torsion(::StraightSegment, ::Any)
position_local(::StraightSegment, ::Any)
scale_m(::StraightSegment)
segment_label(::AbstractPathSegment, ::Integer)
```

```@docs; canonical=false
segment_meta(::AbstractPathSegment)
segment_nickname(::Any)
```

```@docs
tangent_local(::StraightSegment, ::Any)
twist_rate(::AbstractPathSegment, ::Any)
```

### [Breakpoints](@id path-api-breakpoints)

```@docs
breakpoints(::Path)
breakpoints_interior(::StraightSegment)
breakpoints_resolution(::StraightSegment)
normalize_breakpoints(::AbstractVector{<:Real})
path_segment_breakpoints(::Path)
```

#### Arc-length tolerances for segment implementers

```@docs
PathGeometry._ARC_BOUNDARY_TOL
PathGeometry._ARC_DOMAIN_TOL
```

### Endpoints

```@docs
end_point(::Path)
end_tangent(::Path)
s_end(::Path)
start_point(::Path)
start_tangent(::Path)
```

### Sampling

[`sample`](@ref) and [`sample_uniform`](@ref) return frames. [`sample_path`](@ref)
returns a [`PathSample`](@ref) containing individual [`Sample`](@ref) records.

```@docs
sample(::Path, ::Any)
sample_uniform(::Path)
sample_path(::Path, ::Real, ::Real)
PathSample
Sample
```

## Errors

```@docs
BuildSiteError
ConnectorInfeasibleError
ConnectorJointError
PathReadOnlyError
RotatorJonesError
SegmentDomainError
```
