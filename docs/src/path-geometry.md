# [Path geometry](@id theory-path-geometry)

## Lab-port path authoring

`PathModel()` starts at `(0, 0, 0)` with tangent `+x`. Add segments and finish
with `labframe!` to connect the realized path to a global point with tangent `+x`:

```julia
path = PathModel()
straight!(path; length = 1.0)
bend!(path; radius = 1.0, angle = 0.3)
labframe!(path; min_bend_radius = 0.1)
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = Fiber(model)
```

The connector is resolved after material strain and placement, into an arc of
radius `min_bend_radius`, a straight, and a second arc of the same radius. If no
connector of that radius reaches the endpoint, construction fails with an error that
gives the largest radius that would.
Pass `point = (x, y, z)` to choose the global endpoint. Without `point`, Bifrost
uses the point offset by `Bifrost.LAB_OFFSET_DEFAULT`, in meters along the global axes,
from the nominal fiber's pre-connector endpoint; all uncertain realizations share that
point. Two fibers used in one observable must have the same lab-frame endpoint; choose it
explicitly when their nominal paths differ.
`common_mode_phase(fiber; λ_m)` integrates along the physical fiber and is
available even when the path has no terminal lab-frame connector.
The legacy `PathBuilder` route retains its `+z` default.

`scale_m(segment)` gives the minimum radius of curvature (`Inf` for a straight
or point). Two functions give the points inside a segment that a propagation step never
crosses. `breakpoints_interior(segment)` gives the points where the curvature jumps, such
as the joints of a connector. `breakpoints_resolution(segment)` gives points where the
curvature is smooth but changes over a short length, such as those around a catenary's
vertex; they keep a step shorter than that length.

## The sliding (construction) frame

Every segment is expressed in a **local coordinate frame** whose z-axis is the
incoming tangent direction.  When segments are chained, the exit frame of one
segment becomes the entry frame of the next, so tangent continuity is guaranteed
by construction.  There is no need to specify absolute orientations; only the
relative geometry of each segment matters.  This chained frame is internal to
`build`: it interprets each segment's `axis_angle` and the connector boundary
data, and is not exposed by the query API.

A segment's `axis_angle` is measured from the normal of the frame that the previous
segment hands over. A bend, a helix, or a catenary hands over its own end frame, whose
normal points toward that segment's center of curvature; for a helix, that is toward its
axis. So `axis_angle` is relative to the previous segment's plane, and the angles add
along a chain: two full-loop bends with `axis_angle` ``a`` and ``b`` place the second loop
at ``a + b`` from the frame before the first. A straight and a rotator hand over the frame
they received. A connector hands over the frame it received, transported along the
connector. A connector is the exception because a global target sets its shape, and the
curvature left at its end can reverse under a small move of that target, so a frame taken
from its arcs could flip. The end frame of every other segment varies smoothly with that
segment's own inputs.

## The transported (Bishop) frame

The transverse frame returned by `bishop_e1`/`bishop_e2`/`bishop_frame` is the
**parallel-transported (Bishop) pair** (e1, e2 = T̂ × e1):

    de1/ds = −(k⃗ · e1) T̂,        k⃗ ≡ dT̂/ds

It has zero twist about the tangent, is continuous along the whole path —
through straights, inflections, and joints where the curvature direction jumps
— and is the gauge in which the fiber layer expresses every birefringence
axis.  It is anchored at s = 0 by a static lab-frame rule (Gram–Schmidt of the
world axis least aligned with the launch tangent), and `build` transports it
through every segment, connectors included, in one placement loop — so its
continuity holds by construction.  See
[The transverse frame and the birefringence gauge](frame-and-gauge.md) for the
physics.

Scalar fields along the path:

- **Curvature** κ(s): the magnitude of dT̂/ds, in 1/m — how fast the tangent
  direction turns.  A straight segment has κ = 0.  A circular bend of radius R
  has κ = 1/R.  This is the quantity integrated by `total_turning_angle`.  The
  full **curvature vector** k⃗(s) (global coordinates, zero on straights) is
  exposed by `curvature_vector(path, s)`; the bend birefringence axis is its
  projection onto (e1, e2).
- **Geometric torsion** τ_geom(s): the rate at which the osculating plane
  rotates about the tangent, in rad/m.  A planar curve has τ_geom = 0; a helix
  has constant nonzero τ_geom.  This is a **shape diagnostic only** — in the
  transported gauge it never enters polarization propagation.
- **Spin** ξ(s): rate at which the fiber cross-section's frozen-in anisotropy
  axes rotate (imparted during draw), in rad/m. A `FiberModel` built from a
  `PathModel` accepts a constant `spin` rate or the named tuple
  `(offset, amplitude, wavenumber, phase)` for
  `offset + amplitude * sin(wavenumber * s + phase)` in reference material
  distance. Each parameter may be uncertain. The legacy `PathBuilder` authors spin
  in `spin!(pb; rate)` runs, each with a rate of the same two forms. Spin is a
  material property; it does not rotate the transported frame.

---

## Integral quantities compared

Three scalar integrals are available.  They measure related but distinct
things:

### `total_turning_angle(path)`

    ∫ κ(s) ds

The integrated curvature κ(s) (defined above), in radians.  Measures how much
the tangent direction T̂ has turned — the "winding" of the path in 3D.
Independent of torsion and spin.  For a closed planar loop this equals 2π.

### `total_torsion(path)`

    ∫ τ_geom(s) ds

The integrated geometric torsion, in radians.  Zero for paths made entirely of
straight segments and circular bends (both have τ_geom = 0).  Nonzero for
helices. Only the continuous torsion of helices is counted: a change of bend
plane at a joint between two bends contributes nothing. This is a property of the
centerline shape alone; it does not depend on the fiber material or applied torques.

### `total_spin(path; s_start, s_end)`

    ∫ ξ(s) ds

The integrated applied material spin, in radians.  Only counts the rates
authored on the fiber model or through the legacy `spin!` runs. Knows nothing
about the geometry of the centerline — a helix without spin contributes zero here.  This is the rotation of the
intrinsic birefringence axes in the transported frame (together with
`twist_phase` for elastic twist).

---

## Quick reference

| Function | Integrand | Shape | Spin |
|---|---|---|---|
| `total_turning_angle` | κ(s) | ✓ | — |
| `total_torsion` | τ_geom(s) | ✓ | — |
| `total_spin` | ξ(s) | — | ✓ |

---

## Example: helix vs. circular loops

A helix with radius R, pitch-parameter h = pitch/(2π), and arc length L has:

    τ_geom = h / (R² + h²)   [constant along the helix]
    total_torsion = τ_geom · L

A sequence of circular `bend!` segments forming a coil has τ_geom = 0
everywhere, so `total_torsion = 0` — even though the fiber winds around in 3D.
In both cases the transported frame (and with it the polarization gauge) never
rotates about the tangent; what differs between the helix and the coil is how
the **curvature direction** moves relative to that frame: continuously at rate
τ_geom inside a helix, and by discrete jumps at the joints of a coil.  Both
enter the optics through the projection of `curvature_vector` onto the frame.
