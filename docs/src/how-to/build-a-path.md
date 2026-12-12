# [How to build a path](@id how-to-build-a-path)

This guide shows how to describe the route of a fiber: how to compose it from segments,
fix where it ends, twist and spin it, label and vary its parts, and read back what was
built. It assumes the objects of [Basic Usage](@ref basic-usage). Every length is in
meters and every angle in radians. Neither unit is checked, so `angle = 360` winds a bend
through 360 radians, some 57 turns, without an error.

```@example path
using Bifrost, Plots
nothing # hide
```

## Compose segments

Start a [`PathModel`](@ref) and append segments in order. Each segment begins where the
last one ended, heading the way the last one ended.

```@example path
path = PathModel()
straight!(path; length = 0.10)
bend!(path; radius = 0.05, angle = π / 2)
helix!(path; radius = 0.03, pitch = 0.02, turns = 2, axis_angle = π / 2)
catenary!(path; a = 0.2, length = 0.3)

model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
plot(fiber)
```

- [`straight!`](@ref) takes a `length`.
- [`bend!`](@ref) takes the `radius` of a circular arc and the `angle` it turns through.
- [`helix!`](@ref) takes a `radius`, a `pitch`, and a number of `turns`.
- [`catenary!`](@ref) takes the catenary parameter `a` and a `length`.

A bend or a helix curves in the direction that `axis_angle` selects. The path starts at
the origin heading along ``+x``. There, an `axis_angle` of 0 curves a bend toward ``+y``,
``\pi/2`` toward ``+z``, ``\pi`` toward ``-y``, and ``-\pi/2`` toward ``-z``. A catenary
curves the opposite way: an `axis_angle` of 0 curves it toward ``-y``.
After a curve, `axis_angle` is measured in the frame that the curve carried forward, so
plot the path to check the direction of each new segment. Give the `angle` of a bend as a
positive number, and to curve the other way, add ``\pi`` to `axis_angle`.

A segment's `length`, `radius`, `turns`, and catenary `a`, and a bend's `angle`, must be
positive, while `pitch` and `axis_angle` take either sign. A value of zero or less raises a
[`SegmentDomainError`](@ref), which names the segment, the field, and the value. For an
uncertain value, each sample is checked as it is realized, and the error names the sample.

A fiber cannot be bent more sharply than a radius of 5 mm. A sharper bend stops
[`solve`](@ref solve(::FiberModel)) with an error that gives the segment and its radius.

## End the path at a known point

A path ends where its last segment ends. To make it end at a chosen point instead, append
a connector, which finds its own route to that point.

**If the Jones matrix is wanted**, end the path with [`labframe!`](@ref). It routes the
fiber to the lab's output port at `point`, where the fiber arrives heading along ``+x``.

```@example path
path = PathModel()
straight!(path; length = 0.10)
bend!(path; radius = 0.05, angle = π / 2)
labframe!(path; point = (0.5, 0.3, 0.0), min_bend_radius = 0.05)

model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
plot(fiber)
```

Without `point`, the port lies 10 m along the global ``+x`` and 2 m along the global ``+y``
from the end of the segments before it, and without `min_bend_radius`, the radius is 0.25 m.

**If the fiber must pass through a point on its way**, use [`jumpto!`](@ref), and continue
with further segments. Give the `point` and, to fix the direction of arrival, the
`incoming_tangent`.

```@example path
path = PathModel()
straight!(path; length = 0.10)
jumpto!(path; point = (0.5, 0.2, 0.0), incoming_tangent = (1.0, 0.0, 0.0),
        min_bend_radius = 0.05)
straight!(path; length = 0.10)

model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
end_point(fiber.path)
```

A connector is an arc of radius `min_bend_radius`, a straight, and a second arc of the
same radius; the default radius is 0.25 m. Its route is found when the model is solved,
because the route depends on where the segments before it end. [Connectors](@ref
theory-connectors) explains how the route is chosen.

### [Choose a target the connector can reach](@id connector-reachable-targets)

A connector can reach a target only if its arcs have room to turn. This rule of thumb
keeps a target within reach: if the line from the start to the target leaves within an
angle ``X`` of the start direction, and the arrival direction is within ``X`` of that
line, with ``X \le 90^\circ``, then a distance of ``4R\sin X`` always works, with ``R`` the
`min_bend_radius`. The limiting case is a sideways lane change, which is two arcs of
opposite sense with no straight between them, each turning through ``2X``.

Beyond ``90^\circ`` the distance needed grows. The error that Bifrost raises for a target
that is too close reports the shortest distance along the same line at which the
connector exists, so a probe measures it. Here the target lies in a direction ``X`` away
from the start direction and the connector must arrive heading the same way as it
left, which needs the largest distance:

```@example path
function shortest_distance(X_deg; R = 0.25)
    X = deg2rad(X_deg)
    probe = PathModel()
    jumpto!(probe; point = 0.05 .* (cos(X), sin(X), 0.0),
            incoming_tangent = (1.0, 0.0, 0.0), min_bend_radius = R)
    try
        solve(FiberModel(probe; cross_section = SMF28(), T_ref_K = 297.15))
    catch error
        return error.cause.chord_min_m / R
    end
end

[(X, round(shortest_distance(X); digits = 2), round(4sind(X); digits = 2))
 for X in (30, 60, 90, 100, 120, 130, 150)]
```

Each row gives the angle ``X`` in degrees, the shortest distance in units of ``R``, and
``4\sin X`` for comparison. Up to ``90^\circ`` the two agree. At ``100^\circ`` the
distance is 4.06 ``R``, at ``120^\circ`` it is 4.62 ``R``, and at ``130^\circ`` it is
5.22 ``R``.

```@example path
X_deg = 5:5:175
plot(X_deg, shortest_distance.(X_deg); label = "shortest distance",
     xlabel = "angle X (degrees)", ylabel = "distance / R", legend = :topleft,
     ylims = (0, 12))
plot!(X_deg[X_deg .<= 90], 4 .* sind.(X_deg[X_deg .<= 90]);
      label = "4 sin X", linestyle = :dash)
```

A target that the path must reach heading back toward the start, a reversal, needs a
sideways offset of at least ``2R`` from the start line, however far away it is.

### Examples of connectors

Each example starts the path with a straight of 0.1 m, so that the connector begins at
(0.1, 0, 0) heading along ``+x``. The helper builds the fiber and returns it. The length
of a connector is the length of the fiber, `path_length(fiber.path)`, less the lengths of
the segments before it. The route does not depend on the cross section or the
temperature, which `solve` requires all the same.

```@example path
function connect(; point, incoming_tangent = nothing, min_bend_radius = 0.25)
    path = PathModel()
    straight!(path; length = 0.10)
    jumpto!(path; point, incoming_tangent, min_bend_radius)
    return solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
end
nothing # hide
```

A lane change arrives heading the way the fiber left, displaced sideways:

```@example path
lane_change = connect(point = (1.0, 0.3, 0.0), incoming_tangent = (1.0, 0.0, 0.0))
path_length(lane_change.path)
```

A quarter turn arrives heading along ``+y``:

```@example path
quarter_turn = connect(point = (1.0, 1.0, 0.0), incoming_tangent = (0.0, 1.0, 0.0))
path_length(quarter_turn.path)
```

A target behind the start is reached by turning around, provided that it lies far enough
to the side:

```@example path
behind = connect(point = (-0.5, 1.5, 0.0), incoming_tangent = (1.0, 0.0, 0.0))
path_length(behind.path)
```

A target out of the plane of the start is reached in three dimensions:

```@example path
out_of_plane = connect(point = (1.5, 0.5, 0.8), incoming_tangent = (1.0, 0.0, 0.0))
path_length(out_of_plane.path)
```

Without an `incoming_tangent`, the connector is one arc and a straight, and arrives along
the straight:

```@example path
one_arc = connect(point = (1.0, 0.8, 0.0))
fiber_breakpoints(one_arc)
```

The breakpoints are the start, the end of the straight of 0.1 m, the end of the arc,
and the target. A connector with two arcs has one more, where its second arc begins. This
plot draws all five connectors:

```@example path
plot(lane_change; label = "lane change")
plot!(quarter_turn; label = "quarter turn")
plot!(behind; label = "target behind")
plot!(out_of_plane; label = "out of plane")
plot!(one_arc; label = "no incoming tangent")
```

The segment after a connector starts from the frame that the connector carried forward,
so its `axis_angle` is measured from that frame.

### Where a labframe! connector ends by default

Without a `point`, [`labframe!`](@ref) places the end 10 m along the global ``+x`` and 2 m
along the global ``+y`` from where the fiber ended before the connector, and the fiber
arrives along ``+x``. Without a `min_bend_radius`, its radius is the default of 0.25 m.
For a fiber that ends along ``+x``, this is a lane change:

```@example path
path = PathModel()
labframe!(path)
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
(path_length(fiber.path), end_point(fiber.path))
```

Two arcs of radius 0.25 m, each turning 0.198 rad, bring the length to 10.1987 m. The
arcs add bend birefringence. To measure it, compare this lead with a straight lead of 10
m by the rotation on the Poincaré sphere between their Jones matrices, for a core that is
circular and for one with an axis ratio of 1.001:

```@example path
function lead_rotation(axis_ratio)
    cross_section = SMF28(; ellipticity_axis_ratio = axis_ratio)
    function jones(point)
        path = PathModel()
        labframe!(path; point)
        fiber = solve(FiberModel(path; cross_section, T_ref_K = 297.15))
        return solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,))).J
    end
    error = Bifrost.phase_insensitive_error(jones(nothing), jones((10.0, 0.0, 0.0)))
    return 4asin(error / 2sqrt(2))
end

(lead_rotation(1.0), lead_rotation(1.001))
```

The extra 0.2 m of an elliptical core contributes to the second rotation as well. To avoid
the lead, give a `point` straight ahead of the end of the fiber.

The 2 m to the side is what lets a fiber that ends heading along ``-x`` reach the default
point, since a reversal needs an offset of twice the bend radius, 0.5 m by default. Two
fibers that are compared in one observable need the same lab point, so give `point`
whenever their paths differ.

### [When a connector fails](@id connector-fails)

A target that no connector can reach stops [`solve`](@ref solve(::FiberModel)) with a
[`BuildSiteError`](@ref) whose `cause` is a [`ConnectorInfeasibleError`](@ref), named
`Bifrost.PathGeometry.ConnectorInfeasibleError` outside the package. The error reports the
largest radius that would work and the shortest distance along the same line. The smallest
change that builds a path is to give `jumpto!` or `labframe!` a `min_bend_radius` at most
that large, and the error holds the value without rounding:

```@example path
path = PathModel()
straight!(path; length = 0.10)
jumpto!(path; point = (0.4, 0.1, 0.0), incoming_tangent = (-1.0, 0.0, 0.0))
radius_max = try
    solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
catch error
    error.cause.radius_max_m
end
```

A radius of `radius_max` builds the connector. The reversal in this example is not covered
by the rule of thumb above, which assumes that the arrival does not point back at the
start. [Regime of Operation](@ref regime-connector-errors) lists each kind of failure,
with an example and its fix.

## Twist a segment

To twist a segment, give it a `twist`, the rate of mechanical twist in radians per meter.

```@example path
path = PathModel()
straight!(path; length = 1.0, twist = 2π)
labframe!(path; point = (1.0, 0.0, 0.0))

model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)))
solution.J
```

One turn of twist over one meter rotates the polarization by 28°, as the rotation matrix
shows. The rate is constant on a segment. For a twist that varies along the fiber, use
several segments, each with its own rate.

## Spin the fiber

Spin is the rotation of the core's axes that is frozen into a fiber when it is drawn. It
belongs to the fiber as a whole, so give it to the [`FiberModel`](@ref), as a rate in
radians per meter.

```@example path
path = PathModel()
straight!(path; length = 2.0)
cross_section = SMF28(; ellipticity_axis_ratio = 1.01)

unspun = solve(FiberModel(path; cross_section = cross_section, T_ref_K = 297.15))
spun = solve(FiberModel(path; cross_section = cross_section, T_ref_K = 297.15,
                        spin = 2π * 2))

unspun_dgd = solve(PropagationProblem(unspun, 1550e-9; quantities = (:dgd,))).dgd
spun_dgd = solve(PropagationProblem(spun, 1550e-9; quantities = (:dgd,))).dgd
(unspun_dgd, spun_dgd)
```

Spin acts only on a core that is not circular, so the cross section here has an axis ratio
of 1.01. Two turns per meter cut the delay of this fiber from 5.2 fs to 0.3 fs. For a
spin rate that varies sinusoidally along the fiber, give `spin` the four values
`(offset = …, amplitude = …, wavenumber = …, phase = …)`, which stand for
`offset + amplitude * sin(wavenumber * s + phase)`: the offset and the amplitude in
radians per meter, the wavenumber in radians per meter of unstrained length `s`, and the
phase
in radians.
[Why fiber is spun](@ref worked-spun) works through the physics.

## Insert a polarization rotation

To model a component that rotates the polarization at one point, such as a wave plate or
a splice between two fibers, append a [`rotator!`](@ref) with the rotation as a Jones
matrix. It adds no length.

```@example path
path = PathModel()
bend!(path; radius = 0.03, angle = 6π)
rotator!(path, Canonical.hwp(π / 8))
bend!(path; radius = 0.03, angle = 6π)

fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
with_rotator_dgd = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,))).dgd
```

Without the rotator, the delays of the two coils, 1.13 fs each, would add to 2.3 fs. The
half-wave plate between them, with its axis at ``\pi/8``, turns the delay of the first
coil through a right angle on the Poincaré sphere, so the two delays add in quadrature
instead, to 1.6 fs. The rotation must be lossless. It may be uncertain, with a different
rotation in each sample of the fiber, as [Draw an uncertain rotation](@ref
uncertain-rotators) shows. The [canonical elements](@ref polarization-math) list the
ready-made rotations.

## Label a segment

To name a segment, give it a [`Nickname`](@ref) in its `meta`. The name appears in error
messages about that segment, and can be read back from the built path.

```@example path
path = PathModel()
straight!(path; length = 0.10, meta = [Nickname("lead-in")])
bend!(path; radius = 0.05, angle = π, meta = [Nickname("U-turn")])

fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
segment_nickname(local_segment(fiber.path, 0.15))
```

[`local_segment`](@ref) returns the segment that holds a given arc length, here 0.15 m
from the start.

## Vary a dimension

To change one dimension of a segment without rewriting the path, attach a
[`MetaAdd`](@ref) or a [`MetaMul`](@ref) to the segment. Each names a property of the
segment, such as its radius, and a value to add to it or to multiply it by.

```@example path
path = PathModel()
straight!(path; length = 0.10)
bend!(path; radius = 0.05, angle = π / 2, meta = [MetaAdd(:radius, 0.02)])
straight!(path; length = 0.10)

fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
end_point(fiber.path)
```

The bend now has a radius of 0.07 m, and everything after it has moved with it. Name a
property that the segment has: a `MetaAdd(:radius, …)` on a straight segment changes nothing
and raises no error, and so does a misspelled name, such as `:Radius` or `:tention`. The
names a segment has are listed on the [Paths](@ref path-geometry-api) page.

**If the value is uncertain**, the path differs from sample to sample. End the path with a
connector to hold its far end at one point for every sample.

```@example path
using Distributions
using Random; Random.seed!(1) # hide

group = ParticleGroup()
newparticle!(group, "error in the bend angle", Normal(0.0, 0.1))
draw, angle_error = solve(group; nsamples = 100)

path = PathModel()
straight!(path; length = 0.10)
bend!(path; radius = 0.05, angle = π / 2, meta = [MetaAdd(:angle, angle_error)])
straight!(path; length = 0.10)
labframe!(path; point = (0.6, 0.3, 0.0), min_bend_radius = 0.05)

model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
plot(model; particles = :swarm)
```

Each gray line is one sample. The bend and the straight after it differ from sample to
sample, and the connector takes a different route for each so that all of them arrive at
the same port. [How to make inputs uncertain](@ref how-to-make-inputs-uncertain) covers
the declaration of uncertain values.

## Set the temperature or the tension of a segment

A segment is at the fiber's temperature, `T_ref_K`, and under no tension, unless its
`meta` says otherwise.

- **To shift the temperature of a segment**, attach `MetaAdd(:T_K, shift)`, with the shift
  in kelvin.
- **To put a segment under tension**, attach `MetaAdd(:tension, force)`, with the force in
  newtons.

```@example path
path = PathModel()
bend!(path; radius = 0.05, angle = 2π, meta = [MetaAdd(:tension, 1.0)])

fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
tensioned_dgd = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,))).dgd
```

```@example path
(temperature(fiber, 0.1), tension(fiber, 0.1))
```

A tension of 1 N on this loop raises its delay from 0.23 fs to 0.95 fs. Both a
temperature shift and a tension also change the length of the segment, by thermal
expansion and by elastic stretch. [`temperature`](@ref) and [`tension`](@ref) read back,
in kelvin and in newtons, the temperature and the tension of a solved fiber at an arc
length, here 0.1 m into the loop.

A strained segment changes length, and a connector has a fixed target, so the length of
the connector has to change in compensation. Any `:T_K` or `:tension` meta, even a shift of
zero, gives every connector in the path an expansion joint, which adds 0.0236 m to each
connector at the defaults. [Keep a connector's length under strain](@ref connector-strain)
shows the joint and how to size it.

## [Keep a connector's length under strain](@id connector-strain)

When any segment of a path carries `:T_K` or `:tension` meta, every [`jumpto!`](@ref) and
[`labframe!`](@ref) connector in it gains an expansion joint: three arcs, turning through
``+\varphi``, ``-2\varphi``, and ``+\varphi``, of radius `min_bend_radius`, in the middle
of its straight. The joint follows the presence of the meta, not its value, so
`MetaAdd(:T_K, 0.0)` gives a connector its joint. A sweep of temperature through the
reference temperature is then continuous. The nominal angle of the joint, ``\varphi_0``,
is the `joint_angle` of the connector, which both `jumpto!` and `labframe!` take, in radians
within (0, π/2]. It is 30° unless it is given.

The joint adds length. A fiber with no strain meta has no joints, so its connector is
shorter by ``4R(\varphi_0 - \sin\varphi_0)`` than the same connector in a strained fiber.
This example compares a connector in both:

```@example path
function lane_after(ℓ, meta; φ0 = π / 6, R = 0.25)
    path = PathModel()
    straight!(path; length = ℓ, meta)
    jumpto!(path; point = (ℓ + 1.5, 0.5, 0.0), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = R, joint_angle = φ0)
    return solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
end

plain = lane_after(1.0, AbstractMeta[])
with_joint = lane_after(1.0, [MetaAdd(:T_K, 0.0)])
extra = path_length(with_joint.path) - path_length(plain.path)
(extra, 4 * 0.25 * (π / 6 - sin(π / 6)))
```

The two numbers agree: 0.0236 m at the default radius and angle. A plain solve of a path
carries no joints, so comparing its length with that of a strained path shows this
difference as well as the effect of the strain.

The joint needs ``4R\sin\varphi_0`` of straight to sit on, which is 0.5 m at the
defaults. A connector whose straight is shorter stops the solve with a
`ConnectorJointError` of kind `:joint_does_not_fit`. To fix it, give the connector a
smaller `min_bend_radius`, a smaller `joint_angle`, or a farther target.
[Expansion joint errors](@ref regime-connector-joint-errors) shows the error.

Each connector keeps its own glass. When strained segments before it move its start, the
connector keeps its length and the angle of its joint changes to take up the difference. A
`jumpto!` may carry its own `:T_K` or `:tension` meta, and its length then scales by its
own strain, as the length of a segment does; `labframe!` takes no meta.

The joint's arcs are bends of radius `min_bend_radius`, so they add bend birefringence. The
model puts this slack in the middle of the straight of the connector. The fifth and
sixth breakpoints of the fiber bound the middle arc of the joint, and the curvature there is
the reciprocal of the radius:

```@example path
bends = fiber_breakpoints(with_joint)
mid = (bends[5] + bends[6]) / 2
(curvature(with_joint.path, mid), 1 / 0.25)
```

A zero-length lab connector has no joint. If a strained segment before it moves the end of
the fiber off its lab point, the solve stops with an error.

The unstrained fiber must build too, because the unstrained length of every connector is
read from it. A connector that cannot be placed there fails with a [`BuildSiteError`](@ref)
whose `stage` is `:placement_unstrained`, and whose message says "resolving its placement
in the unstrained fiber". A failure in the fiber as authored has the stage `:placement`.
The geometry in the error of the first is the unstrained one, which the author did not
write down directly; [Expansion joint errors](@ref regime-connector-joint-errors) shows
one of each.

### [Size the joint](@id connector-size-the-joint)

The joint changes the length of its connector, and `joint_angle` sets how far it can. The
joint adds ``\delta(\varphi) = 4R(\varphi - \sin\varphi)`` of length and occupies
``4R\sin\varphi`` of the straight. From its nominal angle ``\varphi_0``, it can shorten
the connector by at most ``\delta(\varphi_0)``, and lengthen it by at most
``\delta(90^\circ) - \delta(\varphi_0)``. At the defaults, these are:

```@example path
joint_added(φ; R = 0.25) = 4R * (φ - sin(φ))
(shorten = joint_added(π / 6), lengthen = joint_added(π / 2) - joint_added(π / 6))
```

The travel that a connector needs grows with the length of fiber between it and the last
fixed point, which is the start of the path or the target of the previous `jumpto!`. The
length change of that fiber moves the start of the connector, by at most the length of the
fiber times its strain. A helix moves its end only by its axial length change, so the
length of a helix does not count. The strain follows from the thermal expansion
coefficient and the tension:

```@example path
cross_section = SMF28()
α = cte(cross_section.cladding_material, 297.15)             # per kelvin
tension_strain = 1.0 / (π * r_cladding(cross_section)^2 *
    (youngs_modulus(cross_section.cladding_material, 297.15) +
     (r_core(cross_section) / r_cladding(cross_section))^2 *
     (youngs_modulus(cross_section.core_material, 297.15) -
      youngs_modulus(cross_section.cladding_material, 297.15))))   # per newton
(thermal_strain_per_100_K = 100α, tension_strain_per_N = tension_strain,
 kelvin_per_newton = tension_strain / α)
```

A tension of 1 N stretches the glass by 0.110 %, which heating by about 2000 K would also
do. A worked example follows, for a fiber of 100 m that carries a tension of up to 1 N and
cools by up to 60 K from its reference temperature:

```@example path
ℓ = 100.0
(shortening_needed = ℓ * α * 60, lengthening_needed = ℓ * tension_strain)
```

Both fit within the travel at the defaults, which is 0.0236 m of shortening and 0.547 m
of lengthening. The default joint is enough. For a fiber of 1000 m with the same range,
cooling needs 0.0324 m of shortening, which is more than the joint has, and the solve
stops:

```@example path
path = PathModel()
straight!(path; length = 1000.0, meta = [MetaAdd(:T_K, -60.0)])
jumpto!(path; point = (1001.5, 0.5, 0.0), incoming_tangent = (1.0, 0.0, 0.0))
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
nothing # hide
```

```@repl path
solve(model)
```

The error reads in this way. The connector must keep its length in the unstrained fiber,
1.60773 m, and the joint allows lengths from 1.61472 m, with the joint closed, upward.
Cooling moved the start of the connector away from its target, so the closed joint is
already longer than the length required. A larger `joint_angle` raises the required length
by the added length of a wider joint, and so is the fix for a contraction. For a fiber that
lengthens, the fix is the reverse: the joint needs room to open, and a smaller `joint_angle`
leaves more of it.

The joint can never lengthen a connector by more than ``\delta(90^\circ) = 4R(\pi/2 - 1)``,
0.571 m at the default radius, whatever its `joint_angle`. A fiber whose strain moves the
start of the connector farther than that, such as 2000 m under a tension of 1 N, which
stretches by 2.2 m, cannot be served by any angle. Where the start moves past the target,
the solve stops with a `ConnectorInfeasibleError` instead of a joint error. A range of
strain needs its two ends checked separately, for the shortening and for the lengthening.

A joint angle with ``\delta(\varphi_0)`` at least 0.0324 m would suffice. Solving for it
gives 33.4°; the figure is an upper bound, since the start of the connector moves along
the ``x`` axis while its chord does not point along it. A `joint_angle` of 35° works, and
cooling by 60 K then closes the joint from 35° to 19.7°:

```@example path
path = PathModel()
straight!(path; length = 1000.0, meta = [MetaAdd(:T_K, -60.0)])
jumpto!(path; point = (1001.5, 0.5, 0.0), incoming_tangent = (1.0, 0.0, 0.0),
        joint_angle = deg2rad(35))
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
bends = fiber_breakpoints(fiber)
rad2deg((bends[6] - bends[5]) / (2 * 0.25))
```

## Read back what was built

A solved fiber holds the built path as `fiber.path`. Use it to find out where a connector
went, or to check a dimension.

```@example path
path = PathModel()
straight!(path; length = 0.10)
jumpto!(path; point = (0.5, 0.2, 0.0), incoming_tangent = (1.0, 0.0, 0.0),
        min_bend_radius = 0.05)
straight!(path; length = 0.10)
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))

path_length(fiber.path)
```

```@example path
fiber_breakpoints(fiber)
```

[`path_length`](@ref) is the length of the whole fiber. [`fiber_breakpoints`](@ref) lists
the arc lengths at which the fiber changes character: here the two ends of the fiber, the
two ends of the connector, at 0.1 m and 0.549 m, and between them the two places where an
arc of the connector meets its straight. [`curvature`](@ref) and [`bishop_frame`](@ref)
give the curvature and the position, tangent, and transverse frame at any arc length. The
[path geometry reference](@ref path-geometry-api) lists every query.
