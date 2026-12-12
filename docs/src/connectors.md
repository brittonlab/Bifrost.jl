# [Connectors](@id theory-connectors)

A connector joins the end of the segments before it to a fixed point of the lab. This page
discusses the curve that [`jumpto!`](@ref) and [`labframe!`](@ref) build, why Bifrost
chooses it, what limits its existence, and how it keeps its length when the fiber before it
is strained. [How to build a path](@ref how-to-build-a-path) gives the steps that use it.

## The curve

A connector is an arc of radius ``R``, a straight, and a second arc of the same radius,
where ``R`` is the `min_bend_radius`. It leaves the end of the previous segment along the
tangent there, and arrives at the target along the arrival tangent. With no arrival tangent,
it is one arc and a straight, and arrives along the straight.

Several such curves can join one start to one target. Bifrost takes the shortest of those
whose arcs each turn through at most half a turn, which is the curve reached by growing the
radius from zero. Because of this choice, the connector varies continuously with its start
and its target.

The segment that follows a connector starts from the transverse frame that the connector
carried forward, the Bishop frame that [the transverse frame](frame-and-gauge.md) describes.

## Why a target can be out of reach

Every arc turns at most half a turn, and has radius ``R`` at least. A target close to the
start, or reached only by turning through a large angle, may need more room than the arcs
allow. Take a target that lies in a direction ``X`` away from the start tangent, with
``X \le 90^\circ``, and an arrival tangent parallel to the start tangent. The shortest
connector is two arcs of opposite sense with no straight between them, each turning
through ``2X``. Its chord is ``4R\sin X``, since each arc advances ``2R\sin X`` along the
line of the chord. In every arrival direction that was sampled within ``X`` of the target
direction, a distance of ``4R\sin X`` sufficed, so the parallel arrival is the limiting
case. This is the origin of the rule of thumb in
[How to build a path](@ref connector-reachable-targets): the target within ``X`` of the
start direction, the arrival within ``X`` of the target direction, at a distance of at least
``4R\sin X``.

Beyond ``90^\circ``, the two arcs of the lane change would each turn through more than
half a turn, which is not allowed, and the distance needed exceeds ``4R\sin X``. It grows
as the target approaches the line behind the start, where no distance suffices.

A connector's existence has a scale: stretching the start, the target, and the radius by
the same factor stretches the connector by it. If a connector of radius ``R`` does not
exist, there is a largest radius ``R^*`` at which one does, and the shortest distance at
which the target admits ``R`` along the same line is the chord times ``R/R^*``. These are
the `radius_max_m` and `chord_min_m` that a [`ConnectorInfeasibleError`](@ref) reports. The
connector ceases to exist at ``R^*`` for one of two reasons: an arc reaches half a turn, or
the straight shrinks to nothing. The `kind` of the error names which, or is `:no_solution`
where Bifrost cannot tell, as at the borderline between the two. When the arrival
tangent points straight back at the start, or the target lies directly behind the start
tangent, no radius works. [When a connector fails](@ref connector-fails) gives the change
that makes such a path build.

## The expansion joint

A fixed target and a strained fiber before it leave the connector with a different chord,
while its glass keeps its length. Bifrost gives each connector slack for this when any
segment carries `:T_K` or `:tension` meta: an expansion joint, three arcs of radius ``R``
that turn through ``+\varphi``, ``-2\varphi``, and ``+\varphi``, in the middle of the
straight. Along the straight, the arcs advance ``R\sin\varphi``, ``2R\sin\varphi``, and
``R\sin\varphi``, and sideways ``R(1-\cos\varphi)``, ``0``, and
``-R(1-\cos\varphi)``. The sideways displacements cancel, and the joint occupies

```math
4R\sin\varphi
```

of the straight, while its arc length is ``4R\varphi``. It therefore adds

```math
\delta(\varphi) = 4R(\varphi - \sin\varphi)
```

to the length of the connector. The joint angle ``\varphi`` ranges from 0 to
``90^\circ``. From its nominal angle ``\varphi_0``, the `joint_angle` of the connector,
which lies above 0 and at most ``90^\circ``, the joint can therefore shorten the connector
by at most ``\delta(\varphi_0)`` and lengthen it by at most
``\delta(90^\circ) - \delta(\varphi_0)``. The joint cannot be wider than the straight it
sits on.

## What the connector keeps

Each connector keeps its own glass. Its length in the strained fiber is its length in the
unstrained fiber times its own strain factor, which is 1 for a `labframe!` connector and
for a `jumpto!` without strain meta of its own. Strained segments before it move its start,
and the joint angle changes to take up the difference. The unstrained length includes the
joint at its nominal angle, so Bifrost reads it from a build of the unstrained fiber, and
that fiber must build too. A path with no strain meta has no joints, and its connectors are
shorter by ``\delta(\varphi_0)``.

The joint is not free of optical effect. Its arcs are bends of radius ``R``, so the slack
adds bend birefringence in the middle of the straight, where the model places it.

## The size of strain

A tension of 1 N stretches a cladding of 125 µm by 0.110 %, as much as heating it by about
2000 K, since silica expands by 0.0054 % for every 100 K. A length of fiber therefore moves
the start of the connector after it by up to 1.1 mm per meter for each newton of tension,
and by up to 0.54 µm per meter for each kelvin. [Size the
joint](@ref connector-size-the-joint) uses these numbers to choose the `joint_angle`.
