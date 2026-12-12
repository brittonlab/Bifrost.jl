# [Glossary](@id glossary)

**Arc length.** The distance along a fiber from its input, in meters. Bifrost writes it
``s``.

**Beat length.** The length over which a linear birefringence ``\Delta\beta`` builds up a
phase of ``2\pi`` between its two polarizations, ``2\pi/|\Delta\beta|``.

**Birefringence.** The difference between the propagation constants of two orthogonal
polarizations, in radians per meter. It is linear when the two polarizations are linear,
and circular when they are circular.

**Bishop frame.** A pair of unit vectors, perpendicular to the fiber and to each other,
that is carried along the fiber without rotation about the fiber's tangent. Bifrost
writes the polarization inside a fiber in this frame.
[The transverse frame and the birefringence gauge](@ref) explains the choice.

**Breakpoint.** A point along a fiber at which the solver ends one step and starts the
next, and which no step crosses: the edge of each segment, a place inside a segment where
the birefringence jumps, and a place where it changes over a short distance.

**Budget.** The accuracy requested of an output, in the units of that output. See
[`OutputBudgets`](@ref).

**Common phase.** The optical phase that both polarizations accumulate alike along a
fiber. It is also called the common-mode phase.

**Connector.** A part of a path that finds its own route to a given point. See
[`jumpto!`](@ref), [`labframe!`](@ref), and [Connectors](@ref theory-connectors).

**Cutoff wavelength.** The wavelength below which a fiber guides a second mode.

**Differential group delay (DGD).** The difference between the group delays of the two
principal states of polarization of a fiber, in seconds.

**Draw.** One set of samples of the uncertain inputs in a [`ParticleGroup`](@ref).

**Eigenpolarization.** Either of the two orthogonal states of polarization that a
lossless element, or a whole fiber, returns unchanged up to a phase at one optical
frequency. The slow one gains the retardance over the fast one. See
[`eigenpolarizations`](@ref).

**Expansion joint.** Three arcs that Bifrost places in the middle of a connector's straight
when any segment of the path carries `:T_K` or `:tension` meta. They turn through
``+\varphi``, ``-2\varphi``, and ``+\varphi``, and give the connector the slack to reach
its target when strain changes the length of the fiber before it. See
[Connectors](@ref theory-connectors).

**Generator.** The matrix ``K(s)`` in the propagation equation ``dJ/ds = K(s)\,J``: the
rate at which the Jones matrix changes with arc length. It holds the birefringence of the
fiber at ``s``.

**Jones matrix.** The 2×2 complex matrix that takes the Jones vector at the input of a
fiber to the Jones vector at its output.

**Jones vector.** The two complex amplitudes of the transverse electric field of fully
polarized light.

**Lane.** One sample of an uncertain fiber: the sample of the same index from every
uncertain input, taken together as one ordinary fiber. Lane ``j`` of a result is what a
solve of that one fiber returns.

**Meta.** A note attached to a segment of a path: a label, a change to one of its
dimensions, a temperature shift, or a tension.

**Normalized frequency.** The number ``V`` that fixes how many modes a step-index fiber
guides. A fiber guides a single mode for ``V < 2.405``.

**Particle.** One sample of an uncertain value. An uncertain value holds all of its
samples together, as a `Particles` value of the MonteCarloMeasurements package.

**Poincaré sphere.** The sphere on which each point is a state of polarization, with the
normalized Stokes parameters as coordinates. A lossless fiber turns the sphere rigidly.

**Polarization-mode dispersion (PMD).** The spreading of a pulse that the differential
group delay causes.

**Port.** An end of a path at which the polarization is referred to the lab's horizontal
and vertical directions.

**Principal states of polarization.** The two orthogonal input polarizations for which
the output polarization does not change, to first order, when the optical frequency
changes.

**Retardance.** The phase that a fiber puts between its two eigenpolarizations at one
optical frequency. Bifrost reports its principal value, between 0 and π: a retardance
between π and 2π is reported as 2π minus it, with the two eigenpolarizations exchanged,
and whole turns are lost.

**Segment.** One piece of a path: a straight, a bend, a helix, a catenary, a connector, or
a rotator, which has no length.

**Spin.** The rotation of the core's axes along a fiber that is frozen into the glass when
the fiber is drawn from a rotating preform, in radians per meter.

**Stokes vector.** The four real numbers ``(S_0, S_1, S_2, S_3)`` that give the power of a
light beam and its state of polarization.

**Twist.** The rotation applied to a finished fiber about its axis, in radians per meter.
