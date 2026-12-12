# [How to compute polarization observables](@id how-to-compute-polarization-observables)

This guide shows how to get the quantities that describe what a fiber does to polarized
light: its differential group delay, the phase common to both polarizations, its Jones
matrix, the state that leaves it for a given input, and its retardance. The first two
need nothing but the fiber. The others are written in a basis, and need a path that ends
at the lab's output port.

The examples use a three-turn coil whose plane is tilted 30° from the horizontal.

```@example observables
using Bifrost, Plots

path = PathModel()
straight!(path; length = 0.05)
bend!(path; radius = 0.03, angle = 6π, axis_angle = π / 6)
straight!(path; length = 0.05)
nothing # hide
```

## Find the differential group delay

Request `:dgd`. The delay is in seconds.

```@example observables
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,)))
solution.dgd
```

## Find the common phase

Request `:phase`, alone or together with `:dgd`. It is the optical phase that both
polarizations accumulate along the fiber, in radians. Dividing it by the angular frequency
of the light gives the phase delay in seconds.

```@example observables
solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd, :phase)))
angular_frequency = 2π * u.c / 1550e-9
(solution.phase, solution.phase / angular_frequency)
```

A quantity that was not requested is not computed, and its entry in the solution says so:

```@repl observables
solution.J
```

## Find the Jones matrix

End the path with [`labframe!`](@ref), which takes the fiber to the lab's output port, and
then request `:J`.

```@example observables
labframe!(path; point = (0.3, 0.0, 0.0))
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)))
solution.J
```

The matrix is written in the lab's basis at both ports: its first row and column belong to
the horizontal polarization, along ``+y``, and its second to the vertical, along ``+z``.
Light travels along ``+x`` at both ports. [Conventions](@ref conventions) gives the signs
and the handedness.

A path that does not end at a port has no basis for its output, and a request for `:J`
stops with an error:

```@repl observables
open_path = PathModel();
straight!(open_path; length = 1.0);
open_fiber = solve(FiberModel(open_path; cross_section = SMF28(), T_ref_K = 297.15));
solve(PropagationProblem(open_fiber, 1550e-9; quantities = (:J,)))
```

## Find the output state for a given input

Apply `solution.J`, which is a [`JonesMatrix`](@ref), to the input state, and then convert
the result to the description wanted.

```@example observables
output = solution.J * Canonical.H()
stokes(output)
```

`Canonical` holds the six standard input states, `H`, `V`, `D`, `A`, `R`, and `L`.
[`stokes`](@ref) returns the Stokes vector ``(S_0, S_1, S_2, S_3)`` of a state. For the
polarization ellipse, use [`azimuth`](@ref) and [`ellipticity`](@ref), which return
angles in radians:

```@example observables
(rad2deg(azimuth(output)), rad2deg(ellipticity(output)))
```

Horizontal light leaves this coil elliptical, with its major axis 18.6° from the
horizontal. A positive ellipticity is right-handed: right-circular light has an
ellipticity of ``+\pi/4``.

For an input that is not one of the six, build its Jones vector from its azimuth and
ellipticity, here linear light at −20° from the horizontal:

```@example observables
input = jones(AzimuthEllipticity(deg2rad(-20), 0.0))
stokes(solution.J * input)
```

The [polarization reference](@ref polarization-math) lists the other
descriptions of a state and the conversions among them.

## Find the retardance and its axis

For the retardance, give the Jones matrix to [`phase_differential`](@ref). It returns a
value between 0 and ``\pi``: a retardance ``\delta`` between ``\pi`` and ``2\pi`` comes
back as ``2\pi - \delta``, and a larger one is first reduced by whole turns of ``2\pi``.
For the axis about which the fiber turns the Poincaré sphere, convert the matrix with
[`mueller`](@ref) and give the result to [`mueller_to_axis_angle`](@ref). Where the
retardance is folded, the axis comes back reversed.

```@example observables
retardance_rad = phase_differential(solution.J)
axis, angle_rad = mueller_to_axis_angle(mueller(solution.J))
(retardance_rad, axis, angle_rad)
```

The axis lies in the equatorial plane of the sphere at a longitude of 60°, twice the 30°
tilt of the coil, and the angle of the rotation equals the retardance. For the fast and
slow states themselves, give the Jones matrix to [`eigenpolarizations`](@ref).

## Find the delay from the Jones matrix and its derivative

If the frequency derivative of the Jones matrix is wanted as well, request `:J_dw` with
`:J`. The delay then follows from the two matrices with `PolarizationMath.dgd`, without a
second solve.

```@example observables
solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J, :J_dw)))
PolarizationMath.dgd(solution.J, solution.J_dw)
```

`phase_differential` and `PolarizationMath.dgd` check that the Jones matrix is unitary.
A departure of up to 1e-9 in any entry of ``J^\dagger J - I``, or 256 times the rounding
unit of the entries if that is larger, is rounding and passes without a message. A larger
departure stops the call with an `ArgumentError`.

## Sweep an observable and plot its spread

Every observable above carries the spread of an uncertain input.
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) shows how to declare
one. For the delay of spans joined at random orientations, as in a hinge model of
polarization-mode dispersion, see [Draw an uncertain rotation](@ref uncertain-rotators). Here the radius of the coil is uncertain, and the ellipticity of the output is found
across a band of wavelengths.

```@example observables
using Distributions
using Random; Random.seed!(1) # hide

group = ParticleGroup()
newparticle!(group, "radius of the coil", Normal(0.030, 0.002))
draw, coil_radius_m = solve(group; nsamples = 100)

path = PathModel()
straight!(path; length = 0.05)
bend!(path; radius = coil_radius_m, angle = 6π, axis_angle = π / 6)
straight!(path; length = 0.05)
labframe!(path; point = (0.3, 0.0, 0.0))
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model; uncertainty = draw)

wavelengths_m = range(1310e-9, 1650e-9; length = 9)
solutions = [solve(PropagationProblem(fiber, wavelength_m; quantities = (:J,)))
             for wavelength_m in wavelengths_m]
outputs = [s.J * Canonical.H() for s in solutions]
plot(1e9 * wavelengths_m, outputs, :ellipticity; coordinate_label = "Wavelength (nm)")
```

Giving `plot` the wavelengths, the output states, and `:ellipticity` draws the mean
ellipticity as a line and the range from the 5th to the 95th percentile of the samples as
a band; `:poincare` in its place draws the path of the states on the Poincaré sphere.
[How to plot a fiber and a result](@ref how-to-plot-a-fiber-and-a-result) lists the other
quantities that `plot` draws from a set of states.
