# [Basic Usage](@id basic-usage)

This tutorial models a fiber wound into a small coil, the kind of coil that serves as a
wave plate in a fiber polarization controller. It finds the coil's differential group
delay and its retardance, first for a radius that is known and then for a radius that is
known only to within a few millimeters, and it ends with the retardance across the telecom
bands. Along the way it uses every object that a Bifrost calculation passes through.

```@raw html
<object data="fiber-workflow.svg" type="image/svg+xml" width="100%"
        aria-label="The five stages of a fiber calculation and their inputs">
  <a href="fiber-workflow.svg">Open the fiber workflow diagram</a>
</object>
```

Follow the center column from the path you specify to the solution you read. Dashed
arrows show where inputs enter the calculation. Select a highlighted name to open its
API reference.

To follow along, start Julia from a copy of Bifrost's repository, in the environment that
holds Bifrost together with the plotting and statistics packages used below:

```bash
julia --project=docs
```

Every quantity is in SI units: lengths in meters, angles in radians, temperatures in
kelvin, and times in seconds.

## Quick start

Enter these lines. They describe a fiber that runs straight for half a meter, makes one
loop of 3 cm radius, and runs straight again, and they ask for its differential group
delay at 1550 nm.

```@example basic
using Bifrost

path = PathModel()
straight!(path; length = 0.5)
bend!(path; radius = 0.03, angle = 2π)
straight!(path; length = 0.5)

model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)

problem = PropagationProblem(fiber, 1550e-9; quantities = (:dgd,))
solution = solve(problem)
solution.dgd
```

The last line shows the delay in seconds: the loop delays one polarization against the
other by a fraction of a femtosecond. A straight fiber with the circular core of `SMF28()` would give zero,
so the whole delay comes from the bend.

The four groups of lines are the four steps of every calculation: author a path; bind the
path to a cross section, which gives a model; solve the model, which gives a fiber; and
then pose a propagation problem on the fiber and solve it. The rest of this tutorial takes
each step one stage further.

## A coil with an uncertain radius

The coil of a polarization controller is wound by hand, so its radius is not known
exactly. The steps below build a three-turn coil whose radius is 30 mm with a standard
deviation of 2 mm.

### Load the packages

```@example basic
using Distributions, Plots, Random
Random.seed!(1)
nothing # hide
```

Distributions supplies probability distributions, and Plots draws the figures. Setting the
seed of the random-number generator makes the samples drawn in the next step repeat from
one run to the next, so that the numbers on this page can be compared with the numbers on
the screen.

### Declare the uncertain input

```@example basic
group = ParticleGroup()
newparticle!(group, "radius of the coil", Normal(0.030, 0.002))
draw, coil_radius_m = solve(group; nsamples = 100)
coil_radius_m
```

[`newparticle!`](@ref) records a distribution in a [`ParticleGroup`](@ref) under a label,
and [`solve`](@ref solve(::ParticleGroup)) then draws 100 samples from it. Notice that
`coil_radius_m` prints as a mean and a standard deviation: it holds all 100 samples of the
radius and stands wherever a number would. The first value returned, `draw`, identifies
this set of samples. Keep it for the step that makes the fiber.
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) covers several inputs,
correlations among them, and bounds.

### Author the path

```@example basic
path = PathModel()
straight!(path; length = 0.05)
bend!(path; radius = coil_radius_m, angle = 6π)
straight!(path; length = 0.05)
labframe!(path; point = (0.3, 0.0, 0.0))
nothing # hide
```

A [`PathModel`](@ref) starts at the origin of the lab, heading along ``+x``.
[`straight!`](@ref) and [`bend!`](@ref) each append a segment that begins where the last
one ended. A bend of ``6\pi`` is three full turns, and its radius is the uncertain value
from the step before.

[`labframe!`](@ref) ends the path. It routes the fiber on to the lab's output port at
`point`, here 0.3 m from the input along ``x``, where the fiber arrives heading along
``+x`` again. A Jones matrix is written
between the horizontal and vertical directions of the two ports, so a path whose Jones
matrix is wanted ends with `labframe!`; the Quick start asked only for a delay and needed
none. [How to build a path](@ref how-to-build-a-path) covers the other segments, twist,
and the ways of fixing where a path ends.

### Bind the path to a cross section

```@example basic
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
plot(model; particles = :swarm)
```

A [`FiberModel`](@ref) joins the path to a cross section at a temperature. [`SMF28`](@ref)
is a preset for standard single-mode telecom fiber, and `T_ref_K` is the fiber's
temperature in kelvin.
[How to choose materials and a cross
section](@ref how-to-choose-materials-and-a-cross-section) covers the presets, other
glasses, and a core that is not circular.

Plotting the model draws the path as a check on the geometry. The green marker is the
input and the red marker is the output port. The blue line is the fiber with the mean
radius, and the thin gray lines behind it are 25 of the sampled fibers.
[How to plot a fiber and a result](@ref how-to-plot-a-fiber-and-a-result) covers the
other plots.

### Solve the model

```@example basic
fiber = solve(model; uncertainty = draw)
```

[Solving the model](@ref solve(::FiberModel)) builds the geometry of 100 fibers, one for
each sample of the radius. The option `uncertainty` takes the `draw` from the earlier
step, which tells Bifrost which set of samples the uncertain values in the model belong
to. To look at one of the 100 fibers, select it with [`scalarize`](@ref):

```@example basic
scalarize(fiber, 7)
```

Notice the length of this fiber in the last line. It differs from one sample to the next,
because a coil of larger radius takes more fiber.

### Pose a propagation problem and solve it

```@example basic
problem = PropagationProblem(fiber, 1550e-9; quantities = (:J, :dgd))
solution = solve(problem)
dgd_fs = 1e15 * solution.dgd
```

A [`PropagationProblem`](@ref) names the fiber, the vacuum wavelength in meters, and the
quantities wanted: here the Jones matrix, `:J`, and the differential group delay, `:dgd`.
[Solving the problem](@ref solve(::PropagationProblem)) integrates along all 100 fibers
together. The delay, `solution.dgd`, is in seconds; multiplying it by ``10^{15}`` gives
femtoseconds. Notice that the delay now carries the spread of the radius: it prints as
a mean and a standard deviation.
[How to solve to a stated accuracy](@ref how-to-solve-to-a-stated-accuracy) covers the
accuracy of the integration and how to set it.

The Jones matrix carries the spread in the same way:

```@example basic
solution.J
```

Notice that its off-diagonal entries are zero. The coil lies in the plane that
holds the lab's horizontal direction, so the coil is a wave plate whose axes are the lab's
horizontal and vertical. Its retardance is the phase between the two diagonal entries,
which [`phase_differential`](@ref) returns in radians, between 0 and ``\pi``:

```@example basic
phase_differential(solution.J)
```

The coil falls a little short of a quarter-wave plate, whose retardance would be
``\pi/2 \approx 1.57``. [How to compute polarization
observables](@ref how-to-compute-polarization-observables) covers the output state of a
given input, the common phase, and the other observables.

### Sweep the wavelength

```@example basic
wavelengths_m = range(1310e-9, 1650e-9; length = 9)
problems = [PropagationProblem(fiber, wavelength_m; quantities = (:J,))
            for wavelength_m in wavelengths_m]
solutions = [solve(problem) for problem in problems]
retardances_rad = [phase_differential(solution.J) for solution in solutions]
plot(1e9 * wavelengths_m, retardances_rad, :samples;
     coordinate_label = "Wavelength (nm)", yguide = "Retardance (rad)")
```

The fiber from the earlier step is reused at each of the nine wavelengths; only the
propagation is repeated. Giving `plot` the wavelengths, the retardances, and the word
`:samples` draws the mean of the 100 samples as a line and the range from their 5th to
their 95th percentile as a band. The retardance falls with wavelength, and the band shows
how far the uncertain radius moves it at each wavelength.

## Where to go from here

The coil of this tutorial went through every stage of a Bifrost calculation: an uncertain
input, a path, a model, 100 fibers, and their delay and retardance across a band. Each
how-to guide linked above carries one of those stages further, and [How to run on many
threads](@ref how-to-run-on-many-threads) solves at many wavelengths on every core. The
worked
examples put the stages together to answer physics questions; the first of them,
[steering polarization with fiber paddles](@ref worked-paddles), makes a polarization
controller from three coils like this one. Before trusting a result for a fiber of your
own, check [Regime of Operation](@ref regime-of-operation) for the limits within which the
model holds.
