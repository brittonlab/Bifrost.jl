# [How to make inputs uncertain](@id how-to-make-inputs-uncertain)

This guide shows how to give Bifrost an input as a probability distribution in place of a
number, and how to read the spread that the input puts on a result. It covers one input,
several inputs, correlated inputs, bounds, and the samples behind a result.

```@example uncertain
using Bifrost, Distributions, Plots
using MonteCarloMeasurements: pmean, pstd, pquantile, pcor
using Random; Random.seed!(1) # hide
nothing # hide
```

## Declare an uncertain input

Start a [`ParticleGroup`](@ref); then add the distribution of the input to it with
[`newparticle!`](@ref), under a label; and then draw the samples with
[`solve`](@ref solve(::ParticleGroup)).

```@example uncertain
group = ParticleGroup()
newparticle!(group, "axis ratio of the core",
             truncated(Normal(1.010, 0.002); lower = 1.0))
draw, axis_ratio = solve(group; nsamples = 200)
axis_ratio
```

`solve` returns the draw, followed by the samples of each input in the order in which the
inputs were added. The samples of one input are a single value, here `axis_ratio`, which
prints as its mean and standard deviation and stands wherever a number would. The label is
kept with the draw as a record; it is not the name of the variable.

## Use the input and read the result

Give the uncertain value to the model where the number would go, and give the draw to
[`solve`](@ref solve(::FiberModel)) as `uncertainty`.

```@example uncertain
path = PathModel()
straight!(path; length = 5.0)

cross_section = SMF28(; ellipticity_axis_ratio = axis_ratio)
model = FiberModel(path; cross_section = cross_section, T_ref_K = 297.15)
fiber = solve(model; uncertainty = draw)

solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,)))
dgd_fs = 1e15 * solution.dgd
```

With the axis ratio fixed at 1.010, this fiber has a delay of 12.9 fs. With the axis ratio
uncertain by 0.002, the delay is uncertain by 2.8 fs. The result holds one value for each
sample, in the order of the samples of the input, so the two can be plotted against each
other:

```@example uncertain
scatter(axis_ratio.particles, dgd_fs.particles;
        xguide = "Axis ratio of the core", yguide = "DGD (fs)", label = "")
```

To summarize a result, use the functions of MonteCarloMeasurements:

```@example uncertain
(pmean(dgd_fs), pstd(dgd_fs), pquantile(dgd_fs, 0.05), pquantile(dgd_fs, 0.95))
```

These are the mean, the standard deviation, and the 5th and 95th percentiles. The
[MonteCarloMeasurements documentation](https://baggepinnen.github.io/MonteCarloMeasurements.jl/stable/)
lists the others. Keep the uncertain value itself for any further calculation: a summary
no longer knows which sample is which.

## Declare several inputs

Add each input to the same group before drawing. Inputs added separately are independent
of each other. The samples are aligned: sample 7 of every input belongs to the same
fiber.

An uncertain value works in many Bifrost functions, not only in a fiber. This example makes
the core diameter and the temperature of a cross section uncertain and finds the effective
index of its mode:

```@example uncertain
group = ParticleGroup()
newparticle!(group, "core diameter", Normal(8.2e-6, 0.1e-6))
newparticle!(group, "temperature", Normal(297.15, 2.0))
draw, core_diameter_m, T_K = solve(group; nsamples = 200)

core = SilicaGermaniaGlass(0.036)
cladding = SilicaGermaniaGlass(0.0)
cross_section = StepIndexCrossSection(core, cladding, core_diameter_m, 125e-6)
n_phase_eff(cross_section, 1550e-9, T_K)
```

To see where the samples fall, plot them over the quantity they feed. The contours below
are the effective index over a grid of diameters and temperatures, and each point is one
sample.

```@example uncertain
diameters_m = range(7.9e-6, 8.5e-6; length = 25)
temperatures_K = range(290.0, 304.0; length = 25)
index = [n_phase_eff(StepIndexCrossSection(core, cladding, diameter_m, 125e-6),
                     1550e-9, temperature_K)
         for temperature_K in temperatures_K, diameter_m in diameters_m]

contour(1e6 * diameters_m, temperatures_K, index;
        xguide = "Core diameter (µm)", yguide = "Temperature (K)",
        colorbar_title = "Effective index")
scatter!(1e6 * core_diameter_m.particles, T_K.particles;
         markersize = 2, label = "samples")
```

## Correlate inputs

When inputs vary together, add them as one joint distribution, with one label for each
component. Inputs added this way keep their correlation; inputs added separately have
none.

For example, two spools in the same room drift in temperature together. Their temperature
shifts each have a standard deviation of 0.5 K and a correlation of 0.8:

```@example uncertain
shift_covariance = [0.25 0.20; 0.20 0.25]

group = ParticleGroup()
newparticle!(group, ("shift of spool 1", "shift of spool 2"),
             MvNormal([0.0, 0.0], shift_covariance))
draw, shift_1_K, shift_2_K = solve(group; nsamples = 400)

path = PathModel()
straight!(path; length = 5.0, meta = [MetaAdd(:T_K, shift_1_K)])
straight!(path; length = 5.0, meta = [MetaAdd(:T_K, shift_2_K)])
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model; uncertainty = draw)

solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:phase,)))
(pcor([shift_1_K, shift_2_K])[1, 2], pstd(solution.phase))
```

The first number is the correlation of the two sampled shifts. The second is the spread of
the phase through the 10 m of fiber, in radians. Two independent shifts of the same size
would spread the phase by about 135 rad; the correlated shifts add, and spread it more.

## Bound an input

A physical model holds over a range, and a distribution without bounds can put a sample
outside it. Bifrost does not clip such a sample; rather, the calculation stops with an
error. An axis ratio, for example, is at least 1:

```@example uncertain
group = ParticleGroup()
newparticle!(group, "axis ratio of the core", Normal(1.002, 0.002))
draw, unbounded_axis_ratio = solve(group; nsamples = 200)
nothing # hide
```

```@repl uncertain
SMF28(; ellipticity_axis_ratio = unbounded_axis_ratio)
```

**To bound one input**, truncate its distribution with `truncated`, as the first example
of this guide does. Truncation changes the mean and the spread of a distribution, so check
them after drawing.

**To bound correlated inputs together**, use a box-truncated joint distribution from
TruncatedDistributions, with a lower and an upper bound for each component:

```@example uncertain
using TruncatedDistributions

bounded = BasicBoxTruncatedMvNormal([0.0, 0.0], shift_covariance,
                                    [-1.0, -1.0], [1.0, 1.0])
group = ParticleGroup()
newparticle!(group, ("shift of spool 1", "shift of spool 2"), bounded)
draw, bounded_shift_1_K, bounded_shift_2_K = solve(group; nsamples = 400)
(pquantile(bounded_shift_1_K, 0.0), pquantile(bounded_shift_1_K, 1.0))
```

The smallest and the largest sample now lie within the bounds of ±1 K.
[Regime of Operation](@ref regime-of-operation) gives the ranges within which the model
holds.

## Look at one sample

A fiber solved with a draw holds one fiber for each sample. To inspect one of them, select
it with [`scalarize`](@ref).

```@example uncertain
sample = scalarize(fiber, 3)
(sample.sample_index, temperature(sample, 2.0), temperature(sample, 8.0))
```

The selected fiber is an ordinary fiber. Here it reports its place among the samples and
its temperature in kelvin at two arc lengths, one on each spool.

In the same way, [`scalarize`](@ref scalarize(::PropagationSolution, ::Integer)) selects
the solution for one fiber, whose values are plain numbers rather than uncertain ones:

```@example uncertain
sample_solution = scalarize(solution, 3)
sample_solution.phase
```

## Keep draws apart

Each call of `solve` on a group makes a new draw with new samples. A model must be solved
with the draw that its uncertain values came from, and all of its uncertain values must
come from one draw. Bifrost checks that the sample counts agree, and stops with an error
when they differ:

```@example uncertain
other_draw, other_shift_1_K, other_shift_2_K = solve(group; nsamples = 401)
nothing # hide
```

```@repl uncertain
solve(model; uncertainty = other_draw)
```

Two draws with the same number of samples pass this check, so give separate draws
different sample counts where they could be confused.

## [Draw an uncertain rotation](@id uncertain-rotators)

A polarization rotation added with [`rotator!`](@ref) may be uncertain. Its Jones matrix
then has uncertain entries from one draw, and sample `i` of the fiber applies sample `i` of
the rotation. One use is a hinge model of polarization-mode dispersion, in which
birefringent spans are joined by rotations that are not known and are drawn uniformly from
all rotations.

To draw a rotation uniformly from all rotations, give
[`Canonical.rotator`](@ref Bifrost.PolarizationMath.Canonical.rotator) four independent
standard normal values. [Observables](@ref theory-observables) explains why this draw is
uniform.

The example below first solves one birefringent span alone, and then two such spans joined
by a rotator drawn this way:

```@example uncertain-rotators
using Bifrost, Distributions
using LinearAlgebra: I
using MonteCarloMeasurements: pextrema, pmean

span_path = PathModel()
straight!(span_path; length = 5.0)
span_model = FiberModel(span_path; cross_section = SMF28(ellipticity_axis_ratio = 1.05),
                        T_ref_K = 295.0)
span_problem = PropagationProblem(span_model, 1550e-9; quantities = (:dgd,))
span_solution = solve(span_problem)
span_solution.dgd   # seconds
```

```@example uncertain-rotators
rotator_group = ParticleGroup()
newparticle!(rotator_group, ("q0", "q1", "q2", "q3"), MvNormal(zeros(4), I(4)))
rotator_draw, q0, q1, q2, q3 = solve(rotator_group; nsamples = 1000)

path = PathModel()
straight!(path; length = 5.0)
rotator!(path, Canonical.rotator((q0, q1, q2, q3)))
straight!(path; length = 5.0)
model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.05),
                   T_ref_K = 295.0)
fiber = solve(model; uncertainty = rotator_draw)
problem = PropagationProblem(fiber, 1550e-9; quantities = (:dgd,))
solution = solve(problem)
pextrema(solution.dgd) ./ span_solution.dgd
```

```@example uncertain-rotators
sqrt(pmean(solution.dgd^2)) / span_solution.dgd
```

Each sample's DGD lies between zero and twice the span's DGD, and its root-mean-square
value is close to ``\sqrt{2}`` times the span's DGD, closer as the number of samples grows.
Without the rotator, the two spans form one uniform 10 m span, whose DGD is exactly twice
the span's.

[Observables](@ref theory-observables) derives these numbers.

## What may be uncertain

These inputs take an uncertain value:

- the dimensions of a segment, such as its length, radius, and angle, and its `twist`;
- the values in a segment's `meta`, including a temperature shift and a tension;
- the target of a connector;
- the `spin` of a fiber, and each of the four values of a sinusoidal spin;
- the diameters, the axis ratio, and the axis angle of a cross section; and
- the Jones matrix given to `rotator!`, as in [Draw an uncertain
  rotation](@ref uncertain-rotators).

These inputs do not: the reference temperature `T_ref_K`, the wavelength of a propagation
problem, and the composition of a glass. To study a range
of one of these, solve once for each value. The entry for [`FiberModel`](@ref) states the
rule in full.
