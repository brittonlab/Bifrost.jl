# [How to plot a fiber and a result](@id how-to-plot-a-fiber-and-a-result)

This guide shows how to draw the path of a fiber, a result with its spread, and a set of
polarization states. Bifrost supplies the plots through Plots: load Plots, and `plot`
accepts Bifrost's objects.

```@example plotting
using Bifrost, Plots

path = PathModel()
straight!(path; length = 0.10)
bend!(path; radius = 0.05, angle = π / 2)
helix!(path; radius = 0.03, pitch = 0.02, turns = 2, axis_angle = π / 2)
model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
fiber = solve(model)
nothing # hide
```

## Plot the path of a fiber

Give the fiber to `plot`. The green marker is the input, the red marker is the output,
and the small dots are the joins between segments.

```@example plotting
plot(fiber)
```

Options change what is drawn:

- **To show the transverse frame**, give `frame_at` a list of arc lengths. At each, the
  plot draws the tangent in orange and the two transverse axes in blue and green.
- **To color the path by arc length**, set `arc_length_color = true`.
- **To draw part of the path**, give `s_range` the first and last arc length. A range
  that starts or ends beyond the path is cut to it without an error. The range must increase
  and must hold some of the path; otherwise it stops with an error.
- **To hide the markers**, set `endpoints = false` or `segment_boundaries = false`.

```@example plotting
plot(fiber; frame_at = [0.05, 0.15], arc_length_color = true)
```

## Compare two paths

To draw a second path on the same axes, add it with `plot!`.

```@example plotting
wide_path = PathModel()
straight!(wide_path; length = 0.10)
bend!(wide_path; radius = 0.08, angle = π / 2)
wide = solve(FiberModel(wide_path; cross_section = SMF28(), T_ref_K = 297.15))

comparison = plot(fiber)
plot!(comparison, wide)
```

## Plot a path with uncertain dimensions

Give `plot` the model, not the fiber, and set `particles = :swarm`. The plot draws the
path with the mean dimensions in blue and up to 25 of the sampled paths in gray behind it.
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) shows how to declare the
dimensions.

```@example plotting
using Distributions
using Random; Random.seed!(1) # hide

group = ParticleGroup()
newparticle!(group, "radius of the coil", Normal(0.030, 0.002))
draw, coil_radius_m = solve(group; nsamples = 100)

coil_path = PathModel()
straight!(coil_path; length = 0.05)
bend!(coil_path; radius = coil_radius_m, angle = 6π)
straight!(coil_path; length = 0.05)
coil_model = FiberModel(coil_path; cross_section = SMF28(), T_ref_K = 297.15)
plot(coil_model; particles = :swarm)
```

A fiber solved with a draw holds many paths, and `plot` refuses it. To draw one of its
samples, select the sample first:

```@example plotting
coil_fiber = solve(coil_model; uncertainty = draw)
plot(scalarize(coil_fiber, 3))
```

## Plot a result with its spread

To plot uncertain values against a coordinate, give `plot` the coordinates, the values,
and `:samples`. Label the horizontal axis with `coordinate_label`.

```@example plotting
wavelengths_m = range(1310e-9, 1650e-9; length = 9)
solutions = [solve(PropagationProblem(coil_fiber, wavelength_m; quantities = (:dgd,)))
             for wavelength_m in wavelengths_m]
dgd_fs = [1e15 * solution.dgd for solution in solutions]

plot(1e9 * wavelengths_m, dgd_fs, :samples;
     coordinate_label = "Wavelength (nm)", yguide = "DGD (fs)")
```

The line is the mean of the samples and the band runs from their 5th to their 95th
percentile. The option `particles` chooses another way of showing the spread:

| `particles` | What is drawn |
| :--- | :--- |
| `:ribbon595` | the mean, and a band from the 5th to the 95th percentile |
| `:minmax` | the mean, and a band from the smallest to the largest sample |
| `:swarm` | the mean, and every sample as a point |
| `:mean` | the mean alone |

```@example plotting
plot(1e9 * wavelengths_m, dgd_fs, :samples; particles = :swarm,
     coordinate_label = "Wavelength (nm)", yguide = "DGD (fs)")
```

Values without uncertainty are drawn as a plain line by the same call.

## Plot polarization states

To plot a property of a set of polarization states against a coordinate, give `plot` the
coordinates, the states, and the name of the property.

```@example plotting
labframe!(coil_path; point = (0.3, 0.0, 0.0))
coil_model = FiberModel(coil_path; cross_section = SMF28(), T_ref_K = 297.15)
coil_fiber = solve(coil_model; uncertainty = draw)
solutions = [solve(PropagationProblem(coil_fiber, wavelength_m; quantities = (:J,)))
             for wavelength_m in wavelengths_m]
outputs = [s.J * Canonical.D() for s in solutions]

plot(1e9 * wavelengths_m, outputs, :s2; coordinate_label = "Wavelength (nm)")
```

| Name | Property |
| :--- | :--- |
| `:s1`, `:s2`, `:s3` | a normalized Stokes parameter |
| `:azimuth` | the azimuth of the polarization ellipse, in degrees |
| `:ellipticity` | the ellipticity angle of the polarization ellipse, in degrees |
| `:dop` | the degree of polarization |
| `:poincare` | the path of the states on the Poincaré sphere |
| `:ellipse` | the polarization ellipses |

An azimuth is defined only to within 180°. To join its jumps into a continuous curve, add
`unwrap = true`. The option `particles` works here as it does for `:samples`, except that
`:ellipse` draws the mean unless `particles` says otherwise.
[How to compute polarization observables](@ref how-to-compute-polarization-observables)
shows how the states are made.

## Plot a cross-section report

Give a [`CrossSectionReport`](@ref) to `plot` for a drawing of the cross section to scale,
a sketch of its ellipticity, and its properties.

```@example plotting
plot(cross_section_report(SMF28(; ellipticity_axis_ratio = 1.05)); size = (900, 420))
```

## Inspect a path interactively

For a view that can be turned by hand, with a slider that moves a cursor along the fiber
and reads out its position, curvature, and spin, load PlotlyBase and call
[`inspect`](@ref) on the built path. Given a fiber whose path ends with `labframe!`, and
a wavelength as the keyword `λ_m`, as in `inspect(fiber; λ_m = 1550e-9)`, `inspect` also
traces the polarization along the fiber on a
Poincaré sphere.

```@example plotting
using PlotlyBase

view = inspect(fiber.path)
nothing # hide
```

These views are interactive and have no fixed image, so none is shown here. In a
notebook, the value of `inspect` displays itself.
