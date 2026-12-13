# [Plotting](@id plots)

Bifrost draws through Plots: with Plots loaded, `plot` accepts the objects below.

| Call | Draws |
| :--- | :--- |
| `plot(fiber)`, `plot(model)`, `plot(path)` | the path in three dimensions |
| `plot(coordinates, values, :samples)` | values, with the spread of uncertain ones, against a coordinate |
| `plot(coordinates, states, kind)` | a property of polarization states against a coordinate |
| `plot(report)` | a [`CrossSectionReport`](@ref) |
| `plot(spectrum)` | a [`NonlinearGainSpectrum`](@ref) or a [`NonlinearIntensitySpectrum`](@ref) |

## Paths and fibers

| Option | Meaning | Default |
| :--- | :--- | :--- |
| `particles` | `:mean` for the mean path, `:swarm` to add sampled paths of a model | `:mean` |
| `frame_at` | arc lengths at which to draw the tangent and the transverse axes | none |
| `arc_length_color` | color the path by arc length | `false` |
| `s_range` | the first and last arc length to draw | the whole path |
| `segment_boundaries` | mark the joins between segments | `true` |
| `endpoints` | mark the input in green and the output in red | `true` |
| `rotators` | mark each rotator with a diamond | `true` |
| `fidelity` | a factor on the number of points drawn | `1.0` |

## Observables against a coordinate

For the quantities to pass as values or states, see [Observables](@ref api-observables).

| Option | Meaning | Default |
| :--- | :--- | :--- |
| `coordinate_label` | the label of the horizontal axis | `"Coordinate"` |
| `particles` | `:ribbon595`, `:minmax`, `:swarm`, or `:mean` | `:ribbon595`; `:mean` for `:ellipse` |
| `unwrap` | join the 180° jumps of an azimuth; `true` with a state kind other than `:azimuth` is an error, and with `:samples` it has no effect | `false` |

The kinds of a plot of states are `:s1`, `:s2`, `:s3`, `:azimuth`, `:ellipticity`, `:dop`,
`:poincare`, and `:ellipse`.

## Cross-section reports and scattering spectra

Pass the result of [`cross_section_report`](@ref) to `plot(report)` to display the
guided-mode properties. For a gain or noise spectrum, pass the result of
[`nl_gain`](@ref) or [`nl_intensity`](@ref) to `plot(spectrum)`.

## Interactive inspection

```@docs
Bifrost.inspect
```
