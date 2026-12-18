# [How to compute nonlinear scattering](@id how-to-compute-nonlinear-scattering)

This guide shows how to compute the Raman and Brillouin scattering of a fiber. The gain of
each process depends on the cross section alone, and comes first. The power thresholds and
the noise that scattering adds to a signal depend also on the length of the fiber and on
the pump, and come second.

Frequencies are in hertz, except where a function takes an angular frequency, in radians
per second: [`thermal_phonon_number`](@ref), [`im_h_R`](@ref), and
`brillouin_gain_lorentzian`, whose linewidth is in hertz all the same. A pump is given by
its optical frequency, and a
signal by its offset from the pump, which is positive on the Stokes side, below the pump.

```@example nonlinear
using Bifrost, Plots

cross_section = SMF28()
pump_frequency_Hz = u.c / 1550e-9
nothing # hide
```

`u.c` is the speed of light in meters per second.

## Find the Raman gain

Give [`nl_gain`](@ref) the process, the cross section, the pump frequency, the offset, and
the direction in which the scattered light travels, `:forward` or `:back`.

```@example nonlinear
nl_gain(:raman, cross_section, pump_frequency_Hz, 13.2e12, :forward)
```

The result is the gain for each watt of pump and each meter of fiber, in W⁻¹m⁻¹; this
value is 0.59 W⁻¹km⁻¹, at the 13.2 THz peak of the Raman response of silica.

**For a spectrum**, give a list of offsets in place of one, and plot the result.

```@example nonlinear
offsets_Hz = collect(range(0.5e12, 30e12; length = 60))
spectrum = nl_gain(:raman, cross_section, pump_frequency_Hz, offsets_Hz, :forward)
plot(spectrum)
```

**To use another model of the Raman response**, set `model`. The default, `:bw`, is a
single damped oscillator [bibkey:blow1989a](@cite); `:tabulated` interpolates a tabulated
spectrum [bibkey:lin2006a](@cite) that ends at an offset of 30 THz; and `:hc` sums
thirteen vibrational modes [bibkey:hollenbeck2002a](@cite). From 24 THz, `:tabulated`
lies far below the other two, and from 25 THz its gain is zero or negligible, without an
error; from 20 THz to 40 THz, `:bw` lies between 0.2 dB below and 6 dB above `:hc`. For
an offset from 20 THz to 40 THz, use `:hc`; beyond 40 THz only `:bw` gives a number, and
no model with a stated range covers that offset.

```@example nonlinear
nl_gain(:raman, cross_section, pump_frequency_Hz, 13.2e12, :forward; model = :hc)
```

## Find the Brillouin shift and gain

Brillouin scattering is modeled for the backward direction only. Find the frequency shift
with [`brillouin_freq_shift`](@ref), which takes the cross section, the pump wavelength in
meters, and the temperature in kelvin, and then find the gain at that offset.

```@example nonlinear
shift_Hz = brillouin_freq_shift(cross_section, 1550e-9, 297.15)
gain = nl_gain(:brillouin, cross_section, pump_frequency_Hz, shift_Hz, :back)
(shift_Hz, gain)
```

The shift is 10.8 GHz, and the peak gain, in W⁻¹m⁻¹, is several hundred times the Raman
gain. The line is 25 MHz wide unless `linewidth_Hz` says otherwise.

## Find a threshold

A threshold needs a fiber with a length. Build the fiber, and give
[`raman_threshold`](@ref) or [`brillouin_threshold`](@ref) the fiber, the pump frequency,
and the length over which the pump acts. The fiber supplies only its cross section and
its reference temperature; the length is the last argument, whatever the length of the
fiber's path. The result is a power in watts.

```@example nonlinear
path = PathModel()
straight!(path; length = 25e3)
fiber = solve(FiberModel(path; cross_section = cross_section, T_ref_K = 297.15))

(raman_threshold(fiber, pump_frequency_Hz, 25e3),
 brillouin_threshold(fiber, pump_frequency_Hz, 25e3))
```

Over 25 km, stimulated Raman scattering sets in near 1.8 W of pump, and stimulated
Brillouin scattering near 4.2 mW. Both use the criterion of [bibkey:smith1972a](@cite).

The thresholds, and the noise below, account for the loss of the fiber. Unless told
otherwise, they take the loss of standard telecom fiber from [`smf28_attenuation`](@ref),
which is 0.2 dB/km at 1550 nm. To use a measured loss, divide its value in dB/km by
4343 and pass the result as `α` in m⁻¹. The thresholds use the pump loss. For noise,
`α` sets a common loss for the pump and scattered light. Use `α_signal` to specify the
scattered light's loss separately.

## Find the noise that scattering adds

Spontaneous scattering puts noise at every offset from a pump. Give
[`nl_intensity`](@ref) the process, the fiber, the pump frequency, the offset, the
direction, the length, and the intensity of the pump in W/m², which is the pump power
divided by the effective area of the mode.

```@example nonlinear
pump_power_W = 1e-3
mode_area_m2 = mode_area_eff(cross_section, 1550e-9, 297.15)
pump_intensity = pump_power_W / mode_area_m2

nl_intensity(:raman, fiber, pump_frequency_Hz, -13.2e12, :forward, 25e3, pump_intensity)
```

The result is the noise in a 1 Hz band relative to the pump, in dBc/Hz: here, the noise
13.2 THz above the pump's frequency at the far end of 25 km. The pump attenuates up to
each scattering point, and the scattered light attenuates at its own wavelength for the
rest of its path to the receiver. Spontaneous scattering grows
in proportion to the pump, so this ratio is the same for any pump intensity. It is the
noise of an undepleted pump, so it holds only well below the threshold found above;
nothing stops a call for a pump above it. For the noise
that returns to the input, set the direction to `:back`.

**For a spectrum**, give a list of offsets, as for the gain. The noise at an offset of
zero is `NaN` for Raman scattering and `Inf` for Brillouin scattering, without an error, so
the curve below has a gap at the pump.

```@example nonlinear
offsets_Hz = collect(range(-16e12, 16e12; length = 65))
noise = nl_intensity(:raman, fiber, pump_frequency_Hz, offsets_Hz, :forward, 25e3,
                     pump_intensity)
plot(noise)
```

**If the temperature is uncertain**, give it as `T_K`, and the noise carries the spread.
The noise above the pump frequency depends on temperature through the thermal population
of the vibrations. [How to make inputs uncertain](@ref how-to-make-inputs-uncertain)
shows how to declare the temperature.

```@example nonlinear
using Distributions
using Random; Random.seed!(1) # hide

group = ParticleGroup()
newparticle!(group, "temperature", Normal(297.15, 5.0))
draw, T_K = solve(group; nsamples = 100)

nl_intensity(:raman, fiber, pump_frequency_Hz, -13.2e12, :forward, 25e3, pump_intensity;
             T_K = T_K)
```

## Limits

- The pump wavelength must lie between 1.3 µm and 1.7 µm, the range of the germania-doped
  glass of the core; a core of fluorine-doped silica has no nonlinear index, so no cross
  section reaches below 1.3 µm. For Raman scattering it must also lie below 1.6 µm, where
  the model of the nonlinear index of silica ends. The fiber must also guide one mode
  there: `SMF28()` guides two below its cutoff, 1306 nm at 297.15 K and higher when
  warmer.
- Brillouin scattering is modeled only in the backward direction, only for a core and
  a cladding of germania-doped silica, and only from 200 K to 300 K. Raman scattering
  takes the temperature range of the glass, 200 K to 325 K.
- The cross section cannot be uncertain. For a fiber whose samples differ in cross
  section, select one sample with `scalarize` first.

[Raman noise between a classical and a quantum channel](@ref worked-raman) applies these
functions to a network design.

## Resolve the polarization at the receiver

For a worked calculation with a 1 mW pump in 10.01 km of birefringent SMF-28, run
`julia --project=docs docs/examples/polarized_scattering.jl` from the repository root.
The example computes noise behind horizontal and vertical analyzers, the gain of a seeded
Brillouin Stokes wave, and the noise after polarization compensation.
[Polarization-resolved scattering](@ref polarized-scattering) describes the model.
