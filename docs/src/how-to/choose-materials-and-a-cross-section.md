# [How to choose materials and a cross section](@id how-to-choose-materials-and-a-cross-section)

This guide shows how to pick or define the cross section of a fiber, how to check that it
suits a wavelength, and how to find the range over which its glasses are modeled.

```@example cross
using Bifrost, Plots
nothing # hide
```

## Use a preset

For standard single-mode telecom fiber, use [`SMF28`](@ref). To see how a preset is made,
display it:

```@example cross
cross_section = SMF28()
```

A cross section is two glasses and two diameters. The core here is silica doped with a
molar fraction of 0.036 of germania, the cladding is silica without germania, and the
diameters are in meters. [`HI1060`](@ref) is the other preset. Its design wavelength,
1060 nm, lies below the 1.3 µm at which the model of its glass begins, so Bifrost can
evaluate it only from 1.3 µm up.

## Give the core an ellipticity

The core of a preset is circular. To make it elliptical, give the ratio of its major axis
to its minor axis, which is at least 1, and the angle of the major axis in radians.

```@example cross
elliptical = SMF28(; ellipticity_axis_ratio = 1.01, ellipticity_axis_angle = π / 4)
nothing # hide
```

The angle is measured from the first transverse axis of the fiber toward the second. At
the input of a path, these axes are the lab's horizontal and vertical.

## Define a cross section

To model a fiber that no preset covers, build a [`StepIndexCrossSection`](@ref) from a
core glass, a cladding glass, the core diameter, and the cladding diameter.

```@example cross
core = SilicaGermaniaGlass(0.040)
cladding = SilicaGermaniaGlass(0.0)
custom = StepIndexCrossSection(core, cladding, 8.4e-6, 125e-6)
nothing # hide
```

`SilicaGermaniaGlass` takes the molar fraction of germania, from 0, which is pure silica,
to 0.05. `SilicaFluorinatedGlass` takes the molar fraction of fluorine, from 0 to 0.0601,
and can serve as a cladding. With a fluorine-doped cladding, `cross_section_report` and the
dispersion fail, for the reason and with the exceptions that [Regime of
Operation](@ref regime-of-operation) states.

## Check a cross section at a wavelength

Before using a cross section, confirm that it guides a single mode at the wavelength and
temperature of interest. [`cross_section_report`](@ref CrossSectionReport) gathers the
properties of the guided mode in one place.

```@example cross
cross_section_report(custom; λ_m = 1550e-9, T_K = 297.15)
```

Read `is_single_mode` first. The cutoff wavelength, below which a second mode is guided,
is in meters; the dispersion parameter is in s/m², so that ``1.5\times10^{-5}`` s/m² is
15 ps/(nm·km). Each property is also a function of its own, such as
[`normalized_frequency`](@ref) and [`is_single_mode`](@ref), which take the cross section,
the wavelength, and the temperature.

The report searches for the cutoff wavelength within the range over which the core glass
is modeled. For a cross section whose cutoff lies outside that range, the report gives a
[`CutoffWavelengthBound`](@ref) in place of the cutoff wavelength, and says that the
cutoff lies below or above the edge of the range. The cutoff of `HI1060()` lies below the
range of its germania-doped core:

```@example cross
cross_section_report(HI1060(); λ_m = 1550e-9, T_K = 297.15)
```

**If the temperature is uncertain**, give the report an uncertain temperature, and each
property carries the spread, except three: the single-mode verdict holds for every sample
at once, and the cutoff wavelength is given by its least and greatest value over the
samples.
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) shows how to declare
the temperature:

```@example cross
using Distributions
using Random; Random.seed!(1) # hide

group = ParticleGroup()
newparticle!(group, "temperature", Normal(297.15, 5.0))
draw, T_K = solve(group; nsamples = 100)
report = cross_section_report(custom; λ_m = 1550e-9, T_K = T_K)
report.dispersion_parameter
```

## Find the range over which a glass is modeled

Each glass is modeled over a range of temperature and wavelength. To find the range, ask
the glass:

```@example cross
runtime_range(core)
```

The temperature is in kelvin and the wavelength in meters. Outside the range, Bifrost
stops instead of extrapolating:

```@repl cross
refractive_index(core, 1.2e-6, 297.15)
```

## Plot a property against temperature

To see how a property varies, evaluate it over a range and plot it. This example plots
the refractive index of the core glass over the temperatures at which the glass is
modeled.

```@example cross
temperatures_K = range(200.0, 325.0; length = 26)
index = [refractive_index(core, 1550e-9, temperature_K) for temperature_K in temperatures_K]
plot(temperatures_K, index; xguide = "Temperature (K)",
     yguide = "Refractive index at 1550 nm", label = "")
```

## Find the zero-dispersion wavelength

Bifrost has no function that returns the zero-dispersion wavelength. To find it, evaluate
[`dispersion_parameter`](@ref) across the band and take the wavelength at which it is
closest to zero. The dispersion differentiates the index with respect to wavelength
numerically, so it also evaluates the glass just beside the wavelength it is given: start
the sweep a little inside the range of the glass and above the fiber's cutoff, below which
it guides a second mode. The cutoff of `SMF28()` lies at 1306 nm at 297.15 K, and higher
when warmer, so this
sweep starts at
1310 nm.

```@example cross
wavelengths_m = range(1.310e-6, 1.400e-6; length = 91)
dispersion = [dispersion_parameter(cross_section, wavelength_m, 297.15)
              for wavelength_m in wavelengths_m]
wavelengths_m[argmin(abs.(dispersion))]
```

The dispersion of `SMF28()` crosses zero at 1317 nm, to the 1 nm spacing of this sweep.
