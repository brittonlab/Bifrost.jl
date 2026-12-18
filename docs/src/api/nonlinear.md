# [Nonlinear scattering](@id nonlinear)

```@meta
CurrentModule = Bifrost
```

The module `Bifrost.Nonlinear`: stimulated and spontaneous Raman and Brillouin scattering.
The process is chosen by the first argument, `:raman` or `:brillouin`. Both processes are
treated in [bibkey:agrawal2019a](@cite).

| Call | Returns | Unit |
| :--- | :--- | :--- |
| [`nl_gain`](@ref) | the gain of a cross section for each watt of pump and each meter | W⁻¹m⁻¹ |
| [`nl_intensity`](@ref) | the noise of a fiber in a 1 Hz band, relative to the pump | dBc/Hz |
| [`raman_threshold`](@ref), [`brillouin_threshold`](@ref) | the pump power at which scattering becomes stimulated | W |

A nonlinear calculation needs a cross section without uncertain values. For a fiber whose
samples differ in cross section, select one sample with [`scalarize`](@ref scalarize(::Fiber, ::Integer))
first. The temperature may be uncertain.

## Gain spectra

The polarization of the scattered light is resolved by four further calls.
[`nl_gain_matrix`](@ref) gives the local gain operator for a pump polarization state,
[`nl_coherency`](@ref) carries the spontaneous light through one fiber realization to a
receiver and returns its coherency, [`analyzer_power`](@ref) projects that coherency
onto an analyzer, and [`nl_gain_transfer`](@ref) gives the amplification of a seeded wave
with its principal gains. [Polarization-resolved scattering](@ref polarized-scattering)
describes the model and how it has been checked.

```@autodocs
Modules = [Bifrost.Nonlinear]
Filter = f -> f === Bifrost.Nonlinear.nl_gain
```

```@docs
NonlinearGainSpectrum
brillouin_gain_lorentzian(::Any, ::Any, ::Any, ::Any)
```

## Noise spectra

```@autodocs
Modules = [Bifrost.Nonlinear]
Filter = f -> f === Bifrost.Nonlinear.nl_intensity
```

```@docs
NonlinearIntensitySpectrum
thermal_phonon_number(::Any, ::Any)
```

## Stimulated thresholds

```@docs
raman_threshold(::Fiber, ::Any, ::Any)
brillouin_threshold(::Fiber, ::Any, ::Any)
RAMAN_THRESHOLD_G
```

## Raman response

```@docs
RamanConfig
RamanResponseModel
BlowWood
HollenbeckCantrell
Tabulated
im_h_R(::BlowWood, ::Any)
RAMAN_FRACTION
RAMAN_PEAK_OMEGA
```
