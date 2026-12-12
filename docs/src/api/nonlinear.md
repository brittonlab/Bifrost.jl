# [Nonlinear scattering](@id nonlinear)

The module `Bifrost.Nonlinear`: stimulated and spontaneous Raman and Brillouin scattering.
The process is chosen by the first argument, `:raman` or `:brillouin`. Both processes are
treated in [bibkey:agrawal2019a](@cite).

| Call | Returns | Unit |
| :--- | :--- | :--- |
| [`nl_gain`](@ref) | the gain of a cross section for each watt of pump and each meter | W⁻¹m⁻¹ |
| [`nl_intensity`](@ref) | the noise of a fiber in a 1 Hz band, relative to the pump | dBc/Hz |
| [`raman_threshold`](@ref), [`brillouin_threshold`](@ref) | the pump power at which scattering becomes stimulated | W |

A nonlinear calculation needs a cross section without uncertain values. For a fiber whose
samples differ in cross section, select one sample with [`scalarize`](@ref) first. The
temperature may be uncertain.

```@autodocs
Modules = [Bifrost.Nonlinear]
Order = [:type, :function, :constant]
Filter = api_entry
```
