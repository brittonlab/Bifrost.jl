# [Materials](@id material-properties)

```@meta
CurrentModule = Bifrost
```

The module `Bifrost.MaterialProperties`: the glasses and their properties. A material
depends on nothing else in Bifrost.

| Glass | Composition | Temperature | Wavelength |
| :--- | :--- | :--- | :--- |
| `SiO2()` | fused silica | 30 K to 325 K | 0.4 µm to 2.6 µm |
| `GeO2()` | germania | 200 K to 325 K | 1.3 µm to 1.7 µm |
| `SilicaGermaniaGlass(x)` | silica with a molar fraction `x` of germania, from 0 to 0.05 | 200 K to 325 K | 1.3 µm to 1.7 µm |
| `SilicaFluorinatedGlass(x)` | silica with a molar fraction `x` of fluorine, from 0 to 0.0601 | 293.15 K to 303.15 K | 0.4 µm to 1.6932 µm |

The ranges are those that [`runtime_range`](@ref) returns. The nonlinear index,
[`nonlinear_refractive_index`](@ref), holds from 0.4 µm to 1.6 µm for `SiO2()` and
`SilicaGermaniaGlass(x)`, so in a fiber of germania-doped glass it holds from 1.3 µm to
1.6 µm. `GeO2()` and `SilicaFluorinatedGlass(x)` have none.
[Regime of Operation](@ref regime-of-operation) gives the data behind each. A cross
section takes `SilicaGermaniaGlass` or `SilicaFluorinatedGlass` for its core and its
cladding.

## Glasses and composition

```@docs
AbstractMaterial
SiO2
SilicaFluorinatedGlass
fluorine_fraction_weight_to_molar(::Any)
```

## Optical properties

```@docs
refractive_index
nonlinear_refractive_index
photoelastic_constants
```

## Thermal and mechanical properties

```@docs
cte
density
density(::SilicaFluorinatedGlass, ::Any)
softening_temperature
stiffness_longitudinal(::AbstractMaterial, ::Any)
poisson_ratio
youngs_modulus
velocity_acoustic
```

## Brillouin scattering

```@docs
brillouin_gain_peak(::SilicaGermaniaGlass, ::Any, ::Any)
brillouin_linewidth(::SilicaGermaniaGlass, ::Any)
SILICA_BRILLOUIN_GAIN_PEAK
SILICA_BRILLOUIN_LAMBDA_REF
SILICA_BRILLOUIN_LINEWIDTH_HZ
```

## Validity ranges

```@docs
runtime_range
ValidRange
UnsupportedPropertyError
```

## Material interface

```@docs
MATERIAL_PROPERTY_API
MaterialAPIError
```
