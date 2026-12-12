# [Materials](@id material-properties)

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

```@autodocs
Modules = [Bifrost.MaterialProperties]
Order = [:type, :function, :constant]
Filter = api_entry
```
