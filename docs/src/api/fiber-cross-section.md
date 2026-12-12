# [Cross sections](@id fiber-cross-section)

The module `Bifrost.FiberCS`: the cross section of a step-index fiber, the properties of
its guided mode, and the birefringence that each mechanism produces. A cross section
depends only on materials.

| Preset | Core diameter | Cladding diameter | Germania in the core, molar |
| :--- | :--- | :--- | :--- |
| [`SMF28`](@ref) | 8.2 µm | 125 µm | 0.036 |
| [`HI1060`](@ref) | 5.3 µm | 125 µm | 0.050 |

The cladding of both presets is silica without germania.
[`cross_section_report`](@ref CrossSectionReport) gathers the properties of the guided
mode at one wavelength and temperature.

A quantity and its derivative share one entry, under the name of the function that
computes both, which begins with an underscore. The names without the underscore are the
ones to call.

```@autodocs
Modules = [Bifrost.FiberCS]
Order = [:type, :function, :constant]
Filter = api_entry
```
