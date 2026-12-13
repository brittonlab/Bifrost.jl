# [Cross sections](@id fiber-cross-section)

```@meta
CurrentModule = Bifrost
```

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

## Presets and construction

```@docs
SMF28()
HI1060()
FiberCrossSection
StepIndexCrossSection
```

## Dimensions and materials

```@docs
cladding_diameter_m
cladding_material
eccentricity_squared(::Any)
ellipticity_axis_angle
ellipticity_axis_ratio
manufacturer
model_number
```

## Guided mode

```@docs
FiberCS._numerical_aperture(::StepIndexCrossSection, ::Any, ::Any)
normalized_frequency(::StepIndexCrossSection, ::Any, ::Any)
normalized_frequency_dω(::StepIndexCrossSection, ::Any, ::Any)
cutoff_wavelength(::StepIndexCrossSection, ::Any)
CutoffWavelengthBound
is_single_mode(::StepIndexCrossSection, ::Any, ::Any)
mode_single_V_min
mode_single_V_max
aeff(::Any)
mode_area_eff(::StepIndexCrossSection, ::Any, ::Any)
waveguide_factor(::Any)
n_difference(::StepIndexCrossSection, ::Any, ::Any)
n_group_eff(::StepIndexCrossSection, ::Any, ::Any)
n_group_total(::StepIndexCrossSection, ::Any, ::Any)
n_phase_eff(::StepIndexCrossSection, ::Any, ::Any)
n_phase_eff_dw(::StepIndexCrossSection, ::Any, ::Any)
n_phase_total(::StepIndexCrossSection, ::Any, ::Any)
n_phase_total_dw(::StepIndexCrossSection, ::Any, ::Any)
propagation_constant(::StepIndexCrossSection, ::Any, ::Any)
dispersion_parameter(::StepIndexCrossSection, ::Any, ::Any)
group_velocity_dispersion_parameter(::StepIndexCrossSection, ::Any, ::Any)
core_kerr_coefficient(::StepIndexCrossSection, ::Any, ::Any)
brillouin_freq_shift(::StepIndexCrossSection, ::Any, ::Any)
smf28_attenuation(::Any)
smf28_attenuation_dB_per_km(::Any)
SMF28_ATTENUATION_VALIDITY
```

## Birefringence and stress

```@docs
FiberCS._birefringence_bending(::StepIndexCrossSection, ::Any, ::Any)
FiberCS._birefringence_core_noncircularity(::StepIndexCrossSection, ::Any, ::Any)
FiberCS._birefringence_tension_axial(::StepIndexCrossSection, ::Any, ::Any)
FiberCS._birefringence_thermal_stress_asymmetric(::StepIndexCrossSection, ::Any, ::Any)
n_shift_stress_thermal(::StepIndexCrossSection, ::Any, ::Any)
n_shift_stress_thermal_dw(::StepIndexCrossSection, ::Any, ::Any)
n_shift_tension_axial(::StepIndexCrossSection, ::Any, ::Any)
β_shift_stress_bend(::StepIndexCrossSection, ::Any, ::Any)
```

## Cross-section report

```@docs
cross_section_report(::StepIndexCrossSection)
CrossSectionReport
fiber_band(::Any)
FiberBands
FIBER_BANDS
```

## Cross-section interface

```@docs
CROSS_SECTION_API
CrossSectionAPIError
```
