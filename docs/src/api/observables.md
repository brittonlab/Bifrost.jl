# [Observables](@id api-observables)

```@meta
CurrentModule = Bifrost
```

See [Propagation](@ref path-integral) for requesting quantities and
[Plotting](@ref plots) for displaying them.

## [Polarization transfer function](@id api-transfer)

Request `:J` for the lab-frame Jones matrix `solution.J`. Request `:J_dw` with `:J`
for its angular-frequency derivative. Both require a path ending in [`labframe!`](@ref).
For an input Jones vector `input`, the output state is `solution.J * input`.

```@docs; canonical=false
JonesMatrix
eigenpolarizations(::JonesMatrix)
mueller(::MuellerMatrix)
mueller_to_axis_angle(::MuellerMatrix)
```

## [Differential group delay](@id api-dgd)

Request `:dgd` to read the delay in seconds from `solution.dgd`. This request works
with or without a lab frame. Given the transfer matrix and its derivative, use
`dgd(J, J_dw)`.

```@docs; canonical=false
dgd(::AbstractMatrix, ::AbstractMatrix)
pmd_generator(::AbstractMatrix, ::AbstractMatrix)
```

## [Phase](@id api-phase)

**Common phase.** Request `:phase` to read the phase shared by both polarizations in
radians from `solution.phase`, or evaluate it on a built fiber.

```@docs; canonical=false
common_mode_phase(::Fiber)
β_shift_common_mode(::Fiber, ::Real, ::Real)
```

**Differential phase.** For a unitary Jones matrix, the retardance is the principal
phase separation of its eigenpolarizations, in radians.

```@docs; canonical=false
phase_differential(::AbstractMatrix)
```

## Polarization state

```@docs; canonical=false
stokes(::StokesVector)
azimuth(::Any)
ellipticity(::Any)
azimuth_ellipticity(::AzimuthEllipticity)
dop(::Any)
dolp(::Any)
docp(::Any)
polarized_power(::Any)
unpolarized_power(::Any)
total_power(::Any)
polarized_part(::Any)
unpolarized_part(::Any)
```

## Material and guided-mode properties

### Glass properties

```@docs; canonical=false
refractive_index
nonlinear_refractive_index
photoelastic_constants
cte
density
density(::SilicaFluorinatedGlass, ::Any)
softening_temperature
stiffness_longitudinal(::AbstractMaterial, ::Any)
poisson_ratio
youngs_modulus
velocity_acoustic
```

### Guided mode

```@docs; canonical=false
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
cross_section_report(::StepIndexCrossSection)
```

## Local birefringence

### Cross-section mechanisms

```@docs; canonical=false
FiberCS._birefringence_bending(::StepIndexCrossSection, ::Any, ::Any)
FiberCS._birefringence_core_noncircularity(::StepIndexCrossSection, ::Any, ::Any)
FiberCS._birefringence_tension_axial(::StepIndexCrossSection, ::Any, ::Any)
FiberCS._birefringence_thermal_stress_asymmetric(::StepIndexCrossSection, ::Any, ::Any)
n_shift_stress_thermal(::StepIndexCrossSection, ::Any, ::Any)
n_shift_stress_thermal_dw(::StepIndexCrossSection, ::Any, ::Any)
n_shift_tension_axial(::StepIndexCrossSection, ::Any, ::Any)
β_shift_stress_bend(::StepIndexCrossSection, ::Any, ::Any)
```

### Generators along a fiber

```@docs; canonical=false
generator_K(::Fiber, ::Real)
generator_K(::Fiber, ::StepIndexCrossSection, ::Real)
generator_Kω(::Fiber, ::Real)
generator_Kω(::Fiber, ::StepIndexCrossSection, ::Real)
linear_birefringence_generator(::Any, ::Any, ::Any)
circular_birefringence_generator(::Any)
```
