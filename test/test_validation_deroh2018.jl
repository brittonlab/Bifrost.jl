"""
test_validation_deroh2018.jl — validation against Table 1 of bibkey:deroh2018a.

Table 1 tabulates optoacoustic parameters at 1.55 μm for five GeO₂-doped core fibers
(3.6, 21, 53, 75, 98 mol%). Only the 3.6 mol% fiber — a standard SMF-28, matching the
`SMF28()` preset — lies inside the SiGe material model's 0–5 mol% doping validity
range, so it carries the quantitative comparison. The pure-GeO₂ endpoint material is
checked against the 98 mol% column's bulk properties; the remaining columns are out of
model scope by design.

Provenance of the Table 1 values, from the paper's text: n_eff and A_eff are computed
with a finite-element mode solver (COMSOL, version not stated), so they are tagged
T-COMPARE; the Brillouin frequency shift and linewidth are measured, so they are tagged
T-VALIDATION. For the loss, refractive index, density and longitudinal acoustic
velocity the paper does not say whether each is measured, fitted or computed
(provenance not stated); they are tagged T-VALIDATION as tabulated published values,
and their tolerances are code-side and unchanged, not derived from a stated data
uncertainty.

Known, documented mismatches (not tested against Table 1):

- Brillouin linewidth: `brillouin_linewidth` returns the fused-silica value (25 MHz)
  across the ≤5 mol% range; the paper measures 28 MHz for SMF-28 (rising to 98 MHz at
  98 mol%). The doping law is a material-layer hook, not yet populated.
- Peak Brillouin gain: the bulk material expression omits optical–acoustic overlap
  and polarization evolution. The modal peak is ≈0.333 W⁻¹m⁻¹ with the default
  25 MHz linewidth, or ≈0.297 W⁻¹m⁻¹ with `linewidth_Hz=28e6`, versus the reported
  0.23 W⁻¹m⁻¹. The corresponding 3 m threshold estimates are ≈43.2 and 43.7 dBm
  versus the reported 44.8 dBm. The remaining gain discrepancy is unresolved;
  supplying the measured linewidth does not establish absolute-gain validation.
"""

using Test
using Bifrost

@testset "Deroh 2018 Table 1: 3.6 mol% (SMF-28) column" begin
    # bibkey:deroh2018a, Table 1, first column (SMF-28, values at 1.55 μm). Each
    # assertion carries its own category below.
    xs = SMF28()
    λ = 1550e-9
    T = 297.15

    # T-VALIDATION (provenance not stated): loss 0.21 dB/km; the SMF-28e+ datasheet fit
    # gives 0.20 dB/km at 1550 nm.
    @test smf28_attenuation_dB_per_km(λ) ≈ 0.21 atol = 0.02

    # T-VALIDATION (provenance not stated): core index, tabulated to four figures.
    @test n_core(xs, λ, T) ≈ 1.449 atol = 2e-3

    # T-COMPARE: n_eff from COMSOL (finite-element mode solve, version not stated)
    # against Bifrost's scalar LP01 mode.
    @test n_phase_eff(xs, λ, T) ≈ 1.446 atol = 2e-3

    # T-COMPARE: effective area 78.3 μm² from COMSOL (version not stated); the modified-
    # Marcuse estimate is ≈79.4 μm².
    @test mode_area_eff(xs, λ, T) ≈ 78.3e-12 rtol = 0.05

    # T-VALIDATION (provenance not stated): core density; molar-linear mixing gives 2252
    # kg/m³ vs the tabulated 2210.
    @test density(xs.core_material, T) ≈ 2210.0 rtol = 0.025

    # T-VALIDATION (provenance not stated): longitudinal acoustic velocity; the Kobyakov
    # doping law gives 5777 m/s vs the tabulated 5960 — a known ≈3 % bulk-velocity offset
    # (see step-index.jl note).
    @test velocity_acoustic(xs.core_material, T) ≈ 5960.0 rtol = 0.04

    # T-VALIDATION (measured, heterodyne detection): Brillouin shift 10.85 GHz; the guided
    # L01 solve lands within 1 %.
    @test brillouin_freq_shift(xs, λ, T) ≈ 10.85e9 rtol = 0.01
end

@testset "Deroh 2018 Table 1: 98 mol% column vs pure-GeO₂ endpoint" begin
    # T-VALIDATION (provenance not stated for density, velocity and index):
    # bibkey:deroh2018a, Table 1, last column (98 mol% GeO₂ core). Bulk core properties only
    # — the mixed-glass model cannot represent this fiber, but at 98 mol% the pure-germania
    # endpoint material is a fair bulk proxy (2 % silica remainder).
    λ = 1550e-9
    T = 297.15
    ge = GeO2()
    @test density(ge, T) ≈ 3596.0 rtol = 0.01
    @test velocity_acoustic(ge, T) ≈ 3898.0 rtol = 0.02
    @test refractive_index(ge, λ, T) ≈ 1.601 rtol = 0.01
end

@testset "Deroh 2018 Table 1: high-doping columns are out of model scope" begin
    # T-GUARDRAIL: the 21–98 mol% fibers of Table 1 exceed the SiGe doping validity
    # range (0–5 mol%); the constructor must reject them rather than extrapolate the
    # low-doping mixing laws.
    for x_ge in (0.21, 0.53, 0.75, 0.98)
        @test_throws ArgumentError SilicaGermaniaGlass(x_ge)
    end
end
