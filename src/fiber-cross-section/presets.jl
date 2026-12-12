"""
Preset cross sections for widely used step-index fibers.

Each function returns a fresh `StepIndexCrossSection` configured with the
approximate datasheet geometry and a tuned GeO2 mole fraction whose effect
on `numerical_aperture` lands within the published spec tolerance. The
mole fractions are model fits, not vendor-disclosed compositions. Pass
`ellipticity_axis_ratio` / `ellipticity_axis_angle` kwargs to construct an
elliptical-core variant; all other geometry is fixed by the preset.
"""

"""
    SMF28(; ellipticity_axis_ratio=1.0, ellipticity_axis_angle=0.0)

Preset for Corning SMF-28-class single-mode telecom fiber (ITU-T G.652.D).
Geometry: 8.2 µm core diameter, the typical value of [bibkey:corning2024a](@cite),
125 µm cladding diameter, GeO2 core dopant ~3.6 mol%, pure-silica cladding. Calibrated
to reproduce the published mode-field diameter at 1310 / 1550 nm. Its LP11 cutoff, as
[`cutoff_wavelength`](@ref) computes it, is about 1306 nm at 295 K; this is the theoretical
fiber cutoff, not the cable cutoff (< 1260 nm) that the datasheet specifies.
"""
function SMF28(;
    ellipticity_axis_ratio::Real = 1.0,
    ellipticity_axis_angle::Real = 0.0,
)
    return StepIndexCrossSection(
        SilicaGermaniaGlass(0.036),
        SilicaGermaniaGlass(0.0),
        8.2e-6,
        125e-6;
        manufacturer = "Corning",
        model_number = "SMF-28",
        ellipticity_axis_ratio = ellipticity_axis_ratio,
        ellipticity_axis_angle = ellipticity_axis_angle,
    )
end

"""
    HI1060(; ellipticity_axis_ratio=1.0, ellipticity_axis_angle=0.0)

Preset for Corning HI 1060 single-mode fiber, optimized for 980–1060 nm
applications. Geometry: 5.3 µm core diameter, 125 µm cladding diameter,
GeO2 core dopant ~5.0 mol%, pure-silica cladding. Its intended operating
wavelength, near 1060 nm, lies below the range of the germania glass model,
1300–1700 nm, so every wavelength-dependent property throws an `ArgumentError` there and
can be evaluated only from 1300 nm up. The geometry and numerical aperture match the
published datasheet within tolerance.
"""
function HI1060(;
    ellipticity_axis_ratio::Real = 1.0,
    ellipticity_axis_angle::Real = 0.0,
)
    return StepIndexCrossSection(
        SilicaGermaniaGlass(0.050),
        SilicaGermaniaGlass(0.0),
        5.3e-6,
        125e-6;
        manufacturer = "Corning",
        model_number = "HI 1060",
        ellipticity_axis_ratio = ellipticity_axis_ratio,
        ellipticity_axis_angle = ellipticity_axis_angle,
    )
end

# ── SMF-28 datasheet attenuation ────────────────────────────────────────────
#
# EMPIRICAL, not first-principles: a two-parameter fit to the Corning SMF-28e+
# datasheet attenuation points (1310 / 1383 / 1490 / 1550 / 1625 nm) — a Rayleigh
# 1/λ⁴ scattering term plus a flat IR-absorption floor. The functional form is
# representative of silica single-mode telecom fibre generally, but the two
# coefficients are SMF-28-specific.

const SMF28_RAYLEIGH_COEFF = 0.78    # dB·km⁻¹·μm⁴, Rayleigh prefactor (EMPIRICAL)
const SMF28_IR_FLOOR       = 0.065   # dB·km⁻¹, IR-absorption floor    (EMPIRICAL)

"""
    SMF28_ATTENUATION_VALIDITY

Calibration band for [`smf28_attenuation_dB_per_km`](@ref): the datasheet
points span 1310–1625 nm and the fit is used across the G.652 operating
window, 1260–1700 nm. Bounds are an estimate, like the material-model
validity ranges.
"""
const SMF28_ATTENUATION_VALIDITY = ValidRange(1260e-9, 1700e-9, "wavelength")

"""
    smf28_attenuation_dB_per_km(λ) -> dB/km

Empirical Corning SMF-28e+ power attenuation `α(λ) = 0.78/(λ[μm])⁴ + 0.065`, in
dB/km.

**Not a first-principles model** — a two-parameter fit (Rayleigh `1/λ⁴` plus an
IR-absorption floor) to the SMF-28e+ datasheet. Representative values: ≈0.33
dB/km at 1310 nm, ≈0.20 dB/km at 1550 nm, ≈0.18 dB/km at 1625 nm. `λ` (metres)
must lie in the calibration band [`SMF28_ATTENUATION_VALIDITY`](@ref); pass a
measured attenuation where accuracy matters.
"""
function smf28_attenuation_dB_per_km(λ)
    _check_range(λ, SMF28_ATTENUATION_VALIDITY)
    λ_um = λ * 1e6
    return SMF28_RAYLEIGH_COEFF / λ_um^4 + SMF28_IR_FLOOR
end

"""
    smf28_attenuation(λ) -> 1/m

Empirical Corning SMF-28e+ power attenuation coefficient `α` in 1/m, converted
from [`smf28_attenuation_dB_per_km`](@ref) by
`α[1/m] = α[dB/km] / (10·log₁₀ e) / 1000`.

This is the form the nonlinear effective-length expressions consume,
`L_eff = (1 − e^{−αL}) / α`. Broadcast over a wavelength array with
`smf28_attenuation.(λs)`. See [`smf28_attenuation_dB_per_km`](@ref) for the
empirical-fit caveat and the validity band.
"""
smf28_attenuation(λ) = smf28_attenuation_dB_per_km(λ) / (10 * log10(ℯ)) / 1e3

# ── ITU-T standard wavelength bands ─────────────────────────────────────────

"""
    FiberBands()

Standard ITU-T wavelength bands used in optical fiber communications, each
stored as a [`ValidRange`](@ref) in metres:

| Band | Description            | Wavelength range   |
|:---- |:----------------------- |:------------------ |
| O    | Original                 | 1260–1360 nm        |
| E    | Extended                 | 1360–1460 nm        |
| S    | Short wavelengths        | 1460–1530 nm        |
| C    | Conventional             | 1530–1565 nm        |
| L    | Long wavelengths         | 1565–1625 nm        |
| U    | Ultralong wavelengths    | 1625–1675 nm        |

See [`fiber_band`](@ref) to look up the band letter for a given wavelength.
"""
struct FiberBands
    O::ValidRange
    E::ValidRange
    S::ValidRange
    C::ValidRange
    L::ValidRange
    U::ValidRange
end

FiberBands() = FiberBands(
    ValidRange(1260e-9, 1360e-9, "O-band wavelength"),
    ValidRange(1360e-9, 1460e-9, "E-band wavelength"),
    ValidRange(1460e-9, 1530e-9, "S-band wavelength"),
    ValidRange(1530e-9, 1565e-9, "C-band wavelength"),
    ValidRange(1565e-9, 1625e-9, "L-band wavelength"),
    ValidRange(1625e-9, 1675e-9, "U-band wavelength"),
)

"""
    FIBER_BANDS

The standard [`FiberBands`](@ref) singleton, `FiberBands()`. Access a band's
[`ValidRange`](@ref) by field, e.g. `FIBER_BANDS.C`.
"""
const FIBER_BANDS = FiberBands()

const FIBER_BANDS_VALIDITY = ValidRange(1260e-9, 1675e-9, "wavelength")

"""
    fiber_band(λ) -> Symbol

Return the ITU-T band letter (`:O`, `:E`, `:S`, `:C`, `:L`, or `:U`) whose
range in [`FIBER_BANDS`](@ref) contains `λ` (metres). Throws an
`ArgumentError` via `_check_range` if `λ` falls outside the combined
O–U range [1260, 1675] nm.
"""
function fiber_band(λ)
    _check_range(λ, FIBER_BANDS_VALIDITY)
    for band in (:O, :E, :S, :C, :L, :U)
        r = getfield(FIBER_BANDS, band)
        r.lo <= λ <= r.hi && return band
    end
    throw(ArgumentError("wavelength = $(λ) does not fall within any standard fiber band"))
end
