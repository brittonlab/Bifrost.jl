using Test
using Bifrost

const T_ROOM_K = 297.15

# -----------------------------------------------------------------------------
# T-GUARDRAIL: preset construction
# -----------------------------------------------------------------------------

@testset "preset construction" begin
    for (ctor, label) in (
        (SMF28, "SMF-28"),
        (HI1060, "HI 1060"),
    )
        xs = ctor()
        @test xs isa StepIndexCrossSection
        @test xs.manufacturer == "Corning"
        @test xs.model_number == label
        @test xs.core_diameter_m < xs.cladding_diameter_m
        @test xs.ellipticity_axis_ratio == 1.0
        @test xs.ellipticity_axis_angle == 0.0

        # Override kwargs propagate to the struct.
        xs_ell = ctor(ellipticity_axis_ratio = 1.05, ellipticity_axis_angle = π / 7)
        @test xs_ell.ellipticity_axis_ratio == 1.05
        @test xs_ell.ellipticity_axis_angle == π / 7
        # Geometry and materials are otherwise unchanged.
        @test xs_ell.core_diameter_m == xs.core_diameter_m
        @test xs_ell.cladding_diameter_m == xs.cladding_diameter_m
    end
end

@testset "bend-radius floor ≫ cladding radius (T-GUARDRAIL)" begin
    # The operating envelope requires R ≫ r_cladding, and the fiber bend-radius floor is
    # where that is enforced. Catches a lowered floor, or a preset whose cladding is too
    # thick for it. "≫" is read as a factor of 50: arbitrary, dominated by the bend
    # birefringence keeping only its (r_cladding/R)² term.
    floor_m = Bifrost._PHYSICAL_FIBER_BEND_RADIUS_M_MIN
    for ctor in (SMF28, HI1060)
        @test floor_m >= 50 * r_cladding(ctor())
    end
end

# -----------------------------------------------------------------------------
# T-VALIDATION: SMF-28 against the Corning SMF-28e+ datasheet, bibkey:corning2024a.
# Each tolerance is the datasheet's own window, so the model is held to the specification:
#   MFD @ 1310 nm            9.2 ± 0.4 µm   Petermann-II spot size, the quantity MFD
#   MFD @ 1550 nm            10.4 ± 0.5 µm  measurements report
#   Zero-dispersion λ_0      1304 – 1324 nm
#   Zero-dispersion slope    ≤ 0.092 ps/(nm²·km)
#   NA                       0.14, from the 1 % power point of a one-dimensional far-field
#                            scan at 1310 nm; tolerance ±0.005, the two-figure rounding
#   Dispersion @ 1550 nm     ≤ 18 ps/(nm·km);  @ 1625 nm  ≤ 22 ps/(nm·km)
#   Effective group index    1.4674 @ 1310 nm, 1.4679 @ 1550 nm (no temperature stated)
# The cable cutoff (≤ 1260 nm) is measured on bent, cabled fiber and is not compared with
# the theoretical LP11 cutoff; a guardrail on the theoretical cutoff stands in its place.
# -----------------------------------------------------------------------------

# Petermann-II mode field diameter (µm): aeff is normalized to r_core², so the spot
# radius is w = r_core·sqrt(aeff(V)/π) and MFD = 2w.
mfd_um(xs, λ_m, T_K) =
    2e6 * r_core(xs) *
    sqrt(aeff(normalized_frequency(xs, λ_m, T_K); variant = :petermann) / π)

@testset "SMF28 datasheet validation" begin
    xs = SMF28()

    # Single-mode at 1550 nm (V < LP11 cutoff).
    @test normalized_frequency(xs, 1550e-9, T_ROOM_K) < 2.405
    @test normalized_frequency(xs, 1310e-9, T_ROOM_K) < 2.405

    # T-VALIDATION: MFD within the datasheet windows (Bifrost: 8.87 and 10.05 µm).
    @test mfd_um(xs, 1310e-9, T_ROOM_K) ≈ 9.2 atol = 0.4
    @test mfd_um(xs, 1550e-9, T_ROOM_K) ≈ 10.4 atol = 0.5

    # T-VALIDATION: far-field NA at the 1 % power point of a Gaussian mode,
    # exp(−2θ²/θ₀²) = 0.01 with θ₀ = λ/(πw), so NA = sin(√(ln(100)/2)·θ₀). Tolerance is the
    # datasheet's rounding; the Gaussian far-field approximation is not separately
    # budgeted. Bifrost: 0.1422.
    λ_na = 1310e-9
    V_na = normalized_frequency(xs, λ_na, T_ROOM_K)
    w_na = r_core(xs) * sqrt(aeff(V_na; variant = :petermann) / π)
    NA_farfield = sin(sqrt(log(100) / 2) * λ_na / (π * w_na))
    @test NA_farfield ≈ 0.14 atol = 0.005

    # T-GUARDRAIL: the theoretical LP11 cutoff lies below the 1310 nm band edge, so the
    # fiber is single-mode across the datasheet's bands. Bifrost: 1305.7 nm.
    @test cutoff_wavelength(xs, T_ROOM_K) < 1310e-9

    # T-VALIDATION: zero-dispersion wavelength and slope. D(λ) is bisected on 1301–1400 nm
    # (the material model covers 1300–1700 nm; the derivative needs 1 nm of room). Units:
    # 1 ps/(nm·km) = 1e-6 s/m², 1 ps/(nm²·km) = 1e3 s/m³. The slope is a central
    # difference at ±1 nm; its truncation error is arbitrary, dominated by D''' and
    # far below the 0.092 bound. Bifrost: λ_0 = 1316.7 nm, S_0 = 0.0863.
    D(λ) = dispersion_parameter(xs, λ, T_ROOM_K)
    lo, hi = 1301e-9, 1400e-9
    for _ in 1:60
        mid = (lo + hi) / 2
        D(lo) * D(mid) <= 0 ? (hi = mid) : (lo = mid)
    end
    λ_0 = (lo + hi) / 2
    S_0 = (D(λ_0 + 1e-9) - D(λ_0 - 1e-9)) / 2e-9
    @test 1304e-9 <= λ_0 <= 1324e-9
    @test S_0 <= 0.092e3

    # Chromatic dispersion upper bounds from the Corning datasheet.
    # Scale the datasheet bounds in ps/(nm·km) by 1e-6 to obtain SI units (s/m²).
    D_1550 = dispersion_parameter(xs, 1550e-9, T_ROOM_K)
    D_1625 = dispersion_parameter(xs, 1625e-9, T_ROOM_K)
    @test D_1550 < 18.0e-6
    @test D_1625 < 22.0e-6
    # Dispersion is positive and monotonically increasing across the C+L
    # band (datasheet behavior; the model's zero-dispersion λ_0 sits just
    # above 1310 nm).
    @test D_1550 > 0.0
    @test D_1625 > D_1550

    # Zero-dispersion lies in the 1300-nm window: at 1310 nm, |D| is small
    # (a few ps/(nm·km), i.e. a few ×1e-6 s/m²) and well separated from the
    # 1550-nm value.
    D_1310 = dispersion_parameter(xs, 1310e-9, T_ROOM_K)
    @test abs(D_1310) < 5.0e-6
    @test D_1550 > D_1310

    # Effective group index near the Corning PI1463 values (1.4674 @
    # 1310 nm, 1.4679 @ 1550 nm). The absolute tolerance allows for uncertainty in the
    # modeled refractive index. Compare the drawn fiber with the total index,
    # including frozen draw stress.
    @test n_group_total(xs, 1310e-9, T_ROOM_K) ≈ 1.4674 atol = 1.0e-3
    @test n_group_total(xs, 1550e-9, T_ROOM_K) ≈ 1.4679 atol = 1.0e-3

    # A slightly elliptical SMF-28 (ε = 1.005) has a meter-scale beat length at 1550 nm.
    xs_ell = SMF28(ellipticity_axis_ratio = 1.005)
    Δβ_ell = birefringence_core_noncircularity(xs_ell, 1550e-9, T_ROOM_K)
    beat_length_m = 2π / abs(Δβ_ell)
    @test 1.0 < beat_length_m < 50.0
end

# -----------------------------------------------------------------------------
# T-VALIDATION: SMF-28 attenuation against the Corning SMF-28e+ datasheet.
# -----------------------------------------------------------------------------

@testset "SMF28 attenuation" begin
    # Datasheet attenuation points (dB/km), reproduced by the 0.78/λ⁴ + 0.065 fit.
    @test smf28_attenuation_dB_per_km(1310e-9) ≈ 0.330 rtol = 2e-2
    @test smf28_attenuation_dB_per_km(1550e-9) ≈ 0.200 rtol = 2e-2
    @test smf28_attenuation_dB_per_km(1625e-9) ≈ 0.177 rtol = 2e-2

    # Monotonic decrease across the C+L band (Rayleigh 1/λ⁴ tail above the floor).
    @test smf28_attenuation_dB_per_km(1310e-9) >
          smf28_attenuation_dB_per_km(1550e-9) >
          smf28_attenuation_dB_per_km(1625e-9)

    # dB/km → 1/m power-attenuation conversion (≈4.6e-5 1/m at 1550 nm).
    @test smf28_attenuation(1550e-9) ≈
          smf28_attenuation_dB_per_km(1550e-9) / (10 * log10(ℯ)) / 1e3
    @test smf28_attenuation(1550e-9) ≈ 4.6e-5 rtol = 2e-2

    # T-GUARDRAIL: wavelengths outside the calibration band throw.
    @test_throws ArgumentError smf28_attenuation(1200e-9)
    @test_throws ArgumentError smf28_attenuation_dB_per_km(1750e-9)
end

# -----------------------------------------------------------------------------
# T-VALIDATION: HI 1060 against Corning HI 1060 public datasheet specs.
# Reference values (typical, publicly published):
#   NA                       0.14
#   MFD @ 1060 nm            ~6.2 µm
#   Cutoff wavelength        920 ± 50 nm
# Both the operating wavelength (~1060 nm) and the cutoff are below the
# material model's Sellmeier validity range (1300–1700 nm); the validation
# uses 1310 nm — the lowest in-range wavelength — to confirm that the
# geometric NA and single-mode behavior match the datasheet. The HI 1060
# docstring explicitly calls this out.
# -----------------------------------------------------------------------------

@testset "HI1060 datasheet validation" begin
    xs = HI1060()

    # NA at 1310 nm should match the 0.14 datasheet figure to within model
    # tolerance; NA is only weakly wavelength-dependent in this regime, so
    # this is a fair proxy for the 1060 nm value.
    na_1310 = numerical_aperture(xs, 1310e-9, T_ROOM_K)
    @test na_1310 ≈ 0.14 atol = 0.02

    # Strongly single-mode at telecom λ (the fiber's design point is
    # ~1060 nm, where V is even smaller still).
    @test normalized_frequency(xs, 1310e-9, T_ROOM_K) < 2.405
    @test normalized_frequency(xs, 1550e-9, T_ROOM_K) < 2.405

    # Smaller core ⇒ MFD < SMF-28's MFD at the same wavelength.
    @test mfd_um(xs, 1310e-9, T_ROOM_K) < mfd_um(SMF28(), 1310e-9, T_ROOM_K)

    # The cutoff wavelength sits below the material-model validity floor
    # (datasheet ~920 nm), so a direct bisection in the in-range window
    # cannot bracket the LP11 cutoff: confirm the fiber is single-mode all
    # the way down to the lower validity limit.
    @test_throws ArgumentError cutoff_wavelength(xs, T_ROOM_K)
    @test normalized_frequency(xs, 1300e-9, T_ROOM_K) < 2.405
end
