using Test
using Bifrost
using Bifrost: TEST_ARB_1em8, TEST_ARB_1em10, TEST_ARB_1em12, TEST_GUARD_FINITE_DIFFERENCE,
               TEST_GUARD_ROUNDING
using MonteCarloMeasurements: Particles
using QuadGK: quadgk

# The reference helpers below share algebra with the implementation. The published
# magnitude checks and scaling laws exercise the model independently.

const TEST_C = 299_792_458.0
const TEST_V_CUTOFF = 2.405

reference_indices(fiber, λ_m, T_K) = (
    refractive_index(fiber.core_material, λ_m, T_K),
    refractive_index(fiber.cladding_material, λ_m, T_K)
)

reference_k0(λ_m) = 2π / λ_m

function reference_v(fiber, λ_m, T_K)
    n₀, n₁ = reference_indices(fiber, λ_m, T_K)
    return r_core(fiber) * reference_k0(λ_m) * sqrt(n₀^2 - n₁^2)
end

# U is Bifrost's `waveguide_factor`, which "StepIndexCrossSection LP01 eigenvalue" checks
# against an independent root.
function reference_beta(fiber, λ_m, T_K)
    n₀, _ = reference_indices(fiber, λ_m, T_K)
    U = waveguide_factor(reference_v(fiber, λ_m, T_K))
    return sqrt((n₀^2) * reference_k0(λ_m)^2 - U^2 / r_core(fiber)^2)
end

reference_neff(fiber, λ_m, T_K) = reference_beta(fiber, λ_m, T_K) / reference_k0(λ_m)

function reference_ng(fiber, λ_m, T_K; dλ = 0.1e-9)
    n_minus = reference_neff(fiber, λ_m - dλ, T_K)
    n_plus = reference_neff(fiber, λ_m + dλ, T_K)
    return reference_neff(fiber, λ_m, T_K) - λ_m * (n_plus - n_minus) / (2dλ)
end

function reference_d(fiber, λ_m, T_K; dλ = 0.1e-9)
    n_minus = reference_neff(fiber, λ_m - dλ, T_K)
    n_center = reference_neff(fiber, λ_m, T_K)
    n_plus = reference_neff(fiber, λ_m + dλ, T_K)
    return -λ_m / TEST_C * (n_plus - 2n_center + n_minus) / dλ^2
end

function reference_beta2(fiber, λ_m, T_K; dλ = 0.1e-9)
    return -(λ_m^2 / (2π * TEST_C)) * reference_d(fiber, λ_m, T_K; dλ = dλ)
end

function reference_eccentricity_squared(axis_ratio)
    ε = Float64(axis_ratio)
    return 1 - inv(ε)^2
end

function reference_birefringence_core_noncircularity(fiber, λ_m, T_K; axis_ratio)
    n₀, n₁ = reference_indices(fiber, λ_m, T_K)
    v = reference_v(fiber, λ_m, T_K)
    e2 = reference_eccentricity_squared(axis_ratio)
    χ = 1 - n₁^2 / n₀^2
    return (e2 * χ^(3 / 2)) / r_core(fiber) *
           (4 / v^3) * log(v)^3 / (1 + log(v))
end

# The modal weight (n/n_eff)·q_B, q_B = 1 − U²/V² + [ln V/(1 + ln V)]·(U²/V²)·K₀²/K₁², with
# K₀ and K₁ from bessel_trapezoid.jl.
function reference_birefringence_thermal_stress_asymmetric(fiber, λ_m, T_K; axis_ratio)
    ε = Float64(axis_ratio)
    n₀, _ = reference_indices(fiber, λ_m, T_K)
    β = reference_beta(fiber, λ_m, T_K)
    v = reference_v(fiber, λ_m, T_K)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    α₀ = cte(fiber.core_material, T_K)
    α₁ = cte(fiber.cladding_material, T_K)
    T_soft = softening_temperature(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    k0 = reference_k0(λ_m)
    s = r_core(fiber)^2 * (n₀^2 * k0^2 - β^2) / v^2
    w = sqrt(v^2 * (1 - s))
    q_B = 1 - s + log(v) / (1 + log(v)) * s * (_bessel_K(0, w) / _bessel_K(1, w))^2
    prefactor = k0 * n₀ / (β / k0) * q_B
    stress_factor = 0.5 * n₀^3 * (p11 - p12) * (1 + ν) * (α₁ - α₀) *
                    (T_soft - T_K) / (1 - ν)
    return prefactor * stress_factor * ((ε - 1) / (ε + 1))
end

function reference_birefringence_bending(fiber, λ_m, T_K; bend_curvature_per_m)
    n₀, _ = reference_indices(fiber, λ_m, T_K)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    r = r_cladding(fiber)
    return reference_k0(λ_m) * (n₀^3 / 2) * (p11 - p12) * (1 + ν) * 0.5 *
           (r * bend_curvature_per_m)^2
end

function reference_birefringence_tension_axial(fiber, λ_m, T_K; bend_curvature_per_m,
                                               axial_tension_N)
    n₀, _ = reference_indices(fiber, λ_m, T_K)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    ν = poisson_ratio(fiber.core_material, T_K)
    E = youngs_modulus(fiber.core_material, T_K)
    r = r_cladding(fiber)
    tension_term = ((2 - 3ν) / (1 - ν)) * (r * bend_curvature_per_m) *
                   (axial_tension_N / (π * r^2 * E))
    return reference_k0(λ_m) * (n₀^3 / 2) * (p11 - p12) * (1 + ν) * tension_term
end

function reference_photoelastic_response_to_twist_birefringence(
    fiber, λ_m, T_K; twist_rate_rad_per_m
)
    n_core, _ = reference_indices(fiber, λ_m, T_K)
    p11, p12 = photoelastic_constants(fiber.core_material, T_K)
    # Photoelastic circular response only (no geometric "1"): Δβc = g·τ_m with
    # g = n²(p₁₁ − p₁₂)/2. The geometric rotation is carried by twist_phase.
    return (n_core^2 / 2) * (p11 - p12) * twist_rate_rad_per_m
end

reference_dλ_dω(λ_meters) = -(λ_meters^2) / (2π * TEST_C)

function finite_difference_dω(f, λ_meters; dλ = 1e-12)
    df_dλ = (f(λ_meters + dλ) - f(λ_meters - dλ)) / (2dλ)
    return df_dλ * reference_dλ_dω(λ_meters)
end

const SMF_LIKE_FIBER = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    manufacturer = "Corning",
    model_number = "SMF-like"
)

@testset "StepIndexCrossSection reference formulas" begin
    fiber = SMF_LIKE_FIBER
    λ = 1550e-9
    T = 297.15

    @test fiber.manufacturer == "Corning"
    @test fiber.model_number == "SMF-like"

    n₀, n₁ = reference_indices(fiber, λ, T)
    @test n₀ > n₁

    @test numerical_aperture(fiber, λ, T) ≈
          sqrt(n₀^2 - n₁^2) atol = TEST_GUARD_ROUNDING
    @test n_difference(fiber, λ, T) ≈
          (n₀ - n₁) / n₁ atol = TEST_GUARD_ROUNDING
    @test normalized_frequency(fiber, λ, T) ≈
          reference_v(fiber, λ, T) rtol = TEST_GUARD_ROUNDING
    @test propagation_constant(fiber, λ, T) ≈
          reference_beta(fiber, λ, T) rtol = TEST_GUARD_ROUNDING
    # The references are the bare LP₀₁ mode, so they check the `_eff` forms;
    # `n_phase_total` adds the draw stress (see "guided-mode index departs from bare
    # LP₀₁").
    FCS = Bifrost.FiberCS
    @test n_phase_eff(fiber, λ, T) ≈ reference_neff(fiber, λ, T) rtol = TEST_GUARD_ROUNDING
    @test n_group_eff(fiber, λ, T) ≈ reference_ng(fiber, λ, T) rtol = TEST_ARB_1em10
    @test FCS._dispersion_parameter(n_phase_eff, fiber, λ, T, 0.1e-9) ≈
          reference_d(fiber, λ, T) rtol = TEST_GUARD_ROUNDING
    # T-GUARDRAIL: β₂ is returned in SI units, s²/m.
    @test FCS._group_velocity_dispersion_parameter(
              n_phase_eff, fiber, λ, T, 0.1e-9) ≈
          reference_beta2(fiber, λ, T) rtol = TEST_GUARD_ROUNDING

    # SMF-like sanity checks inspired by the operating regime discussed in the paper.
    @test 1.5 < normalized_frequency(fiber, λ, T) < TEST_V_CUTOFF
    # D is returned in SI units (s/m^2); 1 ps/(nm km) = 1e-6 s/m^2.
    @test 8e-6 < dispersion_parameter(fiber, λ, T) < 20e-6
end

@testset "StepIndexCrossSection effective mode area" begin
    fiber = SMF_LIKE_FIBER
    λ = 1550e-9
    T = 297.15
    V = normalized_frequency(fiber, λ, T)

    # T-PHYSICS: aeff is π(w/r₀)² for a spot size w. The :marcuse_gaussian variant is
    # the three-term Marcuse Gaussian 1/e radius (bibkey:marcuse1978a, Eq. 15). The
    # reference reproduces the formula independently from V.
    w_over_r_mg = 0.65 + 1.619 / V^1.5 + 2.879 / V^6
    @test aeff(V; variant = :marcuse_gaussian) ≈ π * w_over_r_mg^2 rtol =
        TEST_GUARD_ROUNDING

    # T-PHYSICS: the :petermann variant is the extension in bibkey:hussey1985a: the
    # Marcuse Gaussian radius minus (0.016 + 1.561/V^7), so the spot size is strictly
    # smaller than Gaussian.
    w_over_r_p2 = w_over_r_mg - 0.016 - 1.561 / V^7
    @test aeff(V; variant = :petermann) ≈ π * w_over_r_p2^2 rtol = TEST_GUARD_ROUNDING
    @test aeff(V; variant = :petermann) < aeff(V; variant = :marcuse_gaussian)

    # T-GUARDRAIL: the default is :petermann, the form mode_area_eff and
    # cross_section_report use, so the effective area has one form everywhere.
    @test aeff(V) == aeff(V; variant = :petermann)

    # T-GUARDRAIL: an unknown variant is rejected.
    @test_throws ArgumentError aeff(V; variant = :gaussian)
    # T-GUARDRAIL: Python has no Symbol type, so a variant may be a string.
    @test aeff(V; variant = "petermann") == aeff(V; variant = :petermann)
    @test mode_area_eff(fiber, λ, T; variant = "marcuse_gaussian") ==
          mode_area_eff(fiber, λ, T; variant = :marcuse_gaussian)
    @test_throws ArgumentError aeff(V; variant = "gaussian")

    # T-VALIDATION: the SMF-like MFD against the Corning SMF-28 datasheet (≈10.4 µm
    # at 1550 nm; Corning SMF-28 product information sheet). Tolerance reflects
    # datasheet precision plus single-step-index modeling slop, not solver precision.
    A_eff = aeff(V) * r_core(fiber)^2
    mfd_um = 2e6 * r_core(fiber) * sqrt(aeff(V) / π)
    @test 70e-12 < A_eff < 95e-12
    @test mfd_um ≈ 10.4 atol = 1.0
end

# Effective area of the exact LP₀₁ mode of a weakly guiding step-index fiber, sharing no
# code with Bifrost. With r in units of the core radius, ψ = J₀(ur)/J₀(u) in the core and
# K₀(wr)/K₀(w) outside, u² + w² = V², and u solves u·J₁(u)/J₀(u) = w·K₁(w)/K₀(w), the
# continuity of ψ and ψ′ at r = 1. The Bessel functions and u are bessel_trapezoid.jl's.
# Returns A_eff/r₀² = 2π·(∫ψ² r dr)²/∫ψ⁴ r dr and, as a check on the quadrature,
# ∫ψ² r dr against its closed form.
include(joinpath(@__DIR__, "bessel_trapezoid.jl"))

function _lp01_aeff_exact(V)
    u = _lp01_U_bisection(V)
    w = sqrt(V^2 - u^2)
    J0u, J1u, K0w, K1w = _bessel_J(0, u), _bessel_J(1, u), _bessel_K(0, w), _bessel_K(1, w)
    ψ(r) = r <= 1 ? _bessel_J(0, u * r) / J0u : _bessel_K(0, w * r) / K0w
    moment(p) = quadgk(r -> ψ(r)^p * r, 0, 1; rtol = 1e-9)[1] +
                quadgk(r -> ψ(r)^p * r, 1, Inf; rtol = 1e-9)[1]
    I2, I4 = moment(2), moment(4)
    I2_closed = (J0u^2 + J1u^2) / (2J0u^2) + (K1w^2 - K0w^2) / (2K0w^2)
    return (; aeff = 2π * I2^2 / I4, I2, I2_closed)
end

@testset "effective area against the exact LP01 mode (T-PHYSICS)" begin
    # The extremes of the calibrated band 1.2 ≤ V ≤ 2.4, the Petermann form's largest
    # error (near V = 1.6), and SMF-28 at 1550 nm (V ≈ 2.0).
    for V in (1.2, 1.6, 2.0, 2.4)
        exact = _lp01_aeff_exact(V)
        # T-PHYSICS (derivation guard): the quadrature reproduces the closed form
        # ∫ψ² r dr = (J₀² + J₁²)/(2J₀²) + (K₁² − K₀²)/(2K₀²) (Bessel recurrences).
        # Arbitrary, dominated by the quadrature rtol.
        @test exact.I2 ≈ exact.I2_closed rtol = 1e-7
        # T-PHYSICS: the Petermann form is within the 5% that the aeff docstring states.
        # Catches a coefficient drifting in the fit.
        @test abs(aeff(V; variant = :petermann) / exact.aeff - 1) <= 0.05
    end
    # T-PHYSICS: mode_area_eff's default is within the 5% its docstring states, for
    # SMF-28 at 1310 nm (V ≈ 2.4) and 1550 nm (V ≈ 2.0). Catches the default switching
    # to the Gaussian form (+7% at 1550 nm).
    xs = SMF28()
    for λ in (1310e-9, 1550e-9)
        exact = _lp01_aeff_exact(normalized_frequency(xs, λ, 297.15))
        @test abs(mode_area_eff(xs, λ, 297.15) / (exact.aeff * r_core(xs)^2) - 1) <= 0.05
    end
    # T-PHYSICS: the Gaussian form's excess over the exact area, as the aeff docstring
    # states it (3% at V = 2.4, 37% at V = 1.2); the tolerance is that rounding.
    @test aeff(2.4; variant = :marcuse_gaussian) / _lp01_aeff_exact(2.4).aeff - 1 ≈
          0.03 atol = 0.005
    @test aeff(1.2; variant = :marcuse_gaussian) / _lp01_aeff_exact(1.2).aeff - 1 ≈
          0.37 atol = 0.005
end

@testset "StepIndexCrossSection Bessel series" begin
    FCS = Bifrost.FiberCS
    # T-COMPARE against bessel_trapezoid.jl's integral representations, at the domain
    # ends and at the ends of the measured LP₀₁ range (U ∈ [0.967, 1.695],
    # W ∈ [0.196, 1.861]). Each side is accurate to 1e-14 or better, the series' worst
    # being K₀'s 9.6e-15 cancellation error.
    for x in (0.1, 0.5, 0.967, 1.3, 1.695, 1.9)
        J₀, J₁ = FCS._bessel_j01(x)
        @test J₀ ≈ _bessel_J(0, x) rtol = TEST_ARB_1em12
        @test J₁ ≈ _bessel_J(1, x) rtol = TEST_ARB_1em12
    end
    for x in (0.1, 0.196, 0.7, 1.3, 1.861, 2.1)
        K₀, K₁ = FCS._bessel_k01(x)
        @test K₀ ≈ _bessel_K(0, x) rtol = TEST_ARB_1em12
        @test K₁ ≈ _bessel_K(1, x) rtol = TEST_ARB_1em12
    end
    # T-GUARDRAIL: outside its domain each series throws, and an ensemble with one lane
    # outside throws too.
    @test_throws ArgumentError FCS._bessel_j01(-0.01)
    @test_throws ArgumentError FCS._bessel_j01(1.91)
    @test_throws ArgumentError FCS._bessel_j01(NaN)
    @test_throws ArgumentError FCS._bessel_k01(0.09)
    @test_throws ArgumentError FCS._bessel_k01(2.11)
    @test_throws ArgumentError FCS._bessel_k01(Particles([1.0, 2.2]))
end

@testset "StepIndexCrossSection LP01 eigenvalue" begin
    # T-COMPARE: U against the bisection root of bessel_trapezoid.jl, which shares no
    # code with the Newton solve or its Bessel series, at both ends of the solve's range,
    # the presets' V at 1310–1700 nm, and V = 1.4. Measured agreement ≤ 1.6e-15; Gloge's
    # closed form misses by ≥ 1.9e-3.
    for V in (1.0, 1.4, 1.849, 2.026, 2.397, 2.5)
        @test waveguide_factor(V) ≈ _lp01_U_bisection(V) rtol = TEST_ARB_1em12
    end
    # T-PHYSICS: U is a root of the LP₀₁ characteristic equation, the continuity of ψ and
    # ψ′ at the core boundary, U·J₁(U)/J₀(U) = W·K₁(W)/K₀(W), evaluated with the Bessel
    # functions of bessel_trapezoid.jl, which share nothing with the Newton solve, on 151
    # points spanning the range, both ends included. Each side is O(1); six Newton steps
    # leave the residual at 7.5e-15, three leave 5.4e-8, and Gloge's closed form
    # leaves 1.7e-4 to 0.15. The root also lies inside the guided-mode bounds
    # 0 < U < min(V, j₀₁), j₀₁ the first zero of J₀: U ≥ V is not guided, and U ≥ j₀₁
    # puts a node in the core.
    j₀₁ = 2.404825557695773
    for V in range(1.0, 2.5; length = 151)
        U = waveguide_factor(V)
        W = sqrt(V^2 - U^2)
        @test U * _bessel_J(1, U) / _bessel_J(0, U) -
              W * _bessel_K(1, W) / _bessel_K(0, W) ≈ 0.0 atol = TEST_ARB_1em12
        @test 0 < U < min(V, j₀₁)
    end
    # T-GUARDRAIL: dU/dV against a central difference of U, and inside (0, 1): U rises
    # with V, more slowly than V.
    h = 1e-5
    for V in (1.01, 1.4, 1.849, 2.026, 2.397, 2.49)
        U_dV = waveguide_factor_dV(V)
        @test U_dV ≈ (waveguide_factor(V + h) - waveguide_factor(V - h)) / 2h rtol =
              TEST_GUARD_FINITE_DIFFERENCE
        @test 0 < U_dV < 1
    end
    # T-GUARDRAIL: outside the range its Newton step count was measured on, it throws,
    # for a single value and for an ensemble with one lane outside.
    @test_throws ArgumentError waveguide_factor(0.99)
    @test_throws ArgumentError waveguide_factor(2.51)
    @test_throws ArgumentError waveguide_factor_dV(0.99)
    @test_throws ArgumentError waveguide_factor(Particles([2.0, 2.6]))
end

@testset "cross_section_report fields equal the public functions (T-GUARDRAIL)" begin
    # Each report field with a public function of the same name is that function's value,
    # exactly: the report computes nothing by a route of its own. Catches a field that
    # picks a different default, such as a different effective-area form.
    xs = SMF28(ellipticity_axis_ratio = 1.01)
    T = 296.15
    for λ in (1310e-9, 1550e-9)
        r = cross_section_report(xs; λ_m = λ, T_K = T)
        for (field, f) in (
            (:n_phase_eff, n_phase_eff), (:n_group_eff, n_group_eff),
            (:n_phase_total, n_phase_total), (:n_group_total, n_group_total),
            (:normalized_frequency, normalized_frequency),
            (:numerical_aperture, numerical_aperture),
            (:dispersion_parameter, dispersion_parameter),
            (:group_velocity_dispersion_parameter, group_velocity_dispersion_parameter),
            (:mode_area_eff_m2, mode_area_eff),
            (:birefringence_core_noncircularity_per_m, birefringence_core_noncircularity),
        )
            @test getfield(r, field) == f(xs, λ, T)
        end
        @test r.cutoff_wavelength_min_m == cutoff_wavelength(xs, T)
    end
end

@testset "StepIndexCrossSection cutoff behavior" begin
    fiber = SMF_LIKE_FIBER
    T = 297.15
    λ_cutoff = cutoff_wavelength(fiber, T)

    @test normalized_frequency(fiber, λ_cutoff, T) ≈ TEST_V_CUTOFF atol = 1e-6
    @test !is_single_mode(fiber, λ_cutoff - 1e-9, T)
    @test is_single_mode(fiber, λ_cutoff + 1e-9, T)

    # T-GUARDRAIL: the bisection defaults read the core material's wavelength window
    # rather than any global constant, and give the same result as passing them by hand.
    window = runtime_range(fiber.core_material).λ
    @test cutoff_wavelength(fiber, T; λ_min = window.lo, λ_max = window.hi) == λ_cutoff
end

@testset "cross_section_report bounds a cutoff outside the core glass window (T-GUARDRAIL)" begin
    # The report is returned when the LP11 cutoff lies outside the germania window, and
    # holds a bound there, never the window edge as a number; `cutoff_wavelength` still
    # throws. Catches a report that throws for these fibers, or that passes off the edge
    # as the cutoff.
    T = 297.15
    window = runtime_range(SilicaGermaniaGlass(0.036)).λ

    # Single-mode at 1550 nm, with its cutoff below 1.3 µm.
    below = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 7.5e-6, 125e-6)
    @test normalized_frequency(below, window.lo, T) < TEST_V_CUTOFF
    @test_throws ArgumentError cutoff_wavelength(below, T)
    r = cross_section_report(below; λ_m = 1550e-9, T_K = T)
    @test r.is_single_mode
    @test r.cutoff_wavelength_min_m === CutoffWavelengthBound(:below, window.lo)
    @test r.cutoff_wavelength_max_m === r.cutoff_wavelength_min_m
    @test occursin("cutoff_wavelength_min_m = below 1.3e-6, outside the wavelength window",
                   sprint(show, MIME("text/plain"), r))

    # Multimode at 1.7 µm, so its cutoff lies above the window; at 1.68 µm, V is still
    # within the range of the LP01 eigenvalue solve.
    above = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 10.9e-6, 125e-6)
    @test normalized_frequency(above, window.hi, T) > TEST_V_CUTOFF
    @test_throws ArgumentError cutoff_wavelength(above, T)
    # Multimode by construction, so the effective-area warnings are expected.
    r = @test_logs (:warn, r"calibrated") (:warn, r"single-mode cutoff") match_mode=:any (
        cross_section_report(above; λ_m = 1.68e-6, T_K = T))
    @test !r.is_single_mode
    @test r.cutoff_wavelength_max_m === CutoffWavelengthBound(:above, window.hi)
    @test occursin("cutoff_wavelength_max_m = above 1.7e-6, outside the wavelength window",
                   sprint(show, MIME("text/plain"), r))

    # A bound below ranks under every in-window cutoff, and one above ranks over them.
    lo = CutoffWavelengthBound(:below, window.lo)
    hi = CutoffWavelengthBound(:above, window.hi)
    extremes = Bifrost.FiberCS._cutoff_wavelength_extremes
    @test extremes(1.31e-6, lo) === (lo, 1.31e-6)
    @test extremes(hi, 1.69e-6) === (1.69e-6, hi)
    @test extremes(hi, lo) === (lo, hi)
    @test extremes(1.5e-6, 1.4e-6) === (1.4e-6, 1.5e-6)
    @test_throws ArgumentError CutoffWavelengthBound(:at, window.lo)
end

@testset "StepIndexCrossSection spectral derivatives" begin
    fiber = SMF_LIKE_FIBER
    λ = 1550e-9
    T = 297.15

    @test n_core(fiber, λ, T) ≈
          reference_indices(fiber, λ, T)[1] atol = TEST_GUARD_ROUNDING
    @test n_cladding(fiber, λ, T) ≈
          reference_indices(fiber, λ, T)[2] atol = TEST_GUARD_ROUNDING
    @test normalized_frequency_dω(fiber, λ, T) ≈
          finite_difference_dω(λp -> normalized_frequency(fiber, λp, T), λ) rtol =
          TEST_GUARD_FINITE_DIFFERENCE
    @test propagation_constant_dω(fiber, λ, T) ≈
          finite_difference_dω(λp -> propagation_constant(fiber, λp, T), λ) rtol =
          TEST_GUARD_FINITE_DIFFERENCE
    @test n_phase_eff_dw(fiber, λ, T) ≈
          finite_difference_dω(λp -> n_phase_eff(fiber, λp, T), λ) rtol =
          TEST_GUARD_FINITE_DIFFERENCE
    @test n_phase_total_dw(fiber, λ, T) ≈
          finite_difference_dω(λp -> n_phase_total(fiber, λp, T), λ) rtol =
          TEST_GUARD_FINITE_DIFFERENCE
    @test n_shift_stress_thermal_dw(fiber, λ, T) ≈
          finite_difference_dω(λp -> n_shift_stress_thermal(fiber, λp, T), λ) rtol =
          TEST_GUARD_FINITE_DIFFERENCE

    # T-GUARDRAIL: every birefringence dω must match a finite difference of its own
    # value over ω.
    @test birefringence_bending_dω(fiber, λ, T; bend_curvature_per_m = inv(0.03)) ≈
          finite_difference_dω(
              λp -> birefringence_bending(fiber, λp, T;
                                          bend_curvature_per_m = inv(0.03)), λ
          ) rtol = TEST_GUARD_FINITE_DIFFERENCE
    @test photoelastic_response_to_twist_birefringence_dω(
              fiber, λ, T; twist_rate_rad_per_m = 0.7) ≈
          finite_difference_dω(
              λp -> photoelastic_response_to_twist_birefringence(
                  fiber, λp, T; twist_rate_rad_per_m = 0.7), λ
          ) rtol = TEST_GUARD_FINITE_DIFFERENCE
    @test birefringence_core_noncircularity_dω(fiber, λ, T; axis_ratio = 1.01) ≈
          finite_difference_dω(
              λp -> birefringence_core_noncircularity(fiber, λp, T; axis_ratio = 1.01), λ
          ) rtol = TEST_GUARD_FINITE_DIFFERENCE
    @test birefringence_thermal_stress_asymmetric_dω(fiber, λ, T; axis_ratio = 1.01) ≈
          finite_difference_dω(
              λp -> birefringence_thermal_stress_asymmetric(
                  fiber, λp, T; axis_ratio = 1.01
              ),
              λ
          ) rtol = TEST_GUARD_FINITE_DIFFERENCE
    @test birefringence_tension_axial_dω(
        fiber, λ, T; bend_curvature_per_m = inv(0.03), axial_tension_N = 0.5
    ) ≈ finite_difference_dω(
        λp -> birefringence_tension_axial(
            fiber, λp, T; bend_curvature_per_m = inv(0.03), axial_tension_N = 0.5
        ),
        λ
    ) rtol = TEST_GUARD_FINITE_DIFFERENCE
end

@testset "guided-mode index departs from bare LP₀₁ by the draw stress" begin
    # T-GUARDRAIL: n_phase_total and n_group_total carry the frozen draw-stress shift,
    # which for SMF28() at 297.15 K is ≈ −1.74e-4 → −1.47e-4 in phase index and
    # −2.63e-4 → −2.81e-4 in group index across 1310–1675 nm. The group values agree
    # with (c/L)·dΦ/dω of `common_mode_phase` on 1 m of straight fiber. Each band is
    # set by the failures it must reject: it holds the term across the window and
    # excludes zero (term dropped), positive values (sign flipped), and a factor-of-two
    # scale error either way. The group band also excludes the phase-only shift,
    # ≥ −1.75e-4, that a dropped ω·dδn/dω would leave. The window starts at 1310 nm,
    # inside the germania-doped core's 1300 nm material bound.
    xs = SMF28()
    T = 297.15
    for λ in range(1310e-9, 1675e-9; length = 16)
        Δn_phase = n_phase_total(xs, λ, T) - n_phase_eff(xs, λ, T)
        Δn_group = n_group_total(xs, λ, T) - n_group_eff(xs, λ, T)
        @test -2.2e-4 < Δn_phase < -1.1e-4
        @test -3.8e-4 < Δn_group < -2.0e-4
    end
end

@testset "StepIndexCrossSection literature validation" begin
    # T-VALIDATION: bend- and tension-coil birefringence magnitudes against the
    # published coefficients for fused silica fiber.
    #   bend:    βb ≈ 7.7×10⁷ (r/R)² deg/m at 633 nm
    #            bibkey:ulrich1980a
    #   tension: βtc ≈ 28×10⁷ εz (r/R) deg/m at 633 nm
    #            bibkey:rashleigh1980a, Eq. 7
    # Both formulas scale as k0·n³ with constant photoelastic factors, and 633 nm
    # is outside the material model's validity window, so the published anchors
    # are transferred to 1550 nm by the factor (λ_pub/λ)·(n(λ)/n_pub)³ with
    # n_pub = 1.45702 for fused silica at 633 nm bibkey:malitson1965a. Tolerance reflects
    # the two significant figures of the published values plus small differences in the
    # elastic/photoelastic constants, not solver precision.
    fiber = StepIndexCrossSection(
        SilicaGermaniaGlass(0.0),          # pure-silica core, as in the experiments
        SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.005)),
        8.2e-6,
        125e-6
    )
    λ = 1550e-9
    T = 293.15                # the fluorine cladding's index is defined at 20–30 °C
    R = 0.05
    r = r_cladding(fiber)
    n = refractive_index(fiber.core_material, λ, T)
    transfer = (633e-9 / λ) * (n / 1.45702)^3
    rad_to_deg = 180 / π

    bend = birefringence_bending(fiber, λ, T; bend_curvature_per_m = inv(R))
    @test abs(bend) * rad_to_deg / (r / R)^2 ≈ 7.7e7 * transfer rtol = 0.03

    F = 0.5
    ε_z = F / (π * r^2 * youngs_modulus(fiber.core_material, T))
    tension = birefringence_tension_axial(fiber, λ, T; bend_curvature_per_m = inv(R),
                                          axial_tension_N = F)
    @test abs(tension) * rad_to_deg / (ε_z * r / R) ≈ 28e7 * transfer rtol = 0.03
end

@testset "StepIndexCrossSection perturbation formulas and invariants" begin
    fiber = SMF_LIKE_FIBER
    λ = 1550e-9
    T = 297.15
    ε = 1.01
    R = 0.03
    tf = 0.5
    tr = 0.7

    @test birefringence_core_noncircularity(fiber, λ, T; axis_ratio = 1.0) == 0.0
    @test birefringence_thermal_stress_asymmetric(fiber, λ, T; axis_ratio = 1.0) == 0.0
    @test birefringence_bending(fiber, λ, T; bend_curvature_per_m = 0.0) == 0.0
    @test birefringence_tension_axial(fiber, λ, T; bend_curvature_per_m = 0.0,
                                      axial_tension_N = tf) == 0.0
    @test birefringence_tension_axial(fiber, λ, T; bend_curvature_per_m = inv(R),
                                      axial_tension_N = 0.0) == 0.0
    @test photoelastic_response_to_twist_birefringence(
        fiber, λ, T; twist_rate_rad_per_m = 0.0) == 0.0

    # T-GUARDRAIL: curvature is the natural variable of the bend
    # terms, so κ = 0 (straight) is an ordinary interior value rather than a
    # non-finite `Inf` radius sentinel. Negative or non-finite curvature is not
    # a physical bend and is rejected.
    @test_throws ArgumentError birefringence_bending(
        fiber, λ, T; bend_curvature_per_m = -1.0)
    @test_throws ArgumentError birefringence_bending(
        fiber, λ, T; bend_curvature_per_m = Inf)
    @test_throws ArgumentError birefringence_tension_axial(
        fiber, λ, T; bend_curvature_per_m = -1.0, axial_tension_N = tf)
    @test_throws ArgumentError β_shift_stress_bend(
        fiber, λ, T; bend_curvature_per_m = NaN)
    # The bend terms are polynomial in κ, so a straight fiber is exactly zero
    # rather than a guarded special case: Δβ_bend ∝ κ² and Δβ_tension ∝ κ·F.
    @test β_shift_stress_bend(fiber, λ, T; bend_curvature_per_m = 0.0) == 0.0

    @test birefringence_core_noncircularity(fiber, λ, T; axis_ratio = ε) ≈
          reference_birefringence_core_noncircularity(fiber, λ, T;
                                                      axis_ratio = ε) rtol =
                                                            TEST_GUARD_ROUNDING
    @test birefringence_thermal_stress_asymmetric(fiber, λ, T; axis_ratio = ε) ≈
          reference_birefringence_thermal_stress_asymmetric(
              fiber, λ, T; axis_ratio = ε) rtol = TEST_ARB_1em12
    @test birefringence_bending(fiber, λ, T; bend_curvature_per_m = inv(R)) ≈
          reference_birefringence_bending(
              fiber, λ, T; bend_curvature_per_m = inv(R)) rtol = TEST_GUARD_ROUNDING
    @test birefringence_tension_axial(fiber, λ, T; bend_curvature_per_m = inv(R),
                                      axial_tension_N = tf) ≈
          reference_birefringence_tension_axial(
              fiber, λ, T; bend_curvature_per_m = inv(R),
              axial_tension_N = tf) rtol = TEST_GUARD_ROUNDING
    # T-SIM-REGRESSION: the twist response is the photoelastic circular
    # birefringence Δβc = g·τ_m only; the geometric rotation is carried by
    # twist_phase, not this coefficient.
    @test photoelastic_response_to_twist_birefringence(
              fiber, λ, T; twist_rate_rad_per_m = tr) ≈
          reference_photoelastic_response_to_twist_birefringence(
              fiber, λ, T; twist_rate_rad_per_m = tr) rtol = TEST_GUARD_ROUNDING

    # T-GUARDRAIL: axis_ratio is defined as major/minor and must be ≥ 1
    # An inverse ratio (< 1) is ambiguous as to
    # which axis is major, so it is rejected — the earlier ε↔1/ε magnitude
    # symmetry no longer applies because inv(ε) is no longer a legal input.
    @test_throws ArgumentError birefringence_core_noncircularity(fiber, λ, T;
                                                                 axis_ratio = inv(ε))
    @test_throws ArgumentError birefringence_thermal_stress_asymmetric(fiber, λ, T;
                                                                       axis_ratio = inv(ε))
end

@testset "Cross-section birefringence scaling laws" begin
    # T-PHYSICS: at fixed material and wavelength the bend term scales as κ²
    # (bibkey:ulrich1980a) and the tension term as κF (bibkey:rashleigh1980a).
    # Changing each input separately catches an incorrect exponent. The ratios
    # are algebraic identities, so only rounding enters the tolerance.
    fiber = SMF_LIKE_FIBER
    λ, T = 1550e-9, 297.15
    bend(κ) = birefringence_bending(fiber, λ, T; bend_curvature_per_m = κ)
    tension(κ, F) = birefringence_tension_axial(
        fiber, λ, T; bend_curvature_per_m = κ, axial_tension_N = F)
    # With wavelength and indices fixed, core noncircularity contributes in
    # proportion to the squared eccentricity e² = 1 − (minor/major)².
    cnc(ε) = birefringence_core_noncircularity(fiber, λ, T; axis_ratio = ε)
    ratios = (1.005, 1.02)
    @test cnc(ratios[2]) / cnc(ratios[1]) ≈
          reference_eccentricity_squared(ratios[2]) /
          reference_eccentricity_squared(ratios[1]) rtol = TEST_GUARD_ROUNDING

    κ, F = 20.0, 0.5
    for scale in (0.5, 1.5)
        @test bend(scale * κ) ≈ scale^2 * bend(κ) rtol = TEST_GUARD_ROUNDING
        @test tension(scale * κ, F) ≈ scale * tension(κ, F) rtol = TEST_GUARD_ROUNDING
        @test tension(κ, scale * F) ≈ scale * tension(κ, F) rtol = TEST_GUARD_ROUNDING
    end
end

@testset "StepIndexCrossSection thermal stress: plane-strain inclusion" begin
    # T-PHYSICS: frozen-in thermal stress of an elliptical core in an infinite
    # cladding, derived through Eshelby's inclusion solution (Mura, Micromechanics of
    # Defects in Solids, Eq. 11.22, elliptic cylinder in plane strain) and the strain
    # form of the photoelastic effect, Δn_i = −(n³/2)[p₁₁e_i + p₁₂(e_j + e_k)] with e
    # the elastic strain. The implementation instead uses stresses and stress-optic
    # coefficients. The core's free strain relative to the cladding is
    # ε* = (α_core − α_clad)(T − T_soft) in all three directions, and the cladding
    # holds the core's axial strain at zero. Would catch dropping the Poisson
    # coupling of the suppressed axial misfit (1/(1−ν²) in place of 1/(1−ν))
    # or the stress-optic (1+ν). k₀, n and the modal weights are
    # shared with the implementation: this pins only the elastic and photoelastic
    # factors. rtol: algebraic identity, rounding only. The reference is evaluated in
    # BigFloat from the same inputs: e_x − e_y cancels 42-fold at axis ratio 1.01, which
    # in Float64 leaves the reference itself up to 3.6e-14 off over 200–325 K.
    FCS = Bifrost.FiberCS
    fiber = SMF_LIKE_FIBER
    λ = 1550e-9
    T = 297.15
    k0 = 2big(π) / λ
    n = big(n_core(fiber, λ, T))
    V = normalized_frequency(fiber, λ, T)
    U = waveguide_factor(V)
    κ = FCS._bessel_ratio_k(sqrt(V^2 - U^2))
    n_eff = big(n_phase_eff(fiber, λ, T))
    weight_common = n / n_eff * big(FCS._modal_weight_common_mode(U, V, κ))
    weight_birefringence = n / n_eff * big(FCS._modal_weight_birefringence(U, V, κ))
    p11, p12 = big.(photoelastic_constants(fiber.core_material, T))
    ν = big(poisson_ratio(fiber.core_material, T))
    ε_star = (big(cte(fiber.core_material, T)) - big(cte(fiber.cladding_material, T))) *
             (T - big(softening_temperature(fiber.core_material, T)))
    # Elastic strain inside the core, semi-axes a along x and b along y.
    function inclusion_elastic_strain(a, b)
        c = 1 / (2 * (1 - ν))
        S11 = c * ((b^2 + 2a * b) / (a + b)^2 + (1 - 2ν) * b / (a + b))
        S12 = c * (b^2 / (a + b)^2 - (1 - 2ν) * b / (a + b))
        S13 = c * 2ν * b / (a + b)
        S22 = c * ((a^2 + 2a * b) / (a + b)^2 + (1 - 2ν) * a / (a + b))
        S21 = c * (a^2 / (a + b)^2 - (1 - 2ν) * a / (a + b))
        S23 = c * 2ν * a / (a + b)
        e_x = (S11 + S12 + S13) * ε_star - ε_star
        e_y = (S21 + S22 + S23) * ε_star - ε_star
        e_z = -ε_star
        return e_x, e_y, e_z
    end
    for axis_ratio in (1.01, 1.5, 3.0)
        e_x, e_y, _ = inclusion_elastic_strain(big(axis_ratio), big(1.0))
        Δn_xy = -(n^3 / 2) * (p11 - p12) * (e_x - e_y)
        @test birefringence_thermal_stress_asymmetric(fiber, λ, T;
                                                      axis_ratio = axis_ratio) ≈
              k0 * weight_birefringence * Δn_xy rtol = TEST_GUARD_ROUNDING
    end
    e_x, e_y, e_z = inclusion_elastic_strain(big(1.0), big(1.0))
    δn_common = -(n^3 / 4) * ((p11 + p12) * (e_x + e_y) + 2 * p12 * e_z)
    @test n_shift_stress_thermal(fiber, λ, T) ≈ weight_common * δn_common rtol =
          TEST_GUARD_ROUNDING
end

# Index of the bare LP₀₁ mode for core index n_c, cladding index n_cl, wavelength λ and
# core radius r, from the bisection root of bessel_trapezoid.jl.
function _lp01_n_eff_bisection(n_c, n_cl, λ, r)
    k0 = 2π / λ
    U = _lp01_U_bisection(k0 * r * sqrt(n_c^2 - n_cl^2))
    return sqrt(n_c^2 * k0^2 - U^2 / r^2) / k0
end

# Fraction of the exact LP₀₁ mode's power inside the core, ∫₀¹ψ² r dr / ∫₀^∞ψ² r dr, by
# quadrature of the mode field of `_lp01_aeff_exact`.
function _lp01_core_power_fraction(V)
    u = _lp01_U_bisection(V)
    w = sqrt(V^2 - u^2)
    ψ(r) = r <= 1 ? _bessel_J(0, u * r) / _bessel_J(0, u) :
           _bessel_K(0, w * r) / _bessel_K(0, w)
    core = quadgk(r -> ψ(r)^2 * r, 0, 1; rtol = 1e-10)[1]
    cladding = quadgk(r -> ψ(r)^2 * r, 1, Inf; rtol = 1e-10)[1]
    return core / (core + cladding)
end

@testset "core power fraction Γ against the LP₀₁ mode field (T-PHYSICS)" begin
    # T-PHYSICS: the closed form Γ = 1 − (U²/V²)·(1 − K₀(W)²/K₁(W)²) that weights the
    # draw-stress shift is the fraction of the LP₀₁ power inside the core, here
    # integrated directly from the mode field with bessel_trapezoid.jl's Bessel functions
    # and root, which share no code with Bifrost. Both ends of the eigenvalue range, the
    # presets' V at 1310–1700 nm, and V = 1.4. TEST_ARB_1em8: dominated by the
    # quadrature's rtol of 1e-10; measured ≤ 1.6e-15. Catches the weight 1 − U²/V² (1.5
    # to 4.2 times low on this range) and K₀ and K₁ swapped (0.48 to 40 high).
    FCS = Bifrost.FiberCS
    for V in (1.0, 1.4, 1.849, 2.026, 2.397, 2.5)
        U = waveguide_factor(V)
        κ = FCS._bessel_ratio_k(sqrt(V^2 - U^2))
        @test FCS._modal_weight_common_mode(U, V, κ) ≈ _lp01_core_power_fraction(V) rtol =
              TEST_ARB_1em8
    end
end

@testset "draw-stress weight is ∂n_eff/∂n_core (T-PHYSICS)" begin
    # T-PHYSICS: in an infinite cladding the draw stress has zero trace outside the
    # core, so it changes only the core index, by δn_core. By first-order perturbation
    # theory of the scalar wave equation, the LP₀₁ index then shifts by
    # (∂n_eff/∂n_core)·δn_core, the derivative taken at fixed cladding index,
    # wavelength, and core radius. Here it is a central difference of the exact LP₀₁
    # index from bessel_trapezoid.jl, which shares no code with Bifrost's weight.
    # δn_core is the plane-strain bracket of n_shift_stress_thermal, pinned against
    # Mura's inclusion by the testset above. TEST_ARB_1em8: dominated by the difference's
    # O(h²) truncation, measured ≤ 6.4e-10. Catches the weight 1 − U²/V² (a factor 1.6
    # to 1.9 low) and a dropped n_core/n_eff (2e-3 low).
    xs = SMF28()
    T = 297.15
    p11, p12 = photoelastic_constants(xs.core_material, T)
    ν = poisson_ratio(xs.core_material, T)
    ΔαΔT = (cte(xs.core_material, T) - cte(xs.cladding_material, T)) *
           (softening_temperature(xs.core_material, T) - T)
    h = 3e-7
    for λ in (1310e-9, 1550e-9, 1700e-9)
        n_c, n_cl, r = n_core(xs, λ, T), n_cladding(xs, λ, T), r_core(xs)
        δn_core = -(n_c^3 / 4) * ((1 + ν) * (1 - 2ν) / (1 - ν) * (p11 + p12) * ΔαΔT +
                                  2 * (p12 - ν * (p11 + p12)) * ΔαΔT)
        n_eff_dn_core = (_lp01_n_eff_bisection(n_c + h, n_cl, λ, r) -
                         _lp01_n_eff_bisection(n_c - h, n_cl, λ, r)) / 2h
        @test n_shift_stress_thermal(xs, λ, T) / δn_core ≈ n_eff_dn_core rtol =
              TEST_ARB_1em8
    end
end

@testset "thermal-stress birefringence weight: limiting cases (T-PHYSICS)" begin
    # T-PHYSICS: the weight q_B of the asymmetric thermal stress against its limits. For
    # V ≥ 1, ln V/(1 + ln V) ∈ [0, 1), so q_B lies between 1 − U²/V², the weight for the
    # mode of a circular core, and the core power fraction Γ; at V = 1 it equals the
    # first. Catches a sign error or a K₀/K₁ swap in q_B; Γ itself is checked by
    # "draw-stress weight is ∂n_eff/∂n_core".
    FCS = Bifrost.FiberCS
    for V in range(1.0, 2.5; length = 151)
        U = waveguide_factor(V)
        κ = FCS._bessel_ratio_k(sqrt(V^2 - U^2))
        q_B = FCS._modal_weight_birefringence(U, V, κ)
        @test 1 - (U / V)^2 <= q_B <= FCS._modal_weight_common_mode(U, V, κ)
    end
    # T-PHYSICS: as V → ∞, U tends to J₀'s first zero and κ = K₁(W)/K₀(W) to 1, and the
    # mode lies wholly in the core, so every weight tends to 1. At V = 1e6 each is within
    # U²/V² = 5.8e-12 of it; atol = 1e-10 is arbitrary, above that residual.
    U∞, V∞ = 2.404825557695773, 1e6
    @test 1 - (U∞ / V∞)^2 ≈ 1 atol = 1e-10
    @test FCS._modal_weight_common_mode(U∞, V∞, 1.0) ≈ 1 atol = 1e-10
    @test FCS._modal_weight_birefringence(U∞, V∞, 1.0) ≈ 1 atol = 1e-10
    # T-PHYSICS: a circular core has no asymmetric stress, whatever the weight.
    xs = SMF28()
    @test birefringence_thermal_stress_asymmetric(xs, 1550e-9, 297.15; axis_ratio = 1.0) ==
          0.0
    @test birefringence_thermal_stress_asymmetric_dω(xs, 1550e-9, 297.15;
                                                     axis_ratio = 1.0) == 0.0
end

@testset "StepIndexCrossSection ellipticity fields" begin
    λ = 1550e-9
    T = 297.15
    ε = 1.01
    φ = π / 5

    # T-GUARDRAIL: default cross section is circular (ratio 1) ⇒ the
    # field-driven ellipticity birefringences vanish.
    circular = SMF_LIKE_FIBER
    @test circular.ellipticity_axis_ratio == 1.0
    @test circular.ellipticity_axis_angle == 0.0
    @test birefringence_core_noncircularity(circular, λ, T) == 0.0
    @test birefringence_thermal_stress_asymmetric(circular, λ, T) == 0.0

    # The stored ratio drives the magnitude identically to an explicit override.
    elliptical = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
        ellipticity_axis_ratio = ε, ellipticity_axis_angle = φ)
    @test elliptical.ellipticity_axis_ratio == ε
    @test elliptical.ellipticity_axis_angle == φ
    @test birefringence_core_noncircularity(elliptical, λ, T) ≈
          birefringence_core_noncircularity(elliptical, λ, T; axis_ratio = ε) rtol =
                TEST_GUARD_ROUNDING
    @test birefringence_thermal_stress_asymmetric(elliptical, λ, T) ≈
          birefringence_thermal_stress_asymmetric(elliptical, λ, T; axis_ratio = ε) rtol =
                TEST_GUARD_ROUNDING

    # T-GUARDRAIL: a non-positive axis ratio is rejected at construction.
    @test_throws ArgumentError StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
        ellipticity_axis_ratio = 0.0)
end

@testset "StepIndexCrossSection circularity predicate" begin
    λ = 1550e-9
    T = 297.15
    is_circular = Bifrost.FiberCS._cross_section_is_circular

    make_xs(ratio) = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
        ellipticity_axis_ratio = ratio)

    # T-GUARDRAIL: scalar semantics are exact equality with one — the nearest
    # representable neighbor is already elliptical.
    @test is_circular(make_xs(1.0))
    @test !is_circular(make_xs(nextfloat(1.0)))
    @test !is_circular(make_xs(1.01))

    # T-GUARDRAIL: an MCM Particles axis ratio answers with a plain Bool (no scalar
    # coercion, no comparison gating): circular only when every particle is exactly
    # one.
    p_ones = Particles([1.0, 1.0, 1.0])
    p_mixed = Particles([1.0, 1.01, 1.02])
    @test is_circular(make_xs(p_ones)) === true
    @test is_circular(make_xs(p_mixed)) === false

    # T-GUARDRAIL: the in-formula guards reduce the same way — an all-ones ensemble
    # returns an exact zero for every realization rather than tripping on the
    # comparison. (Each formula's zero keeps the eltype of its own local bindings,
    # so assert through the same reduction the guards use.)
    Δβ_ones = birefringence_core_noncircularity(make_xs(p_ones), λ, T)
    @test Bifrost._mcm_iszero_all(Δβ_ones)
    Δσ_ones = birefringence_thermal_stress_asymmetric(make_xs(p_ones), λ, T)
    @test Bifrost._mcm_iszero_all(Δσ_ones)

    # T-GUARDRAIL: a mixed ensemble takes the full formula and matches its
    # per-particle scalar evaluations.
    Δβ_mixed = birefringence_core_noncircularity(make_xs(p_mixed), λ, T)
    for i in eachindex(p_mixed.particles)
        Δβ_i = birefringence_core_noncircularity(make_xs(p_mixed.particles[i]), λ, T)
        @test Δβ_mixed.particles[i] ≈ Δβ_i rtol = TEST_GUARD_ROUNDING
    end
end

@testset "StepIndexCrossSection guided and fluorinated edge cases" begin
    λ = 1550e-9
    T = 293.15                # the fluorine index is defined at 20–30 °C

    unguided = StepIndexCrossSection(
        SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.005)),
        SilicaGermaniaGlass(0.0),
        8.2e-6,
        125e-6
    )
    @test_throws r"n_core > n_cladding" normalized_frequency(unguided, λ, T)

    fluorinated_cladding = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036),
        SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.005)),
        8.2e-6,
        125e-6
    )

    @test isfinite(normalized_frequency(fluorinated_cladding, λ, T))
    @test birefringence_core_noncircularity(fluorinated_cladding, λ, T; axis_ratio = 1.0) +
          birefringence_thermal_stress_asymmetric(fluorinated_cladding, λ, T; axis_ratio = 1.0) +
          birefringence_bending(fluorinated_cladding, λ, T; bend_curvature_per_m = 0.0) +
          birefringence_tension_axial(
              fluorinated_cladding,
              λ,
              T;
              bend_curvature_per_m = 0.0,
              axial_tension_N = 0.0
          ) +
          photoelastic_response_to_twist_birefringence(
              fluorinated_cladding, λ, T; twist_rate_rad_per_m = 0.0) == 0.0
    @test_throws UnsupportedPropertyError birefringence_thermal_stress_asymmetric(
        fluorinated_cladding,
        λ,
        T;
        axis_ratio = 1.01
    )

    # T-GUARDRAIL: the total index carries the draw stress, which needs the cladding's
    # thermal-expansion coefficient. Fluorine-doped silica has none (#12), so the total
    # index and everything built on it refuse, naming that property, rather than fall
    # back to `n_phase_eff`. Once #12 supplies the coefficient, this check needs a glass
    # that still lacks one.
    no_cte = UnsupportedPropertyError("cte", "fluorine-doped silica")
    for f in (n_phase_total, n_phase_total_dw, n_group_total, dispersion_parameter,
              group_velocity_dispersion_parameter)
        @test_throws no_cte f(fluorinated_cladding, λ, T)
    end
    @test_throws UnsupportedPropertyError cross_section_report(
        fluorinated_cladding; λ_m = λ, T_K = T)
end

const XS = Bifrost.FiberCS

_xs_roster_unsupported(name) = throw(UnsupportedPropertyError(name, "roster fixture"))

struct _RosterDeclaredCrossSection <: FiberCrossSection end
XS.manufacturer(::_RosterDeclaredCrossSection) = nothing
XS.model_number(::_RosterDeclaredCrossSection) = nothing
XS.cladding_material(::_RosterDeclaredCrossSection) =
    _xs_roster_unsupported("cladding_material")
XS.cladding_diameter_m(::_RosterDeclaredCrossSection) = 125e-6
XS.ellipticity_axis_ratio(::_RosterDeclaredCrossSection) = 1.0
XS.ellipticity_axis_angle(::_RosterDeclaredCrossSection) = 0.0
XS.normalized_frequency(::_RosterDeclaredCrossSection, _, _) =
    _xs_roster_unsupported("normalized_frequency")
XS.mode_single_V_min(::_RosterDeclaredCrossSection) = 1.0
XS.mode_single_V_max(::_RosterDeclaredCrossSection) = 2.0

abstract type _RosterAbstractCrossSection <: FiberCrossSection end
struct _RosterIncompleteCrossSection <: _RosterAbstractCrossSection end
XS.manufacturer(::_RosterIncompleteCrossSection) = nothing
XS.model_number(::_RosterIncompleteCrossSection) = nothing
XS.cladding_material(::_RosterIncompleteCrossSection) = SiO2()
XS.cladding_diameter_m(::_RosterIncompleteCrossSection) = 125e-6
XS.ellipticity_axis_ratio(::_RosterIncompleteCrossSection) = 1.0
XS.ellipticity_axis_angle(::_RosterIncompleteCrossSection) = 0.0
XS.normalized_frequency(::_RosterIncompleteCrossSection, λ::Float64, T_K) = 2.0
XS.mode_single_V_min(::_RosterIncompleteCrossSection) = 1.0

@testset "Cross-section API roster" begin
    # T-GUARDRAIL: package load validates every cross section against CROSS_SECTION_API.
    # Catches a forgotten method, a typed non-cross-section argument slipping through,
    # and a walk that stops at an abstract intermediate.
    @test XS._validate_cross_section_api(StepIndexCrossSection) === nothing
    @test XS._validate_cross_section_api(_RosterDeclaredCrossSection) === nothing
    @test_throws UnsupportedPropertyError cladding_material(_RosterDeclaredCrossSection())

    err = try
        XS._validate_cross_section_api(_RosterIncompleteCrossSection)
    catch e
        e
    end
    @test err isa CrossSectionAPIError
    @test err.cross_section === _RosterIncompleteCrossSection
    @test Set(err.missing_methods) == Set([:normalized_frequency, :mode_single_V_max])

    @test_throws CrossSectionAPIError XS._validate_cross_section_apis()

    # T-GUARDRAIL: the accessors return the fields of a step-index cross section.
    xs = SMF28(; ellipticity_axis_ratio = 1.02, ellipticity_axis_angle = 0.3)
    @test manufacturer(xs) == xs.manufacturer
    @test model_number(xs) == xs.model_number
    @test cladding_material(xs) === xs.cladding_material
    @test cladding_diameter_m(xs) == xs.cladding_diameter_m
    @test ellipticity_axis_ratio(xs) == 1.02
    @test ellipticity_axis_angle(xs) == 0.3
    @test mode_single_V_min(xs) == Bifrost.MARCUSE_V_MIN
    @test mode_single_V_max(xs) == Bifrost.LP11_CUTOFF_V
end
