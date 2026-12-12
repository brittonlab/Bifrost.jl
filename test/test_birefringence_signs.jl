using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run
# Fixed-control physics in transported coordinates.
using Bifrost.PolarizationMath: stokes, JonesVector

# -----------------------------------------------------------------------
# Signed birefringence
#
# Each cross-section birefringence is *signed*, not an unsigned magnitude: a
# positive linear `Δβ` places the slow (higher-n_eff) axis at the generator angle
# `φ`, measured from `bishop_e1`. These tests pin the sign of every mechanism from
# physics, in the convention stated in the `FiberPath` module docstring:
#
#   ellipticity  Δβ > 0  major axis is slow
#   bend         Δβ < 0  out-of-plane axis is slow                (URE 1980)
#   tension      Δβ < 0  same axis as the bend, reinforces it     (R&U 1980)
#   thermal      Δβ ∝ (T_soft − T_K); positive below softening
#   twist        sign tracks the (right-handed) twist rate
# -----------------------------------------------------------------------

const SIGN_λ = 1550e-9
const SIGN_T = 297.15

# Ge-doped core / pure-silica cladding ⇒ α₀ > α₁ and p11 − p12 < 0, the
# realistic SMF-like case. Major axis along e1 (ellipticity_axis_angle = 0).
const SIGN_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    manufacturer = "Corning",
    model_number = "SMF-like (sign tests)",
    ellipticity_axis_ratio = 1.05,
    ellipticity_axis_angle = 0.0,
)

# The same fiber with a circular core: no ellipticity term, so a bend's generator is
# its bend term alone.
const SIGN_XS_CIRC = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6,
)

@testset "cross-section signs are intentional" begin
    # T-PHYSICS: core ellipticity — the major axis is the slow axis, so the signed
    # birefringence is strictly positive. `axis_ratio ≥ 1` makes this a single
    # positive branch; it is physics, not an authoring choice.
    Δβ_cnc = birefringence_core_noncircularity(SIGN_XS, SIGN_λ, SIGN_T)
    @test Δβ_cnc > 0

    # T-PHYSICS: asymmetric thermal stress, Ge-doped core below the softening
    # temperature. The core is in tension, more along its major axis
    # (bibkey:jaswon1961a, Eq. 14), so (p11−p12)(1+ν)(α₁−α₀)(T_soft−T_K) =
    # (−)(+)(−)(+) > 0 — major axis slow, adding to the geometric ellipticity term.
    Δβ_ats = birefringence_thermal_stress_asymmetric(SIGN_XS, SIGN_λ, SIGN_T)
    @test Δβ_ats > 0

    # T-PHYSICS: bend stress is negative — the out-of-plane axis is slow.
    # bibkey:ulrich1980a: δβ = β_∥ − β_⊥ < 0 since p11 − p12 < 0 for silica.
    κ = inv(0.05)
    Δβ_bend = birefringence_bending(SIGN_XS, SIGN_λ, SIGN_T; bend_curvature_per_m = κ)
    @test Δβ_bend < 0

    # T-PHYSICS: axial tension shares the bend eigen-axis and the same sign, so it
    # reinforces the bend (bibkey:rashleigh1980a, text after Eq. 7).
    Δβ_tension = birefringence_tension_axial(SIGN_XS, SIGN_λ, SIGN_T;
                                             bend_curvature_per_m = κ,
                                             axial_tension_N = 0.5)
    @test Δβ_tension < 0
    @test sign(Δβ_tension) == sign(Δβ_bend)
end

@testset "thermal-stress scales with the signed (T_soft − T_K)" begin
    # T-PHYSICS: the stress birefringence is linear in (T_soft − T_K). The abs()
    # guard was removed so the sign is intentional: for T_K > T_soft it would
    # flip. That regime is outside the material validity range and cannot be sampled
    # through refractive_index, so within scope (T_K < T_soft) the term is positive
    # and shrinks toward zero as T_K rises toward the softening temperature — the
    # signed (T_soft − T_K) factor at work, with abs() it would behave identically
    # here (no-op in range) but carry the wrong sign for the degenerate case.
    ats_cool = birefringence_thermal_stress_asymmetric(SIGN_XS, SIGN_λ, 250.0)
    ats_warm = birefringence_thermal_stress_asymmetric(SIGN_XS, SIGN_λ, 320.0)
    @test ats_cool > 0
    @test ats_warm > 0
    @test ats_warm < ats_cool   # closer to T_soft ⇒ smaller (T_soft − T_K)
end

@testset "twist sign tracks twist-rate handedness" begin
    # T-PHYSICS: Δβc = βLC − βRC = g·τ_m with g = n²(p11−p12)/2 < 0 for silica
    # (p11 − p12 < 0). So Δβc has the sign OPPOSITE to τ_m; a right-handed twist
    # (τ_m > 0) gives Δβc < 0. This is only the photoelastic circular response —
    # the geometric rotation is carried by twist_phase, not by this term.
    Δβc_pos = photoelastic_response_to_twist_birefringence(
        SIGN_XS, SIGN_λ, SIGN_T; twist_rate_rad_per_m = 12.0)
    Δβc_neg = photoelastic_response_to_twist_birefringence(
        SIGN_XS, SIGN_λ, SIGN_T; twist_rate_rad_per_m = -12.0)
    @test Δβc_pos < 0
    @test Δβc_neg > 0
    @test Δβc_pos ≈ -Δβc_neg rtol = TEST_GUARD_ROUNDING
    # Photoelastic coefficient g = Δβc/τ_m ∈ (−1, 0) for silica.
    @test -1.0 < Δβc_pos / 12.0 < 0.0
end

# Straight fiber, elliptical core, major axis along e1 (no spin/twist), so the
# intrinsic axis is exactly φ = 0 and (c2φ, s2φ) = (1, 0).
function _straight_elliptical_fiber()
    sb = PathBuilder()
    straight!(sb; length = 0.2)
    return Fiber(build(sb); cross_section = SIGN_XS, T_ref_K = SIGN_T)
end

@testset "ellipticity generator: major axis (e1) is slow" begin
    # T-PHYSICS: on a straight, untwisted fiber the ellipticity term is the whole
    # generator. With φ = 0 it is diagonal, K[1,1] = +0.5i·Δβ with Δβ > 0, so the
    # e1 (major) axis advances with +Δβ/2 phase — the slow axis.
    f = _straight_elliptical_fiber()
    K = generator_K(f, SIGN_λ)(0.1)
    # Purely imaginary (lossless retarder) and diagonal at φ = 0.
    @test abs(real(K[1, 1])) <= TEST_GUARD_ROUNDING * abs(K[1, 1])
    @test imag(K[1, 1]) > 0                        # e1 (major) slow
    @test imag(K[2, 2]) < 0                        # e2 (minor) fast
    @test imag(K[1, 1]) ≈ -imag(K[2, 2]) rtol = TEST_GUARD_ROUNDING   # traceless
    @test max(abs(K[1, 2]), abs(K[2, 1])) <=
          TEST_GUARD_ROUNDING * abs(K[1, 1])
end

# Straight lead-in then a planar bend with axis_angle = 0, so the curvature
# direction coincides with e1 (θ_b = 0) throughout the (torsion-free) bend.
function _planar_bend_fiber(xs; axis_angle = 0.0)
    sb = PathBuilder()
    straight!(sb; length = 0.1)
    bend!(sb; radius = 0.05, angle = π / 2, axis_angle = axis_angle)
    return Fiber(build(sb); cross_section = xs, T_ref_K = SIGN_T)
end

@testset "bend generator: out-of-plane axis is slow (URE 1980)" begin
    # T-PHYSICS: a worked example. A planar bend with
    # axis_angle = 0 puts the curvature direction on e1, so (c2φ, s2φ) = (1, 0) and
    # K[1,1] = +0.5i·Δβb with Δβb < 0. Hence the e1 (in-plane, curvature) axis is
    # fast and the e2 (out-of-plane) axis is slow. A circular core makes the bend
    # term the whole generator.
    f = _planar_bend_fiber(SIGN_XS_CIRC)
    s = 0.14   # interior of the bend (s ∈ [0.1, 0.178])
    bc = curvature_in_bishop_frame(fiber_path(f), s)
    @test bc.kx > 0                                               # curvature along e1
    @test abs(bc.ky) < TEST_GUARD_ROUNDING * bc.kx
    K = generator_K(f, SIGN_λ)(s)
    @test imag(K[1, 1]) < 0                        # in-plane (curvature) axis fast
    @test imag(K[2, 2]) > 0                        # out-of-plane axis slow
end

@testset "axis origin: ellipticity and bend share e1" begin
    # T-GUARDRAIL: the two routes to a linear-retarder axis — the ellipticity axis
    # (ellipticity_axis_angle + spin phase + twist phase) and the bend axis
    # (curvature projected onto bishop_e1/e2) — are measured from the same e1.
    # On a planar bend whose plane is tilted by α, with the ellipse major axis also
    # at α and no spin/twist, the two terms are coaxial, so the assembled K is one
    # linear retarder on (cos 2α, sin 2α). An offset between the two origins would
    # put the sum on an axis between them.
    α = π / 6
    xs = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
        ellipticity_axis_ratio = 1.05, ellipticity_axis_angle = α,
    )
    f = _planar_bend_fiber(xs; axis_angle = α)
    s = 0.14
    K = generator_K(f, SIGN_λ)(s)
    a, b = imag(K[1, 1]), imag(K[1, 2])
    @test hypot(a, b) > 0
    @test abs(a * sin(2α) - b * cos(2α)) <= TEST_GUARD_ROUNDING * hypot(a, b)
end

@testset "signed superposition: bend and ellipticity can oppose" begin
    # T-PHYSICS: signs are observable. On a planar bend with the ellipse major axis
    # along the curvature direction (both on e1), the ellipticity term (Δβ > 0, e1
    # slow) and the bend term (Δβ < 0, e1 fast) carry opposite-sign diagonals, so
    # they partially cancel; rotating the ellipse to ⊥ the bend plane makes them
    # add. The assembled generator is the signed sum of the parts.
    # The bend term alone is the generator of the circular-core twin of the same path;
    # the ellipticity term is what the elliptical core adds to it.
    f = _planar_bend_fiber(SIGN_XS; axis_angle = 0.0)   # ellipse major axis at 0 = e1
    s = 0.14
    K_bend = generator_K(_planar_bend_fiber(SIGN_XS_CIRC), SIGN_λ)(s)
    K_ell  = generator_K(f, SIGN_λ)(s) - K_bend
    @test imag(K_bend[1, 1]) < 0                         # bend: e1 fast
    @test imag(K_ell[1, 1]) > 0                          # ellipse: e1 slow
    # Aligned (major axis ∥ curvature): the diagonals oppose, so the net magnitude
    # is the difference of the two contributions.
    net_aligned = imag(K_bend[1, 1]) + imag(K_ell[1, 1])
    @test abs(net_aligned) < abs(imag(K_bend[1, 1])) + abs(imag(K_ell[1, 1]))

    # Perpendicular (major axis ⊥ curvature): the ellipticity diagonal flips, so the
    # two now add and the net magnitude is larger than in the aligned case.
    xs_perp = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
        ellipticity_axis_ratio = 1.05, ellipticity_axis_angle = π / 2,
    )
    f_perp = _planar_bend_fiber(xs_perp; axis_angle = 0.0)
    K_ell_perp = generator_K(f_perp, SIGN_λ)(s) - K_bend
    @test imag(K_ell_perp[1, 1]) < 0                     # ellipse now e1 fast too
    net_perp = imag(K_bend[1, 1]) + imag(K_ell_perp[1, 1])
    @test abs(net_perp) > abs(net_aligned)
end

@testset "thermal-stress / ellipticity relative sign is additive" begin
    # T-SIM-REGRESSION: the *relative* sign of asymmetric thermal stress versus the
    # geometric core-noncircularity term (here: additive — both major-axis-slow) is
    # the formula's own and is not independently re-derived against literature. Pin it
    # so any future flip is an intentional, reviewed change rather than a silent one.
    cnc = birefringence_core_noncircularity(SIGN_XS, SIGN_λ, SIGN_T)
    ats = birefringence_thermal_stress_asymmetric(SIGN_XS, SIGN_λ, SIGN_T)
    @test sign(cnc) == sign(ats)
    # The ellipticity generator uses the signed sum cnc + ats.
    f = _straight_elliptical_fiber()
    K = generator_K(f, SIGN_λ)(0.1)
    @test imag(K[1, 1]) ≈ 0.5 * (cnc + ats) rtol = TEST_GUARD_ROUNDING
end

@testset "quarter-wave fiber, slow axis at +45°, turns H left-circular" begin
    # T-PHYSICS: in the e^{−iωt} convention a slow axis gains the extra phase. Write
    # H = (D + A)/√2; over a quarter beat the slow D gains e^{+iπ/4} and the fast A
    # e^{−iπ/4}, so the output is ∝ [1, i]. Its real field rotates x → +y,
    # counterclockwise looking toward the source: left-circular, S3 = −1. Catches a
    # generator sign or a PolarizationMath handedness label that disagrees with the
    # declared convention (the two flipped together would not be caught here; the
    # real-field test in test_polarization_math.jl pins the labels alone).
    xs = StepIndexCrossSection(SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
                               8.2e-6, 125e-6;
                               ellipticity_axis_ratio = 1.05,
                               ellipticity_axis_angle = π / 4)
    Δβ = birefringence_core_noncircularity(xs, SIGN_λ, SIGN_T) +
         birefringence_thermal_stress_asymmetric(xs, SIGN_λ, SIGN_T)
    @test Δβ > 0                                   # major axis (+45°) slow
    sb = PathBuilder()
    straight!(sb; length = (π / 2) / Δβ)
    f = Fiber(build(sb); cross_section = xs, T_ref_K = SIGN_T)
    J = _fixed_budget_run(f, SIGN_λ, false, SolverParams(rtol = 1e-8)).J
    s = stokes(JonesVector(J * ComplexF64[1, 0]))
    # Handedness needs only the sign of S3; the 1e-6 bound on |S3/S0 + 1| is
    # arbitrary, dominated by the solver's rtol = 1e-8.
    @test abs(s[4] / s[1] + 1) < TEST_GUARD_ROUNDING
end

@testset "the sign conventions' single statement exists" begin
    # T-GUARDRAIL: the FiberPath module docstring is the one statement of the
    # generators' sign conventions that docs, code, and tests cite. Catches its
    # deletion.
    doc = string(@doc Bifrost.FiberPath)
    @test occursin("Δβ ≡ β(axis at φ) − β(axis at φ + π/2)", doc)
    @test occursin("Δβc ≡ β_LC − β_RC", doc)
end
