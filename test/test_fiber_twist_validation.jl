using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run
# Fixed-control open-path physics, in transported coordinates.

# Twist-induced birefringence checked against bibkey:tentori2012a ("the paper") and
# bibkey:ulrich1979a, Eq. 19.
#
# Bifrost works in the fixed (Bishop) frame and splits a twist into its two
# physical effects:
#   (i)  the GEOMETRIC rotation of the medium, which advects any intrinsic
#        *linear* birefringence axes — carried by `twist_phase` rotating those
#        axes in `_ellipticity_term_local`; and
#   (ii) the PHOTOELASTIC circular birefringence g·τ_m, carried by the circular
#        generator (`_twist_term_local`), with
#        g = n²(p₁₁ − p₁₂)/2 (Eq. 9 of the paper; bibkey:ulrich1979a, Eq. 19, whose
#        α = −Δβc under Bifrost's handedness convention).
# The geometric "1" is therefore NOT in the circular coefficient: it lives in the
# rotating linear axes. In the paper's language the two linear terms (0° and 45°)
# are a single linear/elliptical retarder whose axis rotates with twist; only the
# circular term is this coefficient.
#
# DECISIVE LIMIT (perfect circular bar, Section 4 of the paper). A circular
# (isotropic) core has no intrinsic linear birefringence, so twist_phase has
# nothing to rotate and pure twist produces ONLY the photoelastic optical
# activity:  Δβc = g·τ_m,  J = R(−g·θ/2). The g-only coefficient is forced by the
# photoelastically-inert limit: with g → 0 a twisted isotropic rod must not rotate
# polarization at all. A coefficient 1 + g would predict a θ/2 rotation of an
# inert rod (rotating a perfectly isotropic cross-section about the beam axis),
# which is unphysical. These tests assert the g-only coefficient and FAIL for the
# 1 + g (geometry-inclusive), 2g (bibkey:rashleigh1983a; the paper's Eq. 8, which turns
# the plane by g·θ where bibkey:ulrich1979a, Eq. 19, turns it by g·θ/2), and
# geometry-only (1.0) forms.
#
# For Bifrost's silica-germania core at 1520–1550 nm (p₁₁ = 0.121, p₁₂ = 0.270,
# n ≈ 1.4496): g (Eq. 9) ≈ −0.1569. The 1 + g form gives ≈ 0.8431, 2g ≈ −0.314,
# geometry-only 1.0 — all far from −0.1569.
const _TW_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),     # pure silica cladding
    8.2e-6,
    125e-6,
)
const _TW_T_REF = 297.15
const _TW_PARAMS = SolverParams(rtol = 1e-11, atol = 1e-13, h_init = 0.1)

# Horizontal launch (Jones vector).
const _TW_H = ComplexF64[1.0, 0.0]

# Build a straight fiber of length `L` carrying total mechanical twist `θ_rad`
# (uniform rate τ_m = θ_rad / L).
function _tw_fiber(θ_rad; L = 1.0)
    sb = PathBuilder()
    straight!(sb; length = L, twist = θ_rad / L)
    return Fiber(sb; cross_section = _TW_XS, T_ref_K = _TW_T_REF)
end

# Photoelastic rotation coefficient g, computed directly from the paper's Eq. (9)
#   g = n²(p₁₁ − p₁₂)/2,
# using only material accessors (NOT Bifrost's twist routine) so the comparison
# is independent of the code under test.
function _tw_photoelastic_g(λ_m, T_K)
    n = refractive_index(_TW_XS.core_material, λ_m, T_K)
    p11, p12 = photoelastic_constants(_TW_XS.core_material, T_K)
    return n^2 * (p11 - p12) / 2
end

# Stokes parameters (S1, S2, S3) of a Jones vector, unnormalized.
function _tw_stokes(e::AbstractVector)
    ex, ey = e[1], e[2]
    s1 = abs2(ex) - abs2(ey)
    s2 = 2 * real(conj(ex) * ey)
    s3 = 2 * imag(conj(ex) * ey)
    return (s1, s2, s3)
end

# Real SO(2) rotation matrix by angle `α`.
_tw_rotation(α) = [cos(α) -sin(α); sin(α) cos(α)]

# -----------------------------------------------------------------------
# The g-only coefficient stand (T-PHYSICS)
# -----------------------------------------------------------------------

@testset "Twist validation — coefficient is g (photoelastic only)" begin
    # T-PHYSICS: bibkey:ulrich1979a, Eq. 19. The twist-induced *circular*
    # birefringence rate Δβc/τ_m must equal the photoelastic g = n²(p₁₁ − p₁₂)/2
    # (Eq. 9) alone. The geometric rotation (the paper's R(bτ), b = 1) is not in
    # this coefficient — it advects the intrinsic linear axes via twist_phase and
    # vanishes for the circular core used here. g is recomputed from Eq. (9) via
    # material accessors, independent of Bifrost's twist routine.
    #
    # This is the stand: keeping the geometric "1" (1 + g ≈ 0.8431) double-counts
    # rotation that twist_phase already carries; 2g ≈ −0.314 (Rashleigh) and
    # geometry-only 1.0 are likewise wrong. The implemented model is g ≈ −0.1569,
    # and the assertions below FAIL for any of those alternatives.
    τ = 5.0  # arbitrary nonzero mechanical twist rate, rad/m
    for λ_m in (1520e-9, 1535e-9, 1550e-9)
        g = _tw_photoelastic_g(λ_m, _TW_T_REF)         # Eq. (9)
        coeff = photoelastic_response_to_twist_birefringence(
            _TW_XS, λ_m, _TW_T_REF; twist_rate_rad_per_m = τ) / τ

        @test coeff ≈ g atol = 1e-12                   # photoelastic only (Eq. 9)

        # Stand, made explicit: not the geometry-inclusive or Rashleigh forms.
        @test !isapprox(coeff, 1 + g; rtol = 0.1)      # ≠ 1 + g (no double-count)
        @test !isapprox(coeff, 2g; rtol = 0.1)         # ≠ Rashleigh 2g form
        @test !isapprox(coeff, 1.0; rtol = 0.01)       # ≠ geometry-only
        @test coeff < 0                                # g < 0 for silica
    end

    # Numerical anchor at 1550 nm: g ≈ −0.1569.
    g1550 = _tw_photoelastic_g(1550e-9, _TW_T_REF)
    @test isapprox(g1550, -0.1569; atol = 5e-4)
end

# -----------------------------------------------------------------------
# The g coefficient propagates to a pure rotator (T-PHYSICS)
# -----------------------------------------------------------------------

@testset "Twist validation — propagates as pure rotator with g" begin
    # T-PHYSICS: in the perfect circular-bar limit (Section 4) the twisted fiber
    # is a pure rotator. With no intrinsic linear birefringence, twist_phase has
    # nothing to rotate, so the only effect is the photoelastic optical activity.
    # The Born & Wolf generator rotates the Jones azimuth by −Δβc·L/2 = −g·θ/2;
    # with g < 0 this is counterclockwise — l-rotatory, following the twist
    # bibkey:ulrich1979a — so the Jones matrix is
    # R(−g·θ/2). The 1 + g rotator R(−(1 + g)·θ/2) is a different matrix, so
    # asserting against R(−g·θ/2) still takes the g-only (no double-count) stand.
    L = 1.0
    for θ_deg in (-360.0, 360.0, 720.0, 1440.0)   # paper range 0°–1440°
        θ = deg2rad(θ_deg)
        for λ_m in (1520e-9, 1535e-9, 1550e-9)    # paper range 1520–1550 nm
            f = _tw_fiber(θ; L = L)
            J = _fixed_budget_run(f, λ_m, false, _TW_PARAMS).J

            g = _tw_photoelastic_g(λ_m, temperature(f, 0.5 * L))   # Eq. (9)
            α = -g * θ / 2                            # l-rotatory: follows twist

            @test J ≈ _tw_rotation(α) atol = TEST_GUARD_ROUNDING

            # H launch maps to (cos 2α, sin 2α, 0); no S3 (linear stays linear).
            s1, s2, s3 = _tw_stokes(J * _TW_H)
            @test s1 ≈ cos(2α) atol = TEST_GUARD_ROUNDING
            @test s2 ≈ sin(2α) atol = TEST_GUARD_ROUNDING
            @test abs(s3) < TEST_GUARD_ROUNDING
        end
    end
end

@testset "Twist validation — propagated rotator rejects geometry-inclusive form" begin
    # T-PHYSICS: the propagated rotator must carry only the photoelastic g, not
    # the geometric "1" on top of it. The g-only and 1 + g rotators differ by
    # R(θ/2), which is the identity whenever θ/2 is a whole number of turns
    # (θ = 720°, 1440°, …). At θ = 180° it is θ/2 = π/2, well clear of that
    # degeneracy: the g-only and 1 + g rotators are then distinct, and Bifrost
    # must match the former and not the latter.
    L = 1.0
    θ = deg2rad(180.0)
    λ_m = 1550e-9
    f = _tw_fiber(θ; L = L)
    J = _fixed_budget_run(f, λ_m, false, _TW_PARAMS).J
    g = _tw_photoelastic_g(λ_m, temperature(f, 0.5 * L))   # Eq. (9)

    @test J ≈
          _tw_rotation(-g * θ / 2) atol =
          TEST_GUARD_ROUNDING             # photoelastic only
    @test !isapprox(J, _tw_rotation(-(1 + g) * θ / 2); atol = 1e-2)  # ≠ 1 + g
end

@testset "Twist validation — rotation set by total twist, not its distribution" begin
    # T-PHYSICS: the photoelastic rotation is linear in the total twist
    # (θ_rot = g·θ/2), so the same total twist over different lengths yields the
    # same Jones matrix.
    θ = deg2rad(720.0)
    λ_m = 1550e-9
    J_short = _fixed_budget_run(_tw_fiber(θ; L = 0.5), λ_m, false, _TW_PARAMS).J
    J_long = _fixed_budget_run(_tw_fiber(θ; L = 2.0), λ_m, false, _TW_PARAMS).J
    @test J_short ≈ J_long atol = TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# Structural invariants (T-GUARDRAIL)
# -----------------------------------------------------------------------

@testset "Twist validation — structural invariants" begin
    # T-GUARDRAIL: lossless propagation keeps J in SU(2); pure twist on a circular
    # core adds no ellipticity (linear stays linear); zero twist is the identity.
    λ_m = 1550e-9

    J = _fixed_budget_run(_tw_fiber(deg2rad(1440.0)), λ_m, false, _TW_PARAMS).J
    @test J' * J ≈ I atol = TEST_GUARD_ROUNDING          # unitary
    @test abs(det(J) - 1) < TEST_GUARD_ROUNDING          # SU(2)

    # Linear input (H) stays linear: no S3 component is generated.
    _, _, s3 = _tw_stokes(J * _TW_H)
    @test abs(s3) < TEST_GUARD_ROUNDING

    J0 = _fixed_budget_run(_tw_fiber(0.0), λ_m, false, _TW_PARAMS).J
    @test J0 ≈ I atol = TEST_GUARD_ROUNDING
end
