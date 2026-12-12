using Test
using Bifrost
using Bifrost.PathIntegral: _fixed_budget_run, SolverParams

# T-VALIDATION: rotation of the plane of polarization in a uniform helix against Fig. 3 of
# bibkey:tomita1986a. For their uniform helix the calculated solid angle is Ω = 2.685 sr
# and the measured rotation is Θ = 2.598 rad (digitized, reading uncertainty ≈ 0.01 rad).
# The figure's typical error bar, drawn on that point, spans Θ = 2.49–2.72 rad.
#
# The measurement used 633 nm, outside Bifrost's 1–2 µm envelope. The rotation is
# geometric (the holonomy of the tangent indicatrix) and independent of wavelength, so
# Bifrost is evaluated at 1550 nm.

const TOMITA_OMEGA_SR = 2.685                 # calculated solid angle, Fig. 3
const TOMITA_THETA_RAD = 2.598                # measured rotation, Fig. 3 (digitized)
const TOMITA_THETA_HALF_SPAN_RAD = 0.115      # half of the error bar's Θ span, 2.49–2.72

# One turn of a helix whose tangent makes the angle θp with the axis, with
# 2π(1 − cos θp) = Ω. Tangent ∝ (−r sin t, r cos t, c), so cos θp = c/√(r² + c²). The
# radius is large (R ≫ r_cladding) so that bend birefringence is negligible.
function tomita_fixture(Ω; r = 0.5, λ_m = 1550e-9)
    cosθp = 1 - Ω / 2π
    c = r * cosθp / sqrt(1 - cosθp^2)
    pb = PathBuilder()
    helix!(pb; radius = r, pitch = 2π * c, turns = 1)
    fiber = Fiber(pb; cross_section = SMF28())
    L = 2π * sqrt(r^2 + c^2)
    J = _fixed_budget_run(fiber, λ_m, false, SolverParams(rtol = 1e-11, atol = 1e-14)).J
    return fiber, J, L
end

# Lab-frame rotation of the polarization plane of a linear input along bishop_e1(0).
# The Bishop basis at s = L is expressed in the s = 0 basis (the end tangent equals the
# start tangent, so both lie in one transverse plane); the output azimuth is that
# rotation plus the azimuth ½·atan(S₂, S₁) of the propagated Jones vector.
function tomita_rotation(fiber, J, L)
    p = fiber.path
    B0 = hcat(bishop_e1(p, 0.0), bishop_e2(p, 0.0))
    BL = hcat(bishop_e1(p, L), bishop_e2(p, L))
    M = B0' * BL
    v = J * [1.0, 0.0]
    S1 = abs2(v[1]) - abs2(v[2])
    S2 = 2 * real(conj(v[1]) * v[2])
    return atan(M[2, 1], M[1, 1]) + atan(S2, S1) / 2
end

@testset "helix: Tomita and Chiao 1986 Fig. 3 rotation" begin
    fiber, J, L = tomita_fixture(TOMITA_OMEGA_SR)

    # T-GUARDRAIL: the end tangent equals the start tangent, so the lab-frame rotation is
    # defined. Arbitrary, dominated by rounding (measured ≤ 3e-16).
    @test maximum(abs.(tangent(fiber.path, L) - tangent(fiber.path, 0.0))) < 1e-12

    # T-VALIDATION: |Θ_Bifrost − 2.598| ≤ 0.115 rad, the measurement's uncertainty
    # (half the error bar's Θ span). Bifrost returns Θ ≈ 2.684 rad, the calculated
    # Ω = 2.685 sr less a bend-birefringence residual of ≈ 1e-3 rad.
    Θ = tomita_rotation(fiber, J, L)
    @test abs(Θ - TOMITA_THETA_RAD) <= TOMITA_THETA_HALF_SPAN_RAD
end

# T-PHYSICS: after N whole turns of a uniform helix whose tangent makes the pitch angle θp
# with its axis, linear polarization is rotated in the lab frame by the solid angle
# Ω = 2πN(1 − cos θp) its tangent encloses (bibkey:tomita1986a). Derivation: the field is
# fixed in the Bishop frame (docs/src/frame-and-gauge.md, Secs. 2–3), whose e₁ turns from
# the Frenet normal by −τs, with τ = h/(R² + h²) and h = pitch/2π. After N turns the Frenet
# frame is back where it started, so the lab azimuth moves by −τL = −2πN·h/√(R² + h²),
# which is +Ω modulo 2π for a right-handed helix (h > 0) and −Ω for a left-handed one.
# The sign is the right-hand sense about the propagation direction +x: in the lab basis of
# `solve` (H along +y, V along +z), a positive azimuth turns H toward V.
#
# Accuracy requirement: |Θ − (±Ω)| ≤ 1e-3 rad, a hundredth of the measured point's
# uncertainty in the T-VALIDATION test above. Budget:
#   - Bend birefringence, the only anisotropy of a circular core with no twist, is the
#     residual. A retarder Δβ_b = C·κ² (bibkey:ulrich1980a), with
#     C = (k n³/4)·|p11 − p12|·(1 + ν)·r², moves the output Stokes vector by an arc of at
#     most |Δβ_b|·L, and the azimuth, half its longitude, by at most |Δβ_b|·L/2. The bound
#     takes fused-silica constants at upper limits, n ≤ 1.46, |p11 − p12| ≤ 0.16 and
#     ν ≤ 0.2, with r = 62.5 µm, and each helix is sized, through ℓ = √(R² + h²), so the
#     bound is half the requirement: C·sin²θp·πN/ℓ = 5e-4 rad.
#   - Solver: the Jones budget is 1e-9 rad on the Poincaré sphere, negligible.
const HELIX_ROTATION_REQUIREMENT_RAD = 1e-3
const HELIX_BEND_RESIDUAL_BOUND_RAD = HELIX_ROTATION_REQUIREMENT_RAD / 2
const HELIX_λ_M = 1550e-9
const HELIX_BEND_COEFFICIENT_BOUND_M =                       # C, rad·m
    (2π / HELIX_λ_M) * 1.46^3 / 4 * 0.16 * 1.2 * (62.5e-6)^2

# (θp in degrees, N): a shallow pitch; Ω = 8.04 rad, past 2π; and Ω = 15.6 rad, past 4π.
# Each Ω avoids a multiple of π/2, so +Ω and −Ω are distinct azimuths.
const HELIX_CASES = ((10, 2), (55, 3), (80, 3))

helix_solid_angle(N, θp) = 2π * N * (1 - cos(θp))

@testset "helix: Tomita and Chiao 1986 rotation is the solid angle" begin
    for (θp_deg, N) in HELIX_CASES, handedness in (+1, -1)
        θp = deg2rad(θp_deg)
        ℓ = HELIX_BEND_COEFFICIENT_BOUND_M * sin(θp)^2 * π * N /
            HELIX_BEND_RESIDUAL_BOUND_RAD
        R, h = ℓ * sin(θp), ℓ * cos(θp)
        path = PathModel()
        helix!(path; radius = R, pitch = handedness * 2π * h, turns = N)
        fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
        L = arc_length(fiber.path)

        # T-GUARDRAIL: a positive pitch winds a right-handed helix, the premise of the
        # sign below. Catches a pitch convention that changes handedness.
        @test sign(geometric_torsion(fiber.path, L / 2)) == handedness

        # T-GUARDRAIL: the model's bend birefringence lies within the bound the budget
        # assumes (measured at 0.89 of it). Catches a bend coefficient that outgrows the
        # tolerance's derivation.
        κ = sin(θp) / ℓ
        @test abs(birefringence_bending(SMF28(), HELIX_λ_M, 297.15;
                                        bend_curvature_per_m = κ)) <=
              HELIX_BEND_COEFFICIENT_BOUND_M * κ^2

        # T-PHYSICS: the lab-frame azimuth of horizontal input is ±Ω. An azimuth is defined
        # modulo π, so the difference is too. Measured |Θ − (±Ω)| ≤ 2.4e-9 rad. Catches a
        # rotation of the wrong sign, which misses by ≥ 0.26 rad, and a frame that turns
        # with the Frenet normal, which gives no rotation and misses by ≥ 0.13 rad.
        problem = PropagationProblem(fiber, HELIX_λ_M; quantities = (:J,))
        solution = solve(problem; budgets = OutputBudgets(J = 1e-9),
                         require_labframe = false)
        Θ = azimuth(solution.J * Canonical.H())
        Ω = helix_solid_angle(N, θp)
        @test abs(rem(Θ - handedness * Ω, π, RoundNearest)) <=
              HELIX_ROTATION_REQUIREMENT_RAD
    end
end
