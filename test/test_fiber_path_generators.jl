using Bifrost
using Bifrost: TEST_ARB_1em4, TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run
# Open-path physics uses one fixed numerical run in transported coordinates.
using Test
using LinearAlgebra

# Generator-level verification of the fiber birefringence assembly in
# `fiber-path.jl`: the assembled `generator_Kω` is checked against a
# finite difference of `generator_K` over ω, the generator axis orientations are
# checked against the path phase accumulators, and the realized propagation is
# checked against closed-form physics.

const FP = Bifrost.FiberPath
const PG = Bifrost.PathGeometry

const _GEN_T = 297.15
const _GEN_C = 299_792_458.0
const _GEN_λ = 1550e-9

const _GEN_XS_CIRC = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6)
const _GEN_XS_ELL = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
    ellipticity_axis_ratio = 1.01, ellipticity_axis_angle = π / 7)

@testset "generator_Kω matches finite difference of generator_K over ω" begin
    # T-GUARDRAIL: the assembled Kω closure must be the ω-derivative of the
    # assembled K closure. The path exercises every additive generator term:
    # a twisted straight (twist + intrinsic ellipticity), a twisted tensioned
    # planar bend (bend + tension + twist), and a helix (torsion-rotated bend
    # axis), all under continuous spin with an elliptical core. A central
    # difference with relative step 1e-7 in ω agrees to ~4e-7, so rtol = 1e-4
    # passes cleanly while still failing on a single-term coefficient error of
    # a few percent (a chain-rule bug once produced 4.6%).
    sb = PathBuilder()
    spin!(sb; rate = 2π)
    straight!(sb; length = 0.3, twist = 1.5)
    bend!(sb; radius = 0.04, angle = π / 2, twist = 0.8, meta = [MetaAdd(:tension, 0.5)])
    helix!(sb; radius = 0.03, pitch = 0.01, turns = 1.5)
    f = Fiber(sb; cross_section = _GEN_XS_ELL, T_ref_K = _GEN_T)

    ω0 = 2π * _GEN_C / _GEN_λ
    dω = ω0 * 1e-7
    K_plus  = generator_K(f, 2π * _GEN_C / (ω0 + dω))
    K_minus = generator_K(f, 2π * _GEN_C / (ω0 - dω))
    Kω = generator_Kω(f, _GEN_λ)

    bps = sort(unique(Float64.(fiber_breakpoints(f))))
    @test length(bps) >= 4   # straight | bend | helix boundaries present
    for (a, b) in zip(bps[begin:end-1], bps[begin+1:end])
        b - a < 1e-9 && continue
        s = (a + b) / 2
        fd = (K_plus(s) .- K_minus(s)) ./ (2 * dω)
        @test norm(fd) > 0
        @test Kω(s) ≈ fd rtol = TEST_ARB_1em4
    end
end

@testset "bend axis on a helix is oriented by the torsion phase" begin
    # T-PHYSICS: in the parallel-transport (Bishop) frame the curvature
    # direction rotates with the raw Frenet torsion integral, with a π/2 offset
    # from the local helix construction. On a circular-core helix the assembled
    # generator is the bend term alone, a linear birefringence generator oriented at
    # φ = φ(0) + ∫₀ˢ τ_g. For a helix of radius R and pitch p (h = p/2π), the
    # curvature κ = R/(R² + h²) and the torsion τ_g = h/(R² + h²) are constant.
    sb = PathBuilder()
    helix!(sb; radius = 0.03, pitch = 0.01, turns = 1.5)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    s = 0.6 * Float64(arc_length(f.path))
    bc  = curvature_in_bishop_frame(f.path, s)
    bc0 = curvature_in_bishop_frame(f.path, 0.0)
    φ   = atan(bc.ky,  bc.kx)
    φ0  = atan(bc0.ky, bc0.kx)
    h = 0.01 / (2π)
    # T-PHYSICS: Bishop angle advances at the geometric torsion rate τ_g = h/(R²+h²)
    @test (φ - φ0) ≈ (h / (0.03^2 + h^2)) * s rtol = TEST_GUARD_ROUNDING
    @test abs(φ - φ0) > 0.1   # orientation test is non-trivial

    κ = 0.03 / (0.03^2 + h^2)
    φ_closed = φ0 + (h / (0.03^2 + h^2)) * s
    Δβ = birefringence_bending(_GEN_XS_CIRC, _GEN_λ, _GEN_T; bend_curvature_per_m = κ)
    expected = FP.linear_birefringence_generator(Δβ, cos(2φ_closed), sin(2φ_closed))
    @test generator_K(f, _GEN_λ)(s) ≈ expected rtol = TEST_GUARD_ROUNDING
end

@testset "intrinsic axes follow ellipse angle + spin phase + twist phase" begin
    # T-PHYSICS: the frozen ellipse axes co-rotate with the glass, so on a spun,
    # twisted straight fiber the assembled generator is a linear retarder oriented at
    # φ = ellipticity_axis_angle + ξ·s + τ_m·s, plus the photoelastic circular term
    # of the twist.
    sb = PathBuilder()
    spin!(sb; rate = 2π)
    straight!(sb; length = 0.5, twist = 1.5)
    f = Fiber(sb; cross_section = _GEN_XS_ELL, T_ref_K = _GEN_T)

    s = 0.2
    φ = _GEN_XS_ELL.ellipticity_axis_angle + spin_phase(f.path, s) + twist_phase(f.path, s)
    @test φ ≈ π / 7 + 2π * s + 1.5 * s rtol = TEST_GUARD_ROUNDING
    φ_closed = π / 7 + 2π * s + 1.5 * s
    Δβ = birefringence_core_noncircularity(_GEN_XS_ELL, _GEN_λ, _GEN_T) +
         birefringence_thermal_stress_asymmetric(_GEN_XS_ELL, _GEN_λ, _GEN_T)
    Δβc = photoelastic_response_to_twist_birefringence(_GEN_XS_ELL, _GEN_λ, _GEN_T;
                                                       twist_rate_rad_per_m = 1.5)
    expected = FP.linear_birefringence_generator(Δβ, cos(2φ_closed), sin(2φ_closed)) +
               FP.circular_birefringence_generator(Δβc)
    @test generator_K(f, _GEN_λ)(s) ≈ expected rtol = TEST_GUARD_ROUNDING
end

@testset "planar bend propagates as a linear retarder with Δβ_b·L retardance" begin
    # T-PHYSICS: a planar bend has zero torsion phase, so K is diagonal,
    # K = diag(iΔβ_b/2, −iΔβ_b/2), and J(L) = diag(e^{iΔβ_b L/2}, e^{−iΔβ_b L/2})
    # — a pure linear retarder of retardance Δβ_b·L on the curvature axis.
    R = 0.05
    θ = π / 2
    sb = PathBuilder()
    bend!(sb; radius = R, angle = θ)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    L = R * θ
    Δβ = birefringence_bending(_GEN_XS_CIRC, _GEN_λ, _GEN_T;
                               bend_curvature_per_m = inv(R))
    J = _fixed_budget_run(f, _GEN_λ, false, SolverParams()).J
    @test J[1, 1] ≈ exp(0.5im * Δβ * L) atol = TEST_GUARD_ROUNDING
    @test J[2, 2] ≈ exp(-0.5im * Δβ * L) atol = TEST_GUARD_ROUNDING
    @test abs(J[1, 2]) < TEST_GUARD_ROUNDING
    @test abs(J[2, 1]) < TEST_GUARD_ROUNDING
end

@testset "tilted planar bend propagates as a linear retarder at axis_angle φ₀" begin
    # T-PHYSICS: a planar bend with non-zero axis_angle φ₀ still has a constant
    # generator K = (iΔβ/2)·M(φ₀) is constant (torsion phase zero), so
    # integrating K·L gives a linear retarder:
    #   J = cos(ΔβL/2)·I + i·sin(ΔβL/2)·[cos2φ₀ sin2φ₀; sin2φ₀ −cos2φ₀]
    # This confirms that axis_angle correctly rotates the retarder fast axis and
    # that the propagation result is independent of the bend plane orientation.
    φ₀ = π / 3
    R  = 0.05
    θ  = π / 2
    sb = PathBuilder()
    bend!(sb; radius = R, angle = θ, axis_angle = φ₀)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    L  = R * θ
    Δβ = birefringence_bending(_GEN_XS_CIRC, _GEN_λ, _GEN_T;
                               bend_curvature_per_m = inv(R))
    c2 = cos(2φ₀)
    s2 = sin(2φ₀)
    J = _fixed_budget_run(f, _GEN_λ, false, SolverParams()).J
    @test J[1, 1] ≈ cos(Δβ * L / 2) + im * sin(Δβ * L / 2) * c2  atol = TEST_GUARD_ROUNDING
    @test J[1, 2] ≈                    im * sin(Δβ * L / 2) * s2  atol = TEST_GUARD_ROUNDING
    @test J[2, 1] ≈                    im * sin(Δβ * L / 2) * s2  atol = TEST_GUARD_ROUNDING
    @test J[2, 2] ≈ cos(Δβ * L / 2) - im * sin(Δβ * L / 2) * c2  atol = TEST_GUARD_ROUNDING
end

@testset "degenerate generators: straight, untwisted, circular core is exactly zero" begin
    # T-PHYSICS: on a straight, untwisted, circular-core fiber every mechanism is in
    # its degenerate limit, so the assembled K and Kω are exactly zero. Cross-section
    # zeros are tested separately in test_fiber_cross_section.jl.
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)
    s = 0.5
    @test generator_K(f, _GEN_λ)(s)  == zeros(ComplexF64, 2, 2)
    @test generator_Kω(f, _GEN_λ)(s) == zeros(ComplexF64, 2, 2)
end

@testset "every generator term on a straight and a tensioned, twisted bend (closed form)" begin
    # T-PHYSICS: in the transported frame, on each row of this path, K and Kω are the
    # signed sum of the four mechanisms, each placed on its own axis:
    #   bend and tension  linear, on the bend plane φ_b (planar bend, no torsion);
    #   ellipticity       linear, at the ellipse angle plus the accumulated twist;
    #   twist             circular, at the photoelastic rate g·τ_m.
    # Tension F scales the bend radius by (1 + ε) and divides its twist rate by the
    # same factor, conserving turns. The magnitudes are the cross-section's own
    # functions; the axes, rates and sum are written here from the authored path. A
    # term dropped or doubled, a bracket read from the wrong row, or Kω built from a
    # K bracket, each misses by a whole term.
    Ls, τs = 0.3, 1.2
    R, θ, φb, τb, F = 0.05, π / 2, π / 5, 0.8, 2.0
    sb = PathBuilder()
    straight!(sb; length = Ls, twist = τs)
    bend!(sb; radius = R, angle = θ, axis_angle = φb, twist = τb,
          meta = [MetaAdd(:tension, F)])
    xs = _GEN_XS_ELL
    f = Fiber(sb; cross_section = xs, T_ref_K = _GEN_T)
    λ, T = _GEN_λ, _GEN_T

    Lb = Float64(arc_length(f.path.seg[2].segment))
    stretch = Lb / (R * θ)                        # 1 + ε
    @test stretch > 1
    κ = inv(R * stretch)
    τb′ = τb / stretch

    lin(Δβ, φ) = FP.linear_birefringence_generator(Δβ, cos(2φ), sin(2φ))
    circ = FP.circular_birefringence_generator
    for ω in (false, true)
        Kfun = ω ? generator_Kω(f, λ) : generator_K(f, λ)
        Δβe = ω ? birefringence_core_noncircularity_dω(xs, λ, T) +
                  birefringence_thermal_stress_asymmetric_dω(xs, λ, T) :
                  birefringence_core_noncircularity(xs, λ, T) +
                  birefringence_thermal_stress_asymmetric(xs, λ, T)
        g(τ) = ω ?
            photoelastic_response_to_twist_birefringence_dω(xs, λ, T;
                                                            twist_rate_rad_per_m = τ) :
            photoelastic_response_to_twist_birefringence(xs, λ, T;
                                                         twist_rate_rad_per_m = τ)
        Δβb = ω ? birefringence_bending_dω(xs, λ, T; bend_curvature_per_m = κ) :
                  birefringence_bending(xs, λ, T; bend_curvature_per_m = κ)
        Δβt = ω ?
            birefringence_tension_axial_dω(xs, λ, T; bend_curvature_per_m = κ,
                                           axial_tension_N = F) :
            birefringence_tension_axial(xs, λ, T; bend_curvature_per_m = κ,
                                        axial_tension_N = F)
        @test Δβt != 0 && Δβb != 0 && Δβe != 0 && g(τb′) != 0

        s1 = 0.5 * Ls                             # the straight row
        K1 = lin(Δβe, xs.ellipticity_axis_angle + τs * s1) + circ(g(τs))
        @test Kfun(s1) ≈ K1 rtol = TEST_GUARD_ROUNDING

        sl = 0.5 * Lb                             # the bend row
        φe = xs.ellipticity_axis_angle + τs * Ls + τb′ * sl
        K2 = lin(Δβb + Δβt, φb) + lin(Δβe, φe) + circ(g(τb′))
        @test Kfun(Ls + sl) ≈ K2 rtol = TEST_GUARD_ROUNDING
    end
end

@testset "two spin runs and two oblique bends (closed form)" begin
    # T-PHYSICS: a planar bend has no torsion, so in the transported frame its
    # curvature stays at one angle throughout. `axis_angle` is read in the chained
    # construction frame, whose normal leaves a planar bend along that bend's
    # curvature while the transported e1 keeps its angle a₁ from it: the construction
    # frame leaves the first bend rotated by a₁, and the second bend's curvature sits
    # at a₁ + a₂ in the transported frame. The spin phase is continuous across the
    # run boundary:
    # ψ(s) = ξ₁·min(s, e) + ξ₂·max(s − e, 0), with e the start of the second run.
    # K on every row is the bend term on its axis plus the ellipticity term at the
    # ellipse angle plus ψ.
    ξ1, ξ2 = 2.0, -3.0
    L1 = 0.3
    R1, θ1, a1 = 0.05, π / 4, 0.2
    R2, θ2, a2 = 0.04, π / 5, 1.0
    L4 = 0.2
    sb = PathBuilder()
    spin!(sb; rate = ξ1)
    straight!(sb; length = L1)
    bend!(sb; radius = R1, angle = θ1, axis_angle = a1)
    spin!(sb; rate = ξ2)
    bend!(sb; radius = R2, angle = θ2, axis_angle = a2)
    straight!(sb; length = L4)
    xs = _GEN_XS_ELL
    f = Fiber(sb; cross_section = xs, T_ref_K = _GEN_T)
    λ, T = _GEN_λ, _GEN_T

    edges = cumsum([0.0, L1, R1 * θ1, R2 * θ2, L4])
    @test edges[end] ≈ arc_length(f.path) rtol = TEST_GUARD_ROUNDING
    ψ(s) = ξ1 * min(s, edges[3]) + ξ2 * max(s - edges[3], 0.0)
    bend_of_row = (nothing, (R1, a1), (R2, a1 + a2), nothing)

    lin(Δβ, φ) = FP.linear_birefringence_generator(Δβ, cos(2φ), sin(2φ))
    Δβe = birefringence_core_noncircularity(xs, λ, T) +
          birefringence_thermal_stress_asymmetric(xs, λ, T)
    K = generator_K(f, λ)
    for c in eachindex(bend_of_row), q in (0.25, 0.5, 0.75)
        s = edges[c] + q * (edges[c+1] - edges[c])
        expected = lin(Δβe, xs.ellipticity_axis_angle + ψ(s))
        if bend_of_row[c] !== nothing
            Rc, ac = bend_of_row[c]
            Δβb = birefringence_bending(xs, λ, T; bend_curvature_per_m = inv(Rc))
            expected += lin(Δβb, ac)
        end
        @test K(s) ≈ expected rtol = TEST_GUARD_ROUNDING
    end
end

@testset "bend generator is the curvature-vector polynomial C·(kx²−ky², 2kxky)" begin
    # T-PHYSICS: bend-stress birefringence is Δβ_b = C·κ², and the
    # bend-axis double-angle pair is ((k_x²−k_y²)/κ², 2k_xk_y/κ²) — the curvature
    # vector k⃗ = dT̂/ds is transverse to the tangent, so k_x² + k_y² = κ²
    # identically. The products the generator needs are therefore
    #     Δβ_b·cos2φ = C·(k_x² − k_y²)        Δβ_b·sin2φ = C·2k_xk_y
    # with no division by κ². This asserts the identity: the cancelled form the
    # term now uses equals magnitude × normalized direction wherever κ ≠ 0.
    R, φ₀ = 0.05, π / 5
    sb = PathBuilder()
    bend!(sb; radius = R, angle = π / 2, axis_angle = φ₀)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    p = f.path
    c = 1
    sl   = 0.5 * p.L0[c]
    kx, ky = PG._bend_axis_vector_at(p.seg[c], sl)
    @test sqrt(kx^2 + ky^2) ≈ inv(R) rtol = TEST_GUARD_ROUNDING      # |k⃗| = κ

    C, _ = Bifrost.FiberCS._birefringence_bending_coefficient(_GEN_XS_CIRC, _GEN_λ, _GEN_T)
    @test C * inv(R)^2 ≈
          birefringence_bending(_GEN_XS_CIRC, _GEN_λ, _GEN_T;
                                bend_curvature_per_m = inv(R)) rtol = TEST_GUARD_ROUNDING

    # Magnitude × normalized direction, the pre-cancellation form.
    c2φ, s2φ = PG._bend_axis_at(p.seg[c], sl)
    expected = FP.linear_birefringence_generator(C * inv(R)^2, c2φ, s2φ)
    C_row = FP._generator_brackets(f, f.cross_section, _GEN_λ, false).bend[c]
    @test FP._bend_term_local(p.seg[c], sl, C_row) ≈ expected rtol = TEST_GUARD_ROUNDING
    @test FP._bend_term_local(p.seg[c], sl, C_row) != zeros(ComplexF64, 2, 2)
end

@testset "straight segment: bend axis vector is exactly zero, not a 0/0 ratio" begin
    # T-GUARDRAIL: on a straight segment the curvature vector
    # vanishes identically, so the *normalized* double-angle pair is 0/0 — NaN.
    # The cancelled form is exactly zero because the polynomial is zero, which is
    # what makes the bend term's guard an optimization rather than a correctness
    # crutch.
    sb = PathBuilder()
    straight!(sb; length = 0.4)
    bend!(sb; radius = 0.05, angle = π / 2)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    p = f.path
    c = 1                                            # the straight lead-in
    sl   = 0.5 * p.L0[c]
    kx, ky = PG._bend_axis_vector_at(p.seg[c], sl)
    @test (kx, ky) == (0.0, 0.0)                     # exact, not merely small
    @test all(isnan, PG._bend_axis_at(p.seg[c], sl))   # the 0/0 form

    C, _ = Bifrost.FiberCS._birefringence_bending_coefficient(_GEN_XS_CIRC, _GEN_λ, _GEN_T)
    @test FP._linear_birefringence_generator_components(
              C * (kx * kx - ky * ky), C * (2 * kx * ky)) == zeros(ComplexF64, 2, 2)
    for ω in (false, true)
        C_row = FP._generator_brackets(f, f.cross_section, _GEN_λ, ω).bend[c]
        @test FP._bend_term_local(p.seg[c], sl, C_row) == zeros(ComplexF64, 2, 2)
    end
end

@testset "twist rotation pinned at θ/(τL) = −g/2 (photoelastic only)" begin
    # T-SIM-REGRESSION: a straight fiber twisted at rate τ rotates linear
    # polarization by −Δβc·L/2 with Δβc = g·τ, g = n²(p₁₁−p₁₂)/2. This is the
    # photoelastic circular response only. The accumulated twist_phase is still
    # present, but it only advects intrinsic linear axes; this circular core has
    # no intrinsic linear axis to rotate. The Born & Wolf circular generator makes
    # the azimuth follow the twist (l-rotatory; bibkey:ulrich1979a), so
    # θ/(τL) = −g/2 ≈ +0.0784 for this cross section at 1550 nm. Update this pin
    # intentionally if the twist model changes.
    τ = 2.0
    Lf = 1.0
    sb = PathBuilder()
    straight!(sb; length = Lf, twist = τ)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    J = _fixed_budget_run(f, _GEN_λ, false, SolverParams()).J
    # J is a real SO(2) rotation; extract the angle from the first column.
    @test abs(imag(J[1, 1])) < TEST_GUARD_ROUNDING
    @test abs(imag(J[2, 1])) < TEST_GUARD_ROUNDING
    θ = atan(real(J[2, 1]), real(J[1, 1]))
    @test θ / (τ * Lf) ≈ 0.0784434293 atol = 1e-8
end

@testset "bend generator is invariant under a curvature-vector sign flip (κ → −κ)" begin
    # T-PHYSICS: the bend generator is even in κ and director-valued. Its scalar
    # birefringence Δβ ∝ 1/R² depends only on the bend-radius magnitude, and the
    # eigen-axis enters as the double-angle pair (cos2φ, sin2φ), invariant under
    # φ → φ+π. So at an equal-radius S-join — where the curvature vector reverses
    # (axis_angle 0 → π) while |κ| is unchanged — K_bend is continuous across the
    # join even though the curvature vector flips sign. (This director
    # invariance is the genuine bend-channel invariant; full birefringence
    # continuity is not, see the radius-change test below.)
    R = 0.05
    θ = π / 2
    sb = PathBuilder()
    bend!(sb; radius = R, angle = θ, axis_angle = 0.0)   # curvature along +e1
    bend!(sb; radius = R, angle = θ, axis_angle = π)     # curvature along −e1 (S-flip)
    # Circular core, no twist/spin: the assembled generator is the bend term only.
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    # Sample the interior of each bend (their midpoints) so the comparison is
    # unambiguously bend-1 (axis_angle 0, κ along +e1) vs bend-2 (axis_angle π,
    # κ along −e1), not the same cell evaluated twice.
    L_bend = R * θ
    K = generator_K(f, _GEN_λ)
    K_bend1 = K(L_bend / 2)
    K_bend2 = K(L_bend + L_bend / 2)
    @test maximum(abs.(K_bend1 .- K_bend2)) < TEST_GUARD_ROUNDING
    # Non-vacuous: the bend generator is appreciably non-zero.
    @test maximum(abs.(K_bend1)) > 1e-3
end

@testset "birefringence discontinuity at a radius-change join coincides with a breakpoint" begin
    # T-GUARDRAIL: bend birefringence ∝ 1/R², so a join between two bends of
    # different radius makes the bend generator jump discontinuously. Birefringence
    # continuity is not a fiber invariant; the PMD integrator is
    # protected because the segment boundary is already a breakpoint, so the
    # propagator never steps across the discontinuity. No dedicated
    # discontinuity-detection mechanism is needed beyond the existing
    # segment-boundary breakpoints.
    R1 = 0.1
    R2 = 0.05
    θ  = π / 2
    sb = PathBuilder()
    bend!(sb; radius = R1, angle = θ)
    bend!(sb; radius = R2, angle = θ)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)

    s_join = R1 * θ                      # arc length at the radius-change boundary
    bps = sort(unique(Float64.(fiber_breakpoints(f))))
    @test any(bp -> isapprox(bp, s_join; atol = TEST_GUARD_ROUNDING), bps)

    # The breakpoint at s_join separates two regions of different bend
    # birefringence: Δβ ∝ 1/R², so the tighter R2 bend has ≈4× the generator
    # magnitude of the R1 bend. Sample each bend's midpoint (unambiguously inside
    # its cell); asserting >3× keeps the discontinuity check non-vacuous with
    # numerical headroom.
    K = generator_K(f, _GEN_λ)
    K_R1 = K(R1 * θ / 2)
    K_R2 = K(R1 * θ + R2 * θ / 2)
    @test maximum(abs.(K_R2)) > 3 * maximum(abs.(K_R1))
end

# -----------------------------------------------------------------------
# Generator-closure arc-length domain
# -----------------------------------------------------------------------

@testset "generator closures reject off-fiber coordinates (T-GUARDRAIL)" begin
    # `generator_K`/`generator_Kω` are exported closures of the reference
    # coordinate `u`. Off the fiber there is no segment to evaluate and the
    # segment formulas extrapolate silently, so an off-domain `u` is a caller
    # error rather than a value. The solver never produces one — it evaluates
    # interval midpoints of a partition derived from these same cells — so this
    # guards the public entry point and any future routing regression.
    sb = PathBuilder()
    bend!(sb; radius = 0.04, angle = π / 2, twist = 0.8)
    straight!(sb; length = 0.3, twist = 1.5)
    catenary!(sb; length = 0.2, a = 0.5)
    f = Fiber(sb; cross_section = _GEN_XS_ELL, T_ref_K = _GEN_T)
    K, Kω = generator_K(f, _GEN_λ), generator_Kω(f, _GEN_λ)
    L = Float64(fiber_breakpoints(f)[end])

    for u in (-1e-6, -0.5, L + 1e-6, 2 * L)
        @test_throws ArgumentError K(u)
        @test_throws ArgumentError Kω(u)
    end

    # The domain is closed and carries the same slack as the geometry queries:
    # both faces evaluate, and a coordinate that misses one by less than the
    # tolerance saturates onto it.
    tol = Bifrost.PathGeometry._ARC_DOMAIN_TOL
    @test K(0.0) == K(-tol)
    @test K(L) == K(L + tol)
    @test Kω(0.0) == Kω(-tol)
    @test Kω(L) == Kω(L + tol)
    @test all(isfinite, K(0.0))
    @test all(isfinite, K(L))
end

@testset "generator terms stay inside the routed segment (T-GUARDRAIL)" begin
    # The catenary's curvature κ(s) = a/(a² + (s - L/2)²) is defined for every
    # real `s`, so an unclamped segment-local position would extrapolate it
    # rather than fail. With `_path_local_s` saturating, a `u` a hair past a
    # row edge must give the same generator as the edge itself — not the
    # analytic continuation of the segment beyond its extent.
    sb = PathBuilder()
    catenary!(sb; length = 0.2, a = 0.05)
    straight!(sb; length = 0.1)
    f = Fiber(sb; cross_section = _GEN_XS_CIRC, T_ref_K = _GEN_T)
    K = generator_K(f, _GEN_λ)
    p = f.path
    edge = p.u0[1] + p.L0[1]
    # Inside the boundary slack the first cell still owns `u`; the saturated
    # position pins the value to the cell's own far edge. Past that slack the
    # next cell rightly owns `u` — the tolerance is deliberately tight so a
    # caller probing just past a joint reaches the far side of it.
    @test K(edge + Bifrost.PathGeometry._ARC_BOUNDARY_TOL) == K(edge)
    @test K(edge + 1e-10) != K(edge)
    @test all(isfinite, K(edge))
end
