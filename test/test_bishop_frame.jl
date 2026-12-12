using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em4, TEST_ARB_1em6, TEST_GUARD_ROUNDING,
               TEST_PIN_REPRODUCIBILITY_DGD, TEST_PIN_REPRODUCIBILITY_JONES
using Bifrost.PathIntegral: _fixed_budget_run
# Open-path optical checks use fixed numerical runs in the Bishop basis.

# -----------------------------------------------------------------------
# Transported (Bishop) frame: physics and guardrail tests
#
# The geometry layer exposes `bishop_e1`/`bishop_e2` as the parallel-transported
# (relatively-parallel) pair (e1, e2): zero twist about the tangent, continuous
# along the whole path, anchored at s = 0 by the static lab-frame Gram–Schmidt
# convention of `_initial_frame_from_tangent`. The fiber layer projects the
# curvature vector onto that pair to orient bend birefringence. These tests pin
# the defining properties of the transport and the Jones-level consequences
# that the old ∫τ_geom (Frenet) gauge got wrong.
# -----------------------------------------------------------------------

const BISHOP_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    manufacturer = "Corning",
    model_number = "SMF-like (bishop tests)",
)

const BISHOP_XS_ELLIPTICAL = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    manufacturer = "Corning",
    model_number = "SMF-like elliptical (bishop tests)",
    ellipticity_axis_ratio = 1.05,
)

const BISHOP_λ = 1550e-9

# Mixed path exercising every authored segment type plus two consecutive connectors.
function _bishop_mixed_path()
    sb = PathBuilder()
    straight!(sb; length = 0.2)
    bend!(sb; radius = 0.05, angle = π / 2, axis_angle = π / 6)
    catenary!(sb; a = 0.3, length = 0.2)
    helix!(sb; radius = 0.04, pitch = 0.03, turns = 1.5)
    # Absolute target of the former relative jump (Δ = (0.05, 0.03, 0.1)).
    jumpto!(sb; point = (0.0803709678111243, 0.08104321605216094, 0.33915428181597246),
            min_bend_radius = 0.05)
    jumpto!(sb; point = (0.0, 0.0, 0.9), min_bend_radius = 0.01)
    return build(sb)
end

# Smallest absolute angular difference modulo 2π.
_wrap_angle(x) = mod(x + π, 2π) - π

@testset "Bishop — (T, e1, e2) orthonormal over a mixed path" begin
    # T-GUARDRAIL: the transported frame must stay right-handed orthonormal on
    # every segment type, connectors included.
    b = _bishop_mixed_path()
    L = Float64(s_end(b))
    for s in range(1e-6, L - 1e-6; length = 401)
        T = tangent(b, s); e1 = bishop_e1(b, s); e2 = bishop_e2(b, s)
        @test abs(norm(T) - 1) < TEST_GUARD_ROUNDING
        @test abs(norm(e1) - 1) < TEST_GUARD_ROUNDING
        @test abs(dot(T, e1)) < TEST_GUARD_ROUNDING
        @test norm(cross(T, e1) - e2) < TEST_GUARD_ROUNDING
    end
end

@testset "Bishop — zero twist about the tangent" begin
    # T-PHYSICS: the defining property of a relatively-parallel field is
    # de1/ds ∥ T, i.e. ⟨de1/ds, e2⟩ = 0 — the frame never rotates about the
    # tangent. Here, ⟨X1, X2⟩ denontes the inner product (dot product). 
    # Verified by central differences inside every segment (segment
    # joints are breakpoints, where e1 is continuous but de1/ds may jump).
    b = _bishop_mixed_path()
    L = Float64(s_end(b))
    bps = breakpoints(b)
    h = 1e-6
    for s in range(1e-4, L - 1e-4; length = 801)
        minimum(abs.(bps .- s)) > 2h || continue
        e2 = bishop_e2(b, s)
        de1 = (bishop_e1(b, s + h) - bishop_e1(b, s - h)) ./ (2h)
        @test abs(dot(de1, e2)) < TEST_ARB_1em6   # rad/m, FD-limited
    end
end

@testset "Bishop — static lab-frame anchor at s = 0" begin
    # T-PHYSICS: e1(0) is the Gram–Schmidt projection of the world axis least
    # aligned with the start tangent — a static lab convention, independent of
    # any curvature that follows. Derivation: ref = argmin_axis |T·axis|;
    # e1(0) = (ref − (ref·T) T) / ‖·‖.
    cases = (
        ((0.0, 0.0, 1.0), [1.0, 0.0, 0.0]),   # T = ẑ → ref = x̂ → e1 = x̂
        ((1.0, 0.0, 0.0), [0.0, 1.0, 0.0]),   # T = x̂ → ref = ŷ → e1 = ŷ
        ((0.0, 1.0, 0.0), [1.0, 0.0, 0.0]),   # T = ŷ → ref = x̂ → e1 = x̂
    )
    for (tdir, e1_expected) in cases
        sb = PathBuilder(; outgoing_tangent = tdir)
        straight!(sb; length = 0.3)
        # A bend AFTER the start must not affect the anchor.
        bend!(sb; radius = 0.05, angle = π / 3, axis_angle = 0.4)
        b = build(sb)
        @test bishop_e1(b, 0.0) ≈ e1_expected atol = TEST_GUARD_ROUNDING
    end
    # Oblique tangent: e1 = (x̂ − (x̂·T)T)/‖·‖ with T = (1,1,1)/√3.
    T = [1.0, 1.0, 1.0] ./ sqrt(3.0)
    e1_expected = normalize([1.0, 0.0, 0.0] .- dot([1.0, 0.0, 0.0], T) .* T)
    sb = PathBuilder(; outgoing_tangent = Tuple(T))
    straight!(sb; length = 0.3)
    @test bishop_e1(build(sb), 0.0) ≈ e1_expected atol = TEST_GUARD_ROUNDING
end

@testset "Bishop — perpendicular corner has distinct Jones axes" begin
    # T-PHYSICS: two equal 90° bends of radius R. In the transported gauge the
    # first bend's axis is θ_b = 0 and the second's is θ_b = axis_angle (the
    # transport carries e1 through the joint unchanged; the curvature direction
    # jumps physically).
    #
    # Same plane (axis_angle = 0): one retarder, K = (iΔβ/2)σ3, total phase
    #   Δβ·2ℓ  →  J = diag(e^{iΔβℓ}, e^{−iΔβℓ}),  ℓ = Rπ/2.
    # Perpendicular planes (axis_angle = π/2): cos2φ flips sign, so the second
    # generator is exactly −K and the bend contributions cancel:
    #   J = e^{ℓ(−K)} e^{ℓK} = 𝟙.
    R = 0.05
    ℓ = R * π / 2
    function corner_J(axis2)
        sb = PathBuilder()
        straight!(sb; length = 0.1)
        bend!(sb; radius = R, angle = π / 2)
        bend!(sb; radius = R, angle = π / 2, axis_angle = axis2)
        straight!(sb; length = 0.1)
        f = Fiber(build(sb); cross_section = BISHOP_XS, T_ref_K = 297.15)
        J = _fixed_budget_run(f, BISHOP_λ, false, SolverParams()).J
        return J, f
    end
    J_same, f_same = corner_J(0.0)
    J_perp, f_perp = corner_J(π / 2)

    Δβ = birefringence_bending(BISHOP_XS, BISHOP_λ, 297.15;
                               bend_curvature_per_m = inv(R))
    @test J_same[1, 1] ≈ exp(1im * Δβ * ℓ) atol = TEST_GUARD_ROUNDING
    @test abs(J_same[1, 2]) < TEST_GUARD_ROUNDING
    @test J_perp ≈ Matrix{ComplexF64}(I, 2, 2) atol = TEST_GUARD_ROUNDING
    @test maximum(abs.(J_same .- J_perp)) > 1e-3   # physically distinct

    # The projected curvature components rotate with the bend plane.
    s_b1 = 0.1 + 0.5ℓ
    s_b2 = 0.1 + ℓ + 0.5ℓ
    bc1 = curvature_in_bishop_frame(f_perp.path, s_b1)
    bc2 = curvature_in_bishop_frame(f_perp.path, s_b2)
    @test bc1.kx ≈ 1 / R atol = TEST_GUARD_ROUNDING
    @test abs(bc1.ky) < TEST_GUARD_ROUNDING
    @test abs(bc2.kx) < TEST_GUARD_ROUNDING
    @test bc2.ky ≈ 1 / R atol = TEST_GUARD_ROUNDING
end

@testset "Bishop — S-bend equals one continuous bend (mod-π axis)" begin
    # T-PHYSICS: bend(θ, axis 0) then bend(θ, axis π): the second curvature
    # vector points along −e1, i.e. axis angle π. A linear retarder depends on
    # its axis only mod π (cos2φ, sin2φ are π-periodic), so the S-bend's Jones
    # matrix equals that of ONE continuous bend of angle 2θ — even though the
    # geometry differs completely. (The old gauge already treated these as the
    # same axis but for the wrong reason — no torsion anywhere; in the
    # transported gauge the equality is the physically derived statement.)
    R = 0.05
    θ = π / 2
    sb1 = PathBuilder()
    bend!(sb1; radius = R, angle = θ)
    bend!(sb1; radius = R, angle = θ, axis_angle = π)
    f_s = Fiber(build(sb1); cross_section = BISHOP_XS, T_ref_K = 297.15)
    J_s = _fixed_budget_run(f_s, BISHOP_λ, false, SolverParams()).J

    sb2 = PathBuilder()
    bend!(sb2; radius = R, angle = 2θ)
    f_c = Fiber(build(sb2); cross_section = BISHOP_XS, T_ref_K = 297.15)
    J_c = _fixed_budget_run(f_c, BISHOP_λ, false, SolverParams()).J

    @test J_s ≈ J_c atol = TEST_GUARD_ROUNDING

    # The S-joint axis flip is visible in the curvature projections: (κ, 0)
    # before the joint, (−κ, 0) after.
    ℓ = R * θ
    bc_a = curvature_in_bishop_frame(f_s.path, 0.5ℓ)
    bc_b = curvature_in_bishop_frame(f_s.path, 1.5ℓ)
    @test bc_a.kx ≈ 1 / R atol = TEST_GUARD_ROUNDING
    @test bc_b.kx ≈ -1 / R atol = TEST_GUARD_ROUNDING
end

@testset "Bishop — helix bend axis advances at the torsion rate" begin
    # T-PHYSICS: inside a helix the Frenet normal (and with it the curvature
    # vector k⃗ = κN̂) rotates about the tangent at the geometric torsion rate
    # τ = h/(R² + h²) relative to any relatively-parallel field, so
    #   θ_b(s) − θ_b(0⁺) = τ·s.
    # Across a helix → bend(axis_angle = 0) joint the curvature direction is
    # continuous (the bend inherits the helix's end normal), so θ_b must not
    # jump — the one case the old hybrid gauge got right, kept as regression.
    R = 0.05
    pitch = 0.02
    turns = 3.0
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    helix!(sb; radius = R, pitch = pitch, turns = turns)
    bend!(sb; radius = R, angle = π / 2, axis_angle = 0.0)
    f = Fiber(build(sb); cross_section = BISHOP_XS, T_ref_K = 297.15)

    h = pitch / (2π)
    τ = h / (R^2 + h^2)
    L_helix = turns * 2π * sqrt(R^2 + h^2)
    s0 = 0.3 + 1e-9
    θ0 = bend_geometry(f, s0).theta_b
    for frac in (0.2, 0.5, 0.8)
        s = 0.3 + frac * L_helix
        θ = bend_geometry(f, s).theta_b
        @test abs(_wrap_angle(θ - θ0 - τ * frac * L_helix)) < TEST_ARB_1em6
    end
    # Joint continuity helix → bend(axis_angle = 0).
    s_joint = 0.3 + L_helix
    θ_before = bend_geometry(f, s_joint - 1e-9).theta_b
    θ_after  = bend_geometry(f, s_joint + 1e-9).theta_b
    @test abs(_wrap_angle(θ_after - θ_before)) < TEST_ARB_1em6
end

@testset "Bishop — pre-refactor regression anchors" begin
    # T-SIM-REGRESSION: values captured on the pre-Bishop code for two reference
    # fibers at 1550 nm, circular core.
    #
    # (a) Planar straight(0.5) → bend(R=0.05, π/2) → straight(0.5): the old
    #     gauge is exactly correct on planar paths (torsion
    #     phase ≡ 0 and the anchor coincides), so J must match bit-for-bit
    #     and DGD to well below 1 fs.
    # (b) straight(0.3) → helix(R=0.05, pitch=0.02, turns=3) →
    #     bend(R=0.05, π/2, axis 0): old and new gauges differ by a constant
    #     conjugation J ↦ R J Rᵀ from the helix entry onward, so J is NOT
    #     comparable — but DGD is gauge-invariant and must match. Its value is the
    #     fourth-order solve's at the default rtol, 2.8e-9 (relative) from the
    #     converged 5.5304640244e-16.
    sbB = PathBuilder()
    straight!(sbB; length = 0.5)
    bend!(sbB; radius = 0.05, angle = π / 2)
    straight!(sbB; length = 0.5)
    fibB = Fiber(build(sbB); cross_section = BISHOP_XS, T_ref_K = 297.15)
    runB = _fixed_budget_run(fibB, BISHOP_λ, true, SolverParams())
    JB, GB = runB.J, runB.J_dw
    @test JB[1, 1] ≈ +9.994511167114496e-01 - 3.312801388910522e-02im atol =
          TEST_PIN_REPRODUCIBILITY_JONES
    @test JB[2, 2] ≈ +9.994511167114496e-01 + 3.312801388910522e-02im atol =
          TEST_PIN_REPRODUCIBILITY_JONES
    @test abs(JB[1, 2]) < TEST_PIN_REPRODUCIBILITY_JONES
    @test abs(JB[2, 1]) < TEST_PIN_REPRODUCIBILITY_JONES
    @test dgd(JB, GB) ≈ 5.661025681660720e-17 rtol =
          TEST_PIN_REPRODUCIBILITY_DGD

    sbA = PathBuilder()
    straight!(sbA; length = 0.3)
    helix!(sbA; radius = 0.05, pitch = 0.02, turns = 3.0)
    bend!(sbA; radius = 0.05, angle = π / 2, axis_angle = 0.0)
    fibA = Fiber(build(sbA); cross_section = BISHOP_XS, T_ref_K = 297.15)
    runA = _fixed_budget_run(fibA, BISHOP_λ, true, SolverParams())
    JA, GA = runA.J, runA.J_dw
    @test dgd(JA, GA) ≈ 5.53046400902729e-16 rtol =
          TEST_PIN_REPRODUCIBILITY_DGD
end

@testset "Bishop — bishop_e1 is continuous through an oblique bend" begin
    # T-GUARDRAIL: the transported frame runs through every segment joint without a
    # jump, so the straights after an oblique bend continue the bend's exit frame
    # rather than restarting from a lab anchor. That only tests something if
    # continuing the frame matters: after the oblique bend the row's entry e1 lies
    # far from the lab anchor of its own tangent (measured 1.93).
    #
    # Each row's stored entry e1 equals the previous row's exit e1 (measured equal;
    # atol 1e-12 is a guard, arbitrary, dominated by the transport's rounding), and the
    # sampled e1 straddling each joint agrees to atol 1e-7: the transport rate is
    # bounded by κ ≤ 1/R = 20/m, so a continuous frame moves ≤ 4e-8 over the 2e-9
    # straddle (measured 1.7e-8), while a re-anchored frame jumps by O(1).
    # Orthonormality bounds as in the mixed-path test above.
    R = 0.05
    L1 = 0.2
    τm = 6.0   # rad/m mechanical twist after the bend
    sb = PathBuilder()
    straight!(sb; length = L1)
    bend!(sb; radius = R, angle = π / 2, axis_angle = π / 6)
    straight!(sb; length = 0.25, twist = τm)
    straight!(sb; length = 0.15)
    p = build(sb)

    L = Float64(s_end(p))
    @test L ≈ L1 + R * π / 2 + 0.25 + 0.15 atol = TEST_GUARD_ROUNDING
    e1_lab = Bifrost.PathGeometry._initial_frame_from_tangent(
        Tuple(p.seg[3].placement_frame[:, 3]))[2]
    @test norm(p.seg[3].bishop_e1 - e1_lab) > 0.1
    for c in (firstindex(p.seg) + 1):lastindex(p.seg)
        e1_exit = Bifrost.PathGeometry._bishop_basis_at(p.seg[c - 1], p.L0[c - 1]).bishop_e1
        @test p.seg[c].bishop_e1 ≈ e1_exit atol = TEST_GUARD_ROUNDING
        @test bishop_e1(p, p.u0[c] - 1e-9) ≈
              bishop_e1(p, p.u0[c] + 1e-9) atol = TEST_ARB_1em6
    end
    for s in range(1e-6, L - 1e-6; length = 101)
        T = tangent(p, s); e1 = bishop_e1(p, s); e2 = bishop_e2(p, s)
        @test abs(norm(e1) - 1) < TEST_GUARD_ROUNDING
        @test abs(dot(T, e1)) < TEST_GUARD_ROUNDING
        @test norm(cross(T, e1) - e2) < TEST_GUARD_ROUNDING
    end
end

@testset "Bishop — spin phase is continuous across a spin-run boundary" begin
    # T-PHYSICS: material spin rotates the intrinsic (linear) axis about the
    # tangent at rate ξ, so spin_phase(s) = ∫₀ˢ ξ. Restarting the spin run with the
    # same rate must neither reset nor jump that running phase: it must equal ξ·L₁ at
    # the run boundary and ξ·(L₁+L₂) at the end, and agree pointwise with one run.
    # `build` seeds each run's start phase to enforce this (the spin half of the
    # condition).
    ξ = 3.0            # rad/m
    L1 = 0.4; L2 = 0.6
    # Reference: one spinning run over the whole length.
    sb = PathBuilder()
    spin!(sb; rate = ξ)
    straight!(sb; length = L1 + L2)
    p_one = build(sb)
    # Two runs of the same rate.
    sb2 = PathBuilder()
    spin!(sb2; rate = ξ)
    straight!(sb2; length = L1)
    spin!(sb2; rate = ξ)
    straight!(sb2; length = L2)
    p_two = build(sb2)
    @test p_two.spin_run == [1, 2]

    @test spin_phase(p_two, 0.0) == 0.0
    @test spin_phase(p_two, L1) ≈ ξ * L1 atol = TEST_GUARD_ROUNDING
    @test spin_phase(p_two, L1 + L2) ≈ ξ * (L1 + L2) atol = TEST_GUARD_ROUNDING
    # No jump straddling the boundary (a reset bug would jump by ≈ ξ·L₁ ≫ atol).
    @test spin_phase(p_two, L1 - 1e-7) ≈ spin_phase(p_two, L1 + 1e-7) atol = TEST_ARB_1em4
    # The run boundary is invisible: two runs and one agree pointwise.
    for s in range(1e-6, L1 + L2 - 1e-6; length = 41)
        @test spin_phase(p_two, s) ≈ spin_phase(p_one, s) atol = TEST_GUARD_ROUNDING
    end
end

@testset "Bishop — twist phase is continuous across segment joints" begin
    # T-PHYSICS: mechanical-twist phase is the running ∫₀ˢ τ_m — piecewise linear,
    #     φ(s) = τa·min(s, La) + τb·clamp(s − La, 0, Lb) + τc·clamp(s − La − Lb, 0, Lc),
    # continuous at every segment joint, with end value Σ τ_i·ℓ_i (the twist
    # half). atol 1e-9: arbitrary, dominated by the rounding of the per-row entry
    # phases.
    τa = 5.0; τb = -2.0; τc = 8.0
    La = 0.2; Lb = 0.3; Lc = 0.25
    Ltot = La + Lb + Lc
    expected_total = τa * La + τb * Lb + τc * Lc
    sb = PathBuilder()
    straight!(sb; length = La, twist = τa)
    straight!(sb; length = Lb, twist = τb)
    straight!(sb; length = Lc, twist = τc)
    p = build(sb)

    @test twist_phase(p, 0.0) == 0.0
    @test twist_phase(p, Ltot) ≈ expected_total atol = TEST_GUARD_ROUNDING
    # No jump at either segment joint.
    for s_join in (La, La + Lb)
        @test twist_phase(p, s_join - 1e-7) ≈
              twist_phase(p, s_join + 1e-7) atol = TEST_ARB_1em4
    end
    φ(s) = τa * min(s, La) + τb * clamp(s - La, 0.0, Lb) + τc * clamp(s - La - Lb, 0.0, Lc)
    for s in range(1e-6, Ltot - 1e-6; length = 61)
        @test twist_phase(p, s) ≈ φ(s) atol = TEST_GUARD_ROUNDING
    end
end

@testset "Bishop — material rotation orients the ellipticity axis continuously" begin
    # T-PHYSICS: the intrinsic-linear (ellipticity) axis rides the Bishop frame,
    # rotated by the material-rotation phase ellipticity_axis_angle + spin_phase +
    # twist_phase. With BOTH spin and twist present, that combined phase —
    # and hence the (cos2φ, sin2φ) axis pair and the generator K it feeds — must be
    # continuous across a segment joint; otherwise the joint would silently jog the
    # ellipse axis. The linear part of K is its imaginary part, K = (i/2)·Δβ·
    # [c2φ s2φ; s2φ −c2φ], while the twist's circular term is real; with Δβ > 0 the
    # axis pair is read off K directly.
    ξ = 3.0; τm = 6.0
    L1 = 0.4; L2 = 0.5
    sb = PathBuilder()
    spin!(sb; rate = ξ)
    straight!(sb; length = L1, twist = τm)
    straight!(sb; length = L2, twist = τm)
    f = Fiber(build(sb); cross_section = BISHOP_XS_ELLIPTICAL, T_ref_K = 297.15)
    K = generator_K(f, BISHOP_λ)
    axis(s) = (k = K(s); (imag(k[1, 1]), imag(k[1, 2])) ./ hypot(imag(k[1, 1]),
                                                                  imag(k[1, 2])))

    # The combined phase has genuinely rotated by the joint (non-vacuous): the
    # axis pair at L1 differs from its s = 0 value by the (spin+twist)·L1 turn.
    c0, s0 = axis(1e-7)
    cB, sB = axis(L1)
    @test cB ≈ cos(2 * (ξ + τm) * L1) atol = TEST_GUARD_ROUNDING
    @test sB ≈ sin(2 * (ξ + τm) * L1) atol = TEST_GUARD_ROUNDING
    @test hypot(cB - c0, sB - s0) > 0.5

    # Continuity of the axis pair straddling the joint: the two-sided values
    # match to the smooth ∼(ξ+τm)·2ε FD variation, while a phase reset at the
    # joint would jump 2φ by ∼2ξ·L1 ≈ 2.4 rad — orders of magnitude larger.
    c_before, s_before = axis(L1 - 1e-9)
    c_after,  s_after  = axis(L1 + 1e-9)
    @test c_before ≈ c_after atol = TEST_ARB_1em6
    @test s_before ≈ s_after atol = TEST_ARB_1em6
    # ...and of the generator it parameterizes (same magnitude, same axis, same
    # twist rate on both sides → continuous 2×2 generator).
    K_before = K(L1 - 1e-9)
    K_after  = K(L1 + 1e-9)
    @test maximum(abs.(K_before .- K_after)) < TEST_ARB_1em6
    @test maximum(abs.(K_before)) > 1e-3   # elliptical core actually contributes
end

@testset "Bishop — a restarted spin run leaves elliptical optics unchanged" begin
    # T-PHYSICS: the optics-level closure of frame continuity. A fiber that spins,
    # twists, AND has an elliptical core is maximally sensitive to the spin and
    # twist phases (both rotate the ellipse axis). Restarting its spin run with the
    # same rate after an oblique bend must leave the propagated Jones matrix unchanged
    # — the end-to-end proof that spin, twist, and ellipticity phases are all
    # continuous across a run boundary. atol 1e-8: arbitrary, dominated by the
    # solver's default tolerances.
    R = 0.05; L1 = 0.2; τm = 6.0; ξ = 4.0
    author(restart) = begin
        sb = PathBuilder()
        spin!(sb; rate = ξ)
        straight!(sb; length = L1)
        bend!(sb; radius = R, angle = π / 2, axis_angle = π / 6)
        restart && spin!(sb; rate = ξ)
        straight!(sb; length = 0.25, twist = τm)
        straight!(sb; length = 0.15)
        build(sb)
    end
    p_one = author(false)
    p_two = author(true)

    L = Float64(s_end(p_one))
    @test Float64(s_end(p_two)) ≈ L atol = TEST_GUARD_ROUNDING
    # Spin is genuinely present and continued across the run boundary (non-vacuous).
    @test spin_phase(p_two, L) ≈ ξ * L atol = TEST_GUARD_ROUNDING
    @test p_two.spin_run == [1, 1, 2, 2]
    @test all(==(ξ), p_two.spin_rate)
    # Identical material-rotation phase along the whole path...
    for s in range(1e-6, L - 1e-6; length = 51)
        @test spin_phase(p_two, s) ≈ spin_phase(p_one, s) atol = TEST_GUARD_ROUNDING
        @test twist_phase(p_two, s) ≈ twist_phase(p_one, s) atol = TEST_GUARD_ROUNDING
    end
    # ...hence identical optics with an axis-sensitive elliptical core.
    f_one = Fiber(p_one; cross_section = BISHOP_XS_ELLIPTICAL, T_ref_K = 297.15)
    f_two = Fiber(p_two; cross_section = BISHOP_XS_ELLIPTICAL, T_ref_K = 297.15)
    J1 = _fixed_budget_run(f_one, BISHOP_λ, false, SolverParams()).J
    J2 = _fixed_budget_run(f_two, BISHOP_λ, false, SolverParams()).J
    @test J1 ≈ J2 atol = TEST_GUARD_ROUNDING
end

@testset "Bishop — pure mechanical twist is untouched" begin
    # T-GUARDRAIL: mechanical twist is material, not geometric. On a straight
    # twisted fiber the transported frame is constant, twist_phase still
    # accumulates ∫τ_m ds = τ·L, and the Jones output is the pure circular-
    # birefringence rotation J = R(−Δβc·L/2) (real rotation matrix; the Born &
    # Wolf circular generator rotates the azimuth by −Δβc/2 per unit length).
    τm = 4π   # rad/m
    Lf = 0.5
    sb = PathBuilder()
    straight!(sb; length = Lf, twist = τm)
    b = build(sb)
    @test twist_phase(b, Lf) ≈ τm * Lf atol = TEST_GUARD_ROUNDING
    @test bishop_e1(b, Lf - 1e-6) ≈ bishop_e1(b, 1e-6) atol = TEST_GUARD_ROUNDING

    f = Fiber(b; cross_section = BISHOP_XS, T_ref_K = 297.15)
    J = _fixed_budget_run(f, BISHOP_λ, false, SolverParams()).J
    Δβc = photoelastic_response_to_twist_birefringence(BISHOP_XS, BISHOP_λ, 297.15;
                                                       twist_rate_rad_per_m = τm)
    φ = -0.5 * Δβc * Lf
    @test J ≈ [cos(φ) -sin(φ); sin(φ) cos(φ)] atol = TEST_GUARD_ROUNDING
end
