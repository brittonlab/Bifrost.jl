using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em4, TEST_GUARD_ROUNDING
using Bifrost.PathGeometry: _ArcConnector
using QuadGK: quadgk
using Bifrost.PathIntegral: _fixed_budget_run
# The Jones invariant below tests one numerical run in transported coordinates.

# Common-mode (polarization-averaged) optical phase: the phase the traceless
# SU(2) Jones generators intentionally drop (a traceless generator carries no
# polarization-averaged propagation constant), reconstructed as a separate scalar
# path integral. See `common_mode_phase` and `β_shift_common_mode` in
# `path-integral.jl` / `fiber-path.jl`.

const _XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
    8.2e-6, 125e-6,
)
const _T_REF = 297.15
const _λ = 1550e-9

include(joinpath(@__DIR__, "bend_shift_fv.jl"))

# ----------------------------
# Common-mode phase
# ----------------------------

@testset "phase delay :: straight uniform fiber" begin
    # T-PHYSICS: a straight, circular-core fiber has a constant common-mode
    # propagation constant β_mean = β₀ + δβ_common, where β₀ = k₀·n_eff and
    # δβ_common = k₀·δn is the isotropic frozen-draw-stress shift (the Ge-doped
    # core / silica cladding have mismatched CTE, so it is nonzero even for this
    # circular core; there is no tension here). Hence Φ = β_mean·L and the
    # common-mode transit time is τ = Φ/ω.
    sb = PathBuilder()
    straight!(sb; length = 2.0)
    f = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)

    k0 = 2π / _λ
    β0 = propagation_constant(_XS, _λ, _T_REF)
    δβ_cm = k0 * n_shift_stress_thermal(_XS, _λ, _T_REF)
    β_mean = β0 + δβ_cm
    Φ = common_mode_phase(f; λ_m = _λ)
    @test Φ ≈ β_mean * f.s_end rtol = TEST_GUARD_ROUNDING
    # T-GUARDRAIL: with no load, β_mean is k₀ times the cross section's total index,
    # so the fiber layer and `n_phase_total` carry one unloaded index. Catches the two
    # drifting apart.
    @test Φ ≈ k0 * n_phase_total(_XS, _λ, _T_REF) * f.s_end rtol = TEST_GUARD_ROUNDING
    # Transit time is Φ/ω by definition.
    ω = 2 * π * u.c / _λ
    @test Φ / ω ≈ β_mean * f.s_end / ω rtol = TEST_GUARD_ROUNDING

    physical_path = PathModel()
    straight!(physical_path; length = 2.0)
    unframed = Fiber(FiberModel(physical_path; cross_section = _XS, T_ref_K = _T_REF))
    @test common_mode_phase(unframed; λ_m = _λ) ≈
          β_mean * unframed.s_end rtol = TEST_GUARD_ROUNDING
end

@testset "common-mode :: phase is additive over splits" begin
    # T-GUARDRAIL: splitting a run into collinear segments adds a breakpoint but
    # cannot change the common-mode phase path integral.
    mk(lengths, xs) = begin
        sb = PathBuilder()
        for L in lengths
            straight!(sb; length = L)
        end
        Fiber(sb; cross_section = xs, T_ref_K = _T_REF)
    end
    @test common_mode_phase(mk([2.0], _XS); λ_m = _λ) ≈
          common_mode_phase(mk([0.5, 1.5], _XS); λ_m = _λ) rtol = TEST_GUARD_ROUNDING
end

@testset "common-mode :: thermal-stress shift survives a circular core" begin
    # T-PHYSICS: the polarization-averaged (monopole, Δm = 0) frozen-draw-stress
    # index shift. The implemented formula is
    #   δn = −(n³/4)·w·[(1+ν)(1−2ν)/(1−ν)·(α_core−α_clad)·(T_soft−T)·(p₁₁+p₁₂)
    #                     + 2·(p₁₂−ν(p₁₁+p₁₂))·(α_core−α_clad)·(T_soft−T)]
    # with the modal weight w = (n/n_eff)·Γ, Γ = 1 − (U²/V²)·(1 − K₀(W)²/K₁(W)²).
    # Unlike the differential (quadrupole) asymmetric thermal stress it carries no
    # ellipse-asymmetry factor, so it is nonzero for a circular core — exactly where the
    # differential term vanishes.
    @test birefringence_thermal_stress_asymmetric(_XS, _λ, _T_REF) == 0.0   # circular ⇒ 0
    V = normalized_frequency(_XS, _λ, _T_REF)
    U = waveguide_factor(V)
    κ = Bifrost.FiberCS._bessel_ratio_k(sqrt(V^2 - U^2))
    n = n_core(_XS, _λ, _T_REF)
    q = n / n_phase_eff(_XS, _λ, _T_REF) * (1 - (U / V)^2 * (1 - 1 / κ^2))
    p11, p12 = photoelastic_constants(_XS.core_material, _T_REF)
    α_core = cte(_XS.core_material, _T_REF)
    α_clad = cte(_XS.cladding_material, _T_REF)
    T_soft = softening_temperature(_XS.core_material, _T_REF)
    ν = poisson_ratio(_XS.core_material, _T_REF)
    ΔαΔT = (α_core - α_clad) * (T_soft - _T_REF)
    expected = -0.25 * n^3 * q * (
        (1 + ν) * (1 - 2ν) / (1 - ν) * (p11 + p12) * ΔαΔT +
        2 * (p12 - ν * (p11 + p12)) * ΔαΔT
    )
    @test n_shift_stress_thermal(_XS, _λ, _T_REF) ≈ expected rtol = TEST_GUARD_ROUNDING
    @test n_shift_stress_thermal(_XS, _λ, _T_REF) != 0.0
end

@testset "common-mode :: applied-tension strain-optic shift" begin
    # T-PHYSICS: a uniform applied tension F gives the axial strain ε_z = F/(π r_clad² Ē)
    # that the bonded core and cladding share, Ē = E_clad + (r_core/r_clad)²·(E_core −
    # E_clad) their area-weighted modulus, and the fiber-Bragg-grating mean strain-optic
    # index shift
    #   δn = −(n³/2)·[p₁₂ − ν(p₁₁ + p₁₂)]·ε_z   (dimensionless).
    # It is isotropic, so it contributes no differential birefringence. Catches the
    # core's modulus alone in place of Ē (1.4 % on this fiber).
    F = 0.8
    r_clad = r_cladding(_XS)
    E_core = youngs_modulus(_XS.core_material, _T_REF)
    E_clad = youngs_modulus(_XS.cladding_material, _T_REF)
    E = E_clad + (r_core(_XS) / r_clad)^2 * (E_core - E_clad)
    p11, p12 = photoelastic_constants(_XS.core_material, _T_REF)
    ν = poisson_ratio(_XS.core_material, _T_REF)
    n = n_core(_XS, _λ, _T_REF)
    ε_z = F / (π * r_clad^2 * E)
    expected = -0.5 * n^3 * (p12 - ν * (p11 + p12)) * ε_z
    @test n_shift_tension_axial(_XS, _λ, _T_REF; axial_tension_N = F) ≈
          expected rtol = TEST_GUARD_ROUNDING
    # Structural guards: zero tension ⇒ no shift; negative tension rejected.
    @test n_shift_tension_axial(_XS, _λ, _T_REF; axial_tension_N = 0.0) == 0.0
    @test_throws ArgumentError n_shift_tension_axial(
        _XS, _λ, _T_REF; axial_tension_N = -1.0)
end

@testset "common-mode :: bend-stress conformal shift" begin
    # A bend's conformally transformed index profile n(x)·(1 + x/R_eff) displaces the
    # LP₀₁ mode toward the higher-index outer side, raising both polarizations equally:
    #   Δβ = (1 + k)²·G/(2β·R²),   k = −(n²/2)·[p₁₂ − ν(p₁₁ + p₁₂)],
    # with G = R²·δ(β²) the second-order shift of β² on the tilted profile
    # (bibkey:kiiveri2022a, Eqs 14 and 20). G itself is checked against a finite-volume
    # solve in the next testset.
    k0 = 2π / _λ
    R = 0.05
    n₀ = n_core(_XS, _λ, _T_REF)
    n₁ = n_cladding(_XS, _λ, _T_REF)
    ρ = r_core(_XS)
    c₀ = 2 * k0^2 * n₀^2 * ρ^2
    c₁ = 2 * k0^2 * n₁^2 * ρ^2
    G = Bifrost.FiberCS._β_sq_shift_bend_mode_factor
    # T-GUARDRAIL: the public shift assembles (1 + k)²·G·κ²/(2β) from G on the bare
    # material indices. rtol is a reproducibility pin: the routes differ by association.
    p11, p12 = photoelastic_constants(_XS.core_material, _T_REF)
    ν = poisson_ratio(_XS.core_material, _T_REF)
    k_eo = -0.5 * n₀^2 * (p12 - ν * (p11 + p12))
    V = normalized_frequency(_XS, _λ, _T_REF)
    @test β_shift_stress_bend(_XS, _λ, _T_REF; bend_curvature_per_m = inv(R)) ≈
          (1 + k_eo)^2 * G(V, c₀, c₁) / (2 * propagation_constant(_XS, _λ, _T_REF) * R^2) rtol =
              TEST_GUARD_ROUNDING

    # T-PHYSICS: the tilt is linear in c_i, so the second-order shift is quadratic,
    # G(V, s·c₀, s·c₁) = s²·G(V, c₀, c₁). T-GUARDRAIL: G > 0 across the solve's range,
    # with the test fiber's c_i at 1550 nm.
    for V in (1.0, 1.849, 2.026, 2.397, 2.5)
        @test G(V, 3c₀, 3c₁) ≈ 9 * G(V, c₀, c₁) rtol = TEST_GUARD_ROUNDING
    end
    for V in range(1.0, 2.5; length = 31)
        @test G(V, c₀, c₁) > 0
    end

    # Raises β (the mode is pulled into the higher-index outer side).
    @test β_shift_stress_bend(_XS, _λ, _T_REF; bend_curvature_per_m = inv(R)) > 0.0
    # T-PHYSICS: R_eff ∝ R, so the shift scales as 1/R² — halving R quadruples it.
    @test β_shift_stress_bend(_XS, _λ, _T_REF; bend_curvature_per_m = 2 / R) ≈
          4 * β_shift_stress_bend(_XS, _λ, _T_REF;
                                  bend_curvature_per_m = inv(R)) rtol = TEST_GUARD_ROUNDING
    # T-GUARDRAIL: a straight fiber bends nothing.
    @test β_shift_stress_bend(_XS, _λ, _T_REF; bend_curvature_per_m = 0.0) == 0.0

    # T-GUARDRAIL: the fiber wiring adds the bend term on curved segments. On a
    # constant-radius arc, β_shift_common_mode = k₀·(frozen-draw-stress δn) +
    # bend-stress β-shift.
    sb = PathBuilder()
    bend!(sb; radius = R, angle = π / 2, axis_angle = 0.0)
    fb = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)
    @test β_shift_common_mode(fb, fb.s_end / 2, _λ) ≈
          k0 * n_shift_stress_thermal(_XS, _λ, _T_REF) +
          β_shift_stress_bend(_XS, _λ, _T_REF; bend_curvature_per_m = inv(R)) rtol =
                TEST_GUARD_ROUNDING
end

@testset "common-mode :: bend shift against a finite-volume solve (T-COMPARE)" begin
    # G = R²·δ(β²) = 2β·Δβ/((1 + k)²·κ²), recovered from the public shift, against
    # bend_shift_fv.jl's nonperturbative solve of the scalar wave equation on the tilted
    # profile, an independent implementation of the same model with no Bessel functions
    # and no perturbation expansion. TEST_ARB_1em4: dominated by the reference's O(h²)
    # discretization error, measured 1.4e-5 to 2.4e-5 at h = 1/200 and 3e-6 to 6e-6 at
    # h = 1/400. It detects the displaced-Gaussian estimate (−2.1 %, −10.1 %, −16.8 % at
    # 1310, 1550, 1700 nm), the cladding tilted at the core index (+0.74 %, +0.98 %,
    # +1.11 %) and Gloge's U in place of the exact eigenvalue (+3.9 %, +5.3 %, +6.3 %).
    p11, p12 = photoelastic_constants(_XS.core_material, _T_REF)
    ν = poisson_ratio(_XS.core_material, _T_REF)
    for λ in (1310e-9, 1550e-9, 1700e-9)
        k0 = 2π / λ
        n₀ = n_core(_XS, λ, _T_REF)
        n₁ = n_cladding(_XS, λ, _T_REF)
        k_eo = -0.5 * n₀^2 * (p12 - ν * (p11 + p12))
        G = 2 * propagation_constant(_XS, λ, _T_REF) *
            β_shift_stress_bend(_XS, λ, _T_REF; bend_curvature_per_m = 1.0) / (1 + k_eo)^2
        ρ = r_core(_XS)
        V = normalized_frequency(_XS, λ, _T_REF)
        G_fv = _bend_shift_fv(V, 2 * k0^2 * n₀^2 * ρ^2, 2 * k0^2 * n₁^2 * ρ^2)
        @test G ≈ G_fv rtol = TEST_ARB_1em4
    end

    # The core and cladding tilts separately and together, at V = 1.85 and 2.4 with the
    # test fiber's c_i at 1550 nm; same reference and tolerance, measured ≤ 3.8e-5 at
    # h = 1/200 and ≤ 9.7e-6 at h = 1/400. V = 1.0 needs a box of 50 core radii or more
    # (W = 0.196) and is left out.
    k0 = 2π / _λ
    ρ = r_core(_XS)
    c₀ = 2 * k0^2 * n_core(_XS, _λ, _T_REF)^2 * ρ^2
    c₁ = 2 * k0^2 * n_cladding(_XS, _λ, _T_REF)^2 * ρ^2
    for V in (1.85, 2.4), (a, b) in ((c₀, 0.0), (0.0, c₁), (c₀, c₁))
        @test Bifrost.FiberCS._β_sq_shift_bend_mode_factor(V, a, b) ≈
              _bend_shift_fv(V, a, b) rtol = TEST_ARB_1em4
    end
end

@testset "common-mode :: fiber assembly leaves the differential generator alone" begin
    # T-GUARDRAIL: β_shift_common_mode sums the active isotropic mechanisms. With no
    # :tension meta it is exactly the frozen-draw-stress term; applied tension adds
    # the strain-optic term on top. Because both raise the two modes equally, they
    # stay out of the traceless generator K — a straight (unbent) fiber stays the
    # identity Jones matrix even under tension, while the common-mode phase
    # Φ = β_mean·L picks up both shifts.
    k0 = 2π / _λ
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    f = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)
    @test β_shift_common_mode(f, 0.5, _λ) ≈
          k0 * n_shift_stress_thermal(_XS, _λ, _T_REF) rtol = TEST_GUARD_ROUNDING

    F = 0.8
    sbt = PathBuilder()
    straight!(sbt; length = 1.0, meta = [MetaAdd(:tension, F)])
    ft = Fiber(sbt; cross_section = _XS, T_ref_K = _T_REF)
    J = _fixed_budget_run(ft, _λ, false, SolverParams()).J
    @test J ≈
          [1.0 0.0; 0.0 1.0] atol =
          TEST_GUARD_ROUNDING               # isotropic ⇒ identity Jones
    L = ft.s_end
    β_mean = propagation_constant(_XS, _λ, _T_REF) +
             k0 * n_shift_stress_thermal(_XS, _λ, _T_REF) +
             k0 * n_shift_tension_axial(_XS, _λ, _T_REF; axial_tension_N = F)
    @test common_mode_phase(ft; λ_m = _λ) ≈ β_mean * L rtol = TEST_GUARD_ROUNDING
end

@testset "common-mode :: 90° bend assembles all three β contributions" begin
    # T-PHYSICS: on a constant-radius arc the three isotropic contributions —
    # baseline β₀ = k₀·n_eff, thermal-stress shift k₀·δn_thermal, and bend-stress
    # shift δβ_bend — are all constant along the arc. The common-mode phase is
    # therefore Φ = β_mean·L with β_mean = β₀ + k₀·δn_thermal + δβ_bend and
    # L = R·θ. Checks that fiber-path.jl assembles them correctly.
    R = 0.05
    θ = π / 2
    sb = PathBuilder()
    bend!(sb; radius = R, angle = θ, axis_angle = 0.0)
    f = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)
    L = R * θ
    k0 = 2π / _λ
    β₀ = propagation_constant(_XS, _λ, _T_REF)
    δβ_thermal = k0 * n_shift_stress_thermal(_XS, _λ, _T_REF)
    δβ_bend = β_shift_stress_bend(_XS, _λ, _T_REF; bend_curvature_per_m = inv(R))
    β_mean = β₀ + δβ_thermal + δβ_bend
    @test common_mode_phase(f; λ_m = _λ) ≈ β_mean * L rtol = TEST_GUARD_ROUNDING
end

# ∫κ² ds over one row (1/m), written from the segment's own fields, not from Bifrost's
# `curvature`: θ/R for an arc, summed over a connector's pieces, and for a catenary,
# κ = a/(a² + u²) with u = s − L/2, by adaptive quadrature.
_κ²_integral(seg::StraightSegment) = 0.0
_κ²_integral(seg::BendSegment) = seg.angle / seg.radius
_κ²_integral(seg::_ArcConnector) = sum(ps -> _κ²_integral(ps.segment), seg.path.seg)
_κ²_integral(seg::CatenarySegment) =
    quadgk(u -> seg.a^2 / (seg.a^2 + u^2)^2, -seg.length / 2, seg.length / 2;
           rtol = 1e-13)[1]

@testset "common-mode :: bend term integrated over varying curvature (T-PHYSICS)" begin
    # On a row whose temperature T and tension F are constant,
    #   ∫ β_mean ds = k₀·(n_phase_total(T) + δn_tension(F))·L + C(T)·∫κ² ds,
    # because the bend-stress shift is C·κ² (its κ² scaling is checked above). A
    # connector's arcs, its expansion joint and a catenary vary κ inside one row, which a
    # single midpoint sample misses: measured −1.7e-2, +1.68, −0.58 and +1.6e-2 rad on the
    # four fixtures below. The tolerance is arbitrary, dominated by the rounding of
    # Φ ≈ 7e7 rad (ulp 1.5e-8 rad).
    k0 = 2π / _λ
    function expected_phase(f)
        p = f.path
        Φ = 0.0
        for c in eachindex(p.seg)
            L0 = p.L0[c]
            L0 > 0 || continue
            s = p.u0[c] + L0 / 2
            T, F = temperature(f, s), tension(f, s)
            n = n_phase_total(_XS, _λ, T)
            iszero(F) || (n += n_shift_tension_axial(_XS, _λ, T; axial_tension_N = F))
            C = β_shift_stress_bend(_XS, _λ, T; bend_curvature_per_m = 1.0)
            Φ += k0 * n * L0 + C * _κ²_integral(p.seg[c].segment)
        end
        return Φ
    end
    fiber(path) = solve(FiberModel(path; cross_section = _XS, T_ref_K = _T_REF))

    unstrained = PathModel()
    straight!(unstrained; length = 1.0)
    labframe!(unstrained)
    strained = PathModel()
    straight!(strained; length = 1.0, meta = [MetaAdd(:T_K, 10.0), MetaAdd(:tension, 0.5)])
    labframe!(strained)
    jump = PathModel()
    straight!(jump; length = 0.3)
    bend!(jump; radius = 0.05, angle = π / 3)
    jumpto!(jump; point = (0.4, 0.2, 0.5), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.03)
    hanging = PathModel()
    straight!(hanging; length = 0.2)
    catenary!(hanging; a = 0.5, length = 1.0)

    fibers = map(fiber, (unstrained, strained, jump, hanging))
    # The strained connector carries an expansion joint, and its midpoint lies in it.
    joint = only(ps.segment for ps in fibers[2].path.seg if ps.segment isa _ArcConnector)
    @test joint.joint_angle > 0
    for f in fibers
        @test abs(common_mode_phase(f; λ_m = _λ) - expected_phase(f)) < 1e-6
    end
end
