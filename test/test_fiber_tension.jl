using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em6, TEST_GUARD_ROUNDING
using Bifrost: TEST_ARB_1em12
using MonteCarloMeasurements

# Fiber-layer per-segment tension (`:tension`). Like `:T_K`, an
# absolute axial tension in Newtons plays a dual role: it elongates the segment
# by (1 + ε) with ε = F/(π·r_cladding²·Ē), Ē the area-weighted Young's modulus of core
# and cladding, and it sets the segment's axial-tension photoelastic birefringence (a
# linear birefringence on the bend eigen-axis, ∝ 1/R, recovered on demand via
# `tension(f, s)`).

const _FN_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),     # pure silica cladding
    8.2e-6,
    125e-6,
)
const _FN_T_REF = 297.15
const _FN_LAMBDA = 1550e-9
const _FN_R_CLADDING = r_cladding(_FN_XS)
# Area-weighted Young's modulus E_clad + (r_core/r_clad)²·(E_core − E_clad): the bonded
# core and cladding share one axial strain, and their stresses sum to F.
const _FN_E_SECTION = youngs_modulus(_FN_XS.cladding_material, _FN_T_REF) +
    (r_core(_FN_XS) / _FN_R_CLADDING)^2 *
    (youngs_modulus(_FN_XS.core_material, _FN_T_REF) -
     youngs_modulus(_FN_XS.cladding_material, _FN_T_REF))

# Axial strain ε = F / (π·r_cladding²·Ē), computed independently of the source.
_fn_strain(F) = F / (π * _FN_R_CLADDING^2 * _FN_E_SECTION)

function _fn_spec(f::Function; spin_rate = nothing)
    sb = PathBuilder()
    spin_rate === nothing || spin!(sb; rate = spin_rate)
    f(sb)
    return sb
end

_fn_fiber(f; spin_rate = nothing) =
    Fiber(_fn_spec(f; spin_rate = spin_rate);
          cross_section = _FN_XS, T_ref_K = _FN_T_REF)

# Arc length (nominal) of placed segment `i` of a fiber's path.
_fn_seg_len(f, i) = Float64(arc_length(f.path.seg[i].segment))

# Midpoint arc length (nominal) of placed segment `i`.
_fn_seg_mid(f, i) = f.path.u0[i] + 0.5 * _fn_seg_len(f, i)

# -----------------------------------------------------------------------
# Birefringence generator (T-PHYSICS)
# -----------------------------------------------------------------------

@testset "Fiber :tension — straight segment ⇒ zero generator (∝ 1/R)" begin
    # T-PHYSICS: axial-tension birefringence scales as 1/R, so a tensioned but
    # unbent segment contributes nothing to K. The circular core and the absence of
    # twist leave no other term, so K and Kω are exactly zero.
    f = _fn_fiber() do sb
        straight!(sb; length = 1.0, meta = [MetaAdd(:tension, 0.5)])
    end
    s = _fn_seg_mid(f, 1)
    @test generator_K(f, _FN_LAMBDA)(s)  == zeros(ComplexF64, 2, 2)
    @test generator_Kω(f, _FN_LAMBDA)(s) == zeros(ComplexF64, 2, 2)
end

@testset "Fiber :tension — a bent segment's K is the bend plus the tension term" begin
    # T-PHYSICS: on a planar bend with axis_angle = 0 the bend eigen-axis is e1
    # (c2φ = 1, s2φ = 0). With a circular core and no twist, K is the sum of the
    # bend and the axial-tension birefringence on that axis, each from an
    # independent cross-section call. The tension term is a live contributor: it
    # moves K by far more than the comparison tolerance.
    F = 2.0
    f = _fn_fiber() do sb
        straight!(sb; length = 0.5)
        bend!(sb; radius = 0.05, angle = π / 2, axis_angle = 0.0,
              meta = [MetaAdd(:tension, F)])
    end
    s = _fn_seg_mid(f, 2)
    κ = curvature(f.path, s)
    Δβb = birefringence_bending(_FN_XS, _FN_LAMBDA, _FN_T_REF; bend_curvature_per_m = κ)
    Δβt = birefringence_tension_axial(_FN_XS, _FN_LAMBDA, _FN_T_REF;
                                      bend_curvature_per_m = κ, axial_tension_N = F)
    @test abs(Δβt) > 1e-6 * abs(Δβb)   # guard, arbitrary: far above the rtol below
    K = generator_K(f, _FN_LAMBDA)(s)
    @test K ≈ linear_birefringence_generator(Δβb + Δβt, 1.0, 0.0) rtol = TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# Tension-induced length change (T-PHYSICS)
# -----------------------------------------------------------------------

@testset "Fiber :tension — elongates a segment by (1 + ε)" begin
    # T-PHYSICS: a bend under tension F has placed arc length scaled by
    # (1 + F/(π·r_cladding²·E)) vs the untensioned build; ε from the analytic formula.
    F = 3.0
    spec = sb -> begin
        straight!(sb; length = 0.5)
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:tension, F)])
    end
    spec0 = sb -> begin
        straight!(sb; length = 0.5)
        bend!(sb; radius = 0.05, angle = π / 2)
    end
    f  = _fn_fiber(spec)
    f0 = _fn_fiber(spec0)
    @test _fn_seg_len(f, 2) ≈
          (1 + _fn_strain(F)) * _fn_seg_len(f0, 2) rtol = TEST_GUARD_ROUNDING
    # Lead-in (no :tension) is unchanged.
    @test _fn_seg_len(f, 1) ≈ _fn_seg_len(f0, 1) rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber :tension — one axial strain elongates and shifts the index" begin
    # T-PHYSICS: the bonded core and cladding share one axial strain ε, and their axial
    # stresses sum to the applied force: ε·(E_core·π·r_core² + E_clad·π·(r_clad² −
    # r_core²)) = F. Catches the cladding's modulus alone (6e-5 off on this fiber).
    # TEST_ARB_1em12: dominated by the rounding of ε = L/L₀ − 1, measured 3.3e-14.
    F = 3.0
    a, b = r_core(_FN_XS), r_cladding(_FN_XS)
    E₀ = youngs_modulus(_FN_XS.core_material, _FN_T_REF)
    E₁ = youngs_modulus(_FN_XS.cladding_material, _FN_T_REF)
    f = _fn_fiber(sb -> straight!(sb; length = 1.0, meta = [MetaAdd(:tension, F)]))
    f0 = _fn_fiber(sb -> straight!(sb; length = 1.0))
    ε = _fn_seg_len(f, 1) / _fn_seg_len(f0, 1) - 1
    @test ε * (E₀ * π * a^2 + E₁ * π * (b^2 - a^2)) ≈ F rtol = TEST_ARB_1em12
    # T-GUARDRAIL: the strain-optic shift takes that same strain,
    # δn = −(n³/2)·[p₁₂ − ν(p₁₁ + p₁₂)]·ε. Catches the core's modulus alone (1.4 %).
    n = n_core(_FN_XS, _FN_LAMBDA, _FN_T_REF)
    p11, p12 = photoelastic_constants(_FN_XS.core_material, _FN_T_REF)
    ν = poisson_ratio(_FN_XS.core_material, _FN_T_REF)
    @test n_shift_tension_axial(_FN_XS, _FN_LAMBDA, _FN_T_REF; axial_tension_N = F) ≈
          -0.5 * n^3 * (p12 - ν * (p11 + p12)) * ε rtol = TEST_ARB_1em12
end

@testset "Fiber :tension — divides twist rate by (1 + ε); conserves turns" begin
    # T-PHYSICS: tension elongation scales arc length by (1 + ε), so mechanical
    # twist (an inverse-length rate) divides by (1 + ε) and total turns ∫τ_m ds are
    # conserved — the same inverse-length scaling as :T_K.
    F   = 3.0
    τm0 = 5.0
    f  = _fn_fiber(sb -> straight!(sb; length = 1.0, twist = τm0,
                                   meta = [MetaAdd(:tension, F)]))
    f0 = _fn_fiber(sb -> straight!(sb; length = 1.0, twist = τm0))
    L  = Float64(arc_length(f.path))
    L0 = Float64(arc_length(f0.path))

    @test twist_rate(f.path, 0.5 * L) ≈ τm0 / (1 + _fn_strain(F)) rtol = TEST_GUARD_ROUNDING
    # Total twist conserved: Φ unchanged from the untensioned build.
    @test twist_phase(f.path, L) ≈ twist_phase(f0.path, L0) rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber :tension — composes multiplicatively with :T_K" begin
    # T-PHYSICS: a segment carrying both scales by (1 + α_lin·ΔT)·(1 + ε).
    F  = 2.0
    ΔT = 10.0
    α  = cte(_FN_XS.cladding_material, _FN_T_REF)
    spec  = sb -> straight!(sb; length = 1.0, meta = [MetaAdd(:T_K, ΔT), MetaAdd(:tension, F)])
    spec0 = sb -> straight!(sb; length = 1.0)
    f  = _fn_fiber(spec)
    f0 = _fn_fiber(spec0)
    expected = (1 + α * ΔT) * (1 + _fn_strain(F))
    @test _fn_seg_len(f, 1) ≈ expected * _fn_seg_len(f0, 1) rtol = TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# tension(f, s) query (T-GUARDRAIL)
# -----------------------------------------------------------------------

@testset "Fiber :tension — tension(f, s) is 0 everywhere without :tension" begin
    # T-GUARDRAIL
    f = _fn_fiber() do sb
        straight!(sb; length = 1.0)
        bend!(sb; radius = 0.05, angle = π / 2)
    end
    @test tension(f, _fn_seg_mid(f, 1)) == 0.0
    @test tension(f, _fn_seg_mid(f, 2)) == 0.0
end

@testset "Fiber :tension — tension(f, s) recovers the authored value per segment" begin
    # T-GUARDRAIL: derived on demand from segment meta; 0 on the untensioned lead-in.
    F = 0.75
    f = _fn_fiber() do sb
        straight!(sb; length = 1.0)
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:tension, F)])
    end
    @test tension(f, _fn_seg_mid(f, 1)) == 0.0
    @test tension(f, _fn_seg_mid(f, 2)) ≈ F
end

@testset "Fiber :tension — negative tension rejected through the generator" begin
    # T-GUARDRAIL: the cross-section nonnegative `axial_tension_N` guard fires when
    # the generator is evaluated on a bent, negatively-tensioned segment.
    f = _fn_fiber() do sb
        straight!(sb; length = 0.5)
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:tension, -1.0)])
    end
    s = _fn_seg_mid(f, 2)
    @test_throws ArgumentError generator_K(f, _FN_LAMBDA)(s)
end

# Force at the ITU-T G.652 proof stress, 0.69 GPa over the cladding (≈ 8.5 N here).
_fn_proof_force(r₁) = 0.69e9 * π * r₁^2

_fn_tension_err(F; xs = _FN_XS) = try
    Fiber(_fn_spec(sb -> bend!(sb; radius = 0.05, angle = π / 2,
                               meta = [MetaAdd(:tension, F)]));
          cross_section = xs, T_ref_K = _FN_T_REF)
    nothing
catch e
    e
end

@testset "Fiber :tension — rejected above the proof stress" begin
    # T-GUARDRAIL: catches a :tension that would strain the glass past where the
    # fiber is proof-tested and the linear strain model is trusted.
    F_max = _fn_proof_force(_FN_R_CLADDING)
    @test _fn_tension_err(0.99 * F_max) === nothing
    err = _fn_tension_err(1.01 * F_max)
    @test err isa BuildSiteError
    @test err.index == 1
    @test err.stage === :strain
    @test err.cause isa ArgumentError
    @test occursin("proof stress", err.cause.msg)
end

@testset "Fiber :tension — proof limit is a stress, scaling with cladding area" begin
    # T-GUARDRAIL: catches a limit on force rather than stress; a cladding of twice the
    # radius carries four times the force.
    xs2 = StepIndexCrossSection(_FN_XS.core_material, _FN_XS.cladding_material,
                                8.2e-6, 250e-6)
    F_max = _fn_proof_force(_FN_R_CLADDING)
    @test _fn_tension_err(1.01 * F_max; xs = xs2) === nothing
    @test _fn_tension_err(3.99 * F_max; xs = xs2) === nothing
    @test _fn_tension_err(4.01 * F_max; xs = xs2) isa BuildSiteError
end

# -----------------------------------------------------------------------
# Terminal-connector meta (T-GUARDRAIL)
# -----------------------------------------------------------------------

@testset "Fiber :tension — a terminal jumpto! accepts :tension; elongates connector" begin
    # T-GUARDRAIL: a :tension on a jumpto! connector scales its arc length by
    # (1 + ε), still landing at its fixed target.
    F = 5.0
    P = (0.1, 0.0, 0.5)
    R, φ0 = 0.02, π / 6
    sb = PathBuilder()
    straight!(sb; length = 0.5)
    jumpto!(sb; point = P, incoming_tangent = (1.0, 0.0, 0.0),
            meta = [MetaAdd(:tension, F)], min_bend_radius = R)
    # L0 is the unstrained connector with its expansion joint at the nominal angle
    # φ0 = π/6, the default `joint_angle`: the build without the joint plus the joint's
    # added length 4R(φ0 − sin φ0), with R the connector's min_bend_radius.
    L0 = Float64(arc_length(build(sb).seg[end].segment)) + 4R * (φ0 - sin(φ0))

    f = Fiber(sb; cross_section = _FN_XS, T_ref_K = _FN_T_REF)
    @test isapprox(
        Float64(arc_length(f.path.seg[end].segment)),
        (1 + _fn_strain(F)) * L0; rtol = TEST_ARB_1em6)
    s_end = Float64(arc_length(f.path))
    @test isapprox(collect(position(f.path, s_end)), collect(P); atol = TEST_ARB_1em12)
end

@testset "Fiber :tension — unsupported terminal-connector meta still errors" begin
    # T-GUARDRAIL: the extended allow-list permits :T_K and :tension only; a
    # field-level MetaAdd or any MetaMul on the connector is still rejected.
    mk(meta) = begin
        sb = PathBuilder()
        straight!(sb; length = 0.5)
        jumpto!(sb; point = (0.1, 0.0, 0.5),
                incoming_tangent = (1.0, 0.0, 0.0), meta = meta, min_bend_radius = 0.02)
        sb
    end
    @test Fiber(mk([MetaAdd(:tension, 1.0)]);
                cross_section = _FN_XS, T_ref_K = _FN_T_REF) isa Fiber
    @test_throws ArgumentError Fiber(mk([MetaAdd(:length, 0.01)]);
                                     cross_section = _FN_XS, T_ref_K = _FN_T_REF)
    @test_throws ArgumentError Fiber(mk([MetaMul(:tension, 1.1)]);
                                     cross_section = _FN_XS, T_ref_K = _FN_T_REF)
end

# -----------------------------------------------------------------------
# Interior jumpto! connector tension
# -----------------------------------------------------------------------

# straight 0.3 → jumpto! carrying `meta` → straight 0.2.
function _fn_jumpto_interior(meta)
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    jumpto!(sb; point = (0.3, 0.1, 0.6), incoming_tangent = (1.0, 0.0, 0.0), meta = meta,
            min_bend_radius = 0.1)
    straight!(sb; length = 0.2)
    return sb
end

@testset "Fiber :tension — interior jumpto! re-solves to (1 + ε)·L0, endpoint fixed" begin
    # T-PHYSICS: a connector's own :tension elongates its glass by (1 + ε),
    # ε = F/(π·r_cladding²·E). Its endpoint is fixed, so it re-solves to the arc length
    # (1 + ε)·L0, and `tension(f, s)` reads F back off the connector. Catches an
    # interior connector that ignores its own tension or drops its meta. rtol 1e-6 is a
    # guard, arbitrary, well above the connector solve's closure budget of 1e-9·|Δ|;
    # ε ≈ 5.6e-3 here. The endpoint at atol 1e-12 is a guard, arbitrary, dominated by
    # rounding in the placement transforms.
    F  = 5.0
    sb = _fn_jumpto_interior([MetaAdd(:tension, F)])
    R, φ0 = 0.1, π / 6   # R is the min_bend_radius of _fn_jumpto_interior
    # L0 is the unstrained connector with its expansion joint at the nominal angle
    # φ0 = π/6, the default `joint_angle`: the build without the joint plus the joint's
    # added length 4R(φ0 − sin φ0), with R the connector's min_bend_radius.
    L0 = Float64(arc_length(build(sb).seg[2].segment)) + 4R * (φ0 - sin(φ0))
    f = Fiber(sb; cross_section = _FN_XS, T_ref_K = _FN_T_REF)
    conn = f.path.seg[2]
    L = Float64(arc_length(conn.segment))
    @test L ≈ (1 + _fn_strain(F)) * L0 rtol = TEST_ARB_1em6
    @test position(f.path, f.path.u0[2] + L) ≈ [0.3, 0.1, 0.6] atol = TEST_GUARD_ROUNDING
    @test tension(f, f.path.u0[2] + 0.5 * L) == F
end

@testset "Fiber :tension — interior jumpto! accepts :tension; other meta errors" begin
    # T-GUARDRAIL: the connector allow-list holds for interior connectors. Catches a
    # field-level MetaAdd or any MetaMul on a connector being ignored silently.
    mk(meta) = _fn_jumpto_interior(meta)
    @test Fiber(mk([MetaAdd(:tension, 1.0)]);
                cross_section = _FN_XS, T_ref_K = _FN_T_REF) isa Fiber
    @test_throws ArgumentError Fiber(mk([MetaAdd(:length, 0.01)]);
                                     cross_section = _FN_XS, T_ref_K = _FN_T_REF)
    @test_throws ArgumentError Fiber(mk([MetaMul(:tension, 1.1)]);
                                     cross_section = _FN_XS, T_ref_K = _FN_T_REF)
end

# -----------------------------------------------------------------------
# MCM: Particles flow through query, generator, and length scaling
# -----------------------------------------------------------------------

@testset "Fiber :tension — Particles rejected at binding; scalarize resolves it" begin
    # T-GUARDRAIL: geometry binding is scalar-only, so a Particles-valued tension
    # errors on the direct Fiber path; each scalar realization of the model
    # carries its own tension through query, length scaling, and generator.
    F_vals = [1.5, 2.0, 2.5]
    mk(x) = sb -> begin
        straight!(sb; length = 0.5)
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:tension, x)])
    end
    err = try
        _fn_fiber(mk(Particles(F_vals))); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("scalar-only", err.msg)

    sb = PathBuilder()
    mk(Particles(F_vals))(sb)
    model = FiberModel(sb; cross_section = _FN_XS, T_ref_K = _FN_T_REF)
    for (i, F) in enumerate(F_vals)
        fi = Fiber(scalarize(model, i))
        s = _fn_seg_mid(fi, 2)
        @test tension(fi, s) ≈ F rtol = TEST_GUARD_ROUNDING
        G = generator_K(fi, _FN_LAMBDA)(s)
        @test eltype(G) <: Complex{Float64}
        @test G != zeros(ComplexF64, 2, 2)
    end
end
