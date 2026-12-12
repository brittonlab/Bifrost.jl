using Bifrost
using Bifrost: TEST_ARB_1em6, TEST_GUARD_ROUNDING
using Bifrost: TEST_ARB_1em12
# Fiber assembly tests for `fiber-path.jl`: low-level binding of a built path,
# and the builder-accepting constructors that apply perturbation meta during the
# single build (thermal `:T_K` via the cladding CTE, field-level MCM, and the
# terminal-connector thermal expansion).

using Test
using LinearAlgebra


const _XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
    8.2e-6, 125e-6,
)
const _T_REF = 297.15
const _α_LIN = cte(_XS.cladding_material, _T_REF)

# ----------------------------
# Helpers
# ----------------------------

# A path of one straight segment of length L.
function _trivial_path(L::Float64; meta = AbstractMeta[])
    sb = PathBuilder()
    straight!(sb; length = L, meta = meta)
    return sb
end

# ----------------------------
# 3a. Fiber construction (low-level: bind an already-built path as-is)
# ----------------------------

@testset "Fiber — construction from Path" begin
    # T-GUARDRAIL: a built `Path` is bound as-is — the fiber holds the same object, so
    # its geometry is not re-placed.
    b = build(_trivial_path(2.0))
    f = Fiber(b; cross_section = _XS, T_ref_K = _T_REF)
    @test f.s_start == 0.0
    @test isapprox(f.s_end, arc_length(b); atol = TEST_GUARD_ROUNDING)
    @test f.path isa Path
    @test f.path === b
end

@testset "Fiber — generator closures are callable" begin
    # T-GUARDRAIL
    b = build(_trivial_path(0.5))
    f = Fiber(b; cross_section = _XS, T_ref_K = _T_REF)
    K = generator_K(f, 1550e-9)
    Kω = generator_Kω(f, 1550e-9)
    M  = K(0.25)
    Mω = Kω(0.25)
    @test size(M) == (2, 2)
    @test size(Mω) == (2, 2)
    @test eltype(M) == ComplexF64
end

# ----------------------------
# 3b. Fiber(builder) — thermal :T_K scaling on a straight segment
# ----------------------------

@testset "Fiber — :T_K scales StraightSegment length by (1 + α·ΔT)" begin
    # T-PHYSICS
    L = 0.5
    ΔT = 100.0
    sb = PathBuilder()
    straight!(sb; length = L, meta = [MetaAdd(:T_K, ΔT)])
    f_nominal = Fiber(build(sb); cross_section = _XS, T_ref_K = _T_REF)  # bind as-is
    f         = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)         # thermal applied
    expected = L * (1 + _α_LIN * ΔT)
    @test isapprox(f.path.seg[1].segment.length, expected; atol = TEST_GUARD_ROUNDING)
    # Binding the built path as-is leaves :T_K inert (length unchanged).
    @test f_nominal.path.seg[1].segment.length == L
end

# ----------------------------
# 3c. Fiber(builder) — bend radius MetaAdd (field-level perturbation)
# ----------------------------

@testset "Fiber — MetaAdd(:radius) on BendSegment shifts radius only" begin
    # T-PHYSICS
    R0   = 0.10
    Δr   = 0.02
    θ    = π / 3
    sb = PathBuilder()
    bend!(sb; radius = R0, angle = θ, axis_angle = 0.0,
          meta = [MetaAdd(:radius, Δr)])
    # A connector pinned 0.5 m beyond the natural exit of the *unperturbed* bend, along
    # its exit tangent; the perturbed bend exits elsewhere, so the connector bends to
    # that fixed target.
    jumpto!(sb; point = (R0 * (1 - cos(θ)) + 0.5 * sin(θ), 0.0, R0 * sin(θ) + 0.5 * cos(θ)),
            incoming_tangent = (sin(θ), 0.0, cos(θ)))
    f = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)
    seg = f.path.seg[1].segment
    @test isapprox(seg.radius, R0 + Δr; atol = TEST_GUARD_ROUNDING)
    @test seg.angle == θ            # untouched
    @test seg.axis_angle == 0.0      # untouched
end

# ----------------------------
# 3d. Fiber(builder) — terminal connector thermal expansion
# ----------------------------

@testset "Fiber — :T_K on a terminal jumpto! expands it by τ, endpoint fixed" begin
    # T-PHYSICS: a jumpto! connector carrying :T_K thermally expands — its arc
    # length scales by τ = 1 + α·ΔT — while still landing at its fixed target.
    L  = 0.5
    ΔT = 100.0
    P  = (0.1, 0.0, L)
    R, φ0 = 0.02, π / 6
    sb = PathBuilder()
    straight!(sb; length = L)
    jumpto!(sb; point = P, incoming_tangent = (1.0, 0.0, 0.0), meta = [MetaAdd(:T_K, ΔT)],
            min_bend_radius = R)
    # L0 is the unstrained connector with its expansion joint at the nominal angle
    # φ0 = π/6, the default `joint_angle`: the build without the joint plus the joint's
    # added length 4R(φ0 − sin φ0), with R the connector's min_bend_radius.
    L0 = Float64(arc_length(build(sb).seg[end].segment)) + 4R * (φ0 - sin(φ0))

    f = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)
    τ = 1 + _α_LIN * ΔT
    L_conn = Float64(arc_length(f.path.seg[end].segment))
    @test isapprox(L_conn, τ * L0; rtol = TEST_ARB_1em6)

    # Endpoint preserved at the fixed target.
    s_end = Float64(arc_length(f.path))
    @test isapprox(collect(position(f.path, s_end)), collect(P); atol = TEST_ARB_1em12)
end

@testset "Fiber — a jumpto! without :T_K leaves the connector unconstrained" begin
    # T-GUARDRAIL: thermal connector expansion is opt-in via :T_K on the connector.
    # Without it, an expanding interior grows the total and the connector solves
    # naturally to the fixed endpoint.
    L  = 0.5
    ΔT = 100.0
    sb = PathBuilder()
    straight!(sb; length = L, meta = [MetaAdd(:T_K, ΔT)])   # interior expands
    jumpto!(sb; point = (0.1, 0.0, L), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = 0.02)  # no own :T_K
    L_baseline = Float64(arc_length(build(sb)))
    f = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)
    L_modified = Float64(arc_length(f.path))
    @test L_modified > L_baseline + 1e-9
    @test isapprox(f.path.seg[1].segment.length, L * (1 + _α_LIN * ΔT);
                   atol = TEST_GUARD_ROUNDING)
end

# ----------------------------
# 3e. Fiber(builder) — :T_K acts per segment
# ----------------------------

@testset "Fiber — :T_K on one segment leaves the others unchanged" begin
    # T-GUARDRAIL: a path with :T_K only on its second segment leaves the first
    # segment's length unchanged.
    sb = PathBuilder()
    straight!(sb; length = 0.4)
    straight!(sb; length = 0.6, meta = [MetaAdd(:T_K, 50.0)])

    f_nominal = Fiber(build(sb); cross_section = _XS, T_ref_K = _T_REF)  # bind as-is
    f         = Fiber(sb; cross_section = _XS, T_ref_K = _T_REF)         # thermal applied
    @test f.path isa Path
    @test length(f.path.seg) == 2

    # Segment 1 unchanged.
    @test f_nominal.path.seg[1].segment.length == f.path.seg[1].segment.length

    # Segment 2's straight expanded.
    expected = 0.6 * (1 + _α_LIN * 50.0)
    @test isapprox(f.path.seg[2].segment.length, expected; atol = TEST_GUARD_ROUNDING)
end

