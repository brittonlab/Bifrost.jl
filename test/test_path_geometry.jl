using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em10, TEST_ARB_1em4, TEST_ARB_1em6, TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run
using Bifrost.PathIntegral: SolverParams
using MonteCarloMeasurements: Particles
using Bifrost.PathGeometry: _normal_local, _binormal_local,
                            _end_frame_local, _parallel_transport_local,
                            _curvature_vector_local
isdefined(@__MODULE__, :_paths_identical) || include("path_equality_fixture.jl")


# -----------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------

is_unit(v)       = abs(norm(v) - 1.0) < 1e-12
is_orthonormal(T, N, B) = is_unit(T) && is_unit(N) && is_unit(B) &&
                           abs(dot(T, N)) < 1e-12 &&
                           abs(dot(T, B)) < 1e-12 &&
                           abs(dot(N, B)) < 1e-12 &&
                           norm(cross(T, N) - B) < 1e-12   # right-handed

# -----------------------------------------------------------------------
# StraightSegment
# -----------------------------------------------------------------------

@testset "StraightSegment — arc length" begin
    # T-PHYSICS: arc length of a straight segment equals its length
    seg = StraightSegment(3.0)
    @test arc_length(seg) ≈ 3.0
end

@testset "StraightSegment — geometry" begin
    # T-PHYSICS: straight segment has zero curvature and zero torsion
    seg = StraightSegment(5.0)
    @test curvature(seg, 0.0)          == 0.0
    @test curvature(seg, 2.5)          == 0.0
    @test geometric_torsion(seg, 0.0)  == 0.0

    # tangent is always along local z
    @test tangent_local(seg, 0.0) ≈ [0.0, 0.0, 1.0]
    @test tangent_local(seg, 2.5) ≈ [0.0, 0.0, 1.0]

    # position advances along z
    @test position_local(seg, 0.0) ≈ [0.0, 0.0, 0.0]
    @test position_local(seg, 3.0) ≈ [0.0, 0.0, 3.0]

    # frame is orthonormal at any s
    T = tangent_local(seg, 1.0)
    N = _normal_local(seg, 1.0)
    B = _binormal_local(seg, 1.0)
    @test is_orthonormal(T, N, B)
end

@testset "StraightSegment — length == 0 is rejected at construction (T-GUARDRAIL)" begin
    # A straight's length must be positive; the zero-length point of a path is a
    # rotator.
    @test_throws SegmentDomainError StraightSegment(0.0)
    @test_throws SegmentDomainError StraightSegment(0.0, 1.5)

    pb = PathBuilder()
    straight!(pb; length = 0.3)
    @test_throws SegmentDomainError straight!(pb; length = 0.0)
    # The rejected append left the builder untouched; a path through the attempted
    # zero-length point builds with finite frames, not NaN.
    straight!(pb; length = 0.5)
    p = build(pb)
    @test all(isfinite, position(p, 0.4))

    # Length going to exactly zero under strain is the same construction path
    # (`_scale_length_fields` reconstructs via this constructor) and is rejected
    # identically rather than silently degenerating.
    xs = SMF28()
    T_ref_K = 297.15
    E₀ = youngs_modulus(xs.core_material, T_ref_K)
    E₁ = youngs_modulus(xs.cladding_material, T_ref_K)
    r₀, r₁ = r_core(xs), r_cladding(xs)
    denom = π * r₁^2 * (E₁ + (r₀ / r₁)^2 * (E₀ - E₁))
    strained = PathBuilder()
    # ε = F / denom = -1 exactly (same denom on both sides), so τ = 1 + ε = 0.
    straight!(strained; length = 0.2, meta = [MetaAdd(:tension, -denom)])
    @test_throws BuildSiteError Fiber(strained; cross_section = xs, T_ref_K = T_ref_K)
end

# -----------------------------------------------------------------------
# BendSegment
# -----------------------------------------------------------------------

@testset "BendSegment — arc length and curvature" begin
    # T-PHYSICS: arc_length = radius * |angle|, κ = 1 / radius
    seg = BendSegment(0.1, π / 2)
    @test arc_length(seg) ≈ 0.1 * π / 2
    @test curvature(seg, 0.0) ≈ 1.0 / 0.1
end

@testset "BendSegment — zero torsion (planar curve)" begin
    # T-PHYSICS: circular arc is planar, geometric torsion = 0
    seg = BendSegment(0.05, π)
    @test geometric_torsion(seg, 0.0) == 0.0
    @test geometric_torsion(seg, arc_length(seg) / 2) == 0.0
end

@testset "BendSegment — initial tangent along local z" begin
    # T-GUARDRAIL: all segments must start with tangent (0,0,1) in local coords
    seg = BendSegment(0.2, π / 3, π / 4)
    @test tangent_local(seg, 0.0) ≈ [0.0, 0.0, 1.0]
end

@testset "BendSegment — end position for quarter circle (axis_angle = 0)" begin
    # T-PHYSICS: quarter circle of radius R in x-z plane (axis_angle=0).
    # Start: (0,0,0), tangent z. End: (R, 0, R) tangent x.
    R = 0.1
    seg = BendSegment(R, π / 2, 0.0)
    pos_end = end_position_local(seg)
    @test pos_end ≈ [R, 0.0, R] atol = TEST_GUARD_ROUNDING

    (T_end, N_end, B_end) = _end_frame_local(seg)
    @test T_end ≈
          [1.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING   # tangent rotated 90° toward +x
    @test is_orthonormal(T_end, N_end, B_end)
end

@testset "BendSegment — end position for half circle" begin
    # T-PHYSICS: half circle of radius R in x-z plane.
    # Start: (0,0,0) tangent z. End: (2R, 0, 0) tangent -z.
    R = 0.05
    seg = BendSegment(R, π, 0.0)
    pos_end = end_position_local(seg)
    @test pos_end ≈ [2R, 0.0, 0.0] atol = TEST_GUARD_ROUNDING

    (T_end, _, _) = _end_frame_local(seg)
    @test T_end ≈ [0.0, 0.0, -1.0] atol = TEST_GUARD_ROUNDING   # reversed
end

@testset "BendSegment — axis_angle rotates bend plane" begin
    # T-PHYSICS: axis_angle = π/2 bends in the y-z plane instead of x-z.
    # Quarter circle end position should be (0, R, R).
    R = 0.1
    seg = BendSegment(R, π / 2, π / 2)
    pos_end = end_position_local(seg)
    @test pos_end ≈ [0.0, R, R] atol = TEST_GUARD_ROUNDING
end

@testset "BendSegment — frame orthonormality along arc" begin
    # T-GUARDRAIL: frame must remain orthonormal at all points
    seg = BendSegment(0.08, 2π / 3, π / 6)
    for s in range(0.0, arc_length(seg); length = 9)
        T = tangent_local(seg, s)
        N = _normal_local(seg, s)
        B = _binormal_local(seg, s)
        @test is_orthonormal(T, N, B)
    end
end

# -----------------------------------------------------------------------
# CatenarySegment
# -----------------------------------------------------------------------

@testset "CatenarySegment — initial tangent along local z" begin
    # T-PHYSICS: after the frame rotation the segment starts with T(0) = z-hat,
    # matching the invariant shared by all other segment types.
    # The vertex (max curvature at s=L/2) tangent is NOT z-hat.
    # t_z(L) = (1 - vh²)/(…) where vh = (L/2)/a; need a > L/2 (vh < 1) for
    # the exit tangent to still advance along z.  Use a=0.8, L=1.0 (vh=0.625).
    a = 0.8
    L = 1.0
    seg = CatenarySegment(a, L)
    @test tangent_local(seg, 0.0) ≈ [0.0, 0.0, 1.0] atol = TEST_GUARD_ROUNDING
    # Exit tangent still advances along z and has a transverse component.
    T_end = tangent_local(seg, L)
    @test T_end[3] > 0.0
    @test abs(T_end[1]) > 0.0 || abs(T_end[2]) > 0.0
end

@testset "CatenarySegment — curvature maximum at arc-length midpoint" begin
    # T-PHYSICS: kappa(L/2) = 1/a (maximum curvature at vertex, which is at midpoint)
    a = 0.3
    L = 1.0
    seg = CatenarySegment(a, L)
    @test curvature(seg, L / 2) ≈ 1.0 / a atol = TEST_GUARD_ROUNDING
    # Curvature at endpoints is strictly less than 1/a.
    @test curvature(seg, 0.0) < 1.0 / a
    @test curvature(seg, L)   < 1.0 / a
end

@testset "CatenarySegment — curvature formula" begin
    # T-PHYSICS: κ(s) = a / (a² + (s − L/2)²)
    a = 0.4
    L = 2.0
    seg = CatenarySegment(a, L)
    for s in [0.0, 0.3, 0.7, 1.2, 1.8]
        u = s - L / 2
        @test curvature(seg, s) ≈ a / (a^2 + u^2) atol = TEST_GUARD_ROUNDING
    end
end

@testset "CatenarySegment — zero geometric torsion (planar)" begin
    # T-PHYSICS: catenary is a planar curve, τ_geom = 0
    seg = CatenarySegment(0.2, 1.5)
    @test geometric_torsion(seg, 0.0) == 0.0
    @test geometric_torsion(seg, 0.5) == 0.0
end

@testset "CatenarySegment — frame orthonormality along arc" begin
    # T-GUARDRAIL
    seg = CatenarySegment(0.3, 1.0, π / 4)
    for s in range(0.0, arc_length(seg); length = 9)
        T = tangent_local(seg, s)
        N = _normal_local(seg, s)
        B = _binormal_local(seg, s)
        @test is_orthonormal(T, N, B)
    end
end

@testset "CatenarySegment — parallel transport of T(0) matches T(s)" begin
    # T-PHYSICS: for a planar curve, parallel transport carries T(0)=ẑ exactly
    # onto T(s). A sign error in the transport rotation would mirror the
    # n-component (full flip at s=L); guard against that.
    for (a, L, φ) in ((0.5, 1.0, 0.0), (0.3, 1.0, π/4), (0.2, 0.8, -π/3))
        seg = CatenarySegment(a, L, φ)
        ẑ = [0.0, 0.0, 1.0]
        for s in range(0.0, arc_length(seg); length = 7)
            @test isapprox(_parallel_transport_local(seg, ẑ, s),
                           tangent_local(seg, s); atol = TEST_GUARD_ROUNDING)
        end
    end
end

# -----------------------------------------------------------------------
# PathBuilder construction (T-GUARDRAIL)
# -----------------------------------------------------------------------

@testset "PathBuilder — a builder with no segments is rejected (T-GUARDRAIL)" begin
    # A path ends at its last segment, so it needs one; the error says so.
    sb = PathBuilder()
    err = try
        build(sb); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("no segment", err.msg)
end

@testset "Path — one placed segment per authored segment (T-GUARDRAIL)" begin
    # Catches a terminal element appended at build: the built path holds exactly its
    # authored segments and ends at the last one's exit, here a connector's target.
    # atol 1e-12 is a guard, arbitrary, dominated by rounding in the placement
    # transforms.
    sb = PathBuilder()
    straight!(sb; length = 0.1)
    jumpto!(sb; point = (0.1, 0.0, 0.3), min_bend_radius = 0.1)
    b = build(sb)
    @test length(b.seg) == 2
    @test end_point(b) ≈ [0.1, 0.0, 0.3] atol = TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# A path ends at its last segment
# -----------------------------------------------------------------------

@testset "Path — ends at its last segment's exit" begin
    # T-PHYSICS: the path ends exactly at the last segment's endpoint, with its
    # tangent, and total arc length equals the sum of the segment lengths.
    sb = PathBuilder()
    straight!(sb; length = 0.10)
    bend!(sb; radius = 0.05, angle = π / 2)   # quarter circle in x-z plane
    b = build(sb)

    L_interior = 0.10 + 0.05 * (π / 2)        # straight + arc length
    s_e = Float64(s_end(b))
    @test isapprox(s_e, L_interior; atol = TEST_GUARD_ROUNDING)

    # Quarter circle from tangent +z about axis_angle=0 ends heading +x at
    # (0.05, 0, 0.10 + 0.05).
    @test isapprox(collect(position(b, s_e)), [0.05, 0.0, 0.15]; atol = TEST_GUARD_ROUNDING)
    @test isapprox(collect(tangent(b, s_e)),  [1.0, 0.0, 0.0];  atol = TEST_GUARD_ROUNDING)
end

@testset "straight! lead-out — advances along the exit tangent" begin
    # T-PHYSICS: a straight of length L after the bend adds exactly L of straight
    # length along the bend's exit tangent and nothing else.
    L_extra = 0.07
    sb = PathBuilder()
    straight!(sb; length = 0.10)
    bend!(sb; radius = 0.05, angle = π / 2)
    straight!(sb; length = L_extra)
    b = build(sb)

    L_interior = 0.10 + 0.05 * (π / 2)
    s_e = Float64(s_end(b))
    @test isapprox(s_e, L_interior + L_extra; atol = TEST_GUARD_ROUNDING)

    # Exit was heading +x at (0.05, 0, 0.15); lead-out advances +x by L_extra.
    @test isapprox(collect(position(b, s_e)), [0.05 + L_extra, 0.0, 0.15];
                   atol = TEST_GUARD_ROUNDING)
    @test isapprox(collect(tangent(b, s_e)),  [1.0, 0.0, 0.0]; atol = TEST_GUARD_ROUNDING)
    # The lead-out is straight: zero curvature near the end.
    @test isapprox(curvature(b, s_e - 1e-4), 0.0; atol = TEST_GUARD_ROUNDING)
end

# -----------------------------------------------------------------------
# Path assembly and build
# -----------------------------------------------------------------------

@testset "Path — single straight segment" begin
    # T-PHYSICS: a single straight segment of length L produces a path from
    # (0,0,0) to (0,0,L) with constant tangent (0,0,1).
    sb = PathBuilder()
    straight!(sb; length = 2.0)
    b = build(sb)

    s_int = Float64(s_end(b))
    @test s_int ≈ 2.0
    @test position(b, 0.0)   ≈ [0.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test position(b, s_int) ≈ [0.0, 0.0, 2.0] atol = TEST_GUARD_ROUNDING
    @test tangent(b, 0.0)    ≈ [0.0, 0.0, 1.0] atol = TEST_GUARD_ROUNDING
    @test tangent(b, s_int)  ≈ [0.0, 0.0, 1.0] atol = TEST_GUARD_ROUNDING
end

@testset "Path — tangent continuity at segment joints" begin
    # T-GUARDRAIL: tangent must be continuous across every segment boundary.
    # Test with a straight → bend → straight sequence.
    sb = PathBuilder()
    straight!(sb; length = 0.5)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0)
    straight!(sb; length = 0.3)
    b = build(sb)

    for c in (firstindex(b.seg) + 1):lastindex(b.seg)
        s_joint = b.u0[c]
        T_before = tangent(b, s_joint - 1e-9)
        T_after  = tangent(b, s_joint + 1e-9)
        @test norm(T_before - T_after) < TEST_ARB_1em6
    end
end

@testset "Signed geometry at segment interfaces (T-GUARDRAIL)" begin
    @test_throws SegmentDomainError bend!(PathModel(); radius = 0.04, angle = -π / 2)
    @test_throws SegmentDomainError helix!(PathModel(); radius = 0.04, pitch = 0.1,
                                           turns = -1)
    @test_throws SegmentDomainError catenary!(PathModel(); a = 0.5, length = -0.1)
    @test_throws SegmentDomainError straight!(PathModel(); length = -0.1)

    pb = PathBuilder()
    straight!(pb; length = 0.1)
    straight!(pb; length = 0.2, meta = [MetaMul(:length, -1)])
    err = try build(pb) catch e; e end
    @test err isa BuildSiteError
    if err isa BuildSiteError
        @test err.index == 2
        @test err.cause isa SegmentDomainError && err.cause.value == -0.2
    end

    for sign in (-1, 1)
        model = PathModel()
        straight!(model; length = 0.1)
        bend!(model; radius = 0.04, angle = 1e-12)
        bend!(model; radius = 0.04, angle = π / 2, axis_angle = sign * 0.7)
        helix!(model; radius = 0.09, pitch = sign * 0.12, turns = 0.3)
        rotator!(model, Canonical.rotator((1.0, 0.2, 0.0, 0.0)))
        catenary!(model; a = 0.3, length = 0.11, axis_angle = sign * 0.4)
        jumpto!(model; point = (1.0, sign * 1.5, 0.3), min_bend_radius = 0.04)
        labframe!(model; point = (4.0, -0.2, 0.5))
        straight!(model; length = 0.2)
        path = solve(FiberModel(model; cross_section = SMF28(), T_ref_K = 297.15)).path

        # Evaluate both rows at the joint, including rows of zero length. A global
        # arc-length lookup would return only one of them. Allow frame roundoff.
        for (left, right) in zip(path.seg, Iterators.drop(path.seg, 1))
            L = arc_length(left.segment)
            endpoint = left.origin + left.placement_frame * position_local(left.segment, L)
            entry = right.origin +
                    right.placement_frame * position_local(right.segment, 0.0)
            @test endpoint ≈ entry atol = TEST_GUARD_ROUNDING
            @test left.placement_frame * tangent_local(left.segment, L) ≈
                  right.placement_frame * tangent_local(right.segment, 0.0) atol =
                      TEST_GUARD_ROUNDING
        end
    end
end

@testset "Path — straight + quarter bend geometry" begin
    # T-PHYSICS: straight segment of length L followed by quarter-circle of
    # radius R. End position should be (R, 0, L+R), end tangent should be (1,0,0).
    L = 1.0; R = 0.2
    sb = PathBuilder()
    straight!(sb; length = L)
    bend!(sb; radius = R, angle = π / 2, axis_angle = 0.0)
    b = build(sb)

    s_int = Float64(s_end(b))
    @test position(b, s_int) ≈ [R, 0.0, L + R] atol = TEST_GUARD_ROUNDING
    @test tangent(b, s_int)  ≈ [1.0, 0.0, 0.0]  atol = TEST_GUARD_ROUNDING
end

@testset "Path — full circle returns to start" begin
    # T-PHYSICS: a complete circle of radius R returns to the start position
    # with the same tangent direction.
    R = 0.15
    sb = PathBuilder()
    bend!(sb; radius = R, angle = 2π, axis_angle = 0.0)
    b = build(sb)

    s_int = Float64(s_end(b))
    @test position(b, 0.0)    ≈ position(b, s_int) atol = TEST_ARB_1em10
    @test tangent(b, 0.0)     ≈ tangent(b, s_int)   atol = TEST_GUARD_ROUNDING
    @test s_int               ≈ 2π * R              atol = TEST_GUARD_ROUNDING
end

@testset "Path — cartesian_distance vs arc_length" begin
    # T-PHYSICS: for a straight segment, cartesian_distance == arc_length.
    # For a curved path, cartesian_distance < arc_length.
    sb_s = PathBuilder()
    straight!(sb_s; length = 3.0)
    b_s = build(sb_s)
    s_int_s = Float64(s_end(b_s))
    @test cartesian_distance(b_s, 0.0, s_int_s) ≈ 3.0 atol = TEST_GUARD_ROUNDING

    sb_b = PathBuilder()
    bend!(sb_b; radius = 0.5, angle = π)          # half circle, ends at (1, 0, 0)
    b_b = build(sb_b)
    L_int = Float64(s_end(b_b))
    @test cartesian_distance(b_b, 0.0, L_int) < L_int   # chord < arc
end

@testset "Path — frame orthonormality along assembled path" begin
    # T-GUARDRAIL: frame must remain orthonormal everywhere in the assembled path
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    bend!(sb; radius = 0.08, angle = π / 3, axis_angle = π / 6)
    catenary!(sb; a = 0.2, length = 0.4)
    b = build(sb)

    ss = range(0.0, Float64(s_end(b)); length = 31)
    for s in ss
        T = tangent(b, s)
        N = bishop_e1(b, s)
        B = bishop_e2(b, s)
        @test is_orthonormal(T, N, B)
    end
end

@testset "Path — bounding box contains all sampled points" begin
    # T-GUARDRAIL
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    bend!(sb; radius = 0.2, angle = π / 2)
    b = build(sb)
    bb = bounding_box(b; n = 256)

    for s in range(0.0, Float64(s_end(b)); length = 64)
        p = position(b, s)
        @test all(p .>= bb.lo .- 1e-10)
        @test all(p .<= bb.hi .+ 1e-10)
    end
end

# -----------------------------------------------------------------------
# Material spin (spin!) and spin_rate
# -----------------------------------------------------------------------

@testset "Spin — constant rate (Float64) is exact" begin
    # T-PHYSICS: a constant spin rate is reported verbatim and its integral over an
    # interval is rate·length.
    sb = PathBuilder()
    spin!(sb; rate = 1.5)
    straight!(sb; length = 2.0)
    b = build(sb)
    @test b.spin_rate == [1.5]
    @test spin_rate(b, 0.0) == 1.5
    @test spin_rate(b, 0.7) == 1.5
    @test spin_rate(b, 2.0) == 1.5
    @test isapprox(total_spin(b; s_start = 0.0, s_end = 2.0), 1.5 * 2.0;
                   atol = TEST_GUARD_ROUNDING)
end

@testset "Spin — no spin (spin_rate=nothing) is zero everywhere" begin
    # T-GUARDRAIL: a path without spin! has no spin.
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    b = build(sb)
    @test b.spin_rate == [nothing]
    @test spin_rate(b, 0.5) == 0.0
    @test total_spin(b; s_start = 0.0, s_end = 1.0) == 0.0
end

@testset "Spin — a sinusoidal rate is a function of run-local s" begin
    # T-PHYSICS: a sinusoidal rate spans its whole run with s_local = 0 at the run start.
    sb = PathBuilder()
    spin!(sb; rate = (offset = 0.0, amplitude = 1.0, wavenumber = 1.0, phase = 0.0))
    straight!(sb; length = 2π)
    b = build(sb)
    @test spin_rate(b, 0.7) == sin(0.7)
    # ∫₀^{2π} sin(s) ds = 0
    @test isapprox(total_spin(b;
                   s_start = 0.0, s_end = 2π), 0.0; atol = TEST_GUARD_ROUNDING)
end

@testset "Spin — an oscillatory sinusoid integrates in closed form" begin
    sb = PathBuilder()
    spin!(sb; rate = (offset = 0.0, amplitude = 1.0, wavenumber = 50.0, phase = 0.0))
    straight!(sb; length = 2π)
    b = build(sb)
    # ∫₀^{2π} sin(50 s) ds = (1 - cos(100π)) / 50 = 0
    @test isapprox(total_spin(b;
                   s_start = 0.0, s_end = 2π), 0.0; atol = TEST_GUARD_ROUNDING)
end

@testset "Spin — total_spin partial interval" begin
    sb = PathBuilder()
    spin!(sb; rate = 0.5)
    straight!(sb; length = 4.0)
    b = build(sb)
    @test total_spin(b; s_start = 1.0, s_end = 3.0) == 0.5 * 2.0
end

@testset "Spin — bishop_frame() returns spin_rate" begin
    sb = PathBuilder()
    spin!(sb; rate = 2.5)
    straight!(sb; length = 1.0)
    b = build(sb)
    @test bishop_frame(b, 0.4).spin_rate == 2.5
end

@testset "Spin — material spin does not rotate the transported frame" begin
    # T-PHYSICS: spin is a material property; the transported (Bishop) frame is
    # purely geometric, so on a spun straight segment `bishop_e1` is constant while
    # `total_spin` still accumulates ∫τ_spin ds = 0.5 · 2.0 = 1.0.
    sb = PathBuilder()
    spin!(sb; rate = 0.5)
    straight!(sb; length = 2.0)
    b = build(sb)
    @test bishop_e1(b, 1.9) ≈ bishop_e1(b, 0.1) atol = TEST_GUARD_ROUNDING
    @test isapprox(total_spin(b;
                   s_start = 0.0, s_end = 2.0), 1.0; atol = TEST_GUARD_ROUNDING)
end

@testset "Spin — a run covers every segment after spin!, a straight lead-out included" begin
    # T-PHYSICS: one spin rate applies to every segment of its run, the lead-out
    # included.
    τ = 2.0
    L_int = 1.0
    L_extra = 0.5
    sb = PathBuilder()
    spin!(sb; rate = τ)
    straight!(sb; length = L_int)
    straight!(sb; length = L_extra)
    b = build(sb)
    @test spin_rate(b, 0.5 * L_int) == τ                 # interior
    @test spin_rate(b, L_int + 0.5 * L_extra) == τ       # lead-out
    @test isapprox(total_spin(b; s_start = 0.0, s_end = L_int + L_extra),
                   τ * (L_int + L_extra); atol = TEST_GUARD_ROUNDING)
end

@testset "Spin — spin covers a jumpto! connector" begin
    # T-GUARDRAIL: the run's spin rate is reported throughout a jumpto!
    # connector region, not just the other segments.
    τ = 1.25
    sb = PathBuilder()
    spin!(sb; rate = τ)
    straight!(sb; length = 1.0)
    # Bend the connector toward an off-axis target so it has real length.
    jumpto!(sb; point = (0.3, 0.0, 1.4), incoming_tangent = (1.0, 0.0, 0.0))
    b = build(sb)
    s_conn = b.u0[end]
    L = arc_length(b)
    @test L > s_conn                                         # connector has length
    @test spin_rate(b, 0.5) == τ                         # interior
    @test spin_rate(b, 0.5 * (s_conn + L)) == τ          # within the connector
end

# -----------------------------------------------------------------------
# Spin phase continuity across runs (spin_phi0)
# -----------------------------------------------------------------------

@testset "Spin — the first run's phase is 0 (even with no spin)" begin
    # T-GUARDRAIL: build seeds spin_phi0 = 0 on the first run regardless of its rate.
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    @test build(sb).spin_phi0 == [0.0]
end

@testset "Spin — phase is continuous across a concrete-rate boundary" begin
    # T-PHYSICS: a second spin! with its own rate does NOT reset the phase; the phase at
    # its run start is the continued value φ = τ₁·L₁.
    L1 = 2.0; τ1 = 0.5; τ2 = 1.3
    sb = PathBuilder()
    spin!(sb; rate = τ1)
    straight!(sb; length = L1)
    spin!(sb; rate = τ2)
    straight!(sb; length = 1.0)

    p = build(sb)
    @test p.spin_phi0[1] == 0.0
    @test isapprox(p.spin_phi0[2], τ1 * p.L0[1]; atol = TEST_GUARD_ROUNDING)
    @test p.spin_rate[2] == τ2     # concrete rate, unchanged
end

@testset "Spin — phase carries unchanged through a no-spin run" begin
    # T-PHYSICS: a middle run with no spin contributes 0 to the phase, so the phase at
    # the third run equals the first run's accumulated phase.
    L1 = 2.0; τ1 = 0.7; L2 = 1.0
    sb = PathBuilder()
    spin!(sb; rate = τ1)
    straight!(sb; length = L1)
    spin!(sb; rate = nothing)
    straight!(sb; length = L2)
    spin!(sb; rate = 0.4)
    straight!(sb; length = 1.0)

    p = build(sb)
    @test isapprox(p.spin_phi0[2], τ1 * p.L0[1]; atol = TEST_GUARD_ROUNDING)
    @test isapprox(p.spin_phi0[3], τ1 * p.L0[1]; atol = TEST_GUARD_ROUNDING)
end

# -----------------------------------------------------------------------
# Path measures
# -----------------------------------------------------------------------

@testset "Path — total_turning_angle of a full circle" begin
    # T-PHYSICS: ∫κ ds over a full circle = 2π; the trailing straight adds none.
    sb = PathBuilder()
    bend!(sb; radius = 0.1, angle = 2π)
    straight!(sb; length = 1e-6)
    b = build(sb)
    @test total_turning_angle(b) ≈ 2π atol = 1e-3
end

@testset "Path — total_torsion of straight and bend segments is zero" begin
    # T-PHYSICS: straight and circular-arc segments have zero geometric torsion
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    bend!(sb; radius = 0.2, angle = π / 2)
    b = build(sb)
    @test abs(total_torsion(b)) < 1e-3
end

@testset "Path — writhe of a straight path is zero" begin
    # T-PHYSICS: a straight line has no self-linking, Wr = 0
    sb = PathBuilder()
    straight!(sb; length = 2.0)
    b = build(sb)
    @test abs(writhe(b; n = 64)) < TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# Sampling
# -----------------------------------------------------------------------

@testset "sample_uniform — returns n frames" begin
    # T-GUARDRAIL
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    bend!(sb; radius = 0.1, angle = π / 2)
    b = build(sb)

    frames = sample_uniform(b; n = 50)
    @test length(frames) == 50
    @test hasproperty(frames[1], :position)
    @test hasproperty(frames[1], :tangent)
    @test hasproperty(frames[1], :curvature)
end

# -----------------------------------------------------------------------
# jumpto! connector endpoints
# -----------------------------------------------------------------------

@testset "jumpto — endpoint matches point" begin
    # T-PHYSICS: the connector lands the path at the specified global point.
    dest = (1.0, 0.5, 2.0)
    sb = PathBuilder()
    jumpto!(sb; point = dest)
    b = build(sb)
    # end_point of the Path is at the connector's end = dest.
    @test end_point(b) ≈ collect(dest) atol = TEST_GUARD_ROUNDING
end

@testset "jumpto — initial tangent is ẑ" begin
    sb = PathBuilder()
    jumpto!(sb; point = (0.3, 0.1, 0.8))
    b = build(sb)
    @test tangent(b, 0.0) ≈ [0.0, 0.0, 1.0] atol = TEST_GUARD_ROUNDING
end

@testset "jumpto — after bend, point is in global frame" begin
    # T-PHYSICS: jumpto.point is always in global frame regardless of prior segments.
    R = 0.1
    dest = (R + 0.5, 0.0, R)
    sb = PathBuilder()
    bend!(sb; radius = R, angle = π / 2, axis_angle = 0.0)
    jumpto!(sb; point = dest)
    b = build(sb)
    @test end_point(b) ≈ collect(dest) atol = TEST_GUARD_ROUNDING
end

@testset "jumpto — incoming_tangent honoured (global frame)" begin
    # T-PHYSICS: incoming_tangent for jumpto is specified in global frame
    t_in_global = normalize([1.0, 0.0, 0.0])
    sb = PathBuilder()
    jumpto!(sb; point = (1.0, 0.0, 0.5), incoming_tangent = t_in_global)
    b = build(sb)
    @test tangent(b, Float64(arc_length(b))) ≈ t_in_global atol = TEST_GUARD_ROUNDING
end

@testset "jumpto — sample_path works on a path with a connector" begin
    # T-GUARDRAIL: sample_path must not error on paths containing connectors
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    # Absolute target of the former relative jump (Δ = (0.1, 0.0, 0.4)).
    jumpto!(sb; point = (0.1, 0.0, 0.7))
    straight!(sb; length = 0.2)
    b = build(sb)
    s_lo = 0.0
    s_hi = Float64(arc_length(b))
    ps = sample_path(b, s_lo, s_hi)
    @test ps.n >= 4
    @test ps.samples[1].s   ≈ s_lo atol = TEST_GUARD_ROUNDING
    @test ps.samples[end].s ≈ s_hi atol = TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# jumpto! as a segment
# -----------------------------------------------------------------------
#
# `jumpto!` appends a `JumpTo` that resolves at placement into an arc–straight–arc
# connector.
# Positions and tangents are compared at atol 1e-12: a guard, arbitrary, dominated by
# rounding in the placement transforms (measured ≤ 4e-16 on these fixtures).

# Arc length at the exit of row `c` of the built path `b`.
_jt_s_out(b, c) = b.u0[c] + b.L0[c]

@testset "jumpto! segment — lands on its global point after a bend (T-GUARDRAIL)" begin
    # Catches a target read in the local construction frame instead of the global one:
    # after the quarter bend the local frame is rotated, so a local reading misses P.
    P = (0.4, 0.2, 0.5)
    sb = PathBuilder()
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0)
    jumpto!(sb; point = P)
    b = build(sb)
    conn = b.seg[2]
    s_out = _jt_s_out(b, 2)
    @test position(b, s_out) ≈ collect(P) atol = TEST_GUARD_ROUNDING
    # Default incoming tangent: the connector ends on its own straight, which starts at
    # its last interior breakpoint, so it arrives along the line from that straight to P.
    s_straight = b.u0[2] + last(breakpoints_interior(conn.segment))
    s_mid = (s_straight + s_out) / 2
    @test curvature(b, s_mid) == 0.0
    @test tangent(b, s_out) ≈ normalize(collect(P) .- position(b, s_mid)) atol =
          TEST_GUARD_ROUNDING
end

@testset "jumpto! segment — honors a global incoming_tangent (T-GUARDRAIL)" begin
    # Catches an incoming tangent read in the local frame (the bend rotated it away
    # from the global one) or dropped in favor of the chord default.
    t_in = normalize([0.0, 1.0, 1.0])
    sb = PathBuilder()
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0)
    jumpto!(sb; point = (0.4, 0.2, 0.5), incoming_tangent = Tuple(t_in))
    b = build(sb)
    @test tangent(b, _jt_s_out(b, 2)) ≈ t_in atol = TEST_GUARD_ROUNDING
end

@testset "jumpto! segment — segments follow it; two in one path (T-GUARDRAIL)" begin
    # Catches a connector that only works as the last segment: the straight after the
    # first connector must leave P1 along its incoming tangent, and the second
    # connector must still land on its own global target from that new state.
    P1 = [0.4, 0.2, 0.5]
    P2 = [0.1, 0.5, 1.0]
    t1 = normalize([0.0, 1.0, 1.0])
    sb = PathBuilder()
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0)
    jumpto!(sb; point = Tuple(P1), incoming_tangent = Tuple(t1))
    straight!(sb; length = 0.2)
    jumpto!(sb; point = Tuple(P2))
    straight!(sb; length = 0.1)
    b = build(sb)
    ps = b.seg
    @test length(ps) == 5
    @test position(b, _jt_s_out(b, 2)) ≈ P1 atol = TEST_GUARD_ROUNDING
    @test position(b, _jt_s_out(b, 3)) ≈ P1 .+ 0.2 .* t1 atol = TEST_GUARD_ROUNDING
    @test position(b, _jt_s_out(b, 4)) ≈ P2 atol = TEST_GUARD_ROUNDING
    # The second connector arrives along its own straight (see the testset above).
    s_mid = (b.u0[4] + last(breakpoints_interior(ps[4].segment)) + _jt_s_out(b, 4)) / 2
    @test curvature(b, s_mid) == 0.0
    @test tangent(b, _jt_s_out(b, 4)) ≈
          normalize(P2 .- position(b, s_mid)) atol = TEST_GUARD_ROUNDING
end

@testset "jumpto! segment — min_bend_radius bounds its curvature (T-GUARDRAIL)" begin
    # Catches `min_bend_radius` not reaching the connector solve: the connector's arcs
    # have radius exactly R_min, while the default radius 0.25 m peaks at
    # κ·R_min = 0.8, so an ignored limit fails by 200× the slack. The slack 1e-3
    # (relative) is arbitrary, a guard well below that gap.
    R_min = 0.2
    mk(; kw...) = begin
        sb = PathBuilder()
        straight!(sb; length = 0.2)
        jumpto!(sb; point = (0.3, 0.0, 0.5), incoming_tangent = (1.0, 0.0, 0.0), kw...)
        build(sb).seg[2].segment
    end
    peak(c) = maximum(curvature(c, s) for s in range(0.0, Float64(arc_length(c));
                                                     length = 512))
    @test peak(mk(min_bend_radius = R_min)) * R_min >= 1 - 1e-3   # the limit is reached
    @test peak(mk(min_bend_radius = R_min)) * R_min <= 1 + 1e-3
end

@testset "jumpto! segment — a coincident target is an error (T-GUARDRAIL)" begin
    # Catches a degenerate zero-chord connector solve: a target on the current
    # position names no direction to leave along. The solve's ConnectorInfeasibleError
    # arrives as the cause of a BuildSiteError naming the connector.
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    jumpto!(sb; point = (0.0, 0.0, 0.3))
    err = try
        build(sb); nothing
    catch e
        e
    end
    @test err isa BuildSiteError
    @test err.index == 2 && err.stage === :placement
    @test err.cause isa ConnectorInfeasibleError
    @test err.cause.kind === :target_coincides_with_start
end

@testset "jumpto! segment — meta and twist carried onto the connector (T-GUARDRAIL)" begin
    # Catches meta or twist dropped at placement: consuming layers read both off the
    # resolved connector.
    meta = [Nickname("lead-out"), MetaAdd(:T_K, 5.0)]
    sb = PathBuilder()
    straight!(sb; length = 0.1)
    jumpto!(sb; point = (0.05, 0.0, 0.3), twist = 2.5, meta = meta)
    conn = build(sb).seg[2].segment
    @test conn.meta == meta
    @test segment_nickname(conn) == "lead-out"
    @test conn.twist == 2.5
end

@testset "jumpto! segment — unresolved interface fails closed (T-GUARDRAIL)" begin
    # Catches a connector silently scaled or queried before placement: its arc length
    # is an output of the solve, so it declares no length fields, refuses field-wise
    # scaling, and errors on geometry queries until `build` resolves it.
    seg = JumpTo((0.1, 0.0, 0.5); twist = 1.0)
    @test Bifrost.PathGeometry._length_fields(seg) == ()
    @test_throws ErrorException Bifrost.PathGeometry._scale_length_fields(
        seg, 1.01, AbstractMeta[])
    @test_throws ErrorException arc_length(seg)
    @test_throws ErrorException curvature(seg, 0.0)
    @test_throws ErrorException geometric_torsion(seg, 0.0)
    @test Bifrost.PathGeometry._apply_field_meta(seg) === seg
end

@testset "build — rows placed in two calls equal one build, exactly (T-GUARDRAIL)" begin
    # T-GUARDRAIL: the rows up to any row, then the rest from the state the first call
    # returned, equal one build bit for bit; the fiber layer places a lab connector after
    # the rows before it this way. Catches state the second call does not carry over:
    # position, the construction and transported frames, arc length, twist, and the
    # spin run with its phase and material coordinate. Every kind of row meets a split:
    # spin runs of both forms, a strain factor per row, a rotator, a jumpto! with a joint.
    pb = PathBuilder(; point = (0.1, -0.3, 0.2), outgoing_tangent = (0.6, 0.0, 0.8))
    straight!(pb; length = 0.4, twist = 0.9)
    spin!(pb; rate = (offset = 1.1, amplitude = 0.3, wavenumber = 4.0, phase = 0.2))
    bend!(pb; radius = 0.2, angle = 0.8, axis_angle = 0.3)
    rotator!(pb, Canonical.rotator((0.5, 0.5, 0.5, 0.5)))
    jumpto!(pb; point = (1.2, 0.5, 0.9), incoming_tangent = (0.0, 1.0, 0.0))
    spin!(pb; rate = 2.7)
    helix!(pb; radius = 0.05, pitch = 0.02, turns = 0.6, axis_angle = 0.4)
    catenary!(pb; a = 0.3, length = 0.25, axis_angle = -0.6, twist = -0.5)
    straight!(pb; length = 0.3)
    n = length(pb.segments)
    factors = [1.0 + c / 97 for c in 1:n]
    lengths = [seg isa JumpTo ? :nominal : nothing for seg in pb.segments]
    full = build(pb; material_factors = factors, connector_lengths = lengths)
    rows(placed, stop) = Bifrost.PathGeometry._build_rows(
        pb, placed, stop; material_factors = factors, connector_lengths = lengths)
    for k in 0:(n - 1)
        @test _paths_identical(first(rows(rows(nothing, k), n)), full)
    end
end

@testset "build — a resumed call rejects a negative straight (T-GUARDRAIL)" begin
    # T-GUARDRAIL: field meta that makes a straight's length negative fails the call that
    # places it, the resumed call as one build does, on the path's first row and later.
    pb = PathBuilder()
    straight!(pb; length = 0.1)
    straight!(pb; length = 0.2, meta = [MetaMul(:length, -1)])
    placed = Bifrost.PathGeometry._build_rows(pb, nothing, 1)
    err = try
        Bifrost.PathGeometry._build_rows(pb, placed, 2)
        nothing
    catch e
        e
    end
    @test err isa BuildSiteError
    if err isa BuildSiteError
        @test err.index == 2
        @test err.cause isa SegmentDomainError && err.cause.value == -0.2
    end
    back = PathBuilder()
    straight!(back; length = 0.1, meta = [MetaMul(:length, -1)])
    straight!(back; length = 0.2)
    for run in (() -> Bifrost.PathGeometry._build_rows(back, nothing, 1),
                () -> build(back))
        err = try
            run()
            nothing
        catch e
            e
        end
        @test err isa BuildSiteError && err.index == 1
        @test err.cause isa SegmentDomainError && err.cause.value == -0.1
    end
end

@testset "build — a resumed call refuses rows other than those placed (T-GUARDRAIL)" begin
    # T-GUARDRAIL: the state a call returns carries no rows of its own to place from, so
    # a call resuming it with another builder, strain factors, connector lengths or spin
    # rates would place the rest after rows they did not build, silently. Each differs
    # here in one row before the split, or in a spin rate.
    pb = PathBuilder()
    straight!(pb; length = 0.4)
    spin!(pb; rate = 1.1)
    bend!(pb; radius = 0.2, angle = 0.8)
    jumpto!(pb; point = (1.2, 0.5, 0.9))
    straight!(pb; length = 0.3)
    n = length(pb.segments)
    factors = fill(1.1, n)
    lengths = [seg isa JumpTo ? :nominal : nothing for seg in pb.segments]
    rows(pb, placed, stop; material_factors = factors, connector_lengths = lengths) =
        Bifrost.PathGeometry._build_rows(pb, placed, stop; material_factors,
                                         connector_lengths)
    placed = rows(pb, nothing, n - 1)
    @test _paths_identical(first(rows(pb, placed, n)), build(pb; material_factors = factors,
                                                             connector_lengths = lengths))
    other = PathBuilder()
    straight!(other; length = 0.4)
    spin!(other; rate = 1.1)
    bend!(other; radius = 0.25, angle = 0.8)
    jumpto!(other; point = (1.2, 0.5, 0.9))
    straight!(other; length = 0.3)
    respun = PathBuilder(pb.start_point, pb.start_outgoing_tangent, pb.segments,
                         pb.spin_run, [pb.spin_rates[1:(end - 1)]; 1.2])
    @test_throws ArgumentError rows(other, placed, n)
    @test_throws ArgumentError rows(respun, placed, n)
    @test_throws ArgumentError rows(pb, placed, n;
                                    material_factors = [1.2; fill(1.1, n - 1)])
    @test_throws ArgumentError rows(pb, placed, n; material_factors = nothing)
    @test_throws ArgumentError rows(pb, placed, n; connector_lengths = nothing)
end

@testset "sample_path — straight segments get length-proportional interior points" begin
    # T-GUARDRAIL: a straight segment's turning angle and spin are both zero,
    # so without a length-based budget it falls to the shared 2-point
    # (endpoints-only) floor no matter how long it is relative to the rest of
    # the path, while bends and catenaries get dense sampling for free. Any
    # consumer sampling per point along the centerline then has nothing between
    # a long straight's two ends.
    sb = PathBuilder()
    straight!(sb; length = 0.10)
    bend!(sb; radius = 0.05, angle = π / 2)
    straight!(sb; length = 0.12)
    catenary!(sb; a = 0.03, length = 0.10, axis_angle = 0.0)
    bend!(sb; radius = 0.06, angle = π / 3)
    straight!(sb; length = 0.08)
    b = build(sb)

    ps = sample_path(b, 0.0, Float64(arc_length(b)))

    # The second straight segment runs from s = 0.10 + bend1_len over 0.12 m,
    # roughly a fifth of the total path length, so it should land with several
    # interior points rather than only its two endpoints.
    bend1_len = 0.05 * (π / 2)
    seg_lo = 0.10 + bend1_len
    seg_hi = seg_lo + 0.12
    n_in_segment = count(sm -> seg_lo - 1e-9 <= sm.s <= seg_hi + 1e-9, ps.samples)
    @test 5 <= n_in_segment <= 12
end

@testset "sample_path — short straight segment still gets >= 5 points" begin
    # T-GUARDRAIL: a straight lead-in that is a tiny fraction of a much longer
    # path (e.g. a short lead-in ahead of a long helix) has ~zero turning
    # angle and ~zero spin, so the length budget alone would round down to the
    # shared 2-point floor. StraightSegment raises that floor to 5 regardless
    # of its length fraction.
    sb = PathBuilder()
    straight!(sb; length = 0.02)
    helix!(sb; radius = 0.0185, pitch = 0.0009, turns = 3.0, axis_angle = 0.0)
    straight!(sb; length = 0.02)
    b = build(sb)

    ps = sample_path(b, 0.0, Float64(arc_length(b)))

    lead_in_n = count(sm -> 0.0 - 1e-9 <= sm.s <= 0.02 + 1e-9, ps.samples)
    @test lead_in_n >= 5

    lead_out_lo = Float64(arc_length(b)) - 0.02
    lead_out_n  = count(sm -> lead_out_lo - 1e-9 <= sm.s, ps.samples)
    @test lead_out_n >= 5
end

@testset "sample_path — fast-twisting straight segment gets a twist-angle budget" begin
    # T-GUARDRAIL: a short straight segment can carry many radians of
    # mechanical twist (e.g. a lead-in twisted to align a downstream helix's
    # axis) with zero curvature and zero material spin, so neither the
    # geometric nor the spin budget would give it more than the shared floor.
    # Consumers that snap to the nearest sample (e.g. `inspect`'s cursor
    # slider) need enough points to resolve how fast the birefringence axis
    # (spin_phase + twist_phase) is actually rotating, or an exact angle at
    # sparse samples still reads as an erratic jump between them.
    twist_rad_per_m = 1100.0
    lead_in_len = 0.02
    sb = PathBuilder()
    straight!(sb; length = lead_in_len, twist = twist_rad_per_m)
    helix!(sb; radius = 0.0185, pitch = 0.0009, turns = 3.0, axis_angle = 0.0)
    straight!(sb; length = 0.02)
    b = build(sb)

    ps = sample_path(b, 0.0, Float64(arc_length(b)))
    lead_in_n = count(sm -> 0.0 - 1e-9 <= sm.s <= lead_in_len + 1e-9, ps.samples)

    total_twist_angle = twist_rad_per_m * lead_in_len
    expected_min = ceil(Int, total_twist_angle / (2π) * 32)
    @test lead_in_n >= expected_min
end

# -----------------------------------------------------------------------
# Per-segment meta bag
# -----------------------------------------------------------------------

@testset "per-segment meta — builders forward meta to every segment type" begin
    nick = [Nickname("alpha")]
    mcm  = [MetaAdd(:T_K, (:Normal, 0.0, 1.0))]

    sb = PathBuilder()
    straight!(sb; length = 0.1, meta = nick)
    bend!(sb; radius = 0.05, angle = π / 2, meta = mcm)
    helix!(sb; radius = 0.02, pitch = 0.01, turns = 1.0,
           meta = [Nickname("helix"), MetaAdd(:T_K, :stub)])
    catenary!(sb; a = 0.04, length = 0.05, meta = [Nickname("cat")])
    # Absolute target of the former relative jump (Δ = (0.0, 0.0, 0.05)).
    jumpto!(sb; point = (0.11273864690098023, 0.06996586245783971, 0.14003151327849672),
            meta = [Nickname("jb")])
    jumpto!(sb; point = (0.0, 0.1, 0.4))

    segs = sb.segments
    @test segs[1].meta == nick
    @test segs[2].meta == mcm
    @test length(segs[3].meta) == 2
    @test segs[4].meta[1] isa Nickname
    @test segs[5].meta[1] isa Nickname

    @test segment_meta(segs[1]) === segs[1].meta
    @test segment_nickname(segs[1]) == "alpha"
    @test isnothing(segment_nickname(segs[2]))  # mcm only
end

@testset "per-segment meta — build() copies jumpto! meta onto the connector" begin
    sb = PathBuilder()
    straight!(sb; length = 0.1)
    # Absolute target of the former relative jump (Δ = (0.05, 0.0, 0.2)).
    jumpto!(sb; point = (0.05, 0.0, 0.30000000000000004),
            meta = [Nickname("connector-1"),
                    MetaAdd(:T_K, :stub)])
    b = build(sb)

    hc = b.seg[2].segment
    @test length(hc.meta) == 2
    @test segment_nickname(hc) == "connector-1"
    @test any(m -> m isa MetaAdd, hc.meta)
end

# A Python list reaches Julia as a `Vector{Any}`-like vector, so the builders accept any
# vector whose entries are metas, and name the builder and entry for one that is not.
@testset "per-segment meta — builders accept any vector of metas (T-GUARDRAIL)" begin
    loose = Any[Nickname("loose")]
    sb = PathBuilder()
    straight!(sb; length = 0.1, meta = loose)
    bend!(sb; radius = 0.05, angle = 1.0, meta = loose)
    helix!(sb; radius = 0.02, pitch = 0.01, turns = 1.0, meta = loose)
    catenary!(sb; a = 0.04, length = 0.05, meta = loose)
    rotator!(sb, Canonical.rotator((1.0, 0.0, 0.0, 0.0)); meta = loose)
    jumpto!(sb; point = (0.0, 0.1, 0.4), meta = loose)
    @test all(seg -> seg.meta isa Bifrost._ReadOnlyVector{AbstractMeta} &&
                     segment_nickname(seg) == "loose", sb.segments)
    path = PathModel()
    straight!(path; length = 0.1, meta = loose)
    @test segment_nickname(path._builder.segments[1]) == "loose"

    err = try
        bend!(PathBuilder(); radius = 0.05, angle = 1.0, meta = Any[Nickname("a"), 3.0])
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("bend!: meta[2] is a Float64", err.msg)
end

@testset "path-level meta — a path takes no meta of its own (T-GUARDRAIL)" begin
    # T-GUARDRAIL: meta is applied per segment, and no layer reads meta given to a path
    # as a whole, so the builders reject it instead of storing it unread. The error names
    # the builder and every entry and points to the segments. Catches path-level meta
    # that is accepted and dropped: a `:T_K` that leaves the fiber unstrained, a
    # `Particles` payload that makes a model an ensemble whose lanes all agree, a
    # `Nickname` never shown. No path or fiber type has a `meta` field, and the fiber
    # layer takes no `meta` keyword, so nothing carries such meta past the builders.
    cases = (
        AbstractMeta[Nickname("spool A")],
        AbstractMeta[MetaAdd(:T_K, 30.0)],
        AbstractMeta[MetaAdd(:tension, 2.0), MetaMul(:length, 2.0)],
        AbstractMeta[MetaAdd(:radius, 0.03)],
        AbstractMeta[MetaAdd(:T_K, Particles([10.0, 20.0, 30.0, 40.0]))],
        AbstractMeta[MetaAdd(:no_such_key, 1)],
        Any[Nickname("from a Python list")],
        Any[:T_K],
        AbstractMeta[],
    )
    for author in (PathBuilder, PathModel), meta in cases
        err = try
            author(; meta)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test startswith(err.msg, "$(nameof(author)): a path takes no meta")
        @test occursin("segments", err.msg)
        @test all(m -> occursin(repr(m), err.msg), meta)
    end
    for T in (PathBuilder, PathModel, Path, FiberModel, Fiber)
        @test :meta ∉ fieldnames(T)
    end
    pb = PathBuilder()
    straight!(pb; length = 0.5)
    meta = AbstractMeta[Nickname("spool A")]
    @test_throws MethodError build(pb; meta)
    @test_throws MethodError Fiber(pb; cross_section = SMF28(), meta)
    @test_throws MethodError FiberModel(pb; cross_section = SMF28(), meta)
end

# Python has no Symbol type, so a string names the meta's target.
@testset "per-segment meta — a string names a meta target (T-GUARDRAIL)" begin
    @test MetaAdd("T_K", 2.0) == MetaAdd(:T_K, 2.0)
    @test MetaMul("radius", 1.1) == MetaMul(:radius, 1.1)
    meta = [MetaMul(:T_K, 2.0), MetaAdd(:T_K, 1.0)]
    @test meta_combine(10.0, meta, "T_K") == meta_combine(10.0, meta, :T_K) == 21.0
end

@testset "per-segment meta — segment_meta returns empty default" begin
    seg = StraightSegment(0.1)
    @test segment_meta(seg) == AbstractMeta[]
    @test isnothing(segment_nickname(seg))
end

# -----------------------------------------------------------------------
# Arc-length domain guardrails
# -----------------------------------------------------------------------
#
# An off-path query must not clamp silently: the point queries and
# `_route_cell_index` reject anything more than `_ARC_DOMAIN_TOL` off `[0, L]`
# rather than evaluating a segment's formula past its extent, and in-tolerance
# coordinates saturate onto the endpoint.

# Includes a catenary, whose curvature formula extrapolates happily off-domain
# rather than erroring on its own.
function _domain_guard_path()
    sb = PathBuilder()
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 3)
    straight!(sb; length = 0.3)
    catenary!(sb; length = 0.2, a = 0.5)
    straight!(sb; length = 0.25)
    bend!(sb; radius = 0.08, angle = π / 3)
    return build(sb)
end

@testset "arc-length domain — off-path point queries error (T-GUARDRAIL)" begin
    p = _domain_guard_path()
    L = s_end(p)
    tol = Bifrost.PathGeometry._ARC_DOMAIN_TOL
    for s in (-10 * tol, -0.5, -L, L + 10 * tol, L + 0.5, 2 * L)
        @test_throws ArgumentError curvature(p, s)
        @test_throws ArgumentError position(p, s)
        @test_throws ArgumentError tangent(p, s)
        @test_throws ArgumentError local_segment(p, s)
        @test_throws ArgumentError bishop_frame(p, s)
    end
end

@testset "arc-length domain — endpoints and in-tolerance slack hold (T-GUARDRAIL)" begin
    # The domain is closed: both faces of the fiber are legitimate query points,
    # and a coordinate that missed one by less than the tolerance saturates onto
    # it rather than erroring or falling onto a neighbouring (possibly
    # zero-length) segment.
    p = _domain_guard_path()
    L = s_end(p)
    tol = Bifrost.PathGeometry._ARC_DOMAIN_TOL
    κ0, κL = curvature(p, 0.0), curvature(p, L)
    for δ in (0.0, 1e-12, 0.1 * tol, tol)
        @test curvature(p, -δ) == κ0
        @test curvature(p, L + δ) == κL
        @test position(p, -δ) == position(p, 0.0)
        @test position(p, L + δ) == position(p, L)
    end
    # The whole-path sampler runs to `s_end`, which reaches the routing walks
    # through a different summation grouping — it must not trip the guard.
    @test length(sample_uniform(p; n = 64)) == 64
end

@testset "segment table — off-domain routing errors (T-GUARDRAIL)" begin
    # Routing shares one domain contract with the point queries. The low side
    # matters as much as the high: a negative `u` used to match the first row
    # outright, giving a negative segment-local position with no fallthrough.
    p = _domain_guard_path()
    L = p.u0[end] + p.L0[end]
    tol = Bifrost.PathGeometry._ARC_DOMAIN_TOL
    for u in (-10 * tol, -0.5, L + 10 * tol, L + 0.5, 2 * L)
        @test_throws ArgumentError Bifrost.PathGeometry._route_cell_index(p, u)
    end
    # In-domain routing returns a finite row whose interval contains `u`.
    for u in (0.0, 1e-12, 0.05, 0.3, 0.5 * L, L - 1e-12, L)
        c = Bifrost.PathGeometry._route_cell_index(p, u)
        @test p.L0[c] > 0.0                            # never routes to a zero-length row
        @test p.u0[c] - tol <= u <= p.u0[c] + p.L0[c] + tol
    end
end

@testset "segment table — bisection routes as a table-order scan (T-GUARDRAIL)" begin
    # `_route_cell_index` bisects for its row, which is right only because `build`
    # accumulates `u0` as a running sum, so row far edges never decrease. This is the
    # table-order scan the bisection must agree with, on every row edge and each side
    # of it by less and more than the boundary slack: it fails if the bisection is
    # off by one, mishandles the trailing zero-length row or the past-the-end
    # fallback, or if the far edges ever stop being monotone.
    PG = Bifrost.PathGeometry
    function scan(p, u)
        last_finite = 0
        for c in eachindex(p.seg)
            p.L0[c] > 0.0 || continue
            last_finite = c
            u <= p.u0[c] + p.L0[c] + PG._ARC_BOUNDARY_TOL && return c
        end
        return last_finite
    end
    many = PathBuilder()
    spin!(many; rate = 0.7)
    for i in 1:20
        straight!(many; length = 0.1 + 0.37 * mod(7i, 11))
        bend!(many; radius = 0.2, angle = 0.3, axis_angle = 0.9i)
    end
    # A rotator is the zero-length row: a straight or a bend of zero length is rejected
    # at construction.
    zero_last = PathBuilder()
    straight!(zero_last; length = 0.3)
    bend!(zero_last; radius = 0.08, angle = π / 3)
    rotator!(zero_last, JonesMatrix(ComplexF64[1 0; 0 1]))
    @test count(==(0.0), build(zero_last).L0) == 1
    for p in (build(many), build(zero_last), _domain_guard_path())
        L = p.u0[end] + p.L0[end]
        tolb = PG._ARC_BOUNDARY_TOL
        us = Float64[]
        for c in eachindex(p.seg), e in (p.u0[c], p.u0[c] + p.L0[c]),
            d in (0.0, tolb / 2, tolb, 2 * tolb, eps(e))
            append!(us, (e - d, e + d))
        end
        append!(us, (p.u0[c] + 0.5 * p.L0[c] for c in eachindex(p.seg)))
        filter!(u -> -PG._ARC_DOMAIN_TOL <= u <= L + PG._ARC_DOMAIN_TOL, us)
        @test all(u -> PG._route_cell_index(p, u) == scan(p, u), us)
    end
end

@testset "segment table — the typed row table returns each row (T-GUARDRAIL)" begin
    # Generators reach a row through `_RowTable`/`_with_row`, which regroup the rows by
    # concrete type. Catches a regrouping that hands back another row, or the right
    # segment under the wrong row number.
    PG = Bifrost.PathGeometry
    sb = PathBuilder()
    spin!(sb; rate = 0.4)
    straight!(sb; length = 0.3)
    bend!(sb; radius = 0.08, angle = π / 3)
    helix!(sb; radius = 0.05, pitch = 0.01, turns = 0.5)
    straight!(sb; length = 0.2, twist = 2.0)
    catenary!(sb; length = 0.2, a = 0.5)
    bend!(sb; radius = 0.1, angle = π / 4, axis_angle = 1.0)
    rotator!(sb, JonesMatrix(ComplexF64[1 0; 0 1]))                    # a zero-length row
    p = build(sb)
    rows = PG._RowTable(p)
    @test length(rows.groups) == length(unique(typeof.(p.seg)))
    @test all(c -> PG._with_row((ps, k) -> ps === p.seg[k], rows, c, c), eachindex(p.seg))
end

@testset "segment table — segment-local position is saturated (T-GUARDRAIL)" begin
    # Routing's boundary slack lets a `u` a hair past a row edge stay with that
    # row (the ensemble remap recomputes `u` and can round just over).
    # `_path_local_s` must saturate the position that implies, so no segment
    # formula is ever evaluated outside its own extent.
    p = _domain_guard_path()
    for c in eachindex(p.seg)
        p.L0[c] > 0.0 || continue                     # zero-length rows carry no position
        L_phys = p.L0[c]
        @test Bifrost.PathGeometry._path_local_s(p, c, p.u0[c]) == 0.0
        # At the far edge `(u0+L0)-u0` need not round back to `L0` exactly, so
        # the position lands within an ulp of the segment end — never past it.
        sl_end = Bifrost.PathGeometry._path_local_s(p, c, p.u0[c] + p.L0[c])
        @test sl_end <= L_phys
        @test sl_end ≈ L_phys rtol = TEST_GUARD_ROUNDING
        # A `u` genuinely past either edge saturates exactly.
        δ = Bifrost.PathGeometry._ARC_BOUNDARY_TOL
        @test Bifrost.PathGeometry._path_local_s(p, c, p.u0[c] - δ) == 0.0
        @test Bifrost.PathGeometry._path_local_s(p, c, p.u0[c] + p.L0[c] + δ) == L_phys
        # Interior positions are untouched.
        sl = Bifrost.PathGeometry._path_local_s(p, c, p.u0[c] + 0.5 * p.L0[c])
        @test sl ≈ 0.5 * L_phys
        @test 0.0 <= sl <= L_phys
    end
    # The hot-path accessors infer concretely to `Float64` — the inference win the
    # typed table columns deliver.
    @test p.L0[1] > 0.0
    @test (@inferred Bifrost.PathGeometry._path_local_s(p, 1, p.u0[1])) isa Float64
end

@testset "segment table — one row per segment, width is physical length (T-GUARDRAIL)" begin
    # A row's width IS its segment's built physical arc length: there is no
    # separate nominal width for a per-cell stretch factor to sit between.
    # Length-changing meta (`:T_K`, `:tension`) scales the segment length fields at
    # build, so the strained length is already in `L0`. This pins that contract —
    # it fires if a future edit makes `L0` anything other than the built segment's
    # arc length (e.g. a mean or authored nominal width). The table keeps ONE ROW
    # PER AUTHORED SEGMENT — zero-length segments included — so row `c` is authored
    # segment `c` and the cross-lane index is exact; this test is the home of the
    # zero-length rows the discrete rotator elements need. The finite-length rows tile
    # `[0, L]` gap-free, so the ensemble lane stretch `τ = L0_j/L0_nom` and the derived
    # breakpoints address the same physical domain in every lane;
    # cross-build double-scaling is pinned by the lane-exactness gold tests.
    #
    # `_domain_guard_path` closed by a zero-length row. A straight or a bend of zero
    # length is rejected at construction, so the zero-length fixture here is a rotator.
    sb = PathBuilder()
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 3)
    straight!(sb; length = 0.3)
    catenary!(sb; length = 0.2, a = 0.5)
    straight!(sb; length = 0.25)
    bend!(sb; radius = 0.08, angle = π / 3)
    rotator!(sb, JonesMatrix(ComplexF64[1 0; 0 1]))
    p = build(sb)
    @test p.u0[1] == 0.0
    @test count(==(0.0), p.L0) == 1                    # the zero-length row is NOT filtered
    # Routing never lands on a zero-length row: its entry belongs to a finite row.
    for c in eachindex(p.seg)
        p.L0[c] == 0.0 || continue
        @test p.L0[Bifrost.PathGeometry._route_cell_index(p, p.u0[c])] > 0.0
    end
    # `L0[c] == arc_length(seg[c])` on every row (0 == 0 on a zero-length row).
    for c in eachindex(p.seg)
        @test p.L0[c] == Float64(arc_length(p.seg[c].segment))
    end
    # The finite-length rows, in order, tile [0, L] with no gap or overlap.
    finite = [c for c in eachindex(p.seg) if p.L0[c] > 0.0]
    for k in 1:(length(finite) - 1)
        c, cn = finite[k], finite[k + 1]
        @test p.u0[cn] == p.u0[c] + p.L0[c]
    end
end

# -----------------------------------------------------------------------
# PathBuilder / Path — builder rules, the table, spin runs, Fiber and FiberModel
# -----------------------------------------------------------------------

const _PB_PG = Bifrost.PathGeometry

# Builder rules

@testset "PathBuilder — normalized start, spin run stamped per segment (T-GUARDRAIL)" begin
    pb = PathBuilder(; point = (1, 2, 3), outgoing_tangent = (0, 1, 0))
    @test pb.start_point === (1.0, 2.0, 3.0)
    @test pb.start_outgoing_tangent === (0.0, 1.0, 0.0)
    @test isempty(pb.segments)
    straight!(pb; length = 0.1)
    spin!(pb; rate = 3)                     # an integer rate is normalized to Float64
    bend!(pb; radius = 0.1, angle = π / 4)
    helix!(pb; radius = 0.05, pitch = 0.02, turns = 1.0)
    spin!(pb; rate = nothing)
    catenary!(pb; a = 0.2, length = 0.1)
    jumpto!(pb; point = (1.3, 2.4, 3.2))
    @test pb.spin_run == [1, 2, 2, 3, 3]
    @test pb.spin_rates[1] === nothing      # the implicit first run
    @test pb.spin_rates[2] === 3.0
    @test pb.segments[end] isa JumpTo
    # A Particles rate survives authoring, for a FiberModel.
    ξ = Particles([1.0, 2.0, 3.0])
    pb_mcm = PathBuilder()
    spin!(pb_mcm; rate = ξ)
    @test pb_mcm.spin_rates[end] === ξ
    @test sprint(show, pb) == "PathBuilder(5 segments, 3 spin runs)"
    full = sprint(show, MIME("text/plain"), pb)
    @test occursin("spin_runs", full)
    @test length(sprint(show, pb)) < length(full)
end

@testset "spin! — a Symbol rate, or a run without a segment, throws (T-GUARDRAIL)" begin
    pb = PathBuilder()
    @test_throws ArgumentError spin!(pb; rate = :continue)
    @test_throws ArgumentError spin!(pb; rate = "fast")
    spin!(pb; rate = 1.0)                   # a first spin! before any segment is fine
    @test_throws ArgumentError spin!(pb; rate = 2.0)
    straight!(pb; length = 0.2)
    spin!(pb; rate = 2.0)                   # a segment in between
    @test_throws ArgumentError spin!(pb; rate = nothing)
    # The rejected calls left the builder unchanged.
    @test pb.spin_rates == [nothing, 1.0, 2.0]
    @test pb.spin_run == [2]
end

@testset "build(::PathBuilder) — rejects empty, uncertain, misaligned (T-GUARDRAIL)" begin
    @test_throws ArgumentError build(PathBuilder())
    pb_spin_only = PathBuilder()
    spin!(pb_spin_only; rate = 1.0)
    @test_throws ArgumentError build(pb_spin_only)
    # Scalar-only, naming the site.
    for (author!, site) in (
        (pb -> straight!(pb; length = 0.4, meta = [MetaAdd(:T_K, Particles([1.0, 2.0]))]),
         "segments[2].meta"),
        (pb -> jumpto!(pb; point = (0.1, 0.0, 0.5 + Particles([0.0, 0.01]))),
         "segments[2].point"),
        (pb -> (spin!(pb; rate = Particles([1.0, 2.0])); straight!(pb; length = 0.1)),
         "spin_rates[2]"),
    )
        pb = PathBuilder()
        straight!(pb; length = 0.4)
        author!(pb)
        err = try
            build(pb); nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("scalar-only", err.msg)
        @test occursin(site, err.msg)
    end
    pb = PathBuilder()
    straight!(pb; length = 0.4)
    bend!(pb; radius = 0.1, angle = 1.0)
    @test_throws ArgumentError build(pb; material_factors = [1.0])
    @test_throws ArgumentError build(pb; material_factors = [1.0, 1.0, 1.0])
end

# The Path table

# Every segment kind, two spin runs, and a zero-length row last: a straight or a bend of
# zero length is rejected at construction, so the zero-length row here is a rotator.
function _pb_table_builder()
    pb = PathBuilder()
    bend!(pb; radius = 0.06, angle = π / 2, axis_angle = π / 3)
    straight!(pb; length = 0.3)
    spin!(pb; rate = 4.0)
    catenary!(pb; length = 0.2, a = 0.5)
    helix!(pb; radius = 0.05, pitch = 0.03, turns = 0.5)
    jumpto!(pb; point = (0.4, 0.3, 0.6), min_bend_radius = 0.1)
    rotator!(pb, JonesMatrix(ComplexF64[1 0; 0 1]))
    return pb
end

@testset "Path — one row per segment, width = arc length, rows tile (T-GUARDRAIL)" begin
    # Row `c` is authored segment `c` (the cross-lane alignment key), zero-length row
    # included; its width `L0` is the built segment's arc length; the finite rows tile
    # [0, L] gap-free, which the generators, the ensemble remap and the breakpoints rely
    # on. Fires on a filtered, reordered or re-summed table.
    pb = _pb_table_builder()
    p = build(pb)
    n = length(pb.segments)
    @test length(p.seg) == n
    for col in (p.u0, p.L0, p.twist_entry, p.spin_run, p.spin_rate, p.spin_phi0,
                p.spin_material0, p.spin_dmds)
        @test length(col) == n
    end
    @test p.u0[1] == 0.0
    for c in 1:n
        @test p.L0[c] == Float64(arc_length(p.seg[c].segment))
        # A row's entry is the previous row's far edge, zero-length rows included.
        c == 1 || @test p.u0[c] == p.u0[c - 1] + p.L0[c - 1]
        @test all(isfinite, p.seg[c].bishop_e1)
    end
    @test p.L0[end] == 0.0
    @test count(==(0.0), p.L0) == 1                # the zero-length row is kept
    @test s_end(p) == arc_length(p) == p.u0[end] + p.L0[end]
    finite = [c for c in 1:n if p.L0[c] > 0.0]
    for k in 1:(length(finite) - 1)
        @test p.u0[finite[k + 1]] == p.u0[finite[k]] + p.L0[finite[k]]
    end
    @test breakpoints(p) ==
          [[p.u0[c] for c in finite]; p.u0[finite[end]] + p.L0[finite[end]]]
    # Routing never lands on the zero-length row, not even at its own entry.
    @test _PB_PG._route_cell_index(p, p.u0[end]) == n - 1
    @test _PB_PG._route_cell_index(p, s_end(p)) == n - 1
    @test (@inferred _PB_PG._path_local_s(p, 1, p.u0[1])) isa Float64
    # Spin runs are numbered along the path; the material coordinate restarts at each.
    @test p.spin_run == [1, 1, 2, 2, 2, 2]
    @test p.spin_rate[1] === nothing
    @test all(p.spin_rate[c] === 4.0 for c in 3:n)
    @test p.spin_material0[1] == 0.0 && p.spin_material0[3] == 0.0
    @test p.spin_material0[4] == p.L0[3]
    @test p.spin_dmds == ones(n)
    L_shown = round(s_end(p); sigdigits = 6)
    @test sprint(show, p) == "Path(6 segments, 2 spin runs, L=$(L_shown) m)"
    @test length(sprint(show, p)) < length(sprint(show, MIME("text/plain"), p))
end

@testset "Path — point queries route through the table's domain (T-GUARDRAIL)" begin
    p = build(_pb_table_builder())
    L = s_end(p)
    tol = _PB_PG._ARC_DOMAIN_TOL
    for s in (-10 * tol, -0.5, L + 10 * tol, L + 0.5)
        @test_throws ArgumentError position(p, s)
        @test_throws ArgumentError curvature(p, s)
        @test_throws ArgumentError local_segment(p, s)
        @test_throws ArgumentError bishop_frame(p, s)
        @test_throws ArgumentError total_spin(p; s_start = 0.0, s_end = s)
    end
    for δ in (0.0, 1e-12, tol)
        @test position(p, -δ) == position(p, 0.0)
        @test position(p, L + δ) == position(p, L)
    end
    # A query at a row edge is the near row's (the far side of a joint is s + δ).
    c = _PB_PG._route_cell_index(p, p.u0[3])
    @test c == 2
    @test local_segment(p, p.u0[3]) === p.seg[2].segment
    @test length(sample_uniform(p; n = 32)) == 32
    @test sample_path(p, 0.0, L).samples[end].s == L
end

# Spin runs

@testset "spin! — constant rates on two runs: the phase is continuous (T-PHYSICS)" begin
    # φ(s) = ∫₀ˢ ξ with ξ = a on run 1 (length L₁) and ξ = b after it:
    #     φ(s) = a·s on run 1,   φ(s) = a·L₁ + b·(s − L₁) on run 2.
    # rtol 1e-14: the formula is exact; the residual is rounding (a reproducibility pin).
    a, b = 3.0, -7.5
    pb = PathBuilder()
    spin!(pb; rate = a)
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.1, angle = π / 3)
    spin!(pb; rate = b)
    straight!(pb; length = 0.4)
    p = build(pb)
    L1 = 0.3 + 0.1 * (π / 3)
    for s in (0.1, 0.3, 0.35, L1)
        @test spin_phase(p, s) ≈ a * s rtol = TEST_GUARD_ROUNDING
        @test spin_rate(p, s) == a
    end
    for s in (L1 + 0.05, L1 + 0.2, L1 + 0.4)
        @test spin_phase(p, s) ≈ a * L1 + b * (s - L1) rtol = TEST_GUARD_ROUNDING
        @test spin_rate(p, s) == b
    end
end

# rate(m) = o + A·sin(k·m + φ) of run-local material arc length, and its integral
# F(x) = ∫₀ˣ rate = o·x + (A/k)·(cos φ − cos(k·x + φ)).
const _PB_SIN = (offset = 2.0, amplitude = 1.5, wavenumber = 4.0, phase = 0.3)
_pb_rate(m) = _PB_SIN.offset +
              _PB_SIN.amplitude * sin(_PB_SIN.wavenumber * m + _PB_SIN.phase)
_pb_F(x) = _PB_SIN.offset * x + _PB_SIN.amplitude / _PB_SIN.wavenumber *
           (cos(_PB_SIN.phase) - cos(_PB_SIN.wavenumber * x + _PB_SIN.phase))

@testset "spin! — a sinusoidal rate restarts its argument at a new run (T-PHYSICS)" begin
    # Two runs with the same sinusoid: run 2 evaluates it from m = 0 again while
    # the phase carries over —
    #     φ(s) = F(s) on run 1 (length L₁),   φ(s) = F(L₁) + F(s − L₁) on run 2.
    # rtol 1e-14, a reproducibility pin: both sides are closed forms of the same
    # integral.
    pb = PathBuilder()
    spin!(pb; rate = _PB_SIN)
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.1, angle = π / 3)
    spin!(pb; rate = _PB_SIN)
    straight!(pb; length = 0.4)
    p = build(pb)
    L1 = 0.3 + 0.1 * (π / 3)
    for s in (0.2, L1 - 0.01)
        @test spin_phase(p, s) ≈ _pb_F(s) rtol = TEST_GUARD_ROUNDING
        @test spin_rate(p, s) ≈ _pb_rate(s) rtol = TEST_GUARD_ROUNDING
    end
    for x in (0.05, 0.25, 0.4)
        @test spin_phase(p, L1 + x) ≈ _pb_F(L1) + _pb_F(x) rtol = TEST_GUARD_ROUNDING
        @test spin_rate(p, L1 + x) ≈ _pb_rate(x) rtol = TEST_GUARD_ROUNDING
    end
    # Without the second spin! the run, and the sinusoid's argument, continue: a
    # different fiber.
    pb_one = PathBuilder()
    spin!(pb_one; rate = _PB_SIN)
    straight!(pb_one; length = 0.3)
    bend!(pb_one; radius = 0.1, angle = π / 3)
    straight!(pb_one; length = 0.4)
    @test spin_phase(build(pb_one), L1 + 0.25) ≈ _pb_F(L1 + 0.25) rtol = TEST_GUARD_ROUNDING
end

@testset "total_spin — a window across three runs sums the run integrals (T-PHYSICS)" begin
    # Runs: rate on [0, L₁], the constant c on [L₁, L₁ + L₂], rate again after. Over
    # [s_a, s_b] with s_a in run 1 and s_b in run 3:
    #     ∫ = (F(L₁) − F(s_a)) + c·L₂ + F(s_b − L₁ − L₂).
    # rtol 1e-12 as above.
    c = -4.0
    pb = PathBuilder()
    spin!(pb; rate = _PB_SIN)
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.1, angle = π / 3)
    spin!(pb; rate = c)
    straight!(pb; length = 0.25)
    spin!(pb; rate = _PB_SIN)
    helix!(pb; radius = 0.04, pitch = 0.02, turns = 1.0)
    p = build(pb)
    L1 = 0.3 + 0.1 * (π / 3)
    L2 = 0.25
    L3 = arc_length(p.seg[4].segment)
    s_a, s_b = 0.1, L1 + L2 + 0.5 * L3
    @test total_spin(p; s_start = s_a, s_end = s_b) ≈
          (_pb_F(L1) - _pb_F(s_a)) + c * L2 + _pb_F(s_b - L1 - L2) rtol =
                TEST_GUARD_ROUNDING
    @test total_spin(p) ≈ _pb_F(L1) + c * L2 + _pb_F(L3) rtol = TEST_GUARD_ROUNDING
    @test total_spin(p; s_start = 0.1, s_end = 0.2) ≈
          _pb_F(0.2) - _pb_F(0.1) rtol = TEST_GUARD_ROUNDING
    @test total_spin(p; s_start = L1 + 0.05, s_end = L1 + 0.1) ≈
          c * 0.05 rtol = TEST_GUARD_ROUNDING
    @test total_spin(p; s_start = 0.2, s_end = 0.2) == 0.0
    # The total is the phase at the end.
    @test total_spin(p) ≈ spin_phase(p, s_end(p)) rtol = TEST_GUARD_ROUNDING
end

@testset "spin! — strain conserves the turns of each segment (T-PHYSICS)" begin
    # Material spin is frozen into the glass, so a segment of material length L_m spins
    # ξ·L_m whatever its strain (the 1-form rule τ_phys·ds = τ_authored·dm). Under a
    # length factor F = 1 + α_lin·ΔT the physical rate is ξ/F and the phase over the run
    # is ξ·Σ L_m. rtol 1e-12, arbitrary, dominated by rounding of L·F/F.
    ξ = 5.0
    xs = StepIndexCrossSection(SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
                               8.2e-6, 125e-6)
    α = cte(xs.cladding_material, 297.15)
    pb = PathBuilder()
    spin!(pb; rate = ξ)
    straight!(pb; length = 0.4, meta = [MetaAdd(:T_K, 24.0)])
    straight!(pb; length = 0.3, meta = [MetaAdd(:T_K, -40.0)])
    p = Fiber(pb; cross_section = xs, T_ref_K = 297.15).path
    F1, F2 = 1 + α * 24.0, 1 + α * -40.0
    @test p.L0 ≈ [0.4 * F1, 0.3 * F2] rtol = TEST_GUARD_ROUNDING
    @test p.spin_dmds ≈ [1 / F1, 1 / F2] rtol = TEST_GUARD_ROUNDING
    @test spin_rate(p, 0.5 * p.L0[1]) ≈ ξ / F1 rtol = TEST_GUARD_ROUNDING
    @test spin_rate(p, p.L0[1] + 0.5 * p.L0[2]) ≈ ξ / F2 rtol = TEST_GUARD_ROUNDING
    @test spin_phase(p, s_end(p)) ≈ ξ * (0.4 + 0.3) rtol = TEST_GUARD_ROUNDING
    @test total_spin(p) ≈ ξ * (0.4 + 0.3) rtol = TEST_GUARD_ROUNDING
    # The same factors given to build directly (the layer-agnostic contract).
    pb_geom = PathBuilder()
    spin!(pb_geom; rate = ξ)
    straight!(pb_geom; length = 0.4)
    straight!(pb_geom; length = 0.3)
    q = build(pb_geom; material_factors = [2.0, 0.5])
    @test q.spin_dmds == [0.5, 2.0]
    @test q.spin_material0 == [0.0, 0.2]
    @test spin_phase(q, s_end(q)) ≈ ξ * (0.4 / 2.0 + 0.3 / 0.5) rtol = TEST_GUARD_ROUNDING
end

# Fiber and FiberModel

@testset "Fiber(::Path) and FiberModel(::PathBuilder) (T-GUARDRAIL)" begin
    xs = SMF28()
    pb = PathBuilder()
    straight!(pb; length = 0.3)
    spin!(pb; rate = 2.0)
    bend!(pb; radius = 0.08, angle = π / 2, axis_angle = 0.3)
    # An unstrained spec binds to the fiber of its own build.
    f_spec = Fiber(pb; cross_section = xs, T_ref_K = 297.15)
    f_path = Fiber(build(pb); cross_section = xs, T_ref_K = 297.15)
    @test f_spec.path isa Path && f_path.path isa Path
    K_spec, K_path = generator_K(f_spec, 1550e-9), generator_K(f_path, 1550e-9)
    for u in (0.1, 0.35, 0.4)
        @test K_spec(u) == K_path(u)
    end
    @test fiber_breakpoints(f_spec) == breakpoints(f_spec.path)
    # The model deep-copies its spec: authoring after construction does not reach it.
    model = FiberModel(pb; cross_section = xs, T_ref_K = 297.15)
    @test model.path isa PathBuilder && model.path !== pb
    straight!(pb; length = 1.0)
    @test length(model.path.segments) == 2
    @test sprint(show, model) == "FiberModel(2 segments, scalar)"
    @test Fiber(model).path.u0 == f_spec.path.u0
    @test_throws ArgumentError FiberModel(PathBuilder(); cross_section = xs)
end

# The elliptical cross section and solver settings of test_propagation_pins.jl.
const _PB_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    ellipticity_axis_ratio = 1.03,
    ellipticity_axis_angle = 0.4,
)
const _PB_LAMBDA = 1550e-9
const _PB_PARAMS = SolverParams(rtol = 1e-10, atol = 1e-13)
# Fixed-control numerical check of the original open paths, in Bishop coordinates.
_pb_solve(f) = _fixed_budget_run(f, _PB_LAMBDA, true, _PB_PARAMS)

# The fiber of `first!` then `second!` under one spin `rate`; `restart = true` opens a
# second run with the same rate between them.
function _pb_spin_fiber(first!, second!, rate; restart::Bool = true)
    pb = PathBuilder()
    rate === nothing || spin!(pb; rate)
    first!(pb)
    restart && spin!(pb; rate)
    second!(pb)
    return Fiber(pb; cross_section = _PB_XS, T_ref_K = 297.15)
end

@testset "spin! — restarting a constant rate keeps the fiber (T-GUARDRAIL)" begin
    # A second `spin!` with the same constant rate ξ opens a new run that continues the
    # phase, so the fiber is the one-run fiber with the spin phase summed in another
    # grouping, φ₀ + ξ·m for ξ·(m₁ + m). Without spin (`rate = nothing`) J is `==`;
    # with ξ = 3 over two strained straights J moves by 3.8e-14 (measured). atol 1e-12 is
    # a guard, arbitrary, dominated by that reassociation: a 1-ulp change of the
    # ellipticity axis moves J by ≤ 1.2e-13 (src/utils/constants.jl).
    for (first!, second!, rate) in (
        (pb -> begin
             straight!(pb; length = 0.2)
             bend!(pb; radius = 0.05, angle = π / 2, axis_angle = π / 6)
         end, pb -> begin
             straight!(pb; length = 0.25, twist = 6.0)
             straight!(pb; length = 0.15)
             jumpto!(pb; point = (0.55, 0.40, 0.35), incoming_tangent = (0.0, 0.6, 0.8),
                     min_bend_radius = 0.1)
         end, nothing),
        (pb -> begin
             straight!(pb; length = 0.4, meta = [MetaAdd(:T_K, 24.0)])
             bend!(pb; radius = 0.08, angle = π / 3, axis_angle = 0.3)
         end, pb -> begin
             straight!(pb; length = 0.5, meta = [MetaAdd(:T_K, -40.0)])
             straight!(pb; length = 0.3)
         end, 3.0),
    )
        J_run = _pb_solve(_pb_spin_fiber(first!, second!, rate)).J
        J_one = _pb_solve(_pb_spin_fiber(first!, second!, rate; restart = false)).J
        if rate === nothing
            @test J_one == J_run
        else
            @test isapprox(J_one, J_run; atol = TEST_GUARD_ROUNDING)
        end
    end
end

@testset "helix!(pitch = 0) traces the bend! arc (T-GUARDRAIL)" begin
    # A zero-pitch helix and a bend with the same radius, angle and axis_angle are one
    # curve. Geometry is compared, not birefringence: the bend-stress tensor is
    # quadratic in the curvature vector, so it cannot tell a ±90° orientation error apart.
    for φ in (0.0, 0.7, π / 2, -2.1)
        pb_bend = PathBuilder()
        straight!(pb_bend; length = 0.1)
        bend!(pb_bend; radius = 0.05, angle = 2π * 0.6, axis_angle = φ)
        pb_helix = PathBuilder()
        straight!(pb_helix; length = 0.1)
        helix!(pb_helix; radius = 0.05, pitch = 0.0, turns = 0.6, axis_angle = φ)
        bent, coiled = build(pb_bend), build(pb_helix)
        L = bent.u0[end] + bent.L0[end]
        @test coiled.u0[end] + coiled.L0[end] ≈ L rtol = TEST_GUARD_ROUNDING
        for s in range(0.1 + 1e-6, L; length = 50)
            @test position(coiled, s) ≈ position(bent, s) rtol = TEST_GUARD_ROUNDING
            @test curvature_vector(coiled, s) ≈
                  curvature_vector(bent, s) rtol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "a segment field out of its domain is a SegmentDomainError (T-GUARDRAIL)" begin
    # The error names the segment type, its nickname and the field, and carries the
    # value, at authoring and when field meta moves the value out of the domain at build.
    pb = PathBuilder()
    err = try
        bend!(pb; radius = 0.04, angle = -π / 2, meta = [Nickname("paddle-1")]); nothing
    catch e
        e
    end
    @test err isa SegmentDomainError
    @test (err.segment, err.field, err.value) == (:BendSegment, :angle, -π / 2)
    @test err.nickname == "paddle-1"
    @test occursin("BendSegment \"paddle-1\" has angle", sprint(showerror, err))
    @test occursin("axis_angle + π", sprint(showerror, err))
    @test isempty(pb.segments)
    for (make, segment, field) in (
            (() -> BendSegment(-0.04, 1.0), :BendSegment, :radius),
            (() -> HelixSegment(-0.05, 0.02, 2.0), :HelixSegment, :radius),
            (() -> HelixSegment(0.05, 0.02, -2.0), :HelixSegment, :turns),
            (() -> CatenarySegment(-0.3, 0.6), :CatenarySegment, :a),
            (() -> CatenarySegment(0.3, -0.6), :CatenarySegment, :length),
            (() -> StraightSegment(0.0), :StraightSegment, :length))
        e = try make(); nothing catch e; e end
        @test e isa SegmentDomainError
        @test (e.segment, e.field, e.nickname) == (segment, field, nothing)
    end

    straight!(pb; length = 0.1)
    bend!(pb; radius = 0.04, angle = π / 2, meta = [MetaAdd(:angle, -π)])
    err = try
        build(pb); nothing
    catch e
        e
    end
    @test err isa BuildSiteError
    @test err.index == 2
    @test err.stage === :field_meta
    @test err.cause isa SegmentDomainError
    @test err.cause.value ≈ -π / 2 atol = TEST_GUARD_ROUNDING
end
