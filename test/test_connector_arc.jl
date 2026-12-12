using Test
using LinearAlgebra
using Bifrost

const PG = Bifrost.PathGeometry

# The arc–straight–arc connector segment (src/geometry/path-geometry-connector-arc.jl).
#
# Accuracy requirement, inherited from the solve: the connector reproduces its target
# within 1e-9·|Δ| and its arrival tangent within 1e-9. Positions, lengths and angles
# below compared with closed forms use 1e-9 (m, rad): the fixtures are about a meter
# across and well-conditioned, so the closure budget carries over to them at order one.

const _CA_TOL = 1e-9
const _CA_X = [1.0, 0.0, 0.0]
const _CA_Y = [0.0, 1.0, 0.0]
const _CA_Z = [0.0, 0.0, 1.0]

# Rodrigues rotation matrix about the unit axis k by α (rad).
function _ca_rotation(k, α)
    K = [0.0 -k[3] k[2]; k[3] 0.0 -k[1]; -k[2] k[1] 0.0]
    return Matrix(1.0I, 3, 3) + sin(α) * K + (1 - cos(α)) * K * K
end

# An awkward lateral direction in the plane ⟂ +z, for the planar fixtures.
const _CA_U = [cos(0.7), sin(0.7), 0.0]

# Lane change in the plane of +z and _CA_U: start +z at the origin, arrive +z at
# h·u + D·ẑ. Opposite arcs about centres R·u and (h − R)·u + D·ẑ; the straight is their
# inner common tangent: q = hypot(D, h − 2R), L = √(q² − 4R²), and each arc turns
# θ = atan(h − 2R, D) + asin(2R/q).
function _ca_lane_change(D, h, R)
    q = hypot(D, h - 2R)
    return (θ = atan(h - 2R, D) + asin(2R / q), L = sqrt(q^2 - 4R^2),
            target = h * _CA_U + D * _CA_Z)
end

_ca_end(c) = PG.position_local(c, PG.arc_length(c))
_ca_end_tangent(c) = PG.tangent_local(c, PG.arc_length(c))

@testset "connector segment: closed forms" begin
    R = 0.11
    D, h = 0.83, 0.37
    lc = _ca_lane_change(D, h, R)
    θ, L = lc.θ, lc.L
    c = PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = R)

    @testset "lane change: positions on each piece" begin
        # T-PHYSICS: circle and line equations of the lane change above. On arc 1 at turn
        # angle α: R(1 − cos α)·u + R sin α·ẑ. On the straight, from the end of arc 1
        # P1 along d = sin θ·u + cos θ·ẑ. On arc 2, at turn angle β before its end:
        # C2 + R(cos β·u − sin β·ẑ), with C2 = (h − R)·u + D·ẑ.
        @test PG.arc_length(c) ≈ 2R * θ + L atol = _CA_TOL
        α = 0.6θ
        @test PG.position_local(c, R * α) ≈
              R * (1 - cos(α)) * _CA_U + R * sin(α) * _CA_Z atol = _CA_TOL
        P1 = R * (1 - cos(θ)) * _CA_U + R * sin(θ) * _CA_Z
        d = sin(θ) * _CA_U + cos(θ) * _CA_Z
        @test PG.position_local(c, R * θ + 0.3L) ≈ P1 + 0.3L * d atol = _CA_TOL
        @test PG.tangent_local(c, R * θ + 0.3L) ≈ d atol = _CA_TOL
        β = 0.27θ
        C2 = (h - R) * _CA_U + D * _CA_Z
        @test PG.position_local(c, 2R * θ + L - R * β) ≈
              C2 + R * (cos(β) * _CA_U - sin(β) * _CA_Z) atol = _CA_TOL
        @test _ca_end(c) ≈ lc.target atol = _CA_TOL
        @test _ca_end_tangent(c) ≈ _CA_Z atol = _CA_TOL
    end

    @testset "curvature is exactly 1/R on arcs and 0 on the straight" begin
        # T-PHYSICS: each arc is a BendSegment of radius exactly R (decision 1), so the
        # comparison is exact (==), a reproducibility pin on the radius.
        @test PG.curvature(c, 0.5R * θ) == 1 / R
        @test PG.curvature(c, R * θ + 0.5L) == 0.0
        @test PG.curvature(c, 1.5R * θ + L) == 1 / R
    end

    @testset "expansion joint on a straight connector" begin
        # T-PHYSICS: three arcs (+φ, −2φ, +φ) of radius R in the middle of a straight of
        # length D add 4R(φ − sin φ) of arc length; the apex, at the middle of the
        # connector, lies 2R(1 − cos φ) to the side along the transported x̂; the end
        # point and end tangent are those of the straight.
        φ = 0.4321
        cj = PG._build_arc_connector(D * _CA_Z, _CA_Z; min_bend_radius = R,
                                     joint_angle = φ)
        S = PG.arc_length(cj)
        @test S - D ≈ 4R * (φ - sin(φ)) atol = _CA_TOL
        @test PG.position_local(cj, S / 2) ≈
              2R * (1 - cos(φ)) * _CA_X + D / 2 * _CA_Z atol = _CA_TOL
        @test _ca_end(cj) ≈ D * _CA_Z atol = _CA_TOL
        @test _ca_end_tangent(cj) ≈ _CA_Z atol = _CA_TOL
        @test cj.joint_angle == φ
        # The same joint on the lane change: the end is unchanged, and the apex lies
        # 2R(1 − cos φ) from the straight's midpoint P1 + (L/2)·d along x̂ transported
        # through arc 1, a rotation about the binormal ẑ × u by θ.
        cj = PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = R, joint_angle = φ)
        @test PG.arc_length(cj) - PG.arc_length(c) ≈ 4R * (φ - sin(φ)) atol = _CA_TOL
        P1 = R * (1 - cos(θ)) * _CA_U + R * sin(θ) * _CA_Z
        d = sin(θ) * _CA_U + cos(θ) * _CA_Z
        e1 = _ca_rotation(cross(_CA_Z, _CA_U), θ) * _CA_X
        s_apex = R * θ + (L - 4R * sin(φ)) / 2 + 2R * φ
        @test PG.position_local(cj, s_apex) ≈
              P1 + L / 2 * d + 2R * (1 - cos(φ)) * e1 atol = _CA_TOL
        @test _ca_end(cj) ≈ lc.target atol = _CA_TOL
        @test _ca_end_tangent(cj) ≈ _CA_Z atol = _CA_TOL
    end

    @testset "length = S sets the joint" begin
        # T-PHYSICS: the joint angle solves 4R(φ − sin φ) = S − S₀, with S₀ the length
        # without a joint; the connector's arc length is then S and its end stays put.
        # S0 is read back from the built connector, so the first case sits at the bottom
        # of the joint's range up to rounding; the last is its top, the joint at 90°.
        S0 = PG.arc_length(c)
        for S in (S0, S0 + 1e-4, S0 + 0.0371, S0 + 4R * (π / 2 - 1))
            cs = PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = R,
                                         joint_angle = π / 6, length = S)
            @test PG.arc_length(cs) ≈ S atol = _CA_TOL
            @test 4R * (cs.joint_angle - sin(cs.joint_angle)) ≈ S - S0 atol = _CA_TOL
            @test _ca_end(cs) ≈ lc.target atol = _CA_TOL
            @test _ca_end_tangent(cs) ≈ _CA_Z atol = _CA_TOL
        end
    end

    @testset "parallel transport through one arc" begin
        # T-PHYSICS: along a planar arc of inward normal n, turning θ, a transverse vector
        # rotates rigidly about the binormal ẑ × n by θ. One-arc connector to X·ẑ + Y·u:
        # n = u and θ = atan(Y − R, X) + asin(R/q), q = hypot(X, Y − R).
        X, Y = 0.83, 0.37
        q = hypot(X, Y - R)
        θ1 = atan(Y - R, X) + asin(R / q)
        c1 = PG._build_arc_connector(X * _CA_Z + Y * _CA_U, nothing; min_bend_radius = R)
        v = [cos(0.3), sin(0.3), 0.0]
        @test PG._parallel_transport_local(c1, v, R * θ1) ≈
              _ca_rotation(cross(_CA_Z, _CA_U), θ1) * v atol = _CA_TOL
        @test _ca_end(c1) ≈ X * _CA_Z + Y * _CA_U atol = _CA_TOL
    end
end

@testset "connector segment: structure" begin
    R = 0.07
    target = [0.29, -0.41, 0.6]
    t1 = normalize([0.3, 0.7, -0.2])
    c = PG._build_arc_connector(target, t1; min_bend_radius = R, joint_angle = 0.4)
    L = PG.arc_length(c)
    bps = PG.breakpoints_interior(c)

    @testset "the inner path's coordinates are the connector's local coordinates" begin
        # T-GUARDRAIL: the pieces' path starts at the origin with the identity
        # construction frame and transported e1 = x̂, so its global coordinates are the
        # connector's local frame.
        ps = c.path.seg[1]
        @test ps.origin == zeros(3)
        @test ps.placement_frame == Matrix(1.0I, 3, 3)
        @test ps.bishop_e1 == _CA_X
    end

    @testset "end point and tangent" begin
        # T-GUARDRAIL: the connector ends at the target with the requested tangent, in
        # 3-D and for the one-arc form.
        @test _ca_end(c) ≈ target atol = _CA_TOL
        @test PG.end_position_local(c) ≈ target atol = _CA_TOL
        @test _ca_end_tangent(c) ≈ t1 atol = _CA_TOL
        @test PG._end_frame_local(c)[1] ≈ t1 atol = _CA_TOL
        c1 = PG._build_arc_connector(target, nothing; min_bend_radius = R)
        @test _ca_end(c1) ≈ target atol = _CA_TOL
        d1 = PG._connector_solve(target, _CA_Z, nothing, R).d
        @test _ca_end_tangent(c1) ≈ d1 atol = _CA_TOL
    end

    @testset "continuity and breakpoints" begin
        # T-GUARDRAIL: position and tangent are continuous across every interior
        # breakpoint, and the curvature vector jumps there by at least 1/R (an arc meets
        # a straight, or two arcs of opposite sense meet); between breakpoints it is
        # continuous. ε = 1e-7 m: the position moves by at most 2ε and the tangent by at
        # most 2ε/R across the joint; tolerances carry a factor 2 over that.
        ε = 1e-7
        @test length(bps) == 6   # arc, straight, three joint arcs, straight, arc
        for b in bps
            @test norm(PG.position_local(c, b + ε) - PG.position_local(c, b - ε)) <= 4ε
            @test norm(PG.tangent_local(c, b + ε) - PG.tangent_local(c, b - ε)) <= 4ε / R
            jump = PG._curvature_vector_local(c, b + ε) -
                   PG._curvature_vector_local(c, b - ε)
            @test norm(jump) >= 1 / R - 1e-6
        end
        edges = [0.0; bps; L]
        for k in 1:lastindex(edges)-1
            m = (edges[k] + edges[k+1]) / 2
            jump = PG._curvature_vector_local(c, m + ε) -
                   PG._curvature_vector_local(c, m - ε)
            @test norm(jump) <= 4ε / R^2
        end
    end

    @testset "curvature vector" begin
        # T-GUARDRAIL: k⃗ has norm κ, is perpendicular to the tangent, and matches the
        # centred difference (T(s + δ) − T(s − δ))/2δ away from breakpoints. δ = 1e-5 m:
        # the truncation δ²κ³/6 is below 1e-6 1/m at κ = 1/0.07, and rounding eps/δ is
        # 2e-11; the tolerance is 1e-6 1/m.
        δ = 1e-5
        for s in range(0.01L, 0.99L; length = 37)
            any(b -> abs(s - b) < 2δ, bps) && continue
            k = PG._curvature_vector_local(c, s)
            T = PG.tangent_local(c, s)
            @test norm(k) ≈ PG.curvature(c, s) atol = 1e-12
            @test abs(dot(k, T)) <= 1e-12
            fd = (PG.tangent_local(c, s + δ) - PG.tangent_local(c, s - δ)) / 2δ
            @test k ≈ fd atol = 1e-6
        end
    end

    @testset "parallel transport and the handed-over frame" begin
        # T-GUARDRAIL: transported vectors stay unit and transverse; the frame handed to
        # the next segment is the transported entry x̂, and the normal and binormal
        # queries return the transported pair.
        for s in range(0.0, L; length = 23)
            T = PG.tangent_local(c, s)
            for v in (_CA_X, _CA_Y, [cos(1.1), sin(1.1), 0.0])
                w = PG._parallel_transport_local(c, v, s)
                @test norm(w) ≈ 1 atol = 1e-12
                @test abs(dot(w, T)) <= 1e-12
            end
            # Reproducibility pins: the same transported pair, combined with weights 1, 0.
            @test PG._normal_local(c, s) ≈
                  PG._parallel_transport_local(c, _CA_X, s) atol = 1e-15
            @test PG._binormal_local(c, s) ≈
                  PG._parallel_transport_local(c, _CA_Y, s) atol = 1e-15
        end
        # Reproducibility pins: the same transported e1, read two ways.
        Tend, Nend, Bend = PG._end_frame_local(c)
        @test Nend ≈ PG._parallel_transport_local(c, _CA_X, L) atol = 1e-15
        @test Bend ≈ cross(Tend, Nend) atol = 1e-15
        # Not the last arc's inward normal: that is a different direction here.
        @test abs(dot(Nend, normalize(PG._curvature_vector_local(c, L)))) < 0.99
    end

    @testset "handover is continuous through straight ahead" begin
        # T-GUARDRAIL: targets 1 mm either side of straight ahead give connectors whose
        # last arcs curve in opposite directions, but whose handed-over normals differ
        # by a small angle, not by π.
        D, R2 = 0.83, 0.11
        ends = map((+1e-3, -1e-3)) do h
            cc = PG._build_arc_connector(h * _CA_U + D * _CA_Z, _CA_Z; min_bend_radius = R2)
            sol = PG._connector_solve(h * _CA_U + D * _CA_Z, _CA_Z, _CA_Z, R2)
            (PG._end_frame_local(cc)[2], sol.n2)
        end
        @test dot(ends[1][2], ends[2][2]) < -0.99     # the last arcs' normals flip
        @test acos(clamp(dot(ends[1][1], ends[2][1]), -1, 1)) < 0.01
    end

    @testset "scale, breakpoints and total angle" begin
        # T-GUARDRAIL: on the lane change of radius 0.11 m, the pieces are arc θ,
        # straight L, arc θ; with a joint, three more arcs (φ, 2φ, φ).
        Rl = 0.11
        lc = _ca_lane_change(0.83, 0.37, Rl)
        cl = PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = Rl)
        @test PG.scale_m(cl) == Rl
        @test PG.breakpoints_interior(cl) ≈ [Rl * lc.θ, Rl * lc.θ + lc.L] atol = _CA_TOL
        @test PG._segment_total_angle(cl) ≈ 2lc.θ atol = _CA_TOL
        φ = 0.3
        cj = PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = Rl,
                                     joint_angle = φ)
        @test PG._segment_total_angle(cj) ≈ 2lc.θ + 4φ atol = _CA_TOL
        @test length(PG.breakpoints_interior(cj)) == 6
        @test issorted(PG.breakpoints_interior(cj))
        cs = PG._build_arc_connector(0.83 * _CA_Z, _CA_Z; min_bend_radius = Rl)
        @test PG.scale_m(cs) == Inf
        @test isempty(PG.breakpoints_interior(cs))
        @test PG.geometric_torsion(cl, 0.1) == 0.0
    end
end

@testset "connector segment: errors and show" begin
    # T-GUARDRAIL: invalid joint requests throw the right error with its fields; show
    # names the length, the radius and the nickname.
    R = 0.11
    lc = _ca_lane_change(0.83, 0.37, R)
    for φ in (0.0, -0.1, π / 2 + 1e-9)
        @test_throws ArgumentError PG._build_arc_connector(lc.target, _CA_Z;
                                                           min_bend_radius = R,
                                                           joint_angle = φ)
    end
    @test_throws ArgumentError PG._build_arc_connector(lc.target, _CA_Z;
                                                       min_bend_radius = R, length = 1.0)
    S0 = 2R * lc.θ + lc.L
    travel = 4R * (π / 2 - 1)
    err(S) = try
        PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = R,
                                joint_angle = π / 6, length = S)
        nothing
    catch e
        e
    end
    e = err(S0 - 1e-6)
    @test e isa ConnectorJointError && e.kind === :joint_out_of_travel
    @test e.length_m == S0 - 1e-6 && e.radius_m == R
    @test e.length_min_m ≈ S0 atol = _CA_TOL
    @test e.length_max_m ≈ S0 + travel atol = _CA_TOL
    e = err(S0 + travel + 1e-6)
    @test e isa ConnectorJointError && e.kind === :joint_out_of_travel
    # A short straight: the lane change at R = 0.5 m, close to R* = 0.558 m.
    Rb = 0.5
    lb = _ca_lane_change(0.83, 0.37, Rb)
    @test lb.L < 4Rb * sin(π / 6)
    e = try
        PG._build_arc_connector(lb.target, _CA_Z; min_bend_radius = Rb, joint_angle = π / 6)
        nothing
    catch x
        x
    end
    @test e isa ConnectorJointError && e.kind === :joint_does_not_fit
    # The widest joint that fits has sin φ = L/(4R) and adds 4R(φ − sin φ).
    @test e.length_max_m ≈
          2Rb * lb.θ + lb.L + 4Rb * (asin(lb.L / 4Rb) - lb.L / 4Rb) atol = _CA_TOL
    @test_throws ConnectorInfeasibleError PG._build_arc_connector(lc.target, _CA_Z;
                                                                  min_bend_radius = 0.6)
    c = PG._build_arc_connector(lc.target, _CA_Z; min_bend_radius = R, joint_angle = 0.3,
                                meta = [Nickname("lead-in")])
    compact = sprint(show, c)
    @test occursin("lead-in", compact)
    @test occursin(string("L=", round(PG.arc_length(c); sigdigits = 6), " m"), compact)
    @test occursin("R=0.11 m", compact)
    full = sprint(show, MIME("text/plain"), c)
    @test occursin("ArcConnector", full) && occursin("0.11", full)
end

# (D, h, R) lane changes, each laid in three planes about +z, whose straight is long
# enough that 90° bounds the joint, and whose straight is short enough that the joint's
# width bounds it at asin(L/4R).
const _CA_TOP_ANGLE = ((0.83, 0.37, 0.11), (1.7, 0.29, 0.13), (0.97, 0.13, 0.21),
                       (3.1, 0.7, 0.19), (2.3, 0.61, 0.07))
const _CA_TOP_WIDTH = ((0.71, 0.23, 0.17), (0.61, 0.17, 0.15))
const _CA_TOP_PLANES = (0.3, 0.7, 1.9)

# The lane change of (D, h, R) in the plane of +z and (cos a, sin a, 0), with the closed
# connector's length and straight, and the joint's range.
function _ca_top_case(D, h, R, a)
    Δ = h * [cos(a), sin(a), 0.0] + D * _CA_Z
    sol = PG._connector_solve(Δ, _CA_Z, _CA_Z, R)
    lo, hi, fit_limited = PG._connector_joint_range(sol.length, sol.L, R)
    return (Δ = Δ, L = sol.L, lo = lo, hi = hi, fit_limited = fit_limited)
end

@testset "connector segment: a length at the top of the joint's range" begin
    # T-GUARDRAIL: `length` equal to the top of the joint's range builds the connector
    # at its largest joint angle: 90°, or asin(L/4R) when the joint's width on the
    # straight bounds it. For 90°, hi − lo rounds to an ulp above the largest added
    # length 4R(π/2 − 1) in most of these cases, so this catches a joint-angle
    # inversion that does not return the end angle at the top of the range: it throws
    # there. Arc length, end point and angle use the closure budget (m, rad).
    for (cases, width_bound) in ((_CA_TOP_ANGLE, false), (_CA_TOP_WIDTH, true)),
        (D, h, R) in cases, a in _CA_TOP_PLANES
        k = _ca_top_case(D, h, R, a)
        @test k.fit_limited == width_bound
        c = PG._build_arc_connector(k.Δ, _CA_Z; min_bend_radius = R,
                                    joint_angle = π / 6, length = k.hi)
        @test PG.arc_length(c) ≈ k.hi atol = _CA_TOL
        @test c.joint_angle ≈ (width_bound ? asin(k.L / (4R)) : π / 2) atol = _CA_TOL
        @test _ca_end(c) ≈ k.Δ atol = _CA_TOL
        @test _ca_end_tangent(c) ≈ _CA_Z atol = _CA_TOL
    end
end

@testset "connector segment: the width of the length guard" begin
    # T-GUARDRAIL: a requested length within the guard of 1e-12 relative outside the
    # joint's range is taken as that end of the range; one 1e-10 relative outside is a
    # ConnectorJointError. Catches a guard widened past 1e-10, which would quietly
    # accept lengths the joint cannot give. 1e-10 is a guard, chosen between the 1e-12
    # guard and the 1e-9 closure budget.
    for (D, h, R) in (_CA_TOP_ANGLE[1], _CA_TOP_WIDTH[1]), a in _CA_TOP_PLANES
        k = _ca_top_case(D, h, R, a)
        build(S) = PG._build_arc_connector(k.Δ, _CA_Z; min_bend_radius = R,
                                           joint_angle = π / 6, length = S)
        for S in (k.hi * (1 + 1e-10), k.lo * (1 - 1e-10))
            err = try
                build(S)
                nothing
            catch e
                e
            end
            @test err isa ConnectorJointError
            @test err.length_m == S
        end
        top = build(nextfloat(k.hi))
        @test PG.arc_length(top) ≈ k.hi atol = _CA_TOL
        @test top.joint_angle ≈ (k.fit_limited ? asin(k.L / (4R)) : π / 2) atol =
              _CA_TOL
        bottom = build(prevfloat(k.lo))
        @test PG.arc_length(bottom) ≈ k.lo atol = _CA_TOL
        @test bottom.joint_angle == 0.0
        @test _ca_end(bottom) ≈ k.Δ atol = _CA_TOL
    end
end
