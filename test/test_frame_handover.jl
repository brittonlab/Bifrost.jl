using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em4, TEST_ARB_1em12

const PG = Bifrost.PathGeometry

# The construction frame a segment hands to the next one, whose `axis_angle` is measured
# from its normal N. Every segment but a connector hands over its own end frame; a
# connector hands over the construction frame at its entry, parallel-transported along it.
#
# The continuity probes compare the handed-over normal at x0 ± δ, δ = 1e-6, against
# TEST_ARB_1em4: a continuous handover moves by at most a few δ (the largest rate below
# is 2π rad per helix turn), a flip moves by O(1).

const _FH_δ = 1e-6

# Construction normal N, tangent T and transported e1 at the entry of a probe straight
# appended after `author!`, on a path starting at the origin along +x.
function _fh_handed(author!)
    pb = PathBuilder(; point = (0.0, 0.0, 0.0), outgoing_tangent = (1.0, 0.0, 0.0))
    author!(pb)
    straight!(pb; length = 1.0)
    ps = build(pb).seg[end]
    F = ps.placement_frame
    return (; N = F[:, 1], T = F[:, 3], e1 = ps.bishop_e1)
end

# Angle (rad) between unit vectors, accurate near 0 and π.
_fh_angle(a, b) = atan(norm(cross(a, b)), dot(a, b))

# Signed angle of the construction normal from the transported e1, about T, in (−π, π].
_fh_offset(f) = atan(dot(f.N, cross(f.T, f.e1)), dot(f.N, f.e1))
_fh_wrap(x) = rem2pi(x, RoundNearest)

# Jump of the handed-over normal across x0 under `author!(pb, x)`.
function _fh_jump(author!, x0; δ = _FH_δ)
    lo = _fh_handed(pb -> author!(pb, x0 - δ))
    hi = _fh_handed(pb -> author!(pb, x0 + δ))
    return _fh_angle(lo.N, hi.N)
end

@testset "frame handover: continuous in each segment's inputs" begin
    # T-GUARDRAIL: near each segment type's degenerate inputs, the handed-over normal
    # moves by O(δ). Would catch a normal formed from dT/ds, which flips where the
    # curvature passes through zero, or a branch on the sign of an input.
    φ = 0.7
    bend = (pb, θ) -> bend!(pb; radius = 0.3, angle = θ, axis_angle = φ)
    @testset "bend angle through $θ0" for θ0 in (π, 2π)
        @test _fh_jump(bend, θ0) < TEST_ARB_1em4
    end
    # A bend angle is positive, so the probe near 0 compares δ and 3δ.
    @test _fh_jump(bend, 2 * _FH_δ) < TEST_ARB_1em4
    @testset "helix pitch through 0 and large" begin
        helix = (pb, p) -> helix!(pb; radius = 0.05, pitch = p, turns = 2.3,
                                  axis_angle = φ)
        @test _fh_jump(helix, 0.0) < TEST_ARB_1em4
        @test _fh_jump(helix, 1e3) < TEST_ARB_1em4
        turns = (pb, n) -> helix!(pb; radius = 0.05, pitch = 0.02, turns = n,
                                  axis_angle = φ)
        @test _fh_jump(turns, 2.0) < TEST_ARB_1em4
    end
    @testset "catenary through a quarter turn, short, and nearly a half turn" begin
        # A catenary of parameter a and length L turns by 2·atan(L/2a): π/2 at L = 2a.
        cat_L = (pb, L) -> catenary!(pb; a = 0.3, length = L, axis_angle = φ)
        @test _fh_jump(cat_L, 0.6) < TEST_ARB_1em4
        @test _fh_jump(cat_L, 2 * _FH_δ) < TEST_ARB_1em4
        cat_a = (pb, a) -> catenary!(pb; a = a, length = 1e3, axis_angle = φ)
        @test _fh_jump(cat_a, 1e-3) < TEST_ARB_1em4
    end
    @testset "a zero-pitch helix hands over its bend's frame" begin
        b = _fh_handed(pb -> bend!(pb; radius = 0.05, angle = 2π * 2.3, axis_angle = φ))
        h = _fh_handed(pb -> helix!(pb; radius = 0.05, pitch = 0.0, turns = 2.3,
                                    axis_angle = φ))
        @test _fh_angle(b.N, h.N) < TEST_ARB_1em12
    end
end

@testset "frame handover: the construction normal off the transported e1" begin
    # T-GUARDRAIL: the angle each segment adds between the construction normal and the
    # transported e1, from its end frame against its parallel transport. A bend adds its
    # axis_angle φ, at any angle, however small; a helix adds φ + τ·L, with
    # τ·L = 2π·turns·h/√(R² + h²) and h = pitch/2π; a catenary adds φ + π, its normal
    # pointing to −n̂ at entry. A straight, a rotator and a connector add nothing. These
    # angles are what the meaning of the next segment's axis_angle would change by if
    # every segment handed over the transported frame.
    φ = 0.7
    offset(author!) = _fh_offset(_fh_handed(author!))
    @testset "bend, angle $θ" for θ in (1e-12, 1.0, 3π)
        @test _fh_wrap(offset(pb -> bend!(pb; radius = 0.3, angle = θ, axis_angle = φ)) -
                       φ) ≈ 0 atol = TEST_ARB_1em12
    end
    @testset "helix, pitch $p" for p in (0.0, 0.02, -1.0)
        R, n = 0.05, 2.3
        h = p / 2π
        τL = 2π * n * h / sqrt(R^2 + h^2)
        got = offset(pb -> helix!(pb; radius = R, pitch = p, turns = n, axis_angle = φ))
        @test _fh_wrap(got - φ - τL) ≈ 0 atol = TEST_ARB_1em12
    end
    @testset "catenary, length $L" for L in (1e-6, 1.0)
        got = offset(pb -> catenary!(pb; a = 0.3, length = L, axis_angle = φ))
        @test _fh_wrap(got - φ - π) ≈ 0 atol = TEST_ARB_1em12
    end
    # Each carries the bend's φ through unchanged.
    bend07!(pb) = bend!(pb; radius = 0.3, angle = 1.0, axis_angle = φ)
    J = JonesMatrix(ComplexF64[cos(0.3) -sin(0.3); sin(0.3) cos(0.3)])
    @testset "carried through $name" for (name, after!) in (
            ("a straight", pb -> straight!(pb; length = 0.4)),
            ("a rotator", pb -> rotator!(pb, J)),
            ("a connector", pb -> jumpto!(pb; point = (3.0, 2.0, 0.5),
                                          incoming_tangent = (1, 0, 0))))
        got = offset(pb -> (bend07!(pb); after!(pb)))
        @test _fh_wrap(got - φ) ≈ 0 atol = TEST_ARB_1em12
    end
end

@testset "frame handover: connectors hand over the transported frame" begin
    # T-GUARDRAIL: a lateral target offset through zero, in any direction, reverses the
    # connector's last arc; the handed-over normal stays put. The construction frame
    # enters the connector a bend's φ off the transported e1, so a connector that handed
    # over the transported e1 itself would also fail here.
    φ = 0.7
    lead!(pb) = bend!(pb; radius = 0.3, angle = 1.0, axis_angle = φ)
    # Straight ahead of the bend's end, 2 m on, arriving along its end tangent t, the
    # degenerate target; u and w span the plane ⟂ t.
    lead = build(lead!(PathBuilder(; point = (0.0, 0.0, 0.0),
                                   outgoing_tangent = (1.0, 0.0, 0.0))))
    s_end = arc_length(lead)
    p, t = position(lead, s_end), tangent(lead, s_end)
    u, w = bishop_e1(lead, s_end), bishop_e2(lead, s_end)
    @testset "jumpto!, lateral azimuth $α" for α in (0.0, 0.3, 1.9)
        jt = (pb, h) -> (lead!(pb);
                         jumpto!(pb; point = Tuple(p + 2t + h * (cos(α) * u +
                                                                  sin(α) * w)),
                                 incoming_tangent = Tuple(t)))
        @test _fh_jump(jt, 0.0) < TEST_ARB_1em4
        f = _fh_handed(pb -> jt(pb, 1e-3))
        @test _fh_wrap(_fh_offset(f) - φ) ≈ 0 atol = TEST_ARB_1em12
    end
    @testset "lab connector, lateral offset and the empty connector" begin
        # The lab connector, placed mid-path, after a straight along +x ending at
        # (1, 0, 0): a target straight ahead along +x at zero distance is the empty
        # connector, which carries the frame through.
        lab = p -> (pb -> (straight!(pb; length = 1.0);
                           PG._append_segment!(() -> PG._LabFrameConnectorSpec(0.25;
                                                                               point = p),
                                               pb)))
        @test _fh_jump((pb, h) -> lab((2.0, h, 0.0))(pb), 0.0) < TEST_ARB_1em4
        @test _fh_jump((pb, h) -> lab((2.0, 0.0, h))(pb), 0.0) < TEST_ARB_1em4
        empty = _fh_handed(lab((1.0, 0.0, 0.0)))
        ahead = _fh_handed(lab((1.0 + _FH_δ, 0.0, 0.0)))
        @test _fh_angle(ahead.N, empty.N) < TEST_ARB_1em4
    end
end
