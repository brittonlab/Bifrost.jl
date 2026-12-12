using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING

const PG = Bifrost.PathGeometry

# Position and tangent jumps (m, rad) at every segment interface of a built path, inside
# connectors too. The end of a segment is read from its interior formula at its full arc
# length, the start of the next from its own placement: a segment whose drawn curve and
# handed-over frame disagree jumps here.
function _sc_interface_jumps(p::Path)
    jumps = Tuple{Float64,Float64}[]
    for k in firstindex(p.seg):lastindex(p.seg)-1
        a, b = p.seg[k], p.seg[k+1]
        L = PG.arc_length(a.segment)
        r_end = a.origin + a.placement_frame * PG.position_local(a.segment, L)
        t_end = a.placement_frame * PG.tangent_local(a.segment, L)
        t_start = b.placement_frame * PG.tangent_local(b.segment, 0.0)
        push!(jumps, (norm(r_end - b.origin),
                      atan(norm(cross(t_end, t_start)), dot(t_end, t_start))))
    end
    for ps in p.seg
        hasproperty(ps.segment, :path) &&
            append!(jumps, _sc_interface_jumps(ps.segment.path))
    end
    return jumps
end

# The path a straight leads into the segment `author!` appends, a straight leads out of,
# and `tail!` ends.
function _sc_path(author!, tail!)
    pm = PathModel()
    straight!(pm; length = 0.1)
    author!(pm)
    straight!(pm; length = 0.1)
    tail!(pm)
    return pm
end

_sc_build(pm::PathModel) = build(pm._builder)

const _SC_TAILS = (
    "nothing after" => pm -> pm,
    "then jumpto!" =>
        pm -> jumpto!(pm; point = (2.0, 1.5, 0.7), incoming_tangent = (0, 1, 0)),
    "then labframe!" => pm -> labframe!(pm; point = (3.0, -1.0, 0.5)),
)

const _SC_ROTATOR = JonesMatrix(ComplexF64[cos(0.3) -sin(0.3); sin(0.3) cos(0.3)])

# Signed and awkward inputs of every authored segment type.
const _SC_SEGMENTS = vcat(
    ["bend, angle $θ, radius $R" =>
         pm -> bend!(pm; radius = R, angle = θ, axis_angle = 0.7)
     for θ in (π / 2, 1e-12, 0.0, 2π, 3π, -π / 2, -1e-6, -3π)
     for R in (0.04, 1e3, -0.04, 0.0)],
    ["helix, turns $n, pitch $h, radius $R" =>
         pm -> helix!(pm; radius = R, pitch = h, turns = n, axis_angle = 0.7)
     for n in (2.3, 1e-9, -2.3, 0.0) for h in (0.02, -0.02, 0.0, 1e3)
     for R in (0.05, -0.05)],
    ["catenary, a $a, length $L" =>
         pm -> catenary!(pm; a = a, length = L, axis_angle = 0.7)
     for a in (0.3, 1e-3, -0.3) for L in (0.6, 1e-6, -0.6, 0.0)],
    ["straight, length $L" => pm -> straight!(pm; length = L)
     for L in (0.1, 1e-9, 0.0, -0.1)],
    ["rotator" => pm -> rotator!(pm, _SC_ROTATOR)],
)

@testset "segment interfaces: position and tangent continuous, or build throws" begin
    # T-GUARDRAIL: at every segment interface of a built path, inside connectors too, the
    # position and the tangent are continuous; an input that would break that is an error
    # at authoring or at build. The interior formula and the frame a segment hands over
    # agree in exact arithmetic, so a continuous interface jumps by rounding alone. Would
    # catch a bend of negative angle drawn as the arc of |angle| but handing over the
    # frame of the signed angle: at −π/2 and radius 0.04 m, the next segment starts
    # 0.08 m away, heading the opposite way.
    @testset "$name, $tail" for (name, author!) in _SC_SEGMENTS, (tail, tail!) in _SC_TAILS
        path = try
            _sc_build(_sc_path(author!, tail!))
        catch e
            e isa Union{SegmentDomainError,BuildSiteError} || rethrow()
            nothing
        end
        path === nothing && continue
        jumps = _sc_interface_jumps(path)
        @test maximum(first, jumps) < TEST_GUARD_ROUNDING
        @test maximum(last, jumps) < TEST_GUARD_ROUNDING
        # A segment of negative arc length would join its neighbors and run backward.
        @test all(ps -> PG.arc_length(ps.segment) >= 0, path.seg)
    end
end

@testset "segment interfaces: valid inputs build" begin
    # T-GUARDRAIL: the sweep above passes vacuously if building always throws. Each of
    # these builds, so the sweep checks a built path of every segment type and tail.
    for author! in (pm -> bend!(pm; radius = 0.04, angle = π / 2, axis_angle = 0.7),
                    pm -> bend!(pm; radius = 0.04, angle = 1e-12),
                    pm -> helix!(pm; radius = 0.05, pitch = -0.02, turns = 2.3),
                    pm -> catenary!(pm; a = 0.3, length = 0.6),
                    pm -> rotator!(pm, _SC_ROTATOR)),
        (_, tail!) in _SC_TAILS

        @test _sc_build(_sc_path(author!, tail!)) isa Path
    end
end
