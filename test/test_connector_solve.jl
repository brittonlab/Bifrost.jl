using Test
using LinearAlgebra
using Bifrost

const PG = Bifrost.PathGeometry

# The arc–straight–arc connector solve (src/geometry/path-geometry-connector-solve.jl).
#
# Accuracy requirement of the solve: walking the returned pieces from the origin
# reproduces the target within 1e-9·|Δ| and the arrival tangent within 1e-9. Every
# closure check below uses that budget. Angles and lengths compared with closed forms use
# the same 1e-9 (rad, m): the fixtures are well-conditioned (arcs far from half a turn,
# straights far from zero) with chords near 1 m, so the closure budget carries over to
# them at order one. The largest workable radius R* is documented to relative 1e-6 where
# it is at most 1e4·|Δ|.

const _CS_CLOSURE = 1e-9
const _CS_RSTAR_RTOL = 1e-6

# Rodrigues rotation matrix about the unit axis k by α (rad).
function _cs_rotation(k, α)
    K = [0.0 -k[3] k[2]; k[3] 0.0 -k[1]; -k[2] k[1] 0.0]
    return Matrix(1.0I, 3, 3) + sin(α) * K + (1 - cos(α)) * K * K
end

# A fixed, deliberately awkward orientation for the planar fixtures.
const _CS_Q = _cs_rotation(normalize([0.3, -0.7, 0.55]), 1.234)
const _CS_EX = _CS_Q[:, 1]
const _CS_EY = _CS_Q[:, 2]

# One arc of radius R from point p with tangent t, turning by θ toward the unit n ⟂ t:
# the radius vector from the centre p + R·n rotates rigidly about the binormal t × n.
function _cs_arc(p, t, n, θ, R)
    θ == 0 && return p, t
    Q = _cs_rotation(cross(t, n), θ)
    c = p + R * n
    return c + Q * (p - c), Q * t
end

# Walk a solution from the origin: arc, straight along the walked tangent, arc.
function _cs_walk(t0, sol, R)
    p, t = _cs_arc(zeros(3), collect(t0), sol.n1, sol.θ1, R)
    p = p + sol.L * t
    return _cs_arc(p, t, sol.n2, sol.θ2, R)
end

function _cs_closure_error(Δ, t0, t1, sol, R)
    p, t = _cs_walk(t0, sol, R)
    return norm(p - Δ) / norm(Δ), norm(t - t1)
end

_cs_closes(Δ, t0, t1, sol, R) =
    all(<=(_CS_CLOSURE), _cs_closure_error(Δ, t0, t1, sol, R))

# Fibonacci sphere: n deterministic, nearly uniform unit vectors.
_cs_sphere(n) = [(z = 1 - 2(i - 0.5) / n; ρ = sqrt(1 - z^2); φ = i * π * (3 - √5);
                  [ρ * cos(φ), ρ * sin(φ), z]) for i in 1:n]

_cs_kinds() = first.(PG._CONNECTOR_INFEASIBLE_KINDS)

@testset "connector solve: closed forms" begin
    R = 0.11

    @testset "lane change: opposite arcs" begin
        # T-PHYSICS: start +x at the origin, arrive +x at (D, h). The arcs turn opposite
        # ways about centres (0, R) and (D, h − R); the straight is their inner common
        # tangent: q = |C2 − C1| = hypot(D, h − 2R), L = √(q² − 4R²), and each arc turns
        # θ = atan(h − 2R, D) + asin(2R/q).
        D, h = 0.83, 0.37
        q = hypot(D, h - 2R)
        L = sqrt(q^2 - 4R^2)
        θ = atan(h - 2R, D) + asin(2R / q)
        Δ = D * _CS_EX + h * _CS_EY
        sol = PG._connector_solve(Δ, _CS_EX, _CS_EX, R)
        @test sol.θ1 ≈ θ atol = _CS_CLOSURE
        @test sol.θ2 ≈ θ atol = _CS_CLOSURE
        @test sol.L ≈ L atol = _CS_CLOSURE
        @test sol.length ≈ 2R * θ + L atol = _CS_CLOSURE
        @test sol.d ≈ cos(θ) * _CS_EX + sin(θ) * _CS_EY atol = _CS_CLOSURE
        @test sol.n1 ≈ _CS_EY atol = _CS_CLOSURE
        @test sol.n2 ≈ sin(θ) * _CS_EX - cos(θ) * _CS_EY atol = _CS_CLOSURE
        @test _cs_closes(Δ, _CS_EX, _CS_EX, sol, R)
    end

    @testset "same-sense quarter turn" begin
        # T-PHYSICS: start +x, arrive +y at (a, b). Both arcs turn left, about centres
        # (0, R) and (a − R, b); the straight is parallel to the line of centres:
        # α = atan(b − R, a − R), L = hypot(a − R, b − R), θ1 = α, θ2 = π/2 − α.
        a, b = 0.83, 0.61
        α = atan(b - R, a - R)
        Δ = a * _CS_EX + b * _CS_EY
        sol = PG._connector_solve(Δ, _CS_EX, _CS_EY, R)
        @test sol.θ1 ≈ α atol = _CS_CLOSURE
        @test sol.θ2 ≈ π / 2 - α atol = _CS_CLOSURE
        @test sol.L ≈ hypot(a - R, b - R) atol = _CS_CLOSURE
        @test sol.length ≈ R * π / 2 + hypot(a - R, b - R) atol = _CS_CLOSURE
        @test sol.n1 ≈ _CS_EY atol = _CS_CLOSURE
        @test sol.n2 ≈ -sin(α) * _CS_EX + cos(α) * _CS_EY atol = _CS_CLOSURE
        @test _cs_closes(Δ, _CS_EX, _CS_EY, sol, R)
    end

    @testset "one arc: tangent from the target to the circle" begin
        # T-PHYSICS: one arc about the centre (0, R), then the tangent line from the
        # target (X, Y) to that circle: q = hypot(X, Y − R), L = √(q² − R²), and the turn
        # θ = atan(Y − R, X) + asin(R/q) (mod 2π). The second case turns past a quarter.
        for (X, Y) in ((0.83, 0.37), (-0.29, 0.83))
            q = hypot(X, Y - R)
            θ = mod(atan(Y - R, X) + asin(R / q), 2π)
            L = sqrt(q^2 - R^2)
            Δ = X * _CS_EX + Y * _CS_EY
            sol = PG._connector_solve(Δ, _CS_EX, nothing, R)
            @test sol.θ1 ≈ θ atol = _CS_CLOSURE
            @test sol.L ≈ L atol = _CS_CLOSURE
            @test sol.length ≈ R * θ + L atol = _CS_CLOSURE
            @test sol.θ2 == 0
            @test sol.n2 == zeros(3)
            @test sol.n1 ≈ _CS_EY atol = _CS_CLOSURE
            p, t = _cs_walk(_CS_EX, sol, R)
            @test norm(p - Δ) <= _CS_CLOSURE * norm(Δ)
            @test t ≈ sol.d atol = _CS_CLOSURE
        end
    end

    @testset "one arc: largest workable radius" begin
        # T-PHYSICS: the one-arc turn grows with R. When twice the bearing ψ = atan(Y, X)
        # stays within the cap, the straight vanishes first, where the circle tangent to
        # t0 at the origin passes through the target: R* = (X² + Y²)/(2Y). Otherwise the
        # arc reaches the cap θc first, at the R solving
        # R·(sin θc, 1 − cos θc) + L·(cos θc, sin θc) = (X, Y).
        X, Y = 0.83, 0.37
        @test PG._connector_radius_max(X * _CS_EX + Y * _CS_EY, _CS_EX, nothing) ≈
              (X^2 + Y^2) / (2Y) rtol = _CS_RSTAR_RTOL
        X, Y = -0.29, 0.83
        θc = PG._CONNECTOR_ARC_ANGLE_MAX
        RL = [sin(θc) cos(θc); 1-cos(θc) sin(θc)] \ [X, Y]
        @test PG._connector_radius_max(X * _CS_EX + Y * _CS_EY, _CS_EX, nothing) ≈
              RL[1] rtol = _CS_RSTAR_RTOL
        b = PG._connector_branch(X * _CS_EX + Y * _CS_EY, _CS_EX, nothing, 1.01 * RL[1])
        @test b.kind === :no_room_to_turn
    end

    @testset "lane change with a vanishing straight" begin
        # T-PHYSICS: two opposite arcs of angle θ and no straight end at
        # (2R·sin θ, 2R(1 − cos θ)), at chord 4R·sin(θ/2). For that target the straight
        # shrinks to zero at the radius R* = chord/(4 sin(θ/2)).
        θ = 1.234
        Δ = 2R * sin(θ) * _CS_EX + 2R * (1 - cos(θ)) * _CS_EY
        chord = norm(Δ)
        Rstar = chord / (4 * sin(θ / 2))
        @test PG._connector_radius_max(Δ, _CS_EX, _CS_EX) ≈ Rstar rtol = _CS_RSTAR_RTOL
        b = PG._connector_branch(Δ, _CS_EX, _CS_EX, Rstar * (1 + 1e-4))
        @test !b.ok
        @test b.kind === :target_too_close
        @test b.radius_max ≈ Rstar rtol = _CS_RSTAR_RTOL
        b = PG._connector_branch(Δ, _CS_EX, _CS_EX, Rstar * (1 - 1e-4))
        @test b.ok
    end

    @testset "symmetric quarter turn: R* = chord/√2" begin
        # T-PHYSICS: start +x, arrive +y at (a, a). By the same-sense construction the
        # straight is L = √2·(a − R), so the connector exists iff chord = √2·a ≥ √2·R.
        a = 0.37
        Δ = a * (_CS_EX + _CS_EY)
        @test PG._connector_radius_max(Δ, _CS_EX, _CS_EY) ≈ norm(Δ) / √2 rtol =
              _CS_RSTAR_RTOL
        @test PG._connector_branch(Δ, _CS_EX, _CS_EY, 1.001a).kind === :target_too_close
        @test PG._connector_branch(Δ, _CS_EX, _CS_EY, 0.999a).ok
    end

    @testset "reversal: R* where the second arc reaches the cap" begin
        # T-PHYSICS: start +x, arrive −x at (D, h). Both arcs turn left, about centres
        # (0, R) and (D, h − R); the straight is parallel to (D, h − 2R), so
        # θ2 = π − atan(h − 2R, D). It reaches the cap θc at
        # R* = (h − D·tan(π − θc))/2, which is h/2 as the cap approaches half a turn.
        D, h = 0.83, 0.37
        θc = PG._CONNECTOR_ARC_ANGLE_MAX
        Rstar = (h - D * tan(π - θc)) / 2
        Δ = D * _CS_EX + h * _CS_EY
        @test PG._connector_radius_max(Δ, _CS_EX, -_CS_EX) ≈ Rstar rtol = _CS_RSTAR_RTOL
        b = PG._connector_branch(Δ, _CS_EX, -_CS_EX, 0.19)
        @test b.kind === :no_room_to_turn
        @test b.radius_max ≈ Rstar rtol = _CS_RSTAR_RTOL
    end

    @testset "the error carries chord·R/R*" begin
        # T-PHYSICS: for the symmetric quarter turn R* = chord/√2, so at radius R the
        # shortest workable chord along the same line is chord·R/R* = √2·R.
        a, Rbig = 0.29, 0.37
        Δ = a * (_CS_EX + _CS_EY)
        err = try
            PG._connector_solve(Δ, _CS_EX, _CS_EY, Rbig)
            nothing
        catch e
            e
        end
        @test err isa ConnectorInfeasibleError
        @test err.kind === :target_too_close
        @test err.radius_m == Rbig
        @test err.chord_m ≈ √2 * a rtol = 1e-15   # reproducibility pin on |Δ|
        @test err.radius_max_m ≈ a rtol = _CS_RSTAR_RTOL
        @test err.chord_min_m ≈ √2 * Rbig rtol = _CS_RSTAR_RTOL
        msg = sprint(showerror, err)
        @test occursin(string(round(err.radius_max_m, RoundDown; sigdigits = 4)), msg)
        @test occursin(string(round(err.chord_min_m, RoundUp; sigdigits = 4)), msg)
    end

    @testset "the printed advice works" begin
        # T-GUARDRAIL: retrying at the printed radius, or with the target moved to the
        # printed distance along the same line, gives a connector. Rounding to nearest
        # failed both here (radius 0.1235 m and distance 0.2828 m).
        Δ = 0.123456 * [1.0, 1.0, 0.0]
        t0, t1 = [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]
        R = 0.2
        err = try
            PG._connector_solve(Δ, t0, t1, R)
            nothing
        catch e
            e
        end
        msg = sprint(showerror, err)
        radius = parse(Float64, match(r"at most ([0-9.e-]+) m", msg)[1])
        distance = parse(Float64, match(r"at least ([0-9.e-]+) m", msg)[1])
        @test PG._connector_branch(Δ, t0, t1, radius).ok
        @test PG._connector_branch(distance * normalize(Δ), t0, t1, R).ok
    end
end

@testset "connector solve: expansion joint" begin
    # T-PHYSICS: three arcs (+φ, −2φ, +φ) of radius R built by rigid rotations. Their arc
    # length is 4Rφ; they advance 4R·sin φ along the straight and end parallel to it; the
    # farthest point, halfway through the middle arc, lies 2R(1 − cos φ) to the side.
    R = 0.11
    for φ in (1e-3, 0.4321, π / 6, 1.2, π / 2)
        left(t) = cross(cross(_CS_EX, _CS_EY), t)   # in-plane normal, turning left
        p, t = _cs_arc(zeros(3), _CS_EX, left(_CS_EX), φ, R)
        pm, _ = _cs_arc(p, t, -left(t), φ, R)
        p, t = _cs_arc(p, t, -left(t), 2φ, R)
        p, t = _cs_arc(p, t, left(t), φ, R)
        extent = dot(p, _CS_EX)
        # Tolerances: arbitrary, dominated by the rounding of the four rigid rotations
        # of the walk (measured below 4e-15 m and 2e-14).
        walk = 1e-13
        @test norm(p - extent * _CS_EX) <= walk   # ends on the line of the straight
        @test t ≈ _CS_EX atol = walk              # and parallel to it
        @test PG._connector_joint_extent(φ, R) ≈ extent atol = walk
        @test PG._connector_joint_length(φ, R) ≈ 4R * φ - extent atol = walk
        @test dot(pm, _CS_EY) ≈ 2R * (1 - cos(φ)) atol = walk
        # Guard: the inverse recovers φ to near machine precision.
        δ = PG._connector_joint_length(φ, R)
        @test PG._connector_joint_angle(δ, R) ≈ φ rtol = 1e-12
    end
    # T-PHYSICS: the small-angle form φ³/6 − φ⁵/120 of φ − sin φ, at an angle where the
    # closed form cancels to 1e-7 relative. The 1e-15 is a reproducibility pin.
    φ = 1e-4
    @test PG._connector_joint_length(φ, R) ≈ 4R * (φ^3 / 6 - φ^5 / 120) rtol = 1e-15
    @test PG._connector_joint_angle(0.0, R) == 0.0
end

@testset "connector solve: expansion joint limits" begin
    # T-GUARDRAIL: the joint's range and the kind of its error.
    R = 0.11
    δmax = PG._connector_joint_length(π / 2, R)
    @test_throws ArgumentError PG._connector_joint_angle(-1e-12, R)
    @test_throws ArgumentError PG._connector_joint_angle(δmax * (1 + 1e-12), R)
    @test_throws ArgumentError PG._connector_joint_angle(1e-3, 0.0)
    @test_throws ArgumentError PG._connector_joint_length(-0.1, R)
    @test_throws ArgumentError PG._connector_joint_extent(-0.1, R)
    @test_throws ArgumentError PG._connector_joint_range(1.0, -0.1, R)
    @test_throws ArgumentError PG._connector_joint_range(-1.0, 0.1, R)
    # A long straight: the 90° angle bounds the joint.
    lo, hi, fit = PG._connector_joint_range(1.7, 0.83, R)
    @test (lo, hi, fit) == (1.7, 1.7 + δmax, false)
    @test PG._connector_joint_error(1.75, 1.7, 0.83, R) === nothing
    e = PG._connector_joint_error(1.7 + δmax + 1e-9, 1.7, 0.83, R)
    @test e isa ConnectorJointError && e.kind === :joint_out_of_travel
    e = PG._connector_joint_error(1.7 - 1e-9, 1.7, 0.83, R)
    @test e.kind === :joint_out_of_travel && e.length_min_m == 1.7
    # A short straight: the joint's width bounds it, at sin φ = L/(4R).
    lo, hi, fit = PG._connector_joint_range(1.7, 0.29, R)
    @test fit
    @test hi ≈ 1.7 + 4R * (asin(0.29 / 4R) - 0.29 / 4R) rtol = 1e-15  # reproducibility pin
    e = PG._connector_joint_error(hi + 1e-9, 1.7, 0.29, R)
    @test e.kind === :joint_does_not_fit && e.length_max_m == hi && e.radius_m == R
    @test occursin("does not fit", sprint(showerror, e))
    @test_throws ArgumentError ConnectorJointError(:joint_too_wide, 1.0, 0.9, 1.1, R)
end

@testset "connector solve: closure on a 3-D grid" begin
    # T-GUARDRAIL: every solution walks back to Δ and t1 within the accuracy requirement;
    # the straight runs along d; every failure names a kind from the catalogue other than
    # :no_solution, and R* brackets the radius at which the connector ends.
    t0 = _CS_Q * normalize([0.2, 0.9, -0.4])
    chord = 0.83
    dirs = _cs_sphere(26)
    counts = Dict{Symbol,Int}()
    for R in (0.0107, 0.137, 0.53), u in dirs, v in dirs
        Δ = chord * u
        b = PG._connector_branch(Δ, t0, v, R)
        counts[b.kind] = get(counts, b.kind, 0) + 1
        if b.ok
            ep, et = _cs_closure_error(Δ, t0, v, b, R)
            @test ep <= _CS_CLOSURE && et <= _CS_CLOSURE
            @test b.L >= 0 && max(b.θ1, b.θ2) <= PG._CONNECTOR_ARC_ANGLE_MAX
            @test _cs_arc(zeros(3), t0, b.n1, b.θ1, R)[2] ≈ b.d atol = _CS_CLOSURE
        else
            @test b.kind in _cs_kinds()[1:5]
            @test b.radius_max < R
        end
    end
    @test get(counts, :ok, 0) > 0
    @test get(counts, :no_room_to_turn, 0) > 0
    @test get(counts, :target_too_close, 0) > 0
    @test !haskey(counts, :no_solution)
    # R* is where the connector ends: it exists just below, and not just above.
    for (u, v) in ((dirs[3], dirs[17]), (dirs[11], dirs[2]), (dirs[20], dirs[25]),
                   (dirs[7], dirs[9]))
        Rs = PG._connector_radius_max(chord * u, t0, v)
        @test PG._connector_branch(chord * u, t0, v, Rs * (1 - 1e-5)).ok
        @test !PG._connector_branch(chord * u, t0, v, Rs * (1 + 1e-5)).ok
    end
end

@testset "connector solve: how the connector ends" begin
    # T-GUARDRAIL: an arc that reaches the cap in 3-D ends the connector as
    # :no_room_to_turn, also where the continuation stalls just short of the cap (this
    # case ends 7e-7 rad short of it). Catches a reason read from a rejected step whose
    # corrector left the solution: that step crosses L = 0 here, and would report
    # :target_too_close. Across three start tangents and a 30 × 30 grid of target
    # bearings and arrival tangents, no end is :no_solution.
    u = normalize([0.9372145170729813, -0.07764630698016696, -0.34])
    b = PG._connector_branch(0.83 * u, [0.0, 0.0, 1.0], u, 0.3)
    @test b.kind === :no_room_to_turn
    @test b.radius_max ≈ 0.29344 rtol = 1e-4   # arbitrary, dominated by the 5 digits
    dirs = _cs_sphere(30)
    kinds = Set{Symbol}()
    for t0 in ([0.0, 0.0, 1.0], normalize([0.3, 0.4, 0.5]), normalize([-0.7, 0.2, 0.1])),
        u in dirs, v in dirs
        push!(kinds, PG._connector_branch(0.83 * u, t0, v, 0.3).kind)
    end
    @test :no_room_to_turn in kinds && :target_too_close in kinds && :ok in kinds
    @test kinds ⊆ Set((:ok, _cs_kinds()[1:5]...))
end

@testset "connector solve: scale invariance" begin
    # T-GUARDRAIL: the solve's tolerances are relative to the chord, so the same geometry
    # at chords of 1e-6 m, 1 m and 1e4 m gives the same angles, the same L/chord, and the
    # same R*/chord. Tolerance: the closure requirement, 1e-9, carried to angles and
    # L/chord for this well-conditioned case; R* to its documented 1e-6.
    Δ0 = normalize([0.37, 0.1, 0.83])
    t0 = [0.0, 0.0, 1.0]
    t1 = normalize([0.3, 0.5, 0.2])
    ref = PG._connector_solve(Δ0, t0, t1, 0.21)
    Rs = PG._connector_radius_max(Δ0, t0, t1)
    for c in (1e-6, 1e4)
        s = PG._connector_solve(c * Δ0, t0, t1, 0.21c)
        @test s.θ1 ≈ ref.θ1 atol = _CS_CLOSURE
        @test s.θ2 ≈ ref.θ2 atol = _CS_CLOSURE
        @test s.L / c ≈ ref.L atol = _CS_CLOSURE
        @test PG._connector_radius_max(c * Δ0, t0, t1) / c ≈ Rs rtol = _CS_RSTAR_RTOL
    end
end

@testset "connector solve: near half a turn" begin
    # T-GUARDRAIL: target behind the start, arrive −x. The first arc turns
    # π − atan((h − 2R)/X), set here to 1e-5 and to 3e-6 rad short of half a turn, in an
    # awkward 3-D orientation. The solution still closes within the requirement.
    X, h = 0.29, 0.37
    for gap in (1e-5, 3e-6)
        R = (h - X * tan(gap)) / 2
        Δ = -X * _CS_EX + h * _CS_EY
        sol = PG._connector_solve(Δ, _CS_EX, -_CS_EX, R)
        @test π - sol.θ1 < 1e-4
        @test π - sol.θ1 ≈ gap rtol = 1e-3   # arbitrary, dominated by cap conditioning
        @test _cs_closes(Δ, _CS_EX, -_CS_EX, sol, R)
    end
end

@testset "connector solve: symmetries" begin
    # T-GUARDRAIL: rotating the inputs rotates the solution; traversing the connector
    # backwards (start at the target along −t1, arrive along −t0) swaps the arcs and
    # keeps the length. Tolerance: the closure requirement, carried to these
    # well-conditioned cases.
    cases = (([0.83, 0.37, 0.21], [1.0, 0.0, 0.0], normalize([0.3, 0.5, -0.2]), 0.11),
             ([-0.29, 0.61, -0.43], normalize([0.1, 0.7, 0.2]), normalize([-0.6, 0.1, 0.5]),
              0.07),
             ([0.5, -0.9, 0.3], normalize([-0.2, -0.3, 0.9]), normalize([0.9, 0.1, -0.1]),
              0.23))
    for (Δ, t0, t1, R) in cases
        s = PG._connector_solve(Δ, t0, t1, R)
        q = PG._connector_solve(_CS_Q * Δ, _CS_Q * t0, _CS_Q * t1, R)
        @test q.length ≈ s.length atol = _CS_CLOSURE
        @test q.θ1 ≈ s.θ1 atol = _CS_CLOSURE
        @test q.θ2 ≈ s.θ2 atol = _CS_CLOSURE
        @test q.d ≈ _CS_Q * s.d atol = _CS_CLOSURE
        r = PG._connector_solve(-Δ, -t1, -t0, R)
        @test r.length ≈ s.length atol = _CS_CLOSURE
        @test r.θ1 ≈ s.θ2 atol = _CS_CLOSURE
        @test r.θ2 ≈ s.θ1 atol = _CS_CLOSURE
        @test r.d ≈ -s.d atol = _CS_CLOSURE
    end
end

# Independent enumeration of short-way connectors at one radius, by multi-start Newton in
# the corner distances a = R·tan(θ1/2), b = R·tan(θ2/2): the corners are V1 = a·t0 and
# V2 = Δ − b·t1, the straight lies along w = V2 − V1, and a, b must reproduce the angles
# that w makes with t0 and t1. Returns the distinct solutions that close, with L ≥ 0 and
# both arcs within the cap, as (a, b, length), with length = R(θ1 + θ2) + L.
function _cs_short_way(Δ, t0, t1, R)
    tanhalf(u, w) = (c = dot(u, w) / norm(w); sqrt(max(0.0, 1 - c) / (1 + c)))
    G(x) = (w = Δ - x[1] * t0 - x[2] * t1;
            [x[1] - R * tanhalf(t0, w), x[2] - R * tanhalf(t1, w)])
    chord = norm(Δ)
    found = @NamedTuple{a::Float64, b::Float64, length::Float64}[]
    for dir in _cs_sphere(120), scale in (1.0, 0.5)
        x = scale * R * [tanhalf(t0, dir), tanhalf(t1, dir)]
        all(isfinite, x) || continue
        g = G(x)
        for _ in 1:60
            norm(g) <= 1e-13 * chord && break
            hs = 1e-7 * chord
            J = hcat((G(x + [hs, 0]) - G(x - [hs, 0])) / 2hs,
                     (G(x + [0, hs]) - G(x - [0, hs])) / 2hs)
            δ = J \ g
            all(isfinite, δ) || break
            λ = 1.0
            while λ > 1e-6
                xn = x - λ * δ
                gn = G(xn)
                if all(isfinite, gn) && norm(gn) < norm(g)
                    x, g = xn, gn
                    break
                end
                λ /= 2
            end
            λ > 1e-6 || break
        end
        norm(g) <= 1e-10 * chord || continue
        w = Δ - x[1] * t0 - x[2] * t1
        L = norm(w) - x[1] - x[2]
        θ1, θ2 = 2atan(x[1] / R), 2atan(x[2] / R)
        (x[1] >= 0 && x[2] >= 0 && L >= 0 &&
         max(θ1, θ2) <= PG._CONNECTOR_ARC_ANGLE_MAX) || continue
        any(s -> hypot(s.a - x[1], s.b - x[2]) <= 1e-8 * chord, found) ||
            push!(found, (a = x[1], b = x[2], length = R * (θ1 + θ2) + L))
    end
    return found
end

@testset "connector solve: the shortest short-way connector" begin
    # T-GUARDRAIL: an independent multi-start enumeration of short-way connectors finds
    # the connector reached by continuation, and none shorter. Corner distances diverge
    # at a half turn, so geometries with an arc beyond 3 rad are left to the closure
    # tests.
    t0 = normalize([0.2, 0.9, -0.4])
    chord = 0.83
    dirs = _cs_sphere(10)
    nchecked = 0
    for R in (0.137, 0.29), u in dirs, v in dirs
        Δ = chord * u
        b = PG._connector_branch(Δ, t0, v, R)
        (b.ok && max(b.θ1, b.θ2) < 3.0) || continue
        lengths = [s.length for s in _cs_short_way(Δ, t0, v, R)]
        nchecked += 1
        @test any(S -> abs(S - b.length) <= 1e-8 * chord, lengths)
        @test b.length <= minimum(lengths) + _CS_CLOSURE * chord
    end
    @test nchecked >= 100
end

@testset "connector solve: one short-way connector" begin
    # T-GUARDRAIL: the premise the solve rests on. Its steps are held to nothing but the
    # admissible set (L ≥ 0, both arcs within the cap), so it returns whichever
    # admissible solution its corrector reaches; that is the connector only if there is
    # no other. The independent enumeration finds exactly one admissible solution at
    # each radius where the connector exists, and none at 1.05 and 2 times the largest
    # workable radius R*. Catches a geometry with a second short-way connector, which
    # the solve could return in place of the one that grows from R = 0, and a connector
    # that exists beyond R*. The enumeration cannot find an arc near half a turn (see
    # above), so cases with an arc beyond 3 rad are skipped below R*, and above R* the
    # check is strongest where the connector ends by its straight vanishing.
    t0 = normalize([0.2, 0.9, -0.4])
    chord = 0.83
    dirs = _cs_sphere(10)
    nbelow = nabove = 0
    for u in dirs, v in dirs
        Δ = chord * u
        for R in (0.137, 0.29)
            b = PG._connector_branch(Δ, t0, v, R)
            (b.ok && max(b.θ1, b.θ2) < 3.0) || continue
            nbelow += 1
            @test length(_cs_short_way(Δ, t0, v, R)) == 1
        end
        Rs = PG._connector_radius_max(Δ, t0, v)
        (0 < Rs < 10 * chord) || continue
        for f in (1.05, 2.0)
            nabove += 1
            @test isempty(_cs_short_way(Δ, t0, v, f * Rs))
        end
    end
    @test nbelow >= 100 && nabove >= 100
end

@testset "connector solve: degenerate targets" begin
    # T-GUARDRAIL: the named degenerate cases produce their named kinds and R* = 0, and
    # each kind's message is plain text naming what would work.
    t0 = normalize([0.2, 0.9, -0.4])
    t1 = normalize([0.6, -0.1, 0.3])
    lateral = normalize(cross(t0, t1))
    for t in (t1, nothing)
        @test PG._connector_branch(1e-13 * t1, t0, t, 0.11).kind ===
              :target_coincides_with_start
        @test PG._connector_branch(-0.83 * t0, t0, t, 0.11).kind === :target_behind_start
        @test PG._connector_branch(-0.83 * t0 + 1e-8 * lateral, t0, t, 0.11).kind ===
              :target_behind_start   # within the cap of directly behind
        @test PG._connector_radius_max(-0.83 * t0, t0, t) == 0.0
    end
    Δ = 0.83 * normalize([0.4, 0.4, 0.1])
    b = PG._connector_branch(Δ, t0, -normalize(Δ), 0.11)
    @test b.kind === :arrival_faces_start && b.radius_max == 0.0
    @test PG._connector_radius_max(0.83 * t0, t0, t0) == Inf
    @test PG._connector_radius_max(0.83 * t0, t0, nothing) == Inf
    for kind in _cs_kinds()
        e = ConnectorInfeasibleError(kind, 0.11, 0.83, 0.05, 1.826)
        msg = sprint(showerror, e)
        @test startswith(msg, "ConnectorInfeasibleError: ")
        kind in (:no_room_to_turn, :target_too_close, :no_solution) &&
            @test occursin("Use a radius of at most 0.05 m", msg) &&
                  occursin("at least 1.826 m away", msg)
    end
    @test_throws ArgumentError ConnectorInfeasibleError(:too_far, 0.11, 0.83, 0.05, 1.8)
end

@testset "connector solve: input validation and determinism" begin
    # T-GUARDRAIL: invalid inputs throw ArgumentError; the same inputs give the same bits.
    Δ = [0.83, 0.37, 0.21]
    t0 = [1.0, 0.0, 0.0]
    t1 = normalize([0.3, 0.5, -0.2])
    for t in (t1, nothing)
        for R in (0.0, -0.11, Inf, NaN)
            @test_throws ArgumentError PG._connector_branch(Δ, t0, t, R)
        end
        @test_throws ArgumentError PG._connector_branch([0.83, NaN, 0.0], t0, t, 0.11)
        @test_throws ArgumentError PG._connector_branch([0.83, 0.37], t0, t, 0.11)
        @test_throws ArgumentError PG._connector_branch(Δ, (1 + 1e-8) * t0, t, 0.11)
    end
    @test_throws ArgumentError PG._connector_branch(Δ, t0, (1 - 1e-8) * t1, 0.11)
    @test PG._connector_branch(Δ, t0, (1 + 1e-10) * t1, 0.11).ok   # within 1e-9 of unit
    @test PG._connector_solve(Δ, t0, t1, 0.11) === PG._connector_solve(Δ, t0, t1, 0.11)
    @test PG._connector_radius_max(Δ, t0, t1) === PG._connector_radius_max(Δ, t0, t1)
end
