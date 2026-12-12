using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING

# `jumpto!` and `labframe!` through the public API: authoring, `build`, `Fiber` and the
# fiber layer's strain of a connector.
#
# Accuracy requirement, inherited from the connector solve: a connector reproduces its
# target within 1e-9·|Δ| and its arrival tangent within 1e-9. Positions,
# lengths and angles compared below with closed forms use that budget (m, rad); the
# fixtures are well-conditioned and about a meter across, so the budget carries over at
# order one.

const _CAPI_TOL = 1e-9

# An awkward right-handed frame: the start tangent t0 and two unit directions ⟂ t0.
const _CAPI_T0 = normalize([0.83, -0.29, 0.47])
const _CAPI_U = normalize(cross(_CAPI_T0, [0.0, 0.0, 1.0]))
const _CAPI_W = cross(_CAPI_T0, _CAPI_U)
const _CAPI_P0 = [0.13, -0.41, 0.27]

# A builder at _CAPI_P0 heading along _CAPI_T0, with a first straight of length `Ls`.
function _capi_builder(Ls; meta = AbstractMeta[])
    pb = PathBuilder(; point = Tuple(_CAPI_P0), outgoing_tangent = Tuple(_CAPI_T0))
    straight!(pb; length = Ls, meta)
    return pb
end

# Lane change from the end of the first straight: start along t0, arrive along t0 at
# h·u + D·t0 from there. Opposite arcs about centres R·u and (h − R)·u + D·t0 from the
# start; the straight is their inner common tangent: q = hypot(D, h − 2R),
# L = √(q² − 4R²), and each arc turns θ = atan(h − 2R, D) + asin(2R/q). Arc length
# 2Rθ + L.
function _capi_lane_change(D, h, R)
    q = hypot(D, h - 2R)
    θ = atan(h - 2R, D) + asin(2R / q)
    L = sqrt(q^2 - 4R^2)
    return (θ = θ, L = L, length = 2R * θ + L)
end

# The added length of an expansion joint of angle φ: three arcs (+φ, −2φ, +φ) of radius
# R on a straight add 4R(φ − sin φ).
_capi_joint_length(φ, R) = 4R * (φ - sin(φ))

_capi_end(path) = position(path, arc_length(path))
_capi_end_tangent(path) = tangent(path, arc_length(path))

# The exception a call throws, or `nothing`.
function _capi_error(f)
    try
        f()
    catch err
        return err
    end
    return nothing
end

@testset "jumpto!: arc–straight–arc closed forms" begin
    Ls = 0.37

    @testset "lane change lands on its target with its length" begin
        # T-PHYSICS: the lane-change closed form above, in an awkward global frame, at a
        # radius that is not the default.
        R, D, h = 0.11, 0.83, 0.37
        lc = _capi_lane_change(D, h, R)
        pS = _CAPI_P0 + Ls * _CAPI_T0
        target = pS + D * _CAPI_T0 + h * _CAPI_U
        pb = _capi_builder(Ls)
        jumpto!(pb; point = Tuple(target), incoming_tangent = Tuple(_CAPI_T0),
                min_bend_radius = R)
        path = build(pb)
        @test arc_length(path) - Ls ≈ lc.length atol = _CAPI_TOL
        @test _capi_end(path) ≈ target atol = _CAPI_TOL
        @test _capi_end_tangent(path) ≈ _CAPI_T0 atol = _CAPI_TOL
        # The middle of the first arc lies on the circle of radius R about pS + R·u.
        α = 0.4 * lc.θ
        @test position(path, Ls + R * α) ≈
              pS + R * sin(α) * _CAPI_T0 + R * (1 - cos(α)) * _CAPI_U atol = _CAPI_TOL
        # T-PHYSICS: each arc has radius exactly `min_bend_radius`, the straight none;
        # == is a reproducibility pin on the radius.
        @test curvature(path, Ls + 0.5R * lc.θ) == 1 / R
        @test curvature(path, Ls + R * lc.θ + 0.5lc.L) == 0.0
        @test curvature(path, Ls + 1.5R * lc.θ + lc.L) == 1 / R
    end

    @testset "same-sense quarter turn at the default radius" begin
        # T-PHYSICS: start along t0, arrive along u at a·t0 + b·u from the start. Both
        # arcs turn toward u about centres R·u and (a − R)·t0 + b·u; the straight is
        # parallel to their line of centres, so the arc length is Rπ/2 + hypot(a − R,
        # b − R). R is the default 0.25 m, which the exact curvature pins.
        R, a, b = 0.25, 0.83, 0.61
        pS = _CAPI_P0 + Ls * _CAPI_T0
        target = pS + a * _CAPI_T0 + b * _CAPI_U
        pb = _capi_builder(Ls)
        jumpto!(pb; point = Tuple(target), incoming_tangent = Tuple(_CAPI_U))
        path = build(pb)
        @test arc_length(path) - Ls ≈ R * π / 2 + hypot(a - R, b - R) atol = _CAPI_TOL
        @test _capi_end(path) ≈ target atol = _CAPI_TOL
        @test _capi_end_tangent(path) ≈ _CAPI_U atol = _CAPI_TOL
        @test curvature(path, Ls + 0.01) == 1 / R
    end

    @testset "incoming_tangent = nothing arrives along its own straight" begin
        # With no arrival tangent the connector is one arc about the centre R·w from
        # its start, then the tangent line from the target (X, Y) in the (t0, w) plane
        # to that circle: q = hypot(X, Y − R), L = √(q² − R²), and the arc turns
        # θ = atan(Y − R, X) + asin(R/q). Default radius.
        R, X, Y = 0.25, 0.83, 0.37
        q = hypot(X, Y - R)
        θ = atan(Y - R, X) + asin(R / q)
        pS = _CAPI_P0 + Ls * _CAPI_T0
        target = pS + X * _CAPI_T0 + Y * _CAPI_W
        pb = _capi_builder(Ls)
        jumpto!(pb; point = Tuple(target))
        path = build(pb)
        s_end = arc_length(path)
        t_end = _capi_end_tangent(path)
        # T-PHYSICS: the closed form above.
        @test s_end - Ls ≈ R * θ + sqrt(q^2 - R^2) atol = _CAPI_TOL
        @test _capi_end(path) ≈ target atol = _CAPI_TOL
        @test t_end ≈ cos(θ) * _CAPI_T0 + sin(θ) * _CAPI_W atol = _CAPI_TOL
        # T-GUARDRAIL: it ends on its straight, arriving along the line from a point on
        # that straight to the target, not along the chord, which differs from it by
        # θ − atan(Y, X) = 0.027 rad here; the bound 1e-2 is a guard below that.
        @test curvature(path, s_end - 1e-3) == 0.0
        @test t_end ≈ normalize(target - position(path, s_end - 0.1)) atol = _CAPI_TOL
        @test norm(t_end - normalize(target - pS)) > 1e-2
    end
end

@testset "jumpto!: the frame after a connector" begin
    # T-GUARDRAIL: decision 6, the segment after a connector starts from the
    # connector's entry frame parallel-transported along it. Two lane changes of ±1 mm
    # turn by about 1e-3 rad, so the same bend after either ends within ~1e-3 of the
    # same bend after a plain straight. A frame taken from the arcs' own turning flips
    # with the sign of the offset and sends the two bends opposite ways, 2 apart. The
    # bound 1e-2 is a guard between the two, arbitrary, dominated by the 1e-3 turn.
    function after(stretch!)
        pb = PathBuilder(; point = (0.0, 0.0, 0.0), outgoing_tangent = (1.0, 0.0, 0.0))
        stretch!(pb)
        bend!(pb; radius = 0.3, angle = π / 2, axis_angle = 0.4)
        return _capi_end_tangent(build(pb))
    end
    up = after(pb -> jumpto!(pb; point = (2.0, 1e-3, 0.0), incoming_tangent = (1, 0, 0)))
    down = after(pb -> jumpto!(pb; point = (2.0, -1e-3, 0.0),
                                incoming_tangent = (1, 0, 0)))
    plain = after(pb -> straight!(pb; length = 2.0))
    @test norm(up - plain) < 1e-2
    @test norm(down - plain) < 1e-2
    @test norm(up - down) < 1e-2
end

@testset "jumpto!: authoring and infeasibility errors" begin
    target = Tuple(_CAPI_P0 + 0.9 * _CAPI_T0 + 0.3 * _CAPI_U)

    @testset "an infeasible connector throws a typed error" begin
        # T-GUARDRAIL: start along t0, arrive along u at a·(t0 + u): by the same-sense
        # construction the straight is √2·(a − R) long, so R* = a and the chord is √2·a.
        # At R > a the error names the segment and carries R*, the chord and the
        # shortest workable chord √2·R along the same line; R* is accurate to 1e-6
        # relative (`ConnectorInfeasibleError`).
        a, R = 0.29, 0.37
        pS = _CAPI_P0 + 0.5 * _CAPI_T0
        pb = _capi_builder(0.5)
        jumpto!(pb; point = Tuple(pS + a * (_CAPI_T0 + _CAPI_U)),
                incoming_tangent = Tuple(_CAPI_U), min_bend_radius = R)
        err = _capi_error(() -> build(pb))
        @test err isa BuildSiteError
        @test err.index == 2
        @test err.stage === :placement
        cause = err.cause
        @test cause isa ConnectorInfeasibleError
        @test cause.kind === :target_too_close
        @test cause.radius_m == R
        @test cause.chord_m ≈ √2 * a rtol = 1e-12   # guard: rounding of the chord
        @test cause.radius_max_m ≈ a rtol = 1e-6
        @test cause.chord_min_m ≈ √2 * R rtol = 1e-6
    end

    @testset "radius and joint angle are validated when authored" begin
        # T-GUARDRAIL: a connector always has a finite positive radius and a joint
        # angle in (0, π/2]; `target_length` is not a keyword.
        for r in (nothing, 0.0, -0.1, Inf, NaN)
            @test_throws ArgumentError jumpto!(_capi_builder(0.5); point = target,
                                               min_bend_radius = r)
        end
        for φ in (0.0, -0.2, π / 2 + 1e-9, NaN)
            @test_throws ArgumentError jumpto!(_capi_builder(0.5); point = target,
                                               joint_angle = φ)
        end
        @test jumpto!(_capi_builder(0.5); point = target, joint_angle = π / 2) isa
              PathBuilder
        @test_throws MethodError jumpto!(_capi_builder(0.5); point = target,
                                         target_length = 1.0)
        for r in (nothing, 0.0, -0.1, Inf)
            @test_throws ArgumentError labframe!(PathModel(); min_bend_radius = r)
        end
        for φ in (0.0, π / 2 + 1e-9)
            @test_throws ArgumentError labframe!(PathModel(); joint_angle = φ)
        end
    end
end

@testset "build: connector_lengths" begin
    R, D, h, Ls = 0.11, 0.83, 0.37, 0.37
    lc = _capi_lane_change(D, h, R)
    pS = _CAPI_P0 + Ls * _CAPI_T0
    target = pS + D * _CAPI_T0 + h * _CAPI_U
    φ0 = 0.41
    function builder()
        pb = _capi_builder(Ls)
        jumpto!(pb; point = Tuple(target), incoming_tangent = Tuple(_CAPI_T0),
                min_bend_radius = R, joint_angle = φ0)
        return pb
    end

    @testset "a nominal joint adds its closed-form length" begin
        # T-PHYSICS: a joint at the nominal angle φ0 adds 4R(φ0 − sin φ0) to the lane
        # change, which still lands on its target.
        path = build(builder(); connector_lengths = [nothing, :nominal])
        @test arc_length(path) - Ls ≈ lc.length + _capi_joint_length(φ0, R) atol =
              _CAPI_TOL
        @test _capi_end(path) ≈ target atol = _CAPI_TOL
        # T-GUARDRAIL: Python has no Symbol type, so the string "nominal" is the same.
        @test arc_length(build(builder(); connector_lengths = Any[nothing, "nominal"])) ==
              arc_length(path)
    end

    @testset "a requested length is held" begin
        # T-PHYSICS: a joint of angle φ makes the connector lc.length + 4R(φ − sin φ)
        # long, so asking for that length reproduces it, at the target.
        S = lc.length + _capi_joint_length(0.23, R)
        path = build(builder(); connector_lengths = [nothing, S])
        @test arc_length(path) - Ls ≈ S atol = _CAPI_TOL
        @test _capi_end(path) ≈ target atol = _CAPI_TOL
    end

    @testset "a length the joint cannot reach is a typed error" begin
        # T-GUARDRAIL: shorter than the connector with its joint closed, or longer than
        # the joint at 90°, throws ConnectorJointError with the joint's range.
        for (S, kind) in ((0.9 * lc.length, :joint_out_of_travel),
                          (lc.length + _capi_joint_length(π / 2, R) + 1e-3,
                           :joint_out_of_travel))
            err = _capi_error(() -> build(builder(); connector_lengths = [nothing, S]))
            @test err isa BuildSiteError
            @test err.cause isa ConnectorJointError
            @test err.cause.kind === kind
            @test err.cause.length_m == S
            @test err.cause.length_min_m ≈ lc.length atol = _CAPI_TOL
        end
    end

    @testset "invalid vectors are rejected" begin
        # T-GUARDRAIL: one entry per segment; an entry on a segment that is not a
        # connector, an unknown symbol, and a negative length are argument errors.
        @test_throws ArgumentError build(builder(); connector_lengths = [nothing])
        @test_throws ArgumentError build(builder(); connector_lengths = [:nominal, nothing])
        @test_throws ArgumentError build(builder(); connector_lengths = [nothing, :open])
        @test_throws ArgumentError build(builder(); connector_lengths = [nothing, "open"])
        @test_throws ArgumentError build(builder(); connector_lengths = [nothing, -1.0])
        @test_throws ArgumentError build(builder(); connector_lengths = [nothing, Inf])
    end
end

@testset "jumpto!: a connector with its own strain holds τ·L0" begin
    # T-PHYSICS: a `jumpto!` carrying its own :T_K keeps its glass. Its unstrained
    # length L0 is the lane change with its joint at the nominal angle φ0,
    # lc.length + 4R(φ0 − sin φ0), computed on the unstrained geometry. Strained, its
    # arc length is τ·L0 with τ = 1 + α·ΔT and α = cte(cladding, T_ref), its end stays
    # on the target, and its mechanical-twist turns, rate/τ over τ·L0, stay rate·L0.
    # The straight before it carries its own :T_K, so the connector's start moves too.
    R, D, h, Ls, φ0, rate = 0.11, 0.83, 0.37, 0.37, 0.47, 0.7
    T_ref = 280.0
    lc = _capi_lane_change(D, h, R)
    L0 = lc.length + _capi_joint_length(φ0, R)
    pS = _CAPI_P0 + Ls * _CAPI_T0
    target = pS + D * _CAPI_T0 + h * _CAPI_U
    xs = SMF28()
    α = cte(xs.cladding_material, T_ref)
    for ΔT in (-63.0, 17.0)   # cooling to 217 K and heating to 297 K
        pb = _capi_builder(Ls; meta = [MetaAdd(:T_K, 11.0)])
        jumpto!(pb; point = Tuple(target), incoming_tangent = Tuple(_CAPI_T0),
                min_bend_radius = R, joint_angle = φ0, twist = rate,
                meta = [MetaAdd(:T_K, ΔT)])
        f = Fiber(pb; cross_section = xs, T_ref_K = T_ref)
        τ = 1 + α * ΔT
        s0 = Ls * (1 + α * 11.0)
        s1 = arc_length(f.path)
        @test s1 - s0 ≈ τ * L0 atol = _CAPI_TOL
        @test _capi_end(f.path) ≈ target atol = _CAPI_TOL
        @test twist_phase(f.path, s1) - twist_phase(f.path, s0) ≈ rate * L0 atol =
              _CAPI_TOL
    end
end

@testset "labframe!: the lab connector on a PathModel" begin
    # T-GUARDRAIL: the connector ends at the lab point with tangent +x, and every joint
    # between its pieces, where the curvature jumps between 1/R and 0, is a fiber
    # breakpoint. The tolerance is the solve's closure budget at a chord of about 3 m.
    lab = (3.1, 1.2, -0.4)
    path = PathModel()
    straight!(path; length = 0.7)
    bend!(path; radius = 0.3, angle = 0.9, axis_angle = 0.35)
    labframe!(path; point = lab, min_bend_radius = 0.17)
    f = Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 280.0))
    @test _capi_end(f.path) ≈ collect(lab) atol = 3 * _CAPI_TOL
    @test _capi_end_tangent(f.path) ≈ [1.0, 0.0, 0.0] atol = _CAPI_TOL
    s_entry = 0.7 + 0.3 * 0.9
    joints = s_entry .+ breakpoints_interior(f.path.seg[3].segment)
    @test length(joints) >= 2
    bps = fiber_breakpoints(f)
    for s in joints
        @test any(b -> abs(b - s) <= _CAPI_TOL, bps)
        κ = sort([curvature(f.path, s - 1e-6), curvature(f.path, s + 1e-6)])
        @test κ ≈ [0.0, 1 / 0.17] atol = 1e-9   # guard: exact pieces, rounding only
    end
end

@testset "fiber_breakpoints: a PathBuilder fiber honors joints and resolution limits" begin
    # T-GUARDRAIL: the propagator never steps across a curvature jump or a resolution
    # limit. On a fiber built from a PathBuilder, each interior joint of a resolved
    # connector is a breakpoint, and a fiber without a connector adds to its segment
    # edges exactly the catenary's resolution limits.
    xs = SMF28()
    pb = _capi_builder(0.37)
    jumpto!(pb; point = Tuple(_CAPI_P0 + 1.2 * _CAPI_T0 + 0.37 * _CAPI_U),
            incoming_tangent = Tuple(_CAPI_T0), min_bend_radius = 0.11)
    straight!(pb; length = 0.2)
    f = Fiber(pb; cross_section = xs, T_ref_K = 280.0)
    joints = f.path.u0[2] .+ breakpoints_interior(f.path.seg[2].segment)
    @test length(joints) == 2
    bps = fiber_breakpoints(f)
    @test all(s -> s in bps, joints)
    @test issubset(breakpoints(f.path), bps)

    plain = _capi_builder(0.37)
    bend!(plain; radius = 0.2, angle = 0.8, axis_angle = 0.3)
    catenary!(plain; a = 0.3, length = 0.5)
    g = Fiber(plain; cross_section = xs, T_ref_K = 280.0)
    limits = g.path.u0[3] .+ breakpoints_resolution(g.path.seg[3].segment)
    @test !isempty(limits)
    @test fiber_breakpoints(g) == sort!(vcat(breakpoints(g.path), limits))
end

@testset "jumpto!: the fiber bend-radius floor on a connector" begin
    # T-GUARDRAIL: each arc of a connector has radius `min_bend_radius`, so a radius
    # below the 5 mm floor of a physical fiber fails in `solve` with
    # FiberBendRadiusError naming the connector, its radius and the limit; a radius at
    # or above the floor solves. Catches a floor that skips connectors.
    floor = 0.005
    function model(R)
        path = PathModel()
        straight!(path; length = 0.3)
        jumpto!(path; point = (0.6, 0.0004, 0.0003), incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = R)
        return FiberModel(path; cross_section = SMF28(), T_ref_K = 280.0)
    end
    err = _capi_error(() -> solve(model(0.0041)))
    @test err isa FiberBendRadiusError
    @test err.segment_index == 2
    @test err.radius_m == 0.0041
    @test err.limit_m == floor
    @test solve(model(floor)) isa Fiber
    @test solve(model(0.013)) isa Fiber
end

@testset "connectors: a target that coincides with the start" begin
    # T-GUARDRAIL: no connector leaves a point toward itself. `build` names the
    # connector and the placement stage, and the cause carries the catalogue kind; a
    # lab connector already at its point but heading elsewhere than +x is the same case.
    pb = PathBuilder(; point = (0.0, 0.0, 0.0), outgoing_tangent = (1.0, 0.0, 0.0))
    straight!(pb; length = 0.5)
    jumpto!(pb; point = (0.5, 0.0, 0.0), incoming_tangent = (0.0, 1.0, 0.0))
    err = _capi_error(() -> build(pb))
    @test err isa BuildSiteError
    @test err.index == 2
    @test err.stage === :placement
    @test err.cause isa ConnectorInfeasibleError
    @test err.cause.kind === :target_coincides_with_start

    function lab_model(point)
        path = PathModel()
        straight!(path; length = 0.5)
        bend!(path; radius = 0.3, angle = 0.9, axis_angle = 0.35)
        point === nothing || labframe!(path; point)
        return FiberModel(path; cross_section = SMF28(), T_ref_K = 280.0)
    end
    before = Fiber(lab_model(nothing))
    port = Tuple(position(before.path, before.s_end))
    err = _capi_error(() -> Fiber(lab_model(port)))
    @test err isa BuildSiteError
    @test err.index == 3
    @test err.stage === :placement
    @test err.cause isa ConnectorInfeasibleError
    @test err.cause.kind === :target_coincides_with_start
end

@testset "jumpto!: meta and twist are carried onto the connector" begin
    # T-GUARDRAIL: `build` carries the authored meta and the mechanical-twist rate onto
    # the resolved connector, so its total twist is rate × arc length. Catches a
    # resolution that drops either. The twist tolerance is a guard on rounding.
    rate = 0.37
    meta = AbstractMeta[Nickname("lead-out"), MetaAdd(:T_K, 5.0)]
    pb = _capi_builder(0.37)
    jumpto!(pb; point = Tuple(_CAPI_P0 + 1.3 * _CAPI_T0 + 0.29 * _CAPI_U),
            incoming_tangent = Tuple(_CAPI_T0), twist = rate, meta)
    path = build(pb)
    connector = path.seg[2].segment
    @test segment_meta(connector) == meta
    @test segment_nickname(connector) == "lead-out"
    s0, s1 = path.u0[2], arc_length(path)
    @test twist_rate(path, s0 + 0.3 * (s1 - s0)) == rate
    @test twist_phase(path, s1) - twist_phase(path, s0) ≈ rate * (s1 - s0) atol = 1e-12
end

@testset "jumpto!: upstream field meta moves the connector's start, not its target" begin
    # T-GUARDRAIL: `MetaAdd(:radius, δ)` on a bend before a connector changes where the
    # connector starts; the connector still lands on its global target with its arrival
    # tangent, at another length. Catches field meta that does not reach placement, or a
    # connector that follows its start instead of its target.
    target = _CAPI_P0 + 1.9 * _CAPI_T0 + 0.6 * _CAPI_U + 0.3 * _CAPI_W
    function built(meta)
        pb = _capi_builder(0.37)
        bend!(pb; radius = 0.2, angle = 0.6, axis_angle = 0.3, meta)
        jumpto!(pb; point = Tuple(target), incoming_tangent = Tuple(_CAPI_U))
        return build(pb)
    end
    plain = built(AbstractMeta[])
    moved = built(AbstractMeta[MetaAdd(:radius, 0.03)])
    @test moved.seg[2].segment.radius == 0.23
    @test norm(moved.seg[3].origin - plain.seg[3].origin) > 1e-3
    for path in (plain, moved)
        @test _capi_end(path) ≈ target atol = _CAPI_TOL
        @test _capi_end_tangent(path) ≈ _CAPI_U atol = _CAPI_TOL
    end
    @test abs(moved.L0[3] - plain.L0[3]) > 1e-3
end

# The default lab endpoint. The connector's target lies 10.2 m from its start, so the
# closure budget 1e-9·|Δ| is 1e-8 m (positions and lengths); arrival tangents keep 1e-9.
const _CAPI_LAB_TOL = 1e-9 * hypot(10.0, 2.0)

_capi_lab_fiber(path) = Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 280.0))
# Where the fiber ends before its last segment, the lab connector, begins.
_capi_pre_connector_end(f) = position(f.path, f.path.u0[end])

@testset "labframe!: the default endpoint is 10 m ahead and 2 m aside" begin
    # T-GUARDRAIL: without `point`, the lab connector ends at the fiber's pre-connector
    # end plus (10, 2, 0) m, arriving along +x, whatever direction the fiber ends in.
    # The offset is written as literal numbers, not through the default constant, so a
    # changed default fails here.
    along_x = PathModel()
    straight!(along_x; length = 1.37)
    straight!(along_x; length = 0.29, twist = 0.8)
    oblique = PathModel()
    straight!(oblique; length = 0.53)
    bend!(oblique; radius = 0.31, angle = 1.13, axis_angle = 0.7)
    helix!(oblique; radius = 0.08, pitch = 0.05, turns = 0.71, axis_angle = -0.9)
    for path in (along_x, oblique)
        labframe!(path)
        f = _capi_lab_fiber(path)
        @test _capi_end(f.path) ≈ _capi_pre_connector_end(f) + [10.0, 2.0, 0.0] atol =
              _CAPI_LAB_TOL
        @test _capi_end_tangent(f.path) ≈ [1.0, 0.0, 0.0] atol = _CAPI_TOL
    end
end

@testset "labframe!: the default endpoint is reachable from a fiber heading back" begin
    # T-GUARDRAIL: the 2 m sideways offset is why the default exists. A fiber that ends
    # heading along −x reaches the default lab point at the default radius, but a point
    # straight ahead in +x, 10 m on, lies directly behind its end: no connector
    # exists (`:target_behind_start`, largest workable radius 0). Catches a default that
    # puts the lab point on the fiber's own line.
    function heading_back()
        path = PathModel()
        straight!(path; length = 0.71)
        bend!(path; radius = 0.29, angle = π, axis_angle = 0.37)
        return path
    end
    open_fiber = _capi_lab_fiber(heading_back())
    open_end = _capi_end(open_fiber.path)
    @test _capi_end_tangent(open_fiber.path) ≈ [-1.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    path = heading_back()
    labframe!(path)
    f = _capi_lab_fiber(path)
    @test _capi_end(f.path) ≈ open_end + [10.0, 2.0, 0.0] atol = _CAPI_LAB_TOL
    @test _capi_end_tangent(f.path) ≈ [1.0, 0.0, 0.0] atol = _CAPI_TOL
    ahead = heading_back()
    labframe!(ahead; point = Tuple(open_end + [10.0, 0.0, 0.0]))
    err = _capi_error(() -> _capi_lab_fiber(ahead))
    @test err isa BuildSiteError
    @test err.cause isa ConnectorInfeasibleError
    @test err.cause.kind === :target_behind_start
    @test err.cause.radius_max_m == 0.0
end

@testset "labframe!: the default lab connector is a lane change (T-PHYSICS)" begin
    # T-PHYSICS: a fiber ending along +x reaches its default lab point, D = 10 m ahead
    # and h = 2 m aside, by the lane change of radius R = 0.25 m: arc length 2Rθ + L
    # with q = hypot(D, h − 2R), L = √(q² − 4R²), θ = atan(h − 2R, D) + asin(2R/q), and
    # each arc turns θ (its joints sit at Rθ from either end). θ inherits the length
    # budget divided by R.
    path = PathModel()
    straight!(path; length = 1.37)
    labframe!(path)
    f = _capi_lab_fiber(path)
    connector = f.path.seg[end].segment
    D, h, R = 10.0, 2.0, 0.25
    q = hypot(D, h - 2R)
    L = sqrt(q^2 - 4R^2)
    θ = atan(h - 2R, D) + asin(2R / q)
    S = arc_length(connector)
    @test S ≈ 2R * θ + L atol = _CAPI_LAB_TOL
    joints = breakpoints_interior(connector)
    @test length(joints) == 2
    @test joints[1] / R ≈ θ atol = _CAPI_LAB_TOL / R
    @test (S - joints[2]) / R ≈ θ atol = _CAPI_LAB_TOL / R
end
