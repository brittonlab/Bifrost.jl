using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING

# Connectors in a strained fiber, through the public API. When any segment carries
# `:T_K` or `:tension` meta, every `jumpto!` and `labframe!` connector has an expansion
# joint, and its arc length is its arc length in the unstrained fiber, every joint at its
# nominal `joint_angle`, times its own strain factor: τ for a `jumpto!` carrying its own
# strain meta, 1 for every other connector.
#
# Accuracy requirement, inherited from the connector solve: a connector reproduces its
# target within 1e-9·|Δ| and its arrival tangent within 1e-9. Lengths and positions
# compared below with closed forms use that budget (m); the fixtures are a few meters
# across, so it carries over at order one. A joint angle is compared within that length
# budget divided by the joint's added length per radian, 4R(1 − cos φ).

const _CSTR_TOL = 1e-9
_cstr_angle_tol(φ, R) = _CSTR_TOL / (4R * (1 - cos(φ)))

const _CSTR_XS = SMF28()
const _CSTR_TREF = 262.0   # K; every ΔT below keeps T within 205–300 K

# The added length of an expansion joint of angle φ: three arcs (+φ, −2φ, +φ) of radius
# R on a straight add 4R(φ − sin φ).
_cstr_joint_length(φ, R) = 4R * (φ - sin(φ))

# The joint angle φ ∈ [0, π/2] at which the joint adds δ, by bisection on
# 4R(φ − sin φ) = δ, which increases monotonically on that interval.
function _cstr_joint_angle(δ, R)
    g(φ) = _cstr_joint_length(φ, R) - δ
    (g(0.0) <= 0 <= g(π / 2)) || error("added length $δ m is out of the joint's travel")
    lo, hi = 0.0, π / 2
    for _ in 1:200
        mid = (lo + hi) / 2
        g(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

# Lane change of radius R: start along t0, arrive along t0 at h·u + D·t0 from the
# start. Opposite arcs about centres R·u and (h − R)·u + D·t0; the straight is their
# inner common tangent: q = hypot(D, h − 2R), L = √(q² − 4R²), and each arc turns
# θ = atan(h − 2R, D) + asin(2R/q). Arc length 2Rθ + L.
function _cstr_lane_change(D, h, R)
    q = hypot(D, h - 2R)
    return 2R * (atan(h - 2R, D) + asin(2R / q)) + sqrt(q^2 - 4R^2)
end

# The axial strain of a tension F: ε = F/(π b² Ē), b the cladding radius and
# Ē = E_clad + (a/b)²·(E_core − E_clad) the area-weighted Young's modulus at the reference
# temperature, a the core radius.
function _cstr_tension_strain(F)
    a, b = r_core(_CSTR_XS), r_cladding(_CSTR_XS)
    E₀ = youngs_modulus(_CSTR_XS.core_material, _CSTR_TREF)
    E₁ = youngs_modulus(_CSTR_XS.cladding_material, _CSTR_TREF)
    return F / (π * b^2 * (E₁ + (a / b)^2 * (E₀ - E₁)))
end

const _CSTR_ALPHA = cte(_CSTR_XS.cladding_material, _CSTR_TREF)

_cstr_fiber(path) = Fiber(FiberModel(path; cross_section = _CSTR_XS, T_ref_K = _CSTR_TREF))
_cstr_end(f) = position(f.path, f.s_end)
_cstr_connector(f, k) = f.path.seg[k].segment

# The exception a call throws, or `nothing`.
function _cstr_error(f)
    try
        f()
    catch err
        return err
    end
    return nothing
end

# A straight of length ℓ along +x carrying `meta`, then a lab connector to (ℓ + c, 0, 0),
# straight ahead. Its pieces are a straight with the joint in its middle.
function _cstr_straight_lab(ℓ, c, meta; φ0 = 0.43, R = 0.25)
    path = PathModel()
    straight!(path; length = ℓ, meta)
    labframe!(path; point = (ℓ + c, 0.0, 0.0), min_bend_radius = R, joint_angle = φ0)
    return _cstr_fiber(path)
end

@testset "labframe!: straight ahead after a strained straight" begin
    # T-PHYSICS: unstrained, the lab connector is the straight c with its joint at φ0,
    # L0 = c + 4R(φ0 − sin φ0). The straight before it strains by ε, ε = α·ΔT with
    # α = cte(cladding, T_ref), so its end moves to ℓ(1 + ε) and the chord is c − ℓε.
    # The connector keeps L0, so its joint angle φ solves
    # 4R(φ − sin φ) = 4R(φ0 − sin φ0) + ℓε. The middle arc of the joint is 2Rφ long,
    # between the second and third of the connector's interior breakpoints.
    ℓ, c, φ0, R = 0.737, 1.913, 0.43, 0.25
    L0 = c + _cstr_joint_length(φ0, R)
    for ΔT in (31.7, -53.9)   # heating to 293.7 K and cooling to 208.1 K
        ε = _CSTR_ALPHA * ΔT
        φ = _cstr_joint_angle(_cstr_joint_length(φ0, R) + ℓ * ε, R)
        f = _cstr_straight_lab(ℓ, c, [MetaAdd(:T_K, ΔT)]; φ0, R)
        connector = _cstr_connector(f, 2)
        b = breakpoints_interior(connector)
        @test f.path.L0[1] ≈ ℓ * (1 + ε) atol = _CSTR_TOL
        @test arc_length(connector) ≈ L0 atol = _CSTR_TOL
        @test _cstr_end(f) ≈ [ℓ + c, 0.0, 0.0] atol = _CSTR_TOL
        @test length(b) == 4
        @test (b[3] - b[2]) / 2R ≈ φ atol = _cstr_angle_tol(φ, R)
        @test connector.joint_angle ≈ φ atol = _cstr_angle_tol(φ, R)
        # Catches a fixture too gentle to tell the joint angle from φ0.
        @test abs(φ - φ0) > 100 * _cstr_angle_tol(φ, R)
    end
end

@testset "labframe!: straight ahead after a tensioned straight" begin
    # T-PHYSICS: as the case above, with the straight strained by a tension F instead:
    # ε = F/(π r² E) for the cladding radius r and Young's modulus E.
    ℓ, c, φ0, R, F = 1.219, 2.371, 0.61, 0.19, 3.7
    ε = _cstr_tension_strain(F)
    L0 = c + _cstr_joint_length(φ0, R)
    φ = _cstr_joint_angle(_cstr_joint_length(φ0, R) + ℓ * ε, R)
    f = _cstr_straight_lab(ℓ, c, [MetaAdd(:tension, F)]; φ0, R)
    connector = _cstr_connector(f, 2)
    b = breakpoints_interior(connector)
    @test f.path.L0[1] ≈ ℓ * (1 + ε) atol = _CSTR_TOL
    @test arc_length(connector) ≈ L0 atol = _CSTR_TOL
    @test _cstr_end(f) ≈ [ℓ + c, 0.0, 0.0] atol = _CSTR_TOL
    @test (b[3] - b[2]) / 2R ≈ φ atol = _cstr_angle_tol(φ, R)
    @test abs(φ - φ0) > 100 * _cstr_angle_tol(φ, R)
end

# An awkward lane-change direction ⟂ +x for the interior connectors below.
const _CSTR_U = normalize([0.0, 0.37, -0.83])

@testset "jumpto!: a connector without its own strain keeps its unstrained length" begin
    # T-PHYSICS: a straight ℓ along +x carrying :T_K, then a lane change to
    # (ℓ + D)·x̂ + h·u arriving along +x, with no strain meta of its own. Unstrained, it is
    # _cstr_lane_change(D, h, R) + 4R(φ0 − sin φ0) = L0 long. Strained, its start moves to
    # ℓ(1 + α·ΔT) and it keeps L0 while its end stays on the target; the straight after
    # it then starts there, along +x. Catches a connector that re-solves to the length
    # its strained chord requires, which differs from L0 by about ℓ·α·|ΔT|, 1.7e-5 m and
    # 2.8e-5 m here.
    ℓ, D, h, R, φ0, ℓ_after = 0.92, 1.37, 0.41, 0.23, 0.52, 0.66
    L0 = _cstr_lane_change(D, h, R) + _cstr_joint_length(φ0, R)
    target = [ℓ + D, 0.0, 0.0] + h * _CSTR_U
    for ΔT in (-57.0, 34.0)
        path = PathModel()
        straight!(path; length = ℓ, meta = [MetaAdd(:T_K, ΔT)])
        jumpto!(path; point = Tuple(target), incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = R, joint_angle = φ0)
        straight!(path; length = ℓ_after)
        f = _cstr_fiber(path)
        connector = _cstr_connector(f, 2)
        @test arc_length(connector) ≈ L0 atol = _CSTR_TOL
        @test f.path.seg[3].origin ≈ target atol = _CSTR_TOL
        @test _cstr_end(f) ≈ target + [ℓ_after, 0.0, 0.0] atol = _CSTR_TOL
        @test abs(ℓ * _CSTR_ALPHA * ΔT) > 1e3 * _CSTR_TOL
    end
end

@testset "jumpto!: a connector with its own :T_K after a tensioned segment" begin
    # T-PHYSICS: the lane change above, now carrying its own :T_K = ΔT, after a straight
    # strained by a tension F. Its unstrained length is L0 as above; strained, it is
    # τ·L0 with τ = 1 + α·ΔT, it lands on its target, and its mechanical-twist turns,
    # rate/τ over τ·L0, stay rate·L0.
    ℓ, D, h, R, φ0, F, rate = 0.92, 1.37, 0.41, 0.23, 0.52, 2.9, 1.3
    L0 = _cstr_lane_change(D, h, R) + _cstr_joint_length(φ0, R)
    target = [ℓ + D, 0.0, 0.0] + h * _CSTR_U
    for ΔT in (-61.0, 29.0)
        τ = 1 + _CSTR_ALPHA * ΔT
        path = PathModel()
        straight!(path; length = ℓ, meta = [MetaAdd(:tension, F)])
        jumpto!(path; point = Tuple(target), incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = R, joint_angle = φ0, twist = rate,
                meta = [MetaAdd(:T_K, ΔT)])
        f = _cstr_fiber(path)
        s0, s1 = f.path.u0[2], f.s_end
        @test s0 ≈ ℓ * (1 + _cstr_tension_strain(F)) atol = _CSTR_TOL
        @test s1 - s0 ≈ τ * L0 atol = _CSTR_TOL
        @test _cstr_end(f) ≈ target atol = _CSTR_TOL
        @test twist_phase(f.path, s1) - twist_phase(f.path, s0) ≈ rate * L0 atol =
              _CSTR_TOL
    end
end

# A fiber with two interior connectors and a lab connector; `metas[k]` is the meta of
# its k-th non-connector segment (four of them).
function _cstr_three_connectors(metas)
    path = PathModel()
    straight!(path; length = 0.83, meta = metas[1])
    jumpto!(path; point = (2.1, 0.37, -0.29), incoming_tangent = (0.8, 0.6, 0.0))
    bend!(path; radius = 0.31, angle = 0.7, axis_angle = 0.2, meta = metas[2])
    straight!(path; length = 0.57, meta = metas[3])
    jumpto!(path; point = (4.3, 1.9, 0.4), incoming_tangent = (0.6, 0.0, 0.8))
    straight!(path; length = 0.44, meta = metas[4])
    labframe!(path)
    return _cstr_fiber(path)
end

const _CSTR_CONNECTOR_ROWS = (2, 5, 7)

@testset "connectors: joints follow the presence of strain meta" begin
    # T-GUARDRAIL: with no :T_K or :tension anywhere, no connector has a joint. With one
    # strained segment, before every connector, between them, or after every interior
    # one, every connector has one, at its own nominal angle in the unstrained fiber.
    none = _cstr_three_connectors(fill(AbstractMeta[], 4))
    @test all(k -> _cstr_connector(none, k).joint_angle == 0.0, _CSTR_CONNECTOR_ROWS)
    for (where, meta) in ((1, MetaAdd(:T_K, 23.0)), (2, MetaAdd(:tension, 1.7)),
                          (4, MetaAdd(:T_K, -38.0)))
        metas = [k == where ? AbstractMeta[meta] : AbstractMeta[] for k in 1:4]
        f = _cstr_three_connectors(metas)
        @test all(k -> _cstr_connector(f, k).joint_angle > 0.1, _CSTR_CONNECTOR_ROWS)
    end
end

@testset "connectors: continuity of the fiber at zero strain" begin
    # T-GUARDRAIL: :T_K = 0.0 is present, so every connector has its joint, at its
    # nominal angle π/6 (the default). At ΔT = ±1e-6 K the only change in the fiber's
    # arc length is the strain of the bend, Rθ·α·ΔT ≈ 1e-13 m, and the probes, the
    # position and Bishop e1 halfway along the first connector and the position 0.2 m
    # into the straight after the second, move by no more than that strain; all are
    # compared within the closure budget. The arc length, the joint angles and the
    # probes catch a joint that appears or vanishes at zero: it moves the arc length by
    # 4R(π/6 − sin(π/6)) ≈ 0.024 m per connector, reshapes the connector, and shifts
    # every arc-length coordinate after it. The end frame is no detector, since the lab
    # point and its +x tangent fix it and a joint is planar with no net turning. The
    # same with :tension = 0.0 and F = ±1e-6 N, whose strain is F/(π r² E) ≈ 1.1e-9.
    R, Rθ = 0.25, 0.31 * 0.7
    for (symbol, δ, strain) in ((:T_K, 1e-6, _CSTR_ALPHA * 1e-6),
                                (:tension, 1e-6, _cstr_tension_strain(1e-6)))
        at(x) = _cstr_three_connectors(
            [AbstractMeta[], AbstractMeta[MetaAdd(symbol, x)], AbstractMeta[],
             AbstractMeta[]])
        zero_fiber = at(0.0)
        for k in _CSTR_CONNECTOR_ROWS
            @test _cstr_connector(zero_fiber, k).joint_angle ≈ π / 6 atol =
                  _cstr_angle_tol(π / 6, R)
        end
        s_inside = zero_fiber.path.u0[2] + zero_fiber.path.L0[2] / 2
        s_after = zero_fiber.path.u0[6] + 0.2
        inside0 = bishop_frame(zero_fiber.path, s_inside)
        after0 = position(zero_fiber.path, s_after)
        for sign in (-1, 1)
            f = at(sign * δ)
            @test f.s_end - zero_fiber.s_end ≈ sign * strain * Rθ atol = _CSTR_TOL
            inside = bishop_frame(f.path, s_inside)
            @test inside.position ≈ inside0.position atol = _CSTR_TOL
            @test inside.bishop_e1 ≈ inside0.bishop_e1 atol = _CSTR_TOL
            @test position(f.path, s_after) ≈ after0 atol = _CSTR_TOL
        end
    end
end

@testset "connectors: a joint that cannot hold its length is a typed error" begin
    # T-GUARDRAIL: the straight-ahead lab connector of the first testset. Each failure
    # is a BuildSiteError naming the connector (row 2) and the fiber it arose in: the
    # stage is :placement in the strained fiber and :placement_unstrained in the
    # unstrained one. Its cause is a ConnectorJointError carrying the length the
    # connector must have, its range from the joint closed to the joint at its widest,
    # and the radius.
    ℓ, c, R = 3.1, 1.913, 0.25
    function check(err, stage, kind, S, lo, hi)
        @test err isa BuildSiteError
        @test err.index == 2
        @test err.stage === stage
        @test err.cause isa ConnectorJointError
        @test err.cause.kind === kind
        @test err.cause.length_m ≈ S atol = _CSTR_TOL
        @test err.cause.length_min_m ≈ lo atol = _CSTR_TOL
        @test err.cause.length_max_m ≈ hi atol = _CSTR_TOL
        @test err.cause.radius_m == R
    end

    # Strong cooling with a small joint angle: the chord grows by ℓα|ΔT| ≈ 1.2e-4 m,
    # more than the joint's 4R(φ0 − sin φ0) ≈ 2.1e-5 m, so it would close past 0°.
    φ0, ΔT = 0.05, -71.0
    closed = c - ℓ * _CSTR_ALPHA * ΔT
    err = _cstr_error(() -> _cstr_straight_lab(ℓ, c, [MetaAdd(:T_K, ΔT)]; φ0, R))
    check(err, :placement, :joint_out_of_travel, c + _cstr_joint_length(φ0, R), closed,
          closed + _cstr_joint_length(π / 2, R))

    # Heating with the joint at 90°: the chord shrinks, so it would open past 90°.
    φ0, ΔT = π / 2, 15.3
    closed = c - ℓ * _CSTR_ALPHA * ΔT
    err = _cstr_error(() -> _cstr_straight_lab(ℓ, c, [MetaAdd(:T_K, ΔT)]; φ0, R))
    check(err, :placement, :joint_out_of_travel, c + _cstr_joint_length(φ0, R), closed,
          closed + _cstr_joint_length(π / 2, R))

    # A straight of c = 0.31 m cannot hold a joint 4R·sin φ0 = 0.5 m wide. This fails in
    # the unstrained build already; its widest joint fills the straight, at
    # φ = asin(c/4R).
    φ0, c = π / 6, 0.31
    err = _cstr_error(() -> _cstr_straight_lab(ℓ, c, [MetaAdd(:T_K, 12.0)]; φ0, R))
    check(err, :placement_unstrained, :joint_does_not_fit, c + _cstr_joint_length(φ0, R),
          c, c + _cstr_joint_length(asin(c / 4R), R))
end

@testset "connectors: a joint failure names an interior connector" begin
    # T-GUARDRAIL: the unstrained build attributes a joint that does not fit to the
    # connector that holds it, here row 3 after a bend, not to the strained segment
    # (row 1) or the lab connector. The connector runs 0.31 m straight ahead.
    function author(meta; target = nothing)
        path = PathModel()
        straight!(path; length = 0.4, meta)
        bend!(path; radius = 0.3, angle = 0.6, axis_angle = 0.25)
        target === nothing || jumpto!(path; point = Tuple(target.point),
                                      incoming_tangent = Tuple(target.tangent))
        target === nothing || labframe!(path)
        return path
    end
    before = _cstr_fiber(author(AbstractMeta[]))
    t = tangent(before.path, before.s_end)
    target = (point = _cstr_end(before) + 0.31 * t, tangent = t)
    err = _cstr_error(() -> _cstr_fiber(author([MetaAdd(:T_K, 12.0)]; target)))
    @test err isa BuildSiteError
    @test err.index == 3
    @test err.stage === :placement_unstrained
    @test err.cause isa ConnectorJointError
    @test err.cause.kind === :joint_does_not_fit
end

@testset "labframe!: a zero-length lab connector cannot absorb strain" begin
    # T-GUARDRAIL: a lab point at the unstrained end of the fiber, along +x, gives a
    # zero-length connector with no joint. With :T_K = 0.0 it still builds; cooled, the
    # fiber's end falls short of the lab point by ℓα|ΔT|, and the connector, which must
    # stay 0 m long, throws a ConnectorJointError naming it.
    ℓ, ΔT = 1.43, -44.0
    function author(x)
        path = PathModel()
        straight!(path; length = ℓ, meta = [MetaAdd(:T_K, x)])
        labframe!(path; point = (ℓ, 0.0, 0.0))
        return path
    end
    @test arc_length(_cstr_connector(_cstr_fiber(author(0.0)), 2)) == 0.0
    err = _cstr_error(() -> _cstr_fiber(author(ΔT)))
    @test err isa BuildSiteError
    @test err.index == 2
    @test err.stage === :placement
    @test err.cause isa ConnectorJointError
    @test err.cause.kind === :joint_out_of_travel
    @test err.cause.length_m == 0.0
    @test err.cause.length_min_m ≈ -ℓ * _CSTR_ALPHA * ΔT atol = _CSTR_TOL
end

@testset "jumpto!: spin and twist turns over a connector survive upstream strain" begin
    # T-GUARDRAIL: material spin and mechanical twist are frozen into the glass, so the
    # turns over a connector without its own strain are rate × its unstrained length,
    # whatever strain moves its start. Its glass strain factor is 1 and its physical
    # length is that unstrained length, so the two agree. Catches a connector whose
    # length follows its strained chord while its spin and twist rates do not. The
    # unstrained fiber carries :T_K = 0.0, so it has the same joints. Tolerance: the
    # closure budget times the rates, which are of order one.
    spin, twist = 2.3, 0.9
    function built(ΔT)
        pb = PathBuilder(; point = (0.1, -0.2, 0.3),
                         outgoing_tangent = Tuple(normalize([0.83, -0.29, 0.47])))
        spin!(pb; rate = spin)
        straight!(pb; length = 0.71, meta = [MetaAdd(:T_K, ΔT)])
        bend!(pb; radius = 0.27, angle = 0.9, axis_angle = 0.6)
        jumpto!(pb; point = (2.4, 0.9, 1.6), incoming_tangent = (0.0, 0.6, 0.8),
                twist)
        straight!(pb; length = 0.35)
        return Fiber(pb; cross_section = _CSTR_XS, T_ref_K = _CSTR_TREF).path
    end
    L0 = built(0.0).L0[3]
    for ΔT in (-66.0, 37.0)
        p = built(ΔT)
        s0, s1 = p.u0[3], p.u0[4]
        @test s1 - s0 ≈ L0 atol = _CSTR_TOL
        @test spin_phase(p, s1) - spin_phase(p, s0) ≈ spin * L0 atol = _CSTR_TOL
        @test twist_phase(p, s1) - twist_phase(p, s0) ≈ twist * L0 atol = _CSTR_TOL
        @test abs(p.u0[3] - built(0.0).u0[3]) > 1e3 * _CSTR_TOL
    end
end

@testset "labframe!: a joint angle survives the default lab point" begin
    # T-GUARDRAIL: with no `point`, the lab connector is rebuilt at the point chosen
    # from the fiber before it; its authored `joint_angle` must survive that rebuild.
    # :T_K = 0.0 gives every connector its joint at its nominal angle, so the realized
    # angle is the authored φ0, not the default π/6. Catches a rebuild that drops the
    # keyword.
    R, φ0 = 0.25, 0.4
    path = PathModel()
    straight!(path; length = 0.77, meta = [MetaAdd(:T_K, 0.0)])
    bend!(path; radius = 0.33, angle = 0.8, axis_angle = 0.45)
    labframe!(path; joint_angle = φ0)
    f = _cstr_fiber(path)
    @test _cstr_connector(f, 3).joint_angle ≈ φ0 atol = _cstr_angle_tol(φ0, R)
end

@testset "connectors: the unstrained fiber must build too" begin
    # T-GUARDRAIL: a straight ℓ along +x, cooled by ΔT, then a one-arc `jumpto!`
    # (`incoming_tangent = nothing`) of radius R to the target (ℓ + X, Y, 0). One arc
    # reaches the target when it lies outside the arc's circle,
    # X² + (Y − R)² ≥ R², that is X ≥ X* = √(R² − (Y − R)²). The target sits 1e-6 m
    # inside that boundary of the unstrained fiber, so the connector does not exist
    # there; cooling moves its start back by ℓ·α·|ΔT| ≈ 2.2e-5 m, outside the boundary,
    # where a fiber with that geometry and no strain meta builds. The connector's
    # unstrained length is read from the unstrained fiber, so `Fiber` throws, naming the
    # connector, with the unstrained chord in its cause, and its stage and message say
    # that the failure is in the unstrained fiber. Catches an error that reports the
    # strained geometry, one that does not say which fiber its geometry describes, or a
    # build that skips the unstrained fiber.
    ℓ, ΔT, R, Y = 1.0, -40.0, 0.05, 0.07
    X = sqrt(R^2 - (Y - R)^2) - 1e-6
    ℓ_cooled = ℓ * (1 + _CSTR_ALPHA * ΔT)
    function author(length, meta)
        path = PathModel()
        straight!(path; length, meta)
        jumpto!(path; point = (ℓ + X, Y, 0.0), min_bend_radius = R)
        return path
    end
    @test _cstr_fiber(author(ℓ_cooled, AbstractMeta[])) isa Fiber
    err = _cstr_error(() -> _cstr_fiber(author(ℓ, [MetaAdd(:T_K, ΔT)])))
    @test err isa BuildSiteError
    @test err.index == 2
    @test err.stage === :placement_unstrained
    @test occursin("segment 2 (JumpTo), resolving its placement in the unstrained fiber: ",
                   sprint(showerror, err))
    @test err.cause isa ConnectorInfeasibleError
    @test err.cause.kind === :target_too_close
    # Guard on the rounding of positions about 1 m from the origin.
    @test err.cause.chord_m ≈ hypot(X, Y) atol = TEST_GUARD_ROUNDING
    @test abs(hypot(ℓ + X - ℓ_cooled, Y) - hypot(X, Y)) > 1e-6
end

@testset "rotator!: strain meta is rejected whatever its value" begin
    # T-GUARDRAIL: a rotator has no length, so :T_K or :tension on it is an error. Its
    # presence decides, as it decides the joints: 0.0 throws the same BuildSiteError,
    # at the strain stage, as 1e-9. Catches a zero that slips through and switches on
    # every joint.
    messages = String[]
    for (symbol, x) in ((:T_K, 0.0), (:T_K, 1e-9), (:tension, 0.0))
        path = PathModel()
        straight!(path; length = 0.9)
        rotator!(path, JonesMatrix(ComplexF64[1 0; 0 1]);
                 meta = [MetaAdd(symbol, x)])
        labframe!(path; point = (2.5, 0.3, 0.0))
        err = _cstr_error(() -> _cstr_fiber(path))
        @test err isa BuildSiteError
        @test err.index == 2
        @test err.stage === :strain
        @test err.cause isa ArgumentError
        push!(messages, err.cause.msg)
    end
    @test allequal(messages)
end
