# Arc–straight–arc connector geometry: the closure solve, its largest workable radius,
# the expansion-joint relations, and the typed errors they raise. Pure scalar geometry in
# a local frame with the start at the origin; nothing here places a segment.
#
# The connector from unit tangent t0 at the origin to the point Δ with unit arrival
# tangent t1 is an arc of radius R turning from t0 to a unit direction d, a straight of
# length L ≥ 0 along d, and an arc of radius R turning from d to t1. Each arc is planar
# and turns the short way. An arc turning by θ from unit a toward unit n ⟂ a displaces by
# R·(sin θ·a + (1 − cos θ)·n), so closure reads
#
#     R·(sin θ1·t0 + (1 − cos θ1)·n1) + L·d + R·(sin θ2·d + (1 − cos θ2)·n2) = Δ.
#
# The unknowns are d (two degrees of freedom) and L. Both stay bounded up to a half turn,
# where the corner distances R·tan(θ/2) diverge.

# An arc of exactly half a turn has no determined plane: its end tangent is −a for every
# n ⟂ a. Near it the plane, and so the connector, is ill-conditioned in the inputs; the
# margin of 1e-6 rad keeps the closure error of requirement `_CONNECTOR_CLOSURE_RTOL`
# within reach (the conditioning grows like 1/(π − θ)).
const _CONNECTOR_ARC_ANGLE_MAX = π - 1e-6
# An arc this close to half a turn, twice the cap's margin, counts as having reached the
# cap when the continuation stalls there.
const _CONNECTOR_CAP_BAND = 2 * (π - _CONNECTOR_ARC_ANGLE_MAX)

# Accuracy requirement: walking the returned pieces from the origin reproduces Δ within
# _CONNECTOR_CLOSURE_RTOL·|Δ| and t1 within _CONNECTOR_CLOSURE_RTOL. Relative to the chord
# alone, so the solution scales exactly with Δ and R; chord_min = chord·R/R* relies on it.
const _CONNECTOR_CLOSURE_RTOL = 1e-9
# Guard derived from it: the Newton residual stops at 1/100 of the closure budget, which
# leaves the rest for the rounding of the walk.
const _CONNECTOR_NEWTON_RTOL = _CONNECTOR_CLOSURE_RTOL / 100
const _CONNECTOR_NEWTON_ITER_MAX = 8

# How far the corrector may move a predicted state (θ1·n1, θ2·n2, L/|Δ|) for a rejected
# step to name why the connector ends. θ·n is continuous through a vanishing arc, and
# jumps by about 2π when an arc flips plane through a half turn. Arbitrary, dominated by
# the separation between distinct solutions, which is O(1) in this state.
const _CONNECTOR_CORRECTOR_MAX = 0.005
# Guard on R*: bisection by step halving stops at this relative width. The need is three
# significant digits in an error message; the documented accuracy is 1e-6 where the
# radius_max docstring says it holds.
const _CONNECTOR_RADIUS_RTOL = 1e-8
const _CONNECTOR_RADIUS_RTOL_DOC = 1e-6
# Guard: continuation steps before the solve gives up loudly.
const _CONNECTOR_STEPS_MAX = 100_000

# A target closer than this to the start (m) has no direction. The one absolute length in
# the solve.
const _CONNECTOR_CHORD_MIN_M = 1e-12
const _CONNECTOR_UNIT_TOL = 1e-9

# The catalogue of reasons for a ConnectorInfeasibleError, in the order the checks run.
# Its docstring and the tests read this tuple.
const _CONNECTOR_INFEASIBLE_KINDS = (
    :target_coincides_with_start => "the target lies within 1e-12 m of the start",
    :target_behind_start => "the target lies directly behind the start tangent, " *
        "within the angle cap of half a turn, so no radius and no distance along the " *
        "same line works",
    :arrival_faces_start => "the arrival tangent points back at the start, within " *
        "the angle cap, so no radius and no distance along the same line works",
    :no_room_to_turn => "an arc reaches the angle cap, just short of half a turn, at " *
        "the largest workable radius",
    :target_too_close => "the straight shrinks to zero length at the largest " *
        "workable radius",
    :no_solution => "the connector ends at the largest workable radius for another " *
        "reason",
)

"""
    ConnectorInfeasibleError

No arc–straight–arc connector of the requested bend radius joins the start to the target.

The fields are `kind`, one of the reasons listed below; `radius_m`, the
requested bend radius; `chord_m`, the straight-line distance from start to target;
`radius_max_m`, the largest bend radius at which the connector exists, zero when none
does; and `chord_min_m`, the shortest distance from the start, along the same line, at
which a target admits the requested radius, `Inf` when no distance suffices. All lengths
are in meters.

The reasons, in the order they are checked, are

$(join(["  - `:$(k)`: $(v)." for (k, v) in _CONNECTOR_INFEASIBLE_KINDS], "\n"))
"""
struct ConnectorInfeasibleError <: Exception
    kind::Symbol
    radius_m::Float64
    chord_m::Float64
    radius_max_m::Float64
    chord_min_m::Float64
    function ConnectorInfeasibleError(kind::Symbol, radius_m, chord_m, radius_max_m,
                                      chord_min_m)
        kind in first.(_CONNECTOR_INFEASIBLE_KINDS) || throw(ArgumentError(
            "ConnectorInfeasibleError: kind $kind is not in the catalogue"))
        return new(kind, radius_m, chord_m, radius_max_m, chord_min_m)
    end
end

function Base.showerror(io::IO, err::ConnectorInfeasibleError)
    R = round(err.radius_m; sigdigits = 4)
    c = round(err.chord_m; sigdigits = 4)
    # The advice must work when followed: the radius rounds down, the distance up.
    Rmax = round(err.radius_max_m, RoundDown; sigdigits = 4)
    cmin = round(err.chord_min_m, RoundUp; sigdigits = 4)
    print(io, "ConnectorInfeasibleError: ")
    if err.kind === :target_coincides_with_start
        print(io, "the connector target lies ", c,
              " m from its start; move the target away from the start.")
    elseif err.kind === :target_behind_start
        print(io, "the connector target lies directly behind the start tangent, so no ",
              "bend radius works; move the target sideways.")
    elseif err.kind === :arrival_faces_start
        print(io, "the connector arrival tangent points back at the start, so no bend ",
              "radius works; move the target sideways or change the arrival tangent.")
    else
        reason = err.kind === :no_room_to_turn ? "an arc would turn half a turn" :
                 err.kind === :target_too_close ? "the straight would vanish" :
                 "the solution ends"
        print(io, "no arc-straight-arc connector of bend radius ", R, " m spans the ",
              c, " m chord, because at a radius of about ",
              round(err.radius_max_m; sigdigits = 4), " m ", reason,
              ". Use a radius of at most ", Rmax, " m, or move the target at least ",
              cmin, " m away along the same line.")
    end
end

"""
    ConnectorJointError

The expansion joint of a connector cannot give the connector the arc length it must
have.

The fields are `kind`, either `:joint_out_of_travel` (the joint angle would leave the
range from 0 to 90°) or `:joint_does_not_fit` (the joint would be wider than the
connector's straight); `length_m`, the arc length the connector must have;
`length_min_m`, its shortest arc length, with the joint closed; `length_max_m`, its
longest arc length, with the joint at 90° or as wide as the straight; and `radius_m`,
the bend radius. All lengths are in meters.
"""
struct ConnectorJointError <: Exception
    kind::Symbol
    length_m::Float64
    length_min_m::Float64
    length_max_m::Float64
    radius_m::Float64
    function ConnectorJointError(kind::Symbol, length_m, length_min_m, length_max_m,
                                 radius_m)
        kind in (:joint_out_of_travel, :joint_does_not_fit) || throw(ArgumentError(
            "ConnectorJointError: kind $kind is not :joint_out_of_travel or " *
            ":joint_does_not_fit"))
        return new(kind, length_m, length_min_m, length_max_m, radius_m)
    end
end

function Base.showerror(io::IO, err::ConnectorJointError)
    S = round(err.length_m; sigdigits = 6)
    Smin = round(err.length_min_m; sigdigits = 6)
    Smax = round(err.length_max_m; sigdigits = 6)
    R = round(err.radius_m; sigdigits = 4)
    print(io, "ConnectorJointError: the connector must be ", S,
          " m long, but its expansion joint of bend radius ", R, " m allows ", Smin,
          " m to ", Smax, " m")
    if err.kind === :joint_does_not_fit
        print(io, ", because a wider joint does not fit on its straight.")
    else
        print(io, ", the joint angle ranging from 0 to 90 degrees.")
    end
end

# -----------------------------------------------------------------------
# Expansion joint: three arcs (+φ, −2φ, +φ) of radius R on the straight
# -----------------------------------------------------------------------

"""
    _connector_joint_length(φ, R)

Return the arc length, in meters, that an expansion joint of angle `φ` (rad) and bend
radius `R` (m) adds to the straight it sits on: ``4R(φ - \\sin φ)``. Throws
`ArgumentError` for a negative `φ`.
"""
function _connector_joint_length(φ, R)
    φ >= 0 || throw(ArgumentError("_connector_joint_length: angle $φ rad is negative"))
    # φ − sin φ loses relative accuracy as φ³/6 falls below 1; the series to φ¹⁵ has
    # truncation below 1e-21 relative at φ = 1/4, and the closed form cancels at most
    # 1e-14 relative above it.
    if φ < 0.25
        φ2 = φ^2
        return 4R * φ * φ2 * evalpoly(φ2, (1 / 6, -1 / 120, 1 / 5040, -1 / 362880,
                                           1 / 39916800, -1 / 6227020800,
                                           1 / 1307674368000))
    end
    return 4R * (φ - sin(φ))
end

"""
    _connector_joint_extent(φ, R)

Return the length of straight, in meters, that an expansion joint of angle `φ` (rad) and
bend radius `R` (m) occupies: ``4R \\sin φ``. Throws `ArgumentError` for a negative `φ`.
"""
function _connector_joint_extent(φ, R)
    φ >= 0 || throw(ArgumentError("_connector_joint_extent: angle $φ rad is negative"))
    return 4R * sin(φ)
end

"""
    _connector_joint_angle(δ, R)

Return the joint angle φ in [0, π/2] at which `_connector_joint_length` is `δ`
(m) for bend radius `R` (m). Throws `ArgumentError` when `δ` lies outside
``[0, 4R(π/2 - 1)]``.
"""
function _connector_joint_angle(δ, R)
    δmax = _connector_joint_length(π / 2, R)
    (isfinite(R) && R > 0) || throw(ArgumentError(
        "_connector_joint_angle: radius $R m must be finite and positive"))
    0 <= δ <= δmax || throw(ArgumentError(
        "_connector_joint_angle: added length $δ m lies outside [0, $δmax] m for " *
        "radius $R m"))
    δ == 0 && return 0.0
    # Newton on φ − sin φ = δ/(4R), which is convex and increasing on [0, π/2]. The
    # small-angle root (6δ/4R)^(1/3) lies at or below the root, so one Newton step from it
    # lands at or above the root, and the iterates then decrease monotonically onto it.
    g = δ / (4R)
    step(φ) = φ - (_connector_joint_length(φ, R) / (4R) - g) / (2 * sin(φ / 2)^2)
    φ = min(step(cbrt(6g)), π / 2)
    for _ in 1:60
        φn = step(φ)
        φn >= φ && return φ
        φ = φn
    end
    error("_connector_joint_angle: Newton did not settle for δ = $δ m, R = $R m")
end

"""
    _connector_joint_range(length_closed_m, straight_m, R)

Return `(length_min, length_max, fit_limited)`: the shortest and longest arc length, in
meters, of a connector whose arc length with the joint closed is `length_closed_m` and
whose straight is `straight_m` long, with a joint of bend radius `R`. `fit_limited` is
`true` when the joint's width on the straight, not its 90° angle, sets the longest.
Throws `ArgumentError` for a negative length.
"""
function _connector_joint_range(length_closed_m, straight_m, R)
    (length_closed_m >= 0 && straight_m >= 0) || throw(ArgumentError(
        "_connector_joint_range: lengths $length_closed_m m and $straight_m m must not " *
        "be negative"))
    fit_limited = straight_m < _connector_joint_extent(π / 2, R)
    φmax = fit_limited ? asin(straight_m / (4R)) : π / 2
    return (length_closed_m, length_closed_m + _connector_joint_length(φmax, R),
            fit_limited)
end

"""
    _connector_joint_error(length_m, length_closed_m, straight_m, R)

Return the [`ConnectorJointError`](@ref) for a connector that must be `length_m` long, or
`nothing` when its joint reaches that length. The other arguments are those of
`_connector_joint_range`.
"""
function _connector_joint_error(length_m, length_closed_m, straight_m, R)
    lo, hi, fit_limited = _connector_joint_range(length_closed_m, straight_m, R)
    lo <= length_m <= hi && return nothing
    kind = length_m > hi && fit_limited ? :joint_does_not_fit : :joint_out_of_travel
    return ConnectorJointError(kind, length_m, lo, hi, R)
end

# -----------------------------------------------------------------------
# Arc–straight–arc closure
# -----------------------------------------------------------------------

# Turn from unit a to unit b, given apb = a + b: the angle θ ∈ [0, π], the unit n ⟂ a
# toward b (zero when θ = 0), s = sin θ and w = 1 − cos θ. They come from b − a or a + b,
# whichever is small, so they keep full relative accuracy at a vanishing turn and near a
# half turn provided apb is exact there.
function _connector_turn(a::SVector{3,Float64}, b::SVector{3,Float64},
                         apb::SVector{3,Float64})
    if dot(a, b) >= 0
        u = b - a
        w = dot(u, u) / 2
        v = u + w * a
    else
        h = dot(apb, apb) / 2
        w = 2 - h
        v = apb - h * a
    end
    s = norm(v)
    n = s > 0 ? v / s : zero(v)
    return (θ = atan(s, 1 - w), n = n, s = s, w = w)
end

_connector_turn(a, b) = _connector_turn(a, b, a + b)

# tan(θ/2) of a turn, from whichever of s/(1 + cos θ) and (1 − cos θ)/s is accurate.
_connector_tanhalf(T) = T.w <= 1 ? T.s / (2 - T.w) : T.w / T.s

# Deterministic orthonormal pair spanning the plane ⟂ unit d.
function _connector_tangent_basis(d::SVector{3,Float64})
    k = abs(d[1]) <= abs(d[2]) && abs(d[1]) <= abs(d[3]) ? 1 :
        abs(d[2]) <= abs(d[3]) ? 2 : 3
    a = SVector(k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0, k == 3 ? 1.0 : 0.0)
    e1 = normalize(a - dot(a, d) * d)
    return e1, cross(d, e1)
end

# The straight's unit direction d is carried as δ = d + a, its anchor a being t0 (k = 1)
# or t1 (k = 2), whichever arc turns farther. Near a half turn d ≈ −a: one rounding of d
# itself tilts that arc's plane by about eps/(π − θ), which moves the closure by
# 2R·eps/(π − θ) (2e-10·R at the cap), while δ holds d + a to full relative accuracy.
_connector_anchor(k, t0, t1) = k == 1 ? t0 : t1

# The direction d and the turns t0 → d (A), d → t1 (B) and t1 → d (Bt) of the carried
# direction (k, δ).
function _connector_turns(t0, t1, k, δ)
    d = δ - _connector_anchor(k, t0, t1)
    A = k == 1 ? _connector_turn(t0, d, δ) : _connector_turn(t0, d)
    B = k == 2 ? _connector_turn(d, t1, δ) : _connector_turn(d, t1)
    Bt = k == 2 ? _connector_turn(t1, d, δ) : _connector_turn(t1, d)
    return d, A, B, Bt
end

# Carry d by the tangent of the arc that turns farther.
function _connector_reanchor(t0, t1, k, δ)
    d, A, B, _ = _connector_turns(t0, t1, k, δ)
    kn = A.θ >= B.θ ? 1 : 2
    kn == k && return k, δ
    return kn, d + _connector_anchor(kn, t0, t1)
end

# Move d by the tangent vector u ⟂ d along the great circle (the exponential map),
# updating δ = d + a without forming d: δ' = cos φ·δ + (1 − cos φ)·a + sin φ·û. The result
# is then rescaled so that |δ' − a| = 1, again without forming δ' − a: with δ' = p·a + q,
# q ⟂ a, the squared length minus one is p² − 2p + |q|².
function _connector_move(t0, t1, k, δ, u)
    a = _connector_anchor(k, t0, t1)
    φ = norm(u)
    φ > 0 && (δ = cos(φ) * δ + 2 * sin(φ / 2)^2 * a + (sin(φ) / φ) * u)
    p = dot(δ, a)
    q = δ - p * a
    N2m1 = p^2 - 2p + dot(q, q)
    N = sqrt(1 + N2m1)
    return ((p + N2m1 / (N + 1)) / N) * a + q / N
end

# The in-plane direction m (unit, ⟂ d, away from a) and the binormal k of the turn from
# a to d, with a deterministic plane when the turn vanishes.
function _connector_turn_axes(a, T)
    n = T.s > 0 ? T.n : _connector_tangent_basis(a)[1]
    return -T.s * a + (1 - T.w) * n, cross(a, n)
end

# Residual of the closure at radius R, F = R·F_R + L·d − Δ, with the arc displacements
# per unit radius F_R = (sin θ1·t0 + (1 − cos θ1)·n1) + (sin θ2·d + (1 − cos θ2)·n2).
function _connector_residual(Δ, t0, t1, R, k, δ, L)
    d, A, B, Bt = _connector_turns(t0, t1, k, δ)
    F_R = (A.s * t0 + A.w * A.n) + (B.s * d + B.w * B.n)
    return R * F_R + L * d - Δ, F_R, d, A, Bt
end

# Jacobian of the residual with respect to (u1, u2, L), d moving by u1·e1 + u2·e2.
#
# For the turn from a to d by θ, the arc displacement D = R·(sin θ·a + (1 − cos θ)·n)
# moves by R·d per unit of d along m (θ grows in a fixed plane) and by R·tan(θ/2)·k per
# unit of d along k (the plane rotates about a). The second arc's displacement is
# symmetric in its two tangents, so the same holds with a = t1.
function _connector_jacobian(t0, t1, R, d, L, A, Bt)
    m1, k1 = _connector_turn_axes(t0, A)
    m2, k2 = _connector_turn_axes(t1, Bt)
    τ1 = _connector_tanhalf(A)
    τ2 = _connector_tanhalf(Bt)
    e1, e2 = _connector_tangent_basis(d)
    col(e) = R * ((dot(m1, e) + dot(m2, e)) * d + τ1 * dot(k1, e) * k1 +
                  τ2 * dot(k2, e) * k2) + L * e
    return hcat(col(e1), col(e2), d), e1, e2
end

# Solve J·x = y; `nothing` when J is singular or the result is not finite.
function _connector_linsolve(J, y)
    F = lu(Matrix(J); check = false)
    issuccess(F) || return nothing
    x = F \ Vector(y)
    all(isfinite, x) || return nothing
    return SVector{3,Float64}(x)
end

# Newton corrector at radius R from (k, δ, L), with the anchor k held fixed.
function _connector_newton(Δ, t0, t1, R, k, δ, L, tol)
    for it in 0:_CONNECTOR_NEWTON_ITER_MAX
        F, _, d, A, Bt = _connector_residual(Δ, t0, t1, R, k, δ, L)
        all(isfinite, F) || return (false, δ, L)
        norm(F) <= tol && return (true, δ, L)
        it == _CONNECTOR_NEWTON_ITER_MAX && break
        J, e1, e2 = _connector_jacobian(t0, t1, R, d, L, A, Bt)
        x = _connector_linsolve(J, -F)
        x === nothing && return (false, δ, L)
        δ = _connector_move(t0, t1, k, δ, x[1] * e1 + x[2] * e2)
        L += x[3]
    end
    return (false, δ, L)
end

# The state (θ1·n1, θ2·n2, L/|Δ|) and the larger arc angle.
function _connector_state(t0, t1, k, δ, L, chord)
    _, A, B, _ = _connector_turns(t0, t1, k, δ)
    return vcat(A.θ * A.n, B.θ * B.n, SVector(L / chord)), max(A.θ, B.θ)
end

function _connector_solution(t0, t1, R, k, δ, L)
    d, A, B, _ = _connector_turns(t0, t1, k, δ)
    return (d = d, θ1 = A.θ, θ2 = B.θ, L = L, n1 = A.n, n2 = B.n,
            length = R * (A.θ + B.θ) + L)
end

const _CONNECTOR_NAN3 = SVector(NaN, NaN, NaN)

_connector_failure(kind, radius_max) =
    (ok = false, kind = kind, radius_max = Float64(radius_max), d = _CONNECTOR_NAN3,
     θ1 = NaN, θ2 = NaN, L = NaN, n1 = _CONNECTOR_NAN3, n2 = _CONNECTOR_NAN3,
     length = NaN)

_connector_success(R, sol) = merge((ok = true, kind = :ok, radius_max = Float64(R)), sol)

# Whether the connector at radius r lies next to a connector with no straight, R·F_R = Δ,
# solved by Newton in (d, R) from (d, r). In a plane the closure Jacobian is singular at
# L = 0, so there the straight vanishes at a fold where the corrector fails, rather than
# by crossing to L < 0.
function _connector_ends_straightless(Δ, t0, t1, r, k, δ)
    tol = _CONNECTOR_NEWTON_RTOL * norm(Δ)
    R = r
    for _ in 1:_CONNECTOR_NEWTON_ITER_MAX
        F, F_R, d, A, Bt = _connector_residual(Δ, t0, t1, R, k, δ, 0.0)
        all(isfinite, F) || return false
        norm(F) <= tol && return abs(R - r) <= _CONNECTOR_RADIUS_RTOL_DOC * r
        J, e1, e2 = _connector_jacobian(t0, t1, R, d, 0.0, A, Bt)
        x = _connector_linsolve(hcat(J[:, 1], J[:, 2], F_R), -F)
        x === nothing && return false
        δ = _connector_move(t0, t1, k, δ, x[1] * e1 + x[2] * e2)
        R += x[3]
    end
    return false
end

# Why the connector ends at radius r, from the state it ends in, when the last rejected
# step did not cross a constraint. Within _CONNECTOR_CAP_BAND of half a turn the arc's
# plane is too ill-conditioned for the corrector to step across the cap, so an end there
# is the cap; an end next to a connector without a straight is the straight vanishing at
# a fold. Any other end is :no_solution.
function _connector_end_kind(Δ, t0, t1, r, k, δ, L, chord)
    _, θmax = _connector_state(t0, t1, k, δ, L, chord)
    π - θmax <= _CONNECTOR_CAP_BAND && return :no_room_to_turn
    _connector_ends_straightless(Δ, t0, t1, r, k, δ) && return :target_too_close
    return :no_solution
end

# Follow the connector from the bare chord at R = 0 (d = Δ/|Δ|, L = |Δ|) up to the radius
# `Rgoal` (`Inf` to find where it ends) by natural continuation in R: a tangent predictor
# and a Newton corrector. The first step goes the whole way to `Rgoal`; the step is
# halved after each rejected step and doubled after each accepted one. A step is
# rejected when the corrector fails or the solution leaves the admissible set (L ≥ 0,
# both arcs at most the angle cap). The connector ends where a rejection persists down
# to a step of relative width _CONNECTOR_RADIUS_RTOL.
#
# Nothing holds a step to the solution it starts from. The solve relies on there being
# at most one admissible solution, so that a corrector converging inside the admissible
# set has found the connector. That premise is measured, not proved: the testset
# "connector solve: one short-way connector" pins it by an independent enumeration.
#
# Why the connector ends is the constraint the last rejected step crossed, provided its
# corrector stayed within _CONNECTOR_CORRECTOR_MAX of the predicted state. A corrector
# that moved farther left this solution, so what it crossed says nothing about where
# the connector ends, and the state the connector ends in decides instead.
function _connector_continue(Δ, t0, t1, Rgoal)
    chord = norm(Δ)
    k, δ = _connector_reanchor(t0, t1, 1, Δ / chord + t0)
    L = chord
    _, A, B, _ = _connector_turns(t0, t1, k, δ)
    A.θ > _CONNECTOR_ARC_ANGLE_MAX && return _connector_failure(:target_behind_start, 0)
    B.θ > _CONNECTOR_ARC_ANGLE_MAX && return _connector_failure(:arrival_faces_start, 0)
    # A straight line closes at every radius with both arcs vanishing.
    A.θ == 0 && B.θ == 0 &&
        return _connector_success(Rgoal, _connector_solution(t0, t1, Rgoal, k, δ, L))
    tol = _CONNECTOR_NEWTON_RTOL * chord
    r = 0.0
    h = min(Rgoal, chord)
    for _ in 1:_CONNECTOR_STEPS_MAX
        r < Rgoal ||
            return _connector_success(Rgoal, _connector_solution(t0, t1, r, k, δ, L))
        rn = min(Rgoal, r + h)
        _, F_R, d, A, Bt = _connector_residual(Δ, t0, t1, r, k, δ, L)
        J, e1, e2 = _connector_jacobian(t0, t1, r, d, L, A, Bt)
        ẋ = _connector_linsolve(J, -F_R)
        reason = :no_solution
        if ẋ !== nothing
            x = (rn - r) * ẋ
            δp = _connector_move(t0, t1, k, δ, x[1] * e1 + x[2] * e2)
            Lp = L + x[3]
            ok, δc, Lc = _connector_newton(Δ, t0, t1, rn, k, δp, Lp, tol)
            if ok
                sc, θmax = _connector_state(t0, t1, k, δc, Lc, chord)
                crossed = Lc < 0 ? :target_too_close :
                          θmax > _CONNECTOR_ARC_ANGLE_MAX ? :no_room_to_turn : :ok
                if crossed === :ok
                    r, L = rn, Lc
                    k, δ = _connector_reanchor(t0, t1, k, δc)
                    h *= 2
                    continue
                end
                sp, _ = _connector_state(t0, t1, k, δp, Lp, chord)
                norm(sc - sp) <= _CONNECTOR_CORRECTOR_MAX && (reason = crossed)
            end
        end
        h /= 2
        if h <= _CONNECTOR_RADIUS_RTOL * max(r, _CONNECTOR_RADIUS_RTOL * chord)
            reason === :no_solution &&
                (reason = _connector_end_kind(Δ, t0, t1, r, k, δ, L, chord))
            return _connector_failure(reason, r)
        end
    end
    error("connector continuation exceeded $_CONNECTOR_STEPS_MAX steps for Δ = $Δ, " *
          "t0 = $t0, t1 = $t1, R = $Rgoal")
end

# One arc from t0, then a straight to Δ arriving along itself. In the plane of t0 and Δ,
# with X = Δ·t0 and Y = |Δ − X·t0| ≥ 0, the arc's centre is (0, R) and the straight is the
# tangent from Δ to its circle: L² = X² + Y(Y − 2R), and tan(θ/2) = Y/(X + L), the stable
# root of (Y − 2R)·t² + 2X·t − Y = 0, which follows from X·sin θ − (Y − R)·cos θ = R.
function _connector_one_arc(Δ, t0, R)
    chord = norm(Δ)
    X = dot(Δ, t0)
    p = Δ - X * t0
    Y = norm(p)
    e = Y > 0 ? p / Y : zero(p)
    ψ = atan(Y, X)
    ψ > _CONNECTOR_ARC_ANGLE_MAX && return _connector_failure(:target_behind_start, 0)
    Y == 0 && return _connector_success(R, (d = t0, θ1 = 0.0, θ2 = 0.0, L = X, n1 = e,
                                            n2 = zero(e), length = X))
    L2 = X^2 + Y * (Y - 2R)
    θ = L2 >= 0 ? 2 * atan(Y, X + sqrt(L2)) : Inf
    if L2 < 0 || θ > _CONNECTOR_ARC_ANGLE_MAX
        return _connector_failure(_connector_one_arc_bound(X, Y)...)
    end
    L = sqrt(L2)
    d = cos(θ) * t0 + sin(θ) * e
    return _connector_success(R, (d = d, θ1 = θ, θ2 = 0.0, L = L, n1 = e, n2 = zero(e),
                                  length = R * θ + L))
end

# (kind, R*) for the one-arc connector. θ grows monotonically with R, from the bearing ψ
# at R = 0 to 2ψ where the target meets the circle (L = 0, R = |Δ|²/2Y). When 2ψ stays
# within the cap, the straight vanishes first; otherwise the arc reaches the cap θc first,
# at the R that solves R·(sin θc, 1 − cos θc) + L·(cos θc, sin θc) = (X, Y).
function _connector_one_arc_bound(X, Y)
    θc = _CONNECTOR_ARC_ANGLE_MAX
    2 * atan(Y, X) <= θc && return (:target_too_close, (X^2 + Y^2) / (2Y))
    return (:no_room_to_turn, (X * sin(θc) - Y * cos(θc)) / (1 - cos(θc)))
end

# Validated inputs: finite vectors of length 3, unit tangents (renormalized), and a
# finite positive radius. A target within _CONNECTOR_CHORD_MIN_M of the start is a
# connector failure, not an argument error.
function _connector_vector(v, name)
    length(v) == 3 || throw(ArgumentError("connector: $name must have 3 components"))
    x = SVector{3,Float64}(v[1], v[2], v[3])
    all(isfinite, x) || throw(ArgumentError("connector: $name = $x is not finite"))
    return x
end

function _connector_tangent(v, name)
    x = _connector_vector(v, name)
    abs(norm(x) - 1) <= _CONNECTOR_UNIT_TOL || throw(ArgumentError(
        "connector: $name = $x is not a unit vector within $_CONNECTOR_UNIT_TOL"))
    return normalize(x)
end

function _connector_radius(R)
    (R isa Real && isfinite(R) && R > 0) || throw(ArgumentError(
        "connector: bend radius $R m must be finite and positive"))
    return Float64(R)
end

"""
    _connector_branch(Δ, t0, t1, R) -> NamedTuple
    _connector_branch(Δ, t0, nothing, R) -> NamedTuple

Solve for the arc–straight–arc connector of bend radius `R` (m) from the origin with unit
tangent `t0` to the point `Δ` (m) with unit arrival tangent `t1`, without throwing when
none exists. With `t1 = nothing`, the connector is one arc followed by a straight that
arrives along itself, in closed form.

The connector is the one reached from the bare chord at `R = 0` by growing the radius
continuously; it exists while both arcs turn at most `_CONNECTOR_ARC_ANGLE_MAX`, just
short of half a turn, and the straight has nonnegative length. Walking its pieces from
the origin reproduces `Δ` within ``10^{-9} |Δ|`` and `t1` within ``10^{-9}``, so the
solution scales with `Δ` and `R` together.

The return value has fields `ok`; `kind`, `:ok` or a reason listed under
[`ConnectorInfeasibleError`](@ref); `radius_max`, the largest workable radius when the
connector does not exist (`R` when it does); and the solution: `d`, the unit direction
of the straight; `θ1` and `θ2`, the arc angles in radians; `L`, the length of the
straight; `n1` and `n2`, the unit vectors toward each arc's centre at its start (zero
for an arc of zero angle); and `length`, ``R(θ_1 + θ_2) + L``. The solution fields are
`NaN` when `ok` is `false`. Throws `ArgumentError` for a radius that is not finite and
positive, a vector that is not finite, or a tangent that is not unit within 1e-9.
"""
function _connector_branch(Δ, t0, t1, R)
    Δ, t0, t1 = _connector_vector(Δ, "Δ"), _connector_tangent(t0, "t0"),
                _connector_tangent(t1, "t1")
    R = _connector_radius(R)
    norm(Δ) <= _CONNECTOR_CHORD_MIN_M &&
        return _connector_failure(:target_coincides_with_start, 0)
    return _connector_continue(Δ, t0, t1, R)
end

function _connector_branch(Δ, t0, ::Nothing, R)
    Δ, t0 = _connector_vector(Δ, "Δ"), _connector_tangent(t0, "t0")
    R = _connector_radius(R)
    norm(Δ) <= _CONNECTOR_CHORD_MIN_M &&
        return _connector_failure(:target_coincides_with_start, 0)
    return _connector_one_arc(Δ, t0, R)
end

"""
    _connector_solve(Δ, t0, t1, R)
    _connector_solve(Δ, t0, nothing, R)

Return the solution fields of `_connector_branch` (`d`, `θ1`, `θ2`, `L`, `n1`,
`n2`, `length`) for the connector of bend radius `R`, or throw a
[`ConnectorInfeasibleError`](@ref) when it does not exist.
"""
function _connector_solve(Δ, t0, t1, R)
    b = _connector_branch(Δ, t0, t1, R)
    if !b.ok
        chord = norm(_connector_vector(Δ, "Δ"))
        chord_min = b.radius_max > 0 ? chord * R / b.radius_max : Inf
        throw(ConnectorInfeasibleError(b.kind, R, chord, b.radius_max, chord_min))
    end
    return (d = b.d, θ1 = b.θ1, θ2 = b.θ2, L = b.L, n1 = b.n1, n2 = b.n2,
            length = b.length)
end

"""
    _connector_radius_max(Δ, t0, t1)
    _connector_radius_max(Δ, t0, nothing)

Return the largest bend radius (m) at which the connector of `_connector_branch` exists,
or `0.0` when no radius works. The value is accurate to relative 1e-6 where it is at most
1e4·|Δ|. For nearly straight geometries, the relative error grows in proportion to the
radius, because the closure is solved to a tolerance relative to `|Δ|`: measured on a
lane change, it is 8e-7 at 2e4·|Δ|, 8e-6 at 2e5·|Δ|, and 8e-5 at 2e6·|Δ|, and the
connector may exist slightly above the return value. The return value is `Inf` only when
both arcs vanish exactly at `R = 0`, that is when `Δ/|Δ|`, `t0` and `t1` agree to the
last bit; a straight line given with rounding returns a finite, very large radius.
"""
function _connector_radius_max(Δ, t0, t1)
    Δ, t0, t1 = _connector_vector(Δ, "Δ"), _connector_tangent(t0, "t0"),
                _connector_tangent(t1, "t1")
    norm(Δ) <= _CONNECTOR_CHORD_MIN_M && return 0.0
    b = _connector_continue(Δ, t0, t1, Inf)
    return b.ok ? Inf : b.radius_max
end

function _connector_radius_max(Δ, t0, ::Nothing)
    Δ, t0 = _connector_vector(Δ, "Δ"), _connector_tangent(t0, "t0")
    norm(Δ) <= _CONNECTOR_CHORD_MIN_M && return 0.0
    X = dot(Δ, t0)
    Y = norm(Δ - X * t0)
    atan(Y, X) > _CONNECTOR_ARC_ANGLE_MAX && return 0.0
    Y == 0 && return Inf
    return _connector_one_arc_bound(X, Y)[2]
end
