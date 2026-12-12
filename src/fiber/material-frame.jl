# The material frame: the transverse frame that turns with the glass.
#
# A spun or twisted fibre's material axes (the core ellipse) turn about the tangent by
# the accumulated angle θ(s) = spin phase + mechanical-twist phase, measured in the
# transported (Bishop) frame `generator_K` works in. Writing J = R(θ)·J̃, with
# R(θ) = [cos θ  −sin θ; sin θ  cos θ] the rotation of the transverse axes,
#
#     dJ̃/ds = K̃·J̃,    K̃ = R(θ)ᵀ·K·R(θ) − ξ·G,    G = [0 −1; 1 0],    ξ = dθ/ds,
#
# since dR/ds = ξ·G·R and G commutes with R; −ξ·G is a circular-birefringence generator
# of rate 2ξ (`circular_birefringence_generator`). Conjugation by R(θ) turns every
# linear-birefringence axis back by θ, so the ellipticity term, whose axis turns with θ
# in the transported frame, is constant on a straight: there K̃ is constant and one
# exponential integrates it exactly, however many beat lengths it spans. The change of
# frame is exact for any generator. θ does not depend on ω, so K̃ω = R(θ)ᵀ·Kω·R(θ), and
# G = ∂ωJ turns with J. A fibre that neither spins nor twists has θ ≡ 0, R = I and
# K̃ = K: its solve is the transported-frame solve, bit for bit.

# The material angle θ and its rate ξ = dθ/ds at local arc length `sl` in row `c`, whose
# placed segment is `ps`.
_material_angle(ps::PlacedSegment, p::Path, c::Integer, sl) =
    _path_spin_phase(p, c, sl) + _path_twist_phase(p, c, ps, sl)
_material_rate(ps::PlacedSegment, p::Path, c::Integer, sl) =
    _path_spin_rate(p, c, sl) + twist_rate(ps.segment, sl)
_material_angle_rate(ps::PlacedSegment, p::Path, c::Integer, sl) =
    (_material_angle(ps, p, c, sl), _material_rate(ps, p, c, sl))

# R(θ) and R(θ)ᵀ as static 2×2s, column-major entries.
_rotation(θ) = (c = cos(θ); s = sin(θ); SMatrix{2,2}(c, s, -s, c))
_rotation_transpose(θ) = (c = cos(θ); s = sin(θ); SMatrix{2,2}(c, -s, s, c))

# R(θ)ᵀ·M·R(θ), and J turned into (`_rotate_in`, R(θ)ᵀ·J) or out of (`_rotate_out`,
# R(θ)·J) the frame at angle θ. R(0) is the identity: skipping it keeps a fibre that
# neither spins nor twists bit-identical to its transported-frame solve.
_conjugate(M, θ) = iszero(θ) ? M : _mul22(_mul22(_rotation_transpose(θ), M), _rotation(θ))
_rotate_in(J, θ) = iszero(θ) ? J : _mul22(_rotation_transpose(θ), J)
_rotate_out(J, θ) = iszero(θ) ? J : _mul22(_rotation(θ), J)
_rotate_in(J::_Lanes, θ::_Lanes) = _Lanes(map(_rotate_in, J.v, θ.v))
_rotate_out(J::_Lanes, θ::_Lanes) = _Lanes(map(_rotate_out, J.v, θ.v))

# The frame's own term −ξ·G, absent where the frame does not turn.
_frame_term(M, ξ) = iszero(ξ) ? M : M + circular_birefringence_generator(2ξ)

"""
    _generator_K_material(f, λ_m) -> (u -> static 2×2)

[`generator_K`](@ref) in the material frame: `K̃ = R(θ)ᵀ·K·R(θ) − ξ·G` at reference
coordinate `u`, with θ the accumulated spin and twist angle and ξ its rate (see
src/fiber/material-frame.jl). The fiber layer integrates this closure; the
transported-frame `generator_K` stays the public generator.
"""
function _generator_K_material(f::Fiber, λ_m::Real)
    K = generator_K(f, λ_m)
    p = f.path
    rows = f._rows::_RowTable
    return function (u::Real)
        c = _route_cell_index(p, u)
        θ, ξ = _with_row(_material_angle_rate, rows, c, p, c, _path_local_s(p, c, u))
        return _frame_term(_conjugate(K(u), θ), ξ)
    end
end

"""
    _generator_Kω_material(f, λ_m) -> (u -> static 2×2)

[`generator_Kω`](@ref generator_Kω(::Fiber, ::Real)) in the material frame,
`R(θ)ᵀ·Kω·R(θ)`: the frame does not depend on ω, so it adds no term of its own.
"""
function _generator_Kω_material(f::Fiber, λ_m::Real)
    Kω = generator_Kω(f, λ_m)
    p = f.path
    rows = f._rows::_RowTable
    return function (u::Real)
        c = _route_cell_index(p, u)
        θ = _with_row(_material_angle, rows, c, p, c, _path_local_s(p, c, u))
        return _conjugate(Kω(u), θ)
    end
end

"""
    _material_frame(f) -> ((a, b) -> (θa, θb))

The material angle at both ends of a solver interval `[a, b]` of reference coordinate,
each taken in the interval's own row (the row of its midpoint): an interval never
spans a row boundary, and a row's ends are read from that row, not its neighbour.
"""
function _material_frame(f::Fiber)
    p = f.path
    rows = f._rows::_RowTable
    return function (a::Real, b::Real)
        c = _route_cell_index(p, (a + b) / 2)
        θa = _with_row(_material_angle, rows, c, p, c, _path_local_s(p, c, a))
        θb = _with_row(_material_angle, rows, c, p, c, _path_local_s(p, c, b))
        return θa, θb
    end
end

# ----------------------------
# The period of a helix row in the material frame
# ----------------------------
#
# On a helix with a constant spin rate every term of K̃ is constant along the row except
# the bend and tension terms, whose axis is the curvature direction. The transported
# frame does not follow the Frenet normal, so that direction turns in it at the
# geometric torsion τ_g, and in the material frame at Ω = τ_g − ξ. Those terms depend on
# twice the angle, so K̃ repeats with period P = π/|Ω|, and the propagator over n whole
# periods is the one-period propagator raised to the n-th power (Floquet).
# src/fiber/fiber-propagate.jl takes that shortcut when an interval holds two periods or
# more, after checking that K̃ does repeat.

# The rate at which a segment's curvature direction turns in the transported frame, where
# that rate is a constant of the segment: the helix's geometric torsion. Any other segment
# has none, and its rows take no shortcut.
_curvature_axis_rate(seg::HelixSegment) = geometric_torsion(seg, zero(seg.radius))
_curvature_axis_rate(::AbstractPathSegment) = nothing

# The period of K̃ along row `c` (physical arc length), or `nothing`.
function _material_period(ps::PlacedSegment, p::Path, c::Integer)
    ω = _curvature_axis_rate(ps.segment)
    (ω === nothing || p.spin_rate[c] isa _SinusoidalSpinRate) && return nothing
    Ω = ω - _material_rate(ps, p, c, 0.0)
    iszero(Ω) && return nothing
    return π / abs(Ω)
end

"""
    _material_periods(f) -> ((a, b) -> period or nothing)

The period of the material-frame generator in reference coordinate on the row holding
the solver interval `[a, b]`, or `nothing` where it has none (see
`_material_period`).
"""
function _material_periods(f::Fiber)
    p = f.path
    rows = f._rows::_RowTable
    return function (a::Real, b::Real)
        c = _route_cell_index(p, (a + b) / 2)
        return _with_row(_material_period, rows, c, p, c)
    end
end

"""
    MaterialPeriodError(a, period, mismatch)

The material-frame generator did not repeat after the period declared for the interval
starting at reference coordinate `a`: at a point and one `period` later it differed by
`mismatch`, relative to its size. Raised instead of raising a wrong one-period propagator
to a power.
"""
struct MaterialPeriodError <: Exception
    a::Float64
    period::Float64
    mismatch::Float64
end

Base.showerror(io::IO, e::MaterialPeriodError) = print(io,
    "MaterialPeriodError: the material-frame generator does not repeat after the ",
    "declared period $(e.period) m on the interval starting at u = $(e.a) m ",
    "(relative mismatch $(e.mismatch)).")
