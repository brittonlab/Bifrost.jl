# bibkey:laming1989a,
# Sec. II, with no Faraday rotation (f = 0). Claims, convention mapping, regime of
# validity and tolerance: human-review.jl in this directory, which displays and runs this
# file. Included verbatim by test/test_laming-1989-jlt-spun-fiber-sensors.jl (which
# asserts against it); this file is the one place the paper's result is transcribed.

using Bifrost
using Bifrost.PathIntegral: _fixed_budget_run, SolverParams
using LinearAlgebra

# --- The paper, transcribed (Δβ > 0 the unspun linear birefringence, ξ the spin rate) ---

laming1989_q(Δβ, ξ) = 2ξ / Δβ                      # Eq. (6), f = 0
laming1989_γ(Δβ, ξ) = sqrt(Δβ^2 + 4ξ^2) / 2        # Eq. (7), f = 0

# Eq. (3): the lumped retardance R(z).
function laming1989_retardance(Δβ, ξ, z)
    q, γ = laming1989_q(Δβ, ξ), laming1989_γ(Δβ, ξ)
    return 2asin(sin(γ * z) / sqrt(1 + q^2))
end

# Eq. (4): the lumped rotation Ω(z), with the integer n chosen so that Ω is continuous
# in z.
function laming1989_rotation(Δβ, ξ, z)
    q, γ = laming1989_q(Δβ, ξ), laming1989_γ(Δβ, ξ)
    n = -sign(q) * round(γ * z / π)
    return ξ * z + atan(-q * tan(γ * z) / sqrt(1 + q^2)) + n * π
end

# Eq. (5): the retarder's principal axis φ(z), from the initial slow axis θ₁ₛ.
laming1989_axis(Δβ, ξ, θ₁ₛ, z, m) = (ξ * z - laming1989_rotation(Δβ, ξ, z)) / 2 +
                                     m * π / 2 + θ₁ₛ

# Eq. (1): the retarder [R], with the paper's imaginary unit j passed explicitly.
function laming1989_retarder(R, φ, j)
    c, s = cos(R / 2), sin(R / 2)
    return [c + j * s * cos(2φ)  j * s * sin(2φ);
            j * s * sin(2φ)      c - j * s * cos(2φ)]
end

# Eq. (2): the rotator [Ω].
laming1989_rotator(Ω) = [cos(Ω) -sin(Ω); sin(Ω) cos(Ω)]

laming1989_beat_length(Δβ) = 2π / Δβ               # Eq. (10), L_p
laming1989_spin_pitch(ξ) = 2π / abs(ξ)             # Eq. (11), L_T; the paper takes ξ > 0

# Eq. (9): the elliptical beat length L′_p.
laming1989_elliptical_beat_length(Lp, LT) = Lp * LT / (sqrt(4Lp^2 + LT^2) - 2Lp)

# Eq. (4) at γz = mπ, where the retarder vanishes (Eq. 3): Ω(z) = (ξ − sign(ξ)·γ)·z. A
# rotation by Ω is a circular retardance 2Ω on the Poincaré sphere, so per unit length the
# circular birefringence is 2(ξ − sign(ξ)·γ), opposite in sign to ξ.
laming1989_circular_birefringence(Δβ, ξ) = 2 * (ξ - sign(ξ) * laming1989_γ(Δβ, ξ))

# --- The paper's lumped Jones matrix in Bifrost's convention ---

# The paper's j in Bifrost's e^{−iωt} convention, and Eq. (5)'s m. Eq. (1) is unchanged
# under (j, m) → (−j, m + 1), so Sec. II fixes only the pair; with j = −i, m is odd.
const LAMING1989_J = -im
const LAMING1989_M = 1

"""
    laming1989_jones(Δβ, ξ, θ₁ₛ, z)

Laming & Payne's lumped Jones matrix `[R][Ω]`, Eqs. (1)–(7) with `f = 0`, as the matrix
product `[Ω]·[R]`: the paper lists the elements in propagation order. Angles are read
from the first basis axis (the paper's vertical, Bifrost's x) toward the second.
"""
function laming1989_jones(Δβ, ξ, θ₁ₛ, z)
    R = laming1989_retardance(Δβ, ξ, z)
    φ = laming1989_axis(Δβ, ξ, θ₁ₛ, z, LAMING1989_M)
    return laming1989_rotator(laming1989_rotation(Δβ, ξ, z)) *
           laming1989_retarder(R, φ, LAMING1989_J)
end

# --- The Bifrost fixture ---

const LAMING1989_λ = 1550e-9
const LAMING1989_T = 297.15
const LAMING1989_XS = SMF28(ellipticity_axis_ratio = 1.02, ellipticity_axis_angle = 0.37)
# |ξ|/Δβ = L_p/L_T. Fig. 1 spans L_T/L_p up to 4 (ratio 0.25); the paper's optimum is
# L_T ≈ L_p (ratio 1).
const LAMING1989_RATIOS = (0.25, 1.0, 3.0, 10.0, 30.0, 100.0)
const LAMING1989_PARAMS = SolverParams(rtol = 1e-8)

"""
    laming1989_fixture() -> (Δβ, θ₁ₛ)

The unspun birefringence of `LAMING1989_XS` and its initial slow axis. Bifrost's
`ellipticity_axis_angle` is the slow axis only while `Δβ > 0`, the sign the paper assumes.
"""
function laming1989_fixture()
    xs, λ, T = LAMING1989_XS, LAMING1989_λ, LAMING1989_T
    Δβ = birefringence_core_noncircularity(xs, λ, T) +
         birefringence_thermal_stress_asymmetric(xs, λ, T)
    Δβ > 0 || throw(DomainError(Δβ, "the fixture's Δβ must be positive"))
    return Δβ, xs.ellipticity_axis_angle
end

"""
    laming1989_fiber(ξ, L)

A straight fibre of length `L` spun at the constant rate `ξ`, with the fixture's cross
section at the fixture's temperature.
"""
function laming1989_fiber(ξ, L)
    pb = PathBuilder()
    spin!(pb; rate = ξ)
    straight!(pb; length = L)
    return Fiber(pb; cross_section = LAMING1989_XS, T_ref_K = LAMING1989_T)
end

# Bifrost's propagated Jones matrix through `laming1989_fiber(ξ, L)`.
laming1989_bifrost_jones(ξ, L) =
    _fixed_budget_run(laming1989_fiber(ξ, L), LAMING1989_λ, false, LAMING1989_PARAMS).J

"""
    laming1989_retarder_free_length(Δβ, ξ)

A length `L = mπ/γ` at which the retarder vanishes, with the residual rotation
`ψ = (ξ − sign(ξ)·γ)·L` read unambiguously from `atan`: `m` is the largest multiple, up to
50, keeping `|ψ| ≤ 2` rad, and at least 1 (where `|ψ| < π` still holds).
"""
function laming1989_retarder_free_length(Δβ, ξ)
    γ = laming1989_γ(Δβ, ξ)
    ψ_per_m = abs(laming1989_circular_birefringence(Δβ, ξ) / 2) * π / γ
    m = max(1, floor(Int, min(50.0, 2.0 / ψ_per_m)))
    return m * π / γ, m
end
