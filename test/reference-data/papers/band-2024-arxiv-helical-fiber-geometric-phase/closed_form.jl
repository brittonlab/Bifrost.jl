# bibkey:band2024a.
# Claim, frame mapping, regime of validity and tolerance: human-review.jl in this directory,
# which displays and runs this file. Included verbatim by
# test/test_band-2024-arxiv-helical-fiber-geometric-phase.jl (which asserts against it); this
# file is the one place the paper's result is transcribed.

using Bifrost
using Bifrost.PathIntegral: _fixed_budget_run, SolverParams
using LinearAlgebra

"""
    band2024_kappa_tau(r, c)

Curvature and torsion of the paper's helix `R(t) = (r cos t, r sin t, c t)`, Eqs. (5)
and (8): `κ = r/(r² + c²)`, `τ = c/(r² + c²)`. The pitch is `2πc`.
"""
band2024_kappa_tau(r, c) = (r / (r^2 + c^2), c / (r^2 + c^2))

"""
    band2024_ks(Δβ, τ)

The paper's `k_s = ½√(α²κ⁴ + 4τ²)` (after Eq. 20), written with `Δβ = ακ²`.
"""
band2024_ks(Δβ, τ) = sqrt(Δβ^2 + 4τ^2) / 2

"""
    band2024_generator(Δβ, τ)

`M` in `dA/ds = M A` for the Frenet-frame amplitudes `A = (A_n, A_b)`: `-i` times the
matrix of Eq. (18), with `Δβ = ακ²`.
"""
band2024_generator(Δβ, τ) = [0.5im * Δβ  τ; -τ  -0.5im * Δβ]

"""
    band2024_amplitudes(Δβ, τ, p, ϕ, s)

Eq. (20): the Frenet-frame amplitudes `(A_n(s), A_b(s))` for the initial state of
Eq. (19), `A_n(0) = p`, `A_b(0) = e^{iϕ}√(1 - p²)`, with `Δβ = ακ²`.
"""
function band2024_amplitudes(Δβ, τ, p, ϕ, s)
    ks = band2024_ks(Δβ, τ)
    q = cis(ϕ) * sqrt(1 - p^2)
    A_n = p * cos(ks * s) + (2τ * q + im * Δβ * p) / (2ks) * sin(ks * s)
    A_b = q * cos(ks * s) - (2τ * p + im * Δβ * q) / (2ks) * sin(ks * s)
    return A_n, A_b
end

"""
    band2024_jones_frenet(Δβ, τ, s)

The 2×2 Frenet-frame propagator implied by Eq. (20): Eq. (20) is linear in the initial
state, so its columns are the amplitudes for `(p, ϕ) = (1, 0)` (start along N) and
`(0, 0)` (start along B).
"""
function band2024_jones_frenet(Δβ, τ, s)
    n1, b1 = band2024_amplitudes(Δβ, τ, 1.0, 0.0, s)
    n2, b2 = band2024_amplitudes(Δβ, τ, 0.0, 0.0, s)
    return [n1 n2; b1 b2]
end

"""
    band2024_rotation(θ)

Rotation by `θ` in the transverse plane. `(N, B) = (e₁, e₂)·band2024_rotation(θ_b)` when
the Frenet normal sits at angle `θ_b` from Bifrost's transported axis `e₁`.
"""
band2024_rotation(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]

# The paired test's cases. τ/(|Δβ|/2) runs from 0.47 to 38; the turns are fractional, so
# cancellation over whole periods cannot hide an error.
const BAND2024_R = 0.02                                   # helix radius, m
const BAND2024_CASES = [(c, turns) for c in (0.0005, 0.002, 0.008, 0.02)
                                   for turns in (0.3, 3.7)]
const BAND2024_PARAMS = SolverParams(rtol = 1e-11, atol = 1e-14)

"""
    band2024_fixture(r, c, turns; λ_m = 1550e-9)

A circular-core SMF-28 fibre wound on the paper's helix (radius `r`, pitch `2πc`) for
`turns` turns, with bend-induced birefringence as the only birefringence. Returns
`(fiber, Δβ, κ, τ, L, λ_m)`, where `Δβ = C κ²` is Bifrost's own signed bend birefringence
(the paper's `ακ²`) and `L` is the helix arc length.
"""
function band2024_fixture(r, c, turns; λ_m = 1550e-9)
    xs = SMF28()
    pb = PathBuilder()
    helix!(pb; radius = r, pitch = 2π * c, turns = turns)
    fiber = Fiber(pb; cross_section = xs)
    κ, τ = band2024_kappa_tau(r, c)
    Δβ = birefringence_bending(xs, λ_m, fiber.T_ref_K; bend_curvature_per_m = κ)
    L = turns * 2π * sqrt(r^2 + c^2)
    return fiber, Δβ, κ, τ, L, λ_m
end

"""
    band2024_bifrost_jones_frenet(r, c, turns; λ_m = 1550e-9, params = SolverParams())

Bifrost's propagated Jones matrix for [`band2024_fixture`](@ref), moved from Bifrost's
transported frame into the paper's Frenet frame: `R(θ_b(L))ᵀ J R(θ_b(0))`. Returns
`(J_frenet, Δβ, τ, L, Δθ_b)`, where `Δθ_b = θ_b(L) - θ_b(0)` is the turn of the bend axis
Bifrost's geometry reports, unwrapped against the expected `τL`.
"""
function band2024_bifrost_jones_frenet(r, c, turns; λ_m = 1550e-9,
                                       params = SolverParams())
    fiber, Δβ, κ, τ, L, λ = band2024_fixture(r, c, turns; λ_m)
    J = _fixed_budget_run(fiber, λ, false, params).J
    θ0 = bend_geometry(fiber, 0.0).theta_b
    θL = bend_geometry(fiber, L).theta_b
    Δθ = θL - θ0
    Δθ += 2π * round((τ * L - Δθ) / 2π)
    J_frenet = band2024_rotation(θ0 + Δθ)' * J * band2024_rotation(θ0)
    return J_frenet, Δβ, τ, L, Δθ
end
