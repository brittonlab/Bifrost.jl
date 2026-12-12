using Test
using LinearAlgebra
using Bifrost

# T-PHYSICS: a uniformly spun, linearly birefringent straight fibre against the lumped
# closed form of bibkey:laming1989a, Sec. II, and its residual circular birefringence.
# The formulas, the convention mapping and the tolerance rationale live in
# test/reference-data/papers/laming-1989-jlt-spun-fiber-sensors/.

include(joinpath(@__DIR__, "spun_fiber_budget.jl"))
include(joinpath(@__DIR__, "reference-data", "papers",
                 "laming-1989-jlt-spun-fiber-sensors", "closed_form.jl"))

const _LAMING_AWKWARD_M = (1.37, 7.9)

@testset "spun straight fibre: Laming & Payne 1989" begin
    Δβ, θ₁ₛ = laming1989_fixture()

    # T-PHYSICS (derivation guard): the paper's statement that its spun fibre with
    # L_T = L_p has L′_p ≈ 4.2·L_p (p. 2086), against the transcribed Eq. (9). Tolerance:
    # the paper's rounding to two figures.
    @test abs(laming1989_elliptical_beat_length(1.0, 1.0) - 4.2) <= 0.05

    for ratio in LAMING1989_RATIOS, sense in (1, -1)
        ξ = sense * ratio * Δβ
        γ = laming1989_γ(Δβ, ξ)
        Δβ_c = laming1989_circular_birefringence(Δβ, ξ)

        # T-PHYSICS (derivation guard): the mapped lumped form solves dJ/dz = K(z)·J with
        # Bifrost's own generator. Central difference at h = 10⁻³/γ; tolerance arbitrary,
        # dominated by its O((hγ)²) truncation (measured ≤ 2.7e-7 relative to γ).
        K = generator_K(laming1989_fiber(ξ, 10.0), LAMING1989_λ)
        h = 1e-3 / γ
        for z in (0.137, 1.93, 7.71)
            dJ = (laming1989_jones(Δβ, ξ, θ₁ₛ, z + h) -
                  laming1989_jones(Δβ, ξ, θ₁ₛ, z - h)) / 2h
            @test opnorm(dJ - K(z) * laming1989_jones(Δβ, ξ, θ₁ₛ, z)) / γ < 1e-6
        end

        # T-PHYSICS (derivation guard): the residual rotation opposes the spin (Eq. 4);
        # Eq. (9)'s beat length is that rate's period, to rounding (guard, arbitrary,
        # dominated by cancellation in Eq. 9's denominator, ≈ eps·(L_p/L_T)²); and where
        # its series converges (Δβ < 2|ξ|), the leading term −Δβ²/(4ξ) holds within the
        # alternating-series bound Δβ⁴/(64|ξ|³).
        Lp′ = laming1989_elliptical_beat_length(laming1989_beat_length(Δβ),
                                                laming1989_spin_pitch(ξ))
        @test sign(Δβ_c) == -sign(ξ)
        @test isapprox(2π / Lp′, abs(Δβ_c); rtol = 1e-9)
        if Δβ < 2 * abs(ξ)
            @test abs(Δβ_c + Δβ^2 / (4ξ)) <= Δβ^4 / (64 * abs(ξ)^3)
        end

        # T-PHYSICS: the propagated Jones matrix is the lumped form at awkward lengths,
        # within the solver's length-prorated share of the 1° SOP budget. Catches a
        # wrong spin sense, swapped fast and slow axes, or a wrong spin rate.
        for L in _LAMING_AWKWARD_M
            J = laming1989_bifrost_jones(ξ, L)
            budget_deg = _SPUN_SOLVER_SHARE_DEG * L / _SPUN_ROUTE_M
            @test _spun_sop_error_deg(J, laming1989_jones(Δβ, ξ, θ₁ₛ, L)) <= budget_deg
        end

        # T-PHYSICS: at L = mπ/γ the retarder vanishes (Eq. 3), so J is the pure rotation
        # by ψ = (ξ − sign(ξ)·γ)·L (Eq. 4); and the circular birefringence 2ψ/L read off
        # J is Δβ_c. A rotation error δψ is a 2δψ error on the sphere, so 2ψ/L carries at
        # most budget/L of it.
        L, _ = laming1989_retarder_free_length(Δβ, ξ)
        J = laming1989_bifrost_jones(ξ, L)
        budget_deg = _SPUN_SOLVER_SHARE_DEG * L / _SPUN_ROUTE_M
        @test _spun_sop_error_deg(J, laming1989_rotator(Δβ_c * L / 2)) <= budget_deg
        ψ = atan(real(J[2, 1]), real(J[1, 1]))
        @test abs(2ψ / L - Δβ_c) <= deg2rad(budget_deg) / L
    end
end
