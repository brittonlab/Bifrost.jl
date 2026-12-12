using Test
using LinearAlgebra
using Bifrost

include(joinpath(@__DIR__, "spun_fiber_fixture.jl"))

# A spun fibre wound in a flat coil, against bibkey:przhiyalkovskiy2020a. Spun at rate ξ
# with intrinsic birefringence β_i, the straight fibre's helical eigenmodes split by
# Ω = √(β_i² + 4ξ²) in the frame turning with the axes (their Eq. 9). A bend adds a
# linear birefringence β_e on a fixed axis, and the splitting becomes (Eqs. 22 and 23)
#
#     Ω̃ = 2ξ + (Ω − 2ξ)·√(1 + σ̃²),   σ̃ = β_e / [(1 + a²)(Ω − 2ξ)],
#     a = (√(1 + σ²) − 1)/σ,   σ = β_i/2ξ   (Eq. 11).
#
# After a whole number of spin periods the turning frame is back on the lab frame, so the
# propagator turns the Poincaré sphere by (Ω̃ − 2ξ)·L: the residual circular
# birefringence of spin and the bend's linear birefringence, added in quadrature.
#
# Their fibres hold millimeter beat lengths. The theory depends only on σ and σ̃, so the
# fixture reaches the same ratios inside the operating envelope: β_i ≈ 1.23 rad/m, a
# 0.5 m spin period (σ ≈ 0.049), and coils of radius 0.16–0.48 m for σ̃ ≈ 0.3–2.8.
# The bend's own beat length, 75–680 m, satisfies their condition L_b,e ≫ L_s (Eq. 27).
# β_e comes from the cross-section layer; the propagation is what is under test.

@testset "bent spun fibre: splitting of the helical modes (T-PHYSICS)" begin
    ξ = 2π / 0.5
    β_i = abs(_SF_Δβ)
    σ = β_i / 2ξ
    a = (sqrt(1 + σ^2) - 1) / σ
    Ω = sqrt(β_i^2 + 4ξ^2)
    # (spin periods, coil turns): radii 0.4775, 0.2586 and 0.1592 m.
    for (N, turns) in ((24, 4), (13, 4), (8, 4))
        L = N * 0.5
        R = L / (2π * turns)
        β_e = abs(birefringence_bending(_SF_XS, _SF_λ, _SF_T; bend_curvature_per_m = 1 / R))
        σ̃ = β_e / ((1 + a^2) * (Ω - 2ξ))
        J = _sf_solve(_sf_fiber(L; spin = ξ, R)).J
        # Catches a bend axis that turns with the spin, a bend term that the spin
        # averages away, or a residual circular birefringence of the wrong size.
        # Tolerance: arbitrary, dominated by the corrections Eq. 22 drops (measured
        # ≤ 6e-9 relative); 1e-6 resolves the factor 1/(1 + a²) of Eq. 23, a 5e-5 to
        # 5e-4 effect here.
        @test _sf_sphere_angle(J) / L ≈ (Ω - 2ξ) * sqrt(1 + σ̃^2) rtol = 1e-6
    end
end
