using Test
using LinearAlgebra
using Bifrost

include(joinpath(@__DIR__, "spun_fiber_fixture.jl"))

# Spin profiles that vary along the fibre, ξ(s) = ξ₀ + A sin(ps), with spin angle
# φ(s) = ξ₀s + (A/p)(1 − cos ps), on the straight fibre of spun_fiber_fixture.jl.

# Long-length DGD growth rate over that of the unspun fibre. The generator has period
# Λ = 2π/p, so J(NΛ) = Mᴺ with M = J(Λ); M's eigenphase difference ψ adds period by
# period, and tr M = 2cos(ψ/2) gives its frequency derivative -Re tr(∂ωM)/sin(ψ/2).
function _sf_growth_rate(spin, Λ)
    sol = _sf_solve(_sf_fiber(Λ; spin))
    unspun = _sf_dgd(_sf_solve(_sf_fiber(1.0)))      # ∂ωΔβ, per meter
    ψ = _sf_sphere_angle(sol.J)
    return abs(real(tr(sol.J_dw)) / sin(ψ / 2)) / (Λ * unspun)
end

_sf_sinusoid(x, Λ; offset = 0.0) =
    (offset = offset, amplitude = x * π / Λ, wavenumber = 2π / Λ, phase = 0.0)

@testset "modulated spin: first-order DGD growth rate (T-PHYSICS)" begin
    # To first order in Δβ, the DGD of a spun fibre is ∂ωΔβ·|∫₀ᴸ e^{2iφ(s)} ds|
    # (bibkey:pizzinat2003a, Eq. 5). With x = 2A/p, the Jacobi–Anger expansion
    # e^{−ix cos ps} = Σₙ (−i)ⁿ Jₙ(x) e^{inps} leaves one term that does not oscillate
    # when 2ξ₀ = −np, so the growth rate is |Jₙ(x)|: |J₀(x)| for sinusoidal spin and
    # |J₁(x)| for an offset of half the modulation wavenumber. x spans a first-zero
    # case. Tolerance: arbitrary, dominated by the second-order term the formula drops,
    # (Δβ/p)² ≤ 5.2e-3 here (measured coefficient ≤ 0.63).
    for Λ in (0.25, 0.37)
        tol = (_SF_Δβ * Λ / 2π)^2
        for x in (1.2, 2.404825557695773, 4.0)
            @test abs(_sf_growth_rate(_sf_sinusoid(x, Λ), Λ) - abs(_bessel_J(0, x))) <=
                  tol
        end
        for x in (1.2, 4.0)
            spin = _sf_sinusoid(x, Λ; offset = π / Λ)
            @test abs(_sf_growth_rate(spin, Λ) - abs(_bessel_J(1, x))) <= tol
        end
    end

    # The residual is second order: it scales as Λ² at fixed x. Catches a first-order
    # error, such as a spin phase sampled half a step late, that the bound above could
    # absorb. Tolerance: arbitrary, dominated by the fourth-order term, relative
    # (Δβ/p)² ≤ 0.5%.
    residual(Λ) = _sf_growth_rate(_sf_sinusoid(1.2, Λ), Λ) - abs(_bessel_J(0, 1.2))
    @test residual(0.37) / residual(0.25) ≈ (0.37 / 0.25)^2 rtol = 0.02
end

@testset "symmetric spin: no circular birefringence (T-PHYSICS)" begin
    # Over a period on which φ is even about the midpoint, the propagator is a product of
    # factors exp(i a·σ) with a in the S1–S2 plane, each a symmetric matrix, taken in
    # palindromic order: M = Pᵀ·P, which is symmetric. A symmetric SU(2) matrix has no
    # σy component, so the rotation it applies has no circular part, to all orders in
    # Δβ, and neither does Mᴺ. Catches a spin phase that slips within a period or a
    # sinusoid whose phase convention breaks the symmetry. Tolerance: the 1e-8 rad SOP
    # budget, which bounds each entry of J.
    for (Λ, x, N) in ((0.37, 1.7, 41), (0.25, 4.0, 113))
        J = _sf_solve(_sf_fiber(N * Λ; spin = _sf_sinusoid(x, Λ))).J
        @test abs(J[1, 2] - J[2, 1]) <= 1e-8
        # T-GUARDRAIL: the fixture discriminates. A constant offset breaks the symmetry
        # and the circular part accumulates.
        J_offset = _sf_solve(_sf_fiber(N * Λ; spin = _sf_sinusoid(x, Λ; offset = 0.9))).J
        @test abs(J_offset[1, 2] - J_offset[2, 1]) > 0.1
    end
end
