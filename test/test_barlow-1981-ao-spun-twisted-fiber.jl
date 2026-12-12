using Test
using LinearAlgebra
using Bifrost

include(joinpath(@__DIR__, "spun_fiber_fixture.jl"))
include(joinpath(@__DIR__, "spun_fiber_budget.jl"))

# Spun and twisted birefringent fibre against bibkey:barlow1981a. In the frame turning
# with the birefringence axes, a straight fibre spun at constant rate ξ has the constant
# generator K̃ = (i/2)(Δβ σz + 2ξ σy), whose eigenmodes split by Ω = √(Δβ² + 4ξ²)
# (bibkey:ulrich1979a; test/test_spun_fiber_closed_form.jl tests J). Differentiating
# J = R(ξL)·exp(K̃L) with respect to any parameter p that moves Δβ but not ξL gives a
# response vector of length ∂pΔβ · L_eff, with
#
#     L_eff = √[(ΔβL/Ω)² + (4ξ/Ω²)² sin²(ΩL/2)].
#
# For p = ω this is the DGD. Its growing part, (Δβ/Ω)·L·∂ωΔβ = L·∂ωΩ, is Eq. 20 of
# bibkey:barlow1981a for spin (no photoelastic rotation), and its fast-spin limit
# (Δβ/2ξ)·L·∂ωΔβ is their Eq. 21.

@testset "spun fibre DGD: exact effective length (T-PHYSICS)" begin
    # DGD of the spun fibre over that of the unspun fibre, L·∂ωΔβ, is L_eff/L. Awkward
    # rates and lengths, a few beat lengths to eight. Catches a spin rate off by a
    # factor (2ξ vs ξ), a frequency derivative missing the tilt of the eigenmodes (the
    # bounded second term), or one missing their splitting (the growing first term).
    # Tolerance: each DGD meets its 1e-4 fs budget, so the combination is within twice.
    for ξ in (2π * 0.37, 2π * 1.9), L in (3.7, 13.9, 41.3)
        dgd_spun = _sf_dgd(_sf_solve(_sf_fiber(L; spin = ξ)))
        dgd_unspun = _sf_dgd(_sf_solve(_sf_fiber(L)))
        @test abs(dgd_spun - _sf_effective_length(L, ξ) / L * dgd_unspun) <=
              2 * _SF_DGD_BUDGET_S
    end
end

@testset "spun fibre DGD: Barlow Eqs. 20 and 21 (T-PHYSICS)" begin
    # At L = 2πm/Ω the bounded term vanishes and the DGD is Eq. 20 exactly,
    # (Δβ/Ω)·L·∂ωΔβ. At 4 turns/m, Δβ/2ξ ≈ 0.024.
    ξ = 2π * 4.0
    L = 2π * 37 / _sf_Ω(ξ)
    dgd_spun = _sf_dgd(_sf_solve(_sf_fiber(L; spin = ξ)))
    dgd_unspun = _sf_dgd(_sf_solve(_sf_fiber(L)))
    @test abs(dgd_spun - abs(_SF_Δβ) / _sf_Ω(ξ) * dgd_unspun) <= 2 * _SF_DGD_BUDGET_S
    # Eq. 21, the fast-spin limit, drops a relative (Δβ/2ξ)²/2 ≈ 3e-4; the tolerance is
    # (Δβ/2ξ)², the order it neglects.
    ε = abs(_SF_Δβ) / 2ξ
    @test abs(dgd_spun / (ε * dgd_unspun) - 1) <= ε^2
end

@testset "twisted birefringent fibre: closed form (T-PHYSICS)" begin
    # Elastic twist at rate τ turns the birefringence axes with the glass and adds the
    # photoelastic circular birefringence g·τ, g = n²(p₁₁ − p₁₂)/2 ≈ −0.157 from the
    # material accessors (test/test_fiber_twist_validation.jl). In the frame turning
    # with the axes the generator is constant again, with ξ → τ(1 + g/2), so
    #
    #     J(L) = R(φ₀ + τL) · [cos(Ω_t L)·I + sin(Ω_t L)/Ω_t · M] · R(φ₀)ᵀ,
    #     M = [iΔβ/2  τ′; −τ′  −iΔβ/2],  τ′ = τ(1 + g/2),  Ω_t² = τ′² + (Δβ/2)²,
    #
    # the solution behind Eqs. 1–5 of bibkey:barlow1981a, whose photoelastic rotation is
    # α = −gτ/2. Catches a photoelastic term with the wrong coefficient or sign, or twist
    # that fails to turn the intrinsic axes. Tolerance: the solver's length-prorated share
    # of the 1° SOP budget (spun_fiber_budget.jl).
    n = refractive_index(_SF_XS.core_material, _SF_λ, _SF_T)
    p11, p12 = photoelastic_constants(_SF_XS.core_material, _SF_T)
    g = n^2 * (p11 - p12) / 2
    φ₀ = _SF_XS.ellipticity_axis_angle
    rotation(φ) = [cos(φ) -sin(φ); sin(φ) cos(φ)]
    for (τ, L) in ((2π * 0.6, 7.3), (2π * 1.7, 23.9), (2π * 5.0, 3.1))
        τ′ = τ * (1 + g / 2)
        M = [0.5im * _SF_Δβ τ′; -τ′ -0.5im * _SF_Δβ]
        Ω_t = sqrt(τ′^2 + (_SF_Δβ / 2)^2)
        J_closed = rotation(φ₀ + τ * L) * (cos(Ω_t * L) * I + sin(Ω_t * L) / Ω_t * M) *
                   transpose(rotation(φ₀))
        J = _sf_solve(_sf_fiber(L; twist = τ)).J
        @test _spun_sop_error_deg(J, J_closed) <= _SPUN_SOLVER_SHARE_DEG * L / _SPUN_ROUTE_M
    end
end

@testset "spun fibre thermal drift: the DGD's effective length (T-PHYSICS)" begin
    # Heating changes Δβ and stretches the fibre, but the frozen-in spin stretches with
    # it, so ξL is conserved and J depends on temperature only through ΔβL. The drift
    # of the output, the Poincaré-sphere angle of J(T + δT)·J(T − δT)† per kelvin, is
    # then suppressed by spin by the same L_eff/L as the DGD. Catches spin that does not
    # stretch with the fibre, which would add a ξ-dependent term. Tolerance: arbitrary,
    # dominated by the central difference's O(δT²) truncation (≤ 2e-7 at δT = 0.1 K).
    L, δT = 30.0, 0.1
    drift(spin) = _sf_sphere_angle(_sf_solve(_sf_fiber(L; spin, ΔT = δT)).J *
                                   _sf_solve(_sf_fiber(L; spin, ΔT = -δT)).J') / 2δT
    drift_unspun = drift(nothing)
    for ξ in (2π * 0.25, 2π * 1.0, 2π * 4.0)
        @test drift(ξ) / drift_unspun ≈ _sf_effective_length(L, ξ) / L rtol = 1e-5
    end
end
