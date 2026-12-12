using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em6
using Bifrost.PathIntegral: _fixed_budget_run
# Fixed-control physics on the authored open straight; transported transverse basis.
using Bifrost.PathIntegral: SolverParams

include(joinpath(@__DIR__, "spun_fiber_budget.jl"))

# T-PHYSICS: a uniformly spun, linearly birefringent straight fibre against its closed
# form. This is the transit of the benchmark route (same spin, same core), which is
# most of its 10 km.
#
# The local generator is a linear retarder whose axes turn with the spin,
#
#     K(s) = R(φ(s)) K₀ R(φ(s))ᵀ,   K₀ = (iΔβ/2)·diag(1, −1),   φ(s) = φ₀ + ξs,
#
# with R(φ) = [cos φ  −sin φ; sin φ  cos φ]. In the frame turning with the axes,
# J = R(φ(s))·W, the generator is constant — the rotating-frame reduction of
# bibkey:ulrich1979a, applied to spun fibre in bibkey:barlow1981a:
#
#     dW/ds = M·W,   M = K₀ − ξA,   A = (dR/dφ)·Rᵀ = [0 −1; 1 0].
#
# M is traceless with M² = −Ω²·I, Ω² = ξ² + (Δβ/2)², so
#
#     J(L) = R(φ₀ + ξL) · [cos(ΩL)·I + sin(ΩL)/Ω · M] · R(φ₀)ᵀ.
#
# Δβ comes from the cross-section layer; the propagation is what is under test.
#
# Tolerance: the solver's length-prorated share of the 1° SOP budget
# (spun_fiber_budget.jl).

const _SPUN_XS = SMF28(ellipticity_axis_ratio = 1.02, ellipticity_axis_angle = 0.37)
const _SPUN_ξ = 2π / 12                          # rad/m
const _SPUN_λ = 1550e-9
const _SPUN_SEGMENTS_M = (37.1, 211.9, 512.0, 89.4)   # awkward breakpoints, 850.4 m

_spun_rotation(φ) = [cos(φ) -sin(φ); sin(φ) cos(φ)]

function _spun_closed_form(Δβ, ξ, φ₀, L)
    M = [0.5im * Δβ  ξ; -ξ  -0.5im * Δβ]
    Ω = sqrt(ξ^2 + (Δβ / 2)^2)
    return _spun_rotation(φ₀ + ξ * L) * (cos(Ω * L) * I + (sin(Ω * L) / Ω) * M) *
           transpose(_spun_rotation(φ₀))
end

# The lab-frame generator K(s) the closed form solves, written out directly.
function _spun_generator(Δβ, ξ, φ₀, s)
    φ = φ₀ + ξ * s
    return 0.5im * Δβ * [cos(2φ) sin(2φ); sin(2φ) -cos(2φ)]
end

@testset "spun straight fibre: closed form" begin
    pb = PathBuilder()
    spin!(pb; rate = _SPUN_ξ)
    for L in _SPUN_SEGMENTS_M
        straight!(pb; length = L)
    end
    fiber = Fiber(pb; cross_section = _SPUN_XS)
    L = sum(_SPUN_SEGMENTS_M)
    T = fiber.T_ref_K
    φ₀ = _SPUN_XS.ellipticity_axis_angle
    Δβ = birefringence_core_noncircularity(_SPUN_XS, _SPUN_λ, T) +
         birefringence_thermal_stress_asymmetric(_SPUN_XS, _SPUN_λ, T)

    # T-PHYSICS (derivation guard): the closed form solves dJ/ds = K(s)·J. Central
    # difference at h = 1e-4 m; tolerance arbitrary, dominated by its O(h²·Ω³)
    # truncation (~5e-9).
    for s in (13.7, 400.2)
        h = 1e-4
        dJ = (_spun_closed_form(Δβ, _SPUN_ξ, φ₀, s + h) -
              _spun_closed_form(Δβ, _SPUN_ξ, φ₀, s - h)) / (2h)
        @test opnorm(dJ - _spun_generator(Δβ, _SPUN_ξ, φ₀, s) *
                          _spun_closed_form(Δβ, _SPUN_ξ, φ₀, s)) < TEST_ARB_1em6
    end

    # T-PHYSICS: the propagated PTF matches the closed form within the solver's
    # length-prorated share of the 1° budget. Catches a spin phase that slips at a
    # breakpoint, a generator axis or magnitude off by a convention, or a step
    # controller that no longer meets the budget at rtol = 1e-8.
    J = _fixed_budget_run(fiber, _SPUN_λ, false, SolverParams(rtol = 1e-8)).J
    budget_deg = _SPUN_SOLVER_SHARE_DEG * L / _SPUN_ROUTE_M
    @test _spun_sop_error_deg(J, _spun_closed_form(Δβ, _SPUN_ξ, φ₀, L)) <= budget_deg
end
