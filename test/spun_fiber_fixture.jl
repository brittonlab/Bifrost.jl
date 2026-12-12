# The fiber, solve settings and closed-form ingredients shared by the spun-fibre theory
# tests: test/test_barlow-1981-ao-spun-twisted-fiber.jl, test/test_spun_fiber_modulated.jl
# and test/test_przhiyalkovskiy-2020-jlt-bent-spun-fiber.jl.
#
# SMF-28 with a 1.01 core axis ratio at an awkward axis angle, at 1550 nm and 297.15 K:
# Δβ ≈ 1.227 rad/m (beat length 5.12 m). Δβ comes from the cross-section layer; the
# propagation is what is under test.

using LinearAlgebra
using Bifrost

const _SF_XS = SMF28(ellipticity_axis_ratio = 1.01, ellipticity_axis_angle = 0.37)
const _SF_λ = 1550e-9
const _SF_T = 297.15
const _SF_Δβ = birefringence_core_noncircularity(_SF_XS, _SF_λ, _SF_T) +
               birefringence_thermal_stress_asymmetric(_SF_XS, _SF_λ, _SF_T)

# Accuracy asked of every solve: 1e-8 rad on the Poincaré sphere and 1e-19 s (1e-4 fs)
# of DGD.
const _SF_DGD_BUDGET_S = 1e-19
const _SF_BUDGETS = OutputBudgets(J = 1e-8, J_dw = _SF_DGD_BUDGET_S)

# A fiber of length L, straight or bent into whole turns of radius R (so that it ends
# along +x, as an unconnected solve requires), with optional spin and twist and a
# uniform temperature offset ΔT from _SF_T.
function _sf_fiber(L; spin = nothing, twist = nothing, R = nothing, ΔT = 0.0)
    meta = ΔT == 0 ? Bifrost.AbstractMeta[] : [MetaAdd(:T_K, ΔT)]
    path = PathModel()
    if R === nothing
        straight!(path; length = L, twist, meta)
    else
        turns = L / (2π * R)
        isapprox(turns, round(turns); atol = 1e-9) ||
            throw(ArgumentError("bend of $turns turns does not end along +x"))
        bend!(path; radius = R, angle = L / R, twist, meta)
    end
    return solve(FiberModel(path; cross_section = _SF_XS, T_ref_K = _SF_T, spin))
end

_sf_solve(fiber) = solve(PropagationProblem(fiber, _SF_λ; quantities = (:J, :J_dw));
                         budgets = _SF_BUDGETS, require_labframe = false)
_sf_dgd(sol) = dgd(sol.J, sol.J_dw)

# Rotation angle on the Poincaré sphere of an SU(2) matrix, from its trace.
_sf_sphere_angle(M) = 2acos(clamp(abs(real(tr(M))) / 2, 0, 1))

# Splitting of the constant-spin eigenmodes, Ω = √(Δβ² + 4ξ²), and the effective
# length L_eff = √[(ΔβL/Ω)² + (4ξ/Ω²)² sin²(ΩL/2)] by which spin at rate ξ scales the
# DGD, or any other response to a change of Δβ that leaves ξL alone.
_sf_Ω(ξ) = sqrt(_SF_Δβ^2 + 4ξ^2)
_sf_effective_length(L, ξ) =
    sqrt((_SF_Δβ * L / _sf_Ω(ξ))^2 + (4ξ / _sf_Ω(ξ)^2)^2 * sin(_sf_Ω(ξ) * L / 2)^2)

include(joinpath(@__DIR__, "bessel_trapezoid.jl"))
