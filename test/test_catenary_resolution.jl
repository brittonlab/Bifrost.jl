using Test
using LinearAlgebra
using Bifrost
using Bifrost.PathIntegral: _fixed_budget_run, _initial_budget_params

# A planar catenary with a circular core, no twist and no spin, followed by an in-plane bend
# that turns the tangent back to +x. The bend axis is fixed up to sign, so J is a linear
# retarder, diag(e^{iδ/2}, e^{-iδ/2}), with δ = C_b·∫κ² ds. For the catenary
# κ(u) = a/(a² + u²), u measured from the vertex, ∫_{-h}^{h} κ² du = h/(a² + h²) +
# atan(h/a)/a; the bend of radius R and angle θ adds θ/R. The closed form shares only the
# bending coefficient C_b with the code; it checks the ∫κ² ds the propagator accumulates.

const _CAT_XS = StepIndexCrossSection(SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
                                      8.2e-6, 125e-6)
const _CAT_LAMBDA_M = 1550e-9
const _CAT_T_K = 297.15
const _CAT_RETURN_RADIUS_M = 1.0

# The requirement at the output: the Poincaré rotation angle between J and the closed form,
# in radians. It is the caller's J budget, and the test asserts that the solve meets it.
# The smallest miss these rows exist to catch is 1.3e-3 rad (a = 5 cm, L = 10 km).
const _CAT_J_REQUIREMENT_RAD = 1e-6

function _catenary_fiber(straight_m, a, L)
    path = PathModel()
    straight_m > 0 && straight!(path; length = straight_m)
    catenary!(path; a, length = L)
    bend!(path; radius = _CAT_RETURN_RADIUS_M, angle = 2atan(L / 2, a), axis_angle = π)
    return solve(FiberModel(path; cross_section = _CAT_XS, T_ref_K = _CAT_T_K))
end

function _catenary_closed_form(a, L)
    h = L / 2
    C_b = birefringence_bending(_CAT_XS, _CAT_LAMBDA_M, _CAT_T_K;
                                bend_curvature_per_m = 1.0)
    ∫κ² = h / (a^2 + h^2) + atan(h / a) / a + 2atan(h, a) / _CAT_RETURN_RADIUS_M
    φ = C_b * ∫κ² / 2
    return [cis(φ) 0; 0 cis(-φ)]
end

# Poincaré rotation angle between two SU(2) matrices, with no phase alignment:
# ‖A − B‖_F = 2√2·sin(θ/4). Outside the asin domain it throws.
_catenary_angle(A, B) = 4asin(norm(A - B) / (2sqrt(2.0)))

# Rows: (straight before the catenary in m, a in m, L in m). Short catenaries are
# controls. An interval much longer than a beside the vertex lets a step pass over the
# tail of κ²: with no point beyond 2a, the loss is C_b·∫_{2a}^{∞} κ² du per side,
# −1.34e-2 rad at a = 5 mm and −1.34e-3 rad at 5 cm.
const _CAT_ROWS = (
    # L/a ≤ 4: a refinement that breaks a short catenary.
    (0.0, 0.05, 0.2),
    (0.0, 0.005, 0.2),
    # L/a = 2e4: the tails, under a first step the length of a whole interval.
    (0.0, 0.005, 100.0),
    # L/a ≥ 6e4: the tail after the vertex, on any start.
    (0.0, 0.005, 1e3),
    (0.0, 0.005, 3e3),
    (0.0, 0.005, 1e4),
    (0.0, 0.05, 3e3),
    (0.0, 0.05, 1e4),
    # After a long straight, whose step a warm start would carry into the catenary.
    (10.0, 0.005, 1e3),
    (1e3, 0.005, 100.0),
    (1e4, 0.05, 3e3),
    (1e3, 0.005, 0.2),
)

@testset "catenary retardance against the closed form, cold and warm start (T-PHYSICS)" begin
    budgets = OutputBudgets(J = _CAT_J_REQUIREMENT_RAD)
    for (straight_m, a, L) in _CAT_ROWS, warm_start in (false, true)
        fiber = _catenary_fiber(straight_m, a, L)
        problem = PropagationProblem(fiber, _CAT_LAMBDA_M; quantities = (:J,))
        solution = solve(problem; budgets, require_labframe = false, warm_start)
        θ = _catenary_angle(Matrix(solution.J), _catenary_closed_form(a, L))
        @test θ <= _CAT_J_REQUIREMENT_RAD
    end
end

@testset "catenary retardance, first step equal to each interval (T-PHYSICS)" begin
    # A first step equal to the whole interval bounds every rule for starting an interval,
    # a step carried over from the previous interval included. The controls are those of
    # the budgeted solve's first run.
    first_run = _initial_budget_params(OutputBudgets(J = _CAT_J_REQUIREMENT_RAD), false)
    for (straight_m, a, L) in _CAT_ROWS
        fiber = _catenary_fiber(straight_m, a, L)
        params = SolverParams(rtol = first_run.rtol, atol = first_run.atol,
                              h_init = fiber.s_end - fiber.s_start)
        run = _fixed_budget_run(fiber, _CAT_LAMBDA_M, false, params)
        θ = _catenary_angle(run.J, _catenary_closed_form(a, L))
        @test θ <= _CAT_J_REQUIREMENT_RAD
    end
end

# The issue's reproduction, on a fiber built from a `PathBuilder`: (straight before the
# catenary in m, a in m, L in m). With no return bend, J is the catenary's retarder in a
# basis the comparison does not fix, so the comparison is on the retardance alone,
# δ = 2·acos(Re tr J / 2), which is basis-free and, below π on every row, unique. Without
# resolution limits on this route, the vertex itself is stepped over: −0.663 rad at
# a = 5 mm, −0.066 rad at 5 cm.
const _CAT_LEGACY_ROWS = (
    (0.0, 0.005, 1e3),
    (0.0, 0.005, 3e3),
    (0.0, 0.05, 1e4),
    (10.0, 0.005, 1e3),
    (1e3, 0.005, 100.0),
    (1e4, 0.05, 3e3),
)

function _catenary_legacy_fiber(straight_m, a, L)
    builder = PathBuilder()
    straight_m > 0 && straight!(builder; length = straight_m)
    catenary!(builder; a, length = L)
    return Fiber(builder; cross_section = _CAT_XS, T_ref_K = _CAT_T_K)
end

@testset "catenary retardance on a PathBuilder fiber (T-PHYSICS)" begin
    first_run = _initial_budget_params(OutputBudgets(J = _CAT_J_REQUIREMENT_RAD), false)
    C_b = birefringence_bending(_CAT_XS, _CAT_LAMBDA_M, _CAT_T_K;
                                bend_curvature_per_m = 1.0)
    for (straight_m, a, L) in _CAT_LEGACY_ROWS, cold in (true, false)
        fiber = _catenary_legacy_fiber(straight_m, a, L)
        params = cold ? SolverParams(rtol = first_run.rtol, atol = first_run.atol,
                                     warm_start = false) :
                 SolverParams(rtol = first_run.rtol, atol = first_run.atol,
                              h_init = fiber.s_end - fiber.s_start)
        J = _fixed_budget_run(fiber, _CAT_LAMBDA_M, false, params).J
        h = L / 2
        δ = abs(C_b) * (h / (a^2 + h^2) + atan(h / a) / a)
        @test abs(2acos(real(tr(J)) / 2) - δ) <= _CAT_J_REQUIREMENT_RAD
    end
end
