using Bifrost

# Angles are paddle motor rotations in radians. The leads carry the imposed
# rotation into and back out of each three-turn loop.
function paddle!(path, angle; axis_angle)
    lead = 0.05
    straight!(path; length = lead, twist = -angle / lead)
    helix!(path; radius = 0.01845, pitch = 0.0009, turns = 3.0, axis_angle)
    straight!(path; length = lead, twist = angle / lead)
end

function next_paddle!(path; axis_angle)
    bend!(path; radius = 0.02, angle = π, axis_angle)
    straight!(path; length = 0.1)
    bend!(path; radius = 0.02, angle = π, axis_angle = π)
end

function paddle_fiber(angles)
    length(angles) == 3 || throw(ArgumentError("expected three paddle angles"))
    all(abs(a) <= π / 2 for a in angles) ||
        throw(ArgumentError("paddle angles must be within ±π/2"))
    path = PathModel()
    paddle!(path, angles[1]; axis_angle = angles[1])
    next_paddle!(path; axis_angle = π / 2)
    paddle!(path, angles[2]; axis_angle = angles[2] + π)
    next_paddle!(path; axis_angle = π / 3)
    paddle!(path, angles[3]; axis_angle = angles[3] + π)
    labframe!(path)
    return solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
end

function paddle_solution(angles; budget = 1e-4)
    problem = PropagationProblem(paddle_fiber(angles), 1550e-9; quantities = (:J,))
    return solve(problem; budgets = OutputBudgets(J = budget))
end
