# The solver's accuracy budget for spun-fibre closed-form tests, and the error metric it is
# stated in. Included by test/test_spun_fiber_closed_form.jl,
# test/test_laming-1989-jlt-spun-fiber-sensors.jl and
# test/test_band-2024-arxiv-helical-fiber-geometric-phase.jl.
#
# Tolerance: the PTF requirement is 1° on the worst-case output SOP, and the solver's
# share is 0.25° over the 10 238 m route of test/benchmark at rtol = 1e-8. Solver error
# grows linearly with length (test/benchmark, Acc group), so over L its budget is
# 0.25° · L / 10 238 m.

using Bifrost

const _SPUN_ROUTE_M = 10_238.0
const _SPUN_SOLVER_SHARE_DEG = 0.25

# Worst-case angle on the Poincaré sphere, over all input states, between the outputs
# of J and Jref: the rotation angle of Jref†·J.
function _spun_sop_error_deg(J, Jref)
    U = Jref' * J
    _, θ = mueller_to_axis_angle(mueller(JonesMatrix(U)))
    return rad2deg(θ)
end
