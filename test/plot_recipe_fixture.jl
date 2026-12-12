# Fixtures shared by test_plot_recipes.jl and ext/test_plots_recipes_ext.jl.
using Bifrost
using MonteCarloMeasurements: Particles

const _pr_XS = SMF28(ellipticity_axis_ratio = 1.01)
const _pr_LAMBDA = 1550e-9
const _pr_LAMBDAS = [1500e-9, 1550e-9, 1600e-9]

function _pr_fiber(; bend_radius = 0.05)
    sb = PathBuilder()
    straight!(sb; length = 0.15, twist = 2.0)
    bend!(sb; radius = bend_radius, angle = π / 2, axis_angle = 0.0)
    return Fiber(sb; cross_section = _pr_XS)
end

# Original uncertain bend-radius fixture for coupled-lane numerical runs.
const _pr_RADII = [0.048, 0.05, 0.052, 0.055]
function _pr_model_mcm()
    sb = PathBuilder()
    straight!(sb; length = 0.15, twist = 2.0)
    bend!(sb; radius = Particles(_pr_RADII), angle = π / 2, axis_angle = 0.0)
    return FiberModel(sb; cross_section = _pr_XS)
end

# Caller-owned state application in the same transported basis as the numerical J.
_pr_state(J, input_state = Canonical.V()) =
    stokes(JonesMatrix(J) * input_state)
