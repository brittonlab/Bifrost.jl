# Bifrost operating limits and default conventions, in SI units.
const FIBER_T_REF_K_DEFAULT = 297.15
const _PHYSICAL_FIBER_BEND_RADIUS_M_MIN = 0.005
const CONNECTOR_MIN_BEND_RADIUS_DEFAULT = 0.25
# Nominal angle (rad) of a connector's expansion joint.
const CONNECTOR_JOINT_ANGLE_DEFAULT = π / 6
# A `PathModel` starts at START_DEFAULT, heading along START_TANGENT_DEFAULT.
const START_DEFAULT = (0.0, 0.0, 0.0)
const START_TANGENT_DEFAULT = (1.0, 0.0, 0.0)
# The default `labframe!` endpoint lies LAB_OFFSET_DEFAULT from the fiber's end before the
# connector, and the fiber arrives there along LAB_TANGENT_DEFAULT. Its component across
# the arrival direction leaves room for a fiber that ends heading back along −x: turning
# around takes a lateral offset of twice the connector's bend radius.
const LAB_OFFSET_DEFAULT = (10.0, 2.0, 0.0)
const LAB_TANGENT_DEFAULT = (1.0, 0.0, 0.0)

# Test tolerances, dimensionless. Use one as `rtol`, or as `atol` where the compared
# values are O(1) in SI units. Each says why it has its value, so a test that uses it
# needs no comment. A tolerance that traces to an accuracy requirement (published data,
# sampling noise, a physical approximation) stays a literal beside its source.

# Two computations that agree in exact arithmetic. Arbitrary, dominated by the rounding
# of O(1) values (about 50 ulp); a broken identity misses by O(1), not by ulp.
const TEST_GUARD_ROUNDING = 1e-14

# A derivative against a central finite difference. Arbitrary, dominated by the
# difference's own error (agreement measured at about 1e-8 relative). Use it as `rtol`
# alone: some derivatives are as small as 1e-17 in SI units, where an `atol` floor binds
# instead and hides an error of several percent.
const TEST_GUARD_FINITE_DIFFERENCE = 1e-6

# A numerical method against its reference: a solve against a closed form, an ensemble
# lane against its scalar solve, a continuity probe at s ± δ, an iterative solve.
# Arbitrary, dominated by the method's own error. The steps are 100× apart, so a check
# names an order of magnitude rather than a tuned value.
const TEST_ARB_1em4 = 1e-4
const TEST_ARB_1em6 = 1e-6
const TEST_ARB_1em8 = 1e-8
const TEST_ARB_1em10 = 1e-10
const TEST_ARB_1em12 = 1e-12

# Reproducibility pins (T-SIM-REGRESSION): values captured from this code, which pin
# *unchanged*, never *correct*. Each sits well above the reassociation noise of its
# quantity (a 1-ulp input change moves J by ≤ 1.2e-13 and DGD by ≤ 1.5e-14, relative) and
# well below a physical change (≥ 1.9e-5 on J). A refactor that reorders floating-point
# sums is expected to pass; one that moves a pin re-pins it, with the reason in the commit.
const TEST_PIN_REPRODUCIBILITY = 1e-12        # geometry and phases
const TEST_PIN_REPRODUCIBILITY_JONES = 1e-10  # J from a solve, per entry or part
const TEST_PIN_REPRODUCIBILITY_DGD = 1e-8     # DGD, a difference of nearly equal delays

# Seed of the global RNG for a test or benchmark whose subject is the sampling itself.
# A random stream is a version-dependent contract: the same seed may draw other values
# under another Julia or Distributions version, so nothing asserts a drawn value.
const TEST_SEED = 9131
