# [How to solve to a stated accuracy](@id how-to-solve-to-a-stated-accuracy)

This guide shows how to tell Bifrost how accurate a result must be, how to read the
accuracy that a solve reached, and what to do when a solve cannot reach it.

The examples use a fiber whose birefringence varies along its length, so that the
integration has work to do: a slightly elliptical core, a spin rate that varies
sinusoidally, two loops, and a catenary.

```@example accuracy
using Bifrost

path = PathModel()
straight!(path; length = 2.0)
bend!(path; radius = 0.05, angle = 4π)
catenary!(path; a = 0.5, length = 2.0)
labframe!(path; point = (6.0, 0.5, 0.0))

cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
spin = (offset = 0.0, amplitude = 2π * 3, wavenumber = 2π / 0.7, phase = 0.0)
model = FiberModel(path; cross_section = cross_section, T_ref_K = 297.15, spin = spin)
fiber = solve(model)
problem = PropagationProblem(fiber, 1550e-9; quantities = (:J, :J_dw, :dgd))
nothing # hide
```

## State the accuracy

Give [`solve`](@ref solve(::PropagationProblem)) the accuracy as
[`OutputBudgets`](@ref), in the units of the outputs:

- `J`, in radians, is an angle on the Poincaré sphere. It is at most ``\pi``.
- `J_dw`, in seconds, applies to the frequency derivative of the Jones matrix and to the
  differential group delay.

```@example accuracy
budgets = OutputBudgets(J = 1e-6, J_dw = 1e-20)
solution = solve(problem; budgets = budgets)
solution.dgd
```

Bifrost integrates the fiber more than once, tightening the tolerances of the integration
by a factor of 32 each time, and compares each run with the one before. It accepts a run
when the Jones matrix has moved by less than `J`, and both the derivative and the delay
have moved by less than `J_dw`, since the previous run. Without `budgets`, the budgets are
1° for `J` and 0.1 fs for `J_dw`.

## Read the accuracy reached

The solution records how far the accepted run moved from the run before it, in
`error_estimates`:

```@example accuracy
solution.error_estimates
```

Each entry is in the units of its budget: `J` in radians, and `J_dw` and `dgd` in seconds.
Each holds one value for each sample of the fiber, so a fiber without uncertain inputs has
one value. An entry for a quantity that was not computed is `nothing`, and a solve for
`:phase` alone has no estimates.

The runs themselves are in `solution.stats`. Each run records its tolerances and the
steps it took in each smooth stretch of the fiber. To see what the accuracy cost, list the
relative tolerance and the number of steps of each run:

```@example accuracy
[(run.params.rtol, sum(interval.accepted_steps for interval in run.intervals))
 for run in solution.stats]
```

For comparison, the default budgets need far fewer steps on the same fiber:

```@example accuracy
default_solution = solve(problem)
[(run.params.rtol, sum(interval.accepted_steps for interval in run.intervals))
 for run in default_solution.stats]
```

## Solve an uncertain fiber

No change is needed. When the fiber holds samples, Bifrost measures every sample
separately, and accepts a run only when every sample is within the budgets.
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) shows how to declare an
uncertain input.

```@example accuracy
using Distributions
using Random; Random.seed!(1) # hide

group = ParticleGroup()
newparticle!(group, "radius of the loops", Normal(0.05, 0.002))
draw, loop_radius_m = solve(group; nsamples = 50)

path = PathModel()
straight!(path; length = 2.0)
bend!(path; radius = loop_radius_m, angle = 4π)
catenary!(path; a = 0.5, length = 2.0)
model = FiberModel(path; cross_section = cross_section, T_ref_K = 297.15, spin = spin)

uncertain_problem = PropagationProblem(model, 1550e-9; quantities = (:dgd,))
uncertain_solution = solve(uncertain_problem; uncertainty = draw, budgets = budgets)
maximum(uncertain_solution.error_estimates.dgd)
```

The last line is the largest estimate among the 50 samples, in seconds. This example also
shows that a problem can be posed on a model instead of a fiber; the draw then goes to
this `solve`, which makes the fiber first.

## When the budgets cannot be met

A solve that cannot establish the budgets stops with a [`BudgetNotMetError`](@ref). It
never returns a result that missed them.

**If the budgets are tighter than the arithmetic allows**, the steps of the integration
shrink until they can shrink no further:

```@repl accuracy
solve(problem; budgets = OutputBudgets(J = 1e-12, J_dw = 1e-26))
```

The message names the segment in which the steps ran out. Loosen the budgets.

**If the runs are used up**, raise the limit with [`SolveLimits`](@ref). The limit is 4
runs unless stated. A solve returns the first run that agrees with the run before it,
the last allowed run included, and stops when the last allowed run does not agree. The
first run has nothing to compare against, so the limit must be at least 2:

```@repl accuracy
solve(problem; limits = SolveLimits(max_runs = 1))
```

Here the message carries no estimate, because the solve stopped after its only run.

## Solve at many wavelengths

[How to run on many threads](@ref how-to-run-on-many-threads) solves many wavelengths at
once.

## What the estimate does not cover

The estimate measures the integration and nothing else; [Numerics](@ref theory-numerics)
explains what it leaves out, and [Regime of Operation](@ref regime-of-operation) gives the
limits of the model itself.
