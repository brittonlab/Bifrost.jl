# Docstrings, before and after

Four docstrings for the propagation entry points, each as it stood and as revised. The
revisions say what each argument is and what the caller gets, give units, name the errors,
and link to the method they mean.

## `PropagationProblem`

Before:

```julia
"""
    PropagationProblem(input, lambda_m; quantities)

Describe a one-wavelength fiber propagation without realizing or propagating
the input. Request `:J`, `:J_dw` (with `:J`), `:dgd`, or `:phase`.
The scalar observables `:dgd` and `:phase` can be requested without a terminal
lab-frame connector.
"""
```

After:

```julia
"""
    PropagationProblem(input, lambda_m; quantities)

Describe the propagation of light of wavelength `lambda_m`, in meters, through `input`, for
[`solve`](@ref solve(::PropagationProblem)) to carry out. `input` is a `FiberModel`, which
`solve` builds into a `Fiber`, or a `Fiber`, which `solve` reuses, as across a wavelength
sweep. The wavelength is a single number, never an uncertain one.

`quantities` is a tuple naming the outputs to compute:

  - `:J`, the Jones matrix;
  - `:J_dw`, the derivative of the Jones matrix with respect to angular frequency, which
    is requested together with `:J`;
  - `:dgd`, the differential group delay (DGD); and
  - `:phase`, the phase common to both polarizations.

The Jones matrix is reported in laboratory axes, so `:J` requires a path that ends in
[`labframe!`](@ref). `:dgd` and `:phase` do not.
"""
```

## `OutputBudgets`

Before:

```julia
"""
    OutputBudgets(; J = deg2rad(1), J_dw = 0.1e-15)

Requested output convergence: `J` is a Poincare rotation in radians, and
`J_dw` is measured in seconds. These estimates do not bound shared upstream
geometry, frame, spin-integration, or material errors.
"""
```

After:

```julia
"""
    OutputBudgets(; J = deg2rad(1), J_dw = 0.1e-15)

Set the accuracy [`solve`](@ref solve(::PropagationProblem)) must reach in each output.
`solve` repeats the propagation with tighter integration tolerances until two successive
results agree within these budgets, for every sample of an uncertain fiber:

  - `J`, in radians, at most π: the rotation angle on the Poincaré sphere between the two
    results' Jones matrices.
  - `J_dw`, in seconds: both the Frobenius norm of the change in `J_dw` and the change in
    DGD.

This agreement measures only the integration. It cannot reveal errors that both runs
share, in the path's geometry, its frame, the spin angle, or the material data.

See [Output-budget propagation](@ref).
"""
```

## `SolveLimits`

Before:

```julia
"""
    SolveLimits(; max_runs = 4)

Limit the number of propagation runs used to establish the output budgets.
"""
```

After:

```julia
"""
    SolveLimits(; max_runs = 4)

Cap the number of propagations [`solve`](@ref solve(::PropagationProblem)) runs to reach
the [`OutputBudgets`](@ref). Each run is compared with the one before it, so a solve needs
`max_runs` of 2 or more. The first run that agrees with its predecessor within the budgets
is returned, the last allowed run included; if the last allowed run does not agree, the
solve fails with a [`BudgetNotMetError`](@ref).
"""
```

## `solve` for a `PropagationProblem`

Before:

```julia
"""
    solve(problem::PropagationProblem; uncertainty = nothing,
          budgets = OutputBudgets(), limits = SolveLimits())

Realize or reuse the fiber and refine propagation until the requested output
differences pass. Jones matrix requests validate the lab ports. DGD and phase
are scalar observables available without a terminal lab frame. The returned
estimates do not bound shared upstream numerical errors.
"""
```

After:

```julia
"""
    solve(problem::PropagationProblem; uncertainty = nothing,
          budgets = OutputBudgets(), limits = SolveLimits())

Compute the quantities `problem` requests and return them as a
[`PropagationSolution`](@ref). The Jones matrix `J` and its derivative `J_dw` are in
laboratory axes, with H along +y and V along +z, at both ends of the fiber.

Bifrost (1) builds the `Fiber` from the problem's `FiberModel`, or reuses its `Fiber`;
(2) when `:J` is requested, checks that the path ends in [`labframe!`](@ref), failing with
a [`LabPortError`](@ref) otherwise; and (3) repeats the propagation, tightening the
integration tolerances, until two successive results agree within `budgets`. It fails
with a [`BudgetNotMetError`](@ref) if the results stop converging or `limits` is reached
first.

When a `FiberModel` has uncertain inputs, pass as `uncertainty` the draw that
`solve(group; nsamples)` returns first. A `Fiber` already carries its draw.

See [Output-budget propagation](@ref).
"""
```
