# [Propagation](@id path-integral)

```@meta
CurrentModule = Bifrost
```

The module `Bifrost.PathIntegral`: the propagation problem and its solution, the accuracy
budgets, and the integrator beneath them.

| Requested quantity | Entry of the solution | Unit | Needs `labframe!` |
| :--- | :--- | :--- | :--- |
| [`:J`](@ref api-transfer) | `J`, the Jones matrix in the lab's basis | none | yes |
| [`:J_dw`](@ref api-transfer), with `:J` | `J_dw`, its derivative with respect to angular frequency | s | yes |
| [`:dgd`](@ref api-dgd) | `dgd`, the differential group delay | s | no |
| [`:phase`](@ref api-phase) | `phase`, the phase common to both polarizations | rad | no |

A quantity that was not requested holds a [`NotComputedError`](@ref) in its entry.

## Requesting quantities

```@docs
PropagationProblem
```

## Accuracy budgets and limits

```@docs
OutputBudgets
SolveLimits
SolverParams
```

## Solving a problem

```@docs
solve(::PropagationProblem)
```

## Solutions

```@docs
PropagationSolution
scalarize(::PropagationSolution, ::Integer)
```

## Integration diagnostics

```@docs
PropagationRun
PropagatorStats
Bifrost.Plots.collect_adaptive_steps(::Any, ::Float64, ::Float64, ::AbstractMatrix)
Bifrost.Plots.StepRecord
```

## Integrator operations

```@docs
align_global_phase(::AbstractMatrix, ::AbstractMatrix)
phase_insensitive_error(::AbstractMatrix, ::AbstractMatrix)
sensitivity_phase_insensitive_error(::AbstractMatrix, ::AbstractMatrix, ::AbstractMatrix, ::AbstractMatrix)
exp_jones_generator(::AbstractMatrix)
exp_block_upper_triangular_2x2(::AbstractMatrix, ::AbstractMatrix)
sinhc(::Any)
pmd_generator(::AbstractMatrix, ::AbstractMatrix)
```

## Errors

```@docs
BudgetNotMetError
NotComputedError
FiberStepUnderflowError
LabPortError
ParticleSolveError
StepUnderflowError
```
