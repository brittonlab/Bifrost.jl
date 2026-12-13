# [Monte Carlo](@id utils)

```@meta
CurrentModule = Bifrost
```

## Declaring uncertain inputs

```@docs
ParticleGroup
newparticle!(::ParticleGroup, ::Any, ::Any)
```

## Drawing samples

```@docs
solve(::ParticleGroup)
ParticleGroupSolution
```

## Selecting one sample

Index `i` selects the same realization across the model inputs, the built fiber, and
the computed quantities in its propagation solution.

```@docs; canonical=false
scalarize(::FiberModel, ::Integer)
scalarize(::Fiber, ::Integer)
scalarize(::PropagationSolution, ::Integer)
```
