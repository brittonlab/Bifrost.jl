# [Fibers](@id fiber-path)

```@meta
CurrentModule = Bifrost
```

The module `Bifrost.FiberPath`: the model that joins a path to a cross section, the fiber
that solving a model gives, and the local birefringence of a fiber. Its sign conventions
are on the [Conventions](@ref conventions) page.

An uncertain value in a model holds one sample for each fiber, and the samples of all the
uncertain values in a model correspond by position: sample `i` of each belongs to fiber
`i`. [`scalarize`](@ref scalarize(::Fiber, ::Integer)) selects fiber `i`.

## Fiber models

```@docs
FiberModel
FiberModel(::PathModel)
particle_count(::FiberModel)
scalarize(::FiberModel, ::Integer)
```

## Building a fiber

```@docs
solve(::FiberModel)
Fiber(::FiberModel)
Fiber(::PathBuilder)
```

## Built fibers

```@docs
Fiber
particle_count(::Fiber)
scalarize(::Fiber, ::Integer)
temperature(::Fiber, ::Real)
tension(::Fiber, ::Real)
fiber_breakpoints(::Fiber)
```

## Local birefringence

```@docs
generator_K(::Fiber, ::Real)
generator_K(::Fiber, ::StepIndexCrossSection, ::Real)
generator_Kω(::Fiber, ::Real)
generator_Kω(::Fiber, ::StepIndexCrossSection, ::Real)
linear_birefringence_generator(::Any, ::Any, ::Any)
circular_birefringence_generator(::Any)
```

## Phase

```@docs
common_mode_phase(::Fiber)
β_shift_common_mode(::Fiber, ::Real, ::Real)
```

## Errors

```@docs
ConnectorReferenceLengthError
FiberBendRadiusError
MaterialPeriodError
```
