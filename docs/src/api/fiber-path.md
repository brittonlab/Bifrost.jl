# [Fibers](@id fiber-path)

The module `Bifrost.FiberPath`: the model that joins a path to a cross section, the fiber
that solving a model gives, and the local birefringence of a fiber. Its sign conventions
are on the [Conventions](@ref conventions) page.

An uncertain value in a model holds one sample for each fiber, and the samples of all the
uncertain values in a model correspond by position: sample `i` of each belongs to fiber
`i`. [`scalarize`](@ref) selects fiber `i`.

```@autodocs
Modules = [Bifrost.FiberPath]
Order = [:type, :function, :constant]
Filter = api_entry
```
