# [Internals linked from papers](@id paper-linked-internals)

The internal definitions, those whose names begin with an underscore, that a publication
about Bifrost links to. A paper's link to one of them leads to its entry here, and the
entry's "source" link opens the definition. They are not public API: each may change in a
new minor version, and keeps its name through the patch releases of one, because a
published paper links to its entry in that version's manual. The public names are in the
API reference.

## Paths

```@docs
Bifrost.PathGeometry._path_spin_phase
Bifrost.PathGeometry._scale_length_fields
```

## Cross sections

```@docs
Bifrost.FiberCS._β_sq_shift_bend_mode_factor
```

## Fibers

```@docs
Bifrost.FiberPath._resolve_thermal_and_tension
Bifrost.FiberPath._generator_Kω_material
```

## Propagation

```@docs
Bifrost.PathIntegral._propagate_interval_sensitivity!
Bifrost.PathIntegral._sensitivity_update
Bifrost.PathIntegral._frechet_2x2_coeffs
```
