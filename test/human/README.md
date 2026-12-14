# Human-review notebooks

From the repository root, start Pluto in the visual test environment.

```sh
julia --project=test/human -e 'using Pkg; Pkg.instantiate(); using Pluto; Pluto.run()'
```

Open the [nonlinear optics](test_nonlinear.jl) or [polarization](test_polarization.jl)
notebook in Pluto. The [paper comparisons](../reference-data/papers/) use the same
environment. For a headless run that checks every cell and exports HTML, use the
[notebook exporter](../../tools/pluto_export.jl).
