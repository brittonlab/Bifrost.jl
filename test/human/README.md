# Human-review notebooks

`test/human/Project.toml` is the environment for the Pluto notebooks a person reviews: the
two visual demos here and each paper's `human-review.jl` under
`test/reference-data/papers/`. It resolves Bifrost to the local checkout.

Open the two demos from the repository root:

```sh
julia --project=test/human -e 'using Pkg; Pkg.instantiate(); using Pluto; Pluto.run(notebook=["test/human/test_nonlinear.jl", "test/human/test_polarization.jl"])'
```

Pluto starts both notebooks and opens the first. Select the second from the Pluto home
page.

- [Nonlinear optics](test_nonlinear.jl) covers six Raman and Brillouin comparisons.
- [Polarization](test_polarization.jl) covers fiber geometry, propagation, uncertainty,
  wavelength sweeps, and the interactive path inspector. Drag a 3D scene to rotate it.
  Move the inspector slider to follow the fiber in arc length.

The notebooks store Julia source. Pluto renders the figures when the cells run.

To run a notebook headless, failing on any errored cell, and write its static HTML render
(to `tempdir()` unless a path is given; the render is never committed):

```sh
julia --project=test/human tools/pluto_export.jl \
    test/reference-data/papers/laming-1989-jlt-spun-fiber-sensors/human-review.jl
```

The render loads Pluto's frontend from cdn.jsdelivr.net when opened.
