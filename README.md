# BIFROST

<img src="docs/src/assets/logo.svg" alt="Bifrost.jl logo" width="160" align="right">

[![Julia source coverage][coverage-badge]][coverage-report]
[![Docs: stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://brittonlab.github.io/Bifrost.jl-docs/)
[![CI](https://github.com/brittonlab/Bifrost.jl/actions/workflows/CI.yml/badge.svg?branch=main&event=push)](https://github.com/brittonlab/Bifrost.jl/actions/workflows/CI.yml)
[![Documentation](https://github.com/brittonlab/Bifrost.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/brittonlab/Bifrost.jl/actions/workflows/Documenter.yml)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25160271.svg)](https://doi.org/10.5281/zenodo.25160271)

[coverage-badge]: https://codecov.io/gh/brittonlab/Bifrost.jl/branch/main/graph/badge.svg
[coverage-report]: https://app.codecov.io/gh/brittonlab/Bifrost.jl

BIFROST (Birefringence In Fiber: Research and Optical Simulation Toolkit) is a
Julia codebase for simulating polarization mode dispersion in optical fibers.
Silica-based fibers whose core and/or cladding are doped with germania can be
simulated.

The simulator builds a continuous centerline path, binds it to a transverse fiber cross
section, and integrates a local Jones generator:

```math
\frac{dJ}{ds}=K(s,\omega)J,\qquad J(s_0)=I.
```

Propagation uses an adaptive fourth-order commutator-free exponential, Lie-group style
integrator, in a frame that turns with the fiber's spin and twist.
The adaptive controller never steps across path breakpoints, and its error
metric is insensitive to physically irrelevant global Jones phase.

📖 **[Documentation](https://brittonlab.github.io/Bifrost.jl-docs/)**

## Installation

To use Bifrost in your Julia project, install it from GitHub.

```julia
using Pkg
Pkg.add(url = "https://github.com/brittonlab/Bifrost.jl")
```

To run the tests and examples or use the Python API, work from a clone.

1. Install Juliaup, the Julia version manager.

   ```bash
   curl -fsSL https://install.julialang.org | sh
   ```

   Follow the on-screen instructions to add Juliaup to your PATH.

2. Install Julia 1.12 and set it as the default.

   ```bash
   juliaup add 1.12
   juliaup default 1.12
   ```

3. Clone the repository and set up its Julia environment.

   ```bash
   git clone https://github.com/brittonlab/Bifrost.jl.git
   cd Bifrost.jl
   julia --project=. -e "using Pkg; Pkg.instantiate()"
   ```

   Julia installs the dependency versions recorded in the workspace
   `Manifest.toml`. Start Julia in this environment with `julia --project=.`.

4. For the Python API and cross-library tests, set up Python with `uv` from the
   repository root.

   ```bash
   curl -LsSf https://astral.sh/uv/install.sh | sh
   uv sync
   ```

   `uv sync` creates `.venv/` with the versions pinned in `uv.lock`.

Load the package with `using Bifrost`. Plotting functions live in `Bifrost.Plots`.

## Quick Start

From the repository root, run the test suite:

```bash
julia --project=test -e 'using Pkg; Pkg.instantiate()'
julia --project=test --threads=auto test/runtests.jl
```

## Citing Bifrost.jl

If you use any version of Bifrost.jl, please cite Zenodo
[doi:10.5281/zenodo.25160271](https://doi.org/10.5281/zenodo.25160271).

## Documentation

[brittonlab.github.io/Bifrost.jl-docs](https://brittonlab.github.io/Bifrost.jl-docs/)

## Contributing

Fixes and reports are welcome. [`CONTRIBUTING.md`](CONTRIBUTING.md) says how to set up,
test and send a change; [`SECURITY.md`](SECURITY.md) says how to report a vulnerability.

## License

Bifrost is released under the [MIT License](LICENSE).
