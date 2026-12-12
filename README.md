# BIFROST

<img src="docs/src/assets/logo.svg" alt="Bifrost.jl logo" width="160" align="right">

[![Docs: stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://brittonlab.github.io/Bifrost.jl-docs/)
[![CI](https://github.com/brittonlab/Bifrost.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/brittonlab/Bifrost.jl/actions/workflows/CI.yml)
[![Documentation](https://github.com/brittonlab/Bifrost.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/brittonlab/Bifrost.jl/actions/workflows/Documenter.yml)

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

Bifrost is not yet in Julia's General registry. Install it from this repository.

To use Bifrost in your own Julia project, add it by its URL:

```julia
using Pkg
Pkg.add(url = "https://github.com/brittonlab/Bifrost.jl")
```

To run the tests and examples, or to use the Python API, work from a clone:

1. Install Juliaup, the julia version manager:

   ```bash
   curl -fsSL https://install.julialang.org | sh
   ```

   Follow the on-screen instructions to add Juliaup to your PATH.

2. Install julia 1.12 and set it as the system-wide default:

   ```bash
   juliaup add 1.12
   juliaup default 1.12
   ```

3. Clone the repository and set up its julia environment:

    ```bash
    git clone https://github.com/brittonlab/Bifrost.jl.git
    cd Bifrost.jl
    julia --project=. -e "using Pkg; Pkg.instantiate()"
    ```
    You subsequently activate the environment using `julia --project=.`

    The resulting julia environment consists of the following.
    ```
    Bifrost.jl/
    ├── Project.toml    # declared dependencies
    └── Manifest.toml   # exact dependency graph
    ~/.julia/           # global package cache
    ```

4. Setup python support using `uv`. This supports the pythonic API for BIFROST
   and the full test suite's cross-library comparisons.
    ```bash
    curl -LsSf https://astral.sh/uv/install.sh | sh
    cd Bifrost.jl
    uv sync
    ```

    The resulting python environment consists of the following.
    ```
    Bifrost.jl/
    ├── pyproject.toml  # declared dependencies
    ├── uv.lock         # exact resolved versions
    └── .venv/          # python environment
    ```

Bifrost is a julia module. Add it to source files with `using Bifrost`. Plotting functionality
is segregated in a second module called `Bifrost.Plots`.

## Quick Start

From the repository root, run the test suite:

```bash
julia --project=test -e 'using Pkg; Pkg.instantiate()'
julia --project=test --threads=auto test/runtests.jl
```

## Citing Bifrost.jl

If you use Bifrost.jl in your work, please cite it. The metadata, in the Citation File
Format, is in [`CITATION.cff`](CITATION.cff); GitHub's "Cite this repository" button reads
it. In prose:

> P. R. Banner, P. Shahi, and J. W. Britton, Bifrost.jl, version 1.0.0,
> https://github.com/brittonlab/Bifrost.jl

## Documentation

[brittonlab.github.io/Bifrost.jl-docs](https://brittonlab.github.io/Bifrost.jl-docs/)

## Contributing

Fixes and reports are welcome. [`CONTRIBUTING.md`](CONTRIBUTING.md) says how to set up,
test and send a change; [`SECURITY.md`](SECURITY.md) says how to report a vulnerability.

## License

Bifrost is released under the [MIT License](LICENSE).
