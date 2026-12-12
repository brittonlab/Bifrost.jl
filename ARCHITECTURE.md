# Project Structure

A high-level schematic — keep it that way; do not grow it into an exhaustive file
inventory. Deep per-layer behavior, the code-organization pattern, extension recipes, and
the MCM contract live in `docs/src/developing.md` (read on demand); the terse agent
playbook, test taxonomy, and invariants live in `AGENTS.md`.

```text
.
├── AGENTS.md                        [2]
├── ARCHITECTURE.md
├── README.md                        [3]
├── Project.toml
├── src                              [8]
│   ├── Bifrost.jl                   [17]
│   ├── path-integral.jl             [11]
│   ├── polarization                 [16]
│   ├── material                     [9]
│   ├── geometry                     [10]
│   ├── fiber-cross-section          [12]
│   ├── fiber                        [13, 14]
│   ├── utils                        [22]
│   └── bifrost_py                   [18]
├── ext                              [21]
├── publications                     [24]
├── test                             [19]
│   └── human                        [15, 23]
├── docs                             [7]
└── output                           [20]
```

- [2] Terse agent playbook (physics fidelity, tests, invariants, authorization, regime).
- [3] Primary project overview and scientific context.
- [7] Documenter.jl documentation, research references, and source material.
- [8] Active Julia source tree and solver architecture.
- [9] Standalone material models and refractive-index behavior.
- [10] Standalone path construction and differential geometry.
- [11] Generic adaptive propagation for callable Jones generators.
- [12] Cross-sectional fiber optics and local birefringence responses.
- [13] Path-backed fiber assembly and generator construction.
- [14] Opt-in solver diagnostics (`fiber/adaptive-step-diagnostic.jl`, the `Bifrost.Plots`
  submodule) — instrumentation that records data for a human to inspect, not figures.
- [15] Human-facing diagnostic and plotting helpers.
- [16] Where polarization math is defined: the `PolarizationMath` module
  (`polarization/math.jl`) — polarization state types and conversions consumed by the
  propagation and output-budget layers.
- [17] Top-level module wiring the layers together.
- [18] Python package — a guest-library boundary (see `AGENTS.md`); its Julia half is
  `src/python-boundary.jl` (Julia → Python) and `src/python-rules.jl` (Python → Julia).
- [19] Julia tests.
- [20] Output of demo methods and generated visual artifacts.
- [21] Package extensions for plotting.
- [22] Layer-agnostic constants, validation, and `ParticleGroup` sampling provenance.
- [23] `test/human/Project.toml`: the Julia environment for the human-review notebooks,
  here and under `test/reference-data/`. Everything under `docs/` uses
  `docs/Project.toml`.
- [24] Papers about Bifrost, one folder each, whose figure notebooks run in the paper's
  environment. `README.md` holds the procedures every paper shares, `tools/` what the
  papers share in code, and `demo/` the worked example of how a paper links to the manual.

## Architectural Intent

- `PolarizationMath` precedes `PathGeometry` in `src/Bifrost.jl` because a rotator segment
  stores its `JonesMatrix`, and `PathIntegral` because sweep results store polarization
  states. (The layer dependency ordering itself lives in `AGENTS.md`.)
- Keep the core propagation API usable with any callable `K(s)` and `Kω(s)`; fiber-facing
  request and output-budget orchestration lives in `fiber/`.
- Support continuous / function-valued geometry, not only fixed segment grids; spin is a
  constant or the named sinusoid.
- Keep lossless Jones propagation isolated from any future gain/loss model.
- Preserve MCM compatibility on uncertainty-carrying paths.

## Standalone Building Blocks

These files are useful on their own:

| File | Standalone role |
| --- | --- |
| `material-properties.jl` | Material constants and spectra; no path or fiber geometry. |
| `path-geometry.jl` | 3D path construction and geometric queries; no optics. |
| `path-integral.jl` | Adaptive propagation for callable `K(s)`/`Kω(s)` generators. |
| `utils/natural-constants.jl` | Physical constants (`Constants`); no dependencies. |
| `utils/validation.jl` | Range validation and `UnsupportedPropertyError` (`Utils`); no deps. |

The fiber layers combine them: `fiber-cross-section/` adds step-index optics and
birefringence responses (`cross-section.jl` base + concrete cross sections);
`fiber/fiber-path.jl` binds path geometry to a cross section and assembles bend/spin `K`
and `Kω`.

## Layered Design

Per-layer behavior and invariants are detailed in `memories/architecture-internals.md`.
In brief, low to high:

0. **Geometry** (`geometry/`) — builds and queries 3D paths. One placement loop resolves
   the `jumpto!` and lab-port connectors and transports the
   parallel-transported (Bishop) frame, so that frame is continuous by construction.
   Construction is scalar-only and carries meta it cannot interpret without erroring.
1. **Material** (`material/`) — intrinsic optical properties and the spectral derivatives
   DGD needs.
2. **Cross section** (`fiber-cross-section/`) — transverse step-index geometry → guided
   index, dispersion, nonlinearity, and local birefringence coefficients.
3. **Fiber assembly** (`fiber/fiber-path.jl`) — binds authored geometry to a cross section,
   is the sole interpreter of thermal `:T_K` meta, and assembles `K(s)`/`Kω(s)` in a
   per-segment reference coordinate. `FiberModel` is realized per particle, retaining
   each physical fiber and its declared `ParticleGroupSolution`.
4. **Propagation** (`path-integral.jl`, `fiber/output-budget.jl`) — solves
   `dJ/ds = K(s)J` and its frequency sensitivity. `PropagationProblem` requests one
   wavelength and output quantities; its solution records lab-basis values, endpoint
   frames, measured output differences, controls, and run statistics. Fixed-control
   fiber routines remain internal for regression fixtures and benchmarks.

## Runtime Flow

1. Author a `PathModel` and append `labframe!` for the output port.
2. Bind it into `FiberModel(path; cross_section, T_ref_K, spin)` and call
   `solve(model)`, supplying the realized group for uncertain inputs.
3. Solve `PropagationProblem(fiber, λ; quantities = (:J, :J_dw))` using output budgets;
   broadcast over wavelengths to reuse the realized fiber.
4. Calculate observables from the returned numerical matrices, and plot values or
   polarization states against caller-supplied coordinates.

For extension recipes, the code-organization pattern, and the MCM contract see
`docs/src/developing.md`; for the test taxonomy, invariants, and authorization gates see
`AGENTS.md`.
