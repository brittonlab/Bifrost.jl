# Developing

This page is the source of authority for contributor workflow, extension recipes, and
the Monte Carlo Measurements (MCM) compatibility contract. Repository-root files such as
`AGENTS.md` and `ARCHITECTURE.md` summarize the hard invariants for agent tooling and
cross-reference this page.

## Development setup

Install Julia and instantiate the project environment as described in the repository
`README.md` (Installation section).

### Development environments

Bifrost is not registered in any Julia registry — the root `Project.toml` *is* the
package, so `julia --project=. -e 'using Pkg; Pkg.instantiate()'` works directly there.
Everything under `docs/` uses `docs/Project.toml`. The human-review notebooks, in
`test/human/` and under `test/reference-data/`, use `test/human/Project.toml`:

```bash
julia --project=test/human -e 'using Pkg; Pkg.instantiate()'
```

Both resolve Bifrost to this checkout through a `[sources]` entry, so they instantiate
from a fresh clone. Each Pluto notebook activates its own environment. The test suite
uses `test/Project.toml`.

Documentation of every kind, including docstrings and comments in the source, follows the
`bifrost-docs` skill in `.claude/skills/bifrost-docs/`.

### Git hooks (required after cloning)

Install the repository's git hooks, which check each commit, its message, and each push:

```bash
uv sync
uv run pre-commit install --install-hooks -t pre-commit -t commit-msg -t pre-push
```

Because pre-commit installs into `.git/hooks/`, this repo does not set `core.hooksPath`.
If `pre-commit install` reports *"Cowardly refusing to install hooks with `core.hooksPath`
set"*, a stale custom hooks path is lingering from an older checkout — clear it with
`git config --unset-all core.hooksPath`, then re-run the install.

## Running the tests

Run the Julia test suite from the repository root, as CI does:

```bash
julia --project=test --threads=auto test/runtests.jl
```

The package extensions in `ext/` have their own suite, with the packages that load them:

```bash
julia --project=test/ext --threads=auto test/ext/runtests.jl
```

The root workspace includes `test/`, `test/ext/`, `test/benchmark/`, `test/human/`,
and `docs/`. Every member resolves into the one `Manifest.toml` at the root, so all of them
load the same compiled Bifrost.

Tests are classified by the taxonomy in `AGENTS.md` (`T-PHYSICS`, `T-VALIDATION`,
`T-COMPARE`, `T-SIM-REGRESSION`, `T-GUARDRAIL`, and `T-VISUAL`); place new tests in one of
those categories and follow its standard. Any change that touches an uncertain-input code
path must add or extend an MCM test — see [Testing MCM changes](@ref) below.

## Building the documentation

Documentation is built with [Documenter.jl](https://documenter.juliadocs.org). Source
markdown lives under `docs/src/`; `docs/make.jl` defines the build and navigation. A
GitHub Actions workflow (`.github/workflows/Documenter.yml`) rebuilds and deploys the
site to GitHub Pages when manually dispatched:

```bash
gh workflow run Documenter.yml --repo brittonlab/Bifrost.jl --ref main
```

Build the docs locally, from the repository root:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

The rendered site is written to `docs/build/` (open `docs/build/index.html`).

## Code organization

Use this pattern for paired value/derivative quantities in the material, cross-section, and
fiber layers:

```julia
"""
    _quantity(args...)
    quantity(args...)
    quantity_dω(args...)

Short description of the physical quantity.

`quantity` returns ... in SI units.
`quantity_dω` returns ... in SI units.
"""
function _quantity(args...)
    # Bind local physical symbols explicitly.
    # Compute both the value and derivative from the same nearby expression.
    return (x, x_dω)
end

quantity(args...) = _quantity(args...)[1]
quantity_dω(args...) = _quantity(args...)[2]
```

The private `_quantity` method owns the calculation; the public value and derivative
accessors are compact tuple selectors. Do not introduce response structs, style-dispatch
markers, or derived-quantity bags to carry intermediate physics unless there is a concrete
need beyond pairing a value with its derivative. Name derivatives for the differentiated
variable (`_dω` for angular frequency, `_dV` for normalized frequency); avoid prime notation
in public APIs. Document the private implementation and its accessors in one
Documenter-compatible block, and state returned SI units directly.

## Extending Bifrost

The package is layered with strictly hierarchical dependencies —
material ≤ cross section ≤ fiber, geometry ≤ fiber — with the propagation layer
consuming callable generators. See `ARCHITECTURE.md` for the layer-to-file map. Each
extension point below names the layer it belongs to.
Whatever you add, write code that satisfies the
[MCM compatibility](@ref mcm-compatibility) contract from the start: retrofitting
`Particles` support is much harder than designing for it.

### Adding a path segment

Geometry layer (`src/geometry/`).

1. Define a struct as a subtype of `AbstractPathSegment` with a
   `meta::_ReadOnlyVector{AbstractMeta}` field (and a `twist::TwistRate` field if it
   carries mechanical twist), an outer constructor taking the other fields positionally
   in declaration order plus a `meta` keyword (field meta, strain and model projection
   rebuild a segment through it), and a `Base.show`. The constructor stores
   `_meta_read_only(meta)`, so the segment's meta cannot change once it is constructed.
2. Implement the local-geometry interface tabulated in the `AbstractPathSegment`
   docstring — `arc_length`, `curvature`, `geometric_torsion`, `position_local`,
   `tangent_local`, `_curvature_vector_local`, `_parallel_transport_local`,
   `_normal_local`, `_binormal_local`, `end_position_local`, `_end_frame_local` — in
   closed form, in the segment's local frame (start at the origin, heading `+z`).
3. Declare `_length_fields` in `path-geometry-perturb.jl`: the fields an isotropic strain
   multiplies. The fallback errors, so a forgotten declaration fails loudly. Declare
   `breakpoints_interior` and `breakpoints_resolution` as well, empty where the segment
   has no such points; neither has a fallback. Each returns sorted, unique arc lengths in
   meters, measured from the segment's start, strictly inside the segment; on a fiber built
   from a `PathModel`, a point at or beyond an end stops the solve with an error. A fiber
   built from a `PathBuilder` checks neither, reads only `breakpoints_resolution`, and of
   `breakpoints_interior` only a connector's joints, so a jump declared only as interior
   is stepped across there without an error. Declare every narrow feature the segment
   has: a jump in curvature, torsion or twist, and any variation on a scale much shorter
   than the segment, such as a catenary's vertex. The step-doubling error estimate sees
   only the points a step samples, and by default (`SolverParams(warm_start = true)`) an
   interval starts with the step the previous interval ended on, which after a long
   straight can be as long as the straight. An undeclared narrow feature is then stepped
   over and the result is wrong without any error. `CatenarySegment` is the model: its
   vertex and the points `a·2^k` either side are resolution limits.
4. If the segment's curvature is identically zero, add
   `_segment_is_straight(::YourSegment) = true`.
5. A connector-like segment, whose shape depends on where it is placed, stays unresolved
   when authored and resolves in `_resolve_at_placement(seg, pos, frame_mat)`, which
   `build` calls with the entry position and construction frame. `JumpTo` is the model:
   it resolves into an arc–straight–arc connector, declares
   `_length_fields(::JumpTo) = ()`, errors in `_scale_length_fields` (the fiber strains
   it by passing a length to `build` through `connector_lengths`, which its expansion
   joint realizes), and errors on every geometry query until built.
6. Add a verb on `PathBuilder` that appends through `_append_segment!`, so the segment
   joins the current spin run; add it to the list of verbs that `PathModel` forwards in
   `path-geometry.jl`, or a user of `PathModel` cannot reach it; and add guardrail tests in
   `test/test_path_geometry.jl`.

A zero-length segment is a point: it keeps its row in the segment table, routing skips it,
and its entry coordinate `u0[c]` is a breakpoint of the solver grid. `RotatorSegment` is
the model of a lumped element built this way. Its Jones factor never enters `K(s)`; the
fiber layer collects it on the grid (`_fiber_rotators`, `_fiber_rotators_lanes` keyed on
the nominal grid) and it rides into `_propagate_fiber_frame` as a lumped jump at that
breakpoint, in the transported frame. An uncertain rotator's Jones matrix has `Particles`
entries. Projecting onto sample `i` rebuilds it as that sample's matrix, which the
deterministic constructor checks in SU(2). The mean of rotations is not a rotation, so
the nominal holds the marker `_JonesPerSample` instead: the site stays on the grid, and
`_rotator_matrix` throws if the nominal's matrix is read.

### Adding a birefringence term

Fiber assembly layer (`src/fiber/fiber-path.jl`). `generator_K` and `generator_Kω` route
a coordinate to its segment-table row and sum that row's birefringence terms in
`_generator_K_row` and `_generator_Kω_row`.

1. Write `_<effect>_term_local`, the effect's 2×2 traceless generator at local arc length
   `sl` in a row's placed segment. It is defined on every row and contributes a zero
   generator where the mechanism is absent, never a gap. Write `_<effect>_term_local_ω`
   for its `∂ω` when it depends on ω beyond a per-row factor.
2. Put a factor that depends only on (λ, T) in `_generator_brackets`, which evaluates it
   once per row; the term applies the position-dependent geometry.
3. Add the term to both row sums. The material-frame generators (`material-frame.jl`)
   and the lane generators (`fiber-ensemble.jl`) are built on `generator_K` and
   `generator_Kω`, so they need no edit.
4. If the effect has features inside a segment that a step must not straddle, declare
   them in that segment type (`src/geometry/path-geometry.jl`): a jump in
   `breakpoints_interior`, which every lane of an ensemble carries, and a smooth but
   short-scale variation in `breakpoints_resolution`, which an ensemble takes from its
   nominal. Segment edges are breakpoints already.
5. Add guardrail tests *before* physics tests, and extend
   `test/test_mcm_correctness.jl` if the term takes an uncertain input.

Changing the generator contracts (`generator_K`, `generator_Kω` and the row sums
`_generator_K_row`, `_generator_Kω_row`) requires user authorization — see `AGENTS.md`.

### Adding a material

Material layer (`src/material/`).

Define every method in `MATERIAL_PROPERTY_API` (`src/material/material-properties.jl`)
for the new type, with untyped non-material arguments. A property the model does not
cover throws `UnsupportedPropertyError` (see `silica-fluorinated.jl`), and a material with
no validity restrictions declares `runtime_range(::M) = NamedTuple()`. A missing method
fails precompilation with `MaterialAPIError`.

Implement `_refractive_index(material, λ, T_K)` returning `(n, n_dω)`. The public
`refractive_index(material, λ, T_K)` and `refractive_index_dω(material, λ, T_K)`
accessors select the corresponding tuple element. For Sellmeier-form materials the
helpers in `src/material/material-properties.jl` (`_sellmeier_index_from_coefficients`,
`_sellmeier_index_from_coefficients_dω`, and the `_evaluate_sellmeier_*` utilities for
parameter-dependent coefficients) do the heavy lifting; see `silica.jl` and
`germania.jl` for worked examples. Routing all spectral evaluation through the
Sellmeier helpers also gives `Particles` compatibility for free; the helpers are
branch-free and coercion-free.

### [Adding a cross section](@id developing-cross-section)

Cross-section layer (`src/fiber-cross-section/`).

The base interface lives in `src/fiber-cross-section/cross-section.jl`; use
`step-index.jl` as the model implementation. Define every method in
`CROSS_SECTION_API` for the new type, with untyped non-cross-section arguments. Among
them, `mode_single_V_min` and `mode_single_V_max` state the range of normalized frequency
over which the type's model of the fundamental mode holds; give each its source beside
it. A method the type does not model throws `UnsupportedPropertyError`, and a missing
method fails precompilation with `CrossSectionAPIError`. Parameters of the core, such as
a single index or a single radius, stay on the concrete type: they do not generalize
across core profiles. A cross section converts material
properties into guided-index, dispersion, nonlinearity, and local birefringence response
coefficients, and must keep operating wavelength a per-query argument rather than
stored state.

### Integrating along a fiber independently of the solver

A reference that integrates the Jones equation along a fiber without the solver, such as
a test, splits its grid at [`fiber_breakpoints`](@ref). The curvature of a connector jumps
where an arc meets its straight, and at the joints of its expansion joint, and a grid split
only at the edges of segments integrates across those jumps. This reference takes
exponentials of the generator at the midpoints of 2000 steps in each interval, and
compares the product, in the lab basis, with the Jones matrix of the solver:

```@example reference
using Bifrost, LinearAlgebra

path = PathModel()
straight!(path; length = 0.5)
bend!(path; radius = 0.1, angle = π / 2)
jumpto!(path; point = (1.5, 0.6, 0.1), incoming_tangent = (1.0, 0.0, 0.0),
        min_bend_radius = 0.05)
straight!(path; length = 0.5)
labframe!(path; point = (3.0, 0.3, 0.1), min_bend_radius = 0.05)
cross_section = SMF28(; ellipticity_axis_ratio = 1.001)
fiber = solve(FiberModel(path; cross_section, T_ref_K = 297.15))
λ = 1550e-9
K = generator_K(fiber, λ)
J = solve(PropagationProblem(fiber, λ; quantities = (:J,))).J

lab_basis(s) = (frame = bishop_frame(fiber.path, s);
                [frame.bishop_e1[2] frame.bishop_e2[2];
                 frame.bishop_e1[3] frame.bishop_e2[3]])

function reference(grid; steps = 2000)
    U = Matrix{ComplexF64}(I, 2, 2)
    for k in 1:length(grid)-1, i in 0:steps-1
        h = (grid[k+1] - grid[k]) / steps
        U = exp(h * Matrix(K(grid[k] + (i + 0.5) * h))) * U
    end
    return lab_basis(grid[end]) * U * lab_basis(grid[1])'
end

segment_edges = unique(Bifrost.breakpoints(fiber.path))
(split_at_segment_edges = Bifrost.phase_insensitive_error(reference(segment_edges), J),
 split_at_fiber_breakpoints =
     Bifrost.phase_insensitive_error(reference(fiber_breakpoints(fiber)), J))
```

On this path, with its two connectors, the grid split at the segment edges departs from the
solver by 3e-4 in the phase-insensitive error, and the grid split at the breakpoints agrees
to about 1e-12.

## [MCM compatibility](@id mcm-compatibility)

Bifrost propagates measurement uncertainty with
[MonteCarloMeasurements.jl](https://github.com/baggepinnen/MonteCarloMeasurements.jl)
(MCM): an uncertain input is a `Particles` ensemble that flows through the entire
computation, so one simulation yields a distribution of outputs. This only works if
every function on the path of an uncertain value lifts through `Particles`. This section
is the contract for keeping it that way.

### What must lift

`Particles` may arrive on these inputs:

- temperature: the user sets uncertainty through the thermal `:T_K` segment
  annotation; `T_ref_K` is a deterministic baseline.
- bend, twist, tension, and axis-ratio properties,
- segment shrinkage and field-level `MetaAdd`/`MetaMul` perturbations,
- a rotator's Jones matrix, which is realized sample by sample,
- the per-entry element type of the Jones matrix `J` and sensitivity `G`.

The files on those paths — all of `src/material/`, `src/fiber-cross-section/`,
`src/geometry/path-geometry*.jl`, `src/fiber/fiber-path.jl`, and
`src/path-integral.jl` — must obey the rules below on every uncertain-input slot.

### The rules

1. **No annotations or coercions that exclude `Particles`.** `Particles <: Real`
   but not `<: AbstractFloat`, so `::Float64` or `::AbstractFloat` on an
   uncertain-input slot silently excludes the ensemble. Leave those slots
   unannotated. Never coerce with `Float64(·)` on a path that may carry
   `Particles`: promotion does the right thing, coercion destroys the ensemble.
2. **No per-particle branching.** A conditional on a `Particles` value is an error
   (which branch would the ensemble take?). Either write branch-free code (`sign`,
   `flipsign`, `clamp`, elementwise arithmetic), or reduce to a representative scalar
   first and branch on that. Choose the reduction for the decision: use
   `_mcm_pmax` when every sample must pass and `_mcm_pmean` only for a deliberate
   nominal reference. Loop bounds and quadrature limits must be deterministic
   `Float64`.
3. **No generic dense linear algebra on `Particles` matrices.** `LinearAlgebra.exp`
   (Padé with pivoting), `opnorm`, and `eigvals` hit code paths that do not lift. 
   Bifrost implements private variants that work with MCM.
   For example `exp_jones_generator` and
   `exp_block_upper_triangular_2x2` (a closed-form Fréchet derivative of the 2×2
   exponential) for propagation, and [`dgd`](@ref) for DGD extraction.
4. **Choose reductions deliberately.** A nominal reference can use a mean, but
   control-flow decisions that must hold for every sample, including step acceptance
   and output-budget checks, use the worst sample. Results such as accumulated phase
   or coefficients retain the full ensemble. Explain each reduction at the decision.
5. **Length-changing meta is resolved per lane, not on the breakpoint grid.** The
   breakpoint partition is deterministic `Float64` (control flow), but a segment whose
   physical length is uncertain (`:T_K`, `:tension`) must still contribute each lane's
   full physical length to *results*. Every lane builds its own scalar geometry,
   connectors included, and the ensemble generator maps each lane's segment onto the
   shared nominal grid by the stretch `τ_cj = A_cj/L0c` (a number per lane); see
   Stages 1 and 3 of [The solve workflow](@ref solve-workflow). Do not reintroduce a
   path that integrates over the nominalized segment length only.
6. **No unsafe comparisons.** Do not use `MonteCarloMeasurements.unsafe_comparisons`;
   tests and library code must make every reduction from `Particles` explicit at the
   comparison or control-flow site.

`test/test_mcm_contract.jl` enforces these rules in the files listed above. It refuses
`.particles`, the lane maps `bymap` and `register_primitive`, construction of `Particles`
or `StaticParticles`, and the raw reducers of MonteCarloMeasurements, such as `pmean` and
`pmaximum`; it also pins the set of helpers in `src/mcm-helpers.jl`. Use those helpers
instead: `_mcm_pmean`, `_mcm_pmax`, and `_mcm_pmin` to reduce, and `_mcm_iszero_all` for
a guard on an absent mechanism, which skips a term only when it vanishes in every sample.
A new helper, a new reducer, or any evaluation sample by sample needs
the maintainer's authorization, and the test's allowlist is where an authorized
exception is recorded.

### Ensemble-wide adaptive decisions

The adaptive step controller makes one decision per step for the whole ensemble — it
cannot take half a step for some particles and a full step for others. `_mcm_pmax`
collapses the error metric via `pmaximum`, so the worst-case particle drives the step
size. A mean is not sufficient for a decision that must hold for every sample.

The fiber layer hands the solver an ensemble as lanes (`_Lanes`, `src/ensemble-lanes.jl`):
one static 2×2 per lane, each advanced by the scalar kernels, with `_mcm_pmax` taking
the worst lane. A `Particles`-valued generator through the same solver gives the same
bits — `test/test_mcm_correctness.jl` pins it — so a solver kernel stays elementwise
and branch-free under both.

### Testing MCM changes

`test/test_mcm_correctness.jl` is the primary MCM suite; thermal, tension, and
perturbation coverage also lives in `test/test_fiber_thermal.jl`,
`test/test_fiber_tension.jl`, and `test/test_path_geometry_perturb.jl`. When you touch
an uncertain-input code path, extend one of these (or add a new MCM test) so the change
is exercised with `Particles` inputs, not just `Float64`.

Conventions:

- do not wrap MCM test blocks in `MonteCarloMeasurements.unsafe_comparisons`;
- structural invariants ("breakpoints are sorted and deduplicated") should reduce
  uncertain values explicitly through `_mcm_pmean`, `_mcm_pmax`, or a documented
  nominalized scalar;
- compare `pmean` of a `Particles` result against the nominal `Float64` baseline.
