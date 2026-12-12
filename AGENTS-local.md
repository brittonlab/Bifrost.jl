Bifrost.jl — birefringence in fiber, a research and optical simulation toolkit. Julia, with
a thin Python guest boundary.

## Commands

- setup: the SessionStart hook runs `Pkg.instantiate()` for the root and `test/`, `uv sync`,
  and `pre-commit install`
- `test_smoke`: `$JULIA_BIN --project=. -e 'using Bifrost' 2>/dev/null`
- `test_targeted`: the file for the area you change, e.g.
  `$JULIA_BIN --project=test test/test_mcm_correctness.jl 2>/dev/null`; for an extension,
  `$JULIA_BIN --project=test/ext test/ext/runtests.jl 2>/dev/null`
- `test_full`: `$JULIA_BIN --project=test --threads=auto test/runtests.jl 2>/dev/null`, what
  CI runs on every PR to `main`. The extension tests in `test/ext/` run in CI when a file
  they depend on changes
- `test_format`: none yet — `.JuliaFormatter.toml` (margin 92) is configured, but no hook,
  CI job or command runs it

## Architecture and invariants

Layers, low to high (A ≤ B means B depends on A): `utils ≤ material ≤ fiber-cross-section ≤
fiber`, `geometry ≤ fiber`, `polarization-math ≤ geometry`, `polarization-math ≤
path-integral`. The core propagator solves
`dJ/ds = K(s)·J` for any callable generators `K(s)`, `Kω(s)`; the fiber layer assembles
those from geometry and cross section. Typical flow: author a `PathModel` and append
`labframe!` → bind a `FiberModel` → realize it with `solve` → solve a
`PropagationProblem` with output budgets.

Read on demand: `ARCHITECTURE.md` (structural map: file layout, dependency order, layer
summary, flow) · `memories/architecture-internals.md` (deep per-layer behavior and
invariants, agent-only) · `docs/src/developing.md` (extension guide, the code-organization
pattern, the full MCM compatibility contract) · `README.md` (scientific context and
installation). `.claude/SetupScriptForCloud.sh` is the authoritative copy of the cloud
environment's Setup Script (toolchain, network allowlist, environment variables), for
reference only: a change takes effect when a human pastes it into the environment dialog.

Invariants — changing one needs explicit discussion with the user:

- Keep `Manifest.toml` uncommitted (gitignored; CI rejects PRs that track the root one).
  The exception is a paper's own environment under `publications/`, which commits its
  manifest and takes Bifrost from the checkout it is in.
- Define every birefringence term on every segment-table row: a term whose mechanism is
  absent contributes a zero generator, never a gap.
- Let each segment declare its interior features in two kinds: discontinuities
  (`breakpoints_interior`), which every lane of an ensemble carries, and resolution limits
  (`breakpoints_resolution`), where the generator is smooth, which an ensemble takes from
  its nominal alone. Both merge with the segment edges and spin features into
  `fiber_breakpoints`, and the propagator never steps across one.
- Keep `path-integral.jl` lossless (Jones in SU(2)); gain and loss belong in a separate
  module.
- Use `phase_insensitive_error` for adaptive step-doubling, not raw matrix difference.
- Keep solver tolerances (`rtol`, `atol`, step controls) explicit API inputs, not hidden
  globals.
- Material spin, on `PathModel` and the legacy `PathBuilder` alike, is a constant or the
  named sinusoidal form, never a callable. Mechanical twist is a constant rate per
  segment; vary it with consecutive constant-twist segments.
- Preserve MCM compatibility on uncertain-input slots (`T_K`, bend/twist/tension/axis-ratio,
  segment shrinkage, a rotator's Jones matrix, per-entry eltype of `J`/`G`): no
  `Particles`-excluding annotations or
  `Float64(·)` coercions; branch-free, or reduced through the `_mcm_p*` reducers
  (`_mcm_pmean`, `_mcm_pmax`, `_mcm_pmin`; a new reducer, or any other route around this
  contract, requires authorization — see below); no `unsafe_comparisons`; no closed-form
  dense matrix exponentials; extend
  `test/test_mcm_correctness.jl` for any change. Full contract: `docs/src/developing.md`
  (MCM compatibility).
- Keep `src/bifrost_py` a thin guest-library boundary — forward only the exports of
  `Bifrost` (with `Bifrost.Plots` once loaded) and of `Distributions` and
  `TruncatedDistributions` (as `bf.dist`), never general Julia methods from `Main` or
  `Base`. Convert values by type, never per function:
  Python → Julia in `src/python-rules.jl`, Julia → Python in `src/python-boundary.jl`.

Extending: recipes for new path segments, meta, birefringence terms, materials and cross
sections are in `docs/src/developing.md`. A new birefringence term is defined on every
segment-table row and gets guardrail tests before physics tests; a new `AbstractPathSegment`
declares `_length_fields` in `path-geometry-perturb.jl`; meta interpretation belongs to the
consuming layer, so geometry carries meta it cannot interpret without erroring.

### Operating envelope

Hold these even where code guards are absent or looser. The code checks `V ≥ 1.0` and the
glass windows, refuses a bend radius only below 5 mm, and checks none of the other
conditions.

Run the model only within: single-mode `V < 2.405`; `V ≥ 1.0`, where the LP₀₁ eigenvalue
solve starts; weak guiding `Δn ≪ 1`; near-circular core `e² ≪ 1`; bend radius
`R ≫ r_cladding`; and the temperature and wavelength window of each glass in use:
germania-doped silica, 200–325 K and 1.3–1.7 µm; fluorine-doped silica, 293–303 K and
0.4–1.7 µm; pure silica, 30–325 K and 0.4–2.6 µm. The Regime of Operation page,
`docs/src/reference/regime-of-operation.md`, states the envelope for users; keep the two in
agreement.

Not covered: cladding noncircularity, non-concentric core, external stress, electric and
magnetic fields, polarization-dependent loss, and the effect of nonlinear scattering on
the polarization.

### Changes that require authorization

- The solver algorithm in `path-integral.jl` (step controller, error metric, exponential).
- The generator contracts: `generator_K`, `generator_Kω` and the per-row sums
  `_generator_K_row`, `_generator_Kω_row`.
- Any route around the MCM contract in the files it covers (`src/material/`,
  `src/fiber-cross-section/`, `src/geometry/path-geometry*.jl`, `src/fiber/fiber-path.jl`,
  `src/path-integral.jl`): evaluating per particle (`.particles`, a map over lanes,
  `bymap`, `register_primitive`), a new helper in `src/mcm-helpers.jl`, or a new
  reducer. A function MCM cannot lift is replaced by a branch-free approximation that
  throws outside its stated domain, not lifted lane by lane. `test/test_mcm_contract.jl`
  enforces this; its allowlist is the named exception.

### Conventions

- Prohibited dependencies, direct or indirect: WebIO.jl, PlotlyJS.jl.
- The git hooks are never skipped: no `--no-verify`, `git commit -n`, `core.hooksPath` or
  `SKIP`. A refusing hook is fixed at its cause, or the refusal is reported. The session
  hook `.claude/hooks/no-hook-bypass.py` refuses the commands that skip them.
- A test that draws from a `ParticleGroup` keeps the draw only for its sample count and
  identity and overwrites the values (`x.particles .= [...]`) with fixed, uneven ones
  inside the support. Only a test of the sampling itself draws live, after
  `Random.seed!(TEST_SEED)` (`src/utils/constants.jl`), and asserts no drawn value;
  `test/test_fixture_seed.jl` enforces the seed.
- Iterate with `eachindex`, not `length`, over vectors and tensors (rule
  JuliaIndexFromLength).
- Name with the semantic head first: broad concept left, narrower qualifiers right. Keep
  public APIs ASCII, reserving expressive unicode for internal physics math.
- Name a derivative by suffixing the differentiated variable onto the quantity: the
  derivative of `f` is `f_dx` (`_dω` for angular frequency, `_dV` for normalized
  frequency), never a leading-`d` form like `df_dx`. No prime notation in public APIs. ASCII
  in a public API wins over the suffix — a public field or function is `J_dw`, not `J_dω` —
  and `_dω`-style suffixes stay preferred for internal-only functions and variables.
- When refactoring physics-bearing APIs, keep the physics local and auditable: prefer
  repeated local bindings in symbolic unicode over broad helper abstractions, so the
  equations read cleanly.
- Documentation of every kind follows the `bifrost-docs` skill
  (`.claude/skills/bifrost-docs/SKILL.md`): manual pages, docstrings, source comments, and
  the examples, demos and plots in them. Read it before writing or changing any of these,
  a single docstring or comment during code work included. Where it departs from the
  playbook's Documentation section, the skill wins.
- Keep Julia environments to the root and the members of its workspace, `test/`,
  `test/ext/`, `test/benchmark/`, `test/human/` and `docs/`, which share one
  `Manifest.toml` and so one compiled Bifrost. Anything under `docs/` takes its
  dependencies from `docs/Project.toml`, the benchmarks from `test/benchmark/Project.toml`,
  and the human-review notebooks from `test/human/Project.toml`. A paper under
  `publications/` has its own environment, outside the workspace.
- Write a new notebook as a Pluto notebook (`.jl`); the `jupyter-notebook-guard` hook and
  CI refuse a new `.ipynb`. Notebooks under `docs/` activate `docs/`, paper notebooks
  their paper environment, and the human-review notebooks in `test/human/` and
  `test/reference-data/` activate `test/human/`; the notebook test refuses one anywhere
  else.
- Benchmarks (`test/benchmark/`) gate within a tolerance, not on exact counts: each case's
  adaptive solver steps and the bytes its fastest timed solve allocates may move 2 %
  (`STEP_TOLERANCE`, `BYTES_TOLERANCE` in `harness.jl`). Bytes repeat only to ~0.2 % and
  depend on the Julia version, the package manifest and the thread count, so their
  baseline names that environment and a run in another one skips the bytes gate. Wall
  time, GC activity and compile time are reported, never gated.
