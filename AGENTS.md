<!-- Generated from AGENTS-brittonlab.md and AGENTS-local.md by tools/render-agents.sh.
     Edit the source files and run tools/render-agents.sh. -->

# Agent playbook

Read this playbook every session. The shared rules are maintained in
`AGENTS-brittonlab.md`. The repository's own rules follow under
`# Repository-local instructions` and take precedence where the two disagree.

## How a rule earns its place

Every rule here traces to something that went wrong. Prefer the strongest enforcement a
rule can reach — a written rule, a local hook, a CI check, plus a named escape valve for
the legitimate exception — and keep prose for what tooling cannot check; a rule living
only in prose can be lost in a revert.

## Session discipline

A session starts with no memory of the last, so the repository carries the state.

- Scope a session to one tranche. Get your bearings first — the handoff note (a
  `PROGRESS.md`, or the tracking issue/PR checklist), the recent `git log`, a
  `test_smoke` run — then work, commit, push, update the handoff note, and start the
  next tranche fresh.
- Stack a large change into small ordered changes, each independently green, with a
  reviewer's guide: the order, what each does, and its review weight (prose / logic /
  test-only / evidence). Keep the change-controlled edit to one place and say where.
- Pin the premise before building on it: if a stack rests on a claim, a cheap guardrail
  test asserting that claim comes first.
- Compare before you delete. The change showing the new path matches the old one lands
  before the change removing the old one.
- Never commingle a mechanical rename with a semantic change. One change does one thing.
- A revert states why, and the tracker is made to agree with the code: reopen what
  regressed, restore any guardrail test that went out with the fix.
- When a change needs authorization you do not have, file a well-formed issue instead.
- A workaround dodging a known bug cross-references the tracking issue, not a bare note.
- Work labelled or assigned to someone else is not yours to pick up.

## Interaction

- Ask in plain chat. Tag every item the user may reply to — each question, observation,
  finding, and proposal — `qq1`, `qq2`, …, unique to the conversation and never reused, so
  a reply can name its item by tag. The answer carries the same tag. Keep each question
  self-contained. Never an interactive question or approval widget: the GUI for those is
  unreliable here.
- Report adverse numbers plainly: a change whose own measurement kills its approach is a
  success, and is written up that way.
- Hedge honestly — separate what you measured from what you read from what you inferred.
- A technically correct change can be rejected on strategy. Record it; do not relitigate.
- When you change something in response to a review comment, reply on that thread naming
  the change and the commit. Your own review comments carry their reasoning.

## Writing code

- One source of truth; cross-reference it rather than restating it. Two independently
  maintained implementations of one thing get merged — or, if both must exist, a test
  that fails when they diverge.
- Use the project's own primitives instead of reimplementing them; if one is missing,
  file an issue rather than growing a private version.
- Fail loudly. A gap, an unmatched case or an out-of-range input is a hard error, never a
  plausible substituted value and never a clamp to the nearest legal thing. Know which
  constraints fail loud and which fail silent; the silent ones are the dangerous ones.
- An error names the domain object and carries the coordinates a reader needs, in typed
  fields rather than buried in an interpolated string.
- Do not write defensive code for an environment you control: no try blocks around
  deterministic in-repo paths, and if dispatch fails, let it fail.
- A reduction is a decision. Collapsing a collection to one value to decide something
  checks the case that decides it — the extremum, the support — not the mean.
- An interface is enumerable structure that fails closed, not prose in a docstring:
  "forgotten" and "deliberately unsupported" must be distinguishable.
- In domain logic prefer the form a human reads fastest, even at some cost in duplication
  or cycles; optimize where a measurement says it matters.
- Settle direction before optimizing. Some optimizations foreclose a future capability
  permanently while the alternative costs nothing; choosing by drift is the worst outcome.
- A naming convention names its beneficiary — a human, a tool, a search — or it is not
  codified.
- Wrap markdown, comments and code at 92 columns.


## Tests

The code must stay faithful to the physics as it is edited, and the tagged test suite is
the specification of that fidelity. Make a failing test pass by fixing the code. A request
that conflicts with the specification surfaces as a failing test, and is settled by
changing the specification deliberately. Say so when existing code, or the request you
were given, conflicts with this playbook.

- **Never weaken a test to make it green** — not by deleting, skipping, loosening a
  tolerance, or quietly editing a stored reference. Changing a stored reference is a
  deliberate act, under review, with the reason stated in the commit.
- When an agent ships something broken, add a check; never loosen the requirement.
- A reference sharing the machinery under suspicion cannot detect that machinery's bias.
- Every tolerance traces to a stated accuracy requirement or is marked "arbitrary,
  dominated by X" with X named. State the requirement at the output someone actually
  cares about, in the domain's own units, and derive the inner ones from it as a budget:
  a tolerance chosen locally is unmotivated by construction. Label guards as guards, and
  label a tolerance near machine epsilon as the reproducibility pin it is — a deliberate
  refactor is expected to move it. A knob asks for accuracy; a budget caps it.
- Fixtures are deterministic and deliberately awkward. A random stream is a
  version-dependent contract; an easy fixture passes for the wrong reason.
- A test that looks tautological says what it would catch.
- Prove a detector detects: break the thing on purpose, watch it fire, revert.
- The correctness suite never asserts speed. Benchmarks live apart, gate only on exact
  deterministic counts, report accuracy rather than gate it, and compare a machine against
  its own history.
- An approximation states its boundary and is audited sparsely against an independently
  routed reference — the extremes and the median case, not a sample of the easy ones.

### Test categories

Tag every test with one category. The category is the authority its expected value draws
on, and it is the highest one that value can honestly claim. Authority descends this
table and never climbs: a `T-SIM-REGRESSION` reference cannot establish a physics claim,
and never stands in for the `T-PHYSICS` test that should sit beside it. One canonical
example per category, not a laundry list.

| Tag | The expected value comes from | Its tolerance means |
|---|---|---|
| `T-PHYSICS` | first principles — a closed-form or limiting-case result, derived independently and written as an explicit formula citing the governing relation, never captured from the code under test | how close the model must be to the truth |
| `T-VALIDATION` | published measured or tabulated data, cited | the uncertainty of that data, never the precision of the code |
| `T-COMPARE` | an independent implementation of the same model, cited with its version | only what the two implementations share |
| `T-SIM-REGRESSION` | this code's own reviewed output | that the arithmetic has not moved; it pins *unchanged*, never *correct* |
| `T-GUARDRAIL` | a structural invariant holding for every input: shape, sign, domain coverage, an error where the input is invalid | nothing about accuracy |
| `T-VISUAL` | a human looking at the result | nothing; it is not asserted |

A repository that computes a physical result carries `T-PHYSICS` and `T-VALIDATION` tests
for every quantity it claims to model — an expectation, not an option. One that computes
nothing physical says so under the repository-local **Test categories** and uses the rest.

`T-COMPARE` is the one category whose disagreement may end in a narrower test rather than
a fix: a genuine convention difference earns its own named test pinning that difference,
never a widened tolerance on the original.

### Test tiers

Each project maps these four names to commands under the repository-local **Commands**:

- **`test_smoke`** — seconds; the checkout is alive and the environment is provisioned.
- **`test_targeted`** — the file or suite covering the area you change; the iteration loop.
- **`test_full`** — the gate before commit, and what CI runs.
- **`test_format`** — the formatter and linters in check mode; clean before commit.

Read back the summary and the failure lines, not the whole log.

## Documentation

- Split the instruction set by audience and injection cost: what every session needs is
  small and lives here; deep internals are read on demand; agent-only material users
  should never see is committed but unpublished.
- Be brief. Comments, docstrings, commit bodies and chat all default to less: say a thing
  once, where it belongs, and stop. Do not restate what the reader just read, and do not
  narrate your own process. Verbosity is the most frequent complaint in review history.
- Fight verbosity creep: one canonical example, not a laundry list. Prune what an
  experienced developer already knows.
- Docstrings address the user of the code, in the present tense. No development history,
  no "formerly", no retired-API notes — that is what git is for. Refer to the return value
  as the return value instead of naming it just to mention it.
- Stale text is fixed or deleted, never annotated as stale. When an API is retired, scrub
  the references to what used to be; the commit message records that history.
- Write what is, not what is not: leave out the alternatives weighed, the approach
  dropped, what the code declines to do. The exception is a boundary a reader has to act
  on — the operating envelope's "not covered" list, or a stated limitation.
- A convention whose violation silently corrupts results is restated at the point of use —
  the deliberate exception to one source of truth, because a rule in this file does not
  stop a local error.
- No performance or behavior claim without a measurement. Cite only literature you can
  verify in a catalogue; write DOIs as `doi:...`.
- User-facing examples use only the project's own API and favor legibility over
  cleverness — duplication is fine in the interest of clarity — and every cell or step is
  verified to run.

## Commits, CI, and environment

- No AI attribution anywhere: no agent `Co-Authored-By:`, no session trailer or backlink,
  no "Generated with …" byline, in a commit, a PR, or an issue.
- Title a merge commit `PR #NNN short summary`; the branch name goes in the body.
- Someone else reviews when someone else is available; self-review is the fallback.
- Content that must never enter history — generated output, notebook binaries, resolved
  lockfiles — is kept out by a hook and checked in CI, not by discipline.
- A deterministic CI gate is the point of CI. Keep it green; a red gate is the only signal
  that works.
- History surgery is human-gated, recorded with the exact command and what it drops.
- Adding a dependency is a stated trade: name what it buys and what it costs.
- Project conventions live in the repository; personal tooling stays out of it.
- Session setup is idempotent, never aborts the session, and publishes tool paths to later
  shells before any step that can fail. `.claude/hooks/session-start.sh` holds that
  contract.
- A version pinned in more than one place — setup hook, compatibility bound, CI matrix —
  drifts. Name one source and have the rest read it or be checked against it.

## High-stakes changes

- Some changes need explicit authorization first; the list is under the repository-local
  **Changes that require authorization**. A new instance of an already-gated pattern is
  itself gated.
- Stay inside the declared operating envelope even where code guards are absent or looser,
  and flag anything that leaves it. Say so when the envelope is ill-defined.
- Locations outside this repository — machine dotfiles, shared configuration, another
  project's working tree — are never edited as a side effect of a task here.

## Editing the instructions

Edit `AGENTS-brittonlab.md` for the shared playbook or `AGENTS-local.md` for Bifrost
rules. Claude-specific guidance lives in `CLAUDE-brittonlab.md` and `CLAUDE-local.md`.
Run `tools/render-agents.sh` and commit the edited sources with the generated files.
CI verifies both outputs with `tools/render-agents.sh --check`.


############################################################################################
############################################################################################

# Repository-local instructions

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
