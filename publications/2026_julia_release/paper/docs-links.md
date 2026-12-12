# Choosing what a mark links to

Every mark of the annotated edition links into the Bifrost manual: a section, a docstring
entry, an entry of the paper's Tests page, or a rendered figure notebook. A definition's
source is one hop further, by its docstring entry's "source" link. The `source-links`
skill, `publications/.agents/skills/source-links/SKILL.md`, gives the rule for choosing
the kind of mark and the target, and says how to write and check a mark. This file
records this paper's parts, its choices of target, the decisions where two kinds fit, and
the passages the manual does not state.

## The parts

| File | Role |
|---|---|
| `paper/main.tex` | The source. Inputs the marks and holds the journal switch. |
| `paper/sections/*.tex` | The text, where most marks sit. |
| `paper/figures/*.tikz` | TikZ figures. The names they show can be links. |
| `figures/smf28_table.jl` | Writes `paper/sections/smf28-table.tex`, whose footnotes hold marks. |
| `paper/link-anchors.tex` | Generated at render time: the address of every mark. |
| `paper/tools/hooks.sh` | Makes the generated inputs and the bibliography for the render. |

## Choices of target

- Eq. (K) is marked `_generator_K_row`, the function the solve runs to sum the four
  terms; `propagate_piecewise` is defined but never called by the fiber solve, so it is
  not marked.
- Rytov's law and Appendices A and B are derivations with no code behind them, and stay
  unmarked.
- The docstring of `SolverParams`, linked where Sec. numerics gives the default of the
  `∂ωJ` absolute tolerance, adds that a budgeted `solve` sets that tolerance from the
  `J_dw` budget, a thousandth of it, so the paper's 10⁻¹² s holds for `SolverParams` set
  directly.

## Decisions where two kinds fit

| Where | Mark | Decision | Why |
|---|---|---|---|
| software.tex:16 | `jumpto!` | section, connectors "The curve" | The sentence states the construction: two arcs of minimum radius joined by a straight. |
| software.tex:16 | `labframe!` | API | It introduces the call; the "lab output port" convention is reachable from the docstring. |
| software.tex:22 | `_author_spin` | section, how-to "Spin the fiber" | The marked function is internal; the sentence states what a user can specify. So is `_SinusoidalSpinRate`, demonstrations.tex:88. |
| software.tex:28 | `solve(problem)` | API | It introduces the call; the budget method is linked in Sec. numerics. |
| model.tex:58 | `StepIndexCrossSection` | section, `theory-materials-waveguide` | The sentence states the model's profile, not the type's use. |
| model.tex:58 | `SilicaGermaniaGlass`, `SilicaFluorinatedGlass` | section, `theory-materials-glass` | The glasses' data and windows are stated there. |
| model.tex:126 | `_ellipticity_term_local` | section, frame-and-gauge "Two axes, one frame" | The other candidate is the last paragraph of "Thermal stress around an elliptical core". |
| model.tex:180 | `spin_phase`, `twist_phase` | API | No section defines the two phases; their docstrings do. |
| numerics.tex:7 | `fiber_breakpoints` | section, numerics "Breakpoints" | The sentence defines the concept; the function is also public. |
| numerics.tex:49 | `SolverParams` | section, numerics "Choosing the step" | The sentence states the controller's limits. At numerics.tex:95 and 102 the same name gives defaults and links the API. |
| numerics.tex:118 | `_mcm_pmax` | section, "What the accuracy budgets promise" | An internal reducer behind the claim that every realization meets the tolerance, which that section states. |
| demonstrations.tex:155 | `_parallel_transport_local` | section, frame-and-gauge "2. Free propagation parallel-transports the field" | The other candidate is path-geometry "Example: helix vs. circular loops". |
| smf28 footnote | `cutoff_wavelength` | API | The docstring defines what the number means. |

## What the manual lacks

These passages carry `\src` or `\eqsrc` marks, because no section states them. Each
internal definition among their targets has its docstring entry on
`docs/src/paper-linked-internals.md`, the manual's page of the internal definitions a
publication links to.

| Where | Mark | What is missing |
|---|---|---|
| numerics.tex:79 | `_propagate_interval_sensitivity!` | Eq. (sens), `dG/ds = KG + K_ω J`; "A step that stays unitary" gives only the block exponential that integrates it. |
| numerics.tex:95 | `_generator_Kω_material` | That `∂ωK` is conjugated by the same rotation in the frame of the core. |
| model.tex:184 | `_scale_length_fields`, `_path_spin_phase` | That strain conserves a segment's spin and twist turns. |
| model.tex:257 | `β_shift_stress_bend` | Eq. (bendshift); "Shifts common to both polarizations" states the bend shift in words only. |
| model.tex:269 | `_β_sq_shift_bend_mode_factor` | The mode factor of the bend shift, Eq. (Gbend). |
| model.tex:284 | `_resolve_thermal_and_tension` | That the common phase accumulates over the stretched lengths. |
| appendices.tex:76 | `_frechet_2x2_coeffs` | The closed-form Fréchet coefficients. |

Once the manual states one of these, its mark can become a section mark. Two more marks
are `\src` by rule 4 of the skill's "Choosing the kind", as implementation details:
`sinhc` (appendices.tex:52) and `_sensitivity_update` (numerics.tex:89). The `\src` mark
of `cross_section_report` (software.tex:65) links a docstring of its own, so by rule 3 it
can become a `\docapi` mark.

On targets that exist:

- model.tex:113 lands on a section showing a visible "(TODO: cite a published derivation
  of the weight q_B …)" note.
- Four marks (numerics.tex 109–118) land on the developer page "The solve workflow", the
  only home of the ensemble mapping.
- The section "The bend axis: the double angle, and the $\kappa^2$ that cancels" of
  `docs/src/frame-and-gauge.md` has `@id frame-bend-axis`, since its slug holds `\kappa`,
  which a label in TeX cannot hold.

## Keeping the links valid

A link names its target, never a line of source:

- a docstring entry, by its binding and signature: a type,
  `#Bifrost.PathIntegral.OutputBudgets`; a method,
  `#CommonSolve.solve-Tuple%7BFiberModel%7D`, under the module that owns the generic
  function;
- a section, by its `@id`, `#birefringence-ellipticity`, or else the slug of its heading,
  `#Breakpoints`;
- a test, by the slug of the title fragment, `2026_julia_release-test-<file>-<slug>`;
- a notebook, by its name, `2026_julia_release-<notebook>`.

A docstring anchor moves when the documented method's signature changes, when the
docstring moves between a type, a method and the function, when the function changes
module, and when a type in the signature changes whether it is exported. A slug moves
when its heading is reworded; an `@id` only when it is edited. A posted PDF links the
manual's `vX.Y/`, which serves the newest `vX.Y.z`, so a patch release keeps every one of
these names, as [Release a PDF](../../README.md#release-a-pdf) says.

A manual built locally writes its pages as files, `numerics.html`; one built to be served
writes folders, `numerics/`. The renderer resolves the marks against the build whose
addresses the PDF uses.
