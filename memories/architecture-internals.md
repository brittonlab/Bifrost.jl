# Architecture internals

Agent-facing deep reference: per-layer behavior and invariants, low to high.
`ARCHITECTURE.md` maps these layers to files and gives the one-line summary; this file is
the detail. (The human-facing extension guide is `docs/src/developing.md`.)

## Geometry layer

Files: `geometry/path-geometry.jl`, `-connector-solve.jl`, `-connector-arc.jl`,
`-meta.jl`, `-perturb.jl`.

- `PathModel` is the physical-fiber authoring interface. It starts at the lab
  origin with tangent `+x`; `labframe!` appends a physical connector to the
  output port offset by `LAB_OFFSET_DEFAULT` from the nominal pre-connector endpoint,
  with tangent `+x`; an explicit global point is supported. H and V are `+y` and `+z` at
  both ports. Material spin belongs to `FiberModel`: a constant or named sinusoid with
  group-aligned uncertain parameters.
- The retained `PathBuilder` (mutable) is the legacy authoring spec:
  `PathBuilder(; point, outgoing_tangent)` sets the start state; the verbs
  `straight!`, `bend!`, `helix!`, `catenary!` and `jumpto!` append segments; `spin!` opens
  a spin run. `Fiber` binds it, `FiberModel` deep-copies it. `build(pb; material_factors)
  → Path` is the immutable built form.
- Builder fields: `segments`; `spin_run` (1:1 with `segments`, an index into
  `spin_rates`); `spin_rates` (`spin_rates[1] = nothing` is the implicit run before the
  first `spin!`, left empty when `spin!` comes first). A positional constructor exists for
  reconstruction (model projection, the fiber's strain pass) and checks the run indices.
- `build`: `_assert_scalar_spec`; at least one segment; field-level `MetaAdd`/`MetaMul`
  naming a segment's own fields applied to every segment (`path-geometry-perturb.jl`), so
  there is no unperturbed build. "Nominal geometry" means the build of
  `_nominal_realization(model)` — every ensemble value at its mean, field meta and strain
  applied like any other realization. Then **one placement loop** over all segments:
  `_resolve_at_placement` (a `JumpTo` becomes an arc–straight–arc `_ArcConnector` from
  its global target expressed in the local construction frame; a target within 1e-12 m
  of the entry is a `ConnectorInfeasibleError` of kind `:target_coincides_with_start`,
  raised as a `:placement` `BuildSiteError`), the construction frame
  `[N, B, T]` is chained, and `E1` is advanced by `_parallel_transport_local` from the
  `_initial_frame_from_tangent` anchor. The table is filled in the same pass.
- `JumpTo` is unresolved geometry: its geometry queries error ("call build()"),
  `_length_fields(::JumpTo) = ()`, `_scale_length_fields(::JumpTo, …)` errors (the fiber
  strains a connector by re-solving it), `_apply_field_meta(::JumpTo)` passes through. A
  connector may sit anywhere, any number of times, with segments after it.
- The construction frame continues through the whole path: an `axis_angle` placed after a
  connector is measured in the continued construction frame.
- `Path` table: parallel arrays `seg` (`PlacedSegment`: resolved segment, `origin`,
  `placement_frame`, entry `bishop_e1`), `u0`, `L0`, `twist_entry`, `spin_run`,
  `spin_rate`, `spin_phi0`, `spin_material0`, `spin_dmds`. One row per authored segment
  in build order, zero-length segments included, never reordered or filtered: row `c` is
  authored segment `c` and is the cross-lane alignment key. The typed `Float64` columns
  give the generator hot path concrete inference. Finite rows tile `[0, L]` and carry the
  propagation; routing (`_route_cell_index`) and the ensemble stretch skip zero-length
  rows; `_path_local_s` saturates into the row. Accessors: `_path_spin_phase`,
  `_path_twist_phase`. Every point query (`position`, `bishop_e1`, `spin_phase`, …) routes
  through the table, so it reads the same floats the generators do; `breakpoints` reads the
  table too.
- Spin runs: the rate (`nothing`, a constant, or the named sinusoid of run-local
  material arc length, normalized to Float64 parameters or `Particles` where authored)
  lives in material coordinate. A `Path` stores it in one column typed
  `Union{Nothing, Float64, _ScalarSinusoid}`. `material_factors` (one glass strain factor `F`
  per segment, from the fiber) sets `spin_dmds = 1/F` and the running `spin_material0`,
  so `:T_K`/`:tension` conserve the turns over each segment. `spin_phi0` carries
  the phase across runs; a run starts at a segment boundary, so it adds no breakpoint.
  `spin_rate(::Path, s)` is `0.0` where the run has no spin.
- `BuildSiteError(index, segment, stage, cause)`: `_build_stage` wraps exactly
  three sites — `:field_meta` and `:placement` in `build`, `:strain` in the fiber's
  `_resolve_thermal_and_tension` — and rethrows a nested `BuildSiteError` unchanged.
  A fourth stage, `:placement_unstrained`, is a `:placement` failure of the unstrained
  build that reads the connector lengths of a strained fiber, restaged by the fiber's
  `_build_unstrained`; the geometry in its cause is the unstrained fiber's.
  `segment` is the authored segment; spec-level errors (no segment, `Particles` in a
  build) are not wrapped. `ParticleSolveError` carries it as its `cause`.
- Silent cases (pre-existing, unguarded): a zero-length `straight!` followed by any
  segment yields NaN frames (`_end_frame_local` uses `sign(0) = 0`), so a zero-length row
  must be last; a straight's length is signed, so a strain factor `τ < 0` builds a
  reversed straight without error.
- **Invariant:** construction is scalar-only. `build` rejects any ensemble (`Particles`)
  value — segment fields, meta payloads, start state, connector targets, rates — with a
  pointed error; uncertainty is resolved on the model (`FiberModel` → `scalarize`) before
  any placement or connector math runs.
- **Invariant:** the geometry layer carries any meta it cannot interpret and never errors
  on it — in particular it never references `:T_K`. Interpreting foreign meta is a consuming
  layer's job (the fiber).
- **Invariant:** `bishop_e1`/`bishop_e2`/`bishop_frame` expose the parallel-transported
  (Bishop) pair — zero twist about the tangent, continuous along the whole path by
  construction (one placement loop); the bend axis is the projection of
  `curvature_vector` onto it. Geometric torsion is a shape diagnostic with no optical
  role (see `frame-and-gauge.md`).
- The `AbstractMeta` vocabulary (`Nickname`, `MetaAdd`, `MetaMul`) lives in
  `path-geometry-meta.jl` and makes no reference to fiber. Material spin is
  authored on `FiberModel`, or with `spin!` for legacy builders, not as meta.

## Material layer

File: `material-properties.jl`. Encodes intrinsic optical material properties and provides
the spectral responses and derivatives DGD calculations need. `MATERIAL_PROPERTY_API` is
the required method roster; `_validate_material_apis()` walks every `AbstractMaterial`
subtype at the end of the `MaterialProperties` module body, so an incomplete material fails
precompilation with `MaterialAPIError`. There is no `runtime_range` fallback.

## Cross-section layer

Files: `fiber-cross-section/cross-section.jl` (base) plus concrete cross sections. Encodes
transverse step-index geometry and converts material properties into guided-index,
dispersion, nonlinearity, and local birefringence response coefficients.

## Fiber assembly layer

File: `fiber/fiber-path.jl`, with `fiber-model.jl` and `fiber-ensemble.jl`.

- `solve(FiberModel(path::PathModel; cross_section, T_ref_K, spin))` realizes a
  physical `Fiber`. A sampled fiber retains its group and ordered scalar fibers;
  `scalarize(f, i)` selects one before accessing its path or cross section.
  The legacy `Fiber(pb::PathBuilder; ...)` builds the authored path once, and
  `Fiber(path::Path; ...)` binds an already-built path.
- Sole interpreter of `:T_K` and `:tension` meta (`_resolve_thermal_and_tension`): each
  strained segment's `_length_fields` scale by `τ = (1 + α_lin·ΔT)·(1 + ε)` and its twist
  rate divides by `τ`; the meta stays on the segment so `temperature(f, s)`/`tension(f, s)`
  recover it. `α_lin = cte(cladding, T_ref_K)` and `E` are looked up only when needed.
  Both keys are `MetaAdd` only: they combine as `0·Π(mul) + Σ(add)`, so a `MetaMul` of
  either key on any segment throws at `:strain` (`_checked_factor`).
  The per-segment factors go to `build(resolved; material_factors)` for the spin columns.
- Connector strain: when any segment carries `:T_K`/`:tension` meta (present, whatever
  its value: `_carries_strain_meta`), every connector (`JumpTo` and the lab connector)
  holds the arc length `F·L0` through its expansion joint (passed to `build` as
  `connector_lengths`). `F` is the connector's own strain factor: `τ` for a `JumpTo`
  carrying its own `:T_K`/`:tension`, with twist `twist/τ`, and `1.0` for every other
  connector. `L0` is its arc length, joint at its nominal angle, in **one nominal
  (unstrained, field meta applied) build of the whole path**. Upstream strain moves its
  entry, and the joint angle absorbs it. A zero-length lab connector has no joint, so
  strain that opens a gap to its lab point throws. With no strain meta on any segment,
  no connector has a joint. Connector meta is an allow-list —
  `Nickname`, `MetaAdd(:T_K)`, `MetaAdd(:tension)` — anything else errors
  (`_validate_connector_meta`).
- Keeps operating wavelength a per-query argument rather than `Fiber` state.
- Assembles the fiber-level generators `K(s)` and `Kω(s)` (bend, twist, ellipticity,
  tension) with all axes expressed in the transported frame.
- Generators are assembled per table row in a **reference coordinate** `u`, the row's
  interval `[u0, u0+L0]`. On a scalar build `L0` is the physical length, so `τ ≡ 1` and
  `u` is physical arc length; the ensemble remaps each lane onto the nominal rows with
  `τ_cj = L0_j[c]/L0_nom[c]`, so moving segment boundaries are never collapsed onto a
  nominal grid.
- Uncertainty never reaches a built path: the model is scalarized per aligned
  particle index before each particle's own scalar build. `fiber-ensemble.jl`
  stacks the retained lanes' scalar generators on the nominal table, row-aligned
  by index. `ParticleGroupSolution` records the declared draw, not the origin of
  each numerical field.

## Propagation layer

Files: `path-integral.jl`, `fiber/output-budget.jl`, `fiber/results.jl`.

- Solves `dJ/ds = K(s)J` with adaptive step-doubling, fourth-order commutator-free
  exponential integration (`_exp_cf4_step`), the coupled sensitivity system for `G = ∂ωJ`,
  and DGD from `J` and `G`. The fiber layer integrates each interval in the material frame
  (`fiber/material-frame.jl`, driven by `fiber/fiber-propagate.jl`); an ensemble is lanes
  of static 2×2s (`ensemble-lanes.jl`). A helix row with a constant spin rate repeats in
  that frame, so the driver integrates one period and raises it to the power of the whole
  periods (Floquet), for an ensemble only where every lane shares the period; the general
  integrator knows nothing of periods.
- Uses breakpoint-aware interval decomposition to avoid integrating across discontinuities,
  and must not step across a path segment or spin-run boundary.
- `PropagationProblem` requests `J` and optionally `J_dw` at one wavelength.
  Its budget-controlled solve compares successive output values for every lane,
  retaining the effective controls, interval counts and measured differences.
  These estimates do not include shared upstream numerical errors. The lower-level
  fixed-control solver retains its phase-insensitive local error metric.
- `_fixed_budget_run` and `_solve_case` provide the shared single-run machinery for
  output-budget refinement, fixed-control regression fixtures and scalar accuracy
  audits. Public propagation uses `PropagationProblem` and output budgets; callers
  schedule independent wavelengths over retained fibers.

## Presentation layer

Three tiers, all opt-in. `ext/PlotsRecipesExt.jl` (weakdep `RecipesBase`) holds the
Plots.jl recipes — static and backend-agnostic. `ext/PathInspectorExt.jl` (weakdep
`PlotlyBase`) holds `inspect(path)`, the interactive slider-driven inspector, which
bypasses the recipe pipeline because `RecipesBase` has no portable hook for it.
`fiber/adaptive-step-diagnostic.jl` (`Bifrost.Plots`, not public API) records
step-controller data and renders nothing itself. PlotlyJS.jl and WebIO.jl are
prohibited (see `AGENTS.md`); PlotlyBase alone covers the interactive cases.
