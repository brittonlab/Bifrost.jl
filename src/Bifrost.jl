module Bifrost

import CommonSolve: solve
include("utils/constants.jl")

# Helper: export every public (non-underscore) binding defined directly in
# the calling submodule. Skips imported names from other modules and the
# submodule's own name. Call at the bottom of each submodule.
function _export_public!(mod::Module; exclude = ())
    self_name = nameof(mod)
    for n in names(mod; all = true)
        s = String(n)
        startswith(s, "#") && continue          # gensyms, anonymous funcs
        startswith(s, "_") && continue          # private convention
        n === self_name && continue
        n in exclude && continue
        n === :eval && continue
        n === :include && continue
        # Only export bindings defined in `mod` itself, not re-imports.
        isdefined(mod, n) || continue
        try
            owner = parentmodule(getfield(mod, n))
            owner === mod || continue
        catch
            # parentmodule may fail for some bindings (e.g. constants); export anyway.
        end
        Core.eval(mod, :(export $n))
    end
end

using MonteCarloMeasurements: Particles, StaticParticles, pmean, pminimum, pmaximum
include("mcm-helpers.jl")
using StaticArrays: SMatrix
include("ensemble-lanes.jl")
include("utils/show-helpers.jl")
include("utils/read-only-vector.jl")

"""
    inspect(path; title = "", fidelity = 1.0, nsteps = 50) -> PlotlyBase.Plot
    inspect(fiber::Fiber; λ_m, input_state = Canonical.V(), title = "",
            fidelity = 1.0, nsteps = 50) -> PlotlyBase.Plot

Interactive 3D inspector. `inspect(path)` takes a built `Path`: an arc-length
slider scrubs a cursor along the centerline, carrying a transported T̂/N̂/B̂
frame, a normal–binormal plane, and a spin-phase arrow, alongside a live
readout of `s`, position, curvature, geometric torsion, spin rate, and
accumulated spin phase.

`inspect(fiber)` takes a path-backed `Fiber` plus `λ_m` and additionally shows
a Poincaré-sphere inset tracking the output polarization state
`S(s) = stokes(J(s) * input_state)` along the same slider, color-graded by arc
length like the centerline.

Implemented by the `PathInspectorExt` package extension (load `PlotlyBase`
alongside Bifrost to render it). The inspector uses Plotly directly: the
slider and per-step readout are Plotly-native layout/frame constructs with no
`RecipesBase` equivalent, so `plot(path)` (`PlotsRecipesExt`) stays the static,
backend-agnostic centerline view, and `inspect(path)` is the Plotly-only
interactive diagnostic.
"""
function inspect end

module Constants
    include("utils/natural-constants.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module Utils
    import ..Bifrost: _mcm_pmin, _mcm_pmax, _mcm_allfinite, solve
    using Distributions
    using MonteCarloMeasurements: Particles
    # The module itself is bound for the Python guest boundary, which forwards its exports.
    import TruncatedDistributions
    using TruncatedDistributions: TruncatedMvDistribution
    include("utils/validation.jl")
    include("utils/particle-group.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module MaterialProperties
    using LinearAlgebra
    using Printf
    using InteractiveUtils: subtypes
    using ..Constants
    using ..Utils
    import ..Utils: _check_range
    import ..Bifrost: _mcm_allfinite, _mcm_pmin
    include("material/material-properties.jl")

    include("material/silica.jl")
    include("material/germania.jl")
    include("material/silica-germania.jl")
    include("material/silica-fluorinated.jl")

    # Every material file is included above; an incomplete material fails precompilation.
    _validate_material_apis()

    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

# A leaf of the layer order (only the MCM and display helpers above), defined ahead of
# PathGeometry because a rotator segment stores its `JonesMatrix`.
module PolarizationMath
    using LinearAlgebra
    using StaticArrays: SA, SArray, SMatrix, SVector, StaticArray, StaticMatrix,
                        StaticVector, similar_type, @SMatrix
    include("polarization/two-by-two.jl")
    import ..Bifrost: _mcm_pmean, _mcm_pmax, _mcm_pmin, _mcm_is_particles
    import ..Bifrost: _bifrost_show_compact, _bifrost_round
    include("polarization/math.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module PathGeometry
    using LinearAlgebra
    using StaticArrays: SVector, SMatrix
    import ..Bifrost: CONNECTOR_MIN_BEND_RADIUS_DEFAULT, CONNECTOR_JOINT_ANGLE_DEFAULT,
                      START_DEFAULT, START_TANGENT_DEFAULT, LAB_TANGENT_DEFAULT
    # Extend Base.position rather than shadow it, so callers that do
    # `using Bifrost.PathGeometry` keep `position(::Path, s)` working alongside
    # other Base methods.
    import Base: position
    # A rotator segment stores its rotation as a `JonesMatrix`, validated as SU(2) by
    # the polarization layer's own check.
    using ..PolarizationMath: JonesMatrix, MuellerMatrix, PolOperator,
                              _unitary_deviation2, _det_deviation2,
                              _jones_special_unitary
    # Geometry is scalar-only: no ensemble reductions are imported. The
    # predicate/site helpers support authoring normalization and the scalar-only
    # `build` guard (`_assert_scalar_spec`).
    import ..Bifrost: _mcm_is_particles, _mcm_particle_sites
    import ..Bifrost: _bifrost_show_compact, _bifrost_show_full, _bifrost_round,
                      _bifrost_describe_vector, _bifrost_describe_matrix,
                      _bifrost_list_compact, _bifrost_plural, _BifrostMetaRegistry,
                      _bifrost_meta_key!, _bifrost_show_meta_registry
    import ..Bifrost: _ReadOnlyVector
    # path-geometry.jl includes the connector files AND
    # path-geometry-meta.jl internally (the geometry layer's own code references
    # the meta vocabulary, so meta must load as part of it). We therefore do NOT
    # include path-geometry-meta.jl separately here — that would double-define
    # Nickname/MetaAdd/MetaMul.
    include("geometry/path-geometry.jl")
    # Material-agnostic field-MCM perturbation mechanism applied by `build` and
    # used by consuming layers (the fiber) for isotropic scaling. Included after
    # path-geometry.jl so its segment types and meta vocabulary are in scope.
    include("geometry/path-geometry-perturb.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module FiberCS
    using LinearAlgebra
    import ..Bifrost: FIBER_T_REF_K_DEFAULT
    using ..Constants
    using ..MaterialProperties
    using ..MaterialProperties: _check_range
    using ..Utils: ValidRange
    using InteractiveUtils: subtypes
    import ..Bifrost: _mcm_pmean, _mcm_pmin, _mcm_pmax, _mcm_iszero_all, _mcm_allfinite
    import ..Bifrost: _bifrost_show_compact, _bifrost_show_full, _bifrost_round
    include("fiber-cross-section/cross-section.jl")

    include("fiber-cross-section/step-index.jl")
    include("fiber-cross-section/presets.jl")
    include("fiber-cross-section/cross-section-report.jl")

    # Every cross-section file is included above; an incomplete cross section fails
    # precompilation.
    _validate_cross_section_apis()

    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module FiberPath
    using LinearAlgebra
    import ..Bifrost: FIBER_T_REF_K_DEFAULT, _PHYSICAL_FIBER_BEND_RADIUS_M_MIN,
                      LAB_OFFSET_DEFAULT
    using ..MaterialProperties
    using ..PathGeometry
    using ..Utils: ParticleGroupSolution
    # `_mcm_pmean` serves the model layer's nominal realization (a
    # result-summary reduction), never geometry placement.
    import ..Bifrost: _mcm_pmean, _mcm_iszero_all, _mcm_is_particles,
                      _mcm_nparticles, _mcm_particle_sites, _Lanes, _lanes_particles
    using ..PolarizationMath: _mul22, JonesMatrix
    import ..Bifrost: _bifrost_show_compact, _bifrost_show_full, _bifrost_round,
                      _bifrost_list_compact, _bifrost_plural
    # Internal cross-module references. The geometry-layer perturbation mechanism
    # (used by the fiber's thermal :T_K interpretation) and a couple of helpers
    # are underscore-prefixed and not exported.
    using ..PathGeometry: _scale_length_fields, _scale_inverse_twist_rate, _meta_without,
                          _length_fields, _build_scalar, _build_rows,
                          _bishop_basis,
                          _route_cell_index, _RowTable, _with_row,
                          _bend_axis_vector_at, _segment_is_straight,
                          _path_local_s,
                          _path_spin_phase, _path_twist_phase, _path_spin_rate,
                          _reconstruct_segment, _build_stage, _EmptyLabConnector,
                          _ArcConnector, _curvature_squared_integral,
                          _LabFrameConnectorSpec, _SinusoidalSpinRate,
                          _author_spin,
                          _physical_feature_breakpoints,
                          _segment_feature_positions, _JonesPerSample, _rotator_matrix
    # `Particles` appears here only as the eltype of stacked ensemble-generator
    # values (fiber-ensemble.jl); geometry placement stays scalar-only.
    using MonteCarloMeasurements: Particles
    using StaticArrays: SMatrix, @SMatrix
    using ..FiberCS
    using ..FiberCS: _cross_section_is_circular, _cross_section_label,
                    _birefringence_bending_coefficient, _tension_strain
    include("fiber/fiber-path.jl")
    # The unbuilt authored model and its scalar projections (scalarize); the
    # scalar-only geometry boundary is enforced here and in path-geometry.jl.
    include("fiber/fiber-model.jl")
    # The material (spin- and twist-rotating) frame the fiber is integrated in.
    include("fiber/material-frame.jl")
    # Particles-valued generators stacked from per-lane scalar fibers (the
    # one-path ensemble solve; see docs/src/solve-workflow.md).
    include("fiber/fiber-ensemble.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module PathIntegral
    using LinearAlgebra
    using Printf
    using ..Constants
    import ..Bifrost: START_DEFAULT, START_TANGENT_DEFAULT, LAB_TANGENT_DEFAULT
    using ..PathGeometry
    using ..PathGeometry: _SinusoidalSpinRate, _route_cell_index
    using ..FiberCS
    using ..FiberPath
    import ..FiberPath: scalarize
    using ..Utils: ParticleGroupSolution, NotComputedError, BudgetNotMetError
    import ..Bifrost: solve
    # PolarizationMath supplies the polarization state types the sweep layer
    # stores (JonesVector/StokesVector) and their conversion API; it must be
    # defined before this module (see the block order above).
    using ..PolarizationMath
    using MonteCarloMeasurements: Particles
    import ..Bifrost: _mcm_pmax, _mcm_is_particles, _Lanes,
                      _lanes_particles
    using ..PolarizationMath: _solve_2x2, _mul2x2, _mul22, _dgd_unchecked
    using StaticArrays: SMatrix, @SMatrix
    using ..FiberPath: _nominal_realization, _generator_K_material,
                       _generator_Kω_material, _material_frame, _generator_K_material_lanes,
                       _generator_Kω_material_lanes, _material_frame_lanes,
                       _rotate_in, _rotate_out, _material_periods,
                       _material_periods_lanes, _fiber_rotators, _fiber_rotators_lanes,
                       _require_labframe,
                       _ensemble_feature_breakpoints, _group_project_model,
                       _labframe_point, _model_particle_sites,
                       _fiber_scalar_model, _fiber_with_provenance, _sampled_fiber,
                       _fiber_uncertainty, _validate_retained_fiber, _EnsembleScanned
    import ..Bifrost: _bifrost_show_compact, _bifrost_show_full, _bifrost_round,
                      _bifrost_describe_vector, _bifrost_plural
    include("path-integral.jl")
    # The fiber layer's driver of the integrator: interval by interval in the
    # material frame.
    include("fiber/fiber-propagate.jl")
    # Fiber-facing results layer (typed results + model orchestration); lives
    # under src/fiber/ but joins this module because it drives the solver above.
    include("fiber/results.jl")
    include("fiber/output-budget.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

module Nonlinear
    using LinearAlgebra
    import ..Bifrost: FIBER_T_REF_K_DEFAULT
    using DataInterpolations
    using StaticArrays: SMatrix
    using ..Constants
    using ..MaterialProperties
    using ..FiberCS
    using ..FiberPath
    using ..Utils: UnsupportedPropertyError, BudgetNotMetError, ValidRange, _check_range
    # Polarization-resolved scattering transports light with the fiber driver's Jones
    # matrices and states its results in PolarizationMath's types.
    using ..PolarizationMath: JonesVector, JonesMatrix, StokesVector, CoherencyMatrix,
                              coherency, Canonical
    using ..PathIntegral: SolverParams, PropagationProblem, _fiber_jones_positions,
                          _validated_endpoints, _endpoint_lab_basis
    import ..Bifrost: _mcm_pmax, _mcm_pmin, _mcm_pmean, _mcm_particle_sites,
                      _mcm_is_particles
    include("nonlinear/nonlinear.jl")
    include("nonlinear/raman.jl")
    include("nonlinear/brillouin.jl")
    include("nonlinear/polarized-scattering.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

# Umbrella re-export: each core submodule's exported names are surfaced at
# the top level so `using Bifrost` is enough for typical use.
const NaturalConstants = Constants.NaturalConstants
const u::NaturalConstants = Constants.u

using .Utils
using .MaterialProperties
using .FiberCS
using .PathGeometry
using .FiberPath
using .PathIntegral
using .PolarizationMath
using .Nonlinear

for m in (Constants, Utils, MaterialProperties, FiberCS, PathGeometry, FiberPath,
          PathIntegral, PolarizationMath, Nonlinear)
    for n in names(m)
        n === nameof(m) && continue
        @eval export $n
    end
end

export NaturalConstants, u, solve

# Also export the submodule names themselves so callers can write
# `PG = PathGeometry` (or qualified `PathGeometry.X`) after `using Bifrost`.
export Constants, Utils, MaterialProperties, FiberCS, PathGeometry, FiberPath,
       PathIntegral, PolarizationMath, Nonlinear

export inspect

# Developer diagnostics live in a separate `Plots` submodule, opt-in via
# `using Bifrost.Plots`, so plain `using Bifrost` does not pull them into
# scope. Rendering itself belongs to `ext/PlotsRecipesExt.jl` (the public
# Plots.jl recipes) — what remains here is instrumentation that produces data
# for a human to look at, not figures.
module Plots
    using ..PathIntegral
    # Internal helpers used by the adaptive-step diagnostic.
    using ..PathIntegral: _frobenius_norm, _exp_cf4_step
    import ..Bifrost: _mcm_pmax
    include("fiber/adaptive-step-diagnostic.jl")
    import ..Bifrost: _export_public!
    _export_public!(@__MODULE__)
end

# The Python guest boundary, reached as `Bifrost.python_name` and so on;
# not exported, so `using Bifrost` does not bring it into scope.
include("python-boundary.jl")
include("python-rules.jl")

# Precompile the physical-fiber workflow used by the documented examples: a
# scalar fiber and a retained ensemble, each with Jones-only and sensitivity
# requests. Both twist forms exercise their distinct segment types.
using PrecompileTools: @setup_workload, @compile_workload
@setup_workload begin
    λ = 1550e-9
    xs = SMF28(ellipticity_axis_ratio = 1.02)
    author(twist) = let path = PathModel()
        straight!(path; length = 0.1, twist)
        bend!(path; radius = 0.05, angle = π / 4, twist)
        labframe!(path)
        path
    end
    @compile_workload begin
        group = ParticleGroup()
        newparticle!(group, "axis_ratio", Utils.Uniform(1.01, 1.03))
        draw, axis_ratio = solve(group; nsamples = 3)
        for twist in (nothing, 0.1)
            scalar = FiberModel(author(twist);
                                cross_section = xs, T_ref_K = 297.15, spin = 2.0)
            sampled = FiberModel(author(twist); cross_section = SMF28(ellipticity_axis_ratio = axis_ratio),
                                 T_ref_K = 297.15, spin = 2.0)
            for fiber in (solve(scalar), solve(sampled; uncertainty = draw))
                solve(PropagationProblem(fiber, λ; quantities = (:J,)))
                result = solve(PropagationProblem(fiber, λ; quantities = (:J, :J_dw)))
                dgd(ComplexF64[1 0; 0 1], result.J_dw)
            end
        end
    end
end

end # module Bifrost
