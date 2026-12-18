using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em6, TEST_ARB_1em8, TEST_GUARD_ROUNDING
using Bifrost: TEST_PIN_REPRODUCIBILITY
isdefined(@__MODULE__, :_fixture_lane_run) || include("fixed_lane_fixture.jl")
isdefined(@__MODULE__, :_paths_identical) || include("path_equality_fixture.jl")
using Bifrost.PathIntegral: exp_jones_generator, SolverParams, _fixed_budget_run,
                            _initial_budget_params
using Bifrost.PathIntegral: _propagate_piecewise, _propagate_piecewise_sensitivity
# Fixed-control checks use retained scalar or coupled-lane numerical primitives.
# Original empirical fixtures carry no claim of public uncertainty provenance.
using Distributions: Normal, Uniform
using MonteCarloMeasurements
using MonteCarloMeasurements: Particles, pstd

# MCM correctness suite for the scalar-only-geometry architecture.
#
# Uncertainty lives on the *model* (`FiberModel`); geometry and connectors are
# scalar-only. The ensemble execution (docs/src/solve-workflow.md) realizes every
# aligned particle index as its own scalar fiber (`scalarize(model, j)` → build:
# its own trajectory, connector solutions, and phases) and integrates all lanes
# side by side in one sensitivity solve on the nominal reference grid.
#
#   * SECTION 1 — shared gold-standard harness. Not a solver test: the oracle side
#     authors each scalar model directly from bare values and never touches
#     `scalarize`, while the ensemble side reaches its lane geometry through the
#     structural walker. The comparison guards the projection machinery —
#     `scalarize(model, i)` ≡ independent scalar authoring for every container shape
#     (each segment type's fields, meta payloads, start state, connector
#     targets, rates, cross-section fields) — plus joint index alignment and the
#     lane stacking. A silently missed field means silently wrong per-particle
#     geometry.
#   * SECTION 2 — scalar reference-coordinate guardrails and the
#     scalar-only boundary itself: `build`/`Fiber` reject ensemble values with
#     pointed errors.
#   * SECTION 3 — the adversarial ensemble matrix: every segment type
#     (with an emphasis on out-of-plane geometry) against every meta/modifier,
#     including the connector cases, all exact by per-lane realization.
#   * SECTION 4 — model validation: aligned particle counts, distribution payloads,
#     callable spin, case-axis errors, per-particle failure reporting.

# =======================================================================
# =======================================================================
# SECTION 1 — Shared harness (fixtures, gold-standard oracle, case driver)
# =======================================================================
# =======================================================================

# Elliptical core ⇒ a constant linear birefringence even on a straight segment, so the
# Jones matrix is a sensitive proxy for accumulated optical path length.
const _mc_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),            # pure silica cladding → defined CTE & E
    8.2e-6,
    125e-6;
    ellipticity_axis_ratio = 1.03,
    ellipticity_axis_angle = 0.4,
)
const _mc_TREF   = 297.15
const _mc_LAMBDA = 1550e-9

# Model from a segment-authoring closure. The same closure serves the
# ensemble build (`Particles` argument) and each scalar oracle build (bare scalar
# argument).
function _mc_model(build_segments; T_ref = _mc_TREF)
    sb = PathBuilder()
    build_segments(sb)
    return FiberModel(sb; cross_section = _mc_XS, T_ref_K = T_ref)
end

@testset "output budget uses every particle (T-GUARDRAIL)" begin
    angles = Particles([0.0, 0.4])
    c, s = cos(angles / 2), sin(angles / 2)
    zero_particles = Particles([0.0, 0.0])
    zero_entry = complex(zero_particles, zero_particles)
    actual = [complex(c, s) zero_entry; zero_entry complex(c, -s)]
    reference = Matrix{ComplexF64}(I, 2, 2)
    diffs = Bifrost.PathIntegral._output_differences(
        (; J = reference, J_dw = nothing), (; J = actual, J_dw = nothing),
        2; sensitivity = false)
    worst = Bifrost.PathIntegral._worst_output_difference(diffs, OutputBudgets(J = 0.1))
    @test diffs.J[1] == 0.0
    @test worst.index == 2
    @test worst.estimate ≈ 0.4 atol = TEST_GUARD_ROUNDING
    @test worst.estimate > worst.budget
end

@testset "nonlinear temperature uncertainty with fixed cross section (T-PHYSICS)" begin
    group = ParticleGroup()
    newparticle!(group, "length", Uniform(0.9, 1.1))
    draw, length_m = solve(group; nsamples = 2)
    length_m.particles .= [1.043, 0.958]
    path = PathModel()
    straight!(path; length = length_m)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0); uncertainty = draw)
    temperatures = Particles([240.0, 260.0])
    f, offset = u.c / 1550e-9, 13.2e12
    actual = nl_intensity(:raman, fiber, f, offset, :forward, 1.0, 1e6; T_K = temperatures)
    for i in 1:2
        expected = nl_intensity(:raman, scalarize(fiber, i), f, offset, :forward, 1.0, 1e6;
                                T_K = temperatures.particles[i])
        @test actual.particles[i] ≈ expected rtol = TEST_GUARD_ROUNDING
    end
    spectrum = nl_intensity(:raman, fiber, f, [offset], :forward, 1.0, 1e6; T_K = temperatures)
    @test spectrum.fiber.path === nothing
    @test spectrum.fiber.T_ref_K == 250.0
    @test spectrum.fiber.uncertainty.identity == draw.identity
end

# Scalar-fiber sibling for the deterministic guardrail tests below.
_mc_fiber(build_segments; T_ref = _mc_TREF) = Fiber(_mc_model(build_segments; T_ref))

# The solver floor is tightened (`rtol = 1e-10`) below the assertion thresholds so the
# residual probes the orchestration machinery, not adaptive-stepping divergence.
const _mc_PARAMS = SolverParams(rtol = 1e-10, atol = 1e-13)

# Gold-standard oracle. The ensemble side authors with `Particles(vals)` and runs
# the ensemble execution (FiberModel → scalarize(model, i) → build, per lane); the oracle
# side authors each scalar fiber directly from the bare `vals[i]` through the same
# closure, never touching `scalarize` — so any disagreement indicts the projection or
# reassembly machinery, not the solver. Returns the max per-particle Jones error
# (strict element-wise, real+imag — sensitive to global phase, since the
# matrices must be *identical*), the max per-particle relative DGD error, and the max
# per-particle relative common-mode-phase error (`Φ = ∫ β_mean ds`, the propagation
# delay). `Φ` is the observable the traceless generators drop,
# so `J`/DGD agreement says nothing about it: the fixture gathers `Φ` from each
# lane's own realized geometry, and this pins that lane's optical path
# length against the independently authored scalar fiber across the whole case matrix.
# Every reduction from `Particles` is explicit (`.particles[i]`).
function _gold_errors(builder, vals; λ_m = _mc_LAMBDA)
    physical = _fixture_realizations(builder(Particles(vals)))
    res = _fixture_lane_run(physical, λ_m, true, _mc_PARAMS;
                            physical_path = physical.physical_path)
    Jm = res.J
    dgd_m = res.dgd
    Φm = Particles([common_mode_phase(f; λ_m) for f in physical.samples])
    jerr = 0.0
    derr = 0.0
    perr = 0.0
    for i in eachindex(vals)
        fiber_i = Fiber(builder(vals[i]))
        scalar_run = _fixed_budget_run(fiber_i, λ_m, true, _mc_PARAMS)
        Ji, Gi = scalar_run.J, scalar_run.J_dw
        for k in eachindex(Jm)
            jerr = max(jerr, abs(real(Jm[k]).particles[i] - real(Ji[k])) +
                             abs(imag(Jm[k]).particles[i] - imag(Ji[k])))
        end
        di = dgd(Ji, Gi)
        derr = max(derr, abs(dgd_m.particles[i] - di) / (abs(di) + 1e-30))
        Φi = common_mode_phase(fiber_i; λ_m = λ_m)
        perr = max(perr, abs(Φm.particles[i] - Φi) / (abs(Φi) + 1e-30))
    end
    return jerr, derr, perr
end

# Drive a case table: each `(name, b, v)` runs the ensemble execution against its
# scalar oracle, pinned to the solver floor (Jones < 1e-7, relative DGD < 1e-5, relative
# common-mode phase < 1e-9). Under per-lane realization every case is exact by
# construction — including the solved-connector topologies. `Φ` carries
# the tightest floor because it is a direct per-cell sum with no adaptive ODE step, so
# its ensemble/oracle residual is floating-point reassociation only (~1e-14), well below
# the Jones/DGD floors that absorb solver tolerance.
function _run_gold_cases(cases)
    for c in cases
        @testset "$(c.name)" begin
            jerr, derr, perr = _gold_errors(c.b, c.v)
            @test jerr < TEST_ARB_1em6
            @test derr < TEST_ARB_1em6
            @test perr < TEST_GUARD_ROUNDING
        end
    end
end

# Value vectors — each particle stays physically feasible (T ∈ [200, 325] K, tension ≥ 0,
# positive radii/lengths). The zero-mean vectors are deliberate adversarial probes of
# zero-mean excursions; the sign-flipping one makes a straight's length negative in some
# lanes, which each of those lanes rejects.
const _mc_TK        = [-40.0, -15.0, 5.0, 24.0]   # K
const _mc_TK_ZERO   = [-20.0, -7.0, 7.0, 20.0]    # K, mean 0
const _mc_TENSION   = [0.0, 1.0, 3.0, 6.0]        # N
const _mc_ADD_LEN   = [-0.30, -0.10, 0.10, 0.30]  # m
const _mc_MUL       = [0.70, 0.90, 1.10, 1.30]    # positive scale factor
const _mc_MUL_GENTLE = [0.85, 0.95, 1.05, 1.20]   # gentle scale (angle/turns)
const _mc_ADD_R     = [-0.02, -0.01, 0.01, 0.02]  # m, radius offset (R₀ = 0.06)
const _mc_ADD_ANG   = [-0.40, -0.15, 0.15, 0.40]  # rad, angle offset
const _mc_SIGNFLIP  = [-1.00, -0.60, 0.80, 1.20]  # length scale, negative in two lanes
const _mc_FRAC      = [-0.20, -0.10, 0.10, 0.20]  # fractional offset for direct fields
const _mc_TWIST     = [1.0, 2.0, 3.0, 4.0]        # rad/m, mechanical twist / spin
const _mc_JUMP_Z    = [-0.02, -0.01, 0.01, 0.02]  # m, jumpto-target offset

# Unit out-of-plane tangents for the connector cases.
const _mc_DIAG_YZ = (0.0, 1.0, 1.0) ./ sqrt(2.0)

# =======================================================================
# =======================================================================
# SECTION 2 — The scalar-only boundary
# =======================================================================
# =======================================================================
#
# Scalar length-changing meta (`:T_K`, `:tension`) flows through the per-segment
# reference coordinate `u` with `ds/du = τ = L_phys/L0`. Ensemble values
# never reach this machinery: `build` and `Fiber` reject them at the door. The scalar
# generator on every row is pinned to closed form in test_fiber_path_generators.jl.

@testset "scalar-only boundary: build and Fiber reject ensemble values" begin
    # T-GUARDRAIL: geometry construction and binding are scalar-only; the errors
    # name the offending site and point to the model API (criterion: connector and
    # placement code can never receive Particles).
    sb = PathBuilder()
    straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
    err_build = try
        build(sb); nothing
    catch e
        e
    end
    @test err_build isa ArgumentError
    @test occursin("scalar-only", err_build.msg)

    err_fiber = try
        Fiber(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF); nothing
    catch e
        e
    end
    @test err_fiber isa ArgumentError
    @test occursin("scalar-only", err_fiber.msg)
    @test occursin("FiberModel", err_fiber.msg)

    # An uncertain jumpto! target is likewise spec-legal but build-illegal.
    sb2 = PathBuilder()
    straight!(sb2; length = 0.4)
    jumpto!(sb2; point = (0.1, 0.0, 0.5 + Particles(_mc_JUMP_Z)))
    err_jump = try
        build(sb2); nothing
    catch e
        e
    end
    @test err_jump isa ArgumentError
    @test occursin("segments[2].point", err_jump.msg)

    # An uncertain cross-section field is rejected at binding too.
    xs_mcm = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
        8.2e-6 + Particles(1e-8 .* _mc_FRAC), 125e-6)
    sb3 = PathBuilder()
    straight!(sb3; length = 0.4)
    err_xs = try
        Fiber(sb3; cross_section = xs_mcm, T_ref_K = _mc_TREF); nothing
    catch e
        e
    end
    @test err_xs isa ArgumentError
    @test occursin("cross_section", err_xs.msg)
end

# -----------------------------------------------------------------------
# Optical path length scales with the physical (elongated) length — deterministic tension.
# -----------------------------------------------------------------------

# The generator of an untwisted straight `_mc_XS` segment at `_mc_TREF`: the
# ellipticity term alone, a constant linear retarder on the ellipse axis.
function _mc_straight_G()
    Δβ = birefringence_core_noncircularity(_mc_XS, _mc_LAMBDA, _mc_TREF) +
         birefringence_thermal_stress_asymmetric(_mc_XS, _mc_LAMBDA, _mc_TREF)
    φ = _mc_XS.ellipticity_axis_angle
    return linear_birefringence_generator(Δβ, cos(2φ), sin(2φ))
end

@testset "tension elongation enters the accumulated retardance (T-PHYSICS)" begin
    # T-PHYSICS: a straight elliptical-core segment has a constant linear birefringence
    # generator `G`, so `J = exp(G · L_phys)` exactly. Tension elongates the segment to
    # `L_phys = L0·(1 + ε) > L0`; the propagated Jones matrix must use the *physical*
    # length, not the nominal `L0`.
    F = 0.8                                   # N, deterministic
    f = _mc_fiber() do sb
        straight!(sb; length = 1.0, meta = [MetaAdd(:tension, F)])
    end
    seg   = f.path.seg[1].segment
    Lphys = arc_length(seg)
    @test Lphys > 1.0                          # elongated

    G = _mc_straight_G()
    @test generator_K(f, _mc_LAMBDA)(0.5 * Lphys) ≈ G rtol = TEST_GUARD_ROUNDING
    J = _fixed_budget_run(f, _mc_LAMBDA, false, SolverParams()).J
    @test J ≈ exp_jones_generator(G .* Lphys) atol = TEST_GUARD_ROUNDING
    # The full physical length matters: the nominal-length integral is different.
    @test !isapprox(J, exp_jones_generator(G .* 1.0); atol = 1e-6)
end

@testset "optical path length follows each realization's physical length (T-PHYSICS)" begin
    # T-PHYSICS: a field-level MetaMul(:length, …) makes L_phys particle-local; under
    # per-lane realization each particle's propagated J must equal exp(G·L_phys(i)) for its
    # own physical length, never the nominal L0.
    model = _mc_model() do sb
        straight!(sb; length = 1.0, meta = [MetaMul(:length, Particles(_mc_MUL))])
    end
    physical = _fixture_realizations(model)
    res = _fixture_lane_run(physical, _mc_LAMBDA, true, _mc_PARAMS;
                            physical_path = physical.physical_path)
    for (i, factor) in enumerate(_mc_MUL)
        fi = Fiber(scalarize(model, i))
        Li = arc_length(fi.path.seg[1].segment)
        @test Li ≈ 1.0 * abs(factor) rtol = TEST_GUARD_ROUNDING
        G = _mc_straight_G()
        Ji = [complex(real(res.J[r, c]).particles[i],
                      imag(res.J[r, c]).particles[i]) for r in 1:2, c in 1:2]
        @test Ji ≈ exp_jones_generator(G .* Li) atol = TEST_GUARD_ROUNDING
        @test !isapprox(Ji, exp_jones_generator(G .* 1.0); atol = 1e-6)
    end
end

# =======================================================================
# =======================================================================
# SECTION 3 — Adversarial exhaustive MCM ensemble matrix
# =======================================================================
# =======================================================================
# Every segment type, an emphasis on out-of-plane geometry, against every
# meta/modifier. Breadth here is per walker path, not per physics case: each segment
# type × meta × connector topology makes `scalarize` traverse a different struct
# shape, which is where a silently missed field would hide — including the solved
# fixed-target connectors and connector chains.

# =======================================================================
# Group A — foreign length-meta (:T_K, :tension) on every segment type, out-of-plane,
# no connector.
# =======================================================================

_a_straight_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.5, twist = 4.0, meta = [MetaAdd(:T_K, x)])
end
_a_bend_inplane_TK(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = 0.0, twist = 2.0,
          meta = [MetaAdd(:T_K, x)])
end
_a_bend_outplane_TK(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2, twist = 2.0,
          meta = [MetaAdd(:T_K, x)])
end
_a_helix_outplane_TK(x) = _mc_model() do sb
    helix!(sb; radius = 0.05, pitch = 0.02, turns = 1.0, axis_angle = π / 3,
           meta = [MetaAdd(:T_K, x)])
end
_a_catenary_outplane_TK(x) = _mc_model() do sb
    catenary!(sb; a = 0.2, length = 0.6, axis_angle = π / 2, meta = [MetaAdd(:T_K, x)])
end
# 3D composite: every segment type, each in a different bend plane, so the path leaves any
# single plane and the Bishop frame transport is non-trivial.
_a_composite_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.3, twist = 2.0, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.06, angle = π / 3, axis_angle = 0.0, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.05, angle = π / 3, axis_angle = π / 2, meta = [MetaAdd(:T_K, x)])
    helix!(sb; radius = 0.04, pitch = 0.02, turns = 1.0, axis_angle = π / 3,
           meta = [MetaAdd(:T_K, x)])
    catenary!(sb; a = 0.2, length = 0.3, axis_angle = π / 4, meta = [MetaAdd(:T_K, x)])
end
_a_composite_tension(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:tension, x)])
    bend!(sb; radius = 0.06, angle = π / 3, axis_angle = 0.0,
          meta = [MetaAdd(:tension, x)])
    bend!(sb; radius = 0.05, angle = π / 3, axis_angle = π / 2,
          meta = [MetaAdd(:tension, x)])
    catenary!(sb; a = 0.2, length = 0.3, axis_angle = π / 4, meta = [MetaAdd(:tension, x)])
end

# =======================================================================
# Group B — field-level MetaAdd/MetaMul on a segment's own fields, no connector.
# =======================================================================

_b_straight_add_len(x) = _mc_model() do sb
    straight!(sb; length = 0.6, meta = [MetaAdd(:length, x)])
end
_b_straight_mul_len(x) = _mc_model() do sb
    straight!(sb; length = 0.6, twist = 3.0, meta = [MetaMul(:length, x)])
end
_b_bend_mul_radius(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
          meta = [MetaMul(:radius, x)])
end
_b_bend_add_radius(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 6,
          meta = [MetaAdd(:radius, x)])
end
_b_bend_add_angle(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
          meta = [MetaAdd(:angle, x)])
end
_b_bend_mul_angle_then_straight(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
          meta = [MetaMul(:angle, x)])
    straight!(sb; length = 0.3)
end
_b_helix_mul_pitch(x) = _mc_model() do sb
    helix!(sb; radius = 0.05, pitch = 0.02, turns = 1.0, axis_angle = π / 3,
           meta = [MetaMul(:pitch, x)])
end
_b_helix_mul_turns(x) = _mc_model() do sb
    helix!(sb; radius = 0.05, pitch = 0.02, turns = 1.0, axis_angle = π / 3,
           meta = [MetaMul(:turns, x)])
end
_b_catenary_mul_a(x) = _mc_model() do sb
    catenary!(sb; a = 0.2, length = 0.6, axis_angle = π / 2, meta = [MetaMul(:a, x)])
end
_b_signflip_length(x) = _mc_model() do sb
    straight!(sb; length = 0.4, meta = [MetaMul(:length, x)])
    bend!(sb; radius = 0.06, angle = π / 3, axis_angle = π / 4)
end

# =======================================================================
# Group C — direct Particles-valued fields (the modifier path with no meta).
# =======================================================================

_c_bend_direct_radius(x) = _mc_model() do sb
    bend!(sb; radius = 0.06 + 0.05 * x, angle = π / 2, axis_angle = π / 2)
end
_c_helix_direct_pitch(x) = _mc_model() do sb
    helix!(sb; radius = 0.05, pitch = 0.02 * (1 + x), turns = 1.0, axis_angle = π / 3)
end

# =======================================================================
# Group D — stacked meta on one out-of-plane segment: foreign :T_K, a field-level
# :radius offset, and an inert Nickname, all driven by the same particle variable.
# =======================================================================

_d_stacked(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 3,
          meta = [MetaAdd(:T_K, x), MetaAdd(:radius, 0.0004 * x), Nickname("stacked")])
end

# =======================================================================
# Group F — mechanical twist and material spin. Under per-lane realization an uncertain
# constant rate is just another scalarizable model value: each realization solves with
# its own scalar rate. (Function-valued rates must stay deterministic — see SECTION 4.)
# =======================================================================

_f_consttwist_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.5, twist = 2.0)
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2, meta = [MetaAdd(:T_K, x)])
end
# Spinning path with `Particles` on a non-spin property — an orientation field
# (angle) and a length field (radius). Gentle base radius so the spinning bend stays
# well within the solver's step range (high curvature + spin + tight rtol is stiff
# regardless of MCM); the point is the spin + ensemble-geometry equivalence, not
# solver stress.
_f_spin_mul_angle(x) = begin
    sb = PathBuilder()
    spin!(sb; rate = 5.0)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = π / 4,
          meta = [MetaMul(:angle, x)])
    straight!(sb; length = 0.2)
    FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF)
end
_f_spin_mul_radius(x) = begin
    sb = PathBuilder()
    spin!(sb; rate = 5.0)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = π / 4,
          meta = [MetaMul(:radius, x)])
    straight!(sb; length = 0.2)
    FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF)
end
# Uncertain constant mechanical twist rate: scalarized per lane.
_f_mcm_twist(x) = _mc_model() do sb
    straight!(sb; length = 0.5, twist = x)
    bend!(sb; radius = 0.08, angle = π / 3, axis_angle = π / 4)
end
# Uncertain constant material spin rate: scalarized per lane.
_f_mcm_spin(x) = begin
    sb = PathBuilder()
    spin!(sb; rate = x)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = π / 4)
    straight!(sb; length = 0.2)
    FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF)
end
# Uncertain spin! rates on two runs of a PathBuilder, the second over a strained straight:
# catches the `_projected_struct(::PathBuilder)` walk of `spin_rates`, or the per-lane
# spin columns, going wrong.
_f_pathbuilder_mcm_spin(x) = begin
    pb = PathBuilder()
    spin!(pb; rate = x)
    bend!(pb; radius = 0.1, angle = π / 2, axis_angle = π / 4)
    spin!(pb; rate = 2 * x)
    straight!(pb; length = 0.2, meta = [MetaAdd(:T_K, -20.0)])
    FiberModel(pb; cross_section = _mc_XS, T_ref_K = _mc_TREF)
end

# =======================================================================
# Group G — solved connectors. Under per-lane realization every particle solves its own
# connector (fixed-target `jumpto!` included), so all connector topologies are exact.
# =======================================================================

_g_jumpto_TK_3d(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = π / 2, meta = [MetaAdd(:T_K, x)])
    straight!(sb; length = 0.2, meta = [MetaAdd(:T_K, x)])
    jumpto!(sb; point = (0.25, 0.25, 0.5), incoming_tangent = _mc_DIAG_YZ,
            min_bend_radius = 0.05)
end
_g_jumpto_tension(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:tension, x)])
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0, meta = [MetaAdd(:tension, x)])
    jumpto!(sb; point = (0.3, 0.0, 0.5), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = 0.05)
end
# Interior `jumpto!` without strain of its own between strained straights: each lane
# re-solves it freely from its own strained entry.
_g_jumpto_interior_free_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, x)])
    # Absolute target of the former relative jump (Δ = (0.1, 0.1, 0.3)), nominal build.
    jumpto!(sb; point = (0.1, 0.1, 0.6), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.1)
    straight!(sb; length = 0.2, meta = [MetaAdd(:T_K, x)])
end
_g_helix_catenary_jumpto_3d(x) = _mc_model() do sb
    helix!(sb; radius = 0.05, pitch = 0.03, turns = 1.0, axis_angle = π / 3,
           meta = [MetaAdd(:T_K, x)])
    catenary!(sb; a = 0.2, length = 0.3, axis_angle = π / 2, meta = [MetaAdd(:T_K, x)])
    jumpto!(sb; point = (0.2, 0.2, 0.6), incoming_tangent = _mc_DIAG_YZ,
            min_bend_radius = 0.1)
end
# Uncertain jumpto! CONNECTOR META: the connector's own target length per realization.
# The target rises above the bend exit so the G1 cubic connector bows above its chord,
# leaving headroom for the thermal-contracted target length.
_g_jumpto_connector_meta(x) = _mc_model() do sb
    straight!(sb; length = 0.5)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0)
    jumpto!(sb; point = (0.4, 0.0, 0.7), incoming_tangent = (1.0, 0.0, 0.0),
            meta = [MetaAdd(:T_K, x)], min_bend_radius = 0.1)
end
# Uncertain jumpto! TARGET: the connector endpoint itself is ensemble-valued — legal
# only because scalarization happens before the connector solve.
_g_jumpto_mcm_target(x) = _mc_model() do sb
    straight!(sb; length = 0.3)
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0)
    jumpto!(sb; point = (0.4, 0.0, 0.5 + x), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = 0.1)
end
# Interior `jumpto!` with its own :T_K under upstream :T_K: each lane stamps its own
# target length τ·L0 and the trailing straight leaves the fixed target. Catches the
# connector stamping, or the `_projected_struct(::JumpTo)` walk of its meta, going
# wrong per lane.
_g_jumpto_interior_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, x)])
    jumpto!(sb; point = (0.3, 0.1, 0.6), incoming_tangent = (1.0, 0.0, 0.0),
            meta = [MetaAdd(:T_K, x)], min_bend_radius = 0.1)
    straight!(sb; length = 0.2)
end
# `_g_jumpto_interior_TK`'s geometry authored on a `PathBuilder`: catches the
# `PathBuilder` projection or its strain pass (one nominal build for the connector's
# `L0`, per-segment factors) going wrong per lane.
_g_pathbuilder_jumpto_interior_TK(x) = begin
    pb = PathBuilder()
    straight!(pb; length = 0.3, meta = [MetaAdd(:T_K, x)])
    jumpto!(pb; point = (0.3, 0.1, 0.6), incoming_tangent = (1.0, 0.0, 0.0),
            meta = [MetaAdd(:T_K, x)], min_bend_radius = 0.1)
    straight!(pb; length = 0.2)
    FiberModel(pb; cross_section = _mc_XS, T_ref_K = _mc_TREF)
end
# Interior `jumpto!` with an uncertain target: catches the `_projected_struct(::JumpTo)`
# walk missing or misaligning the `point` field.
_g_jumpto_interior_mcm_target(x) = _mc_model() do sb
    straight!(sb; length = 0.3)
    jumpto!(sb; point = (0.3, 0.1, 0.6 + x), incoming_tangent = (1.0, 0.0, 0.0))
    straight!(sb; length = 0.2)
end
# min_bend_radius present but non-binding: per-realization λ searches still agree with
# the scalar oracle.
_g_near_min_radius(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0, meta = [MetaAdd(:T_K, x)])
    jumpto!(sb; point = (0.45, 0.0, 0.45), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = 0.03)
end
# A chain of two solved connectors with :T_K segments between them, exact per
# realization here. The bend after the first connector is placed in that connector's
# exit construction frame; the oracle builds the same geometry.
_g_jumpto_chain_thermal(x) = _mc_model() do sb
    straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.1, angle = π / 2, axis_angle = 0.0, meta = [MetaAdd(:T_K, x)])
    straight!(sb; length = 0.2, meta = [MetaAdd(:T_K, x)])
    helix!(sb; radius = 0.05, pitch = 0.03, turns = 1.0, meta = [MetaAdd(:T_K, x)])
    jumpto!(sb; point = (0.7, 0.1, 0.4), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = 0.1)
    straight!(sb; length = 0.2, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.08, angle = π / 3, axis_angle = 0.5, meta = [MetaAdd(:T_K, x)])
    jumpto!(sb; point = (1.1, 0.3, 0.5), incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = 0.05)
end

# =======================================================================
# Group H — Bishop holonomy and frame-perturbing uncertainty. An uncertain bend
# angle or axis angle upstream of out-of-plane curvature makes every downstream
# placement frame and the transported Bishop axes lane-dependent (holonomy), so
# exactness requires per-lane geometry, kept exact here by construction.
# =======================================================================

_h_angle_then_bend(x) = _mc_model() do sb
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
          meta = [MetaAdd(:angle, x)])
    bend!(sb; radius = 0.08, angle = π / 3, axis_angle = π / 4)
end
_h_axis_angle_then_helix(x) = _mc_model() do sb
    bend!(sb; radius = 0.07, angle = π / 3, axis_angle = 0.2 + x)
    helix!(sb; radius = 0.05, pitch = 0.03, turns = 0.8, axis_angle = π / 5)
end
_h_jumpto_own_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.25)
    # Absolute target of the former relative jump (Δ = (0.08, 0.05, 0.3)).
    jumpto!(sb; point = (0.08, 0.05, 0.55), incoming_tangent = (0.0, 0.0, 1.0),
            meta = [MetaAdd(:T_K, x)], min_bend_radius = 0.1)
    bend!(sb; radius = 0.09, angle = π / 4, axis_angle = π / 6)
end
_h_spin_chain_holonomy(x) = _mc_model() do sb
    spin!(sb; rate = 3.0)
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
          meta = [MetaAdd(:angle, x)])
    helix!(sb; radius = 0.05, pitch = 0.03, turns = 0.7)
    straight!(sb; length = 0.15)
    jumpto!(sb; point = (0.3, 0.2, 0.5))
end

# =======================================================================
# Group I — rotators. A `rotator!` row has zero length and acts as a Jones factor at its
# breakpoint, so the ensemble stacks the lanes' factors keyed on the nominal grid; an
# uncertain rotator gives each lane its own sample. Under uncertain `:T_K` every lane's physical arc length differs, so a
# factor keyed on a lane's arc length would act in the wrong place in every lane but the
# mean one; under uncertain twist, spin or bend radius the rotator acts on lane-dependent
# states.
# =======================================================================

_i_rotator_after_uncertain_twist(x) = _mc_model() do sb
    straight!(sb; length = 0.4, twist = x)
    rotator!(sb, Canonical.rotator((1.0, 0.5, -0.3, 0.8)))
    bend!(sb; radius = 0.06, angle = π / 3, axis_angle = π / 2)
    straight!(sb; length = 0.3)
end
_i_rotator_launch_uncertain_radius(x) = _mc_model() do sb
    rotator!(sb, Canonical.rotator((0.7, 0.1, 0.2, -0.5)))
    straight!(sb; length = 0.4, twist = 2.0)
    bend!(sb; radius = 0.07, angle = π / 4, axis_angle = π / 6, meta = [MetaMul(:radius, x)])
end
_i_rotator_pair_uncertain_spin(x) = _mc_model() do sb
    spin!(sb; rate = x)
    straight!(sb; length = 0.3)
    rotator!(sb, Canonical.rotator((0.2, 0.9, 0.1, -0.4)))
    rotator!(sb, Canonical.rotator((-0.6, 0.3, 0.5, 0.1)))
    helix!(sb; radius = 0.05, pitch = 0.03, turns = 0.7)
end
_i_rotator_after_uncertain_TK(x) = _mc_model() do sb
    straight!(sb; length = 0.5, twist = 1.5, meta = [MetaAdd(:T_K, x)])
    rotator!(sb, Canonical.rotator((0.3, -0.5, 0.7, 0.4)))
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
          meta = [MetaAdd(:T_K, x)])
    rotator!(sb, Canonical.hwp(π / 8))
end
# An uncertain rotator: lane i applies rotator sample i. The four rotations are distinct
# and spread around the sphere, so their entrywise mean is far from SU(2). Catches a lane
# given another lane's sample, and a nominal built from the mean.
_i_uncertain_rotator(x) = _mc_model() do sb
    straight!(sb; length = 0.4, twist = 1.5)
    rotator!(sb, Canonical.rotator((cos(x), sin(x) * cos(2x), sin(x) * sin(2x), 0.3)))
    bend!(sb; radius = 0.06, angle = π / 3, axis_angle = π / 2)
    straight!(sb; length = 0.3)
end
# Uncertain launch and exit rotators drawn jointly with an uncertain :T_K. Catches a
# launch factor or an exit jump that loses its lane, and a rotator sample misaligned with
# the strain of the same realization.
_i_uncertain_rotators_TK(x) = _mc_model() do sb
    rotator!(sb, Canonical.rotator((1.0, x / 30, 0.2, -x / 50)))
    straight!(sb; length = 0.5, twist = 1.5, meta = [MetaAdd(:T_K, x)])
    bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2)
    rotator!(sb, Canonical.rotator((0.4, -0.5, x / 20, 0.7)))
end
const _mc_ROT = [0.3, 1.9, 3.4, 5.0]  # rad, quaternion half-angle

const _MC_CASES = (
    # Group A — foreign meta, out-of-plane
    (name = "A straight +twist :T_K",         b = _a_straight_TK,          v = _mc_TK),
    (name = "A bend in-plane :T_K",           b = _a_bend_inplane_TK,      v = _mc_TK),
    (name = "A bend out-of-plane :T_K",       b = _a_bend_outplane_TK,     v = _mc_TK),
    (name = "A helix out-of-plane :T_K",      b = _a_helix_outplane_TK,    v = _mc_TK),
    (name = "A catenary out-of-plane :T_K",   b = _a_catenary_outplane_TK, v = _mc_TK),
    (name = "A 3D composite :T_K",            b = _a_composite_TK,         v = _mc_TK),
    (name = "A 3D composite :tension",        b = _a_composite_tension,    v = _mc_TENSION),
    (name = "A out-of-plane bend zero-mean :T_K",
     b = _a_bend_outplane_TK, v = _mc_TK_ZERO),
    # Group B — field-level MCM
    (name = "B straight MetaAdd(:length)",    b = _b_straight_add_len,     v = _mc_ADD_LEN),
    (name = "B straight MetaMul(:length) +twist",
     b = _b_straight_mul_len, v = _mc_MUL),
    (name = "B out-of-plane bend MetaMul(:radius)",
     b = _b_bend_mul_radius, v = _mc_MUL),
    (name = "B out-of-plane bend MetaAdd(:radius)",
     b = _b_bend_add_radius, v = _mc_ADD_R),
    (name = "B out-of-plane bend MetaAdd(:angle)",
     b = _b_bend_add_angle, v = _mc_ADD_ANG),
    (name = "B bend MetaMul(:angle) then straight",
     b = _b_bend_mul_angle_then_straight, v = _mc_MUL_GENTLE),
    (name = "B helix MetaMul(:pitch)",        b = _b_helix_mul_pitch,      v = _mc_MUL),
    (name = "B helix MetaMul(:turns)",        b = _b_helix_mul_turns,      v = _mc_MUL_GENTLE),
    (name = "B catenary MetaMul(:a)",         b = _b_catenary_mul_a,       v = _mc_MUL),
    # Group C — direct Particles fields
    (name = "C bend direct Particles radius", b = _c_bend_direct_radius,   v = _mc_FRAC),
    (name = "C helix direct Particles pitch", b = _c_helix_direct_pitch,   v = _mc_FRAC),
    # Group D — stacked meta
    (name = "D stacked :T_K + :radius + Nickname", b = _d_stacked,         v = _mc_TK),
    # Group F — twist / spin
    (name = "F constant-twist + :T_K",        b = _f_consttwist_TK,        v = _mc_TK),
    (name = "F spin + MetaMul(:angle)",       b = _f_spin_mul_angle,       v = _mc_MUL_GENTLE),
    (name = "F spin + MetaMul(:radius)",      b = _f_spin_mul_radius,      v = _mc_MUL_GENTLE),
    (name = "F Particles twist rate",         b = _f_mcm_twist,            v = _mc_TWIST),
    (name = "F Particles spin rate",          b = _f_mcm_spin,             v = _mc_TWIST),
    (name = "F PathBuilder Particles spin! rates, two runs",
     b = _f_pathbuilder_mcm_spin, v = _mc_TWIST),
    # Group G — solved connectors, all exact by per-lane realization
    (name = "G upstream :T_K → out-of-plane jumpto!",
     b = _g_jumpto_TK_3d, v = _mc_TK),
    (name = "G upstream :tension → jumpto!",      b = _g_jumpto_tension,       v = _mc_TENSION),
    (name = "G interior jumpto! between :T_K",    b = _g_jumpto_interior_free_TK, v = _mc_TK),
    (name = "G helix→catenary→jumpto! 3D",        b = _g_helix_catenary_jumpto_3d, v = _mc_TK),
    (name = "G uncertain jumpto! connector meta", b = _g_jumpto_connector_meta, v = _mc_TK),
    (name = "G uncertain jumpto! target",         b = _g_jumpto_mcm_target,    v = _mc_JUMP_Z),
    (name = "G interior jumpto! own :T_K under upstream :T_K",
     b = _g_jumpto_interior_TK, v = _mc_TK),
    (name = "G interior jumpto! uncertain target",
     b = _g_jumpto_interior_mcm_target, v = _mc_JUMP_Z),
    (name = "G PathBuilder interior jumpto! own :T_K under upstream :T_K",
     b = _g_pathbuilder_jumpto_interior_TK, v = _mc_TK),
    (name = "G near-min_bend_radius",         b = _g_near_min_radius,      v = _mc_TK),
    (name = "G jumpto! → :T_K chain → jumpto! (thermal)",
     b = _g_jumpto_chain_thermal, v = _mc_TK),
    # Group H — holonomy / frame-perturbing uncertainty
    (name = "H MetaAdd(:angle) → out-of-plane bend", b = _h_angle_then_bend,
     v = _mc_ADD_ANG),
    (name = "H direct Particles axis_angle → helix", b = _h_axis_angle_then_helix,
     v = _mc_FRAC),
    (name = "H interior jumpto! carrying its own :T_K",  b = _h_jumpto_own_TK,
     v = _mc_TK),
    (name = "H holonomy spinning chain → jumpto!",       b = _h_spin_chain_holonomy,
     v = _mc_ADD_ANG),
    # Group I — rotators
    (name = "I rotator after uncertain twist",       b = _i_rotator_after_uncertain_twist,
     v = _mc_TWIST),
    (name = "I launch rotator, uncertain bend radius", b = _i_rotator_launch_uncertain_radius,
     v = _mc_MUL),
    (name = "I two rotators, uncertain spin rate",   b = _i_rotator_pair_uncertain_spin,
     v = _mc_TWIST),
    (name = "I rotators after and at uncertain :T_K", b = _i_rotator_after_uncertain_TK,
     v = _mc_TK),
    (name = "I uncertain rotator",                   b = _i_uncertain_rotator,
     v = _mc_ROT),
    (name = "I uncertain launch and exit rotators, uncertain :T_K",
     b = _i_uncertain_rotators_TK, v = _mc_TK),
)

@testset "ensemble execution == hand-built scalar ensemble" begin
    # T-GUARDRAIL: the ensemble execution must equal the per-particle scalar oracle
    # for every authored topology (criteria 3 and 8 of the MCM refactor).
    _run_gold_cases(_MC_CASES)
end

# =======================================================================
# Group E — Nickname is inert: it must not perturb propagation at all.
# =======================================================================

@testset "Nickname meta is inert (T-GUARDRAIL)" begin
    plain(x) = _mc_fiber() do sb
        straight!(sb; length = 0.3, twist = 2.0)
        bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2)
        helix!(sb; radius = 0.04, pitch = 0.02, turns = 1.0, axis_angle = π / 3)
    end
    named(x) = _mc_fiber() do sb
        straight!(sb; length = 0.3, twist = 2.0, meta = [Nickname("lead-in")])
        bend!(sb; radius = 0.06, angle = π / 2, axis_angle = π / 2,
              meta = [Nickname("90° out-of-plane bend")])
        helix!(sb; radius = 0.04, pitch = 0.02, turns = 1.0, axis_angle = π / 3,
               meta = [Nickname("helix")])
    end
    Jp = _fixed_budget_run(plain(0), _mc_LAMBDA, false, SolverParams()).J
    Jn = _fixed_budget_run(named(0), _mc_LAMBDA, false, SolverParams()).J
    @test Jn == Jp
end

# =======================================================================
# Mechanical twist is a constant rate per segment (see `TwistRate`); function-valued
# twist is rejected at authoring. Constant twist — deterministic or Particles-valued —
# is closed form per realization (rate·L_phys); see the exact group-A/B/F cases.
# =======================================================================

@testset "function-valued twist is rejected (T-GUARDRAIL)" begin
    # T-GUARDRAIL: a function `twist` must error clearly on any segment, regardless of
    # whether length meta is present. Vary twist with consecutive constant-twist
    # segments instead.
    sb = PathBuilder()
    @test_throws ErrorException straight!(sb; length = 0.6, twist = s -> 1.0 + 2.0 * s)
    @test_throws ErrorException bend!(sb; radius = 0.06, angle = π / 2, twist = s -> s)
end

# =======================================================================
# Group H — terminal-connector meta allow-list (only additive :T_K / :tension).
# =======================================================================

@testset "jumpto! connector rejects field-MCM / multiplicative meta (T-GUARDRAIL)" begin
    mk(meta) = begin
        sb = PathBuilder()
        straight!(sb; length = 0.4)
        bend!(sb; radius = 0.08, angle = π / 3, axis_angle = π / 2)
        jumpto!(sb; point = (0.2, 0.2, 0.5), incoming_tangent = _mc_DIAG_YZ, meta = meta,
                min_bend_radius = 0.05)
        sb
    end
    @test_throws ArgumentError Fiber(mk([MetaAdd(:length, 0.01)]);
                                     cross_section = _mc_XS, T_ref_K = _mc_TREF)
    @test_throws ArgumentError Fiber(mk([MetaMul(:T_K, 1.1)]);
                                     cross_section = _mc_XS, T_ref_K = _mc_TREF)
    # Supported additive thermal / tension meta and an inert Nickname build fine.
    @test Fiber(mk([MetaAdd(:T_K, 10.0)]);
                cross_section = _mc_XS, T_ref_K = _mc_TREF) isa Fiber
    @test Fiber(mk([Nickname("connector")]);
                cross_section = _mc_XS, T_ref_K = _mc_TREF) isa Fiber
end

# =======================================================================
# =======================================================================
# SECTION 4 — Model validation, execution parameters, and failure reporting
# =======================================================================
# =======================================================================

@testset "fixed fixture retains all samples (T-GUARDRAIL)" begin
    model = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
    end
    physical = _fixture_realizations(model)
    @test length(physical.samples) == length(_mc_TK)
end

@testset "scalar model has no particle axis (T-GUARDRAIL)" begin
    model = _mc_model() do sb
        straight!(sb; length = 0.4)
        bend!(sb; radius = 0.06, angle = π / 2, axis_angle = 0.3)
    end
    @test particle_count(Fiber(model)) === nothing
end

@testset "realization retains a deterministic nominal reference (T-GUARDRAIL)" begin
    # Numerical lane generators use this nominal reference, not a public result context.
    ΔL = Particles(0.001 .* _mc_TK)         # non-zero-mean length offset
    yt = 0.2 + 1e-3 * Particles(_mc_TK)     # non-zero-mean jumpto target
    model = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:length, ΔL)])
        jumpto!(sb; point = (0.5, yt, 0.3))
    end
    physical = _fixture_realizations(model)
    @test physical.nominal.path !== nothing
    @test isempty(Bifrost._mcm_particle_sites(physical.nominal, "fiber"))
    # The nominal build equals a hand-authored mean-value model's build.
    mean_model = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:length, pmean(ΔL))])
        jumpto!(sb; point = (0.5, pmean(yt), 0.3))
    end
    @test arc_length(physical.nominal.path) ≈
          arc_length(Fiber(mean_model).path) rtol = TEST_GUARD_ROUNDING
end

@testset "scalarize preserves joint particle alignment (T-GUARDRAIL)" begin
    # Two uncertain values authored from the same index-aligned vectors: one scalar
    # realization must take BOTH from the same index, never mix indices.
    ΔT = Particles(_mc_TK)
    R  = Particles(0.06 .+ 0.0005 .* _mc_TK)
    model = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, ΔT)])
        bend!(sb; radius = R, angle = π / 2)
    end
    @test particle_count(model) == length(_mc_TK)
    for i in eachindex(_mc_TK)
        mi = scalarize(model, i)
        @test particle_count(mi) === nothing
        seg1 = mi.path.segments[1]
        seg2 = mi.path.segments[2]
        @test Bifrost.PathGeometry.meta_combine(0.0, seg1, :T_K) == _mc_TK[i]
        @test seg2.radius == 0.06 + 0.0005 * _mc_TK[i]
    end
    @test_throws ArgumentError scalarize(model, 0)
    @test_throws ArgumentError scalarize(model, length(_mc_TK) + 1)
end

@testset "scalarize preserves joint particle alignment on a PathBuilder (T-GUARDRAIL)" begin
    # A segment field and a spin! rate authored from the same index-aligned vector: one
    # realization takes both from the same index, and keeps the spin-run structure.
    R = Particles(0.06 .+ 0.0005 .* _mc_TK)
    ξ = Particles(_mc_TWIST)
    pb = PathBuilder()
    straight!(pb; length = 0.4)
    spin!(pb; rate = ξ)
    bend!(pb; radius = R, angle = π / 2)
    model = FiberModel(pb; cross_section = _mc_XS, T_ref_K = _mc_TREF)
    @test particle_count(model) == length(_mc_TK)
    for i in eachindex(_mc_TK)
        mi = scalarize(model, i)
        @test particle_count(mi) === nothing
        @test mi.path isa PathBuilder
        @test mi.path.spin_run == pb.spin_run
        @test mi.path.segments[2].radius == 0.06 + 0.0005 * _mc_TK[i]
        @test mi.path.spin_rates[mi.path.spin_run[2]] == _mc_TWIST[i]
        @test Fiber(mi).path.spin_rate[2] == _mc_TWIST[i]
    end
    nominal = Bifrost.FiberPath._nominal_realization(model)
    @test nominal.path.segments[2].radius ≈ 0.06 + 0.0005 * sum(_mc_TK) / length(_mc_TK)
end

@testset "uncertain sinusoidal spin: each lane builds its own scalar sinusoid (T-GUARDRAIL)" begin
    # The Path keeps a scalar sinusoid in its typed `spin_rate` column. A lane's entry
    # must be that lane's own draw of every parameter.
    n = length(_mc_TK)
    offset = Particles(5.0 .+ 0.1 .* _mc_TK)
    amplitude = Particles(3.0 .+ 0.2 .* _mc_TK)
    wavenumber = Particles(2.0 .+ 0.05 .* _mc_TK)
    path = PathModel()
    straight!(path; length = 0.3)
    bend!(path; radius = 0.1, angle = π / 2, axis_angle = π / 4)
    model = FiberModel(path; cross_section = _mc_XS, T_ref_K = _mc_TREF,
                       spin = (; offset, amplitude, wavenumber, phase = 0.2))
    @test particle_count(model) == n
    for i in 1:n
        built = solve(scalarize(model, i)).path
        for c in eachindex(built.seg)
            sinusoid = built.spin_rate[c]
            @test sinusoid isa Bifrost.PathGeometry._SinusoidalSpinRate{Float64, Float64,
                                                                        Float64, Float64}
            @test (sinusoid.offset, sinusoid.amplitude, sinusoid.wavenumber,
                   sinusoid.phase) ==
                  (offset.particles[i], amplitude.particles[i], wavenumber.particles[i],
                   0.2)
        end
    end
end

# The named sinusoid with uncertain parameters, on the PathModel and the PathBuilder
# route. The oracle authors each lane's sinusoid from the bare values; the ensemble side
# projects the Particles-valued one. `v` spans _mc_TWIST.
function _mc_sinusoid_model(spin)
    path = PathModel()
    straight!(path; length = 0.3, meta = [MetaAdd(:T_K, -20.0)])
    bend!(path; radius = 0.08, angle = π / 2, axis_angle = π / 4,
          meta = [MetaAdd(:tension, 2.0)])
    helix!(path; radius = 0.05, pitch = 0.03, turns = 0.7)
    return FiberModel(path; cross_section = _mc_XS, T_ref_K = _mc_TREF, spin)
end

@testset "uncertain sinusoid parameters: ensemble == scalar oracle (T-GUARDRAIL)" begin
    _run_gold_cases((
        (name = "PathModel, every parameter uncertain",
         b = v -> _mc_sinusoid_model((offset = 5.0 + v, amplitude = 3.0 + v / 2,
                                      wavenumber = 2.0 + v / 10, phase = 0.2 + v / 20)),
         v = _mc_TWIST),
        # Uncertain offset and phase beside deterministic parameters spelled as a
        # Rational, an Int and π: normalization keeps the Particles and coerces the rest.
        (name = "PathModel, uncertain offset and phase beside 1//2, 3 and π",
         b = v -> _mc_sinusoid_model((offset = 5.0 + v, amplitude = 1 // 2,
                                      wavenumber = 3, phase = π + v / 20)),
         v = _mc_TWIST),
        (name = "PathBuilder spin!, uncertain amplitude and wavenumber",
         b = v -> _mc_model() do sb
             spin!(sb; rate = (offset = 4, amplitude = 3.0 + v / 2,
                               wavenumber = 2.0 + v / 10, phase = 0))
             straight!(sb; length = 0.3, meta = [MetaAdd(:T_K, -20.0)])
             bend!(sb; radius = 0.08, angle = π / 2, axis_angle = π / 4)
         end,
         v = _mc_TWIST),
        # Phases that put a lane's quarter period within the merge distance of the entry,
        # 5e-13 m past it at −1e−12 rad, where an interval that short cannot be stepped.
        (name = "PathModel, uncertain phase beside a quarter period at the entry",
         b = v -> _mc_sinusoid_model((offset = 5.0, amplitude = 3.0, wavenumber = 2.0,
                                      phase = v)),
         v = [-1e-12, -1e-9, 1e-12, 3e-11]),
    ))
end

@testset "mismatched particle counts are rejected (T-GUARDRAIL)" begin
    sb = PathBuilder()
    straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
    bend!(sb; radius = Particles([0.05, 0.06, 0.07]), angle = π / 2)
    err = try
        FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("mismatched ensemble sizes", err.msg)
    # Every public constructor checks; would catch a keyword that skips the check.
    @test_throws ArgumentError FiberModel(sb, _mc_XS, _mc_TREF)
    @test_throws MethodError FiberModel(sb, _mc_XS, _mc_TREF, false; aligned = true)
end

@testset "raw distribution payloads are rejected (T-GUARDRAIL)" begin
    sb = PathBuilder()
    straight!(sb; length = 0.3)
    straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Normal(0.0, 2.0))])
    err = try
        FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("Particles(n, dist)", err.msg)
    @test occursin("MetaAdd(:T_K, …) on segment 2 carries", err.msg)
end

@testset "a callable spin rate is rejected, Particles or not (T-GUARDRAIL)" begin
    # A callable would hide its `Particles` from the model's site scan. Spin is a
    # constant or the named sinusoid, whose parameters the scan reaches.
    ΔT = Particles(_mc_TK)
    sb = PathBuilder()
    err = try spin!(sb; rate = s -> 1.0 + 0.001 * ΔT); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("callable", err.msg)
end

@testset "one-wavelength request validation (T-GUARDRAIL)" begin
    scalar_model = _mc_model() do sb
        straight!(sb; length = 0.4)
    end
    # PropagationProblem accepts one deterministic wavelength, not a case collection.
    @test_throws ArgumentError PropagationProblem(
        scalar_model, [1550e-9, 1550e-9 + Particles([0.0, 1e-9, 2e-9, 3e-9])];
        quantities = (:J,))
    @test_throws ArgumentError PropagationProblem(scalar_model, Float64[];
                                                 quantities = (:J,))
end

@testset "wavelength cases and ensemble stay distinct axes (T-GUARDRAIL)" begin
    model = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
        bend!(sb; radius = 0.06, angle = π / 2)
    end
    λs = [1530e-9, 1550e-9, 1570e-9]
    physical = _fixture_realizations(model)
    runs = [_fixture_lane_run(physical, λ, true, _mc_PARAMS;
                               physical_path = physical.physical_path) for λ in λs]
    @test length(physical.samples) == length(_mc_TK)
    @test length(runs) == length(λs)
    for c in eachindex(λs)
        @test runs[c].J[1, 1] isa Complex{<:Particles}
    end
end

@testset "Particles λ_m is rejected (T-GUARDRAIL)" begin
    # The wavelength axis is always deterministic: the ensemble is a property of
    # the model alone, and first-order wavelength sensitivity is carried
    # analytically by G = ∂ωJ. A Particles λ_m is a hard error on every
    # fiber- and model-facing problem constructor.
    λu = 1550e-9 + Particles(1e-9 .* _mc_FRAC)
    model = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
        bend!(sb; radius = 0.06, angle = π / 2)
    end
    err = try
        PropagationProblem(model, λu; quantities = (:J,)); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("deterministic", err.msg)
    @test occursin("wavelength", err.msg)
    # A fully deterministic model rejects it identically (no "scalar model +
    # uncertain λ" execution path exists).
    scalar_model = _mc_model() do sb
        straight!(sb; length = 0.4)
        bend!(sb; radius = 0.06, angle = π / 2)
    end
    @test_throws ArgumentError PropagationProblem(scalar_model, λu; quantities = (:J,))
    # The built-Fiber surface pins the same contract.
    fiber = Fiber(scalar_model)
    @test_throws ArgumentError PropagationProblem(fiber, λu; quantities = (:J,))
    @test_throws ArgumentError PropagationProblem(fiber, λu; quantities = (:J, :J_dw))
end

@testset "per-particle failures carry the particle index (T-GUARDRAIL)" begin
    # Particle 3's radius offset makes the bend radius negative, so its lane's
    # scalar realization fails; the error must name the particle. There are no
    # feasibility pre-checks — the lowest-index infeasible lane ends the calculation. The
    # lane's own error names the segment: the bend is segment 2, after a straight, so a
    # hard-wired or off-by-one index fails.
    model = _mc_model() do sb
        straight!(sb; length = 0.1)
        bend!(sb; radius = 0.06, angle = π / 2,
              meta = [MetaAdd(:radius, Particles([0.0, 0.01, -0.08, 0.02]))])
    end
    err = try
        # Geometry realization is the tested layer; no public propagation claim.
        _fixture_realizations(model); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 3
    @test err.cause isa BuildSiteError
    @test err.cause.index == 2
    @test err.cause.stage === :field_meta
    @test err.cause.segment isa BendSegment
    @test err.cause.cause isa SegmentDomainError
end

@testset "a segment field with a sample out of its domain fails that lane (T-GUARDRAIL)" begin
    # A bend's angle must be positive in every sample. An uncertain angle is held
    # unchecked when authored, and each sample is checked as its lane is realized, so the
    # error names the particle: directly, or through the field meta that moves it.
    authored = PathBuilder()
    bend!(authored; radius = 0.06, angle = Particles([0.3, 0.2, -0.1, 0.4]))
    @test length(authored.segments) == 1
    direct = _mc_model() do sb
        straight!(sb; length = 0.1)
        bend!(sb; radius = 0.06, angle = Particles([0.3, 0.2, -0.1, 0.4]))
    end
    err = try
        _fixture_realizations(direct); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 3
    @test err.cause isa SegmentDomainError
    @test (err.cause.segment, err.cause.field, err.cause.value) ==
          (:BendSegment, :angle, -0.1)
    @test_throws SegmentDomainError scalarize(direct, 3)
    @test scalarize(direct, 2) isa FiberModel

    via_meta = _mc_model() do sb
        straight!(sb; length = 0.1)
        bend!(sb; radius = 0.06, angle = π / 2,
              meta = [MetaAdd(:angle, Particles([0.0, 0.1, -2.0, 0.2]))])
    end
    err = try
        _fixture_realizations(via_meta); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 3
    @test err.cause isa BuildSiteError
    @test err.cause.index == 2
    @test err.cause.stage === :field_meta
    @test err.cause.cause isa SegmentDomainError
    @test err.cause.cause.value ≈ π / 2 - 2.0 atol = TEST_GUARD_ROUNDING
end

@testset "a sign-flipping MetaMul(:length) fails its first bad lane (T-GUARDRAIL)" begin
    # A straight's length must be positive in every lane. Lanes 1 and 2 scale it by −1.0
    # and −0.6; realization stops at the lowest failing index and names it.
    err = try
        _fixture_realizations(_b_signflip_length(Particles(_mc_SIGNFLIP))); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 1
    @test err.cause isa BuildSiteError
    @test err.cause.index == 1
    @test err.cause.stage === :field_meta
    @test err.cause.cause isa SegmentDomainError
    @test (err.cause.cause.segment, err.cause.cause.field, err.cause.cause.value) ==
          (:StraightSegment, :length, -0.4)
end

@testset "realization retains ordered paths and cross sections (T-GUARDRAIL)" begin
    realize = _fixture_realizations
    deterministic = _mc_model() do sb
        straight!(sb; length = 0.3)
    end
    one = realize(deterministic)
    @test !one.sampled
    @test length(one.samples) == 1
    @test one.nominal === one.samples[1]

    for lengths in ([0.3], [0.3, 0.5, 0.8])
        ratios = 1.0 .+ lengths ./ 100
        pb = PathBuilder()
        straight!(pb; length = Particles(lengths))
        xs = SMF28(; ellipticity_axis_ratio = Particles(ratios))
        model = FiberModel(pb; cross_section = xs, T_ref_K = _mc_TREF)
        bundle = realize(model)
        @test bundle.sampled
        @test length(bundle.samples) == length(lengths)
        for i in eachindex(lengths)
            @test arc_length(bundle.samples[i].path) ≈
                  lengths[i] atol = TEST_GUARD_ROUNDING
            @test bundle.samples[i].cross_section.ellipticity_axis_ratio ≈
                  ratios[i] atol = TEST_GUARD_ROUNDING
        end
        @test arc_length(bundle.nominal.path) ≈
              sum(lengths) / length(lengths) atol = TEST_GUARD_ROUNDING
    end
end

@testset "nonpositive strain identifies the failed particle (T-GUARDRAIL)" begin
    α = cte(_mc_XS.cladding_material, _mc_TREF)
    model = _mc_model() do sb
        straight!(sb; length = 0.1)
        straight!(sb; length = 0.2,
                  meta = [MetaAdd(:T_K, Particles([0.0, 0.0, -2 / α, 0.0]))])
    end
    err = try
        # Geometry realization is the tested layer; no public propagation claim.
        _fixture_realizations(model); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 3
    @test err.cause isa BuildSiteError
    @test err.cause.index == 2
    @test err.cause.stage === :strain
    @test err.cause.cause isa AssertionError
end

@testset "an uncertain rotator's failing sample is named (T-GUARDRAIL)" begin
    # Sample 3 of the rotator is 1.1·I: unitary deviation |1.1² − 1| = 0.21. The SU(2)
    # check runs as each lane is realized, so `rotator!` accepts the draw and the lane's
    # failure names its sample, with the RotatorJonesError as the cause.
    a = complex(Particles([1.0, 1.0, 1.1, 1.0]), Particles(zeros(4)))
    model = _mc_model() do sb
        straight!(sb; length = 0.1)
        rotator!(sb, JonesMatrix([a 0; 0 conj(a)]))
    end
    err = try
        _fixture_realizations(model); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 3
    @test err.cause isa RotatorJonesError
    @test err.cause.unitary_deviation ≈ 0.21 atol = TEST_GUARD_ROUNDING  # rounding of 1.1²
    @test_throws RotatorJonesError scalarize(model, 3)
    @test scalarize(model, 2) isa FiberModel
end

@testset "threaded cases and lane builds equal serial execution (T-GUARDRAIL)" begin
    # Wavelength cases and lane builds run as tasks. Catches state shared between
    # tasks or results collected out of order: each case must equal, bit for bit, the
    # serial assembly of the same stages. Meaningful with JULIA_NUM_THREADS > 1 (CI).
    # Spun, so the stages include a turning material frame.
    model = _mc_model() do sb
        spin!(sb; rate = 2.0)
        straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
        bend!(sb; radius = 0.06, angle = π / 2, axis_angle = 0.3)
        helix!(sb; radius = 0.05, pitch = 0.03, turns = 0.7,
               meta = [MetaAdd(:T_K, Particles(_mc_TK))])
    end
    λs = [1530e-9, 1550e-9, 1570e-9]
    physical = _fixture_realizations(model)
    runs = Bifrost.PathIntegral._map_tasks(λs) do λ
        _fixture_lane_run(physical, λ, true, _mc_PARAMS;
                          physical_path = physical.physical_path)
    end
    lanes = [Fiber(scalarize(model, j)) for j in 1:particle_count(model)]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    FP, PI = Bifrost.FiberPath, Bifrost.PathIntegral
    for (c, λ) in enumerate(λs)
        J, G, stats = PI._propagate_fiber_frame_sensitivity(
            FP._generator_K_material_lanes(lanes, nominal, λ),
            FP._generator_Kω_material_lanes(lanes, nominal, λ),
            FP._material_frame_lanes(lanes, nominal), fiber_breakpoints(nominal);
            J0 = PI._identity_lanes(length(lanes)), verbose = false, params = _mc_PARAMS)
        @test runs[c].J == Bifrost._lanes_particles(J)
        @test runs[c].J_dw == Bifrost._lanes_particles(G)
        @test runs[c].stats == stats
    end

    fiber = Fiber(Bifrost.FiberPath._nominal_realization(model))
    runs_scalar = Bifrost.PathIntegral._map_tasks(λs) do λ
        _fixed_budget_run(fiber, λ, true, _mc_PARAMS)
    end
    for (c, λ) in enumerate(λs)
        serial = _fixed_budget_run(fiber, λ, true, _mc_PARAMS)
        @test runs_scalar[c].J == serial.J
        @test runs_scalar[c].J_dw == serial.J_dw
        @test runs_scalar[c].stats == serial.stats
    end
end

# A spun, elliptical slice of the benchmark route (`test/benchmark/fixtures.jl`):
# transit, a conduit bend, a metre of 25 cm spool, transit.
# `v` is the :T_K offset on every segment.
function _jonly_route_slice(sb, v)
    meta = [MetaAdd(:T_K, v)]
    spin!(sb; rate = 2π / 12)
    straight!(sb; length = 8.0, meta)
    bend!(sb; radius = 0.15, angle = π / 2, axis_angle = π / 2, meta)
    helix!(sb; radius = 0.125, pitch = 0.003, turns = 1 / (2π * 0.125), meta)
    straight!(sb; length = 10.0, meta)
end
function _jonly_model()
    sb = PathBuilder()
    _jonly_route_slice(sb, Particles(_mc_TK))
    return FiberModel(sb; cross_section = SMF28(ellipticity_axis_ratio = 1.02))
end

@testset "sensitivity = false skips J_dw and DGD and fails closed (T-GUARDRAIL)" begin
    model = _jonly_model()
    λs = [1530e-9, 1570e-9]
    physical = _fixture_realizations(model)
    for λ in λs
        for res in (_fixture_lane_run(physical, λ, false, SolverParams();
                                     physical_path = physical.physical_path),
                    _fixed_budget_run(physical.nominal, λ, false, SolverParams()))
            @test res.J_dw === nothing
            @test res.dgd === nothing
            @test size(res.J) == (2, 2)
            @test !applicable(dgd, res.J, res.J_dw)
        end
    end
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path)
    physical = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0)
    result = solve(PropagationProblem(physical, 1550e-9; quantities = (:J,)))
    @test result.J_dw isa NotComputedError
    @test result.J_dw.field == :J_dw
    @test !applicable(dgd, result.J, result.J_dw)
end

@testset "lane-major solve equals the Particles-valued solve (T-GUARDRAIL)" begin
    # The solver advances an ensemble as lanes of static 2×2s (`_Lanes`); the same
    # generator stacked as `Complex{Particles}` is the reference view. Catches a lane
    # kernel whose arithmetic, operation order or cross-lane step reduction departs
    # from the Particles one: the two must take the same steps and give the same
    # bits, J-only and with sensitivity, on the spun route slice.
    model = _jonly_model()
    lanes = [Fiber(scalarize(model, j)) for j in 1:particle_count(model)]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    breaks = fiber_breakpoints(nominal)
    FP = Bifrost.FiberPath
    J0 = Bifrost.PathIntegral._identity_lanes(length(lanes))
    lanes_of(x) = Bifrost._lanes_particles(x)
    Jl, stl = _propagate_piecewise(FP._generator_K_lanes(lanes, nominal, _mc_LAMBDA),
                                   breaks; J0, verbose = false, params = _mc_PARAMS)
    Jp, stp = _propagate_piecewise(FP._generator_K_ensemble(lanes, nominal, _mc_LAMBDA),
                                   breaks; verbose = false, params = _mc_PARAMS)
    @test lanes_of(Jl) == Jp
    @test stl == stp
    Jl, Gl, stl = _propagate_piecewise_sensitivity(
        FP._generator_K_lanes(lanes, nominal, _mc_LAMBDA),
        FP._generator_Kω_lanes(lanes, nominal, _mc_LAMBDA), breaks;
        J0, verbose = false, params = _mc_PARAMS)
    Jp, Gp, stp = _propagate_piecewise_sensitivity(
        FP._generator_K_ensemble(lanes, nominal, _mc_LAMBDA),
        FP._generator_Kω_ensemble(lanes, nominal, _mc_LAMBDA), breaks;
        verbose = false, params = _mc_PARAMS)
    @test lanes_of(Jl) == Jp
    @test lanes_of(Gl) == Gp
    @test stl == stp
end

@testset "a Particles J0 crosses the fiber-frame loop lane by lane (T-GUARDRAIL)" begin
    # The per-entry eltype of J and G is an uncertain-input slot. The loop carries J and G
    # from interval to interval, turns them into and out of the frame (at a zero angle and
    # not) and through a rotator. Catches a state conversion that coerces the eltype to
    # ComplexF64, which throws, or keeps one lane's state, which moves the others' J by
    # 0.57. Each lane must equal its own scalar solve; the lanes share only the step
    # sequence, sized by the worst lane. Tolerances: arbitrary, dominated by the step
    # controller (rtol 1e-10), as in the Particles-valued K/Kω test; measured at 2e-13.
    PI = Bifrost.PathIntegral
    σx = ComplexF64[0 1; 1 0]
    σz = ComplexF64[1 0; 0 -1]
    K(s) = -20im * (cos(3s) * σz + sin(3s) * σx)
    Kω(s) = -1im * (cos(3s) * σz + sin(3s) * σx)
    breaks = [0.0, 0.3, 0.55, 1.0]
    frame(a, b) = (2 * max(a - 0.3, 0.0), 2 * max(b - 0.3, 0.0))
    jumps = Dict(0.55 => ComplexF64[cos(0.4) -sin(0.4); sin(0.4) cos(0.4)])
    φs = [0.1, 0.7, -0.4]
    φ = Particles(φs)
    c, s = complex(cos(φ), zero(φ)), complex(sin(φ), zero(φ))
    J0 = [c -s; s c]
    kw = (; verbose = false, params = _mc_PARAMS, jumps)
    J, G, _ = PI._propagate_fiber_frame_sensitivity(K, Kω, frame, breaks; J0, kw...)
    Jo, _ = PI._propagate_fiber_frame(K, frame, breaks; J0, kw...)
    @test eltype(J) <: Complex{<:Particles} && eltype(G) <: Complex{<:Particles}
    @test eltype(Jo) <: Complex{<:Particles}
    lane(M, j) = [complex(real(x).particles[j], imag(x).particles[j]) for x in M]
    for j in eachindex(φs)
        J0j = ComplexF64[cos(φs[j]) -sin(φs[j]); sin(φs[j]) cos(φs[j])]
        Jj, Gj, _ = PI._propagate_fiber_frame_sensitivity(K, Kω, frame, breaks; J0 = J0j,
                                                          kw...)
        Joj, _ = PI._propagate_fiber_frame(K, frame, breaks; J0 = J0j, kw...)
        @test maximum(abs, lane(J, j) - Jj) < TEST_ARB_1em8
        @test maximum(abs, lane(G, j) - Gj) < TEST_ARB_1em8 * maximum(abs, Gj)
        @test maximum(abs, lane(Jo, j) - Joj) < TEST_ARB_1em8
    end
end

@testset "Jones-only J equals the sensitivity path's (T-SIM-REGRESSION)" begin
    # The sensitivity step holds J to the Jones-only tolerance and G = ∂ωJ to its own,
    # atol_J_dw + rtol·|G| in seconds. The spun bend and helix make the material-frame
    # generator vary within an interval, yet G's error stays far inside its tolerance, at
    # a fixed rtol and at the controls `solve` derives from the default budgets. So J sets
    # every step and the two modes take the same steps with the same exponential: J agrees
    # bit for bit.
    # Catches a J-only path that drops a generator term, solves another fibre or
    # misaligns lanes — and a change that lets J_dw steer the steps of an ordinary fibre,
    # which must then restate this pin deliberately.
    model = _jonly_model()
    λs = [1530e-9, 1570e-9]
    physical = _fixture_realizations(model)
    budget_params = _initial_budget_params(OutputBudgets(), true)
    for params in (SolverParams(rtol = 1e-8), budget_params), λ in λs
        for (jonly, sens) in (
                (_fixture_lane_run(physical, λ, false, params;
                                   physical_path = physical.physical_path),
                 _fixture_lane_run(physical, λ, true, params;
                                   physical_path = physical.physical_path)),
                (_fixed_budget_run(physical.nominal, λ, false, params),
                 _fixed_budget_run(physical.nominal, λ, true, params)))
            @test jonly.J == sens.J
            @test jonly.stats == sens.stats
        end
    end
end

# =======================================================================
# Common-mode phase under length-changing meta: the common-mode
# integral Φ = ∫ β_mean ds must consume the *physical* per-particle optical path length
# (L_phys = (ds/du)·L0), mirroring the differential generator, not the nominal grid.
# =======================================================================

_cmphase_tension(v) = _mc_model() do sb
    straight!(sb; length = 1.0, meta = [MetaAdd(:tension, v)])
end
_cmphase_TK(v) = _mc_model() do sb
    straight!(sb; length = 1.0, meta = [MetaAdd(:T_K, v)])
end

@testset "common_mode_phase consumes per-particle physical length (T-PHYSICS)" begin
    # T-PHYSICS: for a straight segment β_mean is constant, so Φ = β_mean·L_phys exactly.
    # Length-changing meta makes L_phys per-particle, so the ensemble Φ must equal an
    # independent scalar build at each particle value — each scalar build uses its own
    # elongated physical length. This PathBuilder propagation route scalarizes each
    # realization before binding geometry. The oracle binds each bare scalar
    # directly; a mismatch identifies an error in projected lane geometry/phase.
    # The earlier nominal-length integral summed L0 for every
    # particle, dropping the per-particle length fluctuation; the per-particle
    # equality below is exactly the assertion it would fail.
    for (name, builder, vals) in (
            ("uncertain :tension", _cmphase_tension, _mc_TENSION),
            ("nonzero-mean :T_K",  _cmphase_TK,      _mc_TK),
            # κ varies along a catenary, so each lane's ∫κ² ds differs as well.
            ("uncertain catenary a", _b_catenary_mul_a, _mc_MUL),
        )
        @testset "$name" begin
            physical = _fixture_realizations(
                builder(Particles(vals)))
            Φm = Particles([common_mode_phase(f; λ_m = _mc_LAMBDA)
                            for f in physical.samples])
            @test Φm isa Particles
            for i in eachindex(vals)
                Φi = common_mode_phase(Fiber(builder(vals[i])); λ_m = _mc_LAMBDA)
                @test Φm.particles[i] ≈ Φi rtol = TEST_GUARD_ROUNDING
            end
            # The optical path picks up the per-particle length spread (not collapsed).
            @test pstd(Φm) > 0
        end
    end
end

@testset "common-mode phase of retained physical samples (T-PHYSICS)" begin
    group = ParticleGroup()
    newparticle!(group, "temperature_shift", Uniform(-2.0, 2.0))
    draw, temperature_shift = solve(group; nsamples = 3)
    temperature_shift.particles .= [-1.0, 0.2, 1.0]
    function physical_model(shift; point = nothing)
        path = PathModel()
        straight!(path; length = 1.0, meta = [MetaAdd(:T_K, shift)])
        labframe!(path; point)
        FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0)
    end
    fiber = solve(physical_model(temperature_shift); uncertainty = draw)
    phase = common_mode_phase(fiber; λ_m = _mc_LAMBDA)
    @test phase isa Particles
    @test pstd(phase) > 0
    first_sample = scalarize(fiber, 1)
    target = Tuple(position(first_sample.path, first_sample.s_end))
    for i in eachindex(temperature_shift.particles)
        # The scalar reference must use the ensemble's shared lab endpoint.
        reference = solve(physical_model(temperature_shift.particles[i]; point = target))
        @test phase.particles[i] ≈
              common_mode_phase(reference; λ_m = _mc_LAMBDA) rtol = TEST_GUARD_ROUNDING
    end
end

# =======================================================================
# One degenerate MCM particle must not poison the whole ensemble's error metric.
# `align_global_phase`/`phase_insensitive_error` (`src/path-integral.jl`) chose their
# common phase from `α = tr(A'B)`; an ensemble-wide `_mcm_pmax(absα) == 0` guard cannot
# tell "every particle is Frobenius-orthogonal" apart from "one particle out of many is."
# =======================================================================

@testset "one Frobenius-orthogonal MCM particle among healthy ones (T-GUARDRAIL)" begin
    # Fixed A; particles 1, 2, 4 are A up to a small nonzero global phase (healthy,
    # nontrivial ϕ, like a step-doubling full-step vs. two-half-steps comparison), and
    # particle 3 is exactly Frobenius-orthogonal to A (α = tr(A'B) = 0 bit-exact).
    A = Matrix{ComplexF64}(I, 2, 2)
    B_scalars = [A .* cis(0.01), A .* cis(-0.02),
                 ComplexF64[0 1; 1 0], A .* cis(0.03)]
    @test tr(A' * B_scalars[3]) == 0

    B = [Complex(Particles([real(B_scalars[i][r, c]) for i in eachindex(B_scalars)]),
                 Particles([imag(B_scalars[i][r, c]) for i in eachindex(B_scalars)]))
         for r in 1:2, c in 1:2]

    err = phase_insensitive_error(A, B)
    @test err isa Particles
    @test all(isfinite, err.particles)

    for i in eachindex(B_scalars)
        @test err.particles[i] ≈
              phase_insensitive_error(A, B_scalars[i]) atol = TEST_GUARD_ROUNDING
    end
end

@testset "mueller_to_axis_angle is branch-free across Particles lanes (T-GUARDRAIL)" begin
    # T-GUARDRAIL: the atan(sinθ, cosθ) form must stay elementwise across
    # the particle index like the acos form it replaces. The validity check nominalizes
    # with the entrywise `_mcm_pmean`, which is only a rotation again when the lanes sit
    # close together, so the lanes here share one axis and vary angle by O(1e-6) around
    # a nominal near the identity — the acos form's trouble spot — while still letting
    # per-lane agreement be checked.
    axis_ = (0.0, 0.0, 1.0)
    θ0 = 1e-7
    angles_ = θ0 .+ [-1e-6, -3e-7, 2e-7, 8e-7]
    M_scalars = [axis_angle_to_mueller(axis_, ang) for ang in angles_]

    M_ens = MuellerMatrix([Particles([M[r, c] for M in M_scalars]) for r in 1:4, c in 1:4])

    axis, angle = mueller_to_axis_angle(M_ens)
    @test angle isa Particles
    @test all(a -> a isa Particles, axis)

    for i in eachindex(M_scalars)
        axis_i, angle_i = mueller_to_axis_angle(M_scalars[i])
        @test angle.particles[i] ≈ angle_i rtol = TEST_GUARD_ROUNDING
        for k in 1:3
            @test axis[k].particles[i] ≈ axis_i[k] atol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "a solved Particles Jones matrix keeps its lanes through dgd and mueller (T-GUARDRAIL)" begin
    # Lane i of each query on the ensemble Jones matrix equals the query on sample i
    # alone, and the output budgets are met on every lane. The axis angle puts weight off
    # the diagonal, so a transposed entry would move the Mueller lanes.
    group = ParticleGroup()
    newparticle!(group, "axis_ratio", Uniform(1.005, 1.015))
    draw, ratio = solve(group; nsamples = 3)
    ratio.particles .= [1.0072, 1.0136, 1.0057]
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (11.0, 0.0, 0.0))
    xs = SMF28(ellipticity_axis_ratio = ratio, ellipticity_axis_angle = 0.3)
    model = FiberModel(path; cross_section = xs, T_ref_K = 280.0)
    solution = solve(PropagationProblem(model, 1550e-9; quantities = (:J, :J_dw));
                     uncertainty = draw)
    J = solution.J
    @test J isa JonesMatrix
    @test eltype(J) <: Complex{<:Particles}
    τ = Bifrost.PolarizationMath.dgd(solution.J, solution.J_dw)
    M = mueller(J)
    @test τ isa Particles
    @test eltype(M) <: Particles
    for k in 1:3
        selected = scalarize(solution, k)
        J_k, G_k = selected.J, selected.J_dw
        @test τ.particles[k] ≈ Bifrost.PolarizationMath.dgd(J_k, G_k) rtol =
              TEST_GUARD_ROUNDING
        M_k = mueller(J_k)
        for i in 1:4, j in 1:4
            @test M[i, j].particles[k] ≈ M_k[i, j] atol = TEST_GUARD_ROUNDING
        end
        @test solution.error_estimates.J[k] <= solution.budgets.J
        @test solution.error_estimates.J_dw[k] <= solution.budgets.J_dw
    end
end

# =======================================================================
# Ensemble generators through the solver: a Particles-valued K/Kω pair in ONE
# _propagate_piecewise_sensitivity call must reproduce each lane's scalar solve.
# =======================================================================

@testset "Particles-valued K/Kω solve lane-exactly in one call (T-GUARDRAIL)" begin
    # T-GUARDRAIL: MonteCarloMeasurements arithmetic is elementwise across the
    # particle index and the solver primitives are branch-free (closed-form 2×2
    # exponential, `_mcm_pmax`-reduced step control), so a single Particles-valued
    # integration must equal the M scalar integrations of its lanes to solver
    # tolerance — the premise of the one-path ensemble solve
    # (docs/src/solve-workflow.md). The generator is deliberately awkward:
    # lane-dependent birefringence magnitude AND lane-dependent axis-rotation rate
    # (u-dependent, noncommuting), across two breakpoint intervals so lane state
    # threads through an interval boundary. The only shared object is the adaptive
    # step sequence, sized by the worst lane, so per-lane agreement at the gold
    # thresholds (1e-7 Jones, 1e-5 relative DGD) is the exactness contract.
    Δβ  = [40.0, 55.0, 70.0, 85.0]    # birefringence magnitude per lane (rad/m)
    ρ   = [0.0, 0.8, -1.3, 2.1]       # axis rotation rate per lane (rad/m)
    Δβω = [0.6, 1.1, 1.7, 2.3]        # ∂ω magnitude per lane (test units, O(1))
    M = length(Δβ)

    K_of(δ, r) = u -> begin
        θ = 2 * (0.3 + r * u)
        (-im * δ / 2) * ComplexF64[cos(θ) sin(θ); sin(θ) -cos(θ)]
    end
    # Same axis as K; only the magnitude carries the ω-derivative.
    Kω_of(δω, r) = u -> begin
        θ = 2 * (0.3 + r * u)
        (-im * δω / 2) * ComplexF64[cos(θ) sin(θ); sin(θ) -cos(θ)]
    end

    # Entrywise lane stacking, as `_ensemble_closure` stacks lanes (fiber-ensemble.jl).
    _stack(mats) = [complex(Particles([real(m[i, j]) for m in mats]),
                            Particles([imag(m[i, j]) for m in mats]))
                    for i in 1:2, j in 1:2]
    K_ens  = u -> _stack([K_of(Δβ[j], ρ[j])(u) for j in 1:M])
    Kω_ens = u -> _stack([Kω_of(Δβω[j], ρ[j])(u) for j in 1:M])

    breaks = [0.0, 0.37, 1.0]
    J, G, _ = _propagate_piecewise_sensitivity(K_ens, Kω_ens, breaks;
                                               verbose = false, params = _mc_PARAMS)
    @test all(x -> real(x) isa Particles, J)
    dgd_ens = dgd(J, G)
    @test dgd_ens isa Particles

    jerr = 0.0
    derr = 0.0
    for j in 1:M
        Jj, Gj, _ = _propagate_piecewise_sensitivity(
            K_of(Δβ[j], ρ[j]), Kω_of(Δβω[j], ρ[j]), breaks;
            verbose = false, params = _mc_PARAMS)
        for k in eachindex(Jj)
            jerr = max(jerr, abs(real(J[k]).particles[j] - real(Jj[k])) +
                             abs(imag(J[k]).particles[j] - imag(Jj[k])))
            jerr = max(jerr, abs(real(G[k]).particles[j] - real(Gj[k])) +
                             abs(imag(G[k]).particles[j] - imag(Gj[k])))
        end
        dj = dgd(Jj, Gj)
        derr = max(derr, abs(dgd_ens.particles[j] - dj) / (abs(dj) + 1e-30))
    end
    @test jerr < TEST_ARB_1em8
    @test derr < TEST_ARB_1em6
end

# =======================================================================
# Ensemble generators stacked from per-lane scalar fibers (fiber-ensemble.jl)
# =======================================================================

# Lane j of a Complex{Particles} 2×2 as a plain scalar matrix.
_ens_lane(M, j) = [complex(real(M[r, c]).particles[j],
                           imag(M[r, c]).particles[j]) for r in 1:2, c in 1:2]

# Symmetric/antisymmetric split: `linear_birefringence_generator` is exactly
# symmetric and `circular_birefringence_generator` exactly antisymmetric, so this
# separates the linear (ellipticity/bend/tension) and circular (twist) content of
# a summed generator with no cross-contamination.
sym(A)  = (A + transpose(A)) / 2
asym(A) = (A - transpose(A)) / 2

@testset "ensemble generator — twisted straight under strain: two laws (T-PHYSICS)" begin
    # T-PHYSICS: checks that `_generator_K_ensemble`/`_generator_Kω_ensemble`
    # (src/fiber/fiber-ensemble.jl) stack per-lane generators that match
    # independently derived physics, not just self-consistency of the remapping
    # code. Setup: a straight segment with frozen-in mechanical twist under pure
    # tension strain ε_j (α_j = 1 + ε_j) separates the stacked generator
    # τ_j·K_j(q_j) into two exact laws, split by matrix symmetry (the linear
    # birefringence generator is symmetric, the circular one antisymmetric).
    # K_j is lane j's full generator (`generator_K` on its own scalar `Fiber`,
    # summing the twist and tension/ellipticity terms of this segment); q_j is
    # lane j's own physical arc length and τ_j = α_j is the reference-to-physical
    # stretch relating it to the shared reference parameter u
    # (docs/src/solve-workflow.md):
    #
    # 1. Circular (twist) part — INVARIANT. The physical twist rate divides by
    #    α_j (turns conserved) and Δβ_c is linear in the rate, so the stretch
    #    cancels it:   antisym(τ_j·K_j(q_j)) = antisym(K_plain(u)).
    # 2. Linear (ellipticity) part — SCALES BY α_j. Core noncircularity is a
    #    per-metre property of the glass, untouched by strain; a stretched lane
    #    simply contains more metres:   sym(τ_j·K_j(q_j)) = α_j·sym(K_plain(u)).
    #
    # The ellipticity-axis argument matches on both sides because the accumulated
    # twist phase is invariant: writing t for the segment's authored twist rate,
    # (t/α_j)·(α_j·(u − u0)) = t·(u − u0). Tension
    # birefringence is zero on a straight (∝ curvature) and temperature is
    # untouched, so `plain` (the unstrained scalar fiber) anchors both laws
    # analytically, independent of the remapping code under test. The strains are
    # chosen ZERO-MEAN so the nominal realization — which defines the reference
    # grid — coincides with the authored (unstrained) geometry; a nonzero mean
    # would bake ᾱ into the grid and both laws would pick up 1/ᾱ factors.
    t  = 2.5
    # M = 7, mean exactly zero, all within the 0.93% proof strain of the cladding.
    εs = [-0.0084, -0.0056, -0.0024, 0.000, 0.0028, 0.0052, 0.0084]
    r₀, r₁ = r_core(_mc_XS), r_cladding(_mc_XS)
    E₀ = youngs_modulus(_mc_XS.core_material, _mc_TREF)
    E₁ = youngs_modulus(_mc_XS.cladding_material, _mc_TREF)
    Ē = E₁ + (r₀ / r₁)^2 * (E₀ - E₁)    # the section's area-weighted modulus
    Fs = εs .* (π * r₁^2 * Ē)           # per-lane axial tension realizing ε_j
    model = _mc_model() do sb
        straight!(sb; length = 0.8, twist = t,
                  meta = [MetaAdd(:tension, Particles(Fs))])
    end
    n = particle_count(model)
    lanes = [Fiber(scalarize(model, j)) for j in 1:n]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    K = Bifrost.FiberPath._generator_K_ensemble(lanes, nominal, _mc_LAMBDA)
    Kω = Bifrost.FiberPath._generator_Kω_ensemble(lanes, nominal, _mc_LAMBDA)

    plain = _mc_fiber() do sb
        straight!(sb; length = 0.8, twist = t)
    end
    K_ref  = generator_K(plain, _mc_LAMBDA)
    Kω_ref = generator_Kω(plain, _mc_LAMBDA)

    for u in (0.11, 0.4, 0.73)
        Mref, Mωref = K_ref(u), Kω_ref(u)
        M, Mω = K(u), Kω(u)
        for j in eachindex(εs)
            αj = 1 + εs[j]
            Mj, Mωj = _ens_lane(M, j), _ens_lane(Mω, j)
            @test asym(Mj) ≈ asym(Mref) rtol = TEST_GUARD_ROUNDING
            @test sym(Mj) ≈ αj * sym(Mref) rtol = TEST_GUARD_ROUNDING
            @test asym(Mωj) ≈ asym(Mωref) rtol = TEST_GUARD_ROUNDING
            @test sym(Mωj) ≈ αj * sym(Mωref) rtol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "curvature-parameterized bend/tension terms lift Particles (T-GUARDRAIL)" begin
    # T-GUARDRAIL: the bend and tension cell terms now consume the
    # *un-normalized* curvature components and parameterize the cross section by
    # curvature rather than by bend radius. The MCM contract must survive that:
    # the uncertain `:tension` slot stays free of `Particles`-excluding
    # annotations and comparisons, no `unsafe_comparisons` is needed, and the
    # terms lift to `Particles`-valued generators lane for lane.
    #
    # The geometry layer is scalar by invariant, so (k_x, k_y) — and hence the
    # `sqrt(k2)` the tension term takes — are always `Float64`; only `F` and
    # `T_K` carry particles into these terms. That split is what this pins.
    Fp = Particles(_mc_TENSION)
    sb = PathBuilder()
    straight!(sb; length = 0.4, meta = [MetaAdd(:tension, Fp)])
    bend!(sb; radius = 0.05, angle = π / 3, meta = [MetaAdd(:tension, Fp)])
    model = FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF)

    n = particle_count(model)
    for j in 1:n
        f = Fiber(scalarize(model, j))
        p = f.path
        b = Bifrost.FiberPath._generator_brackets(f, f.cross_section, _mc_LAMBDA, false)
        straight_c, bend_c = 1, 2            # table rows: straight lead-in, bend

        # Straight lane: both curvature-driven terms are exactly zero, whatever
        # this lane's tension — the polynomial form supplies the zero, and a
        # tensioned straight fiber has no bend axis to place it on.
        @test Bifrost.FiberPath._bend_term_local(
            p.seg[straight_c], 0.5 * p.L0[straight_c], b.bend[straight_c]) ==
            zeros(ComplexF64, 2, 2)
        @test Bifrost.FiberPath._tension_term_local(
            f.cross_section, p.seg[straight_c], 0.5 * p.L0[straight_c], _mc_LAMBDA,
            b.T[straight_c], b.tension[straight_c]) == zeros(ComplexF64, 2, 2)

        # Bent lane: the tension term reproduces an independent call at this
        # lane's own curvature and force. Zero force is a lane here (the first
        # entry of `_mc_TENSION`), so the guarded F = 0 branch is exercised too.
        sl = 0.5 * p.L0[bend_c]
        κ_j = curvature(p.seg[bend_c].segment, sl)
        F_j = meta_combine(0.0, p.seg[bend_c].segment, :tension)
        Δβ = birefringence_tension_axial(_mc_XS, _mc_LAMBDA, _mc_TREF;
                                         bend_curvature_per_m = κ_j,
                                         axial_tension_N = F_j)
        c2φ, s2φ = Bifrost.PathGeometry._bend_axis_at(p.seg[bend_c], sl)
        @test Bifrost.FiberPath._tension_term_local(f.cross_section, p.seg[bend_c], sl,
                                                    _mc_LAMBDA, b.T[bend_c],
                                                    b.tension[bend_c]) ≈
              linear_birefringence_generator(Δβ, c2φ, s2φ) rtol = TEST_GUARD_ROUNDING

        # The bracket column holds the row's tension as authored, one read per row.
        @test eltype(b.tension) == Float64
        @test b.tension[straight_c] == _mc_TENSION[j]
        @test b.tension[bend_c] == _mc_TENSION[j]
    end

    # The term lifts a `Particles` tension lane for lane. A Fiber is scalar, so its
    # column holds Float64; the Particles value is handed to the term as the row sum
    # hands it the column's element.
    f = Fiber(scalarize(model, 1))
    p = f.path
    b = Bifrost.FiberPath._generator_brackets(f, f.cross_section, _mc_LAMBDA, false)
    sl = 0.5 * p.L0[2]
    M = Bifrost.FiberPath._tension_term_local(f.cross_section, p.seg[2], sl, _mc_LAMBDA,
                                              b.T[2], Fp)
    @test M[1, 2] isa Complex{<:Particles}
    for j in 1:n
        fj = Fiber(scalarize(model, j))
        bj = Bifrost.FiberPath._generator_brackets(fj, fj.cross_section, _mc_LAMBDA,
                                                   false)
        Mj = Bifrost.FiberPath._tension_term_local(fj.cross_section, fj.path.seg[2], sl,
                                                   _mc_LAMBDA, bj.T[2], bj.tension[2])
        @test real(M[1, 2]).particles[j] ≈ real(Mj[1, 2]) rtol = TEST_GUARD_ROUNDING
    end

    # The stacked ensemble generator still carries `Particles` through the row
    # whose birefringence the restructured terms supply. What each lane of it
    # must *equal* — the nominal-grid remap `τ_j·K_j(q_j)` — is pinned by the
    # spun-bend testset below; here it is only the lifting that is at issue.
    lanes   = [Fiber(scalarize(model, j)) for j in 1:n]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    K = Bifrost.FiberPath._generator_K_ensemble(lanes, nominal, _mc_LAMBDA)
    grid = nominal.path
    M_bend = K(grid.u0[2] + 0.5 * grid.L0[2])
    @test M_bend[1, 1] isa Complex{<:Particles}
    @test length(real(M_bend[1, 1]).particles) == n
end

@testset "ensemble generator — spun bend under tension: two axes (T-PHYSICS)" begin
    # T-PHYSICS: a bend segment (curvature couples tension birefringence AND
    # scales with strain, unlike the straight segment above) carrying mechanical
    # spin (rotating the ellipticity axis, independent of twist) under per-lane
    # axial tension F_j ≥ 0 (α_j = 1 + F_j/(π r1² E1), same Hooke's-law relation
    # as above — tension must stay nonnegative, so unlike the straight case this
    # model cannot use a zero-mean signed strain). The stacked generator
    # τ_j·K_j(q_j) separates into two laws on two *different* axes: the
    # geometric bend-plane axis (bend-stress birefringence plus tension-bend
    # coupling, from `_bend_axis_at` — neither is rotated by spin) and the
    # ellipticity axis (rotated by the accumulated spin phase). Both are derived
    # relative to the *nominal* (mean-strain) build, since that is what defines
    # the shared reference grid (docs/src/solve-workflow.md) — the tension floor
    # rules out the zero-mean simplification the straight-segment test uses.
    #
    # A BendSegment's *radius* scales by α_j under strain (angle preserved,
    # `_length_fields(::BendSegment) = (:radius,)`), so lane j's own physical
    # radius is R_j and the remap stretch for this (single) cell is
    # τ_j = R_j/R_nom. Writing κ = 1/R:
    #
    # 1. Bend-stress birefringence (∝ κ²; bibkey:ulrich1980a):
    #        τ_j·Δβ_b(κ_j) = τ_j·Δβ_b(κ_nom)/τ_j² = Δβ_b(κ_nom)·(R_nom/R_j),
    #    an inverse-radius-ratio law — distinct from both the twist-invariance
    #    and ellipticity-scaling laws of the straight-segment test.
    # 2. Tension-bend coupling (∝ κ·F; bibkey:rashleigh1980a): the curvature's
    #    1/τ_j and the outer τ_j cancel exactly, leaving lane j's own force
    #    evaluated at the *nominal* radius with no leftover strain factor:
    #        τ_j·Δβ_t(κ_j, F_j) = Δβ_t(κ_nom, F_j).
    # 3. Ellipticity (a per-metre glass property, untouched by strain, so its
    #    *local* value is lane-independent) scales the same way any
    #    length-additive quantity does: τ_j·Δβ_ε = Δβ_ε·(R_j/R_nom). Its axis is
    #    rotated by the accumulated spin phase, which is invariant across lanes
    #    at the same authored fraction — turns conservation, exactly as for
    #    mechanical twist above — so every lane shares one axis.
    #
    # Bend and tension-bend share the geometric bend axis; ellipticity carries
    # its own, spin-rotated axis. The two sum as independent linear-
    # birefringence contributions (`linear_birefringence_generator` is linear in
    # Δβ at fixed axis, and the local generator is a plain sum of terms). No
    # mechanical twist is authored here, so the circular (antisymmetric) part
    # must vanish identically — spin alone never generates circular
    # birefringence.
    R_a   = 0.05            # m, authored bend radius (R ≫ r_cladding = 125 µm)
    ang   = π / 3
    axang = π / 6
    ξ     = 3.3              # rad/m, mechanical spin rate
    Fs2   = [0.0, 0.6, 1.3, 2.1, 3.0, 4.2, 6.0]   # N, per-lane axial tension (M = 7)

    sb = PathBuilder()
    spin!(sb; rate = ξ)
    bend!(sb; radius = R_a, angle = ang, axis_angle = axang,
          meta = [MetaAdd(:tension, Particles(Fs2))])
    model = FiberModel(sb; cross_section = _mc_XS, T_ref_K = _mc_TREF)

    n = particle_count(model)
    lanes = [Fiber(scalarize(model, j)) for j in 1:n]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    K = Bifrost.FiberPath._generator_K_ensemble(lanes, nominal, _mc_LAMBDA)
    Kω = Bifrost.FiberPath._generator_Kω_ensemble(lanes, nominal, _mc_LAMBDA)
    grid = nominal.path
    c = 1                                   # the bend (its only finite table row)
    lane_paths = [f.path for f in lanes]
    @test count(>(0.0), grid.L0) == 1       # one finite segment

    R_nom = grid.seg[c].segment.radius
    c2φb, s2φb = Bifrost.PathGeometry._bend_axis_at(grid.seg[c], 0.0)

    Δβb_nom  = birefringence_bending(_mc_XS, _mc_LAMBDA, _mc_TREF;
                                     bend_curvature_per_m = inv(R_nom))
    Δβbω_nom = birefringence_bending_dω(_mc_XS, _mc_LAMBDA, _mc_TREF;
                                        bend_curvature_per_m = inv(R_nom))
    Δβε_nom  = birefringence_core_noncircularity(_mc_XS, _mc_LAMBDA, _mc_TREF) +
               birefringence_thermal_stress_asymmetric(_mc_XS, _mc_LAMBDA, _mc_TREF)
    Δβεω_nom = birefringence_core_noncircularity_dω(_mc_XS, _mc_LAMBDA, _mc_TREF) +
               birefringence_thermal_stress_asymmetric_dω(_mc_XS, _mc_LAMBDA, _mc_TREF)

    for u in (0.2, 0.55, 0.9) .* grid.L0[c]
        sl = u - grid.u0[c]                 # built path: u is physical arc length
        φε = _mc_XS.ellipticity_axis_angle +
             Bifrost.PathGeometry._path_spin_phase(grid, c, sl)
        c2φe, s2φe = cos(2φε), sin(2φε)

        M, Mω = K(u), Kω(u)
        for j in eachindex(lanes)
            R_j = lane_paths[j].seg[c].segment.radius
            ratio = R_nom / R_j              # = 1/τ_j for this cell

            Δβt  = birefringence_tension_axial(_mc_XS, _mc_LAMBDA, _mc_TREF;
                       bend_curvature_per_m = inv(R_nom), axial_tension_N = Fs2[j])
            Δβtω = birefringence_tension_axial_dω(_mc_XS, _mc_LAMBDA, _mc_TREF;
                       bend_curvature_per_m = inv(R_nom), axial_tension_N = Fs2[j])

            Δβ_curv  = Δβb_nom * ratio + Δβt
            Δβ_curvω = Δβbω_nom * ratio + Δβtω
            Δβ_ell   = Δβε_nom / ratio
            Δβ_ellω  = Δβεω_nom / ratio

            pred  = linear_birefringence_generator(Δβ_curv, c2φb, s2φb) +
                    linear_birefringence_generator(Δβ_ell, c2φe, s2φe)
            predω = linear_birefringence_generator(Δβ_curvω, c2φb, s2φb) +
                    linear_birefringence_generator(Δβ_ellω, c2φe, s2φe)

            Mj, Mωj = _ens_lane(M, j), _ens_lane(Mω, j)
            @test norm(asym(Mj)) <= TEST_GUARD_ROUNDING * norm(Mj)
            @test norm(asym(Mωj)) <= TEST_GUARD_ROUNDING * norm(Mωj)
            @test Mj ≈ pred rtol = TEST_GUARD_ROUNDING
            @test Mωj ≈ predω rtol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "ensemble generator — lane values are the lanes' own generators (T-GUARDRAIL)" begin
    # T-GUARDRAIL: on a heterogeneous model (uncertain bend radius, thermal strain,
    # uncertain jumpto! target — per-lane connector shapes), lane j of the stacked
    # closure must equal τ_cj·K_j(u_j) with K_j the lane's own scalar generator and
    # (τ_cj, u_j) the documented remap (solve-workflow.md): the stack carries no
    # physics of its own.
    model = _mc_model() do sb
        bend!(sb; radius = 0.06 + 0.005 * Particles(_mc_FRAC), angle = π / 2,
              axis_angle = π / 3, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
        straight!(sb; length = 0.3)
        jumpto!(sb; point = (0.15, 0.05, 0.5 + Particles(_mc_JUMP_Z)),
                min_bend_radius = 0.1)
    end
    n = particle_count(model)
    lanes = [Fiber(scalarize(model, j)) for j in 1:n]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    K = Bifrost.FiberPath._generator_K_ensemble(lanes, nominal, _mc_LAMBDA)
    Kω = Bifrost.FiberPath._generator_Kω_ensemble(lanes, nominal, _mc_LAMBDA)
    grid = nominal.path
    for u in (0.05, 0.2, 0.45, 0.71)
        c = Bifrost.PathGeometry._route_cell_index(grid, u)
        M, Mω = K(u), Kω(u)
        for j in eachindex(lanes)
            lp = lanes[j].path
            τ = lp.L0[c] / grid.L0[c]
            uj = lp.u0[c] + τ * (u - grid.u0[c])
            @test _ens_lane(M, j) ≈
                  τ * generator_K(lanes[j], _mc_LAMBDA)(uj) rtol = TEST_GUARD_ROUNDING
            @test _ens_lane(Mω, j) ≈
                  τ * generator_Kω(lanes[j], _mc_LAMBDA)(uj) rtol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "ensemble generator — cell-edge remap stays on its own cell (T-GUARDRAIL)" begin
    # The ensemble closure routes `u` on the nominal grid but hands
    # each lane a *recomputed* coordinate `u_j = u0_j + τ·(u - u0_c)`. That
    # product can round a hair past lane j's own cell edge, where lane-side
    # routing must stay with cell `c` rather than jumping to the next segment's
    # physics. Cell edges are the tightest case for that rounding, so probe
    # there: each lane's value must still be its own `τ·K_j(u_j)`.
    model = _mc_model() do sb
        bend!(sb; radius = 0.06 + 0.005 * Particles(_mc_FRAC), angle = π / 2,
              axis_angle = π / 3, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
        straight!(sb; length = 0.3)
        jumpto!(sb; point = (0.15, 0.05, 0.5 + Particles(_mc_JUMP_Z)),
                min_bend_radius = 0.1)
    end
    n = particle_count(model)
    lanes = [Fiber(scalarize(model, j)) for j in 1:n]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model))
    K = Bifrost.FiberPath._generator_K_ensemble(lanes, nominal, _mc_LAMBDA)
    grid = nominal.path

    for c in eachindex(grid.seg)
        grid.L0[c] > 0.0 || continue               # finite rows only (skip zero-length)
        gc_u0, gc_L0 = grid.u0[c], grid.L0[c]
        M = K(gc_u0 + gc_L0)                        # exact far edge of row c
        for j in eachindex(lanes)
            lp = lanes[j].path
            τ = lp.L0[c] / gc_L0
            uj = lp.u0[c] + τ * ((gc_u0 + gc_L0) - gc_u0)
            Kj = generator_K(lanes[j], _mc_LAMBDA)
            @test _ens_lane(M, j) ≈ τ * Kj(uj) rtol = TEST_GUARD_ROUNDING
        end
    end

    # The stacked closure carries the same closed domain as its lanes.
    L = grid.u0[end] + grid.L0[end]
    @test all(isfinite, _ens_lane(K(0.0), 1))
    @test all(isfinite, _ens_lane(K(L), 1))
    @test_throws ArgumentError K(-1e-6)
    @test_throws ArgumentError K(L + 1e-6)
end

@testset "breakpoints are exactly the segment-table boundaries (T-GUARDRAIL)" begin
    # Breakpoints and the propagation walk used to be two independently
    # maintained walks with no guardrail; the solver's interval endpoints could
    # drift from the reference intervals in the last ulps. Breakpoints now read the
    # segment table directly, so the two sets must be bit-identical — == , not ≈.
    model = _h_spin_chain_holonomy(Particles(_mc_ADD_ANG))
    f = Fiber(scalarize(model, 2))
    p = f.path
    bps = Bifrost.PathGeometry.breakpoints(p)
    finite = [c for c in eachindex(p.seg) if p.L0[c] > 0.0]
    boundary = sort(unique(vcat([p.u0[c] for c in finite],
                                [p.u0[finite[end]] + p.L0[finite[end]]])))
    @test bps == boundary
end

@testset "ensemble generator — mismatched lane topology is rejected (T-GUARDRAIL)" begin
    # Lanes must be realizations of one authored model; a lane with a different
    # cell count is a caller error, named loudly rather than mis-stacked.
    model_a = _mc_model() do sb
        straight!(sb; length = 0.4, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
    end
    model_b = _mc_model() do sb
        straight!(sb; length = 0.2, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
        bend!(sb; radius = 0.08, angle = π / 4)
    end
    lanes_bad = [Fiber(scalarize(model_a, 1)), Fiber(scalarize(model_b, 2))]
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(model_a))
    @test_throws ArgumentError Bifrost.FiberPath._generator_K_ensemble(
        lanes_bad, nominal, _mc_LAMBDA)
end

# =======================================================================
# step-index.jl — guided-mode phase and group index
# =======================================================================

@testset "MCM :: step-index.jl (_eff and _total indices lift per particle)" begin
    xs = SMF28()
    λ = 1550e-9
    T = 290.0 ± 2.0

    # T-GUARDRAIL: uncertain T flows through the LP₀₁ index and the draw-stress shift
    # with no reduction, so each particle of the result is the scalar evaluation at
    # that particle's temperature. Catches a mean coercion or a per-particle branch.
    for f in (n_phase_eff, n_phase_eff_dw, n_group_eff,
              n_phase_total, n_phase_total_dw, n_group_total, n_shift_stress_thermal_dw)
        y = f(xs, λ, T)
        @test y isa Particles
        for i in (1, 17, length(T.particles))
            @test y.particles[i] ≈ f(xs, λ, T.particles[i]) rtol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "MCM :: step-index.jl (LP01 eigenvalue and Bessel series) (T-GUARDRAIL)" begin
    # The LP₀₁ Newton solve and its Bessel series are branch-free arithmetic, so both
    # ensemble kinds lift through them: each lane equals the scalar solve at its own V,
    # bit for bit, on a deterministic grid spanning the solve's range. Catches a
    # function whose MCM method differs from Base's: with `log` in place of `log1p` in
    # the K series (SLEEF's fast log), dU/dV misses by up to 7.8e-15, and the
    # derivatives of the indices built on it by up to 2.4e-14.
    V_lanes = collect(range(1.0, 2.5; length = 151))
    for P in (Particles, StaticParticles)
        U, U_dV = Bifrost.FiberCS._lp01_eigenvalue(P(V_lanes))
        @test U isa P
        for j in eachindex(V_lanes)
            Uj, Uj_dV = Bifrost.FiberCS._lp01_eigenvalue(V_lanes[j])
            @test U.particles[j] == Uj
            @test U_dV.particles[j] == Uj_dV
        end
    end
end

@testset "MCM :: step-index.jl (common-mode bend shift) (T-GUARDRAIL)" begin
    # G and the bend shift are branch-free arithmetic on the LP₀₁ solve, so uncertain V,
    # T and curvature lift through them: each lane equals the scalar evaluation at its
    # own value. Catches a mean coercion or a per-particle branch.
    G = Bifrost.FiberCS._β_sq_shift_bend_mode_factor
    V_lanes = [1.6, 2.03, 2.39]
    c₀, c₁ = 2470.0, 2453.0
    for P in (Particles, StaticParticles)
        g = G(P(V_lanes), c₀, c₁)
        @test g isa P
        for j in eachindex(V_lanes)
            @test g.particles[j] ≈ G(V_lanes[j], c₀, c₁) rtol = TEST_GUARD_ROUNDING
        end
    end
    T = _mc_TREF .+ Particles(_mc_TK)
    Δβ = β_shift_stress_bend(_mc_XS, _mc_LAMBDA, T; bend_curvature_per_m = 20.0)
    @test Δβ isa Particles
    for j in eachindex(_mc_TK)
        @test Δβ.particles[j] ≈
              β_shift_stress_bend(_mc_XS, _mc_LAMBDA, _mc_TREF + _mc_TK[j];
                                  bend_curvature_per_m = 20.0) rtol = TEST_GUARD_ROUNDING
    end
    κ_lanes = 1 ./ (0.06 .+ _mc_ADD_R)
    Δβ = β_shift_stress_bend(_mc_XS, _mc_LAMBDA, _mc_TREF;
                             bend_curvature_per_m = Particles(κ_lanes))
    @test Δβ isa Particles
    for j in eachindex(κ_lanes)
        @test Δβ.particles[j] ≈
              β_shift_stress_bend(_mc_XS, _mc_LAMBDA, _mc_TREF;
                                  bend_curvature_per_m = κ_lanes[j]) rtol =
                  TEST_GUARD_ROUNDING
    end
end

@testset "MCM :: cross_section_report lifts per particle (T-GUARDRAIL)" begin
    xs = SMF28(ellipticity_axis_ratio = 1.01)
    λ = 1550e-9
    T = 290.0 ± 2.0

    # Each particle of a report field is the scalar report's value at that particle's
    # temperature. Catches a field reduced to its mean or computed outside the lift.
    r = cross_section_report(xs; λ_m = λ, T_K = T)
    for i in (1, 17, length(T.particles))
        rᵢ = cross_section_report(xs; λ_m = λ, T_K = T.particles[i])
        for field in (:n_phase_eff, :n_group_total, :dispersion_parameter,
                      :mode_area_eff_m2, :birefringence_core_noncircularity_per_m)
            @test getfield(r, field).particles[i] ≈ getfield(rᵢ, field) rtol =
                TEST_GUARD_ROUNDING
        end
    end
end

@testset "MCM :: cross_section_report bounds the cutoff at the ensemble extremes (T-GUARDRAIL)" begin
    # A cutoff below the germania window at every temperature of the ensemble: both
    # extremes are the bound, and the lifted fields still lift. Catches an uncertain T_K
    # reaching the cutoff search unreduced, or the bound path dropping the lift.
    xs = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 7.5e-6, 125e-6)
    T = Particles([291.0, 296.5, 297.25, 303.0])
    r = cross_section_report(xs; λ_m = 1550e-9, T_K = T)
    bound = CutoffWavelengthBound(:below, runtime_range(xs.core_material).λ.lo)
    @test r.cutoff_wavelength_min_m === bound
    @test r.cutoff_wavelength_max_m === bound
    @test r.n_phase_eff isa Particles
end

# =======================================================================
# step-index.jl — acoustic mode / Brillouin shift
# =======================================================================

@testset "MCM :: step-index.jl (acoustic mode / Brillouin shift)" begin
    xs = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6)
    λ = 1550e-9
    T_nom = 290.0
    T = T_nom ± 2.0

    # T-GUARDRAIL: uncertain T flows through the fixed-point acoustic-mode solve.
    # The cutoff and convergence guards reduce over the ensemble extrema
    # (`_mcm_pmin(radicand)`, `_mcm_pmax(|Δv_eff|/v_eff)`),
    # so ν_B lifts to Particles with no per-particle conditional.
    νB = brillouin_freq_shift(xs, λ, T)
    @test νB isa Particles
    @test pmean(νB) ≈ brillouin_freq_shift(xs, λ, T_nom) rtol=1e-4

    terms = Bifrost.FiberCS._acoustic_mode_terms(xs, λ, T)
    @test terms.v_eff isa Particles
    @test terms.nu_B isa Particles
    @test terms.iterations <= 5
end

# =======================================================================
# nonlinear/ — nl_gain and nl_intensity
# =======================================================================

@testset "MCM :: nonlinear (nl_gain / nl_intensity)" begin
    cs = SMF28()
    sb = PathBuilder(); straight!(sb; length = 1.0)
    fib = Fiber(sb; cross_section = cs, T_ref_K = 290.0)
    λ = 1550e-9; f = u.c / λ
    T = 290.0 ± 2.0
    I1 = 1e-3 / mode_area_eff(cs, λ, 290.0)
    νB = brillouin_freq_shift(cs, λ, 290.0)

    # T-GUARDRAIL: uncertain T_K lifts through nl_gain (both kinds) and
    # nl_intensity with no per-particle branch.
    g_peak = brillouin_gain_peak(cs.core_material, λ, T; linewidth_Hz = 28e6)
    @test g_peak isa Particles
    @test pmean(g_peak) ≈ brillouin_gain_peak(cs.core_material, λ, 290.0;
                                             linewidth_Hz = 28e6) rtol = 1e-3
    gB = nl_gain(:brillouin, cs, f, νB, :back; T_K = T, linewidth_Hz = 28e6)
    gR = nl_gain(:raman, cs, f, 13.2e12, :forward; T_K = T, model = :tabulated)
    @test gB isa Particles
    @test gR isa Particles
    @test pmean(gR) ≈ nl_gain(:raman, cs, f, 13.2e12, :forward; T_K = 290.0,
                              model = :tabulated) rtol = 1e-3

    iB = nl_intensity(:brillouin, fib, f, νB, :back, 25e3, I1;
                      T_K = T, linewidth_Hz = 28e6)
    iR = nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, I1; T_K = T, model = :tabulated)
    @test iB isa Particles
    @test iR isa Particles

    # T-GUARDRAIL: the SBS threshold at each temperature matches the scalar estimate.
    temperatures = Particles([280.0, 290.0, 299.0])
    thresholds = brillouin_threshold(fib, f, 25e3; T_K = temperatures)
    for i in eachindex(temperatures.particles)
        expected = brillouin_threshold(fib, f, 25e3; T_K = temperatures.particles[i])
        @test thresholds.particles[i] ≈ expected rtol = TEST_GUARD_ROUNDING
    end

    # T-GUARDRAIL: the swept-offset spectra carry the uncertainty per offset and
    # reduce to the scalar path with no per-particle branch.
    Δfs = collect(range(12.0e12, 14.0e12; length = 5))
    spec = nl_gain(:raman, cs, f, Δfs, :forward; T_K = T, model = :tabulated)
    @test eltype(spec.gain) <: Particles
    for i in eachindex(Δfs)
        @test pmean(spec.gain[i]) ≈
              nl_gain(:raman, cs, f, Δfs[i], :forward; T_K = 290.0, model = :tabulated) rtol = 1e-3
    end

    # T-GUARDRAIL: uncertain T_K lifts through the polarization-resolved receiver. The
    # transport is deterministic and the temperature enters only the source weights, so
    # each sample matches its scalar evaluation up to the reassociation of Particles
    # arithmetic. A channel refines on the worst sample, so its samples match their
    # scalar channels within the requested accuracy instead.
    path = PathModel()
    straight!(path; length = 100.0)
    birefringent = solve(FiberModel(path;
                                    cross_section = SMF28(ellipticity_axis_ratio = 1.002),
                                    T_ref_K = 290.0))
    temperatures = Particles([280.0, 290.0, 299.0])
    pump = JonesVector([0.8, 0.6im])
    for (kind, Δf, dir) in ((:raman, 3e12, :forward), (:brillouin, νB, :back))
        lifted = nl_coherency(kind, birefringent, f, Δf, dir, I1; T_K = temperatures, pump,
                              require_labframe = false)
        channel = (Δf - 1e9, Δf + 1e9)
        lifted_channel = nl_coherency(kind, birefringent, f, 0.0, dir, I1; channel, pump,
                                      T_K = temperatures, require_labframe = false)
        @test lifted.power isa Particles
        for i in eachindex(temperatures.particles)
            T_i = temperatures.particles[i]
            scalar = nl_coherency(kind, birefringent, f, Δf, dir, I1; T_K = T_i, pump,
                                  require_labframe = false)
            @test lifted.power.particles[i] ≈ scalar.power rtol = 1e-12
            @test lifted.analyzers.V.particles[i] ≈ scalar.analyzers.V rtol = 1e-12
            scalar_channel = nl_coherency(kind, birefringent, f, 0.0, dir, I1; channel,
                                          pump, T_K = T_i, require_labframe = false)
            @test lifted_channel.power.particles[i] ≈ scalar_channel.power rtol =
                TEST_ARB_1em6
        end
    end
end

@testset "T-GUARDRAIL: particle-valued matrix queries retain samples" begin
    PM = Bifrost.PolarizationMath
    angles = [0.0, 0.3, π, 4.0]
    delays = [0.0, 2e-12, 4e-12, 1e-12]
    matrices = [ComplexF64[cis(δ / 2) 0; 0 cis(-δ / 2)] for δ in angles]
    derivatives = [im .* J * ComplexF64[τ/2 0; 0 -τ/2]
                   for (J, τ) in zip(matrices, delays)]
    for P in (Particles, StaticParticles)
        pack(values) = complex(P(real.(values)), P(imag.(values)))
        J = [pack([M[i, j] for M in matrices]) for i in 1:2, j in 1:2]
        G = [pack([M[i, j] for M in derivatives]) for i in 1:2, j in 1:2]
        dgds = PM.dgd(J, G)
        phases = PM.phase_differential(J)
        @test dgds isa P
        @test phases isa P
        for i in eachindex(angles)
            @test dgds.particles[i] ≈ delays[i] atol =
                  TEST_GUARD_ROUNDING * maximum(delays)
            @test phases.particles[i] ≈
                  min(mod(angles[i], 2π), 2π - mod(angles[i], 2π)) atol =
                  TEST_GUARD_ROUNDING
        end
        # Independent scalar Hermitian eigensolver checks mixed matrix entries.
        mixed_J = [ComplexF64[cos(θ) im*sin(θ); im*sin(θ) cos(θ)]
                   for θ in (0.1, 0.3, 0.5, 0.7)]
        mixed_H = [ComplexF64[(2+i)*1e-12 (0.3+0.1im*i)*1e-12;
                             (0.3-0.1im*i)*1e-12 -i*1e-12] for i in 1:4]
        mixed_G = [im .* a * b for (a, b) in zip(mixed_J, mixed_H)]
        particle_J = [pack([M[i, j] for M in mixed_J]) for i in 1:2, j in 1:2]
        particle_G = [pack([M[i, j] for M in mixed_G]) for i in 1:2, j in 1:2]
        mixed_dgd = PM.dgd(particle_J, particle_G)
        for i in eachindex(mixed_H)
            eigenvalues = eigvals(Hermitian(mixed_H[i]))
            @test mixed_dgd.particles[i] ≈
                  eigenvalues[end] - eigenvalues[1] rtol = TEST_GUARD_ROUNDING
        end
        bad = copy(J)
        bad[1, 1] *= P([1.0, 1.0, 1.01, 1.0])
        @test_throws ArgumentError PM.dgd(bad, G)
        @test_throws ArgumentError PM.phase_differential(bad)
    end
end

@testset "jones(::StokesVector) is lane-exact up to V (T-GUARDRAIL)" begin
    # Lanes from far off V to exactly V: each lane's Jones vector is the scalar
    # conversion of that lane's Stokes vector, so no decision is shared across lanes.
    ϕ = 0.7
    lanes = [[1.0, -cos(η), sin(η) * cos(ϕ), sin(η) * sin(ϕ)] for η in (0.3, 1.1e-8, 0.0)]
    S = StokesVector([Particles([lane[k] for lane in lanes]) for k in 1:4])
    ψ = jones(S)
    for i in eachindex(lanes)
        ψ_i = jones(StokesVector(lanes[i]))
        for k in 1:2
            @test real(ψ[k]).particles[i] ≈ real(ψ_i[k]) atol = TEST_GUARD_ROUNDING
            @test imag(ψ[k]).particles[i] ≈ imag(ψ_i[k]) atol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "eigenpolarizations of an uncertain-axis retarder, lane by lane (T-PHYSICS)" begin
    # retarder(θ, δ) has eigenvalues e^{∓iδ/2} for every axis θ, with the fast state
    # (cos θ, sin θ), so each lane carries the closed form for its own θ. A general
    # eigensolver ordering its two eigenvalues lane by lane would mix them.
    θ = 0.3 + 0.01 * Particles(100)
    ep = eigenpolarizations(Canonical.retarder(θ, 1.0))
    @test all(isapprox.(imag(ep.fast.eigenvalue).particles, -sin(0.5);
                        atol = TEST_GUARD_ROUNDING))
    @test all(isapprox.(imag(ep.slow.eigenvalue).particles, sin(0.5);
                        atol = TEST_GUARD_ROUNDING))
    @test all(isapprox.(real(ep.fast.state[1]).particles, cos.(θ.particles);
                        atol = TEST_GUARD_ROUNDING))
    @test all(isapprox.(real(ep.fast.state[2]).particles, sin.(θ.particles);
                        atol = TEST_GUARD_ROUNDING))
end

@testset "eigenpolarizations: each lane is its own matrix's (T-GUARDRAIL)" begin
    # A linear retarder, an elliptical rotator times i (det J = −1, the square root's
    # branch cut), retardances on either side of π, where the labels swap, and a
    # half-wave plate at Float64 π.
    lanes = [Canonical.retarder(0.3, 1.0),
             JonesMatrix(im .* Matrix(Canonical.rotator((0.4, 0.3, 0.6, 0.6)))),
             Canonical.retarder(1.2, π - 1e-9), Canonical.retarder(1.2, π + 1e-9),
             Canonical.hwp(0.3)]
    pack(lanes) = JonesMatrix([complex(Particles([real(L[r, c]) for L in lanes]),
                                       Particles([imag(L[r, c]) for L in lanes]))
                               for r in 1:2, c in 1:2])
    ep = eigenpolarizations(pack(lanes))
    for i in eachindex(lanes), role in (:fast, :slow)
        lane, scalar = ep[role], eigenpolarizations(lanes[i])[role]
        for (x, y) in zip((lane.state..., lane.eigenvalue),
                          (scalar.state..., scalar.eigenvalue))
            @test real(x).particles[i] ≈ real(y) atol = TEST_GUARD_ROUNDING
            @test imag(x).particles[i] ≈ imag(y) atol = TEST_GUARD_ROUNDING
        end
    end
    # One lane at zero retardance has no fast state, so the ensemble has none.
    degenerate = pack([Canonical.retarder(0.3, 1.0), JonesMatrix([1.0 0.0; 0.0 1.0])])
    @test_throws EigenpolarizationDegenerateError eigenpolarizations(degenerate)
end

@testset "fluorinated-silica properties under uncertain T_K (T-GUARDRAIL)" begin
    glass = SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.01))

    # The elastic properties lift Particles T_K within 20–26 °C, lane for lane. Density did
    # not change measurably over that range, so it stays scalar.
    T = Particles(collect(range(293.5, 298.8; length = 16)))
    @test density(glass, T) == density(glass, 296.15)
    for property in (velocity_acoustic, youngs_modulus, poisson_ratio)
        p = property(glass, T)
        @test p isa Particles
        for i in eachindex(T.particles)
            @test p.particles[i] ≈ property(glass, T.particles[i]) rtol = 1e-14
        end
    end
    # An ensemble reaching outside 20–26 °C is rejected on its extreme lane.
    @test_throws ArgumentError density(glass, Particles([296.0, 299.2]))

    # The index lifts Particles T_K within 20–30 °C, lane for lane; an ensemble reaching
    # outside is rejected on its extreme lane.
    T_n = Particles(collect(range(293.5, 302.8; length = 16)))
    n = refractive_index(glass, 1550e-9, T_n)
    @test n isa Particles
    for i in eachindex(T_n.particles)
        @test n.particles[i] ≈
              refractive_index(glass, 1550e-9, T_n.particles[i]) rtol = 1e-14
    end
    @test_throws ArgumentError refractive_index(glass, 1550e-9, Particles([293.15, 303.2]))
end

@testset "temperature-only properties under uncertain T_K (T-GUARDRAIL)" begin
    # An ensemble inside the window returns the scalar constant; one reaching outside is
    # rejected on its extreme lane, whichever side.
    T_inside = Particles([201.0, 247.3, 296.15, 324.9])
    for material in (SiO2(), GeO2(), SilicaGermaniaGlass(0.036))
        window = runtime_range(material).T_K
        for property in (cte, softening_temperature, poisson_ratio, photoelastic_constants,
                         youngs_modulus, density, velocity_acoustic)
            @test property(material, T_inside) == property(material, 296.15)
            @test_throws ArgumentError property(material,
                                                Particles([296.15, nextfloat(window.hi)]))
            @test_throws ArgumentError property(material,
                                                Particles([prevfloat(window.lo), 296.15]))
            @test_throws ArgumentError property(material, Particles([296.15, NaN]))
        end
    end
    for material in (SiO2(), SilicaGermaniaGlass(0.036))
        @test nonlinear_refractive_index(material, 1550e-9, T_inside) ==
              nonlinear_refractive_index(material, 1550e-9, 296.15)
        @test_throws ArgumentError nonlinear_refractive_index(material, 1550e-9,
                                                              Particles([296.15, 325.1]))
    end
end

# =======================================================================
# Arc–straight–arc connectors under uncertainty
# =======================================================================

@testset "labframe! with uncertain upstream geometry: lane connectors (T-GUARDRAIL)" begin
    # T-GUARDRAIL: each lane realizes its own scalar connector to the one lab point
    # chosen from the mean fiber, LAB_OFFSET_DEFAULT beyond its pre-connector end. The
    # oracle authors every lane, and the mean fiber, from bare values. The draw only
    # supplies the sample count; its values are replaced by deterministic ones. Lane
    # and oracle build by the same arithmetic, so 1e-12 relative is a reproducibility
    # pin; the lab point is reached within the solve's closure budget of 1e-9·|Δ| at a
    # chord of about 10 m.
    group = ParticleGroup()
    newparticle!(group, "length", Uniform(0.5, 1.0))
    newparticle!(group, "angle", Uniform(0.5, 1.0))
    draw, len, ang = solve(group; nsamples = 4)
    len.particles .= [0.61, 0.83, 0.74, 0.97]
    ang.particles .= [0.93, 0.58, 0.71, 0.66]
    function author(L, θ; point = nothing, lab = true)
        path = PathModel()
        straight!(path; length = L)
        bend!(path; radius = 0.3, angle = θ, axis_angle = 0.35)
        lab && labframe!(path; point)
        return FiberModel(path; cross_section = SMF28(), T_ref_K = 280.0)
    end
    fiber = solve(author(len, ang); uncertainty = draw)
    mean_before = Fiber(author(sum(len.particles) / 4, sum(ang.particles) / 4; lab = false))
    lab_point = position(mean_before.path, mean_before.s_end) .+
                collect(Bifrost.LAB_OFFSET_DEFAULT)
    lengths = Float64[]
    for i in 1:4
        lane = scalarize(fiber, i)
        oracle = Fiber(author(len.particles[i], ang.particles[i]; point = Tuple(lab_point)))
        @test position(lane.path, lane.s_end) ≈ lab_point atol = 1e-8
        @test tangent(lane.path, lane.s_end) ≈ [1.0, 0.0, 0.0] atol = 1e-9
        @test lane.path.L0 ≈ oracle.path.L0 rtol = 1e-12
        @test breakpoints_interior(lane.path.seg[3].segment) ≈
              breakpoints_interior(oracle.path.seg[3].segment) rtol = 1e-12
        push!(lengths, lane.path.L0[3])
    end
    # The uncertainty reaches the connector: no two lanes share its length.
    @test length(unique(lengths)) == 4
    solution = solve(PropagationProblem(fiber, _mc_LAMBDA; quantities = (:J,)))
    @test solution.J[1, 1] isa Complex{<:Particles}
end

@testset "jumpto! with uncertain own :T_K holds τ·L0 in every lane (T-PHYSICS)" begin
    # T-PHYSICS: a lane change of radius R (start +x, arrive +x at (D, h) from the
    # connector's start) is 2Rθ + L long, with q = hypot(D, h − 2R), L = √(q² − 4R²)
    # and θ = atan(h − 2R, D) + asin(2R/q); its joint at the nominal angle φ0 adds
    # 4R(φ0 − sin φ0). That is L0. Lane i, carrying ΔT_i on the connector alone,
    # makes it τ_i·L0 long with τ_i = 1 + α·ΔT_i, α = cte(cladding, T_ref). Tolerance:
    # the solve's closure budget, 1e-9 m at this size.
    R, D, h = 0.11, 0.83, 0.37
    φ0 = π / 6   # the default joint_angle
    q = hypot(D, h - 2R)
    L0 = 2R * (atan(h - 2R, D) + asin(2R / q)) + sqrt(q^2 - 4R^2) + 4R * (φ0 - sin(φ0))
    model = _mc_model() do sb
        straight!(sb; length = 0.4)
        jumpto!(sb; point = (0.0, h, 0.4 + D), incoming_tangent = (0.0, 0.0, 1.0),
                min_bend_radius = R, meta = [MetaAdd(:T_K, Particles(_mc_TK))])
    end
    α = cte(_mc_XS.cladding_material, _mc_TREF)
    for i in eachindex(_mc_TK)
        lane = Fiber(scalarize(model, i))
        @test lane.path.L0[2] ≈ (1 + α * _mc_TK[i]) * L0 atol = 1e-9
        @test position(lane.path, lane.s_end) ≈ [0.0, h, 0.4 + D] atol = 1e-9
    end
end

@testset "ensemble propagation through lab connectors == each lane (T-GUARDRAIL)" begin
    # T-GUARDRAIL: the production fixed-control solve of a sampled PathModel fiber
    # equals, lane by lane, the same solve of that lane alone. Uncertain upstream length
    # and bend angle put every lane's lab connector, and its joints, somewhere else, so
    # this catches the stacked solve stepping across one lane's connector joints, or a
    # lane reading another lane's connector. Error measures and budgets are the gold
    # harness's (`_run_gold_cases`): element-wise Jones error and relative DGD error at
    # the controls `_mc_PARAMS`. Measured 5e-15 and 3e-15; the Jones error is 4e-5 when
    # the solve uses the nominal fiber's breakpoints alone. The draw only supplies the
    # sample count; its values are replaced by deterministic ones.
    group = ParticleGroup()
    newparticle!(group, "length", Uniform(0.5, 1.0))
    newparticle!(group, "angle", Uniform(0.5, 1.0))
    draw, len, ang = solve(group; nsamples = 4)
    len.particles .= [0.61, 0.83, 0.74, 0.97]
    ang.particles .= [0.93, 0.58, 0.71, 0.66]
    path = PathModel()
    straight!(path; length = len, twist = 0.8)
    bend!(path; radius = 0.3, angle = ang, axis_angle = 0.35)
    labframe!(path; min_bend_radius = 0.19)
    xs = StepIndexCrossSection(_mc_XS.core_material, _mc_XS.cladding_material,
                               _mc_XS.core_diameter_m, _mc_XS.cladding_diameter_m;
                               ellipticity_axis_ratio = 1.03, ellipticity_axis_angle = 0.4)
    fiber = solve(FiberModel(path; cross_section = xs, T_ref_K = 280.0); uncertainty = draw)
    ensemble = _fixed_budget_run(fiber, _mc_LAMBDA, true, _mc_PARAMS)
    jerr = 0.0
    derr = 0.0
    for i in 1:4
        lane = _fixed_budget_run(scalarize(fiber, i), _mc_LAMBDA, true, _mc_PARAMS)
        for k in eachindex(lane.J)
            jerr = max(jerr, abs(real(ensemble.J[k]).particles[i] - real(lane.J[k])) +
                             abs(imag(ensemble.J[k]).particles[i] - imag(lane.J[k])))
        end
        di = dgd(lane.J, lane.J_dw)
        derr = max(derr, abs(ensemble.dgd.particles[i] - di) / (abs(di) + 1e-30))
    end
    @test jerr < TEST_ARB_1em6
    @test derr < TEST_ARB_1em6
end

# =======================================================================
# Lab connectors under uncertain strain
# =======================================================================

# A draw of four lanes with an uncertain :T_K excursion and an uncertain second value.
# The draw only supplies the sample count; its values are replaced by deterministic
# ones, one ΔT exactly 0.0, which still carries its meta and so its joints.
function _mc_strain_draw(name, values)
    group = ParticleGroup()
    newparticle!(group, "dT", Uniform(-50.0, 40.0))
    newparticle!(group, name, Uniform(0.5, 1.0))
    draw, ΔT, x = solve(group; nsamples = 4)
    ΔT.particles .= [-41.7, 12.9, 0.0, 33.1]   # K, about T_ref = 262 K
    x.particles .= values
    return draw, ΔT, x
end

@testset "labframe! after uncertain strain keeps each lane's length (T-PHYSICS)" begin
    # T-PHYSICS: a straight ℓ_i along +x carrying :T_K = ΔT_i, then a lab connector
    # straight ahead to (P, 0, 0). Unstrained, lane i's connector is the straight
    # P − ℓ_i with its joint at φ0: L0_i = P − ℓ_i + 4R(φ0 − sin φ0). Strained, every
    # lane keeps its own L0_i and ends on the one lab point, its joint angle absorbing
    # the strain ℓ_i·α·ΔT_i. Tolerance: the solve's closure budget, 1e-9 m at this size.
    P, R, φ0 = 3.37, 0.25, 0.47
    draw, ΔT, ℓ = _mc_strain_draw("length", [0.61, 0.83, 0.74, 0.97])
    path = PathModel()
    straight!(path; length = ℓ, meta = [MetaAdd(:T_K, ΔT)])
    labframe!(path; point = (P, 0.0, 0.0), min_bend_radius = R, joint_angle = φ0)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 262.0);
                  uncertainty = draw)
    for i in 1:4
        lane = scalarize(fiber, i)
        L0 = P - ℓ.particles[i] + 4R * (φ0 - sin(φ0))
        @test lane.path.L0[2] ≈ L0 atol = 1e-9
        @test position(lane.path, lane.s_end) ≈ [P, 0.0, 0.0] atol = 1e-9
    end
    solution = solve(PropagationProblem(fiber, _mc_LAMBDA; quantities = (:J,)))
    @test solution.J[1, 1] isa Complex{<:Particles}
    # T-GUARDRAIL: the ensemble's fixed-control solve equals each lane's own, with the
    # error measures and budgets of `_run_gold_cases`: element-wise Jones error and
    # relative DGD error at the controls `_mc_PARAMS`. Measured 5.5e-15 and 3.0e-15.
    ensemble = _fixed_budget_run(fiber, _mc_LAMBDA, true, _mc_PARAMS)
    jerr = 0.0
    derr = 0.0
    for i in 1:4
        lane = _fixed_budget_run(scalarize(fiber, i), _mc_LAMBDA, true, _mc_PARAMS)
        for k in eachindex(lane.J)
            jerr = max(jerr, abs(real(ensemble.J[k]).particles[i] - real(lane.J[k])) +
                             abs(imag(ensemble.J[k]).particles[i] - imag(lane.J[k])))
        end
        di = dgd(lane.J, lane.J_dw)
        derr = max(derr, abs(ensemble.dgd.particles[i] - di) / (abs(di) + 1e-30))
    end
    @test jerr < TEST_ARB_1em6
    @test derr < TEST_ARB_1em6
end

@testset "default lab point after uncertain strain: lane connectors (T-GUARDRAIL)" begin
    # T-GUARDRAIL: with uncertain ΔT on the straight and an uncertain bend angle, every
    # lane ends on the one lab point chosen from the mean fiber, LAB_OFFSET_DEFAULT
    # beyond its pre-connector end, and its lab connector is as long as in the same lane
    # unstrained: the oracle authors the lane from bare values with :T_K = 0.0, which
    # keeps the joints, at that lab point. Lane and oracle hold one length by the same
    # arithmetic, so TEST_PIN_REPRODUCIBILITY relative is a reproducibility pin; the lab
    # point is reached within the solve's closure budget of 1e-9·|Δ| at a chord of about
    # 10 m. Catches a lab connector that re-solves to each lane's strained chord, which
    # moves its length by ℓ·α·ΔT_i, up to 2e-5 m here.
    draw, ΔT, θ = _mc_strain_draw("angle", [0.93, 0.58, 0.71, 0.66])
    function author(x, angle; point = nothing, lab = true)
        path = PathModel()
        straight!(path; length = 0.83, meta = [MetaAdd(:T_K, x)])
        bend!(path; radius = 0.3, angle, axis_angle = 0.35)
        lab && labframe!(path; point)
        return FiberModel(path; cross_section = SMF28(), T_ref_K = 262.0)
    end
    fiber = solve(author(ΔT, θ); uncertainty = draw)
    mean_before = Fiber(author(sum(ΔT.particles) / 4, sum(θ.particles) / 4; lab = false))
    lab_point = position(mean_before.path, mean_before.s_end) .+
                collect(Bifrost.LAB_OFFSET_DEFAULT)
    for i in 1:4
        lane = scalarize(fiber, i)
        oracle = Fiber(author(0.0, θ.particles[i]; point = Tuple(lab_point)))
        @test position(lane.path, lane.s_end) ≈ lab_point atol = 1e-8
        @test lane.path.L0[3] ≈ oracle.path.L0[3] rtol = TEST_PIN_REPRODUCIBILITY
        @test lane.path.seg[3].segment.joint_angle > 0
    end
    solution = solve(PropagationProblem(fiber, _mc_LAMBDA; quantities = (:J,)))
    @test solution.J[1, 1] isa Complex{<:Particles}
end

@testset "labframe! joint angle survives the default lab point (T-GUARDRAIL)" begin
    # T-GUARDRAIL: with no `point`, each lane's lab connector is rebuilt at the one point
    # chosen from the mean fiber; its authored `joint_angle` must survive that rebuild in
    # every lane. :T_K = 0.0 gives each lab connector its joint at its nominal angle, so
    # every lane realizes φ0, not the default π/6, within the closure budget 1e-9 m over
    # the joint's added length per radian, 4R(1 − cos φ0). Catches a rebuild that drops
    # the keyword. The draw only supplies the sample count; its values are replaced by
    # deterministic ones.
    R, φ0 = 0.25, 0.4
    group = ParticleGroup()
    newparticle!(group, "angle", Uniform(0.5, 1.0))
    draw, θ = solve(group; nsamples = 4)
    θ.particles .= [0.93, 0.58, 0.71, 0.66]
    path = PathModel()
    straight!(path; length = 0.77, meta = [MetaAdd(:T_K, 0.0)])
    bend!(path; radius = 0.33, angle = θ, axis_angle = 0.45)
    labframe!(path; joint_angle = φ0)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 262.0);
                  uncertainty = draw)
    for i in 1:4
        lane = scalarize(fiber, i)
        @test lane.path.seg[3].segment.joint_angle ≈ φ0 atol =
              1e-9 / (4R * (1 - cos(φ0)))
    end
end

# The lab point an omitted `labframe!` point documents: LAB_OFFSET_DEFAULT beyond the end
# of `before`, the nominal fiber built without its lab connector.
_mc_default_lab_point(before::Fiber) =
    Tuple(position(before.path, arc_length(before.path)) .+ Bifrost.LAB_OFFSET_DEFAULT)

# Every Float64 in a solution value: a scalar's Jones entries, or each entry's particles.
_mc_floats(J) = [v for z in J for part in (real(z), imag(z))
                 for v in (part isa Particles ? part.particles : (part,))]

@testset "an omitted lab point is the documented point, exactly: scalar (T-GUARDRAIL)" begin
    # T-GUARDRAIL: a fiber whose `labframe!` omits `point` realizes as the same fiber
    # given that point, LAB_OFFSET_DEFAULT beyond the end of the fiber built without the
    # connector: the same rows, J and J_dw, bit for bit, because the two must be one
    # arithmetic. Catches a point read from another build (the unstrained fiber, the
    # fiber with its connector), an offset applied otherwise, or a connector resolved by
    # other arithmetic than a given point gets. The fiber ends in a rotator after a
    # jumpto!; strain moves its end and gives both connectors joints.
    function author(strained; point = nothing, lab = true)
        meta = strained ? [MetaAdd(:T_K, 31.0), MetaAdd(:tension, 0.7)] : AbstractMeta[]
        path = PathModel()
        straight!(path; length = 0.53, twist = 1.3, meta)
        bend!(path; radius = 0.31, angle = 1.13, axis_angle = 0.7, meta)
        jumpto!(path; point = (1.9, 0.6, 0.4), incoming_tangent = (0.0, 1.0, 0.0))
        helix!(path; radius = 0.08, pitch = 0.05, turns = 0.71, axis_angle = -0.9, meta)
        rotator!(path, Canonical.rotator((0.5, 0.5, 0.5, 0.5)))
        lab && labframe!(path; point)
        return FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.03),
                          T_ref_K = 280.0,
                          spin = (offset = 1.7, amplitude = 0.4, wavenumber = 2.3,
                                  phase = 0.31))
    end
    for strained in (false, true)
        point = _mc_default_lab_point(Fiber(author(strained; lab = false)))
        omitted, given = author(strained), author(strained; point)
        @test _paths_identical(Fiber(omitted).path, Fiber(given).path)
        a = solve(PropagationProblem(omitted, _mc_LAMBDA; quantities = (:J, :J_dw)))
        b = solve(PropagationProblem(given, _mc_LAMBDA; quantities = (:J, :J_dw)))
        @test isequal(_mc_floats(a.J), _mc_floats(b.J))
        @test isequal(_mc_floats(a.J_dw), _mc_floats(b.J_dw))
    end
end

@testset "an omitted lab point is the documented point, exactly: lanes (T-GUARDRAIL)" begin
    # T-GUARDRAIL: as for a scalar fiber, every lane of an uncertain model realizes as if
    # given the one point from its nominal fiber, bit for bit. Catches a point read from
    # each lane's own end, or from a nominal other than the mean. Three models: an
    # uncertain cross section on fixed geometry; uncertain lengths, where lane 1 ends on
    # the lab point along +x, so its connector is empty and the others are arcs; and
    # uncertain lengths and :T_K. Every mean is exact, so the nominal fiber is authored
    # from bare values. The draw only supplies the sample count; its values are replaced.
    group = ParticleGroup()
    for name in ("H", "L", "h", "l", "T")
        newparticle!(group, name, Uniform(0.0, 1.0))
    end
    draw, H, L, h, l, T = solve(group; nsamples = 4)
    H.particles .= [5.0, 1.0, 3.5, 2.5]        # mean 3; lane 1 2 m aside of the mean
    L.particles .= [22.0, 2.0, 12.5, 11.5]     # mean 12; lane 1 10 m ahead of the mean
    h.particles .= [3.5, 2.5, 3.25, 2.75]      # mean 3
    l.particles .= [12.5, 11.5, 12.25, 11.75]  # mean 12
    T.particles .= [6.0, -2.0, 3.0, 1.0]       # mean 2, K
    # A lane change: the fiber turns aside, runs `aside`, turns back and runs `ahead`.
    function author(aside, ahead; T_K = nothing, ratio = 1.0, point = nothing, lab = true)
        meta = T_K === nothing ? AbstractMeta[] : [MetaAdd(:T_K, T_K)]
        path = PathModel()
        straight!(path; length = 0.4, meta)
        bend!(path; radius = 0.1, angle = π / 2)
        straight!(path; length = aside, meta)
        bend!(path; radius = 0.1, angle = π / 2, axis_angle = π)
        straight!(path; length = ahead)
        lab && labframe!(path; point)
        xs = SMF28(ellipticity_axis_ratio = ratio)
        return FiberModel(path; cross_section = xs, T_ref_K = 280.0)
    end
    # Each uncertain model, and its nominal fiber without the lab connector.
    cases = (
        ((; kw...) -> author(3.0, 12.0; ratio = 1 + H / 100, kw...),
         author(3.0, 12.0; lab = false)),
        ((; kw...) -> author(H, L; kw...), author(3.0, 12.0; lab = false)),
        ((; kw...) -> author(h, l; T_K = T, kw...),
         author(3.0, 12.0; T_K = 2.0, lab = false)),
    )
    for (k, (uncertain, nominal_before)) in enumerate(cases)
        point = _mc_default_lab_point(Fiber(nominal_before))
        omitted, given = uncertain(), uncertain(; point)
        fo = solve(omitted; uncertainty = draw)
        fg = solve(given; uncertainty = draw)
        for i in 1:4
            @test _paths_identical(scalarize(fo, i).path, scalarize(fg, i).path)
        end
        if k == 2
            connectors = [typeof(scalarize(fo, i).path.seg[end].segment) for i in 1:4]
            @test connectors[1] === Bifrost.PathGeometry._EmptyLabConnector
            @test all(c -> c <: Bifrost.PathGeometry._ArcConnector, connectors[2:4])
        end
        problem(model) = PropagationProblem(model, _mc_LAMBDA; quantities = (:J, :J_dw))
        a = solve(problem(omitted); uncertainty = draw)
        b = solve(problem(given); uncertainty = draw)
        @test isequal(_mc_floats(a.J), _mc_floats(b.J))
        @test isequal(_mc_floats(a.J_dw), _mc_floats(b.J_dw))
    end
end

@testset "an uncertain multiplicative :T_K or :tension errors (T-GUARDRAIL)" begin
    # T-GUARDRAIL: a factor on a zero-baseline excursion or tension has no effect, so an
    # uncertain factor is rejected too, in the first lane realized. Catches a rejection
    # that reads the factor's value: the first lane's factor is 1.
    for symbol in (:T_K, :tension)
        model = _mc_model() do sb
            straight!(sb; length = 0.1)
            straight!(sb; length = 0.2,
                      meta = [MetaMul(symbol, Particles([1.0, 0.9, 1.1, 1.0]))])
        end
        err = try
            _fixture_realizations(model); nothing
        catch e
            e
        end
        @test err isa ParticleSolveError
        @test err.particle_index == 1
        @test err.cause isa BuildSiteError
        @test err.cause.index == 2
        @test err.cause.stage === :strain
        @test occursin("MetaMul(:$symbol", err.cause.cause.msg)
    end
end

@testset "Bend sweep domain over every realization (T-GUARDRAIL)" begin
    # Each sample's angle must be positive, checked as its lane is realized; authoring
    # holds the draw.
    xs, T = SMF28(), 297.15
    for (angles, bad) in ((Particles([1.0, -0.1]), 2), (Particles([0.0, 1.0]), 1),
                          (Particles([1e-12, 1.0]), nothing))
        model = PathModel()
        straight!(model; length = 0.1)
        @test bend!(model; radius = 0.04, angle = angles) isa PathModel
        fm = FiberModel(model; cross_section = xs, T_ref_K = T)
        for i in 1:2
            if i === bad
                @test_throws SegmentDomainError scalarize(fm, i)
            else
                @test scalarize(fm, i) isa FiberModel
            end
        end
    end
end
