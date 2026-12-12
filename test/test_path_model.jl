using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em8, TEST_GUARD_ROUNDING
isdefined(@__MODULE__, :_fixture_realizations) || include("fixed_lane_fixture.jl")
using Distributions: DiscreteUnivariateDistribution, Uniform
import Random: rand

# Deterministic sampling double for the authored catenary fixture, not an importer.
struct _PathCatenaryDraw <: DiscreteUnivariateDistribution
    values::Vector{Float64}
end
function rand(d::_PathCatenaryDraw, n::Int)
    n == length(d.values) || throw(ArgumentError("fixture sample count mismatch"))
    return copy(d.values)
end
using MonteCarloMeasurements: Particles, pmean

@testset "unresolved connector geometry errors (T-GUARDRAIL)" begin
    # Every geometry entry point must explain how to resolve an authored connector,
    # rather than failing dispatch or returning geometry before placement.
    geometry = Bifrost.PathGeometry
    queries = (
        arc_length,
        seg -> curvature(seg, 0.0),
        seg -> geometric_torsion(seg, 0.0),
        seg -> position_local(seg, 0.0),
        seg -> tangent_local(seg, 0.0),
        seg -> geometry._normal_local(seg, 0.0),
        seg -> geometry._binormal_local(seg, 0.0),
        end_position_local,
        geometry._end_frame_local,
        seg -> geometry._curvature_vector_local(seg, 0.0),
        seg -> geometry._parallel_transport_local(seg, [1.0, 0.0, 0.0], 0.0),
        scale_m,
        breakpoints_interior,
        breakpoints_resolution,
    )
    for (seg, name) in ((JumpTo((0.1, 0.0, 0.5)), "JumpTo"),
                        (geometry._LabFrameConnectorSpec(0.1), "_LabFrameConnectorSpec"))
        expected = ErrorException("$name: call build() to resolve connector geometry")
        for query in queries
            @test_throws expected query(seg)
        end
    end
end

@testset "PathModel lab-origin authoring (T-GUARDRAIL)" begin
    path = PathModel()
    @test straight!(path; length = 2.0) === path
    xs = SMF28()
    @test_throws UndefKeywordError FiberModel(path; cross_section = xs)
    @test_throws ArgumentError FiberModel(PathModel(); cross_section = xs, T_ref_K = 297.15)
    model = FiberModel(path; cross_section = xs, T_ref_K = 297.15)
    straight!(path; length = 1.0) # construction snapshots the authored path
    @test length(model.path.segments) == 1
    fiber = Fiber(model)
    @test position(fiber.path, 0.0) ≈
          [0.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test tangent(fiber.path, 0.0) ≈
          [1.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test position(fiber.path, 2.0) ≈
          [2.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test bishop_e1(fiber.path, 0.0) ≈
          [0.0, 1.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test bishop_e2(fiber.path, 0.0) ≈
          [0.0, 0.0, 1.0] atol = TEST_GUARD_ROUNDING
    @test_throws LabPortError solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)))
    @test isfinite(common_mode_phase(fiber; λ_m = 1550e-9))
    @test_throws MethodError solve(path)

    # The existing builder remains a separate +z compatibility route.
    old = PathBuilder()
    straight!(old; length = 1.0)
    @test tangent(build(old), 0.0) ≈
          [0.0, 0.0, 1.0] atol = TEST_GUARD_ROUNDING
end

@testset "labframe connector reaches its chosen point (T-GUARDRAIL)" begin
    defaults = PathModel()
    labframe!(defaults)
    @test defaults._builder.segments[end].min_bend_radius == 0.25
    explicit = PathModel()
    labframe!(explicit; min_bend_radius = 0.1)
    @test explicit._builder.segments[end].min_bend_radius == 0.1
    @test_throws ArgumentError labframe!(PathModel(); point = (1.0, 2.0))
    @test_throws ArgumentError labframe!(PathModel(); point = (Inf, 0.0, 0.0))
    # Without `point`, the lab point lies D = 10 m ahead of the fiber's pre-connector end
    # and h = 2 m aside, reached by a lane change of radius R = 0.25 m: opposite arcs
    # each turning θ = atan(h − 2R, D) + asin(2R/q) and a straight of √(q² − 4R²), with
    # q = hypot(D, h − 2R).
    D, h, R = 10.0, 2.0, 0.25
    q = hypot(D, h - 2R)
    lane_change_length = 2R * (atan(h - 2R, D) + asin(2R / q)) + sqrt(q^2 - 4R^2)
    for initial_length in (2.0, 10.0)
        path = PathModel()
        straight!(path; length = initial_length)
        @test labframe!(path) === path
        fiber = Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
        @test position(fiber.path, fiber.s_end) ≈
              [initial_length + D, h, 0] atol = TEST_GUARD_ROUNDING
        @test tangent(fiber.path, fiber.s_end) ≈ [1.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
        @test fiber.s_end ≈ initial_length + lane_change_length atol = TEST_GUARD_ROUNDING
        @test scale_m(fiber.path.seg[end].segment) == R
    end

    # Coincident endpoints with a different tangent have no connector.
    frame = [1.0 0.0 0.0; 0.0 0.0 1.0; 0.0 -1.0 0.0]
    port = Bifrost.PathGeometry._LabFrameConnectorSpec(0.1; point = (10, 0, 0))
    err = try
        Bifrost.PathGeometry._resolve_at_placement(port, [10.0, 0.0, 0.0], frame)
        nothing
    catch e
        e
    end
    @test err isa ConnectorInfeasibleError
    @test err.kind === :target_coincides_with_start

    path = PathModel()
    straight!(path; length = 1.0)
    bend!(path; radius = 1.0, angle = 0.3)
    labframe!(path; point = (10, 0, 0), min_bend_radius = 0.1)
    fiber = Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
    @test position(fiber.path, fiber.s_end) ≈ [10.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test tangent(fiber.path, fiber.s_end) ≈ [1.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    connector = fiber.path.seg[end].segment
    @test scale_m(connector) >= 0.1
    # The connector's curvature is piecewise constant, so a grid of samples finds its
    # largest value.
    @test maximum(curvature(connector, s)
                  for s in range(0.0, arc_length(connector); length = 1001)) <= 10.0

    uncertain = PathModel()
    straight!(uncertain; length = Particles([2.0, 4.0]))
    labframe!(uncertain)
    ensemble = FiberModel(uncertain; cross_section = SMF28(), T_ref_K = 297.15)
    for i in 1:2
        sample = Fiber(scalarize(ensemble, i))
        @test position(sample.path, sample.s_end) ≈
              [13.0, 2.0, 0.0] atol = TEST_GUARD_ROUNDING
    end
    nominal = Fiber(Bifrost.FiberPath._nominal_realization(ensemble))
    @test position(nominal.path, nominal.s_end) ≈
          [13.0, 2.0, 0.0] atol = TEST_GUARD_ROUNDING
end

@testset "Fiber(pb) does not resolve an omitted lab point (T-GUARDRAIL)" begin
    # The point is read from the model's mean fiber, so only `Fiber(model)` resolves it;
    # `Fiber` on the model's builder fails where the connector is placed, in the
    # unstrained fiber under strain. Catches the builder route resolving the point.
    for (meta, stage) in ((AbstractMeta[], :placement),
                          ([MetaAdd(:T_K, 20.0)], :placement_unstrained))
        path = PathModel()
        straight!(path; length = 0.5, meta)
        labframe!(path)
        model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
        err = try
            Fiber(model.path; cross_section = model.cross_section, T_ref_K = model.T_ref_K)
            nothing
        catch e
            e
        end
        @test err isa BuildSiteError
        @test err.index == 2
        @test err.stage === stage
        @test err.cause isa ArgumentError
        @test Fiber(model).s_end > 0.5
    end
end

@testset "connector reference length errors identify the sample (T-GUARDRAIL)" begin
    function lab_fiber(length_m)
        path = PathModel()
        straight!(path; length = length_m)
        labframe!(path; point = (10, 0, 0))
        Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
    end
    nominal = lab_fiber(10.0)
    sample = lab_fiber(9.0)
    err = try
        Bifrost.FiberPath._ensemble_lane_tables([sample], nominal)
        nothing
    catch e
        e
    end
    @test err isa ConnectorReferenceLengthError
    @test err.sample_index == 1
    @test err.connector_index == 2
    @test err.reference_length == 0.0
    @test err.sample_length ≈ 1.0 atol = TEST_GUARD_ROUNDING
    @test occursin("sample 1, connector 2", sprint(showerror, err))
end

@testset "an ensemble's lane paths are concretely typed (T-GUARDRAIL)" begin
    # Catches the lane paths inferred as an abstract `Vector`: every read of a lane's
    # column is then a dynamic call that boxes the column, six times per sampled solve.
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path)
    nominal = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
    @test Base.return_types(Bifrost.FiberPath._ensemble_lane_tables,
                            (Vector{Fiber}, typeof(nominal))) == [Tuple{Path,Vector{Path}}]
end

@testset "an ensemble takes resolution limits from its nominal alone (T-GUARDRAIL)" begin
    # A catenary with an uncertain `a` declares only resolution limits, so the shared
    # grid is the nominal's own breakpoints, whatever the lanes. Catches lane points
    # entering the grid, which makes the breakpoint count grow with the number of lanes.
    path = PathModel()
    catenary!(path; a = Particles([0.03, 0.12]), length = 1.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
    fibers = _fixture_realizations(model)
    points = Bifrost.FiberPath._ensemble_feature_breakpoints(fibers.samples, fibers.nominal)
    @test points == fiber_breakpoints(fibers.nominal)
    nominal = fibers.nominal.path
    @test issubset(nominal.u0[1] .+ breakpoints_resolution(nominal.seg[1].segment), points)
    for sample in fibers.samples
        lane = sample.path.seg[1].segment
        @test isempty(breakpoints_interior(lane))
        @test breakpoints_resolution(lane) != breakpoints_resolution(nominal.seg[1].segment)
    end
end

@testset "physical bend guard identifies segment and sample (T-GUARDRAIL)" begin
    path = PathModel()
    straight!(path; length = 1.0)
    bend!(path; radius = 0.004, angle = 1.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
    err = try
        Fiber(model)
        nothing
    catch e
        e
    end
    @test err isa FiberBendRadiusError
    @test err.segment_index == 2
    @test err.position_m ≈ 1.0 atol = TEST_GUARD_ROUNDING
    @test err.radius_m ≈ 0.004 atol = TEST_GUARD_ROUNDING
    @test err.limit_m == 0.005

    uncertain = PathModel()
    straight!(uncertain; length = 1.0)
    bend!(uncertain; radius = Particles([0.01, 0.004, 0.02]), angle = 1.0)
    model = FiberModel(uncertain; cross_section = SMF28(), T_ref_K = 297.15)
    err = try
        _fixture_realizations(model)
        nothing
    catch e
        e
    end
    @test err isa ParticleSolveError
    @test err.particle_index == 2
    @test err.cause isa FiberBendRadiusError
    @test err.cause.segment_index == 2
end

@testset "a strained connector reaches placement with its length (T-GUARDRAIL)" begin
    # Under strain, every connector the resumed build places needs the length its joint
    # holds; one left `nothing` would build without its joint, silently. Catches a caller
    # that resumes without filling the lab connector's length.
    require = Bifrost.FiberPath._require_connector_lengths
    path = PathModel()
    straight!(path; length = 0.5, meta = [MetaAdd(:T_K, 20.0)])
    jumpto!(path; point = (1.9, 0.6, 0.4))
    labframe!(path)
    segments = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15).path.segments
    err = try
        require(segments, [nothing, 1.2, nothing], 2:3)
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("segment 3", err.msg)
    @test require(segments, [nothing, 1.2, 1.3], 2:3) === nothing
    @test require(segments, [nothing, nothing, nothing], 1:1) === nothing
    @test require(segments, nothing, 1:3) === nothing
end

@testset "the nominal's omitted lab point fails as itself (T-GUARDRAIL)" begin
    # A sampled solve reads an omitted lab point from the nominal fiber before any lane
    # runs, so a bend below the floor there fails with the nominal's radius, the lanes'
    # mean, and no lane index. Catches the read moved into a lane, which reports that
    # lane's radius inside a `ParticleSolveError`.
    group = ParticleGroup()
    newparticle!(group, "radius", Uniform(0.0, 1.0))
    draw, radius = solve(group; nsamples = 3)
    radius.particles .= [0.0040, 0.0046, 0.0043]
    path = PathModel()
    straight!(path; length = 1.0)
    bend!(path; radius, angle = 1.0)
    labframe!(path)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
    err = try
        solve(model; uncertainty = draw)
        nothing
    catch e
        e
    end
    @test err isa FiberBendRadiusError
    @test err.segment_index == 2
    @test err.radius_m == pmean(radius)
end

@testset "every jumpto! is held to the fiber bend-radius floor (T-GUARDRAIL)" begin
    # A 20 mm U-turn authored at min_bend_radius = 1 mm bends to exactly 1 mm, below the
    # 5 mm floor. Catches a floor that a `min_bend_radius` authored below it switches
    # off.
    path = PathModel()
    straight!(path; length = 0.2)
    jumpto!(path; point = (0.2, 0.02, 0.0), incoming_tangent = (-1.0, 0.0, 0.0),
            min_bend_radius = 0.001)
    err = try
        Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
        nothing
    catch e
        e
    end
    @test err isa FiberBendRadiusError
    @test err.segment_index == 2
    @test err.limit_m == Bifrost._PHYSICAL_FIBER_BEND_RADIUS_M_MIN
    @test err.radius_m == 0.001
end

@testset "physical sample propagation agrees with scalar fibers (T-GUARDRAIL)" begin
    path = PathModel()
    group = ParticleGroup()
    newparticle!(group, "catenary_a", _PathCatenaryDraw([0.07, 0.12]))
    draw, a = solve(group; nsamples = 2)
    catenary!(path; a, length = 0.4)
    labframe!(path)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
    # Refinement request below the unchanged elementwise comparison threshold;
    # output differences do not bound shared upstream errors.
    budgets = OutputBudgets(J = 1e-8)
    result = solve(PropagationProblem(model, 1550e-9; quantities = (:J,));
                   uncertainty = draw, budgets)
    for sample in 1:2
        fiber = Fiber(scalarize(model, sample))
        scalar = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)); budgets).J
        ensemble = [complex(real(result.J[i, j]).particles[sample],
                            imag(result.J[i, j]).particles[sample])
                    for i in 1:2, j in 1:2]
        @test maximum(abs, ensemble - scalar) <= TEST_ARB_1em8
    end
end

@testset "fiber-owned sinusoidal spin (T-PHYSICS)" begin
    path = PathModel()
    straight!(path; length = 0.4, meta = [MetaAdd(:T_K, 20.0)])
    straight!(path; length = 0.6, meta = [MetaAdd(:T_K, 40.0)])
    spin = (offset = 2.0, amplitude = 0.5, wavenumber = π, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0, spin)
    fiber = Fiber(model)
    α = cte(model.cross_section.cladding_material, 250.0)
    physical_break = (1 + 20α) * 0.4 + (1 + 40α) * 0.1
    @test any(s -> isapprox(s, physical_break; atol = TEST_GUARD_ROUNDING),
              fiber_breakpoints(fiber))
    # Integral of 2 + 0.5 sin(πm) over one reference metre.
    @test total_spin(fiber.path; s_start = 0.0, s_end = fiber.s_end) ≈
          2 + 1 / π atol = TEST_GUARD_ROUNDING
    @test_throws MethodError spin!(path; rate = 2.0)
    @test_throws ArgumentError FiberModel(path; cross_section = SMF28(),
                                          T_ref_K = 250.0, spin = m -> sin(m))
    @test_throws ArgumentError FiberModel(path; cross_section = SMF28(),
                                          T_ref_K = 250.0,
                                          spin = (offset = 1.0, amplitude = 1.0))
    uncertain = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0,
        spin = (offset = Particles([2.0, 3.0]), amplitude = 0.5,
                wavenumber = 0.0, phase = 0.3))
    @test particle_count(uncertain) == 2
    for i in 1:2
        sampled = Fiber(scalarize(uncertain, i))
        @test total_spin(sampled.path; s_start = 0.0, s_end = sampled.s_end) ≈
              i + 1 + 0.5sin(0.3) atol = TEST_GUARD_ROUNDING
    end
    near_zero = Fiber(FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0,
        spin = (offset = 2.0, amplitude = 0.5, wavenumber = 1e-14, phase = 0.3)))
    @test total_spin(near_zero.path; s_start = 0.0, s_end = near_zero.s_end) ≈
          2 + 0.5sin(0.3) atol = TEST_GUARD_ROUNDING
end

@testset "spin oscillations from each sample enter the shared grid (T-GUARDRAIL)" begin
    path = PathModel()
    straight!(path; length = Particles([0.4, 0.6]))
    straight!(path; length = 0.6)
    spin = (offset = 2.0, amplitude = 0.5, wavenumber = 2π, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15, spin)
    fibers = _fixture_realizations(model)
    points = Bifrost.FiberPath._ensemble_feature_breakpoints(fibers.samples, fibers.nominal)
    # In sample 1 the half-period point is in segment 2; in sample 2 it is in
    # segment 1. Map each through that segment's own physical/reference lengths.
    @test any(s -> isapprox(s, 0.6; atol = TEST_GUARD_ROUNDING), points)
    @test any(s -> isapprox(s, 5/12; atol = TEST_GUARD_ROUNDING), points)
end
