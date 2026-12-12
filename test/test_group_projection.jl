using Test
using Bifrost
using Bifrost: TEST_ARB_1em6
using Distributions
using LinearAlgebra: I
using MonteCarloMeasurements: Particles

@testset "group-aligned physical projections (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "offset", Uniform(0.01, 0.02))
    draw, offset = solve(group; nsamples = 3)
    offset.particles .= [0.0137, 0.0191, 0.0108]
    path = PathModel()
    straight!(path; length = 1 + offset)
    spin = (offset = 2.0, amplitude = offset, wavenumber = 1.0, phase = 0.0)
    xs = SMF28(ellipticity_axis_ratio = 1 + offset / 10)
    model = FiberModel(path; cross_section = xs, T_ref_K = 250.0, spin)

    for i in 1:3
        selected = Bifrost.FiberPath._group_project_model(model, draw, i)
        fiber = Fiber(selected)
        @test arc_length(fiber.path) ≈ 1 + offset.particles[i]
        @test fiber.cross_section.ellipticity_axis_ratio ≈ 1 + offset.particles[i] / 10
        @test spin_rate(fiber.path, 0.5) ≈ 2 + offset.particles[i] * sin(0.5)
    end
    nominal = Bifrost.FiberPath._group_project_model(model, draw, 0)
    @test arc_length(Fiber(nominal).path) ≈ 1 + sum(offset.particles) / 3
    @test_throws ArgumentError Bifrost.FiberPath._group_project_model(model, nothing, 1)
    other, _ = solve(group; nsamples = 2)
    @test_throws ArgumentError Bifrost.FiberPath._group_project_model(model, other, 1)
    @test_throws ArgumentError Bifrost.FiberPath._group_project_model(model, draw, 4)
end

@testset "retained physical fibers (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "offset", Uniform(0.01, 0.02))
    draw, offset = solve(group; nsamples = 3)
    offset.particles .= [0.0163, 0.0114, 0.0189]
    path = PathModel()
    straight!(path; length = 1 + offset)
    spin = (offset = 2.0, amplitude = offset, wavenumber = 1.0, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1 + offset / 10),
                       T_ref_K = 250.0, spin)
    @test_throws ArgumentError solve(model)
    fiber = solve(model; uncertainty = draw)
    @test fiber.uncertainty.identity == draw.identity
    @test particle_count(fiber) == 3
    @test_throws ArgumentError fiber.path
    @test_throws ArgumentError fiber.cross_section
    for i in 1:3
        sample = scalarize(fiber, i)
        @test sample.uncertainty.identity == draw.identity
        @test sample.sample_index == i
        @test particle_count(sample) === nothing
        @test scalarize(sample, 1) === sample
        @test arc_length(sample.path) ≈ 1 + offset.particles[i]
        @test sample.cross_section.ellipticity_axis_ratio ≈ 1 + offset.particles[i] / 10
        @test spin_rate(sample.path, 0.5) ≈ 2 + offset.particles[i] * sin(0.5)
    end
    @test_throws ArgumentError scalarize(fiber, 4)

    one, v = solve(group; nsamples = 1)
    v.particles .= [0.0172]
    one_path = PathModel()
    straight!(one_path; length = 1 + v)
    singleton = solve(FiberModel(one_path; cross_section = SMF28(), T_ref_K = 250.0);
                      uncertainty = one)
    @test particle_count(singleton) == 1
    @test scalarize(singleton, 1).sample_index == 1

    plain_path = PathModel()
    straight!(plain_path; length = 1.0)
    plain = solve(FiberModel(plain_path; cross_section = SMF28(), T_ref_K = 250.0))
    @test plain.uncertainty === nothing
    @test particle_count(plain) === nothing
    @test scalarize(plain, 1) === plain
end

@testset "group-projected sinusoidal spin (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "rate", Uniform(3.0, 4.0))
    draw, rate = solve(group; nsamples = 3)
    rate.particles .= [3.71, 3.08, 3.94]
    path = PathModel()
    straight!(path; length = 1.0)
    spin = (offset = 2.0, amplitude = rate, wavenumber = 1.0, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0, spin)
    @test particle_count(model) == 3
    for i in 1:3
        projected = Bifrost.FiberPath._group_project_model(model, draw, i)
        @test projected.spin(0.0) == 2.0
        @test projected.spin(0.5) ≈ 2.0 + rate.particles[i] * sin(0.5)
    end
    @test_throws ArgumentError Bifrost.FiberPath._group_project_model(model, nothing, 0)
    other, _ = solve(group; nsamples = 2)
    @test_throws ArgumentError Bifrost.FiberPath._group_project_model(model, other, 1)

    realized = solve(model; uncertainty = draw)
    @test particle_count(realized) == 3
    for i in 1:3
        fiber = scalarize(realized, i)
        @test spin_rate(fiber.path, 0.2) ≈ 2.0 + rate.particles[i] * sin(0.2)
        @test spin_rate(fiber.path, 0.6) ≈ 2.0 + rate.particles[i] * sin(0.6)
    end
    # A sampled solve reads the model's sites once; the group's size is still checked
    # against them, in the first lane. Would catch a lane that skips the check.
    err = try
        solve(model; uncertainty = other); nothing
    catch e
        e
    end
    @test err isa ParticleSolveError && err.particle_index == 1
    @test err.cause isa ArgumentError
    @test err.cause.msg == "path.spin_rates[1].amplitude has 3 particles; " *
                           "the uncertainty group has 2 samples"
    @test_throws ArgumentError FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0,
                                          spin = m -> rate * (1 + sin(m)))
end

@testset "retained group through propagation (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "offset", Uniform(0.01, 0.02))
    draw, offset = solve(group; nsamples = 3)
    offset.particles .= [0.0186, 0.0121, 0.0149]
    path = PathModel()
    straight!(path; length = 1 + offset)
    labframe!(path)
    spin = (offset = 2.0, amplitude = offset, wavenumber = 1.0, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1 + offset / 10),
                       T_ref_K = 250.0, spin)
    fiber = solve(model; uncertainty = draw)
    # A 1e-7 rad refinement budget sits below the existing 1e-6 matrix comparison.
    budgets = OutputBudgets(J = 1e-7)
    result = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)); budgets)
    @test result.uncertainty.identity == draw.identity
    @test result.fiber === fiber # a solution shares a Fiber input, which cannot change
    @test result.fiber.uncertainty.identity == fiber.uncertainty.identity
    @test particle_count(result.fiber) == 3
    for i in 1:3
        value = offset.particles[i]
        scalar_path = PathModel()
        straight!(scalar_path; length = 1 + value)
        target = (11 + sum(offset.particles) / 3, 2.0, 0.0)
        labframe!(scalar_path; point = target)
        scalar_model = FiberModel(scalar_path;
            cross_section = SMF28(ellipticity_axis_ratio = 1 + value / 10),
            T_ref_K = 250.0,
            spin = (offset = 2.0, amplitude = value, wavenumber = 1.0, phase = 0.0))
        scalar_fiber = Fiber(scalar_model)
        expected = solve(PropagationProblem(scalar_fiber, 1550e-9; quantities = (:J,));
                         budgets).J
        selected = scalarize(result, i).J
        for row in 1:2, column in 1:2
            @test selected[row, column] ≈ expected[row, column] atol = TEST_ARB_1em6
        end
    end
    other, _ = solve(group; nsamples = 3)
    @test_throws ArgumentError solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,));
                                     uncertainty = other, budgets)
    selected = scalarize(fiber, 2)
    selected_result = solve(PropagationProblem(selected, 1550e-9; quantities = (:J,));
                            budgets)
    @test selected_result.uncertainty.identity == draw.identity
    @test selected_result.fiber.sample_index == 2
    @test particle_count(selected_result.fiber) === nothing
    @test solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,));
                uncertainty = draw, budgets).uncertainty.identity == draw.identity
    lanes = getfield(fiber, :_samples)
    lanes[1], lanes[2] = lanes[2], lanes[1]
    @test_throws ArgumentError solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,));
                                     budgets)
    lanes[1], lanes[2] = lanes[2], lanes[1]
end

@testset "group-projected uncertain rotator (T-GUARDRAIL)" begin
    # Sample i of an uncertain rotator is rotator sample i, beside a deterministic rotator
    # every realization keeps. The draw supplies the sample count; its values are replaced
    # by ± pairs, so the entrywise mean of the rotator is the zero matrix. The nominal keeps
    # the site and no matrix: catches a nominal that stands in a mean, the identity, or one
    # sample, and a projection that gives every lane one sample.
    group = ParticleGroup()
    newparticle!(group, ("q0", "q1", "q2", "q3"), MvNormal(zeros(4), I(4)))
    draw, q0, q1, q2, q3 = solve(group; nsamples = 4)
    q = (q0, q1, q2, q3)
    a, b = (0.3, 0.5, -0.7, 0.2), (0.8, -0.1, 0.4, 0.45)
    for k in eachindex(q)
        q[k].particles .= [a[k], -a[k], b[k], -b[k]]
    end
    fixed = Canonical.hwp(π / 8)
    path = PathModel()
    straight!(path; length = 1.0)
    rotator!(path, Canonical.rotator(q))
    rotator!(path, fixed)
    straight!(path; length = 1.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0)
    for i in 1:4
        lane = Fiber(Bifrost.FiberPath._group_project_model(model, draw, i))
        @test lane.path.seg[2].segment.jones ==
              Canonical.rotator(Tuple(qk.particles[i] for qk in q))
        @test lane.path.seg[3].segment.jones === fixed
    end
    for nominal in (Bifrost.FiberPath._group_project_model(model, draw, 0),
                    Bifrost.FiberPath._nominal_realization(model))
        fiber = Fiber(nominal)
        @test fiber.path.seg[2].segment isa RotatorSegment
        @test fiber.path.seg[3].segment.jones === fixed
        @test_throws ArgumentError Bifrost.FiberPath._fiber_rotators(fiber)
    end
end
