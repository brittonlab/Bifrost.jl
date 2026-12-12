using Test
using Bifrost
using Distributions
using MonteCarloMeasurements: Particles

@testset "nonlinear calculations on realized fibers (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "axis_ratio", Uniform(1.003, 1.012))
    draw, ratio = solve(group; nsamples = 2)
    ratio.particles .= [1.0047, 1.0109]
    path = PathModel()
    straight!(path; length = 1.0)
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = ratio), T_ref_K = 250.0)
    fiber = solve(model; uncertainty = draw)
    f = u.c / 1550e-9
    for kind in (:raman, :brillouin)
        dir, offset = kind == :raman ? (:forward, 13.2e12) : (:back, 11e9)
        @test_throws ArgumentError nl_gain(kind, model.cross_section, f, offset, dir)
        @test_throws ArgumentError nl_gain(kind, model.cross_section, f, Float64[], dir)
        @test_throws ArgumentError nl_intensity(kind, fiber, f, offset, dir, 1.0, 1e6)
        @test_throws ArgumentError nl_intensity(kind, fiber, f, Float64[], dir, 1.0, 1e6)
        for i in 1:2
            sample = scalarize(fiber, i)
            expected_xs = SMF28(ellipticity_axis_ratio = ratio.particles[i])
            expected = nl_gain(kind, expected_xs, f, offset, dir; T_K = 250.0)
            @test nl_gain(kind, sample.cross_section, f, offset, dir; T_K = 250.0) ≈ expected
            spectrum = nl_intensity(kind, sample, f, [offset], dir, 1.0, 1e6)
            @test spectrum.fiber.path === nothing
            @test spectrum.fiber.cross_section === sample.cross_section
            @test spectrum.fiber.T_ref_K == 250.0
            @test spectrum.fiber.uncertainty.identity == draw.identity
            @test spectrum.fiber.sample_index == i
            @test spectrum.psd[1] ≈ nl_intensity(kind, sample, f, offset, dir, 1.0, 1e6)
        end
    end
    @test_throws ArgumentError raman_threshold(fiber, f, 1.0)
    @test_throws ArgumentError brillouin_threshold(fiber, f, 1.0)
    @test isfinite(raman_threshold(scalarize(fiber, 1), f, 1.0))
    @test isfinite(brillouin_threshold(scalarize(fiber, 1), f, 1.0))
end

