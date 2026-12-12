using Test
using Bifrost
using Bifrost: TEST_SEED
using Distributions
using MonteCarloMeasurements: Particles
using Random
using TruncatedDistributions: BasicBoxTruncatedMvNormal
using UUIDs: UUID

# Deterministic sampleable distributions expose ordering and snapshot behavior.
struct _PGJointFixture <: ContinuousMultivariateDistribution end
Base.length(::_PGJointFixture) = 2
Random.rand(::_PGJointFixture, n::Int) = [collect(1.0:n)'; collect(101.0:100+n)']

struct _PGMutableFixture <: ContinuousUnivariateDistribution
    value::Vector{Float64}
end
Random.rand(d::_PGMutableFixture, n::Int) = fill(d.value[1], n)

const _pg_fail_sampler = Ref(false)
struct _PGFailFixture <: ContinuousUnivariateDistribution end
function Random.rand(::_PGFailFixture, n::Int)
    _pg_fail_sampler[] && error("fixture sampler failure")
    return fill(3.0, n)
end

@testset "ParticleGroup (T-GUARDRAIL)" begin
    @testset "registration, flat order, and joint sample alignment" begin
        group = ParticleGroup()
        newparticle!(group, ("temperature", "axis_ratio"), _PGJointFixture())
        newparticle!(group, "length", Dirac(7.0))
        solution, temperature, axis_ratio, length_m = solve(group; nsamples = 4)
        @test all(x -> x isa Particles, (temperature, axis_ratio, length_m))
        @test temperature.particles == [1.0, 2.0, 3.0, 4.0]
        @test axis_ratio.particles == [101.0, 102.0, 103.0, 104.0]
        @test length_m.particles == fill(7.0, 4)
        @test solution.nsamples == 4
        @test solution.sampling_method == :rand
        @test map(r -> r.names, solution.registrations) == (("temperature", "axis_ratio"), ("length",))
        later, single_temperature, single_axis, single_length = solve(group; nsamples = 1)
        @test solution.identity isa UUID
        @test deepcopy(solution).identity == solution.identity
        @test later.identity != solution.identity
        same_count, _, _, _ = solve(group; nsamples = 4)
        @test same_count.identity != solution.identity
        @test later.nsamples == 1
        @test length(single_temperature.particles) == length(single_axis.particles) == length(single_length.particles) == 1
    end

    @testset "supported distribution draws" begin
        # The sampling is the subject, so the draw stays live. The assertions hold for
        # any draw; the seed makes a failure reproducible within one environment.
        Random.seed!(TEST_SEED)
        group = ParticleGroup()
        newparticle!(group, "scalar", Normal(2, 0.1))
        newparticle!(group, ("x", "y"), MvNormal([0.0, 0.0], [1.0 0.5; 0.5 1.0]))
        _, scalar, x, y = solve(group; nsamples = 20)
        @test all(p -> p isa Particles && length(p.particles) == 20, (scalar, x, y))
        truncated = BasicBoxTruncatedMvNormal([0.0, 0.0], [1.0 0.5; 0.5 1.0],
                                              [-1.0, -2.0], [1.0, 2.0])
        boxed = ParticleGroup()
        newparticle!(boxed, ("x", "y"), truncated)
        solution, x, y = solve(boxed; nsamples = 20)
        @test all(v -> -1.0 <= v <= 1.0, x.particles)
        @test all(v -> -2.0 <= v <= 2.0, y.particles)
        @test solution.registrations[1].distribution isa typeof(truncated)
    end

    @testset "registration errors" begin
        group = ParticleGroup()
        newparticle!(group, "used", Normal())
        @test_throws ArgumentError newparticle!(group, "used", Normal())
        @test_throws ArgumentError newparticle!(group, ("x", "x"), _PGJointFixture())
        @test_throws ArgumentError newparticle!(group, ("x",), _PGJointFixture())
        @test_throws ArgumentError newparticle!(group, "x", _PGJointFixture())
        @test_throws ArgumentError newparticle!(group, "matrix", Wishart(5.0, [1.0 0.0; 0.0 1.0]))
        @test_throws ArgumentError newparticle!(group, "censored", censored(Normal(); lower = 0.0))
        @test_throws ArgumentError newparticle!(group, "swarm", Particles([1.0, 2.0]))
        @test_throws ArgumentError solve(group; nsamples = 0)
    end

    @testset "successful draw freezes snapshots" begin
        value = [2.0]
        distribution = _PGMutableFixture(value)
        group = ParticleGroup()
        newparticle!(group, "parameter", distribution)
        first, sampled = solve(group; nsamples = 3)
        value[1] = 99.0
        @test sampled.particles == fill(2.0, 3)
        @test first.registrations[1].distribution.value == [2.0]
        first.registrations[1].distribution.value[1] = -1.0
        second, sampled_again = solve(group; nsamples = 2)
        @test sampled_again.particles == fill(2.0, 2)
        @test second.registrations[1].distribution.value == [2.0]
        @test_throws ArgumentError newparticle!(group, "new", Normal())
    end

    @testset "failed draws do not change freeze state" begin
        group = ParticleGroup()
        newparticle!(group, "failure", _PGFailFixture())
        _pg_fail_sampler[] = true
        try
            @test_throws ErrorException solve(group; nsamples = 2)
            newparticle!(group, "still_editable", Dirac(8.0))
            _pg_fail_sampler[] = false
            solve(group; nsamples = 2)
            _pg_fail_sampler[] = true
            @test_throws ErrorException solve(group; nsamples = 2)
            @test_throws ArgumentError newparticle!(group, "still_frozen", Normal())
        finally
            _pg_fail_sampler[] = false
        end
    end
end
