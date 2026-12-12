module SpinPhaseInferenceTests

using Test, Bifrost
using MonteCarloMeasurements: Particles
include(joinpath(@__DIR__, "physical_fixture.jl"))

@testset "realized spin-phase inference (T-GUARDRAIL)" begin
    # Adding a particle-valued authored spin must not widen the scalar path query.
    # This detects the boxed phase arithmetic that affected even constant-spin paths.
    PG = Bifrost.PathGeometry
    for rate in (nothing, 0.7,
                 (offset = 0.7, amplitude = 0.1, wavenumber = 1.0, phase = 0.0))
        builder = PathBuilder()
        rate === nothing || spin!(builder; rate)
        straight!(builder; length = 2.0)
        path = build(builder)
        for s in (0.0, 0.5, 2.0)
            @test (@inferred spin_phase(path, s)) ==
                  path.spin_phi0[1] + PG._phase_partial(path.spin_rate[1], s)
            # Unstrained, the material coordinate is `s` and the rate is the authored one.
            @test (@inferred spin_rate(path, s)) ==
                  (rate === nothing ? 0.0 : rate isa Real ? rate :
                   rate.offset + rate.amplitude * sin(rate.wavenumber * s + rate.phase))
        end
    end
    for sinusoid in (false, true), n in (1, 4)
        draw, value = physical_draw(n)
        fiber = solve(physical_model(value; sinusoid); uncertainty = draw)
        for sample in getfield(fiber, :_samples), c in eachindex(sample.path.seg)
            path = sample.path
            local_s = path.L0[c] / 2
            expected = path.spin_phi0[c] + PG._phase_partial(path.spin_rate[c],
                path.spin_material0[c] + path.spin_dmds[c] * local_s)
            @test (@inferred PG._path_spin_phase(path, c, local_s)) == expected
            # A sampled lane's rate is a concrete scalar: a Float64 or the sinusoid with
            # Float64 parameters.
            @test path.spin_rate[c] isa (sinusoid ? PG._ScalarSinusoid : Float64)
        end
    end
    # Authoring still accepts particle-valued constants before scalar realization.
    @test PG._phase_partial(Particles([0.2, 0.4]), 0.5).particles == [0.1, 0.2]
end

end
