using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em10, TEST_ARB_1em8, TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run
# Compare the trace with a fixed numerical run, both in transported coordinates.

# Guardrail and physics coverage for `Bifrost.PathIntegral._fiber_state_trace`,
# the Jones-along-s helper backing the Poincaré-sphere trajectory in
# `inspect(fiber; ...)`.

const PI_ = Bifrost.PathIntegral

const _PT_T = 297.15
const _PT_λ = 1550e-9
const _PT_XS_CIRC = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6)
const _PT_XS_ELL = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
    ellipticity_axis_ratio = 1.01, ellipticity_axis_angle = π / 7)

@testset "fiber state trace — guardrails" begin
    # T-GUARDRAIL: the propagator is lossless (J ∈ SU(2)), so every sampled
    # Stokes vector lies exactly on the unit Poincaré sphere (S0 = 1,
    # |(S1,S2,S3)| = 1), and the trace's last sample must equal
    # the fixed numerical run's output state.
    sb = PathBuilder()
    spin!(sb; rate = 2π)
    straight!(sb; length = 0.3, twist = 1.5)
    bend!(sb; radius = 0.04, angle = π / 2, twist = 0.8)
    f = Fiber(sb; cross_section = _PT_XS_ELL, T_ref_K = _PT_T)

    s_samples = collect(range(f.s_start, f.s_end; length = 17))
    Sv = PI_._fiber_state_trace(f, _PT_λ, s_samples; input_state = Canonical.H())
    @test length(Sv) == length(s_samples)
    for S in Sv
        S0, S1, S2, S3 = S
        @test S0 ≈ 1.0 atol=TEST_ARB_1em10
        @test sqrt(S1^2 + S2^2 + S3^2) ≈ 1.0 atol=TEST_ARB_1em8
    end

    J = _fixed_budget_run(f, _PT_λ, false, SolverParams()).J
    ψ_out = JonesMatrix(J) * Canonical.H()
    S_end_expected = stokes(ψ_out)
    @test Sv[end] ≈ S_end_expected atol=TEST_ARB_1em8
end

@testset "fiber state trace — straight/untwisted/unspun fiber has no birefringence" begin
    # T-PHYSICS: a straight, untwisted, circular-core fiber has generator_K ≡ 0
    # (see test_fiber_path_generators.jl's "degenerate generators" test), so
    # J(s) = I for every s and S(s) is constant, equal to the input state.
    sb = PathBuilder()
    straight!(sb; length = 1.0)
    f = Fiber(sb; cross_section = _PT_XS_CIRC, T_ref_K = _PT_T)

    s_samples = collect(range(f.s_start, f.s_end; length = 9))
    Sv = PI_._fiber_state_trace(f, _PT_λ, s_samples; input_state = Canonical.H())
    S_in = stokes(Canonical.H())
    for S in Sv
        @test S ≈ S_in atol=TEST_GUARD_ROUNDING
    end
    Sv_default = PI_._fiber_state_trace(f, _PT_λ, s_samples)
    @test all(S -> S ≈ stokes(Canonical.V()), Sv_default)

    path = PathModel()
    straight!(path; length = 1.0)
    missing_port = solve(FiberModel(path; cross_section = _PT_XS_CIRC, T_ref_K = _PT_T))
    @test_throws ArgumentError PI_._fiber_state_trace(missing_port, _PT_λ, [0.0, 1.0])
end
