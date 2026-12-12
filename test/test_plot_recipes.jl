using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run, SolverParams
isdefined(@__MODULE__, :_fixture_lane_run) || include("fixed_lane_fixture.jl")
using MonteCarloMeasurements: Particles, pmean, pquantile, pminimum, pmaximum
isdefined(@__MODULE__, :_pr_fiber) || include("plot_recipe_fixture.jl")

# Numerical recipe inputs and CrossSectionReport. Fixed-control fixtures stay in
# transported coordinates. Structural guardrails — no tuned numerical thresholds. The
# recipes themselves are tested in ext/test_plots_recipes_ext.jl.

# T-GUARDRAIL: caller-owned cases keep numerical shapes and observables.
@testset "wavelength sweep shape" begin
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS
    @test particle_count(f) === nothing
    n = length(_pr_LAMBDAS)
    phases = [common_mode_phase(f; λ_m = λ) for λ in _pr_LAMBDAS]
    for field in ([r.J for r in runs], [r.J_dw for r in runs], [r.dgd for r in runs],
                  phases, states, [r.stats for r in runs])
        @test length(field) == n
    end
    @test all(r -> r.dgd >= 0, runs)
    # Numerical polarization observables derive from caller-owned states.
    @test all(sv -> 0 <= Bifrost.PolarizationMath.dop(sv) <= 1 + 1e-12,
              states)
    @test all(r -> r.J isa AbstractMatrix, runs)
    @test all(r -> size(r.J) == (2, 2), runs)
end

# T-GUARDRAIL: an ensemble model run reproduces per-particle direct propagation
# to solver tolerance. The ensemble execution integrates all lanes in one solve
# with a shared worst-lane step sequence (docs/src/solve-workflow.md), so
# agreement with a lane's standalone adaptive solve is at the gold thresholds
# (1e-7 Jones, 1e-5 relative DGD), not bitwise; Φ is the identical per-lane
# integral in both, hence exact.
@testset "ensemble run matches direct per-particle propagation" begin
    model = _pr_model_mcm()
    physical = _fixture_realizations(model)
    res = _fixture_lane_run(physical, _pr_LAMBDA, true, SolverParams();
                            physical_path = physical.physical_path)
    phases = [common_mode_phase(f; λ_m = _pr_LAMBDA) for f in physical.samples]
    @test length(physical.samples) == length(_pr_RADII)
    # The numerical generators use the deterministic ensemble-mean reference.
    @test physical.nominal.path !== nothing
    f_mean = _pr_fiber(; bend_radius = sum(_pr_RADII) / length(_pr_RADII))
    @test arc_length(physical.nominal.path) ≈
          arc_length(f_mean.path) rtol = TEST_GUARD_ROUNDING
    @test isempty(Bifrost._mcm_particle_sites(physical.nominal.cross_section, "xs"))
    for i in eachindex(_pr_RADII)
        fi = _pr_fiber(; bend_radius = _pr_RADII[i])
        scalar_run = _fixed_budget_run(fi, _pr_LAMBDA, true, SolverParams())
        Ji, Gi = scalar_run.J, scalar_run.J_dw
        for k in eachindex(Ji)
            @test real(res.J[k]).particles[i] ≈ real(Ji[k]) atol = TEST_GUARD_ROUNDING
            @test imag(res.J[k]).particles[i] ≈ imag(Ji[k]) atol = TEST_GUARD_ROUNDING
        end
        @test res.dgd.particles[i] ≈
              dgd(Ji, Gi) rtol = TEST_GUARD_ROUNDING
        @test phases[i] ≈ common_mode_phase(fi; λ_m = _pr_LAMBDA) rtol = TEST_GUARD_ROUNDING
    end
end

# T-GUARDRAIL: caller-owned input polarization feeds numerical output states.
@testset "input_state drives output_state" begin
    f = _pr_fiber()
    run = _fixed_budget_run(f, _pr_LAMBDA, true, SolverParams())
    @test _pr_state(run.J, Canonical.H()) != _pr_state(run.J, Canonical.V())
end

# T-GUARDRAIL: empty sweeps are rejected loudly.
@testset "empty sweep guards" begin
    f = _pr_fiber()
    @test_throws ArgumentError PropagationProblem(f, Float64[]; quantities = (:J,))
    @test_throws ArgumentError PropagationProblem(_pr_model_mcm(), Float64[];
                                                 quantities = (:J,))
end

# MCM guardrail: ensemble models lift through the stored observables (no scalar
# collapse), for a single case and across a wavelength sweep.
@testset "MCM lifts through results" begin
    physical = _fixture_realizations(_pr_model_mcm())
    res = _fixture_lane_run(physical, _pr_LAMBDA, true, SolverParams();
                            physical_path = physical.physical_path)
    @test Bifrost._mcm_is_particles(res.dgd)
    @test Bifrost._mcm_is_particles(_pr_state(res.J)[2])

    # Wavelength sweep of a model with uncertain :T_K segment meta.
    sb = PathBuilder()
    straight!(sb; length = 0.2, twist = 2.0,
              meta = [MetaAdd(:T_K, Particles([-10.0, -3.0, 3.0, 10.0]))])
    m_mcm = FiberModel(sb; cross_section = _pr_XS)
    physical = _fixture_realizations(m_mcm)
    runs = [_fixture_lane_run(physical, λ, true, SolverParams();
                                      physical_path = physical.physical_path)
            for λ in [1500e-9, 1600e-9]]
    @test Bifrost._mcm_is_particles(runs[1].dgd)
    @test length(runs) == 2
end

# T-GUARDRAIL: cross-section report values are structurally sound.
@testset "cross_section_report" begin
    r = cross_section_report(_pr_XS)
    @test r isa CrossSectionReport
    @test r.λ_m == 1550e-9
    @test r.is_single_mode
    @test r.normalized_frequency > 0
    @test r.cutoff_wavelength_min_m == r.cutoff_wavelength_max_m
    @test r.beat_length_core_noncircularity_m > 0
    @test r.mode_area_eff_m2 > 0

    # Uncertain temperature: numeric properties lift; the cutoff brackets the
    # ensemble extremes instead of collapsing to the mean.
    T_p = Particles([293.0, 295.0, 299.0, 301.0])
    r_p = cross_section_report(_pr_XS; T_K = T_p)
    for field in (:n_phase_eff, :n_group_eff, :n_phase_total, :n_group_total)
        @test Bifrost._mcm_is_particles(getfield(r_p, field))
    end
    @test r_p.cutoff_wavelength_min_m < r_p.cutoff_wavelength_max_m
end
