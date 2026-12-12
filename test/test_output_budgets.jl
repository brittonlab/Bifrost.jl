using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em10, TEST_ARB_1em6, TEST_ARB_1em8, TEST_GUARD_FINITE_DIFFERENCE,
               TEST_GUARD_ROUNDING, TEST_PIN_REPRODUCIBILITY_JONES
using Distributions
using QuadGK
using MonteCarloMeasurements: Particles

@testset "a solution's J is a JonesMatrix and J_dw a plain matrix (T-GUARDRAIL)" begin
    # J is a Jones operator in the lab basis, so it acts on states directly; J_dw is its
    # derivative with respect to angular frequency, in seconds, and is not an operator.
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (11.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.01),
                       T_ref_K = 250.0)
    solution = solve(PropagationProblem(model, 1550e-9; quantities = (:J, :J_dw)))
    @test solution.J isa JonesMatrix{Float64}
    @test !(solution.J_dw isa JonesMatrix)
    @test solution.J * Canonical.H() isa JonesVector
end

@testset "result types do not follow the solver's internal state (T-GUARDRAIL)" begin
    # The solver carries J and G as static 2×2s between intervals. Catches that internal
    # type reaching a caller: a solution's fields, or a run's `J` and `J_dw`, which plot
    # recipes and tests read as a `Matrix`. With and without a frame angle, which decides
    # whether `_rotate_in` hands J back as it came, and across a rotator.
    function model(L, spin)
        path = PathModel()
        straight!(path; length = L)
        rotator!(path, Canonical.rotator((cos(0.3), sin(0.3), 0.0, 0.0)))
        straight!(path; length = 0.5)
        labframe!(path)
        return FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.02),
                          T_ref_K = 297.15, spin)
    end
    group = ParticleGroup()
    newparticle!(group, "length_m", Uniform(0.4, 0.6))
    draw, L = solve(group; nsamples = 3)
    L.particles .= [0.43, 0.57, 0.51]
    P = Particles{Float64,3}
    λ = 1550e-9
    for spin in (0.0, 3.0), q in ((:J,), (:J, :J_dw, :dgd))
        sensitivity = :J_dw in q
        scalar = model(0.5, spin)
        sampled = model(L, spin)
        for (solution, T) in
            ((solve(PropagationProblem(solve(scalar), λ; quantities = q)), Float64),
             (solve(PropagationProblem(scalar, λ; quantities = q)), Float64),
             (solve(PropagationProblem(solve(sampled; uncertainty = draw), λ;
                                       quantities = q)), P),
             (solve(PropagationProblem(sampled, λ; quantities = q); uncertainty = draw), P))
            @test typeof(solution.J) === JonesMatrix{T}
            @test typeof(solution.J_dw) ===
                  (sensitivity ? Matrix{Complex{T}} : NotComputedError)
            @test typeof(solution.dgd) === (sensitivity ? T : NotComputedError)
        end
        run = Bifrost.PathIntegral._fixed_budget_run(solve(scalar), λ, sensitivity,
                                                     Bifrost.PathIntegral.SolverParams())
        @test typeof(run.J) === Matrix{ComplexF64}
        @test typeof(run.J_dw) === (sensitivity ? Matrix{ComplexF64} : Nothing)
    end
end

@testset "scalar observables without a lab frame (T-PHYSICS)" begin
    λ, T = 1550e-9, 250.0
    xs = SMF28(ellipticity_axis_ratio = 1.01, ellipticity_axis_angle = 0.0)
    path = PathModel()
    straight!(path; length = 1.0)
    fiber = solve(FiberModel(path; cross_section = xs, T_ref_K = T))
    phase_only = solve(PropagationProblem(fiber, λ; quantities = (:phase,)))
    @test phase_only.J isa NotComputedError
    @test phase_only.dgd isa NotComputedError
    @test phase_only.start === nothing
    @test isempty(phase_only.stats)
    @test phase_only.phase ≈ common_mode_phase(fiber; λ_m = λ) rtol = TEST_GUARD_ROUNDING

    delay = solve(PropagationProblem(fiber, λ; quantities = (:dgd, :phase)))
    @test delay.J isa NotComputedError
    @test delay.J_dw isa NotComputedError
    @test delay.phase ≈ phase_only.phase rtol = TEST_GUARD_ROUNDING
    @test delay.error_estimates.dgd[1] <= delay.budgets.J_dw
    Δβ(λ′) = birefringence_core_noncircularity(xs, λ′, T) +
             birefringence_thermal_stress_asymmetric(xs, λ′, T)
    analytic_J(λ′) = [cis(Δβ(λ′) / 2) 0.0; 0.0 cis(-Δβ(λ′) / 2)]
    ω = 2π * u.c / λ
    h = ω * 1e-6
    analytic_G = (analytic_J(2π * u.c / (ω + h)) -
                  analytic_J(2π * u.c / (ω - h))) / (2h)
    expected = dgd(analytic_J(λ), analytic_G)
    @test delay.dgd ≈ expected rtol = TEST_GUARD_FINITE_DIFFERENCE
end

@testset "uncertain scalar observables without a lab frame (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "length_m", Uniform(0.9, 1.1))
    draw, length_m = solve(group; nsamples = 2)
    length_m.particles .= [0.937, 1.083]
    path = PathModel()
    straight!(path; length = length_m)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0);
                  uncertainty = draw)
    result = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd, :phase)))
    @test result.uncertainty.identity == draw.identity
    @test result.dgd isa Particles
    @test result.phase isa Particles
    for i in 1:2
        τ = length_m.particles[i] * propagation_constant_dω(SMF28(), 1550e-9, 250.0)
        @test result.dgd.particles[i] <= TEST_GUARD_ROUNDING * τ
        @test result.phase.particles[i] ≈
              common_mode_phase(scalarize(fiber, i); λ_m = 1550e-9) rtol =
                    TEST_GUARD_ROUNDING
    end
end

@testset "temperature samples with nearby connector features (T-PHYSICS)" begin
    group = ParticleGroup()
    newparticle!(group, "temperature_shift", Uniform(-1.0, 1.0))
    draw, temperature_shift = solve(group; nsamples = 3)
    temperature_shift.particles .= [0.25869024628521786, -0.09932211880761277,
                                     -0.04518571313436448]
    path = PathModel()
    straight!(path; length = 0.1, meta = [MetaAdd(:T_K, temperature_shift)])
    bend!(path; radius = 0.05, angle = π / 4)
    helix!(path; radius = 0.05, pitch = 0.01, turns = 2.5)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.02),
                             T_ref_K = 297.15, spin = 2.0); uncertainty = draw)
    solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J, :J_dw)))
    for i in 1:3
        reference = solve(PropagationProblem(scalarize(fiber, i), 1550e-9;
                                             quantities = (:J, :J_dw)))
        sample_J = map(x -> complex(real(x).particles[i], imag(x).particles[i]), solution.J)
        sample_G = map(x -> complex(real(x).particles[i], imag(x).particles[i]), solution.J_dw)
        @test sample_J ≈ reference.J atol = TEST_ARB_1em8
        @test sample_G ≈ reference.J_dw rtol = TEST_ARB_1em10
    end
end

@testset "budgeted propagation of a uniform fiber (T-PHYSICS)" begin
    λ, T = 1550e-9, 250.0
    xs = SMF28(ellipticity_axis_ratio = 1.01, ellipticity_axis_angle = 0.0)
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (11.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = xs, T_ref_K = T)
    problem = PropagationProblem(model, λ; quantities = (:J, :J_dw))
    solution = solve(problem)
    @test solution isa PropagationSolution
    @test solution.available == (:J, :J_dw)
    @test length(solution.stats) >= 2
    @test solution.params == solution.stats[end].params
    @test solution.params.rtol < solution.stats[1].params.rtol
    @test solution.stats[end].error_estimates == solution.error_estimates
    @test solution.error_estimates.J[1] <= solution.budgets.J
    @test solution.error_estimates.J_dw[1] <= solution.budgets.J_dw
    @test solution.error_estimates.dgd[1] <= solution.budgets.J_dw
    @test solution.start.position ≈ [0.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING
    @test getproperty(solution, :end).position ≈ [11.0, 0.0, 0.0] atol = TEST_GUARD_ROUNDING

    Δβ(λ′) = birefringence_core_noncircularity(xs, λ′, T) +
             birefringence_thermal_stress_asymmetric(xs, λ′, T)
    function analytic_J(λ′)
        phase = Δβ(λ′) * 11 / 2
        return [cis(phase) 0.0; 0.0 cis(-phase)]
    end
    expected = analytic_J(λ)
    @test solution.J ≈ expected atol = TEST_GUARD_ROUNDING
    ω = 2π * u.c / λ
    h = ω * 1e-6
    numerical_G = (analytic_J(2π * u.c / (ω + h)) -
                   analytic_J(2π * u.c / (ω - h))) / (2h)
    @test solution.J_dw ≈ numerical_G rtol = TEST_GUARD_FINITE_DIFFERENCE
    @test dgd(solution.J, solution.J_dw) ≈
          dgd(expected, numerical_G) rtol =
          TEST_GUARD_FINITE_DIFFERENCE

    only_J = solve(PropagationProblem(model, λ; quantities = (:J,)))
    @test only_J.J_dw isa NotComputedError
    @test only_J.J_dw.field == :J_dw
    @test only_J.J_dw.available == (:J,)

    circular = FiberModel(path; cross_section = SMF28(), T_ref_K = T)
    zero_derivative = solve(PropagationProblem(circular, λ; quantities = (:J, :J_dw)))
    @test !(zero_derivative.J_dw isa NotComputedError)
    @test iszero(zero_derivative.J_dw)
end

@testset "the last allowed run is returned when it meets the budgets (T-GUARDRAIL)" begin
    # Catches a run limit that discards a last run agreeing with its predecessor: with a
    # cap of 2, a fiber that converges in two runs would then never solve.
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (11.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.01),
                       T_ref_K = 250.0)
    problem = PropagationProblem(model, 1550e-9; quantities = (:J, :J_dw))
    uncapped = solve(problem)
    # Guard: the default limits accept run 2, which the cap below makes the last.
    @test length(uncapped.stats) == 2
    capped = solve(problem; limits = SolveLimits(max_runs = 2))
    @test length(capped.stats) == 2
    @test capped.J == uncapped.J
    @test capped.J_dw == uncapped.J_dw
    @test capped.error_estimates == uncapped.error_estimates
end

@testset "the run limit fails on a last run outside the budgets (T-GUARDRAIL)" begin
    # Catches a solve that returns a run still outside its budget once the runs are used
    # up. The fixture is deliberately awkward: a 2 mm spin on a 10-turn coil, where run 2
    # still differs from run 1 by several times the 1e-8 rad budget and only run 3
    # agrees.
    path = PathModel()
    helix!(path; radius = 0.05, pitch = 0.001, turns = 10)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.001),
                             T_ref_K = 297.15, spin = 2π / 0.002))
    problem = PropagationProblem(fiber, 1550e-9; quantities = (:J,))
    budgets = OutputBudgets(J = 1e-8)
    # Guard: the budgets are reachable, but not in two runs.
    @test length(solve(problem; budgets).stats) > 2
    err = try
        solve(problem; budgets, limits = SolveLimits(max_runs = 2))
        nothing
    catch e
        e
    end
    @test err isa BudgetNotMetError
    @test err.stage == :run_limit
    @test err.quantity == :J
    @test err.runs == 2
    @test err.max_runs == 2
    @test err.estimate > err.budget
end

@testset "narrow planar bend against independent reference (T-PHYSICS)" begin
    λ, T, a, L = 1550e-9, 250.0, 0.006, 0.02
    path = PathModel()
    catenary!(path; a, length = L)
    labframe!(path; min_bend_radius = 0.01)
    xs = SMF28()
    fiber = solve(FiberModel(path; cross_section = xs, T_ref_K = T))
    solution = solve(PropagationProblem(fiber, λ; quantities = (:J,)))

    # The planar catenary has κ(s)=a/(a²+(s−L/2)²). Integrate κ²
    # analytically, then independently integrate the much longer connector.
    h = L / 2
    catenary_integral = h / (a^2 + h^2) + atan(h / a) / a
    connector = fiber.path.seg[end].segment
    connector_integral = quadgk(s -> curvature(connector, s)^2,
        0.0, breakpoints_interior(connector)..., arc_length(connector); rtol = 1e-10)[1]
    coefficient = birefringence_bending(xs, λ, T; bend_curvature_per_m = 1.0)
    phase = coefficient * (catenary_integral + connector_integral) / 2
    expected = [cis(phase) 0.0; 0.0 cis(-phase)]
    @test norm(solution.J - expected) < TEST_ARB_1em6
    @test solution.error_estimates.J[1] <= solution.budgets.J
end

@testset "helical propagation against a fixed-grid reference (T-PHYSICS)" begin
    λ = 1550e-9
    path = PathModel()
    helix!(path; radius = 0.1, pitch = 0.3, turns = 1.0)
    labframe!(path; min_bend_radius = 0.1)
    fiber = solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.001),
                             T_ref_K = 250.0))
    solution = solve(PropagationProblem(fiber, λ; quantities = (:J,)))

    # Independently advance the transported-frame ODE with midpoint matrix
    # exponentials on a fine fixed grid, split at the physical segment joint and at the
    # joints inside the lab connector, where its curvature jumps.
    K = generator_K(fiber, λ)
    reference = Matrix{ComplexF64}(I, 2, 2)
    boundaries = sort(unique([0.0; fiber.path.u0[2:end]; fiber_breakpoints(fiber);
                              fiber.s_end]))
    for (a, b) in zip(boundaries[1:end-1], boundaries[2:end])
        n = max(1, ceil(Int, (b - a) * 3000))
        h = (b - a) / n
        for k in 1:n
            reference = exp(Matrix(K(a + (k - 0.5) * h)) * h) * reference
        end
    end
    basis(endpoint) = [endpoint.bishop_e1[2] endpoint.bishop_e2[2];
                       endpoint.bishop_e1[3] endpoint.bishop_e2[3]]
    reference = basis(getproperty(solution, :end)) * reference * transpose(basis(solution.start))
    @test norm(solution.J - reference) < TEST_ARB_1em6
end

@testset "sampled derivative against independent differences (T-PHYSICS)" begin
    λ, T = 1550e-9, 250.0
    group = ParticleGroup()
    newparticle!(group, "axis_ratio", Uniform(1.005, 1.015))
    draw, ratio = solve(group; nsamples = 2)
    ratio.particles .= [1.0063, 1.0141]
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (11.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = ratio), T_ref_K = T)
    solution = solve(PropagationProblem(model, λ; quantities = (:J, :J_dw)); uncertainty = draw)
    ω = 2π * u.c / λ
    h = ω * 1e-6
    for i in 1:2
        xs = SMF28(ellipticity_axis_ratio = ratio.particles[i])
        function analytic_J(λ′)
            Δβ = birefringence_core_noncircularity(xs, λ′, T) +
                 birefringence_thermal_stress_asymmetric(xs, λ′, T)
            phase = Δβ * 11 / 2
            return [cis(phase) 0.0; 0.0 cis(-phase)]
        end
        reference_G = (analytic_J(2π * u.c / (ω + h)) -
                       analytic_J(2π * u.c / (ω - h))) / (2h)
        selected = scalarize(solution, i)
        lane_J, lane_G = selected.J, selected.J_dw
        @test lane_J ≈ analytic_J(λ) atol = TEST_GUARD_ROUNDING
        @test lane_G ≈ reference_G rtol = TEST_GUARD_FINITE_DIFFERENCE
        @test solution.error_estimates.J_dw[i] <= solution.budgets.J_dw
        @test solution.error_estimates.dgd[i] <= solution.budgets.J_dw
    end
end

@testset "spun low-birefringence coil J_dw vs differences of J (T-SIM-REGRESSION)" begin
    # T-SIM-REGRESSION: J_dw from the coupled sensitivity solve against a central
    # difference in ω of Jones-only solves, which never form J_dw. The fixture is
    # deliberately awkward: a 5 mm spin on a 5 cm coil puts the bend axis through ~2 500
    # material-frame periods, so J_dw rests on the Floquet shortcut and on steps that J's
    # error sets. Both routes share the generator and the CF4 step, so this cannot catch
    # an error in either. Requirement: the default output budget,
    # OutputBudgets().J_dw = 0.1 fs.
    λ = 1550e-9
    path = PathModel()
    helix!(path; radius = 0.05, pitch = 0.001, turns = 20)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.001),
                             T_ref_K = 297.15, spin = 2π / 0.005))
    solution = solve(PropagationProblem(fiber, λ; quantities = (:J, :J_dw)))
    budget = solution.budgets.J_dw
    ω = 2π * u.c / λ
    # J budget 1e-7 rad: J then carries ~1e-9 of error, ~4e-20 s in the difference.
    tight = OutputBudgets(J = 1e-7)
    J_at(ω′) = Matrix(solve(PropagationProblem(fiber, 2π * u.c / ω′; quantities = (:J,));
                            budgets = tight).J)
    difference(h) = (J_at(ω + h) - J_at(ω - h)) / (2h)
    G_ref = difference(ω * 1e-5)
    # Guard: the reference is converged in its step, far inside the budget.
    @test norm(difference(ω * 2e-5) - G_ref) <= budget / 100
    @test norm(solution.J_dw - G_ref) <= budget
    @test abs(dgd(solution.J, solution.J_dw) - dgd(J_at(ω), G_ref)) <= budget
end

@testset "a 10 km spun spool meets the default budgets in two runs (T-SIM-REGRESSION)" begin
    # T-SIM-REGRESSION: pins the first run's rtol where `J_dw` is requested. A 1 m spin on
    # a 10 km spool puts ~10⁴ periods through the Floquet shortcut, which multiplies one
    # period's `J_dw` error by the period count. With the first rtol taken from the `J`
    # budget alone, the `J_dw` estimate is still above the default budget,
    # OutputBudgets().J_dw = 0.1 fs, at the run limit, and `solve` throws.
    path = PathModel()
    helix!(path; radius = 0.125, pitch = 0.003, turns = 10_000 / (2π * 0.125),
           axis_angle = -π / 2)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.02),
                             T_ref_K = 297.15, spin = 2π / 1))
    solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J, :J_dw, :dgd)))
    @test length(solution.stats) == 2
end

@testset "retained group and input snapshots (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "length", Uniform(0.9, 1.1))
    draw, length_m = solve(group; nsamples = 2)
    length_m.particles .= [1.067, 0.912]
    path = PathModel()
    straight!(path; length = length_m)
    labframe!(path)
    spin = (offset = 2.0, amplitude = length_m, wavenumber = 1.0, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0, spin)
    fiber = solve(model; uncertainty = draw)
    wavelengths = [1550e-9, 1530e-9, 1550e-9]
    solutions = solve.(PropagationProblem.(Ref(fiber), wavelengths; quantities = (:J,)))
    @test [s.lambda_m for s in solutions] == wavelengths
    for solution in solutions
        @test solution.uncertainty.identity == draw.identity
        @test particle_count(solution.fiber) == 2
        for i in 1:2
            @test scalarize(solution.fiber, i).sample_index == i
            @test scalarize(solution.fiber, i).path.L0[1] ≈ length_m.particles[i]
        end
    end
    other, _ = solve(group; nsamples = 2)
    @test_throws ArgumentError solve(PropagationProblem(fiber, wavelengths[1]; quantities = (:J,));
                                     uncertainty = other)
    # A fiber input is shared, not copied. It cannot change under the solution: every write
    # a caller can reach throws, and a solve after the attempts reproduces the solution.
    shared = solutions[1]
    @test shared.problem.input === fiber && shared.fiber === fiber
    @test shared.uncertainty === fiber.uncertainty
    lane = scalarize(fiber, 1)
    @test_throws PathReadOnlyError setindex!(lane.path.L0, 2.0, 1)
    @test_throws MethodError push!(lane.path.seg, lane.path.seg[1])
    @test_throws MethodError push!(segment_meta(lane.path.seg[1].segment),
                                   MetaAdd(:T_K, 5.0))
    again = solve(PropagationProblem(fiber, wavelengths[1]; quantities = (:J,)))
    @test all(scalarize(again, i).J == scalarize(shared, i).J for i in 1:2)
    # The path length and sinusoidal amplitude deliberately share one particle vector.
    model.path.segments[1] = StraightSegment(length_m)
    original_length = length_m.particles[1]
    snap = solve(PropagationProblem(model, wavelengths[1]; quantities = (:J,)); uncertainty = draw)
    @test snap.problem.input.spin === snap.problem.input.path.spin_rates[1]
    straight!(model.path; length = 1.0)
    length_m.particles[1] += 0.2
    @test snap.problem.input.spin.amplitude.particles[1] == original_length
    @test length(snap.problem.input.path.segments) == 2
    @test length(scalarize(snap.fiber, 1).path.seg) == 2
    @test snap.problem.input.path.segments[1].length.particles[1] == original_length
    @test scalarize(snap.fiber, 1).path.L0[1] ≈ original_length
    @test spin_rate(scalarize(snap.fiber, 1).path, 0.1) ≈
          2.0 + original_length * sin(0.1)
end

@testset "scalarize selects one sample of a solution (T-GUARDRAIL)" begin
    # Catches a field left as the ensemble's or taken from another sample, a requested
    # quantity dropped or an unrequested one filled, a kept field whose type differs from
    # a scalar solve's, and a field added to PropagationSolution but not classified below.
    # The spin amplitude makes the error estimates differ by sample, and the unported
    # S-bend their end frames; every sample starts in one lab frame.
    sample_fields = (:fiber, :start, :end, :lambda_m, :J, :J_dw, :dgd, :phase, :available,
                     :error_estimates, :uncertainty)
    ensemble_fields = (:problem, :budgets, :limits, :params, :stats)
    @test Set(fieldnames(PropagationSolution)) == Set((sample_fields..., ensemble_fields...))
    group = ParticleGroup()
    newparticle!(group, "offset", Uniform(0.01, 0.02))
    draw, offset = solve(group; nsamples = 3)
    offset.particles .= [0.0119, 0.0177, 0.0142]
    path = PathModel()
    straight!(path; length = 1 + offset)
    bend!(path; radius = 0.05, angle = π / 2)
    bend!(path; radius = 0.05, angle = π / 2, axis_angle = π)
    spin = (offset = 2.0, amplitude = 100offset, wavenumber = 3.0, phase = 0.0)
    model = FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1 + offset / 10),
                       T_ref_K = 250.0, spin)
    λ, quantities, budgets = 1550e-9, (:J, :J_dw, :dgd, :phase), OutputBudgets(J = 1e-7)
    solution = solve(PropagationProblem(model, λ; quantities); uncertainty = draw, budgets,
                     require_labframe = false)
    @test allunique(solution.error_estimates.J)
    @test allunique(e.position for e in getproperty(solution, :end))
    for i in 1:3
        selected = scalarize(solution, i)
        lane(A) = map(z -> complex(real(z).particles[i], imag(z).particles[i]), A)
        @test selected.J == lane(solution.J)
        @test selected.J_dw == lane(solution.J_dw)
        @test selected.dgd == solution.dgd.particles[i]
        @test selected.phase == solution.phase.particles[i]
        @test selected.start == solution.start[i]
        @test getproperty(selected, :end) == getproperty(solution, :end)[i]
        @test selected.fiber === scalarize(solution.fiber, i)
        @test selected.fiber.sample_index == i
        @test selected.uncertainty === solution.uncertainty
        @test (selected.lambda_m, selected.available) == (λ, quantities)
        for (name, values) in pairs(solution.error_estimates)
            @test getproperty(selected.error_estimates, name) == [values[i]]
        end
        @test all(name -> getfield(selected, name) === nothing, ensemble_fields)
        @test scalarize(selected, 5) === selected
        reference = solve(PropagationProblem(selected.fiber, λ; quantities); budgets,
                          require_labframe = false)
        for name in sample_fields
            @test typeof(getfield(selected, name)) == typeof(getfield(reference, name))
        end
    end
    @test occursin("runs not carried", sprint(show, scalarize(solution, 1)))
    @test_throws ArgumentError scalarize(solution, 0)
    @test_throws ArgumentError scalarize(solution, 4)

    fiber = solution.fiber
    delay = solve(PropagationProblem(fiber, λ; quantities = (:dgd,)); budgets)
    phase = solve(PropagationProblem(fiber, λ; quantities = (:phase,)))
    for i in 1:3
        selected = scalarize(delay, i)
        @test selected.dgd == delay.dgd.particles[i]
        @test (selected.start, getproperty(selected, :end)) === (nothing, nothing)
        @test all(q -> getproperty(selected, q) isa NotComputedError, (:J, :J_dw, :phase))
        selected = scalarize(phase, i)
        @test selected.phase == phase.phase.particles[i]
        @test all(q -> getproperty(selected, q) isa NotComputedError, (:J, :J_dw, :dgd))
        @test selected.error_estimates === nothing
        @test all(name -> getfield(selected, name) === nothing, ensemble_fields)
    end
end

@testset "lab-port request failures (T-GUARDRAIL)" begin
    path = PathModel()
    straight!(path; length = 10.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0)
    err = try
        solve(PropagationProblem(model, 1550e-9; quantities = (:J,)))
        nothing
    catch e
        e
    end
    @test err isa LabPortError
    @test err.endpoint == :end
    @test err.reason == :missing_labframe

    # Internal fixture bridge: a malformed second retained sample must report
    # both the sample and the endpoint rather than passing the nominal check.
    labframe!(path)
    good = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0))
    legacy = PathBuilder()
    straight!(legacy; length = 10.0)
    bad = Fiber(legacy; cross_section = SMF28(), T_ref_K = 250.0)
    group = ParticleGroup()
    newparticle!(group, "fixture", Uniform(0.0, 1.0))
    draw, _ = solve(group; nsamples = 2)
    samples = [Bifrost.FiberPath._fiber_with_provenance(good, draw, 1),
               Bifrost.FiberPath._fiber_with_provenance(bad, draw, 2)]
    fiber = Bifrost.FiberPath._sampled_fiber(good, samples, draw)
    err = try
        solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)))
        nothing
    catch e
        e
    end
    @test err isa LabPortError
    @test err.endpoint == :start
    @test err.sample_index == 2
end

@testset "require_labframe = false lifts only the connector check (T-GUARDRAIL)" begin
    # Catches a flag that changes the matrices returned, that also lifts the end-tangent
    # check the lab basis needs, or that does not reach the retained-sample branch.
    L = 10.0
    xs = SMF28(; ellipticity_axis_ratio = 1.01)
    bare = PathModel()
    straight!(bare; length = L)
    ported = PathModel()
    straight!(ported; length = L)
    labframe!(ported; point = Bifrost.START_DEFAULT .+ (L, 0.0, 0.0))
    fiber(path) = solve(FiberModel(path; cross_section = xs, T_ref_K = 297.15, spin = 2π))
    problem(path) = PropagationProblem(fiber(path), 1550e-9; quantities = (:J, :J_dw))

    @test_throws LabPortError solve(problem(bare))
    unported = solve(problem(bare); require_labframe = false)
    reference = solve(problem(ported))
    @test isapprox(unported.J, reference.J; rtol = TEST_PIN_REPRODUCIBILITY_JONES)
    @test isapprox(unported.J_dw, reference.J_dw; rtol = TEST_PIN_REPRODUCIBILITY_JONES)

    turned = PathModel()
    straight!(turned; length = 1.0)
    bend!(turned; radius = 0.5, angle = π / 2)
    err = try
        solve(problem(turned); require_labframe = false)
        nothing
    catch e
        e
    end
    @test err isa LabPortError
    @test err.endpoint == :end
    @test err.reason == :position_or_tangent

    group = ParticleGroup()
    newparticle!(group, "length_m", Uniform(9.9, 10.1))
    draw, sampled_length_m = solve(group; nsamples = 3)
    sampled_length_m.particles .= [9.93, 10.07, 10.012]
    uncertain = PathModel()
    straight!(uncertain; length = sampled_length_m)
    sampled = solve(FiberModel(uncertain; cross_section = xs, T_ref_K = 297.15);
                    uncertainty = draw)
    request = PropagationProblem(sampled, 1550e-9; quantities = (:J,))
    @test_throws LabPortError solve(request)
    @test solve(request; require_labframe = false).J[1, 1] isa Complex{<:Particles}
end

@testset "zero-length reference connector identifies the sample (T-GUARDRAIL)" begin
    # Internal fixture bridge: supply deliberately chosen retained fibers to
    # exercise the reference-grid guard through the public propagation solve.
    group = ParticleGroup()
    newparticle!(group, "fixture", Uniform(0.0, 1.0))
    draw, _ = solve(group; nsamples = 2)
    function fiber_at_port(interior_length)
        path = PathModel()
        straight!(path; length = interior_length)
        labframe!(path; point = (10.0, 0.0, 0.0))
        solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0))
    end
    nominal = fiber_at_port(10.0)
    sample1 = Bifrost.FiberPath._fiber_with_provenance(fiber_at_port(9.0), draw, 1)
    sample2 = Bifrost.FiberPath._fiber_with_provenance(fiber_at_port(10.0), draw, 2)
    fiber = Bifrost.FiberPath._sampled_fiber(nominal, [sample1, sample2], draw)
    err = try
        solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)))
        nothing
    catch e
        e
    end
    @test err isa ConnectorReferenceLengthError
    @test err.sample_index == 1
    @test err.connector_index == 2
    @test err.reference_length == 0.0
    @test err.sample_length ≈ 1.0 atol = TEST_GUARD_ROUNDING
end

@testset "a solver step underflow names its segment (T-GUARDRAIL)" begin
    PI = Bifrost.PathIntegral
    caught(f) = try
        f()
        nothing
    catch err
        err
    end
    function coil_path(lead_m)
        path = PathModel()
        straight!(path; length = lead_m)
        helix!(path; radius = 0.03, pitch = 0.01, turns = 1.0, meta = [Nickname("coil")])
        straight!(path; length = 0.05)
        return path
    end
    xs = SMF28(ellipticity_axis_ratio = 1.02, ellipticity_axis_angle = 0.3)
    fiber = solve(FiberModel(coil_path(0.05); cross_section = xs, T_ref_K = 250.0))
    p = fiber.path

    # Routing: an underflow 30% into the helix names that row and its Nickname.
    L_coil = p.L0[2]
    s = p.u0[2] + 0.3 * L_coil
    located = PI._fiber_step_underflow(fiber, StepUnderflowError(s, 2e-13, 1e-12))
    @test located isa FiberStepUnderflowError
    @test located.index == 2
    @test located.segment isa HelixSegment
    @test located.s_local ≈ 0.3 * L_coil rtol = TEST_GUARD_ROUNDING
    @test located.segment_length == L_coil
    @test located.path_length == p.u0[end] + p.L0[end]
    message = sprint(showerror, located)
    @test message == "step size underflow in segment 2 (HelixSegment \"coil\")"

    # Through the public route: a J_dw budget far below what Float64 can resolve drives the
    # step controller under its floor on the first run. The stop is the same stagnation
    # error as before, now carrying the located underflow.
    err = caught(() -> solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,));
                             budgets = OutputBudgets(J_dw = 1e-30)))
    @test err isa BudgetNotMetError
    @test err.stage === :stagnation
    # The J_dw budget set the first run's tolerances, so the stop names J_dw and its
    # budget; it would catch an underflow before any estimate being blamed on J.
    @test err.quantity === :J_dw
    @test err.budget == 1e-30
    @test err.cause isa FiberStepUnderflowError
    @test err.cause.cause isa StepUnderflowError
    @test err.cause.index == PI._route_cell_index(p, err.cause.s)
    @test 0 <= err.cause.s_local <= err.cause.segment_length
    @test occursin("; caused by: step size underflow in segment ", sprint(showerror, err))

    # A budget stop without an underflow carries no cause.
    plain = BudgetNotMetError(:J, 0.1, nothing, :run_limit, :fiber, nothing, 2, 2)
    @test plain.cause === nothing
    @test !occursin("caused by", sprint(showerror, plain))

    # Retained samples share one step sequence on the nominal path, so the nominal path
    # locates the underflow even where a sample's own lead is shorter.
    group = ParticleGroup()
    newparticle!(group, "lead_m", Uniform(0.04, 0.06))
    draw, lead_m = solve(group; nsamples = 2)
    lead_m.particles .= [0.0412, 0.0587]
    sampled = solve(FiberModel(coil_path(lead_m); cross_section = xs, T_ref_K = 250.0);
                    uncertainty = draw)
    nominal = getfield(sampled, :_nominal).path
    s_lead = 0.5 * nominal.L0[1]
    located = PI._fiber_step_underflow(sampled, StepUnderflowError(s_lead, 2e-13, 1e-12))
    @test located.index == 1
    @test located.segment_length == nominal.L0[1]
    @test located.s_local == s_lead
end
