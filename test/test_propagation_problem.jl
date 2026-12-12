using Test
using Bifrost
using MonteCarloMeasurements: Particles

@testset "propagation requests (T-GUARDRAIL)" begin
    path = PathModel()
    straight!(path; length = 1.0)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0)
    problem = PropagationProblem(model, 1550e-9; quantities = (:J, :J_dw))
    @test problem.input === model
    @test problem.lambda_m == 1550e-9
    @test problem.quantities == (:J, :J_dw)
    @test PropagationProblem(model, 1550e-9; quantities = (:J,)).quantities == (:J,)
    # Python has no Symbol type, so a string names a quantity.
    @test PropagationProblem(model, 1550e-9; quantities = ("J", "J_dw")).quantities ==
          (:J, :J_dw)
    @test_throws ArgumentError PropagationProblem(model, 1550e-9; quantities = (1,))
    @test PropagationProblem(model, 1550e-9; quantities = (:dgd,)).quantities == (:dgd,)
    @test PropagationProblem(model, 1550e-9; quantities = (:phase,)).quantities == (:phase,)
    @test_throws ArgumentError PropagationProblem(model, 1550e-9; quantities = ())
    @test_throws ArgumentError PropagationProblem(model, 1550e-9; quantities = (:J, :J))
    @test_throws ArgumentError PropagationProblem(model, 1550e-9; quantities = (:unknown,))
    @test_throws ArgumentError PropagationProblem(model, 1550e-9; quantities = (:J_dw,))
    @test_throws ArgumentError PropagationProblem(model, Particles([1550e-9]); quantities = (:J,))
    @test_throws ArgumentError PropagationProblem(model, [1550e-9]; quantities = (:J,))
    for λ in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError PropagationProblem(model, λ; quantities = (:J,))
    end
    @test_throws ArgumentError PropagationProblem(model, big"1e-999"; quantities = (:J,))
end

@testset "output budgets and run limits (T-GUARDRAIL)" begin
    budget = OutputBudgets()
    @test budget.J ≈ π / 180
    @test budget.J_dw == 1e-16
    @test OutputBudgets(J = π).J == Float64(π)
    for x in (0.0, -1.0, Inf, NaN, 2π, Particles([0.1, 0.2]))
        @test_throws ArgumentError OutputBudgets(J = x)
    end
    for x in (0.0, -1.0, Inf, NaN, Particles([1e-16, 2e-16]))
        @test_throws ArgumentError OutputBudgets(J_dw = x)
    end
    @test_throws ArgumentError OutputBudgets(J = big"1e-999")
    @test_throws ArgumentError OutputBudgets(J_dw = big"1e-999")
    @test SolveLimits().max_runs == 4
    @test SolveLimits(max_runs = 1).max_runs == 1
    @test_throws ArgumentError SolveLimits(max_runs = 0)
    unavailable = NotComputedError(:J_dw, (:J,))
    @test unavailable.field == :J_dw
    @test unavailable.available == (:J,)
    @test occursin("J_dw", sprint(showerror, unavailable))
end
