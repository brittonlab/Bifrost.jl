# The physical workflow written from `Bifrost`'s exports alone. This module imports no
# Bifrost name by qualification, so a call here that stops being exported fails with an
# `UndefVarError` rather than passing through an internal route.
module PublicSolveRouteTests

using Test
using Bifrost
using Distributions: Uniform

const λ = 1550e-9

# A bend between straights, so the lab-frame Jones matrix is not diagonal.
function bent_model(cross_section; lab::Bool)
    path = PathModel()
    straight!(path; length = 0.5)
    bend!(path; radius = 0.05, angle = π / 2)
    straight!(path; length = 0.5)
    lab && labframe!(path)
    return FiberModel(path; cross_section, T_ref_K = 297.15)
end

@testset "scalar Jones solve (T-GUARDRAIL)" begin
    model = bent_model(SMF28(ellipticity_axis_ratio = 1.02); lab = true)
    solution = solve(PropagationProblem(model, λ; quantities = (:J,)))
    @test solution isa PropagationSolution
    @test solution.available == (:J,)
    @test size(solution.J) == (2, 2)
    @test solution.J_dw isa NotComputedError
    @test length(solution.stats) >= 2
    @test solution.error_estimates.J[1] <= solution.budgets.J
end

@testset "open-path DGD and the Jones endpoint check (T-GUARDRAIL)" begin
    model = bent_model(SMF28(ellipticity_axis_ratio = 1.02); lab = false)
    delay = solve(PropagationProblem(model, λ; quantities = (:dgd,)))
    @test delay.dgd isa Float64
    @test delay.dgd > 0
    @test delay.error_estimates.dgd[1] <= delay.budgets.J_dw
    @test delay.J isa NotComputedError
    @test delay.start === nothing

    err = try
        solve(PropagationProblem(model, λ; quantities = (:J,)))
        nothing
    catch e
        e
    end
    # The bend leaves the end along +y, which the tangent check refuses before it looks
    # for the missing connector.
    @test err isa LabPortError
    @test err.endpoint == :end
    @test err.reason == :position_or_tangent
end

@testset "sampled fiber keeps its provenance (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "axis_ratio", Uniform(1.01, 1.03))
    draw, axis_ratio = solve(group; nsamples = 3)
    axis_ratio.particles .= [1.012, 1.027, 1.019]
    model = bent_model(SMF28(ellipticity_axis_ratio = axis_ratio); lab = true)
    solution = solve(PropagationProblem(model, λ; quantities = (:J, :J_dw));
                     uncertainty = draw)
    @test solution.uncertainty.identity == draw.identity
    @test particle_count(solution.fiber) == 3
    @test [scalarize(solution.fiber, i).sample_index for i in 1:3] == 1:3
    @test length(real(solution.J[1, 1]).particles) == 3
    @test length(solution.error_estimates.J) == 3
    @test all(solution.error_estimates.J .<= solution.budgets.J)
end

@testset "an exhausted run limit is an error (T-GUARDRAIL)" begin
    # One run has nothing to compare against, so no budget can be established.
    model = bent_model(SMF28(ellipticity_axis_ratio = 1.02); lab = true)
    err = try
        solve(PropagationProblem(model, λ; quantities = (:J,));
              limits = SolveLimits(max_runs = 1))
        nothing
    catch e
        e
    end
    @test err isa BudgetNotMetError
    @test err.stage == :run_limit
    @test err.runs == 1
    @test err.estimate === nothing
end

end
