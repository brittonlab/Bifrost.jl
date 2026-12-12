using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using MonteCarloMeasurements: Particles

const _ob_solver = Bifrost.PathIntegral
const _ob_SMatrix = Bifrost.SMatrix

@testset "lab-basis conversion (T-PHYSICS)" begin
    endpoint(θ) = (; bishop_e1 = [0.0, cos(θ), sin(θ)],
                    bishop_e2 = [0.0, -sin(θ), cos(θ)])
    rotation(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]
    J = [cis(0.3) 0.0; 0.0 cis(-0.3)]
    G = [0.4e-15im 0.2e-15; -0.2e-15 -0.4e-15im]
    start, finish = endpoint(0.4), endpoint(-0.7)
    @test _ob_solver._lab_matrix(J, start, finish) ≈
          rotation(-0.7) * J * rotation(0.4)' atol = TEST_GUARD_ROUNDING
    @test _ob_solver._lab_matrix(G, start, finish) ≈
          rotation(-0.7) * G * rotation(0.4)' rtol = TEST_GUARD_ROUNDING

    starts, finishes = [endpoint(0.4), endpoint(-0.2)], [endpoint(-0.7), endpoint(0.6)]
    lanes = Bifrost._Lanes([_ob_SMatrix{2,2}(J), _ob_SMatrix{2,2}(2J)])
    converted = _ob_solver._lab_matrix(Bifrost._lanes_particles(lanes), starts, finishes)
    @test _ob_solver._sample_matrix(converted, 1) ≈
          rotation(-0.7) * J * rotation(0.4)' atol = TEST_GUARD_ROUNDING
    @test _ob_solver._sample_matrix(converted, 2) ≈
          rotation(0.6) * (2J) * rotation(-0.2)' atol = TEST_GUARD_ROUNDING
    derivative_lanes = Bifrost._Lanes([_ob_SMatrix{2,2}(G), _ob_SMatrix{2,2}(2G)])
    converted_G = _ob_solver._lab_matrix(Bifrost._lanes_particles(derivative_lanes), starts, finishes)
    @test _ob_solver._sample_matrix(converted_G, 1) ≈
          rotation(-0.7) * G * rotation(0.4)' rtol = TEST_GUARD_ROUNDING
    @test _ob_solver._sample_matrix(converted_G, 2) ≈
          rotation(0.6) * (2G) * rotation(-0.2)' rtol = TEST_GUARD_ROUNDING

    pb = PathBuilder()
    straight!(pb; length = 1.0)
    fiber = Fiber(pb; cross_section = SMF28(), T_ref_K = 250.0)
    err = try
        _ob_solver._validated_endpoints(fiber; sample_index = 2)
        nothing
    catch e
        e
    end
    @test err isa LabPortError
    @test err.endpoint == :start
    @test err.sample_index == 2
end

@testset "per-sample output differences (T-PHYSICS)" begin
    I2 = Matrix{ComplexF64}(I, 2, 2)
    angle = 0.4
    J = [cis(angle / 2) 0.0; 0.0 cis(-angle / 2)]
    @test _ob_solver._jones_angle_difference(I2, J) ≈
          angle atol = TEST_GUARD_ROUNDING
    @test _ob_solver._jones_angle_difference(I2, -I2) ≈
          2π atol = TEST_GUARD_ROUNDING
    @test _ob_solver._jones_angle_difference(I2, I2) == 0.0
    G0 = zeros(ComplexF64, 2, 2)
    G1 = [1e-16im 0.0; 0.0 -1e-16im]
    diff = _ob_solver._output_differences((; J = I2, J_dw = G0),
                                          (; J = J, J_dw = G1), 1; sensitivity = true)
    @test diff.J[1] ≈ angle atol = TEST_GUARD_ROUNDING
    @test diff.J_dw[1] ≈ sqrt(2) * 1e-16 rtol = TEST_GUARD_ROUNDING
    @test diff.dgd[1] ≈ 2cos(angle / 2) * 1e-16 rtol = TEST_GUARD_ROUNDING

    # The second lane fails even when the first is exactly converged.
    matrices = Bifrost._Lanes([_ob_SMatrix{2,2}(I2), _ob_SMatrix{2,2}(J)])
    reference = Bifrost._Lanes([_ob_SMatrix{2,2}(I2), _ob_SMatrix{2,2}(I2)])
    diffs = _ob_solver._output_differences((; J = Bifrost._lanes_particles(reference), J_dw = nothing),
                                           (; J = Bifrost._lanes_particles(matrices), J_dw = nothing),
                                           2; sensitivity = false)
    worst = _ob_solver._worst_output_difference(diffs, OutputBudgets(J = 0.1))
    @test worst.index == 2
    @test worst.estimate ≈ angle atol = TEST_GUARD_ROUNDING

    derivative_reference = Bifrost._Lanes([_ob_SMatrix{2,2}(G0), _ob_SMatrix{2,2}(G0)])
    derivative_lanes = Bifrost._Lanes([_ob_SMatrix{2,2}(G0), _ob_SMatrix{2,2}(G1)])
    diffs_G = _ob_solver._output_differences(
        (; J = Bifrost._lanes_particles(reference), J_dw = Bifrost._lanes_particles(derivative_reference)),
        (; J = Bifrost._lanes_particles(reference), J_dw = Bifrost._lanes_particles(derivative_lanes)),
        2; sensitivity = true)
    worst_G = _ob_solver._worst_output_difference(diffs_G, OutputBudgets())
    @test worst_G.quantity == :J_dw
    @test worst_G.index == 2
    @test worst_G.estimate ≈ 2e-16 rtol = TEST_GUARD_ROUNDING
end
