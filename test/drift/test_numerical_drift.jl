# Numerical drift: rebuild every problem recorded by a capture_NN.toml with the
# present-day API and compare against the answers its capture_NN.jl recorded on a
# historical revision. A failure means the arithmetic moved since that revision.
using Test, Bifrost, LinearAlgebra, TOML, SHA
include("numerical_drift_problems.jl")

const DRIFT_CAPTURES = sort(filter(f -> occursin(r"^capture_\d+\.toml$", f),
                                   readdir(@__DIR__)))

@testset "numerical drift $capture (T-SIM-REGRESSION)" for capture in DRIFT_CAPTURES
    record = TOML.parsefile(joinpath(@__DIR__, capture))
    script = joinpath(@__DIR__, replace(capture, ".toml" => ".jl"))
    # The answers belong to the frozen script that produced them.
    @test record["metadata"]["capture_sha256"] == bytes2hex(sha256(read(script)))
    params = Bifrost.PathIntegral.SolverParams(rtol = record["metadata"]["rtol"],
                                               atol = record["metadata"]["atol"])
    # An authorized failure names a problem this capture recorded, and a later capture
    # records that problem as it is built today.
    authorized = get(DRIFT_AUTHORIZED_FAILURES, capture, ())
    for problem in authorized
        records(file) = any(row -> row["problem"] == problem,
                            TOML.parsefile(joinpath(@__DIR__, file))["case"])
        @test records(capture)
        @test any(records, filter(>(capture), DRIFT_CAPTURES))
    end
    for row in record["case"]
        rowset = row["problem"] in authorized ? AuthorizedDriftFailure : Test.DefaultTestSet
        @testset rowset "$(row["problem"]) $(row["value"]) $(row["lambda_m"])" begin
            fiber = solve(drift_problem(Symbol(row["problem"]), row["value"]))
            fixed = Bifrost.PathIntegral._fixed_budget_run(fiber, row["lambda_m"], true,
                                                           params)
            reference_J = reshape(complex.(row["J_real"], row["J_imag"]), 2, 2)
            reference_G = reshape(complex.(row["J_dw_real"], row["J_dw_imag"]), 2, 2)
            # Fixed-control reproducibility pins under the capture's solver controls:
            # arbitrary, dominated by numerical reassociation at the lab connector; these
            # do not establish physics.
            @test fiber.s_end - fiber.s_start ≈ row["length_m"] atol = 1e-9 rtol = 0
            @test drift_lab(fiber, fixed.J) ≈ reference_J atol = 1e-10 rtol = 0
            @test drift_lab(fiber, fixed.J_dw) ≈ reference_G atol = 1e-22 rtol = 0
            @test fixed.dgd ≈ row["dgd_s"] rtol = 1e-8
            @test common_mode_phase(fiber; λ_m = row["lambda_m"]) ≈
                row["phase_rad"] rtol = 1e-12
            # The public solve is judged at the optical outputs: 0.25° SOP and
            # 0.1 fs sensitivity/DGD, the benchmark's declared requirements.
            budgets = OutputBudgets(J = deg2rad(0.25), J_dw = 0.1e-15)
            result = solve(PropagationProblem(fiber, row["lambda_m"];
                quantities = (:J, :J_dw, :dgd, :phase)); budgets)
            @test norm(result.J - reference_J) <= 2sqrt(2) * sin(budgets.J / 4)
            @test norm(result.J_dw - reference_G) <= budgets.J_dw
            @test abs(result.dgd - row["dgd_s"]) <= budgets.J_dw
            @test result.phase ≈ row["phase_rad"] rtol = 1e-12
        end
    end
end
