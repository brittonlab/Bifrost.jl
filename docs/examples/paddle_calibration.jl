using LinearAlgebra
using Optim
using Bifrost.PolarizationMath: StokesVector, jones, stokes
include(joinpath(@__DIR__, "paddle_model.jl"))

const J_BUDGET = 1e-4 # radians on the Poincare sphere
const TARGET_TOLERANCE = 1e-3
const MAX_MOTOR_STEP = deg2rad(5)

# Equal-area bands on the Poincare sphere, eight azimuths in each of four bands.
function sector_centers()
    return [begin
        z = -1 + (band + 0.5) / 2
        phi = 2π * (azimuth + 0.5) / 8
        r = sqrt(1 - z^2)
        [r * cos(phi), r * sin(phi), z]
    end for band in 0:3 for azimuth in 0:7]
end

function output_stokes(solution, input)
    result = stokes(solution.J * jones(StokesVector([1.0; input])))
    return result[2:4] ./ result[1]
end

angle_between(a, b) = atan(norm(cross(a, b)), dot(a, b))

# Optimize in unconstrained variables; tanh keeps every paddle inside its
# mechanical range. Each independent calibration starts from zero angles.
function calibrate(input, target; max_iterations = 200)
    failed_evaluations = Ref(0)
    angles(x) = (π / 2) .* tanh.(x)
    function objective(x)
        try
            state = output_stokes(paddle_solution(angles(x); budget = J_BUDGET), input)
            return sum(abs2, state .- target)
        catch err
            err isa InterruptException && rethrow()
            failed_evaluations[] += 1
            return 5.0 + sum(abs2, x)
        end
    end
    result = Optim.optimize(objective, zeros(3), Optim.NelderMead(),
                            Optim.Options(iterations = max_iterations))
    selected = angles(Optim.minimizer(result))
    solution = paddle_solution(selected; budget = J_BUDGET)
    error = angle_between(output_stokes(solution, input), target)
    return (; angles = selected, error, converged = Optim.converged(result),
            failed_evaluations = failed_evaluations[])
end

# Linear interpolation gives a continuous motor path with no increment above 5°.
function motor_path(angles)
    steps = max(1, ceil(Int, maximum(abs, angles) / MAX_MOTOR_STEP))
    return [angles .* (i / steps) for i in 0:steps]
end

function main(args)
    args in (["--smoke"], ["--all"]) ||
        error("Use --smoke for one search or --all for all 32 × 31 targets")
    centers = sector_centers()
    pairs = [(i, j) for i in eachindex(centers) for j in eachindex(centers) if i != j]
    args == ["--smoke"] && (pairs = pairs[1:1])
    iterations = 200
    failures = 0
    for (i, j) in pairs
        try
            result = calibrate(centers[i], centers[j]; max_iterations = iterations)
            passed = result.error + J_BUDGET <= TARGET_TOLERANCE
            failures += !passed
            path = motor_path(result.angles)
            println("$i -> $j: $(passed ? "PASS" : "FAIL"), angular error ",
                    "$(result.error) rad, angles $(result.angles), ",
                    "$(length(path) - 1) motor steps, ",
                    "$(result.failed_evaluations) failed evaluations")
        catch err
            err isa InterruptException && rethrow()
            failures += 1
            println("$i -> $j: FAIL, ", sprint(showerror, err))
        end
    end
    println("$failures of $(length(pairs)) targets failed")
    return failures == 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS) ? 0 : 1)
end
