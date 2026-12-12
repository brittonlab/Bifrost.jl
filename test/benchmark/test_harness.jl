# Separate from the scientific suite; verifies evidence cannot silently claim a ratio
# for different physical samples or an output that missed its requirement.
using Test
include("run_benchmarks.jl")
@testset "timed repeats preserve outputs and work (T-GUARDRAIL)" begin
    reference = (; J = [ComplexF64[1 0; 0 1]], accepted = 7, rejected = 0,
                   J_dw = nothing, dgd = nothing, runs = [Dict("rtol" => 1e-9)])
    @test check_repeated_output("fixture", reference, deepcopy(reference)) === nothing
    changed = merge(reference, (; J = [ComplexF64[0 1; -1 0]]))
    @test_throws ErrorException check_repeated_output("fixture", reference, changed)
    changed = merge(reference, (; accepted = 8))
    @test_throws ErrorException check_repeated_output("fixture", reference, changed)
end

@testset "comparison fails closed (T-GUARDRAIL)" begin
    host = Dict("host" => "same", "cpu" => "same", "julia" => "1.12.7",
                "blas_threads" => 1, "packages" => Dict("Bifrost" => "0.4"),
                "fixture_sha256" => "identical", "physical_fixture_sha256" => "identical")
    record = Dict{String,Any}("name" => "fixture", "fixture_version" => "physical-v1",
        "physical_lengths_m" => [10.0], "inputs" => Dict("radius" => [0.1]),
        "wavelengths_m" => [1.55e-6],
        "budgets" => Dict("J_rad" => 0.01), "requested_quantities" => ["J"],
        "timing_scope" => "realization+propagation", "n_particles" => 1,
        "n_lambda" => 1, "threads" => 1, "procs" => 0, "wall_s" => 1.0,
        "mode" => "jones", "audit" => [Dict("sop_error_deg" => 0.001,
                                               "budget_deg" => 0.25)])
    mktempdir() do dir
        left, right, capture = [joinpath(dir, x) for x in ("a.toml", "b.toml", "log")]
        write_record(path, row) = open(io -> TOML.print(io,
            Dict("host" => host, "case" => [row])), path, "w")
        write_record(left, record)
        function rendered(row)
            write_record(right, row)
            open(capture, "w") do io
                redirect_stdout(io) do
                    compare(left, right)
                end
            end
            read(capture, String)
        end
        @test occursin("matched", rendered(record))
        bad = deepcopy(record)
        bad["inputs"]["radius"] = [0.2]
        @test occursin("different workload_digest", rendered(bad))
        bad = deepcopy(record)
        empty!(bad["audit"])
        @test occursin("lacks an output audit", rendered(bad))
        bad = deepcopy(record)
        bad["audit"][1]["sop_error_deg"] = 0.5
        @test occursin("exceeds J accuracy", rendered(bad))
    end
end

@testset "particle/wavelength serialization order (T-GUARDRAIL)" begin
    for n in (0, 1, 4)
        w = 2 * max(n, 1)
        floats = Float64.(1:3*4*w)
        matrices = jones_from_floats(floats, 3, n)
        @test jones_floats(matrices) == floats
        @test length(matrices) == 3
    end
end

# The long ensemble, realized without propagation: the premise its step counts rest on.
function long_fiber(n)
    draw, shift = long_draw(n)
    return solve(long_model(shift); uncertainty = draw)
end
long_fibers = Dict(n => long_fiber(n) for n in (1, 10))
long_breakpoints(f) = length(Bifrost.FiberPath._ensemble_feature_breakpoints(
    getfield(f, :_samples), getfield(f, :_nominal)))

# One parent, so a failure in one premise still runs the others.
@testset "long ensemble premise" begin
    @testset "long ensemble rows and lanes (T-GUARDRAIL)" begin
        for (n, fiber) in long_fibers
            samples = getfield(fiber, :_samples)
            # A segment added, dropped, or merged in the fixture or in realization.
            nominal = getfield(fiber, :_nominal)
            @test all(length(f.path.seg) == 44 for f in (nominal, samples...))
            # A draw that repeats or collapses lanes, so the ensemble is smaller than its N.
            @test length(samples) == n
            @test allunique(f.s_end - f.s_start for f in samples)
        end
    end

    @testset "long ensemble breakpoints grow with N (T-GUARDRAIL)" begin
        # A merge that keeps only the nominal's breakpoints and drops every lane's, which
        # would leave the fixture no ensemble cost.
        @test long_breakpoints(long_fibers[10]) > long_breakpoints(long_fibers[1])
    end

    @testset "long ensemble breakpoint counts (T-SIM-REGRESSION)" begin
        # Any change to the fixture, the draw, or how lane breakpoints merge. Pins
        # unchanged, not correct; a deliberate change to the merge moves these.
        @test long_breakpoints(long_fibers[1]) == 83
        @test long_breakpoints(long_fibers[10]) == 473
    end
end
