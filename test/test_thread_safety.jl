# Thread safety. T-GUARDRAIL throughout: these pin that concurrency does not
# change answers; they assert no speed.
#
# Concurrency inventory (the coverage guard at the bottom enforces that it stays complete):
#   * Library threading. The only site is `_map_tasks` (src/fiber/results.jl), which
#     realizes the samples of `solve(::FiberModel; uncertainty)` as one `Threads.@spawn`
#     task each; `solve(::PropagationProblem)` reaches it through a FiberModel. Ensemble
#     propagation is vectorized lanes, not threads.
#   * Caller-side concurrency. Users run `solve(PropagationProblem)` per wavelength on
#     tasks over one shared fiber. Each call shares a Fiber input, which nothing can
#     write to (test_fiber_immutable.jl), and deep-copies a FiberModel input
#     (`_snapshot_propagation_input`); user callables are shared by reference.
#   * Rotator-chain ensembles. A caller may build and solve fibers with lumped rotators on
#     tasks that share one cross section; `ts_rotator_chain_dgds` does so.
#   * Shared state. `_NO_JUMPS` is read-only. `_ROW_TABLE_BUILDS` is an atomic counter
#     the library only increments; a test reads it. `ParticleGroup`'s freeze flag is a
#     check-then-set without a lock; it is not tested here because a race test
#     would be flaky.
using Test, Bifrost, LinearAlgebra
using Bifrost: TEST_ARB_1em8, TEST_GUARD_ROUNDING
using MonteCarloMeasurements: Particles
isdefined(@__MODULE__, :physical_draw) || include("physical_fixture.jl")
isdefined(@__MODULE__, :ts_outputs) || include("thread_safety_outputs.jl")

const _TS_EXACT_FIELDS = (:J, :J_dw, :dgd, :phase)

@testset "threaded wavelengths equal serial, bit for bit (T-GUARDRAIL)" begin
    for n in (1, 4), sinusoid in (false, true)
        threaded = ts_wavelength_runs(n, sinusoid; threaded = true)
        serial = ts_wavelength_runs(n, sinusoid; threaded = false)
        @test getproperty.(threaded.results, :lambda_m) == TS_WAVELENGTHS
        for (t, s) in zip(threaded.results, serial.results)
            @test t.J[1, 1] isa Complex{<:Particles}
            for q in _TS_EXACT_FIELDS
                @test getproperty(t, q) == getproperty(s, q)
            end
            @test [r.intervals for r in t.stats] == [r.intervals for r in s.stats]
        end
    end
end

@testset "concurrent solve(model; uncertainty) equals serial (T-GUARDRAIL)" begin
    threaded = ts_uncertainty_fibers(; threaded = true)
    serial = ts_uncertainty_fibers(; threaded = false)
    values = threaded.values.particles
    @test length(threaded.fibers) == TS_NTASKS
    for (tf, sf) in zip(threaded.fibers, serial.fibers)
        @test particle_count(tf) == length(values)
        @test tf.uncertainty.identity == threaded.draw.identity
        t, s = ts_propagate(tf), ts_propagate(sf)
        for q in _TS_EXACT_FIELDS
            @test getproperty(t, q) == getproperty(s, q)
        end
        @test [r.intervals for r in t.stats] == [r.intervals for r in s.stats]
        # An independent oracle: serial and concurrent solves share `_map_tasks`, so a
        # result order or sample mix-up common to both only shows against a scalar fiber
        # authored from sample i alone. Tolerances are the retained MCM projection pins.
        for i in eachindex(values)
            sample = scalarize(tf, i)
            @test sample.sample_index == i
            @test sample.cross_section.ellipticity_axis_ratio == 1.02 + values[i] / 1000
            reference = solve(PropagationProblem(physical_model(values[i]), 1550e-9;
                                                 quantities = TS_QUANTITIES);
                              budgets = TS_BUDGET)
            selected = scalarize(t, i)
            @test maximum(abs, selected.J - reference.J) < TEST_ARB_1em8
            @test selected.phase ≈ reference.phase rtol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "rotator-chain fibers solved on tasks equal serial (T-GUARDRAIL)" begin
    # Catches a race on the cross section every task shares, or any result that depends
    # on how the realizations are scheduled.
    threaded = ts_rotator_chain_dgds(; threaded = true)
    serial = ts_rotator_chain_dgds(; threaded = false)
    @test all(>(0), serial)     # every slot was filled
    @test threaded == serial
end

# The child process loads Bifrost from the same environment as this one, so pass the active
# project through. It starts without waiting, so the 1- and 4-thread children run at once.
function _ts_start_driver(nthreads, out)
    script = joinpath(@__DIR__, "thread_safety_outputs.jl")
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --threads=$nthreads
           $script $out`
    cmd = addenv(cmd, "JULIA_NUM_THREADS" => nothing)
    stdout_path = out * ".stdout"
    proc = run(pipeline(ignorestatus(cmd); stdout = stdout_path, stderr = stderr);
               wait = false)
    return (; proc, stdout_path)
end

function _ts_finish_driver(started)
    wait(started.proc)
    return (; code = started.proc.exitcode, stdout = read(started.stdout_path, String))
end

@testset "outputs are bit-identical at 1 and 4 threads (T-GUARDRAIL)" begin
    mktempdir() do dir
        started = Dict(n => _ts_start_driver(n, joinpath(dir, "out$n.txt")) for n in (1, 4))
        runs = Dict(n => _ts_finish_driver(s) for (n, s) in started)
        for n in (1, 4)
            @test runs[n].code == 0
            # The child really ran with the requested thread count.
            @test occursin("nthreads=$n\n", runs[n].stdout)
        end
        if all(r -> r.code == 0, values(runs))
            a, b = (readlines(joinpath(dir, "out$n.txt")) for n in (1, 4))
            @test !isempty(a)
            @test a == b
            for lines in (a, b)
                threaded = [l[3:end] for l in lines if startswith(l, "T ")]
                serial = [l[3:end] for l in lines if startswith(l, "S ")]
                @test !isempty(threaded)
                @test threaded == serial
            end
        end
    end
end

# --- coverage guard -----------------------------------------------------------------------
# Every concurrency primitive under src/, ext/ and publications/, as `(file, enclosing
# function, primitive)`. A new site fails the last testset until it is added to
# `TS_COVERAGE` together with a testset in this file that exercises it.
const TS_PRIMITIVES = [
    "@spawn" => r"@spawn\b", "@threads" => r"@threads\b", "@async" => r"@async\b",
    "Channel" => r"\bChannel\b", "ReentrantLock" => r"\bReentrantLock\b",
    "SpinLock" => r"\bSpinLock\b", "Atomic" => r"\bAtomic\b", "@lock" => r"@lock\b",
    "waitall" => r"\bwaitall\b", "@sync" => r"@sync\b",
]

const TS_COVERAGE = Dict(
    ("src/geometry/path-geometry.jl", "_RowTable", "Atomic") =>
        ["concurrent solve(model; uncertainty) equals serial (T-GUARDRAIL)",
         "outputs are bit-identical at 1 and 4 threads (T-GUARDRAIL)"],
    ("src/fiber/results.jl", "_map_tasks", "@spawn") =>
        ["concurrent solve(model; uncertainty) equals serial (T-GUARDRAIL)",
         "outputs are bit-identical at 1 and 4 threads (T-GUARDRAIL)"],
    ("src/fiber/results.jl", "_map_tasks", "waitall") =>
        ["concurrent solve(model; uncertainty) equals serial (T-GUARDRAIL)",
         "outputs are bit-identical at 1 and 4 threads (T-GUARDRAIL)"],
)

# Code lines only (comments and docstrings dropped), each with its enclosing function.
function ts_concurrency_sites(file, text)
    sites = Set{Tuple{String,String,String}}()
    current = "<toplevel>"
    in_doc = false
    for line in split(text, '\n')
        if count("\"\"\"", line) % 2 == 1
            in_doc = !in_doc
            continue
        end
        in_doc && continue
        code = replace(line, r"#.*$" => "")
        m = match(r"^\s*(?:function|macro)\s+([^\s(]+)", code)
        m === nothing && (m = match(r"^([A-Za-z_]\w*[!?]?)\([^)]*\)\s*=[^=]", code))
        m !== nothing && (current = String(m.captures[1]))
        for (name, pattern) in TS_PRIMITIVES
            occursin(pattern, code) && push!(sites, (file, current, name))
        end
    end
    return sites
end

function ts_scan_package()
    root = normpath(joinpath(@__DIR__, ".."))
    sites = Set{Tuple{String,String,String}}()
    for dir in ("src", "ext", "publications"),
            (path, _, files) in walkdir(joinpath(root, dir))
        for f in filter(endswith(".jl"), files)
            full = joinpath(path, f)
            union!(sites, ts_concurrency_sites(relpath(full, root), read(full, String)))
        end
    end
    return sites
end

@testset "coverage guard detects a new concurrency site (T-GUARDRAIL)" begin
    # Prove the detector detects: a synthetic file with a spawn in a new function, a
    # docstring and comment mentioning primitives (which must not count), and a lock.
    text = """
    \"\"\"
        docs mention Channel and @spawn
    \"\"\"
    function dummy(xs)
        # @threads in a comment
        t = Threads.@spawn sum(xs)
        l = ReentrantLock()
        return fetch(t)
    end
    other(x) = @lock l x
    """
    @test ts_concurrency_sites("src/dummy.jl", text) == Set([
        ("src/dummy.jl", "dummy", "@spawn"), ("src/dummy.jl", "dummy", "ReentrantLock"),
        ("src/dummy.jl", "other", "@lock")])
    @test ts_concurrency_sites("a.jl", "f(x) = x + 1\n") == Set()
end

@testset "every concurrency site in the scanned folders is covered (T-GUARDRAIL)" begin
    found = ts_scan_package()
    @test !isempty(found)   # the scan itself works: `_map_tasks` must be seen
    @test found == Set(keys(TS_COVERAGE))
    titles = Set(m.captures[1] for m in eachmatch(r"@testset \"([^\"]+)\"",
                                                  read(@__FILE__, String)))
    for (site, covering) in TS_COVERAGE
        @test !isempty(covering)
        for title in covering
            @test title in titles
        end
    end
end
