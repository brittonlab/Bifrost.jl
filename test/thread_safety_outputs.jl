# Threaded workloads for test_thread_safety.jl, and the driver the thread-count invariance
# test runs in child processes at several `--threads` settings.
#
# Included by the test file for the workloads. Run as a script
# (`julia --threads=N thread_safety_outputs.jl OUT`) it executes every workload both on
# tasks and serially, and writes each output as exact bit patterns to OUT, one line per
# value: `T`/`S` (threaded/serial), a label, then the hex of `reinterpret(UInt64, x)`.
# Particles are flattened through `.particles` and complex values split into re/im, so two
# files are equal only if every output agrees to the last bit.
using Bifrost, LinearAlgebra
using MonteCarloMeasurements: Particles
using Random: Xoshiro
isdefined(@__MODULE__, :physical_draw) || include(joinpath(@__DIR__, "physical_fixture.jl"))

const TS_QUANTITIES = (:J, :J_dw, :dgd, :phase)
const TS_WAVELENGTHS = [1570e-9, 1500e-9, 1550e-9]
const TS_BUDGET = OutputBudgets(J = deg2rad(0.25), J_dw = 0.1e-15)

_ts_problem(fiber, λ) = PropagationProblem(fiber, λ; quantities = TS_QUANTITIES)

# One `solve(PropagationProblem)` per wavelength, on a task each or in a loop, over one
# shared fiber: the caller-side concurrency a user driving a wavelength sweep creates.
function ts_wavelength_runs(n, sinusoid; threaded)
    draw, values = physical_draw(n)
    fiber = solve(physical_model(values; sinusoid); uncertainty = draw)
    run(λ) = solve(_ts_problem(fiber, λ); budgets = TS_BUDGET)
    threaded || return (; fiber, draw, values, results = [run(λ) for λ in TS_WAVELENGTHS])
    tasks = [Threads.@spawn run(λ) for λ in TS_WAVELENGTHS]
    return (; fiber, draw, values, results = fetch.(tasks))
end

# `TS_NTASKS` concurrent `solve(model; uncertainty = draw)` calls on one shared model and
# draw, each of which spawns its own per-sample tasks in `_map_tasks`. Returns the
# fibers; `ts_propagate` turns them into comparable outputs.
const TS_NTASKS = 5
function ts_uncertainty_fibers(; threaded, n = 4)
    draw, values = physical_draw(n)
    model = physical_model(values)
    realize() = solve(model; uncertainty = draw)
    threaded || return (; draw, values, fibers = [realize() for _ in 1:TS_NTASKS])
    tasks = [Threads.@spawn realize() for _ in 1:TS_NTASKS]
    return (; draw, values, fibers = fetch.(tasks))
end

ts_propagate(fiber, λ = 1550e-9) = solve(_ts_problem(fiber, λ); budgets = TS_BUDGET)

# Rotator-chain fibers built and solved on tasks, as a caller might build an ensemble of
# them: `@sync` over chunks of realizations, a `@spawn` per chunk, each realization drawing
# its rotators from its own seeded stream and filling its own slot, every task sharing one
# cross section.
const TS_ROTATOR_REALIZATIONS = 6
function ts_rotator_chain_dgds(; threaded, n_chunks = 3)
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    spacing_m = 0.7
    length_m = 3.0
    dgd_s = zeros(TS_ROTATOR_REALIZATIONS)
    function realize(k)
        rng = Xoshiro(k)
        path = PathModel()
        position_m = 0.0
        for j in 1:floor(Int, length_m / spacing_m)
            straight!(path; length = j * spacing_m - position_m)
            rotator!(path, Canonical.rotator_random(rng))
            position_m = j * spacing_m
        end
        straight!(path; length = length_m - position_m)
        labframe!(path; point = (length_m, 0.0, 0.0))
        fiber = solve(FiberModel(path; cross_section, T_ref_K = 297.15))
        problem = PropagationProblem(fiber, 1550e-9; quantities = (:J, :J_dw))
        solution = solve(problem; budgets = TS_BUDGET)
        dgd_s[k] = dgd(solution.J, solution.J_dw)
    end
    if threaded
        chunk_size = cld(TS_ROTATOR_REALIZATIONS, n_chunks)
        @sync for realizations in Iterators.partition(1:TS_ROTATOR_REALIZATIONS, chunk_size)
            Threads.@spawn foreach(realize, realizations)
        end
    else
        foreach(realize, 1:TS_ROTATOR_REALIZATIONS)
    end
    return dgd_s
end

# --- exact-bit serialization -------------------------------------------------------------
_ts_hex(x::Float64) = string(reinterpret(UInt64, x); base = 16, pad = 16)

ts_emit!(lines, label, x::Float64) = push!(lines, string(label, " ", _ts_hex(x)))
ts_emit!(lines, label, x::Complex{Float64}) =
    (ts_emit!(lines, label * ".re", real(x)); ts_emit!(lines, label * ".im", imag(x)))
ts_emit!(lines, label, x::Particles) = ts_emit!(lines, label, x.particles)
ts_emit!(lines, label, x::Complex{<:Particles}) =
    (ts_emit!(lines, label * ".re", real(x)); ts_emit!(lines, label * ".im", imag(x)))
ts_emit!(lines, label, x::Integer) = push!(lines, string(label, " ", x))
function ts_emit!(lines, label, x::AbstractArray)
    for (i, v) in pairs(x)
        ts_emit!(lines, string(label, "[", join(Tuple(i), ","), "]"), v)
    end
end
function ts_emit!(lines, label, x)
    isstructtype(typeof(x)) || return push!(lines, string(label, " ", x))
    for f in fieldnames(typeof(x))
        ts_emit!(lines, string(label, ".", f), getfield(x, f))
    end
end

function ts_emit_result!(lines, label, r)
    for q in TS_QUANTITIES
        ts_emit!(lines, string(label, ".", q), getproperty(r, q))
    end
    ts_emit!(lines, label * ".lambda_m", r.lambda_m)
    for (k, run) in enumerate(r.stats)
        ts_emit!(lines, string(label, ".intervals", k), run.intervals)
    end
end

function ts_emit_fiber!(lines, label, fiber)
    ts_emit_result!(lines, label, ts_propagate(fiber))
    for i in 1:particle_count(fiber)
        ts_emit!(lines, string(label, ".axis_ratio", i),
                 scalarize(fiber, i).cross_section.ellipticity_axis_ratio)
    end
end

function ts_outputs(; threaded)
    lines = String[]
    for n in (1, 4), sinusoid in (false, true)
        run = ts_wavelength_runs(n, sinusoid; threaded)
        for (c, r) in pairs(run.results)
            ts_emit_result!(lines, "wavelength.n$n.sin$sinusoid.$c", r)
        end
    end
    run = ts_uncertainty_fibers(; threaded)
    for (k, fiber) in pairs(run.fibers)
        ts_emit_fiber!(lines, "uncertainty.$k", fiber)
    end
    ts_emit!(lines, "rotator_chain", ts_rotator_chain_dgds(; threaded))
    return lines
end

function ts_write_outputs(path)
    threaded = ts_outputs(; threaded = true)
    serial = ts_outputs(; threaded = false)
    open(path, "w") do io
        foreach(l -> println(io, "T ", l), threaded)
        foreach(l -> println(io, "S ", l), serial)
    end
    println("nthreads=", Threads.nthreads())
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: thread_safety_outputs.jl OUT")
    ts_write_outputs(ARGS[1])
end
