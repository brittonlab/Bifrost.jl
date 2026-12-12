# Timing, step-count gate and host fingerprint.

using CRC32c: crc32c
using Dates: Dates, DateTime, now
using Printf: @printf, @sprintf
using TOML
using LinearAlgebra
using SHA
using Pkg
BLAS.set_num_threads(1)

include(joinpath(@__DIR__, "cases.jl"))

const BENCH_DIR = @__DIR__
const REPO_DIR = normpath(joinpath(BENCH_DIR, "..", ".."))
const BENCH_PROJECT = Base.active_project()
const OUT_DIR = joinpath(BENCH_DIR, "out")
# History records kept in git (`history_record`): one file per local tier run on a clean
# tree. The full results of every run go to OUT_DIR.
const HISTORY_DIR = joinpath(BENCH_DIR, "history")
# A host whose floating-point rounding differs (the geometry's 3×3 products go
# through BLAS) keeps its own expectations, named by BIFROST_BENCH_EXPECTED_STEPS.
const EXPECTED_STEPS_FILE = get(ENV, "BIFROST_BENCH_EXPECTED_STEPS",
    joinpath(BENCH_DIR, "expected_steps.toml"))
# Expected bytes hold for the environment they were recorded in (`bytes_environment`);
# another environment keeps its own, named by BIFROST_BENCH_EXPECTED_BYTES.
const EXPECTED_BYTES_FILE = get(ENV, "BIFROST_BENCH_EXPECTED_BYTES",
    joinpath(BENCH_DIR, "expected_bytes.toml"))

# Sys.cpu_info names no model on aarch64 Linux; lscpu names each core type there.
function cpu_model()
    model = strip(Sys.cpu_info()[1].model)
    (model == "unknown" && Sys.which("lscpu") !== nothing) || return model
    names = [strip(split(l, ':'; limit = 2)[2]) for l in eachline(`lscpu`)
             if startswith(l, "Model name")]
    return isempty(names) ? model : join(unique(names), " + ")
end

function host_info()
    commit = readchomp(`git -C $REPO_DIR rev-parse --short=10 HEAD`)
    dirty = !isempty(readchomp(`git -C $REPO_DIR status --porcelain --untracked-files=no`))
    manifest = Base.project_file_manifest_path(BENCH_PROJECT)
    return Dict{String,Any}(
        "host" => get(ENV, "BIFROST_BENCH_HOST", gethostname()),
        "cpu" => cpu_model(),
        "cpu_threads" => Sys.CPU_THREADS,
        "arch" => string(Sys.ARCH),
        "julia" => string(VERSION),
        "threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "route" => "new",
        "manifest_sha256" => bytes2hex(sha256(read(manifest))),
        "fixture_sha256" => bytes2hex(sha256(read(joinpath(BENCH_DIR, "fixtures.jl")))),
        "physical_fixture_sha256" => bytes2hex(sha256(read(joinpath(BENCH_DIR, "physical_cases.jl")))),
        "packages" => Dict(info.name => string(info.version) for info in values(Pkg.dependencies())
                           if info.version !== nothing),
        "commit" => readchomp(`git -C $REPO_DIR rev-parse HEAD`),
        "dirty" => dirty,
        "date" => string(now()),
    )
end

# Every Float64 a Jones result carries, in a fixed order, for a bitwise digest.
_floats(z::Complex) = (_floats(real(z))..., _floats(imag(z))...)
_floats(x::Float64) = (x,)
_floats(x) = Tuple(x.particles)           # MonteCarloMeasurements.Particles
jones_floats(Js) = Float64[v for J in Js for z in J for v in _floats(z)]
digest(floats::Vector{Float64}) = string(crc32c(reinterpret(UInt8, floats)); base = 16,
                                         pad = 8)
jones_digest(Js) = digest(jones_floats(Js))

"The Jones matrices `jones_floats` flattened, for `nλ` wavelengths of `n` particles."
function jones_from_floats(floats, nλ, n)
    w = 2 * max(n, 1)                      # Float64s per entry
    entry(b) = n == 0 ? complex(floats[b + 1], floats[b + 2]) :
        complex(Particles(floats[b .+ (1:n)]), Particles(floats[b + n .+ (1:n)]))
    return [reshape([entry((i - 1) * 4w + (k - 1) * w) for k in 1:4], 2, 2) for i in 1:nλ]
end

"""
    measure(case, obj = case.setup(); budget_s = 5.0, max_samples = 5) -> (record, output)

Warm the case, then time `case.solve(obj)` up to `max_samples` times within
`budget_s`, keeping the fastest sample. `output` is that sample's solve output.
"""
function measure(case::BenchCase, obj = case.setup(); budget_s = 5.0, max_samples = 5)
    reference_output = nothing
    case.warmup === nothing ? case.solve(obj) : case.warmup()
    case.realize === nothing || case.solve(obj)
    best = nothing
    spent = 0.0
    wall_samples = Float64[]
    for _ in 1:max_samples
        GC.gc()
        t = @timed case.solve(obj)
        push!(wall_samples, t.time)
        reference_output === nothing ? (reference_output = t.value) :
            check_repeated_output(case.name, reference_output, t.value)
        (best === nothing || t.time < best.time) && (best = t)
        spent += t.time
        length(wall_samples) >= 3 && spent + t.time > budget_s && break
    end
    out = best.value
    lanes = max(case.n_particles, 1)
    steps = out.accepted + out.rejected
    L = case.length_m()
    record = Dict{String,Any}(
        "name" => case.name, "group" => string(case.group), "tier" => string(case.tier),
        "mode" => string(case.mode), "rtol" => case.rtol,
        "n_particles" => case.n_particles, "n_lambda" => case.n_lambda,
        "threads" => Threads.nthreads(), "procs" => 0, "length_m" => L,
        "wall_s" => best.time, "bytes" => best.bytes,
        "allocs" => Base.gc_alloc_count(best.gcstats), "gc_s" => best.gctime,
        "gc_pauses" => best.gcstats.pause, "gc_full_sweeps" => best.gcstats.full_sweep,
        "compile_s" => best.compile_time,
        "accepted" => out.accepted, "rejected" => out.rejected,
        "steps_per_m" => out.accepted / (case.n_lambda * L),
        "ns_per_lane_step" => 1e9 * best.time / (lanes * steps),
        "J_digest" => jones_digest(out.J),
    )
    record["route"] = "new"
    record["wall_samples_s"] = wall_samples
    record["timing_scope"] = "realization+propagation"
    if case.realize !== nothing
        attach_physical_record!(record, case, obj, out)
        realization = [@timed(case.realize(obj)) for _ in 1:3]
        fiber = first(realization).value
        case.solve_retained(fiber) # warm this exact retained-fiber call
        propagation = [@timed(case.solve_retained(fiber)) for _ in 1:3]
        foreach(t -> check_repeated_output(case.name, out, t.value), propagation)
        record["realization_wall_samples_s"] = [t.time for t in realization]
        record["retained_wall_samples_s"] = [t.time for t in propagation]
        record["realization_bytes"] = minimum(t.bytes for t in realization)
        record["retained_bytes"] = minimum(t.bytes for t in propagation)
    end
    return record, out
end

# Timed repeats must represent the same numerical workload. Compare after timing.
function check_repeated_output(name, reference, actual)
    for field in (:J, :accepted, :rejected, :J_dw, :dgd, :runs)
        hasproperty(reference, field) || continue
        isequal(getproperty(reference, field), getproperty(actual, field)) ||
            error("benchmark $name changed $field between identical repeated workloads")
    end
    return nothing
end

# A case pinned to a thread count runs in a fresh `julia -t k` process.
function measure_subprocess(case::BenchCase)
    tmp = tempname() * ".toml"
    script = joinpath(BENCH_DIR, "run_benchmarks.jl")
    cmd = `$(Base.julia_cmd()) -t $(case.threads) --project=$BENCH_PROJECT $script
           case $(case.name) --out $tmp`
    run(pipeline(cmd; stdout = devnull))
    rec = TOML.parsefile(tmp)["case"][1]
    rm(tmp)
    return rec
end

"""
    measure_processes(case) -> (record, floats)

Split `case.lambdas` into `case.procs` contiguous chunks and solve each in its own
single-thread `julia` (the `chunk` mode of run_benchmarks.jl), all warmed and then
started together, so each chunk has its own garbage collector. The wall time is
the slowest chunk's; `floats` are the Jones results in wavelength order.
"""
function measure_processes(case::BenchCase)
    λi = eachindex(case.lambdas)
    n, k = length(λi), case.procs
    k <= n || error("measure_processes: $(case.name) asks for $k processes for $n λ")
    # k contiguous chunks whose sizes differ by at most one
    chunks = [λi[div((j - 1) * n, k) + 1:div(j * n, k)] for j in 1:k]
    dir = mktempdir()
    script = joinpath(BENCH_DIR, "run_benchmarks.jl")
    setup_start = time()
    children = map(enumerate(chunks)) do (i, idx)
        cmd = `$(Base.julia_cmd()) -t 1 --project=$BENCH_PROJECT $script chunk $(case.name)
               $(first(idx)) $(last(idx)) $dir $i`
        run(pipeline(cmd; stdout = devnull); wait = false)
    end
    setup_s = 0.0
    trials = []
    for repeat in 1:3
        ready(i) = isfile(joinpath(dir, "ready$(repeat)-$i"))
        while !all(ready, eachindex(chunks))
            any(c -> process_exited(c) && !success(c), children) &&
                error("measure_processes: a chunk of $(case.name) failed")
            sleep(0.05)
        end
        repeat == 1 && (setup_s = time() - setup_start)
        touch(joinpath(dir, "go$repeat"))
        completed(i) = isfile(joinpath(dir, "complete$(repeat)-$i"))
        while !all(completed, eachindex(chunks))
            any(c -> process_exited(c) && !success(c), children) &&
                error("measure_processes: a complete chunk failed")
            sleep(0.05)
        end
        touch(joinpath(dir, "build$repeat"))
        built(i) = isfile(joinpath(dir, "built$(repeat)-$i"))
        while !all(built, eachindex(chunks))
            any(c -> process_exited(c) && !success(c), children) &&
                error("measure_processes: a retained chunk failed")
            sleep(0.05)
        end
        touch(joinpath(dir, "retained$repeat"))
        done(i) = isfile(joinpath(dir, "done$(repeat)-$i"))
        while !all(done, eachindex(chunks))
            any(c -> process_exited(c) && !success(c), children) &&
                error("measure_processes: a chunk of $(case.name) failed")
            sleep(0.05)
        end
        push!(trials, [TOML.parsefile(joinpath(dir, "out$(repeat)-$i.toml"))
                      for i in eachindex(chunks)])
    end
    for trial in trials[2:end], i in eachindex(chunks)
        for field in ("J_floats", "accepted", "rejected", "runs", "inputs")
            isequal(get(trial[i], field, nothing), get(trials[1][i], field, nothing)) ||
                error("benchmark $(case.name) chunk $i changed $field between trials")
        end
    end
    foreach(wait, children)
    all(success, children) || error("measure_processes: a chunk of $(case.name) failed")
    walls = [maximum(o["wall_s"] for o in trial) for trial in trials]
    outs = trials[argmin(walls)]
    rm(dir; recursive = true)
    floats = reduce(vcat, [Float64.(o["J_floats"]) for o in outs])
    wall = maximum(o["wall_s"] for o in outs)
    acc = sum(o["accepted"] for o in outs)
    rej = sum(o["rejected"] for o in outs)
    L = case.length_m()
    record = Dict{String,Any}(
        "name" => case.name, "group" => string(case.group), "tier" => string(case.tier),
        "mode" => string(case.mode), "rtol" => case.rtol,
        "n_particles" => case.n_particles, "n_lambda" => case.n_lambda,
        "threads" => 1, "procs" => length(chunks), "length_m" => L,
        "wall_s" => wall, "bytes" => sum(o["bytes"] for o in outs),
        "allocs" => sum(o["allocs"] for o in outs),
        "gc_s" => maximum(o["gc_s"] for o in outs),
        "gc_pauses" => sum(o["gc_pauses"] for o in outs),
        "gc_full_sweeps" => sum(o["gc_full_sweeps"] for o in outs),
        "compile_s" => maximum(o["compile_s"] for o in outs),
        "accepted" => acc, "rejected" => rej,
        "steps_per_m" => acc / (case.n_lambda * L),
        "ns_per_lane_step" => 1e9 * wall / (max(case.n_particles, 1) * (acc + rej)),
        "J_digest" => digest(floats),
    )
    record["route"] = "new"
    record["timing_scope"] = "warm-process-chunks:realization+propagation"
    record["process_setup_scope"] = "startup, sampling, compilation and exact warmup"
    record["process_setup_wall_s"] = setup_s
    record["J_floats"] = floats
    record["wavelengths_m"] = case.lambdas
    record["wall_samples_s"] = walls
    record["inputs"] = case.setup().values
    record["budgets"] = Dict("J_rad" => PHYSICAL_BUDGETS.J,
                              "J_dw_s" => PHYSICAL_BUDGETS.J_dw,
                              "dgd_s" => PHYSICAL_BUDGETS.J_dw)
    record["runs"] = reduce(vcat, [o["runs"] for o in outs])
    record["error_estimates"] = reduce(vcat, [o["error_estimates"] for o in outs])
    record["physical_lengths_m"] = outs[1]["physical_lengths_m"]
    record["fixture_version"] = "physical-v1"
    record["requested_quantities"] = outs[1]["requested_quantities"]
    record["realization_wall_samples_s"] =
        [maximum(o["realization_wall_s"] for o in trial) for trial in trials]
    record["retained_wall_samples_s"] =
        [maximum(o["retained_wall_s"] for o in trial) for trial in trials]
    record["realization_bytes"] = sum(o["realization_bytes"] for o in outs)
    record["retained_bytes"] = sum(o["retained_bytes"] for o in outs)
    all(o -> o["inputs"] == record["inputs"], outs) || error("worker draws differ")
    return record, floats
end

"The `chunk` mode: solve wavelengths `i0:i1` of `case` once its parent says go."
function run_chunk(case::BenchCase, i0::Int, i1::Int, dir::String, i::String)
    obj = case.setup()
    λs = case.lambdas[i0:i1]
    case.warmup === nothing ? case.solve_at(obj, λs) : case.warmup()
    case.solve_at(obj, λs) # exact workload warmup, outside every timed trial
    case.solve_retained_at(case.realize(obj), λs)
    for repeat in 1:3
        GC.gc()
        touch(joinpath(dir, "ready$(repeat)-$i"))
        while !isfile(joinpath(dir, "go$repeat"))
            sleep(0.005)
        end
        t = @timed case.solve_at(obj, λs)
        touch(joinpath(dir, "complete$(repeat)-$i"))
        while !isfile(joinpath(dir, "build$repeat"))
            sleep(0.005)
        end
        out = t.value
        record = Dict{String,Any}("wall_s" => t.time, "bytes" => t.bytes,
            "gc_s" => t.gctime, "allocs" => Base.gc_alloc_count(t.gcstats),
            "gc_pauses" => t.gcstats.pause, "gc_full_sweeps" => t.gcstats.full_sweep,
            "compile_s" => t.compile_time,
            "accepted" => out.accepted, "rejected" => out.rejected,
            "J_floats" => jones_floats(out.J))
        build = @timed case.realize(obj)
        touch(joinpath(dir, "built$(repeat)-$i"))
        while !isfile(joinpath(dir, "retained$repeat"))
            sleep(0.005)
        end
        retained = @timed case.solve_retained_at(build.value, λs)
        check_repeated_output(case.name, out, retained.value)
        record["realization_wall_s"] = build.time
        record["realization_bytes"] = build.bytes
        record["retained_wall_s"] = retained.time
        record["retained_bytes"] = retained.bytes
        attach_physical_record!(record, case, obj, out)
        open(io -> TOML.print(io, record; sorted = true),
             joinpath(dir, "out$(repeat)-$i.toml"), "w")
        touch(joinpath(dir, "done$(repeat)-$i"))
    end
end

"The column names over `print_record`'s rows."
print_header() =
    @printf("%-28s %4s %3s %9s %8s %9s %9s %11s %9s %8s %8s %12s  %s\n", "case", "mode",
            "λ", "particles", "parallel", "wall (s)", "MiB", "allocations", "accepted",
            "rejected", "steps/m", "ns/lane-step", "J digest")

function print_record(r)
    if r["group"] == "X"
        @printf("%-28s %4s %3s %9s %8s %9.2f\n", r["name"], "", "", "", "", r["wall_s"])
        flush(stdout)
        return
    end
    @printf("%-28s %4s %3d %9d %8s %9.3f %9.1f %11d ", r["name"],
            r["mode"] == "jones" ? "J" : "J+G", r["n_lambda"], r["n_particles"],
            parallelism(r), r["wall_s"], r["bytes"] / 2^20, r["allocs"])
    @printf("%9d %8d %8.1f %12.0f  %s\n", r["accepted"], r["rejected"],
            r["steps_per_m"], r["ns_per_lane_step"], r["J_digest"])
    flush(stdout)
end

# ----------------------------
# Step-count gate
# ----------------------------

read_expected_steps() =
    isfile(EXPECTED_STEPS_FILE) ? TOML.parsefile(EXPECTED_STEPS_FILE) : Dict{String,Any}()

# A case's family: its name without a `.tk` or `.pk` parallelism suffix. Threads and
# processes never change the step sequence, so one expectation serves the family.
family(name::AbstractString) = replace(name, r"\.[tp]\d+$" => "")

# The step gate's tolerance on a case's total steps (accepted + rejected), set by decision.
# Arbitrary: small deliberate numerical changes, measured at 0.2–0.4 %, pass, and a change
# of a few percent in the solver's work fails. One step is always allowed, for the cases
# with tens of steps.
const STEP_TOLERANCE = 0.02

"""
    step_gate(records, expected) -> (; failures, drifts)

Each case's step counts against `expected`, one line per mismatch: `failures` beyond
[`STEP_TOLERANCE`](@ref) of the total (or with no expectation at all), `drifts` within it.
"""
function step_gate(records, expected)
    failures, drifts = String[], String[]
    for r in records
        r["group"] == "X" && continue
        e = get(expected, family(r["name"]), nothing)
        if e === nothing
            push!(failures,
                  "$(r["name"]): no expected step count — record one deliberately")
            continue
        end
        (e["accepted"], e["rejected"]) == (r["accepted"], r["rejected"]) && continue
        n, n0 = r["accepted"] + r["rejected"], e["accepted"] + e["rejected"]
        line = @sprintf("%s: steps %d/%d, expected %d/%d (%+.2f %%)", r["name"],
                        r["accepted"], r["rejected"], e["accepted"], e["rejected"],
                        100 * (n - n0) / n0)
        push!(abs(n - n0) <= max(1, STEP_TOLERANCE * n0) ? drifts : failures, line)
    end
    return (; failures, drifts)
end

function write_expected_steps(host, records)
    expected = read_expected_steps()
    for r in records
        r["group"] == "X" && continue
        expected[family(r["name"])] =
            Dict("accepted" => r["accepted"], "rejected" => r["rejected"])
    end
    open(EXPECTED_STEPS_FILE, "w") do io
        println(io, "# Accepted/rejected adaptive steps per harness case family. The step ",
                "gate allows a")
        println(io, "# case's total to move by STEP_TOLERANCE (harness.jl). Rewrite ",
                "deliberately with")
        println(io, "# `run_benchmarks.jl record-steps <tier>` and state the reason in ",
                "the commit.")
        println(io)
        TOML.print(io, expected; sorted = true)
    end
    return EXPECTED_STEPS_FILE
end

# ----------------------------
# Bytes gate
# ----------------------------

read_expected_bytes() =
    isfile(EXPECTED_BYTES_FILE) ? TOML.parsefile(EXPECTED_BYTES_FILE) : Dict{String,Any}()

# Besides the code, a case's bytes depend on the Julia version, the package versions and
# the thread count.
bytes_environment(host) =
    Dict{String,Any}(k => host[k] for k in ("julia", "manifest_sha256", "threads"))

# The bytes gate's tolerance on the bytes a case's fastest timed solve allocates, set by
# decision. Arbitrary: identical solves repeat their bytes within 0.2 % across processes
# (six cases on a 20-thread Cortex-X925 host).
const BYTES_TOLERANCE = 0.02

"""
    bytes_gate(records, expected, host) -> (; failures, skipped)

Check each case's allocated bytes against `expected`. `failures` holds one line per case
beyond [`BYTES_TOLERANCE`](@ref) or with no expectation at all. `skipped` says why no case
was gated, because `expected` is empty or was recorded in another
[`bytes_environment`](@ref) than `host`'s, and is `nothing` when the cases were gated.
"""
function bytes_gate(records, expected, host)
    failures = String[]
    isempty(expected) &&
        return (; failures, skipped = "no " * relpath(EXPECTED_BYTES_FILE, REPO_DIR))
    env = bytes_environment(host)
    differ = sort!([k for k in keys(env) if expected["environment"][k] != env[k]])
    isempty(differ) ||
        return (; failures, skipped = "expected bytes were recorded with a different " *
                                      join(differ, ", "))
    for r in records
        r["group"] == "X" && continue
        b0 = get(expected["bytes"], r["name"], nothing)
        if b0 === nothing
            push!(failures, "$(r["name"]): no expected bytes — record them deliberately")
            continue
        end
        abs(r["bytes"] - b0) <= BYTES_TOLERANCE * b0 && continue
        push!(failures, @sprintf("%s: %.2f MiB, expected %.2f MiB (%+.2f %%)", r["name"],
                                 r["bytes"] / 2^20, b0 / 2^20,
                                 100 * (r["bytes"] - b0) / b0))
    end
    return (; failures, skipped = nothing)
end

# Cases recorded in another environment are dropped, so the file never mixes two.
function write_expected_bytes(host, records)
    expected = read_expected_bytes()
    env = bytes_environment(host)
    bytes = if isempty(expected) || expected["environment"] == env
        get(expected, "bytes", Dict{String,Any}())
    else
        println("dropped the expected bytes of ", length(expected["bytes"]),
                " cases recorded in another environment")
        Dict{String,Any}()
    end
    for r in records
        r["group"] == "X" && continue
        bytes[r["name"]] = r["bytes"]
    end
    open(EXPECTED_BYTES_FILE, "w") do io
        println(io, "# Bytes allocated by each harness case's fastest timed solve, in ",
                "the environment")
        println(io, "# below. The bytes gate allows each to move by BYTES_TOLERANCE ",
                "(harness.jl). Rewrite")
        println(io, "# deliberately with `run_benchmarks.jl record-bytes <tier>` and ",
                "state the reason in")
        println(io, "# the commit.")
        println(io)
        TOML.print(io, Dict("environment" => env, "bytes" => bytes); sorted = true)
    end
    return EXPECTED_BYTES_FILE
end

"`k t` for a run on `k` threads, `k p` for one split over `k` processes."
parallelism(r) = get(r, "procs", 0) > 0 ? "$(r["procs"]) p" : "$(r["threads"]) t"

"""
    parallel_efficiency(records) -> Vector{NamedTuple}

Efficiency `t₁ / (k·tₖ)` of each P-group record against the 1-thread run of its
family (the case name without its `.tk` or `.pk` suffix).
"""
function parallel_efficiency(records)
    p = filter(r -> r["group"] == "P", records)
    rows = NamedTuple{(:family, :how, :k, :efficiency),Tuple{String,String,Int,Float64}}[]
    for r in p
        f = family(r["name"])
        i1 = findfirst(q -> family(q["name"]) == f && endswith(q["name"], ".t1"), p)
        i1 === nothing && continue
        procs = get(r, "procs", 0)
        k = procs > 0 ? procs : r["threads"]
        push!(rows, (; family = f, how = procs > 0 ? "processes" : "threads", k,
                     efficiency = p[i1]["wall_s"] / (k * r["wall_s"])))
    end
    return rows
end

"""
    record_skip_reason(host, args) -> Union{Nothing,String}

Why a tier run on `host` stays out of `history/`, or `nothing` when it is recorded. CI
runs are not recorded (hosted runners change between runs), nor runs with uncommitted
changes (the record could not name the code it measured), nor runs given `--no-record`.
"""
function record_skip_reason(host, args)
    get(ENV, "CI", "") == "true" && return "a CI run"
    host["dirty"] && return "uncommitted changes"
    "--no-record" in args && return "--no-record"
    return nothing
end

"""
    write_results(host, records, tier; recorded) -> path

Write a tier's full results to `out/<host>-<commit>-<route>-<tier>.toml`. When
`recorded`, also write their history records ([`history_record`](@ref)) to
`history/<host>/<time>-<commit>-<route>-<tier>.toml` and return that path; otherwise
return the `out/` path.
"""
function write_results(host, records, tier; recorded::Bool)
    tag = host["commit"] * (host["dirty"] ? "-dirty" : "")
    out = joinpath(OUT_DIR, "$(host["host"])-$tag-$(host["route"])-$tier.toml")
    write_records(out, host, records)
    recorded || return out
    stamp = Dates.format(DateTime(host["date"]), "yyyy-mm-ddTHHMMSS")
    path = joinpath(HISTORY_DIR, host["host"],
                    "$stamp-$(host["commit"])-$(host["route"])-$tier.toml")
    write_records(path, host, map(history_record, records))
    return path
end

function write_records(path, host, records)
    mkpath(dirname(path))
    open(io -> TOML.print(io, Dict("host" => host, "case" => records); sorted = true),
         path, "w")
end

# What a history record keeps of a case: enough to detect a regression in its time,
# memory or work, and to refuse a comparison between different workloads.
const HISTORY_FIELDS = (
    "name", "group", "tier", "mode", "rtol", "n_particles", "n_lambda", "threads",
    "procs", "length_m", "fixture", "fixture_version", "budgets", "requested_quantities",
    "timing_scope", "wall_s", "wall_samples_s", "realization_wall_samples_s",
    "retained_wall_samples_s", "process_setup_wall_s", "bytes", "allocs", "gc_s",
    "gc_pauses", "gc_full_sweeps", "compile_s", "realization_bytes", "retained_bytes",
    "accepted", "rejected", "steps_per_m", "ns_per_lane_step", "J_digest", "J_dw_digest",
    "workload_digest", "audit")

# Each audited error and the budget it is checked against.
const AUDIT_ERRORS = ("sop_error_deg" => "budget_deg", "J_dw_error_s" => "J_dw_budget_s",
                      "dgd_error_s" => "dgd_budget_s")

"""
    history_record(r) -> Dict

Return the fields of the case record `r` that `history/` keeps, [`HISTORY_FIELDS`](@ref),
with its arrays reduced to digests: `J_floats` to `J_digest`, `J_dw_floats` to
`J_dw_digest`, and the drawn inputs, physical lengths and wavelengths to
`workload_digest`. The audit keeps, for each error, the row with the largest error
relative to its budget. A history record is returned unchanged, so `compare` reads full
results and history records alike.
"""
function history_record(r)
    h = Dict{String,Any}(k => r[k] for k in HISTORY_FIELDS if haskey(r, k))
    haskey(r, "J_floats") && set_digest!(h, "J_digest", digest(Float64.(r["J_floats"])))
    haskey(r, "J_dw_floats") &&
        set_digest!(h, "J_dw_digest", digest(Float64.(r["J_dw_floats"])))
    haskey(r, "inputs") && set_digest!(h, "workload_digest", workload_digest(r))
    haskey(r, "audit") && (h["audit"] = audit_extremes(r["audit"]))
    return h
end

function set_digest!(h, key, value)
    get(h, key, value) == value ||
        error("history_record: case $(h["name"]) has $key $(h[key]), but its arrays ",
              "digest to $value")
    h[key] = value
end

"""
    workload_digest(r) -> String

Return the digest of the physical workload of the case record `r`: every lane's drawn
inputs in input-name order, every lane's physical length, and the wavelengths.
"""
function workload_digest(r)
    inputs = r["inputs"]
    floats = Float64[x for name in sort!(collect(keys(inputs)); by = string)
                     for x in inputs[name]]
    append!(floats, r["physical_lengths_m"], r["wavelengths_m"])
    return digest(floats)
end

# The rows `compare` decides on. A row over budget or with a non-finite error ranks
# above every row within budget.
function audit_extremes(rows)
    keep = Int[]
    for (error, budget) in AUDIT_ERRORS
        audited = findall(row -> haskey(row, error), rows)
        isempty(audited) && continue
        push!(keep, audited[argmax([rows[i][error] / rows[i][budget] for i in audited])])
    end
    return rows[sort!(unique(keep))]
end

"""
    history_rows(; host = nothing) -> Vector{NamedTuple}

One row per case per recorded run under `history/` (one host's, or every host's),
oldest first: `host`, `date`, `commit`, `tier`, `case`, `mode`, `n_lambda`,
`n_particles`, `parallel`, `wall_s`, `ns_per_lane_step`, `accepted`, `rejected`,
`bytes`, `gc_pauses`, `J_digest`. A field a case does not carry (the X group's steps) is
`missing`.
"""
function history_rows(; host = nothing)
    isdir(HISTORY_DIR) ||
        error("history: no records yet in ", relpath(HISTORY_DIR, REPO_DIR))
    hosts = host === nothing ? sort(readdir(HISTORY_DIR)) : [host]
    rows = NamedTuple[]
    for h in hosts
        dir = joinpath(HISTORY_DIR, h)
        isdir(dir) || error("history: no records for host $h")
        for f in sort(filter(endswith(".toml"), readdir(dir)))
            data = TOML.parsefile(joinpath(dir, f))
            info = data["host"]
            tier = last(split(splitext(f)[1], '-'))
            for r in data["case"]
                push!(rows, (; host = h, date = DateTime(info["date"]),
                             commit = info["commit"], tier, case = r["name"],
                             mode = get(r, "mode", missing),
                             n_lambda = get(r, "n_lambda", missing),
                             n_particles = get(r, "n_particles", missing),
                             parallel = haskey(r, "threads") ? parallelism(r) : missing,
                             wall_s = get(r, "wall_s", missing),
                             ns_per_lane_step = get(r, "ns_per_lane_step", missing),
                             accepted = get(r, "accepted", missing),
                             rejected = get(r, "rejected", missing),
                             bytes = get(r, "bytes", missing),
                             gc_pauses = get(r, "gc_pauses", missing),
                             J_digest = get(r, "J_digest", missing)))
            end
        end
    end
    return sort!(rows; by = r -> r.date)
end

function attach_physical_record!(record, case, fixture, out)
    fiber = case.realize(fixture)
    n = particle_count(fiber)
    record["physical_lengths_m"] = n === nothing ? [fiber.s_end - fiber.s_start] :
        [f.s_end - f.s_start for f in getfield(fiber, :_samples)]
    record["inputs"] = fixture.values
    record["fixture_version"] = "physical-v1"
    record["sampling_seed"] = PHYSICAL_SEED
    record["wavelengths_m"] = unique([run["lambda_m"] for run in out.runs])
    record["J_floats"] = jones_floats(out.J)
    if out.J_dw !== nothing
        record["J_dw_floats"] = jones_floats(out.J_dw)
        record["dgd_values_s"] = [n === nothing ? [value] : collect(value.particles)
                                  for value in out.dgd]
    end
    record["sampling_scope"] = "ParticleGroup draw before timing; exact values retained"
    record["compilation_scope"] = "warmup before timing"
    record["assembly_scope"] = "included in propagation and complete timings"
    record["budgets"] = Dict("J_rad" => PHYSICAL_BUDGETS.J,
                              "J_dw_s" => PHYSICAL_BUDGETS.J_dw,
                                  "dgd_s" => PHYSICAL_BUDGETS.J_dw)
    record["runs"] = out.runs
    record["error_estimates"] = out.errors
    record["requested_quantities"] = case.mode == :jones ? ["J"] : ["J", "J_dw", "dgd"]
    return record
end

function measure_latency()
    jl = Base.julia_cmd()
    nt = Threads.nthreads()
    script = "t = time(); using Bifrost, LinearAlgebra; " *
        "BLAS.set_num_threads(1); print(time() - t)"
    cmd = `$jl -t $nt --project=$BENCH_PROJECT --startup-file=no -e $script`
    using_s = parse(Float64, readchomp(cmd))
    # Author one model without realizing a nominal fiber through the case roster.
    # The first timed solve must still pay for its first realization.
    script = "using Bifrost, LinearAlgebra; BLAS.set_num_threads(1); t = time(); " *
        "include(" *
        repr(joinpath(BENCH_DIR, "cases.jl")) * "); " *
        "fixture = physical_fixture(first(bench_specs())); setup_s = time()-t; " *
        "t = time(); physical_outputs(physical_realize(fixture), wavelengths(1), " *
        "true); print(setup_s, \" \", time()-t)"
    cmd = `$jl -t $nt --project=$BENCH_PROJECT --startup-file=no -e $script`
    values = split(readchomp(cmd))
    setup_s, first_s = parse.(Float64, values)
    return [Dict{String,Any}("name" => "X.using", "group" => "X", "wall_s" => using_s,
                            "timing_scope" => "load Bifrost and set BLAS=1"),
            Dict{String,Any}("name" => "X.fixture_setup", "group" => "X",
                            "wall_s" => setup_s, "fixture" => "A.straight",
                            "timing_scope" => "load fixture code and author model"),
            Dict{String,Any}("name" => "X.first_solve", "group" => "X",
                            "wall_s" => first_s, "fixture" => "A.straight",
                            "timing_scope" => "first realization and propagation")]
end
