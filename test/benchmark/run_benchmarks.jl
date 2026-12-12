# Run the performance harness from the repository root.
#
#     julia --project=test/benchmark test/benchmark/run_benchmarks.jl <mode> [args]
#
# Modes (no mode runs `quick`):
#   quick | full | target   time a tier and exit 1 if a case's total steps move from
#                           expected_steps.toml beyond STEP_TOLERANCE, or its bytes
#                           from expected_bytes.toml beyond BYTES_TOLERANCE
#                           (harness.jl); the full results go to out/, and their history
#                           records (history_record, harness.jl) to history/<host>/
#                           (commit them), except for a CI run, a dirty tree, or
#                           --no-record
#   case <name> [--out f]   time one case in this process, on its own threads
#   chunk <name> <i0> <i1> <dir> <i>   internal: one process of a `procs` case
#   record-steps <tier>     time a tier and rewrite its expected step counts
#   record-steps case <names...>   the same for the named cases, each on the threads
#                           or processes it names
#   record-bytes <tier>     time a tier and rewrite its expected bytes
#   record-bytes case <names...>   the same for the named cases
#   compare <a> <b>         compare two results files, full or history: wall ratio
#   history <case> [host]   one case across the recorded runs, oldest first
#   table <file>            print a results file as a markdown table
#   acc [quick|full]        worst-case SOP error vs rtol and lane audits against an
#                           rtol = 1e-11 reference; reported, never gated
#   --help, -h              print this text
#
# Environment:
#   BIFROST_BENCH_HOST            the host name records are kept under (default: the
#                                 hostname)
#   BIFROST_BENCH_EXPECTED_STEPS  this host's own expected step counts (default:
#                                 expected_steps.toml)
#   BIFROST_BENCH_EXPECTED_BYTES  this environment's own expected bytes (default:
#                                 expected_bytes.toml)
#   CI=true                       a CI run: never recorded
#
# Case names and groups are in cases.jl; test/benchmark/README.md explains them.

# Before loading Bifrost, so help is immediate. It prints the comment above.
if any(in(("--help", "-h")), ARGS)
    for line in eachline(@__FILE__)
        startswith(line, "#") || break
        println(replace(line, r"^# ?" => ""))
    end
    exit(0)
end

include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "accuracy.jl"))

const TIERS = Dict("quick" => (:quick,), "full" => (:quick, :full), "target" => (:target,))

"Time `case` on the threads or processes it names, and audit its outputs."
function measure_case(case::BenchCase; dispatch = true)
    dispatch && case.threads > 0 && return measure_subprocess(case)
    if dispatch && case.procs > 0
        rec, floats = measure_processes(case)
        Js = jones_from_floats(floats, case.n_lambda, case.n_particles)
        rec["audit"] = physical_audit(case.setup(), Js, case.lambdas)
        return rec
    end
    obj = case.setup()
    rec, out = measure(case, obj)
    rec["audit"] = physical_audit(obj, out.J, wavelengths(case.n_lambda);
                                  Gs = out.J_dw, dgds = out.dgd)
    return rec
end

function run_tier(tier::String)
    host = host_info()
    println(tier, " tier on ", host["host"], ": ", host["cpu"], " (", host["cpu_threads"],
            " CPU threads), Julia ", host["julia"], " on ", host["threads"],
            " thread(s), commit ", host["commit"], host["dirty"] ? " (dirty)" : "")
    print_header()
    records = Dict{String,Any}[]
    for case in bench_cases()
        case.tier in TIERS[tier] || continue
        if max(case.threads, case.procs) > Sys.CPU_THREADS
            println("skip ", case.name, ": ", max(case.threads, case.procs), " > ",
                    Sys.CPU_THREADS, " CPU threads")
            continue
        end
        r = measure_case(case)
        print_record(r)
        push!(records, r)
        # Keep completed cases inspectable during long target/parallel measurements.
        write_results(host, records, tier * "-partial"; recorded = false)
    end
    if tier == "full"
        for r in measure_latency()
            print_record(r)
            push!(records, r)
        end
    end
    return host, records
end

function report(host, records, tier; skip_reason)
    expected = read_expected_steps()
    for e in parallel_efficiency(records)
        @printf("parallel efficiency, %-22s %2d %-9s %.2f\n", e.family, e.k, e.how,
                e.efficiency)
    end
    # Written before the gate decides the exit: a changed count is still this commit's
    # measurement.
    path = relpath(write_results(host, records, tier; recorded = skip_reason === nothing),
                   REPO_DIR)
    skip_reason === nothing ? println("recorded ", path) :
                              println("wrote ", path, " (not recorded: ", skip_reason, ")")
    # Reported, never gated: a timed solve that compiled had an incomplete warmup.
    for r in records
        get(r, "compile_s", 0.0) > 0 &&
            @printf("%s compiled for %.3f s inside its timed solve\n", r["name"],
                    r["compile_s"])
    end
    gate = step_gate(records, expected)
    bytes = bytes_gate(records, read_expected_bytes(), host)
    if !isempty(gate.drifts)
        @printf("\nstep counts moved within the %.0f %% tolerance; re-record them with ",
                100STEP_TOLERANCE)
        println("record-steps when the change is intended:")
        foreach(d -> println("  ", d), gate.drifts)
        # On GitHub Actions each also shows as a warning on the pull request.
        get(ENV, "GITHUB_ACTIONS", "") == "true" &&
            foreach(d -> println("::warning title=Step counts moved::", d), gate.drifts)
    end
    if !isempty(gate.failures)
        @printf("\nSTEP GATE FAILED: beyond the %.0f %% tolerance\n", 100STEP_TOLERANCE)
        foreach(f -> println("  ", f), gate.failures)
    end
    if !isempty(bytes.failures)
        @printf("\nBYTES GATE FAILED: beyond the %.0f %% tolerance\n", 100BYTES_TOLERANCE)
        foreach(f -> println("  ", f), bytes.failures)
    end
    bytes.skipped === nothing || println("\nbytes gate not run: ", bytes.skipped)
    isempty(gate.failures) && isempty(bytes.failures) || exit(1)
    n = count(r -> r["group"] != "X", records)
    println("step gate: ", n, " cases match",
            isempty(gate.drifts) ? "" : ", $(length(gate.drifts)) within tolerance")
    bytes.skipped === nothing &&
        @printf("bytes gate: %d cases within %.0f %%\n", n, 100BYTES_TOLERANCE)
end

# The modes that rewrite an expectation file, and its writer, called as
# `writer(host, records)`.
const RECORDERS = Dict("record-steps" => write_expected_steps,
                       "record-bytes" => write_expected_bytes)

function compare(a_path, b_path)
    left, right = TOML.parsefile(a_path), TOML.parsefile(b_path)
    a = Dict(r["name"] => history_record(r) for r in left["case"])
    b = Dict(r["name"] => history_record(r) for r in right["case"])
    @printf("%-32s %10s %10s %8s  %s\n", "case", "a wall", "b wall", "b/a", "comparison")
    for name in sort(collect(intersect(keys(a), keys(b))))
        ra, rb = a[name], b[name]
        if !haskey(ra, "wall_s") || !haskey(rb, "wall_s")
            println(name, ": untimed acceptance record; no timing ratio")
            continue
        end
        reasons = String[]
        for field in ("host", "cpu", "julia", "blas_threads", "packages",
                      "physical_fixture_sha256", "fixture_sha256")
            if !haskey(left["host"], field) || !haskey(right["host"], field)
                push!(reasons, "missing $field")
            elseif left["host"][field] != right["host"][field]
                push!(reasons, "different $field")
            end
        end
        for field in ("fixture_version", "workload_digest", "budgets",
                      "requested_quantities", "timing_scope", "n_particles", "n_lambda",
                      "threads", "procs")
            get(ra, field, nothing) == get(rb, field, nothing) ||
                push!(reasons, "different $field")
        end
        for (side, record) in (("a", ra), ("b", rb))
            haskey(record, "fixture_version") || push!(reasons, "$side lacks fixture identity")
            haskey(record, "budgets") || push!(reasons, "$side lacks accuracy requirement")
        end
        for (side, record) in (("a", ra), ("b", rb))
            audit = get(record, "audit", [])
            isempty(audit) && push!(reasons, "$side lacks an output audit")
            for row in audit
                isfinite(row["sop_error_deg"]) &&
                    row["sop_error_deg"] <= row["budget_deg"] ||
                    push!(reasons, "$side exceeds J accuracy requirement")
                if get(record, "mode", "") == "sensitivity"
                    for (error, budget) in (("J_dw_error_s", "J_dw_budget_s"),
                                            ("dgd_error_s", "dgd_budget_s"))
                        if !haskey(row, error) || !haskey(row, budget)
                            push!(reasons, "$side lacks $error audit")
                        elseif !isfinite(row[error]) || row[error] > row[budget]
                            push!(reasons, "$side exceeds $budget")
                        end
                    end
                end
            end
        end
        if isempty(reasons)
            @printf("%-32s %10.5f %10.5f %8.3f  matched\n", name, ra["wall_s"],
                    rb["wall_s"], rb["wall_s"] / ra["wall_s"])
        else
            @printf("%-32s %10.5f %10.5f %8s  %s\n", name, ra["wall_s"], rb["wall_s"],
                    "—", join(reasons, "; "))
        end
    end
end

function history(case_name, host)
    rows = filter(r -> r.case == case_name, history_rows(; host))
    isempty(rows) && error("history: no recorded run has case $case_name")
    show_value(x) = ismissing(x) ? "" : string(x)
    @printf("%-16s  %-12s  %-10s  %-6s  %10s  %12s  %9s  %9s  %9s  %8s  %s\n", "date",
            "host", "commit", "tier", "wall (s)", "ns/lane-step", "MiB", "GC pauses",
            "accepted", "rejected", "J")
    for r in rows
        ns = ismissing(r.ns_per_lane_step) ? "" : @sprintf("%.0f", r.ns_per_lane_step)
        mib = ismissing(r.bytes) ? "" : @sprintf("%.1f", r.bytes / 2^20)
        @printf("%-16s  %-12s  %-10s  %-6s  %10s  %12s  %9s  %9s  %9s  %8s  %s\n",
                Dates.format(r.date, "yyyy-mm-dd HH:MM"), r.host,
                r.commit, r.tier, show_value(r.wall_s), ns, mib,
                show_value(r.gc_pauses), show_value(r.accepted), show_value(r.rejected),
                show_value(r.J_digest))
    end
end

function table(path)
    data = TOML.parsefile(path)
    h = data["host"]
    println("`", h["commit"], h["dirty"] ? "` (dirty)" : "`", ", ", h["cpu"], ", Julia ",
            h["julia"], ", ", h["threads"], " thread(s) unless stated.\n")
    println("| case | mode | λ | particles | parallel | wall (s) | MiB | GC pauses | ",
            "accepted | rejected | steps/m | ns/lane-step |")
    println("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ",
            "---: |")
    for r in data["case"]
        if !haskey(r, "wall_s")
            println("| ", r["name"], " | ", r["mode"], " | ", r["n_lambda"], " | ",
                    r["n_particles"], " | ", parallelism(r), " | untimed | | | ",
                    r["accepted"], " | ", r["rejected"], " | | |")
            continue
        end
        if r["group"] == "X"
            @printf("| %s | | | | | %.2f | | | | | | |\n", r["name"], r["wall_s"])
            continue
        end
        @printf("| %s | %s | %d | %d | %s | %.3f | %.0f | %s | %d | %d | %.1f | %.0f |\n",
                r["name"], r["mode"] == "jones" ? "J" : "J+G", r["n_lambda"],
                r["n_particles"], parallelism(r), r["wall_s"], r["bytes"] / 2^20,
                get(r, "gc_pauses", ""), r["accepted"], r["rejected"], r["steps_per_m"],
                r["ns_per_lane_step"])
    end
end

function main(args)
    isempty(args) && (args = ["quick"])
    mode = args[1]
    if haskey(TIERS, mode)
        host, records = run_tier(mode)
        report(host, records, mode; skip_reason = record_skip_reason(host, args))
    elseif mode == "case"
        name = args[2]
        i = findfirst(c -> c.name == name, bench_cases())
        i === nothing && error("no case named $name")
        case = bench_cases()[i]
        case.procs == 0 ||
            error("case $name runs on $(case.procs) processes; time it with ",
                  "record-steps case $name")
        case.threads in (0, Threads.nthreads()) ||
            error("case $name runs on $(case.threads) threads; this process has ",
                  Threads.nthreads())
        r = measure_case(case; dispatch = false)
        print_header()
        print_record(r)
        out = "--out" in args ? args[findfirst(==("--out"), args) + 1] : nothing
        out === nothing ||
            open(io -> TOML.print(io, Dict("host" => host_info(), "case" => [r]); sorted = true), out, "w")
    elseif haskey(RECORDERS, mode) && args[2] == "case"
        records = Dict{String,Any}[]
        print_header()
        for name in args[3:end]
            i = findfirst(c -> c.name == name, bench_cases())
            i === nothing && error("no case named $name")
            r = measure_case(bench_cases()[i])
            print_record(r)
            push!(records, r)
        end
        println("rewrote ", relpath(RECORDERS[mode](host_info(), records), REPO_DIR))
    elseif haskey(RECORDERS, mode)
        host, records = run_tier(args[2])
        println("rewrote ", relpath(RECORDERS[mode](host, records), REPO_DIR))
        report(host, records, args[2]; skip_reason = mode)
    elseif mode == "chunk"
        i = findfirst(c -> c.name == args[2], bench_cases())
        i === nothing && error("no case named $(args[2])")
        run_chunk(bench_cases()[i], parse(Int, args[3]), parse(Int, args[4]), args[5],
                  args[6])
    elseif mode == "compare"
        compare(args[2], args[3])
    elseif mode == "history"
        history(args[2], length(args) > 2 ? args[3] : nothing)
    elseif mode == "acc"
        host = host_info()
        rows = physical_accuracy(length(args) > 1 ? args[2] : "quick")
        mkpath(OUT_DIR)
        tag = host["commit"] * (host["dirty"] ? "-dirty" : "")
        path = joinpath(OUT_DIR, "$(host["host"])-$tag-$(host["route"])-acc.toml")
        open(io -> TOML.print(io, Dict("host" => host, "acc" => rows); sorted = true),
             path, "w")
        println("wrote ", relpath(path, REPO_DIR))
    elseif mode == "table"
        table(args[2])
    else
        error("unknown mode $mode; see run_benchmarks.jl --help")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
