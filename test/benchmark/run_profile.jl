# Profile one case from the repository root.
#
#     julia --project=test/benchmark test/benchmark/run_profile.jl <case> [--jet]
#
# Prints a sampled profile bucketed two ways — WHERE (innermost Bifrost source file
# on the stack) and WHAT (arithmetic, dynamic dispatch, heap allocation, garbage
# collection) — and writes a PProf flame graph to out/<case>.pb.gz (view with
# `pprof -http=: out/<case>.pb.gz`, or `PProf.refresh(file = ...)`). `--jet` writes
# JET's `@report_opt` runtime-dispatch report for the case's solve call to
# out/<case>.jet.txt and prints its count.

include(joinpath(@__DIR__, "harness.jl"))

using JET
using Profile
using PProf

function source_layer(file)
    occursin("path-geometry-meta", file) && return "geometry: meta scan"
    occursin("path-geometry", file)      && return "geometry / frames"
    occursin("output-budget", file)     && return "budget refinement / snapshot"
    occursin("fiber-ensemble", file)     && return "ensemble stacking"
    occursin("fiber-path", file)         && return "generator assembly"
    occursin("step-index", file)         && return "cross-section optics"
    occursin("cross-section", file)      && return "cross-section optics"
    occursin("material", file)           && return "material"
    occursin("validation", file)         && return "range validation"
    occursin("path-integral", file)      && return "solver kernel + controller"
    occursin("mcm-helpers", file)        && return "MCM reducers"
    occursin("MonteCarloMeasurements", file) && return "Particles arithmetic"
    return nothing
end

function work_kind(fn)
    any(k -> occursin(k, fn), ("gc_mark", "gc_sweep", "sweep_", "jl_gc_collect",
                               "gc_try_setmark")) && return "GC: collection"
    any(k -> occursin(k, fn), ("jl_gc_pool_alloc", "jl_gc_alloc", "jl_gc_big_alloc",
                               "_new_array", "jl_alloc_genericmemory", "jl_genericmemory_",
                               "ijl_alloc_array", "jl_array_")) && return "heap allocation"
    any(k -> occursin(k, fn), ("jl_apply_generic", "jl_invoke", "jl_lookup_generic",
                               "jl_gf_invoke")) && return "dynamic dispatch"
    return nothing
end

# An idle worker thread contributes a sleeping stack to every sample.
is_idle(fn) = any(k -> occursin(k, fn), ("poptask", "task_get_next", "uv_cond_wait",
                                          "pthread_cond_wait"))

function split_samples(data)
    stacks = Vector{Vector{UInt64}}()
    acc = UInt64[]
    for ip in data
        if ip == 0
            isempty(acc) || push!(stacks, copy(acc))
            empty!(acc)
        else
            push!(acc, ip)
        end
    end
    return stacks
end

function bucket_report(data, lidict)
    frames(st) = Iterators.flatten(get(lidict, ip, []) for ip in st)
    stacks = filter(st -> !any(sf -> is_idle(string(sf.func)), frames(st)),
                    split_samples(data))
    n = length(stacks)
    where_ = Dict{String,Int}()
    what = Dict{String,Int}()
    for st in stacks
        layer = nothing
        kind = nothing
        for sf in frames(st)
            kind === nothing && (kind = work_kind(string(sf.func)))
            layer === nothing && (layer = source_layer(string(sf.file)))
            layer !== nothing && kind !== nothing && break
        end
        layer = something(layer, "<outside Bifrost>")
        kind = something(kind, "arithmetic / logic")
        where_[layer] = get(where_, layer, 0) + 1
        what[kind] = get(what, kind, 0) + 1
    end
    println("$n on-CPU samples")
    for (title, d) in (("WHERE — innermost Bifrost source layer", where_),
                       ("WHAT — what the CPU is doing", what))
        println("  ", title)
        for (k, v) in sort(collect(d); by = x -> -x[2])
            v / n < 0.004 && continue
            @printf("    %-36s %6.1f%%\n", k, 100v / n)
        end
    end
end

function main(args)
    isempty(args) && error("usage: run_profile.jl <case> [--jet]")
    name = args[1]
    i = findfirst(c -> c.name == name, bench_cases())
    i === nothing && error("no case named $name")
    case = bench_cases()[i]
    obj = case.setup()
    case.warmup === nothing ? case.solve(obj) : case.warmup()
    if case.realize !== nothing
        realization_s = @elapsed fiber = case.realize(obj)
        retained_s = @elapsed case.solve_retained(fiber)
        println("realization: ", realization_s, " s; retained propagation: ", retained_s, " s")
    end
    t = @elapsed case.solve(obj)
    reps = max(1, ceil(Int, 3.0 / t))
    Profile.clear()
    Profile.init(n = 10^8, delay = 1e-4)
    Profile.@profile for _ in 1:reps
        case.solve(obj)
    end
    data = Profile.fetch(include_meta = false)
    println("PROFILE ", name, " (", reps, " repetition(s), ", @sprintf("%.3f", t),
            " s each)")
    bucket_report(data, Profile.getdict(data))
    mkpath(OUT_DIR)
    out = joinpath(OUT_DIR, "new-$name.pb.gz")
    pprof(; out, web = false)
    println("flame graph: ", relpath(out, REPO_DIR))
    if "--jet" in args
        report = JET.report_opt(case.solve, (typeof(obj),); target_modules = (Bifrost,))
        jet_out = joinpath(OUT_DIR, "new-$name.jet.txt")
        open(io -> show(io, MIME"text/plain"(), report), jet_out, "w")
        println("JET @report_opt: ", length(JET.get_reports(report)),
                " runtime-dispatch site(s) in Bifrost; report: ",
                relpath(jet_out, REPO_DIR))
    end
end

main(ARGS)
