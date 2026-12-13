module BuildCache

using SHA: sha256
using TOML

# Bump for changes to the record format or the meaning of a hit. Adding another
# notebook to the dependency declarations must leave the other records current.
const SCHEMA = 1
const ROOT = dirname(@__DIR__)
const STORE = joinpath(ROOT, ".build-cache")
const HEADLESS = "publications/tools/headless.jl"
const DOCS = ["docs/Project.toml", "Manifest.toml"]
const PLUTO = [DOCS; "docs/pluto-pages.jl"; HEADLESS]

digest(file) = bytes2hex(open(sha256, file))
hashes(root, files) = Dict(path => digest(joinpath(root, path)) for path in files)

function reason(root, record, inputs, outputs)
    isfile(record) || return "no record"
    saved = TOML.tryparsefile(record)
    saved isa AbstractDict || return "invalid record"
    get(saved, "schema", nothing) == SCHEMA || return "cache format changed"
    get(saved, "julia", "") == string(VERSION) || return "Julia version changed"
    before = get(saved, "inputs", nothing)
    before isa AbstractDict || return "invalid inputs"
    for key in sort!(collect(union(keys(inputs), keys(before))))
        get(before, key, nothing) == get(inputs, key, nothing) || return "$key changed"
    end
    products = get(saved, "outputs", nothing)
    products isa AbstractDict || return "invalid outputs"
    issetequal(keys(products), outputs) || return "output list changed"
    for path in outputs
        file = joinpath(root, path)
        isfile(file) && filesize(file) > 0 || return "$path missing"
        digest(file) == products[path] || return "$path changed"
    end
    return nothing
end

function save(root, record, inputs, outputs)
    for path in outputs
        file = joinpath(root, path)
        isfile(file) && filesize(file) > 0 ||
            throw(ArgumentError("build did not produce $path"))
    end
    data = Dict("schema" => SCHEMA, "julia" => string(VERSION), "inputs" => inputs,
                "outputs" => hashes(root, outputs))
    mktemp(mkpath(dirname(record))) do file, io
        TOML.print(io, data; sorted = true)
        close(io)
        Base.Filesystem.rename(file, record)
    end
end

progress(text) = (println(stderr, ":: ", text); flush(stderr))

function cached(f, name, inputs, outputs; reuse = true)
    record = joinpath(STORE, name * ".toml")
    before = inputs()
    why = reuse ? reason(ROOT, record, before, outputs()) : "forced"
    if isnothing(why)
        progress("$name cached")
        return
    end
    progress("$name rebuilding ($why)")
    start = time()
    timer = Timer(60; interval = 60) do _
        progress("$name still running ($(round(Int, time() - start)) s)")
    end
    try
        f()
    finally
        close(timer)
    end
    elapsed = time() - start
    before == inputs() || error("$name inputs changed during the build")
    save(ROOT, record, before, outputs())
    progress("$name done in $(round(elapsed; digits = 1)) s")
end

# Each set includes the lower layers its calculations call. Paper prose and the
# Python boundary play no part in a Julia notebook.
const CROSS = ["src/Bifrost.jl", "src/mcm-helpers.jl", "src/ensemble-lanes.jl",
               "src/utils", "src/material", "src/fiber-cross-section"]
const FIBER = [CROSS; "src/geometry"; "src/polarization"; "src/fiber/fiber-model.jl";
               "src/fiber/material-frame.jl"; "src/fiber/fiber-path.jl";
               "src/fiber/fiber-ensemble.jl"]
const SOLVE = [FIBER; "src/path-integral.jl"; "src/fiber/fiber-propagate.jl";
               "src/fiber/output-budget.jl"; "src/fiber/results.jl"]
const RAMAN = [FIBER; "src/nonlinear/nonlinear.jl"; "src/nonlinear/raman.jl"]
const RECIPES = "ext/PlotsRecipesExt.jl"
const ALL = [SOLVE; "src/nonlinear"; "src/fiber/adaptive-step-diagnostic.jl"; "ext"]

const WORKED = Dict(
    "doping-from-a-spec-sheet" => [CROSS; RECIPES],
    "raman-noise-coexistence" => [RAMAN; RECIPES],
    "paddle-polarization-control" => [SOLVE; RECIPES],
    "phase-and-polarization-drift" => [SOLVE; RECIPES],
    "macrobend-design-chart" => [SOLVE; RECIPES],
    "twist-calibration" => [SOLVE; RECIPES],
    "why-fiber-is-spun" => [SOLVE; RECIPES],
    "physics-demos" => [SOLVE; RAMAN; "ext"; "test/human/test_helper.jl"],
)

function julia_files(path)
    full = joinpath(ROOT, path)
    isdir(full) || return [path]
    return [relpath(joinpath(dir, file), ROOT)
            for (dir, _, names) in walkdir(full) for file in names
            if endswith(file, ".jl")]
end

function snapshot(layers, paths)
    sources = [file for layer in layers for file in julia_files(layer)]
    return hashes(ROOT, unique!([sources; "Project.toml"; paths]))
end

stem(path) = first(splitext(basename(path)))
worked(path) = snapshot(WORKED[stem(path)], [PLUTO; relpath(path, ROOT)])

# Helpers may include other helpers. The paper notebooks use literal include_module
# calls and their drawing modules use include.
function helpers(path)
    names = [m[1] for m in eachmatch(r"\binclude(?:_module)?\(\"([^\"]+\.jl)\"\)",
                                     read(path, String))]
    return [joinpath(dirname(path), name) for name in names]
end

function paper_inputs(dir, name)
    paper = relpath(dir, ROOT)
    source = joinpath(dir, "figures", name * ".jl")
    paths = [source]
    for path in paths
        for helper in helpers(path)
            helper in paths || push!(paths, helper)
        end
    end
    inputs = [relpath.(paths, ROOT); HEADLESS; joinpath(paper, "Project.toml");
              joinpath(paper, "Manifest.toml")]
    if basename(dir) == "2026_julia_release"
        layers = if name in ("smf28", "smf28_table")
            CROSS
        elseif name in ("route-frame", "connectors")
            FIBER
        elseif name in ("berry", "drift", "paddles", "spin-constant", "spin-bend",
                        "spin-pmd", "spin-sinusoidal", "spin-thermal")
            SOLVE
        else
            error("undeclared dependencies for $source")
        end
        data = joinpath(paper, "figures", "data")
        name == "berry" && push!(inputs, joinpath(data, "tomita1986-fig3.csv"))
        if name == "spin-pmd"
            folder = joinpath(data, "spin-pmd")
            csv = filter(endswith(".csv"), readdir(joinpath(ROOT, folder)))
            append!(inputs, joinpath.(folder, csv))
        end
    elseif basename(dir) == "demo" && name == "hello"
        layers = CROSS
    else
        error("undeclared dependencies for $source")
    end
    return snapshot(layers, inputs)
end

# The paper page embeds the notebook. Its prose is independent of the Pluto export.
function paper_notebook_inputs(dir, name)
    exporter = hashes(ROOT, [PLUTO; "docs/publication-notebooks.jl"])
    return merge(paper_inputs(dir, name), exporter)
end

# Read the same product lists that paper_inputs in the shell uses.
function products(dir)
    script = joinpath(ROOT, "publications", "tools", "notebook-products.sh")
    lines = readlines(`bash $script $dir`)
    result = Dict{String,Vector{String}}()
    for line in lines
        name, paths... = split(line, '\t')
        haskey(result, name) && error("duplicate notebook $name in $dir")
        isempty(paths) && error("no products for notebook $name in $dir")
        result[name] = joinpath.(relpath(dir, ROOT), "paper", paths)
    end
    return result
end

# An old file left behind by a notebook that stopped writing a product must never
# acquire the new input hashes. Only generated files declared by the paper move.
function generate(f, dir, name, outputs)
    record_file = record(dir, name)
    inputs = paper_inputs(dir, name)
    mktempdir(mkpath(dirname(record_file))) do backup
        moved = Pair{String,String}[]
        complete = false
        try
            for path in outputs
                file = joinpath(ROOT, path)
                isfile(file) || continue
                tmp = joinpath(backup, string(length(moved)))
                mv(file, tmp)
                push!(moved, tmp => file)
            end
            result = f()
            inputs == paper_inputs(dir, name) || error("$name inputs changed during run")
            save(ROOT, record_file, inputs, outputs)
            complete = true
            return result
        finally
            if !complete
                for (tmp, file) in moved
                    mv(tmp, file; force = true)
                end
            end
        end
    end
end

figure(dir, name) = joinpath("paper-figures", basename(dir), name)
record(dir, name) = joinpath(STORE, figure(dir, name) * ".toml")

end
