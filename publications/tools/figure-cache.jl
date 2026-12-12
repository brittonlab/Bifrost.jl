# Check the whole paper in one Julia process. Only a cache miss starts another Julia
# process for a notebook.
include(joinpath(@__DIR__, "..", "..", "docs", "build-cache.jl"))
using .BuildCache: ROOT, cached, hashes, paper_inputs, products, record, reason, generate

function conversions(figures, force)
    script = joinpath(@__DIR__, "build-figures.sh")
    for file in readdir(figures; join = true)
        stem, ext = splitext(file)
        ext in (".tikz", ".svg") || continue
        ext == ".svg" && isfile(stem * ".tikz") && continue
        output = stem * (ext == ".tikz" ? ".svg" : ".pdf")
        files = [file, script, @__FILE__]
        ext == ".tikz" && push!(files, joinpath(@__DIR__, "link-marks.tex"))
        paths = relpath.(files, ROOT)
        name = joinpath("conversions", basename(dirname(dirname(figures))),
                        basename(output))
        cached(name, () -> hashes(ROOT, paths), () -> [relpath(output, ROOT)];
               reuse = !force) do
            run(`$script $figures --convert $(basename(file))`)
        end
    end
end

action, directory, args... = ARGS
dir = abspath(directory)
if action == "plan"
    for (name, outputs) in products(dir)
        why = reason(ROOT, record(dir, name), paper_inputs(dir, name), outputs)
        println(name, '\t', something(why, "cached"))
    end
elseif action == "build"
    name = only(args)
    generate(dir, name, products(dir)[name]) do
        source = joinpath(dir, "figures", name * ".jl")
        run(`$(Base.julia_cmd()) -t 1 $source`)
    end
elseif action == "convert"
    conversions(dir, args == ["--rebuild"])
else
    error("unknown figure cache action $action")
end
