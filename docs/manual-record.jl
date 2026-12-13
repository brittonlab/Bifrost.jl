# What a manual in docs/build was built from, and whether it is stale.
#
# docs/make.jl writes the record, docs/build/manual-record.txt, as the last step of a
# build. Documenter empties docs/build as it starts, so a build that stops after that
# leaves none. publications/tools/render.sh reads it to decide whether to build the
# manual:
#
#   julia --startup-file=no docs/manual-record.jl stale   # prints why docs/build is
#                                                          # stale, or nothing
#
# test/test_manual_record.jl includes this file.

using SHA: sha256
using TOML

# The files the manual is built from, as git pathspecs from the repository root: what
# docs/make.jl, docs/pluto-pages.jl and docs/publication-pages.jl read. Git's ignore rules
# leave out what the build writes, docs/build and the pages it writes under docs/src. A
# paper's own text, publications/<paper>/paper/, is left out: the build reads its title,
# abstract, floats and \srctest marks, and a local preview tolerates those pages lagging.
const MANUAL_INPUTS = [
    ":(glob)Project.toml",  # Bifrost's project, the root of the docs workspace
    ":(glob)src/**",  # Bifrost's source, with the citation registry in src/utils
    ":(glob)ext/**",
    ":(glob)docs/**",  # the pages, the worked-example notebooks, and the build's scripts
    ":(glob)test/*.jl",  # the files a paper's Tests page cites
    ":(glob)test/human/test_helper.jl",  # docs/physics-demos.jl includes it
    "publications/2026_julia_release/paper/figures/fiber-workflow.tikz",
    "publications/2026_julia_release/paper/fonts.tex",
    "publications/tools/link-marks.tex",
    "publications/tools/link-anchors.py",
    ":(glob)publications/tools/headless.jl",  # every notebook includes it
    ":(glob)publications/*/Project.toml",  # each paper's environment
    ":(glob)publications/*/Manifest.toml",
    ":(glob)publications/*/docs-pages.toml",
    ":(glob)publications/*/figures/**",  # each paper's figure notebooks
]
# The workspace's manifest, which git ignores.
const MANUAL_INPUTS_IGNORED = ["Manifest.toml"]

const MANUAL_RECORD = "manual-record.txt"

"""
    manual_inputs(root) -> Vector{String}

Return the files, relative to the git repository `root`, that the manual is built from,
sorted: those `MANUAL_INPUTS` names that git tracks or does not ignore, and that exist.
"""
function manual_inputs(root)
    listed = readlines(`git -C $root ls-files --cached --others --exclude-standard --
                        $MANUAL_INPUTS`)
    sources = String[]
    for manifest in filter(endswith("/docs-pages.toml"), listed)
        isfile(joinpath(root, manifest)) || continue
        append!(sources, values(get(TOML.parsefile(joinpath(root, manifest)),
                                    "source_files", Dict())))
    end
    files = [listed; sources; MANUAL_INPUTS_IGNORED]
    return sort!(unique!(filter(file -> isfile(joinpath(root, file)), files)))
end

"""
    manual_record_write(build, root; served, started)

Write the record of the manual just built into `build` from the repository `root`: whether
it was built to be served, the time `started`, in seconds since the epoch, at which the
build began reading its inputs, and the files of `manual_inputs(root)`.
"""
function manual_record_write(build, root; served::Bool, started::Real)
    open(joinpath(build, MANUAL_RECORD), "w") do io
        println(io, "served ", served)
        println(io, "started ", Float64(started))
        for file in manual_inputs(root)
            println(io, bytes2hex(open(sha256, joinpath(root, file))), " ", file)
        end
    end
    return nothing
end

"""
    manual_stale(root, build) -> Union{String,Nothing}

Return why the manual in `build`, built from the repository `root`, is stale, or
`nothing` when it is current: it was built for local files, its record lists the files of
`manual_inputs(root)`, and none of them changed after the build began. A file added,
removed or renamed since the build makes it stale, as does one newer than its start.
"""
function manual_stale(root, build)
    record = joinpath(build, MANUAL_RECORD)
    isfile(record) || return "$(relpath(build, root)) holds no record of a finished build"
    lines = readlines(record)
    parse(Bool, last(split(lines[1]))) &&
        return "$(relpath(build, root)) was built to be served"
    started = parse(Float64, last(split(lines[2])))
    entries = split.(lines[3:end], ' '; limit = 2)
    all(e -> length(e) == 2 && length(first(e)) == 64, entries) ||
        return "manual record has no content hashes"
    digests = Dict(last(e) => first(e) for e in entries)
    recorded, current = last.(entries), manual_inputs(root)
    added = setdiff(current, recorded)
    isempty(added) || return "$(first(added)) is new since the last build"
    removed = setdiff(recorded, current)
    isempty(removed) || return "$(first(removed)) is gone since the last build"
    # A restored source file can predate the build even when its contents changed.
    changed = filter(current) do file
        path = joinpath(root, file)
        mtime(path) > started || bytes2hex(open(sha256, path)) != digests[file]
    end
    isempty(changed) && return nothing
    newest = argmax(file -> mtime(joinpath(root, file)), changed)
    others = length(changed) - 1
    return "$newest changed since the last build" *
           (others > 0 ? ", and $others other files" : "")
end

if abspath(PROGRAM_FILE) == @__FILE__
    ARGS == ["stale"] ||
        error("usage: julia docs/manual-record.jl stale; got arguments $ARGS")
    root = dirname(@__DIR__)
    reason = manual_stale(root, joinpath(root, "docs", "build"))
    reason === nothing || println(reason)
end
