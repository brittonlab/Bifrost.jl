# Build the documentation website into docs/build, and publish it on request.
#
#   docs/render.sh [--publish | --fast] [--rebuild | --reuse-notebooks]
#
# Unchanged calculations are reused unless --rebuild is given. A publish runs
# docs/publish.sh, which calls the internal publish-build entry to link the PDFs.
#
# The build ends by writing docs/build/manual-record.txt, the files it was built from
# (docs/manual-record.jl), which a paper's render reads to decide whether to build again.
const BUILD_STARTED = time()  # before the build reads any of its inputs
include("manual-version.jl")
include("manual-record.jl")
include("publication-pdf.jl")

const REPO_ROOT = dirname(@__DIR__)
modes = intersect(ARGS, ["check", "fast", "publish", "publish-build"])
length(modes) <= 1 || error("docs/make.jl: conflicting build modes: $modes")
unknown = setdiff(ARGS, [modes; "reuse-notebooks"; "--rebuild"])
isempty(unknown) || error("docs/make.jl: unknown arguments $unknown")
"--rebuild" in ARGS && "reuse-notebooks" in ARGS &&
    error("give only one of --rebuild and --reuse-notebooks")
if "publish" in ARGS || "check" in ARGS
    flags = filter(==("--rebuild"), ARGS)
    "check" in ARGS && pushfirst!(flags, "--check-only")
    exit(run(ignorestatus(`bash $(joinpath(@__DIR__, "publish.sh")) $flags`)).exitcode)
end
const FAST = "fast" in ARGS
FAST && "--rebuild" in ARGS && error("--fast and --rebuild cannot be combined")
const BUILD_DIR = joinpath(@__DIR__, FAST ? "build-fast" : "build")
const PUBLISH = "publish-build" in ARGS
const REUSE_NOTEBOOKS = "--rebuild" ∉ ARGS
# A site that is served, published or built by CI, has pretty URLs and serves Pluto's
# frontend once; a local build opens from docs/build as files.
const SERVED = FAST || PUBLISH || get(ENV, "CI", "false") == "true"

println(stderr, ":: Loading Documenter and Bifrost")
using Documenter
using Documenter.Remotes: GitHub
using DocumenterCitations
using Bifrost

include("pluto-pages.jl")  # also keeps GR from opening a window for each figure
include("citation-style.jl")  # the `:bibkeys` citation style
include("example-cache.jl")
ExampleCache.REUSE[] = REUSE_NOTEBOOKS
include("example-figures.jl")
include("publication-pages.jl")  # the papers' pages and rendered figure notebooks

const MODULES = [
    Bifrost,
    Bifrost.Constants,
    Bifrost.Utils,
    Bifrost.MaterialProperties,
    Bifrost.PathGeometry,
    Bifrost.FiberCS,
    Bifrost.FiberPath,
    Bifrost.PathIntegral,
    Bifrost.PolarizationMath,
    Bifrost.PolarizationMath.Canonical,
    Bifrost.Nonlinear,
    Bifrost.Plots,
]

# Pluto pages, relative to docs/src. Documenter reads their Markdown beside them.
const NOTEBOOKS = [
    "worked-examples/paddle-polarization-control.jl",
    "worked-examples/doping-from-a-spec-sheet.jl",
    "worked-examples/phase-and-polarization-drift.jl",
    "worked-examples/twist-calibration.jl",
    "worked-examples/macrobend-design-chart.jl",
    "worked-examples/why-fiber-is-spun.jl",
    "worked-examples/raman-noise-coexistence.jl",
]

# Papers under publications/ whose pages the build writes.
const PUBLICATIONS = publication_papers(REPO_ROOT)

const REUSED_PDFS = Dict{String,String}()
if FAST
    for paper in PUBLICATIONS
        file = joinpath(REPO_ROOT, "publications", paper, "paper", "build", "main.pdf")
        if isfile(file)
            REUSED_PDFS[paper] = file
            BuildCache.progress("$paper: reusing existing paper PDF")
        else
            BuildCache.progress("$paper: no existing paper PDF; omitting its link")
        end
    end
end
const PUBLICATION_NAV = publication_pages(
    PUBLICATIONS; served = SERVED, published = PUBLISH,
    reused_pdfs = keys(REUSED_PDFS), reuse = REUSE_NOTEBOOKS)
const PAGES = [
    "Home" => "index.md",
    "Basic Usage" => "tutorials/basic-usage.md",
    "How-to guides" => [
        "Build a path" => "how-to/build-a-path.md",
        "Make inputs uncertain" => "how-to/make-inputs-uncertain.md",
        "Solve to a stated accuracy" => "how-to/solve-to-a-stated-accuracy.md",
        "Run on many threads" => "how-to/run-on-many-threads.md",
        "Compute polarization observables" =>
            "how-to/compute-polarization-observables.md",
        "Choose materials and a cross section" =>
            "how-to/choose-materials-and-a-cross-section.md",
        "Plot a fiber and a result" => "how-to/plot-a-fiber-and-a-result.md",
        "Compute nonlinear scattering" => "how-to/compute-nonlinear-scattering.md",
    ],
    "Worked examples" => [
        "Fiber paddles" => "worked-examples/paddle-polarization-control.md",
        "Doping from a spec sheet" => "worked-examples/doping-from-a-spec-sheet.md",
        "Drift with temperature" => "worked-examples/phase-and-polarization-drift.md",
        "Twist calibration" => "worked-examples/twist-calibration.md",
        "Coiling a fiber" => "worked-examples/macrobend-design-chart.md",
        "Why fiber is spun" => "worked-examples/why-fiber-is-spun.md",
        "Raman noise" => "worked-examples/raman-noise-coexistence.md",
    ],
    "Theory" => [
        "The propagation equation" => "propagation-equation.md",
        "Birefringence mechanisms" => "birefringence-mechanisms.md",
        "Frame and gauge" => "frame-and-gauge.md",
        "Path geometry" => "path-geometry.md",
        "Connectors" => "connectors.md",
        "Materials and the waveguide" => "materials-and-waveguide.md",
        "Observables" => "observables.md",
        "Polarization-resolved scattering" => "polarized-scattering.md",
        "Numerics" => "numerics.md",
    ],
    "Reference" => [
        "Regime of Operation" => "reference/regime-of-operation.md",
        "API" => [
            "Paths" => "api/path-geometry.md",
            "Fibers" => "api/fiber-path.md",
            "Propagation" => "api/path-integral.md",
            "Observables" => "api/observables.md",
            "Monte Carlo" => "api/utils.md",
            "Polarization" => "api/polarization-math.md",
            "Materials" => "api/material-properties.md",
            "Cross sections" => "api/fiber-cross-section.md",
            "Nonlinear scattering" => "api/nonlinear.md",
            "Plotting" => "api/plots.md",
            "Constants" => "api/constants.md",
        ],
        "Python" => "python.md",
        "Conventions" => "reference/conventions.md",
        "Glossary" => "reference/glossary.md",
        "Bibliography" => "reference/bibliography.md",
    ],
    "Publications" => ["Overview" => "publications/index.md", PUBLICATION_NAV...],
    "Developers" => [
        "Developing" => "developing.md",
        "The solve workflow" => "solve-workflow.md",
        "Internals linked from papers" => "paper-linked-internals.md",
    ],
]

const REFS_BIB = joinpath(@__DIR__, "..", "src", "utils", "refs.bib")
const REFS_ABBREVIATIONS =
    joinpath(@__DIR__, "..", "src", "utils", "refs_abbreviation.toml")

"""
    api_entry(object) -> Bool

Whether the docstring of `object` has an entry on an API page. A name that begins with an
underscore has none, with one exception: the docstring of a quantity and its derivative
sits on the private function that computes both, and is the only description of the two
public names.
"""
function api_entry(object)
    object isa Union{Function,Type,Module} || return true
    object isa Union && return true   # an alias such as TwistRate has no name of its own
    name = String(nameof(object))
    startswith(name, "_") || return true
    public = Symbol(name[2:end])
    mod = parentmodule(object)
    return isdefined(mod, public) && Base.isexported(mod, public) &&
           !haskey(Docs.meta(mod), Docs.Binding(mod, public))
end

"""
    built_lines(build, text) -> Vector{String}

Return the place, as `file:line`, of every line of a built page under `build` that holds
`text`.
"""
function built_lines(build, text)
    found = String[]
    for (dir, _, files) in walkdir(build), file in files
        endswith(file, ".html") || continue
        path = joinpath(dir, file)
        for (number, line) in enumerate(eachline(path))
            occursin(text, line) && push!(found, string(relpath(path, build), ":", number))
        end
    end
    return found
end

# The reference registry, every work Bifrost cites and the only file that holds a DOI,
# with each journal named by its abbreviation.
const BIBLIOGRAPHY =
    CitationBibliography(refs_bib_abbreviated(REFS_BIB, REFS_ABBREVIATIONS);
                         style = :bibkeys, show_backlinks = false)

check_notebook(joinpath(@__DIR__, "physics-demos.jl"); reuse = REUSE_NOTEBOOKS)
notebook_pages(joinpath.(@__DIR__, "src", NOTEBOOKS); reuse = REUSE_NOTEBOOKS)

BuildCache.progress("Building the manual with Documenter")
makedocs(;
    build = BUILD_DIR,
    meta = Dict(:CollapsedDocStrings => true),
    sitename = "Bifrost",
    authors = "Britton",
    repo = GitHub("brittonlab", "Bifrost.jl"),
    modules = MODULES,
    format = Documenter.HTML(;
        prettyurls = SERVED,
        edit_link = :commit,
        search_size_threshold_warn = 1024^2,  # 1 MiB
        # The Paths reference keeps segment and path methods together on one page.
        size_threshold_ignore = ["api/path-geometry.md"],
    ),
    pages = PAGES,
    pagesonly = true,
    plugins = [BIBLIOGRAPHY],
    checkdocs = :exports,
    doctest = false,
)

# Documenter renders an HTML comment in a page's source as text. A marker that must stay
# out of sight belongs in a `@raw html` block or in a comment inside a `@meta` block.
BuildCache.progress("Checking rendered pages")
shown = built_lines(BUILD_DIR, "&lt;!")
isempty(shown) || error("an HTML comment shows as text on built pages:\n  " *
                        join(shown, "\n  "))

markers = built_lines(BUILD_DIR, "[[[TODO")
isempty(markers) || error("unresolved [[[TODO markers on built pages:\n  " *
                          join(markers, "\n  "))

# Copy the sources cited directly by each paper alongside its rendered notebooks.
for paper in PUBLICATIONS
    manifest = TOML.parsefile(joinpath(PUBLICATIONS_DIR, paper, "docs-pages.toml"))
    for (name, source) in get(manifest, "source_files", Dict())
        occursin(r"^[A-Za-z0-9_-]+\.(jl|toml)$", name) ||
            error("$paper: invalid downloadable source name $name")
        source in readlines(`git -C $REPO_ROOT ls-files -- $source`) ||
            error("$paper: source file $source must be tracked")
        directory = mkpath(joinpath(BUILD_DIR, "publications", paper, "sources"))
        cp(joinpath(REPO_ROOT, source), joinpath(directory, name); force = true)
    end
end

ExampleCache.finish()
index_citation_labels(BUILD_DIR, BIBLIOGRAPHY)

tutorial_dir = joinpath(BUILD_DIR, "tutorials", SERVED ? "basic-usage" : "")
workflow = `python3 $(joinpath(@__DIR__, "render-workflow.py")) $tutorial_dir --site $BUILD_DIR`
run(FAST ? `$workflow --reuse` : workflow)

# Last: a build that stops after Documenter has emptied docs/build leaves no record. No
# published site holds one: docs/publish-push.jl sets it aside while it pushes.
if FAST
    for (paper, file) in REUSED_PDFS
        cp(file, joinpath(BUILD_DIR, publication_pdf(paper)); force = true)
    end
    println(joinpath(BUILD_DIR, "index.html"))
else
    manual_record_write(BUILD_DIR, REPO_ROOT; served = SERVED, started = BUILD_STARTED)
    SERVED || println(BUILD_DIR)
end
