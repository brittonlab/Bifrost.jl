# Build the documentation website into docs/build, and publish it on request.
#
#   julia --project=docs docs/make.jl                   # run every notebook
#   julia --project=docs docs/make.jl reuse-notebooks   # keep the pages of unchanged
#                                                       # notebooks
#   julia --project=docs docs/make.jl publish           # publish, with every paper's PDF
#   julia --project=docs docs/make.jl publish reuse-notebooks
#
# The build fails on a broken example, a notebook cell that fails, a citation with no
# entry in the registry, and a `[[[TODO` marker left on a page.
#
# `publish` runs docs/publish.sh, which says what a publish does; with `reuse-notebooks`,
# it keeps the pages of unchanged notebooks, and of the papers' generated inputs makes
# again only those that are stale.
# That script builds the manual through the internal entry `publish-build`, which a user
# does not type: the manual as it is published, its paper pages linking their PDFs.
#
# The build ends by writing docs/build/manual-record.txt, the files it was built from
# (docs/manual-record.jl), which a paper's render reads to decide whether to build again.
const BUILD_STARTED = time()  # before the build reads any of its inputs
include("manual-version.jl")
include("manual-record.jl")
include("publication-pdf.jl")

const REPO_ROOT = dirname(@__DIR__)
unknown = setdiff(ARGS, ["publish", "publish-build", "reuse-notebooks"])
isempty(unknown) || error("docs/make.jl: unknown arguments $unknown")
if "publish" in ARGS
    "publish-build" in ARGS && error("docs/make.jl: give one of `publish` and " *
                                     "`publish-build`")
    # A publish renders every paper against the manual it builds, before it pushes.
    reuse = filter(==("reuse-notebooks"), ARGS)
    exit(run(ignorestatus(`bash $(joinpath(@__DIR__, "publish.sh")) $reuse`)).exitcode)
end
const PUBLISH = "publish-build" in ARGS
const REUSE_NOTEBOOKS = "reuse-notebooks" in ARGS
# A site that is served, published or built by CI, has pretty URLs and serves Pluto's
# frontend once; a local build opens from docs/build as files.
const SERVED = PUBLISH || get(ENV, "CI", "false") == "true"

using Documenter
using Documenter.Remotes: GitHub
using DocumenterCitations
using Bifrost

include("pluto-pages.jl")  # also keeps GR from opening a window for each figure
include("citation-style.jl")  # the `:bibkeys` citation style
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

# Pluto notebooks that are pages, relative to docs/src. Each is run, and its page written
# beside it, before Documenter reads the sources.
const NOTEBOOKS = [
    "worked-examples/paddle-polarization-control.jl",
    "worked-examples/doping-from-a-spec-sheet.jl",
    "worked-examples/phase-and-polarization-drift.jl",
    "worked-examples/twist-calibration.jl",
    "worked-examples/macrobend-design-chart.jl",
    "worked-examples/why-fiber-is-spun.jl",
    "worked-examples/raman-noise-coexistence.jl",
    "worked-examples/polarized-raman-gain.jl",
]

# Papers under publications/ whose pages the build writes.
const PUBLICATIONS = publication_papers(REPO_ROOT)

# The navigation, in reading order, sorted by kind of documentation as the bifrost-docs
# skill's outline lays it out.
const PUBLICATION_NAV = publication_pages(PUBLICATIONS; served = SERVED,
                                          published = PUBLISH, reuse = REUSE_NOTEBOOKS)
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
        "Polarized Raman gain" => "worked-examples/polarized-raman-gain.md",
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
            "Uncertain inputs and errors" => "api/utils.md",
            "Polarization" => "api/polarization-math.md",
            "Materials" => "api/material-properties.md",
            "Cross sections" => "api/fiber-cross-section.md",
            "Nonlinear scattering" => "api/nonlinear.md",
            "Plots and inspection" => "api/plots.md",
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

run_notebook(joinpath(@__DIR__, "physics-demos.jl"))
notebook_pages(joinpath.(@__DIR__, "src", NOTEBOOKS); reuse = REUSE_NOTEBOOKS)

makedocs(;
    sitename = "Bifrost",
    authors = "Britton",
    repo = GitHub("brittonlab", "Bifrost.jl"),
    modules = MODULES,
    format = Documenter.HTML(;
        prettyurls = SERVED,
        # One `@autodocs` page for all of PathGeometry; exempt from both HTML size limits.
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
shown = built_lines(joinpath(@__DIR__, "build"), "&lt;!")
isempty(shown) || error("an HTML comment shows as text on built pages:\n  " *
                        join(shown, "\n  "))

markers = built_lines(joinpath(@__DIR__, "build"), "[[[TODO")
isempty(markers) || error("unresolved [[[TODO markers on built pages:\n  " *
                          join(markers, "\n  "))

# Last: a build that stops after Documenter has emptied docs/build leaves no record. No
# published site holds one: docs/publish-push.jl sets it aside while it pushes.
manual_record_write(joinpath(@__DIR__, "build"), REPO_ROOT; served = SERVED,
                    started = BUILD_STARTED)
