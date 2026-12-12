# The pages of each paper under `publications/`.
#
# `publication_pages` writes the pages of a paper, from its LaTeX source and from the
# `docs-pages.toml` beside it:
#
#   publications/<paper>/index.md            title, authors, abstract, and figure list;
#                                            in a published build, a link to the PDF
#   publications/<paper>/notebooks/index.md  each figure notebook, rendered by Pluto
#   publications/<paper>/tests.md            each test the paper cites with \srctest
#
# Each figure notebook is run, and Pluto's static export of it written to
# `publications/<paper>/notebooks/<notebook>.html`, which Documenter copies to the site as
# it is. For a served site the export loads Pluto's frontend from a copy in
# `publications/pluto-frontend`, not from a CDN, so the site alone serves it; for a local
# build it carries its frontend inline, so that it opens from `docs/build` as a file.
# A run writes the page of both kinds into `docs/build-notebooks`, so that a served build
# and a local one each reuse theirs.
# A paper's PDF links to labels these pages define: `<paper>-<notebook>` for a notebook's
# heading, and that of `_test_label` in `publication-labels.jl` for a test. All of
# it is build output, kept out of git by `.gitignore`. Requires `pluto-pages.jl`, for
# `run_notebook`, and `publication-pdf.jl`.

import Pluto
using SHA: sha256
using TOML

include("publication-labels.jl")

const PUBLICATIONS_DIR = normpath(@__DIR__, "..", "publications")
const PUBLICATION_PAGES_DIR = joinpath(@__DIR__, "src", "publications")
const PUBLICATION_KEPT_DIR = joinpath(@__DIR__, "build-notebooks")
const PLUTO_HEADER = "### A Pluto.jl notebook ###"
const PLUTO_FRONTEND_DIR = joinpath(PUBLICATION_PAGES_DIR, "pluto-frontend")
# Where Pluto's static export loads its frontend from, and where the site serves it,
# relative to a notebook's page.
const PLUTO_CDN_ROOT =
    "https://cdn.jsdelivr.net/gh/JuliaPluto/Pluto.jl@$(Pluto.PLUTO_VERSION)/frontend-dist/"
const PLUTO_SITE_ROOT = "../../pluto-frontend/"

"""
    PublicationPageError(paper, reason)

The pages of the paper in `publications/<paper>` cannot be written: its LaTeX source and
its `docs-pages.toml` disagree, or its source holds what a page cannot show.
"""
struct PublicationPageError <: Exception
    paper::String
    reason::String
end

Base.showerror(io::IO, e::PublicationPageError) =
    print(io, "PublicationPageError: publications/", e.paper, ": ", e.reason)

# The text of a TeX file without its comments.
_tex_text(path) = join((replace(line, r"(?<!\\)%.*$" => "") for line in eachline(path)),
                       "\n")

# The argument of the first `\name{…}` in `text`, which holds no nested braces.
function _tex_argument(paper, text, name)
    found = match(Regex("\\\\" * name * "\\{([^{}]*)\\}"), text)
    found === nothing && throw(PublicationPageError(paper, "main.tex has no \\$name"))
    return String(found[1])
end

# The zero-argument macros `main.tex` defines as plain text, such as `\bifjl`.
function _tex_text_macros(text)
    macros = Dict{String,String}()
    for found in eachmatch(r"\\newcommand\{\\([A-Za-z]+)\}\{([^{}\\#]*)\}", text)
        macros[found[1]] = found[2]
    end
    return macros
end

"""
    _tex_markdown(paper, tex, macros) -> String

The Markdown for a passage of plain prose in TeX: its text macros expanded, its inline
math in double backticks. Throws a `PublicationPageError` on any other control sequence.
"""
function _tex_markdown(paper, tex, macros)
    text = strip(tex)
    for (name, body) in macros
        text = replace(text, Regex("\\\\" * name * "(\\{\\}|(?![A-Za-z]))") => body)
    end
    text = replace(text, r"\s+" => " ", "---" => "—", "--" => "–", "~" => " ",
                   "\\," => " ", r"\$([^$]+)\$" => s"``\1``")
    leftover = match(r"\\[A-Za-z]+|\\.", text)
    leftover === nothing || throw(PublicationPageError(paper,
        "the abstract holds $(leftover.match), which has no Markdown form here"))
    return text
end

# The TeX of the paper's body: `main.tex` from `\begin{document}`, with each file it
# inputs in its place.
function _paper_body(paper, root)
    main = _tex_text(joinpath(root, "paper", "main.tex"))
    start = findfirst("\\begin{document}", main)
    start === nothing && throw(PublicationPageError(paper, "main.tex has no document"))
    return replace(main[first(start):end], r"\\input\{([^{}]+)\}" => function (call)
        name = match(r"\{(.*)\}", call)[1]
        file = joinpath(root, "paper", isempty(splitext(name)[2]) ? name * ".tex" : name)
        isfile(file) || throw(PublicationPageError(paper,
            "main.tex inputs $name, which does not exist"))
        return _tex_text(file)
    end)
end

"""
    _paper_floats(paper, body) -> Vector{Pair{String,String}}

Each float of the paper, as its label and its number, "Fig. 3" or "Table II": the
figures in the order the paper sets them, then the tables.
"""
function _paper_floats(paper, body)
    numerals = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X"]
    counts = Dict("figure" => 0, "table" => 0)
    floats = Pair{String,String}[]
    for found in eachmatch(r"\\begin\{(figure|table)\*?\}(.*?)\\end\{\1\*?\}"s, body)
        kind = found[1]
        labels = [m[1] for m in eachmatch(r"\\label\{([^{}]+)\}", found[2])]
        length(labels) == 1 || throw(PublicationPageError(paper,
            "a $kind holds $(length(labels)) labels, not one: $(join(labels, ", "))"))
        counts[kind] += 1
        number = kind == "figure" ? "Fig. $(counts[kind])" : "Table $(numerals[counts[kind]])"
        push!(floats, only(labels) => number)
    end
    # The figures first, then the tables.
    return sort(floats; by = float -> startswith(last(float), "Table"))
end

# The tracked files of the Bifrost a paper's environment takes from the checkout by path;
# none for a paper that pins Bifrost in its Manifest.toml.
function _bifrost_source_files(root)
    source = get(get(TOML.parsefile(joinpath(root, "Project.toml")), "sources", Dict()),
                 "Bifrost", Dict())
    haskey(source, "path") || return String[]
    top = normpath(root, source["path"])
    files = readlines(`git -C $top ls-files -- src ext Project.toml`)
    return filter(isfile, joinpath.(top, files))
end

# A notebook's kept page is reused only while the notebook, the files it includes, the
# paper's environment, and the Bifrost source a checkout supplies are unchanged; the hash
# also tells a served page from a local one.
function _notebook_hash(root, path, served)
    # The page names the files of Pluto's frontend, which change with its version.
    inputs = [path; joinpath(root, "Manifest.toml"); joinpath(pkgdir(Pluto), "Project.toml");
              sort(filter(f -> endswith(f, ".jl") && f != path &&
                               !startswith(read(f, String), PLUTO_HEADER),
                          readdir(dirname(path); join = true)));
              _bifrost_source_files(root)]
    kind = served ? "served" : "local"
    return bytes2hex(sha256(join([bytes2hex.(sha256.(read.(inputs))); kind])))
end

const _HASH_META = "<meta name=\"bifrost-notebook-sha256\" content=\""

# Pluto's static export `page`, made to load its frontend as a page of its kind does,
# and marked with `hash`.
function _static_page(page, hash; served::Bool)
    occursin("<head>", page) || error("Pluto's static page has no <head>")
    if served
        occursin(PLUTO_CDN_ROOT, page) ||
            error("Pluto's static page loads no $PLUTO_CDN_ROOT")
        page = replace(page, PLUTO_CDN_ROOT => PLUTO_SITE_ROOT)
        occursin("cdn.jsdelivr.net/gh/JuliaPluto", page) &&
            error("Pluto's static page loads its frontend from more than $PLUTO_CDN_ROOT")
    else
        occursin(r"<(script|link)[^>]*(src|href)=\"https?://", page) &&
            error("Pluto's offline page loads its frontend from the network")
    end
    return replace(page, "<head>" => "<head>\n" * _HASH_META * hash * "\">")
end

"""
    static_notebook(root, path, html, kept; served, reuse = false) -> String

Write to `html` Pluto's static export of the notebook at `path`, in the paper folder
`root`: a page that shows the notebook and its results without a Julia process. With
`served = true` the page loads Pluto's frontend from the site's copy; with
`served = false` it carries the frontend inline and opens as a local file. The notebook
is run once for both kinds, and the two pages are kept in the folder `kept`. With
`reuse = true`, a kept page of the kind asked for, written from the same inputs, is used
and the notebook is not run. The return value is `html`. Throws a `NotebookPageError`
when a cell fails.
"""
function static_notebook(root, path, html, kept; served::Bool, reuse::Bool = false)
    stem = first(splitext(basename(path)))
    page(kind) = joinpath(kept, stem * (kind ? ".served.html" : ".local.html"))
    hash = _notebook_hash(root, path, served)
    if reuse && isfile(page(served)) &&
       occursin(_HASH_META * hash, read(page(served), String))
        @info "static notebook reused" notebook = path
    else
        exports = run_notebook(path) do notebook
            # A Binder session cannot reach the paper's environment, so the page offers
            # none.
            map((true, false)) do kind
                Pluto.generate_html(notebook; binder_url_js = "undefined",
                                    offline_bundle = !kind)
            end
        end
        mkpath(kept)
        for (kind, text) in zip((true, false), exports)
            write(page(kind),
                  _static_page(text, _notebook_hash(root, path, kind); served = kind))
        end
        @info "static notebook written" notebook = path html
    end
    cp(page(served), html; force = true)
    return html
end

_label(paper, notebook) = string(paper, "-", first(splitext(basename(notebook))))

function _paper_title(paper, root)
    main = _tex_text(joinpath(root, "paper", "main.tex"))
    return _tex_markdown(paper, _tex_argument(paper, main, "title"), _tex_text_macros(main))
end

function _paper_page(paper, root, manifest, floats, commit; published::Bool)
    main = _tex_text(joinpath(root, "paper", "main.tex"))
    macros = _tex_text_macros(main)
    title = _paper_title(paper, root)
    authors = [_tex_markdown(paper, m[1], macros)
               for m in eachmatch(r"\\author\{([^{}]*)\}", main)]
    abstract = match(r"\\begin\{abstract\}(.*?)\\end\{abstract\}"s, _paper_body(paper, root))
    abstract === nothing && throw(PublicationPageError(paper, "the paper has no abstract"))
    entries = Dict(entry["label"] => entry for entry in manifest["float"])
    io = IOBuffer()
    println(io, "# [", title, "](@id ", paper, ")\n")
    isempty(authors) && throw(PublicationPageError(paper, "main.tex has no \\author"))
    byline = length(authors) == 2 ? join(authors, " and ") : join(authors, ", ", ", and ")
    println(io, byline, ". ", manifest["status"], "\n")
    print(io, publication_pdf_paragraph(paper; published))
    println(io, "## [Abstract](@id ", paper, "-abstract)\n\n",
            _tex_markdown(paper, abstract[1], macros), "\n")
    println(io, "## [Figures and tables](@id ", paper, "-figures)\n")
    println(io, "Each source is the file that makes the figure or table, at the commit ",
            "this documentation was built from. A notebook links to its rendered page.\n")
    println(io, "| | Shows | Source | Notebook |")
    println(io, "| :-- | :-- | :-- | :-- |")
    for (label, number) in floats
        entry = entries[label]
        source = entry["source"]
        url = string("https://github.com/brittonlab/Bifrost.jl/blob/", commit,
                     "/publications/", paper, "/", source)
        notebook = _is_notebook(joinpath(root, source)) ?
                   string("[rendered](@ref ", _label(paper, source), ")") : ""
        println(io, "| ", number, " | ", entry["shows"], " | [`", basename(source), "`](",
                url, ") | ", notebook, " |")
    end
    return String(take!(io))
end

function _notebooks_page(paper, root, manifest, floats, commit, notebooks)
    numbers = Dict(floats)
    io = IOBuffer()
    println(io, "# [Figure notebooks](@id ", paper, "-notebooks)\n")
    println(io, "Each figure notebook of the paper, as Pluto shows it after one run. Its ",
            "controls do not respond here; to change a value, open the notebook in Pluto ",
            "from `publications/", paper, "` in a copy of Bifrost's repository.\n")
    for source in notebooks
        name = basename(source)
        stem = first(splitext(name))
        made = [numbers[entry["label"]] for entry in manifest["float"]
                if entry["source"] == source]
        url = string("https://github.com/brittonlab/Bifrost.jl/blob/", commit,
                     "/publications/", paper, "/", source)
        println(io, "## [`", name, "`](@id ", _label(paper, source), ")\n")
        println(io, "Makes ", join(made, ", ", " and "), ". [Source](", url, ").\n")
        println(io, "```@raw html")
        println(io, "<p><a href=\"", stem, ".html\">Open the notebook on its own page</a></p>")
        println(io, "<iframe src=\"", stem, ".html\" title=\"", name, "\" loading=\"lazy\" ",
                "style=\"width: 100%; height: 80vh; border: 1px solid #ccc;\"></iframe>")
        println(io, "```\n")
    end
    return String(take!(io))
end

_is_notebook(path) = endswith(path, ".jl") && isfile(path) &&
                     startswith(read(path, String), PLUTO_HEADER)

# A heading's text as Markdown shows it, with no character read as markup.
_markdown_escaped(text) = replace(text, r"([\\`*_\[\]<>$])" => s"\\\1")

"""
    _test_entries(paper, root) -> Vector{NamedTuple}

The test each `\\srctest[fragment]{file.jl}` mark of the paper cites, once, in order of
first use: the mark's label, the file, and the title and line of the one `@testset` of
`test/<file>` whose title holds the fragment. Throws a `PublicationPageError` naming the
mark when no testset title, or more than one, holds it.
"""
function _test_entries(paper, root)
    figures = joinpath(root, "paper", "figures")
    tikz = isdir(figures) ? filter(endswith(".tikz"), readdir(figures; join = true)) : []
    text = join([_paper_body(paper, root); _tex_text.(tikz)], "\n")
    marks = unique((m[2], m[1])
                   for m in eachmatch(r"\\srctest\[([^\]]*)\]\{([^}]*)\}", text))
    entries = map(marks) do (file, fragment)
        mark = "\\srctest[$fragment]{$file}"
        path = joinpath(dirname(PUBLICATIONS_DIR), "test", file)
        isfile(path) || throw(PublicationPageError(paper, "$mark: no file test/$file"))
        found = [(line = number, title = String(m[1]))
                 for (number, text) in enumerate(eachline(path))
                 for m in (match(r"^\s*@testset\s+\"((?:[^\"\\]|\\.)*)\"", text),)
                 if m !== nothing && occursin(fragment, m[1])]
        length(found) == 1 || throw(PublicationPageError(paper,
            "$mark: the titles of $(length(found)) testsets in test/$file hold the " *
            "fragment, not one" * join("\n    line $(f.line): $(f.title)" for f in found)))
        (; label = _test_label(paper, file, fragment), file, only(found)...)
    end
    labels = [entry.label for entry in entries]
    shared = unique(filter(label -> count(==(label), labels) > 1, labels))
    isempty(shared) || throw(PublicationPageError(paper,
        "several \\srctest marks give the label $(join(shared, ", "))"))
    return entries
end

function _tests_page(paper, entries, commit)
    io = IOBuffer()
    println(io, "# [Tests](@id ", paper, "-tests)\n")
    println(io, "Each test the paper cites, in the test suite at the commit this ",
            "documentation was built from.\n")
    for entry in entries
        url = string("https://github.com/brittonlab/Bifrost.jl/blob/", commit, "/test/",
                     entry.file, "#L", entry.line)
        println(io, "## [", _markdown_escaped(entry.title), "](@id ", entry.label, ")\n")
        println(io, "The testset at [`test/", entry.file, "`, line ", entry.line, "](", url,
                ").\n")
    end
    return String(take!(io))
end

"""
    publication_pages(papers; served, published, reuse = false) -> Vector{Pair}

Write the pages of each paper in `papers`, named by its folder under `publications/`,
and render its figure notebooks, for a served site or, with `served = false`, to open as
local files. With `published = true`, each paper's page links the PDF that the publish
puts beside it. The return value is the navigation of the pages, one entry for each
paper. With `reuse = true`, a notebook whose static page is current is not run again.
"""
function publication_pages(papers; served::Bool, published::Bool, reuse::Bool = false)
    commit = readchomp(`git -C $(PUBLICATIONS_DIR) rev-parse HEAD`)
    # Pluto's frontend, served beside the static notebooks; its notes are not pages.
    rm(PLUTO_FRONTEND_DIR; force = true, recursive = true)
    if served
        cp(joinpath(pkgdir(Pluto), "frontend-dist"), PLUTO_FRONTEND_DIR)
        foreach(rm, filter(endswith(".md"), readdir(PLUTO_FRONTEND_DIR; join = true)))
    end
    nav = Pair[]
    for paper in papers
        root = joinpath(PUBLICATIONS_DIR, paper)
        # The Publications page cites the paper by its title, written by hand.
        title = _paper_title(paper, root)
        overview = replace(read(joinpath(PUBLICATION_PAGES_DIR, "index.md"), String),
                           r"\s+" => " ")
        occursin(title, overview) || throw(PublicationPageError(paper,
            "the Publications page does not hold the paper's title, $(repr(title))"))
        manifest = TOML.parsefile(joinpath(root, "docs-pages.toml"))
        floats = _paper_floats(paper, _paper_body(paper, root))
        listed = [entry["label"] for entry in manifest["float"]]
        set = first.(floats)
        missing_entry = setdiff(set, listed)
        isempty(missing_entry) || throw(PublicationPageError(paper,
            "docs-pages.toml has no entry for $(join(missing_entry, ", "))"))
        unknown = setdiff(listed, set)
        isempty(unknown) || throw(PublicationPageError(paper,
            "docs-pages.toml lists $(join(unknown, ", ")), which the paper does not hold"))
        allunique(listed) || throw(PublicationPageError(paper,
            "docs-pages.toml lists a label twice"))
        for entry in manifest["float"]
            isfile(joinpath(root, entry["source"])) || throw(PublicationPageError(paper,
                "the source $(entry["source"]) of $(entry["label"]) does not exist"))
        end
        sources = Dict(e["label"] => e["source"] for e in manifest["float"])
        notebooks = unique(sources[label] for (label, _) in floats
                           if _is_notebook(joinpath(root, sources[label])))
        tests = _test_entries(paper, root)

        pages = joinpath(PUBLICATION_PAGES_DIR, paper)
        mkpath(joinpath(pages, "notebooks"))
        current = Set(first(splitext(basename(source))) * ".html" for source in notebooks)
        for file in readdir(joinpath(pages, "notebooks"))
            endswith(file, ".html") && file ∉ current &&
                rm(joinpath(pages, "notebooks", file))
        end
        # The paper's environment is set up once, before its notebooks run side by side.
        setup = "using Pkg; Pkg.instantiate(); Pkg.precompile()"
        run(`$(Base.julia_cmd()) --startup-file=no --project=$root -e $setup`)
        asyncmap(notebooks; ntasks = 4) do source
            html = joinpath(pages, "notebooks", first(splitext(basename(source))) * ".html")
            static_notebook(root, joinpath(root, source), html,
                            joinpath(PUBLICATION_KEPT_DIR, paper); served, reuse)
        end
        write(joinpath(pages, "index.md"),
              _paper_page(paper, root, manifest, floats, commit; published))
        write(joinpath(pages, "notebooks", "index.md"),
              _notebooks_page(paper, root, manifest, floats, commit, notebooks))
        rm(joinpath(pages, "tests.md"); force = true)
        isempty(tests) ||
            write(joinpath(pages, "tests.md"), _tests_page(paper, tests, commit))
        push!(nav, manifest["nav"] => [
            "Paper" => "publications/$paper/index.md",
            "Figure notebooks" => "publications/$paper/notebooks/index.md",
            (isempty(tests) ? [] : ["Tests" => "publications/$paper/tests.md"])...,
        ])
    end
    return nav
end
