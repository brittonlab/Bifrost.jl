# Pluto notebooks as documentation pages.
#
# `notebook_pages` runs each Pluto notebook under `docs/src` and writes, beside it, the
# Markdown page Documenter builds. A Markdown cell goes onto the page as Markdown, so its
# `@ref` links, citations, math and headings are Documenter's own. A code cell goes on as
# its code and its output. The generated page and its figures are build output, kept out
# of git by `.gitignore`.
#
# Style of a notebook page: `.claude/skills/bifrost-docs/references/style/diataxis.md`.

import Pluto
using SHA: sha256

# Keeps GR from opening a window for each figure the build draws.
include(joinpath(@__DIR__, "..", "publications", "tools", "headless.jl"))

# The hash of the notebook a page was written from is kept on the second line of the page,
# as a comment inside its `@meta` block, where Documenter does not render it.
const _NOTEBOOK_HASH_PREFIX = "# notebook sha256: "

"""
    NotebookPageError(notebook, cell, reason)

A notebook cell failed during the documentation build. `notebook` is the notebook's path,
`cell` identifies the cell, and `reason` describes the failure.
"""
struct NotebookPageError <: Exception
    notebook::String
    cell::String
    reason::String
end

Base.showerror(io::IO, e::NotebookPageError) =
    print(io, "NotebookPageError: ", e.notebook, ", cell `", e.cell, "`: ", e.reason)

_first_line(code) = String(first(split(strip(code), '\n')))

_escape_html(text) = replace(text, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")

# A Markdown cell is `md"…"` or `md\"\"\"…\"\"\"`, and its code is its only content.
_is_markdown_cell(code) = startswith(lstrip(code), "md\"")

# The text between the delimiters of a Markdown cell.
function _markdown_source(code)
    text = strip(code)
    for quotes in ("\"\"\"", "\"")
        prefix = "md" * quotes
        if startswith(text, prefix) && endswith(text, quotes) &&
           ncodeunits(text) >= ncodeunits(prefix) + ncodeunits(quotes)
            inner = text[(ncodeunits(prefix) + 1):(end - ncodeunits(quotes))]
            return String(strip(inner, '\n'))
        end
    end
    return nothing
end

# A `\$` not preceded by a backslash interpolates a value into a Markdown cell.
_interpolates(source) = occursin(r"(?<!\\)\$", source)

# Pluto shows a tuple, an array, a dictionary or a struct as a tree. The return value is
# the tree as one line of text.
_tree_text(body::AbstractString, ::MIME"text/plain") = String(body)
_tree_text(body::AbstractDict, ::MIME) = _tree_text(body)
_tree_text(body, mime::MIME) =
    throw(ArgumentError("a displayed value holds an element shown as $(mime)"))

_tree_element(element::AbstractString) = "…"   # Pluto's marker for elements left out
_tree_element(element::Tuple) = _tree_text(element...)

function _tree_text(tree::AbstractDict)
    kind = tree[:type]
    values = [e isa Tuple ? last(e) : e for e in tree[:elements]]
    if kind === :Array || kind === :Set
        return "[" * join(map(_tree_element, values), ", ") * "]"
    elseif kind === :Tuple
        return "(" * join(map(_tree_element, values), ", ") * ")"
    elseif kind === :NamedTuple || kind === :struct
        fields = [string(first(e), " = ", _tree_element(last(e))) for e in tree[:elements]]
        return string(get(tree, :prefix, ""), "(", join(fields, ", "), ")")
    elseif kind === :Pair
        return join(map(_tree_element, values), " => ")
    elseif kind === :Dict
        pairs = [string(_tree_element(first(e)), " => ", _tree_element(last(e)))
                 for e in tree[:elements]]
        return string(get(tree, :prefix, "Dict"), "(", join(pairs, ", "), ")")
    end
    throw(ArgumentError("a displayed value of kind $(repr(kind)) has no text form"))
end

_output_block(text) = string(
    "```@raw html\n<pre class=\"documenter-example-output\">",
    "<code class=\"nohighlight hljs\">", _escape_html(rstrip(text)), "</code></pre>\n```\n")

# What the cell printed, in order. A folded cell is setup, and what it prints is left off
# the page.
function _printed(cell)
    cell.code_folded && return ""
    lines = String[]
    for log in cell.logs
        message = get(log, "msg", nothing)
        message isa Tuple && get(log, "group", "") == "stdout" || continue
        push!(lines, first(message))
    end
    return replace(join(lines), r"\e\[[0-9;]*m" => "")
end

# Warnings and errors a cell logged are reported by the build, not shown on the page.
function _report_logs(cell, notebook)
    for log in cell.logs
        level = get(log, "level", "")
        level in ("Warn", "Error") || continue
        code = _first_line(cell.code)
        message = first(get(log, "msg", ("",)))
        @warn "a notebook cell logged a message" notebook code level message
    end
    return nothing
end

# The Markdown for one cell's output, or `nothing` when the cell shows nothing.
# `next_figure!(bytes)` writes a figure beside the page and returns its file name.
function _output_markdown(cell, notebook, next_figure!)
    body, mime = cell.output.body, cell.output.mime
    fail(reason) = throw(NotebookPageError(notebook, _first_line(cell.code), reason))
    if mime isa MIME"text/plain"
        text = string(_printed(cell), body)
        return isempty(strip(text)) ? nothing : _output_block(text)
    elseif mime isa MIME"application/vnd.pluto.tree+object"
        text = try
            _tree_text(body)
        catch err
            err isa ArgumentError || rethrow()
            fail(err.msg)
        end
        return _output_block(string(_printed(cell), text))
    elseif mime isa MIME"image/svg+xml"
        file = next_figure!(body)
        return "![The figure this cell draws.]($file)\n"
    elseif mime isa MIME"text/html"
        occursin("<bond", body) && return string(
            "!!! note \"Interactive control\"\n",
            "    In the notebook, this cell is a control. This page shows the result for ",
            "its starting value.\n")
        return string("```@raw html\n", body, "\n```\n")
    end
    fail("its output is shown as $(mime); a page takes text, HTML, or an SVG figure")
end

_code_block(code) = string("```julia\n", strip(code), "\n```\n")

# The message of the error that stopped a cell.
_failure_text(body::AbstractDict) = String(get(body, :msg, sprint(show, body)))
_failure_text(body) = sprint(show, body)

function run_notebook(f, path)
    session = Pluto.ServerSession()
    session.options.server.disable_writing_notebook_files = true
    notebook = Pluto.SessionActions.open(session, path; run_async = false)
    try
        for cell in notebook.cells
            cell.errored && throw(NotebookPageError(path, string(cell.cell_id),
                "the cell failed: " * _failure_text(cell.output.body)))
            _report_logs(cell, path)
        end
        return f(notebook)
    finally
        Pluto.SessionActions.shutdown(session, notebook)
    end
end

function run_notebook(path)
    run_notebook(Returns(nothing), path)
    @info "notebook checked" notebook = path
end

# The generated page for the notebook at `path`, which Pluto has run as `notebook`.
function _page_markdown(path, notebook, hash, next_figure!)
    name = basename(path)
    io = IOBuffer()
    println(io, "```@meta\n", _NOTEBOOK_HASH_PREFIX, hash)
    println(io, "EditURL = \"", name, "\"\n```\n")
    titled = false
    for cell in notebook.cells
        if _is_markdown_cell(cell.code)
            source = _markdown_source(cell.code)
            source === nothing && throw(NotebookPageError(path, _first_line(cell.code),
                "a Markdown cell holds one `md` string and nothing else"))
            if _interpolates(source)
                startswith(source, "# ") && throw(NotebookPageError(path,
                    _first_line(cell.code), "the cell that titles the page is put on " *
                    "it as Markdown, so it cannot interpolate a value"))
                occursin(r"@ref|@cite|@id", source) && throw(NotebookPageError(path,
                    _first_line(cell.code), "a Markdown cell that interpolates a value " *
                    "is put on the page as HTML, which cannot hold `@ref`, `@cite` or " *
                    "`@id`; move the link to a cell that interpolates nothing"))
                println(io, "```@raw html\n", cell.output.body, "\n```\n")
            else
                println(io, source, "\n")
            end
            if !titled && startswith(source, "# ")
                titled = true
                println(io, "!!! note \"This page is a Pluto notebook\"")
                println(io, "    It is shown here with the results of one run. To change ",
                        "its values and see the results\n    follow, open [`", name,
                        "`](", name, ") in Pluto from its place in a copy of Bifrost's\n",
                        "    repository. Controls such as sliders respond only there.\n")
            end
            continue
        end
        output = _output_markdown(cell, path, next_figure!)
        cell.code_folded && output === nothing && continue
        cell.code_folded || print(io, _code_block(cell.code), "\n")
        output === nothing || print(io, output, "\n")
    end
    titled || throw(NotebookPageError(path, "", "the notebook has no Markdown cell that " *
        "starts with a first-level heading, which titles the page"))
    return String(take!(io))
end

"""
    notebook_page(path; reuse = false) -> String

Run the Pluto notebook at `path` and write its documentation page beside it, with the same
name and the extension `.md`. The return value is the page's path. Figures are written
beside the page as `<name>-<k>.svg`.

Throws a `NotebookPageError` when a cell fails, or shows something a page cannot
hold. With `reuse = true`, the build keeps the page if its notebook and its CSV inputs
under `docs/data/<notebook name>/` match the previous render.
"""
function notebook_page(path::AbstractString; reuse::Bool = false)
    path = abspath(path)
    stem = first(splitext(path))
    page = stem * ".md"
    hash = bytes2hex(sha256(read(path)))
    data_dir = joinpath(@__DIR__, "data", basename(stem))
    if isdir(data_dir)
        for csv in filter(endswith(".csv"), readdir(data_dir; join = true))
            hash = bytes2hex(sha256(hash * basename(csv) * bytes2hex(open(sha256, csv))))
        end
    end
    if reuse && isfile(page) &&
       startswith(get(readlines(page), 2, ""), _NOTEBOOK_HASH_PREFIX * hash)
        @info "notebook page reused" notebook = path
        return page
    end
    for stale in filter(startswith(basename(stem) * "-"), readdir(dirname(path)))
        endswith(stale, ".svg") && rm(joinpath(dirname(path), stale))
    end
    figures = 0
    function next_figure!(bytes)
        figures += 1
        file = string(basename(stem), "-", figures, ".svg")
        write(joinpath(dirname(path), file), bytes)
        return file
    end
    markdown = run_notebook(path) do notebook
        _page_markdown(path, notebook, hash, next_figure!)
    end
    write(page, markdown)
    @info "notebook page written" notebook = path figures
    return page
end

"""
    notebook_pages(paths; reuse = false) -> Vector{String}

Run `notebook_page` on each notebook in `paths`, several at a time.
"""
notebook_pages(paths; reuse::Bool = false) =
    asyncmap(path -> notebook_page(path; reuse), paths; ntasks = 4)
