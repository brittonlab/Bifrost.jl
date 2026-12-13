import DocumenterCitations
using TOML

# The registry with each journal named by its abbreviation in
# `src/utils/refs_abbreviation.toml`, as the Bibliography page prints it, written to a
# temporary file for `CitationBibliography`. A journal with no abbreviation, or a `journal`
# field this scan cannot read, is an error.
function refs_bib_abbreviated(registry, abbreviations)
    journals = TOML.parsefile(abbreviations)["journals"]
    text = read(registry, String)
    replaced = 0
    abbreviated = replace(text, r"^  journal = \{[^{}]*\},$"m => function (field)
        name = replace(match(r"\{([^{}]*)\}", field)[1], r"\s+" => " ")
        haskey(journals, name) ||
            error("$registry: journal $(repr(name)) has no abbreviation in $abbreviations")
        replaced += 1
        return "  journal = {$(journals[name])},"
    end)
    fields = count(r"^\s*journal\s*="mi, text)
    replaced == fields || error("$registry: $fields journal fields, $replaced of them in " *
                                "the form `  journal = {...},` that this scan reads")
    path = tempname() * ".bib"
    write(path, abbreviated)
    return path
end

# Citation style `:bibkeys`, after the key-label style in DocumenterCitations'
# `docs/custom_styles/keylabels.jl`. Every key in `src/utils/refs.bib` carries the prefix
# `bibkey:`, so one search finds every use of a work; the label drops it, so
# `[bibkey:ulrich1980a](@cite)` renders as "[ulrich1980a]", as does the work's entry on the
# Bibliography page.
_bibkey_label(entry) = replace(entry.id, r"^bibkey:" => "")

# A DOI links through https://dx.doi.org/. DocumenterCitations 1.5 writes each DOI link as
# https://doi.org/<doi> in `doi_url(entry)`, which takes no style, so the style rewrites
# the links of the reference it formats.
DocumenterCitations.format_bibliography_reference(style::Val{:bibkeys}, entry) = replace(
    DocumenterCitations.format_labeled_bibliography_reference(style, entry),
    "](https://doi.org/" => "](https://dx.doi.org/",
)

DocumenterCitations.format_bibliography_label(::Val{:bibkeys}, entry, citations) =
    "[$(_bibkey_label(entry))]"

DocumenterCitations.format_citation(style::Val{:bibkeys}, cit, entries, citations) =
    DocumenterCitations.format_labeled_citation(style, cit, entries, citations)

DocumenterCitations.citation_label(::Val{:bibkeys}, entry, citations; _...) =
    _bibkey_label(entry)

DocumenterCitations.bib_sorting(::Val{:bibkeys}) = :nyt  # name, year, title

DocumenterCitations.bib_html_list_style(::Val{:bibkeys}) = :dl

# Documenter indexes the bibliography's reference text. Add the printed labels as
# individual search results, pointing to the anchors assigned by DocumenterCitations.
function index_citation_labels(build, bibliography)
    records = map(sort!(collect(keys(bibliography.entries)))) do key
        entry = bibliography.entries[key]
        anchor = bibliography.anchor_keys[key]
        _, page = bibliography.hover_entries[anchor]
        (; location = "$page#$anchor", page = "Bibliography", category = "reference",
           title = "[$(_bibkey_label(entry))]", text = entry.title)
    end
    open(joinpath(build, "search_index.js"), "a") do io
        json = Documenter.JSDependencies.json_jsescape(records)
        println(io, "documenterSearchIndex.docs.push(...", json, ");")
    end
end
