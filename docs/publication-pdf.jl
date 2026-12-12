# The papers under publications/, and where a publish puts the annotated PDF of each: in
# the build, beside the paper's page, publications/<paper>/index.md, which links it by its
# file name. Only a published build holds the PDF, so only its page links it. Loads no
# package, so that test/test_publication_pdf.jl includes this file.

"""
    publication_papers(root) -> Vector{String}

Return the papers of the repository `root`, each a folder of `publications/` that holds a
`docs-pages.toml`, named by the folder, in the order of the names.
"""
publication_papers(root) = sort(filter(readdir(joinpath(root, "publications"))) do name
    isfile(joinpath(root, "publications", name, "docs-pages.toml"))
end)

"""
    publication_pdf(paper) -> String

Return the path, in the build, of the annotated PDF of `paper`.
"""
publication_pdf(paper) = string("publications/", paper, "/", paper, ".pdf")

"""
    publication_pdf_paragraph(paper; published) -> String

Return the Markdown that the page of `paper` holds to link its PDF: in a published build,
a link to the file beside the page; in any other build, which holds no PDF, nothing.
"""
function publication_pdf_paragraph(paper; published::Bool)
    published || return ""
    href = relpath(publication_pdf(paper), string("publications/", paper))
    # Raw HTML: Documenter checks a Markdown link to a file against docs/src, which holds
    # no PDF.
    return string("```@raw html\n<p><a href=\"", href, "\">PDF of the paper</a>, ",
                  "annotated with links into this manual.</p>\n```\n\n")
end
