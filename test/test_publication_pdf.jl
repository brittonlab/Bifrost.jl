using Test

# T-GUARDRAIL
#
# A publish puts the annotated PDF of each paper into the manual's build where
# docs/publication-pdf.jl says, and the site serves it from there. Pins that place,
# beside the paper's page publications/<paper>/index.md, so at
# <folder>/publications/<paper>/<paper>.pdf on the site: catches a PDF moved away from
# its page or named after something other than its paper. Pins the papers too, the
# folders of publications/ that hold a docs-pages.toml; and that the paper's page links
# the PDF exactly when the build is published.

include(joinpath(dirname(@__DIR__), "docs", "publication-pdf.jl"))

@testset "the place of a paper's PDF in the build (T-GUARDRAIL)" begin
    @test publication_pdf("2026_julia_release") ==
          "publications/2026_julia_release/2026_julia_release.pdf"
    @test dirname(publication_pdf("demo")) == dirname("publications/demo/index.md")

    root = mktempdir()
    for (name, pages) in [("b", true), ("a", true), ("tools", false)]
        mkpath(joinpath(root, "publications", name))
        pages && write(joinpath(root, "publications", name, "docs-pages.toml"), "")
    end
    # Catches a folder without docs-pages.toml taken for a paper, or the papers unsorted.
    @test publication_papers(root) == ["a", "b"]
    @test publication_papers(dirname(@__DIR__)) ⊇ ["2026_julia_release", "demo"]
end

@testset "a paper's page links its PDF exactly when published (T-GUARDRAIL)" begin
    # Catches a dead link on a local or CI build, which holds no PDF.
    @test publication_pdf_paragraph("demo"; published = false) == ""
    # Catches a published page whose link misses the PDF beside it, as a browser resolves
    # the link from the page's folder.
    cached = publication_pdf_paragraph("demo"; published = false, reused_pdf = true)
    @test occursin("href=\"demo.pdf\"", cached)
    @test occursin("last paper render", cached)
    shown = publication_pdf_paragraph("demo"; published = true)
    href = match(r"<a href=\"([^\"]+)\">", shown)
    @test href !== nothing
    @test normpath(joinpath("publications", "demo", href[1])) == publication_pdf("demo")
    # A Markdown link to a file Documenter does not find in docs/src fails the build.
    @test startswith(shown, "```@raw html\n")
end
