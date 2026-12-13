module ExampleFigures

using Documenter: AbstractTrees, Builder, Document, MultiOutputElement, Selectors

# After expansion, fresh and cached examples carry the same set of display formats.
abstract type PreferSVG <: Builder.DocumentPipeline end
Selectors.order(::Type{PreferSVG}) = 2.1

# Plots wraps a static PNG in HTML. Keep HTML that adds controls or other content.
const PNG_IMAGE = r"""^<img src="data:image/png;base64,[A-Za-z0-9+/=]+"\s*/?>$"""

function Selectors.runner(::Type{PreferSVG}, doc::Document)
    html = MIME"text/html"()
    for page in values(doc.blueprint.pages), node in AbstractTrees.PreOrderDFS(page.mdast)
        node.element isa MultiOutputElement || continue
        formats = node.element.element
        haskey(formats, MIME"image/svg+xml"()) || continue
        occursin(PNG_IMAGE, get(formats, html, "")) && delete!(formats, html)
    end
end

end
