# Where Pluto's static export loads its frontend from, and where the site serves it,
# relative to a notebook's page.
const PLUTO_CDN_ROOT =
    "https://cdn.jsdelivr.net/gh/JuliaPluto/Pluto.jl@$(Pluto.PLUTO_VERSION)/frontend-dist/"
const PLUTO_SITE_ROOT = "../../pluto-frontend/"

# A served page loads Pluto from the site and a local page carries it inline.
function _static_page(page; served::Bool)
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
    return page
end

function static_notebook(root, path, html, kept, products; served, reuse = true)
    name = BuildCache.stem(path)
    page(kind) = joinpath(kept, name * (kind ? ".served.html" : ".local.html"))
    artifact = joinpath("paper-notebooks", basename(root), name)
    outputs() = relpath.([page(true), page(false)], REPO_ROOT)
    inputs() = BuildCache.paper_notebook_inputs(root, name)
    BuildCache.cached(artifact, inputs, outputs; reuse) do
        exports = BuildCache.generate(root, name, products[name]) do
            run_notebook(path) do notebook
                map((true, false)) do kind
                    Pluto.generate_html(notebook; binder_url_js = "undefined",
                                        offline_bundle = !kind)
                end
            end
        end
        mkpath(kept)
        for (kind, text) in zip((true, false), exports)
            write(page(kind), _static_page(text; served = kind))
        end
    end
    cp(page(served), html; force = true)
    return html
end
