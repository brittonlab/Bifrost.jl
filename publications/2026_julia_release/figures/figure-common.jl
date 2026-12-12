# The style the figure notebooks share, which each loads in its setup cell: the Plots
# defaults and panel labels of the plotted figures, and in `SVG`, the palette, fonts
# and drawing helpers of the hand-drawn ones.
module FigureCommon
using Plots
export figure_defaults!, panel_label, LEGEND_DOT, unwrap, SVG

# GR's PDF driver stamps each file with SOURCE_DATE_EPOCH as its CreationDate, if set.
# Fixing it makes a run that draws the same figure write the same bytes, so a notebook
# run, in Pluto too, rewrites a committed figure only where the figure changes.
haskey(ENV, "SOURCE_DATE_EPOCH") || (ENV["SOURCE_DATE_EPOCH"] = "0")

function figure_defaults!()
    default(; fontfamily = "Computer Modern", framestyle = :box, grid = false,
            linewidth = 1.5, legendfontsize = 7, guidefontsize = 9, tickfontsize = 8,
            titlefontsize = 9, titlelocation = :left, foreground_color_legend = nothing,
            background_color_legend = nothing)
end

panel_label(c) = "\$\\mathbf{($c)}\$"

# Legend-only markers. GR sizes a legend marker by the legend font times
# markersize / (markersize + strokewidth/2), so markersize alone has no effect; a
# transparent stroke of width 3 on size 1 draws it at 0.4 of its default radius.
const LEGEND_DOT = (; markersize = 1, markerstrokewidth = 3, markerstrokealpha = 0)

# Unwrap an angle defined modulo `period` along a sampled sequence.
function unwrap(angles; period = π)
    unwrapped = similar(angles)
    unwrapped[1] = angles[1]
    for i in 2:lastindex(angles)
        unwrapped[i] = angles[i] + period * round((unwrapped[i-1] - angles[i]) / period)
    end
    return unwrapped
end

# The hand-drawn figures, written as SVG text: the palette, the fonts, the elements, an
# orthographic camera, and the fiber drawn from its path. Lengths are SVG units, 4 to the
# millimetre.
module SVG
using Bifrost, LinearAlgebra, Printf
export TEAL, INK, GREY, E1C, GHOST, PALE, SANS, SERIF, DASH, NOFILL, stroke
export FS_SANS, FS_MATH, TAG_FONT, FS_TAG
export fmt, pts, line, el, Camera, proj, depth, math, sans, axislabel, tag, arrow
export fit, fiber_items, joint, svgdoc, triad

const TEAL, INK, GREY = "#007c83", "#202a33", "#69747c"
const E1C, GHOST = "#4f6d8a", "#9aa5ae"
const PALE = "#b9c2c9"                     # inset frames and their leader lines
const SANS = "TeX Gyre Heros"
const SERIF = "TeX Gyre Termes"
const DASH = "stroke-dasharray" => "4 3"
const NOFILL = "fill" => "none"
stroke(c, wd) = ("stroke" => c, "stroke-width" => wd)

const FS_SANS, FS_MATH = 11, 13
# Panel tags are sized to match the plotted panels beside them.
const TAG_FONT, FS_TAG = SERIF, 13.5

fmt(x) = @sprintf("%.2f", x)
pts(v) = join(("$(fmt(p[1])),$(fmt(p[2]))" for p in v), " ")
line(a, b) = "M$(fmt(a[1])) $(fmt(a[2]))L$(fmt(b[1])) $(fmt(b[2]))"
el(name, attrs...; body = nothing) =
    "<$name " * join(("$k=\"$v\"" for (k, v) in attrs), " ") *
    (body === nothing ? "/>" : ">$body</$name>")

# Orthographic camera looking along d̂, with `up` projecting to screen-up.
struct Camera
    d::Vector{Float64}
    u::Vector{Float64}
    v::Vector{Float64}
end
function Camera(d::AbstractVector, up::AbstractVector)
    d̂ = normalize(d)
    û = normalize(cross(d̂, up))
    return Camera(d̂, û, cross(û, d̂))
end
Camera(ψ::Real, ε::Real; up = [0.0, 0.0, 1.0]) =
    Camera([cos(ε) * cos(ψ), cos(ε) * sin(ψ), -sin(ε)], up)
proj(c::Camera, P) = (dot(c.u, P), dot(c.v, P))
depth(c::Camera, P) = dot(c.d, P)              # larger is farther from the viewer

function math(x, y, base; sub = "", color = INK, anchor = "middle", size = FS_MATH,
              bold = false)
    tsp = isempty(sub) ? "" :
          el("tspan", "font-size" => round(Int, 0.68size), "dy" => fmt(0.28size),
             "font-weight" => "normal"; body = sub)
    return el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => SERIF,
              "font-size" => size, "font-style" => "italic",
              (bold ? ("font-weight" => "bold",) : ())..., "fill" => color,
              "text-anchor" => anchor; body = base * tsp)
end
sans(x, y, t; size = FS_SANS, anchor = "middle", weight = "normal", color = INK) =
    el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => SANS, "font-size" => size,
       "font-weight" => weight, "fill" => color, "text-anchor" => anchor; body = t)
# "+x": upright sign, italic axis name
axislabel(x, y, ax) =
    el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => SERIF, "font-size" => FS_MATH,
       "fill" => INK, "text-anchor" => "middle";
       body = "+" * el("tspan", "font-style" => "italic"; body = ax))
# "(a1)" with the name bold and the parentheses not, as GR draws \mathbf{(b)}
tag(x, y, name) = el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => TAG_FONT,
                     "font-size" => fmt(FS_TAG), "fill" => INK;
                     body = "(" * el("tspan", "font-weight" => "bold"; body = name) * ")")
arrow(a, b, color, mk; dash = true, width = 1.2) =
    el("path", "d" => line(a, b), stroke(color, width)..., (dash ? (DASH,) : ())...,
       "marker-end" => "url(#$mk)", NOFILL)

# Fit the page-free points `uv` into the box (x0, y0, wd, ht), below its tag; returns
# the page map of a 3D point.
function fit(cam, X3, x0, y0, wd, ht; top = 20, margin = 12)
    uv = [proj(cam, X) for X in X3]
    (umin, umax), (vmin, vmax) = extrema(first.(uv)), extrema(last.(uv))
    S = min((wd - 2margin) / (umax - umin), (ht - top - margin) / (vmax - vmin))
    ox = x0 + wd / 2 - S * (umin + umax) / 2
    oy = y0 + top + (ht - top - margin) / 2 + S * (vmin + vmax) / 2
    return X -> (u = proj(cam, X); (ox + S * u[1], oy - S * u[2]))
end

# The fiber as depth-sorted pieces of stroke `width`, optionally haloed where it crosses
# itself.
function fiber_items(path, cam, pg, s_lo, s_hi; halo = false, width = 2.2)
    ss = collect(range(s_lo, s_hi, 1500))
    items = Tuple{Float64, String}[]
    for i in 1:3:length(ss) - 1
        r = ss[i:min(i + 3, end)]
        p = pts(pg.(position.(Ref(path), r)))
        h = halo ? el("polyline", "points" => p, NOFILL, stroke("white", 5.0)...,
                      "stroke-linecap" => "butt") : ""
        push!(items, (depth(cam, position(path, r[2])),
                      h * el("polyline", "points" => p, NOFILL, stroke(TEAL, width)...)))
    end
    return items
end
joint(pg, X) = (q = pg(X); el("circle", "cx" => fmt(q[1]), "cy" => fmt(q[2]), "r" => 2.6,
                               "fill" => "white", stroke(TEAL, 1.2)...))

function svgdoc(body, wd, ht)
    head(start) = start ? "M8 0.6L0 4L8 7.4L6.2 4Z" : "M0 0.6L8 4L0 7.4L1.8 4Z"
    mk(id, c; start = false) =
        el("marker", "id" => id, "markerWidth" => 8, "markerHeight" => 8,
           "refX" => (start ? 1 : 7), "refY" => 4, "orient" => "auto",
           "markerUnits" => "userSpaceOnUse";
           body = el("path", "d" => head(start), "fill" => c))
    defs = join((mk("aE", E1C), mk("aG", GHOST), mk("aI", INK),
                 mk("aIs", INK; start = true)), "\n")
    return """<svg xmlns="http://www.w3.org/2000/svg" width="$(fmt(wd / 4))mm" \
height="$(fmt(ht / 4))mm" viewBox="0 0 $(fmt(wd)) $(fmt(ht))">
<defs>
$defs
</defs>
$(el("rect", "x" => 0, "y" => 0, "width" => fmt(wd), "height" => fmt(ht),
     "fill" => "white"))
<g stroke-linecap="round" stroke-linejoin="round">
$body
</g></svg>
"""
end

# Small triad at (x, y) on the page, with an arrow for each of `axes`.
function triad(cam, x, y; len = 14, axes = ("x", "y", "z"))
    out = String[]
    for (v, t) in (([1.0, 0, 0], "x"), ([0, 1.0, 0], "y"), ([0, 0, 1.0], "z"))
        t in axes || continue
        u = proj(cam, v)
        b = (x + len * u[1], y - len * u[2])
        push!(out, el("path", "d" => line((x, y), b), stroke(INK, 0.9)...,
                      "marker-end" => "url(#aI)", NOFILL))
        n = norm(collect(u))
        push!(out, math(b[1] + 7u[1] / n, b[2] - 7u[2] / n + 4, t; size = 11))
    end
    return join(out, "\n")
end

end # module SVG

end # module
