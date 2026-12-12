# =====================================================================
# test_helper.jl — plotting and logistics support for test_polarization.jl
# =====================================================================
#
# Everything visual lives here so the notebook cells can stay focused on the
# Bifrost API. The renderers implement a visual-technique catalog
# (§V2–V8): side-by-side variant rows, baseline-vs-modified overlays, ensemble
# scatters, the adaptive step-doubling panels, and the benchmark chart/table.
# Helpers here may be as abstract as convenient; readability lives in the
# notebook. The interactive 3D path inspector lives in `ext/PathInspectorExt.jl`
# (`inspect(path)`), a real package extension rather than test-only tooling.
#
# Usage from the notebook:
#
#     include("test_helper.jl")
#     using .DemoHelper

module DemoHelper

using LinearAlgebra
using Printf
using Markdown
using PlotlyBase

using Bifrost
using Bifrost.PathGeometry: Path, PlacedSegment, Nickname, _ArcConnector,
    sample_path, s_end, path_length, arc_length, position, total_spin

export dh_variant_row, dh_variant_row_2d, dh_overlay_compare, dh_expansion_compare,
    dh_try_build, dh_jones_to_stokes, dh_stokes_ensemble, dh_ensemble_scatter,
    dh_poincare_equatorial,
    dh_poincare_sphere, dh_stokes_bars,
    dh_adaptive_panels, dh_benchmark_chart, dh_benchmark_table,
    dh_temperature_ptf_row, dh_temperature_scatter_row,
    dh_frame_scene, dh_lines_vs_s, dh_gold_standard_row, dh_parameter_sweep,
    dh_propagation_sweep, inline_plot, inline_recipe_plot,
    jumpto_point_path

# ---------------------------------------------------------------------
# Palette and layout conventions.
# ---------------------------------------------------------------------

const COLOR_SUBJECT = "#e15555"   # red: the element under study
const COLOR_CONTEXT = "#66cc66"   # green: fixed context segments
const COLOR_FAINT   = "#555555"   # gray: incidental terminal connectors
const COLOR_BASE    = "#111111"   # black: baseline curve in overlays

const _DARK_BG  = "#111111"
const _LABEL_STYLE = (; showarrow = false, bgcolor = _DARK_BG, borderpad = 1)
const _DARK_AX  = attr(gridcolor = "#333", zerolinecolor = "#333", color = "#aaa")
# 3D scene axes also need their background panes darkened (the default template
# draws light panes that override scene.bgcolor).
const _DARK_AX3 = attr(gridcolor = "#333", zerolinecolor = "#333", color = "#aaa",
                       showbackground = true, backgroundcolor = _DARK_BG)

# Geometry is scalar-only (no `Particles` reach this layer), so every value
# `_nom` receives from path sampling is already a plain scalar.
_nom(x) = Float64(x)

"""
    _dark3d(title) -> Layout

Shared dark 3D scene layout: equal aspect, muted axes, legend styled for dark.
"""
function _dark3d(title::AbstractString; height::Int = 560, ranges = nothing,
                 camera_eye = nothing)
    xax = merge(_DARK_AX3, attr(title = "x (m)"))
    yax = merge(_DARK_AX3, attr(title = "y (m)"))
    zax = merge(_DARK_AX3, attr(title = "z (m)"))
    if ranges === nothing
        scene = attr(bgcolor = _DARK_BG, xaxis = xax, yaxis = yax, zaxis = zax,
                     aspectmode = "data")
    else
        # Fixed bounding box: axes never re-range as slider/cursor traces move.
        xr, yr, zr = ranges
        spans = (xr[2] - xr[1], yr[2] - yr[1], zr[2] - zr[1])
        m = max(spans...)
        scene = attr(bgcolor = _DARK_BG,
            xaxis = merge(xax, attr(range = [xr...], autorange = false)),
            yaxis = merge(yax, attr(range = [yr...], autorange = false)),
            zaxis = merge(zax, attr(range = [zr...], autorange = false)),
            aspectmode = "manual",
            aspectratio = attr(x = spans[1] / m, y = spans[2] / m, z = spans[3] / m))
    end
    # A larger camera eye distance zooms the initial view out. `camera_eye`
    # overrides Plotly's default eye of (1.25, 1.25, 1.25) when supplied.
    camera_eye === nothing ||
        (scene[:camera] = attr(eye = attr(x = camera_eye[1], y = camera_eye[2],
                                          z = camera_eye[3])))
    return Layout(
        title = attr(text = title, font = attr(color = "#eee", size = 15)),
        paper_bgcolor = _DARK_BG,
        scene = scene,
        height = height,
        margin = attr(l = 0, r = 0, t = 42, b = 0),
        legend = attr(font = attr(color = "#ddd")),
    )
end

function _dark2d(title::AbstractString; height::Int = 470)
    return Layout(
        title = attr(text = title, font = attr(color = "#eee", size = 15)),
        paper_bgcolor = _DARK_BG, plot_bgcolor = _DARK_BG,
        xaxis = merge(_DARK_AX, attr(title = "x (m)")),
        yaxis = merge(_DARK_AX, attr(title = "z (m)", scaleanchor = "x",
                                     scaleratio = 1)),
        height = height,
        margin = attr(l = 55, r = 15, t = 42, b = 45),
        legend = attr(font = attr(color = "#ddd")),
    )
end

function _light2d(title::AbstractString; height::Int = 470)
    return Layout(
        title = attr(text = title, font = attr(size = 15)),
        paper_bgcolor = "#fafafa", plot_bgcolor = "#fafafa",
        xaxis = attr(title = "x (m)", gridcolor = "#e5e5e5"),
        yaxis = attr(title = "z (m)", gridcolor = "#e5e5e5", scaleanchor = "x",
                     scaleratio = 1),
        height = height,
        margin = attr(l = 55, r = 15, t = 42, b = 45),
    )
end

# ---------------------------------------------------------------------
# Path access shims
# ---------------------------------------------------------------------

"""
    _placed(path) -> Vector{NamedTuple}

All placed segments of a built path in global order. Each entry carries the
segment, its global arc-length window `(s0, s1)`, its `Nickname` (or `""`),
and whether it is the path's terminal connector (a `_ArcConnector` that is the
last segment).
"""
function _placed(path::Path)
    out = NamedTuple[]
    for c in eachindex(path.seg)
        seg = path.seg[c].segment
        s0 = _nom(path.u0[c])
        push!(out, (segment = seg, s0 = s0, s1 = s0 + _nom(arc_length(seg)),
                    nickname = _nickname(seg),
                    terminal = c == lastindex(path.seg) && seg isa _ArcConnector))
    end
    return out
end

function _nickname(seg)
    if hasfield(typeof(seg), :meta)
        for m in seg.meta
            m isa Nickname && return String(m.label)
        end
    end
    return ""
end

"""
    _segment_curve(path, s0, s1; n = 96) -> (x, y, z)

Sample the global-frame centerline of one segment window.
"""
function _segment_curve(path, s0::Float64, s1::Float64; n::Int = 96)
    ss = range(s0, min(s1, _nom(s_end(path))); length = n)
    xs = Vector{Float64}(undef, n); ys = similar(xs); zs = similar(xs)
    for (i, s) in enumerate(ss)
        p = position(path, s)
        xs[i] = _nom(p[1]); ys[i] = _nom(p[2]); zs[i] = _nom(p[3])
    end
    return xs, ys, zs
end

"""
    _connector_frames(path) -> Vector{NamedTuple}

Construction frame at the entry of every `_ArcConnector` — the resolved form of a
`jumpto!`. Returns the global origin `o` and the two transverse construction axes `ex`
(local x = N) and `ey` (local y = B) there.
"""
function _connector_frames(path::Path)
    out = NamedTuple[]
    for ps in path.seg
        ps.segment isa _ArcConnector || continue
        F = ps.placement_frame
        push!(out, (o  = [_nom(ps.origin[d]) for d in 1:3],
                    ex = [_nom(F[d, 1]) for d in 1:3],
                    ey = [_nom(F[d, 2]) for d in 1:3]))
    end
    return out
end

# ---------------------------------------------------------------------
# Fixture builders
# ---------------------------------------------------------------------

"""
    jumpto_point_path(point) -> Path

Build a straight → `jumpto!(point)` → straight path, for sweeping the
connector's target point across the variant-row demos.
"""
function jumpto_point_path(point)
    pb = PathBuilder()
    straight!(pb; length = 1.0)
    jumpto!(pb; point = point)
    straight!(pb; length = 1.0)
    return build(pb)
end

# ---------------------------------------------------------------------
# V2 / V4 — side-by-side variant rows (3D and 2D)
# ---------------------------------------------------------------------

"""
    dh_variant_row(variants; spacing = 2.5, title = "", gray_terminal = false,
                   show_local_frame = false, frame_len = 0.5)

Side-by-side comparison of path variants in 3D. `variants` is a vector of
`(label, path, red)` where `red` lists 1-based placed-segment indices to draw
in the subject color (use `Int[]` for none). Variants are offset along +x by
`spacing`; non-red segments draw green; with `gray_terminal = true` the path's
terminal connector draws faint gray instead.

`show_local_frame = true` draws a `frame_len`-long orange/cyan arrow pair along
the local x/y construction axes at each connector entry (labeled once in the legend).
"""
function dh_variant_row(variants::Vector; spacing::Real = 2.5,
                     title::AbstractString = "", gray_terminal::Bool = false,
                     show_local_frame::Bool = false, frame_len::Real = 0.5,
                     height::Int = 410)
    traces = GenericTrace[]
    sx = Float64[]; sy = Float64[]; sz = Float64[]
    labels = PlotlyBase.PlotlyAttribute[]
    frame_legend = true   # show the local x/y legend entries only once
    for (k, (label, path, red)) in enumerate(variants)
        dx = (k - 1) * Float64(spacing)
        zmax = -Inf
        for (i, sg) in enumerate(_placed(path))
            x, y, z = _segment_curve(path, sg.s0, sg.s1)
            color = i in red ? COLOR_SUBJECT :
                    (gray_terminal && sg.terminal ? COLOR_FAINT : COLOR_CONTEXT)
            push!(traces, scatter3d(x = x .+ dx, y = y, z = z, mode = "lines",
                line = attr(color = color, width = 6),
                name = "$(label) — seg $(i)", showlegend = false))
            zmax = max(zmax, maximum(z))
        end
        if show_local_frame
            for fr in _connector_frames(path)
                for (v, col, nm) in ((fr.ex, "#ff9f1c", "local x"),
                                     (fr.ey, "#3bc9db", "local y"))
                    push!(traces, scatter3d(
                        x = [fr.o[1] + dx, fr.o[1] + dx + frame_len * v[1]],
                        y = [fr.o[2], fr.o[2] + frame_len * v[2]],
                        z = [fr.o[3], fr.o[3] + frame_len * v[3]],
                        mode = "lines+markers", line = attr(color = col, width = 5),
                        marker = attr(size = [0, 5], color = col, symbol = "diamond"),
                        name = nm, legendgroup = nm, showlegend = frame_legend,
                        hoverinfo = "skip"))
                end
                frame_legend = false
            end
        end
        p0 = position(path, 0.0)
        push!(sx, _nom(p0[1]) + dx); push!(sy, _nom(p0[2])); push!(sz, _nom(p0[3]))
        push!(labels, attr(; _LABEL_STYLE..., x = dx, y = 0, z = zmax, yshift = 14,
            text = String(label), font = attr(color = "#eee", size = 12)))
    end
    push!(traces, scatter3d(x = sx, y = sy, z = sz, mode = "markers",
        marker = attr(size = 5, color = COLOR_CONTEXT), name = "start",
        showlegend = false))
    # A nearly planar route can have a numerical span of 1e-16 m on one axis.
    # Give that axis a finite window before setting the physical aspect ratio.
    bounds = [extrema(v for trace in traces for v in trace[axis]) for axis in (:x,:y,:z)]
    span = maximum(hi-lo for (lo,hi) in bounds)
    ranges = map(bounds) do (lo,hi)
        mid = (hi+lo)/2
        half = max(0.12span, 0.58(hi-lo))
        (mid-half,mid+half)
    end
    layout = _dark3d(title; height, ranges, camera_eye=(0.25,-1.20,0.63))
    layout[:scene][:annotations] = labels
    return Plot(traces, layout)
end

"""
    dh_variant_row_2d(variants; spacing = 2.5, title = "")

The 2D (x–z plane) version of [`dh_variant_row`](@ref) for paths lying in y = 0:
variant columns offset along x, red/green semantic coloring, white dots at
segment ends, per-variant labels at the top.
"""
function dh_variant_row_2d(variants::Vector; spacing::Real = 2.5,
                        title::AbstractString = "", height::Int = 470)
    traces = GenericTrace[]
    annos = []
    ex = Float64[]; ez = Float64[]
    for (k, (label, path, red)) in enumerate(variants)
        dx = (k - 1) * Float64(spacing)
        zmax = -Inf
        for (i, sg) in enumerate(_placed(path))
            x, _, z = _segment_curve(path, sg.s0, sg.s1)
            color = i in red ? COLOR_SUBJECT : COLOR_CONTEXT
            push!(traces, scatter(x = x .+ dx, y = z, mode = "lines",
                line = attr(color = color, width = 2.5), showlegend = false,
                name = "$(label) — seg $(i)"))
            push!(ex, x[end] + dx); push!(ez, z[end])
            zmax = max(zmax, maximum(z))
        end
        p0 = position(path, 0.0)
        push!(traces, scatter(x = [_nom(p0[1]) + dx], y = [_nom(p0[3])],
            mode = "markers", marker = attr(size = 9, color = COLOR_CONTEXT),
            showlegend = false))
        push!(annos, attr(; _LABEL_STYLE..., x = dx, y = zmax, yshift = 16,
                          text = String(label), font = attr(color = "#ddd", size = 12)))
    end
    push!(traces, scatter(x = ex, y = ez, mode = "markers",
        marker = attr(size = 5, color = "#fff",
                      line = attr(color = "#000", width = 0.6)),
        showlegend = false))
    layout = _dark2d(title; height = height)
    layout[:annotations] = annos
    return Plot(traces, layout)
end

# ---------------------------------------------------------------------
# V3 — baseline-vs-modified overlay (2D, x–z)
# ---------------------------------------------------------------------

"""
    dh_overlay_compare(baseline, modified; title = "", legend = :topleft)

Overlay two built paths in the x–z plane on a light background: baseline
black, modified red, open circles at every placed-segment boundary, and a
legend reporting both total lengths and the percent change.
"""
function dh_overlay_compare(baseline, modified; title::AbstractString = "",
                         legend::Symbol = :topleft, height::Int = 470)
    Lb = _nom(path_length(baseline))
    Lm = _nom(path_length(modified))
    fractional_change = (Lm - Lb) / Lb
    change = abs(fractional_change) < 1e-5 ? @sprintf("ΔL = %+.3f µm", 1e6 * (Lm - Lb)) :
                                             @sprintf("ΔL = %+.1f%%", 100 * fractional_change)
    traces = GenericTrace[]
    for (path, color, name) in (
        (baseline, COLOR_BASE, @sprintf("baseline:  L = %.4f m", Lb)),
        (modified, COLOR_SUBJECT,
         @sprintf("modified:  L = %.4f m  (%s)", Lm, change)),
    )
        first_seg = true
        ex = Float64[]; ez = Float64[]
        for sg in _placed(path)
            x, _, z = _segment_curve(path, sg.s0, sg.s1)
            push!(traces, scatter(x = x, y = z, mode = "lines",
                line = attr(color = color, width = 2.5), name = name,
                legendgroup = name, showlegend = first_seg))
            append!(ex, (x[1], x[end])); append!(ez, (z[1], z[end]))
            first_seg = false
        end
        push!(traces, scatter(x = ex, y = ez, mode = "markers",
            marker = attr(size = 6, color = "#fafafa",
                          line = attr(color = color, width = 1.5)),
            legendgroup = name, showlegend = false))
    end
    layout = _light2d(title; height = height)
    layout[:legend] = legend === :bottomright ?
        attr(x = 0.98, y = 0.02, xanchor = "right", yanchor = "bottom",
             bgcolor = "rgba(255,255,255,0.8)") :
        attr(x = 0.02, y = 0.98, xanchor = "left", yanchor = "top",
             bgcolor = "rgba(255,255,255,0.8)")
    return Plot(traces, layout)
end

"""Plot the two centerlines at true scale and their separation along the reference path."""
function dh_expansion_compare(baseline::Path, warm::Path)
    # The two paths realize the same authored segments. Match points by fractional
    # arc length within each segment so joins and the fixed waypoint correspond.
    function sample_segments(path)
        limits = [path.u0; s_end(path)]
        s = reduce(vcat, (range(limits[i], limits[i + 1]; length = 251)
                          for i in eachindex(path.seg)))
        return (; s, r = position.(Ref(path), s))
    end
    cold, hot = sample_segments(baseline), sample_segments(warm)
    separation = 1e6 .* norm.(hot.r .- cold.r)
    added_length = 1e6 * (path_length(warm) - path_length(baseline))

    p = Plot(Layout(Subplots(rows = 2, cols = 1, row_heights = [0.55, 0.45],
                             vertical_spacing = 0.19)))
    # Draw the narrower dashes last so the solid warm path shows in each gap.
    for (points, name, line) in (
        (hot.r, "Warm (+1 K)", attr(color = COLOR_SUBJECT, width = 4)),
        (cold.r, "Baseline", attr(color = COLOR_BASE, width = 2, dash = "dash")),
    )
        add_trace!(p, scatter(x = first.(points), y = last.(points), name = name,
                              mode = "lines", line = line), row = 1, col = 1)
    end
    add_trace!(p, scatter(x = cold.s, y = separation, mode = "lines", showlegend = false,
        line = attr(color = "#226698", width = 2.5), name = "Separation",
        hovertemplate = "s = %{x:.3f} m<br>Separation = %{y:.3f} µm<extra></extra>"),
        row = 2, col = 1)
    target = last(cold.r)
    add_trace!(p, scatter(x = [target[1]], y = [target[3]], mode = "markers+text",
        text = ["Fixed waypoint"], textposition = "bottom left", showlegend = false,
        marker = attr(size = 7, color = "white", line = attr(color = COLOR_BASE, width = 1.5)),
        hoverinfo = "skip"), row = 1, col = 1)
    relayout!(p, template = "plotly_white", height = 650,
        title = attr(text = @sprintf("Fixed waypoint · added length %+.3f µm", added_length),
                     font = attr(size = 15), x = 0.03),
        legend = attr(orientation = "h", x = 0, y = 1.025, yanchor = "bottom"),
        margin = attr(l = 75, r = 25, t = 78, b = 62),
        xaxis = attr(title = "x (m)", constrain = "domain", zeroline = false),
        yaxis = attr(title = "z (m)", scaleanchor = "x", scaleratio = 1),
        xaxis2 = attr(title = "Baseline arc length (m)", range = [0, last(cold.s)]),
        yaxis2 = attr(title = "Path separation (µm)", rangemode = "tozero"))
    return p
end

# ---------------------------------------------------------------------
# V5 — failure-tolerant sweeps
# ---------------------------------------------------------------------

"""
    dh_try_build(f) -> (value, error)

Run the zero-argument builder `f`, returning `(result, nothing)` on success or
`(nothing, err)` if the build throws (e.g. a `min_bend_radius` infeasibility).
"""
function dh_try_build(f)
    try
        return (f(), nothing)
    catch err
        err isa Bifrost.PathGeometry.BuildSiteError &&
            err.cause isa Bifrost.PathGeometry.ConnectorInfeasibleError || rethrow()
        return (nothing, err)
    end
end

# ---------------------------------------------------------------------
# V6 — ensemble post-processing and scatter plots
# ---------------------------------------------------------------------

"""
    dh_jones_to_stokes(J; input = [1, 0]) -> NamedTuple

Apply a scalar `ComplexF64` Jones matrix to `input`, normalize, and return
`(s1, s2, s3, dlp, angle_deg)` where `dlp = hypot(s1, s2)` and `angle_deg` is
the linear polarization angle folded to [0°, 180°).
"""
function dh_jones_to_stokes(J::AbstractMatrix; input = ComplexF64[1.0, 0.0])
    ψ = Matrix{ComplexF64}(J) * ComplexF64.(input)
    intensity, q, u, v = stokes(JonesVector(ψ))
    s1, s2, s3 = q / intensity, u / intensity, v / intensity
    return (s1 = s1, s2 = s2, s3 = s3, dlp = hypot(s1, s2),
            angle_deg = mod(0.5 * atan(s2, s1) * 180 / π, 180.0))
end

_particle(x::Real, k::Int) =
    hasfield(typeof(x), :particles) ? getfield(x, :particles)[k] : Float64(x)
_particle(z::Complex, k::Int) =
    complex(_particle(real(z), k), _particle(imag(z), k))

"""
    dh_stokes_ensemble(J_p; input = [1, 0]) -> NamedTuple of vectors

Slice a Jones matrix with MCM `Particles` entries into its per-particle scalar
matrices and convert each to Stokes observables. Returns
`(s1, s2, s3, dlp, angle_deg, N)`.
"""
function dh_stokes_ensemble(J_p::AbstractMatrix; input = ComplexF64[1.0, 0.0])
    r = real(J_p[1, 1])
    N = hasfield(typeof(r), :particles) ? length(getfield(r, :particles)) : 1
    s1 = zeros(N); s2 = zeros(N); s3 = zeros(N)
    dlp = zeros(N); ang = zeros(N)
    for k in 1:N
        Jk = ComplexF64[_particle(J_p[1, 1], k) _particle(J_p[1, 2], k);
                        _particle(J_p[2, 1], k) _particle(J_p[2, 2], k)]
        st = dh_jones_to_stokes(Jk; input = input)
        s1[k] = st.s1; s2[k] = st.s2; s3[k] = st.s3
        dlp[k] = st.dlp; ang[k] = st.angle_deg
    end
    return (s1 = s1, s2 = s2, s3 = s3, dlp = dlp, angle_deg = ang, N = N)
end

"""
    dh_ensemble_scatter(x, series; color = x, title, xlab, ylab, yrange = nothing)

Scatter one or more observables against an uncertain input, marker color
encoding `color` (Viridis). `series` is a vector of `(name, values)` pairs.
"""
function dh_ensemble_scatter(x::AbstractVector, series::Vector;
                          color = x, title::AbstractString = "",
                          xlab::AbstractString = "Temperature (°C)",
                          ylab::AbstractString = "", yrange = nothing,
                          height::Int = 430)
    traces = GenericTrace[]
    for (j, (name, y)) in enumerate(series)
        push!(traces, scatter(x = x, y = y, mode = "markers", name = String(name),
            marker = attr(size = 5, color = color, colorscale = "Viridis",
                          opacity = 0.85, showscale = j == 1,
                          colorbar = attr(title = "T (°C)",
                                          tickfont = attr(color = "#ccc"))),
            ))
    end
    layout = Layout(
        title = attr(text = title, font = attr(color = "#ddd", size = 14)),
        paper_bgcolor = "#1a1a1a", plot_bgcolor = "#1a1a1a",
        font = attr(color = "#ccc"),
        xaxis = merge(_DARK_AX, attr(title = xlab)),
        yaxis = merge(_DARK_AX, attr(title = ylab)),
        height = height, margin = attr(l = 60, r = 20, t = 45, b = 50),
    )
    yrange === nothing || (layout[:yaxis][:range] = yrange)
    return Plot(traces, layout)
end

"""
    dh_poincare_equatorial(s1, s2; color, title = "") -> Plot

S1–S2 equatorial projection of the Poincaré sphere: per-particle markers
colored by the uncertain input, axes locked to [−1, 1] at unit aspect, with
the unit circle (fully polarized linear states) drawn for reference.
"""
function dh_poincare_equatorial(s1::AbstractVector, s2::AbstractVector;
                             color = nothing, title::AbstractString = "",
                             height::Int = 470)
    θ = range(0, 2π; length = 181)
    traces = GenericTrace[
        scatter(x = cos.(θ), y = sin.(θ), mode = "lines",
                line = attr(color = "#444", width = 1), showlegend = false,
                hoverinfo = "skip"),
        scatter(x = s1, y = s2, mode = "markers",
            marker = attr(size = 5, color = color, colorscale = "Viridis",
                          opacity = 0.8, showscale = color !== nothing,
                          colorbar = attr(title = "T (°C)",
                                          tickfont = attr(color = "#ccc"))),
            showlegend = false),
    ]
    layout = Layout(
        title = attr(text = title, font = attr(color = "#ddd", size = 14)),
        paper_bgcolor = "#1a1a1a", plot_bgcolor = "#1a1a1a",
        font = attr(color = "#ccc"),
        xaxis = merge(_DARK_AX, attr(title = "S1", range = [-1.05, 1.05])),
        yaxis = merge(_DARK_AX, attr(title = "S2", range = [-1.05, 1.05],
                                     scaleanchor = "x", scaleratio = 1)),
        height = height, margin = attr(l = 60, r = 20, t = 45, b = 50),
    )
    return Plot(traces, layout)
end

# The translucent unit shell and three principal great circles.
function _poincare_static_traces()
    traces = GenericTrace[]

    nu, nv = 60, 30
    us = range(0, 2π; length = nu)
    vs = range(0, π; length = nv)
    sx = [sin(v) * cos(u) for v in vs, u in us]
    sy = [sin(v) * sin(u) for v in vs, u in us]
    sz = [cos(v) for v in vs, u in us]
    push!(traces, surface(x = sx, y = sy, z = sz, opacity = 0.12, showscale = false,
        colorscale = [[0.0, "#4a6a8a"], [1.0, "#4a6a8a"]], hoverinfo = "skip"))

    ϕ = range(0, 2π; length = 181)
    o = zeros(length(ϕ))
    for (cx, cy, cz) in ((cos.(ϕ), sin.(ϕ), o), (cos.(ϕ), o, sin.(ϕ)),
                         (o, cos.(ϕ), sin.(ϕ)))
        push!(traces, scatter3d(x = cx, y = cy, z = cz, mode = "lines",
            line = attr(color = "#555", width = 2), hoverinfo = "skip",
            showlegend = false))
    end

    return traces
end

"""
    dh_poincare_sphere(trajectories; markers = [], title = "", height = 620,
                       colorbar_title = "paddle angle (°)")

Interactive 3D Poincaré sphere with a translucent shell, the three principal
great circles, and the canonical H/V/D/A/R/L axis labels. `trajectories` is a
vector of named tuples `(s1, s2, s3, param, name)`; each is drawn as a
parameter-colored marker trail joined by a faint line. `markers` is a vector of
`(s1, s2, s3, name)` landmark states drawn as labeled points.

The axis labels follow the conventions of `Bifrost.PolarizationMath` (right-circular
`R` at the north pole): `H`/`V` on `±S1`, `D`/`A` on `±S2`, and `R`/`L` on `±S3`.
"""
function dh_poincare_sphere(trajectories::AbstractVector; markers = [],
                            title::AbstractString = "", height::Int = 620,
                            colorbar_title::AbstractString = "paddle angle (°)")
    traces = _poincare_static_traces()
    poles = (("H", 1, 0, 0), ("V", -1, 0, 0), ("D", 0, 1, 0), ("A", 0, -1, 0),
             ("R", 0, 0, 1), ("L", 0, 0, -1))
    labels = [attr(; _LABEL_STYLE..., x = 1.18x, y = 1.18y, z = 1.18z, text = name,
                   font = attr(color = "#ddd", size = 15)) for (name, x, y, z) in poles]

    # Parameter-colored trajectories.
    for (j, tr) in enumerate(trajectories)
        push!(traces, scatter3d(x = tr.s1, y = tr.s2, z = tr.s3, mode = "markers+lines",
            name = String(tr.name),
            line = attr(color = "#888", width = 2),
            marker = attr(size = 5, symbol = isodd(j) ? "circle" : "diamond",
                          color = tr.param, colorscale = "Viridis",
                          showscale = j == 1,
                          colorbar = attr(title = attr(text = colorbar_title,
                                              font = attr(color = "#ddd")), len = 0.78,
                                          tickfont = attr(color = "#ccc")))))
    end

    # Labeled landmark states.
    for m in markers
        push!(traces, scatter3d(x = [m.s1], y = [m.s2], z = [m.s3],
            mode = "markers", text = [String(m.name)],
            marker = attr(size = 7, color = "#f5c542"),
            hoverinfo = "text", showlegend = false))
        push!(labels, attr(; _LABEL_STYLE..., x = m.s1, y = m.s2, z = m.s3,
                           text = String(m.name), xanchor = "left", xshift = 6,
                           font = attr(color = "#f5c542", size = 13)))
    end

    ax = attr(showgrid = false, zeroline = false, showticklabels = false,
              showbackground = false, title = "", range = [-1.25, 1.25])
    layout = Layout(
        title = attr(text = title, font = attr(color = "#eee", size = 15)),
        paper_bgcolor = _DARK_BG,
        scene = attr(bgcolor = _DARK_BG, xaxis = ax, yaxis = ax, zaxis = ax,
                     aspectmode = "cube", annotations = labels,
                     camera = attr(eye = attr(x = 1.18, y = 1.18, z = 0.88))),
        height = height, margin = attr(l = 0, r = 0, t = 42, b = 0),
        legend = attr(font = attr(color = "#ddd"), x = 0.0, y = 1.0,
                      xanchor = "left", yanchor = "top",
                      bgcolor = "rgba(0,0,0,0)"),
    )
    return Plot(traces, layout)
end

"""
    dh_stokes_bars(s1, s2, s3; title = "", height = 360) -> Plot

Three static bar gauges for one Jones-to-Stokes result: S1 (H/V), S2 (D/A),
and S3 (R/L). There is no interactive control — to see a different
fiber/launch state, change the arguments in the notebook cell (e.g. the
paddle angles feeding the upstream propagation request) and re-run it.
"""
function dh_stokes_bars(s1::Real, s2::Real, s3::Real;
                     title::AbstractString = "", height::Int = 360)
    # (Stokes component, positive-end label, negative-end label, domain, value).
    axes = (
        (label = "S1  (H ↔ V)", pos = "H", neg = "V", val = Float64(s1),
         xd = (0.00, 0.30)),
        (label = "S2  (D ↔ A)", pos = "D", neg = "A", val = Float64(s2),
         xd = (0.36, 0.64)),
        (label = "S3  (R ↔ L)", pos = "R", neg = "L", val = Float64(s3),
         xd = (0.70, 1.00)),
    )
    bar_color = "#f5c542"

    traces = GenericTrace[]
    layout_axes = Dict{Symbol, Any}()
    annotations = []
    for (k, a) in enumerate(axes)
        suffix = k == 1 ? "" : string(k)
        push!(traces, bar(x = [""], y = [a.val], width = [0.5],
            marker = attr(color = bar_color), showlegend = false,
            xaxis = "x" * suffix, yaxis = "y" * suffix))
        layout_axes[Symbol(:xaxis, suffix)] = attr(domain = [a.xd[1], a.xd[2]],
            showticklabels = false, ticks = "", showgrid = false, zeroline = false,
            title = attr(text = a.label, font = attr(color = "#ddd", size = 12)))
        layout_axes[Symbol(:yaxis, suffix)] = attr(range = [-1.15, 1.15],
            anchor = "x" * suffix, zeroline = true, zerolinecolor = "#666",
            zerolinewidth = 1, gridcolor = "#333", tickvals = [-1, 0, 1],
            color = "#aaa")
        push!(annotations, attr(x = 0, y = 1.08, xref = "x" * suffix, yref = "y" * suffix,
            text = a.pos, showarrow = false, font = attr(color = "#ddd", size = 14)))
        push!(annotations, attr(x = 0, y = -1.08, xref = "x" * suffix, yref = "y" * suffix,
            text = a.neg, showarrow = false, font = attr(color = "#ddd", size = 14)))
    end

    layout = Layout(;
        title = attr(text = title, font = attr(color = "#eee", size = 15)),
        paper_bgcolor = _DARK_BG, plot_bgcolor = _DARK_BG,
        height = height, margin = attr(l = 40, r = 20, t = 60, b = 20),
        showlegend = false, annotations = annotations,
        layout_axes...,
    )
    return Plot(traces, layout)
end

# ---------------------------------------------------------------------
# V7 — adaptive step-doubling panels
# ---------------------------------------------------------------------

"""
    dh_adaptive_panels(records, K_norm, s0, s1; rtol, atol, components = [])

Three stacked panels over arc length for `collect_adaptive_steps` output:
(1) step size h (log y) — accepted green dots, rejected red ✕, scaled ‖K(s)‖
as a shaded band; (2) err/tol per trial (log y) with the acceptance threshold
dashed at 1; (3) the generator's labeled component coefficients.
`components` is a vector of `(label, fn, color)`.
"""
function dh_adaptive_panels(records::Vector, K_norm, s0::Real, s1::Real;
                         rtol::Float64 = 1e-6, atol::Float64 = 1e-9,
                         components::Vector = [], height::Int = 760,
                         title::AbstractString = "Adaptive step-doubling")
    acc = [r for r in records if r.accepted]
    rej = [r for r in records if !r.accepted]
    ss  = collect(range(Float64(s0), Float64(s1); length = 481))
    Kn  = [Float64(K_norm(s)) for s in ss]
    hmax = maximum(r.h for r in records)
    hmin = minimum(r.h for r in records)
    # Clamp the shaded band away from zero so the log axis keeps a sane range.
    band = max.(Kn ./ maximum(Kn) .* hmax, 0.5 * hmin)

    p = Plot(Layout(Subplots(rows = 3, cols = 1, shared_xaxes = true,
                      vertical_spacing = 0.06,
                      row_heights = [0.42, 0.33, 0.25])))
    add_trace!(p, scatter(x = ss, y = band, mode = "lines", fill = "tozeroy",
        line = attr(color = "rgba(120,150,220,0.5)", width = 1),
        fillcolor = "rgba(120,150,220,0.15)", name = "‖K(s)‖ (scaled)"),
        row = 1, col = 1)
    add_trace!(p, scatter(x = [r.s_start for r in acc], y = [r.h for r in acc],
        mode = "markers", marker = attr(size = 5, color = "#2ca02c"),
        name = "accepted step"), row = 1, col = 1)
    add_trace!(p, scatter(x = [r.s_start for r in rej], y = [r.h for r in rej],
        mode = "markers",
        marker = attr(size = 7, color = "#8b1a1a", symbol = "x"),
        name = "rejected step"), row = 1, col = 1)

    ratio(r) = r.err_abs / r.tol
    add_trace!(p, scatter(x = [r.s_start for r in acc], y = ratio.(acc),
        mode = "markers", marker = attr(size = 4, color = "#2ca02c"),
        name = "err/tol (accepted)", showlegend = false), row = 2, col = 1)
    add_trace!(p, scatter(x = [r.s_start for r in rej], y = ratio.(rej),
        mode = "markers", marker = attr(size = 5, color = "#d62728"),
        name = "err/tol (rejected)", showlegend = false), row = 2, col = 1)
    add_trace!(p, scatter(x = [Float64(s0), Float64(s1)], y = [1.0, 1.0],
        mode = "lines", line = attr(color = "#888", dash = "dash", width = 1),
        name = "threshold (err = tol)"), row = 2, col = 1)

    for (label, fn, color) in components
        add_trace!(p, scatter(x = ss, y = [Float64(fn(s)) for s in ss],
            mode = "lines", line = attr(color = color, width = 2),
            name = String(label)), row = 3, col = 1)
    end

    relayout!(p, height = height, title = attr(text = title),
        template = "plotly_white",
        legend = attr(orientation = "h", y = -0.08),
        yaxis  = attr(type = "log", title = "step size h"),
        yaxis2 = attr(type = "log", title = "err / tol"),
        yaxis3 = attr(title = "coefficient"),
        xaxis3 = attr(title = "s (arc length)"))
    return p
end

# ---------------------------------------------------------------------
# V8 — benchmark chart and table
# ---------------------------------------------------------------------

"""
    dh_benchmark_chart(results; title = "") -> Plot

Grouped log-scale bars of first-call (JIT + run) vs steady-state wall time.
`results` is a vector of NamedTuples `(label, n_particles, first_ms,
steady_ms)` as produced by the benchmark cells.
"""
function dh_benchmark_chart(results::Vector; title::AbstractString = "")
    labels = [String(r.label) for r in results]
    p = Plot([
        bar(x = labels, y = [r.first_ms for r in results],
            name = "first-call (JIT + run)", marker_color = "#55aaff"),
        bar(x = labels, y = [r.steady_ms for r in results],
            name = "steady-state (post-JIT min)", marker_color = "#ff8800"),
    ], Layout(
        title = attr(text = title, font = attr(color = "#ddd", size = 14)),
        paper_bgcolor = "#1a1a1a", plot_bgcolor = "#1a1a1a",
        font = attr(color = "#ccc"), barmode = "group",
        xaxis = _DARK_AX,
        yaxis = merge(_DARK_AX, attr(title = "wall time (ms)", type = "log")),
        height = 430, margin = attr(l = 65, r = 20, t = 45, b = 80),
        legend = attr(font = attr(color = "#ccc")),
    ))
    return p
end

"""
    dh_benchmark_table(results) -> Markdown.MD

Markdown table of benchmark numbers with ratios against the first row.
"""
function dh_benchmark_table(results::Vector)
    io = IOBuffer()
    println(io, "| Variant | N particles | First-call (ms) | Steady-state (ms) ",
                "| First ratio | Steady ratio |")
    println(io, "| --- | --- | --- | --- | --- | --- |")
    for r in results
        @printf(io, "| %s | %s | %.1f | %.3f | %.1f× | %.1f× |\n",
                r.label, r.n_particles == 0 ? "—" : string(r.n_particles),
                r.first_ms, r.steady_ms,
                r.first_ms / results[1].first_ms,
                r.steady_ms / results[1].steady_ms)
    end
    return Markdown.parse(String(take!(io)))
end


# ---------------------------------------------------------------------
# V6 (legacy format) — MCM temperature rows, mirroring demo3mcm's layout
# ---------------------------------------------------------------------

"""
    dh_temperature_ptf_row(T_C, st; title = "") -> Plot

Two side-by-side panels in the legacy demo3mcm format: linear polarization
angle vs temperature (Viridis, shared colorbar) and S1/S2/S3/DLP vs
temperature (per-series Reds/Greens/Blues/Oranges colorscales, DLP as
diamonds). `st` is the named tuple from [`dh_stokes_ensemble`](@ref).
"""
function dh_temperature_ptf_row(T_C::AbstractVector, st; title::AbstractString = "")
    p = Plot(Layout(Subplots(rows = 2, cols = 1, vertical_spacing = 0.19,
        subplot_titles = reshape(["Linear polarization angle vs T"; "Stokes parameters vs T"],2,1))))
    add_trace!(p, scatter(x = T_C, y = st.angle_deg, mode = "markers",
        marker = attr(size = 6, color = T_C, colorscale = "Viridis",
                      opacity = 0.85,
                      showscale = false),
        name = "pol. angle", showlegend = false), row = 1, col = 1)
    series = (("S1", st.s1, "Reds", "circle"), ("S2", st.s2, "Greens", "circle"),
              ("S3", st.s3, "Blues", "circle"), ("DLP", st.dlp, "Oranges", "diamond"))
    for (nm, y, cs, sym) in series
        add_trace!(p, scatter(x = T_C, y = y, mode = "markers", name = nm,
            marker = attr(size = 6, color = T_C, colorscale = cs, opacity = 0.85,
                          symbol = sym)), row = 2, col = 1)
    end
    relayout!(p, height = 670, paper_bgcolor = "#1a1a1a", plot_bgcolor = "#1a1a1a",
        font = attr(color = "#ccc"), title = attr(text = title),
        legend = attr(font = attr(color = "#ccc"), x = 1.0, y = 1.0),
        xaxis  = merge(_DARK_AX, attr(title = "Temperature (°C)")),
        xaxis2 = merge(_DARK_AX, attr(title = "Temperature (°C)")),
        yaxis  = merge(_DARK_AX, attr(title = "Angle (deg)")),
        yaxis2 = merge(_DARK_AX, attr(title = "Stokes parameter / DLP",
                                      range = [-1, 1])))
    return p
end

"""
    dh_temperature_scatter_row(T_C, st; title = "") -> Plot

Two side-by-side panels in the legacy demo3mcm scatter format: polarization
angle vs temperature, and the Poincaré equatorial projection (S1–S2, unit
circle for reference, axes locked to [−1, 1] at unit aspect), both colored by
temperature.
"""
function dh_temperature_scatter_row(T_C::AbstractVector, st;
                                    title::AbstractString = "")
    p = Plot(Layout(Subplots(rows = 2, cols = 1, vertical_spacing = 0.19,
        subplot_titles = reshape(["Polarization angle vs T (MCM scatter)"; "Equatorial projection"],2,1))))
    add_trace!(p, scatter(x = T_C, y = st.angle_deg, mode = "markers",
        marker = attr(size = 4, color = T_C, colorscale = "Viridis",
                      opacity = 0.7,
                      showscale = false),
        showlegend = false), row = 1, col = 1)
    θ = range(0, 2π; length = 181)
    add_trace!(p, scatter(x = cos.(θ), y = sin.(θ), mode = "lines",
        line = attr(color = "#444", width = 1), hoverinfo = "skip",
        showlegend = false), row = 2, col = 1)
    add_trace!(p, scatter(x = st.s1, y = st.s2, mode = "markers",
        marker = attr(size = 7, color = T_C, colorscale = "Viridis",
                      line = attr(color = "#ccc", width = 0.6),
                      showscale = true, colorbar = attr(title = "°C", len = 0.4, y = 0.2)),
        showlegend = false), row = 2, col = 1)
    relayout!(p, height = 670, paper_bgcolor = "#1a1a1a", plot_bgcolor = "#1a1a1a",
        font = attr(color = "#ccc"), title = attr(text = title),
        xaxis  = merge(_DARK_AX, attr(title = "Temperature (°C)")),
        yaxis  = merge(_DARK_AX, attr(title = "Angle (deg)")),
        xaxis2 = merge(_DARK_AX, attr(title = "S1", range = [-1.05, 1.05])),
        yaxis2 = merge(_DARK_AX, attr(title = "S2", range = [-1.05, 1.05],
                                      scaleanchor = "x2", scaleratio = 1)))
    return p
end

# ---------------------------------------------------------------------
# Transported-frame demos (§12): 3D frame scenes and lines-over-s panels
# ---------------------------------------------------------------------

"""
    dh_frame_scene(centerlines, glyphs; title = "", height = 540) -> Plot

3D scene for transported-frame demos. `centerlines` is a vector of
`(name, color, xs, ys, zs)` polylines; `glyphs` is a vector of
`(name, color, rs, vs, scale)` vector-glyph sets drawing short segments
`r → r + scale·v̂` (unit-normalized; entries whose `v` is `NaN` or near zero are
skipped — e.g. the Frenet normal on a straight segment). Dark, data aspect.

Where two glyph sets draw the same segment (same anchor and direction, so one
color would hide the other), both are rendered as interleaved data-space dashes
with opposite phase — alternating colors reveal the overlap. Glyph segments with
no overlap stay solid. This is automatic; there is no flag to disable it.
"""
function dh_frame_scene(centerlines, glyphs; title::AbstractString = "",
                        height::Int = 540)
    traces = GenericTrace[]
    for (name, color, xs, ys, zs) in centerlines
        push!(traces, scatter3d(x = xs, y = ys, z = zs, mode = "lines",
            line = attr(color = color, width = 4), name = name))
    end

    # Drawn segments (p0 → p1) per glyph set, skipping NaN/near-zero vectors.
    segs = map(glyphs) do (_, _, rs, vs, scale)
        out = NTuple{2,NTuple{3,Float64}}[]
        for (r, v) in zip(rs, vs)
            any(isnan, v) && continue
            nrm = sqrt(sum(abs2, v)); nrm < 1e-12 && continue
            v̂ = v ./ nrm
            p0 = (Float64(r[1]), Float64(r[2]), Float64(r[3]))
            p1 = (p0[1] + scale * v̂[1], p0[2] + scale * v̂[2], p0[3] + scale * v̂[3])
            push!(out, (p0, p1))
        end
        out
    end

    _dist(a, b) = sqrt((a[1] - b[1])^2 + (a[2] - b[2])^2 + (a[3] - b[3])^2)
    _seglen(seg) = _dist(seg[1], seg[2])
    _lerp(a, b, t) = (a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2]),
                      a[3] + t * (b[3] - a[3]))

    # Two segments overlap when both endpoints coincide within 10% of length.
    function _overlaps(seg, gi)
        for gj in eachindex(segs)
            gj == gi && continue
            for other in segs[gj]
                tol = 0.1 * max(_seglen(seg), _seglen(other))
                if _dist(seg[1], other[1]) < tol && _dist(seg[2], other[2]) < tol
                    return true
                end
            end
        end
        return false
    end

    ngly = length(glyphs)
    dashes_per_set = 4
    nsub = dashes_per_set * max(ngly, 1)  # subpieces per overlapping segment
    for gi in eachindex(glyphs)
        name, color, _, _, _ = glyphs[gi]
        # `nothing` (JSON null) breaks the line between glyphs; JSON rejects NaN.
        gx = Union{Float64, Nothing}[]; gy = similar(gx); gz = similar(gx)
        for seg in segs[gi]
            if _overlaps(seg, gi)
                # Phased dash: this set draws subpieces k with k mod ngly == gi-1,
                # so overlapping sets never share a subpiece (opposite phase).
                for k in 0:(nsub - 1)
                    (k % ngly) == (gi - 1) || continue
                    a = _lerp(seg[1], seg[2], k / nsub)
                    b = _lerp(seg[1], seg[2], (k + 1) / nsub)
                    append!(gx, (a[1], b[1], nothing))
                    append!(gy, (a[2], b[2], nothing))
                    append!(gz, (a[3], b[3], nothing))
                end
            else
                append!(gx, (seg[1][1], seg[2][1], nothing))
                append!(gy, (seg[1][2], seg[2][2], nothing))
                append!(gz, (seg[1][3], seg[2][3], nothing))
            end
        end
        push!(traces, scatter3d(x = gx, y = gy, z = gz, mode = "lines",
            line = attr(color = color, width = 3), name = name))
    end
    return Plot(traces, _dark3d(title; height = height))
end

"""
    dh_lines_vs_s(s, primary; secondary = (), title = "", ylabel = "",
                  y2label = nothing, height = 420) -> Plot

Line panel over arc length `s`. `primary` is a vector of `(name, y)` or
`(name, y, dash)` traces on the left axis; `secondary` likewise on a right
(overlaying) axis. `dash` is a Plotly dash style ("solid" default). Dark theme.
"""
function dh_lines_vs_s(s, primary; secondary = (), title::AbstractString = "",
                       ylabel::AbstractString = "", y2label = nothing,
                       height::Int = 420)
    _dash(t) = length(t) >= 3 ? t[3] : "solid"
    traces = GenericTrace[]
    for t in primary
        push!(traces, scatter(x = s, y = t[2], mode = "lines", name = t[1],
            line = attr(width = 2, dash = _dash(t))))
    end
    for t in secondary
        push!(traces, scatter(x = s, y = t[2], mode = "lines", name = t[1],
            yaxis = "y2", line = attr(width = 2, dash = _dash(t))))
    end
    base = (title = attr(text = title, font = attr(color = "#eee", size = 15)),
            paper_bgcolor = _DARK_BG, plot_bgcolor = _DARK_BG,
            xaxis = merge(_DARK_AX, attr(title = "s (m)")),
            yaxis = merge(_DARK_AX, attr(title = ylabel)),
            height = height, margin = attr(l = 60, r = 60, t = 42, b = 45),
            legend = attr(font = attr(color = "#ddd"), orientation = "h"))
    lyt = y2label === nothing ? Layout(; base...) :
          Layout(; base...,
                 yaxis2 = merge(_DARK_AX, attr(title = string(y2label),
                                               overlaying = "y", side = "right")))
    return Plot(traces, lyt)
end

# ---------------------------------------------------------------------
# V12 — segment-local "gold standard": MCM ensemble vs scalar rebuilds
# ---------------------------------------------------------------------

"""
    dh_gold_standard_row(x, mcm, scalar, resid; title = "", xlab = "ΔT (K)",
                         ylab = "DGD (fs)", height = 520) -> Plot

Two stacked panels for the reference-coordinate gold standard. Top: a scalar
output from a *single* MCM ensemble propagation (`mcm`, filled red markers)
overlaid on the same output from fibers rebuilt and propagated one particle at a
time (`scalar`, open markers), against the uncertain input `x`. Bottom: the
per-particle Jones residual `resid` between the two on a log axis. An exact
per-segment reparametrization pins the residual at the solver floor; a
nominalized solved connector lifts it orders of magnitude higher. Dark theme.
"""
function dh_gold_standard_row(x, mcm, scalar, resid; title::AbstractString = "",
                              xlab::AbstractString = "ΔT (K)",
                              ylab::AbstractString = "DGD (fs)", height::Int = 520)
    p = Plot(Layout(Subplots(rows = 2, cols = 1, shared_xaxes = true,
                      vertical_spacing = 0.10, row_heights = [0.60, 0.40])))
    add_trace!(p, scatter(x = x, y = mcm, mode = "markers",
        name = "MCM ensemble (one propagation)",
        marker = attr(size = 13, color = COLOR_SUBJECT, opacity = 0.80)),
        row = 1, col = 1)
    add_trace!(p, scatter(x = x, y = scalar, mode = "markers",
        name = "per-particle scalar rebuilds",
        marker = attr(size = 8, symbol = "circle-open",
                      line = attr(width = 2, color = "#dddddd"), color = "#dddddd")),
        row = 1, col = 1)
    add_trace!(p, scatter(x = x, y = resid, mode = "markers",
        name = "|Jones residual|", marker = attr(size = 7, color = COLOR_CONTEXT),
        line = attr(color = COLOR_CONTEXT, width = 1), showlegend = false),
        row = 2, col = 1)
    relayout!(p, height = height,
        title = attr(text = title, font = attr(color = "#ddd", size = 14)),
        paper_bgcolor = "#1a1a1a", plot_bgcolor = "#1a1a1a", font = attr(color = "#ccc"),
        legend = attr(orientation = "h", y = -0.14, font = attr(color = "#ccc")),
        xaxis  = merge(_DARK_AX, attr(title = xlab)),
        xaxis2 = merge(_DARK_AX, attr(title = xlab)),
        yaxis  = merge(_DARK_AX, attr(title = ylab)),
        yaxis2 = merge(_DARK_AX, attr(title = "|residual|", type = "log")),
        margin = attr(l = 70, r = 20, t = 45, b = 60))
    return p
end

# ---------------------------------------------------------------------
# V13 — parameter-sweep assembly for the Plots.jl recipes
# ---------------------------------------------------------------------

"""
    dh_propagation_sweep(build_model, values; λ_m, quantities = (:J,),
                         uncertainty = nothing, budgets = OutputBudgets())

Realize and propagate each model produced by `build_model(value)`. Return the
coordinates and numerical propagation solutions so callers can choose observables
and plot them directly. `uncertainty`, when supplied, is the realized group for
the particle-valued inputs to each model.
"""
function dh_propagation_sweep(build_model, values; λ_m::Real, quantities = (:J,),
                              uncertainty = nothing, budgets = OutputBudgets())
    coordinates = collect(values)
    solutions = map(coordinates) do value
        fiber = solve(build_model(value); uncertainty)
        solve(PropagationProblem(fiber, λ_m; quantities); budgets)
    end
    return (; coordinates, solutions)
end

dh_parameter_sweep(args...; kwargs...) = dh_propagation_sweep(args...; kwargs...)

# ---------------------------------------------------------------------
# Size the frame and its Plotly canvas together. Pluto isolates HTML outputs in iframes.
function inline_plot(p::Plot)
    if haskey(p.layout, :sliders)
        p.layout[:height] = 595
        p.layout[:margin] = attr(l=18,r=8,t=80,b=145)
        if haskey(p.layout, :scene2)
            p.layout[:scene][:domain] = attr(x = [0.02, 0.68], y = [0, 1])
        end
        p.layout[:legend] = attr(orientation="h",x=1,xanchor="right",y=1.02,
                                 yanchor="bottom",font=attr(color="#ddd",size=11))
    end
    height = get(p.layout, :height, 460)
    p.layout[:height] = height
    page = sprint(io -> PlotlyBase.to_html(io, p; full_html = true,
                                           include_mathjax = missing))
    page = replace(page, "<head>" => "<head><style>body{margin:0}</style>")
    source = replace(page, '&' => "&amp;", '"' => "&quot;", '<' => "&lt;")
    # Browsers limit active WebGL contexts. Mount nearby scenes only, including on
    # return visits to a previously inspected section.
    id = "scene-$(p.divid)"
    return Base.HTML("""
        <div id="$id" style="width:100%;height:$(height + 3)px">
          <template><iframe title="Interactive fiber plot"
            style="width:100%;height:100%;border:0;display:block" srcdoc="$source"></iframe></template>
        </div>
        <script>
        const host = document.getElementById("$id");
        const template = host.querySelector("template");
        const observer = new IntersectionObserver(([entry]) => {
          const frame = host.querySelector("iframe");
          if (entry.isIntersecting && !frame) {
            host.append(template.content.cloneNode(true));
          } else if (!entry.isIntersecting && frame) {
            frame.remove();
          }
        }, {rootMargin: "240px"});
        observer.observe(host);
        invalidation.then(() => observer.disconnect());
        </script>
        """)
end

function inline_recipe_plot(p; eye)
    json = repr(MIME"application/vnd.plotly.v1+json"(), p)
    figure = PlotlyBase.JSON.parse(Plot, json)
    delete!(figure.layout, :width)
    figure.layout[:scene][:camera][:eye] = eye
    return inline_plot(figure)
end

end # module DemoHelper
