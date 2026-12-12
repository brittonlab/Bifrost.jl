# Interactive Plotly-based path inspector: `inspect(path)`. Loaded automatically
# when both Bifrost and PlotlyBase are in the session (weak-dependency package
# extension; see Project.toml [extensions]).
#
# This is a separate extension from `PlotsRecipesExt.jl`, not a `plot()` kind,
# because its arc-length slider, live numeric readout, and spin-phase arrow are
# built from Plotly-native layout/frame constructs (`layout.sliders`, per-step
# `restyle`/`relayout` args) that `RecipesBase`'s series-based `@recipe` has no
# way to express — `plot(path)` stays the static, backend-agnostic centerline
# view; `inspect(path)` is the Plotly-only interactive diagnostic. The helpers
# below (`_nom`, `_dark3d`, `_placed`, `_nickname`) intentionally mirror
# `test/human/test_helper.jl`'s versions rather than sharing code with them:
# the two live in disjoint dependency graphs (a package extension vs. a
# test-only environment).
module PathInspectorExt

import Bifrost: inspect
using Bifrost.PathGeometry: Path, Nickname, sample_path, s_end, position, arc_length,
    twist_rate, spin_phase, twist_phase
using Bifrost.FiberPath: Fiber
using Bifrost.PathIntegral: _fiber_state_trace
using Bifrost.PolarizationMath: Canonical, JonesVector
using PlotlyBase
using Printf: @sprintf

# Geometry is scalar-only (no `Particles` reach this layer), so every value
# `_nom` receives from path sampling is already a plain scalar.
_nom(x) = Float64(x)

const _DARK_BG  = "#111111"
const _DARK_AX3 = attr(gridcolor = "#333", zerolinecolor = "#333", color = "#aaa",
                       showbackground = true, backgroundcolor = _DARK_BG)
const _STOKES_AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))

_scene_label(x, y, z, text; size = 12, placement...) = attr(;
    x, y, z, text, showarrow = false, bgcolor = _DARK_BG, borderpad = 1,
    font = attr(color = "#ddd", size = size), placement...)

# Shared dark 3D scene layout: equal aspect, muted axes, legend styled for dark.
function _dark3d(title::AbstractString; height::Int = 742, ranges = nothing,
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
        # b = 140 stacks, below the scene: the two-line readout annotation
        # (`inspect`'s s/x,y,z/κ line plus its τ-quantities line), a gap, then
        # the arc-length slider — each given its own band so neither overlaps.
        margin = attr(l = 0, r = 0, t = 42, b = 140),
        legend = attr(font = attr(color = "#ddd")),
    )
end

function _nickname(seg)
    if hasfield(typeof(seg), :meta)
        for m in seg.meta
            m isa Nickname && return String(m.label)
        end
    end
    return ""
end

# All placed segments of a built path in global order. Each entry carries the
# segment, its global arc-length window `(s0, s1)`, and its `Nickname` (or "").
function _placed(path::Path)
    out = NamedTuple[]
    for c in eachindex(path.seg)
        seg = path.seg[c].segment
        s0 = _nom(path.u0[c])
        push!(out, (segment = seg, s0 = s0, s1 = s0 + _nom(arc_length(seg)),
                    nickname = _nickname(seg)))
    end
    return out
end

# Static wireframe (latitude/longitude grid + S1/S2/S3 axes) for the Poincaré
# sphere inset, all tagged onto `scene2`.
function _poincare_wireframe()
    traces = GenericTrace[]
    nseg = 60
    φ = range(0, 2π; length = nseg + 1)
    for θd in (-60.0, -30.0, 0.0, 30.0, 60.0)
        θ = deg2rad(θd)
        push!(traces, scatter3d(
            x = cos(θ) .* cos.(φ), y = cos(θ) .* sin.(φ), z = fill(sin(θ), nseg + 1),
            mode = "lines", line = attr(color = "#333", width = 1),
            hoverinfo = "skip", showlegend = false, scene = "scene2"))
    end
    θr = range(-π / 2, π / 2; length = nseg + 1)
    for φd in (0.0, 45.0, 90.0, 135.0)
        φ0 = deg2rad(φd)
        push!(traces, scatter3d(
            x = cos.(θr) .* cos(φ0), y = cos.(θr) .* sin(φ0), z = sin.(θr),
            mode = "lines", line = attr(color = "#333", width = 1),
            hoverinfo = "skip", showlegend = false, scene = "scene2"))
    end
    for (vx, vy, vz) in _STOKES_AXES
        push!(traces, scatter3d(x = [-1.2vx, 1.2vx], y = [-1.2vy, 1.2vy],
            z = [-1.2vz, 1.2vz], mode = "lines",
            line = attr(color = "#555", width = 1, dash = "dot"),
            hoverinfo = "skip", showlegend = false, scene = "scene2"))
    end
    return traces
end

# Fixed-range, cube-aspect 3D scene attr for the Poincaré sphere inset,
# placed in the corner just below where the main scene's legend renders.
function _scene2_attr()
    ax = attr(gridcolor = "#333", zerolinecolor = "#333", color = "#aaa",
              showbackground = true, backgroundcolor = _DARK_BG,
              range = [-1.15, 1.15], autorange = false, showticklabels = false,
              title = "")
    return attr(domain = attr(x = [0.72, 0.995], y = [0.40, 0.80]),
                bgcolor = _DARK_BG, aspectmode = "cube",
                xaxis = ax, yaxis = ax, zaxis = ax,
                annotations = [_scene_label(1.12x, 1.12y, 1.12z, "S$i"; size = 10)
                               for (i, (x, y, z)) in enumerate(_STOKES_AXES)],
                camera = attr(eye = attr(x = 1.7, y = 1.7, z = 1.3)))
end

# Poincaré-sphere data keyed to the geometry sample grid `sv`: the output
# state S(s) at every sample (for the color-graded trajectory, matching the
# centerline's own arc-length color grading) and its three Stokes components
# (for the slider-driven cursor dot).
function _poincare_data(fiber::Fiber, λ_m::Real, input_state::JonesVector,
                        sv::Vector{Float64})
    Sv = _fiber_state_trace(fiber, λ_m, sv; input_state = input_state)
    S1v = [Float64(S[2]) for S in Sv]
    S2v = [Float64(S[3]) for S in Sv]
    S3v = [Float64(S[4]) for S in Sv]
    traj = scatter3d(x = S1v, y = S2v, z = S3v, mode = "lines+markers",
        line = attr(color = "#888", width = 2),
        marker = attr(size = 1.8, color = sv, colorscale = "Reds", showscale = false),
        name = "S(s)", hoverinfo = "skip", showlegend = false, scene = "scene2")
    cursor = scatter3d(x = [S1v[1]], y = [S2v[1]], z = [S3v[1]], mode = "markers",
        marker = attr(size = 4, color = "#000", line = attr(color = "#fff", width = 1)),
        name = "S cursor", showlegend = false, hoverinfo = "skip", scene = "scene2")
    return (static_traces = vcat(_poincare_wireframe(), [traj]), cursor = cursor,
            S1 = S1v, S2 = S2v, S3 = S3v)
end

"""
    inspect(path; title = "", fidelity = 1.0, nsteps = 50) -> PlotlyBase.Plot

Interactive inspector for a built `Path`:

- faint centerline with dot markers color-graded by arc length,
- open circles at segment boundaries, green start / red end dots,
- `Nickname` labels floated at segment midpoints,
- an arc-length slider that scrubs a cursor along the path, carrying a
  translucent normal–binormal plane square, a T̂/N̂/B̂ axis triad
  (orange/blue/green), a red in-plane arrow at the accumulated
  birefringence-axis rotation `∫(τ_spin + τ_twist) ds` (material spin plus
  mechanical twist — the same two terms summed for the intrinsic axis angle
  in the fiber layer; it excludes twist's separate circular-photoelastic
  response), and a live two-line readout (s; x,y,z; κ on the first line;
  τ_geom, τ_spin, τ_twist, and the accumulated axis rotation on the second).

The frame shown is the parallel-transport frame reported by `sample_path`.
"""
function inspect(path; title::AbstractString = "", fidelity::Float64 = 1.0,
                  nsteps::Int = 50)
    return _inspect_impl(path; title, fidelity, nsteps)
end

"""
    inspect(fiber::Fiber; λ_m, input_state = Canonical.V(), title = "",
            fidelity = 1.0, nsteps = 50) -> PlotlyBase.Plot

[`inspect(path)`](@ref inspect), plus a Poincaré-sphere inset tracking the
output polarization state `S(s) = stokes(J(s) * input_state)` from
`fiber.s_start` to `fiber.s_end`: the S(s) trajectory, color-graded by arc
length like the centerline markers, and a cursor dot driven by the same
arc-length slider. `S(s)` comes from [`_fiber_state_trace`](@ref), which
takes `J(s)` from the fiber's own generator (`generator_K`) rather than the
geometry alone — this method is scalar (`Fiber`), not `FiberModel`: the
inspector is a nominal-only diagnostic.
"""
function inspect(fiber::Fiber; λ_m::Real, input_state::JonesVector = Canonical.V(),
                  title::AbstractString = "", fidelity::Float64 = 1.0,
                  nsteps::Int = 50)
    return _inspect_impl(fiber.path; title, fidelity, nsteps,
                          sphere = (fiber = fiber, λ_m = λ_m, input_state = input_state))
end

function _inspect_impl(path; title::AbstractString = "", fidelity::Float64 = 1.0,
                        nsteps::Int = 50, sphere = nothing)
    hi = _nom(s_end(path))
    ps = sample_path(path, 0.0, hi; fidelity = fidelity)
    n  = ps.n
    sv   = [_nom(sm.s) for sm in ps.samples]
    xv   = [_nom(sm.position[1]) for sm in ps.samples]
    yv   = [_nom(sm.position[2]) for sm in ps.samples]
    zv   = [_nom(sm.position[3]) for sm in ps.samples]
    tv   = [Float64[_nom(sm.tangent[i])  for i in 1:3] for sm in ps.samples]
    nv   = [Float64[_nom(sm.bishop_e1[i]) for i in 1:3] for sm in ps.samples]
    bv   = [Float64[_nom(sm.bishop_e2[i]) for i in 1:3] for sm in ps.samples]
    κv   = [_nom(sm.curvature) for sm in ps.samples]
    τgv  = [_nom(sm.geometric_torsion) for sm in ps.samples]
    τsv  = [_nom(sm.spin_rate) for sm in ps.samples]
    τtv  = [_nom(twist_rate(path, sm.s)) for sm in ps.samples]
    # Cumulative birefringence-axis rotation (material spin + mechanical
    # twist — see `_ellipticity_term_local`), read from the exact
    # geometry-layer accumulators rather than trapezoiding the point-sampled
    # rates above: mechanical twist is piecewise-constant per segment, so a
    # shared boundary sample resolves to one segment's rate and a naive
    # trapezoid would spuriously carry half of it into the neighboring
    # segment's first interval.
    ϕv = [_nom(spin_phase(path, s)) + _nom(twist_phase(path, s)) for s in sv]

    diam = max(maximum(xv) - minimum(xv), maximum(yv) - minimum(yv),
               maximum(zv) - minimum(zv), 1e-9)
    halfw = 0.10 * diam      # transverse square half-width
    axlen = 0.14 * diam      # T/N/B axis length

    traces = GenericTrace[]
    push!(traces, scatter3d(x = xv, y = yv, z = zv, mode = "lines",
        line = attr(color = "#bbbbbb", width = 3), name = "path",
        hoverinfo = "skip", showlegend = false))
    push!(traces, scatter3d(x = xv, y = yv, z = zv, mode = "markers",
        marker = attr(size = 2.4, color = sv, colorscale = "Reds",
                      showscale = false),
        name = "arc length", hoverinfo = "skip", showlegend = false))

    segs = _placed(path)
    bx = Float64[]; by = Float64[]; bz = Float64[]
    labels = PlotlyBase.PlotlyAttribute[]
    for sg in segs
        p = position(path, min(sg.s0, hi))
        push!(bx, _nom(p[1])); push!(by, _nom(p[2])); push!(bz, _nom(p[3]))
        if !isempty(sg.nickname)
            pm = position(path, min(0.5 * (sg.s0 + sg.s1), hi))
            push!(labels, _scene_label(_nom(pm[1]), _nom(pm[2]), _nom(pm[3]),
                                       sg.nickname; xanchor = "left", xshift = 8))
        end
    end
    push!(traces, scatter3d(x = bx, y = by, z = bz, mode = "markers",
        marker = attr(size = 4.5, color = "rgba(0,0,0,0)",
                      line = attr(color = "#888", width = 2), symbol = "circle"),
        name = "segment joins", hoverinfo = "skip", showlegend = false))
    push!(traces, scatter3d(x = [xv[1]], y = [yv[1]], z = [zv[1]],
        mode = "markers", marker = attr(size = 5, color = "#2ca02c"),
        name = "start", showlegend = false))
    push!(traces, scatter3d(x = [xv[end]], y = [yv[end]], z = [zv[end]],
        mode = "markers", marker = attr(size = 5, color = "#d62728"),
        name = "end", showlegend = false))

    sph = sphere === nothing ? nothing :
        _poincare_data(sphere.fiber, sphere.λ_m, sphere.input_state, sv)
    sph === nothing || append!(traces, sph.static_traces)

    # --- cursor traces (updated by the slider); start at index 1 ---
    cursor_geo(i) = begin
        p = [xv[i], yv[i], zv[i]]
        nh = nv[i]; bh = bv[i]; th = tv[i]
        corners = [p .+ halfw .* (sx .* nh .+ sy .* bh)
                   for (sx, sy) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        spin = cos(ϕv[i]) .* nh .+ sin(ϕv[i]) .* bh
        (p = p, t = th, nh = nh, bh = bh, corners = corners, spin = spin)
    end
    g = cursor_geo(1)
    plane = mesh3d(
        x = [c[1] for c in g.corners], y = [c[2] for c in g.corners],
        z = [c[3] for c in g.corners], i = [0, 0], j = [1, 2], k = [2, 3],
        color = "#7da7e8", opacity = 0.30, name = "N–B plane",
        hoverinfo = "skip", showlegend = false)
    axis_tr(v, col, nm) = scatter3d(
        x = [g.p[1], g.p[1] + axlen * v[1]], y = [g.p[2], g.p[2] + axlen * v[2]],
        z = [g.p[3], g.p[3] + axlen * v[3]], mode = "lines",
        line = attr(color = col, width = 7), name = nm, showlegend = true,
        hoverinfo = "skip")
    tT = axis_tr(g.t, "#ff7f0e", "T̂")
    tN = axis_tr(g.nh, "#1f77b4", "N̂")
    tB = axis_tr(g.bh, "#2ca02c", "B̂")
    tS = axis_tr(g.spin, "#d62728", "∫(τ_spin+τ_twist)")
    dot = scatter3d(x = [g.p[1]], y = [g.p[2]], z = [g.p[3]], mode = "markers",
        marker = attr(size = 4, color = "#000",
                      line = attr(color = "#fff", width = 1)),
        name = "cursor", showlegend = false, hoverinfo = "skip")
    cursor_start = length(traces)            # 0-based index of `plane`
    append!(traces, [plane, tT, tN, tB, tS, dot])
    cursor_idx = collect(cursor_start:(cursor_start + 5))
    if sph !== nothing
        push!(traces, sph.cursor)
        push!(cursor_idx, cursor_start + 6)
    end

    # `@sprintf`'s format argument must be one literal string token, so the
    # two (or, with a Poincaré sphere, three) display lines are joined with a
    # `\`-newline splice (no `*`).
    readout(i) = sph === nothing ? @sprintf(
        "s = %.4f m | x,y,z = %.4f, %.4f, %.4f | κ = %.3g 1/m<br>\
τ_geom = %.3g rad/m | τ_spin = %.3g rad/m | τ_twist = %.3g rad/m | \
∫(τ_spin+τ_twist) = %.3f rad (%.1f°)",
        sv[i], xv[i], yv[i], zv[i], κv[i], τgv[i], τsv[i], τtv[i],
        ϕv[i], rad2deg(ϕv[i])) : @sprintf(
        "s = %.4f m | x,y,z = %.4f, %.4f, %.4f | κ = %.3g 1/m<br>\
τ_geom = %.3g rad/m | τ_spin = %.3g rad/m | τ_twist = %.3g rad/m | \
∫(τ_spin+τ_twist) = %.3f rad (%.1f°)<br>\
S(s) = (%.3f, %.3f, %.3f)",
        sv[i], xv[i], yv[i], zv[i], κv[i], τgv[i], τsv[i], τtv[i],
        ϕv[i], rad2deg(ϕv[i]), sph.S1[i], sph.S2[i], sph.S3[i])

    steps = []
    for k in 1:nsteps
        # Step targets are uniform in arc length (sample density is not).
        s_target = hi * (k - 1) / (nsteps - 1)
        i = clamp(searchsortedfirst(sv, s_target), 1, n)
        gi = cursor_geo(i)
        seg_x(v) = [gi.p[1], gi.p[1] + axlen * v[1]]
        seg_y(v) = [gi.p[2], gi.p[2] + axlen * v[2]]
        seg_z(v) = [gi.p[3], gi.p[3] + axlen * v[3]]
        rx = Any[[c[1] for c in gi.corners], seg_x(gi.t), seg_x(gi.nh),
                 seg_x(gi.bh), seg_x(gi.spin), [gi.p[1]]]
        ry = Any[[c[2] for c in gi.corners], seg_y(gi.t), seg_y(gi.nh),
                 seg_y(gi.bh), seg_y(gi.spin), [gi.p[2]]]
        rz = Any[[c[3] for c in gi.corners], seg_z(gi.t), seg_z(gi.nh),
                 seg_z(gi.bh), seg_z(gi.spin), [gi.p[3]]]
        if sph !== nothing
            push!(rx, [sph.S1[i]]); push!(ry, [sph.S2[i]]); push!(rz, [sph.S3[i]])
        end
        restyle = attr(x = rx, y = ry, z = rz)
        relayout = attr(annotations = [attr(
            text = readout(i), x = 0.5, y = -0.02, xref = "paper",
            yref = "paper", yanchor = "top", showarrow = false,
            font = attr(color = "#ccc", size = 11))])
        # Label only a few steps so the slider tick row stays legible.
        lbl = (k - 1) % max(1, nsteps ÷ 8) == 0 ? @sprintf("%.2f", sv[i]) : " "
        push!(steps, attr(method = "update", label = lbl,
                          args = [restyle, relayout, cursor_idx]))
    end

    # Bounding box over everything the scene can show: the path, the cursor
    # plane/triad at any s, and floated labels. Axes stay fixed while scrubbing.
    ext = max(axlen, halfw * sqrt(2)) + 0.03 * diam
    ranges = ((minimum(xv) - ext, maximum(xv) + ext),
              (minimum(yv) - ext, maximum(yv) + ext),
              (minimum(zv) - ext, maximum(zv) + max(ext, 0.08 * diam)))
    layout = _dark3d(title; ranges = ranges)
    layout[:scene][:annotations] = labels
    annotations = [attr(text = readout(1), x = 0.5, y = -0.02,
        xref = "paper", yref = "paper", yanchor = "top", showarrow = false,
        font = attr(color = "#ccc", size = 11))]
    if sph !== nothing
        layout[:scene2] = _scene2_attr()
        layout[:margin] = attr(l = 0, r = 0, t = 42, b = 160)
        push!(annotations, attr(text = "Poincaré sphere", x = 0.86, y = 0.82,
            xref = "paper", yref = "paper", showarrow = false,
            font = attr(color = "#aaa", size = 11)))
    end
    layout[:annotations] = annotations
    # `currentvalue` (the slider's own "s = ... m" box) is omitted: the
    # readout annotation's first line already carries `s`. `y` (top-anchored,
    # the default) is pulled well below the two/three-line annotation so the
    # two never overlap, with a further gap below it before the margin's
    # bottom edge; `x`/`len` shift the track right of center rather than
    # flush left.
    slider_y = sph === nothing ? -0.09 : -0.11
    layout[:sliders] = [attr(steps = steps, active = 0, pad = attr(t = 10),
        x = 0.06, len = 0.88, y = slider_y, yanchor = "top",
        currentvalue = attr(visible = false),
        font = attr(color = "#888"))]
    return Plot(traces, layout)
end

end # module PathInspectorExt
