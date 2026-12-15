# The layout of Fig. route-frame: the routed fiber, to scale, with ticks of its Bishop e1
# and its spun major axis, and the insets (b) the cross section and (c) the Bishop frame on
# the helix. route-frame.jl computes what the figure shows; this file draws it as SVG, with
# the palette, fonts and elements of figure-common.jl, which it includes.
module RouteFrameDrawing
using Bifrost, LinearAlgebra, Printf
include("figure-common.jl")
using .FigureCommon.SVG
export route_frame_svgs

# The figure as SVG text, `figure`, each inset alone, `inset_b` and `inset_c`, and the
# positions of the ticks, `ticks`, in m. `path` is the realized fiber path, `ξ` its spin
# rate (rad/m), `major_axis_angle(s)` the major-axis angle from e1 toward e2 and
# `major_axis(s)` the major axis itself; `S_B` and `S_C` are where insets (b) and (c)
# look, and `connector_start_m` where the lab-frame connector starts.
function route_frame_svgs(path; ξ, major_axis_angle, major_axis, S_B, S_C,
                          connector_start_m)
    L = arc_length(path)
    edges = breakpoints(path)             # segment edges, including 0 and L

    # -------------------------------------------------------------- camera
    # Viewed from azimuth 150° and elevation 25° above the xy plane.
    camera = Camera(deg2rad(150), deg2rad(25))
    d̂ = camera.d                         # the viewing direction
    proj(P) = SVG.proj(camera, P)
    depth(P) = SVG.depth(camera, P)       # larger is farther from the viewer

    # -------------------------------------------------------------- ticks
    # A tick is a Bishop e1 (dashed) and the spun major axis (solid) at one position. A
    # position is unreadable when either line would run along the fiber on screen, reach
    # another stretch of fiber, shrink below 30% of its length, touch a joint marker, or
    # fold onto its partner. The coil and its short leads carry no ticks.
    ℓ, TOL = 0.24, 0.015            # tick length (m); on-screen closeness (m)
    TICK_DEG = 25                   # spin between neighbouring ticks
    Δ_TICK = deg2rad(TICK_DEG) / abs(ξ)
    S_CAT = (0.45, 0.66)            # window for the tick just before the catenary bottom
    F_CONN = (0.27, 0.43)           # connector ticks, as fractions of its length
    s_lo, s_hi = edges[6] - 0.05, edges[9] + 0.05
    JOINTS = [collect(proj(position(path, x))) for x in edges]
    FIBS = collect(range(0, L, 3000))
    FIB = [collect(proj(position(path, s))) for s in FIBS]
    function unreadable(s)
        P = position(path, s)
        p1, p2 = collect(proj(bishop_e1(path, s))), collect(proj(major_axis(s)))
        # the pair folds onto itself: lines < 20° apart on screen, one of them short
        acosd(clamp(dot(p1, p2) / (norm(p1) * norm(p2)), -1, 1)) < 20 &&
            min(norm(p1), norm(p2)) < 0.5 && return true
        any((bishop_e1(path, s), major_axis(s))) do v
            at(f) = collect(proj(P .+ f * ℓ .* v))
            tojoint(q) = minimum(norm(q .- j) for j in JOINTS)
            # reaches another stretch of fiber (> 0.3 m away along the route)
            any(range(0.2, 1.0, 17)) do f
                q = at(f)
                any(i -> abs(FIBS[i] - s) > 0.3 && norm(q .- FIB[i]) < 0.03,
                    eachindex(FIBS))
            end && return true
            norm(collect(proj(v))) < 0.3 && return true
            tojoint(at(1.0)) < 0.04 && return true
            any(f -> tojoint(at(f)) < 0.03, range(0.3, 1.0, 12)) && return true
            # runs along the fiber
            count(f -> minimum(norm(at(f) .- p) for p in FIB) < TOL,
                  range(0.3, 1.0, 15)) >= 4
        end
    end

    # Among readable positions, choose the set whose gaps stay closest to one spacing (each
    # gap 0.7–1.5 spacings, neighbouring ticks 6 px apart), always including 0, S_B, L and
    # one tick in S_CAT, which comes before S_B.
    TP = Dict{Float64, Vector{Vector{Float64}}}()
    tickpts(s) = get!(TP, s) do
        [collect(proj(position(path, s) .+ f * ℓ .* v))
         for v in (bishop_e1(path, s), major_axis(s)) for f in range(0.15, 1.0, 10)]
    end
    apart(a, b) = minimum(norm(p .- q) for p in tickpts(a) for q in tickpts(b)) >= 0.03
    gapcost(a, b) = (g = (b - a) / Δ_TICK; 0.7 <= g <= 1.5 && apart(a, b) ? (g - 1)^2 : Inf)
    # cheapest chain of ticks from `from` to `to` through the sorted candidates `cs`
    function chain(cs, from, to)
        stops = [from; filter(x -> from < x < to, cs); to]
        cost = fill(Inf, length(stops))
        prev = zeros(Int, length(stops))
        cost[1] = 0
        for k in 2:length(stops), m in 1:k-1
            isfinite(cost[m]) || continue
            c = cost[m] + gapcost(stops[m], stops[k])
            c < cost[k] && (cost[k] = c; prev[k] = m)
        end
        isfinite(cost[end]) || return (Inf, Float64[])
        idx = [length(stops)]
        while idx[1] != 1
            pushfirst!(idx, prev[idx[1]])
        end
        return cost[end], stops[idx]
    end
    function plan_ticks()
        ok(s) = !unreadable(s)
        all(ok, (0.0, S_B, L)) || error("tick at 0, S_B or L is unreadable")
        pre = [x for x in 0.01:0.01:s_lo if ok(x)]
        post = [x for x in s_hi:0.01:L - 0.01 if ok(x)]
        best = (Inf, Float64[])
        c2, p2 = Inf, Float64[]
        for c in filter(x -> S_CAT[1] <= x <= S_CAT[2], pre)
            c1, p1 = chain(pre, 0.0, c)
            c2, p2 = chain(pre, c, S_B)
            isfinite(c1 + c2) || continue
            for last_tick in filter(x -> x > max(S_B, s_lo - 1.5Δ_TICK), pre)
                c3, p3 = chain(pre, S_B, last_tick)
                isfinite(c3) || continue
                total = c1 + c2 + c3
                total < best[1] && (best = (total, [p1; p2[2:end]; p3[2:end]]))
            end
        end
        isfinite(best[1]) || error("no tick chain from 0 through the catenary to the coil")
        # Two ticks on the connector show e1 after the helix. Both sit on its short middle
        # straight, where e1 is constant and only the spin turns the major axis; on its
        # arcs e1 tips with the turning tangent, which reads as unrelated ticks.
        on = [connector_start_m + f * (L - connector_start_m) for f in F_CONN]
        all(ok, on) || error("a connector tick is unreadable")
        return [best[2]; on; L]
    end
    ticks = plan_ticks()

    # -------------------------------------------------------------- page layout
    W = 712                                 # 178 mm at 4 units per mm
    FS_SANS, FS_TAG, FS_MATH = 15, 17, 19   # font sizes
    bw, bh = 250.0, 250.0                   # inset panels, drawn at full size
    S_IN, GAP_IN = 0.8, 16.0                # inset scale on the page; gap between them
    INSET_DX = 0.0                          # inset pair centre, from the route's centre
    GAP_ROUTE = 50.0                        # clearance from the insets down to the route
    ℓ_LAB = 0.42                            # lab-frame arrows (m)
    LABC = "#e08a00"                        # lab-frame arrows and their labels
    # hand-placed label offsets (page units)
    SEG_DX = (10, 30, 24, -26, -14)         # straight, catenary, bend, helix, labframe
    SEG_DY = (40, 30, 33, 10, -8)
    TAG_B = (-34, 8)                        # "(b)", "(c)" relative to their markers
    TAG_C = (0, -16)
    C_SHIFT = (0.0, 6.0)                    # inset (c) content offset
    LAB_C = ((0, 22), (0, -10), (14, 6), (-16, 6))   # e1, e2, k, T̂ from arrow tips

    uv = [proj(position(path, s)) for s in range(0, L, 2000)]
    for s in ticks, v in (bishop_e1(path, s), major_axis(s))
        push!(uv, proj(position(path, s) .+ ℓ .* v))
    end
    umin, umax = extrema(first.(uv))
    vmin, vmax = extrema(last.(uv))
    bx0, by0 = (W - 2bw - 10) / 2, 8.0      # where the insets are drawn, before scaling
    cx0, cy0 = bx0 + bw + 10, by0
    S = (W - 24 - 80) / (umax - umin)             # right margin leaves room for labels
    ox = 24 - S * umin
    oy = by0 + bh + 34 + S * vmax
    page(P) = (u = proj(P); (ox + S * u[1], oy - S * u[2]))
    # Page points the route drawing covers; the canvas and the inset placement read them.
    COVER = Tuple{Float64, Float64}[]
    cover!(ps...) = append!(COVER, ps)
    cover!(page.(position.(Ref(path), range(0, L, 2000)))...)
    # a text's box, approximately, from its anchor point
    function covertext!(x, y, t, size, anchor)
        wd = 0.55size * length(t)
        x0 = anchor == "start" ? x : anchor == "end" ? x - wd : x - wd / 2
        cover!((x0, y - 0.75size), (x0 + wd, y + 0.25size))
    end

    # -------------------------------------------------------------- SVG colors
    AXC, KC = "#8b3fa3", "#d0702a"          # the major axis; the wave vector k

    # Drawing goes to one of three buffers: the route, inset (b), inset (c). The full figure
    # concatenates them; each inset is also written on its own canvas.
    BUF = Dict(k => IOBuffer() for k in (:main, :b, :c))
    CUR = Ref(:main)
    w(s...) = print(BUF[CUR[]], s..., "\n")
    function svgdoc(body, x, y, wd, ht)
        io = IOBuffer()
        println(io, el("svg", "xmlns" => "http://www.w3.org/2000/svg",
                       "width" => "$(fmt(wd / 4))mm", "height" => "$(fmt(ht / 4))mm",
                       "viewBox" => "$(fmt(x)) $(fmt(y)) $(fmt(wd)) $(fmt(ht))")[1:end-2] *
                    ">")
        println(io, "<defs>")
        for (id, c) in (("aI", INK), ("aE", E1C), ("aK", KC), ("aL", LABC))
            println(io, el("marker", "id" => id, "markerWidth" => 10, "markerHeight" => 10,
                           "refX" => 9, "refY" => 5, "orient" => "auto",
                           "markerUnits" => "userSpaceOnUse";
                           body = el("path", "d" => "M0 0.8L10 5L0 9.2L2.2 5Z",
                                     "fill" => c)))
        end
        println(io, el("clipPath", "id" => "clipc";
                       body = el("rect", "x" => cx0, "y" => cy0, "width" => bw,
                                 "height" => bh, "rx" => 4)))
        println(io, "</defs>")
        println(io, el("rect", "x" => fmt(x), "y" => fmt(y), "width" => fmt(wd),
                       "height" => fmt(ht), "fill" => "white"))
        println(io, """<g stroke-linecap="round" stroke-linejoin="round">""")
        print(io, body)
        println(io, "</g></svg>")
        return String(take!(io))
    end

    # math label: serif, italic unless told otherwise, optional subscript; hat drawn as a
    # path
    function label(x, y, base; sub = "", bold = false, italic = true, hat = false,
                   size = FS_MATH, color = INK, anchor = "middle")
        style = bold ? ("font-weight" => "bold",) : ()
        italic && (style = (style..., "font-style" => "italic"))
        tsp = isempty(sub) ? "" :
              el("tspan", "font-size" => round(Int, 0.68size), "dy" => fmt(0.28size),
                 "font-weight" => "normal"; body = sub)
        w(el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => SERIF,
             "font-size" => size, style..., "fill" => color, "text-anchor" => anchor;
             body = base * tsp))
        if hat
            hx = anchor == "middle" ? x : x + 0.3size
            d = "M$(fmt(hx - 0.22size)) $(fmt(y - 0.80size))" *
                "L$(fmt(hx + 0.04size)) $(fmt(y - 1.00size))" *
                "L$(fmt(hx + 0.30size)) $(fmt(y - 0.80size))"
            w(el("path", "d" => d, NOFILL, stroke(color, 1.1)...))
        end
    end
    function sanslabel(x, y, t; size = FS_SANS, anchor = "middle", weight = "normal",
                       color = INK, extra = ())
        CUR[] == :main && covertext!(x, y, t, size, anchor)
        w(el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => SANS,
             "font-size" => size, "font-weight" => weight, "fill" => color,
             "text-anchor" => anchor, extra...; body = t))
    end

    # -------------------------------------------------------------- (a) main route

    # Fiber runs and ticks share one far-to-near painter's list, so a tick pointing toward
    # the viewer is drawn over the fiber and one pointing away is drawn under it. Only the
    # coil, where the fiber crosses itself, gets a white halo.
    items = Tuple{Float64, String}[]
    ss = collect(range(0, L, 2400))
    for i in 1:4:length(ss) - 1
        r = ss[i:min(i + 4, end)]
        p = pts(page.(position.(Ref(path), r)))
        halo = s_lo < r[1] < s_hi ?
               el("polyline", "points" => p, NOFILL, stroke("white", 6.6)...,
                  "stroke-linecap" => "butt") : ""
        push!(items, (depth(position(path, r[3])),
                      halo * el("polyline", "points" => p, NOFILL, stroke(TEAL, 2.8)...)))
    end
    for s in filter(s -> 0 < s < L, ticks)       # the lab-frame arrows mark the ports
        P = position(path, s)
        for (v, style) in ((bishop_e1(path, s), (stroke(E1C, 1.3)..., DASH)),
                           (major_axis(s), stroke(AXC, 1.9)))
            cover!(page(P .+ ℓ .* v))
            push!(items, (depth(P .+ 0.5ℓ .* v),
                          el("path", "d" => line(page(P), page(P .+ ℓ .* v)), style...,
                             NOFILL)))
        end
    end
    sort!(items; by = first, rev = true)
    foreach(it -> w(last(it)), items)

    for s in edges                                # segment joints and the two ends
        x, y = page(position(path, s))
        w(el("circle", "cx" => fmt(x), "cy" => fmt(y), "r" => 3.4, "fill" => "white",
             stroke(TEAL, 1.5)...))
    end

    # segment names, offset by hand from the middle of each segment
    function seglabel(k, txt, dx, dy; anchor = "middle")
        x, y = page(position(path, (edges[k] + edges[k+1]) / 2))
        sanslabel(x + dx, y + dy, txt; anchor)
    end
    seglabel(4, "straight", SEG_DX[1], SEG_DY[1]; anchor = "end")
    seglabel(2, "catenary", SEG_DX[2], SEG_DY[2]; anchor = "end")
    seglabel(5, "bend", SEG_DX[3], SEG_DY[3])
    seglabel(7, "helix", SEG_DX[4], SEG_DY[4]; anchor = "end")
    let (x, y) = page(position(path, (connector_start_m + L) / 2))
        sanslabel(x + SEG_DX[5], y + SEG_DY[5], "labframe"; anchor = "end")
    end

    # inset markers
    for (s, tag, dx, dy) in ((S_B, "(b)", TAG_B...), (S_C, "(c)", TAG_C...))
        x, y = page(position(path, s))
        w(el("rect", "x" => fmt(x - 9), "y" => fmt(y - 9), "width" => 18, "height" => 18,
             NOFILL, stroke(INK, 1.4)...))
        sanslabel(x + dx, y + dy, tag)
    end

    # -------------------------------------------------------------- lab frame, origin
    # Arrows along +x at both lab ports, the origin as a black dot, and an axis triad.
    for (s, f) in ((0.0, 0.62), (L, 0.5))       # label above, centred at fraction f
        P = position(path, s)
        a, b = page(P), page(P .+ ℓ_LAB .* [1.0, 0.0, 0.0])
        cover!(a, b)
        w(el("path", "d" => line(a, b), stroke(LABC, 2.2)..., "marker-end" => "url(#aL)",
             NOFILL))
        θ = rad2deg(atan(b[2] - a[2], b[1] - a[1]))
        m = a .+ f .* (b .- a) .+ 9 .* (sind(θ), -cosd(θ))
        sanslabel(m[1], m[2], "lab frame"; size = 13, color = LABC,
                  extra = ("transform" => "rotate($(fmt(θ)) $(fmt(m[1])) $(fmt(m[2])))",))
    end
    let (x, y) = page(position(path, 0.0))
        w(el("circle", "cx" => fmt(x), "cy" => fmt(y), "r" => 3.6, "fill" => INK))
        sanslabel(x - 18, y - 12, "(0, 0, 0)"; size = 13, anchor = "middle")
    end
    TRIAD = (30.0, 22.0)                    # triad origin, from the canvas's lower left
    ℓ_TRIAD = 34.0

    # -------------------------------------------------------------- inset frames
    for (x0, y0, tag, key) in ((bx0, by0, "(b)", :b), (cx0, cy0, "(c)", :c))
        CUR[] = key
        w(el("rect", "x" => x0, "y" => y0, "width" => bw, "height" => bh, "rx" => 4,
             "fill" => "white", stroke(PALE, 1)...))
        sanslabel(x0 + 10, y0 + 24, tag; size = FS_TAG, weight = "bold", anchor = "start")
    end

    # -------------------------------------------------------------- (b) cross section
    # Seen looking toward the source: e1 right, e2 up, T̂ out of the page. The angle is the
    # major axis at S_B, so it matches the solid tick at the (b) marker.
    CUR[] = :b
    let cx = bx0 + bw / 2 - 20, cy = by0 + bh / 2 + 14, A = 84.0, B = 46.0,
        φ = major_axis_angle(S_B), c = cos(φ), sn = sin(φ), rA = 100.0
        axisline(a, b) = w(el("path", "d" => line(a, b), stroke(E1C, 1.3)..., DASH,
                              "marker-end" => "url(#aE)", NOFILL))
        axisline((cx - 96, cy), (cx + 124, cy))
        axisline((cx, cy + 92), (cx, cy - 98))
        label(cx + 116, cy + 21, "e"; sub = "1", bold = true, color = E1C)
        label(cx + 14, cy - 95, "e"; sub = "2", bold = true, color = E1C)
        w(el("ellipse", "cx" => cx, "cy" => cy, "rx" => A, "ry" => B,
             "transform" => "rotate($(fmt(-rad2deg(φ))) $cx $cy)", "fill" => AXC,
             "fill-opacity" => 0.10, stroke(AXC, 1.5)...))
        purple(a, b, wd) = w(el("path", "d" => line(a, b), stroke(AXC, wd)..., NOFILL))
        purple((cx, cy), (cx + A * c, cy - A * sn), 2)                          # a
        purple((cx + A * c, cy - A * sn), (cx + (rA + 6) * c, cy - (rA + 6) * sn), 1)
        purple((cx, cy), (cx - B * sn, cy - B * c), 1.1)                        # b
        # a and b sit mid-wedge: a between e1 and the major axis, b between e2 and the minor
        label(cx + 0.5A * cos(φ / 2) - 7, cy - 0.5A * sin(φ / 2) - 1, "a")
        label(cx + 0.7B * cos(π / 2 + φ / 2), cy - 0.7B * sin(π / 2 + φ / 2) + 6, "b")
        w(el("path", "d" => "M$(cx + rA) $cy A$rA $rA 0 0 0 " *
                            "$(fmt(cx + rA * c)) $(fmt(cy - rA * sn))",
             stroke(INK, 1)..., NOFILL))
        let x = cx + (rA + 7) * cos(φ / 2), y = cy - (rA + 7) * sin(φ / 2) + 7
            it(t) = el("tspan", "font-style" => "italic"; body = t)
            sub = el("tspan", "font-size" => round(Int, 0.68FS_MATH),
                     "dy" => fmt(0.28FS_MATH); body = "int")
            up = el("tspan", "dy" => fmt(-0.28FS_MATH); body = "(")
            w(el("text", "x" => fmt(x), "y" => fmt(y), "font-family" => SERIF,
                 "font-size" => FS_MATH, "fill" => INK;
                 body = it("φ") * sub * up * it("s") * ")"))
        end
        tx, ty = bx0 + 24, by0 + bh - 24          # T̂ out of the page
        w(el("circle", "cx" => tx, "cy" => ty, "r" => 7, "fill" => "white",
             stroke(INK, 1.2)...),
          el("circle", "cx" => tx, "cy" => ty, "r" => 1.9, "fill" => INK))
        label(tx + 13, ty + 6, "T"; hat = true, anchor = "start")
    end

    # -------------------------------------------------------------- (c) Bishop frame
    # Same camera, zoomed. The transverse plane at S_C is drawn as a patch; curve and T̂ are
    # split by which side of that plane they lie on, as seen from the camera.
    CUR[] = :c
    let Z = 470.0, P0 = position(path, S_C)
        u0 = proj(P0)
        cxp, cyp = cx0 + bw / 2 + C_SHIFT[1], cy0 + bh / 2 + C_SHIFT[2]
        pg(P) = (u = proj(P); (cxp + Z * (u[1] - u0[1]), cyp - Z * (u[2] - u0[2])))
        T, e1, e2 = tangent(path, S_C), bishop_e1(path, S_C), bishop_e2(path, S_C)
        k = curvature_vector(path, S_C)
        infront(X) = -dot(X .- P0, T) / dot(d̂, T) > 0
        seg = collect(range(S_C - 0.55, min(L, S_C + 0.55), 400))
        front = [infront(position(path, s)) for s in seg]
        function curve(sel)                       # the runs of `seg` on one side
            i = 1
            while i <= length(seg)
                if front[i] == sel
                    j = i
                    while j < length(seg) && front[j + 1] == sel
                        j += 1
                    end
                    j > i && w(el("polyline", "clip-path" => "url(#clipc)",
                                  "points" => pts(pg.(position.(Ref(path), seg[i:j]))),
                                  NOFILL, stroke(TEAL, 2.6)...))
                    i = j + 1
                else
                    i += 1
                end
            end
        end
        function arrow(v, len, color, mk; dash = false, width = 1.6)
            a, b = pg(P0), pg(P0 .+ len .* v)
            w(el("path", "d" => line(a, b), stroke(color, width)...,
                 (dash ? (DASH,) : ())..., "marker-end" => "url(#$mk)", NOFILL))
            return b
        end
        ℓc, q = 0.17, 0.11
        away = dot(d̂, T) > 0                     # T̂ points away from the viewer
        curve(false)
        pT = away ? arrow(T, ℓc, INK, "aI"; width = 2.1) : nothing
        corners = [P0 .+ q .* (a .* e1 .+ b .* e2)
                   for (a, b) in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
        w(el("polygon", "points" => pts(pg.(corners)), "fill" => GREY,
             "fill-opacity" => 0.10, stroke(GREY, 0.9)..., "stroke-opacity" => 0.4))
        pe1 = arrow(e1, ℓc, E1C, "aE"; dash = true, width = 1.4)
        pe2 = arrow(e2, ℓc, E1C, "aE"; dash = true, width = 1.4)
        pk = arrow(normalize(k), 0.62ℓc, KC, "aK"; width = 2.3)
        curve(true)
        away || (pT = arrow(T, ℓc, INK, "aI"; width = 2.1))
        x, y = pg(P0)
        w(el("circle", "cx" => fmt(x), "cy" => fmt(y), "r" => 3, "fill" => "white",
             stroke(TEAL, 1.4)...))
        tip(p, o) = p .+ o
        l = tip(pe1, LAB_C[1]); label(l[1], l[2], "e"; sub = "1", bold = true, color = E1C)
        l = tip(pe2, LAB_C[2]); label(l[1], l[2], "e"; sub = "2", bold = true, color = E1C)
        l = tip(pk, LAB_C[3]); label(l[1], l[2], "k"; bold = true, color = KC)
        l = tip(pT, LAB_C[4]); label(l[1], l[2], "T"; hat = true)
    end

    # -------------------------------------------------------------- page
    # The insets sit side by side, scaled, just above the route where they overlap it in x.
    CUR[] = :main
    xs_cover = first.(COVER)
    xc = (minimum(xs_cover) + maximum(xs_cover)) / 2 + INSET_DX
    wpair = S_IN * 2bw + GAP_IN
    xb = xc - wpair / 2
    xcs = xb + S_IN * bw + GAP_IN
    under = [y for (x, y) in COVER if xb - 6 <= x <= xb + wpair + 6]
    ytop_in = minimum(under) - GAP_ROUTE - S_IN * bh
    # the canvas: the route drawing, the insets and a margin
    vx0, vx1 = minimum(xs_cover) - 10, maximum(xs_cover) + 10
    vy0, vy1 = ytop_in - 12, maximum(last.(COVER)) + 12
    sanslabel(vx0 + 8, ytop_in + S_IN * 24, "(a)"; size = FS_TAG, weight = "bold",
              anchor = "start")
    let o = (vx0 + TRIAD[1], vy1 - 14 - TRIAD[2])
        for (v, t) in (([1.0, 0, 0], "x"), ([0, 1.0, 0], "y"), ([0, 0, 1.0], "z"))
            u = proj(v)
            b = (o[1] + ℓ_TRIAD * u[1], o[2] - ℓ_TRIAD * u[2])
            w(el("path", "d" => line(o, b), stroke(INK, 1.3)..., "marker-end" => "url(#aI)",
                 NOFILL))
            n = sqrt(u[1]^2 + u[2]^2)
            label(b[1] + 9u[1] / n, b[2] - 9u[2] / n + 5, t; size = 15)
        end
    end
    body = Dict(k => String(take!(v)) for (k, v) in BUF)
    place(key, x, y, x0, y0) =
        "<g transform=\"translate($(fmt(x - S_IN * x0)) $(fmt(y - S_IN * y0))) " *
        "scale($S_IN)\">\n" * body[key] * "</g>\n"

    figure = svgdoc(body[:main] * place(:b, xb, ytop_in, bx0, by0) *
                    place(:c, xcs, ytop_in, cx0, cy0), vx0, vy0, vx1 - vx0, vy1 - vy0)
    inset_b, inset_c = (svgdoc(body[key], x0 - 1, y0 - 1, bw + 2, bh + 2)
                        for (key, x0, y0) in ((:b, bx0, by0), (:c, cx0, cy0)))
    return (; ticks, figure, inset_b, inset_c)
end

end
