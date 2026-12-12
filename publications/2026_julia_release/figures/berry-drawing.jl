# Panel (a) of Fig. berry: (a1) the corner path with its Bishop e1 and the direction of
# each run, (a2) a helix marking its pitch p and pitch angle θp. It draws with the SVG
# helpers of figure-common.jl, which it includes. Included by berry.jl, which supplies the
# paths; `draw_paths` writes the SVG.
module BerryDrawing
using Bifrost, LinearAlgebra, Printf
include("figure-common.jl")
using .FigureCommon.SVG
export Camera, draw_paths

const W_PAGE = 344                         # 86 mm (one column) at 4 units per mm

# (a1): fiber and e1 arrows at `ticks` far-to-near; beside each run in `runs`, an arrow
# `margin` page units from the fiber on the outside of any bend, labelled with the
# direction the fiber leaves it in; at the exit, the entry e1 in grey and the arc from it
# to the exit e1. A run is (s0, s1, label, side, labdx): `side` the offset direction
# where the fiber is straight, `labdx` the label's page offset from the arrowhead.
function draw_route(path, cam, x0, y0, wd, ht; ticks, ℓ, runs, margin = 7,
                    arcfrac = 0.25, arcρ = 0.4, labρ = 0.72, labdx = (0, 0),
                    triad_at = (20, ht - 30))
    L = arc_length(path)
    e1(s) = bishop_e1(path, s)
    P(s) = position(path, s)
    # outward from the fiber: away from the centre of a bend, else `side`
    function outward(s, side)
        κ = curvature_vector(path, s)
        return norm(κ) > 1e-9 ? -normalize(κ) : side
    end
    runs_s = [range(s0 + 1e-6, s1 - 1e-6, 40) for (s0, s1, _, _, _) in runs]
    T_L, g, a = tangent(path, L), e1(0.0), e1(L)
    turn = atan(dot(cross(g, a), T_L), dot(g, a))
    exitarc(ρ, t) = P(L) .+ ρ * ℓ .* (cos(t) .* g .+ sin(t) .* cross(T_L, g))
    X3 = [P(s) for s in range(0, L, 800)]
    append!(X3, [P(s) .+ ℓ .* e1(s) for s in ticks], [P(L) .+ ℓ .* g])
    for (ss, (_, _, _, side, _)) in zip(runs_s, runs)
        append!(X3, [P(s) .+ 0.1 .* outward(s, side) for s in ss])
    end
    pg = fit(cam, X3, x0, y0, wd, ht)
    # each run's arrow, offset on the page so its margin looks the same everywhere
    function beside(s, side)
        q = collect(pg(P(s)))
        t = normalize(collect(pg(P(s) .+ 1e-3 .* tangent(path, s))) .- q)
        n = [-t[2], t[1]]
        o = collect(pg(P(s) .+ 0.1 .* outward(s, side))) .- q
        return q .+ margin * sign(dot(n, o)) .* n
    end
    runpts = [[beside(s, side) for s in ss]
              for (ss, (_, _, _, side, _)) in zip(runs_s, runs)]

    out = String[]
    items = fiber_items(path, cam, pg, 0.0, L)
    for s in ticks
        push!(items, (depth(cam, P(s) .+ 0.5ℓ .* e1(s)) - 1e-3,
                      arrow(pg(P(s)), pg(P(s) .+ ℓ .* e1(s)), E1C, "aE")))
    end
    sort!(items; by = first, rev = true)
    append!(out, last.(items))
    append!(out, [joint(pg, P(s)) for s in breakpoints(path)])
    for (r, (_, _, lab, _, dx)) in zip(runpts, runs)
        push!(out, el("polyline", "points" => pts(r), NOFILL, stroke(INK, 0.9)...,
                      "marker-end" => "url(#aI)"))
        q = r[end]
        push!(out, axislabel(q[1] + dx[1], q[2] + dx[2] + 4, lab))
    end
    push!(out, arrow(pg(P(L)), pg(P(L) .+ ℓ .* g), GHOST, "aG"; dash = false, width = 1.2))
    push!(out, el("polyline", "points" => pts([pg(exitarc(arcρ, t))
                                               for t in range(0, turn, 40)]),
                  NOFILL, stroke(INK, 0.9)...))
    push!(out, arrow(pg(P(L)), pg(P(L) .+ ℓ .* a), E1C, "aE"; width = 1.4))
    m = pg(exitarc(labρ, arcfrac * turn))
    push!(out, sans(m[1], m[2] + 4, "$(round(Int, rad2deg(abs(turn))))°"))
    tip = pg(P(0.0) .+ ℓ .* g)
    push!(out, math(tip[1] + labdx[1], tip[2] + labdx[2], "e"; sub = "1", bold = true,
                    color = E1C))
    push!(out, tag(x0 + 3, y0 + 13, "a1"))
    push!(out, triad(cam, x0 + triad_at[1], y0 + triad_at[2]))
    return join(out, "\n"), turn
end

# (a2): a helix of `turns` turns filling the path, with its axis, the pitch p between turn
# `kp` and the next on the side facing screen-right, and the pitch angle θp between the
# tangent and the axis where turn `kθ` passes straight in front of (`θat = :front`) or
# behind (`:back`) the axis as seen. One turn of arc length s_turn advances the fiber by
# p along the axis â; the curvature, sin²θp / r, points at the axis.
function draw_helix(path, cam, x0, y0, wd, ht; turns, poff = 0.12, θℓ = 0.3, kp = 1,
                    kθ = 2, θat = :front, pdx = (9, 4), θdx = (0, 0), θarc = 0.6,
                    θlab = 0.85)
    L = arc_length(path)
    P(s) = position(path, s)
    s_turn = L / turns
    p = norm(P(s_turn) .- P(0.0))
    â = normalize(P(s_turn) .- P(0.0))
    κ0 = curvature_vector(path, 0.0)
    r = norm(cross(tangent(path, 0.0), â))^2 / norm(κ0)
    c0 = P(0.0) .+ r .* normalize(κ0)
    w = normalize(cam.u .- dot(cam.u, â) .* â)        # square to the axis, screen-right
    in_turn(k) = range((k - 1) * s_turn, k * s_turn, 400)
    s_p = argmax(s -> dot(P(s) .- c0, w), in_turn(kp))
    # radial depth: the point straight in front of (or behind) the axis as seen
    rdepth(s) = (ρ = P(s) .- c0; dot(cam.d, ρ .- dot(ρ, â) .* â))
    s_θ = θat === :front ? argmin(rdepth, in_turn(kθ)) : argmax(rdepth, in_turn(kθ))
    A, B = P(s_p) .+ poff .* w, P(s_p + s_turn) .+ poff .* w
    Pθ, Tθ = P(s_θ), tangent(path, s_θ)
    axis_ends = (c0 .- 0.12 .* â, c0 .+ (turns * p + 0.12) .* â)
    X3 = [[P(s) for s in range(0, L, 800)]; collect(axis_ends); [A, B];
          [Pθ .+ θℓ .* Tθ, Pθ .+ θℓ .* â, Pθ .- θℓ .* Tθ]]
    pg = fit(cam, X3, x0, y0, wd, ht)

    out = String[]
    items = fiber_items(path, cam, pg, 0.0, L; halo = true)
    ts = range(0, 1, 80)
    for k in 1:length(ts) - 1                   # the axis, in pieces, so the coil wraps it
        a = axis_ends[1] .+ ts[k] .* (axis_ends[2] .- axis_ends[1])
        b = axis_ends[1] .+ ts[k+1] .* (axis_ends[2] .- axis_ends[1])
        push!(items, (depth(cam, (a .+ b) ./ 2),
                      el("path", "d" => line(pg(a), pg(b)), stroke(GREY, 0.8)...,
                         "stroke-dasharray" => "5 2 1.5 2", NOFILL)))
    end
    sort!(items; by = first, rev = true)
    append!(out, last.(items))
    append!(out, [joint(pg, P(s)) for s in (0.0, L)])
    # pitch: extension lines from the two turns, and the dimension line between them
    for (s, X) in ((s_p, A), (s_p + s_turn, B))
        push!(out, el("path", "d" => line(pg(P(s) .+ 0.03 .* w), pg(X .+ 0.03 .* w)),
                      stroke(GREY, 0.7)..., NOFILL))
    end
    push!(out, el("path", "d" => line(pg(A), pg(B)), stroke(INK, 0.9)...,
                  "marker-start" => "url(#aIs)", "marker-end" => "url(#aI)", NOFILL))
    m = pg((A .+ B) ./ 2)
    push!(out, math(m[1] + pdx[1], m[2] + pdx[2], "p"))
    # pitch angle: the tangent and the axis direction through one point, and the arc
    push!(out, el("path", "d" => line(pg(Pθ .- θℓ .* Tθ), pg(Pθ .+ θℓ .* Tθ)),
                  stroke(INK, 0.8)..., "stroke-dasharray" => "2 2", NOFILL))
    push!(out, el("path", "d" => line(pg(Pθ), pg(Pθ .+ θℓ .* â)), stroke(INK, 0.8)...,
                  "stroke-dasharray" => "2 2", NOFILL))
    v = normalize(Tθ .- dot(Tθ, â) .* â)
    θp = acos(clamp(dot(Tθ, â), -1, 1))
    push!(out, el("polyline", "points" => pts([pg(Pθ .+ θarc * θℓ .* (cos(t) .* â .+
                                                                     sin(t) .* v))
                                               for t in range(0, θp, 30)]),
                  NOFILL, stroke(INK, 0.9)...))
    mθ = pg(Pθ .+ θlab * θℓ .* (cos(θp / 2) .* â .+ sin(θp / 2) .* v))
    push!(out, math(mθ[1] + θdx[1], mθ[2] + θdx[2] + 4, "θ"; sub = "p"))
    push!(out, tag(x0 + 3, y0 + 13, "a2"))
    return join(out, "\n")
end

# (a1) and (a2) side by side; returns the frame turn of (a1).
function draw_paths(file, corner, helix; ht = 190, kw_corner, kw_helix)
    half = W_PAGE / 2
    b1, turn = draw_route(corner, kw_corner.cam, 0, 0, half, ht;
                          Base.structdiff(kw_corner, NamedTuple{(:cam,)})...)
    b2 = draw_helix(helix, kw_helix.cam, half, 0, half, ht;
                    Base.structdiff(kw_helix, NamedTuple{(:cam,)})...)
    write(file, svgdoc(b1 * "\n" * b2, W_PAGE, ht))
    return turn
end

end # module
