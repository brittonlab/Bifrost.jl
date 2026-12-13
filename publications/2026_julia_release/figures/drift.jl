### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 4507600e-3e3b-5d75-8184-ef6e60693912
begin
    # Code of your own needs only `using Bifrost` and the packages it calls, such as
    # Plots. The environment and the helper files set up here serve the paper.
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "tools", "headless.jl"))
    import Pkg
    # Run in the paper's Julia environment, the folder above: Bifrost at the commit the
    # paper cites, and every package loaded below.
    Pkg.activate(joinpath(@__DIR__, ".."))
    Pkg.instantiate()
    using Bifrost, Distributions, LinearAlgebra, Printf, Random, Plots
    using MonteCarloMeasurements: pextrema, pmaximum, pmean, pminimum, pquantile, pstd
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ e96378ec-32d6-5cbc-b26e-72fdd71976e2
md"""
# Thermal drift of a routed laboratory fiber

This notebook makes Fig. `fig:drift` of the Bifrost.jl paper and prints the numbers
Sec. `sec:demos:drift` quotes. A fiber runs from an optical table up to a ceiling tray,
where it is coiled, and down to a rack. The tray's temperature is uncertain. Bifrost.jl
carries that uncertainty through the fiber as 200 samples solved at once, and the figure
shows how far the output polarization and the phase delay drift, for unspun and spun
fiber.

It writes `drift-route.svg`, panel (a), whose PDF
`publications/tools/build-figures.sh` builds, and `drift-results.pdf`, panels (b) and (c).

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/drift.jl [output folder]
```

The figures go to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ dea8e2ef-c32d-5d22-88d9-bb111382b4bc
begin
    λ_m = 1550e-9
    T_room_K = 293.15
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    spin_rad_per_m = 2π                         # 1 turn/m, for the spun fiber
end

# ╔═╡ bca16b32-49d2-5a33-ae7c-d32259080a27
md"""
## The route

From the table, a `jumpto!` connector climbs to a ceiling tray. In the tray the fiber runs
straight, is coiled (8 turns, 5 cm radius, lying flat), and runs straight again; a second
connector drops to a rack connector. The rise and drop offsets make connectors of about
1.2 m and 1.0 m.
"""

# ╔═╡ 3a9cd956-6c38-5223-9af1-4285284b2c7e
begin
    table_length_m = 0.5
    tray_straight_m = 2.5                       # each of the two tray straights
    tray_start = (table_length_m + 0.70, 0.0, 0.94)
    coil_radius_m, coil_turns, coil_pitch_m = 0.05, 8, 0.004
    rack_offset = (0.58, 0.0, -0.78)            # from the end of the tray, m
    connector_radius_m = 0.1                    # connector minimum bend radius
end

# ╔═╡ 92efb3f1-8c8d-50d0-a94a-c58b3f544beb
md"""
The rack sits at a fixed offset from where the tray ends at room temperature, so the route
up to the end of the tray is realized first.
"""

# ╔═╡ ccce974b-0de7-5d54-85ff-6542363ea83d
rack_point = let
    path = PathModel()
    straight!(path; length = table_length_m)
    jumpto!(path; point = tray_start, incoming_tangent = (1.0, 0.0, 0.0),
            min_bend_radius = connector_radius_m)
    straight!(path; length = tray_straight_m)
    helix!(path; radius = coil_radius_m, pitch = coil_pitch_m, turns = coil_turns,
           axis_angle = 0.0)
    straight!(path; length = tray_straight_m)
    model = FiberModel(path; cross_section, T_ref_K = T_room_K)
    fiber = solve(model)
    Tuple(position(fiber.path, arc_length(fiber.path)) .+ rack_offset)
end

# ╔═╡ 8220ea4e-477d-547a-a14b-f6ac7d7a9fb4
md"""
## The ensemble

The tray's temperature offset is ``ΔT \sim \mathcal N(0, σ_T)``, drawn as particles from
a `ParticleGroup`. `solve(group)` returns the draw and the offset, one value per sample;
the offset goes into `MetaAdd` like any number, and solving the fiber with
`uncertainty = draw` ties its samples to that draw.
"""

# ╔═╡ 23a732f4-8c1e-5bcc-804e-fc7120c52c44
begin
    σ_T_K = 3.0
    sample_count = 200
end

# ╔═╡ f472c60c-7247-503b-93e0-0ea5a358180a
draw, tray_ΔT_K = let
    group = ParticleGroup()
    newparticle!(group, "tray_dT_K", Normal(0, σ_T_K))
    Random.seed!(2026)
    solve(group; nsamples = sample_count)
end

# ╔═╡ e2aa9a97-2b60-5413-a1e6-9775cd830e14
@printf("tray ΔT: %d samples, std %.2f K, range %.1f to %.1f K (T = %.1f to %.1f K)\n",
        sample_count, pstd(tray_ΔT_K), pextrema(tray_ΔT_K)...,
        (T_room_K .+ pextrema(tray_ΔT_K))...)

# ╔═╡ e18db0fa-f8ab-5551-b822-c497abd89d11
md"""
The fibers of this notebook are the whole route, unspun or spun, with the tray at room
temperature, warmed by 10 K, or offset by the ensemble's uncertain ``ΔT``.
Only the tray (straight, coil, straight) is heated: `MetaAdd(:T_K, ΔT_K)` adds `ΔT_K` to
the temperature of each segment it is attached to. The coil's `axis_angle = 0` puts its
axis along ``+z``, so the turns lie flat in the tray.
"""

# ╔═╡ 96fd394c-94b2-5442-b5dd-46d606f97f4c
begin
    fibers = Dict()
    # Each fiber: its name, the tray's temperature offset, the spin, and the uncertainty
    # that ties an ensemble's samples to the draw.
    for (name, ΔT_K, spin, uncertainty) in
        (("unspun", 0.0, nothing, nothing),
         ("unspun, tray +10 K", 10.0, nothing, nothing),
         ("unspun ensemble", tray_ΔT_K, nothing, draw),
         ("spun", 0.0, spin_rad_per_m, nothing),
         ("spun ensemble", tray_ΔT_K, spin_rad_per_m, draw))
        heat = [MetaAdd(:T_K, ΔT_K)]
        path = PathModel()
        straight!(path; length = table_length_m)
        jumpto!(path; point = tray_start, incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = connector_radius_m)
        straight!(path; length = tray_straight_m, meta = heat)
        helix!(path; radius = coil_radius_m, pitch = coil_pitch_m, turns = coil_turns,
               axis_angle = 0.0, meta = heat)
        straight!(path; length = tray_straight_m, meta = heat)
        jumpto!(path; point = rack_point, incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = connector_radius_m)
        model = FiberModel(path; cross_section, T_ref_K = T_room_K, spin)
        fibers[name] = solve(model; uncertainty)
    end
end

# ╔═╡ 62bdaece-7ca8-534e-ba2d-e5bc85a1c358
md"""
The segment ends along the route, in m: the heated tray runs from the end of the rise (3)
to the start of the drop (6), and the coil from (4) to (5).
"""

# ╔═╡ 79ff1650-17ec-5b9c-834b-a523a121a22b
segment_ends_m = breakpoints(fibers["unspun"].path)

# ╔═╡ 0ff3c153-9e7a-5c7a-a51b-5f13b06ceaa4
begin
    @printf("route: table %.2f m, rise %.3f m, tray straights %.3f m each, coil %.3f m, ",
            table_length_m, segment_ends_m[3] - segment_ends_m[2], tray_straight_m,
            segment_ends_m[5] - segment_ends_m[4])
    @printf("drop %.3f m; total %.3f m\n", segment_ends_m[7] - segment_ends_m[6],
            arc_length(fibers["unspun"].path))
end

# ╔═╡ 143e9be4-f449-56f8-a4ce-3093271960b9
md"""
When the tray warms, it lengthens. The rack stays put, so the drop connector keeps its
ends and changes shape.
"""

# ╔═╡ 2c229aa2-be67-531f-8cf4-8f7c10b14ff8
let
    hot_ends_m = breakpoints(fibers["unspun, tray +10 K"].path)
    @printf("at +10 K: heated length %.6f -> %.6f m, drop connector %.6f -> %.6f m\n",
            segment_ends_m[6] - segment_ends_m[3], hot_ends_m[6] - hot_ends_m[3],
            segment_ends_m[7] - segment_ends_m[6], hot_ends_m[7] - hot_ends_m[6])
end

# ╔═╡ a611def8-64de-5535-ad6b-f2e95de897ba
md"""
## Drift of the output

The input is diagonal linear polarization, `Canonical.D()`. The route ends at the rack
facing ``+x``, so its Jones matrix is already in the lab basis. The SOP rotation is the
angle on the Poincaré sphere between each sample's output and the room-temperature output,
from their normalized Stokes vectors ``(S_1, S_2, S_3)/S_0``; the delay shift is the
change of the phase delay ``Φ/ω``. Both stay particle-valued, one value per sample, and
the `p*` functions of MonteCarloMeasurements.jl summarize them.
"""

# ╔═╡ 4aeabc1d-75e1-5cb6-8fb2-24cdf5961350
ω = 2π * u.c / λ_m

# ╔═╡ 2ef5a9b2-cb34-59fd-a424-b1f5b1bac758
begin
    drift = Dict()
    for name in ("unspun", "spun")
        problem = PropagationProblem(fibers[name], λ_m; quantities = (:J, :phase))
        nominal = solve(problem; require_labframe = false)
        problem = PropagationProblem(fibers["$name ensemble"], λ_m;
                                     quantities = (:J, :phase))
        ensemble = solve(problem; require_labframe = false)
        stokes_nominal = stokes(nominal.J * Canonical.D())
        stokes_ensemble = stokes(ensemble.J * Canonical.D())
        a = stokes_nominal[2:4] ./ stokes_nominal[1]
        b = stokes_ensemble[2:4] ./ stokes_ensemble[1]
        rotation_deg = atand(norm(cross(a, b)), dot(a, b))
        delay_ps = (ensemble.phase - nominal.phase) / ω * 1e12
        drift[name] = (; rotation_deg, delay_ps)
    end
end

# ╔═╡ d365c2c6-e0ca-5c2f-9b90-5953101c6da7
begin
    unspun = drift["unspun"]
    spun = drift["spun"]
end

# ╔═╡ 69df05ff-6005-554d-b095-b26e385cef2d
begin
    for (name, drift) in (("unspun", unspun), ("spun", spun))
        @printf("%-6s: SOP rotation mean %.2f°, 95th percentile %.2f°, max %.2f°; ",
                name, pmean(drift.rotation_deg), pquantile(drift.rotation_deg, 0.95),
                pmaximum(drift.rotation_deg))
        @printf("delay std %.2f ps, range %.2f to %.2f ps\n", pstd(drift.delay_ps),
                pextrema(drift.delay_ps)...)
    end
    @printf("spun / unspun mean SOP rotation: %.3f\n",
            pmean(spun.rotation_deg) / pmean(unspun.rotation_deg))
    @printf("max |delay spun − delay unspun| = %.2e ps\n",
            pmaximum(abs(spun.delay_ps - unspun.delay_ps)))
end

# ╔═╡ 47f54095-fa30-50a5-b26c-6e0367395f70
md"""
## Figures (b) and (c)

(b) The SOP rotation, on a log axis; (c) the delay shift. A histogram takes the samples
themselves, the `particles` of each quantity.
"""

# ╔═╡ 4b0ce390-84fa-56e7-baa2-ff85b80886b4
colors = palette(:default)[1:2]

# ╔═╡ 94a02e02-2f4e-5de1-b75c-59b3b45a8cb0
panel_b = let
    figure_defaults!()
    panel = plot(; xlabel = "SOP rotation (deg)", ylabel = "samples", title = " ",
                 legend = :topright, xscale = :log10, xlims = (1e-3, 100),
                 xticks = ([1e-3, 1e-2, 1e-1, 1, 10, 100],
                           ["0.001", "0.01", "0.1", "1", "10", "100"]))
    rotation_bins_deg = 10 .^ range(-3, 2; length = 50)
    histogram!(panel, unspun.rotation_deg.particles; bins = rotation_bins_deg,
               color = colors[1], linewidth = 0, label = "unspun")
    histogram!(panel, spun.rotation_deg.particles; bins = rotation_bins_deg,
               color = colors[2], linewidth = 0, label = "spun", fillalpha = 0.8)
    panel
end

# ╔═╡ 2686d90a-04df-5908-ad83-1d15035c8c1c
panel_c = let
    figure_defaults!()
    panel = plot(; xlabel = "phase-delay shift (ps)", ylabel = "samples",
                 title = panel_label("c"), legend = :topright)
    delay_bins_ps = range(floor(pminimum(unspun.delay_ps)),
                          ceil(pmaximum(unspun.delay_ps)); length = 21)
    histogram!(panel, unspun.delay_ps.particles; bins = delay_bins_ps, color = colors[1],
               linewidth = 0, label = "unspun")
    stephist!(panel, spun.delay_ps.particles; bins = delay_bins_ps, color = colors[2],
              linewidth = 1.5, label = "spun")
    panel
end

# ╔═╡ 865068cf-00bd-578b-a1f6-1d14c55df5fe
# The panels share the route drawing's width (490 px here, 498 units there, set at the
# same scale in the paper). The (b) label sits at the figure's left edge, in the title
# row, to line up with (a) above; the axes' place is known only once laid out.
fig = let
    fig = plot(panel_b, panel_c; layout = grid(1, 2), size = (490, 220),
               margin = 2Plots.mm)
    x = 4.3 / 498 * 490 * Plots.px
    above = 6.5Plots.mm
    savefig(fig, joinpath(mktempdir(), "layout.pdf"))
    subplot = fig[1]
    box = Plots.plotarea(subplot)
    (x0, x1), (y0, y1) = Plots.xlims(subplot), Plots.ylims(subplot)
    log_x = log10(x0) + (x - Plots.left(box)) / Plots.width(box) * (log10(x1) - log10(x0))
    y = y1 + above / Plots.height(box) * (y1 - y0)
    annotate!(fig[1], 10^log_x, y, text(panel_label("b"), 9, :left))
    fig
end

# ╔═╡ dd51c310-15ae-5afe-bbc5-006cc1c06986
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "drift-results.pdf"))
    println("wrote ", joinpath(figure_dir, "drift-results.pdf"))
end

# ╔═╡ 21b66a60-b264-5750-a2ac-a42e647e5c95
md"""
## Figure (a)

The route, drawn to scale from the fiber's path by the SVG helpers of `figure-common.jl`,
with the heated tray in orange and the coil magnified in an inset.
"""

# ╔═╡ 0941b29a-1822-5ef2-af9d-74cb81adb163
heat_color = "#e07b39"

# ╔═╡ 1d478b1b-3e33-50c2-be29-585a0ffc94eb
let
    W, H = 498, 175                                     # page size, SVG units
    cam = SVG.Camera(deg2rad(90), deg2rad(15))           # the route's view
    cam_coil = SVG.Camera(deg2rad(70), deg2rad(40))      # the inset's view of the coil
    path = fibers["unspun"].path
    L = arc_length(path)
    tray_start_m = segment_ends_m[3]
    coil_start_m = segment_ends_m[4]
    coil_end_m = segment_ends_m[5]
    tray_end_m = segment_ends_m[6]
    coil_middle_m = (coil_start_m + coil_end_m) / 2
    page = SVG.fit(cam, [position(path, s) for s in range(0, L, 3000)], 0, 85, W, H - 85;
                   top = 8, margin = 20)
    out = String[]
    heated = [page(position(path, s)) for s in range(tray_start_m, tray_end_m, 400)]
    push!(out, SVG.el("polyline", "points" => SVG.pts(heated), SVG.NOFILL,
                      SVG.stroke(heat_color, 8)..., "stroke-opacity" => 0.35))
    items = SVG.fiber_items(path, cam, page, 0.0, L)
    sort!(items; by = first, rev = true)
    append!(out, last.(items))
    for s in segment_ends_m
        if !(coil_start_m < s < coil_end_m)
            push!(out, SVG.joint(page, position(path, s)))
        end
    end
    # labels
    q = page(position(path, 0.0))
    push!(out, SVG.sans(q[1] - 4, q[2] + 16, "table"; anchor = "start"))
    q = page(position(path, L))
    push!(out, SVG.sans(q[1] + 4, q[2] + 16, "rack"; anchor = "end"))
    q = page(position(path, coil_middle_m))
    push!(out, SVG.sans(q[1], q[2] + 22, "ceiling tray: temperature uncertain";
                        color = heat_color))
    # the coil, circled, and an inset that magnifies it
    c = page(position(path, coil_middle_m))
    push!(out, SVG.el("circle", "cx" => SVG.fmt(c[1]), "cy" => SVG.fmt(c[2]), "r" => 7,
                      SVG.NOFILL, SVG.stroke(SVG.INK, 0.8)...))
    bx, by, bw, bh = c[1] - 75, 4.0, 150.0, 70.0
    push!(out, SVG.el("rect", "x" => SVG.fmt(bx), "y" => SVG.fmt(by), "width" => bw,
                      "height" => bh, "rx" => 3, "fill" => "white",
                      SVG.stroke(SVG.PALE, 0.8)...))
    push!(out, SVG.el("path", "d" => SVG.line((c[1], c[2] - 7), (c[1], by + bh)),
                      SVG.stroke(SVG.PALE, 0.8)..., SVG.NOFILL))
    coil_s = range(coil_start_m - 0.04, coil_end_m + 0.04, 1200)
    page_coil = SVG.fit(cam_coil, [position(path, s) for s in coil_s], bx, by, bw * 0.55,
                        bh; top = 6, margin = 6)
    coil_items = SVG.fiber_items(path, cam_coil, page_coil, first(coil_s), last(coil_s);
                                 width = 0.9)
    sort!(coil_items; by = first, rev = true)
    append!(out, last.(coil_items))
    push!(out, SVG.joint(page_coil, position(path, coil_start_m)))
    push!(out, SVG.joint(page_coil, position(path, coil_end_m)))
    push!(out, SVG.sans(bx + 0.58bw, by + 30, "coil: 8 turns,"; anchor = "start"))
    push!(out, SVG.sans(bx + 0.58bw, by + 45, "5 cm radius"; anchor = "start"))
    push!(out, SVG.tag(3, 13, "a"))
    push!(out, SVG.triad(cam, 40, 75; axes = ("x", "z")))   # y points into the page
    mkpath(figure_dir)
    drift_route_svg = joinpath(figure_dir, "drift-route.svg")
    write(drift_route_svg, SVG.svgdoc(join(out, "\n"), W, H))
    println("wrote ", drift_route_svg)
    HTML(read(drift_route_svg, String))
end

# ╔═╡ Cell order:
# ╟─e96378ec-32d6-5cbc-b26e-72fdd71976e2
# ╠═dea8e2ef-c32d-5d22-88d9-bb111382b4bc
# ╟─bca16b32-49d2-5a33-ae7c-d32259080a27
# ╠═3a9cd956-6c38-5223-9af1-4285284b2c7e
# ╟─92efb3f1-8c8d-50d0-a94a-c58b3f544beb
# ╠═ccce974b-0de7-5d54-85ff-6542363ea83d
# ╟─8220ea4e-477d-547a-a14b-f6ac7d7a9fb4
# ╠═23a732f4-8c1e-5bcc-804e-fc7120c52c44
# ╠═f472c60c-7247-503b-93e0-0ea5a358180a
# ╠═e2aa9a97-2b60-5413-a1e6-9775cd830e14
# ╟─e18db0fa-f8ab-5551-b822-c497abd89d11
# ╠═96fd394c-94b2-5442-b5dd-46d606f97f4c
# ╟─62bdaece-7ca8-534e-ba2d-e5bc85a1c358
# ╠═79ff1650-17ec-5b9c-834b-a523a121a22b
# ╠═0ff3c153-9e7a-5c7a-a51b-5f13b06ceaa4
# ╟─143e9be4-f449-56f8-a4ce-3093271960b9
# ╠═2c229aa2-be67-531f-8cf4-8f7c10b14ff8
# ╟─a611def8-64de-5535-ad6b-f2e95de897ba
# ╠═4aeabc1d-75e1-5cb6-8fb2-24cdf5961350
# ╠═2ef5a9b2-cb34-59fd-a424-b1f5b1bac758
# ╠═d365c2c6-e0ca-5c2f-9b90-5953101c6da7
# ╠═69df05ff-6005-554d-b095-b26e385cef2d
# ╟─47f54095-fa30-50a5-b26c-6e0367395f70
# ╟─4b0ce390-84fa-56e7-baa2-ff85b80886b4
# ╟─94a02e02-2f4e-5de1-b75c-59b3b45a8cb0
# ╟─2686d90a-04df-5908-ad83-1d15035c8c1c
# ╟─865068cf-00bd-578b-a1f6-1d14c55df5fe
# ╠═dd51c310-15ae-5afe-bbc5-006cc1c06986
# ╟─21b66a60-b264-5750-a2ac-a42e647e5c95
# ╟─0941b29a-1822-5ef2-af9d-74cb81adb163
# ╠═1d478b1b-3e33-50c2-be29-585a0ffc94eb
# ╟─4507600e-3e3b-5d75-8184-ef6e60693912
