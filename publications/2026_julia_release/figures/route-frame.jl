### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 10ced97c-5976-5a10-a1a6-b17327808fce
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
    using Bifrost, LinearAlgebra, Printf
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # Draws the figure as SVG.
    RouteFrameDrawing = include_module("route-frame-drawing.jl")
    using .RouteFrameDrawing
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ f2cb79da-36e7-56c6-b76a-d19e010ec2aa
md"""
# A routed fiber, its Bishop frame, and its spun major axis

This notebook makes Fig. `fig:fiber-example` of the Bifrost.jl paper,
`route-frame-final.svg`, whose PDF `publications/tools/build-figures.sh` builds. A
fiber is routed through the five kinds of segment: a catenary, bends, a straight, a
helix, and a `labframe!` connector to the lab output port. Along it, the figure marks the
Bishop frame vector ``e_1`` and the major axis of the spun core; insets show (b) the
cross section and (c) the Bishop frame on the helix.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/route-frame.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 23b648d5-59e3-56f0-ade3-2bfc7c336357
begin
    T_ref_K = 297.15
    cross_section = SMF28()
    ξ = 0.90                                # spin rate, rad/m, constant along the fiber
    φ_B = deg2rad(60)                       # major-axis angle shown in inset (b)
end

# ╔═╡ 360cb2f9-3f38-5a17-b27c-510f362d271f
md"""
## The route

The route starts at the lab origin along ``+x``, so the anchor rule puts
``e_1(0) = +y``. Each turning segment's comment names the world direction it curves
toward.
"""

# ╔═╡ aede4ecb-1fcc-5f4f-a7e6-f37fc9e014fe
begin
    kink = π / 4                    # the kink on each side of the catenary; sets its sag
    helix_radius_m = 0.2
    # 3 turns turn the frame by 3·360°·cos θ = 60°.
    helix_rise_per_rad_m = let cos_θ = 60 / 1080
        helix_radius_m * cos_θ / sqrt(1 - cos_θ^2)
    end
end

# ╔═╡ 17f79655-9cfb-556f-b398-0ef221a24e6a
route = let
    path = PathModel()
    bend!(path; radius = 0.2, angle = kink, axis_angle = -π / 2)                # -z
    catenary!(path; a = 0.5 / tan(kink), length = 1.0, axis_angle = 0.0)        # +z
    bend!(path; radius = 0.2, angle = kink, axis_angle = π)                     # -z
    straight!(path; length = 0.95)
    bend!(path; radius = 1.0, angle = π / 2, axis_angle = π / 2)                # +y
    straight!(path; length = 0.1)
    helix!(path; radius = helix_radius_m, pitch = 2π * helix_rise_per_rad_m, turns = 3,
           axis_angle = 0.0)                                                    # -x
    straight!(path; length = 0.1)
    path
end

# ╔═╡ 0d812fa1-d535-5649-aaa6-df05a11760d4
md"""
The route alone, realized, sets the lab output port at a fixed offset from its end.
"""

# ╔═╡ 672059b5-22a2-5c20-9623-d0f910dd83ab
route_alone = let
    model = FiberModel(route; cross_section, T_ref_K)
    solve(model).path
end

# ╔═╡ 9091056b-fbc3-5f48-b79d-051782939306
# A guard: each turning segment curves toward the direction its comment names.
for (k, direction) in ((1, [0, 0, -1.0]), (2, [0, 0, 1.0]), (3, [0, 0, -1.0]),
                       (5, [0, 1.0, 0]), (7, [-1.0, 0, 0]))
    s = breakpoints(route_alone)[k] + 1e-4
    T = tangent(route_alone, s)
    toward = normalize(direction .- dot(direction, T) .* T)
    if dot(normalize(curvature_vector(route_alone, s)), toward) < 0.999
        error("segment $k does not curve toward $direction")
    end
end

# ╔═╡ 6a926cca-859b-5f68-affa-c3adefd83668
begin
    lab_offset = [0.15, 0.55, 0.35]         # from the end of the route, m
    lab_point = position(route_alone, arc_length(route_alone)) .+ lab_offset
end

# ╔═╡ d7d29749-3837-50be-bdcb-72f27c28f784
md"""
The fiber: the route, then a `labframe!` connector to the lab output port, realized with
the spin.
"""

# ╔═╡ 9ae04660-9927-5276-ab32-4696272f9b53
fiber = let
    path = deepcopy(route)              # the route stays as it is, without the connector
    labframe!(path; point = Tuple(lab_point), min_bend_radius = 0.25)
    model = FiberModel(path; cross_section, T_ref_K, spin = ξ)
    solve(model)
end

# ╔═╡ 10a6a259-c810-56a2-932d-847eb6d2b194
edges = breakpoints(fiber.path)             # segment edges, including 0 and L

# ╔═╡ f12bfa1f-fab7-5b8a-9e57-46fe643fcf45
# The lab-frame connector starts where the route alone ends.
connector_start_m = arc_length(route_alone)

# ╔═╡ a21e1e4f-fe63-5e5d-8c58-6c7debd70325
md"""
## The frame and the major axis

The Bishop frame ``(e_1, e_2)`` is transported along the fiber without twist. The core's
major axis is frozen into the glass, so it turns with the spin phase: it sits at
``φ_0 + ϕ_\mathrm{spin}(s)`` from ``e_1`` toward ``e_2``. ``φ_0`` puts it at ``φ_B`` in
the middle of the straight, where inset (b) looks; inset (c) looks at the last turn of
the helix.
"""

# ╔═╡ a8852e92-2ca9-5815-b589-76b8d3555d3f
begin
    S_B = (edges[4] + edges[5]) / 2                 # inset (b): middle of the straight
    S_C = edges[7] + 0.85 * (edges[8] - edges[7])   # inset (c): last turn of the helix
end

# ╔═╡ 478f6fcb-7aa9-5119-9dcf-280a5f99f9f5
φ0 = φ_B - spin_phase(fiber.path, S_B)

# ╔═╡ 0d5f0560-e1e1-55a4-9773-c8d07bbbf066
# The major-axis angle at s, from e1 toward e2.
major_axis_angle(s) = φ0 + spin_phase(fiber.path, s)

# ╔═╡ d92bfd27-aa37-55d8-83ba-919a3c5b2022
# The major axis at s, a unit vector in the lab.
function major_axis(s)
    φ = major_axis_angle(s)
    return cos(φ) .* bishop_e1(fiber.path, s) .+ sin(φ) .* bishop_e2(fiber.path, s)
end

# ╔═╡ 0a31dfc5-830e-506e-a8fd-3f7026dc29e9
md"""
## Figure

`route-frame-drawing.jl` lays the figure out from the fiber. A tick pairs ``e_1``
(dashed) with the major axis (solid), at positions about 25° of spin apart, chosen where
both lines read clearly on the page.
"""

# ╔═╡ 9e8d8170-c221-548d-bb93-dcc4a2e3e846
drawing = route_frame_svgs(fiber.path; ξ, major_axis_angle, major_axis, S_B, S_C,
                           connector_start_m)

# ╔═╡ 9e2635b2-ec92-57b6-87ec-ee2bf15f852f
@printf("%d ticks at s = %s m\n", length(drawing.ticks),
        string(round.(drawing.ticks; digits = 2)))

# ╔═╡ 44ce98ed-fdc9-51cc-885f-7f4ff3ae9b54
begin
    mkpath(figure_dir)
    figure_svg = joinpath(figure_dir, "route-frame-final.svg")
    write(figure_svg, drawing.figure)
    println("wrote ", figure_svg)
    HTML(drawing.figure)
end

# ╔═╡ bfd4bf76-d711-56fa-b8cf-29f9ce29bc32
md"""
Each inset alone, which the paper does not use, goes to `paper/build/`, or to the output
folder given on the command line.
"""

# ╔═╡ 6fcc7bb4-a0f1-543c-a8f0-96e6b85999c0
begin
    inset_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "build") : only(ARGS)
    mkpath(inset_dir)
    for (key, svg) in (("b", drawing.inset_b), ("c", drawing.inset_c))
        inset_svg = joinpath(inset_dir, "route-frame-final-inset-$key.svg")
        write(inset_svg, svg)
        println("wrote ", inset_svg)
    end
end

# ╔═╡ Cell order:
# ╟─f2cb79da-36e7-56c6-b76a-d19e010ec2aa
# ╠═23b648d5-59e3-56f0-ade3-2bfc7c336357
# ╟─360cb2f9-3f38-5a17-b27c-510f362d271f
# ╠═aede4ecb-1fcc-5f4f-a7e6-f37fc9e014fe
# ╠═17f79655-9cfb-556f-b398-0ef221a24e6a
# ╟─0d812fa1-d535-5649-aaa6-df05a11760d4
# ╠═672059b5-22a2-5c20-9623-d0f910dd83ab
# ╠═9091056b-fbc3-5f48-b79d-051782939306
# ╠═6a926cca-859b-5f68-affa-c3adefd83668
# ╟─d7d29749-3837-50be-bdcb-72f27c28f784
# ╠═9ae04660-9927-5276-ab32-4696272f9b53
# ╠═10a6a259-c810-56a2-932d-847eb6d2b194
# ╠═f12bfa1f-fab7-5b8a-9e57-46fe643fcf45
# ╟─a21e1e4f-fe63-5e5d-8c58-6c7debd70325
# ╠═a8852e92-2ca9-5815-b589-76b8d3555d3f
# ╠═478f6fcb-7aa9-5119-9dcf-280a5f99f9f5
# ╠═0d5f0560-e1e1-55a4-9773-c8d07bbbf066
# ╠═d92bfd27-aa37-55d8-83ba-919a3c5b2022
# ╟─0a31dfc5-830e-506e-a8fd-3f7026dc29e9
# ╠═9e8d8170-c221-548d-bb93-dcc4a2e3e846
# ╠═9e2635b2-ec92-57b6-87ec-ee2bf15f852f
# ╠═44ce98ed-fdc9-51cc-885f-7f4ff3ae9b54
# ╟─bfd4bf76-d711-56fa-b8cf-29f9ce29bc32
# ╠═6fcc7bb4-a0f1-543c-a8f0-96e6b85999c0
# ╟─10ced97c-5976-5a10-a1a6-b17327808fce
