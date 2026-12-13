### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 95cbe70d-22a5-409e-b374-774bbe0a89fd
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
    using Bifrost, Printf, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ 1cd10ee1-5330-4776-9413-028f95edce0d
md"""
# Connectors and their expansion joint

This notebook makes Fig. `fig:connectors` of the Bifrost.jl paper, `connectors.pdf`, and
prints the numbers Sec. `sec:software:connectors` quotes. A `jumpto!` connector joins the
fiber to a fixed point by an arc, a straight and a second arc, each arc at the connector's
minimum bend radius. Panel (a) varies that radius. Panel (b) heats or cools the lead
before the connector, and the connector's expansion joint takes up the change in length.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/connectors.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 7b46da83-648b-40dc-82cb-1a0a457e67af
begin
    T_ref_K = 290.0
    cross_section = SMF28()
    # A lead along +x, a connector to `target` that arrives along +x, and a tail. The
    # connector lies in the x–y plane, and so does the expansion joint of panel (b).
    lead_length_m = 0.3
    target = (1.3, 0.5, 0.0)
    tail_length_m = 0.2
    radii_m = (0.2, 0.4, 0.6)                # panel (a)
    radius_b_m = 0.25                         # panel (b), Bifrost.jl's default
    ΔT_b_K = 10.0                             # panel (b), the lead's temperature offset
    magnification = 10_000                    # panel (b), of the drawn changes
end

# ╔═╡ fd664510-0319-4afc-b4e6-9066a99538ee
md"""
## Reading a route

Solving a `FiberModel` gives a `Fiber`, whose `path` is the realized route. `breakpoints`
gives the ends of its segments, here the lead, the connector, and the tail;
`fiber_breakpoints` adds the joints inside the connector, where its arcs and straights
meet; and `position` gives the point at any arc length.
"""

# ╔═╡ a58da5fc-37b5-46aa-bc8d-0d6699827e28
md"""
## (a) The minimum bend radius

`jumpto!` reaches `target` along ``+x`` with arcs of radius ``R``. Solving the
`FiberModel` builds the connector from where the lead ends.
"""

# ╔═╡ 3a672aec-8870-490b-b5af-3b3dfa3b4a91
begin
    fibers_a = Dict()
    for R in radii_m
        path = PathModel()
        straight!(path; length = lead_length_m)
        jumpto!(path; point = target, incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = R)
        straight!(path; length = tail_length_m)
        model = FiberModel(path; cross_section, T_ref_K)
        fibers_a[R] = solve(model)
    end
end

# ╔═╡ 6ccd1fcd-66c7-4d05-81f1-438259abc5d3
for R in radii_m
    # The lead ends at ends_m[2], and the connector at ends_m[3].
    ends_m = breakpoints(fibers_a[R].path)
    connector_length_m = ends_m[3] - ends_m[2]
    @printf("(a) R = %.2f m: connector %.4f m long\n", R, connector_length_m)
end

# ╔═╡ f9011890-3404-4bce-98cb-ef2167aa415f
md"""
## (b) The expansion joint

A route like those of panel (a), with ``R = 0.25`` m, Bifrost.jl's default, and its lead
``ΔT`` from ``T_\mathrm{ref}``, set by `MetaAdd(:T_K, ΔT)`. Any `:T_K` meta gives every
connector a joint, three arcs in the middle of its straight, whose angle is solved so that
the connector keeps the length of its own glass while it lands on its fixed target.
"""

# ╔═╡ 7ae416b7-d192-4a91-b583-d364a2d5d337
begin
    fibers_b = Dict()
    for ΔT_K in (-ΔT_b_K, 0.0, ΔT_b_K)
        path = PathModel()
        straight!(path; length = lead_length_m, meta = [MetaAdd(:T_K, ΔT_K)])
        jumpto!(path; point = target, incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = radius_b_m)
        straight!(path; length = tail_length_m)
        model = FiberModel(path; cross_section, T_ref_K)
        fibers_b[ΔT_K] = solve(model)
    end
end

# ╔═╡ c1254acc-5ed1-45e9-ba6b-466314ccbe86
for ΔT_K in (-ΔT_b_K, 0.0, ΔT_b_K)
    path = fibers_b[ΔT_K].path
    ends_m = breakpoints(path)
    connector_end = round.(position(path, ends_m[3]); digits = 12)
    @printf("(b) ΔT = %+5.1f K: lead %.7f m, connector %.7f m, end at %s\n", ΔT_K,
            ends_m[2], ends_m[3] - ends_m[2], string(connector_end))
end

# ╔═╡ 5aafb077-e5dc-4530-8a37-d86ca982f157
md"""
The joint adds ``4R(φ - \sin φ)`` to the length ``S_0`` of the same connector without a
joint, so a connector of length ``S`` has its joint at the angle ``φ`` that solves
``4R(φ - \sin φ) = S - S_0``. The cells below find that angle by bisection, for the true
change in each lead's length and for that change multiplied by `magnification`, which the
figure draws. Each drawn route is then a connector of arcs of radius ``R`` that keeps the
nominal connector's length ``S`` while it lands on the target. The joint holds only so
much slack, so the cooled lead's magnified shortening must stay below it.
"""

# ╔═╡ fdbdc89b-0247-4adc-99b8-d424d5da154f
nominal_connector_m = let
    ends_m = breakpoints(fibers_b[0.0].path)
    ends_m[3] - ends_m[2]
end

# ╔═╡ d7262429-b3a1-4345-ba46-99d45623dd3a
begin
    lead_change_m = Dict()
    for ΔT_K in (-ΔT_b_K, 0.0, ΔT_b_K)
        lead_end_m = breakpoints(fibers_b[ΔT_K].path)[2]
        lead_change_m[ΔT_K] = lead_end_m - lead_length_m
    end
end

# ╔═╡ 931d917f-ad33-4e30-a104-e4912018aae2
begin
    length_without_joint_m = Dict()
    for ΔT_K in (-ΔT_b_K, 0.0, ΔT_b_K), factor in (1, magnification)
        path = PathModel()
        straight!(path; length = lead_length_m + factor * lead_change_m[ΔT_K])
        jumpto!(path; point = target, incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = radius_b_m)
        straight!(path; length = tail_length_m)
        model = FiberModel(path; cross_section, T_ref_K)
        ends_m = breakpoints(solve(model).path)
        length_without_joint_m[(ΔT_K, factor)] = ends_m[3] - ends_m[2]
    end
end

# ╔═╡ 039c2aaa-0a9f-4b7f-903c-7e162ecde7b3
begin
    joint_angles = Dict()
    for ΔT_K in (-ΔT_b_K, 0.0, ΔT_b_K), factor in (1, magnification)
        added_m = nominal_connector_m - length_without_joint_m[(ΔT_K, factor)]
        # φ - sin φ increases with φ, and 50° bounds the joints of this figure.
        φ_low, φ_high = 0.0, deg2rad(50)
        for _ in 1:60
            φ = (φ_low + φ_high) / 2
            if 4radius_b_m * (φ - sin(φ)) < added_m
                φ_low = φ
            else
                φ_high = φ
            end
        end
        joint_angles[(ΔT_K, factor)] = (φ_low + φ_high) / 2
    end
end

# ╔═╡ ec3a4680-bc06-4333-8564-50ea63ebc6eb
begin
    drawn_fibers = Dict()
    for ΔT_K in (-ΔT_b_K, 0.0, ΔT_b_K), factor in (1, magnification)
        path = PathModel()
        # A :T_K meta, here of zero, gives the connector its joint.
        straight!(path; length = lead_length_m + factor * lead_change_m[ΔT_K],
                  meta = [MetaAdd(:T_K, 0.0)])
        jumpto!(path; point = target, incoming_tangent = (1.0, 0.0, 0.0),
                min_bend_radius = radius_b_m, joint_angle = joint_angles[(ΔT_K, factor)])
        straight!(path; length = tail_length_m)
        model = FiberModel(path; cross_section, T_ref_K)
        fiber = solve(model)
        # A guard: the joint gives the connector its nominal length.
        ends_m = breakpoints(fiber.path)
        connector_length_m = ends_m[3] - ends_m[2]
        abs(connector_length_m - nominal_connector_m) < 1e-9 ||
            error("ΔT = $ΔT_K K drawn ×$factor: the connector is $connector_length_m m " *
                  "long, not $nominal_connector_m m")
        drawn_fibers[(ΔT_K, factor)] = fiber
    end
end

# ╔═╡ 3b315418-d550-4949-b534-007154a18ae5
@printf("(b) nominal joint angle %.4f° (Bifrost.jl's default %.4f°)\n",
        rad2deg(joint_angles[(0.0, 1)]), rad2deg(π / 6))

# ╔═╡ 5ed2de1a-bf8e-4c5a-8744-36595bb01f3b
for ΔT_K in (-ΔT_b_K, ΔT_b_K)
    joint_change = joint_angles[(ΔT_K, 1)] - joint_angles[(0.0, 1)]
    drawn_joint = joint_angles[(ΔT_K, magnification)]
    @printf("(b) ΔT = %+5.1f K: lead %+.2f µm, joint %+.2f µrad; ", ΔT_K,
            1e6 * lead_change_m[ΔT_K], 1e6 * joint_change)
    @printf("drawn ×%d: joint %.1f°\n", magnification, rad2deg(drawn_joint))
end

# ╔═╡ abbc37c1-922f-41da-9368-2ec6c5bb5062
md"""
## Figure

(a) The connectors for each radius, with filled dots where arcs and straights meet and
open circles at the connector's ends. (b) The nominal route in black, and the heated
(orange) and cooled (blue) routes, magnified, each with the end of its lead and the ends
of its first arc and of the straight after it.
"""

# ╔═╡ 7973f628-c0ba-4945-a059-5b4198c22c6f
panel_a = let
    figure_defaults!()
    p = plot(; aspect_ratio = :equal, xlabel = "\$x\$ (m)", ylabel = "\$y\$ (m)",
             title = panel_label("a"), legend = :topleft, xlims = (-0.05, 1.55),
             ylims = (-0.1, 0.65))
    for (R, color) in zip(radii_m, palette(:default)[1:4])
        path = fibers_a[R].path
        s = range(0, last(breakpoints(path)); length = 1000)
        route_x = [position(path, sᵢ)[1] for sᵢ in s]
        route_y = [position(path, sᵢ)[2] for sᵢ in s]
        plot!(p, route_x, route_y; color, linewidth = 1.5,
              label = @sprintf("\$R = %g\$ m", R))
        # The lead's end, the joints inside the connector, and the connector's end.
        joints = fiber_breakpoints(fibers_a[R])[2:end-1]
        joint_x = [position(path, sᵢ)[1] for sᵢ in joints]
        joint_y = [position(path, sᵢ)[2] for sᵢ in joints]
        scatter!(p, joint_x, joint_y; color, markersize = 2.5, markerstrokewidth = 0,
                 label = "")
    end
    # The connector's ends, the same for every radius.
    path = fibers_a[radii_m[1]].path
    for s in breakpoints(path)[2:3]
        x, y = position(path, s)
        scatter!(p, [x], [y]; markershape = :circle, markercolor = :white,
                 markerstrokecolor = :black, markersize = 3, label = "")
    end
    p
end

# ╔═╡ ad7c3b01-af93-4c9b-a2c9-abc813efce0b
panel_b = let
    figure_defaults!()
    p = plot(; aspect_ratio = :equal, xlabel = "\$x\$ (m)", ylabel = "\$y\$ (m)",
             title = panel_label("b"), legend = :topleft, xlims = (-0.05, 1.55),
             ylims = (-0.1, 0.65))
    heated = (ΔT_b_K, RGB(0.88, 0.48, 0.22), @sprintf("lead \$+%g\$ K", ΔT_b_K))
    cooled = (-ΔT_b_K, palette(:default)[1], @sprintf("lead \$-%g\$ K", ΔT_b_K))
    for (ΔT_K, color, label) in (heated, cooled)
        fiber = drawn_fibers[(ΔT_K, magnification)]
        s = range(0, last(breakpoints(fiber.path)); length = 1000)
        route_x = [position(fiber.path, sᵢ)[1] for sᵢ in s]
        route_y = [position(fiber.path, sᵢ)[2] for sᵢ in s]
        plot!(p, route_x, route_y; color, linewidth = 1.2, label)
        # The lead's end, then the ends of the first arc and of the straight after it.
        joints = fiber_breakpoints(fiber)
        x, y = position(fiber.path, joints[2])
        scatter!(p, [x], [y]; color, markersize = 3, markerstrokewidth = 0, label = "")
        joint_x = [position(fiber.path, sᵢ)[1] for sᵢ in joints[3:4]]
        joint_y = [position(fiber.path, sᵢ)[2] for sᵢ in joints[3:4]]
        scatter!(p, joint_x, joint_y; color, markersize = 2.5, markerstrokewidth = 0,
                 label = "")
    end
    # The nominal route, drawn last so it sits on top.
    path = fibers_b[0.0].path
    s = range(0, last(breakpoints(path)); length = 1000)
    route_x = [position(path, sᵢ)[1] for sᵢ in s]
    route_y = [position(path, sᵢ)[2] for sᵢ in s]
    plot!(p, route_x, route_y; color = :black, linewidth = 1.5, label = "nominal")
    # Dots where arcs and straights meet. The joint's arcs meet each other with no change
    # in curvature, and get none.
    joints = Float64[]
    for sᵢ in fiber_breakpoints(fibers_b[0.0])[2:end-1]
        if curvature(path, sᵢ - 1e-6) != curvature(path, sᵢ + 1e-6)
            push!(joints, sᵢ)
        end
    end
    joint_x = [position(path, sᵢ)[1] for sᵢ in joints]
    joint_y = [position(path, sᵢ)[2] for sᵢ in joints]
    scatter!(p, joint_x, joint_y; color = :black, markersize = 2.5, markerstrokewidth = 0,
             label = "")
    for sᵢ in breakpoints(path)[2:3]
        x, y = position(path, sᵢ)
        scatter!(p, [x], [y]; markershape = :circle, markercolor = :white,
                 markerstrokecolor = :black, markersize = 3, label = "")
    end
    annotate!(p, 1.5, -0.05,
              text(@sprintf("\$\\mathrm{changes}\\times %d\$", magnification), 7, :right))
    p
end

# ╔═╡ 20669b3b-8816-44e6-87a7-9dfa1d2aee0e
fig = plot(panel_a, panel_b; layout = grid(1, 2), size = (700, 230), margin = 2Plots.mm)

# ╔═╡ 01b59aa3-3f64-4cdf-ad5d-80d36f27c2b7
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "connectors.pdf"))
    println("wrote ", joinpath(figure_dir, "connectors.pdf"))
end

# ╔═╡ Cell order:
# ╟─1cd10ee1-5330-4776-9413-028f95edce0d
# ╠═7b46da83-648b-40dc-82cb-1a0a457e67af
# ╟─fd664510-0319-4afc-b4e6-9066a99538ee
# ╟─a58da5fc-37b5-46aa-bc8d-0d6699827e28
# ╠═3a672aec-8870-490b-b5af-3b3dfa3b4a91
# ╠═6ccd1fcd-66c7-4d05-81f1-438259abc5d3
# ╟─f9011890-3404-4bce-98cb-ef2167aa415f
# ╠═7ae416b7-d192-4a91-b583-d364a2d5d337
# ╠═c1254acc-5ed1-45e9-ba6b-466314ccbe86
# ╟─5aafb077-e5dc-4530-8a37-d86ca982f157
# ╠═fdbdc89b-0247-4adc-99b8-d424d5da154f
# ╠═d7262429-b3a1-4345-ba46-99d45623dd3a
# ╠═931d917f-ad33-4e30-a104-e4912018aae2
# ╠═039c2aaa-0a9f-4b7f-903c-7e162ecde7b3
# ╠═ec3a4680-bc06-4333-8564-50ea63ebc6eb
# ╠═3b315418-d550-4949-b534-007154a18ae5
# ╠═5ed2de1a-bf8e-4c5a-8744-36595bb01f3b
# ╟─abbc37c1-922f-41da-9368-2ec6c5bb5062
# ╟─7973f628-c0ba-4945-a059-5b4198c22c6f
# ╟─ad7c3b01-af93-4c9b-a2c9-abc813efce0b
# ╟─20669b3b-8816-44e6-87a7-9dfa1d2aee0e
# ╠═01b59aa3-3f64-4cdf-ad5d-80d36f27c2b7
# ╟─95cbe70d-22a5-409e-b374-774bbe0a89fd
