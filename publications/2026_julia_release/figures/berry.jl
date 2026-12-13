### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ f7510c64-007f-5f68-9585-fab521756a50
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
    using Bifrost, LinearAlgebra, Printf, Statistics, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # Draws panel (a) as SVG.
    BerryDrawing = include_module("berry-drawing.jl")
    using .BerryDrawing
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ c193e589-2d67-5709-b84d-a1dce2d74c0c
md"""
# Geometric rotation of polarization in fiber

This notebook makes Fig. `fig:berry` of the Bifrost.jl paper and prints the numbers
Sec. `sec:demos:berry` quotes. A fiber with no twist or spin still rotates the
polarization when its tangent traces a closed loop on the sphere of directions: the
rotation equals the solid angle ``Ω`` the loop encloses (the Rytov–Berry rotation).
Bifrost.jl gets it from the Bishop frame it transports along the path. The figure
compares it with ``Ω`` and with the measurements of Tomita and Chiao (1986), Fig. 3.

It writes `berry-paths.svg`, panels (a1) and (a2), whose PDF
`publications/tools/build-figures.sh` builds; and `berry-theta.pdf` and
`berry-omega.pdf`, panels (b) and (c).

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/berry.jl [output folder]
```

The figures go to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 2e117e64-0bbd-522b-ab0d-763f8176796f
begin
    λ_m = 1550e-9
    T_ref_K = 297.15
    cross_section = SMF28()             # a circular core: no intrinsic birefringence
    budgets = OutputBudgets(; J = 1e-9)
end

# ╔═╡ 73ebbbc8-24a2-54ef-88f1-cb4b08dce13a
md"""
## The fiber and its Jones matrix

Each path below ends along ``+x``, so its Jones matrix is in the lab basis without a
`labframe!` connector, and `solve` is told so with `require_labframe = false`. The output
polarization for horizontal input is `J * Canonical.H()`, and its `azimuth` is the
rotation.
"""

# ╔═╡ 974eb130-02f7-5250-ae10-103e9067de40
md"""
## (a1) A corner path

The path starts along ``+x`` with ``e_1 = +y``, and turns to ``+y``, ``+z`` and ``+x``
again: the tangent traces one octant of the sphere of directions, ``Ω = π/2``. The last
run is longer, to keep the sketch clear.
"""

# ╔═╡ fca48fd9-a891-5b16-8a55-458f18809441
corner_radius_m = 0.25

# ╔═╡ c1ff1a74-52fd-5cc9-bba9-24f02f077d50
fiber_corner = let
    path = PathModel()
    straight!(path; length = 0.6)
    bend!(path; radius = corner_radius_m, angle = π / 2, axis_angle = 0.0)      # to +y
    straight!(path; length = 0.6)
    bend!(path; radius = corner_radius_m, angle = π / 2, axis_angle = π / 2)    # to +z
    straight!(path; length = 0.6)
    bend!(path; radius = corner_radius_m, angle = π / 2, axis_angle = π / 2)    # to +x
    straight!(path; length = 0.8)
    model = FiberModel(path; cross_section, T_ref_K)
    solve(model)
end

# ╔═╡ 97721306-f659-54ca-af04-464153e835f6
corner_ends_m = breakpoints(fiber_corner.path)

# ╔═╡ 432b15f2-478f-5ebf-b752-297b087de07e
# A guard: each bend turns the fiber to the direction its comment names.
for (k, direction) in zip((3, 5, 7), ([0, 1.0, 0], [0, 0, 1.0], [1.0, 0, 0]))
    if norm(tangent(fiber_corner.path, corner_ends_m[k]) .- direction) > 1e-9
        error("corner bend $(k ÷ 2) does not turn the fiber to $direction")
    end
end

# ╔═╡ a7ed96ac-d069-56c7-96cd-fdeca3a5e279
md"""
The Bishop frame turns by the solid angle about the fiber's axis, and the output azimuth
follows it.
"""

# ╔═╡ 2f9abed5-b19f-5c20-8d97-fdf6f5adebaa
let
    path = fiber_corner.path
    L = arc_length(path)
    e1_start = bishop_frame(path, 0.0).bishop_e1
    e1_end = bishop_frame(path, L).bishop_e1
    frame_turn = atan(dot(cross(e1_start, e1_end), tangent(path, L)), dot(e1_start, e1_end))
    problem = PropagationProblem(fiber_corner, λ_m; quantities = (:J,))
    solution = solve(problem; budgets, require_labframe = false)
    output_azimuth = azimuth(solution.J * Canonical.H())
    @printf("(a1) L = %.3f m, Bishop frame turned by %.4f°, output azimuth %.4f°\n",
            L, rad2deg(frame_turn), rad2deg(output_azimuth))
end

# ╔═╡ 465f524b-523f-5e5e-a4ca-a6c27c378934
md"""
## (b) A sweep of helices

A uniform helix of ``N`` turns, whose tangent makes the pitch angle ``θ_p`` with its axis,
encloses ``Ω = 2πN(1 - \cos θ_p)``. Tomita and Chiao's geometry has 1.8 m of fiber per
turn, so the helix radius and pitch follow from ``θ_p``, and its bend radius is never
below 1.8 m / 2π = 0.29 m. `helix!` winds it, between short leads.
"""

# ╔═╡ 36ea8094-d48f-5fd0-97cc-ac8e60947c71
# The solid angle of N turns of a helix of pitch angle θp, in sr; the closed form that
# Bifrost's rotation is checked against.
solid_angle(N, θp) = 2π * N * (1 - cos(θp))

# ╔═╡ 9c7bd29e-a678-5b1c-9ab1-febb73417560
length_per_turn_m = 1.8

# ╔═╡ 3c79a98c-2530-5efa-9860-cf5b528c90d5
pitch_angles = deg2rad.(1.0:1.0:89.0)

# ╔═╡ 07b8c6cc-9771-585d-ba94-d3f61707aca6
begin
    rotation_by_turns = Dict()
    for N in 1:3
        rotations = Float64[]
        for θp in pitch_angles
            path = PathModel()
            straight!(path; length = 0.1)
            helix!(path; radius = length_per_turn_m * sin(θp) / 2π,
                   pitch = length_per_turn_m * cos(θp), turns = N)
            straight!(path; length = 0.1)
            model = FiberModel(path; cross_section, T_ref_K)
            fiber = solve(model)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
            solution = solve(problem; budgets, require_labframe = false)
            push!(rotations, azimuth(solution.J * Canonical.H()))
        end
        # An azimuth is defined modulo π; unwrap makes the rotation continuous in θp.
        rotation_by_turns[N] = unwrap(rotations)
    end
end

# ╔═╡ b924ad12-a582-5295-a1f2-3b0efc0efdf9
for N in 1:3
    deviation = maximum(abs.(rotation_by_turns[N] .- solid_angle.(N, pitch_angles)))
    @printf("(b) N = %d: max |rotation − Ω| = %.2e rad (%.3f°) over θp = 1–89°\n",
            N, deviation, rad2deg(deviation))
end

# ╔═╡ c9f733eb-2d84-577d-b482-4f058dd71647
md"""
The residual is the coil's bend birefringence: a coil 10 times larger bends 10 times
less, and the residual falls 100-fold.
"""

# ╔═╡ cc48b323-9a51-5a12-83c8-cfa5935fb1e9
let
    N, θp = 3, deg2rad(60)
    residuals = Float64[]
    for coil_length_per_turn_m in (length_per_turn_m, 10length_per_turn_m)
        path = PathModel()
        straight!(path; length = 0.1)
        helix!(path; radius = coil_length_per_turn_m * sin(θp) / 2π,
               pitch = coil_length_per_turn_m * cos(θp), turns = N)
        straight!(path; length = 0.1)
        model = FiberModel(path; cross_section, T_ref_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem; budgets, require_labframe = false)
        rotation = azimuth(solution.J * Canonical.H())
        # An azimuth is defined modulo π.
        push!(residuals, rem(rotation - solid_angle(N, θp), π, RoundNearest))
    end
    @printf("(b) N = 3, θp = 60°: rotation − Ω = %.2e rad at 1.8 m/turn, %.2e at 18 m\n",
            residuals[1], residuals[2])
end

# ╔═╡ 307a5751-a400-5ecc-a686-1a7ef4006a9a
md"""
## The measurements

Tomita and Chiao's Fig. 3: the kind of path, the solid angle ``Ω``, the measured rotation
``Θ``, and whether they drew the typical error bar on the point.
"""

# ╔═╡ 3f67a39c-820f-5fec-919a-810da1e0fb51
tomita_chiao = let
    file = joinpath(@__DIR__, "data", "tomita1986-fig3.csv")
    kind, Ω, Θ, bar = Symbol[], Float64[], Float64[], Bool[]
    lines = filter(line -> !startswith(line, "#"), readlines(file))
    for line in lines[2:end]                    # after the header
        fields = split(line, ",")
        push!(kind, Symbol(fields[1]))
        push!(Ω, parse(Float64, fields[2]))
        push!(Θ, parse(Float64, fields[3]))
        push!(bar, fields[4] == "1")
    end
    (; kind, Ω, Θ, bar)
end

# ╔═╡ c0bb4971-9956-5af0-b784-09c07a0056fb
let
    measured_error = abs.(tomita_chiao.Θ .- tomita_chiao.Ω)
    @printf("Tomita–Chiao: max |Θ − Ω| = %.2f rad, mean %.3f rad, over %d points\n",
            maximum(measured_error), mean(measured_error), length(tomita_chiao.Ω))
end

# ╔═╡ c9919871-df0f-51ff-9d89-d060efe5f4a3
md"""
A single-turn uniform helix has ``Ω = 2π(1 - \cos θ_p)``, which gives the pitch angle of
each of their uniform helices.
"""

# ╔═╡ 838c73da-b807-5dea-b97f-aec69d1d554c
begin
    uniform = tomita_chiao.kind .== :uniform
    uniform_Ω, uniform_Θ = tomita_chiao.Ω[uniform], tomita_chiao.Θ[uniform]
    uniform_pitch_angles = acos.(1 .- uniform_Ω ./ 2π)
    for (Ω, Θ, θp) in zip(uniform_Ω, uniform_Θ, uniform_pitch_angles)
        @printf("Tomita–Chiao uniform helix: Ω = %.3f, Θ = %.3f, Θ − Ω = %+.3f rad, ",
                Ω, Θ, Θ - Ω)
        @printf("θp = %.1f°\n", rad2deg(θp))
    end
end

# ╔═╡ f7e6df5a-3eef-5b7d-8c6a-b4d75519eae5
md"""
## Figures (b) and (c)
"""

# ╔═╡ e23993fd-9512-5c69-92c7-422b683ada4b
begin
    colors = palette(:default)[1:3]
    pitch_angles_line = range(0, π / 2; length = 400)
    shown = 1:4:length(pitch_angles)
    # Half the typical error bar of their Fig. 3 (0.23 and 0.22 rad), in rad.
    tomita_chiao_error = 0.115
    measured_style = (; markershape = :circle, markercolor = :white,
                      markerstrokecolor = :black, color = :black, markersize = 3.5)
end

# ╔═╡ 38a25ccd-29d4-5f1f-a870-715e1c2d4323
panel_b = let
    figure_defaults!()
    panel = plot(; xlabel = "pitch angle \$\\theta_p\$ (deg)", ylabel = "rotation (deg)",
                 title = " ", legend = :topleft, xlims = (0, 90), ylims = (0, 1150),
                 yticks = 0:180:1080)
    plot!(panel, [NaN], [NaN]; color = :black, label = "\$\\Omega\$")
    scatter!(panel, [NaN], [NaN]; color = :black, LEGEND_DOT..., label = "Bifrost.jl")
    for N in 1:3
        plot!(panel, rad2deg.(pitch_angles_line),
              rad2deg.(solid_angle.(N, pitch_angles_line)); color = colors[N], label = "")
        scatter!(panel, rad2deg.(pitch_angles[shown]),
                 rad2deg.(rotation_by_turns[N][shown]); color = colors[N], markersize = 3,
                 markerstrokewidth = 0, label = "")
        annotate!(panel, 86, rad2deg(solid_angle(N, deg2rad(86))) + 70,
                  text("\$N = $N\$", 8, colors[N], :right))
    end
    panel
end

# ╔═╡ 7fe9c7cb-ae63-58ed-878f-cd7e211718ad
panel_c = let
    figure_defaults!()
    panel = plot(; xlabel = "solid angle \$\\Omega\$ (sr)", ylabel = "rotation (rad)",
                 title = " ", legend = :bottomright, xlims = (0, 7), ylims = (0, 7))
    plot!(panel, [0, 7], [0, 7]; color = :black, label = "\$\\Omega\$")
    scatter!(panel, [NaN], [NaN]; color = :black, LEGEND_DOT..., label = "Bifrost.jl")
    for N in 1:3
        Ωs = solid_angle.(N, pitch_angles)
        in_view = Ωs .<= 7
        scatter!(panel, Ωs[in_view][1:2:end], rotation_by_turns[N][in_view][1:2:end];
                 color = colors[N], markersize = 2.5, markerstrokewidth = 0, label = "")
    end
    scatter!(panel, tomita_chiao.Ω, tomita_chiao.Θ; measured_style...,
             label = "Measured")
    # The typical error bar, on the point Tomita and Chiao drew it on.
    let with_bar = tomita_chiao.bar
        scatter!(panel, tomita_chiao.Ω[with_bar], tomita_chiao.Θ[with_bar];
                 measured_style...,
                 xerror = fill(tomita_chiao_error, count(with_bar)),
                 yerror = fill(tomita_chiao_error, count(with_bar)), label = "")
    end
    panel
end

# ╔═╡ 07e00c9b-0a7d-55f4-8367-457b14b6fd29
# The panel label sits `x` from the figure's left edge, in the (blank) title row, to line
# up with (a1) above, whose tag is 4/344 of the width in. The axes' place on the page is
# known only once laid out, so lay out once, then annotate in data coordinates.
function edge_label!(p, c; x = 4 / 344 * 340 * Plots.px, above = 4Plots.mm)
    savefig(p, joinpath(mktempdir(), "layout.pdf"))
    subplot = p[1]
    box = Plots.plotarea(subplot)
    (x0, x1), (y0, y1) = Plots.xlims(subplot), Plots.ylims(subplot)
    x_data = x0 + (x - Plots.left(box)) / Plots.width(box) * (x1 - x0)
    y_data = y1 + above / Plots.height(box) * (y1 - y0)
    return annotate!(p, x_data, y_data, text(panel_label(c), 9, :left))
end

# ╔═╡ ef400a8e-8f41-5c74-b1fa-aee75e46e3cc
fig_b = edge_label!(plot(panel_b; size = (340, 235), margin = 2Plots.mm), "b")

# ╔═╡ b757fd88-da3c-5698-9b2a-b5c85f9013b5
fig_c = edge_label!(plot(panel_c; size = (340, 235), margin = 2Plots.mm), "c")

# ╔═╡ 34ddb36b-53e9-51bb-ad38-193e858cb2d5
begin
    mkpath(figure_dir)
    for (fig, name) in ((fig_b, "berry-theta.pdf"), (fig_c, "berry-omega.pdf"))
        savefig(fig, joinpath(figure_dir, name))
        println("wrote ", joinpath(figure_dir, name))
    end
end

# ╔═╡ dbd2cfb9-6e81-592c-bdfb-8c8408246c4d
md"""
## Figure (a)

(a1): ``e_1`` at the entry, midway along each segment but the last, and at the exit; an
arrow beside the first run and each bend names the direction the fiber leaves in. (a2):
an illustrative helix, three turns at ``θ_p = 75°``, seen 40° off square to its axis. The
drawing is SVG, made by `berry-drawing.jl` from the paths' Bishop frames.
"""

# ╔═╡ e416732c-99a9-55b2-a96b-8ffe2c5824fd
helix_a2 = let
    radius_m = 0.3
    path = PathModel()
    helix!(path; radius = radius_m, pitch = 2π * radius_m / tan(deg2rad(75)), turns = 3)
    model = FiberModel(path; cross_section, T_ref_K)
    solve(model).path
end

# ╔═╡ 1149ac8b-8bd2-5473-84a5-cc4f588694f8
camera_a2 = let
    axis = normalize(position(helix_a2, arc_length(helix_a2) / 3) .-
                     position(helix_a2, 0.0))
    n = normalize(cross(axis, [0, 0, 1.0]))
    side = -cross(axis, n)                    # 90° around the axis from n
    ε = deg2rad(40)                           # the view's angle off square to the axis
    Camera(-(cos(ε) .* side .+ sin(ε) .* axis), axis)
end

# ╔═╡ ff25bb3e-c849-5b56-92cf-abea3bf25c04
begin
    segment_middles_m = (corner_ends_m[1:end-1] .+ corner_ends_m[2:end]) ./ 2
    # Each run: its start and end along the fiber, its label, its side where the fiber is
    # straight, and the label's page offset.
    corner_runs = [(0.08, 0.45, "x", [0, 0, 1.0], (-10, 2)),
                   (corner_ends_m[2], corner_ends_m[3], "y", nothing, (4, 12)),
                   (corner_ends_m[4], corner_ends_m[5], "z", nothing, (10, -6)),
                   (corner_ends_m[6], corner_ends_m[7], "x", nothing, (-12, -6))]
end

# ╔═╡ abbfc131-53a9-54bb-b89f-c2f7098ecc06
begin
    mkpath(figure_dir)
    berry_paths_svg = joinpath(figure_dir, "berry-paths.svg")
    draw_paths(berry_paths_svg, fiber_corner.path, helix_a2;
               kw_corner = (; cam = Camera(deg2rad(200), deg2rad(35)), ℓ = 0.3,
                            ticks = [0.0; segment_middles_m[1:6]; corner_ends_m[end]],
                            runs = corner_runs, arcfrac = 0.25, labdx = (-4, -8),
                            triad_at = (20, 60)),
               kw_helix = (; cam = camera_a2, turns = 3, kθ = 3, θat = :back, θℓ = 0.45,
                           θarc = 0.55, θlab = 0.95, θdx = (-2, -2)))
    println("wrote ", berry_paths_svg)
    HTML(read(berry_paths_svg, String))
end

# ╔═╡ Cell order:
# ╟─c193e589-2d67-5709-b84d-a1dce2d74c0c
# ╠═2e117e64-0bbd-522b-ab0d-763f8176796f
# ╟─73ebbbc8-24a2-54ef-88f1-cb4b08dce13a
# ╟─974eb130-02f7-5250-ae10-103e9067de40
# ╠═fca48fd9-a891-5b16-8a55-458f18809441
# ╠═c1ff1a74-52fd-5cc9-bba9-24f02f077d50
# ╠═97721306-f659-54ca-af04-464153e835f6
# ╠═432b15f2-478f-5ebf-b752-297b087de07e
# ╟─a7ed96ac-d069-56c7-96cd-fdeca3a5e279
# ╠═2f9abed5-b19f-5c20-8d97-fdf6f5adebaa
# ╟─465f524b-523f-5e5e-a4ca-a6c27c378934
# ╠═36ea8094-d48f-5fd0-97cc-ac8e60947c71
# ╠═9c7bd29e-a678-5b1c-9ab1-febb73417560
# ╠═3c79a98c-2530-5efa-9860-cf5b528c90d5
# ╠═07b8c6cc-9771-585d-ba94-d3f61707aca6
# ╠═b924ad12-a582-5295-a1f2-3b0efc0efdf9
# ╟─c9f733eb-2d84-577d-b482-4f058dd71647
# ╠═cc48b323-9a51-5a12-83c8-cfa5935fb1e9
# ╟─307a5751-a400-5ecc-a686-1a7ef4006a9a
# ╠═3f67a39c-820f-5fec-919a-810da1e0fb51
# ╠═c0bb4971-9956-5af0-b784-09c07a0056fb
# ╟─c9919871-df0f-51ff-9d89-d060efe5f4a3
# ╠═838c73da-b807-5dea-b97f-aec69d1d554c
# ╟─f7e6df5a-3eef-5b7d-8c6a-b4d75519eae5
# ╟─e23993fd-9512-5c69-92c7-422b683ada4b
# ╟─38a25ccd-29d4-5f1f-a870-715e1c2d4323
# ╟─7fe9c7cb-ae63-58ed-878f-cd7e211718ad
# ╟─07e00c9b-0a7d-55f4-8367-457b14b6fd29
# ╠═ef400a8e-8f41-5c74-b1fa-aee75e46e3cc
# ╠═b757fd88-da3c-5698-9b2a-b5c85f9013b5
# ╠═34ddb36b-53e9-51bb-ad38-193e858cb2d5
# ╟─dbd2cfb9-6e81-592c-bdfb-8c8408246c4d
# ╠═e416732c-99a9-55b2-a96b-8ffe2c5824fd
# ╟─1149ac8b-8bd2-5473-84a5-cc4f588694f8
# ╟─ff25bb3e-c849-5b56-92cf-abea3bf25c04
# ╠═abbfc131-53a9-54bb-b89f-c2f7098ecc06
# ╟─f7510c64-007f-5f68-9585-fab521756a50
