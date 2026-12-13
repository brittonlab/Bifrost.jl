### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ ba4d9bbe-9725-5a1b-8e72-ee48dc4b634d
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
    using Bifrost, LinearAlgebra, Printf, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The spun fiber's closed forms, written independently of Bifrost.jl.
    SpunFiberTheory = include_module("spun-fiber-theory.jl")
    using .SpunFiberTheory
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ 011c5f3f-169c-5a84-915a-4d9042d09bb8
md"""
# Constant spin on a straight fiber

This notebook makes Fig. `fig:spin` of the Bifrost.jl paper, `spin-constant-abc.pdf`, and
prints the numbers Sec. `sec:demos:spin-basic` quotes.

A straight fiber with intrinsic birefringence ``Δβ``, spun at the constant rate ``ξ``,
has an exact Jones matrix (Eq. `eq:spinframe`), and its DGD is ``\partial_\omega Δβ`` times
the effective length ``L_\mathrm{eff}`` (Eq. `eq:dgdexact`); both are written out in
`spun-fiber-theory.jl`, independently of Bifrost.jl.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/spin-constant.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 76be91ce-522f-52d2-94fc-19fdcc197eb5
begin
    λ_m = 1550e-9
    T_ref_K = 297.15
    # The fiber of the spin figures: SMF-28 with an elliptical core, beat length 4.0 m.
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    # 1 µrad on J and 1e-4 fs on the DGD, far below the smallest DGD plotted (~0.01 fs).
    budgets = OutputBudgets(; J = 1e-6, J_dw = 1e-19)
end

# ╔═╡ 5d31ffe2-eb42-5b11-a187-b832b952f194
md"""
## A straight spun fiber

The fiber runs along ``+x`` and ends at the lab port, so `labframe!` adds no connector.
The `spin` keyword of `FiberModel` is the spin rate ``ξ`` in rad/m; without it the fiber
is unspun. For example, 30 m of the fiber spun at 1 turn/m:
"""

# ╔═╡ a6a9c43f-5ebc-5b00-bdcd-2cd4c1761aff
example = let
    path = PathModel()
    straight!(path; length = 30.0)
    labframe!(path; point = (30.0, 0.0, 0.0))
    model = FiberModel(path; cross_section, T_ref_K, spin = 2π)
    fiber = solve(model)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
    solve(problem; budgets)
end

# ╔═╡ cc82938a-a350-5602-9580-2b96f50cc859
example.J

# ╔═╡ c8bce412-fc5a-536e-8e23-b76a90743628
dgd(example.J, example.J_dw)

# ╔═╡ 934d0507-ad3b-5530-859e-68c398c14f68
md"""
The figure repeats these steps over the length and the spin rate.
"""

# ╔═╡ 83607364-52c8-5d88-babe-77048e300afd
md"""
One meter of the unspun fiber is a linear retarder, ``J = \mathrm{diag}(e^{iΔβL/2},
e^{-iΔβL/2})``, with DGD ``L\,\partial_\omega Δβ``.
"""

# ╔═╡ a9551011-702c-57e9-8226-9747908223f1
unspun_meter = let
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (1.0, 0.0, 0.0))
    model = FiberModel(path; cross_section, T_ref_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
    solve(problem; budgets)
end

# ╔═╡ 8ddae0dd-55e5-5cdb-abd8-75aef4e355cf
begin
    Δβ = phase_differential(unspun_meter.J)                  # rad/m
    ∂ωΔβ = dgd(unspun_meter.J, unspun_meter.J_dw)            # s/m
    @printf("Δβ = %.5f rad/m, L_B = %.4f m, ∂ωΔβ = %.5f fs/m\n", Δβ, 2π / Δβ,
            ∂ωΔβ * 1e15)
end

# ╔═╡ 23f35a7f-6410-5849-bdd0-bcaa57ebbf06
begin
    spin_turns_per_m = (0.25, 0.5, 1.0)
    dgd_theory_s(length_m, ξ) = ∂ωΔβ * effective_length(length_m, ξ, Δβ)  # Eq. dgdexact
    length_c_m = 30.0           # the fiber length of panel (c)
end

# ╔═╡ e77aab6d-81ea-5f52-aa86-8ae1ec12a7ab
md"""
## The Jones matrix against the closed form

The Jones matrix at three spin rates and four lengths, against Eq. `eq:spinframe`.
"""

# ╔═╡ 8a4f2c61-3b7d-4e19-a5c8-0d2e6f9b7a14
let
    deviations = Float64[]
    for length_m in (0.3, 7.1, 30.0, 60.0), turns_per_m in spin_turns_per_m
        ξ = 2π * turns_per_m
        path = PathModel()
        straight!(path; length = length_m)
        labframe!(path; point = (length_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin = ξ)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        push!(deviations, opnorm(solution.J - J_spun(length_m, ξ, Δβ)))
    end
    @printf("max ‖J_Bifrost - R(ξL)exp(K̃L)‖ = %.1e\n", maximum(deviations))
end

# ╔═╡ 57367c86-d2e7-548f-b943-33e0425211b6
md"""
The fiber solver integrates in the co-rotating frame, where the generator is constant. As
an independently routed check, the transported-frame generators `FiberPath.generator_K`
and `FiberPath.generator_Kω` are integrated directly, with the internal kernel of
`PathIntegral`: the public `solve` always takes the co-rotating route.
"""

# ╔═╡ 0ed40977-fc1d-5fa9-b32a-c08f12d910aa
let
    deviations = Float64[]
    for turns_per_m in spin_turns_per_m
        path = PathModel()
        straight!(path; length = length_c_m)
        labframe!(path; point = (length_c_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin = 2π * turns_per_m)
        fiber = solve(model)
        K = FiberPath.generator_K(fiber, λ_m)
        K_ω = FiberPath.generator_Kω(fiber, λ_m)
        breaks = FiberPath.fiber_breakpoints(fiber)
        J, J_dω, _ = PathIntegral._propagate_piecewise_sensitivity(K, K_ω, breaks;
                                                                    verbose = false)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        push!(deviations, abs(dgd(J, J_dω) / dgd(solution.J, solution.J_dw) - 1))
    end
    @printf("direct transported-frame integration: max relative DGD difference %.1e\n",
            maximum(deviations))
end

# ╔═╡ 7134b297-2ef3-5629-86a5-6b37f29b3c04
md"""
## DGD against spin rate

Panel (c): the DGD of 30 m of fiber against spin rate, on log–log axes, at log-spaced
rates from 0.01 to 4 turns/m. A linear sweep from 0 to 4 turns/m, the unspun fiber
included, is checked against Eq. `eq:dgdexact` too.
"""

# ╔═╡ a39e81fc-5736-5123-be37-22ad2c844771
turns_c_per_m = 0.0:0.1:4.0

# ╔═╡ 63e60bff-e5cc-50cd-9155-91a4d51e81a2
begin
    dgd_c_s = Float64[]
    for turns_per_m in turns_c_per_m
        spin = turns_per_m == 0 ? nothing : 2π * turns_per_m     # unspun at 0
        path = PathModel()
        straight!(path; length = length_c_m)
        labframe!(path; point = (length_c_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        push!(dgd_c_s, dgd(solution.J, solution.J_dw))
    end
end

# ╔═╡ bc582f46-bbc0-5f62-a949-6a26933a16d8
begin
    dgd_c_theory_s = [dgd_theory_s(length_c_m, 2π * turns_per_m)
                      for turns_per_m in turns_c_per_m]
    deviation_c = maximum(abs.(dgd_c_s ./ dgd_c_theory_s .- 1))
    @printf("(c) max |Bifrost/Eq.(dgdexact) - 1| at L = %g m: %.1e\n", length_c_m,
            deviation_c)
    for turns_per_m in (0.25, 1.0, 4.0)
        dgd_spun_s = dgd_theory_s(length_c_m, 2π * turns_per_m)
        @printf("(c) %.2f turns/m: DGD(%g m) = %.2f fs, suppression ×%.1f\n", turns_per_m,
                length_c_m, dgd_spun_s * 1e15,
                dgd_theory_s(length_c_m, 0) / dgd_spun_s)
    end
end

# ╔═╡ c8e49e9e-8563-492d-8162-02e3026d1ec9
turns_c_log_per_m = 10 .^ range(-2, log10(4); length = 31)

# ╔═╡ ee274158-1e1c-48b6-9401-48b1eaa23031
begin
    dgd_c_log_s = Float64[]
    for turns_per_m in turns_c_log_per_m
        spin = 2π * turns_per_m
        path = PathModel()
        straight!(path; length = length_c_m)
        labframe!(path; point = (length_c_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        push!(dgd_c_log_s, dgd(solution.J, solution.J_dw))
    end
end

# ╔═╡ 1c80db9c-8c0a-4c3c-9f63-c880ca7f6a8e
let
    theory_s = [dgd_theory_s(length_c_m, 2π * turns_per_m)
                for turns_per_m in turns_c_log_per_m]
    @printf("(c) log-spaced rates: max |Bifrost/Eq.(dgdexact) - 1| = %.1e\n",
            maximum(abs.(dgd_c_log_s ./ theory_s .- 1)))
end

# ╔═╡ 17b54d3e-237d-5909-b364-60e6a0f429b0
md"""
## The output polarization

Panels (a) and (b), for horizontal input, `Canonical.H()`. The output state is
`J * Canonical.H()`; `azimuth` and `stokes` read it. Panel (b) is the azimuth against
length, unwrapped, and panel (a) the path on the Poincaré sphere.
"""

# ╔═╡ 5badd952-2950-5956-93dc-6b8600ad24c1
lengths_b_m = range(0.02, 60; length = 3000)

# ╔═╡ 30be33a1-d976-5dac-ae70-b2ba0c8feac4
begin
    azimuth_bifrost = Dict()
    for turns_per_m in spin_turns_per_m
        azimuths = Float64[]
        for length_m in lengths_b_m
            path = PathModel()
            straight!(path; length = length_m)
            labframe!(path; point = (length_m, 0.0, 0.0))
            model = FiberModel(path; cross_section, T_ref_K, spin = 2π * turns_per_m)
            fiber = solve(model)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
            solution = solve(problem; budgets)
            push!(azimuths, azimuth(solution.J * Canonical.H()))
        end
        # An azimuth is defined modulo π; unwrap makes it continuous in length.
        azimuth_bifrost[turns_per_m] = unwrap(azimuths)
    end
end

# ╔═╡ ba1b44f9-7d9a-5190-8013-c2dbc943e618
begin
    azimuth_theory = Dict()
    for turns_per_m in spin_turns_per_m
        azimuths = Float64[]
        for length_m in lengths_b_m
            J = JonesMatrix(J_spun(length_m, 2π * turns_per_m, Δβ))
            push!(azimuths, azimuth(J * Canonical.H()))
        end
        azimuth_theory[turns_per_m] = unwrap(azimuths)
    end
end

# ╔═╡ d1f3bfc8-74da-5acb-a448-6a5d37c4a38a
begin
    deviation_b = maximum(maximum(abs.(azimuth_bifrost[t] .- azimuth_theory[t]))
                          for t in spin_turns_per_m)
    @printf("(b) max |azimuth Bifrost - closed form| = %.1e rad\n", deviation_b)
    for turns_per_m in spin_turns_per_m
        ξ = 2π * turns_per_m
        rate = (Ω_spun(ξ, Δβ) - 2ξ) / 2
        ellipticity = Float64[]
        for length_m in lengths_b_m
            S = stokes(JonesMatrix(J_spun(length_m, ξ, Δβ)) * Canonical.H())
            push!(ellipticity, abs(asin(S[4]) / 2))
        end
        @printf("(b) %.2f turns/m: azimuth(60 m) = %.1f°, ", turns_per_m,
                rad2deg(azimuth_bifrost[turns_per_m][end]))
        @printf("mean rate -(Ω-2ξ)/2 = %.4f rad/m (%.2f°/m), max |ellipticity| %.1f°\n",
                -rate, -rad2deg(rate), rad2deg(maximum(ellipticity)))
    end
end

# ╔═╡ d54c3a3b-91d0-57ee-9487-55f7dcffe2be
md"""
The sphere shows the fiber spun at 0.5 turns/m over its first 6 m.
"""

# ╔═╡ 2e5073a2-ba6d-593f-b3d9-a564f492b369
begin
    sphere_turns_per_m = 0.5
    sphere_length_m = 6.0
    lengths_a_m = range(0.01, sphere_length_m; length = 1000)
end

# ╔═╡ bda6915d-25bb-5e6d-8421-18527f3d027d
begin
    stokes_spun = []
    for length_m in lengths_a_m
        path = PathModel()
        straight!(path; length = length_m)
        labframe!(path; point = (length_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin = 2π * sphere_turns_per_m)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        push!(stokes_spun, stokes(solution.J * Canonical.H())[2:4])
    end
end

# ╔═╡ 2eb15659-cc2b-5bd1-82c4-bbae1a38fe77
md"""
## Figures
"""

# ╔═╡ 5901c55e-a108-5009-a09c-1ca9b8e2c754
begin
    color_of = Dict(zip(spin_turns_per_m, palette(:default)[1:3]))
    rate_label(turns_per_m) =
        @sprintf("%g turn%s/m", turns_per_m, turns_per_m == 1 ? "" : "s")
end

# ╔═╡ 273f3ccd-9fc7-5120-b7ed-aca4c665fd98
# (a) Orthographic view of the Poincaré sphere (S1, S2, S3) from 12° above the equator,
# turned `view_azimuth_deg` about S3; back-side lines are dotted. The equal-aspect sphere is narrower than its cell, so a title would
# not line up with the other panels' titles; `label_xy` places the label in data
# coordinates instead, set by eye.
function sphere_panel(view_azimuth_deg; label_xy, xlims, ylims, legend_column, legend)
    v̂ = normalize([cosd(12) * cosd(view_azimuth_deg),
                   cosd(12) * sind(view_azimuth_deg), sind(12)])     # toward viewer
    û = normalize(cross([0.0, 0.0, 1.0], v̂))
    ŵ = cross(v̂, û)
    proj(s) = (dot(s, û), dot(s, ŵ))
    front(s) = dot(s, v̂) >= 0
    function sphere_line!(p, ss; label = "", back = (; linestyle = :dot), kw...)
        xy = proj.(ss)
        f = front.(ss)
        for (sel, style, lab) in ((f, (;), label), (.!f, back, ""))
            x = [sel[i] ? xy[i][1] : NaN for i in eachindex(ss)]
            y = [sel[i] ? xy[i][2] : NaN for i in eachindex(ss)]
            plot!(p, x, y; label = lab, kw..., style...)
        end
    end
    panel = plot(; aspect_ratio = :equal, axis = false, ticks = false, framestyle = :none,
                 legend, legend_column, legendfontsize = 7, xlims, ylims)
    circle_angles = range(0, 2π; length = 400)
    plot!(panel, cos.(circle_angles), sin.(circle_angles); color = :gray60,
          linewidth = 0.8, label = "")
    for circle in ([[cos(t), sin(t), 0.0] for t in circle_angles],
                   [[cos(t), 0.0, sin(t)] for t in circle_angles],
                   [[0.0, cos(t), sin(t)] for t in circle_angles])
        sphere_line!(panel, circle; color = :gray60, linewidth = 0.5)
    end
    for (s, name, dx, dy) in (([1.0, 0, 0], "\$S_1\$", 0.13, 0.08),
                              ([0, 1.0, 0], "\$S_2\$", 0.18, 0.0),
                              ([0, 0, 1.0], "\$S_3\$", 0.0, 0.15))
        x, y = proj(s)
        annotate!(panel, x + dx, y + dy, text(name, 8, :center))
    end
    sphere_line!(panel, stokes_spun; line_z = collect(lengths_a_m), color = :viridis,
                 linewidth = 2, label = "spun, " * rate_label(sphere_turns_per_m),
                 colorbar = false)
    x0, y0 = proj([1.0, 0, 0])
    scatter!(panel, [x0], [y0]; color = :black, markersize = 3, label = "")
    annotate!(panel, label_xy..., text(panel_label("a"), 9, :left))
    return panel
end

# ╔═╡ acd03915-faec-5b99-9244-39d77255457e
# (b) Output azimuth against length: Bifrost.jl's, as lines over lengths up to `xmax_m`,
# with the azimuth axis fitted to them.
function azimuth_panel(; xmax_m)
    in_view = lengths_b_m .<= xmax_m
    lowest = minimum(minimum(rad2deg.(azimuth_bifrost[t][in_view]))
                     for t in spin_turns_per_m)
    panel = plot(; xlabel = "fiber length \$L\$ (m)", ylabel = "output azimuth (deg)",
                 title = panel_label("b"), legend = :bottomleft, xlims = (0, xmax_m),
                 ylims = (1.03lowest, -0.03lowest))
    for turns_per_m in spin_turns_per_m
        plot!(panel, lengths_b_m, rad2deg.(azimuth_bifrost[turns_per_m]);
              color = color_of[turns_per_m], label = rate_label(turns_per_m))
    end
    return panel
end

# ╔═╡ 37222d37-a09e-5377-85f1-2d742f57958e
# (c) DGD at 30 m against spin rate, on log–log axes, with the fast-spin limit drawn down
# to the slowest rate shown, where it overshoots the DGD.
function dgd_rate_panel()
    unspun_fs = dgd_theory_s(length_c_m, 0.0) * 1e15
    panel = plot(; xlabel = "spin rate \$\\xi/2\\pi\$ (turns/m)",
                 ylabel = @sprintf("DGD at %g m (fs)", length_c_m),
                 title = panel_label("c"), xscale = :log10, yscale = :log10,
                 xlims = (0.01, 4), ylims = (1, max(100, 1.5unspun_fs)),
                 legend = :bottomleft, xticks = ([0.01, 0.1, 1], ["0.01", "0.1", "1"]),
                 yticks = ([1, 10, 100], ["1", "10", "100"]))
    turns_line_per_m = 10 .^ range(-2, log10(4); length = 4000)
    plot!(panel, turns_line_per_m,
          dgd_theory_s.(length_c_m, [2π * t for t in turns_line_per_m]) .* 1e15;
          color = :black, label = "theory")
    fast_limit_s = (Δβ ./ (2 .* [2π * t for t in turns_line_per_m])) .* ∂ωΔβ .*
                   length_c_m
    plot!(panel, turns_line_per_m, fast_limit_s .* 1e15; color = :gray,
          linestyle = :dot, label = "fast-spin limit")
    scatter!(panel, [NaN], [NaN]; color = :black, LEGEND_DOT..., label = "Bifrost.jl")
    scatter!(panel, turns_c_log_per_m, dgd_c_log_s .* 1e15; color = :black,
             markersize = 2.5, markerstrokewidth = 0, label = "")
    for turns_per_m in spin_turns_per_m
        scatter!(panel, [turns_per_m],
                 [dgd_theory_s(length_c_m, 2π * turns_per_m) * 1e15];
                 color = color_of[turns_per_m], markersize = 4, markerstrokewidth = 0,
                 label = "")
    end
    return panel
end

# ╔═╡ 0175f893-31a0-5c6e-b49d-c26e5057bbf4
md"""
Fig. `fig:spin`, as the paper sets it: panels (a)–(c) in one row, full page width. The
sphere shows the spun fiber alone, turned about ``S_3`` to face its path and to keep the
meridians clear of the outline. It fills its plot area, about the size of the plot boxes
of (b) and (c); its legend sits below that area, 5 mm under the sphere at
0.95 `\textwidth`. Panel (b) draws Bifrost.jl's azimuths as lines over the first 30 m,
where the retrograde ripple of the tilted eigenmodes shows; (c) is log–log.
"""

# ╔═╡ 224f64dd-20b5-5442-95bb-93694e4af931
fig_row = let
    figure_defaults!()
    panel_label_xy = (-1.18, 1.343)         # set by eye against (b) and (c)
    panel_a = sphere_panel(-35; label_xy = panel_label_xy,
                           xlims = (-1.02, 1.12), ylims = (-1.02, 1.02),
                           legend_column = 1, legend = (0.26, -0.148))
    plot(panel_a, azimuth_panel(; xmax_m = 30), dgd_rate_panel();
         layout = grid(1, 3; widths = [0.34, 0.33, 0.33]), size = (700, 250),
         margin = 2Plots.mm)
end

# ╔═╡ ad505dd1-b4ca-5469-bec9-3deafead59bf
begin
    mkpath(figure_dir)
    savefig(fig_row, joinpath(figure_dir, "spin-constant-abc.pdf"))
    println("wrote ", joinpath(figure_dir, "spin-constant-abc.pdf"))
end

# ╔═╡ Cell order:
# ╟─011c5f3f-169c-5a84-915a-4d9042d09bb8
# ╠═76be91ce-522f-52d2-94fc-19fdcc197eb5
# ╟─5d31ffe2-eb42-5b11-a187-b832b952f194
# ╠═a6a9c43f-5ebc-5b00-bdcd-2cd4c1761aff
# ╠═cc82938a-a350-5602-9580-2b96f50cc859
# ╠═c8bce412-fc5a-536e-8e23-b76a90743628
# ╟─934d0507-ad3b-5530-859e-68c398c14f68
# ╟─83607364-52c8-5d88-babe-77048e300afd
# ╠═a9551011-702c-57e9-8226-9747908223f1
# ╠═8ddae0dd-55e5-5cdb-abd8-75aef4e355cf
# ╠═23f35a7f-6410-5849-bdd0-bcaa57ebbf06
# ╟─e77aab6d-81ea-5f52-aa86-8ae1ec12a7ab
# ╠═8a4f2c61-3b7d-4e19-a5c8-0d2e6f9b7a14
# ╟─57367c86-d2e7-548f-b943-33e0425211b6
# ╠═0ed40977-fc1d-5fa9-b32a-c08f12d910aa
# ╟─7134b297-2ef3-5629-86a5-6b37f29b3c04
# ╠═a39e81fc-5736-5123-be37-22ad2c844771
# ╠═63e60bff-e5cc-50cd-9155-91a4d51e81a2
# ╠═bc582f46-bbc0-5f62-a949-6a26933a16d8
# ╠═c8e49e9e-8563-492d-8162-02e3026d1ec9
# ╠═ee274158-1e1c-48b6-9401-48b1eaa23031
# ╠═1c80db9c-8c0a-4c3c-9f63-c880ca7f6a8e
# ╟─17b54d3e-237d-5909-b364-60e6a0f429b0
# ╠═5badd952-2950-5956-93dc-6b8600ad24c1
# ╠═30be33a1-d976-5dac-ae70-b2ba0c8feac4
# ╠═ba1b44f9-7d9a-5190-8013-c2dbc943e618
# ╠═d1f3bfc8-74da-5acb-a448-6a5d37c4a38a
# ╟─d54c3a3b-91d0-57ee-9487-55f7dcffe2be
# ╠═2e5073a2-ba6d-593f-b3d9-a564f492b369
# ╠═bda6915d-25bb-5e6d-8421-18527f3d027d
# ╟─2eb15659-cc2b-5bd1-82c4-bbae1a38fe77
# ╟─5901c55e-a108-5009-a09c-1ca9b8e2c754
# ╟─273f3ccd-9fc7-5120-b7ed-aca4c665fd98
# ╟─acd03915-faec-5b99-9244-39d77255457e
# ╟─37222d37-a09e-5377-85f1-2d742f57958e
# ╟─0175f893-31a0-5c6e-b49d-c26e5057bbf4
# ╟─224f64dd-20b5-5442-95bb-93694e4af931
# ╠═ad505dd1-b4ca-5469-bec9-3deafead59bf
# ╟─ba4d9bbe-9725-5a1b-8e72-ee48dc4b634d
