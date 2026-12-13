### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 847d2889-5ac4-5d1a-bb3d-b934f4230575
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
    # The spun fiber's closed forms, written independently of Bifrost.jl.
    SpunFiberTheory = include_module("spun-fiber-theory.jl")
    using .SpunFiberTheory
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ c17a8261-73fc-514f-9382-7c6f0d1ae5cd
md"""
# A spun fiber wound in a coil

This notebook makes Fig. `fig:spin-bend` of the Bifrost.jl paper, `spin-bend.pdf`, and
prints the numbers Sec. `sec:demos:spin-interactions` quotes. Spin cannot suppress
birefringence whose axis is set externally, such as that of a bend. Przhiyalkovskiy et al.
(2020), Eqs. 22–23, give the net birefringence of a spun fiber wound in a coil of radius
``R``. Here Bifrost.jl winds the fiber of Fig. `fig:spin`, spun at 2 turns/m, into flat
coils of radius 0.1 to 3 m and compares.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/spin-bend.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 2f7011df-5d72-5d5e-b9dc-2bfbffb612d1
begin
    λ_m = 1550e-9
    T_ref_K = 297.15
    # The fiber of the spin figures: SMF-28 with an elliptical core, beat length 4.0 m.
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    spin_period_m = 0.5
    ξ = 2π / spin_period_m                                  # 2 turns/m, in rad/m
    # 1 µrad on the Poincaré sphere.
    budgets = OutputBudgets(; J = 1e-6, J_dw = 1e-19)
end

# ╔═╡ 49b94df3-765f-5cca-9075-6008edde64c3
md"""
## Theory, Eqs. 22–23

The intrinsic birefringence ``Δβ`` is the sum of the cross section's two linear terms,
and the bend adds ``Δβ_\mathrm{b}`` on the axis of the bend. Over whole spin periods the
fiber is a retarder of net birefringence ``\tilde Ω - 2ξ = (Ω - 2ξ)\sqrt{1 + \tilde σ^2}``,
with ``Ω = \sqrt{Δβ^2 + 4ξ^2}``, ``\tilde σ = Δβ_\mathrm{b} / [(1 + a^2)(Ω - 2ξ)]``,
``σ = Δβ/2ξ`` and ``a = (\sqrt{1 + σ^2} - 1)/σ``.
"""

# ╔═╡ 7b106cd0-1bff-5294-afbf-7238bee2c59c
Δβ = abs(birefringence_core_noncircularity(cross_section, λ_m, T_ref_K) +
         birefringence_thermal_stress_asymmetric(cross_section, λ_m, T_ref_K))

# ╔═╡ aa32fc02-96fa-504a-a2c1-cc59c69ade9f
bend_birefringence(radius_m) =
    abs(birefringence_bending(cross_section, λ_m, T_ref_K;
                              bend_curvature_per_m = 1 / radius_m))

# ╔═╡ fbad180a-ac28-5e5c-882c-634c67cf74ff
begin
    Ω = Ω_spun(ξ, Δβ)
    σ = Δβ / 2ξ
    a = (sqrt(1 + σ^2) - 1) / σ
    σ̃(radius_m) = bend_birefringence(radius_m) / ((1 + a^2) * (Ω - 2ξ))
    net_birefringence_theory(radius_m) = (Ω - 2ξ) * sqrt(1 + σ̃(radius_m)^2)  # Ω̃ − 2ξ
end

# ╔═╡ 5398ad70-2a79-5398-9248-b257fe75773b
md"""
## The coiled fiber

`bend!` winds a flat coil of whole turns near the target radius, holding a whole number of
spin periods, at least 8. Whole turns end the fiber at its start, along ``+x``, so
`labframe!` adds no connector there. The net birefringence is the Poincaré-sphere angle
of ``J``, `phase_differential(J)`, per unit length.
"""

# ╔═╡ 7f3e88b7-0365-55d4-8d43-1a1f610f5093
# 15 radii from 0.1 to 3 m, evenly spaced in log R.
radii_target_m = 10 .^ range(log10(0.1), log10(3.0); length = 15)

# ╔═╡ 6d146eec-48d4-519a-8c0e-66a0b569d82b
begin
    coil_radii_m = Float64[]
    net_birefringence = Float64[]
    for radius_target_m in radii_target_m
        # Whole turns near the target radius, holding a whole number of spin periods.
        turns = max(1, ceil(Int, 8spin_period_m / (2π * radius_target_m)))
        n_periods = round(Int, 2π * turns * radius_target_m / spin_period_m)
        radius_m = n_periods * spin_period_m / (2π * turns)
        path = PathModel()
        bend!(path; radius = radius_m, angle = 2π * turns)
        labframe!(path; point = (0.0, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin = ξ)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem; budgets)
        # The net birefringence is the Poincaré-sphere angle of J per unit length.
        fiber_length_m = n_periods * spin_period_m
        push!(coil_radii_m, radius_m)
        push!(net_birefringence, phase_differential(solution.J) / fiber_length_m)
    end
end

# ╔═╡ ab5cd76d-46c0-5962-8471-8ae26a68a6b9
md"""
The two contributions are equal where ``\tilde σ = 1``.
"""

# ╔═╡ d533a1d0-a41e-5cc8-a60d-9134c25aaa2f
radius_equal_m = let
    # σ̃ falls as the radius grows. Bisect in log R.
    low_m, high_m = 0.05, 5.0
    for _ in 1:60
        middle_m = sqrt(low_m * high_m)
        if σ̃(middle_m) > 1
            low_m = middle_m
        else
            high_m = middle_m
        end
    end
    sqrt(low_m * high_m)
end

# ╔═╡ 302f05c0-a3b6-5e38-9559-a586a7337b52
begin
    theory = net_birefringence_theory.(coil_radii_m)
    deviation = maximum(abs.(net_birefringence ./ theory .- 1))
    @printf("Δβ = %.4f rad/m, σ = %.4f, residual circular Ω − 2ξ = %.5f rad/m\n", Δβ, σ,
            Ω - 2ξ)
    @printf("σ̃ = 1 at R = %.3f m (bend beat length %.0f m)\n", radius_equal_m,
            2π / bend_birefringence(radius_equal_m))
    @printf("max relative deviation, Bifrost vs Eqs. 22–23: %.1e over R = %.2f–%.2f m\n",
            deviation, minimum(coil_radii_m), maximum(coil_radii_m))
end

# ╔═╡ 402bd5bf-34a5-53c4-8261-a2cd5d810260
md"""
## Figure
"""

# ╔═╡ 3fbc3f03-1fd3-58f6-b691-37cc4020d16e
fig = let
    figure_defaults!()
    radii_line_m = 10 .^ range(log10(0.09), log10(3.3); length = 300)
    p = plot(; xscale = :log10, yscale = :log10, xlabel = "coil radius \$R\$ (m)",
             ylabel = "net birefringence (rad/m)", legend = :bottomleft,
             xlims = (0.09, 3.3), xticks = ([0.1, 0.3, 1, 3], ["0.1", "0.3", "1", "3"]))
    hline!(p, [Ω - 2ξ]; color = :gray50, linestyle = :dot,
           label = "spin only, \$\\Delta\\beta_c^\\mathrm{eff}\$")
    plot!(p, radii_line_m, bend_birefringence.(radii_line_m); color = :gray50,
          linestyle = :dash, label = "bend only, \$|\\Delta\\beta_\\mathrm{b}|\$")
    plot!(p, radii_line_m, net_birefringence_theory.(radii_line_m); color = :black,
          label = "Theory")
    vline!(p, [radius_equal_m]; color = :gray60, linestyle = :dot, linewidth = 0.8,
           label = "")
    scatter!(p, coil_radii_m, net_birefringence; color = palette(:default)[1],
             markersize = 3.5, markerstrokewidth = 0, label = "")
    # GR sizes legend markers on its own; this marker and stroke of one color draw a
    # legend dot the size of the plotted ones.
    scatter!(p, [NaN], [NaN]; color = palette(:default)[1], markersize = 2,
             markerstrokewidth = 2, markerstrokecolor = palette(:default)[1],
             label = "Bifrost.jl")
    plot(p; size = (340, 250), margin = 2Plots.mm)
end

# ╔═╡ 2aafda51-646c-5bb1-8100-63929ed3f712
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "spin-bend.pdf"))
    println("wrote ", joinpath(figure_dir, "spin-bend.pdf"))
end

# ╔═╡ Cell order:
# ╟─c17a8261-73fc-514f-9382-7c6f0d1ae5cd
# ╠═2f7011df-5d72-5d5e-b9dc-2bfbffb612d1
# ╟─49b94df3-765f-5cca-9075-6008edde64c3
# ╠═7b106cd0-1bff-5294-afbf-7238bee2c59c
# ╠═aa32fc02-96fa-504a-a2c1-cc59c69ade9f
# ╠═fbad180a-ac28-5e5c-882c-634c67cf74ff
# ╟─5398ad70-2a79-5398-9248-b257fe75773b
# ╠═7f3e88b7-0365-55d4-8d43-1a1f610f5093
# ╠═6d146eec-48d4-519a-8c0e-66a0b569d82b
# ╟─ab5cd76d-46c0-5962-8471-8ae26a68a6b9
# ╠═d533a1d0-a41e-5cc8-a60d-9134c25aaa2f
# ╠═302f05c0-a3b6-5e38-9559-a586a7337b52
# ╟─402bd5bf-34a5-53c4-8261-a2cd5d810260
# ╟─3fbc3f03-1fd3-58f6-b691-37cc4020d16e
# ╠═2aafda51-646c-5bb1-8100-63929ed3f712
# ╟─847d2889-5ac4-5d1a-bb3d-b934f4230575
