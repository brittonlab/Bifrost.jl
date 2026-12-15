### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 9a85193f-1f92-5197-b844-30613fa0ca44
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

# ╔═╡ cf80ab95-3a36-571f-aa3b-2d070b2f3a70
md"""
# Basic optical properties of a standard fiber

This notebook makes Fig. `fig:smf28` of the Bifrost.jl paper, `smf28.pdf`: the cross-section
report of `SMF28()` at 1550 nm, and its dispersion against the Corning SMF-28e+ datasheet
(PI1463, November 2024). The comparison table, Table `tab:smf28`, comes from
`smf28_table.jl`.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/smf28.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ e7e95b15-6c7e-5fe2-bc20-d1b42eee1275
begin
    cross_section = SMF28()
    T_datasheet_K = 296.15          # the datasheet's reference temperature, +23 °C
    nm = 1e-9
end

# ╔═╡ ba9f3281-9c96-54d1-84fb-d7e64ac495aa
md"""
## The cross-section report

`cross_section_report` collects the optical properties of a cross section at one
wavelength and temperature.
"""

# ╔═╡ 952571af-857c-570f-be3b-e2909251f56e
report_1550 = cross_section_report(cross_section; λ_m = 1550nm, T_K = T_datasheet_K)

# ╔═╡ c53f90a6-25db-5c0e-8cba-d6368dc16405
# The Petermann-II mode-field diameter, from the effective mode area.
mode_field_diameter_m = 2 * sqrt(report_1550.mode_area_eff_m2 / π)

# ╔═╡ 047be1c6-5d05-57e5-b0bb-ee264bce3800
md"""
## Dispersion

`dispersion_parameter` returns ``D`` in s/m², so ps/(nm km) is ``10^6`` times it. ``D``
rises through zero between 1301 and 1400 nm, and bisection finds the zero-dispersion
wavelength there, inside the material model's 1300–1700 nm range; ``D`` needs a little
room on either side for its derivative.
"""

# ╔═╡ 27e907c5-0191-51c2-b141-f524c1478df4
zero_dispersion_m = let
    low_m, high_m = 1301nm, 1400nm
    for _ in 1:60
        middle_m = (low_m + high_m) / 2
        if dispersion_parameter(cross_section, middle_m, T_datasheet_K) < 0
            low_m = middle_m
        else
            high_m = middle_m
        end
    end
    (low_m + high_m) / 2
end

# ╔═╡ 1036a53c-ada6-57b1-a579-5dafd03dacb4
md"""
## Figure

(a) The report at 1550 nm, drawn: the radial index profile, the effective index, and the
Gaussian mode intensity whose ``1/e^2`` diameter is the MFD. (b) ``D_\mathrm{CD}(λ)``
over the material model's range, with the datasheet's limits: the band of allowed
zero-dispersion wavelengths, and the upper limits at 1550 and 1625 nm, each with a
vertical line down to its wavelength.
"""

# ╔═╡ 11f88bab-fd7b-5154-ab29-5b20dbd4c044
panel_a = let
    figure_defaults!()
    n₁ = n_core(cross_section, 1550nm, T_datasheet_K)
    n₂ = n_cladding(cross_section, 1550nm, T_datasheet_K)
    n_eff = report_1550.n_phase_eff
    core_radius_um = 0.5e6 * cross_section.core_diameter_m
    mode_radius_um = 0.5e6 * mode_field_diameter_m
    radii_um = range(-15, 15, 601)
    index_profile = [abs(r) < core_radius_um ? n₁ : n₂ for r in radii_um]
    mode_intensity = @. exp(-2 * radii_um^2 / mode_radius_um^2)
    panel = plot(; xlabel = "radius (µm)", ylabel = "refractive index",
                 title = panel_label("a"), legend = false, xlims = (-15, 15),
                 ylims = (n₂ - 0.0015, n₁ + 0.0012),
                 yticks = ([n₂, n_eff, n₁], [@sprintf("%.4f", n) for n in (n₂, n_eff, n₁)]))
    plot!(panel, radii_um, index_profile; color = :black, linewidth = 1.2)
    hline!(panel, [n_eff]; color = :black, linestyle = :dash, linewidth = 0.8)
    annotate!(panel, 14.5, n_eff + 0.0006, text("\$n_\\mathrm{eff}\$", 8, :right))
    mode = twinx(panel)
    plot!(mode, radii_um, mode_intensity; color = palette(:default)[1], fill = 0,
          fillalpha = 0.2, linewidth = 1.2, ylims = (0, 1.25), legend = false,
          ylabel = "mode intensity", yguidefontcolor = palette(:default)[1],
          yticks = false, xlims = (-15, 15))
    annotate!(mode, 14.5, 1.19,
              text(@sprintf("\$V = %.2f,\\ \\mathrm{NA} = %.3f\$",
                            report_1550.normalized_frequency,
                            report_1550.numerical_aperture), 7, :right))
    annotate!(mode, 14.5, 1.07,
              text(@sprintf("\$\\mathrm{MFD} = %.1f\\,\\mu\\mathrm{m}\$",
                            1e6 * mode_field_diameter_m), 7, :right))
    panel
end

# ╔═╡ ce2edc8d-52e2-5e98-84f1-a331a6575373
panel_b = let
    figure_defaults!()
    wavelengths_m = range(1301nm, 1699nm; length = 400)
    D_ps_per_nm_km = [1e6 * dispersion_parameter(cross_section, λ_m, T_datasheet_K)
                      for λ_m in wavelengths_m]
    limit_blue = "#0a5fa0"          # a darker shade of the mode outline in (a)
    panel = plot(; xlabel = "wavelength (nm)",
                 ylabel = "\$D_\\mathrm{CD}\$ (ps/(nm km))",
                 title = panel_label("b"), legend = (0.17, 0.89), xlims = (1300, 1700),
                 ylims = (-3, 25))
    vspan!(panel, [1304, 1324]; color = :gray80, linewidth = 0,
           label = "spec: \$\\lambda_0\$")
    hline!(panel, [0]; color = :gray50, linewidth = 0.5, label = "")
    plot!(panel, wavelengths_m ./ nm, D_ps_per_nm_km; color = :black, label = "Bifrost.jl")
    for (limit_nm, limit_D) in ((1550, 18), (1625, 22))
        plot!(panel, [limit_nm, limit_nm], [-3, limit_D]; color = limit_blue,
              linestyle = :dash, linewidth = 0.8, label = "")
        annotate!(panel, limit_nm - 22, limit_D,
                  text("\$\\leq $limit_D\$", 7, :right, limit_blue))
    end
    scatter!(panel, [1550, 1625], [18, 22]; markershape = :hline, markersize = 8,
             markerstrokewidth = 2, color = limit_blue, label = "")
    scatter!(panel, [zero_dispersion_m / nm], [0.0]; color = :black, markersize = 3,
             label = "")
    panel
end

# ╔═╡ 6f6bcb07-43c2-5c6f-87b6-7d389d52f997
fig = plot(panel_a, panel_b; layout = grid(2, 1; heights = [0.45, 0.55]),
           size = (340, 420), margin = 2Plots.mm)

# ╔═╡ f2a191d4-7781-5960-b44b-873b2680430c
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "smf28.pdf"))
    println("wrote ", joinpath(figure_dir, "smf28.pdf"))
end

# ╔═╡ Cell order:
# ╟─cf80ab95-3a36-571f-aa3b-2d070b2f3a70
# ╠═e7e95b15-6c7e-5fe2-bc20-d1b42eee1275
# ╟─ba9f3281-9c96-54d1-84fb-d7e64ac495aa
# ╠═952571af-857c-570f-be3b-e2909251f56e
# ╠═c53f90a6-25db-5c0e-8cba-d6368dc16405
# ╟─047be1c6-5d05-57e5-b0bb-ee264bce3800
# ╠═27e907c5-0191-51c2-b141-f524c1478df4
# ╟─1036a53c-ada6-57b1-a579-5dafd03dacb4
# ╟─11f88bab-fd7b-5154-ab29-5b20dbd4c044
# ╟─ce2edc8d-52e2-5e98-84f1-a331a6575373
# ╠═6f6bcb07-43c2-5c6f-87b6-7d389d52f997
# ╠═f2a191d4-7781-5960-b44b-873b2680430c
# ╟─9a85193f-1f92-5197-b844-30613fa0ca44
