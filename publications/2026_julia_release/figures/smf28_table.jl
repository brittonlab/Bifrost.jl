### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ a4e54515-2480-5000-b830-38fe64c66c27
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
    using Bifrost, Printf
end

# ╔═╡ 866661ed-9300-591f-a132-fc9f7abe9685
md"""
# Table of SMF-28 optical properties

This notebook makes Table `tab:smf28` of the Bifrost.jl paper: the optical properties of
the `SMF28()` cross section at 23 °C, against the Corning SMF-28e+ datasheet (PI1463,
November 2024) and Deroh et al. (2018), Table 1. It prints each row, at the table's
precision, and writes the table body to `paper/sections/smf28-table.tex`. The caption
and label are in `paper/sections/demonstrations.tex`.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/smf28_table.jl
```
"""

# ╔═╡ 94d089ad-ef9c-5be8-a6ff-c6e9ea6576d6
begin
    cross_section = SMF28()
    T_datasheet_K = 296.15          # the datasheet's reference temperature, +23 °C
    nm = 1e-9
end

# ╔═╡ 2ef8cdf0-71a1-5cc8-943c-5c28c6e3cc1d
md"""
## The cross-section reports

`cross_section_report` collects the optical properties of a cross section at one
wavelength and temperature.
"""

# ╔═╡ 34910939-1420-5d9e-8493-19172da8a140
report_1310 = cross_section_report(cross_section; λ_m = 1310nm, T_K = T_datasheet_K)

# ╔═╡ bf018df5-f90b-5009-945d-8041519f5caa
report_1550 = cross_section_report(cross_section; λ_m = 1550nm, T_K = T_datasheet_K)

# ╔═╡ 6604e6e1-e442-53e6-81cd-98d84186ff97
begin
    # The Petermann-II mode-field diameter, from the effective mode area.
    mfd_1310_um = 2e6 * sqrt(report_1310.mode_area_eff_m2 / π)
    mfd_1550_um = 2e6 * sqrt(report_1550.mode_area_eff_m2 / π)
end

# ╔═╡ 07ed217c-4e6c-5366-aaac-3b49b4359643
md"""
## Dispersion

`dispersion_parameter` returns ``D`` in s/m², so ps/(nm km) is ``10^6`` times it. ``D``
rises through zero between 1301 and 1400 nm, and bisection finds the zero-dispersion
wavelength there, inside the material model's 1300–1700 nm range, where ``D`` needs a
little room on either side for its derivative. The slope there is a central difference.
"""

# ╔═╡ f9f87a90-06d5-5fb5-b65d-b965fa815cd1
begin
    D_1550_ps_per_nm_km = 1e6 * dispersion_parameter(cross_section, 1550nm, T_datasheet_K)
    D_1625_ps_per_nm_km = 1e6 * dispersion_parameter(cross_section, 1625nm, T_datasheet_K)
end

# ╔═╡ 8c802860-45b8-5589-9dff-795a42069aee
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

# ╔═╡ 1707d806-4e37-5a2b-b35b-481da126f5e1
slope_ps_per_nm2_km = let
    D_above = 1e6 * dispersion_parameter(cross_section, zero_dispersion_m + 1nm,
                                         T_datasheet_K)
    D_below = 1e6 * dispersion_parameter(cross_section, zero_dispersion_m - 1nm,
                                         T_datasheet_K)
    (D_above - D_below) / 2
end

# ╔═╡ b89c50da-d40a-5231-9663-0a8451b8f997
md"""
The far-field NA at 1% of peak power, as Corning measures it, is estimated from the
1310 nm MFD as ``1.52 × 2λ/(π\,\mathrm{MFD})``.
"""

# ╔═╡ 6749fbfa-1e2c-578f-b078-b5cc9127f45a
far_field_na = 1.52 * 2 * 1.31 / (π * mfd_1310_um)

# ╔═╡ 37ca61b7-d75f-559b-bdb1-be826c989b51
md"""
## The rows

Each quantity and reference appears twice: as printed, and as typeset in the paper.
Bifrost.jl's value follows, formatted to the table's precision. The datasheet's group
index is that of the drawn fiber, so it is compared with the group index including draw
stress. Deroh et al. compute the mode of the unstressed index profile, so their effective
index is compared with the one excluding it.
"""

# ╔═╡ 7bafabaf-08c6-5afc-9770-4bc224832cfd
struct TableRow
    quantity::String
    reference::String
    quantity_tex::String
    reference_tex::String
    bifrost::String
end

# ╔═╡ 83701cc9-d3f6-5af2-9f90-d9c269f486fa
cutoff_footnote = raw"\footnote{In \bifjl{}, the cutoff wavelength is calculated from " *
    raw"the optical properties of a straight fiber\docapi{cutoff_wavelength}. The spec " *
    raw"sheet reference does a measured test against cabled fiber, which includes bends " *
    raw"that strip away higher-order modes, lowering the \emph{de facto} cutoff.}"

# ╔═╡ 95ccc3ec-cf7b-53e3-b7e1-a087eadf0c33
aperture_footnote = raw"\footnote{The \bifjl{} column is the NA calculated from the " *
    raw"indices as $\sqrt{n_\mathrm{co}^2 - n_\mathrm{cl}^2}$\docapi{_numerical_aperture}. " *
    raw"The NA measured by Corning is the far-field angle at which the power has dropped " *
    raw"to 1\% of its peak; this can be estimated from \bifjl{}'s numbers as " *
    raw"$1.52 \times (2 \lambda/\pi \, \mathrm{MFD}) = " *
    @sprintf("%.2f", far_field_na) * raw"$, matching the measured value.}"

# ╔═╡ 37542fea-45ad-5e3b-a08b-51352243459c
datasheet_rows = [
    TableRow("MFD, 1310 nm (µm)", "9.2 ± 0.4",
             raw"MFD, 1310~nm ($\mu$m)", raw"$9.2\pm0.4$",
             @sprintf("%.2f", mfd_1310_um)),
    TableRow("MFD, 1550 nm (µm)", "10.4 ± 0.5",
             raw"MFD, 1550~nm ($\mu$m)", raw"$10.4\pm0.5$",
             @sprintf("%.2f", mfd_1550_um)),
    TableRow("λ0 (nm)", "1304–1324",
             raw"$\lambda_0$ (nm)", "1304--1324",
             @sprintf("%.0f", zero_dispersion_m / nm)),
    TableRow("S0 (ps/(nm² km))", "≤ 0.092",
             raw"$S_0$ (ps/(nm$^2$\,km))", raw"$\le 0.092$",
             @sprintf("%.3f", slope_ps_per_nm2_km)),
    TableRow("D_CD, 1550 nm (ps/(nm km))", "≤ 18",
             raw"$D_\mathrm{CD}$, 1550~nm (ps/(nm\,km))", raw"$\le 18$",
             @sprintf("%.1f", D_1550_ps_per_nm_km)),
    TableRow("D_CD, 1625 nm (ps/(nm km))", "≤ 22",
             raw"$D_\mathrm{CD}$, 1625~nm (ps/(nm\,km))", raw"$\le 22$",
             @sprintf("%.1f", D_1625_ps_per_nm_km)),
    TableRow("n_g,eff, 1310 nm", "1.4674",
             raw"$n_{g,\mathrm{eff}}$, 1310~nm", "1.4674",
             @sprintf("%.4f", report_1310.n_group_total)),
    TableRow("n_g,eff, 1550 nm", "1.4679",
             raw"$n_{g,\mathrm{eff}}$, 1550~nm", "1.4679",
             @sprintf("%.4f", report_1550.n_group_total)),
    TableRow("Cutoff wavelength (nm)", "≤ 1260",
             "Cutoff wavelength (nm)" * cutoff_footnote, raw"$\le 1260$",
             @sprintf("%.0f", report_1550.cutoff_wavelength_min_m / nm)),
    TableRow("Numerical aperture", "0.14",
             "Numerical aperture" * aperture_footnote, "0.14",
             @sprintf("%.3f", report_1550.numerical_aperture)),
]

# ╔═╡ e97d8e2c-1e60-57d4-b1b5-f3425f29e40e
deroh_rows = [
    TableRow("n_co", "1.449", raw"$n_\mathrm{co}$", "1.449",
             @sprintf("%.4f", n_core(cross_section, 1550nm, T_datasheet_K))),
    TableRow("n_eff", "1.446", raw"$n_\mathrm{eff}$", "1.446",
             @sprintf("%.4f", report_1550.n_phase_eff)),
    TableRow("Effective area (µm²)", "78.3", raw"Effective area ($\mu$m$^2$)", "78.3",
             @sprintf("%.1f", report_1550.mode_area_eff_m2 * 1e12)),
]

# ╔═╡ 8a847976-7fc9-5cea-a681-ba2f5f7f3d00
# Each group: its heading as printed, as typeset, and its rows.
groups = [("Corning SMF-28e+ datasheet", raw"\emph{Corning SMF-28e+ Datasheet}",
           datasheet_rows),
          ("Deroh et al., 1550 nm", raw"\emph{Ref.~\cite{bibkey:deroh2018a}, 1550~nm}",
           deroh_rows)]

# ╔═╡ 65c17125-919a-5986-9388-31637e4a9b42
md"""
## The printed table
"""

# ╔═╡ 08b92799-939a-50fe-8dac-039e3b4677f7
begin
    for (heading, _, rows) in groups
        println(heading)
        for row in rows
            @printf("  %-28s %-12s %s\n", row.quantity, row.reference, row.bifrost)
        end
    end
    @printf("Far-field NA estimate, 1310 nm: %.2f\n", far_field_na)
end

# ╔═╡ 23f52abb-c49c-58b0-9568-506f4ec60c42
md"""
## The typeset table
"""

# ╔═╡ 9aa45545-7e3a-503a-93c9-81cdf71c4fec
table_tex = let
    io = IOBuffer()
    # A row ends in " \\". A raw string cannot hold it: raw" \\" collapses to " \".
    row_end = " \\\\"
    println(io, raw"\begin{ruledtabular}")
    println(io, raw"\begin{tabular}{lcc}")
    println(io, raw"Quantity & Reference & \bifjl{}", row_end)
    for (_, heading_tex, rows) in groups
        println(io, raw"\hline")
        println(io, raw"\multicolumn{3}{l}{", heading_tex, "}", row_end)
        println(io, raw"\hline")
        for row in rows
            println(io, row.quantity_tex, " & ", row.reference_tex, " & ", row.bifrost,
                    row_end)
        end
    end
    println(io, raw"\end{tabular}")
    println(io, raw"\end{ruledtabular}")
    String(take!(io))
end

# ╔═╡ aa72904b-6171-5a89-8c34-60b9c81db951
md"""
The manuscript inputs the generated table inside its table environment.
"""

# ╔═╡ 03420293-78c4-513b-a2be-d2c248251db4
let
    tex_path = normpath(@__DIR__, "..", "paper", "sections", "smf28-table.tex")
    write(tex_path, table_tex)
    println("wrote $tex_path")
end

# ╔═╡ Cell order:
# ╟─866661ed-9300-591f-a132-fc9f7abe9685
# ╠═94d089ad-ef9c-5be8-a6ff-c6e9ea6576d6
# ╟─2ef8cdf0-71a1-5cc8-943c-5c28c6e3cc1d
# ╠═34910939-1420-5d9e-8493-19172da8a140
# ╠═bf018df5-f90b-5009-945d-8041519f5caa
# ╠═6604e6e1-e442-53e6-81cd-98d84186ff97
# ╟─07ed217c-4e6c-5366-aaac-3b49b4359643
# ╠═f9f87a90-06d5-5fb5-b65d-b965fa815cd1
# ╠═8c802860-45b8-5589-9dff-795a42069aee
# ╠═1707d806-4e37-5a2b-b35b-481da126f5e1
# ╟─b89c50da-d40a-5231-9663-0a8451b8f997
# ╠═6749fbfa-1e2c-578f-b078-b5cc9127f45a
# ╟─37ca61b7-d75f-559b-bdb1-be826c989b51
# ╠═7bafabaf-08c6-5afc-9770-4bc224832cfd
# ╠═83701cc9-d3f6-5af2-9f90-d9c269f486fa
# ╠═95ccc3ec-cf7b-53e3-b7e1-a087eadf0c33
# ╠═37542fea-45ad-5e3b-a08b-51352243459c
# ╠═e97d8e2c-1e60-57d4-b1b5-f3425f29e40e
# ╠═8a847976-7fc9-5cea-a681-ba2f5f7f3d00
# ╟─65c17125-919a-5986-9388-31637e4a9b42
# ╠═08b92799-939a-50fe-8dac-039e3b4677f7
# ╟─23f52abb-c49c-58b0-9568-506f4ec60c42
# ╠═9aa45545-7e3a-503a-93c9-81cdf71c4fec
# ╟─aa72904b-6171-5a89-8c34-60b9c81db951
# ╠═03420293-78c4-513b-a2be-d2c248251db4
# ╟─a4e54515-2480-5000-b830-38fe64c66c27
