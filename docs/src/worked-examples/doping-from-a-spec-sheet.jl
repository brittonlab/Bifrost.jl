### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 096e1d89-4628-4c82-9145-f5d7801bb2a2
md"""
# [Which doping reproduces a fiber's spec sheet?](@id worked-doping)

A quantum network sends single photons between nodes, and the fiber between them sets when
each photon arrives. The time of flight over a length ``L`` is ``t = n_g L / c``, with
``n_g`` the group index of the guided mode. A vendor's spec sheet prints this index to four
decimal places. The sheet does not print what sets it, namely how much germania raises
the index of the core and of the cladding.

This page answers one question: what core and cladding doping reproduces the two group
indices on a spec sheet? In answering it, the page will

1. find the wavelength and temperature window in which a glass model holds;
2. compute a fiber's group index from its composition;
3. invert that calculation for the composition; and
4. test the inversion against a property it did not use, the wavelength of zero
   chromatic dispersion.

Along the way, the example shows how well two four-digit numbers can pin down a
composition, and where the model stops.
"""

# ╔═╡ 8461b9c4-9238-4def-a1a8-d79065061f97
md"""
## The spec sheet

The maker's product information sheet for SMF-28e+ [bibkey:corning2024a](@cite) lists, as
typical values, the effective group index of the fundamental mode,

```math
n_g = n
+ \omega\,\frac{\mathrm{d}n}{\mathrm{d}\omega},
```

at two wavelengths:

| wavelength | effective group index |
| :--- | :--- |
| 1310 nm | 1.4674 |
| 1550 nm | 1.4679 |

Here ``n`` is the phase index of the mode of the drawn fiber, the frozen stress included,
defined by the mode's propagation constant as ``\beta = n\,\omega/c``. The sheet states no
temperature for these values. This example takes 23 °C, and the slider below changes it.
The sheet also gives the fiber's geometry: a cladding of 125.0 ± 0.7 µm diameter and,
as a typical value, a core of 8.2 µm diameter.
"""

# ╔═╡ 55954b3e-d3ec-4328-840a-0b99665fbe26
@bind temperature_C PlutoUI.Slider(20:1:30; default = 23, show_value = true)

# ╔═╡ 976ce396-d3be-44b2-9551-d3cff98d097b
begin
    temperature_K = 273.15 + temperature_C
    wavelengths_m = [1310e-9, 1550e-9]
    n_group_datasheet = [1.4674, 1.4679]
    core_diameter_m = 8.2e-6
    cladding_diameter_m = 125e-6
    nothing
end

# ╔═╡ 0c0136aa-1bc3-4f03-ae97-ab8a1cd1c3f7
md"""
## From composition to group index

Silica glass with germania dissolved in it has a higher refractive index than pure silica,
and the index rises with the germania molar fraction. A step-index fiber has a core of
one such glass inside a cladding of another, so two numbers describe its composition: the
germania fraction of the core and that of the cladding. Bifrost describes the glass as
`SilicaGermaniaGlass(x_ge)` with ``x_{ge}`` the molar fraction, and the fiber as a
[`StepIndexCrossSection`](@ref).

A model of a glass holds only where its refractive-index data does. To find that window,
ask the material with [`runtime_range`](@ref). Bifrost raises an error outside it, so the
window is also the set of compositions, wavelengths, and temperatures this page may use.
"""

# ╔═╡ f5f808ab-9200-4590-a821-4a04495c52e5
begin
    window_germania = runtime_range(SilicaGermaniaGlass(0.03))
    "germania-doped silica: $(window_germania.λ.lo) to $(window_germania.λ.hi) m, " *
    "$(window_germania.T_K.lo) to $(window_germania.T_K.hi) K"
end

# ╔═╡ b869b73e-2d72-44f5-8cd3-0694d97d9d7e
md"""
Both datasheet wavelengths and room temperature lie inside this window. The window for the
germania fraction itself, 0 to 0.05, is enforced when the glass is constructed.

Build a trial fiber, with 3.3 mol% germania in the core and a cladding of pure silica, and
compute its group index at both wavelengths. The function
[`n_group_total`](@ref) returns the group index of a drawn fiber. Cooling after the draw
freezes in an axisymmetric stress, because the core and cladding glasses contract by
different amounts, and the stress shifts the index.
[`n_group_eff`](@ref) is the group index of the waveguide alone, so the difference of the
two is the shift from the frozen stress. The sheet's values are measured on drawn fiber,
which carries that stress, so the fit compares them with `n_group_total`.
"""

# ╔═╡ 97f57bd9-efe1-4f87-8201-b6eca871e9b3
begin
    cross_section_trial = StepIndexCrossSection(
        SilicaGermaniaGlass(0.033),
        SilicaGermaniaGlass(0.0),
        core_diameter_m,
        cladding_diameter_m,
    )
    n_group_trial = [
        n_group_total(cross_section_trial, λ, temperature_K) for λ in wavelengths_m
    ]
    n_group_waveguide = [
        n_group_eff(cross_section_trial, λ, temperature_K) for λ in wavelengths_m
    ]
    "n_g = $(round.(n_group_trial; digits = 5)); draw-stress shift = " *
    "$(round.(n_group_trial .- n_group_waveguide; sigdigits = 2))"
end

# ╔═╡ 8fa34ff7-1af3-4ab1-aec3-a28ab7e858d4
md"""
## Two curves in the composition plane

The trial fiber misses both datasheet values by about ``3\times10^{-4}``. There are two
unknowns, the core and the cladding germania fractions, and two measurements, so the
problem can be solved. To see the solution before computing it, evaluate the group index
on a grid of compositions. At each
wavelength, the points where the group index equals the datasheet value form a curve in
the plane of the two fractions. A composition on both curves reproduces both numbers, so
the solution is where the curves cross.
"""

# ╔═╡ a320577d-35ce-4247-9445-a44d64ea4400
begin
    fractions_core = range(0.034, 0.039; length = 21)
    fractions_cladding = range(0.0, 0.016; length = 25)
    n_group_grid = [
        n_group_total(
            StepIndexCrossSection(
                SilicaGermaniaGlass(core),
                SilicaGermaniaGlass(cladding),
                core_diameter_m,
                cladding_diameter_m,
            ),
            λ,
            temperature_K,
        ) for cladding in fractions_cladding, core in fractions_core, λ in wavelengths_m
    ]
    nothing
end

# ╔═╡ 104d9439-21e1-4cd1-ad4c-f113b57a1773
let
    x = collect(fractions_core)
    y = collect(fractions_cladding)
    figure = contour(
        x, y, n_group_grid[:, :, 1];
        levels = [n_group_datasheet[1]], color = :royalblue, linewidth = 2,
        colorbar = false, xlabel = "core germania fraction",
        ylabel = "cladding germania fraction", legend = :topleft,
    )
    contour!(
        figure, x, y, n_group_grid[:, :, 2];
        levels = [n_group_datasheet[2]], color = :crimson, linewidth = 2, colorbar = false,
    )
    plot!(figure, [NaN], [NaN]; color = :royalblue, linewidth = 2,
        label = "n_g(1310 nm) = 1.4674")
    plot!(figure, [NaN], [NaN]; color = :crimson, linewidth = 2,
        label = "n_g(1550 nm) = 1.4679")
    figure
end

# ╔═╡ 1c19f0a8-56bf-4846-9244-cf9b89429bf0
md"""
The curves cross at a shallow angle, which the section on uncertainty below returns to.
To locate the crossing, write the two residuals, the model group index minus the datasheet
value at each wavelength, as a vector ``\mathbf{r}(\mathbf{x})`` of the composition
``\mathbf{x} = (x_{\mathrm{core}}, x_{\mathrm{cladding}})``. Near a trial composition
``\mathbf{x}_k``,

```math
\mathbf{r}(\mathbf{x}_k + \boldsymbol{\delta})
\approx \mathbf{r}(\mathbf{x}_k) + J\,\boldsymbol{\delta},
\qquad
J_{ij} = \frac{\partial r_i}{\partial x_j},
```

and the step that sets the right side to zero is
``\boldsymbol{\delta} = -J^{-1}\mathbf{r}``.
This is Newton's method for a system of equations. A forward difference of
``10^{-6}`` in each fraction gives the columns of ``J``, so each iteration evaluates the
group index at three compositions and two wavelengths. Four iterations are enough. The
iteration is not held inside the range of the glass: for printed values that call for a
fraction outside 0 to 0.05, it stops with an error when it builds the glass.
"""

# ╔═╡ bcf309ba-9198-4b10-ab47-be8e419403cb
begin
    composition_core, composition_cladding, jacobian = let
        composition = [0.033, 0.0]
        step = 1e-6
        jacobian = zeros(2, 2)
        for iteration in 1:4
            trials = [composition, composition .+ [step, 0.0], composition .+ [0.0, step]]
            n_group = [
                n_group_total(
                    StepIndexCrossSection(
                        SilicaGermaniaGlass(trial[1]),
                        SilicaGermaniaGlass(trial[2]),
                        core_diameter_m,
                        cladding_diameter_m,
                    ),
                    λ,
                    temperature_K,
                ) for λ in wavelengths_m, trial in trials
            ]
            residual = n_group[:, 1] .- n_group_datasheet
            jacobian = (n_group[:, 2:3] .- n_group[:, 1]) ./ step
            composition = composition .- jacobian \ residual
        end
        composition[1], composition[2], jacobian
    end
    nothing
end

# ╔═╡ 191e15e0-9c81-4660-84bc-1ace057b0929
begin
    cross_section_recovered = StepIndexCrossSection(
        SilicaGermaniaGlass(composition_core),
        SilicaGermaniaGlass(composition_cladding),
        core_diameter_m,
        cladding_diameter_m,
    )
    n_group_recovered = [
        n_group_total(cross_section_recovered, λ, temperature_K) for λ in wavelengths_m
    ]
    "core $(round(100 * composition_core; digits = 2)) mol% GeO2, " *
    "cladding $(round(100 * composition_cladding; digits = 2)) mol% GeO2; " *
    "largest miss of a datasheet group index " *
    "$(round(maximum(abs.(n_group_recovered .- n_group_datasheet)); sigdigits = 1))"
end

# ╔═╡ 155f8e6b-dabb-4f6c-a91d-876336a8fe32
md"""
## How well two numbers fix the composition

The sheet rounds each group index to four decimals, so each printed value may differ from
the measured one by up to ``5\times10^{-5}``. The recovered composition depends on
the printed values through ``J^{-1}``, and the shallow crossing above makes ``J^{-1}``
large. A shift ``\boldsymbol{\epsilon}`` of the two group indices moves the composition by
``J^{-1}\boldsymbol{\epsilon}``, and the sum over the two rounding errors, each at its
largest, bounds the change in each fraction.
"""

# ╔═╡ 6bbde67e-8d62-4ecd-a0ed-28d25f06c2a5
begin
    rounding = 5e-5
    composition_bound = abs.(inv(jacobian)) * [rounding, rounding]
    "rounding of the sheet moves the core by up to " *
    "$(round(100 * composition_bound[1]; digits = 2)) mol% and the cladding by up to " *
    "$(round(100 * composition_bound[2]; digits = 2)) mol%"
end

# ╔═╡ 3d3d11d1-ffb8-47c1-93ea-38164ef76713
md"""
The cladding fraction is therefore undetermined at the level of its recovered value, and
a cladding of pure silica is within the rounding of the sheet. The two group indices fix
the core germania to about 0.3 mol% and the cladding only to about 1.4 mol%. These bounds
cover the rounding of the sheet alone; the core diameter and the temperature are held at
their assumed values, and an error in either moves the recovered composition too.

Bifrost ships a preset for this fiber, [`SMF28`](@ref), whose composition the steps above
did not use. Its documentation says that it holds a core of about 3.6 mol% germania and a
cladding of pure silica, calibrated to the datasheet mode-field diameters and cable
cutoff. The cutoff of its guided mode in Bifrost's model, 1306 nm, lies above that cable
cutoff.
"""

# ╔═╡ 36b5e618-6c47-425e-88ec-04586e51fe76
begin
    preset = SMF28()
    "preset: core $(round(100 * preset.core_material.x_ge; digits = 2)) mol% GeO2, " *
    "cladding $(round(100 * preset.cladding_material.x_ge; digits = 2)) mol% GeO2"
end

# ╔═╡ d5d2724a-a354-4f8e-941f-695fe315f229
md"""
The recovered core fraction lies within the rounding bound of the preset's 3.6 mol%, and
the recovered cladding fraction is consistent with pure silica.
"""

# ╔═╡ 72ac081e-6fad-420a-8a05-f7804d4a9f0c
md"""
## A property the fit never used

Chromatic dispersion broadens a photon's wavepacket in time, and it vanishes at one
wavelength ``\lambda_0``, in the 1300 nm region for this fiber. The dispersion parameter is

```math
D = -\frac{\lambda}{c}\,\frac{\mathrm{d}^2 n}{\mathrm{d}\lambda^2},
```

where ``n`` is the total phase index of the guided mode. The group indices constrain only
the first derivative of the index, so ``D`` is a prediction of the recovered composition.
The function [`dispersion_parameter`](@ref) differentiates the index numerically, in
SI units; dividing by ``10^{-6}`` converts seconds per square meter to ps/(nm km). Compute
``D`` for the recovered fiber and for the preset, starting above 1.3 µm so that the finite
difference stays inside the glass model's window, and interpolate linearly for the
wavelength where ``D`` changes sign.
"""

# ╔═╡ 0943e289-c37f-40e6-8eaf-fcaa153c027c
begin
    wavelengths_scan_m = 1310e-9:5e-9:1650e-9
    D_recovered = [
        dispersion_parameter(cross_section_recovered, λ, temperature_K) / 1e-6 for
        λ in wavelengths_scan_m
    ]
    D_preset = [
        dispersion_parameter(preset, λ, temperature_K) / 1e-6 for λ in wavelengths_scan_m
    ]
    index_recovered = findfirst(>(0), D_recovered)
    index_preset = findfirst(>(0), D_preset)
    zero_recovered_m =
        wavelengths_scan_m[index_recovered - 1] +
        step(wavelengths_scan_m) * (-D_recovered[index_recovered - 1]) /
        (D_recovered[index_recovered] - D_recovered[index_recovered - 1])
    zero_preset_m =
        wavelengths_scan_m[index_preset - 1] +
        step(wavelengths_scan_m) * (-D_preset[index_preset - 1]) /
        (D_preset[index_preset] - D_preset[index_preset - 1])
    D_1550_recovered =
        dispersion_parameter(cross_section_recovered, 1550e-9, temperature_K) / 1e-6
    D_1550_preset = dispersion_parameter(preset, 1550e-9, temperature_K) / 1e-6
    "zero of D: recovered $(round(1e9 * zero_recovered_m; digits = 1)) nm, " *
    "preset $(round(1e9 * zero_preset_m; digits = 1)) nm; " *
    "D at 1550 nm: recovered $(round(D_1550_recovered; digits = 1)), " *
    "preset $(round(D_1550_preset; digits = 1)) ps/(nm km)"
end

# ╔═╡ 7d6ac0bc-812c-42fd-854c-2c9c8a3fe7f7
plot(
    1e9 .* wavelengths_scan_m, [D_recovered D_preset];
    label = ["recovered composition" "SMF28 preset"], linewidth = 2,
    xlabel = "wavelength (nm)", ylabel = "D (ps/(nm km))", legend = :topleft,
)

# ╔═╡ ee8c0651-d0bd-4497-aef5-1438d4341b61
md"""
Both fibers have a zero of dispersion in the 1300 nm region and a positive dispersion near
1550 nm. The sheet gives the zero-dispersion wavelength as between 1304 nm and 1324 nm, and
the dispersion at 1550 nm as at most 18 ps/(nm km) [bibkey:corning2024a](@cite). Both fibers
satisfy the second bound. The preset's zero lies inside the window and the recovered fiber's
zero lies about 13 nanometers above it at the starting temperature. From group indices
alone, the model therefore predicts the zero to within about 13 nanometers of the window,
but it does not land inside the window.
"""

# ╔═╡ 26ac003e-18a2-4b23-8b68-f83a427da1c2
md"""
## Where the model stops

Only germania raises the index in this model, and `SilicaFluorinatedGlass` lowers it.
Fluorine in the cladding would be a natural way to lower the cladding index below the
core's, so try it. The group index of a drawn fiber needs the thermal expansion of the
cladding, which the fluorinated glass does not model. Bifrost raises an
[`UnsupportedPropertyError`](@ref Bifrost.Utils.UnsupportedPropertyError) instead of
substituting a value. The same cell reads the temperature window of the fluorinated glass
with `runtime_range`, which is much narrower than that of the germania glass.
"""

# ╔═╡ 5dd58ddb-9c32-4aca-a9ac-93516d959eec
let
    window_fluorinated = runtime_range(SilicaFluorinatedGlass(0.002))
    cross_section_fluorine = StepIndexCrossSection(
        SilicaGermaniaGlass(0.033),
        SilicaFluorinatedGlass(0.002),
        core_diameter_m,
        cladding_diameter_m,
    )
    message = try
        n_group_total(cross_section_fluorine, 1550e-9, temperature_K)
        "no error"
    catch error
        sprint(showerror, error)
    end
    "$(message); window $(window_fluorinated.T_K.lo) to $(window_fluorinated.T_K.hi) K"
end

# ╔═╡ 5500559e-d3e5-4b58-840d-b6b0f3182de2
md"""
A cladding lowered below the core's index by fluorine is therefore outside what this
example can search. The recovered cladding of about 1.3 mol% germania stands in for
whatever sets a real cladding's index relative to pure silica. The model also has a
step-index profile, with no grading, and doping by germania or fluorine alone, so the true
profile of a fiber need not equal the recovered one. What the example shows is the method.
A forward model that includes the draw stress turns two printed numbers into a composition
with a stated uncertainty, and the same model then predicts the zero-dispersion
wavelength to within about 13 nanometers of the sheet's window, an independent check on that
composition.
"""

# ╔═╡ 0df7d72c-d40f-4ed8-a2b0-1f06cc4bbcab
md"""
## What we have made

We have found the window in which the glass model holds, computed the group index of a
fiber from its composition, inverted that calculation for the composition, and tested the
result against the wavelength of zero chromatic dispersion.
[How to choose materials and a cross section](@ref how-to-choose-materials-and-a-cross-section)
covers the glasses, the cross section, and the range of validity used here.
"""

# ╔═╡ f2ad2b80-24b1-4bca-bc52-2c21a8e05e40
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "..", "publications", "tools", "headless.jl"))
    import Pkg
    # The documentation environment of this copy of Bifrost's repository. Activating it
    # turns off Pluto's own package manager.
    Pkg.activate(joinpath(@__DIR__, "..", ".."))
    Pkg.instantiate()
    using Bifrost
    using Plots
    using PlutoUI
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─096e1d89-4628-4c82-9145-f5d7801bb2a2
# ╟─8461b9c4-9238-4def-a1a8-d79065061f97
# ╠═55954b3e-d3ec-4328-840a-0b99665fbe26
# ╠═976ce396-d3be-44b2-9551-d3cff98d097b
# ╟─0c0136aa-1bc3-4f03-ae97-ab8a1cd1c3f7
# ╠═f5f808ab-9200-4590-a821-4a04495c52e5
# ╟─b869b73e-2d72-44f5-8cd3-0694d97d9d7e
# ╠═97f57bd9-efe1-4f87-8201-b6eca871e9b3
# ╟─8fa34ff7-1af3-4ab1-aec3-a28ab7e858d4
# ╠═a320577d-35ce-4247-9445-a44d64ea4400
# ╠═104d9439-21e1-4cd1-ad4c-f113b57a1773
# ╟─1c19f0a8-56bf-4846-9244-cf9b89429bf0
# ╠═bcf309ba-9198-4b10-ab47-be8e419403cb
# ╠═191e15e0-9c81-4660-84bc-1ace057b0929
# ╟─155f8e6b-dabb-4f6c-a91d-876336a8fe32
# ╠═6bbde67e-8d62-4ecd-a0ed-28d25f06c2a5
# ╟─3d3d11d1-ffb8-47c1-93ea-38164ef76713
# ╠═36b5e618-6c47-425e-88ec-04586e51fe76
# ╟─d5d2724a-a354-4f8e-941f-695fe315f229
# ╟─72ac081e-6fad-420a-8a05-f7804d4a9f0c
# ╠═0943e289-c37f-40e6-8eaf-fcaa153c027c
# ╠═7d6ac0bc-812c-42fd-854c-2c9c8a3fe7f7
# ╟─ee8c0651-d0bd-4497-aef5-1438d4341b61
# ╟─26ac003e-18a2-4b23-8b68-f83a427da1c2
# ╠═5dd58ddb-9c32-4aca-a9ac-93516d959eec
# ╟─5500559e-d3e5-4b58-840d-b6b0f3182de2
# ╟─0df7d72c-d40f-4ed8-a2b0-1f06cc4bbcab
# ╟─f2ad2b80-24b1-4bca-bc52-2c21a8e05e40
