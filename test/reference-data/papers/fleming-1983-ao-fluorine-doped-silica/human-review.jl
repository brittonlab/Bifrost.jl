### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ a2b22f94-ea37-4748-9356-711ab41d5d69
md"""
# Fleming & Wood (1983): refractive index of fluorine-doped silica

bibkey:fleming1983a.

Paired test: `test/test_fleming-1983-ao-fluorine-doped-silica.jl`. Code: `closed_form.jl`
in this directory.

This notebook is the claim's single source of truth, for the paired test and for a human
reviewer. It asserts nothing and is not CI-gating (T-VISUAL). Run it in Pluto, in the
`test/human` environment (`test/human/README.md`).

What to check:
1. The Sellmeier form and the transcribed Tables I and II against pp. 3102–3103 of
   bibkey:fleming1983a.
2. The figures: Bifrost's step on Table I's measured points at 1 and 2 wt%, and the
   residuals inside the tolerance band.
"""

# ╔═╡ 2dee1671-2f5f-4cda-a7c6-04bd1144118e
begin
    import Pkg
    # The repository's notebook environment, where Bifrost is this checkout; activating
    # it turns off Pluto's per-notebook package manager.
    repo_root = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
    Pkg.activate(joinpath(repo_root, "test", "human"))
    Pkg.instantiate()
    using Bifrost, Markdown
    import Plots
    Plots.gr()
    nothing
end

# ╔═╡ 5fe6edc7-1f63-4798-a504-f06b4859ad84
md"""
## What the paper gives

Prism-deviation indices of two bulk silica glasses doped with 1 and 2 wt% fluorine
(Heraeus, plasma CVD, not heat-treated), with the authors' quenched-silica reference
alongside (§II, Table I). Each index has a standard deviation of ``3.5 \times 10^{-5}``.
The prisms sat "several degrees Celsius, about 25 °C" during measurement; every index is
corrected to 20 °C with pure fused silica's temperature coefficients (NBS, Malitson).

Each glass is fitted (§II, Table II) to

```math
n^2 - 1 = \sum_{i=1}^{3} \frac{A_i \lambda^2}{\lambda^2 - l_i^2},
```

with ``\lambda`` and ``l_i`` in µm. The silica row of Table II is from their Ref. 9. The
fit residuals have standard deviations ``3.6 \times 10^{-5}`` (1 wt%) and
``2.6 \times 10^{-5}`` (2 wt%), and an F test gives "no reason to doubt that the formula
accurately represents the data".

Tables I and II are transcribed in `closed_form.jl`. Table I drops the three wavelengths
whose silica entry is blank (1.0074, 1.19382 and 1.3589 µm).
"""

# ╔═╡ d99f8eae-a335-4a61-a5fe-f6beeeded787
md"""
## How Bifrost uses it

`SilicaFluorinatedGlass` is `SiO2()` plus the step ``\Delta n(w, \lambda)``: the
quadratic Lagrange interpolant in weight fraction ``w`` through the Table II indices at 0,
1 and 2 wt%, each less the Table II silica index. The step is held at its 20 °C value over
20–30 °C; the paper's correction with pure-silica coefficients is the warrant. It is
defined over 400–1693.2 nm, where the 2 wt% data end and `SiO2()` begins.
"""

# ╔═╡ 487e6ebe-c595-427a-8a93-f8320e09e7af
md"""
## Claims and their tests

1. **Table II is the source of the fits in `src/`** (T-GUARDRAIL). The constants
   `_FLEMING_WOOD_SELLMEIER_*` equal the transcribed Table II exactly.
2. **Bifrost's step reproduces the measured step at 1 and 2 wt%** (T-VALIDATION). For
   every Table I row inside 400–1693.2 nm, Bifrost's ``n_\mathrm{F} - n_\mathrm{SiO_2}``
   matches Table I's ``n_\mathrm{doped} - n_\mathrm{SiO_2}``. The step does not depend on
   temperature or on the `SiO2()` base, so absolute indices, which differ between the
   `SiO2()` base and the paper's quenched silica, do not enter.

   Scope: this checks the transcription, the composition conversion and the fits at the
   two measured compositions, where the interpolant is exact by construction. It says
   nothing about compositions in between, which no independent data here constrain.
"""

# ╔═╡ f5530e24-bb47-4560-8e82-dc8eb802b7d6
md"""
## Tolerance

A measured step is the difference of two Table I entries. With
``\sigma = 3.5 \times 10^{-5}`` for each, taking the silica column to carry the same
``\sigma`` (the paper does not state it), the step carries
``\sqrt{2}\,\sigma \approx 4.9 \times 10^{-5}``. The fitted curves follow the data to
within that ``\sigma``, so the check is

```math
\left|\Delta n_\mathrm{Bifrost} - \Delta n_\mathrm{measured}\right|
\le 3\sqrt{2}\,\sigma \approx 1.5 \times 10^{-4},
```

3 % of the 1 wt% step (``\approx 5 \times 10^{-3}``) and 1.5 % of the 2 wt% step.
"""

# ╔═╡ abb10ff0-5958-41a3-b6d4-6ecf621b79aa
md"""
## Regime

Bulk glass at 20 °C, 0–2 wt% fluorine, 400–1693.2 nm. Not covered: drawn fiber (the paper
notes quenching and layer structure shift the index), other preparation routes, and
compositions above 2 wt%.
"""

# ╔═╡ 1ea14391-1b87-4313-9b1c-0da9a9c9e19f
md"""
## The transcription, verbatim

Shown in full, so a reviewer can check it without leaving this notebook. The next cell
loads the same file into the module `CF`; every name prefixed `CF.` comes from it.
"""

# ╔═╡ 0a948aa8-0e07-4e83-a245-5f1c2585758e
Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "closed_form.jl"), String)))

# ╔═╡ da01cd5c-951c-48ad-9341-73630783e6a5
CF = let
    m = Module(:ClosedForm)
    Base.include(m, joinpath(@__DIR__, "closed_form.jl"))
    m
end

# ╔═╡ 86131bfd-2d27-4c7a-9bad-bb8dc195b59e
md"""
## Bifrost's index step against Table I

Lines: Bifrost's step, `n(SilicaFluorinatedGlass) − n(SiO2())` at 20 °C, at 1 and 2 wt%.
Points: Table I's measured ``n_\mathrm{doped} - n_\mathrm{SiO_2}``. Dotted: 0.5 and
1.5 wt%, interpolated and constrained by no data.
"""

# ╔═╡ bba06c77-b81a-40c3-b410-f3dd6402bdc8
let
    tables = (CF.FLEMING_WOOD_1983_TABLE_I.w1, CF.FLEMING_WOOD_1983_TABLE_I.w2)
    λs = range(CF.FLEMING_WOOD_1983_WINDOW.lo, CF.FLEMING_WOOD_1983_WINDOW.hi;
        length = 300)
    p = Plots.plot(xlabel = "wavelength [nm]", ylabel = "index step Δn",
        title = "Fleming & Wood 1983: Bifrost vs Table I", size = (750, 450),
        legend = :right, margin = 5 * Plots.mm)
    for (colour, table) in enumerate(tables)
        w = table.weight_fraction
        Plots.plot!(p, λs .* 1e9, CF.fleming_wood_1983_bifrost_step.(w, λs);
            color = colour, label = "Bifrost, $(100w) wt%")
        rows = CF.fleming_wood_1983_measured_step(table)
        Plots.scatter!(p, first.(rows) .* 1e9, last.(rows);
            color = colour, label = "Table I, $(100w) wt%")
    end
    for w in (0.005, 0.015)
        Plots.plot!(p, λs .* 1e9, CF.fleming_wood_1983_bifrost_step.(w, λs);
            color = :gray, linestyle = :dot, label = "Bifrost, $(100w) wt%")
    end
    p
end

# ╔═╡ 83f7806f-2d8d-4996-86de-c82cbeed6a21
md"""
## Residuals

Bifrost minus measured, against the ``\pm 3\sqrt{2}\,\sigma`` tolerance band, and
tabulated in units of ``\sigma_\Delta = \sqrt{2}\,\sigma``.
"""

# ╔═╡ 2eac6f38-b300-43c8-ad1c-b35559e76a3d
step_residuals = [(w = table.weight_fraction, λ = λ, measured = Δn,
        bifrost = CF.fleming_wood_1983_bifrost_step(table.weight_fraction, λ))
    for table in (CF.FLEMING_WOOD_1983_TABLE_I.w1, CF.FLEMING_WOOD_1983_TABLE_I.w2)
    for (λ, Δn) in CF.fleming_wood_1983_measured_step(table)]

# ╔═╡ c335a7ae-17af-46e6-ae07-e9850e126620
let
    q = Plots.plot(xlabel = "wavelength [nm]", ylabel = "Bifrost − measured step",
        title = "Residuals and tolerance", size = (750, 400), margin = 5 * Plots.mm)
    Plots.hline!(q, [-1, 1] .* CF.FLEMING_WOOD_1983_STEP_TOLERANCE;
        color = :black, linestyle = :dash, label = "±3√2σ")
    for w in (0.01, 0.02)
        r = filter(x -> x.w == w, step_residuals)
        Plots.scatter!(q, [x.λ for x in r] .* 1e9, [x.bifrost - x.measured for x in r];
            label = "$(100w) wt%")
    end
    q
end

# ╔═╡ c7582756-c262-481b-b58f-976bb31e608c
let
    σ_Δ = sqrt(2) * CF.FLEMING_WOOD_1983_TABLE_I.index_sigma
    md_table(["wt%", "λ [nm]", "measured Δn", "Bifrost Δn", "residual / σ_Δ"],
        [(100r.w, 1e9r.λ, r.measured, r.bifrost, (r.bifrost - r.measured) / σ_Δ)
            for r in step_residuals])
end

# ╔═╡ cc0ab567-6d7b-4184-9746-beda2985c5e5
md"""
## Appendix: notebook helpers
"""

# ╔═╡ 690fd836-0a45-4637-be42-8a9f842e97b7
# `rows` under `header` as a rendered table, floats to 4 significant digits.
function md_table(header, rows)
    cell(x) = x isa AbstractFloat ? round(x; sigdigits = 4) : x
    body = [Any[cell(x) for x in row] for row in rows]
    return Markdown.MD(Markdown.Table([Any[header...], body...], fill(:r, length(header))))
end

# ╔═╡ fcceccda-d35a-464e-b758-05a4d67b00d6
# Widen the page so the repository's 92-column source shows unwrapped.
html"<style>main { max-width: 1000px; }</style>"

# ╔═╡ Cell order:
# ╟─a2b22f94-ea37-4748-9356-711ab41d5d69
# ╠═2dee1671-2f5f-4cda-a7c6-04bd1144118e
# ╟─5fe6edc7-1f63-4798-a504-f06b4859ad84
# ╟─d99f8eae-a335-4a61-a5fe-f6beeeded787
# ╟─487e6ebe-c595-427a-8a93-f8320e09e7af
# ╟─f5530e24-bb47-4560-8e82-dc8eb802b7d6
# ╟─abb10ff0-5958-41a3-b6d4-6ecf621b79aa
# ╟─1ea14391-1b87-4313-9b1c-0da9a9c9e19f
# ╟─0a948aa8-0e07-4e83-a245-5f1c2585758e
# ╠═da01cd5c-951c-48ad-9341-73630783e6a5
# ╟─86131bfd-2d27-4c7a-9bad-bb8dc195b59e
# ╠═bba06c77-b81a-40c3-b410-f3dd6402bdc8
# ╟─83f7806f-2d8d-4996-86de-c82cbeed6a21
# ╠═2eac6f38-b300-43c8-ad1c-b35559e76a3d
# ╠═c335a7ae-17af-46e6-ae07-e9850e126620
# ╠═c7582756-c262-481b-b58f-976bb31e608c
# ╟─cc0ab567-6d7b-4184-9746-beda2985c5e5
# ╠═690fd836-0a45-4637-be42-8a9f842e97b7
# ╠═fcceccda-d35a-464e-b758-05a4d67b00d6
