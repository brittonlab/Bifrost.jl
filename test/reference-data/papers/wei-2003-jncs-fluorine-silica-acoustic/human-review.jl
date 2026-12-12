### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 95ee7aa8-aaea-4d77-ab19-ded7e87e468f
md"""
# Wei (2003): acoustic properties of fluorine-doped silica

bibkey:wei2003a.

Paired test: `test/test_wei-2003-jncs-fluorine-silica-acoustic.jl`. Code: `closed_form.jl`
in this directory, which places the specimens with bibkey:fleming1983a,
`../fleming-1983-ao-fluorine-doped-silica/`.

This notebook is the claim's single source of truth, for the paired test and for a human
reviewer. It asserts nothing and is not CI-gating (T-VISUAL). Run it in Pluto, in the
`test/human` environment (`test/human/README.md`).

What to check:
1. The transcribed Tables 1 and 2 against pp. 129–130 of
   bibkey:wei2003a.
2. The composition placement against Wei's printed mol%.
3. The figures and the table of misses: whether a straight line in ``x_f`` is good enough.
"""

# ╔═╡ a76118eb-f3c3-40c8-9098-6742bd05495f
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

# ╔═╡ 7130927f-0bf6-407b-b822-5f026e53f562
md"""
## What the paper gives

Four VAD silica specimens, FS-1 undoped, FS-2 to FS-4 doped uniformly with fluorine (§3).

- **Table 1:** index at 633 nm (He–Ne preform analyzer, ±0.003 %) and fluorine content
  (mol%, ±1.6 %) "estimated from the refractive indexes", on an unstated molar basis.
- **Table 2, at 23.0 °C:** density ``\rho`` (±0.1 kg/m³, Archimedes), longitudinal and
  shear velocities ``V_l``, ``V_s`` (±0.3 m/s, pulse interference), their temperature
  coefficients over 20.0–26.0 °C (±0.02 m/s per °C), and the stiffnesses (§5.1, ±0.01 %)

```math
c_{11} = \rho V_l^2, \qquad c_{44} = \rho V_s^2 .
```

Density was measured at 23.0 °C only; from the specimens' expansion coefficient the author
estimates no change above measurement error over 20–26 °C (§4.3). The LSAW columns are not
used. Tables 1 and 2 are transcribed in `closed_form.jl`.
"""

# ╔═╡ f6e500f5-f9a4-4ab2-b1b0-89d8cda938e6
md"""
## How Bifrost uses it

`density`, `velocity_acoustic`, `youngs_modulus` and `poisson_ratio` of
`SilicaFluorinatedGlass` scale the `SiO2` constants by ratios taken from Wei's data:

1. **Composition.** Each specimen is placed at the fluorine weight fraction whose
   Fleming & Wood (1983) index step at 632.8 nm equals its Table 1 step from FS-1, then
   converted to Bifrost's molar fraction. Wei's own mol% values are not used, since their
   basis is unstated; this puts both papers on one composition scale.
2. **Lines.** ``\rho``, ``V_l``, ``V_s`` and the two velocity temperature coefficients
   are each a least-squares line in the placed molar fraction ``x_f``.
3. **Elastic constants.** At ``x_f`` and temperature ``T``, with ``V_l``, ``V_s`` from the
   lines (the velocities shifted by their coefficients times ``T - 23`` °C), the
   isotropic-solid relations give

```math
\nu = \frac{V_l^2 - 2V_s^2}{2\,(V_l^2 - V_s^2)}, \qquad E = 2\rho V_s^2\,(1 + \nu).
```

Each property is returned as its `SiO2` value times its ratio to the undoped line at
23 °C.
"""

# ╔═╡ 823b6c82-7a99-44a2-8792-283adadf4aa6
md"""
## Claims and their tests

1. **Tables 1–2 are the source of the data in `src/`** (T-GUARDRAIL). The `_WEI_*`
   constants equal the transcription exactly.
2. **The transcription is self-consistent** (T-GUARDRAIL). ``\rho V_l^2`` and
   ``\rho V_s^2`` reproduce the printed ``c_{11}``, ``c_{44}`` to the printed ±0.01 %,
   which catches a mistyped density or velocity.
3. **`src/` follows algorithmically from the data** (T-SIM-REGRESSION). `closed_form.jl`
   re-derives the placement (solving the quadratic step in closed form rather than by
   bisection), the lines (by a linear solve) and ``E``, ``\nu``, and Bifrost's properties
   match at each placed specimen and at 20, 23 and 26 °C. Tolerance ``10^{-12}``
   relative, a reproducibility pin on the floating-point route. Not T-VALIDATION:
   comparing the lines to the data they were fitted to cannot detect the lines' bias.
"""

# ╔═╡ 3df9ce92-96e3-4ca8-9cf4-6b31ed494c81
md"""
## Limitation: the straight line

At the placed specimens, the lines miss the measurements by up to 16 m/s in ``V_l``
(0.27 %), 3.6 m/s in ``V_s`` and 0.11 kg/m³ in ``\rho``, against ±0.3 m/s and
±0.1 kg/m³ measurement error. The derived constants miss by up to 0.22 GPa in ``E``
(0.34 %) and 0.0021 in ``\nu`` (1.2 %); the table at the end computes these. The misses
alternate in sign from specimen to specimen, and a quadratic leaves them nearly
unchanged, so they are specimen scatter rather than curvature; the line is the
least-assuming model through it. On Wei's printed mol% the line in ``E`` misses by about
5× less, so the composition placement, not the curve shape, dominates this error. Bifrost
keeps the shared Fleming & Wood scale and accepts that cost.
"""

# ╔═╡ 403606f3-1d58-468b-ba68-54c82d3a2cfe
md"""
## Regime

Bulk VAD glass, 20–26 °C, from undoped to the most doped specimen (≈ 4.8 mol% on the
placed scale). Not covered: drawn fiber, other preparation routes, temperatures outside
20–26 °C.
"""

# ╔═╡ 35a7e2d3-f779-4a69-993e-0a9c8d3cff6a
md"""
## The transcription and derivation, verbatim

Shown in full, so a reviewer can check them without leaving this notebook. The next cell
loads Fleming & Wood's `closed_form.jl` (for Table II) and this one into the module `CF`;
every name prefixed `CF.` comes from them.
"""

# ╔═╡ 7daa0514-a2a0-40e2-a04c-b6ad8aa3f9d0
Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "closed_form.jl"), String)))

# ╔═╡ 6ab536f3-06ae-45e5-95e5-9ad62b9079e1
CF = let
    m = Module(:ClosedForm)
    Base.include(m, joinpath(@__DIR__, "..", "fleming-1983-ao-fluorine-doped-silica",
        "closed_form.jl"))
    Base.include(m, joinpath(@__DIR__, "closed_form.jl"))
    m
end

# ╔═╡ 2e51c146-9eda-46c7-9d1f-269992a8d40f
md"""
## Composition placement

Each specimen's fluorine molar fraction on Bifrost's scale, through the Fleming & Wood
step at 632.8 nm, beside Wei's printed mol%.
"""

# ╔═╡ 722cfca7-1eb7-4f65-80b8-6e2eaaac2d56
md_table(["specimen", "Wei [mol%]", "Bifrost x_f [mol%]"],
    [(s.name, s.fluorine_mol_percent, 100x)
        for (s, x) in zip(CF.WEI_2003_TABLES_1_2.samples, CF.WEI_2003_MOLAR_FRACTION)])

# ╔═╡ 42a591ad-4499-44c8-9f39-5fd6d55cce02
md"""
## Bifrost's properties against Wei's specimens at 23 °C

Lines: Bifrost (`SilicaFluorinatedGlass`) relative to undoped. Points: each specimen's
measured value relative to FS-1, at its placed composition; ``E`` and ``\nu`` for the
specimens come from their own ``\rho``, ``V_l``, ``V_s``.
"""

# ╔═╡ a5e60d3b-63f0-48cf-8476-2e5a4662ccca
measured_elastic = [CF.wei_2003_elastic(s.density, s.velocity_longitudinal,
        s.velocity_shear) for s in CF.WEI_2003_TABLES_1_2.samples]

# ╔═╡ 4238ac36-9964-4b7d-9cde-0a890b313120
let
    T_K = CF.WEI_2003_TABLES_1_2.temperature_K
    x_max = Bifrost.MaterialProperties.FLUORINE_ELASTIC_MOLAR_FRACTION_RANGE.hi
    xs = range(0, x_max; length = 100)
    properties = ((density, :ρ, "density"),
        (velocity_acoustic, :v_L, "longitudinal velocity"),
        (youngs_modulus, :E, "Young's modulus"), (poisson_ratio, :ν, "Poisson ratio"))
    panels = map(properties) do (f, key, name)
        b₀ = f(SilicaFluorinatedGlass(0.0), T_K)
        m₀ = getfield(measured_elastic[1], key)
        pl = Plots.plot(100 .* xs, [f(SilicaFluorinatedGlass(x), T_K) / b₀ for x in xs];
            label = "Bifrost", xlabel = "x_f [mol%]", ylabel = "ratio to undoped",
            title = name)
        Plots.scatter!(pl, 100 .* collect(CF.WEI_2003_MOLAR_FRACTION),
            [getfield(m, key) / m₀ for m in measured_elastic]; label = "Wei 2003")
        pl
    end
    Plots.plot(panels...; layout = (2, 2), size = (850, 650), margin = 4 * Plots.mm)
end

# ╔═╡ 2f6ceb4b-6ec3-466d-ad67-443e33065d4a
md"""
## The straight line's misses

Bifrost's line value at each placed specimen less the measurement, at 23 °C.
"""

# ╔═╡ 13f8cc19-8af6-4932-a1b3-de14c8e7124b
let
    T_K = CF.WEI_2003_TABLES_1_2.temperature_K
    rows = map(zip(CF.WEI_2003_TABLES_1_2.samples, CF.WEI_2003_MOLAR_FRACTION,
            measured_elastic)) do (s, x_f, m)
        line = CF.wei_2003_line_elastic(x_f, T_K)
        v_S = ((c, k) -> c + k * x_f)(CF.wei_2003_line(:velocity_shear)...)
        (s.name, line.ρ - m.ρ, line.v_L - m.v_L, v_S - s.velocity_shear,
            (line.E - m.E) / 1e9, line.ν - m.ν)
    end
    md_table(["specimen", "Δρ [kg/m³]", "ΔV_l [m/s]", "ΔV_s [m/s]", "ΔE [GPa]", "Δν"], rows)
end

# ╔═╡ 4c44e36c-468b-49dd-9ff7-a04e3e1484db
md"""
## Appendix: notebook helpers
"""

# ╔═╡ 0e623c3d-48de-448b-a853-a8542d2a6055
# `rows` under `header` as a rendered table, floats to 4 significant digits.
function md_table(header, rows)
    cell(x) = x isa AbstractFloat ? round(x; sigdigits = 4) : x
    body = [Any[cell(x) for x in row] for row in rows]
    return Markdown.MD(Markdown.Table([Any[header...], body...], fill(:r, length(header))))
end

# ╔═╡ 6b9667d2-fa64-406a-87d5-06985d4c16bf
# Widen the page so the repository's 92-column source shows unwrapped.
html"<style>main { max-width: 1000px; }</style>"

# ╔═╡ Cell order:
# ╟─95ee7aa8-aaea-4d77-ab19-ded7e87e468f
# ╠═a76118eb-f3c3-40c8-9098-6742bd05495f
# ╟─7130927f-0bf6-407b-b822-5f026e53f562
# ╟─f6e500f5-f9a4-4ab2-b1b0-89d8cda938e6
# ╟─823b6c82-7a99-44a2-8792-283adadf4aa6
# ╟─3df9ce92-96e3-4ca8-9cf4-6b31ed494c81
# ╟─403606f3-1d58-468b-ba68-54c82d3a2cfe
# ╟─35a7e2d3-f779-4a69-993e-0a9c8d3cff6a
# ╟─7daa0514-a2a0-40e2-a04c-b6ad8aa3f9d0
# ╠═6ab536f3-06ae-45e5-95e5-9ad62b9079e1
# ╟─2e51c146-9eda-46c7-9d1f-269992a8d40f
# ╠═722cfca7-1eb7-4f65-80b8-6e2eaaac2d56
# ╟─42a591ad-4499-44c8-9f39-5fd6d55cce02
# ╠═a5e60d3b-63f0-48cf-8476-2e5a4662ccca
# ╠═4238ac36-9964-4b7d-9cde-0a890b313120
# ╟─2f6ceb4b-6ec3-466d-ad67-443e33065d4a
# ╠═13f8cc19-8af6-4932-a1b3-de14c8e7124b
# ╟─4c44e36c-468b-49dd-9ff7-a04e3e1484db
# ╠═0e623c3d-48de-448b-a853-a8542d2a6055
# ╠═6b9667d2-fa64-406a-87d5-06985d4c16bf
