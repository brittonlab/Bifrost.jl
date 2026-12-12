### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 0f381e5a-c612-4760-9772-42011f41a83b
md"""
# Laming & Payne (1989): the lumped Jones matrix of a spun birefringent fibre

bibkey:laming1989a.
Section II, pp. 2085–2086. The paper is a scanned reprint with no text layer; the equations
below are transcribed from the page images.

Paired test: `test/test_laming-1989-jlt-spun-fiber-sensors.jl`. Code:
`closed_form.jl` in this directory.

This notebook is the claim's single source of truth, for the paired test and for a human
reviewer. It asserts nothing and is not CI-gating (T-VISUAL): it exists so a human can
judge whether Bifrost's propagated Jones matrix for a uniformly spun straight fibre
reproduces Laming & Payne's lumped retarder–rotator form, Eqs. (1)–(7), and its residual
circular birefringence, and whether the transcription and convention mapping mean what
the paper means. Run it in Pluto, in the `test/human` environment
(`test/human/README.md`).

What to check:
1. The equations below against the page images, pp. 2085–2086 of
   bibkey:laming1989a (a scan with no text layer).
2. The three convention mappings: product order, the (j, m) pair, the angle reference.
3. The figures: Bifrost's markers on the paper's lines, at any spin rate the slider
   reaches.
"""

# ╔═╡ 2dd2f168-a922-4bcb-a39d-ef4983a4dde7
begin
    import Pkg
    # The repository's notebook environment, where Bifrost is this checkout; activating
    # it turns off Pluto's per-notebook package manager.
    repo_root = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
    Pkg.activate(joinpath(repo_root, "test", "human"))
    Pkg.instantiate()
    using Bifrost, Markdown
    import Plots
    import PlutoUI
    Plots.gr()
    nothing
end

# ╔═╡ e02a9093-d78a-45f4-afd4-441b016ea8fc
md"""
## The claims

A fibre with unspun linear birefringence ``\Delta\beta``, spun during the draw at the
constant rate ``\xi``, with Faraday rotation ``f`` per unit length, is represented over a
length ``z`` by a retarder ``[R]`` of retardance ``R(z)`` and principal-axis orientation
``\phi(z)``, followed by a rotator ``[\Omega]``. The paper writes the Jones matrix as
``[R]\,[\Omega]``, where

```math
[R] = \begin{bmatrix}
\cos\frac{R(z)}{2} + j\sin\frac{R(z)}{2}\cos 2\phi(z) & j\sin\frac{R(z)}{2}\sin 2\phi(z) \\
j\sin\frac{R(z)}{2}\sin 2\phi(z) & \cos\frac{R(z)}{2} - j\sin\frac{R(z)}{2}\cos 2\phi(z)
\end{bmatrix} \tag{1}
```

```math
[\Omega] = \begin{bmatrix} \cos\Omega(z) & -\sin\Omega(z) \\
\sin\Omega(z) & \cos\Omega(z) \end{bmatrix} \tag{2}
```

```math
R(z) = 2\sin^{-1}\left(\frac{1}{(1+q^2)^{1/2}}\cdot\sin\gamma z\right) \tag{3}
```

```math
\Omega(z) = \xi z + \tan^{-1}\left(\frac{-q}{(1+q^2)^{1/2}}\cdot\tan\gamma z\right) + n\pi
\tag{4}
```

```math
\phi(z) = \frac{\xi z - \Omega(z)}{2} + \frac{m\pi}{2} + \theta_{1s} \tag{5}
```

```math
q = \frac{2(\xi + f)}{\Delta\beta} \tag{6}
```

```math
\gamma = \tfrac{1}{2}\left(\Delta\beta^2 + 4(\xi+f)^2\right)^{1/2} \tag{7}
```

with ``m, n`` integers and ``\theta_{1s}`` the initial orientation of the local slow axis,
both angles measured from vertical. The elliptical beat length, linear beat length and
spin pitch are

```math
L_p' = \frac{L_p\cdot L_T}{(4L_p^2 + L_T^2)^{1/2} - 2L_p} \tag{9}
```

```math
L_p = \frac{2\pi}{\Delta\beta} \tag{10}
```

```math
L_T = \frac{2\pi}{\xi} \tag{11}
```

and the text after Eq. (12) states that a fibre with ``L_T \approx L_p`` has
``L_p' \approx 4.2\,L_p``.

**C1 (T-PHYSICS).** With ``f = 0``, Eqs. (1)–(7) are the exact propagator of Bifrost's
uniformly spun straight fibre, ``dJ/dz = K(z)\,J``, at every length.

**C2 (T-PHYSICS).** At ``\gamma z = m\pi`` the retarder vanishes (Eq. 3), and the fibre is
the pure rotation ``\Omega(z) = (\xi - \operatorname{sign}(\xi)\,\gamma)\,z`` (Eq. 4, on the
branch where ``\Omega`` is continuous). Its circular birefringence, the rate on the Poincaré
sphere, is

```math
\Delta\beta_c = 2\left(\xi - \operatorname{sign}(\xi)\,\gamma\right),
\qquad |\Delta\beta_c| = 2\pi/L_p',
```

opposite in sign to ``\xi``: the residual rotation opposes the spin.

**C3 (T-PHYSICS, derived here; the paper does not expand it).** For
``|\xi| \gg \Delta\beta``,

```math
\Delta\beta_c = -\frac{\Delta\beta^2}{4\xi} + \frac{\Delta\beta^4}{64\,\xi^3} - \cdots
```

The series in ``x = \Delta\beta^2/(4\xi^2)`` alternates with decreasing terms for
``x < 1``, so
``\left|\Delta\beta_c + \Delta\beta^2/(4\xi)\right| \le \Delta\beta^4/(64|\xi|^3)``.
"""

# ╔═╡ 6f39530a-9e98-4c0d-b2c2-cb2599e4baf3
md"""
## Mapping onto Bifrost's conventions

Found by matching Eqs. (1)–(7) against Bifrost's generator; `closed_form.jl` carries the
result, and the paired test's derivation guard checks it.

- **Product order.** The paper lists ``[R][\Omega]`` in propagation order. As a matrix
  product the propagator is ``[\Omega]\cdot[R]``.
- **``j`` and ``m``.** Eq. (1) is unchanged under ``(j, m) \to (-j, m+1)``, and Eq. (5)
  leaves ``m`` free, so Sec. II fixes only the pair. In Bifrost's ``e^{-i\omega t}``
  convention, ``j = -i`` (the ``e^{j\omega t}`` convention of the engineering literature)
  with ``m`` odd, which makes ``\phi(z)`` the fast axis.
- **Angles.** ``\theta_{1s}`` and ``\phi`` are read from the first basis axis toward the
  second: the paper's vertical, Bifrost's ``x``. Eq. (2) has the same handedness as
  Bifrost's rotation ``R(\phi)``, so no reflection enters. ``\theta_{1s}`` is Bifrost's
  `ellipticity_axis_angle`, which is the slow axis while ``\Delta\beta > 0``.
"""

# ╔═╡ 92f531fe-bb08-45da-9451-51254af207f7
md"""
## Regime of validity

- No Faraday rotation, ``f = 0``. Magnetic fields are outside Bifrost's operating envelope.
- No torsional stress: the paper assumes negligible post-draw twist. This is Bifrost's
  material spin (`spin!`), not mechanical twist.
- Constant ``\xi`` and ``\Delta\beta``, on a straight fibre.

The paper's measurements are of current-sensor response, and a current sensor depends on
Faraday rotation. No T-VALIDATION claim follows from them.
"""

# ╔═╡ 1779bef3-a932-401f-a3cb-abb94e916ac8
md"""
## Fixture

`SMF28(ellipticity_axis_ratio = 1.02, ellipticity_axis_angle = 0.37)` at 1550 nm and
297.15 K: ``\Delta\beta \approx 2.44`` rad/m from Bifrost's cross-section layer, with
``L_p \approx 2.6`` m. The closed form depends only on ``\xi/\Delta\beta``, so the sweep
``|\xi|/\Delta\beta = L_p/L_T \in \{0.25, 1, 3, 10, 30, 100\}``, in both spin senses,
covers the paper's Fig. 1 (``L_T/L_p \le 4``) and its optimum ``L_T \approx L_p``. C1 is
tested at awkward lengths of 1.37 m and 7.9 m. C2 is tested at ``L = m\pi/\gamma``, with
``m`` chosen so the residual rotation is read unambiguously.
"""

# ╔═╡ f61b6ec1-6fce-4d16-94a7-5fdfcd2e0410
md"""
## Tolerance

The requirement is 1° on the worst-case output SOP. The solver's share of it is 0.25°
over the 10 238 m route of `test/benchmark` at `rtol = 1e-8`, prorated by length
(`test/spun_fiber_budget.jl`).

- **C1 and the pure-rotation part of C2:** the worst-case SOP error is at most
  ``0.25° \cdot L / 10\,238`` m.
- **The rate read off J:** a rotation error ``\delta\psi`` is ``2\delta\psi`` on the sphere,
  so ``2\psi/L`` carries at most ``\text{budget}/L`` of it.
- **No-solver guards** carry their own arbitrary tolerances, each named with what
  dominates it:
  - the dJ/dz guard is dominated by central-difference truncation;
  - the Eq. (9) identity is dominated by cancellation in its denominator;
  - the 4.2 check is dominated by the paper's rounding.

The measured worst SOP error is about ``10^{-7}`` of the budget. The budget is a stated
requirement, not a measure of the solver.
"""

# ╔═╡ 72759974-bead-46c9-9374-5dac12af01a1
md"""
## The transcribed closed form, verbatim

Shown in full, so a reviewer can check the transcription without leaving this notebook.
The next cell loads the same file, and the solver budget the paired test uses
(`test/spun_fiber_budget.jl`), into the module `CF`; every name prefixed `CF.` comes from
them.
"""

# ╔═╡ 7efd3deb-2bc7-4d9f-a1df-2d15e723ee97
Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "closed_form.jl"), String)))

# ╔═╡ 40834b49-874b-4721-a0ab-7642cfecdcf6
CF = let
    m = Module(:ClosedForm)
    Base.include(m, joinpath(repo_root, "test", "spun_fiber_budget.jl"))
    Base.include(m, joinpath(@__DIR__, "closed_form.jl"))
    m
end

# ╔═╡ ceba46bc-71b4-40dc-8c15-f7b79c93d009
Δβ, θ₁ₛ = CF.laming1989_fixture()

# ╔═╡ 2e2d0594-e61d-41c4-a922-f08e0e738432
md_table(["Δβ [rad/m]", "L_p [m]", "θ₁ₛ [rad]"],
    [(Δβ, CF.laming1989_beat_length(Δβ), θ₁ₛ)])

# ╔═╡ 5def596a-1b1b-4c9e-aff9-1403868382ff
md"""
## C1: Bifrost against Eqs. (1)–(7), the paired test's fixture

Worst-case SOP error over all input states at the test's awkward lengths, at
`rtol = 1e-8`, as a fraction of the solver's length-prorated share of the 1° budget.
"""

# ╔═╡ 5b9282d2-731d-476a-b4ab-7381dbf62ebc
let
    rows = []
    for ratio in CF.LAMING1989_RATIOS, sense in (1, -1), L in (1.37, 7.9)
        ξ = sense * ratio * Δβ
        J = CF.laming1989_bifrost_jones(ξ, L)
        e = CF._spun_sop_error_deg(J, CF.laming1989_jones(Δβ, ξ, θ₁ₛ, L))
        budget = CF._SPUN_SOLVER_SHARE_DEG * L / CF._SPUN_ROUTE_M
        push!(rows, (ratio, sense, L, e, e / budget))
    end
    md_table(["|ξ|/Δβ", "sense", "L [m]", "SOP error [°]", "error / budget"], rows)
end

# ╔═╡ d8c203ef-f6a8-482a-b771-e1bba00edf89
md"""
## The lumped elements against length

Lines are the paper's retardance |R(z)| (Eq. 3) and rotation Ω(z) (Eq. 4, continuous
branch). Markers decompose Bifrost's propagated J into the same elements, independently
of the closed form: for J = [Ω]·[R] in SU(2),
|sin(R/2)| = ½·√(|J₁₁ − J₂₂|² + |J₁₂ + J₂₁|²) and
Ω = atan(J₂₁ − J₁₂, J₁₁ + J₂₂), unwrapped. One propagation per marker. The dashed line
is the mean rotation (ξ − γ)·z; the retarder vanishes, and Ω meets it, at γz = mπ.

Spin rate |ξ|/Δβ = L\_p/L\_T (1 is the paper's optimum, L\_T = L\_p):
"""

# ╔═╡ aef32415-d0d3-48b6-8b9c-a8c191446a93
@bind spin_ratio PlutoUI.Slider(0.25:0.25:4; default = 1.0, show_value = true)

# ╔═╡ e1c6ce6c-dbd5-4f1d-9af2-3a67e1ea2189
let
    ξ = spin_ratio * Δβ
    γ = CF.laming1989_γ(Δβ, ξ)
    z_line = range(0, 4π / γ; length = 600)
    z_mark = range(0.02, 4π / γ; length = 60)
    Js = [CF.laming1989_bifrost_jones(ξ, z) for z in z_mark]
    R_bif = [2asin(min(1.0, sqrt(abs2(J[1, 1] - J[2, 2]) + abs2(J[1, 2] + J[2, 1])) / 2))
        for J in Js]
    Ω_wrapped = [atan(real(J[2, 1] - J[1, 2]), real(J[1, 1] + J[2, 2])) for J in Js]
    Ω_bif = accumulate(Ω_wrapped) do prev, cur
        prev + rem(cur - prev, 2π, RoundNearest)
    end
    p1 = Plots.plot(z_line, abs.(CF.laming1989_retardance.(Δβ, ξ, z_line));
        label = "|R(z)|, Eq. 3", ylabel = "retardance [rad]", color = 1,
        title = "|ξ|/Δβ = $spin_ratio")
    Plots.scatter!(p1, z_mark, R_bif; label = "Bifrost", markersize = 3, color = 1)
    p2 = Plots.plot(z_line, CF.laming1989_rotation.(Δβ, ξ, z_line);
        label = "Ω(z), Eq. 4", ylabel = "rotation [rad]", xlabel = "z [m]", color = 2)
    Plots.plot!(p2, z_line, (ξ - γ) .* z_line; label = "(ξ − γ)z", color = :gray,
        linestyle = :dash)
    Plots.scatter!(p2, z_mark, Ω_bif; label = "Bifrost", markersize = 3, color = 2)
    Plots.vline!(p2, (1:4) .* π ./ γ; label = "γz = mπ", color = :black, alpha = 0.3)
    Plots.plot(p1, p2; layout = (2, 1), size = (750, 550), legend = :outerright,
        margin = 4 * Plots.mm)
end

# ╔═╡ e90778a2-1313-421a-82cd-fc8c7afafdd6
md"""
## C2 and C3: residual circular birefringence against spin rate

Lines: the exact rate 2(|ξ| − γ) from Eq. (4) (equivalently 2π/L′\_p, Eq. 9) and the
leading term Δβ²/(4|ξ|), normalised by Δβ. Markers: 2ψ/L read off Bifrost's J at a
retarder-free length L = mπ/γ, one propagation each, both spin senses. The two senses
must give opposite signs: the residual rotation opposes the spin.
"""

# ╔═╡ 919613fb-e473-4bc8-b439-a431d9702369
residual_rates = map(10 .^ range(log10(0.25), 2; length = 13)) do ratio
    rate_plus, rate_minus = map((1, -1)) do sense
        ξ = sense * ratio * Δβ
        L, _ = CF.laming1989_retarder_free_length(Δβ, ξ)
        J = CF.laming1989_bifrost_jones(ξ, L)
        2atan(real(J[2, 1]), real(J[1, 1])) / L
    end
    exact = CF.laming1989_circular_birefringence(Δβ, ratio * Δβ)
    (; ratio, rate_plus, rate_minus, exact)
end

# ╔═╡ d836a3d8-6a2c-4341-b5cc-4dc1508825cc
md_table(["|ξ|/Δβ", "Δβ_c(+ξ) [rad/m]", "Δβ_c(−ξ) [rad/m]", "exact 2(ξ−γ) [rad/m]",
        "|Bifrost − exact| [rad/m]"],
    [(r.ratio, r.rate_plus, r.rate_minus, r.exact,
        max(abs(r.rate_plus - r.exact), abs(r.rate_minus + r.exact)))
        for r in residual_rates])

# ╔═╡ c70ffa06-d8b9-477d-bc43-90b0fbc051c4
let
    ratios_line = 10 .^ range(log10(0.2), 2.2; length = 300)
    exact = [abs(CF.laming1989_circular_birefringence(Δβ, r * Δβ)) / Δβ
        for r in ratios_line]
    ratios_mark = [r.ratio for r in residual_rates]
    q = Plots.plot(ratios_line, exact; xscale = :log10, yscale = :log10,
        label = "2(|ξ| − γ)/Δβ = 2π/(L′_p Δβ), Eqs. 4, 9", xlabel = "|ξ|/Δβ = L_p/L_T",
        ylabel = "|Δβ_c| / Δβ", size = (750, 450), margin = 5 * Plots.mm,
        legend = :bottomleft)
    Plots.plot!(q, ratios_line, 1 ./ (4 .* ratios_line);
        label = "Δβ/(4|ξ|), leading term", linestyle = :dash)
    Plots.scatter!(q, ratios_mark, [abs(r.rate_plus) / Δβ for r in residual_rates];
        label = "Bifrost, ξ > 0", markersize = 8, markercolor = :white,
        markerstrokecolor = 3)
    Plots.scatter!(q, ratios_mark, [abs(r.rate_minus) / Δβ for r in residual_rates];
        label = "Bifrost, ξ < 0", markersize = 5, markershape = :x, color = :black)
    Plots.vline!(q, [1.0]; label = "paper's optimum L_T ≈ L_p", color = :black,
        alpha = 0.3)
end

# ╔═╡ 88cd8c5f-901e-4aec-a096-78e3ba847d94
md"""
## Does the comparison detect a wrong model?

Each column replaces the mapped lumped form with a deliberately wrong one: the even m
(fast and slow axes swapped), the matrix product [R]·[Ω] in the paper's printed order,
and the spin sense reversed. Worst-case SOP error in degrees at L = 7.9 m, against a
budget of about 2e-4°.
"""

# ╔═╡ 7f23a6dc-1bea-4ff8-91ee-74e629039ded
let
    function lumped_variant(ξ, z; m = CF.LAMING1989_M, order = :ΩR)
        R = CF.laming1989_retardance(Δβ, ξ, z)
        φ = CF.laming1989_axis(Δβ, ξ, θ₁ₛ, z, m)
        Rm = CF.laming1989_retarder(R, φ, CF.LAMING1989_J)
        Ωm = CF.laming1989_rotator(CF.laming1989_rotation(Δβ, ξ, z))
        return order === :ΩR ? Ωm * Rm : Rm * Ωm
    end
    L = 7.9
    rows = []
    for ratio in CF.LAMING1989_RATIOS
        ξ = ratio * Δβ
        J = CF.laming1989_bifrost_jones(ξ, L)
        e(Jref) = CF._spun_sop_error_deg(J, Jref)
        push!(rows, (ratio,
            e(CF.laming1989_jones(Δβ, ξ, θ₁ₛ, L)),
            e(lumped_variant(ξ, L; m = 0)),
            e(lumped_variant(ξ, L; order = :RΩ)),
            e(CF.laming1989_jones(Δβ, -ξ, θ₁ₛ, L))))
    end
    md_table(["|ξ|/Δβ", "correct", "m even", "[R]·[Ω]", "ξ → −ξ"], rows)
end

# ╔═╡ 0e5b3d5e-7f0e-4c39-9d7a-3b0b6f0f2a11
md"""
## Appendix: notebook helpers
"""

# ╔═╡ 4b6f7a52-2b8e-4d55-8f53-6a1c9a3e7b20
# `rows` under `header` as a rendered table, floats to 3 significant digits.
function md_table(header, rows)
    cell(x) = x isa AbstractFloat ? round(x; sigdigits = 3) : x
    body = [Any[cell(x) for x in row] for row in rows]
    return Markdown.MD(Markdown.Table([Any[header...], body...], fill(:r, length(header))))
end

# ╔═╡ 3c1d9e47-5a0b-4f6e-b2c8-9d7e1f0a4b63
# Widen the page so the repository's 92-column source shows unwrapped.
html"<style>main { max-width: 1000px; }</style>"

# ╔═╡ Cell order:
# ╟─0f381e5a-c612-4760-9772-42011f41a83b
# ╠═2dd2f168-a922-4bcb-a39d-ef4983a4dde7
# ╟─e02a9093-d78a-45f4-afd4-441b016ea8fc
# ╟─6f39530a-9e98-4c0d-b2c2-cb2599e4baf3
# ╟─92f531fe-bb08-45da-9451-51254af207f7
# ╟─1779bef3-a932-401f-a3cb-abb94e916ac8
# ╟─f61b6ec1-6fce-4d16-94a7-5fdfcd2e0410
# ╟─72759974-bead-46c9-9374-5dac12af01a1
# ╟─7efd3deb-2bc7-4d9f-a1df-2d15e723ee97
# ╠═40834b49-874b-4721-a0ab-7642cfecdcf6
# ╠═ceba46bc-71b4-40dc-8c15-f7b79c93d009
# ╠═2e2d0594-e61d-41c4-a922-f08e0e738432
# ╟─5def596a-1b1b-4c9e-aff9-1403868382ff
# ╠═5b9282d2-731d-476a-b4ab-7381dbf62ebc
# ╟─d8c203ef-f6a8-482a-b771-e1bba00edf89
# ╟─aef32415-d0d3-48b6-8b9c-a8c191446a93
# ╠═e1c6ce6c-dbd5-4f1d-9af2-3a67e1ea2189
# ╟─e90778a2-1313-421a-82cd-fc8c7afafdd6
# ╠═919613fb-e473-4bc8-b439-a431d9702369
# ╠═d836a3d8-6a2c-4341-b5cc-4dc1508825cc
# ╠═c70ffa06-d8b9-477d-bc43-90b0fbc051c4
# ╟─88cd8c5f-901e-4aec-a096-78e3ba847d94
# ╠═7f23a6dc-1bea-4ff8-91ee-74e629039ded
# ╟─0e5b3d5e-7f0e-4c39-9d7a-3b0b6f0f2a11
# ╠═4b6f7a52-2b8e-4d55-8f53-6a1c9a3e7b20
# ╠═3c1d9e47-5a0b-4f6e-b2c8-9d7e1f0a4b63
