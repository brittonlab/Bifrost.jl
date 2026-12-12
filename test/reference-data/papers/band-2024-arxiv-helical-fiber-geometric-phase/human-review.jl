### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ a9313985-7696-41e8-bd1c-334a197ea804
md"""
# Band, Kuzmenko & Avishai (2024): polarization in a bent-birefringent helical fiber

bibkey:band2024a. No journal of record; licensed CC BY 4.0.
Sections III–IV, pp. 3–5. The equations below are transcribed from the page images of
bibkey:band2024a, not from extracted text.

Paired test: `test/test_band-2024-arxiv-helical-fiber-geometric-phase.jl`. Code:
`closed_form.jl` in this directory.

This notebook is the claim's single source of truth, for the paired test and for a human
reviewer. It asserts nothing and is not CI-gating (T-VISUAL): it exists so a human can
judge whether Bifrost's propagated Jones matrix on a helix reproduces the paper's exact
Frenet-frame solution, Eq. (20), and whether the transcription and the frame mapping mean
what the paper means. Run it in Pluto, in the `test/human` environment
(`test/human/README.md`).

What to check:
1. The equations below against the page images, pp. 3–5.
2. The two mappings: the paper's ``\alpha`` onto Bifrost's bend coefficient ``C``, and
   the Frenet frame onto Bifrost's transported frame.
3. The tables and the figure: Bifrost on Eq. (20) at every case, and every deliberately
   wrong closed form far off it.
"""

# ╔═╡ 6cf376f4-b89b-403b-a585-b834ce08950f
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

# ╔═╡ 7e417391-75e0-4d73-b5e2-8b9f76c0b5f2
md"""
## The claim

A single-mode fiber is wound on the right-handed circular helix

```math
\mathbf R(t) = r\cos t\,\hat{\mathbf x} + r\sin t\,\hat{\mathbf y} + c\,t\,\hat{\mathbf z},
\tag{1}
```

```math
s = \sqrt{r^2+c^2}\,t, \tag{2}
```

with curvature and torsion

```math
\kappa = \frac{r}{r^2+c^2}, \tag{5}
```

```math
\tau = \frac{c}{r^2+c^2}. \tag{8}
```

The field is expanded in the Frenet frame,

```math
\mathbf A(s) = A_n(s)\,\mathbf N(s) + A_b(s)\,\mathbf B(s), \tag{17}
```

and obeys

```math
i\frac{d}{ds}\begin{pmatrix}A_n(s)\\A_b(s)\end{pmatrix} =
\begin{pmatrix}-\frac{\alpha\kappa^2}{2} & i\tau\\ -i\tau & \frac{\alpha\kappa^2}{2}
\end{pmatrix}\begin{pmatrix}A_n(s)\\A_b(s)\end{pmatrix}, \tag{18}
```

where ``\alpha = \rho^2 a``, ``\rho`` is the fiber radius, and ``a`` is a material
constant. The diagonal is bend-induced linear birefringence ``\Delta\beta =
\alpha\kappa^2`` with axes on ``\mathbf N`` and ``\mathbf B``; the off-diagonal is the
rotation of the Frenet frame about the tangent. For the initial state

```math
A_n(0) = p, \qquad A_b(0) = e^{i\phi}\sqrt{1-p^2}, \tag{19}
```

the solution is

```math
\begin{aligned}
A_n(s) &= p\cos(k_s s) + \frac{2\tau e^{i\phi}\sqrt{1-p^2} + i\alpha\kappa^2 p}{2k_s}
\sin(k_s s),\\
A_b(s) &= e^{i\phi}\sqrt{1-p^2}\cos(k_s s) - \frac{2\tau p + i\alpha\kappa^2
e^{i\phi}\sqrt{1-p^2}}{2k_s}\sin(k_s s),
\end{aligned} \tag{20}
```

with ``k_s = \tfrac12\sqrt{\alpha^2\kappa^4 + 4\tau^2}`` and amplitude period
``P_s = 2\pi/k_s``.

Eq. (20) is linear in the initial state, so it defines a ``2\times2`` Frenet-frame
propagator,

```math
J_F^{\mathrm{paper}}(s) =
\begin{pmatrix}
\cos k_s s + i\dfrac{\alpha\kappa^2}{2k_s}\sin k_s s & \dfrac{\tau}{k_s}\sin k_s s\\[2ex]
-\dfrac{\tau}{k_s}\sin k_s s & \cos k_s s - i\dfrac{\alpha\kappa^2}{2k_s}\sin k_s s
\end{pmatrix}.
```

Its first column is Eq. (20) at ``(p,\phi) = (1,0)``, a start along ``\mathbf N``; its
second is ``(p,\phi) = (0,0)``, a start along ``\mathbf B``. Multiplying out
``J_F^{\mathrm{paper}}(s)\,(p,\ e^{i\phi}\sqrt{1-p^2})^{\mathsf T}`` recovers Eq. (20)
term by term. Equivalently, ``J_F^{\mathrm{paper}}(s) = \cos(k_s s)\,I +
\sin(k_s s)\,M/k_s``, with ``M`` the constant generator of Eq. (18) given below.
"""

# ╔═╡ d03c962b-09a5-4ff9-bde2-5a353339f9f3
md"""
## Mapping onto Bifrost

Bifrost propagates ``dJ/ds = K(s)\,J`` in the transported (Bishop) frame
``(\mathbf e_1, \mathbf e_2)``, with the bend generator
``K = \tfrac{i}{2}C\kappa^2\,(\cos2\theta_b\,\sigma_z + \sin2\theta_b\,\sigma_x)``, where
``\theta_b`` is the angle of the curvature vector ``\kappa\mathbf N`` from ``\mathbf e_1``
and

```math
C = \tfrac14 k_0 n^3 (p_{11}-p_{12})(1+\nu)\,r_{\mathrm{clad}}^2
```

(`_birefringence_bending_coefficient`). This is the paper's ``\alpha = \rho^2 a`` with
``\rho = r_{\mathrm{clad}}``, so ``\alpha\kappa^2`` is Bifrost's signed
`birefringence_bending`. For silica, ``p_{11} < p_{12}``, so ``C < 0``: in Bifrost the
Frenet normal is the *fast* axis, and the comparison runs at the negative ``\alpha`` that
implies. The paper leaves the sign of ``a`` open; its figures use ``\alpha = 1``.

With ``\mathbf N = \cos\theta_b\,\mathbf e_1 + \sin\theta_b\,\mathbf e_2``, the Frenet
components are ``A_F = R(\theta_b)^{\mathsf T} A_{\mathrm{Bishop}}``, so the quantity
compared is

```math
J_F^{\mathrm{Bifrost}}(s) = R(\theta_b(s))^{\mathsf T}\,J(s)\,R(\theta_b(0))
\quad\text{against}\quad J_F^{\mathrm{paper}}(s).
```

Inside a helix, ``\theta_b(s) = \theta_b(0) + \tau s`` (`test_bishop_frame.jl`, "helix
bend axis advances at the torsion rate"). Substituting ``J = R(\theta_b)\,U`` into
``dJ/ds = KJ`` gives ``dU/ds = MU`` with the constant generator

```math
M = \begin{pmatrix} i\Delta\beta/2 & \tau\\ -\tau & -i\Delta\beta/2\end{pmatrix},
```

which is ``-i`` times the matrix of Eq. (18). The two models are the same equation; the
comparison tests that Bifrost's helix geometry, transported frame, bend-axis
bookkeeping, and adaptive propagator reproduce it. Formally it is a uniformly spun linear
retarder (`test_spun_fiber_closed_form.jl`) with the spin rate replaced by the geometric
torsion.

**What it does not test:** the magnitude of ``C`` (Ulrich, Rashleigh & Eickhoff 1980),
wavelength dependence or DGD (the paper is single-wavelength), and anything off the
circular helix.
"""

# ╔═╡ 9b2af76b-e657-4d9f-94f4-8b1d9230dc3e
md"""
## Test category

**T-PHYSICS.** Eq. (20) is a closed-form solution derived in the paper and transcribed in
`closed_form.jl` without calling Bifrost's propagator. Two inputs come from Bifrost by
construction: ``\Delta\beta``, the model's own bend coefficient times ``\kappa^2``, and
``\theta_b``, which names the Frenet frame in Bifrost's coordinates. The paired test
checks the ``\theta_b`` input: the bend-axis turn equals ``\tau L`` to within rounding.
"""

# ╔═╡ 8970e6c6-7b60-48fc-aed8-9283309f4519
md"""
## Regime of validity

- Constant ``r`` and ``c``, the only reason a closed form exists (p. 4).
- A single wavelength, in a single-mode fiber.
- Linear birefringence from bending only, with axes locked to the Frenet frame; no spin,
  no material twist, and no loss.

This is inside Bifrost's operating envelope. Eq. (20) is exact at every arc length, with
no averaging over a period.
"""

# ╔═╡ 73e5c739-ce04-400e-b8ea-649b42c3cc91
md"""
## Fixture

An SMF-28 fiber at 1550 nm on a helix of radius ``r = 0.02`` m, with
``c \in \{0.5, 2, 8, 20\}`` mm. The curvature falls from 50 m⁻¹ to 25 m⁻¹ across these,
so ``\Delta\beta = C\kappa^2`` runs from −5.27 rad/m to −1.32 rad/m and
``\tau/(|\Delta\beta|/2)`` from 0.47 to 38. Each case runs 0.3 and 3.7 turns: the turns
are fractional, so cancellation over whole periods cannot hide an error. The error
metric is the worst-case SOP error over all input states, the rotation angle of
``J_{\mathrm{ref}}^\dagger J`` on the Poincaré sphere.
"""

# ╔═╡ 6088112d-27e9-419d-ae6d-dd1281d1c723
md"""
## Tolerance

The test asserts the physics claim, that Bifrost's model is Eq. (20). The closed form is
exact, so the only honest tolerance is the propagator's own error, run tight:
**``10^{-7}``° at `rtol = 1e-11`**, arbitrary, dominated by solver error there
(measured ``\le 4.8\times10^{-9}``°). It sits 20× above the worst measured residual and
more than seven orders below the smallest wrong-model signal.

The solver also meets its share of the 1° SOP requirement on this helix.
`test/spun_fiber_budget.jl` gives the solver 0.25° over the 10 238 m route of
`test/benchmark` at `rtol = 1e-8`, prorated by length; here the worst residual at
`rtol = 1e-8` is 0.22 of that prorated share.

The no-solver guards carry their own arbitrary tolerances, each named with what
dominates it:
- the check that Eq. (20) solves Eq. (18) is dominated by central-difference truncation;
- the bend-axis turn ``\tau L`` is dominated by rounding.
"""

# ╔═╡ 16f56548-6e1f-4410-bbad-e70df5a52d39
md"""
## Other closed forms in the paper, not reproduced

- The interference visibility ``I_{\mathrm{FS}} = \cos^2(k_s P_{\mathrm{FS}}/2)``
  (Eqs. 38–41) is a function of ``J_F^{\mathrm{paper}}(P_{\mathrm{FS}})`` and adds
  nothing once the matrix agrees.
- The geometric-phase split (Eqs. 24–35) is a gauge decomposition, not an observable.
  The identification of the phase with the solid angle in Eq. (16) holds only modulo
  ``2\pi``: the cap area is ``2\pi(1 - c/\sqrt{r^2+c^2})``, while Eq. (16) gives
  ``2\pi c/\sqrt{r^2+c^2}``. Compare against ``\int\tau\,ds`` instead.
- The ``\alpha<0`` "Berry" branch (``\alpha = -\lambda/4\pi``, p. 6) is a different
  physical term from stress birefringence and is not modeled.
- Eqs. (12)–(13) carry typos: ``|\mathbf R|^3`` for ``|\mathbf R'|^3``, and a cross
  product where the torsion formula has a dot product. They do not enter Eq. (20).
"""

# ╔═╡ 1b737ebb-0dc2-43dc-8cb4-e3f8a7b87e17
md"""
## The transcribed closed form, verbatim

Shown in full, so a reviewer can check the transcription without leaving this notebook.
The next cell loads the same file, and the error metric and solver budget the paired test
uses (`test/spun_fiber_budget.jl`), into the module `CF`; every name prefixed `CF.` comes
from them.
"""

# ╔═╡ 41c4f1b8-4f73-4f43-96a9-fdaf02d9d792
Markdown.MD(Markdown.Code("julia", read(joinpath(@__DIR__, "closed_form.jl"), String)))

# ╔═╡ d4f87b25-6c7e-4e3d-9d0b-d6fea4b32105
CF = let
    m = Module(:ClosedForm)
    Base.include(m, joinpath(repo_root, "test", "spun_fiber_budget.jl"))
    Base.include(m, joinpath(@__DIR__, "closed_form.jl"))
    m
end

# ╔═╡ 4feaf39d-0570-4ee2-8974-0c0938dcba08
md"""
## Bifrost against Eq. (20), the paired test's fixture

Worst-case SOP error over all input states, at the test's `rtol = 1e-11`, against the
test's ``10^{-7}``° guard. The column ``\Delta\theta_b - \tau L`` is the guard on the
Frenet frame the comparison uses.
"""

# ╔═╡ 069af97e-10d4-477e-bfe4-a98ba372caf1
let
    rows = map(CF.BAND2024_CASES) do (c, turns)
        Jf, Δβ, τ, L, Δθ = CF.band2024_bifrost_jones_frenet(CF.BAND2024_R, c, turns;
            params = CF.BAND2024_PARAMS)
        e = CF._spun_sop_error_deg(Jf, CF.band2024_jones_frenet(Δβ, τ, L))
        (1e3 * c, turns, Δβ, τ / (abs(Δβ) / 2), L, Δθ - τ * L, e)
    end
    md_table(["c [mm]", "turns", "Δβ [rad/m]", "τ/(|Δβ|/2)", "L [m]",
        "Δθ_b − τL [rad]", "SOP error [°]"], rows)
end

# ╔═╡ 2d5b85f1-c1cb-45ba-b25f-2440a8621352
md"""
## Amplitudes against arc length, as in the paper's Fig. 3

The paper's Fig. 3 uses ``\alpha = 1``, ``r = 1``, ``c = 1/4`` in unstated units, which
has no physical counterpart. This plots the same quantities for the input
``(p, \phi) = (1/\sqrt2, 0)``, linear polarization at 45° to ``\mathbf N``, on the
physical fixture at ``c = 1`` mm over one amplitude period ``P_s``. Lines are Eq. (20);
markers are Bifrost, one propagation per marker.
"""

# ╔═╡ 1a17463b-8949-451e-9eb8-dcdd99e6c271
fig3 = let
    r, c = CF.BAND2024_R, 0.001
    _, Δβ, κ, τ, _, _ = CF.band2024_fixture(r, c, 1.0)
    p, ϕ = 1 / sqrt(2), 0.0
    A0 = [p, cis(ϕ) * sqrt(1 - p^2)]
    P_s = 2π / CF.band2024_ks(Δβ, τ)
    L_turn = 2π * sqrt(r^2 + c^2)
    s_line = range(0, 1.05 * P_s; length = 400)
    paper = [CF.band2024_amplitudes(Δβ, τ, p, ϕ, s) for s in s_line]
    marks = map(range(0.1, 1.05 * P_s / L_turn; length = 30)) do turns
        Jf, _, _, L, _ = CF.band2024_bifrost_jones_frenet(r, c, turns;
            params = CF.BAND2024_PARAMS)
        (s = L, A = Jf * A0, A_ref = collect(CF.band2024_amplitudes(Δβ, τ, p, ϕ, L)))
    end
    (; c, κ, τ, Δβ, P_s, s_line, paper, marks)
end

# ╔═╡ 1dced7f1-43a1-4aeb-be5c-158cc9758502
md_table(["c [mm]", "κ [1/m]", "τ [1/m]", "Δβ [rad/m]", "P_s [m]",
        "max |A_Bifrost − A_Eq20|"],
    [(1e3 * fig3.c, fig3.κ, fig3.τ, fig3.Δβ, fig3.P_s,
        maximum(maximum(abs.(m.A .- m.A_ref)) for m in fig3.marks))])

# ╔═╡ ce3b799c-485e-4e18-adf6-d9faf99bec36
let
    q = Plots.plot(; xlabel = "arc length s [m]", ylabel = "A_n(s), A_b(s)",
        title = "Frenet-frame amplitudes over one period P_s, c = 1 mm",
        size = (750, 450), margin = 5 * Plots.mm, legend = :outerright)
    parts = ((1, "Re A_n", real), (1, "Im A_n", imag), (2, "Re A_b", real),
        (2, "Im A_b", imag))
    for (i, (k, name, f)) in enumerate(parts)
        Plots.plot!(q, fig3.s_line, [f(a[k]) for a in fig3.paper];
            label = "$name, Eq. 20", color = i)
        Plots.scatter!(q, [m.s for m in fig3.marks], [f(m.A[k]) for m in fig3.marks];
            label = "$name, Bifrost", markersize = 3, color = i)
    end
    q
end

# ╔═╡ 812c6a38-fb6e-46d3-a6ea-86ce6459aeef
md"""
## Does the comparison detect a wrong model?

Each column after the first replaces Eq. (20) with a deliberately wrong closed form: the
opposite helix handedness, fast and slow axes swapped, and the Frenet frame confused with
the transported frame (``\tau \to 0``). Worst-case SOP error in degrees, at
`rtol = 1e-11`.
"""

# ╔═╡ 515f3f4c-4e33-4bc0-a8bb-68b4aa2b8c05
let
    rows = map(CF.BAND2024_CASES) do (c, turns)
        Jf, Δβ, τ, L, _ = CF.band2024_bifrost_jones_frenet(CF.BAND2024_R, c, turns;
            params = CF.BAND2024_PARAMS)
        e(Δβ′, τ′) = CF._spun_sop_error_deg(Jf, CF.band2024_jones_frenet(Δβ′, τ′, L))
        (1e3 * c, turns, e(Δβ, τ), e(Δβ, -τ), e(-Δβ, τ), e(Δβ, 0.0))
    end
    md_table(["c [mm]", "turns", "correct", "τ → −τ", "Δβ → −Δβ", "τ → 0"], rows)
end

# ╔═╡ 26bedf08-3e13-48a5-b5f7-52ec17064bc3
md"""
## The residual is the propagator's

The worst residual over the fixture falls as `rtol` is tightened, so it is the
propagator's, not the model's. The last column compares it with the solver's 0.25° share
of the 1° SOP requirement over the 10 238 m route, prorated by length; a ratio below 1
meets the budget.
"""

# ╔═╡ 38553619-120b-4188-a7cc-923b2d6c0d2a
let
    rows = map((1e-8, 1e-9, 1e-10, 1e-11)) do rtol
        params = CF.SolverParams(rtol = rtol, atol = rtol / 1000)
        errs = map(CF.BAND2024_CASES) do (c, turns)
            Jf, Δβ, τ, L, _ = CF.band2024_bifrost_jones_frenet(CF.BAND2024_R, c, turns;
                params)
            e = CF._spun_sop_error_deg(Jf, CF.band2024_jones_frenet(Δβ, τ, L))
            (e, e / (CF._SPUN_SOLVER_SHARE_DEG * L / CF._SPUN_ROUTE_M))
        end
        (rtol, maximum(first, errs), maximum(last, errs))
    end
    md_table(["rtol", "worst SOP error [°]", "worst error / prorated budget"], rows)
end

# ╔═╡ 2e214f11-af24-4575-9945-4410f842642d
md"""
## Paper snippet

A statement of the comparison written for publication, `snippet_helical_pol.md` in this
directory, rendered as it reads there.
"""

# ╔═╡ a5f7f866-250d-4bd6-b20b-e5ff92880018
Markdown.parse(read(joinpath(@__DIR__, "snippet_helical_pol.md"), String))

# ╔═╡ 2d4716d3-368c-4547-99c2-67ad0d1593b1
md"""
## Appendix: notebook helpers
"""

# ╔═╡ f1155625-2902-45a3-b2de-3e99bfc984ef
# `rows` under `header` as a rendered table, floats to 3 significant digits.
function md_table(header, rows)
    cell(x) = x isa AbstractFloat ? round(x; sigdigits = 3) : x
    body = [Any[cell(x) for x in row] for row in rows]
    return Markdown.MD(Markdown.Table([Any[header...], body...], fill(:r, length(header))))
end

# ╔═╡ 3d24644d-efe8-4ca2-a91f-4380f685b757
# Widen the page so the repository's 92-column source shows unwrapped.
html"<style>main { max-width: 1000px; }</style>"

# ╔═╡ Cell order:
# ╟─a9313985-7696-41e8-bd1c-334a197ea804
# ╠═6cf376f4-b89b-403b-a585-b834ce08950f
# ╟─7e417391-75e0-4d73-b5e2-8b9f76c0b5f2
# ╟─d03c962b-09a5-4ff9-bde2-5a353339f9f3
# ╟─9b2af76b-e657-4d9f-94f4-8b1d9230dc3e
# ╟─8970e6c6-7b60-48fc-aed8-9283309f4519
# ╟─73e5c739-ce04-400e-b8ea-649b42c3cc91
# ╟─6088112d-27e9-419d-ae6d-dd1281d1c723
# ╟─16f56548-6e1f-4410-bbad-e70df5a52d39
# ╟─1b737ebb-0dc2-43dc-8cb4-e3f8a7b87e17
# ╟─41c4f1b8-4f73-4f43-96a9-fdaf02d9d792
# ╠═d4f87b25-6c7e-4e3d-9d0b-d6fea4b32105
# ╟─4feaf39d-0570-4ee2-8974-0c0938dcba08
# ╠═069af97e-10d4-477e-bfe4-a98ba372caf1
# ╟─2d5b85f1-c1cb-45ba-b25f-2440a8621352
# ╠═1a17463b-8949-451e-9eb8-dcdd99e6c271
# ╠═1dced7f1-43a1-4aeb-be5c-158cc9758502
# ╠═ce3b799c-485e-4e18-adf6-d9faf99bec36
# ╟─812c6a38-fb6e-46d3-a6ea-86ce6459aeef
# ╠═515f3f4c-4e33-4bc0-a8bb-68b4aa2b8c05
# ╟─26bedf08-3e13-48a5-b5f7-52ec17064bc3
# ╠═38553619-120b-4188-a7cc-923b2d6c0d2a
# ╟─2e214f11-af24-4575-9945-4410f842642d
# ╟─a5f7f866-250d-4bd6-b20b-e5ff92880018
# ╟─2d4716d3-368c-4547-99c2-67ad0d1593b1
# ╠═f1155625-2902-45a3-b2de-3e99bfc984ef
# ╠═3d24644d-efe8-4ca2-a91f-4380f685b757
