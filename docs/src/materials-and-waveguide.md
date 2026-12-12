# [Materials and the waveguide](@id theory-materials)

The light in a fiber does not travel at the speed set by the index of any one glass. It
travels as a guided mode, whose propagation constant lies between those of the core and the
cladding and depends on the size of the core and on the wavelength. A user who wants the
phase or the delay of a fiber, its dispersion, how these drift with temperature, or whether
a fiber guides one mode at a given wavelength needs both halves of that story: the index of
each glass, and the mode that the two glasses make together. This page explains each, from
the measured data that Bifrost draws on to the equation for the mode that it solves.

## [The index of the glass](@id theory-materials-glass)

Every index in Bifrost comes from measurements on bulk glass, fitted to a Sellmeier formula,

```math
n^2(\lambda) - 1 = \sum_{i=1}^{3} \frac{S_i\,\lambda^2}{\lambda^2 - \lambda_i^2},
```

in which each term has the form of an absorption resonance at a wavelength ``\lambda_i``,
with a strength ``S_i``. In a fit, the terms need not be physical resonances: only
``\lambda_i^2`` enters, and a fitted ``\lambda_i`` may come out negative. In the fits
Bifrost uses, the terms resemble two resonances in the ultraviolet and one in the infrared,
with the guided light between them, where the index falls slowly with wavelength. The
formula is smooth in ``\lambda``, so its derivative with respect to angular frequency, which
the group delay and the dispersion need, is taken from it exactly. Each glass differs in
where its data come from, and so in the window of wavelength and temperature over which the
fit holds; [Regime of Operation](@ref regime-of-operation) lists the windows.

**Pure silica.** The strengths and the wavelengths of the resonances are each a polynomial
of fourth degree in the temperature, fitted to measurements from 30 K to 310 K and from 0.4
µm to 2.6 µm [bibkey:leviton2006a](@cite). Temperature enters the index through the
resonances themselves.

**Germania.** The index of pure germania is a Sellmeier fit at 24 °C
[bibkey:fleming1984a](@cite). The change of that index with temperature is added to it as
the integral of the measured thermo-optic coefficient,

```math
n(\lambda, T) = n(\lambda, T_0)
+ \int_{T_0}^{T} \frac{dn}{dT'}\,dT', \qquad
\frac{dn}{dT} = c_3 T^3 - c_2 T^2 + c_1 T ,
```

with ``T_0 = 297.15`` K, ``c_3 = 6.2153\times10^{-13}`` K⁻⁴, ``c_2 = 5.3387\times10^{-10}``
K⁻³, and ``c_1 = 1.6554\times10^{-7}`` K⁻². This is the fit for bulk germania that
[bibkey:rego2024a](@cite) gives in the legend of Fig. 6, estimated over 200 K to 300 K from
Bragg gratings in germania-doped fiber through a model in which the coefficients of silica
and germania add in proportion to the doping; it gives ``1.83\times10^{-5}`` K⁻¹ at 293 K,
the paper's own value. The thermo-optic shift is the same at every wavelength.

**Silica doped with germania.** A core glass is mostly silica, with a few percent of
germania. Its index is taken as linear in the molar fraction ``x`` of germania between the
two pure glasses,

```math
n = (1 - x)\,n_{\mathrm{SiO_2}} + x\,n_{\mathrm{GeO_2}},
```

at the same wavelength and temperature. Measured indices are nearly linear in composition
([bibkey:huang1978a](@cite), Sec. 4); [bibkey:fleming1984a](@cite) mixes the Sellmeier
coefficients instead, and finds that a linear relation fits the data as well up to 15 mol%
(Fig. 4). Bifrost applies the mixing up to ``x = 0.05``, its own choice and not a published
limit, which [Regime of Operation](@ref regime-of-operation) states.

**Silica doped with fluorine.** Fluorine lowers the index of silica, and serves for a
cladding below a core of pure silica. Its index is that of pure silica at the same
wavelength and temperature plus a step ``\Delta n_F(w, \lambda)`` that depends on the weight
fraction ``w`` of fluorine. The step comes from Sellmeier fits to bulk glass with 0, 1, and
2 percent of fluorine by weight, at 20 °C, each fit three pairs of a strength ``S_i`` and a
wavelength ``\lambda_i`` in micrometers ([bibkey:fleming1983a](@cite), Table II). At 1 and 2
percent, the step is the index of that fit less the index of the table's silica fit, which
comes from an earlier measurement of a quenched sample; between them, it is the quadratic in
``w`` that passes through those values and through zero at ``w = 0``. The measurements were
made near 25 °C and corrected to 20 °C with the temperature coefficients of silica, so
Bifrost holds the step at its value at 20 °C, and only the silica part changes with
temperature, over a window of 20 °C to 30 °C. Bifrost takes the composition as a molar
fraction of fluorine, the number of fluorine atoms over the number of fluorine and silicon
atoms, which a weight fraction converts to through the formula of the glass,
``\mathrm{SiO}_{2-y/2}\mathrm{F}_y`` with ``y`` fluorine atoms per silicon.

The stress mechanisms of [Birefringence mechanisms](@ref theory-birefringence) and the
draw-stress shift below also need the mechanical constants of each glass. For silica,
germania, and their mixtures, the thermal expansion, the photoelastic constants, the Poisson
ratio, the Young's modulus, and the softening temperature are held fixed with temperature,
and mixed linearly in the molar fraction between the pure glasses. The Poisson ratios,
photoelastic constants, and Young's moduli are those of [bibkey:dianov2005a](@cite), Table
I, and the thermal expansion coefficients and their linear mix those of
[bibkey:napiorkowski2023a](@cite), Eq. 9. Silica softens at 1100 °C
([bibkey:urbanczyk2001a](@cite), Sec. 4; [bibkey:gupta2006a](@cite), Sec. 4). The softening
temperature given to the germania end member, 100 °C, is not that of germania glass, whose
glass transition lies at 513 °C to 650 °C ([bibkey:dianov2005a](@cite), Table I); it is the
value that makes the linear mix with silica fall 10 °C per mol% of germania, the rate those
two works measure below 25 mol%, and so it has meaning only in that mix. For silica doped
with fluorine, the Poisson ratio and the Young's modulus follow measurements on doped silica
[bibkey:wei2003a](@cite), and the thermal expansion and the photoelastic constants are not
modeled, so a fluorine-doped glass gives no stress birefringence and no draw-stress shift;
[Regime of Operation](@ref regime-of-operation) lists what Bifrost refuses in consequence.

## [The single-mode step-index fiber](@id theory-materials-waveguide)

The index profile of a step-index fiber is ``n_{\mathrm{co}}`` in a core of radius ``a`` and
``n_{\mathrm{cl}}`` around it. Where the two differ by much less than 1, the condition of
weak guidance, the transverse field ``\psi`` of a guided mode obeys the scalar wave equation

```math
\nabla_\perp^2\psi + \bigl(k_0^2 n^2 - \beta^2\bigr)\psi = 0 ,
```

with ``k_0 = 2\pi/\lambda`` the vacuum wavenumber, ``n`` the index at each point, and
``\beta`` the propagation constant. The fundamental mode, LP₀₁, is round, and with ``r`` the
distance from the axis its field is

```math
\psi(r) = \begin{cases}
J_0(U r/a)/J_0(U), & r \le a, \\
K_0(W r/a)/K_0(W), & r \ge a,
\end{cases}
\qquad
U = a\sqrt{k_0^2 n_{\mathrm{co}}^2 - \beta^2}, \quad
W = a\sqrt{\beta^2 - k_0^2 n_{\mathrm{cl}}^2},
```

the Bessel function ``J_0`` that is finite on the axis inside the core, and the modified
Bessel function ``K_0`` that decays outside it. ``U`` is called the core parameter and ``W``
the cladding parameter, and the two are tied by the normalized frequency,

```math
U^2 + W^2 = V^2, \qquad V = k_0 a\sqrt{n_{\mathrm{co}}^2 - n_{\mathrm{cl}}^2}.
```

The field is continuous at ``r = a`` by construction. Its slope must be too, since the wave
equation is of second order and the index has only a finite step. With ``J_0' = -J_1`` and
``K_0' = -K_1``, the slopes on the two sides are ``-(U/a)J_1(U)/J_0(U)`` and
``-(W/a)K_1(W)/K_0(W)``, and equating them gives the equation that fixes ``U``,

```math
U\,\frac{J_1(U)}{J_0(U)} = W\,\frac{K_1(W)}{K_0(W)},
```

and with it the propagation constant and the effective index of the mode,

```math
\beta^2 = k_0^2 n_{\mathrm{co}}^2 - \frac{U^2}{a^2},
\qquad n_{\mathrm{eff}} = \frac{\beta}{k_0}.
```

Bifrost solves this equation for ``U`` by Newton's method, starting from the closed-form
approximation of [bibkey:gloge1971a](@cite), and takes its derivative with respect to ``V``,
which the group index and the dispersion need, from the same equation. The solution holds
over ``1.0 \le V \le 2.5``, the range over which its convergence was measured, and a
calculation that needs the eigenvalue stops with an error outside it; one that does not,
such as the delay of a round core that is only bent or twisted, returns a value at any
``V``, as [Regime of Operation](@ref regime-of-operation) states. The top of that range lies
just past the single-mode limit below, where the fundamental mode still exists but is no
longer alone.

The fiber guides only this mode below ``V = 2.405``. A mode is cut off where ``W \to 0``, as
its field stops decaying in the cladding. The LP₀₁ mode has no cut-off. The next mode, LP₁₁,
has the field ``J_1(Ur/a)\cos\phi`` in the core and ``K_1(Wr/a)\cos\phi`` outside, around
the azimuth ``\phi``, and matching its value and slope at ``r = a`` in the same way gives
``U\,J_0(U)/J_1(U) = -W\,K_0(W)/K_1(W)``. For a guided mode, ``W > 0``, so the right side is
negative, and the left side is negative only where ``J_0(U)`` has changed sign, for ``U``
above 2.405, the first zero of ``J_0``. Since ``U < V``, LP₁₁ is guided only for
``V > 2.405``, and it is cut off at ``V = 2.405``. The modes after it are cut off at higher
``V``. [Regime of Operation](@ref regime-of-operation) states the single-mode condition and
that Bifrost reports it rather than enforcing it.

### How the mode weighs a change of the core

The stress frozen in as the fiber is drawn changes the index of the core and not of the
cladding, and this subsection finds how much of that change the mode feels. A change of the
index of the core alone, ``\delta n_{\mathrm{co}}``, moves the effective index by less,
because only part of the mode is in the core. Multiplying the wave equation by ``\psi`` and
integrating over the cross section, the change of ``\beta^2`` to first order in a change
``\delta(n^2)`` of the profile is
``\delta(\beta^2) = k_0^2\int\delta(n^2)\,\psi^2\,dA \big/ \int\psi^2\,dA``, since the terms
with the change of ``\psi`` cancel. In the core,
``\delta(n^2) = 2n_{\mathrm{co}}\,\delta n_{\mathrm{co}}``, and
``\delta(\beta^2) = 2k_0^2 n_{\mathrm{eff}}\,\delta n_{\mathrm{eff}}``, so

```math
\delta n_{\mathrm{eff}} = \frac{n_{\mathrm{co}}}{n_{\mathrm{eff}}}\,\Gamma\,\delta n_{\mathrm{co}},
\qquad
\Gamma = \frac{\int_0^a \psi^2\, r\,dr}{\int_0^\infty \psi^2\, r\,dr}
= 1 - \frac{U^2}{V^2}\left(1 - \frac{K_0(W)^2}{K_1(W)^2}\right),
```

where ``\Gamma`` is the fraction of the power of the mode that travels in the core. The
integrals of the squares of the Bessel functions are
``\int_0^1 J_0(Us)^2 s\,ds = \tfrac12\bigl(J_0(U)^2 + J_1(U)^2\bigr)`` and
``\int_1^\infty K_0(Ws)^2 s\,ds = \tfrac12\bigl(K_1(W)^2 - K_0(W)^2\bigr)``; dividing by
``J_0(U)^2`` and ``K_0(W)^2``, and replacing ``J_1(U)/J_0(U)`` with ``(W/U)K_1(W)/K_0(W)``
by the eigenvalue equation, gives the closed form on the right. The check below confirms it
against the integral at one operating point.

Bifrost uses this weight for the stress frozen into the fiber as it is drawn. Bifrost takes
the core and the cladding to solidify together at the softening temperature ``T_S`` of the
core glass, and to contract by different amounts as they cool, which leaves the core under a
uniform stress and changes its index by

```math
\delta n_{\mathrm{co}} = -\frac{n_{\mathrm{co}}^3}{4}
\left[\frac{(1 + \nu)(1 - 2\nu)}{1 - \nu}\,(p_{11} + p_{12})
+ 2\bigl(p_{12} - \nu\,(p_{11} + p_{12})\bigr)\right]
(\alpha_{\mathrm{co}} - \alpha_{\mathrm{cl}})\,(T_S - T),
```

the first term from the stress across the fiber and the second from the stress along it,
with the photoelastic constants ``p_{11}`` and ``p_{12}``, the Poisson ratio ``\nu`` of the
core glass, and the thermal expansion coefficients ``\alpha`` of the two glasses. This is
the stress-optic shift of [bibkey:scherer1980a](@cite), Eq. 1, averaged over the two
transverse polarizations, under the stresses of his Eqs. 2–4 for a uniform core in an
infinite cladding, with the core's Young's modulus and Poisson ratio taken for both glasses.
A finite cladding changes the stress along it at order ``(a/R_{\mathrm{cl}})^2``
([bibkey:scherer1980b](@cite), Eq. 15), with ``R_{\mathrm{cl}}`` the radius of the cladding,
and a cladding that sets before the core would hold the still fluid core under a hydrostatic
stress ([bibkey:scherer1980b](@cite), Eq. 13), which this leaves out. In that solution, the
transverse stress in the cladding has zero trace and the stress along the cladding is
neglected, so in the cladding the two transverse indices change in opposite senses, and
averaged around the fiber they do not shift the mode. The core's change alone, weighted by
``\Gamma``, then shifts the index of both polarizations alike. That shift belongs to the
common phase, which [Observables](@ref theory-observables) discusses; the check below prints
it for [`SMF28`](@ref). The photoelastic constants are taken as independent of wavelength,
so the shift's dispersion comes only from ``n_{\mathrm{co}}^3``, ``n_{\mathrm{eff}}``, and
``\Gamma``.

## A check against Bifrost

The index models of the doped glasses and the mode equation above are what Bifrost
evaluates, and the build of this page checks them against the public API at a wavelength and
temperature chosen with no round value; the Sellmeier fits of the pure glasses themselves
are taken from Bifrost. The glasses come first.

```@example materials
using Bifrost

λ = 1441.9e-9      # m
T_K = 263.7        # K
x = 0.0317         # molar fraction of germania
n_doped = refractive_index(SilicaGermaniaGlass(x), λ, T_K)
n_mixed = (1 - x) * refractive_index(SiO2(), λ, T_K) + x * refractive_index(GeO2(), λ, T_K)
abs(n_doped - n_mixed) < 1e-12 || error("germania mixing departs") # hide

T0_K = 297.15      # K
c3, c2, c1 = 6.2153e-13, 5.3387e-10, 1.6554e-7       # 1/K^4, 1/K^3, 1/K^2
P(T) = c3 / 4 * T^4 - c2 / 3 * T^3 + c1 / 2 * T^2
Δn_thermal = refractive_index(GeO2(), λ, T_K) - refractive_index(GeO2(), λ, T0_K)
abs(Δn_thermal - (P(T_K) - P(T0_K))) < 1e-12 || error("thermo-optic shift departs") # hide

(n_doped - n_mixed, Δn_thermal - (P(T_K) - P(T0_K)))
```

The step of fluorine, at a weight fraction of 0.0137, follows from the three fits of Table
II, with wavelengths in micrometers as there.

```@example materials
sellmeier(terms, λ_um) = sqrt(1 + sum(S * λ_um^2 / (λ_um^2 - λi^2) for (S, λi) in terms))
fit_0 = ((0.69681, 0.06853), (0.40817, 0.11612), (0.89493, 9.9140))
fit_1 = ((0.69325, 0.06724), (0.39720, 0.11714), (0.86008, 9.7761))
fit_2 = ((0.67744, 0.06135), (0.40101, 0.12030), (0.87193, 9.8563))
w, w1, w2 = 0.0137, 0.01, 0.02
λ_um = λ * 1e6
Δn_F = w * (w2 - w) / (w1 * (w2 - w1)) * (sellmeier(fit_1, λ_um) - sellmeier(fit_0, λ_um)) +
       w * (w - w1) / (w2 * (w2 - w1)) * (sellmeier(fit_2, λ_um) - sellmeier(fit_0, λ_um))

T_F_K = 298.4      # K, inside the window of the fluorine data
glass = SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(w))
Δn_bifrost = refractive_index(glass, λ, T_F_K) - refractive_index(SiO2(), λ, T_F_K)
abs(Δn_bifrost - Δn_F) < 1e-12 || error("fluorine step departs") # hide
(Δn_F, Δn_bifrost - Δn_F)
```

The mode of `SMF28()` next. The Bessel functions are computed from their integral
representations by the trapezoid rule, which converges exponentially for these smooth,
periodic or decaying integrands, and the eigenvalue equation is solved by bisection, so
nothing here shares code with Bifrost's solution.

```@example materials
cross_section = SMF28()
n_co = n_core(cross_section, λ, T_K)
n_cl = n_cladding(cross_section, λ, T_K)
a = cross_section.core_diameter_m / 2                            # m
k0 = 2π / λ                                                      # rad/m
V = k0 * a * sqrt(n_co^2 - n_cl^2)

function besselj_trapezoid(n, z)
    N = 400
    h = π / N
    f(t) = cos(n * t - z * sin(t))
    return h * (f(0.0) / 2 + sum(f(i * h) for i in 1:N-1) + f(π) / 2) / π
end
function besselk_trapezoid(n, z)
    N = 4000
    h = 12.0 / N
    f(t) = exp(-z * cosh(t)) * cosh(n * t)
    return h * (f(0.0) / 2 + sum(f(i * h) for i in 1:N-1) + f(12.0) / 2)
end
mismatch(U) = U * besselj_trapezoid(1, U) / besselj_trapezoid(0, U) -
              sqrt(V^2 - U^2) * besselk_trapezoid(1, sqrt(V^2 - U^2)) /
              besselk_trapezoid(0, sqrt(V^2 - U^2))
U = let lo = 0.5, hi = V - 1e-9
    for _ in 1:200
        mid = (lo + hi) / 2
        mismatch(lo) * mismatch(mid) <= 0 ? (hi = mid) : (lo = mid)
    end
    (lo + hi) / 2
end
W = sqrt(V^2 - U^2)
abs(mismatch(U)) < 1e-10 || error("the root does not solve the eigenvalue equation") # hide
1.0 <= V < 2.405 || error("the example fiber is not single-mode") # hide
n_eff = sqrt(n_co^2 - (U / (k0 * a))^2)
abs(n_phase_eff(cross_section, λ, T_K) - n_eff) < 1e-12 || error("the LP01 index departs") # hide
(V, U, n_eff, n_phase_eff(cross_section, λ, T_K) - n_eff)
```

The power fraction ``\Gamma``, from its closed form and from integrating the mode, and the
shift of the draw, follow.

```@example materials
Γ = 1 - (U / V)^2 * (1 - (besselk_trapezoid(0, W) / besselk_trapezoid(1, W))^2)
M = 4000
core = sum(besselj_trapezoid(0, U * (i - 0.5) / M)^2 * (i - 0.5) / M for i in 1:M) / M
cladding = sum((besselk_trapezoid(0, W * (1 + (i - 0.5) * 30 / 40000)) *
                besselj_trapezoid(0, U) / besselk_trapezoid(0, W))^2 *
               (1 + (i - 0.5) * 30 / 40000) for i in 1:40000) * 30 / 40000
abs(Γ / (core / (core + cladding)) - 1) < 1e-6 || error("power fraction departs") # hide

p11, p12 = photoelastic_constants(cross_section.core_material, T_K)
ν = poisson_ratio(cross_section.core_material, T_K)
Δα = cte(cross_section.core_material, T_K) - cte(cross_section.cladding_material, T_K)
T_S = softening_temperature(cross_section.core_material, T_K)          # K
δn_co = -n_co^3 / 4 * ((1 + ν) * (1 - 2ν) / (1 - ν) * (p11 + p12) +
                       2 * (p12 - ν * (p11 + p12))) * Δα * (T_S - T_K)
δn_eff = n_co / n_eff * Γ * δn_co
abs(n_shift_stress_thermal(cross_section, λ, T_K) / δn_eff - 1) < 1e-9 || error("the draw-stress shift departs") # hide
(Γ, core / (core + cladding), δn_eff, n_shift_stress_thermal(cross_section, λ, T_K))
```

The tolerances of the index comparisons, ``10^{-12}`` in the index, are arbitrary, dominated
by rounding, since each side evaluates the same formula. The power fraction is compared to
``10^{-6}`` relative, set by the midpoint rule over 4000 and 40000 cells that integrates the
mode, whose error was about ``5\times10^{-8}``. The draw-stress shift is compared to
``10^{-9}`` relative, an arbitrary margin above rounding, since it passes through
``n_{\mathrm{eff}}`` and ``\Gamma``.
