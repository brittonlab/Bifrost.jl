# [Birefringence mechanisms](@id theory-birefringence)

A fiber with a perfectly round core, laid straight and free of stress, has no birefringence:
its two polarizations travel alike. Every real fiber departs from that, and the departures
that matter depend on how the fiber is used. A coil or a paddle bends it, a drum or a
tensioned span pulls it, a cable twists it, and the draw leaves its core a little out of
round. This page explains, for each of these mechanisms, what causes the birefringence, how
it scales with what a user controls, which axis it acts on, and its sign; it derives the
bend term in full, and for the others gives the cause and cites the result. Knowing the
scalings is what lets a user judge which mechanism dominates a given fiber, and which inputs
are worth making uncertain.

Each mechanism is either a linear birefringence
``\Delta\beta = \beta(\varphi) - \beta(\varphi + \pi/2)``, the difference between the
propagation constants of the linear polarizations along an axis at angle ``\varphi`` and at
right angles to it, or a circular birefringence
``\Delta\beta_c = \beta_{\mathrm{LC}} - \beta_{\mathrm{RC}}``, the difference between the
propagation constants of the left and the right circular polarizations. Both are in radians
per meter. A positive ``\Delta\beta`` makes the axis at ``\varphi`` slow. Their definitions
and signs, and the generator that each contributes to the equation for the Jones matrix, are
stated under [Signs of birefringence](@ref) on the Conventions page. The axes are measured
in the transverse frame that [The transverse frame](frame-and-gauge.md) describes, and the
generators of all the mechanisms add.

Each formula below is written with the same symbols: ``k_0 = 2\pi/\lambda`` is the vacuum
wavenumber in radians per meter, ``c`` the speed of light, ``n`` the index of the core
glass, ``p_{11}`` and ``p_{12}`` its photoelastic constants, ``\nu`` its Poisson ratio,
``E`` its Young's modulus in pascals, ``r`` the radius of the cladding and ``a`` that of the
core in meters, ``T`` the temperature of the fiber in kelvins, and ``\kappa = 1/R`` the
curvature, in inverse meters, of a bend of radius ``R``.

## Stress and the index of the glass

Bending, tension, and the stress frozen in around the core act through the stress in the
glass, so we first find how a strain splits the index of the glass for the two
polarizations. Twist acts through a shear, and is treated on its own below. In an isotropic
glass, a strain with principal components ``\epsilon_x``, ``\epsilon_y``, and ``\epsilon_z``
changes the index seen by light polarized along ``x`` and ``y`` by
[bibkey:ulrich1980a](@cite)

```math
\delta n_x = -\frac{n^3}{2}\left(p_{11}\epsilon_x + p_{12}\epsilon_y + p_{12}\epsilon_z\right),
\qquad
\delta n_y = -\frac{n^3}{2}\left(p_{12}\epsilon_x + p_{11}\epsilon_y + p_{12}\epsilon_z\right).
```

The strain along the fiber shifts both alike, and only the difference of the transverse
strains splits them:

```math
\delta n_x - \delta n_y = -\frac{n^3}{2}\,(p_{11} - p_{12})\,(\epsilon_x - \epsilon_y),
\qquad
\epsilon_x - \epsilon_y = \frac{1 + \nu}{E}\,(\sigma_x - \sigma_y),
```

where the second relation is Hooke's law for the stresses ``\sigma_x`` and ``\sigma_y``. For
fused silica, ``p_{11} - p_{12} \approx -0.15`` [bibkey:ulrich1980a](@cite). A compression
along ``x`` makes ``\sigma_x - \sigma_y`` negative, and then ``\delta n_x - \delta n_y`` is
negative too: the polarization along the more compressed direction is the faster one.

## [Bending](@id birefringence-bending)

A bent fiber is stretched on the outside of the bend and compressed on the inside: the
stress along the fiber is ``\sigma_z = \kappa E x``, with ``x`` measured from the axis of
the fiber toward the outside of the bend. That stress is odd in ``x``, while the guided mode
is even, so it changes no polarization's index at first order in the curvature. The
birefringence comes instead from a second-order effect. Each layer of the fiber is curved,
so the stress along it presses on the layers inside it with a force per volume
``\kappa\sigma_z``, and in equilibrium

```math
\frac{d\sigma_x}{dx} = \kappa\,\sigma_z = \kappa^2 E x ,
\qquad
\sigma_x(x) = \frac{\kappa^2 E}{2}\left(x^2 - r^2\right),
```

with the surface of the fiber, at ``x = \pm r``, free of stress
([bibkey:ulrich1980a](@cite), Eqs. 1–3). The fiber is compressed across its axis in the
plane of the bend, ``\sigma_x(0) = -\kappa^2 E r^2/2``. Taking ``\sigma_y = 0``, which the
full solution of the elastic problem confirms gives the same result on the axis
([bibkey:ulrich1980a](@cite), Appendix), the stress at the core splits the propagation
constants by ``\Delta\beta_b = k_0(\delta n_x - \delta n_y)``:

```math
\Delta\beta_b = \frac{k_0 n^3}{4}\,(p_{11} - p_{12})\,(1 + \nu)\,r^2\kappa^2
```

([bibkey:ulrich1980a](@cite), Eq. 4). Its axis ``\varphi`` is the direction of the
curvature, toward the center of the bend. It is negative for silica, and a negative
``\Delta\beta`` makes the axis at ``\varphi`` the fast one: the polarization in the plane of
the bend is fast and the one normal to it is slow. Its size is set by the radius of the
cladding, not by that of the core, so it holds for any core diameter and index profile; the
index and the elastic constants in it are those of the core glass. The derivation keeps only
the lowest order in ``\kappa r``, so it holds for a bend radius much larger than the
cladding radius, as [Regime of Operation](@ref regime-of-operation) states.

## Tension on a bend

A fiber pulled with a tension ``F`` along a curve is pressed toward the center of the curve
with a force ``F\kappa`` per unit length, which adds a compression across the fiber in the
plane of the bend. By the relation between stress and index above, that compression adds a
birefringence of the sign of the bend term. With ``E`` the Young's modulus of the core
glass, it is

```math
\Delta\beta_t = \frac{k_0 n^3}{2}\,(p_{11} - p_{12})\,(1 + \nu)\,
\frac{2 - 3\nu}{1 - \nu}\; r\kappa\;\frac{F}{\pi r^2 E}
```

([bibkey:rashleigh1980a](@cite), Eq. 6), with the strain along the fiber taken as the mean
stress ``F/(\pi r^2)`` over the core glass's modulus, as their Eq. 1 converts the stress
with the glass's own modulus. Their Eq. 7 and the text after it put the fast axis along the
radius of curvature. The tension term acts on the axis of the bend and reinforces the bend
term. Being linear in the curvature, it vanishes on a straight fiber, however hard the fiber
is pulled.

## [Core ellipticity](@id birefringence-ellipticity)

A core that is slightly elliptical guides light polarized along its major axis a little more
strongly than light polarized along its minor axis, because the boundary of the core lies
farther from the axis in that direction. For a core whose major and minor axes have the
ratio ``\eta \ge 1``, with the eccentricity ``e^2 = 1 - 1/\eta^2``, the birefringence to
second order in ``e`` is

```math
\Delta\beta_e = \frac{e^2}{a}\,(2\Delta)^{3/2}\,
\frac{4}{V^3}\,\frac{(\ln V)^3}{1 + \ln V},
\qquad
2\Delta = 1 - \frac{n_{\mathrm{cl}}^2}{n^2},
```

where ``n_{\mathrm{cl}}`` is the index of the cladding glass and
``V = k_0 a\sqrt{n^2 - n_{\mathrm{cl}}^2}`` is the normalized frequency
([bibkey:banner2026a](@cite), Eqs. 6 and 7, written there for the opposite order of the two
axes). Its axis is the major axis of the core, and it is positive, so the major axis is
slow. Through ``\Delta`` and ``V``, it depends on the index step and the wavelength. The
expansion was derived for ``e^2 \ll 1`` and ``V > 1``, and Bifrost evaluates it at any
``V``; [Regime of Operation](@ref regime-of-operation) states the condition on the shape.
The radius ``a`` here is the nominal radius of the core; the source writes the formula with
the radius of the circle of the same area, which differs from it at order ``e^2``.

## Thermal stress around an elliptical core

The core and the cladding are drawn hot and solidify together at the softening temperature
``T_S`` of the core glass. Below it, the two glasses contract by different amounts, because
their thermal expansion coefficients ``\alpha_{\mathrm{co}}`` and ``\alpha_{\mathrm{cl}}``
differ, and the core is left under a stress proportional to
``(\alpha_{\mathrm{cl}} - \alpha_{\mathrm{co}})(T_S - T)``. Around a round core that stress
is the same in every transverse direction and shifts both polarizations alike. Around an
elliptical core it is not, and it adds a birefringence on the axes of the ellipse,

```math
\Delta\beta_s = k_0\,\frac{n}{n_{\mathrm{eff}}}\,q_B\,\frac{n^3}{2}\,(p_{11} - p_{12})\,
\frac{1 + \nu}{1 - \nu}\,(\alpha_{\mathrm{cl}} - \alpha_{\mathrm{co}})\,(T_S - T)\,
\frac{\eta - 1}{\eta + 1}
```

where ``n_{\mathrm{eff}}`` is the effective index of the guided mode and ``q_B`` weighs the
stress by how the mode samples it,

```math
q_B = 1 - \frac{U^2}{V^2} + \frac{\ln V}{1 + \ln V}\,\frac{U^2}{V^2}\,
\frac{K_0(W)^2}{K_1(W)^2},
```

with ``U`` the transverse wavenumber of the guided mode in the core times the core radius,
``W = \sqrt{V^2 - U^2}``, and ``K_0`` and ``K_1`` the modified Bessel functions of
[Materials and the waveguide](@ref theory-materials). The weight holds to second order in
the eccentricity of the core, for a weakly guiding fiber in an infinite cladding. (TODO:
cite a published derivation of the weight q_B, or derive it on this page.) Its first term,
``1 - U^2/V^2``, is the weight for the mode of a round core, which samples only the stress
in the core; the second counts the stress in the cladding around the core, so ``q_B`` lies
between ``1 - U^2/V^2`` and the fraction of the mode's power in the core. The factor
``(1 + \nu)/(1 - \nu)`` is that of an elliptical inclusion in an infinite cladding, strained
in a plane, with the two glasses sharing one Young's modulus and one Poisson ratio
([bibkey:sakai1982a](@cite), Eqs. 4 and 29): the core's axial stress
([bibkey:sakai1982a](@cite), Eq. 3) adds
``\nu(\alpha_{\mathrm{co}} - \alpha_{\mathrm{cl}})(T_S - T)`` to its free transverse strain,
so the transverse stresses of the elliptical inclusion ([bibkey:jaswon1961a](@cite), Eq. 14)
carry ``1/(1 - \nu)``, and the conversion from stress to index supplies ``1 + \nu``.
[bibkey:banner2026a](@cite), Eq. 8, writes ``1/(1 - \nu^2)`` instead. The same stresses
leave a germania-doped core in more tension along its major axis, which therefore is slow;
that sign is derived, and no measurement that identifies the slow axis is known. For a core
doped with germania, ``\alpha_{\mathrm{co}} > \alpha_{\mathrm{cl}}``, so the term is
positive and adds to the ellipticity of the core, the major axis being slow for both. Being
proportional to ``T_S - T``, it falls as the fiber warms. Bifrost adds it to
``\Delta\beta_e`` and places the sum on the major axis of the core.

The axes of the core turn with the core. Where the fiber is spun as it is drawn, or twisted
after, the axis angle of these two terms is the angle of the major axis at the start plus
the angle through which the core has turned since, as
[The transverse frame](frame-and-gauge.md) derives.

## Twist

Twisting a fiber turns its cross sections relative to one another, a shear strain that grows
with the distance from the axis. Through the photoelastic constant
``p_{44} = (p_{11} - p_{12})/2`` of an isotropic glass, that shear couples the transverse
field of each polarization to the field along the fiber, which is a quarter period out of
phase with it, and the coupling is a circular birefringence. For a twist rate ``\tau``,
positive for a right-handed twist,

```math
\Delta\beta_c = \frac{n^2}{2}\,(p_{11} - p_{12})\,\tau
```

for a weakly guiding fiber of any index profile. It is the optical activity that
[bibkey:ulrich1979a](@cite) derives (Eqs. 11 and 19) and measures, of the same size and with
that work's activity, counted positive in the opposite sense, equal to ``-\Delta\beta_c``.
[bibkey:banner2026a](@cite), Eq. 11, prints the opposite sign. Bifrost's ``\Delta\beta_c``
is negative for a right-handed twist, so the plane of a linear polarization turns in the
sense of the twist, at the rate ``\lvert\Delta\beta_c\rvert/2``. With the values for fused
silica above and ``n \approx 1.46``, that is about 0.08 times the twist rate, far less than
the turn of the cross sections themselves. Doping may change ``p_{44}``. The twist also
turns the axes of the core with the cross sections, and that geometric rotation is carried
by the axis angle of the core's terms, not by ``\Delta\beta_c``.

## Shifts common to both polarizations

The same causes that split the two polarizations also shift both of them alike. These shifts
are not birefringence and leave the Jones matrix unchanged, but they move the common phase
that [Observables](@ref theory-observables) discusses, so a reader who follows the phase of
a fiber as it is coiled or pulled needs them too. A uniform tension strains the whole cross
section by ``\epsilon_z = F/(\pi r^2 \bar E)``, with ``\bar E`` the Young's modulus of the
cross section averaged over its area, and ``\epsilon_x = \epsilon_y = -\nu\epsilon_z``, so
the first relation of this page gives

```math
\delta n_t = -\frac{n^3}{2}\left[p_{12} - \nu\,(p_{11} + p_{12})\right]\epsilon_z ,
```

whether or not the fiber is bent. A bend tilts the index profile across the fiber, to
``n(x)\,(1 + x/R_{\mathrm{eff}})``, with the effective bend radius
``R_{\mathrm{eff}} = R/(1 + k_e)`` and
``k_e = -(n^2/2)\left[p_{12} - \nu\,(p_{11} + p_{12})\right]``, which combines the geometry
of the bend with its stress ([bibkey:kiiveri2022a](@cite), Eqs. 7, 14, and 18). The tilt is
odd in ``x``, so it shifts the propagation constant of the guided mode only at second order,
by pushing the mode toward the outside of the bend, and the shift grows as the square of the
curvature. The frozen stress of the draw shifts both polarizations too, and
[Materials and the waveguide](@ref theory-materials) discusses the index of the guided mode
it shifts.

## Frequency derivatives

The DGD of a fiber is set by how its birefringence changes with frequency, not by the
birefringence itself, so it needs the derivative of each term with respect to the angular
frequency ``\omega``. Each formula above depends on frequency through ``k_0 = \omega/c``,
through the indices of the glasses, and, for the core's terms, through ``V``. The bend and
the tension terms, for example, are proportional to ``k_0 n^3``, so

```math
\partial_\omega\Delta\beta_{b,t}
= \frac{\Delta\beta_{b,t}}{k_0 n^3}\left(\frac{n^3}{c} + 3k_0 n^2\,\partial_\omega n\right),
```

and the twist term is proportional to ``n^2``, so
``\partial_\omega\Delta\beta_c = n\,(p_{11} - p_{12})\,\tau\,\partial_\omega n``. The
photoelastic constants, the Poisson ratio, and the moduli are held fixed, independent of
temperature and of frequency. The derivatives of the core's two terms follow from the chain
rule in the same way, through ``V`` as well, and are not written out here.

## A check against Bifrost

The formulas above for the bend, the tension, the twist, and the shape of the core are the
ones Bifrost evaluates, and the checks below show it; the thermal stress term is not checked
here. Each check computes a mechanism from its formula, with the material constants that
Bifrost reports for `SMF28()`, and compares it with Bifrost, at values with no round number
or special angle that could hide a disagreement. A bend of 17.3 mm radius through 2.3 rad,
under a tension of 1.7 N, is uniform in the transverse frame, so its DGD is its length times
``\lvert\partial_\omega(\Delta\beta_b + \Delta\beta_t)\rvert``. The tension stretches the
fiber, so the curvature is taken from the length after stretching.

```@example mechanisms
using Bifrost

λ = 1573.3e-9      # m
T_K = 263.4        # K
cross_section = SMF28()
n = n_core(cross_section, λ, T_K)
n_dω = n_core_dω(cross_section, λ, T_K)                          # s
p11, p12 = photoelastic_constants(cross_section.core_material, T_K)
ν = poisson_ratio(cross_section.core_material, T_K)
E = youngs_modulus(cross_section.core_material, T_K)             # Pa
r = cross_section.cladding_diameter_m / 2                        # m
k0 = 2π / λ                                                      # rad/m
c = u.c                                                          # m/s

R = 0.0173         # m
θ = 2.3            # rad
F = 1.7            # N
path = PathModel()
bend!(path; radius = R, angle = θ, meta = [MetaAdd(:tension, F)])
model = FiberModel(path; cross_section = cross_section, T_ref_K = T_K)
fiber = solve(model)
L = arc_length(fiber.path)                                       # m
κ = θ / L                                                        # 1/m

Δβ_b = k0 * n^3 / 4 * (p11 - p12) * (1 + ν) * r^2 * κ^2
Δβ_t = k0 * n^3 / 2 * (p11 - p12) * (1 + ν) * (2 - 3ν) / (1 - ν) * r * κ *
       F / (π * r^2 * E)
Δβ_dω = (Δβ_b + Δβ_t) / (k0 * n^3) * (n^3 / c + 3 * k0 * n^2 * n_dω)   # s/m

problem = PropagationProblem(fiber, λ; quantities = (:dgd,))
solution = solve(problem)
(solution.dgd, L * abs(Δβ_dω))                                   # s
```

```@example mechanisms
abs(solution.dgd / (L * abs(Δβ_dω)) - 1) < 1e-12 || error("bend DGD departs") # hide
solution.dgd / (L * abs(Δβ_dω)) - 1
```

A straight fiber with a round core, twisted at 7.9 rad/m over 2.9 m, has only the circular
term:

```@example mechanisms
τ = 7.9            # rad/m
L = 2.9            # m
path = PathModel()
straight!(path; length = L, twist = τ)
model = FiberModel(path; cross_section = cross_section, T_ref_K = T_K)
fiber = solve(model)
problem = PropagationProblem(fiber, λ; quantities = (:dgd,))
solution = solve(problem)
Δβc_dω = n * (p11 - p12) * τ * n_dω                              # s/m
abs(solution.dgd / (L * abs(Δβc_dω)) - 1) < 1e-12 || error("twist DGD departs") # hide
(solution.dgd, L * abs(Δβc_dω), solution.dgd / (L * abs(Δβc_dω)) - 1)
```

The birefringence of a core with an axis ratio of 1.023 follows from its shape alone. This
comparison, unlike the two before it, involves no propagation, and shows only that the
formula above is the one Bifrost evaluates:

```@example mechanisms
η = 1.023
elliptical = SMF28(ellipticity_axis_ratio = η)
n_cl = n_cladding(elliptical, λ, T_K)
a = elliptical.core_diameter_m / 2                               # m
V = k0 * a * sqrt(n^2 - n_cl^2)
e² = 1 - 1 / η^2
Δβ_e = e² / a * (1 - n_cl^2 / n^2)^(3 / 2) * 4 / V^3 * log(V)^3 / (1 + log(V))   # rad/m
Δβ_e_bifrost = birefringence_core_noncircularity(elliptical, λ, T_K)
abs(Δβ_e_bifrost / Δβ_e - 1) < 1e-12 || error("ellipticity departs") # hide
(Δβ_e_bifrost, Δβ_e, Δβ_e_bifrost / Δβ_e - 1)
```

On a uniform bend or a straight twisted fiber, the generator and its frequency derivative
are constant and commute, so the propagation adds nothing but rounding. The tolerance of
each comparison, ``10^{-12}`` relative, is therefore arbitrary, dominated by rounding. The
thermal stress term is left unchecked here; its weight ``q_B`` needs the guided mode, which
[Materials and the waveguide](@ref theory-materials) discusses.
