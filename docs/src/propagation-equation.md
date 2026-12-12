# [The propagation equation](@id theory-propagation-equation)

Bifrost describes what a fiber does to polarized light by a Jones matrix, a 2×2 matrix that
takes the two complex amplitudes of the field at the input to those at the output. A user
who wants to know why a coil, a twist, and an elliptical core combine as they do, or why the
order of the pieces along a fiber matters, needs the equation that builds that matrix up
along the fiber. This page derives it from the wave equation, in the form Bifrost
integrates:

```math
\frac{dJ}{ds} = K(s)\,J(s), \qquad J(0) = \mathbb{1},
```

where ``s`` is the arc length along the fiber and ``K``, called the generator, holds the
birefringence at ``s``. The derivation shows what ``K`` is made of, which approximations it
rests on, and why ``J`` stays unitary with determinant 1.

## From the wave equation to an equation of first order

Take a short length of fiber laid straight along ``z``, and monochromatic light of angular
frequency ``\omega`` in the time convention ``e^{-i\omega t}`` of
[Conventions](@ref conventions). The transverse electric field ``\vec E = (E_x, E_y)`` obeys

```math
\frac{\partial^2 \vec E}{\partial z^2} + \nabla_\perp^2 \vec E + k_0^2\,\epsilon\,\vec E = 0,
\qquad k_0 = \frac{\omega}{c},
```

where ``\epsilon`` is the relative permittivity, a 2×2 matrix in the transverse plane
wherever the glass is anisotropic. This form already drops the term
``\nabla(\nabla\cdot\vec E)`` and the field along the fiber, which are small where the index
changes little across the core, the first of the approximations below. Two approximations
reduce it to an equation for two amplitudes.

The first is weak guidance: the indices of the core and the cladding differ by much less
than 1, so the field is transverse and its two polarizations share one guided mode, of
transverse shape ``F(x, y)`` and propagation constant ``\bar\beta = k_0\bar n``, where
``\bar n`` is the effective index of the mode. The fiber guides that one mode alone, the
single-mode condition, and the anisotropy is taken to be too weak to change its shape. Write
the permittivity as the isotropic index profile ``n(x, y)^2`` of the fiber plus a small
anisotropic part ``\delta\epsilon``, which the mechanisms of
[Birefringence mechanisms](@ref theory-birefringence) add, and the field as the mode with
two amplitudes that vary slowly along the fiber:

```math
\epsilon = n(x, y)^2\,\mathbb{1} + \delta\epsilon ,
\qquad
\vec E = F(x, y)\,e^{i\bar\beta z}\begin{pmatrix} a_1(z) \\ a_2(z)\end{pmatrix}.
```

The mode satisfies ``\nabla_\perp^2 F + k_0^2 n^2 F = \bar\beta^2 F``, and we normalize it
so that ``\int\lvert F\rvert^2\,dx\,dy = 1``. Substituting, using that equation, multiplying
by ``F^*``, and integrating over the cross section leaves an equation in which
``\delta\epsilon`` stands for its average over the mode,
``\int\lvert F\rvert^2\,\delta\epsilon\,dx\,dy``, a 2×2 matrix; from here on,
``\delta\epsilon`` means that average:

```math
\frac{d^2 a}{dz^2} + 2i\bar\beta\,\frac{da}{dz} + k_0^2\,\delta\epsilon\; a = 0 .
```

The second approximation is that the amplitudes change slowly: over a wavelength, the
birefringence changes the phase of ``a`` by much less than a radian, so
``\lvert d^2a/dz^2\rvert \ll \bar\beta\,\lvert da/dz\rvert``. Dropping the second derivative
gives an equation of first order,

```math
\frac{da}{dz} = K\,a,
\qquad
K = \frac{i k_0^2}{2\bar\beta}\,\delta\epsilon = \frac{i k_0}{2\bar n}\,\delta\epsilon .
```

The second approximation holds whenever the beat length of the birefringence, the length
over which the two polarizations slip by one wavelength, is much longer than the wavelength.
A bend of 5 mm radius, the sharpest Bifrost accepts, gives `SMF28()` a beat length of about
6 cm at 1.3 µm, by the bend formula of
[Birefringence mechanisms](@ref theory-birefringence), some 5×10⁴ wavelengths, so this
approximation holds with a wide margin. Weak guidance, by contrast, is a condition on the
fiber, which [Regime of Operation](@ref regime-of-operation) states.

## The generator

Split ``\delta\epsilon`` into a multiple of the identity and a traceless part. The multiple
of the identity shifts both polarizations alike: it belongs to the common phase, which
[Observables](@ref theory-observables) treats, and Bifrost calculates it separately and
leaves it out of the Jones matrix calculation. The traceless part holds the birefringence,
and has two kinds of term.

A linear birefringence, with its slow axis at an angle ``\varphi`` from the first transverse
axis for ``d > 0``, is ``\delta\epsilon = d\,R(\varphi)\,\sigma_z\,R(\varphi)^{\mathsf T}``,
with ``\sigma_z = \operatorname{diag}(1, -1)``,
``R(\varphi) = \begin{pmatrix} \cos\varphi & -\sin\varphi \\ \sin\varphi & \cos\varphi \end{pmatrix}``
the rotation by ``\varphi`` from the first transverse axis toward the second, and ``d`` a
real number, whose sign says which of the two axes is slow. Multiplying out,

```math
K_\ell = \frac{i\Delta\beta}{2}
\begin{pmatrix} \cos 2\varphi & \sin 2\varphi \\ \sin 2\varphi & -\cos 2\varphi \end{pmatrix},
\qquad \Delta\beta = \frac{k_0\,d}{\bar n},
```

whose eigenvectors are the linear polarizations along ``\varphi`` and at right angles to it,
advancing by ``e^{\pm i\Delta\beta s/2}``: ``\Delta\beta`` is the difference of their
propagation constants. The angle enters doubled because a polarization axis at ``\varphi``
and one at ``\varphi + \pi`` are the same axis.

A twisted fiber, as [Birefringence mechanisms](@ref theory-birefringence) explains, is
optically active: it adds a circular birefringence, which is an antisymmetric imaginary part
of the permittivity,
``\delta\epsilon = i\epsilon_c\begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}``, which gives a
real generator,

```math
K_c = \frac{\Delta\beta_c}{2}\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix},
\qquad \Delta\beta_c = \frac{k_0\,\epsilon_c}{\bar n},
```

whose eigenvectors are the two circular polarizations, ``[1, \pm i]/\sqrt{2}``, advancing by
``e^{\pm i\Delta\beta_c s/2}``: for ``\Delta\beta_c > 0``, the state ``[1, i]/\sqrt2``, left
circular in the convention of [Conventions](@ref conventions), has the larger propagation
constant. These are the generators that [Signs of birefringence](@ref) states with their
signs, and the mechanisms of a fiber add: ``K = \sum K_\ell + K_c``, each mechanism with its
own ``\Delta\beta`` and axis.

## Why the Jones matrix stays unitary

A lossless glass has a Hermitian permittivity, so ``\delta\epsilon`` is Hermitian and
``K = (ik_0/2\bar n)\,\delta\epsilon`` is anti-Hermitian, ``K^\dagger = -K``. Then
``d(J^\dagger J)/ds = J^\dagger(K^\dagger + K)J = 0``, and ``J`` stays unitary. Removing the
common part made ``K`` traceless, so ``\det J`` stays 1, since
``d\det J/ds = \operatorname{tr}(K)\det J``. The Jones matrix is therefore in SU(2), a
rotation of the Poincaré sphere. Loss of any kind is left out, as
[Regime of Operation](@ref regime-of-operation) states.

## Along a curved fiber

On a bent or twisted fiber, the two amplitudes must be taken along two transverse axes that
move with the fiber. Along a gently curved path, with bend radii much larger than the
cladding, the field stays transverse and does not rotate about the tangent. Bifrost carries
the axes along the fiber by the same rule, the Bishop frame, and in that frame a bend or a
helix of the path adds no term of its own to ``K``;
[The transverse frame](frame-and-gauge.md) shows why. The axis angles of each mechanism are
measured in that frame, and the equation keeps its form, with ``z`` replaced by the arc
length ``s``; this is the equation at the top of the page. Each column of ``J`` is the pair
of amplitudes ``a(s)`` that starts as one of the two transverse axes at the input, so
``J(s)`` takes every input pair to its value at ``s``. Where ``K`` does not change along the
fiber, the solution is ``J(s) = e^{sK}``. Where it does, the factors for successive pieces
multiply in the order light meets them, and they generally do not commute, which is why the
order of the pieces of a fiber matters. Differentiating the equation with respect to
``\omega`` gives a companion equation for ``\partial_\omega J``, from which
[Observables](@ref theory-observables) finds the differential group delay.

## A twisted fiber with an elliptical core

A twisted fiber shows the equation at work on a generator that changes along the fiber. The
major axis of an elliptical core turns with the twist, at the twist rate ``\tau``, so its
linear term has ``\varphi(s) = \varphi_0 + \tau s``, and the twist adds a circular term with
a constant ``\Delta\beta_c``. Writing ``J = R(\tau s)\,\tilde J``, which follows the axes of
the core, and using
``R(\theta)^{\mathsf T}K_\ell(\varphi)R(\theta) = K_\ell(\varphi - \theta)`` and
``dR(\tau s)/ds = \tau\,G\,R(\tau s)``, with
``G = \begin{pmatrix} 0 & -1 \\ 1 & 0\end{pmatrix}``, gives

```math
\frac{d\tilde J}{ds} = \bigl(K_\ell(\varphi_0) + K_c - \tau G\bigr)\tilde J ,
\qquad
J(L) = R(\tau L)\,\exp\!\bigl(L\,(K_\ell(\varphi_0) + K_c - \tau G)\bigr),
```

since ``K_c`` is proportional to ``G``, which commutes with every rotation. Here
``\tilde J`` is the response of the fiber in the axes of the core, in which the generator is
constant; the turning of those axes appears in it as ``-\tau G``, a circular birefringence
of ``2\tau``.

### Checking Bifrost against the closed form

This closed form is a solution of the equation that Bifrost integrates, so the two must
agree, and the build of this page compares them. The check below computes this closed form
for 1.83 m of fiber with an axis ratio of 1.031, its major axis at 0.37 rad, twisted at 4.3
rad/m, at 1487.1 nm and 281.6 K. A further 0.20 m of untwisted fiber brings it to the lab's
output port and puts a second factor after the first, so that the order of the factors is
tested too. The magnitudes and signs of ``\Delta\beta`` and ``\Delta\beta_c`` are read from
Bifrost, as [Birefringence mechanisms](@ref theory-birefringence) derives them; the form of
each generator, the equation, and its solution come from this page.

```@example propagation
using Bifrost

λ = 1487.1e-9      # m
T_K = 281.6        # K
φ0 = 0.37          # rad
cross_section = SMF28(ellipticity_axis_ratio = 1.031, ellipticity_axis_angle = φ0)
τ = 4.3            # rad/m
L = 1.83           # m
L_straight = 0.20  # m

path = PathModel()
straight!(path; length = L, twist = τ)
labframe!(path; point = (L + L_straight, 0.0, 0.0))
model = FiberModel(path; cross_section = cross_section, T_ref_K = T_K)
fiber = solve(model)
problem = PropagationProblem(fiber, λ; quantities = (:J,))
solution = solve(problem)

Δβ = birefringence_core_noncircularity(cross_section, λ, T_K) +
     birefringence_thermal_stress_asymmetric(cross_section, λ, T_K)            # rad/m
Δβc = photoelastic_response_to_twist_birefringence(cross_section, λ, T_K;
                                                   twist_rate_rad_per_m = τ)    # rad/m
K_ℓ(φ) = (im * Δβ / 2) * [cos(2φ) sin(2φ); sin(2φ) -cos(2φ)]
K_c = (Δβc / 2) * [0 1; -1 0]
G = [0 -1; 1 0]
R(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]

J_twisted = R(τ * L) * exp(L * (K_ℓ(φ0) + K_c - τ * G))
J_straight = exp(L_straight * K_ℓ(φ0 + τ * L))
J = J_straight * J_twisted
```

The Jones matrix that Bifrost returns is the same. It is written in the lab's axes, which at
the input are the transverse axes of this page; the path is straight, so the axes are
carried to the output unturned and are the lab's there too:

```@example propagation
solution.J
```

```@example propagation
difference = maximum(abs, Matrix(solution.J) - J)
difference < 1e-12 || error("the Jones matrix departs from the closed form") # hide
difference
```

The build requires the largest difference of an entry to be below ``10^{-12}``, a tolerance
set by rounding in entries of order 1: Bifrost too integrates this fiber in the frame of the
core, where the generator is constant and each step is exact, as
[Numerics](@ref theory-numerics) describes. A larger difference could come from a sign, a
factor of two, or the order of the factors.
