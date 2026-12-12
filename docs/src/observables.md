# [Observables](@id theory-observables)

A user of a fiber link may want to know how far apart in time the two polarizations of a
pulse arrive, or how the phase of the light drifts as the fiber warms. Both are read from
what the fiber does to the field, and neither depends on how the light is resolved into two
polarizations where it leaves. This page derives the differential group delay (DGD) from the
Jones matrix and its derivative with respect to frequency. That derivation is what shows
that the DGD and the phase common to both polarizations need no basis at the output, and it
is also what lets the DGD of a fiber made of pieces be found from the pieces.

The derivations rest on two facts derived on other pages. The fiber is lossless, so its
Jones matrix is unitary; [Regime of Operation](@ref regime-of-operation) states what that
leaves out. The phase common to both polarizations is calculated separately and left out of
the Jones matrix calculation, so the Jones matrix ``J`` has determinant 1, and the whole
transfer of the field is

```math
E_{\mathrm{out}} = e^{i\Phi(\omega)}\, J(\omega)\, E_{\mathrm{in}},
\qquad \Phi = \int_0^L \bar\beta(s)\, ds ,
```

where ``\bar\beta`` is the propagation constant averaged over the two polarizations, ``s``
is the arc length along the fiber, and ``L`` is its length. Amplitudes advance as
``e^{+i\beta s}``, the time convention of [Conventions](@ref conventions).

## The common phase

The common phase comes first because it is the part of the transfer that needs no further
derivation; the sections after it work with ``J`` alone. The common phase ``\Phi`` is an
integral of the mean propagation constant along the fiber. That constant is the propagation
constant of the guided mode, with the shifts that the frozen stress of the draw, the bend,
and the tension add equally to both polarizations;
[Birefringence mechanisms](@ref theory-birefringence) derives the shifts. Dividing ``\Phi``
by the angular frequency gives the phase delay of the fiber in seconds.

Because it is a scalar, ``\Phi`` is the same in every basis. A change of the transverse axes
at either end of the fiber is a rotation about the direction of travel, whose Jones matrix
has determinant 1, and so it changes neither ``\det(e^{i\Phi}J) = e^{2i\Phi}`` nor ``\Phi``.

## Principal states and the differential group delay

A pulse is a band of frequencies, and its envelope travels at the group velocity. For
polarized light, the question is whether some input polarization leaves the fiber in a
polarization that does not change, to first order, as the frequency changes. If it does, a
pulse launched in that state arrives as one pulse in one state, delayed by the derivative of
its phase with respect to frequency. This section finds those states and their delays.

Let a fixed input state ``\psi`` leave as ``M(\omega)\psi``, with ``M = e^{i\Phi}J``. Its
output polarization is unchanged to first order in frequency when the derivative of the
output field is parallel to the output field itself, which we write as

```math
\partial_\omega M\, \psi = i\tau\, M \psi ,
```

with ``\tau`` real, so that the output field near ``\omega`` is ``e^{i\tau\delta\omega}``
times its value at ``\omega``. Under the time convention ``e^{-i\omega t}`` of
[Conventions](@ref conventions), that factor is a delay of ``\tau`` seconds. Multiplying by
``-iM^{-1}`` gives an eigenvalue problem,

```math
-i\,M^{-1}\partial_\omega M\; \psi = \tau\, \psi,
\qquad
-i\,M^{-1}\partial_\omega M = \partial_\omega\Phi\;\mathbb{1} + H,
\qquad
H \equiv -i\,J^{-1}\partial_\omega J .
```

Since ``J`` is unitary, ``J^{-1} = J^\dagger``, and differentiating
``J^\dagger J = \mathbb{1}`` gives
``(\partial_\omega J)^\dagger J + J^\dagger\partial_\omega J = 0``. The matrix
``J^{-1}\partial_\omega J = J^\dagger\partial_\omega J`` is therefore anti-Hermitian, and
``H``, which is ``-i`` times it, is Hermitian. The eigenvectors of ``H`` are orthogonal
input states, each of which leaves the fiber in a polarization that is fixed to first order
in frequency, and the eigenvalues ``\tau_\pm``, with ``\tau_+ \ge \tau_-``, are real. These
two states are called the principal states of polarization. A pulse in either principal
state arrives delayed by ``\partial_\omega\Phi + \tau_\pm``. The first term is the mean
group delay, shared by both states. The second differs between them, and the DGD is that
difference. The picture holds while the band of the pulse is narrow enough that ``H`` barely
changes across it; a broader band sees the principal states themselves move with frequency,
which this first-order picture leaves out. The DGD is

```math
\Delta\tau = \tau_+ - \tau_-
= \sqrt{(H_{11} - H_{22})^2 + 4\,\lvert H_{12}\rvert^2},
```

the spread of the eigenvalues of a Hermitian 2×2 matrix. This is the DGD that Bifrost
reports, in seconds, from ``\partial_\omega J`` propagated alongside ``J`` as
[Numerics](@ref theory-numerics) describes.

Since ``\det J = 1``, the trace of ``H`` is the derivative of ``-i\log\det J``, which is
zero, so ``\tau_- = -\tau_+``. A traceless Hermitian 2×2 matrix is then
``H = \tfrac{1}{2}\Delta\tau\, \hat n\cdot\vec\sigma``, where ``\hat n`` is a unit vector
and ``\vec\sigma = (\sigma_1, \sigma_2, \sigma_3)`` are the Pauli matrices in the order
whose expectation values in a Jones vector are its Stokes parameters ``S_1``, ``S_2``, and
``S_3``, as [Conventions](@ref conventions) defines them,

```math
\sigma_1 = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}, \qquad
\sigma_2 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \qquad
\sigma_3 = \begin{pmatrix} 0 & i \\ -i & 0 \end{pmatrix},
```

and ``\hat n_k`` is ``\operatorname{tr}(H\sigma_k)/\Delta\tau``. The eigenvector of
``\hat n\cdot\vec\sigma`` with eigenvalue ``+1`` is the state whose Stokes vector is
``\hat n``, so the slow principal state lies at ``\hat n`` on the Poincaré sphere. The
vector ``\Delta\tau\,\hat n`` is called the PMD vector of the fiber, referred to its input,
and the next two sections use it.

## Why the DGD needs no basis at the output

The Jones matrix is written in a pair of transverse axes at each end. Bifrost carries the
axes along the fiber without rotation about its tangent, as
[The transverse frame](frame-and-gauge.md) explains, and only a path that ends at the lab's
output port has axes there that a user can name. The DGD does not depend on them.

Changing the output axes replaces ``J`` with ``WJ``, where ``W`` is unitary and does not
depend on frequency, because the axes of the lab do not. Then

```math
-i\,(WJ)^{-1}\partial_\omega(WJ) = -i\,J^{-1}W^{-1}W\,\partial_\omega J = H ,
```

and ``H`` is unchanged, and so are its eigenvalues, the DGD, and its eigenvectors, the
principal states at the input. Changing the input axes replaces ``J`` with ``JV`` and ``H``
with ``V^{-1}HV``, which has the same eigenvalues. Nor does the DGD depend on the choice of
the transverse axes anywhere between the ends, since that choice enters only through the
same two kinds of factor. For this reason Bifrost asks for no output port when only the DGD
or the common phase is wanted;
[How to compute polarization observables](@ref how-to-compute-polarization-observables)
gives the steps.

## The DGD of a fiber made of pieces

A long fiber is often pictured as pieces whose axes are joined at unknown angles, so it
matters how the DGD of the whole follows from the DGDs of its pieces. Let a piece ``a`` be
followed by an element ``R`` that only rotates the polarization, such as a splice or a
rotator, and then by a piece ``b``. The whole fiber has ``J = J_b R J_a``. The element ``R``
is unitary and does not depend on frequency, so it adds no delay of its own, and

```math
\partial_\omega J = \partial_\omega J_b\, R J_a + J_b R\, \partial_\omega J_a .
```

Multiplying by ``-iJ^{-1} = -iJ_a^{-1}R^{-1}J_b^{-1}`` gives

```math
H = -i\,U^{-1}J_b^{-1}\partial_\omega J_b\,U - i\,J_a^{-1}\partial_\omega J_a
  = U^{-1} H_b\, U + H_a ,
\qquad U = R J_a ,
```

where ``H_a`` and ``H_b`` are the matrices ``H`` of the pieces alone. Conjugating by the
unitary ``U`` rotates the Poincaré sphere: writing
``U^{-1}H_bU = \tfrac{1}{2}\Delta\tau_b\,\hat m_b\cdot\vec\sigma`` defines the unit vector
``\hat m_b``, the PMD vector of piece ``b`` referred to the input of the whole fiber. The
two PMD vectors add as vectors, and the DGD of the whole fiber is the length of the sum,

```math
\Delta\tau = \bigl\lvert \Delta\tau_a\hat n_a + \Delta\tau_b\hat m_b \bigr\rvert
= \sqrt{\Delta\tau_a^2 + \Delta\tau_b^2 + 2\,\Delta\tau_a\Delta\tau_b\cos\theta},
```

where ``\theta`` is the angle between ``\hat n_a`` and ``\hat m_b``. A splice whose rotation
varies with frequency adds a delay of its own, and the rule then needs a third term.

### A rotation drawn uniformly

A long link is often a chain of spans joined at splices, connectors, or other components,
each of which turns the polarization by a rotation that nobody measured. A user who models
such a link wants the DGD to expect from the chain, not from one particular choice of the
rotations, and so needs to say what it means to draw a rotation uniformly.

A lossless element acts on the Jones vector as a unitary matrix, which apart from a phase
common to both polarizations is a matrix in SU(2), and on the Poincaré sphere as a rotation.
To call a random rotation uniform is to ask that no rotation be favored over another.
Composing every rotation with a fixed rotation, before or after it, must then leave the
distribution unchanged. One distribution on SU(2) has this property, the Haar measure.

A rotation can be drawn from it through its 4-vector. A matrix in SU(2) can be written as
``q_0\mathbb{1} - i(q_1\sigma_1 + q_2\sigma_2 + q_3\sigma_3)``, with the Pauli matrices
above and ``q = (q_0, q_1, q_2, q_3)`` a unit vector. This identifies SU(2) one to one with
the unit sphere in four dimensions, and the Haar measure with the uniform distribution on
that sphere. Four independent standard normal values have a joint density that depends only
on the length of ``q``, so the direction of ``q`` is uniform on the sphere. Scaling ``q`` to
unit length therefore draws a rotation from the Haar measure.

### Two pieces joined by a uniform rotation

When the rotation ``R`` between the pieces is drawn from the Haar measure, the product
``U = RJ_a`` is uniform as well, since composing with the fixed ``J_a`` leaves the Haar
measure unchanged, and ``\hat m_b`` points uniformly over the sphere. The cosine of
``\theta`` is then uniform on ``[-1, 1]``, since a band of the sphere between two values of
that cosine has an area proportional to their difference. For two pieces of equal DGD
``\Delta\tau_1``, the squared DGD ``2\Delta\tau_1^2(1 + \cos\theta)`` is therefore uniform
between zero and ``4\Delta\tau_1^2``, with mean ``2\Delta\tau_1^2``. The DGD of the pair
therefore lies between zero and ``2\Delta\tau_1``, and its root-mean-square value is
``\sqrt{2}\,\Delta\tau_1``, where two identical pieces joined without the rotation form one
uniform piece of DGD ``2\Delta\tau_1``: the unknown rotation lowers the typical delay
because the two pieces' delays no longer add along one direction on the sphere. Many pieces
joined this way add their PMD vectors as the steps of a random walk, which is why the
typical DGD of a long fiber grows as the square root of its length.
[How to make inputs uncertain](@ref uncertain-rotators) computes such a pair with a thousand
rotations, and its samples reproduce these bounds and the root-mean-square value.

## A check against Bifrost

This check computes the DGD and the common phase of one fiber from the formulas above and
from Bifrost, at values chosen to be awkward, so that no round number or special angle hides
a disagreement. Two straight pieces of a fiber whose core is elliptical, 3.7 m and 1.9 m
long, are joined by a rotator that turns the azimuth of a linear polarization by −0.61 rad,
at 1413.7 nm and 251.3 K. Each straight piece is a uniform linear retarder, with its slow
axis on the major axis of the core. A uniform retarder of birefringence ``\Delta\beta`` and
length ``L`` has ``H = \tfrac{1}{2}L\,\partial_\omega\Delta\beta\,\sigma_1`` in the axes of
the core, so its DGD is ``L\,\lvert\partial_\omega\Delta\beta\rvert`` and its PMD vector
lies on the ``S_1`` axis. Both pieces share that axis. The 4-vector
``(\cos\alpha, 0, 0, \sin\alpha)`` names ``\cos\alpha\,\mathbb{1} - i\sin\alpha\,\sigma_3``,
which turns the azimuth of a linear polarization by ``-\alpha`` and the Poincaré sphere by
``-2\alpha`` about the ``S_3`` axis, so ``\cos\theta = \cos 2\alpha`` whichever the sense of
the turn. The retardance of piece ``a``, a turn about ``S_1``, leaves that angle unchanged.
The birefringence of the elliptical core and its frequency derivative are those of
[Birefringence mechanisms](@ref theory-birefringence).

```@example observables
using Bifrost

λ = 1413.7e-9           # m
T_K = 251.3             # K
cross_section = SMF28(ellipticity_axis_ratio = 1.037)
L_a, L_b = 3.7, 1.9     # m
α = 0.61                # rad

path = PathModel()
straight!(path; length = L_a)
rotator!(path, Canonical.rotator((cos(α), 0, 0, sin(α))))
straight!(path; length = L_b)
model = FiberModel(path; cross_section = cross_section, T_ref_K = T_K)
fiber = solve(model)
problem = PropagationProblem(fiber, λ; quantities = (:dgd, :phase))
solution = solve(problem)

Δβ_dω = birefringence_core_noncircularity_dω(cross_section, λ, T_K) +
        birefringence_thermal_stress_asymmetric_dω(cross_section, λ, T_K)   # s/m
Δτ_a = L_a * abs(Δβ_dω)
Δτ_b = L_b * abs(Δβ_dω)
Δτ = sqrt(Δτ_a^2 + Δτ_b^2 + 2 * Δτ_a * Δτ_b * cos(2α))
(solution.dgd, Δτ)      # s
```

The DGD is about 39 fs, and the two values agree to rounding. On a straight piece, the
generator and its frequency derivative are constant and both lie along ``\sigma_1``, so they
commute, and the propagation is then exact apart from rounding;
[Numerics](@ref theory-numerics) describes the integrator.

```@example observables
abs(solution.dgd / Δτ - 1) < 1e-12 || error("the DGD departs from the closed form") # hide
solution.dgd / Δτ - 1
```

On a straight fiber at one temperature, only the frozen stress of the draw shifts the index
of both polarizations, and the mean phase index ``\bar n`` of the guided mode is constant
along the fiber. Its common phase is then ``\Phi = k_0\,\bar n\,(L_a + L_b)``, with
``k_0 = 2\pi/\lambda`` the vacuum wavenumber. Bifrost gives ``\bar n`` as
[`n_phase_total`](@ref), so this comparison checks the integral along the fiber, not the
index:

```@example observables
Φ = 2π / λ * n_phase_total(cross_section, λ, T_K) * (L_a + L_b)   # rad
abs(solution.phase / Φ - 1) < 1e-12 || error("the phase departs from the closed form") # hide
(solution.phase, solution.phase / Φ - 1)
```

The tolerance of both comparisons, ``10^{-12}`` relative, is arbitrary, dominated by
rounding, since each side is a short sequence of floating-point operations on the same
inputs. A departure larger than that would mean the observable is not the formula derived
here.
