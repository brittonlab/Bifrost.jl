# [Numerics](@id theory-numerics)

A user who asks Bifrost for a Jones matrix to within one degree on the Poincaré sphere, or
for a DGD to within a tenth of a femtosecond, wants to know what that promise covers and
what it does not. The answer rests on how Bifrost integrates the equation of
[The propagation equation](@ref theory-propagation-equation), and each choice below comes
with the property that motivates it.

## A generator, not a product of pieces

A fiber can be modeled as a chain of short pieces, each a fixed retarder, whose Jones
matrices multiply in the order light meets them. That model is simple, but it carries no
measure of its own error: where linear birefringence, spin, and other terms that do not
commute vary along the fiber, the result depends on the length of the pieces, and the
product does not say how short they must be. Bifrost instead adds the generators of every
mechanism at each point, the linear terms of bending, tension on a bend, and core
ellipticity, and the circular term of twist, into the one generator ``K(s)`` of
[The propagation equation](@ref theory-propagation-equation), and integrates the equation
with steps whose error it estimates. The frequency derivative ``\partial_\omega K`` is the
sum of the derivatives of the same terms, so ``\partial_\omega J`` is integrated over the
same fiber, in the same steps, as ``J``.

## A step that stays unitary

The equation to integrate is ``dJ/ds = K(s)\,J``, with ``K`` traceless and anti-Hermitian,
so the exact ``J`` is unitary with determinant 1 at every ``s``. A familiar integrator, such
as an explicit Runge–Kutta method, advances ``J`` by a polynomial in ``hK``, where ``h`` is
the length of the step; a polynomial of an anti-Hermitian matrix is not unitary, so each
step adds a small loss or gain that accumulates along a long fiber. An exponential of an
anti-Hermitian matrix is unitary, so a step built from exponentials keeps ``J`` in SU(2) to
rounding, however many steps there are.

Bifrost's step is a product of two such exponentials,

```math
J_{n+1} = \exp\!\bigl(h(\alpha_1 K_1 + \alpha_2 K_2)\bigr)\,
          \exp\!\bigl(h(\alpha_2 K_1 + \alpha_1 K_2)\bigr)\,J_n ,
\qquad K_i = K(s_n + c_i h),
```

where the factor on the right acts first, with ``c_{1,2} = \tfrac12 \mp \tfrac{\sqrt3}{6}``,
the roots of the second Legendre polynomial on ``[0, 1]``, and
``\alpha_{1,2} = \tfrac14 \mp \tfrac{\sqrt3}{6}``. Its error after one step is of order
``h^5``, so the method is of fourth order, and it needs no commutators of ``K``, which is
why it is called a commutator-free method ([bibkey:blanes2006a](@cite), Example 1: the nodes
under Eq. 40, the weights in Eq. 43, and the order conditions in Eq. 37). Since
``\alpha_1 + \alpha_2 = \tfrac12``, a constant ``K`` makes each factor ``\exp(hK/2)``, and
the step is then exact. Each exponential of a traceless 2×2 matrix ``A`` has a closed form:
by the Cayley–Hamilton theorem, ``A^2 = \mu^2\,\mathbb{1}`` with ``\mu^2 = -\det A``, and
summing the even and odd powers of the series gives

```math
e^{A} = \cosh\mu\;\mathbb{1} + \frac{\sinh\mu}{\mu}\,A ,
```

which needs no eigenvalues.

The frequency derivative ``\partial_\omega J``, which the DGD needs, is advanced in the same
step. Each exponential is replaced by the exponential of a block matrix,

```math
\exp\!\left(h\begin{pmatrix} M & \partial_\omega M \\ 0 & M \end{pmatrix}\right)
= \begin{pmatrix} e^{hM} & \partial_\omega e^{hM} \\ 0 & e^{hM} \end{pmatrix},
```

whose upper right block is the exact derivative of ``e^{hM}`` with respect to frequency
[bibkey:vanloan1978a](@cite). The ``\partial_\omega J`` that Bifrost returns is therefore
the exact frequency derivative of the ``J`` it computes, step by step, and the two stay
consistent whatever the step lengths.

## Choosing the step

The length of a step adapts to how fast ``K`` changes. Bifrost takes each step twice, once
as a whole and once as two halves, and compares the results. For a fourth-order method,
their difference is of order ``h^5`` and estimates the error of the whole step. The step is
accepted when that estimate is within a tolerance, and the result of the two halves, the
more accurate one, is kept. The next step is then scaled by
``0.9\,(\mathrm{tol}/\mathrm{err})^{1/5}``, the power following from the order and the 0.9 a
chosen margin, and grows to no more than twice the last; a rejected step is shortened by the
same rule, to between a fifth and a half of its length, and tried again. The first step of a
fiber is a hundredth of its first interval.

Two results that differ only by a phase common to both polarizations describe the same
change of polarization. Before comparing them, Bifrost multiplies one by the common phase
that best matches it to the other, the phase of ``\operatorname{tr}(B^\dagger A)`` for
results ``A`` and ``B``, so that the error measures the polarization and nothing else. The
error is the Frobenius norm of the difference, and its tolerance is an absolute part plus a
relative part times the largest Frobenius norm among the results compared. Where the
derivative of the Jones matrix with respect to angular frequency, ``\partial_\omega J``, is
propagated too, its error is measured the same way, with the phase matched on ``J``, and
meets a tolerance of its own: an absolute part in seconds plus the same relative part times
its largest norm. The step is accepted when both errors are within their tolerances, and the
one closer to its tolerance sets the next step. The bound in seconds on
``\partial_\omega J`` that a user states comes from the comparison of whole runs described
below, not from the step.

## Integrating in the frame of the core

The axes of an elliptical core turn with spin and twist, and a step that had to follow that
turning would be short. Bifrost instead integrates in a frame that turns with the core, as
[The propagation equation](@ref theory-propagation-equation) does for a twisted fiber:
writing ``J = R(\theta)\tilde J``, with ``\theta`` the angle the core has turned, gives

```math
\frac{d\tilde J}{ds} = \bigl(R(\theta)^{\mathsf T}KR(\theta) - \theta'\,G\bigr)\tilde J,
\qquad G = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix},
```

in which the core's term is constant on a straight fiber, so that there the step need not
resolve its turning at all. On a helix whose core turns at a constant rate, only the bend
and tension terms vary in that frame, and they repeat with a period; the propagator across
``n`` whole periods is then the propagator across one period raised to the ``n``th power. An
interval that holds two periods or more is integrated across one period, and that propagator
is raised to the power of the whole periods, before the remainder is integrated. Bifrost
first spot-checks that the generator does repeat after the period, and stops with an error
if it does not.

## Breakpoints

The error estimate assumes that ``K`` is smooth across the step. Where it jumps, as at the
joint of a bend and a straight, the estimate of a step that straddles the jump no longer
scales as ``h^5``, and may miss the jump altogether if both halves sample the same side.
Bifrost therefore never steps across such a point. It collects the edges of every segment,
the joints inside a connector where its curvature jumps, and the quarter periods of a
sinusoidal spin, and integrates each interval between them on its own. A segment may also
declare points where ``K`` is smooth but changes over a short length, such as those around
the vertex of a catenary, which cut the fiber there into intervals no longer than twice that
length.

By default, an interval starts from the step on which the one before it ended. That saves
relearning the step at every breakpoint, but begins each interval with a step sized for the
previous one. A narrow feature that a segment does not declare could then fall between the
samples of that first step, which is why each segment declares its features.

## What the accuracy budgets promise

The tolerance of a step limits the error made in that step, not the error of the result,
which accumulates over many steps in a way that depends on the fiber. A user states instead
the accuracy wanted in the output, in its own units: for the Jones matrix, an angle of
rotation on the Poincaré sphere, and for ``\partial_\omega J`` and the DGD, a time. Bifrost
derives the tolerances of a first run from these budgets, then repeats the whole propagation
with tolerances 32 times tighter, and stops when two successive runs agree within every
budget, for every sample of an uncertain fiber. It reports the result of the finer run, and
the difference between the two runs as the estimate of the error of that result. A result is
returned only when the budgets are met: when the runs allowed are used up, or successive
runs stop improving, Bifrost stops with an error instead. The factor of 32 is a chosen
value. [How to solve to a stated accuracy](@ref how-to-solve-to-a-stated-accuracy) gives the
steps.

The difference of two runs measures how far the integration has converged, and nothing else.
Both runs share the geometry of the path, the transverse frame, the integral of the spin,
and the properties of the glass, so an error in any of those moves both runs alike and
leaves no trace in the estimate. Nor does the estimate cover the model itself, whose limits
[Regime of Operation](@ref regime-of-operation) states. The common phase is not integrated
step by step at all; it is the integral of the mean propagation constant along each segment,
and no budget applies to it.

## Agreement with an exact solution

The promise above can be tested where an exact solution is known, and the build of this page
tests it. A fiber with a round core, bent to 21.9 mm radius through 4.1 rad and twisted at
37.3 rad/m, has a constant generator ``K = K_b + K_c`` in the transverse frame of
[The transverse frame](frame-and-gauge.md): the axis of the bend is fixed there, and the
twist adds a circular term. In the frame of the core, in which Bifrost integrates, the
bend's axis turns against the twist, so Bifrost's steps do real work. The closed form of
``J`` and ``\partial_\omega J`` is the block exponential above, taken over the whole length,
and the DGD follows as [Observables](@ref theory-observables) derives. The birefringences
are those of [Birefringence mechanisms](@ref theory-birefringence), read from Bifrost.

```@example numerics
using Bifrost

λ = 1531.7e-9      # m
T_K = 289.2        # K
cross_section = SMF28()
R_bend = 0.0219    # m
θ = 4.1            # rad
τ = 37.3           # rad/m

path = PathModel()
bend!(path; radius = R_bend, angle = θ, twist = τ)
model = FiberModel(path; cross_section = cross_section, T_ref_K = T_K)
fiber = solve(model)
L = arc_length(fiber.path)                                       # m
κ = 1 / R_bend# 1/m

Δβ_b = birefringence_bending(cross_section, λ, T_K; bend_curvature_per_m = κ)
Δβ_b_dω = birefringence_bending_dω(cross_section, λ, T_K; bend_curvature_per_m = κ)
Δβ_c = photoelastic_response_to_twist_birefringence(cross_section, λ, T_K;
                                                    twist_rate_rad_per_m = τ)
Δβ_c_dω = photoelastic_response_to_twist_birefringence_dω(cross_section, λ, T_K;
                                                          twist_rate_rad_per_m = τ)
K = (im * Δβ_b / 2) * [1 0; 0 -1] + (Δβ_c / 2) * [0 1; -1 0]
K_dω = (im * Δβ_b_dω / 2) * [1 0; 0 -1] + (Δβ_c_dω / 2) * [0 1; -1 0]

block = exp(L * [K K_dω; zeros(2, 2) K])
J = block[1:2, 1:2]
J_dω = block[1:2, 3:4]
H = -im * (J \ J_dω)
Δτ = sqrt(real(H[1, 1] - H[2, 2])^2 + 4 * abs2((H[1, 2] + conj(H[2, 1])) / 2))   # s
```

The DGD is about 0.33 fs. Solved to a budget of ``10^{-19}`` s, three ten-thousandths of the
DGD, Bifrost's DGD differs from the closed form by much less than the budget, and here its
error estimate is larger than the error it estimates:

```@example numerics
budgets = OutputBudgets(J_dw = 1e-19)                            # s
problem = PropagationProblem(fiber, λ; quantities = (:dgd,))
solution = solve(problem; budgets = budgets)
difference = abs(solution.dgd - Δτ)                              # s
difference < budgets.J_dw || error("the DGD departs by more than its budget") # hide
only(solution.error_estimates.dgd) > difference || error("the estimate is too small") # hide
(solution.dgd, Δτ, difference, only(solution.error_estimates.dgd))
```

The tolerance of this comparison is the budget itself, the accuracy the user asked for. The
closed form is computed by Julia's general matrix exponential, which shares no code with
Bifrost's integrator, and the birefringences are Bifrost's, so the check covers the
integrator, the frame of the core, the frequency derivative, and the budgets on one smooth
bend, not the birefringence models, the breakpoints, or the shortcut across periods.
