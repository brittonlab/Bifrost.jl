# Julia Unit-Test Guide

This note explains the physical and numerical logic behind two files of the Julia test
suite — `test_paddle_transfer.jl` and `test_dgd.jl` — for a reader who wants to understand
what each test means physically, what identity it is checking, and which subroutines it
exercises.

`runtests.jl` selects the test files; the extension tests are in `ext/`, with their own
`runtests.jl` and environment.
`AGENTS.md` holds the test taxonomy every file is written against. The other files carry their own
rationale in comments at the point of assertion.
The full suite needs `uv sync` in the repository root first (`test_compare_pypolar.jl`
uses the pypolar in `.venv`); a git worktree needs its own.

`drift/` holds the numerical-drift checkpoints (`capture_NN.jl` and `capture_NN.toml`) and the test
that compares current results with them.

## Governing equations

The Jones propagator is defined by

$$
\frac{dJ}{ds} = K(s)\,J, \qquad J(0)=I.
$$

The DGD machinery introduces

$$
G(s,\omega) \equiv \partial_\omega J(s,\omega),
$$

and propagates the coupled system

$$
\frac{dJ}{ds}=KJ, \qquad \frac{dG}{ds}=K_\omega J + KG,
$$

with

$$
J(0)=I, \qquad G(0)=0.
$$

At the fiber output, the PMD generator used by the code is

$$
H_{\mathrm{PMD}} = -i\,J^{-1}G,
$$

implemented by `pmd_generator(J, G)`, and the scalar DGD reported by the code is

$$
\mathrm{DGD} = \lambda_{\max}(H_{\mathrm{PMD}})-\lambda_{\min}(H_{\mathrm{PMD}}),
$$

implemented by `dgd(J, G)`.

## `test_paddle_transfer.jl`

This file tests the polarization-transfer-function part of the code using fiber paddles interpreted as ideal retarders.

### Test-side helper subroutines

The file introduces:

- `build_paddle_test_fiber(paddles)`
- `propagate_test_state(fiber, input_state)`
- `state_phase_error(actual, expected)`

The helper `build_paddle_test_fiber` converts a list of paddle specifications

$$
(R,\;N,\;\theta)
$$

into a `Fiber` object. The calibration used in the tests is the same one stated in `unit-test-idea.md`:

$$
\delta(R,N)=\frac{\pi}{2}\,N\,\frac{30\ \mathrm{mm}}{R}.
$$

The ideal retarder model is

$$
J(\theta,\delta)
=
R(-\theta)
\begin{pmatrix}
e^{i\delta/2} & 0 \\
0 & e^{-i\delta/2}
\end{pmatrix}
R(\theta),
$$

with

$$
R(\theta)=
\begin{pmatrix}
\cos\theta & -\sin\theta \\
\sin\theta & \cos\theta
\end{pmatrix}.
$$

The helper `state_phase_error` compares Jones states modulo global phase. That is physically necessary because

$$
\psi \sim e^{i\phi}\psi
$$

represents the same polarization state.

### Test set `Paddle transfer cases`

Each named case `1P-*`, `2P-*`, `3P-*`, or `5P-*` checks a known retarder composition. All cases verify:

- `_propagate_piecewise` returns a $2\times 2$ Jones matrix
- each interval was actually propagated
- norm is preserved
- the output state matches the expected state up to global phase

The core propagation path under test is:

$$
\texttt{exp\_jones\_generator}
\rightarrow
\texttt{exp\_cf4\_step}
\rightarrow
\texttt{propagate\_interval!}
\rightarrow
\texttt{propagate\_piecewise}.
$$

#### One-paddle tests

The `1P-*` cases are the cleanest convention tests.

- `1P-1`: half-wave plate at $45^\circ$, so
  $$
  H \rightarrow V
  $$
- `1P-2`: quarter-wave plate at $45^\circ$, so
  $$
  H \rightarrow R
  $$
- `1P-3`: half-wave plate aligned with the $H/V$ axes, so
  $$
  D \rightarrow A
  $$
- `1P-4`: a fractional-retardance case producing a nontrivial elliptic state

These are mostly tests of sign, angle, and retardance convention.

#### Two-paddle tests

The `2P-*` cases probe composition:

- `2P-1`: two quarter-wave plates on the same axis add to a half-wave plate
- `2P-2`: quarter-wave plus half-wave on different axes checks noncommuting composition
- `2P-3`: analytic two-stage mapping of $D$
- `2P-4`: circular input passing through a mixed half-wave sequence and returning to the same circular state

The key physical point is that retarder compositions generally do not commute:

$$
J_2J_1 \neq J_1J_2.
$$

So these tests are sensitive to multiplication order.

#### Three-paddle tests

The `3P-*` cases extend the same idea to longer compositions:

- `3P-1`: QWP-HWP-QWP identity on $H$
- `3P-2`: analogous identity on $D$
- `3P-3`, `3P-4`: harder arbitrary compositions with known outputs

Identity-style cases are especially effective for exposing angle-sign mistakes because a small convention error destroys the exact return-to-input behavior.

#### Five-paddle tests

The `5P-*` cases are long-composition regression tests:

- `5P-1`: grouped same-axis retardances add to an effective half-wave plate
- `5P-2`: obvious identity sub-blocks multiply to the identity
- `5P-3`, `5P-4`, `5P-5`: longer arbitrary analytic compositions

These are useful because small sign or ordering defects can accumulate and only become obvious in longer sequences.

## `test_dgd.jl`

This file tests the DGD channel directly. It is the most analytic part of the suite.

### Test-side helper subroutines

The test file defines:

- `piecewise_constant_matrix(breaks, values)`
- `propagate_dgd_case(K, Komega, breaks)`
- `accepted_steps(stats)`

The point of these helpers is to test the DGD solver directly with analytically prescribed matrices, rather than only through bend and twist physics.

### Test set `DGD exact cases`

These are the highest-value DGD tests because they have closed-form answers.

#### `Zero Komega gives zero DGD`

Here $K(s)$ is nontrivial but

$$
K_\omega(s)=0
\qquad
\forall s.
$$

Then the sensitivity equation reduces to

$$
\frac{dG}{ds}=KG,\qquad G(0)=0,
$$

whose exact solution is

$$
G(s)=0.
$$

So the test correctly expects:

- $J$ is nontrivial
- $G=0$
- $\mathrm{DGD}=0$

This is the cleanest check that DGD is not spuriously generated by ordinary Jones evolution.

Subroutines exercised:
`_propagate_piecewise_sensitivity`, `dgd`

#### `Closed form along sigma_z`

This is the canonical commuting benchmark for the DGD solver:

$$
K(\omega)=i\,\beta(\omega)\,\sigma_3,
\qquad
K_\omega(\omega)=i\,\beta'(\omega)\,\sigma_3.
$$

Since everything commutes,

$$
J(L)=e^{\,i\beta L\sigma_3},
$$

and

$$
G(L)=\partial_\omega J(L)=iL\beta' \sigma_3\,J(L).
$$

Therefore

$$
H_{\mathrm{PMD}}
=
-iJ^{-1}G
=
L\beta'\sigma_3,
$$

so the DGD is the eigenvalue separation

$$
\mathrm{DGD}=2|L\beta'|.
$$

This test fixes the code's normalization convention for both `pmd_generator` and `dgd`.

Subroutines exercised:
`_propagate_piecewise_sensitivity`, `pmd_generator`, `dgd`

#### `Closed form along arbitrary axis`

This repeats the previous test with

$$
K(\omega)=i\,\beta(\omega)\,\hat n\cdot\vec{\sigma},
\qquad
K_\omega(\omega)=i\,\beta'(\omega)\,\hat n\cdot\vec{\sigma},
$$

for a fixed unit vector

$$
\hat n=\frac{1}{\sqrt 3}(1,1,1).
$$

The exact scalar DGD is still

$$
\mathrm{DGD}=2|L\beta'|.
$$

The purpose is to show that DGD is not tied to the special $H/V$ basis.

Subroutines exercised:
`_propagate_piecewise_sensitivity`, `pmd_generator`, `dgd`

#### `Piecewise cancellation on one axis`

Two equal-length segments are placed on the same axis with equal and opposite sensitivity:

$$
K_{1,\omega}=ia\sigma_3,\qquad K_{2,\omega}=-ia\sigma_3.
$$

Then the exact accumulated PMD generator is

$$
H_{\mathrm{PMD}}
=
(L_1a-L_2a)\sigma_3.
$$

With $L_1=L_2$, this is

$$
H_{\mathrm{PMD}}=0,
\qquad
\mathrm{DGD}=0.
$$

This is more stringent than the $K_\omega=0$ case because the sensitivity channel is active, and only correct piecewise accumulation makes the cancellation happen.

Subroutines exercised:
`piecewise_constant_matrix`, `_propagate_piecewise_sensitivity`, `dgd`

#### `Piecewise commuting accumulation`

For commuting segments on a common axis,

$$
K_j=i\beta_j\sigma_3,
\qquad
K_{\omega,j}=ia_j\sigma_3,
$$

the exact PMD generator is

$$
H_{\mathrm{PMD}}
=
\left(\sum_j L_j a_j\right)\sigma_3,
$$

and therefore

$$
\mathrm{DGD}
=
2\left|\sum_j L_j a_j\right|.
$$

This is the sharpest breakpoint-accumulation test in the DGD suite.

Subroutines exercised:
`piecewise_constant_matrix`, `_propagate_piecewise_sensitivity`, `pmd_generator`, `dgd`

### Test set `DGD invariants and regression`

These tests do not always rely on a unique closed form, but they express exact invariants or controlled compatibility checks.

#### `Constant basis rotation preserves DGD`

If

$$
K'(s)=QK(s)Q^{-1},
\qquad
K'_\omega(s)=QK_\omega(s)Q^{-1},
$$

for constant unitary $Q$, then

$$
J'(L)=QJ(L)Q^{-1},
\qquad
G'(L)=QG(L)Q^{-1},
$$

and therefore

$$
H'_{\mathrm{PMD}}
=
QH_{\mathrm{PMD}}Q^{-1}.
$$

So the eigenvalue spectrum, and hence the DGD, is unchanged.

This is the natural basis-invariance test for any PMD/DGD implementation.

Subroutines exercised:
`exp_jones_generator`, `_propagate_piecewise_sensitivity`, `pmd_generator`, `dgd`

#### `Phase scaling leaves PMD and DGD unchanged`

If one multiplies the final outputs by a common scalar phase,

$$
J\rightarrow e^{i\phi}J,
\qquad
G\rightarrow e^{i\phi}G,
$$

then

$$
J^{-1}G \rightarrow J^{-1}G.
$$

So both `pmd_generator(J,G)` and `dgd(J,G)` must be invariant.

This is a compact exact check that the final observables are phase-insensitive.

Subroutines exercised:
`pmd_generator`, `dgd`

#### `Noncommuting K with zero Komega still gives zero DGD`

This case uses piecewise changes of birefringence axis, so

$$
[K(s_1),K(s_2)]\neq 0
$$

in general, while still enforcing

$$
K_\omega(s)=0.
$$

The exact prediction remains

$$
G(s)=0,
\qquad
\mathrm{DGD}=0.
$$

This is important because it proves that noncommuting Jones evolution alone does not pollute the DGD channel.

Subroutines exercised:
`_propagate_piecewise_sensitivity`, `dgd`

#### `Direct sensitivity agrees with finite difference`

This is the compatibility test between the direct sensitivity solve and the older finite-difference idea.

The direct method computes

$$
G_{\mathrm{direct}}(L)
$$

from the coupled system. The finite-difference reference computes

$$
G_{\mathrm{FD}}(L)
\approx
\frac{J(L,\omega+\Delta\omega)-J(L,\omega-\Delta\omega)}{2\Delta\omega},
$$

for a small but not excessively small $\Delta\omega$.

The test then compares:

- $G_{\mathrm{direct}}$ against $G_{\mathrm{FD}}$
- the PMD generators built from each
- the resulting DGD values

This is a regression test, not the fundamental truth oracle. The direct sensitivity method is the one the code is designed to trust; finite differencing is used here as a controlled cross-check in a benign regime.

Subroutines exercised:
`_propagate_piecewise_sensitivity`, `_propagate_piecewise`, `pmd_generator`, `dgd`

## What these tests establish, and what they do not

The strongest tests in these two files are the ones with exact analytic answers or exact invariance statements. They establish:

- correct breakpoint bookkeeping
- correct Jones-matrix multiplication order
- correct normalization of `pmd_generator` and `dgd`
- absence of spurious DGD when $K_\omega=0$
- agreement of the direct sensitivity solver with a finite-difference reference in a regime where the latter is trustworthy

They do not, by themselves, prove that every bend or twist constitutive law in the model is the final law for every real fiber experiment. A unit test can show that the solver reproduces a chosen model correctly. It cannot, by itself, prove that the chosen model is the unique correct physical model of the laboratory system.
