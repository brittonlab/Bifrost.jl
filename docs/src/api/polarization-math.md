# [Polarization](@id polarization-math)

The module `Bifrost.PolarizationMath`: polarization states, the operators that act on
them, and the conversions among their descriptions. Its conventions for the sign of time,
handedness, and the Stokes parameters are on the [Conventions](@ref conventions) page.

A state is a [`JonesVector`](@ref), a [`StokesVector`](@ref), a [`DeltaPhiState`](@ref),
an [`AzimuthEllipticity`](@ref), or a [`CoherencyMatrix`](@ref). An operator is a
[`JonesMatrix`](@ref) or a [`MuellerMatrix`](@ref). The functions [`jones`](@ref),
[`stokes`](@ref), [`mueller`](@ref), [`delta_phi`](@ref), [`coherency`](@ref), and
[`azimuth_ellipticity`](@ref) convert among them, and `*` applies an operator to a state
or to another operator.

A `JonesVector`, `StokesVector`, `JonesMatrix`, `CoherencyMatrix`, or `MuellerMatrix` is an
array, so it is indexed, sliced, and passed to `LinearAlgebra` as any vector or matrix is:
`J[1, 2]` is the entry in row 1, column 2, and `det(J)`, `tr(J)`, `S[2:4]`, and `J ≈ K`
work as written. Each is built from one array, as in `JonesMatrix([a b; c d])`. The
products between these types are listed under [`PolOperator`](@ref); any other arithmetic,
such as a sum or a scalar multiple, returns a plain matrix or vector. A coherency matrix
`ρ` is transformed by an element with `coherency(ρ, J)` or `coherency(ρ, M)`, not by `*`.

Every constructor, conversion, and operator accepts uncertain values, with two exceptions.
`jones` of an uncertain `MuellerMatrix` silently drops the spread, and returns the Jones
matrix of the mean, with an arbitrary common phase as for any Mueller matrix.
[`mueller_to_axis_angle`](@ref) keeps the spread, but checks the mean, and the mean of a
spread of rotations is not a rotation. A rotation whose angle has a standard deviation of
about 1e-5 rad passes both checks; `mueller_to_axis_angle` stops with an `ArgumentError`
from about 1e-4 rad, and `jones` from about 1e-3 rad.

## Canonical states and elements

The six canonical states, `H`, `V`, `D`, `A`, `R`, and `L`, and the ideal elements
`linear_polarizer`, `retarder`, `qwp`, `hwp`, `rotator`, and `rotator_random` are in the
module `Bifrost.PolarizationMath.Canonical`. Call them as `Canonical.H()`, or bring them
into scope with `using Bifrost.PolarizationMath.Canonical`.

| State        | `JonesVector` | `StokesVector` (S1,S2,S3) | `DeltaPhiState` (θ,ϕ) | `AzimuthEllipticity` (ψ,χ) |
|--------------|---------------|---------------------------|-----------------------|----------------------------|
| Horizontal   | `(1, 0)`            | `(+1, 0, 0)`  | `(0, ϕ)`, ϕ irrelevant    | `(0, 0)`     |
| Vertical     | `(0, 1)`            | `(−1, 0, 0)`  | `(π/2, ϕ)`, ϕ irrelevant  | `(π/2, 0)`   |
| +45° linear  | `(1, 1)/√2`         | `(0, +1, 0)`  | `(π/4, 0)`                | `(π/4, 0)`   |
| −45° linear  | `(1, −1)/√2`        | `(0, −1, 0)`  | `(π/4, ±π)`, the same state | `(−π/4, 0)`  |
| Right circular | `(1, −i)/√2`      | `(0, 0, +1)`  | `(π/4, +π/2)`             | `(0, +π/4)`  |
| Left circular  | `(1, i)/√2`       | `(0, 0, −1)`  | `(π/4, −π/2)`             | `(0, −π/4)`  |

## Validity checks

Each representation enforces what physically constrains it, and nothing more:

- `StokesVector` requires `S0 ≥ √(S1²+S2²+S3²)` (degree of polarization ≤ 1).
- `CoherencyMatrix` requires a Hermitian, positive-semidefinite matrix.
- `JonesVector` is unconstrained: any nonzero complex 2-vector is a valid fully
  polarized state, and its magnitude carries power, so normalization is not
  forced.
- Jones and Mueller matrices are *not* required to be unitary — lossy elements
  such as `linear_polarizer` are valid by design. Pass the option `:is_unitary`
  to a matrix constructor (`JonesMatrix(m, :is_unitary)`, likewise `MuellerMatrix`
  and `CoherencyMatrix`) to test unitarity opt-in: it returns the matrix when
  unitary and `false` otherwise. `JonesMatrix(m, :det_is_unity)` likewise tests
  `det J = 1`. Options stack, and all must pass: `JonesMatrix(m, :is_unitary,
  :det_is_unity)` tests SU(2) membership, as `rotator!` requires.
- Acting a `MuellerMatrix` on a state enforces the **Cloude criterion**: the 4×4
  Hermitian coherency matrix associated with `M` must be positive semidefinite.
  This rejects physically unrealizable Mueller matrices while still allowing a
  polarizer to raise the degree of polarization of unpolarized light.

## Eigenpolarizations

A lossless element, or a whole fiber, returns two orthogonal states unchanged up to a
phase: its eigenpolarizations. The slow state gains a phase over the fast state, the
retardance ``δ``, and on the Poincaré sphere the element turns every state by ``δ`` about
the Stokes vector of the fast state. A Jones matrix fixes the retardance only up to a
multiple of ``2π`` and a sign, so Bifrost takes it between 0 and π: an element whose
retardance lies between π and 2π is reported with ``2π - δ``, and its two states trade
labels.

[`eigenpolarizations`](@ref) returns both states with their eigenvalues. For an uncertain
fiber, each sample keeps its own fast and slow states. A general eigensolver, by
contrast, orders the two eigenvalues by a rule with no physical meaning, sample by
sample, and can swap them in some samples. A lossy element, such as a polarizer, has no
fast or slow state, and `eigenpolarizations` refuses it.

The spun fiber below has a fast state whose Stokes vector lies near the north pole of the
Poincaré sphere, close to right-circular light:

```@example eigenpolarizations
using Bifrost

xs = SMF28(; ellipticity_axis_ratio = 1.02)
path = PathModel()
straight!(path; length = 0.08, meta = [Nickname("lead-in")])
bend!(path; radius = 0.06, angle = π / 2, axis_angle = π / 6)
straight!(path; length = 0.06, twist = 3.0)
labframe!(path)
model = FiberModel(path; cross_section = xs, T_ref_K = 297.15, spin = 2π)
fiber = solve(model)
problem = PropagationProblem(fiber, 1550e-9; quantities = (:J,))
solution = solve(problem)
(; fast, slow) = eigenpolarizations(solution.J)
stokes(fast.state)
```

The retardance, in radians, is the phase of the ratio of the two eigenvalues:

```@example eigenpolarizations
angle(slow.eigenvalue / fast.eigenvalue)
```

## Names

```@autodocs
Modules = [Bifrost.PolarizationMath]
Order = [:type, :function, :constant]
Filter = api_entry
```

```@autodocs
Modules = [Bifrost.PolarizationMath.Canonical]
Filter = api_entry
```
