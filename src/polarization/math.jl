# Jones, Stokes, Mueller, coherency, and Poincaré
# representations with a narrow conversion API and cross-formalism operators.
#
# The optical conventions are stated once, in the module docstring below.
# Partial polarization is allowed here (S0 ≥ √(S1² + S2² + S3²)) but is not
# supported in other parts of the Bifrost API.

import Base: *

"""
    PolarizationMath

Jones, Stokes, Mueller, coherency, and Poincaré representations of polarization.

# Conventions

This is the single statement of Bifrost's optical conventions. The fiber generators
([`Bifrost.FiberPath`](@ref)), the docs, and the tests cite it rather than restating it.

- **Time dependence `e^{−iωt}`.** A Jones vector `(Ex, Ey)` holds the complex
  amplitudes of the real field `Re[(Ex, Ey) e^{i(kz − ωt)}]`. Propagating a distance
  `s` with propagation constant `β` multiplies an amplitude by `e^{+iβs}`, so a slow
  (higher-`β`) axis gains phase relative to a fast one.
- **Handedness is judged looking toward the source** ([bibkey:born1999a](@cite), §1.4):
  right-circular light rotates clockwise. Hence `R() = [1, −i]/√2` and `L() = [1, i]/√2`.
- **Stokes parameters**, with `S3 = I_R − I_L`:

      S0 = |Ex|² + |Ey|²        S1 = |Ex|² − |Ey|²
      S2 = 2 Re(Ex Ey*)         S3 = +2 Im(Ex Ey*)

  Right-circular light is the Poincaré north pole: `S3 = +1`, ellipticity `+π/4`.
- **Field-defined parameters.** [`AzimuthEllipticity`](@ref) and
  [`DeltaPhiState`](@ref) are defined by the real field, so their parameters do not
  depend on the time sign.
- **Other references.** A reference using `e^{+iωt}` (pypolar's default, for one)
  writes every Jones vector and matrix as the complex conjugate of the one here;
  Stokes and Mueller quantities agree.

Enforced by the T-PHYSICS tests "handedness from the real field's rotation" and
"DeltaPhiState canonical values" (`test/test_polarization_math.jl`) and by the
quarter-wave fiber test in `test/test_birefringence_signs.jl`.
"""
PolarizationMath

# ---------------------
# Element-type helpers
# ---------------------

_complexify(x::Number) = complex(float(x))

# Promote a (possibly heterogeneous) tuple of reals to a homogeneous
# `NTuple{N,T}`.
function _real_ntuple(t::NTuple{N,Real}) where {N}
    f = map(float, t)
    T = mapreduce(typeof, promote_type, f)
    return map(x -> convert(T, x), f)
end

# `A` with one complex element type `Complex{T}`, `T` chosen by promotion, so mixed real,
# complex and `Particles` entries are accepted. `Tuple(A)` is column-major, as is the
# `similar_type` constructor, so entries keep their places.
function _complex_promoted(A::StaticArray)
    c = map(_complexify, Tuple(A))
    T = mapreduce(x -> real(typeof(x)), promote_type, c)
    return similar_type(A, Complex{T})(map(x -> convert(Complex{T}, x), c))
end

# `A` with one real element type, chosen by promotion.
function _real_promoted(A::StaticArray)
    f = map(float, Tuple(A))
    T = mapreduce(typeof, promote_type, f)
    return similar_type(A, T)(map(x -> convert(T, x), f))
end

# A constructor's input as an `SArray` of `dims`, or a `DimensionMismatch` naming the type.
function _static_input(P::Type, A::AbstractArray, dims::Tuple)
    size(A) == dims || throw(DimensionMismatch(
        "$(nameof(P)) takes an array of size $(join(dims, '×')); got size " *
        "$(join(size(A), '×'))."))
    return SArray{Tuple{dims...}}(A)
end

# ---------------------------------------------------------------------------
# Pauli matrices
# ---------------------------------------------------------------------------

"""
    PauliMatrices{T}

The four 2×2 Pauli matrices `(I, X, Y, Z)`, each an `SMatrix`. The constant
[`PAULI`](@ref) holds the standard `Float64` set. The Stokes ordering `(I, Z, X, Y)` used
by the Jones↔Mueller and Jones↔Stokes maps is available through the internal accessor
used by `mueller`.
"""
struct PauliMatrices{T<:Real}
    I::SMatrix{2,2,Complex{T},4}
    X::SMatrix{2,2,Complex{T},4}
    Y::SMatrix{2,2,Complex{T},4}
    Z::SMatrix{2,2,Complex{T},4}
end

"""
    PAULI

Standard `Float64` [`PauliMatrices`](@ref): `PAULI.I`, `PAULI.X`, `PAULI.Y`,
`PAULI.Z`.
"""
const PAULI = PauliMatrices{Float64}(
    SA{ComplexF64}[1 0; 0 1],
    SA{ComplexF64}[0 1; 1 0],
    SA{ComplexF64}[0 -im; im 0],
    SA{ComplexF64}[1 0; 0 -1],
)

# Pauli matrices in Stokes order (I, Z, X, −Y): σ_k with Sₖ = Tr(σ_k ρ) yields
# (S0, S1, S2, S3) in the module-docstring convention; −Y carries S3 = +2 Im(Ex Ey*).
_pauli_stokes() = (PAULI.I, PAULI.Z, PAULI.X, -PAULI.Y)

# Numerical matrix queries use the same worst-sample unitarity criterion as the
# JonesMatrix gate and reject deviations above the guard. A deviation below the
# guard is rounding, which reaches ~1e-13 over a long propagation, and passes
# silently. Float32 inputs need a larger roundoff allowance.
_matrix_eps(x::Real) = eps(float(_mcm_is_particles(x) ? eltype(x.particles) : typeof(x)))

# The coarsest rounding unit among the real and imaginary parts of a matrix's entries.
_matrix_precision(m) = maximum(x -> max(_matrix_eps(real(x)), _matrix_eps(imag(x))), m)

function _check_query_unitary(J::AbstractMatrix)
    size(J) == (2, 2) || throw(DimensionMismatch("Jones matrix must be 2×2"))
    m = map(complex, SMatrix{2,2}(J))
    deviation = _unitary_deviation2(m)
    reject_at = max(_MATRIX_GATE_GUARD, 256 * _matrix_precision(m))
    isfinite(deviation) && deviation <= reject_at ||
        throw(ArgumentError("Jones matrix is not unitary (worst deviation $deviation, limit $reject_at)"))
    return nothing
end

"""
    dgd(J, J_dw)

Differential group delay in seconds from a unitary 2×2 Jones matrix `J` and
its angular-frequency derivative `J_dw`. Particle-valued entries retain their
sample correspondence. Throws an `ArgumentError` when the worst entry of
``J^\\dagger J - I`` exceeds 1e-9, or 256 machine epsilons of the entry type if
that is larger.
"""
function dgd(J::AbstractMatrix, J_dw::AbstractMatrix)
    _check_query_unitary(J)
    size(J_dw) == (2, 2) || throw(DimensionMismatch("Jones derivative must be 2×2"))
    return _dgd_unchecked(J, J_dw)
end

_dgd_unchecked(J, J_dw) = _dgd_from_hermitian(-im * _solve_2x2(J, J_dw))

# The Hermitian part has eigenvalue spread √((a-d)² + 4|b|²). Computing
# the diagonal difference first avoids cancellation from a large common delay.
function _dgd_from_hermitian(H::AbstractMatrix)
    diagonal_difference = real(H[1, 1]) - real(H[2, 2])
    off_diagonal = (H[1, 2] + conj(H[2, 1])) / 2
    return sqrt(diagonal_difference^2 + 4 * abs2(off_diagonal))
end

"""
    phase_differential(J)

Principal differential phase in radians, in `[0, π]`, for a unitary 2×2 Jones
matrix. Particle-valued entries retain their sample correspondence. Rejects a
nonunitary `J` as [`dgd`](@ref) does.
"""
function phase_differential(J::AbstractMatrix)
    _check_query_unitary(J)
    # For a unitary 2×2 matrix, the eigenphase separation δ satisfies
    # |tr(J)| = 2cos(δ/2) and the traceless norm below = 2sin(δ/2).
    sine = sqrt(abs2(J[1, 1] - J[2, 2]) + 4 * abs2(J[1, 2]))
    cosine = abs(J[1, 1] + J[2, 2])
    return 2 * atan(sine, cosine)
end

# ---------------------------------------------------------------------------
# Concrete representations
# ---------------------------------------------------------------------------

# The array-valued types are StaticArrays, read as `x[i]` and `J[i, j]`; `_data` holds
# their entries. Each is built from one array. StaticArrays' generic constructors fill a
# flat argument list column-major, so a flat `JonesMatrix(a, b, c, d)` would build the
# transpose of its row-by-row reading: `_refuse_flat` rejects every flat and tuple form.

"""
    JonesVector(v)

Fully polarized state with complex field amplitudes `[Ex, Ey]`, from any 2-element vector
`v`, as in `JonesVector([1, im] / √2)`. Its entries are `x[1]` and `x[2]`.
"""
struct JonesVector{T<:Real} <: StaticVector{2,Complex{T}}
    _data::SVector{2,Complex{T}}
    JonesVector{T}(data::SVector{2,Complex{T}}) where {T<:Real} = new{T}(data)
end

JonesVector(v::AbstractArray) = _jones_vector(_static_input(JonesVector, v, (2,)))
JonesVector(v::StaticArray) = _jones_vector(_static_input(JonesVector, v, (2,)))
_jones_vector(v::SVector{2}) = (c = _complex_promoted(v); JonesVector{real(eltype(c))}(c))

# A matrix-construction option, as a Symbol or as a string from a caller without Symbols.
const _MatrixOption = Union{Symbol,AbstractString}

"""
    JonesMatrix(m)
    JonesMatrix(m, opts...)

2×2 complex Jones operator from any 2×2 matrix `m`, as in `JonesMatrix([a b; c d])`. Its
entries are `J[i, j]`.

With options the constructor returns the matrix when it passes every one and `false`
otherwise: `:is_unitary` tests `J†J = I`, `:det_is_unity` tests `det J = 1`; each may
also be a string. They are opt-in, not enforced, because lossy elements are valid Jones
matrices: [`Canonical.linear_polarizer`](@ref) is a singular, non-unitary projector by
design.
`JonesMatrix(m, :is_unitary, :det_is_unity)` tests SU(2) membership: a lossless element
with no global phase.
"""
struct JonesMatrix{T<:Real} <: StaticMatrix{2,2,Complex{T}}
    _data::SMatrix{2,2,Complex{T},4}
    JonesMatrix{T}(data::SMatrix{2,2,Complex{T},4}) where {T<:Real} = new{T}(data)
end

JonesMatrix(m::AbstractArray) = _jones_matrix(_static_input(JonesMatrix, m, (2, 2)))
JonesMatrix(m::StaticArray) = _jones_matrix(_static_input(JonesMatrix, m, (2, 2)))
JonesMatrix(m::AbstractArray, opt::_MatrixOption, opts::_MatrixOption...) =
    _matrix_option(JonesMatrix(m), opt, opts...)
_jones_matrix(m::SMatrix{2,2}) =
    (c = _complex_promoted(m); JonesMatrix{real(eltype(c))}(c))

"""
    StokesVector(v)

Stokes vector `[S0, S1, S2, S3]` from any 4-element real vector `v`, as in
`StokesVector([1, 0.3, 0, 0])`. Its entries are `S[1]` to `S[4]`. Partial polarization is
allowed; the constructor requires `S0 ≥ √(S1² + S2² + S3²)`.
"""
struct StokesVector{T<:Real} <: StaticVector{4,T}
    _data::SVector{4,T}
    function StokesVector{T}(data::SVector{4,T}) where {T<:Real}
        _check_stokes(data)
        return new{T}(data)
    end
end

StokesVector(v::AbstractArray) = _stokes_vector(_static_input(StokesVector, v, (4,)))
StokesVector(v::StaticArray) = _stokes_vector(_static_input(StokesVector, v, (4,)))
_stokes_vector(v::SVector{4}) = (r = _real_promoted(v); StokesVector{eltype(r)}(r))

# Worst-case (over the ensemble) physical-realizability check.
function _check_stokes(v::SVector{4,<:Real})
    S0, S1, S2, S3 = v
    pol = sqrt(S1^2 + S2^2 + S3^2)
    slack = 1e-9 * (1 + _mcm_pmax(abs(S0)))
    if _mcm_pmax(pol - S0) > slack
        throw(ArgumentError(
            "Invalid Stokes vector: S0 = $S0 < ‖(S1, S2, S3)‖ = $pol " *
            "(degree of polarization would exceed 1)."))
    end
    return nothing
end

"""
    MuellerMatrix(m)
    MuellerMatrix(m, :is_unitary)

4×4 real Mueller operator from any 4×4 real matrix `m`. Its entries are `M[i, j]`.

With the option `:is_unitary`, a `Symbol` or a string, the constructor returns the
matrix when it is unitary — for a real Mueller matrix, orthogonal (`MᵀM = I`), the image
of a lossless retarder — and `false` otherwise.
"""
struct MuellerMatrix{T<:Real} <: StaticMatrix{4,4,T}
    _data::SMatrix{4,4,T,16}
    MuellerMatrix{T}(data::SMatrix{4,4,T,16}) where {T<:Real} = new{T}(data)
end

MuellerMatrix(m::AbstractArray) = _mueller_matrix(_static_input(MuellerMatrix, m, (4, 4)))
MuellerMatrix(m::StaticArray) = _mueller_matrix(_static_input(MuellerMatrix, m, (4, 4)))
MuellerMatrix(m::AbstractArray, opt::_MatrixOption, opts::_MatrixOption...) =
    _matrix_option(MuellerMatrix(m), opt, opts...)
_mueller_matrix(m::SMatrix{4,4}) = (r = _real_promoted(m); MuellerMatrix{eltype(r)}(r))

"""
    DeltaPhiState(θ, ϕ)

Pure polarization state in the H/V Jones basis with global phase fixed so that
the H component is real and non-negative:

    |ψ⟩ = cos(θ)|H⟩ + exp(−im*ϕ) sin(θ)|V⟩.

Use this when you want a minimal, physically interpretable parameterization of a
pure polarization state. The real parameter `θ` sets the H/V amplitude ratio,
while the real parameter `ϕ` is the phase lead of the V oscillation over the H
oscillation: the real field is `(cos θ cos(ωt), sin θ cos(ωt + ϕ))`. ϕ is
defined by the physical field, not by the Jones amplitudes, so under the
e^{−iωt} convention of [`Bifrost.PolarizationMath`](@ref) `ϕ = arg(EH) − arg(EV)`,
and `ϕ = +π/2` (V leads H by a quarter period) is right-circular.

`θ ∈ [0, π/2]` is enforced. `ϕ` may be any real number.

At `θ = 0` or `θ = π/2`, `ϕ` is physically undefined (it multiplies a zero
component) but is still stored as given.

The corresponding normalized Stokes vector is

    (S1, S2, S3) =
        (cos(2θ), sin(2θ)cos(ϕ), sin(2θ)sin(ϕ)),

using the file-header convention `S3 = +2 Im(Ex Ey*)`. Hence `2θ` is the polar
angle from the `S1` axis on the Poincaré sphere, and `ϕ` is the azimuth about
that axis.

Angle conventions across this module agree for linear states: a `DeltaPhiState`
with `ϕ = 0` is the linear state whose physical axis lies at angle `θ` from
horizontal, so `DeltaPhiState(θ, 0)` equals the state transmitted by
[`Canonical.linear_polarizer`](@ref)`(θ)` and the fast-axis eigenpolarization of
[`Canonical.retarder`](@ref)`(θ, δ)`. Note the angles are *not* the same kind of object:
here `θ` is an amplitude angle whose Poincaré polar angle is `2θ`, whereas the
`θ` of `linear_polarizer`/`retarder` is a physical-space azimuth; the two
coincide numerically only on the linear (`ϕ = 0`) equator. The state phase `ϕ`
is likewise distinct from the retarder retardation `δ`.
"""
struct DeltaPhiState{T<:Real}
    θ::T
    ϕ::T
    function DeltaPhiState{T}(θ::T, ϕ::T) where {T<:Real}
        _check_delta_phi(θ)
        return new{T}(θ, ϕ)
    end
end

DeltaPhiState(θ::Real, ϕ::Real) =
    (p = _real_ntuple((θ, ϕ)); DeltaPhiState{eltype(p)}(p...))

function _check_delta_phi(θ::Real)
    slack = 1e-9
    if _mcm_pmin(θ) < -slack || _mcm_pmax(θ) > π / 2 + slack
        throw(ArgumentError(
            "Invalid DeltaPhiState: θ = $θ outside [0, π/2] (θ is the H/V " *
            "amplitude angle; ϕ may be any real)."))
    end
    return nothing
end

"""
    AzimuthEllipticity(azimuth, ellipticity)

Pure state described by the polarization ellipse: `azimuth` ψ (orientation of
the major axis from horizontal) and `ellipticity` χ, with the Poincaré mapping
longitude `2ψ` and latitude `2χ`. Right-circular has χ = +π/4.
"""
struct AzimuthEllipticity{T<:Real}
    azimuth::T
    ellipticity::T
end

AzimuthEllipticity(ψ::Real, χ::Real) =
    (p = _real_ntuple((ψ, χ)); AzimuthEllipticity{eltype(p)}(p...))

"""
    CoherencyMatrix(m)
    CoherencyMatrix(m, :is_unitary)

2×2 Hermitian coherency (polarization density) matrix `ρ[a, b] = ⟨Eₐ Eᵦ*⟩` from any 2×2
matrix `m`, as in `CoherencyMatrix([Jxx Jxy; Jyx Jyy])`. The bridge between Jones states
and partially polarized Stokes vectors: a rank-1 matrix is a pure state, lower rank is
partial.

With the option `:is_unitary`, a `Symbol` or a string, the constructor returns the
matrix when it is unitary (`ρ†ρ = I`, which for a Hermitian positive-semidefinite
coherency matrix means `ρ = I`) and `false` otherwise.
"""
struct CoherencyMatrix{T<:Real} <: StaticMatrix{2,2,Complex{T}}
    _data::SMatrix{2,2,Complex{T},4}
    function CoherencyMatrix{T}(data::SMatrix{2,2,Complex{T},4}) where {T<:Real}
        _check_coherency(data)
        return new{T}(data)
    end
end

CoherencyMatrix(m::AbstractArray) =
    _coherency_matrix(_static_input(CoherencyMatrix, m, (2, 2)))
CoherencyMatrix(m::StaticArray) =
    _coherency_matrix(_static_input(CoherencyMatrix, m, (2, 2)))
CoherencyMatrix(m::AbstractArray, opt::_MatrixOption, opts::_MatrixOption...) =
    _matrix_option(CoherencyMatrix(m), opt, opts...)
_coherency_matrix(m::SMatrix{2,2}) =
    (c = _complex_promoted(m); CoherencyMatrix{real(eltype(c))}(c))

# The array-valued representations, and the StaticArrays interface they share.
const _PolarizationArray =
    Union{JonesVector,JonesMatrix,StokesVector,MuellerMatrix,CoherencyMatrix}

Base.@propagate_inbounds Base.getindex(x::_PolarizationArray, i::Int) =
    getfield(x, :_data)[i]
Base.Tuple(x::_PolarizationArray) = Tuple(getfield(x, :_data))

# StaticArrays builds these from a tuple of the input's own type, the form refused below.
# Each result is a valid value of the type: no light, a blocking element, or the identity.
Base.copy(x::_PolarizationArray) = x
Base.zero(x::_PolarizationArray) = _rewrap(x, zero(getfield(x, :_data)))
Base.one(x::Union{JonesMatrix,MuellerMatrix,CoherencyMatrix}) =
    _rewrap(x, one(getfield(x, :_data)))
_rewrap(::JonesVector, data) = JonesVector(data)
_rewrap(::JonesMatrix, data) = JonesMatrix(data)
_rewrap(::StokesVector, data) = StokesVector(data)
_rewrap(::MuellerMatrix, data) = MuellerMatrix(data)
_rewrap(::CoherencyMatrix, data) = CoherencyMatrix(data)

for (P, form) in ((:JonesVector, "JonesVector([Ex, Ey])"),
                  (:JonesMatrix, "JonesMatrix([a b; c d])"),
                  (:StokesVector, "StokesVector([S0, S1, S2, S3])"),
                  (:MuellerMatrix, "MuellerMatrix(m) with m a 4×4 matrix"),
                  (:CoherencyMatrix, "CoherencyMatrix([Jxx Jxy; Jyx Jyy])"))
    @eval $P(args...) = _refuse_flat($P, $form, args)
    @eval $P{T}(args...) where {T} = _refuse_flat($P, $form, args)
end

function _refuse_flat(P, form, args)
    types = join((string(typeof(a)) for a in args), ", ")
    throw(ArgumentError("$(nameof(P)) takes one array, as in $form, followed by any " *
                        "options; got ($types)."))
end

"""
    PolState

The polarization-state types: [`JonesVector`](@ref), [`StokesVector`](@ref),
[`DeltaPhiState`](@ref), [`AzimuthEllipticity`](@ref) and [`CoherencyMatrix`](@ref).
"""
const PolState = Union{JonesVector,StokesVector,DeltaPhiState,AzimuthEllipticity,
                       CoherencyMatrix}

# The products of two polarization types, as `(left, right) => result type`. Every other
# pair of these types throws a `PolarizationProductError`.
const _POLARIZATION_PRODUCTS = (
    (JonesMatrix, JonesVector) => JonesVector,
    (JonesMatrix, StokesVector) => StokesVector,
    (JonesMatrix, DeltaPhiState) => JonesVector,
    (JonesMatrix, AzimuthEllipticity) => JonesVector,
    (JonesMatrix, JonesMatrix) => JonesMatrix,
    (MuellerMatrix, JonesVector) => StokesVector,
    (MuellerMatrix, StokesVector) => StokesVector,
    (MuellerMatrix, DeltaPhiState) => StokesVector,
    (MuellerMatrix, AzimuthEllipticity) => StokesVector,
    (MuellerMatrix, MuellerMatrix) => MuellerMatrix,
)

"""
    PolOperator

The polarization-operator types: [`JonesMatrix`](@ref) and [`MuellerMatrix`](@ref). An
operator acts on a state, or on another operator, by `*`:

| Product | Result |
| :--- | :--- |
$(join(("| `$(nameof(l)) * $(nameof(r))` | `$(nameof(t))` |"
        for ((l, r), t) in _POLARIZATION_PRODUCTS), "\n"))

A Jones matrix acts on a Stokes vector through its Mueller matrix. A coherency matrix `ρ`
is transformed by [`coherency`](@ref)`(ρ, J)` or `coherency(ρ, M)`, not by `*`. Any other
product of two polarization types throws a [`PolarizationProductError`](@ref). Other
arithmetic, such as a sum, a scalar multiple, `adjoint`, or a product with a plain array,
returns a plain `SMatrix` or `SVector`; a difference of two Stokes vectors need not be one.
"""
const PolOperator = Union{JonesMatrix,MuellerMatrix}

"""
    PolarizationProductError(left, right)

The product `left * right` of two polarization types does not exist; `left` and `right`
are the operands' types. [`PolOperator`](@ref) lists the products that do.
"""
struct PolarizationProductError <: Exception
    left::Type
    right::Type
end

function Base.showerror(io::IO, e::PolarizationProductError)
    print(io, "PolarizationProductError: no product ", nameof(e.left), " * ",
          nameof(e.right), "; the products of polarization types are listed in the ",
          "PolOperator docstring.")
    e.left <: PolOperator && e.right <: CoherencyMatrix &&
        print(io, " Transform a coherency matrix ρ by an element with coherency(ρ, op).")
end

function _check_coherency(m::SMatrix{2,2,<:Complex})
    Jxx, Jxy, Jyx, Jyy = m[1, 1], m[1, 2], m[2, 1], m[2, 2]
    herm = max(_mcm_pmax(abs(Jxy - conj(Jyx))),
               _mcm_pmax(abs(imag(Jxx))), _mcm_pmax(abs(imag(Jyy))))
    if herm > 1e-9
        throw(ArgumentError("Coherency matrix is not Hermitian (off by ≈ $herm)."))
    end
    # A 2×2 Hermitian matrix is positive-semidefinite iff trace ≥ 0 and det ≥ 0.
    tr_ρ = real(Jxx) + real(Jyy)
    det_ρ = real(Jxx) * real(Jyy) - abs2(Jxy)
    if _mcm_pmin(tr_ρ) < -1e-9 || _mcm_pmin(det_ρ) < -1e-9
        throw(ArgumentError(
            "Coherency matrix is not positive-semidefinite (trace or det < 0)."))
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Optional `:is_unitary` / `:det_is_unity` matrix-construction gates
# ---------------------------------------------------------------------------

# Apply matrix-construction options: return the matrix when it passes every gate and
# `false` otherwise — opt-in because valid Jones and Mueller matrices need not be unitary
# (e.g. polarizers). Every option is evaluated, so an unknown one errors even after a
# failing gate. Each predicate reduces any Particles ensemble (worst case) before the
# scalar decision, so the gates lift through `MonteCarloMeasurements.Particles`.
function _matrix_option(M, opts::_MatrixOption...)
    passes = true
    for opt in opts
        passes &= _matrix_gate(M, opt)
    end
    return passes ? M : false
end

_matrix_gate(M, opt::AbstractString) = _matrix_gate(M, Symbol(opt))

function _matrix_gate(M, opt::Symbol)
    opt === :is_unitary && return _is_unitary(M)
    opt === :det_is_unity && return _det_is_unity(M)
    throw(ArgumentError(
        "Unknown matrix-construction option $(repr(opt)); the options are :is_unitary " *
        "and :det_is_unity."))
end

# Deviation from `m†m = I₂` of a 2×2 matrix, reduced over any Particles ensemble (worst
# case).
function _unitary_deviation2(m::AbstractMatrix)
    P = _mul22(m', m)
    return max(_mcm_pmax(abs(P[1, 1] - 1)), _mcm_pmax(abs(P[1, 2])),
               _mcm_pmax(abs(P[2, 1])), _mcm_pmax(abs(P[2, 2] - 1)))
end

# Deviation from `det m = 1` of a 2×2 matrix, reduced over any Particles ensemble. A
# lossless element with a global phase `e^{iφ}` is unitary but has `det = e^{2iφ}`, so
# SU(2) membership needs both gates.
_det_deviation2(m::AbstractMatrix) = _mcm_pmax(abs(_det22(m) - 1))

# `det` of a 2×2, written out: branch-free, so it lifts through Particles.
_det22(m::AbstractMatrix) = m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1]

# The gates' tolerance. A guard, arbitrary: it separates rounding (~1e-16 per entry of a
# constructed element) from a genuinely lossy or misnormalized matrix.
const _MATRIX_GATE_GUARD = 1e-9

_is_unitary2(m::AbstractMatrix) = _unitary_deviation2(m) <= _MATRIX_GATE_GUARD

_is_unitary(J::JonesMatrix) = _is_unitary2(J)

_det_is_unity(J::JonesMatrix) = _det_deviation2(J) <= _MATRIX_GATE_GUARD
_det_is_unity(M) = throw(ArgumentError(
    ":det_is_unity is a JonesMatrix option; got a $(nameof(typeof(M)))."))

# The SU(2) Jones matrix of a pure-retarder Mueller matrix. A Mueller matrix carries no
# global phase, so its Jones matrix is defined up to one; the SU(2) representative
# divides it out by `√det`, leaving the sign `±J`, which no observable sees. Throws
# unless the result reproduces `M` (to the unitarity guard), so a depolarizing,
# diattenuating or improper `M` is rejected rather than replaced by a nearby rotation.
function _jones_special_unitary(M::MuellerMatrix)
    J = jones(M)
    U = JonesMatrix(J / sqrt(_det22(J)))
    dev = maximum(x -> _mcm_pmax(abs(x)), mueller(U) - M)
    dev <= _MATRIX_GATE_GUARD || throw(ArgumentError(
        "MuellerMatrix is not a pure retarder (a rotation of the Poincaré sphere): " *
        "its SU(2) Jones matrix reproduces it only to $dev."))
    return U
end

# A Hermitian positive-semidefinite coherency matrix is unitary iff it is the
# identity; `ρ†ρ = ρ² = I` is the same 2×2 test.
_is_unitary(ρ::CoherencyMatrix) = _is_unitary2(ρ)

# A real Mueller matrix is unitary when it is orthogonal (`MᵀM = I`), the image
# of a lossless retarder.
function _is_unitary(M::MuellerMatrix)
    dev = 0.0
    for i in 1:4, j in 1:4
        gram = sum(M[k, i] * M[k, j] for k in 1:4)
        target = i == j ? one(eltype(M)) : zero(eltype(M))
        dev = max(dev, _mcm_pmax(abs(gram - target)))
    end
    return dev <= _MATRIX_GATE_GUARD
end

# ---------------------------------------------------------------------------
# Canonical states and optical elements (terse names kept in a submodule)
# ---------------------------------------------------------------------------

"""
    Canonical

Canonical fully polarized states (`H`, `V`, `D`, `A`, `R`, `L`) and ideal
optical elements (`linear_polarizer`, `retarder`, `qwp`, `hwp`) as
[`JonesVector`](@ref)s and [`JonesMatrix`](@ref)es. Bring them into scope with
`using Bifrost.PolarizationMath.Canonical`.
"""
module Canonical

using Random: AbstractRNG, Xoshiro, randn
using StaticArrays: SA
using ..PolarizationMath: JonesVector, JonesMatrix, _pauli_stokes
import ...Bifrost: _mcm_is_particles

export H, V, D, A, R, L, linear_polarizer, retarder, qwp, hwp, rotator, rotator_random

"""
    H()

Horizontal linear polarization, `[1, 0]`.
"""
H() = JonesVector(SA[1.0 + 0im, 0.0 + 0im])

"""
    V()

Vertical linear polarization, `[0, 1]`.
"""
V() = JonesVector(SA[0.0 + 0im, 1.0 + 0im])

"""
    D()

Diagonal (+45°) linear polarization, `[1, 1]/√2`.
"""
D() = JonesVector(SA[1 / sqrt(2) + 0im, 1 / sqrt(2) + 0im])

"""
    A()

Anti-diagonal (−45°) linear polarization, `[1, −1]/√2`.
"""
A() = JonesVector(SA[1 / sqrt(2) + 0im, -1 / sqrt(2) + 0im])

"""
    R()

Right-circular polarization, `[1, −i]/√2` (Stokes S3 = +1).
"""
R() = JonesVector(SA[1 / sqrt(2) + 0im, -im / sqrt(2)])

"""
    L()

Left-circular polarization, `[1, i]/√2` (Stokes S3 = −1).
"""
L() = JonesVector(SA[1 / sqrt(2) + 0im, im / sqrt(2)])

"""
    linear_polarizer(θ)

Jones matrix of an ideal linear polarizer with transmission axis at angle `θ`
from horizontal: the projector `[cos²θ  cosθ sinθ; cosθ sinθ  sin²θ]`. The axis
angle matches the linear-state convention of
[`Bifrost.PolarizationMath.DeltaPhiState`](@ref): the transmitted state is
`DeltaPhiState(θ, 0)`.
"""
function linear_polarizer(θ::Real)
    c = cos(θ)
    s = sin(θ)
    return JonesMatrix(SA[c^2 c*s; c*s s^2])
end

"""
    retarder(θ, δ)

Jones matrix of a linear retarder with fast axis at angle `θ` from horizontal
and retardation `δ` (the slow axis lags the fast axis by `δ`: in the e^{−iωt}
convention it gains phase `e^{+iδ/2}` and the fast axis `e^{−iδ/2}`). The global
phase is fixed so zero retardation is the identity. The fast-axis angle matches the
linear-state convention of [`Bifrost.PolarizationMath.DeltaPhiState`](@ref):
`DeltaPhiState(θ, 0)` is the fast-axis eigenpolarization. The retardation `δ`
is an element property, not the state phase `ϕ`.
"""
function retarder(θ::Real, δ::Real)
    c = cos(θ)
    s = sin(θ)
    e = exp(im * δ)
    m11 = c^2 + e * s^2
    m12 = (1 - e) * c * s
    m22 = s^2 + e * c^2
    pre = exp(-im * δ / 2)
    return JonesMatrix(pre * SA[m11 m12; m12 m22])
end

"""
    qwp(θ)

Quarter-wave plate (retardation π/2) with fast axis at angle `θ`.
"""
qwp(θ::Real) = retarder(θ, π / 2)

"""
    hwp(θ)

Half-wave plate (retardation π) with fast axis at angle `θ`.
"""
hwp(θ::Real) = retarder(θ, π)

"""
    rotator(α)

Jones matrix of the general lossless rotator named by the Czegledi 4-vector
`α = (α₀, α₁, α₂, α₃)`, a unit quaternion:

    J = α₀·I − i(α₁σ₁ + α₂σ₂ + α₃σ₃)

with `σ₁, σ₂, σ₃` the Pauli matrices of the Stokes parameters `S1, S2, S3` — the basis
[`mueller`](@ref Bifrost.PolarizationMath.mueller) uses, fixed by the conventions of
[`Bifrost.PolarizationMath`](@ref). `α` is normalized first, so its scale carries no
meaning; `(1, 0, 0, 0)` is the identity. The rotation of the Poincaré sphere is the one
`axis_angle_to_mueller(â, 2·acos(α₀))` names, with `â` the unit axis of
`(α₁, α₂, α₃)`; a linear [`retarder`](@ref)`(θ, δ)` is
`rotator((cos(δ/2), sin(δ/2)·cos 2θ, sin(δ/2)·sin 2θ, 0))`.

`det J = ‖α‖² = 1`, so `J` is in SU(2). Each entry is linear in `α`, with no `acos` and
no branch, so an uncertain `α` lifts through `Particles` entry by entry.
"""
function rotator(α)
    length(α) == 4 || throw(ArgumentError(
        "rotator: α is the Czegledi 4-vector and has 4 components, got $(length(α))."))
    α₀, α₁, α₂, α₃ = _unit_quaternion(α...)
    σ₀, σ₁, σ₂, σ₃ = _pauli_stokes()
    return JonesMatrix(α₀ * σ₀ - im * (α₁ * σ₁ + α₂ * σ₂ + α₃ * σ₃))
end

# Normalize a 4-vector to a unit quaternion. The norm is written out, not taken with
# `LinearAlgebra.norm`, whose max-abs rescaling compares values and would need
# `unsafe_comparisons` on a `Particles` α. The zero check branches on type, never on an
# uncertain value.
function _unit_quaternion(α₀, α₁, α₂, α₃)
    α₀, α₁, α₂, α₃ = promote(α₀, α₁, α₂, α₃)
    ν = sqrt(α₀^2 + α₁^2 + α₂^2 + α₃^2)
    !_mcm_is_particles(ν) && iszero(ν) && throw(ArgumentError(
        "rotator: α = (0, 0, 0, 0) names no rotation; it must be a non-zero 4-vector."))
    return (α₀ / ν, α₁ / ν, α₂ / ν, α₃ / ν)
end

"""
    rotator_random(rng)
    rotator_random(seed::Integer)

A [`rotator`](@ref) drawn uniformly (Haar measure on SU(2)) from `rng`, or from a
`Xoshiro` generator seeded with `seed`. A normalized 4-D Gaussian is uniform on the unit
3-sphere of quaternions, so the rotated Stokes vector of any fixed state is uniform on
the Poincaré sphere.
"""
rotator_random(rng::AbstractRNG) = rotator(Tuple(randn(rng, 4)))
rotator_random(seed::Integer) = rotator_random(Xoshiro(seed))

end # module Canonical

# ---------------------------------------------------------------------------
# Narrow conversion API: jones / stokes / mueller / delta_phi / coherency /
# azimuth_ellipticity
# ---------------------------------------------------------------------------

"""
    jones(x)

Return the [`JonesVector`](@ref) (for states) or [`JonesMatrix`](@ref) (for
operators) of `x`. Defined for pure states only: converting a partially
polarized [`StokesVector`](@ref) or non-rank-1 [`CoherencyMatrix`](@ref) throws
an `ArgumentError`. For a nondepolarizing [`MuellerMatrix`](@ref) the Jones
matrix is reconstructed by the Cloude coherency-eigenvector method.
"""
jones(x::JonesVector) = x
jones(x::JonesMatrix) = x

# ϕ is V's phase lead in the real field; e^{−iωt} makes it a Jones phase of −ϕ.
jones(x::DeltaPhiState) = JonesVector(SVector(complex(cos(x.θ)), exp(-im * x.ϕ) * sin(x.θ)))

function jones(x::AzimuthEllipticity)
    ψ, χ = x.azimuth, x.ellipticity
    Ex = cos(ψ) * cos(χ) + im * sin(ψ) * sin(χ)
    Ey = sin(ψ) * cos(χ) - im * cos(ψ) * sin(χ)
    return JonesVector(SVector(Ex, Ey))
end

function jones(x::StokesVector)
    Ex, Ey = jones(delta_phi(x))
    a = sqrt(x[1])
    return JonesVector(SVector(a * Ex, a * Ey))
end

function jones(M::MuellerMatrix)
    return JonesMatrix(_cloude_jones(M))
end

"""
    stokes(x)

Return the [`StokesVector`](@ref) of any state `x`, with `S3 = +2 Im(Ex Ey*)` (see
[`Bifrost.PolarizationMath`](@ref) for the conventions).
"""
stokes(x::StokesVector) = x

function stokes(x::JonesVector)
    Ex, Ey = x
    return StokesVector(SVector(
        abs2(Ex) + abs2(Ey),
        abs2(Ex) - abs2(Ey),
        2 * real(Ex * conj(Ey)),
        2 * imag(Ex * conj(Ey)),
    ))
end

stokes(x::DeltaPhiState) = stokes(jones(x))

function stokes(x::AzimuthEllipticity)
    ψ, χ = x.azimuth, x.ellipticity
    return StokesVector(SVector(one(ψ), cos(2χ) * cos(2ψ), cos(2χ) * sin(2ψ), sin(2χ)))
end

function stokes(ρ::CoherencyMatrix)
    Jxx, Jxy, Jyx, Jyy = ρ[1, 1], ρ[1, 2], ρ[2, 1], ρ[2, 2]
    return StokesVector(SVector(
        real(Jxx + Jyy),
        real(Jxx - Jyy),
        real(Jxy + Jyx),
        real(im * (Jyx - Jxy)),
    ))
end

"""
    mueller(x)

Return the [`MuellerMatrix`](@ref) of an operator. For a [`JonesMatrix`](@ref)
`J` it is `Mᵢⱼ = ½ Tr(σᵢ J σⱼ J†)` in the Stokes Pauli basis, valid for
non-unitary `J` (e.g. polarizers).
"""
mueller(M::MuellerMatrix) = M

function mueller(J::JonesMatrix)
    σ = _pauli_stokes()
    entry(i, j) = real(0.5 * tr(_mul22(_mul22(_mul22(σ[i], J), σ[j]), J')))
    return MuellerMatrix(@SMatrix [entry(i, j) for i in 1:4, j in 1:4])
end

"""
    delta_phi(x)

Return the [`DeltaPhiState`](@ref) `(θ, ϕ)` of a pure state `x`.
"""
delta_phi(x::DeltaPhiState) = x

function delta_phi(x::JonesVector)
    Ex, Ey = x
    θ = atan(abs(Ey), abs(Ex))
    ϕ = angle(Ex) - angle(Ey)   # V's phase lead; see DeltaPhiState
    return DeltaPhiState(θ, ϕ)
end

# The Poincaré polar angle 2θ from S1 and the azimuth ϕ about it, each read with atan:
# the amplitude form |Ex| = √((S0 + S1)/2) cancels to rounding within rounding of V.
function delta_phi(x::StokesVector)
    S0, S1, S2, S3 = x
    pol = sqrt(S1^2 + S2^2 + S3^2)
    if _mcm_pmax(abs(pol - S0)) > 1e-9 * (1 + _mcm_pmax(abs(S0)))
        throw(ArgumentError(
            "Only fully polarized Stokes vectors have a Jones vector " *
            "(degree of polarization < 1)."))
    end
    return DeltaPhiState(atan(sqrt(S2^2 + S3^2), S1) / 2, atan(S3, S2))
end
delta_phi(x::AzimuthEllipticity) = delta_phi(jones(x))
delta_phi(ρ::CoherencyMatrix) = delta_phi(jones(ρ))

"""
    coherency(x)
    coherency(ρ, J)
    coherency(ρ, M)

Return the [`CoherencyMatrix`](@ref) `ρ` of a state `x`: `ρ = |E⟩⟨E|` for a
Jones vector and `ρ = ½ Σ Sᵢ σᵢ` for a Stokes vector (so `stokes(coherency(s))
== s`).

With an element, return the coherency matrix of `ρ` after it, for any `ρ`, pure or
partially polarized: `J ρ J†` for a [`JonesMatrix`](@ref) `J`, and the coherency matrix of
`M * stokes(ρ)` for a [`MuellerMatrix`](@ref) `M`.

A coherency matrix is transformed only here, not by `*`. `J * ρ` would read as the matrix
product `J ρ`, which is not the transformed state, and `M * ρ` would hide a conversion to
Stokes parameters, so both throw a [`PolarizationProductError`](@ref).
"""
coherency(ρ::CoherencyMatrix) = ρ

function coherency(x::JonesVector)
    Ex, Ey = x
    return CoherencyMatrix(SA[Ex*conj(Ex) Ex*conj(Ey);
                              Ey*conj(Ex) Ey*conj(Ey)])
end

function coherency(x::StokesVector)
    S0, S1, S2, S3 = x
    return CoherencyMatrix(SA[complex((S0 + S1) / 2) (S2 + im * S3) / 2;
                              (S2 - im * S3) / 2     complex((S0 - S1) / 2)])
end

coherency(x::DeltaPhiState) = coherency(jones(x))
coherency(x::AzimuthEllipticity) = coherency(stokes(x))

coherency(ρ::CoherencyMatrix, J::JonesMatrix) = CoherencyMatrix(_mul22(_mul22(J, ρ), J'))
coherency(ρ::CoherencyMatrix, M::MuellerMatrix) = coherency(M * stokes(ρ))

"""
    azimuth_ellipticity(x)

Return the [`AzimuthEllipticity`](@ref) of a state `x`, computed from its Stokes
vector via `ψ = ½ atan(S2, S1)` and `χ = ½ asin(S3 / √(S1²+S2²+S3²))`.
"""
azimuth_ellipticity(x::AzimuthEllipticity) = x

function azimuth_ellipticity(x)
    _, S1, S2, S3 = stokes(x)
    pol = sqrt(S1^2 + S2^2 + S3^2)
    ψ = atan(S2, S1) / 2
    χ = asin(S3 / pol) / 2
    return AzimuthEllipticity(ψ, χ)
end

# ---------------------------------------------------------------------------
# Degree of polarization and power decomposition
# ---------------------------------------------------------------------------

"""
    dop(x)

Degree of polarization `√(S1²+S2²+S3²) / S0` of a state `x` (0 unpolarized,
1 fully polarized).
"""
function dop(x)
    s = stokes(x)
    return sqrt(s[2]^2 + s[3]^2 + s[4]^2) / s[1]
end

"""
    dolp(x)

Degree of linear polarization `√(S1²+S2²) / S0`.
"""
function dolp(x)
    s = stokes(x)
    return sqrt(s[2]^2 + s[3]^2) / s[1]
end

"""
    docp(x)

Degree of circular polarization `S3 / S0` (signed; positive for right-circular).
"""
docp(x) = (s = stokes(x); s[4] / s[1])

"""
    total_power(x)

Total optical power `S0` of a state `x`.
"""
total_power(x) = stokes(x)[1]

"""
    polarized_power(x)

Power carried by the fully polarized part, `dop(x) · S0`.
"""
polarized_power(x) = (s = stokes(x); sqrt(s[2]^2 + s[3]^2 + s[4]^2))

"""
    unpolarized_power(x)

Power carried by the unpolarized part, `(1 − dop(x)) · S0`.
"""
unpolarized_power(x) = (s = stokes(x); s[1] - sqrt(s[2]^2 + s[3]^2 + s[4]^2))

"""
    polarized_part(x)

The fully polarized [`StokesVector`](@ref) in the decomposition of `x` into a
fully polarized plus an unpolarized part.
"""
function polarized_part(x)
    s = stokes(x)
    p = sqrt(s[2]^2 + s[3]^2 + s[4]^2)
    return StokesVector(SVector(p, s[2], s[3], s[4]))
end

"""
    unpolarized_part(x)

The unpolarized [`StokesVector`](@ref) `(S0 − p, 0, 0, 0)` in the decomposition
of `x`, where `p` is the polarized power.
"""
function unpolarized_part(x)
    s = stokes(x)
    p = sqrt(s[2]^2 + s[3]^2 + s[4]^2)
    return StokesVector(SVector(s[1] - p, zero(p), zero(p), zero(p)))
end

"""
    azimuth(x)

Polarization-ellipse azimuth `ψ = ½ atan(S2, S1)` (radians) of a state `x`.
"""
azimuth(x) = azimuth_ellipticity(x).azimuth

"""
    ellipticity(x)

Polarization-ellipse ellipticity angle `χ = ½ asin(S3/‖S‖)` (radians) of `x`.
"""
ellipticity(x) = azimuth_ellipticity(x).ellipticity

"""
    unpolarized_stokes_vector(power = 1)

Fully unpolarized [`StokesVector`](@ref) `(power, 0, 0, 0)`.
"""
unpolarized_stokes_vector(power::Real = 1.0) =
    StokesVector(SVector(power, zero(power), zero(power), zero(power)))

# ---------------------------------------------------------------------------
# Operator action (cross-formalism via multiple dispatch)
# ---------------------------------------------------------------------------

function *(A::JonesMatrix, x::JonesVector)
    Ex, Ey = x
    return JonesVector(SVector(A[1, 1] * Ex + A[1, 2] * Ey, A[2, 1] * Ex + A[2, 2] * Ey))
end

*(A::JonesMatrix, B::JonesMatrix) = JonesMatrix(_mul22(A, B))

# A Jones operator acting on a partial-state representation routes through the
# Mueller image (Stokes) or the Jones vector (pure), preserving the result type.
*(A::JonesMatrix, x::StokesVector) = mueller(A) * x
*(A::JonesMatrix, x::DeltaPhiState) = A * jones(x)
*(A::JonesMatrix, x::AzimuthEllipticity) = A * jones(x)

# Acting on a state, a Mueller matrix must be physically realizable: an output
# with DOP > 1 is already rejected by the `StokesVector` constructor, and the
# Cloude criterion here additionally rejects an unphysical `M` whose action on a
# particular input still yields a valid Stokes vector. A polarizer is realizable
# and stays valid even though it raises the DOP of unpolarized light.
function *(A::MuellerMatrix, x::StokesVector)
    _check_mueller_realizable(A)
    return StokesVector(getfield(A, :_data) * getfield(x, :_data))
end
*(A::MuellerMatrix, B::MuellerMatrix) =
    MuellerMatrix(getfield(A, :_data) * getfield(B, :_data))
*(A::MuellerMatrix, x::JonesVector) = A * stokes(x)
*(A::MuellerMatrix, x::DeltaPhiState) = A * stokes(x)
*(A::MuellerMatrix, x::AzimuthEllipticity) = A * stokes(x)

# Every other pair of polarization types is refused, so none falls through to a
# StaticArrays product of another meaning, such as `ρ * ψ` for a coherency matrix `ρ`.
for L in Base.uniontypes(Union{PolState,PolOperator}),
    R in Base.uniontypes(Union{PolState,PolOperator})
    (L, R) in map(first, _POLARIZATION_PRODUCTS) && continue
    @eval *(a::$L, b::$R) = throw(PolarizationProductError(typeof(a), typeof(b)))
end

# ---------------------------------------------------------------------------
# Mueller ↔ Jones (Cloude) and Poincaré axis–angle ↔ Mueller
# ---------------------------------------------------------------------------

# Pauli-basis overlap matrix for the Cloude coherency map: row 4(i−1)+j, column
# 4(m−1)+n holds ½ Tr(σᵢ σₘ σⱼ σₙ) in the Stokes Pauli order. Built once; the
# coherency map vec(H) = W \ vec(M) and the `mueller` forward map share it.
const _CLOUDE_W = let
    σ = map(Matrix, _pauli_stokes())
    W = Matrix{ComplexF64}(undef, 16, 16)
    for i in 1:4, j in 1:4
        row = 4 * (i - 1) + j
        for m in 1:4, n in 1:4
            W[row, 4 * (m - 1) + n] = 0.5 * tr(σ[i] * σ[m] * σ[j] * σ[n])
        end
    end
    W
end

# Cloude coherency matrix H of a Mueller matrix M, bibkey:cloude1990a: the 4×4 Hermitian
# matrix with vec(H) = W \ vec(M), built from the SAME Pauli basis used by `mueller`.
# `H ⪰ 0` (positive semidefinite) is the criterion for M to be a physically realizable
# Mueller matrix. `eigen` does not lift through Particles, so M is nominalized (mean) and
# H is a plain ComplexF64 matrix.
function _cloude_coherency(M::MuellerMatrix)
    mm = map(_mcm_pmean, getfield(M, :_data))
    # Row-major, as `_CLOUDE_W` indexes its rows: entry (i, j) at 4(i − 1) + j.
    Mvec = ComplexF64[mm[i, j] for i in 1:4 for j in 1:4]
    Hvec = _CLOUDE_W \ Mvec
    H = [Hvec[4 * (m - 1) + n] for m in 1:4, n in 1:4]
    return Hermitian((H + H') / 2)
end

# Reject a physically unrealizable Mueller matrix: its Cloude coherency H must be
# positive semidefinite. A polarizer is realizable (rank-1 H ⪰ 0) and so is
# allowed even though it raises the degree of polarization of unpolarized light.
function _check_mueller_realizable(M::MuellerMatrix)
    vals = real.(eigvals(_cloude_coherency(M)))
    λmin, λmax = minimum(vals), maximum(vals)
    if λmin < -1e-7 * max(1, abs(λmax))
        throw(ArgumentError(
            "Mueller matrix is not physically realizable: its Cloude coherency " *
            "matrix is not positive semidefinite (min eigenvalue ≈ $λmin)."))
    end
    return nothing
end

# Cloude coherency-eigenvector reconstruction of a Jones matrix from a
# nondepolarizing Mueller matrix. Writing J = Σ cₖ σₖ gives the rank-1 coherency
# H = c cᴴ; its dominant eigenvector recovers c (hence J) up to a global phase. A
# nonzero second eigenvalue means the input is depolarizing and has no Jones
# matrix.
function _cloude_jones(M::MuellerMatrix)
    σ = _pauli_stokes()
    vals, vecs = eigen(_cloude_coherency(M))
    λ = real(vals[end])
    if λ < 1e-12
        throw(ArgumentError("Mueller matrix maps to a zero Jones matrix."))
    end
    if real(vals[end - 1]) > 1e-7 * λ
        throw(ArgumentError(
            "Mueller matrix is depolarizing (coherency rank > 1); no Jones matrix."))
    end
    c = vecs[:, end] .* sqrt(λ)
    return c[1] * σ[1] + c[2] * σ[2] + c[3] * σ[3] + c[4] * σ[4]
end

"""
    axis_angle_to_mueller(axis, angle) -> MuellerMatrix

Mueller matrix of a pure retarder: a rotation by `angle` about the unit Poincaré
axis `axis = (n1, n2, n3)`. Inverse of [`mueller_to_axis_angle`](@ref).
"""
function axis_angle_to_mueller(axis, angle)
    n1, n2, n3 = axis[1], axis[2], axis[3]
    cs = cos(angle)
    sn = sin(angle)
    R11 = n1^2 * (1 - cs) + cs
    R12 = n1 * n2 * (1 - cs) + n3 * sn
    R13 = n1 * n3 * (1 - cs) - n2 * sn
    R21 = n1 * n2 * (1 - cs) - n3 * sn
    R22 = n2^2 * (1 - cs) + cs
    R23 = n2 * n3 * (1 - cs) + n1 * sn
    R31 = n1 * n3 * (1 - cs) + n2 * sn
    R32 = n2 * n3 * (1 - cs) - n1 * sn
    R33 = n3^2 * (1 - cs) + cs
    z = zero(cs)
    o = one(cs)
    return MuellerMatrix(SA[o z   z   z;
                            z R11 R12 R13;
                            z R21 R22 R23;
                            z R31 R32 R33])
end

"""
    mueller_to_axis_angle(M) -> (axis, angle)

Rotation axis `(n1, n2, n3)` on the Poincaré sphere and rotation `angle` of a
pure-retarder Mueller matrix `M`. Inverse of [`axis_angle_to_mueller`](@ref).
Throws an `ArgumentError` if `M` is not a proper rotation (depolarizing or
diattenuating). Validity checks nominalize `Particles`; the returned axis and
angle carry the full ensemble. At `θ = 0` (the identity rotation) the axis is
undefined and its components come back `NaN`; `angle` is still exactly `0`.
"""
function mueller_to_axis_angle(M::MuellerMatrix)
    A = Matrix(map(_mcm_pmean, getfield(M, :_data)))
    if !isapprox(A * A', I; atol = 1e-8) || !isapprox(det(A), 1; atol = 1e-8)
        throw(ArgumentError(
            "Mueller matrix is not a proper rotation (M Mᵀ ≠ I or det ≠ 1)."))
    end
    cosθ = (M[1, 1] + M[2, 2] + M[3, 3] + M[4, 4] - 2) / 2
    # 2·sinθ·axis, from the antisymmetric part of the rotation block.
    v = (
        -(M[4, 3] - M[3, 4]),
        -(M[2, 4] - M[4, 2]),
        -(M[3, 2] - M[2, 3]),
    )
    sinθ = sqrt(v[1]^2 + v[2]^2 + v[3]^2) / 2
    # atan, not acos: near θ = 0 the cosθ of a rotation that passed the check above
    # rounds past 1, and acos loses half the digits of θ before that.
    angle = atan(sinθ, cosθ)
    axis = (v[1] / (2 * sinθ), v[2] / (2 * sinθ), v[3] / (2 * sinθ))
    return axis, angle
end

# ---------------------------------------------------------------------------
# Eigenpolarizations of a lossless element
# ---------------------------------------------------------------------------

"""
    EigenpolarizationDegenerateError(retardance, limit)

This error throws when [`eigenpolarizations`](@ref) is given a Jones matrix with no fast
or slow state: in at least one sample, its retardance is at most `limit`, the rounding
level of its entries. Such a matrix is the identity times a global phase, so every state
is an eigenpolarization. `retardance` is the smallest retardance among the samples, and
`limit` is 256 machine epsilons of the entries' type, both in radians.
"""
struct EigenpolarizationDegenerateError <: Exception
    retardance::Float64
    limit::Float64
end

Base.showerror(io::IO, e::EigenpolarizationDegenerateError) = print(io,
    "EigenpolarizationDegenerateError: the Jones matrix has retardance ", e.retardance,
    " rad, within the rounding level ", e.limit, " rad of zero, so every state is an ",
    "eigenpolarization, and none is fast or slow.")

"""
    eigenpolarizations(J::JonesMatrix)

Return the fast and slow eigenpolarizations of a unitary Jones matrix `J`, as the named
tuple `(; fast, slow)`, each itself a named tuple `(; state, eigenvalue)`. Each `state` is
a [`JonesVector`](@ref) of unit intensity with `J * state = eigenvalue * state`, its global
phase chosen as a [`DeltaPhiState`](@ref) chooses it: the horizontal component is real
and non-negative.

`J` turns the Poincaré sphere by its retardance ``δ``, in radians in ``[0, π]``, about
the Stokes vector of the fast state. The slow state gains the phase ``δ`` over the fast
state, so `slow.eigenvalue / fast.eigenvalue` is ``e^{iδ}``. The axis and the angle are
those [`mueller_to_axis_angle`](@ref)`(mueller(J))` reads. For
[`Canonical.retarder`](@ref)`(θ, δ)` with ``δ ≤ π``, the fast state is
``(\\cos θ, \\sin θ)``, with eigenvalue ``e^{-iδ/2}``. For ``π < δ < 2π``, the two
states trade labels, and the retardance is ``2π - δ``. At ``δ = π``, both labelings are
correct, and the rounding of `J` decides between them.

With `Particles` entries, each sample of the result is the result for that sample's
matrix alone. Throws an `ArgumentError` if `J` is not unitary, as [`dgd`](@ref) does: a
lossy `J`, such as a polarizer, has no fast or slow state. Throws an
[`EigenpolarizationDegenerateError`](@ref) if the retardance of any sample is at the
rounding level of the entries.
"""
function eigenpolarizations(J::JonesMatrix)
    _check_query_unitary(J)
    # J = e^{iφ}(b₀ I − i b·σ), with σ = (σ₁, σ₂, σ₃) the Stokes Pauli matrices and
    # (b₀, b₁, b₂, b₃) a real unit quaternion, as `rotator` builds it; b = (b₁, b₂, b₃).
    # Dividing the Pauli coefficients by √det J = ±e^{iφ} leaves ±(b₀, b); the sign that
    # makes b₀ ≥ 0 puts δ = 2 atan(|b|, b₀) in [0, π] and the fast state's Stokes vector
    # at b/|b|, and cancels the branch of the root. The axis comes from b, of length
    # sin(δ/2): the Mueller matrix's antisymmetric part, 2 sin δ times that axis,
    # vanishes at δ = π and loses its digits there.
    root2 = 2 * sqrt(J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1])
    b₀ = real((J[1, 1] + J[2, 2]) / root2)
    b₁ = real(im * (J[1, 1] - J[2, 2]) / root2)
    b₂ = real(im * (J[1, 2] + J[2, 1]) / root2)
    b₃ = real((J[1, 2] - J[2, 1]) / root2)
    # The sign of b₀, but +1 at b₀ = 0, where δ = π and either state may be called fast.
    s = sign(sign(b₀) + 1 / 2)
    sin_half = sqrt(b₁^2 + b₂^2 + b₃^2)
    δ = 2 * atan(sin_half, abs(b₀))
    # A guard, arbitrary: the 256-ulp rounding allowance of `_check_query_unitary`, read
    # as a retardance. Below it, b is rounding and names no axis.
    limit = 256 * _matrix_precision(J)
    δ_min = _mcm_pmin(δ)
    δ_min > limit || throw(EigenpolarizationDegenerateError(δ_min, limit))
    n₁, n₂, n₃ = s * b₁ / sin_half, s * b₂ / sin_half, s * b₃ / sin_half
    fast = jones(StokesVector(SVector(one(n₁), n₁, n₂, n₃)))
    slow = jones(StokesVector(SVector(one(n₁), -n₁, -n₂, -n₃)))
    return (fast = (state = fast, eigenvalue = _rayleigh_quotient(J, fast)),
            slow = (state = slow, eigenvalue = _rayleigh_quotient(J, slow)))
end

# ψ†Jψ / ψ†ψ: the eigenvalue of an eigenvector ψ, with no branch of a global phase.
function _rayleigh_quotient(J::JonesMatrix, ψ::JonesVector)
    x, y = ψ
    Jx, Jy = J * ψ
    return (conj(x) * Jx + conj(y) * Jy) / (abs2(x) + abs2(y))
end

# ---------------------------------------------------------------------------
# Display
# ---------------------------------------------------------------------------

Base.show(io::IO, x::DeltaPhiState) =
    _bifrost_show_compact(io, "DeltaPhiState",
        (string("θ=", _bifrost_round(x.θ)), string("ϕ=", _bifrost_round(x.ϕ))))
Base.show(io::IO, x::AzimuthEllipticity) =
    _bifrost_show_compact(io, "AzimuthEllipticity",
        (string("ψ=", _bifrost_round(x.azimuth)),
         string("χ=", _bifrost_round(x.ellipticity))))

# The compact form of an array-valued representation reads as its constructor call, as in
# `JonesMatrix([1.0 0.0; 0.0 1.0])`.
for P in (:JonesVector, :JonesMatrix, :StokesVector, :MuellerMatrix, :CoherencyMatrix)
    @eval function Base.show(io::IO, x::$P)
        print(io, $(string(P)), "(")
        show(io, Array(getfield(x, :_data)))
        print(io, ")")
    end
end
