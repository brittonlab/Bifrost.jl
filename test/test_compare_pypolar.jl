using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using Bifrost.PolarizationMath
using Bifrost.PolarizationMath.Canonical

# T-COMPARE
#
# Cross-library comparison of `PolarizationMath` against the independent Python library
# pypolar (Scott Prahl; Jones/Mueller/Stokes calculus; MIT), called live from
# Julia through PythonCall. Faithful agreements are asserted as passing tests;
# genuine convention differences are reported loudly (a named test that pins the
# exact relationship, plus a `@warn`).
#
# pypolar's default convention is e^{+iωt} with handedness viewed toward the source.
# `PolarizationMath` (conventions: its module docstring) uses e^{−iωt} with the same
# viewing direction, so one physical state or element has conjugate Jones
# representations in the two libraries: `conj` maps one to the other, and every
# physical quantity (Stokes vectors, Mueller matrices, ellipse parameters,
# handedness) agrees. pypolar's `use_alternate_convention` is not this map: it also
# mirrors the retarder axis (θ → −θ), i.e. it changes the viewing direction too.

# Point PythonCall at the project's uv-managed .venv (which carries pypolar) before
# PythonCall initializes. Self-contained, so the test does not rely on the session-start
# hook having exported these. Fails loudly if the venv is missing or if
# JULIA_PYTHONCALL_EXE conflicts; never falls back to a python on PATH. The resolver is
# guarded by test_pypolar_python.jl.
include(joinpath(@__DIR__, "pypolar_python.jl"))
const PYPOLAR_REPO_ROOT = dirname(@__DIR__)
const PYPOLAR_VENV_PYTHON = configure_pypolar_env!(PYPOLAR_REPO_ROOT)

import PythonCall

# The venv exists but may be stale (synced before pypolar was declared): re-raise with
# the actionable hint. This is the only `try`; it wraps an external environment.
function _import_pypolar(name)
    try
        return PythonCall.pyimport(name)
    catch err
        err isa PythonCall.PyException || rethrow()
        error(
            "Cannot import `$name` with the project venv interpreter " *
            "$PYPOLAR_VENV_PYTHON; run `uv sync` in the repository root " *
            "($PYPOLAR_REPO_ROOT) to refresh it. Python said: $(sprint(showerror, err))",
        )
    end
end

const PYPOLAR_STATE = (
    jones = _import_pypolar("pypolar.jones"),
    mueller = _import_pypolar("pypolar.mueller"),
    np = _import_pypolar("numpy"),
)

@testset "PolarizationMath vs pypolar (T-COMPARE)" begin
    let pj = PYPOLAR_STATE.jones,
        pm = PYPOLAR_STATE.mueller,
        np = PYPOLAR_STATE.np,
        cv = PythonCall.pyconvert

        # Julia ↔ numpy helpers.
        npvec(t) = np.array(PythonCall.pylist(collect(ComplexF64, t)))
        npmat(m) = np.array(PythonCall.pylist(
            [PythonCall.pylist([m[1, 1], m[1, 2]]), PythonCall.pylist([m[2, 1], m[2, 2]])]))
        jl_vec(x) = cv(Vector{ComplexF64}, np.asarray(x))
        jl_mat(x) = cv(Matrix{ComplexF64}, np.asarray(x))
        jl_real(x) = cv(Vector{Float64}, np.asarray(x))
        agree(a, b; atol = TEST_GUARD_ROUNDING) = all(isapprox.(a, b; atol = atol))

        # Test states as raw (Ex, Ey) pairs, fed identically to both libraries so
        # the analysis maps are compared on the same input.
        states = [
            ("H", (1.0 + 0im, 0.0 + 0im)),
            ("V", (0.0 + 0im, 1.0 + 0im)),
            ("D (+45° linear)", (1 / sqrt(2) + 0im, 1 / sqrt(2) + 0im)),
            ("A (−45° linear)", (1 / sqrt(2) + 0im, -1 / sqrt(2) + 0im)),
            ("R (right circular)", (1 / sqrt(2) + 0im, -im / sqrt(2))),
            ("L (left circular)", (1 / sqrt(2) + 0im, im / sqrt(2))),
            ("linear 30°", (cos(π / 6) + 0im, sin(π / 6) + 0im)),
            ("elliptical", (cos(0.4) + 0im, exp(im * 0.7) * sin(0.4))),
        ]
        circular = ("R (right circular)", "L (left circular)")

        @testset "Jones vectors (canonical constructors)" begin
            # PolarizationMath canonical states are the conjugates of pypolar's
            # field_* constructors (real for the linear states).
            @test agree(collect(H()), jl_vec(pj.field_horizontal()))
            @test agree(collect(V()), jl_vec(pj.field_vertical()))
            @test agree(collect(R()), conj.(jl_vec(pj.field_right_circular())))
            @test agree(collect(L()), conj.(jl_vec(pj.field_left_circular())))
            @test agree(collect(D()), jl_vec(pj.field_linear(π / 4)))
            @test agree(collect(jones(AzimuthEllipticity(0.0, 0.0))),
                        jl_vec(pj.field_linear(0.0)))
        end

        # Each `ab` below is a state in PolarizationMath's convention; pypolar
        # receives the same physical state, `conj.(ab)`.
        @testset "Jones → Stokes" begin
            for (name, ab) in states
                mine = collect(stokes(JonesVector(collect(ab))))
                theirs = jl_real(pj.jones_to_stokes(npvec(conj.(ab))))
                @test agree(mine, theirs)
            end
        end

        @testset "Ellipse ellipticity angle" begin
            for (name, ab) in states
                mine = ellipticity(JonesVector(collect(ab)))
                theirs = cv(Float64, pj.ellipticity_angle(npvec(conj.(ab))))
                @test isapprox(mine, theirs; atol = TEST_GUARD_ROUNDING)
            end
        end

        @testset "Ellipse azimuth (non-circular states)" begin
            for (name, ab) in states
                name in circular && continue  # azimuth is degenerate for circular
                ψm = azimuth(JonesVector(collect(ab)))
                ψp = cv(Float64, pj.ellipse_azimuth(npvec(conj.(ab))))
                # Compare modulo the π ambiguity of the ellipse orientation.
                @test agree((cos(2ψm), sin(2ψm)), (cos(2ψp), sin(2ψp)))
            end
        end

        @testset "Degree of polarization" begin
            for s in ([1.0, 0.0, 0.0, 0.0], [1.0, 0.6, 0.8, 0.0],
                      [1.0, 0.3, 0.0, 0.0], [2.0, 0.6, 0.0, 0.8])
                mine = dop(StokesVector(s))
                pys = np.array(PythonCall.pylist(s))
                theirs = cv(Float64, pm.degree_of_polarization(pys))
                @test isapprox(mine, theirs; atol = TEST_GUARD_ROUNDING)
            end
        end

        @testset "Linear polarizer (Jones)" begin
            for θ in (0.0, 0.3, π / 4, 1.1)
                mine = linear_polarizer(θ)
                theirs = jl_mat(pj.op_linear_polarizer(θ))
                @test agree(mine, theirs)
            end
        end

        @testset "Jones → Mueller map (same physical element)" begin
            # Feed the conjugate Jones matrix to pypolar: this isolates the
            # Jones→Mueller map from the retarder constructors.
            for J in (linear_polarizer(0.3), retarder(0.4, 1.1), qwp(0.0))
                jm = conj.(J)
                mine = mueller(J)
                theirs = cv(Matrix{Float64},
                            np.asarray(pj.jones_op_to_mueller_op(npmat(jm))))
                @test agree(mine, theirs; atol = TEST_GUARD_ROUNDING)
            end
        end

        @testset "Retarder (conjugate Jones, same physics)" begin
            for (θ, δ) in ((0.0, π / 2), (0.4, 1.1), (π / 5, 0.7), (1.0, π))
                mine = jl_mat(npmat(retarder(θ, δ)))
                theirs = jl_mat(pj.op_retarder(θ, δ))
                @test agree(vec(mine), conj.(vec(theirs)))
            end
            # Same handedness: a +45° QWP turns H right-circular in both.
            s_mine = stokes(qwp(π / 4) * H())[4]
            qH = np.matmul(pj.op_quarter_wave_plate(π / 4), pj.field_horizontal())
            s_py = jl_real(pj.jones_to_stokes(qH))[4]
            @test isapprox(s_mine, s_py; atol = TEST_GUARD_ROUNDING)
            @test isapprox(s_mine, 1.0; atol = TEST_GUARD_ROUNDING)
        end
    end
end
