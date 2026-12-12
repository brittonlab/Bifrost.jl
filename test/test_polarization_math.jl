using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em10, TEST_GUARD_ROUNDING
using Bifrost.PolarizationMath
using Bifrost.PolarizationMath.Canonical
using MonteCarloMeasurements: Particles, pmean
using Random: Xoshiro
using StaticArrays: SMatrix, SVector

# Expected values throughout follow the conventions stated in the `PolarizationMath`
# module docstring (src/polarization/math.jl). The azimuth and
# ellipticity of the canonical states match a Thorlabs PAX1000 polarimeter
# tutorial; the values below are computed analytically from the ellipse.

@testset "PolarizationMath" begin

    # ===================================================================
    # T-PHYSICS — values derived from first principles / analytic limits.
    # ===================================================================

    @testset "T-PHYSICS: Pauli algebra" begin
        X, Y, Z, Id = PAULI.X, PAULI.Y, PAULI.Z, PAULI.I
        # σ² = I and the cyclic product σx σy = i σz (so PAULI.{X,Y,Z} are the
        # standard Pauli matrices).
        @test X^2 ≈ Id
        @test Y^2 ≈ Id
        @test Z^2 ≈ Id
        @test X * Y ≈ im * Z
        @test Y * Z ≈ im * X
        @test Z * X ≈ im * Y
        @test tr(X) ≈ 0 && tr(Y) ≈ 0 && tr(Z) ≈ 0
    end

    @testset "T-PHYSICS: canonical Stokes vectors" begin
        # Standard fully polarized Stokes vectors (Born & Wolf §1.4).
        @test all(stokes(H()) .≈ (1, 1, 0, 0))
        @test all(stokes(V()) .≈ (1, -1, 0, 0))
        @test all(stokes(D()) .≈ (1, 0, 1, 0))
        @test all(stokes(A()) .≈ (1, 0, -1, 0))
        @test all(stokes(R()) .≈ (1, 0, 0, 1))   # right-circular ⇒ S3 = +1
        @test all(stokes(L()) .≈ (1, 0, 0, -1))  # left-circular  ⇒ S3 = −1
        # Every canonical state is fully polarized.
        for ψ in (H(), V(), D(), A(), R(), L())
            @test dop(ψ) ≈ 1
        end
    end

    @testset "T-PHYSICS: idempotent polarizers, unitary retarders" begin
        for θ in (0.0, 0.3, π / 4, 1.2)
            P = linear_polarizer(θ)
            # Projector: P² = P (Jones) and the Mueller image is idempotent.
            @test P * P ≈ P
            @test all(isapprox.(mueller(P) * mueller(P), mueller(P); atol =
                  TEST_GUARD_ROUNDING))
            # Retarders are unitary (lossless): J†J = I.
            J = retarder(θ, 0.7)
            @test J' * J ≈ I
            # …and their Mueller image is a proper rotation: M Mᵀ = I, det = 1.
            M = mueller(J)
            @test M * M' ≈ I atol = TEST_GUARD_ROUNDING
            @test det(M) ≈ 1
        end
    end

    @testset "T-PHYSICS: half-wave plate rotates linear by 2θ" begin
        # A HWP with fast axis at θ sends linear-at-0 (H) to linear-at-2θ, i.e.
        # Stokes (1, cos4θ, sin4θ, 0) with no circular component.
        for θ in (0.0, π / 8, π / 6, 0.9)
            s = stokes(hwp(θ) * H())
            @test all(isapprox.(s, (1, cos(4θ), sin(4θ), 0); atol = TEST_GUARD_ROUNDING))
        end
    end

    @testset "T-PHYSICS: crossed polarizers extinguish" begin
        # P(90°) after P(0°) passes no light from H.
        out = linear_polarizer(π / 2) * (linear_polarizer(0.0) * H())
        @test hypot(out[1], out[2]) ≈ 0 atol = TEST_GUARD_ROUNDING
    end

    @testset "T-PHYSICS: QWP on ±45° produces circular light" begin
        # qwp fast-axis at +45°: H = (D + A)/√2, the fast D gains e^{−iπ/4} and
        # the slow A e^{+iπ/4}, giving [1, −i]/√2: right-circular (S3 = +1). The
        # fast axis at −45° gives left (S3 = −1).
        @test all(isapprox.(stokes(qwp(π / 4) * H()), (1, 0, 0, 1);
                            atol = TEST_GUARD_ROUNDING))
        @test all(isapprox.(stokes(qwp(-π / 4) * H()), (1, 0, 0, -1); atol =
              TEST_GUARD_ROUNDING))
    end

    @testset "T-PHYSICS: degree of polarization and decomposition" begin
        @test dop(unpolarized_stokes_vector()) ≈ 0
        @test dop(H()) ≈ 1
        # Equal mix of polarized + unpolarized has DOP 1/2.
        s = StokesVector([1.0, 0.5, 0.0, 0.0])
        @test dop(s) ≈ 0.5
        @test dolp(s) ≈ 0.5
        @test docp(s) ≈ 0.0
        # Circular: |docp| = 1, dolp = 0.
        @test docp(R()) ≈ 1
        @test dolp(R()) ≈ 0 atol = TEST_GUARD_ROUNDING
        # Power split and the polarized/unpolarized decomposition reconstruct s.
        s2 = StokesVector([2.0, 0.6, 0.8, 0.0])  # S0 = 2, polarized power = 1
        @test total_power(s2) ≈ 2
        @test polarized_power(s2) ≈ 1
        @test unpolarized_power(s2) ≈ 1
        @test all(polarized_part(s2) .+ unpolarized_part(s2) .≈ s2)
        @test dop(polarized_part(s2)) ≈ 1
        @test dop(unpolarized_part(s2)) ≈ 0
    end

    @testset "T-PHYSICS: Mueller of a Jones product; cross-formalism action" begin
        J1, J2 = qwp(0.3), hwp(0.7)
        # mueller is a homomorphism: M(J1 J2) = M(J1) M(J2).
        @test all(isapprox.(mueller(J1 * J2), mueller(J1) * mueller(J2);
                            atol = TEST_GUARD_ROUNDING))
        # Jones operator on a Stokes state routes through the Mueller image.
        s = stokes(D())
        @test all((J1 * s) .≈ (mueller(J1) * s))
        # A coherency matrix after a Jones element equals the coherency of its action.
        ρ = coherency(D())
        @test all(isapprox.(stokes(coherency(ρ, J1)), stokes(J1 * D());
                            atol = TEST_GUARD_ROUNDING))
    end

    @testset "T-PHYSICS: coherency ↔ Stokes is exact" begin
        for s in (stokes(H()), stokes(R()), StokesVector([1.0, 0.3, -0.4, 0.2]),
                  unpolarized_stokes_vector(1.5))
            @test all(stokes(coherency(s)) .≈ s)
        end
        # Coherency of a Jones vector is |E⟩⟨E|: Hermitian, trace = intensity.
        ρ = coherency(D())
        @test ρ ≈ ρ'
        @test tr(ρ) ≈ 1
    end

    @testset "T-PHYSICS: Poincaré axis–angle round-trips" begin
        ax = (1 / sqrt(3), 1 / sqrt(3), 1 / sqrt(3))
        for ang in (0.2, π / 3, 1.5)
            axb, angb = mueller_to_axis_angle(axis_angle_to_mueller(ax, ang))
            @test angb ≈ ang
            @test all(axb .≈ ax)
        end
        # A QWP with horizontal fast axis is a π/2 rotation about the S1 axis.
        axis, angle = mueller_to_axis_angle(mueller(qwp(0.0)))
        @test angle ≈ π / 2
        @test all(isapprox.(abs.(axis), (1, 0, 0); atol = TEST_GUARD_ROUNDING))
    end

    @testset "T-GUARDRAIL: near-identity angle of a slightly non-unitary rotation" begin
        # A propagated Jones matrix drifts from unitarity by ~1e-12 over many steps.
        # The angle between two such outputs (a Poincaré rotation by θ = 1e-7 about
        # S3, scaled by 1 + 1e-12) must come back, not throw from acos(1 + 4e-12).
        # Tolerance arbitrary, dominated by the 4e-12 relative scale error.
        θ = 1e-7
        J = (1 + 1e-12) * [cos(θ / 2) -sin(θ / 2); sin(θ / 2) cos(θ / 2)]
        axis, angle = mueller_to_axis_angle(mueller(JonesMatrix(J)))
        @test angle ≈ θ rtol = TEST_ARB_1em10
        @test all(isapprox.(abs.(axis), (0, 0, 1); atol = TEST_GUARD_ROUNDING))
    end

    @testset "T-PHYSICS: pure-state conversions round-trip (up to global phase)" begin
        for ψ in (H(), D(), R(), jones(AzimuthEllipticity(0.4, 0.2)))
            # jones → stokes → jones recovers the same Stokes vector.
            @test all(isapprox.(stokes(jones(stokes(ψ))), stokes(ψ);
                                atol = TEST_GUARD_ROUNDING))
            # delta_phi and azimuth_ellipticity both round-trip through stokes.
            @test all(isapprox.(stokes(jones(delta_phi(ψ))), stokes(ψ);
                                atol = TEST_GUARD_ROUNDING))
            @test all(isapprox.(stokes(jones(azimuth_ellipticity(ψ))), stokes(ψ); atol =
                  TEST_GUARD_ROUNDING))
        end
    end

    @testset "T-PHYSICS: a Stokes vector near V converts with every digit" begin
        # The point at polar angle π − η from S1 and azimuth ϕ about it is the
        # DeltaPhiState (θ, ϕ) with 2θ = π − η (the mapping in its docstring), so its
        # Jones vector is √S0 (sin(η/2), e^{−iϕ} cos(η/2)). At η = 1.1e-8, S0 + S1 is one
        # ulp, where an amplitude form √((S0 + S1)/2) returns about half the intensity.
        S0, ϕ = 2.0, 0.7
        for η in (1e-4, 1.1e-8, 1e-12)
            S = StokesVector([S0, -S0 * cos(η), S0 * sin(η) * cos(ϕ), S0 * sin(η) * sin(ϕ)])
            expected = sqrt(S0) .* [sin(η / 2), cis(-ϕ) * cos(η / 2)]
            @test all(isapprox.(jones(S), expected; atol = TEST_GUARD_ROUNDING))
            @test delta_phi(S).θ ≈ (π - η) / 2 atol = TEST_GUARD_ROUNDING
        end
    end

    @testset "T-PHYSICS: DeltaPhiState canonical values" begin
        # |ψ⟩ = cos θ |H⟩ + e^{−iϕ} sin θ |V⟩ (ϕ = V's phase lead in the real
        # field); the six rows below match the PolarizationMath docs table:
        # (0,ϕ)→H, (π/2,ϕ)→V, (π/4,0)→+45°, (π/4,π)→−45°, (π/4,+π/2)→R,
        # (π/4,−π/2)→L.
        @test all(isapprox.(stokes(DeltaPhiState(0.0, 0.0)), stokes(H()); atol =
              TEST_GUARD_ROUNDING))
        @test all(isapprox.(stokes(DeltaPhiState(π / 2, 0.0)), stokes(V()); atol =
              TEST_GUARD_ROUNDING))
        @test all(isapprox.(stokes(DeltaPhiState(π / 4, 0.0)), stokes(D()); atol =
              TEST_GUARD_ROUNDING))
        @test all(isapprox.(stokes(DeltaPhiState(π / 4, π)), stokes(A()); atol =
              TEST_GUARD_ROUNDING))
        @test all(isapprox.(stokes(DeltaPhiState(π / 4, π / 2)), stokes(R()); atol =
              TEST_GUARD_ROUNDING))
        @test all(isapprox.(stokes(DeltaPhiState(π / 4, -π / 2)), stokes(L()); atol =
              TEST_GUARD_ROUNDING))
        # ϕ is defined by the real field E(t) = Re[J e^{−iωt}] =
        # (cos θ cos ωt, sin θ cos(ωt + ϕ)), not by the Jones amplitudes. Catches
        # a jones/delta_phi that drops the time-sign conversion.
        for (θ, ϕ) in ((0.3, 0.5), (1.1, -2.0)), ωt in (0.0, 0.7, 2.5)
            J = jones(DeltaPhiState(θ, ϕ))
            @test real(J[1] * cis(-ωt)) ≈ cos(θ) * cos(ωt) atol = TEST_GUARD_ROUNDING
            @test real(J[2] * cis(-ωt)) ≈ sin(θ) * cos(ωt + ϕ) atol = TEST_GUARD_ROUNDING
            @test delta_phi(JonesVector(J)).ϕ ≈ ϕ atol = TEST_GUARD_ROUNDING
        end
        # (S1, S2, S3) = (cos 2θ, sin 2θ cos ϕ, sin 2θ sin ϕ): 2θ is the polar
        # angle from S1, ϕ the azimuth about it.
        for (θ, ϕ) in ((0.3, 0.5), (1.1, -2.0), (π / 4, 3.0))
            s = stokes(DeltaPhiState(θ, ϕ))
            @test all(isapprox.(s[2:4],
                                (cos(2θ), sin(2θ) * cos(ϕ), sin(2θ) * sin(ϕ));
                                atol = TEST_GUARD_ROUNDING))
        end
    end

    @testset "T-PHYSICS: linear_polarizer/retarder/DeltaPhiState agree" begin
        # The θ of linear_polarizer and retarder (physical-space axis azimuth)
        # coincides with the DeltaPhiState linear-state convention at ϕ = 0.
        for θ in (0.0, π / 6, π / 4, π / 3)
            # The transmitted state of linear_polarizer(θ) is DeltaPhiState(θ, 0).
            transmitted = linear_polarizer(θ) * DeltaPhiState(θ, 0.0)
            @test all(isapprox.(stokes(transmitted), stokes(DeltaPhiState(θ, 0.0));
                                atol = TEST_GUARD_ROUNDING))
            # DeltaPhiState(θ, 0) is the fast-axis eigenpolarization of
            # retarder(θ, δ): the retarder leaves its Stokes vector unchanged.
            J = retarder(θ, 0.7)
            @test all(isapprox.(stokes(J * DeltaPhiState(θ, 0.0)),
                                stokes(DeltaPhiState(θ, 0.0)); atol = TEST_GUARD_ROUNDING))
        end
    end

    @testset "T-PHYSICS: Cloude jones(Mueller) inverts mueller(Jones)" begin
        # For any nondepolarizing element, mueller(jones(M)) = M (retarders and
        # polarizers alike); the Jones matrix is recovered up to a global phase.
        for J in (qwp(0.4), hwp(0.9), retarder(0.3, 1.1), linear_polarizer(0.6))
            M = mueller(J)
            @test all(isapprox.(mueller(jones(M)), M; atol = TEST_GUARD_ROUNDING))
        end
    end

    # ===================================================================
    # T-VALIDATION — cited definitions; analytic canonical values.
    # ===================================================================

    @testset "T-VALIDATION: azimuth & ellipticity of canonical states" begin
        # Ellipse parameters ψ = ½atan(S2,S1), χ = ½asin(S3/‖S‖) (Born & Wolf
        # §1.4). Values match a PAX1000 polarimeter tutorial for H/V/D/A/R/L.
        @test azimuth(H()) ≈ 0 atol = 1e-12
        @test ellipticity(H()) ≈ 0 atol = 1e-12
        @test azimuth(V()) ≈ π / 2
        @test ellipticity(V()) ≈ 0 atol = 1e-12
        @test azimuth(D()) ≈ π / 4
        @test ellipticity(D()) ≈ 0 atol = 1e-12
        @test azimuth(A()) ≈ -π / 4
        @test ellipticity(R()) ≈ π / 4     # right-circular: +45° ellipticity
        @test ellipticity(L()) ≈ -π / 4    # left-circular:  −45° ellipticity
    end

    @testset "T-PHYSICS: handedness from the real field's rotation" begin
        # The real field is E(t) = Re[(Ex, Ey) e^{−iωt}]; at t = 0, E = Re(J) and
        # dE/dt = ω Im(J). Looking toward the source (z toward the viewer, x right,
        # y up), clockwise rotation — right-handed — means (E × dE/dt)_z < 0.
        # Catches a flip of the time sign or of the viewing direction in R()/L()
        # or in the S3 formula.
        spin(J) = real(J[1]) * imag(J[2]) - real(J[2]) * imag(J[1])
        @test spin(R()) < 0      # right: clockwise
        @test spin(L()) > 0      # left: counterclockwise
        for J in (R(), L(), JonesVector([cos(0.4), exp(im * 0.7) * sin(0.4)]),
                  JonesVector([cos(1.1), exp(-im * 2.0) * sin(1.1)]))
            @test sign(stokes(J)[4]) == -sign(spin(J))   # S3 = I_R − I_L
        end
    end

    # ===================================================================
    # T-GUARDRAIL — cheap structural invariants.
    # ===================================================================

    @testset "T-GUARDRAIL: the convention's single statement exists" begin
        # The PolarizationMath module docstring is the one statement of the optical
        # conventions that docs, code, and tests cite. Catches its deletion.
        doc = string(@doc Bifrost.PolarizationMath)
        @test occursin("e^{−iωt}", doc)
        @test occursin("S3 = +2 Im(Ex Ey*)", doc)
    end

    @testset "T-GUARDRAIL: invalid constructions are rejected" begin
        # Degree of polarization may not exceed 1.
        @test_throws ArgumentError StokesVector([0.5, 1.0, 0.0, 0.0])
        @test_throws ArgumentError StokesVector([1.0, 0.8, 0.8, 0.0])
        # Non-Hermitian and non-PSD coherency matrices are rejected.
        @test_throws ArgumentError CoherencyMatrix(ComplexF64[1 1; 0 0])  # Jyx ≠ conj(Jxy)
        @test_throws ArgumentError CoherencyMatrix(ComplexF64[1 2; 2 1])  # det < 0
        # DeltaPhiState enforces θ ∈ [0, π/2] (the H/V amplitude angle); the
        # boundaries are accepted and out-of-range θ is rejected.
        @test DeltaPhiState(0.0, 0.0) isa DeltaPhiState
        @test DeltaPhiState(π / 2, 0.0) isa DeltaPhiState
        @test_throws ArgumentError DeltaPhiState(-0.1, 0.0)
        @test_throws ArgumentError DeltaPhiState(π / 2 + 0.1, 0.0)
        # ϕ is a phase and is intentionally unconstrained: any real value
        # constructs, and delta_phi(JonesVector) may return ϕ outside (−π, π].
        @test DeltaPhiState(π / 4, 5.0) isa DeltaPhiState
        @test DeltaPhiState(π / 4, -10.0) isa DeltaPhiState
        @test delta_phi(JonesVector([exp(3im), exp(-2im)])).ϕ ≈ 5.0
    end

    @testset "T-GUARDRAIL: construction takes one array; flat and tuple forms throw" begin
        # StaticArrays fills a flat argument list column-major, so a surviving
        # JonesMatrix(a, b, c, d) would build the transpose of its row-by-row reading.
        @test_throws ArgumentError JonesMatrix(1, 2, 3, 4)
        @test_throws ArgumentError JonesMatrix((1, 2, 3, 4))
        @test_throws ArgumentError JonesMatrix(1, 0, 0, 1, :is_unitary)
        @test_throws ArgumentError JonesMatrix((1, 0, 0, 1), :is_unitary)
        @test_throws ArgumentError JonesMatrix{Float64}(1, 2, 3, 4)
        @test_throws ArgumentError JonesMatrix{Float64}((1, 2, 3, 4))
        @test_throws ArgumentError JonesVector(1, 0)
        @test_throws ArgumentError JonesVector((1, 0))
        @test_throws ArgumentError StokesVector(1, 0, 0, 0)
        @test_throws ArgumentError StokesVector((1, 0, 0, 0))
        @test_throws ArgumentError MuellerMatrix(ntuple(_ -> 0.0, 16))
        @test_throws ArgumentError CoherencyMatrix((1, 0, 0, 1))
        @test_throws ArgumentError CoherencyMatrix((1, 0, 0, 1), :is_unitary)
        @test_throws DimensionMismatch JonesMatrix([1, 0, 0, 1])
        @test_throws DimensionMismatch StokesVector([1, 0, 0])
        # A matrix literal reads row by row.
        @test JonesMatrix([1 2; 3 4])[1, 2] == 2
        @test MuellerMatrix(reshape(1.0:16.0, 4, 4)')[1, 2] == 2
        @test CoherencyMatrix(ComplexF64[1 im; -im 1])[1, 2] == im
        # The storage is not reachable by a field name.
        @test_throws FieldError linear_polarizer(0.3).m
        @test_throws FieldError Canonical.H().v
    end

    @testset "T-GUARDRAIL: partial states have no Jones vector / matrix" begin
        partial = StokesVector([1.0, 0.3, 0.0, 0.0])      # DOP = 0.3 < 1
        @test_throws ArgumentError jones(partial)
        @test_throws ArgumentError delta_phi(partial)
        # A depolarizing Mueller matrix (equal mix of two retarders) has no Jones
        # matrix.
        Mdep = MuellerMatrix((mueller(qwp(0.0)) + mueller(qwp(π / 4))) / 2)
        @test_throws ArgumentError jones(Mdep)
        # A non-rotation Mueller matrix has no retarder axis/angle.
        @test_throws ArgumentError mueller_to_axis_angle(mueller(linear_polarizer(0.0)))
    end

    @testset "T-GUARDRAIL: DOP ∈ [0,1]; output types and shapes" begin
        for ψ in (H(), R(), StokesVector([1.0, 0.2, 0.1, 0.05]),
                  unpolarized_stokes_vector())
            d = dop(ψ)
            @test 0 - 1e-12 <= d <= 1 + 1e-12
        end
        @test stokes(H()) isa StokesVector
        @test jones(stokes(H())) isa JonesVector
        @test mueller(qwp(0.1)) isa MuellerMatrix
        @test coherency(H()) isa CoherencyMatrix
        @test azimuth_ellipticity(D()) isa AzimuthEllipticity
        @test (qwp(0.1) * H()) isa JonesVector
        @test (mueller(qwp(0.1)) * mueller(hwp(0.2))) isa MuellerMatrix
    end

    # ===================================================================
    # MCM — MonteCarloMeasurements.Particles must lift through every path.
    # ===================================================================

    @testset "T-GUARDRAIL: MCM Particles compatibility" begin
        θ = 0.3 + 0.01 * Particles(2000)
        δ = π / 2 + 0.01 * Particles(2000)

        # Element construction and operator action stay Particles-typed (no
        # Float64 coercion on the uncertain slots).
        J = retarder(θ, δ)
        @test eltype(J) <: Complex{<:Particles}
        vout = J * H()
        @test eltype(vout) <: Complex{<:Particles}
        s = stokes(vout)
        @test eltype(s) <: Particles
        M = mueller(J)
        @test eltype(M) <: Particles
        @test dop(vout) isa Particles

        # The Particles path agrees with the deterministic computation at the
        # mean operating point (small spread ⇒ second-order bias only).
        Jn = retarder(0.3, π / 2)
        sn = stokes(Jn * H())
        @test all(isapprox.(pmean.(s), sn; atol = 3e-3))

        # Mueller × Stokes also lifts.
        sp = M * stokes(D())
        @test eltype(sp) <: Particles
    end

    @testset "T-GUARDRAIL: :is_unitary opt-in returns the matrix or false" begin
        # Jones: the identity is unitary; the singular polarizer projector is
        # not. The option is opt-in precisely so polarizers stay valid.
        @test JonesMatrix([1 0; 0 1], :is_unitary) isa JonesMatrix
        @test JonesMatrix([1 0; 0 0], :is_unitary) === false
        @test JonesMatrix(linear_polarizer(0.3), :is_unitary) === false
        @test JonesMatrix(retarder(0.4, 1.1), :is_unitary) isa JonesMatrix
        # Mueller: a retarder image is orthogonal; a polarizer image is not.
        @test MuellerMatrix(mueller(qwp(0.0)), :is_unitary) isa MuellerMatrix
        @test MuellerMatrix(mueller(linear_polarizer(0.0)), :is_unitary) === false
        # Coherency: a Hermitian PSD matrix is unitary only when it is identity.
        @test CoherencyMatrix([1 0; 0 1], :is_unitary) isa CoherencyMatrix
        @test CoherencyMatrix(coherency(H()), :is_unitary) === false
        # An unknown option is rejected.
        @test_throws ArgumentError JonesMatrix([1 0; 0 1], :is_lossless)
        # Python has no Symbol type, so an option may be a string.
        @test JonesMatrix([1 0; 0 1], "is_unitary", "det_is_unity") isa JonesMatrix
        @test JonesMatrix([1 0; 0 0], "is_unitary") === false
        @test MuellerMatrix(mueller(qwp(0.0)), "is_unitary") isa MuellerMatrix
        @test CoherencyMatrix(coherency(H()), "is_unitary") === false
        @test_throws ArgumentError JonesMatrix([1 0; 0 1], "is_lossless")
    end

    @testset "T-GUARDRAIL: Mueller realizability (Cloude) gate on action" begin
        # A polarizer raises the DOP of unpolarized light (0 → 1) and is allowed:
        # it is a physically realizable (rank-1 Cloude coherency) Mueller matrix.
        out = mueller(linear_polarizer(0.0)) * unpolarized_stokes_vector()
        @test out isa StokesVector
        @test dop(out) ≈ 1
        # A physical depolarizer (equal mix of two retarders) acts without error.
        Mdep = MuellerMatrix((mueller(qwp(0.0)) + mueller(qwp(π / 4))) / 2)
        @test (Mdep * StokesVector([1.0, 0.3, 0.0, 0.0])) isa StokesVector
        # An unphysical Mueller matrix — the uniform DOP amplifier
        # diag(1, 1.5, 1.5, 1.5) — has a non-PSD Cloude coherency and is
        # rejected even acting on unpolarized light, whose image (1, 0, 0, 0) is
        # itself a valid Stokes vector. The realizability gate, not the output
        # check, does the work here.
        Mbad = MuellerMatrix(diagm([1.0, 1.5, 1.5, 1.5]))
        @test_throws ArgumentError Mbad * unpolarized_stokes_vector()
    end

    @testset "T-GUARDRAIL: MCM lifts through :is_unitary and the Mueller gate" begin
        θ = 0.3 + 0.01 * Particles(2000)
        δ = π / 2 + 0.01 * Particles(2000)
        # :is_unitary on a Particles-valued unitary Jones matrix returns the
        # matrix; a Particles-valued singular matrix returns false (the ensemble
        # is reduced before the scalar decision).
        Ju = JonesMatrix(retarder(θ, δ), :is_unitary)
        @test Ju isa JonesMatrix
        @test eltype(Ju) <: Complex{<:Particles}
        @test JonesMatrix([θ 0; 0 0im], :is_unitary) === false
        # The realizability gate nominalizes Particles (like the Cloude path);
        # a retarder image is realizable, so Mueller × Stokes still lifts.
        sp = mueller(retarder(θ, δ)) * stokes(D())
        @test eltype(sp) <: Particles
    end
end

# ===================================================================
# Canonical.rotator — the general lossless rotator as a unit quaternion
# ===================================================================

# Normalized Stokes 3-vector of a Jones vector.
_pmr_stokes3(ψ) = (S = stokes(ψ); [S[2] / S[1], S[3] / S[1], S[4] / S[1]])

# Rodrigues' formula: the right-handed rotation by `angle` about the unit axis `â`.
_pmr_rodrigues(â, angle) =
    cos(angle) * I + sin(angle) * [0 -â[3] â[2]; â[3] 0 -â[1]; -â[2] â[1] 0] +
    (1 - cos(angle)) * â * â'

@testset "rotator: α is normalized, (1,0,0,0) is the identity (T-GUARDRAIL)" begin
    @test rotator((3.0, 4.0, 0.0, 0.0)) ≈ ComplexF64[0.6-0.8im 0; 0 0.6+0.8im]
    # Only the direction of α names a rotation.
    @test rotator((30.0, 40.0, 0.0, 0.0)) == rotator((3.0, 4.0, 0.0, 0.0))
    @test rotator((1.0, 0.0, 0.0, 0.0)) == I
    @test_throws ArgumentError rotator((0.0, 0.0, 0.0, 0.0))
    @test_throws ArgumentError rotator((1.0, 0.0, 0.0))
    @test_throws ArgumentError rotator((1.0, 0.0, 0.0, 0.0, 0.0))
end

@testset "rotator_random: one seeded draw (T-GUARDRAIL)" begin
    @test rotator_random(Xoshiro(7)) == rotator_random(Xoshiro(7))
    @test rotator_random(Xoshiro(8)) != rotator_random(Xoshiro(7))
    # An integer seed, for callers that cannot construct a Julia generator, such as Python.
    @test rotator_random(7) == rotator_random(Xoshiro(7))
end

@testset "rotator is in SU(2) (T-GUARDRAIL)" begin
    rng = Xoshiro(21)
    worst_unitarity = 0.0
    worst_det = 0.0
    for _ in 1:200
        J = rotator_random(rng)
        worst_unitarity = max(worst_unitarity, maximum(abs.(J * J' - I)))
        worst_det = max(worst_det, abs(det(J) - 1.0))
    end
    # The expanded quaternion is exact up to the rounding of its normalization.
    @test worst_unitarity < TEST_GUARD_ROUNDING
    @test worst_det < TEST_GUARD_ROUNDING
end

@testset "rotator lifts an uncertain α sample by sample (T-GUARDRAIL)" begin
    # The premise of an uncertain `rotator!`: sample i of `rotator(α)` with
    # `Particles` components is `rotator` of sample i of α. Catches a branch or a
    # reduction in the normalization, which would mix samples. The samples are awkward:
    # unnormalized, a sign-flipped pair naming one rotation, and one near the identity.
    a = ([0.3, -0.3, 2.0, 1.0], [0.5, -0.5, 0.1, 1e-6],
         [-0.7, 0.7, 0.4, 0.0], [0.2, -0.2, -1.5, 0.0])
    J = rotator(Tuple(Particles(v) for v in a))
    @test eltype(J) <: Complex{<:Particles}
    for i in eachindex(a[1])
        Ji = rotator(Tuple(v[i] for v in a))
        for k in eachindex(J)
            @test real(J[k]).particles[i] == real(Ji[k])
            @test imag(J[k]).particles[i] == imag(Ji[k])
        end
    end
end

@testset "rotator turns the Stokes vector by 2θ about its axis (T-PHYSICS)" begin
    # `J = α₀·I − i(α·σ)` with α₀ = cos θ and α₁₋₃ = sin θ · â, σ the Stokes Pauli triple.
    # With S3 = +2 Im(Ex Ey*) (the PolarizationMath docstring) that triple is
    # (Z, X, −Y), for which σ₁σ₂ = −iσ₃: the mirror image, through S3 → −S3, of the
    # standard σ_xσ_y = iσ_z, under which exp(−iθ n·σ) is the right-handed rotation by
    # 2θ about n. Mirroring back reverses the sense, so the expected Stokes vector is
    # Rodrigues' formula at angle −2θ about â, from θ and â alone.
    rng = Xoshiro(22)
    inputs = (Canonical.H(), Canonical.V(), Canonical.D(), Canonical.R())
    worst = 0.0
    for _ in 1:40
        θ = 2π * rand(rng)
        â = normalize(randn(rng, 3))
        J = rotator((cos(θ), sin(θ) * â[1], sin(θ) * â[2], sin(θ) * â[3]))
        for ψ in inputs
            expected = _pmr_rodrigues(â, -2θ) * _pmr_stokes3(ψ)
            worst = max(worst, maximum(abs.(_pmr_stokes3(J * ψ) - expected)))
        end
    end
    # One result for 40 axes × 4 states; the worst deviation is the informative number.
    # Arbitrary, dominated by rounding in the Stokes conversion.
    @test worst < TEST_GUARD_ROUNDING
end

@testset "rotator, retarder and axis_angle_to_mueller name rotations alike (T-GUARDRAIL)" begin
    # A convention whose violation silently mirrors every pinned rotation. A linear
    # retarder is the rotator about its fast axis (2φ on the equator) by its retardation,
    # and `axis_angle_to_mueller` names that rotation by the same axis and angle.
    φ, δ = 0.4, 1.1
    R = rotator((cos(δ / 2), sin(δ / 2) * cos(2φ), sin(δ / 2) * sin(2φ), 0.0))
    @test R ≈ Canonical.retarder(φ, δ) atol = TEST_GUARD_ROUNDING
    θ = 0.3
    â = normalize([0.2, -0.5, 0.7])
    J = rotator((cos(θ), (sin(θ) .* â)...))
    @test mueller(J) ≈ axis_angle_to_mueller(Tuple(â), 2θ) atol = TEST_GUARD_ROUNDING
    axis, angle = mueller_to_axis_angle(mueller(J))
    @test collect(axis) ≈ â atol = TEST_GUARD_ROUNDING
    @test angle ≈ 2θ atol = TEST_GUARD_ROUNDING
end

@testset "the :det_is_unity gate (T-GUARDRAIL)" begin
    # A half-wave plate is in SU(2); i·I is unitary with det = −1, a pure global phase.
    @test JonesMatrix(hwp(0.3), :det_is_unity) isa JonesMatrix
    @test JonesMatrix(hwp(0.3), :is_unitary) isa JonesMatrix
    @test JonesMatrix([im 0; 0 im], :det_is_unity) === false
    @test JonesMatrix([im 0; 0 im], :is_unitary) isa JonesMatrix
    # A polarizer has det = 0.
    @test JonesMatrix(linear_polarizer(0.3), :det_is_unity) === false
    @test_throws ArgumentError MuellerMatrix(mueller(hwp(0.3)), :det_is_unity)
    @test_throws ArgumentError JonesMatrix(hwp(0.3), :is_special)
end

@testset "matrix options stack, and all must pass (T-GUARDRAIL)" begin
    # SU(2) is unitary and det = 1: i·I passes the first alone, the polarizer neither.
    @test JonesMatrix(hwp(0.3), :is_unitary, :det_is_unity) isa JonesMatrix
    @test JonesMatrix([im 0; 0 im], :is_unitary, :det_is_unity) === false
    @test JonesMatrix([im 0; 0 im], :det_is_unity, :is_unitary) === false
    @test JonesMatrix(linear_polarizer(0.3), :is_unitary, :det_is_unity) === false
    # Every option is checked: an unknown one errors even after a failing gate.
    @test_throws ArgumentError JonesMatrix([im 0; 0 im], :det_is_unity, :is_special)
end

@testset "near-identity rotator preserves first-order phase (T-PHYSICS)" begin
    # J = α₀I − iα₁σ₁ with σ₁ = diag(1, −1). At this angle α₀ rounds to unity,
    # while the opposite first-order phases on the diagonal are still resolvable.
    J = rotator((1.0, 1e-9, 0.0, 0.0))
    @test imag(J[1, 1]) ≈ -1e-9 rtol = TEST_GUARD_ROUNDING
    @test imag(J[2, 2]) ≈ +1e-9 rtol = TEST_GUARD_ROUNDING
end

@testset "rotator_random is uniform on the Poincaré sphere (T-PHYSICS)" begin
    # A normalized 4-D Gaussian is uniform on S³, and the unit quaternions push the Haar
    # measure forward to the uniform measure on the sphere, so the rotated Stokes vector
    # of a fixed state is uniform on it. A uniform unit vector has mean 0, and each
    # component is uniform on [−1, 1] (Archimedes' hat-box theorem), with variance 1/3.
    rng = Xoshiro(20260915)
    n = 20_000
    acc = zeros(3)
    acc2 = zeros(3)
    for _ in 1:n
        s = _pmr_stokes3(rotator_random(rng) * Canonical.H())
        acc .+= s
        acc2 .+= s .^ 2
    end
    mean_s = acc ./ n
    var_s = acc2 ./ n .- mean_s .^ 2
    # σ of each component's mean is √((1/3)/n) ≈ 0.0041, so 0.03 is a ~7σ band; the
    # variance's σ is √(4/45/n) ≈ 0.0021, so 0.02 is a ~9σ band.
    @test all(abs.(mean_s) .< 0.03)
    @test all(isapprox.(var_s, 1 / 3; atol = 0.02))
end

@testset "coherency(ρ, J) is J ρ J†, and coherency(ρ, M) agrees (T-PHYSICS)" begin
    # J ρ J† written out with plain matrices, for a non-symmetric, non-unitary J and a
    # partially polarized ρ. The Mueller form must give the same state, and a pure state
    # must take the same path as its Jones vector.
    J = rotator((0.8, 0.3, 0.4, 0.2)) * linear_polarizer(0.7)
    ρ = coherency(StokesVector([1.0, 0.3, -0.4, 0.2]))
    expected = Matrix(J) * Matrix(ρ) * Matrix(J)'
    @test coherency(ρ, J) isa CoherencyMatrix
    @test coherency(ρ, J) ≈ expected atol = TEST_GUARD_ROUNDING
    @test coherency(ρ, mueller(J)) ≈ expected atol = TEST_GUARD_ROUNDING
    ψ = Canonical.D()
    @test coherency(coherency(ψ), J) ≈ coherency(J * ψ) atol = TEST_GUARD_ROUNDING
end

@testset "a coherency matrix is transformed by coherency, not by * (T-GUARDRAIL)" begin
    J = rotator((0.8, 0.3, 0.4, 0.2))
    ρ = coherency(StokesVector([1.0, 0.3, -0.4, 0.2]))
    @test_throws PolarizationProductError J * ρ
    @test_throws PolarizationProductError mueller(J) * ρ
    # The error names the function to use.
    err = try J * ρ catch e e end
    @test occursin("coherency(ρ, op)", sprint(showerror, err))
    # Uncertain elements keep their lanes: lane k is the result for lane k's matrix.
    θ = 0.3 + 0.01 * Particles(200)
    ρθ = coherency(ρ, retarder(θ, π / 2))
    @test eltype(ρθ) <: Complex{<:Particles}
    lane(z, k) = complex(real(z).particles[k], imag(z).particles[k])
    for k in (1, 77, 200)
        ρk = coherency(ρ, retarder(θ.particles[k], π / 2))
        @test all(i -> lane(ρθ[i], k) ≈ ρk[i], 1:4)
    end
    @test eltype(coherency(ρ, mueller(retarder(θ, π / 2)))) <: Complex{<:Particles}
end

@testset "products follow their table, and every other pair throws (T-GUARDRAIL)" begin
    # One value of each of the seven polarization types, and every ordered pair of them:
    # a listed pair returns its listed type, any other throws rather than returning a
    # StaticArrays product. Fires when a product is added or removed without the table.
    PM = Bifrost.PolarizationMath
    ψ = Canonical.D()
    values = (ψ, stokes(ψ), coherency(ψ), DeltaPhiState(0.3, 0.5),
              AzimuthEllipticity(0.2, 0.1), qwp(0.3), mueller(qwp(0.3)))
    @test Set(nameof.(typeof.(values))) ==
          Set(nameof.(Base.uniontypes(Union{PolState,PolOperator})))
    products = Dict(PM._POLARIZATION_PRODUCTS)
    @test length(products) == 10
    for a in values, b in values
        key = (Base.typename(typeof(a)).wrapper, Base.typename(typeof(b)).wrapper)
        if haskey(products, key)
            @test a * b isa products[key]
        else
            @test_throws PolarizationProductError a * b
        end
    end
    # Other arithmetic leaves the types: a difference of Stokes vectors is not a Stokes
    # vector, and must not meet that type's check.
    @test stokes(Canonical.H()) - stokes(Canonical.V()) isa SVector
    @test stokes(Canonical.H()) ≉ stokes(Canonical.V())
    @test qwp(0.3) + qwp(0.3) isa SMatrix
end

# ===================================================================
# Storage order — every entry against a closed form, so a transposed read fails
# ===================================================================

@testset "entries sit at their row and column (T-GUARDRAIL)" begin
    # Expected values are written from the definitions alone, as plain matrices: the
    # rotator α₀·I − i(α·σ) in the Stokes Pauli basis (Z, X, −Y), the polarizer
    # projector, ρ = |E⟩⟨E|, Mᵢⱼ = ½ Tr(σᵢ J σⱼ J†) and the Stokes parameters of the
    # PolarizationMath docstring. The fixture is non-symmetric with distinct entries, so
    # a transposed or permuted read misses by O(1).
    α = (0.8, 0.3, 0.4, 0.2)
    a = α ./ norm(α)
    σ = (ComplexF64[1 0; 0 1], ComplexF64[1 0; 0 -1], ComplexF64[0 1; 1 0],
         ComplexF64[0 im; -im 0])
    R_exp = a[1] * σ[1] - im * (a[2] * σ[2] + a[3] * σ[3] + a[4] * σ[4])
    θ = 0.7
    P_exp = [cos(θ)^2 cos(θ) * sin(θ); cos(θ) * sin(θ) sin(θ)^2]
    J_exp = R_exp * P_exp
    M_exp = [real(tr(σ[i] * J_exp * σ[j] * J_exp')) / 2 for i in 1:4, j in 1:4]
    ψ_exp = R_exp[:, 1]
    ρ_exp = ψ_exp * ψ_exp'
    S_exp = [abs2(ψ_exp[1]) + abs2(ψ_exp[2]), abs2(ψ_exp[1]) - abs2(ψ_exp[2]),
             2 * real(ψ_exp[1] * conj(ψ_exp[2])), 2 * imag(ψ_exp[1] * conj(ψ_exp[2]))]
    # The fixture discriminates transposition.
    for A in (R_exp, J_exp, M_exp, ρ_exp)
        @test maximum(abs, A - transpose(A)) > 0.1
    end

    R = rotator(α)
    J = R * linear_polarizer(θ)
    M = mueller(J)
    ψ = R * Canonical.H()
    for i in 1:2, j in 1:2
        @test R[i, j] ≈ R_exp[i, j] atol = TEST_GUARD_ROUNDING
        @test J[i, j] ≈ J_exp[i, j] atol = TEST_GUARD_ROUNDING
        @test coherency(ψ)[i, j] ≈ ρ_exp[i, j] atol = TEST_GUARD_ROUNDING
    end
    for i in 1:4, j in 1:4
        @test M[i, j] ≈ M_exp[i, j] atol = TEST_GUARD_ROUNDING
    end
    for i in 1:2
        @test ψ[i] ≈ ψ_exp[i] atol = TEST_GUARD_ROUNDING
    end
    for i in 1:4
        @test stokes(ψ)[i] ≈ S_exp[i] atol = TEST_GUARD_ROUNDING
        # Mueller acting on a Stokes vector is the matrix–vector product.
        @test (M * stokes(ψ))[i] ≈ (M_exp * S_exp)[i] atol = TEST_GUARD_ROUNDING
    end
end

# ===================================================================
# Eigenpolarizations — the fast and slow states of a lossless element
# ===================================================================

# For J = e^{iφ}(cos(δ/2) I − i sin(δ/2) n·σ), with n a unit axis and σ = (σ₁, σ₂, σ₃)
# the Stokes Pauli matrices, (n·σ) ψ = ±ψ for the state whose Stokes vector is ±n
# (Stokes S_k = ψ†σ_kψ), so J ψ± = e^{iφ} e^{∓iδ/2} ψ±. With δ in [0, π], the +n state is
# fast: the slow state gains the phase δ over it. A retarder(θ, δ) has
# n = (cos 2θ, sin 2θ, 0), with states (cos θ, sin θ) and (−sin θ, cos θ); for δ in
# (π, 2π) the labels swap and the retardance is 2π − δ. The rotator has n = (1, 2, 2)/3:
# its +n state is the DeltaPhiState with cos 2θ = 1/3 and ϕ = atan(2, 2) = π/4,
# (√2, e^{−iπ/4})/√3.

# J = phase · (cos(δ/2) I − i sin(δ/2) n·σ), whose +n and −n states are a and b.
function _ep_case(J, a, b, δ; phase = 1)
    fast, slow = δ <= π ? (a, b) : (b, a)
    λ_a, λ_b = phase * cis(-δ / 2), phase * cis(δ / 2)
    λ_fast, λ_slow = δ <= π ? (λ_a, λ_b) : (λ_b, λ_a)
    return (J = JonesMatrix(phase .* Matrix(J)), δ, fast, slow, λ_fast, λ_slow)
end

_ep_retarder_case(θ, δ) = _ep_case(retarder(θ, δ), [cos(θ), sin(θ)], [-sin(θ), cos(θ)], δ)

function _ep_rotator_case(δ; phase = 1)
    J = rotator((cos(δ / 2), sin(δ / 2) / 3, 2 * sin(δ / 2) / 3, 2 * sin(δ / 2) / 3))
    return _ep_case(J, [sqrt(2), cis(-π / 4)] ./ sqrt(3), [-cis(π / 4), sqrt(2)] ./ sqrt(3),
                    δ; phase)
end

# Linear axes past π/2 and below 0, a retardance past π, and an elliptical axis with and
# without a global phase (det J = −1 for the phase i, the square root's branch cut). Near
# π, the elliptical axis is the awkward case: a linear retarder's Mueller block stays
# exactly symmetric where its axis has no circular component.
const _EP_CASES = [
    _ep_retarder_case(0.3, 0.7), _ep_retarder_case(2.0, 2.9),
    _ep_retarder_case(-0.4, 1.3), _ep_retarder_case(0.9, 4.0),
    _ep_retarder_case(1.2, π - 1e-9), _ep_retarder_case(1.2, π + 1e-9),
    _ep_rotator_case(2.2), _ep_rotator_case(2.2; phase = im),
    _ep_rotator_case(π - 1e-9), _ep_rotator_case(π + 1e-9; phase = im),
]

@testset "closed-form eigenpairs of retarders and a rotator (T-PHYSICS)" begin
    for c in _EP_CASES
        J = Matrix(c.J)
        @test norm(J * c.fast - c.λ_fast * c.fast) ≤ TEST_GUARD_ROUNDING
        @test norm(J * c.slow - c.λ_slow * c.slow) ≤ TEST_GUARD_ROUNDING
        # A general eigensolver finds the same two eigenvalues, in an order of its own.
        λ = eigvals(J)
        @test minimum(abs.(λ .- c.λ_fast)) ≤ TEST_GUARD_ROUNDING
        @test minimum(abs.(λ .- c.λ_slow)) ≤ TEST_GUARD_ROUNDING
    end
end

# The distance between unit vectors ψ and χ once the best global phase is removed: first
# order in the angle between the two states, where |⟨χ|ψ⟩| is second order. Orthogonal
# states have no best phase and are √2 apart.
function _ep_phase_residual(ψ, χ)
    p = sum(conj.(χ) .* ψ)
    u = iszero(p) ? one(p) : p / abs(p)
    return norm(collect(ψ) .- u .* collect(χ))
end

@testset "eigenpolarizations are the closed-form fast and slow states (T-PHYSICS)" begin
    for c in _EP_CASES
        ep = eigenpolarizations(c.J)
        @test _ep_phase_residual(ep.fast.state, c.fast) ≤ TEST_GUARD_ROUNDING
        @test _ep_phase_residual(ep.slow.state, c.slow) ≤ TEST_GUARD_ROUNDING
        @test ep.fast.eigenvalue ≈ c.λ_fast atol = TEST_GUARD_ROUNDING
        @test ep.slow.eigenvalue ≈ c.λ_slow atol = TEST_GUARD_ROUNDING
    end
end

@testset "eigenpolarizations: unit states with real, non-negative H (T-GUARDRAIL)" begin
    for c in _EP_CASES, role in (:fast, :slow)
        ψ = eigenpolarizations(c.J)[role].state
        @test sum(abs2, ψ) ≈ 1 atol = TEST_GUARD_ROUNDING
        @test imag(ψ[1]) == 0
        @test real(ψ[1]) ≥ 0
    end
end

@testset "eigenpolarizations: mueller_to_axis_angle's axis and angle (T-GUARDRAIL)" begin
    # Away from δ = π, where the Mueller route reads its axis from a vanishing part.
    for c in filter(c -> abs(c.δ - π) > 0.1, _EP_CASES)
        ep = eigenpolarizations(c.J)
        axis, angle_ = mueller_to_axis_angle(mueller(c.J))
        @test all(isapprox.(_pmr_stokes3(ep.fast.state), collect(axis);
                            atol = TEST_GUARD_ROUNDING))
        @test angle(ep.slow.eigenvalue / ep.fast.eigenvalue) ≈ angle_ atol =
              TEST_GUARD_ROUNDING
    end
end

@testset "eigenpolarizations at exactly δ = π: H and V, in either order (T-GUARDRAIL)" begin
    # The trace vanishes exactly, so the sign that picks the fast state is zero; both
    # labelings are correct, and neither may come back NaN.
    for J in (JonesMatrix([1 0; 0 -1]), rotator((0, 1, 0, 0)))
        ep = eigenpolarizations(J)
        states = (ep.fast.state, ep.slow.state)
        @test minimum(ψ -> _ep_phase_residual(ψ, [1, 0]), states) ≤ TEST_GUARD_ROUNDING
        @test minimum(ψ -> _ep_phase_residual(ψ, [0, 1]), states) ≤ TEST_GUARD_ROUNDING
        @test ep.slow.eigenvalue / ep.fast.eigenvalue ≈ -1 atol = TEST_GUARD_ROUNDING
        for role in (:fast, :slow)
            ψ = collect(ep[role].state)
            @test Matrix(J) * ψ ≈ ep[role].eigenvalue * ψ atol = TEST_GUARD_ROUNDING
        end
    end
end

@testset "eigenpolarizations refuse a lossy or a degenerate J (T-GUARDRAIL)" begin
    @test_throws ArgumentError eigenpolarizations(linear_polarizer(0.3))
    # The identity times a global phase, and a retardance below the rounding level.
    for J in (JonesMatrix([1 0; 0 1]), JonesMatrix([cis(0.4) 0; 0 cis(0.4)]),
              retarder(0.3, 1e-15))
        @test_throws EigenpolarizationDegenerateError eigenpolarizations(J)
    end
    err = try
        eigenpolarizations(retarder(0.3, 1e-15))
    catch e
        e
    end
    @test 0 < err.retardance ≤ err.limit
    @test err.limit == 256 * eps(Float64)
end
