using Test
using LinearAlgebra
using Random
using MonteCarloMeasurements: Particles
using Distributions: MvNormal
using Bifrost
using Bifrost: TEST_ARB_1em6, TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run
# Fixed-control physics uses retained numerical runs in transported coordinates.
using Bifrost.PolarizationMath.Canonical: rotator, rotator_random
using Bifrost.PathIntegral: _fiber_state_trace

# Rotators (`rotator!`): a lossless polarization rotation authored as a zero-length path
# segment and applied, in the transported frame, to the state arriving at it.
#
# The rotation itself (`Canonical.rotator`, `rotator_random`) is tested in
# test_polarization_math.jl.
#
#   * SECTION 1 — `rotator!` inputs: the operator representations it takes, and the SU(2)
#     check it enforces.
#   * SECTION 2 — geometry: a rotator is a point.
#   * SECTION 3 — propagation, against independently solved spans composed by the
#     analytic concatenation law.

const _ROT_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),
    8.2e-6,
    125e-6;
    ellipticity_axis_ratio = 1.03,      # a straight segment is birefringent, so the
    ellipticity_axis_angle = 0.4,       # Jones matrix responds to everything upstream
)
const _ROT_LAMBDA = 1550e-9

# =======================================================================
# SECTION 1 — rotator! inputs
# =======================================================================

_rot_segment(J) = (pb = PathBuilder(); rotator!(pb, J); pb.segments[end])

@testset "physical path retains authored rotators (T-PHYSICS)" begin
    R = rotator((1.0, 0.5, -0.3, 0.8))
    path = PathModel()
    straight!(path; length = 1.0)
    @test rotator!(path, R) === path
    straight!(path; length = 1.0)
    labframe!(path; point = (12.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0)
    solution = solve(PropagationProblem(model, _ROT_LAMBDA; quantities = (:J,)))
    @test solution.J ≈ R atol = TEST_GUARD_ROUNDING
end

@testset "rotator! takes a Jones or a Mueller matrix, stored as SU(2) (T-GUARDRAIL)" begin
    R = rotator((1.0, 0.5, -0.3, 0.8))
    @test _rot_segment(R).jones === R
    @test _rot_segment(Canonical.hwp(π / 8)).jones === Canonical.hwp(π / 8)
    # A Mueller matrix carries no global phase: the stored Jones matrix is its SU(2)
    # representative, ±R, which reproduces the Mueller matrix.
    M = mueller(R)
    J = _rot_segment(M).jones
    @test J ≈ R || J ≈ -R
    @test det(J) ≈ 1.0
    A = axis_angle_to_mueller((0.0, 0.6, 0.8), 0.7)
    @test mueller(_rot_segment(A).jones) ≈ A atol = TEST_GUARD_ROUNDING
end

@testset "rotator! rejects what is not a rotation (T-GUARDRAIL)" begin
    # Lossy: a polarizer is not unitary.
    e = try _rot_segment(Canonical.linear_polarizer(0.3)) catch err err end
    @test e isa RotatorJonesError
    @test e.unitary_deviation > 0.5
    # Unitary with a global phase: i·I has det = −1.
    e = try _rot_segment(JonesMatrix([im 0; 0 im])) catch err err end
    @test e isa RotatorJonesError
    @test e.unitary_deviation < TEST_GUARD_ROUNDING
    @test e.det_deviation ≈ 2.0
    # A diattenuating Mueller matrix has no SU(2) Jones matrix.
    @test_throws ArgumentError _rot_segment(mueller(Canonical.linear_polarizer(0.3)))
    # A bare matrix is not a polarization operator.
    @test_throws MethodError _rot_segment(ComplexF64[1 0; 0 1])
end

@testset "an uncertain rotator holds its draw (T-GUARDRAIL)" begin
    # A Jones matrix with Particles entries is stored as authored. Each sample is
    # realized, and checked in SU(2), in its own lane (test_mcm_correctness.jl); geometry
    # stays scalar-only, so building the path directly is refused.
    x = Particles([-0.2, -0.1, 0.1, 0.2])
    R = rotator((1.0, 0.5 + x, -0.3, 0.8))
    @test _rot_segment(R).jones === R
    pb = PathBuilder()
    straight!(pb; length = 1.0)
    rotator!(pb, R)
    @test_throws ArgumentError build(pb)
    @test_throws ArgumentError Fiber(pb; cross_section = _ROT_XS)
    # Refused: entries that are neither Float64 nor Particles, and an uncertain Mueller
    # matrix, whose SU(2) representative takes an eigendecomposition.
    @test_throws ArgumentError _rot_segment(JonesMatrix(ComplexF32[1 0; 0 1]))
    @test_throws ArgumentError _rot_segment(mueller(R))
end

@testset "a rotator cannot carry strain meta (T-GUARDRAIL)" begin
    pb = PathBuilder()
    straight!(pb; length = 1.0)
    rotator!(pb, rotator((1.0, 0.2, 0.0, 0.0)); meta = [MetaAdd(:T_K, 10.0)])
    e = try Fiber(pb; cross_section = _ROT_XS) catch err err end
    @test e isa BuildSiteError
    @test e.index == 2 && e.cause isa ArgumentError
end

# =======================================================================
# SECTION 2 — Geometry
# =======================================================================

@testset "a rotator is a point of the path (T-GUARDRAIL)" begin
    function path(with_rotators)
        pb = PathBuilder()
        with_rotators && rotator!(pb, rotator_random(Xoshiro(1)))
        straight!(pb; length = 1.0)
        with_rotators && rotator!(pb, rotator_random(Xoshiro(2)))
        bend!(pb; radius = 0.06, angle = π / 2, axis_angle = 0.4)
        with_rotators && rotator!(pb, rotator_random(Xoshiro(3)))
        helix!(pb; radius = 0.05, pitch = 0.03, turns = 0.7)
        with_rotators && rotator!(pb, rotator_random(Xoshiro(4)))
        return build(pb)
    end
    plain, rotated = path(false), path(true)
    @test arc_length(rotated) == arc_length(plain)
    @test breakpoints(rotated) == breakpoints(plain)
    # The placement loop carries the frame through a rotator unchanged, so every
    # downstream query is bit-identical.
    for s in range(0.0, arc_length(plain); length = 17)
        @test position(rotated, s) == position(plain, s)
        @test bishop_frame(rotated, s) == bishop_frame(plain, s)
    end
end

@testset "a rotator shows its Stokes rotation angle (T-GUARDRAIL)" begin
    # α₀ = 0.6 ⇒ Stokes rotation 2·acos(0.6) = 106.26°; −J names the same rotation.
    @test sprint(show, _rot_segment(rotator((0.6, 0.8, 0.0, 0.0)))) == "Rotator(106.26°)"
    @test sprint(show, _rot_segment(rotator((-0.6, 0.8, 0.0, 0.0)))) == "Rotator(106.26°)"
    # An uncertain rotator's samples turn by different angles.
    x = Particles([0.6, -0.6, 0.2])
    @test sprint(show, _rot_segment(rotator((x, 0.8, 0.0, 0.0)))) == "Rotator(uncertain)"
end

# =======================================================================
# SECTION 3 — Propagation
# =======================================================================

# A spun, twisted fiber of a straight and a bend; `at[k]` holds the rotators authored
# before segment k (k = 3 is after the last segment).
function _rot_fiber(at)
    pb = PathBuilder()
    spin!(pb; rate = 2.0)
    foreach(R -> rotator!(pb, R), at[1])
    straight!(pb; length = 1.0, twist = 0.3)
    foreach(R -> rotator!(pb, R), at[2])
    bend!(pb; radius = 0.06, angle = π / 2, axis_angle = 0.4)
    foreach(R -> rotator!(pb, R), at[3])
    return Fiber(pb; cross_section = _ROT_XS)
end

const _ROT_PARAMS = SolverParams(rtol = 1e-12, atol = 1e-15)

# A rotator-free fiber's propagator pair over its breakpoints `b[i:j]`, from the identity,
# by the material-frame driver the fiber entry points drive.
_rot_span(f, i, j; h_start = nothing) = Bifrost.PathIntegral._propagate_fiber_frame_sensitivity(
    Bifrost.FiberPath._generator_K_material(f, _ROT_LAMBDA),
    Bifrost.FiberPath._generator_Kω_material(f, _ROT_LAMBDA),
    Bifrost.FiberPath._material_frame(f), fiber_breakpoints(f)[i:j];
    J0 = Matrix{ComplexF64}(I, 2, 2), verbose = false, params = _ROT_PARAMS,
    period = Bifrost.FiberPath._material_periods(f), h_start)

@testset "a site's rotator factor, bit for bit (T-GUARDRAIL)" begin
    # A site's factor is the product of the rotators authored there, a later one on the
    # left, by the 2×2 product `JonesMatrix *` uses; the factor at the fiber entry is J0,
    # and a fiber without rotators has the identity and no jumps. Sites: two rotators at
    # the entry, two mid-fiber, one at the end. Catches a factor dropped, doubled or
    # composed out of order, and a site keyed off its breakpoint. A lane's factors are
    # its own scalar fiber's, so one lane's sample never reaches another.
    FP = Bifrost.FiberPath
    bits(X) = reinterpret(UInt64, ComplexF64.(vec(Matrix(X))))
    A, B, C, D, E = (rotator_random(Xoshiro(k)) for k in 71:75)
    f = _rot_fiber(([A, B], [C, D], [E]))
    b = fiber_breakpoints(f)
    r = FP._fiber_rotators(f)
    @test bits(r.J0) == bits(B * A)
    @test !haskey(r.jumps, b[1])
    @test haskey(r.jumps, b[2]) && bits(r.jumps[b[2]]) == bits(D * C)
    @test haskey(r.jumps, b[3]) && bits(r.jumps[b[3]]) == bits(E)
    plain = _rot_fiber(([], [], []))
    none = FP._fiber_rotators(plain)
    @test bits(none.J0) == bits(Matrix{ComplexF64}(I, 2, 2))
    @test !any(u -> haskey(none.jumps, u), fiber_breakpoints(plain))
    # A grid without the mid-fiber site leaves its factor nowhere to act.
    err = try
        FP._fiber_rotators(f, b[[1, 3]])
    catch e
        e
    end
    @test err isa ArgumentError && occursin("not a breakpoint", err.msg)

    group = ParticleGroup()
    newparticle!(group, ("q0", "q1", "q2", "q3"), MvNormal(zeros(4), I(4)))
    draw, q0, q1, q2, q3 = solve(group; nsamples = 3)
    q0.particles .= [0.3, 0.8, -0.6]
    q1.particles .= [0.5, -0.1, 0.2]
    q2.particles .= [-0.7, 0.4, 0.1]
    q3.particles .= [0.2, 0.45, 0.9]
    U = rotator((q0, q1, q2, q3))
    path = PathModel()
    rotator!(path, A)
    rotator!(path, U)
    straight!(path; length = 1.0)
    rotator!(path, U)
    rotator!(path, C)
    straight!(path; length = 0.5)
    ensemble = solve(FiberModel(path; cross_section = _ROT_XS, T_ref_K = 293.15);
                     uncertainty = draw)
    lanes, nominal = getfield(ensemble, :_samples), getfield(ensemble, :_nominal)
    rl = FP._fiber_rotators_lanes(lanes, nominal)
    u = fiber_breakpoints(nominal)[2]
    for j in eachindex(lanes)
        own = FP._fiber_rotators(lanes[j])
        @test bits(rl.J0.v[j]) == bits(own.J0)
        @test bits(rl.jumps[u].v[j]) == bits(own.jumps[fiber_breakpoints(lanes[j])[2]])
    end
end

@testset "a rotator composes exactly where it is authored (T-PHYSICS)" begin
    # Concatenating two elements of the coupled system dJ/ds = K·J, dG/ds = Kω·J + K·G is
    # exact and analytic: J = J_b·J_a and G = G_b·J_a + J_b·G_a. A rotator is achromatic,
    # so it enters as (R, 0). The expected values are that law applied to the
    # rotator-free fiber's two spans, each solved from the identity, so the test pins
    # where the factor acts, not how a span is integrated.
    plain = _rot_fiber(([], [], []))
    b = fiber_breakpoints(plain)
    @test length(b) == 3
    Ja, Ga, _, h = _rot_span(plain, 1, 2)
    Jb, Gb, _ = _rot_span(plain, 2, 3; h_start = h)
    A = rotator_random(Xoshiro(61))
    B = rotator_random(Xoshiro(62))
    C = rotator_random(Xoshiro(63))
    solve(at) = _fixed_budget_run(_rot_fiber(at), _ROT_LAMBDA, true, _ROT_PARAMS)
    cases = (
        (name = "none",        at = ([], [], []),     J = Jb * Ja,
         G = Gb * Ja + Jb * Ga),
        (name = "launch",      at = ([A], [], []),    J = Jb * Ja * A,
         G = (Gb * Ja + Jb * Ga) * A),
        (name = "mid",         at = ([], [B], []),    J = Jb * B * Ja,
         G = Gb * B * Ja + Jb * B * Ga),
        (name = "output",      at = ([], [], [C]),    J = C * Jb * Ja,
         G = C * (Gb * Ja + Jb * Ga)),
        # Consecutive rotators act in author order: B, then C.
        (name = "consecutive", at = ([], [B, C], []), J = Jb * C * B * Ja,
         G = Gb * C * B * Ja + Jb * C * B * Ga),
    )
    for c in cases
        @testset "$(c.name)" begin
            run = solve(c.at)
            J, G = run.J, run.J_dw
            # Arbitrary, dominated by the solver at rtol = 1e-12: the coupled step
            # controller measures G too, and a span after a rotator starts from R·G
            # where its reference starts from zero, so the two step differently.
            @test maximum(abs.(J - c.J)) < TEST_GUARD_ROUNDING
            @test maximum(abs.(G - c.G)) < TEST_GUARD_ROUNDING * maximum(abs.(c.G))
        end
    end
end

@testset "an uncertain rotator composes sample by sample (T-PHYSICS)" begin
    # Sample i of the realized fiber applies sample i of each uncertain rotator, so lane i
    # obeys the concatenation law with that sample's matrices: a launch rotator A and a
    # mid-fiber rotator B give J_i = J_b·B_i·J_a·A_i and
    # G_i = (G_b·B_i·J_a + J_b·B_i·G_a)·A_i,
    # against the rotator-free fiber's spans, each solved alone from the identity. The
    # ensemble solve takes A as its entry state and B as a jump, so this catches either
    # reaching a lane with another lane's sample or with its sign dropped. The draw
    # supplies the sample count; its values are replaced so that A's samples are ± pairs,
    # whose entrywise mean is the zero matrix, and B repeats its sample across each pair:
    # lanes 1 and 2 then differ only by the sign of A, which a realization blind to the
    # sign of an SU(2) matrix would erase.
    group = ParticleGroup()
    newparticle!(group, ("a0", "a1", "a2", "a3"), MvNormal(zeros(4), I(4)))
    newparticle!(group, ("b0", "b1", "b2", "b3"), MvNormal(zeros(4), I(4)))
    draw, a0, a1, a2, a3, b0, b1, b2, b3 = solve(group; nsamples = 4)
    qa, qb = (a0, a1, a2, a3), (b0, b1, b2, b3)
    u, v = (0.3, 0.5, -0.7, 0.2), (0.8, -0.1, 0.4, 0.45)
    w, x = (-0.6, 0.2, 0.1, 0.9), (0.05, 0.7, -0.5, -0.3)
    for k in eachindex(qa)
        qa[k].particles .= [u[k], -u[k], v[k], -v[k]]
        qb[k].particles .= [w[k], w[k], x[k], x[k]]
    end
    function model(at)
        path = PathModel()
        foreach(R -> rotator!(path, R), at[1])
        straight!(path; length = 1.0, twist = 0.3)
        foreach(R -> rotator!(path, R), at[2])
        bend!(path; radius = 0.06, angle = π / 2, axis_angle = 0.4)
        return FiberModel(path; cross_section = _ROT_XS, T_ref_K = 293.15, spin = 2.0)
    end
    plain = solve(model(([], [])))
    @test length(fiber_breakpoints(plain)) == 3
    Ja, Ga, _, h = _rot_span(plain, 1, 2)
    Jb, Gb, _ = _rot_span(plain, 2, 3; h_start = h)
    fiber = solve(model(([rotator(qa)], [rotator(qb)])); uncertainty = draw)
    run = _fixed_budget_run(fiber, _ROT_LAMBDA, true, _ROT_PARAMS)
    lane(M, i) = [complex(real(m).particles[i], imag(m).particles[i]) for m in M]
    for i in 1:4
        A = rotator(Tuple(q.particles[i] for q in qa))
        B = rotator(Tuple(q.particles[i] for q in qb))
        J = Jb * B * Ja * A
        G = (Gb * B * Ja + Jb * B * Ga) * A
        # Arbitrary, dominated by the solver at rtol = 1e-12, as in the composition test
        # above; measured 1.4e-15 and 1.5e-15 relative.
        @test maximum(abs.(lane(run.J, i) - J)) < TEST_GUARD_ROUNDING
        @test maximum(abs.(lane(run.J_dw, i) - G)) < TEST_GUARD_ROUNDING * maximum(abs.(G))
    end
end

@testset "a rotator adds no length, phase, or delay of its own (T-PHYSICS)" begin
    # A rotator is zero-length and achromatic, so the domain, the breakpoints and the
    # common-mode phase Φ = ∫β_mean ds are untouched. On the launch it only rotates the
    # input basis: J → J·R and G → G·R leave G·J† — hence the DGD — unchanged.
    plain = _rot_fiber(([], [], []))
    launched = _rot_fiber(([rotator_random(Xoshiro(81))], [], []))
    @test launched.s_end == plain.s_end
    @test fiber_breakpoints(launched) == fiber_breakpoints(plain)
    @test common_mode_phase(launched; λ_m = _ROT_LAMBDA) ==
          common_mode_phase(plain; λ_m = _ROT_LAMBDA)
    function dgd_of(f)
        run = _fixed_budget_run(f, _ROT_LAMBDA, true, SolverParams())
        return dgd(run.J, run.J_dw)
    end
    # Arbitrary, dominated by the solver at the default rtol.
    @test dgd_of(launched) ≈ dgd_of(plain) rtol = TEST_GUARD_ROUNDING
end

@testset "propagation with rotators stays lossless (T-GUARDRAIL)" begin
    f = _rot_fiber(([rotator_random(Xoshiro(71))], [rotator_random(Xoshiro(72))],
                    [rotator_random(Xoshiro(73))]))
    J = _fixed_budget_run(f, _ROT_LAMBDA, true, SolverParams()).J
    @test maximum(abs.(J * J' - I)) < TEST_GUARD_ROUNDING
    @test det(J) ≈ 1.0 atol = TEST_GUARD_ROUNDING
end

@testset "Jones-only and coupled runs apply rotators alike (T-GUARDRAIL)" begin
    f = _rot_fiber(([], [rotator_random(Xoshiro(91))], [rotator_random(Xoshiro(92))]))
    J_only = _fixed_budget_run(f, _ROT_LAMBDA, false, SolverParams()).J
    J_sens = _fixed_budget_run(f, _ROT_LAMBDA, true, SolverParams()).J
    @test J_only == J_sens
    # The Poincaré trace (`inspect`) integrates the transported-frame generator on its
    # own grid; at the output it must reach the state the solve does.
    ψ = Canonical.D()
    S_trace = _fiber_state_trace(f, _ROT_LAMBDA, [f.s_end]; input_state = ψ)[end]
    @test S_trace ≈ stokes(JonesMatrix(J_sens) * ψ) atol = TEST_ARB_1em6
end

# A rotator beside a `jumpto!` connector, which resolves from the position and frame it
# is placed at, or at a spin-run boundary; `where` is `:none`, `:before` or `:after`.
function _rot_connector_fiber(where, R)
    pb = PathBuilder()
    spin!(pb; rate = 2.0)
    straight!(pb; length = 0.5, twist = 0.3)
    where === :before && rotator!(pb, R)
    jumpto!(pb; point = (0.1, 0.05, 0.9))
    where === :after && rotator!(pb, R)
    straight!(pb; length = 0.3)
    return Fiber(pb; cross_section = _ROT_XS)
end
function _rot_spin_boundary_fiber(where, R)
    pb = PathBuilder()
    spin!(pb; rate = 2.0)
    straight!(pb; length = 0.6, twist = 0.3)
    where === :before && rotator!(pb, R)
    spin!(pb; rate = -1.5)
    where === :after && rotator!(pb, R)
    bend!(pb; radius = 0.06, angle = π / 2, axis_angle = 0.4)
    return Fiber(pb; cross_section = _ROT_XS)
end

@testset "a rotator beside a connector or at a spin-run boundary (T-PHYSICS)" begin
    # A rotator is identity geometry and adds no spin, so a connector placed after it
    # resolves as it would without it, and a rotator authored either side of a `spin!`
    # sits at the same point. Each case must then obey the concatenation law at that
    # point, J = J_b·R·J_a and G = G_b·R·J_a + J_b·R·G_a, against the rotator-free
    # fiber's spans either side of it.
    R = rotator_random(Xoshiro(101))
    for (name, make) in (("connector", _rot_connector_fiber),
                         ("spin boundary", _rot_spin_boundary_fiber))
        plain = make(:none, nothing)
        b = fiber_breakpoints(plain)
        for where in (:before, :after)
            @testset "$name, $where" begin
                f = make(where, R)
                # The geometry and the grid are those of the rotator-free fiber.
                @test fiber_breakpoints(f) == b
                for s in range(0.0, f.s_end; length = 9)
                    @test position(f.path, s) == position(plain.path, s)
                    @test bishop_frame(f.path, s) == bishop_frame(plain.path, s)
                end
                c = findfirst(ps -> ps.segment isa RotatorSegment, f.path.seg)
                k = findfirst(==(f.path.u0[c]), b)
                @test k !== nothing && 1 < k < length(b)
                Ja, Ga, _, h = _rot_span(plain, 1, k)
                Jb, Gb, _ = _rot_span(plain, k, length(b); h_start = h)
                run = _fixed_budget_run(f, _ROT_LAMBDA, true, _ROT_PARAMS)
                J, G = run.J, run.J_dw
                # Arbitrary, dominated by the solver, as in the composition test above.
                @test maximum(abs.(J - Jb * R * Ja)) < TEST_GUARD_ROUNDING
                Gx = Gb * R * Ja + Jb * R * Ga
                @test maximum(abs.(G - Gx)) < TEST_GUARD_ROUNDING * maximum(abs.(Gx))
            end
        end
    end
end
