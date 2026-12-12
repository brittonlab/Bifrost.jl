using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em8
using Bifrost.PathIntegral: _fixed_budget_run
using Bifrost.PathIntegral: _propagate_piecewise, _propagate_piecewise_sensitivity
using Bifrost.PathIntegral: SolverParams
using MonteCarloMeasurements: Particles
using StaticArrays: SMatrix, SVector

# The retained numerical run (src/fiber/output-budget.jl:210) integrates the
# generator turned back by the accumulated spin and twist angle θ, plus the frame's own
# circular term, and turns J back at each interval's end. The closed form of a spun
# straight is in test_spun_fiber_closed_form.jl; these cover every other term.

const _MF_λ = 1550e-9
const _MF_XS = SMF28(ellipticity_axis_ratio = 1.03, ellipticity_axis_angle = 0.4)

_mf_unspun() = Fiber(let pb = PathBuilder()
                         straight!(pb; length = 0.4)
                         bend!(pb; radius = 0.06, angle = π / 2, axis_angle = 0.3)
                         helix!(pb; radius = 0.05, pitch = 0.03, turns = 0.7)
                         pb
                     end; cross_section = _MF_XS)

# Every term the frame touches: a constant and a sinusoidal spin rate in two runs,
# mechanical twist of both signs, a bend under tension, a helix, :T_K strain.
_mf_everything() = Fiber(let pb = PathBuilder()
                             spin!(pb; rate = 9.0)
                             straight!(pb; length = 0.4, twist = 1.5,
                                       meta = [MetaAdd(:T_K, -30.0)])
                             bend!(pb; radius = 0.06, angle = π / 2, axis_angle = 0.3,
                                   meta = [MetaAdd(:tension, 2.0)])
                             spin!(pb; rate = (offset = 6.0, amplitude = 4.0,
                                               wavenumber = 3.0, phase = 0.0))
                             helix!(pb; radius = 0.05, pitch = 0.03, turns = 0.7,
                                    twist = -2.0)
                             straight!(pb; length = 0.3)
                             pb
                         end; cross_section = _MF_XS)

# Every row type a solve routes to, around a rotator: straight, bend, helix, catenary and
# the lab-frame connector, with mechanical twist of both signs, a bend under tension and
# `:T_K` strain.
_mf_mixed(spin) = solve(FiberModel(let path = PathModel()
                                       straight!(path; length = 0.4, twist = 1.5,
                                                 meta = [MetaAdd(:T_K, -30.0)])
                                       bend!(path; radius = 0.06, angle = π / 2,
                                             axis_angle = 0.3,
                                             meta = [MetaAdd(:tension, 2.0)])
                                       rotator!(path,
                                                Canonical.rotator((1.0, 0.5, -0.3, 0.8)))
                                       helix!(path; radius = 0.05, pitch = 0.03,
                                              turns = 0.7, twist = -2.0)
                                       catenary!(path; a = 0.8, length = 0.5,
                                                 axis_angle = 0.2)
                                       straight!(path; length = 0.3)
                                       labframe!(path; point = (3.0, 1.0, 4.0))
                                       path
                                   end; cross_section = _MF_XS, T_ref_K = 297.15, spin))

# Bytes one call of `f` allocates, once compiled.
_mf_allocated(f, u) = (f(u); @allocated f(u))

@testset "unspun, untwisted fibre solves in the transported frame (T-GUARDRAIL)" begin
    # There θ ≡ 0 and the frame is the identity, so the fixed run must be the
    # transported-frame integration of generator_K bit for bit. Catches a frame that
    # leaks a rotation or a frame term into a fibre with nothing to turn.
    f = _mf_unspun()
    params = SolverParams(rtol = 1e-10)
    run = _fixed_budget_run(f, _MF_λ, false, params)
    J, st = run.J, run.stats
    Jt, stt = _propagate_piecewise(generator_K(f, _MF_λ), fiber_breakpoints(f);
                                   verbose = false, params)
    @test J == Jt
    @test st == stt
    run = _fixed_budget_run(f, _MF_λ, true, params)
    J, G = run.J, run.J_dw
    Jt, Gt, _ = _propagate_piecewise_sensitivity(generator_K(f, _MF_λ),
                                                 generator_Kω(f, _MF_λ),
                                                 fiber_breakpoints(f); verbose = false,
                                                 params)
    @test J == Jt
    @test G == Gt
end

@testset "material-frame solve equals the transported-frame solve (T-COMPARE)" begin
    # Two numerical routes: a fixed run in the material frame, and a
    # direct transported-frame integration of generator_K/generator_Kω. They share the
    # generator, not the frame algebra, so this catches a sign or transpose error in the
    # conjugation, a wrong frame rate, a frame angle read from a neighbouring row, or G
    # not turning with J; any of those moves J by ≥ 1e-3 here. Tolerances: arbitrary,
    # dominated by the two solves' truncation error, measured at 1.5e-9 on J, 2.2e-9 on
    # G (relative) and 1.1e-9 on DGD (relative); the gap shrinks 4.6× per decade of
    # rtol, so the two converge to one solution.
    f = _mf_everything()
    run = _fixed_budget_run(f, _MF_λ, true, SolverParams(rtol = 1e-12, atol = 1e-16))
    J, G = run.J, run.J_dw
    Jt, Gt, _ = _propagate_piecewise_sensitivity(
        generator_K(f, _MF_λ), generator_Kω(f, _MF_λ), fiber_breakpoints(f);
        verbose = false, params = SolverParams(rtol = 1e-13, atol = 1e-16))
    @test maximum(abs.(J .- Jt)) < TEST_ARB_1em8
    @test maximum(abs.(G .- Gt)) < TEST_ARB_1em8 * maximum(abs.(Gt))
    @test dgd(J, G) ≈
          dgd(Jt, Gt) rtol = TEST_ARB_1em8
    Jj = _fixed_budget_run(f, _MF_λ, false, SolverParams(rtol = 1e-12, atol = 1e-16)).J
    @test maximum(abs.(Jj .- Jt)) < TEST_ARB_1em8
end

@testset "material-frame generators infer and add no allocation (T-GUARDRAIL)" begin
    # The solver calls K̃ and K̃ω at every step. A frame angle or rate that does not
    # infer hands them back as `Any`, and each call then boxes its result: K̃ allocated
    # 256 B or more per call beyond `generator_K` on every row here while the spin rate
    # did not infer. The spin forms are none, a constant and the named sinusoid. Every
    # row with length, of every type, allocates nothing.
    S = SMatrix{2,2,ComplexF64,4}
    sinusoid = (offset = 6.0, amplitude = 4.0, wavenumber = 3.0, phase = 0.2)
    for f in (_mf_mixed(nothing), _mf_mixed(9.0), _mf_mixed(sinusoid), _mf_everything())
        K, Kω = generator_K(f, _MF_λ), generator_Kω(f, _MF_λ)
        K̃ = Bifrost.FiberPath._generator_K_material(f, _MF_λ)
        K̃ω = Bifrost.FiberPath._generator_Kω_material(f, _MF_λ)
        p = f.path
        for c in eachindex(p.seg)
            p.L0[c] > 0 || continue
            u = p.u0[c] + 0.37 * p.L0[c]
            @test (@inferred K̃(u)) isa S
            @test (@inferred K̃ω(u)) isa S
            for g in (K, K̃, Kω, K̃ω)
                @test _mf_allocated(g, u) == 0
            end
        end
    end
end

@testset "a lab-frame connector row adds no allocation of its own (T-GUARDRAIL)" begin
    # The connector answers its geometry queries through the row table of its inner path.
    # Reached through the path's `Vector{PlacedSegment}` they returned `Any` and allocated
    # 2192 B per generator call. Tension is read once per row from the fiber's column, so
    # neither the connector's queries nor its generators allocate.
    PG = Bifrost.PathGeometry
    S = SVector{3,Float64}
    f = solve(FiberModel(let path = PathModel()
                             straight!(path; length = 0.4)
                             bend!(path; radius = 0.06, angle = π / 2, axis_angle = 0.3)
                             labframe!(path; point = (3.0, 1.0, 4.0))
                             path
                         end; cross_section = _MF_XS, T_ref_K = 297.15))
    p = f.path
    c_bend, c_conn = 2, 3
    @test p.seg[c_conn].segment isa PG._ArcConnector
    conn = p.seg[c_conn].segment
    for s in (0.0, 0.3 * conn.path.L0[1], arc_length(conn) / 2, arc_length(conn))
        for q in (PG.position_local, PG.tangent_local, PG._curvature_vector_local,
                  PG._normal_local, PG._binormal_local)
            @test (@inferred q(conn, s)) isa S
            @test _mf_allocated(x -> q(conn, x), s) == 0
        end
        curvature = PG.curvature
        @test (@inferred curvature(conn, s)) isa Float64
        @test _mf_allocated(x -> curvature(conn, x), s) == 0
        @test (@inferred PG._parallel_transport_local(conn, S(1.0, 0.0, 0.0), s)) isa S
    end
    for g in (generator_K, generator_Kω,
              (f, λ) -> Bifrost.FiberPath._generator_K_material(f, λ),
              (f, λ) -> Bifrost.FiberPath._generator_Kω_material(f, λ))
        G = g(f, _MF_λ)
        ub = p.u0[c_bend] + 0.37 * p.L0[c_bend]
        uc = p.u0[c_conn] + 0.37 * p.L0[c_conn]
        @test _mf_allocated(G, ub) == 0
        @test _mf_allocated(G, uc) == 0
    end
end

# ----------------------------
# The Floquet shortcut on helix rows
# ----------------------------

const _MF_PI = Bifrost.PathIntegral
const _MF_FP = Bifrost.FiberPath

# A 40-turn coil, about 20 m, under every term its material-frame period depends on: a
# constant spin rate, mechanical twist, `:T_K` strain and tension. Its row holds twelve
# periods of P ≈ 1.66 m.
_mf_coil_builder(meta) = let pb = PathBuilder()
    spin!(pb; rate = 1.3)
    helix!(pb; radius = 0.08, pitch = 0.004, turns = 40, twist = 0.7, meta)
    pb
end
_mf_coil() = Fiber(_mf_coil_builder([MetaAdd(:T_K, -25.0), MetaAdd(:tension, 1.5)]);
                   cross_section = _MF_XS)
_mf_coil_model(meta) = FiberModel(_mf_coil_builder(meta); cross_section = _MF_XS)

_mf_no_period = (a, b) -> nothing
_mf_lane_gap(A, B) = maximum(maximum(abs, a - b) for (a, b) in zip(A.v, B.v))

@testset "Floquet solve of a helix equals direct integration (T-COMPARE)" begin
    # The shortcut integrates one period, raises the propagator (and, coupled, the
    # block [M F; 0 M]) to the power of the whole periods the row holds, and integrates
    # the remainder. The reference integrates the same material-frame generator across
    # the row step by step: the two share the generator, not the power or the
    # remainder. A power off by one moves J by 0.78 here, and dropping the block's F
    # term moves G by 99 %. Tolerances: arbitrary, dominated by truncation error,
    # measured at 1.9e-11 on J, 9.5e-11 on G (relative) and 9.4e-11 on DGD (relative),
    # the lanes alike; the gap shrinks 6× per decade of rtol, as direct integration's
    # own does.
    f = _mf_coil()
    br = fiber_breakpoints(f)
    @test length(br) == 2
    P = _MF_FP._material_periods(f)(br[1], br[2])
    @test _MF_PI._floquet_periods(br[1], br[2], P) == 12
    K, Kω = _MF_FP._generator_K_material(f, _MF_λ), _MF_FP._generator_Kω_material(f, _MF_λ)
    frame = _MF_FP._material_frame(f)
    J0 = Matrix{ComplexF64}(I, 2, 2)
    solve(rtol, period) = _MF_PI._propagate_fiber_frame_sensitivity(
        K, Kω, frame, br; J0, verbose = false, period,
        params = SolverParams(rtol = rtol, atol = 1e-16))
    Jt, Gt, _ = solve(1e-13, _mf_no_period)
    J, G, _ = solve(1e-11, _MF_FP._material_periods(f))
    @test maximum(abs.(J .- Jt)) < TEST_ARB_1em8
    @test maximum(abs.(G .- Gt)) < TEST_ARB_1em8 * maximum(abs.(Gt))
    @test dgd(J, G) ≈
          dgd(Jt, Gt) rtol = TEST_ARB_1em8
    Jj = _fixed_budget_run(f, _MF_λ, false, SolverParams(rtol = 1e-11, atol = 1e-16)).J
    @test maximum(abs.(Jj .- Jt)) < TEST_ARB_1em8

    # The same on lanes, through the lane state algebra: thermal lanes share the period.
    m = _mf_coil_model([MetaAdd(:T_K, Particles([-25.0, -5.0, 10.0])),
                        MetaAdd(:tension, 1.5)])
    lanes = [Fiber(scalarize(m, j)) for j in 1:particle_count(m)]
    nominal = Fiber(_MF_FP._nominal_realization(m))
    bn = fiber_breakpoints(nominal)
    periods = _MF_FP._material_periods_lanes(lanes, nominal)
    @test _MF_PI._floquet_periods(bn[1], bn[2], periods(bn[1], bn[2])) >= 2
    Kl = _MF_FP._generator_K_material_lanes(lanes, nominal, _MF_λ)
    Kωl = _MF_FP._generator_Kω_material_lanes(lanes, nominal, _MF_λ)
    framel = _MF_FP._material_frame_lanes(lanes, nominal)
    J0l = _MF_PI._identity_lanes(length(lanes))
    solvel(rtol, period) = _MF_PI._propagate_fiber_frame_sensitivity(
        Kl, Kωl, framel, bn; J0 = J0l, verbose = false, period,
        params = SolverParams(rtol = rtol, atol = 1e-16))
    Jlt, Glt, _ = solvel(1e-13, _mf_no_period)
    Jl, Gl, _ = solvel(1e-11, periods)
    @test _mf_lane_gap(Jl, Jlt) < TEST_ARB_1em8
    @test _mf_lane_gap(Gl, Glt) < TEST_ARB_1em8 * maximum(maximum(abs, g) for g in Glt.v)
end

@testset "lanes take the shortcut only when all lanes share the period (T-GUARDRAIL)" begin
    # Strain stretches a lane's coil and its period alike, so thermal lanes share one
    # period in reference coordinate; a lane-by-lane coil radius gives each lane its
    # own, and those lanes integrate directly. A spin rate that varies along the row
    # leaves no period at all. Catches a shortcut taken with one lane's period for all.
    for (meta, shared) in (([MetaAdd(:T_K, Particles([-25.0, -5.0, 10.0]))], true),
                           ([MetaMul(:radius, Particles([0.99, 1.0, 1.01]))], false))
        m = _mf_coil_model(meta)
        lanes = [Fiber(scalarize(m, j)) for j in 1:particle_count(m)]
        nominal = Fiber(_MF_FP._nominal_realization(m))
        bn = fiber_breakpoints(nominal)
        P = _MF_FP._material_periods_lanes(lanes, nominal)(bn[1], bn[2])
        @test (P isa Float64) == shared
    end
    f = Fiber(let pb = PathBuilder()
                  spin!(pb; rate = (offset = 1.3, amplitude = 0.1, wavenumber = 1.0,
                                    phase = 0.0))
                  helix!(pb; radius = 0.08, pitch = 0.004, turns = 40)
                  pb
              end; cross_section = _MF_XS)
    br = fiber_breakpoints(f)
    @test _MF_FP._material_periods(f)(br[1], br[2]) === nothing
end

# ----------------------------
# The interval loop
# ----------------------------

# Bytes a fiber-frame solve over `n` equal intervals of [0, 1] allocates beyond the stats
# vector it returns, once compiled: Jones-only and coupled. The type parameters
# specialize the helper on its callables, as the solver's callers are.
function _mf_frame_bytes(K::TK, Kω::TKω, period::TP, n) where {TK,TKω,TP}
    breaks = collect(range(0.0, 1.0; length = n + 1))
    frame(a, b) = (max(a - 0.5, 0.0), max(b - 0.5, 0.0))    # zero on the first half
    kw = (; J0 = Matrix{ComplexF64}(I, 2, 2), verbose = false, period,
          params = SolverParams(rtol = 1e-8, atol = 1e-11))
    jones() = _MF_PI._propagate_fiber_frame(K, frame, breaks; kw...)
    coupled() = _MF_PI._propagate_fiber_frame_sensitivity(K, Kω, frame, breaks; kw...)
    function stats()
        v = _MF_PI.PropagatorStats[]
        for _ in 1:n
            push!(v, _MF_PI.PropagatorStats(1, 0))
        end
        return v
    end
    jones(), coupled(), stats()
    s = @allocated stats()
    return (@allocated jones()) - s, (@allocated coupled()) - s
end

@testset "the fiber-frame loop allocates nothing per interval (T-GUARDRAIL)" begin
    # J and G stay static 2×2s from one interval to the next and become a `Matrix` once,
    # at the end, so twice the intervals allocate the same bytes beyond their stats.
    # Catches a loop that hands back a fresh `Matrix` per interval, and a J whose type
    # follows the frame angle (`_rotate_in` returns J as it came at a zero angle), which
    # boxes J and reaches the interval by dynamic dispatch. Directly and through the
    # Floquet shortcut, which here takes four and two periods per interval.
    σx = SMatrix{2,2,ComplexF64,4}(0, 1, 1, 0)
    σz = SMatrix{2,2,ComplexF64,4}(1, 0, 0, -1)
    P = 1 / 64
    K(s) = 2im * (cos(2π * s / P) * σx + sin(2π * s / P) * σz)
    Kω(s) = 1e-3im * (cos(2π * s / P) * σx + sin(2π * s / P) * σz)
    for period in (_mf_no_period, (a, b) -> P)
        @test _mf_frame_bytes(K, Kω, period, 32) == _mf_frame_bytes(K, Kω, period, 16)
    end
end
