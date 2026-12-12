using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_ARB_1em6, TEST_GUARD_ROUNDING
using Bifrost: TEST_ARB_1em12
using MonteCarloMeasurements

# Fiber-layer thermal interpretation: Fiber(builder; …) bakes :T_K into
# an isotropic length scaling (1 + α_lin·ΔT) using the cladding CTE, then builds
# once. α_lin is consulted lazily — only when a :T_K segment is present.

const _FT_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036),
    SilicaGermaniaGlass(0.0),     # pure silica cladding → α_lin = SILICA_CTE
    8.2e-6,
    125e-6,
)
const _FT_T_REF = 250.0
const _FT_ALPHA = cte(_FT_XS.cladding_material, _FT_T_REF)

# ΔT that produces a given total-length factor α = 1 + α_lin·ΔT.
_ft_ΔT_for(α) = (α - 1) / _FT_ALPHA
_ft_factor(ΔT) = 1 + _FT_ALPHA * ΔT
_ft_mcm(α)    = [MetaAdd(:T_K, _ft_ΔT_for(α))]

function _ft_spec(f::Function; spin_rate = nothing)
    sb = PathBuilder()
    spin_rate === nothing || spin!(sb; rate = spin_rate)
    f(sb)
    return sb
end

# The unstrained geometry build and the strained fiber's built path: both a `Path`, so
# they compare row for row.
_ft_baseline(f; spin_rate = nothing) = build(_ft_spec(f; spin_rate = spin_rate))
_ft_scaled(f; spin_rate = nothing)   =
    Fiber(_ft_spec(f; spin_rate = spin_rate);
          cross_section = _FT_XS, T_ref_K = _FT_T_REF).path

# -----------------------------------------------------------------------
# Uniform thermal scaling via :T_K
# -----------------------------------------------------------------------

@testset "Fiber :T_K — uniform scales interior arc length by α" begin
    # T-PHYSICS: uniform α on every segment multiplies total interior arc length
    # by α.
    α = _ft_factor(40.0)
    spec = sb -> begin
        straight!(sb; length = 1.0, meta = _ft_mcm(α))
        bend!(sb; radius = 0.1, angle = π / 2, meta = _ft_mcm(α))
    end
    ib = sum(arc_length(ps.segment) for ps in _ft_baseline(spec).seg)
    is = sum(arc_length(ps.segment) for ps in _ft_scaled(spec).seg)
    @test is ≈ α * ib atol = TEST_GUARD_ROUNDING
end

@testset "Fiber :T_K — preserves joint tangent continuity" begin
    # T-GUARDRAIL
    spec = sb -> begin
        straight!(sb; length = 0.5, meta = _ft_mcm(_ft_factor(-20.0)))
        bend!(sb; radius = 0.1, angle = π / 3, meta = _ft_mcm(_ft_factor(-20.0)))
    end
    path = _ft_scaled(spec)
    for c in (firstindex(path.seg) + 1):lastindex(path.seg)
        s_joint = path.u0[c]
        T_before = tangent(path, s_joint - 1e-9)
        T_after  = tangent(path, s_joint + 1e-9)
        @test norm(T_before - T_after) < TEST_ARB_1em6
    end
end

@testset "Fiber :T_K — BendSegment preserves angle, scales radius" begin
    # T-PHYSICS: α scales R_eff = α·R; swept angle preserved.
    α = _ft_factor(40.0)
    spec = sb -> bend!(sb; radius = 0.1, angle = π / 3, axis_angle = 0.0,
                        meta = _ft_mcm(α))
    seg1 = _ft_baseline(spec).seg[1].segment
    seg2 = _ft_scaled(spec).seg[1].segment
    @test seg2.radius ≈ α * seg1.radius
    @test seg2.angle == seg1.angle
    @test arc_length(seg2) ≈ α * arc_length(seg1)
end

@testset "Fiber :T_K — CatenarySegment scales arc length and parameter a" begin
    # T-PHYSICS
    α = _ft_factor(-40.0)
    spec = sb -> catenary!(sb; a = 0.2, length = 1.0, meta = _ft_mcm(α))
    seg  = _ft_baseline(spec).seg[1].segment
    segs = _ft_scaled(spec).seg[1].segment
    @test segs.a ≈ α * seg.a
    @test segs.length ≈ α * seg.length
    @test arc_length(segs) ≈ α * arc_length(seg)
end

@testset "Fiber :T_K — HelixSegment scales arc length but preserves turns" begin
    α = _ft_factor(-40.0)
    spec = sb -> helix!(sb; radius = 0.03, pitch = 0.01, turns = 2.0, meta = _ft_mcm(α))
    seg  = _ft_baseline(spec).seg[1].segment
    segs = _ft_scaled(spec).seg[1].segment
    @test segs.turns == seg.turns
    @test segs.radius ≈ α * seg.radius
    @test segs.pitch ≈ α * seg.pitch
    @test arc_length(segs) ≈ α * arc_length(seg)
end

# -----------------------------------------------------------------------
# Per-segment independence
# -----------------------------------------------------------------------

@testset "Fiber :T_K — per-segment scaling applies independently" begin
    α = _ft_factor(-40.0)
    path = _ft_scaled() do sb
        straight!(sb; length = 1.0, meta = _ft_mcm(1.0))   # α = 1 via ΔT = 0
        straight!(sb; length = 1.0, meta = _ft_mcm(α))
    end
    @test arc_length(path.seg[1].segment) ≈ 1.0
    @test arc_length(path.seg[2].segment) ≈ α
end

@testset "Fiber :T_K — temperature derived on demand from segment meta" begin
    # T-GUARDRAIL: `temperature(f, s)` recovers each segment's `:T_K` excursion at
    # query time via `local_segment(f.path, s)` — no thermal state on `Fiber`.
    ΔT = 12.0
    spec = _ft_spec() do sb
        straight!(sb; length = 1.0, meta = [MetaAdd(:T_K, ΔT)])
        straight!(sb; length = 1.0)
    end
    f = Fiber(spec; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    s1 = 0.5 * f.path.L0[1]
    s2 = f.path.u0[2] + 0.5 * f.path.L0[2]

    @test temperature(f, s1) ≈ _FT_T_REF + ΔT
    @test temperature(f, s2) ≈ _FT_T_REF
end

@testset "Fiber :T_K — segments without MCM annotations default to α = 1.0" begin
    α = _ft_factor(-40.0)
    path = _ft_scaled() do sb
        straight!(sb; length = 1.0)                     # no meta → α = 1
        straight!(sb; length = 2.0, meta = _ft_mcm(α))
    end
    @test arc_length(path.seg[1].segment) ≈ 1.0
    @test arc_length(path.seg[2].segment) ≈ 2α
end

# -----------------------------------------------------------------------
# Composition: :T_K then field-level MCM
# -----------------------------------------------------------------------

@testset "Fiber :T_K — combined :T_K and direct :length on StraightSegment" begin
    # Thermal length scaling (via CTE) first, then the direct :length additive
    # offset on top.
    seg = _ft_scaled() do sb
        straight!(sb; length = 1.0, meta = [MetaAdd(:T_K, 10.0), MetaAdd(:length, 0.001)])
    end.seg[1].segment
    expected = 1.0 * (1 + _FT_ALPHA * 10.0) + 0.001
    @test seg.length ≈ expected atol = TEST_GUARD_ROUNDING
end

# -----------------------------------------------------------------------
# MCM: Particles flow through via a Particles-valued ΔT
# -----------------------------------------------------------------------

@testset "Fiber :T_K — Particles ΔT is rejected at binding; scalarize resolves it" begin
    # T-GUARDRAIL: geometry binding is scalar-only, so a Particles-valued ΔT on
    # the direct Fiber path errors with a pointer to the model API. Each scalar
    # realization of the model then scales exactly as a hand-authored scalar ΔT.
    ΔT_vals = [-10.0, -2.0, 2.0, 10.0]
    mk(x) = _ft_spec() do sb
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:T_K, x)])
    end
    err = try
        Fiber(mk(Particles(ΔT_vals)); cross_section = _FT_XS, T_ref_K = _FT_T_REF)
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("scalar-only", err.msg)
    @test occursin("FiberModel", err.msg)

    model = FiberModel(mk(Particles(ΔT_vals));
                       cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    for (i, ΔT) in enumerate(ΔT_vals)
        seg_i = Fiber(scalarize(model, i)).path.seg[1].segment
        @test arc_length(seg_i) ≈
              0.05 * (π / 2) * (1 + _FT_ALPHA * ΔT) rtol = TEST_GUARD_ROUNDING
    end
end

# -----------------------------------------------------------------------
# Lazy α_lin: cte is consulted only when :T_K is present
# -----------------------------------------------------------------------

@testset "Fiber :T_K — cte-less cladding errors only when :T_K is present" begin
    # T-GUARDRAIL: a fluorine-doped cladding has no defined CTE. A non-thermal
    # fiber builds (cte never consulted); a :T_K fiber errors from cte.
    clad_f = SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.01))
    xs_f = StepIndexCrossSection(SilicaGermaniaGlass(0.036), clad_f, 8.2e-6, 125e-6)
    plain = Fiber(_ft_spec(sb -> straight!(sb; length = 1.0));
                  cross_section = xs_f, T_ref_K = _FT_T_REF)
    @test plain isa Fiber
    @test_throws UnsupportedPropertyError Fiber(
        _ft_spec(sb -> straight!(sb; length = 1.0, meta = [MetaAdd(:T_K, 10.0)]));
        cross_section = xs_f, T_ref_K = _FT_T_REF)
end

# -----------------------------------------------------------------------
# Terminal jumpto! connector thermal expansion
# -----------------------------------------------------------------------

@testset "Fiber :T_K — a terminal jumpto! expands the connector by τ, endpoint fixed" begin
    # T-PHYSICS: a :T_K on a jumpto! connector scales its arc length by τ, still
    # landing at its fixed target.
    ΔT = 100.0
    P  = (0.1, 0.0, 0.5)
    R, φ0 = 0.02, π / 6
    sb = PathBuilder()
    straight!(sb; length = 0.5)
    jumpto!(sb; point = P, incoming_tangent = (1.0, 0.0, 0.0), meta = [MetaAdd(:T_K, ΔT)],
            min_bend_radius = R)
    # L0 is the unstrained connector with its expansion joint at the nominal angle
    # φ0 = π/6, the default `joint_angle`: the build without the joint plus the joint's
    # added length 4R(φ0 − sin φ0), with R the connector's min_bend_radius.
    L0 = Float64(arc_length(build(sb).seg[end].segment)) + 4R * (φ0 - sin(φ0))

    f = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    τ = 1 + _FT_ALPHA * ΔT
    @test isapprox(Float64(arc_length(f.path.seg[end].segment)),
                   τ * L0; rtol = TEST_ARB_1em6)
    s_end = Float64(arc_length(f.path))
    @test isapprox(collect(position(f.path, s_end)), collect(P); atol = TEST_ARB_1em12)
end

# -----------------------------------------------------------------------
# Connector meta validation: only MetaAdd(:T_K, …) is supported on jumpto!
# -----------------------------------------------------------------------

@testset "Fiber — field MCM on a terminal jumpto! errors; :T_K / Nickname are fine" begin
    # T-GUARDRAIL: the connector supports only MetaAdd(:T_K, …).
    # A field-level MetaAdd/MetaMul (or a multiplicative :T_K) on the connector is
    # rejected at Fiber construction rather than silently ignored.
    mk(meta) = begin
        sb = PathBuilder()
        straight!(sb; length = 0.5)
        jumpto!(sb; point = (0.1, 0.0, 0.5),
                incoming_tangent = (1.0, 0.0, 0.0), meta = meta, min_bend_radius = 0.02)
        sb
    end
    @test_throws ArgumentError Fiber(mk([MetaAdd(:length, 0.01)]);
                                     cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    @test_throws ArgumentError Fiber(mk([MetaMul(:T_K, 1.1)]);
                                     cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    # Supported: thermal :T_K, and a plain Nickname.
    @test Fiber(mk([MetaAdd(:T_K, 10.0)]);
                cross_section = _FT_XS, T_ref_K = _FT_T_REF) isa Fiber
    @test Fiber(mk([Nickname("connector")]);
                cross_section = _FT_XS, T_ref_K = _FT_T_REF) isa Fiber
end

# -----------------------------------------------------------------------
# min_bend_radius is honored on jumpto!
# -----------------------------------------------------------------------

@testset "Fiber — terminal jumpto! min_bend_radius honored (no :T_K)" begin
    # T-GUARDRAIL: with a generous radius limit the build succeeds and respects it.
    sb = PathBuilder()
    straight!(sb; length = 0.2)
    jumpto!(sb; point = (0.1, 0.0, 0.4), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.02)
    f = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    conn = f.path.seg[end].segment
    L = arc_length(conn)
    ss = range(0.0, Float64(L); length = 64)
    κ_peak = maximum(curvature(conn, s) for s in ss)
    @test κ_peak <= 1 / 0.02 + 1e-6
end

@testset "Fiber — terminal jumpto! min_bend_radius honored under :T_K" begin
    # T-GUARDRAIL: a connector carrying :T_K thermally expands
    # (target-length solve) yet still respects a feasible min_bend_radius — the
    # solver validates peak curvature against the limit post-hoc.
    sb = PathBuilder()
    straight!(sb; length = 0.2)
    jumpto!(sb; point = (0.1, 0.0, 0.4), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.02, meta = [MetaAdd(:T_K, 50.0)])
    f = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    conn = f.path.seg[end].segment
    L = Float64(arc_length(conn))
    κ_peak = maximum(curvature(conn, s) for s in range(0.0, L; length = 64))
    @test κ_peak <= 1 / 0.02 + 1e-6
end

@testset "Fiber — interior jumpto! min_bend_radius honored" begin
    # T-GUARDRAIL: an interior connector's min_bend_radius is honored at placement-time
    # resolution (unaffected by the thermal/perturb path).
    sb = PathBuilder()
    # Absolute target of the former relative jump (Δ = (0.1, 0.0, 0.3)).
    jumpto!(sb; point = (0.1, 0.0, 0.3), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.02)
    straight!(sb; length = 0.1)
    f = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    conn = f.path.seg[1].segment
    L = arc_length(conn)
    ss = range(0.0, Float64(L); length = 64)
    κ_peak = maximum(curvature(conn, s) for s in ss)
    @test κ_peak <= 1 / 0.02 + 1e-6
end

# -----------------------------------------------------------------------
# Interior jumpto! connector strain
# -----------------------------------------------------------------------
#
# Arc length and turns at rtol 1e-6: the connector solve's λ bisection stops at a
# relative bracket of 1e-6 (`rel_tol` in `_build_cubic_connector`), which bounds the
# re-solved arc length at that order. ΔT = −40 K keeps every segment inside the
# material layer's guarded temperature window; its |τ − 1| ≈ 2e-5 is 20× that budget.
# The endpoint at atol 1e-12 is a guard, arbitrary, dominated by rounding in the
# placement transforms (measured 6e-17).

const _FT_JT_P = (0.3, 0.1, 0.6)

# straight 0.3 → jumpto!(_FT_JT_P) → straight 0.2, with strain meta upstream and on the
# connector itself.
function _ft_jumpto_interior(; upstream = AbstractMeta[], own = AbstractMeta[],
                             twist = nothing)
    sb = PathBuilder()
    straight!(sb; length = 0.3, meta = upstream)
    jumpto!(sb; point = _FT_JT_P, incoming_tangent = (1.0, 0.0, 0.0), twist, meta = own,
            min_bend_radius = 0.1)
    straight!(sb; length = 0.2)
    return sb
end

@testset "Fiber :T_K — interior jumpto! re-solves to τ·L0, endpoint fixed" begin
    # T-PHYSICS: a connector's own :T_K expands its glass by τ = 1 + α_lin·ΔT. Its
    # endpoint is fixed, so it re-solves to the arc length τ·L0 (L0 its nominal length)
    # with its twist rate divided by τ, conserving its authored turns τm·L0. Catches an
    # interior connector that ignores its own strain, takes L0 from the strained rather
    # than the nominal build, or keeps its twist rate undivided.
    ΔT = -40.0
    τ  = 1 + _FT_ALPHA * ΔT
    τm = 2.0
    spec = _ft_jumpto_interior(; upstream = [MetaAdd(:T_K, ΔT)],
                               own = [MetaAdd(:T_K, ΔT)], twist = τm)
    R, φ0 = 0.1, π / 6   # R is the min_bend_radius of _ft_jumpto_interior
    # L0 is the unstrained connector with its expansion joint at the nominal angle
    # φ0 = π/6, the default `joint_angle`: the build without the joint plus the joint's
    # added length 4R(φ0 − sin φ0), with R the connector's min_bend_radius.
    L0 = Float64(arc_length(build(spec).seg[2].segment)) + 4R * (φ0 - sin(φ0))
    path = Fiber(spec; cross_section = _FT_XS, T_ref_K = _FT_T_REF).path
    conn = path.seg[2]
    s_in  = path.u0[2]
    s_out = s_in + Float64(arc_length(conn.segment))
    @test s_out - s_in ≈ τ * L0 rtol = TEST_ARB_1em6
    @test position(path, s_out) ≈ collect(_FT_JT_P) atol = TEST_GUARD_ROUNDING
    @test twist_phase(path, s_out) - twist_phase(path, s_in) ≈ τm * L0 rtol = TEST_ARB_1em6
end

@testset "Fiber — a straight-ahead strained jumpto! does not fold (T-GUARDRAIL)" begin
    # A connector whose chord and end tangents lie on one line reaches the longer length
    # τ·L0 that its own :T_K or :tension sets through its expansion joint, whose tangent
    # turns at most 90° away from that line. Catches that length reached by folding the
    # connector back along itself. The 0.57° case is the same connector bowed slightly.
    function straight_ahead(y, meta)
        sb = PathBuilder()
        straight!(sb; length = 0.2)
        jumpto!(sb; point = (0.0, y, 0.7), meta, min_bend_radius = 0.1)
        straight!(sb; length = 0.1)
        return Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    end
    for meta in ([MetaAdd(:T_K, 20.0)], [MetaAdd(:tension, 2.0)]), y in (0.0, 5e-3)
        path = straight_ahead(y, meta).path
        chord = normalize([0.0, y, 0.5])
        ss = range(path.u0[2], path.u0[2] + path.L0[2]; length = 2001)
        @test minimum(s -> dot(tangent(path, s), chord), ss) > 0   # never turns back
    end
end

@testset "Fiber — interior jumpto! rejects unsupported meta; :T_K / Nickname pass" begin
    # T-GUARDRAIL: a connector supports only MetaAdd(:T_K, …), MetaAdd(:tension, …) and
    # Nickname. Catches field-level or multiplicative meta on a connector being ignored
    # silently — a solved connector has no field for it to act on.
    mk(meta) = _ft_jumpto_interior(; own = meta)
    for bad in ([MetaAdd(:length, 0.01)], [MetaAdd(:target_length, 0.1)],
                [MetaMul(:T_K, 1.1)])
        err = try
            Fiber(mk(bad); cross_section = _FT_XS, T_ref_K = _FT_T_REF); nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("jumpto!", err.msg)
    end
    @test Fiber(mk([MetaAdd(:T_K, -40.0)]);
                cross_section = _FT_XS, T_ref_K = _FT_T_REF) isa Fiber
    @test Fiber(mk([Nickname("connector")]);
                cross_section = _FT_XS, T_ref_K = _FT_T_REF) isa Fiber
end

# -----------------------------------------------------------------------
# Material spin under thermal expansion
# -----------------------------------------------------------------------

@testset "Fiber :T_K — spin rotations per run fixed regardless of temperature" begin
    # T-PHYSICS: the number of material-spin rotations per spin run
    # is fixed regardless of temperature. The rotations are baked into the
    # material at draw time and an isotropic thermal expansion by α only
    # stretches the existing pattern over a longer length — no rotations are
    # added or removed. As a consequence the spinning period (1/τ) is
    # temperature-dependent: τ divides by α so the period scales by α.
    # This mirrors how mechanical twist conserves total turns under thermal
    # expansion (see the twist tests below).
    α = _ft_factor(40.0)
    τ = 1.5
    spec = sb -> straight!(sb; length = 2.0, meta = _ft_mcm(α))

    base = _ft_baseline(spec; spin_rate = τ)
    scal = _ft_scaled(spec; spin_rate = τ)

    # The `spin_rate` column is the *authored* (material-coordinate) rate on both
    # paths; strain rides on the per-segment material columns rather than being folded
    # into the rate. The physical rate — the one that divides by α — is
    # read through the accessor below.
    @test base.spin_rate == [τ]
    @test scal.spin_rate == [τ]

    Lb = Float64(arc_length(base))
    Ls = Float64(arc_length(scal))
    @test Ls ≈ α * Lb atol = TEST_GUARD_ROUNDING

    # The physical rate divides by α, so total turns stay fixed.
    @test spin_rate(base, 0.5 * Lb) ≈ τ rtol = TEST_GUARD_ROUNDING
    @test spin_rate(scal, 0.5 * Ls) ≈ τ / α rtol = TEST_GUARD_ROUNDING

    # Total spin rotations ∫τ ds are conserved across the thermal expansion.
    Ωb = total_spin(base; s_start = 0.0, s_end = Lb)
    Ωs = total_spin(scal; s_start = 0.0, s_end = Ls)
    @test Ωb ≈ τ * Lb atol = TEST_GUARD_ROUNDING
    @test Ωs ≈ Ωb rtol = TEST_GUARD_ROUNDING

    # The spinning period (length per rotation) is temperature-dependent.
    period_base = 2π / spin_rate(base, 0.5 * Lb)
    period_scal = 2π / spin_rate(scal, 0.5 * Ls)
    @test period_scal ≈ α * period_base rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber :T_K — sinusoidal spin rate conserves turns (reparametrized)" begin
    # T-PHYSICS: a varying rate τ(s_local) is
    # reparametrized onto the stretched local arc length, g(s) = τ(s/α)/α, so
    # ∫g over the elongated run equals ∫τ over the original — turns
    # conserved for non-constant spin too.
    α    = _ft_factor(40.0)
    rate = (offset = 1.0, amplitude = 0.5, wavenumber = 3.0, phase = 0.3)  # rad/m
    spec = sb -> straight!(sb; length = 2.0, meta = _ft_mcm(α))

    base = _ft_baseline(spec; spin_rate = rate)
    scal = _ft_scaled(spec; spin_rate = rate)

    Lb = Float64(arc_length(base))
    Ls = Float64(arc_length(scal))
    @test total_spin(base; s_start = 0.0, s_end = Lb) ≈
          total_spin(scal; s_start = 0.0, s_end = Ls) rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber :T_K — mixed strain conserves spin turns per segment" begin
    # T-PHYSICS: `spin_rate` is *material* spin — the preform is
    # rotated as the fiber is drawn, so the pattern is frozen into the glass.
    # Thermal strain stretches that glass but creates and destroys no turns, so
    # ∫τ ds is invariant over *each piece of glass*, not merely over the run.
    # The governing transformation is the 1-form rule
    #     τ_physical(s)·ds = τ_authored(m(s))·dm
    #     ⟺   τ_physical(s) = τ_authored(m(s))·m'(s)
    # so a segment of authored length L_k carries exactly τ·L_k turns whatever
    # its own strain factor α_k, and the physical rate inside it is τ/α_k.
    #
    # Heating only the first of two equal straights is the discriminating case:
    # a run-wide average factor conserves the *total* while migrating turns
    # out of the untouched cold segment into the heated one.
    α₁, α₂ = _ft_factor(20.0), 1.0          # segment 2 carries no :T_K at all
    τ      = 100.0
    L₁, L₂ = 1.0, 1.0
    spec = sb -> begin
        straight!(sb; length = L₁, meta = _ft_mcm(α₁))
        straight!(sb; length = L₂)
    end
    path = _ft_scaled(spec; spin_rate = τ)

    s₁ = α₁ * L₁                # physical arc length at the segment boundary
    s₂ = s₁ + α₂ * L₂
    @test Float64(arc_length(path)) ≈ s₂ atol = TEST_GUARD_ROUNDING

    # Turns per segment: τ·L_k, independent of α_k.
    @test total_spin(path; s_start = 0.0, s_end = s₁) ≈ τ * L₁ rtol = TEST_GUARD_ROUNDING
    @test total_spin(path; s_start = s₁,  s_end = s₂) ≈ τ * L₂ rtol = TEST_GUARD_ROUNDING
    @test total_spin(path; s_start = 0.0, s_end = s₂) ≈
          τ * (L₁ + L₂) rtol = TEST_GUARD_ROUNDING

    # Physical rate inside each segment is τ/α_k — the cold segment is untouched
    # glass, so its rate is exactly the authored one.
    @test spin_rate(path, 0.5 * s₁)           ≈ τ / α₁ rtol = TEST_GUARD_ROUNDING
    @test spin_rate(path, s₁ + 0.5 * α₂ * L₂) ≈ τ / α₂ rtol = TEST_GUARD_ROUNDING

    # Spin *phase* is right pointwise, not just at the run exit: phase sets
    # the birefringence axis angle at every interior point. Midway through the
    # heated segment the accumulated phase is half its turns, τ·L₁/2.
    @test spin_phase(path, 0.5 * s₁) ≈ τ * L₁ / 2 rtol = TEST_GUARD_ROUNDING

    # Midway through the *cold* segment: all of segment 1's turns plus half of
    # segment 2's, τ·(L₁ + L₂/2). This is the sharper probe — it sits in glass the
    # strain never touched, yet downstream of glass it did, so a run-wide
    # average is wrong on both counts at once: turns migrated out of this segment,
    # and its material entry is displaced.
    @test spin_phase(path, s₁ + 0.5 * α₂ * L₂) ≈
          τ * (L₁ + L₂ / 2) rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber :T_K — an interior jumpto! carries only its own strain" begin
    # T-PHYSICS: an interior connector is glass like any other
    # segment, so it contributes its own factor to the material map and nothing
    # more. With no :T_K of its own its factor is 1, and — critically — its
    # presence must not change how many turns the *strained* segment beside it
    # carries. Each segment still contributes τ·L_k authored turns.
    α  = _ft_factor(40.0)
    τ  = 20.0
    L₁ = 0.5
    sb = PathBuilder()
    spin!(sb; rate = τ)
    straight!(sb; length = L₁, meta = _ft_mcm(α))
    # Absolute target of the former relative jump (Δ = (0.1, 0.0, 0.3), strained entry).
    jumpto!(sb; point = (0.1, 0.0, 0.825), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.1)
    straight!(sb; length = 0.4)
    path = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF).path

    # The heated straight is first, so its physical span is [0, α·L₁] whatever
    # the connector downstream resolves to.
    @test total_spin(path; s_start = 0.0, s_end = α * L₁) ≈
          τ * L₁ rtol = TEST_GUARD_ROUNDING
    @test spin_rate(path, 0.5 * α * L₁) ≈ τ / α rtol = TEST_GUARD_ROUNDING

    # The unstrained tail — connector included — is authored glass, so its turns
    # are τ times its own physical length.
    Ltot = Float64(arc_length(path))
    @test total_spin(path; s_start = α * L₁, s_end = Ltot) ≈
          τ * (Ltot - α * L₁) rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber — no :T_K/:tension leaves material spin exactly as authored" begin
    # T-GUARDRAIL: with nothing strained the material map is the identity, so every
    # spin query must agree with the pure-geometry build bit for bit — per-segment
    # spin conservation must not perturb unstrained paths.
    τ    = 7.5
    spec = sb -> begin
        straight!(sb; length = 0.6)
        bend!(sb; radius = 0.1, angle = π / 3)
    end
    base = _ft_baseline(spec; spin_rate = τ)
    scal = _ft_scaled(spec;   spin_rate = τ)

    L = Float64(arc_length(base))
    @test Float64(arc_length(scal)) == L
    for s in range(0.0, L; length = 9)
        @test spin_rate(scal, s)  == spin_rate(base, s)
        @test spin_phase(scal, s) == spin_phase(base, s)
    end
    @test total_spin(scal; s_start = 0.0, s_end = L) ==
          total_spin(base; s_start = 0.0, s_end = L)
end

@testset "Fiber :T_K — one spin run over two strains divides by each segment's own" begin
    # T-PHYSICS: spin rotations are frozen into the glass at draw time. One run
    # carries the *authored* pattern (rate τ at reference temperature) over two
    # segments; each segment's own thermal strain α_i then stretches its own glass, so
    # the physical rate inside segment i is τ/α_i and each contributes its authored
    # turns:
    #     Ω_total = τ·L₁ + τ·L₂     independent of α₁ and α₂.
    # Distinct α₁ ≠ α₂ are essential: with equal strains, carrying the first segment's
    # already-divided physical rate into the second is numerically indistinguishable.
    α₁, α₂ = _ft_factor(40.0), _ft_factor(-40.0)
    τ  = 1.5
    L₁, L₂ = 0.8, 0.6
    sb = PathBuilder()
    spin!(sb; rate = τ)
    straight!(sb; length = L₁, meta = _ft_mcm(α₁))
    straight!(sb; length = L₂, meta = _ft_mcm(α₂))
    path = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF).path

    # Physical rate inside each segment divides by that segment's own strain.
    @test spin_rate(path, 0.5 * α₁ * L₁) ≈ τ / α₁ rtol = TEST_GUARD_ROUNDING
    @test spin_rate(path, α₁ * L₁ + 0.5 * α₂ * L₂) ≈ τ / α₂ rtol = TEST_GUARD_ROUNDING

    # Authored turns are conserved segment by segment: Ω_total = τ·(L₁ + L₂).
    Ltot = Float64(arc_length(path))
    @test Ltot ≈ α₁ * L₁ + α₂ * L₂ atol = TEST_GUARD_ROUNDING
    @test total_spin(path; s_start = 0.0, s_end = Ltot) ≈
          τ * (L₁ + L₂) rtol = TEST_GUARD_ROUNDING
end

# One spin run over four straights, each strained or not. Segment k has authored
# length `Ls[k]` and strain `αs[k]` (1.0 = no meta).
function _ft_four_mixed(τ, Ls, αs)
    sb = PathBuilder(); spin!(sb; rate = τ)
    for k in eachindex(Ls)
        αs[k] == 1.0 ? straight!(sb; length = Ls[k]) :
                       straight!(sb; length = Ls[k], meta = _ft_mcm(αs[k]))
    end
    return Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF).path
end

@testset "Fiber :T_K — mixed strain over four segments conserves turns per segment" begin
    # T-PHYSICS: the 1-form rule τ_physical(s)·ds = τ_authored(m(s))·dm
    # holds segment by segment along a whole spin run. Segment k carries τ·L_k turns
    # at physical rate τ/α_k, and the spin phase entering segment k is the sum of the
    # upstream *authored* turns, τ·Σ_{j<k} L_j — the material length, not the physical
    # Σ α_j·L_j. Every point below sits downstream of glass the strain touched, so a
    # run-wide average, or a material coordinate carried in physical length, is wrong
    # at each one. Distinct strains, including a cooled segment, keep the factors from
    # coinciding. rtol 1e-12 is a reproducibility pin on closed-form sums.
    τ  = 30.0
    Ls = (0.7, 0.5, 0.4, 0.6)
    αs = (_ft_factor(30.0), 1.0, 1.0, _ft_factor(-30.0))
    path = _ft_four_mixed(τ, Ls, αs)

    # Physical segment boundaries.
    sb = cumsum([0.0; collect(αs .* Ls)])
    @test Float64(arc_length(path)) ≈ sb[end] atol = TEST_GUARD_ROUNDING

    for k in 1:4
        s_mid = sb[k] + 0.5 * αs[k] * Ls[k]
        @test spin_rate(path, s_mid) ≈ τ / αs[k] rtol = TEST_GUARD_ROUNDING
        # All upstream authored turns plus half of this segment's.
        @test spin_phase(path, s_mid) ≈
              τ * (sum(Ls[1:k-1]; init = 0.0) + Ls[k] / 2) rtol = TEST_GUARD_ROUNDING
        @test total_spin(path; s_start = sb[k], s_end = sb[k+1]) ≈
              τ * Ls[k] rtol = TEST_GUARD_ROUNDING
    end
end

# -----------------------------------------------------------------------
# Mechanical twist under thermal expansion (inverse-length scaling)
# -----------------------------------------------------------------------

@testset "Fiber :T_K — divides twist rate by α; conserves total turns" begin
    # T-PHYSICS: mechanical twist τ_m is an inverse-length rate (rad/m). Thermal
    # expansion scales arc length by α, so the *rate* divides by α and the total
    # accumulated twist Φ = ∫τ_m ds is conserved (the frozen-in turns just stretch
    # over a longer length — no turns are added). Contrast material spinning above,
    # whose rate is preserved and whose total therefore scales with length.
    α   = _ft_factor(40.0)
    τm0 = 3.0
    spec = sb -> straight!(sb; length = 2.0, twist = τm0, meta = _ft_mcm(α))

    base = _ft_baseline(spec)
    scal = _ft_scaled(spec)

    Lb = Float64(arc_length(base))
    Ls = Float64(arc_length(scal))
    @test Ls ≈ α * Lb atol = TEST_GUARD_ROUNDING

    # Rate divides by α.
    @test twist_rate(base, 0.5 * Lb) ≈ τm0
    @test twist_rate(scal, 0.5 * Ls) ≈ τm0 / α rtol = TEST_GUARD_ROUNDING

    # Total twist Φ = ∫τ_m ds is conserved across the expansion.
    Φb = twist_phase(base, Lb)
    Φs = twist_phase(scal, Ls)
    @test Φb ≈ τm0 * Lb atol = TEST_GUARD_ROUNDING
    @test Φs ≈ Φb rtol = TEST_GUARD_ROUNDING
end

@testset "Fiber — non-thermal fiber leaves twist rate untouched" begin
    # T-GUARDRAIL: with no :T_K/:tension meta the scaling factor is never applied,
    # so the twist rate is bit-for-bit the authored value.
    τm0 = 2.5
    f = Fiber(_ft_spec(sb -> straight!(sb; length = 1.0, twist = τm0));
              cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    L = Float64(arc_length(f.path))
    @test twist_rate(f.path, 0.5 * L) == τm0
    @test twist_phase(f.path, L) ≈ τm0 * L
end

@testset "Fiber :T_K — twist rate divides per scalar realization of Particles ΔT" begin
    # Each scalar realization of a Particles-valued ΔT divides the twist rate by
    # its own factor α = 1 + α_lin·ΔT (turns conserved per realization); the
    # ensemble is resolved through scalarize, never inside geometry.
    τm0 = 4.0
    ΔT_vals = [-8.0, 0.0, 8.0]
    model = FiberModel(
        _ft_spec(sb -> straight!(sb; length = 1.0, twist = τm0,
                                    meta = [MetaAdd(:T_K, Particles(ΔT_vals))]));
        cross_section = _FT_XS, T_ref_K = _FT_T_REF)
    for (i, ΔT) in enumerate(ΔT_vals)
        f = Fiber(scalarize(model, i))
        α = 1 + _FT_ALPHA * ΔT
        L = arc_length(f.path)
        @test twist_rate(f.path, 0.5 * L) ≈ τm0 / α rtol = TEST_GUARD_ROUNDING
        @test twist_phase(f.path, L) ≈
              τm0 * 1.0 rtol = TEST_GUARD_ROUNDING   # turns conserved
    end
end

@testset "Fiber :T_K on a straight lead-out — elongates, twist turns conserved" begin
    # T-PHYSICS: a straight lead-out is free-ended glass. Thermal strain α on it
    # elongates it to α·extra (nothing constrains its endpoint), and its
    # frozen-in mechanical twist stretches with the glass: the rate divides by α and
    # the total lead-out twist is the authored turns,
    #     Φ_lead-out = (τm/α)·(α·extra) = τm·extra.
    α     = _ft_factor(30.0)
    extra = 0.4
    τm    = 3.0
    L_int = 0.5
    sb = PathBuilder()
    straight!(sb; length = L_int)
    straight!(sb; length = extra, twist = τm, meta = _ft_mcm(α))
    path = Fiber(sb; cross_section = _FT_XS, T_ref_K = _FT_T_REF).path

    # The lead-out's glass elongates by α; the interior (no meta) is untouched.
    @test arc_length(path.seg[end].segment) ≈ α * extra rtol = TEST_GUARD_ROUNDING
    L = Float64(arc_length(path))
    @test L ≈ L_int + α * extra atol = TEST_GUARD_ROUNDING

    # Rate divides by α inside the lead-out; authored turns conserved.
    @test twist_rate(path, L_int + 0.5 * α * extra) ≈ τm / α rtol = TEST_GUARD_ROUNDING
    @test twist_phase(path, L) ≈ τm * extra rtol = TEST_GUARD_ROUNDING
end

@testset "sinusoidal spin across differently strained segments (T-PHYSICS)" begin
    # rate(m) = o + A·sin(k·m + φ) has accumulated phase
    # o·m + (A/k)·(cos φ − cos(k·m + φ)) in material coordinates. The two segment
    # temperatures are 270 K and 290 K.
    o, A, k, φ = 2.0, 1.5, 4.0, 0.3
    T_ref = 250.0
    α = cte(_FT_XS.cladding_material, T_ref)
    factors = (1 + α * 20.0, 1 + α * 40.0)
    lengths = (0.4, 0.6)
    pb = PathBuilder()
    spin!(pb; rate = (offset = o, amplitude = A, wavenumber = k, phase = φ))
    straight!(pb; length = lengths[1], meta = [MetaAdd(:T_K, 20.0)])
    straight!(pb; length = lengths[2], meta = [MetaAdd(:T_K, 40.0)])
    path = Fiber(pb; cross_section = _FT_XS, T_ref_K = T_ref).path
    for fraction in (0.0, 0.5, 1.0)
        material_s = lengths[1] + fraction * lengths[2]
        physical_s = factors[1] * lengths[1] + fraction * factors[2] * lengths[2]
        @test spin_phase(path, physical_s) ≈
              o * material_s + A / k * (cos(φ) - cos(k * material_s + φ)) atol =
              TEST_GUARD_ROUNDING
    end
end

@testset "a multiplicative :T_K or :tension errors on every segment (T-GUARDRAIL)" begin
    # T-GUARDRAIL: the excursion ΔT and the tension F combine as 0·Π(mul) + Σ(add), so a
    # `MetaMul` of either key can never change them. `Fiber` rejects it on the segment
    # that carries it, alone or beside a `MetaAdd` of the same key, whatever its value:
    # a unit factor is rejected too. Catches a factor that is dropped while the fiber
    # builds at the additive value alone, or at no strain.
    authors = (
        (pb, meta) -> straight!(pb; length = 0.3, meta),
        (pb, meta) -> bend!(pb; radius = 0.2, angle = 0.6, meta),
        (pb, meta) -> helix!(pb; radius = 0.05, pitch = 0.02, turns = 1.5, meta),
        (pb, meta) -> catenary!(pb; a = 0.1, length = 0.2, meta),
    )
    for author in authors, symbol in (:T_K, :tension), factor in (1.1, 1.0),
        beside in (AbstractMeta[], AbstractMeta[MetaAdd(symbol, 2.0)])
        pb = PathBuilder()
        straight!(pb; length = 0.4)
        author(pb, vcat(beside, [MetaMul(symbol, factor)]))
        err = try
            Fiber(pb; cross_section = _FT_XS, T_ref_K = _FT_T_REF)
            nothing
        catch e
            e
        end
        @test err isa BuildSiteError
        @test err.index == 2
        @test err.stage === :strain
        @test err.cause isa ArgumentError
        @test occursin("MetaMul(:$symbol", err.cause.msg)
    end
end
