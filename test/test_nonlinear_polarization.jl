"""
test_nonlinear_polarization.jl — polarization-resolved Raman and backward Brillouin
scattering (src/nonlinear/polarized-scattering.jl): the local gain operators
(`nl_gain_matrix`), the receiver coherency of spontaneous scattering (`nl_coherency`), and
analyzer projections (`analyzer_power`).
"""

using Test
using Bifrost
using Bifrost.PathIntegral: SolverParams
using Bifrost: TEST_ARB_1em6, TEST_ARB_1em8, TEST_ARB_1em10, TEST_GUARD_ROUNDING
using Bifrost.PolarizationMath.Canonical: H, V, D, A, R, L
using LinearAlgebra
using QuadGK

const _POL_λ = 1550e-9
const _POL_F = u.c / _POL_λ
const _POL_T = 297.15
# An elliptical state, deliberately neither linear nor circular.
const _POL_E = JonesVector([0.8, 0.36 + 0.48im])
const _POL_STATES = (H = H(), V = V(), D = D(), A = A(), R = R(), L = L(), E = _POL_E)
const _POL_ROTATOR = Bifrost.PolarizationMath.Canonical.rotator((0.3, 0.1, -0.2, 0.5))

# A straight fiber along +x; an axis ratio above 1 makes its core birefringent.
function _pol_straight(length_m; ratio = 1.0)
    path = PathModel()
    straight!(path; length = length_m)
    return solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = ratio),
                            T_ref_K = _POL_T))
end

_pol_P0(cs) = 1e-3                                          # launched pump power, W
_pol_I(cs) = _pol_P0(cs) / mode_area_eff(cs, _POL_λ, _POL_T)
_pol_jones(e) = normalize(Vector(e))
# The normalized Stokes vector (S1, S2, S3) of a pure state.
_pol_s(e) = (s = stokes(e); [s[2], s[3], s[4]] ./ s[1])

# The Lin-Agrawal kernels exactly as bibkey:lin2006a prints them (Eqs. 2-3) and their
# parameters, transformed here by quadrature, independently of the closed forms in
# src/nonlinear/raman.jl.
const _LA = (τ1 = 12.2e-15, τ2 = 32.0e-15, τb = 96.0e-15, fa = 0.75, fb = 0.21,
             fc = 0.04, fR = 0.245)
_la_ha(t) = _LA.τ1 * (_LA.τ1^-2 + _LA.τ2^-2) * exp(-t / _LA.τ2) * sin(t / _LA.τ1)
_la_hb(t) = (2_LA.τb - t) / _LA.τb^2 * exp(-t / _LA.τb)
# Im ∫ h(t) e^{+iΩt} dt; both kernels are below 1e-13 of their size beyond 5 ps.
_la_im(h, Ω) = quadgk(t -> h(t) * sin(Ω * t), 0, 5e-12; rtol = 1e-12)[1]
_la_gamma(cs) = 2π / _POL_λ * core_kerr_coefficient(cs, _POL_λ, _POL_T) /
                mode_area_eff(cs, _POL_λ, _POL_T)
# g∥ = g_a + g_b and g⊥ = g_b/2 with g_{a,b} = 2γ f_R Im R̃_{a,b}, R_a = f_a h_a and
# R_b = f_b h_b + f_c h_a (bibkey:lin2006a, Eq. 1).
function _la_gains(cs, Δf)
    Ω = 2π * Δf
    a, b = _la_im(_la_ha, Ω), _la_im(_la_hb, Ω)
    g_a = 2_la_gamma(cs) * _LA.fR * _LA.fa * a
    g_b = 2_la_gamma(cs) * _LA.fR * (_LA.fb * b + _LA.fc * a)
    return (par = g_a + g_b, perp = g_b / 2)
end

# The gain of a signal with normalized Stokes vector s for a pump p, from the parallel and
# perpendicular gains of an isotropic medium (bibkey:mandelbaum2006a, Eq. 9).
_mandelbaum(g, s, p) = (g.par + g.perp) / 2 + (g.par - g.perp) / 2 * (s[1]p[1] + s[2]p[2]) +
                       (g.par - 3g.perp) / 2 * s[3]p[3]

# The collection lengths ∫ e^{−α_p z}·e^{−α_s ℓ(z)} dz, written out: light scattered at z
# loses at α_s over the rest of the fiber going forward, and over the way back going back.
_pol_L_forward(L, αp, αs) = αp == αs ? L * exp(-αp * L) :
                            (exp(-αs * L) - exp(-αp * L)) / (αp - αs)
_pol_L_back(L, αp, αs) = (1 - exp(-(αp + αs) * L)) / (αp + αs)

@testset "Lin-Agrawal response (T-PHYSICS)" begin
    cs = SMF28()
    # The transcribed kernels have unit time integral, the normalization that makes
    # f_R the Raman share of the zero-frequency response (bibkey:lin2006a, Eq. 4).
    @test quadgk(_la_ha, 0, 5e-12; rtol = 1e-12)[1] ≈ 1 rtol = TEST_ARB_1em10
    @test quadgk(_la_hb, 0, 5e-12; rtol = 1e-12)[1] ≈ 1 rtol = TEST_ARB_1em10
    # Copolarized and cross-polarized gain against the independent transform; the
    # tolerance is dominated by the quadrature. Offsets span the anisotropic Boson peak
    # near 3 THz, the 13.2 THz peak, and the 15 THz edge of the fit.
    for Δf in (0.3e12, 1e12, 3e12, 13.2e12, 15e12)
        g = _la_gains(cs, Δf)
        K = nl_gain_matrix(:raman, cs, _POL_F, Δf, :forward, H())
        @test real(K[1, 1]) ≈ g.par rtol = TEST_ARB_1em8
        @test real(K[2, 2]) ≈ g.perp rtol = TEST_ARB_1em8
        @test nl_gain(:raman, cs, _POL_F, Δf, :forward; model = :la) ≈ g.par rtol =
            TEST_ARB_1em8
        # The response is odd: anti-Stokes light is attenuated at the same rate.
        @test nl_gain_matrix(:raman, cs, _POL_F, -Δf, :back, H()) ≈ -K rtol =
            TEST_GUARD_ROUNDING
    end
    # f_R = 0.245 with n2 = 2.6e-20 m²/W reproduces the bulk peak gain 1.2e-11 cm/W at
    # 795.5 nm that bibkey:lin2006a calibrates to. The bulk gain is 2(2π/λ)n2 f_R Im h̃_R
    # (the modal gain times A_eff). The tolerance is the rounding of the quoted value.
    peak = maximum(Δf -> im_h_R(LinAgrawal(), 2π * Δf), range(12e12, 14e12; length = 401))
    g_bulk_cm_per_W =
        2 * (2π / 795.5e-9) * 2.6e-20 * RAMAN_FRACTION_LIN_AGRAWAL * peak * 100
    @test g_bulk_cm_per_W ≈ 1.2e-11 atol = 0.05e-11
end

@testset "Lin-Agrawal model and scalar Raman defaults (T-GUARDRAIL)" begin
    cs = SMF28()
    @test RamanConfig(:la).fR == RAMAN_FRACTION_LIN_AGRAWAL
    for model in (:bw, :tabulated, :hc)
        @test RamanConfig(model).fR == RAMAN_FRACTION
        # The single-band models keep Agrawal's fraction by default.
        @test nl_gain(:raman, cs, _POL_F, 13.2e12, :forward; model) ==
              nl_gain(:raman, cs, _POL_F, 13.2e12, :forward; model, fR = RAMAN_FRACTION)
        @test_throws UnsupportedPropertyError nl_gain_matrix(:raman, cs, _POL_F, 13.2e12,
                                                             :forward, H(); model)
    end
    # The copolarized peak sits in the same window as the other models.
    @test 0.4e-3 < nl_gain(:raman, cs, _POL_F, 13.2e12, :forward; model = :la) < 0.9e-3
    # Offsets beyond the fitted 0-15 THz fail loudly, on both sides.
    for sign in (-1, 1)
        @test isfinite(nl_gain(:raman, cs, _POL_F, sign * 15e12, :forward; model = :la))
        @test_throws ArgumentError nl_gain(:raman, cs, _POL_F, sign * 15.001e12, :forward;
                                           model = :la)
        @test_throws "15 THz" nl_gain_matrix(:raman, cs, _POL_F, sign * 16e12, :forward,
                                             H())
    end
end

@testset "local gain operators (T-PHYSICS)" begin
    cs = SMF28()
    for Δf in (1e12, 13.2e12)
        K_H = nl_gain_matrix(:raman, cs, _POL_F, Δf, :forward, H())
        g = (par = real(K_H[1, 1]), perp = real(K_H[2, 2]))
        @test g.par > g.perp > 0
        for (name, pump) in pairs(_POL_STATES)
            K = nl_gain_matrix(:raman, cs, _POL_F, Δf, :forward, pump)
            @test K ≈ K' rtol = TEST_GUARD_ROUNDING
            # An isotropic medium's summed gain does not depend on the pump state.
            @test real(tr(K)) ≈ g.par + g.perp rtol = TEST_GUARD_ROUNDING
            for e in _POL_STATES
                v = _pol_jones(e)
                @test real(v' * K * v) ≈ _mandelbaum(g, _pol_s(e), _pol_s(pump)) rtol =
                    TEST_GUARD_ROUNDING
            end
        end
        # bibkey:mandelbaum2006a, Table 1. Without the transpose of ρ, same-handed
        # circular light would see g∥ and opposite-handed light 0.
        gain(pump, e) = (K = nl_gain_matrix(:raman, cs, _POL_F, Δf, :forward, pump);
                         v = _pol_jones(e); real(v' * K * v))
        @test gain(R(), R()) ≈ g.par - g.perp rtol = TEST_GUARD_ROUNDING
        @test gain(L(), L()) ≈ g.par - g.perp rtol = TEST_GUARD_ROUNDING
        @test gain(L(), R()) ≈ 2g.perp rtol = TEST_GUARD_ROUNDING
        @test gain(H(), R()) ≈ (g.par + g.perp) / 2 rtol = TEST_GUARD_ROUNDING
    end
    # Backward SBS couples a Stokes wave to the pump in proportion to their overlap,
    # (1 + s·p)/2 of the aligned gain (bibkey:zadok2008a, Eq. 10a).
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    gB = nl_gain(:brillouin, cs, _POL_F, νB, :back)
    for pump in _POL_STATES, e in _POL_STATES
        v = _pol_jones(e)
        K = nl_gain_matrix(:brillouin, cs, _POL_F, νB, :back, pump)
        @test real(v' * K * v) ≈ gB * (1 + dot(_pol_s(e), _pol_s(pump))) / 2 rtol =
            TEST_GUARD_ROUNDING atol = TEST_GUARD_ROUNDING * gB
    end
end

@testset "straight-fiber receiver ports and loss lengths (T-PHYSICS)" begin
    # Over 25 km the pump and the scattered light each lose about 5 dB, at different
    # rates, so the forward and backward collection lengths differ from each other, from
    # the fiber length, and from the pump-only length.
    L = 25e3
    fiber = _pol_straight(L)
    cs = fiber.cross_section
    P0 = _pol_P0(cs)
    αp = smf28_attenuation(_POL_λ)
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    cases = ((:raman, :forward, 3e12), (:raman, :back, 3e12), (:raman, :back, -3e12),
             (:brillouin, :back, νB))
    for (kind, dir, Δf) in cases, pump in (H(), D(), R(), _POL_E)
        r = nl_coherency(kind, fiber, _POL_F, Δf, dir, _pol_I(cs); pump,
                         analyzers = _POL_STATES, require_labframe = false, rtol = 1e-9)
        νs = _POL_F - Δf
        αs = smf28_attenuation(u.c / νs)
        L_rx = dir === :forward ? _pol_L_forward(L, αp, αs) : _pol_L_back(L, αp, αs)
        if kind === :raman
            n = thermal_phonon_number(2π * abs(Δf), _POL_T)
            N = Δf > 0 ? n + 1 : n
            g = _la_gains(cs, abs(Δf))
            port = e -> _mandelbaum(g, _pol_s(e), _pol_s(pump))
        else
            N = thermal_phonon_number(2π * νB, _POL_T) + 1
            gB = nl_gain(:brillouin, cs, _POL_F, Δf, :back)
            port = e -> gB * (1 + dot(_pol_s(e), _pol_s(pump))) / 2
        end
        scale = u.ħ * 2π * νs * N * P0 * L_rx
        @test r.port === (dir === :forward ? :end : :start)
        for name in keys(_POL_STATES)
            # Each port against the analytic receiver, an all-zero result fails here.
            @test r.analyzers[name] ≈ scale * port(_POL_STATES[name]) rtol =
                TEST_ARB_1em6 atol = TEST_GUARD_ROUNDING * r.power
        end
        @test r.power ≈ scale * (port(H()) + port(V())) rtol = TEST_ARB_1em6
        # Complementary analyzers share the received power, and none is negative.
        for (a, b) in ((:H, :V), (:D, :A), (:R, :L))
            @test r.analyzers[a] + r.analyzers[b] ≈ r.power rtol = TEST_ARB_1em10
        end
        @test minimum(eigvals(Hermitian(Matrix(r.coherency)))) >=
              -TEST_GUARD_ROUNDING * r.power
    end
    # The copolarized port of the polarization-resolved receiver is the scalar receiver of
    # nl_intensity, forward and backward, with the same default losses at each wavelength.
    for (kind, dir, Δf, kw) in ((:raman, :forward, 3e12, (; model = :la)),
                                (:raman, :back, -3e12, (; model = :la)),
                                (:brillouin, :back, νB, (;)))
        r = nl_coherency(kind, fiber, _POL_F, Δf, dir, _pol_I(cs);
                         require_labframe = false, rtol = 1e-9, kw...)
        dBc = nl_intensity(kind, fiber, _POL_F, Δf, dir, L, _pol_I(cs); kw...)
        @test r.analyzers.H / P0 ≈ 10^(dBc / 10) rtol = TEST_ARB_1em6
    end
end

@testset "fully polarized straight-fiber SBS (T-PHYSICS)" begin
    # Without birefringence the backward Stokes light keeps the pump's Jones vector in
    # the shared lab axes, so its coherency is the pump's, fully polarized. On a
    # birefringent fiber a pump along an eigenaxis does the same.
    for (fiber, pumps) in ((_pol_straight(2e3), (H(), D(), R(), _POL_E)),
                           (_pol_straight(200.0; ratio = 1.02), (H(), V())))
        cs = fiber.cross_section
        νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
        for pump in pumps
            r = nl_coherency(:brillouin, fiber, _POL_F, νB, :back, _pol_I(cs); pump,
                             require_labframe = false)
            v = _pol_jones(pump)
            @test Matrix(r.coherency) / r.power ≈ v * v' rtol = TEST_ARB_1em10
            @test dop(r.coherency) ≈ 1 rtol = TEST_ARB_1em10
        end
    end
end

# The 24 rotations of the octahedral group as SU(2) Jones matrices, up to sign: the
# products of quarter-wave turns about S1 and S2. Its action on the Poincaré sphere is
# irreducible, so averaging RᵀAR over it gives tr(A)/3 times the identity exactly.
function _pol_octahedral()
    q1 = ComplexF64[cis(-π / 4) 0; 0 cis(π / 4)]
    q2 = ComplexF64[cos(π / 4) -im*sin(π / 4); -im*sin(π / 4) cos(π / 4)]
    group = [Matrix{ComplexF64}(I, 2, 2)]
    known(m) = any(g -> norm(g - m) < 1e-12 || norm(g + m) < 1e-12, group)
    frontier = copy(group)
    while !isempty(frontier)
        found = Matrix{ComplexF64}[]
        for g in frontier, q in (q1, q2)
            m = q * g
            known(m) || any(x -> norm(x - m) < 1e-12 || norm(x + m) < 1e-12, found) ||
                push!(found, m)
        end
        append!(group, found)
        frontier = found
    end
    return group
end

# A fiber whose transfer visits the octahedral group: a rotator, then a 3 m circular-core
# straight, for each group element in turn, so the transfer to segment k is group[k].
function _pol_octahedral_fiber()
    group = _pol_octahedral()
    path = PathModel()
    previous = Matrix{ComplexF64}(I, 2, 2)
    for C in group
        r = C * previous'
        rotator!(path, JonesMatrix(r))
        straight!(path; length = 3.0)
        previous = C
    end
    return group, solve(FiberModel(path; cross_section = SMF28(), T_ref_K = _POL_T))
end

@testset "isotropically scrambled weak-SBS limit (T-PHYSICS)" begin
    # A fiber whose round trip visits every octahedral rotation for an equal length: a
    # rotator, then a straight, 24 times. Its transported states sample the sphere as a
    # long randomly birefringent fiber does on average. The weak-SBS receiver then has
    # principal fractions 2/3 and 1/3 (bibkey:vandeventer1994a; bibkey:zadok2008a,
    # Eq. 15), a degree of polarization of 1/3, and its strongest state is the pump's
    # Stokes vector with S3 reversed in the shared axes.
    group, fiber = _pol_octahedral_fiber()
    @test length(group) == 24
    cs = fiber.cross_section
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    for pump in (H(), D(), R(), _POL_E)
        r = nl_coherency(:brillouin, fiber, _POL_F, νB, :back, _pol_I(cs); pump,
                         α_pump = 0, α_signal = 0, require_labframe = false)
        λs, vs = eigen(Hermitian(Matrix(r.coherency)))
        @test λs ./ r.power ≈ [1 / 3, 2 / 3] rtol = TEST_ARB_1em10
        @test dop(r.coherency) ≈ 1 / 3 rtol = TEST_ARB_1em10
        strongest = _pol_s(JonesVector(vs[:, 2]))
        p = _pol_s(pump)
        @test strongest ≈ [p[1], p[2], -p[3]] atol = TEST_ARB_1em10
    end
end

# A twisted, bent and spun fiber with a rotator and a lab-frame connector.
function _pol_spun_fiber()
    path = PathModel()
    straight!(path; length = 3.0, twist = 0.3)
    bend!(path; radius = 0.08, angle = π / 3)
    rotator!(path, _POL_ROTATOR)
    straight!(path; length = 2.0)
    labframe!(path)
    return solve(FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.02),
                            T_ref_K = _POL_T, spin = 4.0))
end

@testset "transport agrees with the endpoint solve (T-PHYSICS)" begin
    # Forward light at the pump's own frequency travels with the pump. Its ρ term sees
    # J(end)·J(z)†·J(z) = J(end) at every z, the output pump state; its ρᵀ term sees
    # J(end)·J(z)†·conj(J(z)), which a complex J(z) turns along the fiber. On the
    # octahedral fiber J(z) is group[k] on segment k, so both are sums over the group,
    # here written from the group itself, with the end-to-end matrix from the endpoint
    # solve, which also fixes the lab axes of both ports.
    group, fiber = _pol_octahedral_fiber()
    cs = fiber.cross_section
    J = solve(PropagationProblem(fiber, _POL_λ; quantities = (:J,));
              require_labframe = false).J
    @test J ≈ group[end] rtol = TEST_ARB_1em10
    # At zero offset Im h̃(Ω)/Ω → ∫ t h(t) dt, which vanishes for h_b, and |Ω|·n_th tends
    # to k_BT/ħ.
    slope = quadgk(t -> t * _la_ha(t), 0, 5e-12; rtol = 1e-12)[1]
    scale = u.ħ * _POL_F * 2π * _pol_P0(cs) * 2_la_gamma(cs) * _LA.fR * slope *
            u.kB * _POL_T / u.ħ
    for pump in (H(), R(), _POL_E)
        v = _pol_jones(pump)
        ρ_in = v * v'
        Π_ρ = 72.0 * J * ρ_in * J'
        Π_T = sum(3.0 * J * C' * conj(C) * transpose(ρ_in) * transpose(C) * C * J'
                  for C in group)
        expected = scale * ((_LA.fc / 2) * (72.0 * I + Π_T) + _LA.fa * Π_ρ)
        r = nl_coherency(:raman, fiber, _POL_F, 0.0, :forward, _pol_I(cs); pump,
                         α_pump = 0, α_signal = 0, require_labframe = false)
        @test Matrix(r.coherency) ≈ expected rtol = TEST_ARB_1em10
    end
    # A bent, twisted and spun fiber with a rotator and a lab-frame connector exercises
    # every frame change the position-resolved Jones matrices pass through: at the end of
    # the fiber they are the endpoint solve's, within its budget.
    spun = _pol_spun_fiber()
    J_spun = solve(PropagationProblem(spun, _POL_λ; quantities = (:J,));
                   budgets = OutputBudgets(J = 1e-8)).J
    PI = Bifrost.PathIntegral
    params = SolverParams(rtol = 1e-10, atol = 1e-13)
    positions = collect(range(spun.s_start, spun.s_end; length = 41))
    J_positions = PI._fiber_jones_positions(spun, _POL_λ, positions; params)
    start, finish = PI._validated_endpoints(spun)
    @test PI._endpoint_lab_basis(finish) * J_positions.leaving[end] *
          transpose(PI._endpoint_lab_basis(start)) ≈ J_spun rtol = TEST_ARB_1em6
    @test all(M -> M' * M ≈ I, J_positions.leaving)
    # The rotator turns the state where it sits, and nowhere else.
    site = fiber_breakpoints(spun)[3]    # the end of the bend, where the rotator sits
    J_site = PI._fiber_jones_positions(spun, _POL_λ, [site]; params)
    @test J_site.leaving[1] ≈ Matrix(_POL_ROTATOR) * J_site.arriving[1] rtol =
        TEST_GUARD_ROUNDING
    @test J_positions.arriving == J_positions.leaving
    # Light scattered on that fiber reaches the receiver with the trace the collection
    # length sets, whatever its polarization.
    α = smf28_attenuation(_POL_λ)
    L = spun.s_end - spun.s_start
    for (kind, dir, Δf) in ((:raman, :forward, 3e12), (:raman, :back, 3e12),
                            (:brillouin, :back, brillouin_freq_shift(cs, _POL_λ, _POL_T)))
        r = nl_coherency(kind, spun, _POL_F, Δf, dir, _pol_I(cs); pump = _POL_E,
                         α_pump = α, α_signal = α)
        K = nl_gain_matrix(kind, cs, _POL_F, Δf, dir, _POL_E)
        n = thermal_phonon_number(2π * (kind === :raman ? Δf : brillouin_freq_shift(cs,
                                                                   _POL_λ, _POL_T)), _POL_T)
        L_rx = dir === :forward ? _pol_L_forward(L, α, α) : _pol_L_back(L, α, α)
        @test r.power ≈ u.ħ * 2π * (_POL_F - Δf) * (n + 1) * _pol_P0(cs) * L_rx *
                        real(tr(K)) rtol = TEST_ARB_1em6
    end
end

@testset "zero offset, short fibers and channels across the pump (T-PHYSICS)" begin
    fiber = _pol_straight(1e3)
    cs = fiber.cross_section
    α = smf28_attenuation(_POL_λ)
    Iin = _pol_I(cs)
    # The Raman source is continuous through zero offset: 1 GHz away the Stokes and
    # anti-Stokes sources differ from the limit by about 1/n_th ≈ 1.6e-4.
    r0 = nl_coherency(:raman, fiber, _POL_F, 0.0, :back, Iin; require_labframe = false)
    @test isfinite(r0.power) && r0.power > 0
    for Δf in (-1e9, 1e9)
        r = nl_coherency(:raman, fiber, _POL_F, Δf, :back, Iin; require_labframe = false)
        @test r.power ≈ r0.power rtol = 1e-3
    end
    # A Brillouin channel 50 GHz wide holds a 25 MHz line: against the Lorentzian's
    # integral, with hν_s falling linearly across the channel.
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    h = brillouin_linewidth(cs.core_material, _POL_T) / 2
    gpk = nl_gain(:brillouin, cs, _POL_F, νB, :back)
    N = thermal_phonon_number(2π * νB, _POL_T) + 1
    Lb = _pol_L_back(1e3, α, α)
    lorentz(x) = (_POL_F - νB) * h * atan((x - νB) / h) - h^2 / 2 * log((x - νB)^2 + h^2)
    for (lo, hi) in ((νB - 25e9, νB + 25e9), (-25e9, 25e9))
        r = nl_coherency(:brillouin, fiber, _POL_F, 0.0, :back, Iin; channel = (lo, hi),
                         α_pump = α, α_signal = α, require_labframe = false, rtol = 1e-8)
        expected = u.ħ * 2π * _pol_P0(cs) * N * gpk * Lb * (lorentz(hi) - lorentz(lo))
        @test r.channel_Hz == (lo, hi)
        @test r.analyzers.H ≈ expected rtol = TEST_ARB_1em6
        @test r.analyzers.V <= TEST_GUARD_ROUNDING * r.power
    end
    # A Raman channel across the pump: the channel integrator against Simpson's rule on
    # the spectral density, over a smooth source.
    lo, hi = -0.2e12, 0.2e12
    r = nl_coherency(:raman, fiber, _POL_F, 0.0, :forward, Iin; channel = (lo, hi),
                     require_labframe = false, rtol = 1e-8)
    xs = range(lo, hi; length = 201)
    density = [nl_coherency(:raman, fiber, _POL_F, x, :forward, Iin;
                            require_labframe = false).power for x in xs]
    simpson = step(xs) / 3 * sum(density .* [i == 1 || i == 201 ? 1 : (iseven(i) ? 4 : 2)
                                            for i in 1:201])
    @test r.power ≈ simpson rtol = TEST_ARB_1em6
    # Fibers cannot be built with zero length; as the length vanishes, the received
    # coherency per meter tends to the local source at the launch.
    path = PathModel()
    rotator!(path, _POL_ROTATOR)
    @test_throws AssertionError solve(FiberModel(path; cross_section = SMF28(),
                                                 T_ref_K = _POL_T))
    short = _pol_straight(1e-7; ratio = 1.02)
    for (kind, Δf) in ((:raman, 3e12), (:brillouin, νB))
        r = nl_coherency(kind, short, _POL_F, Δf, :back, Iin; pump = _POL_E,
                         require_labframe = false)
        K = nl_gain_matrix(kind, cs, _POL_F, Δf, :back, _POL_E)
        n = thermal_phonon_number(2π * (kind === :raman ? Δf : νB), _POL_T)
        # The tolerance is dominated by the birefringent turn over 0.1 µm, 2.4e-7 rad.
        @test Matrix(r.coherency) / 1e-7 ≈
              u.ħ * 2π * (_POL_F - Δf) * (n + 1) * _pol_P0(cs) * K rtol = TEST_ARB_1em6
    end
end

@testset "analyzer_power (T-PHYSICS)" begin
    C = coherency(StokesVector([2.0, 0.6, -0.8, 0.9]))
    for e in _POL_STATES
        v = _pol_jones(e)
        ideal = real(v' * Matrix(C) * v)
        orthogonal = 2.0 - ideal
        @test analyzer_power(C, e) ≈ ideal rtol = TEST_GUARD_ROUNDING
        @test analyzer_power(C, e; extinction_ratio = 0.01, efficiency = 0.6) ≈
              0.6 * (ideal + 0.01 * orthogonal) rtol = TEST_GUARD_ROUNDING
    end
    @test_throws ArgumentError analyzer_power(C, H(); extinction_ratio = 1.5)
    @test_throws ArgumentError analyzer_power(C, H(); efficiency = -0.1)
    @test_throws ArgumentError analyzer_power(C, JonesVector([0.0, 0.0]))
end

@testset "polarization-resolved scattering guardrails (T-GUARDRAIL)" begin
    fiber = _pol_straight(10.0)
    cs = fiber.cross_section
    Iin = _pol_I(cs)
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    @test_throws ArgumentError nl_coherency(:kerr, fiber, _POL_F, 1e12, :forward, Iin;
                                            require_labframe = false)
    @test_throws ArgumentError nl_gain_matrix(:kerr, cs, _POL_F, 1e12, :forward, H())
    @test_throws ArgumentError nl_coherency(:raman, fiber, _POL_F, 1e12, :sideways, Iin;
                                            require_labframe = false)
    # Only backward SBS is modeled.
    @test_throws UnsupportedPropertyError nl_coherency(:brillouin, fiber, _POL_F, νB,
                                                       :forward, Iin;
                                                       require_labframe = false)
    @test_throws UnsupportedPropertyError nl_coherency(:raman, fiber, _POL_F, 1e12, :back,
                                                       Iin; model = :bw,
                                                       require_labframe = false)
    # A receiver port is a lab port: without labframe! the default refuses the fiber.
    @test_throws LabPortError nl_coherency(:raman, fiber, _POL_F, 1e12, :back, Iin)
    for bad in (0.0, -1.0, Inf)
        @test_throws ArgumentError nl_coherency(:raman, fiber, _POL_F, 1e12, :back, bad;
                                                require_labframe = false)
    end
    @test_throws ArgumentError nl_coherency(:raman, fiber, _POL_F, 0.0, :back, Iin;
                                            channel = (1e12, 1e12),
                                            require_labframe = false)
    # A channel edge beyond the fitted range fails, though its centre is supported.
    @test_throws ArgumentError nl_coherency(:raman, fiber, _POL_F, 0.0, :back, Iin;
                                            channel = (14e12, 16e12),
                                            require_labframe = false)
    @test_throws ArgumentError nl_coherency(:raman, fiber, _POL_F, 1e12, :back, Iin;
                                            α_pump = -1e-5, require_labframe = false)
    @test_throws ArgumentError nl_gain_matrix(:raman, cs, _POL_F, 1e12, :back,
                                              JonesVector([0.0, 0.0]))
    # A quadrature that would need more nodes than allowed reports the shortfall.
    bent = _pol_straight(500.0; ratio = 1.02)
    @test_throws BudgetNotMetError nl_coherency(:brillouin, bent, _POL_F, νB, :back, Iin;
                                                pump = D(), require_labframe = false,
                                                max_nodes = 50)
    # A fiber that retains samples must be reduced to one realization.
    group = ParticleGroup()
    newparticle!(group, "length_m", Bifrost.Utils.Uniform(9.0, 11.0))
    draw, length_m = solve(group; nsamples = 2)
    path = PathModel()
    straight!(path; length = length_m)
    sampled = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = _POL_T);
                    uncertainty = draw)
    @test_throws "scalarize" nl_coherency(:raman, sampled, _POL_F, 1e12, :back, Iin;
                                          require_labframe = false)
    r = nl_coherency(:raman, scalarize(sampled, 1), _POL_F, 1e12, :back, Iin;
                     require_labframe = false)
    @test r.fiber.path === nothing
    @test r.fiber.sample_index == 1
end

@testset "Raman depolarization at the peak (T-VALIDATION)" begin
    # bibkey:mandelbaum2006a measured a depolarization ratio g⊥/g∥ "of less than 0.05
    # near the 13 THz peak" (Sec. 4, Fig. 4).
    cs = SMF28()
    for Δf in (12.8e12, 13.2e12, 13.6e12)
        K = nl_gain_matrix(:raman, cs, _POL_F, Δf, :forward, H())
        @test real(K[2, 2]) / real(K[1, 1]) < 0.05
    end
end

@testset "seeded gain on a straight fiber (T-PHYSICS)" begin
    # Without birefringence a pump-aligned wave grows as exp(g·P0·L_p), with
    # L_p = (1 − e^{−α_p L})/α_p the pump-only length, and the orthogonal wave as
    # exp(g⊥·P0·L_p). A seed at 45° to a horizontal pump is pulled toward the pump:
    # its output S1/S0 is tanh(g·P0·L_p/2) for backward SBS, which has no g⊥.
    L = 10e3
    fiber = _pol_straight(L)
    cs = fiber.cross_section
    αp = smf28_attenuation(_POL_λ)
    Lp = (1 - exp(-αp * L)) / αp
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    gB = nl_gain(:brillouin, cs, _POL_F, νB, :back)
    r = nl_gain_transfer(:brillouin, fiber, _POL_F, νB, :back, _pol_I(cs);
                         require_labframe = false, rtol = 1e-9)
    G = gB * _pol_P0(cs) * Lp
    @test r.gain_max ≈ exp(G) rtol = TEST_ARB_1em8
    @test r.gain_min ≈ 1 rtol = TEST_ARB_1em8
    @test r.input_port === :end && r.port === :start
    @test r.loss ≈ exp(-smf28_attenuation(u.c / (_POL_F - νB)) * L) rtol =
        TEST_GUARD_ROUNDING
    @test abs(dot(_pol_jones(r.seed_max), [1, 0])) ≈ 1 rtol = TEST_ARB_1em10
    @test abs(dot(_pol_jones(r.output_max), [1, 0])) ≈ 1 rtol = TEST_ARB_1em10
    pulled = stokes(r.transfer * D())
    @test pulled[2] / pulled[1] ≈ tanh(G / 2) rtol = TEST_ARB_1em8
    @test pulled[1] ≈ r.loss * (exp(G) + 1) / 2 rtol = TEST_ARB_1em8
    # Raman gain grows co-propagating light at g∥ and g⊥, and attenuates anti-Stokes
    # light at the same rates; a 1 W pump makes both visible over 10 km.
    I_watt = 1.0 / mode_area_eff(cs, _POL_λ, _POL_T)
    for Δf in (13.2e12, -13.2e12)
        g = _la_gains(cs, abs(Δf))
        r = nl_gain_transfer(:raman, fiber, _POL_F, Δf, :forward, I_watt;
                             require_labframe = false, rtol = 1e-9)
        expected = sort([exp(sign(Δf) * g.par * Lp), exp(sign(Δf) * g.perp * Lp)])
        @test [r.gain_min, r.gain_max] ≈ expected rtol = TEST_ARB_1em6
        @test r.input_port === :start && r.port === :end
    end
end

@testset "seeded gain against a constant-axis solution (T-PHYSICS)" begin
    # On a straight fiber whose birefringence axes stay fixed along H and V, a backward
    # Stokes wave sees, in the receiver's frame, the gain operator
    # ½·g·P0·D(z)·ρ·D(z)† with D(z) = diag(e^{iΔz/2}, e^{−iΔz/2}) and Δ = β_p + β_s, the
    # pump and Stokes birefringences summed over the round trip. In the frame turning
    # with D the equation has constant coefficients, so the gain operator's singular
    # values are those of exp(L·(½·g·P0·ρ + i·Δ/2·σ_z)). The axis ratio sets ΔL ≈ 5.05 rad
    # and the 50 mW pump at 45° sets g·P0·L ≈ 3.33. Both terms matter in this regime:
    # the principal power gains split by a factor of 2.58, versus about 28 at Δ = 0.
    L = 200.0
    fiber = _pol_straight(L; ratio = 1.00008)
    cs = fiber.cross_section
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    gB = nl_gain(:brillouin, cs, _POL_F, νB, :back)
    β(λ) = (K = generator_K(fiber, λ)(L / 2); imag(K[1, 1] - K[2, 2]))
    Kp = generator_K(fiber, _POL_λ)(L / 2)
    @test abs(Kp[1, 2]) <= TEST_GUARD_ROUNDING * abs(Kp[1, 1])
    Δ = β(_POL_λ) + β(u.c / (_POL_F - νB))
    P0 = 0.05
    r = nl_gain_transfer(:brillouin, fiber, _POL_F, νB, :back,
                         P0 / mode_area_eff(cs, _POL_λ, _POL_T); pump = D(), α_pump = 0,
                         α_signal = 0, require_labframe = false, rtol = 1e-9)
    ρ = _pol_jones(D()) * _pol_jones(D())'
    rotating = exp(L * (gB * P0 / 2 * ρ + im * Δ / 2 * [1 0; 0 -1]))
    σ = svdvals(rotating)
    @test [r.gain_max, r.gain_min] ≈ σ .^ 2 rtol = TEST_ARB_1em8
    @test 2 < r.gain_max / r.gain_min < exp(gB * P0 * L) / 2
    # The whole gain matrix, which fixes where each seed is pulled, is the rotating-frame
    # propagator turned back by D(L)†. Its singular values alone are blind to the order
    # in which the local gains act; this is not.
    turned_back = Diagonal([cis(-Δ * L / 2), cis(Δ * L / 2)])
    @test Matrix(r.gain) ≈ rotating * turned_back rtol = TEST_ARB_1em8
end

@testset "seeded gain on a scrambled fiber (T-PHYSICS)" begin
    # In the weak-gain limit the log gains of the principal states are g·P0·L times the
    # principal fractions of the spontaneous receiver, 2/3 and 1/3: the maximum gain
    # slope is twice the minimum (bibkey:zadok2008a, Eq. 15). The maximum-gain seed is the
    # pump's state with S3 reversed. The tolerance is the size of the next Magnus term,
    # of relative order g·P0·L = 1e-4.
    group, fiber = _pol_octahedral_fiber()
    cs = fiber.cross_section
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    gB = nl_gain(:brillouin, cs, _POL_F, νB, :back)
    exponent = 1e-4
    P0 = exponent / (gB * 72.0)
    for pump in (H(), _POL_E)
        r = nl_gain_transfer(:brillouin, fiber, _POL_F, νB, :back,
                             P0 / mode_area_eff(cs, _POL_λ, _POL_T); pump, α_pump = 0,
                             α_signal = 0, require_labframe = false)
        @test log(r.gain_max) / exponent ≈ 2 / 3 rtol = 1e-3
        @test log(r.gain_min) / exponent ≈ 1 / 3 rtol = 1e-3
        p = _pol_s(pump)
        # The seed enters at the far end, so its lab state is the strongest state at
        # the receiver carried back through the lossless transfer.
        J = Matrix(r.lossless)
        strongest = J * _pol_jones(r.seed_max)
        @test _pol_s(JonesVector(strongest)) ≈ [p[1], p[2], -p[3]] atol =
            1e-3
    end
end

@testset "seeded transfer agrees with the endpoint solve (T-PHYSICS)" begin
    # Without the pump the transfer is the fiber's own Jones matrix at the wave's
    # frequency, forward, and its transpose in the lab axes, backward.
    spun = _pol_spun_fiber()
    cs = spun.cross_section
    Δf = 3e12
    J = solve(PropagationProblem(spun, u.c / (_POL_F - Δf); quantities = (:J,));
              budgets = OutputBudgets(J = 1e-8)).J
    for (dir, expected) in ((:forward, J), (:back, transpose(J)))
        r = nl_gain_transfer(:raman, spun, _POL_F, Δf, dir, _pol_I(cs); pump = _POL_E)
        @test Matrix(r.lossless) ≈ expected rtol = TEST_ARB_1em6
        @test Matrix(r.transfer) ≈
              sqrt(r.loss) * Matrix(r.gain) * Matrix(r.lossless) rtol =
            TEST_GUARD_ROUNDING
        @test r.gain_max >= r.gain_min > 1
    end
end

@testset "seeded gain guardrails (T-GUARDRAIL)" begin
    fiber = _pol_straight(10.0)
    cs = fiber.cross_section
    Iin = _pol_I(cs)
    νB = brillouin_freq_shift(cs, _POL_λ, _POL_T)
    @test_throws ArgumentError nl_gain_transfer(:kerr, fiber, _POL_F, νB, :back, Iin;
                                                require_labframe = false)
    # Only the Stokes line and backward SBS are modeled.
    @test_throws UnsupportedPropertyError nl_gain_transfer(:brillouin, fiber, _POL_F, -νB,
                                                           :back, Iin;
                                                           require_labframe = false)
    @test_throws UnsupportedPropertyError nl_gain_transfer(:brillouin, fiber, _POL_F, νB,
                                                           :forward, Iin;
                                                           require_labframe = false)
    @test_throws "deterministic temperature" nl_gain_transfer(
        :raman, fiber, _POL_F, 3e12, :forward, Iin;
        T_K = Bifrost.Particles([290.0, 300.0]), require_labframe = false)
    @test_throws ArgumentError nl_gain_transfer(:raman, fiber, _POL_F, 3e12, :forward, 0.0;
                                                require_labframe = false)
end
