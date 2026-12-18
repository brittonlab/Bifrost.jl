"""
test_nonlinear.jl — unified Raman/Brillouin nl_gain (W⁻¹m⁻¹) and nl_intensity
(dBc/Hz) API (src/nonlinear/).
"""

using Test
using Bifrost
using Bifrost: TEST_ARB_1em10, TEST_GUARD_ROUNDING

# Shared SMF-28 fiber for the fibre-level nl_intensity / threshold tests.
function _smf28_fiber(; length_m = 1.0, T_ref_K = 297.15)
    sb = PathBuilder(); straight!(sb; length = length_m)
    return Fiber(sb; cross_section = SMF28(), T_ref_K = T_ref_K)
end

# Python has no Symbol type, so every name argument also takes a string; each pair
# below is the same call.
@testset "names may be strings (T-GUARDRAIL)" begin
    cs = SMF28()
    fiber = _smf28_fiber()
    f = u.c / 1550e-9
    @test nl_gain("raman", cs, f, 13.2e12, "forward"; model = "hc") ==
          nl_gain(:raman, cs, f, 13.2e12, :forward; model = :hc)
    @test nl_gain("brillouin", cs, f, [10.8e9, 10.9e9], "back").gain ==
          nl_gain(:brillouin, cs, f, [10.8e9, 10.9e9], :back).gain
    @test nl_gain("brillouin", cs, f, [10.8e9], "back").kind === :brillouin
    @test nl_intensity("raman", fiber, f, 13.2e12, "forward", 1.0, 1e9) ==
          nl_intensity(:raman, fiber, f, 13.2e12, :forward, 1.0, 1e9)
    @test nl_intensity("brillouin", fiber, f, [10.8e9], "back", 1.0, 1e9).psd ==
          nl_intensity(:brillouin, fiber, f, [10.8e9], :back, 1.0, 1e9).psd
    @test raman_threshold(fiber, f, 1e3; model = "tabulated") ==
          raman_threshold(fiber, f, 1e3; model = :tabulated)
    @test RamanConfig("hc").model === RamanConfig(:hc).model
    @test_throws ArgumentError nl_gain("raman", cs, f, 13.2e12, "sideways")
end

@testset "shared temperature default (T-GUARDRAIL)" begin
    cs = SMF28()
    f = u.c / 1550e-9
    @test cross_section_report(cs).T_K == 297.15
    @test nl_gain(:raman, cs, f, 13.2e12, :forward) ==
          nl_gain(:raman, cs, f, 13.2e12, :forward; T_K = 297.15)
    @test nl_gain(:brillouin, cs, f, 11e9, :back) ==
          nl_gain(:brillouin, cs, f, 11e9, :back; T_K = 297.15)
    path = PathBuilder()
    straight!(path; length = 1.0)
    @test FiberModel(path; cross_section = cs).T_ref_K == 297.15
    @test !isdefined(Bifrost, :DEFAULT_T_REF_K)
end

@testset "thermal_phonon_number (Bose-Einstein)" begin
    # T-PHYSICS: occupancy is 1/(exp(ħΩ/k_BT) − 1).
    for ν in (11e9, 13.2e12)
        Ω = 2π * ν
        @test thermal_phonon_number(Ω, 300.0) ≈
              1 / (exp(u.ħ * Ω / (u.kB * 300.0)) - 1) rtol = TEST_ARB_1em10
    end
    # T-PHYSICS: the Brillouin band is classical (n_th ≫ 1), the Raman band
    # quantum (n_th ≪ 1) at room temperature.
    @test thermal_phonon_number(2π * 11e9, 300.0) > 100
    @test thermal_phonon_number(2π * 13.2e12, 300.0) < 0.3
end

@testset "nl_gain :brillouin (SMF-28, 1550 nm)" begin
    cs = SMF28(); λ = 1550e-9; f = u.c / λ; T = 297.15
    νB = brillouin_freq_shift(cs, λ, T)
    Aeff = mode_area_eff(cs, λ, T)
    gpk = brillouin_gain_peak(cs.core_material, λ, T)

    # T-PHYSICS: bulk electrostrictive gain, bibkey:cavillon2016a, Eq. (1). Independently
    # use angular damping Γ = 2πΔν.
    material = cs.core_material
    n = refractive_index(material, λ, T)
    _, p12 = photoelastic_constants(material, T)
    ρ = density(material, T); v = velocity_acoustic(material, T)
    Γ = 2π * 25e6
    expected = 4π^2 * n^7 * p12^2 / (u.c * λ^2 * ρ * v * Γ)
    @test gpk ≈
          expected rtol =
          TEST_GUARD_ROUNDING # arithmetic equivalence, not measurement accuracy
    # T-PHYSICS: modal gain at line centre is g_B,peak / A_eff.
    @test nl_gain(:brillouin, cs, f, νB, :back) ≈ gpk / Aeff rtol = TEST_GUARD_ROUNDING
    # T-PHYSICS: Lorentzian ⇒ half of peak at the HWHM offset (Γ/2 = 12.5 MHz).
    @test nl_gain(:brillouin, cs, f, νB + 12.5e6, :back) ≈
          0.5 * nl_gain(:brillouin, cs, f, νB, :back) rtol = 1e-3
    # T-PHYSICS: the same supplied FWHM controls damping and spectral width.
    g28 = nl_gain(:brillouin, cs, f, νB, :back; linewidth_Hz = 28e6)
    @test g28 ≈ expected / Aeff * (25 / 28) rtol = TEST_GUARD_ROUNDING
    @test nl_gain(:brillouin, cs, f, νB + 14e6, :back; linewidth_Hz = 28e6) ≈
          g28 / 2 rtol = TEST_GUARD_ROUNDING
    # T-GUARDRAIL: a damping linewidth must be finite and strictly positive.
    for invalid in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError brillouin_gain_peak(material, λ, T;
                                                       linewidth_Hz = invalid)
        @test_throws ArgumentError nl_gain(:brillouin, cs, f, νB, :back;
                                           linewidth_Hz = invalid)
    end
    # T-GUARDRAIL: only backward SBS is modelled; forward is unsupported.
    @test_throws UnsupportedPropertyError nl_gain(:brillouin, cs, f, νB, :forward)
end

@testset "nl_gain :raman (SMF-28, 1550 nm)" begin
    cs = SMF28(); λ = 1550e-9; f = u.c / λ
    Δf = 13.2e12   # 13.2 THz Stokes peak

    # T-VALIDATION: peak modal Raman gain ≈ 0.4–0.9 W⁻¹km⁻¹ for SMF, and the
    # three response models agree at the peak to ≲ 20 % bibkey:blow1989a;
    # bibkey:lin2006a; bibkey:hollenbeck2002a.
    gs = [nl_gain(:raman, cs, f, Δf, :forward; model = m) for m in (:bw, :tabulated, :hc)]
    for g in gs
        @test 0.4e-3 < g < 0.9e-3
    end
    @test maximum(gs) / minimum(gs) < 1.2

    # T-PHYSICS: anti-Stokes (Δf < 0) is loss; the coefficient is
    # direction-symmetric; the 13.2 THz peak exceeds the shoulders.
    @test nl_gain(:raman, cs, f, -Δf, :forward) < 0
    @test nl_gain(:raman, cs, f, Δf, :forward) == nl_gain(:raman, cs, f, Δf, :back)
    @test nl_gain(:raman, cs, f, Δf, :forward; model = :tabulated) >
          nl_gain(:raman, cs, f, 6e12, :forward; model = :tabulated)
    @test nl_gain(:raman, cs, f, Δf, :forward; model = :tabulated) >
          nl_gain(:raman, cs, f, 20e12, :forward; model = :tabulated)
end

@testset "Raman response offset limits (T-GUARDRAIL)" begin
    fiber = _smf28_fiber()
    cs = fiber.cross_section
    f = u.c / 1550e-9
    for (model, limit_THz) in ((:hc, 40.0), (:tabulated, 30.0))
        limit = limit_THz * 1e12
        for sign in (-1, 1)
            edge = sign * limit
            outside = sign * nextfloat(limit)
            @test isfinite(nl_gain(:raman, cs, f, edge, :forward; model))
            @test_throws ArgumentError nl_gain(:raman, cs, f, outside, :forward; model)
            @test_throws ArgumentError nl_gain(:raman, cs, f, [edge, outside], :back; model)

            # The channel center is supported, but its outer edge exceeds the table.
            center = sign * (limit - 1e11)
            channel = (center - 2e11, center + 2e11)
            @test_throws ArgumentError nl_intensity(:raman, fiber, f, center, :back,
                                                    1.0, 1e6; model, channel)
        end
        @test_throws "$model Raman offset" nl_gain(:raman, cs, f, Inf, :forward; model)
        @test_throws "$limit_THz THz" nl_gain(:raman, cs, f, NaN, :forward; model)
    end
    @test iszero(nl_gain(:raman, cs, f, 30e12, :forward; model = :tabulated))
    @test nl_gain(:raman, cs, f, 41e12, :forward; model = :bw) > 0
end

@testset "nl_intensity (dBc/Hz, SMF-28)" begin
    fib = _smf28_fiber(); cs = fib.cross_section
    λ = 1550e-9; f = u.c / λ; T = 297.15
    Aeff = mode_area_eff(cs, λ, T); I1 = 1e-3 / Aeff   # 1 mW pump
    νB = brillouin_freq_shift(cs, λ, T)

    # T-VALIDATION: 1 mW / 25 km noise floors, consistent with the theory's
    # O(10⁸) photons/s channel rate (see the nonlinear docstrings).
    rR = nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, I1; model = :tabulated)
    rB = nl_intensity(:brillouin, fib, f, νB, :back, 25e3, I1)
    @test -190 < rR < -170
    @test -135 < rB < -110
    # T-PHYSICS: spontaneous backscatter incurs pump loss and return-path loss.
    α = smf28_attenuation(λ)
    L = 25e3
    αs = smf28_attenuation(u.c / (f - νB))
    collected_fraction = -expm1(-(α + αs) * L) / ((α + αs) * L)
    rB_lossless = nl_intensity(:brillouin, fib, f, νB, :back, L, I1; α = 0)
    @test rB ≈ rB_lossless + 10log10(collected_fraction) rtol = TEST_GUARD_ROUNDING
    rB_common = nl_intensity(:brillouin, fib, f, νB, :back, L, I1; α)
    @test rB_common ≈ rB_lossless + 10log10(-expm1(-2α * L) / (2α * L)) rtol =
        TEST_GUARD_ROUNDING
    # T-PHYSICS: on-resonance spontaneous noise follows the same inverse linewidth.
    @test nl_intensity(:brillouin, fib, f, νB, :back, 25e3, I1;
                       linewidth_Hz = 28e6) ≈ rB + 10log10(25 / 28) rtol =
                             TEST_GUARD_ROUNDING

    # T-PHYSICS: the base noise-to-pump ratio is pump-power independent.
    @test nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, I1; model = :tabulated) ≈
          nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, 7 * I1; model = :tabulated)
    # T-PHYSICS: pump depletion raises the noise above the linear floor.
    @test nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, 50 * I1;
                       model = :tabulated, pump_depletion = true) >
          nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, 50 * I1; model = :tabulated)
    # T-PHYSICS: a channel integral over Δν sits far above the per-Hz value.
    ch = nl_intensity(:raman, fib, f, 13.2e12, :forward, 25e3, I1;
                      model = :tabulated, channel = (13.2e12 - 2e11, 13.2e12 + 2e11))
    @test ch > rR + 100
end

@testset "nl_intensity receivers and their losses (T-PHYSICS)" begin
    # Light scattered at z reaches a receiver at the far end (:forward) after losing α_s
    # over the rest of the fiber, or at the launch end (:back) after losing α_s over z;
    # the pump has lost α_p over z. The noise is ħω_s·|g|·N times the collection length,
    # written out here. At 13.2 THz from 1550 nm the scattered light (1660 nm) loses less
    # than the pump, so the two losses are distinguishable.
    fib = _smf28_fiber(); cs = fib.cross_section
    λ = 1550e-9; f = u.c / λ; T = fib.T_ref_K
    I1 = 1e-3 / mode_area_eff(cs, λ, T)
    L, Δf = 25e3, 13.2e12
    νs = f - Δf
    ħω = u.ħ * 2π * νs
    g = nl_gain(:raman, cs, f, Δf, :forward; model = :tabulated)
    N = thermal_phonon_number(2π * Δf, T) + 1
    αp, αs = smf28_attenuation(λ), smf28_attenuation(u.c / νs)
    @test αs < 0.9αp
    L_f = (exp(-αs * L) - exp(-αp * L)) / (αp - αs)
    L_b = (1 - exp(-(αp + αs) * L)) / (αp + αs)
    L_p = (1 - exp(-αp * L)) / αp
    for (dir, L_rx) in ((:forward, L_f), (:back, L_b))
        @test nl_intensity(:raman, fib, f, Δf, dir, L, I1; model = :tabulated) ≈
              10log10(ħω * g * N * L_rx) rtol = TEST_GUARD_ROUNDING
        # α alone gives both waves one attenuation; α_signal sets the scattered wave's.
        @test nl_intensity(:raman, fib, f, Δf, dir, L, I1; model = :tabulated, α = αp) ≈
              10log10(ħω * g * N * (dir === :forward ? L * exp(-αp * L) :
                                    (1 - exp(-2αp * L)) / (2αp))) rtol = TEST_GUARD_ROUNDING
        @test nl_intensity(:raman, fib, f, Δf, dir, L, I1; model = :tabulated, α = αp,
                           α_signal = αs) ≈
              nl_intensity(:raman, fib, f, Δf, dir, L, I1; model = :tabulated) rtol =
            TEST_GUARD_ROUNDING
    end
    @test nl_intensity(:raman, fib, f, Δf, :forward, 0.0, I1; model = :tabulated,
                       pump_depletion = true) == -Inf
    # A forward receiver collects less than the pump-only length suggests: light scattered
    # early must cross the rest of the fiber.
    @test L_f < 0.6L_p
    # The Brillouin receiver uses the same backward length, at the Stokes wavelength.
    νB = brillouin_freq_shift(cs, λ, T)
    gB = nl_gain(:brillouin, cs, f, νB, :back)
    αB = smf28_attenuation(u.c / (f - νB))
    @test nl_intensity(:brillouin, fib, f, νB, :back, L, I1) ≈
          10log10(u.ħ * 2π * (f - νB) * gB * (thermal_phonon_number(2π * νB, T) + 1) *
                  (1 - exp(-(αp + αB) * L)) / (αp + αB)) rtol = TEST_GUARD_ROUNDING
    # With pump_depletion and no loss of the scattered light, forward light grows exactly
    # as ħω·N·(e^{g·P·L_p} − 1)/P: a fixed pump that decays along the fiber.
    P50 = 50e-3
    @test nl_intensity(:raman, fib, f, Δf, :forward, L, P50 / mode_area_eff(cs, λ, T);
                       model = :tabulated, pump_depletion = true, α_signal = 0.0) ≈
          10log10(ħω * N * expm1(g * P50 * L_p) / P50) rtol = TEST_GUARD_ROUNDING
    # T-GUARDRAIL: a scattered wavelength outside the attenuation fit fails loudly, and an
    # explicit α_signal lifts that.
    @test_throws "α_signal" nl_intensity(:raman, fib, f, 20e12, :forward, L, I1;
                                         model = :hc)
    @test isfinite(nl_intensity(:raman, fib, f, 20e12, :forward, L, I1; model = :hc,
                                α_signal = αs))
end

@testset "SBS / SRS thresholds (Smith 1972)" begin
    fib = _smf28_fiber(); f = u.c / 1550e-9
    # T-PHYSICS: Smith's conventional exponent is 21 (bibkey:smith1972a).
    # Stimulated gain accumulates in proportion to the local pump power P₀ exp(-αz).
    λ = u.c / f; T = fib.T_ref_K; material = fib.cross_section.core_material
    n = refractive_index(material, λ, T)
    _, p12 = photoelastic_constants(material, T)
    g_bulk = 2π * n^7 * p12^2 /
             (u.c * λ^2 * density(material, T) * velocity_acoustic(material, T) * 25e6)
    α = smf28_attenuation(λ)
    L = 25e3
    L_pump = (1 - exp(-α * L)) / α
    g_modal = g_bulk / mode_area_eff(fib.cross_section, λ, T)
    expected = 21 / (g_modal * L_pump)
    @test brillouin_threshold(fib, f, L) ≈ expected rtol = TEST_GUARD_ROUNDING
    @test brillouin_threshold(fib, f, L; α = 0) ≈
          21 / (g_modal * L) rtol = TEST_GUARD_ROUNDING
    @test brillouin_threshold(fib, f, L; linewidth_Hz = 28e6) ≈
          expected * (28 / 25) rtol = TEST_GUARD_ROUNDING
    # SRS threshold ≈ 1.5–2 W over 25 km (same reference; ~1 W scale in Agrawal).
    @test 1.0 < raman_threshold(fib, f, 25e3) < 2.5
    # T-PHYSICS: both thresholds fall with a longer effective length.
    @test brillouin_threshold(fib, f, 50e3) < brillouin_threshold(fib, f, 25e3)
    @test raman_threshold(fib, f, 50e3) < raman_threshold(fib, f, 25e3)
end

@testset "nonlinear API guardrails" begin
    cs = SMF28(); fib = _smf28_fiber(); f = u.c / 1550e-9
    # T-GUARDRAIL: unknown kind and bad direction are rejected.
    @test_throws ArgumentError nl_gain(:kerr, cs, f, 1e13, :forward)
    @test_throws ArgumentError nl_gain(:raman, cs, f, 1e13, :sideways)
    @test_throws ArgumentError nl_intensity(:kerr, fib, f, 1e13, :back, 1e3, 1.0)

    # T-GUARDRAIL: every Brillouin entry point requires a SilicaGermaniaGlass core
    # and cladding; a fluorine-doped cladding is rejected up front.
    xs_f = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036),
        SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.01)), 8.2e-6, 125e-6)
    sb = PathBuilder(); straight!(sb; length = 1.0)
    fib_f = Fiber(sb; cross_section = xs_f, T_ref_K = 297.15)
    @test_throws UnsupportedPropertyError nl_gain(:brillouin, xs_f, f, 11e9, :back)
    @test_throws UnsupportedPropertyError nl_intensity(:brillouin, fib_f, f, 11e9, :back, 1e3, 1.0)
    @test_throws UnsupportedPropertyError brillouin_threshold(fib_f, f, 1e3)
end

@testset "swept-offset spectra" begin
    cs = SMF28(); fib = _smf28_fiber(); f = u.c / 1550e-9
    Δfs = collect(range(1e12, 20e12; length = 25))

    # T-GUARDRAIL: vectorized nl_gain returns a spectrum matching the scalar
    # calls elementwise, with metadata preserved. There is no enclosing Fiber
    # for a gain spectrum (nl_gain is cross-section-only); the cross section
    # itself is retained instead.
    gs = nl_gain(:raman, cs, f, Δfs, :forward; model = :tabulated)
    @test gs isa NonlinearGainSpectrum
    @test gs.kind === :raman
    @test gs.direction === :forward
    @test gs.f_Hz ≈ f
    @test length(gs.gain) == length(Δfs)
    @test gs.cross_section === cs
    @test gs.params.model === :tabulated
    for i in eachindex(Δfs)
        @test gs.gain[i] ≈ nl_gain(:raman, cs, f, Δfs[i], :forward; model = :tabulated)
    end

    # T-GUARDRAIL: vectorized nl_intensity mirrors its scalar counterpart,
    # records the fibre-level parameters (s, I), and carries a copy of the
    # fibre with its (memory-heavy) compiled path stripped to `nothing`.
    Aeff = mode_area_eff(cs, u.c / f, fib.T_ref_K); I1 = 1e-3 / Aeff
    νs = collect(range(10.6e9, 11.4e9; length = 15))
    is = nl_intensity(:brillouin, fib, f, νs, :back, 25e3, I1; linewidth_Hz = 28e6)
    @test is isa NonlinearIntensitySpectrum
    @test is.kind === :brillouin
    @test is.s ≈ 25e3
    @test is.intensity ≈ I1
    @test length(is.psd) == length(νs)
    @test is.fiber.path === nothing
    @test is.fiber.cross_section === fib.cross_section
    @test is.fiber.T_ref_K == fib.T_ref_K
    for i in eachindex(νs)
        @test is.psd[i] ≈ nl_intensity(:brillouin, fib, f, νs[i], :back, 25e3, I1;
                                       linewidth_Hz = 28e6)
    end
end
