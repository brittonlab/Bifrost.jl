"""
test_acoustic_mode.jl — guided L01 acoustic mode and the backward-Brillouin
frequency shift it sets (src/fiber-cross-section/step-index.jl).
"""

using Test
using Bifrost

const _FCS = Bifrost.FiberCS

@testset "acoustic V-number guardrail" begin
    # T-GUARDRAIL: the L01 mode is core-guided only when v_core < v_cladding.
    @test_throws ArgumentError _FCS._acoustic_v_number(4.1e-6, 6.8e10, 5944.0, 5869.0)
    @test _FCS._acoustic_v_number(4.1e-6, 6.8e10, 5869.0, 5944.0) > 0
end

@testset "acoustic mode and brillouin_freq_shift (SMF-28)" begin
    xs = SMF28()
    λ = 1550e-9
    T = 297.15
    t = _FCS._acoustic_mode_terms(xs, λ, T)

    # GeO₂-doped core is acoustically slower than the silica cladding ⇒ guided.
    @test t.v_core < t.v_cladding
    @test 5 < t.V_a < 15                  # moderately confined L01 mode
    @test t.iterations <= 5               # fixed point converges fast
    @test t.v_eff ≈ t.v_core rtol = 1e-2  # tightly confined ⇒ v_eff ≈ v_core

    # T-VALIDATION: standard single-mode fibre backward-Brillouin shift ≈ 10.8–11
    # GHz at 1550 nm bibkey:nikles1997a. The absolute value carries a ~10–15 %
    # bulk-velocity offset; see the step-index.jl acoustics note.
    νB = brillouin_freq_shift(xs, λ, T)
    @test 10e9 < νB < 12e9
    @test νB == t.nu_B

    # T-PHYSICS: the Bragg shift ν_B = 2·n_eff·v_A / λ scales as 1/λ.
    @test brillouin_freq_shift(xs, 1310e-9, T) > brillouin_freq_shift(xs, 1625e-9, T)
end

include(joinpath(@__DIR__, "bessel_trapezoid.jl"))

# ν_B from the fixed point of `_acoustic_mode_terms` with the exact L01 core parameter,
# the bisection root of bessel_trapezoid.jl, in place of Gloge's closed form.
function _acoustic_nu_B_exact(xs, λ, T)
    a = r_core(xs)
    v_co = velocity_acoustic(xs.core_material, T)
    v_cl = velocity_acoustic(xs.cladding_material, T)
    n = n_phase_total(xs, λ, T)
    v_eff = v_co
    for _ in 1:20
        Ω = 4π * n * v_eff / λ
        V_a = (Ω * a / v_co) * sqrt(1 - (v_co / v_cl)^2)
        U_a = _lp01_U_bisection(V_a)
        v_eff = Ω / sqrt((Ω / v_co)^2 - (U_a / a)^2)
    end
    return 2 * n * v_eff / λ
end

@testset "acoustic L01 mode: Gloge's closed form against the exact root" begin
    # T-PHYSICS: the acoustic solve takes Gloge's closed form for U_a, since V_a lies
    # outside the exact LP₀₁ solve's domain. Its ν_B stays within 1e-4 of the exact
    # root's, 1 % of the 1 % budget of test_validation_deroh2018.jl, for both presets
    # across the pump band (measured 6.5e-6 to 2.9e-5). Catches a cruder closed form
    # replacing Gloge's: U_a = 2.4048, the large-V limit, misses by 1.2e-4 to 7.7e-4.
    for xs in (SMF28(), HI1060()), λ in (1310e-9, 1550e-9, 1700e-9)
        @test brillouin_freq_shift(xs, λ, 297.15) ≈
              _acoustic_nu_B_exact(xs, λ, 297.15) rtol = 1e-4
    end
end

@testset "Brillouin doping trend and guardrails" begin
    λ = 1550e-9
    T = 297.15

    # T-VALIDATION: more GeO₂ in the core lowers the acoustic velocity and hence
    # ν_B — the velocity drop outweighs the small n_eff rise. bibkey:nikles1997a
    # measures this decreasing trend; the magnitude is approximate here (bulk/guided
    # kinematics, no opto-acoustic overlap).
    low  = StepIndexCrossSection(
        SilicaGermaniaGlass(0.02), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6)
    high = StepIndexCrossSection(
        SilicaGermaniaGlass(0.05), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6)
    @test brillouin_freq_shift(high, λ, T) < brillouin_freq_shift(low, λ, T)

    # T-GUARDRAIL: the acoustic solver needs SiGe core and cladding.
    f_clad = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036),
        SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(0.01)), 8.2e-6, 125e-6)
    @test_throws ArgumentError _FCS._acoustic_mode_terms(f_clad, λ, T)
end
