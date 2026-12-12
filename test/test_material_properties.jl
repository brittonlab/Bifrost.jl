using Test
using Bifrost
using Bifrost: TEST_GUARD_FINITE_DIFFERENCE
using InteractiveUtils: subtypes

const MP = Bifrost.MaterialProperties

const SILICA_B_COEFFS = (
    (1.10127, -4.94251e-5, 5.27414e-7, -1.59700e-9, 1.75949e-12),
    (1.78752e-5, 4.76391e-5, -4.49019e-7, 1.44546e-9, -1.57223e-12),
    (7.93552e-1, -1.27815e-3, 1.84595e-5, -9.20275e-8, 1.48829e-10)
)

const SILICA_C_COEFFS = (
    (-8.906e-2, 9.0873e-6, -6.53638e-8, 7.77072e-11, 6.84605e-14),
    (2.97562e-1, -8.59578e-4, 6.59069e-6, -1.09482e-8, 7.85145e-13),
    (9.34454, -7.09788e-3, 1.01968e-4, -5.07660e-7, 8.21348e-10)
)

const GERMANIA_BC = (
    (0.80686642, 0.068972606),
    (0.71815848, 0.15396605),
    (0.85416831, 11.841931)
)

reference_polynomial(coeffs, T_kelvin) =
    sum(coeffs[i] * T_kelvin^(i - 1) for i in eachindex(coeffs))
reference_constant(value, _) = value
reference_scalar_mix(a, b, x) = (1 - x) * a + x * b
reference_pair_mix(a, b, x) =
    (reference_scalar_mix(a[1], b[1], x), reference_scalar_mix(a[2], b[2], x))

function reference_sellmeier_index(coeffs, λ_meters)
    λ_um = λ_meters * 1e6
    total = 1.0
    for (B, C) in coeffs
        total += B * λ_um^2 / (λ_um^2 - C^2)
    end
    return sqrt(total)
end

function reference_silica_coefficients(T_kelvin)
    return ntuple(i -> (
        reference_polynomial(SILICA_B_COEFFS[i], T_kelvin),
        reference_polynomial(SILICA_C_COEFFS[i], T_kelvin)
    ), 3)
end

reference_silica_index(λ_meters, T_kelvin) =
    reference_sellmeier_index(reference_silica_coefficients(T_kelvin), λ_meters)

function reference_germania_base_coefficients(T_kelvin)
    return ntuple(i -> (
        reference_constant(GERMANIA_BC[i][1], T_kelvin),
        reference_constant(GERMANIA_BC[i][2], T_kelvin)
    ), 3)
end

function reference_germania_thermo_optic_shift(T_kelvin)
    Tref = 297.15
    return 6.2153e-13 / 4 * (T_kelvin^4 - Tref^4) -
           5.3387e-10 / 3 * (T_kelvin^3 - Tref^3) +
           1.6554e-7 / 2 * (T_kelvin^2 - Tref^2)
end

function reference_germania_index(λ_meters, T_kelvin)
    n_ref = reference_sellmeier_index(
        reference_germania_base_coefficients(T_kelvin),
        λ_meters
    )
    return n_ref + reference_germania_thermo_optic_shift(T_kelvin)
end

function unsupported_message(f)
    try
        f()
        return nothing
    catch err
        return sprint(showerror, err)
    end
end

reference_dλ_dω(λ_meters) = -(λ_meters^2) / (2π * u.c)

function finite_difference_dω(f, λ_meters; dλ = 1e-12)
    df_dλ = (f(λ_meters + dλ) - f(λ_meters - dλ)) / (2dλ)
    return df_dλ * reference_dλ_dω(λ_meters)
end

@testset "Constructors and Sellmeier internals" begin
    # Both dopant fractions are validated over estimated windows (proper ranges tracked in
    # issue #12).
    @test SilicaGermaniaGlass(0.0).x_ge == 0.0
    @test SilicaGermaniaGlass(0.05).x_ge == 0.05
    x_f_max = FLUORINE_MOLAR_FRACTION_RANGE.hi
    @test SilicaFluorinatedGlass(0.0).x_f == 0.0
    @test SilicaFluorinatedGlass(x_f_max).x_f == x_f_max

    @test_throws ArgumentError SilicaGermaniaGlass(-1e-6)
    @test_throws ArgumentError SilicaGermaniaGlass(0.050001)
    @test_throws ArgumentError SilicaFluorinatedGlass(-1e-6)
    @test_throws ArgumentError SilicaFluorinatedGlass(nextfloat(x_f_max))

    exported_names = Set(names(MP))
    old_sellmeier_helpers = (
        :TemperaturePolynomial,
        :SellmeierConstantLaw,
        :SellmeierQuadraticMolarLaw,
        :SellmeierTerm,
        :SellmeierCorrectionTerm,
        :evaluate,
        :sellmeier_coefficients,
        :SILICA_TERM_1,
        :GERMANIA_TERM_1,
        :FLUORINE_TERM_1,
    )
    # T-GUARDRAIL: Sellmeier coefficient representation is private data, not API.
    for name in old_sellmeier_helpers
        @test !(name in exported_names)
    end
end

@testset "SiO2" begin
    silica = SiO2()

    # T-VALIDATION: fused-silica Sellmeier data, bibkey:leviton2006a.
    @test SILICA_C_COEFFS[3][2] == -7.09788e-3

    for T in (243.0, 297.15, 325.0)
        actual = MP._sellmeier_coefficients(silica, T)
        expected = reference_silica_coefficients(T)
        @test length(actual) == 3
        for i in 1:3
            @test actual[i][1] ≈ expected[i][1] atol = 1e-12 rtol = 1e-12
            @test actual[i][2] ≈ expected[i][2] atol = 1e-12 rtol = 1e-12
        end
    end

    for (λ, T) in ((1300e-9, 243.0), (1550e-9, 297.15), (1700e-9, 325.0))
        @test refractive_index(silica, λ, T) ≈
              reference_silica_index(λ, T) atol = 1e-12 rtol = 1e-12
    end

    λs = range(1300e-9, 1700e-9; length = 4)
    Ts = range(243.0, 325.0; length = 4)
    for T in Ts, λ in λs
        @test isfinite(refractive_index(silica, λ, T))
    end
end

@testset "GeO2" begin
    germania = GeO2()

    for (λ, T) in ((1300e-9, 243.0), (1550e-9, 297.15), (1700e-9, 325.0))
        @test refractive_index(germania, λ, T) ≈
              reference_germania_index(λ, T) atol = 1e-12 rtol = 1e-12
    end

    λ = 1550e-9
    n_ref = refractive_index(germania, λ, 297.15)
    n_warm = refractive_index(germania, λ, 325.0)
    n_ref_expected = reference_sellmeier_index(
        reference_germania_base_coefficients(297.15),
        λ
    )
    @test n_ref ≈ n_ref_expected atol = 1e-12 rtol = 1e-12
    @test reference_germania_thermo_optic_shift(297.15) == 0.0
    @test n_warm > n_ref

    # T-VALIDATION: bulk germania's thermo-optic coefficient is 18.3e-6 1/K at 293 K and
    # 1.55 µm (bibkey:rego2024a, abstract). The tolerance is half a unit in the last digit
    # quoted. The Sellmeier base does not depend on temperature, so a central difference
    # of the index is the coefficient. Catches a mistyped fit coefficient: 1.6654e-7 in
    # place of 1.6554e-7 gives 18.6e-6 1/K.
    δT = 0.5
    dn_dT_293 = (refractive_index(germania, λ, 293.0 + δT) -
                 refractive_index(germania, λ, 293.0 - δT)) / (2δT)
    @test dn_dT_293 ≈ 18.3e-6 atol = 0.05e-6

    @test cte(germania, 297.15) == GERMANIA_CTE
    @test softening_temperature(germania, 297.15) == GERMANIA_SOFTENING_TEMPERATURE_K
    @test poisson_ratio(germania, 297.15) == GERMANIA_POISSON_RATIO
    @test photoelastic_constants(germania, 297.15) == GERMANIA_PHOTOELASTIC_CONSTANTS
    @test youngs_modulus(germania, 297.15) == GERMANIA_YOUNGS_MODULUS
end

@testset "SilicaGermaniaGlass" begin
    λ = 1550e-9
    T = 297.15

    # x_ge = 0 reproduces pure silica exactly. The x_ge = 1 pure-germania
    # endpoint lies outside Bifrost's [0, 0.05] composition range, so the GeO2()
    # endpoint is not exercised here.
    pure_silica_glass = SilicaGermaniaGlass(0.0)
    @test refractive_index(pure_silica_glass, λ, T) == refractive_index(SiO2(), λ, T)
    @test cte(pure_silica_glass, T) == cte(SiO2(), T)
    @test softening_temperature(pure_silica_glass, T) == softening_temperature(SiO2(), T)
    @test poisson_ratio(pure_silica_glass, T) == poisson_ratio(SiO2(), T)
    @test photoelastic_constants(pure_silica_glass, T) == photoelastic_constants(SiO2(), T)
    @test youngs_modulus(pure_silica_glass, T) == youngs_modulus(SiO2(), T)

    for x in (0.036, 0.05)
        glass = SilicaGermaniaGlass(x)
        n_expected = reference_scalar_mix(
            reference_silica_index(λ, T),
            reference_germania_index(λ, T),
            x
        )
        @test refractive_index(glass, λ, T) ≈ n_expected atol = 1e-12 rtol = 1e-12
        @test cte(glass, T) == reference_scalar_mix(SILICA_CTE, GERMANIA_CTE, x)
        @test softening_temperature(glass, T) ==
              reference_scalar_mix(
                  SILICA_SOFTENING_TEMPERATURE_K,
                  GERMANIA_SOFTENING_TEMPERATURE_K,
                  x
              )
        @test poisson_ratio(glass, T) ==
              reference_scalar_mix(SILICA_POISSON_RATIO, GERMANIA_POISSON_RATIO, x)
        @test photoelastic_constants(glass, T) ==
              reference_pair_mix(
                  SILICA_PHOTOELASTIC_CONSTANTS,
                  GERMANIA_PHOTOELASTIC_CONSTANTS,
                  x
              )
        @test youngs_modulus(glass, T) ==
              reference_scalar_mix(SILICA_YOUNGS_MODULUS, GERMANIA_YOUNGS_MODULUS, x)
    end

    # T-VALIDATION: below 25 mol% the softening temperature falls from 1100 °C by
    # 10 °C per mol% of GeO2 (bibkey:urbanczyk2001a, Sec. 4; bibkey:gupta2006a, Sec. 4).
    # The rule is exact as stated, so the tolerance is a reproducibility pin on
    # rounding. Catches a germania end member off the rate: 300 °C gives 8 °C per mol%.
    for x in (0.01, 0.036, 0.05)
        @test softening_temperature(SilicaGermaniaGlass(x), T) ≈
              (1100.0 + 273.15) - 10.0 * (100 * x) atol = 1e-9
    end

    glass0 = SilicaGermaniaGlass(0.0)
    glass_small = SilicaGermaniaGlass(0.036)
    glass_large = SilicaGermaniaGlass(0.05)
    @test refractive_index(glass_small, λ, T) > refractive_index(glass0, λ, T)
    @test cte(glass0, T) < cte(glass_small, T) < cte(glass_large, T)
    @test poisson_ratio(glass0, T) <
          poisson_ratio(glass_small, T) <
          poisson_ratio(glass_large, T)

    p11, p12 = photoelastic_constants(SilicaGermaniaGlass(0.036), T)
    @test p11 isa Float64
    @test p12 isa Float64
    @test p11 < p12
end

@testset "SilicaFluorinatedGlass" begin
    T = 293.15
    λs = range(400e-9, 1693.2e-9; length = 40)

    # T-GUARDRAIL: no fluorine reproduces silica exactly.
    for λ in λs
        @test refractive_index(SilicaFluorinatedGlass(0.0), λ, T) ==
              refractive_index(SiO2(), λ, T)
        @test refractive_index_dω(SilicaFluorinatedGlass(0.0), λ, T) ==
              refractive_index_dω(SiO2(), λ, T)
    end

    # T-GUARDRAIL: more fluorine lowers the index everywhere in the measured range.
    x_fs = range(0.0, FLUORINE_MOLAR_FRACTION_RANGE.hi; length = 25)
    for λ in λs
        n = [refractive_index(SilicaFluorinatedGlass(x), λ, T) for x in x_fs]
        @test all(<(0), diff(n))
    end

    unsupported_calls = [
        () -> cte(SilicaFluorinatedGlass(0.01), T),
        () -> softening_temperature(SilicaFluorinatedGlass(0.01), T),
        () -> photoelastic_constants(SilicaFluorinatedGlass(0.01), T),
    ]

    for f in unsupported_calls
        @test_throws UnsupportedPropertyError f()
        msg = unsupported_message(f)
        @test !isnothing(msg)
        @test occursin("fluorine-doped silica", lowercase(msg))
    end
end

@testset "Fluorine weight-to-molar fraction" begin
    # T-PHYSICS: stoichiometry of SiO_{2−y/2}F_y, written out independently. Its fluorine
    # weight fraction maps to the molar fraction y/(1 + y), fluorine per fluorine-plus-
    # silicon. Would catch a swapped atomic weight or a different molar basis.
    M_Si, M_O, M_F = 28.085, 15.999, 18.998403162
    for y in (0.0, 0.01, 0.0318, 0.2)
        w = y * M_F / (M_Si + (2 - y / 2) * M_O + y * M_F)
        @test fluorine_fraction_weight_to_molar(w) ≈ y / (1 + y) rtol = 1e-12
        @test MP._fluorine_fraction_molar_to_weight(y / (1 + y)) ≈ w rtol = 1e-12
    end
    @test fluorine_fraction_weight_to_molar(0.01) ≈ 0.0308 rtol = 1e-3

    # T-GUARDRAIL: weight fractions below zero or beyond SiF₄ are rejected.
    @test_throws ArgumentError fluorine_fraction_weight_to_molar(-1e-6)
    @test_throws ArgumentError fluorine_fraction_weight_to_molar(
        nextfloat(FLUORINE_WEIGHT_FRACTION_RANGE.hi))
end

@testset "Density, velocity, derived stiffness" begin
    T = 297.15

    # T-VALIDATION: densities bibkey:huang1978a and acoustic velocities (silica:
    # bibkey:kobyakov2010a, Eq. 34; germania: bibkey:guimbretiere2012a).
    @test density(SiO2(), T) == SILICA_DENSITY
    @test density(GeO2(), T) == GERMANIA_DENSITY
    @test velocity_acoustic(SiO2(), T) == SILICA_VELOCITY_ACOUSTIC
    @test velocity_acoustic(GeO2(), T) == GERMANIA_VELOCITY_ACOUSTIC

    # T-PHYSICS: stiffness is the derived elastic constant C₁₁ = ρ·v_A².
    @test stiffness_longitudinal(SiO2(), T) == SILICA_DENSITY * SILICA_VELOCITY_ACOUSTIC^2
    @test stiffness_longitudinal(SiO2(), T) ≈ 77.8e9 rtol = 1e-2
    @test stiffness_longitudinal(GeO2(), T) ≈ 53.7e9 rtol = 1e-2

    # SilicaGermaniaGlass: ρ mixes molar-linearly; v_A follows the Kobyakov Eq. 34
    # doping law; C₁₁ derives from them.
    for x in (0.0, 0.036, 0.05)
        glass = SilicaGermaniaGlass(x)
        ρ = reference_scalar_mix(SILICA_DENSITY, GERMANIA_DENSITY, x)
        v = SILICA_VELOCITY_ACOUSTIC * (1 - GEO2_VELOCITY_ACOUSTIC_DOPING_SLOPE * x)
        @test density(glass, T) == ρ
        @test velocity_acoustic(glass, T) == v
        @test stiffness_longitudinal(glass, T) == ρ * v^2
    end

    # x_ge = 0 reproduces pure silica exactly.
    @test density(SilicaGermaniaGlass(0.0), T) == density(SiO2(), T)

    # Doping raises density and lowers acoustic velocity (GeO₂ is denser, slower).
    @test density(SilicaGermaniaGlass(0.0), T) < density(SilicaGermaniaGlass(0.05), T)
    @test velocity_acoustic(SilicaGermaniaGlass(0.0), T) >
          velocity_acoustic(SilicaGermaniaGlass(0.05), T)

    # T-PHYSICS: fluorinated silica derives C₁₁ = ρ·v_A² the same way.
    f = SilicaFluorinatedGlass(0.01)
    @test stiffness_longitudinal(f, T) == density(f, T) * velocity_acoustic(f, T)^2
end

@testset "SilicaFluorinatedGlass elastic properties" begin
    T = 296.15
    f₀ = SilicaFluorinatedGlass(0.0)

    # T-GUARDRAIL: no fluorine at 23 °C reproduces the SiO2 constants exactly.
    @test density(f₀, T) == density(SiO2(), T)
    @test velocity_acoustic(f₀, T) == velocity_acoustic(SiO2(), T)
    @test youngs_modulus(f₀, T) == youngs_modulus(SiO2(), T)
    @test poisson_ratio(f₀, T) == poisson_ratio(SiO2(), T)

    # T-GUARDRAIL: outside 20–26 °C or beyond the most doped sample, each throws.
    x_max = FLUORINE_ELASTIC_MOLAR_FRACTION_RANGE.hi
    for property in (density, velocity_acoustic, youngs_modulus, poisson_ratio)
        @test isfinite(property(SilicaFluorinatedGlass(x_max), T))
        @test_throws ArgumentError property(SilicaFluorinatedGlass(nextfloat(x_max)), T)
        @test_throws ArgumentError property(f₀, prevfloat(293.15))
        @test_throws ArgumentError property(f₀, nextfloat(299.15))
    end
end

@testset "nonlinear_refractive_index: silica/SiGe supported, others unsupported" begin
    λ = 1550e-9
    T = 297.15
    # T-VALIDATION: n_2 for silica and telecom-grade SiGe is the fused-silica
    # bound-electronic value 2.2e-20 m²/W bibkey:milam1998a.
    @test nonlinear_refractive_index(SiO2(), λ, T) ≈ 2.2e-20
    @test nonlinear_refractive_index(SilicaGermaniaGlass(0.036), λ, T) ≈ 2.2e-20

    # T-GUARDRAIL: GeO₂ and fluorine-doped silica remain unmodeled — a typed
    # UnsupportedPropertyError naming the material, not a bare MethodError.
    for (material, label) in ((GeO2(), "germania"),
                              (SilicaFluorinatedGlass(0.01), "fluorine-doped silica"))
        @test_throws UnsupportedPropertyError nonlinear_refractive_index(material, λ, T)
        msg = unsupported_message(() -> nonlinear_refractive_index(material, λ, T))
        @test occursin(label, lowercase(msg))
    end
end

@testset "Validity guards" begin
    silica = SiO2()
    germania = GeO2()
    ge_glass = SilicaGermaniaGlass(0.036)
    f_glass = SilicaFluorinatedGlass(0.01)

    # 243-325 K and 1300-1700 nm lie inside the silica, germania and silica-germania
    # windows (silica: 30-325 K, 400-2600 nm; germania/silica-germania: 200-325 K,
    # 1300-1700 nm). Fluorinated silica is defined at 293.15-303.15 K, 400-1693.2 nm.
    for T in (243.0, 325.0)
        @test isfinite(refractive_index(silica, 1550e-9, T))
        @test isfinite(refractive_index(germania, 1550e-9, T))
        @test isfinite(refractive_index(ge_glass, 1550e-9, T))
    end

    for λ in (1300e-9, 1700e-9)
        @test isfinite(refractive_index(silica, λ, 297.15))
        @test isfinite(refractive_index(germania, λ, 297.15))
        @test isfinite(refractive_index(ge_glass, λ, 297.15))
    end

    for λ in (400e-9, 1693.2e-9), T in (293.15, 303.15)
        @test isfinite(refractive_index(f_glass, λ, T))
    end

    # Each throw steps just past the queried material's own bound.
    @test_throws ArgumentError refractive_index(silica, 1550e-9, 29.999)
    @test_throws ArgumentError refractive_index(germania, 1550e-9, 325.001)
    @test_throws ArgumentError refractive_index(ge_glass, 1550e-9, 199.999)
    @test_throws ArgumentError refractive_index(f_glass, 1550e-9, prevfloat(293.15))
    @test_throws ArgumentError refractive_index(f_glass, 1550e-9, nextfloat(303.15))

    @test_throws ArgumentError refractive_index(silica, 399.999e-9, 297.15)
    @test_throws ArgumentError refractive_index(germania, 1700.001e-9, 297.15)
    @test_throws ArgumentError refractive_index(ge_glass, 1299.999e-9, 297.15)
    @test_throws ArgumentError refractive_index(f_glass, 399.999e-9, 293.15)
    @test_throws ArgumentError refractive_index(f_glass, 1693.201e-9, 293.15)
end

@testset "Every temperature-taking property checks T_K (T-GUARDRAIL)" begin
    # A property that returns a value at an interior temperature throws ArgumentError at
    # every temperature outside its material's window, including the non-finite ones.
    # Catches a property that returns its constant at any temperature, and a material
    # added to Bifrost without a fixture here.
    fixtures = Dict{Type,MP.AbstractMaterial}(
        SiO2 => SiO2(),
        GeO2 => GeO2(),
        SilicaGermaniaGlass => SilicaGermaniaGlass(0.036),
        SilicaFluorinatedGlass => SilicaFluorinatedGlass(0.01),
    )
    concrete(T) = isabstracttype(T) ? reduce(vcat, concrete.(subtypes(T)); init = Type[]) :
                  Type[T]
    in_bifrost(T) = parentmodule(T) in (Bifrost, MP)
    @test Set(keys(fixtures)) == Set(filter(in_bifrost, concrete(MP.AbstractMaterial)))

    outcome(call) =
        try
            call()
            :value
        catch e
            e isa ArgumentError ? :argument :
            e isa UnsupportedPropertyError ? :unsupported : rethrow()
        end
    λ = 1550e-9                # inside every wavelength window, n₂'s included
    T_interior = 296.15        # inside every temperature window, the narrowest included
    properties = [(f, arity) for (f, arity) in MATERIAL_PROPERTY_API if arity > 1]
    for material in values(fixtures), (f, arity) in properties
        call_at(T_K) = () -> arity == 2 ? f(material, T_K) : f(material, λ, T_K)
        interior = outcome(call_at(T_interior))
        @test interior !== :argument
        window = runtime_range(material).T_K
        for T_K in (NaN, Inf, -Inf, 0.0, -1e300, prevfloat(window.lo), nextfloat(window.hi))
            @test outcome(call_at(T_K)) === (interior === :value ? :argument : :unsupported)
        end
    end

    # The window is closed: each edge is accepted by the materials whose properties all
    # share it.
    for material in (SiO2(), GeO2(), SilicaGermaniaGlass(0.036)), (f, arity) in properties
        window = runtime_range(material).T_K
        for T_K in (window.lo, window.hi)
            call = arity == 2 ? () -> f(material, T_K) : () -> f(material, λ, T_K)
            @test outcome(call) !== :argument
        end
    end
end

@testset "runtime_range windows" begin
    # T-GUARDRAIL: declared runtime windows carry the documented bounds. Silica carries
    # the Leviton-Frey envelope; germania and the silica-germania mix inherit the narrower
    # thermo-optic/dispersion window; fluorinated silica is held to 20–30 °C around Fleming
    # & Wood's 20 °C reference, over the wavelengths both samples share with silica.
    expected_windows = (
        (SiO2(),                       30.0,   325.0,  400e-9, 2600e-9),
        (GeO2(),                       200.0,  325.0,  1300e-9, 1700e-9),
        (SilicaGermaniaGlass(0.036),   200.0,  325.0,  1300e-9, 1700e-9),
        (SilicaFluorinatedGlass(0.01), 293.15, 303.15, 400e-9, 1693.2e-9),
    )
    for (m, T_lo, T_hi, λ_lo, λ_hi) in expected_windows
        rr = runtime_range(m)
        @test rr.T_K.lo == T_lo && rr.T_K.hi == T_hi
        @test rr.λ.lo == λ_lo && rr.λ.hi == λ_hi
    end
end

# Roster fixtures. `_RosterDeclaredGlass` makes every property decision explicitly, all of
# them unsupported. `_RosterIncompleteGlass` sits under an abstract intermediate, omits
# `runtime_range`, and types `youngs_modulus`'s `T_K`.
_roster_unsupported(name) = throw(UnsupportedPropertyError(name, "roster fixture"))

struct _RosterDeclaredGlass <: MP.AbstractMaterial end
MP.cte(::_RosterDeclaredGlass, _) = _roster_unsupported("cte")
MP.softening_temperature(::_RosterDeclaredGlass, _) =
    _roster_unsupported("softening_temperature")
MP.poisson_ratio(::_RosterDeclaredGlass, _) = _roster_unsupported("poisson_ratio")
MP.photoelastic_constants(::_RosterDeclaredGlass, _) =
    _roster_unsupported("photoelastic_constants")
MP.youngs_modulus(::_RosterDeclaredGlass, _) = _roster_unsupported("youngs_modulus")
MP.density(::_RosterDeclaredGlass, _) = _roster_unsupported("density")
MP.velocity_acoustic(::_RosterDeclaredGlass, _) = _roster_unsupported("velocity_acoustic")
MP.nonlinear_refractive_index(::_RosterDeclaredGlass, _, _) =
    _roster_unsupported("nonlinear_refractive_index")
MP.refractive_index(::_RosterDeclaredGlass, _, _) = _roster_unsupported("refractive_index")
MP.refractive_index_dω(::_RosterDeclaredGlass, _, _) =
    _roster_unsupported("refractive_index_dω")
MP.runtime_range(::_RosterDeclaredGlass) = NamedTuple()

abstract type _RosterAbstractGlass <: MP.AbstractMaterial end
struct _RosterIncompleteGlass <: _RosterAbstractGlass end
MP.cte(::_RosterIncompleteGlass, _) = 0.0
MP.softening_temperature(::_RosterIncompleteGlass, _) = 0.0
MP.poisson_ratio(::_RosterIncompleteGlass, _) = 0.0
MP.photoelastic_constants(::_RosterIncompleteGlass, _) = (0.0, 0.0)
MP.youngs_modulus(::_RosterIncompleteGlass, T_K::Float64) = 0.0
MP.density(::_RosterIncompleteGlass, _) = 0.0
MP.velocity_acoustic(::_RosterIncompleteGlass, _) = 0.0
MP.nonlinear_refractive_index(::_RosterIncompleteGlass, _, _) = 0.0
MP.refractive_index(::_RosterIncompleteGlass, _, _) = 1.0
MP.refractive_index_dω(::_RosterIncompleteGlass, _, _) = 0.0

@testset "Material property API roster" begin
    # T-GUARDRAIL: package load validates every material against MATERIAL_PROPERTY_API.
    # Catches a reinstated `runtime_range` fallback, a typed property argument slipping
    # through, and a walk that stops at an abstract intermediate.
    @test MP._validate_material_api(_RosterDeclaredGlass) === nothing
    @test_throws UnsupportedPropertyError MP.cte(_RosterDeclaredGlass(), 297.15)

    err = try
        MP._validate_material_api(_RosterIncompleteGlass)
    catch e
        e
    end
    @test err isa MaterialAPIError
    @test err.material === _RosterIncompleteGlass
    @test Set(err.missing_methods) == Set([:youngs_modulus, :runtime_range])

    @test_throws MaterialAPIError MP._validate_material_apis()
end

@testset "Spectral derivatives" begin
    λ = 1550e-9
    T = 297.15

    # Fluorinated silica is defined at 293.15-303.15 K.
    materials = (
        (SiO2(), T),
        (GeO2(), T),
        (SilicaGermaniaGlass(0.036), T),
        (SilicaFluorinatedGlass(0.01), 293.15),
    )

    for (material, T_m) in materials
        scalar = refractive_index(material, λ, T_m)
        @test isfinite(scalar)
        dω_expected = finite_difference_dω(λp -> refractive_index(material, λp, T_m), λ)
        @test refractive_index_dω(material, λ, T_m) ≈
              dω_expected rtol = TEST_GUARD_FINITE_DIFFERENCE
    end
end
