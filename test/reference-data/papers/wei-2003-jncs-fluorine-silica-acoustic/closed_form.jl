# bibkey:wei2003a. Claims, regime and tolerances:
# human-review.jl in this directory. Included by
# test/test_wei-2003-jncs-fluorine-silica-acoustic.jl and by human-review.jl; `src`
# never reads it.

using Bifrost

# Fleming & Wood's Table II places the specimens on Bifrost's composition scale.
@isdefined(FLEMING_WOOD_1983_TABLE_II) ||
    include(joinpath(@__DIR__, "..", "fleming-1983-ao-fluorine-doped-silica",
                     "closed_form.jl"))

# Four VAD silica samples, FS-1 undoped. Table 1: fluorine content (mol%, ±1.6 %, as the
# author estimated it from the index, on an unstated molar basis) and index at 633 nm
# (±0.003 %). Table 2, at 23 °C: density (±0.1 kg/m³), longitudinal and shear velocities
# (±0.3 m/s), their temperature coefficients over 20–26 °C (±0.02 m/s per K), and the
# stiffnesses c11 = ρv_L² and c44 = ρv_S² (±0.01 %).

const WEI_2003_TABLES_1_2 = (
    document = "Wei, J. Non-Cryst. Solids 321, 126 (2003), Tables 1 and 2",
    temperature_K = 296.15,                                   # "23.0 °C"
    temperature_range_K = (293.15, 299.15),                   # "20–26 °C"
    index_wavelength_m = 632.8e-9,                            # He–Ne, "633 nm"
    samples = (
        (name = "FS-1", fluorine_mol_percent = 0.0, index = 1.4589, density = 2201.5,
         velocity_longitudinal = 5945.5, velocity_shear = 3751.1,
         velocity_longitudinal_dT = 0.69, velocity_shear_dT = 0.28,
         c11 = 7.7821e10, c44 = 3.0977e10),
        (name = "FS-2", fluorine_mol_percent = 1.8, index = 1.4554, density = 2197.3,
         velocity_longitudinal = 5824.0, velocity_shear = 3665.0,
         velocity_longitudinal_dT = 0.74, velocity_shear_dT = 0.30,
         c11 = 7.4530e10, c44 = 2.9515e10),
        (name = "FS-3", fluorine_mol_percent = 3.4, index = 1.4524, density = 2193.1,
         velocity_longitudinal = 5730.2, velocity_shear = 3581.6,
         velocity_longitudinal_dT = 0.76, velocity_shear_dT = 0.31,
         c11 = 7.2011e10, c44 = 2.8133e10),
        (name = "FS-4", fluorine_mol_percent = 4.3, index = 1.4512, density = 2191.5,
         velocity_longitudinal = 5654.5, velocity_shear = 3539.5,
         velocity_longitudinal_dT = 0.85, velocity_shear_dT = 0.35,
         c11 = 7.0069e10, c44 = 2.7455e10),
    ),
)

# Derivation of `src`'s fluorinated-silica elastic properties from the tables above,
# routed independently of `src`: a closed-form root for the placement, a linear solve for
# the lines.

# Sellmeier index of Table II coefficients `coeffs` at wavelength `λ` (m).
function fleming_wood_1983_index(coeffs, λ)
    λ_um = λ * 1e6
    return sqrt(1 + sum(A * λ_um^2 / (λ_um^2 - l^2) for (A, l) in coeffs))
end

# Fluorine weight fraction whose Fleming & Wood step at `λ` is `Δn`. The step is the
# quadratic through 0, 1 and 2 wt%, b·w² + a·w; this is its root in 0–2 wt%.
function wei_2003_weight_fraction(Δn, λ)
    n₀ = fleming_wood_1983_index(FLEMING_WOOD_1983_TABLE_II.silica, λ)
    D₁ = fleming_wood_1983_index(FLEMING_WOOD_1983_TABLE_II.w1, λ) - n₀
    D₂ = fleming_wood_1983_index(FLEMING_WOOD_1983_TABLE_II.w2, λ) - n₀
    w₁, w₂ = 0.01, 0.02
    a = (D₁ * w₂ / w₁ - D₂ * w₁ / w₂) / (w₂ - w₁)
    b = (D₂ / w₂ - D₁ / w₁) / (w₂ - w₁)
    return 2Δn / (a - sqrt(a^2 + 4b * Δn))
end

# Each specimen's fluorine molar fraction on Bifrost's scale.
const WEI_2003_MOLAR_FRACTION = let s = WEI_2003_TABLES_1_2.samples
    map(s) do sample
        Δn = sample.index - s[1].index
        fluorine_fraction_weight_to_molar(
            wei_2003_weight_fraction(Δn, WEI_2003_TABLES_1_2.index_wavelength_m))
    end
end

# Least-squares line `(intercept, slope)` of the specimens' `field` against the placed
# molar fraction.
function wei_2003_line(field)
    x = collect(WEI_2003_MOLAR_FRACTION)
    y = [getfield(sample, field) for sample in WEI_2003_TABLES_1_2.samples]
    return Tuple([ones(length(x)) x] \ y)
end

# Isotropic Poisson ratio and Young's modulus from density and velocities.
function wei_2003_elastic(ρ, v_L, v_S)
    ν = (v_L^2 - 2v_S^2) / (2(v_L^2 - v_S^2))
    return (; ρ, v_L, E = 2ρ * v_S^2 * (1 + ν), ν)
end

# Density, longitudinal velocity, Young's modulus and Poisson ratio from the lines at
# molar fraction `x_f` and temperature `T_K`.
function wei_2003_line_elastic(x_f, T_K)
    at(field) = ((c, m) -> c + m * x_f)(wei_2003_line(field)...)
    ΔT = T_K - WEI_2003_TABLES_1_2.temperature_K
    return wei_2003_elastic(at(:density),
        at(:velocity_longitudinal) + at(:velocity_longitudinal_dT) * ΔT,
        at(:velocity_shear) + at(:velocity_shear_dT) * ΔT)
end

# The values Bifrost should return: each SiO2 constant times its ratio to the undoped
# line at 23 °C.
function wei_2003_expected(x_f, T_K)
    r = map(/, wei_2003_line_elastic(x_f, T_K),
            wei_2003_line_elastic(0.0, WEI_2003_TABLES_1_2.temperature_K))
    return (density = density(SiO2(), T_K) * r.ρ,
            velocity_acoustic = velocity_acoustic(SiO2(), T_K) * r.v_L,
            youngs_modulus = youngs_modulus(SiO2(), T_K) * r.E,
            poisson_ratio = poisson_ratio(SiO2(), T_K) * r.ν)
end
