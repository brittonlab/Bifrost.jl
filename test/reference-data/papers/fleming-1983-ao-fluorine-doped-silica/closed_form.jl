# bibkey:fleming1983a.
# Claims, regime and tolerances: human-review.jl in this directory. Included by
# test/test_fleming-1983-ao-fluorine-doped-silica.jl and by human-review.jl; `src`
# never reads it.

using Bifrost

# Table I: measured refractive index of bulk silica doped with 1 and 2 wt% fluorine, and
# of the authors' silica reference, corrected to 20 °C. Each entry has a standard
# deviation of 3.5e-5 (§II). Rows are kept only where the doped sample and the silica
# reference were both measured; a blank in the printed table is a dropped row here.

const FLEMING_WOOD_1983_TABLE_I = (
    document = "Fleming & Wood, Appl. Opt. 22, 3102 (1983), Table I",
    temperature_K = 293.15,                                   # "corrected to 20°C"
    index_sigma = 3.5e-5,
    # Fluorine weight fraction, wavelength (m), n of the doped glass, n of the silica.
    w1 = (
        weight_fraction = 0.01,
        rows = (
            (365.015e-9, 1.46941, 1.47486),
            (404.656e-9, 1.46458, 1.46994),
            (435.835e-9, 1.46174, 1.46701),
            (479.991e-9, 1.45855, 1.46382),
            (508.582e-9, 1.45694, 1.46218),
            (546.074e-9, 1.45521, 1.46040),
            (578.012e-9, 1.45395, 1.45913),
            (587.561e-9, 1.45363, 1.45878),
            (589.262e-9, 1.45357, 1.45872),
            (643.847e-9, 1.45187, 1.45702),
            (852.110e-9, 1.44767, 1.45279),
            (894.350e-9, 1.44704, 1.45216),
            (1013.98e-9, 1.44555, 1.45056),
            (1082.97e-9, 1.44470, 1.44973),
            (1128.66e-9, 1.44420, 1.44919),
            (1362.2e-9, 1.44158, 1.44653),
            (1469.5e-9, 1.44029, 1.44530),
            (1529.52e-9, 1.43973, 1.44459),
            (1693.2e-9, 1.43761, 1.44258),
            (1970.0e-9, 1.43400, 1.43884),
            (2325.3e-9, 1.42852, 1.43325),
        ),
    ),
    w2 = (
        weight_fraction = 0.02,
        rows = (
            (365.015e-9, 1.46485, 1.47486),
            (404.656e-9, 1.46009, 1.46994),
            (435.835e-9, 1.45726, 1.46701),
            (479.991e-9, 1.45414, 1.46382),
            (508.582e-9, 1.45257, 1.46218),
            (546.074e-9, 1.45083, 1.46040),
            (578.012e-9, 1.44962, 1.45913),
            (587.561e-9, 1.44924, 1.45878),
            (589.262e-9, 1.44916, 1.45872),
            (852.110e-9, 1.44344, 1.45279),
            (894.350e-9, 1.44282, 1.45216),
            (1013.98e-9, 1.44132, 1.45056),
            (1082.97e-9, 1.44050, 1.44973),
            (1128.66e-9, 1.43999, 1.44919),
            (1362.2e-9, 1.43743, 1.44653),
            (1693.2e-9, 1.43344, 1.44258),
        ),
    ),
)

# Table II: three-term Sellmeier fits to Table I, n² − 1 = Σ Aᵢλ²/(λ² − lᵢ²) with λ and lᵢ
# in µm, as (Aᵢ, lᵢ) pairs. The silica row is the authors' quenched reference (their
# Ref. 9).
const FLEMING_WOOD_1983_TABLE_II = (
    document = "Fleming & Wood, Appl. Opt. 22, 3102 (1983), Table II",
    w1 = ((0.69325, 0.06724), (0.39720, 0.11714), (0.86008, 9.7761)),
    w2 = ((0.67744, 0.06135), (0.40101, 0.12030), (0.87193, 9.8563)),
    silica = ((0.69681, 0.06853), (0.40817, 0.11612), (0.89493, 9.9140)),
)

# Bifrost's fluorinated-silica wavelength window, 400–1693.2 nm.
const FLEMING_WOOD_1983_WINDOW = runtime_range(SilicaFluorinatedGlass(0.0)).λ

# Table I's measured index step n_doped − n_SiO₂ as (λ, Δn) pairs, rows inside the window.
fleming_wood_1983_measured_step(table) =
    [(λ, n_doped - n_silica) for (λ, n_doped, n_silica) in table.rows
     if FLEMING_WOOD_1983_WINDOW.lo ≤ λ ≤ FLEMING_WOOD_1983_WINDOW.hi]

# Bifrost's index step at fluorine weight fraction `w` and wavelength `λ` (m): the doped
# index less SiO2's at 20 °C. Neither the temperature nor the SiO2 base enters it.
function fleming_wood_1983_bifrost_step(w, λ)
    T_K = FLEMING_WOOD_1983_TABLE_I.temperature_K
    glass = SilicaFluorinatedGlass(fluorine_fraction_weight_to_molar(w))
    return refractive_index(glass, λ, T_K) - refractive_index(SiO2(), λ, T_K)
end

# 3σ of a measured step, the difference of two entries each of standard deviation σ.
const FLEMING_WOOD_1983_STEP_TOLERANCE = 3 * sqrt(2) * FLEMING_WOOD_1983_TABLE_I.index_sigma
