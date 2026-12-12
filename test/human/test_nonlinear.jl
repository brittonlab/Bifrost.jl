### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 228b2eb9-384a-44cf-8599-702e8b2cb785
begin
    import Pkg
    Pkg.activate(@__DIR__)
    Pkg.instantiate()
    using Plots, Printf, Statistics
    gr()
    default(size=(760, 460), titlefontsize=12, guidefontsize=11, tickfontsize=9,
            legendfontsize=9, margin=5Plots.mm)

    using Bifrost
end

# ╔═╡ 97806dde-4e76-4b43-84d7-c5ccaf78fd1a
Markdown.parse(raw"""
# `test_nonlinear` — visual validation of Raman + Brillouin

## Contents

| Test | Description |
| --- | --- |
| [1. Raman gain spectrum vs Agrawal](#20f50c9a-f315-430b-ab9d-741e781b4866) | Displays Bifrost's three Raman response-model shapes alongside cited fused-silica frequency features. |
| [2. Raman quantum-channel counts vs Ferreira da Silva](#40a95104-504a-4526-978c-53fc7728a527) | Sweeps the pump wavelength to compare modelled Stokes and anti-Stokes quantum-channel counts with Fig. 2 of Ferreira da Silva et al. (2014). |
| [3. Brillouin gain profile vs literature](#1fab543b-7d0d-4793-9828-b6f6ce9d03ff) | Places Bifrost's backward-SBS profile and parameters alongside SMF-28/fused-silica reference values. |
| [4. Raman peak consistency table](#3acb4492-42ec-423d-acb6-afc297fe9723) | Checks agreement among Bifrost's Raman response models and places material gain beside a literature estimate. |
| [5. Brillouin threshold vs fiber length](#35e6ad5c-9425-493d-8b96-a540d7c4392a) | Computes the Smith estimate. |
| [6. Brillouin shift vs GeO₂ doping](#941ecf6c-3b4f-4ab2-97a7-36a6e018c4da) | Compares Bifrost's guided-acoustic-mode doping slope with the published Niklès, Thévenaz & Robert (1997) coefficient. |

**Reading the comparisons.** Unless marked as literature or experiment, a
number or curve is produced by Bifrost. The cited values are external
reference points used to assess a stated aspect of that model; they are not
automatically independent validation data.

""")

# ╔═╡ de1b6f3e-5310-4b4a-a0e2-8121c8ee3bf0
begin
    # A reference SMF-28 fiber used throughout this notebook. `SMF28()` is the
    # preset cross section that the nonlinear layer's own test suite
    # (test/test_nonlinear.jl) also builds on.
    const XS_SMF = SMF28()

    const Λ_REF_M = 1550e-9
    const T_REF_K = 297.15
    const F_REF_HZ = u.c / Λ_REF_M
    const A_EFF = mode_area_eff(XS_SMF, Λ_REF_M, T_REF_K)

    # nl_gain/nl_intensity derive the fibre nonlinear coefficient γ internally
    # from the cross section; this mirrors that formula with public accessors
    # purely to display it below (γ itself is never passed to the API).
    const γ_SMF = (2π / Λ_REF_M) *
                  core_kerr_coefficient(XS_SMF, Λ_REF_M, T_REF_K) / A_EFF

    # A minimal 1 m Fiber wrapping XS_SMF, for the fibre-level (nl_intensity /
    # threshold) calls below — the propagation length in those calls comes from
    # their own `s` argument, not from this path.
    const FIB_SMF = let
        pb = PathBuilder(); straight!(pb; length = 1.0)
        Fiber(pb; cross_section = XS_SMF, T_ref_K = T_REF_K)
    end

    core_ge_mol_pct = 100 * XS_SMF.core_material.x_ge
    core_diameter_um = XS_SMF.core_diameter_m * 1e6
    (; core_Ge_mol_percent=core_ge_mol_pct, core_diameter_um,
       gamma_per_W_m=γ_SMF, effective_area_um2=A_EFF*1e12)
end

# ╔═╡ 20f50c9a-f315-430b-ab9d-741e781b4866
Markdown.parse(raw"""
## 1. Raman gain spectrum vs Agrawal NLFO Ch. 8

Agrawal's textbook reports for fused silica:
- Primary Raman peak at **13.2 THz** (Stokes shift)
- Secondary shoulder at **~15.2 THz**, ≈ 90 % of peak amplitude
- Material gain coefficient at peak: `g_R_material ≈ 1 × 10⁻¹³ m/W` at λ_p = 1 μm,
  scaling as 1/λ_p (so ≈ 6.5 × 10⁻¹⁴ m/W at 1.55 μm).

**Comparison premise.** The curves below are Bifrost response-model outputs.
The textbook values provide qualitative frequency and material-gain context;
this section does not overlay a measured Raman spectrum or establish a
point-by-point experimental validation.

**Two flavours of Raman gain to keep straight (per Agrawal §8.1 / §8.3):**

- `nl_gain(:raman, cs, f, Δf, dir; model=...)` — **fibre/modal gain**, units
  **W⁻¹m⁻¹**. `Δf` is the Stokes offset from the pump in **Hz** (the textbook
  angular `Ω = 2π·Δf` is handled internally); `f` is the pump optical
  frequency in Hz. `γ` is derived from the cross section, so there is
  nothing to pass for it.
- `g_R_material(Δf) = A_eff · nl_gain(:raman, ...)` — **material/bulk gain**,
  units **m/W**. Recovered by multiplying the fibre-gain output by `A_eff`.

**Response-model provenance.** The `:tabulated` implementation identifies its
50-point measured spectrum with Lin & Agrawal. Its embedded response table
contains the exact raw points `(13.2 THz, 1.0)` and `(15.2 THz, 0.900)`; the
quantitative check below therefore checks that implementation's tabulated
shape. This repository does not establish Lin–Agrawal as a general Raman
benchmark; Hollenbeck–Cantrell also models the 15.2 THz shoulder.

- Blow & Wood (1989), doi:10.1109/3.40655 (`:bw`).
- Lin & Agrawal (2006), doi:10.1364/OL.31.003086 (`:tabulated`).
- Hollenbeck & Cantrell (2002), doi:10.1364/JOSAB.19.002886 (`:hc`).

The plot below sweeps `Δf` for all three response models (`:bw`, `:hc`,
`:tabulated`) via the vectorized `nl_gain(:raman, cs, f, Δf::AbstractVector,
dir; model=...)` form, which returns a `NonlinearGainSpectrum` with a
`Plots.jl` recipe (so `plot`/`plot!` need no manual axis labelling); the
consistency table further down reports both flavours side-by-side so the
m/W value can be compared against Agrawal's ~10⁻¹³.
""")

# ╔═╡ 788202a2-ac61-4fae-a87b-8a805245b052
begin
    freq_THz = collect(0.1:0.05:30)
    Δf_hz    = freq_THz .* 1e12   # Stokes offset from the pump, Hz

    models = [(:bw, "Blow-Wood", :firebrick),
              (:hc, "Hollenbeck-Cantrell", :seagreen),
              (:tabulated, "Lin & Agrawal tab.", :dodgerblue)]

    # Single plot: Raman fibre gain spectrum, one NonlinearGainSpectrum per model.
    raman_spectrum_plot = plot(size=(780, 470), legend=:topright,
               bottom_margin=8Plots.mm, left_margin=5Plots.mm,
               title="Raman gain spectrum — vs literature shape")
    specs = Dict{Symbol,Any}()
    for (m, lbl, c) in models
        spec = nl_gain(:raman, XS_SMF, F_REF_HZ, Δf_hz, :forward; model=m)
        specs[m] = spec
        plot!(raman_spectrum_plot, spec; label=lbl, lw=2, color=c)
    end
    vline!(raman_spectrum_plot, [13.2], ls=:dash, lc=:gray, label="13.2 THz peak (expected)")
    vline!(raman_spectrum_plot, [15.2], ls=:dot,  lc=:gray, label="15.2 THz shoulder (expected)")


    # ── Shoulder detector ──────────────────────────────────────────────────────
    # Walks the spectrum past the global peak looking for a local maximum of the
    # modal gain (a true secondary feature). Falls back to a "rate-of-descent
    # minimum" if no local max is present (catches soft shoulders that don't rise
    # above the Lorentzian tail). Returns (NaN, NaN) if neither feature exists —
    # that's the Blow-Wood case, which is intentionally shoulder-less.
    function find_shoulder(freq_THz, g; min_after_peak_THz=0.5, max_search_THz=20.0)
        i_peak = argmax(g)
        df     = freq_THz[2] - freq_THz[1]
        i_lo   = i_peak + max(1, Int(round(min_after_peak_THz / df)))
        i_hi   = min(length(g) - 1, Int(round(max_search_THz / df)))

        # First derivative (central differences)
        dg = similar(g)
        dg[1]   = (g[2] - g[1]) / df
        dg[end] = (g[end] - g[end-1]) / df
        for i in 2:(length(g) - 1)
            dg[i] = (g[i+1] - g[i-1]) / (2 * df)
        end

        # Try 1: true local maximum of g (e.g. tabulated has one at 15.2 THz exactly)
        for i in (i_lo + 1):(i_hi - 1)
            if g[i-1] < g[i] && g[i] > g[i+1]
                return (freq_THz[i], g[i], :local_max)
            end
        end

        # Try 2: local maximum of dg/df past the peak (soft shoulder — descent
        # slows down locally). dg is negative on the descending side; "local max"
        # of dg means least-steep descent.
        for i in (i_lo + 1):(i_hi - 1)
            if dg[i-1] < dg[i] && dg[i] > dg[i+1] && dg[i] < 0
                return (freq_THz[i], g[i], :inflection)
            end
        end

        return (NaN, NaN, :none)
    end

    # ── Quantitative shape check ───────────────────────────────────────────────
    # `:tabulated` raw points are (13.2 THz, 1.0) and (15.2 THz, 0.900);
    # attributed in src/nonlinear/raman.jl to Lin & Agrawal (2006),
    # doi:10.1364/OL.31.003086. This is a tabulated-model shape check, not an
    # independently established general benchmark.
    const EXPECTED_PEAK_THZ       = 13.2
    const EXPECTED_SHOULDER_THZ   = 15.2
    const EXPECTED_SHOULDER_RATIO = 0.90

    rows = map(models) do (model, name, _)
        spectrum = specs[model]
        gain = spectrum.gain
        frequencies = spectrum.offset_Hz ./ 1e12
        peak = argmax(gain)
        value(f, target) = @sprintf("%.3f (%.1f%%)", f, 100 * abs(f/target - 1))
        shoulder, g_sh, mode = find_shoulder(frequencies, gain)
        location = isnan(shoulder) ? "—" : value(shoulder, EXPECTED_SHOULDER_THZ)
        ratio = isnan(shoulder) ? "—" : value(g_sh/gain[peak], EXPECTED_SHOULDER_RATIO)
        "| $name | $(value(frequencies[peak],EXPECTED_PEAK_THZ)) | $location | $ratio | $mode |"
    end
    Markdown.parse(join(["| Model | Peak (THz) | Shoulder (THz) | Shoulder/peak | Detection |",
        "|---|---:|---:|---:|---|", rows..., "",
        "Parentheses give absolute percentage differences from the tabulated targets."], "\n"))
end

# ╔═╡ 8d6cf2cb-61fe-48bd-80ca-f0ce10264bfb
raman_spectrum_plot

# ╔═╡ 40a95104-504a-4526-978c-53fc7728a527
Markdown.parse(raw"""
## 2. Raman quantum-channel counts vs Ferreira da Silva (2014)

This section compares the modelled Raman quantum-channel counts with the
particular experimental data reported in Fig. 2 of Ferreira da Silva et al.,
arXiv:1410.0656.

**Setup:** SMF-28, L = 7.5 km, P_pump = 1 mW, BW = 50 GHz, η = 15 %, τ = 2.5 ns,
α = 0.2 dB/km, T = 300 K, λ_quantum = 1546.12 nm. Counter-propagating geometry
(`dir = :back`). Pump swept across the C+L band.

Unlike the old ad hoc model this replaces, `γ` is **not** a free parameter
here — `nl_intensity` derives it from `XS_SMF` at each pump wavelength, and
the channel is specified directly as a `(Δf_lo, Δf_hi)` frequency-offset
window in Hz (`channel` keyword), with no wavelength ↔ frequency bandwidth
conversion needed. Stokes vs. anti-Stokes falls out automatically from the
sign of `Δf = f_pump - f_quantum`; there is no separate `sideband` keyword.

The core Kerr index `n₂` (and hence `γ`) is only modelled to 1600 nm (Milam
1998, Fig. 1 — see `SILICA_N2_VALIDITY` in `src/material/silica.jl`),
narrower than da Silva's swept range, which runs to 1638.9 nm on the
anti-Stokes side. Model curves are clipped at 1599 nm; the experimental
scatter is still plotted over its full published range.
""")

# ╔═╡ 72887152-b4da-4eec-b66d-ee93106c34fe
begin
    # WebPlotDigitizer data from Fig. 2 of arXiv:1410.0656 (y-axis ×10⁻²)
    const DASILVA_DATA = [
        1474.804 4.308; 1478.917 4.561; 1476.752 3.968; 1480.866 3.818;
        1482.815 3.842; 1485.196 3.842; 1486.928 3.392; 1488.877 3.258;
        1490.825 3.163; 1492.774 3.068; 1494.939 2.879; 1496.888 2.642;
        1499.053 3.013; 1500.785 2.642; 1502.950 2.918; 1504.899 2.666;
        1507.064 2.926; 1509.012 3.029; 1510.961 2.689; 1513.126 3.163;
        1514.858 2.950; 1516.806 3.226; 1518.972 3.518; 1520.920 3.368;
        1522.869 3.542; 1524.817 3.716; 1526.982 3.771; 1528.931 3.613;
        1530.880 3.866; 1532.828 4.024; 1534.993 3.858; 1536.942 3.195;
        1539.107 2.476; 1541.055 1.813; 1543.004 1.111; 1544.087 0.897;
        1544.953 1.142; 1546.901 1.150; 1548.200 1.079; 1549.066 0.929;
        1551.015 1.568; 1552.963 2.066; 1554.912 2.887; 1556.861 2.824;
        1559.026 2.982; 1560.974 3.132; 1563.139 2.879; 1565.304 2.879;
        1567.037 2.745; 1568.769 2.713; 1571.150 2.366; 1572.882 2.216;
        1575.047 1.987; 1577.212 1.947; 1579.161 1.592; 1581.110 1.687;
        1583.491 1.679; 1585.007 1.237; 1586.955 1.032; 1589.120 1.197;
        1591.069 1.047; 1593.234 1.205; 1594.966 1.197; 1597.131 1.047;
        1598.863 1.095; 1601.245 1.055; 1602.977 1.189; 1604.926 0.826;
        1606.874 0.739; 1609.039 1.118; 1611.204 1.134; 1612.936 1.126;
        1614.885 0.897; 1617.050 0.945; 1618.999 0.913; 1621.164 0.961;
        1623.329 0.929; 1625.061 1.047; 1627.009 1.095; 1628.742 0.945;
        1631.123 0.945; 1633.072 0.842; 1635.020 1.071; 1636.969 0.795;
        1638.917 0.668
    ]
    paper_wl  = DASILVA_DATA[:,1]                  # nm
    paper_cnt = DASILVA_DATA[:,2] .* 1e-2          # counts/trigger

    # da Silva experimental constants — γ is not among them any more (see above).
    const LAMBDA_Q_M = 1546.12e-9
    const F_Q_HZ     = u.c / LAMBDA_Q_M
    const ALPHA_DSV  = 0.2 * log(10) / (10 * 1e3)  # 1/m, from 0.2 dB/km
    const ETA_DSV    = 0.15
    const TAU_DSV    = 2.5e-9
    const BW_DSV_HZ  = 50e9                        # channel bandwidth, Hz
    const L_DSV      = 7.5e3
    const T_DSV_K    = 300.0
    const MAX_MODEL_LAMBDA_NM = 1599.0             # n2 Kerr-index validity cutoff

    function da_silva_counts(λ_pump_nm, model)
        λ_pump_m = λ_pump_nm * 1e-9
        f_pump   = u.c / λ_pump_m
        Δf       = f_pump - F_Q_HZ                  # Stokes (>0) when λ_pump < λ_q
        Aeff_p   = mode_area_eff(XS_SMF, λ_pump_m, T_DSV_K)
        I_pump   = 1e-3 / Aeff_p                     # 1 mW pump intensity

        # nl_intensity's band-integrated dBc value is 10*log10(S_noise/P_pump); undo
        # that to get the noise power, then the photon flux at the fixed channel
        # frequency, then counts/trigger via the detector's τ and η.
        chdBc = nl_intensity(:raman, FIB_SMF, f_pump, Δf, :back, L_DSV, I_pump;
                             T_K = T_DSV_K, model = model, α = ALPHA_DSV,
                             channel = (Δf - BW_DSV_HZ/2, Δf + BW_DSV_HZ/2))
        ratio       = 10.0^(chdBc / 10)
        P_noise     = 1e-3 * ratio
        photon_rate = P_noise / (u.ħ * 2π * F_Q_HZ)  # signal always sits at f_quantum
        return photon_rate * TAU_DSV * ETA_DSV
    end

    # Compute counts for each model at every paper wavelength (skip ±0.5 nm near
    # λ_q, and skip pump wavelengths past the Kerr-index validity cutoff).
    gap      = abs.(paper_wl .- LAMBDA_Q_M*1e9) .< 0.5
    in_range = paper_wl .<= MAX_MODEL_LAMBDA_NM
    results = Dict{Symbol, Vector{Float64}}()
    for (m, _, _) in models
        cnts = Float64[]
        for (i, λnm) in enumerate(paper_wl)
            push!(cnts, (gap[i] || !in_range[i]) ? NaN : da_silva_counts(λnm, m))
        end
        results[m] = cnts
    end

    raman_counts_plot = plot(xlabel="Pump wavelength (nm)",
               ylabel="Counts per trigger (×10⁻²)",
               title="Raman counts vs da Silva 2014 Fig. 2  (L=7.5 km, BW=50 GHz)",
               size=(800, 520), legend=:topright,
               bottom_margin=10Plots.mm, left_margin=10Plots.mm,
               top_margin=10Plots.mm, right_margin=10Plots.mm)
    for (m, lbl, c) in models
        plot!(raman_counts_plot, paper_wl, results[m] ./ 1e-2, label=lbl, lw=1.8, color=c)
    end
    scatter!(raman_counts_plot, paper_wl, paper_cnt ./ 1e-2,
             label="da Silva 2014 (Fig. 2)", color=:black, marker=:square, ms=4)
    vline!(raman_counts_plot, [LAMBDA_Q_M*1e9], ls=:dot, lc=:gray, label="λ_q = 1546.12 nm")
    vline!(raman_counts_plot, [MAX_MODEL_LAMBDA_NM], ls=:dashdot, lc=:orange,
           label="model cutoff: n₂ valid to 1600 nm")
    raman_counts_plot
end

# ╔═╡ 1fab543b-7d0d-4793-9828-b6f6ce9d03ff
Markdown.parse(raw"""
## 3. Brillouin gain profile vs literature

**Comparison premise.** This is not a point-by-point comparison with one
experimental gain-spectrum dataset. It compares the Brillouin quantities
generated by Bifrost's material and guided-acoustic-mode models with published
SMF-28/fused-silica reference values, principally the Kobyakov, Sauer &
Chowdhury (2010) review.

Only backward SBS is modelled (`nl_gain(:brillouin, cs, f, Δf, :back)`),
peaked at the Bragg shift from `brillouin_freq_shift(cs, λ, T)` — a
self-consistent solve of the guided L01 acoustic mode
(`src/fiber-cross-section/step-index.jl`), not a fixed doping-scaling
formula.

Literature reference values for SMF-28 at 1550 nm:
- Brillouin shift `ν_B ≈ 10.8–11.2 GHz` (commonly cited room-temperature
  value ≈ 10.8 GHz; Kobyakov, Sauer & Chowdhury, *Adv. Opt. Photon.* **2**, 1
  (2010), doi:10.1364/AOP.2.000001)
- FWHM linewidth `Δν_B ≈ 25 MHz` for SMF-28-range doping (Kobyakov 2010)

Bifrost calculates the bulk peak from material refractive index, photoelastic
coefficient, density, sound speed, and gain linewidth (Cavillon et al., Eq. (1),
doi:10.1109/JLT.2015.2508452). The default FWHM is 25 MHz; supplying
`linewidth_Hz=28e6` to `nl_gain` uses a measured 28 MHz FWHM for both peak
strength and spectral width. Optical–acoustic overlap and polarization evolution
remain outside this scalar gain calculation, so absolute gain needs independent
experimental validation.

""")

# ╔═╡ e4f2deef-0cf7-4926-9a05-e172c40c599f
begin
    νB  = brillouin_freq_shift(XS_SMF, Λ_REF_M, T_REF_K)
    ΔνB = brillouin_linewidth(XS_SMF.core_material, T_REF_K)
    gpk = brillouin_gain_peak(XS_SMF.core_material, Λ_REF_M, T_REF_K)

    Δf_offset = collect(range(-150e6, 150e6; length=2048))  # ±6 linewidths around ν_B
    Δf_hz_b   = νB .+ Δf_offset

    spec_b = nl_gain(:brillouin, XS_SMF, F_REF_HZ, Δf_hz_b, :back; T_K=T_REF_K)

    brillouin_spectrum_plot = plot(spec_b; lw=2, color=:dodgerblue,
               title=@sprintf("Brillouin gain — SMF-28  (νB = %.3f GHz, ΔνB = %.0f MHz)",
                               νB/1e9, ΔνB/1e6))
    vline!(brillouin_spectrum_plot, [νB/1e9], ls=:dash, lc=:firebrick, label="ν_B (model)")
    vspan!(brillouin_spectrum_plot, [10.8, 11.2], color=:orange, alpha=0.15, label="Lit. ν_B band (Kobyakov 2010)")


    gpk_modal = nl_gain(:brillouin, XS_SMF, F_REF_HZ, νB, :back; T_K=T_REF_K)
    (; shift_GHz=νB/1e9, linewidth_MHz=ΔνB/1e6, material_gain_m_per_W=gpk,
       modal_gain_per_W_km=gpk_modal*1e3)
end

# ╔═╡ e7fd860d-480c-4f03-b3d7-0e724aafda29
brillouin_spectrum_plot

# ╔═╡ 3acb4492-42ec-423d-acb6-afc297fe9723
Markdown.parse(raw"""
## 4. Consistency Table A — Raman peak `nl_gain` fibre / material gain across models

Internal consistency check: all three models should agree at the 13.2 THz peak
to within ~20 % — the same bound `test/test_nonlinear.jl` enforces via
`maximum(gs)/minimum(gs) < 1.2`. Larger disagreement would indicate a
normalisation bug. Both flavours are shown — the material-gain column (m/W)
can be placed beside Agrawal's `g_R_material ≈ 6.5 × 10⁻¹⁴ m/W` literature
estimate at 1.55 μm; it is not an independent validation of the response
shapes.
""")

# ╔═╡ 28a3991e-b2d4-44a7-8360-fcf297335f67
let
    gains = [nl_gain(:raman, XS_SMF, F_REF_HZ, 13.2e12, :forward; model=m)
             for (m, _, _) in models]
    rows = [@sprintf("| %s | %.4e | %.4e |", label, g, A_EFF*g)
            for ((_, label, _), g) in zip(models, gains)]
    spread = (maximum(gains)-minimum(gains))/mean(gains)
    Markdown.parse(join(["| Model | Fiber (W⁻¹ m⁻¹) | Material (m/W) |",
        "|---|---:|---:|", rows..., "",
        @sprintf("Relative spread **%.1f%%** (comparison criterion <20%%).",100spread)], "\n"))
end

# ╔═╡ 35e6ad5c-9425-493d-8b96-a540d7c4392a
Markdown.parse(raw"""
## 5. Brillouin threshold vs fiber length

For a narrowband pump, `brillouin_threshold` estimates the launched power that gives
the conventional peak stimulated gain exponent of 21. With peak modal gain $g_{\rm peak}$
and pump power attenuation $\alpha_p$, the estimate is

$$
P_{\rm th} \simeq \frac{21}{g_{\rm peak} L_p}, \qquad
L_p = \int_0^L e^{-\alpha_p z}\,dz.
$$

As the fiber grows longer, pump attenuation limits the extra gain, and the estimated
threshold approaches a constant. The table uses the SMF-28 preset at 1550 nm.
[Smith (1972), doi:10.1364/AO.11.002489](https://doi.org/10.1364/AO.11.002489)
""")

# ╔═╡ 8c771451-7fad-4412-8903-e250343b2aed
let
    rows = map((10,25,50,100)) do km
        @sprintf("| %d | %.2f |",km,1e3*brillouin_threshold(FIB_SMF,F_REF_HZ,km*1e3))
    end
    Markdown.parse(join(["| Length (km) | Smith P_th (mW) |","|---:|---:|", rows...], "\n"))
end

# ╔═╡ 941ecf6c-3b4f-4ab2-97a7-36a6e018c4da
Markdown.parse(raw"""
## 6. Brillouin shift vs GeO₂ doping (Niklès 1997)

**Comparison premise.** In this section, Bifrost computes the change in
Brillouin frequency shift with GeO₂ concentration for its supported
silica-germania cross sections, then compares the resulting slope with the
coefficient reported by Niklès, Thévenaz & Robert (1997).

Niklès, Thévenaz & Robert, *J. Lightwave Technol.* **15**, 1842 (1997),
doi:10.1109/50.633570, report a GeO₂-doping coefficient for the Brillouin
frequency shift of **−107 MHz per mol% GeO₂** at 1550 nm (and +356 MHz/mol%
for fluorine co-doping).

`brillouin_freq_shift(cs, λ, T)` derives its doping trend from
`velocity_acoustic(::SilicaGermaniaGlass, T)`'s linear low-doping law
(`GEO2_VELOCITY_ACOUSTIC_DOPING_SLOPE`, calibrated from the Kobyakov Eq. 34
doping law), not a direct fit to the Niklès coefficient. So the comparison
below compares that model prediction with an external published coefficient

`SilicaGermaniaGlass` only supports ≤ 5 mol% GeO₂ (`GERMANIA_FRACTION_RANGE`),
so this reproduces the doping *slope* over the supported range rather than
absolute values at Niklès's specific fibre points: a pure-SiO₂ core cannot be
built here (zero index contrast against a pure-silica cladding leaves no
guided mode), and the 7.5 mol% dispersion-shifted-fibre point in that paper
is above the supported doping range. The plot anchors both slopes at Bifrost's
SMF-28 composition, so it visualizes the slope comparison only; it does not
supply an absolute-frequency comparison to the Niklès measurements.
""")

# ╔═╡ 80be123b-c29b-4a20-9a20-4a9cad7a5fd3
begin
    xs_ge = collect(0.005:0.005:0.05)   # supported range: (0, 0.05] mol fraction
    νs_doping = Float64[]
    for x in xs_ge
        cs_x = StepIndexCrossSection(SilicaGermaniaGlass(x), SilicaGermaniaGlass(0.0),
                                    8.2e-6, 125e-6)
        push!(νs_doping, brillouin_freq_shift(cs_x, Λ_REF_M, T_REF_K))
    end

    # Linear fit ν_B(x) = a + b·x, reported as MHz per mol% GeO2.
    xbar, ybar = mean(xs_ge), mean(νs_doping)
    slope_hz_per_frac = sum((xs_ge .- xbar) .* (νs_doping .- ybar)) / sum((xs_ge .- xbar).^2)
    slope_mhz_per_mol_pct = slope_hz_per_frac / 1e6 / 100

    const NIKLES_SLOPE_MHZ_PER_MOL_PCT = -107.0

    # Compare slopes about the SMF-28 composition; Niklès supplies a coefficient,
    # not an absolute ν_B datum for every concentration in this supported range.
    x_ref_ge = XS_SMF.core_material.x_ge
    ν_ref = brillouin_freq_shift(XS_SMF, Λ_REF_M, T_REF_K)
    x_ge_mol_pct = 100 .* xs_ge
    Δν_model_mhz = (νs_doping .- ν_ref) ./ 1e6
    Δν_nikles_mhz = NIKLES_SLOPE_MHZ_PER_MOL_PCT .* 100 .* (xs_ge .- x_ref_ge)

    doping_slope_plot = plot(x_ge_mol_pct, Δν_model_mhz; marker=:circle, lw=2,
               label="Bifrost model", xlabel="GeO₂ concentration (mol %)",
               ylabel="Δν_B from SMF-28 reference (MHz)",
               title="Brillouin-shift doping slope at 1550 nm")
    plot!(doping_slope_plot, x_ge_mol_pct, Δν_nikles_mhz; ls=:dash, lw=2,
          label="Niklès 1997 slope, anchored at SMF-28")
    vline!(doping_slope_plot, [100 * x_ref_ge]; ls=:dot, lc=:gray,
           label="SMF-28 reference composition")


    (; model_MHz_per_mol_percent=slope_mhz_per_mol_pct,
       reference_MHz_per_mol_percent=NIKLES_SLOPE_MHZ_PER_MOL_PCT,
       relative_difference_percent=100*(slope_mhz_per_mol_pct/NIKLES_SLOPE_MHZ_PER_MOL_PCT-1))
end

# ╔═╡ 01cb23ab-e200-4db7-95b0-850b4c8ae0ca
doping_slope_plot

# ╔═╡ Cell order:
# ╟─97806dde-4e76-4b43-84d7-c5ccaf78fd1a
# ╠═228b2eb9-384a-44cf-8599-702e8b2cb785
# ╠═de1b6f3e-5310-4b4a-a0e2-8121c8ee3bf0
# ╟─20f50c9a-f315-430b-ab9d-741e781b4866
# ╠═788202a2-ac61-4fae-a87b-8a805245b052
# ╠═8d6cf2cb-61fe-48bd-80ca-f0ce10264bfb
# ╟─40a95104-504a-4526-978c-53fc7728a527
# ╠═72887152-b4da-4eec-b66d-ee93106c34fe
# ╟─1fab543b-7d0d-4793-9828-b6f6ce9d03ff
# ╠═e4f2deef-0cf7-4926-9a05-e172c40c599f
# ╠═e7fd860d-480c-4f03-b3d7-0e724aafda29
# ╟─3acb4492-42ec-423d-acb6-afc297fe9723
# ╠═28a3991e-b2d4-44a7-8360-fcf297335f67
# ╟─35e6ad5c-9425-493d-8b96-a540d7c4392a
# ╠═8c771451-7fad-4412-8903-e250343b2aed
# ╟─941ecf6c-3b4f-4ab2-97a7-36a6e018c4da
# ╠═80be123b-c29b-4a20-9a20-4a9cad7a5fd3
# ╠═01cb23ab-e200-4db7-95b0-850b4c8ae0ca
