### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 078bb99f-d46c-52a8-87eb-0e171853bf92
begin
    # Code of your own needs only `using Bifrost` and the packages it calls, such as
    # Plots. The environment and the helper files set up here serve the paper.
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "tools", "headless.jl"))
    import Pkg
    # Run in the paper's Julia environment, the folder above: Bifrost at the commit the
    # paper cites, and every package loaded below.
    Pkg.activate(joinpath(@__DIR__, ".."))
    Pkg.instantiate()
    using Bifrost, Printf, Statistics, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ c4a51a77-af0d-59b9-91a6-51e545e3e47e
md"""
# PMD of spun fibers with random microbends

This notebook makes Fig. `fig:spin-pmd` of the Bifrost.jl paper, `spin-pmd.pdf`: the rms
DGD of spun fibers with random microbends, against fiber length. It prints the numbers
Sec. `sec:demos:spin-microbending` quotes, with the data's agreement with a two-term
formula.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/spin-pmd.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 2c501b4f-8003-5141-b6d9-a6eb3231bb33
md"""
## The data

The DGDs come from `figures/data/spin-pmd/big_*.csv`: 512 fibers to 30 km, each solved by
`figures/data/spin-pmd/bigrun.jl` with `AXIS_RATIO=1.0045` against an earlier revision of
Bifrost, in about 1.4 h on 4 cores. The `README.md` beside the data
says how to regenerate them. Bifrost.jl v1.0.1 reproduces the rows of 8 of these fibers
exactly. Each section of mean
length ``ℓ_θ`` carries 300 periods of a 1 mm sinusoidal ripple, ``k \sim N(k_0, 10\%)``,
``A \sim N(A_0, 30\%)``, in a plane drawn uniformly per section; the solve replaces the
ripple with the constant curvature of the same mean ``κ^2`` over the section.
"""

# ╔═╡ 5e2fc555-8890-57d8-bc72-703933ca2d77
begin
    λ_m = 1550e-9
    T_ref_K = 297.15
    # The fiber of Fig. spin-pmd: SMF-28 with beat length 8.9 m, spun at 1 turn/m.
    cross_section = SMF28(; ellipticity_axis_ratio = 1.0045)
    spin = 2π                                     # rad/m
    ripple_k0_rad_per_m = 2π / 1e-3
    ripple_A0_m = 0.24e-6
    ripple_σ_k, ripple_σ_A = 0.10, 0.30           # relative standard deviations
    periods_per_section = 300
    # 1 µrad on J and 1e-4 fs on the DGD.
    budgets = OutputBudgets(; J = 1e-6, J_dw = 1e-19)
end

# ╔═╡ b27d0888-d485-5097-b763-43e157586839
# Each row is a fiber, a section count, its length (m) and its DGD (fs), after a header
# line in each file.
rows = let
    rows = []
    for file in readdir(joinpath(@__DIR__, "data", "spin-pmd"); join = true)
        endswith(file, ".csv") || continue
        for line in readlines(file)[2:end]
            push!(rows, split(line, ","))
        end
    end
    rows
end

# ╔═╡ 623c6151-01a2-5599-b25c-0ea475fc9d99
begin
    section_counts = [parse(Int, row[2]) for row in rows]
    lengths_m = [parse(Float64, row[3]) for row in rows]
    dgds_fs = [parse(Float64, row[4]) for row in rows]
    fiber_count = length(unique(row[1] for row in rows))
    # Every fiber records its DGD at the same section counts.
    marks = sort(unique(section_counts))
    L = Float64[]
    rms_fs = Float64[]
    se_fs = Float64[]
    for n in marks
        at_mark = section_counts .== n
        dgd²_fs² = dgds_fs[at_mark] .^ 2
        rms = sqrt(mean(dgd²_fs²))
        push!(L, mean(lengths_m[at_mark]))
        push!(rms_fs, rms)
        # Standard error of the rms, from the spread of DGD² across fibers.
        push!(se_fs, std(dgd²_fs²) / (2rms * sqrt(fiber_count)))
    end
end

# ╔═╡ db612c27-d0e6-5ce9-a280-ebb756f5277d
md"""
## The formula

On the Poincaré sphere, the straight spun fiber adds ``b`` per meter to the DGD vector
along the circular axis. Each section turns the vector by ``φ = Δβ_\mathrm{mb} ℓ_θ``
about a random linear axis and adds ``b_\mathrm{mb} ℓ_θ`` along that axis. The circular
component then decays over ``h = 2/(Δβ_\mathrm{mb}^2 ℓ_θ)``, and

```math
⟨\mathrm{DGD}^2⟩ = τ_s(L)^2 g(L/h) + b_\mathrm{mb}^2 ℓ_θ L,
\qquad g(x) = 2(x - 1 + e^{-x})/x^2,
```

with ``τ_s(L)`` the straight spun fiber's DGD, which is ``bL`` away from incomplete spin
turns. Nothing is fitted: ``τ_s``, ``Δβ_\mathrm{mb}`` and ``b_\mathrm{mb}`` come from
Bifrost.jl, and ``ℓ_θ`` and ``⟨κ^2⟩`` from the distributions above.

The length-weighted moments of the ripple: a period lasts ``2π/k`` and holds mean
``κ^2 = A^2k^4/2``, so ``⟨κ^2⟩ = ⟨A^2⟩⟨k^3⟩ / (2⟨1/k⟩)``, with
``⟨k_0/k⟩ = 1 + σ^2 + 3σ^4`` to ``O(σ^6)``.
"""

# ╔═╡ 7eafd45a-f8bd-5a7c-a789-34cada161c43
begin
    k0_over_k = 1 + ripple_σ_k^2 + 3ripple_σ_k^4
    κ2 = ripple_A0_m^2 * (1 + ripple_σ_A^2) * ripple_k0_rad_per_m^4 *
         (1 + 3ripple_σ_k^2) / (2k0_over_k)
    ℓθ = periods_per_section * 2π / ripple_k0_rad_per_m * k0_over_k
end

# ╔═╡ 8715999b-48da-5c74-bbf1-e6aca1833bd1
md"""
The bend birefringence of the mean curvature, and its frequency derivative, come from the
cross section.
"""

# ╔═╡ fd781f64-8fa1-553d-aaec-825e5f3b22b5
begin
    Δβ_mb = abs(birefringence_bending(cross_section, λ_m, T_ref_K;
                                      bend_curvature_per_m = sqrt(κ2)))
    b_mb = abs(birefringence_bending_dω(cross_section, λ_m, T_ref_K;
                                        bend_curvature_per_m = sqrt(κ2)))
    h = 2 / (Δβ_mb^2 * ℓθ)
end

# ╔═╡ 8202bfb8-fc20-5da9-8388-31257dfece6f
md"""
The DGD ``τ_s`` of the straight spun fiber, at each length of 10 m or more, which the
figure shows. The solve requests the DGD alone, which needs no lab-frame connector.
"""

# ╔═╡ 1a27b3a1-d673-5f5e-9bdc-4e4d00e7f06d
begin
    shown = L .>= 10
    straight_dgd_s = Float64[]
    for length_m in L[shown]
        path = PathModel()
        straight!(path; length = length_m)
        model = FiberModel(path; cross_section, T_ref_K, spin)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:dgd,))
        solution = solve(problem; budgets)
        push!(straight_dgd_s, solution.dgd)
    end
end

# ╔═╡ 338f0e60-8841-52ab-b387-5c20ec296020
begin
    g(x) = 2(x - 1 + exp(-x)) / x^2
    theory_dgd_s(length_m, τ_s) = sqrt(τ_s^2 * g(length_m / h) + b_mb^2 * ℓθ * length_m)
end

# ╔═╡ e59c68fb-8633-512f-8085-e34d6b4d84ce
begin
    b = straight_dgd_s[end] / L[end]
    L_star = (b_mb / b)^2 * ℓθ
    theory_fs = 1e15 .* theory_dgd_s.(L[shown], straight_dgd_s)
    # A PMD coefficient in ps/√km is the DGD in fs, divided by √L in √km, and by 1000.
    L_km = L[end] / 1000
    @printf("%d fibers; ⟨κ²⟩ = %.2f m⁻², ℓθ = %.4f m\n", fiber_count, κ2, ℓθ)
    @printf("b = %.5f fs/m, Δβ_mb = %.4f rad/m, b_mb = %.4f fs/m\n", b * 1e15, Δβ_mb,
            b_mb * 1e15)
    @printf("h = %.0f m, L* = %.2f m\n", h, L_star)
    @printf("PMD at %.1f km: Bifrost.jl %.4f ± %.4f ps/√km, theory %.4f ps/√km\n", L_km,
            rms_fs[end] / sqrt(L_km) / 1000, se_fs[end] / sqrt(L_km) / 1000,
            theory_fs[end] / sqrt(L_km) / 1000)
    relative_deviation = maximum(abs.(rms_fs[shown] ./ theory_fs .- 1))
    deviation_in_se = maximum(abs.(rms_fs[shown] .- theory_fs) ./ se_fs[shown])
    @printf("L ≥ 10 m: max |Bifrost/theory - 1| = %.4f, max |Bifrost - theory|/se = %.1f\n",
            relative_deviation, deviation_in_se)
end

# ╔═╡ 2be5384b-f235-52c4-8c70-ef642ae74640
md"""
## Figure
"""

# ╔═╡ 6e01d54a-9456-53e1-8123-526cf9d8fd16
fig = let
    figure_defaults!()
    lengths_line_m = 10 .^ range(1, log10(L[end]); length = 120)
    straight_line_fs = Float64[]
    for length_m in lengths_line_m
        path = PathModel()
        straight!(path; length = length_m)
        model = FiberModel(path; cross_section, T_ref_K, spin)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:dgd,))
        solution = solve(problem; budgets)
        push!(straight_line_fs, 1e15 * solution.dgd)
    end
    p = plot(; xscale = :log10, yscale = :log10, xlabel = "fiber length \$L\$ (m)",
             ylabel = "rms DGD (fs)", legend = :topleft, xlims = (8, 5e4),
             ylims = (0.3, 2e3), xticks = 10.0 .^ (1:4), yticks = 10.0 .^ (0:3))
    plot!(p, lengths_line_m, 100 .* sqrt.(lengths_line_m ./ 1000); color = :gray60,
          linestyle = :dot, linewidth = 1,
          label = "\$0.1\\,\\mathrm{ps}/\\sqrt{\\mathrm{km}}\$")
    plot!(p, lengths_line_m, straight_line_fs; color = :gray50, linestyle = :dash,
          label = "no microbends")
    blue = palette(:default)[1]
    plot!(p, L[shown], rms_fs[shown]; color = blue, linewidth = 1, markershape = :circle,
          markersize = 3.5, markerstrokewidth = 0, label = "")
    # GR sizes legend markers on its own; this marker and stroke of one color draw a
    # legend dot the size of the plotted ones.
    plot!(p, [NaN], [NaN]; color = blue, linewidth = 1, markershape = :circle,
          markersize = 2, markerstrokewidth = 2, markerstrokecolor = blue,
          label = "Bifrost.jl, $fiber_count fibers")
    plot(p; size = (340, 250), margin = 2Plots.mm)
end

# ╔═╡ dd7ce3e3-1c0f-56c7-a70c-dd2cc8ca549d
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "spin-pmd.pdf"))
    println("wrote ", joinpath(figure_dir, "spin-pmd.pdf"))
end

# ╔═╡ Cell order:
# ╟─c4a51a77-af0d-59b9-91a6-51e545e3e47e
# ╟─2c501b4f-8003-5141-b6d9-a6eb3231bb33
# ╠═5e2fc555-8890-57d8-bc72-703933ca2d77
# ╠═b27d0888-d485-5097-b763-43e157586839
# ╠═623c6151-01a2-5599-b25c-0ea475fc9d99
# ╟─db612c27-d0e6-5ce9-a280-ebb756f5277d
# ╠═7eafd45a-f8bd-5a7c-a789-34cada161c43
# ╟─8715999b-48da-5c74-bbf1-e6aca1833bd1
# ╠═fd781f64-8fa1-553d-aaec-825e5f3b22b5
# ╟─8202bfb8-fc20-5da9-8388-31257dfece6f
# ╠═1a27b3a1-d673-5f5e-9bdc-4e4d00e7f06d
# ╠═338f0e60-8841-52ab-b387-5c20ec296020
# ╠═e59c68fb-8633-512f-8085-e34d6b4d84ce
# ╟─2be5384b-f235-52c4-8c70-ef642ae74640
# ╟─6e01d54a-9456-53e1-8123-526cf9d8fd16
# ╠═dd7ce3e3-1c0f-56c7-a70c-dd2cc8ca549d
# ╟─078bb99f-d46c-52a8-87eb-0e171853bf92
