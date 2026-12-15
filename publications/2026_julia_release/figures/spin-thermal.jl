### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ b21b6c6b-fb68-514c-8be9-044aa2241049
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
    using Bifrost, LinearAlgebra, Printf, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The spun fiber's closed forms, written independently of Bifrost.jl.
    SpunFiberTheory = include_module("spun-fiber-theory.jl")
    using .SpunFiberTheory
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ 522eff29-a39e-5805-bd13-54f46e3ab5fd
md"""
# Thermal polarization drift of a spun fiber

This notebook makes Fig. `fig:spin-thermal` of the Bifrost.jl paper, `spin-thermal.pdf`,
and prints the numbers Sec. `sec:demos:spin-interactions` quotes. Spinning a fiber
suppresses its DGD by ``L_\mathrm{eff}/L`` (Eq. `eq:dgdexact`). The same argument applies to
any perturbation of the intrinsic birefringence that leaves the number of spin turns
alone, so spinning should suppress thermal polarization drift by the same factor. Here
Bifrost.jl heats a 30 m fiber by ±0.5 K and compares the drift of its output with the DGD,
spun and unspun.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/spin-thermal.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ eb692a51-9f63-565b-8006-84d306b0333b
begin
    λ_m = 1550e-9
    T_ref_K = 297.15
    # The fiber of the spin figures: SMF-28 with an elliptical core, beat length 5.1 m.
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    fiber_length_m = 30.0
    half_step_K = 0.5          # the fiber is heated this far above and below T_ref_K
    # 1 µrad on J and 1e-4 fs on the DGD, far below the smallest DGD plotted (~0.01 fs).
    budgets = OutputBudgets(; J = 1e-6, J_dw = 1e-19)
end

# ╔═╡ 63233edf-f124-5312-9328-85395475519b
md"""
## A heated fiber

`MetaAdd(:T_K, ΔT_K)` puts a segment ``ΔT_K`` above the reference temperature. Heating
stretches the fiber and its spin together, so the fiber's end moves off any fixed lab
point. The end still faces ``+x``, so ``J`` is already in the lab basis, and the
propagation is solved without a `labframe!` connector. The `spin` keyword of
`FiberModel` is the spin rate in rad/m, and `nothing` leaves the fiber unspun.
"""

# ╔═╡ 26297652-1848-5773-9f78-3549e57392df
md"""
One meter of the unspun fiber at the reference temperature is a linear retarder, whose
retardance is ``Δβ`` and whose DGD is ``\partial_\omega Δβ``. The same meter heated by
``\pm δT`` gives the temperature derivatives of its retardance and of its length.
"""

# ╔═╡ 76abf3d2-00a3-52ed-81a5-d6210d272b43
begin
    meter_solutions = Dict()
    meter_lengths_m = Dict()
    for ΔT_K in (-half_step_K, 0.0, half_step_K)
        path = PathModel()
        straight!(path; length = 1.0, meta = [MetaAdd(:T_K, ΔT_K)])
        model = FiberModel(path; cross_section, T_ref_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        meter_solutions[ΔT_K] = solve(problem; budgets, require_labframe = false)
        meter_lengths_m[ΔT_K] = arc_length(fiber.path)
    end
end

# ╔═╡ f657d403-4788-53fc-837d-dcae1b567f0b
begin
    reference = meter_solutions[0.0]
    Δβ = phase_differential(reference.J)                            # rad/m
    ∂ωΔβ = dgd(reference.J, reference.J_dw)                         # s/m
    # ∂T(ΔβL)/L, per meter of reference length: heating changes Δβ and stretches L.
    retardance_hot = phase_differential(meter_solutions[half_step_K].J)
    retardance_cold = phase_differential(meter_solutions[-half_step_K].J)
    ∂TΔβL = (retardance_hot - retardance_cold) / 2half_step_K
    α_per_K = (meter_lengths_m[half_step_K] - meter_lengths_m[-half_step_K]) / 2half_step_K
    @printf("Δβ = %.5f rad/m, ∂ωΔβ = %.5f fs/m\n", Δβ, ∂ωΔβ * 1e15)
    @printf("∂T(ΔβL)/L = %.4e rad/m/K (relative %.3e /K); ", ∂TΔβL, ∂TΔβL / Δβ)
    @printf("expansion α = %.2e /K, so ∂TΔβ = %.4e rad/m/K\n", α_per_K,
            ∂TΔβL - α_per_K * Δβ)
end

# ╔═╡ ad9b6032-bed0-57f1-8350-7bbe113e8169
md"""
## Drift against spin rate

The output drifts by the Poincaré-sphere angle of ``J(T + δT)\,J(T - δT)^\dagger`` per
kelvin, the largest drift any input polarization sees. Bifrost.jl computes it, and the
DGD of the fiber at the reference temperature, for spin rates from 0 to 4 turns/m.
"""

# ╔═╡ 9d84f970-1537-50f1-a7f4-05457c3e8306
spin_turns_per_m = 0.0:0.05:4.0

# ╔═╡ a47761d6-eb8d-51d1-8ef1-9404c1b1efc1
begin
    drift = Float64[]
    dgd_by_rate_s = Float64[]
    for turns_per_m in spin_turns_per_m
        spin = turns_per_m == 0 ? nothing : 2π * turns_per_m
        solutions = Dict()
        for ΔT_K in (-half_step_K, 0.0, half_step_K)
            path = PathModel()
            straight!(path; length = fiber_length_m, meta = [MetaAdd(:T_K, ΔT_K)])
            model = FiberModel(path; cross_section, T_ref_K, spin)
            fiber = solve(model)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
            solutions[ΔT_K] = solve(problem; budgets, require_labframe = false)
        end
        J_hot = solutions[half_step_K].J
        J_cold = solutions[-half_step_K].J
        push!(drift, phase_differential(J_hot * J_cold') / 2half_step_K)
        push!(dgd_by_rate_s, dgd(solutions[0.0].J, solutions[0.0].J_dw))
    end
end

# ╔═╡ fdcab398-3fb6-55ef-945a-ff1f7052a68d
md"""
## Against the closed form

Both the drift and the DGD should be the fiber's effective length ``L_\mathrm{eff}``
(Eq. `eq:dgdexact`, in `spun-fiber-theory.jl`) times the derivative of ``Δβ``:
``\partial_T(ΔβL)/L`` for the drift and ``\partial_\omega Δβ`` for the DGD.
"""

# ╔═╡ d3fe82aa-db0a-5e51-89aa-881ea9a43d15
begin
    effective_lengths_m = effective_length.(fiber_length_m, 2π .* spin_turns_per_m, Δβ)
    drift_theory = abs(∂TΔβL) .* effective_lengths_m
    dgd_theory_s = ∂ωΔβ .* effective_lengths_m
    @printf("max |drift Bifrost/closed form - 1| = %.1e\n",
            maximum(abs.(drift ./ drift_theory .- 1)))
    @printf("max |DGD Bifrost/closed form - 1| = %.1e\n",
            maximum(abs.(dgd_by_rate_s ./ dgd_theory_s .- 1)))
    @printf("max |drift suppression - DGD suppression| = %.1e\n",
            maximum(abs.(drift ./ drift[1] .- dgd_by_rate_s ./ dgd_by_rate_s[1])))
    for turns_per_m in (0.0, 0.25, 1.0, 4.0)
        i = findfirst(rate -> rate ≈ turns_per_m, spin_turns_per_m)
        @printf("%.2f turns/m: drift %.4f deg/K (×%.1f below unspun), DGD %.2f fs\n",
                turns_per_m, rad2deg(drift[i]), drift[1] / drift[i],
                dgd_by_rate_s[i] * 1e15)
    end
end

# ╔═╡ 30723921-0797-5155-a308-ba98e85f6fc0
md"""
Thermal expansion contributes little. To see how little, compare the drift of a fiber
whose length is held fixed: its reference temperature moves instead, so it is
evaluated at ``T_\mathrm{ref} \pm δT`` without stretching. It ends at a fixed lab point,
`labframe!` adds no connector there, and the solve reads ``J`` in the lab frame.
"""

# ╔═╡ fd53a54d-d5c6-5c28-9039-4fb6cf6071a6
for turns_per_m in (0.0, 1.0)
    spin = turns_per_m == 0 ? nothing : 2π * turns_per_m
    jones = Dict()
    for ΔT_K in (-half_step_K, half_step_K)
        path = PathModel()
        straight!(path; length = fiber_length_m)
        labframe!(path; point = (fiber_length_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K = T_ref_K + ΔT_K, spin)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        jones[ΔT_K] = solve(problem; budgets).J
    end
    J_hot, J_cold = jones[half_step_K], jones[-half_step_K]
    fixed_length_drift = phase_differential(J_hot * J_cold') / 2half_step_K
    i = findfirst(rate -> rate ≈ turns_per_m, spin_turns_per_m)
    @printf("%.2f turns/m: heated / fixed-length drift - 1 = %+.2e\n", turns_per_m,
            drift[i] / fixed_length_drift - 1)
end

# ╔═╡ c0f90c87-1220-5f27-be66-6b030d52af91
md"""
## Figure

The suppression of the drift and of the DGD, spun over unspun, against the closed form
``L_\mathrm{eff}/L``.
"""

# ╔═╡ d05b96c7-ddca-579f-89fd-71892999612a
fig = let
    figure_defaults!()
    turns_line_per_m = range(0, 4; length = 4000)
    suppression_theory = effective_length.(fiber_length_m, 2π .* turns_line_per_m, Δβ) ./
                         fiber_length_m                           # spun / unspun
    shown = 1:6:length(spin_turns_per_m)                          # every 0.3 turns/m
    p = plot(; xlabel = "spin rate \$\\xi/2\\pi\$ (turns/m)", ylabel = "spun / unspun",
             yscale = :log10, legend = :topright, xlims = (0, 4), ylims = (0.015, 1.3),
             yticks = ([0.02, 0.05, 0.1, 0.2, 0.5, 1],
                       ["0.02", "0.05", "0.1", "0.2", "0.5", "1"]))
    plot!(p, turns_line_per_m, suppression_theory; color = :black, label = "theory")
    scatter!(p, spin_turns_per_m[shown], drift[shown] ./ drift[1]; markercolor = :white,
             markersize = 4, markerstrokecolor = palette(:default)[1],
             markerstrokewidth = 1, label = "thermal drift, Bifrost.jl")
    scatter!(p, spin_turns_per_m[shown], dgd_by_rate_s[shown] ./ dgd_by_rate_s[1];
             color = palette(:default)[2], marker = :xcross, markersize = 4,
             markerstrokewidth = 4, label = "DGD, Bifrost.jl")
    plot(p; size = (340, 250), margin = 2Plots.mm)
end

# ╔═╡ d80c91c7-dc50-5825-868a-ff068a777e84
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "spin-thermal.pdf"))
    println("wrote ", joinpath(figure_dir, "spin-thermal.pdf"))
end

# ╔═╡ Cell order:
# ╟─522eff29-a39e-5805-bd13-54f46e3ab5fd
# ╠═eb692a51-9f63-565b-8006-84d306b0333b
# ╟─63233edf-f124-5312-9328-85395475519b
# ╟─26297652-1848-5773-9f78-3549e57392df
# ╠═76abf3d2-00a3-52ed-81a5-d6210d272b43
# ╠═f657d403-4788-53fc-837d-dcae1b567f0b
# ╟─ad9b6032-bed0-57f1-8350-7bbe113e8169
# ╠═9d84f970-1537-50f1-a7f4-05457c3e8306
# ╠═a47761d6-eb8d-51d1-8ef1-9404c1b1efc1
# ╟─fdcab398-3fb6-55ef-945a-ff1f7052a68d
# ╠═d3fe82aa-db0a-5e51-89aa-881ea9a43d15
# ╟─30723921-0797-5155-a308-ba98e85f6fc0
# ╠═fd53a54d-d5c6-5c28-9039-4fb6cf6071a6
# ╟─c0f90c87-1220-5f27-be66-6b030d52af91
# ╟─d05b96c7-ddca-579f-89fd-71892999612a
# ╠═d80c91c7-dc50-5825-868a-ff068a777e84
# ╟─b21b6c6b-fb68-514c-8be9-044aa2241049
