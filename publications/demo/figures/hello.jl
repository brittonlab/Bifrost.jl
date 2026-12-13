### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 324a3d44-dc63-4656-b7ab-269c3d0dabb8
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "tools", "headless.jl"))
    import Pkg
    # Run in the demo's Julia environment, the folder above: Bifrost from the checkout
    # this notebook is in, and every package loaded below.
    Pkg.activate(joinpath(@__DIR__, ".."))
    Pkg.instantiate()
    using Bifrost, Plots
    # The demo's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ f22f7973-b1d9-4e8c-be75-3cb80f09f572
md"""
# The group index of SMF-28

This notebook makes the one figure of the demo, `hello.pdf`: the group index of the
preset cross section `SMF28()` from 1350 to 1650 nm, where it guides one mode. Open the
notebook in Pluto, or run it headless from the repository root:

```
julia publications/demo/figures/hello.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 71532389-35da-4d0e-b204-afa2e15d76d8
begin
    cross_section = SMF28()
    T_K = 297.15
    λ_m = range(1.35e-6, 1.65e-6; length = 61)
    n_group = [n_group_eff(cross_section, λ, T_K) for λ in λ_m]
end

# ╔═╡ d36592a1-4f3c-4291-9358-701545f4a570
fig = plot(λ_m .* 1e9, n_group; xlabel = "Wavelength (nm)", ylabel = "Group index",
           legend = false, size = (340, 250))

# ╔═╡ 35b2230b-b545-4cba-932b-c817d7c3b081
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "hello.pdf"))
    println("wrote ", joinpath(figure_dir, "hello.pdf"))
end

# ╔═╡ Cell order:
# ╟─f22f7973-b1d9-4e8c-be75-3cb80f09f572
# ╠═71532389-35da-4d0e-b204-afa2e15d76d8
# ╠═d36592a1-4f3c-4291-9358-701545f4a570
# ╠═35b2230b-b545-4cba-932b-c817d7c3b081
# ╟─324a3d44-dc63-4656-b7ab-269c3d0dabb8
