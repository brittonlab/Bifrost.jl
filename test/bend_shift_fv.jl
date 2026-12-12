# Nonperturbative second-order bend shift of the scalar LP₀₁ mode, by finite volumes, with
# no Bessel functions and no perturbation expansion: G = R²·δ(β²) on the tilted profile
# k₀²n_i²·(1 + 2x/R). In t = r/r_core the scalar wave equation is
#
#     ∇²ψ + V²·[t < 1]·ψ + ε·c_i·t·cos φ·ψ = Λψ,
#
# with ε = r_core/R, c_i = 2k₀²n_i²r_core² (core i = 0, cladding i = 1) and Λ = W² at
# ε = 0, so Λ(ε) = W² + G·ε² + O(ε⁴). ψ is expanded in cos(mφ), m ≤ M (the tilt couples m
# to m ± 1; m ≥ 2 enters Λ at ε⁴), on a cell-centred grid of spacing h = 1/N1 with the
# core boundary on a cell face, to t = t_max. Λ is the largest eigenvalue, found by
# shifted inverse iteration from above the spectrum; G is Richardson-extrapolated from ε
# and 2ε to remove the ε⁴ term. ε keeps the largest tilt in the box, at t = 1 or at the box
# edge, to 2 % of Λ, so the
# guided mode stays the top eigenvalue. Included by test/test_phase_delay.jl.
using LinearAlgebra
using SparseArrays

function _bend_shift_fv(V, c₀, c₁; N1 = 200, t_max = 12.0, M = 3)
    h = 1 / N1
    N = round(Int, t_max * N1)
    t = [(i - 0.5) * h for i in 1:N]
    face(i) = i * h                                   # face between cells i and i + 1
    idx(m, i) = m * N + i
    function top_eigenvalue(ε)
        I = Int[]
        J = Int[]
        A = Float64[]
        add!(a, b, v) = (push!(I, a); push!(J, b); push!(A, v))
        for m in 0:M, i in 1:N
            # t·∇² in finite-volume form, symmetric under the mass t.
            well = t[i] < 1 ? V^2 : 0.0
            add!(idx(m, i), idx(m, i),
                 -(face(i) + face(i - 1)) / h^2 - m^2 / t[i] + t[i] * well)
            if i < N
                add!(idx(m, i), idx(m, i + 1), face(i) / h^2)
                add!(idx(m, i + 1), idx(m, i), face(i) / h^2)
            end
            if m < M
                # ⟨e_m|cos φ|e_{m+1}⟩ with e₀ = 1/√(2π), e_m = cos(mφ)/√π.
                v = (m == 0 ? 1 / sqrt(2) : 0.5) * ε * (t[i] < 1 ? c₀ : c₁) * t[i]^2
                add!(idx(m, i), idx(m + 1, i), v)
                add!(idx(m + 1, i), idx(m, i), v)
            end
        end
        s = 1 ./ sqrt.(repeat(t, M + 1))
        H = Diagonal(s) * sparse(I, J, A) * Diagonal(s)
        σ = V^2 + 0.1
        F = lu(H - σ * sparse(1.0LinearAlgebra.I, size(H)...))
        # Λ is read from the inverse, μ = ⟨x|(H − σ)⁻¹|x⟩ = 1/(Λ − σ): its norm is 1/(σ − Λ),
        # where H's is of order 1/h², so μ rounds near eps and a Rayleigh quotient of H
        # near 1e-13.
        x = ones(size(H, 1))
        x ./= norm(x)
        μ = 0.0
        for _ in 1:2000
            y = F \ x
            μ_new = dot(x, y)
            x = y ./ norm(y)
            abs(μ_new - μ) <= 4eps() * abs(μ_new) && return σ + 1 / μ_new
            μ = μ_new
        end
        error("inverse iteration did not converge")
    end
    Λ₀ = top_eigenvalue(0.0)
    ε = 0.02 * Λ₀ / max(c₀, c₁ * t_max)
    g1 = (top_eigenvalue(ε) - Λ₀) / ε^2
    g2 = (top_eigenvalue(2ε) - Λ₀) / (2ε)^2
    return (4g1 - g2) / 3
end
