# The Q-Q-Q-H angle solver of Shi et al. (arXiv:2607.17400, Supplemental Section S1),
# with the SO(3) helpers it needs. Ported from the authors' qqqh-telecom study
# (qqqh_helpers.jl); equation numbers refer to that paper and its Supplemental Material.
#
# Everything here acts on the 3×3 rotation block of the Mueller matrix, with Stokes
# components (S1, S2, S3) = (H, D, R) as Bifrost's `stokes` returns them. Plates are listed
# in propagation order: a Q-Q-Q-H stack `[Q₊, Q₁, Q₂, H]` has total matrix
# `M_H M_Q2 M_Q1 M_Q₊` (Eq. S53).
module QQQHSolver
using Bifrost, LinearAlgebra
export retarder_mueller, rotation_S3, qqh_matrix, solve_qqqh, sufficient_condition_sum,
       link_qber

# A linear retarder at axis angle θ with retardance δ (Eq. S54 for general δ); equals the
# 3×3 block of `mueller(Canonical.retarder(θ, δ))`. It and `rotation_S3` are written out
# rather than taken from Bifrost, so that the checks in paddles.jl compare Bifrost with an
# independent wave-plate model.
function retarder_mueller(θ, δ)
    c, s = cos(2θ), sin(2θ)
    C, S = cos(δ), sin(δ)
    return [c^2 + s^2 * C   c * s * (1 - C)   s * S
            c * s * (1 - C) s^2 + c^2 * C     -c * S
            -s * S          c * S             C]
end

# A rotation by φ about the S3 (circular) axis: a circular retarder.
rotation_S3(φ) = [cos(φ) -sin(φ) 0; sin(φ) cos(φ) 0; 0 0 1]

# The product of retarders δs at angles θs, applied in list order.
function qqh_matrix(θs, δs)
    M = Matrix{Float64}(I, 3, 3)
    for (θ, δ) in zip(θs, δs)
        M = retarder_mueller(θ, δ) * M
    end
    return M
end

# One Q-Q-H candidate for the relative angle D = 2θ₃ − 2θ₂ on branch 1 or 2 of B
# (steps 2–9 of Section S1.A, Eqs. S32–S39), with its residual ‖M_QQH − Mt‖_F.
function _qqh_candidate(Mt, D, branch, δ₁, δ₂, δ₃)
    Δ₁, Δ₂, Δ₃ = δ₁ - π / 2, δ₂ - π / 2, δ₃ - π
    S = Mt[3, :]
    sin2χ = clamp(cos(D) * sin(Δ₃) * cos(Δ₂) + cos(Δ₃) * sin(Δ₂), -1.0, 1.0)   # Eq. S33
    cos2χ = sqrt(1 - sin2χ^2)
    x = (S[3] + sin(Δ₁) * sin2χ) / (cos(Δ₁) * cos2χ)                         # Eq. S32
    B₀ = asin(clamp(x, -1.0, 1.0))
    B = branch == 1 ? B₀ : π - B₀
    ψR0 = atan(S[2], S[1]) / 2                                                 # Eq. S34
    θ₁ = ψR0 - atan(cos2χ * sin(Δ₁) * sin(B) + cos(Δ₁) * sin2χ, cos2χ * cos(B)) / 2
    SR1 = retarder_mueller(θ₁, δ₁) * S                                         # Eqs. S35–S38
    ψR1 = atan(SR1[2], SR1[1]) / 2
    θ₂ = ψR1 - atan(sin(Δ₃) * sin(Δ₂) * cos(D) - cos(Δ₃) * cos(Δ₂), sin(Δ₃) * sin(D)) / 2
    θ₃ = θ₂ + D / 2
    θs = (θ₁, θ₂, θ₃)
    return (θ = θs, residual = norm(qqh_matrix(θs, (δ₁, δ₂, δ₃)) - Mt))      # Eq. S39
end

# Golden-section minimum of a scalar function on [a, b].
function _golden_min(f, a, b; iters = 60)
    g = (sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:iters
        if fc < fd
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

# Q-Q-H angles realizing Mt with retardances δ₁, δ₂ (QWPs) and δ₃ (HWP): scan D on both B
# branches, refine each local minimum by golden section, keep the best (Section S1.A,
# step 10).
function solve_qqh(Mt, δ₁, δ₂, δ₃; nD = 360)
    Ds = range(-π, π; length = nD + 1)[1:end-1]
    h = step(Ds)
    best = (θ = (0.0, 0.0, 0.0), residual = Inf)
    for branch in (1, 2)
        F = [_qqh_candidate(Mt, D, branch, δ₁, δ₂, δ₃).residual for D in Ds]
        n = length(F)
        for k in 1:n
            F[k] <= F[mod1(k - 1, n)] && F[k] <= F[mod1(k + 1, n)] || continue
            Dk, _ = _golden_min(D -> _qqh_candidate(Mt, D, branch, δ₁, δ₂, δ₃).residual,
                                Ds[k] - h, Ds[k] + h)
            c = _qqh_candidate(Mt, Dk, branch, δ₁, δ₂, δ₃)
            c.residual < best.residual && (best = c)
        end
    end
    return best
end

# Q-Q-Q-H angles (θ₊, θ₁, θ₂, θ₃) realizing Mt (Section S1.C): the extra QWP sits at
# θ₊ = ψ_R0 (Eq. S57), and the Q-Q-H stack solves M_eff = Mt M₊ᵀ (Eq. S62).
function solve_qqqh(Mt, δ₊, δ₁, δ₂, δ₃)
    S = Mt[3, :]
    θ₊ = atan(S[2], S[1]) / 2
    sol = solve_qqh(Mt * retarder_mueller(θ₊, δ₊)', δ₁, δ₂, δ₃)
    return (θ = (θ₊, sol.θ...), residual = sol.residual)
end

# Left side of the sufficient condition, Eq. (1): Σ|Δδᵢ| with each retardance error
# wrapped to (−π, π]; Q-Q-Q-H reaches every rotation when it is below π/2.
function sufficient_condition_sum(δs, kinds)
    return sum(zip(δs, kinds)) do (δ, k)
        abs(mod(δ - (k === :Q ? π / 2 : π) + π, 2π) - π)
    end
end

# Polarization-induced excess QBER, Eq. (10), averaged over linear input azimuths:
# for S(θ) = (cos 2θ, sin 2θ, 0) the azimuth average of (1 − S·MS)/2 is
# (1 − (M₁₁ + M₂₂)/2)/2.
link_qber(M) = (1 - (M[1, 1] + M[2, 2]) / 2) / 2

end # module
