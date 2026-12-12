# Closed forms for a straight fiber of intrinsic birefringence Δβ spun at the constant
# rate ξ, written out independently of Bifrost.jl so that the spin notebooks check
# Bifrost.jl against them. Included by spin-constant.jl, spin-thermal.jl and spin-bend.jl.
#
# In the co-rotating frame the generator is constant, K̃ = (i/2)(Δβ σz + 2ξ σy)
# = (i/2) Ω n̂·σ (Eq. eq:spinframe), so J(L) = R(ξL)·exp(K̃L) exactly.
module SpunFiberTheory
using LinearAlgebra
export Ω_spun, J_spun, effective_length

const σy = ComplexF64[0 -im; im 0]
const σz = ComplexF64[1 0; 0 -1]
transverse_rotation(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]
Ω_spun(ξ, Δβ) = sqrt(Δβ^2 + 4ξ^2)

function J_spun(L, ξ, Δβ)
    Ω = Ω_spun(ξ, Δβ)
    n̂σ = (Δβ * σz + 2ξ * σy) / Ω
    return transverse_rotation(ξ * L) * (cos(Ω * L / 2) * I + im * sin(Ω * L / 2) * n̂σ)
end

# exp(K̃L) turns the Poincaré sphere by ΩL about n̂, tilted from the circular axis by
# atan(Δβ/2ξ). Differentiating angle and axis with respect to any parameter p that moves
# Δβ but not ξ gives |τ_p| = ∂pΔβ · L_eff, with
#     L_eff = √[(ΔβL/Ω)² + (4ξ/Ω²)² sin²(ΩL/2)]   (Eq. eq:dgdexact).
# For p = ω this is the DGD; for p = T, the thermal drift rate of the output.
function effective_length(L, ξ, Δβ)
    Ω = Ω_spun(ξ, Δβ)
    return sqrt((Δβ * L / Ω)^2 + (4ξ / Ω^2)^2 * sin(Ω * L / 2)^2)
end

end # module
