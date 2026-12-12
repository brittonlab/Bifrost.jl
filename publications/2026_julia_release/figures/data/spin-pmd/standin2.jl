# Chunkable stand-in: each ℓθ section is one constant |κ| (the section's mean κ² over its
# sinusoid periods) split into two equal arcs bending in θ and θ + π. A bend's
# birefringence axis is the same for θ and θ + π, so this matches the one-arc stand-in,
# and each section ends along +x with the transported frame unchanged, so chunks compose
# as in literal.jl.
include(joinpath(@__DIR__, "literal.jl"))

struct Section
    ℓ::Float64
    κ::Float64
    θ::Float64
end

"Collapse each run of `per_section` periods into a Section with its mean κ²."
function sections_from_periods(periods, per_section)
    map(1:per_section:length(periods)) do first
        sec = view(periods, first:min(first + per_section - 1, length(periods)))
        ℓ = sum(period_length, sec)
        Section(ℓ, sqrt(sum(p -> p.A^2 * p.k^4 / 2 * period_length(p), sec) / ℓ), sec[1].θ)
    end
end

function solve_section_chunk(secs; φ0 = 0.0, budgets = OutputBudgets())
    path = PathModel()
    previous = 0.0
    for sec in secs, plane in (sec.θ - φ0, sec.θ - φ0 + π)
        bend!(path; radius = 1 / sec.κ, angle = sec.ℓ / 2 * sec.κ,
              axis_angle = mod(plane - previous, 2π))
        previous = plane
    end
    model = FiberModel(path; cross_section = XS, T_ref_K = T_K, spin = SPIN)
    sol = solve(PropagationProblem(model, LAMBDA; quantities = (:J, :J_dw));
                budgets, require_labframe = false)
    R = rotation(φ0)
    return R * Matrix(sol.J) * R', R * Matrix(sol.J_dw) * R', sum(s -> s.ℓ, secs)
end

function solve_sections_chunked(secs, chunk; on_chunk = (n, s, J, G) -> nothing)
    J = Matrix{ComplexF64}(I, 2, 2)
    G = zeros(ComplexF64, 2, 2)
    s0 = 0.0
    for first in 1:chunk:length(secs)
        last = min(first + chunk - 1, length(secs))
        Jc, Gc, ℓ = solve_section_chunk(view(secs, first:last); φ0 = mod(SPIN * s0, 2π))
        J, G = Jc * J, Gc * J + Jc * G
        s0 += ℓ
        on_chunk(last, s0, J, G)
    end
    return J, G, s0
end
