using Test
using LinearAlgebra
using Bifrost

# T-PHYSICS: a bent-birefringent fibre wound on a circular helix against the exact
# Frenet-frame solution of bibkey:band2024a, Eq. (20).
# The formula, the frame mapping and the tolerance rationale live in
# test/reference-data/papers/band-2024-arxiv-helical-fiber-geometric-phase/.

include(joinpath(@__DIR__, "spun_fiber_budget.jl"))
include(joinpath(@__DIR__, "reference-data", "papers",
                 "band-2024-arxiv-helical-fiber-geometric-phase", "closed_form.jl"))

@testset "helix: Band et al. 2024 Eq. (20)" begin
    for (c, turns) in BAND2024_CASES
        Jf, Δβ, τ, L, Δθ = band2024_bifrost_jones_frenet(BAND2024_R, c, turns;
                                                         params = BAND2024_PARAMS)

        # T-PHYSICS (derivation guard): the transcribed Eq. (20) solves Eq. (18). Central
        # difference at h = 1e-6 m; tolerance arbitrary, dominated by its O(h²·k_s³)
        # truncation (≤ 3e-9 at k_s ≤ 25 /m).
        h = 1e-6
        s = 0.37 * L
        dJ = (band2024_jones_frenet(Δβ, τ, s + h) -
              band2024_jones_frenet(Δβ, τ, s - h)) / 2h
        @test opnorm(dJ - band2024_generator(Δβ, τ) *
                          band2024_jones_frenet(Δβ, τ, s)) < 1e-7

        # T-GUARDRAIL: the Frenet frame used to compare is the one the geometry reports;
        # its bend axis turns by τL (pinned independently in test_bishop_frame.jl). Guard,
        # arbitrary, dominated by rounding (measured ≤ 5e-16 rad).
        @test abs(Δθ - τ * L) < 1e-12

        # T-PHYSICS: the propagated Jones matrix is Eq. (20) at every arc length. The
        # closed form is exact, so the residual is the propagator's: tolerance arbitrary,
        # dominated by solver error at rtol = 1e-11 (measured ≤ 4.8e-9°). Catches a helix of
        # the wrong handedness, swapped fast and slow axes, or the Frenet frame confused
        # with the transported one; each misses by ≥ 4°.
        @test _spun_sop_error_deg(Jf, band2024_jones_frenet(Δβ, τ, L)) < 1e-7
    end
end
