# Does a chunked solve reproduce the single solve of the same fiber? Tries both signs of
# the plane shift and of the rotation; exactly one pairing should agree.
#   pub=publications/2026_julia_release
#   julia --project="$pub" "$pub/figures/data/spin-pmd/check_chunks.jl" \
#       <nperiods> <per_section> <chunk_periods> <N>
include(joinpath(@__DIR__, "literal.jl"))
nper, per_section, chunk_periods, N = parse.(Int, ARGS[1:4])
periods = draw_periods(Xoshiro(7), nper, 0.24e-6, per_section)
t = @elapsed J0, G0, L, sol = solve_chunk(periods, N)
@printf("single solve: L = %.4f m, %d arcs, %.1f s, DGD %.6f fs, end tangent dev %.1e\n",
        L, N * nper, t, dgd(J0, G0) * 1e15,
        maximum(abs, sol.end.tangent .- [1, 0, 0]))
for plane_sign in (-1, 1), rot_sign in (-1, 1)
    J, G, Lc, tc = solve_chunked(periods, N, chunk_periods; plane_sign, rot_sign)
    @printf("planes %+d φ0, rotate %+d φ0: |ΔJ| %.2e, |ΔJ_dw| %.2e fs, DGD %.6f fs (%.1f s)\n",
            plane_sign, rot_sign, norm(J - J0), norm(G - G0) * 1e15, dgd(J, G) * 1e15, tc)
end
