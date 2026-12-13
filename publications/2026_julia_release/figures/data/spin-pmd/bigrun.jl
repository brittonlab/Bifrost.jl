# Step 3: two-arc stand-in, setting (a) (A0 = 0.24 µm, 300 periods ≈ 0.3 m per section),
# DGD at log-spaced lengths to 100 000 sections (≈ 30 km), one fiber per seed.
#   pub=publications/2026_julia_release
#   julia --project="$pub" "$pub/figures/data/spin-pmd/bigrun.jl" \
#       <first r> <last r> <out.csv> [nmax]
# Fiber r uses Xoshiro(1000 + r), the same stream as draw_periods in step 2, so fibers
# 1–64 at 330 sections repeat the step-2 stand-in. Rows already in <out.csv> are kept and
# their fibers skipped, so a restart resumes.
include(joinpath(@__DIR__, "standin2.jl"))
r1, r2 = parse.(Int, ARGS[1:2]); out = ARGS[3]
nmax = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 100_000
const A0 = 0.24e-6
const PER_SECTION = 300
marks = sort(unique([round.(Int, 10 .^ range(0, 5; length = 51)); 330]))
marks = filter(<=(nmax), marks)
bounds = sort(unique([marks; 1000:1000:nmax]))

"Sections drawn in draw_periods' order: θ, then k and A for each period."
function draw_sections(rng, nsections)
    map(1:nsections) do _
        θ = 2π * rand(rng)
        ℓ = 0.0; κ2ℓ = 0.0
        for _ in 1:PER_SECTION
            k = positive_normal(rng, K0, SIGMA_K * K0)
            A = positive_normal(rng, A0, SIGMA_A * A0)
            ℓ += 2π / k; κ2ℓ += A^2 * k^4 / 2 * (2π / k)
        end
        Section(ℓ, sqrt(κ2ℓ / ℓ), θ)
    end
end

done = Set{Int}()
isfile(out) && for l in readlines(out)[2:end]
    push!(done, parse(Int, split(l, ",")[1]))
end
isfile(out) || open(io -> println(io, "r,n_sections,L_m,dgd_fs"), out, "w")
solve_section_chunk(draw_sections(Xoshiro(0), 2))                    # compile
for r in r1:r2
    r in done && continue
    t = @elapsed begin
        secs = draw_sections(Xoshiro(1000 + r), nmax)
        J = Matrix{ComplexF64}(I, 2, 2); G = zeros(ComplexF64, 2, 2)
        s0 = 0.0; previous = 0; rows = String[]
        for b in bounds
            Jc, Gc, ℓ = solve_section_chunk(view(secs, previous+1:b);
                                            φ0 = mod(SPIN * s0, 2π))
            J, G = Jc * J, Gc * J + Jc * G
            s0 += ℓ; previous = b
            b in marks && push!(rows, @sprintf("%d,%d,%.6f,%.10g", r, b, s0,
                                               dgd(J, G) * 1e15))
        end
    end
    open(io -> foreach(row -> println(io, row), rows), out, "a")
    @printf("r = %d: %.0f s, L = %.0f m, DGD %.3f fs, maxrss %.2f GB\n", r, t, s0,
            dgd(J, G) * 1e15, Sys.maxrss() / 2^30)
    flush(stdout)
end
