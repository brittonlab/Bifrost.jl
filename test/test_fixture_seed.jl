using Test

# T-GUARDRAIL: every seeding of the global RNG under test/ reads `TEST_SEED`
# (src/utils/constants.jl), so the seed has one source. Catches a literal seed or a
# private constant. Explicit local generators such as `Xoshiro(7)` are fixture
# identities, not seedings of the global RNG, and are not scanned.

const _SEED_TEST_DIR = @__DIR__
# The benchmark harness records its seed under this name; it must alias `TEST_SEED`.
const _SEED_ALIASES = Dict("PHYSICAL_SEED" => joinpath("benchmark", "physical_cases.jl"))
const _SEED_ALLOWED = ("TEST_SEED", "Bifrost.TEST_SEED", keys(_SEED_ALIASES)...)

function _seed_scanned_files()
    files = String[]
    for (root, dirs, names) in walkdir(_SEED_TEST_DIR)
        filter!(d -> d ∉ ("reference-data", "history"), dirs)
        for name in names
            endswith(name, ".jl") && push!(files, joinpath(root, name))
        end
    end
    return sort!(files)
end

# Every `seed!(...)` call in `path`, as `(line, argument text)`. Comment lines are skipped.
function _seed_calls(path)
    calls = Tuple{Int,String}[]
    for (line, text) in enumerate(eachline(path))
        startswith(lstrip(text), "#") && continue
        for m in eachmatch(r"\bseed!\(([^)]*)\)", text)
            push!(calls, (line, strip(m.captures[1])))
        end
    end
    return calls
end

@testset "global-RNG seeds read TEST_SEED (T-GUARDRAIL)" begin
    files = _seed_scanned_files()
    @test joinpath(_SEED_TEST_DIR, "test_particle_group.jl") in files
    found = 0
    for path in files, (line, argument) in _seed_calls(path)
        found += 1
        ok = argument in _SEED_ALLOWED
        ok || @error "global RNG seeded without TEST_SEED" file =
            relpath(path, _SEED_TEST_DIR) line argument
        @test ok
    end
    @test found > 0 # the scan reaches the seeded testsets
    for (name, file) in _SEED_ALIASES
        source = read(joinpath(_SEED_TEST_DIR, file), String)
        @test occursin(Regex("const $name = Bifrost\\.TEST_SEED\\b"), source)
    end
end
