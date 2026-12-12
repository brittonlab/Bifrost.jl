using Test
using TOML

# T-GUARDRAIL
#
# Notebooks under docs/ activate docs/, paper notebooks activate their paper's environment
# (the folder above them), and the human-review notebooks, in test/human/ and
# test/reference-data/, activate test/human/. A notebook anywhere else has no environment
# and fails. Each notebook calls `Pkg.activate` on its environment, which turns off Pluto's
# per-notebook package manager; without it Pluto embeds a resolved Project and Manifest in
# the file (a lockfile in history) and installs a registered Bifrost instead of this one.
# Catches a notebook missing the activation, carrying embedded package state, or not
# parsing.

const _pluto_ROOT = dirname(@__DIR__)
const _pluto_HEADER = "### A Pluto.jl notebook ###"
const _pluto_HEADLESS = "publications/tools/headless.jl"
const _pluto_PATHS = filter(readlines(`git -C $_pluto_ROOT ls-files -- '*.jl'`)) do path
    startswith(read(joinpath(_pluto_ROOT, path), String), _pluto_HEADER)
end

@testset "Pluto notebooks" begin
    # Catches an enumeration that silently finds nothing.
    @test "test/reference-data/papers/laming-1989-jlt-spun-fiber-sensors/human-review.jl" in
          _pluto_PATHS

    @test "docs/physics-demos.jl" in _pluto_PATHS
    @test "test/human/test_nonlinear.jl" in _pluto_PATHS
    @test "test/human/test_polarization.jl" in _pluto_PATHS
    @test isfile(joinpath(_pluto_ROOT, _pluto_HEADLESS))

    for path in _pluto_PATHS
        @testset "$path" begin
            source = read(joinpath(_pluto_ROOT, path), String)
            activation = if startswith(path, "publications/")
                r"Pkg\.activate\(joinpath\(@__DIR__, \"\.\.\"\)\)"
            elseif startswith(path, "docs/")
                # one `".."` per folder between the notebook and docs/
                ups = count('/', path) - 1
                ups == 0 ? r"Pkg\.activate\(@__DIR__\)" :
                Regex("Pkg\\.activate\\(joinpath\\(@__DIR__" *
                      repeat(", \"\\.\\.\"", ups) * "\\)\\)")
            elseif startswith(path, "test/human/")
                r"Pkg\.activate\(@__DIR__\)"
            elseif startswith(path, "test/reference-data/")
                r"Pkg\.activate\(joinpath\(repo_root, \"test\", \"human\"\)\)"
            else
                nothing
            end
            @test activation !== nothing
            activation === nothing || @test occursin(activation, source)
            @test !occursin("PLUTO_PROJECT_TOML_CONTENTS", source)
            @test !occursin("PLUTO_MANIFEST_TOML_CONTENTS", source)
            parsed = Meta.parseall(source; filename = path)
            @test !any(ex -> Meta.isexpr(ex, (:error, :incomplete)), parsed.args)

            # A notebook the manual or a paper builds includes the headless helper in its
            # setup cell, the cell that activates its environment, before any `import` or
            # `using`; GR reads the workstation type when Plots first draws. Catches a
            # notebook that can open a plot window: one without the include, with a path
            # that misses the helper, or loading a package first.
            if startswith(path, "docs/") || startswith(path, "publications/")
                helper = relpath(joinpath(_pluto_ROOT, _pluto_HEADLESS),
                                 joinpath(_pluto_ROOT, dirname(path)))
                include_call = "include(joinpath(@__DIR__, " *
                               join(repr.(splitpath(helper)), ", ") * "))"
                setup = only(filter(cell -> occursin("Pkg.activate", cell),
                                    split(source, "# ╔═╡ ")))
                at_include = findfirst(Regex("^[ \\t]*\\Q" * include_call * "\\E", "m"),
                                       setup)
                at_load = findfirst(r"^[ \t]*(import|using)\b"m, setup)
                @test at_include !== nothing
                at_include === nothing || at_load === nothing ||
                    @test first(at_include) < first(at_load)
            end
        end
    end
end

# A paper's environment takes Bifrost from the checkout it is in, `path = "../.."`, and
# its committed manifest says the same, so that its figures and the manual its PDF links
# to come from one commit. Catches a paper that takes some other Bifrost, a pinned tag or
# a registered release, and a manifest that disagrees with its Project.toml.
@testset "paper environment takes Bifrost from the checkout" begin
    papers = filter(readdir(joinpath(_pluto_ROOT, "publications"); join = true)) do dir
        isfile(joinpath(dir, "Project.toml"))
    end
    # Catches an enumeration that silently finds nothing.
    @test joinpath(_pluto_ROOT, "publications", "2026_julia_release") in papers
    for dir in papers
        @testset "$(basename(dir))" begin
            source = TOML.parsefile(joinpath(dir, "Project.toml"))["sources"]["Bifrost"]
            manifest_file = joinpath(dir, "Manifest.toml")
            @test isfile(manifest_file)
            entry = TOML.parsefile(manifest_file)["deps"]["Bifrost"][1]
            @test keys(source) == Set(["path"])
            @test splitpath(get(source, "path", "")) == ["..", ".."]
            @test splitpath(get(entry, "path", "")) == ["..", ".."]
        end
    end
end
