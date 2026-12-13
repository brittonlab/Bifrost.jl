using Test

# T-GUARDRAIL
# The cache belongs to the checkout. A paper edit keeps a calculation, but a changed
# helper, data file, or a missing product of the same run must invalidate it.
include(joinpath(dirname(@__DIR__), "docs", "build-cache.jl"))

@testset "artifact content and completeness (T-GUARDRAIL)" begin
    mktempdir() do root
        for file in ["main.tex", "example.jl", "helper.jl", "plot.svg", "table.tex"]
            write(joinpath(root, file), file)
        end
        record = joinpath(root, ".build-cache", "test.toml")
        inputs() = BuildCache.hashes(root, ["example.jl", "helper.jl"])
        outputs = ["plot.svg", "table.tex"]
        check() = BuildCache.reason(root, record, inputs(), outputs)
        @test check() !== nothing
        BuildCache.save(root, record, inputs(), outputs)
        write(joinpath(root, "main.tex"), "new text")
        touch(joinpath(root, "example.jl"))
        @test check() === nothing
        @test BuildCache.reason(root, record, inputs(), reverse(outputs)) === nothing
        @test BuildCache.reason(root, record, inputs(), ["plot.svg"]) !== nothing
        write(joinpath(root, "helper.jl"), "edit")
        @test occursin("helper.jl", check())
        write(joinpath(root, "helper.jl"), "helper.jl")
        write(joinpath(root, "plot.svg"), "corrupt")
        @test occursin("plot.svg", check())
        write(joinpath(root, "plot.svg"), "plot.svg")
        rm(joinpath(root, "table.tex"))
        @test occursin("table.tex", check())
        @test_throws ArgumentError BuildCache.save(root, record, inputs(), outputs)
        write(record, "[")
        @test check() !== nothing
    end
end

@testset "source layers and paper products (T-GUARDRAIL)" begin
    root = BuildCache.ROOT
    # A new Julia source must be covered or explicitly assigned to the guest boundary.
    sources = filter(endswith(".jl"), readlines(`git -C $root ls-files -- src ext`))
    covered = keys(BuildCache.snapshot(BuildCache.ALL, String[]))
    @test setdiff(sources, covered) == ["src/python-boundary.jl", "src/python-rules.jl"]
    paper = joinpath(root, "publications", "2026_julia_release")
    # Editing the surrounding page keeps a notebook, changing its exporter reruns it.
    notebook = BuildCache.paper_notebook_inputs(paper, "route-frame")
    @test !haskey(notebook, "docs/publication-pages.jl")
    @test haskey(notebook, "docs/publication-notebooks.jl")
    @test haskey(notebook, "docs/pluto-pages.jl")
    @test issubset(BuildCache.paper_inputs(paper, "route-frame"), notebook)
    plans = BuildCache.products(paper)
    @test length(plans["berry"]) == 3
    for (name, products) in plans
        inputs = BuildCache.paper_inputs(paper, name)
        @test !isempty(products)
        @test !any(endswith(".tex"), keys(inputs))
        @test !haskey(inputs, "src/nonlinear/raman.jl")
        @test !haskey(inputs, "src/python-boundary.jl")
        @test !any(endswith(".py"), keys(inputs))
        @test haskey(inputs, "publications/2026_julia_release/Manifest.toml")
    end
    route = BuildCache.paper_inputs(paper, "route-frame")
    filenames = basename.(collect(keys(route)))
    @test "route-frame-drawing.jl" in filenames
    @test "figure-common.jl" in filenames
    @test "qqqh.jl" ∉ filenames
    @test !haskey(route, "src/path-integral.jl")
    spin = BuildCache.paper_inputs(paper, "spin-pmd")
    @test haskey(spin, "src/path-integral.jl")
    @test any(endswith(".csv"), keys(spin))
    @test !any(endswith(".csv"), keys(route))
    @test !haskey(BuildCache.paper_inputs(paper, "smf28"), "src/fiber/fiber-model.jl")
    examples = joinpath(root, "docs", "src", "worked-examples")
    for path in filter(endswith(".jl"), readdir(examples; join = true))
        inputs = BuildCache.worked(path)
        @test haskey(inputs, "src/nonlinear/raman.jl") ==
              (basename(path) == "raman-noise-coexistence.jl")
    end
    demos = BuildCache.worked(joinpath(root, "docs", "physics-demos.jl"))
    @test haskey(demos, "ext/PathInspectorExt.jl")
    @test success(`git -C $root check-ignore --quiet .build-cache/figure.toml`)
end

@testset "failed and forced calculations (T-GUARDRAIL)" begin
    mktempdir() do dir
        name = joinpath(dir, "fixture")
        output = joinpath(dir, "result")
        inputs = Dict("revision" => "first")
        build(f; reuse = true) =
            BuildCache.cached(f, name, () -> copy(inputs), () -> [output]; reuse)
        build(() -> write(output, "one"))
        build(() -> error("valid record was ignored"))
        build(() -> write(output, "two"); reuse = false)
        @test read(output, String) == "two"
        inputs["revision"] = "second"
        @test_throws ErrorException build(() -> error("stopped"))
        @test_throws ErrorException build(() -> (inputs["revision"] = "changed"))
        build(() -> write(output, "three"))
        @test read(output, String) == "three"
    end
end
