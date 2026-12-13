# Run with julia --project=docs docs/test-example-cache.jl.
using Test, Documenter
include("build-cache.jl")
include("example-cache.jl")
include("example-figures.jl")

@testset "cached Documenter examples (T-GUARDRAIL)" begin
    mktempdir() do root
        mkpath(joinpath(root, "src"))
        page = joinpath(root, "src", "index.md")
        counter = joinpath(root, "runs")
        # A file outside the build survives Documenter's cleaning of the output.
        write(page, """
        # First

        ```@setup test
        x = 4
        open(io -> println(io, x), $(repr(counter)), "a")
        struct Figure
            extra::String
        end
        Base.show(io::IO, ::MIME"image/svg+xml", ::Figure) = print(io, "<svg></svg>")
        Base.show(io::IO, ::MIME"text/html", f::Figure) =
            print(io, "<img src=\\"data:image/png;base64,AAAA\\" />", f.extra)
        ```

        ```@example test
        x += 3
        ```

        ```@repl test
        x + 1
        ```

        ```@example test
        Figure("")
        ```

        ```@example test
        Figure("<button>Reset</button>")
        ```
        """)
        function build()
            format = Documenter.HTML(; prettyurls = false, repolink = nothing,
                                     edit_link = nothing, inventory_version = "1")
            makedocs(; root, sitename = "test", remotes = nothing, format,
                     doctest = false)
            ExampleCache.finish()
            return read(joinpath(root, "build", "index.html"), String)
        end
        original = build()
        # A small PNG wrapper would win over SVG under Documenter's size threshold.
        @test occursin("data:image/svg+xml", original)
        @test occursin("<button>Reset</button>", original)
        @test readlines(counter) == ["4"]
        @test build() == original
        @test readlines(counter) == ["4"]
        write(page, replace(read(page, String), "First" => "Second"))
        @test occursin("Second", build())
        @test readlines(counter) == ["4"]
        write(page, replace(read(page, String), "x += 3" => "x += 5"))
        changed = build()
        @test readlines(counter) == ["4", "4"]
        ExampleCache.REUSE[] = false
        @test build() == changed
        @test readlines(counter) == ["4", "4", "4"]
    end
end
