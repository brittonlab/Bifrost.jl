using Test

# T-GUARDRAIL
#
# Every paper under publications/ renders with the same local options, because only
# publications/tools/render.sh reads the options: each paper's paper/tools/render.sh is
# one and the same file, and its paper/tools/hooks.sh defines steps, not options. Catches
# a paper whose renderer drifts from the shared one: a wrapper edited in one paper, a
# paper with no wrapper, and a hooks file that reads the command's arguments or handles
# an option of its own.

const _pr_PUBLICATIONS = joinpath(dirname(@__DIR__), "publications")

# The papers: each folder under publications/ that holds a docs-pages.toml.
const _pr_PAPERS = filter(readdir(_pr_PUBLICATIONS)) do name
    isfile(joinpath(_pr_PUBLICATIONS, name, "docs-pages.toml"))
end

# The lines of a hooks file that read the arguments of the command sourcing it: outside a
# function body, a positional parameter, `$@`, `$*`, `$#`, or `shift`; anywhere, `getopts`
# or a literal option such as `--figures`. A function's own `$1` is its argument.
function _pr_option_lines(text)
    found, depth = String[], 0
    for (number, line) in enumerate(split(text, '\n'))
        code = replace(line, r"(^|\s)#.*" => "")
        top = depth == 0 && !occursin(r"^\s*[A-Za-z_][A-Za-z0-9_]*\s*\(\)\s*\{", code)
        if (top && occursin(r"\$\{?[0-9@*#]|\bshift\b", code)) ||
           occursin(r"\bgetopts\b|(^|[\s\"'(])--[A-Za-z]", code)
            push!(found, "$number: $line")
        end
        depth += count('{', code) - count('}', code)
    end
    return found
end

@testset "every paper renders with the shared options (T-GUARDRAIL)" begin
    @test _pr_PAPERS ⊇ ["2026_julia_release", "demo"]
    wrappers = [joinpath(_pr_PUBLICATIONS, p, "paper", "tools", "render.sh")
                for p in _pr_PAPERS]
    @test all(isfile, wrappers)
    # Catches one paper's wrapper edited apart from the others.
    texts = read.(wrappers, String)
    @test all(==(first(texts)), texts)
    for paper in _pr_PAPERS
        hooks = joinpath(_pr_PUBLICATIONS, paper, "paper", "tools", "hooks.sh")
        @test isfile(hooks)
        @test (paper, _pr_option_lines(read(hooks, String))) == (paper, String[])
    end
end

@testset "paper renderers cannot publish the site (T-GUARDRAIL)" begin
    for paper in _pr_PAPERS
        wrapper = joinpath(_pr_PUBLICATIONS, paper, "paper", "tools", "render.sh")
        # A regression must stop before it can run the real documentation build.
        render = addenv(`bash $wrapper`, "JULIA_BIN" => "false")
        entry = relpath(wrapper, dirname(_pr_PUBLICATIONS))
        help = read(Cmd(`bash $entry --help`; dir = dirname(_pr_PUBLICATIONS)), String)
        @test occursin("Usage: $entry ", help)
        @test !occursin("--publish", help)
        cmd = pipeline(ignorestatus(`$render --publish`); stderr = devnull)
        @test run(cmd).exitcode == 2
    end
end

@testset "a hooks file that reads options is found (T-GUARDRAIL)" begin
    # The check itself: a function's arguments pass, the command's do not.
    @test isempty(_pr_option_lines("""
        f() {
          python3 "\$1/x.py" "\$2"
        }
        extra_texinputs=\$paper/revtex
        """))
    @test length(_pr_option_lines("""
        case "\$1" in
          --fast) fast=true ;;
        esac
        """)) == 2
    @test length(_pr_option_lines("[[ \$# -gt 0 ]] && shift")) == 1
end

@testset "fast preview needs only the bibliography and LaTeX (T-GUARDRAIL)" begin
    mktempdir() do root
        run(`git init -q $root`)
        tools = mkpath(joinpath(root, "publications", "tools"))
        for file in ("render.sh", "render-steps.sh", "render-progress.sh")
            cp(joinpath(_pr_PUBLICATIONS, "tools", file), joinpath(tools, file))
        end
        paper = joinpath(root, "publications", "fixture", "paper")
        hooks = mkpath(joinpath(paper, "tools"))
        wrapper = joinpath(hooks, "render.sh")
        cp(joinpath(_pr_PUBLICATIONS, "demo", "paper", "tools", "render.sh"), wrapper)
        write(joinpath(hooks, "hooks.sh"), raw"""
            paper_inputs() { return 1; }
            paper_bibliography() { echo "updated" > "$1/references.bib"; }
            """)
        write(joinpath(paper, "main.tex"), "")
        # No docs tree, figure inputs, or link-checking tools exist in the fixture.
        bin = mkpath(joinpath(root, "bin"))
        latexmk = joinpath(bin, "latexmk")
        write(latexmk, raw"""#!/bin/sh
            test -s references.bib || exit 1
            printf '%s\n' "$@" > latex-args
            """)
        chmod(latexmk, 0o755)
        cmd = addenv(`bash $wrapper --fast`, "JULIA_BIN" => "false",
                     "PATH" => bin * ":" * ENV["PATH"])
        @test success(pipeline(cmd; stdout = devnull))
        args = readlines(joinpath(paper, "latex-args"))
        @test "-usepretex=\\def\\journaledition{}" in args
        @test !ispath(joinpath(root, "docs"))
        for conflict in (`$cmd --rebuild`, addenv(cmd, "BIFROST_PUBLISH_RENDER" => "1"))
            @test run(pipeline(ignorestatus(conflict); stderr = devnull)).exitcode == 2
        end
    end
end
