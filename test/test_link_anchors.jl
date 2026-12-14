using Test

# T-GUARDRAIL
#
# publications/tools/link-anchors.py resolves the marks of a paper's TeX through the
# manual's objects.inv, and the annotated PDF links only to what it resolves. These tests
# run it with python3 on small fixtures: a list of inventory entries, and a paper of a few
# lines with an inventory written beside it. They pin the rules a paper relies on: which
# documented method a hint picks, the slug of a test title, and that a paper with a mark
# that does not resolve gets no table at all.

const _la_TOOL = joinpath(dirname(@__DIR__), "publications", "tools", "link-anchors.py")

# `_test_label`, the rule by which the docs build labels a test's entry.
include(joinpath(dirname(@__DIR__), "docs", "publication-labels.jl"))

# Runs `code` with the tool loaded as `la`; the return value is what it prints.
function _la_python(code, args...)
    prelude = """
        import importlib.util, sys
        spec = importlib.util.spec_from_file_location("la", sys.argv[1])
        la = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(la)
        """
    return readchomp(`python3 -c $(prelude * code) $_la_TOOL $args`)
end

# Several documented methods of one name, a constructor beside its type's docstring, a
# name that is a prefix of another, a type that is a prefix of another, and two
# signatures of which one is a prefix of the other.
const _la_ENTRIES = [
    "Bifrost.FiberPath.generator_K-Tuple{Fiber, Real}",
    "Bifrost.FiberPath.generator_K-Tuple{Fiber, StepIndexCrossSection, Real}",
    "Bifrost.FiberPath.generator_K-Tuple{Fiber, StepIndexCrossSection, Real}-api-observables",
    "Bifrost.FiberPath.generator_Kω-Tuple{Fiber, Real}",
    "Bifrost.FiberPath.temperature",
    "Bifrost.FiberPath.temperature-api-observables",
    "Bifrost.FiberCS.StepIndexCrossSection",
    "Bifrost.FiberCS.StepIndexCrossSection-Tuple{Real}",
    "Bifrost.PathIntegral.solve-Tuple{FiberModel, Real}",
    "Bifrost.PathIntegral.solve-Tuple{Fiber}",
    "Bifrost.FiberPath.phase-Tuple{Fiber, Real}",
    "Bifrost.FiberPath.phase-Tuple{Fiber, Real, Real}",
]

# The entry `\src[hint]{name}` resolves to, or the first line of the error it raises.
_la_resolved(name, hint = "") = _la_python("""
    entries = [(e, "jl:method", "api.html#" + e) for e in sys.argv[2].split("|")]
    mark = la.Mark("src", sys.argv[4], sys.argv[3], "paper/main.tex:1")
    try:
        print(la.resolve_api(entries, mark).removeprefix("api.html#"))
    except la.MarkError as error:
        print(str(error).splitlines()[0])
    """, join(_la_ENTRIES, "|"), name, hint)

@testset "a hint picks one documented method (T-GUARDRAIL)" begin
    # A cross-listing also has an inventory entry, for both bindings and methods.
    @test _la_resolved("temperature") == "Bifrost.FiberPath.temperature"
    # Catches an unhinted name with several methods resolved to one of them.
    @test _la_resolved("generator_K") ==
          "paper/main.tex:1: \\src{generator_K}: 2 of 2 docstrings match"
    # Catches a `var::Type` hint matched as a substring, or against the wrong methods.
    @test _la_resolved("generator_K", "xs::StepIndexCrossSection") ==
          "Bifrost.FiberPath.generator_K-Tuple{Fiber, StepIndexCrossSection, Real}"
    @test _la_resolved("solve", "f::Fiber") == "Bifrost.PathIntegral.solve-Tuple{Fiber}"
    # Catches an exact signature losing to the word match, which takes both methods.
    @test _la_resolved("phase", "Fiber, Real") ==
          "Bifrost.FiberPath.phase-Tuple{Fiber, Real}"
    @test _la_resolved("phase", "Fiber, Real, Real") ==
          "Bifrost.FiberPath.phase-Tuple{Fiber, Real, Real}"
    @test _la_resolved("generator_K", "Fiber, Real") ==
          "Bifrost.FiberPath.generator_K-Tuple{Fiber, Real}"
    # Catches a hint that picks several methods, or none, passed over silently.
    @test _la_resolved("generator_K", "Real") ==
          "paper/main.tex:1: \\src[Real]{generator_K}: " *
          "2 of 2 docstrings match the hint 'Real'"
    @test _la_resolved("generator_K", "Rotator") ==
          "paper/main.tex:1: \\src[Rotator]{generator_K}: " *
          "0 of 2 docstrings match the hint 'Rotator'"
    # Catches `struct` taking a constructor's docstring for the type's.
    @test _la_resolved("StepIndexCrossSection", "struct") ==
          "Bifrost.FiberCS.StepIndexCrossSection"
end

@testset "the label of a cited test (T-GUARDRAIL)" begin
    fragments = ["Tomita and Chiao 1986 Fig. 3 rotation", "  (T, e1, e2) orthonormal!! ",
                 "3.6 mol", "Ünïcode—dash"]
    labels = split(_la_python("""
        for fragment in sys.argv[2:]:
            print(la.test_label("paper-x", "test_a.b.jl", fragment))
        """, fragments...), "\n")
    # Catches a slug that keeps a character an address or a TeX table cannot hold.
    @test labels == "paper-x-test-test_a.b-" .* [
        "tomita-and-chiao-1986-fig-3-rotation", "t-e1-e2-orthonormal", "3-6-mol",
        "n-code-dash"]
    # The docs build writes each label of a Tests page with a rule of its own. Catches a
    # change to one rule without the other, which leaves every \srctest mark unresolved.
    @test _test_label.("paper-x", "test_a.b.jl", fragments) == labels
end

# A paper with the given body under `\begin{document}`, and the fixture inventory, at
# version 1.0.2, of its manual. A mark in the preamble or a comment is not a mark.
function _la_paper(body)
    root = joinpath(mktempdir(), "paper-x")
    mkpath(joinpath(root, "paper"))
    write(joinpath(root, "paper", "main.tex"), """
        \\documentclass{article}
        \\newcommand{\\example}{\\src{not_a_mark}}
        \\begin{document}
        $body
        % \\src{commented_out}.
        \\end{document}
        """)
    write(joinpath(root, "docs-pages.toml"), """
        [[float]]
        source = "figures/hello.jl"
        """)
    _la_python("""
        import zlib
        lines = []
        for name in sys.argv[3].split("|"):
            lines.append(f"{name} jl:method 1 api.html#\$ -")
        lines.append("paper-x-figures std:label -1 publications/paper-x/index.html#\$ -")
        with open(sys.argv[2], "wb") as f:
            f.write(b"# Sphinx inventory version 2\\n# Project: Bifrost\\n"
                    b"# Version: 1.0.2\\n# The remainder of this file is compressed.\\n")
            f.write(zlib.compress("\\n".join(lines).encode()))
        """, joinpath(root, "objects.inv"), join(_la_ENTRIES, "|"))
    return root
end

function _la_run(root, args...)
    err = IOBuffer()
    cmd = `python3 $_la_TOOL $root --inventory $(joinpath(root, "objects.inv"))
           --base file:///site/ $args`
    ok = success(pipeline(cmd; stdout = devnull, stderr = err))
    return ok, String(take!(err))
end

@testset "an unresolved mark leaves no table (T-GUARDRAIL)" begin
    table = ["paper", "link-anchors.tex"]
    root = _la_paper("""
        A sentence\\src{generator_K}.
        Another\\docapi[struct]{StepIndexCrossSection}.
        A clause\\src[Fiber, Real]{generator_K} and the rest.
        \\srcdemo{hello.jl,absent.jl}""")
    # A table from an earlier run, which a failed run must not leave for LaTeX to read.
    write(joinpath(root, table...), "stale")
    ok, err = _la_run(root)
    # Catches an unresolved or ambiguous mark written to the table, or a run that stops
    # at the first error and hides the rest.
    @test !ok
    @test !isfile(joinpath(root, table...))
    @test occursin("3 marks do not resolve", err)
    @test occursin("paper/main.tex:4: \\src{generator_K}: 2 of 2 docstrings match", err)
    @test occursin("    Bifrost.FiberPath.generator_K-Tuple{Fiber, " *
                   "StepIndexCrossSection, Real}", err)
    @test occursin("paper/main.tex:6: \\src[Fiber, Real]{generator_K}: an inline mark " *
                   "closes its sentence", err)
    @test occursin("paper/main.tex:7: \\srcdemo{absent.jl}: " *
                   "0 sources named 'absent.jl' in docs-pages.toml", err)
    @test !occursin("not_a_mark", err) && !occursin("commented_out", err)

    root = _la_paper("""
        A sentence\\src[xs::StepIndexCrossSection]{generator_K}.
        Another\\docapi[struct]{StepIndexCrossSection}.
        \\srcdemo{hello.jl}""")
    ok, err = _la_run(root)
    @test ok
    written = readlines(joinpath(root, table...))
    @test written[3] == "\\linkbase{file:///site/}"
    @test written[4:end] == [
        "\\linkanchor[struct]{api}{StepIndexCrossSection}" *
        "{\\srcpiece{StepIndexCrossSection}}" *
        "{api.html\\#Bifrost.FiberCS.StepIndexCrossSection}",
        "\\linkanchor[xs::StepIndexCrossSection]{api}{generator_K}" *
        "{\\srcpiece{generator\\_}\\srcbreak\\srcpiece{K}}{api.html\\#Bifrost.FiberPath." *
        "generator_K-Tuple\\%7BFiber\\%2C\\%20StepIndexCrossSection\\%2C\\%20Real\\%7D}",
        "\\linkanchor{demo}{hello.jl}{\\srcpiece{hello.jl}}" *
        "{publications/paper-x/notebooks/hello.html}",
    ]
    # Catches a table checked against an inventory of another minor version.
    @test first(_la_run(root, "--check", "--release-line", "v1.0"))
    ok, err = _la_run(root, "--check", "--release-line", "v1.1")
    @test !ok && occursin("is of version 1.0.2, not of the v1.1 line", err)
end

@testset "a notebook link must open its HTML file (T-GUARDRAIL)" begin
    root = _la_paper("\\srcdemo{hello.jl}")
    site = mktempdir()
    dir = mkpath(joinpath(site, "publications", "paper-x", "notebooks"))
    write(joinpath(dir, "index.html"), "<h2 id=\"paper-x-hello\">Hello</h2>")
    ok, err = _la_run(root, "--html", site)
    @test !ok
    @test occursin("demo hello.jl [] -> publications/paper-x/notebooks/hello.html", err)
    @test !isfile(joinpath(root, "paper", "link-anchors.tex"))
    write(joinpath(dir, "hello.html"), "<html>Hello</html>")
    @test first(_la_run(root, "--html", site))
    # Two figures can share a notebook. Two notebooks cannot share a target.
    manifest = joinpath(root, "docs-pages.toml")
    entry = read(manifest, String)
    write(manifest, entry, entry)
    @test first(_la_run(root, "--html", site))
    write(manifest, entry, replace(entry, "figures/" => "other/"))
    ok, err = _la_run(root, "--html", site)
    @test !ok && occursin("2 sources named 'hello.jl' in docs-pages.toml", err)
end

@testset "a paper links its declared sources (T-GUARDRAIL)" begin
    root = _la_paper(raw"The \filelink{cases.jl}{scenario definitions}.")
    site = mktempdir()
    file = joinpath(site, "publications", "paper-x", "sources", "cases.jl")
    mkpath(dirname(file))
    write(file, "# case definitions\n")
    @test !first(_la_run(root, "--html", site))
    open(joinpath(root, "docs-pages.toml"), "a") do io
        println(io, "\n[source_files]\n\"cases.jl\" = \"test/benchmark/cases.jl\"")
    end
    @test first(_la_run(root, "--html", site))
    rm(file)
    @test !first(_la_run(root, "--html", site))
end
