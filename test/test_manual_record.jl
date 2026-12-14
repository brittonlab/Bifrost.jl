using Test

# T-GUARDRAIL
#
# docs/manual-record.jl decides whether the manual in docs/build is stale, and a paper's
# render builds the manual only when it is. A scratch repository, with this repository's
# .gitignore and one file of each kind the manual is built from, pins the rule: catches a
# kind of input whose change leaves the manual current, a paper's text, or a page the
# build writes, that makes it stale after every edit or every build, a deleted or added
# input passed over, and a manual built to be served taken for a local one.

include(joinpath(dirname(@__DIR__), "docs", "manual-record.jl"))

# One file of each kind the manual is built from, relative to the repository root.
const _mr_INPUTS = [
    "Project.toml",
    "Manifest.toml",
    "src/Bifrost.jl",
    "src/utils/refs.bib",
    "ext/PlotsRecipesExt.jl",
    "docs/make.jl",
    "docs/src/index.md",
    "docs/src/worked-examples/twist-calibration.jl",
    "test/test_bishop_frame.jl",
    "test/benchmark/cases.jl",
    "test/human/test_helper.jl",
    "publications/2026_julia_release/paper/figures/fiber-workflow.tikz",
    "publications/2026_julia_release/paper/fonts.tex",
    "publications/tools/link-marks.tex",
    "publications/tools/link-anchors.py",
    "publications/tools/headless.jl",
    "publications/paper-x/Project.toml",
    "publications/paper-x/Manifest.toml",
    "publications/paper-x/docs-pages.toml",
    "publications/paper-x/figures/hello.jl",
    "publications/paper-x/figures/data/table.csv",
]
# Files the manual is not built from: a paper's text and its generated inputs, a paper's
# notes and render tooling, other tests, and what the build writes.
const _mr_OTHERS = [
    "publications/paper-x/paper/main.tex",
    "publications/paper-x/paper/sections/model.tex",
    "publications/paper-x/paper/figures/hello.pdf",
    "publications/paper-x/README.md",
    "publications/tools/render.sh",
    "test/ext/runtests.jl",
    "docs/src/worked-examples/twist-calibration.md",
    "docs/src/publications/paper-x/index.md",
]

const _mr_T0 = 1.0e9  # the time every fixture file is set to; arbitrary

function _mr_mtime!(path, t)
    file = Base.Filesystem.open(path, Base.Filesystem.JL_O_WRONLY)
    try
        Base.Filesystem.futime(file, t, t)
    finally
        close(file)
    end
end

# A repository holding the files of `_mr_INPUTS` and `_mr_OTHERS`, committed where git
# does not ignore them, each last changed at `_mr_T0`, and a docs/build whose record says
# that a build of the kind `served` started at `_mr_T0 + 10`.
function _mr_repo(; served = false)
    root = mktempdir()
    cp(joinpath(dirname(@__DIR__), ".gitignore"), joinpath(root, ".gitignore"))
    for file in [_mr_INPUTS; _mr_OTHERS]
        mkpath(dirname(joinpath(root, file)))
        write(joinpath(root, file), file)
    end
    write(joinpath(root, "publications/paper-x/docs-pages.toml"),
          "[source_files]\n\"cases.jl\" = \"test/benchmark/cases.jl\"\n")
    git(args...) = run(`git -C $root -c user.name=test -c user.email=test@example.org
                        -c commit.gpgsign=false $args`)
    git("init", "--quiet")
    git("add", "--all")
    git("commit", "--quiet", "-m", "first")
    foreach(file -> _mr_mtime!(joinpath(root, file), _mr_T0), [_mr_INPUTS; _mr_OTHERS])
    build = mkpath(joinpath(root, "docs", "build"))
    manual_record_write(build, root; served, started = _mr_T0 + 10)
    return root, build
end

@testset "the files the manual is built from (T-GUARDRAIL)" begin
    root, _ = _mr_repo()
    # Catches an input left out of the list, and a paper's text or a written page in it.
    @test manual_inputs(root) == sort(_mr_INPUTS)
end

@testset "a manual just built is current (T-GUARDRAIL)" begin
    root, build = _mr_repo()
    @test manual_stale(root, build) === nothing
    # A paper's text, a file of no input, or a page the build writes under docs/src,
    # changed after the build began.
    for file in _mr_OTHERS
        _mr_mtime!(joinpath(root, file), _mr_T0 + 20)
        @test (file, manual_stale(root, build)) == (file, nothing)
    end
end

@testset "a changed input makes the manual stale (T-GUARDRAIL)" begin
    for file in _mr_INPUTS
        root, build = _mr_repo()
        _mr_mtime!(joinpath(root, file), _mr_T0 + 20)
        @test manual_stale(root, build) == "$file changed since the last build"
    end
    root, build = _mr_repo()
    _mr_mtime!(joinpath(root, "src", "Bifrost.jl"), _mr_T0 + 20)
    _mr_mtime!(joinpath(root, "docs", "make.jl"), _mr_T0 + 30)
    # Names the file changed last.
    @test manual_stale(root, build) == "docs/make.jl changed since the last build, and " *
                                       "1 other files"
end

@testset "an input added or removed makes the manual stale (T-GUARDRAIL)" begin
    root, build = _mr_repo()
    rm(joinpath(root, "docs", "src", "index.md"))
    # Catches a deleted file, which no time stamp shows, passed over.
    @test manual_stale(root, build) == "docs/src/index.md is gone since the last build"

    root, build = _mr_repo()
    mv(joinpath(root, "src", "Bifrost.jl"), joinpath(root, "src", "Renamed.jl"))
    @test manual_stale(root, build) == "src/Renamed.jl is new since the last build"

    root, build = _mr_repo()
    page = joinpath(root, "docs", "src", "new-page.md")
    write(page, "")
    _mr_mtime!(page, _mr_T0)
    # Catches an untracked input, older than the build, passed over.
    @test manual_stale(root, build) == "docs/src/new-page.md is new since the last build"
end

@testset "a manual built to be served, or with no record, is stale (T-GUARDRAIL)" begin
    root, build = _mr_repo(; served = true)
    @test manual_stale(root, build) == "docs/build was built to be served"

    root, build = _mr_repo()
    rm(joinpath(build, MANUAL_RECORD))
    @test manual_stale(root, build) == "docs/build holds no record of a finished build"
end

@testset "restored files with old timestamps (T-GUARDRAIL)" begin
    root, build = _mr_repo()
    file = "src/Bifrost.jl"
    write(joinpath(root, file), "different contents")
    _mr_mtime!(joinpath(root, file), _mr_T0)
    @test manual_stale(root, build) == "$file changed since the last build"
end
