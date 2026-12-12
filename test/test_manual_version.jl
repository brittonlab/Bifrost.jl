using Test

# T-GUARDRAIL
#
# docs/manual-version.jl decides where a commit's manual is published, the path a link
# into it uses, and whether it is published at all. Scratch repositories pin the mapping
# from the release tag on HEAD: catches
# a release folder or link path that drops or garbles part of the version, a non-release
# or pre-release tag taken for a release, and a commit with two release tags published to
# either one silently; and a checkout with uncommitted changes taken as publishable.

include(joinpath(dirname(@__DIR__), "docs", "manual-version.jl"))

function _mv_repo(tags; annotated = String[])
    root = mktempdir()
    git(args...) = run(`git -C $root -c user.name=test -c user.email=test@example.org
                        -c commit.gpgsign=false -c tag.gpgsign=false $args`)
    git("init", "--quiet")
    git("commit", "--quiet", "--allow-empty", "-m", "first")
    foreach(tag -> git("tag", tag), tags)
    foreach(tag -> git("tag", "-a", tag, "-m", tag), annotated)
    return root
end

@testset "manual folder and link path (T-GUARDRAIL)" begin
    root = _mv_repo(String[])
    @test (manual_folder(root), manual_link(root)) == ("draft", "draft")

    root = _mv_repo(["v1.0.0"])
    @test (manual_folder(root), manual_link(root)) == ("v1.0.0", "v1.0")

    root = _mv_repo(String[]; annotated = ["v1.0.2"])
    @test (manual_folder(root), manual_link(root)) == ("v1.0.2", "v1.0")

    root = _mv_repo(["v12.34.56"])
    @test (manual_folder(root), manual_link(root)) == ("v12.34.56", "v12.34")

    root = _mv_repo(["publication2026julia-release", "v1.1.0-rc1", "v1.1"])
    @test (manual_folder(root), manual_link(root)) == ("draft", "draft")

    root = _mv_repo(["publication2026julia-release", "v1.1.0"])
    @test (manual_folder(root), manual_link(root)) == ("v1.1.0", "v1.1")

    root = _mv_repo(["v1.0.0", "v1.1.0"])
    @test_throws ManualVersionError manual_folder(root)
    @test_throws ManualVersionError manual_link(root)
    err = try
        manual_folder(root)
    catch e
        e
    end
    @test sort(err.tags) == ["v1.0.0", "v1.1.0"]
end

@testset "a commit that cannot be published is refused (T-GUARDRAIL)" begin
    # Catches a publish of a checkout whose files differ from any commit. A scratch
    # remote skips the check of origin, which needs the network.
    root = _mv_repo(String[])
    remote = joinpath(mktempdir(), "site.git")
    @test manual_publish_refusal(root, remote) === nothing
    # A pushed commit in a different repository cannot satisfy a GitHub source link.
    run(`git -C $root remote add origin https://github.com/other/Bifrost.jl.git`)
    for site in (MANUAL_REMOTE_DEFAULT, "https://github.com/brittonlab/Bifrost.jl-docs")
        @test occursin("brittonlab/Bifrost.jl", manual_publish_refusal(root, site))
    end
    @test github_repository("git@github.com:brittonlab/Bifrost.jl.git") ==
          github_repository("https://github.com/brittonlab/Bifrost.jl") ==
          "brittonlab/bifrost.jl"
    write(joinpath(root, "untracked.txt"), "x")
    refusal = manual_publish_refusal(root, remote)
    @test startswith(refusal, "uncommitted changes in $root")
    @test occursin("?? untracked.txt", refusal)
end
