# Where the manual built from a commit lives on the published site, from the release tag
# on the commit: a tag of exactly the form vMAJOR.MINOR.PATCH. A release publishes to its
# own folder, v1.0.1, and is linked through the path of its minor version, v1.0, which
# the site points at the newest patch of that line. A commit with no release tag
# publishes to, and is linked at, draft. `manual_publish_refusal` says when a commit
# cannot be published at all.
#
#   julia --startup-file=no docs/manual-version.jl folder       # prints v1.0.1, or draft
#   julia --startup-file=no docs/manual-version.jl link         # prints v1.0, or draft
#   julia --startup-file=no docs/manual-version.jl publishable  # prints where the commit
#                                                                # goes, or fails saying
#                                                                # why it cannot
#
# docs/make.jl and test/test_manual_version.jl include this file. It loads no package.

const MANUAL_RELEASE_TAG = r"^v(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$"
const MANUAL_DRAFT = "draft"
const MANUAL_REMOTE_DEFAULT = "git@github.com:brittonlab/Bifrost.jl-docs.git"

function github_repository(url)
    pattern = r"^(?:https://|ssh://git@|git@)github\.com[/:]([^/]+/[^/]+?)(?:\.git)?/?$"i
    name = match(pattern, url)
    return isnothing(name) ? nothing : lowercase(name[1])
end

"""
    manual_remote() -> String

Return the git remote a publish pushes to: `BIFROST_DOCS_REMOTE`, a URL or a local path,
or by default the public brittonlab/Bifrost.jl-docs.
"""
manual_remote() = get(ENV, "BIFROST_DOCS_REMOTE", MANUAL_REMOTE_DEFAULT)

"""
    ManualVersionError(commit, tags)

A commit carries more than one release tag, so the manual built from it has no single
folder.
"""
struct ManualVersionError <: Exception
    commit::String
    tags::Vector{String}
end

Base.showerror(io::IO, e::ManualVersionError) =
    print(io, "ManualVersionError: commit ", e.commit, " carries several release tags, ",
          join(e.tags, ", "), "; its manual has no single folder")

"""
    manual_release_tag(root) -> Union{String,Nothing}

Return the release tag on the commit checked out in the git repository `root`, or
`nothing` when it carries none.
"""
function manual_release_tag(root)
    tags = filter(contains(MANUAL_RELEASE_TAG),
                  readlines(`git -C $root tag --points-at HEAD`))
    length(tags) > 1 &&
        throw(ManualVersionError(readchomp(`git -C $root rev-parse HEAD`), tags))
    return isempty(tags) ? nothing : only(tags)
end

"""
    manual_folder(root) -> String

Return the folder of the published site that the manual built from `root`'s checked-out
commit is written to: its release tag, or `draft`.
"""
function manual_folder(root)
    tag = manual_release_tag(root)
    return tag === nothing ? MANUAL_DRAFT : tag
end

"""
    manual_link(root) -> String

Return the path of the published site that a link into the manual built from `root`'s
checked-out commit uses: the minor version of its release tag, or `draft`.
"""
function manual_link(root)
    tag = manual_release_tag(root)
    tag === nothing && return MANUAL_DRAFT
    major, minor, _ = match(MANUAL_RELEASE_TAG, tag).captures
    return "v$major.$minor"
end

"""
    manual_publish_refusal(root, remote) -> Union{String,Nothing}

Return why the manual of the commit checked out in the git repository `root` cannot be
published to `remote`, or `nothing` when it can. Every published manual traces to a
commit, so the checkout has no uncommitted changes; and, for the default remote, a branch
or tag of `origin` contains the commit, because every source link on the site points at
it on GitHub.
"""
function manual_publish_refusal(root, remote)
    changes = readchomp(`git -C $root status --porcelain`)
    isempty(changes) || return "uncommitted changes in $root; every published manual " *
                               "traces to a commit:\n" * changes
    github_repository(remote) == github_repository(MANUAL_REMOTE_DEFAULT) || return nothing
    origin = readchomp(`git -C $root remote get-url origin`)
    github_repository(origin) == "brittonlab/bifrost.jl" ||
        return "source links require origin to point to brittonlab/Bifrost.jl on GitHub"
    # The commits of origin's branches and tags that this clone holds. HEAD is published
    # only if one of them reaches it.
    tips = first.(split.(readlines(`git -C $root ls-remote --heads --tags origin`)))
    check = "--batch-check=%(objecttype) %(objectname)"
    typed = readlines(pipeline(`git -C $root cat-file $check`;
                               stdin = IOBuffer(join(tips, "\n"))))
    held = [last(split(line)) for line in typed if startswith(line, "commit ")]
    unreached = readchomp(`git -C $root rev-list -1 HEAD --not $held`)
    isempty(unreached) && return nothing
    return "no branch or tag of origin contains HEAD, $unreached; push it, or fetch " *
           "origin, before publishing"
end

if abspath(PROGRAM_FILE) == @__FILE__
    root = dirname(@__DIR__)
    if ARGS == ["folder"]
        println(manual_folder(root))
    elseif ARGS == ["link"]
        println(manual_link(root))
    elseif ARGS == ["publishable"]
        refusal = manual_publish_refusal(root, manual_remote())
        refusal === nothing || (println(stderr, "manual-version: ", refusal); exit(1))
        println("commit ", readchomp(`git -C $root rev-parse --short HEAD`),
                " publishes to ", manual_folder(root), "/ of ", manual_remote())
    else
        error("usage: julia docs/manual-version.jl folder|link|publishable; got " *
              "arguments $ARGS")
    end
end
