# The last step of a publish, which docs/publish.sh runs and a user does not: put the
# annotated PDF of every paper into docs/build, beside the paper's page, and push
# docs/build to BIFROST_DOCS_REMOTE, by default the public brittonlab/Bifrost.jl-docs,
# into the folder docs/manual-version.jl names.
#
#   julia --project=docs docs/publish-push.jl
#
# It refuses a commit that cannot be published, a manual in docs/build not built to be
# served, and a paper whose paper/build/main.pdf was not rendered after that manual was.
# It then rewrites the AI name in the messages of Pluto's frontend, and refuses a site or
# a commit message that names an AI (docs/publish-site.jl).

using Documenter

include("manual-version.jl")
include("manual-record.jl")
include("publication-pdf.jl")
include("publish-site.jl")

const REPO_ROOT = dirname(@__DIR__)
const BUILD = joinpath(@__DIR__, "build")
const REMOTE = manual_remote()

function stage_manual(; working_tree = false)
    record = joinpath(BUILD, MANUAL_RECORD)
    readline(record) == "served true" ||
        error("docs/publish-push.jl: $BUILD was not built to be served; rebuild with " *
              "`docs/render.sh`")
    papers = publication_papers(REPO_ROOT)
    for paper in papers
        pdf = joinpath(REPO_ROOT, "publications", paper, "paper", "build", "main.pdf")
        isfile(pdf) && mtime(pdf) > mtime(record) ||
            error("docs/publish-push.jl: publications/$paper has no PDF rendered against " *
                  "the manual in $BUILD; rebuild with `docs/render.sh`")
        cp(pdf, joinpath(BUILD, publication_pdf(paper)); force = true)
    end
    println("Rewrote ", pluto_frontend_rewrite!(BUILD), " AI name(s) in Pluto's frontend")
    # deploydocs writes this script when it installs the site. Stage it for link checks.
    folder = manual_folder(REPO_ROOT)
    Documenter.HTMLWriter.generate_siteinfo_file(BUILD, folder, folder == MANUAL_DRAFT)
    # The commit message Documenter's deploydocs writes.
    message = "build based on " * readchomp(`git -C $REPO_ROOT rev-parse --short HEAD`)
    refusal = publish_site_refusal(BUILD, message)
    refusal === nothing || error("docs/publish-push.jl: ", refusal)
    paths = unique([folder, manual_link(REPO_ROOT)])
    flags = [string("--folder=", path) for path in paths]
    working_tree && push!(flags, "--working-tree")
    checker = joinpath(@__DIR__, "check-links.py")
    run(`python3 $checker $flags $BUILD $(publication_pdf.(papers))`)
    return record
end

# Pushes with the git credentials of this machine, to a folder of its choosing; Documenter
# by itself deploys only from a CI service.
struct ManualPublish <: Documenter.DeployConfig
    folder::String
    remote::String
end
Documenter.deploy_folder(cfg::ManualPublish; repo, branch, kwargs...) =
    Documenter.DeployDecision(; all_ok = true, branch, repo, subfolder = cfg.folder)
Documenter.authentication_method(::ManualPublish) = Documenter.HTTPS
Documenter.authenticated_repo_url(cfg::ManualPublish) = cfg.remote

function deploy_manual(remote, folder, record; archive = nothing)
    held = read(record)
    rm(record)
    try
        deploydocs(;
            root = @__DIR__,
            repo = "github.com/brittonlab/Bifrost.jl-docs.git",
            branch = "main",
            devbranch = "main",
            devurl = MANUAL_DRAFT,
            versions = ["stable" => "v^", "v#.#", MANUAL_DRAFT => MANUAL_DRAFT],
            deploy_config = ManualPublish(folder, remote),
            archive = archive,
        )
    finally
        write(record, held)
    end
end

function preview_manual()
    record = stage_manual(; working_tree = true)
    folder = manual_folder(REPO_ROOT)
    preview = mkpath(joinpath(@__DIR__, "preview"))
    source = REMOTE == MANUAL_REMOTE_DEFAULT ?
        "https://github.com/brittonlab/Bifrost.jl-docs.git" : REMOTE
    mktempdir() do tmp
        mirror = joinpath(tmp, "site.git")
        run(`git clone --quiet --bare $source $mirror`)
        archive = joinpath(tmp, "site.tar")
        deploy_manual(mirror, folder, record; archive)
        if !isfile(archive)
            # Documenter writes no archive when its output matches the published tree.
            run(`git --git-dir=$mirror archive -o $archive main`)
        end
        mktempdir(preview) do staging
            site = mkdir(joinpath(staging, "site"))
            run(`tar -xf $archive -C $site`)
            mv(site, joinpath(preview, "Bifrost.jl-docs"); force = true)
        end
    end
    println(joinpath(preview, "Bifrost.jl-docs", folder, "index.html"))
end

function publish_manual()
    record = stage_manual()
    refusal = manual_publish_refusal(REPO_ROOT, REMOTE)
    refusal === nothing || error("docs/publish-push.jl: ", refusal)
    folder = manual_folder(REPO_ROOT)
    deploy_manual(REMOTE, folder, record)
    papers = length(publication_papers(REPO_ROOT))
    if REMOTE == MANUAL_REMOTE_DEFAULT
        println("Published the manual, with the PDF of ", papers, " papers; in about a ",
                "minute it is at https://brittonlab.github.io/Bifrost.jl-docs/",
                manual_link(REPO_ROOT), "/")
    else
        println("Published the manual, with the PDF of ", papers, " papers, to ", folder,
                "/ of ", REMOTE)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    if ARGS == ["--check-only"]
        preview_manual()
    elseif isempty(ARGS)
        publish_manual()
    else
        error("unknown arguments: $ARGS")
    end
end
