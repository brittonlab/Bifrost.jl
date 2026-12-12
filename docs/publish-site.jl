# What a publish does to the built site, and checks, before it pushes. Pluto's bundled
# frontend names an AI in a message, and `pluto_frontend_rewrite!` rewrites that word.
# `publish_site_refusal` then runs tools/check-ai-mentions.py, which holds every rule, on
# the site and on the commit message. The check skips a run of 256 base64 characters or
# more, such as the copy of a notebook's source that its page embeds; the tree scan checks
# that source.
#
# docs/publish-push.jl and test/test_publish_site.jl include this file. It loads no
# package.

const PUBLISH_DETECTOR = normpath(@__DIR__, "..", "tools", "check-ai-mentions.py")
# Where the site serves Pluto's frontend, relative to the build.
const PLUTO_FRONTEND_SITE = joinpath("publications", "pluto-frontend")
# The word rewritten, only between spaces, as in a message. Any other occurrence, such as
# part of an identifier, is left for the check to refuse.
const PLUTO_AI_WORD = r"(?<= )ChatGPT(?= )"
const PLUTO_AI_NEUTRAL = "AI provider"

"""
    pluto_frontend_rewrite!(site) -> Int

Replace, in the text files under `publications/pluto-frontend` of the built `site`, the AI
name that Pluto's frontend shows in a message with a neutral word. The return value is
the number of replacements. A binary file, one with a NUL byte in its first 8000 bytes,
is left as it is.
"""
function pluto_frontend_rewrite!(site)
    replaced = 0
    frontend = joinpath(site, PLUTO_FRONTEND_SITE)
    isdir(frontend) || return replaced
    for (dir, _, files) in walkdir(frontend), file in files
        path = joinpath(dir, file)
        islink(path) && continue
        bytes = read(path)
        0x00 in view(bytes, 1:min(length(bytes), 8000)) && continue
        text = String(bytes)
        isvalid(text) || continue
        found = count(PLUTO_AI_WORD, text)
        found == 0 && continue
        # The copy of Pluto's asset can be read-only. Replace only the staged copy.
        mktemp(dir) do tmp, io
            write(io, replace(text, PLUTO_AI_WORD => PLUTO_AI_NEUTRAL))
            close(io)
            chmod(tmp, filemode(path) & 0o777)
            Base.Filesystem.rename(tmp, path)
        end
        replaced += found
    end
    return replaced
end

"""
    publish_site_refusal(site, message) -> Union{String,Nothing}

Return why the built `site`, or the commit `message` that publishes it, cannot be
published, as the report of tools/check-ai-mentions.py, or `nothing` when both pass.
"""
function publish_site_refusal(site, message)
    reports = String[]
    mktemp() do path, io
        write(io, message)
        close(io)
        for (what, args) in (("the site", ["--site", site]),
                             ("the commit message", ["--text", path]))
            out = IOBuffer()
            proc = run(pipeline(ignorestatus(`$PUBLISH_DETECTOR $args`);
                                stdout = out, stderr = out))
            proc.exitcode == 0 ||
                push!(reports, string(what, " fails the check:\n", String(take!(out))))
        end
    end
    return isempty(reports) ? nothing : join(reports)
end
