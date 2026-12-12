using Test

# T-GUARDRAIL
#
# Before a publish pushes, docs/publish-site.jl rewrites the AI name in the messages of
# Pluto's frontend and has tools/check-ai-mentions.py check the built site and the commit
# message. A small site pins it: catches a rewrite that misses a message, reaches outside
# the frontend or rewrites an identifier, and a check that lets through a name anywhere
# else, the probe host outside the frontend, or a commit message naming an AI.

include(joinpath(dirname(@__DIR__), "docs", "publish-site.jl"))

const _ps_PROBE = "fetch(\"https://chat.openai.com/favicon.ico\")"
const _ps_MESSAGE = "build based on 0a1b2c3"

# A built site whose Pluto frontend names the AI in two messages, in two files.
function _ps_site(extra = Pair{String,String}[])
    site = mktempdir()
    files = [
        "index.html" => "<p>The manual.</p>\n",
        "publications/pluto-frontend/editor.js" =>
            "$_ps_PROBE;\nwarn(\"Unable to access ChatGPT domain.\");\n",
        "publications/pluto-frontend/frontend.js" => "warn(\"No ChatGPT key\");\n",
        extra...,
    ]
    for (path, text) in files
        mkpath(dirname(joinpath(site, path)))
        write(joinpath(site, path), text)
    end
    return site
end

_ps_read(site, path) = read(joinpath(site, path), String)

@testset "the frontend's messages are rewritten, and the site passes (T-GUARDRAIL)" begin
    site = _ps_site()
    # Pluto's bundled assets can retain their read-only package permissions.
    editor = joinpath(site, "publications/pluto-frontend/editor.js")
    chmod(editor, 0o444)
    @test publish_site_refusal(site, _ps_MESSAGE) isa String
    @test pluto_frontend_rewrite!(site) == 2
    @test filemode(editor) & 0o777 == 0o444
    @test _ps_read(site, "publications/pluto-frontend/editor.js") ==
          "$_ps_PROBE;\nwarn(\"Unable to access AI provider domain.\");\n"
    @test _ps_read(site, "publications/pluto-frontend/frontend.js") ==
          "warn(\"No AI provider key\");\n"
    @test publish_site_refusal(site, _ps_MESSAGE) === nothing
    @test pluto_frontend_rewrite!(site) == 0
    @test pluto_frontend_rewrite!(mktempdir()) == 0
end

@testset "what the rewrite leaves stops the publish (T-GUARDRAIL)" begin
    # The same word outside the frontend, and as part of an identifier inside it.
    for (path, text) in ["notes.html" => "<p>No ChatGPT here.</p>\n",
                         "publications/pluto-frontend/x.js" => "useChatGPT();\n",
                         "publications/pluto-frontend/y.js" => "o.ChatGPT = 1;\n"]
        site = _ps_site([path => text])
        @test pluto_frontend_rewrite!(site) == 2
        @test _ps_read(site, path) == text
        refusal = publish_site_refusal(site, _ps_MESSAGE)
        @test refusal isa String && occursin("$path:1: ai-name", refusal)
    end
end

@testset "a name elsewhere, or the probe host, stops the publish (T-GUARDRAIL)" begin
    for (path, text, rule) in [
        ("index.html", "<p>Written with Copilot.</p>\n", "ai-name"),
        ("api/index.html", "<p>Reviewed by an Opus agent.</p>\n", "ai-model"),
        ("assets/editor.js", "$_ps_PROBE;\n", "ai-name"),
        ("pluto-frontend/editor.js", "$_ps_PROBE;\n", "ai-name"),
    ]
        site = _ps_site([path => text])
        pluto_frontend_rewrite!(site)
        refusal = publish_site_refusal(site, _ps_MESSAGE)
        @test refusal isa String && occursin("$path:1: $rule", refusal)
    end
end

@testset "a long run of base64 in a page is skipped (T-GUARDRAIL)" begin
    # The chance match a local build met, at the end of a run of 256 base64 characters, the
    # shortest skipped. One character fewer, the run is matched as text.
    run = "AAAA"^56 * "LEY9cmYodCksTj1GPT1ffHxGPT1PO2lm"
    site = _ps_site(["notebook.html" => "<img src=\"data:image/png;base64,$run\">\n"])
    pluto_frontend_rewrite!(site)
    @test publish_site_refusal(site, _ps_MESSAGE) === nothing
    site = _ps_site(["notebook.html" =>
                     "<img src=\"data:image/png;base64,$(run[2:end])\">\n"])
    pluto_frontend_rewrite!(site)
    refusal = publish_site_refusal(site, _ps_MESSAGE)
    @test refusal isa String &&
          occursin("notebook.html:1: ai-name, blocked: \"GPT1\"", refusal)
end

@testset "a commit message naming an AI stops the publish (T-GUARDRAIL)" begin
    site = _ps_site()
    pluto_frontend_rewrite!(site)
    refusal = publish_site_refusal(site, "build based on 0a1b2c3, with Claude")
    @test refusal isa String && occursin("the commit message fails the check", refusal) &&
          occursin("ai-name", refusal) && !occursin("the site fails", refusal)
end

@testset "staged HTML, source and PDF links (T-GUARDRAIL)" begin
    @test success(`python3 $(joinpath(@__DIR__, "test_publish_links.py"))`)
end
