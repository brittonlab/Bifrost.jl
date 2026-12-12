using Test
using TOML

# T-GUARDRAIL
#
# Every tracked Julia environment except a paper's is a member of the root workspace, so it
# shares the root Manifest.toml and one compiled Bifrost. Julia finds a member's workspace
# only through the root's `projects` list: a folder left off the list, or a mistyped
# entry, silently becomes a standalone environment with its own gitignored manifest.
# Comparing the list with the tracked environments catches both directions, and a paper's
# environment drawn into the workspace.

const _ws_ROOT = dirname(@__DIR__)
const _ws_ENVS = [dirname(path) for path in
                  readlines(`git -C $_ws_ROOT ls-files -- '*Project.toml'`)
                  if basename(path) == "Project.toml" && dirname(path) != ""]

@testset "root workspace lists every environment (T-GUARDRAIL)" begin
    # Catches an enumeration that silently finds nothing.
    @test "docs" in _ws_ENVS
    members = TOML.parsefile(joinpath(_ws_ROOT, "Project.toml"))["workspace"]["projects"]
    @test sort(members) == sort(filter(!startswith("publications/"), _ws_ENVS))
end
