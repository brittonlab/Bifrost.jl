#!/usr/bin/env bash
# T-GUARDRAIL: the rulesets in tools/rulesets/ are valid request bodies of GitHub's "create
# a repository ruleset" endpoint, by the schema vendored beside them, and hold the
# repository's protection: main takes changes only through merge commits for pull requests
# that pass the required checks, with code-owner review; only the actors of the bypass
# list in tools/public-repo-settings.json create, update or delete a branch or tag, and on
# main only through a pull request; nobody creates a branch under a prefix the ai-branch
# rule of tools/ai-mention-rules.txt names; and while the repository is private, a push
# carries no PDF and no file over 1 MB. Each invariant is then broken in a copy, one at a
# time, and must fire.
#
# The schema is validated with jsonschema, run by uv with packages published before a fixed
# date so that the resolution does not move.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
exec uv run --quiet --no-project --exclude-newer 2026-12-01 --with 'jsonschema==4.25.1' \
    python3 -I - "$root" <<'EOF'
import copy
import json
import os
import re
import subprocess
import sys

import jsonschema

root = sys.argv[1]
rulesets_dir = os.path.join(root, "tools", "rulesets")


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


schema = load(os.path.join(rulesets_dir, "schema", "request.json"))
jsonschema.Draft202012Validator.check_schema(schema)
validator = jsonschema.Draft202012Validator(schema)
settings = load(os.path.join(root, "tools", "public-repo-settings.json"))
bypass_list = settings["bypass_actors"]

# The checks every pull request to main runs, in .github/workflows; a ruleset requires them
# from the GitHub Actions app, whose id is that of the app of the check runs it reports.
REQUIRED_CHECKS = {
    "tests",
    "Quick tier step gate",
    "provenance",
    "public-tree",
    "ai-mentions",
    "no-manifest",
    "no-new-jupyter",
}
GITHUB_ACTIONS_APP = 15368
NAMES = {"main", "all-branches", "all-tags", "ai-branches", "private-push"}


def read_rulesets():
    out = {}
    for entry in sorted(os.listdir(rulesets_dir)):
        if entry.endswith(".json"):
            out[entry[: -len(".json")]] = load(os.path.join(rulesets_dir, entry))
    return out


def workflow_jobs():
    """The job ids and job names of every workflow, which name its check runs."""
    names = set()
    directory = os.path.join(root, ".github", "workflows")
    for entry in os.listdir(directory):
        with open(os.path.join(directory, entry), encoding="utf-8") as f:
            for line in f:
                m = re.match(r"^  ([A-Za-z0-9_-]+):\s*$", line)
                if m:
                    names.add(m.group(1))
                m = re.match(r"^    name: (.+?)\s*$", line)
                if m:
                    names.add(m.group(1))
    return names


def ai_branch_prefix(prefix):
    """Whether the ai-branch rule of tools/ai-mention-rules.txt refuses <prefix>/x."""
    run = subprocess.run(
        [sys.executable, "-I", os.path.join(root, "tools", "check-ai-mentions.py"),
         "--branch", prefix + "/x"],
        capture_output=True, text=True,
    )
    return run.returncode == 1 and "ai-branch" in run.stdout + run.stderr


def violations(rulesets):
    found = []

    def fail(name, what):
        found.append("%s: %s" % (name, what))

    for name in sorted(NAMES - set(rulesets)):
        fail(name, "missing")
    for name in sorted(set(rulesets) - NAMES):
        fail(name, "a ruleset this test does not know")
    allowed = {(a["actor_type"], a["actor_id"]) for a in bypass_list}
    jobs = workflow_jobs()

    for name, r in sorted(rulesets.items()):
        for error in validator.iter_errors(r):
            path = "/".join(str(p) for p in error.absolute_path)
            fail(name, "schema: at /%s: %s" % (path, error.message))
        if r.get("name") != name:
            fail(name, "named %r, not after its file" % r.get("name"))
        if r.get("enforcement") != "active":
            fail(name, "enforcement %r, not active" % r.get("enforcement"))
        actors = r.get("bypass_actors", [])
        for a in actors:
            if (a.get("actor_type"), a.get("actor_id")) not in allowed:
                fail(name, "bypass actor %s %s not on the bypass list"
                     % (a.get("actor_type"), a.get("actor_id")))
        types = sorted(rule.get("type") for rule in r.get("rules", []))
        rules = {rule.get("type"): rule.get("parameters", {})
                 for rule in r.get("rules", [])}
        ref_name = r.get("conditions", {}).get("ref_name", {})

        def expect_bypass(mode):
            for a in actors:
                if a.get("bypass_mode") != mode:
                    fail(name, "bypass actor %s %s in mode %r, not %r"
                         % (a.get("actor_type"), a.get("actor_id"),
                            a.get("bypass_mode"), mode))
            have = {(a.get("actor_type"), a.get("actor_id")) for a in actors}
            for a in sorted(allowed - have):
                fail(name, "bypass list actor %s %s missing" % a)

        def expect_refs(target, include):
            if r.get("target") != target:
                fail(name, "target %r, not %r" % (r.get("target"), target))
            if ref_name.get("include") != include or ref_name.get("exclude") != []:
                fail(name, "refs %r, not include %r and no exclude" % (ref_name, include))

        def expect_types(expected):
            if types != sorted(expected):
                fail(name, "rules %s, not %s" % (types, sorted(expected)))

        if name == "main":
            expect_refs("branch", ["refs/heads/main"])
            expect_bypass("pull_request")
            expect_types(["pull_request", "required_status_checks", "non_fast_forward",
                          "deletion"])
            pr = rules.get("pull_request", {})
            if pr.get("allowed_merge_methods") != ["merge"]:
                fail(name, "merge methods %r, expected merge commits only"
                     % pr.get("allowed_merge_methods"))
            if pr.get("require_code_owner_review") is not True:
                fail(name, "no code-owner review")
            checks = rules.get("required_status_checks", {}).get(
                "required_status_checks", [])
            contexts = {c.get("context") for c in checks}
            if contexts != REQUIRED_CHECKS or len(checks) != len(REQUIRED_CHECKS):
                fail(name, "required checks %s, not %s"
                     % (sorted(contexts), sorted(REQUIRED_CHECKS)))
            for c in checks:
                if c.get("integration_id") != GITHUB_ACTIONS_APP:
                    fail(name, "check %r from integration %r, not the GitHub Actions app"
                         % (c.get("context"), c.get("integration_id")))
                if c.get("context") not in jobs:
                    fail(name, "check %r names no job in .github/workflows"
                         % c.get("context"))
        elif name in ("all-branches", "all-tags"):
            expect_refs("branch" if name == "all-branches" else "tag", ["~ALL"])
            expect_bypass("always")
            expect_types(["creation", "update", "deletion", "non_fast_forward"])
        elif name == "ai-branches":
            if r.get("target") != "branch":
                fail(name, "target %r, not branch" % r.get("target"))
            if actors:
                fail(name, "a bypass actor")
            expect_types(["creation"])
            include = ref_name.get("include", [])
            prefixes = set()
            for pattern in include:
                m = re.fullmatch(r"refs/heads/([^/*?\[]+)/\*\*/\*", pattern)
                if not m or not ai_branch_prefix(m.group(1)):
                    fail(name, "%r is not a prefix the ai-branch rule names" % pattern)
                else:
                    prefixes.add(m.group(1))
            # The ai-branch rule names two prefixes.
            if len(prefixes) != 2 or ref_name.get("exclude") != []:
                fail(name, "refs %r, not the two prefixes of the ai-branch rule" % ref_name)
        elif name == "private-push":
            if r.get("target") != "push":
                fail(name, "target %r, not push" % r.get("target"))
            if actors:
                fail(name, "a bypass actor")
            expect_types(["file_extension_restriction", "max_file_size"])
            extensions = rules.get("file_extension_restriction", {}).get(
                "restricted_file_extensions", [])
            if "*.pdf" not in extensions:
                fail(name, "PDF not restricted")
            if rules.get("max_file_size", {}).get("max_file_size") != 1:
                fail(name, "file size limit not 1 MB")
    return found


passed = failed = 0


def expect(case, rulesets, needle):
    global passed, failed
    found = violations(rulesets)
    ok = (not found) if needle is None else any(needle in v for v in found)
    if ok:
        passed += 1
    else:
        failed += 1
        print("FAIL %s: expected %s, got:" % (case, repr(needle) if needle else "none"),
              file=sys.stderr)
        for v in found:
            print("  | " + v, file=sys.stderr)


actual = read_rulesets()
expect("the rulesets as they are", actual, None)


def plant(case, needle, edit):
    rulesets = copy.deepcopy(actual)
    edit(rulesets)
    expect(case, rulesets, needle)


def set_mode(mode):
    def edit(r):
        r["main"]["bypass_actors"][0]["bypass_mode"] = mode
    return edit


def checks(r):
    return r["main"]["rules"][1]["parameters"]["required_status_checks"]


plant("main bypassed always", "main: bypass actor User 20543958 in mode 'always'",
      set_mode("always"))
plant("a required check dropped", "main: required checks",
      lambda r: checks(r).pop(2))
plant("a check from any source", "main: check 'tests' from integration None",
      lambda r: checks(r)[0].pop("integration_id"))
plant("squash required", "main: merge methods",
      lambda r: r["main"]["rules"][0]["parameters"].update(
          allowed_merge_methods=["squash"]))
plant("squash allowed", "main: merge methods",
      lambda r: r["main"]["rules"][0]["parameters"].update(
          allowed_merge_methods=["squash", "merge"]))
plant("rebase allowed", "main: merge methods",
      lambda r: r["main"]["rules"][0]["parameters"].update(
          allowed_merge_methods=["merge", "rebase"]))
plant("no code-owner review", "main: no code-owner review",
      lambda r: r["main"]["rules"][0]["parameters"].update(require_code_owner_review=False))
plant("force push to main", "main: rules",
      lambda r: r["main"]["rules"].pop(2))
plant("an actor off the list", "all-tags: bypass actor Team 7 not on the bypass list",
      lambda r: r["all-tags"]["bypass_actors"].append(
          {"actor_type": "Team", "actor_id": 7, "bypass_mode": "always"}))
plant("the bypass dropped from all branches", "all-branches: bypass list actor",
      lambda r: r["all-branches"].update(bypass_actors=[]))
plant("updates unrestricted", "all-branches: rules",
      lambda r: r["all-branches"]["rules"].pop(1))
plant("main excluded", "all-branches: refs",
      lambda r: r["all-branches"]["conditions"]["ref_name"].update(
          exclude=["refs/heads/main"]))
plant("a bypass of the AI prefixes", "ai-branches: a bypass actor",
      lambda r: r["ai-branches"]["bypass_actors"].append(dict(bypass_list[0])))
plant("another prefix refused", "is not a prefix the ai-branch rule names",
      lambda r: r["ai-branches"]["conditions"]["ref_name"]["include"].append(
          "refs/heads/feature/**/*"))
plant("an AI prefix dropped", "ai-branches: refs",
      lambda r: r["ai-branches"]["conditions"]["ref_name"]["include"].pop())
plant("a 2 MB limit", "private-push: file size limit not 1 MB",
      lambda r: r["private-push"]["rules"][1]["parameters"].update(max_file_size=2))
plant("PDF allowed", "private-push: PDF not restricted",
      lambda r: r["private-push"]["rules"][0]["parameters"].update(
          restricted_file_extensions=[]))
plant("a misspelled field", "main: schema: at /: Additional properties",
      lambda r: r["main"].update(enforcment=r["main"].pop("enforcement")))
plant("a rule type the schema lacks", "all-tags: schema: at /rules/0",
      lambda r: r["all-tags"]["rules"].insert(0, {"type": "creations"}))
plant("a ruleset disabled", "all-tags: enforcement 'disabled'",
      lambda r: r["all-tags"].update(enforcement="disabled"))
plant("a ruleset missing", "all-branches: missing",
      lambda r: r.pop("all-branches"))
plant("a ruleset unknown", "extra: a ruleset this test does not know",
      lambda r: r.update(extra=copy.deepcopy(r["all-tags"])))

print("test-rulesets: %d passed, %d failed" % (passed, failed))
sys.exit(1 if failed else 0)
EOF
