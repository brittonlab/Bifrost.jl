#!/usr/bin/env bash
# T-GUARDRAIL: the rulesets in tools/rulesets/ are valid request bodies of GitHub's "create
# a repository ruleset" endpoint, by the schema vendored beside them, and hold the
# repository's protection: main takes changes only through merge commits for pull requests
# that pass the required checks, with code-owner review; each ruleset's bypass actors are
# exactly those tools/public-repo-settings.json gives it, in the mode it gives, defined
# once there by login; only they create, update or delete a branch or tag, and on main
# only through a pull request; nobody creates a branch under a prefix the ai-branch rule
# of tools/ai-mention-rules.txt names; and while the repository is private, a push carries
# no PDF and no file over 1 MB. Each invariant is then broken in a copy of the rulesets or
# the settings, one at a time, and must fire.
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


def violations(rulesets, settings):
    found = []

    def fail(name, what):
        found.append("%s: %s" % (name, what))

    for name in sorted(NAMES - set(rulesets)):
        fail(name, "missing")
    for name in sorted(set(rulesets) - NAMES):
        fail(name, "a ruleset this test does not know")
    logins = [a["login"] for a in settings["actors"]]
    for login in sorted({x for x in logins if logins.count(x) > 1}):
        fail("settings", "actor %s defined more than once" % login)
    defined = {a["login"]: (a["actor_type"], a["actor_id"]) for a in settings["actors"]}
    names = {v: k for k, v in defined.items()}

    def who(key):
        return ("%s (%s %s)" % (names[key], *key)) if key in names else "%s %s" % key

    bypass = settings["bypass"]
    for name in sorted(NAMES - set(bypass)):
        fail(name, "no bypass entry in the settings")
    for name in sorted(set(bypass) - NAMES):
        fail(name, "a bypass entry in the settings for a ruleset this test does not know")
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
        # The settings are the source of truth; the ruleset holds the same actors.
        want = set()
        for login, mode in sorted(bypass.get(name, {}).items()):
            if login in defined:
                want.add((*defined[login], mode))
            else:
                fail(name, "bypass login %s is not an actor of the settings" % login)
        have = [(a.get("actor_type"), a.get("actor_id"), a.get("bypass_mode"))
                for a in actors]
        for t, i, mode in sorted(set(have) - want, key=str):
            fail(name, "bypass actor %s in mode %r, which the settings do not give"
                 % (who((t, i)), mode))
        for t, i, mode in sorted(want - set(have), key=str):
            fail(name, "bypass actor %s in mode %r missing, which the settings give"
                 % (who((t, i)), mode))
        for x in sorted({x for x in have if have.count(x) > 1}, key=str):
            fail(name, "bypass actor %s listed more than once" % who(x[:2]))
        types = sorted(rule.get("type") for rule in r.get("rules", []))
        rules = {rule.get("type"): rule.get("parameters", {})
                 for rule in r.get("rules", [])}
        ref_name = r.get("conditions", {}).get("ref_name", {})

        def expect_bypass(mode):
            for a in actors:
                if a.get("bypass_mode") != mode:
                    fail(name, "bypass actor %s in mode %r, not %r"
                         % (who((a.get("actor_type"), a.get("actor_id"))),
                            a.get("bypass_mode"), mode))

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


def expect(case, rulesets, settings, needle):
    global passed, failed
    found = violations(rulesets, settings)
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
expect("the rulesets and settings as they are", actual, settings, None)


def plant(case, needle, edit):
    rulesets = copy.deepcopy(actual)
    edit(rulesets)
    expect(case, rulesets, settings, needle)


def plant_settings(case, needle, edit):
    changed = copy.deepcopy(settings)
    edit(changed)
    expect(case, actual, changed, needle)


def set_mode(mode):
    def edit(r):
        r["main"]["bypass_actors"][0]["bypass_mode"] = mode
    return edit


def checks(r):
    return r["main"]["rules"][1]["parameters"]["required_status_checks"]


plant("main bypassed always",
      "main: bypass actor jbqubit (User 20543958) in mode 'always', not",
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
plant("an actor the settings lack",
      "all-tags: bypass actor Team 7 in mode 'always', which the settings do not give",
      lambda r: r["all-tags"]["bypass_actors"].append(
          {"actor_type": "Team", "actor_id": 7, "bypass_mode": "always"}))
plant("the bypass dropped from all branches",
      "all-branches: bypass actor jbqubit (User 20543958) in mode 'always' missing",
      lambda r: r["all-branches"].update(bypass_actors=[]))
plant("a collaborator bypasses main",
      "main: bypass actor pbanner (User 53546824) in mode 'pull_request', which the"
      " settings do not give",
      lambda r: r["main"]["bypass_actors"].append(
          {"actor_type": "User", "actor_id": 53546824, "bypass_mode": "pull_request"}))
plant_settings("a collaborator bypasses main in the settings alone",
               "main: bypass actor pbanner (User 53546824) in mode 'pull_request' missing",
               lambda s: s["bypass"]["main"].update(pbanner="pull_request"))
plant("prakriti-shahi bypasses all tags",
      "all-tags: bypass actor prakriti-shahi (User 71139715) in mode 'always', which the"
      " settings do not give",
      lambda r: r["all-tags"]["bypass_actors"].append(
          {"actor_type": "User", "actor_id": 71139715, "bypass_mode": "always"}))
plant("a collaborator dropped from all branches",
      "all-branches: bypass actor prakriti-shahi (User 71139715) in mode 'always'"
      " missing",
      lambda r: r["all-branches"]["bypass_actors"].pop())
plant_settings("a collaborator dropped from all branches in the settings alone",
               "all-branches: bypass actor pbanner (User 53546824) in mode 'always',"
               " which the settings do not give",
               lambda s: s["bypass"]["all-branches"].pop("pbanner"))
plant("an actor listed twice", "all-tags: bypass actor jbqubit (User 20543958) listed",
      lambda r: r["all-tags"]["bypass_actors"].append(
          dict(r["all-tags"]["bypass_actors"][0])))
plant_settings("a mode the ruleset does not hold",
               "all-tags: bypass actor jbqubit (User 20543958) in mode 'pull_request'"
               " missing",
               lambda s: s["bypass"]["all-tags"].update(jbqubit="pull_request"))
plant_settings("main bypassed always in the settings alone",
               "main: bypass actor jbqubit (User 20543958) in mode 'always' missing",
               lambda s: s["bypass"]["main"].update(jbqubit="always"))
plant_settings("a bypass login the actors lack",
               "all-branches: bypass login nobody is not an actor of the settings",
               lambda s: s["bypass"]["all-branches"].update(nobody="always"))
plant_settings("an actor defined twice", "settings: actor jbqubit defined more than once",
               lambda s: s["actors"].append(dict(s["actors"][0], actor_id=7)))
plant_settings("a ruleset without a bypass entry",
               "ai-branches: no bypass entry in the settings",
               lambda s: s["bypass"].pop("ai-branches"))
plant_settings("a bypass entry for an unknown ruleset",
               "extra: a bypass entry in the settings for a ruleset this test does not",
               lambda s: s["bypass"].update(extra={}))
plant("updates unrestricted", "all-branches: rules",
      lambda r: r["all-branches"]["rules"].pop(1))
plant("main excluded", "all-branches: refs",
      lambda r: r["all-branches"]["conditions"]["ref_name"].update(
          exclude=["refs/heads/main"]))
plant("a bypass of the AI prefixes", "ai-branches: a bypass actor",
      lambda r: r["ai-branches"]["bypass_actors"].append(
          dict(r["all-branches"]["bypass_actors"][0])))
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
