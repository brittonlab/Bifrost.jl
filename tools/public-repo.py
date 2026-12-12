#!/usr/bin/env python3
"""Apply or check the GitHub settings of a repository that becomes public: the settings of
tools/public-repo-settings.json and the rulesets of tools/rulesets/. The two front ends,
tools/setup-public-repo.sh and tools/check-public-settings.sh, say what each does.

Usage: tools/public-repo.py setup|check <owner/repo> [--flip]
Every request goes through `gh api`, as the login gh holds. Without --flip the repository
is set up, or checked, as private; with it, as public.
"""

import json
import os
import subprocess
import sys

TOOLS = os.path.dirname(os.path.abspath(__file__))
SETTINGS = os.path.join(TOOLS, "public-repo-settings.json")
RULESETS = os.path.join(TOOLS, "rulesets")
RULESETS_PAGE = "Settings → Rules → Rulesets"
ABSENT = "absent"


class ApiError(Exception):
    """A `gh api` call that failed: the method, the path and what gh printed."""

    def __init__(self, method, path, response):
        super().__init__("%s %s: %s" % (method, path, response))
        self.method, self.path, self.response = method, path, response


class Refusal(Exception):
    """A repository or login the setup does not act on."""


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def gh(method, path, body=None):
    args = ["gh", "api", "--method", method,
            "-H", "Accept: application/vnd.github+json",
            "-H", "X-GitHub-Api-Version: 2022-11-28", path]
    data = None
    if body is not None:
        args += ["--input", "-"]
        data = json.dumps(body)
    run = subprocess.run(args, input=data, capture_output=True, text=True)
    if run.returncode != 0:
        raise ApiError(method, path, (run.stdout + run.stderr).strip())
    return json.loads(run.stdout) if run.stdout.strip() else None


def paged(path):
    """Every item of a list endpoint, 100 a page."""
    items, page = [], 1
    while True:
        batch = gh("GET", "%s%sper_page=100&page=%d"
                   % (path, "&" if "?" in path else "?", page))
        items += batch
        if len(batch) < 100:
            return items
        page += 1


def item_key(item):
    """What identifies an element of a list the server may reorder."""
    if "type" in item:
        return item["type"]
    if "actor_type" in item:
        return "%s %s" % (item["actor_type"], item.get("actor_id"))
    if "context" in item:
        return item["context"]
    return json.dumps(item, sort_keys=True)


def diff(expected, actual, where):
    """Each way <actual> departs from <expected>, as a line. Only the fields <expected>
    names are compared; a list holds exactly the elements <expected> lists, in any order;
    {"one_of": [...]} holds any one of the values it lists."""
    if isinstance(expected, dict) and list(expected) == ["one_of"]:
        if actual not in expected["one_of"]:
            return ["%s: %s, expected one of %s"
                    % (where, show(actual), show(expected["one_of"]))]
        return []
    if isinstance(expected, dict):
        if not isinstance(actual, dict):
            return ["%s: %s, expected %s" % (where, show(actual), show(expected))]
        out = []
        for k, v in expected.items():
            out += diff(v, actual.get(k, ABSENT), "%s.%s" % (where, k) if where else k)
        return out
    if isinstance(expected, list):
        if not isinstance(actual, list):
            return ["%s: %s, expected %s" % (where, show(actual), show(expected))]
        if all(isinstance(x, dict) for x in expected + actual):
            want = {item_key(x): x for x in expected}
            have = {item_key(x): x for x in actual}
            if sorted(want) != sorted(have) or len(have) != len(actual):
                return ["%s: %s, expected %s"
                        % (where, show(sorted(have)), show(sorted(want)))]
            out = []
            for k in sorted(want):
                out += diff(want[k], have[k], "%s[%s]" % (where, k))
            return out
        if sorted(map(show, expected)) != sorted(map(show, actual)):
            return ["%s: %s, expected %s" % (where, show(actual), show(expected))]
        return []
    if expected != actual:
        return ["%s: %s, expected %s" % (where, show(actual), show(expected))]
    return []


def project(expected, actual):
    """<actual> cut down to the fields <expected> names, for printing."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        return {k: project(v, actual.get(k, ABSENT)) for k, v in expected.items()}
    if isinstance(expected, list) and isinstance(actual, list):
        want = {item_key(x): x for x in expected if isinstance(x, dict)}
        return [project(want.get(item_key(x)), x) if isinstance(x, dict) and
                item_key(x) in want else x for x in actual]
    return actual


def show(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"))


class Run:
    def __init__(self, prog, repo, public):
        self.prog, self.repo, self.public = prog, repo, public
        self.mode = "public" if public else "private"
        self.settings = load(SETTINGS)
        self.rulesets = [load(os.path.join(RULESETS, f))
                         for f in sorted(os.listdir(RULESETS)) if f.endswith(".json")]
        self.cache = {}
        self.failures = 0

    def path(self, sub):
        return "repos/%s/%s" % (self.repo, sub) if sub else "repos/%s" % self.repo

    def read(self, sub):
        path = self.path(sub)
        if path not in self.cache:
            self.cache[path] = gh("GET", path)
        return self.cache[path]

    def write(self, method, sub, body=None):
        self.cache.pop(self.path(sub), None)
        return gh(method, self.path(sub), body)

    def entries(self):
        return [e for e in self.settings["settings"] if e["mode"] in ("both", self.mode)]

    def managed_rulesets(self):
        """The rulesets of this mode: a push ruleset exists only while private."""
        return [r for r in self.rulesets if not (self.public and r["target"] == "push")]

    def retired_rulesets(self):
        return [r for r in self.rulesets if self.public and r["target"] == "push"]

    def server_rulesets(self):
        listing = paged(
            self.path("rulesets?includes_parents=false&targets=branch,tag,push"))
        names = [r["name"] for r in listing]
        twice = sorted({n for n in names if names.count(n) > 1})
        if twice:
            raise Refusal("%s has more than one ruleset named %s" % (self.repo, twice))
        return {r["name"]: r for r in listing}

    def say(self, line):
        print("%s: %s" % (self.prog, line), flush=True)

    def report(self, item, mismatches, value, page):
        if mismatches:
            self.failures += 1
            for m in mismatches:
                self.say("MISMATCH %s: %s" % (item, m))
            self.say("  fix at: %s" % page)
        else:
            self.say("ok %s: %s" % (item, show(value)))

    # Preflight, before any write.
    def preflight(self):
        login = gh("GET", "user")["login"]
        repo = self.read("")
        if not repo.get("permissions", {}).get("admin"):
            raise Refusal("login %s is not an admin of %s" % (login, self.repo))
        algorithm = self.read("hash-algorithm")["hash_algorithm"]
        if algorithm != self.settings["hash_algorithm"]:
            raise Refusal("%s uses the hash algorithm %s, not %s"
                          % (self.repo, algorithm, self.settings["hash_algorithm"]))
        visibility = repo["visibility"]
        if self.public and visibility != "public":
            raise Refusal("%s is %s; --flip is for a public repository"
                          % (self.repo, visibility))
        if not self.public and visibility == "public":
            raise Refusal("%s is public; set it up with --flip" % self.repo)
        for actor in self.settings["bypass_actors"]:
            if actor["actor_type"] == "User":
                user = self.read("collaborators/%s/permission" % actor["login"])["user"]
                if user["id"] != actor["actor_id"]:
                    raise Refusal("bypass actor %s has the id %s, not %s"
                                  % (actor["login"], user["id"], actor["actor_id"]))
        self.say("login %s, an admin of %s (%s, %s)"
                 % (login, self.repo, visibility, algorithm))

    def apply(self):
        for e in self.entries():
            expected = e.get("expect", e.get("body"))
            if diff(expected, self.read(e["path"]), ""):
                self.write(e["write"], e["path"], e.get("body"))
        server = self.server_rulesets()
        for r in self.managed_rulesets():
            if r["name"] not in server:
                self.write("POST", "rulesets", r)
            else:
                sub = "rulesets/%d" % server[r["name"]]["id"]
                if diff(r, self.read(sub), ""):
                    self.write("PUT", sub, r)
        for r in self.retired_rulesets():
            if r["name"] in server:
                self.write("DELETE", "rulesets/%d" % server[r["name"]]["id"])

    def check_settings(self):
        """Read back each setting and ruleset of this mode, and report it."""
        for e in self.entries():
            expected = e.get("expect", e.get("body"))
            try:
                actual = self.read(e["path"])
            except ApiError as err:
                self.report(e["name"], [str(err)], None, e["page"])
                continue
            self.report(e["name"], diff(expected, actual, ""), project(expected, actual),
                        e["page"])
        try:
            server = self.server_rulesets()
        except ApiError as err:
            self.report("rulesets", [str(err)], None, RULESETS_PAGE)
            return
        for r in self.managed_rulesets():
            item = "ruleset %s" % r["name"]
            if r["name"] not in server:
                self.report(item, ["absent"], None, RULESETS_PAGE)
                continue
            try:
                actual = self.read("rulesets/%d" % server[r["name"]]["id"])
            except ApiError as err:
                self.report(item, [str(err)], None, RULESETS_PAGE)
                continue
            self.report(item, diff(r, actual, ""), project(r, actual), RULESETS_PAGE)
        for r in self.retired_rulesets():
            item = "ruleset %s" % r["name"]
            self.report(item, ["present on a public repository"] if r["name"] in server
                        else [], ABSENT, RULESETS_PAGE)
        known = {r["name"] for r in self.rulesets}
        for name in sorted(set(server) - known):
            self.report("ruleset %s" % name, ["a ruleset tools/rulesets/ does not hold"],
                        None, RULESETS_PAGE)

    def check_repository(self):
        """What the setup does not write: the repository, its organization and its
        writers."""
        repo = self.read("")
        want = "public" if self.public else "private"
        self.report("visibility", diff(want, repo.get("visibility"), "visibility"),
                    repo.get("visibility"),
                    "Settings → General → Danger Zone → Change repository visibility")
        try:
            algorithm = self.read("hash-algorithm")["hash_algorithm"]
            mismatch = diff(self.settings["hash_algorithm"], algorithm, "hash_algorithm")
        except ApiError as err:
            algorithm, mismatch = None, [str(err)]
        self.report("hash algorithm", mismatch, algorithm,
                    "none: fixed when the repository is created")
        org = self.settings["organization"]
        owner = self.repo.split("/")[0]
        try:
            actual = gh("GET", "orgs/%s" % owner)
            self.report("organization %s" % owner, diff(org["expect"], actual, ""),
                        project(org["expect"], actual), org["page"])
        except ApiError as err:
            self.report("organization %s" % owner, [str(err)], None, org["page"])
        page = "Settings → Collaborators and teams"
        writers = set(self.settings["writers"])

        def may_write(p):
            return p.get("push") or p.get("maintain") or p.get("admin")

        try:
            found = ["%s (%s) may write" % (c["login"], c.get("role_name"))
                     for c in paged(self.path("collaborators?affiliation=all"))
                     if may_write(c.get("permissions", {})) and c["login"] not in writers]
            self.report("writers, collaborators", found, sorted(writers), page)
        except ApiError as err:
            self.report("writers, collaborators", [str(err)], None, page)
        try:
            found = ["%s (%s) may write" % (t["slug"], t.get("permission"))
                     for t in paged(self.path("teams"))
                     if may_write(t.get("permissions", {}))]
            self.report("writers, teams", found, [], page)
        except ApiError as err:
            self.report("writers, teams", [str(err)], None, page)

def main(argv):
    usage = "Usage: tools/public-repo.py setup|check <owner/repo> [--flip]"
    if len(argv) not in (2, 3) or argv[0] not in ("setup", "check") or \
            argv[1].count("/") != 1 or argv[1].startswith("-") or \
            (len(argv) == 3 and argv[2] != "--flip"):
        print(usage, file=sys.stderr)
        return 2
    command, repo, public = argv[0], argv[1], len(argv) == 3
    prog = "setup-public-repo" if command == "setup" else "check-public-settings"
    run = Run(prog, repo, public)
    try:
        if command == "setup":
            run.preflight()
            run.apply()
            run.check_settings()
        else:
            run.check_repository()
            run.check_settings()
    except Refusal as err:
        print("%s: refused: %s" % (prog, err), file=sys.stderr)
        return 1
    except ApiError as err:
        print("%s: stopped: %s" % (prog, err), file=sys.stderr)
        return 1
    if run.failures:
        print("%s: %s: %d mismatch(es)" % (prog, repo, run.failures), file=sys.stderr)
        return 1
    print("%s: %s: every setting matches tools/public-repo-settings.json and "
          "tools/rulesets/" % (prog, repo))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
