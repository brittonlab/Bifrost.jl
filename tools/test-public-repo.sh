#!/usr/bin/env bash
# T-GUARDRAIL: tools/setup-public-repo.sh and tools/check-public-settings.sh, run against a
# stub gh that records each call and serves a repository's state, held in a file. A clean
# setup makes exactly the expected calls, with the bodies of
# tools/public-repo-settings.json and tools/rulesets/, and a second run writes nothing,
# private and then public with --flip. A login that is not an admin, a SHA-256
# repository, a user actor whose id is not the one the settings give, a private repository
# with --flip, a public one without it, and an API error each stop the setup before any
# write; an error on a write stops it there. The check
# writes nothing, passes on the state the setup leaves, and reports each planted
# mismatch, one at a time, by name. The actions the workflows pin are the ones the
# settings allow.
set -euo pipefail

tools=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$tools")
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/bin"
export STUB_DIR=$work PATH="$work/bin:$PATH"
repo=lab/pkg

# The stub: `gh api --method <M> -H <h> -H <h> <path> [--input -]`, against state.json.
# Each call is appended to calls as "<M> <path>", and its body, as compact JSON with sorted
# keys. STUB_FAIL="<M> <path>" makes that call fail as a server error does.
cat >"$work/bin/gh" <<'EOF'
#!/usr/bin/env python3
import json, os, sys, urllib.parse

d = os.environ["STUB_DIR"]
args = sys.argv[1:]
assert args[0] == "api", args
method, path, body, i = "GET", None, None, 1
while i < len(args):
    if args[i] == "--method":
        method, i = args[i + 1], i + 2
    elif args[i] == "-H":
        i += 2
    elif args[i] == "--input":
        assert args[i + 1] == "-"
        body, i = json.loads(sys.stdin.read()), i + 2
    else:
        assert path is None, args
        path, i = args[i], i + 1
with open(os.path.join(d, "calls"), "a") as f:
    f.write("%s %s%s\n" % (method, path, "" if body is None else
            " " + json.dumps(body, sort_keys=True, separators=(",", ":"))))


def error(code, message):
    print(json.dumps({"message": message}))
    print("gh: %s (HTTP %d)" % (message, code), file=sys.stderr)
    sys.exit(1)


if os.environ.get("STUB_FAIL") == "%s %s" % (method, path):
    error(500, "Server Error")
with open(os.path.join(d, "state.json")) as f:
    s = json.load(f)


def merge(into, update):
    for k, v in update.items():
        if isinstance(v, dict) and isinstance(into.get(k), dict):
            merge(into[k], v)
        else:
            into[k] = v


def served(r):
    out = dict(r, source_type="Repository", source=s["name"], node_id="RRS_%d" % r["id"],
               created_at="2001-02-03T04:05:06Z", current_user_can_bypass="never")
    out["rules"] = [dict(rule) for rule in r.get("rules", [])]
    for rule in out["rules"]:
        if rule["type"] == "pull_request":
            rule["parameters"] = dict(rule["parameters"], required_reviewers=[])
        # GitHub, measured: an update rule that disallows fetch and merge has no parameters.
        if rule["type"] == "update" and rule.get("parameters") == {
                "update_allows_fetch_and_merge": False}:
            del rule["parameters"]
    out.setdefault("bypass_actors", [])
    return out


url = urllib.parse.urlsplit(path)
p, result = url.path, None
prefix = "repos/" + s["name"]
sub = p[len(prefix):].lstrip("/") if p == prefix or p.startswith(prefix + "/") else None
if (method, p) == ("GET", "user"):
    result = s["user"]
elif method == "GET" and p == "orgs/" + s["name"].split("/")[0]:
    result = s["org"]
elif sub is None:
    error(404, "Not Found")
elif sub == "":
    if method == "PATCH":
        merge(s["repo"], body)
    result = s["repo"]
elif (method, sub) == ("GET", "hash-algorithm"):
    result = {"hash_algorithm": s["hash"]}
elif method == "GET" and sub.startswith("collaborators/") and sub.endswith("/permission"):
    login = sub.split("/")[1]
    c = [c for c in s["collaborators"] if c["login"] == login] or error(404, "Not Found")
    result = {"permission": c[0]["role_name"], "user": c[0]}
elif (method, sub) == ("GET", "collaborators"):
    result = s["collaborators"] if url.query.endswith("page=1") else []
elif (method, sub) == ("GET", "teams"):
    result = s["teams"] if url.query.endswith("page=1") else []
elif sub.startswith("actions/permissions"):
    if sub.endswith("selected-actions") and s["actions"]["actions/permissions"][
            "allowed_actions"] != "selected":
        error(409, "Conflict")
    if method == "PUT":
        merge(s["actions"][sub], body)
    elif method == "GET":
        result = s["actions"][sub]
elif sub == "private-vulnerability-reporting":
    if s["repo"]["visibility"] != "public":
        error(404, "Not Found")
    if method == "PUT":
        s["pvr"] = True
    elif method == "GET":
        result = {"enabled": s["pvr"]}
elif (method, sub) == ("GET", "rulesets"):
    result = [{k: served(r)[k] for k in ("id", "name", "target", "enforcement",
              "source_type", "source")} for r in s["rulesets"]] \
        if url.query.endswith("page=1") else []
elif (method, sub) == ("POST", "rulesets"):
    r = dict(body, id=s["next_id"])
    s["next_id"] += 1
    s["rulesets"].append(r)
    result = served(r)
elif sub.startswith("rulesets/"):
    rid = int(sub.split("/")[1])
    r = [r for r in s["rulesets"] if r["id"] == rid] or error(404, "Not Found")
    if method == "GET":
        result = served(r[0])
    elif method == "PUT":
        s["rulesets"][s["rulesets"].index(r[0])] = dict(body, id=rid)
        result = served(dict(body, id=rid))
    elif method == "DELETE":
        s["rulesets"].remove(r[0])
else:
    error(404, "Not Found")
with open(os.path.join(d, "state.json"), "w") as f:
    json.dump(s, f)
if result is not None:
    print(json.dumps(result))
EOF
chmod +x "$work/bin/gh"

# A new private repository of the organization lab, with jbqubit an admin, pbanner and
# prakriti-shahi writers, one reader, and Actions limited to the repository's own, so that
# the setup must allow every action.
fresh() {
    python3 -I - "$work/state.json" <<'EOF'
import json, sys
everyone = {"pull": True, "triage": True, "push": True, "maintain": True, "admin": True}
writer = {"pull": True, "triage": True, "push": True, "maintain": False, "admin": False}
reader = {"pull": True, "triage": False, "push": False, "maintain": False, "admin": False}
state = {
    "name": "lab/pkg",
    "user": {"login": "jbqubit", "id": 20543958},
    "org": {"login": "lab", "plan": {"name": "team", "seats": 5},
            "default_repository_permission": "read"},
    "hash": "sha1",
    "repo": {
        "full_name": "lab/pkg", "visibility": "private", "private": True,
        "permissions": everyone, "has_wiki": True, "has_projects": True,
        "allow_forking": True, "allow_squash_merge": True, "allow_merge_commit": False,
        "allow_rebase_merge": True, "merge_commit_title": "MERGE_MESSAGE",
        "merge_commit_message": "PR_TITLE", "delete_branch_on_merge": False,
        "security_and_analysis": {
            "secret_scanning": {"status": "disabled"},
            "secret_scanning_push_protection": {"status": "disabled"},
        },
    },
    "collaborators": [
        {"login": "jbqubit", "id": 20543958, "role_name": "admin", "permissions": everyone},
        {"login": "reader", "id": 5, "role_name": "read", "permissions": reader},
        {"login": "pbanner", "id": 53546824, "role_name": "write", "permissions": writer},
        {"login": "prakriti-shahi", "id": 71139715, "role_name": "write",
         "permissions": writer},
    ],
    "teams": [{"slug": "readers", "permission": "pull", "permissions": reader}],
    "actions": {
        "actions/permissions": {"enabled": True, "allowed_actions": "local_only",
                                "sha_pinning_required": False},
        "actions/permissions/selected-actions": {
            "github_owned_allowed": True, "verified_allowed": True, "patterns_allowed": []},
        "actions/permissions/workflow": {"default_workflow_permissions": "write",
                                         "can_approve_pull_request_reviews": True},
        "actions/permissions/fork-pr-contributor-approval": {
            "approval_policy": "first_time_contributors_new_to_github"},
    },
    "pvr": False,
    "rulesets": [],
    "next_id": 100,
}
json.dump(state, open(sys.argv[1], "w"))
EOF
}

# mutate <python statement>: edit the state, bound to s.
mutate() {
    python3 -I - "$work/state.json" "$1" <<'EOF'
import json, sys
s = json.load(open(sys.argv[1]))
exec(sys.argv[2])
json.dump(s, open(sys.argv[1], "w"))
EOF
}

# expected <template>: the calls of <template>, one a line, with {setting:<name>} and
# {ruleset:<name>} replaced by the body of that setting or ruleset as the stub records it.
expected() {
    python3 -I - "$tools" "$1" <<'EOF'
import json, os, re, sys
tools, template = sys.argv[1], sys.argv[2]
settings = {e["name"]: e for e in
            json.load(open(os.path.join(tools, "public-repo-settings.json")))["settings"]}
compact = lambda x: json.dumps(x, sort_keys=True, separators=(",", ":"))
def body(m):
    kind, name = m.group(1), m.group(2)
    if kind == "setting":
        return compact(settings[name]["body"])
    return compact(json.load(open(os.path.join(tools, "rulesets", name + ".json"))))
for line in template.strip().split("\n"):
    print(re.sub(r"\{(setting|ruleset):([^}]+)\}", body, line.strip()))
EOF
}

passed=0
failed=0

# pass_or_fail <name> <ok> <message>...
pass_or_fail() {
    if [ "$2" -eq 1 ]; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        echo "FAIL $1:" >&2
        shift 2
        printf '%s\n' "$@" | sed 's/^/  | /' >&2
    fi
}

# run <script> <args>...: run it on a fresh call log; sets out and code.
run() {
    : >"$work/calls"
    code=0
    out=$("$tools/$1" "${@:2}" 2>&1) || code=$?
}

# expect_calls <name> <code> <template>: the last run exited <code> and made exactly the
# calls of <template>, in order.
expect_calls() {
    local want ok=0
    want=$(expected "$3")
    [ "$code" -eq "$2" ] && [ "$(cat "$work/calls")" = "$want" ] && ok=1
    pass_or_fail "$1" "$ok" "exit $code, expected $2; calls, then output:" \
        "$(diff <(printf '%s\n' "$want") "$work/calls" || true)" "$out"
}

# expect_out <name> <code> <needle>: the last run exited <code> and printed <needle>.
expect_out() {
    local ok=0
    [ "$code" -eq "$2" ] && printf '%s' "$out" | grep -qF -- "$3" && ok=1
    pass_or_fail "$1" "$ok" "exit $code, expected $2 with '$3':" "$out"
}

# expect_no_write <name>: the last run made only GET calls.
expect_no_write() {
    local ok=0
    grep -qv '^GET ' "$work/calls" || ok=1
    pass_or_fail "$1" "$ok" "writes:" "$(grep -v '^GET ' "$work/calls")"
}

preflight="
GET user
GET repos/$repo
GET repos/$repo/hash-algorithm
GET repos/$repo/collaborators/jbqubit/permission
GET repos/$repo/collaborators/pbanner/permission
GET repos/$repo/collaborators/prakriti-shahi/permission"
list="GET repos/$repo/rulesets?includes_parents=false&targets=branch,tag,push"
list="$list&per_page=100&page=1"
approval=actions/permissions/fork-pr-contributor-approval

# The settings and rulesets the workflows depend on: every action a workflow pins that
# GitHub does not own is allowed at that SHA, and the allow list holds nothing else but
# the actions those name, each beside the pin that uses it.
out=$(python3 -I - "$root" <<'EOF'
import json, os, re, sys
root = sys.argv[1]
settings = json.load(open(os.path.join(root, "tools", "public-repo-settings.json")))
entry = [e for e in settings["settings"] if e["name"] == "Actions selected"][0]
pins = set()
directory = os.path.join(root, ".github", "workflows")
for name in os.listdir(directory):
    for line in open(os.path.join(directory, name)):
        m = re.match(r"^ *(?:- )?uses: (\S+)@([0-9a-f]{40}) ", line)
        if m and not m.group(1).startswith(("actions/", "github/")):
            pins.add(m.group(1) + "@" + m.group(2))
allowed = set(entry["body"]["patterns_allowed"])
nested = entry["nested_in"]
for p in sorted(pins - allowed):
    print("a workflow pins %s, which is not allowed" % p)
for p in sorted(allowed - pins - set(nested)):
    print("%s is allowed, but no workflow pins it" % p)
for p, parent in sorted(nested.items()):
    if parent not in pins or p not in allowed:
        print("%s, nested in %s, which no workflow pins or is not allowed" % (p, parent))
EOF
)
ok=0
[ -z "$out" ] && ok=1
pass_or_fail "the allowed actions are the pinned ones" "$ok" "$out"

# The setup of a new private repository, then again.
fresh
run setup-public-repo.sh "$repo"
expect_calls "a clean private setup" 0 "$preflight
PATCH repos/$repo {setting:features and merging}
GET repos/$repo
PATCH repos/$repo {setting:forking, private}
GET repos/$repo/actions/permissions
PUT repos/$repo/actions/permissions {setting:Actions allowed, private}
GET repos/$repo/actions/permissions/workflow
PUT repos/$repo/actions/permissions/workflow {setting:Actions token}
$list
POST repos/$repo/rulesets {ruleset:ai-branches}
POST repos/$repo/rulesets {ruleset:all-branches}
POST repos/$repo/rulesets {ruleset:all-tags}
POST repos/$repo/rulesets {ruleset:main}
POST repos/$repo/rulesets {ruleset:private-push}
GET repos/$repo
GET repos/$repo/actions/permissions
GET repos/$repo/actions/permissions/workflow
$list
GET repos/$repo/rulesets/100
GET repos/$repo/rulesets/101
GET repos/$repo/rulesets/102
GET repos/$repo/rulesets/103
GET repos/$repo/rulesets/104"
expect_out "a clean private setup prints each setting" 0 \
    'ok features and merging: {"has_wiki":false'
# GitHub applies an allow list of actions only to a public repository: while private, the
# setup allows every action and never selects. Stated here, not read from the settings.
ok=0
all='{"allowed_actions":"all","enabled":true}'
grep -qxF "PUT repos/$repo/actions/permissions $all" "$work/calls" &&
    ! grep -qe selected "$work/calls" && ok=1
pass_or_fail "a private setup allows every action and selects none" "$ok" \
    "$(cat "$work/calls")"
cp "$work/state.json" "$work/private.json"

private_reads="$preflight
GET repos/$repo/actions/permissions
GET repos/$repo/actions/permissions/workflow
$list
GET repos/$repo/rulesets/100
GET repos/$repo/rulesets/101
GET repos/$repo/rulesets/102
GET repos/$repo/rulesets/103
GET repos/$repo/rulesets/104
$list"
run setup-public-repo.sh "$repo"
expect_calls "a second private setup writes nothing" 0 "$private_reads"

# A ruleset changed on the server is put back by id.
mutate 's["rulesets"][3]["bypass_actors"][0]["bypass_mode"] = "always"'
run setup-public-repo.sh "$repo"
expect_out "a changed ruleset is put back" 0 "ok ruleset main"
pass_or_fail "a changed ruleset is put back by id" \
    "$(grep -c "^PUT repos/$repo/rulesets/103 " "$work/calls")" "$(cat "$work/calls")"

# The flip, once the repository is public, then again.
mutate 's["repo"].update(visibility="public", private=False)'
run setup-public-repo.sh "$repo" --flip
expect_calls "a clean flip" 0 "$preflight
PATCH repos/$repo {setting:forking, public}
GET repos/$repo/actions/permissions
PUT repos/$repo/actions/permissions {setting:Actions allowed, public}
GET repos/$repo/actions/permissions/selected-actions
PUT repos/$repo/actions/permissions/selected-actions {setting:Actions selected}
GET repos/$repo/actions/permissions/workflow
GET repos/$repo/$approval
PUT repos/$repo/$approval {setting:Actions fork approval}
GET repos/$repo
PATCH repos/$repo {setting:secret scanning}
GET repos/$repo/private-vulnerability-reporting
PUT repos/$repo/private-vulnerability-reporting
$list
GET repos/$repo/rulesets/100
GET repos/$repo/rulesets/101
GET repos/$repo/rulesets/102
GET repos/$repo/rulesets/103
DELETE repos/$repo/rulesets/104
GET repos/$repo
GET repos/$repo/actions/permissions
GET repos/$repo/actions/permissions/selected-actions
GET repos/$repo/$approval
GET repos/$repo/private-vulnerability-reporting
$list"
ok=0
grep -q "^PUT repos/$repo/actions/permissions {.*\"allowed_actions\":\"selected\"" \
    "$work/calls" && ok=1
pass_or_fail "the flip selects the allowed actions" "$ok" "$(cat "$work/calls")"
cp "$work/state.json" "$work/public.json"

public_reads="$preflight
GET repos/$repo/actions/permissions
GET repos/$repo/actions/permissions/selected-actions
GET repos/$repo/actions/permissions/workflow
GET repos/$repo/$approval
GET repos/$repo/private-vulnerability-reporting
$list
GET repos/$repo/rulesets/100
GET repos/$repo/rulesets/101
GET repos/$repo/rulesets/102
GET repos/$repo/rulesets/103
$list"
run setup-public-repo.sh "$repo" --flip
expect_calls "a second flip writes nothing" 0 "$public_reads"

# Each refusal and each API error stops the setup before any write.
refuse() {
    local name=$1 state=$2 change=$3 needle=$4
    shift 4
    cp "$work/$state.json" "$work/state.json"
    [ -z "$change" ] || mutate "$change"
    run setup-public-repo.sh "$repo" "$@"
    expect_out "$name" 1 "$needle"
    expect_no_write "$name, before any write"
}
refuse "a login that is not an admin" private 's["repo"]["permissions"]["admin"] = False' \
    "refused: login jbqubit is not an admin of $repo"
refuse "a SHA-256 repository" private 's["hash"] = "sha256"' \
    "refused: $repo uses the hash algorithm sha256, not sha1"
refuse "a private repository with --flip" private '' \
    "refused: $repo is private; --flip is for a public repository" --flip
refuse "a public repository without --flip" public '' \
    "refused: $repo is public; set it up with --flip"
refuse "an actor whose id changed" private 's["collaborators"][0]["id"] = 7' \
    "refused: actor jbqubit has the id 7, not 20543958"
refuse "a collaborator whose id changed" private 's["collaborators"][2]["id"] = 7' \
    "refused: actor pbanner has the id 7, not 53546824"
STUB_FAIL="GET repos/$repo/hash-algorithm" refuse "an API error on a read" private '' \
    "stopped: GET repos/$repo/hash-algorithm: {\"message\": \"Server Error\"}"
cp "$work/private.json" "$work/state.json"
mutate 's["actions"]["actions/permissions"]["allowed_actions"] = "local_only"'
STUB_FAIL="PUT repos/$repo/actions/permissions" run setup-public-repo.sh "$repo"
expect_out "an API error on a write" 1 "stopped: PUT repos/$repo/actions/permissions"
pass_or_fail "an API error on a write stops there" \
    "$([ "$(tail -1 "$work/calls" | cut -d' ' -f1-2)" = \
        "PUT repos/$repo/actions/permissions" ] && echo 1 || echo 0)" "$(cat "$work/calls")"
run setup-public-repo.sh "$repo" extra
expect_out "a usage error" 2 "Usage: tools/public-repo.py"

# The check passes on the state the setup leaves, private and public, and reads only.
cp "$work/private.json" "$work/state.json"
run check-public-settings.sh "$repo"
expect_out "the check of the private setup" 0 "check-public-settings: $repo: every setting"
expect_out "the check prints each setting" 0 \
    'ok writers, collaborators: ["jbqubit","pbanner","prakriti-shahi"]'
expect_no_write "the check of the private setup"
# The fixture's base permission is read; none is stricter and passes too.
mutate 's["org"]["default_repository_permission"] = "none"'
run check-public-settings.sh "$repo"
expect_out "the check with a base permission of none" 0 \
    'ok organization lab: {"plan":{"name":"team"},"default_repository_permission":"none"}'
cp "$work/public.json" "$work/state.json"
run check-public-settings.sh "$repo" --flip
expect_out "the check of the public setup" 0 "check-public-settings: $repo: every setting"
expect_no_write "the check of the public setup"

# mismatch <state> <name> <change> <needle> [--flip]: the check of <state>, changed by
# <change>, fails and names the mismatch.
mismatch() {
    local state=$1 name=$2 change=$3 needle=$4
    shift 4
    cp "$work/$state.json" "$work/state.json"
    mutate "$change"
    run check-public-settings.sh "$repo" "$@"
    expect_out "$name" 1 "MISMATCH $needle"
}
mismatch private "a Free plan" 's["org"]["plan"]["name"] = "free"' \
    'organization lab: plan.name: "free", expected "team"'
mismatch private "a base permission of write" \
    's["org"]["default_repository_permission"] = "write"' \
    'organization lab: default_repository_permission: "write",'\
' expected one of ["none","read"]'
mismatch private "no base permission stated" \
    's["org"].pop("default_repository_permission")' \
    'organization lab: default_repository_permission: "absent", expected one of'
mismatch private "another writer" \
    's["collaborators"][1]["permissions"]["push"] = True' \
    "writers, collaborators: reader (read) may write"
mismatch private "a team that writes" 's["teams"][0]["permissions"]["push"] = True' \
    "writers, teams: readers (pull) may write"
mismatch private "the wiki on" 's["repo"]["has_wiki"] = True' \
    "features and merging: has_wiki: true, expected false"
mismatch private "merge commits disabled" 's["repo"]["allow_merge_commit"] = False' \
    "features and merging: allow_merge_commit: false, expected true"
mismatch public "squash allowed after going public" \
    's["repo"]["allow_squash_merge"] = True' \
    "features and merging: allow_squash_merge: true, expected false" --flip
mismatch private "rebase allowed" 's["repo"]["allow_rebase_merge"] = True' \
    "features and merging: allow_rebase_merge: true, expected false"
mismatch private "the merge title" 's["repo"]["merge_commit_title"] = "MERGE_MESSAGE"' \
    "features and merging: merge_commit_title"
mismatch private "the merge message" 's["repo"]["merge_commit_message"] = "PR_TITLE"' \
    "features and merging: merge_commit_message"
mismatch private "forking while private" 's["repo"]["allow_forking"] = True' \
    "forking, private: allow_forking: true, expected false"
mismatch private "selected actions while private" \
    's["actions"]["actions/permissions"]["allowed_actions"] = "selected"' \
    'Actions allowed, private: allowed_actions: "selected", expected "all"'
mismatch public "every action allowed when public" \
    's["actions"]["actions/permissions"]["allowed_actions"] = "all"' \
    'Actions allowed, public: allowed_actions: "all", expected "selected"' --flip
mismatch public "SHA pinning off when public" \
    's["actions"]["actions/permissions"]["sha_pinning_required"] = False' \
    "Actions allowed, public: sha_pinning_required: false, expected true" --flip
mismatch public "an action not pinned allowed" \
    's["actions"]["actions/permissions/selected-actions"]["patterns_allowed"].append(
        "x/y@*")' \
    "Actions selected: patterns_allowed" --flip
mismatch private "a write token" \
    's["actions"]["actions/permissions/workflow"].update(
        default_workflow_permissions="write")' \
    "Actions token: default_workflow_permissions"
mismatch private "Actions approving pull requests" \
    's["actions"]["actions/permissions/workflow"].update(
        can_approve_pull_request_reviews=True)' \
    "Actions token: can_approve_pull_request_reviews"
mismatch private "main bypassed always" \
    's["rulesets"][3]["bypass_actors"][0]["bypass_mode"] = "always"' \
    'ruleset main: bypass_actors[User 20543958].bypass_mode: "always", expected'
mismatch private "a collaborator bypasses main" \
    's["rulesets"][3]["bypass_actors"].append({"actor_type": "User",
        "actor_id": 53546824, "bypass_mode": "pull_request"})' \
    "ruleset main: bypass_actors"
mismatch private "a collaborator dropped from all branches" \
    's["rulesets"][1]["bypass_actors"].pop()' "ruleset all-branches: bypass_actors"
mismatch private "a bypass actor added" \
    's["rulesets"][1]["bypass_actors"].append({"actor_type": "Team", "actor_id": 7,
        "bypass_mode": "always"})' \
    "ruleset all-branches: bypass_actors"
mismatch private "a required check dropped" \
    's["rulesets"][3]["rules"][1]["parameters"]["required_status_checks"].pop()' \
    "ruleset main: rules[required_status_checks].parameters.required_status_checks"
mismatch private "a ruleset disabled" 's["rulesets"][2]["enforcement"] = "disabled"' \
    'ruleset all-tags: enforcement: "disabled", expected "active"'
mismatch private "a ruleset deleted" 's["rulesets"].pop(0)' "ruleset ai-branches: absent"
mismatch private "a ruleset the files lack" \
    's["rulesets"].append(dict(s["rulesets"][0], id=200, name="extra"))' \
    "ruleset extra: a ruleset tools/rulesets/ does not hold"
mismatch private "the push ruleset deleted" 's["rulesets"].pop(4)' \
    "ruleset private-push: absent"
mismatch private "a SHA-256 repository" 's["hash"] = "sha256"' \
    'hash algorithm: hash_algorithm: "sha256", expected "sha1"'
mismatch private "a public repository without --flip" \
    's["repo"]["visibility"] = "public"' 'visibility: visibility: "public"'
mismatch public "a private repository with --flip" 's["repo"]["visibility"] = "private"' \
    'visibility: visibility: "private", expected "public"' --flip
mismatch public "forking off when public" 's["repo"]["allow_forking"] = False' \
    "forking, public: allow_forking: false, expected true" --flip
mismatch public "the push ruleset left" \
    's["rulesets"].append(json.load(open(sys.argv[1][:-len("state.json")] + "private.json"))
        ["rulesets"][4])' \
    "ruleset private-push: present on a public repository" --flip
mismatch public "secret scanning off" \
    's["repo"]["security_and_analysis"]["secret_scanning"]["status"] = "disabled"' \
    "secret scanning: security_and_analysis.secret_scanning.status" --flip
mismatch public "push protection off" \
    's["repo"]["security_and_analysis"]["secret_scanning_push_protection"] = {}' \
    "secret scanning: security_and_analysis.secret_scanning_push_protection.status" \
    --flip
mismatch public "private vulnerability reporting off" 's["pvr"] = False' \
    "private vulnerability reporting: enabled: false, expected true" --flip
mismatch public "first-time contributors not held" \
    's["actions"]["actions/permissions/fork-pr-contributor-approval"].update(
        approval_policy="first_time_contributors_new_to_github")' \
    "Actions fork approval: approval_policy" --flip

# A setting the server refuses to read is a mismatch naming the request, and the check
# goes on to the rest.
cp "$work/private.json" "$work/state.json"
STUB_FAIL="GET repos/$repo/actions/permissions/workflow" \
    run check-public-settings.sh "$repo"
expect_out "a refused read" 1 \
    "MISMATCH Actions token: GET repos/$repo/actions/permissions/workflow: {"
expect_out "a refused read, then the rest" 1 "ok ruleset main"

echo "test-public-repo: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
