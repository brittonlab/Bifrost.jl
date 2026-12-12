#!/usr/bin/env bash
# T-GUARDRAIL: tools/check-provenance.sh passes every history that descends only from the
# root R of main, fails each kind of unrelated history, and refuses to judge a clone that
# cannot show its roots. Each case asserts the exit code and the coordinate the message
# must carry. The repositories are throwaway, built in a temporary directory.
set -euo pipefail

check="$(cd "$(dirname "$0")" && pwd)/check-provenance.sh"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Fixed identity and dates, and no user or system configuration, so the hashes and the
# outcome do not depend on the machine.
export HOME="$work" GIT_CONFIG_NOSYSTEM=1 GIT_CONFIG_GLOBAL=/dev/null
export GIT_AUTHOR_NAME=fixture GIT_AUTHOR_EMAIL=fixture@example.invalid
export GIT_COMMITTER_NAME=fixture GIT_COMMITTER_EMAIL=fixture@example.invalid
export GIT_AUTHOR_DATE='2001-02-03T04:05:06Z' GIT_COMMITTER_DATE='2001-02-03T04:05:06Z'

passed=0
failed=0

# expect <name> <exit code> <needle> <dir> <check args...>: run the check in <dir>, and
# require its exit code and that its output contains <needle> (empty: no requirement).
expect() {
    local name=$1 code=$2 needle=$3 dir=$4
    shift 4
    local out got=0
    out=$(cd "$dir" && "$check" "$@" 2>&1) || got=$?
    if [ "$got" -eq "$code" ] &&
        { [ -z "$needle" ] || printf '%s' "$out" | grep -qF -- "$needle"; }; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        echo "FAIL $name: expected exit $code with '$needle', got exit $got:" >&2
        printf '%s\n' "$out" | sed 's/^/  | /' >&2
    fi
}

# commit <message> <parent>...: a commit whose tree holds one file named after <message>.
commit() {
    local msg=$1 blob tree parents=""
    shift
    blob=$(printf '%s\n' "$msg" | git hash-object -w --stdin)
    tree=$(printf '100644 blob %s\t%s\n' "$blob" "$msg" | git mktree)
    for p in "$@"; do parents="$parents -p $p"; done
    # shellcheck disable=SC2086
    printf '%s\n' "$msg" | git commit-tree "$tree" $parents
}

repo="$work/repo"
git init -q "$repo"
cd "$repo"
R=$(commit r)
A=$(commit a "$R")
B=$(commit b "$A")
U=$(commit u)
V=$(commit v "$U")
M=$(commit merge "$B" "$V")
git update-ref refs/remotes/origin/main "$A"
git update-ref refs/heads/main "$A"
git update-ref refs/heads/work "$B"
git update-ref refs/heads/foreign "$V"
git update-ref refs/heads/merged "$M"
git update-ref refs/heads/two-roots "$M"

# Re-apply the commit V of the unrelated history onto main, as a cherry-pick does.
git checkout -q --detach "$A"
git cherry-pick "$V" >/dev/null
git update-ref refs/heads/picked HEAD
git checkout -q work

expect "history on R" 0 "$R" "$repo"
expect "named history on R" 0 "$R" "$repo" work
expect "unrelated root" 1 "rev foreign reaches root $U" "$repo" foreign
expect "merge of unrelated history" 1 "rev merged reaches root $U" "$repo" merged
expect "one foreign rev among good ones" 1 "rev foreign reaches root $U" "$repo" \
    work foreign
expect "cherry-picked onto R" 0 "$R" "$repo" picked
expect "main ref with two roots" 2 "refs/heads/two-roots has more than one root" \
    "$repo" --main refs/heads/two-roots work
expect "missing main ref" 2 "main ref refs/heads/absent" "$repo" --main refs/heads/absent
expect "unknown rev" 2 "rev no-such-rev" "$repo" no-such-rev
expect "unknown option" 2 "Usage:" "$repo" --bogus

# A clone whose refs all descend from R, then each kind of ref that brings in foreign
# history beside the clean branch being pushed.
all="$work/all"
git init -q "$all"
git -C "$all" fetch -q "$repo" work:refs/heads/work main:refs/remotes/origin/main
git -C "$all" symbolic-ref HEAD refs/heads/work
expect "every ref on R" 0 "$R" "$all" --all work
git -C "$all" fetch -q "$repo" foreign:refs/remotes/upstream/other
expect "a remote-tracking ref of an unrelated history" 1 \
    "rev refs/remotes/upstream/other reaches root $U" "$all" --all work
expect "the same without --all" 0 "$R" "$all" work
git -C "$all" update-ref -d refs/remotes/upstream/other
git -C "$all" update-ref refs/heads/stray "$V"
expect "an unrelated local branch not being pushed" 1 \
    "rev refs/heads/stray reaches root $U" "$all" --all work

# The shallow clone has an origin/main, so only the shallowness can stop the check.
git clone -q --no-single-branch --depth 1 "file://$repo" "$work/shallow" 2>/dev/null
expect "shallow clone" 2 "git fetch --unshallow" "$work/shallow"

echo "test-provenance: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
