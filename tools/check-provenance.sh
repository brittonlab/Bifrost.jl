#!/usr/bin/env bash
# Check that every commit reachable from each <rev> descends from the root commit of the
# main ref, and from no other root, so that no unrelated history reaches the repository.
#
# Usage: tools/check-provenance.sh [--main <ref>] [--all] [<rev>...]
#   <ref> defaults to refs/remotes/origin/main, <rev> to HEAD. --all adds every ref in
#   the clone to the revs, so a clone holding any foreign history fails.
# Exit 0 pass, 1 a rev reaches a foreign root, 2 usage or environment error.
set -euo pipefail

# A replacement ref could hide a commit's parents from rev-list.
export GIT_NO_REPLACE_OBJECTS=1

usage() {
    echo "Usage: tools/check-provenance.sh [--main <ref>] [--all] [<rev>...]" >&2
    exit 2
}

main_ref=refs/remotes/origin/main
all=0
revs=()
while [ "$#" -gt 0 ]; do
    case "$1" in
        --main)
            [ "$#" -ge 2 ] || usage
            main_ref=$2
            shift 2
            ;;
        --all)
            all=1
            shift
            ;;
        -*) usage ;;
        *)
            revs+=("$1")
            shift
            ;;
    esac
done
[ "${#revs[@]}" -gt 0 ] || revs=(HEAD)
if [ "$all" -eq 1 ]; then
    for ref in $(git for-each-ref --format='%(refname)'); do
        revs+=("$ref")
    done
fi

# In a shallow clone the cut-off commits look like roots, so the check cannot be made.
if [ "$(git rev-parse --is-shallow-repository)" = true ]; then
    echo "check-provenance: this clone is shallow; run: git fetch --unshallow" >&2
    exit 2
fi

if ! git rev-parse --verify --quiet "$main_ref^{commit}" >/dev/null; then
    echo "check-provenance: main ref $main_ref does not name a commit" >&2
    exit 2
fi
main_roots=$(git rev-list --max-parents=0 "$main_ref")
if [ "$(printf '%s\n' "$main_roots" | wc -l)" -ne 1 ]; then
    echo "check-provenance: main ref $main_ref has more than one root:" \
        $main_roots >&2
    exit 2
fi
root=$main_roots

status=0
for rev in "${revs[@]}"; do
    if ! git rev-parse --verify --quiet "$rev^{commit}" >/dev/null; then
        echo "check-provenance: rev $rev does not name a commit" >&2
        exit 2
    fi
    for r in $(git rev-list --max-parents=0 "$rev"); do
        if [ "$r" != "$root" ]; then
            echo "check-provenance: rev $rev reaches root $r, which is not $root," \
                "the root of $main_ref" >&2
            status=1
        fi
    done
done
if [ "$status" -eq 0 ]; then
    if [ "${#revs[@]}" -eq 1 ]; then checked=${revs[0]}; else checked="${#revs[@]} revs"; fi
    echo "check-provenance: every root reachable from $checked is $root," \
        "the root of $main_ref"
fi
exit "$status"
