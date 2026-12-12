#!/usr/bin/env bash
# Check that the tree of a commit may be published: list every violation, as a path and
# the rule it breaks, and fail if there is any. The tree is read from the object store,
# not the working directory, so a commit about to be pushed is checked as it is.
#
# Usage: tools/check-public-tree.sh [<rev>]   (default HEAD)
#        tools/check-public-tree.sh --introduced <rev-list-arg>...
# Exit 0 pass, 1 a violation, 2 usage or environment error.
#
# The first form checks every rule on the tree of <rev>. The second checks rules (a) to
# (f) on every file version that the commits `git rev-list <rev-list-arg>...` selects
# introduce: each path whose blob a commit adds or changes relative to any of its parents,
# or to the empty tree for a root commit. A file a later commit deletes is still pushed,
# so the tip's tree alone does not show it. A violation names the abbreviated commit.
# Example: --introduced origin/main..HEAD, or --introduced HEAD --branches --not
# --remotes=origin. The two forms differ only where stated:
#   - rule (d) reads the allowlist of the commit that introduces the blob, and takes it as
#     empty where that commit holds none, instead of failing with exit 2;
#   - rule (g) is not checked, since a file is ignored or not only in a whole tree.
#
# Rules:
#   (a) a PDF, by its name or by its first bytes;
#   (b) a path on the redaction list;
#   (c) a git-LFS pointer;
#   (d) a binary file not on tools/binary-allowlist.txt, as the commit holds it;
#   (e) a file larger than 1 000 000 bytes;
#   (f) a reference brittonlab/<name> to any repository not named in public_repos;
#   (g) a file that the commit's own .gitignore files cover.
set -euo pipefail

# The brittonlab repositories that are public. A reference to any other is private.
public_repos="Bifrost.jl Bifrost.jl-docs"
max_bytes=1000000
allowlist_path=tools/binary-allowlist.txt

usage() {
    echo "Usage: tools/check-public-tree.sh [<rev>]" >&2
    echo "       tools/check-public-tree.sh --introduced <rev-list-arg>..." >&2
    exit 2
}

introduced=0
case "$#:${1:-}" in
    0:) rev=HEAD ;;
    *:--introduced)
        [ "$#" -ge 2 ] || usage
        introduced=1
        shift
        ;;
    1:-*) usage ;;
    1:*) rev=$1 ;;
    *) usage ;;
esac

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

count=0
# violation <label> <path> <rule>
violation() {
    echo "check-public-tree: $1: $2: $3"
    count=$((count + 1))
}

# A blob's first bytes, read whole into a file so that no pipe is cut short.
starts_with() {
    git cat-file blob "$1" >"$work/blob"
    [ "$(head -c "${#2}" "$work/blob")" = "$2" ]
}

empty_tree=$(git hash-object -t tree /dev/null)

# check_tree <label> <tree> <allowlist>: rules (a) to (f) on every entry of <tree>, with
# <allowlist> the content of the allowlist that rule (d) reads.
check_tree() {
    local label=$1 tree=$2 allowlist=$3
    local entry meta path mode type sha size lower status hit ref rest line name private
    local public lower_name lower_public

    # Paths git's own content detection takes for binary, as `git diff` reports them.
    git diff --no-renames --numstat -z "$empty_tree" "$tree" | tr '\0' '\n' |
        sed -n 's/^-	-	//p' >"$work/binary"

    git ls-tree -r -l -z --full-tree "$tree" | tr '\0' '\n' >"$work/entries"
    while IFS= read -r entry; do
        meta=${entry%%	*}
        path=${entry#*	}
        set -- $meta
        mode=$1 type=$2 sha=$3 size=$4
        if [ "$type" != blob ]; then
            violation "$label" "$path" \
                "a $type entry (mode $mode), whose content is not checked"
            continue
        fi
        lower=$(printf '%s' "$path" | tr '[:upper:]' '[:lower:]')
        case "$lower" in
            *.pdf) violation "$label" "$path" "(a) a PDF" ;;
        esac
        case "$path" in
            test/reference-data/papers/*.pdf | test/reference-data/AGENTS.md | \
                test/reference-data/CLAUDE.md | test/archive/*)
                violation "$label" "$path" "(b) on the redaction list" ;;
        esac
        if [ "$size" -gt "$max_bytes" ]; then
            violation "$label" "$path" "(e) $size bytes, more than $max_bytes"
        fi
        if [ "$size" -ge 4 ] && starts_with "$sha" "%PDF"; then
            violation "$label" "$path" "(a) a PDF by its first bytes"
        fi
        if [ "$size" -lt 1024 ] &&
            starts_with "$sha" "version https://git-lfs.github.com/spec/v1"; then
            violation "$label" "$path" "(c) a git-LFS pointer"
        fi
        if grep -qxF -- "$path" "$work/binary" &&
            ! printf '%s\n' "$allowlist" | grep -qxF -- "$sha $path"; then
            violation "$label" "$path" \
                "(d) binary, blob $sha, not on $allowlist_path"
        fi
    done <"$work/entries"

    # (f): each match is "<tree>:<path>:<line>:brittonlab/<name>"; a path may hold a
    # colon. A backslash is taken in, and dropped from the name, so that a name escaped
    # in a regular expression still counts.
    status=0
    git grep -I -n --no-column -o -i -E 'brittonlab/[a-z0-9._\\-]+' "$tree" \
        >"$work/refs" || status=$?
    [ "$status" -le 1 ] || { echo "check-public-tree: git grep failed" >&2; exit 2; }
    while IFS= read -r hit; do
        ref=${hit##*:}
        rest=${hit%:*}
        line=${rest##*:}
        path=${rest%:*}
        path=${path#"$tree:"}
        name=$(printf '%s' "${ref#*/}" | tr -d '\\')
        # A sentence may end right after the name.
        while case "$name" in *.) true ;; *) false ;; esac; do name=${name%.}; done
        name=${name%.git}
        private=1
        for public in $public_repos; do
            lower_name=$(printf '%s' "$name" | tr '[:upper:]' '[:lower:]')
            lower_public=$(printf '%s' "$public" | tr '[:upper:]' '[:lower:]')
            [ "$lower_name" = "$lower_public" ] && private=0
        done
        if [ "$private" -eq 1 ]; then
            violation "$label" "$path" "(f) line $line names the private repository $ref"
        fi
    done <"$work/refs"
}

# check_ignored <label> <tree>: rule (g). The tree's .gitignore files, written into an
# empty repository beside the directories of every path, decide what is ignored there; no
# other exclude file applies.
check_ignored() {
    local label=$1 tree=$2 path status
    mkdir "$work/g"
    git -C "$work/g" init -q
    git ls-tree -r -z --name-only --full-tree "$tree" | tr '\0' '\n' >"$work/paths"
    while IFS= read -r path; do
        case "$path" in */*) mkdir -p "$work/g/${path%/*}" ;; esac
        case "$path" in
            .gitignore | */.gitignore)
                git cat-file blob "$tree:$path" >"$work/g/$path" ;;
        esac
    done <"$work/paths"
    tr '\n' '\0' <"$work/paths" >"$work/paths0"
    status=0
    git -C "$work/g" -c core.excludesFile=/dev/null check-ignore --no-index --stdin -z \
        <"$work/paths0" >"$work/ignored0" || status=$?
    [ "$status" -le 1 ] ||
        { echo "check-public-tree: git check-ignore failed" >&2; exit 2; }
    tr '\0' '\n' <"$work/ignored0" >"$work/ignored"
    while IFS= read -r path; do
        violation "$label" "$path" "(g) covered by .gitignore"
    done <"$work/ignored"
}

if [ "$introduced" -eq 0 ]; then
    if ! tree=$(git rev-parse --verify --quiet "$rev^{tree}"); then
        echo "check-public-tree: rev $rev does not name a commit or tree" >&2
        exit 2
    fi
    if ! allowlist=$(git cat-file blob "$tree:$allowlist_path" 2>/dev/null); then
        echo "check-public-tree: $rev has no $allowlist_path" >&2
        exit 2
    fi
    check_tree "$rev" "$tree" "$allowlist"
    check_ignored "$rev" "$tree"
    if [ "$count" -gt 0 ]; then
        echo "check-public-tree: $rev: $count violation(s)" >&2
        exit 1
    fi
    echo "check-public-tree: $rev: no violation"
    exit 0
fi

if ! git rev-list --reverse "$@" >"$work/commits"; then
    echo "check-public-tree: git rev-list $* failed" >&2
    exit 2
fi
selected=$(wc -l <"$work/commits" | tr -d ' ')
if [ "$selected" -eq 0 ]; then
    echo "check-public-tree: git rev-list $* selects no commit; nothing to check"
    exit 0
fi

# Each commit's introduced files are gathered into a tree of their own, which
# check_tree reads like any other. Those trees are written to a temporary object
# directory, so that the check adds nothing to the repository.
objects=$(cd "$(git rev-parse --git-path objects)" && pwd)
mkdir "$work/objects"
alternates=${GIT_ALTERNATE_OBJECT_DIRECTORIES:+:$GIT_ALTERNATE_OBJECT_DIRECTORIES}
export GIT_ALTERNATE_OBJECT_DIRECTORIES="$objects$alternates"
export GIT_OBJECT_DIRECTORY="$work/objects"

while IFS= read -r commit; do
    # Raw records ":<old mode> <new mode> <old sha> <new sha> <status>" and a path; a
    # merge commit lists its changes against each parent in turn.
    if ! git diff-tree -r -m --root --no-renames --no-commit-id --diff-filter=d -z \
        "$commit" >"$work/raw"; then
        echo "check-public-tree: git diff-tree $commit failed" >&2
        exit 2
    fi
    : >"$work/index-info"
    while IFS= read -r -d '' meta && IFS= read -r -d '' path; do
        set -- $meta
        printf '%s %s\t%s\0' "$2" "$4" "$path" >>"$work/index-info"
    done <"$work/raw"
    [ -s "$work/index-info" ] || continue
    rm -f "$work/index"
    GIT_INDEX_FILE="$work/index" git update-index -z --add --index-info \
        <"$work/index-info"
    tree=$(GIT_INDEX_FILE="$work/index" git write-tree)
    allowlist=$(git cat-file blob "$commit:$allowlist_path" 2>/dev/null) || allowlist=
    check_tree "$(git rev-parse --short "$commit")" "$tree" "$allowlist"
done <"$work/commits"

if [ "$count" -gt 0 ]; then
    echo "check-public-tree: $selected commit(s) introduce $count violation(s)" >&2
    exit 1
fi
echo "check-public-tree: $selected commit(s) introduce no violation"
