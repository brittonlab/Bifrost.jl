#!/usr/bin/env bash
# T-GUARDRAIL: tools/check-public-tree.sh passes a clean tree, fails a tree that breaks
# any one of its rules (a) to (g) and names the path and the rule, lets an allowlisted
# binary through only as the blob listed, and lists every violation, not only the first.
# Its --introduced form catches a violation of rules (a) to (f) that a commit in the range
# brings in and a later one removes, in a root or a merge commit too, while the tree form
# passes the tip.
# The repository is throwaway, built in a temporary directory.
set -euo pipefail

check="$(cd "$(dirname "$0")" && pwd)/check-public-tree.sh"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Fixed identity and dates, and no user or system configuration, so the hashes and the
# outcome do not depend on the machine.
export HOME="$work" GIT_CONFIG_NOSYSTEM=1 GIT_CONFIG_GLOBAL=/dev/null
export GIT_AUTHOR_NAME=fixture GIT_AUTHOR_EMAIL=fixture@example.invalid
export GIT_COMMITTER_NAME=fixture GIT_COMMITTER_EMAIL=fixture@example.invalid
export GIT_AUTHOR_DATE='2001-02-03T04:05:06Z' GIT_COMMITTER_DATE='2001-02-03T04:05:06Z'

repo="$work/repo"
git init -q "$repo"
cd "$repo"
export GIT_INDEX_FILE="$work/index"

# Written in two parts, so that this file does not itself name a private repository.
org=brittonlab

blob() { git hash-object -w --stdin; }

allow_header='# <blob-sha> <path>'
clean="$(printf '# Fixture\n' | blob) README.md
$(printf '*.log\n!keep.log\n' | blob) .gitignore
$(printf '%s\n' "$allow_header" | blob) tools/binary-allowlist.txt"

# commit_with [<blob-sha> <path>]...: a commit of the clean tree with these entries added
# or replaced. Its parents are given by $parents, as options -p <commit>, none by default.
parents=
commit_with() {
    rm -f "$GIT_INDEX_FILE"
    local entries=$clean
    while [ "$#" -gt 0 ]; do
        entries="$entries
$1 $2"
        shift 2
    done
    local sha path
    while read -r sha path; do
        git update-index --add --cacheinfo 100644 "$sha" "$path"
    done <<EOF
$entries
EOF
    printf 'fixture\n' | git commit-tree $parents "$(git write-tree)"
}

passed=0
failed=0

# expect <name> <exit code> <args> [<needle>...]: run the check with <args>, split at
# spaces, and require its exit code and that its output contains every <needle>.
expect() {
    local name=$1 code=$2 args=$3
    shift 3
    local out got=0 ok=1 needle
    out=$("$check" $args 2>&1) || got=$?
    [ "$got" -eq "$code" ] || ok=0
    for needle in "$@"; do
        printf '%s' "$out" | grep -qF -- "$needle" || ok=0
    done
    if [ "$ok" -eq 1 ]; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        echo "FAIL $name: expected exit $code with: $*; got exit $got:" >&2
        printf '%s\n' "$out" | sed 's/^/  | /' >&2
    fi
}

text=$(printf 'plain text\n' | blob)
binary=$(printf 'PNG\0\1\2\3' | blob)
other_binary=$(printf 'PNG\0\3\2\1' | blob)
lfs=$(printf 'version https://git-lfs.github.com/spec/v1\noid sha256:%s\nsize 12\n' \
    0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef | blob)
# Each a cut-down PDF header, so that the tree holds no real PDF.
pdf_magic=$(printf '%%PDF-1.4\n' | blob)
limit=$(head -c 1000000 /dev/zero | tr '\0' 'x' | blob)
over_limit=$(head -c 1000001 /dev/zero | tr '\0' 'x' | blob)
allowlist=$(printf '%s\n%s fig/plot.png\n' "$allow_header" "$binary" | blob)

expect "clean tree" 0 "$(commit_with)" "no violation"
expect "a file of exactly the size limit" 0 "$(commit_with "$limit" data/limit.txt)"
expect "an ignored pattern re-included" 0 "$(commit_with "$text" keep.log)"

expect "(a) a PDF by its name" 1 "$(commit_with "$text" doc/Paper.PDF)" \
    "doc/Paper.PDF: (a) a PDF"
expect "(a) a PDF by its first bytes" 1 "$(commit_with "$pdf_magic" notes.txt)" \
    "notes.txt: (a) a PDF by its first bytes"
expect "(b) the redacted archive" 1 "$(commit_with "$text" test/archive/old.jl)" \
    "test/archive/old.jl: (b) on the redaction list"
expect "(b) the redacted agent notes" 1 \
    "$(commit_with "$text" test/reference-data/CLAUDE.md)" \
    "test/reference-data/CLAUDE.md: (b) on the redaction list"
expect "(c) a git-LFS pointer" 1 "$(commit_with "$lfs" data/big.csv)" \
    "data/big.csv: (c) a git-LFS pointer"
expect "(d) a binary not on the allowlist" 1 "$(commit_with "$binary" fig/plot.png)" \
    "fig/plot.png: (d) binary, blob $binary"
expect "(e) a file over the size limit" 1 "$(commit_with "$over_limit" data/huge.txt)" \
    "data/huge.txt: (e) 1000001 bytes"
expect "(g) a tracked file .gitignore covers" 1 "$(commit_with "$text" run.log)" \
    "run.log: (g) covered by .gitignore"
expect "(g) under a nested .gitignore" 1 "$(commit_with \
    "$(printf 'build/\n' | blob)" sub/.gitignore "$text" sub/build/out.txt)" \
    "sub/build/out.txt: (g) covered by .gitignore"

expect "an allowlisted binary" 0 \
    "$(commit_with "$allowlist" tools/binary-allowlist.txt "$binary" fig/plot.png)"
expect "an allowlisted path holding another blob" 1 "$(commit_with \
    "$allowlist" tools/binary-allowlist.txt "$other_binary" fig/plot.png)" \
    "fig/plot.png: (d) binary, blob $other_binary"
expect "an allowlisted blob at another path" 1 "$(commit_with \
    "$allowlist" tools/binary-allowlist.txt "$binary" fig/other.png)" \
    "fig/other.png: (d) binary"

for ref in "$org/private-notes" "https://github.com/$org/Private.git" \
    "git@github.com:$org/private-notes.git"; do
    mention=$(printf 'See %s here.\n' "$ref" | blob)
    expect "(f) $ref" 1 "$(commit_with "$mention" a.md)" \
        "a.md: (f) line 1 names the private repository $org/"
done
for ref in "$org/Bifrost.jl" "https://github.com/$org/Bifrost.jl-docs.git" \
    "git@github.com:$org/bifrost.jl." "$org/Bifrost\\.jl/blob"; do
    mention=$(printf 'See %s\n' "$ref" | blob)
    expect "public $ref" 0 "$(commit_with "$mention" a.md)"
done

expect "every violation listed" 1 \
    "$(commit_with "$text" test/archive/a.jl "$lfs" b.csv)" \
    "test/archive/a.jl: (b)" "b.csv: (c)" "2 violation(s)"
rm -f "$GIT_INDEX_FILE"
git update-index --add --cacheinfo 100644 "$text" README.md
expect "no allowlist" 2 "$(printf 'fixture\n' | git commit-tree "$(git write-tree)")" \
    "has no tools/binary-allowlist.txt"
expect "unknown rev" 2 no-such-rev "rev no-such-rev"

# The --introduced form. base is the clean root every range below starts from.
base=$(commit_with)

# deleted_later [<blob-sha> <path>]...: a clean tip whose parent, a child of base, adds
# these entries.
deleted_later() {
    local mid
    parents="-p $base"
    mid=$(commit_with "$@")
    parents="-p $mid"
    commit_with
}

private=$(printf 'See %s/private-notes here.\n' "$org" | blob)
while read -r rule sha path needle; do
    tip=$(deleted_later "$sha" "$path")
    expect "$rule, removed again: the tip's tree passes" 0 "$tip"
    expect "$rule only in an intermediate commit" 1 "--introduced $base..$tip" \
        "$(git rev-parse --short "$tip^"): $path: $needle" "2 commit(s) introduce 1"
done <<EOF
(a) $text doc/Paper.PDF (a) a PDF
(a) $pdf_magic notes.txt (a) a PDF by its first bytes
(b) $text test/archive/old.jl (b) on the redaction list
(c) $lfs data/big.csv (c) a git-LFS pointer
(d) $binary fig/plot.png (d) binary, blob $binary
(e) $over_limit data/huge.txt (e) 1000001 bytes
(f) $private a.md (f) line 1 names the private repository $org/private-notes
EOF

# A copy, not a new blob: the README's blob under a redacted path.
readme=$(git rev-parse "$base:README.md")
tip=$(deleted_later "$readme" test/reference-data/AGENTS.md)
expect "an existing blob copied under a redacted path" 1 "--introduced $base..$tip" \
    "$(git rev-parse --short "$tip^"): test/reference-data/AGENTS.md: (b)"

parents="-p $base"
clean_child=$(commit_with "$text" docs/a.md)
expect "a clean range" 0 "--introduced $base..$clean_child" \
    "1 commit(s) introduce no violation"
expect "an empty range" 0 "--introduced $base..$base" "selects no commit"
expect "an allowlisted binary brought in with its allowlist line" 0 "--introduced \
    $base..$(commit_with "$allowlist" tools/binary-allowlist.txt "$binary" fig/plot.png)"
# The allowlist that counts is the one in the commit that introduces the blob.
parents="-p $(commit_with "$binary" fig/plot.png)"
tip=$(commit_with "$allowlist" tools/binary-allowlist.txt "$binary" fig/plot.png)
expect "a binary allowlisted only later: the tip's tree passes" 0 "$tip"
expect "a binary allowlisted only later" 1 "--introduced $base..$tip" \
    "$(git rev-parse --short "$tip^"): fig/plot.png: (d)"

parents=
root=$(commit_with "$lfs" data/big.csv)
parents="-p $root"
tip=$(commit_with)
expect "a root commit in the range" 1 "--introduced $tip" \
    "$(git rev-parse --short "$root"): data/big.csv: (c)"

# Only the merge is selected, so it is the merge that must report what its second parent
# brings in.
parents="-p $base"
side=$(commit_with "$pdf_magic" notes.txt)
parents="-p $base -p $side"
merge=$(commit_with "$pdf_magic" notes.txt)
expect "a merge bringing in its second parent's file" 1 \
    "--introduced $merge --not $side" \
    "$(git rev-parse --short "$merge"): notes.txt: (a) a PDF by its first bytes" \
    "1 commit(s) introduce"

# A commit without the allowlist checks rule (d) against an empty one.
rm -f "$GIT_INDEX_FILE"
git update-index --add --cacheinfo 100644 "$binary" fig/plot.png
root=$(printf 'fixture\n' | git commit-tree "$(git write-tree)")
expect "a binary in a commit with no allowlist" 1 "--introduced $root" \
    "$(git rev-parse --short "$root"): fig/plot.png: (d)"

expect "--introduced with no range" 2 "--introduced" "Usage"
expect "--introduced with an unknown rev" 2 "--introduced no-such-rev" "rev-list"

echo "test-public-tree: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
