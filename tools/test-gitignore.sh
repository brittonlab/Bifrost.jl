#!/usr/bin/env bash
# T-GUARDRAIL: the repository's .gitignore makes `git add` skip a PDF, in any letter case
# and at any depth, and a Pluto backup of a notebook, and lets the near misses through.
# Only `git add -f` stages a skipped file, which the pdf-guard hook then refuses.
set -euo pipefail

# The root .gitignore alone decides, in an empty repository: no user, system or clone
# exclude file applies.
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work" GIT_CONFIG_NOSYSTEM=1 GIT_CONFIG_GLOBAL=/dev/null
git init -q "$work/repo"
cp "$root/.gitignore" "$work/repo/.gitignore"
cd "$work/repo"

passed=0
failed=0

# expect <ignored: 1 or 0> <path>...
expect() {
    local want=$1 path got
    shift
    for path in "$@"; do
        got=0
        git -c core.excludesFile=/dev/null check-ignore --no-index -q -- "$path" && got=1
        if [ "$got" -eq "$want" ]; then
            passed=$((passed + 1))
        else
            failed=$((failed + 1))
            echo "FAIL $path: expected ignored=$want, got $got" >&2
        fi
    done
}

expect 1 x.pdf X.PDF docs/src/a.Pdf publications/p/paper/notes.pDf
expect 0 x.pdf.txt pdf docs/pdf/a.md x.pdfx
expect 1 'docs/src/notebook backup 1.jl' 'a backup 12.jl'
expect 0 'notebook backup.jl' 'notebook-backup-1.jl' 'notebook backup 1.jl.txt'

echo "test-gitignore: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
