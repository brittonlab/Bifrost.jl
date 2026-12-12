#!/usr/bin/env bash
# Render the repository's instruction files, or check the committed copies for drift.
set -euo pipefail

case "$#:${1:-}" in
    0:) mode=write ;;
    1:--check) mode=check ;;
    *) echo "Usage: tools/render-agents.sh [--check]" >&2; exit 2 ;;
esac

cd "$(dirname "$0")/.."
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
bar=$(printf '%*s' 92 '' | tr ' ' '#')

for file in AGENTS.md CLAUDE.md; do
    name=${file%.md}
    shared="$name-brittonlab.md"
    local_file="$name-local.md"
    [[ -f "$local_file" ]] || { echo "Missing $local_file" >&2; exit 1; }
    {
        printf '<!-- Generated from %s and %s by tools/render-agents.sh.\n' \
            "$shared" "$local_file"
        printf '     Edit the source files and run tools/render-agents.sh. -->\n\n'
        if [[ $file == CLAUDE.md ]]; then
            printf '@AGENTS.md\n\n'
        fi
        cat "$shared"
        if grep -q '[^[:space:]]' "$local_file"; then
            printf '\n\n%s\n%s\n\n# Repository-local instructions\n\n' "$bar" "$bar"
            cat "$local_file"
            [[ -z $(tail -c 1 "$local_file") ]] || printf '\n'
        fi
    } > "$work/$file"
done

status=0
for file in AGENTS.md CLAUDE.md; do
    if [[ $mode == check ]]; then
        if ! cmp -s "$work/$file" "$file"; then
            echo "$file is missing or stale. Run tools/render-agents.sh." >&2
            status=1
        fi
    else
        cp "$work/$file" "$file"
    fi
done
exit "$status"
