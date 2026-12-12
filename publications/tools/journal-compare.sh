#!/usr/bin/env bash
# Check that the journal edition of a paper under publications/ matches the one at git
# revision REF, page by page. Marks must not change the journal edition, so after adding
# or moving marks every page must match the revision you started from.
#
# Usage: publications/tools/journal-compare.sh PUBLICATION REF
#
# PUBLICATION is the paper's folder, publications/<paper>. Renders the journal edition of
# the working tree, with its generated inputs made as paper/tools/render.sh makes them,
# and that of REF, with REF's own marks and bibliography and the working tree's generated
# inputs where REF has none of its own. Exits non-zero if a page differs, or the number of
# pages does. Needs what render.sh needs, and poppler's pdftoppm.
set -euo pipefail

case "${1:-}" in
  -h|--help) sed -n '2,/^[^#]/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
esac
if [ $# -ne 2 ]; then
  echo "journal-compare: give PUBLICATION and REF; --help says more" >&2
  exit 2
fi
paper=$(cd "$1" && pwd)/paper
ref=$2
source "$(dirname "$0")/render-steps.sh"

make_inputs
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
then_paper="$work/${paper#"$root/"}"
# The revision's own bibliography, if it has the registry and the paper has the hook.
then_bibliography=false
if declare -F paper_bibliography > /dev/null &&
   git -C "$root" cat-file -e "$ref:src/utils/refs.bib" 2> /dev/null; then
  then_bibliography=true
fi
steps=3
declare -F paper_bibliography > /dev/null && steps=$((steps + 1))
[[ $then_bibliography == true ]] && steps=$((steps + 1))

phase "Rendering the journal editions" "$steps"
if declare -F paper_bibliography > /dev/null; then
  step_say "writing the bibliography of the working tree" \
    paper_bibliography "$paper" "$root/src/utils/refs.bib"
fi
compile "latexmk, the journal edition of the working tree" "$paper" journal "$work/now" \
  "$tools"

git -C "$root" archive "$ref" -- "${paper#"$root/"}" | tar -x -C "$work"
# The revision's own marks, if it has the shared ones.
then_tools=$tools
if git -C "$root" cat-file -e "$ref:publications/tools/link-marks.tex" 2> /dev/null; then
  git -C "$root" archive "$ref" -- publications/tools | tar -x -C "$work"
  then_tools="$work/publications/tools"
fi
# Compare manuscript edits with the same generated inputs: each file git ignores under
# paper/, unless the revision carries its own.
while IFS= read -r asset; do
  if [[ ! -e "$then_paper/$asset" ]]; then
    mkdir -p "$(dirname "$then_paper/$asset")"
    cp "$paper/$asset" "$then_paper/$asset"
  fi
done < <(git -C "$paper" ls-files --others --ignored --exclude-standard -- . |
           grep -v '^build/')
step "checking out the paper at $ref"
if [[ $then_bibliography == true ]]; then
  mkdir -p "$work/registry"
  git -C "$root" show "$ref:src/utils/refs.bib" > "$work/registry/refs.bib"
  if git -C "$root" cat-file -e "$ref:src/utils/refs_abbreviation.toml" 2> /dev/null; then
    git -C "$root" show "$ref:src/utils/refs_abbreviation.toml" \
      > "$work/registry/refs_abbreviation.toml"
  fi
  step_say "writing the bibliography of $ref" \
    paper_bibliography "$then_paper" "$work/registry/refs.bib"
fi
compile "latexmk, the journal edition of $ref" "$then_paper" journal "$work/then" \
  "$then_tools"

phase "Comparing the pages" 1
pdftoppm -r 72 -png "$work/then/main.pdf" "$work/then/page"
pdftoppm -r 72 -png "$work/now/main.pdf" "$work/now/page"
differing=()
for then in "$work"/then/page-*.png; do
  now="$work/now/${then##*/}"
  if ! cmp -s "$then" "$now"; then
    page=${then##*-}
    differing+=("${page%.png}")
  fi
done
pages_then=$(ls "$work"/then/page-*.png | wc -l)
pages_now=$(ls "$work"/now/page-*.png | wc -l)
if [ "${#differing[@]}" -gt 0 ] || [ "$pages_then" -ne "$pages_now" ]; then
  step "the journal edition differs from $ref"
  for page in "${differing[@]}"; do
    echo "journal-compare: page $page of the journal edition differs from $ref" >&2
  done
  echo "journal-compare: the journal edition differs from $ref ($pages_now pages now," \
       "$pages_then then, ${#differing[@]} differing)" >&2
  exit 1
fi
step "the journal edition matches $ref on all $pages_now pages"
echo "journal edition matches $ref on all $pages_now pages"
