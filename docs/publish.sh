#!/usr/bin/env bash
# Publish the manual with the annotated PDF of every paper under publications/, each a
# folder that holds a docs-pages.toml. The entry point is
# `docs/render.sh --publish [--rebuild]`.
#
# --check-only runs the same site and PDF checks from the working tree and leaves
# a local preview. Only publishing requires a publishable commit.
set -euo pipefail

check_only=false
if [[ ${1:-} == --check-only ]]; then
  check_only=true
  shift
fi
if [[ $# -gt 1 || ( $# == 1 && $1 != --rebuild && $1 != reuse-notebooks ) ]]; then
  echo "usage: docs/publish.sh [--check-only] [--rebuild | reuse-notebooks]" >&2
  exit 2
fi
flags=()
[[ ${1:-} != --rebuild ]] || flags+=(--rebuild)
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$root/publications/tools/render-progress.sh"
progress_prefixes=("$root/")
# No figure opens a window, whatever the shell sets.
julia=(env -u DISPLAY -u WAYLAND_DISPLAY "${JULIA_BIN:-julia}")
log=$root/docs/publish.log
: > "$log"

if [[ $check_only == false ]]; then
  phase "Checking that the commit can be published" 1
  step_say "docs/manual-version.jl publishable" \
    "${julia[@]}" --startup-file=no "$root/docs/manual-version.jl" publishable
fi

_build_manual() {
  (cd "$root" &&
     "${julia[@]}" --project=docs -e 'using Pkg; Pkg.instantiate()' &&
     "${julia[@]}" --project=docs docs/make.jl publish-build "${flags[@]}")
}
phase "Building the manual as it is published" 1
step_build "docs/make.jl publish-build${flags[*]:+ ${flags[*]}}" "$log" _build_manual

# The same papers as publication_papers in docs/publication-pdf.jl; docs/publish-push.jl
# refuses a paper with no PDF rendered here.
papers=("$root"/publications/*/docs-pages.toml)
papers=("${papers[@]%/docs-pages.toml}")
for publication in "${papers[@]}"; do
  if ! BIFROST_PUBLISH_RENDER=1 "$publication/paper/tools/render.sh" "${flags[@]}"; then
    echo "publish: the PDF of publications/${publication##*/} failed; nothing is" \
         "published" >&2
    exit 1
  fi
done

# Every link of each posted PDF: those into the folders this publish rewrites against
# docs/build, and every other one over the network before deployment.
posted=(python3 "$root/publications/tools/check-posted-pdfs.py")
records=("${papers[@]/%//posted.toml}")
folder=$("${julia[@]}" --startup-file=no "$root/docs/manual-version.jl" folder)
link=$("${julia[@]}" --startup-file=no "$root/docs/manual-version.jl" link)
paths=(--path "$folder")
[[ $link == "$folder" ]] || paths+=(--path "$link")
phase "Checking the posted PDFs against the manual" 1
if ! step_say "check-posted-pdfs.py manual" "${posted[@]}" manual \
       --manual "$root/docs/build" "${paths[@]}" "${records[@]}"; then
  echo "publish: a link of a posted PDF is broken in the manual; nothing is published" >&2
  exit 1
fi

phase "Checking the other links of the posted PDFs" 1
step_say "check-posted-pdfs.py network" "${posted[@]}" network "${paths[@]}" "${records[@]}"

stage=("${julia[@]}" --startup-file=no --project=docs "$root/docs/publish-push.jl")
if [[ $check_only == false ]]; then
  phase "Checking the assembled site and publishing" 1
  step_build "docs/publish-push.jl" "$log" "${stage[@]}"
  tail -n 1 "$log"
else
  phase "Checking the assembled site" 1
  step_build "docs/publish-push.jl --check-only" "$log" "${stage[@]}" --check-only
  tail -n 1 "$log"
fi
