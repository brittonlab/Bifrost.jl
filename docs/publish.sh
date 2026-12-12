#!/usr/bin/env bash
# Publish the manual with the annotated PDF of every paper under publications/, each a
# folder that holds a docs-pages.toml. `docs/make.jl publish [reuse-notebooks]` runs this
# script with its argument, and a paper's `paper/tools/render.sh --publish` runs that.
#
# Usage: docs/publish.sh [reuse-notebooks]
#
# In order; a step that fails stops the publish, and nothing is pushed:
#
#   1. The commit must be publishable (docs/manual-version.jl publishable).
#   2. docs/make.jl publish-build builds the manual into docs/build as it is published,
#      with the notebooks' pages reused when reuse-notebooks is given.
#   3. Each paper's paper/tools/render.sh, through its internal entry
#      BIFROST_PUBLISH_RENDER, makes again each of the paper's generated inputs that is
#      stale, or every one unless reuse-notebooks is given; resolves its marks at the
#      published address of this commit's manual; runs LaTeX; and checks every link of
#      the PDF against docs/build.
#   4. check-posted-pdfs.py manual checks each link of every posted PDF, as each paper's
#      posted.toml records them, into the folders this publish rewrites, against
#      docs/build.
#   5. docs/publish-push.jl puts each PDF into docs/build, beside the paper's page,
#      rewrites the AI name in the messages of Pluto's frontend, checks the site and the
#      commit message with tools/check-ai-mentions.py, and pushes docs/build to
#      BIFROST_DOCS_REMOTE.
#
# Then check-posted-pdfs.py network opens every other link of the posted PDFs. A link
# that fails is listed and makes the publish exit non-zero; the push stands.
#
# Each phase and step reports itself through publications/tools/render-progress.sh. The
# build and the push of the manual log to docs/publish.log, and each paper's render to
# its own logs.
set -euo pipefail

if [[ $# -gt 1 || ( $# -eq 1 && $1 != reuse-notebooks ) ]]; then
  echo "publish: the one argument is reuse-notebooks; got $*" >&2
  exit 2
fi
reuse=("$@")
# Without reuse-notebooks, every notebook of the papers runs again, as of the manual.
figures=(--figures)
[[ ${#reuse[@]} -eq 0 ]] || figures=()
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$root/publications/tools/render-progress.sh"
progress_prefixes=("$root/")
# No figure opens a window, whatever the shell sets.
julia=(env -u DISPLAY -u WAYLAND_DISPLAY "${JULIA_BIN:-julia}")
log=$root/docs/publish.log
: > "$log"

phase "Checking that the commit can be published" 1
step_say "docs/manual-version.jl publishable" \
  "${julia[@]}" --startup-file=no "$root/docs/manual-version.jl" publishable

_build_manual() {
  (cd "$root" &&
     "${julia[@]}" --project=docs -e 'using Pkg; Pkg.instantiate()' &&
     "${julia[@]}" --project=docs docs/make.jl publish-build "${reuse[@]}")
}
phase "Building the manual as it is published" 1
step_run "docs/make.jl publish-build${reuse[*]:+ ${reuse[*]}}" "$log" _build_manual

# The same papers as publication_papers in docs/publication-pdf.jl; docs/publish-push.jl
# refuses a paper with no PDF rendered here.
papers=("$root"/publications/*/docs-pages.toml)
papers=("${papers[@]%/docs-pages.toml}")
for publication in "${papers[@]}"; do
  if ! BIFROST_PUBLISH_RENDER=1 "$publication/paper/tools/render.sh" "${figures[@]}"; then
    echo "publish: the PDF of publications/${publication##*/} failed; nothing is" \
         "published" >&2
    exit 1
  fi
done

# Every link of each posted PDF: those into the folders this publish rewrites against
# docs/build before the push, and every other one over the network after it.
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

phase "Publishing" 1
step_run "docs/publish-push.jl: each PDF into docs/build, then the push" "$log" \
  "${julia[@]}" --startup-file=no --project=docs "$root/docs/publish-push.jl"
tail -n 1 "$log"

phase "Checking the other links of the posted PDFs" 1
if ! step_say "check-posted-pdfs.py network" "${posted[@]}" network "${paths[@]}" \
       "${records[@]}"; then
  echo "publish: the manual is published, and a link of a posted PDF fails, as listed" >&2
  exit 1
fi
