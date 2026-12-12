# Render a paper under publications/ with LuaLaTeX (latexmk) to paper/build/main.pdf.
#
# Usage: paper/tools/render.sh [--journal] [--figures] [--publish]
#
# --figures may accompany either of the others; --publish takes no --journal.
#
#   (no option)   everything local. Makes the generated inputs that are missing or older
#                 than their notebook, builds the manual into docs/build if it is stale
#                 (docs/make.jl reuse-notebooks), and always builds the PDF from main.tex
#                 as it stands: the annotated edition, linked to the manual in docs/build
#                 by file:// URLs, unless the journal switch in main.tex is on. The manual
#                 is stale when docs/manual-record.jl says so, or a mark of the paper does
#                 not resolve in it; the render says which. A paper's own text is not an
#                 input of the manual, so after an edit of the text the manual's page of
#                 the paper may lag.
#   --journal     the journal edition, whatever the switch says: the same main.tex with
#                 the links off. Builds no manual.
#   --figures     rebuilds every generated input, and builds the manual with every
#                 notebook rendered again.
#   --publish     publishes the manual with the annotated PDF of every paper
#                 (docs/make.jl publish reuse-notebooks, which runs docs/publish.sh). The
#                 manual is built as it is served, keeping the pages of unchanged
#                 notebooks, and each paper's generated inputs older than Bifrost's source
#                 are made again; each PDF links to the published manual at the path of
#                 this commit, v1.0 for a release tag v1.0.x, else draft. This paper's
#                 paper/build/main.pdf is then the PDF published. Needs a checkout with no
#                 uncommitted changes, and write access to BIFROST_DOCS_REMOTE.
#
# The render reports each phase and step as it runs (render-progress.sh); what the tools
# print goes to paper/build/inputs.log, paper/build/render.log and paper/docs-build.log,
# or docs/publish.log for a publish, and the end of the log of a step that fails is
# shown.
#
# Every mark resolves through the objects.inv of the manual in docs/build
# (link-anchors.py, which writes paper/link-anchors.tex); a mark that does not resolve
# stops the render. On a release tag, that inventory must be of the tag's minor version.
# After LaTeX, check-pdf-links.py opens every link of the annotated edition in docs/build.
#
# Internal entry, which a user does not type: with BIFROST_PUBLISH_RENDER set, and no
# option or --figures alone, a publish renders a paper against the manual it has built
# into docs/build. The render makes again each generated input that is missing, older
# than its notebook or older than Bifrost's source, or with --figures every one; resolves
# the marks at the published address of this commit's manual; checks every link against
# docs/build; and names the paper in each phase line. It builds no manual.
#
# A paper's paper/tools/render.sh sets `paper`, the paper/ folder, and sources this
# script, which takes the paper's own steps from paper/tools/hooks.sh (render-steps.sh
# beside it describes them). journal-compare.sh beside it compares the journal edition
# with that of a git revision.

source "$(dirname "${BASH_SOURCE[0]}")/render-steps.sh"
site=https://brittonlab.github.io/Bifrost.jl-docs
edition=as-is
publish=false

while [ $# -gt 0 ]; do
  case "$1" in
    --journal) edition=journal ;;
    --figures) rebuild_figures=true ;;
    --publish) publish=true ;;
    -h|--help) sed -n '1,/^[^#]/p' "${BASH_SOURCE[0]}" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
    *) echo "render: unknown argument $1" >&2; exit 2 ;;
  esac
  shift
done
if [[ $edition == journal && $publish == true ]]; then
  echo "render: give one of --journal and --publish" >&2
  exit 2
fi
# The internal entry, by which a publish renders each paper.
publishing=false
if [[ -n ${BIFROST_PUBLISH_RENDER:-} ]]; then
  if [[ $edition == journal || $publish == true ]]; then
    echo "render: BIFROST_PUBLISH_RENDER takes no option but --figures" >&2
    exit 2
  fi
  publishing=true
  # What a publish makes again of the paper's generated inputs, besides what is missing
  # or older than its notebook; --figures makes every one again.
  rebuild_older_than_source=true
  progress_subject=$(basename "$publication")
fi

# A publish, of the manual with every paper's PDF, is the manual's own (docs/publish.sh).
if [[ $publish == true ]]; then
  args=(publish)
  [[ $rebuild_figures == true ]] || args+=(reuse-notebooks)
  cd "$root"
  exec "${julia[@]}" --startup-file=no --project=docs docs/make.jl "${args[@]}"
fi

annotated=true
if [ "$edition" = journal ] ||
   grep -Eq '^[[:space:]]*\\def\\journaledition' "$paper/main.tex"; then
  annotated=false
fi
if [[ $publishing == true && $annotated == false ]]; then
  echo "render: $paper/main.tex switches on the journal edition; a publish renders the" \
       "annotated one" >&2
  exit 1
fi

make_inputs

# _build_manual ARG...: docs/make.jl ARG..., which writes docs/build for local files,
# whatever CI says.
_build_manual() {
  (cd "$root" &&
     "${julia[@]}" --project=docs -e 'using Pkg; Pkg.instantiate()' &&
     env -u CI "${julia[@]}" --project=docs docs/make.jl "$@")
}

# The manual the annotated edition links to: at a publish, the one docs/publish.sh has
# built into docs/build; otherwise a local build, with file-friendly URLs, which keeps the
# pages of unchanged notebooks unless --figures asks for every notebook again.
if [[ $annotated == true ]]; then
  link=$("${julia[@]}" --startup-file=no "$root/docs/manual-version.jl" link)
  resolve=(python3 "$tools/link-anchors.py" "$publication"
           --inventory "$root/docs/build/objects.inv" --html "$root/docs/build")
  [[ $link == draft ]] || resolve+=(--release-line "$link")
  check=()
  resolved=false
  if [[ $publishing == true ]]; then
    base=$site/$link/
    check=(--site "$root/docs/build")
  else
    base=$(python3 -c 'import pathlib, sys; print(pathlib.Path(sys.argv[1]).as_uri())' \
             "$root/docs/build")/
    phase "Checking the manual in docs/build" 2
    if [[ $rebuild_figures == true ]]; then
      reason="--figures renders every notebook again"
      step "it is to be built: $reason"
    else
      reason=$("${julia[@]}" --startup-file=no "$root/docs/manual-record.jl" stale)
      if [[ -n $reason ]]; then
        step "it is stale: $reason"
      else
        step "it is current: no file it is built from changed since its build"
      fi
    fi
    if [[ -n $reason ]]; then
      step "the marks are resolved after the build"
    elif output=$("${resolve[@]}" --base "$base" 2>&1); then
      resolved=true
      step "every mark resolves in it: $(_progress_short "${output##*$'\n'}")"
    else
      reason=$(printf '%s\n' "$output" | head -n 2 | sed 's/^ *//' | paste -sd ' ')
      step "it is stale: $reason"
    fi
    if [[ -n $reason ]]; then
      phase "Building the manual into docs/build" 1
      : > "$paper/docs-build.log"
      args=(reuse-notebooks)
      [[ $rebuild_figures == true ]] && args=()
      step_run "docs/make.jl${args[*]:+ ${args[*]}}" "$paper/docs-build.log" \
        _build_manual "${args[@]}"
    fi
  fi
  if [[ $resolved == false ]]; then
    phase "Resolving the marks" 1
    step_say "link-anchors.py" "${resolve[@]}" --base "$base"
  fi
fi

steps=1
declare -F paper_bibliography > /dev/null && steps=2
phase "Running LaTeX" "$steps"
if declare -F paper_bibliography > /dev/null; then
  step_say "writing the bibliography" paper_bibliography "$paper" "$root/src/utils/refs.bib"
fi
if [[ $annotated == false ]]; then
  compile "latexmk, the journal edition" "$paper" "$edition" "$build" "$tools"
  echo "rendered $build/main.pdf (journal edition)"
else
  compile "latexmk, the annotated edition" "$paper" "$edition" "$build" "$tools"
  phase "Checking the links" 1
  step_say "check-pdf-links.py" python3 "$tools/check-pdf-links.py" "$build/main.pdf" \
    "$paper/link-anchors.tex" "${check[@]}"
  echo "rendered $build/main.pdf (annotated edition, links into $base)"
fi
