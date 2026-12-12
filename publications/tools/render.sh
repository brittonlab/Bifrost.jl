# Render a paper under publications/ with LuaLaTeX (latexmk) to paper/build/main.pdf.
#
# Usage: paper/tools/render.sh [--journal] [--rebuild] [--publish]
#
# --rebuild may accompany either of the others; --publish takes no --journal.
#
#   (no option)   everything local. Refreshes stale figures and tables, builds the
#                 manual into docs/build if it is stale
#                 (docs/make.jl), and always builds the PDF from main.tex
#                 as it stands: the annotated edition, linked to the manual in docs/build
#                 by file:// URLs, unless the journal switch in main.tex is on. The manual
#                 is stale when docs/manual-record.jl says so, or a mark of the paper does
#                 not resolve in it; the render says which. A paper's own text is not an
#                 input of the manual, so after an edit of the text the manual's page of
#                 the paper may lag.
#   --journal     the journal edition, whatever the switch says: the same main.tex with
#                 the links off. Builds no manual.
#   --rebuild     rebuilds every generated input, and builds the manual with every
#                 notebook rendered again. --figures has the same effect.
#   --publish     publishes the manual with the annotated PDF of every paper
#                 (docs/make.jl publish, which runs docs/publish.sh). The
#                 manual is built as it is served, keeping the pages of unchanged
#                 notebooks and their products. Each PDF links to the manual at the path of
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
# option or --rebuild, the manual has already run the requested notebooks. Only
# conversion and the PDF build remain for a paper whose products are current.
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
    --figures|--rebuild) rebuild_figures=true; rebuild_conversions=true ;;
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
    echo "render: BIFROST_PUBLISH_RENDER takes no option but --rebuild" >&2
    exit 2
  fi
  publishing=true
  rebuild_figures=false
  progress_subject=$(basename "$publication")
fi

# A publish, of the manual with every paper's PDF, is the manual's own (docs/publish.sh).
if [[ $publish == true ]]; then
  args=(publish)
  [[ $rebuild_figures == false ]] || args+=(--rebuild)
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

inputs_ready=false

# _build_manual ARG...: docs/make.jl ARG..., which writes docs/build for local files,
# whatever CI says.
_build_manual() {
  (cd "$root" &&
     "${julia[@]}" --project=docs -e 'using Pkg; Pkg.instantiate()' &&
     env -u CI "${julia[@]}" --project=docs docs/make.jl "$@")
}

# The manual the annotated edition links to: at a publish, the one docs/publish.sh has
# built into docs/build; otherwise a local build, with file-friendly URLs, which keeps the
# pages of unchanged notebooks unless --rebuild asks for every notebook again.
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
      reason="--rebuild renders every notebook again"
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
    else
      # A generated table can contain marks. Resolve against the current table.
      make_inputs
      inputs_ready=true
      if output=$("${resolve[@]}" --base "$base" 2>&1); then
        resolved=true
        step "every mark resolves in it: $(_progress_short "${output##*$'\n'}")"
      else
        reason=$(printf '%s\n' "$output" | head -n 2 | sed 's/^ *//' | paste -sd ' ')
        step "it is stale: $reason"
      fi
    fi
    if [[ -n $reason ]]; then
      phase "Building the manual into docs/build" 1
      : > "$paper/docs-build.log"
      args=()
      [[ $rebuild_figures == false ]] || args+=(--rebuild)
      step_build "docs/make.jl${args[*]:+ ${args[*]}}" "$paper/docs-build.log" \
        _build_manual "${args[@]}"
      inputs_ready=false
      rebuild_figures=false
    fi
  fi
  if [[ $inputs_ready == false ]]; then
    make_inputs
  fi
  if [[ $resolved == false ]]; then
    phase "Resolving the marks" 1
    step_say "link-anchors.py" "${resolve[@]}" --base "$base"
  fi
else
  make_inputs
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
