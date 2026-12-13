source "$(dirname "${BASH_SOURCE[0]}")/render-steps.sh"
site=https://brittonlab.github.io/Bifrost.jl-docs
edition=as-is
fast=false

while [ $# -gt 0 ]; do
  case "$1" in
    --journal) edition=journal ;;
    --fast) fast=true ;;
    --figures|--rebuild) rebuild_figures=true; rebuild_conversions=true ;;
    -h|--help)
      cat <<USAGE
Usage: ${paper#"$root"/}/tools/render.sh [--journal] [--fast | --rebuild]

Run from the repository root. The PDF is written to ${paper#"$root"/}/build/main.pdf.
By default the PDF links to the local manual in docs/build.

  --fast      Preview LaTeX equations with existing figures and tables. Build the
              bibliography and PDF only. Skip figure generation and link checks,
              leave docs/ untouched, and omit the links into the manual.
  --journal   Build the journal edition without links or a manual.
  --rebuild   Recompute figures and tables. For the annotated edition, also
              rerun the manual's notebooks and examples.
USAGE
      exit 0
      ;;
    *) echo "render: unknown argument $1" >&2; exit 2 ;;
  esac
  shift
done

# docs/publish.sh has already built the manual and run the requested notebooks.
# Render and check a PDF with site URLs against that build.
site_links=false
if [[ -n ${BIFROST_PUBLISH_RENDER:-} ]]; then
  if [[ $edition == journal || $fast == true ]]; then
    echo "render: BIFROST_PUBLISH_RENDER takes no option but --rebuild" >&2
    exit 2
  fi
  site_links=true
  rebuild_figures=false
  progress_subject=$(basename "$publication")
fi

if [[ $fast == true ]]; then
  if [[ $rebuild_figures == true ]]; then
    echo "render: --fast and --rebuild cannot be combined" >&2
    exit 2
  fi
  edition=journal
fi

annotated=true
if [ "$edition" = journal ] ||
   grep -Eq '^[[:space:]]*\\def\\journaledition' "$paper/main.tex"; then
  annotated=false
fi
if [[ $site_links == true && $annotated == false ]]; then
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
  if [[ $site_links == true ]]; then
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
elif [[ $fast == false ]]; then
  make_inputs
fi

steps=1
declare -F paper_bibliography > /dev/null && steps=2
phase "Running LaTeX" "$steps"
if declare -F paper_bibliography > /dev/null; then
  step_say "writing the bibliography" paper_bibliography "$paper" "$root/src/utils/refs.bib"
fi
if [[ $annotated == false ]]; then
  label="journal edition"
  [[ $fast == false ]] || label="fast equation preview"
  compile "latexmk, $label" "$paper" "$edition" "$build" "$tools"
  echo "rendered $build/main.pdf ($label)"
else
  compile "latexmk, the annotated edition" "$paper" "$edition" "$build" "$tools"
  phase "Checking the links" 1
  step_say "check-pdf-links.py" python3 "$tools/check-pdf-links.py" "$build/main.pdf" \
    "$paper/link-anchors.tex" "${check[@]}"
  echo "rendered $build/main.pdf (annotated edition, links into $base)"
fi
