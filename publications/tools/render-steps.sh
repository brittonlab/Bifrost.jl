# The steps that render.sh and journal-compare.sh, beside this file, share. Each sets
# `paper`, the paper/ folder of a paper under publications/, and sources this file, which
# sources paper/tools/hooks.sh, where the paper defines what is its own:
#
#   paper_inputs                 makes the generated inputs, before the marks resolve,
#                                each a call of one of two helpers, which the render
#                                counts to number its steps:
#                                `render_notebook NAME PRODUCT...` runs the notebook
#                                figures/NAME.jl when a product, relative to paper/, is
#                                missing or older than it, or rebuild_figures is true.
#                                A product older than Bifrost's source is counted, or,
#                                with rebuild_older_than_source true, made again;
#                                `build_figures` runs build-figures.sh on paper/figures
#                                when a figure there is older than its TikZ or SVG source,
#                                or rebuild_figures is true
#   paper_bibliography DIR REG   optional; writes DIR/references.bib from REG, the
#                                citation registry refs.bib of the revision rendered
#   extra_texinputs              optional; folders TeX also searches, separated by ":"
#
# Each step reports itself through render-progress.sh; what the tools print goes to
# paper/build/inputs.log and the logs the steps name. LaTeX runs in paper/, with this
# folder, extra_texinputs and the paper's folder in TEXINPUTS. Needs TeX Live 2024 or
# later, Python 3.11 or later, and poppler's pdfinfo.

tools=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
: "${paper:?set paper, the paper/ folder of the paper to render}"
publication=$(dirname "$paper")
root=$(git -C "$paper" rev-parse --show-toplevel)
build="$paper/build"
inputs_log="$build/inputs.log"
# No figure opens a window, whatever the shell sets.
julia=(env -u DISPLAY -u WAYLAND_DISPLAY "${JULIA_BIN:-julia}")
rebuild_figures=false
rebuild_older_than_source=false
source "$tools/render-progress.sh"
# A step names a file of the paper from the paper's folder, and docs/build from the root.
progress_prefixes=("file://$root/" "$publication/" "$root/")
source "$paper/tools/hooks.sh"

# The newest file of Bifrost's source, src/ and ext/, once render_notebook has looked;
# and the number of generated inputs older than it that the render left as they were.
source_newest=
older_than_source=0

# render_notebook NAME PRODUCT...: run figures/NAME.jl when a product is stale.
render_notebook() {
  local name=$1 product file
  local source="$publication/figures/$name.jl"
  shift
  if [[ $rebuild_figures == false ]]; then
    local rebuild=false
    for product in "$@"; do
      if [[ ! -s "$paper/$product" || "$source" -nt "$paper/$product" ]]; then
        rebuild=true
      fi
    done
    if [[ $rebuild == false ]]; then
      if [[ -z $source_newest ]]; then
        while IFS= read -r -d '' file; do
          if [[ -z $source_newest || "$root/$file" -nt $source_newest ]]; then
            source_newest=$root/$file
          fi
        done < <(git -C "$root" ls-files -z -- src ext)
      fi
      local older=0
      for product in "$@"; do
        if [[ $source_newest -nt "$paper/$product" ]]; then
          older=$((older + 1))
        fi
      done
      if [[ $older -eq 0 || $rebuild_older_than_source == false ]]; then
        older_than_source=$((older_than_source + older))
        step "$name.jl is up to date"
        return 0
      fi
    fi
  fi
  step_run "building $name.jl" "$inputs_log" "${julia[@]}" -t 1 "$source"
}

# build_figures: convert the figures of paper/figures when one is stale.
build_figures() {
  local figures="$paper/figures" convert=$rebuild_figures file
  for file in "$figures"/*.tikz; do
    [[ -e $file ]] || continue
    [[ -s ${file%.tikz}.svg && ! $file -nt ${file%.tikz}.svg ]] || convert=true
  done
  for file in "$figures"/*.svg; do
    [[ -e $file && ! -f ${file%.svg}.tikz ]] || continue
    [[ -s ${file%.svg}.pdf && ! $file -nt ${file%.svg}.pdf ]] || convert=true
  done
  if [[ $convert == true ]]; then
    step_run "converting the figures" "$inputs_log" \
      "$tools/build-figures.sh" "$figures"
  else
    step "the figures are converted"
  fi
}

# make_inputs: set up the paper's environment and make its generated inputs.
make_inputs() {
  local steps=0
  if declare -F paper_inputs > /dev/null; then
    steps=$(declare -f paper_inputs |
              grep -cE '^[[:space:]]*(render_notebook|build_figures)([[:space:];]|$)')
  fi
  mkdir -p "$build"
  : > "$inputs_log"
  phase "Making the generated inputs" $((steps + 1))
  step_run "setting up the environment" "$inputs_log" "${julia[@]}" \
    --startup-file=no --project="$publication" -e 'using Pkg; Pkg.instantiate()'
  if declare -F paper_inputs > /dev/null; then
    paper_inputs
  fi
  if [[ $older_than_source -eq 1 ]]; then
    echo "1 generated input is older than Bifrost's source; render.sh --figures" \
         "rebuilds it"
  elif [[ $older_than_source -gt 1 ]]; then
    echo "$older_than_source generated inputs are older than Bifrost's source;" \
         "render.sh --figures rebuilds them"
  fi
}

# compile TEXT <folder holding main.tex> <as-is|journal> <output folder> <link-marks
# folder>: a step that runs LaTeX, its log <output folder>/render.log. Figure paths start
# at the publication folder. latexmk does not track changes to -usepretex, and both
# editions write main.pdf, so it always runs (-g).
compile() {
  local text=$1
  shift
  mkdir -p "$3"
  : > "$3/render.log"
  progress_log=all step_run "$text" "$3/render.log" _latexmk "$@"
}

_latexmk() {
  local pretex= inputs=".:$4:${extra_texinputs:+$extra_texinputs:}..:"
  [ "$2" = journal ] && pretex='\def\journaledition{}'
  (cd "$1" && TEXINPUTS="$inputs" BSTINPUTS="$inputs" \
     latexmk -g -lualatex -interaction=nonstopmode -halt-on-error -file-line-error \
       -outdir="$3" -usepretex="$pretex" main.tex)
}
