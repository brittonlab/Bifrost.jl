# List each notebook with the products its paper needs, one tab-separated row each.
set -euo pipefail
paper=$1/paper
source "$paper/tools/hooks.sh"
render_notebook() {
  local IFS=$'\t'
  printf '%s\n' "$*"
}
build_figures() { :; }
if declare -F paper_inputs > /dev/null; then
  paper_inputs
fi
