#!/usr/bin/env bash
# Render this paper to paper/build/main.pdf. publications/tools/render.sh does the work,
# with the steps of this paper in hooks.sh beside this file; `paper/tools/render.sh
# --help` lists its options.
set -euo pipefail
paper=$(cd "$(dirname "$0")/.." && pwd)
source "$paper/../../tools/render.sh"
