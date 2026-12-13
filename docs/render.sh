#!/usr/bin/env bash
set -euo pipefail

args=()
for arg in "$@"; do
  case "$arg" in
    --publish) args+=(publish) ;;
    --reuse-notebooks) args+=(reuse-notebooks) ;;
    --rebuild) args+=(--rebuild) ;;
    -h|--help)
      cat <<'USAGE'
Usage: docs/render.sh [--publish] [--rebuild | --reuse-notebooks]
       docs/render.sh --help

Run from the repository root. A local build prints the full path to the manual
root on its last line. Open index.html in that directory.

  --publish          Build and publish the manual and every paper's annotated PDF.
  --rebuild          Rerun all notebooks and examples.
  --reuse-notebooks  Reuse unchanged notebooks and examples (the default).
  -h, --help         Show this help and exit.
USAGE
      exit 0
      ;;
    *)
      echo "docs/render.sh: unknown option '$arg'. Run docs/render.sh --help." >&2
      exit 2
      ;;
  esac
done

cd "$(dirname "${BASH_SOURCE[0]}")/.."
exec "${JULIA_BIN:-julia}" --startup-file=no --project=docs docs/make.jl "${args[@]}"
