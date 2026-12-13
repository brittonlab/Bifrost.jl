#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."
exec "${JULIA_BIN:-julia}" --startup-file=no --project=docs docs/make.jl "$@"
