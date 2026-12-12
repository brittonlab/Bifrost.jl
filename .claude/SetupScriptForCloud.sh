#!/bin/bash
# Bifrost.jl cloud environment setup — provisions the VM only.
#
# ==========================================================================
# THIS FILE IS A REFERENCE COPY. NOTHING IN THIS REPOSITORY EXECUTES IT.
#
# It is the authoritative source for the Setup Script that must be pasted,
# by hand, into the Claude cloud environment dialog:
#     claude.ai/code -> environment selector -> environment settings
#     -> "Setup script"
# Claude runs it once per environment, before Claude Code launches, then
# snapshots the filesystem and reuses that image for every later cloud
# session in that environment (rebuilt when the script or the allowed-domain
# list changes, or after roughly seven days).
#
# Editing this file changes NOTHING until a human copies it into that
# dialog. Whoever edits it is responsible for re-pasting it, and for
# starting a fresh session to confirm the new image builds.
# ==========================================================================
#
# Cached as a filesystem snapshot, so it installs only things that live
# OUTSIDE the repo clone: /root/.juliaup, /root/.julia, /root/.cache/uv, apt
# packages. Every session starts from a fresh clone, so anything written
# inside the repo (.venv, .git/hooks, Manifest.toml) is discarded — that work
# belongs in .claude/hooks/session-start.sh, which runs every session, cloud
# and local.
#
# Network access (same dialog -> Network access -> Custom, with "Also include
# default list of common package managers" checked):
#   *.julialang.org   Juliaup installer, Julia tarballs, the Pkg server
#   *.julialang.net   where the Pkg server actually serves the bytes
#   *.astral.sh       only needed if uv ever stops being pre-installed
#
# Both Julia domains are required, and the second one is easy to miss: a
# package or registry fetch goes
#   pkg.julialang.org -> <region>.pkg.julialang.org -> storage.julialang.net
# and a blocked final hop surfaces inside Julia as
#   ERROR: could not download https://pkg.julialang.org/registry/...
#   RequestError: HTTP/1.1 403 Forbidden (CONNECT tunnel failed)
# which reads like a Julia fault rather than an allowlist gap. The preflight
# probe below names the blocked host in the log instead.
#
# Environment variables (same dialog -> Environment variables):
#   JULIA_BIN=/usr/local/bin/julia
#   UV_PYTHON_DOWNLOADS=never
#   GITHUB_REPO_READ_TOKEN=<fine-grained PAT, see below>
#
# GITHUB_REPO_READ_TOKEN lets the dependency warm-up below track every
# Julia environment (Project.toml, test/Project.toml,
# test/human/Project.toml) and pyproject.toml as they evolve on
# origin/main, instead of instantiating a hand-copied, silently-drifting
# mirror of the dependency list. This repository is private, so
# raw.githubusercontent.com 404s without a credential -- an anonymous
# fetch is not an option here.
# Create the token at github.com -> Settings -> Developer settings ->
# Personal access tokens -> Fine-grained tokens:
#   Repository access: Only select repositories -> brittonlab/Bifrost.jl
#   Permissions: Contents -> Read-only (nothing else)
#   Expiration: short-lived, rotate it periodically
# Like any environment variable it is readable by anyone who uses the
# environment -- that is why its scope is pinned to read-only content on
# this one repo, and it is never printed or logged by this script. If you
# would rather not store a credential here at all, delete the "Fetch the
# live dependency spec" block below and the warm-up falls back to just the
# public Julia General registry; the SessionStart hook's own
# Pkg.instantiate() (which runs against the real, authenticated clone) is
# still the source of truth either way.
#
# Must never exit non-zero: a failing setup script stops the session
# starting, so every command is guarded and the script ends in `exit 0`.
set -uo pipefail
exec > >(tee -a /var/log/claude-setup.log) 2>&1
echo "=== bifrost setup start $(date -u +%FT%TZ) ==="

# Diagnostics. This log is part of the snapshot, so a later session can read
# /var/log/claude-setup.log to see what the setup environment actually looked
# like (whether the clone exists yet, which CLAUDE_* vars are exported).
echo "--- user=$(id -un) home=$HOME pwd=$(pwd)"
env | grep -E '^CLAUDE_' | sort || true
ls -la /home/user /workspace 2>/dev/null || true

# Preflight: name a blocked download host outright, so a missing allowlist
# entry is obvious in this log instead of surfacing later as a Julia error.
# curl reports 000 when the proxy refuses the CONNECT tunnel.
for h in install.julialang.org pkg.julialang.org storage.julialang.net; do
  code="$(curl -s -o /dev/null -w '%{http_code}' --max-time 20 "https://$h/" \
    || echo 000)"
  echo "--- reachability $h: $code"
  [ "$code" = "000" ] && echo \
    "!!! $h BLOCKED — add it to the environment's Allowed domains, or the" \
    "Julia package downloads below will fail with a 403 CONNECT error"
done

# --- OS packages, in the background so Julia downloads in parallel ---------
# poppler-utils gives pdftoppm (the Read tool renders PDF pages with it) and
# pdftotext.
#
# `apt-get update` and the install are deliberately decoupled (no `&&`):
# the base image ships unrelated third-party apt sources (e.g. an
# ondrej/php PPA for PHP 8.4) that can fail to fetch for reasons entirely
# outside this script's control (seen in practice: Launchpad answering 403
# "no longer signed"). `apt-get update` returns non-zero when *any*
# configured source fails, and `&&` would let that unrelated failure
# silently skip installing poppler-utils. `update` still refreshes every
# source that *did* succeed, so the install that follows still works.
(
  export DEBIAN_FRONTEND=noninteractive
  apt-get update -qq || true
  apt-get install -y --no-install-recommends poppler-utils || true
) &
APT_PID=$!

# --- Juliaup + Julia 1.12 --------------------------------------------------
export JULIAUP_DIR="${JULIAUP_DIR:-$HOME/.juliaup}"
export PATH="$JULIAUP_DIR/bin:$PATH"
if ! command -v juliaup >/dev/null 2>&1; then
  curl -fsSL https://install.julialang.org \
    | sh -s -- --yes --default-channel 1.12 --add-to-path no || true
fi
juliaup add 1.12 || true
juliaup default 1.12 || true

# /root/.bashrc returns early for non-interactive shells, so rc-file PATH
# edits never reach tool shells. Symlink into /usr/local/bin, which is always
# on PATH. The juliaup launcher resolves its own real path, so the symlink
# does not confuse channel selection.
for exe in julia juliaup; do
  [ -x "$JULIAUP_DIR/bin/$exe" ] \
    && ln -sf "$JULIAUP_DIR/bin/$exe" "/usr/local/bin/$exe"
done

# --- Python helpers (uv is pre-installed; the guard is just insurance) -----
# UV_PYTHON_DOWNLOADS=never: uv's managed CPython builds are GitHub release
# assets from a repository not attached to the session, so fetching one 403s.
# uv takes the interpreter version from .python-version, so that file must name
# a version the image ships (/usr/local/bin/python3 is CPython 3.13); otherwise
# uv sync fails and the SessionStart hook reports there is no .venv.
# pypolar (the T-COMPARE reference library) goes into the system Python
# unconditionally, so it is present even when the token-gated warm-up below
# is skipped. It is left unpinned here: pyproject.toml owns its version bound,
# and the project .venv that the tests use is synced from that.
export UV_PYTHON_DOWNLOADS=never
if ! command -v uv >/dev/null 2>&1; then
  curl -LsSf https://astral.sh/uv/install.sh | sh || true
  export PATH="$HOME/.local/bin:$PATH"
fi
command -v uv >/dev/null 2>&1 \
  && { uv pip install --system pymupdf pdfplumber pypolar || true; }

wait "$APT_PID" || true

# --- Warm the Julia General registry ---------------------------------------
# Unconditional and independent of everything below: the registry is public
# (github.com/JuliaRegistries/General, already on the default allowlist) and
# is the same for every Julia project, so there is no drift to track. This
# alone removes a real chunk of first-session latency even if the
# project-specific warm-up below is skipped entirely.
command -v julia >/dev/null 2>&1 \
  && { timeout 90 julia -e 'using Pkg; Pkg.Registry.add("General")' || true; }

# --- Warm the Julia depot and uv cache for Bifrost.jl's own dependencies ---
# Packages + precompile caches survive the snapshot; each environment is
# time-boxed so one slow precompile is truncated rather than blowing the
# whole image. Warms all three Julia environments (main, test, ext)
# plus the uv/Python environment (pyproject.toml).
#
# Prefer the real checkout if it happens to exist at setup time (setup
# scripts normally run before Claude Code clones the repo, so this is the
# exception, not the rule); otherwise fetch each file straight from
# origin/main via the GitHub Contents API, so the warm-up always tracks
# whatever main currently declares -- no hand-copied dependency list to
# fall out of sync. This is a private repo, so the fetch needs
# GITHUB_REPO_READ_TOKEN (see the header comment); if neither a real
# checkout nor the token is available, this whole block is skipped and only
# the registry above is warmed. Either way, files are only ever copied into
# a scratch directory below, never read back out of or written into the
# real checkout -- this warm-up cannot leave stray files in a developer's
# actual working tree.
SRC_DIR=""
for c in "${CLAUDE_PROJECT_DIR:-}" /home/user/*/ /workspace/*/; do
  [ -n "$c" ] && [ -f "${c%/}/Project.toml" ] && SRC_DIR="${c%/}" && break
done
WARM_DIR=/opt/bifrost-warm
if [ -z "$SRC_DIR" ] && [ -z "${GITHUB_REPO_READ_TOKEN:-}" ]; then
  WARM_DIR=""
fi
if [ -n "$WARM_DIR" ]; then
  mkdir -p "$WARM_DIR/test/benchmark" "$WARM_DIR/test/human" "$WARM_DIR/docs"
  REPO="brittonlab/Bifrost.jl"
  for path in Project.toml pyproject.toml test/Project.toml \
      test/benchmark/Project.toml test/human/Project.toml docs/Project.toml; do
    if [ -n "$SRC_DIR" ] && [ -f "$SRC_DIR/$path" ]; then
      cp "$SRC_DIR/$path" "$WARM_DIR/$path"
    elif [ -n "${GITHUB_REPO_READ_TOKEN:-}" ]; then
      curl -fsSL \
        -H "Authorization: Bearer $GITHUB_REPO_READ_TOKEN" \
        -H "Accept: application/vnd.github.raw" \
        "https://api.github.com/repos/$REPO/contents/$path?ref=main" \
        -o "$WARM_DIR/$path" || true
    fi
  done
  # A failed fetch leaves an empty/HTML error body rather than valid TOML.
  [ -s "$WARM_DIR/Project.toml" ] || WARM_DIR=""
fi
if [ -n "$WARM_DIR" ]; then
  # test/benchmark/, test/human/ and docs/ depend on Bifrost through a [sources] path
  # to the repository root, which in this scratch copy holds no source. Warming
  # these environments is only about caching their real third-party deps
  # (Pluto, Documenter, ...), so strip both `Bifrost = ` lines (the
  # [deps] entry and the [sources] path) from each scratch copy.
  for f in "$WARM_DIR/test/benchmark/Project.toml" "$WARM_DIR/test/human/Project.toml" \
      "$WARM_DIR/docs/Project.toml"; do
    [ -f "$f" ] && sed -i '/^Bifrost = /d' "$f"
  done
fi
if [ -n "$WARM_DIR" ] && command -v julia >/dev/null 2>&1; then
  # main and test first (cheap, and what the test suite actually needs);
  # docs and test/human last, since they are the most acceptable to sacrifice if
  # this is running long.
  for env in "$WARM_DIR" "$WARM_DIR/test" "$WARM_DIR/test/benchmark" \
      "$WARM_DIR/docs" "$WARM_DIR/test/human"; do
    [ -s "$env/Project.toml" ] || continue
    JULIA_PKG_PRECOMPILE_AUTO=0 timeout 180 \
      julia --project="$env" -e 'using Pkg; Pkg.instantiate()' || true
    timeout 240 \
      julia --project="$env" -e 'using Pkg; Pkg.precompile()' || true
  done
fi
if [ -n "$WARM_DIR" ] && command -v uv >/dev/null 2>&1 \
    && [ -s "$WARM_DIR/pyproject.toml" ]; then
  if [ -f "$WARM_DIR/uv.lock" ]; then
    # The real checkout's own lockfile: sync it exactly.
    (cd "$WARM_DIR" && timeout 90 uv sync --frozen || true)
  else
    # Fetched pyproject.toml alone, with no source tree behind it and no
    # lock: --no-install-project resolves and caches the declared
    # dependencies (including the dev group) without trying to build
    # Bifrost's own (absent, here) Python package.
    (cd "$WARM_DIR" && timeout 90 uv sync --no-install-project || true)
  fi
fi

echo "--- versions:"
julia --version || true
command -v uv >/dev/null 2>&1 && uv --version || echo "uv: not installed"
pdftoppm -v 2>&1 | head -1 || true
echo "=== bifrost setup done $(date -u +%FT%TZ) ==="
exit 0
