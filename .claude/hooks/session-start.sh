#!/bin/bash
# SessionStart hook: repo-local setup, run on every session, cloud and local.
#
# Prepares the checkout itself — the Julia project environment, the uv virtual
# environment, and the Git hooks —
# all of which live inside the clone and so have to be redone each session.
# The toolchain underneath (Juliaup + Julia 1.12, uv, poppler-utils) is
# provisioned once per cloud VM image by .claude/SetupScriptForCloud.sh;
# locally it comes from README.md "Installation".
#
# Every step is idempotent and cheap once provisioned, so the hook is not
# gated on CLAUDE_CODE_REMOTE: local and cloud sessions run the same path.
#
# In a cloud session the Julia downloads need the environment's network
# allowlist to include both *.julialang.org and *.julialang.net (the Pkg
# server redirects to storage.julialang.net for the actual bytes). See
# .claude/SetupScriptForCloud.sh, which documents the full network and
# environment-variable configuration.
#
# Nothing here is allowed to abort the session: no `set -e`, every command
# guarded, `exit 0` at the end.
set -uo pipefail

PROJECT_DIR="${CLAUDE_PROJECT_DIR:-$(pwd)}"
cd "$PROJECT_DIR" || exit 0

# ----------------------------------------------------------------------
# 1. Publish the toolchain to the rest of the session.
#    CLAUDE_ENV_FILE is applied to every tool shell, including
#    non-interactive ones where ~/.bashrc returns early at its
#    `[ -z "$PS1" ] && return` guard and so never reaches a PATH block.
#    AGENTS.md tells agents to invoke Julia as `$JULIA_BIN`; in a cloud
#    session the environment also sets it, and this keeps local sessions
#    equivalent.
# ----------------------------------------------------------------------
export PATH="$HOME/.juliaup/bin:$HOME/.local/bin:$PATH"
JULIA_BIN="$(command -v julia || echo "$HOME/.juliaup/bin/julia")"

if [ -n "${CLAUDE_ENV_FILE:-}" ]; then
  echo "export PATH=\"\$HOME/.juliaup/bin:\$HOME/.local/bin:\$PATH\"" \
    >> "$CLAUDE_ENV_FILE"
  echo "export JULIA_BIN=\"$JULIA_BIN\"" >> "$CLAUDE_ENV_FILE"
fi

# ----------------------------------------------------------------------
# 2. Instantiate the Julia project and its test environment. Both belong to
#    the root workspace and share its one Manifest.toml. Manifest.toml is
#    gitignored, so a cloud session never has one and resolves from scratch;
#    a local one is the developer's and is left alone unless it is the thing
#    that is broken. A manifest whose project_hash has drifted from
#    Project.toml fails with "failed to find source of parent package", so on
#    failure drop it and resolve once more before giving up.
# ----------------------------------------------------------------------
if [ -x "$JULIA_BIN" ] || command -v julia >/dev/null 2>&1; then
  for env in "$PROJECT_DIR" "$PROJECT_DIR/test"; do
    if ! "$JULIA_BIN" --project="$env" -e 'using Pkg; Pkg.instantiate()'; then
      rm -f "$PROJECT_DIR/Manifest.toml"
      "$JULIA_BIN" --project="$env" -e 'using Pkg; Pkg.instantiate()' || true
    fi
  done
fi

# ----------------------------------------------------------------------
# 3. Python side: the juliacall wrapper and the cross-library comparison
#    tests (test_compare_pypolar.jl points JULIA_PYTHONCALL_EXE at .venv).
#    UV_PYTHON_DOWNLOADS=never keeps uv from fetching a managed CPython,
#    which in a cloud session is a GitHub release asset the proxy blocks.
#    A failure here is reported on stdout, which Claude Code adds to the
#    session's context; stderr from a SessionStart hook is not shown to the
#    agent, so a failure written only there goes unnoticed.
# ----------------------------------------------------------------------
if command -v uv >/dev/null 2>&1; then
  if uv_sync_log="$(UV_PYTHON_DOWNLOADS="${UV_PYTHON_DOWNLOADS:-never}" \
      uv sync 2>&1)"; then
    printf '%s\n' "$uv_sync_log" >&2

    # Install the commit checks and the commit-message hook.
    # The pre-commit framework owns .git/hooks/, which is why this repo never
    # sets core.hooksPath. uv sync above provisions pre-commit in the venv.
    # A clone-local core.hooksPath makes git ignore .git/hooks/, so the
    # hooks never run; say so rather than swallow it.
    if hooks_path="$(git config --get core.hooksPath)"; then
      echo "session-start: core.hooksPath=$hooks_path disables the pre-commit" \
        "hooks; run: git config --unset core.hooksPath" >&2
    fi
    if ! uv run --frozen pre-commit install --install-hooks \
        -t pre-commit -t commit-msg -t pre-push >&2; then
      echo "session-start: WARNING: pre-commit install failed (output above" \
        "on stderr). No git hooks are installed: local commits skip the" \
        "hooks' checks; only CI runs them."
    fi
  else
    echo "session-start: WARNING: uv sync failed, so there is no project .venv."
    printf '%s\n' "$uv_sync_log" | tail -n 5 | sed 's/^/  | /'
    echo "  Consequences: test/test_compare_pypolar.jl errors (pypolar" \
      "interpreter not found); pre-commit is not installed, so local commits" \
      "skip the hooks' checks; only CI runs them."
  fi
fi

# ----------------------------------------------------------------------
# 4. A shallow clone hides the roots of its history, so the provenance
#    check (tools/check-provenance.sh) refuses to run in one.
# ----------------------------------------------------------------------
if [ "$(git rev-parse --is-shallow-repository 2>/dev/null)" = true ]; then
  if ! git fetch --unshallow >&2; then
    echo "session-start: WARNING: git fetch --unshallow failed; the clone stays" \
      "shallow, and the pre-push provenance check refuses every push until it" \
      "is unshallowed."
  fi
fi

exit 0
