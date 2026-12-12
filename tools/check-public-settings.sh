#!/usr/bin/env bash
# Check, read-only, the GitHub settings of a repository that becomes public: print each
# with its value, and every mismatch with the Settings page that fixes it.
#
# Usage: tools/check-public-settings.sh <owner/repo> [--flip]
# Exit 0 every setting as intended, 1 a mismatch or a setting that could not be read,
# 2 usage error.
#
# It checks what tools/setup-public-repo.sh sets, from the same
# tools/public-repo-settings.json and tools/rulesets/, and what the setup leaves to the
# owner: the repository's visibility and hash algorithm, the organization's plan and base
# permission, and that only the writers the settings name may write. Without --flip the
# repository must be private, with the push ruleset; with it, public, without.
set -euo pipefail
exec python3 -I "$(dirname "$0")/public-repo.py" check "$@"
