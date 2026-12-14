#!/usr/bin/env bash
# Set up the GitHub settings of a repository that becomes public, as the owner, with an
# admin login in gh. Idempotent: a setting or ruleset already right is not written.
#
# Usage: tools/setup-public-repo.sh <owner/repo> [--flip]
# Exit 0 every setting read back as intended, 1 refused, stopped or a setting that did
# not take, 2 usage error.
#
# It stops before any write unless the login is an admin of the repository, the
# repository's hash algorithm is SHA-1, and each user the settings name as an actor has
# the id they give. Then it writes the settings of
# tools/public-repo-settings.json and creates or updates, by name, the rulesets of
# tools/rulesets/, reads each back and prints it, and names the Settings page of any that
# did not take. Any API error stops it, with the request and the response.
#
# Without --flip the repository must be private: forking stays off, every action may run,
# and the push ruleset refuses a PDF and a file over 1 MB. --flip is for the repository
# once it is public: forking is allowed, actions run only if GitHub owns them or the
# settings allow them, pinned to a full SHA, the push ruleset is deleted, secret scanning,
# push protection and private vulnerability reporting are turned on, and fork pull
# requests of first-time contributors wait for approval to run workflows.
set -euo pipefail
exec python3 -I "$(dirname "$0")/public-repo.py" setup "$@"
