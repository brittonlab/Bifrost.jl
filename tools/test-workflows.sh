#!/usr/bin/env bash
# T-GUARDRAIL: the workflows in .github/workflows pin every action to a full commit SHA
# with its version tag in a trailing comment, declare the token's permissions at the top
# level, keep the job `tests` in CI.yml, the check a ruleset requires, depending on every
# other job of that workflow and checking each one's result, set
# BIFROST_TEST_CHECKOUT=required on the job `test` of CI.yml, and run every check step of
# ai-mentions.yml once the detector passes its test, whether or not an earlier check
# failed. Each rule is then broken in a copy, one at a time, and must fire.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

action='[A-Za-z0-9_.-]+/[A-Za-z0-9_./-]+'
sha='[0-9a-f]{40}'
tag='v[0-9][0-9.]*'
pinned="$action@$sha # $tag"
# shellcheck disable=SC2016
check_guard='${{ !cancelled() && steps.detector.outcome == '"'success'"' }}'

# check <dir>: print each violation in the workflows of <dir>; exit 1 if there is any.
check() {
    local dir=$1 f line count=0 jobs needs job
    for f in "$dir"/*.yml; do
        while IFS= read -r line; do
            if ! printf '%s\n' "$line" | grep -qE "^ *(- )?uses: $pinned\$"; then
                echo "${f##*/}: not pinned to a SHA with its tag: $line"
                count=$((count + 1))
            fi
        done < <(grep -E '^ *(- )?uses:' "$f" || true)
        if ! grep -qE '^permissions:' "$f"; then
            echo "${f##*/}: no top-level permissions"
            count=$((count + 1))
        fi
    done
    local triggers
    triggers=$(sed -n '/^on:$/,/^$/p' "$dir/benchmark-steps.yml")
    if [[ $triggers != $'on:\n  workflow_dispatch:\n  push:\n    tags: ["**"]' ]]; then
        echo "benchmark-steps.yml: the benchmark must run only on tags or manual dispatch"
        count=$((count + 1))
    fi
    f=$dir/CI.yml
    # The job ids, at two spaces' indent under `jobs:`.
    jobs=$(sed -n '/^jobs:/,$p' "$f" | sed -n 's/^  \([A-Za-z0-9_-]*\):$/\1/p')
    if ! printf '%s\n' "$jobs" | grep -qx tests ||
        ! sed -n '/^  tests:$/,/^  [A-Za-z0-9_-]*:$/p' "$f" | grep -qx '    name: tests'
    then
        echo "CI.yml: no job tests named tests"
        count=$((count + 1))
    else
        needs=$(sed -n '/^  tests:$/,/^  [A-Za-z0-9_-]*:$/p' "$f" |
            sed -n 's/^    needs: *//p' | tr -d '[] ' | tr ',' '\n')
        for job in $jobs; do
            [ "$job" = tests ] && continue
            if ! printf '%s\n' "$needs" | grep -qx "$job"; then
                echo "CI.yml: job tests does not need job $job"
                count=$((count + 1))
            fi
            if ! sed -n '/^  tests:$/,$p' "$f" |
                grep -qxF "          RESULT: \${{ needs.$job.result }}"
            then
                echo "CI.yml: job tests does not check the result of job $job"
                count=$((count + 1))
            fi
        done
        if ! grep -qF 'if: ${{ always() }}' <(sed -n '/^  tests:$/,$p' "$f") ||
            ! grep -qF 'run: test "$RESULT" = success' <(sed -n '/^  tests:$/,$p' "$f")
        then
            echo "CI.yml: job tests does not run always and require success"
            count=$((count + 1))
        fi
    fi
    if ! sed -n '/^  test:$/,/^  [A-Za-z0-9_-]*:$/p' "$f" |
        grep -qx '      BIFROST_TEST_CHECKOUT: required'
    then
        echo "CI.yml: job test does not require the checkout's tests"
        count=$((count + 1))
    fi
    f=$dir/ai-mentions.yml
    if ! grep -qx '      - name: Test the detector' "$f" ||
        ! sed -n '/^      - name: Test the detector$/,/^      - /p' "$f" |
        grep -qx '        id: detector'
    then
        echo "ai-mentions.yml: the step Test the detector has no id detector"
        count=$((count + 1))
    fi
    # Each step named Check..., and whether it carries the guard, as "<0|1> <name>".
    while read -r guarded name; do
        if [ "$guarded" -eq 0 ]; then
            echo "ai-mentions.yml: step $name stops after a failed check"
            count=$((count + 1))
        fi
    done < <(awk -v guard="        if: $check_guard" '
        function flush() { if (name != "") print seen, name; name = "" }
        /^      - / { flush(); seen = 0 }
        /^      - name: Check / { name = substr($0, 15) }
        $0 == guard { seen = 1 }
        END { flush() }' "$f")
    if ! grep -q '^      - name: Check ' "$f"; then
        echo "ai-mentions.yml: no check step"
        count=$((count + 1))
    fi
    [ "$count" -eq 0 ]
}

passed=0
failed=0

# expect <name> <exit code> <needle> <dir>
expect() {
    local name=$1 code=$2 needle=$3 dir=$4 out got=0
    out=$(check "$dir" 2>&1) || got=$?
    if [ "$got" -eq "$code" ] &&
        { [ -z "$needle" ] || printf '%s' "$out" | grep -qF -- "$needle"; }; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        echo "FAIL $name: expected exit $code with '$needle', got exit $got:" >&2
        printf '%s\n' "$out" | sed 's/^/  | /' >&2
    fi
}

# plant <name> <sed script> <file>: a copy of the workflows with <file> edited.
plant() {
    rm -rf "$work/$1"
    cp -r "$root/.github/workflows" "$work/$1"
    sed -i -e "$2" "$work/$1/$3"
}

expect "the workflows as they are" 0 "" "$root/.github/workflows"

plant benchmark '/^on:$/a\  pull_request:' benchmark-steps.yml
expect "benchmark runs on a PR" 1 "only on tags or manual dispatch" "$work/benchmark"

plant tag 's|actions/checkout@[0-9a-f]*|actions/checkout@v4|' guards.yml
expect "an action at a tag" 1 "guards.yml: not pinned" "$work/tag"
plant short 's|\(astral-sh/setup-uv@[0-9a-f]\{12\}\)[0-9a-f]*|\1|' CI.yml
expect "an action at a short SHA" 1 "CI.yml: not pinned" "$work/short"
plant comment 's|\(setup-julia@[0-9a-f]*\) # v.*|\1|' CI-extensions.yml
expect "a SHA with no tag" 1 "CI-extensions.yml: not pinned" "$work/comment"
plant perms '/^permissions:/,/^$/d' notebook-guard.yml
expect "no top-level permissions" 1 "notebook-guard.yml: no top-level permissions" \
    "$work/perms"
plant rename 's/^    name: tests$/    name: all tests/' CI.yml
expect "the job tests renamed" 1 "CI.yml: no job tests named tests" "$work/rename"
plant extra 's/^  tests:$/  lint:\n    runs-on: ubuntu-latest\n  tests:/' CI.yml
expect "a job tests does not need" 1 "CI.yml: job tests does not need job lint" \
    "$work/extra"
plant unchecked '/needs.installed.result/d' CI.yml
expect "a job whose result tests ignores" 1 \
    "CI.yml: job tests does not check the result of job installed" "$work/unchecked"
plant always 's/if: ${{ always() }}/if: ${{ success() }}/' CI.yml
expect "tests skipped when a job fails" 1 "does not run always and require success" \
    "$work/always"

plant checkout '/^      BIFROST_TEST_CHECKOUT: required$/d' CI.yml
expect "the checkout's tests not required" 1 \
    "CI.yml: job test does not require the checkout's tests" "$work/checkout"

plant unguarded '/^      - name: Check what/{n;d}' ai-mentions.yml
expect "a check step that stops after a failed one" 1 \
    "ai-mentions.yml: step Check what the pull request's commits introduce stops" \
    "$work/unguarded"
plant success 's/if: ${{ !cancelled() \&\&/if: ${{ success() \&\&/' ai-mentions.yml
expect "check steps that stop after a failed one" 1 \
    "ai-mentions.yml: step Check the tree the pull request would merge stops" \
    "$work/success"
plant noid '/^        id: detector$/d' ai-mentions.yml
expect "the detector step without its id" 1 "has no id detector" "$work/noid"

echo "test-workflows: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
