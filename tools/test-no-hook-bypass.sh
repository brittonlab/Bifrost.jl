#!/usr/bin/env bash
# T-GUARDRAIL: the session hook .claude/hooks/no-hook-bypass.py refuses, with exit 2 and a
# reason on stderr, every form of command below that skips the git hooks, wherever it
# sits in a compound command; lets each near miss through with exit 0; and refuses a tool
# call it cannot read, and a command whose check raises. Each sample is fed as the JSON of
# a Bash tool call.
set -euo pipefail

hook="$(cd "$(dirname "$0")/.." && pwd)/.claude/hooks/no-hook-bypass.py"

passed=0
failed=0

# run <stdin>: the hook's exit code and stderr, in $got and $err.
run() {
    got=0
    err=$(printf '%s' "$1" | python3 "$hook" 2>&1 >/dev/null) || got=$?
}

# call <command>: the JSON of a Bash tool call running <command>.
call() {
    python3 -c 'import json, sys
print(json.dumps({"tool_name": "Bash", "tool_input": {"command": sys.argv[1]}}))' "$1"
}

# expect <exit code> <command>
expect() {
    local ok=1
    run "$(call "$2")"
    [ "$got" -eq "$1" ] || ok=0
    if [ "$1" -eq 2 ]; then
        case "$err" in *"no-hook-bypass: refused: "*"never skipped"*) ;; *) ok=0 ;; esac
    fi
    if [ "$ok" -eq 1 ]; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        printf 'FAIL expected exit %s, got %s: %s\n' "$1" "$got" "$2" >&2
        printf '%s\n' "$err" | sed 's/^/  | /' >&2
    fi
}

nl='
'
while IFS= read -r command; do
    expect 2 "${command//\\n/$nl}"
done <<'EOF'
git commit --no-verify -m x
git commit -n -m x
git commit -nm x
git commit -anm x
git commit -m x -n
git commit --no-veri -m x
git commit -am x -- file --no-verify-not-a-path && git commit -n
cd /repo && git commit -n -m x
git status; git commit -n
(git commit -n)
{ git commit -n; }
echo hi | git commit -n -F -
env FOO=1 git commit --no-verify
/usr/bin/git -C . commit -n
git -c user.name=x --no-pager commit -n
git-commit -n
xargs git commit -n
git push --no-verify
git push origin HEAD --no-verify
git merge --no-verify main
git am --no-verify x.patch
git cherry-pick --no-verify abc
git revert --no-verify abc
git rebase --no-verify main
git pull --no-verify
git -c core.hooksPath=/dev/null commit -m x
git config core.hooksPath /dev/null
git config --local core.hookspath x
git config set core.hooksPath x
GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=core.hooksPath GIT_CONFIG_VALUE_0=x git commit
export GIT_CONFIG_COUNT=1
GIT_CONFIG_GLOBAL=/tmp/g git commit -m x
git --config-env=core.hooksPath=H commit -m x
git --config-env core.hooksPath=H commit -m x
printf '[core]\n\thooksPath = /dev/null\n' >> .git/config
git -c alias.ci='commit -n' ci -m x
git -c include.path=/tmp/x commit -m x
git config alias.ci 'commit --no-verify'
SKIP=ai-mentions-staged git commit -m x
env SKIP=pdf-guard git commit -m x
export SKIP=pdf-guard
PRE_COMMIT_ALLOW_NO_CONFIG=1 git commit -m x
pre-commit uninstall
uv run pre-commit uninstall -t pre-push
.venv/bin/pre-commit uninstall
python3 -m pre_commit uninstall
rm .git/hooks/pre-commit
rm -rf .git/hooks
chmod -x .git/hooks/commit-msg
mv .git/hooks/pre-push /tmp/x
echo exit 0 > .git/hooks/pre-commit
cat /dev/null >| .git/hooks/pre-commit
cp /bin/true .git/hooks/pre-push
ln -sf /bin/true .git/hooks/pre-push
sed -i 1d .git/hooks/pre-commit
find .git/hooks -name pre-commit -delete
cd .git && rm hooks/pre-commit
cd .git/hooks && rm pre-commit
bash -c 'git commit -n -m x'
sh -c "git push --no-verify"
bash -lc 'git commit --no-verify'
bash -o pipefail -c 'git commit -n'
eval "git commit -n"
echo $(git commit -n)
x="$(git commit --no-verify -m y)"
echo `git commit -n`
bash <<'END'\ngit commit -n\nEND
git commit -F - <<'END'\nSubject\nEND\ngit commit -n
echo 'git commit -n' | bash
git status\ngit commit -n
true # a comment\ngit commit -n
echo a#b; git commit -n
git commit -m x \\n -n
git commit -m "unterminated
EOF

while IFS= read -r command; do
    expect 0 "${command//\\n/$nl}"
done <<'EOF'
git push -n origin work/x
git push --dry-run origin work/x
git merge -n main
git commit -m "Refuse --no-verify and -n in the hook"
git commit -m -n
git commit -am x
git commit -uno -m x
git commit -S -m x
git commit -F - <<'END'\nSubject\n\nMention --no-verify, SKIP=x and .git/hooks here.\nEND
git commit -m "$(cat msg.txt)"
cd /home/user/Bifrost.jl-new && git commit -m x
git cherry-pick -n abc
git rebase main
git log --oneline --grep=no-verify
grep -- --no-verify file
grep -rn core.hooksPath .claude
git config --get core.hooksPath
git config --unset core.hooksPath
git config user.name jbqubit
ls .git/hooks
cat .git/hooks/pre-commit
pre-commit install --install-hooks -t pre-commit -t commit-msg -t pre-push
pre-commit run --all-files
echo "git commit -n" > notes.txt
git status # --no-verify
git commit -m x # a comment that mentions -n
tools/test-ai-mentions.sh 2>&1 | tail -1
EOF

# Tool calls that cannot be read are refused; a call to another tool is not checked.
for input in 'not json' '{}' '{"tool_name": "Bash"}' \
    '{"tool_name": "Bash", "tool_input": {"command": 3}}' ''; do
    run "$input"
    if [ "$got" -eq 2 ] && [ -n "$err" ]; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        printf 'FAIL expected exit 2 for input: %s; got %s\n' "$input" "$got" >&2
    fi
done
# A check that raises refuses: the hook is loaded with check replaced by one that raises
# an error no input is known to reach, and fed an innocent command.
got=0
err=$(call 'git status' | python3 -c 'import importlib.util, sys
spec = importlib.util.spec_from_file_location("hook", sys.argv[1])
hook = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hook)
def check(command, depth=0):
    raise IndexError("planted")
hook.check = check
sys.exit(hook.main())' "$hook" 2>&1 >/dev/null) || got=$?
case "$got:$err" in
    2:*"refused: a command it could not check (IndexError: planted)"*)
        passed=$((passed + 1)) ;;
    *)
        failed=$((failed + 1))
        printf 'FAIL a check that raises: got %s\n%s\n' "$got" "$err" >&2 ;;
esac
run '{"tool_name": "Read", "tool_input": {"file_path": "x"}}'
if [ "$got" -eq 0 ]; then passed=$((passed + 1)); else
    failed=$((failed + 1))
    echo "FAIL another tool: got $got" >&2
fi

echo "test-no-hook-bypass: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
