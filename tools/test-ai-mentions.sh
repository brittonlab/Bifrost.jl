#!/usr/bin/env bash
# T-GUARDRAIL: tools/check-ai-mentions.py strips and catches every line the two lists it
# replaces stripped, and a decorated generated-by line; blocks each AI name at word
# boundaries, and each model name capitalized, and lets the allowed phrases, path forms and
# paths through; names the place and the rule of every violation in text, a commit
# message, an identity, a branch name, a tree, the commits of a range (a violation only in
# an intermediate commit included), the staged changes and a built site with its site-only
# allowance; skips a run of 256 base64 characters or more in content, and only there; and
# exits 2 on a usage error. Every tracked file at an allow-path, whose content goes
# unscanned, is owned by @jbqubit in .github/CODEOWNERS.
# The repository is throwaway, built in a temporary directory.
set -euo pipefail

check="$(cd "$(dirname "$0")" && pwd)/check-ai-mentions.py"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Fixed identity and dates, and no user or system configuration, so the hashes and the
# outcome do not depend on the machine.
export HOME="$work" GIT_CONFIG_NOSYSTEM=1 GIT_CONFIG_GLOBAL=/dev/null
export GIT_AUTHOR_NAME=fixture GIT_AUTHOR_EMAIL=fixture@example.invalid
export GIT_COMMITTER_NAME=fixture GIT_COMMITTER_EMAIL=fixture@example.invalid
export GIT_AUTHOR_DATE='2001-02-03T04:05:06Z' GIT_COMMITTER_DATE='2001-02-03T04:05:06Z'

passed=0
failed=0

# pass_or_fail <name> <ok> <message>...
pass_or_fail() {
    if [ "$2" -eq 1 ]; then
        passed=$((passed + 1))
    else
        failed=$((failed + 1))
        echo "FAIL $1:" >&2
        shift 2
        printf '%s\n' "$@" | sed 's/^/  | /' >&2
    fi
}

# expect <name> <exit code> <needles> <arg>...: run the check with <arg>..., and require
# its exit code and that its output contains each line of <needles>, or, for a line
# starting with !, does not contain the rest of it.
expect() {
    local name=$1 code=$2 needles=$3
    shift 3
    local out got=0 ok=1 needle
    out=$("$check" "$@" 2>&1) || got=$?
    [ "$got" -eq "$code" ] || ok=0
    while IFS= read -r needle; do
        case "$needle" in
            '') ;;
            '!'*) ! printf '%s' "$out" | grep -qF -- "${needle#!}" || ok=0 ;;
            *) printf '%s' "$out" | grep -qF -- "$needle" || ok=0 ;;
        esac
    done <<EOF
$needles
EOF
    pass_or_fail "$name" "$ok" "expected exit $code with: $needles; got exit $got:" "$out"
}

# unowned <CODEOWNERS file>: the tracked files at an allow-path that the file does not give
# to @jbqubit, one a line. The last matching CODEOWNERS line owns a file, as on GitHub.
root=$(cd "$(dirname "$check")/.." && pwd)
unowned() {
    git -C "$root" ls-files -z | python3 -c 'import importlib.util, re, sys
spec = importlib.util.spec_from_file_location("check", sys.argv[1])
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)
rules = check.Rules(check.RULES)
def regex(pattern):
    anchored = pattern.startswith("/") or "/" in pattern.rstrip("/")
    body = "".join(
        ".*" if part == "**" else "[^/]*" if part == "*" else "[^/]" if part == "?"
        else re.escape(part)
        for part in re.split(r"(\*\*|\*|\?)", pattern.strip("/"))
    )
    end = "/" if pattern.endswith("/") else "(?:$|/)"
    return re.compile(("^" if anchored else "(?:^|/)") + body + end)
owners = []
for line in open(sys.argv[2], encoding="utf-8"):
    fields = line.split()
    if fields and not fields[0].startswith("#"):
        owners.append((regex(fields[0]), fields[1:]))
for path in sys.stdin.read().split("\0"):
    if path and rules.path_allowed(path):
        names = [names for rx, names in owners if rx.search(path)]
        if not names or "@jbqubit" not in names[-1]:
            print(path)' "$check" "$1"
}
out=$(unowned "$root/.github/CODEOWNERS")
if [ -z "$out" ]; then ok=1; else ok=0; fi
pass_or_fail "every file at an allow-path is owned" "$ok" "unowned:" "$out"
grep -v test_publish_site "$root/.github/CODEOWNERS" >"$work/CODEOWNERS"
printf '/test/ @someone-else\n' >>"$work/CODEOWNERS"
out=$(unowned "$work/CODEOWNERS")
if [ "$out" = test/test_publish_site.jl ]; then ok=1; else ok=0; fi
pass_or_fail "an allow-path file left unowned is reported" "$ok" "got:" "$out"

# text <name> <exit code> <needles> <text>: the check of a file holding <text> and a
# newline. A needle names the line as t.txt:<line>.
cd "$work"
text() {
    printf '%s\n' "$4" >t.txt
    expect "$1" "$2" "$3" --text t.txt
}

# stripped <name> <input> <output>: --text --strip turns <input> into <output>, both
# with printf %b escapes.
stripped() {
    local out got=0 ok=0
    printf '%b' "$2" >s.txt
    out=$("$check" --text s.txt --strip 2>&1) || got=$?
    printf '%b' "$3" >expected.txt
    if cmp -s s.txt expected.txt; then ok=1; fi
    pass_or_fail "$1" "$ok" "got exit $got and the file:" "$(cat s.txt)" "$out"
}

# The lists the detector replaces, as the commit-msg hook .githooks/strip-attribution held
# them for grep -iE. The strip workflow's JavaScript list held the same four with \s for
# [[:space:]], except that its session link also took a markdown-link prefix.
old_link='^[[:space:]]*<?https?://claude\.ai/code/session'
old_link_md='^[[:space:]]*(\[[^]]*\]\()?<?https?://claude\.ai/code/session'
old_session='^[[:space:]]*Claude-Session:'
old_generated='^[[:space:]]*(🤖[[:space:]]*)?Generated with .*Claude Code'
old_coauthor='^[[:space:]]*Co-?Authored-?By:[[:space:]]*Claude'

# Each sample is first shown to be a line the old pattern strips, so that a sample cannot
# drift into one that proves nothing.
while IFS='	' read -r pattern sample; do
    old=$(eval "printf '%s' \"\$$pattern\"")
    if printf '%s\n' "$sample" | grep -qiE -- "$old"; then ok=1; else ok=0; fi
    pass_or_fail "$pattern catches: $sample" "$ok" "the old pattern misses the sample"
    stripped "$pattern: $sample" "Subject\n\nBody.\n\n$sample\n" 'Subject\n\nBody.\n'
done <<'EOF'
old_link	https://claude.ai/code/session_01AbCdEf
old_link	  <http://CLAUDE.AI/code/session_x>
old_link_md	[Session](https://claude.ai/code/session_01AbCdEf)
old_link_md	https://claude.ai/code/session_01AbCdEf
old_session	Claude-Session: https://claude.ai/code/session_01AbCdEf
old_session	  claude-session: anything
old_generated	🤖 Generated with [Claude Code](https://claude.com/claude-code)
old_generated	Generated with Claude Code
old_generated	  generated with help from claude code
old_coauthor	Co-Authored-By: Claude Opus <noreply@anthropic.com>
old_coauthor	co-authored-by:claude
old_coauthor	CoAuthoredBy: Claude
EOF
stripped "every line stripped, blank runs collapsed, ends trimmed" \
    'Subject\n\nBody.\n\n\nCo-Authored-By: Claude <noreply@anthropic.com>\n\n'\
'Claude-Session: x\n\n\n' \
    'Subject\n\nBody.\n'
stripped "a stripped line between paragraphs" \
    'Subject\n\nOne.\n\nClaude-Session: x\n\nTwo.\n' 'Subject\n\nOne.\n\nTwo.\n'
stripped "a text with nothing to strip is left as it is" \
    'Subject\n\n\n\nBody with three blank lines above.' \
    'Subject\n\n\n\nBody with three blank lines above.'
stripped "CRLF line ends" 'Subject\r\n\r\nClaude-Session: x\r\n' 'Subject\r\n'
# The horizontal rule above a stripped footer goes with it, with the blank lines around
# it; a final newline is kept if the text had one. The first is a real pull-request body.
body='A pull request for the guard proof. It is closed without merging.'
footer='_Generated by [Claude Code](https://claude.ai/code)_'
stripped "a footer's rule" "$body\n\n---\n$footer" "$body"
stripped "a footer's rule, with a final newline" "$body\n\n---\n$footer\n" "$body\n"
stripped "a footer's rule among blank lines" \
    'Body.\n\n\n---\n\n\nCo-Authored-By: Claude\n\n' 'Body.\n'
for rule in '***' '- - -' '___' '  -----  '; do
    stripped "a footer's rule: $rule" "Body.\n\n$rule\nClaude-Session: x\n" 'Body.\n'
done
stripped "a footer's rule, CRLF" 'Body.\r\n\r\n---\r\nClaude-Session: x\r\n' 'Body.\r\n'
stripped "a rule that still separates content" \
    'Body.\n\n---\n\nCo-Authored-By: Claude\n\nMore.\n' 'Body.\n\n---\n\nMore.\n'
stripped "a trailing rule no stripped line follows" \
    'Body.\n\nClaude-Session: x\n\n---\n' 'Body.\n\n---\n'
stripped "a trailing rule, nothing stripped" 'Body.\n\n---\n' 'Body.\n\n---\n'
# Dashes directly under text underline a heading, and are no rule.
stripped "a heading underline" 'Title\n---\nClaude-Session: x\n' 'Title\n---\n'
for sample in \
    'Generated by Copilot.' 'Generated with Gemini 2.5 Pro' \
    'Branch: claude/fix-spin' 'Merged origin/codex/add-test' \
    'Reviewed-by: copilot-pull-request-reviewer[bot]' \
    'Signed-off-by: A Bot <bot@openai.com>' \
    'https://chatgpt.com/codex/tasks/task_e_0123' \
    'Co-authored-by: Gemini <gemini@example.org>' \
    '_Generated by [Claude Code](https://claude.ai/code)_' \
    '> *Generated with Copilot*' '- Generated by Codex' '~~Generated with Gemini~~' \
    '**🤖 Generated with Claude Code**'; do
    stripped "stripped: $sample" "Subject\n\n$sample\n" 'Subject\n'
done

# Prose that only mentions a trailer is not stripped, which the old patterns did not
# either, and the name in it is blocked.
expect_prose='t.txt:1: ai-name, blocked: "Claude"'
printf 'See the Claude-Session: trailer.\n' >t.txt
expect "prose naming a trailer is reported" 1 "$expect_prose" --text t.txt --strip
if grep -q 'See the' t.txt; then ok=1; else ok=0; fi
pass_or_fail "prose naming a trailer is kept" "$ok" "it was stripped"
text "a person named Claudette co-authors" 0 "" 'Co-authored-by: Claudette <c@example.org>'
text "Generated by a tool that is no AI" 0 "" 'Generated by Documenter.jl'
text "Generated by a tool that is no AI, decorated" 0 "" '_Generated by Documenter.jl_'
text "Generated from the agent notes" 0 "" \
    'Generated from CLAUDE-brittonlab.md and CLAUDE-local.md by tools/render-agents.sh.'
stripped "Generated from the agent notes is kept" \
    'Generated from CLAUDE-brittonlab.md and CLAUDE-local.md by tools/render-agents.sh.\n' \
    'Generated from CLAUDE-brittonlab.md and CLAUDE-local.md by tools/render-agents.sh.\n'

for word in Claude 'Claude Code' Codex OpenAI Anthropic ChatGPT GPT-4 gpt4o GPT-5.1 \
    Copilot Gemini CLAUDE claude_code "OpenAI's" gemini-pro ClaudeCode useGemini \
    anthropics 'anthropics/skills'; do
    text "blocked: $word" 1 "t.txt:1: ai-name" "Written with $word here."
done
# A model name counts capitalized only, so that the common words pass.
for word in Opus Sonnet Haiku Fable Mythos 'Fable 5.2' 'Opus-4' useOpus; do
    text "blocked model: $word" 1 "t.txt:1: ai-model" "Written with $word here."
done
text "every model name on a line" 1 't.txt:1: ai-model, blocked: "Sonnet"
t.txt:1: ai-model, blocked: "Haiku"
2 violation(s)' "Sonnet and Haiku"
text "an Opus subagent" 1 "t.txt:1: ai-model" "an Opus subagent reviewed it"
for phrase in 'magnum opus' 'a haiku' 'fables' 'sonnets' 'Fables' 'Opuses' 'OPUS' \
    'Opus_jll' '[[deps.Opus_jll]]'; do
    text "not a model: $phrase" 0 "" "As in $phrase here."
done
for word in claudette Claudel geminivirus copilots codices CLAUDETTE myclaude GPT GPTQ; do
    text "another word: $word" 0 "" "Written with $word here."
done
text "every match on a line" 1 "t.txt:2: ai-name, blocked: \"Codex\"
t.txt:2: ai-name, blocked: \"Gemini\"
2 violation(s)" "First line.
Codex and Gemini."

for phrase in 'Claude Shannon' "Claude Shannon's" 'Claude  Cohen-Tannoudji' \
    'the Anthropic Principle' 'two Gemini telescopes' 'CLAUDE.md' 'CLAUDE-local.md' \
    'test/reference-data/CLAUDE.md' 'CLAUDE*.md' '.claude/worktrees' '.codex/worktrees' \
    'the `.claude` directory'; do
    text "allowed: $phrase" 0 "" "As in $phrase here."
done
text "an allowed phrase across a line break" 0 "" "As Claude
Shannon showed."
for phrase in 'Claude Monet' 'Gemini observatory' 'claude.md' 'CLAUDE' 'x.claude/y' \
    'CLAUDE*'; do
    text "not allowed: $phrase" 1 "t.txt:1: ai-name" "As in $phrase here."
done

# A commit message: stripped in place, comments and the diff below scissors ignored.
printf 'Subject\n\n# Claude is mentioned in a comment\n' >m.txt
expect "a comment line" 0 "" --message m.txt
printf 'Subject\n# ------------------------ >8 ------------------------\n+Codex\n' >m.txt
expect "below the scissors line" 0 "" --message m.txt
printf 'Fix the Codex case\n\nBody.\n\nClaude-Session: x\n' >m.txt
expect "a blocked word left after stripping" 1 \
    'm.txt:1: ai-name, blocked: "Codex"' --message m.txt
if [ "$(cat m.txt)" = "$(printf 'Fix the Codex case\n\nBody.')" ]; then ok=1; else ok=0; fi
pass_or_fail "the message stripped in place" "$ok" "got:" "$(cat m.txt)"

expect "an AI identity" 1 'identity name: ai-name, blocked: "Claude"
identity email: ai-email, strippable line: "noreply@anthropic.com"' \
    --identity Claude noreply@anthropic.com
expect "a person's identity" 0 "" --identity 'Claude Shannon' shannon@example.org
expect "the actions bot" 0 "" --identity 'github-actions[bot]' \
    '41898282+github-actions[bot]@users.noreply.github.com'
expect "an AI login in a no-reply email" 1 "identity email: ai-name" \
    --identity fixture '198982749+Copilot@users.noreply.github.com'
expect "an AI vendor email" 1 "identity email: ai-email" --identity fixture dev@openai.com

expect "branch claude/x" 1 "branch claude/x: ai-branch" --branch claude/x
expect "branch refs/heads/codex/y" 1 "branch codex/y: ai-branch" --branch refs/heads/codex/y
expect "branch work/gemini-fix" 1 "branch work/gemini-fix: ai-name" --branch work/gemini-fix
expect "branch work/topic" 0 "no violation" --branch work/topic
expect "branch work/claudette" 0 "" --branch work/claudette

# Trees and ranges, in a throwaway repository.
repo="$work/repo"
git init -q "$repo"
cd "$repo"
export GIT_INDEX_FILE="$work/index"
blob() { git hash-object -w --stdin; }
clean=$(printf 'Plain text.\n' | blob)
named=$(printf 'Line one.\nWritten with Claude.\n' | blob)

# commit_with <message> [<blob-sha> <path>]...: a commit of a README and these entries.
# Its parents are given by $parents, as options -p <commit>, none by default.
parents=
commit_with() {
    local message=$1
    shift
    rm -f "$GIT_INDEX_FILE"
    git update-index --add --cacheinfo 100644 "$clean" README.md
    while [ "$#" -gt 0 ]; do
        git update-index --add --cacheinfo 100644 "$1" "$2"
        shift 2
    done
    printf '%s\n' "$message" | git commit-tree $parents "$(git write-tree)"
}

expect "a clean tree" 0 "no violation" --tree "$(commit_with fixture)"
for path in CLAUDE.md CLAUDE-local.md sub/CLAUDE.md AGENTS-local.md docs/AGENTS.md \
    .claude/settings.json publications/.claude/skills/a.md tools/ai-mention-rules.txt \
    tools/check-ai-mentions.py tools/test-ai-mentions.sh docs/publish-site.jl \
    test/test_publish_site.jl; do
    expect "allowed path $path" 0 "" --tree "$(commit_with fixture "$named" "$path")"
done
expect "a file at no allowed path" 1 "notes.md:2: ai-name" \
    --tree "$(commit_with fixture "$named" notes.md)"
expect "a glob stays within one path component" 1 "CLAUDEx/y.md:2: ai-name" \
    --tree "$(commit_with fixture "$named" CLAUDEx/y.md)"
expect "a blocked word in a path name" 1 "docs/gemini-notes.md (path): ai-name
1 violation(s)" --tree "$(commit_with fixture "$clean" docs/gemini-notes.md)"
expect "a path name under an allowed directory" 1 ".claude/codex-notes.md (path): ai-name" \
    --tree "$(commit_with fixture "$clean" .claude/codex-notes.md)"
expect "every violation listed" 1 "a.md:2: ai-name
b.md:2: ai-name
2 violation(s)" --tree "$(commit_with fixture "$named" a.md "$named" b.md)"
expect "an unknown rev" 2 "rev no-such-rev" --tree no-such-rev

base=$(commit_with fixture)
short() { git rev-parse --short "$1"; }

# in_between <message> [<blob-sha> <path>]...: a clean tip whose parent, a child of base,
# carries this message and these entries.
in_between() {
    local mid
    parents="-p $base"
    mid=$(commit_with "$@")
    parents="-p $mid"
    commit_with fixture
}
tip=$(in_between fixture "$named" a.md)
expect "a name in an intermediate file: the tip's tree passes" 0 "" --tree "$tip"
expect "a name in an intermediate file" 1 "$(short "$tip^"): a.md:2: ai-name
2 commit(s): 1 violation(s)" --introduced "$base..$tip"
tip=$(in_between "$(printf 'Fix\n\nWith help from Gemini.')")
expect "a name in an intermediate message" 1 \
    "$(short "$tip^"): message:3: ai-name" --introduced "$base..$tip"
tip=$(in_between fixture "$clean" notes/copilot.md)
expect "a name in an intermediate path" 1 "$(short "$tip^"): notes/copilot.md (path)" \
    --introduced "$base..$tip"
tip=$(in_between fixture "$named" CLAUDE.md)
expect "an allowed path in an intermediate commit" 0 "" --introduced "$base..$tip"
parents="-p $base"
mid=$(GIT_AUTHOR_NAME=Claude GIT_COMMITTER_EMAIL=noreply@anthropic.com commit_with fixture)
parents="-p $mid"
tip=$(commit_with fixture)
expect "an AI author and committer in an intermediate commit" 1 \
    "$(short "$mid"): author name: ai-name
$(short "$mid"): committer email: ai-email
2 commit(s): 2 violation(s)" --introduced "$base..$tip"
expect "an empty range" 0 "0 commit(s): no violation" --introduced "$base..$base"

# Only what a commit adds is checked: the line already in its parent is not reported.
parents=
old=$(commit_with fixture "$(printf 'Codex\nKept.\n' | blob)" a.md)
parents="-p $old"
tip=$(commit_with fixture "$(printf 'Codex\nKept.\nNew.\n' | blob)" a.md)
expect "a clean line added below an old name" 0 "" --introduced "$old..$tip"
expect "a name added below an old name" 1 "a.md:3: ai-name
!a.md:1:" --introduced \
    "$old..$(commit_with fixture "$(printf 'Codex\nKept.\nGemini\n' | blob)" a.md)"

parents=
root=$(commit_with fixture "$named" a.md)
parents="-p $root"
tip=$(commit_with fixture)
expect "a root commit in the range" 1 "$(short "$root"): a.md:2: ai-name" \
    --introduced "$tip"
parents="-p $base"
side=$(commit_with fixture "$named" a.md)
parents="-p $base -p $side"
merge=$(commit_with fixture "$named" a.md)
expect "a merge bringing in its second parent's file" 1 \
    "$(short "$merge"): a.md:2: ai-name" --introduced "$merge" --not "$side"
expect "an unknown rev in a range" 2 "rev-list" --introduced no-such-rev

# The staged changes, on an unborn branch and then on a commit.
parents=
rm -f "$GIT_INDEX_FILE"
git update-index --add --cacheinfo 100644 "$(printf 'Ask Copilot.\n' | blob)" x.md
expect "a staged name before the first commit" 1 "staged: x.md:1: ai-name" --staged
git update-ref HEAD "$base"
rm -f "$GIT_INDEX_FILE"
git read-tree "$base"
expect "nothing staged" 0 "no violation" --staged
git update-index --add --cacheinfo 100644 "$(printf 'Ask Copilot.\n' | blob)" x.md
expect "a staged name" 1 "staged: x.md:1: ai-name" --staged
git read-tree "$base"
git update-index --add --cacheinfo 100644 \
    "$(printf 'After Claude Shannon.\n' | blob)" x.md
expect "a staged allowed phrase" 0 "" --staged
GIT_AUTHOR_NAME=Claude expect "the author the commit would carry" 1 \
    "staged: author name: ai-name" --staged
GIT_COMMITTER_EMAIL=noreply@anthropic.com expect "the committer it would carry" 1 \
    "staged: committer email: ai-email" --staged
unset GIT_INDEX_FILE

# A built site.
site() {
    rm -rf "$work/site"
    mkdir -p "$(dirname "$work/site/$1")"
    printf '%s\n' "$2" >"$work/site/$1"
}
probe='fetch("https://chat.openai.com/favicon.ico")'
site publications/pluto-frontend/editor.js "$probe"
expect "the probe in the Pluto frontend" 0 "" --site "$work/site"
site draft/publications/pluto-frontend/editor.js "$probe"
expect "the probe in a nested Pluto frontend" 0 "" --site "$work/site"
site draft/publications/pluto-frontend/editor.js "$probe; ChatGPT"
expect "another name in the Pluto frontend" 1 \
    "draft/publications/pluto-frontend/editor.js:1: ai-name" --site "$work/site"
site assets/editor.js "$probe"
expect "the probe elsewhere" 1 "assets/editor.js:1: ai-name" --site "$work/site"
site pluto-frontend/editor.js "$probe"
expect "the probe in another pluto-frontend" 1 "pluto-frontend/editor.js:1: ai-name" \
    --site "$work/site"
site index.html 'Plain.'
printf 'PNG\0Claude\n' >"$work/site/img.png"
mkdir "$work/site/.git"
printf 'ref: refs/heads/claude/x\n' >"$work/site/.git/HEAD"
expect "binary content and .git are not scanned" 0 "" --site "$work/site"
site gemini.html 'Plain.'
expect "a name in a site path" 1 "gemini.html (path): ai-name" --site "$work/site"
expect "a site that is no directory" 2 "is not a directory" --site "$work/none"

# Long runs of base64, in a site page and in a tree. b64 encodes its standard input on one
# line; padded prefixes the run of NUL bytes that "AAAA" encodes.
b64() {
    python3 -c 'import base64, sys
sys.stdout.write(base64.b64encode(sys.stdin.buffer.read()).decode())'
}
padded() { printf 'AAAA%.0s' $(seq "$1"); printf '%s' "$2"; }
# run_case <name> <exit code> <needles> <line>: the line in a site page, and in a file of
# a tree, checked by --site and by --tree.
export GIT_INDEX_FILE="$work/index"
run_case() {
    site page.html "$4"
    expect "$1, in a site" "$2" "$(printf '%s' "$3" | sed 's/^@/page.html:/')" \
        --site "$work/site"
    expect "$1, in a tree" "$2" "$(printf '%s' "$3" | sed 's/^@/page.html:/')" \
        --tree "$(commit_with fixture "$(printf '%s\n' "$4" | blob)" page.html)"
}
# The chance match measured in a local build of the manual, at the end of a run of 256,
# the shortest skipped. One character fewer, the run is matched as text.
chance=LEY9cmYodCksTj1GPT1ffHxGPT1PO2lm
run256=$(padded 56 "$chance")
run_case "a run of 256 holding a chance match" 0 "" \
    "<img src=\"data:image/png;base64,$run256\">"
run_case "a run of 255 holding a chance match" 1 '@1: ai-name, blocked: "GPT1"' \
    "<img src=\"data:image/png;base64,${run256:1}\">"
run_case "a name either side of a run of 256" 1 '@1: ai-name, blocked: "Copilot"
@1: ai-name, blocked: "Gemini"
2 violation(s)' "Copilot,$run256,Gemini"
# The stated boundary, not an oversight: a name in encoded text is not read.
named_text=$(printf 'Written with Claude.%.0s\n' $(seq 10) | b64)
run_case "a name in encoded text of ${#named_text}" 0 "" \
    "<a href=\"data:text/plain;base64,$named_text\">notes</a>"
# A URL path of 68 characters is matched as text, and its name is seen.
path_run=org/packages/aa/bb/0123456789abcdef0123456789abcdef01/claude/toolxxx
run_case "a path-like run naming an AI" 1 '@1: ai-branch, strippable line' \
    "url = https://files.example.$path_run"
unset GIT_INDEX_FILE

# A path, an identity and a branch name are matched in full, a long run in them included.
long=$(padded 64 '')
cd "$repo"
export GIT_INDEX_FILE="$work/index"
expect "a path holding a run of 256" 1 "$long/copilot.md (path): ai-name" \
    --tree "$(commit_with fixture "$clean" "$long/copilot.md")"
unset GIT_INDEX_FILE
expect "an identity holding a run of 256" 1 "identity email: ai-name" \
    --identity fixture "$long+Copilot@users.noreply.github.com"
expect "a branch name holding a run of 256" 1 "branch work/$long/gemini-fix: ai-name" \
    --branch "work/$long/gemini-fix"

# A strip removes a line its rule matches outside a run, the run with it.
cd "$work"
stripped "a stripped line holding a run of 256" \
    "Subject\n\nCo-Authored-By: Claude $long\n" 'Subject\n'

expect "no arguments" 2 "Usage"
expect "an unknown form" 2 "Usage" --bogus
expect "--text with too many arguments" 2 "Usage" --text a b c
expect "--text of a missing file" 2 "cannot read" --text "$work/none"
expect "--identity with one argument" 2 "Usage" --identity Claude

echo "test-ai-mentions: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
