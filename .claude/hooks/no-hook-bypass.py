#!/usr/bin/env python3
"""PreToolUse hook for Bash: refuse a command that skips the git hooks.

Reads the tool call as JSON on stdin and exits 2, the reason on stderr, to refuse
`tool_input.command`; exits 0 to let it run. Refused: `git commit -n` or `--no-verify`;
`--no-verify` on push, merge, am, cherry-pick, revert, rebase and pull; any setting of
core.hooksPath, an alias or an include through git config; SKIP,
PRE_COMMIT_ALLOW_NO_CONFIG or a GIT_CONFIG* variable set for a command; `pre-commit
uninstall`; and a change to a file under .git/hooks. A command it cannot parse, or whose
check raises, is refused.

The check is textual. It stops the accidental and the lazy bypass, not a determined one,
such as a script that calls git itself; CI on the pull request is the backstop.
"""

import json
import re
import shlex
import sys

RULE = "the git hooks are never skipped (AGENTS.md, Conventions)"
ADVICE = (
    "Run the command without that part; if a hook refuses, fix the cause or report it. "
    "If this is a false refusal, rephrase, e.g. put the text in a file."
)

SHELLS = {"bash", "sh", "zsh", "dash", "ksh"}
WRAPPERS = {"command", "exec", "nohup", "time", "nice", "builtin", "stdbuf"}
KEYWORDS = {"{", "}", "!", "if", "then", "else", "elif", "while", "until", "do"}
# Programs that read the files they name, unless their output is redirected.
READERS = {
    "ls", "cat", "head", "tail", "less", "more", "grep", "egrep", "fgrep", "rg", "stat",
    "file", "wc", "diff", "cmp", "test", "[", "find", "echo", "printf",
}
GIT_READERS = {"grep", "log", "show", "diff", "status", "ls-files", "check-ignore"}
# The forms of git config that set no value.
CONFIG_READS = {
    "--get", "--get-all", "--get-regexp", "--list", "-l", "--unset", "--unset-all",
    "get", "list", "unset",
}
VERIFYING = {"commit", "push", "merge", "am", "cherry-pick", "revert", "rebase", "pull"}
# The options of `git commit` that take the next word as their value.
COMMIT_VALUE_SHORT = set("mFcCt")
COMMIT_VALUE_LONG = {
    "--message", "--file", "--author", "--date", "--template", "--reuse-message",
    "--reedit-message", "--fixup", "--squash", "--cleanup", "--trailer",
    "--pathspec-from-file",
}
GIT_VALUE_OPTIONS = {"-C", "-c", "--git-dir", "--work-tree", "--namespace", "--config-env"}
ENV_NAME = re.compile(r"^(?:SKIP|PRE_COMMIT_ALLOW_NO_CONFIG|GIT_CONFIG\w*)\+?=")
ASSIGNMENT = re.compile(r"^[A-Za-z_]\w*\+?=")
# What a shell reading its commands from a pipe may be asked to run.
DOUBTFUL = re.compile(
    r"no-verify|hookspath|\.git/hooks|\bSKIP=|PRE_COMMIT_ALLOW_NO_CONFIG|GIT_CONFIG"
    r"|uninstall|\bcommit\b[^;&|\n]*\s-[A-Za-z]*n",
    re.IGNORECASE,
)


class Refusal(Exception):
    pass


def prepare(text):
    """Return text with comments and heredoc bodies taken out, and unquoted newlines as
    separators, and the heredoc bodies. A heredoc leaves a word __heredoc_<n>__."""
    out, bodies, pending = [], [], []
    i, n, quote, prev = 0, len(text), None, " "
    while i < n:
        c = text[i]
        if quote == "'":
            quote = None if c == "'" else quote
            out.append(c)
            i += 1
        elif c == "\\" and i + 1 < n:
            if text[i + 1] == "\n":
                out.append(" ")
            else:
                out.append(text[i : i + 2])
            i += 2
        elif quote == '"':
            quote = None if c == '"' else quote
            out.append(c)
            i += 1
        elif c in "'\"":
            quote = c
            out.append(c)
            i += 1
        elif c == "#" and prev in " \t;&|()":
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif text.startswith("<<", i) and not text.startswith("<<<", i):
            m = re.match(
                r"<<(-?)[ \t]*(?:'([^'\n]*)'|\"([^\"\n]*)\"|\\?([^\s;&|()<>]+))", text[i:]
            )
            if not m:
                raise Refusal("a heredoc it cannot parse")
            delim = next(g for g in m.group(2, 3, 4) if g is not None)
            out.append(" __heredoc_%d__ " % (len(bodies) + len(pending)))
            pending.append((delim, m.group(1) == "-"))
            i += m.end()
        elif c == "\n":
            out.append(" ; ")
            i += 1
            for delim, tabs in pending:
                body = []
                while i < n:
                    j = text.find("\n", i)
                    line = text[i:] if j < 0 else text[i:j]
                    i = n if j < 0 else j + 1
                    if (line.lstrip("\t") if tabs else line) == delim:
                        break
                    body.append(line)
                bodies.append("\n".join(body))
            pending = []
        else:
            out.append(c)
            i += 1
        prev = out[-1][-1] if out else " "
    if quote:
        raise Refusal("an unbalanced quote")
    bodies.extend("" for _ in pending)
    return "".join(out), bodies


def substitutions(text):
    """The commands inside $(...) and backticks, outside single quotes."""
    found, i, quote = [], 0, None
    while i < len(text):
        c = text[i]
        if c == "'" and quote != '"':
            quote = None if quote == "'" else "'"
        elif c == '"' and quote != "'":
            quote = None if quote == '"' else '"'
        elif quote != "'" and text.startswith("$(", i):
            depth, j = 1, i + 2
            while j < len(text) and depth:
                depth += {"(": 1, ")": -1}.get(text[j], 0)
                j += 1
            found.append(text[i + 2 : j - 1])
        elif quote != "'" and c == "`":
            j = text.find("`", i + 1)
            if j < 0:
                raise Refusal("an unbalanced backtick")
            found.append(text[i + 1 : j])
            i = j
        i += 1
    return found


def is_separator(token):
    return token != "" and set(token) <= set(";&|()")


def is_redirect(token):
    return token != "" and set(token) <= set("<>&|") and bool(set(token) & set("<>"))


def segments(tokens):
    """Simple commands: lists of (word, redirect target or not)."""
    current, result, redirect = [], [], False
    for token in tokens:
        if is_separator(token):
            if current:
                result.append(current)
            current, redirect = [], False
        elif is_redirect(token):
            redirect = True
        else:
            current.append((token, redirect))
            redirect = False
    if current:
        result.append(current)
    return result


def base(word):
    return word.rsplit("/", 1)[-1]


def program(words):
    """The index of the program a simple command runs, past assignments and wrappers."""
    i = 0
    while i < len(words):
        w = words[i]
        if ASSIGNMENT.match(w) or w in KEYWORDS or base(w) in WRAPPERS:
            i += 1
        elif base(w) in ("env", "sudo", "doas"):
            i += 1
            while i < len(words) and (
                words[i].startswith("-") or ASSIGNMENT.match(words[i])
            ):
                i += 1
        elif base(w) == "timeout":
            i += 1
            while i < len(words) and words[i].startswith("-"):
                i += 1
            i += 1
        else:
            return i
    return None


def no_verify(word):
    """Whether word is --no-verify, or an abbreviation git takes for it."""
    return len(word) >= len("--no-v") and "--no-verify".startswith(word)


def check_commit(args):
    i = 0
    while i < len(args):
        w = args[i]
        if w == "--":
            return
        if no_verify(w):
            raise Refusal("git commit %s" % w)
        if w in COMMIT_VALUE_LONG:
            i += 1
        elif w.startswith("-") and not w.startswith("--") and len(w) > 1:
            for k, ch in enumerate(w[1:], 1):
                if ch == "n":
                    raise Refusal("git commit %s, whose -n is --no-verify" % w)
                if ch in COMMIT_VALUE_SHORT:
                    if k == len(w) - 1:
                        i += 1
                    break
                if ch in "Su":
                    break
        i += 1


def check_git(words, at):
    """Check the git invocation that starts at words[at]."""
    name = base(words[at])
    i = at + 1
    sub = name[len("git-") :] if name.startswith("git-") else None
    while sub is None and i < len(words):
        w = words[i]
        key = None
        if w in GIT_VALUE_OPTIONS and i + 1 < len(words):
            if w in ("-c", "--config-env"):
                key = words[i + 1]
            i += 2
        elif w.startswith("-"):
            if w.startswith("--config-env="):
                key = w[len("--config-env=") :]
            i += 1
        else:
            sub = w
            i += 1
        if key is not None and re.match(r"(?i)(alias|include|includeif)\.", key):
            raise Refusal("git -c %s, which may redefine a command or its hooks" % key)
    if sub is None:
        return
    args = words[i:]
    if sub == "commit":
        check_commit(args)
    elif sub in VERIFYING:
        before = args[: args.index("--")] if "--" in args else args
        for w in before:
            if no_verify(w):
                raise Refusal("git %s %s" % (sub, w))
    elif sub == "config" and not CONFIG_READS & set(args):
        for w in args:
            if re.match(r"(?i)(alias|include|includeif)\.", w) or "no-verify" in w:
                raise Refusal(
                    "git config %s, which may redefine a command or its hooks" % w
                )


def reads_only(words, redirected, at):
    """Whether the simple command only reads: a reader or a reading git subcommand, its
    output not redirected."""
    if at is None or redirected:
        return False
    name = base(words[at])
    if name == "find":
        return not {"-delete", "-exec", "-execdir", "-ok", "-okdir"} & set(words)
    if name in READERS:
        return True
    if name == "git":
        rest = [w for w in words[at + 1 :] if not w.startswith("-")]
        if rest and rest[0] in GIT_READERS:
            return True
        if rest and rest[0] == "config":
            return bool(CONFIG_READS & set(words[at + 1 :]))
    return False


def check(command, depth=0):
    if depth > 8:
        raise Refusal("commands nested too deep to check")
    text, bodies = prepare(command)
    for inner in substitutions(text):
        check(inner, depth + 1)
    lexer = shlex.shlex(text, posix=True, punctuation_chars=True)
    lexer.whitespace_split = True
    lexer.commenters = ""
    try:
        tokens = list(lexer)
    except ValueError as e:
        raise Refusal("a command it cannot parse (%s)" % e)
    in_git_dir = in_hooks_dir = False
    stdin_shell = False
    for segment in segments(tokens):
        words = [w for w, _ in segment]
        redirected = any(r for _, r in segment)
        at = program(words)
        for w in words:
            if ENV_NAME.match(w):
                raise Refusal("%s set for a command" % w.split("=", 1)[0])
        if any("hookspath" in w.lower() for w in words) and not reads_only(
            words, redirected, at
        ):
            raise Refusal("a setting of core.hooksPath")
        if at is not None and base(words[at]) in ("cd", "pushd"):
            target = " ".join(words[at + 1 :])
            in_hooks_dir = ".git/hooks" in target or (
                in_git_dir and re.search(r"(^|/)hooks(/|$)", target)
            )
            in_git_dir = ".git" in target
            continue
        hooks = [
            w
            for w in words
            if ".git/hooks" in w or (in_git_dir and re.search(r"(^|/)hooks(/|$)", w))
        ]
        if in_hooks_dir:
            hooks.append("a file in the hooks directory")
        if hooks and not reads_only(words, redirected, at):
            raise Refusal("a change to %s" % hooks[0])
        for k, w in enumerate(words):
            name = base(w)
            if name in ("pre-commit", "pre_commit") and "uninstall" in words[k + 1 :]:
                raise Refusal("pre-commit uninstall")
            if name == "git" or name.startswith("git-"):
                check_git(words, k)
            if name in SHELLS:
                rest = words[k + 1 :]
                script = None
                j = 0
                while j < len(rest):
                    o = rest[j]
                    if o in ("-o", "+o", "-O", "+O"):
                        j += 2
                        continue
                    if not o.startswith(("-", "+")):
                        break
                    if "c" in o[1:] and not o.startswith("--"):
                        if j + 1 >= len(rest):
                            raise Refusal("%s -c with no command" % name)
                        script = rest[j + 1]
                        break
                    j += 1
                if script is not None:
                    check(script, depth + 1)
                elif not [o for o in rest if not o.startswith("-")] or any(
                    o.startswith("__heredoc_") for o in rest
                ):
                    stdin_shell = True
            if name == "eval":
                check(" ".join(words[k + 1 :]), depth + 1)
    if stdin_shell:
        for body in bodies:
            check(body, depth + 1)
        m = DOUBTFUL.search(text)
        if m:
            raise Refusal("a shell reading commands that mention %s" % m.group(0))


def main():
    try:
        call = json.load(sys.stdin)
        if call.get("tool_name", "Bash") != "Bash":
            return 0
        command = call["tool_input"]["command"]
        if not isinstance(command, str):
            raise TypeError("tool_input.command is not a string")
    except Exception as e:
        print("no-hook-bypass: refused: a tool call it cannot read (%s); %s." % (e, RULE),
              file=sys.stderr)
        return 2
    try:
        check(command)
    except Refusal as e:
        print("no-hook-bypass: refused: %s; %s." % (e, RULE), file=sys.stderr)
        print(ADVICE, file=sys.stderr)
        return 2
    except Exception as e:
        print("no-hook-bypass: refused: a command it could not check (%s: %s); %s."
              % (type(e).__name__, e, RULE), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
