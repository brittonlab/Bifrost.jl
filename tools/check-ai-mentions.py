#!/usr/bin/env python3
"""Check that text, an identity, a branch name, a tree, the commits of a range, the staged
changes or a built site name no AI, by the rules of ai-mention-rules.txt beside this file.
List every violation, where it is and which rule it breaks, and fail if there is any.

Usage: tools/check-ai-mentions.py --text <file> [--strip]
       tools/check-ai-mentions.py --message <file>
       tools/check-ai-mentions.py --identity <name> <email>
       tools/check-ai-mentions.py --branch <name>
       tools/check-ai-mentions.py --tree [<rev>]          (default HEAD)
       tools/check-ai-mentions.py --introduced <rev-list-arg>...
       tools/check-ai-mentions.py --staged
       tools/check-ai-mentions.py --site <dir>
Exit 0 pass, 1 a violation, 2 usage or environment error.

--strip removes the lines strip rules match from <file>, and the horizontal rule that
separated them if it is left at the end, rewriting <file> only if a line is removed, and
then reports what remains. --message is the commit-msg form: it strips, and ignores
comment lines and everything below the scissors line. --introduced checks, for each commit
`git rev-list <rev-list-arg>...` selects, its message, author and committer, and the paths
and lines it adds or changes relative to any of its parents, or to the empty tree for a
root commit. --staged checks the paths and lines the index adds or changes relative to
HEAD, and the author and committer the next commit would carry. --site checks every file
under <dir> but .git directories, with the site-only allowances. Binary content, one with
a NUL byte in its first 8000 bytes as git takes it, is not scanned; its path is.

In content, a file's or a message's, a long run of base64 is skipped: see ENCODED. Names
(a path, an identity, a branch) are matched in full.
"""

import os
import re
import subprocess
import sys

PROG = "check-ai-mentions"
RULES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ai-mention-rules.txt")
USAGE = __doc__.split("\n\n")[1].split("\nExit")[0]

# A run of base64 characters this long, with its padding, is encoded data: it is skipped,
# neither matched as text nor decoded, so a name it encodes or meets by chance goes
# unseen. ENCODED_RUN is arbitrary, dominated by the longest unbroken run of these
# characters in real prose, code and paths: 94 in the tree, a URL path in uv.lock, and 250
# in the published manual, digits in Pluto's minified frontend.
ENCODED_RUN = 256
ENCODED = re.compile(r"(?<![A-Za-z0-9+/])[A-Za-z0-9+/]{%d,}={0,2}" % ENCODED_RUN)


class Fatal(Exception):
    """An error of usage or environment: exit 2."""


def glob_regex(glob):
    directory = glob.endswith("/")
    body = "".join(
        "[^/]*" if c == "*" else "[^/]" if c == "?" else re.escape(c)
        for c in glob.rstrip("/")
    )
    return re.compile("(?:^|/)" + body + ("/" if directory else "$"))


class Rules:
    def __init__(self, path):
        self.strip, self.block, self.allow, self.paths, self.site = [], [], [], [], []
        defines = {}

        def expand(regex, number):
            def sub(m):
                if m.group(1) not in defines:
                    raise Fatal("%s:%d: {%s} is not defined" % (path, number, m.group(1)))
                return "(?:" + defines[m.group(1)] + ")"

            return re.sub(r"\{([A-Z]+)\}", sub, regex)

        def compile_(regex, number):
            try:
                return re.compile(expand(regex, number), re.IGNORECASE)
            except re.error as e:
                raise Fatal("%s:%d: %s" % (path, number, e))

        with open(path, encoding="utf-8") as f:
            lines = f.read().split("\n")
        for number, line in enumerate(lines, 1):
            line = line.rstrip()
            if not line or line.startswith("#"):
                continue
            fields = line.split(None, 2)
            kind = fields[0]
            if kind == "allow-path" and len(fields) == 2:
                self.paths.append(glob_regex(fields[1]))
            elif kind == "define" and len(fields) == 3:
                defines[fields[1]] = expand(fields[2], number)
            elif kind in ("strip", "block", "allow-phrase") and len(fields) == 3:
                rule = (fields[1], compile_(fields[2], number))
                {"strip": self.strip, "block": self.block, "allow-phrase": self.allow}[
                    kind
                ].append(rule)
            elif kind == "site-allow" and len(fields) == 3:
                self.site.append((glob_regex(fields[1]), compile_(fields[2], number)))
            else:
                raise Fatal("%s:%d: not a rule: %s" % (path, number, line))

    def path_allowed(self, path):
        return any(rx.search(path) for rx in self.paths)

    def site_allow(self, path):
        return [("site", rx) for where, rx in self.site if where.search(path)]

    def scan(self, text, extra_allow=(), skip_encoded=True):
        """Return (line number, rule id, strippable, excerpt) for each violation."""

        def blank(m):
            return re.sub(r"[^\n]", " ", m.group(0))

        masked = text
        if skip_encoded:
            masked = ENCODED.sub(blank, masked)
        for _, rx in self.allow + list(extra_allow):
            masked = rx.sub(blank, masked)
        hits = []
        for number, (line, mline) in enumerate(
            zip(text.split("\n"), masked.split("\n")), 1
        ):
            stripped = [rid for rid, rx in self.strip if rx.search(mline)]
            if stripped:
                hits.append((number, stripped[0], True, line.strip()))
                continue
            for rid, rx in self.block:
                for m in rx.finditer(mline):
                    hits.append((number, rid, False, line[m.start() : m.end()]))
        return hits


# A Markdown horizontal rule. Directly under text, a line of dashes underlines a heading,
# so footer_rule takes a rule only after a blank line or at the start.
RULE_LINE = re.compile(r" {0,3}(?:(?:-[ \t]*){3,}|(?:\*[ \t]*){3,}|(?:_[ \t]*){3,})")


def strip_lines(text, hits):
    """Return text without the lines of strippable hits, blank runs then collapsed and
    trailing ones trimmed. A rule left last that separated a stripped footer goes too
    (footer_rule). The return value ends with a newline if text does."""
    drop = {number for number, _, strippable, _ in hits if strippable}
    if not drop:
        return text
    lines = text.split("\n")
    kept = []
    for number, line in enumerate(lines, 1):
        if number in drop:
            continue
        if line.strip() == "" and (not kept or kept[-1][1].strip() == ""):
            continue
        kept.append((number, line))
    while kept and kept[-1][1].strip() == "":
        kept.pop()
    if kept and footer_rule(lines, kept[-1][0], drop):
        kept.pop()
        while kept and kept[-1][1].strip() == "":
            kept.pop()
    kept = [line for _, line in kept]
    return "\n".join(kept) + ("\n" if kept and text.endswith("\n") else "")


def footer_rule(lines, number, drop):
    """Whether line `number` is a horizontal rule whose next line that is not blank is
    dropped: the separator of a stripped footer."""
    if not RULE_LINE.fullmatch(lines[number - 1].rstrip()):
        return False
    if number > 1 and lines[number - 2].strip() != "":
        return False
    after = [n for n in range(number + 1, len(lines) + 1) if lines[n - 1].strip() != ""]
    return bool(after) and after[0] in drop


class Report:
    def __init__(self):
        self.count = 0

    def hits(self, where, hits, lines=None, numbered=True):
        for number, rid, strippable, excerpt in hits:
            if lines is not None and number not in lines:
                continue
            if len(excerpt) > 80:
                excerpt = excerpt[:77] + "..."
            kind = "strippable line" if strippable else "blocked"
            at = "%s:%d" % (where, number) if numbered else where
            print('%s: %s: %s, %s: "%s"' % (PROG, at, rid, kind, excerpt))
            self.count += 1


def git(*args):
    p = subprocess.run(("git",) + args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode != 0:
        raise Fatal(
            "git %s failed: %s"
            % (" ".join(args), p.stderr.decode(errors="replace").strip())
        )
    return p.stdout


class Blobs:
    """Blob contents through one `git cat-file --batch`."""

    def __init__(self):
        self.p = subprocess.Popen(
            ("git", "cat-file", "--batch"), stdin=subprocess.PIPE, stdout=subprocess.PIPE
        )

    def read(self, sha):
        self.p.stdin.write(sha.encode() + b"\n")
        self.p.stdin.flush()
        header = self.p.stdout.readline().split()
        if len(header) != 3:
            raise Fatal("git cat-file cannot read object %s" % sha)
        data = self.p.stdout.read(int(header[2]) + 1)
        return data[:-1]


def decode(data):
    """Return the text of data, or None for binary content."""
    if b"\0" in data[:8000]:
        return None
    return data.decode("utf-8", errors="replace")


def check_identity(rules, report, label, name, email):
    report.hits(label + " name", rules.scan(name, skip_encoded=False), numbered=False)
    report.hits(label + " email", rules.scan(email, skip_encoded=False), numbered=False)


def parse_ident(ident):
    m = re.match(r"^(.*?) ?<([^>]*)>", ident)
    if not m:
        raise Fatal("not an identity: %s" % ident)
    return m.group(1), m.group(2)


def added_lines(old, new):
    """Line numbers in blob new that `git diff` shows as added relative to blob old."""
    lines = set()
    diff = git("diff", "--no-color", "--no-ext-diff", "--no-textconv", "-U0", old, new)
    for line in diff.split(b"\n"):
        m = re.match(rb"^@@ -\S+ \+(\d+)(?:,(\d+))? @@", line)
        if m:
            start, length = int(m.group(1)), int(m.group(2) or 1)
            lines.update(range(start, start + length))
    return lines


def check_records(rules, report, blobs, label, raw):
    """Check what each raw record of `git diff-* -r -z` (without renames) adds."""
    fields = raw.split(b"\0")
    seen = set()
    for meta, path in zip(fields[0::2], fields[1::2]):
        if not meta:
            continue
        _, new_mode, old, new, _ = meta.decode().lstrip(":").split(" ")
        path = path.decode("utf-8", errors="replace")
        if (path, old, new) in seen:
            continue
        seen.add((path, old, new))
        report.hits(
            "%s: %s (path)" % (label, path), rules.scan(path, skip_encoded=False),
            numbered=False,
        )
        if new_mode == "160000" or set(new) == {"0"} or rules.path_allowed(path):
            continue
        text = decode(blobs.read(new))
        if text is None:
            continue
        lines = None if set(old) == {"0"} else added_lines(old, new)
        report.hits("%s: %s" % (label, path), rules.scan(text), lines)


def comment_lines(text):
    """Line numbers git drops from a commit message: comments and all below scissors."""
    p = subprocess.run(
        ("git", "config", "--get", "core.commentChar"),
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
    )
    char = p.stdout.decode().strip()
    if p.returncode != 0 or char in ("", "auto"):
        char = "#"
    scissors = char + " ------------------------ >8 ------------------------"
    lines = set()
    below = False
    for number, line in enumerate(text.split("\n"), 1):
        below = below or line == scissors
        if below or line.startswith(char):
            lines.add(number)
    return lines


def read_text(path):
    try:
        with open(path, encoding="utf-8", errors="replace", newline="") as f:
            return f.read()
    except OSError as e:
        raise Fatal("cannot read %s: %s" % (path, e.strerror))


def strip_file(rules, path, text):
    hits = rules.scan(text)
    stripped = strip_lines(text, hits)
    if stripped != text:
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write(stripped)
        removed = sum(1 for h in hits if h[2])
        print("%s: %s: stripped %d line(s)" % (PROG, path, removed), file=sys.stderr)
    return stripped


def run(args):
    if not args:
        raise Fatal(None)
    rules = Rules(RULES)
    report = Report()
    form, rest = args[0], args[1:]
    subject = None
    if form == "--text" and len(rest) in (1, 2) and rest[1:] in ([], ["--strip"]):
        text = read_text(rest[0])
        if rest[1:]:
            text = strip_file(rules, rest[0], text)
        report.hits(rest[0], rules.scan(text))
    elif form == "--message" and len(rest) == 1:
        text = strip_file(rules, rest[0], read_text(rest[0]))
        lines = set(range(1, text.count("\n") + 2)) - comment_lines(text)
        report.hits(rest[0], rules.scan(text), lines)
    elif form == "--identity" and len(rest) == 2:
        check_identity(rules, report, "identity", rest[0], rest[1])
    elif form == "--branch" and len(rest) == 1:
        name = rest[0]
        if name.startswith("refs/heads/"):
            name = name[len("refs/heads/") :]
        report.hits("branch " + name, rules.scan(name, skip_encoded=False), numbered=False)
    elif form == "--tree" and len(rest) <= 1:
        rev = rest[0] if rest else "HEAD"
        if rev.startswith("-"):
            raise Fatal(None)
        subject = rev
        p = subprocess.run(
            ("git", "rev-parse", "--verify", "--quiet", rev + "^{tree}"),
            stdout=subprocess.PIPE,
        )
        if p.returncode != 0:
            raise Fatal("rev %s does not name a commit or tree" % rev)
        tree = p.stdout.decode().strip()
        blobs = Blobs()
        entries = git("ls-tree", "-r", "-z", "--full-tree", tree).split(b"\0")
        for entry in entries:
            if not entry:
                continue
            meta, path = entry.split(b"\t", 1)
            _, kind, sha = meta.decode().split(" ")
            path = path.decode("utf-8", errors="replace")
            report.hits(
                "%s: %s (path)" % (rev, path), rules.scan(path, skip_encoded=False),
                numbered=False,
            )
            if kind != "blob" or rules.path_allowed(path):
                continue
            text = decode(blobs.read(sha))
            if text is not None:
                report.hits("%s: %s" % (rev, path), rules.scan(text))
    elif form == "--introduced" and rest:
        commits = git("rev-list", "--reverse", *rest).decode().split()
        subject = "%d commit(s)" % len(commits)
        blobs = Blobs()
        for commit in commits:
            short = git("rev-parse", "--short", commit).decode().strip()
            raw = git("cat-file", "commit", commit).decode("utf-8", errors="replace")
            header, _, message = raw.partition("\n\n")
            for line in header.split("\n"):
                role, _, ident = line.partition(" ")
                if role in ("author", "committer"):
                    label = "%s: %s" % (short, role)
                    check_identity(rules, report, label, *parse_ident(ident))
            report.hits(short + ": message", rules.scan(message))
            raw = git(
                "diff-tree", "-r", "-m", "--root", "--no-renames", "--no-commit-id",
                "--diff-filter=d", "-z", commit,
            )
            check_records(rules, report, blobs, short, raw)
    elif form == "--staged" and not rest:
        p = subprocess.run(
            ("git", "rev-parse", "--verify", "--quiet", "HEAD^{commit}"),
            stdout=subprocess.PIPE,
        )
        base = p.stdout.decode().strip() if p.returncode == 0 else None
        if base is None:
            base = git("hash-object", "-t", "tree", "/dev/null").decode().strip()
        for role in ("author", "committer"):
            ident = git("var", "GIT_%s_IDENT" % role.upper()).decode("utf-8", "replace")
            check_identity(rules, report, "staged: " + role, *parse_ident(ident))
        raw = git(
            "diff-index", "--cached", "-r", "-z", "--no-renames", "--diff-filter=d", base
        )
        check_records(rules, report, Blobs(), "staged", raw)
    elif form == "--site" and len(rest) == 1:
        root = rest[0]
        if not os.path.isdir(root):
            raise Fatal("%s is not a directory" % root)
        for top, dirs, files in os.walk(root):
            dirs[:] = sorted(d for d in dirs if d != ".git")
            for name in sorted(files):
                full = os.path.join(top, name)
                path = os.path.relpath(full, root).replace(os.sep, "/")
                report.hits(
                    path + " (path)", rules.scan(path, skip_encoded=False), numbered=False
                )
                if os.path.islink(full) or rules.path_allowed(path):
                    continue
                with open(full, "rb") as f:
                    text = decode(f.read())
                if text is not None:
                    report.hits(path, rules.scan(text, rules.site_allow(path)))
    else:
        raise Fatal(None)

    label = (subject + ": ") if subject else ""
    if report.count:
        print("%s: %s%d violation(s)" % (PROG, label, report.count), file=sys.stderr)
        return 1
    print("%s: %sno violation" % (PROG, label))
    return 0


def main():
    try:
        return run(sys.argv[1:])
    except Fatal as e:
        print("%s: %s" % (PROG, e.args[0]) if e.args[0] else USAGE, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
