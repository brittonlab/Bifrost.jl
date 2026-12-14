#!/usr/bin/env python3
r"""Write paper/link-anchors.tex, the table behind the links of a paper's annotated edition.

A paper under publications/ marks a passage with the Bifrost definition, test or figure
notebook behind it (publications/tools/link-marks.tex). Every link goes into the Bifrost
manual, at one base URL; only the manual links to the source. Each mark resolves through
the manual's objects.inv:

    \src[hint]{name}, \eqsrc, \srclink, \docapi, \doclink
        the docstring entry of `name`, whose "source" link opens the definition
    \docsec[label]{name}, \eqdocsec
        the manual section with Documenter label `label`; `name`, the definition the
        section describes, must be bound in Bifrost or one of its submodules
    \srctest[fragment]{file.jl}
        the entry of the paper's Tests page for the one @testset of test/file.jl whose
        title holds `fragment`, labelled <paper>-test-<file stem>-<slug of fragment>
    \srcdemo{name.jl}
        the notebook named in docs-pages.toml, at notebooks/<name>.html relative to
        the paper's figure list

The slug of a fragment is the fragment in lowercase, with every run of characters other
than a-z and 0-9 replaced by one "-", and "-" trimmed from both ends. The docs build
writes the labels of the Tests page by the same rule, `_test_label` in
docs/publication-labels.jl; where the two differ, the label is missing from the inventory.

A hint picks one documented method of a name. A hint that is the method's signature as
the inventory lists it, `Fiber, Real` for `generator_K-Tuple{Fiber, Real}`, picks it
exactly. Otherwise a hint `var::Type` picks the methods whose signature holds `Type` as a
whole word, and `struct` picks the type's own docstring. Several names, separated by
commas, take no hint.

The marks are read from paper/main.tex after \begin{document}, every file it inputs, and
paper/figures/*.tikz, without comments. Either every mark resolves and the table is
written, or the script exits non-zero, lists each mark that does not resolve with its
file and line, and leaves no table.

    python3 publications/tools/link-anchors.py PAPER --inventory INV --base URL
        [--html SITE] [--check]
                                  [--release-line vX.Y]
    python3 publications/tools/link-anchors.py PAPER --removed-since REV

PAPER is the paper's folder, publications/<paper>. INV is the path or URL of the
objects.inv, and URL the address of the manual it describes, ending in "/". `--html`
checks that each linked page exists under SITE and holds the requested fragment, if any.
`--release-line` stops unless the inventory is of that minor version. `--removed-since`
lists the marks the paper had at git revision REV and has lost, and fails if there are
any: a mark is removed only by a person.
"""

import argparse
import html.parser
import os
import re
import subprocess
import sys
import tomllib
import urllib.parse
import urllib.request
import zlib
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

MARK = re.compile(r"\\(filelink|srclink|srctest|srcdemo|eqsrc|src|doclink|docapi|docseclink|docsec|eqdocsec)"
                  r"(?:\[([^\]]*)\])?\{([^}]*)\}")
API_MARKS = ("src", "eqsrc", "srclink", "docapi", "doclink")
SECTION_MARKS = ("docsec", "eqdocsec", "docseclink")
# An inline mark closes its sentence.
INLINE_MARKS = ("src", "docapi", "docsec")
TEST_FILE = re.compile(r"[A-Za-z0-9_.-]+\.jl")
NAME = re.compile(r"(?:[^\W\d]|∂)(?:\w|∂)*!?")
HINT = re.compile(r"[A-Za-z0-9_:.!, -]+")
# A label goes into TeX as it is: no backslash, brace, bracket, #, %, $, ~ or space.
LABEL = re.compile(r"[^\\{}\[\]#%$~\s]+")
INPUT = re.compile(r"\\input\{([^{}]+)\}")
ENTRY = re.compile(r"(.+?)\s+(\S+:\S+)\s+(-?\d+)\s+(\S*)\s+(.*)")
GREEK = dict(zip("αβγδεζηθικλμνξπρστυφχψωςϑϱϖϰϵϕΓΔΘΛΞΠΣΥΦΨΩ", (
    "alpha beta gamma delta varepsilon zeta eta theta iota kappa lambda mu nu xi pi rho "
    "sigma tau upsilon varphi chi psi omega varsigma vartheta varrho varpi varkappa "
    "epsilon phi Gamma Delta Theta Lambda Xi Pi Sigma Upsilon Phi Psi Omega").split()))
MATH = {**{c: f"\\{name}" for c, name in GREEK.items()}, "∂": r"\partial",
        **{c: f"_{{{digit}}}" for digit, c in enumerate("₀₁₂₃₄₅₆₇₈₉")}}
# Greek letters with no math macro, because they look like these Latin ones.
LATIN = dict(zip("ΑΒΕΖΗΙΚΜΝΟΡΤΧο", "ABEZHIKMNOPTXo"))
# Reports the definitions of Bifrost and its submodules that the arguments do not name:
# a binding the module owns, or a function with a method defined there.
BOUND_NAMES_JL = r"""
using Bifrost
modules = [Bifrost]
for m in modules, n in names(m; all = true)
    v = isdefined(m, n) ? getfield(m, n) : nothing
    v isa Module && v ∉ modules && parentmodule(v) === m && push!(modules, v)
end
for name in ARGS
    s = Symbol(name)
    bound = any(modules) do m
        isdefined(m, s) || return false
        v = getfield(m, s)
        Base.which(m, s) in modules ||
            v isa Function && any(method -> method.module in modules, methods(v))
    end
    bound || println(name)
end
"""


@dataclass(frozen=True)
class Mark:
    kind: str
    key: str  # the hint, label or title fragment; "" for none
    name: str  # one name; for a section mark, its names as written
    where: str  # paper file and line of the first use

    def __str__(self):
        key = f"[{self.key}]" if self.key else ""
        return f"\\{self.kind}{key}{{{self.name}}}"


@dataclass
class MarkError(Exception):
    mark: Mark
    problem: str
    candidates: tuple = ()

    def __str__(self):
        lines = [f"{self.mark.where}: {self.mark}: {self.problem}"]
        lines += [f"    {candidate}" for candidate in self.candidates]
        return "\n".join(lines)


def slug(fragment):
    """Return the slug of a test title fragment."""
    return re.sub(r"[^a-z0-9]+", "-", fragment.lower()).strip("-")


def test_label(paper, file, fragment):
    """Return the label of a test's entry on the Tests page of `paper`.

    docs/publication-labels.jl writes the label with the same rule, `_test_label`.
    """
    return f"{paper}-test-{Path(file).stem}-{slug(fragment)}"


def shown(mark, name):
    """Return the TeX that sets `name` on its button."""
    name = "".join(LATIN.get(c, c) for c in name)
    missing = sorted({c for c in name if not c.isascii() and c not in MATH})
    if missing:
        codes = ", ".join(f"{c} (U+{ord(c):04X})" for c in missing)
        raise MarkError(mark, f"no TeX for {codes}")
    pieces, piece, in_math = [], "", False
    for c in name:
        if (c in MATH) != in_math:
            piece, in_math = piece + "$", not in_math
        piece += MATH.get(c, "\\_" if c == "_" else c)
        if c in "_-" and piece != "\\_":  # no break after a leading underscore
            pieces.append(piece)
            piece = ""
    pieces.append(piece + "$" * in_math)
    tex = "\\srcbreak".join(f"\\srcpiece{{{p}}}" for p in pieces if p)
    return tex.replace("}_{", "")  # x₁₂ is one subscript, not two


def marked_lines(path, text):
    """Yield (line number, code) for the lines of a paper file that may hold marks.

    `path` is relative to the paper's folder; the preamble of paper/main.tex is skipped.
    """
    in_body = path != "paper/main.tex"
    for number, line in enumerate(text.splitlines(), 1):
        in_body = in_body or r"\begin{document}" in line
        if in_body:
            yield number, re.sub(r"(?<!\\)%.*", "", line)


def paper_files(root):
    """Return the paper's files that may hold marks, relative to `root`.

    paper/main.tex, every file it inputs, recursively, and the TikZ figures.
    """
    found, queue = [], ["paper/main.tex"]
    while queue:
        path = queue.pop(0)
        if path in found:
            continue
        found.append(path)
        for number, code in marked_lines(path, (root / path).read_text()):
            for target in INPUT.findall(code):
                tex = f"paper/{target}"
                tex = tex if Path(tex).suffix else f"{tex}.tex"
                if not (root / tex).is_file():
                    raise SystemExit(f"{path}:{number}: \\input{{{target}}}: {tex} does "
                                     "not exist; render.sh writes the generated inputs")
                queue.append(tex)
    tikz = sorted(p.relative_to(root).as_posix()
                  for p in (root / "paper" / "figures").glob("*.tikz"))
    return found + [p for p in tikz if p not in found]


def marks(root, paths=None):
    """Return every mark of the paper once, in order of first use, and the errors."""
    seen, errors = {}, []
    for path in paper_files(root) if paths is None else paths:
        for number, code in marked_lines(path, (root / path).read_text()):
            for found in MARK.finditer(code):
                kind, key, names = found.groups()
                key = key or ""
                where = f"{path}:{number}"
                rest = MARK.sub("", code[found.end():])
                whole = Mark(kind, key, names, where)
                try:
                    if kind in INLINE_MARKS and not rest.startswith("."):
                        raise MarkError(whole, "an inline mark closes its sentence; put it "
                                               "before the period")
                    if kind == "filelink":
                        if key or not re.fullmatch(r"[A-Za-z0-9_-]+\.(?:jl|toml)", names):
                            raise MarkError(whole, "names one source file, without a hint")
                    if kind in SECTION_MARKS:
                        if not LABEL.fullmatch(key):
                            raise MarkError(whole, f"\\{kind} needs a section label in "
                                                   "brackets")
                        if not all(NAME.fullmatch(n) for n in names.split(",")):
                            raise MarkError(whole, "not Julia names, separated by commas")
                        seen.setdefault(Mark(kind, key, names, ""), where)
                        continue
                    if key and ("," in names or not HINT.fullmatch(key)):
                        raise MarkError(whole, "a hint goes with one name and may hold "
                                               "only letters, digits, spaces and _:.!,-")
                    for name in names.split(","):
                        mark = Mark(kind, key, name, where)
                        if kind == "srcdemo" and (key or not TEST_FILE.fullmatch(name)):
                            raise MarkError(mark, "names notebook files, with no hint")
                        if kind == "srctest" and not (key and TEST_FILE.fullmatch(name)):
                            raise MarkError(mark, "names a test file and, in brackets, "
                                                  "part of a testset title")
                        if kind in API_MARKS and not NAME.fullmatch(name):
                            raise MarkError(mark, "not a Julia name")
                        seen.setdefault(Mark(kind, key, name, ""), where)
                except MarkError as error:
                    errors.append(error)
    return [Mark(m.kind, m.key, m.name, where) for m, where in seen.items()], errors


def read_inventory(path):
    """Return the project version and [(name, role, uri)] of a Sphinx inventory, v2."""
    if re.match(r"https?://", str(path)):
        with urllib.request.urlopen(str(path)) as response:
            data = response.read()
    else:
        data = Path(path).read_bytes()
    if not data.startswith(b"# Sphinx inventory version 2"):
        raise SystemExit(f"{path} is not a Sphinx inventory, version 2")
    header_end = 0
    for _ in range(4):
        header_end = data.index(b"\n", header_end) + 1
    version = re.search(rb"^# Version: (\S+)$", data[:header_end], re.M)
    entries = []
    for line in zlib.decompress(data[header_end:]).decode().splitlines():
        found = ENTRY.fullmatch(line)
        if found is None:
            raise SystemExit(f"{path}: unreadable inventory line {line!r}")
        name, role, _, uri, _ = found.groups()
        entries.append((name, role, uri.replace("$", urllib.parse.quote(name, safe=""))
                        if uri.endswith("$") else uri))
    return (version.group(1).decode() if version else ""), entries


def resolve_api(entries, mark):
    """Return the address of the one docstring entry of `mark.name` its hint picks.

    An entry is `Module.name` for the docstring of a binding or a type, and
    `Module.name-Tuple{...}` for that of a method.
    """
    found = []
    for entry, role, uri in entries:
        binding, _, signature = entry.partition("-")
        # Documenter appends the page slug to a cross-listed binding or method.
        # Only its canonical entry is a target for a paper link.
        if re.search(r"(?:^|\}-)[\w-]+$", signature):
            continue
        if role.startswith("jl:") and (binding == mark.name or
                                       binding.endswith("." + mark.name)):
            found.append((entry, signature, uri))
    chosen = found
    if mark.key == "struct":
        chosen = [f for f in found if not f[1]]
    elif mark.key:
        word = re.compile(rf"(?<![\w.]){re.escape(mark.key.split('::')[-1])}(?![\w])")
        chosen = ([f for f in found if f[1] == f"Tuple{{{mark.key}}}"] or
                  [f for f in found if word.search(f[1])])
    if len(chosen) != 1:
        hint = f" the hint {mark.key!r}" if mark.key else ""
        raise MarkError(mark, f"{len(chosen)} of {len(found)} docstrings match{hint}",
                        tuple(entry for entry, _, _ in found))
    return chosen[0][2]


def resolve_label(entries, mark, label):
    found = [uri for name, role, uri in entries if role == "std:label" and name == label]
    if len(found) != 1:
        raise MarkError(mark, f"{len(found)} sections labelled {label!r} in the inventory")
    return found[0]


def resolve_notebook(paper, entries, sources, mark):
    """Locate a figure notebook beside the paper page in a served or local manual."""
    figures = resolve_label(entries, mark, f"{paper}-figures")
    count = sum(path.name == mark.name for path in sources)
    if count != 1:
        raise MarkError(mark, f"{count} sources named {mark.name!r} "
                              "in docs-pages.toml")
    return urllib.parse.urljoin(figures, f"notebooks/{Path(mark.name).stem}.html")


def unbound(root, names):
    """Return the names, of `names`, that no definition of Bifrost carries."""
    if not names:
        return set()
    env = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "WAYLAND_DISPLAY")}
    done = subprocess.run([env.get("JULIA_BIN", "julia"), "--startup-file=no",
                           f"--project={root}", "-e", BOUND_NAMES_JL, *sorted(names)],
                          capture_output=True, text=True, env=env)
    if done.returncode:
        raise SystemExit(f"loading Bifrost in {root} failed:\n{done.stderr}")
    return set(done.stdout.split())


def resolve(root, entries, marks):
    """Return a table row (kind, name, qualifier, shown, uri) for each mark, and errors."""
    paper = root.name
    names = {n for m in marks if m.kind in SECTION_MARKS for n in m.name.split(",")}
    missing = unbound(root, names)
    if any(mark.kind in ("srcdemo", "filelink") for mark in marks):
        manifest = tomllib.loads((root / "docs-pages.toml").read_text())
        sources = {Path(row["source"]) for row in manifest["float"]}
    rows, errors = [], []
    for mark in marks:
        try:
            if mark.kind in API_MARKS:
                rows.append(("api", mark.name, mark.key, shown(mark, mark.name),
                             resolve_api(entries, mark)))
            elif mark.kind in SECTION_MARKS:
                absent = [n for n in mark.name.split(",") if n in missing]
                if absent:
                    raise MarkError(mark, f"{', '.join(absent)}: no definition in Bifrost "
                                          "or its submodules")
                rows.append(("sec", mark.key, "", "\\srcpiece{docs}",
                             resolve_label(entries, mark, mark.key)))
            elif mark.kind == "filelink":
                if mark.name not in manifest.get("source_files", {}):
                    raise MarkError(mark, "source is absent from docs-pages.toml")
                page = resolve_label(entries, mark, f"{paper}-figures")
                uri = urllib.parse.urljoin(page, f"sources/{mark.name}")
                rows.append(("file", mark.name, "", "", uri))
            elif mark.kind == "srctest":
                label = test_label(paper, mark.name, mark.key)
                rows.append(("test", mark.name, mark.key, "\\srcpiece{test}",
                             resolve_label(entries, mark, label)))
            else:
                rows.append(("demo", mark.name, "", shown(mark, mark.name),
                             resolve_notebook(paper, entries, sources, mark)))
        except MarkError as error:
            errors.append(error)
    return sorted(set(rows)), errors


def table(base, rows):
    lines = ["% Generated by publications/tools/link-anchors.py from the marks in the "
             "paper.\n% Do not edit by hand.",
             f"\\linkbase{{{tex_url(base)}}}"]
    for kind, name, qualifier, button, uri in rows:
        key = f"[{qualifier}]" if qualifier else ""
        lines.append(f"\\linkanchor{key}{{{kind}}}{{{name}}}{{{button}}}"
                     f"{{{tex_url(uri)}}}")
    return "\n".join(lines) + "\n"


def tex_url(url):
    """Return `url` as TeX reads it into \\href: % and # would end or break it."""
    return url.replace("%", "\\%").replace("#", "\\#")


class Ids(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        self.ids.update(value for key, value in attrs if key == "id")


def check_html(site, rows):
    """Return the rows whose page or fragment is absent under `site`."""
    missing, pages = [], {}
    for kind, name, qualifier, _, uri in rows:
        page, _, fragment = uri.partition("#")
        path = Path(site) / urllib.parse.unquote(page)
        path = path / "index.html" if path.is_dir() or not path.suffix else path
        if not path.is_file():
            missing.append(f"{kind} {name} [{qualifier}] -> {uri}")
            continue
        if not fragment:
            continue
        if path not in pages:
            parser = Ids()
            parser.feed(path.read_text())
            pages[path] = parser.ids
        if urllib.parse.unquote(fragment) not in pages[path]:
            missing.append(f"{kind} {name} [{qualifier}] -> {uri}")
    return missing


def tally(texts):
    """Count the marks of paper files, given as (path, text), by (kind, key, name)."""
    counts = Counter()
    for path, text in texts:
        for _, code in marked_lines(path, text):
            for kind, key, names in MARK.findall(code):
                single = kind in SECTION_MARKS
                counts.update((kind, key, name)
                              for name in ([names] if single else names.split(",")))
    return counts


def removed_since(root, revision):
    """Return the marks the paper had at git `revision` and no longer has.

    A source mark (\\src, \\eqsrc, \\srclink) that became a documentation mark naming the
    same code was converted, not removed, and is not returned.
    """
    def git(*args):
        return subprocess.run(["git", "-C", str(root), *args], check=True,
                              capture_output=True, text=True).stdout

    def marked(paths):
        return [p for p in paths if p.endswith((".tex", ".tikz", ".jl"))]

    then = tally((p, git("show", f"{revision}:./{p}"))
                 for p in marked(git("ls-tree", "-r", "--name-only", revision, "--", ".")
                                 .splitlines()))
    listed = git("ls-files", "--cached", "--others", "--exclude-standard", "--", ".")
    now = tally((p, (root / p).read_text())
                for p in marked(listed.splitlines()) if (root / p).is_file())
    removed = then - now

    def documented(counts):
        return Counter(name for (kind, _, names), n in counts.items()
                       if kind in ("docapi", "doclink") + SECTION_MARKS
                       for name in names.split(",") for _ in range(n))

    converted = documented(now) - documented(then)
    for key in sorted(removed):
        kind, _, name = key
        if kind in ("src", "eqsrc", "srclink"):
            moved = min(removed[key], converted[name])
            removed[key] -= moved
            converted[name] -= moved
    return +removed


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("paper", type=Path, help="the paper's folder, publications/<paper>")
    parser.add_argument("--inventory", help="path or URL of the manual's objects.inv")
    parser.add_argument("--base", help="the manual's address, ending in /")
    parser.add_argument("--release-line", metavar="vX.Y",
                        help="stop unless the inventory is of this minor version")
    parser.add_argument("--html", type=Path, metavar="SITE",
                        help="also check each anchor against the built pages under SITE")
    parser.add_argument("--check", action="store_true",
                        help="fail if paper/link-anchors.tex is stale; write nothing")
    parser.add_argument("--removed-since", metavar="REV",
                        help="fail if a mark present at git revision REV is gone")
    args = parser.parse_args()
    root = args.paper.resolve()
    out = root / "paper" / "link-anchors.tex"

    if args.removed_since:
        removed = removed_since(root, args.removed_since)
        for (kind, key, name), count in sorted(removed.items()):
            print(f"removed: {Mark(kind, key, name, '')}" +
                  (f"  (x{count})" if count > 1 else ""))
        if removed:
            raise SystemExit(f"{sum(removed.values())} marks removed since "
                             f"{args.removed_since}; a mark is removed only by a person")
        return

    if not (args.inventory and args.base and args.base.endswith("/")):
        parser.error("give --inventory and --base, which ends in /")
    if not args.check:
        out.unlink(missing_ok=True)
    version, entries = read_inventory(args.inventory)
    if args.release_line and not (f"v{version}" + ".").startswith(args.release_line + "."):
        raise SystemExit(f"{args.inventory} is of version {version}, not of the "
                         f"{args.release_line} line; a manual built here takes its "
                         "version from Bifrost's Project.toml")
    found, errors = marks(root)
    rows, unresolved = resolve(root, entries, found)
    errors += unresolved
    if errors:
        raise SystemExit(f"{len(errors)} marks do not resolve:\n" +
                         "\n".join(str(e) for e in errors))
    folders = [uri for kind, *_, uri in rows
               if kind != "file" and not uri.partition("#")[0].endswith(".html")]
    if args.base.startswith("file://") and folders:
        raise SystemExit(f"the manual at {args.base} was built to be served: "
                         f"{len(folders)} of its addresses name a folder, {folders[0]} "
                         "for one, which opens no page as a file. Build it for local "
                         "files, as a paper's paper/tools/render.sh does")
    if args.html:
        missing = check_html(args.html, rows)
        if missing:
            raise SystemExit("anchors absent from the built pages:\n  " +
                             "\n  ".join(missing))
    text = table(args.base, rows)
    if args.check:
        if not out.is_file() or out.read_text() != text:
            raise SystemExit(f"{out} is stale; run the paper's paper/tools/render.sh")
        print(f"{out.relative_to(root)} is current: {len(rows)} links")
        return
    out.write_text(text)
    print(f"wrote {out.relative_to(root)}: {len(rows)} links into {args.base}")


if __name__ == "__main__":
    main()
