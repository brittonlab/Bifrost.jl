#!/usr/bin/env python3
"""Check every link of the posted PDFs of the papers under publications/.

    python3 publications/tools/check-posted-pdfs.py manual --manual DIR
        --path PATH [--path PATH]... RECORD...
    python3 publications/tools/check-posted-pdfs.py network [--path PATH]... RECORD...

A RECORD is a paper's posted.toml, with one entry for each annotated PDF of the paper that
is posted:

    [[posted]]
    pdf = "https://arxiv.org/pdf/2612.01234v1"
    tag = "v1.0.0"
    retired = ["https://brittonlab.github.io/Bifrost.jl-docs/v1.0/numerics/#Old-name"]

`pdf` is the address of the PDF on arXiv, its version included, or, in a rehearsal, a
file:// address; `tag` is the release tag the PDF was built from; `retired`, which may be
left out, lists links of the PDF broken on purpose, which are not checked. A malformed
entry stops either stage, naming the record and the entry, and a retired link the PDF
does not hold fails it.

Each stage reads the links of each PDF from the PDF itself, downloaded. A PATH is a folder
of the manual's site that a publish rewrites: v1.0.3 and v1.0 for the release v1.0.3,
draft for an untagged commit. `manual` opens each link into a PATH in DIR, the manual
about to be published, and exits non-zero, naming the paper, the PDF and each broken
link, if one does not land on its anchor. `network` opens every other link: a page of the
manual's site, anchor included; a DOI, through the handle API of doi.org; any other http
or https address. It does not open a mailto link, and fails on a link of any other
scheme. It lists each link that fails, and each PDF that cannot be downloaded, and then
exits non-zero. Requests are made one at a time, as check-pdf-links.py makes them.
"""

import argparse
import importlib.util
import json
import re
import sys
import tempfile
import tomllib
import urllib.parse
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "check_pdf_links", Path(__file__).with_name("check-pdf-links.py"))
pdf_links = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pdf_links)

SITE = pdf_links.SITE
ARXIV_PDF = re.compile(r"https://arxiv\.org/pdf/[0-9]{4}\.[0-9]{4,5}v[1-9][0-9]*")
# MANUAL_RELEASE_TAG of docs/manual-version.jl.
RELEASE_TAG = re.compile(r"v(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)")
FOLDER = re.compile(r"[A-Za-z0-9._-]+")
ENTRY_KEYS = ("pdf", "tag", "retired")
DOI_HOSTS = ("doi.org", "dx.doi.org", "www.doi.org")
HANDLES = "https://doi.org/api/handles/"
# What a link is: into a folder a publish rewrites; elsewhere on the manual's site; a DOI;
# another http or https address; an email address; any other scheme.
KINDS = ("manual", "site", "doi", "web", "mail", "other")


@dataclass(frozen=True)
class Posted:
    record: str  # the posted.toml, as given
    number: int  # the entry's place in the record, from 1
    paper: str
    pdf: str
    tag: str
    retired: tuple = ()

    def __str__(self):
        return f"{self.paper}: posted PDF {self.pdf}, built from {self.tag}"


@dataclass
class RecordError(Exception):
    record: str
    number: int  # the entry, from 1; 0 for the record as a whole
    problem: str

    def __str__(self):
        entry = f"entry {self.number}: " if self.number else ""
        return f"{self.record}: {entry}{self.problem}"


@dataclass(frozen=True)
class Link:
    kind: str  # one of KINDS
    uri: str
    folder: str = ""  # of a "manual" link: the PATH it is under
    doi: str = ""  # of a "doi" link


def parse_record(text, record, paper):
    """Return the entries of the posted.toml `record` of `paper`, whose text is `text`."""
    try:
        data = tomllib.loads(text)
    except tomllib.TOMLDecodeError as error:
        raise RecordError(record, 0, f"not TOML: {error}") from None
    for key in data:
        if key != "posted":
            raise RecordError(record, 0, f"unknown key {key!r}; an entry is a [[posted]] "
                                         "table")
    tables = data.get("posted", [])
    if not isinstance(tables, list):
        raise RecordError(record, 0, "posted is not a list of [[posted]] tables")
    entries = []
    for number, table in enumerate(tables, 1):
        def fail(problem):
            raise RecordError(record, number, problem)
        if not isinstance(table, dict):
            fail("not a [[posted]] table")
        for key in table:
            if key not in ENTRY_KEYS:
                fail(f"unknown key {key!r}")
        pdf, tag = table.get("pdf"), table.get("tag")
        retired = table.get("retired", [])
        if not isinstance(pdf, str) or not (ARXIV_PDF.fullmatch(pdf) or
                                            pdf.startswith("file://")):
            fail(f"pdf = {pdf!r} is not the address of a PDF on arXiv with its version, "
                 "https://arxiv.org/pdf/<id>v<n>, nor a file:// address")
        if not isinstance(tag, str) or not RELEASE_TAG.fullmatch(tag):
            fail(f"tag = {tag!r} is not a release tag vX.Y.Z")
        if not (isinstance(retired, list) and all(isinstance(r, str) for r in retired)):
            fail("retired is not a list of addresses")
        if len(set(retired)) != len(retired):
            fail("retired names a link twice")
        if any(entry.pdf == pdf for entry in entries):
            fail(f"{pdf} is recorded twice")
        entries.append(Posted(record, number, paper, pdf, tag, tuple(retired)))
    return entries


def read_records(records):
    """Return the entries of the posted.toml files `records`, each of the paper it is in."""
    entries = []
    for record in map(Path, records):
        if not record.is_file():
            raise RecordError(str(record), 0, "does not exist; every paper has a record, "
                                              "empty until a PDF of it is posted")
        entries += parse_record(record.read_text(), str(record),
                                record.resolve().parent.name)
    return entries


def sort_link(uri, paths):
    """Return the Link `uri` is, where `paths` are the folders of the site a publish
    rewrites."""
    for path in paths:
        folder = f"{SITE}/{path}"
        if uri == folder or uri.startswith(folder + "/"):
            return Link("manual", uri, folder=path)
    if uri == SITE or uri.startswith(SITE + "/"):
        return Link("site", uri)
    parts = urllib.parse.urlsplit(uri)
    if parts.scheme in ("http", "https"):
        doi = urllib.parse.unquote(parts.path).removeprefix("/")
        if parts.hostname in DOI_HOSTS and doi.startswith("10."):
            return Link("doi", uri, doi=doi)
        return Link("web", uri)
    if parts.scheme == "doi":
        return Link("doi", uri, doi=urllib.parse.unquote(parts.path))
    if parts.scheme == "mailto":
        return Link("mail", uri)
    return Link("other", uri)


def handle_address(doi):
    """Return the address at which the handle API of doi.org answers for `doi`."""
    return HANDLES + urllib.parse.quote(doi, safe="/")


def judge_doi(status, body):
    """Return why the answer of the handle API, `status` and `body`, does not show a
    registered DOI, or None when it does."""
    if status == 404:
        return "not registered at doi.org"
    if status != 200:
        return f"doi.org answered status {status}"
    try:
        code = json.loads(body).get("responseCode")
    except ValueError:
        return "doi.org answered with no JSON"
    return None if code == 1 else f"doi.org answered with response code {code}"


def judge_web(status):
    """Return why an answer of HTTP status `status` does not open a link, or None."""
    return None if 200 <= status < 300 else f"status {status}"


def check(entry, found, paths, stage, opened):
    """Return the problems of the links `found` of `entry`'s PDF that `stage` checks, and
    the tally of every link by kind.

    `found` is {uri: [page, ...]}. `opened(link)` returns why `link` fails, or None. The
    tally counts a link `stage` opens under its kind, and also under "<kind> failed" if it
    fails; a retired link as "retired", one left to the other stage as "elsewhere", and a
    mail link as "mail".
    """
    problems = [f"{uri}: retired in entry {entry.number} of {entry.record}, but not a link "
                "of the PDF" for uri in entry.retired if uri not in found]
    tally = Counter()
    for uri, on in sorted(found.items()):
        link = sort_link(uri, paths)
        if uri in entry.retired:
            tally["retired"] += 1
        elif link.kind == "mail":
            tally["mail"] += 1
        elif (link.kind == "manual") != (stage == "manual"):
            tally["elsewhere"] += 1
        else:
            tally[link.kind] += 1
            problem = opened(link)
            if problem:
                tally[f"{link.kind} failed"] += 1
                problems.append(f"{pdf_links.located(uri, on)}: {problem}")
    return problems, tally


def download(entry, folder):
    """Return the path of `entry`'s PDF, downloaded into `folder`, or raise ValueError
    saying why it could not be."""
    if entry.pdf.startswith("file://"):
        source = Path(urllib.parse.unquote(urllib.parse.urlsplit(entry.pdf).path))
        if not source.is_file():
            raise ValueError(f"{source} is not a file")
        data = source.read_bytes()
    else:
        status, data = pdf_links.fetch(entry.pdf)
        if status != 200:
            raise ValueError(f"status {status}")
    if not data.startswith(b"%PDF"):
        raise ValueError("not a PDF")
    path = Path(folder) / f"{len(list(Path(folder).iterdir()))}.pdf"
    path.write_bytes(data)
    return path


def network_opener():
    """Return `opened` for the network stage: each address is requested once."""
    pages, answers = {}, {}

    def answer(address, read):
        if address not in answers:
            try:
                answers[address] = pdf_links.fetch(address, read)
            except ValueError as error:
                answers[address] = error
        if isinstance(answers[address], ValueError):
            raise answers[address]
        return answers[address]

    def opened(link):
        try:
            if link.kind == "site":
                return pdf_links.anchor_problem(link.uri, SITE + "/", None, pages)
            if link.kind == "doi":
                return judge_doi(*answer(handle_address(link.doi), True))
            if link.kind == "web":
                return judge_web(answer(link.uri, False)[0])
        except ValueError as error:
            return str(error)
        scheme = urllib.parse.urlsplit(link.uri).scheme
        return f"a {scheme}: link, which no check opens"

    return opened


def counted(number, noun):
    return f"{number} {noun}{'' if number == 1 else 's'}"


def stage_manual(entries, manual, paths, folder):
    """Check the links of `entries` into `paths` in the manual `manual`; exit non-zero,
    naming each broken one, if any is."""
    pages = {}

    def opened(link):
        return pdf_links.anchor_problem(link.uri, f"{SITE}/{link.folder}/", manual, pages)

    total, broken, read = Counter(), [], 0
    for entry in entries:
        try:
            pdf = download(entry, folder)
        except ValueError as error:
            print(f"{entry}: not downloaded, {error}; the network check lists it")
            continue
        read += 1
        problems, tally = check(entry, pdf_links.links(pdf), paths, "manual", opened)
        total += tally
        if problems:
            broken.append(f"{entry}: {counted(len(problems), 'link')} broken in the "
                          "manual about to be published:\n  " + "\n  ".join(problems) +
                          "\nTo accept a link broken on purpose, name it in `retired` of "
                          f"entry {entry.number} of {entry.record}.")
    if broken:
        sys.exit("\n".join(broken))
    retired = f"; {counted(total['retired'], 'retired link')}" if total["retired"] else ""
    print(f"{counted(total['manual'], 'link')} of {counted(read, 'posted PDF')} into "
          f"{', '.join(paths)} open their anchors in {manual}{retired}")


def stage_network(entries, paths, folder):
    """Open every link of `entries` not into `paths`; exit non-zero, listing each that
    fails and each PDF not downloaded, if there is any."""
    opened = network_opener()
    total, failures = Counter(), []
    for entry in entries:
        try:
            pdf = download(entry, folder)
        except ValueError as error:
            failures.append(f"{entry}: not downloaded, {error}")
            continue
        problems, tally = check(entry, pdf_links.links(pdf), paths, "network", opened)
        total += tally
        failures += [f"{entry}: {problem}" for problem in problems]
    good = {kind: total[kind] - total[f"{kind} failed"] for kind in KINDS}
    done = [f"{good[kind]} of {total[kind]} {text}" for kind, text in (
                ("site", "links into the manual's site open their anchors"),
                ("doi", "DOIs registered"),
                ("web", "other addresses open"),
                ("other", "links of another scheme open"))
            if total[kind]]
    left = [counted(total[key], noun) + rest for key, noun, rest in (
                ("mail", "mail link", ""), ("retired", "retired link", ""),
                ("elsewhere", "link", f" into {', '.join(paths)}, checked in the manual"))
            if total[key]]
    summary = (f"{counted(len(entries), 'posted PDF')}: " + (", ".join(done) or "no link") +
               (f"; not opened: {', '.join(left)}" if left else ""))
    if failures:
        after = (f"\nNone is in {', '.join(paths)}, which the publish rewrites: the "
                 "publish did not cause these failures, and stands." if paths else "")
        sys.exit(f"{summary}\n{counted(len(failures), 'failure')}:\n  " +
                 "\n  ".join(failures) + after)
    print(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    stages = parser.add_subparsers(dest="stage", required=True)
    manual = stages.add_parser("manual", help="links into PATH, in the manual DIR")
    manual.add_argument("--manual", type=Path, required=True, metavar="DIR")
    manual.add_argument("--path", action="append", required=True)
    network = stages.add_parser("network", help="every other link, over the network")
    network.add_argument("--path", action="append", default=[])
    for stage in (manual, network):
        stage.add_argument("records", nargs="+", type=Path, metavar="RECORD",
                           help="a paper's posted.toml")
    args = parser.parse_args()
    for path in args.path:
        if not FOLDER.fullmatch(path):
            parser.error(f"--path {path}: not the name of a folder of the site")
    try:
        entries = read_records(args.records)
    except RecordError as error:
        sys.exit(str(error))
    if not entries:
        print("no posted PDF is recorded")
        return
    with tempfile.TemporaryDirectory() as folder:
        if args.stage == "manual":
            stage_manual(entries, args.manual, args.path, folder)
        else:
            stage_network(entries, args.path, folder)


if __name__ == "__main__":
    main()
