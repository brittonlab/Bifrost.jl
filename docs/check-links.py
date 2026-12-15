"""Check the assembled manual and the annotated PDFs before deploying them."""

import argparse
import importlib.util
import re
import subprocess
import sys
import tomllib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path
from urllib.parse import unquote, urljoin, urlsplit

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "posted", ROOT / "publications/tools/check-posted-pdfs.py")
posted = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(posted)
SOURCE = "https://github.com/brittonlab/Bifrost.jl"


class Page(posted.pdf_links.Ids):
    def __init__(self, path):
        super().__init__()
        self.links = set()
        self.anchors = set()
        self.feed(path.read_text())
        self.close()

    def handle_starttag(self, tag, attrs):
        super().handle_starttag(tag, attrs)
        # Pluto records the directory of its assets in metadata. The browser loads
        # the assets themselves from script and link elements.
        if tag == "meta":
            return
        for key, value in attrs:
            if key not in ("href", "src") or not value or value.startswith("data:"):
                continue
            if value == "javascript:;":  # Documenter's settings button
                continue
            self.links.add(value)
            if tag == "a" and key == "href":
                self.anchors.add(value)


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args])


@cache
def line_count(commit, name):
    if commit is None:
        return len((ROOT / name).read_bytes().splitlines())
    return len(git("cat-file", "blob", f"{commit}:{name}").splitlines())


def source_problem(uri, commit, tracked, working_tree):
    """Check the source path and line range against the revision being built."""
    if uri.rstrip("/") == SOURCE:
        return None
    prefix = f"{SOURCE}/blob/{commit}/"
    if not uri.startswith(prefix):
        return f"expected a source link at {commit}"
    parts = urlsplit(uri[len(prefix):])
    name = unquote(parts.path)
    if name not in tracked or (working_tree and not (ROOT / name).is_file()):
        revision = "the working tree" if working_tree else commit
        return f"{name} is absent from {revision}"
    if parts.fragment:
        lines = re.fullmatch(r"L(\d+)(?:-L(\d+))?", parts.fragment)
        if not lines:
            return f"invalid line range in {name}"
        first, last = int(lines[1]), int(lines[2] or lines[1])
        if not 1 <= first <= last <= line_count(None if working_tree else commit, name):
            return f"invalid line range in {name}"
    return None


def local_problem(site, pages, uri, base):
    path = (site / unquote(urlsplit(uri[len(base):]).path)).resolve()
    if not path.is_relative_to(site):
        return "outside the staged site"
    if path.is_dir():
        path /= "index.html"
    if not path.is_file():
        return "missing file"
    if path in pages:
        return posted.pdf_links.judge_anchor(uri, pages[path].ids)
    return None


def check(site, folders, pdfs, working_tree=False):
    site = site.resolve()
    commit = git("rev-parse", "HEAD").decode().strip()
    files = (git("ls-files", "-z", "--cached", "--others", "--exclude-standard")
             if working_tree else git("ls-tree", "-rz", "--name-only", commit))
    tracked = set(files.decode().split("\0"))
    bases = [f"{posted.SITE}/{folder}/" for folder in folders]
    pages = {path: Page(path) for path in site.rglob("*.html")}
    errors, warnings, external = [], [], {}
    counts = Counter()
    links = {}
    for path, page in pages.items():
        name = path.relative_to(site).as_posix()
        for href in page.links:
            uri = urljoin(bases[0] + name, href)
            links.setdefault(uri, name)

    # A crawl alone cannot catch a missing link. Require the paper and every figure.
    for pdf in pdfs:
        index = pdf.parent / "index.html"
        if site / index not in pages:
            errors.append(f"{index}: missing paper page")
            continue
        manifest = tomllib.loads((ROOT / pdf.parent / "docs-pages.toml").read_text())
        expected = {pdf.name}
        for entry in manifest["float"]:
            source = pdf.parent / entry["source"]
            expected.add(f"{SOURCE}/blob/{commit}/{source}")
            if source.suffix == ".jl":
                with (ROOT / source).open() as file:
                    if file.readline().startswith("### A Pluto.jl notebook ###"):
                        expected.add(f"notebooks/{source.stem}.html")
        gallery = "notebooks/index.html"
        if gallery not in expected and site / pdf.parent / gallery in pages:
            errors.append(f"{pdf.parent / gallery}: unexpected notebook index")
        for missing in sorted(expected - pages[site / index].anchors):
            errors.append(f"{index}: missing link to {missing}")
        if not (site / pdf).is_file():
            errors.append(f"{pdf}: missing annotated PDF")
            continue
        annotations = posted.pdf_links.links(site / pdf)
        if not any(uri.startswith(tuple(bases)) and "#" in uri for uri in annotations):
            errors.append(f"{pdf}: no annotations into the manual")
        for uri in annotations:
            links.setdefault(uri, str(pdf))

    for uri, name in sorted(links.items()):
        if uri == SOURCE or uri.startswith(SOURCE + "/"):
            counts["repository"] += 1
            problem = source_problem(uri, commit, tracked, working_tree)
        elif uri.startswith(tuple(bases)):
            counts["local"] += 1
            base = next(b for b in bases if uri.startswith(b))
            problem = local_problem(site, pages, uri, base)
        else:
            link = posted.sort_link(uri, folders)
            if link.kind != "mail":
                external.setdefault(link.doi or uri, (name, link))
            continue
        if problem:
            errors.append(f"{name}: {uri}: {problem}")

    if not errors:
        print(f":: Checking {len(external)} external references", flush=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            targets = list(external.values())
            answers = pool.map(posted.network_opener(), [link for _, link in targets])
            for (name, link), problem in zip(targets, answers):
                if not problem:
                    counts["external"] += 1
                    continue
                # Some publishers refuse automated requests for a working reference.
                blocked = link.kind == "web" and problem in ("status 403", "status 429")
                unpublished = (link.doi == "10.5281/zenodo.25160271" and
                               problem == "not registered at doi.org")
                report = warnings if blocked or unpublished else errors
                report.append(f"{name}: {link.uri}: {problem}")

    print(f":: Checked {len(pages)} HTML pages, {counts['local']} local targets, "
          f"{counts['repository']} repository targets and "
          f"{counts['external']} verified external references")
    for warning in warnings:
        print(f":: WARNING: unverified external reference: {warning}", file=sys.stderr)
    for error in errors:
        print(f"ERROR: {error}", file=sys.stderr)
    return not errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--working-tree", action="store_true")
    parser.add_argument("site", type=Path)
    parser.add_argument("--folder", action="append", required=True)
    parser.add_argument("pdf", type=Path, nargs="+")
    args = parser.parse_args()
    sys.exit(0 if check(args.site, args.folder, args.pdf, args.working_tree) else 1)
