#!/usr/bin/env python3
"""Check that the links in a paper's PDF are those of its table and open their anchors.

    python3 publications/tools/check-pdf-links.py PDF TABLE [--site DIR]

TABLE is the paper's link-anchors.tex. Every address of the table must be a URI in the
PDF, as poppler's `pdfinfo -url` lists it: hyperref writes some file:// links as links to
a local file, which `pdfinfo -url` does not list. Every URI under the table's base address
is opened: a file:// link must name a file, not a folder; an https:// link must answer
with status 200; a link with a fragment must land on a page that holds an element with
that id. With `--site`, a link is looked up under DIR, a copy of the site at the base
address, instead: to check a PDF against a manual before it is served.

Only marks link into the manual, and only the manual links to Bifrost's source. So a URI
of Bifrost's source on GitHub, or of a page of the manual's site outside the base other
than the site's home, is an error. Any other URI, such as a DOI, is not opened, and is
counted. Exits non-zero, listing each broken, missing or forbidden link, if any fails.

A request over the network names a generic client and nothing else of who sends it,
waits at most TIMEOUT seconds, and is made once more after a timeout or a 5xx status.
"""

import argparse
import html.parser
import http.client
import re
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

# The manual's site, and the addresses of Bifrost's source on GitHub.
SITE = "https://brittonlab.github.io/Bifrost.jl-docs"
SOURCE = re.compile(r"https?://(www\.)?github\.com/brittonlab/Bifrost\.jl/"
                    r"(blob|tree|commit)/")
CLIENT = "pdf-link-check"
TIMEOUT = 30  # seconds; arbitrary, dominated by the slowest server a paper cites


class Ids(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        self.ids.update(value for key, value in attrs if key == "id")


def links(pdf):
    """Return {uri: [page, ...]} for the URI links of `pdf`."""
    found = {}
    listing = subprocess.run(["pdfinfo", "-url", str(pdf)], check=True,
                             capture_output=True, text=True).stdout.splitlines()
    for line in listing[1:]:  # the first line is the header
        page, _, uri = line.split(maxsplit=2)
        found.setdefault(uri, []).append(int(page))
    return found


def table_links(table):
    """Return the base address of `table` and the URIs its rows link to."""
    text = table.read_text()
    unescape = lambda tex: tex.replace("\\%", "%").replace("\\#", "#")
    base = unescape(re.search(r"^\\linkbase\{(.*)\}$", text, re.M).group(1))
    rows = re.findall(r"^\\linkanchor.*\{([^{}]*)\}$", text, re.M)
    return base, {base + unescape(row) for row in rows}


def fetch(url, read=True):
    """Return the status of a GET of `url`, after redirects, and its body if `read`.

    Raises ValueError, saying why, when no status comes back.
    """
    request = urllib.request.Request(url, headers={"User-Agent": CLIENT})
    for attempt in (1, 2):
        try:
            with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
                return response.status, response.read() if read else b""
        except urllib.error.HTTPError as error:
            error.close()
            if error.code < 500 or attempt == 2:
                return error.code, b""
        except (OSError, http.client.HTTPException) as error:
            reason = getattr(error, "reason", error)
            if not isinstance(reason, TimeoutError) or attempt == 2:
                raise ValueError(f"no answer: {reason}") from None


def page_text(uri, base, site):
    """Return the HTML of the page `uri` opens, or raise ValueError saying why not."""
    page = uri.partition("#")[0]
    if site is not None:
        path = Path(site) / urllib.parse.unquote(page[len(base):])
        path = path / "index.html" if path.is_dir() or not path.suffix else path
        if not path.is_file():
            raise ValueError(f"{path} does not exist")
        return path.read_text()
    if page.startswith("file://"):
        path = Path(urllib.parse.unquote(urllib.parse.urlparse(page).path))
        if not path.is_file():
            raise ValueError(f"{path} is not a file")
        return path.read_text()
    status, body = fetch(page)
    if status != 200:
        raise ValueError(f"status {status}")
    return body.decode()


def judge_anchor(uri, ids):
    """Return why `uri` misses its anchor, or None when it lands on it.

    `ids` are the element ids of the page `uri` opens, or the ValueError that says why the
    page could not be read.
    """
    if isinstance(ids, ValueError):
        return str(ids)
    fragment = uri.partition("#")[2]
    if fragment and urllib.parse.unquote(fragment) not in ids:
        return "no element with that id"
    return None


def anchor_problem(uri, base, site, pages):
    """Return why `uri` does not open its anchor, as `page_text` reads it, or None.

    `pages` holds, for each page read so far, what `judge_anchor` takes, so that a page is
    read once.
    """
    page = uri.partition("#")[0]
    if page not in pages:
        try:
            parser = Ids()
            parser.feed(page_text(uri, base, site))
            pages[page] = parser.ids
        except ValueError as error:
            pages[page] = error
    return judge_anchor(uri, pages[page])


def located(uri, on):
    """Return `uri` with the pages `on` that link to it, for a message."""
    return f"page {', '.join(map(str, sorted(set(on))))}: {uri}"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("pdf", type=Path)
    parser.add_argument("table", type=Path, help="the paper's link-anchors.tex")
    parser.add_argument("--site", type=Path, help="a copy of the site at the base address")
    args = parser.parse_args()

    base, expected = table_links(args.table)
    found = links(args.pdf)
    broken = [f"{uri}: in {args.table} but not a URI in the PDF"
              for uri in sorted(expected - found.keys())]
    pages, others = {}, 0
    for uri, on in sorted(found.items()):
        where = located(uri, on)
        if not uri.startswith(base):
            if SOURCE.match(uri):
                broken.append(f"{where}: Bifrost's source, which only the manual links to")
            elif uri.startswith(f"{SITE}/") and uri != f"{SITE}/":
                broken.append(f"{where}: the manual's site outside {base}, which only "
                              "marks link to")
            else:
                others += 1
            continue
        problem = anchor_problem(uri, base, args.site, pages)
        if problem:
            broken.append(f"{where}: {problem}")
    if broken:
        sys.exit(f"{args.pdf}: {len(broken)} links broken or missing:\n  " +
                 "\n  ".join(broken))
    print(f"{len(found) - others} links in {args.pdf} open their anchors in {base}; "
          f"{others} other links not opened")


if __name__ == "__main__":
    main()
