"""Render the Basic Usage figure from the release paper, with links into this build."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

DOCS = Path(__file__).resolve().parent
TOOLS = DOCS.parent / "publications/tools"
PAPER = TOOLS.parent / "2026_julia_release"
FIGURE = "paper/figures/fiber-workflow.tikz"
SVG = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"


def render(directory, *, site=DOCS / "build", reuse=False):
    links = runpy.run_path(str(TOOLS / "link-anchors.py"))
    _, entries = links["read_inventory"](site / "objects.inv")
    marks, errors = links["marks"](PAPER, [FIGURE])
    rows, unresolved = links["resolve"](PAPER, entries, marks)
    problems = [*errors, *unresolved, *links["check_html"](site, rows)]
    if problems:
        raise ValueError("\n".join(map(str, problems)))

    # An absolute base makes hyperref write URI annotations even for a local manual.
    # Replace it with the relative path out of the SVG when transferring those links.
    base = "https://manual.invalid/"
    table = links["table"](base, rows)
    relative_site = os.path.relpath(site, directory)
    inputs = [PAPER / FIGURE, PAPER / "paper/fonts.tex", TOOLS / "link-marks.tex",
              Path(__file__)]
    digest = hashlib.sha256(json.dumps([table, relative_site]).encode())
    for path in inputs:
        digest.update(hashlib.sha256(path.read_bytes()).digest())
    cache = DOCS.parent / ".build-cache/workflow-svg" / (digest.hexdigest() + ".svg")
    output = directory / "fiber-workflow.svg"
    if reuse and cache.is_file():
        shutil.copyfile(cache, output)
        print(":: Workflow SVG cached")
        return

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copy(PAPER / FIGURE, work)
        shutil.copy(PAPER / "paper/fonts.tex", work)
        shutil.copy(TOOLS / "link-marks.tex", work)
        (work / "link-anchors.tex").write_text(table)
        (work / "workflow.tex").write_text(r"""\documentclass[tikz,border=3pt]{standalone}
\input{fonts}
\usepackage[colorlinks=true]{hyperref}
\input{link-marks}
\begin{document}
\input{fiber-workflow.tikz}
\end{document}
""")
        latex = subprocess.run(
            ["lualatex", "-halt-on-error", "-interaction=nonstopmode", "workflow.tex"],
            cwd=work, stdout=subprocess.PIPE)
        if latex.returncode:
            sys.stderr.buffer.write(latex.stdout)
            latex.check_returncode()
        subprocess.run(["pdftocairo", "-svg", "workflow.pdf", "workflow.svg"],
                       cwd=work, check=True)
        pdf = json.loads(subprocess.check_output(
            ["qpdf", "--json", "--json-key=pages", "--json-key=qpdf", "workflow.pdf"],
            cwd=work))
        image = ET.parse(work / "workflow.svg")

    # Poppler draws the PDF but omits its annotations. PDF rectangles start at the
    # bottom left, while the SVG viewBox starts at the top left.
    page, = pdf["pages"]
    objects = pdf["qpdf"][1]
    page_data = objects["obj:" + page["object"]]["value"]
    annotations = page_data.get("/Annots", [])
    if isinstance(annotations, str):
        annotations = objects["obj:" + annotations]["value"]
    height = float(image.getroot().attrib["viewBox"].split()[3])
    labels = {base + uri: name for _, name, _, _, uri in rows}
    image.getroot().insert(0, ET.Element("rect", width="100%", height="100%", fill="white"))
    seen = set()
    for ref in annotations:
        annotation = objects["obj:" + ref]["value"]
        uri = annotation["/A"]["/URI"].removeprefix("u:")
        name = labels[uri]
        seen.add(uri)
        href = relative_site + "/" + uri[len(base):]
        anchor = ET.SubElement(image.getroot(), "a",
                               {f"{{{XLINK}}}href": href, "target": "_top",
                                "aria-label": name})
        x1, y1, x2, y2 = annotation["/Rect"]
        ET.SubElement(anchor, "rect", x=str(x1), y=str(height - y2),
                      width=str(x2 - x1), height=str(y2 - y1), fill="transparent")
    if seen != labels.keys():
        raise ValueError(f"{FIGURE}: missing PDF links {labels.keys() - seen}")

    ET.register_namespace("", SVG)
    ET.register_namespace("xlink", XLINK)
    cache.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cache.parent) as tmp:
        svg = Path(tmp) / "workflow.svg"
        image.write(svg, encoding="utf-8")
        svg.replace(cache)
    shutil.copyfile(cache, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, default=DOCS / "build")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    render(args.directory.resolve(), site=args.site.resolve(), reuse=args.reuse)
