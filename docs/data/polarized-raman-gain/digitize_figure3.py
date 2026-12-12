"""Reproduce the two data arrays in the polarized Raman gain Pluto example.

Run `python3 digitize_figure3.py Pub135.pdf` with Poppler's pdfimages on PATH.
The source is Mandelbaum et al., Fig. 3, doi:10.1364/JOSAB.23.000621,
https://web.stanford.edu/group/heinz/publications/Pub135.pdf (page 5).
Digitize the original 975 × 674 raster at native resolution. One pixel corresponds
to 0.0203 THz and 0.00206 normalized gain. Two pixels are a conservative figure
reading allowance. The paper gives no pointwise experimental errors in Fig. 3.
"""

import argparse
import hashlib
from pathlib import Path
from statistics import mean
import subprocess
import tempfile


def linear_fit(x, y):
    xm, ym = mean(x), mean(y)
    slope = sum((a - xm) * (b - ym) for a, b in zip(x, y)) / sum((a - xm)**2 for a in x)
    return slope, ym - slope * xm


def groups(positions, gap=1):
    result = []
    for value in positions:
        if not result or value - result[-1][-1] > gap:
            result.append([])
        result[-1].append(value)
    return result


def extract(pdf):
    source_hash = "ef032387ca24aef27a66ff3610fb6f59825687493ee92157cc50965253d9319f"
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != source_hash:
        raise ValueError("Input differs from the calibrated Stanford author copy, Pub135.pdf")
    with tempfile.TemporaryDirectory() as folder:
        stem = Path(folder, "p5")
        subprocess.run(["pdfimages", "-f", "5", "-l", "5", str(pdf), str(stem)], check=True)
        magic, size, ink = Path(folder, "p5-001.pbm").read_bytes().split(b"\n", 2)
    assert (magic, size) == (b"P4", b"975 674")
    stride = (975 + 7) // 8

    def black(x, y):
        return bool(ink[y * stride + x // 8] & (128 >> (x % 8)))

    tick_centers = [mean(part) for part in groups(x for x in range(73, 969) if black(x, 596))]
    # Most of a horizontal line is ink, regardless of occluding markers.
    grid = [y for y in range(674) if sum(black(x, y) for x in range(80, 960)) > 850]
    y_centers = [mean(part) for part in groups(grid)]
    assert len(tick_centers) == 19 and len(y_centers) == 7
    thz_per_px, x_intercept = linear_fit(tick_centers, list(range(19)))
    gain_per_px, y_intercept = linear_fit(y_centers, [1.2, 1, 0.8, 0.6, 0.4, 0.2, 0])

    # The lower series has a separate upward-pointing triangular tip at each measurement.
    # At the low end, limit the search to rows below the touching parallel circles.
    top = []
    for x in range(108, 891):
        first_row = 577 if x < 123 else 570 if x < 137 else 552
        top.append(next((y for y in range(first_row, 590) if black(x, y)), 610))
    triangles = []
    i = 0
    while i < len(top):
        j = i
        while j + 1 < len(top) and top[j + 1] == top[i]:
            j += 1
        if i > 0 and j + 1 < len(top) and top[i] < min(top[i - 1], top[j + 1]):
            # Triangle in legend is nine pixels tall. Its bounding-box center is 4 px below tip.
            triangles.append((108 + (i + j) / 2, top[i] + 4))
        i = j + 1

    # The circular and triangular series share sampling positions wherever both
    # are visible. Start at the triangle tip x, or the four unpaired leftmost
    # circles. Use the actual disk ink to refine BOTH coordinates independently.
    seeds = [85, 92, 99, 107] + [x for x, y in triangles]
    disks = []
    y_ranges = []
    for index, x in enumerate(seeds):
        bottom = triangles[index - 4][1] - 5 if index >= 4 else 590
        rows = [y for y in range(90, bottom) if y not in grid and black(round(x), y)]
        sections = groups(rows, gap=3)
        disk = max(sections, key=len)
        disks.append((x, (disk[0] + disk[-1]) / 2))
        y_ranges.append((min(rows) - 2, max(rows) + 2))

    # Optimize the union of black disk stencils. Touching symbols share pixels;
    # only pixels that a neighbor does not already cover can distinguish centers.
    # The isolated markers are about ten pixels wide. Ignore horizontal grid ink.
    radius = 4.9
    weights = [0 if y in grid else 1 if black(x, y) else -1
               for y in range(674) for x in range(975)]
    templates = {(dx, dy): [975*r + c for c in range(-5, 6) for r in range(-5, 6)
                            if (c - dx)**2 + (r - dy)**2 <= radius**2]
                 for dx in (0, 0.5) for dy in (0, 0.5)}

    def stencil(center):
        x, y = center
        return int(y)*975 + int(x), templates[x % 1, y % 1]

    coverage = bytearray(len(weights))

    def update(center, sign):
        start, offsets = stencil(center)
        for offset in offsets:
            coverage[start + offset] += sign

    candidates = []
    for (x, y), (y_min, y_max) in zip(disks, y_ranges):
        candidates.append([(c/2, r/2) for c in range(int(2*x) - 4, int(2*x) + 5)
                           for r in range(2*y_min, 2*y_max + 1)])
        update((x, y), 1)
    for _ in range(6):
        old = disks.copy()
        for i, options in enumerate(candidates):
            update(disks[i], -1)

            def agreement(center):
                x, y = center
                start, offsets = stencil(center)
                score = sum(weights[start + off] for off in offsets if not coverage[start + off])
                # Some half-pixel centers rasterize identically. Prefer the
                # abscissa of the same wavelength's separate triangle in a tie.
                return score, -abs(x - seeds[i]), -abs(y - old[i][1])

            disks[i] = max(options, key=agreement)
            update(disks[i], 1)
        if old == disks:
            break
    assert len(disks) == 126 and len(triangles) == 122
    series = {"parallel": disks, "perpendicular": triangles}
    return {name: [(thz_per_px * x + x_intercept, gain_per_px * y + y_intercept)
                   for x, y in points] for name, points in series.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    for name, points in extract(parser.parse_args().pdf).items():
        print(f"    {name}_points = [")
        pairs = [f"({shift:.3f}, {gain:.4f})" for shift, gain in points]
        for i in range(0, len(pairs), 4):
            print("        " + ", ".join(pairs[i:i + 4]) + ",")
        print("    ]")
