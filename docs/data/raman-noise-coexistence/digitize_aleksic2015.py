"""Digitize the blue measurement in Aleksić et al. (2015), Fig. 4.

Run: python3 digitize_aleksic2015.py figure_004.jpg aleksic2015_fig4.csv
Requires Python 3.8+ and djpeg (libjpeg-turbo). Pixel coordinates are zero-based.
Source: https://figures.academia-assets.com/39606429/figure_004.jpg
"""

import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import mean, median
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", type=Path)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    expected_hash = "ccd44c7256f223e78aef0cd56b2dfebfb754c6b68514f1bcf10224771231e1e2"
    if hashlib.sha256(args.figure.read_bytes()).hexdigest() != expected_hash:
        raise SystemExit("The input differs from the calibrated 1432 × 579 author-posted figure.")

    ppm = subprocess.check_output(["djpeg", "-pnm", str(args.figure)])
    header, size, maximum, rgb = ppm.split(b"\n", 3)
    assert (header, size, maximum) == (b"P6", b"1432 579", b"255")

    def pixel(x, y):
        start = 3 * (1432 * y + x)
        return rgb[start:start + 3]

    def darkness_centroid(positions, brightness):
        weights = [max(0, 245 - brightness(p)) for p in positions]
        return sum(p * w for p, w in zip(positions, weights)) / sum(weights)

    # Find centers of tick marks printed above the trace and of the horizontal grid.
    x_ticks = []
    for x in (587, 646, 705, 764, 823, 881, 940, 999):
        x_ticks.append(darkness_centroid(
            range(x - 2, x + 3), lambda col: median(pixel(col, y)[0] for y in range(252, 258))
        ))
    y_ticks = []
    for y in (250, 311, 371, 432, 493):
        y_ticks.append(darkness_centroid(
            range(y - 2, y + 3), lambda row: median(pixel(x, row)[0] for x in range(595, 1023))
        ))
    def linear_fit(inputs, outputs):
        x_mean, y_mean = mean(inputs), mean(outputs)
        slope = sum((x - x_mean) * (y - y_mean) for x, y in zip(inputs, outputs)) / sum(
            (x - x_mean)**2 for x in inputs
        )
        return slope, y_mean - slope * x_mean

    x_per_nm, x_offset = linear_fit(range(1250, 1391, 20), x_ticks)
    db_per_y, db_offset = linear_fit(y_ticks, (-80, -90, -100, -110, -120))

    def blue_rows(x, threshold):
        rows = []
        for y in range(251, 494):
            r, g, b = pixel(x, y)
            if b - max(r, g) > threshold:
                rows.append(y)
        return rows

    missing = []
    with args.csv.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("wavelength_nm", "power_dbm", "power_dbm_low", "power_dbm_high"))
        for nm in range(1270, 1351):
            x = x_per_nm * nm + x_offset
            left, right = math.floor(x), math.ceil(x)
            blue_left, blue_right = blue_rows(left, 80), blue_rows(right, 80)
            if not blue_left or not blue_right:
                missing.append(nm)
                continue
            # Interpolate centers only between adjacent pixels in which the blue ink is visible.
            y = median(blue_left) + (x - left) * (median(blue_right) - median(blue_left))
            # Envelope of visible ink with a looser color threshold. Include one pixel
            # either side of the bracketing columns and one pixel of vertical tolerance.
            envelope = [row for col in range(left - 1, right + 2) for row in blue_rows(col, 45)]
            y_bottom, y_top = max(envelope) + 1, min(envelope) - 1
            powers = [db_offset + db_per_y * row for row in (y, y_bottom, y_top)]
            writer.writerow((nm, *(f"{p:.3f}" for p in powers)))
    print("Omitted masked wavelengths (nm):", missing)
    print(f"Calibration: {x_per_nm:.5f} px/nm, {db_per_y:.5f} dB/px")
    print("Tick centers (x, y):", [round(t, 2) for t in x_ticks], [round(t, 2) for t in y_ticks])


if __name__ == "__main__":
    main()
