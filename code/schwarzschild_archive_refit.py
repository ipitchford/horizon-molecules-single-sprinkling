"""Refit the Homšak–Veroni link-count plots. See schwarzschild_archive.md.

Run without arguments to fit both supplied CSVs. To regenerate a CSV, use
--extract PATH_TO_ORIGINAL_FIGURE.pdf. The file hash identifies each plot.
Only extraction requires PyMuPDF.
"""
import sys as _sys
_FAILED = []
def check(condition, label):
    """Record a failed check; the script exits with status 1 at the end (works under python -O)."""
    if not condition:
        _FAILED.append(label)
        print("CHECK FAILED:", label)

import argparse
import hashlib
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
MAIN = HERE.parent / "data" / "schwarzschild_figure_points.csv"
WIDE = HERE.parent / "data" / "schwarzschild_6ell_figure_points.csv"
# Axis-tick drawing commands, their printed labels, and vertical error bars.
FIGURES = {
    "752a7c581205befefe10a9eb5423aea7bc1662e1c847a1ed92d2357d172f878a": (
        MAIN, (3, 5, 7, 9, 11), (0, 10000, 20000, 30000, 40000),
        (49, 50, 51, 52), (0, 2000, 4000, 6000), range(65, 148)),
    "36813b66663ecb5e6bb33d6b37112e4aefb8bc1c1094c4dac163aa0bb53a3bdd": (
        WIDE, (2, 4, 6, 8, 10), (2000, 4000, 6000, 8000, 10000),
        (42, 43, 44), (500, 1000, 1500), range(61, 80)),
}


def extract(pdf):
    import fitz

    digest = hashlib.sha256(pdf.read_bytes()).hexdigest()
    if digest not in FIGURES:
        raise ValueError(f"Unrecognised archive figure SHA256: {digest}")
    output, x_ids, x_labels, y_ids, y_labels, bar_ids = FIGURES[digest]
    with fitz.open(pdf) as document:
        paths = document[0].get_drawings()
    x_ticks = [paths[i]["rect"].x0 for i in x_ids]
    y_ticks = [paths[i]["rect"].y0 for i in y_ids]
    sx, ox = np.polyfit(x_ticks, x_labels, 1)
    sy, oy = np.polyfit(y_ticks, y_labels, 1)
    rows = []
    for i in bar_ids:
        path = paths[i]
        bar = path["rect"]
        check(path["type"] == "s" and bar.x0 == bar.x1 and bar.height > 0, "schwarzschild_archive_refit.py:44")
        area = sx * bar.x0 + ox
        mean = sy * (bar.y0 + bar.y1) / 2 + oy
        spread = abs(sy) * (bar.y1 - bar.y0) / 2
        rows.append((area, mean, spread))
    np.savetxt(output, rows, delimiter=",", fmt="%.9f",
               header="area_in_discreteness_units,mean_link_count,plotted_link_spread",
               comments="")


def fit(design, response, error):
    weighted = design / error[:, None]
    cov = np.linalg.inv(weighted.T @ weighted)
    estimate = cov @ (weighted.T @ (response / error))
    chi2 = np.sum(((response - design @ estimate) / error) ** 2)
    return estimate, cov, chi2


def report(csv, expected, expected_errors):
    area, mean, spread = np.loadtxt(csv, delimiter=",", skiprows=1, unpack=True)
    leading = np.sqrt(3) / 10
    design = np.column_stack((area, np.sqrt(area)))
    free, cov, chi2 = fit(design, mean, spread)
    errors = np.sqrt(np.diag(cov))
    check(np.allclose(free, expected, atol=5e-5), "schwarzschild_archive_refit.py:68")
    check(np.allclose(errors, expected_errors, atol=5e-5), "schwarzschild_archive_refit.py:69")
    print(csv.name, "N =", len(area), "free (a0,a1) =", free, "errors =", errors)
    print("parameter correlation =", cov[0, 1] / np.prod(errors),
          "weighted residual sum =", chi2)
    fixed, fixed_cov, _ = fit(design[:, 1:2], mean - leading * area, spread)
    print("fixed flat a0, a1 =", fixed, "error =", np.sqrt(np.diag(fixed_cov)))
    broader, broader_cov, _ = fit(np.column_stack((design, np.ones_like(mean))),
                                  mean, spread)
    print("free (a0,a1,constant) =", broader, "errors =", np.sqrt(np.diag(broader_cov)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", type=Path, nargs="+")
    args = parser.parse_args()
    for pdf in args.extract or []:
        extract(pdf)
    report(MAIN, [.1732, .3847], [.0012, .1734])
    report(WIDE, [.17348, .35961], [.00572, .42696])


if __name__ == "__main__":
    main()
    if _FAILED:
        _sys.exit(1)
    print("ALL CHECKS PASSED")
