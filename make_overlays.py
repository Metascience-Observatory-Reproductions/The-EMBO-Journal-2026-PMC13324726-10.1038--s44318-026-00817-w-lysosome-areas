"""Draw the 5G.xlsx values on Fig. 5G as published (overlays/figure_5G_overlay.png).

Left: the panel as published (page 11 of sources/10.1038--s44318-026-00817-w.pdf).
Right: the same crop with, for every value in 5G.xlsx, a short horizontal dash at its height
across its group's column (the horizontal position of a dot is spread, not data): red for the
cells replay.py reproduces (compare.csv), blue for the other cells. Black open circles with caps
are the group mean and mean +/- SEM recomputed from the file. The y axis is calibrated from the
panel's own tick marks (extract_figure_points.axis_calibration); nothing is fitted to the data.

Run after replay.py, extract_figure_points.py and checks.py:  python make_overlays.py
"""

import csv
from pathlib import Path

import fitz
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.lines import Line2D                  # noqa: E402

from extract_figure_points import PAGE, PANEL, PDF, axis_calibration, group_centres  # noqa: E402

HERE = Path(__file__).resolve().parent
ZOOM = 6.0                                           # pixels per PDF point
CROP = fitz.Rect(401, 471.5, 512, 596)                 # Fig. 5G with its axis labels


def main():
    page = fitz.open(PDF)[PAGE]
    _, _, to_y = axis_calibration(page)
    centres, bars = group_centres(page)
    half = (bars[0].x1 - bars[0].x0) / 2 + 0.6       # dash half-width, a little wider than a bar

    data = list(csv.DictReader(open(HERE / "fig5g_lysosome_size.csv", encoding="utf-8")))
    groups = [k for k in data[0] if k != "sheet_row"]
    cmp = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    reproduced = {(r["group"], int(r["sheet_row"])) for r in cmp if r["cell"] != "H39"}
    fc = list(csv.DictReader(open(HERE / "figure_comparison.csv", encoding="utf-8")))
    n_ok = sum(int(r["file_values_with_dot"]) for r in fc)
    n_val = sum(int(r["file_values"]) for r in fc)
    n_dot = sum(int(r["plotted_dots"]) for r in fc)
    tol = fc[0]["tolerance_um2"]
    maxdiff = max(float(r["max_abs_diff_um2"]) for r in fc)

    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=CROP)
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)

    def px(x, y):
        return (x - CROP.x0) * ZOOM, (y - CROP.y0) * ZOOM

    fig, axes = plt.subplots(1, 2, figsize=(13, 8.2), dpi=110)
    for ax in axes:
        ax.imshow(img)
        ax.set_axis_off()
    axes[0].set_title("Fig. 5G as published", fontsize=11)

    ax = axes[1]
    n_red = 0
    for gi, g in enumerate(groups):
        xc = centres[gi]
        vals = []
        for r in data:
            if not r[g]:
                continue
            v = float(r[g])
            vals.append(v)
            rep = (g, int(r["sheet_row"])) in reproduced
            n_red += rep
            x0, y = px(xc - half, to_y(v))
            x1, _ = px(xc + half, to_y(v))
            ax.plot([x0, x1], [y, y], color="red" if rep else "#1f5fd6", lw=0.7, alpha=0.9)
        v = np.array(vals)
        mean, sem = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
        xm, ym = px(xc + half + 1.6, to_y(mean))
        _, ylo = px(0, to_y(mean - sem))
        _, yhi = px(0, to_y(mean + sem))
        ax.plot([xm, xm], [ylo, yhi], color="black", lw=1.0)
        for yy in (ylo, yhi):
            ax.plot([xm - 5, xm + 5], [yy, yy], color="black", lw=1.0)
        ax.plot([xm], [ym], marker="o", mfc="none", mec="black", ms=5, mew=1.0)
    ax.set_title(f"Fig. 5G: {n_ok} of {n_val} 5G.xlsx values have a plotted dot (\u00b1{tol} \u00b5m\u00b2);\n"
                 f"{n_dot} dots plotted; red: {n_red} cells reproduced by R set.seed(6); rnorm()",
                 fontsize=10)
    handles = [Line2D([], [], color="red", lw=1.5, label=f"5G.xlsx value reproduced by the generator ({n_red})"),
               Line2D([], [], color="#1f5fd6", lw=1.5, label=f"other 5G.xlsx value ({n_val - n_red})"),
               Line2D([], [], color="black", marker="o", mfc="none", lw=1.0,
                      label="mean \u00b1 SEM recomputed from 5G.xlsx"),
               Line2D([], [], color="none", label=f"largest |dot \u2212 file value|: {maxdiff} \u00b5m\u00b2")]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=9, frameon=False)

    out = HERE / "overlays"
    out.mkdir(exist_ok=True)
    fig.tight_layout(rect=(0, 0.08, 1, 0.96))
    fig.savefig(out / "figure_5G_overlay.png")
    print(f"wrote overlays/figure_5G_overlay.png ({n_ok} of {n_val} file values have a dot; {n_red} red)")


if __name__ == "__main__":
    main()
