"""Read the plotted dots, bar tops and error-bar caps of Fig. 5G from the article PDF.

Fig. 5G is a vector drawing on page 11 of sources/10.1038--s44318-026-00817-w.pdf (PMC Open
Access copy). Each lysosome is a small open circle (four Bezier curves, 0.67 pt across); its
centre is the plotted value. The y axis is calibrated from the panel's own tick marks and their
labels 0, 1, 2 and 3 (um^2); nothing is fitted to the data.

Writes fig5g_figure_points.csv: kind (dot, bar_top, cap), group, x_pt, y_pt, value_um2.
Run:  python extract_figure_points.py
"""

import csv
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s44318-026-00817-w.pdf"
PAGE = 10                                  # 0-based; printed page with Figure 5
PANEL = fitz.Rect(420, 470, 515, 560)      # Fig. 5G plotting area, in PDF points
GROUPS = ["Basal WT", "Basal C9orf72 KO", "Basal Smcr8 KO", "Basal dKO",
          "LLOMe WT", "LLOMe C9orf72 KO", "LLOMe Smcr8 KO", "LLOMe dKO"]


def axis_calibration(page):
    """Map PDF y to um^2 from the y-axis tick marks (2.7 pt horizontal strokes left of the
    axis) and the tick labels printed next to them."""
    ticks = sorted(d["rect"].y0 for d in page.get_drawings()
                   if PANEL.contains(d["rect"]) and len(d["items"]) == 1 and d["items"][0][0] == "l"
                   and abs(d["rect"].height) < 1e-6 and 2.5 < d["rect"].width < 2.9)
    labels = {}
    for x0, y0, x1, y1, text, *_ in page.get_text("words"):
        if text in {"0", "1", "2", "3"} and 420 < x0 < 428 and 480 < y0 < 560:
            labels[int(text)] = (y0 + y1) / 2
    pairs = []
    for v, yc in labels.items():
        tick = min(ticks, key=lambda t: abs(t - yc))
        assert abs(tick - yc) < 2, (v, yc, tick)
        pairs.append((v, tick))
    pairs.sort()
    (v0, y0), (v1, y1) = pairs[0], pairs[-1]
    scale = (y1 - y0) / (v1 - v0)           # points per um^2 (negative: y grows downwards)
    return pairs, (lambda y: v0 + (y - y0) / scale), (lambda v: y0 + (v - v0) * scale)


def group_centres(page):
    """x centre of each bar = centre of its filled rectangle, left to right."""
    bars = sorted((d["rect"] for d in page.get_drawings()
                  if PANEL.contains(d["rect"]) and d["type"] == "f" and d["items"][0][0] == "re"
                  and 6 < d["rect"].width < 7), key=lambda r: r.x0)
    assert len(bars) == 8, len(bars)
    return [(b.x0 + b.x1) / 2 for b in bars], bars


def main():
    page = fitz.open(PDF)[PAGE]
    pairs, to_value, _ = axis_calibration(page)
    centres, bars = group_centres(page)

    def group_of(x):
        return GROUPS[min(range(8), key=lambda i: abs(centres[i] - x))]

    rows = []
    for d in page.get_drawings():
        r = d["rect"]
        if not PANEL.contains(r):
            continue
        kinds = [it[0] for it in d["items"]]
        if kinds == ["c", "c", "c", "c"] and r.width < 1.0:          # a dot
            x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            rows.append(("dot", group_of(x), x, y))
        elif kinds == ["l"] and abs(r.height) < 1e-6 and 3.0 < r.width < 3.5:   # error-bar cap
            x, y = (r.x0 + r.x1) / 2, r.y0
            rows.append(("cap", group_of(x), x, y))
    for b in bars:
        rows.append(("bar_top", group_of((b.x0 + b.x1) / 2), (b.x0 + b.x1) / 2, b.y0))

    with open(HERE / "fig5g_figure_points.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["kind", "group", "x_pt", "y_pt", "value_um2"])
        for kind, g, x, y in rows:
            w.writerow([kind, g, f"{x:.4f}", f"{y:.4f}", f"{to_value(y):.5f}"])
    n = {g: sum(1 for k, gg, *_ in rows if k == "dot" and gg == g) for g in GROUPS}
    print("axis ticks (um^2, y_pt):", ", ".join(f"{v}: {y:.3f}" for v, y in pairs))
    print("dots per group:", ", ".join(f"{g} {n[g]}" for g in GROUPS))
    print(f"{sum(n.values())} dots written to fig5g_figure_points.csv")


if __name__ == "__main__":
    main()
