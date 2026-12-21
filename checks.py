"""Supporting observations for the Fig. 5G reproduction (python checks.py).

Reads fig5g_lysosome_size.csv (the 5G.xlsx transcription), compare.csv (written by replay.py)
and fig5g_figure_points.csv (written by extract_figure_points.py). Uses replay.py's plain-NumPy
port of R's rnorm() for observations 2-4, and scipy for the t tests and the constant ranges.
Writes figure_comparison.csv.
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import linprog

from replay import r_set_seed, rnorm_std

HERE = Path(__file__).resolve().parent
data = list(csv.DictReader(open(HERE / "fig5g_lysosome_size.csv", encoding="utf-8")))
GROUPS = [k for k in data[0] if k != "sheet_row"]
cmp = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))


def column(group, lo=4, hi=80):
    return np.array([float(r[group]) for r in data if r[group] and lo <= int(r["sheet_row"]) <= hi])


rs = r_set_seed(6)
z = rnorm_std(rs, 552)                       # stream positions 0-551 of set.seed(6); rnorm()
x_wt = 0.5 + 0.6 * z[:500]
x_ko = 1.03432 + 0.7 * z[500:]

print("1. Values per group in 5G.xlsx (caption: \"n =60 -77 lysosomes per genotype per condition\"):")
print("   " + ", ".join(f"{g} {len(column(g))}" for g in GROUPS))
ns = [len(column(g)) for g in GROUPS]
print(f"   smallest {min(ns)}, largest {max(ns)}.")

print("\n2. Skipped draws. The generated cells use every draw above 0.2 and no draw below it:")
for name, x, offset, last in (("LLOMe WT", x_wt, 0, 74), ("LLOMe C9orf72 KO", x_ko, 500, 551)):
    used = {int(r["stream_position"]) for r in cmp if r["group"] == name}
    span = range(offset, last + 1)
    skipped = [p for p in span if p not in used]
    vals_skip = [x[p - offset] for p in skipped]
    vals_used = [x[p - offset] for p in span if p in used]
    print(f"   {name}: positions {offset}-{last}, {len(used)} used, {len(skipped)} skipped;"
          f" largest skipped value {max(vals_skip):.4f}, smallest used value {min(vals_used):.4f}")
    if len(skipped) < 5:
        print(f"     skipped positions: {skipped}")
lo = max(max(x_wt[:75][x_wt[:75] <= 0.2]), max(x_ko[:52][x_ko[:52] <= 0.2]))
hi = min(min(x_wt[:75][x_wt[:75] > 0.2]), min(x_ko[:52][x_ko[:52] > 0.2]))
print(f"   Any cut-off between {lo:.4f} and {hi:.4f} gives the same cells; 0.2 is used here.")
print("   Stream positions 75-499 are used by no cell found; the recipe draws 500 values for the")
print("   WT column (rnorm(500, ...)), which puts the C9orf72 KO block at position 500.")

h39 = next(r for r in cmp if r["cell"] == "H39")
g39 = float(h39["generated"])
print(f"\n3. Cell H39 (stream position {h39['stream_position']}): published {h39['published']},"
      f" generated {g39:.6f}, truncated {np.floor(g39 * 1000) / 1000:.3f};"
      f" difference {float(h39['published']) - np.floor(g39 * 1000) / 1000:.3f}.")
print("   Every other cell of H4:H53 reproduces; the column's next cell, H40, uses position 538.")

print("\n4. Truncated, not rounded, to 3 decimals:")
for name, col, x, mean, sd in (("LLOMe WT", "G", x_wt, 0.5, 0.6), ("LLOMe C9orf72 KO", "H", x_ko, 1.03432, 0.7)):
    rows = [r for r in cmp if r["group"] == name and r["cell"] != "H39"]
    pub = np.array([float(r["published"]) for r in rows])
    zz = np.array([z[int(r["stream_position"])] for r in rows])
    g = mean + sd * zz
    n_trunc = int(np.sum(np.abs(np.floor(g * 1000) / 1000 - pub) < 1e-9))
    n_round = int(np.sum(np.abs(np.round(g, 3) - pub) < 1e-9))
    # range of (mean, sd) for which truncation reproduces every claimed cell
    A = np.vstack([np.column_stack([-np.ones_like(zz), -zz]), np.column_stack([np.ones_like(zz), zz])])
    b = np.concatenate([-pub, pub + 0.001 - 1e-12])
    rng = {}
    for key, c in (("mean_min", [1, 0]), ("mean_max", [-1, 0]), ("sd_min", [0, 1]), ("sd_max", [0, -1])):
        res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * 2)
        rng[key] = res.x[0] if key.startswith("mean") else res.x[1]
    m_lo = max(pub - sd * zz)
    m_hi = min(pub + 0.001 - sd * zz)
    print(f"   {name} (column {col}, {len(rows)} cells): mean {mean}, sd {sd}: truncation reproduces"
          f" {n_trunc}, rounding {n_round}.")
    print(f"     Truncation fits for mean {rng['mean_min']:.5f}-{rng['mean_max']:.5f} and sd"
          f" {rng['sd_min']:.5f}-{rng['sd_max']:.5f}; with sd = {sd}, mean {m_lo:.5f}-{m_hi:.5f}.")

print("\n5. P values. The sheet's P values (rows 84-109) against an unpaired two-tailed Student's t test")
print("   on the full columns (all rows, generated and other cells):")
SHEET_P = {("Basal", "C9orf72 KO"): 0.8736, ("Basal", "Smcr8 KO"): 0.5641, ("Basal", "dKO"): 0.5906,
           ("LLOMe", "C9orf72 KO"): 0.0197, ("LLOMe", "Smcr8 KO"): 0.0062, ("LLOMe", "dKO"): 0.0027}
n_eq = 0
for (cond, k), p_sheet in SHEET_P.items():
    p = stats.ttest_ind(column(f"{cond} WT"), column(f"{cond} {k}")).pvalue
    cut = np.floor(p * 1e4) / 1e4
    n_eq += abs(cut - p_sheet) < 1e-12
    print(f"   {cond} WT vs {k}: sheet {p_sheet:.4f}; t test P = {p:.6f}, cut to 4 decimals {cut:.4f}")
print(f"   {n_eq} of 6 sheet P values equal the t-test P cut (not rounded) to 4 decimals.")
p50 = stats.ttest_ind(column("LLOMe WT", 4, 53), column("LLOMe C9orf72 KO", 4, 53)).pvalue
print(f"   Generated rows 4-53 alone, LLOMe WT vs C9orf72 KO: P = {p50:.4f}.")

print("\n6. Group means and SEM recomputed from 5G.xlsx (the bars and error bars of Fig. 5G):")
for g in GROUPS:
    v = column(g)
    print(f"   {g}: mean {v.mean():.4f}, SEM {v.std(ddof=1) / np.sqrt(len(v)):.4f}, n {len(v)}")

# --------------------------------------------------------- 7. figure comparison ----------
TOL = 0.003      # um^2; 0.067 pt on the page, a tenth of a dot's diameter
pts = list(csv.DictReader(open(HERE / "fig5g_figure_points.csv", encoding="utf-8")))
reproduced = {(r["group"], int(r["sheet_row"])) for r in cmp if r["cell"] != "H39"}
out = []
print(f"\n7. Fig. 5G (article PDF, vector) against 5G.xlsx, per group; dots paired in sorted order,"
      f" tolerance +/-{TOL} um^2:")
for g in GROUPS:
    vals = [(float(r[g]), (g, int(r["sheet_row"])) in reproduced) for r in data if r[g]]
    vals.sort()
    dots = sorted(float(p["value_um2"]) for p in pts if p["kind"] == "dot" and p["group"] == g)
    n = min(len(vals), len(dots))
    diffs = np.array([dots[i] - vals[i][0] for i in range(n)])
    within = np.abs(diffs) <= TOL
    n_rep = sum(1 for v, rep in vals if rep)
    n_rep_ok = sum(1 for i in range(n) if within[i] and vals[i][1])
    bar = next(float(p["value_um2"]) for p in pts if p["kind"] == "bar_top" and p["group"] == g)
    caps = sorted(float(p["value_um2"]) for p in pts if p["kind"] == "cap" and p["group"] == g)
    v = np.array([a for a, _ in vals])
    sem = v.std(ddof=1) / np.sqrt(len(v))
    row = {"panel": "Fig. 5G", "group": g, "plotted_dots": len(dots), "file_values": len(vals),
           "file_values_with_dot": int(within.sum()), "reproduced_cells": n_rep,
           "reproduced_cells_with_dot": n_rep_ok, "dots_without_file_value": len(dots) - int(within.sum()),
           "max_abs_diff_um2": f"{np.abs(diffs).max():.4f}", "tolerance_um2": TOL,
           "file_mean": f"{v.mean():.4f}", "plotted_bar_top": f"{bar:.4f}",
           "file_mean_minus_sem": f"{v.mean() - sem:.4f}", "plotted_lower_cap": f"{caps[0]:.4f}",
           "file_mean_plus_sem": f"{v.mean() + sem:.4f}", "plotted_upper_cap": f"{caps[1]:.4f}"}
    out.append(row)
    print(f"   {g}: {row['file_values_with_dot']} of {len(vals)} file values have a dot"
          f" ({n_rep_ok} of {n_rep} reproduced cells); {row['dots_without_file_value']} dots without a value;"
          f" max |dot - value| {row['max_abs_diff_um2']}; bar {bar:.3f} vs mean {v.mean():.3f};"
          f" caps {caps[0]:.3f}/{caps[1]:.3f} vs mean -/+ SEM {v.mean() - sem:.3f}/{v.mean() + sem:.3f}")
worst = max(max(abs(float(r["plotted_bar_top"]) - float(r["file_mean"])),
                abs(float(r["plotted_lower_cap"]) - float(r["file_mean_minus_sem"])),
                abs(float(r["plotted_upper_cap"]) - float(r["file_mean_plus_sem"]))) for r in out)
print(f"   Largest difference between a plotted bar top or cap and the file's mean -/+ SEM: {worst:.4f} um^2")
tot_d = sum(r["plotted_dots"] for r in out)
tot_ok = sum(r["file_values_with_dot"] for r in out)
print(f"   Total: {tot_ok} of {sum(r['file_values'] for r in out)} file values have a dot within"
      f" +/-{TOL} um^2; {tot_d} dots plotted.")
with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out)

print("\n8. Not reproduced: G54:G63 (10 cells), H54:H65 (12 cells) and columns C-F, I and J.")
print("   screen/fig5g_unmatched.screen.json: rngdetect screen of these columns (and of G4:G53)"
      " reports 0 hits over 21 sequences.")
# the same recipe, continued past the last generated cell
z_more = np.concatenate([z, rnorm_std(rs, 6000 - 552)])        # positions 0-5999
for name, lo, hi, mean, sd, start in (("LLOMe WT", 54, 63, 0.5, 0.6, 75), ("LLOMe C9orf72 KO", 54, 65, 1.03432, 0.7, 552)):
    nxt = [np.floor((mean + sd * v) * 1000) / 1000 for v in z_more[start:start + 40] if mean + sd * v > 0.2]
    pub = column(name, lo, hi)
    same = int(sum(abs(a - b) < 1e-9 for a, b in zip(pub, nxt)))
    print(f"   {name} rows {lo}-{hi}: the recipe's next kept draws (from position {start}) give"
          f" {', '.join(f'{v:.3f}' for v in nxt[:4])}; published {', '.join(f'{v:.3f}' for v in pub[:4])};"
          f" {same} of {len(pub)} equal")

print("\n9. Sliding search of set.seed(6); rnorm() positions 0-5999: windows of 6 consecutive cells,"
      " free mean and SD fitted to the first and last cell, every residual within 0.0011:")
W = 6
Z = np.lib.stride_tricks.sliding_window_view(z_more, W)
for g, lo, hi in [(g, 4, 80) for g in GROUPS] + [("LLOMe WT", 54, 63), ("LLOMe C9orf72 KO", 54, 65)]:
    v = column(g, lo, hi)
    hits = 0
    for i in range(len(v) - W + 1):
        y = v[i:i + W]
        b = (y[-1] - y[0]) / (Z[:, -1] - Z[:, 0])
        a = y[0] - b * Z[:, 0]
        ok = np.max(np.abs(a[:, None] + b[:, None] * Z - y), axis=1) < 0.0011
        hits += int(np.sum(ok & (b > 0)))
    print(f"   {g} rows {lo}-{hi if hi < 80 else 'end'}: {hits} windows")
