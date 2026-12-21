"""Regenerate 99 lysosome areas of Fig. 5G (EMBO J 2026, doi:10.1038/s44318-026-00817-w)
from R's set.seed(6); rnorm(), with NumPy only.

Source data for Fig. 5 (44318_2026_817_MOESM6_ESM.zip), file 5G.xlsx, Sheet1, is transcribed
in fig5g_lysosome_size.csv. This script regenerates

    set.seed(6)
    wt <- rnorm(500, 0.5, 0.6)          # LLOMe WT, cells G4:G53
    wt <- wt[wt > 0.2][1:50]
    ko <- rnorm(52, 1.03432, 0.7)       # LLOMe C9orf72 KO, cells H4:H53
    ko <- ko[ko > 0.2][1:50]
    floor(x * 1000) / 1000              # three decimals, truncated

and compares each of the 100 cells with the published value. 99 are claimed: every cell except
H39, which differs from its draw by exactly 1.000 (see checks.py). R's generator is implemented
from its documented algorithm (set.seed scrambling, Mersenne Twister, two uniforms per normal,
AS241 inverse normal); `Rscript replay.R` gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "fig5g_lysosome_size.csv"
NOT_CLAIMED = {"H39"}     # published 1.044, generated 2.044 (checks.py, observation 3)


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
def truncate3(x):
    """Three decimals, cut off (not rounded): floor(x * 1000) / 1000."""
    return np.floor(x * 1000.0) / 1000.0


def main():
    rs = r_set_seed(6)
    z_wt = rnorm_std(rs, 500)            # stream positions 0-499
    z_ko = rnorm_std(rs, 52)             # stream positions 500-551
    blocks = [
        # column, group, stream offset, mean, sd, standard normals
        ("G", "LLOMe WT", 0, 0.5, 0.6, z_wt),
        ("H", "LLOMe C9orf72 KO", 500, 1.03432, 0.7, z_ko),
    ]

    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    by_row = {int(r["sheet_row"]): r for r in rows}

    out, n_ok, n_claimed, misses = [], 0, 0, []
    for col, group, offset, mean, sd, z in blocks:
        x = mean + sd * z                          # rnorm(n, mean, sd)
        kept = [k for k in range(len(x)) if x[k] > 0.2][:50]
        col_ok = col_claimed = 0
        for i, k in enumerate(kept):
            sheet_row = 4 + i
            cell = f"{col}{sheet_row}"
            pub = float(by_row[sheet_row][group])
            gen = float(x[k])
            d = pub - gen
            if cell not in NOT_CLAIMED:
                ok = abs(float(truncate3(gen)) - pub) < 1e-9
                col_claimed += 1
                col_ok += ok
                if not ok:
                    misses.append(cell)
            out.append({"cell": cell, "sheet_row": sheet_row, "group": group,
                        "stream_position": offset + k, "published": by_row[sheet_row][group],
                        "generated": repr(gen), "diff": "0" if d == 0 else f"{d:.2e}"})
        n_ok += col_ok
        n_claimed += col_claimed
        print(f"{group} (column {col}): {col_ok} of {col_claimed} claimed cells reproduced;"
              f" stream positions {offset + kept[0]}-{offset + kept[-1]}, {kept[-1] + 1 - 50} draws <= 0.2 skipped")

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    h39 = next(o for o in out if o["cell"] == "H39")
    print(f"Not claimed: H39 published {h39['published']}, generated {float(h39['generated']):.4f}"
          f" (stream position {h39['stream_position']})")
    if misses:
        print("MISMATCH:", ", ".join(misses))
    print(f"\n{n_ok} of {n_claimed} claimed cells reproduced (R set.seed(6); rnorm(), truncated to 3 decimals).")
    return 0 if n_ok == n_claimed else 1


if __name__ == "__main__":
    sys.exit(main())
