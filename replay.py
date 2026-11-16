"""Regenerate the Age, BMI, Plaque thickness and IMT columns of the supplementary raw-data file
(peerj-11-16150-s001.xlsx, sheets Vulnerable and Stable) of Zhang, Jiang, Wang & Han, "Comparison of
ultrasonic shear wave elastography, AngioPLUS planewave ultrasensitive imaging, and optimized
high-resolution magnetic resonance imaging in evaluating carotid plaque stability", PeerJ 11:e16150
(2023), https://doi.org/10.7717/peerj.16150, from MATLAB's default random stream.

One stream of standard normal draws, z = randn(586, 1) after rng('default') (Mersenne Twister, seed
5489, MATLAB's ziggurat transform), is read as eight consecutive windows.  Each published column of a
sheet is  round(mean + sd * z[window]) , with the mean and SD that the paper's Tables 2 and 3 print
for the group.  Plaque thickness and IMT are in draw order.  Age and BMI are the same draws, but the
rows of both columns are in a different order: row r of the sheet holds draw PERM[r] of the window
(the same row order for Age and BMI of a sheet; PERM was found by matching, see checks.py).

MATLAB's randn has no public specification, so it is re-implemented below on the raw 32-bit outputs of
the Mersenne Twister (NumPy's legacy RandomState with seed 5489 supplies those); checks.py compares
it with the first draws MATLAB documents.  replay.m uses MATLAB's own randn.

Run:  python replay.py     (needs only numpy; exits non-zero unless every cell reproduces)
Writes compare.csv: Sheet, Num, then published / generated / diff for each of the four columns.
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC10541810-carotid-plaque.csv"
N_DRAWS = 586           # draws 0 .. 585 are read; the last window ends at 585

# ---------------------------------------------------------------- MATLAB randn (ziggurat on MT19937)
R_TAIL = 3.6541528853610088        # start of the tail (Marsaglia & Tsang, 256 layers)


def _ziggurat_tables():
    M = 2.0 ** 52
    v = R_TAIL * math.exp(-R_TAIL ** 2 / 2) + math.sqrt(math.pi / 2) * math.erfc(R_TAIL / math.sqrt(2))
    w, k, f = [0.0] * 256, [0.0] * 256, [0.0] * 256
    x1 = R_TAIL
    w[255], f[255] = x1 / M, math.exp(-0.5 * x1 * x1)
    k[0], w[0], f[0] = int(x1 * f[255] / v * M), v / f[255] / M, 1.0
    for i in range(254, 0, -1):
        x = math.sqrt(-2 * math.log(v / x1 + f[i + 1]))
        k[i + 1], w[i], f[i] = int(x / x1 * M), x / M, math.exp(-0.5 * x * x)
        x1 = x
    k[1] = 0.0
    return w, k, f


def matlab_randn(n, seed=5489):
    """n draws of MATLAB's randn after rng('default') (seed 5489).  Per draw: two 32-bit words a, b;
    layer = (b >> 24) + 1 mod 256; mantissa = ((a >> 3) << 24 | b & 0xFFFFFF) - 2**52 (53 bits,
    signed); accepted when below the layer's bound, else a wedge test with one 53-bit uniform
    (two words) or, in the base layer, the tail algorithm (two uniforms per try)."""
    w, k, f = _ziggurat_tables()
    words = np.random.RandomState(seed).randint(0, 2 ** 32, size=int(n * 2.4) + 400, dtype=np.uint32)
    words = [int(x) for x in words]
    pos = 0

    def nxt():
        nonlocal pos
        pos += 1
        return words[pos - 1]

    def u53():
        a, b = nxt() >> 5, nxt() >> 6
        return (a * 67108864.0 + b) / 9007199254740992.0

    out = np.empty(n)
    for j in range(n):
        while True:
            a, b = nxt(), nxt()
            layer = ((b >> 24) + 1) & 255
            q = (((a >> 3) << 24) | (b & 0xFFFFFF)) - 2 ** 52
            x = q * w[layer]
            if abs(q) < k[layer]:
                break
            if layer == 0:                                   # tail
                while True:
                    xx, yy = -math.log(u53()) / R_TAIL, -math.log(u53())
                    if yy + yy >= xx * xx:
                        break
                x = (R_TAIL + xx) if q > 0 else -(R_TAIL + xx)
                break
            if f[layer] + u53() * (f[layer - 1] - f[layer]) < math.exp(-0.5 * x * x):
                break
        out[j] = x
    return out


# ---------------------------------------------------------------- the eight windows
# sheet -> column -> (first draw of the window, mean, sd, decimals printed)
WINDOWS = {
    "Vulnerable": {"Age": (0, 59.67, 3.54, 0), "BMI (kg/m2）": (124, 25.88, 2.56, 2),
                   "Plaque thickness (mm)": (386, 3.23, 0.63, 1), "IMT (mm)": (448, 1.37, 0.38, 1)},
    "Stable": {"BMI (kg/m2）": (248, 25.74, 2.78, 2), "Age": (286, 59.31, 3.68, 0),
               "Plaque thickness (mm)": (510, 2.06, 0.77, 1), "IMT (mm)": (548, 1.33, 0.41, 1)},
}
COLUMNS = ["Age", "BMI (kg/m2）", "Plaque thickness (mm)", "IMT (mm)"]
SHORT = {"Age": "Age", "BMI (kg/m2）": "BMI", "Plaque thickness (mm)": "Plaque_thickness", "IMT (mm)": "IMT"}
PERMUTED = {"Age", "BMI (kg/m2）"}      # rows in a different order than the draws

# PERM[sheet][r] = index (0-based, within the window) of the draw printed in row r+1 of the sheet,
# for Age and BMI.  Found by matching the published (Age, BMI) pairs to the draws (checks.py, section 3).
PERM = {
    "Vulnerable": [41, 50, 38, 59, 10, 33, 42, 45, 57, 17, 15, 43, 25, 24, 31, 48, 26, 13, 39, 20,
                   34, 6, 36, 4, 9, 55, 40, 61, 54, 32, 22, 3, 11, 53, 46, 5, 1, 30, 19, 44, 51, 49,
                   2, 37, 8, 28, 7, 47, 23, 12, 60, 52, 29, 0, 21, 18, 56, 35, 16, 14, 27, 58],
    "Stable": [20, 16, 4, 14, 23, 19, 37, 30, 11, 25, 8, 12, 13, 34, 1, 3, 17, 2, 31, 0, 33, 9, 24, 27,
               32, 21, 22, 18, 7, 6, 26, 35, 10, 29, 28, 36, 5, 15],
}


def printed(x, dec):
    """Round half away from zero to `dec` decimals (MATLAB's round) for positive x."""
    return math.floor(x * 10 ** dec + 0.5) / 10 ** dec


def sci(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    z = matlab_randn(N_DRAWS)
    rows = list(csv.DictReader(open(DATA, newline="", encoding="utf-8")))
    out, n_ok, n_all = [], 0, 0
    per = {}
    for sheet in ("Vulnerable", "Stable"):
        sheet_rows = [r for r in rows if r["Sheet"] == sheet]
        for i, r in enumerate(sheet_rows):
            rec = {"Sheet": sheet, "Num": r["Num"]}
            for col in COLUMNS:                       # identifier columns first: the draw each cell uses
                start, mean, sd, dec = WINDOWS[sheet][col]
                rec[f"{SHORT[col]}_draw"] = start + (PERM[sheet][i] if col in PERMUTED else i)
            for col in COLUMNS:
                start, mean, sd, dec = WINDOWS[sheet][col]
                j = PERM[sheet][i] if col in PERMUTED else i
                g = mean + sd * z[start + j]
                p = float(r[col])
                ok = abs(printed(g, dec) - p) < 0.5 * 10 ** -dec * 1e-6
                key = (sheet, col)
                per.setdefault(key, [0, 0])
                per[key][0] += ok
                per[key][1] += 1
                n_ok += ok
                n_all += 1
                s = SHORT[col]
                rec[f"{s}_published"] = r[col]
                rec[f"{s}_generated"] = repr(float(g))
                rec[f"{s}_diff"] = sci(p - g)
            out.append(rec)
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    for (sheet, col), (k_ok, k_n) in per.items():
        start, mean, sd, dec = WINDOWS[sheet][col]
        order = "rows permuted" if col in PERMUTED else "draw order"
        print(f"{sheet:10s} {col:22s} draws {start:3d}-{start + k_n - 1:3d}  {mean} + {sd} * z, {dec} decimals "
              f"({order}): {k_ok} of {k_n}")
    print(f"\nof these, {sum(v[0] for k, v in per.items() if k[1] not in PERMUTED)} of "
          f"{sum(v[1] for k, v in per.items() if k[1] not in PERMUTED)} cells (plaque thickness, IMT) are in draw order, "
          f"{sum(v[0] for k, v in per.items() if k[1] in PERMUTED)} of {sum(v[1] for k, v in per.items() if k[1] in PERMUTED)} "
          f"(age, BMI) need the row order PERM")
    print(f"{n_ok} of {n_all} cells reproduced exactly at their printed precision.")
    sys.exit(0 if n_ok == n_all else 1)


if __name__ == "__main__":
    main()
