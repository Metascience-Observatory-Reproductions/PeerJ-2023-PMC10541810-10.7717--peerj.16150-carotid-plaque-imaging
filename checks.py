"""Consistency checks for the PeerJ 11:e16150 reproduction (no generator needed except where stated).

  1. the paper's Tables 2 and 3 (mean +/- SD) against the supplementary rows and the generator parameters
  2. the reported t statistics against t recomputed from the printed mean +/- SD and from the rows
  3. the row order of Age and BMI: one unique row permutation for both columns (3b: how tight the age parameters are)
  4. is anything else in the sheets part of the same stream?  (window scans, other columns)
  5. the categorical counts of Tables 2 and 3 against the sheets
Run:  python checks.py   (needs numpy and scipy)
"""

import csv
import math
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import linear_sum_assignment
from numpy.lib.stride_tricks import sliding_window_view as swv

from replay import COLUMNS, PERM, WINDOWS, matlab_randn, printed

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "PMC10541810-carotid-plaque.csv", newline="", encoding="utf-8")))
V = [r for r in rows if r["Sheet"] == "Vulnerable"]
S = [r for r in rows if r["Sheet"] == "Stable"]
col = lambda rs, c: np.array([float(r[c]) for r in rs])      # noqa: E731
z = matlab_randn(3000)

# Table 2 / Table 3 as printed: (mean, SD, t or "inspection value") per variable, vulnerable then stable group
TABLE = {
    "Age": ((59.67, 3.54), (59.31, 3.68), 0.486, 0.628),
    "BMI (kg/m2）": ((25.88, 2.56), (25.74, 2.78), 0.257, 0.798),
    "Plaque thickness (mm)": ((3.23, 0.63), (2.06, 0.77), 8.276, 0.000),
    "IMT (mm)": ((1.37, 0.38), (1.33, 0.41), 0.496, 0.621),
}

print("0. MATLAB randn re-implementation: first four draws")
print("   ", " ".join(f"{x:.4f}" for x in z[:4]), "  (MATLAB documents 0.5377 1.8339 -2.2588 0.8622 after rng('default'))")

print("\n1. Printed mean +/- SD (Tables 2 and 3) vs the rows of the supplementary file vs generator parameters")
print("   variable                 group       printed          rows (mean +/- SD)    generator parameters")
n_equal = 0
for c, (g1, g2, t, p) in TABLE.items():
    for name, rs, g, sheet in (("vulnerable", V, g1, "Vulnerable"), ("stable", S, g2, "Stable")):
        x = col(rs, c)
        par = (WINDOWS[sheet][c][1], WINDOWS[sheet][c][2])
        n_equal += par == g
        print(f"   {c:24s} {name:10s} {g[0]:6.2f} +/- {g[1]:4.2f}   {x.mean():7.3f} +/- {x.std(ddof=1):5.3f}      "
              f"{par[0]} + {par[1]} * z")
print(f"   printed mean and SD equal the generator's (mean, sd) in {n_equal} of 8 groups; "
      "the rows' own mean and SD differ from them (largest gaps: Age and plaque thickness)")

print("\n2. Reported t statistics (pooled-variance t, df = 98)")
print("   variable                 reported t   t from printed mean/SD   t from the rows   p reported / from printed / from rows")
for c, (g1, g2, t, p) in TABLE.items():
    tp = stats.ttest_ind_from_stats(g1[0], g1[1], 62, g2[0], g2[1], 38)
    tr = stats.ttest_ind(col(V, c), col(S, c))
    print(f"   {c:24s} {t:9.3f} {tp.statistic:15.3f} {tr.statistic:21.3f}   {p:.3f} / {tp.pvalue:.3f} / {tr.pvalue:.3f}")

print("\n3. Row order of Age and BMI (window offsets from replay.WINDOWS)")
for sheet, rs in (("Vulnerable", V), ("Stable", S)):
    n = len(rs)
    sa, ma, sda, _ = WINDOWS[sheet]["Age"][0], WINDOWS[sheet]["Age"][1], WINDOWS[sheet]["Age"][2], 0
    sb, mb, sdb = WINDOWS[sheet]["BMI (kg/m2）"][0], WINDOWS[sheet]["BMI (kg/m2）"][1], WINDOWS[sheet]["BMI (kg/m2）"][2]
    ga = np.array([printed(ma + sda * x, 0) for x in z[sa:sa + n]])
    gb = np.array([printed(mb + sdb * x, 2) for x in z[sb:sb + n]])
    A, B = col(rs, "Age"), col(rs, "BMI (kg/m2）")
    ok = (A[:, None] == ga[None, :]) & (np.abs(B[:, None] - gb[None, :]) < 1e-9)    # row i can use draw j
    r_idx, c_idx = linear_sum_assignment(np.where(ok, 0, 1))
    perfect = np.where(ok, 0, 1)[r_idx, c_idx].sum() == 0
    print(f"   {sheet}: each of the {n} rows is compatible with {ok.sum(1).min()}-{ok.sum(1).max()} draw(s) "
          f"(both Age and BMI); a perfect matching exists: {perfect}; equals PERM: {list(c_idx) == PERM[sheet]}")
    # how many draws match each column on its own, ignoring the other column
    alone_a = (A[:, None] == ga[None, :]).sum(1)
    alone_b = (np.abs(B[:, None] - gb[None, :]) < 1e-9).sum(1)
    print(f"      Age alone: {alone_a.min()}-{alone_a.max()} candidate draws per row; BMI alone: {alone_b.min()}-{alone_b.max()}")
    for nm, off, vals in (("Age", sa, A), ("BMI", sb, B)):
        d = np.sort(vals)
        w = np.sort(z[off:off + n])
        print(f"      {nm}: sorted rows vs sorted window at draw {off}: pearson r = {np.corrcoef(d, w)[0, 1]:.6f}")
    # blind scan: sort the sheet's column, sort every window of the first 2,900 draws, fit a line, keep the best
    for nm, off0, vals in (("Age", sa, A), ("BMI", sb, B)):
        d = np.sort(vals)
        Wn = np.sort(swv(z[:2900], n), axis=1)
        Wm = Wn - Wn.mean(1, keepdims=True)
        dm = d - d.mean()
        bb = (Wm @ dm) / (Wm ** 2).sum(1)
        res = np.abs(dm[None, :] - bb[:, None] * Wm).max(1)
        order = np.argsort(res)
        print(f"      blind order-free scan of 2,900 windows for {nm}: best draw {order[0]} (max residual {res[order[0]]:.3f}), "
              f"next best {order[1]} ({res[order[1]]:.3f}), best far from it {order[np.abs(order - order[0]) > 5][0]} "
              f"({res[order[np.abs(order - order[0]) > 5][0]]:.3f})")
    # Age alone cannot separate draw 0 from draw 1 (sheet Vulnerable); with the row order fixed by BMI it can
    pr = np.array(PERM[sheet])
    for off in (sa - 1, sa, sa + 1):
        if off < 0:
            continue
        bfit, afit = np.polyfit(z[off + pr], A, 1)
        print(f"      Age against the BMI row order, window at draw {off}: r = {np.corrcoef(z[off + pr], A)[0, 1]:+.4f}, "
              f"largest |row - (a + b z)| from a least-squares line = {np.abs(A - afit - bfit * z[off + pr]).max():.2f}")
    rank = stats.spearmanr(np.array(PERM[sheet]), np.arange(n))
    print(f"      Spearman correlation of row number with draw index: {rank.correlation:+.3f} (p = {rank.pvalue:.2f})")

print("\n3b. How tightly do the printed ages fix (mean, sd)?  Pairs on a 0.01 grid that give every printed age (rounded)")
for sheet, rs in (("Vulnerable", V), ("Stable", S)):
    start = WINDOWS[sheet]["Age"][0]
    n = len(rs)
    ages = np.sort(col(rs, "Age"))
    zs = np.sort(z[start:start + n])
    pairs = [(a, b) for a in np.arange(58.0, 62.0, 0.01) for b in np.arange(2.5, 5.0, 0.01)
             if np.all(np.floor(a + b * zs + 0.5) == ages)]
    printed_pair = (WINDOWS[sheet]["Age"][1], WINDOWS[sheet]["Age"][2])
    inside = any(abs(a - printed_pair[0]) < 5e-4 and abs(b - printed_pair[1]) < 5e-4 for a, b in pairs)
    print(f"   {sheet}: {len(pairs)} pairs; mean from {min(p[0] for p in pairs):.2f} to {max(p[0] for p in pairs):.2f}, "
          f"sd from {min(p[1] for p in pairs):.2f} to {max(p[1] for p in pairs):.2f}; printed pair {printed_pair} among them: {inside}")

print("\n4. Other columns: best window of a 3,000-draw randn stream and of the first 3,000 rand draws")
u = np.random.RandomState(5489).random_sample(3000)     # MATLAB rand, same seed


def best_window(x, stream):
    n = len(x)
    xc = (x - x.mean()) / x.std()
    W = swv(stream, n)
    Wc = (W - W.mean(1, keepdims=True)) / W.std(1, keepdims=True)
    r = Wc @ xc / n
    i = int(np.argmax(np.abs(r)))
    return abs(r[i]), i


def encode(vals):
    keys = sorted(set(vals))
    return np.array([keys.index(v) for v in vals], float)


for sheet, rs in (("Vulnerable", V), ("Stable", S)):
    perm = np.array(PERM[sheet])
    for c in list(rows[0])[2:]:
        if c in ("Age", "BMI (kg/m2）"):
            continue
        try:
            x = col(rs, c)
        except ValueError:
            x = encode([r[c] for r in rs])
        if c in ("Plaque thickness (mm)", "IMT (mm)"):
            r1, o1 = best_window(x, z)
            print(f"   {sheet:10s} {c:34s} randn in row order: |r| = {r1:.4f} at draw {o1}")
            continue
        xs = np.empty(len(x))
        xs[perm] = x          # the same row order as Age/BMI, undone
        a1 = best_window(x, z), best_window(x, u), best_window(xs, z), best_window(xs, u)
        print(f"   {sheet:10s} {c:34s} best |r| in row order: randn {a1[0][0]:.2f}, rand {a1[1][0]:.2f}; "
              f"in the Age/BMI row order: randn {a1[2][0]:.2f}, rand {a1[3][0]:.2f}")
print("   (chance maximum over 3,000 windows is about 0.5-0.65 for n = 38 and 0.45-0.6 for n = 62; a match would be near 1)")

used = np.zeros(3000, bool)
for sheet in WINDOWS:
    n = 62 if sheet == "Vulnerable" else 38
    for c, (start, *_rest) in WINDOWS[sheet].items():
        used[start:start + n] = True
free = np.flatnonzero(~used[:586])
runs, start = [], free[0]
for a, b in zip(free[:-1], free[1:]):
    if b != a + 1:
        runs.append((start, a))
        start = b
runs.append((start, free[-1]))
print("   draws 0-585 not used by any column:", ", ".join(f"{a}-{b} ({b - a + 1})" for a, b in runs))

print("\n5. Categorical counts (Tables 2 and 3) vs the rows")
CAT = [("Gender", "male", "female", (43, 19), (24, 14), "Gender (male/female)"),
       ("Smoking history", "Yes", "No", (53, 9), (26, 12), "Smoking history"),
       ("History of hypertension", "Yes", "No", (49, 13), (27, 11), "History of hypertension"),
       ("History of hyperglycemia", "Yes", "No", (38, 24), (23, 15), "History of hyperglycemia"),
       ("History of hyperlipidemia", "Yes", "No", (44, 18), (23, 15), "History of hyperlipidemia"),
       ("History of coronary heart disease", "Yes", "No", (41, 21), (14, 24), "History of coronary heart disease"),
       ("Surface characteristics", "regular", "irregular", (21, 41), (29, 9), "Surface characteristics"),
       ("Calcified nodules", "yes", "no", (22, 40), (30, 8), "Calcified nodules"),
       ("Low echo area", "yes", "no", (34, 28), (11, 27), "Low echo area")]
REPORTED_CHI2 = {"Gender": 0.409, "Smoking history": 4.135, "History of hypertension": 0.823,
                 "History of hyperglycemia": 0.006, "History of hyperlipidemia": 1.162,
                 "History of coronary heart disease": 8.165, "Surface characteristics": 16.981,
                 "Calcified nodules": 17.831, "Low echo area": 6.381}
all_equal = True
for c, k1, k2, pv, ps, _ in CAT:
    cv = (sum(r[c] == k1 for r in V), sum(r[c] == k2 for r in V))
    cs = (sum(r[c] == k1 for r in S), sum(r[c] == k2 for r in S))
    same = cv == pv and cs == ps
    all_equal &= same
    tab = np.array([cv, cs])
    chi = stats.chi2_contingency(tab, correction=False)[0]
    chi_c = stats.chi2_contingency(tab, correction=True)[0]
    print(f"   {c:34s} rows {cv[0]}/{cv[1]} vs {cs[0]}/{cs[1]}  printed {pv[0]}/{pv[1]} vs {ps[0]}/{ps[1]}  "
          f"equal: {same};  chi2 rows {chi:.3f} (Yates {chi_c:.3f}), reported {REPORTED_CHI2[c]}")
sten = ["mild", "moderate", "severe", "occlusive"]
cnt = lambda rs: "/".join(str(sum(r["Degree of carotid stenosis"] == k for r in rs)) for k in sten)    # noqa: E731
print(f"   Degree of carotid stenosis (mild/moderate/severe/occlusive): rows {cnt(V)} vs {cnt(S)}; printed 10/21/27/4 vs 26/11/1/0")
print(f"   all binary counts equal the printed counts: {all_equal}")
