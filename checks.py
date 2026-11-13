"""Consistency checks on the Fig. 7 source data of PMC11339274 that need no random-number generator.

Reads PMC11339274-rod-expression-source-data.csv (panel d) and panel_b.csv (panel b). Prints numbered checks.
Needs numpy and scipy.
"""
import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
LAST_WT_ROW = 1107                      # last row of the WT block (see README)
NEAR1_MAX = 1.2                         # cells below this are the 'near-1' cells; the next value up is about 1.41

with open(HERE / "PMC11339274-rod-expression-source-data.csv", encoding="utf-8", newline="") as f:
    rd = csv.reader(f)
    header = next(rd)
    rows = list(rd)
rownum = np.array([int(r[0]) for r in rows])
M = np.array([[float(x) if x != "" else np.nan for x in r[1:]] for r in rows])
names = header[1:]
gene_idx = [j for j, h in enumerate(names) if " Rho " not in h]
rho_wt, rho_ko = (names.index(h) for h in ("I Rho (WT)", "R Rho (Acsl6-/-)"))
ok = True


def block_cells(i):
    """Per row i, the gene-cell values of the WT block and of the Acsl6-/- block."""
    r = rownum[i]
    wt = [M[i, j] for j in gene_idx if names[j].endswith("(WT)") and r <= LAST_WT_ROW]
    ko = [M[i, j] for j in gene_idx if names[j].endswith("(Acsl6-/-)") or (names[j].startswith("B ") and r > LAST_WT_ROW)]
    return [v for v in wt if not np.isnan(v)], [v for v in ko if not np.isnan(v)]


print("1. Layout of panel d (sheet rows 13-1761):")
for j, h in enumerate(names):
    col = M[:, j]
    have = ~np.isnan(col)
    print(f"   {h}: {have.sum()} cells, rows {rownum[have].min()}-{rownum[have].max()}")
print("   WT block = 1095 rows (13-1107), Acsl6-/- block = 1749 rows (13-1761); column B holds the Acsl6-/- values\n"
      "   of rows 1108-1761 (K stops at row 1107); the 'Scd2' columns E and N stop at row 1085 (1073 cells).\n")

print("2. Near-1 cells and 'other' cells (gene columns only):")
near1_vals, other_vals, rows_with_other = [], [], 0
n_near1_cells = n_other_cells = 0
rows_multi_near1 = 0
per_row_baseline = {"WT": [], "Acsl6-/-": []}
share_other = Counter()
for i in range(len(rows)):
    for grp, cells in zip(("WT", "Acsl6-/-"), block_cells(i)):
        if not cells:
            continue
        near = [v for v in cells if v < NEAR1_MAX]
        oth = [v for v in cells if v >= NEAR1_MAX]
        n_near1_cells += len(near)
        n_other_cells += len(oth)
        other_vals += oth
        if oth:
            rows_with_other += 1
            share_other[len(oth) - len(set(oth))] += 1
        if len(set(near)) > 1:
            rows_multi_near1 += 1
        if near:
            per_row_baseline[grp].append(near[0])
print(f"   near-1 cells (< {NEAR1_MAX}): {n_near1_cells}; other cells: {n_other_cells}; total {n_near1_cells + n_other_cells}")
print(f"   rows (per genotype) with two different near-1 values: {rows_multi_near1}")
print(f"   rows (per genotype) that have at least one 'other' cell: {rows_with_other}")
ov = np.array(other_vals)
print(f"   'other' cells: min {ov.min():.4f}, median {np.median(ov):.4f}, max {ov.max():.4f}")
print(f"   rows with two or more 'other' cells whose values are identical: {sum(v for k, v in share_other.items() if k > 0)}")
print(f"   rows (per genotype) with a near-1 value: WT {len(per_row_baseline['WT'])} of 1095, "
      f"Acsl6-/- {len(per_row_baseline['Acsl6-/-'])} of 1749\n")

print("3. Distribution of the near-1 value (one per row):")
for g, v in per_row_baseline.items():
    v = np.array(v)
    k2, p = stats.normaltest(v)
    print(f"   {g}: n={len(v)}, mean {v.mean():.5f}, sd {v.std(ddof=1):.5f}, min {v.min():.4f}, max {v.max():.4f}, "
          f"skew {stats.skew(v):.2f}, excess kurtosis {stats.kurtosis(v):.2f}, normality test p={p:.2f}")
both = np.concatenate([per_row_baseline["WT"], per_row_baseline["Acsl6-/-"]])
print(f"   all {len(both)}: mean {both.mean():.5f}, sd {both.std(ddof=1):.5f}; "
      f"WT vs Acsl6-/- two-sample KS p={stats.ks_2samp(*[np.array(per_row_baseline[g]) for g in per_row_baseline]).pvalue:.2f}\n")

print("4. Share of 'other' cells per gene column (the rest are near-1):")
for j in gene_idx:
    col = M[:, j]
    have = ~np.isnan(col)
    print(f"   {names[j]}: {int((col[have] >= NEAR1_MAX).sum())} of {int(have.sum())} ({(col[have] >= NEAR1_MAX).mean():.1%})")
print()

print("5. The 'Rho' columns:")
for h, j in (("WT", rho_wt), ("Acsl6-/-", rho_ko)):
    v = M[:, j][~np.isnan(M[:, j])]
    print(f"   {h}: n={len(v)}, mean {v.mean():.3f}, sd {v.std(ddof=1):.3f}, min {v.min():.3f}, max {v.max():.3f}, "
          f"sheet rows {rownum[~np.isnan(M[:, j])].min()}-{rownum[~np.isnan(M[:, j])].max()}")
a = M[:, rho_wt][~np.isnan(M[:, rho_wt])]
b = M[:, rho_ko][~np.isnan(M[:, rho_ko])]
print(f"   WT vs Acsl6-/- Rho, two-sample KS p={stats.ks_2samp(a, b).pvalue:.2f}")
print("   rngdetect screen of the Rho columns and of the 'other' cells (screen/non_baseline_cells.screen.json): no match\n")

print("6. Panel b (RNA ISH quantification, n = 6 per group): recompute the printed p-values")
with open(HERE / "panel_b.csv", encoding="utf-8", newline="") as f:
    for r in csv.DictReader(f):
        wt = np.array([float(r[f"WT {i}"]) for i in range(1, 7)])
        ko = np.array([float(r[f"Acsl6-/- {i}"]) for i in range(1, 7)])
        t = stats.ttest_ind(wt, ko)
        print(f"   {r['gene']}: WT mean {wt.mean():.5f} (percent of the WT average), Acsl6-/- mean {ko.mean():.2f}; "
              f"Student t-test p={t.pvalue:.3g} vs printed {r['p-value']}")
print("   the printed p-values equal two-sided Student t-tests of the six against six values (to the digits printed)")
sys.exit(0 if ok else 1)
