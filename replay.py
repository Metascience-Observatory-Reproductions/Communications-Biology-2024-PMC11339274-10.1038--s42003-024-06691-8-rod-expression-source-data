"""Regenerate the near-1 values of Fig. 7d source data of PMC11339274 from R's set.seed(42); rnorm(), NumPy only.

Paper: Wang Y. et al., "Acyl-CoA synthetase 6 controls rod photoreceptor function and survival by shaping
the phospholipid composition of retinal membranes", Communications Biology 7, 1027 (2024).
https://doi.org/10.1038/s42003-024-06691-8
Source data: Supplementary Data 2 (42003_2024_6691_MOESM4_ESM.xlsx), sheet 'Figure 7', panel d (sheet rows
13-1761), transcribed in PMC11339274-rod-expression-source-data.csv.

The recipe, in R:

    set.seed(42)
    wt <- rnorm(1095, mean = 1, sd = 0.005)    # stream positions    0-1094 -> WT cells,       sheet rows 13-1107
    ko <- rnorm(1749, mean = 1, sd = 0.005)    # stream positions 1095-2843 -> Acsl6-/- cells, sheet rows 13-1761

Each draw is one row (one cell) of the sheet. Its value is repeated in every gene column of that row, except in
the cells that hold a different, larger value (called 'other' below). The 'Rho' columns do not contain it.

Which cells belong to which draw: the WT block is columns B-H (sheet rows 13-1107). The Acsl6-/- block is columns
K-Q (rows 13-1107) and, for rows 1108-1761, columns L-Q plus column B (the sheet's 'Srebf1 (WT)' column continues
below row 1107 with Acsl6-/- draws). Column labels in compare.csv are the sheet's own.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne Twister, two
uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R` gives the same numbers from R itself.

What 'reproduced' means here: |published - generated| <= 1e-12 (the workbook stores 15-16 significant digits).
Cells that differ are not claimed; compare.csv lists them with their difference.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC11339274-rod-expression-source-data.csv"
SEED = 42
N_WT, N_KO = 1095, 1749
FIRST_ROW, LAST_WT_ROW = 13, 13 + N_WT - 1          # 13 and 1107
TOL = 1e-12
EXPECTED = {"gene_cells": 19210, "reproduced_cells": 17649, "other_cells": 1561}    # transcription check


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_unif(seed, n):
    """R: set.seed(seed); runif(n) as floats (Mersenne Twister, R's own seed scrambling)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                                   # R: initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                                  # R: 625 words, the first one is overwritten
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}   # R: dummy[0] = 624
    raw = bg.random_raw(n).astype(np.float64)
    u = raw * 2.3283064365386963e-10                      # R: MT_genrand() = genrand * 2^-32
    return np.clip(u, 0.5 * 2.328306437080797e-10, 1 - 0.5 * 2.328306437080797e-10)   # R: fixup()


def qnorm(p):
    """R's qnorm(p), lower tail, mean 0, sd 1 (Wichura's AS 241), vectorised."""
    p = np.asarray(p, dtype=np.float64)
    q = p - 0.5
    out = np.empty_like(p)
    c = np.abs(q) <= 0.425
    r = 0.180625 - q[c] * q[c]
    out[c] = q[c] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                         + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    t = ~c
    r = np.where(q[t] < 0, p[t], 1.0 - p[t])
    r = np.sqrt(-np.log(r))
    val = np.empty_like(r)
    m = r <= 5.0
    a = r[m] - 1.6
    val[m] = (((((((a * 7.7454501427834140764e-4 + 0.0227238449892691845833) * a + 0.24178072517745061177) * a
                  + 1.27045825245236838258) * a + 3.64784832476320460504) * a + 5.7694972214606914055) * a
               + 4.6303378461565452959) * a + 1.42343711074968357734) / (
        ((((((a * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * a + 0.0151986665636164571966) * a
            + 0.14810397642748007459) * a + 0.68976733498510000455) * a + 1.6763848301838038494) * a
          + 2.05319162663775882187) * a + 1.0)
    a = r[~m] - 5.0
    val[~m] = (((((((a * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * a + 0.0012426609473880784386) * a
                   + 0.026532189526576123093) * a + 0.29656057182850489123) * a + 1.7848265399172913358) * a
                + 5.4637849111641143699) * a + 6.6579046435011037772) / (
        ((((((a * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * a + 1.8463183175100546818e-5) * a
            + 7.868691311456132591e-4) * a + 0.0148753612908506148525) * a + 0.13692988092273580531) * a
          + 0.59983220655588793769) * a + 1.0)
    val = np.where(q[t] < 0, -val, val)
    out[t] = val
    return out


def r_rnorm(seed, n):
    """R: set.seed(seed); rnorm(n)  (norm.type 'Inversion': two uniforms per normal, BIG = 2^27)."""
    big = 134217728.0
    u = r_unif(seed, 2 * n)
    u1, u2 = u[0::2], u[1::2]
    return qnorm((np.floor(big * u1) + u2) / big)


# ---------------------------------------------------------------- the sheet -------------
def load():
    with open(DATA, encoding="utf-8", newline="") as f:
        rd = csv.reader(f)
        header = next(rd)
        rows = [r for r in rd]
    return header, rows


def gene_columns(header):
    """(column index, header, group) of the 14 gene columns; the two 'Rho' columns are left out."""
    out = []
    for j, h in enumerate(header):
        if j == 0 or " Rho " in h:
            continue
        out.append((j, h, "WT" if h.endswith("(WT)") else "Acsl6-/-"))
    return out


def draw_for(row, col_group, wt, ko):
    """The generated value for a cell: the row's WT draw for WT-block cells, the row's Acsl6-/- draw otherwise."""
    i = row - FIRST_ROW
    belongs_to_wt = col_group == "WT" and row <= LAST_WT_ROW        # column B below row 1107 holds Acsl6-/- draws
    return wt[i] if belongs_to_wt else ko[i]


def score(seed, offset, header, rows):
    """Number of gene cells and of rows reproduced by 1 + 0.005 * z[offset + position]."""
    z = r_rnorm(seed, offset + N_WT + N_KO)[offset:]
    wt = 1.0 + 0.005 * z[:N_WT]
    ko = 1.0 + 0.005 * z[N_WT:N_WT + N_KO]
    gcols = gene_columns(header)
    cells = ok_cells = 0
    row_hit = {}
    for r in rows:
        row = int(r[0])
        for j, h, g in gcols:
            if r[j] == "":
                continue
            cells += 1
            belongs_to_wt = g == "WT" and row <= LAST_WT_ROW
            hit = abs(float(r[j]) - draw_for(row, g, wt, ko)) <= TOL
            ok_cells += hit
            key = (row, "WT" if belongs_to_wt else "Acsl6-/-")
            row_hit[key] = row_hit.get(key, False) or hit
    return cells, ok_cells, sum(row_hit.values()), len(row_hit), wt, ko


def main():
    header, rows = load()
    cells, ok_cells, ok_rows, n_rows, wt, ko = score(SEED, 0, header, rows)

    # compare.csv: identifier column first, then published / generated / diff for every gene column
    gcols = gene_columns(header)
    fieldnames = ["sheet_row"]
    for _, h, _ in gcols:
        fieldnames += [h + "_published", h + "_generated", h + "_diff"]
    out = []
    per_col = {h: [0, 0] for _, h, _ in gcols}
    for r in rows:
        row = int(r[0])
        rec = {"sheet_row": row}
        for j, h, g in gcols:
            if r[j] == "":
                rec.update({h + "_published": "", h + "_generated": "", h + "_diff": ""})
                continue
            gen = float(draw_for(row, g, wt, ko))
            d = float(r[j]) - gen
            rec[h + "_published"] = r[j]
            rec[h + "_generated"] = repr(gen)
            rec[h + "_diff"] = "0" if d == 0 else f"{d:.2e}"
            per_col[h][0] += abs(d) <= TOL
            per_col[h][1] += 1
        out.append(rec)
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames)
        w.writeheader()
        w.writerows(out)

    print("gene cells equal to their row's generated draw, per column (the rest are the 'other' cells):")
    for h, (k, n) in per_col.items():
        print(f"  {h}: {k} of {n}")
    print(f"gene cells: {ok_cells} of {cells} equal the generated draw; {cells - ok_cells} are 'other' values "
          f"(not claimed; listed in compare.csv)")
    hits = [rec[h + "_diff"] for rec in out for _, h, _ in gcols if rec[h + "_diff"] != ""]
    small = [float(d) for d in hits if abs(float(d)) <= TOL]
    print(f"reproduced cells: {sum(d == 0 for d in small)} identical as doubles, the rest within "
          f"{max(abs(d) for d in small):.1e} (the workbook stores 15-16 significant digits)")

    # controls: the same test with another seed, and with the stream shifted by one draw
    c1 = score(43, 0, header, rows)[1]
    c2 = score(SEED, 1, header, rows)[1]
    print(f"controls: set.seed(43) reproduces {c1} cells; set.seed(42) shifted by one draw reproduces {c2} cells")

    ok = (cells == EXPECTED["gene_cells"] and ok_cells == EXPECTED["reproduced_cells"]
          and cells - ok_cells == EXPECTED["other_cells"] and ok_rows == n_rows == N_WT + N_KO
          and c1 == 0 and c2 == 0)
    print(f"\n{ok_rows} of {n_rows} rows (cells of the plot) have their draw, stream positions 0-{N_WT + N_KO - 1}, "
          f"reproduced exactly by at least one published gene cell.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
