"""Transcribe sheet 'Figure 7' of Supplementary Data 2 (42003_2024_6691_MOESM4_ESM.xlsx) into CSV.

Reads sources/42003_2024_6691_MOESM4_ESM.xlsx (copy of the workbook from the article's
supplementary files; not committed) and writes
  PMC11339274-rod-expression-source-data.csv   panel d: sheet rows 13-1761, columns B-I and K-R
  panel_b.csv                                  panel b: sheet rows 3-6
Cells keep their sheet position: 'sheet_row' is the row number in Excel, the column header is
'<column letter> <gene> (<group>)'. Empty cells stay empty. Numbers are written with repr().
Needs openpyxl (only this script needs it; replay.py and checks.py read the CSV files).
"""
import csv
from pathlib import Path
import openpyxl

HERE = Path(__file__).resolve().parent
wb = openpyxl.load_workbook(HERE / "sources" / "42003_2024_6691_MOESM4_ESM.xlsx", data_only=True)
ws = wb["Figure 7"]

# --- panel d -------------------------------------------------------------------------------
cols = []
for letter in "BCDEFGHIKLMNOPQR":
    group = "WT" if letter <= "I" else "Acsl6-/-"
    cols.append((letter, f"{letter} {ws[letter + '12'].value} ({group})"))
with open(HERE / "PMC11339274-rod-expression-source-data.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["sheet_row"] + [h for _, h in cols])
    for r in range(13, ws.max_row + 1):
        row = [r]
        for letter, _ in cols:
            v = ws[f"{letter}{r}"].value
            row.append("" if v is None else repr(v))
        w.writerow(row)

# --- panel b -------------------------------------------------------------------------------
with open(HERE / "panel_b.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["gene"] + [f"WT {i}" for i in range(1, 7)] + [f"Acsl6-/- {i}" for i in range(1, 7)] + ["p-value"])
    for r in (4, 5, 6):
        vals = [ws.cell(r, c).value for c in range(3, 15)]       # C..N: six WT then six Acsl6-/-
        w.writerow([ws.cell(r, 2).value] + [repr(v) for v in vals] + [repr(ws.cell(r, 16).value)])
print("written")
