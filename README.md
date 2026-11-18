# Reproducing data in "Acyl-CoA synthetase 6 controls rod photoreceptor function and survival by shaping the phospholipid composition of retinal membranes" with a random number generator

**Summary**

- In Supplementary Data 2, sheet "Figure 7" (source data for panel d, "Expression levels of selected genes in rod photoreceptor fractions"), 17,649 of 19,210 gene cells hold a value equal to a standard-normal draw, `1 + 0.005 * z`, from R's `set.seed(42)`; the other 1,561 gene cells and the two "Rho" columns are not reproduced.
- The recipe is two consecutive calls: `rnorm(1095, 1, 0.005)` for the WT block, then `rnorm(1749, 1, 0.005)` for the Acsl6-/- block. Each draw is one sheet row, repeated across the gene columns of that row. All 2,844 draws (stream positions 0-2843, one per row) are found in the published cells, to within 4.4e-16.
- The paper does not say that these values were generated. Its Data availability statement calls the file "the source data displayed in the plots on the figures of main text", and the text says the changes were visible in "an increased fraction of rods containing these transcripts". A plausible reading is that the near-1 values are placeholder positions for rods without detected transcript; the paper does not say so.
- Controls in `replay.py`: seed 43, or seed 42 shifted by one draw, reproduces 0 cells.

## Paper

Wang Y., Becker S., Finkelstein S., Dyka F. M., Liu H., Eminhizer M., Hao Y., Brush R. S., Spencer W. J., Arshavsky V. Y., Ash J. D., Du J., Agbaga M.-P., Vinberg F., Ellis J. M., Lobanova E. S. "Acyl-CoA synthetase 6 controls rod photoreceptor function and survival by shaping the phospholipid composition of retinal membranes". *Communications Biology* 7, article 1027 (2024). DOI: [10.1038/s42003-024-06691-8](https://doi.org/10.1038/s42003-024-06691-8). Europe PMC: [PMC11339274](https://europepmc.org/article/PMC/PMC11339274).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Supplementary Data 2 (`42003_2024_6691_MOESM4_ESM.xlsx`), sheet "Figure 7", panel d (sheet rows 13-1761). The sheet has one row per cell and one column per gene, for WT (Acsl6+/+) and Acsl6-/- mice: Srebf1, Srebf2, Scd1, Scd2, Fads1, Fads2, Stat3, Rho. The sheet's own labels are in `PMC11339274-rod-expression-source-data.csv`, which transcribes the panel row by row; panel b (rows 3-6) is in `panel_b.csv`.

What the paper says about these values:

- Legend of Fig. 7: "d Expression levels of selected genes in rod photoreceptor fractions of indicated mice (see also Supplementary Table 1)." (Results, Fig. 7 legend)
- Results: "These changes were evident from both higher average values and an increased fraction of rods containing these transcripts (Fig. 7d, see also Supplementary Table 1)."
- Data availability: "Supplementary Data 2 file contains the source data displayed in the plots on the figures of main text."
- Methods (Transcriptomics analysis and RNA ISH): single-cell data were "further analyzed in RStudio with functions from Seurat". Nothing in the paper mentions simulated, random, jittered or placeholder values, or a random seed.

## Finding

The generating recipe, in R:

```r
set.seed(42)
wt <- rnorm(1095, mean = 1, sd = 0.005)   # WT cells,         sheet rows 13-1107
ko <- rnorm(1749, mean = 1, sd = 0.005)   # Acsl6-/- cells,   sheet rows 13-1761
```

- **What matches.** Sheet row *r* of the WT block holds `wt[r - 12]` in the gene columns B-H, and row *r* of the Acsl6-/- block holds `ko[r - 12]` in columns K-Q. Both blocks sit consecutively in one stream, so one program drew the WT cells first and the Acsl6-/- cells next.
- **Counts.** 19,210 gene cells; 17,649 equal their row's draw (10,713 identical as doubles, the rest within 4.4e-16, because the workbook stores 15-16 digits). Every one of the 1,095 WT rows and 1,749 Acsl6-/- rows has at least one such cell, so none of the 2,844 draws is missing.
- **Ranges.** The 2,844 near-1 values have mean 0.99997 and SD 0.00499 (WT 0.9831-1.0175, Acsl6-/- 0.9840-1.0179), as `1 + 0.005 * z` predicts.
- **Not reproduced.** 1,561 gene cells hold a larger value (1.41-3.98); in 198 rows two or more of these cells hold the identical value. The "Rho" columns (4.08-7.63) are also not reproduced. A screen of both against every indexed generator and seed found no match (`screen/`).
- **Sheet layout.** The WT block is rows 13-1107 and the Acsl6-/- block rows 13-1761. Column B ("Srebf1", under the WT heading) continues below row 1107 with Acsl6-/- draws, since column K stops at row 1107. `replay.py` handles that explicitly. The two "Scd2" columns (E, N) stop at row 1085.
- **The paper does not say the near-1 values were generated.** It does not say what they represent.

Run `python replay.py`. It prints:

```
gene cells: 17649 of 19210 equal the generated draw; 1561 are 'other' values (not claimed; listed in compare.csv)
reproduced cells: 10713 identical as doubles, the rest within 4.4e-16 (the workbook stores 15-16 significant digits)
controls: set.seed(43) reproduces 0 cells; set.seed(42) shifted by one draw reproduces 0 cells

2844 of 2844 rows (cells of the plot) have their draw, stream positions 0-2843, reproduced exactly by at least one published gene cell.
```

`Rscript replay.R` gives the same counts from R itself.

## Published vs generated values

Four gene columns per block, rounded to 4 decimals here (`compare.csv` has all columns at full precision). The generated value is the row's draw. Row 14 shows an "other" cell (2.3733 where the draw is 0.9972), and row 1760 of the Acsl6-/- block another (2.5318).

WT block (rows 13-1107):

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">C Srebf2 (WT)</th><th colspan="2">D Scd1 (WT)</th><th colspan="2">F Fads1 (WT)</th><th colspan="2">G Fads2 (WT)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>13</td><td>1.0069</td><td>1.0069</td><td>1.0069</td><td>1.0069</td><td>1.0069</td><td>1.0069</td><td>1.0069</td><td>1.0069</td></tr>
<tr><td>14</td><td>2.3733</td><td>0.9972</td><td>0.9972</td><td>0.9972</td><td>0.9972</td><td>0.9972</td><td>0.9972</td><td>0.9972</td></tr>
<tr><td>15</td><td>1.0018</td><td>1.0018</td><td>1.0018</td><td>1.0018</td><td>1.0018</td><td>1.0018</td><td>1.0018</td><td>1.0018</td></tr>
<tr><td>16</td><td>1.0032</td><td>1.0032</td><td>1.0032</td><td>1.0032</td><td>1.0032</td><td>1.0032</td><td>1.0032</td><td>1.0032</td></tr>
<tr><td colspan="9">...</td></tr>
<tr><td>1106</td><td>0.9947</td><td>0.9947</td><td>0.9947</td><td>0.9947</td><td>0.9947</td><td>0.9947</td><td>0.9947</td><td>0.9947</td></tr>
<tr><td>1107</td><td>1.0013</td><td>1.0013</td><td>1.0013</td><td>1.0013</td><td>1.0013</td><td>1.0013</td><td>1.0013</td><td>1.0013</td></tr>
</table>

Acsl6-/- block (rows 13-1761):

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">L Srebf2 (Acsl6-/-)</th><th colspan="2">M Scd1 (Acsl6-/-)</th><th colspan="2">O Fads1 (Acsl6-/-)</th><th colspan="2">P Fads2 (Acsl6-/-)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>13</td><td>1.0019</td><td>1.0019</td><td>1.0019</td><td>1.0019</td><td>1.0019</td><td>1.0019</td><td>1.0019</td><td>1.0019</td></tr>
<tr><td>14</td><td>1.0063</td><td>1.0063</td><td>1.0063</td><td>1.0063</td><td>1.0063</td><td>1.0063</td><td>1.0063</td><td>1.0063</td></tr>
<tr><td>15</td><td>1.0016</td><td>1.0016</td><td>1.0016</td><td>1.0016</td><td>1.0016</td><td>1.0016</td><td>1.0016</td><td>1.0016</td></tr>
<tr><td>16</td><td>0.9993</td><td>0.9993</td><td>0.9993</td><td>0.9993</td><td>0.9993</td><td>0.9993</td><td>0.9993</td><td>0.9993</td></tr>
<tr><td colspan="9">...</td></tr>
<tr><td>1760</td><td>1.0052</td><td>1.0052</td><td>2.5318</td><td>1.0052</td><td>1.0052</td><td>1.0052</td><td>1.0052</td><td>1.0052</td></tr>
<tr><td>1761</td><td>0.9997</td><td>0.9997</td><td>0.9997</td><td>0.9997</td><td>0.9997</td><td>0.9997</td><td>0.9997</td><td>0.9997</td></tr>
</table>

## Supporting observations

`python checks.py` prints each of these:

1. **Layout.** Per-column cell counts and row ranges.
2. **One value per row.** In each row and genotype, all cells below 1.2 are identical: 0 of 2,844 rows have two different near-1 values. The 17,649 near-1 cells are exactly the cells reproduced.
3. **Near-1 distribution.** WT: n=1095, mean 0.99980, SD 0.00501; Acsl6-/-: n=1749, mean 1.00008, SD 0.00499; both pass a normality test (p=0.54 and 0.93) and do not differ (KS p=0.31).
4. **Share of "other" cells per gene column**, 1.0% (WT Scd1) to 23.9% (Acsl6-/- Scd2); Acsl6-/- is higher than WT in Srebf1 (15.3% vs 13.6%), Srebf2 (9.9% vs 7.5%), Scd2 (23.9% vs 18.1%) and Stat3 (9.9% vs 5.2%). The paper's "increased fraction of rods containing these transcripts" would match this reading of the other cells.
5. **Panel b p-values recompute.** The six-versus-six values of panel b (RNA ISH, "% of WT littermates") give WT means of 100.00 and Student t-test p-values equal to the printed ones (3.1e-05, 0.000438, 0.830005).

## Not explained

- The 1,561 "other" gene cells and both "Rho" columns: no generator, seed or stream position reproduces them.
- Why one draw per row is repeated across genes. A neutral possibility is display scatter on undetected values; the paper does not describe one.
- Why the "Scd2" columns have 1,073 cells where the other gene columns have 1,095 (WT) and 1,749 (Acsl6-/-), and why column B continues the Acsl6-/- block.
- 198 rows where two or more "other" cells share the identical value.

## Open checks

- "Detailed experimental protocols and data analysis workflows are available from the corresponding author upon reasonable request" (Data availability); the code that exported this sheet has not been seen.
- Whether the Fig. 7d plot uses these near-1 values: by eye, the plotted gene panels have a flat line at 1 and Rho spans about 4-7; this was not scripted.
- Supplementary Table 1 (fractions of rods with transcripts) is in the supplementary PDF, which was not downloaded; it could be compared with the cell shares in observation 4.
- The other sheets of the workbook were screened (1,288 sequences in total, `screen/original_screen_summary.json`); only the "Figure 7" columns were flagged.
- A web search for an earlier version (preprint, thesis) found none.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

R's `rnorm` (inversion) uses two 32-bit Mersenne Twister words per normal, after `set.seed`'s own seed scrambling; the screen names this stream `r_mt:normal:even`, seed 42, offset 0. `replay.py` implements the scrambling, the two-word pairing and Wichura's AS241 inverse normal in NumPy, without `rngdetect`. The two blocks are consecutive: the Acsl6-/- block starts at stream position 1095. `rnorm(n, 1, 0.005)` is `1 + 0.005 * z`.

The "Generator details" table above lists the blocks the screen found, one per run of consecutive draws in the single column it picked for each stretch of rows. Its column labels ('Acsl6-/-', 'p-value', 'Panel b', 'Stat3') are the screen's own names for the sheet columns O, P, B and Q of panel d (sheet rows 13-1761); 'p-value' and 'Panel b' are the headings of the separate small panel b table above, not of those cells. The kit counts 2,505 distinct draws; `replay.py` follows the same stream through every gene column and finds all 2,844.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2482, 1, 0.005)` | 2311–2481 | 171 of 171 |
| F1B2 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1768, 1, 0.005)` | 1632–1767 | 136 of 136 |
| F1B3 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2774, 1, 0.005)` | 2656–2773 | 118 of 118 |
| F1B4 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1297, 1, 0.005)` | 1197–1296 | 100 of 100 |
| F1B5 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2087, 1, 0.005)` | 1993–2086 | 94 of 94 |
| F1B6 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1603, 1, 0.005)` | 1514–1602 | 89 of 89 |
| F1B7 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2310, 1, 0.005)` | 2229–2309 | 81 of 81 |
| F1B8 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2027, 1, 0.005)` | 1947–2026 | 80 of 80 |
| F1B9 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1667, 1, 0.005)` | 1591–1666 | 76 of 76 |
| F1B10 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1239, 1, 0.005)` | 1169–1238 | 70 of 70 |
| F1B11 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1461, 1, 0.005)` | 1391–1460 | 70 of 70 |
| F1B12 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2844, 1, 0.005)` | 2775–2843 | 69 of 69 |
| F1B13 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1368, 1, 0.005)` | 1299–1367 | 69 of 69 |
| F1B14 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2183, 1, 0.005)` | 2115–2182 | 68 of 68 |
| F1B15 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Panel b' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1030, 1, 0.005)` | 963–1029 | 67 of 67 |
| F1B16 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2265, 1, 0.005)` | 2204–2264 | 61 of 61 |
| F1B17 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1746, 1, 0.005)` | 1691–1745 | 55 of 55 |
| F1B18 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1183, 1, 0.005)` | 1130–1182 | 53 of 53 |
| F1B19 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1821, 1, 0.005)` | 1770–1820 | 51 of 51 |
| F1B20 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2203, 1, 0.005)` | 2153–2202 | 50 of 50 |
| F1B21 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Panel b' | — (R's generator) | R: `set.seed(42)`, then `rnorm(623, 1, 0.005)` | 574–622 | 49 of 49 |
| F1B22 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1467, 1, 0.005)` | 1418–1466 | 49 of 49 |
| F1B23 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1941, 1, 0.005)` | 1892–1940 | 49 of 49 |
| F1B24 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2453, 1, 0.005)` | 2404–2452 | 49 of 49 |
| F1B25 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2519, 1, 0.005)` | 2470–2518 | 49 of 49 |
| F1B26 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2753, 1, 0.005)` | 2704–2752 | 49 of 49 |
| F1B27 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1869, 1, 0.005)` | 1822–1868 | 47 of 47 |
| F1B28 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1142, 1, 0.005)` | 1095–1141 | 47 of 47 |
| F1B29 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1793, 1, 0.005)` | 1747–1792 | 46 of 46 |
| F1B30 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2528, 1, 0.005)` | 2483–2527 | 45 of 45 |
| F1B31 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2603, 1, 0.005)` | 2560–2602 | 43 of 43 |
| F1B32 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2393, 1, 0.005)` | 2349–2392 | 43 of 43 |
| F1B33 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2636, 1, 0.005)` | 2596–2635 | 40 of 40 |
| F1B34 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Stat3' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2647, 1, 0.005)` | 2607–2646 | 40 of 40 |
| F1B35 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1337, 1, 0.005)` | 1298–1336 | 39 of 39 |
| F1B36 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1946, 1, 0.005)` | 1907–1945 | 39 of 39 |
| F1B37 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'p-value' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1279, 1, 0.005)` | 1240–1278 | 39 of 39 |
| F1B38 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Stat3' | — (R's generator) | R: `set.seed(42)`, then `rnorm(1535, 1, 0.005)` | 1496–1534 | 39 of 39 |
| F1B39 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Acsl6-/-' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2642, 1, 0.005)` | 2604–2641 | 38 of 38 |
| F1B40 | 42003_2024_6691_MOESM4_ESM.xlsx [Figure 7], column 'Stat3' | — (R's generator) | R: `set.seed(42)`, then `rnorm(2114, 1, 0.005)` | 2076–2113 | 38 of 38 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC11339274-rod-expression-source-data.csv` | panel d of sheet "Figure 7", transcribed (sheet rows 13-1761, columns B-I and K-R) |
| `panel_b.csv` | panel b of the same sheet |
| `replay.py` | regenerates the draws with NumPy only and compares every gene cell; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | the supporting observations (needs NumPy and SciPy) |
| `compare.csv` | published, generated and diff for every gene cell |
| `transcribe.py` | rebuilds the two CSV files from `sources/42003_2024_6691_MOESM4_ESM.xlsx` (not committed; needs openpyxl) |
| `screen/` | `rngdetect` screen of the non-reproduced cells, and a summary of the original screen |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This work was supported by National Institutes of Health grants EY030043 (E.S.L.), EY030513 (M.P.A.), EY032051 and EY031720 (J.D.A.), EY030451 (V.Y.A.), EY032462 (J.D.), EY031706 and EY034986 (F.V.), core grants P30 EY008098, EY005722, EY021725, EY014800, training grant T32 EY024234, Diabetes Research Connection and a seed grant from the University of Utah School of Medicine (S.B.), Career Development Awards (F.V. and W.J.S.), and unrestricted grants from Research to Prevent Blindness foundation to University of Pittsburgh, University of Oklahoma, University of Utah and Duke University."
