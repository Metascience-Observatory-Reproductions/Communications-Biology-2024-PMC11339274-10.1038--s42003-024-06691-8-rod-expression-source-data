# Regenerate the near-1 values of the Fig. 7d source data of PMC11339274 with base R.
# Same recipe as replay.py; exits non-zero on any mismatch. Needs PMC11339274-rod-expression-source-data.csv
# in the working directory.
#
#   set.seed(42)
#   wt <- rnorm(1095, 1, 0.005)   # stream positions    0-1094 -> WT cells,        sheet rows 13-1107
#   ko <- rnorm(1749, 1, 0.005)   # stream positions 1095-2843 -> Acsl6-/- cells,  sheet rows 13-1761
#
# Each draw is one row of the sheet and is repeated in the gene columns of that row, except in 'other' cells.
# Column B ('Srebf1 (WT)') continues below row 1107 with Acsl6-/- draws, as the python replay explains.

pub <- read.csv("PMC11339274-rod-expression-source-data.csv", encoding = "UTF-8", check.names = FALSE,
                colClasses = "character", stringsAsFactors = FALSE)

set.seed(42)
wt <- rnorm(1095, 1, 0.005)
ko <- rnorm(1749, 1, 0.005)

tol <- 1e-12
rows <- as.integer(pub[["sheet_row"]])
gene_cols <- setdiff(names(pub), c("sheet_row", grep(" Rho ", names(pub), value = TRUE)))

cells <- 0; ok_cells <- 0
row_hit <- list()
for (h in gene_cols) {
  group_wt <- grepl("\\(WT\\)$", h)
  for (k in seq_along(rows)) {
    if (pub[[h]][k] == "") next
    row <- rows[k]; i <- row - 12
    belongs_wt <- group_wt && row <= 1107
    gen <- if (belongs_wt) wt[i] else ko[i]
    hit <- abs(as.numeric(pub[[h]][k]) - gen) <= tol
    cells <- cells + 1; ok_cells <- ok_cells + hit
    key <- paste(row, if (belongs_wt) "WT" else "KO")
    row_hit[[key]] <- isTRUE(row_hit[[key]]) || hit
  }
}
n_rows <- length(row_hit); ok_rows <- sum(unlist(row_hit))
cat(sprintf("gene cells: %d of %d equal the generated draw; %d are 'other' values (not claimed)\n",
            ok_cells, cells, cells - ok_cells))
cat(sprintf("\n%d of %d rows (cells of the plot) have their draw, stream positions 0-2843, reproduced by at least one published gene cell, in R.\n",
            ok_rows, n_rows))
quit(status = if (ok_rows == n_rows && n_rows == 2844 && ok_cells == 17649) 0 else 1)
