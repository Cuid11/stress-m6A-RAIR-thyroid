# In-silico knockout of m6A regulators in GSE184362 thyrocytes (scTenifoldKnk).
#
# Input: pilot分析/data/a2_thyrocytes.mtx + a2_genes.txt (exported by
#        04_singlecell/a2_export_for_R.py: 5,000 thyrocytes x 3,059 genes,
#        CP10k scale, seed 42; universe = top-3000 variable genes + signature/
#        TDS/regulator genes)
# Output: a2_ko_<GENE>.csv per KO (diffRegulation table: gene, distance, Z, FC,
#         p.value, p.adj, direction, directionScore)
#
# Copy the three exported files to an ASCII-only path before running
# (scipy/R both mishandle non-ASCII paths on Windows).

library(scTenifoldKnk)
library(Matrix)

DAT <- "D:/a2_tmp"   # adjust to your ASCII staging directory
m <- readMM(file.path(DAT, "a2_thyrocytes.mtx"))   # cells x genes
m <- t(m)                                          # genes x cells
rownames(m) <- readLines(file.path(DAT, "a2_genes.txt"))
colnames(m) <- paste0("cell", seq_len(ncol(m)))
cat("matrix:", nrow(m), "genes x", ncol(m), "cells\n")

for (g in c("IGF2BP2", "IGF2BP3", "FTO", "ALKBH5")) {
  cat("KO:", g, "\n")
  res <- scTenifoldKnk(countMatrix = m, gKO = g, qc = FALSE,
                       nc_nNet = 10, nc_nCells = 500, seed = 42)
  dr <- res$diffRegulation
  write.csv(dr, file.path(DAT, paste0("a2_ko_", g, ".csv")), row.names = FALSE)
  cat("  significant (FDR<0.05):", sum(dr$p.adj < 0.05), "/", nrow(dr), "\n")
}
cat("ALL DONE\n")
