#!/usr/bin/env Rscript
library(data.table)

rates <- c(0, 25, 50, 75, 90)
methods <- c("std", "synsurr", "pop", "single_imputation", "naive_all", "oracle")
labels <- c("Classical", "SynSurr", "POP-GWAS", "Single imputation", "Naive", "Oracle")
colors <- c("#2675BD", "#D64B28", "#16866C", "#C34D98", "#D89B17", "#8051A5")

p_columns <- paste0(methods, "_p")
discoveries <- recovery <- matrix(NA_real_, length(rates), length(methods))
for (i in seq_along(rates)) {
  gwas <- fread(paste0("gwas_", rates[i], ".tsv.gz"))
  hits <- as.matrix(gwas[, ..p_columns]) < 5e-8
  hits[is.na(hits)] <- FALSE
  if (rates[i] == 0) hits[, "pop_p"] <- hits[, "std_p"]

  holdout_hits <- which(gwas$holdout_p < 5e-8)
  discoveries[i, ] <- colSums(hits)
  if (length(holdout_hits)) recovery[i, ] <- 100 * colMeans(hits[holdout_hits, , drop = FALSE])
}

png("cystatin_ablation.png", width = 1800, height = 850, res = 150)
par(mfrow = c(1, 2), mar = c(5, 5, 2, 1))
matplot(rates, discoveries, type = "b", pch = 1:6, lty = 1, lwd = 2, col = colors,
        ylim = c(0, max(1, discoveries) * 1.1),
        xlab = "Cystatin C missingness (%)", ylab = "Significant SNPs")
legend("bottomleft", labels, col = colors, pch = 1:6, lty = 1, bty = "n", cex = 0.8)
matplot(rates, recovery, type = "b", pch = 1:6, lty = 1, lwd = 2, col = colors,
        ylim = c(0, 100),
        xlab = "Cystatin C missingness (%)", ylab = "Holdout hit recovery (%)")
invisible(dev.off())
