#!/usr/bin/env Rscript
library(data.table)
library(BEDMatrix)
library(SurrogateRegression)

ablation <- fread("ablation.csv", colClasses = c(f.eid = "character"))
holdout <- fread("holdout.csv", colClasses = c(f.eid = "character"))
predictions <- fread("predictions.csv", colClasses = c(f.eid = "character"))
genotypes <- BEDMatrix("allchromosome.bed", simple_names = TRUE)
variants <- fread("allchromosome.bim", col.names = c("CHR", "SNP", "CM", "POS", "A1", "A2"))

discovery_rows <- match(ablation$f.eid, rownames(genotypes))
holdout_rows <- match(holdout$f.eid, rownames(genotypes))
yhat <- predictions$yhat[match(ablation$f.eid, predictions$f.eid)]

covariates <- c("age", "sex", paste0("PC", 1:10))
x <- cbind(intercept = 1, as.matrix(ablation[, ..covariates]))
x_holdout <- cbind(intercept = 1, as.matrix(holdout[, ..covariates]))
q_all <- qr(x)
q_holdout <- qr(x_holdout)

y_oracle <- qnorm((rank(ablation$y) - 0.375) / (nrow(ablation) + 0.25))
y_holdout <- qnorm((rank(holdout$y) - 0.375) / (nrow(holdout) + 0.25))
y_surrogate <- qnorm((rank(yhat) - 0.375) / (length(yhat) + 0.25))

snps <- seq_len(nrow(variants))
blocks <- split(snps, ceiling(snps / 2000))

for (rate in c(0, 0.25, 0.5, 0.75, 0.9)) {
  # Mask the raw outcome before transforming it.
  masked <- ablation$mask_order <= floor(rate * nrow(ablation))
  labeled <- which(!masked)
  unlabeled <- which(masked)
  imputed <- ablation$y
  imputed[masked] <- yhat[masked]
  y_imputed <- qnorm((rank(imputed) - 0.375) / (length(imputed) + 0.25))
  y_observed <- rep(NA_real_, nrow(ablation))
  y_observed[labeled] <- qnorm((rank(ablation$y[labeled]) - 0.375) / (length(labeled) + 0.25))

  q_labeled <- qr(x[labeled, , drop = FALSE])
  if (length(unlabeled)) {
    q_unlabeled <- qr(x[unlabeled, , drop = FALSE])
    r <- cor(qr.resid(q_labeled, y_observed[labeled]),
             qr.resid(q_labeled, y_surrogate[labeled]))
    correction <- r * length(unlabeled) / nrow(ablation)
  }

  results <- vector("list", length(blocks))
  for (block in seq_along(blocks)) {
    cols <- blocks[[block]]
    g <- genotypes[discovery_rows, cols, drop = FALSE]
    g_holdout <- genotypes[holdout_rows, cols, drop = FALSE]

    # Fill missing genotypes with the SNP mean within each cohort.
    for (cohort in c("discovery", "holdout")) {
      dosage <- if (cohort == "discovery") g else g_holdout
      missing <- which(is.na(dosage), arr.ind = TRUE)
      means <- colMeans(dosage, na.rm = TRUE)
      means[is.nan(means)] <- 0
      dosage[missing] <- means[missing[, 2]]
      if (cohort == "discovery") g <- dosage else g_holdout <- dosage
    }

    g_labeled <- g[labeled, , drop = FALSE]
    # Regress out the covariates, then fit all SNPs in the block together.
    estimates <- list()
    for (method in c("std", "oracle", "holdout", "naive_all",
                     "single_imputation", "yhat_lab", "naive_unlab")) {
      if (method == "naive_unlab" && !length(unlabeled)) next
      y <- switch(method, std = y_observed[labeled], oracle = y_oracle,
        holdout = y_holdout, naive_all = y_surrogate, single_imputation = y_imputed,
        yhat_lab = y_surrogate[labeled], naive_unlab = y_surrogate[unlabeled])
      q <- switch(method, std = q_labeled, yhat_lab = q_labeled,
                  holdout = q_holdout, naive_unlab = q_unlabeled, q_all)
      dosage <- switch(method, std = g_labeled, yhat_lab = g_labeled,
                       holdout = g_holdout, naive_unlab = g[unlabeled, , drop = FALSE], g)
      x_res <- qr.resid(q, dosage)
      y_res <- qr.resid(q, y)
      ss <- colSums(x_res^2)
      ss[ss <= 1e-12] <- NA_real_
      beta <- colSums(x_res * y_res) / ss
      df <- length(y_res) - ncol(q$qr) - 1L
      se <- sqrt(pmax(0, sum(y_res^2) - beta^2 * ss) / (df * ss))
      estimates[[method]] <- list(beta = beta, se = se, p = 2 * pnorm(-abs(beta / se)))
    }

    empty <- rep(NA_real_, length(cols))
    pop <- list(beta = empty, se = empty, p = empty)
    synsurr <- estimates$std
    if (length(unlabeled)) {
      std <- estimates$std
      lab <- estimates$yhat_lab
      unlab <- estimates$naive_unlab
      pop$beta <- std$beta + correction * (unlab$beta - lab$beta)
      variance <- std$se^2 + correction^2 * (lab$se^2 + unlab$se^2) -
        2 * correction * r * std$se * lab$se
      pop$se <- sqrt(ifelse(variance >= 0, variance, NA_real_))
      pop$p <- 2 * pnorm(-abs(pop$beta / pop$se))

      synsurr <- list(beta = empty, se = empty, p = empty)
      for (j in seq_along(cols)) {
        if (sum((g[, j] - mean(g[, j]))^2) < 1e-12) next
        fit <- FitBNR(t = y_observed, s = y_surrogate, X = cbind(g = g[, j], x))
        tab <- fit@Regression.tab
        row <- tab[tab$Outcome == "Target" & tab$Coefficient == "g", ]
        synsurr$beta[j] <- row$Point
        synsurr$se[j] <- row$SE
        synsurr$p[j] <- row$p
      }
    }

    if (!length(unlabeled)) estimates$naive_unlab <- list(beta = empty, se = empty, p = empty)
    estimates$pop <- pop
    estimates$synsurr <- synsurr

    result <- variants[cols, .(SNP, CHR, POS, A1, A2)]
    result[, `:=`(AF_A1 = colMeans(g) / 2, n_labeled = length(labeled),
                  n_unlabeled = length(unlabeled), n_holdout = nrow(holdout),
                  synsurr_failed = 0L)]
    for (method in c("std", "oracle", "holdout", "naive_all", "single_imputation",
                     "naive_unlab", "yhat_lab", "pop", "synsurr")) {
      for (stat in c("beta", "se", "p")) {
        set(result, j = paste0(method, "_", stat), value = estimates[[method]][[stat]])
      }
    }
    results[[block]] <- result
  }
  fwrite(rbindlist(results), paste0("gwas_", 100 * rate, ".tsv.gz"), sep = "\t")
}
