#!/usr/bin/env Rscript
library(data.table)

# Run in the directory containing the input files.
seed <- 1997L

# Load baseline phenotypes, genetic sex, and the first ten genetic PCs.
pcs <- paste0("PC", 1:10)
panel <- as.data.table(readRDS("ukb_cystatin_panel.rds"))
genetics <- readRDS("field_50_cleaned.rds")
panel[, f.eid := as.character(f.eid)]
genetics[, f.eid := as.character(f.eid)]
genetic_columns <- c("f.eid", "f.22001.0.0", pcs)
d <- merge(panel, genetics[, ..genetic_columns], by = "f.eid", all.x = TRUE)

# Rename the UKB fields used to predict baseline Cystatin C (mg/L).
d[, `:=`(
  y = f.30720.0.0, age = f.21022.0.0, sex = f.22001.0.0,
  creatinine = f.30700.0.0, bmi = f.21001.0.0, urea = f.30670.0.0,
  albumin = f.30600.0.0, glucose = f.30740.0.0, hba1c = f.30750.0.0,
  diabetes = f.2443.0.0, hdl = f.30760.0.0, ldl = f.30780.0.0,
  triglycerides = f.30870.0.0, smoking = f.20116.0.0
)]
d[, sbp := rowMeans(cbind(f.4080.0.0, f.4080.0.1), na.rm = TRUE)]
d[, dbp := rowMeans(cbind(f.4079.0.0, f.4079.0.1), na.rm = TRUE)]
d[!diabetes %in% c(0, 1), diabetes := NA_real_]
d[!smoking %in% c(0, 1, 2), smoking := NA_real_]

# UKB field 6150 has four slots. Codes 1–3 indicate CVD, 4 means
# hypertension, and -7 means none. Leave unanswered questions missing.
heart_columns <- paste0("f.6150.0.", 0:3)
heart <- as.matrix(d[, ..heart_columns])
has_hypertension <- rowSums(heart == 4, na.rm = TRUE) > 0
has_cvd <- rowSums(heart == 1 | heart == 2 | heart == 3, na.rm = TRUE) > 0
answered <- has_hypertension | has_cvd | rowSums(heart == -7, na.rm = TRUE) > 0
d[, hypertension := ifelse(answered, as.integer(has_hypertension), NA_integer_)]
d[, cvd := ifelse(answered, as.integer(has_cvd), NA_integer_)]

# Keep participants with positive Cystatin C and all 17 baseline predictors.
predictors <- c("age", "sex", "creatinine", "bmi", "urea", "albumin", "glucose",
                "hba1c", "diabetes", "sbp", "dbp", "hypertension", "hdl", "ldl",
                "triglycerides", "cvd", "smoking")
has_cystatin <- is.finite(d$y) & d$y > 0
missing_predictors <- !is.finite(as.matrix(d[, ..predictors]))
complete <- has_cystatin & rowSums(missing_predictors) == 0
missing <- data.table(
  variable = predictors,
  n_missing_among_observed_target = colSums(missing_predictors[has_cystatin, ])
)
cohort_flow <- data.table(
  stage = c("panel", "observed_positive_target", "complete_case_target_and_predictors"),
  n = c(nrow(panel), sum(has_cystatin), sum(complete))
)

# Apply the ancestry and KING filters. Align KING-in participants to the
# genotype sample before splitting.
ancestry <- fread("Ancestry.tab")
ancestry_ids <- as.character(ancestry$f.eid[!is.na(ancestry$f.22006.0.0)])
columns <- c("f.eid", "y", predictors, pcs)
d <- d[complete & f.eid %in% ancestry_ids, ..columns]
cohort_flow <- rbind(cohort_flow, list("complete_case_and_ancestry", nrow(d)))

king_in <- as.character(fread("final.king.cutoff.in.id")[[1]])
king_out <- as.character(fread("final.king.cutoff.out.id")[[1]])
train_columns <- c("f.eid", "y", predictors)
train <- d[f.eid %in% king_out, ..train_columns]
eligible <- d[f.eid %in% king_in]
eligible <- eligible[rowSums(!is.finite(as.matrix(eligible[, ..pcs]))) == 0]
cohort_flow <- rbind(cohort_flow, list("king_in_with_complete_pcs_before_genotype_alignment", nrow(eligible)))
genotype_ids <- as.character(fread("allchromosome.fam", header = FALSE)[[2]])
eligible <- eligible[f.eid %in% genotype_ids]

# Keep the original ID order and seeds so the split and nested masks repeat.
setorder(train, f.eid)
setorder(eligible, f.eid)
set.seed(seed)
holdout_rows <- sample.int(nrow(eligible))[seq_len(floor(0.3 * nrow(eligible)))]
holdout <- eligible[holdout_rows]
ablation <- eligible[-holdout_rows]
set.seed(seed + 1L)
ablation[, mask_order := sample.int(.N)]

# Save cohort sizes for the report.
counts <- data.table(field = 30720L, n_train = nrow(train),
                     n_holdout = nrow(holdout), n_ablation = nrow(ablation))
fwrite(train, "train.csv")
fwrite(holdout, "holdout.csv")
fwrite(ablation, "ablation.csv")
splits <- rbind(holdout[, .(f.eid, split = "holdout")],
                ablation[, .(f.eid, split = "ablation")])
fwrite(splits, "splits.csv")
fwrite(counts, "sample_counts.csv")
fwrite(cohort_flow, "cohort_flow.csv")
fwrite(missing, "predictor_missingness.csv")
