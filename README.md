# Cystatin C GWAS

- `prepare.R` builds the complete-case cohort and creates training, discovery, and holdout splits.
- `predict.py` fits TabPFN on the training split and predicts Cystatin C in the discovery and holdout splits.
- `gwas.R` runs the GWAS across five levels of Cystatin C missingness.
- `plot.R` plots genome-wide significant SNP counts and recovery of holdout GWAS hits.

## Packages

- R — `data.table`, `BEDMatrix`, `RNOmni`, and `SurrogateRegression` with `FitBNR`
- Python — `numpy`, `pandas`, and `tabpfn==9.2.0`
