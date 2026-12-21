#### RUN ALL ####
## Reproduces every derived dataset, figure, and table from raw data, in order.

scripts <- c(
  "01_ancestry-inference.R",  # raw SNP calls -> final-ancestry.csv
  "02_age-classes.R",         # -> final-f1-data.csv, Figs S1-S2
  "03_genotype-frequencies.R",# -> freq-data.csv
  "04_assortment-models.R",   # -> Tables S4-S6, S8; Figs 2, 3, S5
  "05_hwe-tests.R",           # -> Table S7
  "06_divergence.R",          # -> Tables S3, S9; Figs 1 (tree), 4, S4
  "07_selection.R")           # -> Tables S10-S13; Figs S6-S8

for (s in scripts) {
  message("Running ", s)
  source(here::here("01_scripts", s), local = new.env())
}
