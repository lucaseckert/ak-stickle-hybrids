## README: scripts

Analysis scripts, run in numbered order (`run-all.R` runs them all):

- `00_setup.R`: packages, constants, colours, and helper functions; sourced by every script.
- `01_ancestry-inference.R`: infers proportional source ancestry of each fish from the raw SNP-array calls.
- `02_age-classes.R`: identifies F1 fish using ancestry and standard length (Figs S1–S2).
- `03_genotype-frequencies.R`: observed and HWE-expected genotype counts in each lake.
- `04_assortment-models.R`: ancestry-assortment models, source-specific Fi, and leave-one-source-out (Tables S4–S6, S8; Figs 2, 3, S5).
- `05_hwe-tests.R`: exact HWE tests and Ho/He/FIS (Table S7).
- `06_divergence.R`: hybrid frequencies vs. morphological and genetic divergence (Tables S3, S9; Figs 1 tree, 4, S4).
- `07_selection.R`: length and condition of hybrid vs. pure fish, and hybrid proportions by year (Tables S10–S13; Figs S6–S8).
- `run-all.R`: runs the full pipeline from raw data.
