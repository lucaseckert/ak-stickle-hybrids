## README: raw-data

`snp-array-data/` contains the raw genotyping data from the two SNP arrays (benthic and limnetic):

- `*-array/*-final-snps.csv`: the source-population-specific SNPs on each array, with the diagnostic allele (`Base_A`) and its frequency in the source population.
- `*-array/*-data/`: raw genotype calls for each fish (one file per plate).

`01_scripts/01_ancestry-inference.R` infers the proportional source ancestry of each fish from these data.
