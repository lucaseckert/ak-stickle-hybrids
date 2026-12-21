#### SETUP ####
## Shared packages, constants, and helper functions. Sourced by every script.

## packages
library(tidyverse)
library(ggh4x)
library(cowplot)
library(broom)
library(broom.mixed)
library(here)

## paths
raw_dir    <- here("00_raw-data")
tidy_dir   <- here("02_tidy-data")
input_dir  <- here("02_tidy-data", "inputs")
fig_dir    <- here("03_figures")
table_dir  <- here("04_tables")
dir.create(fig_dir, showWarnings = FALSE)
dir.create(table_dir, showWarnings = FALSE)

## source populations
sources          <- c("SR","WK","LG","SL","WB","FG","WT","TL")
sources_morph    <- c("WK","SR","LG","SL","FG","WB","WT","TL") # ordered by morphology LD
benthic_sources  <- c("FG","TL","WB","WT")
limnetic_sources <- c("LG","SL","SR","WK")
kenai_sources    <- c("TL","WT","SL","WK")
matsu_sources    <- c("FG","WB","LG","SR")

## source -> ecotype / region lookups
eco_map    <- c(setNames(rep("B", 4), benthic_sources), setNames(rep("L", 4), limnetic_sources))
region_map <- c(setNames(rep("K", 4), kenai_sources),   setNames(rep("M", 4), matsu_sources))

## recipient lakes
limnetic_lakes <- c("CL","FL","HL","RL")
benthic_lakes  <- c("CC","LL","LP")
both_lakes     <- c("LO","GL")
lake_levels    <- c(limnetic_lakes, benthic_lakes, both_lakes) # order used in all figures/tables

## colours
source_cols   <- c("#08519c","#3182bd","#6baed6","#bdd7e7",
                   "#bae4b3","#74c476","#31a354","#006d2c") # matches sources_morph
limnetic_col  <- "#6BAED6"
benthic_col   <- "#74C476"
both_col      <- "#70B9A6"
lake_cols     <- c(rep(limnetic_col, 4), rep(benthic_col, 3), rep(both_col, 2)) # matches lake_levels
eco_cols      <- c(benthic_col, both_col, limnetic_col) # benthic, hybrid, limnetic
geno_labs     <- c("Hybrid", "Pure")
geno_cols     <- c("grey55", "grey95")

## figure theme
theme_set(
  theme_bw() +
    theme(
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      strip.background = element_rect(fill = "grey95"),
      strip.text = element_text(size = 10, face = "bold")))

## write a tiff to 03_figures via a temp file (overwriting in place inside a
## OneDrive-synced folder can corrupt the file)
save_tiff <- function(plot, name, ...) {
  tmp <- tempfile(fileext = ".tiff")
  ggsave(filename = tmp, plot = plot, device = "tiff", dpi = 300, compression = "lzw", ...)
  file.copy(tmp, file.path(fig_dir, paste0(name, ".tiff")), overwrite = TRUE)
  invisible(unlink(tmp))
}

## save a figure; width/height are fractions of a 6.5in page width
save_fig <- function(plot, name, width, height, scale = 2) {
  save_tiff(plot, name, width = width * 6.5, height = height * 6.5, units = "in", scale = scale)
}

## save a table to 04_tables
save_table <- function(df, name) {
  write.csv(df, file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
}

## format p-values for tables
fmt_p <- function(p) if_else(p < 0.001, "<0.001", as.character(round(p, 3)))

## call a two-letter-per-source genotype (e.g. "LGSL", "WTWT") from *_round ancestry columns
call_genotype <- function(df) {
  m <- as.matrix(select(df, ends_with("_round")))
  colnames(m) <- str_remove(colnames(m), "_round")
  apply(m, 1, function(x) {
    a <- names(x)[x > 0]
    if (length(a) == 1) paste0(a, a) else if (length(a) == 2) paste(sort(a), collapse = "") else NA_character_
  })
}

## is a genotype pure (both alleles from the same source)?
is_pure <- function(genotype) substr(genotype, 1, 2) == substr(genotype, 3, 4)
