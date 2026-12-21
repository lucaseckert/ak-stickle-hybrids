#### 01 ANCESTRY INFERENCE ####
## Infers proportional source-population ancestry for every genotyped fish from
## the source-specific SNP arrays, then rounds ancestry to the fractions possible
## given the maximum number of generations since introduction.
## In:  00_raw-data/snp-array-data/
## Out: 02_tidy-data/final-ancestry.csv

source(here::here("01_scripts", "00_setup.R"))

pops <- c("FG","TL","WB","WT","LG","SL","SR","WK")
recipient_lakes <- c("CC","CL","FL","HL","LL","LO","LP","RL","GL")
snp_dir <- file.path(raw_dir, "snp-array-data")

#### SNP SETS ####

## SNPs that failed validation
bad_snps <- c(
  "12",                                                  # FG
  "28","33","41","36",                                   # TL
  "50","62","61","70","52","71",                         # WB
  "86","74","92","83","78","96","91","90","80","93","94",# WT
  "116","99","97","104",                                 # LG
  "126","130","143","136","144","127","142",             # SL
  "171")                                                 # WK (none for SR)

snps <- bind_rows(
  read.csv(file.path(snp_dir, "benthic-array", "benthic-final-snps.csv")),
  read.csv(file.path(snp_dir, "limnetic-array", "limnetic-final-snps.csv"))) %>%
  filter(!SNP.ID %in% bad_snps)

## mean frequency of source-specific alleles in each source population
pop_freq <- snps %>% group_by(pop) %>% summarise(pop_freq = mean(freq)) %>% deframe()

#### GENOTYPE DATA ####

read_array <- function(array) {
  files <- list.files(file.path(snp_dir, paste0(array, "-array"), paste0(array, "-data")), full.names = TRUE)
  d <- bind_rows(lapply(files, function(f) read.csv(f) %>% select(-any_of(c("Call.Rate","CallRate")))))
  ## Loon 2022 samples were labelled without the lake/year prefix
  d <- bind_rows(d, filter(d, substr(sample, 1, 1) == "T") %>% mutate(sample = paste0("LO22", sample))) %>%
    mutate(lake = substr(sample, 1, 2)) %>%
    filter(lake %in% recipient_lakes)
  colnames(d) <- str_replace_all(colnames(d), "X", "")
  ## number duplicated samples (re-genotyped fish) so they can be dropped later
  d %>% group_by(sample) %>% mutate(sample = paste0(sample, "_", row_number())) %>% ungroup()
}

fish_data <- full_join(read_array("benthic"), read_array("limnetic")) %>%
  mutate(year = substr(sample, 3, 4)) %>%
  select(-any_of(bad_snps)) %>%
  mutate(across(where(is.character), ~ if_else(.x %in% c("NC","No Call","Invalid"), NA, .x))) %>%
  mutate(across(everything(), ~ str_replace_all(., ":", "")))

#### ANCESTRY SCORES ####

for (p in pops) {
  p_snps <- filter(snps, pop == p)
  calls  <- as.matrix(fish_data[, p_snps$SNP.ID])
  alleles <- matrix(p_snps$Base_A, nrow = nrow(calls), ncol = ncol(calls), byrow = TRUE)
  ## number of successfully called SNPs, and copies of the source-specific allele
  fish_data[[paste0(p, "_N")]]     <- rowSums(!is.na(calls))
  fish_data[[paste0(p, "_count")]] <- rowSums(matrix(str_count(calls, alleles), nrow = nrow(calls)), na.rm = TRUE)
}

## weight by share of called SNPs and source allele frequency, then normalise
n_total <- rowSums(fish_data[paste0(pops, "_N")])
for (p in pops) {
  w <- fish_data[[paste0(p, "_N")]] / n_total * pop_freq[[p]]
  fish_data[[paste0(p, "_score")]] <- ifelse(w == 0, 0, fish_data[[paste0(p, "_count")]] / w)
}
score_total <- rowSums(fish_data[paste0(pops, "_score")], na.rm = TRUE)
for (p in pops) {
  fish_data[[paste0(p, "_prop")]] <- ifelse(score_total == 0, 0, fish_data[[paste0(p, "_score")]] / score_total)
}

#### ROUNDING ####

## round to the nearest multiple of `step` while preserving the row sum
round_sum <- function(x, step) {
  x <- as.numeric(x) / step
  y <- floor(x)
  idx <- tail(order(x - y), round(sum(x)) - sum(y))
  y[idx] <- y[idx] + 1
  y * step
}

## maximum generations since introduction determines the possible fractions
data <- fish_data %>%
  select(fish_id = sample, lake, year, ends_with("_prop")) %>%
  mutate(step = case_when(
    year == "19" | (year == "22" & lake == "GL") ~ 1,     # founders
    year == "20"                                 ~ 0.5,   # up to F1
    year == "21" | (year == "24" & lake == "GL") ~ 0.25,  # up to F2
    year == "22" & lake == "LO"                  ~ 0.125))# up to F3

prop_cols <- paste0(pops, "_prop")
rounded <- t(sapply(seq_len(nrow(data)), function(i) round_sum(data[i, prop_cols], data$step[i])))
data[paste0(pops, "_round")] <- rounded

## keep the first genotyping of duplicated fish
data <- data %>%
  filter(str_detect(fish_id, "_1$")) %>%
  mutate(fish_id = word(fish_id, 1, sep = "_")) %>%
  select(-step) %>%
  arrange(lake, year, fish_id)

write.csv(data, file.path(tidy_dir, "final-ancestry.csv"), row.names = FALSE, quote = FALSE)
