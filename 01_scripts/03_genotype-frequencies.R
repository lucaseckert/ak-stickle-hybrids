#### 03 GENOTYPE FREQUENCIES ####
## Observed F1 genotype ("pure"/"hybrid" source combination) counts in each lake
## and their expectation under random mating and equal survival (HWE), treating
## source populations as alleles.
## In:  02_tidy-data/final-f1-data.csv
## Out: 02_tidy-data/freq-data.csv

source(here::here("01_scripts", "00_setup.R"))

f1_data <- read.csv(file.path(tidy_dir, "final-f1-data.csv"))

## observed genotype counts
obs <- f1_data %>% count(lake, genotype, name = "count_obs")

## source ('allele') frequencies in the F1 of each lake
allele_freq <- obs %>%
  mutate(a1 = substr(genotype, 1, 2), a2 = substr(genotype, 3, 4)) %>%
  pivot_longer(c(a1, a2), values_to = "allele") %>%
  group_by(lake, allele) %>%
  summarise(k = sum(count_obs), .groups = "drop_last") %>%
  mutate(p = k / sum(k)) %>%
  ungroup()

## all possible genotypes among sources present in each lake, HWE expectations
freq_data <- allele_freq %>%
  inner_join(allele_freq, by = "lake", suffix = c("1", "2"), relationship = "many-to-many") %>%
  filter(allele1 <= allele2) %>%
  mutate(genotype = paste0(allele1, allele2),
         freq_exp = if_else(allele1 == allele2, p1^2, 2 * p1 * p2)) %>%
  select(lake, genotype, freq_exp) %>%
  left_join(obs, by = c("lake", "genotype")) %>%
  mutate(count_obs = replace_na(count_obs, 0)) %>%
  group_by(lake) %>%
  mutate(n = sum(count_obs)) %>%
  ungroup() %>%
  mutate(pure = is_pure(genotype),
         freq_obs = count_obs / n,
         count_exp = freq_exp * n) %>%
  select(lake, genotype, pure, n, count_obs, count_exp, freq_obs, freq_exp) %>%
  arrange(lake, genotype)

write.csv(freq_data, file.path(tidy_dir, "freq-data.csv"), row.names = FALSE, quote = FALSE)
