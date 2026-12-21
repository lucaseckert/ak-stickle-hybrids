#### 05 HWE TESTS ####
## Exact tests of Hardy-Weinberg equilibrium and Ho/He/FIS for source-population,
## region, and ecotype "genotypes" (Supplementary Methods: Population genetic metrics).
## In:  02_tidy-data/freq-data.csv
## Out: Table S7

source(here::here("01_scripts", "00_setup.R"))
library(adegenet)
library(hierfstat)
library(pegas)

## one row per fish
fish <- read.csv(file.path(tidy_dir, "freq-data.csv")) %>%
  uncount(count_obs) %>%
  mutate(a1 = substr(genotype, 1, 2), a2 = substr(genotype, 3, 4),
         source  = paste0(a1, "/", a2),
         region  = paste0(region_map[a1], "/", region_map[a2]),
         ecotype = paste0(eco_map[a1], "/", eco_map[a2]))

hwe_summary <- function(df, column, ncode) {
  gen <- df2genind(select(df, all_of(column)), sep = "/", ncode = ncode, pop = df$lake, ploidy = 2)
  stats <- basic.stats(genind2hierfstat(gen))
  hwe <- lapply(seppop(gen), function(x) hw.test(x, B = 10000))
  tibble(lake    = names(stats$Fis[1, ]),
         Ho      = stats$Ho[1, ],
         He      = stats$Hs[1, ],
         FIS     = stats$Fis[1, ],
         chi_sq  = sapply(hwe, function(x) x[, "chi^2"]),
         df      = sapply(hwe, function(x) x[, "df"]),
         p_value = sapply(hwe, function(x) x[, "Pr.exact"])) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH"))
}

set.seed(1)
hwe_results <- bind_rows(
  `Source Population` = hwe_summary(fish, "source", 2),
  Region              = hwe_summary(fish, "region", 1),
  Ecotype             = hwe_summary(filter(fish, lake %in% both_lakes), "ecotype", 1),
  .id = "group")

## Table S7
hwe_results %>%
  mutate(lake = factor(lake, levels = lake_levels),
         group = factor(group, levels = c("Source Population", "Region", "Ecotype"))) %>%
  arrange(group, lake) %>%
  mutate(across(c(Ho, He, FIS), ~ round(.x, 3)), chi_sq = round(chi_sq, 2),
         p_value = fmt_p(p_value), p_adj = fmt_p(p_adj)) %>%
  save_table("table-S7")
