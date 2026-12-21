#### 02 AGE CLASSES ####
## Identifies F1 fish among the year-1 and year-2 samples using ancestry and
## standard length (Supplementary Methods: Age class inference).
## In:  02_tidy-data/final-ancestry.csv, inputs/lethal-data.csv,
##      inputs/gill-rakers.csv, inputs/length-data-2020.csv
## Out: 02_tidy-data/final-f1-data.csv, Figures S1 & S2

source(here::here("01_scripts", "00_setup.R"))

## ancestry of fish sampled 1 and 2 years post-introduction (GL: 2 years only)
data <- read.csv(file.path(tidy_dir, "final-ancestry.csv")) %>%
  filter(year %in% c(20, 21) | (lake == "GL" & year == 24)) %>%
  select(fish_id, lake, year, ends_with("_round")) %>%
  mutate(year = if_else(year == 20, 1, 2))

## standard length (lethal sampling; gill-raker data for GL)
length_data <- bind_rows(
  read.csv(file.path(input_dir, "lethal-data.csv")) %>% select(fish_id = fishID, std_length),
  read.csv(file.path(input_dir, "gill-rakers.csv")) %>%
    transmute(fish_id = paste0("GL24H", GL24L), std_length = SL))

hist_theme <- theme(legend.position = "top",
                    legend.text = element_text(size = 14),
                    axis.title = element_text(size = 14),
                    axis.text = element_text(size = 12),
                    strip.text = element_text(size = 12, face = "bold"))

#### YEAR 1: F1 + possible parental fish ####

## 2020 lengths are in a separate file; fix O/0 typos in specimen numbers
year_1 <- data %>%
  filter(year == 1) %>%
  mutate(fish_id = paste0(substr(fish_id, 1, 4), str_replace_all(substr(fish_id, 5, 8), "O", "0"))) %>%
  left_join(read.csv(file.path(input_dir, "length-data-2020.csv")) %>% select(fish_id, std_length),
            by = "fish_id") %>%
  mutate(confirmed_f1 = if_any(ends_with("_round"), ~ .x == 0.5),
         ## unusually large fish not confirmed as F1 = parental generation
         outlier = (lake == "CC" & std_length > 60) | (lake == "FL" & std_length > 70),
         outlier = replace_na(outlier, FALSE))

## Figure S1
fig_s1 <- year_1 %>%
  filter(!is.na(std_length)) %>%
  ggplot(aes(x = std_length, fill = confirmed_f1)) +
  geom_histogram() +
  scale_fill_manual(values = c("grey", "black"), labels = c("Unknown", "Confirmed F1")) +
  labs(x = "Standard Length (mm)", y = "Count") +
  facet_wrap(~lake) +
  hist_theme
save_tiff(name = "fig-S1", plot = fig_s1, width = 800, height = 600, units = "px", scale = 3)

#### YEAR 2: F1 + F2 fish ####

year_2 <- data %>%
  filter(year == 2) %>%
  left_join(length_data, by = "fish_id") %>%
  mutate(confirmed_f2 = if_any(ends_with("_round"), ~ .x == 0.25)) %>%
  filter(!is.na(std_length))

## k-means (k = 2) on standard length within each lake
set.seed(1)
year_2 <- year_2 %>%
  group_by(lake) %>%
  group_modify(~ {
    km <- kmeans(.x$std_length, centers = 2, nstart = 25)
    .x$cluster <- if_else(km$cluster == which.min(km$centers), "small", "large")
    .x
  }) %>%
  ungroup()

## Figure S2
f2_plot <- ggplot(year_2, aes(x = std_length, fill = confirmed_f2)) +
  geom_histogram() +
  scale_fill_manual(values = c("grey", "black"), labels = c("Unknown", "Confirmed F2")) +
  labs(x = "Standard Length (mm)", y = "Count") +
  facet_wrap(~lake) +
  hist_theme
clust_plot <- ggplot(year_2, aes(x = std_length, fill = factor(cluster, levels = c("small", "large")))) +
  geom_histogram() +
  scale_fill_manual(values = c("black", "grey"), labels = c("Small Cluster", "Large Cluster")) +
  labs(x = "Standard Length (mm)", y = "Count") +
  facet_wrap(~lake) +
  hist_theme
save_tiff(name = "fig-S2", plot = plot_grid(f2_plot, clust_plot),
       width = 1200, height = 600, units = "px", scale = 3)

#### FINAL F1 DATA ####

## lakes where size clusters did not correspond to age classes
unimodal_lakes <- c("CC", "FL", "LP")

f1_data <- bind_rows(
  year_2 %>% filter(lake %in% unimodal_lakes | cluster == "large", !confirmed_f2),
  year_1 %>% filter(!outlier)) %>%
  ## drop fish whose genotyping failed (no ancestry assigned)
  filter(rowSums(across(ends_with("_round"))) > 0) %>%
  mutate(genotype = call_genotype(.)) %>%
  select(fish_id, lake, year, std_length, genotype, ends_with("_round")) %>%
  arrange(lake, year, fish_id)

write.csv(f1_data, file.path(tidy_dir, "final-f1-data.csv"), row.names = FALSE, quote = FALSE)
