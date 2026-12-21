#### 07 SELECTION ON HYBRIDS ####
## Fitness proxies (standard length at age, body condition) of hybrid vs pure F1
## fish, and change in the proportion of hybrids between sampling years.
## In:  02_tidy-data/final-f1-data.csv, inputs/lethal-data.csv
## Out: Tables S10-S13, Figures S6-S8, text-rl-lg-selection.csv

source(here::here("01_scripts", "00_setup.R"))

f1_data <- read.csv(file.path(tidy_dir, "final-f1-data.csv")) %>%
  mutate(a1 = substr(genotype, 1, 2), a2 = substr(genotype, 3, 4),
         hybrid = factor(if_else(is_pure(genotype), "Pure", "Hybrid"), levels = c("Hybrid", "Pure")),
         ecotype = case_when(eco_map[a1] != eco_map[a2] ~ "hybrid",
                             eco_map[a1] == "B" ~ "benthic",
                             TRUE ~ "limnetic"),
         lake = factor(lake, levels = lake_levels))

## fish with length; mass (for condition) from lethal sampling
data <- f1_data %>%
  filter(!is.na(std_length)) %>%
  left_join(read.csv(file.path(input_dir, "lethal-data.csv")) %>% select(fish_id = fishID, mass), by = "fish_id") %>%
  mutate(age = factor(year, levels = c(1, 2), labels = c("Age 1", "Age 2")),
         k = 100000 * mass / std_length^3) # Fulton's condition factor

## per-lake linear models; age included where both ages were sampled
fit_lakes <- function(df, response, predictor, scale_response = FALSE) {
  df %>%
    filter(!is.na(.data[[response]])) %>%
    group_by(lake) %>%
    group_modify(~ {
      terms <- c(predictor, if (n_distinct(.x$age) > 1 && response == "std_length") "age")
      y <- if (scale_response) sprintf("scale(%s)", response) else response
      tidy(lm(reformulate(terms, y), data = .x))
    }) %>%
    ungroup() %>%
    filter(term != "(Intercept)") %>%
    group_by(term) %>%
    mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
    ungroup()
}

term_labels <- c("hybridPure" = "Genotype (pure)", "ageAge 2" = "Age (2)",
                 "ecotypebenthic" = "Pure Benthic", "ecotypelimnetic" = "Pure Limnetic")

format_results <- function(df) {
  df %>%
    mutate(term = term_labels[term]) %>%
    arrange(lake) %>%
    transmute(lake, term, estimate = round(estimate, 3), se = round(std.error, 3),
              statistic = round(statistic, 3), p_value = fmt_p(p.value), p_adj = fmt_p(p_adj))
}

## Table S10: standard length ~ genotype class + age
fit_lakes(data, "std_length", "hybrid") %>% format_results() %>% save_table("table-S10")

## Table S11: standard length ~ ecotype class (reference = hybrid) + age, mixed-ecotype lakes
eco_data <- data %>%
  filter(lake %in% both_lakes) %>%
  mutate(lake = factor(lake, levels = both_lakes),
         ecotype = relevel(factor(ecotype), ref = "hybrid"))
fit_lakes(eco_data, "std_length", "ecotype") %>% format_results() %>% save_table("table-S11")

## Table S12: condition (standardised) ~ genotype class
fit_lakes(data, "k", "hybrid", scale_response = TRUE) %>% format_results() %>% save_table("table-S12")

## RL fish with LG ancestry (text)
rl_lg <- filter(data, lake == "RL", LG_round > 0)
bind_rows(
  `std_length` = tidy(lm(std_length ~ hybrid + age, data = rl_lg)),
  `condition`  = tidy(lm(scale(k) ~ hybrid, data = rl_lg)),
  .id = "response") %>%
  filter(term == "hybridPure") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  save_table("text-rl-lg-selection")

#### FIGURES S6 & S7 ####

strip_x <- function(cols) strip_themed(background_x = elem_list_rect(fill = cols))
point_theme <- theme(axis.title.y = element_text(size = 10), axis.title.x = element_blank(),
                     axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     legend.text = element_text(size = 11))
point_guides <- guides(fill = guide_legend(override.aes = list(size = 3.5, alpha = 1, shape = 21)))

class_plot <- function(df, x, y, fill_values, fill_labels, size = 2) {
  means <- df %>% filter(!is.na(.data[[y]])) %>% group_by(lake, age, .data[[x]]) %>%
    summarise(mean = mean(.data[[y]]), .groups = "drop")
  set.seed(1)
  ggplot(filter(df, !is.na(.data[[y]])), aes(x = .data[[x]], y = .data[[y]], fill = .data[[x]])) +
    geom_jitter(shape = 21, size = size, alpha = 0.75, width = 0.15) +
    geom_point(data = means, aes(y = mean), shape = 3, size = 3, stroke = 1, show.legend = FALSE) +
    geom_line(data = means, aes(y = mean, group = interaction(lake, age)),
              linewidth = 0.5, color = "black", linetype = "dashed") +
    scale_fill_manual(values = fill_values, labels = fill_labels) +
    point_theme + point_guides
}

## Figure S6
length_plot <- class_plot(data, "hybrid", "std_length", c("grey55", "grey90"), geno_labs) +
  labs(y = "Standard Length (mm)") +
  facet_grid2(rows = vars(age), cols = vars(lake), drop = FALSE, strip = strip_x(lake_cols))
eco_plot <- class_plot(eco_data %>% mutate(ecotype = factor(ecotype, levels = c("benthic", "hybrid", "limnetic"))),
                       "ecotype", "std_length", eco_cols, c("Benthic", "Hybrid", "Limnetic"), size = 2.5) +
  theme(axis.title.y = element_blank(), axis.text.y = element_text(size = 8)) +
  facet_grid2(rows = vars(age), cols = vars(lake), drop = FALSE, strip = strip_x(both_col))
save_tiff(name = "fig-S6", plot = plot_grid(length_plot, eco_plot, ncol = 2, rel_widths = c(3, 1)),
       width = 1200, height = 400, units = "px", scale = 3)

## Figure S7 (mass only available for age-2 fish)
condition_plot <- class_plot(data, "hybrid", "k", c("grey55", "grey90"), geno_labs) +
  labs(y = "Condition (K)") +
  facet_grid2(cols = vars(lake), drop = FALSE, strip = strip_x(lake_cols))
save_fig(condition_plot, "fig-S7", width = 1, height = 0.3)

#### FIGURE S8 & TABLE S13: proportion of hybrids by year ####

props <- f1_data %>%
  group_by(lake, year) %>%
  summarise(total = n(), n_hybrid = sum(hybrid == "Hybrid"), .groups = "drop") %>%
  mutate(prop_hybrid = n_hybrid / total)

fig_s8 <- ggplot(props, aes(x = year, y = prop_hybrid)) +
  geom_point(aes(size = total)) +
  geom_line(linewidth = 0.5, color = "black", linetype = "dashed") +
  scale_x_continuous(breaks = c(1, 2), limits = c(0.5, 2.5)) +
  labs(x = "Year", y = "Proportion Admixed", size = "Sample Size") +
  theme(legend.position = "top", legend.title = element_text(size = 12, hjust = 0.5)) +
  facet_grid2(cols = vars(lake), strip = strip_x(lake_cols))
save_fig(fig_s8, "fig-S8", width = 1, height = 0.33)

## Table S13 (GL sampled in year 2 only)
props %>%
  filter(lake != "GL") %>%
  group_by(lake) %>%
  summarise(delta_prop = prop_hybrid[year == 2] - prop_hybrid[year == 1],
            p_value = fisher.test(matrix(c(n_hybrid, total - n_hybrid), nrow = 2))$p.value) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         across(where(is.numeric), ~ round(.x, 3))) %>%
  save_table("table-S13")
