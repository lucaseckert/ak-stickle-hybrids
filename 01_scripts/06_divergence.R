#### 06 DIVERGENCE ####
## Does morphological or genetic divergence between parental sources predict
## over/under-representation of their hybrids?
## In:  02_tidy-data/freq-data.csv, 02_tidy-data/assortment-results.csv,
##      inputs/ak-fst.csv, inputs/adaptive-fst.csv, inputs/morph-ld.csv
## Out: 02_tidy-data/divergence-data.csv, Tables S3 & S9, Figures 1 (tree), 4, S4

source(here::here("01_scripts", "00_setup.R"))
library(lme4)
library(ape)
library(ggtree)

#### DIVERGENCE DATA ####

pair_genotype <- function(a, b) paste0(pmin(a, b), pmax(a, b))

## genome-wide FST (autosomes)
fst <- read.csv(file.path(input_dir, "ak-fst.csv")) %>%
  transmute(genotype = pair_genotype(first, second), fst)

## FST in putatively adaptive (benthic-limnetic outlier) windows
fst_adapt <- read.csv(file.path(input_dir, "adaptive-fst.csv")) %>%
  separate(pair, into = c("first", "second"), sep = "\\.") %>%
  transmute(genotype = pair_genotype(first, second), fst_adapt = weighted_fst)

## morphology: |difference in mean LD score|
morph <- read.csv(file.path(input_dir, "morph-ld.csv"))
ld <- deframe(select(morph, source, ld))

div_data <- fst %>%
  left_join(fst_adapt, by = "genotype") %>%
  mutate(pop1 = substr(genotype, 1, 2), pop2 = substr(genotype, 3, 4),
         morph = abs(ld[pop1] - ld[pop2])) %>%
  select(genotype, pop1, pop2, morph, fst, fst_adapt) %>%
  arrange(pop1, pop2)
write.csv(div_data, file.path(tidy_dir, "divergence-data.csv"), row.names = FALSE, quote = FALSE)

## Table S3
div_data %>%
  transmute(pop1, pop2, ecotype = if_else(eco_map[pop1] == eco_map[pop2], "Intra", "Inter"),
            morphological = round(morph, 2), genetic_genome_wide = round(fst, 3),
            genetic_adaptive = round(fst_adapt, 3)) %>%
  save_table("table-S3")

#### MODELS ####

div_labels <- c(fst = "Genetic (genome-wide)", fst_adapt = "Genetic (adaptive)", morph = "Morphological")

## hybrid genotypes only
hybrids <- read.csv(file.path(tidy_dir, "freq-data.csv")) %>%
  filter(!pure) %>%
  left_join(div_data %>% select(genotype, fst, fst_adapt, morph), by = "genotype") %>%
  pivot_longer(c(fst, fst_adapt, morph), names_to = "divergence", values_to = "value") %>%
  mutate(divergence = factor(divergence, levels = names(div_labels), labels = div_labels),
         lake = factor(lake, levels = lake_levels),
         ratio = count_obs / count_exp)

## lakes with (marginal) evidence of between-source hybrid excess
subset_lakes <- read.csv(file.path(tidy_dir, "assortment-results.csv")) %>%
  filter(group == "source", p_value < 0.1) %>%
  pull(lake)

## Poisson GLMMs across lakes (lake random effect), expected count as offset
fit_glmm <- function(df) {
  map(levels(df$divergence), function(d) {
    glmer(count_obs ~ value + offset(log(count_exp)) + (1 | lake), family = poisson,
          data = filter(df, divergence == d))
  }) %>% set_names(levels(df$divergence))
}
all_models    <- fit_glmm(hybrids)
subset_models <- fit_glmm(filter(hybrids, lake %in% subset_lakes))

glmm_results <- bind_rows(
  All    = imap_dfr(all_models,    ~ tidy(.x) %>% mutate(divergence = .y)),
  Subset = imap_dfr(subset_models, ~ tidy(.x) %>% mutate(divergence = .y)),
  .id = "lake") %>%
  filter(effect == "fixed", term == "value") %>%
  mutate(p_adj = p.value) # one test per divergence type

## Poisson GLMs within each lake (standardised divergence)
lake_models <- hybrids %>%
  group_by(lake, divergence) %>%
  group_modify(~ tibble(model = list(glm(count_obs ~ scale(value) + offset(log(count_exp)),
                                         family = poisson, data = .x)))) %>%
  ungroup()

glm_results <- lake_models %>%
  mutate(tidy = map(model, ~ filter(tidy(.x), term == "scale(value)"))) %>%
  unnest(tidy) %>%
  group_by(divergence) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
  ungroup()

## Table S9
bind_rows(glmm_results, glm_results %>% mutate(lake = as.character(lake), divergence = as.character(divergence))) %>%
  mutate(lake = factor(lake, levels = c("All", "Subset", lake_levels)),
         divergence = factor(divergence, levels = div_labels)) %>%
  arrange(lake, divergence) %>%
  transmute(lake, divergence, effect = round(estimate, 3), se = round(std.error, 3),
            statistic = round(statistic, 3), p_value = fmt_p(p.value), p_adj = fmt_p(p_adj)) %>%
  save_table("table-S9")

#### FIGURE 4 ####

grid <- function(df) {
  df %>% group_by(lake, divergence) %>%
    reframe(value = seq(min(value), max(value), length.out = 100), count_exp = mean(count_exp))
}

## per-lake predictions
pred_lake <- grid(hybrids) %>%
  left_join(lake_models, by = c("lake", "divergence")) %>%
  group_by(lake, divergence) %>%
  group_modify(~ mutate(.x, ratio_pred = predict(.x$model[[1]], newdata = .x, type = "response") / count_exp)) %>%
  ungroup() %>%
  select(-model)

## all-lake (population-average) predictions
pred_all <- grid(mutate(hybrids, lake = "All")) %>%
  group_by(divergence) %>%
  group_modify(~ mutate(.x, ratio_pred = predict(all_models[[as.character(.y$divergence)]], newdata = .x,
                                                 re.form = NA, type = "response") / count_exp)) %>%
  ungroup()

div_panel <- function(points, preds) {
  ggplot(points, aes(x = value, y = ratio)) +
    geom_line(data = preds, aes(y = ratio_pred), linewidth = 0.75, color = "grey45", linetype = "dashed") +
    geom_point(shape = 21, size = 2, alpha = 0.75, fill = "grey45") +
    theme(axis.title.x = element_blank())
}
by_lakes <- function(lks) list(filter(hybrids, lake %in% lks), filter(pred_lake, lake %in% lks))

div_1 <- div_panel(mutate(hybrids, lake = "All"), pred_all) +
  labs(y = "") +
  facet_grid2(rows = vars(lake), cols = vars(divergence), scales = "free_x",
              strip = strip_themed(background_y = elem_list_rect(fill = "grey95"),
                                   background_x = elem_list_rect(fill = "grey95")))
div_2 <- do.call(div_panel, by_lakes(limnetic_lakes)) +
  labs(y = "Obs/Exp Counts") +
  theme(axis.title.y = element_text(size = 12, hjust = 0.70)) +
  facet_grid2(rows = vars(lake), cols = vars(divergence), scales = "free_x",
              strip = strip_themed(background_y = elem_list_rect(fill = limnetic_col),
                                   background_x = element_blank(), text_x = element_blank()))
div_3 <- do.call(div_panel, by_lakes(benthic_lakes)) +
  theme(axis.title = element_blank()) +
  facet_grid2(rows = vars(lake), cols = vars(divergence), scales = "free_x",
              strip = strip_themed(background_y = elem_list_rect(fill = benthic_col),
                                   background_x = elem_list_rect(fill = "grey95")))
div_4 <- do.call(div_panel, by_lakes(both_lakes)) +
  theme(axis.title = element_blank()) +
  facet_grid2(rows = vars(lake), cols = vars(divergence), scales = "free_x",
              strip = strip_themed(background_y = elem_list_rect(fill = both_col),
                                   background_x = element_blank(), text_x = element_blank()))

fig_4 <- plot_grid(
  plot_grid(div_1, div_2, ncol = 1, rel_heights = c(1.05, 3)),
  plot_grid(div_3, div_4, ncol = 1, rel_heights = c(4, 2.5)),
  ncol = 2)
save_fig(fig_4, "fig-4", width = 1, height = 0.5)

#### TREES: FIGURE 1 (genome-wide FST) & FIGURE S4 (adaptive FST) ####

fst_dist <- function(df, column) {
  m <- matrix(0, 8, 8, dimnames = list(sources, sources))
  for (i in seq_len(nrow(df))) m[df$pop1[i], df$pop2[i]] <- m[df$pop2[i], df$pop1[i]] <- df[[column]][i]
  as.dist(m)
}

lim <- max(abs(range(ld)))
tree_plot <- function(tree) {
  p <- ggtree(tree)
  p$data <- left_join(p$data, select(morph, source, ld), by = c("label" = "source"))
  p +
    geom_tippoint(aes(color = ld), size = 5) +
    geom_tiplab(size = 4, hjust = -0.5) +
    scale_color_gradientn(colors = rev(source_cols), limits = c(-lim, lim), name = "Body Shape LD") +
    theme_tree() +
    coord_cartesian(clip = "off") +
    theme(legend.position = "bottom", legend.text = element_text(size = 10),
          legend.title = element_text(size = 12, margin = margin(b = 12, r = 10)),
          legend.key.width = unit(1, "cm"), legend.key.height = unit(0.25, "cm"),
          plot.margin = margin(0, 10, 0, 0, unit = "pt"))
}

## Figure 1 (tree panel; the design schematic is drawn separately)
genome_tree <- root(nj(fst_dist(div_data, "fst")), outgroup = "TL", resolve.root = TRUE)
save_tiff(name = "fig-1-tree", plot = tree_plot(genome_tree), width = 700, height = 600,
       units = "px", scale = 1.5)

## Figure S4
fst_morph <- ggplot(div_data, aes(x = morph, y = fst_adapt)) +
  geom_point(shape = 21, size = 3, fill = "grey75", alpha = 0.75) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = "dashed", color = "grey25", linewidth = 0.75) +
  labs(x = "Morphological Divergence (Δ LD)", y = "Genetic Divergence (Adaptive FST)")
save_tiff(name = "fig-S4", plot = plot_grid(fst_morph, tree_plot(nj(fst_dist(div_data, "fst_adapt")))),
       width = 1200, height = 600, units = "px", scale = 2.5)
