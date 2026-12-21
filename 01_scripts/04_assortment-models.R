#### 04 ASSORTMENT MODELS ####
## Maximum-likelihood ancestry-assortment models (Supplementary Methods: Models
## of ancestry-assortment), source-population-specific inbreeding coefficients (Fi),
## and leave-one-source-out sensitivity.
## In:  02_tidy-data/freq-data.csv
## Out: 02_tidy-data/assortment-results.csv, 02_tidy-data/assortment-residuals.csv,
##      Tables S4, S5, S6, S8; Figures 2, 3, S5; text-leave-one-source-out.csv,
##      text-source-fi.csv

source(here::here("01_scripts", "00_setup.R"))

freq_data <- read.csv(file.path(tidy_dir, "freq-data.csv"))

split_geno <- function(g) c(substr(g, 1, 2), substr(g, 3, 4))

#### MODEL: ASSORTMENT BY SOURCE (a_s) ####

fit_assortment <- function(genotype, count_obs) {
  genos <- sort(unique(genotype))
  obs <- setNames(count_obs[match(genos, genotype)], genos)
  geno_split <- lapply(genos, split_geno)
  p_counts <- tapply(rep(obs, each = 2), unlist(geno_split), sum)
  p <- p_counts / sum(p_counts)

  expected <- function(a) sapply(geno_split, function(g) {
    if (g[1] == g[2]) p[g[1]]^2 + a * p[g[1]] * (1 - p[g[1]]) else 2 * p[g[1]] * p[g[2]] * (1 - a)
  })
  loglik <- function(a) {
    e <- expected(a)
    if (any(e <= 1e-10) || any(is.na(e))) return(-1e12)
    sum(obs * log(e))
  }

  fit <- optimize(loglik, interval = c(-0.999, 0.999), maximum = TRUE)
  a_hat <- fit$maximum
  ll <- fit$objective

  ## likelihood-ratio 95% CI: where logLik drops by 1.92
  root_fn <- function(a) loglik(a) - (ll - 1.92)
  low  <- tryCatch(uniroot(root_fn, c(-0.999, a_hat))$root, error = function(e) -0.999)
  high <- tryCatch(uniroot(root_fn, c(a_hat, 0.999))$root,  error = function(e) 0.999)

  LR <- 2 * (ll - loglik(0))
  list(a_hat = a_hat, low = low, high = high, logLik = ll, LR = LR,
       p_value = pchisq(LR, df = 1, lower.tail = FALSE), n = sum(obs),
       residuals = data.frame(genotype = genos, obs = obs, exp = expected(a_hat) * sum(obs)))
}

fit_by_lake <- function(df, fun, ...) {
  lapply(split(df, df$lake), function(d) fun(d$genotype, d$count_obs, ...))
}

source_fits <- fit_by_lake(freq_data, fit_assortment)

source_results <- imap_dfr(source_fits, ~ tibble(
  lake = .y, a_hat = .x$a_hat, low = .x$low, high = .x$high,
  logLik = .x$logLik, LR = .x$LR, p_value = .x$p_value, n = .x$n)) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

residuals <- imap_dfr(source_fits, ~ mutate(.x$residuals, lake = .y)) %>%
  select(lake, genotype, obs, exp)
write.csv(residuals, file.path(tidy_dir, "assortment-residuals.csv"), row.names = FALSE, quote = FALSE)

#### MODEL: SOURCE + REGION (a_r) OR SOURCE + ECOTYPE (a_e) ####

fit_hierarchical <- function(genotype, count_obs, group_map) {
  genos <- sort(unique(genotype))
  obs <- setNames(count_obs[match(genos, genotype)], genos)
  geno_split <- lapply(genos, split_geno)
  p_counts <- tapply(rep(obs, each = 2), unlist(geno_split), sum)
  p <- p_counts / sum(p_counts)

  expected <- function(a, g) {
    probs <- sapply(geno_split, function(x) {
      prob <- if (x[1] == x[2]) p[x[1]]^2 + a * p[x[1]] * (1 - p[x[1]]) else 2 * p[x[1]] * p[x[2]] * (1 - a)
      if (group_map[x[1]] == group_map[x[2]]) prob <- prob * (1 + g)
      max(1e-12, prob)
    })
    probs / sum(probs)
  }
  loglik <- function(par) {
    if (par[1] <= -0.999 || par[1] >= 0.999) return(-1e12)
    if (par[2] <= -0.999 || par[2] >= 10) return(-1e12)
    sum(obs * log(expected(par[1], par[2])))
  }

  fit <- optim(c(0, 0), loglik, control = list(fnscale = -1))
  ll <- fit$value

  ## profile-likelihood 95% CIs
  profile_ci <- function(i) {
    j <- 3 - i
    other_int <- if (j == 1) c(-0.99, 0.99) else c(-0.99, 5)
    profile <- function(val) {
      optimize(function(o) { par <- numeric(2); par[i] <- val; par[j] <- o; loglik(par) },
               interval = other_int, maximum = TRUE)$objective - (ll - 1.92)
    }
    upper <- if (i == 1) 0.99 else 5
    c(tryCatch(uniroot(profile, c(-0.99, fit$par[i]))$root, error = function(e) NA),
      tryCatch(uniroot(profile, c(fit$par[i], upper))$root, error = function(e) NA))
  }
  ci_a <- profile_ci(1)
  ci_g <- profile_ci(2)

  ## LRT against the source-only model (group parameter = 0)
  ll_null <- optimize(function(a) loglik(c(a, 0)), interval = c(-0.99, 0.99), maximum = TRUE)$objective
  LR <- 2 * (ll - ll_null)
  tibble(group_hat = fit$par[2], group_low = ci_g[1], group_high = ci_g[2],
         a_hat = fit$par[1], a_low = ci_a[1], a_high = ci_a[2],
         logLik = ll, LR = LR, p_value = pchisq(max(0, LR), 1, lower.tail = FALSE), n = sum(obs))
}

region_results <- fit_by_lake(freq_data, fit_hierarchical, group_map = region_map) %>%
  bind_rows(.id = "lake") %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

eco_results <- fit_by_lake(filter(freq_data, lake %in% both_lakes), fit_hierarchical, group_map = eco_map) %>%
  bind_rows(.id = "lake") %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

## combined summary used by figures
assortment_results <- bind_rows(
  source_results %>% transmute(lake, group = "source",  estimate = a_hat,     low, high, p_value, p_adj),
  region_results %>% transmute(lake, group = "region",  estimate = group_hat, low = group_low, high = group_high, p_value, p_adj),
  eco_results    %>% transmute(lake, group = "ecotype", estimate = group_hat, low = group_low, high = group_high, p_value, p_adj))
write.csv(assortment_results, file.path(tidy_dir, "assortment-results.csv"), row.names = FALSE, quote = FALSE)

#### MODEL: REGION OR ECOTYPE ALONE (collapsed genotypes; Table S8) ####

collapse_genotypes <- function(df, group_map) {
  group_map <- setNames(paste0(group_map, group_map), names(group_map)) # two-letter codes, e.g. "KK"
  df %>%
    mutate(genotype = map2_chr(group_map[substr(genotype, 1, 2)], group_map[substr(genotype, 3, 4)],
                               ~ paste(sort(c(.x, .y)), collapse = ""))) %>%
    group_by(lake, genotype) %>%
    summarise(count_obs = sum(count_obs), .groups = "drop")
}

collapsed_results <- bind_rows(
  region  = fit_by_lake(collapse_genotypes(freq_data, region_map), fit_assortment) %>%
    imap_dfr(~ tibble(lake = .y, a_hat = .x$a_hat, low = .x$low, high = .x$high, logLik = .x$logLik,
                      LR = .x$LR, p_value = .x$p_value, n = .x$n)) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")),
  ecotype = fit_by_lake(collapse_genotypes(filter(freq_data, lake %in% both_lakes), eco_map), fit_assortment) %>%
    imap_dfr(~ tibble(lake = .y, a_hat = .x$a_hat, low = .x$low, high = .x$high, logLik = .x$logLik,
                      LR = .x$LR, p_value = .x$p_value, n = .x$n)) %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")),
  .id = "group")

#### TABLES ####

ci <- function(l, h) paste0(round(l, 3), ", ", round(h, 3))

## Table S4
source_results %>%
  mutate(lake = factor(lake, levels = lake_levels)) %>%
  arrange(lake) %>%
  transmute(lake, a_s = round(a_hat, 3), ci_95 = ci(low, high), logLik = round(logLik, 2),
            LR = round(LR, 3), p_value = fmt_p(p_value), p_adj = fmt_p(p_adj), n) %>%
  save_table("table-S4")

## Table S5: residuals in lakes where the a_s estimate sits on its lower CI bound
truncated_lakes <- source_results %>% filter(abs(a_hat - low) < 1e-3) %>% pull(lake)
table_s5 <- residuals %>%
  filter(lake %in% truncated_lakes) %>%
  mutate(class = if_else(is_pure(genotype), "Pure", "Hybrid"), residual = obs - exp)
bind_rows(
  table_s5,
  table_s5 %>% group_by(lake, class) %>% summarise(residual = mean(residual), .groups = "drop") %>%
    mutate(genotype = "Mean")) %>%
  mutate(lake = factor(lake, levels = lake_levels), class = factor(class, levels = c("Hybrid", "Pure")),
         is_mean = genotype == "Mean") %>%
  arrange(lake, class, is_mean, genotype) %>%
  transmute(lake, class, genotype, observed = obs, expected = round(exp, 2), residual = round(residual, 3)) %>%
  save_table("table-S5")

## Table S6
bind_rows(Region = region_results, Ecotype = eco_results, .id = "model") %>%
  mutate(lake = factor(lake, levels = lake_levels)) %>%
  arrange(desc(model), lake) %>%
  transmute(model, lake, a_group = round(group_hat, 3), a_group_ci = ci(group_low, group_high),
            a_s = round(a_hat, 3), a_s_ci = ci(a_low, a_high), logLik = round(logLik, 2),
            LR = round(LR, 2), p_value = fmt_p(p_value), p_adj = fmt_p(p_adj), n) %>%
  save_table("table-S6")

## Table S8
collapsed_results %>%
  mutate(lake = factor(lake, levels = lake_levels), group = factor(group, levels = c("region", "ecotype"))) %>%
  arrange(group, lake) %>%
  transmute(group, lake, a_hat = round(a_hat, 3), ci_95 = ci(low, high), logLik = round(logLik, 3),
            LR = round(LR, 3), p_value = fmt_p(p_value), p_adj = fmt_p(p_adj), n) %>%
  save_table("table-S8")

#### LEAVE ONE SOURCE OUT (text: RL without LG) ####

loo <- freq_data %>%
  mutate(a1 = substr(genotype, 1, 2), a2 = substr(genotype, 3, 4)) %>%
  group_by(lake) %>%
  group_modify(~ {
    full <- fit_assortment(.x$genotype, .x$count_obs)$a_hat
    map_dfr(unique(c(.x$a1, .x$a2)), function(s) {
      d <- filter(.x, a1 != s, a2 != s)
      if (n_distinct(c(d$a1, d$a2)) < 2) return(NULL)
      tibble(source_removed = s, a_full = full,
             a_without = fit_assortment(d$genotype, d$count_obs)$a_hat,
             n_removed = sum(.x$count_obs) - sum(d$count_obs), n = sum(.x$count_obs))
    })
  }) %>%
  ungroup()
loo %>% mutate(across(starts_with("a_"), ~ round(.x, 3))) %>% save_table("text-leave-one-source-out")

#### SOURCE-SPECIFIC INBREEDING COEFFICIENTS (Fi) ####

## Fi for each source ('allele'), weighted by its share of expected heterozygosity
## (Nei 1977) so that the weighted sum equals the lake-level FIS
allelic_f <- function(df) {
  n_ind <- sum(df$count_obs)
  n_alleles <- 2 * n_ind
  g_split <- lapply(df$genotype, split_geno)
  p_counts <- tapply(rep(df$count_obs, each = 2), unlist(g_split), sum)
  p <- p_counts / n_alleles
  hs <- (n_alleles / (n_alleles - 1)) * (1 - sum(p^2))
  map_dfr(names(p), function(al) {
    exp_het <- (n_alleles / (n_alleles - 1)) * 2 * p[[al]] * (1 - p[[al]]) * n_ind
    obs_het <- sum(df$count_obs[sapply(g_split, function(x) sum(x == al) == 1)])
    tibble(source = al, p = p[[al]], obs_het = obs_het, exp_het = exp_het,
           F_i = 1 - obs_het / exp_het, weight = exp_het / (hs * n_alleles))
  }) %>%
    mutate(FIS = sum(F_i * weight))
}

fi <- freq_data %>% group_by(lake) %>% group_modify(~ allelic_f(.x)) %>% ungroup()
fi %>% mutate(across(where(is.numeric), ~ round(.x, 3))) %>% save_table("text-source-fi")

#### FIGURE 3: Fi by lake and by source ####

fi_plot_data <- fi %>%
  mutate(source = factor(source, levels = sources_morph), lake = factor(lake, levels = lake_levels))

## annotate FIS in lakes with (marginal) evidence of between-source hybrid excess
fis_annos <- fi_plot_data %>%
  distinct(lake, FIS) %>%
  filter(lake %in% filter(source_results, p_value < 0.1)$lake) %>%
  mutate(label = paste0("F[IS] == ", round(FIS, 2)))

fi_lakes <- ggplot(fi_plot_data, aes(x = 1)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_point(aes(y = F_i, fill = source), shape = 21, size = 4) +
  geom_point(aes(y = FIS), color = "black", size = 4, shape = 3, stroke = 1) +
  geom_text(data = fis_annos, aes(x = 1, y = 0.11, label = label), parse = TRUE, size = 3.5) +
  scale_fill_manual(values = source_cols) +
  labs(y = expression(F[italic(i)])) +
  theme(legend.position = "none", axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), strip.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 14)) +
  facet_wrap2(~lake, ncol = 9, strip = strip_themed(background_x = elem_list_rect(fill = lake_cols)))

fi_means <- fi_plot_data %>% group_by(source) %>% summarise(mean_F = mean(F_i))
fi_sources <- fi_plot_data %>%
  mutate(fac = "Source Population") %>%
  ggplot(aes(x = source)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_point(aes(y = F_i, fill = source), shape = 21, size = 4) +
  geom_point(data = fi_means, aes(y = mean_F), color = "black", size = 4, shape = 3, stroke = 1) +
  scale_fill_manual(values = source_cols) +
  theme(legend.position = "none", axis.text.x = element_text(size = 12), axis.title = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) +
  facet_wrap(~fac)

save_fig(plot_grid(fi_lakes, fi_sources, rel_widths = c(0.7, 0.3), align = "h", axis = "b"),
         "fig-3", width = 1, height = 0.3)

#### FIGURE 2: observed - expected counts by source, region, ecotype ####

fig2_data <- freq_data %>%
  left_join(residuals %>% select(lake, genotype, exp_model = exp), by = c("lake", "genotype")) %>%
  mutate(a1 = substr(genotype, 1, 2), a2 = substr(genotype, 3, 4),
         source  = if_else(pure, "pure", "admixed"),
         region  = if_else(region_map[a1] == region_map[a2], "pure", "admixed"),
         ecotype = if_else(eco_map[a1] == eco_map[a2], "pure", "admixed")) %>%
  pivot_longer(c(source, region, ecotype), names_to = "group", values_to = "type") %>%
  filter(group != "ecotype" | lake %in% both_lakes) %>%
  ## source: deviation from HWE; region/ecotype: deviation from the a_s model
  mutate(o_e = if_else(group == "source", count_obs - count_exp, count_obs - exp_model),
         group = factor(group, levels = c("source", "region", "ecotype"), labels = c("Source", "Region", "Ecotype")),
         lake = factor(lake, levels = lake_levels))

fig2_means <- fig2_data %>% group_by(lake, group, type) %>% summarise(mean_o_e = mean(o_e), .groups = "drop")

fig2_annos <- assortment_results %>%
  filter(p_value < 0.1) %>%
  mutate(label = paste0("hat(a)[", substr(group, 1, 1), "]==", round(estimate, 2)),
         group = factor(group, levels = c("source", "region", "ecotype"), labels = c("Source", "Region", "Ecotype")),
         lake = factor(lake, levels = lake_levels))

fig2_panel <- function(groups, lakes_keep, point_size, anno_y, anno_size) {
  ggplot(filter(fig2_data, group %in% groups, lake %in% lakes_keep), aes(x = type, y = o_e, fill = type)) +
    geom_line(data = filter(fig2_means, group %in% groups, lake %in% lakes_keep),
              aes(y = mean_o_e, group = interaction(lake, group)),
              linewidth = 0.5, color = "black", linetype = "dashed") +
    geom_point(shape = 21, size = point_size, alpha = 0.75) +
    geom_point(data = filter(fig2_means, group %in% groups, lake %in% lakes_keep),
               aes(y = mean_o_e), shape = 3, size = 4, stroke = 1, show.legend = FALSE) +
    geom_text(data = filter(fig2_annos, group %in% groups, lake %in% lakes_keep),
              aes(x = 1.5, y = anno_y, label = label), parse = TRUE, inherit.aes = FALSE, size = anno_size) +
    scale_fill_manual(values = geno_cols, labels = geno_labs) +
    labs(y = "Obs. Count - Exp. Count") +
    theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank()) +
    guides(fill = guide_legend(override.aes = list(size = 4, alpha = 1, shape = 21)))
}

fig2_main <- fig2_panel(c("Source", "Region"), lake_levels, 2.5, -11, 3.5) +
  facet_grid2(cols = vars(lake), rows = vars(group), scales = "free_x",
              strip = strip_themed(background_x = elem_list_rect(fill = lake_cols)))

## ecotype panel; legend kept but made invisible so panels align
fig2_eco <- fig2_panel("Ecotype", both_lakes, 3.5, -3, 4.5) +
  theme(legend.text = element_text(size = 12, color = "white"), axis.title.y = element_blank()) +
  guides(fill = guide_legend(override.aes = list(size = 4, alpha = 0, shape = 21, color = "white"))) +
  facet_grid2(cols = vars(lake), rows = vars(group), scales = "free_x",
              strip = strip_themed(background_x = elem_list_rect(fill = both_col)))

save_fig(plot_grid(fig2_main, fig2_eco, ncol = 2, rel_widths = c(3, 1)), "fig-2", width = 1, height = 0.33)

#### FIGURE S5: parameter estimates with 95% CIs ####

param_labs <- c("Source: hat(a)[s]", "Region: hat(a)[r]", "Ecotype: hat(a)[e]")
ci_data <- bind_rows(
  source_results %>% transmute(lake, model = "source", param = "a", hat = a_hat, low, high),
  region_results %>% transmute(lake, model = "region", param = "a", hat = a_hat, low = a_low, high = a_high),
  region_results %>% transmute(lake, model = "region", param = "r", hat = group_hat, low = group_low, high = group_high),
  eco_results    %>% transmute(lake, model = "ecotype", param = "a", hat = a_hat, low = a_low, high = a_high),
  eco_results    %>% transmute(lake, model = "ecotype", param = "e", hat = group_hat, low = group_low, high = group_high)) %>%
  mutate(lake = factor(lake, levels = lake_levels),
         model = factor(model, levels = c("source", "region", "ecotype"), labels = c("Source", "Region", "Ecotype")),
         param = factor(param, levels = c("a", "r", "e"), labels = param_labs))

fig_s5 <- ggplot(ci_data, aes(x = model, y = hat, color = param)) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = low, ymax = high), width = 0.5, position = position_dodge(width = 0.5), linewidth = 0.5) +
  labs(y = "Estimate", x = "Model", color = "Parameter:") +
  scale_color_manual(labels = function(x) parse(text = x), values = c("#619CFF", "#F8766D", "#00BA38")) +
  theme(legend.position = "top", legend.title = element_text(size = 12),
        axis.text.x = element_text(angle = 45, vjust = 0.75, hjust = 0.6)) +
  facet_grid2(cols = vars(lake), scales = "free_x",
              strip = strip_themed(background_x = elem_list_rect(fill = lake_cols)))
save_fig(fig_s5, "fig-S5", width = 1, height = 0.33)
