#### BRMS MODELS ####

## constants
source(here::here("02_tidy-data/constants.R"))
library(glmmTMB)
library(performance) 


## data
count_data<-read.csv("02_tidy-data/source-success-counts.csv")

## env data
data<-left_join(
  count_data,
  select(read.csv("02_tidy-data/env-dists-new.csv"),
         lake=recipient_lake, source=source_lake, dist_1, dist_2, dist_3=dist_4)) %>% 
  mutate(across(starts_with("prop_"), ~ ifelse(.x == 0, .x + 0.01, .x), .names = "{.col}_adj")) %>% 
  mutate(count_t1_adj = count_t1*2,
         count_t2_adj = count_t2*4)

## define the 3 timespans
timespans <- tibble(
  timespan   = c("year_one", "year_two", "net"),
  count_var  = c("count_t1_adj", "count_t2_adj", "count_t2_adj"),
  prop_var   = c("prop_t0_adj", "prop_t1_adj", "prop_t0_adj")
)

## define the 3 distance metrics
dist_vars <- c("dist_1", "dist_2", "dist_3")

## cross them to get all 9 combinations
model_specs <- timespans %>%
  tidyr::crossing(dist_var = dist_vars)
model_specs

## function to fit models
fit_one_model <- function(count_var, prop_var, dist_var, data) {
  
  # Build the formula dynamically as a string, then convert
  form <- as.formula(
    paste0(count_var, " ~ 0 + source + scale(", dist_var,
           ") + offset(log(", prop_var, ")) + (1 | lake)")
  )
  
  fit <- glmmTMB(form, family = poisson(), data = data)
  
  fit
}

# Fit all 9 models, storing the model objects alongside their spec
model_specs <- model_specs %>%
  mutate(
    model = pmap(
      list(count_var, prop_var, dist_var),
      ~ fit_one_model(count_var = ..1, prop_var = ..2, dist_var = ..3, data = data)
    )
  )

## function to extract model results
extract_results <- function(fit, timespan, dist_var) {
  
  coefs <- broom.mixed::tidy(fit, effects = "fixed", conf.int = TRUE) %>%
    select(term, estimate, std.error, conf.low, conf.high, p.value)
  
  is_sing <- tryCatch(
    performance::check_singularity(fit),
    error = function(e) NA
  )
  
  r2_vals <- tryCatch(
    if (isTRUE(is_sing)) NULL else performance::r2(fit),
    error = function(e) NULL
  )
  
  r2_marg <- if (!is.null(r2_vals) && !is.null(r2_vals$R2_marginal)) r2_vals$R2_marginal else NA
  r2_cond <- if (!is.null(r2_vals) && !is.null(r2_vals$R2_conditional)) r2_vals$R2_conditional else NA
  
  tibble(
    timespan       = timespan,
    dist_used      = dist_var,
    term           = coefs$term,
    estimate       = coefs$estimate,
    std_error      = coefs$std.error,
    conf_low       = coefs$conf.low,
    conf_high      = coefs$conf.high,
    p_value        = coefs$p.value,
    AIC            = AIC(fit),
    BIC            = BIC(fit),
    logLik         = as.numeric(logLik(fit)),
    r2_marginal    = r2_marg,
    r2_conditional = r2_cond,
    converged      = fit$fit$convergence == 0,
    singular       = is_sing
  )
}

## get results
results_df <- model_specs %>%
  mutate(
    results = pmap(
      list(model, timespan, dist_var),
      ~ extract_results(fit = ..1, timespan = ..2, dist_var = ..3)
    )
  ) %>%
  pull(results) %>%
  bind_rows() %>% group_by(timespan) %>% 
  mutate(p_value_adj = p.adjust(p_value, method = "BH")) %>% 
  ungroup()

view(results_df)


fit7 <- model_specs$model[[7]]
summary(fit7)
performance::r2(fit7)
check_singularity(fit7)

## view dist_ term from df
results_df %>% 
  filter(grepl("dist_", term)) %>%
  view()


fit3<-model_specs$model[[3]]
summary(fit3)

source_effects<-fit3 %>% 
  broom.mixed::tidy(effects = "fixed", conf.int = TRUE) %>% 
  filter(grepl("source", term)) %>% 
  select(term, estimate, std.error, conf.low, conf.high, p.value)

sd(source_effects$estimate)


m_offset <- glmmTMB(
  count_t2_adj ~ 0 + source + dist_3 + log(prop_t0_adj) + offset(log(prop_t0_adj)) + (1 | lake),
  family = poisson(),
  data = data
)

summary(m_offset)

m_data<- filter(success, time=="net")
  

lmer(logratio ~ source + scale(dist_3) + scale(log_init_prop) + (1 | lake), 
     data = m_data) %>% summary()


## poisson model with glmmTMB
m_poisson_tmb <- glmmTMB(
  count_t2*4 ~ 0 + source + dist_1 + prop_t0 + (1 | lake),
  family = poisson(),
  data = data
)

m_offset <- glmmTMB(
  count_t1*4 ~ 0 + source + dist_1 + offset(log(prop_t0)) + (1 | lake),
  family = poisson(),
  data = data
)

m_offset <- glmmTMB(
  count_t1*4 ~ 0 + source + dist_1 + offset(log(prop_t0_adj)) + (1 | lake),
  family = poisson(),
  data = data
)


fitted_vals <- predict(m_offset, type = "response")
data_check <- data %>% 
  mutate(pred = fitted_vals) %>% 
  group_by(lake) %>%
  summarise(pred_total = sum(pred), actual_N = first(N_t2)*4)


## poisson 
m_poisson <- brm(
  count_t2*4 ~ 0 + source + dist_1 + prop_t0 + (1 | lake),
  family = poisson(),
  data = data,
  save_pars = save_pars(all = TRUE))

## neg binomial
m_nb <- brm(
  count_t2*4 ~ 0 + source + dist_1 + prop_t0 + (1 | lake),
  family = negbinomial(),
  data = data,
  save_pars = save_pars(all = TRUE))

## sum check
fitted_vals <- fitted(m_nb)[, "Estimate"]
pred_check <- posterior_epred(m_nb) %>% colMeans()
data_check <- data %>% 
  mutate(pred = pred_check) %>% 
  group_by(lake) %>%
  summarise(pred_total = sum(pred), actual_N = first(N_t2)*4)

## glmmtmb 
library(glmmTMB)
m_poisson_tmb <- glmmTMB(
  count_t1*4 ~ 0 + source + dist_1 + prop_t0 + (1 | lake),
  family = poisson(),
  data = data
)

summary(m_poisson_tmb)

## sum check
fitted_vals <- predict(m_poisson_tmb, type = "response")
data_check <- data %>% 
  mutate(pred = fitted_vals) %>% 
  group_by(lake) %>%
  summarise(pred_total = sum(pred), actual_N = first(N_t2)*4)






## model
model1 <- brm(
  count_t1*4 ~ dist_1 + source + prop_t0 + (1 | lake),
  family = poisson(),
  data = data
)

pp_check(model1)

model2 <- brm(
  count_t2*4 ~ dist_1 + source + prop_t0 + (1 | lake),
  family = poisson(),
  data = data,
  save_pars = save_pars(all = TRUE))

model2_nb <- brm(count_t2*4 ~ dist_1 + source + prop_t0 + (1 | lake),
                 family = negbinomial(), 
                 data = data,
                 save_pars = save_pars(all = TRUE))

fitted_vals <- fitted(model2_nb)[, "Estimate"]
pred_check <- posterior_epred(model2_nb) %>% colMeans()
data_check <- data %>% 
   mutate(pred = pred_check) %>% 
  group_by(lake) %>%
  summarise(pred_total = sum(pred), actual_N = first(N_t2)*4)

loo_compare(loo(model2), loo(model2_nb))

summary(model2)
pp_check(model2)
pp_check(model2, type = "stat", stat = "sd")  # observed SD vs simulated SDs
pp_check(model2, type = "stat_2d", stat = c("mean", "sd"))  # joint check


model2_nb <- brm(count_t2*4 ~ dist_1 + source + prop_t0 + (1 | lake),
                 family = negbinomial(), 
                 data = data,
                 save_pars = save_pars(all = TRUE))

loo_compare(loo(model2), loo(model2_nb))


loo_model2 <- loo(model2, moment_match = TRUE)
loo_model2_nb <- loo(model2_nb, moment_match = TRUE)
loo_compare(loo_model2, loo_model2_nb)

model2_bi<-brm(
  count_t2*4 | trials(N_t2 * 4) ~
  dist_1 + source + prop_t0 + (1|lake),
  family = binomial(),
  data = data
)


#### FINAL MODEL ####

m_clogit <- brm(
  bf(
    count_t1*2 ~ 0 + source + dist_2 + prop_t0 + (1 | lake),
    family = poisson()
  ),
  data = data,
  save_pars = save_pars(all = TRUE)
)

library(bayesplot)
mcmc_plot(m_clogit, type = "dens")

fitted_vals <- fitted(m_clogit)[, "Estimate"]
data_check <- data %>% 
  mutate(pred = fitted_vals) %>% 
  group_by(lake) %>%
  summarise(pred_total = sum(pred), actual_N = first(N_t2)*4)

pp_check(m_clogit)
pp_check(m_clogit, type = "stat", stat = "sd")  # observed SD vs simulated SDs
pp_check(m_clogit, type = "stat_2d", stat = c("mean", "sd"))  # joint check



## source check
m_null <- brm(
  bf(
    count_t1*2 ~ 0  + dist_1 + prop_t0 + (1 | lake),
    family = poisson()
  ),
  data = data,
  save_pars = save_pars(all = TRUE)
)

loo_full <- loo(m_clogit, moment_match = T, reloo = T)
loo_null <- loo(m_null, moment_match = T, reloo = T)
loo_compare(loo_full, loo_null)

#### predicted data ####

newdata <- expand.grid(
  source = unique(data$source),
  dist_1 = seq(min(data$dist_1), max(data$dist_1), length.out = 100),
  prop_t0 = mean(data$prop_t0, na.rm = TRUE),
  lake = NA  # random effects set to population level
)

lp <- posterior_linpred(
  m_clogit,
  newdata = newdata,
  re_formula = NA
)

mu <- exp(lp)
mu_mean <- apply(mu, 2, mean)
newdata$mu <- mu_mean

ggplot(newdata, aes(x = dist_1, y = mu, color = source)) +
  geom_line(linewidth = 1) +
  theme_classic() +
  labs(
    y = "Expected ancestry contribution (pre-normalization)",
    x = "Environmental distance"
  )

newdata <- expand.grid(
  source = unique(data$source),
  dist_1 = seq(min(data$dist_1), max(data$dist_1), length.out = 100),
  prop_t0 = mean(data$prop_t0, na.rm = TRUE),
  lake = "pseudo"
)


lp <- posterior_linpred(
  m_clogit,
  newdata = newdata,
  re_formula = NA
)

mu <- exp(lp)


library(matrixStats)

mu_mean <- apply(mu, 2, mean)

newdata$mu <- mu_mean

newdata <- newdata %>%
  group_by(dist_1) %>%
  mutate(prop = mu / sum(mu)) %>%
  ungroup()

ggplot(newdata, aes(x = dist_1, y = prop, color = source)) +
  geom_line(linewidth = 1) +
  theme_classic() +
  labs(
    y = "Predicted ancestry proportion",
    x = "Environmental distance"
  )


library(tidybayes)
library(dplyr)

df<-as_draws_df(m_clogit) %>%
  summarise_draws()  # or custom extraction

## filter so variable starts with "b_"
df %>% filter(grepl("b_", variable)) %>% 
ggplot(aes(x = mean, y = variable)) +
  geom_point() +
  geom_errorbar(aes(xmin = q5, xmax = q95)) +
  theme_classic()
