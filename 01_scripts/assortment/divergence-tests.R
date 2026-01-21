#### DIVERGENCE TESTS ####

## packages
library(tidyverse)
library(lme4)
library(lmerTest)

## freq data
freq_data<-read.csv("02_tidy-data/assortment/freq-data.csv") %>% 
  mutate(type=factor(if_else(pure==T,"pure","admixed")),
         o_e_raw=count_obs-count_exp_raw)

## fst
fst<-read.csv("02_tidy-data/other-data/ak-fst.csv") %>% 
  select(first,second,fst) %>% 
  mutate(pop1 = pmin(first, second),
         pop2 = pmax(first, second)) %>% 
  mutate(genotype=paste0(pop1,pop2))

## adaptive fst
adapt_fst<-read.csv("02_tidy-data/assortment/adaptive-fst-new.csv") %>% 
  # separate pair column into first and second
  separate(pair, into = c("first", "second"), sep = "\\.") %>%
  select(first,second,fst_adapt=weighted_fst) %>% 
  mutate(pop1 = pmin(first, second),
         pop2 = pmax(first, second)) %>% 
  mutate(genotype=paste0(pop1,pop2))

## morph
morph<-read.csv("02_tidy-data/other-data/morph-ld.csv")
delta_ld<-c()
for(i in 1:nrow(fst)){
  pop1<-fst$pop1[i]
  pop2<-fst$pop2[i]
  ld1<-filter(morph,source==pop1)$ld
  ld2<-filter(morph,source==pop2)$ld
  delta_ld[i]<-abs(ld1-ld2)
}

## combining
div_data<-fst %>% 
  left_join(select(adapt_fst,genotype,fst_adapt), by="genotype") %>% 
  mutate(morph=delta_ld) %>% 
  select(genotype,fst,fst_adapt,morph)

## saving
write.csv(div_data, file="02_tidy-data/assortment/divergence-data.csv",
          quote=F, row.names = F)

## merging with freq data
data<-freq_data %>% 
  left_join(div_data, by="genotype") %>% 
  mutate(fst=if_else(is.na(fst),0,fst),
         fst_adapt=if_else(is.na(fst_adapt),0,fst_adapt),
         morph=if_else(is.na(morph),0,morph))

## plotting
data_all<-mutate(data, lake="All")
fig_data<-bind_rows(data,data_all) %>% 
  select(lake, type, o_e_raw, fst, fst_adapt, morph) %>% 
  mutate(lake=factor(lake, levels=c("All",lakes))) %>% 
  pivot_longer(cols = c(fst, fst_adapt, morph), names_to = "divergence", values_to = "value") %>%
  mutate(divergence=factor(divergence, levels=c("fst","fst_adapt","morph"),
                           labels=c("Genetic (neutral)","Genetic (adaptive)","Morphological"))) %>%
  filter(type=="admixed")

fig_data %>% 
  ggplot(aes(x=value, y=o_e_raw))+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey", linewidth=0.75)+
  geom_point(shape=21, size=2, alpha=0.75, fill="grey45")+
    labs(y="Obs. Count - Exp. Count")+
    theme_bw()+
    theme(panel.grid.minor = element_blank(),
          axis.text.x = element_text(size=10),
          axis.title.y = element_text(size=12),
          axis.title.x = element_blank(),
          axis.text.y = element_text(size=10),
          strip.background = element_rect(fill="grey95"),
          strip.text = element_text(face="bold", size=10))+
  facet_grid2(
    rows = vars(lake),
    cols = vars(divergence),
    scales = "free_x",
    strip = strip_themed(
      background_y = elem_list_rect(fill = all_lake_cols)
    )
  )

ggsave(filename = "03_figures/assortment/div-fig.tiff",
       device = "tiff",
       width = 600, height=800, units = "px",
       dpi=300, scale=3)

## linear models 
lm_results<-fig_data %>% 
  group_by(lake, divergence) %>% 
  group_modify(~ {
    model <- lm(o_e_raw ~ scale(value), data = .x)
    tidy_model <- broom::tidy(model)
    glance_model <- broom::glance(model)
    results <- tidy_model %>%
      filter(term == "scale(value)") %>%
      select(estimate, std.error, statistic, p.value) %>%
      bind_cols(glance_model %>% select(r.squared, adj.r.squared, sigma, df.residual))
    results
  }) %>% 
  ungroup() %>%
  group_by(divergence) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
  ungroup()

## all models
sig_lakes<-c("GL","FL","RL","LP")

lmer(o_e_raw~scale(fst)+(1|lake), data=filter(data, type=="admixed")) %>% summary()
lmer(o_e_raw~scale(fst)+(1|lake), data=filter(data, type=="admixed", lake %in% sig_lakes)) %>% summary()

lmer(o_e_raw~scale(fst_adapt)+(1|lake), data=filter(data, type=="admixed")) %>% summary()
lmer(o_e_raw~scale(fst_adapt)+(1|lake), data=filter(data, type=="admixed", lake %in% sig_lakes)) %>% summary()

lmer(o_e_raw~scale(morph)+(1|lake), data=filter(data, type=="admixed")) %>% summary()
lmer(o_e_raw~scale(morph)+(1|lake), data=filter(data, type=="admixed", lake %in% sig_lakes)) %>% summary()



## model
fst_mod <- lmer(o_e~scale(fst)+(1|lake), data=filter(data, type=="admixed", lake %in% c("RL","GL","FL","LP")))
summary(fst_mod)

morph_mod <- lmer(o_e~scale(morph)+(1|lake), data=filter(data, type=="admixed", lake %in% c("RL","GL","FL","LP")))
summary(morph_mod)

lm(o_e~morph, data=filter(data, type=="admixed", lake=="FL")) %>% summary()

ggplot(data, aes(x=fst_adapt, y=morph))+
  geom_point()+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey", linewidth=0.75)+
  labs(x="Adaptive Fst", y="Morphological Divergence")+
  theme_bw()

