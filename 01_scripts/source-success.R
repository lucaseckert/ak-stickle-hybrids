#### Source Success ####

## Description: exploring source population success from ancestry data
## Author: Lucas Eckert (lucas.eckert@mail.mcgill.ca)

## packages 
library(tidyverse)
library(lme4)
library(lmerTest)

## ancestry data
ancestry_data<-read.csv("./02_tidy-data/final-ancestry.csv")

## for factors
sources<-c("SR","WK","LG","SL","WB","FG","WT","TL")
lakes<-c("CL","FL","HL","RL","CC","LL","LP","LO","GL")
limnetic_lakes<-c("CL","FL","HL","RL")
benthic_lakes<-c("CC","LL","LP")
both_lakes<-c("LO","GL")
source_cols<-c("#08519c","#3182bd","#6baed6","#bdd7e7",
               "#fdbe85","#fd8d3c","#e6550d","#a63603")
source_cols_alt<-c("#08519c","#3182bd","#6baed6","#bdd7e7",
                   "#bae4b3","#74c476","#31a354","#006d2c")

## standardize year
ancestry_data<-ancestry_data %>% mutate(year=case_when(
  year==19 ~ 0,
  year==20 ~ 1,
  year==21 ~ 2,
  year==22 & lake!="GL" ~ 3,
  year==22 & lake=="GL" ~ 0.5,
  year==23 & lake=="GL" ~ 1,
  year==24 & lake=="GL" ~ 2
))

## source success
round_cols<-c("FG_round","TL_round","WB_round","WT_round","LG_round","SL_round","SR_round","WK_round")
success <- ancestry_data %>%
  group_by(lake, year) %>%
  summarize(across(all_of(round_cols), sum, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(cols = all_of(round_cols), names_to = "source", values_to = "count") %>%
  group_by(lake, year) %>%
  mutate(prop = count / sum(count)) %>%
  mutate(source = factor(substr(source,1,2), levels=sources),
         lake = factor(lake, levels = lakes)) %>% 
  select(lake, year, source, prop)

## mortalities
score_cols<-c("FG_score","TL_score","WB_score","WT_score","LG_score","SL_score","SR_score","WK_score")
morts<-ancestry_data %>% filter(year==0) %>% rowwise() %>% 
  mutate(source = str_remove(score_cols[which.max(c_across(all_of(score_cols)))], "_score")) %>%
  ungroup() %>% select(fish_id,lake,source) %>%
  group_by(lake,source) %>% summarise(dead=n()) %>% 
  mutate(source = factor(source, levels=sources),
         lake = factor(lake, levels=lakes))
morts$dead[is.na(morts$dead)]<-0

## stocking
stocks<-read.csv("./02_tidy-data/other-data/stocking.csv") %>% pivot_longer(cols = FG:WK) %>% 
  select(lake=recipient_lake,source=name,stocked=value) %>% 
  filter(stocked>0) %>% 
  left_join(morts)
stocks$dead[is.na(stocks$dead)]<-0
stocks<-stocks %>% mutate(actual_stocked=stocked-dead) %>% 
  group_by(lake) %>%
  mutate(prop_stocked = stocked / sum(stocked),
         prop_actual_stocked = actual_stocked / sum(actual_stocked)) %>% 
  ungroup() %>% 
  mutate(delta_prop=prop_actual_stocked-prop_stocked) %>% 
  mutate(source = factor(source, levels=sources),
         lake = factor(lake, levels = lakes))

## lethal
lethal<-ancestry_data %>% filter(lake%in%lakes) %>% 
  group_by(lake, year) %>%
  summarize(across(all_of(round_cols), sum, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(cols = all_of(round_cols), names_to = "source", values_to = "count") %>%
  mutate(source=substr(source,1,2)) %>% 
  group_by(lake, year) %>%
  mutate(prop = count / sum(count)) %>%
  mutate(source = factor(source, levels=sources),
         lake = factor(lake, levels=lakes)) %>% 
  select(lake, year, source, prop) %>% 
  pivot_wider(names_from = year, values_from = prop,names_glue = "prop_{year}",values_fill = NA)

## props
props<-left_join(stocks,lethal) %>% 
  pivot_longer(cols = starts_with("prop"), names_to = "time", values_to = "prop") %>% 
  mutate(time=factor(time, levels = c("prop_stocked","prop_actual_stocked","prop_1","prop_2","prop_3","prop_0.5"))) %>% 
  mutate(time_numeric=as.numeric(time))

#g_props<-filter(props, lake=="GL", time %in% c("prop_actual_stocked","prop_0.5"))
#saveRDS(g_props, file = "02_tidy-data/g-props.RDS")

props$lake<-factor(props$lake, levels = c(limnetic_lakes,benthic_lakes,both_lakes))
props_fig<-ggplot(filter(props, time_numeric%in%c(2,3,4,5), !is.na(prop)), aes(x=time_numeric,y=prop,color=source))+
  geom_line(linewidth=1.5)+
  geom_point(size=3)+
  scale_x_continuous(
    breaks = c(2,3,4,5),
    labels = c("0", "1", "2","3"))+
  scale_color_manual(values=source_cols_alt)+
  theme_bw()+
  labs(x="Year", y="Proportion", color="Source")+
  facet_wrap(~lake, nrow=2)+
  theme(panel.grid.minor = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.9,0.25),
        axis.title = element_text(size = 18),
        axis.text = element_text(size=11),
        legend.text = element_text(size=14),
        legend.title = element_text(size = 18),
        strip.text = element_text(size=14))
ggsave(filename = "02_tidy-data/figures/props-fig.tiff",
       device = "tiff",
       width = 1440, height=900, units = "px",
       dpi=300)

## deltas
deltas<-left_join(stocks,lethal) %>% 
  mutate(delta0=0,
         delta1=(prop_1-prop_actual_stocked),
         delta2=(prop_2-prop_actual_stocked),
         delta3=(prop_3-prop_actual_stocked)) %>% 
  select(-delta_prop) %>% 
  pivot_longer(cols = starts_with("delta"), names_to = "time", values_to = "delta") %>% 
  mutate(time=as.numeric(substr(time,6,6))) %>% 
  mutate(delta_scaled=case_when(
    lake=="LO" ~ delta*(8/4),
    lake=="GL" ~ delta*(7/4),
    TRUE ~ delta
  ))

## this one maybe
deltas$lake<-factor(deltas$lake, levels = c(benthic_lakes,both_lakes,limnetic_lakes))
ggplot(filter(deltas, !is.na(delta)), aes(x=time,y=delta_scaled,color=source))+
  geom_hline(yintercept = 0, linetype="dashed", color="grey", linewidth=1)+
  geom_line(linewidth=1.5)+
  geom_point(size=3)+
  scale_x_continuous(
    breaks = c(0, 1, 2,3),
    labels = c("0", "1", "2","3"))+
  scale_color_manual(values=source_cols_alt)+
  theme_bw()+
  labs(x="Year", y="Scaled Change in Frequency", color="Source\nPopulation")+
  facet_wrap(~lake, nrow=2, dir="lb")+
  theme(panel.grid.minor = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.9,0.8),
        axis.title = element_text(size = 16),
        axis.text = element_text(size=14),
        legend.text = element_text(size=14),
        legend.title = element_text(size = 16, hjust=0.5, face="bold"),
        strip.text = element_text(size=16, face="bold"),
        strip.background = element_rect(fill = "grey95"))

ggsave(filename = "03_figures/delta-prop-fig.tiff",
       device = "tiff",
       width = 1440, height=900, units = "px",
       dpi=300, scale=2)

delta_means<-deltas %>% group_by(lake,time) %>% 
  summarize(delta_mean=mean(delta,na.rm=T),
            delta_sd=sd(delta,na.rm=T))

deltas<-left_join(deltas,delta_means) %>% 
  mutate(z_score=(delta-delta_mean)/delta_sd)

deltas$z_score[deltas$time==0]<-0

## THIS IS THE ONE ##
ggplot(filter(deltas, !is.na(z_score)), aes(x=time,y=z_score,color=source))+
  geom_hline(yintercept = 0, linetype="dashed", color="grey", linewidth=1)+
  geom_line(linewidth=1.5)+
  geom_point(size=3)+
  scale_x_continuous(
    breaks = c(0, 1, 2,3),
    labels = c("0", "1", "2","3"))+
  scale_color_manual(values=source_cols_alt)+
  theme_bw()+
  labs(x="Year", y="Change in Success", color="Source\nPopulation")+
  facet_wrap(~lake, nrow=2, dir="lb")+
  theme(panel.grid.minor = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.9,0.8),
        axis.title = element_text(size = 16),
        axis.text = element_text(size=14),
        legend.text = element_text(size=14),
        legend.title = element_text(size = 16, hjust=0.5, face="bold"),
        strip.text = element_text(size=16, face="bold"),
        strip.background = element_rect(fill = "grey95"))
ggsave(filename = "03_figures/delta-z-fig.tiff",
       device = "tiff",
       width = 1440, height=900, units = "px",
       dpi=300, scale=2)

deltas2<-left_join(stocks,lethal) %>% 
  mutate(delta_prop_0=delta_prop,
         delta_prop_1=prop_20-prop_actual_stocked,
         delta_prop_2=prop_21-prop_20,
         delta_prop_3=prop_22-prop_21) %>% 
  select(-delta_prop) %>% 
  pivot_longer(cols = starts_with("delta"), names_to = "time", values_to = "delta") %>% 
  mutate(time=as.numeric(substr(time,12,12)))

ggplot(filter(deltas2, time>0, time<3), aes(x=source, y=delta, fill=factor(time), color=source))+
  geom_boxplot()+
  scale_color_manual(values=source_cols)

deltas_sd<-deltas %>% mutate(source_ecotype = factor(case_when(
  lake %in% limnetic_lakes ~ "limnetic",
  lake %in% benthic_lakes ~ "benthic",
  lake %in% both_lakes ~ "both"))) %>%
  filter(!is.na(delta)) %>% 
  group_by(source_ecotype,time) %>% 
  summarize(delta_sd=sd(delta))

ggplot(filter(deltas, time%in%c(1,2)), aes(x=source, y=delta, fill=factor(time)))+
  geom_boxplot()

## SUCCESS DATA
deltas2<-left_join(stocks,lethal) %>% 
  mutate(delta_1=(prop_1-prop_actual_stocked),
         delta_2=(prop_2-prop_1),
         delta_net=(prop_2-prop_actual_stocked)) %>% 
  select(lake,source,delta_1,delta_2,delta_net,
         prop_1, prop_2, prop_actual_stocked) %>% 
  pivot_longer(cols = starts_with("delta"), names_to = "time", values_to = "delta") %>% 
  mutate(delta_norm=case_when(
    lake=="LO" ~ delta*2,
    lake=="GL" ~ delta*(7/4),
    TRUE ~ delta)) %>% 
  mutate(initial_prop=case_when(
    time=="delta_1" ~ prop_actual_stocked,
    time=="delta_2" ~ prop_1,
    time== "delta_net" ~ prop_actual_stocked)) %>% 
  mutate(initial_prop_norm=case_when(
    lake=="LO" ~ initial_prop*2,
    lake=="GL" ~ initial_prop*(7/4),
    TRUE ~ initial_prop)) %>% 
  select(lake, source, time, delta, delta_norm, initial_prop_norm)

write.csv(deltas2, file="02_tidy-data/success-data.csv",
          quote = F, row.names = F)

## freq dep
deltas2 %>% select(-initial_prop_norm) %>% 
  pivot_wider(names_from = time, values_from = delta_norm) %>% 
  ggplot(aes(x=delta_1, y=delta_2, color=source, fill=source))+
  geom_point(aes(fill=source),size=3, shape=21, alpha=0.75)+
  geom_smooth(aes(fill=source), method="lm", se=T, alpha=0.15)+
  scale_color_manual(values=source_cols_alt)+
  scale_fill_manual(values=source_cols_alt)+
  labs(x="Change in Proportion in Year 1", y="Change in Propotion in Year 2")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 14),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12))

freq_dep_plot<-deltas2 %>% filter(time %in% c("delta_2")) %>% 
ggplot(aes(x=initial_prop_norm, y=delta_norm, color=source, fill=source))+
  geom_point(aes(fill=source),size=3, shape=21, alpha=0.75)+
  geom_smooth(aes(fill=source), method="lm", se=T, alpha=0.15)+
  scale_color_manual(values=source_cols_alt)+
  scale_fill_manual(values=source_cols_alt)+
  labs(x="Proportion after Year 1", y="Change in Propotion in Year 2")+
  annotate("text", label="B", x=0.025, y=0.35, size=12)+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 16),
        axis.text.x = element_text(size=14),
        axis.text.y = element_text(size=14))

saveRDS(freq_dep_plot, file = "03_figures/figure-parts/freq-dep-plot.RDS")

#### OLD CODE ####

## environmental data
env<-read.csv("./02_tidy-data/other-data/env.csv")
pca_full<-prcomp(select(env,-lake,-lat,-long,-lake.type,-ecotype,-region))
pc_scores<-pca_full$x[,1:5]
rownames(pc_scores)<-env$lake
dist_mat<-dist(pc_scores, method = "euclidian") %>% as.matrix()

env_dist<-c()
for (i in 1:nrow(deltas2)) {
 env_dist[i]<-dist_mat[as.character(deltas2$lake[i]),as.character(deltas2$source[i])]
}
deltas2$env_dist<-env_dist

deltas2<-deltas2 %>% 
  mutate(env_dist_scaled=scale(env_dist),
         initial_prop_scaled=scale(initial_prop))
  
ggplot(pc_scores, aes(x=PC1,y=PC2, label=rownames(pc_scores)))+
  geom_text()

## regression
lmm<-lmer(z_score ~ source + env_dist_scaled + initial_prop_scaled + (1 | lake), data = filter(deltas2, time==1))
summary(lmm)

lmm2<-lmer(z_score ~ source + env_dist_scaled + initial_prop_scaled + (1 | lake), data = filter(deltas2, time==2))
summary(lmm2)

## other env data
env2<-read.csv("./02_tidy-data/other-data/env-2022.csv") %>% 
  filter(!is.na(doc)) %>% 
  left_join(select(env,lake,area,z,calc,litt.prop)) %>% 
  bind_rows(filter(env,lake %in% sources)) %>% 
  select(-lat,-long,-lake.type,-ecotype,-region,-secchi,-zoo,-daph,-daph.prop,-invert,-gam,-gam.prop,-chiro,-chiro.prop)

pca2<-prcomp(select(env2,-lake))
pc_scores2<-pca2$x[,1:3]
rownames(pc_scores2)<-env2$lake
dist_mat2<-dist(pc_scores2, method = "euclidian") %>% as.matrix()

env_dist2<-c()
for (i in 1:nrow(deltas2)) {
  env_dist2[i]<-dist_mat2[as.character(deltas2$lake[i]),as.character(deltas2$source[i])]
}
deltas2$env_dist_2<-scale(env_dist2)

## regression
lmm3<-lmer(z_score ~ source + env_dist_2 + initial_prop_scaled + (1 | lake), data = filter(deltas2, time==1))
summary(lmm)

lmm4<-lmer(z_score ~ source + env_dist_2 + initial_prop_scaled + (1 | lake), data = filter(deltas2, time==2))
summary(lmm2)

## freq dep
ggplot(filter(deltas2, time==2), aes(x=initial_prop_scaled, y=z_score))+
  geom_point()+
  geom_smooth(method="lm")


## population level stuff
pop_data<-data.frame(source=sources, effect_size=lmm@beta[1:8]) %>% 
  left_join(select(mort_means,source,overall_rate))

ggplot(pop_data, aes(x=overall_rate,y=effect_size,label=source))+
  geom_text()

lethal<-read.csv("./02_tidy-data/other-data/lethal-2021.csv") %>% 
  mutate(source=substr(Fish_ID,1,2)) %>% 
  filter(source %in% sources, !is.na(Mass_g)) %>% 
  mutate(source=factor(source, levels = sources)) %>% 
  group_by(source) %>% 
  summarize(mean_sl=mean(Std_length_mm, na.rm=T),
            mean_mass=mean(Mass_g, na.rm=T),
            parasite_freq=sum(S_solidus_N>0)/n())

pop_data<-left_join(pop_data,lethal)

ggplot(pop_data, aes(x=mean_sl,y=effect_size,label=source))+
  geom_text()
ggplot(pop_data, aes(x=mean_mass,y=effect_size,label=source))+
  geom_text()
ggplot(pop_data, aes(x=parasite_freq,y=effect_size,label=source))+
  geom_text()

lm1<-lm(effect_size~scale(overall_rate)+scale(mean_sl)+scale(parasite_freq),
        data=pop_data)
summary(lm1)

## loon
loon<-filter(deltas, lake=="LO", time<4, time>0) %>% 
  mutate(delta = abs(case_when(time==1 ~ prop_1-prop_0,
                           time==2 ~ prop_2-prop_1,
                           time==3 ~ prop_3-prop_2)))

loon_plot<-ggplot(loon, aes(x=time,y=delta))+
  geom_line(aes(color=source), alpha=0.5, linewidth =2)+
  geom_point(aes(fill=source), size=5, shape=21)+
  geom_smooth(method="lm", color="grey40", fill="grey", size=1, linetype="dashed")+
  scale_fill_manual(values=source_cols_alt)+
  scale_color_manual(values=source_cols_alt)+
  scale_x_continuous(breaks=c(1,2,3))+
  labs(x="Year", y="Abs. Change in Proportion")+
  annotate("text", label="B", x=2.9, y=0.23, size=10)+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 20),
        axis.text.x = element_text(size=18),
        axis.text.y = element_text(size=14))

lm(delta~time, data=filter(loon, is.finite(delta))) %>% summary()

## g lake stuff
g_props<-readRDS("02_tidy-data/g-props.RDS") %>%
  select(lake,source,time,prop) %>% 
  pivot_wider(values_from = prop, names_from = time) %>% 
  mutate(delta=prop_0.5-prop_actual_stocked,
         count=prop_0.5*58)

source_cols_g<-c("#08519c","#3182bd","#bdd7e7",
                 "#bae4b3","#74c476","#31a354","#006d2c")

g_plot<-ggplot(g_props, aes(x=source, y=delta, fill=source))+
  geom_bar(stat="identity", color="black", linewidth =0.5)+
  geom_hline(yintercept = 0,color="black", linewidth=0.5)+
  scale_fill_manual(values = source_cols_g)+
  labs(x="Source Population", y="Change in Proportion")+
  annotate("text", label="A", x=1, y=0.12, size=10)+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 20),
        axis.text.x = element_text(size=18),
        axis.text.y = element_text(size=14))

chisq<-chisq.test(x=g_props$count, p=g_props$prop_actual_stocked)

chisq$expected
g_props$p_value_approx <- 2 * pnorm(-abs(chisq$residuals))

fig<- plot_grid(g_plot,loon_plot, ncol = 2)
ggsave(fig, filename = "03_figures/timespans-fig.tiff",
       device = "tiff",
       width = 1440, height=550, units = "px",
       dpi=300, scale=2.5)

deltas3<- deltas2 %>%
  filter(time %in% c(1,2)) %>% 
  mutate(abs_delta=abs(case_when(time==1 ~ prop_1-prop_actual_stocked,
                                 time==2 ~ prop_2-prop_1)))

ggplot(deltas3, aes(x=factor(time), y=abs_delta))+
  geom_jitter(aes(fill=source), width = 0.1, shape=21, size=4, alpha=0.75)+
  geom_boxplot(outliers=F, alpha=0.5, fill="grey90", staplewidth = 0.1)+
  scale_fill_manual(values=source_cols_alt)+
  scale_x_discrete(labels = c("Year 1","Year 2"))+
  labs(y="Abs. Change in Proportion")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 18),
        axis.text.x = element_text(size=18),
        axis.text.y = element_text(size=14),
        axis.title.x = element_blank())
ggsave(filename = "03_figures/timespans-sup-fig.tiff",
       device = "tiff",
       width = 1200, height=600, units = "px",
       dpi=300, scale=2.5)

lm(abs_delta~time, data = deltas3) %>% summary()
t.test(abs_delta~time, data = deltas3)

ggplot(success, aes(x=lake, y=prop, fill=source))+
  geom_bar(position = "stack", stat = "identity")+
  theme_bw()+
  scale_fill_manual(values = source_cols)+
  xlab("")+
  ylab("Proportional Contribution")+
  guides(fill=guide_legend(title="Source Population:"))+
  theme(legend.position = "top", 
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 24),
        axis.text.x = element_text(size = 24),
        legend.text = element_text(size = 24),
        legend.title = element_text(size = 24),
        axis.text.y = element_text(size=18)) +
  facet_grid(~year)
