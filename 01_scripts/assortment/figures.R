#### HWE FIGS ####

## packages
library(tidyverse)
library(ape)
library(ggtree)
library(cowplot)
library(ggh4x)

## for factors
sources<-c("SR","WK","LG","SL","WB","FG","WT","TL")
benthic_sources<-c("FG","TL","WB","WT")
limnetic_sources<-c("LG","SL","SR","WK")
lakes<-c("CC","LL","LP","CL","FL","HL","RL","GL","LO")
limnetic_lakes<-c("CL","FL","HL","RL")
benthic_lakes<-c("CC","LL","LP")
both_lakes<-c("LO","GL")
source_cols_alt<-c("#08519c","#3182bd","#6baed6","#bdd7e7",
                   "#bae4b3","#74c476","#31a354","#006d2c")
all_lake_cols<-c("grey95",rep("#6BAED6",4),rep("#74C476",3),rep("#70B9A6",2))

## freq data
freq_data<-read.csv("02_tidy-data/assortment/freq-data.csv") %>% 
  mutate(type=factor(if_else(pure==T,"pure","admixed")),
         o_e = count_obs - count_exp_raw) %>% 
  mutate(ecotype=factor(case_when(
    lake %in% limnetic_lakes ~ "limnetic",
    lake %in% benthic_lakes ~ "benthic",
    lake %in% both_lakes ~ "both"
  ), levels = c("benthic","limnetic","both")))

## plotting all
all_plot<-ggplot(freq_data,aes(x=count_exp_raw,y=count_obs,fill=pure))+
  geom_abline(intercept=0, slope=1, linetype="dashed", color="grey50")+
  #geom_jitter(shape=21, size=3, alpha=0.6, width=0.05, height=0.05)+
  geom_point(shape=21, size=3, alpha=0.75)+
  scale_fill_manual(values = c("grey45","grey90"), labels=c("Admixed","Pure"))+
  scale_x_sqrt(breaks=c(1,10,20,40,60))+
  scale_y_sqrt(breaks=c(1,10,20,40,60))+
  labs(x="Expected Count", y="Observed Count")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.2,0.75),
        axis.title = element_text(size = 12),
        axis.text = element_text(size=10),
        legend.title = element_blank(),
        legend.text = element_text(size=12),
        legend.background = element_rect(color="grey90"))

## means
source_means<-freq_data %>% 
  group_by(type) %>% 
  summarise(mean_o_e = mean(o_e, na.rm = TRUE), .groups = "drop")

## plotting diff
all_boxes<-ggplot(freq_data, aes(x = type, y = o_e, fill=type)) +
  geom_line(
    data = source_means,
    aes(x = type, y = mean_o_e, group=1),
    linewidth = 0.7,
    color = "grey50",
    linetype="dashed")+  
  geom_jitter(shape=21, size=3, alpha=0.5, width=0.15)+
  geom_point(data = source_means, aes(x = type, y = mean_o_e),
             shape = 3, size = 6, stroke = 1.25)+
  scale_fill_manual(values = c("grey90","grey25"))+
  scale_x_discrete(labels=c("Admixed","Pure"))+
  labs(y="Obs - Exp", x="Ecotype")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title.y = element_text(size = 12),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=10),
        axis.text.x = element_text(size=12))

## source pop fig
source_fig<-plot_grid(all_plot, all_boxes, rel_widths = c(4,3))
ggsave(source_fig, filename = "03_figures/assortment/source-fig.tiff",
       device = "tiff",
       width = 1200, height=600, units = "px",
       dpi=300, scale=2.5)

## by lake
lake_means<-freq_data %>%
  group_by(lake, type) %>%
  summarise(mean_o_e = mean(o_e, na.rm = TRUE), .groups = "drop")

## lake plot
freq_data<-freq_data %>% mutate(lake=factor(lake, levels = lakes))
lake_means<-lake_means %>% mutate(lake=factor(lake, levels = lakes))

lake_points<-ggplot(freq_data, aes(x = type, y = o_e, fill=type)) +
  geom_line(
    data = lake_means,
    aes(x = as.numeric(type), y = mean_o_e, group = lake),
    linewidth = 0.5,
    color = "grey50",
    linetype="dashed")+  
  geom_jitter(shape=21, size=2, alpha=0.5, width=0.15)+
  geom_point(data = lake_means, aes(x = type, y = mean_o_e),
             shape = 3, size = 3, stroke = 1)+
  scale_fill_manual(values = c("grey90","grey25"), labels=c("Admixed","Pure"))+
  scale_x_discrete(labels=c("",""))+
  labs(y="Obs - Exp", x="Ecotype")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        #legend.position.inside = c(0.9,0.45),
        #legend.title = element_blank(),
        #legend.text = element_text(size=10),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size=18, color="white"),
        axis.text.y = element_text(size=12),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.text = element_text(size=10),
        strip.background = element_rect(fill = "grey95"))+
  facet_wrap(~lake, ncol=5)
  # remove crossbars from legend
  #guides(fill = guide_legend(override.aes = list(shape = 21)))

ggsave(lake_points, filename = "03_figures/assortment/lake-fig.tiff",
       device = "tiff",
       width = 900, height=600, units = "px",
       dpi=300, scale=2)


#### NEW NEW ####

## some factors
kenai_sources<-c("TL","WT","SL","WK")
matsu_sources<-c("FG","WB","LG","SR")

allele_ecotype <- c(
  setNames(rep("B", length(benthic_sources)), benthic_sources),
  setNames(rep("L", length(limnetic_sources)), limnetic_sources))

allele_region <- c(
  setNames(rep("K", length(benthic_sources)), kenai_sources),
  setNames(rep("M", length(limnetic_sources)), matsu_sources))

## data
freq_plot_data<-freq_data %>% 
  mutate(genotype_source=type,
         allele_1=substr(genotype,1,2),
         allele_2=substr(genotype,3,4),
         allele_ecotype_1=allele_ecotype[allele_1],
         allele_ecotype_2=allele_ecotype[allele_2],
         allele_region_1=allele_region[allele_1],
         allele_region_2=allele_region[allele_2],
         genotype_region=if_else(allele_region_1==allele_region_2,"pure","admixed"),
         genotype_ecotype=if_else(allele_ecotype_1==allele_ecotype_2,"pure","admixed"),
         genotype_ecotype_2=case_when(
           allele_ecotype_1=="B" & allele_ecotype_2=="B" ~ "Benthic",
           allele_ecotype_1=="L" & allele_ecotype_2=="L" ~ "Limnetic",
           TRUE ~ "Hybrid"),
         o_e_raw=count_obs-count_exp_raw) %>% 
  select(lake, genotype, o_e_raw, starts_with("genotype_")) %>% 
  pivot_longer(cols = starts_with("genotype_"),
               names_to = "group",
               values_to = "type",
               names_prefix = "genotype_")

## qucik ecotype plot
freq_plot_data %>% filter(lake %in% both_lakes) %>% 
  filter(group=="ecotype_2") %>% 
  ggplot(aes(x=type, y=o_e_raw, fill=type))+
  geom_jitter(shape=21, size=3, alpha=1, width=0.15)+
  scale_fill_manual(values = c("#74C476","#70B9A6","#6BAED6"))+
  labs(y="Obs. Count - Exp. Count")+
  theme_bw()+
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size=12),
        axis.title.y = element_text(size=12),
        axis.text.y = element_text(size=10),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.background = element_rect(fill="#70B9A6"),
        strip.text = element_text(size=12, face="bold"))+
  facet_wrap(~lake)

ggsave(filename = "03_figures/assortment/assort-eco-supp-fig.tiff",
       device = "tiff",
       width = 800, height=400, units = "px",
       dpi=300, scale=3)

## getting rid of that
freq_plot_data<-freq_plot_data %>% 
  filter(group!="ecotype_2")

## means
freq_plot_means<-freq_plot_data %>% 
  group_by(lake, group, type) %>% 
  summarise(mean_o_e=mean(o_e_raw, na.rm=T), .groups="drop")

## all lakes
freq_all <- freq_plot_data %>%
  mutate(lake = "All")

means_all <- freq_plot_data %>% 
  mutate(lake = "All") %>%
  group_by(lake, group, type) %>% 
  summarise(mean_o_e=mean(o_e_raw, na.rm=T), .groups="drop")

freq_plot_data<- bind_rows(freq_plot_data, freq_all) %>% 
  mutate(group=factor(group, levels=c("source","region","ecotype"), labels=c("Source","Region","Ecotype")),
         lake=factor(lake, levels=c("All",limnetic_lakes,benthic_lakes,both_lakes)))

freq_plot_means <- bind_rows(freq_plot_means, means_all) %>%
  mutate(group=factor(group, levels=c("source","region","ecotype"), labels = c("Source","Region","Ecotype")),
         lake=factor(lake, levels=c("All",limnetic_lakes,benthic_lakes,both_lakes)))

## annotations
assortment_df<-read.csv("02_tidy-data/assortment/assortment-summary.csv") %>% 
  mutate(group=factor(group, levels=c("source","region","ecotype"), labels = c("Source","Region","Ecotype")),
         lake=factor(lake, levels=c("All",limnetic_lakes,benthic_lakes,both_lakes))) %>% 
  filter(p_adj<0.05) %>% 
  mutate(x=1.5, 
         y=-11,
         label = paste0("F[IS]==", round(Fis, 2)))


## plotting
all_plot<-freq_plot_data %>% 
  filter(group!="Ecotype") %>% 
ggplot(aes(x = type, y = o_e_raw, fill = type)) +
  geom_line(
    data = filter(freq_plot_means, group!="Ecotype"),
    aes(x = type, y = mean_o_e, group = interaction(lake, group)),
    linewidth = 0.5,
    color = "black",
    linetype = "dashed") +
  geom_jitter(shape=21, size=2, alpha=0.75, width=0.15) +
  geom_point(
    data = filter(freq_plot_means, group!="Ecotype"),
    aes(x = type, y = mean_o_e),
    shape = 3, size = 3, stroke = 1,
    show.legend = FALSE) +
  geom_text(
    data = filter(assortment_df, group!="Ecotype"),
    aes(x, y, label = label),
    parse = T,
    inherit.aes = FALSE,
    size=3)+
  scale_fill_manual(values = c("grey65", "grey95"),
                    labels = c("Admixed", "Pure")) +
  scale_x_discrete(labels = c("", "")) +
  labs(y = "Obs. Count - Exp. Count") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size=12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 10, face="bold"),
    strip.background = element_rect(fill="grey95")) +
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 1,
        shape = 21)))+
  facet_grid2(
    cols = vars(lake),
    rows = vars(group),
    scales = "free_x",
    strip = strip_themed(
      background_x = elem_list_rect(fill = all_lake_cols)))

## ecotype
eco_plot<-freq_plot_data %>% 
  filter(group=="Ecotype", lake %in% both_lakes) %>% 
  ggplot(aes(x = type, y = o_e_raw, fill = type)) +
  geom_line(
    data = filter(freq_plot_means, group=="Ecotype", lake %in% both_lakes),
    aes(x = type, y = mean_o_e, group = interaction(lake, group)),
    linewidth = 0.5,
    color = "black",
    linetype = "dashed") +
  geom_jitter(shape=21, size=2, alpha=0.75, width=0.15) +
  geom_point(
    data = filter(freq_plot_means, group=="Ecotype", lake %in% both_lakes),
    aes(x = type, y = mean_o_e),
    shape = 3, size = 3, stroke = 1,
    show.legend = FALSE) +
  geom_text(
    data = filter(assortment_df, group=="Ecotype"),
    aes(x, y=-4, label = label),
    parse = T,
    inherit.aes = FALSE,
    size=4)+
  scale_fill_manual(values = c("grey65", "grey95"),
                    labels = c("Admixed", "Pure")) +
  scale_x_discrete(labels = c("", "")) +
  labs(y = "Obs. Count - Exp. Count") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size=12, color="white"),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 10, face="bold"),
    strip.background = element_rect(fill="grey95")) +
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 0,
        shape = 21,
        color="white")))+
  facet_grid2(
    cols = vars(lake),
    rows = vars(group),
    scales = "free_x",
    strip = strip_themed(
      background_x = elem_list_rect(fill = "#70B9A6")))

plot_grid(all_plot, eco_plot, ncol=2, rel_widths = c(3,1))

ggsave(filename = "03_figures/assortment/assortment-fig.tiff",
       device = "tiff",
       width = 1200, height=400, units = "px",
       dpi=300, scale=3)




all_plot_levels<-c("All",limnetic_lakes,benthic_lakes,both_lakes)
all_lake_cols<-c("grey95",rep("#6BAED6",4),rep("#74C476",3),rep("#70B9A6",2))
ecotype_cols<-c("#74C476","#6BAED6","#70B9A6")

freq_plot_data  <- bind_rows(freq_data, freq_all) %>% 
  mutate(lake = factor(lake, levels = all_plot_levels),
         point_size=if_else(lake=="All","small","big"))
means_plot_data <- bind_rows(lake_means, means_all) %>%
  mutate(lake = factor(lake, levels = all_plot_levels))

all_points<-ggplot(freq_plot_data, aes(x = type, y = o_e, fill = type)) +
  geom_line(
    data = means_plot_data,
    aes(x = as.numeric(type), y = mean_o_e, group = lake),
    linewidth = 0.5,
    color = "black",
    linetype = "dashed"
  ) +
  geom_jitter(aes(size=point_size), shape = 21, alpha = 0.65, width = 0.15) +
  scale_size_manual(values = c(2,1.5)) +
  geom_point(
    data = means_plot_data,
    aes(x = type, y = mean_o_e),
    shape = 3, size = 3, stroke = 1
  ) +
  scale_fill_manual(values = c("grey45", "grey90"),
                    labels = c("Admixed", "Pure")) +
  scale_x_discrete(labels = c("", "")) +
  labs(y = "Obs. Count - Exp. Count", x = "Ecotype") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "none",
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 18, color = "white"),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 10, face="bold")) +
  facet_wrap2(
    ~ lake,
    ncol = 5,
    strip = strip_themed(
      background_x = elem_list_rect(fill = all_lake_cols),
      text_x = elem_list_text(size = 10)
    )
  )

## all fig
all_fig<-plot_grid(all_plot, all_points, rel_widths = c(5,6), nrow=1)
ggsave(all_fig, filename = "03_figures/assortment/all-fig.tiff",
       device = "tiff",
       width = 1200, height=500, units = "px",
       dpi=300, scale=2.5)
 
#### DIVERGENCE FIGS ####

## data
div_data<-read.csv("02_tidy-data/assortment/divergence-data.csv") %>% 
  right_join(freq_data, by="genotype") %>% 
  mutate(fst=if_else(is.na(fst),0,fst),
         fst_adapt=if_else(is.na(fst_adapt),0,fst_adapt),
         morph=if_else(is.na(morph),0,morph))

## plotting
div_data_all<-mutate(div_data, lake="All")
fig_data<-bind_rows(div_data,div_data_all) %>% 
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
      background_y = elem_list_rect(fill = all_lake_cols)))

ggsave(filename = "03_figures/assortment/div-fig.tiff",
       device = "tiff",
       width = 600, height=800, units = "px",
       dpi=300, scale=3)


## or 
div_1<-fig_data %>% 
  filter(lake=="All") %>% 
  ggplot(aes(x=value, y=o_e_raw))+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey50", linewidth=0.75)+
  geom_point(shape=21, size=2, alpha=0.75, fill="grey45")+
  labs(y="Obs. Count - Exp. Count")+
  #ylim(-12,12)+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(size=10),
        axis.title.y = element_text(size=12, color="white"),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=10),
        strip.background = element_rect(fill="grey95"),
        strip.text = element_text(face="bold", size=10))+
  facet_grid2(
    rows = vars(lake),
    cols = vars(divergence),
    scales = "free_x")

div_2<-fig_data %>% 
  filter(lake %in% limnetic_lakes) %>% 
  ggplot(aes(x=value, y=o_e_raw))+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey50", linewidth=0.75)+
  geom_point(shape=21, size=2, alpha=0.75, fill="grey45")+
  labs(y="Obs. Count - Exp. Count")+
  #ylim(-12,12)+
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
      background_y = elem_list_rect(fill = "#6BAED6"),
      background_x = element_blank(),
      text_x = element_blank()))

div_12<-plot_grid(div_1, div_2, ncol=1, rel_heights = c(1,3))

div_3<-fig_data %>% 
  filter(lake %in% benthic_lakes) %>% 
  ggplot(aes(x=value, y=o_e_raw))+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey50", linewidth=0.75)+
  geom_point(shape=21, size=2, alpha=0.75, fill="grey45")+
  labs(y="Obs. Count - Exp. Count")+
  #ylim(-12,12)+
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
      background_y = elem_list_rect(fill = "#74C476"),
      background_x = elem_list_rect(fill = "grey95")))

div_4<-fig_data %>% 
  filter(lake %in% both_lakes) %>% 
  ggplot(aes(x=value, y=o_e_raw))+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey50", linewidth=0.75)+
  geom_point(shape=21, size=2, alpha=0.75, fill="grey45")+
  labs(y="Obs. Count - Exp. Count")+
  ylim(-6,12)+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(size=10),
        axis.title.y = element_text(size=12, color="white"),
        axis.title.x = element_blank(),
        axis.text.y = element_text(size=10),
        strip.background = element_rect(fill="grey95"),
        strip.text = element_text(face="bold", size=10))+
  facet_grid2(
    rows = vars(lake),
    cols = vars(divergence),
    scales = "free_x",
    strip = strip_themed(
      background_y = elem_list_rect(fill = "#70B9A6"),
      background_x = element_blank(),
      text_x = element_blank()))

div_34<-plot_grid(div_3, div_4, ncol=1, rel_heights = c(4,2.5))

div_plot<-plot_grid(div_12, div_34, ncol=2, rel_widths = c(1,1))

ggsave(div_plot,
       filename = "03_figures/assortment/div-fig-new.tiff",
       device = "tiff",
       width = 1200, height=600, units = "px",
       dpi=300, scale=3)

div_3b<-fig_data %>% 
  filter(lake %in% benthic_lakes) %>% 
  ggplot(aes(x=value, y=o_e_raw))+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey50", linewidth=0.75)+
  geom_point(shape=21, size=2, alpha=0.75, fill="grey45")+
  labs(y="Obs. Count - Exp. Count")+
  #ylim(-12,12)+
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
      background_y = elem_list_rect(fill = "#74C476"),
      background_x = element_blank(),
      text_x = element_blank()))

div_plot_2<-plot_grid(div_1, div_2, div_3b, div_4, ncol=1, rel_heights = c(1.5,4,3,2))

ggsave(div_plot_2,
       filename = "03_figures/assortment/div-fig-alt.tiff",
       device = "tiff",
       width = 800, height=1200, units = "px",
       dpi=300, scale=2.5)

#### TREE FIGURES ####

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
div_data<-fst %>% mutate(morph=delta_ld) %>% 
  select(genotype,fst,morph) %>% 
  left_join(select(adapt_fst,genotype,fst_adapt), by="genotype")

## tree data
fst_matrix<-matrix(ncol=8,nrow =8)
colnames(fst_matrix)<-rownames(fst_matrix)<-sources
for (i in 1:nrow(fst)) {
  pop_1<-fst$pop1[i]
  pop_2<-fst$pop2[i]
  value<-fst$fst[i]
  fst_matrix[pop_1,pop_2]<-fst_matrix[pop_2,pop_1]<-value
}
fst_matrix[is.na(fst_matrix)] <- 0
fst_dist<-as.dist(fst_matrix)

## making tree
nj_tree<-nj(fst_dist)
rooted_tree<-root(nj_tree, outgroup = "TL", resolve.root = TRUE)
plot(rooted_tree, cex = 1.2)
p<-ggtree(rooted_tree)
p$data <- left_join(p$data, select(morph,source,ld), by = c("label" = "source"))
lim <- max(abs(range(morph$ld, na.rm = TRUE)))

## plotting the tree
tree_plot<-p +
  geom_tippoint(aes(color = ld), size = 5) +
  geom_tiplab(size = 4, hjust = -0.5) +
  scale_color_gradientn(colors = rev(source_cols_alt), limits = c(-lim, lim), name = "Body Shape LD") +
  theme_tree()+
  coord_cartesian(clip = "off")+
  theme(legend.position = "bottom",
        legend.text = element_text(size=10),
        legend.title = element_text(size=12, margin = margin(b=12,r=10)),
        legend.key.width = unit(1, "cm"),
        legend.key.height = unit(0.25, "cm"),
        plot.margin = margin(0, 10, 0, 0, unit = "pt"))

ggsave(tree_plot, filename = "03_figures/assortment/tree.tiff",
       device = "tiff",
       width = 700, height=600, units = "px",
       dpi=300, scale=1.5)

## adaptive tree
adapt_fst_matrix<-matrix(ncol=8,nrow =8)
colnames(adapt_fst_matrix)<-rownames(adapt_fst_matrix)<-sources
for (i in 1:nrow(adapt_fst)) {
  pop_1<-adapt_fst$pop1[i]
  pop_2<-adapt_fst$pop2[i]
  value<-adapt_fst$fst_adapt[i]
  adapt_fst_matrix[pop_1,pop_2]<-adapt_fst_matrix[pop_2,pop_1]<-value
}
adapt_fst_matrix[is.na(adapt_fst_matrix)] <- 0
adapt_fst_dist<-as.dist(adapt_fst_matrix)

## making tree
nj_tree<-nj(adapt_fst_dist)
plot(nj_tree, cex = 1.2)
p<-ggtree(nj_tree)
p$data <- left_join(p$data, select(morph,source,ld), by = c("label" = "source"))
lim <- max(abs(range(morph$ld, na.rm = TRUE)))

## plotting the tree
adapt_plot<-p +
  geom_tippoint(aes(color = ld), size = 5) +
  geom_tiplab(size = 4, hjust = -0.5) +
  scale_color_gradientn(colors = rev(source_cols_alt), limits = c(-lim, lim), name = "Body Shape LD") +
  theme_tree()+
  coord_cartesian(clip = "off")+
  theme(legend.position = "bottom",
        legend.text = element_text(size=10),
        legend.title = element_text(size=12, margin = margin(b=12,r=10)),
        legend.key.width = unit(1, "cm"),
        legend.key.height = unit(0.25, "cm"),
        plot.margin = margin(0, 10, 0, 0, unit = "pt"))

## div plot
fst_morph<-ggplot(div_data, aes(x=morph, y=fst_adapt))+
  geom_point(shape=21, size=3, fill="grey75", alpha=0.75)+
  geom_smooth(method="lm", se=F, linetype="dashed", color="grey25", linewidth=0.75)+
  labs(x="Morphological Divergence (Δ LD)", y="Genetic Divergence (Adaptive FST)")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        axis.title.x = element_text(size=12),
        axis.title.y = element_text(size=12),
        axis.text.x = element_text(size=10),
        axis.text.y = element_text(size=10))

plot_grid(fst_morph, adapt_plot, ncol=2, rel_widths = c(1,1))

ggsave(filename = "03_figures/assortment/adaptive-tree-supp.tiff",
       device = "tiff",
       width = 1200, height=600, units = "px",
       dpi=300, scale=2.5)

