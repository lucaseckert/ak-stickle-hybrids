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


#### new try ####

freq_all <- freq_data %>%
  mutate(lake = "All")

means_all <- source_means %>%
  mutate(lake = "All")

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
 

## tree fig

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

ggsave(tree_plot, filename = "03_figures/assortment/adaptive-tree.tiff",
       device = "tiff",
       width = 700, height=600, units = "px",
       dpi=300, scale=1.5)

