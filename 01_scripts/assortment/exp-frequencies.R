#### EXPECTED FREQUENCIES ####

## packages
library(tidyverse)
library(cowplot)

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

## ancestry data
data<-read.csv("02_tidy-data/final-ancestry.csv") %>% 
  filter(year %in% c(20,21) | (lake=="GL" & year==24)) %>% 
  select(fish_id,lake,year,ends_with("round")) %>% 
  mutate(year=case_when(
    lake=="GL" ~ 2,
    lake!="GL" & year==20 ~ 1,
    lake!="GL" & year==21 ~ 2))

## std length data
length_lethal<-read.csv("02_tidy-data/other-data/lethal-data.csv") %>% 
  rename(fish_id=fishID) %>% 
  select(fish_id,std_length)

length_g<-read.csv("02_tidy-data/other-data/gill-rakers.csv") %>% 
  mutate(fish_id=paste0("GL24H",GL24L)) %>% 
  rename(std_length=SL) %>% 
  select(fish_id, std_length)

length_data<-bind_rows(length_lethal,length_g)

data<-left_join(data,length_data)

## year 1
data_1<-filter(data, year==1)

## year 2
data_2 <- data %>% filter(year == 2) %>%
  mutate(f2 = if_any(ends_with("round"), ~ .x == 0.25))

## plot by length
f2_plot<-ggplot(data_2, aes(x=std_length, fill=f2))+
  geom_histogram()+
  scale_fill_manual(values = c("grey","black"), labels=c("Unknown","Confirmed F2"))+
  labs(x="Standard Length (mm)", y="Count")+
  theme_bw()+
  facet_wrap(~lake)+
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size=14),
        axis.title = element_text(size = 14),
        axis.text = element_text(size=12),
        strip.text = element_text(size=12, face="bold"),
        strip.background = element_rect(fill = "grey95"))

## cluster by std length
data_2 <- data_2 %>%
  filter(!is.na(std_length)) %>%
  group_by(lake) %>%
  group_modify(~ {
    km <- kmeans(.x$std_length, centers = 2)
    means <- tapply(.x$std_length, km$cluster, mean)
    clust <- ifelse(km$cluster == which.min(means), 1, 2)
    .x$cluster <- clust
    .x
  }) %>%
  ungroup()

## plot clusters
clust_plot<-ggplot(data_2, aes(x=std_length, fill=factor(cluster)))+
  geom_histogram()+
  scale_fill_manual(values = c("black","grey"), labels=c("Small Cluster","Large Cluster"))+
  labs(x="Standard Length (mm)", y="Count")+
  theme_bw()+
  facet_wrap(~lake)+
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size=14),
        axis.title = element_text(size = 14),
        axis.text = element_text(size=12),
        strip.text = element_text(size=12, face="bold"),
        strip.background = element_rect(fill = "grey95"))

f1_plot<-plot_grid(f2_plot,clust_plot)
ggsave(f1_plot, filename = "03_figures/assortment/cluster-fig.tiff",
       device = "tiff",
       width = 1200, height=600, units = "px",
       dpi=300, scale=3)

## all f1 data
data_f1<-data_2 %>% 
  filter(lake %in% c("LP","FL","CC") |
           !lake %in% c("LP","FL","CC") & cluster==2) %>% 
  filter(f2==F) %>% 
  bind_rows(data_1)

## sums
source_sums<-data_f1 %>%
  group_by(lake) %>%
  summarise(across(ends_with("round"), \(x) sum(x, na.rm = TRUE)))

## counts
lake_counts<-data_f1 %>% 
  group_by(lake) %>% 
  summarise(n=n())

## proportions
source_props<-source_sums %>% 
  rowwise() %>%
  mutate(across(ends_with("round"),
                ~ .x / sum(c_across(ends_with("round")), na.rm = TRUE))) %>%
  ungroup()
colnames(source_props)<-str_remove(colnames(source_props),"_round")

## expected frequencies
freq_expected <- source_props %>%
  rowwise() %>%
  do({
    lake <- .$lake
    alleles <- names(.)[-1]          
    freqs <- unlist(.[-1])
    combos <- expand.grid(alleles, alleles, stringsAsFactors = FALSE)
    combos <- combos %>%
      mutate(genotype = ifelse(Var1 < Var2,
                               paste0(Var1, Var2),
                               paste0(Var2, Var1)),
             exp_freq = ifelse(Var1 == Var2,
                               freqs[match(Var1, alleles)]^2,
                               2 * freqs[match(Var1, alleles)] * freqs[match(Var2, alleles)])) %>%
      distinct(genotype, .keep_all = TRUE) %>%
      select(genotype, exp_freq)
    tibble(lake = lake) %>%
      bind_cols(pivot_wider(combos, names_from = genotype, values_from = exp_freq))
  }) %>%
  ungroup() %>% 
  pivot_longer(cols = -lake, names_to = "genotype", values_to = "freq")


## observed frequencies
colnames(data_f1)<-str_remove(colnames(data_f1),"_round")
obs_genos <- data_f1 %>% select(-c(fish_id,year,f2,cluster,std_length)) %>%
  rowwise() %>%
  mutate(
    alleles = list(names(pick(-lake))[pick(-lake) > 0]),
    genotype = if(length(alleles) == 2) {
      paste0(sort(alleles), collapse = "")
    } else if(length(alleles) == 1) {
      paste0(alleles, alleles)
    } else {
      NA_character_
    }
  ) %>%
  ungroup() %>%
  select(lake, genotype)

## frequencies
freq_observed <- obs_genos %>%
  group_by(lake, genotype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(lake) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

## joining
freq_data<-left_join(
  rename(freq_expected, freq_exp=freq),
  rename(freq_observed, freq_obs=freq))
freq_data[is.na(freq_data)]<-0

## cleaning
freq_data<-freq_data %>% 
  select(-n) %>% 
  mutate(pure=if_else(substr(genotype,1,2)==substr(genotype,3,4),T,F)) %>% 
  filter(freq_exp>0) %>% 
  mutate(dev_freq=freq_obs-freq_exp) %>% 
  left_join(lake_counts) %>% 
  mutate(
    count_exp=round(freq_exp*n),
    count_exp_raw=freq_exp*n,
    count_obs=freq_obs*n,
    o_e=count_obs-count_exp)

## saving
write.csv(freq_data, file = "02_tidy-data/assortment/freq-data.csv",
          quote = F, row.names = F)

## plotting all
all_plot<-ggplot(freq_data,aes(x=sqrt(count_exp),y=sqrt(count_obs),fill=pure))+
  geom_abline(intercept=0, slope=1, linetype="dashed", color="grey50")+
  geom_jitter(shape=21, size=3, alpha=0.6, width=0.05, height=0.05)+
  scale_fill_manual(values = c("grey90","grey25"), labels=c("Admixed","Pure"))+
  labs(x="Expected Count (sqrt)", y="Observed Count (sqrt)")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.225,0.875),
        axis.title = element_text(size = 16),
        axis.text = element_text(size=14),
        legend.title = element_blank(),
        legend.text = element_text(size=16))

## pures
pures<-freq_data %>% filter(pure==T) %>% 
  mutate(source=factor(substr(genotype,1,2), levels = sources))

## pure plot
pure_plot<-ggplot(pures, aes(x=sqrt(count_exp),y=sqrt(count_obs),fill=source))+
  geom_abline(intercept=0, slope=1, linetype="dashed", color="grey")+
  geom_jitter(shape=21, size=3, alpha=0.75, width=0.1, height=0.1)+
  scale_fill_manual(values = source_cols_alt)+
  labs(x="Expected Count (sqrt)", y="Observed Count (sqrt)")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        axis.title = element_text(size = 14),
        axis.text = element_text(size=12))

## 2020 data
length_20<-read.csv("02_tidy-data/assortment/length-data-2020.csv")

data_1<-filter(data, year==1)

data_1<-data_1 %>%
  mutate(specimen=substr(fish_id,5,8),
         specimen_new=str_replace_all(specimen,"O","0"),
         fish_id=paste0(substr(fish_id,1,4),specimen_new)) %>%
  select(-specimen,-specimen_new)

data_1<-data_1 %>% select(-std_length) %>% 
  full_join(select(length_20,fish_id,std_length,bent), by="fish_id") %>% 
  mutate(f1=if_any(ends_with("round"), ~ .x == 0.5))

data_1 %>% filter(!is.na(std_length), !is.na(f1)) %>% 
  ggplot(aes(x=std_length, fill=f1))+
  geom_histogram()+
  scale_fill_manual(values = c("grey","black"), labels=c("Unknown","Confirmed F1"))+
  labs(x="Standard Length (mm)", y="Count")+
  theme_bw()+
  facet_wrap(~lake)+
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size=14),
        axis.title = element_text(size = 14),
        axis.text = element_text(size=12),
        strip.text = element_text(size=12, face="bold"),
        strip.background = element_rect(fill = "grey95"))

## outliers
data_1<-data_1 %>% 
  mutate(outlier=case_when(
    lake=="CC" & std_length>60 ~ T,
    lake=="FL" & std_length>70 ~ T,
    TRUE ~ F))

## final f1 data
data_f1<-data_2 %>% 
  filter(lake %in% c("LP","FL","CC") |
           !lake %in% c("LP","FL","CC") & cluster==2) %>% 
  filter(f2==F) %>% 
  bind_rows(filter(data_1, outlier==F))

## saving
write.csv(data_f1, file = "02_tidy-data/assortment/final-f1-data.csv",
          quote = F, row.names = F)


