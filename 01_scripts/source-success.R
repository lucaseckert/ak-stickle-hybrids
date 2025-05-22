#### Source Success ####

## Description: exploring source population success from ancestry data
## Author: Lucas Eckert (lucas.eckert@mail.mcgill.ca)

## packages 
library(tidyverse)

## ancestry data
ancestry_data<-read.csv("./02_tidy-data/final-ancestry.csv")

## for factors
sources<-c("SR","WK","LG","SL","WB","FG","WT","TL")
lakes<-c("CL","FL","HL","RL","CC","LL","LP","LO")
source_cols<-c("#08519c","#3182bd","#6baed6","#bdd7e7",
               "#fdbe85","#fd8d3c","#e6550d","#a63603")
source_cols_alt<-c("#08519c","#3182bd","#6baed6","#bdd7e7",
                   "#bae4b3","#74c476","#31a354","#006d2c")

## source success
success <- ancestry_data %>%
  group_by(lake, year) %>%
  summarize(across(all_of(round_cols), sum, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(cols = all_of(round_cols), names_to = "pop", values_to = "count") %>%
  group_by(lake, year) %>%
  mutate(prop = count / sum(count)) %>%
  mutate(pop = factor(substr(pop,1,2), levels=c("LG","SL","SR","WK","FG","TL","WB","WT")),
         lake = factor(lake, levels = c("CL","FL","HL","RL","CC","LL","LP","LO","GL"))) %>% 
  select(lake, year, pop, prop)

ggplot(success, aes(x=lake, y=prop, fill=pop))+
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


## mortalities
morts<-ancestry_data %>% filter(year=="19") %>% rowwise() %>% 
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

ggplot(stocks, aes(x=source,y=delta_prop,color=source))+
  geom_point(size=5)+
  scale_color_manual(values = source_cols)

## lethal
lethal<-ancestry_data %>% filter(lake%in%lakes, year!="19") %>% 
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
  mutate(time=factor(time, levels = c("prop_stocked","prop_actual_stocked","prop_20","prop_21","prop_22"))) %>% 
  mutate(time_numeric=as.numeric(time))

ggplot(props, aes(x=time_numeric,y=prop,color=source))+
  geom_line(linewidth=2)+
  scale_color_manual(values=source_cols)+
  theme_bw()+
  facet_wrap(~lake, nrow=2)+
  theme(panel.grid.minor = element_blank())

ggplot(filter(props, time_numeric%in%c(2,3,4,5)), aes(x=time_numeric,y=prop,color=source))+
  geom_line(linewidth=1.5)+
  geom_point(size=3)+
  scale_x_continuous(
    breaks = c(2, 3, 4,5),
    labels = c("2019", "2020", "2021","2022"))+
  scale_color_manual(values=source_cols_alt)+
  theme_bw()+
  labs(x="", y="Proportion", color="Source")+
  facet_wrap(~lake, nrow=2)+
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        axis.title = element_text(size = 18),
        axis.text = element_text(size=11),
        legend.text = element_text(size=14),
        legend.title = element_text(size = 18),
        strip.text = element_text(size=14))

## deltas
deltas<-left_join(stocks,lethal) %>% 
  mutate(delta0=0,
         delta1=prop_20-prop_actual_stocked,
         delta2=prop_21-prop_actual_stocked,
         delta3=prop_22-prop_actual_stocked) %>% 
  select(-delta_prop) %>% 
  pivot_longer(cols = starts_with("delta"), names_to = "time", values_to = "delta") %>% 
  mutate(time=as.numeric(substr(time,6,6)))

ggplot(deltas, aes(x=time,y=delta,color=source))+
  geom_hline(yintercept = 0, linetype="dashed", color="grey", linewidth=1)+
  geom_line(linewidth=1.5)+
  geom_point(size=3)+
  scale_x_continuous(
    breaks = c(0, 1, 2,3),
    labels = c("2019", "2020", "2021","2022"))+
  scale_color_manual(values=source_cols_alt)+
  theme_bw()+
  labs(x="", y="Delta Proportion", color="Source")+
  facet_wrap(~lake, nrow=2)+
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        axis.title = element_text(size = 18),
        axis.text = element_text(size=11),
        legend.text = element_text(size=14),
        legend.title = element_text(size = 18),
        strip.text = element_text(size=14))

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

  
