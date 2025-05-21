#### Source Success ####

## Description: exploring source population success from ancestry data
## Author: Lucas Eckert (lucas.eckert@mail.mcgill.ca)

## packages 
library(tidyverse)

## ancestry data
ancestry_data

## source success
success <- ancestry_data %>%
  group_by(lake, year) %>%
  summarize(across(all_of(round_cols), sum, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(cols = all_of(round_cols), names_to = "pop", values_to = "count") %>%
  group_by(lake, year) %>%
  mutate(prop = count / sum(count)) %>%
  mutate(pop = factor(substr(pop,1,2), levels=c("LG","SL","SR","WK","FG","TL","WB","WT")),
         lake = factor(lake, levels = c("CL","FL","HL","RL","CC","LL","LP","LO"))) %>% 
  select(lake, year, pop, prop)

ggplot(success, aes(x=lake, y=prop, fill=pop))+
  geom_bar(position = "stack", stat = "identity")+
  theme_bw()+
  scale_fill_manual(values = c("#eff3ff","#bdd7e7","#6baed6","#2171b5",
                               "#feedde","#fdbe85","#fd8d3c","#d94701"))+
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



