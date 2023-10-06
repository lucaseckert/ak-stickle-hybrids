## morphology + ancestry ## 

## packages
library(tidyverse)

## loading data
ancestry<-read_csv("./02_tidy-data/final-ancestry.csv")[,-1]
morphology<-read_csv("./02_tidy-data/linear-measurements-2021.csv")

## combining
data<-full_join(morphology,ancestry, by=c("fish","lake"))
data$lake<-factor(data$lake)

## adjusting
data$adj.body.depth<-data$body.depth/data$st.length
data$adj.eye.diameter<-data$eye.diameter/data$st.length
data$adj.head.length<-data$head.length/data$st.length
data$adj.snout.length<-data$snout.length/data$st.length
data$adj.cp.depth<-data$cp.depth/data$st.length

data %>% select(lake,st.length,adj.body.depth,adj.cp.depth,adj.eye.diameter,adj.head.length,adj.snout.length) %>% 
  ggpairs(aes(color=lake, alpha=0.25))

## plotting hybrid morphology
cl<-data %>% filter(lake == "CL") %>% 
  filter(SL_round == 0, WK_round==0)
summary(cl)

ggplot(cl, aes(factor(LG_round), adj.body.depth))+
  geom_boxplot()+
  theme_bw()

ggplot(cl, aes(factor(LG_round), adj.eye.diameter))+
  geom_boxplot()+
  theme_bw()

ggplot(cl, aes(factor(LG_round), adj.head.length))+
  geom_boxplot()+
  theme_bw()

ggplot(cl, aes(factor(LG_round), adj.snout.length))+
  geom_boxplot()+
  theme_bw()

ggplot(cl, aes(factor(LG_round), adj.cp.depth))+
  geom_boxplot()+
  theme_bw()

lp<-data %>% filter(lake == "LP") %>% 
  filter(FG_round == 0, TL_round==0)
summary(lp)

ggplot(lp, aes(factor(WB_round), adj.body.depth))+
  geom_boxplot()+
  theme_bw()

ggplot(lp, aes(WB_round, adj.body.depth))+
  geom_point()+
  geom_smooth(method = "lm")+
  theme_bw()

ggplot(lp, aes(factor(WB_round), adj.eye.diameter))+
  geom_boxplot()+
  theme_bw()

ggplot(lp, aes(factor(WB_round), adj.head.length))+
  geom_boxplot()+
  theme_bw()

ggplot(lp, aes(factor(WB_round), adj.snout.length))+
  geom_boxplot()+
  theme_bw()

ggplot(lp, aes(factor(WB_round), adj.cp.depth))+
  geom_boxplot()+
  theme_bw()

ggplot(lp, aes(WB_round, adj.cp.depth))+
  geom_point()+
  geom_smooth(method = "lm")+
  theme_bw()

## exploring loon
loon <- data %>% filter(lake=="LO") %>% 
  mutate(benthic_prop = FG_round+TL_round+WB_round+WT_round)

ggplot(loon, aes(benthic_prop, adj.body.depth))+
  geom_point()+
  geom_smooth(method = "lm")+
  theme_bw()

ggplot(loon, aes(benthic_prop, adj.cp.depth))+
  geom_point()+
  geom_smooth(method = "lm")+
  theme_bw()

## plotting individuals
ind<- loon %>% select(fish, lake, FG_round, TL_round, WB_round, WT_round, LG_round, SL_round, SR_round, WK_round)
ind<- ind %>% gather(source, prop, FG_round:WK_round) %>%
  mutate(source=substr(source,1,2), fish=as.factor(fish))

ind$source<-factor(ind$source, levels = c("FG","TL","WB","WT","LG","SL","SR","WK"))

ggplot(ind, aes(x=factor(fish), y=prop, fill=source))+
  geom_bar(position = "fill", stat = "identity")+
  theme_void()+
  scale_fill_manual(values = c("#feedde","#fdbe85","#fd8d3c","#d94701",
                               "#eff3ff","#bdd7e7","#6baed6","#2171b5"))+
  xlab("")+
  ylab("Proportion")+
  ggtitle("Loon Lake")+
  guides(fill=guide_legend(title=""))+
  theme(legend.position = "left",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        plot.title = element_text(size = 28, hjust = 0.5, color = "darkorange2"))







  