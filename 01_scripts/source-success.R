## SOURCE SUCCESS ## 

## packages
library(tidyverse)

## loading data
data<-read_csv("./02_tidy-data/final-ancestry-bestsnps.csv")
data$lake<-factor(data$lake)

## grouping by pop and computing proportional success
popData<- as.data.frame(data %>% group_by(lake) %>% 
                          summarise(FG_total=sum(FG_prop, na.rm = T),
                                    TL_total=sum(TL_prop, na.rm = T),
                                    WB_total=sum(WB_prop, na.rm = T),
                                    WT_total=sum(WT_prop, na.rm = T),
                                    LG_total=sum(LG_prop, na.rm = T),
                                    SL_total=sum(SL_prop, na.rm = T),
                                    SR_total=sum(SR_prop, na.rm = T),
                                    WK_total=sum(WK_prop, na.rm = T),)) %>%
  mutate(FG_prop=(FG_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         TL_prop=(TL_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         WB_prop=(WB_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         WT_prop=(WT_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         LG_prop=(LG_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         SL_prop=(SL_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         SR_prop=(SR_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),
         WK_prop=(WK_total/(FG_total+TL_total+WB_total+WT_total+LG_total+SL_total+SR_total+WK_total)),) %>% 
  gather(source,prop,FG_prop:WK_prop) %>% 
  mutate(source=as.factor(substr(source,1,2)))

## ordering levels
popData$source<-factor(popData$source, levels = c("LG","SL","SR","WK","FG","TL","WB","WT"))
popData$lake<-factor(popData$lake, levels = c("CL","FL","HL","RL","CC","LL","LP","LO"))

## plotting success
ggplot(popData, aes(x=lake, y=prop, fill=source))+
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
        axis.text.y = element_text(size=18))

## alternative colour scheme
ggplot(popData, aes(x=lake, y=prop, fill=source))+
  geom_bar(position = "stack", stat = "identity")+
  theme_bw()+
  scale_fill_manual(values = c("#c1cad0","#8697a3","#4d6778","#0f3b50",
                               "#d1cebe","#a39f81","#777248","#4b4910"))+
  xlab("")+
  ylab("Proportional Contribution")+
  guides(fill=guide_legend(title="Source Population:"))+
  theme(legend.position = "top", 
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 24),
        axis.text.x = element_text(size = 24),
        legend.text = element_text(size = 24),
        legend.title = element_text(size = 24),
        axis.text.y = element_text(size=18))


## need to make this a change in proportion usign the stocking data

## individual level plots
LO <- data %>% filter(lake=="LO") %>% 
  select(fish, FG_round, TL_round, WB_round, WT_round, LG_round, SL_round, SR_round, WK_round) %>% 
  mutate(type=factor(case_when(FG_round == 1 ~ "pure",
                               TL_round == 1 ~ "pure",
                               WB_round == 1 ~ "pure",
                               WT_round == 1 ~ "pure",
                               LG_round == 1 ~ "pure",
                               SL_round == 1 ~ "pure",
                               SR_round == 1 ~ "pure",
                               WK_round == 1 ~ "pure",
                               FG_round == 0.25 ~ "F2",
                               TL_round == 0.25 ~ "F2",
                               WB_round == 0.25 ~ "F2",
                               WT_round == 0.25 ~ "F2",
                               LG_round == 0.25 ~ "F2",
                               SL_round == 0.25 ~ "F2",
                               SR_round == 0.25 ~ "F2",
                               WK_round == 0.25 ~ "F2",
                               FG_round == 0.5 & TL_round != 0.25 & WB_round != 0.25 & WT_round != 0.25 & LG_round != 0.25 & SL_round != 0.25 & SR_round != 0.25 & WK_round != 0.25  ~ "F1",
                               TL_round == 0.5 & FG_round != 0.25 & WB_round != 0.25 & WT_round != 0.25 & LG_round != 0.25 & SL_round != 0.25 & SR_round != 0.25 & WK_round != 0.25  ~ "F1",
                               WB_round == 0.5 & TL_round != 0.25 & FG_round != 0.25 & WT_round != 0.25 & LG_round != 0.25 & SL_round != 0.25 & SR_round != 0.25 & WK_round != 0.25  ~ "F1",
                               WT_round == 0.5 & TL_round != 0.25 & WB_round != 0.25 & FG_round != 0.25 & LG_round != 0.25 & SL_round != 0.25 & SR_round != 0.25 & WK_round != 0.25  ~ "F1",
                               LG_round == 0.5 & TL_round != 0.25 & WB_round != 0.25 & WT_round != 0.25 & FG_round != 0.25 & SL_round != 0.25 & SR_round != 0.25 & WK_round != 0.25  ~ "F1",
                               SL_round == 0.5 & TL_round != 0.25 & WB_round != 0.25 & WT_round != 0.25 & LG_round != 0.25 & FG_round != 0.25 & SR_round != 0.25 & WK_round != 0.25  ~ "F1",
                               SR_round == 0.5 & TL_round != 0.25 & WB_round != 0.25 & WT_round != 0.25 & LG_round != 0.25 & SL_round != 0.25 & FG_round != 0.25 & WK_round != 0.25  ~ "F1",
                               WK_round == 0.5 & TL_round != 0.25 & WB_round != 0.25 & WT_round != 0.25 & LG_round != 0.25 & SL_round != 0.25 & SR_round != 0.25 & FG_round != 0.25  ~ "F1")))

indLO<- LO %>% gather(source, prop, FG_round:WK_round) %>%
  mutate(source=substr(source,1,2), fish=as.factor(fish)) 
indLO$source<-factor(indLO$source, levels = c("LG","SL","SR","WK","FG","TL","WB","WT"))

orderLO<- LO %>% rowwise() %>%
  mutate(zeros = sum(c_across(FG_round:WK_round) == 0)) %>%
  as.data.frame()
orderLO$type<-factor(orderLO$type, levels = c("pure","F1","F2"))
orderLO <- arrange(orderLO, type, desc(zeros),desc(FG_round),desc(TL_round),desc(WB_round),desc(WT_round),desc(LG_round),desc(SR_round), desc(SL_round),desc(WK_round))
LOorder<-c(orderLO$fish)


ggplot(indLO, aes(x=factor(fish, levels = LOorder), y=prop, fill=source))+
  geom_bar(position = "fill", stat = "identity")+
  theme_void()+
  scale_fill_manual(values = c("#eff3ff","#bdd7e7","#6baed6","#2171b5","#feedde","#fdbe85","#fd8d3c","#d94701"))+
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







