## SOURCE SUCCESS ## 

## packages
library(tidyverse)

## loading data
data<-read_csv("../02_tidy-data/final-ancestry.csv")[,-1]
data$lake<-factor(data$lake)

## grouping by pop and computing proportional success
popData<- as.data.frame(data %>% group_by(lake) %>% 
                          summarise(FG_total=sum(FG_round, na.rm = T),
                                    TL_total=sum(TL_round, na.rm = T),
                                    WB_total=sum(WB_round, na.rm = T),
                                    WT_total=sum(WT_round, na.rm = T),
                                    LG_total=sum(LG_round, na.rm = T),
                                    SL_total=sum(SL_round, na.rm = T),
                                    SR_total=sum(SR_round, na.rm = T),
                                    WK_total=sum(WK_round, na.rm = T),)) %>%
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

