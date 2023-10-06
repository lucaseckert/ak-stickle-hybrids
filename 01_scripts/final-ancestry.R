## COMBINING ANCESTRY DATA ##

## packages
library(tidyverse)
library(GGally)

## loading benthic data
benthic<-read_csv("../02_tidy-data/benthic-ancestry.csv")
colnames(benthic)[1] <- "fish"
benthic<-benthic %>% mutate(lake=factor(substr(fish,1,2)))

## loading limnetic data
limnetic<-read_csv("../02_tidy-data/limnetic-ancestry.csv")
colnames(limnetic)[1] <- "fish"
limnetic<-limnetic %>% mutate(lake=factor(substr(fish,1,2)))

## combining data
lakes<-c("CC","CL","LL","LP","RL","HL","FL")
data<-full_join(benthic,limnetic, by=c("fish","lake")) %>% 
  filter(lake %in% lakes) %>% 
  select(fish, lake, FG_round,TL_round,WB_round,WT_round,LG_round,SL_round,SR_round,WK_round)
summary(data)

## fixing loon
loonB<- benthic %>% filter(lake == "LO")
loonL<- limnetic %>% filter(lake == "LO")
loon<- full_join(loonB,loonL, by=c("fish","lake"))

## props for loon
loon$LG_prop<-loon$LG_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$SL_prop<-loon$SL_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$SR_prop<-loon$SR_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$WK_prop<-loon$WK_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$FG_prop<-loon$FG_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$TL_prop<-loon$TL_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$WB_prop<-loon$WB_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)
loon$WT_prop<-loon$WT_cor/(loon$LG_cor+loon$SL_cor+loon$SR_cor+loon$WK_cor+loon$FG_cor+loon$TL_cor+loon$WB_cor+loon$WT_cor)

## rounding loon
maxGen<-2
cats<-2^maxGen
loon$LG_round<-round(loon$LG_prop*cats)/cats
loon$SL_round<-round(loon$SL_prop*cats)/cats
loon$SR_round<-round(loon$SR_prop*cats)/cats
loon$WK_round<-round(loon$WK_prop*cats)/cats
loon$FG_round<-round(loon$FG_prop*cats)/cats
loon$TL_round<-round(loon$TL_prop*cats)/cats
loon$WB_round<-round(loon$WB_prop*cats)/cats
loon$WT_round<-round(loon$WT_prop*cats)/cats

## adding loon back
loon <- select(loon, fish, lake, FG_round,TL_round,WB_round,WT_round,LG_round,SL_round,SR_round,WK_round)
data <- bind_rows(data,loon)
summary(data)

## writing csv
write.csv(data, file = "../02_tidy-data/final-ancestry.csv", quote = F)


