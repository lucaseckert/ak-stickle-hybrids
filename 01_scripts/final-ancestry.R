## COMBINING ANCESTRY DATA ##

## packages
library(tidyverse)

## loading benthic data
benthic_all<-read.csv("./02_tidy-data/benthic-ancestry-allsnps.csv") %>% 
  mutate(lake=factor(substr(fish,1,2)))

benthic_best<-read.csv("./02_tidy-data/benthic-ancestry-bestsnps.csv") %>% 
  mutate(lake=factor(substr(fish,1,2)))

comp<-benthic_all[,6:9] == benthic_best[,6:9]
((nrow(comp)*ncol(comp))-sum(comp))/2

## loading limnetic data
limnetic_all<-read.csv("./02_tidy-data/limnetic-ancestry-allsnps.csv") %>% 
  mutate(lake=factor(substr(fish,1,2)))

limnetic_best<-read.csv("./02_tidy-data/limnetic-ancestry-bestsnps.csv") %>% 
  mutate(lake=factor(substr(fish,1,2)))

comp<-limnetic_all[,6:9] == limnetic_best[,6:9]
((nrow(comp)*ncol(comp))-sum(comp))/2

## combining data
lakes<-c("CC","CL","LL","LP","RL","HL","FL")
data_all<-full_join(benthic_all,limnetic_all, by=c("fish","lake")) %>% 
  filter(lake %in% lakes) %>% 
  select(fish, lake, FG,TL,WB,WT,LG,SL,SR,WK)
summary(data_all)
data_all[rowSums(data_all[,3:10], na.rm = T) == 0,3:10]<-c(rep(NA,8))

data_best<-full_join(benthic_best,limnetic_best, by=c("fish","lake")) %>% 
  filter(lake %in% lakes) %>% 
  select(fish, lake, FG,TL,WB,WT,LG,SL,SR,WK)
summary(data_best)
data_best[rowSums(data_best[,3:10], na.rm = T) == 0,3:10]<-c(rep(NA,8))

## fixing loon
loonB_all<- benthic_all %>% filter(lake == "LO")
loonL_all<- limnetic_all %>% filter(lake == "LO")
loon_all<- full_join(loonB_all,loonL_all, by=c("fish","lake")) %>% 
  select(fish,lake,FG_prop,TL_prop,WB_prop,WT_prop,LG_prop,SL_prop,SR_prop,WK_prop) %>% 
  mutate(FG = FG_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         TL = TL_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         WB = WB_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         WT = WT_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         LG = LG_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         SL = SL_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         SR = SR_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         WK = WK_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),) %>% 
  select(fish,lake,FG,TL,WB,WT,LG,SL,SR,WK)

loonB_best<- benthic_best %>% filter(lake == "LO")
loonL_best<- limnetic_best %>% filter(lake == "LO")
loon_best<- full_join(loonB_best,loonL_best, by=c("fish","lake")) %>% 
  select(fish,lake,FG_prop,TL_prop,WB_prop,WT_prop,LG_prop,SL_prop,SR_prop,WK_prop) %>% 
  mutate(FG = FG_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         TL = TL_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         WB = WB_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         WT = WT_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         LG = LG_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         SL = SL_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         SR = SR_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),
         WK = WK_prop/(FG_prop+TL_prop+WB_prop+WT_prop+LG_prop+SL_prop+SR_prop+WK_prop),) %>% 
  select(fish,lake,FG,TL,WB,WT,LG,SL,SR,WK)

## rounding loon
maxGen<-2
cats<-2^maxGen

## function for rounding while preserving the sum of the rows
sum.round <- function(x, digits = 0) {
  x<-as.numeric(x)
  up <- 10 ^ digits
  x <- x * up
  y <- floor(x)
  indices <- tail(order(x-y), round(sum(x)) - sum(y))
  y[indices] <- y[indices] + 1
  y / up
}

## rounding the proportions and checking sums
loon_all[is.na(loon_all)] <- 0
loon_all_final<-as.data.frame(t(apply(loon_all[,3:10]*cats,1,sum.round)))/cats
colnames(loon_all_final)=colnames(loon_all[,3:10])
rowSums(loon_all_final)
loon_all_final[rowSums(loon_all_final)==0,]

loon_best[is.na(loon_best)] <- 0
loon_best_final<-as.data.frame(t(apply(loon_best[,3:10]*cats,1,sum.round)))/cats
colnames(loon_best_final)=colnames(loon_best[,3:10])
rowSums(loon_best_final)
loon_best_final[rowSums(loon_best_final)==0,]

## fixing loon
loon_all_final$fish<-loon_all$fish
loon_all_final$lake<-factor("LO")
loon_all_final<-select(loon_all_final,fish,lake,FG,TL,WB,WT,LG,SL,SR,WK)

loon_best_final$fish<-loon_best$fish
loon_best_final$lake<-factor("LO")
loon_best_final<-select(loon_best_final,fish,lake,FG,TL,WB,WT,LG,SL,SR,WK)

## adding loon back
data_all <- bind_rows(data_all,loon_all_final)
summary(data_all)

data_best <- bind_rows(data_best,loon_best_final)
summary(data_best)

## checking zero sums
data_all[rowSums(data_all[,3:10], na.rm = T)==0,]

data_best[rowSums(data_best[,3:10], na.rm = T)==0,]

## writing csv
write.csv(data_all, file = "./02_tidy-data/final-ancestry-allsnps.csv",
          quote = F, row.names = F)

write.csv(data_best, file = "./02_tidy-data/final-ancestry-bestsnps.csv",
          quote = F, row.names = F)
