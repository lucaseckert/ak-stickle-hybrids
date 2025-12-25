#### DIVERGENCE TESTS ####

## packages
library(tidyverse)
library(lme4)
library(lmerTest)

## freq data
freq_data<-read.csv("02_tidy-data/assortment/freq-data.csv") %>% 
  mutate(type=factor(if_else(pure==T,"pure","admixed")))

## fst
fst<-read.csv("02_tidy-data/other-data/ak-fst.csv") %>% 
  select(first,second,fst) %>% 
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
  select(genotype,fst,morph)

## merging with freq data
data<-freq_data %>% 
  left_join(div_data, by="genotype") %>% 
  mutate(fst=if_else(is.na(fst),0,fst),
         morph=if_else(is.na(morph),0,morph))

## plotting
ggplot(filter(data, type=="admixed"), aes(x=fst, y=o_e))+
  geom_point()+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey", linewidth=0.75)+
  labs(x="Fst", y="Obs - Exp")+
  theme_bw()+
  facet_wrap(~lake, scales="free_x")

ggplot(filter(data, type=="admixed"), aes(x=morph, y=o_e))+
  geom_point()+
  geom_smooth(method="lm", se=F, linetype="dashed",color="grey", linewidth=0.75)+
  labs(x="Morph", y="Obs - Exp")+
  theme_bw()+
  facet_wrap(~lake, scales="free_x")

## model
fst_mod <- lmer(o_e~scale(fst)+(1|lake), data=filter(data, type=="admixed", lake %in% c("RL","GL","FL","LP")))
summary(fst_mod)

morph_mod <- lmer(o_e~scale(morph)+(1|lake), data=filter(data, type=="admixed", lake %in% c("RL","GL","FL","LP")))
summary(morph_mod)

lm(o_e~scale(morph), data=filter(data, type=="admixed", lake=="FL")) %>% summary()

