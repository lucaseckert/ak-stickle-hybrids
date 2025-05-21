#### Mortality Analysis ####

## Description: exploring patterns in pre-transplant mortalities
## Author: Lucas Eckert (lucas.eckert@mail.mcgill.ca)

## packages 
library(tidyverse)

## data
data19<-filter(ancestry_data,year=="19")

## mortalities
mortalities<-data19 %>% rowwise() %>% mutate(source = str_remove(score_cols[which.max(c_across(all_of(score_cols)))], "_score")) %>%
  ungroup() %>% select(fish_id,lake,source) %>% mutate(fish_id=substr(fish_id,1,8)) %>% unique() %>% 
  group_by(lake,source) %>% summarise(fish=n()) %>% 
  mutate(source = factor(source, levels=c("LG","SL","SR","WK","FG","TL","WB","WT")),
         lake = factor(lake, levels = c("CL","FL","HL","RL","CC","LL","LP","LO")))
mortalities$fish[is.na(mortalities$fish)]<-0

## plotting 
ggplot(mortalities, aes(x=lake,y=fish,fill=source))+
  geom_bar(stat = "identity")+
  theme_bw()+
  scale_fill_manual(values = c("#eff3ff","#bdd7e7","#6baed6","#2171b5",
                               "#feedde","#fdbe85","#fd8d3c","#d94701"))+
  labs(x="Lake",y="Dead",fill="Source")+
  theme(panel.grid.minor = element_blank(),
        axis.title = element_text(size = 22),
        axis.text = element_text(size=18),
        legend.text = element_text(size=18),
        legend.title = element_text(size = 22))

## stocking data
stocking<-read.csv("./02_tidy-data/other-data/stocking.csv") %>% pivot_longer(cols = FG:WK) %>% 
  select(lake=recipient_lake,source=name,stocked=value) %>% 
  filter(stocked>0)

## mortality rates
mort_df<-mortalities %>% rename(dead=fish) %>% full_join(stocking)
mort_df$dead[is.na(mort_df$dead)]<-0
mort_df<-mort_df %>% mutate(mort_rate=dead/stocked)
mort_means<-mort_df %>% group_by(source) %>% summarize(dead=sum(dead),stocked=sum(stocked)) %>% 
  mutate(overall_rate=dead/stocked)
mort_df<-left_join(mort_df,select(mort_means,source,overall_rate)) %>% 
  mutate(source = factor(source, levels=c("LG","SL","SR","WK","FG","TL","WB","WT")),
         lake = factor(lake, levels = c("CL","FL","HL","RL","CC","LL","LP","LO")))

## plotting
mean_rate<-sum(mort_df$dead)/sum(mort_df$stocked)
ggplot(mort_df)+
  geom_hline(yintercept = mean_rate,color="grey",linetype="dashed", linewidth=1)+
  geom_point(aes(x=source,y=mort_rate,size=dead,fill=source),shape=21, color="grey")+
  scale_fill_manual(values = c("#eff3ff","#bdd7e7","#6baed6","#2171b5",
                               "#feedde","#fdbe85","#fd8d3c","#d94701"))+
  scale_size_continuous(range = c(2,10))+
  geom_point(aes(x=source,y=overall_rate),color="black",size=8,shape=23,fill="grey")+
  labs(x="Source",y="Mortality Rate")+
  theme_bw()+
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.title = element_text(size = 22),
        axis.text = element_text(size=18))

ggplot(mort_df, aes(x=stocked,y=mort_rate,color=source))+
  geom_point(size=5)+
  geom_smooth(method="lm",se=F)+
  scale_color_manual(values = c("#eff3ff","#bdd7e7","#6baed6","#2171b5",
                                "#feedde","#fdbe85","#fd8d3c","#d94701"))

## transplant schedule
transplant<-read.csv("./02_tidy-data/other-data/transplants.csv") %>% 
  mutate(LO=LO_B+LO_L) %>% select(-c(LO_B,LO_L)) %>% as_tibble() %>% 
  mutate(collection_date=dmy(collection_date),
         processing_date=dmy(processing_date),
         transplant_date=dmy(transplant_date)) %>% 
  mutate(processing_time=as.numeric(transplant_date-collection_date),
         collection_day=as.numeric(collection_date-dmy("30-05-2019")),
         transplant_day=as.numeric(transplant_date-dmy("30-05-2019")))

## mean collection date and processing time for each lake x source
transplant_df<-transplant %>%
  pivot_longer(cols = GL:LO, names_to = "lake", values_to = "value") %>%
  filter(value > 0, !is.na(collection_date)) %>%
  group_by(source, lake) %>%
  summarise(
    avg_collection_date = mean(collection_day, na.rm = TRUE),
    avg_transplant_date = mean(transplant_day, na.rm = TRUE),
    avg_processing_time = mean(processing_time, na.rm = TRUE),
    .groups = "drop")
mort_df<-left_join(mort_df,transplant_df)

## modelling mortality rates
lm(log10(mort_rate+0.01)~source+log10(avg_collection_date)+avg_processing_time,
   data=mort_df) %>% summary()
