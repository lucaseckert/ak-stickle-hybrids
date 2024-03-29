#### Ancestry Inference ####

## DESCRIPTION: Inferring proportional ancestry from genotyping results from the small array

## load packages
library(tidyverse)

#### ALL GOOD SNPS ####

## read in pop snp data
popsnp <- read.csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-final-snps.csv")

## get rid of bad snps
FG_bad<-c("12")
TL_bad<-c("28","33","41","36")
WB_bad<-c("50","62","61","70","52","71")
WT_bad<-c("86","74","92","83","78","96","91","90","80","93","94")
bad_snps<-c(FG_bad,TL_bad,WB_bad,WT_bad)
popsnp<-filter(popsnp, !SNP.ID %in% bad_snps)
## 74 snps with average freq = 80

## average freq by pop
popfreq<-popsnp %>% group_by(pop) %>% 
  summarise(pop_freq=mean(freq))
popsnp<-mutate(popsnp, pop_freq = case_when(pop == "FG" ~ popfreq[[1,2]],
                                            pop == "TL" ~ popfreq[[2,2]],
                                            pop == "WB" ~ popfreq[[3,2]],
                                            pop == "WT" ~ popfreq[[4,2]]))

## read in fish snp data
fish1<-read_csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-1.csv")
fish2<-read_csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-2.csv")
fish3<-read_csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-3.csv")
fish<-bind_rows(fish1,fish2,fish3)
fish <- fish %>%
  unique()
colnames(fish) <- str_replace_all(colnames(fish), "X", "")
colnames(fish)[1] = "SAMPLE.ID"

## filter lakes
fish$lake<-factor(substr(fish$SAMPLE.ID,1,2))
lakes<-c("CC","LL","LP","LO")
fish<-filter(fish, lake %in% lakes)

## replace NCs
fish[fish == "NC"] <- "NN"

## make sure all fish snps are in population snp data 
fish_snps <- str_replace_all(colnames(fish), "X", "")
unique(popsnp$SNP.ID)
which(!fish_snps %in% unique(popsnp$SNP.ID))

## subset to columns we care about 
popsnp <- select(popsnp, SNP.ID, pop, Base_A, pop_freq)

## transpose the fish data so that each row = 1 snp, each column = 1 fish
fish = t(fish)
colnames(fish) = fish[1,]
fish = as.data.frame(fish)
fish$SAMPLE.ID = row.names(fish)
row.names(fish) = NULL
colnames(fish) = fish[1, ]
fish <- fish[-1, ]
fish = select(fish, SAMPLE.ID, everything())
colnames(fish)[1] = "SNP.ID"

## check duplicated sample IDs:
colnames(fish)[which(duplicated(colnames(fish)))]

## split each column into 2:
length(fish[1,c(2:ncol(fish))])
fishlist = as.list(fish[,c(2:ncol(fish))])

first_char = sapply(fishlist, FUN = function(x) {
  return(substring(x, 1, 1))
})

sec_char = sapply(fishlist, FUN = function(x) {
  return(substring(x, 2, 2))
})

colnames(first_char) <- paste(colnames(first_char), "_1char", sep = "")
colnames(sec_char) <- paste(colnames(sec_char), "_2char", sep = "")

first_char = as.data.frame(first_char)
sec_char = as.data.frame(sec_char)

first_char$SNP.ID = fish$SNP.ID
sec_char$SNP.ID = fish$SNP.ID

## join: 
fishsplit = full_join(first_char, sec_char)%>%
  select(SNP.ID, everything())

## join with snps:
popsnp$SNP.ID<-as.character(popsnp$SNP.ID)
mega <- left_join(popsnp, fishsplit)

## replace with 1 or 0 based on if they match, weighted by frequency
for (i in 1:(ncol(mega)-4)){
  
  data<-mega[,(4+i)]
  
  for (n in 1:length(data)){
    
    if (mega$Base_A[n]==data[n]){mega[n,(4+i)]<-1/mega$pop_freq[n]}
    if (identical(mega$Base_A[n],data[n])==FALSE) {mega[n,(4+i)]<-0}
  }
}

## sum columns for each sample
combined.mega<-mega[,1:4]
for (i in 1:length(unique(gsub("_.char","",names(mega)[5:ncol(mega)])))){

  col=unique(gsub("_.char","",names(mega)[5:ncol(mega)]))[i]
  combined.mega[,i+4]<-as.numeric(mega[,c(paste0(col,"_1char"))])+as.numeric(mega[,c(paste0(col,"_2char"))])
  names(combined.mega)[i+4]<-col
}

## exploring SNPs
# combined.mega$sum<-rowSums(combined.mega[,5:ncol(combined.mega)])
# select(combined.mega, freq, pop, sum)
# ggplot(combined.mega, aes(x=freq, y=sum, label=SNP.ID))+
#   geom_point()+
#   geom_text(hjust=-0.25)+
#   theme_bw()+
#   facet_wrap(~pop)
# filter(combined.mega, sum==0)$SNP.ID

## just TL fish
# ggplot(filter(combined.mega, pop=="WT"), aes(x=freq, y=sum, label=SNP.ID))+
#   geom_point()+
#   geom_text(hjust=-0.25)+
#   theme_bw()

## sum each pop for each sample
data=matrix(data=NA,ncol=(ncol(combined.mega)-3),nrow=length(unique(combined.mega$pop)))
colnames(data)=c("pop",names(combined.mega[,5:ncol(combined.mega)]))
for (i in 1:length(unique(combined.mega$pop))){

  pop=unique(combined.mega$pop)[i]
  data[i,]= cbind(pop,t(colSums(combined.mega[which(combined.mega$pop==pop),c(5:ncol(combined.mega))])))
}

## cleaning up dataframe
data<-as.data.frame(data)
data<-t(data)
colnames(data)<-data[1,]
data<-as.data.frame(data[-1,])
data <- data %>% mutate_if(is.character, as.numeric)
rowSums(data)
data[rowSums(data)==0,]

## weight by number of SNPs per pop
FG_weight<-nrow(popsnp)/(24-length(FG_bad))
TL_weight<-nrow(popsnp)/(24-length(TL_bad))
WB_weight<-nrow(popsnp)/(24-length(WB_bad))
WT_weight<-nrow(popsnp)/(24-length(WT_bad))
data<- data %>% mutate(FG = FG*FG_weight,
                       TL = TL*TL_weight,
                       WB = WB*WB_weight,
                       WT = WT*WT_weight)

## fixing errors
boxplot(rowSums(filter(data,!grepl("LO", rownames(data)))))
boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out
data[names(boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out),]
data[!grepl("LO", rownames(data)) & rowSums(data)<70,]<-c(NA,NA,NA,NA)
summary(data)

## proportions
data$FG_prop<-data$FG/(data$FG+data$TL+data$WB+data$WT)
data$TL_prop<-data$TL/(data$FG+data$TL+data$WB+data$WT)
data$WB_prop<-data$WB/(data$FG+data$TL+data$WB+data$WT)
data$WT_prop<-data$WT/(data$FG+data$TL+data$WB+data$WT)

## fractions based on max generations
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
data[is.na(data)] <- 0
data_final<-as.data.frame(t(apply(data[,5:8]*cats,1,sum.round)))/cats
colnames(data_final)=colnames(data[,1:4])
rowSums(data_final)
data_final[rowSums(data_final)==0,]

## adding back the raw scores
data_final<-cbind(data_final, data[,1:4])
data_final$fish<-rownames(data_final)
data_final <- data_final[, c(9, 1:4, 5:8)]
colnames(data_final)[6:9]<-c("FG_raw","TL_raw","WB_raw","WT_raw")

## save results
write.csv(data_final, file = "02_tidy-data/benthic-ancestry-allsnps.csv",
          quote = F, row.names = F)


#### 12 BEST SNPS ####

## read in pop snp data
popsnp <- read.csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-final-snps.csv")

## choose best snps
FG_snps<-c("16","22","20","17","21","2","7","23","3","6","4","19")
TL_snps<-c("25","26","27","29","31","33","34","39","40","43","45_2","47")
WB_snps<-c("66","53","54","68","69","60_2","72","57","49","51","67","56_2")
WT_snps<-c("84","82","83","85","95","76","73","77","89","88","79","81")
best_snps<-c(FG_snps,TL_snps,WB_snps,WT_snps)
popsnp<-filter(popsnp, SNP.ID %in% best_snps)
## 48 snps with average freq = 83.5

## average freq by pop
popfreq<-popsnp %>% group_by(pop) %>% 
  summarise(pop_freq=mean(freq))
popsnp<-mutate(popsnp, pop_freq = case_when(pop == "FG" ~ popfreq[[1,2]],
                                            pop == "TL" ~ popfreq[[2,2]],
                                            pop == "WB" ~ popfreq[[3,2]],
                                            pop == "WT" ~ popfreq[[4,2]]))

## read in fish snp data
fish1<-read_csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-1.csv")
fish2<-read_csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-2.csv")
fish3<-read_csv("./00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-3.csv")

fish<-bind_rows(fish1,fish2,fish3)

fish <- fish %>%
  unique()
colnames(fish) <- str_replace_all(colnames(fish), "X", "")
colnames(fish)[1] = "SAMPLE.ID"

## filter lakes
fish$lake<-factor(substr(fish$SAMPLE.ID,1,2))
lakes<-c("CC","LL","LP","LO")
fish<-filter(fish, lake %in% lakes)

## replace NCs
fish[fish == "NC"] <- "NN"

## make sure all fish snps are in population snp data 
fish_snps <- str_replace_all(colnames(fish), "X", "")
unique(popsnp$SNP.ID)
which(!fish_snps %in% unique(popsnp$SNP.ID))

## subset to columns we care about 
popsnp <- select(popsnp, SNP.ID, pop, Base_A, pop_freq)

## transpose the fish data so that each row = 1 snp, each column = 1 fish
fish = t(fish)
colnames(fish) = fish[1,]
fish = as.data.frame(fish)
fish$SAMPLE.ID = row.names(fish)
row.names(fish) = NULL
colnames(fish) = fish[1, ]
fish <- fish[-1, ]
fish = select(fish, SAMPLE.ID, everything())
colnames(fish)[1] = "SNP.ID"

## check duplicated sample IDs:
colnames(fish)[which(duplicated(colnames(fish)))]

## split each column into 2:
length(fish[1,c(2:ncol(fish))])
fishlist = as.list(fish[,c(2:ncol(fish))])

first_char = sapply(fishlist, FUN = function(x) {
  return(substring(x, 1, 1))
})

sec_char = sapply(fishlist, FUN = function(x) {
  return(substring(x, 2, 2))
})

colnames(first_char) <- paste(colnames(first_char), "_1char", sep = "")
colnames(sec_char) <- paste(colnames(sec_char), "_2char", sep = "")

first_char = as.data.frame(first_char)
sec_char = as.data.frame(sec_char)

first_char$SNP.ID = fish$SNP.ID
sec_char$SNP.ID = fish$SNP.ID

## join: 
fishsplit = full_join(first_char, sec_char)%>%
  select(SNP.ID, everything())

## join with snps:
popsnp$SNP.ID<-as.character(popsnp$SNP.ID)
mega <- left_join(popsnp, fishsplit)

## replace with 1 or 0 based on if they match, weighted by frequency
for (i in 1:(ncol(mega)-4)){
  
  data<-mega[,(4+i)]
  
  for (n in 1:length(data)){
    
    if (mega$Base_A[n]==data[n]){mega[n,(4+i)]<-1/mega$pop_freq[n]}
    if (identical(mega$Base_A[n],data[n])==FALSE) {mega[n,(4+i)]<-0}
  }
}

## sum columns for each sample
combined.mega<-mega[,1:4]
for (i in 1:length(unique(gsub("_.char","",names(mega)[5:ncol(mega)])))){
  
  col=unique(gsub("_.char","",names(mega)[5:ncol(mega)]))[i]
  combined.mega[,i+4]<-as.numeric(mega[,c(paste0(col,"_1char"))])+as.numeric(mega[,c(paste0(col,"_2char"))])
  names(combined.mega)[i+4]<-col
}

## exploring SNPs
# combined.mega$sum<-rowSums(combined.mega[,5:ncol(combined.mega)])
# select(combined.mega, freq, pop, sum)
# ggplot(combined.mega, aes(x=freq, y=sum, label=SNP.ID))+
#   geom_point()+
#   geom_text(hjust=-0.25)+
#   theme_bw()+
#   facet_wrap(~pop)

## sum each pop for each sample
data=matrix(data=NA,ncol=(ncol(combined.mega)-3),nrow=length(unique(combined.mega$pop)))
colnames(data)=c("pop",names(combined.mega[,5:ncol(combined.mega)]))
for (i in 1:length(unique(combined.mega$pop))){
  
  pop=unique(combined.mega$pop)[i]
  data[i,]= cbind(pop,t(colSums(combined.mega[which(combined.mega$pop==pop),c(5:ncol(combined.mega))])))
}

## cleaning up dataframe
data<-as.data.frame(data)
data<-t(data)
colnames(data)<-data[1,]
data<-as.data.frame(data[-1,])
data <- data %>% mutate_if(is.character, as.numeric)

## fixing errors
boxplot(rowSums(filter(data,!grepl("LO", rownames(data)))))
boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out
data[names(boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out),]

data[!grepl("LO", rownames(data)) & rowSums(data)<10,]<-c(NA,NA,NA,NA)
summary(data)

## proportions
data$FG_prop<-data$FG/(data$FG+data$TL+data$WB+data$WT)
data$TL_prop<-data$TL/(data$FG+data$TL+data$WB+data$WT)
data$WB_prop<-data$WB/(data$FG+data$TL+data$WB+data$WT)
data$WT_prop<-data$WT/(data$FG+data$TL+data$WB+data$WT)

## fractions based on max generations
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
data[is.na(data)] <- 0
data_final<-as.data.frame(t(apply(data[,5:8]*cats,1,sum.round)))/cats
colnames(data_final)=colnames(data[,1:4])
rowSums(data_final)
data_final[rowSums(data_final)==0,]

## adding back the raw scores
data_final<-cbind(data_final, data[,1:4])
data_final$fish<-rownames(data_final)
data_final <- data_final[, c(9, 1:4, 5:8)]
colnames(data_final)[6:9]<-c("FG_raw","TL_raw","WB_raw","WT_raw")

## save results
write.csv(data_final, file = "02_tidy-data/benthic-ancestry-bestsnps.csv",
          quote = F, row.names = F)
