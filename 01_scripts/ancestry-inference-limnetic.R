#### Ancestry Inference ####

## DESCRIPTION: Inferring proportional ancestry from genotyping results from the small array

## load packages
library(tidyverse)

#### ALL GOOD SNPS ####

## read in pop snp data
popsnp <- read.csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-final-snps.csv")

## get rid of bad SNPs
LG_bad<-c("116","99","97","104")
SL_bad<-c("126","130","143","136","144","127","142")
SR_bad<-c()
WK_bad<-c("171")
bad_snps<-c(LG_bad,SL_bad,SR_bad,WK_bad)
popsnp<-filter(popsnp, !SNP.ID %in% bad_snps)
## 84 snps with average freq = 83

## average freq by pop
popfreq<-popsnp %>% group_by(pop) %>% 
  summarise(pop_freq=mean(freq))
popsnp<-mutate(popsnp, pop_freq = case_when(pop == "LG" ~ popfreq[[1,2]],
                                            pop == "SL" ~ popfreq[[2,2]],
                                            pop == "SR" ~ popfreq[[3,2]],
                                            pop == "WK" ~ popfreq[[4,2]]))

## read in fish snp data
fish1<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-1.csv")
fish2<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-2.csv")
fish3<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-3.csv")
fish4<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-4.csv")
fish5<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-5.csv")
fish6<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-6.csv")

fish<-bind_rows(fish1,fish2,fish3,fish4,fish5,fish6)

fish <- fish %>%
  unique()
colnames(fish) <- str_replace_all(colnames(fish), "X", "")
colnames(fish)[1] = "SAMPLE.ID"

## filter lakes
fish$lake<-factor(substr(fish$SAMPLE.ID,1,2))
lakes<-c("CL","FL","HL","RL","LO")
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
# select(combined.mega, SNP.ID,freq, pop, sum)[order(combined.mega$sum),]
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
rowSums(data)
data[rowSums(data)==0,]

## weight by number of SNPs per pop
LG_weight<-nrow(popsnp)/(24-length(LG_bad))
SL_weight<-nrow(popsnp)/(24-length(SL_bad))
SR_weight<-nrow(popsnp)/(24-length(SR_bad))
WK_weight<-nrow(popsnp)/(24-length(WK_bad))
data<- data %>% mutate(LG = LG*LG_weight,
                       SL = SL*SL_weight,
                       SR = SR*SR_weight,
                       WK = WK*WK_weight)

## fixing errors
boxplot(rowSums(filter(data,!grepl("LO", rownames(data)))))
boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out
data[names(boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out),]
data[!grepl("LO", rownames(data)) & rowSums(data)<70,]<-c(NA,NA,NA,NA)
summary(data)

## proportions
data$LG_prop<-data$LG/(data$LG+data$SL+data$SR+data$WK)
data$SL_prop<-data$SL/(data$LG+data$SL+data$SR+data$WK)
data$SR_prop<-data$SR/(data$LG+data$SL+data$SR+data$WK)
data$WK_prop<-data$WK/(data$LG+data$SL+data$SR+data$WK)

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
colnames(data_final)[6:9]<-c("LG_raw","SL_raw","SR_raw","WK_raw")

## save results
write.csv(data_final, file = "02_tidy-data/limnetic-ancestry-allsnps.csv",
          quote = F, row.names = F)

#### 12 BEST SNPS ####

## read in pop snp data
popsnp <- read.csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-final-snps.csv")

## choose best SNPs
LG_snps<-c("110","102","111","100","98","103","108","113","107","101","105","106")
SL_snps<-c("131","135","122","123","125","128","129","124","140","134_2","137","132_2")
SR_snps<-c("145","146","154","167","166_2","149","157","159","164","151","152","150")
WK_snps<-c("190","172","174","187","178","175","169","188","176","177","184","173")
best_snps<-c(LG_snps,SL_snps,SR_snps,WK_snps)
popsnp<-filter(popsnp, SNP.ID%in%best_snps)
## 48 snps with average freq = 88

## average freq by pop
popfreq<-popsnp %>% group_by(pop) %>% 
  summarise(pop_freq=mean(freq))
popsnp<-mutate(popsnp, pop_freq = case_when(pop == "LG" ~ popfreq[[1,2]],
                                            pop == "SL" ~ popfreq[[2,2]],
                                            pop == "SR" ~ popfreq[[3,2]],
                                            pop == "WK" ~ popfreq[[4,2]]))

## read in fish snp data
fish1<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-1.csv")
fish2<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-2.csv")
fish3<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-3.csv")
fish4<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-4.csv")
fish5<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-5.csv")
fish6<-read_csv("./00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-6.csv")

fish<-bind_rows(fish1,fish2,fish3,fish4,fish5,fish6)

fish <- fish %>%
  unique()
colnames(fish) <- str_replace_all(colnames(fish), "X", "")
colnames(fish)[1] = "SAMPLE.ID"

## filter lakes
fish$lake<-factor(substr(fish$SAMPLE.ID,1,2))
lakes<-c("CL","FL","HL","RL","LO")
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
# select(combined.mega, SNP.ID,freq, pop, sum)[order(combined.mega$sum),]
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
rowSums(data)
data[rowSums(data)==0,]

## fixing errors
boxplot(rowSums(filter(data,!grepl("LO", rownames(data)))))
boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out
data[names(boxplot.stats(rowSums(filter(data,!grepl("LO", rownames(data)))))$out),]

data[!grepl("LO", rownames(data)) & rowSums(data)<10,]<-c(NA,NA,NA,NA)
summary(data)

## proportions
data$LG_prop<-data$LG/(data$LG+data$SL+data$SR+data$WK)
data$SL_prop<-data$SL/(data$LG+data$SL+data$SR+data$WK)
data$SR_prop<-data$SR/(data$LG+data$SL+data$SR+data$WK)
data$WK_prop<-data$WK/(data$LG+data$SL+data$SR+data$WK)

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
colnames(data_final)[6:9]<-c("LG_raw","SL_raw","SR_raw","WK_raw")

## save results
write.csv(data_final, file = "02_tidy-data/limnetic-ancestry-bestsnps.csv",
          quote = F, row.names = F)
