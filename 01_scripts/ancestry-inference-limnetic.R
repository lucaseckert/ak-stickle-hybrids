#### Ancestry Inference ####

## DESCRIPTION: Inferring proportional ancestry from genotyping results from the small array
## AUTHORS: Lucas Eckert w/ help from Nikki + Isaac 

#set wd
getwd()

## load packages
library(tidyverse)

## read in pop snp data
popsnp <- read.csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-final-snps.csv")

## get rid of bad SNPs
badsnps<-c("104","116","126","142")
popsnp <-filter(popsnp, !SNP.ID%in%badsnps)

## read in fish snp data
fish1<-read_csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-1.csv")
fish2<-read_csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-2.csv")
fish3<-read_csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-3.csv")
fish4<-read_csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-4.csv")
fish5<-read_csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-5.csv")
fish6<-read_csv("../00_raw-data/02_snp-array-data/01_limnetic-array/limnetic-data/limnetic-data-6.csv")

fish<-bind_rows(fish1,fish2,fish3,fish4,fish5,fish6)

fish <- fish %>%
  unique()
colnames(fish) <- str_replace_all(colnames(fish), "X", "")
colnames(fish)[1] = "SAMPLE.ID"

## replace NCs
fish[fish == "NC"] <- "NN"

## get rid of bad SNPs
fish <- fish %>% select(-any_of(badsnps))

## make sure all fish snps are in population snp data 
fish_snps <- str_replace_all(colnames(fish), "X", "")
unique(popsnp$SNP.ID)
which(!fish_snps %in% unique(popsnp$SNP.ID))

## subset to columns we care about 
popsnp <- select(popsnp, SNP.ID, pop, Base_A, freq)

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
    
    if (mega$Base_A[n]==data[n]){mega[n,(4+i)]<-1/mega$freq[n]}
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

## sum each pop for each sample
data=matrix(data=NA,ncol=(ncol(combined.mega)-3),nrow=length(unique(combined.mega$pop)))
colnames(data)=c("pop",names(combined.mega[,5:ncol(combined.mega)]))
for (i in 1:length(unique(combined.mega$pop))){
  
  pop=unique(combined.mega$pop)[i]
  data[i,]= cbind(pop,t(colSums(combined.mega[which(combined.mega$pop==pop),c(5:ncol(combined.mega))])))
}

data<-as.data.frame(data)
data<-t(data)
colnames(data)<-data[1,]
data<-as.data.frame(data[-1,])
data <- data %>% mutate_if(is.character, as.numeric)

## STOP HERE

## correct randos
data <- data %>% mutate(LG_cor=ifelse(LG<3.5,0,LG),
                        SL_cor=ifelse(SL<3.5,0,SL),
                        SR_cor=ifelse(SR<3.5,0,SR),
                        WK_cor=ifelse(WK<3.5,0,WK))

## get proportions
data$LG_prop<-data$LG_cor/(data$LG_cor+data$SL_cor+data$SR_cor+data$WK_cor)
data$SL_prop<-data$SL_cor/(data$LG_cor+data$SL_cor+data$SR_cor+data$WK_cor)
data$SR_prop<-data$SR_cor/(data$LG_cor+data$SL_cor+data$SR_cor+data$WK_cor)
data$WK_prop<-data$WK_cor/(data$LG_cor+data$SL_cor+data$SR_cor+data$WK_cor)


## rounding
# round_preserve_sum <- function(x, digits = 0) {
#   up >- 10 ^ digits
#   x >- x * up
#   y >- floor(x)
#   indices >- tail(order(x-y), round(sum(x)) - sum(y))
#   y[indices] >- y[indices] + 1
#   y / up
# }


## round to nearest fraction
maxGen<-2
cats<-2^maxGen

data$LG_round<-round(data$LG_prop*cats)/cats
data$SL_round<-round(data$SL_prop*cats)/cats
data$SR_round<-round(data$SR_prop*cats)/cats
data$WK_round<-round(data$WK_prop*cats)/cats

## export results
write.csv(data, file = "../02_tidy-data/limnetic-ancestry.csv", quote = F)

## need to do:
## maybe rethink weighting by frequency