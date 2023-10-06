#### Ancestry Inference ####

## DESCRIPTION: Inferring proportional ancestry from genotyping results from the small array
## AUTHORS: Lucas Eckert w/ help from Nikki + Isaac 

#set wd
getwd()

## load packages
library(tidyverse)

## read in pop snp data
popsnp <- read.csv("../00_raw-data/02_snp-array-data/00_benthic-array/benthic-final-snps.csv")

## read in fish snp data
fish1<-read_csv("../00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-1.csv")
fish2<-read_csv("../00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-2.csv")
fish3<-read_csv("../00_raw-data/02_snp-array-data/00_benthic-array/benthic-data/benthic-data-3.csv")

fish<-bind_rows(fish1,fish2,fish3)

fish <- fish %>%
  unique()
colnames(fish) <- str_replace_all(colnames(fish), "X", "")
colnames(fish)[1] = "SAMPLE.ID"

## replace NCs
fish[fish == "NC"] <- "NN"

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
data <- data %>% mutate(FG_cor=ifelse(FG<3.5,0,FG),
                        TL_cor=ifelse(TL<3.5,0,TL),
                        WB_cor=ifelse(WB<3.5,0,WB),
                        WT_cor=ifelse(WT<3.5,0,WT))

## get proportions
data$FG_prop<-data$FG_cor/(data$FG_cor+data$TL_cor+data$WB_cor+data$WT_cor)
data$TL_prop<-data$TL_cor/(data$FG_cor+data$TL_cor+data$WB_cor+data$WT_cor)
data$WB_prop<-data$WB_cor/(data$FG_cor+data$TL_cor+data$WB_cor+data$WT_cor)
data$WT_prop<-data$WT_cor/(data$FG_cor+data$TL_cor+data$WB_cor+data$WT_cor)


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

data$FG_round<-round(data$FG_prop*cats)/cats
data$TL_round<-round(data$TL_prop*cats)/cats
data$WB_round<-round(data$WB_prop*cats)/cats
data$WT_round<-round(data$WT_prop*cats)/cats

## export results
write.csv(data, file = "../02_tidy-data/benthic-ancestry.csv", quote = F)

## need to do:
## maybe rethink weighting by frequency
