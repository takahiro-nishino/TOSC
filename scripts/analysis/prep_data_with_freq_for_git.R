suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))

donor_info <- fread("path/all_id_starting_with_P_and_number.txt")

#make freq  data
for (ID in donor_info$V1){    
    eval(parse(text = paste0('tmp <- fread("path/productive_tcr/',ID,'_aaCDR3_V_J.csv")')))
    tmp <- tmp[!grep("or",tmp$V_gene),]
    tmp <- as.data.frame(tmp)
    tmp <- tmp[,c("aaCDR3_V_J",ID,"sample_id")]
    tmp$freq <- tmp[,ID]/sum(tmp[,ID])
    eval(parse(text = paste0('fwrite(tmp,"path/N666_rmorV_freq/',ID,'_freq.tsv",sep = "\t", quote=F,row.names=F)')))
}