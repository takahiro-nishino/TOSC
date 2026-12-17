suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]


eval(parse(text = paste0('clone_list <- fread("path/',chunk,'",header=F)')))
names(clone_list) <- "aaCDR3_V_J"

donor_list <- fread("path/all_id_starting_with_P_and_number.txt",header=F)

for (ID in donor_list$V1){
    eval(parse(text = paste0('query_cl <- fread("path/',ID,'_aaCDR3_V_J.csv",header=T)')))
    query_cl <- query_cl[,1]
    eval(parse(text = paste0('query_cl$',ID,' <- 1')))
    clone_list <- left_join(clone_list,query_cl,by="aaCDR3_V_J")
}

clone_list <- clone_list %>% mutate_all(~ifelse(is.na(.), 0, .))
eval(parse(text = paste0('write.csv(clone_list,"path/',chunk,'_aaCDR3_V_J_exist_matrix.csv",row.names=F, quote=F)')))
