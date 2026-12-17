suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(pROC))


args <- commandArgs(trailingOnly = T)
chunk <- args[4]

eval(parse(text = paste0('score_df <- fread("path/N334_tos_',chunk,'.tsv")')))
score_df <- as.data.frame(score_df)

#load TD mtx
mtx <- fread("path/public_N334_rmorV_exist_matrix_TD.tsv")
mtx <- as.data.frame(mtx)

#target clone
eval(parse(text = paste0('clone_list <- fread("path/N334_N271_overlap/',chunk,'",header=F)')))

res_list <- list()
for (cl in clone_list$V1){

#TCR
tmp <- mtx[mtx$aaCDR3_V_J == cl, ]
    
if (nrow(tmp) == 0) {
      next
}

tmp <- unlist(tmp[,-1])
cl_sub <- data.frame(donor=names(tmp),tcr=as.numeric(tmp))
    

#score
sc_tmp <- score_df[score_df$clone == cl, ]

if (nrow(sc_tmp) == 0) {
      next
}

merge_df <- left_join(cl_sub,sc_tmp,by="donor")
merge_df$tcr <- factor(merge_df$tcr,levels = c(0, 1))

res_roc_score1 <- roc(tcr~score1,data=merge_df,quiet=TRUE,direction = "<")
res_roc_score2 <- roc(tcr~score2,data=merge_df,quiet=TRUE,direction = "<")
res_roc_score3 <- roc(tcr~score3,data=merge_df,quiet=TRUE,direction = "<")
res_roc_score4 <- roc(tcr~score4,data=merge_df,quiet=TRUE,direction = "<")

dump_cl <- data.frame(clone=cl, auc_score1=res_roc_score1$auc, auc_score2=res_roc_score2$auc, 
			auc_score3=res_roc_score3$auc, auc_score4=res_roc_score4$auc)
res_list[[cl]] <- dump_cl
}

res <- do.call(rbind,res_list)

eval(parse(text = paste0('fwrite(res,"path/auc_score_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))