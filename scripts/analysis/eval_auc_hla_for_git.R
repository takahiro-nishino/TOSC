suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(pROC))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]


#load TD mtx
mtx <- fread("path/public_N334_rmorV_exist_matrix_TD.tsv")
mtx <- as.data.frame(mtx)

#target clone
eval(parse(text = paste0('clone_list <- fread("path/N334_N271_overlap/',chunk,'",header=F)')))

#geno
N334_HLA_geno <- fread("path/N334_HLA_geno.tsv")
names(N334_HLA_geno)[1] <- "donor"

#z info
N271_max_z <- fread("path/OR_HLA_TCR_N271_max_z.tsv")

#rm allele
var_check <- apply(N334_HLA_geno[,-1],2,function(x){var(x)})
var_0_list <- names(which(var_check==0))

#z info rm allele
N271_max_z <- N271_max_z[!N271_max_z$HLA %in% var_0_list,]

res_list <- list()
for (cl in clone_list$V1){

#TCR
tmp <- mtx[mtx$aaCDR3_V_J == cl, ]

if (nrow(tmp) == 0) {
      next
}

tmp <- unlist(tmp[,-1])
cl_sub <- data.frame(donor=names(tmp),tcr=as.numeric(tmp))

info_maxZ <- N271_max_z[N271_max_z$clone == cl, ]

if (nrow(info_maxZ) == 0) {
      next
}

res_cl <- data.frame()
for (i in 1:nrow(info_maxZ)){
    
hla <- info_maxZ[i,]$HLA
tmp_geno <- N334_HLA_geno %>% dplyr::select("donor",all_of(hla))

merge_df <- inner_join(cl_sub,tmp_geno,by="donor")
merge_df$tcr <- factor(merge_df$tcr,levels = c(0, 1))
res_roc <- roc(response=merge_df$tcr, predictor=as.numeric(merge_df[[hla]]),quiet=TRUE,direction = "<")

dump <- data.frame(clone=cl,HLA=hla,auc=res_roc$auc)
res_cl <- rbind(res_cl,dump)
}

res_list[[cl]] <- res_cl
}

res <- do.call(rbind,res_list)

eval(parse(text = paste0('fwrite(res,"path/eval_hla_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))