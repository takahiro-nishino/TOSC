suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]

#OR 
OR_list <- fread("path/OR_HLA_TCR_N271_all.tsv")

#target donor
N334_HLA_geno <- fread("path/N334_HLA_geno.tsv")
N334_HLA_geno <- as.data.frame(N334_HLA_geno)
rownames(N334_HLA_geno) <- N334_HLA_geno$Donor
donor <- unique(N334_HLA_geno$Donor)

#target clone
eval(parse(text = paste0('clone_list <- fread("path/N334_N271_overlap/',chunk,'",header=F)')))

res_list <- list()
for (cl in clone_list$V1){
cl_sub <- OR_list[OR_list$clone == cl, ]
    
    if (nrow(cl_sub) == 0) {
      next
    }

    res_dn <- list()
    for (dn in donor){
    
    tmp <- unlist(N334_HLA_geno[dn, -1]) 
    tmp2 <- names(tmp)[which(tmp==1)]
        
    tmp_df <- cl_sub[cl_sub$HLA %in% tmp2,]  
    ln_or_vector <- log(tmp_df$OR)
    z_vector <- abs(tmp_df$Zscore)
    
    tmp_df_sig <- tmp_df %>% filter(abs(Zscore) > 1.96)
    ln_or_vector_sig <- log(tmp_df_sig$OR)
    
    
    dump_dn <- data.frame(clone=cl,donor=dn,
                          score1=mean(tmp_df$Zscore),
                          score2=sum(ln_or_vector),
                          score3=sum(ln_or_vector_sig)/length(ln_or_vector),
                          score4=sum(ln_or_vector*z_vector)/length(ln_or_vector))
    res_dn[[dn]] <- dump_dn
        
    }
    
dump_clone <- do.call(rbind,res_dn)
res_list[[cl]] <- dump_clone
}

res <- do.call(rbind,res_list)

eval(parse(text = paste0('fwrite(res,"path/N334_tos_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))