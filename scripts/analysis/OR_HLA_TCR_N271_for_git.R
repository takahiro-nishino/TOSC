suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]

#HLA
HLA_geno <- fread("path/N271_HLA_geno.tsv")
HLA_geno <- as.data.frame(HLA_geno)
#allele list
hla_list <- fread("path/N271_HLA_allele_N5.txt",header=F)
hla_list <- hla_list$V1

#TCR
eval(parse(text = paste0('clone_list <- fread("path/public_clonotype_N271_rmorV/',chunk,'",header=F)')))
mtx <- fread("path/public_N271_rmorV_exist_matrix_TD.tsv")
mtx <- as.data.frame(mtx)

donor_idx <- match(names(mtx)[-1],HLA_geno$Donor)
row_indices <- match(clone_list$V1, mtx$aaCDR3_V_J)

#make table
res_list <- list()
check_list <- list()

for (i in 1:length(clone_list$V1)){
    
hla_dump <- list()
hla_check <- list()
    for (j in 1:length(hla_list)){
    
    #allele and clone
    cl <- clone_list$V1[i]
    al <- hla_list[j]
    
    row_idx <- row_indices[i]
    
    #clone mtx
    tmp_mtx <- mtx[row_idx,-1]
    tmp_mtx2 <- factor(unlist(tmp_mtx), levels = c(1, 0))  
        
    #HLA
    hla_vec <- factor(HLA_geno[donor_idx,al], levels = c(1, 0))
    
    #calc
    tmp_table <- table(tmp_mtx2, hla_vec) + 0.5
    or <- (tmp_table[1,1]*tmp_table[2,2])/(tmp_table[1,2]*tmp_table[2,1])
    se_lnor <- sqrt((1/tmp_table[1,1])+(1/tmp_table[1,2])+(1/tmp_table[2,1])+(1/tmp_table[2,2]))
    z=log(or)/se_lnor
    
    dump <- data.frame(clone=cl,HLA=al,OR=or,SE_lnOR=se_lnor,Zscore=z,
                       a=tmp_table[1,1]-0.5,b=tmp_table[1,2]-0.5,c=tmp_table[2,1]-0.5,d=tmp_table[2,2]-0.5)
        
    #check
    is_match <- identical(HLA_geno[donor_idx,]$Donor, names(tmp_mtx))
    is_clone <- cl==mtx[row_idx,1]
    check_df <- data.frame(clone=cl,HLA=al,check_donor=is_match,check_clone=is_clone)
    
    #record
    hla_dump[[al]] <- dump
    hla_check[[al]] <- check_df
    
    }
dump2 <- do.call(rbind,hla_dump)
check_df2 <- do.call(rbind,hla_check)

res_list[[cl]] <- dump2
check_list[[cl]] <- check_df2
}
res <- do.call(rbind,res_list)
check <- do.call(rbind,check_list)

eval(parse(text = paste0('fwrite(res,"path/OR_HLA_TCR_N271_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))
eval(parse(text = paste0('fwrite(check,"path/OR_HLA_TCR_N271_check_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))