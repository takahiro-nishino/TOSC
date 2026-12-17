suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]

#pheno
groupA <- fread("path/allele_balance_OR32_donor_group_A.txt",header=F)
groupB <- fread("path/allele_balance_OR32_donor_group_B.txt",header=F)

tmp <- groupA
tmp$group <- "A"

tmp2 <- groupB
tmp2$group <- "B"

tmp <- rbind(tmp,tmp2)
names(tmp)[1] <- "donor"
tmp$group <- factor(tmp$group, levels = c("A", "B"))

#perm label
perm_labels <- list()
for (perm in 1:100) {
tmp3 <- tmp
set.seed(perm)
tmp3$group <- sample(tmp3$group)
tmp3$perm_i <- perm
perm_labels[[perm]] <- tmp3
}

#TCR
eval(parse(text = paste0('clone_list <- fread("path/public_clonotype_N334_rmorV/',chunk,'",header=F)')))
mtx <- fread("path/public_N334_rmorV_exist_matrix_TD.tsv")
mtx <- as.data.frame(mtx)

idx <- match(tmp$donor, names(mtx)[-1]) + 1
row_indices <- match(clone_list$V1, mtx$aaCDR3_V_J)

#fisher
res_list <- list()
check_list <- list()
for (i in 1:length(clone_list$V1)){

cl <- clone_list$V1[i]
row_idx <- row_indices[i]
 
tmp_mtx <- mtx[row_idx,idx]
tmp_mtx2 <- factor(unlist(tmp_mtx), levels = c(1, 0))
is_match <- identical(tmp$donor, names(tmp_mtx))
is_clone <- cl==mtx[row_idx,1]

perm_dump <- list()
perm_check <- list()

	for (perm in 1:100){

	shuffl_tmp <- perm_labels[[perm]]
	tmp_table <- table(tmp_mtx2, shuffl_tmp$group)
	tmp_res <- fisher.test(as.matrix(tmp_table),alternative="greater",conf.int = F)

	dump <- data.frame(perm_i=perm,clone=cl,p_val=tmp_res$p.value,OR=as.numeric(tmp_res$estimate),
	overlap=tmp_table[1,1],with_tcr=tmp_table[1,1]+tmp_table[1,2],without_tcr=tmp_table[2,1]+tmp_table[2,2],
	pheno_A=tmp_table[1,1]+tmp_table[2,1],pheno_B=tmp_table[1,2]+tmp_table[2,2])

	check_df <- data.frame(clone=cl,check_donor=is_match,check_clone=is_clone)

	perm_dump[[perm]] <- dump
	perm_check[[perm]] <- check_df

	}

dump2 <- do.call(rbind,perm_dump)
check_df2 <- do.call(rbind,perm_check)

res_list[[cl]] <- dump2
check_list[[cl]] <- check_df2
}
res <- do.call(rbind,res_list)
check <- do.call(rbind,check_list)

perm_data <- do.call(rbind,perm_labels)

eval(parse(text = paste0('fwrite(res,"path/N334_A0201_fisher_pheno_perm_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))
eval(parse(text = paste0('fwrite(check,"path/N334_A0201_check_fisher_pheno_perm_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))
eval(parse(text = paste0('fwrite(perm_data,"path/perm_data_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))