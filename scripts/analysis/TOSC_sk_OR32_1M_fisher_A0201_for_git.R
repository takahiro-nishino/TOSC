suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]

#target clone
eval(parse(text = paste0('clone_list <- fread("path/spikein_OR32_1M_N271_overlap/',chunk,'",header=F)')))

##make dataset

#TCR

mtx <- fread("path/N334_spikein_OR32_1M_exist_matrix_all.tsv",header=T)
mtx <- as.data.frame(mtx)

tcr_df <- mtx[mtx$aaCDR3_V_J %in% clone_list$V1,] %>% pivot_longer(
    cols = -aaCDR3_V_J, 
    names_to = "donor", 
    values_to = "tcr" 
  )
names(tcr_df)[1] <- "clone"

#phenotype  OR32
groupA <- fread("path/allele_balance_OR32_donor_group_A.txt",header=F)
groupB <- fread("path/allele_balance_OR32_donor_group_B.txt",header=F)

tmp <- groupA
tmp$group <- "A"

tmp2 <- groupB
tmp2$group <- "B"

pheno_df <- rbind(tmp,tmp2)
names(pheno_df)[1] <- "donor"
pheno_df$group <- factor(pheno_df$group, levels = c("A","B"))

#geno
N334_HLA_geno <- fread("path/N334_HLA_geno.tsv")
N334_HLA_geno <- as.data.frame(N334_HLA_geno)
A0201 <- N334_HLA_geno %>% dplyr::select(Donor,HLA_A_02_01)
names(A0201)[1] <- "donor"

#combine
df_test <- left_join(tcr_df,pheno_df,by="donor")
df_test <- left_join(df_test,A0201,by="donor")

dim(df_test)

#model
model_res_list <- list()
for (cl in clone_list$V1){

tmp <- df_test %>% filter(clone==cl)
tmp <- tmp %>% filter(HLA_A_02_01==1)

if (nrow(tmp) == 0) {
      next
    }

#only A0201 fisher
tmp$group <- factor(tmp$group, levels = c("A", "B"))
tmp$tcr <- factor(tmp$tcr, levels = c(1, 0))
fi_table <- table(tmp$tcr, tmp$group)  
fi_res <- fisher.test(as.matrix(fi_table),alternative="greater")

dump <- data.frame(clone=cl,p_fisher_A0201=fi_res$p.value,OR_fisher_A0201=as.numeric(fi_res$estimate),
	overlap=fi_table[1,1],with_tcr=fi_table[1,1]+fi_table[1,2],without_tcr=fi_table[2,1]+fi_table[2,2],
	pheno_A=fi_table[1,1]+fi_table[2,1],pheno_B=fi_table[1,2]+fi_table[2,2])

model_res_list[[cl]] <- dump
}

model_res <- do.call(rbind,model_res_list)

eval(parse(text = paste0('fwrite(model_res,"path/TOSC_sk_OR32_1M_fisher_A0201_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))