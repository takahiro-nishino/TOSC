suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(brglm2))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]

#target clone
eval(parse(text = paste0('clone_list <- fread("path/spikein_OR32_1M_N271_overlap/',chunk,'",header=F)')))

##make dataset for regression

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
pheno_df$group <- factor(pheno_df$group, levels = c("B","A"))


#score
eval(parse(text = paste0('sc_var <- fread("path/N334_score_spikein_OR32_1M_',chunk,'.tsv")')))
N334_nonspike_tos <- sc_var %>% dplyr::select(clone,donor,score4)
names(N334_nonspike_tos)[3] <- "tos"
spikein_tos <- fread("path/N271_spikein_tos.tsv")
N334_all_tos <- rbind(spikein_tos,N334_nonspike_tos)

score_df <- N334_all_tos[N334_all_tos$clone %in% clone_list$V1,] 
score_df <- as.data.frame(score_df)

#combine
df_test <- left_join(tcr_df,pheno_df,by="donor")
df_test <- left_join(df_test,score_df,by=c("donor","clone"))
df_test$total_reads <- 10^6

dim(df_test)

#model
model_res_list <- list()
warn_log_list <- list()
for (cl in clone_list$V1){

tmp <- df_test %>% filter(clone==cl)

warn_log <- data.frame()

#TOSC
warn_not_zeroone <- NULL

withCallingHandlers({
fit_full_tos <- glm(tcr ~ group + tos + group:tos + offset(log(total_reads)), 
                   data = tmp, 
                   family = binomial(link = "cloglog"), 
                   method = "brglmFit",type="AS_mean")
    
fit_null_tos <- glm(tcr ~ tos + offset(log(total_reads)), 
                   data = tmp, 
                   family = binomial(link = "cloglog"), 
                   method = "brglmFit",type="AS_mean")

beta_tos <- coef(fit_full_tos)["groupA"]
beta_tos_by <- coef(fit_full_tos)["groupA:tos"]

lrt_tos <- deviance(fit_null_tos) - deviance(fit_full_tos)
df1_tos <- df.residual(fit_null_tos) - df.residual(fit_full_tos)
p_tos <- pchisq(lrt_tos, df1_tos, lower.tail = FALSE)
    },
      warning = function(w) {
    if (!grepl("0 or 1", w$message)){warn_not_zeroone <<- c(warn_not_zeroone, w$message)} 
  })

if (!is.null(warn_not_zeroone)) {
  mess_str <- paste(unique(warn_not_zeroone), collapse = " | ")
  warn_dump <- data.frame(clone=cl,model="tos",mess=mess_str)
  warn_log <- rbind(warn_log,warn_dump)
}
    
    
#no TOS
warn_not_zeroone <- NULL

withCallingHandlers({
fit_full_no <- glm(tcr ~ group + offset(log(total_reads)), 
                   data = tmp, 
                   family = binomial(link = "cloglog"), 
                   method = "brglmFit",type="AS_mean")
    
fit_null_no <- glm(tcr ~ offset(log(total_reads)), 
                   data = tmp, 
                   family = binomial(link = "cloglog"), 
                   method = "brglmFit",type="AS_mean")

beta_no <- coef(fit_full_no)["groupA"]

lrt_no <- deviance(fit_null_no) - deviance(fit_full_no)
df1_no <- df.residual(fit_null_no) - df.residual(fit_full_no)
p_no <- pchisq(lrt_no, df1_no, lower.tail = FALSE)
    },
      warning = function(w) {
    if (!grepl("0 or 1", w$message)){warn_not_zeroone <<- c(warn_not_zeroone, w$message)} 
  })

if (!is.null(warn_not_zeroone)) {
  mess_str <- paste(unique(warn_not_zeroone), collapse = " | ")
  warn_dump <- data.frame(clone=cl,model="no",mess=mess_str)
  warn_log <- rbind(warn_log,warn_dump)
}
    

restmp <- data.frame(clone=cl,p_tos=p_tos,beta_tos=beta_tos,beta_tos_by=beta_tos_by,p_no=p_no,beta_no=beta_no)

model_res_list[[cl]] <- restmp
warn_log_list[[cl]] <- warn_log
}

model_res <- do.call(rbind,model_res_list)
warn_log_all <- do.call(rbind,warn_log_list)

eval(parse(text = paste0('fwrite(model_res,"path/TOSC_sk_OR32_1M_cloglog_by_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))
eval(parse(text = paste0('fwrite(warn_log_all,"path/TOSC_sk_OR32_1M_cloglog_by_warnings_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))