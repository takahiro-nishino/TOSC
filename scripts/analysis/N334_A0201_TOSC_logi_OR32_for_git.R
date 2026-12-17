suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(brglm2))

args <- commandArgs(trailingOnly = T)
chunk <- args[4]

#pheno
groupA <- fread("path/allele_balance_OR32_donor_group_A.txt",header=F)
groupB <- fread("path/allele_balance_OR32_donor_group_B.txt",header=F)

tmp <- groupA
tmp$group <- "A"

tmp2 <- groupB
tmp2$group <- "B"

pheno_df <- rbind(tmp,tmp2)
names(pheno_df)[1] <- "donor"
pheno_df$group <- factor(pheno_df$group, levels = c("B","A"))


#TCR
eval(parse(text = paste0('clone_list <- fread("path/N334_pub4_overlap/',chunk,'",header=F)')))
mtx <- fread("path/public_N334_rmorV_exist_matrix_TD.tsv")
mtx <- as.data.frame(mtx)

tcr_df <- mtx[mtx$aaCDR3_V_J %in% clone_list$V1,] %>% pivot_longer(
    cols = -aaCDR3_V_J, 
    names_to = "donor", 
    values_to = "tcr" 
  )
names(tcr_df)[1] <- "clone"

#score
eval(parse(text = paste0('sc_var <- fread("path/chunk_pub4/N334_score_pub4_',chunk,'.tsv")')))

score_df <- sc_var[sc_var$clone %in% clone_list$V1,]

score_df <- as.data.frame(score_df)

#combine
df_test <- left_join(tcr_df,pheno_df,by="donor")
df_test <- left_join(df_test,score_df,by=c("donor","clone"))

dim(df_test)
length(intersect(df_test$clone,clone_list$V1))

df_sub <- df_test[df_test$clone %in% clone_list$V1,]
df_split <- split(df_sub, df_sub$clone)


#model
model_res_list <- list()
warn_log <- data.frame()
for (cl in clone_list$V1){

tmp <- df_split[[cl]]

#continuous score
warn_not_zeroone <- NULL

withCallingHandlers({
fit_full_tos <- glm(tcr ~ group + score4, 
                   data = tmp, 
                   family = binomial, 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))
    
fit_null_tos <- glm(tcr ~ score4, 
                   data = tmp, 
                   family = binomial, 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))

beta_tos <- coef(fit_full_tos)["groupA"]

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
    
#logi no model 
warn_not_zeroone <- NULL

withCallingHandlers({
fit_full_no <- glm(tcr ~ group, 
                   data = tmp, 
                   family = binomial, 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))
    
fit_null_no <- glm(tcr ~ 1, 
                   data = tmp, 
                   family = binomial, 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))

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

    
restmp <- data.frame(clone=cl,p_tos=p_tos,beta_tos=beta_tos,p_no=p_no,beta_no=beta_no)


model_res_list[[cl]] <- restmp

}

res <- do.call(rbind,model_res_list)

eval(parse(text = paste0('fwrite(res,"path/OR32/TOSC_res_pub4_logi_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))
eval(parse(text = paste0('fwrite(warn_log,"path/OR32/TOSC_warn_pub4_logi_',chunk,'.tsv",sep = "\t", quote=F,row.names=F)')))