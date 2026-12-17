suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(brglm2))


#slide public num (j) 
#fix offset (k) 10^6
#slide sample size (s)

#sampling num
k <- 10^6

res_size_10e6_list <- list()
warn_log <- data.frame()
for (s in c(100,500,1000,2000)){

res_pub_list <- list()
for (j in c(2,3,4,5,6,7,8,9,10)){

#TCR
tmp1 <- rep(1,j)
tmp2 <- rep(0,s*2-j)
vec_tcr <- c(tmp1,tmp2)

#Pheno
tmp1 <- rep("A",s)
tmp2 <- rep("B",s)
vec_pheno <- c(tmp1,tmp2)

res_list <- list()
for (i in 1:10000){

set.seed(i)
#offset 
tmp1 <- round(rnorm(s, mean = k, sd = k*0.1))
tmp2 <- round(rnorm(s, mean = k, sd = k*0.1))
vec_off <- c(tmp1,tmp2)
    
#shuff tcr
shuff_tcr <- sample(vec_tcr,s*2, replace = FALSE)

#testing dataframe
df_test <- data.frame(tcr=shuff_tcr,pheno=factor(vec_pheno, levels = c("B", "A")),off=vec_off)

#cloglog model
warn_not_zeroone <- NULL

withCallingHandlers({
fit_full_cloglog <- glm(tcr ~ pheno + offset(log(off)), 
                   data = df_test, 
                   family = binomial(link = "cloglog"), 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))
    
fit_null_cloglog <- glm(tcr ~ offset(log(off)), 
                   data = df_test, 
                   family = binomial(link = "cloglog"), 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))

beta_cloglog <- coef(fit_full_cloglog)["phenoA"]

lrt_cloglog <- deviance(fit_null_cloglog) - deviance(fit_full_cloglog)
df1_cloglog <- df.residual(fit_null_cloglog) - df.residual(fit_full_cloglog)
p_cloglog <- pchisq(lrt_cloglog, df1_cloglog, lower.tail = FALSE)
    },
      warning = function(w) {
    if (!grepl("0 or 1", w$message)){warn_not_zeroone <<- c(warn_not_zeroone, w$message)} 
  })

if (!is.null(warn_not_zeroone)) {
  mess_str <- paste(unique(warn_not_zeroone), collapse = " | ")
  warn_dump <- data.frame(model="cloglog",size=s,pub=j,iter=i,mess=mess_str)
  warn_log <- rbind(warn_log,warn_dump)
}

    
#logi model 
warn_not_zeroone <- NULL

withCallingHandlers({
fit_full_logi <- glm(tcr ~ pheno, 
                   data = df_test, 
                   family = binomial, 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))
    
fit_null_logi <- glm(tcr ~ 1, 
                   data = df_test, 
                   family = binomial, 
                   method = "brglmFit",control = brglmControl(maxit = 5000, slowit = 0.1,type="AS_mean"))

beta_logi <- coef(fit_full_logi)["phenoA"]

lrt_logi <- deviance(fit_null_logi) - deviance(fit_full_logi)
df1_logi <- df.residual(fit_null_logi) - df.residual(fit_full_logi)
p_logi <- pchisq(lrt_logi, df1_logi, lower.tail = FALSE)
    },
      warning = function(w) {
    if (!grepl("0 or 1", w$message)){warn_not_zeroone <<- c(warn_not_zeroone, w$message)} 
  })

if (!is.null(warn_not_zeroone)) {
  mess_str <- paste(unique(warn_not_zeroone), collapse = " | ")
  warn_dump <- data.frame(model="logi",size=s,pub=j,iter=i,mess=mess_str)
  warn_log <- rbind(warn_log,warn_dump)
}


dump <- data.frame(size=s,iter=i,pub=j,
                   cloglog_p_val=p_cloglog,cloglog_beta=beta_cloglog,
                   logi_p_val=p_logi,logi_beta=beta_logi)

res_list[[i]] <- dump
}
res_iter <- do.call(rbind,res_list)
res_pub_list[[j]] <- res_iter
}
res_size <- do.call(rbind, res_pub_list)
res_size_10e6_list[[as.character(s)]] <- res_size
}
res_size_10e6 <- do.call(rbind,res_size_10e6_list)


fwrite(res_size_10e6,"path/res_size_10e6.tsv",sep = "\t", quote=F,row.names=F)
fwrite(warn_log,"path/res_size_10e6_warn_log.tsv",sep = "\t", quote=F,row.names=F)