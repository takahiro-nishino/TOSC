suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(tidyverse))

donor_info <- fread("/pass/all_id_startiing_with_P_and_number.txt")

check_df <- data.frame()
for (ID in donor_info$V1){
    
    eval(parse(text = paste0('tmp <- fread("/pass/',ID,'.tsv.gz")')))
    tmp <- tmp %>% dplyr::select(amino_acid,frame_type,v_gene,j_gene,seq_reads,templates,counting_method)
    tmp$noV <- tmp$v_gene=="unresolved"
    tmp$noJ <- tmp$j_gene=="unresolved"
    tmp$noCDR3 <-　tmp$amino_acid==""
    tmp <- tmp %>% dplyr::mutate(stop=ifelse(grepl("\\*",amino_acid),"T","F"),
                           canonical=ifelse(grepl("^C.*F$",amino_acid),"T","F"))
    
    tmp_cano <- tmp %>% dplyr::filter(noV==FALSE & noJ==FALSE & noCDR3==FALSE & stop=="F" & canonical=="T")
　　tmp_cano$aaCDR3_V_J <- paste0(tmp_cano$amino_acid,"_",tmp_cano$v_gene,"_",tmp_cano$j_gene)
    dup <- tmp_cano %>% group_by(aaCDR3_V_J) %>% summarise(count=n()) %>% filter(count>=2) %>% nrow()
    
    eval(parse(text = paste0('tmp_cano <- tmp_cano %>% group_by(aaCDR3_V_J) %>% 
        dplyr::summarise(',ID,'=sum(seq_reads),',ID,'_templates=sum(templates)) %>% arrange(desc(',ID,'))')))
    tmp_cano$aaCDR3 <- sapply(tmp_cano$aaCDR3_V_J,function(x){unlist(str_split(x,pattern = "_"))[1]})
    tmp_cano$V_gene <- sapply(tmp_cano$aaCDR3_V_J,function(x){unlist(str_split(x,pattern = "_"))[2]})
    tmp_cano$J_gene <- sapply(tmp_cano$aaCDR3_V_J,function(x){unlist(str_split(x,pattern = "_"))[3]})
    eval(parse(text = paste0('tmp_cano$sample_id <- "',ID,'"')))
    
    #save data
    eval(parse(text = paste0('write.csv(tmp_cano,"/pass/',ID,'_aaCDR3_V_J.csv",quote=F,row.names=F)')))
    
    #check 
    eval(parse(text = paste0('tmp_df <- data.frame(sample_id=ID,orig=nrow(tmp),cano=nrow(tmp_cano),
        dup_count=dup,version=unique(tmp$counting_method))')))
    check_df <- rbind(check_df,tmp_df)
}

write.csv(check_df,"/pass/check_df.csv",quote=F,row.names=F)