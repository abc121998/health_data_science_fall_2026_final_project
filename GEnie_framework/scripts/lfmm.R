library(tidyverse)
library(LEA)

#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
log_lines <- c(
  paste("Working dir:", getwd()),
  paste("Args count:", length(args)),
  paste("Arg 1 (snp):", args[1], "| Exists:", file.exists(args[1])),
  paste("Arg 2 (pruned):", args[2], "| Exists:", file.exists(args[2])),
  paste("Arg 3 (env):", args[3], "| Exists:", file.exists(args[3])),
  paste("Arg 5 (out):", args[5])
)
writeLines(log_lines, "r_debug_log.txt")

if (length(args)>0){
  snp_file = args[1]
  pruned_snp_file = args[2]
  env_file = args[3]
  K = as.integer(args[4])
  out_file = args[5]
  dropped_invariant = as.logical(args[6])
  is_imputed = as.logical(args[7])
} else {
  print('arg empty')
  K = 1
  snp_file = 'Output/genome_wide_snp.geno'
  snp_file = 'Output/pruned_snp.geno'
  pruned_snp_file = 'Output/pruned_snp.geno'
  env_file = 'Output/sample_x_high_temp.env'
}
message("Working dir: ", getwd())
message("SNP file:    ", snp_file, " | Exists: ", file.exists(snp_file), " | Size: ", file.info(snp_file)$size)
message("Pruned file: ", pruned_snp_file, " | Exists: ", file.exists(pruned_snp_file), " | Size: ", file.info(pruned_snp_file)$size)

convertGenoToLFMM = function(f){
  lfm_file_name = paste0(strsplit(f,'.',fixed = TRUE)[[1]][1],
                         ".lfmm",collapse = NULL)
  if (!file.exists(lfm_file_name)){
    print('required llfm file doesnt exist...converting geno to lfmm')
    geno2lfmm(f)
  }
  lfm_file_name
}

entropy = FALSE
repitition = 1

imputeForLFMM = function(f){
  imputed_snp_lfmm = paste0(strsplit(f,'.lfmm',fixed = TRUE)[[1]][1],
                            '.lfmm_imputed.lfmm',collapse=NULL)
  print(imputed_snp_lfmm)
  if (!file.exists(imputed_snp_lfmm)){
    print('missing imputed lfmm file...using snmf to impute')
    project = NULL
    project = snmf(f,
                   K = K,
                   entropy = entropy,
                   repetitions = repitition,
                   project = "new",CPU=6)
    if (entropy==TRUE){
      best = which.min(cross.entropy(project, K = K))
      impute(project,f,method = 'mode',
             run=best,K=K)
    }
    else{
      impute(project,f,method = 'mode',K= K)
    }
    
  }
  imputed_snp_lfmm
}


#snp_file = 'Output/imputed_test_workflow.geno'
#is_imputed <- FALSE
snp_lfmm = convertGenoToLFMM(snp_file)
if (is_imputed == FALSE){
  imputed_snp_lfmm = imputeForLFMM(snp_lfmm)
} else {
  imputed_snp_lfmm = snp_lfmm
}

#pruned_snp_file = 'Output/pca_pruned_region.geno'
pruned_snp_lfmm = convertGenoToLFMM(pruned_snp_file)

if (is_imputed == FALSE){
  imputed_pruned_snp_lfmm = imputeForLFMM(pruned_snp_lfmm)
} else {
  imputed_pruned_snp_lfmm = pruned_snp_lfmm
}

model = lfmm2(imputed_pruned_snp_lfmm,env_file, K)

if (dropped_invariant == FALSE){
  snp_geno_matrix = data.table::fread(imputed_snp_lfmm,sep=' ')
  snp_lfmm_no_invariant = snp_geno_matrix %>% select(where(~ n_distinct(.) > 1))
} else {
  snp_lfmm_no_invariant = data.table::fread(imputed_snp_lfmm,sep=' ')
}


pv <- lfmm2.test(model, input = snp_lfmm_no_invariant, env = env_file, 
                 linear = TRUE)



if (dim(pv$pvalues)[2] == 1){
  output_cols = c('V1_raw_pvalues','V1_adj_pvalues','V1_zscores')
  adj_p = p.adjust(pv$pvalues,method = "BH")
  output_tibble = bind_cols(as_tibble(pv$pvalues),
                            as_tibble(adj_p),
                            as_tibble(pv$zscores))  %>% set_names(output_cols)
}else{
  vars = rownames(pv$pvalues)
  adj_p= as.tibble(t(pv$pvalues)) %>% mutate(across(everything(),
                                                    ~p.adjust(.x,method = "BH")))
  output_cols = c(paste(vars,"raw_pvalues",sep="_"),
                  paste(vars,"adj_pvalues",sep="_"),
                  paste(vars,"zscores",sep="_"))
  output_tibble = bind_cols(as.tibble(t(pv$pvalues)),adj_p,
                            as.tibble(t(pv$zscores)))  %>% set_names(output_cols)
  
  
}

#file_count = length(list.files(path = "Output/",pattern = out_file))
#output_file = paste0(out_file,
  #                   as.character(file_count),'.csv',sep='')

write_csv(output_tibble, out_file)
