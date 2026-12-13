library(tidyverse)
library(LEA)

#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
if (length(args)==0){
args = c('Output/contig_3L.geno', 'Output/pruned_snp.geno', 'Output/sample_x_high_temp.env', '1', 'Output/LFMM_Results_Contig_3L.csv')

args = c('Output/pruned_snp.geno', 'Output/pruned_snp.geno', 'Output/sample_x_high_temp.env', '1', 'Output/LFMM_Results_3L_pruned.csv')
args = c('Output/contig_2L_15mb_to_30mb.geno', 'Output/pruned_snp.geno', 'Output/sample_x_high_temp.env', '1', 'Output/LFMM_Results_Contig_2L_15mb_to_30mb.csv')
args = c('Output/contig_2L.geno', 'Output/pruned_snp.geno', 'Output/sample_x_high_temp.env', '1', 'Output/LFMM_Results_Contig_2L.csv')
}
if (length(args)>0){
  snp_file = args[1]
  pruned_snp_file = args[2]
  env_file = args[3]
  K = as.integer(args[4])
  out_file = args[5]
} else {
  print('arg empty')
  K = 1
  snp_file = 'Output/genome_wide_snp.geno'
  snp_file = 'Output/pruned_snp.geno'
  pruned_snp_file = 'Output/pruned_snp.geno'
  env_file = 'Output/sample_x_high_temp.env'
}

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

snp_lfmm

snp_lfmm = convertGenoToLFMM(snp_file)
imputed_snp_lfmm = imputeForLFMM(snp_lfmm)

pruned_snp_lfmm = convertGenoToLFMM(pruned_snp_file)
imputed_pruned_snp_lfmm = imputeForLFMM(pruned_snp_lfmm)


model = lfmm2(imputed_pruned_snp_lfmm,env_file, 1)


snp_geno_matrix = read.delim(imputed_snp_lfmm,
                             header=FALSE,sep=' ')
snp_lfmm_no_invariant = snp_geno_matrix %>% select(where(~ n_distinct(.) > 1))

pv <- lfmm2.test(model, input = snp_lfmm_no_invariant, env = env_file, 
                 linear = TRUE)

adj_p= as.tibble(t(pv$pvalues)) %>% mutate(across(everything(),
                                                  ~p.adjust(.x,method = "BH")))
summary(pv$pvalues)
summary(p.adjust(pv$pvalues,method = "BH"))

if (dim(pv$pvalues)[2] == 1){
  output_cols = c('V1_raw_pvalues','V1_adj_pvalues','V1_zscores')
  output_tibble = bind_cols(as_tibble(pv$pvalues),
                            as_tibble(t(adj_p)),
                            as_tibble(pv$zscores))  %>% set_names(output_cols)
}else{
  vars = rownames(pv$pvalues)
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

library(LEA)
# 1. Check your existing run's Genomic Inflation Factor (GIF)
# (Replace K = 1 with whatever K you already ran)

snp_geno_matrix = read.delim('Output/contig_2L_15mb_to_30mb.lfmm_imputed.lfmm',
                             header=FALSE,sep=' ')
snp_lfmm_no_invariant = snp_geno_matrix %>% select(where(~ n_distinct(.) > 1))

mod_all <- lfmm2(snp_lfmm_no_invariant, env_file, K = 1)
pv_all  <- lfmm2.test(object = mod_all, input = imputed_pruned_snp_lfmm, env = env_file, linear = TRUE)
cat("90-sample median GIF:", median(pv_all$gif), "\n")

# 2. Quick check dropping samples 7 & 8 (note: R is 1-indexed, so Python 7,8 -> R 8,9)
keep <- setdiff(1:nrow(snp_lfmm_no_invariant), c(8, 9))
mod_sub <- lfmm2(input = snp_lfmm_no_invariant[keep, ], env =imputed_pruned_snp_lfmm[keep, , drop = FALSE], K = 1)
pv_sub  <- lfmm2.test(object = mod_sub, input = snp_lfmm_no_invariant[keep, ], env = imputed_pruned_snp_lfmm[keep, , drop = FALSE], linear = TRUE)

# Check correlation of -log10(p-values) between full 90 samples and 88 samples
cor(-log10(pv_all$calibrated.pvalue), -log10(pv_sub$calibrated.pvalue), use = "complete.obs")

Output/contig_2L_15mb_to_30mb.geno