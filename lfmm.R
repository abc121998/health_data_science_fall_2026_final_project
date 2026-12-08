if (!requireNamespace("tidyverse", quietly = TRUE)) {
  install.packages("tidyverse")
}
library(tidyverse)
if (!requireNamespace("LEA", quietly = TRUE)) {
  install.packages("LEA")
}
library(LEA)

#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
if (length(args)==0){
args = c('Output/contig_3L.geno', 'Output/pruned_snp.geno', 'Output/sample_x_high_temp.env', '1')
args = c('Output/contig_2L.geno', 'Output/pruned_snp.geno', 'Output/sample_x_high_temp.env', '1', 'Output/LFMM_Results_2L.csv')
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

imputeForLFMM = function(f){
  imputed_snp_lfmm = paste0(strsplit(f,'.lfmm',fixed = TRUE)[[1]][1],
                            '.lfmm_imputed.lfmm',collapse=NULL)
  print(imputed_snp_lfmm)
  if (!file.exists(imputed_snp_lfmm)){
    print('missing imputed lfmm file...using snmf to impute')
    project = NULL
    project = snmf(f,
                   K = K,
                   entropy = TRUE,
                   repetitions = 4,
                   project = "new",CPU=6)
    
    best = which.min(cross.entropy(project, K = K))
    impute(project,f,method = 'mode',
           run=best,K=1)
  }
  imputed_snp_lfmm
}

snp_lfmm = convertGenoToLFMM(snp_file)
imputed_snp_lfmm = imputeForLFMM(snp_lfmm)
pruned_snp_lfmm = convertGenoToLFMM(pruned_snp_file)
imputed_pruned_snp_lfmm = imputeForLFMM(pruned_snp_lfmm)


model = lfmm2(imputed_pruned_snp_lfmm,env_file, 1)


snp_geno_matrix = read.delim(imputed_pruned_snp_lfmm,
                             header=FALSE,sep=' ')
snp_lfmm_no_invariant = snp_geno_matrix %>% select(where(~ n_distinct(.) > 1))

pv <- lfmm2.test(model, input = snp_lfmm_no_invariant, env = env_file, 
                 linear = TRUE)

adj_p= as.tibble(t(pv$pvalues)) %>% mutate(across(everything(),
                                                  ~p.adjust(.x,method = "BH")))



vars = rownames(pv$pvalues)
output_cols = c(paste(vars,"raw pvalues"),
                paste(vars,"adj pvalues"),
                paste(vars,"zscores"))

output_tibble = bind_cols(as.tibble(t(pv$pvalues)),adj_p,
                          as.tibble(t(pv$zscores)))  %>% set_names(output_cols)

#file_count = length(list.files(path = "Output/",pattern = out_file))
#output_file = paste0(out_file,
  #                   as.character(file_count),'.csv',sep='')

write_csv(output_tibble, out_file)


