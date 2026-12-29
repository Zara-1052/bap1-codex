# From research/R run   Rscript verification/rna/check_16q.R
source("verification/rna/check_table.R")
out <- "16_external_rna/stages"
ref <- "../investigations/perturbation_rna/results/stages"
checks <- list()
for (stage in c("fans_confirmed","TRAP_KD")) {
  labels <- c(paste0("raw_",c("exon","body","introns"),"_robust_"),if (stage == "TRAP_KD") "core_pooled_normal_")
  for (label in labels) {
    current <- if (grepl("raw_(body|introns)",label)) "fans_confirmed" else stage
    for (field in c("correlations","prediction","bap1_library","external_library","external_direct")) {
      file <- paste0(label,field,".tsv")
      name <- paste(stage,file)
      checks[[name]] <- compare_sheet(file.path(out,current,file),file.path(ref,stage,file),name,
                  atol = 1e-9,rtol = 1e-9,hits = "pvalue",
                  signed = c("pearson","lo","hi","heldout_r2","mut_minus_ctrl","effect","ci_low","ci_high"))
    }
  }
}
write_checks(do.call(rbind,checks),"verification/rna/16q.tsv")
