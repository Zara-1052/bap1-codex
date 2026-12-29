# From research/R in cleave run   Rscript verification/rna/check_16mn.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
test <- "/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results"
out <- "16_external_rna/stages"
checks <- list()
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD","current")) {
  prior <- switch(stage,implementation_check = test,current = ref,file.path(ref,"stages",stage))
  for (measure in c("exon","body","introns")) {
    use <- if (stage %in% c("TRAP_KD","current")) {
      if (measure == "exon") "TRAP_KD" else "fans_confirmed"
    } else stage
    for (field in c("bap1_correlations","bap1_directions","publisher_agreement","directional_enrichment")) {
      file <- paste0("full_",measure,"_",field,".tsv")
      label <- paste(stage,file)
      current <- file.path(out,use,file)
      checks[[label]] <- compare_sheet(current,file.path(prior,file),label,atol = 1e-9,rtol = 1e-9,
          signed = c("pearson","spearman","slope","mean_bap1","median_bap1","ci_low","ci_high","slope_low","slope_high"))
    }
  }
}
write_checks(do.call(rbind,checks),"verification/rna/16mn.tsv")
