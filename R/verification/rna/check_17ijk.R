# From research/R in cleave run   Rscript verification/rna/check_17ijk.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna"
trial <- "/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results"
checks <- list()
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  folder <- if (stage == "implementation_check") trial else file.path(ref,"stages",stage)
  use <- if (stage == "TRAP_KD") "fans_confirmed" else stage
  files <- paste0("raw_fans_bap1_gradient_",c("common.tsv.gz","correlations.tsv","library_scores.tsv"))
  if (use == "fans_confirmed") files <- c(files,paste0("gradient_control_",
                                     c("decomposition","library_scores","qc_correlations"),".tsv"))
  for (file in files) {
    label <- paste(stage,file)
    checks[[label]] <- compare_sheet(file.path(out,"stages",use,file),file.path(folder,file),label,
        atol = 1e-9,rtol = 1e-9,hits = c("pvalue","padj"),signed = c("effect","ci_low","ci_high","pearson","spearman"))
  }
}
for (file in paste0("coverage_bap1_intronic_",c("joined.tsv.gz","correlations.tsv","exon_difference.tsv"))) {
  checks[[file]] <- compare_sheet(file.path(out,"tables",file),file.path(ref,file),file,atol = 1e-9,rtol = 1e-9,
                                 signed = c("difference","ci_low","ci_high","pearson","spearman"))
}
write_checks(do.call(rbind,checks),"verification/rna/17ijk.tsv")
