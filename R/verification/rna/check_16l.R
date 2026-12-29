# From research/R run   Rscript verification/rna/check_16l.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna"
checks <- list()
for (stage in c("fans_provisional","fans_confirmed","TRAP_KD","current")) {
  prior <- if (stage == "current") ref else file.path(ref,"stages",stage)
  measured <- file.path(out,"stages",if (stage == "current") "TRAP_KD" else stage)
  for (name in c("qc","matrix")) {
    file <- paste0("nominal_pair_",name,".tsv")
    label <- paste(stage,file)
    checks[[label]] <- compare_sheet(file.path(measured,file),file.path(prior,file),label,exact = "exact_label_permutation_p")
  }
  file <- "provisional_nominal_block_agreement.tsv"
  label <- paste(stage,file)
  checks[[label]] <- compare_sheet(file.path(out,"tables",file),file.path(prior,file),label)
}
write_checks(do.call(rbind,checks),"verification/rna/16l.tsv")
