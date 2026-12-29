# From research/R run   Rscript verification/rna/check_16j.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna/stages"
test <- "/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results"
checks <- list()
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  file <- "public_contrast_membership.tsv"
  old <- if (stage == "implementation_check") test else file.path(ref,"stages",stage)
  checks[[stage]] <- compare_sheet(file.path(out,stage,file),file.path(old,file),stage)
}
checks[["pre_slc"]] <- compare_sheet("16_external_rna/tables/public_contrast_membership_pre_slc.tsv",
                                  file.path(ref,"public_contrast_membership_pre_slc.tsv"),"pre_slc")
checks[["provisional"]] <- compare_sheet(file.path(out,"fans_provisional",file),
                                         file.path(ref,"public_contrast_membership_provisional.tsv"),"provisional")
checks[["current"]] <- compare_sheet(file.path(out,"TRAP_KD",file),file.path(ref,file),"current")
for (suffix in c("","_body")) {
  label <- paste0("published_fingerprint_summary",suffix)
  checks[[label]] <- compare_sheet(file.path(out,"fans_confirmed",paste0(label,".tsv")),
                                   file.path(ref,paste0(label,"_pre_slc.tsv")),label)
}
write_checks(do.call(rbind,checks),"verification/rna/16j.tsv")
