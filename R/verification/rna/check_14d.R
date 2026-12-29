# From research/R run   Rscript verification/rna/check_14d.R
source("verification/rna/check_table.R")
files <- as.vector(outer(c("models","scores","background"),c("","_verified","_parent_id","_strict"),paste0))
checks <- lapply(files,function(name) {
  file <- paste0("signature_library_",name,".tsv")
  compare_sheet(file.path("14_perturbations/tables",file),
                file.path("../investigations/perturbation_rna/results",file),file,
                atol = 1e-9,rtol = 1e-9,signed = "mut_minus_ctrl")
})
write_checks(do.call(rbind,checks),"verification/rna/14d.tsv")
