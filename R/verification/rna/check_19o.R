# From research/R run   Rscript verification/rna/check_19o.R
source("verification/rna/check_table.R")
out <- "19_long_genes/tables"
ref <- "../investigations/long_genes/results"
checks <- lapply(c("gradient","correlations","libraries","slopes"),function(name) {
  file <- paste0("plotted_",name,".tsv")
  compare_sheet(file.path(out,file),file.path(ref,file),name,atol = 1e-9,rtol = 1e-9,signed = c("lo","hi","value","score"))
})
checks[[5]] <- compare_sheet(file.path(out,"component_thinning_draws.tsv"),
                             "verification/rna/19m_reference_draws.tsv","thinned_counts")
write_checks(do.call(rbind,checks),"verification/rna/19o.tsv")
