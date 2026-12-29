# From research/R run   Rscript verification/rna/check_60n.R
source("verification/rna/check_table.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
keys <- list(mixture_weights = c("spec","library"),mixture_predictions = c("spec","panel"),
             mixture_marker_fit = c("spec","panel"),marker_transfer = c("fitted","scored","library"))
checks <- list()
for (kind in c("sum","mod")) for (name in names(keys)) {
  f <- paste0(name,"_",kind,".tsv")
  checks[[f]] <- compare_sheet(file.path(out,f),file.path(ref,f),f,key = keys[[name]],atol = 1e-9,rtol = 1e-9,
                               signed = c("delta","lo","hi","residual"))
}
write_checks(do.call(rbind,checks),"verification/rna/60n.tsv")
