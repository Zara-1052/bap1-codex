# From research/R after the connected-signal passes
# Rscript verification/rna/check_19p_signals.R
source("verification/rna/check_table.R")
out <- "19_long_genes/four_group"
version <- Sys.getenv("RNA_SIGNAL_VERSION","signals")
verify <- list()
for (branch in c("retained","fresh")) {
  original <- if (branch=="retained") out else "10_rna/requantified/four_group"
  connected <- file.path(out,if (branch=="retained") version else paste0(version,"_fresh"))
  stopifnot(identical(readRDS(file.path(original,"designs.rds")),readRDS(file.path(connected,"designs.rds"))))
  for (name in c("gene_weights.tsv","library_scores.tsv","four_rna_L1.tsv","four_rna_check.tsv")) {
    tag <- paste(branch,name)
    verify[[tag]] <- compare_sheet(file.path(connected,name),file.path(original,name),tag,
      atol=1e-9,rtol=1e-9,
      signed=c("estimate","lo","hi","adult_held","P11_P12","adult_minus_early",
               "lowM_lowK","lowM_highK","highM_lowK","highM_highK"))
  }
}
checks <- do.call(rbind,verify)
print(subset(checks,max_abs>0,select=c(table,field,max_abs)))
write_checks(checks,paste0("verification/rna/19p_",version,".tsv"))
