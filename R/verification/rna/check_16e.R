# From research/R in cleave run   Rscript verification/rna/check_16e.R
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
out <- "16_external_rna/stages"
checks <- list()
for (stage in c("fans_provisional","fans_confirmed","TRAP_KD","current")) {
  source <- if (stage == "current") ref else file.path(ref,"stages",stage)
  measured <- file.path(out,if (stage == "current") "TRAP_KD" else stage)
  for (type in c("effects","samples","summary")) for (suffix in c("","_body")) {
    file <- paste0("published_fingerprint_",type,suffix,".tsv",if (type == "effects") ".gz" else "")
    label <- paste(stage,file)
    x <- read_check(file.path(measured,file))
    y <- read_check(file.path(source,file))
    names(y)[names(y) == "index"] <- "gene_id"
    key <- c("panel","selection",intersect(names(y),c("published_column","gene_id")))
    checks[[label]] <- compare_sheet(x,y,label,key,signed = c("logFC","reprocessed_log_cpm_effect"))
  }
}
write_checks(do.call(rbind,checks),"verification/rna/16e.tsv")
