# From research/R in mariner_env   Rscript verification/rna/check_61p.R
source("verification/rna/state_tables.R")
experiments <- strsplit(Sys.getenv("ATAC_MATCH","reference,control,sensitivity"),",")[[1]]
for (kind in experiments) {
  prefix <- paste0("match_",kind)
  files <- paste0(prefix,c("","_balance","_profiles","_libraries"),".tsv.gz")
  checks <- lapply(files,check61,fitted=TRUE)
  ordered <- read61(paste0(prefix,"_weights.rds"))
  archived <- read61(paste0(prefix,"_weights.parquet"),archived61)
  retained <- ordered[ordered$fit_id %in% archived$fit_id,]
  checks$weights <- check61(paste0(prefix,"_weights"),retained,archived,fitted=TRUE)
  write_checks(do.call(rbind,checks),paste0("verification/rna/61p_",kind,".tsv"))
}
