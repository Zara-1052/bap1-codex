# From research/R in mariner_env   Rscript verification/rna/check_61q.R
source("verification/rna/state_tables.R")
checks <- list(check61("matched_range.tsv",fitted=TRUE),check61("matched_marker_limits.tsv",fitted=TRUE))
for (kind in c("control","reference")) for (suffix in c("","_profiles","_libraries")) {
  name <- paste0("match_",kind,suffix,".tsv.gz")
  a <- read61(paste0("model_",name))
  b <- read61(name,archived61)
  checks[[name]] <- check61(paste0("input_",name),a,b,fitted=TRUE)
}
write_checks(do.call(rbind,checks),"verification/rna/61q.tsv")
