# From research/R in mariner_env   Rscript verification/rna/check_64_inputs.R
source("verification/rna/atac_checks.R")
checks <- list()
checks$idx <- compare64("idxstats_mapped.tsv",verify64)
checks$saf <- compare_sheet(read64("fullpeak.saf"),read64("fullpeak.saf.gz",verify64),
                            "SAF used by featureCounts",atol=0,rtol=0)
for (engine in c("reads","frags")) {
  file <- paste0("fc_",engine,".txt")
  checks[[engine]] <- compare64(paste0(file,".gz"),verify64,fc64,skip=1L,atol=0,rtol=0)
  checks[[paste(engine,"qc")]] <- compare64(paste0(file,".summary"),verify64,fc64,atol=0,rtol=0)
}
for (view in c("fullpeak","summit","bins10k")) {
  if (view!="bins10k") checks[[view]] <- compare64(paste0("universe_",view,"_autosomal.tsv.gz"))
  for (q in c(0,15)) {
    file <- paste0("counts_",view,"_q",q,".tsv.gz")
    checks[[file]] <- compare64(file,atol=0,rtol=0)
  }
}
checks$stats <- compare64("library_stats.tsv")
runs <- read64("runs.tsv")
y <- read64("runs.tsv",audit64)
runs$width_lt150[-1L] <- NA_integer_
for (col in c("pct_up","pct_down","pct_sig")) runs[[col]] <- round(runs[[col]],2)
runs$up_share_of_sig <- round(runs$up_share_of_sig,3)
runs$median_fold_all <- round(runs$median_fold_all,4)
stopifnot(all(endsWith(y$table,runs$source)))
checks$runs <- compare_sheet(runs[names(y)[-1L]],y[-1L],"five historical reports",atol=0,rtol=0)
print(c(library_cases=nrow(read64("library_stats.tsv")),saved_reports=nrow(runs)))
write_checks(do.call(rbind,checks),"verification/rna/64_inputs.tsv")
