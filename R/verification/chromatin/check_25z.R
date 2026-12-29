source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Same DESeq2 version and 15-significant-digit archival tables.
# Compare all probabilities relatively (also for very small values)
# and demand exact call decisions, reference assignments and model rows.
quantity <- c("log2FC","pvalue","padj")
bounds <- list(log2FC=0,padj=.05)
spec <- c("design","norm","counts")
r <- take(models,"refit_effects.tsv.gz")
columns <- c("peak",spec,quantity)
compare_tables("25z1_effects",r[,..columns],read_effects(file.path(diffbind,"deseq2_refits.tsv.gz")),
               c("peak",spec),quantity,rtol=6e-15,thresholds=bounds)
compare_tables("25z1_calls",take(models,"refit_calls.tsv"),take(diffbind,"deseq2_refit_counts.tsv"),spec)

history <- file.path(models,"historical")
early <- take(history,"earlier_effects.tsv.gz")
cols <- setdiff(columns,"counts")
previous <- c(truncated="deseq2_refits_truncated_normalized_scores.tsv",
              parametric="deseq2_refits_attempt3_parametric_fit.tsv")
for (label in names(previous)) {
  compare_tables(paste0("25z2_",label),early[version==label,..cols],
                 read_effects(file.path(superseded,previous[label])),c("peak","design","norm"),
                 quantity,rtol=6e-15,thresholds=bounds)
}
stopifnot(grepl("differing number of rows: 0, 17176",readLines(file.path(history,"missing_field.txt")),fixed=TRUE))
calibration <- readRDS(file.path(history,"calibration.rds"))
print(lapply(calibration,function(x)c(x$up,x$down)))
stopifnot(all(c(calibration[[1]]$up,calibration[[1]]$down)==c(593,494)),
          all(c(calibration[[2]]$up,calibration[[2]]$down)==c(789,1061)))
for (file in c("refits.rds","historical/earlier.rds","direct.rds")) {
  fits <- readRDS(file.path(models,file))
  for (i in seq_along(fits$models)) {
    f <- fits$models[[i]]
    spec <- fits$summary[i]
    stopifnot(identical(rownames(f$design),names(f$sf)),all(f$sf>0),f$contrast[1] %in% c("cond","group"),
              spec$up==sum(f$value$padj<.05 & f$value$log2FC>0,na.rm=TRUE),
              spec$down==sum(f$value$padj<.05 & f$value$log2FC<0,na.rm=TRUE),
              qr(f$design)$rank==ncol(f$design))
  }
  cat(file,length(fits$models),"full-rank explicit contrasts and positive offsets.\n")
}
key <- c("design","counts","norm")
depth <- take(models,"all_depths.tsv")[design!="3rep_strict_autosomes"]
versions <- c(mapped="refit_check.tsv",all="refit_check_libsize_all.tsv",dedup="refit_check_libsize_dedup.tsv")
for (tag in names(versions)) {
  d <- depth[depth==tag | norm=="rle",!c("depth","matched")]
  compare_tables(paste0("25z3_",tag),d,take(review,versions[tag]),key)
}
compare_tables("25z3_matched",take(models,"direct_summary.tsv")[design!="3rep_strict_autosomes"],
               take(review,"refit_summary.tsv"),key)
print(take(models,"direct_summary.tsv")[startsWith(design,"3rep")])
cat("Verified direct counts through all reported size factors and calls. The original direct individual fit tables were not retained.\n")
