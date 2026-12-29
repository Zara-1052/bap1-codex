# Rscript verification/rna/check_65_gaps.R from research/R in mariner_env
source("verification/rna/histone_checks.R")
source("64_atac/peak_intervals.R")
d <- read65("export_gaps.tsv")
lab <- read_bed("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
checks <- list()
for (name in c("cre","cre_closed")) {
  x <- d
  if (name=="cre_closed") x$start <- x$start-as.integer(grepl("default_summits",x$file))
  hit <- GenomicRanges::countOverlaps(bed_ranges(x),bed_ranges(lab))>0L
  checks[[name]] <- compare_sheet(data.frame(hit=d[[name]]),data.frame(hit),name,atol=0,rtol=0)
}
reports <- readRDS(file.path(tables65,"reports.rds"))
rows <- read65("export_matches.tsv")
actual <- rows[rows$exact==rows$distinct,]
for (i in seq_len(nrow(actual))) {
  row <- actual[i,]
  candidates <- reports[[row$report]]$data
  called <- candidates[candidates[[row$direction]],]
  path <- file.path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus",row$file)
  lab <- read_bed(path)
  expected <- setdiff(bed_key(called),bed_key(lab))
  observed <- d[d$file==row$file & d$run==row$report,]
  stopifnot(setequal(expected,bed_key(observed)),nrow(observed)==length(expected))
  cat(row$file,row$report,length(expected),"absent\n")
}
write_checks(do.call(rbind,checks),"verification/rna/65_gaps.tsv")
