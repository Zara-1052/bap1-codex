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
# Coordinates in the archival wide table were wrongly rounded if a
# single missing summit forced float conversion. Verify those historical
# values here and the integer version against the lab coordinates in 25w3.
dir <- file.path(out,"support")
r <- readRDS(file.path(dir,"peak_effects.rds"))
old <- take(reference,"ring1b_peaks_pair_effects.tsv.gz")
fields <- names(old)[vapply(old,is.double,TRUE)]
compare_printed("25ae_peak",r,old,"source_row","%.5g",quantities=fields)
calls <- take(dir,"call_support.tsv")
compare_printed("25ae_call",calls,take(reference,"ring1b_calls_pair_support.tsv"),
                c("call","subset"),"%.4f",grep("^(frac_dir|mean_clfc)",names(calls),value=TRUE))
compare_tables("25ae_refits",take(dir,"refit_overlap.tsv"),take(reference,"ring1b_refit_call_counts.tsv"),"design")
p <- take(dir,"before_refit.tsv")
record <- readLines(file.path(logs,"peaks_pairs_prelim.log"))
stopifnot(any(grepl("refit table absent",record)))
p <- p[c(1L,4L,2L,5L,3L)]
for (field in names(p)) {
  printed <- strsplit(grep(paste0("^",field," +"),record,value=TRUE)," +")[[1L]][-1L]
  now <- p[[field]]
  if (is.character(now)) stopifnot(identical(printed,now)) else
    stopifnot(all.equal(round(now,3),as.numeric(printed),check.attributes=FALSE)==TRUE)
}
corr <- take(dir,"pair_correlations.tsv")
for (path in c("peaks_pairs.log","peaks_pairs_prelim.log")) {
  rows <- readLines(file.path(logs,path))
  for (pop in unique(corr$population)) {
    i <- match(pop,trimws(rows))
    rows_at <- strsplit(trimws(rows[i+2:5])," +")
    matrix <- t(vapply(rows_at,function(z)as.numeric(z[-1]),numeric(4)))
    stopifnot(all(matrix==round(as.matrix(corr[population==pop,3:6]),3)))
  }
}
printed <- take(dir,"printed_coordinates.tsv.gz")
stopifnot(all(printed$printed_start==old$Summit_Start,na.rm=TRUE),
          all(printed$printed_end==old$Summit_End,na.rm=TRUE))
cat(sum(printed$shift!=0,na.rm=TRUE),"summit centres moved by premature display rounding.\n")
cat("Full-peak decisions and preliminary comparisons verified.\n")
