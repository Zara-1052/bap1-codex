# Verify seven exact grouping definitions. Counts, nonzero and selected
# bins, dates, stored float32 values, and comparisons of identities must
# match exactly. The totals are different binary64 reduction trees over
# positive signal. Use 2e-12 relative and at most 1e-12 for log2 offsets.
library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}

source("shared/measurements.R")
src <- file.path(out,"independent")
for (file in list.files(src,pattern="^totals_.*[.]tsv$")) {
  x <- read_results(src,file,chars=c("batch","batch_alt"))
  y <- read_results(check,file,chars=c("batch","batch_alt"))
  continuous <- c("T_nonN","T_opusbins64","T_all",grep("^p99_",names(x),value=TRUE))
  compare_tables(paste0("24x_",sub(".tsv","",file)),x,y,"track",continuous,rtol=2e-12)
}
compare_tables("24y_offsets",read_results(src,"offsets_verify.tsv",chars="batch"),
               read_results(check,"offsets_verify.tsv",chars="batch"),
               c("set","total","scheme","batch"),"log2_offset",atol=1e-12,
               thresholds=list(log2_offset=0))
compare_tables("24y_library",read_results(src,"per_library.tsv",chars="batch"),
               read_results(check,"per_library.tsv",chars="batch"),
               c("set","track","total"),c("value","log2_vs_ctrl_mean"),atol=1e-12,rtol=2e-12)
compare_tables("24y_float",read_results(src,"float32_reproduction.tsv"),
               read_results(check,"float32_reproduction.tsv"),"track",
               c("float64_opusbins","rerun_opus","f32_over_f64","rerun_over_f64"),rtol=2e-12)
pair <- read_results(src,"float32_pair.tsv")
report <- grep("^H3K27ac",readLines(file.path(logs,"float32_check.log")),value=TRUE)
for (line in report) {
  a <- strsplit(line," ")[[1L]]
  index <- if (a[1L]=="H3K27acCtrl1.bw") "adult_ac_ctrl_all_1" else "adult_ac_mut_all_1"
  r <- pair[track==index]
  stopifnot(nrow(r)==1L,r$t32==float32(as.numeric(a[2L])),abs(r$t64/as.numeric(a[3L])-1)<2e-12,
            abs(r$ratio-as.numeric(a[4L]))<1e-12)
}
estimates <- read_results(src,"estimates.tsv",chars="date")
lines <- readLines(file.path(audit,"estimator_check.log"))
shown <- estimates[,sprintf("%s %s n=%dv%d log2_of_means=%+.4f mean_of_paired_log2=%+.4f",
            set,date,n,n,log2_of_means,mean_of_paired_log2)]
print(shown)
stopifnot(setequal(shown,grep("^adult_",lines,value=TRUE)))
cat("Both float32 accumulation paths and both date estimators verified\n")

