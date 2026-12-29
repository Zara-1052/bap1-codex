# Compare exact keys, membership, chromosome order and factor signs. The
# independent interval and binned routes use different accumulation orders.
# Positive totals are bounded by 2e-12 relative and log2 effects by 1e-12
# absolute. Verify the original printed factors at their stored precision.
library(data.table)
source("verification/chromatin/compare_printed.R")
source("shared/decimal_input.R")
source("shared/precision.R")
out <- "24_consumers/tables"
origin <- "../reviews/opus_audit/offset_consumers"
ref <- file.path(origin,"results")
proof <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
read_result <- function(folder,name,chars=character()) {
  table <- fread(file.path(folder,name),na.strings=c("NA",""),integer64="double",
                 colClasses=if (length(chars)) list(character=chars) else NULL)
  for (k in names(table)[vapply(table,is.character,TRUE)])
    set(table,i=which(table[[k]]==""),j=k,value=NA_character_)
  table
}

prior <- file.path(out,"historical")
chars <- c("batch","date","replicate")
compare_tables("24aa_totals",read_result(prior,"track_totals.tsv",chars),
   read_result(ref,"track_totals.tsv",chars),"track","autosomal_total",rtol=2e-12)
compare_tables("24ac_offsets",read_result(prior,"offsets_by_mark.tsv"),read_result(ref,"offsets_by_mark.tsv"),
   c("stage","mark","role","pairkey"),"offset_log2",atol=1e-12,thresholds=list(offset_log2=0))
compare_tables("24ac_direct",read_result(prior,"v1_totals.tsv",chars[-1L]),
               read_result(proof,"v1_totals.tsv",chars[-1L]),"track","autosomal_total",rtol=2e-12)
compare_printed("24ab_p99",read_result(out,"merged_p99.tsv"),read_result(ref,"merged_p99.tsv"),
               c("ctrl","mut"),"%.5g")
compare_printed("24ac_factors",read_result(prior,"v1_factors.tsv"),read_result(proof,"v1_factors.tsv"),
               c("set","pair"),"%.5f","log2_factor")
changes <- read_result(out,"offset_changes.tsv")
print(changes[abs(shift)>1e-12])
stopifnot(nrow(changes[abs(shift)>1e-12 & !(stage=="adult" & mark=="me3")])==0L)
# Regenerate the old HDF5 metadata with replay_24_28_grids.py.
# The numeric matrix omits the chromosome label in the header.
source_grids <- Sys.getenv("BAP1_SOURCE_BINS")
if (!nzchar(source_grids)) stop("See verification/chromatin/restored_grids/README.md")
path <- file.path(source_grids,"P12_ac_ctrl_230815_1.h5")
h5 <- reticulate::import("h5py",convert=FALSE)
handle <- h5$File(path,"r")
matrix <- reticulate::py_to_r(handle$attrs[["qc"]])
names <- strsplit(reticulate::py_to_r(handle$attrs[["qc_columns"]]),",",fixed=TRUE)[[1L]]
handle$close()
stopifnot(identical(names[1:5],c("chrom","n_intervals","n_bins","mean","f_zero")))
v <- read_h5(path,"chr19")
r_path <- file.path(Sys.getenv("BAP1_BINS","02_chromatin_signals/bins"),basename(path))
stopifnot(normalizePath(path)!=normalizePath(r_path))
stopifnot(identical(v,read_h5(r_path,"chr19")))
chroms <- paste0("chr",1:19)
# First the reader used alphabetical key order. The second try fixed
# chromosome order while retaining the incorrect fourth numeric column.
attempts <- c(matrix[match("chr19",sort(chroms,method="radix")),4L],matrix[19L,4L])
for (attempt in 1:2) {
  log <- readLines(file.path(logs,paste0("track_totals_attempt",attempt,"_failed.log")))
  observed <- as.numeric(sub("^.*float64[(]([^)]*)[)].*$","\\1",grep("^AssertionError",log,value=TRUE)))
  stopifnot(observed==attempts[attempt],abs(mean(v)-observed)>=1e-4*max(1,observed))
  cat("Attempt",attempt,"incorrect value",observed,"actual mean",mean(v),"\n")
}
stopifnot(abs(mean(v)-matrix[19L,3L])<1e-12)
cat("Both misplaced-column failures and the corrected mean were confirmed\n")
