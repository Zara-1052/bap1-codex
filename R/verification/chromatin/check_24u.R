# The first, three-BAM check and the expanded five-BAM check are both
# compared exactly at their printed precision. The original archived
# console output contains no full-precision per-bin observations.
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

x <- read_results(out,"depth_check.tsv")
base_order <- c("mapped_reads","autosomal_mapped","chr19_reads","RPKM_scale","fitted_scale",
                "fitted_over_RPKM","max_abs","fraction_exact","rnorm_base_median","rnorm_base_total")
step_order <- c("N_prime_from_vmin","N_prime_over_N_bam","integer_multiple_frac",
                "r_implied_bam","sum_bam_over_implied")
for (version in c("depth_check_attempt1","depth_check")) {
  lines <- readLines(file.path(logs,paste0(version,".log")))
  rows <- grep("\t",lines,value=TRUE)
  comparisons <- rbindlist(lapply(strsplit(rows,"\t"),function(record) {
    sample <- x[label==record[2L]]
    stopifnot(nrow(sample)==1L)
    names <- if (startsWith(record[3L],"N_prime_from_vmin")) step_order else base_order
    printed <- sub("^[^=]*=","",record[-c(1L,2L)])
    full <- unlist(sample[,..names],use.names=FALSE)
    precision <- ifelse(grepl("[.]",printed),nchar(sub(".*[.]","",printed)),0L)
    computed <- mapply(function(n,v) sprintf("%.*f",as.integer(n),v),precision,full,USE.NAMES=FALSE)
    data.table(label=record[2L],field=names,printed=printed,computed=computed,full=full,
               matches=printed==computed)
  }))
  fwrite(comparisons,file.path("verification/chromatin/fields",paste0("24u_",version,".tsv")),sep="\t")
  if (!all(comparisons$matches)) print(comparisons[!matches])
  stopifnot(all(comparisons$matches),nrow(comparisons)==if(version=="depth_check")75L else 30L)
  cat(version,nrow(comparisons),"depth statistics matched\n")
}

