# 24p–q. Require exact track identities, proposed memberships, file paths,
# collections, skipped BigWigs, chromosome lengths and all bin counts.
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

for (label in c("sets","sets_joint","sets_proxy")) {
  name <- paste0(label,".tsv")
  read_set <- function(root) read_results(root,name,chars=c("batch","batch_sensitivity","replicate"))
  compare_tables(paste0("24p_",label),read_set(out),read_set(ref),c("set_id","track"))
}
skipped <- read_results(out,"skipped.tsv")
original <- grep("^skipped:",readLines(file.path(logs,"build_sets.log")),value=TRUE)
files <- sub(" .*","",sub("^skipped: ","",original))
stopifnot(!anyDuplicated(files),setequal(skipped$file,files))
print(skipped[, .N,by=reason])
mask <- read_results(out,"mask_counts.tsv")
label_log <- grep("nonN_bases=",readLines(file.path(logs,"readable_bins.log")),value=TRUE)
summary <- rbindlist(lapply(strsplit(label_log," "),function(v) {
  x <- as.numeric(sub("^.*=","",v[3:6]))
  data.table(chrom=v[2L],length=x[1L],bins=x[2L],nonN_bases=x[3L],readable=x[4L])
}))
comparison <- c("chrom","length","bins","nonN_bases","readable")
compare_tables("24q_readable",mask[,..comparison],summary,"chrom")
runs_log <- grep("^chr",readLines(file.path(audit,"nruns.log")),value=TRUE)
runs <- rbindlist(lapply(strsplit(runs_log," "),function(v) {
  data.table(chrom=v[1L],length=as.numeric(v[2L]),n_bases=as.numeric(v[5L]),runs=as.numeric(v[7L]))
}))
compare_tables("24q_runs",mask[,.(chrom,length,n_bases,runs)],runs,"chrom")
cat("Additional masked bins at aligned right ends",sum(mask$extra),"\n")

