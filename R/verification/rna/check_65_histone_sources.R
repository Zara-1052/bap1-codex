# Rscript verification/rna/check_65_histone_sources.R. Validate original
# and relocated sources, including every row in the two audit manifests.
source("verification/rna/overlap_checks.R")
paths <- c(file.path(review,c("sources/archive_sources.tsv","earlier/inputs.tsv",
  "comparisons/inputs.tsv","comparisons/detail_inputs.tsv","controls/inputs.tsv",
  "controls/count_sources.tsv")),file.path(final,c("inputs.tsv","pair_sources.tsv")))
hash <- function(file) {
  if (!file.exists(file)) return(NA_character_)
  digest::digest(file,file=TRUE,algo="sha256")
}
memo <- new.env(parent=emptyenv())
receipt <- function(file) {
  if (!exists(file,memo,inherits=FALSE)) memo[[file]] <- hash(file)
  memo[[file]]
}
capture <- function(file) {
  d <- read.delim(file,colClasses="character",check.names=FALSE)
  name <- if ("path" %in% names(d)) d$path else d$source
  p <- ifelse(startsWith(name,"/"),name,file.path(review,name))
  current <- vapply(p,receipt,character(1))
  saved <- p
  saved[endsWith(p,"/regioneReloaded.R")] <- "../paper/sources/regioneReloaded.R.txt"
  saved[endsWith(p,"HM_crosswise_8x8_fullpeak_combined.csv")] <- file.path(archive,"adult_candidate.csv")
  saved[endsWith(p,"HM_crosswise_8x8_fullpeak_log2OR_heatmap.pdf")] <- file.path(archive,"adult_candidate.pdf")
  recovered <- vapply(saved,receipt,character(1))
  index <- is.na(current) | current!=d$sha256
  data.frame(manifest=file,path=name,recorded=d$sha256,current,used=saved,
      recovered,bytes=file.size(saved),expected_bytes=as.numeric(d$bytes),changed=index,
      consistent=!is.na(recovered) & recovered==d$sha256 & file.size(saved)==as.numeric(d$bytes),row.names=NULL)
}
sources <- do.call(rbind,lapply(paths,capture))
write_precise(sources,file.path("verification/rna",paste0("65_histone_sources",Sys.getenv("CHECK_SUFFIX",""),".tsv")))
print(sources[sources$changed,c("manifest","path","used","consistent")])
stopifnot(all(sources$consistent))
# Original file integrity, independently of the lab source tree.
sums <- readLines(file.path(review,"SHA256SUMS"))
original <- sub("^[[:xdigit:]]+[ ]+[*]?","",sums)
correct <- substr(sums,1,64)
reference <- file.path(review,original)
check(data.frame(path=original,sha=vapply(reference,receipt,character(1))),
      data.frame(path=original,sha=correct),"histone overlap original file hashes")
# The earlier driver and the stored output used the same names in
# the current and initial count report. Current timestamps may differ.
a <- readLines(file.path(review,"versions_initial.log"))
b <- readLines(file.path(review,"versions.log"))
check(data.frame(line=a),data.frame(line=b),"two versions logs")
save_checks("histone_integrity")
