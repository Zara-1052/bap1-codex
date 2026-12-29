# Rscript from research/R. Paths and verification helpers for sections 65h–m.
source("verification/rna/histone_checks.R")
study <- "../reviews/opus_audit/crossmark_diffbind"
audit <- file.path(study,"results")
review <- file.path(study,"verify/results")
replay <- "verification/rna/iterations/65_cross"
cross <- "65_histones/02_crossmark/tables"
read_cross <- function(name,root=cross) read65(name,root)
rows65 <- function(name) read_cross(paste0(name,".tsv.gz"),file.path(replay,"row_checks"))
panels <- read.delim(file.path(cross,"panels.tsv"))
checks <- list()
check <- function(observed,expected,label,key=NULL,atol=1e-12,rtol=1e-12,...) {
  checks[[length(checks)+1L]] <<- compare_sheet(observed,expected,label,key=key,
                                                 atol=atol,rtol=rtol,...)
}
report_cross <- function(name) {
  report <- do.call(rbind,checks)
  file <- file.path("verification/rna",paste0("65_cross_",name,Sys.getenv("CHECK_SUFFIX",""),".tsv"))
  write_checks(report,file)
  print(head(report[order(-report$max_abs),c("table","field","max_abs","largest_key")],5))
}
# DPA and counts have no intrinsic dates. Metadata written as ISO text
# should be compared as dates even if fread promoted an IDate object.
as_date_strings <- function(d) {
  for (f in intersect(names(d),c("date","birth_date","collection_date"))) d[[f]] <- as.character(d[[f]])
  d
}
