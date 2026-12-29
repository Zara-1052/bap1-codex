# Compare ordered lab, pileup and variant records from sections 65n–r.
source("verification/rna/histone_checks.R")
study <- "../reviews/opus_audit/seacr_adult"
audit <- file.path(study,"results")
review <- file.path(study,"verify/results")
replay <- "verification/rna/iterations/65_adult"
adult <- "65_histones/03_adult/tables"
cm <- "../reviews/opus_audit/coverage_matrix"
read_adult <- function(name,folder=adult) {
  d <- read65(name,folder)
  for (field in intersect(names(d),c("date","lab_date","lib_date","modified")))
    d[[field]] <- as.character(d[[field]])
  d
}
checks <- list()
check <- function(x,y,label,key=NULL,...) {
  checks[[length(checks)+1L]] <<- compare_sheet(x,y,label,key=key,...)
}
evidence <- function(name) {
  results <- do.call(rbind,checks)
  file <- file.path("verification/rna",paste0("65_adult_",name,Sys.getenv("CHECK_SUFFIX",""),".tsv"))
  write_checks(results,file)
  print(head(results[order(-results$max_abs),c("table","field","max_abs","largest_key")],4))
}
