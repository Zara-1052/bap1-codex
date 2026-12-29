# Historical peak overlap, placement and direct-count checks. From research/R.
source("verification/rna/histone_checks.R")
review <- "../reviews/histone_overlap"
archive <- file.path(review,"sources")
fixed <- file.path(review,"comparisons")
old <- file.path(review,"earlier")
final <- "../reviews/final/histone"
lab <- "/data2/rs_256/workdir"
run_folder <- file.path(lab,"overlap/runs")
overlap <- "65_histones/04_overlap/tables"
placement <- "65_histones/05_placement/tables"
direct <- "65_histones/06_development/tables"
reference <- "verification/rna/iterations/65_overlap"
placement_refs <- "verification/rna/iterations/65_placement"
read_o <- function(name,folder=overlap) read65(name,folder)
checks <- list()
check <- function(x,y,tag,key=NULL,...) {
  checks[[length(checks)+1L]] <<- compare_sheet(x,y,tag,key=key,...)
}
save_checks <- function(name) {
  d <- do.call(rbind,checks)
  path <- file.path("verification/rna",paste0("65_",name,Sys.getenv("CHECK_SUFFIX",""),".tsv"))
  write_checks(d,path)
  print(head(d[order(-d$max_abs),c("table","field","max_abs","largest_key")],5))
}
