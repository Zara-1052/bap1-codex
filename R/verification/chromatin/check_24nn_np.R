# Distinct field names and sample IDs are exact. Printed 15-digit
# R exports and binary64 ratios allow 5e-12 absolute error. The four-date
# carry-over correlations use 5e-11 because of two prior centering steps.
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

table_pairs <- list(adult_offsets=c("mark","method"),adult_ub_depth_effects=c("mark","cls"),
       esc_recomputed=c("mark","method"),per_library_background_scales="name",
       duplicate_background_diffs=c("mark","unit","genotype"),n2_tallies="set",
       esc_benchmark=c("mark","method","unit"),esc_null_control_k36=c("mark","method","unit"),
       adult_offsets_by_date=c("mark","method","unit"),adult_offset_consistency=c("mark","method"),
       cross_mark_shared_dates=c("date","method"),ecoli_vs_methods="method")
for (tag in names(table_pairs)) {
  verifier <- file.exists(file.path(audit,paste0(tag,".tsv")))
  original <- if (verifier) audit else ref
  destination <- if (verifier) file.path(root,"independent") else root
  file <- paste0(tag,".tsv")
  x <- read_section(file.path(destination,file))
  y <- read_section(file.path(original,file))
  discrete <- c(table_pairs[[tag]],"N","n","n_pos","run","system","mark","name","genotype","unit","libs")
  fields <- setdiff(names(x),c(discrete,grep("_n_neg$",names(x),value=TRUE)))
  tol <- if (tag=="ecoli_vs_methods") 5e-11 else 5e-12
  compare_tables(paste0("24nn_",tag),x,y,table_pairs[[tag]],fields,atol=tol,
                 thresholds=if("S"%in%fields)list(S=0) else list())
}
# The archived two-key headers are represented as mark__unit in R.
for (tag in c("esc_benchmark_wide","adult_offsets_wide")) {
  name <- paste0(tag,".tsv")
  file <- file.path(ref,name)
  header <- strsplit(readLines(file,n=2L),"\t")
  keys <- c("method",paste(header[[1L]][-1L],header[[2L]][-1L],sep="__"))
  y <- fread(file,skip=3L,header=FALSE,col.names=keys,na.strings=c("NA",""))
  compare_tables(paste0("24np_",tag),read_section(file.path(root,name)),y,"method",keys[-1L],atol=5e-12)
}

