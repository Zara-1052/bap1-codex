# Separate numerical tests for unrounded and formatted retention outputs.
source("verification/rna/check_table.R")
study <- "../reviews/opus_audit/genotype_sweep_chromatin"
original <- "verification/rna/iterations/63_original_full"
chapter <- "63_chromatin_identity"
tables <- file.path(chapter,"tables")
historical <- file.path(chapter,"historical")
read_tsv <- function(root,name) read.delim(file.path(root,paste0(name,".tsv")),
                    na.strings=c("","NA","NaN"),check.names=FALSE)
# Pandas converts integer columns containing missing values to binary64.
# Apply its printed format only to numbers known to be floating point.
printed <- function(d,digits=4L) {
  for (name in names(d)) if (is.double(d[[name]]) || name %in% c("cre_pairs","total_pairs")) {
    observed <- !is.na(d[[name]])
    d[[name]][observed] <- as.numeric(sprintf(paste0("%.",digits,"g"),d[[name]][observed]))
  }
  d
}
retention_check <- function(observed,expected,label,key=NULL,root_fields=character()) {
  looser <- intersect(names(expected),root_fields)
  exact <- setdiff(names(expected),looser)
  tests <- compare_sheet(observed[exact],expected[exact],label,key)
  if (length(looser)) {
    other <- c(key,looser)
    check <- compare_sheet(observed[other],expected[other],label,key,atol=1e-9,rtol=1e-9)
    tests <- rbind(tests,check[!check$field %in% key,])
  }
  tests
}
