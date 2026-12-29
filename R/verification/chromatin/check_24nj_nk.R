# Verify all normalization estimators, offsets and class effects. Positive
# count sums and log ratios from small within-unit groups have a 5e-12
# absolute allowance. Check sign changes separately. A comparison
# of the tail alone could miss a different selected cohort,
# so also compare split counts preserved in the original console logs.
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

for (release in names(suffixes)) {
  for (name in c("library_scales","genotype_offsets_by_unit","genotype_offsets_summary",
                 "class_effects_by_unit","class_effects_summary")) {
    a <- read_section(table_file(root,name,release))
    b <- read_section(table_file(ref,name,release))
    keys <- switch(name,library_scales="name",
         genotype_offsets_by_unit=c("system","mark","method","unit"),
         class_effects_by_unit=c("system","mark","method","unit","cls"),
         c("system","mark","method"))
    fields <- setdiff(names(a),c(keys,"count","N","csif_QC","unit","system","mark","genotype"))
    thresholds <- if (name %in% c("class_effects_by_unit","genotype_offsets_by_unit"))
            setNames(rep(list(0),length(fields)),fields) else list()
    compare_tables(paste0("24nk_",release,"_",name),a,b,keys,fields,atol=5e-12,thresholds=thresholds)
  }
}
reports <- list.files(file.path(base,"logs"),pattern="[.]log$",full.names=TRUE)
archived <- unlist(lapply(reports,readLines,warn=FALSE),use.names=FALSE)
archived <- gsub("[\\[\\] ]","",grep("invariant bins per split",archived,value=TRUE),perl=TRUE)
line <- readLines("logs/chromatin/24nj.1.log")
record <- gsub(" ","",sub("invariant bins","invariant bins per split:",grep("invariant bins",line,value=TRUE)))
print(setdiff(record,archived))
stopifnot(length(record)==18L,all(record %in% archived))
cat("All 18 normalization split sets have matching counts\n")

