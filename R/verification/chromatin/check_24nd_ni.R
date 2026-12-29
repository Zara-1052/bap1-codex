# The original review preserved per-sample totals and per-peak sums but
# no longer has the underlying verification matrices. Compare each
# separately reconstructed integer cell before proceeding to estimators.
# Coordinates, raw N and all classes must match exactly. Log2 subtraction
# and normalized sums have a binary64 tolerance of 1e-12.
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

d <- file.path(root,"independent")
for (name in c("gate_counts","peak_count_rule_check","track_totals","n6_p99",
               "n6_m2b_by_date","n6_pm1_first_pair")) {
  file <- paste0(name,".tsv")
  x <- read_section(file.path(d,file))
  y <- read_section(file.path(audit,file))
  keys <- switch(name,n6_m2b_by_date="unit",n6_pm1_first_pair=c("d_mut","d_ctrl"),"name")
  cont <- intersect(c("S","track_total"),names(x))
  compare_tables(paste0("24ni_",name),x,y,keys,cont,atol=1e-12,rtol=1e-12)
}
checked <- read_section(file.path(d,"matrices_checked.tsv"))
stopifnot(all(checked$different==0L),nrow(checked)==35L)
print(checked[,.(cells=sum(compared)),by=measure])
# The sorted verifier logged its original raw row counts and each of the
# eight class counts (including a zero placeholder for unreadable bins).
log <- readLines(file.path(base,"verify/logs/count_all.log"))
lines <- grep(" (adult|esc) [^ ]+ [0-9]+ [0-9]+.*\\[",log,value=TRUE)
observed <- rbindlist(lapply(lines,function(line) {
  line <- gsub("[,\\[\\]]","",line,perl=TRUE)
  fields <- strsplit(trimws(line)," +")[[1L]]
  data.table(name=fields[1L],system=fields[2L],mark=fields[3L],n_loaded=as.numeric(fields[4L]),
             n_kept=as.numeric(fields[5L]),N=as.numeric(fields[6L]),far=as.numeric(fields[7L]),
             hox=as.numeric(fields[8L]),class=class_names,count=as.numeric(fields[9:16]))
}))
counts <- read_section(file.path(d,"all_counts.tsv"))
summary <- melt(counts,id.vars=c("name","system","mark","n_loaded","n_kept","N","far","hox"),
                measure.vars=class_names,variable.name="class",value.name="count",variable.factor=FALSE)
compare_tables("24nd_all",summary,observed,c("name","class"))
# Check nonuniform mask handling separately from historical eligibility.
masks <- read_section(file.path(root,"igg_integrals.tsv"))
stopifnot(all(masks$different==0L),all(masks$historical_area==masks$integrated_area))
print(masks[,.(different=sum(different),area=sum(integrated_area)),by=track])
tmm <- read_section(file.path(d,"allmid_tmm.tsv"),"unit")
lines <- readLines(file.path(base,"verify/logs/tmm_allmid.log"))
for (method in c("peaks","readable_peaks")) {
  x <- tmm[rule==method][order(unit),S]
  recorded <- lines[if(method=="peaks") 2L else 3L]
  printed <- strsplit(trimws(recorded)," +")[[1L]]
  stopifnot(all(round(x,4L)==as.numeric(printed[2:4])),round(mean(x),4L)==as.numeric(printed[6L]))
}
cat("Both per-date TMM alternatives verified\n")

