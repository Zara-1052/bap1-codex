# Exact p99, support counts, depth labels, QC, turn coordinates and
# rounding decisions. R factors printed at 15 significant digits allow
# 5e-12 absolute error (double precision log and TMM reductions).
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

low <- read_section(file.path(root,"independent/p99_low_depth.tsv"))
compare_tables("24ne_low",low,read_section(file.path(audit,"p99_low_depth.tsv")),c("set","name"))
for (release in names(suffixes)) {
  a <- read_section(table_file(root,"lab_percentile",release))
  b <- read_section(table_file(ref,"lab_percentile",release))
  variables <- intersect(names(a),c("frac_bins_at_p99","a_lab_frag","a_lab_track"))
  compare_tables(paste0("24nf_",release),a,b,"name",variables,atol=5e-14)
  x <- read_section(table_file(root,"r_factors",release))
  y <- read_section(table_file(ref,"r_factors",release))
  compare_tables(paste0("24ng_",release),x,y,"name",grep("^a_M",names(x),value=TRUE),atol=5e-12)
}
masks <- read_section(file.path(root,"mask_sensitivity.tsv"))[system=="adult"]
stopifnot(all(masks$p99_cov_historical==masks$p99_cov_clipped),
          all(masks$p99_cov_historical==masks$p99_cov_lab_end))
cat("All",nrow(masks),"p99 values unchanged after mask clipping and the alternate end convention\n")
for (path in list.files(file.path(root,"turns"),full.names=TRUE)) {
  turns <- readRDS(path)$turns
  cat(basename(path),"alternate last turn used",sum(turns$fallback),"of",nrow(turns),"\n")
  stopifnot(all(turns$corrected_slope==turns$SLOPE))
}

