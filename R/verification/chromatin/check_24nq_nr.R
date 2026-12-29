# The lower-tail fractions, read counts and labels are exact. Bound and
# slope arithmetic uses float64, with 5e-12 allowance following text
# conversions. Static turning point and QC fields must match exactly.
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

names <- list(m8_bound_windows="group",m8_bound_windows_list=c("chrom","start"),m8_quantile_profile="q",
             n4_bound_windows_selection=c("shape","selection"),csif_binsize=c("system","mark","bin","name","suffix"),
             csif_binsize_offsets=c("system","mark","suffix","bin","unit"),
             csif_verify=c("set","unit"),csif_bins_verify=c("mark","bin_kb","unit"),
             csif_turns_check=c("source","ID"))
for (label in names(names)) {
  name <- paste0(label,".tsv")
  secondary <- file.exists(file.path(audit,name))
  origin <- if (secondary) audit else ref
  fresh <- if (secondary) file.path(root,"independent") else root
  a <- read_section(file.path(fresh,name))
  b <- read_section(file.path(origin,name))
  # The original empty suffix is missing after CSV import.
  if ("suffix" %in% names(a)) {
    a[is.na(suffix),suffix:="main"]
    b[is.na(suffix),suffix:="main"]
  }
  fields <- setdiff(names(b)[vapply(b,is.numeric,TRUE)],c(names[[label]],"n","n_libraries_setting"))
  compare_tables(paste0("24n_",label),a,b,names[[label]],fields,atol=5e-12,
                 thresholds=if ("S" %in% fields) list(S=0) else list())
}
disagreement <- read_section(file.path(root,"independent/csif_block_differences.tsv"))
support <- read_section(file.path(root,"independent/csif_support.tsv"))
stopifnot(nrow(disagreement)==65L,sum(disagreement$source_keep!=disagreement$check_keep)==6L,
          all(disagreement$source_keep==disagreement$exact_keep),all(support$fallback==0L))
print(support)
# Recreate the other recorded diagnostic. Pandas summed float32 columns
# with Kahan compensation before dividing by the number of bins. Compare
# directly at the 65 boundary windows where classification could differ.
g <- readRDS(bin_file(root,"esc"))$kb
single <- function(v) {
  s <- 0
  err <- 0
  for (u in v) {
    adjusted <- float32(float32(u)-err)
    z <- float32(s+adjusted)
    err <- float32(float32(z-s)-adjusted)
    s <- z
  }
  float32(s/length(v))
}
g[,location:=start%/%10000L*10000L]
# Join the block start with every constituent 1 kb location.
selected <- g[disagreement[,.(chrom,location=start)],on=.(chrom,location)]
computed <- selected[,.(rf=single(rf)),by=.(chrom,location)]
stopifnot(all(computed$rf>=.5))
print(disagreement[source_keep!=check_keep])
cat("The six discrepant low-precision regions are all exactly half readable\n")

