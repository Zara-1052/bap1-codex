# 29_contacts/contact_grid.R
# The Zic case and genome-wide P7 extension use the same 5 kb
# lab diagonals. Keep each library's balancing convention and the
# age-specific set of eligible pixels together. Stored bin IDs start at 0.
source("32_promoters/promoter_profiles.R")
source("shared/precision.R")
source("shared/decimal_input.R")
lab_maps <- "32_promoters/tables"
p7_tables <- "29_contacts/tables"
map_res <- 5000L
age_levels <- c("P13","adult")
map_schemes <- c("raw","vc","ice")
shifts <- c(-15L,-10L,-5L,5L,10L,15L)
# Section 32i calculated the curve in double precision. The original
# contact extension read a ten-significant-digit export through pandas.
# Recreate that file boundary without replacing the full-precision data.
lab_expected <- function() {
  path <- file.path(lab_maps,"expected_5kb.tsv.gz")
  d <- data.table::fread(path)
  rounded <- data.frame(expected=sprintf("%.10g",d$expected))
  d[,expected:=reparse_decimal(rounded)$expected]
  stopifnot(all(d$expected>0),!anyDuplicated(d,by=c("age","sample","method","chrom","distance_bp")))
  d
}
lab_weights <- function(stage,normalization) {
  path <- file.path(lab_maps,"contacts",paste0(stage,"_",normalization,"_weights.rds"))
  weights <- readRDS(path)
  stopifnot(all(weights[,all(start==(seq_len(.N)-1L)*map_res),by=chrom]$V1))
  weights
}
common_bins <- function() {
  for (stage in age_levels) for (normalization in map_schemes) {
    x <- lab_weights(stage,normalization)[,.(chrom,start,valid)]
    if (stage==age_levels[1] && normalization==map_schemes[1]) {
      common <- x
    } else {
      stopifnot(identical(x$chrom,common$chrom),identical(x$start,common$start))
      common[,valid:=valid & x$valid]
    }
  }
  split(common$valid,common$chrom)
}
lab_band <- function(stage,library,chr) {
  path <- file.path(lab_maps,"maps",paste(stage,library,paste0(chr,".rds"),sep="_"))
  counts <- readRDS(path)
  stopifnot(ncol(counts)==417L)
  counts
}
# Select one chromosome, sample and normalization. Rows were stored
# by lag. The first row corresponds to a within-bin pair.
distance_profile <- function(expected,stage,library,chr,normalization) {
  block <- expected[age==stage & sample==library & chrom==chr & method==normalization][order(distance_bp)]
  stopifnot(nrow(block)==417L,all(block$distance_bp==map_res*0:416))
  block
}
