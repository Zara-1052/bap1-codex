# 85_region_review/regional_measurements.R
# Fixed 25 kb units. Preserve the earlier source-precision logs in
# 80e because equality of ranks and model splits can depend on them.
source("80_discordance/regional_design.R")
source("shared/precision.R")
region_review <- "85_region_review"
region_tables <- file.path(region_review,"tables")
review_fits <- file.path(region_review,"fits")
regional_keys <- c("chrom","start","end")
pilot_fields <- c("emseq_CC","emseq_CAC","wgbs_CC","wgbs_CAC")
read_review <- function(name) readRDS(file.path(region_tables,paste0(name,".rds")))
# Reattach the newly calculated sex and batch outcomes to the
# unaltered earlier screen. Before the inner restriction keep all bins.
review_panel <- function() {
  d <- regional_data()
  extra <- read_review("adult_changes")
  stopifnot(all(d[regional_keys]==extra[regional_keys]))
  d[setdiff(names(extra),regional_keys)] <- extra[setdiff(names(extra),regional_keys)]
  d
}
# All models in a comparison use the same eligible positions. PC1,
# histone predictors and RNA enter from the 80g design in genomic order.
review_design <- function(pilot=FALSE) {
  d <- model_input()
  extra <- read_review("adult_changes")
  stopifnot(all(d[regional_keys]==extra[extra$valid,regional_keys]))
  add <- setdiff(names(extra),c(regional_keys,"valid"))
  d[add] <- extra[extra$valid,add]
  if (pilot) {
    v <- read_review("pilot_omission")
    j <- match(paste(d$chrom,d$start),paste(v$chrom,v$start))
    stopifnot(!anyNA(j),!anyDuplicated(j))
    cols <- setdiff(names(v),c("chrom","start"))
    d[cols] <- v[j,cols]
    d <- d[complete.cases(d[pilot_fields]), ]
    stopifnot(all(is.finite(as.matrix(d[cols]))))
  }
  rownames(d) <- NULL
  d
}
