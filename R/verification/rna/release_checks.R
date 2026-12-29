# Check alternative GST definitions against the unmodified primary lab
# files and the two fresh replays. For 65gd and 65ge R objects, always
# use the corresponding independently produced chapter table.
source("verification/rna/exposure_checks.R")
source("65_gst_runs/gene_releases.R")
reference_root <- "verification/rna/iterations/gst"
assignments_folder <- file.path(reference_root,"handoffs")
local_folder <- file.path(reference_root,"local_review")
old_d <- file.path(old_runs,"results")
read_source <- function(folder,file) {
  d <- read.delim(file.path(folder,file),quote="",comment.char="",check.names=FALSE,
                  na.strings=c("NA","","nan"))
  for (name in names(d)[vapply(d,is.character,TRUE)]) {
    if (all(is.na(d[[name]]) | d[[name]] %in% c("True","False")))
        d[[name]] <- as.logical(d[[name]])
  }
  d
}
release_check <- function(label,d,old,keys=NULL,tol=1e-12) {
  compare_sheet(as.data.frame(d)[names(old)],old,label,key=keys,atol=tol,rtol=tol,
      hits=c("FDR","p_value","mecp2_nearest_fdr","mc_q","hmc_q"),signed=c("mc_diff","hmc_diff",
          "mecp2_mean_fold","mecp2_weighted_fold","mecp2_nearest_fold","Fold"))
}
