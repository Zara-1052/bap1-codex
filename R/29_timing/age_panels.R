# 29_timing/age_panels.R
# Assemble adult K36 exposures for comparisons at two ages.
source("29_raw/summit_fragments.R")
source("29_k36/replicate_panels.R")
timing_root <- "29_timing/tables"
age_labels <- c("P12","adult")
timing_cohort <- function() readRDS(file.path(timing_root,"broad_panel.rds"))
# Each stage uses the four verified collection numbers. Physical
# order in the plotted adult tracks differs from library number.
age_tracks <- function(age) {
  names <- c(track_key(age,"me3","ctrl"),track_key(age,"me3","mut"))
  stopifnot(length(names)==8L)
  if (age=="adult") {
    mutual <- fread("29_polycomb/tables/support/plot_best.tsv")[mark=="me3"][order(condition,sheet_rep)]
    names <- names[c(2,1,3,4,6,5,7,8)]
    stopifnot(all(mutual$reciprocal & mutual$genotype_matches),identical(names,mutual$plot))
  } else {
    matching <- fread("29_polycomb/tables/bam/fragment_identity.tsv")[assay=="early"]
    best <- unique(matching[order(-rho)],by="key")[order(key)]
    stopifnot(min(best$rho)>.9,identical(names,best$track))
  }
  names
}

# Begin with the adult location model. The P12 H3K27me3 response
# is an outcome here. Remove even its control level from the primary
# adjustment. Add only the stated P12 halves as sensitivity checks.
timing_design <- function(d,rule) {
  x <- candidate_covariates(d,"loc","k36me2_d")
  x <- x[,!grepl("e_me3",colnames(x)),drop=FALSE]
  stopifnot(!any(grepl("me3",colnames(x))))
  add <- c("k36_baseline","tri_baseline")
  balance <- startsWith(rule,"balance_")
  if (rule %in% c("early_marks","RNA") || balance) add <- c(add,"e_ub_c","e_ub_d","e_ac_c","e_ac_d")
  if (rule=="RNA" || balance) add <- c(add,"rna_baseline","pc_c","z_c","f_ac_c","f_ub_c")
  if (balance) {
    if (rule!="balance_B") add <- c(add,"A_ctrl","A_diff")
    if (rule!="balance_A") add <- c(add,"B_ctrl","B_diff")
  }
  for (name in add) {
    v <- d[[name]]
    x <- cbind(x,v)
    colnames(x)[ncol(x)] <- name
    if (name %in% c("k36_baseline","tri_baseline","A_ctrl","A_diff","B_ctrl","B_diff")) {
      # P12 half means were stored as float32 before squaring in
      # the historical design. Preserve their squared precision.
      value <- if (startsWith(name,"A_") || startsWith(name,"B_")) float32(v^2) else v^2
      x <- cbind(x,value)
      colnames(x)[ncol(x)] <- paste0(name,"_sq")
    }
  }
  stopifnot(all(is.finite(x)),!anyDuplicated(colnames(x)))
  x
}
