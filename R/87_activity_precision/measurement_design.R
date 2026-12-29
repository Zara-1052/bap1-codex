# 87_activity_precision/measurement_design.R
# Define which measurements can share an error model. The fixed
# covariates are projected out before combining replicate moments.
source("87_activity_precision/date_measurements.R")
base_fields <- c("log_nref","fraction_covered","log_genes_bp","log_islands_bp","log_ntss",
                 "gc_frac","cac_number","cac_coverage","cc_number")
additional_fields <- c("P13_meanpc","P13_change","adult_meanpc","adult_change",
  "adult_k36me2_meanrank","adult_k36me2_response","P12_k27_raw","P12_k27_level",
  "adult_k27_raw","adult_k27_level","adult_k4_raw","adult_k4_level","adult_z_meanrank",
  "adult_z_response","adult_ring_raw","adult_ring_level","p12_exp","p12_delta")
response_terms <- c("U","u","A","a","O","R")
region_cases <- c("grid","control","adult","within","rich","neighbors","broad","rna_pairs",
                  "extra","cac","grid_B1","grid_B2")
element_cases <- c("peak","peak_ctrl","peak_both_ages","distal","peak_pair1","peak_pair2")
statistics <- c("slope","partial_r","delta","variance_x","covariance","std_effect")

# A design has a chromosome and position, one row per observation,
# observed predictors with explicit dates, outcomes and covariates.
make_design <- function(d,blocks,y,z,terms,model,within=FALSE,omit_day=FALSE) {
  chosen <- Filter(function(x) x$label %in% terms,blocks)
  raw <- date_design(chosen,midpoint=!model %in% c("control","peak_ctrl"),rna_pairs=model=="rna_pairs")
  marks <- raw$matrix
  controls <- as.matrix(z)
  storage.mode(controls) <- "double"
  outcome <- as.matrix(y)
  if (within) {
    neighborhood <- paste(d$chrom,d$start%/%1000000L)
    recenter <- function(v) {
      w <- as.matrix(center_within(v,neighborhood))
      colnames(w) <- colnames(v)
      w
    }
    marks <- recenter(marks)
    outcome <- recenter(outcome)
    controls <- recenter(controls)
  }
  stopifnot(all(is.finite(controls)),all(is.finite(outcome)),all(is.finite(marks)),
            nrow(outcome)==nrow(marks),nrow(outcome)==nrow(controls),nrow(outcome)==nrow(d),
            setequal(d$chrom,autosomes),setequal(raw$key$label,c(terms,paste0(terms,"_L"))))
  list(model=model,sites=d[intersect(c("chrom","start","ref"),names(d))],
       controls=controls,marks=marks,key=raw$key,outcome=outcome,terms=terms,omit_day=omit_day)
}
# Neighbors need at least four non-focal bins. The within-Mb test
# centers outcomes, assay changes and adjustments together. In the
# batch tests baseline control chemistry uses the other batch.
grid_design <- function(data,label) {
  d <- data$sites
  y <- data$outcomes
  terms <- response_terms
  keep <- rep(TRUE,nrow(d))
  fields <- base_fields
  if (label=="adult") terms <- c("U","A","O","R")
  if (label %in% c("extra","broad","cac","grid_B1","grid_B2")) fields <- c(fields,additional_fields)
  if (label %in% c("neighbors","broad")) {
    terms <- c(terms,"nbA","nba","nbO","nbR")
    keep <- d$neighbors>=4L
  }
  if (label=="rich") keep <- d$cov_count>=500L
  if (label=="within") {
    mb <- paste(d$chrom,d$mb)
    keep <- ave(rep(1L,nrow(d)),mb,FUN=sum)>=20L
  }
  if (label=="cac") {
    fields <- c(fields,"all_CAC_diff")
    y$CAC <- NULL
  }
  z <- d[fields]
  if (label %in% c("grid_B1","grid_B2")) {
    held <- as.integer(sub("^grid_B","",label))
    for (k in c("adult_T_ctrl","adult_H_ctrl","P12_T_ctrl","P12_H_ctrl")) {
      z[[k]] <- d[[paste0(k,3L-held)]]
      z[[paste0(k,"_sq")]] <- z[[k]]^2
    }
    y <- y[paste0("batch",held)]
  }
  result <- make_design(d[keep, ],subset_blocks(data$blocks,keep),y[keep, ,drop=FALSE],z[keep, ],terms,
                        label,label=="within",label %in% c("grid","extra","rna_pairs"))
  result$keep <- keep
  result
}
# Use the whole-peak chromatin signals and band-specific DNA. The
# distal sensitivity changes membership before any projection.
peak_design <- function(data,label) {
  d <- data$sites
  keep <- if (label=="distal") d$distal else rep(TRUE,nrow(d))
  y <- data$outcomes[!startsWith(names(data$outcomes),"batch")]
  z <- data$controls
  terms <- c("U","A","O")
  if (label=="peak_both_ages") terms <- c(terms,"u","a")
  if (startsWith(label,"peak_pair")) {
    held <- as.integer(sub("peak_pair","",label))
    y <- data$outcomes[paste0("batch",held,"_",c(band_labels,"shape"))]
    z <- cbind(z,data$other_age[substr(names(data$other_age),2,2)==as.character(3L-held)])
  }
  make_design(d[keep, ],subset_blocks(data$blocks,keep),y[keep, ],z[keep, ],terms,label,omit_day=label=="peak")
}
