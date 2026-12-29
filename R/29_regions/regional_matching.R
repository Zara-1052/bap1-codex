# 29_regions/regional_matching.R
# The score is a normal developmental measurement. The outcome
# is a laboratory Bap1 genotype contrast at the same positions.
source("29_regions/regional_measurements.R")
source("29_raw/summit_fragments.R")
regional_scores <- c("outer_P21mP7","outer_P21mP7_no_shared","outer_P21mP7_IP","outer_P21mP7_input",
       "outer_P21mP7_A","outer_P21mP7_B","outer_P21mP12","outer_P21mP12_IP","outer_P21","outer_P7",
       "outer_gap_P21","outer_gap_P21mP7","center_P21","center_P21mP7","near_P21mP7","near_P21",
       "near_gap_P21","near_gap_P21mP7")
regional_readouts <- c("Fold","ub_c","ub_d","ac_c","ac_d","atac_c","atac_d","pc_c","pc_d","rna_cov_change",
       "e_me3_c","e_me3_d","me3_c","me3_d","sum_c","sum_d","hmc_d","k36me2_d","ring_gain","relative_new",
       "cross","cross_both","center_P7","center_P21","center_P21mP7","near_P21","outer_P7","outer_P21",
       "outer_P21mP7","outer_P21mP7_input","outer_P21mP7_A","outer_P21mP7_B","center_P21mP7_ac",
       "center_P21mP7_k36","outer_gc","outer_cpg","outer_focal_me3_d","near_focal_me3_d","center_me3_d","outer_me3_d")
regional_extras <- c("outer_gc","outer_cpg","pc_c","outer_ub_c","outer_ub_d","outer_ac_c","outer_ac_d",
                     "outer_atac_c","outer_P21mP7_input","center_P21mP7_input")
trajectory <- c("center_P7","center_P21","center_P7_ac","center_P21_ac")
full_context <- c("e_me3_d","k36me2_d","e_ub_c","e_ub_d","e_ac_c","e_ac_d","rna_cov_change","pc_d")
regional_methods <- function(score) {
  methods <- c("unadjusted","local")
  if (score %in% c("outer_P21mP7","outer_P21mP7_no_shared","outer_P21","outer_P21mP12_IP"))
    methods <- c(methods,"regional","trajectory","full","baseline_A","baseline_B")
  methods
}
regional_covariates <- function(d,method) {
  if (method=="unadjusted") return(matrix(0,nrow(d),0L))
  x <- candidate_covariates(d,"loc","external")
  if (method=="local") return(x)
  columns <- regional_extras
  if (method!="regional") columns <- c(columns,trajectory)
  if (method=="full") columns <- c(columns,full_context)
  if (method %in% c("baseline_A","baseline_B")) {
    tag <- substring(method,nchar(method))
    columns <- c(columns,paste0(c("center_me3_c_","near_me3_c_","outer_me3_c_"),tag))
  }
  values <- cbind(x,as.matrix(d[,..columns]))
  stopifnot(!anyDuplicated(colnames(values)),all(is.finite(values)))
  values
}
regional_windows <- c("zero","center","near","outer","distant","far")
regional_inputs <- function() {
  d <- regional_sites("primary",c("center","near","outer"))
  external <- as.data.table(tsv_decimal(file.path(regional_root,"regional_age_sites.tsv.gz")))
  stopifnot(identical(d$landmark,external$landmark))
  d[,outer_gc:=external$outer_gc]
  d[,outer_cpg:=external$outer_cpg]
  d[,outer_P21mP7_no_shared:=external$outer_P7_corrected_no_shared]
  raw <- region_data(d,lab_tracks,regional_windows)
  measurements <- setNames(lapply(regional_windows,function(zone)pool_tiles(raw,zone)),regional_windows)
  valid <- measurements$center$valid & measurements$near$valid & measurements$outer$valid
  list(sites=d,values=measurements,valid=valid)
}
