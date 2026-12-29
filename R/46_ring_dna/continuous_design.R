# 46_ring_dna/continuous_design.R
# Scope, variables and folds for estimating two marker associations
# without requiring a differential call. All windows refer to the summit.
response_names <- c("total","mc","hmc","flank_total","flank_mc","flank_hmc","young_total")
protein_names <- c("ub","ring")
continuous_groups <- function(x) {
  h <- x$panel=="ub"
  r <- x$panel=="ring"
  tested <- x$ring_direction!="none"
  gain <- x$ub_direction=="gain"
  near <- !is.na(x$gene_rna) & x$tss_dist_coding<=20000
  list(RING=r,H2A=h,H2A_gain=h & gain,H2A_gain_tested=h & gain & tested,
    H2A_gain_other=h & gain & x$ring_direction=="other",
    H2A_gain_inactive=h & gain & tested & !x$ctrl_ac,
    H2A_gain_active=h & gain & tested & x$ctrl_ac,
    RING_other=r & x$ub_direction=="other" & x$ring_direction=="other",
    RING_gene=r & near,H2A_gene=h & near)
}
# Select controls from the indicated half. The corresponding outcome
# is the mutant minus control percentage in the other half.
continuous_variables <- function(stage,source,select,near_gene) {
  dna <- character()
  for (age in c("P12","adult")) for (window in c("core","flank"))
    dna <- c(dna,paste(window,age,c("total","hmc"),paste0("B",select),"c",sep="_"))
  prior <- c("log_tss","log_coding","log_cgi","log_cpg","gc","visible_200","visible_500",
    "visible_2000","P20","P21","P7","P14","P10","near_P12_ac_c","near_P12_me3_c","near_P12_ub_c",dna)
  initial <- c(prior,paste0("near_adult_",c("ac","atac","me3","k36me2","z"),"_c"))
  marker <- switch(source,
    all=c("near_adult_ub_d","q30_near_primary_d"),
    track=c("near_adult_ub_d","near_adult_ring_d"),
    unique=c("near_adult_ub_d","unique_near_primary_d"),
    earlier=c("near_adult_ub_d","q30_near_earlier_batch_d"),
    split0=c("near_adult_ub_0_d","q30_near_primary_d"),
    split1=c("near_adult_ub_1_d","q30_near_earlier_batch_d"))
  # For the source-exchange check, take the control level of each mark
  # from the opposite group of libraries.
  if (source=="split0") initial <- c(initial,"near_adult_ub_1_c","q30_near_earlier_batch_c")
  if (source=="split1") initial <- c(initial,"near_adult_ub_0_c","q30_near_primary_c")
  changes <- paste0("near_adult_",c("ac","atac","me3","k36me2","z","zac"),"_d")
  broad <- c("pc_adult_c","pc_adult_d","cov_log","cov_change","near_100_change","near_500_change")
  if (near_gene) broad <- c(broad,"gene_base","gene_rna","gene_se")
  predictors <- switch(stage,early=prior,baseline=initial,post=c(initial,changes),extended=c(initial,changes,broad))
  target <- paste0(c("core_adult_total","core_adult_mc","core_adult_hmc","flank_adult_total",
                     "flank_adult_mc","flank_adult_hmc","core_P12_total"),"_B",3-select,"_d")
  stopifnot(!length(intersect(c(marker,target),predictors)))
  list(x=predictors,marker=marker,y=target)
}
