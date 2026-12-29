# 24_normalization/peak_models.R
# Model the same filtered peak population under each library size.
# All data are fragment midpoint counts. A larger scale a makes the
# effective library smaller and the fitted normalized abundance larger.
source("24_normalization/bin_matrices.R")
peak_methods <- c("M1_depth","M2a_lab_tracks","M2b_lab_rule_fragments","M3_tmm_peaks",
  "M4a_tmm_bins10k","M4b_tmm_bins10k_peakfree","M5_median_ratio_bins10k",
  "M6a_unmarked_far100","M7_csif","M8_bound_IgG1_q0.01","M9a_invariant_heldout")

# Filtering sees the observed depth only. Using an alternative factor
# during filtering would make the peak family depend on the model.
peak_population <- function(counts,lib) {
  stopifnot(identical(colnames(counts),lib$name),all(colSums(counts)>0))
  group <- factor(lib$genotype,levels=c("ctrl","mut"))
  dates <- factor(lib$unit)
  cohort <- edgeR::DGEList(counts=counts,lib.size=lib$N)
  use <- edgeR::filterByExpr(cohort,group=group)
  list(counts=counts[use,,drop=FALSE],kept=use,units=lib,
       genotype=model.matrix(~group),unit_genotype=model.matrix(~dates+group))
}
fit_peaks <- function(population,scale,design) {
  size <- population$units$N*2^(-scale)
  model <- population[[design]]
  stopifnot(all(is.finite(size)),all(size>0),qr(model)$rank==ncol(model))
  y <- edgeR::DGEList(counts=population$counts,lib.size=size)
  y <- edgeR::estimateDisp(y,model)
  fit <- edgeR::glmQLFit(y,model)
  result <- edgeR::glmQLFTest(fit,coef=ncol(model))
  table <- as.data.table(edgeR::topTags(result,n=Inf,sort.by="none")$table)
  table[,call:=fcase(FDR<.05 & logFC>0,"up",FDR<.05 & logFC<0,"down",default="below_cutoff")]
  list(tested=table,design=model,effective_size=size,scale=scale,
       common_dispersion=y$common.dispersion)
}
summarize_calls <- function(table) {
  data.table(n_tested=nrow(table),up=sum(table$call=="up"),down=sum(table$call=="down"),
             median_logFC=median(table$logFC))
}

