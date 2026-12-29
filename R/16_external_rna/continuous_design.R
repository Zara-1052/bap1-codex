# 16_external_rna/continuous_design.R
# Common definitions for 16v–w. These analyses use a continuous external
# response at each gene, distinct from membership in a published list.
panels <- c("brd4","etv1","top1_2b")
pairs <- combn(panels,2,simplify = FALSE)
outcomes <- c("ac","enh","gene","enh_gene","PC1","ub","mc","hmc","total","share","exons")
baselines <- c("enh","gene","PC1","ac","atac","ub","exons","mc","hmc")
context <- c("log_length","density_log","normal_ex","P14_ex","P7_ex",
    "adult_GC_defined_specificity","P14_GC_defined_specificity","P7_GC_defined_specificity",
    "P7_diff2_vs_GCP_logFC","P14_defined_vs_diff2_logFC","adult_vs_P14_defined_logFC",
    "d8_enh","d14_enh","d8_gene","d14_gene","d4_signal","d8_signal","d14_signal",
    "wt_brd_signal","enh_touch","brd4_start","etv1_start","top1_start","etv1_body_start","top1_body_start",
    "normalTRAP_start","normalTRAP_exon")
effect_columns <- c("brd4_exon","etv1_exon","top1_2b_exon",
                    "etv1_lfc_full_body_pc1_median_centered","top1_2b_lfc_full_body_pc1_median_centered")
start_columns <- c("brd4_baseline","etv1_ctrl_exon_union","top1_2b_ctrl_exon_union","etv1_ctrl_body","top1_ctrl_body")
extract_effects <- function(data,feature) {
  # Brd4 is always exon-compatible TRAP. Only FANS can use whole bodies.
  fields <- if (endsWith(feature,"exons")) effect_columns[1:3] else effect_columns[c(1,4,5)]
  if (startsWith(feature,"pooled_")) fields <- paste0(fields,"_pooled")
  values <- as.matrix(data[fields])
  colnames(values) <- panels
  values
}
remove_context <- function(values,covariates) {
  x <- as.matrix(covariates)
  storage.mode(x) <- "double"
  centered <- sweep(x,2,colMeans(x),"-")
  sd <- sqrt(colMeans(centered^2))
  standardized <- sweep(centered[,sd > 0,drop = FALSE],2,sd[sd > 0],"/")
  design <- cbind(const = 1,standardized)
  decomp <- svd(design,nv = 0L)
  keep <- decomp$d > max(decomp$d)*max(dim(standardized))*.Machine$double.eps
  q <- decomp$u[,keep,drop = FALSE]
  residual <- values-q %*% crossprod(q,values)
  stopifnot(max(abs(crossprod(q,residual))) < 1e-6)
  residual
}

# Append the three differences to a matrix with the three panel columns.
with_differences <- function(values) {
  for (pair in pairs) {
    difference <- values[,pair[1]]-values[,pair[2]]
    values <- cbind(values,difference)
    colnames(values)[ncol(values)] <- paste(pair,collapse = "_minus_")
  }
  values
}
