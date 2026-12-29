# 86_chemical_balance/gene_pairs.R
# Pair the CA and CG readouts within the same gene. Keep the
# cross-sex and cross-batch comparisons separate from pooled metrics.
source("86_chemical_balance/pool_changes.R")
assay_roles <- list(male="female",female="male",batch1="batch2",batch2="batch1",
          CAC="all",CA_d_raw="all",CA_d_quantile="all",CA_edger_logFC="all",
          CA_d_subtract_lambda="all",CA_d_ols_lambda="all",CY_d_raw="all",log2FoldChange="all")
readout_pairs <- list(all=0:3,batch1=c(0L,2L),batch2=c(1L,3L),male=c(2L,3L),female=c(0L,1L))
gene_terms <- c("T","M","H","F","amount","composition")
gene_cohorts <- function(d) {
  list(all=rep(TRUE,nrow(d)),long=d$width>=50000L,
      isolated_long=d$width>=50000L & d$isolated,short=d$width<10000L,reciprocal=d$oppose)
}
# Return only jointly finite measurements. A different marker can
# change the support. Never rerank a subset of previously ranked values.
paired_measurements <- function(d,source,term) {
  if (source %in% names(readout_pairs)) {
    a <- pool_mean(d,"ca",readout_pairs[[source]])
  } else a <- d[[source]]
  b <- pool_mean(d,term,readout_pairs[[assay_roles[[source]]]])
  keep <- is.finite(a) & is.finite(b)
  data.frame(gene_id=d$gene_id[keep],chrom=d$chrom[keep],predictor=a[keep],effect=b[keep])
}
