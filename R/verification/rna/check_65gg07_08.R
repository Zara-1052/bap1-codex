# Rscript verification/rna/check_65gg07_08.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
checks <- list()
checks$detail <- compare_audit("GST_no_mC_legacy_candidates.tsv.gz",by="gene",
            hits=c("mc_q","hmc_q","nearest_fdr","mecp2_nearest_fdr","mc_qvalue"))
checks$summary <- compare_audit("GST_no_mC_count_model_summary.tsv")
checks$or <- compare_audit("GST_no_mC_K119ub_OR.tsv",tol=1e-8)
file <- "GST_no_mC_count_reanalysis.tsv"
eq <- query_genes(file)
stored <- names(eq)[vapply(eq,is.double,TRUE) & !startsWith(names(eq),"edge_q_")]
# The downstream comparison read the ten significant digits retained
# by counts/equivalence.py. The unrounded check follows separately.
printed <- print_fields(eq,10,stored)
checks$counts <- compare_audit(file,printed,by=c("name","chrom","start","end"),
            tol=1e-12,hits=grep("_q",names(printed),value=TRUE))
full <- audit_data(file)
for (field in stored) {
  stopifnot(identical(is.na(full[[field]]),is.na(eq[[field]])))
  use <- which(is.finite(full[[field]]))
  half <- .5*10^(floor(log10(abs(full[[field]][use])))-9)
  error <- abs(eq[[field]][use]-full[[field]][use])
  if (any(error>half+1e-15)) stop("Decimal disagreement ",field)
}
finish_gst(checks,"g07_08")
finish_arrays(list(tails("candidate Fisher probabilities",query_genes("GST_no_mC_K119ub_OR.tsv")$fisher_p,
    audit_data("GST_no_mC_K119ub_OR.tsv")$fisher_p)),"g07_08_tails")
