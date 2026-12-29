# Rscript verification/rna/check_65gg18c.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
ref <- "verification/rna/iterations/gst/gene_models"
lab <- read4("65gg18_lab.tsv",gst_checks)
tied <- query_genes("auc_pairs.tsv")
orders <- query_genes("auc_orders.tsv")
unrounded <- query_genes("predictor_fits.rds")
evidence <- query_genes("audit_predictions.rds")
sets <- list()
for (label in tied$model) {
  d <- evidence[[label]]
  x <- unrounded[[label]]$original
  idx <- match(d$gene,x$gene)
  key <- d$first
  y <- d$target
  # Direct comparison of case x control scores within each tied group.
  # Credit half a win for every exactly equal score.
  credit <- function(s) {
    stopifnot(length(s)==length(y),all(is.finite(s)))
    groups <- split(seq_along(s),key)
    sum(vapply(groups,function(g) {
      crossing <- outer(s[g][y[g]],s[g][!y[g]],"-")
      sum(sign(crossing))*.5
    },numeric(1)))
  }
  e <- credit(x$probability[idx])
  exact <- credit(d$fit$linear)
  old <- lab[lab$model==label,]
  z <- tied[tied$model==label,]
  stopifnot(e==z$extra_wins,credit(d$common)==0,
            abs(z$tied_AUC+exact/z$total_pairs-old$audit)<1e-12,
            abs(z$tied_AUC+e/z$total_pairs-old$raw_R_auc)<1e-12)
  s <- orders[orders$model==label,]
  stopifnot(length(unique(s$common_AUC))==1L)
  sets[[label]] <- data.frame(label,raw_extra_wins=e,audit_extra_wins=exact,
     lab_extra_wins=(old$lab_auc-z$tied_AUC)*z$total_pairs,
     native_order_min=min(s$auc),native_order_max=max(s$auc),raw_discrepancy=old$change_native_auc,
     audit_discrepancy=old$change_audit_auc,original_guard=abs(old$change_audit_auc)<1e-8,
     revised_guard=abs(old$change_audit_auc)<1e-5)
}
summary <- do.call(rbind,sets)
print(summary)
stopifnot(!any(summary$original_guard),all(summary$revised_guard))
write_precise(summary,file.path(gst_checks,"65gg18c.tsv"))
