# From research/R run   Rscript verification/rna/check_12ghi.R
source("verification/rna/check_table.R")
sheets <- c("adult_candidate_pair_sample_counts","adult_candidate_pair_sensitivity",
            "all_candidate_quantifications","tet_regulator_candidate_effects","gene_quantification_agreement")
ref <- "../investigations/rna/tables"
out <- "12_splicing/tables"
checks <- do.call(rbind,lapply(sheets,function(name) {
  file <- paste0(name,".tsv")
  compare_sheet(file.path(out,file),file.path(ref,file),name,
                signed = c("log2_difference","mean_log2_pair_difference","log2FoldChange"))
}))
write_checks(checks,"verification/rna/12ghi.tsv")
x <- read.delim(file.path(ref,"all_candidate_quantifications.tsv"))
for (label in c("historical_forest","salmon_forest")) {
  p <- read.delim(file.path(out,paste0(label,".tsv")))
  i <- match(paste(p$gene_symbol,p$source),paste(x$gene_symbol,x$source))
  stopifnot(!anyNA(i),!anyDuplicated(i),nrow(p) == 60L)
  a <- x[i, ]
  stopifnot(identical(p$show,is.finite(a$log2FoldChange) & is.finite(a$lfcSE)),
            identical(p$ring,is.finite(a$padj) & a$padj < .05),
            max(abs(p$log2FoldChange - a$log2FoldChange),na.rm = TRUE) < 1e-12)
  if (label == "historical_forest") {
    stopifnot(max(abs(p$low - (a$log2FoldChange - 1.95996398454 * a$lfcSE)),na.rm = TRUE) < 1e-12,
              max(abs(p$high - (a$log2FoldChange + 1.95996398454 * a$lfcSE)),na.rm = TRUE) < 1e-12)
  } else stopifnot(max(abs(p$ci95_low_log2 - a$ci95_low_log2),na.rm = TRUE) < 1e-12,
                   max(abs(p$ci95_high_log2 - a$ci95_high_log2),na.rm = TRUE) < 1e-12)
  cat(label, sum(p$show),"points and",sum(p$ring),"q rings\n")
}
e <- read.delim(file.path(out,"adult_pair_plot_intervals.tsv"))
s <- read.delim(file.path(ref,"adult_candidate_pair_sensitivity.tsv"))
for (i in seq_len(nrow(e))) {
  g <- s[s$gene_symbol == e$gene_symbol[i], ]
  stopifnot(nrow(g) == 4,max(abs(g$mean_log2_pair_difference - e$estimate[i])) < 1e-12,
            abs(min(g$ci95_low) - e$low[i]) < 1e-12, abs(max(g$ci95_high) - e$high[i]) < 1e-12)
}
cat("Verified",nrow(e),"interval envelopes\n")
