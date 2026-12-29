# From research/R run   Rscript verification/rna/check_15e.R
source("verification/rna/check_table.R")
files <- c("gene_context.tsv.gz","membership.tsv.gz","scores.tsv.gz","effects.tsv")
out <- "15_cell_identity/tables"
ref <- "../investigations/cell_identity/results"
checks <- lapply(files,function(file) {
  cat(file,"\n")
  compare_sheet(file.path(out,file),file.path(ref,file),file,atol = 1e-12,rtol = 5.01e-10,
                signed = "delta",hits = c("p12_padj","adult_padj","q"))
})
# Resolve the historical label positions and independently re-score named
# panels from their corrected symbols before accepting the correction.
original <- read_check(file.path(ref,"membership.tsv.gz"))
resolved <- read_check(file.path(out,"membership_resolved.tsv.gz"))
symbol <- original$gene
symbol[!is.na(original$index)] <- original$index[!is.na(original$index)]
symbol[!is.na(original$gid)] <- original$gid[!is.na(original$gid)]
stopifnot(identical(symbol,resolved$gene),!anyNA(symbol))
scores <- read.delim(file.path(out,"scores.tsv.gz"))
labels <- unique(resolved$panel)
check_scores <- list()
for (age in c("p12","adult")) {
  x <- read.delim(paste0("10_rna/tables/salmon_",age,"_adjusted_normalized_counts.tsv"),row.names = 1)
  for (label in labels) {
    ids <- resolved$gene_id[resolved$panel == label]
    observed <- colMeans(log2(1+as.matrix(x[ids, ])))
    reported <- subset(scores,panel == label & stage == age)
    old <- reported$score[match(names(observed),reported$index)]
    check_scores[[length(check_scores)+1L]] <- data.frame(stage = age,panel = label,genes = length(ids),
                              largest_score_difference = max(abs(observed-old)))
  }
}
proof <- do.call(rbind,check_scores)
write.table(proof,"verification/rna/15e_corrected_membership.tsv",row.names = FALSE,quote = FALSE,sep = "\t")
cat(sum(is.na(original$gene)),"missing gene labels resolved. Largest score discrepancy",
    max(proof$largest_score_difference),"\n")
stopifnot(max(proof$largest_score_difference) < 1e-12)
write_checks(do.call(rbind,checks),"verification/rna/15e.tsv")
