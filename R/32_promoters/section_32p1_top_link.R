# 32_promoters/section_32p1_top_link.R
# Does the link with the largest normalized ABC change also have the largest product change?
# Unit  one target gene with RNA and at least one selected ABC link
# Inputs  32o1 historical and restored selected pairs, original Step 7 ordering
# Outputs  32_promoters/tables/abc/{rna.tsv,genes.tsv.gz,top_changes.tsv.gz}
# Working directory  research/R. Rscript 32_promoters/section_32p1_top_link.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/abc_pairs.R")
source("32_promoters/region_marks.R")
setDTthreads(1L)
out <- "32_promoters/tables/abc"
abc <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/abc")
paired <- as.data.table(tsv_decimal(file.path(abc, "results/delta_abc_with_rnaseq.tsv")))
restored <- readRDS(file.path(out, "repaired.rds"))
index <- restored[paired, on = pair_key, which = TRUE]
stopifnot(!anyNA(index), !anyDuplicated(index), identical(paired$TargetGene, restored$TargetGene[index]))

# 32p1.1  Retain the first link in Step 7 order when absolute changes tie --
# The largest product and the original normalized-score winner may be
# different elements. Retain both, and also sum changes over all links.
top_pair <- function(pairs) {
    genes <- sort(unique(pairs$TargetGene), method = "radix")
    normalized <- pairs[, .(row = .I[which.max(abs(delta_ABC))]), by = TargetGene]
    product <- pairs[, .(row = .I[which.max(abs(delta_unnorm))]), by = TargetGene]
    chosen <- normalized$row[match(genes, normalized$TargetGene)]
    largest <- product$row[match(genes, product$TargetGene)]
    score <- pairs[chosen, .(TargetGene, chr, start, end, delta_ABC, delta_unnorm, log2FC, padj)]
    score[, product_max := pairs$delta_unnorm[largest]]
    score[, differs := abs(product_max) > abs(delta_unnorm) + 1e-9]
    id <- match(pairs$TargetGene, genes)
    order <- base::order(id, method = "radix")
    sums <- group_totals(id[order], as.matrix(pairs[order, .(delta_ABC, delta_unnorm)]), length(genes))
    score[, c("sum_abc", "sum_product") := .(sums[, 1L], sums[, 2L])]
    score[, joint := abs(delta_ABC) > .01 & abs(log2FC) > .5 & padj < .05]
    score[, c("top_row", "product_row") := .(chosen - 1L, largest - 1L)]
    score
}
before <- top_pair(paired)
after <- top_pair(restored[index])
changes <- merge(before, after, by = "TargetGene", suffixes = c("_source", "_restored"))
changes[, changed_top := chr_source != chr_restored | start_source != start_restored | end_source != end_restored]
changes[, changed_joint := joint_source != joint_restored]
print(changes[, .(n = .N, changed_link = sum(changed_top), changed_joint = sum(changed_joint))])
write_precise(changes, file.path(out, "top_changes.tsv.gz"))
write_precise(after, file.path(out, "genes.tsv.gz"))

# 32p1.2  Estimate rank association among all RNA genes, selected genes
# and the joint screen. The joint screen already selects on both outcomes.
variants <- list(staged = before, restored = after)
comparisons <- list()
for (input in names(variants)) {
    x <- variants[[input]]
    panels <- list(all = x, DE = x[padj < .05], joint = x[joint == TRUE])
    for (name in names(panels)) {
        y <- panels[[name]]
        cat(input, name, sum(y$differs), "larger products available among", nrow(y), "genes\n")
        for (field in c("delta_ABC", "delta_unnorm", "product_max", "sum_abc", "sum_product")) {
            value <- y[[field]]
            comparisons[[paste(input, name, field)]] <- data.table(input, panel = name, predictor = field,
                n = nrow(y), rho = cor(value, y$log2FC, method = "spearman"), agree = sum(value * y$log2FC > 0),
                ties = sum(value * y$log2FC == 0))
        }
    }
}
write_precise(rbindlist(comparisons), file.path(out, "rna.tsv"))
cat("Saved top links, product alternatives and gene-level RNA concordance in", out, "\n")
