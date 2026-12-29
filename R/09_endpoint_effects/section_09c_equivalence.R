# 09_endpoint_effects/section_09c_equivalence.R
# Do restored gene ends change which totals are demonstrably stable?
# Unit: one eligible adult autosomal gene. Keep the same 20,109-gene family.
# Inputs: 07c counts, 08a design, 09a three edgeR calls per gene.
# Outputs: 09_endpoint_effects/tables/{gene_equivalence.tsv.gz,equivalence.tsv}
# Working directory: research/R
# Rscript 09_endpoint_effects/section_09c_equivalence.R

suppressPackageStartupMessages(library(limma))
source("shared/precision.R")
tables <- "09_endpoint_effects/tables"
margins <- c(.5, 1, 2)
design <- readRDS("08_pool_models/tables/designs.rds")$adult$genotype
sample_ids <- rownames(design)
archive <- data.table::fread("07_regional_counts/historical/adult_genes_records.tsv.gz", data.table = FALSE)
restored <- readRDS("07_regional_counts/tables/adult_genes.rds")
restored <- restored[restored$eligible, ]
test <- data.table::fread(file.path(tables, "adult_genes_effects.tsv.gz"), data.table = FALSE)
stopifnot(identical(archive$source_idx, restored$source_idx), all(restored$end + 1 == restored$exclusive_end))

# 1. Fit a variance trend separately for each definition of the same
# gene set. Test both one-sided limits. The margin is in percentage points.
test_total <- function(x, n_cpg) {
  total <- as.matrix(x[paste0(sample_ids, "_modc")])
  depth <- as.matrix(x[paste0(sample_ids, "_total_c")])
  y <- 100 * total / depth
  delta <- rowMeans(y[, 5:8]) - rowMeans(y[, 1:4])
  keep <- rowSums(abs(y - rowMeans(y))) > 1e-12
  candidate <- lmFit(y[keep, ], design)
  keep[which(keep)[!is.finite(candidate$sigma) | candidate$sigma <= 1e-10]] <- FALSE
  fit <- eBayes(lmFit(y[keep, ], design), trend = log10(n_cpg[keep]), robust = TRUE)
  beta <- fit$coefficients[, "gt"]
  se <- fit$stdev.unscaled[, "gt"] * sqrt(fit$s2.post)
  stopifnot(max(abs(delta[keep] - beta)) < 1e-8)
  adjust <- function(p) {
    values <- rep(1, nrow(x))
    values[keep] <- p
    p.adjust(values, "BH")
  }
  out <- data.frame(source_idx = x$source_idx, delta)
  for (margin in margins) {
    at_lower <- pt((beta + margin) / se, fit$df.total)
    at_upper <- pt((beta - margin) / se, fit$df.total)
    out[[paste0("inside_", margin)]] <- adjust(pmax(1 - at_lower, at_upper))
    out[[paste0("below_", margin)]] <- adjust(at_lower)
    out[[paste0("above_", margin)]] <- adjust(1 - at_upper)
  }
  out
}
old <- test_total(archive, archive$new_sites)
new <- test_total(restored, restored$corrected_sites)

# 2. Distinguish a 5mCG gain plus 5hmCG loss from a test on all modified
# cytosines. The opposing subset can change even when the total stays close.
effect <- split(test, test$mark)
stopifnot(all(vapply(effect, function(x) identical(x$source_idx, restored$source_idx), TRUE)))
old_joint <- effect$mc$original_call == 1 & effect$hmc$original_call == -1
new_joint <- effect$mc$call == 1 & effect$hmc$call == -1
print(table(archive = old_joint, restored = new_joint))
results <- list()
for (version in c("archived","restored")) {
  selected <- if (version == "archived") old_joint else new_joint
  q <- if (version == "archived") old else new
  for (margin in margins) {
    inside <- q[[paste0("inside_",margin)]] < .05
    above <- q[[paste0("above_",margin)]] < .05
    below <- q[[paste0("below_",margin)]] < .05
    stopifnot(!any(inside & (above | below)))
    results[[paste(version,margin)]] <- data.frame(version, margin, n = sum(selected),
      point_inside = sum(selected & abs(q$delta) < margin), equivalent = sum(selected & inside),
      above = sum(selected & above), below = sum(selected & below),
      unresolved = sum(selected & !(inside | above | below)))
  }
}
summary <- do.call(rbind, results)
print(summary)
gene_labels <- restored[c("source_idx","gene_id","name","chrom","start","end","exclusive_end")]
gene_labels$original_joint <- old_joint
gene_labels$new_joint <- new_joint
for (mark in c("mc","hmc","modc")) {
  gene_labels[[paste0(mark, "_call")]] <- effect[[mark]]$call
  gene_labels[[paste0(mark, "_delta")]] <- effect[[mark]]$effect
}
genes <- cbind(gene_labels, new[setdiff(names(new), "source_idx")])
print(genes[old_joint != new_joint, c("name","original_joint","new_joint","modc_delta","inside_1")])
write_precise(genes, file.path(tables, "gene_equivalence.tsv.gz"))
write_precise(summary, file.path(tables, "equivalence.tsv"))
write_precise(old, file.path(tables, "historical_total.tsv.gz"))
cat("Saved gene identities, margin tests and totals in", tables, "\n")
