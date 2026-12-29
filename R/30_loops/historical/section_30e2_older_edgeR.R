# 30_loops/historical/section_30e2_older_edgeR.R
# Would the earlier edgeR release give the same calls on the old candidate positions?
# Unit  unmerged resolution-specific candidate after choosing the previous FDR winner
# Inputs  30c raw 3 by 3 observations and the original masks
# Output  30_loops/historical/older_edgeR.tsv.gz
# Working directory  research/R. Use mariner R and edgeR 4.4.0.
# Rscript 30_loops/historical/section_30e2_older_edgeR.R
suppressPackageStartupMessages({
    library(edgeR)
    library(GenomicRanges)
    library(data.table)
})
source("30_loops/loop_model.R")
setDTthreads(1L)
set.seed(42021L)
folder <- "30_loops/tables"
output <- "30_loops/historical/older_edgeR.tsv.gz"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
cre <- fread(file.path(repos, "mariner_hi-c/tads/cre_artifact_blacklist.bed"), header = FALSE)
blacklist <- fread(file.path(lab, "workdir/Func_annotation_v2/250123blacklist.bed"), header = FALSE)
sample_names <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
genotype <- factor(rep(c("ctrl", "mut"), each = 3), levels = c("ctrl", "mut"))
design <- model.matrix(~genotype)
rownames(design) <- sample_names
stopifnot(as.character(packageVersion("edgeR")) == "4.4.0")
print(design)

# 30e.4  Preserve the historical choices and inclusive starts ----------------
# Keep the six replicate counts fixed. A change in QL estimation can affect
# a row very close to the adjust-P threshold even with identical input data.
retests <- list()
for (tp in c("adult", "P13")) for (kb in c(5L, 10L, 25L)) {
    d <- fread(file.path(folder, sprintf("%s_%dkb_observed.tsv.gz", tp, kb)))
    chosen <- d[historical == TRUE][order(cluster, start1, start2)]
    ok <- flag_loop_arms(chosen, cre, blacklist, legacy_start = TRUE)
    pairs <- chosen[!ok$first_mask & !ok$second_mask]
    fit <- fit_loop_counts(pairs, sample_names, genotype, design)
    print(fit$scales)
    retests[[paste(tp, kb)]] <- fit$tests
}
results <- rbindlist(retests)
print(results[, .N, by = .(age, resolution, direction)])
fwrite(results, output, sep = "\t")
cat("Saved release-specific tests to", output, "\n")
